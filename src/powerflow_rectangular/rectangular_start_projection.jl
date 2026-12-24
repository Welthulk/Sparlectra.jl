# Copyright 2023-2026 Udo Schmitz
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.
#
# Rectangular power-flow start projection and DC-start helpers.
#
# This file is included inside module Sparlectra. Do not add a module wrapper here.

# Date: 29.5.2026
# file: src/powerflow_rectangular/rectangular_start_projection.jl
# purpose: start-value sanitization, voltage-magnitude projection, and
#          DC-angle seeding for rectangular power-flow initialization

function _sanitize_rectangular_start(V::Vector{ComplexF64}, bus_types::Vector{Symbol}, Vset::Vector{Float64}, slack_idx::Int)
  # Sanitize NaN/Inf/zero seeds before any projection candidate is evaluated.
  # Reason: downstream mismatch/Jacobian code assumes finite voltages with vm > 0.
  Vs = copy(V)
  @inbounds for k in eachindex(Vs)
    Vk = Vs[k]
    vm = abs(Vk)
    if !isfinite(real(Vk)) || !isfinite(imag(Vk)) || vm <= 0.0
      # For regulating buses keep the configured magnitude if available.
      # Fallback to 1.0 pu keeps the candidate physically plausible.
      vm = (bus_types[k] in (:Slack, :PV) && isfinite(Vset[k]) && Vset[k] > 0.0) ? Vset[k] : 1.0
      # Reset angle to 0 for repaired entries; later stages may set better angles.
      Vs[k] = ComplexF64(vm, 0.0)
    end
  end
  # Preserve the original slack complex value exactly.
  # This avoids accidentally changing the global phase reference in sanitization.
  Vs[slack_idx] = V[slack_idx]
  return Vs
end

function _voltage_magnitude_for_projection(Vraw::Vector{ComplexF64}, bus_types::Vector{Symbol}, Vset::Vector{Float64}, k::Int)
  vm_raw = abs(Vraw[k])
  if bus_types[k] in (:Slack, :PV) && isfinite(Vset[k]) && Vset[k] > 0.0
    # Slack/PV are magnitude-regulated buses in this initialization context.
    return Vset[k]
  elseif isfinite(vm_raw) && vm_raw > 0.0
    # PQ buses keep their seed magnitude when it is numerically valid.
    return vm_raw
  else
    # Last-resort neutral magnitude.
    return 1.0
  end
end

"""
    _ProjectionDcModel(Bbus, Pbusinj, weights)

The DC model the start projection's DC candidate solves when the caller
owns a `Net`: `Bbus` and `Pbusinj` exactly as [`assemble_dc_bbus`](@ref)
returns them (series reactance over tap magnitude, phase shift as the
injection vector), and `weights`, the per-bus scheduled Pg of the
generators at slack and PV buses (`_dc_imbalance_weights`). The candidate
shares the active power imbalance (the losses) out by these weights before
the angle solve (`_spread_dc_imbalance!`), the DC start of
`_dc_seed_rectangular_angles!`; `rundcpf!` leaves it at the slack. An
all-zero `weights` (or a slack without scheduled Pg) keeps the MATPOWER
balance. Without a model the candidate falls back to `imag(Ybus)` and the bus
injections alone (the unit-level callers without a net), which leaves the
phase-shifter injections out: on case6495rte that start was wrong by 510
and 361 pu on two shifted branches and diverged where the `rundcpf!` seed
converged.
"""
struct _ProjectionDcModel
  Bbus::SparseMatrixCSC{Float64,Int}
  Pbusinj::Vector{Float64}
  weights::Vector{Float64}
end

"""
    _projection_dc_model(net::Net) -> _ProjectionDcModel
    _projection_dc_model(net::Net, bus_idx::Vector{Int}) -> _ProjectionDcModel

Assemble the projection's DC model from `net` through [`assemble_dc_bbus`](@ref),
the one DC assembly in the code base. An in-service branch with
`x_pu == 0` gets its impedance magnitude, at least `_DC_START_ZERO_X_PU`,
as in the DC start of `_dc_seed_rectangular_angles!` (`zero_x_pu` of
`assemble_dc_bbus`). Before, such a branch left the projection without a
model: the `imag(Ybus)` fallback misses the phase-shifter injections, and
on a large grid operator model with zero-reactance couplings the DC
candidate lost against the flat seed. The `bus_idx` variant maps the
net-indexed model onto a compressed bus ordering (`buildPfModel`'s
active-bus vector, position `k` holds net node `bus_idx[k]`).
"""
function _projection_dc_model(net::Net)
  Bbus, Pbusinj, _ = assemble_dc_bbus(net; zero_x_pu = _DC_START_ZERO_X_PU)
  return _ProjectionDcModel(Bbus, Pbusinj, _dc_imbalance_weights(net))
end

function _projection_dc_model(net::Net, bus_idx::Vector{Int})
  model = _projection_dc_model(net)
  return _ProjectionDcModel(model.Bbus[bus_idx, bus_idx], model.Pbusinj[bus_idx], model.weights[bus_idx])
end

# Reduced DC matrix of the candidate: the net's Bbus (MATPOWER convention,
# negative off-diagonals, hence value_of = x -> -x as in solve_dc_powerflow)
# or, without a model, the imaginary part of the AC admittance matrix.
function _dc_candidate_matrix(Ybus, dc_model::Union{Nothing,_ProjectionDcModel}, non_slack::Vector{Int}, pos::Vector{Int}, slack_idx::Int, nred::Int)
  dc_model === nothing && return reduce_susceptance_to_nonslack(Ybus, non_slack, pos, slack_idx, nred; value_of = imag)
  return reduce_susceptance_to_nonslack(dc_model.Bbus, non_slack, pos, slack_idx, nred; value_of = x -> -x)
end

# Right-hand side of the candidate: P - Pbusinj on the non-slack buses, the
# sign rundcpf! applies (solve_dc_powerflow), with the imbalance shared by
# the generators (_spread_dc_imbalance!, the DC seed's balance); P alone
# without a model.
function _dc_candidate_rhs(S::Vector{ComplexF64}, dc_model::Union{Nothing,_ProjectionDcModel}, non_slack::Vector{Int}, slack_idx::Int)
  dc_model === nothing && return real.(S[non_slack])
  R = real.(S) .- dc_model.Pbusinj
  _spread_dc_imbalance!(R, dc_model.weights, slack_idx)
  return R[non_slack]
end

# Angle cap of the DC candidate in radians. The candidate of a net with a DC
# model (generator-balanced, the DC seed's angles) is not capped: on
# case_ACTIVSg70k its angles span -202..+39 degrees around the slack, the
# cap at 60 degrees made the projection keep the flat seed and Newton
# diverged, uncapped it converged in 6 iterations. The imag(Ybus) fallback
# keeps the slack balance and the cap dc_angle_limit_deg against extreme
# starts.
_dc_candidate_angle_limit(dc_model::Union{Nothing,_ProjectionDcModel}, dc_angle_limit_deg::Float64)::Float64 = dc_model === nothing ? deg2rad(dc_angle_limit_deg) : Inf

function _dc_angle_start_rectangular(Ybus, Vraw::Vector{ComplexF64}, S::Vector{ComplexF64}, bus_types::Vector{Symbol}, Vset::Vector{Float64}, slack_idx::Int; dc_angle_limit_deg::Float64 = 60.0, dc_model::Union{Nothing,_ProjectionDcModel} = nothing)
  # DC-angle start builds phase guesses from active-power balance on reduced B.
  # Only non-slack buses are solved; slack is the angular reference.
  n = length(Vraw)
  non_slack = non_slack_indices(n, slack_idx)
  nred = length(non_slack)
  nred == 0 && return copy(Vraw)
  pos = build_pos_map(non_slack, n)

  B = _dc_candidate_matrix(Ybus, dc_model, non_slack, pos, slack_idx, nred)

  P = _dc_candidate_rhs(S, dc_model, non_slack, slack_idx)
  θred = _solve_dc_angle_system(B, P, nothing, nred)
  limit = _dc_candidate_angle_limit(dc_model, dc_angle_limit_deg)
  θslack = angle(Vraw[slack_idx])
  Vdc = similar(Vraw)

  @inbounds for k = 1:n
    vm = _voltage_magnitude_for_projection(Vraw, bus_types, Vset, k)
    if k == slack_idx
      Vdc[k] = Vraw[k]
    else
      θ = θslack + clamp(θred[pos[k]], -limit, limit)
      Vdc[k] = ComplexF64(vm * cos(θ), vm * sin(θ))
    end
  end
  return Vdc
end

function _record_dc_solve_diagnostics!(performance_profile, B, backend::Symbol, condition_warning, nred::Int)
  performance_profile isa AbstractDict || return nothing
  Bool(get(performance_profile, :enabled, false)) || return nothing
  # Store lightweight matrix/solver diagnostics once per DC solve.
  rows, cols = size(B)
  matrix_nnz = B isa SparseMatrixCSC ? nnz(B) : count(!iszero, B)
  density = rows == 0 || cols == 0 ? 0.0 : matrix_nnz / (rows * cols)
  performance_profile[:dc_matrix_size] = (rows, cols)
  performance_profile[:dc_matrix_nnz] = matrix_nnz
  performance_profile[:dc_matrix_density] = density
  performance_profile[:dc_matrix_is_sparse] = (B isa SparseMatrixCSC)
  performance_profile[:dc_solve_backend] = backend
  performance_profile[:dc_solve_reduced_dimension] = nred
  if condition_warning !== nothing
    performance_profile[:dc_solve_condition_warning] = condition_warning
  else
    # Clear stale warning state from previous runs/attempts.
    delete!(performance_profile, :dc_solve_condition_warning)
  end
  return nothing
end

function _sparse_dc_solve(B::SparseMatrixCSC{Float64}, P::Vector{Float64}, performance_profile, nred::Int)
  backend = :sparse_lu_umfpack
  condition_warning = nothing
  try
    # Primary path: sparse LU is usually fastest for well-conditioned B.
    F = lu(B)
    θred = F \ P
    _record_dc_solve_diagnostics!(performance_profile, B, backend, condition_warning, nred)
    return θred
  catch e
    if _is_rectangular_linear_step_failure(e)
      backend = :sparse_qr_fallback
      condition_warning = :singular_or_ill_conditioned_lu
      try
        # First fallback: sparse QR is more robust near singularity.
        θred = qr(B) \ P
        _record_dc_solve_diagnostics!(performance_profile, B, backend, condition_warning, nred)
        return θred
      catch qr_error
        # Second fallback is intentionally restricted to small systems.
        _dense_svd_fallback_allowed(B) || rethrow(qr_error)
        backend = :dense_svd_fallback_small_system
        θred = _svd_pinv_solve(Matrix(B), P)
        _record_dc_solve_diagnostics!(performance_profile, B, backend, condition_warning, nred)
        return θred
      end
    end
    rethrow(e)
  end
end

function _solve_dc_angle_system(B, P::Vector{Float64}, performance_profile, nred::Int)
  # Sparse and dense paths are split to keep backend diagnostics explicit.
  if B isa SparseMatrixCSC{Float64}
    return _sparse_dc_solve(B, P, performance_profile, nred)
  end
  backend = :dense_backslash
  condition_warning = nothing
  try
    θred = B \ P
    # Condition estimate is gated by matrix size to avoid excessive overhead.
    if max(size(B)...) <= 2000
      c = cond(B)
      if !isfinite(c) || c > 1 / sqrt(eps(Float64))
        condition_warning = :large_condition_estimate
      end
    end
    _record_dc_solve_diagnostics!(performance_profile, B, backend, condition_warning, nred)
    return θred
  catch e
    if _is_rectangular_linear_step_failure(e)
      backend = :dense_qr_or_svd_fallback
      condition_warning = :singular_or_ill_conditioned_backslash
      θred = solve_linear(B, P; allow_pinv = true)
      _record_dc_solve_diagnostics!(performance_profile, B, backend, condition_warning, nred)
      return θred
    end
    rethrow(e)
  end
end

function _dc_angle_start_rectangular_profiled(Ybus, Vraw::Vector{ComplexF64}, S::Vector{ComplexF64}, bus_types::Vector{Symbol}, Vset::Vector{Float64}, slack_idx::Int; dc_angle_limit_deg::Float64 = 60.0, performance_profile = nothing, dc_model::Union{Nothing,_ProjectionDcModel} = nothing)
  n = length(Vraw)
  non_slack = _perf_profile_time!(performance_profile, :start_projection_bus_map) do
    non_slack_indices(n, slack_idx)
  end
  nred = length(non_slack)
  nred == 0 && return copy(Vraw)
  pos = _perf_profile_time!(performance_profile, :start_projection_bus_map) do
    build_pos_map(non_slack, n)
  end

  # Profiled variant keeps assembly/solve phases separated for timing analysis.
  B = _perf_profile_time!(performance_profile, :start_projection_dc_matrix_assembly) do
    _dc_candidate_matrix(Ybus, dc_model, non_slack, pos, slack_idx, nred)
  end

  P = _dc_candidate_rhs(S, dc_model, non_slack, slack_idx)
  θred = _perf_profile_time!(performance_profile, :start_projection_dc_linear_solve) do
    _solve_dc_angle_system(B, P, performance_profile, nred)
  end
  limit = _dc_candidate_angle_limit(dc_model, dc_angle_limit_deg)
  θslack = angle(Vraw[slack_idx])
  Vdc = similar(Vraw)

  _perf_profile_time!(performance_profile, :start_projection_voltage_clipping) do
    @inbounds for k in eachindex(Vraw)
      vm = _voltage_magnitude_for_projection(Vraw, bus_types, Vset, k)
      if k == slack_idx
        Vdc[k] = Vraw[k]
      else
        θ = θslack + clamp(θred[pos[k]], -limit, limit)
        Vdc[k] = ComplexF64(vm * cos(θ), vm * sin(θ))
      end
    end
  end
  return Vdc
end

# Quality figures of the DC candidate. `clip_limit_deg` is the cap the
# candidate actually got (Inf for a net with a DC model, see
# _dc_candidate_angle_limit): without a cap no bus counts as clipped and the
# reported limit is missing. The branch count compares every branch angle
# difference with the configured dc_angle_limit_deg as a plausibility bound,
# also when the candidate was not capped.
function _dc_start_quality_diagnostics(Ybus, Vdc::Union{Nothing,Vector{ComplexF64}}, raw_mis::Float64, dc_mis::Float64, slack_idx::Int, dc_angle_limit_deg::Float64, clip_limit_deg::Float64)
  reported_clip_limit = isfinite(clip_limit_deg) ? clip_limit_deg : missing
  if Vdc === nothing || isempty(Vdc)
    return (
      dc_angle_min_deg = missing, dc_angle_max_deg = missing, dc_angle_spread_deg = missing,
      dc_angle_mean_deg = missing, dc_angle_std_deg = missing, dc_angle_clipped_count = 0,
      dc_angle_clip_limit_deg = reported_clip_limit, dc_max_branch_angle_deg = missing,
      dc_branch_angle_violation_count = 0, worst_dc_branch_from_bus = missing,
      worst_dc_branch_to_bus = missing, worst_dc_branch_angle_deg = missing,
      dc_voltage_magnitude_min = missing, dc_voltage_magnitude_max = missing,
      dc_mismatch_ratio_vs_raw = missing, dc_mismatch_growth_factor = missing,
      requested_dc_worse_than_raw = false,
    )
  end
  angles = angle.(Vdc) .* (180.0 / π)
  slack_angle = angles[slack_idx]
  rel_angles = angles .- slack_angle
  vm = abs.(Vdc)
  finite_rel = filter(isfinite, rel_angles)
  mean_angle = isempty(finite_rel) ? NaN : sum(finite_rel) / length(finite_rel)
  std_angle = isempty(finite_rel) ? NaN : sqrt(sum((a - mean_angle)^2 for a in finite_rel) / length(finite_rel))
  clipped_count = isfinite(clip_limit_deg) ? count(a -> isfinite(a) && abs(a) >= clip_limit_deg - 1.0e-8, rel_angles) : 0
  worst_from = missing
  worst_to = missing
  worst_angle = 0.0
  violation_count = 0
  limit = dc_angle_limit_deg
  @inbounds for j in axes(Ybus, 2)
    for ptr in (Ybus isa SparseMatrixCSC ? nzrange(Ybus, j) : axes(Ybus, 1))
      i = Ybus isa SparseMatrixCSC ? rowvals(Ybus)[ptr] : ptr
      i < j || continue
      yij = Ybus isa SparseMatrixCSC ? nonzeros(Ybus)[ptr] : Ybus[i, j]
      iszero(yij) && continue
      Δ = abs((angle(Vdc[i]) - angle(Vdc[j])) * 180.0 / π)
      if isfinite(Δ)
        Δ > limit && (violation_count += 1)
        if Δ > worst_angle
          worst_angle = Δ
          worst_from = i
          worst_to = j
        end
      end
    end
  end
  ratio = isfinite(raw_mis) && raw_mis > 0.0 && isfinite(dc_mis) ? dc_mis / raw_mis : missing
  return (
    dc_angle_min_deg = isempty(finite_rel) ? missing : minimum(finite_rel),
    dc_angle_max_deg = isempty(finite_rel) ? missing : maximum(finite_rel),
    dc_angle_spread_deg = isempty(finite_rel) ? missing : maximum(finite_rel) - minimum(finite_rel),
    dc_angle_mean_deg = isempty(finite_rel) ? missing : mean_angle,
    dc_angle_std_deg = isempty(finite_rel) ? missing : std_angle,
    dc_angle_clipped_count = clipped_count,
    dc_angle_clip_limit_deg = reported_clip_limit,
    dc_max_branch_angle_deg = ismissing(worst_from) ? missing : worst_angle,
    dc_branch_angle_violation_count = violation_count,
    worst_dc_branch_from_bus = worst_from,
    worst_dc_branch_to_bus = worst_to,
    worst_dc_branch_angle_deg = ismissing(worst_from) ? missing : worst_angle,
    dc_voltage_magnitude_min = isempty(vm) ? missing : minimum(vm),
    dc_voltage_magnitude_max = isempty(vm) ? missing : maximum(vm),
    dc_mismatch_ratio_vs_raw = ratio,
    dc_mismatch_growth_factor = ratio,
    requested_dc_worse_than_raw = isfinite(raw_mis) && isfinite(dc_mis) && dc_mis > raw_mis,
  )
end

# A start candidate replaces the raw seed only when its residual 2-norm is at
# least this factor below the seed's (#465):
# a solved state from the case file must not lose to a candidate that is
# only marginally better, and not by a metric one row dominates.
const START_PROJECTION_MIN_IMPROVEMENT = 0.9

# Residual of a start candidate in both metrics from ONE evaluation: the
# 2-norm decides the selection (#465: on case_SyntheticUSA the largest
# single row was a Q row of one bus the angles cannot change, so the max
# ranked the DC start 0.06 pu "better" while it diverges and the file state
# converges in six steps; the 2-norm ranks them 524 against 480), the max is
# kept for the reported mismatch fields, which have always meant the max.
function _start_candidate_mismatch(Ybus, V::Vector{ComplexF64}, S::Vector{ComplexF64}, bus_types::Vector{Symbol}, Vset::Vector{Float64}, slack_idx::Int)
  F = mismatch_rectangular(Ybus, V, S, bus_types, Vset, slack_idx)
  return (max = _max_abs_mismatch(F), l2 = norm(F))
end

# true when a candidate with residual 2-norm `cand` may replace the current
# best (`best`) given the raw seed's 2-norm `raw`: better than the best and,
# for a finite raw seed, at least START_PROJECTION_MIN_IMPROVEMENT below it
_start_candidate_wins(cand::Float64, best::Float64, raw::Float64) =
  isfinite(cand) && (!isfinite(best) || cand < best) && (!isfinite(raw) || cand < START_PROJECTION_MIN_IMPROVEMENT * raw)

function _blend_voltage_starts(Vraw::Vector{ComplexF64}, Vdc::Vector{ComplexF64}, λ::Float64, slack_idx::Int)
  0.0 <= λ <= 1.0 || error("blend lambda must satisfy 0 ≤ λ ≤ 1 (got $(λ)).")
  V = similar(Vraw)
  @inbounds for k in eachindex(Vraw)
    if k == slack_idx
      # Never blend away the reference bus complex voltage.
      V[k] = Vraw[k]
      continue
    end
    # Convex interpolation in polar components.
    # Simple and robust for startup candidates; exact geodesic interpolation is unnecessary here.
    vm = (1.0 - λ) * abs(Vraw[k]) + λ * abs(Vdc[k])
    θ = (1.0 - λ) * angle(Vraw[k]) + λ * angle(Vdc[k])
    V[k] = ComplexF64(vm * cos(θ), vm * sin(θ))
  end
  return V
end

# Per-bus list of the in-service branch ends, `(neighbour, step, branch
# index)`, shared by the ratio-profile candidate and the auxiliary-bus flat
# start. `step` is the factor of a current-free step from this bus to the
# neighbour: the ratio sits on the from side (`V_from / t` faces the series
# impedance), so from -> to divides by `|t|` and to -> from multiplies by it
# (`abs(calcBranchRatio(br))`, the live ratio the Ybus stamps). Built once,
# so a search over it is linear in the number of branches (a scan of every
# branch per visited bus would be quadratic on the 10000-bus cases).
function _ratio_profile_adjacency(net::Net)
  n = length(net.nodeVec)
  adjacency = [Tuple{Int,Float64,Int}[] for _ = 1:n]
  for (b, br) in enumerate(net.branchVec)
    br.status == 1 || continue
    f = Int(br.fromBus)
    t = Int(br.toBus)
    (1 <= f <= n && 1 <= t <= n && f != t) || continue
    ratio = abs(calcBranchRatio(br))
    # a degenerate ratio would put a zero or non-finite factor into the
    # start; such a branch is not used as a path (the bus keeps its flat
    # value if no other branch reaches it)
    (isfinite(ratio) && ratio > 0.0) || continue
    push!(adjacency[f], (t, 1.0 / ratio, b))
    push!(adjacency[t], (f, ratio, b))
  end
  return adjacency
end

"""
    _ratio_profile_factors(net::Net, slack_idx::Int) -> Vector{Float64}

Per-bus scale factors of the ratio-profile start candidate
(`power_flow.start_mode.ratio_profile`): the product of the off-nominal
winding ratios on the path from the reference bus `slack_idx`, found by a
breadth-first search over the in-service branches (the path with the fewest
branches; a line contributes 1, a transformer its LIVE ratio magnitude,
`abs(calcBranchRatio(br))`, the same complex ratio the Ybus stamps, phase
shift ignored because the candidate keeps the angles). The ratio sits on the
from side (`V_from / tau` faces the series impedance), so no current flows
through an unloaded branch when `|V_to| = |V_from| / |tau|`: stepping from
the from bus to the to bus divides by `|tau|`, the reverse step multiplies.
Every bus of one voltage level therefore gets the same factor, and a flat
start scaled by it carries no circulating current through the
transformers. Buses the search does not reach (isolated buses, another
island) keep the factor 1.0, i.e. their flat value.

Why it exists: a flat start puts the full ratio offset of every off-nominal
transformer across its series impedance. On the CGMES MiniGrid the two
star-equivalent 110 kV windings (r 0.00044 pu, x about 0, ratio 0.96491)
then push about 85 pu each into bus 2 (164 pu there, base 100 MVA) on a 9 MW case, and the polar
Newton update diverges from that start; scaled by the ratios the start
mismatch drops to 0.09 pu and polar Newton converges in three steps.
"""
function _ratio_profile_factors(net::Net, slack_idx::Int)::Vector{Float64}
  n = length(net.nodeVec)
  factors = fill(NaN, n)
  1 <= slack_idx <= n || return fill(1.0, n)
  adjacency = _ratio_profile_adjacency(net)
  factors[slack_idx] = 1.0
  queue = [slack_idx]
  head = 1
  while head <= length(queue)
    k = queue[head]
    head += 1
    for (j, step, _) in adjacency[k]
      isnan(factors[j]) || continue
      factors[j] = factors[k] * step
      push!(queue, j)
    end
  end
  # unreached buses keep their flat value
  @inbounds for k in eachindex(factors)
    isnan(factors[k]) && (factors[k] = 1.0)
  end
  return factors
end

"""
    _aux_bus_flat_start!(V0, net, slack_idx; rotate_behind_pst = false) -> Int

Flat start of the auxiliary buses (three-winding star points and the other
internal nodes an importer creates, see `_is_aux_node`): every in-service PQ
auxiliary bus starts at the value that lets no current flow through its
branch with the smallest series impedance `|r + jx|`, i.e. the flat value of
the visible bus at the other end times the ratio step of
`_ratio_profile_adjacency` (the same step the ratio-profile candidate
multiplies along its path). The angle is the neighbour's; with
`rotate_behind_pst = true` it is turned by the difference of the two buses
in the flat-start angles of `initialVrect` (`_flat_start_shift_angles`, the
shifts on a path with the fewest phase shifters): the shift of that winding
when it lies on such a path, nothing when a path without shifter reaches
both buses. Visible buses keep their flat values, and branches to another
auxiliary bus are not used. Applied on every flat start of the rectangular
solver, with or without the start projection. Returns the number of buses
set; a net without auxiliary PQ buses returns 0 before anything is built,
so its start vector stays bit-identical.

Why it exists: a star point has no load and starts at 1.0 pu, but its
stiffest winding has an off-nominal ratio. On the CGMES MiniGrid the two
110 kV star windings (r 0.00044 pu, ratio 0.96491) then push about 85 pu each into bus 2 (164 pu there, base 100 MVA)
on a 9 MW case, and the polar Newton update
diverges from that start.
"""
function _aux_bus_flat_start!(V0::Vector{ComplexF64}, net::Net, slack_idx::Int; rotate_behind_pst::Bool = false)::Int
  nodes = net.nodeVec
  is_aux = [k != slack_idx && getNodeType(nodes[k]) == PQ && _is_aux_node(nodes[k]) for k in eachindex(nodes)]
  any(is_aux) || return 0
  adjacency = _ratio_profile_adjacency(net)
  # nothing on a net without phase shift: no turn, the vector stays bit-identical
  theta = rotate_behind_pst ? _flat_start_shift_angles(net, slack_idx) : nothing
  changed = 0
  for k in eachindex(nodes)
    is_aux[k] || continue
    best_j = 0
    best_step = NaN
    best_z = Inf
    for (j, step, b) in adjacency[k]
      # the other end must be a visible bus, which holds its flat value
      is_aux[j] && continue
      br = net.branchVec[b]
      z = abs(complex(br.r_pu, br.x_pu))
      if z < best_z
        best_z = z
        best_j = j
        best_step = step
      end
    end
    best_j == 0 && continue
    # step leads from k to the neighbour (V_j = V_k * step), so V_k = V_j / step;
    # the angle step to the neighbour is the one of the flat-start angles, so
    # the star point follows the same fewest-shifter rule as the visible buses
    turn = theta === nothing ? 0.0 : theta[k] - theta[best_j]
    V0[k] = turn == 0.0 ? V0[best_j] / best_step : V0[best_j] / best_step * cis(turn)
    changed += 1
  end
  return changed
end

# The ratio-profile candidate: the sanitized seed with every PQ magnitude
# scaled by its factor, angles unchanged (0 on a flat start). PV and slack
# buses keep their magnitudes: those are regulated setpoints the solve holds
# by a voltage row, and the slack is the reference, so a scaled value would
# only add a residual there (and on the MiniGrid there is no PV bus, so the
# finding behind the candidate does not depend on this choice).
function _ratio_profile_start(raw::Vector{ComplexF64}, factors::Vector{Float64}, bus_types::Vector{Symbol}, slack_idx::Int)
  V = copy(raw)
  @inbounds for k in eachindex(V)
    (k == slack_idx || bus_types[k] !== :PQ) && continue
    V[k] = raw[k] * factors[k]
  end
  return V
end

"""
Selects a numerically robust rectangular voltage start vector for Newton-Raphson.

The function optionally evaluates multiple start candidates derived from the raw seed:
- sanitized raw start,
- DC-angle start,
- optional raw/DC blended starts,
- on a flat start, the ratio profile (PQ magnitudes scaled by the transformer
  ratios on the path from the reference).

Default behavior chooses the finite measured start candidate with the smallest
residual 2-norm, and a candidate replaces the raw seed only when its 2-norm is
at least 10 percent below the seed's (`START_PROJECTION_MIN_IMPROVEMENT`), so a
solved state from the case file is not traded for a marginally different
start (#465). The reported mismatch fields keep the max of the residual. Requested DC
behavior is different: when `requested_angle_mode == :dc`, a finite and guarded
DC-angle start is used as the requested baseline, and raw is used only if the
DC candidate is invalid/non-finite or rejected by a start guard, or if the DC
start's residual 2-norm is not at least 10 percent below the raw seed's (a solved
state from the case file must not be replaced by a colder start; reason
`:raw_seed_closer_than_dc_start`). The slack-bus complex voltage is preserved
as reference in all generated candidates.

# Arguments
- `Ybus`: Bus admittance matrix (dense or sparse).
- `Vraw::Vector{ComplexF64}`: Raw complex voltage seed.
- `S::Vector{ComplexF64}`: Specified net complex injections in p.u.
- `bus_types::Vector{Symbol}`: Bus types (`:Slack`, `:PV`, `:PQ`, ...).
- `Vset::Vector{Float64}`: Voltage magnitude setpoints used for regulated buses.
- `slack_idx::Int`: Slack-bus index.

# Keywords
- `enabled::Bool=false`: If `false`, returns `Vraw` unchanged.
- `try_dc_start::Bool=true`: Build/evaluate a DC-angle candidate.
- `try_blend_scan::Bool=true`: Evaluate blend candidates between raw and DC start.
- `branch_guard::Bool=true`: Enforce finite-voltage safety fallback to sanitized raw.
- `measure_candidates::Bool=true`: Compare candidates via mismatch metric.
- `accept_unmeasured_dc_start::Bool=false`: Allow DC candidate selection without mismatch evaluation.
- `blend_lambdas=[0.25, 0.5, 0.75]`: Blend weights for candidate generation.
- `dc_angle_limit_deg::Float64=60.0`: Absolute cap for non-slack relative DC angles.
- `verbose::Int=0`: Logging verbosity.
- `performance_profile=nothing`: Optional profiling dictionary for timing/diagnostics.
- `ratio_profile_factors=Float64[]`: per-bus factors from `_ratio_profile_factors`
  (the caller passes them only when the projection runs on a flat seed with
  `power_flow.start_mode.ratio_profile` on; a run-level flat start runs no
  projection). Non-empty, the ratio-profile
  candidate (PQ magnitudes scaled by the factors, angles kept) is measured
  after the DC and blend candidates and wins under the same rule (smallest
  residual 2-norm, at least 10 percent below the raw seed); a requested DC
  angle start (`requested_angle_mode = :dc`) excludes it like the blends.
  Empty (the default), nothing is built and the selection is unchanged.
- `dc_model=nothing`: A [`_ProjectionDcModel`](@ref) (the net's `Bbus` and `Pbusinj`
  from [`assemble_dc_bbus`](@ref), built by `_projection_dc_model`) so the DC candidate
  solves the same DC power flow as `rundcpf!`, phase-shifter injections included.
  Without it the candidate uses `imag(Ybus)` and the bus injections alone.

# Returns
- `Vector{ComplexF64}`: Selected projected start vector for the rectangular NR solve.
"""
function project_rectangular_start(
  Ybus,
  Vraw::Vector{ComplexF64},
  S::Vector{ComplexF64},
  bus_types::Vector{Symbol},
  Vset::Vector{Float64},
  slack_idx::Int;
  enabled::Bool = false,
  try_dc_start::Bool = true,
  try_blend_scan::Bool = true,
  branch_guard::Bool = true,
  measure_candidates::Bool = true,
  accept_unmeasured_dc_start::Bool = false,
  blend_lambdas::AbstractVector{<:Real} = [0.25, 0.5, 0.75],
  dc_angle_limit_deg::Float64 = 60.0,
  requested_angle_mode::Symbol = :classic,
  requested_voltage_mode::Symbol = :classic,
  verbose::Int = 0,
  performance_profile = nothing,
  dc_model::Union{Nothing,_ProjectionDcModel} = nothing,
  ratio_profile_factors::Vector{Float64} = Float64[],
)
  enabled || return Vraw
  # Projection is opt-in and must be numerically bounded by a positive angle cap.
  dc_angle_limit_deg > 0.0 || error("dc_angle_limit_deg must be > 0 (got $(dc_angle_limit_deg)).")

  t0 = time_ns()
  # Candidate scan always starts from the sanitized raw seed as baseline.
  candidate_count = 1
  raw = _perf_profile_time!(performance_profile, :start_projection_voltage_clipping) do
    _sanitize_rectangular_start(Vraw, bus_types, Vset, slack_idx)
  end
  best = raw
  best_name = :raw
  raw_m = measure_candidates ? _perf_profile_time!(performance_profile, :start_projection_mismatch_evaluation) do
    _start_candidate_mismatch(Ybus, raw, S, bus_types, Vset, slack_idx)
  end : (max = NaN, l2 = NaN)
  # *_mis are the max (reported fields), *_l2 the 2-norm (selection)
  raw_mis = raw_m.max
  raw_l2 = raw_m.l2
  best_mis = raw_mis
  best_l2 = raw_l2
  selection_reason = measure_candidates ? :raw_baseline : :candidate_mismatch_not_measured
  Vdc = nothing
  dc_mis = NaN
  dc_angle_required = requested_angle_mode === :dc
  dc_angle_start_built = false
  dc_angle_start_valid = false
  dc_angle_start_applied = false
  fallback_to_raw = false
  fallback_reason = missing
  best_blend_mis = NaN
  dc_l2 = NaN

  if try_dc_start || dc_angle_required
    Vdc = _perf_profile_time!(performance_profile, :start_projection_dc_start_construction) do
      _dc_angle_start_rectangular_profiled(Ybus, raw, S, bus_types, Vset, slack_idx; dc_angle_limit_deg = dc_angle_limit_deg, performance_profile = performance_profile, dc_model = dc_model)
    end
    dc_angle_start_built = true
    dc_angle_start_valid = all(isfinite, real.(Vdc)) && all(isfinite, imag.(Vdc))
    candidate_count += 1
    dc_m = measure_candidates ? _perf_profile_time!(performance_profile, :start_projection_mismatch_evaluation) do
      _start_candidate_mismatch(Ybus, Vdc, S, bus_types, Vset, slack_idx)
    end : (max = NaN, l2 = NaN)
    dc_mis = dc_m.max
    dc_l2 = dc_m.l2
    if dc_angle_required && dc_angle_start_valid && measure_candidates && isfinite(raw_l2) && isfinite(dc_l2) && !(dc_l2 < START_PROJECTION_MIN_IMPROVEMENT * raw_l2)
      # The requested DC angles are a start for cold seeds; a seed that is
      # already closer to the solution than the DC start (a solved state
      # from the case file, a previous run) is kept, otherwise the request
      # would replace a start that converges in two steps with one that may
      # not converge at all (case6495rte: 0.03 pu against 575 pu).
      best_name = :raw
      best_mis = raw_mis
      best_l2 = raw_l2
      fallback_to_raw = true
      fallback_reason = :raw_seed_closer_than_dc_start
      selection_reason = fallback_reason
    elseif dc_angle_required && dc_angle_start_valid
      best = Vdc
      best_name = :dc_start
      best_mis = dc_mis
      best_l2 = dc_l2
      dc_angle_start_applied = true
      selection_reason = :requested_dc_angle_start
    elseif dc_angle_required
      best_name = :explicit_fallback_raw
      best_mis = raw_mis
      fallback_to_raw = true
      fallback_reason = :invalid_dc_angle_start
      selection_reason = fallback_reason
    elseif measure_candidates && _start_candidate_wins(dc_l2, best_l2, raw_l2)
      best = Vdc
      best_name = :dc_start
      best_mis = dc_mis
      best_l2 = dc_l2
      selection_reason = isfinite(raw_l2) ? :finite_improvement : :finite_candidate_replaces_nonfinite_raw
    elseif !measure_candidates && accept_unmeasured_dc_start
      # Optional policy: prefer structured DC start even without mismatch evaluation.
      best = Vdc
      best_name = :dc_start
      selection_reason = :unmeasured_dc_start_forced
    end
  end

  if try_blend_scan && Vdc !== nothing
    _perf_profile_time!(performance_profile, :start_projection_blend_candidate_generation) do
      for λ_raw in blend_lambdas
        λ = Float64(λ_raw)
        Vblend = _blend_voltage_starts(raw, Vdc, λ, slack_idx)
        candidate_count += 1
        blend_m = measure_candidates ? _perf_profile_time!(performance_profile, :start_projection_mismatch_evaluation) do
          _start_candidate_mismatch(Ybus, Vblend, S, bus_types, Vset, slack_idx)
        end : (max = NaN, l2 = NaN)
        blend_mis = blend_m.max
        blend_l2 = blend_m.l2
        if isfinite(blend_mis) && (!isfinite(best_blend_mis) || blend_mis < best_blend_mis)
          best_blend_mis = blend_mis
        end
        if !dc_angle_required && measure_candidates && _start_candidate_wins(blend_l2, best_l2, raw_l2)
          best = Vblend
          best_name = Symbol("blend_", λ)
          best_mis = blend_mis
          best_l2 = blend_l2
          selection_reason = isfinite(raw_l2) ? :finite_improvement : :finite_candidate_replaces_nonfinite_raw
        end
      end
    end
  end

  # ratio-profile candidate (flat starts only; the caller passes the factors
  # only then). Measured like the DC and blend candidates and selected by the
  # same rule; a requested DC angle start keeps precedence, as it does over
  # the blends.
  ratio_mis = NaN
  ratio_l2 = NaN
  ratio_profile_built = false
  if !isempty(ratio_profile_factors)
    length(ratio_profile_factors) == length(raw) || throw(DimensionMismatch("ratio_profile_factors has $(length(ratio_profile_factors)) entries for $(length(raw)) buses."))
    Vratio = _ratio_profile_start(raw, ratio_profile_factors, bus_types, slack_idx)
    ratio_profile_built = true
    candidate_count += 1
    ratio_m = measure_candidates ? _perf_profile_time!(performance_profile, :start_projection_mismatch_evaluation) do
      _start_candidate_mismatch(Ybus, Vratio, S, bus_types, Vset, slack_idx)
    end : (max = NaN, l2 = NaN)
    ratio_mis = ratio_m.max
    ratio_l2 = ratio_m.l2
    if !dc_angle_required && measure_candidates && _start_candidate_wins(ratio_l2, best_l2, raw_l2)
      best = Vratio
      best_name = :ratio_profile
      best_mis = ratio_mis
      best_l2 = ratio_l2
      selection_reason = isfinite(raw_l2) ? :finite_improvement : :finite_candidate_replaces_nonfinite_raw
    end
  end

  if branch_guard
    _perf_profile_time!(performance_profile, :start_projection_branch_guard_checks) do
      # Final safety belt: never return a non-finite candidate into NR.
      # If a candidate became invalid, deterministically fall back to sanitized raw.
      if !all(isfinite, real.(best)) || !all(isfinite, imag.(best))
        best = raw
        best_name = dc_angle_required ? :explicit_fallback_raw : :raw
        best_mis = raw_mis
        best_l2 = raw_l2
        selection_reason = dc_angle_required ? :invalid_dc_angle_start : :nonfinite_selected_voltage
        fallback_to_raw = dc_angle_required
        fallback_reason = dc_angle_required ? :invalid_dc_angle_start : fallback_reason
        dc_angle_start_applied = false
      end
    end
  end

  if best_name === :raw && measure_candidates && selection_reason === :raw_baseline
    # Distinguish "raw chosen as initial baseline" from "raw won final comparison".
    selection_reason = :no_finite_improvement
  end
  reported_best_mis = isfinite(best_mis) ? best_mis : missing

  _perf_profile_time!(performance_profile, :start_projection_final_selection) do
    nothing
  end
  dc_clip_limit_deg = isfinite(_dc_candidate_angle_limit(dc_model, dc_angle_limit_deg)) ? dc_angle_limit_deg : Inf
  dc_quality = _dc_start_quality_diagnostics(Ybus, Vdc, raw_mis, dc_mis, slack_idx, dc_angle_limit_deg, dc_clip_limit_deg)
  # Which DC model the candidate solved: the net's Bbus with the phase-shift
  # injections (rundcpf!'s model) or the imag(Ybus) fallback of a net-less call.
  dc_model_name = dc_model === nothing ? :ybus_susceptance : :dc_bbus
  if performance_profile isa AbstractDict && Bool(get(performance_profile, :enabled, false))
    # Compact selection summary for diagnostics/UI without storing all candidate vectors.
    performance_profile[:start_projection_summary] = (
      selected = best_name,
      reason = selection_reason,
      candidates = candidate_count,
      best_mismatch = reported_best_mis,
      raw_mismatch = isfinite(raw_mis) ? raw_mis : missing,
      elapsed_s = (time_ns() - t0) / 1e9,
      requested_angle_mode = requested_angle_mode,
      requested_voltage_mode = requested_voltage_mode,
      dc_angle_start_built = dc_angle_start_built,
      dc_angle_start_valid = dc_angle_start_valid,
      dc_angle_start_applied = dc_angle_start_applied,
      selected_start_candidate = best_name,
      selection_reason = selection_reason,
      dc_mismatch = isfinite(dc_mis) ? dc_mis : missing,
      dc_model = dc_model_name,
      best_blend_mismatch = isfinite(best_blend_mis) ? best_blend_mis : missing,
      ratio_profile_built = ratio_profile_built,
      ratio_profile_mismatch = isfinite(ratio_mis) ? ratio_mis : missing,
      ratio_profile_mismatch_l2 = isfinite(ratio_l2) ? ratio_l2 : missing,
      projected_mismatch = reported_best_mis,
      fallback_to_raw = fallback_to_raw,
      fallback_reason = fallback_reason,
      raw_fallback_reason = fallback_reason,
      start_projection_mismatch_before = isfinite(raw_mis) ? raw_mis : missing,
      start_projection_mismatch_after = reported_best_mis,
      # the selection compares residual 2-norms (#465); the *_mismatch
      # fields above stay the max of the same residual
      selection_metric = :l2_norm,
      raw_mismatch_l2 = isfinite(raw_l2) ? raw_l2 : missing,
      dc_mismatch_l2 = isfinite(dc_l2) ? dc_l2 : missing,
      best_mismatch_l2 = isfinite(best_l2) ? best_l2 : missing,
      dc_quality...,
    )
  end

  if verbose > 0
    @info "start projection selected $(best_name)" requested_angle_mode = requested_angle_mode requested_voltage_mode = requested_voltage_mode reason = selection_reason raw_mismatch = (isfinite(raw_mis) ? raw_mis : missing) dc_mismatch = (isfinite(dc_mis) ? dc_mis : missing) dc_model = dc_model_name projected_mismatch = reported_best_mis dc_angle_start_built = dc_angle_start_built dc_angle_start_valid = dc_angle_start_valid dc_angle_start_applied = dc_angle_start_applied fallback_to_raw = fallback_to_raw fallback_reason = fallback_reason dc_angle_spread_deg = dc_quality.dc_angle_spread_deg dc_max_branch_angle_deg = dc_quality.dc_max_branch_angle_deg dc_mismatch_ratio_vs_raw = dc_quality.dc_mismatch_ratio_vs_raw
  end
  return best
end
