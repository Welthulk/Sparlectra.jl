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

# file: src/batch/scenario/outage_solver.jl
# purpose: the outage solver of the scenario engine. It solves an outage on
#          plain arrays taken once from the solved base case: the admittance
#          entries of the outaged branch are taken out and put back, the
#          Newton steps run on the block factorization of block_lu.jl, the
#          Q limits go through the active set function of the power flow. The
#          Newton iterates are those of `runpf!`, so a case ends on the same
#          solution. What it does not model (`_solve_outage!` returns
#          nothing) runs on the working copy through `runpf!` as before.

# The solver keywords of a batch by what they mean here. An unknown keyword
# or a value outside this table keeps the whole batch on `runpf!`.
# - options of the linear algebra: they change how a step is computed, not
#   the step
const _OUTAGE_KW_LINEAR = Symbol[:power_mode, :power_mode_lu, :jacobian_reuse, :jacobian_reuse_min_reduction, :jacobian_reuse_max_steps, :jacobian_fixed_pattern, :jacobian_fixed_pattern_min_buses,
  :linear_solver, :rectangular_workspace_reuse, :rectangular_preallocate_workspace, :rectangular_workspace_min_buses]
# - options without an effect on the result of a case (reports, reference
#   choice of the base case, thresholds of checks that only warn)
const _OUTAGE_KW_NEUTRAL = Symbol[:auto_slack, :islands_enabled, :islands_mode, :islands_reference_policy, :islands_diagnostic_continue_after_failure, :islands_parallel_enabled, :islands_parallel_max_tasks,
  :islands_parallel_min_work_items, :islands_parallel_min_buses, :pv_table_rows, :method, :autodamp_min, :qlimit_guard_log, :qlimit_lock_reason, :qlimit_max_outer, :wrong_branch_min_vm_pu, :wrong_branch_max_vm_pu,
  :wrong_branch_max_angle_spread_deg, :wrong_branch_max_branch_angle_deg, :wrong_branch_min_low_vm_count, :wrong_branch_min_vn_kV, :wrong_branch_low_vm_share, :wrong_branch_max_bus_angle_deg,
  :wrong_branch_max_plain_steps, :wrong_branch_collapse_vm_pu, :wrong_branch_max_reference_branch_angle_deg, :wrong_branch_rescue_max_attempts]
# - options that are read below
const _OUTAGE_KW_READ = Symbol[:damp, :autodamp, :newton_update, :qlimits_enabled, :qlimit_warm_clamps, :qlimit_start_iter, :qlimit_start_mode, :qlimit_auto_q_delta_pu, :qlimit_guard, :qlimit_guard_min_q_range_pu,
  :qlimit_guard_zero_range_mode, :qlimit_guard_narrow_range_mode, :qlimit_guard_max_switches, :qlimit_guard_accept_bounded_violations, :qlimit_guard_max_remaining_violations,
  :qlimit_guard_freeze_after_repeated_switching, :qlimit_guard_violation_mode, :qlimit_guard_violation_threshold_pct, :lock_pv_to_pq_buses, :distributed_slack_enabled, :distributed_slack_p_mode,
  :distributed_slack_respect_p_limits, :distributed_slack_fallback, :distributed_slack_weights]
# - options that must have the named value
_outage_kw_required(k::Symbol, v)::Bool =
  k in (:merit_enabled, :trust_region_enabled, :start_projection, :start_current_iteration_enabled, :apslf_start_enabled, :start_rotate_behind_pst, :start_projection_ratio_profile, :opt_flatstart, :wrong_branch_rescue, :validate_limits_after_pf) ? v === false :
  k === :qlimit_mode ? v === :switch_to_pq :
  k === :qlimit_enforcement_mode ? _canonical_qlimit_enforcement_mode(v) === :active_set :
  k === :wrong_branch_detection ? v in (:warn, :off) :
  k === :qlimit_trace_buses ? isempty(v) :
  k === :performance_profile ? v === nothing : false

# the keyword that keeps the batch on `runpf!`, or nothing
function _outage_kw_unsupported(pf_kwargs)::Union{Nothing,Symbol}
  for (k, v) in pairs(pf_kwargs)
    (k in _OUTAGE_KW_LINEAR || k in _OUTAGE_KW_NEUTRAL || k in _OUTAGE_KW_READ) && continue
    _outage_kw_required(k, v) || return k
  end
  return nothing
end

# the solver options of a batch with concrete types
struct _OutageOptions
  maxiter::Int
  tol::Float64
  damp::Float64
  autodamp::Bool
  polar::Bool
  qlimits::Bool
  start_iter::Int
  start_mode::Symbol
  auto_delta::Float64
  guard::Bool
  guard_min_range::Float64
  guard_zero_mode::Symbol
  guard_narrow_mode::Symbol
  max_switches::Int
  freeze::Bool
  accept_bounded::Bool
  max_remaining::Int
  violation_mode::Symbol
  violation_pct::Float64
  cooldown::Int
  q_hyst::Float64
  v_hyst::Float64
  final_accept::Float64
  dslack_imported::Bool
  dslack_p_limits::Bool
end

function _OutageOptions(net::Net, maxiter::Int, tol::Float64, pf_kwargs)
  q = DEFAULT_QLIMIT_CONFIG
  kw(k, default) = get(pf_kwargs, k, default)
  start_mode = kw(:qlimit_start_mode, q.start_mode)
  return _OutageOptions(maxiter, tol, Float64(kw(:damp, 1.0)), kw(:autodamp, false), kw(:newton_update, DEFAULT_NEWTON_UPDATE) === :polar, kw(:qlimits_enabled, true), kw(:qlimit_start_iter, q.start_iter),
    start_mode === :auto_q_delta ? :auto : start_mode, kw(:qlimit_auto_q_delta_pu, q.auto_q_delta_pu), kw(:qlimit_guard, q.guard), kw(:qlimit_guard_min_q_range_pu, q.guard_min_q_range_pu), kw(:qlimit_guard_zero_range_mode, q.guard_zero_range_mode),
    kw(:qlimit_guard_narrow_range_mode, q.guard_narrow_range_mode), kw(:qlimit_guard_max_switches, q.guard_max_switches), kw(:qlimit_guard_freeze_after_repeated_switching, q.guard_freeze_after_repeated_switching),
    kw(:qlimit_guard_accept_bounded_violations, q.guard_accept_bounded_violations), kw(:qlimit_guard_max_remaining_violations, q.guard_max_remaining_violations), kw(:qlimit_guard_violation_mode, q.guard_violation_mode),
    kw(:qlimit_guard_violation_threshold_pct, q.guard_violation_threshold_pct), net.cooldown_iters, net.q_hyst_pu, net.reenable_v_hyst_pu, max(net.final_q_accept_pu, net.q_hyst_pu), kw(:distributed_slack_p_mode, :pg_weighted) === :imported,
    kw(:distributed_slack_respect_p_limits, true))
end

# The active set a solve starts from: which buses are PV, their injections
# and the clamps already in the Q-limit log (guard, lock list, warm active
# set), all by position.
struct _OutageStart
  pv::Vector{Bool}
  S::Vector{ComplexF64}
  clamps::Vector{Tuple{Int,Symbol}}
end

# The generators and loads of the template by position in prosumpsVec, for
# the outage of a unit: powers in MW and MVAr, a missing limit is infinite,
# a missing voltage setpoint NaN.
struct _OutageUnits
  bus::Vector{Int}
  generator::Vector{Bool}
  regulating::Vector{Bool}
  slack::Vector{Bool}
  p::Vector{Float64}
  q::Vector{Float64}
  qmin::Vector{Float64}
  qmax::Vector{Float64}
  vm::Vector{Float64}
end

function _OutageUnits(net::Net)
  us = net.prosumpsVec
  return _OutageUnits(Int[getPosumerBusIndex(u) for u in us], Bool[isGenerator(u) for u in us], Bool[isRegulating(u) for u in us], Bool[isSlack(u) for u in us], Float64[something(u.pVal, 0.0) for u in us], Float64[something(u.qVal, 0.0) for u in us],
    Float64[something(u.minQ, -Inf) for u in us], Float64[something(u.maxQ, Inf) for u in us], Float64[something(u.vm_pu, NaN) for u in us])
end

# A bus whose injection depends on its voltage: position, the units behind it
# (all of them, by position in prosumpsVec) and its shunts modelled as an
# injection. Only buses without a regulating unit, which stay PQ.
struct _OutageControlled
  pos::Int
  units::Vector{Tuple{Int,ProSumer}}
  shunts::Vector{ComplexF64}
end

"""
    OutageIsland

One synchronous island of the solved base case as arrays in elimination
order: positions `1:m` are the buses with unknown voltage, `m + 1` is the
reference. Closed links are contracted, `members[p]` names the buses of the
template behind position `p`. The admittance matrix is stored by rows, with
the reference row last; `warm` and `cold` are the active sets of a start
with and without the clamps of the base case, `factor0` the factorization of
the first Newton step of a warm start.
"""
struct OutageIsland
  m::Int
  members::Vector{Vector{Int}}
  buses::Vector{Tuple{Int,Int}}       # every bus of positions 1:m with its position
  units::Vector{Vector{Int}}          # generators and loads of a position, by position in prosumpsVec
  yptr::Vector{Int}
  ycol::Vector{Int}
  y::Vector{ComplexF64}
  ydiag::Vector{Int}
  jpos::Vector{Int}                   # y entry -> block of the Jacobian, 0 for the reference row and column
  pattern::BlockPattern
  sym::BlockLuSymbolic
  factor0::BlockLuFactor
  V0::Vector{ComplexF64}              # the solved base case, reference included
  Vguard::Vector{ComplexF64}          # V0 with the start voltages of the guarded buses
  warm::_OutageStart
  cold::_OutageStart
  guarded::Vector{Int}
  pv_orig::Vector{Bool}
  narrow::Vector{Bool}
  Vset::Vector{Float64}
  Vfallback::Vector{Float64}
  qmin::Vector{Float64}
  qmax::Vector{Float64}
  qload::Vector{Float64}
  warm_side::Vector{Symbol}           # clamp of the base case by position, :none without
  cold_changed::Vector{Int}           # positions of another type in the cold start
  locked::Vector{Bool}
  has_partial::Vector{Bool}           # a branch open at one end only is connected here
  alpha::Vector{Float64}              # distributed slack participation, empty without
  shares::Vector{Tuple{Int,Int,Float64}}  # participating units: unit, position, weight
  Sref::Float64                       # scheduled P of the reference bus
  controlled::Vector{_OutageControlled}
  adjptr::Vector{Int}
  adjpos::Vector{Int}
  adjbranch::Vector{Int}
end

"""
    OutageSolver

The islands of a batch with the branch data and the bus lists its results
are read from (see [`OutageIsland`](@ref)). Shared read-only by all workers.
"""
struct OutageSolver
  islands::Vector{OutageIsland}
  island_of::Vector{Int}              # template bus -> island, 0: isolated or alone
  position_of::Vector{Int}            # template bus -> position in its island
  options::_OutageOptions
  units::_OutageUnits
  prosumers::Vector{ProSumer}         # those of the template, for the choice of a reference
  units_ok::Vector{Bool}              # by island: the bus states rebuilt from the units match the solver's
  baseMVA::Float64
  bridges::Set{Int}
  # the islands an outage does not touch end on the base case again; these
  # are the iterations `runpf!` counts for them, from either start
  iterations_warm::Vector{Int}
  iterations_cold::Vector{Int}
  cold_ok::Bool
  island_count::Int
  branch_ends::Vector{Tuple{Int,Int}} # template buses of a closed branch, (0, 0) otherwise
  branch_y::Vector{NTuple{4,ComplexF64}}
  branch_shunts::Dict{Int,Vector{Tuple{Int,ComplexF64}}}
  V::Vector{ComplexF64}               # base voltages per template bus, 0 at isolated buses
  checked_buses::Vector{Int}          # buses of the voltage band: not isolated, no star point
  stars::Set{Int}
  bus_names::Vector{String}
  bus_units::Vector{Vector{Int}}
  # rated branches in service: index, ends, admittances, rating in MVA
  rated::Vector{Int}
  rated_ends::Vector{Tuple{Int,Int}}
  rated_y::Vector{NTuple{4,ComplexF64}}
  rating::Vector{Float64}
  couplers::Vector{CouplerGroup}      # couplers with a current limit
end

# work arrays of one island on one worker
mutable struct _IslandWork
  y::Vector{ComplexF64}
  V::Vector{ComplexF64}
  I::Vector{ComplexF64}
  Sc::Vector{ComplexF64}
  S::Vector{ComplexF64}
  pv::Vector{Bool}
  pv_orig::Vector{Bool}
  narrow::Vector{Bool}
  dead::Vector{Bool}
  Vset::Vector{Float64}
  qmin::Vector{Float64}
  qmax::Vector{Float64}
  alpha::Vector{Float64}
  q::Vector{Float64}
  q_prev::Vector{Float64}
  jac::Vector{_Block}
  row::Vector{_Block}
  first::BlockLuFactor
  factor::BlockLuFactor
  x::Vector{NTuple{2,Float64}}
  xl::Vector{NTuple{2,Float64}}
  guards::Vector{Int}
  touched::Vector{Int}
  changed::Vector{Int}
  rows::Vector{Int}
  mark::Vector{Bool}
  lock_mask::BitVector
  ref::Int                            # position of the reference and its scheduled P
  Sref::Float64
  lambda::Float64                     # of the distributed slack
  dP::Vector{Float64}                 # d(specified P, Q)/d|V| of the voltage-dependent buses
  dQ::Vector{Float64}
  removed::Vector{Int}                # units out of service in this solve
  hits::Vector{Int}                   # Q-limit hits per bus, zero between uses
  log::Net                            # carries the Q-limit log of the active set, nothing else
end

function _IslandWork(isl::OutageIsland, baseMVA::Float64)
  m = isl.m
  return _IslandWork(copy(isl.y), copy(isl.V0), zeros(ComplexF64, m + 1), zeros(ComplexF64, m + 1), copy(isl.warm.S), copy(isl.warm.pv), copy(isl.pv_orig), copy(isl.narrow), fill(false, m), copy(isl.Vset), copy(isl.qmin), copy(isl.qmax),
    copy(isl.alpha), fill(NaN, m), fill(NaN, m), Vector{_Block}(undef, length(isl.pattern.col)), Vector{_Block}(undef, m), copy(isl.factor0), BlockLuFactor(isl.sym), Vector{NTuple{2,Float64}}(undef, m), Vector{NTuple{2,Float64}}(undef, m),
    copy(isl.guarded), Int[], Int[], Int[], fill(false, m), falses(m), m + 1, isl.Sref, 0.0, zeros(m), zeros(m), Int[], zeros(Int, m), Net(name = "outage", baseMVA = baseMVA))
end

"""
    OutageWork

The work arrays of one worker of a batch, one [`OutageIsland`](@ref) each,
created when an outage first touches the island.
"""
mutable struct OutageWork
  islands::Vector{Union{Nothing,_IslandWork}}
  V::Vector{ComplexF64}
end

OutageWork(s::OutageSolver) = OutageWork(Union{Nothing,_IslandWork}[nothing for _ in s.islands], copy(s.V))

# --- one island: residual, Jacobian, Newton ------------------------------------

# currents and injections of the iterate; the reference row last
function _outage_injections!(w::_IslandWork, isl::OutageIsland)
  yptr, ycol, y, V, I, Sc = isl.yptr, isl.ycol, w.y, w.V, w.I, w.Sc
  @inbounds for i in 1:(isl.m+1)
    cur = 0.0 + 0.0im
    for q in yptr[i]:(yptr[i+1]-1)
      cur += y[q] * V[ycol[q]]
    end
    I[i] = cur
    Sc[i] = V[i] * conj(cur)
  end
  isempty(isl.controlled) || _outage_controlled!(w, isl)
  return nothing
end

# The specified injection of the buses with Q(U) or P(U) units or shunts
# modelled as an injection at the voltage of the iterate, with its
# derivative: the terms of buildControlledSVec.
function _outage_controlled!(w::_IslandWork, isl::OutageIsland)
  base = w.log.baseMVA
  for c in isl.controlled
    i = c.pos
    w.dead[i] && continue
    vm = abs(w.V[i])
    vm_safe = _safe_vm(vm)
    S = 0.0 + 0.0im
    dP = dQ = 0.0
    for (k, ps) in c.units
      k in w.removed && continue
      sign = isGenerator(ps) ? 1.0 : -1.0
      p, dp = something(ps.pVal, 0.0) / base, 0.0
      q, dq = something(ps.qVal, 0.0) / base, 0.0
      has_pu_controller(ps) && ((p, dp) = evaluate_controller(ps.puController, vm_safe))
      has_qu_controller(ps) && ((q, dq) = evaluate_controller(ps.quController, vm_safe))
      S += ComplexF64(sign * p, sign * q)
      dP += sign * dp
      dQ += sign * dq
    end
    for y in c.shunts
      S -= vm^2 * conj(y)
      dS = -2.0 * vm_safe * conj(y)
      dP += real(dS)
      dQ += imag(dS)
    end
    w.S[i] = S
    w.dP[i] = dP
    w.dQ[i] = dQ
  end
  return nothing
end

# The largest residual, the same rows as the solver's mismatch: P and Q of a
# PQ bus, P and the voltage magnitude of a PV bus, with a distributed slack
# the P of the reference bus. NaN when an entry is not finite.
function _outage_residual(w::_IslandWork, isl::OutageIsland, lambda::Float64)::Float64
  worst = 0.0
  dslack = !isempty(w.alpha)
  @inbounds for i in 1:isl.m
    w.dead[i] && continue
    dp = real(w.Sc[i]) - real(w.S[i])
    dslack && (dp -= w.alpha[i] * lambda)
    dq = w.pv[i] ? abs(w.V[i]) - w.Vset[i] : imag(w.Sc[i]) - imag(w.S[i])
    a = max(abs(dp), abs(dq))
    isfinite(a) || return NaN
    a > worst && (worst = a)
  end
  if dslack
    a = abs(real(w.Sc[w.ref]) - w.Sref - w.alpha[w.ref] * lambda)
    isfinite(a) || return NaN
    worst = max(worst, a)
  end
  return worst
end

# The Jacobian blocks of row i in polar steps: unknowns (angle, relative
# magnitude), rows (P, Q) of a PQ bus and (P, |V|) of a PV bus. The step
# dV = V (a + jb) is the solver's tangent step written in polar form.
@inline function _outage_jacobian_row!(w::_IslandWork, isl::OutageIsland, i::Int)
  @inbounds begin
    if w.dead[i]
      for q in isl.pattern.ptr[i]:(isl.pattern.ptr[i+1]-1)
        w.jac[q] = _ZERO_BLOCK
      end
      w.jac[isl.pattern.diag[i]] = _UNIT_BLOCK
      return nothing
    end
    pv = w.pv[i]
    vi = w.V[i]
    for q in isl.yptr[i]:(isl.yptr[i+1]-1)
      jp = isl.jpos[q]
      jp == 0 && continue
      t = vi * conj(w.y[q] * w.V[isl.ycol[q]])
      re, im_ = real(t), imag(t)
      w.jac[jp] = pv ? (im_, re, 0.0, 0.0) : (im_, re, -re, im_)
    end
    d = isl.pattern.diag[i]
    b = w.jac[d]
    p, q = real(w.Sc[i]), imag(w.Sc[i])
    # dP and dQ are zero except at a bus with a voltage-dependent injection
    w.jac[d] = pv ? (b[1] - q, b[2] + p, 0.0, abs(vi)) : (b[1] - q, b[2] + p - w.dP[i] * abs(vi), b[3] + p, b[4] + q - w.dQ[i] * abs(vi))
  end
  return nothing
end

# One Newton step from the current iterate with factorization `f`; returns
# the lambda step of a distributed slack (0 without).
function _outage_step!(w::_IslandWork, isl::OutageIsland, o::_OutageOptions, f::BlockLuFactor, lambda::Float64)::Float64
  m = isl.m
  x = w.x
  dslack = !isempty(w.alpha)
  @inbounds for i in 1:m
    if w.dead[i]
      x[i] = (0.0, 0.0)
      continue
    end
    dp = real(w.Sc[i]) - real(w.S[i])
    dslack && (dp -= w.alpha[i] * lambda)
    dq = w.pv[i] ? abs(w.V[i]) - w.Vset[i] : imag(w.Sc[i]) - imag(w.S[i])
    x[i] = (-dp, -dq)
  end
  _block_solve!(x, f, isl.sym)
  dlambda = 0.0
  if dslack
    # the system bordered by lambda: a second solve with the participation
    # column, then the P row of the reference gives lambda
    xl = w.xl
    @inbounds for i in 1:m
      xl[i] = (w.dead[i] ? 0.0 : w.alpha[i], 0.0)
    end
    _block_solve!(xl, f, isl.sym)
    r1 = 0.0
    r2 = 0.0
    vr = w.V[w.ref]
    @inbounds for q in isl.yptr[w.ref]:(isl.yptr[w.ref+1]-1)
      j = isl.ycol[q]
      j > m && continue
      t = vr * conj(w.y[q] * w.V[j])
      r1 += imag(t) * x[j][1] + real(t) * x[j][2]
      r2 += imag(t) * xl[j][1] + real(t) * xl[j][2]
    end
    fref = real(w.Sc[w.ref]) - w.Sref - w.alpha[w.ref] * lambda
    dlambda = (-fref - r1) / (r2 - w.alpha[w.ref])
    @inbounds for i in 1:m
      x[i] = (x[i][1] + dlambda * xl[i][1], x[i][2] + dlambda * xl[i][2])
    end
  end
  damp = o.damp
  @inbounds for i in 1:m
    w.dead[i] && continue
    b, a = x[i]
    w.V[i] = o.polar ? w.V[i] * (1.0 + damp * a) * cis(damp * b) : w.V[i] + w.V[i] * ComplexF64(damp * a, damp * b)
  end
  return dlambda * damp
end

# Q-limit handling of one iteration, the gate and the active set of the
# solver (_handle_rectangular_qlimit_iteration!). Returns whether a bus
# switched.
function _outage_qlimits!(w::_IslandWork, isl::OutageIsland, o::_OutageOptions, it::Int, converged_now::Bool)::Bool
  m = isl.m
  q, q_prev = w.q, w.q_prev
  @inbounds for i in 1:m
    q[i] = w.pv[i] ? imag(w.Sc[i]) + isl.qload[i] : NaN
  end
  ready = converged_now || (o.start_mode !== :auto && it >= o.start_iter)
  if !ready && o.start_mode !== :iteration
    delta = 0.0
    compared = false
    @inbounds for i in 1:m
      if isfinite(q[i]) && isfinite(q_prev[i])
        delta = max(delta, abs(q[i] - q_prev[i]))
        compared = true
      end
    end
    ready = compared && delta <= o.auto_delta
  end
  copyto!(q_prev, q)
  ready || return false
  changed, reenabled = active_set_q_limits!(
    w.log,
    it,
    m;
    qmin_pu = w.qmin,
    qmax_pu = w.qmax,
    pv_orig_mask = w.pv_orig,
    allow_reenable = o.cooldown > 0 || o.q_hyst > 0.0,
    q_hyst_pu = o.q_hyst,
    cooldown_iters = o.cooldown,
    get_vm_pu = bus -> abs(w.V[bus]),
    get_vset_pu = bus -> w.Vset[bus],
    v_hyst_pu = o.v_hyst,
    converged_iterate = converged_now,
    narrow_band_mask = w.narrow,
    get_qreq_pu = bus -> imag(w.Sc[bus]) + isl.qload[bus],
    is_pv = bus -> w.pv[bus],
    make_pq! = (bus, qclamp, side) -> begin
      w.pv[bus] = false
      w.S[bus] = ComplexF64(real(w.S[bus]), qclamp - isl.qload[bus])
    end,
    make_pv! = bus -> (w.pv[bus] = true),
    qlimit_guard_max_switches = o.max_switches,
    qlimit_guard_freeze_after_repeated_switching = o.freeze,
    qlimit_guard_violation_mode = o.violation_mode,
    qlimit_guard_violation_threshold_pct = o.violation_pct,
    lock_mask_buffer = w.lock_mask,
  )
  return changed || reenabled
end

# the final Q-limit check and the switching limit of the solver on a
# converged iterate: true when the solver would accept the case
function _outage_accepted(w::_IslandWork, isl::OutageIsland, o::_OutageOptions)::Bool
  o.qlimits || return true
  violations = 0
  @inbounds for i in 1:isl.m
    w.pv[i] || continue
    q = imag(w.Sc[i]) + isl.qload[i]
    dev = isfinite(w.qmax[i]) && q > w.qmax[i] + o.tol ? q - w.qmax[i] : isfinite(w.qmin[i]) && q < w.qmin[i] - o.tol ? w.qmin[i] - q : 0.0
    dev > max(o.tol, o.q_hyst, o.final_accept) && (violations += 1)
  end
  violations == 0 || (o.accept_bounded && violations <= o.max_remaining) || return false
  o.freeze || return true
  limit = max(o.max_switches, 1)
  # qlimit_switch_counts, without building its table for every outage
  worst = 0
  for entry in w.log.qLimitLog
    ev = entry::QLimitEvent
    ev.kind === :hit || continue
    worst = max(worst, w.hits[ev.bus] += 1)
  end
  fill!(w.hits, 0)
  return worst < limit
end

# Newton on one island from the prepared start in `w`. `partial` says that
# the first Jacobian differs from that of the base case only at the buses in
# `w.changed`; `rows` (ascending) restricts the solve to these positions when
# all others are held. Returns (status, iterations): :converged, :failed (the solver
# would end without a solution as well) or :unsure (left to the solver).
function _outage_newton!(w::_IslandWork, isl::OutageIsland, o::_OutageOptions, partial::Bool, rows::AbstractVector{Int} = 1:isl.m)::Tuple{Symbol,Int}
  lambda = 0.0
  previous = Inf
  for it in 1:o.maxiter
    _outage_injections!(w, isl)
    worst = _outage_residual(w, isl, lambda)
    isfinite(worst) || return (:failed, it)
    # a damped solver halves a step that does not reduce the residual
    (o.autodamp && it > 1 && worst >= previous) && return (:unsure, it)
    converged_now = worst <= o.tol
    switched = o.qlimits && _outage_qlimits!(w, isl, o, it, converged_now)
    if switched
      worst = _outage_residual(w, isl, lambda)
      partial = false
    elseif converged_now
      w.lambda = lambda
      return (_outage_accepted(w, isl, o) ? :converged : :failed, it)
    end
    previous = worst
    if partial && it == 1
      # the rows of the base factorization that depend on the changed buses
      dependent = _block_dependent_rows!(w.rows, isl.sym, w.changed, w.mark)
      for i in dependent
        # the Jacobian of an unchanged row above a changed one is that of
        # the base case, computed again here because no copy of it is kept
        _outage_jacobian_row!(w, isl, i)
      end
      ok = _block_factor_rows!(w.first, isl.sym, isl.pattern, w.jac, w.row, dependent)
      ok && (lambda += _outage_step!(w, isl, o, w.first, lambda))
      _block_copy_rows!(w.first, isl.factor0, isl.sym, dependent)
      ok || return (:unsure, it)
    else
      for i in rows
        _outage_jacobian_row!(w, isl, i)
      end
      _block_factor_rows!(w.factor, isl.sym, isl.pattern, w.jac, w.row, rows) || return (:unsure, it)
      lambda += _outage_step!(w, isl, o, w.factor, lambda)
    end
  end
  return (:failed, o.maxiter)
end

# Start voltages of the guarded buses (zero Q range, run as PQ): Jacobi
# sweeps on their own equations with every other bus fixed, as
# _start_guarded_buses_from_fixed_injection! does. A bus whose start differs
# from the one the base factorization was built on goes into `w.changed`
# with its neighbours.
function _outage_guard_start!(w::_IslandWork, isl::OutageIsland; max_sweeps::Int = 10, tol::Float64 = 1e-10)
  V = w.V
  next = Vector{ComplexF64}(undef, length(w.guards))
  for _ in 1:max_sweeps
    isempty(next) && break
    worst = 0.0
    @inbounds for (k, b) in enumerate(w.guards)
      next[k] = V[b]
      ybb = w.y[isl.ydiag[b]]
      ybb == 0 && continue
      others = -ybb * V[b]
      for q in isl.yptr[b]:(isl.yptr[b+1]-1)
        others += w.y[q] * V[isl.ycol[q]]
      end
      Vn = (conj(w.S[b]) / conj(V[b]) - others) / ybb
      (isfinite(real(Vn)) && isfinite(imag(Vn)) && abs(Vn) > 0.0) || continue
      worst = max(worst, abs(Vn - V[b]))
      next[k] = Vn
    end
    @inbounds for (k, b) in enumerate(w.guards)
      V[b] = next[k]
    end
    worst < tol && break
  end
  for list in (isl.guarded, w.guards), b in list
    (w.dead[b] || abs(V[b] - isl.Vguard[b]) <= 1.0e-9) && continue
    push!(w.changed, b)
    for q in isl.yptr[b]:(isl.yptr[b+1]-1)
      j = isl.ycol[q]
      (j <= isl.m && j != b) && push!(w.changed, j)
    end
  end
  return nothing
end

# set the work arrays to the start of a solve without an outage
function _outage_reset!(w::_IslandWork, isl::OutageIsland, start::_OutageStart)
  copyto!(w.V, isl.V0)
  copyto!(w.S, start.S)
  copyto!(w.pv, start.pv)
  copyto!(w.pv_orig, isl.pv_orig)
  copyto!(w.narrow, isl.narrow)
  copyto!(w.Vset, isl.Vset)
  copyto!(w.qmin, isl.qmin)
  copyto!(w.qmax, isl.qmax)
  copyto!(w.alpha, isl.alpha)
  w.ref = isl.m + 1
  w.Sref = isl.Sref
  fill!(w.dead, false)
  fill!(w.q_prev, NaN)
  copy!(w.guards, isl.guarded)
  empty!(w.changed)
  empty!(w.removed)
  empty!(w.log.qLimitLog)
  empty!(w.log.qLimitEvents)
  for (bus, side) in start.clamps
    logQLimitHit!(w.log, 0, bus, side)
  end
  return w
end

# --- an outage on one island ----------------------------------------------------

# State of a bus rebuilt from its units without those in `removed`, by the
# rules of the power flow: the injection (buildComplexSVec), the type
# (refreshBusTypesFromProsumers!), the voltage setpoint of the first
# regulating unit (_bus_voltage_setpoints_from_prosumers) and the Q band
# (_buildQLimits!, without Q(U) units, which the solver does not take).
function _outage_bus_state(u::_OutageUnits, units::Vector{Int}, removed::Vector{Int}, baseMVA::Float64, fallback_vm::Float64)
  pgen = qgen = pload = qload = 0.0
  regulating = slack = seen = false
  vset = NaN
  for k in units
    k in removed && continue
    if u.generator[k]
      pgen += u.p[k]
      qgen += u.q[k]
      u.slack[k] && (slack = true)
      if u.regulating[k]
        regulating = true
        isnan(vset) && (vset = u.vm[k])
      end
    else
      pload += u.p[k]
      qload += u.q[k]
    end
  end
  qmin, qmax = Inf, -Inf
  held = regulating || slack
  for k in units
    (k in removed || !u.generator[k]) && continue
    if !seen
      seen = true
      qmin = qmax = 0.0
    end
    if held && !u.regulating[k] && !u.slack[k]
      qmin += u.q[k] / baseMVA
      qmax += u.q[k] / baseMVA
    else
      qmin += u.qmin[k] / baseMVA
      qmax += u.qmax[k] / baseMVA
    end
  end
  S = ComplexF64((pgen - pload) / baseMVA, (qgen - qload) / baseMVA)
  return (; S, pv = regulating && !slack, slack, vset = isnan(vset) ? fallback_vm : vset, qmin = isnan(qmin) ? -Inf : qmin, qmax = isnan(qmax) ? Inf : qmax)
end

# forget the clamp a start carries for a bus
function _outage_unclamp!(w::_IslandWork, p::Int)
  haskey(w.log.qLimitEvents, p) || return nothing
  delete!(w.log.qLimitEvents, p)
  filter!(ev -> ev.bus != p, w.log.qLimitLog)
  return nothing
end

# The bus at position p after its units `removed` left: injection, type and
# band from the remaining units, then the guard and the clamp of the base
# case, in the order of the solver.
function _outage_remove_units!(w::_IslandWork, isl::OutageIsland, s::OutageSolver, p::Int, removed::Vector{Int}, cold::Bool)
  o = s.options
  st = _outage_bus_state(s.units, isl.units[p], removed, s.baseMVA, isl.Vfallback[p])
  _outage_unclamp!(w, p)
  filter!(!=(p), w.guards)
  w.S[p] = st.S
  w.pv[p] = st.pv
  w.Vset[p] = st.vset
  w.qmin[p] = st.qmin
  w.qmax[p] = st.qmax
  w.narrow[p] = false
  if o.qlimits && o.guard && w.pv[p] && isfinite(st.qmin) && isfinite(st.qmax) && abs(st.qmax - st.qmin) < o.guard_min_range
    zero_range = abs(st.qmax - st.qmin) <= eps(Float64)
    mode = zero_range ? o.guard_zero_mode : o.guard_narrow_mode
    if !zero_range && mode === :lock_pq
      w.narrow[p] = true
    elseif mode in (:lock_pq, :prefer_pq)
      q = 0.5 * (st.qmin + st.qmax)
      w.pv[p] = false
      w.S[p] = ComplexF64(real(st.S), q - isl.qload[p])
      logQLimitHit!(w.log, 0, p, q >= 0.0 ? :max : :min)
      push!(w.guards, p)
    end
  end
  w.pv_orig[p] = w.pv[p]
  if o.qlimits && !cold && w.pv[p] && isl.warm_side[p] !== :none
    side = isl.warm_side[p]
    q = side === :max ? w.qmax[p] : w.qmin[p]
    if isfinite(q)
      w.pv[p] = false
      w.S[p] = ComplexF64(real(w.S[p]), q - isl.qload[p])
      logQLimitHit!(w.log, 0, p, side)
    end
  end
  push!(w.changed, p)
  return nothing
end

# Participation of the distributed slack without the units in `removed`, for
# the positions `left` accepts; false when nothing is left.
function _outage_participation!(left, w::_IslandWork, isl::OutageIsland, removed::Vector{Int})::Bool
  takes_part(share) = !(share[1] in removed) && left(share[2])
  any(takes_part, isl.shares) || return false
  total = sum(share[3] for share in isl.shares if takes_part(share))
  fill!(w.alpha, 0.0)
  for share in isl.shares
    takes_part(share) && (w.alpha[share[2]] += share[3] / total)
  end
  return true
end

# the warning of the power flow for units whose share leaves their P limits
function _outage_warn_p_limits(w::_IslandWork, isl::OutageIsland, s::OutageSolver, removed::Vector{Int})
  takes_part(share) = !(share[1] in removed) && w.alpha[share[2]] != 0.0
  total = sum(share[3] for share in isl.shares if takes_part(share); init = 0.0)
  for share in isl.shares
    takes_part(share) || continue
    _warn_participant_p_limits(s.prosumers[share[1]], s.bus_names[s.units.bus[share[1]]], share[1], share[3] / total * w.lambda * s.baseMVA)
  end
  return nothing
end

# What the outage of `branches` takes away from the reference: the single
# buses it leaves without any branch, and the groups of buses that stay
# connected among themselves. Nothing when `runpf!` has to decide: the
# reference loses its last branch, or a single bus keeps a branch open at its
# other end.
function _outage_cut_off(s::OutageSolver, isl::OutageIsland, branches::Vector{Int})
  dead = Int[]
  pockets = Vector{Int}[]
  # most outages open one branch with a second path around it
  (isempty(branches) || (length(branches) == 1 && !(branches[1] in s.bridges))) && return (; dead, pockets)
  reached = fill(false, isl.m + 1)
  group_of = function (start::Int)
    group = [start]
    reached[start] = true
    k = 0
    while k < length(group)
      k += 1
      for q in isl.adjptr[group[k]]:(isl.adjptr[group[k]+1]-1)
        j = isl.adjpos[q]
        (reached[j] || isl.adjbranch[q] in branches) && continue
        reached[j] = true
        push!(group, j)
      end
    end
    return group
  end
  length(group_of(isl.m + 1)) > 1 || return nothing
  for p in 1:isl.m
    reached[p] && continue
    group = group_of(p)
    if length(group) > 1
      push!(pockets, sort!(group))
    elseif isl.has_partial[p]
      return nothing
    else
      push!(dead, p)
    end
  end
  return (; dead, pockets)
end

# The reference a group of buses gets that an outage separates, by the rule
# of detect_ac_islands: the best voltage-controlled unit, else the best
# generating unit; its position, or 0 without one.
function _outage_pocket_reference(s::OutageSolver, isl::OutageIsland, pocket::Vector{Int})::Int
  at_pocket = [s.prosumers[k] for p in pocket for k in isl.units[p] if s.units.generator[k]]
  bus, _ = _island_reference_choice(isRegulating, at_pocket)
  bus == 0 && ((bus, _) = _island_reference_choice(ps -> ps.comp.cTyp != StaticVarCompensator, at_pocket))
  return bus == 0 ? 0 : s.position_of[bus]
end

# Hold every bus outside `keep` at its voltage and take it out of the solve:
# no equation, no Q limit, no start voltage of its own.
function _outage_hold!(w::_IslandWork, keep::Vector{Bool})
  for p in eachindex(keep)
    keep[p] && continue
    w.dead[p] = true
    w.pv[p] = w.pv_orig[p] = false
    delete!(w.log.qLimitEvents, p)
  end
  filter!(ev -> keep[ev.bus], w.log.qLimitLog)
  filter!(p -> keep[p], w.guards)
  return nothing
end

# add `dy` to the admittance entry of row i and column j
function _outage_add_y!(w::_IslandWork, isl::OutageIsland, i::Int, j::Int, dy::ComplexF64)
  q = i == j ? isl.ydiag[i] : isl.yptr[i] - 1 + searchsortedfirst(view(isl.ycol, isl.yptr[i]:(isl.yptr[i+1]-1)), j)
  w.y[q] += dy
  push!(w.touched, q)
  return nothing
end

# the start of the outage in the work arrays: the active set, then the buses
# whose units left and those without a branch
function _outage_prepare!(w::_IslandWork, isl::OutageIsland, s::OutageSolver, unit_positions::Vector{Int}, gens::Vector{Int}, dead::Vector{Int}, cold::Bool)
  _outage_reset!(w, isl, cold ? isl.cold : isl.warm)
  cold && append!(w.changed, isl.cold_changed)
  append!(w.removed, gens)
  for p in unit_positions
    _outage_remove_units!(w, isl, s, p, gens, cold)
  end
  for p in dead
    w.dead[p] = true
    w.V[p] = 0.0
    w.S[p] = 0.0
    w.pv[p] = w.pv_orig[p] = false
    _outage_unclamp!(w, p)
    filter!(!=(p), w.guards)
    push!(w.changed, p)
  end
  return nothing
end

# take the admittances of the outaged branches out of the matrix
function _outage_open_branches!(w::_IslandWork, isl::OutageIsland, s::OutageSolver, branches::Vector{Int})
  empty!(w.touched)
  for b in branches
    f, t = s.branch_ends[b]
    pf, pt = s.position_of[f], s.position_of[t]
    if pf != pt
      y = s.branch_y[b]
      _outage_add_y!(w, isl, pf, pf, -y[1])
      _outage_add_y!(w, isl, pf, pt, -y[2])
      _outage_add_y!(w, isl, pt, pf, -y[3])
      _outage_add_y!(w, isl, pt, pt, -y[4])
      pf <= isl.m && push!(w.changed, pf)
      pt <= isl.m && push!(w.changed, pt)
    end
    # the part of a bus shunt that belongs to the branch leaves with it
    for (bus, part) in get(s.branch_shunts, b, _NO_SHUNT_PARTS)
      p = s.position_of[bus]
      p == 0 && continue
      _outage_add_y!(w, isl, p, p, -part)
      p <= isl.m && push!(w.changed, p)
    end
  end
  return nothing
end

# the work arrays of island k, created on its first outage
function _outage_island_work!(work::OutageWork, s::OutageSolver, k::Int)::_IslandWork
  w = work.islands[k]
  w === nothing || return w
  return work.islands[k] = _IslandWork(s.islands[k], s.baseMVA)
end

"""
    _solve_outage!(s, work, branches, gens; cold) -> NamedTuple or nothing

Solve the outage of the branches and units with these positions in the
template, from the start with (`cold = false`) or without the clamps of the
base case. Returns `converged`, `iterations`, `island_count`, the template
buses the outage cuts off (`cut_off`, and with star points `dead_buses`),
and the buses that became the reference of a separated group (`taken`). A
separated group without a unit is cut off like a single bus. The voltages
are in `work.V` when it converged. `nothing`: the
case is left to `runpf!` on the working copy.
"""
function _solve_outage!(s::OutageSolver, work::OutageWork, branches::Vector{Int}, gens::Vector{Int}; cold::Bool)
  k = 0
  for b in branches
    f, t = s.branch_ends[b]
    f == 0 && return nothing
    i = s.island_of[f]
    (i == 0 || i != s.island_of[t] || (k != 0 && k != i)) && return nothing
    k = i
  end
  for g in gens
    (s.units.generator[g] && !s.units.slack[g]) || return nothing
    i = s.island_of[s.units.bus[g]]
    (i == 0 || (k != 0 && k != i) || !s.units_ok[i]) && return nothing
    k = i
  end
  k == 0 && return nothing
  (cold && !s.cold_ok) && return nothing
  isl = s.islands[k]
  parts = _outage_cut_off(s, isl, branches)
  parts === nothing && return nothing
  dead, pockets = parts
  unit_positions = unique!(Int[s.position_of[s.units.bus[g]] for g in gens])
  # a unit at the reference and one at a bus of the lock list
  any(p -> p > isl.m || isl.locked[p], unit_positions) && return nothing
  # a separated group that may have lost its units with the same outage
  (!isempty(pockets) && !isempty(gens)) && return nothing
  island_count = s.island_count + length(pockets)
  references = Int[_outage_pocket_reference(s, isl, pocket) for pocket in pockets]
  if any(==(0), references)
    # no unit in the group: its buses go dead like a single bus
    dead = reduce(vcat, pockets[references .== 0]; init = dead)
    pockets = pockets[references .!= 0]
    filter!(!=(0), references)
  end

  # assigned once: closures below read it
  w = _outage_island_work!(work, s, k)
  _outage_prepare!(w, isl, s, unit_positions, gens, dead, cold)
  dslack = !isempty(w.alpha)
  if dslack && !(isempty(gens) && isempty(dead) && isempty(pockets))
    # without the cut-off buses and those that lost their voltage control (a
    # unit with an imported share takes part at any bus)
    lost = reduce(vcat, pockets; init = dead)
    s.options.dslack_imported || (lost = vcat(lost, filter(p -> !w.pv_orig[p] && !(p in w.guards), unit_positions)))
    _outage_participation!(p -> !(p in lost), w, isl, gens) || return nothing
  end
  _outage_open_branches!(w, isl, s, branches)
  keep = Bool[]
  if !isempty(pockets)
    keep = fill(true, isl.m)
    for pocket in pockets
      keep[pocket] .= false
      append!(w.changed, pocket)
    end
    _outage_hold!(w, keep)
  end
  _outage_guard_start!(w, isl)
  status, iterations = _outage_newton!(w, isl, s.options, true)
  if status === :converged
    dslack && s.options.dslack_p_limits && _outage_warn_p_limits(w, isl, s, gens)
    copyto!(work.V, s.V)
    @inbounds for (b, p) in isl.buses
      work.V[b] = w.V[p]
    end
  end
  # every separated group is an island of its own
  for (pocket, r) in zip(pockets, references)
    status === :converged || break
    _outage_prepare!(w, isl, s, unit_positions, gens, dead, cold)
    fill!(keep, false)
    keep[pocket] .= true
    keep[r] = false
    _outage_hold!(w, keep)
    w.V[r] = _apply_voltage_magnitude_preserving_angle(w.V[r], w.Vset[r])
    w.ref = r
    w.Sref = real(w.S[r])
    if dslack && (any(c -> c.pos == r, isl.controlled) || !_outage_participation!(in(pocket), w, isl, gens))
      # no participant in the group: `runpf!` applies the fallback; or a
      # reference whose scheduled P depends on its voltage
      status = :unsure
      break
    end
    _outage_guard_start!(w, isl)
    _block_unit!(w.factor)
    status, it = _outage_newton!(w, isl, s.options, false, filter(!=(r), pocket))
    iterations += it
    dslack && status === :converged && s.options.dslack_p_limits && _outage_warn_p_limits(w, isl, s, gens)
    for p in pocket, b in isl.members[p]
      work.V[b] = w.V[p]
    end
  end
  for q in w.touched
    w.y[q] = isl.y[q]
  end
  # with several islands `runpf!` reports which one failed and why
  (status === :unsure || (status === :failed && island_count > 1)) && return nothing
  its = cold ? s.iterations_cold : s.iterations_warm
  dead_buses = isempty(dead) ? dead : sort!(Int[b for p in dead for b in isl.members[p]])
  return (; converged = status === :converged, iterations = iterations + sum(its) - its[k], island_count, cut_off = filter(b -> !(b in s.stars), dead_buses), dead_buses, taken = Int[first(isl.members[r]) for r in references])
end

const _NO_SHUNT_PARTS = Tuple{Int,ComplexF64}[]

# The voltage band and the branch and coupler loadings of the voltages in
# `work.V`, the values of _contingency_metrics (which reads them from a solved
# net); `nothing` when the flow of a coupler with a limit needs a solved net.
function _outage_metrics(s::OutageSolver, work::OutageWork, branches::Vector{Int}, gens::Vector{Int}, dead_buses::Vector{Int}, vm_min_pu::Float64, vm_max_pu::Float64, base_loadings::Vector{Float64}, names::ContingencyNames)
  V = work.V
  vmin = Inf
  vmax = -Inf
  violations = String[]
  for b in s.checked_buses
    vm = abs(V[b])
    # a dead bus is at 0 V; the test spares the lookup for all others
    (isfinite(vm) && !(vm == 0.0 && b in dead_buses)) || continue
    vmin = min(vmin, vm)
    vmax = max(vmax, vm)
    _outside_voltage_band(vm, vm_min_pu, vm_max_pu) && push!(violations, s.bus_names[b])
  end
  max_loading = NaN
  overloads = OverloadRecord[]
  @inbounds for r in eachindex(s.rated)
    k = s.rated[r]
    f, t = s.rated_ends[r]
    y = s.rated_y[r]
    vf, vt = V[f], V[t]
    s_from = sqrt(abs2(vf) * abs2(y[1] * vf + y[2] * vt))
    s_to = sqrt(abs2(vt) * abs2(y[3] * vf + y[4] * vt))
    s_mva = max(s_from, s_to) * s.baseMVA
    loading = 100.0 * s_mva / s.rating[r]
    (loading <= max_loading && loading <= 100.0) && continue
    # a branch inside a part that went dead is no branch in service
    (k in branches || (vf == 0.0 && vt == 0.0)) && continue
    (isnan(max_loading) || loading > max_loading) && (max_loading = loading)
    if loading > 100.0
      base = k <= length(base_loadings) ? base_loadings[k] : NaN
      push!(overloads, OverloadRecord(names.branch[k], loading, base, loading - base, s_mva, s.rating[r]))
    end
  end
  for g in s.couplers
    v = abs(V[first(g.buses)])
    v == 0.0 && continue
    island = s.island_of[first(g.buses)]
    powers = _coupler_powers(g, V, s.baseMVA, branches, gens; dslack = island != 0 && !isempty(s.islands[island].alpha), rest_tol = max(_COUPLER_REST_TOL_MVA, 2.0 * s.options.tol * s.baseMVA))
    powers === nothing && return nothing
    for (k, lim, p) in zip(g.links, g.s_limit, powers)
      max_loading = _coupler_overload!(overloads, max_loading, names.link[k], 100.0 * abs(p) / (lim * v), abs(p), get(base_loadings, length(s.branch_ends) + k, NaN))
    end
  end
  sort!(overloads; by = o -> -o.loading_pct)
  return (; vmin = isfinite(vmin) ? vmin : NaN, vmax = isfinite(vmax) ? vmax : NaN, violations, max_loading, overloads)
end

# --- building the solver from the solved base case --------------------------------

# One island of the contracted base case: the steps runpf_rectangular! takes
# before its loop, on the island net runpf! would solve, then everything
# renumbered into elimination order. `clamp_bus` maps a bus name of the warm
# active set to the island bus.
function _outage_island(wnet::Net, inet::Net, row, clamp_bus, unit_index::Vector{Int}, members::Vector{Vector{Int}}, bus_units::Vector{Vector{Int}}, prosumers::Vector{ProSumer}, o::_OutageOptions, pf_kwargs)
  kw(k, default) = get(pf_kwargs, k, default)
  n = length(inet.nodeVec)
  Y = createYBUS(net = inet, sparse = true)
  V0, ref = initialVrect(inet; flatstart = false)
  S = buildComplexSVec(inet)
  Vset = _bus_voltage_setpoints_from_prosumers(inet)
  types = Symbol[]
  for node in inet.nodeVec
    t = getNodeType(node)
    push!(types, t == Slack ? :Slack : t == PV ? :PV : :PQ)
  end
  count(==(:Slack), types) == 1 || return nothing
  V0[ref] = _apply_voltage_magnitude_preserving_angle(V0[ref], Vset[ref])
  dslack = kw(:distributed_slack_enabled, false) ? build_distributed_slack_state(inet, types; p_mode = kw(:distributed_slack_p_mode, :pg_weighted), fallback = kw(:distributed_slack_fallback, :error), weights = _island_dslack_weights(wnet, inet, row, kw(:distributed_slack_weights, Dict{String,Float64}())), island_label = inet.name) : nothing
  scheduled = (S = copy(S), pv = types .== :PV)
  qmin, qmax = map(copy, getQLimits_pu(inet))
  resetQLimitLog!(inet)
  qload = build_qload_pu(inet)
  guarded = Int[]
  narrow = falses(n)
  locked = falses(n)
  if o.qlimits && o.guard
    lock_on_hit = Int[]
    guarded = _apply_qlimit_guard_to_rectangular_active_set!(inet, types, S, qload, qmin, qmax; min_q_range_pu = o.guard_min_range, zero_range_mode = o.guard_zero_mode, narrow_range_mode = o.guard_narrow_mode, log = false, verbose = 0, lock_on_hit = lock_on_hit)
    narrow[lock_on_hit] .= true
  end
  listed = _island_local_buses(row, kw(:lock_pv_to_pq_buses, Int[]))
  if o.qlimits && !isempty(listed)
    locked[_lock_listed_pv_buses_as_pq!(inet, types, S, qmin, qmax, listed)] .= true
  end
  pv_orig = types .== :PV
  cold = (S = copy(S), pv = types .== :PV, clamps = Tuple{Int,Symbol}[(ev.bus, ev.side) for ev in inet.qLimitLog])
  warm_side = fill(:none, n)
  clamps = copy(cold.clamps)
  if o.qlimits
    for (name, side) in kw(:qlimit_warm_clamps, Dict{String,Symbol}())
      i = clamp_bus(name)
      i == 0 && continue
      warm_side[i] = side
      types[i] === :PV || continue
      q = side === :max ? qmax[i] : qmin[i]
      isfinite(q) || continue
      types[i] = :PQ
      S[i] = ComplexF64(real(S[i]), q - qload[i])
      push!(clamps, (i, side))
    end
  end
  warm = (S = S, pv = types .== :PV, clamps = clamps)

  # closed branches between two buses of the island, then the elimination
  # order of the buses with unknown voltage; the reference comes last
  m = n - 1
  links = Tuple{Int,Int,Int}[]
  has_partial = falses(n)
  for (new, old) in enumerate(row.branches)
    br = inet.branchVec[new]
    f, t = Int(br.fromBus), Int(br.toBus)
    if branch_terminal_state(br) === :closed
      f != t && push!(links, (f, t, old))
    else
      has_partial[branch_terminal_state(br) === :open_to ? f : t] = true
    end
  end
  unknown = Int[i for i in 1:n if i != ref]
  compact = zeros(Int, n)
  compact[unknown] = 1:m
  adj = [Int[] for _ in 1:m]
  for (f, t, _) in links
    (f == ref || t == ref) && continue
    push!(adj[compact[f]], compact[t])
    push!(adj[compact[t]], compact[f])
  end
  foreach(a -> unique!(sort!(a)), adj)
  order = push!(unknown[_block_elimination_order(adj)], ref)   # position -> island bus
  pos = invperm(order)

  # the admittance matrix by rows, diagonal always stored
  neighbours = [Int[p] for p in 1:n]
  incident = [Tuple{Int,Int}[] for _ in 1:n]
  for (f, t, old) in links
    pf, pt = pos[f], pos[t]
    push!(neighbours[pf], pt)
    push!(neighbours[pt], pf)
    push!(incident[pf], (pt, old))
    push!(incident[pt], (pf, old))
  end
  foreach(a -> unique!(sort!(a)), neighbours)
  yptr = cumsum(vcat(1, length.(neighbours)))
  ycol = reduce(vcat, neighbours)
  y = Vector{ComplexF64}(undef, length(ycol))
  ydiag = Vector{Int}(undef, n)
  jpos = zeros(Int, length(ycol))
  bptr = Int[1]
  bcol = Int[]
  bdiag = Int[]
  for p in 1:n
    for q in yptr[p]:(yptr[p+1]-1)
      j = ycol[q]
      y[q] = Y[order[p], order[j]]
      j == p && (ydiag[p] = q)
      if p <= m && j <= m
        push!(bcol, j)
        jpos[q] = length(bcol)
        j == p && push!(bdiag, length(bcol))
      end
    end
    p <= m && push!(bptr, length(bcol) + 1)
  end
  pattern = BlockPattern(m, bptr, bcol, bdiag)
  sym = BlockLuSymbolic(pattern)
  u = order[1:m]
  at(clamp_list) = Tuple{Int,Symbol}[(pos[i], side) for (i, side) in clamp_list]
  start(st) = _OutageStart(Bool.(st.pv[u]), st.S[u], at(st.clamps))
  buses = [members[row.buses[i]] for i in order]
  units = [sort!(reduce(vcat, (bus_units[b] for b in bs); init = Int[])) for bs in buses]
  controlled = _OutageControlled[]
  for p in 1:n
    at_bus = Tuple{Int,ProSumer}[(k, prosumers[k]) for k in units[p]]
    parts = ComplexF64[sh.y_pu_shunt for sh in inet.shuntVec if sh.busIdx == order[p] && sh.status != 0 && sh.model == :VoltageDependentInjection]
    any(u -> has_qu_controller(u[2]) || has_pu_controller(u[2]), at_bus) || !isempty(parts) || continue
    if p > m
      # nothing depends on the schedule of the reference without a
      # distributed slack
      dslack === nothing || return nothing
      continue
    end
    # a regulating unit next to it changes its Q band with the
    # characteristic: left to the solver
    any(u -> isRegulating(u[2]) || isSlack(u[2]), at_bus) && return nothing
    # a damped solver judges its trial step with the injection held at the
    # voltage before the step
    fixed(ps) = (!has_qu_controller(ps) || _constant_controller(ps.quController)) && (!has_pu_controller(ps) || _constant_controller(ps.puController))
    (o.autodamp && !(isempty(parts) && all(u -> fixed(u[2]), at_bus))) && return nothing
    push!(controlled, _OutageControlled(p, at_bus, parts))
  end
  shares = dslack === nothing ? Tuple{Int,Int,Float64}[] : Tuple{Int,Int,Float64}[(unit_index[r.gen_index], pos[r.bus], r.weight) for r in dslack.gen_table]
  isl = OutageIsland(
    m,
    buses,
    Tuple{Int,Int}[(b, p) for p in 1:m for b in buses[p]],
    units,
    yptr,
    ycol,
    y,
    ydiag,
    jpos,
    pattern,
    sym,
    BlockLuFactor(sym),
    V0[order],
    V0[order],
    start(warm),
    start(cold),
    pos[guarded],
    Bool.(pv_orig[u]),
    Bool.(narrow[u]),
    Vset[u],
    Float64[something(inet.nodeVec[i]._vm_pu, 1.0) for i in u],
    qmin[u],
    qmax[u],
    qload[u],
    warm_side[u],
    Int[p for p in 1:m if warm.pv[u[p]] != cold.pv[u[p]]],
    Bool.(locked[u]),
    Bool.(has_partial[order]),
    dslack === nothing ? Float64[] : dslack.alpha[order],
    shares,
    real(S[ref]),
    controlled,
    cumsum(vcat(1, length.(incident))),
    Int[j for list in incident for (j, _) in list],
    Int[b for list in incident for (_, b) in list],
  )
  return (; island = isl, scheduled = (S = scheduled.S[order], pv = Bool.(scheduled.pv[order])))
end

# do the units of every bus reproduce the state the solver starts from
function _outage_units_match(isl::OutageIsland, u::_OutageUnits, scheduled, baseMVA::Float64)::Bool
  same(a, b) = a == b || abs(a - b) <= 1.0e-12
  for p in 1:isl.m
    # rebuilt from the units in every iteration anyway
    any(c -> c.pos == p, isl.controlled) && continue
    st = _outage_bus_state(u, isl.units[p], Int[], baseMVA, isl.Vfallback[p])
    (st.pv == scheduled.pv[p] && abs(st.S - scheduled.S[p]) <= 1.0e-12) || return false
    st.pv && !(same(st.vset, isl.Vset[p]) && same(st.qmin, isl.qmin[p]) && same(st.qmax, isl.qmax[p])) && return false
  end
  return true
end

# Factorize the first Newton step of the warm start and solve the island
# without an outage from both starts. Returns the iterations and whether the
# results are the voltages of the base case, or nothing when the solver does
# not reproduce it.
function _outage_calibrate!(isl::OutageIsland, o::_OutageOptions, baseMVA::Float64)
  w = _IslandWork(isl, baseMVA)
  _outage_reset!(w, isl, isl.warm)
  _outage_guard_start!(w, isl)
  copyto!(isl.Vguard, w.V)
  _outage_injections!(w, isl)
  for i in 1:isl.m
    _outage_jacobian_row!(w, isl, i)
  end
  _block_factor_rows!(isl.factor0, isl.sym, isl.pattern, w.jac, w.row, 1:isl.m) || return nothing
  solved = map((isl.warm, isl.cold)) do start
    _outage_reset!(w, isl, start)
    _outage_guard_start!(w, isl)
    status, it = _outage_newton!(w, isl, o, false)
    (it = it, ok = status === :converged && maximum(p -> abs(w.V[p] - isl.V0[p]), 1:isl.m; init = 0.0) <= 1.0e-6)
  end
  first(solved).ok || return nothing
  return solved
end

"""
    build_outage_solver(template, base_isolated, maxIte, tol, ladder, pf_kwargs) -> OutageSolver or nothing

The outage solver of a batch from its solved base case, or `nothing` when
the network or the options ask for something it does not model (a Q(U) or
P(U) unit at a voltage-controlled bus, a start other than the warm one, a globalized or
otherwise modified Newton step, the classic Q-limit modes) or when it does
not reproduce the base case. `template` is not changed.
"""
function build_outage_solver(template::Net, base_isolated::Set{Int}, maxIte::Int, tol::Float64, ladder::Vector{Symbol}, pf_kwargs)::Union{Nothing,OutageSolver}
  (first(ladder) === :warm && !template.flatstart && !_DEVICE_NEWTON[]) || return nothing
  _outage_kw_unsupported(pf_kwargs) === nothing || return nothing
  # the part of a branch in a shunt modelled as an injection
  any(sh -> sh.status != 0 && sh.model == :VoltageDependentInjection && !isempty(sh.branch_parts), template.shuntVec) && return nothing
  any(br -> br.status == 1 && branch_terminal_state(br) === :open, template.branchVec) && return nothing
  o = _OutageOptions(template, maxIte, tol, pf_kwargs)
  # the net runpf! solves: isolated buses marked, closed links contracted
  net = deepcopy(template)
  markIsolatedBuses!(net = net, log = false, links = true)
  wnet, reps, _ = _merged_pf_net(net)
  refreshBusTypesFromProsumers!(wnet)
  rows = detect_ac_islands(wnet; promote_generators = true).rows
  any(row -> row.n_ref > 1 || row.chosen_ref_bus == 0, rows) && return nothing
  # one island is solved on the net as it is, without a promoted reference
  (length(rows) == 1 && rows[1].n_ref == 0) && return nothing
  nbus = length(template.nodeVec)
  names = fill("", nbus)
  for (name, i) in template.busDict
    names[i] = name
  end
  any(isempty, names) && return nothing
  members = [Int[] for _ in 1:nbus]
  for b in 1:nbus
    push!(members[reps[b]], b)
  end
  units = _OutageUnits(template)
  bus_units = [Int[] for _ in 1:nbus]
  for (k, b) in enumerate(units.bus)
    push!(bus_units[b], k)
  end
  base = _island_net_base(wnet)
  islands = OutageIsland[]
  units_ok = Bool[]
  its_warm = Int[]
  its_cold = Int[]
  cold_ok = true
  island_of = zeros(Int, nbus)
  position_of = zeros(Int, nbus)
  for row in rows
    # a reference alone has no unknown and takes no iteration
    row.n_bus > 1 || continue
    inet = _prepare_island_net(wnet, row; base = base)
    local_of = Dict(old => new for (new, old) in enumerate(row.buses))
    # the warm active set is keyed by bus name: runpf! looks it up in the
    # net it solves, the contracted one or the net of the island
    clamp_bus = length(rows) == 1 ? name -> get(local_of, get(wnet.busDict, name, 0), 0) : name -> get(inet.busDict, name, 0)
    built = _outage_island(wnet, inet, row, clamp_bus, _island_prosumer_indices(wnet, Set(row.buses)), members, bus_units, template.prosumpsVec, o, pf_kwargs)
    built === nothing && return nothing
    isl = built.island
    solved = _outage_calibrate!(isl, o, template.baseMVA)
    solved === nothing && return nothing
    push!(islands, isl)
    push!(units_ok, _outage_units_match(isl, units, built.scheduled, template.baseMVA))
    push!(its_warm, solved[1].it)
    push!(its_cold, solved[2].it)
    # with one island a cold solve never relies on the base case again
    cold_ok &= length(rows) == 1 || solved[2].ok
    for (p, buses) in enumerate(isl.members), b in buses
      island_of[b] = length(islands)
      position_of[b] = p
    end
  end
  isempty(islands) && return nothing
  # base voltages: those the power flow of an untouched network ends on
  V = zeros(ComplexF64, nbus)
  for node in wnet.nodeVec, b in members[node.busIdx]
    b in base_isolated || (V[b] = something(node._vm_pu, 0.0) * cis(deg2rad(something(node._va_deg, 0.0))))
  end
  ends = fill((0, 0), length(template.branchVec))
  ys = fill((0.0im, 0.0im, 0.0im, 0.0im), length(template.branchVec))
  rated = Int[]
  for (k, br) in enumerate(template.branchVec)
    state = branch_terminal_state(br)
    state === :open && continue
    state === :closed && (ends[k] = (Int(br.fromBus), Int(br.toBus)))
    ys[k] = _terminal_admittances(br, template.baseMVA)
    (br.status == 1 && br.sn_MVA !== nothing && isfinite(br.sn_MVA) && br.sn_MVA > 0.0) && push!(rated, k)
  end
  shunts = Dict{Int,Vector{Tuple{Int,ComplexF64}}}()
  for sh in template.shuntVec
    sh.status == 0 && continue
    for (k, part) in sh.branch_parts
      push!(get!(shunts, k, Tuple{Int,ComplexF64}[]), (Int(sh.busIdx), part))
    end
  end
  stars = _three_winding_star_points(template)
  return OutageSolver(
    islands,
    island_of,
    position_of,
    o,
    units,
    template.prosumpsVec,
    units_ok,
    template.baseMVA,
    _scenario_bridge_branches(template),
    its_warm,
    its_cold,
    cold_ok,
    length(rows),
    ends,
    ys,
    shunts,
    V,
    Int[b for b in 1:nbus if !(b in base_isolated || b in stars)],
    stars,
    names,
    bus_units,
    rated,
    Tuple{Int,Int}[(Int(template.branchVec[k].fromBus), Int(template.branchVec[k].toBus)) for k in rated],
    ys[rated],
    Float64[Float64(template.branchVec[k].sn_MVA) for k in rated],
    _coupler_groups(template),
  )
end
