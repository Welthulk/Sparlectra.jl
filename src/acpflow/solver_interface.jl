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

# file: src/acpflow/solver_interface.jl
# purpose: solver-agnostic power-flow model bridge: buildPfModel export,
#          external solver dispatch (solvePf, runpf_external!), and
#          applyPfSolution! write-back into Net
# solver_interface.jl: external solver bridge
#
# Goal:
# - Export a canonical, solver-agnostic PF model (Ybus, specs, start state, bus types).
# - Allow external solvers (HELM, custom NR variants, etc.) to consume the model.
# - Apply a solver solution back into `Net` safely and consistently.

using LinearAlgebra
using SparseArrays

"""
    PFModel

Solver-agnostic power-flow model extracted from a `Net`.

Important indexing note:
- The model uses the same "active-bus ordering" as `BusData` returned by `getBusData(...)`:
  sorted by original bus index and excluding isolated buses.
- `Ybus` must be consistent with that ordering. We build `Ybus` using `createYBUS(...)`
  which internally compresses indices by removing isolated buses.

Fields:
- `Ybus`: bus admittance matrix (n×n), active buses only
- `baseMVA`: system base power
- `busIdx_net`: original bus indices (length n), increasing
- `busType`: :Slack/:PV/:PQ per bus (length n)
- `slack_idx`: slack index in PF-ordering (1..n)
- `Vset`: voltage magnitude setpoints for PV/Slack buses (length n; dummy 1.0 for PQ)
- `Sspec`: specified complex injections in per-unit (length n), P + jQ (net injection),
  built from the prosumers like the Newton solver's specification (`buildComplexSVec`),
  not from the node sums
- `V0`: initial complex voltages in per-unit (length n)
- `qmin_pu`, `qmax_pu`: optional reactive limits of the bus injection in per-unit
  (length n, may be empty): the generator band of the bus (`getQLimits_pu`) minus
  its reactive prosumer load (`build_qload_pu`), in the terms of `Sspec`; `±Inf`
  where a side is unbounded
"""
Base.@kwdef struct PFModel{TY<:AbstractMatrix{ComplexF64}}
  Ybus::TY
  baseMVA::Float64
  busIdx_net::Vector{Int}
  busType::Vector{Symbol}
  slack_idx::Int
  Vset::Vector{Float64}
  Sspec::Vector{ComplexF64}
  V0::Vector{ComplexF64}
  qmin_pu::Vector{Float64} = Float64[]
  qmax_pu::Vector{Float64} = Float64[]
end

"""
    PFSolution

Common result object returned by any external solver.

Fields:
- `V`: final complex bus voltages in PF ordering (length n)
- `converged`: true if solver reached tolerance
- `iters`: iteration/order count (solver-defined)
- `residual_inf`: infinity-norm of canonical mismatch (if available)
- `meta`: optional solver-specific payload (NamedTuple/Dict/etc.)
"""
Base.@kwdef struct PFSolution
  V::Vector{ComplexF64}
  converged::Bool
  iters::Int
  residual_inf::Float64
  meta::Any = nothing
end


"""
    showPfModel(model; io=stdout, verbose=false)

Print a compact human-readable summary of the PFModel.
This is intentionally separate from Base.show(model) to avoid global display side effects.
"""
function showPfModel(model::PFModel; io::IO=stdout, verbose::Bool=false)
  n = length(model.busIdx_net)
  n_slack = count(==( :Slack), model.busType)
  n_pv    = count(==( :PV),    model.busType)
  n_pq    = count(==( :PQ),    model.busType)

  println(io, "==================== PFModel ====================")
  println(io, "Active buses:   ", n)
  println(io, "Slack (pf idx): ", model.slack_idx, "   (net bus idx: ", model.busIdx_net[model.slack_idx], ")")
  println(io, "Bus types:      PQ=", n_pq, "  PV=", n_pv, "  Slack=", n_slack)
  println(io, "Ybus:           ", size(model.Ybus, 1), "×", size(model.Ybus, 2),
              "   sparse=", isa(model.Ybus, SparseMatrixCSC))
  println(io, "Has Q-limits:   ", (!isempty(model.qmin_pu) && !isempty(model.qmax_pu)))

  if verbose
    println(io, "Net bus indices (active): ", model.busIdx_net)
  end
  return nothing
end

"""
    showPfSolution(sol; io=stdout)

Print a compact human-readable summary of a PFSolution.
"""
function showPfSolution(sol::PFSolution; io::IO=stdout)
  println(io, "==================== PFSolution =================")
  println(io, "Converged:      ", sol.converged)
  println(io, "Iters/Order:    ", sol.iters)
  println(io, "Residual ||F||∞ ", sol.residual_inf)
  if sol.meta !== nothing
    println(io, "Meta:           ", sol.meta)
  end
  return nothing
end



"""
    AbstractExternalSolver

External solvers should subtype this and implement `solvePf(solver, model; kwargs...)`.
"""
abstract type AbstractExternalSolver end

"""
    solvePf(solver, model; kwargs...) -> PFSolution

External solver hook. Must be implemented by the external solver package.

The returned voltage vector `sol.V` must be in PF ordering (`model.busIdx_net` order).
"""
function solvePf(::AbstractExternalSolver, ::PFModel; kwargs...)
  error("solvePf(::AbstractExternalSolver, ::PFModel) is not implemented for this solver.")
end

"""
    apslf_solver(; order::Int=24, nr_polish::Bool=false, mode::Symbol=:direct, convergence_radius::Bool=true, precision::Symbol=:float64) -> AbstractExternalSolver

Reachability point for the AnalyticLoadFlow.jl-backed external solver (`ApslfSolver`),
an analytic power-series (holomorphic-embedding-style) load-flow method.

AnalyticLoadFlow.jl is a required dependency of Sparlectra, so the solver is
always available: `using Sparlectra` is enough, and the result goes straight to
[`solvePf`](@ref) or [`runpf_external!`](@ref).

# Keyword Arguments
- `order::Int = 24`: highest power-series coefficient to compute.
- `nr_polish::Bool = false`: run a Newton-Raphson polishing step on the series result.
- `mode::Symbol = :direct`: `:direct` (native PV handling) or `:outer` (PQ-only series
  plus an outer secant loop for PV enforcement).
- `convergence_radius::Bool = true`: evaluate and report the Padé-pole margin
  (the APSLF convergence radius).
- `precision::Symbol = :float64`: `:float64` or `:double_double`, the
  arithmetic of the series and the Padé evaluation. Double-double needs the
  direct kernel: `mode = :outer` with `:double_double` throws an
  `ArgumentError` here, before any solve, as does an unknown value.

"""
function apslf_solver(; order::Int = 24, nr_polish::Bool = false, mode::Symbol = :direct, convergence_radius::Bool = true, precision::Symbol = :float64)
  _validate_allowed_symbol("power_flow.apslf.precision", precision, APSLF_PRECISION_VALUES)
  (precision === :double_double && mode === :outer) && throw(ArgumentError("APSLF precision = :double_double needs mode = :direct; the outer mode has only the Float64 kernel (AnalyticLoadFlow 0.11)."))
  return ApslfSolver(order = order, nr_polish = nr_polish, mode = mode, convergence_radius = convergence_radius, precision = precision)
end

# -----------------------------------------------------------------------------
# Model builder
# -----------------------------------------------------------------------------

"""
    buildPfModel(net; opt_sparse=true, flatstart=net.flatstart, include_limits=true, verbose=0) -> PFModel

Build a canonical PF model from `net`:
- active buses are defined via `getBusData(net.nodeVec, net.baseMVA, flatstart; net=net)`,
  which excludes isolated buses and sorts by bus index.
- Ybus is built via `createYBUS(net=net, sparse=opt_sparse, ...)` and is consistent
  with the same isolated-bus compression.
- the voltage setpoint `Vset` of a slack or PV bus is the setpoint of its
  regulating generator, with the node voltage and 1.0 pu as fallbacks, the
  same lookup the rectangular solver uses.
- the specified injections `Sspec` come from the prosumers (`buildComplexSVec`),
  the source of the Newton and DC solvers: generators minus loads, a
  voltage-dependent shunt at 1 pu. The node sums (`addBusLoadPower!`,
  `addBusGenPower!`) are not read.

`include_limits=true` attaches `qmin_pu`/`qmax_pu`: the generator band of each
bus (`getQLimits_pu`) shifted by the reactive prosumer load (`build_qload_pu`)
into injection terms, the terms of `Sspec`, so a solver can compare its bus
injection with them directly. An unbounded side stays `±Inf`.
"""
function buildPfModel(
  net::Net;
  opt_sparse::Bool = true,
  flatstart::Bool = net.flatstart,
  include_limits::Bool = true,
  verbose::Int = 0,
  start_projection::Bool = false,
  start_projection_try_dc_start::Bool = true,
  start_projection_try_blend_scan::Bool = true,
  start_projection_blend_lambdas::AbstractVector{<:Real} = [0.25, 0.5, 0.75],
  start_projection_dc_angle_limit_deg::Float64 = 60.0,
)
  # 1) BusData provides canonical active-bus ordering (skip iso, sort by idx)
  busVec, slackNum = getBusData(net.nodeVec, net.baseMVA, flatstart; net = net)
  n = length(busVec)
  n == 0 && error("buildPfModel: empty busVec (no active buses).")

  # 2) Build Ybus (internally skips isoNodes and compresses indices)
  Ybus = createYBUS(net = net, sparse = opt_sparse, printYBUS = (verbose > 1))
  @assert size(Ybus, 1) == n "buildPfModel: Ybus size $(size(Ybus)) does not match busVec length $n. Check isoNodes / numbering assumptions."
  @assert size(Ybus, 2) == n

  # 3) Types + slack index (PF ordering)
  busTypeVec, slack_idx = getBusTypeVec(busVec)
  @assert slack_idx == slackNum "buildPfModel: slack index mismatch (getBusTypeVec=$slack_idx, getBusData=$slackNum)."

  busType = Vector{Symbol}(undef, n)
  busIdx_net = Vector{Int}(undef, n)
  V0 = Vector{ComplexF64}(undef, n)
  Sspec = Vector{ComplexF64}(undef, n)
  Vset = ones(Float64, n)
  # per-bus setpoints in net bus order (all nodes, isolated ones included)
  vset_net = _bus_voltage_setpoints_from_prosumers(net)
  # Specified injections per bus of the net, from the prosumers as in the
  # Newton solver (runpf_rectangular!) and the DC solver. The node sums of
  # getBusData were read here before 0.60.0: after a node-only edit
  # (addBusLoadPower!, documented as read by no solver) APSLF solved
  # another problem than Newton (ring3 with 4 MVAr added at B2 that way:
  # Vm 0.988093 pu against 0.990335 pu).
  S_net = buildComplexSVec(net)

  @inbounds for k in 1:n
    b = busVec[k]
    busIdx_net[k] = b.nodeIdx

    # NodeType -> Symbol
    if b.type == Slack
      busType[k] = :Slack
    elseif b.type == PV
      busType[k] = :PV
    elseif b.type == PQ
      busType[k] = :PQ
    else
      error("buildPfModel: unsupported BusData type $(b.type) at bus $(b.idx)")
    end

    # Initial V0 from BusData (already respects flatstart)
    V0[k] = ComplexF64(b.vm_pu * cos(b.va_rad), b.vm_pu * sin(b.va_rad))

    Sspec[k] = S_net[b.nodeIdx]

    # PV/Slack voltage magnitude setpoint: the setpoint of the regulating
    # generator, with the node voltage and then 1.0 pu as fallbacks, the
    # same lookup the rectangular solver uses. Reading only the node voltage
    # solved a net built without a bus vm_pu with the slack at 1.0 pu
    # instead of the generator's setpoint.
    if b.type == PV || b.type == Slack
      Vset[k] = vset_net[b.nodeIdx]
    else
      Vset[k] = 1.0
    end
  end

  # Same DC model as the rectangular solver's projection (assemble_dc_bbus,
  # phase-shift injections included), mapped onto the compressed bus order.
  projection_dc_model = start_projection && start_projection_try_dc_start ? _projection_dc_model(net, busIdx_net) : nothing
  V0 = project_rectangular_start(
    Ybus,
    V0,
    Sspec,
    busType,
    Vset,
    slack_idx;
    dc_model = projection_dc_model,
    enabled = start_projection,
    try_dc_start = start_projection_try_dc_start,
    try_blend_scan = start_projection_try_blend_scan,
    blend_lambdas = start_projection_blend_lambdas,
    dc_angle_limit_deg = start_projection_dc_angle_limit_deg,
    verbose = verbose,
  )

  # 4) Optional limits aligned with busVec indexing (as in jacobian_full.jl)
  qmin_pu = Float64[]
  qmax_pu = Float64[]
  if include_limits
    qmin_pu, qmax_pu = getQLimits_pu(net)
    # The limits are per bus of the net (getQLimits_pu covers every bus);
    # the model is per active bus. Isolated buses are not in the model, so
    # the vectors are taken at busIdx_net. A length that matches neither is
    # an error: the former silent drop solved island nets without any
    # reactive limit.
    nnet = length(net.nodeVec)
    (length(qmin_pu) == nnet && length(qmax_pu) == nnet) || throw(DimensionMismatch("buildPfModel: the per-bus Q limits have $(length(qmin_pu)) (qmin_pu) and $(length(qmax_pu)) (qmax_pu) entries for $(nnet) buses of the net."))
    # getQLimits_pu bounds the generation of a bus (regulating units plus
    # the fixed Q of the other generators, buildQLimits!), while Sspec is
    # the injection, generation minus load. A solver compares its injection
    # with the band (AnalyticLoadFlow does), so the band goes over in the
    # same terms: minus the prosumer Q load (build_qload_pu), the load term
    # of Sspec and the one the rectangular active set adds to the solved
    # injection. With the generator band APSLF left two PV machines of
    # sp_case118 above Qmax (buses 4 and 85, Q load 23 and 11 MVAr) and
    # clamped eight others away from their limit, reported as converged
    # with the limits ok.
    qload_pu = build_qload_pu(net)[busIdx_net]
    qmin_pu = qmin_pu[busIdx_net] .- qload_pu
    qmax_pu = qmax_pu[busIdx_net] .- qload_pu
  end

  return PFModel(
    Ybus      = Ybus,
    baseMVA   = net.baseMVA,
    busIdx_net = busIdx_net,
    busType   = busType,
    slack_idx = slack_idx,
    Vset      = Vset,
    Sspec     = Sspec,
    V0        = V0,
    qmin_pu   = qmin_pu,
    qmax_pu   = qmax_pu,
  )
end

# -----------------------------------------------------------------------------
# Canonical mismatch / residual
# -----------------------------------------------------------------------------

"""
    mismatchInf(model, V) -> Float64

Compute `||F(V)||_∞` using Sparlectra's rectangular PQ/PV mismatch definition:

    F = mismatch_rectangular(model.Ybus, V, model.Sspec, model.busType, model.Vset, model.slack_idx)

This is the canonical comparison metric for external solvers.
"""
function mismatchInf(model::PFModel, V::Vector{ComplexF64})::Float64
  F = mismatch_rectangular(model.Ybus, V, model.Sspec, model.busType, model.Vset, model.slack_idx)
  return maximum(abs.(F))
end

# -----------------------------------------------------------------------------
# Apply solution back into Net
# -----------------------------------------------------------------------------

"""
    applyPfSolution!(net, model, sol; write_pq_results=true, verbose=0)

Write the external solution back into `net`:
- updates node Vm/Va on all active buses
- optionally writes Slack P/Q and PV Q generation (solved injection plus the load
  of the bus as `buildPfModel` specified it, from the prosumers; same policy as the
  rectangular solver)

Notes:
- Isolated buses (not in model) are left untouched.
- `sol.V` must be PF-ordered (length n == length(model.busIdx_net)).
"""
function applyPfSolution!(
  net::Net,
  model::PFModel,
  sol::PFSolution;
  write_pq_results::Bool = true,
  verbose::Int = 0,
)
  V = sol.V
  n = length(model.busIdx_net)
  @assert length(V) == n "applyPfSolution!: length(sol.V) != model size."

  # 1) Update Vm/Va on active buses
  @inbounds for k in 1:n
    busIdx = model.busIdx_net[k]
    node = net.nodeVec[busIdx]
    Vk = V[k]
    node._vm_pu = abs(Vk)
    node._va_deg = rad2deg(angle(Vk))
  end

  if !write_pq_results
    return nothing
  end

  # 2) Compute nodal injections from solved state (per-unit and MVA)
  Ibus = model.Ybus * V
  Sbus_pu = V .* conj.(Ibus)
  Sbus_MVA = Sbus_pu .* model.baseMVA

  # 3) Write back Slack P/Q and PV Q generation (policy as in rectangular_network_solver.jl)
  # The model's specification is generation minus load from the prosumers
  # (buildComplexSVec in buildPfModel), so the generation is the solved
  # injection plus that load: the static schedule, a voltage-dependent
  # shunt at 1 pu, no Q(U)/P(U) characteristic. The injection alone would
  # show a slack or PV bus with a load reduced by that load; the node load
  # sum would add a node-only edit the solve never saw.
  p_cons, q_cons = _bus_consumption_MVA(net; controllers = false, unit_voltage = true)
  @inbounds for k in 1:n
    busIdx = model.busIdx_net[k]
    node = net.nodeVec[busIdx]
    S_MVA = Sbus_MVA[k]
    Pbus = real(S_MVA) + p_cons[busIdx]
    Qbus = imag(S_MVA) + q_cons[busIdx]

    if getNodeType(node) == Slack
      node._pƩGen = Pbus
      node._qƩGen = Qbus
    elseif getNodeType(node) == PV
      node._qƩGen = Qbus
    end
  end

  # 4) Update total bus power (sum of complex injections in p.u., converted to system units)
  p_total = sum(real.(Sbus_pu)) * model.baseMVA
  q_total = sum(imag.(Sbus_pu)) * model.baseMVA
  setTotalBusPower!(net = net, p = p_total, q = q_total)

  (verbose > 1) && @info "applyPfSolution!: wrote Vm/Va and Slack/PV injections back to Net."

  return nothing
end

# -----------------------------------------------------------------------------
# Convenience runner for external solvers
# -----------------------------------------------------------------------------

"""
    runpf_external!(net, solver; tol=1e-4, opt_sparse=true, flatstart=net.flatstart, include_limits=false, verbose=0, solver_kwargs...) -> (iters, status, sol)

Convenience wrapper:
1) build model from net
2) call external `solvePf(solver, model; solver_kwargs...)`
3) compute canonical mismatch infinity norm (unless solver provided it)
4) apply solution back to net
5) return `(iters, status, sol)` where `status == 0` indicates convergence

`include_limits=false` by default: keep Sparlectra "clean" and let external solver decide.
"""
function runpf_external!(
  net::Net,
  solver::AbstractExternalSolver;
  tol::Float64 = DEFAULT_POWERFLOW_TOL,
  opt_sparse::Bool = true,
  flatstart::Bool = net.flatstart,
  include_limits::Bool = false,
  verbose::Int = 0,
  show_model::Bool = false,
  show_solution::Bool = false,
  io::IO = stdout,
  start_projection::Bool = false,
  start_projection_try_dc_start::Bool = true,
  start_projection_try_blend_scan::Bool = true,
  start_projection_blend_lambdas::AbstractVector{<:Real} = [0.25, 0.5, 0.75],
  start_projection_dc_angle_limit_deg::Float64 = 60.0,
  solver_kwargs...,
)
  model = buildPfModel(net; opt_sparse=opt_sparse, flatstart=flatstart, include_limits=include_limits, verbose=verbose, start_projection=start_projection, start_projection_try_dc_start=start_projection_try_dc_start, start_projection_try_blend_scan=start_projection_try_blend_scan, start_projection_blend_lambdas=start_projection_blend_lambdas, start_projection_dc_angle_limit_deg=start_projection_dc_angle_limit_deg)

  show_model && showPfModel(model; io=io, verbose=(verbose > 0))

  sol = solvePf(solver, model; tol=tol, solver_kwargs...)

  res = (sol.residual_inf <= 0.0 || !isfinite(sol.residual_inf)) ? mismatchInf(model, sol.V) : sol.residual_inf

  sol2 = PFSolution(
    V = sol.V,
    converged = (sol.converged && (res <= tol)),
    iters = sol.iters,
    residual_inf = res,
    meta = sol.meta,
  )

  show_solution && showPfSolution(sol2; io=io)

  applyPfSolution!(net, model, sol2; write_pq_results=true, verbose=verbose)

  status = sol2.converged ? 0 : 1
  return sol2.iters, status, sol2
end
