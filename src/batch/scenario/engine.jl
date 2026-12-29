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

# file: src/batch/scenario/engine.jl
# purpose: the scenario engine: it evaluates patch scenarios and N-1 outages on REUSED
#          per-chunk working copies instead of one deepcopy per case. An
#          outage is solved on the arrays of outage_solver.jl where it can
#          be, everything else on the working copy with the ladder and the
#          metrics of the contingency code. runContingencies! routes through
#          this engine; the case118 CSV fixture pins its results byte for
#          byte.

# One resolved work item of a batch. Resolution happens ONCE on the
# unmutated template (the same indices the per-case resolution of the old
# implementation produced), so the workers never run name lookups.
# An outage: every member opens (a branch: status and both terminals; a link:
# status) or leaves (a generator), solved as one case. A single outage, a
# three-winding transformer (its legs), a correlated event and an N-2 pair
# are all this item, so they share the exact N-1 path and the screening.
struct _ScenarioOutageItem
  label::_CaseLabel
  members::Vector{Tuple{Symbol,Int}}   # (:branch | :gen | :link, branchVec / prosumpsVec / linkVec position)
end

# a case whose element did not resolve: reported, never thrown (old contract)
struct _ScenarioFailedItem
  label::_CaseLabel
  message::String
end

# a general patch scenario (anything that is not a set of status-0 outages)
struct _ScenarioPatchItem
  scenario::Scenario
  label::_CaseLabel
end

const _ScenarioItem = Union{_ScenarioOutageItem,_ScenarioFailedItem,_ScenarioPatchItem}

"""
    ScenarioWorker

One reusable working copy of the engine template. After every evaluation
the worker is reset to the template state (patch undo plus solver-state
reset), so the next scenario starts from exactly the state a fresh
deepcopy would have provided. A worker of a batch with an outage solver
copies the template only when the first item needs the copy.
"""
mutable struct ScenarioWorker
  net::Union{Nothing,Net}
  # work arrays of the outage solver, `nothing` when the batch has none
  outage::Union{Nothing,OutageWork}
end

ScenarioWorker(net::Net) = ScenarioWorker(net, nothing)

# one copy of the template at a time: it may hold a factorization, and two
# tasks copying one UMFPACK factorization corrupt it
const _WORKER_COPY_LOCK = ReentrantLock()

function _worker_net!(worker::ScenarioWorker, template::Net)::Net
  net = worker.net
  net === nothing || return net
  return worker.net = @lock _WORKER_COPY_LOCK deepcopy(template)
end

"""
    ScenarioEngine

The scenario batch engine: the solved base template
(never mutated after construction), the base branch loadings every result
reports its deltas against, the resolved solve parameters, the optional
[`ScenarioIndex`](@ref) that patch scenarios address components through,
and, with `screening_mode` other than `:off`, the screening state:
the base Jacobian factorization plus everything one Woodbury-corrected
Newton step needs. A distributed-slack batch screens on the AUGMENTED
system: lambda as the extra state, a generator outage zeroes
the lost unit's participation factor and renormalizes the rest (a rank-1
column update the generic correction covers), and a participating unit
whose estimated output leaves its P band flags the scenario. `screen ===
nothing` with screening requested means the state could not be built
(base not converged, residual inconsistent, voltage-dependent
injections, no surviving participant); every scenario then gets the full
run.
"""
struct ScenarioEngine
  template::Net
  base_converged::Bool
  # base-case loading in percent per branch index (NaN: out of service,
  # unrated, or no converged base)
  base_loadings::Vector{Float64}
  # the display names of every result row and overload of the batch
  names::ContingencyNames
  index::Union{Nothing,ScenarioIndex}
  vm_min_pu::Float64
  vm_max_pu::Float64
  maxIte::Int
  tol::Float64
  ladder::Vector{Symbol}
  pf_kwargs::Any
  screening_mode::Symbol
  screening_margin_pct::Float64
  screen::Any
  # the buses the base case solves on as references (slack buses and the
  # bus an island without a slack was given): a case names a reference as
  # taken over only when it is none of these
  base_reference_buses::Set{Int}
  # the buses the base case does not solve, by the rule of the power flow
  # (markIsolatedBuses! with links = true): a bus behind a closed link is
  # solved with its link group and is not in this set. An outage cuts off
  # only buses outside it.
  base_isolated::Set{Int}
  # the cold check of the warm active set (0.30.3): when switched on, a warm
  # result within this margin above vm_min_pu, or with a violation, is solved
  # cold as well
  warm_cold_check::Bool
  warm_cold_check_margin_pu::Float64
  # the iteration limit of the base-case solve; maxIte above is the limit of
  # every outage and scenario solve
  base_maxIte::Int
  # solves the outages of the batch on arrays (outage_solver.jl); `nothing`
  # until the batch runner builds it, and where it does not apply
  outage_solver::Union{Nothing,OutageSolver}
end

"""
    ScenarioEngine(net; vm_min_pu, vm_max_pu, maxIte, tol, ladder, index, pf_kwargs)

Build the engine template from `net`: solve the base case (with the full
solver rescue ladder as fallback, then a flat template with a warning,
exactly the old `runContingencies!` preamble), clear the solver status
and Q-limit logs the workers must not inherit, and record the base branch
loadings. `net` itself is never mutated.
"""
function ScenarioEngine(net::Net; vm_min_pu::Float64 = 0.9, vm_max_pu::Float64 = 1.1, maxIte::Int = 30, tol::Float64 = DEFAULT_POWERFLOW_TOL, ladder::Vector{Symbol} = Symbol[:warm], index::Union{Nothing,ScenarioIndex} = nothing, pf_kwargs = NamedTuple(), screening_mode::Symbol = :off, screening_margin_pct::Float64 = 10.0, warm_active_set::Bool = true, warm_note::Union{Nothing,Base.RefValue{String}} = nothing, warm_cold_check::Bool = false, warm_cold_check_margin_pu::Float64 = DEFAULT_WARM_COLD_CHECK_MARGIN_PU, base_maxIte::Int = 0, names::Union{Nothing,ContingencyNames} = nothing)
  screening_mode in CONTINGENCY_SCREENING_MODE_VALUES || throw(ArgumentError("ScenarioEngine: screening_mode must be one of $(CONTINGENCY_SCREENING_MODE_VALUES), got :$(screening_mode)."))
  (isfinite(screening_margin_pct) && screening_margin_pct >= 0.0) || throw(ArgumentError("ScenarioEngine: screening_margin_pct must be a finite value >= 0."))
  vm_min_pu < vm_max_pu || throw(ArgumentError("ScenarioEngine: vm_min_pu must be below vm_max_pu."))
  (isfinite(warm_cold_check_margin_pu) && warm_cold_check_margin_pu >= 0.0) || throw(ArgumentError("ScenarioEngine: warm_cold_check_margin_pu must be a finite value >= 0."))
  base_maxIte >= 0 || throw(ArgumentError("ScenarioEngine: base_maxIte must be >= 0 (0: the same as maxIte)."))
  # the base case may get more iterations than an outage (contingency.max_iter
  # below power_flow.max_iter keeps a batch fast); 0 keeps one limit for both
  base_ite = base_maxIte > 0 ? base_maxIte : maxIte
  template = deepcopy(net)
  base_converged = try
    _, base_erg = runpf!(template, base_ite, tol, 0; islands_enabled = true, pf_kwargs...)
    base_erg == 0
  catch err
    _rethrow_unless_solver_failure(err)
    false
  end
  if !base_converged
    # #331 Phase 1 item 4: the base case gets the full solver rescue ladder
    # (alternate start, autodamp, settled Q-limits, DC seed) before being
    # declared unsolvable; only then fall back to the flat template.
    # The ladder runs on the SAME keywords as the base solve above, each
    # strategy only overriding what it names: a default PowerFlowConfig
    # here dropped distributed slack, auto_slack, the Q-limit settings,
    # newton_update and power_mode, and a rescued template then carried a
    # different slack distribution than the batch asked for (#456). The
    # plain attempt is not repeated, it is the base solve that just failed.
    base_kw = (; islands_enabled = true, pf_kwargs...)
    base_flatstart = get(base_kw, :opt_flatstart, net.flatstart) === true
    for (name, variant_kw) in _rescue_kwargs_variants(base_kw, base_flatstart)
      # a fresh copy per strategy: a failed attempt leaves switched bus
      # types and a promoted slack behind, not only voltages
      rescued = deepcopy(net)
      println("rescue: AC solve did not converge, retrying with strategy '", name, "'.")
      rescued_ok = try
        r_it, r_erg = runpf!(rescued, base_ite, tol, 0; variant_kw...)
        r_erg == 0 && println("rescue: strategy '", name, "' converged after ", r_it, " iteration(s).")
        r_erg == 0
      catch err
        _rethrow_unless_solver_failure(err)
        false
      end
      if rescued_ok
        base_converged = true
        template = rescued
        break
      end
    end
    base_converged || println("rescue: no strategy converged.")
    if !base_converged
      @warn "ScenarioEngine: the base case did not converge even with the solver rescue ladder; scenarios start FLAT instead of warm."
      template = deepcopy(net)
      template.flatstart = true
    end
  end
  # Warm active set (0.30.2, `contingency.warm_active_set`): the base
  # case's clamped machines (bus name => reached side), read before the
  # hygiene below empties the logs, start every worker solve as PQ at that
  # limit (`qlimit_warm_clamps`); the release rule stays free to undo them.
  # Without a converged base case or with Q limits off there is nothing to
  # carry over, and one line says so.
  if warm_active_set
    qlimits_on = get(pf_kwargs, :qlimits_enabled, true) === true
    # number of carried machine buses, -1 when the set is not applied
    n_warm = -1
    note = if !base_converged
      "Warm active set: not applied, the base case did not converge."
    elseif !qlimits_on
      "Warm active set: not applied, Q limits are off."
    else
      bus_names = Dict{Int,String}(idx => name for (name, idx) in template.busDict)
      warm = Dict{String,Symbol}()
      for (bus, side) in template.qLimitEvents
        side in (:min, :max) || continue
        name = get(bus_names, bus, nothing)
        name === nothing || (warm[name] = side)
      end
      pf_kwargs = (; pf_kwargs..., qlimit_warm_clamps = warm)
      n_warm = length(warm)
      "Warm active set: $(length(warm)) clamped machine bus(es) of the base case carried into every outage."
    end
    # the service passes a Ref and writes the line into run.log; a library
    # call without one sees it on the console, the engine's only output
    # channel (println, as the rescue lines above), but not for an empty
    # set: nothing is carried over, the line would tell the caller nothing
    if warm_note !== nothing
      warm_note[] = note
    elseif n_warm != 0
      println(note)
    end
  end
  # template hygiene: the workers need the solved VOLTAGES, not the base
  # solver status or its Q-limit event logs
  # A converged base case: its solved voltages ARE the warm start of every
  # scenario, whatever start flag the imported net carried. A configured
  # flat start (power_flow.flatstart) left on the template turned every
  # :warm stage into a flat start without the start machinery
  # (case6495rte: 0 of 100 outages converged, 81 from the solved voltages).
  base_converged && (template.flatstart = false)
  template._rectangular_pf_status = nothing
  template._dc_pf_status = nothing
  empty!(template.qLimitLog)
  empty!(template.qLimitEvents)
  empty!(template.qLimitInitialPVRows)
  base_loadings = fill(NaN, length(template.branchVec))
  if base_converged
    calcNetLosses!(template)
    base_loadings = _base_branch_loadings(template)
  end
  names === nothing && (names = index === nothing ? contingency_names(net) : contingency_names(net, index))
  screen = screening_mode === :off ? nothing : _build_screening_state(template, base_converged, tol, pf_kwargs, base_loadings)
  base_refs = Set{Int}(Int(ps.comp.cFrom_bus) for ps in template.prosumpsVec if isSlack(ps))
  # islands always promote a generating unit (the solver does the same);
  # detected on the link-merged copy, as in every evaluation below
  for row in detect_ac_islands(first(_merged_pf_net(template; readonly = true)); promote_generators = true).rows
    row.chosen_ref_bus > 0 && push!(base_refs, Int(row.chosen_ref_bus))
  end
  # read without marking: marking would retype the template the workers copy
  base_isolated = Set{Int}(_isolated_buses(template; links = true))
  return ScenarioEngine(template, base_converged, base_loadings, names, index, vm_min_pu, vm_max_pu, maxIte, tol, ladder, pf_kwargs, screening_mode, screening_margin_pct, screen, base_refs, base_isolated, warm_cold_check, warm_cold_check_margin_pu, base_ite, nothing)
end

# --- worker reset -------------------------------------------------------------

# Copy every scalar-valued field (numbers, enums, symbols, strings, and
# `nothing`) from src to dst. Component references, vectors, and dicts are
# deliberately left alone: reassigning them would alias template-owned
# mutable objects into the worker.
# Generated per type: a loop over fieldnames reads every field as Any and
# boxed each Float64 (3.2M allocations per scenario reset on a 70k-bus net).
# The decision is made from the declared field type where it can be: a
# field whose type holds only scalars is copied, one that holds no scalar
# is skipped, and only a mixed field type (Any, Union{Nothing,Vector}) is
# checked at run time, with the same test as before.
const _ScenarioScalar = Union{Nothing,Number,Symbol,AbstractString,Enum}

@generated function _scenario_copy_scalar_fields!(dst::T, src::T) where {T}
  body = Expr(:block)
  for (i, f) in enumerate(fieldnames(T))
    # the power-mode cache belongs to the worker, never to the template:
    # a template without one (`nothing`, e.g. a rescued or flat base case)
    # would otherwise wipe the worker's cache after every scenario (#457)
    f === :_power_cache && continue
    FT = fieldtype(T, i)
    q = QuoteNode(f)
    if FT <: _ScenarioScalar
      push!(body.args, :(setfield!(dst, $q, getfield(src, $q))))
    elseif typeintersect(FT, _ScenarioScalar) !== Union{}
      push!(body.args, :(let v = getfield(src, $q)
        v isa _ScenarioScalar && setfield!(dst, $q, v)
      end))
    end
  end
  push!(body.args, :(return nothing))
  return body
end

"""
    _reset_scenario_worker!(work, template) -> Nothing

Reset a working copy to the template state after an evaluation. The patch
itself is already undone (undo log replay, prosumer reinsertion); what
remains is everything a SOLVE mutates: node voltages and types, branch
status/flow/loss fields, prosumer write-backs, the isolated-node registry
(with the list of buses the marking isolated itself),
slack rows, Q-limit tables and logs, loss accumulators, and the solver
status. The step-3 acceptance test proves the reset with the SCF
reflection comparison: after evaluations with solves, the worker equals
the template bitwise on every compared field. Transformer tap CONTROLLER
state is not reset here: scenario nets with active tap controllers are
rejected at validation time (step 2), so no engine path moves a tap.
"""
function _reset_scenario_worker!(work::Net, template::Net)
  _scenario_copy_scalar_fields!(work, template)
  for i in eachindex(template.nodeVec)
    _scenario_copy_scalar_fields!(work.nodeVec[i], template.nodeVec[i])
  end
  for i in eachindex(template.branchVec)
    wb = work.branchVec[i]
    tb = template.branchVec[i]
    _scenario_copy_scalar_fields!(wb, tb)
    # BranchFlow is immutable: sharing the template's object aliases nothing
    # a solve could change (a solve assigns a new one), and it costs no copy
    wb.fBranchFlow = tb.fBranchFlow
    wb.tBranchFlow = tb.tBranchFlow
  end
  for i in eachindex(template.prosumpsVec)
    _scenario_copy_scalar_fields!(work.prosumpsVec[i], template.prosumpsVec[i])
  end
  for i in eachindex(template.shuntVec)
    _scenario_copy_scalar_fields!(work.shuntVec[i], template.shuntVec[i])
  end
  for i in eachindex(template.linkVec)
    _scenario_copy_scalar_fields!(work.linkVec[i], template.linkVec[i])
  end
  for (wv, tv) in ((work.slackVec, template.slackVec), (work.isoNodes, template.isoNodes), (work._marked_iso, template._marked_iso), (work.qmin_pu, template.qmin_pu), (work.qmax_pu, template.qmax_pu))
    empty!(wv)
    append!(wv, tv)
  end
  for (wv, tv) in ((work.totalLosses, template.totalLosses), (work.totalBusPower, template.totalBusPower), (work.qLimitLog, template.qLimitLog), (work.qLimitInitialPVRows, template.qLimitInitialPVRows))
    empty!(wv)
    append!(wv, tv)
  end
  empty!(work.qLimitEvents)
  merge!(work.qLimitEvents, template.qLimitEvents)
  work.control_result = template.control_result
  work._rectangular_pf_status = template._rectangular_pf_status
  work._dc_pf_status = template._dc_pf_status
  return nothing
end

# --- screening ----------------------------------------------------------------

# Everything ONE Woodbury-corrected Newton step needs, captured once from the
# solved template: the expanded Y-bus (bus index == matrix index, isolated
# buses as zero rows), the solved state, the residual layout, the factorized
# base Jacobian, and the bridge set (outages that split the graph are never
# screened). Immutable and shared read-only across worker threads.
struct ScreeningState
  # closed couplers contracted as in the power flow, the template itself
  # without any; reps maps a bus to the one that stands for its group
  net::Net
  reps::Vector{Int}
  couplers::Vector{CouplerGroup}
  Ybus::SparseMatrixCSC{ComplexF64,Int}
  V0::Vector{ComplexF64}
  S0::Vector{ComplexF64}
  bus_types::Vector{Symbol}
  Vset::Vector{Float64}
  slack_idx::Int
  non_slack::Vector{Int}
  J0::SparseMatrixCSC{Float64,Int}
  lu0::Any
  bridges::Set{Int}
  base_island_count::Int
  iso::Set{Int}
  # distributed slack: the base participation state with
  # lambda = 0 (the solved template dispatch already carries the base
  # correction, so the augmented residual vanishes at zero). Shared
  # read-only; every scenario works on its own copy. `nothing` for
  # classical batches.
  ds::Any
  # base-case loading in percent per branch index (NaN without a rating):
  # the reference of the change-based loading flag; couplers after branches
  base_loading::Vector{Float64}
end

# Why the screening estimate cannot run on this network, `nothing` when it
# can: a voltage-dependent controller (Q(U)/P(U) at a prosumer, a
# voltage-dependent shunt) makes the injections depend on the voltage, which
# the one-step estimate on the base factorisation does not model. One source
# for the screening build below and the service's run.log line, so a batch
# that asked for screening says why none happened (case6495rte: 91 P(U)/Q(U)
# controllers from the MATPOWER import, "0 of 9019 screened" without a word).
function _screening_unavailable_reason(net::Net)::Union{Nothing,String}
  has_voltage_dependent_control(net) && return "the network has voltage-dependent controllers (Q(U)/P(U) or voltage-dependent shunts), which the one-step estimate does not model"
  return nothing
end

# Build the screening state, or return nothing when screening cannot be
# trusted on this template: base not converged, voltage-dependent
# injections (the specified-S vector is state dependent), a residual that
# is not actually converged at the captured state (Q-limit or controller
# write-back left types and schedule inconsistent), or a singular base
# Jacobian. A distributed-slack batch builds the AUGMENTED
# system: the participation state at lambda = 0 (the solved template
# dispatch already carries the base correction), one extra state and
# residual row, same factorization machinery.
function _build_screening_state(template::Net, base_converged::Bool, tol::Float64, pf_kwargs, base_loadings::Vector{Float64} = fill(NaN, length(template.branchVec) + length(template.linkVec)))
  base_converged || return nothing
  _screening_unavailable_reason(template) === nothing || return nothing
  couplers = _coupler_groups(template)
  template, reps, _ = _merged_pf_net(template)
  n = length(template.nodeVec)
  Yred = createYBUS(net = template, sparse = true)
  Ybus = size(Yred, 1) == n ? Yred : _expand_ybus_for_isolated_nodes(Yred, n, template.isoNodes)
  V0, slack_idx = initialVrect(template; flatstart = false)
  # The EFFECTIVE specification at the solved state, not the schedule: a
  # Q-limit clamp demotes a PV bus to PQ with Q held at the limit, so the
  # scheduled Q of buildComplexSVec would leave a spurious base residual
  # there. The calculated injections ARE what the solver converged on
  # (identical to the schedule wherever no clamp acted), and the base
  # residual then vanishes by construction on every P/Q row.
  S0 = calc_injections(Ybus, V0)
  Vset = _bus_voltage_setpoints_from_prosumers(template)
  bus_types = Vector{Symbol}(undef, n)
  for (k, node) in enumerate(template.nodeVec)
    bt = getNodeType(node)
    if bt == Slack
      bus_types[k] = :Slack
    elseif bt == PV
      bus_types[k] = :PV
    elseif bt == PQ
      bus_types[k] = :PQ
    elseif bt == Isolated
      bus_types[k] = :PQ
      S0[k] = 0.0 + 0.0im
    else
      return nothing
    end
  end
  # distributed slack (4b): rebuild the participation state on the solved
  # template with the SAME options the batch hands the solver; a build
  # failure or a classical fallback leaves ds = nothing (classical screen
  # for ref_only fallback, full runs when the batch still solves with
  # dslack because the dimensions would not match)
  kw = Dict(pairs(pf_kwargs))
  ds = nothing
  if get(kw, :distributed_slack_enabled, false) == true
    ds = try
      build_distributed_slack_state(template, bus_types; p_mode = get(kw, :distributed_slack_p_mode, :pg_weighted), fallback = get(kw, :distributed_slack_fallback, :error), weights = get(kw, :distributed_slack_weights, Dict{String,Float64}()), respect_p_limits = get(kw, :distributed_slack_respect_p_limits, true), island_label = template.name)
    catch err
      _rethrow_unless_solver_failure(err)
      return nothing
    end
    ds === nothing && return nothing
    ds.lambda = 0.0
    ds.lambda_trial = 0.0
    ds.delta_lambda = 0.0
  end
  F0 = try
    mismatch_rectangular(Ybus, V0, S0, bus_types, Vset, slack_idx; dslack = ds)
  catch err
    _rethrow_unless_solver_failure(err)
    return nothing
  end
  # the captured state must BE the solved state; a large residual means the
  # capture is inconsistent with what the solver converged on
  maximum(abs, F0) <= max(1.0e-6, 100.0 * tol) || return nothing
  non_slack = non_slack_indices(n, slack_idx)
  iso_set = Set(template.isoNodes)
  # the builder pins the rows of the isolated buses (empty Ybus column) with
  # unit entries, so J0 is regular and J1 - J0 cancels them again
  J0 = try
    build_rectangular_jacobian_pq_pv(Ybus, V0, bus_types, Vset, slack_idx; dslack = ds)
  catch err
    _rethrow_unless_solver_failure(err)
    return nothing
  end
  # a singular base Jacobian is the expected failure here: no screening
  lu0 = try
    lu(J0)
  catch err
    _rethrow_unless_solver_failure(err)
    return nothing
  end
  base_loading = copy(base_loadings)
  return ScreeningState(template, reps, couplers, Ybus, V0, S0, bus_types, Vset, slack_idx, non_slack, J0, lu0, _scenario_bridge_branches(template), length(detect_ac_islands(template).rows), iso_set, ds, base_loading)
end

# Per-scenario copy of the shared participation state (lambda_trial is
# mutated during the residual evaluations, and the shared state is read
# concurrently by other chunks). For a generator outage the lost units'
# factors go to zero and the surviving factors are renormalized;
# `nothing` when no participant is left (the augmented
# system loses its lambda state, dimensions no longer match the base
# factorization, the full run owns that).
function _screen_dslack_for_outage(ds, removed::AbstractVector{Int})
  ds === nothing && return (nothing, true)
  table = ds.gen_table
  if !isempty(removed)
    surviving = [row for row in table if !(row.gen_index in removed)]
    if length(surviving) != length(table)
      isempty(surviving) && return (nothing, false)
      wsum = sum(row.weight for row in surviving)
      (isfinite(wsum) && wsum > 0.0) || return (nothing, false)
      n_alpha = length(ds.alpha)
      alpha = zeros(Float64, n_alpha)
      table2 = similar(surviving, 0)
      for row in surviving
        a = row.weight / wsum
        push!(table2, (bus = row.bus, gen_index = row.gen_index, weight = row.weight, alpha = a))
        alpha[row.bus] += a
      end
      return (DistributedSlackState(alpha, 0.0, 0.0, 0.0, ds.mode, ds.respect_p_limits, table2, ds.dropped), true)
    end
  end
  return (DistributedSlackState(copy(ds.alpha), 0.0, 0.0, 0.0, ds.mode, ds.respect_p_limits, copy(table), ds.dropped), true)
end

# Solve (J0 + ΔJ) x = b through the factorized base: ΔJ = J1 - J0 is confined
# to the rows and columns an outage touches, so the correction is a small
# Woodbury block (column-side U Sel' or row-side Sel W', whichever is
# smaller). Returns nothing when the update is not low-rank or the capacitance
# matrix is singular; the caller then falls back to the full run.
function _screen_woodbury_solve(lu0, J0::SparseMatrixCSC{Float64,Int}, J1::SparseMatrixCSC{Float64,Int}, b::Vector{Float64})
  dJ = J1 - J0
  nz = nnz(dJ)
  nz == 0 && return lu0 \ b
  rows_nz, cols_nz, _ = findnz(dJ)
  rows = sort!(unique(rows_nz))
  cols = sort!(unique(cols_nz))
  k = min(length(rows), length(cols))
  # above 32 rows the dense correction costs more than it saves; the caller
  # reports :rank
  k > 32 && return :rank
  x0 = lu0 \ b
  local corr
  try
    if length(cols) <= length(rows)
      U = Matrix(dJ[:, cols])
      Z = lu0 \ U
      M = Matrix{Float64}(LinearAlgebra.I, length(cols), length(cols)) + Z[cols, :]
      corr = Z * (M \ x0[cols])
    else
      m = size(J0, 1)
      U = zeros(Float64, m, length(rows))
      for (i, r) in enumerate(rows)
        U[r, i] = 1.0
      end
      W = Matrix(dJ[rows, :])
      Z = lu0 \ U
      M = Matrix{Float64}(LinearAlgebra.I, length(rows), length(rows)) + W * Z
      corr = Z * (M \ (W * x0))
    end
  catch err
    _rethrow_unless_solver_failure(err)
    return nothing
  end
  return x0 - corr
end

# An estimate is only trusted when the one-step solution nearly satisfies
# the outage equations: above this max-abs residual (pu power / pu voltage
# rows) the scenario is flagged for the full run regardless of its margins.
# History: 0.02 came from the case118 acceptance (a 0.047 pu residual hid a
# 0.05 pu voltage-drop underestimate); case300 then forced 0.005, its
# outage 57-63 collapses buses 63/64/526 to 0.84 pu while the one-step
# residual is only 0.0104 (a flat mismatch near the local collapse), so
# the gate holds a factor of two below that.
const _SCREENING_TRUST_MISMATCH_PU = 0.005

# Scheduled reactive injection of a bus in pu without the units `removed`
# (positions in prosumpsVec), as buildComplexSVec sums it.
function _scheduled_q_pu(net::Net, bus::Int, removed)::Float64
  q = 0.0
  for (k, ps) in enumerate(net.prosumpsVec)
    (k in removed || getPosumerBusIndex(ps) != bus) && continue
    q += (isGenerator(ps) ? 1.0 : -1.0) * something(ps.qVal, 0.0)
  end
  return q / net.baseMVA
end

# the answer of _screen_outage for a scenario that CANNOT be estimated:
# the reason names the category (the calibration report breaks the
# screening share's denominator down by exactly these)
_screen_unscreenable(reason::Symbol) = (flagged = true, estimate = nothing, est_overloads = OverloadRecord[], est_violations = String[], reason = reason)

# Does opening `branches` split the closed-branch graph? Components are
# counted over the buses that carry a closed branch or link in the base
# case (closed links count as connectivity, as in the bridge search); an
# event that leaves more components than the base has islands a part of
# the network, which the one-step estimate cannot represent.
function _screen_event_splits_graph(net::Net, branches::AbstractSet{Int})::Bool
  n = length(net.nodeVec)
  function components(skip)
    parent = collect(1:n)
    root(i) = (while parent[i] != i; parent[i] = parent[parent[i]]; i = parent[i]; end; i)
    touched = falses(n)
    for (k, br) in enumerate(net.branchVec)
      (br.status == 1 && branch_terminal_state(br) === :closed) || continue
      f = Int(br.fromBus)
      t = Int(br.toBus)
      touched[f] = touched[t] = true
      (skip && k in branches) && continue
      a, b = root(f), root(t)
      a == b || (parent[max(a, b)] = min(a, b))
    end
    for lk in net.linkVec
      lk.status == 1 || continue
      f = Int(lk.fromBus)
      t = Int(lk.toBus)
      (1 <= f <= n && 1 <= t <= n) || continue
      touched[f] = touched[t] = true
      a, b = root(f), root(t)
      a == b || (parent[max(a, b)] = min(a, b))
    end
    return count(i -> touched[i] && root(i) == i, 1:n)
  end
  return components(true) > components(false)
end

# Screen one outage: one Woodbury-corrected Newton step from the base state
# under the outaged model, then estimated loadings and voltages from the
# trial state. An outage of several members (a correlated event, an N-2
# pair) removes every branch from the Y-bus and every unit from the
# injections in the same step. Always returns a NamedTuple; `estimate ===
# nothing` with a `reason` when the scenario is not screenable
# (:no_screening_state, :three_winding_transformer, :link,
# :branch_not_closed, :bridge, :splits_graph, :isolated_endpoint,
# :slack_unit, :invalid_bus, :isolated_bus, :last_participant, :rank,
# :numeric), otherwise the flag decision plus the estimate (`reason` is
# :structural_pv_gen when the structural flag fired, :ok otherwise).
#
# A coupler (link) member is not screened: opening a link changes the bus
# structure itself (the solver contracts closed-link clusters into one bus
# before the Y-bus is built), so the outaged model is no low-rank update of
# the base Y-bus and the factorization of the base Jacobian does not apply.
function _screen_outage(engine::ScenarioEngine, it::_ScenarioOutageItem)
  sc = engine.screen
  sc === nothing && return _screen_unscreenable(:no_screening_state)
  # a three-winding transformer isolates its star point when all legs open;
  # the case goes to the full run as before 0.40.0
  it.label.kind === :transformer3w && return _screen_unscreenable(:three_winding_transformer)
  any(m -> m[1] === :link, it.members) && return _screen_unscreenable(:link)
  template = sc.net
  branches = Int[k for (m, k) in it.members if m === :branch]
  gens = Int[k for (m, k) in it.members if m === :gen]
  outaged = Set{Int}(branches)
  Yb = sc.Ybus
  S1 = sc.S0
  types1 = sc.bus_types
  for k in branches
    br = template.branchVec[k]
    (br.status == 1 && branch_terminal_state(br) === :closed) || return _screen_unscreenable(:branch_not_closed)
  end
  if length(branches) == 1
    only(branches) in sc.bridges && return _screen_unscreenable(:bridge)
  elseif length(branches) > 1
    _screen_event_splits_graph(template, outaged) && return _screen_unscreenable(:splits_graph)
  end
  if !isempty(branches)
    Yb = copy(sc.Ybus)
    for k in branches
      br = template.branchVec[k]
      f = Int(br.fromBus)
      t = Int(br.toBus)
      (f in sc.iso || t in sc.iso) && return _screen_unscreenable(:isolated_endpoint)
      y11, y12, y21, y22 = calcAdmittance(br, br.comp.cVN, template.baseMVA)
      Yb[f, f] -= y11
      Yb[t, t] -= y22
      Yb[f, t] -= y12
      Yb[t, f] -= y21
    end
  end
  removed_units = Set{Int}(gens)
  if !isempty(gens)
    S1 = copy(sc.S0)
    for p in gens
      ps = template.prosumpsVec[p]
      # losing a slack unit changes the reference structure; the full run owns that
      isSlack(ps) && return _screen_unscreenable(:slack_unit)
      bus = getPosumerBusIndex(ps)
      (1 <= bus <= length(template.nodeVec)) || return _screen_unscreenable(:invalid_bus)
      bus in sc.iso && return _screen_unscreenable(:isolated_bus)
      S1[bus] -= ComplexF64(something(ps.pVal, 0.0), something(ps.qVal, 0.0)) / template.baseMVA
    end
    # a PV bus whose last regulating unit leaves becomes PQ (per bus, after
    # all units of the outage are gone)
    for bus in unique(getPosumerBusIndex(template.prosumpsVec[p]) for p in gens)
      sc.bus_types[bus] === :PV || continue
      survivor = any(isGenerator(other) && isRegulating(other) && getPosumerBusIndex(other) == bus for (q, other) in enumerate(template.prosumpsVec) if !(q in removed_units))
      if !survivor
        types1 === sc.bus_types && (types1 = copy(sc.bus_types))
        types1[bus] = :PQ
        # S0 carries the solved Q of the lost voltage control; what stays at
        # the bus is the schedule of the remaining units and loads
        S1[bus] = complex(real(S1[bus]), _scheduled_q_pu(template, bus, removed_units))
      end
    end
  end
  ds1, screenable = _screen_dslack_for_outage(sc.ds, gens)
  screenable || return _screen_unscreenable(:last_participant)
  # Structural flag (case300 Gen_115#205 finding): the outage of a
  # REGULATING unit shrinks its bus's aggregated Q capability, which is
  # invisible to a residual step whenever the unit's schedule is (near)
  # zero, yet the full solve may clamp at the smaller Q limit and demote
  # the bus (vmin collapsed by 0.062 pu behind a 4e-13 pu residual there,
  # at a bus the BASE solve had already clamped from PV to PQ, so the bus
  # type alone is not the criterion). Any bus that carries regulating
  # generation, whether currently PV or Q-clamped PQ, is in that class; a
  # modeled PV-to-PQ demotion (last regulator lost, the bus type changed)
  # shows in the residual and needs no flag. No m2 gate can see this
  # class, so it is flagged structurally, like bridge outages.
  structural_flag = false
  for p in gens
    bus0 = getPosumerBusIndex(template.prosumpsVec[p])
    (1 <= bus0 <= length(sc.bus_types) && sc.bus_types[bus0] !== :Slack && types1[bus0] === sc.bus_types[bus0]) || continue
    regulating_here = any(isGenerator(other) && isRegulating(other) && getPosumerBusIndex(other) == bus0 for other in template.prosumpsVec)
    regulating_here && (structural_flag = true)
  end
  F1 = mismatch_rectangular(Yb, sc.V0, S1, types1, sc.Vset, sc.slack_idx; dslack = ds1)
  m1 = maximum(abs, F1)
  J1 = try
    build_rectangular_jacobian_pq_pv(Yb, sc.V0, types1, sc.Vset, sc.slack_idx; dslack = ds1)
  catch err
    _rethrow_unless_solver_failure(err)
    return _screen_unscreenable(:numeric)
  end
  rhs = Vector{Float64}(undef, length(F1))
  @. rhs = -F1
  dx = _screen_woodbury_solve(sc.lu0, sc.J0, J1, rhs)
  dx === :rank && return _screen_unscreenable(:rank)
  dx === nothing && return _screen_unscreenable(:numeric)
  Vest = _apply_rectangular_delta(sc.V0, dx, sc.slack_idx, sc.non_slack, 1.0)
  all(isfinite, reinterpret(Float64, Vest)) || return _screen_unscreenable(:numeric)
  # the post-step residual is evaluated at the FULL step state, for the
  # augmented system including the estimated lambda
  lambda_est = ds1 === nothing ? 0.0 : dx[end]
  ds1 === nothing || (ds1.lambda_trial = lambda_est)
  F2 = mismatch_rectangular(Yb, Vest, S1, types1, sc.Vset, sc.slack_idx; dslack = ds1)
  m2 = maximum(abs, F2)
  reduced = m2 < m1
  # estimated loadings over the rated, fully closed branches (the estimate
  # mirrors _contingency_metrics but reads the trial state, writes nothing)
  max_loading = NaN
  loading_flag = false
  est_overloads = OverloadRecord[]
  for (bi, br2) in enumerate(template.branchVec)
    bi in outaged && continue
    br2.status == 1 || continue
    branch_terminal_state(br2) === :closed || continue
    rating = br2.sn_MVA
    (rating === nothing || !isfinite(rating) || rating <= 0.0) && continue
    from = Int(br2.fromBus)
    to = Int(br2.toBus)
    (from in sc.iso || to in sc.iso) && continue
    s_from = abs(_closed_branch_flow_pu(Vest, from, to, br2, 1)) * template.baseMVA
    s_to = abs(_closed_branch_flow_pu(Vest, to, from, br2, 2)) * template.baseMVA
    s_mva = max(s_from, s_to)
    loading = 100.0 * s_mva / rating
    (isnan(max_loading) || loading > max_loading) && (max_loading = loading)
    # Change-based loading flag: the error of the one-step estimate grows
    # with the change the outage causes on a branch, the base value is the
    # converged solution. A branch flags when its estimate plus that change
    # (at least 1 point, at most the margin) reaches 100 percent. Without a
    # base value the full margin applies, as before. A branch the base case
    # already loads near its limit no longer flags every outage of the
    # network (case_ACTIVSg2000: a transformer at 92.7 percent flagged all
    # 2756 screenable outages; zero of 3638 missed with the rule, and the
    # calibration networks case118, case300 and the tiled grids unchanged).
    base_b = sc.base_loading[bi]
    unc = isnan(base_b) ? engine.screening_margin_pct : min(engine.screening_margin_pct, max(1.0, abs(loading - base_b)))
    loading + unc >= 100.0 && (loading_flag = true)
    if loading > 100.0
      base = engine.base_loadings[bi]
      push!(est_overloads, OverloadRecord(engine.names.branch[bi], loading, base, loading - base, s_mva, rating))
    end
  end
  Vbus = Vest[sc.reps]
  for g in sc.couplers
    first(g.buses) in sc.iso && continue
    for (k, lim, p) in zip(g.links, g.s_limit, _coupler_powers(g, Vbus, template.baseMVA, outaged, gens; estimate = true))
      loading = 100.0 * abs(p) / (lim * abs(Vbus[first(g.buses)]))
      base = get(sc.base_loading, length(template.branchVec) + k, NaN)
      loading + (isnan(base) ? engine.screening_margin_pct : min(engine.screening_margin_pct, max(1.0, abs(loading - base)))) >= 100.0 && (loading_flag = true)
      max_loading = _coupler_overload!(est_overloads, max_loading, engine.names.link[k], loading, abs(p), base)
    end
  end
  sort!(est_overloads; by = o -> -o.loading_pct)
  vmin = Inf
  vmax = -Inf
  est_violations = String[]
  bus_names = Dict{Int,String}(idx => name for (name, idx) in template.busDict)
  # three-winding star points are no buses for the voltage band (as in
  # _contingency_metrics)
  stars = _three_winding_star_points(template)
  for node in template.nodeVec
    (sc.reps[node.busIdx] in sc.iso || node.busIdx in stars) && continue
    vm = abs(Vbus[node.busIdx])
    isfinite(vm) || continue
    vmin = min(vmin, vm)
    vmax = max(vmax, vm)
    if _outside_voltage_band(vm, engine.vm_min_pu, engine.vm_max_pu)
      push!(est_violations, get(bus_names, node.busIdx, getCompName(node.comp)))
    end
  end
  vmin = isfinite(vmin) ? vmin : NaN
  vmax = isfinite(vmax) ? vmax : NaN
  # flag rule: near a loading limit, near a voltage band limit
  # (margin_pct of the band width), a screening step that failed to reduce
  # the mismatch, or a post-step residual too large to trust the
  # linearization (the case118 acceptance run showed a 0.047 pu residual
  # hiding a 0.05 pu voltage-drop underestimate; 0.02 pu keeps a safety
  # factor of two below that while releasing the well-conditioned bulk)
  vband = engine.vm_max_pu - engine.vm_min_pu
  vmargin = engine.screening_margin_pct / 100.0 * vband
  flagged = structural_flag
  flagged |= !reduced
  flagged |= !(m2 <= _SCREENING_TRUST_MISMATCH_PU)
  # distributed slack (4b): limits are NOT applied in the estimate; a
  # participating unit whose estimated output leaves its P band flags the
  # scenario, so the water filling of the full solve handles exactly those
  if ds1 !== nothing
    for row in ds1.gen_table
      (1 <= row.gen_index <= length(template.prosumpsVec)) || continue
      ps2 = template.prosumpsVec[row.gen_index]
      p_est = something(ps2.pVal, 0.0) + row.alpha * lambda_est * template.baseMVA
      lo = ps2.minP
      hi = ps2.maxP
      if (lo !== nothing && isfinite(lo) && p_est < lo) || (hi !== nothing && isfinite(hi) && p_est > hi)
        flagged = true
        break
      end
    end
  end
  flagged |= loading_flag
  flagged |= !isnan(vmin) && vmin <= engine.vm_min_pu + vmargin
  flagged |= !isnan(vmax) && vmax >= engine.vm_max_pu - vmargin
  estimate = (max_loading_pct = max_loading, vmin_pu = vmin, vmax_pu = vmax, mismatch_start = m1, mismatch_after = m2)
  return (flagged = flagged, estimate = estimate, est_overloads = est_overloads, est_violations = est_violations, reason = structural_flag ? :structural_pv_gen : :ok)
end

# result row for a scenario that STAYED screened (no full run): the metric
# columns carry the estimates, start_used reads :screen
function _screened_result(engine::ScenarioEngine, it::_ScenarioOutageItem, scr)::ContingencyResult
  est = scr.estimate
  lbl = it.label
  severity = lbl.weight * max(0.0, isnan(est.max_loading_pct) ? 0.0 : est.max_loading_pct - 100.0)
  sc = engine.screen
  return ContingencyResult(lbl.name, lbl.kind, lbl.elements, lbl.weight, true, 0, :screen, est.vmax_pu, est.vmin_pu, est.max_loading_pct, severity, scr.est_overloads, scr.est_violations, sc === nothing ? 0 : sc.base_island_count, 0.0, nothing)
end

"""
    ScenarioResult

Outcome of one scenario under an engine with screening: the
full [`ContingencyResult`](@ref) surface (all its fields forward)
plus `screened` (true when the full run was skipped and the metric columns
carry the screening estimates) and `screening_estimate` (the estimate
tuple: estimated worst loading, voltage envelope, and the screening-step
mismatch before and after; `nothing` when no estimate was computed).
"""
struct ScenarioResult
  result::ContingencyResult
  screened::Bool
  screening_estimate::Union{Nothing,NamedTuple}
end

function Base.getproperty(r::ScenarioResult, f::Symbol)
  f in (:result, :screened, :screening_estimate) && return getfield(r, f)
  return getfield(getfield(r, :result), f)
end

Base.propertynames(::ScenarioResult) = (fieldnames(ContingencyResult)..., :result, :screened, :screening_estimate)

"""
    writeContingencyResultsCSV(path, results::Vector{ScenarioResult}; format = "technical")

The [`ContingencyResult`](@ref) CSV with the two screening columns appended:
`screened` and the compact estimate
`max_loading_pct|vmin_pu|vmax_pu` (empty when no estimate was computed).
With screening `:off` the engine returns plain `ContingencyResult` rows and
the classic writer runs with the same `format`, so the two stay in the same
shape for one run. `format` (`technical`/`excel_de`/`excel_us`) sets the
delimiter and number formatting like every other CSV artifact a run writes
(issue #376); `excel_de` reproduces the previous hardcoded semicolon
delimiter.
"""
function writeContingencyResultsCSV(path::AbstractString, results::Vector{ScenarioResult}; format = result_csv_format())
  header = ("name", "kind", "elements", "weight", "converged", "iterations", "start_used", "min_vm_pu", "max_vm_pu", "max_branch_loading_pct", "severity", "overloads", "voltage_violations", "island_count", "shed_load_mw", "error", "screened", "screening_estimate")
  resolved_format = _resolve_detailed_csv_format(format)
  rows = (
    begin
      r = sr.result
      overloads = join(["$(o.name)@$(round(o.loading_pct; digits = 1))" for o in r.overloads], ",")
      # the screening estimate is one cell with its own separator, so its
      # numbers are formatted here and travel as text
      est = sr.screening_estimate === nothing ? "" : string(_format_csv_number(sr.screening_estimate.max_loading_pct, resolved_format), "|", _format_csv_number(sr.screening_estimate.vmin_pu, resolved_format), "|", _format_csv_number(sr.screening_estimate.vmax_pu, resolved_format))
      (
        r.name,
        String(r.kind),
        join(r.elements, "|"),
        r.weight,
        r.converged,
        r.iterations,
        String(r.start_used),
        r.min_vm_pu,
        r.max_vm_pu,
        r.max_branch_loading_pct,
        r.severity,
        overloads,
        join(r.voltage_violations, ","),
        r.island_count,
        r.shed_load_mw,
        r.error === nothing ? "" : r.error,
        sr.screened,
        est,
      )
    end for sr in results
  )
  write_result_csv(path, header, rows; format = format)
  return path
end

printContingencyResults(results::Vector{ScenarioResult}; max_rows::Int = 50, sort_by::Symbol = :severity) = printContingencyResults(stdout, results; max_rows = max_rows, sort_by = sort_by)

function printContingencyResults(io::IO, results::Vector{ScenarioResult}; max_rows::Int = 50, sort_by::Symbol = :severity)
  screened = count(r -> r.screened, results)
  screened > 0 && println(io, "screened rows (start = screen): ", screened, " of ", length(results), " carry first-order ESTIMATES in the metric columns, not full solves")
  return printContingencyResults(io, ContingencyResult[r.result for r in results]; max_rows = max_rows, sort_by = sort_by)
end

buildContingencyReport(results::AbstractVector{ScenarioResult}; top::Int = 10) = buildContingencyReport(ContingencyResult[r.result for r in results]; top = top)

# --- evaluation ---------------------------------------------------------------

# What a catch of this file may turn into an outcome is a failure of the
# SOLVE: the island validation, a singular matrix, a participation set that
# cannot be built, a diverged iteration. An interrupt and an abort go on as
# they are, and so does a defect of the calling code (a keyword the solver
# does not know, a missing binding, a wrong type or field): reported as
# "not converged", "islanded" or "screening unavailable" it would look like
# a finding about the network. An unknown keyword did read as "islanded
# without reference", because the error text lists the solver's keywords.
function _rethrow_unless_solver_failure(err)
  (err isa InterruptException || err isa PowerFlowAborted) && rethrow(err)
  (err isa MethodError || err isa UndefKeywordError || err isa UndefVarError || err isa TypeError || err isa FieldError) && rethrow(err)
  return nothing
end

# Take the parts of the net that hold no unit after an outage (`rows` of
# detect_ac_islands without a reference) out of service: their branches open
# and the marking isolates their buses, the state a single cut-off bus is in.
# The worker reset closes the branches again.
function _cut_off_parts_without_unit!(work::Net, rows)
  for row in rows, k in row.branches
    br = work.branchVec[k]
    br.status = 0
    br.from_status = 0
    br.to_status = 0
  end
  markIsolatedBuses!(net = work, log = false, links = true)
  return nothing
end

# What an outage cut off: the buses by name, their load and the units among
# them (`nothing` when it cut off none). The scheduled values of the
# prosumers at those buses are summed, a generating unit counts with its
# scheduled active power (0 MW for a synchronous condenser).
struct _CutOff
  buses::String
  load_mw::Float64
  units::Int
  gen_mw::Float64
end

function _cut_off_of(net::Net, cut_off::Vector{Int})
  isempty(cut_off) && return nothing
  names = Dict{Int,String}(idx => bus for (bus, idx) in net.busDict)
  buses = Set(cut_off)
  units = [(isGenerator(ps), something(ps.pVal, 0.0)) for ps in net.prosumpsVec if Int(ps.comp.cFrom_bus) in buses]
  return _cut_off_of(String[get(names, i, string(i)) for i in first(cut_off, 5)], length(cut_off), units)
end

# `listed_names`: the first buses by name, `n` how many are cut off, `at_buses`
# their units and loads as (is a generator, scheduled MW)
function _cut_off_of(listed_names::Vector{String}, n::Int, at_buses)
  load_mw = 0.0
  gen_mw = 0.0
  units = 0
  for (generator, p) in at_buses
    if generator
      units += 1
      gen_mw += p
    else
      load_mw += p
    end
  end
  listed = join(listed_names, ", ")
  n > 5 && (listed *= ", ...")
  return _CutOff("$(n == 1 ? "bus" : "buses") $(listed)", load_mw, units, gen_mw)
end

_shed_load_mw(c::Union{Nothing,_CutOff})::Float64 = c === nothing ? 0.0 : c.load_mw
_cut_off_text(c::_CutOff) = "$(c.buses) cut off, $(_lost_supply_text(c.load_mw, c.units, c.gen_mw))"

# The note of a solved case. The leading "islanded" is the token the result
# filters look for.
_cut_off_note(::Nothing) = nothing
_cut_off_note(c::_CutOff) = "islanded: $(_cut_off_text(c)); the remaining network solved"

# The error line of a case whose remaining network did not solve: the solver
# message first, then what the outage cut off. Without the "islanded" token,
# the case counts as not converged.
_failure_text(msg::AbstractString, ::Nothing) = msg
_failure_text(msg::AbstractString, c::_CutOff) = "$(msg); $(_cut_off_text(c))"

# The note of a case that solved on a reference the outage made necessary.
# It follows the note of cut-off buses where both apply. The wording keeps
# clear of the token the islanding filter looks for: a taken-over
# reference alone is a solved case, not a loss of load.
function _reference_note(net::Net, buses::Vector{Int}, cut_off_note)
  isempty(buses) && return cut_off_note
  names = Dict{Int,String}(idx => bus for (bus, idx) in net.busDict)
  return _reference_note(String[get(names, b, string(b)) for b in buses], cut_off_note)
end

function _reference_note(buses::Vector{String}, cut_off_note)
  isempty(buses) && return cut_off_note
  text = "reference taken over by $(length(buses) == 1 ? "bus" : "buses") $(join(buses, ", ")) (the outage removed the reference)"
  return cut_off_note === nothing ? text : string(cut_off_note, "; ", text)
end

# The post-outage evaluation, verbatim from the pre-engine
# _run_one_contingency: island marking and precheck, the per-case
# start-value ladder over a warm-start snapshot, metrics on success. The
# snapshot is taken AFTER markIsolatedBuses! on purpose: isolation zeroes
# the isolated bus voltages, and the warm start of every ladder stage must
# include those zeroes (bitwise with the old per-case deepcopy path).
function _evaluate_outaged_net!(engine::ScenarioEngine, work::Net, lbl::_CaseLabel; cold::Bool = false)
  # warm active set: the cold retry solves without the base case's clamps
  pf_kw = cold ? Base.structdiff(engine.pf_kwargs, NamedTuple{(:qlimit_warm_clamps,)}) : engine.pf_kwargs
  # buses the outage itself cuts off: isolated after the marking, not before.
  # A single bus without a connection is no island for the detector below
  # (it drops isolated buses), so without this the outage of a radial
  # branch would read as a clean case although its load is gone or its
  # unit is out of service.
  # Both sides follow the rule of the power flow (links = true): a bus that
  # hangs on the network only through a closed link is solved with its link
  # group, so it is cut off exactly when its group is. The import types
  # such a bus Isolated (branches only) and the type sticks, so the types
  # cannot tell; before = the base case by that rule plus the buses the
  # patch itself typed Isolated (a bus op of a scenario).
  isolated_before = copy(engine.base_isolated)
  for i in eachindex(work.nodeVec)
    (isIsolated(work.nodeVec[i]) && !isIsolated(engine.template.nodeVec[i])) && push!(isolated_before, i)
  end
  markIsolatedBuses!(net = work, log = false, links = true)
  # the same detection the solve runs: an island without a slack or PV bus
  # takes its best generating unit (stated reference priority first, then
  # the strongest) regardless of auto_slack. It runs on the link-merged copy
  # the solver builds (_merged_pf_net; the net itself when it has no closed
  # link): on the raw net a bus that keeps only its link to a fed bus would
  # count as an island of its own.
  island_report = detect_ac_islands(first(_merged_pf_net(work; readonly = true)); promote_generators = true)
  island_count = length(island_report.rows)
  # rows for reference-less islands, kept so an islanding failure is
  # reported specifically (load-only vs. stranded generation). The solver
  # stays the authority on solvability.
  refless = [r for r in island_report.rows if r.chosen_ref_bus == 0]
  # a part without any unit is without supply; the rest of the network is
  # solved. Not when the base case did not solve: its own unsupplied parts
  # are no effect of the outage.
  unsupplied = engine.base_converged ? length(refless) : 0
  if unsupplied > 0
    _cut_off_parts_without_unit!(work, refless)
    empty!(refless)
  end
  # a three-winding star point the outage isolated (the whole transformer
  # out) is dropped silently: it is a computational node, no bus that loses
  # supply
  stars = _three_winding_star_points(work)
  cut_off = Int[i for i in work.isoNodes if !(i in isolated_before) && !(i in stars)]
  lost = _cut_off_of(work, cut_off)
  # no part with a unit is left to solve, or single buses only
  if engine.base_converged && unsupplied == island_count && !isempty(cut_off)
    # the reference has no scheduled output to name
    gone = [something(ps.pVal, 0.0) for ps in work.prosumpsVec if isGenerator(ps) && !isSlack(ps) && Int(ps.comp.cFrom_bus) in cut_off]
    return _load_only_contingency_result(lbl, island_count, lost.load_mw; units = length(gone), gen_mw = sum(gone; init = 0.0))
  end
  snap = _snapshot_start_voltages(work)
  template_flatstart = work.flatstart
  total_it = 0
  last_error = nothing
  for stage in engine.ladder
    _restore_start_voltages!(work, snap)
    it_stage = 0
    try
      erg = 1
      if stage === :warm
        work.flatstart = template_flatstart
        it_stage, erg = runpf!(work, engine.maxIte, engine.tol, 0; islands_enabled = true, pf_kw...)
      elseif stage === :flat
        work.flatstart = true
        it_stage, erg = runpf!(work, engine.maxIte, engine.tol, 0; islands_enabled = true, pf_kw...)
      elseif stage === :dc
        # flat magnitudes with DC-projected start angles
        work.flatstart = false
        _dc_seed_rectangular_angles!(work, PowerFlowConfig(max_iter = engine.maxIte, tol = engine.tol))
        it_stage, erg = runpf!(work, engine.maxIte, engine.tol, 0; islands_enabled = true, pf_kw...)
      elseif stage === :apslf
        # APSLF start values, one bounded attempt on the same keywords as
        # every other stage. A default PowerFlowConfig here forwarded only
        # auto_slack and solved this stage on a single slack and default
        # Q-limit settings whatever the batch asked for (#456).
        work.flatstart = false
        it_stage, erg = runpf!(work, engine.maxIte, engine.tol, 0; islands_enabled = true, pf_kw..., apslf_start_enabled = true, apslf_start_order = 40)
      end
      total_it += it_stage
      if erg == 0
        calcNetLosses!(work)
        m = _contingency_metrics(work, engine.vm_min_pu, engine.vm_max_pu, engine.base_loadings, engine.names)
        severity = lbl.weight * max(0.0, isnan(m.max_loading) ? 0.0 : m.max_loading - 100.0)
        # the remaining network solved; what the outage cut off is part of
        # the result (the load it disconnected, the note naming the buses)
        # a reference the outage removed and another unit took over: the
        # unit auto_slack promoted on the whole network, or the bus an
        # island was given; named next to what the outage cut off
        # read AFTER the solve: the unit auto_slack promoted is a slack of
        # the working copy by now, and an island without one is given its
        # bus by the same detection the solve used
        taken = Set{Int}(Int(ps.comp.cFrom_bus) for ps in work.prosumpsVec if isSlack(ps))
        for row in detect_ac_islands(first(_merged_pf_net(work; readonly = true)); promote_generators = true).rows
          (row.n_ref == 0 && row.chosen_ref_bus > 0) && push!(taken, Int(row.chosen_ref_bus))
        end
        setdiff!(taken, engine.base_reference_buses, cut_off, isolated_before)
        note = _reference_note(work, sort!(collect(taken)), _cut_off_note(lost))
        return ContingencyResult(lbl.name, lbl.kind, lbl.elements, lbl.weight, true, total_it, stage, m.vmax, m.vmin, m.max_loading, severity, m.overloads, m.violations, island_count, _shed_load_mw(lost), note)
      end
      last_error = "power flow did not converge (status $(erg))"
    catch err
      _rethrow_unless_solver_failure(err)
      total_it += it_stage
      msg = sprint(showerror, err)
      # an outage that splits off a reference-less island surfaces as the
      # island-validation error; no start recipe fixes a topology fact
      if occursin("reference", msg) && (occursin("island", msg) || occursin("Island", msg))
        isempty(refless) && lost !== nothing && return _failed_contingency_result(lbl, total_it, island_count, lost.load_mw, "islanded without reference; $(_cut_off_text(lost))")
        return _islanded_contingency_result(lbl, island_count, refless)
      end
      last_error = first(split(msg, '\n'))
    end
  end
  return _failed_contingency_result(lbl, total_it, island_count, _shed_load_mw(lost), _failure_text(last_error === nothing ? "power flow did not converge" : last_error, lost))
end

"""
    evaluate!(engine, worker, item) -> ContingencyResult

Evaluate one work item on the worker's net and reset the worker
afterwards. An outage item reproduces the pre-engine contingency
semantics exactly: a branch outage opens both terminals (equivalent to
the old structural removal for the Y-bus, isolation marking, and
metrics, all of which treat a fully open branch as absent), and a
generator outage runs `_remove_contingency_generator!` with the deleted
prosumer reinserted afterwards. A patch item applies its operations
through [`apply!`](@ref) with the documented scenario semantics.
"""
function evaluate!(engine::ScenarioEngine, worker::ScenarioWorker, it::_ScenarioOutageItem)::ContingencyResult
  result = _evaluate_outage_item!(engine, worker, it; cold = false)
  # warm active set (0.30.2): an outage that does not converge from the
  # base case's clamps is solved again on a freshly reset worker from the
  # file's PV/PQ state, so the switch never loses an outage the plain start
  # solves (case300: one outage converged only without it)
  if !result.converged && haskey(engine.pf_kwargs, :qlimit_warm_clamps)
    cold = _evaluate_outage_item!(engine, worker, it; cold = true)
    cold.converged && return _warm_cold_result(cold)
  end
  # cold check (0.30.3, option, off by default): a converged warm result
  # near the lower voltage limit or with a violation is solved cold as well, the less favourable
  # result counts (where the active set is not unique the warm start can
  # land on a more favourable valid solution than the cold one)
  if _warm_needs_cold_check(engine, result)
    cold = _evaluate_outage_item!(engine, worker, it; cold = true)
    _contingency_less_favourable(cold, result) && return _warm_checked_result(cold, result)
  end
  return result
end

# The outage on the arrays of the outage solver, or nothing when the case has
# to run on the working copy: links, a reference or several buses that leave,
# and everything else `_solve_outage!` hands back. The row is the one the
# evaluation below reports.
function _compact_outage_result(engine::ScenarioEngine, work::OutageWork, it::_ScenarioOutageItem; cold::Bool)::Union{Nothing,ContingencyResult}
  s = engine.outage_solver
  s === nothing && return nothing
  any(m -> m[1] === :link, it.members) && return nothing
  branches = Int[k for (mkind, k) in it.members if mkind === :branch]
  gens = Int[k for (mkind, k) in it.members if mkind === :gen]
  r = _solve_outage!(s, work, branches, gens; cold = cold)
  r === nothing && return nothing
  lbl = it.label
  # another start recipe needs the working copy
  (r.converged || length(engine.ladder) == 1) || return nothing
  lost = nothing
  if !isempty(r.cut_off)
    at_buses = sort!(Int[k for b in r.cut_off for k in s.bus_units[b] if !(k in gens)])
    lost = _cut_off_of(s.bus_names[first(r.cut_off, 5)], length(r.cut_off), [(s.units.generator[k], s.units.p[k]) for k in at_buses])
  end
  r.converged || return _failed_contingency_result(lbl, r.iterations, r.island_count, _shed_load_mw(lost), _failure_text("power flow did not converge (status 1)", lost))
  note = _cut_off_note(lost)
  if !isempty(r.taken)
    note = _reference_note(s.bus_names[sort!(filter(b -> !(b in engine.base_reference_buses), r.taken))], note)
  end
  m = _outage_metrics(s, work, branches, gens, r.dead_buses, engine.vm_min_pu, engine.vm_max_pu, engine.base_loadings, engine.names)
  m === nothing && return nothing
  severity = lbl.weight * max(0.0, isnan(m.max_loading) ? 0.0 : m.max_loading - 100.0)
  return ContingencyResult(lbl.name, lbl.kind, lbl.elements, lbl.weight, true, r.iterations, :warm, m.vmax, m.vmin, m.max_loading, severity, m.overloads, m.violations, r.island_count, _shed_load_mw(lost), note)
end

function _evaluate_outage_item!(engine::ScenarioEngine, worker::ScenarioWorker, it::_ScenarioOutageItem; cold::Bool)::ContingencyResult
  if worker.outage !== nothing
    compact = _compact_outage_result(engine, worker.outage, it; cold = cold)
    compact === nothing || return compact
  end
  work = _worker_net!(worker, engine.template)
  for (mkind, k) in it.members
    if mkind === :branch
      br = work.branchVec[k]
      br.status = 0
      br.from_status = 0
      br.to_status = 0
      # a bus shunt part that stems from this branch (MATPOWER reimport of an
      # asymmetric branch shunt) leaves with it; the worker reset restores it
      _remove_branch_shunt_parts!(work, k)
    elseif mkind === :link
      # an open coupler: the island detection and the solver see two buses
      work.linkVec[k].status = 0
    end
  end
  # Generators leave in DESCENDING position order and come back in
  # ascending order: a deletion shifts every later position, so removing
  # the highest first keeps every other recorded position valid (two units
  # removed in ascending order hit the wrong second unit, D1 of #355).
  gens = sort!([k for (mkind, k) in it.members if mkind === :gen]; rev = true)
  removed = Pair{Int,Any}[]
  for k in gens
    push!(removed, k => work.prosumpsVec[k])
    _remove_contingency_generator!(work, k)
  end
  result = _evaluate_outaged_net!(engine, work, it.label; cold = cold)
  for (k, ps) in Iterators.reverse(removed)
    insert!(work.prosumpsVec, k, ps)
  end
  _reset_scenario_worker!(work, engine.template)
  return result
end

# a cold-retry result: start_used names the retry, the note says why
# The cold check of the warm active set (0.30.3): only a CONVERGED warm
# result is checked (a failed one already gets the cold retry), and only
# where it matters: the lowest voltage within the margin above the lower
# limit, or any overload or voltage violation.
function _warm_needs_cold_check(engine::ScenarioEngine, r::ContingencyResult)::Bool
  engine.warm_cold_check || return false
  haskey(engine.pf_kwargs, :qlimit_warm_clamps) || return false
  r.converged || return false
  return r.min_vm_pu < engine.vm_min_pu + engine.warm_cold_check_margin_pu || !isempty(r.overloads) || !isempty(r.voltage_violations)
end

# "less favourable", in this order: a converged result against a failed one
# never loses (a failed cold solve leaves the warm result standing); more
# violations (overloads plus voltage violations); then the lower lowest
# voltage; then the higher largest branch loading. Voltages within 1e-6 pu
# and loadings within 0.01 percentage points count as equal (the tolerance
# of the N-1 power-mode comparison, #459): two solves of the same solution
# differ in the last digits, and without it the rounding noise decided
# (sp_case118: 25 of 240 outages took a cold result identical to the warm).
const _WARM_CHECK_VM_TOL_PU = 1.0e-6
const _WARM_CHECK_LOADING_TOL_PCT = 0.01
function _contingency_less_favourable(a::ContingencyResult, b::ContingencyResult)::Bool
  a.converged || return false
  b.converged || return true
  va = length(a.overloads) + length(a.voltage_violations)
  vb = length(b.overloads) + length(b.voltage_violations)
  va != vb && return va > vb
  abs(a.min_vm_pu - b.min_vm_pu) > _WARM_CHECK_VM_TOL_PU && return a.min_vm_pu < b.min_vm_pu
  return a.max_branch_loading_pct > b.max_branch_loading_pct + _WARM_CHECK_LOADING_TOL_PCT
end

function _warm_checked_result(cold::ContingencyResult, warm::ContingencyResult)::ContingencyResult
  why = string("warm active set result (min Vm ", round(warm.min_vm_pu; digits = 5), " pu) replaced by the less favourable cold solve")
  note = (cold.error === nothing || isempty(cold.error)) ? why : string(cold.error, "; ", why)
  return ContingencyResult(cold.name, cold.kind, cold.elements, cold.weight, cold.converged, cold.iterations, :warm_cold_check, cold.max_vm_pu, cold.min_vm_pu, cold.max_branch_loading_pct, cold.severity, cold.overloads, cold.voltage_violations, cold.island_count, cold.shed_load_mw, note)
end

function _warm_cold_result(r::ContingencyResult)::ContingencyResult
  why = "warm active set did not converge, solved from the file's PV/PQ state"
  note = (r.error === nothing || isempty(r.error)) ? why : string(r.error, "; ", why)
  return ContingencyResult(r.name, r.kind, r.elements, r.weight, r.converged, r.iterations, :warm_cold, r.max_vm_pu, r.min_vm_pu, r.max_branch_loading_pct, r.severity, r.overloads, r.voltage_violations, r.island_count, r.shed_load_mw, note)
end

evaluate!(::ScenarioEngine, ::ScenarioWorker, it::_ScenarioFailedItem)::ContingencyResult = _failed_contingency_result(it.label, 0, 0, 0.0, it.message)

function evaluate!(engine::ScenarioEngine, worker::ScenarioWorker, it::_ScenarioPatchItem)::ContingencyResult
  engine.index === nothing && return _failed_contingency_result(it.label, 0, 0, 0.0, "patch scenarios need an engine built with a ScenarioIndex")
  work = _worker_net!(worker, engine.template)
  undo = apply!(work, it.scenario.ops, engine.index)
  result = _evaluate_outaged_net!(engine, work, it.label)
  restore!(work, undo)
  _reset_scenario_worker!(work, engine.template)
  # warm active set: the same cold retry as for an outage item
  if !result.converged && haskey(engine.pf_kwargs, :qlimit_warm_clamps)
    undo = apply!(work, it.scenario.ops, engine.index)
    cold = _evaluate_outaged_net!(engine, work, it.label; cold = true)
    restore!(work, undo)
    _reset_scenario_worker!(work, engine.template)
    cold.converged && return _warm_cold_result(cold)
  end
  # the same cold check as for an outage item
  if _warm_needs_cold_check(engine, result)
    undo = apply!(work, it.scenario.ops, engine.index)
    cold = _evaluate_outaged_net!(engine, work, it.label; cold = true)
    restore!(work, undo)
    _reset_scenario_worker!(work, engine.template)
    _contingency_less_favourable(cold, result) && return _warm_checked_result(cold, result)
  end
  return result
end

# --- batch --------------------------------------------------------------------

# One batch item under the active screening mode: an outage item is
# screened first (when a screening state exists); a scenario that stays
# below every flag threshold keeps its estimate as the result row, a
# flagged one gets the full run WITH the estimate attached, and anything
# unscreenable (bridge outage, slack unit, patch scenario, failed screen)
# goes straight to the full run. Only the full-run branch touches the
# worker, so screened scenarios never pay the worker reset.
function _evaluate_item(engine::ScenarioEngine, worker::ScenarioWorker, it)::ScenarioResult
  if it isa _ScenarioOutageItem && engine.screen !== nothing
    scr = _screen_outage(engine, it)
    if scr.estimate !== nothing
      if engine.screening_mode === :only || !scr.flagged
        return ScenarioResult(_screened_result(engine, it, scr), true, scr.estimate)
      end
      return ScenarioResult(evaluate!(engine, worker, it), false, scr.estimate)
    end
  end
  return ScenarioResult(evaluate!(engine, worker, it), false, nothing)
end

# Progress reporting of a batch (Web UI N-1 counter). The
# caller's callable sits in an `Any` field and the keyword is
# @nospecialize, so the batch runner compiles ONCE, not once per closure
# type (compile-time rule: a callback keyword goes behind @nospecialize or
# a concrete struct); the dynamic call costs well under a
# microsecond against a full power-flow solve per item. `done` is an
# atomic counter because the parallel branch finishes items on several
# threads at once: every finished item increments it exactly once and the
# callback receives the value AFTER its own increment, so the values the
# callback sees across a batch are exactly 1:total, each once. On threads
# they may arrive out of order (4 can be reported after 5); a consumer that
# displays a counter keeps the maximum.
struct _BatchProgress
  callback::Any                  # nothing, or callable (done::Int, total::Int)
  done::Threads.Atomic{Int}
  total::Int
end

_BatchProgress(callback, total::Int) = _BatchProgress(callback, Threads.Atomic{Int}(0), total)

# one finished item: count it and tell the caller. Screened items, failed
# items (unknown element) and solved items all count, the base-case solve
# never does (it runs in the ScenarioEngine constructor, before the batch).
function _progress_tick!(p::_BatchProgress)
  done = Threads.atomic_add!(p.done, 1) + 1   # atomic_add! returns the OLD value
  p.callback === nothing || p.callback(done, p.total)
  return nothing
end

# The parallel map under every engine batch: item k of 1:n is
# `eval_one(worker, k)`, chunked over Julia threads exactly like the old
# runContingencies! fan-out, with the serial path running the SAME
# eval_one on one worker (threads rule: serial path is the same function).
# `make_worker()` builds one worker per chunk; all of them are created
# SERIALLY before any task spawns (threads rule: never create
# shared-resource copies under threads), and worker state is indexed by
# CHUNK, never by threadid. A worker is reused for every item of its chunk,
# so whatever eval_one leaves on it is seen by the next item of that chunk.
# The parallel switches resolve once here, against the active
# runtime.parallel configuration for every keyword left at `nothing`.
# `workers_in_tasks = true` lets every chunk task make its own worker at its
# start, so the copies run side by side instead of one after the other. Only
# for a `make_worker` whose copy holds no factorization (the injection batch
# sets the power cache and the solver status of its template aside first):
# the serial rule above exists because copying one UMFPACK factorization
# from several threads corrupts it. `prepare(worker)`, if given, runs once
# on every worker before its first item, in the task of its chunk, so the
# workers prepare side by side (the injection batch warms the power-mode
# caches there; the workers are distinct nets). Returns the results in item
# order. The callables are @nospecialize: the map compiles once, and one
# dynamic call per item costs nothing against a power-flow solve.
function _engine_parallel_map(@nospecialize(eval_one), @nospecialize(make_worker), n::Int; parallel_enabled::Union{Nothing,Bool} = nothing, parallel_max_tasks::Union{Nothing,Int} = nothing, parallel_min_work_items::Union{Nothing,Int} = nothing, @nospecialize(progress = nothing), workers_in_tasks::Bool = false, @nospecialize(prepare = nothing))::Vector{Any}
  results = Vector{Any}(undef, n)
  n == 0 && return results
  # shared by all chunks; only read and atomically incremented in the tasks
  tracker = _BatchProgress(progress, n)
  parallel_on, parallel_cap, parallel_min_items = _resolve_parallel_runtime(parallel_enabled, parallel_max_tasks, parallel_min_work_items)
  use_parallel = parallel_on && Threads.nthreads() > 1 && parallel_cap > 1 && n >= parallel_min_items
  if use_parallel
    chunks = collect(Iterators.partition(1:n, cld(n, parallel_cap)))
    chunk_workers = workers_in_tasks ? Vector{Any}(nothing, length(chunks)) : Any[make_worker() for _ in chunks]
    tasks = [
      Threads.@spawn begin
        # each task writes only its own slot
        workers_in_tasks && (chunk_workers[ci] = make_worker())
        prepare === nothing || prepare(chunk_workers[ci])
        for idx in chunks[ci]
          # an N-1 batch is the longest run the Web UI offers; the abort
          # token is process-wide, so it is visible inside this task
          sparlectra_check_abort()
          _gc_pause_guard!()
          results[idx] = eval_one(chunk_workers[ci], idx)
          # no assignment here: the task body must not rebind enclosing names
          _progress_tick!(tracker)
        end
      end for ci in eachindex(chunks)
    ]
    foreach(wait, tasks)
  else
    serial_worker = make_worker()
    prepare === nothing || prepare(serial_worker)
    for idx in 1:n
      sparlectra_check_abort()
      _gc_pause_guard!()
      results[idx] = eval_one(serial_worker, idx)
      _progress_tick!(tracker)
    end
  end
  return results
end

# The batch runner of the engine: picks the evaluation (screening off or
# on), lets _engine_parallel_map run it over the items on per-chunk
# ScenarioWorkers, and converts the rows. With screening :off the batch
# returns the historical Vector{ContingencyResult}; otherwise every row is a
# ScenarioResult.
# `executor` (else runtime.parallel.executor) picks threads or the worker
# processes (_resolve_batch_executor); in processes every worker gets the
# engine once and rebuilds the screening state from its template (a
# factorization does not travel), the items go one by one.
function _run_engine_batch(engine::ScenarioEngine, items::Vector{_ScenarioItem}; compact_outages::Bool = true, parallel_enabled::Union{Nothing,Bool} = nothing, parallel_max_tasks::Union{Nothing,Int} = nothing, parallel_min_work_items::Union{Nothing,Int} = nothing, @nospecialize(progress = nothing), executor::Union{Nothing,Symbol} = nothing, max_processes::Union{Nothing,Int} = nothing)
  screening_off = engine.screening_mode === :off
  isempty(items) && return screening_off ? ContingencyResult[] : ScenarioResult[]
  # building the outage solver costs a few outages on the working copy
  outages = count(it -> it isa _ScenarioOutageItem, items)
  compact_outages &= outages >= _OUTAGE_SOLVER_MIN_CASES
  # the worker processes build their own
  e = compact_outages && executor !== :processes ? _engine_with_outage_solver(engine) : engine
  on_arrays = e.outage_solver !== nothing && 2 * outages >= length(items)
  mode, k = _resolve_batch_executor(executor, length(items), length(engine.template.nodeVec); on_arrays = on_arrays, parallel_enabled = parallel_enabled, parallel_max_tasks = parallel_max_tasks, parallel_min_work_items = parallel_min_work_items, max_processes = max_processes)
  results = if mode === :processes
    pids = start_batch_processes!(k)[1:k]
    payload = _with_session_fields_aside(engine.template) do
      _serialize_payload((engine = _engine_with(engine; screen = nothing), rebuild_screen = engine.screen !== nothing, compact_outages = compact_outages))
    end
    # one BLAS thread per worker: the workers already fill the cores, and
    # the BLAS threads of the main process in every worker oversubscribed
    # them (an N-1 batch four times slower than on threads)
    first(_process_parallel_map(_engine_process_setup, payload, _engine_process_one, idx -> items[idx], length(items), pids; blas_threads = 1, progress = progress))
  else
    evaluate_fn = screening_off ? evaluate! : _evaluate_item
    _engine_parallel_map((worker, idx) -> evaluate_fn(e, worker, items[idx]), () -> _engine_worker(e), length(items);
      parallel_enabled = mode === :threads, parallel_max_tasks = k, parallel_min_work_items = 1, progress = progress)
  end
  screening_off && return ContingencyResult[results[i] for i in eachindex(items)]
  return ScenarioResult[results[i] for i in eachindex(items)]
end

# the outages from which a batch builds the outage solver
const _OUTAGE_SOLVER_MIN_CASES = 4

# the engine with other values in the named fields (all other fields shared)
_engine_with(e::ScenarioEngine; fields...) = ScenarioEngine(Any[haskey(fields, f) ? fields[f] : getfield(e, f) for f in fieldnames(ScenarioEngine)]...)

# the engine with the outage solver of its base case, where one applies
function _engine_with_outage_solver(e::ScenarioEngine)::ScenarioEngine
  e.base_converged || return e
  return _engine_with(e; outage_solver = build_outage_solver(e.template, e.base_isolated, e.maxIte, e.tol, e.ladder, e.pf_kwargs))
end

_engine_worker(e::ScenarioEngine) = e.outage_solver === nothing ? ScenarioWorker(deepcopy(e.template)) : ScenarioWorker(nothing, OutageWork(e.outage_solver))

# the process batch of the engine: one engine and one working copy per
# worker process, the screening state rebuilt from the template exactly as
# the ScenarioEngine constructor builds it
function _engine_process_setup(data)
  e = data.engine
  if data.rebuild_screen
    e = _engine_with(e; screen = _build_screening_state(e.template, e.base_converged, e.tol, e.pf_kwargs, e.base_loadings))
  end
  data.compact_outages && (e = _engine_with_outage_solver(e))
  return (engine = e, worker = _engine_worker(e))
end

function _engine_process_one(state, idx::Int, item)
  e = state.engine
  return e.screening_mode === :off ? evaluate!(e, state.worker, item) : _evaluate_item(e, state.worker, item)
end

# resolve ContingencyCases against the template ONCE (the old code
# resolved on the fresh per-case deepcopy, which carries the same indices)
# Resolve a case list ONCE on the unmutated template (the same indices the
# per-case resolution of the old implementation produced), so the workers
# never run a name lookup; an element that does not resolve becomes a
# failed row with the reason, never an exception (old contract).
function _engine_items_from_cases(template::Net, names::ContingencyNames, cases::Vector{ContingencyCase})::Vector{_ScenarioItem}
  items = _ScenarioItem[]
  for case in cases
    members = _contingency_case_members(template, names, case)
    if members isa AbstractString
      push!(items, _ScenarioFailedItem(_CaseLabel(case.name, case.kind, copy(case.elements), case.weight), members))
    else
      push!(items, _ScenarioOutageItem(_CaseLabel(case.name, case.kind, _contingency_member_elements(names, members), case.weight), unique(members)))
    end
  end
  return items
end

# the display name of the component one patch op addresses
function _scenario_op_element(op::PatchOp, index::ScenarioIndex, names::ContingencyNames)::String
  internal = get(index.internal_by_id, op.id, nothing)
  if internal !== nothing
    if op.target in (:branch, :transformer) && 1 <= internal <= length(names.branch)
      return names.branch[internal]
    elseif op.target in (:generator, :external_grid) && 1 <= internal <= length(names.gen) && !isempty(names.gen[internal])
      return names.gen[internal]
    elseif op.target === :link && 1 <= internal <= length(names.link)
      return names.link[internal]
    end
  end
  return get(index.name_by_id, op.id, string(op.target, " ", op.id))
end

const _SCENARIO_OUTAGE_TARGETS = (:branch, :transformer, :generator, :external_grid, :link)

# A scenario whose ops are ALL status-0 outages of branches, transformers,
# generators, external grids or links IS an outage and gets the
# contingency-exact path (a single op is N-1, the identity that makes N-1
# the special case of the model; several ops are an event). Everything else
# is a patch scenario with the documented apply! semantics.
function _engine_item_from_scenario(s::Scenario, index::ScenarioIndex, names::ContingencyNames)::_ScenarioItem
  elements = unique(String[_scenario_op_element(op, index, names) for op in s.ops])
  label = _CaseLabel(s.name, s.kind, elements, s.weight)
  if !isempty(s.ops) && all(op -> op.op === :status && op.value == 0.0 && op.target in _SCENARIO_OUTAGE_TARGETS, s.ops)
    members = Tuple{Symbol,Int}[]
    for op in s.ops
      internal = get(index.internal_by_id, op.id, nothing)
      internal === nothing && return _ScenarioFailedItem(label, string("component id ", op.id, " has no internal index"))
      push!(members, (op.target in (:branch, :transformer) ? :branch : op.target === :link ? :link : :gen, internal))
    end
    return _ScenarioOutageItem(label, unique(members))
  end
  return _ScenarioPatchItem(s, label)
end

"""
    runScenarios!(net, set::ScenarioSet; index::ScenarioIndex, kwargs...) -> Vector{ContingencyResult}
    runScenarios!(net, scenarios::Vector{Scenario}; index::ScenarioIndex, kwargs...)

Evaluate a scenario set on `net`: validate against
the index and the net (active tap controllers reject a `tap_pos` patch),
expand the N-1 modes through the existing generators, and run every
scenario on the engine. A scenario that is a single status-0 outage
reproduces [`runContingencies!`](@ref) exactly; general patch scenarios
(setpoint changes, load scalings, multi-op outages) run the same ladder
and metrics on the patched working copy. `net` is never mutated. The
keyword surface matches `runContingencies!` (`vm_min_pu`, `vm_max_pu`,
`maxIte`, `base_maxIte`, `tol`, `rescue_ladder`, the `parallel_*` overrides, `executor`,
`max_processes`, `compact_outages`); remaining
keywords reach the per-scenario power-flow solves. Results are returned
in scenario order; failures are reported in the result, never thrown.
`progress` reports the batch progress exactly as in
[`runContingencies!`](@ref) (one call per finished scenario, thread safe
callable required).

Screening: with `screening_mode = :flag` every
non-islanding single outage is estimated first with one Woodbury-corrected
Newton step on the base factorization, and only scenarios whose estimate
comes within `screening_margin_pct` of a limit (or whose screening step
did not reduce the mismatch) get the full solve; `:only` reports the
estimates without full runs where an estimate exists. The programmatic
default is `:off` (every scenario fully solved, bit-identical to the
pre-screening engine); the service path applies the
`contingency.screening.*` configuration, whose default is `:off` as well
(screening is a deliberate opt-in). With
screening active the return type is `Vector{ScenarioResult}` (the
`ContingencyResult` surface plus `screened` and `screening_estimate`).

A scenario whose operations are all status-0 outages (of branches,
transformers, generators, external grids or links) runs on the exact
outage path, a single op as N-1, several as one event. Generator outages
leave in descending position order, so the order of the ops does not
change the result. `events` and `pairs` (a `ContingencyEventsConfig` and a
`ContingencyPairsConfig`) carry the generator options for the event
classes of `set.events`. Result rows name the components by the file
names of the case ([`contingency_names`](@ref)).
"""
function runScenarios!(net::Net, set::ScenarioSet; index::ScenarioIndex, screening_mode::Symbol = :off, kwargs...)
  batch = _scenario_batch(net, set, index; screening_mode = screening_mode, kwargs...)
  isempty(batch.items) && return screening_mode === :off ? ContingencyResult[] : ScenarioResult[]
  return batch.run(batch.engine, batch.items)
end

runScenarios!(net::Net, scenarios::Vector{Scenario}; kwargs...) = runScenarios!(net, ScenarioSet(scenarios = scenarios); kwargs...)

# What runScenarios! and runRemedialActions share: the expanded scenarios
# with their work items, the engine on the solved base case (`nothing` when
# there is no scenario) and the call that runs items on an engine.
function _scenario_batch(
  net::Net,
  set::ScenarioSet,
  index::ScenarioIndex;
  vm_min_pu::Float64 = 0.9,
  vm_max_pu::Float64 = 1.1,
  maxIte::Int = 30,
  tol::Float64 = DEFAULT_POWERFLOW_TOL,
  rescue_ladder::Vector{Symbol} = [:warm],
  screening_mode::Symbol = :off,
  screening_margin_pct::Float64 = 10.0,
  parallel_enabled::Union{Nothing,Bool} = nothing,
  parallel_max_tasks::Union{Nothing,Int} = nothing,
  parallel_min_work_items::Union{Nothing,Int} = nothing,
  executor::Union{Nothing,Symbol} = nothing,
  max_processes::Union{Nothing,Int} = nothing,
  auto_slack::Bool = true,
  warm_active_set::Bool = true,
  warm_cold_check::Bool = false,
  warm_cold_check_margin_pu::Float64 = DEFAULT_WARM_COLD_CHECK_MARGIN_PU,
  base_maxIte::Int = 0,
  warm_note::Union{Nothing,Base.RefValue{String}} = nothing,
  events = ContingencyEventsConfig(),
  pairs = ContingencyPairsConfig(),
  compact_outages::Bool = true,
  @nospecialize(progress = nothing),
  kwargs...,
)
  validate_scenarios(set, index, net)
  scenarios = expand_scenarios(set, net, index; events = events, pairs = pairs)
  names = contingency_names(net, index)
  ladder = _validate_contingency_ladder(rescue_ladder; context = "runScenarios!: rescue_ladder")
  engine = isempty(scenarios) ? nothing : ScenarioEngine(net; vm_min_pu = vm_min_pu, vm_max_pu = vm_max_pu, maxIte = maxIte, tol = tol, ladder = ladder, index = index, pf_kwargs = (; auto_slack = auto_slack, kwargs...), screening_mode = screening_mode, screening_margin_pct = screening_margin_pct, warm_active_set = warm_active_set, warm_note = warm_note, warm_cold_check = warm_cold_check, warm_cold_check_margin_pu = warm_cold_check_margin_pu, base_maxIte = base_maxIte, names = names)
  items = _ScenarioItem[_engine_item_from_scenario(s, index, names) for s in scenarios]
  run(e, work) = _run_engine_batch(e, work; parallel_enabled = parallel_enabled, parallel_max_tasks = parallel_max_tasks, parallel_min_work_items = parallel_min_work_items, progress = progress, executor = executor, max_processes = max_processes, compact_outages = compact_outages)
  return (; scenarios, items, engine, names, run)
end

# Take the branch-derived parts of every bus shunt that stem from branch
# `bidx` out of the shunt admittance of the working copy (0.20.0): the
# MATPOWER importer records the terminal excess of an asymmetric branch
# shunt as a part of the bus shunt, and an outage of the branch removes
# that admittance with the branch. The parts stay recorded, so the worker
# reset (a copy of the template) restores the admittance.
function _remove_branch_shunt_parts!(work::Net, bidx::Int)
  for sh in work.shuntVec
    part = get(sh.branch_parts, bidx, nothing)
    part === nothing && continue
    sh.y_pu_shunt -= part
  end
  return nothing
end
