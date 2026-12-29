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

# file: src/batch/scenario/remedial.jl
# purpose: remedial actions after an outage: every outage that violates a
#          limit is solved again with each action of a list, and the smallest
#          action that leaves no violation is chosen. No optimisation: the
#          actions are the ones the caller lists.

"""
    RemedialTrial

One action tried after one outage.

# Fields
- `action::String`: the name of the action.
- `admissible::Bool`: the case with the action converges, has no overload and
  no voltage violation, and cuts off no load and no generating unit on top of
  the outage.
- `load_mw::Float64`, `redispatch_mw::Float64`, `operations::Int`: the size of
  the action: load it changes, generation it changes, and its operations
  without active power (lines, couplers, taps, voltage set points). Powers
  are changes against the base case.
- `result::Union{Nothing,ContingencyResult}`: the case with the action,
  `nothing` when the action uses an element that is out.
- `note::String`: why the action was not tried or does not count, else empty.
"""
struct RemedialTrial
  action::String
  admissible::Bool
  load_mw::Float64
  redispatch_mw::Float64
  operations::Int
  result::Union{Nothing,ContingencyResult}
  note::String
end

"""
    RemedialResult

One outage with the action chosen for it.

# Fields
- `outage::ContingencyResult`: the outage without an action.
- `status::Symbol`: `:not_needed` (the outage violates no limit, and no action
  supplies load it cuts off again), `:remedied` (an action leaves no
  violation) or `:not_remedied`.
- `action::Union{Nothing,String}`: the chosen action; for `:not_remedied` the
  one that comes closest, `nothing` when none is better than doing nothing.
- `after::Union{Nothing,ContingencyResult}`: the case with that action.
- `trials::Vector{RemedialTrial}`: every action, smallest first.
"""
struct RemedialResult
  outage::ContingencyResult
  status::Symbol
  action::Union{Nothing,String}
  after::Union{Nothing,ContingencyResult}
  trials::Vector{RemedialTrial}
end

_contingency_of(r::ContingencyResult) = r
_contingency_of(r::ScenarioResult) = r.result

_n_violations(r::ContingencyResult) = length(r.overloads) + length(r.voltage_violations)

_within_limits(r::ContingencyResult) = r.converged && _n_violations(r) == 0

# load cut off below this counts as none
const _REMEDIAL_SHED_TOL_MW = 1.0e-6

# the active power one operation changes, `nothing` for an operation without
# any (a switch, a tap, a voltage or reactive set point)
function _patch_op_power(net::Net, index::ScenarioIndex, op::PatchOp)::Union{Nothing,Float64}
  op.target in (:generator, :external_grid, :load) || return nothing
  internal = get(index.internal_by_id, op.id, nothing)
  internal === nothing && return nothing
  p = something(net.prosumpsVec[internal].pVal, 0.0)
  op.op === :status && op.value == 0.0 && return abs(p)
  op.op === :scale && op.field !== :q && return abs((op.factor - 1.0) * p)
  op.op === :set && op.field === :p && return abs(op.value - p)
  return nothing
end

# size of an action as (load, generation, number of other operations); tuples
# compare in this order, so an action without load comes before every one with
function _remedial_size(net::Net, index::ScenarioIndex, action::RemedialAction)::Tuple{Float64,Float64,Int}
  load, moved, other = 0.0, 0.0, 0
  for op in action.ops
    dp = _patch_op_power(net, index, op)
    if dp === nothing
      other += 1
    elseif op.target === :load
      load += dp
    else
      moved += dp
    end
  end
  # rounded, so that noise in the last digits does not decide between two
  # actions of the same size
  return (round(load; digits = 6), round(moved; digits = 6), other)
end

# how far a case is from its limits: not solved, number of violations, the
# worst overload, the largest distance to the voltage band
function _remedial_distance(engine::ScenarioEngine, r::ContingencyResult)
  overload = isempty(r.overloads) ? 0.0 : r.max_branch_loading_pct
  voltage = isempty(r.voltage_violations) ? 0.0 : max(engine.vm_min_pu - r.min_vm_pu, r.max_vm_pu - engine.vm_max_pu)
  return (!r.converged, _n_violations(r), overload, voltage)
end

# does the scenario take the element of this op out of service
_is_outage_op(op::PatchOp) = op.value == 0.0 && (op.op === :status || op.field in (:status, :in_service))

const _SWITCHED_TARGETS = (:branch, :transformer, :link)

# buses without supply once the switching operations of `ops` are done, by the
# rule of the power flow; `scratch` is the template again afterwards
function _isolated_after(scratch::Net, index::ScenarioIndex, ops::Vector{PatchOp})::Set{Int}
  undo = apply!(scratch, filter(op -> op.target in _SWITCHED_TARGETS && op.op === :status, ops), index)
  isolated = Set(_isolated_buses(scratch; links = true))
  restore!(scratch, undo)
  return isolated
end

# why an action cannot run after an outage, or does not count: an element it
# uses is out or cut off, or it cuts off a generating unit. `alone` and `with`
# are the isolated buses after the outage and after outage and action.
function _remedial_block(net::Net, index::ScenarioIndex, names::ContingencyNames, action::RemedialAction, out::Set{Int}, alone::Set{Int}, with::Set{Int})::Tuple{String,String}
  for op in action.ops
    gone = op.id in out
    if !gone && op.target in (:generator, :external_grid, :load)
      k = get(index.internal_by_id, op.id, nothing)
      bus = k === nothing ? 0 : Int(net.prosumpsVec[k].comp.cFrom_bus)
      # an action that brings the element back may use it
      gone = bus in alone && bus in with
    end
    gone && return (string("uses ", _scenario_op_element(op, index, names), ", which is out"), "")
  end
  lost = findfirst(ps -> isGenerator(ps) && Int(ps.comp.cFrom_bus) in with && !(Int(ps.comp.cFrom_bus) in alone), net.prosumpsVec)
  return ("", lost === nothing ? "" : string("cuts off ", names.gen[lost]))
end

function _remedial_result(engine::ScenarioEngine, before::ContingencyResult, trials::Vector{RemedialTrial})::RemedialResult
  good = filter(t -> t.admissible, trials)
  if !isempty(good)
    # argmin keeps the first of equals, the smallest action
    t = good[argmin([round(t.result.shed_load_mw; digits = 6) for t in good])]
    return RemedialResult(before, :remedied, t.action, t.result, trials)
  end
  best = nothing
  for t in trials
    (t.result === nothing || !isempty(t.note)) && continue
    _remedial_distance(engine, t.result) < _remedial_distance(engine, best === nothing ? before : best.result) && (best = t)
  end
  return best === nothing ? RemedialResult(before, :not_remedied, nothing, nothing, trials) : RemedialResult(before, :not_remedied, best.action, best.result, trials)
end

"""
    runRemedialActions(net, set::ScenarioSet; index, actions = set.actions, results = nothing, kwargs...) -> Vector{RemedialResult}
    runRemedialActions(net, cases::Vector{ContingencyCase}; index, actions, kwargs...) -> Vector{RemedialResult}

Look for an action after every outage that needs one. The outages (the
scenarios of `set` as in [`runScenarios!`](@ref), or a case list) are solved
first. An outage that does not converge, overloads a branch or leaves the
voltage band is solved again with each [`RemedialAction`](@ref). An outage
that only cuts off load is solved again with the actions that connect buses
again. Of the actions that leave no violation the one with the least load cut
off is chosen, among equals the smallest: less changed load first, then less
changed generation, then fewer other operations, then the order of the list.
An action that cuts off more load or a generating unit does not count.

Every trial is a full power flow. The slack unit takes the difference when an
action changes generation, so an action that shifts power names both units. An
action that uses an element which is out or cut off is not tried. `net` is not
changed.

`results` takes the outcome of a `runScenarios!` call on the same set, which
is then not repeated. The other keywords are those of `runScenarios!`;
screening applies to the outages, never to a trial. `progress` counts the
outages first and the trials after that.

One action in the list answers "does this action help?". See
[`printRemedialActions`](@ref) and [`writeRemedialActionsCSV`](@ref).
"""
function runRemedialActions(net::Net, set::ScenarioSet; index::ScenarioIndex, actions::Vector{RemedialAction} = set.actions, results::Union{Nothing,Vector{ContingencyResult},Vector{ScenarioResult}} = nothing, kwargs...)::Vector{RemedialResult}
  isempty(actions) && throw(ArgumentError("runRemedialActions: no action given (keyword actions, or the actions of the scenario set)"))
  batch = _scenario_batch(net, ScenarioSet(scenarios = set.scenarios, mode = set.mode, exclusions = set.exclusions, events = set.events, actions = actions), index; kwargs...)
  isempty(batch.scenarios) && return RemedialResult[]
  results === nothing || [r.name for r in results] == [s.name for s in batch.scenarios] || throw(ArgumentError("runRemedialActions: results do not belong to this scenario set"))
  before = ContingencyResult[_contingency_of(r) for r in (results === nothing ? batch.run(batch.engine, batch.items) : results)]

  size = [_remedial_size(batch.engine.template, index, a) for a in actions]
  order = sortperm(size)
  items = _ScenarioItem[]
  slots = Tuple{Int,Int}[]                       # (outage, action) of each item
  notes = Dict{Tuple{Int,Int},String}()          # why an action is not tried or does not count
  template = batch.engine.template
  idle(r) = _within_limits(r) && r.shed_load_mw <= _REMEDIAL_SHED_TOL_MW
  scratch = all(idle, before) ? template : deepcopy(template)
  switches = [any(op -> op.target in _SWITCHED_TARGETS && op.op === :status, a.ops) for a in actions]
  for (k, s) in enumerate(batch.scenarios)
    idle(before[k]) && continue
    out = Set(op.id for op in s.ops if _is_outage_op(op))
    alone = _isolated_after(scratch, index, s.ops)
    for j in order
      a = actions[j]
      with = switches[j] ? _isolated_after(scratch, index, vcat(s.ops, a.ops)) : alone
      # nothing to do but bring load back, and the action brings no bus back
      _within_limits(before[k]) && issubset(alone, with) && continue
      blocked, discounted = _remedial_block(template, index, batch.names, a, out, alone, with)
      isempty(blocked) || (notes[(k, j)] = blocked; continue)
      isempty(discounted) || (notes[(k, j)] = discounted)
      push!(items, _engine_item_from_scenario(Scenario(name = string(s.name, " + ", a.name), weight = s.weight, ops = vcat(s.ops, a.ops), kind = s.kind), index, batch.names))
      push!(slots, (k, j))
    end
  end
  full = _engine_with(batch.engine; screening_mode = :off, screen = nothing)
  tried = Dict(slot => r for (slot, r) in zip(slots, batch.run(full, items)))

  return map(eachindex(batch.scenarios)) do k
    b = before[k]
    supply = _within_limits(b)
    listed = supply ? filter(j -> haskey(tried, (k, j)), order) : order
    isempty(listed) && return RemedialResult(b, :not_needed, nothing, nothing, RemedialTrial[])
    trials = map(listed) do j
      r = get(tried, (k, j), nothing)
      note = get(notes, (k, j), "")
      isempty(note) && supply && r.shed_load_mw >= b.shed_load_mw - _REMEDIAL_SHED_TOL_MW && (note = "supplies no load again")
      isempty(note) && r !== nothing && r.shed_load_mw > b.shed_load_mw + _REMEDIAL_SHED_TOL_MW && (note = @sprintf("cuts off %.1f MW load", r.shed_load_mw - b.shed_load_mw))
      return RemedialTrial(actions[j].name, isempty(note) && _within_limits(r), size[j]..., r, note)
    end
    return _remedial_result(batch.engine, b, trials)
  end
end

function runRemedialActions(net::Net, cases::Vector{ContingencyCase}; index::ScenarioIndex, actions::Vector{RemedialAction}, kwargs...)::Vector{RemedialResult}
  names = contingency_names(net, index)
  ids = _scenario_ids_by_internal(index)
  scenarios = map(cases) do case
    s = scenario_from_case(case, net, index; names = names, ids = ids)
    s === nothing && throw(ArgumentError(string("runRemedialActions: case ", repr(case.name), " names an element this network does not have")))
    return s
  end
  return runRemedialActions(net, ScenarioSet(scenarios = scenarios); index = index, actions = actions, kwargs...)
end

_remedial_size_text(t::RemedialTrial) = join(filter(!isempty, [
    t.load_mw > 0.0 ? @sprintf("%.1f MW load", t.load_mw) : "",
    t.redispatch_mw > 0.0 ? @sprintf("%.1f MW generation", t.redispatch_mw) : "",
    t.operations > 0 ? string(t.operations, t.operations == 1 ? " operation" : " operations") : "",
  ]), ", ")

_remedial_state_text(r::ContingencyResult) = r.converged ? @sprintf("%5.1f %% %.3f pu %3d %6.1f MW", r.max_branch_loading_pct, r.min_vm_pu, _n_violations(r), r.shed_load_mw) : "not converged"

printRemedialActions(results::Vector{RemedialResult}; kwargs...) = printRemedialActions(stdout, results; kwargs...)

"""
    printRemedialActions([io], results; trials = false, max_rows = 50)

Print the outages that needed an action: worst loading, lowest voltage,
number of violations and load cut off without and with the chosen action.
`trials = true` lists every action below its outage.
"""
function printRemedialActions(io::IO, results::Vector{RemedialResult}; trials::Bool = false, max_rows::Int = 50)
  rows = filter(r -> r.status !== :not_needed, results)
  println(io, "Remedial actions: ", length(results), " outage(s), ", length(rows), " with a violation or load to supply again, ", count(r -> r.status === :remedied, rows), " remedied")
  isempty(rows) && return nothing
  println(io, "Without and with action: worst loading, lowest voltage, number of violations, load cut off")
  println(io, "-"^152)
  @printf(io, "%-32s %-32s %-13s %-28s %-32s %s\n", "outage", "without action", "status", "action", "with action", "size")
  println(io, "-"^152)
  for r in first(rows, max_rows)
    chosen = findfirst(t -> t.action == r.action, r.trials)
    @printf(io, "%-32s %-32s %-13s %-28s %-32s %s\n", _fitColumn(r.outage.name, 32), _remedial_state_text(r.outage), replace(String(r.status), "_" => " "),
      _fitColumn(something(r.action, "-"), 28), r.after === nothing ? "" : _remedial_state_text(r.after), chosen === nothing ? "" : _remedial_size_text(r.trials[chosen]))
    trials || continue
    for t in r.trials
      @printf(io, "%-32s %-32s %-13s %-28s %-32s %s\n", "", "", t.admissible ? "  helps" : t.result === nothing ? "  not tried" : "  no",
        _fitColumn(t.action, 28), t.result === nothing ? "" : _remedial_state_text(t.result), isempty(t.note) ? _remedial_size_text(t) : t.note)
    end
  end
  length(rows) > max_rows && println(io, "... ", length(rows) - max_rows, " more row(s) not shown (max_rows = ", max_rows, ")")
  println(io, "-"^152)
  return nothing
end

"""
    writeRemedialActionsCSV(path, results; format) -> path

Write one row per outage: the chosen action with its size, and loading,
lowest voltage, number of violations and load cut off before and after it.
`format` as in [`writeContingencyResultsCSV`](@ref).
"""
function writeRemedialActionsCSV(path::AbstractString, results::Vector{RemedialResult}; format = result_csv_format())
  header = ("name", "kind", "status", "action", "load_mw", "redispatch_mw", "operations", "tried", "loading_before_pct", "loading_after_pct",
    "min_vm_before_pu", "min_vm_after_pu", "violations_before", "violations_after", "converged_before", "converged_after", "load_off_before_mw", "load_off_after_mw")
  rows = (
    begin
      k = findfirst(t -> t.action == r.action, r.trials)
      t = k === nothing ? nothing : r.trials[k]
      a = r.after
      (r.outage.name, String(r.outage.kind), String(r.status), something(r.action, ""),
        t === nothing ? "" : t.load_mw, t === nothing ? "" : t.redispatch_mw, t === nothing ? "" : t.operations, count(x -> x.result !== nothing, r.trials),
        r.outage.max_branch_loading_pct, a === nothing ? "" : a.max_branch_loading_pct, r.outage.min_vm_pu, a === nothing ? "" : a.min_vm_pu,
        _n_violations(r.outage), a === nothing ? "" : _n_violations(a), r.outage.converged, a === nothing ? "" : a.converged,
        r.outage.shed_load_mw, a === nothing ? "" : a.shed_load_mw)
    end for r in results
  )
  write_result_csv(path, header, rows; format = format)
  return path
end
