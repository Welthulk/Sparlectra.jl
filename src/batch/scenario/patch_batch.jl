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

# file: src/batch/scenario/patch_batch.jl
# purpose: the parts of the scenario model that need the contingency
#          vocabulary of Sparlectra.Batch: case display names on an SCF index,
#          the scenario form of a contingency case and the expansion of N-1
#          modes and event classes

function contingency_names(net::Net, index::ScenarioIndex)::ContingencyNames
  generated = contingency_names(net)
  branch_raw = copy(generated.branch_raw)
  gen_raw = copy(generated.gen_raw)
  link_raw = copy(generated.link_raw)
  applied = false
  for (id, kind) in index.kind_by_id
    name = get(index.name_by_id, id, nothing)
    internal = get(index.internal_by_id, id, nothing)
    (name === nothing || internal === nothing) && continue
    if kind === :branch || kind === :transformer
      1 <= internal <= length(branch_raw) || continue
      branch_raw[internal] = name
    elseif kind === :generator || kind === :external_grid
      (1 <= internal <= length(gen_raw) && !isempty(gen_raw[internal])) || continue
      gen_raw[internal] = name
    elseif kind === :link
      1 <= internal <= length(link_raw) || continue
      link_raw[internal] = name
    else
      continue
    end
    applied = true
  end
  return _contingency_names(net, branch_raw, gen_raw, link_raw, !applied)
end

contingency_names(net::Net, case::SCFCase)::ContingencyNames = contingency_names(net, ScenarioIndex(case))

"""
    scenario_from_case(case, net, index; names = contingency_names(net, index)) -> Union{Nothing,Scenario}

The scenario form of a [`ContingencyCase`](@ref): one status-0 operation
per outaged element (every leg of a three-winding transformer), with the
case's name, weight and kind. Returns `nothing` when an element does not
resolve to a component of the case (a case list built for another
network).
"""
function scenario_from_case(case::ContingencyCase, net::Net, index::ScenarioIndex; names::ContingencyNames = contingency_names(net, index), ids = _scenario_ids_by_internal(index))::Union{Nothing,Scenario}
  members = _contingency_case_members(net, names, case)
  members isa AbstractString && return nothing
  ops = PatchOp[]
  for (mkind, internal) in members
    id = mkind === :branch ? get(ids.branch, internal, nothing) : mkind === :gen ? get(ids.appliance, internal, nothing) : get(ids.link, internal, nothing)
    id === nothing && return nothing
    push!(ops, PatchOp(op = :status, target = index.kind_by_id[id], id = id, value = 0.0))
  end
  return Scenario(name = case.name, weight = case.weight, ops = ops, kind = case.kind)
end

"""
    expand_scenarios(set, net, index; events = ContingencyEventsConfig(), pairs = ContingencyPairsConfig()) -> Vector{Scenario}

Expand a scenario set to the scenarios the engine runs. The N-1 modes
expand through the EXISTING generators (`generateN1Branches`,
`generateN1Generators`), honoring `exclusions` by element string or case
name; every expanded scenario carries one status patch (a three-winding
transformer one per leg) and the kind of its case. The event classes of
`set.events` add the generated correlated events and N-2 pairs
([`generateCorrelatedEvents`](@ref), [`generateBranchPairs`](@ref)); the
generator options (`max_members`, `name_stem_pattern`, the pair rule and
cap) come from `events` and `pairs`. Explicit scenarios come first, then
the N-1 list, then the events. Case names and elements use the file names
of the case ([`contingency_names`](@ref)).
"""
function expand_scenarios(set::ScenarioSet, net::Net, index::ScenarioIndex; events = ContingencyEventsConfig(), pairs = ContingencyPairsConfig())::Vector{Scenario}
  set.mode in (:explicit, :n1_branches, :n1_generators, :n1_all) || throw(ArgumentError(string("unknown scenario mode ", set.mode)))
  (set.mode === :explicit && isempty(set.events)) && return set.scenarios
  names = contingency_names(net, index)
  ids = _scenario_ids_by_internal(index)
  excluded = Set(set.exclusions)
  out = copy(set.scenarios)
  cases = ContingencyCase[]
  set.mode in (:n1_branches, :n1_all) && append!(cases, generateN1Branches(net; names = names))
  set.mode in (:n1_generators, :n1_all) && append!(cases, generateN1Generators(net; names = names))
  if !isempty(set.events)
    classes = Set(set.events)
    append!(cases, generateCorrelatedEvents(net; names = names,
      double_circuits = :double_circuits in classes, busbars = :busbars in classes, substations = :substations in classes,
      links = :links in classes, name_groups = :name_groups in classes,
      max_members = events.max_members, name_stem_pattern = events.name_stem_pattern,
      pairs = :pairs in classes, pair_rule = pairs.rule, max_pairs = pairs.max_pairs))
  end
  for case in cases
    (case.name in excluded || any(in(excluded), case.elements)) && continue
    sc = scenario_from_case(case, net, index; names = names, ids = ids)
    sc === nothing || push!(out, sc)
  end
  return out
end
