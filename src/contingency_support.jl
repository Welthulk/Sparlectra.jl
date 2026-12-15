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

# file: src/contingency_support.jl
# purpose: core pieces of the contingency vocabulary that the scenario model,
#          the configuration and the result tables need: the case kinds, the
#          transformer test of a branch, the three-winding star points and the
#          start-value ladder check

# the case kinds of contingency cases, scenarios and results: single
# elements, the correlated event classes, a user scenario, and N-2 pairs
const CONTINGENCY_SINGLE_KINDS = (:branch, :gen, :transformer3w, :link)
const CONTINGENCY_EVENT_KINDS = (:double_circuit, :busbar, :substation, :name_group)
const CONTINGENCY_KINDS = (CONTINGENCY_SINGLE_KINDS..., CONTINGENCY_EVENT_KINDS..., :explicit, :pair)

# A branch counts as a transformer when its component type is `Trafo`
# (net-builder path) or its winding ratio is nonzero (the classical MATPOWER
# indicator: line rows carry `ratio = 0`).
_is_transformer_branch(br::Branch)::Bool = br.comp.cTyp === Trafo || br.ratio != 0.0

# The star points of the three-winding transformers of `net` with their legs:
# an auxiliary bus (`_is_aux_node`, the way every importer builds a star
# point) whose two or more branches are all transformers. That excludes the
# other auxiliary buses (the internal bus of an external grid and the
# boundary node of a dangling line hang on a line). `name` is the
# transformer's name: the star bus name without the importer's prefix or
# suffix (`AUX3WT_<name>` from CGMES, `Aux3WT_<hv>_<mv>_<lv>` from
# add3WTPiModelTrafo!, `<id>_star` from PowSyBl). Sorted by star bus.
function _three_winding_groups(net::Net)
    nodes = net.nodeVec
    legs = Dict{Int,Vector{Int}}()
    for (k, br) in enumerate(net.branchVec)
        for b in (Int(br.fromBus), Int(br.toBus))
            (1 <= b <= length(nodes) && _is_aux_node(nodes[b])) || continue
            push!(get!(Vector{Int}, legs, b), k)
        end
    end
    groups = NamedTuple{(:name, :star, :legs),Tuple{String,Int,Vector{Int}}}[]
    isempty(legs) && return groups
    bus_names = Dict{Int,String}(idx => name for (name, idx) in net.busDict)
    for star in sort!(collect(keys(legs)))
        ks = legs[star]
        (length(ks) >= 2 && all(k -> _is_transformer_branch(net.branchVec[k]), ks)) || continue
        bus = get(bus_names, star, getCompName(nodes[star].comp))
        name = replace(replace(bus, r"^(AUX3WT_|Aux3WT_)" => ""), r"_star$" => "")
        push!(groups, (name = name, star = star, legs = ks))
    end
    return groups
end

# the star-point bus indices alone (voltage metrics and cut-off notes skip them)
_three_winding_star_points(net::Net)::Set{Int} = Set{Int}(g.star for g in _three_winding_groups(net))

# The per-case start-value ladder (#331 Phase 1). Each stage is ONE bounded
# solve on the case-local net with a distinct start recipe; the first stage
# that converges wins and is reported as `start_used`. Ordered subset of these.
const CONTINGENCY_RESCUE_LADDER_VALUES = (:warm, :apslf, :dc, :flat)

"""
    _validate_contingency_ladder(ladder; context) -> Vector{Symbol}

Validate a contingency start-value ladder: a non-empty, duplicate-free ordered
subset of `(:warm, :apslf, :dc, :flat)`. Throws an `ArgumentError` naming
`context` otherwise. Shared by the `contingency.rescue_ladder` config section
and the `runContingencies!` keyword so both reject the same inputs.
"""
function _validate_contingency_ladder(ladder::AbstractVector{Symbol}; context::AbstractString="contingency.rescue_ladder")::Vector{Symbol}
    isempty(ladder) && throw(ArgumentError("$(context) must be a non-empty ordered subset of $(collect(CONTINGENCY_RESCUE_LADDER_VALUES)); got an empty list."))
    for s in ladder
        s in CONTINGENCY_RESCUE_LADDER_VALUES || throw(ArgumentError("$(context): unknown stage :$(s); allowed stages are $(collect(CONTINGENCY_RESCUE_LADDER_VALUES))."))
    end
    allunique(ladder) || throw(ArgumentError("$(context) must not contain duplicate stages; got $(ladder)."))
    return Symbol[ladder...]
end
