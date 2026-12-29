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

# file: src/batch/contingency/contingency.jl
# purpose: contingency batch API: outage cases (single elements and
#          correlated events) generated from the net or from imported FOR001
#          lists, solved on the scenario engine (src/scenario/engine.jl: one
#          reusable working copy per chunk, reset to the solved base after
#          every case, optionally in parallel on Julia threads), evaluated
#          against voltage and loading limits, reported as a result table
#          and CSV. The base net is never mutated.

"""
    ContingencyCase

One contingency to evaluate: the outage of a single network element or of a
group of elements that trip together (a correlated event, an N-2 pair).

# Fields
- `name::String`: display name of the case (defaults to the element name).
- `kind::Symbol`: what the case is (one vocabulary with
  [`Scenario`](@ref) and [`ContingencyResult`](@ref)):
  - single elements: `:branch` (a line or transformer), `:gen` (a
    generator), `:transformer3w` (a three-winding transformer as a whole:
    every leg of its star equivalent opens together), `:link` (a closed bus
    link, a busbar coupler);
  - correlated events: `:double_circuit`, `:busbar`, `:substation`,
    `:name_group` (see [`generateCorrelatedEvents`](@ref));
  - `:explicit` for a hand-written group, `:pair` for an N-2 pair
    ([`generateBranchPairs`](@ref)).
- `elements::Vector{String}`: the outaged elements as element strings of
  [`contingency_names`](@ref): a branch, generator or link name, with
  `"#<index>"` where the name is not unique. A single-element kind carries
  exactly one entry; for `:transformer3w` it is the name of the
  transformer's star-point bus. The members of a group are resolved
  against branches, links and generators in that order; a string that
  names more than one of them is reported as a failed case.
- `weight::Float64`: a per-case importance/probability weight (default `1.0`),
  carried through to the [`ContingencyResult`](@ref) so a weighted ranking can
  read it. Set it via the constructor, or attach outage rates in bulk with
  [`applyContingencyWeights`](@ref) / [`readContingencyWeightsCSV`](@ref).
  A weight of `0` is a pure ranking weight, NOT a skip switch: the case is still
  solved and reported, and only a weighted ranking neutralizes it. To leave an
  outage out of the batch entirely, drop it at generation time with the
  generator filters.

Constructors: `ContingencyCase(name, kind, elements::Vector{String}, weight = 1.0)`,
the single-element shorthand `ContingencyCase(name, kind, element::String,
weight = 1.0)`, and `ContingencyCase(element)` for a branch outage named
after its element.
"""
struct ContingencyCase
    name::String
    kind::Symbol
    elements::Vector{String}
    weight::Float64
    function ContingencyCase(name::String, kind::Symbol, elements::Vector{String}, weight::Real=1.0)
        kind in CONTINGENCY_KINDS || throw(ArgumentError("ContingencyCase: kind must be one of $(join(CONTINGENCY_KINDS, ", ")), got :$(kind)."))
        isempty(elements) && throw(ArgumentError("ContingencyCase: $(repr(name)) names no element."))
        (kind in CONTINGENCY_SINGLE_KINDS && length(elements) != 1) && throw(ArgumentError("ContingencyCase: a :$(kind) case names exactly one element, got $(length(elements))."))
        (isfinite(weight) && weight >= 0.0) || throw(ArgumentError("ContingencyCase: weight must be a finite value >= 0, got $(weight)."))
        return new(name, kind, elements, Float64(weight))
    end
end

ContingencyCase(name::String, kind::Symbol, element::String, weight::Real=1.0) = ContingencyCase(name, kind, String[element], weight)
ContingencyCase(element::String) = ContingencyCase(element, :branch, String[element])

"""
    OverloadRecord

One overloaded branch under a contingency, collected per case in
[`ContingencyResult`](@ref).`overloads` so a reporting consumer reads the
numbers directly instead of parsing a string.

# Fields
- `name::String`: the branch component name, or the name of a coupler with a
  current limit.
- `loading_pct::Float64`: post-contingency loading, `100 · s_MVA / sn_MVA`.
- `loading_base_pct::Float64`: the same branch's loading in the SOLVED base
  case (before the outage); `NaN` when the base did not converge or the branch
  was unrated at base. The reference that makes the post-outage value readable.
- `delta_pct::Float64`: `loading_pct - loading_base_pct` (a jump from 40 % to
  105 % is a very different event than 98 % to 105 %); `NaN` if the base is
  unknown.
- `s_MVA::Float64`: post-contingency apparent power, `max(|S_from|, |S_to|)`.
- `sn_MVA::Float64`: the branch rating the loading is measured against; for a
  coupler its current limit times the voltage of the solve.
"""
struct OverloadRecord
    name::String
    loading_pct::Float64
    loading_base_pct::Float64
    delta_pct::Float64
    s_MVA::Float64
    sn_MVA::Float64
end

"""
    ContingencyResult

Outcome of one [`ContingencyCase`](@ref) or [`Scenario`](@ref) evaluated by
[`runContingencies!`](@ref) or [`runScenarios!`](@ref).

# Fields
- `name::String`: the case name.
- `kind::Symbol`: the case kind (see [`ContingencyCase`](@ref); `:explicit`
  for a user scenario).
- `elements::Vector{String}`: the outaged elements as element strings of
  [`contingency_names`](@ref); a three-winding transformer lists its legs,
  a scenario every component its operations touch.
- `weight::Float64`: the originating case's importance/probability weight
  (default `1.0`), carried through unchanged for weighted ranking.
- `converged::Bool`: whether the post-outage power flow converged.
- `iterations::Int`: Newton iterations of the contingency solve (0 when the
  solve never ran; the sum across ladder stages that were attempted).
- `start_used::Symbol`: the start-value ladder stage that converged
  (`:warm`, `:apslf`, `:dc`, or `:flat`), `:none` for a failed case; with the
  warm active set `:warm_cold` (the warm solve failed, the cold one counts) or
  `:warm_cold_check` (the cold check found a less favourable result).
- `max_vm_pu::Float64` / `min_vm_pu::Float64`: voltage envelope over the
  non-isolated buses of the solved case (NaN when not solved).
- `max_branch_loading_pct::Float64`: maximum loading over all rated
  branches (|S| at either end against `sn_MVA`) and couplers with a current
  limit; NaN when the case did not solve or nothing carries a rating.
- `severity::Float64`: a rankable severity, `weight · max(0, max loading - 100)`
  for a converged case (`0` when nothing is overloaded), and `NaN` for a failed
  case so the failures sort to the TOP. This is what
  [`printContingencyResults`](@ref) ranks by, giving `weight` its consumer.
- `overloads::Vector{OverloadRecord}`: the branches and couplers loaded above 100 percent,
  each with its loading and the delta to base, worst first.
- `voltage_violations::Vector{String}`: bus names outside the
  `[vm_min_pu, vm_max_pu]` band.
- `island_count::Int`: AC islands of the post-outage topology (0 when the
  net could not be evaluated).
- `shed_load_mw::Float64`: load the outage disconnects: that of the buses it
  cuts off, whether or not the remaining network solves, or of the whole
  network when no unit is left to solve it (a failed case); `0.0` when the
  outage disconnects nothing.
- `error::Union{Nothing,String}`: `nothing` on a clean success. A failure
  is named in one line ("islanded without reference", the solver status, or
  the exception message), followed by the buses the outage cut off. A case that solved but cut off buses (a bus behind
  a radial branch, a part with load only) carries the note "islanded: bus
  ... cut off, ..." and `converged = true`. Failures are REPORTED, never thrown.
"""
struct ContingencyResult
    name::String
    kind::Symbol
    elements::Vector{String}
    weight::Float64
    converged::Bool
    iterations::Int
    start_used::Symbol
    max_vm_pu::Float64
    min_vm_pu::Float64
    max_branch_loading_pct::Float64
    severity::Float64
    overloads::Vector{OverloadRecord}
    voltage_violations::Vector{String}
    island_count::Int
    shed_load_mw::Float64
    error::Union{Nothing,String}
end


"""
    generateN1Branches(net::Net; include_transformers = true,
                       min_vn_kV = 0.0, min_sn_MVA = 0.0, name_pattern = nothing,
                       three_winding_legs = false, names = contingency_names(net))
        -> Vector{ContingencyCase}

Generate one branch-outage [`ContingencyCase`](@ref) per in-service branch
of `net` (aggregate `status == 1`; partially open branches are skipped,
their outage is already half-effective). With
`include_transformers = false` only AC-line branches are listed; a branch
counts as a transformer when its component type is `Trafo` (net-builder
path) or its winding ratio is nonzero (the classical MATPOWER indicator:
line rows carry `ratio = 0`).

Optional screening filters keep only the outages worth simulating on a large
grid (all default to "no filter"):
- `min_vn_kV`: keep a branch only if the HIGHER of its two endpoint voltages is
  at least this value (so a step-down transformer touching the EHV level is
  kept). Screens N-1 down to the transmission grid.
- `min_sn_MVA`: keep a branch only if it carries a finite `sn_MVA` rating of at
  least this value. Unrated branches are dropped when this filter is active.
- `name_pattern`: keep a branch only if its display name matches this
  `Regex` or contains this substring.

Case names and elements come from `names` ([`contingency_names`](@ref)):
the generated component names by default, the file names of an SCF case
when its map is passed. A name shared by several branches (parallel
circuits) carries `"#<branch index>"`.

A three-winding transformer (a star equivalent: three legs meeting in an
auxiliary star-point bus) trips as a whole: it gets ONE case of kind
`:transformer3w`, named after the transformer, that opens all of its legs.
Its legs are not listed one by one unless `three_winding_legs = true`. The
screening filters apply to the transformer: it is kept when it counts as a
transformer under `include_transformers`, its highest terminal voltage meets
`min_vn_kV`, its largest leg rating meets `min_sn_MVA`, and its name matches
`name_pattern`; it is listed while at least one leg is in service and closed.
"""
function generateN1Branches(net::Net; include_transformers::Bool=true,
    min_vn_kV::Real=0.0, min_sn_MVA::Real=0.0,
    name_pattern::Union{Nothing,AbstractString,Regex}=nothing,
    three_winding_legs::Bool=false, names::ContingencyNames=contingency_names(net))::Vector{ContingencyCase}
    # the transformer case takes the place of its first leg in the list
    group_at_leg = Dict{Int,Int}()
    leg_of_group = Set{Int}()
    groups = _three_winding_groups(net)
    for (g, grp) in enumerate(groups)
        group_at_leg[minimum(grp.legs)] = g
        union!(leg_of_group, grp.legs)
    end
    star_names = Dict{Int,String}(idx => name for (name, idx) in net.busDict)
    cases = ContingencyCase[]
    for (k, br) in enumerate(net.branchVec)
        if haskey(group_at_leg, k)
            grp = groups[group_at_leg[k]]
            _three_winding_case_kept(net, grp; include_transformers=include_transformers, min_vn_kV=min_vn_kV, min_sn_MVA=min_sn_MVA, name_pattern=name_pattern) &&
                push!(cases, ContingencyCase(grp.name, :transformer3w, star_names[grp.star]))
        end
        three_winding_legs || !(k in leg_of_group) || continue
        br.status == 1 || continue
        branch_terminal_state(br) === :closed || continue
        is_transformer = _is_transformer_branch(br)
        include_transformers || !is_transformer || continue
        # voltage-level screen: the higher endpoint voltage is the level the branch
        # belongs to (keeps EHV/HV transformers when screening for the top grid)
        if min_vn_kV > 0.0
            vn = max(getNodeVn(net.nodeVec[Int(br.fromBus)]), getNodeVn(net.nodeVec[Int(br.toBus)]))
            vn >= min_vn_kV || continue
        end
        # rating screen: only branches with a usable rating; an unrated branch
        # cannot satisfy a positive threshold, so it is dropped
        if min_sn_MVA > 0.0
            rating = br.sn_MVA
            (rating !== nothing && isfinite(rating) && rating >= min_sn_MVA) || continue
        end
        (name_pattern === nothing || occursin(name_pattern, names.branch_raw[k])) || continue
        # the element string carries "#<index>" where the display name is
        # shared (parallel circuits), so every circuit gets its OWN outage case
        element = names.branch[k]
        push!(cases, ContingencyCase(element, :branch, element))
    end
    return cases
end

# the screening filters of generateN1Branches applied to one three-winding
# transformer (see its docstring)
function _three_winding_case_kept(net::Net, grp; include_transformers::Bool, min_vn_kV::Real, min_sn_MVA::Real, name_pattern)::Bool
    include_transformers || return false
    any(k -> net.branchVec[k].status == 1 && branch_terminal_state(net.branchVec[k]) === :closed, grp.legs) || return false
    if min_vn_kV > 0.0
        vn = maximum(max(getNodeVn(net.nodeVec[Int(net.branchVec[k].fromBus)]), getNodeVn(net.nodeVec[Int(net.branchVec[k].toBus)])) for k in grp.legs)
        vn >= min_vn_kV || return false
    end
    if min_sn_MVA > 0.0
        ratings = [r for r in (net.branchVec[k].sn_MVA for k in grp.legs) if r !== nothing && isfinite(r)]
        (!isempty(ratings) && maximum(ratings) >= min_sn_MVA) || return false
    end
    return name_pattern === nothing || occursin(name_pattern, grp.name)
end

"""
    generateN1Generators(net::Net; min_pg_MW = 0.0, name_pattern = nothing)
        -> Vector{ContingencyCase}

Generate one generator-outage [`ContingencyCase`](@ref) (`kind = :gen`) per
in-service generator prosumer of `net` (`isGenerator`, i.e. an injection: a
generator, external-grid feed-in, or synchronous machine). A generator outage
removes ONLY that one unit's injection; the topology is unchanged, so the lost
active power must be picked up by the slack (or, with
`distributed_slack_enabled = true` on [`runContingencies!`](@ref), shared over
the surviving participants). Removing a bus's last voltage-regulating source
demotes it to PQ; an island that lost its only reference takes its
strongest remaining generating unit as reference (always, independent of
`auto_slack`); an island with load only is cut off and named in the row.

Optional screening filters (default to "no filter"):
- `min_pg_MW`: keep a generator only if `|Pg|` is at least this value (skips
  tiny or zero-output units).
- `name_pattern`: keep names matching a `Regex` or containing a substring.

Generator names come from `names` ([`contingency_names`](@ref)) and are not
unique (several units can share one name or bus); duplicates are
disambiguated as `"<name>#<prosumerIndex>"`.
"""
function generateN1Generators(net::Net; min_pg_MW::Real=0.0,
    name_pattern::Union{Nothing,AbstractString,Regex}=nothing, names::ContingencyNames=contingency_names(net))::Vector{ContingencyCase}
    cases = ContingencyCase[]
    for (pidx, ps) in enumerate(net.prosumpsVec)
        isGenerator(ps) || continue
        if min_pg_MW > 0.0
            abs(something(ps.pVal, 0.0)) >= min_pg_MW || continue
        end
        (name_pattern === nothing || occursin(name_pattern, names.gen_raw[pidx])) || continue
        # the element string carries "#<prosumer index>" where the name is
        # shared, so every unit resolves to its OWN outage
        element = names.gen[pidx]
        push!(cases, ContingencyCase(element, :gen, element))
    end
    return cases
end

# resolve a case element against branchVec / prosumpsVec through the display
# names of the batch (see _resolve_named_element in names.jl): the element
# string, its "<name>#<index>" form, or a bare name (first match); a
# generator element must name a generator
_resolve_contingency_branch(names::ContingencyNames, element::AbstractString)::Union{Nothing,Int} = _resolve_named_branch(names, element)
_resolve_contingency_generator(names::ContingencyNames, element::AbstractString)::Union{Nothing,Int} = _resolve_named_generator(names, element)

# The members of a case as (class, internal index) with class :branch, :gen
# or :link, in element order; a three-winding transformer resolves to its
# legs. Resolution happens once, on the unmutated template, so the workers
# never look up a name. Returns the reason as a String when an element does
# not resolve; a group element is looked up as branch, link and generator,
# and one that names more than one of them is refused instead of guessed.
function _contingency_case_members(net::Net, names::ContingencyNames, case::ContingencyCase)::Union{String,Vector{Tuple{Symbol,Int}}}
    if case.kind === :transformer3w
        element = only(case.elements)
        star = get(net.busDict, element, nothing)
        grp = star === nothing ? nothing : findfirst(g -> g.star == star, _three_winding_groups(net))
        grp === nothing && return "unknown three-winding transformer star point $(element)"
        return Tuple{Symbol,Int}[(:branch, k) for k in _three_winding_groups(net)[grp].legs]
    elseif case.kind === :branch
        k = _resolve_contingency_branch(names, only(case.elements))
        return k === nothing ? "unknown branch $(only(case.elements)) (not found in net.branchVec)" : Tuple{Symbol,Int}[(:branch, k)]
    elseif case.kind === :gen
        p = _resolve_contingency_generator(names, only(case.elements))
        return p === nothing ? "unknown generator $(only(case.elements)) (not found in net.prosumpsVec)" : Tuple{Symbol,Int}[(:gen, p)]
    elseif case.kind === :link
        l = _resolve_named_link(names, only(case.elements))
        return l === nothing ? "unknown link $(only(case.elements)) (not found in net.linkVec)" : Tuple{Symbol,Int}[(:link, l)]
    end
    members = Tuple{Symbol,Int}[]
    for element in case.elements
        hits = Tuple{Symbol,Int}[]
        k = _resolve_contingency_branch(names, element)
        k === nothing || push!(hits, (:branch, k))
        l = _resolve_named_link(names, element)
        l === nothing || push!(hits, (:link, l))
        p = _resolve_contingency_generator(names, element)
        p === nothing || push!(hits, (:gen, p))
        isempty(hits) && return "unknown element $(element) (no branch, link or generator of that name)"
        length(hits) > 1 && return "element $(element) names more than one component ($(join(first.(hits), ", "))); use the element string with #<index>"
        push!(members, only(hits))
    end
    return members
end

# the element strings a result row reports for resolved members
_contingency_member_elements(names::ContingencyNames, members::Vector{Tuple{Symbol,Int}})::Vector{String} =
    String[m === :branch ? names.branch[k] : m === :gen ? names.gen[k] : names.link[k] for (m, k) in members]

# take one generator out of service on a case-local net: delete just that
# prosumer. buildComplexSVec reads generation straight from prosumpsVec, so the
# delete already removes this unit's injection from the solve. node._pƩGen is
# what detect_ac_islands reads for the stranded-generation classification, but
# the solved template holds SOLVED dispatch there (a reference bus carries its
# balancing injection, not its schedule), so subtracting the removed unit's
# SCHEDULED P would give a nonsense (even negative) figure. Recompute the bus
# aggregate from the SURVIVING generators' scheduled P/Q instead, so the island
# report reflects the generation actually stranded. Then rebuild bus types and
# Q-limits so the bus drops PV/Slack -> PQ when no regulating or slack unit
# survives (mirrors removeProsumer!'s tail).
#
# CALL AT MOST ONCE PER CASE. `deleteat!` shifts every later prosumer index, and
# `generateN1Generators` disambiguates units by exactly that index
# (`"<name>#<prosumerIndex>"`), which `_resolve_contingency_generator` resolves
# BEFORE the delete. A single removal per case-local deepcopy is therefore safe,
# but a second index-based removal on the same net would hit the wrong unit. Any
# future multi-element case (e.g. a gen-plus-branch combination) must re-resolve
# by name after each removal rather than reuse a pre-computed index.
function _remove_contingency_generator!(cnet::Net, pidx::Int)
    busIdx = getPosumerBusIndex(cnet.prosumpsVec[pidx])
    deleteat!(cnet.prosumpsVec, pidx)
    node = cnet.nodeVec[busIdx]
    node._pƩGen = 0.0
    node._qƩGen = 0.0
    for ps in cnet.prosumpsVec
        (isGenerator(ps) && getPosumerBusIndex(ps) == busIdx) || continue
        node._pƩGen += something(ps.pVal, 0.0)
        node._qƩGen += something(ps.qVal, 0.0)
    end
    refreshBusTypesFromProsumers!(cnet)
    _buildQLimits!(cnet)
    return nothing
end

"""
    generateContingenciesFromFOR001(net::Net) -> Vector{ContingencyCase}

Map the FOR001 contingency branch names imported from MATPOWER metadata
(`mpc.for001_contingencies`, stored on `net.for001Contingencies`) to
[`ContingencyCase`](@ref)s. Names that do not resolve to a branch are still
listed; [`runContingencies!`](@ref) reports them as failed cases with an
actionable error instead of dropping them silently.
"""
generateContingenciesFromFOR001(net::Net)::Vector{ContingencyCase} = [ContingencyCase(name, :branch, name) for name in net.for001Contingencies]

"""
    applyContingencyWeights(cases, weights; default = 1.0, aliases = Dict()) -> Vector{ContingencyCase}

Return a copy of `cases` with each case's `weight` set from `weights`
(an `AbstractDict` mapping case name to a non-negative number), looked up by
`case.name`. Cases whose name is absent from `weights` get `default`. Useful to
attach per-branch outage rates read with [`readContingencyWeightsCSV`](@ref)
before calling [`runContingencies!`](@ref); [`ContingencyCase`](@ref) is
immutable, so this builds new cases rather than mutating in place.

`aliases` maps a case name to an older name of the same case (the generated
name an SCF case carried before its file names were used, see
[`contingency_names`](@ref)): a weight stored under the old name applies
when none is stored under the current one.
"""
function applyContingencyWeights(cases::AbstractVector{ContingencyCase}, weights::AbstractDict; default::Real=1.0, aliases::AbstractDict=Dict{String,String}())::Vector{ContingencyCase}
    weight_of(c) = haskey(weights, c.name) ? weights[c.name] : get(weights, get(aliases, c.name, nothing), default)
    return ContingencyCase[ContingencyCase(c.name, c.kind, c.elements, Float64(weight_of(c))) for c in cases]
end

# The older names of single-element cases, for weights saved before the file
# names of an SCF case were used (0.40.0): case name => the generated element
# string of the same branch or generator, only where the two differ.
function _contingency_weight_aliases(net::Net, names::ContingencyNames, generated::ContingencyNames, cases::AbstractVector{ContingencyCase})::Dict{String,String}
    aliases = Dict{String,String}()
    names.generated && return aliases
    for c in cases
        c.kind in (:branch, :gen) || continue
        members = _contingency_case_members(net, names, c)
        members isa AbstractString && continue
        mkind, k = only(members)
        old = mkind === :branch ? generated.branch[k] : generated.gen[k]
        old == c.name || (aliases[c.name] = old)
    end
    return aliases
end

"""
    readContingencyWeightsCSV(path) -> Dict{String,Float64}

Read per-case outage weights from a two-column CSV mapping case name to weight.
The delimiter is auto-detected as `;` or `,` (semicolon wins when both appear).
A header line naming the columns (e.g. `name;weight`) is recognized and skipped;
blank lines and lines beginning with `#` are ignored. Feed the result to
[`applyContingencyWeights`](@ref). Throws an `ArgumentError` on a malformed row
or a negative / non-finite weight.
"""
function readContingencyWeightsCSV(path::AbstractString)::Dict{String,Float64}
    weights = Dict{String,Float64}()
    # readlines, not eachline(path): eachline keeps the file open until the
    # iterator is collected, so a throw on a malformed row left the handle open
    # and the caller's rm(tmp) failed with EBUSY on Windows (the Web UI weights
    # upload test); readlines closes the file before the first row is judged
    for (lineno, raw) in enumerate(readlines(path))
        line = strip(raw)
        (isempty(line) || startswith(line, '#')) && continue
        delim = occursin(';', line) ? ';' : ','
        fields = split(line, delim)
        length(fields) >= 2 || throw(ArgumentError("readContingencyWeightsCSV: line $(lineno) needs a name and a weight column, got: $(raw)"))
        name = strip(fields[1])
        wtext = strip(fields[2])
        # skip a header row: a non-numeric second field on the first data line
        w = tryparse(Float64, wtext)
        if w === nothing
            lineno == 1 && continue          # header like "name;weight"
            throw(ArgumentError("readContingencyWeightsCSV: line $(lineno) has a non-numeric weight \"$(wtext)\"."))
        end
        (isfinite(w) && w >= 0.0) || throw(ArgumentError("readContingencyWeightsCSV: line $(lineno) weight must be finite and >= 0, got $(w)."))
        weights[String(name)] = w
    end
    return weights
end

# evaluate the solved contingency net against the limit band; pure reader
# loading-based metrics of a solved working copy. `base_loadings` is the
# base-case loading per branch index (NaN without a rating or a converged
# base), `names` the display names of the batch: an overload names the
# branch by its element string, so parallel circuits are told apart and
# each reports its own base value
function _contingency_metrics(cnet::Net, vm_min_pu::Float64, vm_max_pu::Float64, base_loadings::Vector{Float64}, names::ContingencyNames)
    iso = Set(cnet.isoNodes)
    # a three-winding star point is a computational node, its voltage is no
    # bus voltage: it never enters the envelope or the violation list
    stars = _three_winding_star_points(cnet)
    bus_names = Dict{Int,String}(idx => name for (name, idx) in cnet.busDict)
    vmin = Inf
    vmax = -Inf
    violations = String[]
    for node in cnet.nodeVec
        (node.busIdx in iso || node.busIdx in stars) && continue
        vm = something(node._vm_pu, NaN)
        isfinite(vm) || continue
        vmin = min(vmin, vm)
        vmax = max(vmax, vm)
        if _outside_voltage_band(vm, vm_min_pu, vm_max_pu)
            push!(violations, get(bus_names, node.busIdx, getCompName(node.comp)))
        end
    end
    max_loading = NaN
    overloads = OverloadRecord[]
    for (k, br) in enumerate(cnet.branchVec)
        br.status == 1 || continue
        # inside a part without supply, for example next to a closed link: it
        # carries nothing and still holds the flow of the base case
        (br.fromBus in iso && br.toBus in iso) && continue
        rating = br.sn_MVA
        (rating === nothing || !isfinite(rating) || rating <= 0.0) && continue
        s_from = br.fBranchFlow === nothing ? 0.0 : hypot(something(br.fBranchFlow.pFlow, 0.0), something(br.fBranchFlow.qFlow, 0.0))
        s_to = br.tBranchFlow === nothing ? 0.0 : hypot(something(br.tBranchFlow.pFlow, 0.0), something(br.tBranchFlow.qFlow, 0.0))
        s_mva = max(s_from, s_to)
        loading = 100.0 * s_mva / rating
        (isnan(max_loading) || loading > max_loading) && (max_loading = loading)
        if loading > 100.0
            base = k <= length(base_loadings) ? base_loadings[k] : NaN
            push!(overloads, OverloadRecord(names.branch[k], loading, base, loading - base, s_mva, rating))
        end
    end
    # couplers with a current limit
    if any(l -> l.status == 1 && l.iMax_kA !== nothing, cnet.linkVec)
        calcLinkFlowsKCL!(cnet)
        for (k, l) in enumerate(cnet.linkVec)
            (l.fromBus in iso || isnan(linkLoading(l))) && continue
            max_loading = _coupler_overload!(overloads, max_loading, names.link[k], linkLoading(l), hypot(l.pFlow_MW, l.qFlow_MVar), get(base_loadings, length(cnet.branchVec) + k, NaN))
        end
    end
    # worst-loaded branch first, so the result list and the report read top-down
    sort!(overloads; by=o -> -o.loading_pct)
    return (; vmin=isfinite(vmin) ? vmin : NaN, vmax=isfinite(vmax) ? vmax : NaN, violations, max_loading, overloads)
end

# A unit that holds its bus exactly at a limit is inside the band: without
# the tolerance (the accuracy of the solve) the last digit of the solved
# voltage decided, and the same bus was a violation in one outage and none
# in the next (case6495rte holds a bus at 1.1 pu).
const _VOLTAGE_BAND_TOLERANCE_PU = 1.0e-8

_below_voltage_band(vm::Float64, vm_min_pu::Float64)::Bool = vm < vm_min_pu - _VOLTAGE_BAND_TOLERANCE_PU
_above_voltage_band(vm::Float64, vm_max_pu::Float64)::Bool = vm > vm_max_pu + _VOLTAGE_BAND_TOLERANCE_PU
_outside_voltage_band(vm::Float64, vm_min_pu::Float64, vm_max_pu::Float64)::Bool = _below_voltage_band(vm, vm_min_pu) || _above_voltage_band(vm, vm_max_pu)

# the loading of a coupler (percent of its current limit) into the maximum
# and, above 100 percent, into the overload list. The rating of the record is
# the power of the limit at the voltage of the solve, so its loading is s/sn
# as for a branch
function _coupler_overload!(overloads::Vector{OverloadRecord}, max_loading::Float64, name::String, loading::Float64, s_mva::Float64, base::Float64)::Float64
    loading > 100.0 && push!(overloads, OverloadRecord(name, loading, base, loading - base, s_mva, 100.0 * s_mva / loading))
    return isnan(max_loading) ? loading : max(max_loading, loading)
end

# base-case loading per branch index in percent, then per coupler (index
# after the branches); NaN out of service or without a rating. Computed ONCE
# on the solved template so every contingency can report the delta to the
# pre-outage state. By index, not by name: parallel circuits share a generated
# name, and a name lookup gave both circuits the base value of the last one.
function _base_branch_loadings(net::Net)::Vector{Float64}
    loadings = fill(NaN, length(net.branchVec) + length(net.linkVec))
    if any(l -> l.iMax_kA !== nothing, net.linkVec)
        calcLinkFlowsKCL!(net)
        loadings[(length(net.branchVec) + 1):end] = linkLoading.(net.linkVec)
    end
    for (k, br) in enumerate(net.branchVec)
        br.status == 1 || continue
        rating = br.sn_MVA
        (rating === nothing || !isfinite(rating) || rating <= 0.0) && continue
        s_from = br.fBranchFlow === nothing ? 0.0 : hypot(something(br.fBranchFlow.pFlow, 0.0), something(br.fBranchFlow.qFlow, 0.0))
        s_to = br.tBranchFlow === nothing ? 0.0 : hypot(something(br.tBranchFlow.pFlow, 0.0), something(br.tBranchFlow.qFlow, 0.0))
        loadings[k] = 100.0 * max(s_from, s_to) / rating
    end
    return loadings
end


# A negative disconnected load is the case file's, not a sign error: some
# cases (the RTE MATPOWER cases: case6495rte has 278 buses with negative PD,
# -10903 MW together) model an infeed as a negative load. The note says so
# next to the figure.
_negative_load_note(load_mw::Real)::String = load_mw < 0.0 ? " (negative: the case file gives these buses a negative load, an infeed modelled as load)" : ""

# what a result row says about its case: name, kind, the outaged elements and
# the weight. Built once per work item and handed to every result constructor,
# so no path can drop the provenance of a row.
struct _CaseLabel
    name::String
    kind::Symbol
    elements::Vector{String}
    weight::Float64
end

# a row without a solved state (failed, unresolved, islanded without reference)
_failed_contingency_result(lbl::_CaseLabel, iterations::Int, island_count::Int, shed_mw::Float64, msg::AbstractString) =
    ContingencyResult(lbl.name, lbl.kind, lbl.elements, lbl.weight, false, iterations, :none, NaN, NaN, NaN, NaN, OverloadRecord[], String[], island_count, shed_mw, msg)

# "X MW load disconnected", with the generating units lost next to it
function _lost_supply_text(load_mw::Float64, units::Int, gen_mw::Float64)
    text = "$(round(load_mw; digits = 1)) MW load disconnected$(_negative_load_note(load_mw))"
    return units == 0 ? text : "$(text), $(units) generating unit(s) with $(round(gen_mw; digits = 1)) MW out of service"
end

# an outage that leaves load only: nothing to solve, the whole load is lost;
# units at single buses the outage cut off are named with it
_load_only_contingency_result(lbl::_CaseLabel, island_count::Int, shed_mw::Float64; units::Int=0, gen_mw::Float64=0.0) =
    _failed_contingency_result(lbl, 0, island_count, shed_mw, "islanded: load-only, $(_lost_supply_text(shed_mw, units, gen_mw))")

# The row of a case whose islands without a reference stopped the solve. Only
# with a base case that did not converge: otherwise such a part is cut off
# before. The leading "islanded" is what the result filters look for; the MW
# figures are summed over the islands (`refless`: rows of detect_ac_islands).
function _islanded_contingency_result(lbl::_CaseLabel, island_count::Int, refless::AbstractVector)
    # fallback: the solver reported islanding the pre-merge snapshot did not see
    # (no refless rows to size), so report the cause generically rather than 0 MW
    isempty(refless) && return _failed_contingency_result(lbl, 0, island_count, 0.0, "islanded without reference")
    shed_mw = sum(r.total_load_p_mw for r in refless)
    stranded_gen_mw = sum(r.total_gen_p_mw for r in refless)
    stranded_gen_mw > 1e-6 || return _load_only_contingency_result(lbl, island_count, shed_mw)
    msg = "islanded without reference: $(round(shed_mw; digits = 1)) MW load, $(round(stranded_gen_mw; digits = 1)) MW generation stranded (no voltage-controlled source)"
    return _failed_contingency_result(lbl, 0, island_count, shed_mw, msg)
end

"""
    runContingencies!(net::Net, cases::Vector{ContingencyCase};
                      vm_min_pu = 0.9, vm_max_pu = 1.1,
                      maxIte = 30, base_maxIte = 0, tol = 1e-4,
                      rescue_ladder = [:warm],
                      parallel_enabled = nothing, parallel_max_tasks = nothing,
                      parallel_min_work_items = nothing,
                      executor = nothing, max_processes = nothing,
                      progress = nothing, compact_outages = true,
                      kwargs...) -> Vector{ContingencyResult}

Evaluate outage contingencies. The base `net` is NEVER mutated: the batch
runs on the scenario engine, which solves a template copy first (the warm
start) and evaluates every case on a reusable working copy that is reset to
the template afterwards. A case opens its branches (status and both
terminals), removes its units, then solves and evaluates the
`[vm_min_pu, vm_max_pu]` band plus branch loadings against `sn_MVA` ratings
(a bus a unit holds at a limit counts as inside, tolerance 1e-8 pu).
Cases are returned in input order; failures (no convergence, islanding
without reference, unknown element) are REPORTED in the result, never
thrown.

`maxIte` is the iteration limit of every outage solve, `base_maxIte` the
limit of the base-case solve (`0`: the same as `maxIte`); the service path
passes `contingency.max_iter` and `power_flow.max_iter`.

`rescue_ladder` is the per-case start-value ladder (#331): an ordered,
duplicate-free subset of `(:warm, :apslf, :dc, :flat)`, default `[:warm]`
(the pre-#331 single warm solve). Each stage is ONE bounded `runpf!` on the
case-local net with a distinct start recipe, tried in order until one
converges; the winning stage is reported as `start_used`:
- `:warm`: the template (base-case) voltages;
- `:apslf`: APSLF (AnalyticLoadFlow) start values;
- `:dc`: flat magnitudes with DC-projected start angles;
- `:flat`: `flatstart = true`.
The full solver rescue ladder (`:settled_qlimits`, `:autodamp`) is NOT used
per case, only for the base case (below).

When the base case does not converge, it is retried through the solver rescue
ladder (the strategies of `runpf!` with `rescue = true`, on the same keywords
as the base solve) before falling back to a flat template with a warning. `auto_slack` (default `true`) hands the reference to the
best remaining unit when an outage removes it, for the whole network and
for an island that lost it: the stated reference priority first
(`ProSumer.referencePriority`, 1 is the strongest), then
[`reference_candidate_rank`](@ref); the row then names the bus. With `auto_slack = false` such a case ends on the
missing reference. Remaining `kwargs...` (distributed slack, Q-limit settings, ...)
are forwarded to the base solve, its rescue and every ladder stage.

The batch fans out over Julia threads in `runtime.parallel.max_tasks`
chunks or over the worker processes of [`start_batch_processes!`](@ref)
(gated by `runtime.parallel.*`; the three `parallel_*` keywords, `executor`
and `max_processes` override the active configuration; `executor = :auto`
keeps outages on arrays on threads, else it takes processes from 1000 buses
on when the pool runs or the batch is large). Parallel and serial runs produce identical results.

`progress` (default `nothing`) is an optional callable invoked as
`progress(done::Int, total::Int)` once after every finished outage, so a
caller can show how far the batch is (the Web UI N-1 counter uses it).
`total` is the number of cases; `done` counts every finished case, solved,
screened or failed alike, and the base-case solve is not counted. Over
one batch the callback sees each value of `1:total` exactly once. On a
parallel batch it is called from the worker threads, possibly at the same
time and out of order (5 can arrive before 4), so it must be thread safe
(take a lock around shared state, keep the maximum of `done` for a
display) and should return quickly. An exception it throws ends the batch.

`screening_mode` / `screening_margin_pct`: `:off`
(default, bit-identical to the pre-screening behavior) solves every case
fully and returns `Vector{ContingencyResult}`; `:flag` estimates every
non-islanding outage first on the base Jacobian factorization and fully
solves only flagged cases; `:only` keeps the estimates. With screening
active the return type is `Vector{ScenarioResult}` (`screened` marks rows
whose metric columns carry estimates). The `contingency.screening.*`
configuration (default `:off` as well) drives the service path.

`warm_active_set` (default `true` since 0.30.3) starts every outage from the
base case's PV/PQ state. Where the limited solution is not unique this can
end on another valid solution than the cold start. With `warm_cold_check =
true` (default `false`) a converged warm result whose lowest voltage comes
within `warm_cold_check_margin_pu` (default `0.02`) of `vm_min_pu`, or that
has an overload or a voltage violation, is solved a second time cold and the
less favourable result counts (`start_used = :warm_cold_check`). See [Warm active set](@ref contingency_warm_active_set).

`compact_outages` (default `true`) solves the outages on arrays taken once
from the solved base case instead of on a working copy of the network: the
same Newton iterates and Q-limit switches, so the same results up to
rounding, in a fraction of the time. Cases it does not cover (an open link,
the outage of the slack unit) and options it does not know run on the
working copy; `false` sends every case there.

`names` ([`contingency_names`](@ref)) resolves the case elements and names
the result rows and overloads: the generated component names by default,
the file names of an SCF case when its map is passed (the service does).
A case of several elements (a correlated event, an N-2 pair) opens all of
them in one solve.
"""
function runContingencies!(
    net::Net,
    cases::Vector{ContingencyCase};
    vm_min_pu::Float64=0.9,
    vm_max_pu::Float64=1.1,
    maxIte::Int=30,
    tol::Float64=DEFAULT_POWERFLOW_TOL,
    rescue_ladder::Vector{Symbol}=[:warm],
    screening_mode::Symbol=:off,
    screening_margin_pct::Float64=10.0,
    parallel_enabled::Union{Nothing,Bool}=nothing,
    parallel_max_tasks::Union{Nothing,Int}=nothing,
    parallel_min_work_items::Union{Nothing,Int}=nothing,
    executor::Union{Nothing,Symbol}=nothing,
    max_processes::Union{Nothing,Int}=nothing,
    auto_slack::Bool=true,
    warm_active_set::Bool=true,
    warm_cold_check::Bool=false,
    warm_cold_check_margin_pu::Float64=DEFAULT_WARM_COLD_CHECK_MARGIN_PU,
    base_maxIte::Int=0,
    warm_note::Union{Nothing,Base.RefValue{String}}=nothing,
    names::ContingencyNames=contingency_names(net),
    compact_outages::Bool=true,
    @nospecialize(progress=nothing),
    kwargs...,
)
    vm_min_pu < vm_max_pu || throw(ArgumentError("runContingencies!: vm_min_pu must be below vm_max_pu."))
    isempty(cases) && return screening_mode === :off ? ContingencyResult[] : ScenarioResult[]

    # resolve the per-case start-value ladder (#331 Phase 1)
    ladder = _validate_contingency_ladder(rescue_ladder; context="runContingencies!: rescue_ladder")
    # the batch runs on the scenario engine (base solve,
    # template hygiene, base loadings, chunked workers all live there); the
    # case118 CSV fixture pins these results byte for byte
    engine = ScenarioEngine(net; vm_min_pu=vm_min_pu, vm_max_pu=vm_max_pu, maxIte=maxIte, tol=tol, ladder=ladder, pf_kwargs=(; auto_slack=auto_slack, kwargs...), screening_mode=screening_mode, screening_margin_pct=screening_margin_pct, warm_active_set=warm_active_set, warm_note=warm_note, warm_cold_check=warm_cold_check, warm_cold_check_margin_pu=warm_cold_check_margin_pu, base_maxIte=base_maxIte, names=names)
    items = _engine_items_from_cases(engine.template, names, cases)
    # `progress` is only passed through here (@nospecialize: this body and
    # the batch compile once, whatever the callback type); the batch wraps
    # it in a concrete struct (see _BatchProgress in src/scenario/engine.jl)
    return _run_engine_batch(engine, items; parallel_enabled=parallel_enabled, parallel_max_tasks=parallel_max_tasks, parallel_min_work_items=parallel_min_work_items, progress=progress, executor=executor, max_processes=max_processes, compact_outages=compact_outages)
end

"""
    printContingencyResults([io::IO], results::Vector{ContingencyResult}; max_rows = 50)

Print the contingency results as a fixed-width table (style of
`printShortCircuitResult`): case, convergence, iterations, voltage
envelope, worst loading, violation counts, shed load, weight, severity, and
the error line for failed cases. Rows beyond `max_rows` are summarized in one
line.

By default (`sort_by = :severity`) the rows are ranked so the failed cases come
first and the converged cases follow by descending `severity`
(`weight · max(0, loading - 100)`), at equal severity by descending
`shed_load_mw`; this keeps the worst contingency on the
first page of a long list. Pass `sort_by = :none` to keep the input order (the
order `writeContingencyResultsCSV` always uses).
"""
printContingencyResults(results::Vector{ContingencyResult}; max_rows::Int=50, sort_by::Symbol=:severity) = printContingencyResults(stdout, results; max_rows=max_rows, sort_by=sort_by)

function printContingencyResults(io::IO, results::Vector{ContingencyResult}; max_rows::Int=50, sort_by::Symbol=:severity)
    ordered = if sort_by === :severity
        # failed cases (NaN severity) first, then converged by severity
        # descending; the load an outage disconnects decides between equals
        sort(results; by=r -> (isnan(r.severity) ? -Inf : -r.severity, -r.shed_load_mw))
    elseif sort_by === :none
        results
    else
        throw(ArgumentError("printContingencyResults: sort_by must be :severity or :none, got :$(sort_by)."))
    end
    println(io, "Contingency results (", length(results), " case(s), ", count(r -> r.converged, results), " converged)")
    println(io, "-"^166)
    @printf(io, "%-28s %-14s %-9s %5s %-6s %9s %9s %12s %8s %8s %7s %8s %7s %8s  %s\n", "case", "kind", "converged", "iter", "start", "Vmin[pu]", "Vmax[pu]", "loading[%]", "overld", "V-viol", "islands", "shed[MW]", "weight", "severity", "error")
    println(io, "-"^166)
    shown = 0
    for r in ordered
        shown >= max_rows && break
        shown += 1
        @printf(
            io,
            "%-28s %-14s %-9s %5d %-6s %9s %9s %12s %8d %8d %7d %8s %7s %8s  %s\n",
            _fitColumn(r.name, 28),
            String(r.kind),
            r.converged ? "yes" : "NO",
            r.iterations,
            String(r.start_used),
            isnan(r.min_vm_pu) ? "-" : @sprintf("%.4f", r.min_vm_pu),
            isnan(r.max_vm_pu) ? "-" : @sprintf("%.4f", r.max_vm_pu),
            isnan(r.max_branch_loading_pct) ? "-" : @sprintf("%.1f", r.max_branch_loading_pct),
            length(r.overloads),
            length(r.voltage_violations),
            r.island_count,
            r.shed_load_mw > 0.0 ? @sprintf("%.1f", r.shed_load_mw) : "-",
            @sprintf("%.2f", r.weight),
            isnan(r.severity) ? "-" : @sprintf("%.2f", r.severity),
            r.error === nothing ? "" : r.error,
        )
    end
    shown < length(ordered) && println(io, "... ", length(ordered) - shown, " more row(s) not shown (max_rows = ", max_rows, ")")
    println(io, "-"^166)
    return nothing
end

"""
    writeContingencyResultsCSV(path::AbstractString, results::Vector{ContingencyResult}; format = "technical")

Write the contingency results as a CSV (one row per case, always in input
order): name, kind, the outaged elements (joined by `|`), weight, converged, iterations, the start-value ladder stage
that converged, voltage envelope, worst loading, severity, the overloaded
branches (each `name@loading%`, the per-branch delta to base lives in the
structured `overloads` field), voltage-violation list, island count, shed
load in MW, and the error text. `format` (`technical`/`excel_de`/`excel_us`,
see `_resolve_detailed_csv_format`) sets the delimiter and number formatting
like every other CSV artifact a run writes (issue #376); the previous
hardcoded semicolon delimiter is now what `excel_de` selects, so an existing
`detailed_result_csv_format = "excel_de"` run keeps this file's exact prior
shape. Returns `path`.
"""
function writeContingencyResultsCSV(path::AbstractString, results::Vector{ContingencyResult}; format=result_csv_format())
    header = ("name", "kind", "elements", "weight", "converged", "iterations", "start_used", "min_vm_pu", "max_vm_pu", "max_branch_loading_pct", "severity", "overloads", "voltage_violations", "island_count", "shed_load_mw", "error")
    rows = (
        begin
            overloads = join(["$(o.name)@$(round(o.loading_pct; digits = 1))" for o in r.overloads], ",")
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
            )
        end for r in results
    )
    write_result_csv(path, header, rows; format=format)
    return path
end

"""
    ContingencyReport

Aggregate view over a contingency batch (built by
[`buildContingencyReport`](@ref)): case counts by outcome, the total and worst
load shed, the single worst branch loading, the worst weighted `severity`,
the branches overloaded by the most contingencies, and the number of cases
per kind (`n_by_kind`). Print it with
[`printContingencyReport`](@ref).
"""
struct ContingencyReport
    n_cases::Int
    n_converged::Int
    n_islanded::Int
    n_nonconverged::Int
    n_with_overload::Int
    n_with_voltage_violation::Int
    total_shed_load_mw::Float64
    worst_shed_case::String
    worst_shed_mw::Float64
    worst_loading_case::String
    worst_loading_branch::String
    worst_loading_pct::Float64
    worst_severity_case::String
    worst_severity::Float64
    top_overloaded::Vector{Pair{String,Int}}
    # cases per kind, in the order of CONTINGENCY_KINDS
    n_by_kind::Vector{Pair{Symbol,Int}}
end

# a case that cut off buses and solved the rest, or that left nothing to
# solve, carries "island" in its error line. A case whose rest did not solve
# carries only what it cut off and counts as not converged.
_is_islanded_result(r::ContingencyResult) = r.error !== nothing && occursin("island", r.error)

"""
    buildContingencyReport(results; top = 10) -> ContingencyReport

Summarize a [`runContingencies!`](@ref) batch: count cases by outcome, the total
and worst load shed, the worst single branch loading across all cases, and the
`top` branches overloaded by the most contingencies (ties broken by name).
"""
function buildContingencyReport(results::AbstractVector{ContingencyResult}; top::Int=10)::ContingencyReport
    n_converged = count(r -> r.converged, results)
    n_islanded = count(_is_islanded_result, results)
    n_nonconverged = count(r -> !r.converged && !_is_islanded_result(r), results)
    n_with_overload = count(r -> !isempty(r.overloads), results)
    n_with_voltage_violation = count(r -> !isempty(r.voltage_violations), results)
    total_shed = sum(r -> r.shed_load_mw, results; init=0.0)

    worst_shed_case = ""
    worst_shed_mw = 0.0
    for r in results
        if r.shed_load_mw > worst_shed_mw
            worst_shed_mw = r.shed_load_mw
            worst_shed_case = r.name
        end
    end

    worst_loading_case = ""
    worst_loading_branch = ""
    worst_loading_pct = NaN
    for r in results, o in r.overloads
        if isnan(worst_loading_pct) || o.loading_pct > worst_loading_pct
            worst_loading_pct = o.loading_pct
            worst_loading_branch = o.name
            worst_loading_case = r.name
        end
    end

    # worst weighted severity among the converged cases (failed cases have NaN
    # severity; they are counted above, not ranked here)
    worst_severity_case = ""
    worst_severity = 0.0
    for r in results
        if !isnan(r.severity) && r.severity > worst_severity
            worst_severity = r.severity
            worst_severity_case = r.name
        end
    end

    # how many distinct contingencies overload each branch: a name counts once
    # per contingency (parallel circuits share a component name, and three
    # overloaded parallel transformers counted one outage three times)
    counts = Dict{String,Int}()
    for r in results, name in unique(o.name for o in r.overloads)
        counts[name] = get(counts, name, 0) + 1
    end
    ranked = sort!(collect(counts); by=p -> (-p.second, p.first))
    top_overloaded = ranked[1:min(top, length(ranked))]

    by_kind = Dict{Symbol,Int}()
    for r in results
        by_kind[r.kind] = get(by_kind, r.kind, 0) + 1
    end
    n_by_kind = Pair{Symbol,Int}[k => by_kind[k] for k in CONTINGENCY_KINDS if haskey(by_kind, k)]

    return ContingencyReport(length(results), n_converged, n_islanded, n_nonconverged, n_with_overload, n_with_voltage_violation, total_shed, worst_shed_case, worst_shed_mw, worst_loading_case, worst_loading_branch, worst_loading_pct, worst_severity_case, worst_severity, top_overloaded, n_by_kind)
end

printContingencyReport(report::ContingencyReport) = printContingencyReport(stdout, report)

"""
    printContingencyReport([io], report::ContingencyReport)

Print the aggregate [`ContingencyReport`](@ref) as a compact summary block:
outcome counts, load shed, worst loading, and the most-overloaded branches.
"""
function printContingencyReport(io::IO, report::ContingencyReport)
    println(io, "Contingency report (", report.n_cases, " case(s))")
    println(io, "-"^60)
    if !isempty(report.n_by_kind)
        @printf(io, "  cases by kind          : %s\n", join(["$(k) $(n)" for (k, n) in report.n_by_kind], ", "))
    end
    @printf(io, "  converged              : %d\n", report.n_converged)
    @printf(io, "  islanded (load shed)   : %d\n", report.n_islanded)
    @printf(io, "  non-converged          : %d\n", report.n_nonconverged)
    @printf(io, "  with overload          : %d\n", report.n_with_overload)
    @printf(io, "  with voltage violation : %d\n", report.n_with_voltage_violation)
    @printf(io, "  total load shed        : %.1f MW\n", report.total_shed_load_mw)
    if report.worst_shed_mw > 0.0
        @printf(io, "  worst load shed        : %.1f MW  (%s)\n", report.worst_shed_mw, report.worst_shed_case)
    end
    if !isnan(report.worst_loading_pct)
        @printf(io, "  worst branch loading   : %.1f%%  (%s in %s)\n", report.worst_loading_pct, report.worst_loading_branch, report.worst_loading_case)
    end
    if report.worst_severity > 0.0
        @printf(io, "  worst severity         : %.2f  (%s)\n", report.worst_severity, report.worst_severity_case)
    end
    if !isempty(report.top_overloaded)
        println(io, "  most-overloaded branches:")
        for (name, cnt) in report.top_overloaded
            @printf(io, "    %-28s %d contingenc%s\n", _fitColumn(name, 28), cnt, cnt == 1 ? "y" : "ies")
        end
    end
    println(io, "-"^60)
    return nothing
end