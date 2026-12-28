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

# file: src/powerflow_rectangular/ac_islands.jl
# purpose: AC island handling: branch-only solver-view connectivity, electrical
#          connectivity including closed links, island detection and reference
#          validation, and island-net preparation and solution sync helpers
# =============================================================================
# AC island handling.
#
# Two different notions of "island" live in this file, and mixing them up has
# already produced one real bug:
#
#   * _active_ac_island_components -- connectivity over in-service BRANCHES
#     only. This is the solver's view: by the time the solver runs, link
#     clusters have been contracted by _merged_pf_net, so switches no longer
#     exist as separate objects.
#
#   * electricalIslandComponents -- connectivity over branches AND closed
#     links. This is the physical view on a raw, not-yet-merged net, e.g.
#     straight out of the CGMES importer where retained switches are links.
#
# On a link-merged net both agree. On a raw net they do not: a CGMES delivery
# with retained switches shows more branch-only "islands" than it physically
# has (Svedala: 8 vs 6). Always ask which net you are holding before picking
# one of the two.
# =============================================================================

const AC_ISLAND_DISABLED_MESSAGE = "The AC network contains multiple disconnected islands after MATPOWER dcline import. DC lines are modeled as fixed terminal injections and do not connect the Ybus. Enable island-wise power-flow solving or provide one valid reference bus per island."

"""Human-readable bus label: the imported original name if we kept one, else the component name."""
function _bus_display_name(net::Net, bus::Int)::String
  return get(net.busOriginalNameDict, bus, getCompName(net.nodeVec[bus].comp))
end

# Connected components over in-service branches only -- the solver's view of
# the network. See the file header for why this differs from the electrical
# view on an unmerged net.
function _active_ac_island_components(net::Net)
  n = length(net.nodeVec)
  # Union-find over bus indices; parent[i] == i marks a root.
  parent = collect(1:n)
  find_root(i::Int) = begin
    # Path halving: every second node on the way up is relinked to its
    # grandparent, which keeps the trees flat without a second pass.
    while parent[i] != i
      parent[i] = parent[parent[i]]
      i = parent[i]
    end
    i
  end
  function union_set(a::Int, b::Int)
    ra = find_root(a)
    rb = find_root(b)
    ra == rb && return
    # Always hang the larger root under the smaller one. Union-by-size would
    # be marginally faster, but this makes the representative deterministic
    # (always the smallest bus index of the component), which several callers
    # and the test suite rely on.
    ra < rb ? (parent[rb] = ra) : (parent[ra] = rb)
  end
  for br in net.branchVec
    br.status == 1 || continue
    f = Int(br.fromBus)
    t = Int(br.toBus)
    # Defensive: branches may carry stale indices after topology edits.
    1 <= f <= n && 1 <= t <= n || continue
    # De-energized buses are not part of any island -- a branch that ends in
    # one must not drag its other end into a component.
    getNodeType(net.nodeVec[f]) == Isolated && continue
    getNodeType(net.nodeVec[t]) == Isolated && continue
    union_set(f, t)
  end
  groups = Dict{Int,Vector{Int}}()
  for bus in 1:n
    getNodeType(net.nodeVec[bus]) == Isolated && continue
    push!(get!(groups, find_root(bus), Int[]), bus)
  end
  # Sorted by smallest member so island numbering is stable across runs --
  # island IDs end up in diagnostic artifacts and error messages.
  return sort!(collect(values(groups)); by = xs -> minimum(xs))
end

"""
    electricalIslandComponents(net) -> Vector{Vector{Int}}

Connected bus components of `net` counting **both** in-service branches and
closed links as connections, the electrical view.

`_active_ac_island_components` deliberately walks `branchVec` only, because
the solver runs on a net whose link clusters are already contracted. On a raw
imported net that is misleading: parts joined by a closed switch appear as
separate islands (a CGMES delivery with retained switches can show several
"islands" that are one electrical island). Use this helper whenever islands
are judged on a net that has not been link-merged: diagnostics, and the
importer's slack decisions.
"""
function electricalIslandComponents(net::Net)::Vector{Vector{Int}}
  n = length(net.nodeVec)
  parent = collect(1:n)
  find_root(i::Int) = begin
    while parent[i] != i
      parent[i] = parent[parent[i]]
      i = parent[i]
    end
    i
  end
  # Same union-find as _active_ac_island_components, but the bounds and
  # Isolated guards sit inside union_set: this variant is fed from two vectors
  # (branches and links), so filtering once here beats duplicating it twice.
  function union_set(a::Int, b::Int)
    (1 <= a <= n && 1 <= b <= n) || return
    getNodeType(net.nodeVec[a]) == Isolated && return
    getNodeType(net.nodeVec[b]) == Isolated && return
    ra = find_root(a)
    rb = find_root(b)
    ra == rb && return
    ra < rb ? (parent[rb] = ra) : (parent[ra] = rb)
  end
  for br in net.branchVec
    br.status == 1 && union_set(Int(br.fromBus), Int(br.toBus))
  end
  # The one line that separates this from the branch-only view: a closed link
  # (busbar coupler, retained CGMES switch) is a galvanic connection, so its
  # two buses are electrically one node.
  for l in net.linkVec
    l.status == 1 && union_set(Int(l.fromBus), Int(l.toBus))
  end
  groups = Dict{Int,Vector{Int}}()
  for bus = 1:n
    getNodeType(net.nodeVec[bus]) == Isolated && continue
    push!(get!(groups, find_root(bus), Int[]), bus)
  end
  return sort!(collect(values(groups)); by = xs -> minimum(xs))
end

# Station of a bus: the representative of its closed-link contraction
# cluster (a bus without links is its own station), and the member buses per
# station. Shared by the state-estimation topology checks (findings and the
# stage-2 clustering aggregate over stations, not raw buses) and the
# correlated contingency events (a busbar section is a bus, a station its
# cluster).
function _station_map(net::Net)
  reps = _active_link_representative_map(net)
  members = Dict{Int,Vector{Int}}()
  for b in eachindex(reps)
    push!(get!(members, reps[b], Int[]), b)
  end
  return reps, members
end

"""Bus index → electrical island number (see [`electricalIslandComponents`](@ref))."""
function electricalIslandOfBus(net::Net)::Dict{Int,Int}
  out = Dict{Int,Int}()
  for (i, comp) in enumerate(electricalIslandComponents(net))
    for b in comp
      out[b] = i
    end
  end
  return out
end

# The islands the power flow solves on a net that is not link-merged. The
# branch-only isolation marking types a bus Isolated that hangs on the
# network through closed switches alone, and electricalIslandComponents
# splits the network at such a bus. The solver does not: _merged_pf_net
# contracts every closed-link group onto one node, through that bus as well,
# and refreshBusTypesFromProsumers! types the merged node from the units of
# all members. The same calls build the partition here. Returns
# `(islands, held, refs)`, per island: the raw bus indices of all members of
# its merged nodes (switch-only buses included), sorted; whether a merged
# node is Slack or PV; the members of its Slack nodes. Used by the CGMES
# importer (island slacks, machine controls, the EnergySource notice), the
# SV comparison and QSTS (frozen buses, start values, angle alignment).
function _power_flow_islands(net::Net)
  wnet, reps, merged = _merged_pf_net(net; readonly = true)
  # without a closed link wnet is the net itself: its types are those of
  # the caller, and the call must not alter them
  merged && refreshBusTypesFromProsumers!(wnet)
  members = Dict{Int,Vector{Int}}()
  for b in eachindex(reps)
    push!(get!(Vector{Int}, members, reps[b]), b)
  end
  comps = _active_ac_island_components(wnet)
  # append! keeps the concatenation linear; reduce(vcat, ...) over a
  # generator copies the growing vector at every step (RealGrid: 90 ms)
  gather(roots) = (out = Int[]; foreach(r -> append!(out, members[r]), roots); out)
  islands = [sort!(gather(comp)) for comp in comps]
  held = [any(r -> wnet.nodeVec[r]._nodeType in (Slack, PV), comp) for comp in comps]
  refs = [sort!(gather(r for r in comp if wnet.nodeVec[r]._nodeType == Slack)) for comp in comps]
  return islands, held, refs
end

# Bus index -> island number of _power_flow_islands.
function _power_flow_island_of_bus(net::Net)::Dict{Int,Int}
  out = Dict{Int,Int}()
  for (i, comp) in enumerate(first(_power_flow_islands(net))), b in comp
    out[b] = i
  end
  return out
end

# MATPOWER DC lines are not part of the Ybus -- they are modelled as a fixed
# injection at each of their two terminals. That is precisely why they can
# leave the AC network split into islands while the case still looks connected
# to a user. Group those injections per bus so the island report can show how
# much power enters or leaves an island through DC.
function _dcline_terminal_rows_by_bus(net::Net)
  by_bus = Dict{Int,Vector{NamedTuple}}()
  # MATPOWER metadata refers to original case bus numbers, not our indices.
  bus_by_orig = Dict(orig => bus for (bus, orig) in net.busOrigIdxDict)
  for row in net.matpowerDclineMetadata
    fb = get(bus_by_orig, Int(row.from_bus), 0)
    tb = get(bus_by_orig, Int(row.to_bus), 0)
    # Sign convention: pf_mw is the power *leaving* the from-terminal, so from
    # the bus's perspective it is a negative injection. The to-terminal uses
    # effective_pt_mw, i.e. pf minus the line losses.
    fb > 0 && push!(get!(by_bus, fb, NamedTuple[]), merge(row, (terminal = :from, p_mw = -Float64(row.pf_mw), q_mvar = Float64(row.qf_mvar))))
    tb > 0 && push!(get!(by_bus, tb, NamedTuple[]), merge(row, (terminal = :to, p_mw = Float64(row.effective_pt_mw), q_mvar = Float64(row.qt_mvar))))
  end
  return by_bus
end

# The reference choice of an island without one: among the units that pass
# `eligible`, the one with the largest _reference_choice_key (stated
# reference priority first, CGMES semantics, then reference_candidate_rank).
# A static var compensator ranks below every other unit, whatever its
# priority: it can hold a PV bus but not the island's active-power balance.
# Equal keys go to the smallest bus index, so the choice is deterministic.
# Returns (bus, reason) with the reason as the island report states it, or
# (0, "") when no unit is eligible.
function _island_reference_choice(eligible, units)
  best = nothing
  best_key = nothing
  for ps in units
    eligible(ps) || continue
    key = (ps.comp.cTyp != StaticVarCompensator, _reference_choice_key(ps)..., -Int(ps.comp.cFrom_bus))
    if best_key === nothing || key > best_key
      best = ps
      best_key = key
    end
  end
  best === nothing && return (0, "")
  why = best.referencePriority > 0 ? "reference priority $(best.referencePriority)" : "strongest unit without reference priority"
  return (Int(best.comp.cFrom_bus), why)
end

"""
    detect_ac_islands(net; promote_generators = false) -> NamedTuple

Build the per-island report the solver, the diagnostics writer and the CSV
artifact all share. Purely descriptive -- it decides nothing, it only records
what each island contains and which reference it *would* get
(`chosen_ref_bus`, `status`, and in `note` the reason):

- an island with a Slack bus keeps it (`has_ref`);
- otherwise the bus of its best voltage-controlled unit (`promote_pv_ref`);
- otherwise, with `promote_generators` (the solver always passes it), the bus
  of its best generating unit (`promote_generator_ref`); a static var
  compensator is never chosen here;
- otherwise none (`missing_ref`, the run is rejected).

"Best" is the stated reference priority first (`ProSumer.referencePriority`,
CGMES semantics: the smallest positive value wins, 0 states none), then
[`reference_candidate_rank`](@ref); equal keys go to the smallest bus index.
"""
function detect_ac_islands(net::Net; promote_generators::Bool = false)
  # Bus types are derived from prosumers, and the caller may have edited the
  # net (merges, de-energization) since they were last computed. Refresh first,
  # otherwise refs/pvs below are read from stale types.
  refreshBusTypesFromProsumers!(net)
  components = _active_ac_island_components(net)
  terminal_by_bus = _dcline_terminal_rows_by_bus(net)
  rows = NamedTuple[]
  bus_to_island = Dict{Int,Int}()
  for (island_id, buses) in enumerate(components)
    busset = Set(buses)
    for bus in buses
      bus_to_island[bus] = island_id
    end
    # a one-sided open branch (r0.9.10) belongs to the island of its CLOSED
    # bus: its Schur stamp must travel with that island's subnet although
    # the open-side bus is isolated or lives elsewhere
    branches = [
      i for (i, br) in enumerate(net.branchVec) if begin
        st = branch_terminal_state(br)
        if st == :closed
          Int(br.fromBus) in busset && Int(br.toBus) in busset
        elseif st == :open_to
          Int(br.fromBus) in busset
        elseif st == :open_from
          Int(br.toBus) in busset
        else
          false
        end
      end
    ]
    prosumers = [ps for ps in net.prosumpsVec if Int(ps.comp.cFrom_bus) in busset]
    generators = [ps for ps in prosumers if isGenerator(ps)]
    loads = [ps for ps in prosumers if !isGenerator(ps)]
    refs = [bus for bus in buses if getNodeType(net.nodeVec[bus]) == Slack]
    pvs = [bus for bus in buses if getNodeType(net.nodeVec[bus]) == PV]
    dc_terms = reduce(vcat, [get(terminal_by_bus, bus, NamedTuple[]) for bus in buses]; init = NamedTuple[])
    total_load_p = sum(something(net.nodeVec[bus]._pƩLoad, 0.0) for bus in buses)
    total_load_q = sum(something(net.nodeVec[bus]._qƩLoad, 0.0) for bus in buses)
    total_gen_p = sum(something(net.nodeVec[bus]._pƩGen, 0.0) for bus in buses)
    total_gen_q = sum(something(net.nodeVec[bus]._qƩGen, 0.0) for bus in buses)
    total_dc_p = sum((Float64(t.p_mw) for t in dc_terms); init = 0.0)
    total_dc_q = sum((Float64(t.q_mvar) for t in dc_terms); init = 0.0)
    # Reference selection: an existing Slack wins (`minimum` keeps a second,
    # invalid one deterministic for _validate_single_reference_per_island!).
    # Otherwise the island borrows the bus of its best voltage-controlled
    # unit as angle reference (status promote_pv_ref), and failing that, with
    # promote_generators (the auto_slack of the solve), the bus of its best
    # generating unit (promote_generator_ref). "Best" is one order for both:
    # the stated reference priority first, then reference_candidate_rank
    # (_island_reference_choice). Before 0.30.2 the PV step took the smallest
    # PV bus index. chosen == 0 encodes "no candidate"; without one
    # _validate_island_references! rejects the run.
    chosen = 0
    status = "missing_ref"
    note = "no REF/Slack or PV bus available"
    if !isempty(refs)
      chosen = minimum(refs)
      status = "has_ref"
      note = ""
    elseif !isempty(pvs)
      pvset = Set(pvs)
      # the units that make a bus PV: refreshBusTypesFromProsumers! types a
      # bus PV exactly when a regulating generator sits on it, so this set
      # is never empty here
      chosen, why = _island_reference_choice(ps -> Int(ps.comp.cFrom_bus) in pvset && isRegulating(ps), generators)
      status = "promote_pv_ref"
      note = "matpower_like will promote PV bus $(chosen) as island angle reference ($(why))"
    end
    # The island lost its reference and carries no voltage-controlled unit,
    # but it carries generation: with promote_generators its best unit takes
    # over. A static var compensator carries no active power and is never a
    # candidate here.
    if chosen == 0 && promote_generators
      chosen, why = _island_reference_choice(ps -> ps.comp.cTyp != StaticVarCompensator, generators)
      if chosen != 0
        status = "promote_generator_ref"
        note = "auto_slack will promote the generating unit at bus $(chosen) as island reference ($(why))"
      end
    end
    push!(rows, (
      island_id = island_id,
      buses = buses,
      branches = branches,
      n_bus = length(buses),
      n_branch = length(branches),
      n_pq = count(bus -> getNodeType(net.nodeVec[bus]) == PQ, buses),
      n_pv = length(pvs),
      n_ref = length(refs),
      n_generator = length(generators),
      n_load = length(loads),
      dc_terminal_count = length(dc_terms),
      dc_terminal_buses = [t.terminal === :from ? Int(t.from_bus) : Int(t.to_bus) for t in dc_terms],
      total_load_p_mw = total_load_p,
      total_gen_p_mw = total_gen_p,
      total_dcline_p_mw = total_dc_p,
      total_load_q_mvar = total_load_q,
      total_gen_q_mvar = total_gen_q,
      total_dcline_q_mvar = total_dc_q,
      imbalance_p_mw = total_gen_p - total_load_p,
      has_ref = !isempty(refs),
      chosen_ref_bus = chosen,
      status = status,
      note = note,
    ))
  end
  return (rows = rows, bus_to_island = bus_to_island, terminal_by_bus = terminal_by_bus)
end

function write_ac_island_report(path::AbstractString, report; format = result_csv_format())
  rows = report.rows
  cols = (:island_id, :n_bus, :n_branch, :n_pq, :n_pv, :n_ref, :n_generator, :n_load, :dc_terminal_count, :dc_terminal_buses, :total_load_p_mw, :total_gen_p_mw, :total_dcline_p_mw, :total_load_q_mvar, :total_gen_q_mvar, :total_dcline_q_mvar, :imbalance_p_mw, :has_ref, :chosen_ref_bus, :status, :note)
  _write_namedtuple_csv(path, rows, cols; format = format)
  return path
end

# The block is assembled first and written with ONE print: parallel N-1
# workers call this per case, and line-wise printing interleaved their
# blocks line by line in the log (seen on sp_case188).
function _print_ac_island_summary(report)
  io = IOBuffer()
  println(io, "AC island detection:")
  println(io, "  islands: ", length(report.rows))
  for row in report.rows
    println(io, "  island ", row.island_id, ": buses=", row.n_bus, ", branches=", row.n_branch, ", ref=", row.chosen_ref_bus == 0 ? "none" : row.chosen_ref_bus, ", status=", row.status)
  end
  print(String(take!(io)))
  return nothing
end

# Fail fast and for ALL bad islands at once: an island without any angle
# reference has an underdetermined system, and finding that out one island at a
# time is needlessly slow for the user.
function _validate_island_references!(report)
  bad = [row for row in report.rows if row.chosen_ref_bus == 0]
  isempty(bad) && return
  ids = join(getfield.(bad, :island_id), ", ")
  error("AC island reference validation failed: island(s) $(ids) have no REF/Slack bus and no PV/voltage-controlled generator available for matpower_like reference selection. An island without any generating unit cannot be solved on its own.")
end

"""
One synchronous island carries exactly ONE angle reference. Two references
in one island (typically two formerly asynchronous areas that got tied by a
new AC branch while each kept its Slack, or a grid-forming HVDC converter
whose island was synchronously tied) leave the angles overdetermined; the
mismatch assembly would abort later with the generic unsupported-bus-type
error. This shared validation fails early with an actionable message
naming the island and its reference buses. Runs on the (link-merged) net
of both solver paths, single- and multi-island, using the already-computed
island report.
"""
function _validate_single_reference_per_island!(net::Net, report)
  bad = [row for row in report.rows if row.n_ref > 1]
  isempty(bad) && return nothing
  # user-facing bus names (busDict), not the internal component names: the
  # message must name the buses the user modelled (error path only)
  name_by_idx = bus_name_by_idx(net)
  parts = String[]
  for row in bad
    refs = [bus for bus in row.buses if getNodeType(net.nodeVec[bus]) == Slack]
    names = join((get(name_by_idx, b, _bus_display_name(net, b)) for b in refs), ", ")
    push!(parts, "AC island $(row.island_id) has $(length(refs)) angle references ($(names)).")
  end
  error(
    join(parts, " ") *
    " One synchronous island can carry exactly one reference. Demote the others to PV (an ExternalNetworkInjection without referencePri, or a voltage-regulated generator), or remove the AC tie if the areas are meant to be asynchronous. For an HVDC link in mode = :island_feed the grid-forming converter cannot stay the reference once its island is synchronously tied.",
  )
end

# Net prosumer indices of the units of one island, in the order the island
# net holds them (_prepare_island_net copies them in this order). Maps the
# unit indices of an island solve back, e.g. the distributed-slack
# participation table.
_island_prosumer_indices(net::Net, busset) = [k for (k, ps) in enumerate(net.prosumpsVec) if Int(ps.comp.cFrom_bus) in busset]

# The copy of `net` that _prepare_island_net starts from when it cuts many
# islands of one unchanged net: every container it replaces wholesale is
# left empty, the rest is a deep copy, so `deepcopy(base)` per island gives
# the same island net as `deepcopy(net)` at a fraction of the cost. The base
# is valid only while `net` is not changed; build it again after a change.
# `unread`: further fields the caller's island runs never read, left empty
# as well (the state estimation passes its rows explicitly and never reads
# the line catalogue, see _se_island_base).
function _island_net_base(net::Net; unread::Tuple = ())::Net
  replaced = (unread..., :_sv_vm_pu, :slackVec, :nodeVec, :branchVec, :prosumpsVec, :shuntVec, :busDict, :busOrigIdxDict, :busOriginalNameDict, :shuntDict, :isoNodes, :qLimitLog, :qmin_pu, :qmax_pu, :qLimitInitialPVRows, :qLimitEvents, :hvdcLinks, :_marked_iso)
  shell = Net(name = net.name, baseMVA = net.baseMVA)
  for f in fieldnames(Net)
    v = getfield(net, f)
    setfield!(shell, f, f in replaced ? empty(v) : v)
  end
  return deepcopy(shell)
end

"""
Cut one island out of `net` as a standalone `Net` that the solver can run on
unchanged. Every bus index is renumbered to 1..n_island, so all index-carrying
containers have to be rebuilt consistently -- missing one of them yields a net
that looks fine and solves the wrong topology.
"""
function _prepare_island_net(net::Net, row; base::Union{Nothing,Net} = nothing)
  # Start from a full copy to inherit scalar settings (baseMVA, tolerances,
  # flags); every index-bearing vector below is then replaced wholesale.
  # A caller that cuts many islands of one unchanged net passes `base`
  # (_island_net_base): the same copy without the replaced containers, so
  # each island copies its own part only, not the whole net again.
  inet = base === nothing ? deepcopy(net) : deepcopy(base)
  # old (net-wide) bus index -> new (island-local) bus index
  busmap = Dict(old => new for (new, old) in enumerate(row.buses))
  busset = Set(row.buses)
  inet.nodeVec = [deepcopy(net.nodeVec[old]) for old in row.buses]
  # The name/index dictionaries were copied from the full net and are now
  # wrong in both directions -- rebuild them from scratch.
  empty!(inet.busDict)
  empty!(inet.busOrigIdxDict)
  empty!(inet.busOriginalNameDict)
  # The names of busDict, not those of the components: a case file can name
  # both differently, and options that address a bus by name (the clamps of
  # the warm active set, the weights of the distributed slack) use busDict.
  same_name(old) = get(net.busDict, getCompName(net.nodeVec[old].comp), 0) == old
  name_of = all(same_name, row.buses) ? nothing : bus_name_by_idx(net)
  for (new, old) in enumerate(row.buses)
    node = inet.nodeVec[new]
    node.busIdx = new
    inet.busDict[name_of === nothing ? getCompName(node.comp) : get(name_of, old, getCompName(node.comp))] = new
    inet.busOrigIdxDict[new] = get(net.busOrigIdxDict, old, old)
    if haskey(net.busOriginalNameDict, old)
      inet.busOriginalNameDict[new] = net.busOriginalNameDict[old]
    end
  end
  # row.branches already holds only in-service branches with both ends inside
  # the island, so no further filtering is needed here. The component objects
  # carry their own bus references and must be updated alongside the branch.
  inet.branchVec = [deepcopy(net.branchVec[i]) for i in row.branches]
  for (newidx, br) in enumerate(inet.branchVec)
    br.branchIdx = newidx
    # a one-sided open branch carries an open-side bus that is NOT part of
    # this island (isolated or elsewhere); remap it onto the closed bus.
    # This is safe because no consumer reads the open-side index of a
    # partial branch (createYBUS stamps only the closed diagonal, the flow
    # and loss paths read the closed side, see branch_terminal_state).
    st = branch_terminal_state(br)
    if st == :open_to
      br.fromBus = busmap[Int(br.fromBus)]
      br.toBus = get(busmap, Int(br.toBus), Int(br.fromBus))
    elseif st == :open_from
      br.toBus = busmap[Int(br.toBus)]
      br.fromBus = get(busmap, Int(br.fromBus), Int(br.toBus))
    else
      br.fromBus = busmap[Int(br.fromBus)]
      br.toBus = busmap[Int(br.toBus)]
    end
    hasproperty(br.comp, :cFrom_bus) && (br.comp.cFrom_bus = Int(br.fromBus))
    hasproperty(br.comp, :cTo_bus) && (br.comp.cTo_bus = Int(br.toBus))
  end
  # The HVDC link records carry net-wide bus/prosumer indices that are
  # meaningless after the renumbering, and nothing inside an island solve
  # consumes them (the result layer reads them on the parent net only).
  empty!(inet.hvdcLinks)
  # Prosumers and shunts are bus-local, so island membership follows from their
  # bus alone. cTo_bus is set to the same bus: for a bus-local element both
  # terminals are the same node.
  inet.prosumpsVec = [deepcopy(net.prosumpsVec[k]) for k in _island_prosumer_indices(net, busset)]
  for ps in inet.prosumpsVec
    newbus = busmap[Int(ps.comp.cFrom_bus)]
    ps.comp.cFrom_bus = newbus
    ps.comp.cTo_bus = newbus
  end
  inet.shuntVec = [deepcopy(sh) for sh in net.shuntVec if Int(sh.busIdx) in busset]
  for sh in inet.shuntVec
    sh.busIdx = busmap[Int(sh.busIdx)]
    hasproperty(sh.comp, :cFrom_bus) && (sh.comp.cFrom_bus = sh.busIdx)
    hasproperty(sh.comp, :cTo_bus) && (sh.comp.cTo_bus = sh.busIdx)
  end
  # bus -> position in shuntVec, keyed by the island's own bus numbers: the
  # copied dictionary carried the net-wide keys and positions, so a lookup
  # by island bus found no shunt, or the shunt of another island (the state
  # estimator's shunt measurements read it)
  empty!(inet.shuntDict)
  for (k, sh) in enumerate(inet.shuntVec)
    inet.shuntDict[Int(sh.busIdx)] = k
  end
  # Per-bus reactive limits in the island's numbering. The copied vectors
  # were indexed by the net-wide bus numbers, and getQLimits_pu only rebuilds
  # empty vectors: the rectangular solver read the limits of buses 1..n of
  # the WHOLE net, the APSLF model dropped them for the length mismatch.
  inet.qmin_pu, inet.qmax_pu = _island_q_limits(net, row.buses)
  # the imported bus voltages are keyed by bus index as well: in the
  # island's numbering, or the restore of the state estimation read the
  # stored voltage of another bus for a bus of a second network island
  inet._sv_vm_pu = Dict{Int,Float64}(busmap[b] => v for (b, v) in net._sv_vm_pu if b in busset)
  # The Q-limit records (event log, events by bus, pre-solve PV rows) carry
  # net-wide bus numbers: an island starts with empty ones, its own solve
  # fills them, and _sync_island_solution! maps the events back.
  inet.qLimitLog = Any[]
  empty!(inet.qLimitEvents)
  empty!(inet.qLimitInitialPVRows)
  # Only slacks of *this* island survive, renumbered. Slacks of other islands
  # are dropped, not moved.
  inet.slackVec = [busmap[b] for b in net.slackVec if b in busset]
  # Isolated buses were filtered out when the components were built, so the
  # island net starts without any; the marking record holds net-wide bus
  # numbers and goes with them.
  empty!(inet.isoNodes)
  empty!(inet._marked_iso)

  # MATPOWER-like reference promotion: an island that brought no Slack of its
  # own gets one PV bus turned into the angle reference. detect_ac_islands has
  # already picked the bus; here it is actually applied.
  if row.n_ref == 0 && row.chosen_ref_bus > 0
    chosen = busmap[row.chosen_ref_bus]
    inet.nodeVec[chosen]._nodeType = Slack
    push!(inet.slackVec, chosen)
    # Bus typing is re-derived from prosumers downstream, so the node type
    # alone would not survive: mark the regulating generator at that bus as the
    # reference too. First match wins -- one reference per bus is enough.
    marked = false
    for ps in inet.prosumpsVec
      if Int(ps.comp.cFrom_bus) == chosen && isGenerator(ps) && isRegulating(ps)
        ps.referencePri = chosen
        marked = true
        break
      end
    end
    # a promoted unit without voltage control (status promote_generator_ref):
    # the strongest generating unit at the bus becomes the reference, and
    # the bus holds its start voltage, 1.0 pu where it has none
    if !marked
      best = nothing
      for ps in inet.prosumpsVec
        (Int(ps.comp.cFrom_bus) == chosen && isGenerator(ps) && ps.comp.cTyp != StaticVarCompensator) || continue
        (best === nothing || _reference_rank(ps) > _reference_rank(best)) && (best = ps)
      end
      if best !== nothing
        best.referencePri = chosen
        node = inet.nodeVec[chosen]
        (node._vm_pu === nothing || node._vm_pu <= 0.0) && setVmVa!(node = node, vm_pu = (best.vm_pu !== nothing && best.vm_pu > 0.0) ? Float64(best.vm_pu) : 1.0, va_deg = 0.0)
      end
    end
  end
  return inet
end

# The per-bus reactive limits of `buses` (net-wide numbers, in island order)
# as island vectors. Empty limits stay empty: the island then builds its own
# from its prosumers, the per-bus sums the full net would build. Built limits
# must cover every bus of the net; any other length is an error, not a
# reason to drop or pad them (that is how island runs used the limits of the
# wrong buses).
function _island_q_limits(net::Net, buses::AbstractVector{Int})::Tuple{Vector{Float64},Vector{Float64}}
  (isempty(net.qmin_pu) && isempty(net.qmax_pu)) && return (Float64[], Float64[])
  nbus = length(net.nodeVec)
  if length(net.qmin_pu) != nbus || length(net.qmax_pu) != nbus
    throw(DimensionMismatch("AC island split: the per-bus Q limits of the net have $(length(net.qmin_pu)) (qmin_pu) and $(length(net.qmax_pu)) (qmax_pu) entries for $(nbus) buses; rebuild them with buildQLimits!(net) after changing buses or prosumers."))
  end
  return net.qmin_pu[buses], net.qmax_pu[buses]
end

# Island-local positions of the net-wide bus positions in `buses` that lie in
# the island `row` (bus lists such as power_flow.qlimits.lock_pv_to_pq_buses,
# which name internal positions of the whole net); the others are dropped.
function _island_local_buses(row, buses::AbstractVector{<:Integer})::Vector{Int}
  isempty(buses) && return Int[]
  local_of = Dict(old => new for (new, old) in enumerate(row.buses))
  return Int[local_of[Int(b)] for b in buses if haskey(local_of, Int(b))]
end

# The explicit weights of the distributed slack for one island net, keyed by
# bus name. A key is resolved on the undivided net: read against the island
# net, a bus index would hit the bus with that number in the island.
function _island_dslack_weights(net::Net, inet::Net, row, weights::AbstractDict{String,Float64})::Dict{String,Float64}
  isempty(weights) && return Dict{String,Float64}()
  by_bus = _dslack_weights_by_bus(net, weights)
  return Dict{String,Float64}(name => by_bus[row.buses[new]] for (name, new) in inet.busDict if haskey(by_bus, row.buses[new]))
end

# Write one island's solution back into the full net. The inverse of the
# renumbering done in _prepare_island_net: row.buses/row.branches map the
# island-local position back to the net-wide index. Only results are copied --
# the island net's topology is discarded.
#
# Note the angles are NOT shifted to a common reference: each island has its
# own angle reference and its angles are only meaningful within that island.
function _sync_island_solution!(net::Net, inet::Net, row)
  for (new, bus) in enumerate(row.buses)
    net.nodeVec[bus]._vm_pu = inet.nodeVec[new]._vm_pu
    net.nodeVec[bus]._va_deg = inet.nodeVec[new]._va_deg
    # solver-written bus power outcomes (slack P/Q, PV Q) travel with the
    # voltages, so multi-island runs fill the classical result tables the
    # same way single-island runs do (empty slack Pg/Qg columns otherwise)
    net.nodeVec[bus]._pƩGen = inet.nodeVec[new]._pƩGen
    net.nodeVec[bus]._qƩGen = inet.nodeVec[new]._qƩGen
  end
  for (new, bridx) in enumerate(row.branches)
    net.branchVec[bridx].fBranchFlow = inet.branchVec[new].fBranchFlow
    net.branchVec[bridx].tBranchFlow = inet.branchVec[new].tBranchFlow
    net.branchVec[bridx].pLosses = inet.branchVec[new].pLosses
    net.branchVec[bridx].qLosses = inet.branchVec[new].qLosses
  end
  # the island's Q-limit records (island bus numbers) go to the net in its
  # numbering, so result tables, the Q-V check and the switching counts see
  # them as in a single-island run. The log and the per-bus events are
  # copied separately: a machine released back to PV leaves the events but
  # stays in the log, so replaying the log would clamp it again.
  for ev in inet.qLimitLog
    push!(net.qLimitLog, QLimitEvent(iter = ev.iter, bus = row.buses[ev.bus], side = ev.side, kind = ev.kind))
  end
  for (bus, side) in inet.qLimitEvents
    net.qLimitEvents[row.buses[bus]] = side
  end
end

# The Q-limit outcome of one rectangular island solve, handed to the net:
# the bus types the solve set (PV to PQ at a reached limit, a new reference
# under the classic modes) and the scheduled Q the classic modes clamp on
# the unit (rectangular_qlimit_outer_loop.jl). Without it a clamped bus of
# an island-wise run stayed PV on the net and the report took the node Q of
# the base solve: two_islands_prio under classic_simultaneous with a
# -5 .. 5 MVAr band at Brunntal_110 and Kesselau_110 reported 9.645 and
# -30.325 MVAr for the two machines clamped at +5 and -5 MVAr. The
# reference an island without one promotes (_prepare_island_net) belongs to
# the island solve, not to the net: that bus keeps the type of the net
# while it stays the reference, and takes PQ when a classic mode clamped it
# and moved the reference on (Fennwiese_110 of the same run, clamped at its
# Qmax of 30 MVAr, was reported with the 41.80 MVAr of the base solve). Called
# by the rectangular island path only; the DC path (no Q limits) and the
# APSLF path, which share _sync_island_solution!, are left as they are.
function _sync_island_qlimit_outcome!(net::Net, inet::Net, row)
  # the island units in the order _prepare_island_net copied them
  for (k, ips) in zip(_island_prosumer_indices(net, Set(row.buses)), inet.prosumpsVec)
    ps = net.prosumpsVec[k]
    ps.qVal == ips.qVal || (ps.qVal = ips.qVal)
  end
  promoted = row.n_ref == 0 ? row.chosen_ref_bus : 0
  for (new, bus) in enumerate(row.buses)
    t = getNodeType(inet.nodeVec[new])
    bus == promoted && t == Slack && continue
    t in (Slack, PV, PQ) && (net.nodeVec[bus]._nodeType = t)
  end
  return nothing
end
