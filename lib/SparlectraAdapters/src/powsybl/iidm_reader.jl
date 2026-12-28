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

# file: lib/SparlectraAdapters/src/powsybl/iidm_reader.jl
# purpose: read an IIDM XML file (.xiidm, .xml) into the same PowsyblTables
#          that pypowsybl's getters deliver, in plain Julia: no Python, no
#          bundle. The reader resolves what pypowsybl resolves before it
#          hands out tables: the bus-breaker and bus views of a node-breaker
#          substation (union of nodes through internal connections and
#          closed switches; retained switches stay in the bus-breaker view),
#          the connected and synchronous components, the current tap step of
#          every transformer (rho, alpha and the step corrections of r, x, g,
#          b), the reactive limits at the active setpoint, and the
#          operational limits per side and group. Column names, types and
#          defaults follow POWSYBL_SCHEMA, so build_net_from_powsybl and
#          every bundle test apply unchanged. The state columns (p, q, i,
#          v_mag, v_angle) carry the state written in the file; the
#          reference bundles of the test suite carry OpenLoadFlow's solution
#          instead.
#          The passes: scan the text (iidm_xml.jl), collect terminals and
#          elements into flat vectors, resolve topology and components on
#          integer indexes, write the rows into typed columns.

"""
    read_iidm_tables(path; case = "") -> PowsyblTables

Read an IIDM XML file into PowSyBl tables without Python. `case` names the
network in the manifest (default: the file name without extension). Every
schema version from 1.0 to 1.19 is read; the voltage regulation in both
forms, as attributes of the element up to 1.17 and as its
`voltageRegulation` child from 1.18, and the tie lines in both forms, with
their two halves inline before 1.10 and as two paired boundary lines since.
Subnetworks are read as part of the network. The generation of a boundary
line is subtracted from its `p0` and `q0`. Of the extensions the generator
short-circuit data (`generatorShortCircuit`) and the voltage regulation of
a battery (`voltageRegulation`) are read, and the slack bus of a voltage
level (`slackTerminal`).

Equipment the reader does not know (the detailed DC model, for example) is
left out; the manifest entry `reader_notes` names it with its number, and
the import report repeats it. The same holds for the load models of a load
and for an HVDC link whose power follows the angle difference: both are read
as constant power.

Fails with an `ArgumentError` naming the construct on a compressed file
(`.bz2`, `.gz`; unpack it first), on a file that is not well-formed XML or
not an IIDM network, on a schema version above 1.19 (the message names
the version and the export option for an older one), on a namespace without
a version, and on an attribute that should be a number and is none.
"""
function read_iidm_tables(path::AbstractString; case::AbstractString = "")::PowsyblTables
  file = basename(String(path))
  lowered = lowercase(String(path))
  (endswith(lowered, ".bz2") || endswith(lowered, ".gz")) && throw(ArgumentError("IIDM file $(file) is compressed: unpack it (bzip2 -d / gzip -d) before the import"))
  isfile(path) || throw(ArgumentError("IIDM file $(String(path)) does not exist"))
  doc = _iidm_read_xml(String(path))
  doc.el_name[1] == key"network" || throw(ArgumentError("IIDM file $(file): root element is <$(doc.names[doc.el_name[1]])>, not <network>"))
  version = _iidm_version(doc)
  isempty(version) && throw(ArgumentError("IIDM file $(file) names no schema version in its namespace (http://www.powsybl.org/schema/iidm/1_<n>)"))
  number = _iidm_version_number(version)
  newest = join(_IIDM_NEWEST_VERSION, ".")
  number > _IIDM_NEWEST_VERSION && throw(ArgumentError("IIDM file $(file) has schema version $(replace(version, "_" => ".")), the reader supports versions up to $(newest): export the network with iidm.export.xml.version = $(newest) or older"))
  net = _IidmNetwork(doc, String(path), isempty(case) ? _iidm_case_name(String(path)) : String(case), version, number)
  _iidm_collect!(net)
  _iidm_resolve_topology!(net)
  _iidm_resolve_components!(net)
  return _iidm_build_tables(net)
end

_iidm_case_name(path::String) = (b = basename(path); replace(replace(b, r"(?i)\.xiidm$" => ""), r"(?i)\.xml$" => ""))

function _iidm_version(doc::_IidmDoc)::String
  for uri in doc.namespaces
    # a network without complete set points has the schema iidm/equipment/1_x
    m = match(r"schema/iidm/(?:equipment/)?([0-9]+_[0-9]+)$", uri)
    m === nothing || return String(m.captures[1])
  end
  return ""
end

# The newest schema version the reader is checked against. A newer file is
# refused: a change of the model the reader does not know (as 1.18 moved the
# voltage regulation into a child element) would otherwise give a network
# without that data and no message.
const _IIDM_NEWEST_VERSION = (1, 19)

# "1_17" as (1, 17).
function _iidm_version_number(version::String)::Tuple{Int,Int}
  major, minor = split(version, '_')
  return (parse(Int, major), parse(Int, minor))
end

# --- the collected network ------------------------------------------------------

const _IIDM_SIDES = ("ONE", "TWO", "THREE")

# One equipment terminal: where it sits (voltage level, node or bus
# attributes) and what it is for the bus validity rule (:busbar, :branch,
# :feeder). The terminals of a branch follow each other in side order.
struct _IidmTerminal
  equipment::String
  side::Int                    # 0 for an injection, 1 to 3 for a branch
  kind::Symbol
  vl::Int
  node::Int                    # node-breaker node, -1 in a bus-breaker level
  bus_at::Int                  # attribute index of the configured bus, 0 when disconnected
  connectable_at::Int          # attribute index of the connectable bus, 0 when none
end

# A bus of the bus-breaker view or of the bus view.
struct _IidmBus
  id::String
  name::String
  vl::Int
  v::Float64
  angle::Float64
  p0::Float64                  # fictitious injection, load convention
  q0::Float64
end

struct _IidmVoltageLevel
  id::String
  substation::String
  element::Int
  topology::Int                # element of the topology child, 0 when none
  node_breaker::Bool
end

# An equipment element for the table pass: its element, its first terminal
# (0 for an element without one) and its kind.
struct _IidmEquipment
  kind::Symbol
  element::Int
  terminal::Int
end

mutable struct _IidmNetwork
  doc::_IidmDoc
  path::String
  case::String
  version::String
  number::Tuple{Int,Int}
  substations::Vector{Int}
  vls::Vector{_IidmVoltageLevel}
  vl_index::Dict{String,Int}
  vl_terminals::Vector{Vector{Int}}
  equipment::Vector{_IidmEquipment}
  terminals::Vector{_IidmTerminal}
  terminal_index::Dict{String,Int}  # equipment id to its first terminal, filled on the first lookup
  # resolved: buses of both views in voltage level order
  bb::Vector{_IidmBus}
  bb_range::Vector{UnitRange{Int}}  # buses of the bus-breaker view per voltage level
  bus_of_bb::Vector{Int}            # bus-breaker view bus to bus view bus, 0 when none
  buses::Vector{_IidmBus}
  bus_range::Vector{UnitRange{Int}}
  t_bb::Vector{Int}                 # terminal to bus-breaker view bus, 0 when none
  t_bus::Vector{Int}                # terminal to bus view bus, 0 when none
  t_connected::Vector{Bool}
  switch_ends::Dict{Int,Tuple{Int,Int}}  # retained node-breaker switch element to its two buses
  connected_component::Vector{Int}  # per bus view bus
  synchronous_component::Vector{Int}
  # extensions by the id of their owner
  generator_short_circuit::Dict{String,NTuple{3,Float64}}  # X''d, X'd, step-up transformer reactance in ohm
  battery_regulation::Dict{String,Int}                     # element of the voltageRegulation extension
  slack_terminals::Vector{Int}                             # elements of the slackTerminal extension
  unread::Dict{String,Int}                                 # element name to number of elements left out
  notes::Vector{String}
end

_IidmNetwork(doc, path, case, version, number) = _IidmNetwork(doc, path, case, version, number, Int[], _IidmVoltageLevel[], Dict{String,Int}(), Vector{Int}[], _IidmEquipment[], _IidmTerminal[], Dict{String,Int}(), _IidmBus[], UnitRange{Int}[], Int[], _IidmBus[], UnitRange{Int}[], Int[], Int[], Bool[], Dict{Int,Tuple{Int,Int}}(), Int[], Int[], Dict{String,NTuple{3,Float64}}(), Dict{String,Int}(), Int[], Dict{String,Int}(), String[])

_iidm_attrs(net::_IidmNetwork, element::Int) = _IidmAttrs(net.doc, element)
_iidm_children(net::_IidmNetwork, element::Int) = _IidmChildren(net.doc, element)

# From 1.18 the regulation of an element is a `voltageRegulation` child and
# its own set points are `localTargetV` and `localTargetQ`.
_iidm_regulation_child_model(net::_IidmNetwork)::Bool = net.number >= (1, 18)

# --- pass 1: collect ------------------------------------------------------------

# Kind and terminal role of an injection element, `nothing` for another one.
function _iidm_injection(name::Int32)::Union{Nothing,Tuple{Symbol,Symbol}}
  name == key"load" && return (:load, :feeder)
  name == key"generator" && return (:generator, :feeder)
  # "shunt" up to 1.15, "shuntCompensator" from 1.16
  (name == key"shunt" || name == key"shuntCompensator") && return (:shunt, :feeder)
  name == key"battery" && return (:battery, :feeder)
  name == key"staticVarCompensator" && return (:svc, :feeder)
  # "danglingLine" up to 1.15, "boundaryLine" from 1.16
  (name == key"danglingLine" || name == key"boundaryLine") && return (:dangling_line, :branch)
  name == key"vscConverterStation" && return (:vsc, :branch)
  name == key"lccConverterStation" && return (:lcc, :branch)
  name == key"ground" && return (:ground, :ground)
  return nothing
end

function _iidm_add_terminal!(net::_IidmNetwork, t::_IidmTerminal)::Int
  push!(net.terminals, t)
  k = length(net.terminals)
  push!(net.vl_terminals[t.vl], k)
  return k
end

# An element the reader leaves out. Properties and aliases describe other
# elements, areas and monitoring data do not change the network.
function _iidm_unread!(net::_IidmNetwork, name::Int32)
  name in (key"property", key"alias", key"extension", key"area", key"voltageAngleLimit", key"overloadManagementSystem") && return nothing
  s = net.doc.names[name]
  net.unread[s] = get(net.unread, s, 0) + 1
  return nothing
end

function _iidm_collect_voltage_level!(net::_IidmNetwork, element::Int, substation::String)
  a = _iidm_attrs(net, element)
  id = _iidm_str(a, key"id")
  # IIDM names the topology child after the kind; its absence is a level
  # without buses
  topology = 0
  for (n, ca, _) in _iidm_children(net, element)
    (n == key"busBreakerTopology" || n == key"nodeBreakerTopology") && (topology = ca.element)
  end
  push!(net.vls, _IidmVoltageLevel(id, substation, element, topology, _iidm_str(a, key"topologyKind") == "NODE_BREAKER"))
  v = length(net.vls)
  net.vl_index[id] = v
  push!(net.vl_terminals, Int[])
  if topology != 0
    for (n, ca, _) in _iidm_children(net, topology)
      n == key"busbarSection" && _iidm_add_terminal!(net, _IidmTerminal(_iidm_str(ca, key"id"), 0, :busbar, v, _iidm_int(ca, key"node", -1), 0, 0))
    end
  end
  for (n, ca, _) in _iidm_children(net, element)
    found = _iidm_injection(n)
    if found === nothing
      (n == key"busBreakerTopology" || n == key"nodeBreakerTopology") || _iidm_unread!(net, n)
      continue
    end
    kind, role = found
    t = _iidm_add_terminal!(net, _IidmTerminal(_iidm_str(ca, key"id"), 0, role, v, _iidm_int(ca, key"node", -1), _iidm_find(ca, key"bus"), _iidm_find(ca, key"connectableBus")))
    # a ground has no table; it counts for the bus validity of a node-breaker
    # level only
    kind === :ground || push!(net.equipment, _IidmEquipment(kind, ca.element, t))
  end
  return nothing
end

const _IIDM_TERMINAL_KEYS = (
  (vl = key"voltageLevelId1", node = key"node1", bus = key"bus1", connectable = key"connectableBus1"),
  (vl = key"voltageLevelId2", node = key"node2", bus = key"bus2", connectable = key"connectableBus2"),
  (vl = key"voltageLevelId3", node = key"node3", bus = key"bus3", connectable = key"connectableBus3"),
)

function _iidm_collect_branch!(net::_IidmNetwork, element::Int, kind::Symbol, nsides::Int)
  a = _iidm_attrs(net, element)
  id = _iidm_str(a, key"id")
  first_terminal = length(net.terminals) + 1
  for k in 1:nsides
    keys = _IIDM_TERMINAL_KEYS[k]
    vlid = _iidm_str(a, keys.vl)
    v = get(net.vl_index, vlid, 0)
    v == 0 && throw(ArgumentError("IIDM: $(id) side $(k) names voltage level $(repr(vlid)), which the file does not declare"))
    _iidm_add_terminal!(net, _IidmTerminal(id, k, :branch, v, _iidm_int(a, keys.node, -1), _iidm_find(a, keys.bus), _iidm_find(a, keys.connectable)))
  end
  push!(net.equipment, _IidmEquipment(kind, element, first_terminal))
  return nothing
end

# The elements of a network or of one of its subnetworks. The branches wait
# in `branches` until every voltage level is known.
function _iidm_collect_network!(net::_IidmNetwork, element::Int, branches::Vector{Tuple{Int32,Int}})
  for (n, a, children) in _iidm_children(net, element)
    if n == key"line" || n == key"tieLine" || n == key"hvdcLine" || n == key"twoWindingsTransformer" || n == key"threeWindingsTransformer"
      push!(branches, (n, a.element))
    elseif n == key"substation"
      push!(net.substations, a.element)
      id = _iidm_str(a, key"id")
      for (cn, ca, _) in children
        if cn == key"voltageLevel"
          _iidm_collect_voltage_level!(net, ca.element, id)
        elseif cn == key"twoWindingsTransformer" || cn == key"threeWindingsTransformer"
          push!(branches, (cn, ca.element))
        else
          _iidm_unread!(net, cn)
        end
      end
    elseif n == key"voltageLevel"
      # without a substation since 1.6
      _iidm_collect_voltage_level!(net, a.element, "")
    elseif n == key"network"
      _iidm_collect_network!(net, a.element, branches)
    elseif n == key"extension"
      # extensions sit at the end of the file, keyed by the id of the element
      # they extend
      for (cn, ca, _) in children
        if cn == key"generatorShortCircuit"
          net.generator_short_circuit[_iidm_str(a, key"id")] = (_iidm_float(ca, key"directSubtransX"), _iidm_float(ca, key"directTransX"), _iidm_float(ca, key"stepUpTransformerX"))
        elseif cn == key"voltageRegulation"
          net.battery_regulation[_iidm_str(a, key"id")] = ca.element
        elseif cn == key"slackTerminal"
          push!(net.slack_terminals, ca.element)
        elseif cn == key"hvdcAngleDroopActivePowerControl" && _iidm_bool(ca, key"enabled")
          push!(net.notes, "HVDC line $(_iidm_str(a, key"id")): its power follows the angle difference in the file (hvdcAngleDroopActivePowerControl), mapped as its fixed set point")
        end
      end
    else
      _iidm_unread!(net, n)
    end
  end
  return nothing
end

function _iidm_collect!(net::_IidmNetwork)
  branches = Tuple{Int32,Int}[]
  _iidm_collect_network!(net, 1, branches)
  for (n, element) in branches
    if n == key"line"
      _iidm_collect_branch!(net, element, :line, 2)
    elseif n == key"twoWindingsTransformer"
      _iidm_collect_branch!(net, element, :two_wt, 2)
    elseif n == key"threeWindingsTransformer"
      _iidm_collect_branch!(net, element, :three_wt, 3)
    elseif n == key"hvdcLine"
      push!(net.equipment, _IidmEquipment(:hvdc, element, 0))
    elseif haskey(_iidm_attrs(net, element), key"id_1")
      # before 1.10 a tie line carries its two halves inline
      _iidm_collect_branch!(net, element, :inline_tie_line, 2)
    else
      push!(net.equipment, _IidmEquipment(:tie_line, element, 0))
    end
  end
  return nothing
end

# --- pass 2: topology ------------------------------------------------------------

# Union-find on 1:n; the root of a group is its smallest member.
function _iidm_uf_find(parent::Vector{Int}, x::Int)::Int
  r = x
  while parent[r] != r
    r = parent[r]
  end
  while parent[x] != r
    parent[x], x = r, parent[x]
  end
  return r
end
function _iidm_uf_union!(parent::Vector{Int}, x::Int, y::Int)
  rx = _iidm_uf_find(parent, x)
  ry = _iidm_uf_find(parent, y)
  parent[max(rx, ry)] = min(rx, ry)
  return nothing
end

# The nodes of a `nodes` attribute ("0,3,4").
_iidm_nodes(a::_IidmAttrs)::Vector{Int} = Int[v for v in (tryparse(Int, strip(s)) for s in eachsplit(_iidm_str(a, key"nodes"), ',')) if v !== nothing]

# Node-breaker level. Bus-breaker view: closed non-retained switches and
# internal connections merge nodes; a group of nodes is a bus when it has a
# terminal, an injection or a retained switch, so that two retained switches
# in series keep the node between them. Bus view:
# every closed switch merges, a bus needs a busbar section with a feeder or
# a branch with two feeders. A bus is named after its smallest node.
function _iidm_resolve_node_breaker!(net::_IidmNetwork, v::Int)
  vl = net.vls[v]
  nodes = Int[]
  for k in net.vl_terminals[v]
    t = net.terminals[k]
    t.node >= 0 || throw(ArgumentError("IIDM: $(t.equipment) in node-breaker level $(vl.id) has no node"))
    push!(nodes, t.node)
  end
  for (n, a, _) in _iidm_children(net, vl.topology)
    (n == key"switch" || n == key"internalConnection") && push!(nodes, _iidm_int(a, key"node1"), _iidm_int(a, key"node2"))
  end
  sort!(nodes)
  unique!(nodes)
  at(node::Int) = (i = searchsortedfirst(nodes, node); i <= length(nodes) && nodes[i] == node ? i : 0)
  bb = collect(eachindex(nodes))
  bv = collect(eachindex(nodes))
  for (n, a, _) in _iidm_children(net, vl.topology)
    n == key"internalConnection" || (n == key"switch" && !_iidm_bool(a, key"open")) || continue
    i, j = at(_iidm_int(a, key"node1")), at(_iidm_int(a, key"node2"))
    _iidm_uf_union!(bv, i, j)
    (n == key"switch" && _iidm_bool(a, key"retained")) || _iidm_uf_union!(bb, i, j)
  end
  # terminals per root of either view
  used = falses(length(nodes))
  feeders, branches, busbars = zeros(Int, length(nodes)), zeros(Int, length(nodes)), zeros(Int, length(nodes))
  for k in net.vl_terminals[v]
    t = net.terminals[k]
    i = at(t.node)
    used[_iidm_uf_find(bb, i)] = true
    r = _iidm_uf_find(bv, i)
    t.kind === :busbar ? (busbars[r] += 1) : (feeders[r] += 1)
    t.kind === :branch && (branches[r] += 1)
  end
  for (n, a, _) in _iidm_children(net, vl.topology)
    if n == key"switch" && _iidm_bool(a, key"retained")
      used[_iidm_uf_find(bb, at(_iidm_int(a, key"node1")))] = true
      used[_iidm_uf_find(bb, at(_iidm_int(a, key"node2")))] = true
    elseif n == key"inj"
      i = at(_iidm_int(a, key"node"))
      i == 0 || (used[_iidm_uf_find(bb, i)] = true)
    end
  end
  # state and fictitious injections by node; the first `bus` entry that names
  # a node of the bus gives its state
  volt, angle = fill(NaN, length(nodes)), fill(NaN, length(nodes))
  seen = falses(length(nodes))
  p_bb, q_bb, p_bv, q_bv = (zeros(length(nodes)) for _ in 1:4)
  for (n, a, _) in _iidm_children(net, vl.topology)
    if n == key"bus"
      listed = _iidm_nodes(a)
      i = isempty(listed) ? 0 : at(first(listed))
      i == 0 && continue
      r = _iidm_uf_find(bv, i)
      seen[r] || ((volt[r], angle[r], seen[r]) = (_iidm_float(a, key"v"), _iidm_float(a, key"angle"), true))
    elseif n == key"inj"
      i = at(_iidm_int(a, key"node"))
      i == 0 && continue
      p, q = _iidm_float(a, key"fictitiousP0", 0.0), _iidm_float(a, key"fictitiousQ0", 0.0)
      p_bb[_iidm_uf_find(bb, i)] += p
      q_bb[_iidm_uf_find(bb, i)] += q
      p_bv[_iidm_uf_find(bv, i)] += p
      q_bv[_iidm_uf_find(bv, i)] += q
    end
  end
  # version 1.0 writes the state on the busbar sections
  for (n, a, _) in _iidm_children(net, vl.topology)
    (n == key"busbarSection" && haskey(a, key"v")) || continue
    r = _iidm_uf_find(bv, at(_iidm_int(a, key"node")))
    seen[r] || ((volt[r], angle[r], seen[r]) = (_iidm_float(a, key"v"), _iidm_float(a, key"angle"), true))
  end
  first_bus = length(net.buses) + 1
  bus_at = zeros(Int, length(nodes))
  for i in eachindex(nodes)
    bv[i] == i && ((busbars[i] >= 1 && feeders[i] >= 1) || (branches[i] >= 1 && feeders[i] >= 2)) || continue
    push!(net.buses, _IidmBus(string(vl.id, "_", nodes[i]), "", v, volt[i], angle[i], p_bv[i], q_bv[i]))
    bus_at[i] = length(net.buses)
  end
  push!(net.bus_range, first_bus:length(net.buses))
  first_bb = length(net.bb) + 1
  bb_at = zeros(Int, length(nodes))
  for i in eachindex(nodes)
    (bb[i] == i && used[i]) || continue
    r = _iidm_uf_find(bv, i)
    state = bus_at[r] == 0 ? (NaN, NaN) : (volt[r], angle[r])
    push!(net.bb, _IidmBus(string(vl.id, "_", nodes[i]), "", v, state[1], state[2], p_bb[i], q_bb[i]))
    push!(net.bus_of_bb, bus_at[r])
    bb_at[i] = length(net.bb)
  end
  push!(net.bb_range, first_bb:length(net.bb))
  for k in net.vl_terminals[v]
    i = at(net.terminals[k].node)
    net.t_bb[k] = bb_at[_iidm_uf_find(bb, i)]
    net.t_bus[k] = bus_at[_iidm_uf_find(bv, i)]
    net.t_connected[k] = net.t_bus[k] != 0
  end
  for (n, a, _) in _iidm_children(net, vl.topology)
    (n == key"switch" && _iidm_bool(a, key"retained")) || continue
    net.switch_ends[a.element] = (bb_at[_iidm_uf_find(bb, at(_iidm_int(a, key"node1")))], bb_at[_iidm_uf_find(bb, at(_iidm_int(a, key"node2")))])
  end
  return nothing
end

# Bus-breaker level: the configured buses are the bus-breaker view; closed
# switches merge them to the bus view, where a bus needs a connected element
# other than a ground. The buses of the bus view are numbered from 0 in the
# order of their first configured bus.
function _iidm_resolve_bus_breaker!(net::_IidmNetwork, v::Int)
  vl = net.vls[v]
  doc = net.doc
  first_bb = length(net.bb) + 1
  switches = false
  if vl.topology != 0
    for (n, a, _) in _iidm_children(net, vl.topology)
      switches |= n == key"switch"
      n == key"bus" || continue
      push!(net.bb, _IidmBus(_iidm_str(a, key"id"), _iidm_str(a, key"name"), v, _iidm_float(a, key"v"), _iidm_float(a, key"angle"), _iidm_float(a, key"fictitiousP0", 0.0), _iidm_float(a, key"fictitiousQ0", 0.0)))
      push!(net.bus_of_bb, 0)
    end
  end
  range = first_bb:length(net.bb)
  push!(net.bb_range, range)
  # the bus an attribute names: few buses are compared byte by byte, many
  # go through a dictionary
  index = length(range) > 8 ? Dict{String,Int}(net.bb[i].id => i for i in range) : nothing
  function bus_named(k::Int)::Int
    k == 0 && return 0
    index === nothing || return get(index, _iidm_value(doc, k), 0)
    for i in range
      _iidm_value_is(doc, k, net.bb[i].id) && return i
    end
    return 0
  end
  parent = collect(1:length(range))
  if switches
    for (n, a, _) in _iidm_children(net, vl.topology)
      (n == key"switch" && !_iidm_bool(a, key"open")) || continue
      i, j = bus_named(_iidm_find(a, key"bus1")), bus_named(_iidm_find(a, key"bus2"))
      (i > 0 && j > 0) && _iidm_uf_union!(parent, i - first_bb + 1, j - first_bb + 1)
    end
  end
  valid = falses(length(range))
  for k in net.vl_terminals[v]
    t = net.terminals[k]
    connected = t.bus_at != 0 && !_iidm_value_is(doc, t.bus_at, "")
    i = bus_named(connected ? t.bus_at : t.connectable_at)
    net.t_connected[k] = connected
    net.t_bb[k] = i
    (connected && i > 0 && t.kind !== :ground) && (valid[_iidm_uf_find(parent, i - first_bb + 1)] = true)
  end
  first_bus = length(net.buses) + 1
  name = isempty(net.bb) ? "" : _iidm_str(_iidm_attrs(net, vl.element), key"name")
  bus_at = zeros(Int, length(range))
  for i in eachindex(parent)
    r = _iidm_uf_find(parent, i)
    valid[r] || continue
    b = net.bb[first_bb+i-1]
    if r == i
      number = length(net.buses) - first_bus + 1
      push!(net.buses, _IidmBus(string(vl.id, "_", number), isempty(name) ? "" : string(name, "_", number), v, b.v, b.angle, b.p0, b.q0))
      bus_at[i] = length(net.buses)
    else
      # the merged bus takes the first state and the sum of the injections
      m = net.buses[bus_at[r]]
      take = isnan(m.v) && isfinite(b.v)
      net.buses[bus_at[r]] = _IidmBus(m.id, m.name, v, take ? b.v : m.v, take ? b.angle : m.angle, m.p0 + b.p0, m.q0 + b.q0)
    end
    net.bus_of_bb[first_bb+i-1] = bus_at[r]
  end
  push!(net.bus_range, first_bus:length(net.buses))
  for k in net.vl_terminals[v]
    (net.t_connected[k] && net.t_bb[k] > 0) && (net.t_bus[k] = net.bus_of_bb[net.t_bb[k]])
  end
  return nothing
end

function _iidm_resolve_topology!(net::_IidmNetwork)
  n = length(net.terminals)
  net.t_bb, net.t_bus, net.t_connected = zeros(Int, n), zeros(Int, n), zeros(Bool, n)
  for v in eachindex(net.vls)
    (net.vls[v].node_breaker && net.vls[v].topology != 0) ? _iidm_resolve_node_breaker!(net, v) : _iidm_resolve_bus_breaker!(net, v)
  end
  return nothing
end

# --- pass 3: components -----------------------------------------------------------

# The first terminal of an element by id, 0 when the file has no such one.
function _iidm_terminal_of(net::_IidmNetwork, id::String)::Int
  if isempty(net.terminal_index)
    sizehint!(net.terminal_index, length(net.terminals))
    for (k, t) in enumerate(net.terminals)
      t.side <= 1 && (net.terminal_index[t.equipment] = k)
    end
  end
  return get(net.terminal_index, id, 0)
end

const _IIDM_TIE_KEYS = ((new = key"boundaryLineId1", old = key"danglingLineId1"), (new = key"boundaryLineId2", old = key"danglingLineId2"))
_iidm_tie_half(a::_IidmAttrs, k::Int)::String = (keys = _IIDM_TIE_KEYS[k]; haskey(a, keys.new) ? _iidm_str(a, keys.new) : _iidm_str(a, keys.old))

# Connected components over the bus view: AC branches for the synchronous
# components, AC branches plus HVDC links for the connected components.
# Numbered by decreasing size, ties in order of first appearance.
function _iidm_resolve_components!(net::_IidmNetwork)
  ac = collect(eachindex(net.buses))
  links = Tuple{Int,Int}[]
  join!(uf, i::Int, j::Int) = ((i > 0 && j > 0) && _iidm_uf_union!(uf, i, j); nothing)
  bus_of(k::Int) = k == 0 ? 0 : net.t_bus[k]
  for e in net.equipment
    if e.kind === :line || e.kind === :two_wt || e.kind === :inline_tie_line
      join!(ac, net.t_bus[e.terminal], net.t_bus[e.terminal+1])
    elseif e.kind === :three_wt
      buses = Int[net.t_bus[k] for k in e.terminal:e.terminal+2 if net.t_bus[k] > 0]
      for k in 2:length(buses)
        join!(ac, buses[1], buses[k])
      end
    elseif e.kind === :tie_line
      a = _iidm_attrs(net, e.element)
      join!(ac, bus_of(_iidm_terminal_of(net, _iidm_tie_half(a, 1))), bus_of(_iidm_terminal_of(net, _iidm_tie_half(a, 2))))
    elseif e.kind === :hvdc
      a = _iidm_attrs(net, e.element)
      push!(links, (bus_of(_iidm_terminal_of(net, _iidm_str(a, key"converterStation1"))), bus_of(_iidm_terminal_of(net, _iidm_str(a, key"converterStation2")))))
    end
  end
  net.synchronous_component = _iidm_number_components(ac)
  for (i, j) in links
    join!(ac, i, j)
  end
  net.connected_component = isempty(links) ? net.synchronous_component : _iidm_number_components(ac)
  return nothing
end

function _iidm_number_components(parent::Vector{Int})::Vector{Int}
  sizes = zeros(Int, length(parent))
  for i in eachindex(parent)
    sizes[_iidm_uf_find(parent, i)] += 1
  end
  roots = findall(>(0), sizes)                     # ordered by first appearance
  number = zeros(Int, length(parent))
  for (c, r) in enumerate(sort(roots; by = r -> -sizes[r]))  # stable: ties keep that order
    number[r] = c - 1
  end
  return Int[number[_iidm_uf_find(parent, i)] for i in eachindex(parent)]
end

# --- pass 4: tables ----------------------------------------------------------------

# A table under construction: one typed vector per schema column. `_iidm_row!`
# appends a row of empty values ("", NaN, -1, false), `t[:column] = value`
# sets a column of that row. The columns are written in about their schema
# order, so the search for a name starts behind the last one written.
mutable struct _IidmTable
  names::Vector{Symbol}
  kinds::Vector{Symbol}                # :string, :float, :int, :bool
  slots::Vector{Int}                   # place among the columns of the same kind
  strings::Vector{Vector{String}}
  floats::Vector{Vector{Float64}}
  ints::Vector{Vector{Int}}
  bools::Vector{Vector{Bool}}
  rows::Int
  at::Int
end

function _IidmTable(name::String)
  t = _IidmTable(Symbol[], Symbol[], Int[], Vector{String}[], Vector{Float64}[], Vector{Int}[], Vector{Bool}[], 0, 1)
  for c in POWSYBL_SCHEMA[name]
    push!(t.names, c.name)
    kind, group = c.eltype === String ? (:string, t.strings) : c.eltype === Float64 ? (:float, t.floats) : c.eltype === Int ? (:int, t.ints) : (:bool, t.bools)
    push!(group, eltype(group)())
    push!(t.kinds, kind)
    push!(t.slots, length(group))
  end
  return t
end

function _iidm_row!(t::_IidmTable)::_IidmTable
  foreach(v -> push!(v, ""), t.strings)
  foreach(v -> push!(v, NaN), t.floats)
  foreach(v -> push!(v, -1), t.ints)
  foreach(v -> push!(v, false), t.bools)
  t.rows += 1
  t.at = length(t.names)
  return t
end

@inline function _iidm_slot(t::_IidmTable, name::Symbol, kind::Symbol)::Int
  n = length(t.names)
  i = t.at
  for _ in 1:n
    i = i == n ? 1 : i + 1
    @inbounds if t.names[i] === name
      @inbounds t.kinds[i] === kind || throw(ArgumentError("column $(name) is no $(kind) column"))
      t.at = i
      return @inbounds t.slots[i]
    end
  end
  throw(KeyError(name))
end

Base.setindex!(t::_IidmTable, x::String, name::Symbol) = (t.strings[_iidm_slot(t, name, :string)][t.rows] = x; t)
Base.setindex!(t::_IidmTable, x::Float64, name::Symbol) = (t.floats[_iidm_slot(t, name, :float)][t.rows] = x; t)
Base.setindex!(t::_IidmTable, x::Int, name::Symbol) = (t.ints[_iidm_slot(t, name, :int)][t.rows] = x; t)
Base.setindex!(t::_IidmTable, x::Bool, name::Symbol) = (t.bools[_iidm_slot(t, name, :bool)][t.rows] = x; t)

_iidm_float_column(t::_IidmTable, name::Symbol)::Vector{Float64} = t.floats[_iidm_slot(t, name, :float)]
_iidm_int_column(t::_IidmTable, name::Symbol)::Vector{Int} = t.ints[_iidm_slot(t, name, :int)]

function _iidm_finish(t::_IidmTable)::NamedTuple
  columns = Any[t.kinds[i] === :string ? t.strings[t.slots[i]] : t.kinds[i] === :float ? t.floats[t.slots[i]] : t.kinds[i] === :int ? t.ints[t.slots[i]] : t.bools[t.slots[i]] for i in eachindex(t.names)]
  return NamedTuple{Tuple(t.names)}(Tuple(columns))
end

# The tables of the reader, one field per table so that every access is typed.
struct _IidmTables
  substations::_IidmTable
  voltage_levels::_IidmTable
  buses::_IidmTable
  bus_breaker_view_buses::_IidmTable
  switches::_IidmTable
  busbar_sections::_IidmTable
  lines::_IidmTable
  two_windings_transformers::_IidmTable
  three_windings_transformers::_IidmTable
  ratio_tap_changers::_IidmTable
  ratio_tap_changer_steps::_IidmTable
  phase_tap_changers::_IidmTable
  phase_tap_changer_steps::_IidmTable
  generators::_IidmTable
  batteries::_IidmTable
  reactive_capability_curve_points::_IidmTable
  loads::_IidmTable
  shunt_compensators::_IidmTable
  linear_shunt_compensator_sections::_IidmTable
  dangling_lines::_IidmTable
  tie_lines::_IidmTable
  hvdc_lines::_IidmTable
  vsc_converter_stations::_IidmTable
  lcc_converter_stations::_IidmTable
  static_var_compensators::_IidmTable
  operational_limits::_IidmTable
end

function _IidmTables()
  names = Dict{Symbol,String}(field => name for (name, field) in POWSYBL_TABLE_FIELDS)
  return _IidmTables((_IidmTable(names[f]) for f in fieldnames(_IidmTables))...)
end

# Bus-breaker view bus of a terminal: the resolved bus, else what the file
# names (a bus it does not declare), else "".
function _iidm_bb_id(net::_IidmNetwork, k::Int)::String
  net.t_bb[k] > 0 && return net.bb[net.t_bb[k]].id
  t = net.terminals[k]
  at = net.t_connected[k] ? t.bus_at : t.connectable_at
  return at == 0 ? "" : _iidm_value(net.doc, at)
end
_iidm_bus_id(net::_IidmNetwork, k::Int)::String = net.t_bus[k] > 0 ? net.buses[net.t_bus[k]].id : ""

# The bus attachment columns of an injection.
function _iidm_attachment!(r::_IidmTable, net::_IidmNetwork, k::Int)
  r[:voltage_level_id] = net.vls[net.terminals[k].vl].id
  r[:bus_id] = _iidm_bus_id(net, k)
  r[:bus_breaker_bus_id] = _iidm_bb_id(net, k)
  r[:node] = net.terminals[k].node
  r[:connected] = net.t_connected[k]
  return r
end

const _IIDM_SIDE_COLUMNS = (
  (vl = :voltage_level1_id, bus = :bus1_id, bb = :bus_breaker_bus1_id, node = :node1, connected = :connected1),
  (vl = :voltage_level2_id, bus = :bus2_id, bb = :bus_breaker_bus2_id, node = :node2, connected = :connected2),
  (vl = :voltage_level3_id, bus = :bus3_id, bb = :bus_breaker_bus3_id, node = :node3, connected = :connected3),
)

function _iidm_side!(r::_IidmTable, net::_IidmNetwork, terminal::Int, k::Int)
  c = _IIDM_SIDE_COLUMNS[k]
  r[c.vl] = net.vls[net.terminals[terminal].vl].id
  r[c.bus] = _iidm_bus_id(net, terminal)
  r[c.bb] = _iidm_bb_id(net, terminal)
  r[c.node] = net.terminals[terminal].node
  r[c.connected] = net.t_connected[terminal]
  return r
end

# The terminal a regulatingTerminal / terminalRef child names with the side
# it states, or the element's own terminal.
function _iidm_ref_terminal(net::_IidmNetwork, children::_IidmChildren, own::Int, name::Int32)::Tuple{Int,String}
  for (n, a, _) in children
    n == name || continue
    side = _iidm_str(a, key"side")
    id = _iidm_str(a, key"id")
    k = net.terminals[own].equipment == id ? own - max(net.terminals[own].side - 1, 0) : _iidm_terminal_of(net, id)
    k == 0 && return (own, side)
    s = net.terminals[k].side == 0 ? nothing : findfirst(==(side), _IIDM_SIDES)
    (s === nothing || k + s - 1 > length(net.terminals) || net.terminals[k+s-1].equipment != id) && return (k, side)
    return (k + s - 1, side)
  end
  return (own, "")
end

# The `voltageRegulation` child of an element (IIDM 1.18 and newer): mode,
# regulating flag, target and deadband of the regulation, whether it names a
# terminal (`remote`), and its children for the terminal lookup. `nothing`
# for an element without the child.
function _iidm_voltage_regulation(children::_IidmChildren)
  for (n, a, refs) in children
    n == key"voltageRegulation" || continue
    return (mode = _iidm_str(a, key"mode", "VOLTAGE"), regulating = _iidm_bool(a, key"regulating"), target = _iidm_float(a, key"targetValue"), deadband = _iidm_float(a, key"targetDeadband"), remote = any(g -> g[1] == key"terminalRef", refs), refs = refs)
  end
  return nothing
end

# Set points, regulation state and regulated terminal of an element.
struct _IidmRegulation
  mode::String
  regulating::Bool
  target_v::Float64
  local_v::Float64
  target_q::Float64
  deadband::Float64
  terminal::Int
end

# Set points, regulation state and regulated terminal of an IIDM 1.18
# element in the columns of the older model, as the format converts such an
# element to a schema version up to 1.17: the target is the one of the
# regulation when it names a terminal and has the matching mode, the
# element's own local target otherwise. `local_v` is the local voltage
# target next to a remote one (`equivalentLocalTargetV`). The target of a
# remote reactive power regulation counts in the load convention at the
# regulated terminal; `remote_q` is the factor that turns it into the
# element's reactive set point: 1 for a static var compensator, -1 for a
# converter station (generator convention), 0 for a generator, a battery and
# a shunt, whose set point stays the local one.
function _iidm_regulation_columns(net::_IidmNetwork, children::_IidmChildren, a::_IidmAttrs, own::Int, remote_q::Int)::_IidmRegulation
  vr = _iidm_voltage_regulation(children)
  local_v = _iidm_float(a, key"localTargetV")
  local_q = _iidm_float(a, key"localTargetQ")
  vr === nothing && return _IidmRegulation("VOLTAGE", false, local_v, NaN, local_q, NaN, own)
  voltage_mode = vr.mode == "VOLTAGE" || vr.mode == "VOLTAGE_PER_REACTIVE_POWER"
  remote_v = vr.remote && voltage_mode && isfinite(vr.target)
  use_remote_q = remote_q != 0 && vr.remote && vr.mode == "REACTIVE_POWER" && isfinite(vr.target)
  terminal, _ = _iidm_ref_terminal(net, vr.refs, own, key"terminalRef")
  return _IidmRegulation(vr.mode, vr.regulating, remote_v ? vr.target : local_v, remote_v ? local_v : NaN, use_remote_q ? remote_q * vr.target : local_q, vr.deadband, terminal)
end

# The same columns of a file before 1.18, from the element's own attributes
# and its `regulatingTerminal` child.
function _iidm_regulation_attributes(net::_IidmNetwork, children::_IidmChildren, a::_IidmAttrs, own::Int, v_key::Int32, q_key::Int32)::_IidmRegulation
  terminal, _ = _iidm_ref_terminal(net, children, own, key"regulatingTerminal")
  return _IidmRegulation("VOLTAGE", _iidm_bool(a, key"voltageRegulatorOn"), _iidm_float(a, v_key), _iidm_float(a, key"equivalentLocalTargetV"), _iidm_float(a, q_key), _iidm_float(a, key"targetDeadband"), terminal)
end

# Reactive limits of a unit: kind, plain bounds (NaN for a curve), the bounds
# at the active set point and at the power of the file's state, the points of
# a curve.
struct _IidmReactiveLimits
  kind::String
  min_q::Float64
  max_q::Float64
  at_target::Tuple{Float64,Float64}
  at_p::Tuple{Float64,Float64}
  points::Vector{NTuple{3,Float64}}
end

const _IIDM_NO_POINTS = NTuple{3,Float64}[]

# `target_p` and `p` in generator convention; `vn` is the nominal voltage.
function _iidm_reactive_limits(children::_IidmChildren, target_p::Float64, p::Float64, vn::Float64)::_IidmReactiveLimits
  unbounded = floatmax(Float64)
  for (n, a, parts) in children
    if n == key"minMaxReactiveLimits"
      lo, hi = _iidm_float(a, key"minQ", -unbounded), _iidm_float(a, key"maxQ", unbounded)
      return _IidmReactiveLimits("MIN_MAX", lo, hi, (lo, hi), (lo, hi), _IIDM_NO_POINTS)
    elseif n == key"reactiveCapabilityCurve"
      pts = NTuple{3,Float64}[(_iidm_float(pa, key"p"), _iidm_float(pa, key"minQ"), _iidm_float(pa, key"maxQ")) for (pn, pa, _) in parts if pn == key"point"]
      sort!(pts; by = first)
      at(x) = (_iidm_curve_at(pts, x, 2), _iidm_curve_at(pts, x, 3))
      return _IidmReactiveLimits("CURVE", NaN, NaN, at(target_p), at(p), pts)
    elseif n == key"reactiveCapabilityShape"
      # planes coeffU U + coeffP P + coeffQ Q <= or >= rhs, taken at the
      # nominal voltage: at a fixed P they are bounds of Q
      return _IidmReactiveLimits("CURVE", NaN, NaN, _iidm_shape_at(parts, target_p, vn), _iidm_shape_at(parts, p, vn), _IIDM_NO_POINTS)
    end
  end
  return _IidmReactiveLimits("MIN_MAX", -unbounded, unbounded, (-unbounded, unbounded), (-unbounded, unbounded), _IIDM_NO_POINTS)
end

function _iidm_shape_at(planes::_IidmChildren, p::Float64, vn::Float64)::Tuple{Float64,Float64}
  lo, hi = -floatmax(Float64), floatmax(Float64)
  isfinite(p) || return (NaN, NaN)
  for (n, a, _) in planes
    n == key"plane" || continue
    cq = _iidm_float(a, key"coeffQ", 0.0)
    cq == 0.0 && continue
    q = (_iidm_float(a, key"rhs") - _iidm_float(a, key"coeffU", 0.0) * vn - _iidm_float(a, key"coeffP", 0.0) * p) / cq
    isfinite(q) || continue
    _iidm_bool(a, key"isGreaterOrEqual") == (cq > 0.0) ? (lo = max(lo, q)) : (hi = min(hi, q))
  end
  # no Q satisfies the planes at this voltage: no usable bound
  return lo <= hi ? (lo, hi) : (NaN, NaN)
end

# Curve lookup: exact point, clamped outside the range, linear between the
# neighbouring points inside.
function _iidm_curve_at(pts::Vector{NTuple{3,Float64}}, p::Float64, which::Int)::Float64
  isempty(pts) && return NaN
  isfinite(p) || return NaN
  p <= pts[1][1] && return pts[1][which]
  p >= pts[end][1] && return pts[end][which]
  for k in 1:length(pts)-1
    a, b = pts[k], pts[k+1]
    a[1] == p && return a[which]
    if a[1] < p < b[1]
      return a[which] + (b[which] - a[which]) * (p - a[1]) / (b[1] - a[1])
    end
  end
  return pts[end][which]
end

function _iidm_reactive_columns!(r::_IidmTable, lim::_IidmReactiveLimits)
  r[:min_q] = lim.min_q
  r[:max_q] = lim.max_q
  r[:min_q_at_target_p] = lim.at_target[1]
  r[:max_q_at_target_p] = lim.at_target[2]
  r[:min_q_at_p] = lim.at_p[1]
  r[:max_q_at_p] = lim.at_p[2]
  r[:reactive_limits_kind] = lim.kind
  return r
end

function _iidm_curve_rows!(t::_IidmTable, id::String, lim::_IidmReactiveLimits)
  for (k, pt) in enumerate(lim.points)
    r = _iidm_row!(t)
    r[:id] = id
    r[:num] = k - 1
    r[:p] = pt[1]
    r[:min_q] = pt[2]
    r[:max_q] = pt[3]
  end
  return nothing
end

# A tap changer child (ratioTapChanger, phaseTapChanger, with a leg suffix on
# a three-winding transformer): element, position, step count and the element
# of the step at the position. Without a tapPosition the changer sits at its
# middle position: IIDM has no neutral step, so the middle of the step list;
# `assumed` says so. `element` is 0 for a transformer without the changer.
struct _IidmTapChanger
  element::Int
  low::Int
  tap::Int
  count::Int
  step::Int
  assumed::Bool
end

function _iidm_tap_changer(children::_IidmChildren, name::Int32)::_IidmTapChanger
  for (n, a, parts) in children
    n == name || continue
    low = _iidm_int(a, key"lowTapPosition", 0)
    count = 0
    for (pn, _, _) in parts
      count += pn == key"step"
    end
    assumed = !haskey(a, key"tapPosition")
    tap = assumed ? Sparlectra._tap_band_middle(low, low + count - 1) : _iidm_int(a, key"tapPosition", low)
    1 <= tap - low + 1 <= count || throw(ArgumentError("IIDM: tap changer $(a.doc.names[name]) tap position $(tap) is outside its steps $(low)..$(low + count - 1)"))
    at = low
    for (pn, pa, _) in parts
      pn == key"step" || continue
      at == tap && return _IidmTapChanger(a.element, low, tap, count, pa.element, assumed)
      at += 1
    end
  end
  return _IidmTapChanger(0, 0, 0, 0, 0, false)
end

_iidm_step_value(net::_IidmNetwork, tc::_IidmTapChanger, key::Int32, default::Float64)::Float64 = tc.element == 0 ? default : _iidm_float(_iidm_attrs(net, tc.step), key, default)
# The value `x` of a transformer with the step corrections (percent) of both
# changers.
_iidm_at_tap(net::_IidmNetwork, x::Float64, rtc::_IidmTapChanger, ptc::_IidmTapChanger, key::Int32)::Float64 = x * (1.0 + _iidm_step_value(net, rtc, key, 0.0) / 100.0) * (1.0 + _iidm_step_value(net, ptc, key, 0.0) / 100.0)

# The rows of one changer and its steps. `assumed` collects the changers
# without a tapPosition (no table column, the manifest lists them).
function _iidm_tap_changer_rows!(net::_IidmNetwork, T::_IidmTables, assumed::Vector{Dict{String,Any}}, id::String, side::String, own::Int, tc::_IidmTapChanger, ratio::Bool)
  tc.element == 0 && return nothing
  a = _iidm_attrs(net, tc.element)
  children = _iidm_children(net, tc.element)
  tc.assumed && push!(assumed, Dict{String,Any}("id" => id, "side" => side, "role" => ratio ? "ratio" : "phase", "tap" => tc.tap))
  r = _iidm_row!(ratio ? T.ratio_tap_changers : T.phase_tap_changers)
  r[:id] = id
  r[:side] = side
  r[:tap] = tc.tap
  r[:solved_tap_position] = Float64(_iidm_int(a, key"solvedTapPosition", tc.tap))
  r[:low_tap] = tc.low
  r[:high_tap] = tc.low + tc.count - 1
  r[:step_count] = tc.count
  if ratio
    # from 1.18 mode, value, deadband, regulating flag and terminal of the
    # regulation sit in the tap changer's voltageRegulation child
    vr = _iidm_voltage_regulation(children)
    reg, reg_side = _iidm_ref_terminal(net, vr === nothing ? children : vr.refs, own, key"terminalRef")
    r[:oltc] = _iidm_bool(a, key"loadTapChangingCapabilities")
    if vr === nothing
      r[:regulating] = _iidm_bool(a, key"regulating")
      r[:target_v] = haskey(a, key"targetV") ? _iidm_float(a, key"targetV") : _iidm_str(a, key"regulationMode", "VOLTAGE") == "VOLTAGE" ? _iidm_float(a, key"regulationValue") : NaN
      r[:target_deadband] = _iidm_float(a, key"targetDeadband")
    else
      r[:regulating] = vr.regulating
      r[:target_v] = vr.mode == "VOLTAGE" ? vr.target : NaN
      r[:target_deadband] = vr.deadband
    end
  else
    reg, reg_side = _iidm_ref_terminal(net, children, own, key"terminalRef")
    # before 1.14 the format does not ask whether the changer moves under load
    r[:oltc] = _iidm_bool(a, key"loadTapChangingCapabilities", net.number < (1, 14))
    r[:regulating] = _iidm_bool(a, key"regulating")
    r[:regulation_mode] = _iidm_str(a, key"regulationMode", "FIXED_TAP")
    r[:regulation_value] = _iidm_float(a, key"regulationValue")
    r[:target_deadband] = _iidm_float(a, key"targetDeadband")
  end
  r[:regulating_bus_id] = _iidm_bus_id(net, reg)
  r[:regulated_side] = reg_side
  steps = ratio ? T.ratio_tap_changer_steps : T.phase_tap_changer_steps
  position = tc.low
  for (n, s, _) in children
    n == key"step" || continue
    r = _iidm_row!(steps)
    r[:id] = id
    r[:position] = position
    r[:side] = side
    r[:rho] = _iidm_float(s, key"rho", 1.0)
    ratio || (r[:alpha] = _iidm_float(s, key"alpha", 0.0))
    r[:r] = _iidm_float(s, key"r", 0.0)
    r[:x] = _iidm_float(s, key"x", 0.0)
    r[:g] = _iidm_float(s, key"g", 0.0)
    r[:b] = _iidm_float(s, key"b", 0.0)
    position += 1
  end
  return nothing
end

# The names of the limit elements and of the selection per side; the last
# entry is a boundary line. A selection is one group id from 1.12 to 1.15 and
# a comma separated list from 1.16.
const _IIDM_LIMIT_KEYS = (
  (group = key"operationalLimitsGroup1", current = key"currentLimits1", apparent = key"apparentPowerLimits1", active = key"activePowerLimits1", list = key"selectedOperationalLimitsGroupIds1", one = key"selectedOperationalLimitsGroupId1"),
  (group = key"operationalLimitsGroup2", current = key"currentLimits2", apparent = key"apparentPowerLimits2", active = key"activePowerLimits2", list = key"selectedOperationalLimitsGroupIds2", one = key"selectedOperationalLimitsGroupId2"),
  (group = key"operationalLimitsGroup3", current = key"currentLimits3", apparent = key"apparentPowerLimits3", active = key"activePowerLimits3", list = key"selectedOperationalLimitsGroupIds3", one = key"selectedOperationalLimitsGroupId3"),
  (group = key"operationalLimitsGroup", current = key"currentLimits", apparent = key"apparentPowerLimits", active = key"activePowerLimits", list = key"selectedOperationalLimitsGroupIds", one = key"selectedOperationalLimitsGroupId"),
)

# The selection attribute as written ("" when the element states none).
_iidm_selection(a::_IidmAttrs, k::Int)::String = (keys = _IIDM_LIMIT_KEYS[k]; haskey(a, keys.list) ? _iidm_str(a, keys.list) : _iidm_str(a, keys.one))
_iidm_selected_group(selection::String)::String = isempty(selection) ? "DEFAULT" : selection

# The ids of a selection list; an id with a comma or a quote is quoted, a
# quote inside is doubled.
function _iidm_selected_groups(selection::String)::Vector{String}
  (occursin(',', selection) || occursin('"', selection)) || return String[selection]
  out = String[]
  io = IOBuffer()
  quoted = false
  chars = collect(selection)
  i = 1
  while i <= length(chars)
    c = chars[i]
    if c == '"'
      if quoted && i < length(chars) && chars[i+1] == '"'
        print(io, '"')
        i += 1
      else
        quoted = !quoted
      end
    elseif c == ',' && !quoted
      push!(out, String(take!(io)))
    else
      print(io, c)
    end
    i += 1
  end
  push!(out, String(take!(io)))
  return out
end

function _iidm_limit_type(name::Int32, current::Int32, apparent::Int32, active::Int32)::String
  name == current && return "CURRENT"
  name == apparent && return "APPARENT_POWER"
  name == active && return "ACTIVE_POWER"
  return ""
end

function _iidm_limit_row!(T::_IidmTables, id::String, side::String, type::String, duration::Int, group::String, element_type::String, name::String, value::Float64, fictitious::Bool, selected::Bool)
  r = _iidm_row!(T.operational_limits)
  r[:element_id] = id
  r[:side] = side
  r[:type] = type
  r[:acceptable_duration] = duration
  r[:group_name] = group
  r[:element_type] = element_type
  r[:name] = name
  r[:value] = value
  r[:fictitious] = fictitious
  r[:selected] = selected
  return nothing
end

function _iidm_limit_element!(T::_IidmTables, a::_IidmAttrs, temporary::_IidmChildren, id::String, side::String, type::String, group::String, element_type::String, selected::Bool)
  _iidm_limit_row!(T, id, side, type, -1, group, element_type, "permanent_limit", _iidm_float(a, key"permanentLimit"), false, selected)
  for (n, ta, _) in temporary
    n == key"temporaryLimit" || continue
    _iidm_limit_row!(T, id, side, type, _iidm_int(ta, key"acceptableDuration", Int(typemax(Int32))), group, element_type, _iidm_str(ta, key"name"), _iidm_float(ta, key"value", floatmax(Float64)), _iidm_bool(ta, key"fictitious"), selected)
  end
  return nothing
end

# Operational limits of one element side `k` (4: a boundary line): the limit
# groups (IIDM 1.12 and newer) or the bare limits of older versions, which
# are the group "DEFAULT" and always in force.
function _iidm_limit_rows!(T::_IidmTables, children::_IidmChildren, id::String, k::Int, side::String, element_type::String, selection::String)
  keys = _IIDM_LIMIT_KEYS[k]
  for (n, a, limits) in children
    if n == keys.group
      group = _iidm_str(a, key"id")
      selected = !isempty(selection) && group in _iidm_selected_groups(selection)
      for (ln, la, temporary) in limits
        type = _iidm_limit_type(ln, key"currentLimits", key"apparentPowerLimits", key"activePowerLimits")
        isempty(type) || _iidm_limit_element!(T, la, temporary, id, side, type, group, element_type, selected)
      end
    else
      type = _iidm_limit_type(n, keys.current, keys.apparent, keys.active)
      isempty(type) || _iidm_limit_element!(T, a, limits, id, side, type, "DEFAULT", element_type, true)
    end
  end
  return nothing
end

# --- the rows per element kind --------------------------------------------------------

function _iidm_common!(r::_IidmTable, a::_IidmAttrs, id::String)
  r[:id] = id
  r[:name] = _iidm_str(a, key"name")
  r[:fictitious] = _iidm_bool(a, key"fictitious")
  return r
end

function _iidm_result!(r::_IidmTable, a::_IidmAttrs)
  r[:p] = _iidm_float(a, key"p")
  r[:q] = _iidm_float(a, key"q")
  return r
end

function _iidm_bus_columns!(r::_IidmTable, net::_IidmNetwork, b::_IidmBus, bus::Int)
  r[:id] = b.id
  r[:name] = b.name
  r[:v_mag] = b.v
  r[:v_angle] = b.angle
  r[:connected_component] = bus == 0 ? -1 : net.connected_component[bus]
  r[:synchronous_component] = bus == 0 ? -1 : net.synchronous_component[bus]
  r[:voltage_level_id] = net.vls[b.vl].id
  r[:fictitious_p0] = b.p0
  r[:fictitious_q0] = b.q0
  return r
end

function _iidm_topology_rows!(net::_IidmNetwork, T::_IidmTables)
  for element in net.substations
    a = _iidm_attrs(net, element)
    r = _iidm_common!(_iidm_row!(T.substations), a, _iidm_str(a, key"id"))
    r[:TSO] = _iidm_str(a, key"tso")
    r[:geo_tags] = _iidm_str(a, key"geographicalTags")
    r[:country] = _iidm_str(a, key"country")
  end
  for (v, vl) in enumerate(net.vls)
    a = _iidm_attrs(net, vl.element)
    r = _iidm_common!(_iidm_row!(T.voltage_levels), a, vl.id)
    r[:substation_id] = vl.substation
    r[:nominal_v] = _iidm_float(a, key"nominalV")
    r[:high_voltage_limit] = _iidm_float(a, key"highVoltageLimit")
    r[:low_voltage_limit] = _iidm_float(a, key"lowVoltageLimit")
    r[:topology_kind] = _iidm_str(a, key"topologyKind", "BUS_BREAKER")
    for i in net.bus_range[v]
      _iidm_bus_columns!(_iidm_row!(T.buses), net, net.buses[i], i)
    end
    for i in net.bb_range[v]
      bus = net.bus_of_bb[i]
      r = _iidm_bus_columns!(_iidm_row!(T.bus_breaker_view_buses), net, net.bb[i], bus)
      r[:bus_id] = bus == 0 ? "" : net.buses[bus].id
    end
    vl.topology == 0 && continue
    for (n, sa, _) in _iidm_children(net, vl.topology)
      n == key"switch" || continue
      r = _iidm_common!(_iidm_row!(T.switches), sa, _iidm_str(sa, key"id"))
      r[:kind] = _iidm_str(sa, key"kind")
      r[:open] = _iidm_bool(sa, key"open")
      r[:voltage_level_id] = vl.id
      if vl.node_breaker
        i, j = get(net.switch_ends, sa.element, (0, 0))
        r[:retained] = _iidm_bool(sa, key"retained")
        r[:bus_breaker_bus1_id] = i == 0 ? "" : net.bb[i].id
        r[:bus_breaker_bus2_id] = j == 0 ? "" : net.bb[j].id
        r[:node1] = _iidm_int(sa, key"node1")
        r[:node2] = _iidm_int(sa, key"node2")
      else
        r[:retained] = true
        r[:bus_breaker_bus1_id] = _iidm_str(sa, key"bus1")
        r[:bus_breaker_bus2_id] = _iidm_str(sa, key"bus2")
      end
    end
    # the busbar sections are the first terminals of their level
    section = 0
    for (n, ba, _) in _iidm_children(net, vl.topology)
      n == key"busbarSection" || continue
      section += 1
      k = net.vl_terminals[v][section]
      r = _iidm_common!(_iidm_row!(T.busbar_sections), ba, net.terminals[k].equipment)
      if net.t_bb[k] > 0
        r[:v] = net.bb[net.t_bb[k]].v
        r[:angle] = net.bb[net.t_bb[k]].angle
      end
      _iidm_attachment!(r, net, k)
    end
  end
  return nothing
end

function _iidm_line_rows!(net::_IidmNetwork, T::_IidmTables, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  id = net.terminals[e.terminal].equipment
  r = _iidm_common!(_iidm_row!(T.lines), a, id)
  r[:r] = _iidm_float(a, key"r")
  r[:x] = _iidm_float(a, key"x")
  r[:g1] = _iidm_float(a, key"g1", 0.0)
  r[:b1] = _iidm_float(a, key"b1", 0.0)
  r[:g2] = _iidm_float(a, key"g2", 0.0)
  r[:b2] = _iidm_float(a, key"b2", 0.0)
  r[:p1] = _iidm_float(a, key"p1")
  r[:q1] = _iidm_float(a, key"q1")
  r[:p2] = _iidm_float(a, key"p2")
  r[:q2] = _iidm_float(a, key"q2")
  _iidm_side!(r, net, e.terminal, 1)
  _iidm_side!(r, net, e.terminal + 1, 2)
  _iidm_branch_limits!(net, T, r, e, id, "LINE")
  return nothing
end

function _iidm_branch_limits!(net::_IidmNetwork, T::_IidmTables, r::_IidmTable, e::_IidmEquipment, id::String, element_type::String)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  s1, s2 = _iidm_selection(a, 1), _iidm_selection(a, 2)
  r[:selected_limits_group_1] = _iidm_selected_group(s1)
  r[:selected_limits_group_2] = _iidm_selected_group(s2)
  _iidm_limit_rows!(T, children, id, 1, "ONE", element_type, s1)
  _iidm_limit_rows!(T, children, id, 2, "TWO", element_type, s2)
  return nothing
end

function _iidm_two_winding_rows!(net::_IidmNetwork, T::_IidmTables, assumed::Vector{Dict{String,Any}}, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  id = net.terminals[e.terminal].equipment
  rtc = _iidm_tap_changer(children, key"ratioTapChanger")
  ptc = _iidm_tap_changer(children, key"phaseTapChanger")
  u1, u2 = _iidm_float(a, key"ratedU1"), _iidm_float(a, key"ratedU2")
  rr, xx, gg, bb = _iidm_float(a, key"r"), _iidm_float(a, key"x"), _iidm_float(a, key"g", 0.0), _iidm_float(a, key"b", 0.0)
  r = _iidm_common!(_iidm_row!(T.two_windings_transformers), a, id)
  r[:r] = rr
  r[:x] = xx
  r[:g] = gg
  r[:b] = bb
  r[:rated_u1] = u1
  r[:rated_u2] = u2
  r[:rated_s] = _iidm_float(a, key"ratedS")
  r[:p1] = _iidm_float(a, key"p1")
  r[:q1] = _iidm_float(a, key"q1")
  r[:p2] = _iidm_float(a, key"p2")
  r[:q2] = _iidm_float(a, key"q2")
  _iidm_side!(r, net, e.terminal, 1)
  _iidm_side!(r, net, e.terminal + 1, 2)
  r[:rho] = u2 / u1 * _iidm_step_value(net, rtc, key"rho", 1.0) * _iidm_step_value(net, ptc, key"rho", 1.0)
  r[:alpha] = _iidm_step_value(net, ptc, key"alpha", 0.0)
  r[:r_at_current_tap] = _iidm_at_tap(net, rr, rtc, ptc, key"r")
  r[:x_at_current_tap] = _iidm_at_tap(net, xx, rtc, ptc, key"x")
  r[:g_at_current_tap] = _iidm_at_tap(net, gg, rtc, ptc, key"g")
  r[:b_at_current_tap] = _iidm_at_tap(net, bb, rtc, ptc, key"b")
  _iidm_tap_changer_rows!(net, T, assumed, id, "", e.terminal, rtc, true)
  _iidm_tap_changer_rows!(net, T, assumed, id, "", e.terminal, ptc, false)
  _iidm_branch_limits!(net, T, r, e, id, "TWO_WINDINGS_TRANSFORMER")
  return nothing
end

# Attributes and columns of the three legs: (attribute, column, column at the
# current tap, step attribute, value of a missing attribute).
const _IIDM_LEG_KEYS = (
  (ratio = key"ratioTapChanger1", phase = key"phaseTapChanger1", u = key"ratedU1", s = key"ratedS1", p = key"p1", q = key"q1"),
  (ratio = key"ratioTapChanger2", phase = key"phaseTapChanger2", u = key"ratedU2", s = key"ratedS2", p = key"p2", q = key"q2"),
  (ratio = key"ratioTapChanger3", phase = key"phaseTapChanger3", u = key"ratedU3", s = key"ratedS3", p = key"p3", q = key"q3"),
)
const _IIDM_LEG_IMPEDANCES = (
  ((key"r1", :r1, :r1_at_current_tap, key"r", NaN), (key"x1", :x1, :x1_at_current_tap, key"x", NaN), (key"g1", :g1, :g1_at_current_tap, key"g", 0.0), (key"b1", :b1, :b1_at_current_tap, key"b", 0.0)),
  ((key"r2", :r2, :r2_at_current_tap, key"r", NaN), (key"x2", :x2, :x2_at_current_tap, key"x", NaN), (key"g2", :g2, :g2_at_current_tap, key"g", 0.0), (key"b2", :b2, :b2_at_current_tap, key"b", 0.0)),
  ((key"r3", :r3, :r3_at_current_tap, key"r", NaN), (key"x3", :x3, :x3_at_current_tap, key"x", NaN), (key"g3", :g3, :g3_at_current_tap, key"g", 0.0), (key"b3", :b3, :b3_at_current_tap, key"b", 0.0)),
)
const _IIDM_LEG_COLUMNS = (
  (u = :rated_u1, s = :rated_s1, ratio = :ratio_tap_position1, phase = :phase_tap_position1, p = :p1, q = :q1, rho = :rho1, alpha = :alpha1, group = :selected_limits_group_1),
  (u = :rated_u2, s = :rated_s2, ratio = :ratio_tap_position2, phase = :phase_tap_position2, p = :p2, q = :q2, rho = :rho2, alpha = :alpha2, group = :selected_limits_group_2),
  (u = :rated_u3, s = :rated_s3, ratio = :ratio_tap_position3, phase = :phase_tap_position3, p = :p3, q = :q3, rho = :rho3, alpha = :alpha3, group = :selected_limits_group_3),
)

function _iidm_three_winding_rows!(net::_IidmNetwork, T::_IidmTables, assumed::Vector{Dict{String,Any}}, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  id = net.terminals[e.terminal].equipment
  u0 = _iidm_float(a, key"ratedU0", _iidm_float(a, key"ratedU1"))
  r = _iidm_common!(_iidm_row!(T.three_windings_transformers), a, id)
  r[:rated_u0] = u0
  for k in 1:3
    keys, columns = _IIDM_LEG_KEYS[k], _IIDM_LEG_COLUMNS[k]
    rtc = _iidm_tap_changer(children, keys.ratio)
    ptc = _iidm_tap_changer(children, keys.phase)
    for (key, column, at_tap, step, missing_value) in _IIDM_LEG_IMPEDANCES[k]
      v = _iidm_float(a, key, missing_value)
      r[column] = v
      r[at_tap] = _iidm_at_tap(net, v, rtc, ptc, step)
    end
    uk = _iidm_float(a, keys.u)
    r[columns.u] = uk
    r[columns.s] = _iidm_float(a, keys.s)
    r[columns.ratio] = rtc.element == 0 ? -99999 : rtc.tap
    r[columns.phase] = ptc.element == 0 ? -99999 : ptc.tap
    r[columns.p] = _iidm_float(a, keys.p)
    r[columns.q] = _iidm_float(a, keys.q)
    r[columns.rho] = u0 / uk * _iidm_step_value(net, rtc, key"rho", 1.0) * _iidm_step_value(net, ptc, key"rho", 1.0)
    r[columns.alpha] = _iidm_step_value(net, ptc, key"alpha", 0.0)
    _iidm_side!(r, net, e.terminal + k - 1, k)
    selection = _iidm_selection(a, k)
    r[columns.group] = _iidm_selected_group(selection)
    _iidm_tap_changer_rows!(net, T, assumed, id, _IIDM_SIDES[k], e.terminal + k - 1, rtc, true)
    _iidm_tap_changer_rows!(net, T, assumed, id, _IIDM_SIDES[k], e.terminal + k - 1, ptc, false)
    _iidm_limit_rows!(T, children, id, k, _IIDM_SIDES[k], "THREE_WINDINGS_TRANSFORMER", selection)
  end
  return nothing
end

_iidm_nominal_v(net::_IidmNetwork, terminal::Int)::Float64 = _iidm_float(_iidm_attrs(net, net.vls[net.terminals[terminal].vl].element), key"nominalV")

function _iidm_regulated_columns!(r::_IidmTable, net::_IidmNetwork, terminal::Int)
  r[:regulated_element_id] = net.terminals[terminal].equipment
  r[:regulated_bus_id] = _iidm_bus_id(net, terminal)
  r[:regulated_bus_breaker_bus_id] = _iidm_bb_id(net, terminal)
  return r
end

function _iidm_generator_rows!(net::_IidmNetwork, T::_IidmTables, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  id = net.terminals[e.terminal].equipment
  target_p = _iidm_float(a, key"targetP")
  lim = _iidm_reactive_limits(children, target_p, -_iidm_float(a, key"p"), _iidm_nominal_v(net, e.terminal))
  rc = _iidm_regulation_child_model(net) ? _iidm_regulation_columns(net, children, a, e.terminal, 0) : _iidm_regulation_attributes(net, children, a, e.terminal, key"targetV", key"targetQ")
  r = _iidm_common!(_iidm_row!(T.generators), a, id)
  r[:energy_source] = _iidm_str(a, key"energySource", "OTHER")
  r[:target_p] = target_p
  r[:min_p] = _iidm_float(a, key"minP")
  r[:max_p] = _iidm_float(a, key"maxP")
  _iidm_reactive_columns!(r, lim)
  r[:rated_s] = _iidm_float(a, key"ratedS")
  r[:target_v] = rc.target_v
  r[:equivalent_local_target_v] = rc.local_v
  r[:target_q] = rc.target_q
  r[:voltage_regulator_on] = rc.regulating && rc.mode == "VOLTAGE"
  _iidm_regulated_columns!(r, net, rc.terminal)
  _iidm_result!(r, a)
  _iidm_attachment!(r, net, e.terminal)
  # one flag under two names over the versions
  r[:condenser] = _iidm_bool(a, key"hasCondenserCapability", _iidm_bool(a, key"isCondenser"))
  if !isempty(net.generator_short_circuit)
    x = get(net.generator_short_circuit, id, (NaN, NaN, NaN))
    r[:direct_subtrans_x] = x[1]
    r[:direct_trans_x] = x[2]
    r[:step_up_transformer_x] = x[3]
  end
  _iidm_curve_rows!(T.reactive_capability_curve_points, id, lim)
  return nothing
end

# A battery: active and reactive set point (p0, q0 before 1.8) and, where it
# regulates, the voltage target; the regulation is its own child from 1.18
# and the voltageRegulation extension before.
function _iidm_battery_rows!(net::_IidmNetwork, T::_IidmTables, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  id = net.terminals[e.terminal].equipment
  target_p = _iidm_float(a, key"targetP", _iidm_float(a, key"p0"))
  lim = _iidm_reactive_limits(children, target_p, -_iidm_float(a, key"p"), _iidm_nominal_v(net, e.terminal))
  extension = get(net.battery_regulation, id, 0)
  if _iidm_regulation_child_model(net) && extension == 0
    rc = _iidm_regulation_columns(net, children, a, e.terminal, 0)
  else
    target_q = _iidm_float(a, key"targetQ", _iidm_float(a, key"q0", _iidm_float(a, key"localTargetQ")))
    rc = _IidmRegulation("VOLTAGE", false, NaN, NaN, target_q, NaN, e.terminal)
    if extension != 0
      ea = _iidm_attrs(net, extension)
      terminal, _ = _iidm_ref_terminal(net, _iidm_children(net, extension), e.terminal, key"terminalRef")
      rc = _IidmRegulation("VOLTAGE", _iidm_bool(ea, key"voltageRegulatorOn"), _iidm_float(ea, key"targetV"), NaN, target_q, NaN, terminal)
    end
  end
  r = _iidm_common!(_iidm_row!(T.batteries), a, id)
  r[:max_p] = _iidm_float(a, key"maxP")
  r[:min_p] = _iidm_float(a, key"minP")
  _iidm_reactive_columns!(r, lim)
  r[:target_p] = target_p
  r[:target_q] = rc.target_q
  _iidm_result!(r, a)
  _iidm_attachment!(r, net, e.terminal)
  r[:target_v] = rc.target_v
  r[:voltage_regulator_on] = rc.regulating && rc.mode == "VOLTAGE"
  _iidm_regulated_columns!(r, net, rc.terminal)
  _iidm_curve_rows!(T.reactive_capability_curve_points, id, lim)
  return nothing
end

function _iidm_load_rows!(net::_IidmNetwork, T::_IidmTables, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  r = _iidm_common!(_iidm_row!(T.loads), a, net.terminals[e.terminal].equipment)
  r[:type] = _iidm_str(a, key"loadType", "UNDEFINED")
  r[:p0] = _iidm_float(a, key"p0")
  r[:q0] = _iidm_float(a, key"q0")
  for (n, _, _) in _iidm_children(net, e.element)
    (n == key"zipModel" || n == key"exponentialModel") && push!(net.notes, "load $(net.terminals[e.terminal].equipment): $(net.doc.names[n]) not read, mapped as constant power")
  end
  _iidm_result!(r, a)
  _iidm_attachment!(r, net, e.terminal)
  return nothing
end

function _iidm_shunt_rows!(net::_IidmNetwork, T::_IidmTables, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  id = net.terminals[e.terminal].equipment
  sections = _iidm_int(a, key"sectionCount", _iidm_int(a, key"currentSectionCount", 0))
  model = "LINEAR"
  g = b = 0.0
  max_sections = _iidm_int(a, key"maximumSectionCount", 0)
  # the linear model: a child, before 1.3 the element itself
  function linear!(m::_IidmAttrs)
    max_sections = _iidm_int(m, key"maximumSectionCount", 0)
    g = _iidm_float(m, key"gPerSection", 0.0) * sections
    b = _iidm_float(m, key"bPerSection", 0.0) * sections
    # a missing gPerSection is NaN in the sections table (as pypowsybl
    # reports it) and no conductance in the shunt's g
    r = _iidm_row!(T.linear_shunt_compensator_sections)
    r[:id] = id
    r[:g_per_section] = _iidm_float(m, key"gPerSection")
    r[:b_per_section] = _iidm_float(m, key"bPerSection")
    r[:max_section_count] = max_sections
    return nothing
  end
  haskey(a, key"bPerSection") && linear!(a)
  for (n, m, parts) in children
    if n == key"shuntLinearModel"
      linear!(m)
    elseif n == key"shuntNonLinearModel"
      # a section states the sum up to and including itself
      model = "NON_LINEAR"
      max_sections = 0
      for (pn, s, _) in parts
        pn == key"section" || continue
        max_sections += 1
        max_sections == sections || continue
        g = _iidm_float(s, key"g", 0.0)
        b = _iidm_float(s, key"b", 0.0)
      end
      sections > max_sections && push!(net.notes, "shunt $(id): sectionCount $(sections) of $(max_sections) sections, read without admittance")
    end
  end
  rc = _iidm_regulation_child_model(net) ? _iidm_regulation_columns(net, children, a, e.terminal, 0) : _iidm_regulation_attributes(net, children, a, e.terminal, key"targetV", key"targetQ")
  r = _iidm_common!(_iidm_row!(T.shunt_compensators), a, id)
  r[:g] = g
  r[:b] = b
  r[:model_type] = model
  r[:max_section_count] = max_sections
  r[:section_count] = sections
  r[:solved_section_count] = Float64(_iidm_int(a, key"solvedSectionCount", sections))
  r[:voltage_regulation_on] = rc.regulating && rc.mode == "VOLTAGE"
  r[:target_v] = rc.target_v
  r[:target_deadband] = rc.deadband
  r[:regulating_bus_id] = _iidm_bus_id(net, rc.terminal)
  _iidm_result!(r, a)
  _iidm_attachment!(r, net, e.terminal)
  return nothing
end

function _iidm_svc_rows!(net::_IidmNetwork, T::_IidmTables, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  child_model = _iidm_regulation_child_model(net)
  # voltageSetPoint and reactivePowerSetPoint up to 1.2
  old_names = haskey(a, key"voltageSetPoint") || haskey(a, key"reactivePowerSetPoint")
  rc = child_model ? _iidm_regulation_columns(net, children, a, e.terminal, 1) : _iidm_regulation_attributes(net, children, a, e.terminal, old_names ? key"voltageSetPoint" : key"voltageSetpoint", old_names ? key"reactivePowerSetPoint" : key"reactivePowerSetpoint")
  # the older model knows the modes VOLTAGE and REACTIVE_POWER (OFF before
  # 1.14); a voltage regulation with a slope is a voltage regulation there
  mode = child_model ? (rc.mode == "VOLTAGE" || rc.mode == "VOLTAGE_PER_REACTIVE_POWER" ? "VOLTAGE" : "REACTIVE_POWER") : _iidm_str(a, key"regulationMode", "OFF")
  r = _iidm_common!(_iidm_row!(T.static_var_compensators), a, net.terminals[e.terminal].equipment)
  r[:b_min] = _iidm_float(a, key"bMin")
  r[:b_max] = _iidm_float(a, key"bMax")
  r[:target_v] = rc.target_v
  r[:target_q] = rc.target_q
  r[:regulation_mode] = mode
  r[:regulating] = child_model ? rc.regulating : _iidm_bool(a, key"regulating", mode != "OFF")
  _iidm_regulated_columns!(r, net, rc.terminal)
  _iidm_result!(r, a)
  _iidm_attachment!(r, net, e.terminal)
  return nothing
end

function _iidm_station_rows!(net::_IidmNetwork, T::_IidmTables, station_line::Dict{String,String}, station_p::Dict{String,Float64}, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  id = net.terminals[e.terminal].equipment
  if e.kind === :lcc
    r = _iidm_common!(_iidm_row!(T.lcc_converter_stations), a, id)
    r[:power_factor] = _iidm_float32(a, key"powerFactor")
    r[:loss_factor] = _iidm_float32(a, key"lossFactor")
  else
    children = _iidm_children(net, e.element)
    # the bounds at the setpoint are taken at the station's own p, in a file
    # without results at the set point of its HVDC line
    p = -_iidm_float(a, key"p")
    isfinite(p) || (p = get(station_p, id, NaN))
    lim = _iidm_reactive_limits(children, p, p, _iidm_nominal_v(net, e.terminal))
    rc = _iidm_regulation_child_model(net) ? _iidm_regulation_columns(net, children, a, e.terminal, -1) : _iidm_regulation_attributes(net, children, a, e.terminal, key"voltageSetpoint", key"reactivePowerSetpoint")
    r = _iidm_common!(_iidm_row!(T.vsc_converter_stations), a, id)
    r[:loss_factor] = _iidm_float32(a, key"lossFactor")
    _iidm_reactive_columns!(r, lim)
    r[:target_v] = rc.target_v
    r[:target_q] = rc.target_q
    r[:voltage_regulator_on] = rc.regulating && rc.mode == "VOLTAGE"
    _iidm_regulated_columns!(r, net, rc.terminal)
    _iidm_curve_rows!(T.reactive_capability_curve_points, id, lim)
  end
  _iidm_result!(r, a)
  _iidm_attachment!(r, net, e.terminal)
  r[:hvdc_line_id] = get(station_line, id, "")
  return nothing
end

_iidm_pairing_key(a::_IidmAttrs)::String = _iidm_str(a, key"pairingKey", _iidm_str(a, key"ucteXnodeCode"))

# `pairing` keeps the pairing key of the halves of a tie line for its row.
function _iidm_dangling_rows!(net::_IidmNetwork, T::_IidmTables, tie_of::Dict{String,String}, pairing::Dict{String,String}, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  id = net.terminals[e.terminal].equipment
  key = _iidm_pairing_key(a)
  tie = get(tie_of, id, "")
  isempty(tie) || (pairing[id] = key)
  # a generation at the boundary is part of the injection there: subtracted
  # from p0 and q0, as the format writes it for the versions that have no
  # generation
  p_gen = _iidm_float(a, key"generationTargetP", 0.0)
  q_gen = _iidm_float(a, key"generationLocalTargetQ", _iidm_float(a, key"generationTargetQ", 0.0))
  regulating = _iidm_bool(a, key"generationVoltageRegulationOn")
  vr = _iidm_voltage_regulation(children)
  regulating |= vr !== nothing && vr.regulating && vr.mode == "VOLTAGE"
  regulating && push!(net.notes, "boundary line $(id): its generation regulates the voltage of the boundary, mapped as fixed injection ($(p_gen) MW, $(q_gen) MVAr)")
  r = _iidm_common!(_iidm_row!(T.dangling_lines), a, id)
  r[:r] = _iidm_float(a, key"r")
  r[:x] = _iidm_float(a, key"x")
  r[:g] = _iidm_float(a, key"g", 0.0)
  r[:b] = _iidm_float(a, key"b", 0.0)
  r[:p0] = _iidm_float(a, key"p0") - p_gen
  r[:q0] = _iidm_float(a, key"q0") - q_gen
  _iidm_result!(r, a)
  _iidm_attachment!(r, net, e.terminal)
  r[:pairing_key] = key
  r[:ucte_xnode_code] = key
  r[:paired] = !isempty(tie)
  r[:tie_line_id] = tie
  selection = _iidm_selection(a, 4)
  r[:selected_limits_group] = _iidm_selected_group(selection)
  _iidm_limit_rows!(T, children, id, 4, "NONE", "BOUNDARY_LINE", selection)
  return nothing
end

function _iidm_tie_rows!(net::_IidmNetwork, T::_IidmTables, pairing::Dict{String,String}, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  id = _iidm_str(a, key"id")
  h1, h2 = _iidm_tie_half(a, 1), _iidm_tie_half(a, 2)
  k1, k2 = _iidm_terminal_of(net, h1), _iidm_terminal_of(net, h2)
  (k1 == 0 || k2 == 0) && throw(ArgumentError("IIDM: tie line $(id) names dangling line $(k1 == 0 ? h1 : h2), which the file does not declare"))
  _iidm_tie_row!(net, T, a, id, h1, h2, get(pairing, h1, ""), k1, k2)
  return nothing
end

function _iidm_tie_row!(net::_IidmNetwork, T::_IidmTables, a::_IidmAttrs, id::String, h1::String, h2::String, key::String, k1::Int, k2::Int)
  r = _iidm_common!(_iidm_row!(T.tie_lines), a, id)
  r[:boundary_line1_id] = h1
  r[:dangling_line1_id] = h1
  r[:boundary_line2_id] = h2
  r[:dangling_line2_id] = h2
  r[:pairing_key] = key
  r[:ucte_xnode_code] = key
  r[:connected1] = net.t_connected[k1]
  r[:connected2] = net.t_connected[k2]
  return nothing
end

const _IIDM_HALF_KEYS = (
  (id = key"id_1", name = key"name_1", r = key"r_1", x = key"x_1", ga = key"g1_1", ba = key"b1_1", gb = key"g2_1", bb = key"b2_1", fictitious = key"fictitious_1", p = key"p1", q = key"q1"),
  (id = key"id_2", name = key"name_2", r = key"r_2", x = key"x_2", ga = key"g1_2", ba = key"b1_2", gb = key"g2_2", bb = key"b2_2", fictitious = key"fictitious_2", p = key"p2", q = key"q2"),
)

# A tie line of a version before 1.10: its two halves become the paired
# boundary lines newer versions write, each with the whole admittance of its
# half and no injection at the boundary.
function _iidm_inline_tie_rows!(net::_IidmNetwork, T::_IidmTables, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  children = _iidm_children(net, e.element)
  id = net.terminals[e.terminal].equipment
  code = _iidm_str(a, key"ucteXnodeCode")
  for k in 1:2
    keys = _IIDM_HALF_KEYS[k]
    half = _iidm_str(a, keys.id)
    r = _iidm_row!(T.dangling_lines)
    r[:id] = half
    r[:name] = _iidm_str(a, keys.name)
    r[:r] = _iidm_float(a, keys.r)
    r[:x] = _iidm_float(a, keys.x)
    r[:g] = _iidm_float(a, keys.ga, 0.0) + _iidm_float(a, keys.gb, 0.0)
    r[:b] = _iidm_float(a, keys.ba, 0.0) + _iidm_float(a, keys.bb, 0.0)
    r[:p0] = 0.0
    r[:q0] = 0.0
    r[:p] = _iidm_float(a, keys.p)
    r[:q] = _iidm_float(a, keys.q)
    _iidm_attachment!(r, net, e.terminal + k - 1)
    r[:pairing_key] = code
    r[:ucte_xnode_code] = code
    r[:paired] = true
    r[:fictitious] = _iidm_bool(a, keys.fictitious)
    r[:tie_line_id] = id
    r[:selected_limits_group] = "DEFAULT"
    _iidm_limit_rows!(T, children, half, k, "NONE", "BOUNDARY_LINE", "")
  end
  _iidm_tie_row!(net, T, a, id, _iidm_str(a, key"id_1"), _iidm_str(a, key"id_2"), code, e.terminal, e.terminal + 1)
  return nothing
end

function _iidm_hvdc_rows!(net::_IidmNetwork, T::_IidmTables, e::_IidmEquipment)
  a = _iidm_attrs(net, e.element)
  s1, s2 = _iidm_str(a, key"converterStation1"), _iidm_str(a, key"converterStation2")
  k1, k2 = _iidm_terminal_of(net, s1), _iidm_terminal_of(net, s2)
  r = _iidm_common!(_iidm_row!(T.hvdc_lines), a, _iidm_str(a, key"id"))
  r[:converters_mode] = _iidm_str(a, key"convertersMode")
  r[:target_p] = _iidm_float(a, key"activePowerSetpoint")
  r[:max_p] = _iidm_float(a, key"maxP")
  r[:nominal_v] = _iidm_float(a, key"nominalV")
  r[:r] = _iidm_float(a, key"r")
  r[:converter_station1_id] = s1
  r[:converter_station2_id] = s2
  r[:connected1] = k1 != 0 && net.t_connected[k1]
  r[:connected2] = k2 != 0 && net.t_connected[k2]
  return nothing
end

function _iidm_equipment_rows!(net::_IidmNetwork, T::_IidmTables, assumed::Vector{Dict{String,Any}})
  station_line = Dict{String,String}()
  station_p = Dict{String,Float64}()               # generator convention
  tie_of = Dict{String,String}()
  pairing = Dict{String,String}()
  for e in net.equipment
    if e.kind === :hvdc
      a = _iidm_attrs(net, e.element)
      station_line[_iidm_str(a, key"converterStation1")] = _iidm_str(a, key"id")
      station_line[_iidm_str(a, key"converterStation2")] = _iidm_str(a, key"id")
      p = _iidm_float(a, key"activePowerSetpoint")
      side1_draws = _iidm_str(a, key"convertersMode") != "SIDE_1_INVERTER_SIDE_2_RECTIFIER"
      station_p[_iidm_str(a, key"converterStation1")] = side1_draws ? -p : p
      station_p[_iidm_str(a, key"converterStation2")] = side1_draws ? p : -p
    elseif e.kind === :tie_line
      a = _iidm_attrs(net, e.element)
      tie_of[_iidm_tie_half(a, 1)] = _iidm_str(a, key"id")
      tie_of[_iidm_tie_half(a, 2)] = _iidm_str(a, key"id")
    end
  end
  for e in net.equipment
    kind = e.kind
    if kind === :line
      _iidm_line_rows!(net, T, e)
    elseif kind === :load
      _iidm_load_rows!(net, T, e)
    elseif kind === :two_wt
      _iidm_two_winding_rows!(net, T, assumed, e)
    elseif kind === :generator
      _iidm_generator_rows!(net, T, e)
    elseif kind === :shunt
      _iidm_shunt_rows!(net, T, e)
    elseif kind === :three_wt
      _iidm_three_winding_rows!(net, T, assumed, e)
    elseif kind === :dangling_line
      _iidm_dangling_rows!(net, T, tie_of, pairing, e)
    elseif kind === :battery
      _iidm_battery_rows!(net, T, e)
    elseif kind === :svc
      _iidm_svc_rows!(net, T, e)
    elseif kind === :vsc || kind === :lcc
      _iidm_station_rows!(net, T, station_line, station_p, e)
    elseif kind === :hvdc
      _iidm_hvdc_rows!(net, T, e)
    elseif kind === :tie_line
      _iidm_tie_rows!(net, T, pairing, e)
    else
      _iidm_inline_tie_rows!(net, T, e)
    end
  end
  return nothing
end

# The bus state of the file belongs to the positions it was solved at. A
# tap changer or shunt whose solved position differs from the position
# the tables carry (micro_grid_be: solvedTapPosition 18 against
# tapPosition 14) makes that state a start point for another network:
# from it the Newton iteration diverged and only the rescue ladder
# reached the solution. The state is dropped then, the import starts
# flat, and the note travels in the manifest for the import report.
function _iidm_drop_stale_state!(T::_IidmTables)::String
  moved(t, solved, now) = count(splat(!=), zip(_iidm_float_column(t, solved), _iidm_int_column(t, now)))
  stale = moved(T.ratio_tap_changers, :solved_tap_position, :tap) + moved(T.phase_tap_changers, :solved_tap_position, :tap) + moved(T.shunt_compensators, :solved_section_count, :section_count)
  stale == 0 && return ""
  for (t, v, angle) in ((T.buses, :v_mag, :v_angle), (T.bus_breaker_view_buses, :v_mag, :v_angle), (T.busbar_sections, :v, :angle))
    fill!(_iidm_float_column(t, v), NaN)
    fill!(_iidm_float_column(t, angle), NaN)
  end
  return "bus state of the file not used as the start: $(stale) tap changer(s) or shunt(s) were solved at another position than the one imported (solvedTapPosition, solvedSectionCount); the import starts flat"
end

# The buses of the bus-breaker view the slackTerminal extensions name: each
# refers to a terminal, by the id of its element and, at a branch, its side.
function _iidm_slack_buses(net::_IidmNetwork)::Vector{String}
  buses = String[]
  for element in net.slack_terminals
    a = _iidm_attrs(net, element)
    k = _iidm_terminal_of(net, _iidm_str(a, key"id"))
    k == 0 && continue
    side = net.terminals[k].side == 0 ? nothing : findfirst(==(_iidm_str(a, key"side")), _IIDM_SIDES)
    id = _iidm_bb_id(net, side === nothing ? k : k + side - 1)
    isempty(id) || push!(buses, id)
  end
  return unique!(buses)
end

function _iidm_build_tables(net::_IidmNetwork)::PowsyblTables
  T = _IidmTables()
  assumed = Dict{String,Any}[]
  _iidm_topology_rows!(net, T)
  _iidm_equipment_rows!(net, T, assumed)
  state_note = _iidm_drop_stale_state!(T)
  # tap changers without a tapPosition, at their middle position, by role
  # and in file order: the mapping marks them for the tap estimation
  sort!(assumed; by = d -> d["role"] == "ratio" ? 0 : 1)
  notes = String["$(count) element(s) $(name) of the file not read" for (name, count) in sort!(collect(net.unread))]
  append!(notes, net.notes)
  tables = Dict{Symbol,_IidmTable}(f => getfield(T, f) for f in fieldnames(_IidmTables))
  root = _iidm_attrs(net, 1)
  manifest = Dict{String,Any}(
    "format" => POWSYBL_BUNDLE_FORMAT,
    "format_version" => POWSYBL_BUNDLE_FORMAT_VERSION,
    "case" => net.case,
    "source" => "Sparlectra IIDM reader",
    "source_file" => basename(net.path),
    "network_id" => _iidm_str(root, key"id"),
    "case_date" => _iidm_str(root, key"caseDate"),
    "iidm_version" => net.version,
    "pypowsybl_version" => "",
    "all_attributes" => true,
    "state_note" => state_note,
    "reader_notes" => notes,
    "tap_position_assumed" => assumed,
    "slack_buses" => _iidm_slack_buses(net),
    "tables" => Dict{String,Any}(name => Dict{String,Any}("rows" => tables[POWSYBL_TABLE_FIELDS[name]].rows) for name in POWSYBL_TABLE_NAMES),
  )
  return PowsyblTables(manifest, (_iidm_finish(tables[POWSYBL_TABLE_FIELDS[name]]) for name in POWSYBL_TABLE_NAMES)...)
end
