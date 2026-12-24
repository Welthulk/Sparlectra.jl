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

# file: lib/SparlectraAdapters/src/cgmes/cgmes_layout.jl
# purpose: the diagram layout (DL) profile of a CGMES delivery mapped onto
#          the elements of the imported net (`net.layout`, 1.5.0).

# the bus of a topological node, or of a connectivity node through its
# topological node; 0 when the node has no bus
function _layoutBusOf(store::CGMESStore, topo::CGMESTopology, net, mrid::String)::Int
  obj = get(store.objects, mrid, nothing)
  obj === nothing && return 0
  tn = obj.class === :TopologicalNode ? mrid : (obj.class === :ConnectivityNode ? get(obj.refs, :TopologicalNode, "") : "")
  name = get(topo.bus_name, tn, nothing)
  name === nothing && return 0
  return get(net.busDict, name, 0)
end

# the item of one diagram object: what its target became in the net, with
# the mRID of the target
function _layoutItem(store, topo, element_by_mrid, ends_of, net, target::String, pts, rot)
  it = _layoutItemOf(store, topo, element_by_mrid, ends_of, net, target, pts, rot)
  it === nothing && return nothing
  # a switch the import merged into a node keeps its delivered position (SSH
  # open, else EQ normalOpen), so the drawing shows an open one hollow
  open = false
  if it.kind === :switch && it.index == 0
    a = store.objects[target].attrs
    open = get(a, :open, get(a, :normalOpen, "false")) == "true"
  end
  return Sparlectra.LayoutItem(it.kind, it.index, it.legs, it.points, it.rotation, target, open)
end

function _layoutItemOf(store, topo, element_by_mrid, ends_of, net, target::String, pts, rot)
  el = get(element_by_mrid, target, nothing)
  if el !== nothing
    kind, idx = el
    kind in (:branch, :transformer) && return Sparlectra.LayoutItem(:branch, idx, Int[], pts, rot)
    kind === :link && return Sparlectra.LayoutItem(:switch, idx, Int[], pts, rot)
    kind in (:load, :generator, :external_grid) && return Sparlectra.LayoutItem(:unit, idx, Int[], pts, rot)
    kind === :shunt && return Sparlectra.LayoutItem(:shunt, idx, Int[], pts, rot)
  end
  obj = get(store.objects, target, nothing)
  obj === nothing && return nothing
  cls = obj.class
  if cls in (:TopologicalNode, :ConnectivityNode)
    b = _layoutBusOf(store, topo, net, target)
    return b == 0 ? nothing : Sparlectra.LayoutItem(:node, b, Int[], pts, rot)
  elseif cls === :BusbarSection
    # a busbar section stands for the node of its terminal
    for t in get(topo.terminals, target, CIMObject[])
      for key in (:TopologicalNode, :ConnectivityNode)
        b = _layoutBusOf(store, topo, net, get(t.refs, key, ""))
        b == 0 || return Sparlectra.LayoutItem(:node, b, Int[], pts, rot)
      end
    end
    return nothing
  elseif cls === :PowerTransformer
    # a three-winding transformer is imported as three legs, one per end,
    # under the mRIDs of the ends: the star bus with its three legs
    legs = Int[]
    for e in get(ends_of, target, String[])
      le = get(element_by_mrid, e, nothing)
      le === nothing || le[1] !== :transformer || push!(legs, le[2])
    end
    length(legs) == 3 || return nothing
    # the star bus is the one bus all three legs share; a leg with a tap
    # changer runs from its outer bus to the star, the others the other way
    ends(l) = (Int(net.branchVec[l].fromBus), Int(net.branchVec[l].toBus))
    star = intersect(ends.(legs)...)
    length(star) == 1 || return nothing
    return Sparlectra.LayoutItem(:transformer3w, only(star), legs, pts, rot)
  elseif cls in (:Breaker, :Disconnector, :LoadBreakSwitch, :Switch, :Fuse, :Jumper, :GroundDisconnector)
    # a switch the import merged into a node: drawn, but no element
    return Sparlectra.LayoutItem(:switch, 0, Int[], pts, rot)
  elseif cls in (:Terminal, :Junction)
    return Sparlectra.LayoutItem(:wire, 0, Int[], pts, rot)
  end
  return nothing
end

"""
    _cgmesLayout(dl, store, topo, element_by_mrid, net, messages) -> Union{Nothing,NetLayout}

The single-line diagram layout of a delivery: every `DiagramObject` of the
DL store `dl` mapped onto the element its target became in `net` (through
`element_by_mrid`, the topological node of a bus, the three ends of a
three-winding transformer). A diagram without any network element (a block
diagram of the dynamics models, for example) is not kept. Objects without
an element are listed in `NetLayout.skipped` and counted in one import
message. `nothing` when the delivery has no DL profile.
"""
function _cgmesLayout(dl::CGMESStore, store::CGMESStore, topo::CGMESTopology, element_by_mrid, net, messages::Vector{String})
  countOf(dl, :Diagram) == 0 && return nothing
  pts_of = Dict{String,Vector{Tuple{Int,Float64,Float64}}}()
  for p in objectsOf(dl, :DiagramObjectPoint)
    d = get(p.refs, :DiagramObject, "")
    push!(get!(pts_of, d, Tuple{Int,Float64,Float64}[]), (parse(Int, get(p.attrs, :sequenceNumber, "0")), parse(Float64, get(p.attrs, :xPosition, "0")), parse(Float64, get(p.attrs, :yPosition, "0"))))
  end
  ends_of = Dict{String,Vector{String}}()
  for e in objectsOf(store, :PowerTransformerEnd)
    push!(get!(ends_of, get(e.refs, :PowerTransformer, ""), String[]), e.mrid)
  end
  objs_of = Dict{String,Vector{CIMObject}}()
  for o in objectsOf(dl, :DiagramObject)
    push!(get!(objs_of, get(o.refs, :Diagram, ""), CIMObject[]), o)
  end
  diagrams = Sparlectra.NetDiagram[]
  skipped = String[]
  for d in objectsOf(dl, :Diagram)
    # one orientation for the layout: y down (CGMES "negative"); a diagram
    # with y up is mirrored
    flip = !occursin("negative", get(d.attrs, :orientation, "negative"))
    items = Sparlectra.LayoutItem[]
    for o in sort(get(objs_of, d.mrid, CIMObject[]); by = x -> x.mrid)
      raw = sort(get(pts_of, o.mrid, Tuple{Int,Float64,Float64}[]))
      isempty(raw) && continue
      pts = [(x, flip ? -y : y) for (_, x, y) in raw]
      rot = parse(Float64, get(o.attrs, :rotation, "0"))
      target = get(o.refs, :IdentifiedObject, "")
      it = _layoutItem(store, topo, element_by_mrid, ends_of, net, target, pts, rot)
      if it === nothing
        cls = haskey(store.objects, target) ? string(store.objects[target].class) : "not in the import"
        push!(skipped, string(get(d.attrs, :name, d.mrid), ": ", cls, " ", target))
      else
        push!(items, it)
      end
    end
    if any(it -> it.kind !== :wire, items)
      push!(diagrams, Sparlectra.NetDiagram(get(d.attrs, :name, d.mrid), items))
    else
      push!(messages, "notice: diagram layout: diagram $(get(d.attrs, :name, d.mrid)) shows no network element, not kept")
    end
  end
  isempty(diagrams) && return nothing
  n = sum(length(d.items) for d in diagrams)
  push!(messages, string("notice: diagram layout: ", length(diagrams), " diagram(s), ", n, " object(s) mapped", isempty(skipped) ? "" : string(", ", length(skipped), " without network element (first: ", first(skipped), ")")))
  return Sparlectra.NetLayout(diagrams, true, skipped)
end
