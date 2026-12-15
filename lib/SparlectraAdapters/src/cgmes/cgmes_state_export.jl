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

# file: lib/SparlectraAdapters/src/cgmes/cgmes_state_export.jl
# purpose: the state of a net imported with importCGMES as CGMES 2.4.15
#          profiles against the delivered EQ: SSH (switch positions, tap
#          steps, P and Q of loads and units), SV (voltages, flows, tap
#          steps), TP where the import derived its own nodes, and a generic
#          DL writer for diagram coordinates the caller passes.
#
# writeCGMESFiles writes a whole new delivery and names its objects through
# the structural keys of net.cgmes_ids. That keeps the mRIDs of the objects
# the net has, but a delivery holds more than the net: switches the import
# merged into a bus, terminals of skipped equipment, regulating controls,
# generating units. A state that is to be loaded with the delivered EQ must
# address exactly the objects of that EQ, so this file walks the import
# store (r.store) and writes every SSH object of the delivery, with the
# value of the running net where the net has the element
# (r.element_by_mrid) and the delivered value where it has none. The SV
# profile reuses writeSVFile, filtered to the objects of the delivery.

const DL_PROFILES = ["http://entsoe.eu/CIM/DiagramLayout/3/1"]

# SSH attributes per class (CGMES 2.4.15, AC part): store key, CIM property,
# value kind (:num, :int, :bool, :enum). The store keeps the local property
# name (`:p` for `EnergyConsumer.p`); _sshStoreValue also looks for the
# dotted name the reader keeps when two properties share a suffix.
const _SSH_REGULATING_COND_EQ = [(:controlEnabled, "RegulatingCondEq.controlEnabled", :bool)]
const _SSH_LOAD = [(:p, "EnergyConsumer.p", :num), (:q, "EnergyConsumer.q", :num)]
const _SSH_TAP_CHANGER = [(:controlEnabled, "TapChanger.controlEnabled", :bool), (:step, "TapChanger.step", :num)]
const _SSH_REGULATING_CONTROL = [
  (:discrete, "RegulatingControl.discrete", :bool),
  (:enabled, "RegulatingControl.enabled", :bool),
  (:targetDeadband, "RegulatingControl.targetDeadband", :num),
  (:targetValue, "RegulatingControl.targetValue", :num),
  (:targetValueUnitMultiplier, "RegulatingControl.targetValueUnitMultiplier", :enum),
]
const _SSH_GENERATING_UNIT = [(:normalPF, "GeneratingUnit.normalPF", :num)]
const _SSH_SWITCH = [(:open, "Switch.open", :bool)]

# class order of the written SSH file; a Vector, not a Tuple, because a
# tuple of more than 20 entries compiles slowly
const _SSH_CLASSES = Pair{Symbol,Vector{Tuple{Symbol,String,Symbol}}}[
  :Terminal => [(:connected, "ACDCTerminal.connected", :bool)],
  :Switch => _SSH_SWITCH,
  :Breaker => _SSH_SWITCH,
  :Disconnector => _SSH_SWITCH,
  :LoadBreakSwitch => _SSH_SWITCH,
  :Jumper => _SSH_SWITCH,
  :ProtectedSwitch => _SSH_SWITCH,
  :Fuse => _SSH_SWITCH,
  :GroundDisconnector => _SSH_SWITCH,
  :EnergyConsumer => _SSH_LOAD,
  :ConformLoad => _SSH_LOAD,
  :NonConformLoad => _SSH_LOAD,
  :StationSupply => _SSH_LOAD,
  :SynchronousMachine => vcat(_SSH_REGULATING_COND_EQ, [(:p, "RotatingMachine.p", :num), (:q, "RotatingMachine.q", :num), (:referencePriority, "SynchronousMachine.referencePriority", :int), (:operatingMode, "SynchronousMachine.operatingMode", :enum)]),
  :AsynchronousMachine => vcat(_SSH_REGULATING_COND_EQ, [(:p, "RotatingMachine.p", :num), (:q, "RotatingMachine.q", :num), (:asynchronousMachineType, "AsynchronousMachine.asynchronousMachineType", :enum)]),
  :ExternalNetworkInjection => vcat(_SSH_REGULATING_COND_EQ, [(:p, "ExternalNetworkInjection.p", :num), (:q, "ExternalNetworkInjection.q", :num), (:referencePriority, "ExternalNetworkInjection.referencePriority", :int)]),
  :EquivalentInjection => [(:p, "EquivalentInjection.p", :num), (:q, "EquivalentInjection.q", :num), (:regulationStatus, "EquivalentInjection.regulationStatus", :bool), (:regulationTarget, "EquivalentInjection.regulationTarget", :num)],
  :StaticVarCompensator => vcat(_SSH_REGULATING_COND_EQ, [(:q, "StaticVarCompensator.q", :num)]),
  :LinearShuntCompensator => vcat(_SSH_REGULATING_COND_EQ, [(:sections, "ShuntCompensator.sections", :int)]),
  :NonlinearShuntCompensator => vcat(_SSH_REGULATING_COND_EQ, [(:sections, "ShuntCompensator.sections", :int)]),
  :EnergySource => [(:activePower, "EnergySource.activePower", :num), (:reactivePower, "EnergySource.reactivePower", :num)],
  :RatioTapChanger => _SSH_TAP_CHANGER,
  :PhaseTapChangerLinear => _SSH_TAP_CHANGER,
  :PhaseTapChangerSymmetrical => _SSH_TAP_CHANGER,
  :PhaseTapChangerAsymmetrical => _SSH_TAP_CHANGER,
  :PhaseTapChangerTabular => _SSH_TAP_CHANGER,
  :RegulatingControl => _SSH_REGULATING_CONTROL,
  :TapChangerControl => _SSH_REGULATING_CONTROL,
  :GeneratingUnit => _SSH_GENERATING_UNIT,
  :ThermalGeneratingUnit => _SSH_GENERATING_UNIT,
  :HydroGeneratingUnit => _SSH_GENERATING_UNIT,
  :NuclearGeneratingUnit => _SSH_GENERATING_UNIT,
  :WindGeneratingUnit => _SSH_GENERATING_UNIT,
  :SolarGeneratingUnit => _SSH_GENERATING_UNIT,
  :ControlArea => [(:netInterchange, "ControlArea.netInterchange", :num), (:pTolerance, "ControlArea.pTolerance", :num)],
]

# SSH classes of the delivery this writer leaves out (DC part); one notice
# counts them, since the SSH then lacks their operating point
const _SSH_NOT_WRITTEN = [:VsConverter, :CsConverter, :DCLineSegment, :ACDCConverterDCTerminal, :DCTerminal]

const _TAP_CHANGER_CLASSES = [:RatioTapChanger, :PhaseTapChangerLinear, :PhaseTapChangerSymmetrical, :PhaseTapChangerAsymmetrical, :PhaseTapChangerTabular]
const _SHUNT_COMPENSATOR_CLASSES = [:LinearShuntCompensator, :NonlinearShuntCompensator]

# the delivered value of an SSH property, `nothing` when the store has none
function _sshStoreValue(obj::CIMObject, key::Symbol, prop::AbstractString)::Union{Nothing,String}
  v = get(obj.attrs, Symbol(prop), nothing)
  v === nothing || return v
  return get(obj.attrs, key, nothing)
end

# a tap position as written: integral positions as integers (the form a
# delivery uses; the read-back from ratio and shift carries about 1e-9 of
# noise, hence the tolerance), an estimated fractional one as a float
_tapStepText(x::Real)::String = abs(x - round(x)) < 1e-6 ? string(Int(round(x))) : fmtVal(x)

# The ids of the delivered models with one of `tags` among their profiles
function _deliveryModelIds(store::CGMESStore, tags)::Vector{String}
  ids = String[]
  for f in store.files
    f.skipped && continue
    isempty(f.model_id) && continue
    isempty(intersect(f.profiles, Set(tags))) && continue
    f.model_id in ids || push!(ids, f.model_id)
  end
  return ids
end

# Tap positions of the running net per tap changer mRID (as in the store):
# read back from ratio and shift of each transformer branch through the
# changer set the import stored (`tap_s_from_branch`, the function the tap
# estimation uses), so a step moved by a controller, by the estimation or by
# hand comes out as it is. A set whose position cannot be read keeps the
# delivered steps and is named in `notices`.
function _netTapPositions(net::Sparlectra.Net, notices::Vector{String})::Dict{String,Float64}
  out = Dict{String,Float64}()
  for br in net.branchVec
    set = Sparlectra.effective_tap_changers(br)
    (set === nothing || set.origin !== :cgmes || isempty(set.changers)) && continue
    s = Sparlectra.tap_s_from_branch(set, br)
    if s === nothing
      push!(notices, "tap position of transformer $(br.comp.cName) not readable from its ratio and shift; the delivered steps are written")
      continue
    end
    for (c, ch) in enumerate(set.changers)
      isempty(ch.mrid) && continue
      out[ch.mrid] = ch.neutral + s[c]
    end
  end
  return out
end

# The terminals of a branch element of the import: the terminals of the
# equipment, for a three-winding leg (keyed by its PowerTransformerEnd) the
# terminal of that end
function _elementTerminals(r::CGMESImportResult, obj::CIMObject)::Vector{String}
  if obj.class === :PowerTransformerEnd
    t = get(obj.refs, :Terminal, nothing)
    return t === nothing ? String[] : [t]
  end
  return [t.mrid for t in get(r.topo.terminals, obj.mrid, CIMObject[])]
end

# The values of the running net that replace delivered SSH values, per
# object mRID and store key. Only elements the import built have one; every
# other object keeps what the delivery says. Signs: loads (and asynchronous
# machines, which the import maps as loads) in load convention as stored,
# units stored injection-positive and written in the CGMES load convention.
function _sshStateValues(r::CGMESImportResult, net::Sparlectra.Net, taps::Dict{String,Float64})::Dict{String,Dict{Symbol,String}}
  store = r.store
  out = Dict{String,Dict{Symbol,String}}()
  setv!(mrid, key, val) = (get!(Dict{Symbol,String}, out, mrid)[key] = val)
  for (mrid, (kind, idx)) in r.element_by_mrid
    obj = get(store.objects, mrid, nothing)
    obj === nothing && continue
    cls = obj.class
    if kind === :link
      setv!(mrid, :open, string(net.linkVec[idx].status != 1))
    elseif kind === :load || kind === :generator || kind === :external_grid
      ps = net.prosumpsVec[idx]
      p = something(ps.pVal, 0.0)
      q = something(ps.qVal, 0.0)
      if cls in (:EnergyConsumer, :ConformLoad, :NonConformLoad, :StationSupply, :AsynchronousMachine)
        setv!(mrid, :p, fmtVal(p))
        setv!(mrid, :q, fmtVal(q))
      elseif cls in (:SynchronousMachine, :ExternalNetworkInjection, :EquivalentInjection)
        setv!(mrid, :p, fmtVal(-p))
        setv!(mrid, :q, fmtVal(-q))
      elseif cls === :StaticVarCompensator
        setv!(mrid, :q, fmtVal(-q))
      elseif cls === :EnergySource
        setv!(mrid, :activePower, fmtVal(-p))
        setv!(mrid, :reactivePower, fmtVal(-q))
      end
    elseif kind === :shunt
      # the import keys the charging of a line on one node "<line>#charging";
      # that is no shunt object of the delivery
      cls in _SHUNT_COMPENSATOR_CLASSES || continue
      net.shuntVec[idx].status == 1 || setv!(mrid, :sections, "0")
    elseif kind === :branch || kind === :transformer
      # a branch taken out of service leaves with its terminals disconnected
      net.branchVec[idx].status == 1 && continue
      for t in _elementTerminals(r, obj)
        setv!(t, :connected, "false")
      end
    end
  end
  for (mrid, pos) in taps
    setv!(mrid, :step, _tapStepText(pos))
  end
  return out
end

# one SSH property line
function _writeSshProperty(io::IO, prop::AbstractString, kind::Symbol, val::AbstractString)
  if kind === :enum
    # the store keeps an enum as its fragment (`OperatingMode.generator`)
    println(io, "    <cim:", prop, " rdf:resource=\"", CIM16_NS, val, "\"/>")
  elseif kind === :int
    # a delivery may write an integer as 2.0
    f = tryparse(Float64, val)
    println(io, "    <cim:", prop, ">", (f !== nothing && isinteger(f)) ? string(Int(f)) : val, "</cim:", prop, ">")
  else
    println(io, "    <cim:", prop, ">", xmlEscape(val), "</cim:", prop, ">")
  end
end

# The SSH profile: every object of an SSH class of the delivery (boundary
# objects excluded) with its SSH properties, the value of the net where
# `values` has one, else the delivered value. Two properties the importer
# defaults get the default written when the delivery has none, so the file
# is complete: Terminal.connected (true) and Switch.open (normalOpen, as
# _switchIsOpen reads it). Returns the SSH values written per mRID, which the
# SV writer reuses for SvTapStep and SvShuntCompensatorSections.
function _writeStateSSH(io::IO, store::CGMESStore, values::Dict{String,Dict{Symbol,String}})::Dict{String,Dict{Symbol,String}}
  written = Dict{String,Dict{Symbol,String}}()
  for (cls, props) in _SSH_CLASSES
    for obj in objectsOf(store, cls)
      obj.mrid in store.boundary && continue
      own = get(values, obj.mrid, nothing)
      lines = Tuple{String,Symbol,String}[]
      for (key, prop, kind) in props
        val = own === nothing ? nothing : get(own, key, nothing)
        val === nothing && (val = _sshStoreValue(obj, key, prop))
        if val === nothing && key === :connected
          val = "true"
        elseif val === nothing && key === :open
          val = string(something(boolval(obj, :normalOpen), false))
        end
        val === nothing && continue
        push!(lines, (prop, kind, val))
        get!(Dict{Symbol,String}, written, obj.mrid)[key] = val
      end
      isempty(lines) && continue
      println(io, "  <cim:", cls, " rdf:about=\"#", obj.mrid, "\">")
      for (prop, kind, val) in lines
        _writeSshProperty(io, prop, kind, val)
      end
      println(io, "  </cim:", cls, ">")
    end
  end
  return written
end

# The TP profile of the bus partition the import used: every TopologicalNode
# of the store (boundary nodes excluded, they stay in the boundary set) with
# its name, base voltage and container, and the node of every connectivity
# node and terminal. Written when the delivery has no TP (the import derived
# the nodes from the connectivity nodes) or when the import split a node at
# a retained switch; the file then replaces the delivered TP.
function _writeStateTP(io::IO, store::CGMESStore)
  for tn in objectsOf(store, :TopologicalNode)
    tn.mrid in store.boundary && continue
    println(io, "  <cim:TopologicalNode rdf:ID=\"", tn.mrid, "\">")
    println(io, "    <cim:IdentifiedObject.name>", xmlEscape(something(str(tn, :name), tn.mrid)), "</cim:IdentifiedObject.name>")
    for (key, prop) in ((:BaseVoltage, "TopologicalNode.BaseVoltage"), (:ConnectivityNodeContainer, "TopologicalNode.ConnectivityNodeContainer"))
      ref = get(tn.refs, key, nothing)
      ref === nothing || println(io, "    <cim:", prop, " rdf:resource=\"#", ref, "\"/>")
    end
    println(io, "  </cim:TopologicalNode>")
  end
  for (cls, prop) in ((:ConnectivityNode, "ConnectivityNode.TopologicalNode"), (:Terminal, "Terminal.TopologicalNode"))
    for obj in objectsOf(store, cls)
      obj.mrid in store.boundary && continue
      tn = get(obj.refs, :TopologicalNode, nothing)
      tn === nothing && continue
      println(io, "  <cim:", cls, " rdf:about=\"#", obj.mrid, "\">")
      println(io, "    <cim:", prop, " rdf:resource=\"#", tn, "\"/>")
      println(io, "  </cim:", cls, ">")
    end
  end
end

# SV objects the net-based writer does not know: the tap position of every
# tap changer and the sections of every shunt compensator of the delivery,
# as the SSH file states them (the tap position of the running net where it
# could be read)
function _writeStateSVExtra(io::IO, store::CGMESStore, ssh::Dict{String,Dict{Symbol,String}})
  for cls in _TAP_CHANGER_CLASSES, tc in objectsOf(store, cls)
    pos = get(get(ssh, tc.mrid, Dict{Symbol,String}()), :step, nothing)
    pos === nothing && continue
    println(io, "  <cim:SvTapStep rdf:ID=\"_", _svObjectId("SVTS", tc.mrid), "\">")
    println(io, "    <cim:SvTapStep.position>", pos, "</cim:SvTapStep.position>")
    println(io, "    <cim:SvTapStep.TapChanger rdf:resource=\"#", tc.mrid, "\"/>")
    println(io, "  </cim:SvTapStep>")
  end
  for cls in _SHUNT_COMPENSATOR_CLASSES, sh in objectsOf(store, cls)
    sec = get(get(ssh, sh.mrid, Dict{Symbol,String}()), :sections, nothing)
    sec === nothing && continue
    f = tryparse(Float64, sec)
    println(io, "  <cim:SvShuntCompensatorSections rdf:ID=\"_", _svObjectId("SVSC", sh.mrid), "\">")
    println(io, "    <cim:SvShuntCompensatorSections.sections>", (f !== nothing && isinteger(f)) ? string(Int(f)) : sec, "</cim:SvShuntCompensatorSections.sections>")
    println(io, "    <cim:SvShuntCompensatorSections.ShuntCompensator rdf:resource=\"#", sh.mrid, "\"/>")
    println(io, "  </cim:SvShuntCompensatorSections>")
  end
end

# a model id of the state export, minted over the delivered EQ ids, the
# profile and the stamp: a second export of the same state at the same
# stamp gets the same ids
_stateModelId(eqIds::Vector{String}, profile::AbstractString, created::Dates.DateTime)::String = string(UUIDs.uuid5(CGMES_UUID_NAMESPACE, string("STATE|", profile, "|", join(eqIds, ","), "|", Dates.format(created, "yyyy-mm-ddTHH:MM:SS"))))

"""
    writeCGMESDiagramLayout(path, diagrams; created = Dates.now(),
                            model_id = nothing, dependent_on = String[],
                            known = nothing, notices = nothing) -> String

Write a CGMES 2.4.15 diagram layout (DL) profile to the file `path` and
return the path. `diagrams` is an ordered collection of
`name => objects` (a `Vector` of pairs keeps the order, a `Dict` does not);
`objects` is a collection of `mrid => points`, where `mrid` names the
`IdentifiedObject` the object shows (a `TopologicalNode`, `ACLineSegment`,
`PowerTransformer`, switch, load, unit, with or without the leading
underscore) and `points` is a vector of `(x, y)` pairs in diagram units.

Per diagram one `Diagram` (`IdentifiedObject.name` = `name`, orientation
`negative`: x to the right, y down, the orientation of screen
coordinates), per object one `DiagramObject` with its
`DiagramObject.IdentifiedObject` reference, and per point one
`DiagramObjectPoint` with `sequenceNumber` (1, 2, ...), `xPosition` and
`yPosition`. A point is a symbol position, two or more points are a
polyline. The ids are uuid5 over the model id, the diagram name and the
mRID, so the same input gives the same file.

`model_id` is the `md:FullModel` id (minted from the diagram names and the
stamp without one), `dependent_on` the EQ model ids the profile refers to.
With a set `known` (mRIDs as in the delivery, leading underscore
included) an object is referred to as `_<mRID>`, or by the bare mRID when
only that is in `known`; an object with neither is left out and named in
`notices` (a warning without a sink). Throws `ArgumentError` for an object
without points or a point that is not a finite pair.
"""
function writeCGMESDiagramLayout(path::AbstractString, @nospecialize(diagrams); created::Dates.DateTime = Dates.now(), model_id::Union{Nothing,AbstractString} = nothing, dependent_on::Vector{String} = String[], known::Union{Nothing,AbstractSet{String}} = nothing, notices::Union{Nothing,Vector{String}} = nothing)
  dlist = Pair{String,Vector{Pair{String,Vector{NTuple{2,Float64}}}}}[]
  for (dname, objs) in diagrams
    items = Pair{String,Vector{NTuple{2,Float64}}}[]
    for (mrid, pts) in objs
      m = "_" * cgmesCanonicalMrid(String(mrid))
      # a delivery whose rdf:IDs have no leading underscore keys its objects
      # by the bare id: refer to the object under the name it has there
      if known !== nothing && !(m in known) && String(mrid) in known
        m = String(mrid)
      end
      isempty(pts) && throw(ArgumentError("writeCGMESDiagramLayout: object $(mrid) in diagram $(dname) has no point"))
      xy = NTuple{2,Float64}[]
      for p in pts
        (length(p) == 2 && all(isfinite, p)) || throw(ArgumentError("writeCGMESDiagramLayout: object $(mrid) in diagram $(dname) has the point $(p), expected a finite (x, y) pair"))
        push!(xy, (Float64(p[1]), Float64(p[2])))
      end
      if known !== nothing && !(m in known)
        msg = "diagram $(dname): object $(mrid) is no object of the delivery, left out"
        notices === nothing ? (@warn "CGMES DL export: $(msg)") : push!(notices, msg)
        continue
      end
      push!(items, m => xy)
    end
    push!(dlist, String(dname) => items)
  end
  mid = model_id === nothing ? string(UUIDs.uuid5(CGMES_UUID_NAMESPACE, string("DL|", join(first.(dlist), ","), "|", Dates.format(created, "yyyy-mm-ddTHH:MM:SS")))) : String(model_id)
  dlid(parts...) = string(UUIDs.uuid5(CGMES_UUID_NAMESPACE, join(("DL", mid, parts...), "|")))
  open(path, "w") do io
    writeXmlHeader(io, created)
    writeFullModel(io, mid, DL_PROFILES, dependent_on, created)
    for (dname, items) in dlist
      did = dlid("D", dname)
      println(io, "  <cim:Diagram rdf:ID=\"_", did, "\">")
      println(io, "    <cim:IdentifiedObject.name>", xmlEscape(dname), "</cim:IdentifiedObject.name>")
      println(io, "    <cim:Diagram.orientation rdf:resource=\"", CIM16_NS, "OrientationKind.negative\"/>")
      println(io, "  </cim:Diagram>")
      for (k, (m, xy)) in enumerate(items)
        # the running number keeps two objects of one element apart (an
        # element drawn twice in one diagram)
        oid = dlid("O", dname, m, k)
        println(io, "  <cim:DiagramObject rdf:ID=\"_", oid, "\">")
        println(io, "    <cim:DiagramObject.Diagram rdf:resource=\"#_", did, "\"/>")
        println(io, "    <cim:DiagramObject.IdentifiedObject rdf:resource=\"#", m, "\"/>")
        println(io, "  </cim:DiagramObject>")
        for (s, (x, y)) in enumerate(xy)
          println(io, "  <cim:DiagramObjectPoint rdf:ID=\"_", dlid("P", oid, s), "\">")
          println(io, "    <cim:DiagramObjectPoint.DiagramObject rdf:resource=\"#_", oid, "\"/>")
          println(io, "    <cim:DiagramObjectPoint.sequenceNumber>", s, "</cim:DiagramObjectPoint.sequenceNumber>")
          println(io, "    <cim:DiagramObjectPoint.xPosition>", fmtVal(x), "</cim:DiagramObjectPoint.xPosition>")
          println(io, "    <cim:DiagramObjectPoint.yPosition>", fmtVal(y), "</cim:DiagramObjectPoint.yPosition>")
          println(io, "  </cim:DiagramObjectPoint>")
        end
      end
    end
    println(io, "</rdf:RDF>")
  end
  return String(path)
end

"""
    writeCGMESStateProfiles(r::CGMESImportResult; net = r.net, path,
                            name = net.name, diagrams = nothing, tp = :auto,
                            created = Dates.now(), notices = nothing)
        -> NamedTuple (ssh, sv, tp, dl)

Write the state of a net imported with `importCGMES` as CGMES 2.4.15
profiles that load together with the delivered EQ: every object is
addressed by its mRID in the delivery (`r.store`), nothing is minted for
the equipment. Files in `path` (required, no default): `<name>_SSH.xml`, `<name>_SV.xml`, and
when needed `<name>_TP.xml` and `<name>_DL.xml`; the result holds their
paths (`nothing` for a file not written).

`net` is the net whose state is written: `r.net` or a copy of it (the
element indices of `r.element_by_mrid` must hold, so the copy must have
the same buses, branches, links, units and shunts; otherwise
`ArgumentError`).

- **SSH**: every SSH object of the delivery (terminals, switches, loads,
  machines, network and equivalent injections, static VAr compensators,
  shunt compensators, energy sources, tap changers, regulating controls,
  generating units, control areas). Where the net has the element, its
  value: `Switch.open` from the link of a retained switch, `p`/`q` of
  loads and units (load convention), `TapChanger.step` read back from ratio
  and shift of the transformer branch, `sections` 0 for a shunt out of
  service, `connected = false` on the terminals of a branch out of
  service (a delivered TP that carries `ACDCTerminal.connected` keeps
  its value on a reload, the reader keeps the first value: load the TP
  of `tp = :always` instead). Every other value is the delivered one (a
  switch the import merged into a bus keeps its position). DC classes are not written, one
  notice counts them.
- **SV**: `SvVoltage` per topological node and `SvPowerFlow` per terminal
  from the voltage state on `net` (as `writeCGMESFiles` writes them; set
  the estimated state on the net before the call), restricted to nodes and
  terminals of the delivery, plus `SvTapStep` per tap changer and
  `SvShuntCompensatorSections` per shunt compensator with the values of
  the SSH file.
- **TP** with `tp = :auto` only when the import derived its own nodes:
  the delivery has no TP (node-breaker EQ, the import grouped the
  connectivity nodes) or a node was split at a retained switch. Then the
  written TP holds every topological node of the import and the node of
  every connectivity node and terminal, and it replaces the delivered TP.
  `tp = :always` writes it in any case, `tp = :never` never (the SV then
  refers to nodes the delivered TP may not have).
- **DL** when `diagrams` is given: `writeCGMESDiagramLayout` with the
  delivery's objects as `known` set, so an mRID that is not in the
  delivery is left out with a notice.

Headers: SSH and DL depend on the delivered EQ models, TP on EQ, SV on the
TP (delivered or written, with the boundary TP) and the new SSH. Model
ids are uuid5 over the EQ ids, the profile and `created`.

`notices` collects what the export could not carry (a tap position not
readable, DC objects left out, DL objects not in the delivery, SV rows of
a delivery whose mRIDs have no leading underscore); without a
sink each line is a warning. Throws `ArgumentError` for a CGMES 3.0
delivery (the profiles are written in the 2.4.15 schema).
"""
function writeCGMESStateProfiles(r::CGMESImportResult; net::Sparlectra.Net = r.net, path::Union{Nothing,AbstractString} = nothing, name::AbstractString = net.name, @nospecialize(diagrams = nothing), tp::Symbol = :auto, created::Dates.DateTime = Dates.now(), notices::Union{Nothing,Vector{String}} = nothing)
  path === nothing && throw(ArgumentError(cgmes_missing_path_message("writeCGMESStateProfiles")))
  tp in (:auto, :always, :never) || throw(ArgumentError("writeCGMESStateProfiles: tp must be :auto, :always or :never, got :$(tp)"))
  store = r.store
  store.version == "3.0" && throw(ArgumentError("writeCGMESStateProfiles: the delivery is CGMES 3.0; the state profiles are written in the 2.4.15 schema only"))
  # the element indices of the import must address the same elements
  for (field, label) in ((:nodeVec, "buses"), (:branchVec, "branches"), (:linkVec, "links"), (:prosumpsVec, "units"), (:shuntVec, "shunts"))
    length(getfield(net, field)) == length(getfield(r.net, field)) || throw(ArgumentError("writeCGMESStateProfiles: the net has $(length(getfield(net, field))) $(label), the import $(length(getfield(r.net, field))); pass the imported net or a copy of it"))
  end
  msgs = String[]

  eqIds = _deliveryModelIds(store, (:EQ, :EQ_OP, :EQ_SC))
  tpDelivered = _deliveryModelIds(store, (:TP,))
  tpBoundary = _deliveryModelIds(store, (:TP_BD,))
  derived = any(tn -> tn.source in ("topology-processor", "retained-switch split"), objectsOf(store, :TopologicalNode))
  writeTP = tp === :always || (tp === :auto && (isempty(tpDelivered) || derived))
  tp === :never && derived && push!(msgs, "the import derived topological nodes the delivered TP does not have, and tp = :never writes no TP: the SV refers to them")

  sshId = _stateModelId(eqIds, "SSH", created)
  svId = _stateModelId(eqIds, "SV", created)
  tpId = _stateModelId(eqIds, "TP", created)

  ndc = sum(length(objectsOf(store, c)) for c in _SSH_NOT_WRITTEN)
  ndc > 0 && push!(msgs, "$(ndc) DC object(s) (converters, DC lines and terminals) are not written to the SSH; their operating point is missing in it")

  taps = _netTapPositions(net, msgs)
  values = _sshStateValues(r, net, taps)

  sshPath = joinpath(path, string(name, "_SSH.xml"))
  svPath = joinpath(path, string(name, "_SV.xml"))
  tpPath = writeTP ? joinpath(path, string(name, "_TP.xml")) : nothing
  dlPath = diagrams === nothing ? nothing : joinpath(path, string(name, "_DL.xml"))

  written = open(sshPath, "w") do io
    writeXmlHeader(io, created)
    writeFullModel(io, sshId, SSH_PROFILES, eqIds, created)
    w = _writeStateSSH(io, store, values)
    println(io, "</rdf:RDF>")
    w
  end
  if writeTP
    open(tpPath, "w") do io
      writeXmlHeader(io, created)
      writeFullModel(io, tpId, TP_PROFILES, eqIds, created)
      _writeStateTP(io, store)
      println(io, "</rdf:RDF>")
    end
  end

  # buildContext names the TopologicalNodes and terminals of the net through
  # net.cgmes_ids, where the import recorded the delivered mRIDs; it mints
  # ids for the keys the import did not record (and records them). Those are
  # restored afterwards, so the caller's net is left as it was, and the
  # filter below drops every row with a minted id.
  saved = copy(net.cgmes_ids)
  ctx = try
    buildContext(net)
  finally
    if length(net.cgmes_ids) != length(saved)
      empty!(net.cgmes_ids)
      merge!(net.cgmes_ids, saved)
    end
  end
  # writeSVFile addresses every object as "_<id>" (the ids of net.cgmes_ids
  # are canonical, without the underscore). A delivery whose rdf:IDs carry
  # no leading underscore (valid NCNames, rare in 2.4.15) has its objects
  # under the bare id: those rows would point nowhere, so they are dropped
  # like minted ids, but counted and named in a notice instead of leaving
  # an SV without state and without a word
  bare = Ref(0)
  function inDelivery(id)
    haskey(store.objects, string("_", id)) && return true
    haskey(store.objects, id) && (bare[] += 1)
    return false
  end
  svDeps = vcat(writeTP ? [tpId] : tpDelivered, tpBoundary, [sshId])
  writeSVFile(net, ctx, svPath, created; model_id = svId, dependent_on = svDeps, keep = inDelivery, extra = io -> _writeStateSVExtra(io, store, written))
  bare[] > 0 && push!(msgs, "$(bare[]) SvVoltage/SvPowerFlow row(s) left out: their node or terminal has an mRID without leading underscore in the delivery, and the SV writer addresses objects as _<mRID>")

  if dlPath !== nothing
    writeCGMESDiagramLayout(dlPath, diagrams; created = created, model_id = _stateModelId(eqIds, "DL", created), dependent_on = eqIds, known = Set(keys(store.objects)), notices = msgs)
  end

  if notices === nothing
    for m in msgs
      @warn "CGMES state export: $(m)"
    end
  else
    append!(notices, msgs)
  end
  return (ssh = sshPath, sv = svPath, tp = tpPath, dl = dlPath)
end
