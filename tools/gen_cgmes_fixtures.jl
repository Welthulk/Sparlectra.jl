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

# file: tools/gen_cgmes_fixtures.jl
# purpose: build the checked-in CGMES test deliveries under
#          data/cgmes_demo/<case>/ from the shipped cases: import the
#          case, give its elements unique names, solve it with the
#          rectangular solver and the Q limits, export EQ+TP+SSH+SV
#          with writeCGMESFiles under a FIXED header stamp. The output is
#          byte-reproducible (deterministic uuid5 ids, pinned `created`), so
#          rerunning the script on an unchanged case leaves git clean. The
#          breakers of the lines are written beside the profiles, see
#          write_line_breakers. No
#          zip is written; the tests pack one at run time when they need it.
#
# usage: julia --project=lib/SparlectraAdapters tools/gen_cgmes_fixtures.jl [sp_case14 ...]

using Sparlectra
using SparlectraAdapters
using Dates
using Printf

# One stamp for every fixture: `created` is the only time-dependent value
# in the exported profiles, so pinning it is what makes the regeneration
# byte-identical. The tests that re-export an imported fixture use the same
# value (test/test_cgmes_export.jl, _EXPORT_STAMP).
const CGMES_FIXTURE_STAMP = DateTime(2026, 1, 1, 12, 0, 0)

const _DATA_DIR = normpath(joinpath(@__DIR__, "..", "data"))
const _ADAPTERS_DATA_DIR = normpath(joinpath(@__DIR__, "..", "lib", "SparlectraAdapters", "data"))
const _FIXTURE_ROOT = joinpath(_ADAPTERS_DATA_DIR, "cgmes_demo")

# The MATPOWER import options of the workshops and of load_fixture_net in
# the test suite (test/test_runner_helpers.jl); the fixture must be the same
# network the tests compare against.
function _load_matpower(path::AbstractString)
  return createNetFromMatPowerFile(
    filename = path,
    flatstart = false,
    enable_pq_gen_controllers = true,
    bus_shunt_model = :admittance,
    matpower_shift_sign = 1.0,
    matpower_shift_unit = :deg,
    matpower_ratio = :normal,
    tap_changer_model = :ideal,
    apply_bus_names = true,
  )
end

# case name => loader. sp_case14 carries the OLTC tap controller, sp_case118
# the Q-limited units and synchronous condensers, sp_casePST the
# phase-shifting transformer and a bus link.
const CGMES_FIXTURE_CASES = [
  "sp_case14" => () -> importSCF(joinpath(_DATA_DIR, "scf", "sp_case14.scf.json")),
  "sp_case118" => () -> _load_matpower(joinpath(_ADAPTERS_DATA_DIR, "mpower", "sp_case118.m")),
  "sp_casePST" => () -> importSCF(joinpath(_DATA_DIR, "scf", "sp_casePST.scf.json")),
]

# The exporter writes ratio-tap machinery (RatioTapChanger range, neutral,
# current step) only from `PowerTransformerTaps` on a transformer winding,
# and a voltage tap controller only when every group member carries that
# machinery. The SCF and MATPOWER importers fill the branch nameplate
# instead (has_ratio_tap, tap_step, tap_min, tap_max, tap_ratio on the
# cascade grid tap = neutral / (1 + n * step)); this maps the nameplate back
# onto the winding so the OLTC controller of sp_case14 reaches the delivery
# as a TapChangerControl. Transformer branches and net.trafos pair
# positionally, the same pairing the exporter relies on.
function _winding_taps_from_nameplate!(net::Net)
  # by build kind, not by the B_2WT_ name marker: SCF cases restore their
  # own branch names, so the marker is missing on sp_case14's transformers
  trafo_branches = [br for br in net.branchVec if Sparlectra._branch_build_kind(br) === :transformer]
  length(trafo_branches) == length(net.trafos) || return 0
  applied = 0
  for (tf, br) in zip(net.trafos, trafo_branches)
    br.has_ratio_tap && br.tap_step > 0.0 || continue
    tf.side1.taps === nothing && tf.side2.taps === nothing || continue
    base = br.ratio
    step_of(ratio) = round(Int, (base / ratio - 1.0) / br.tap_step)
    vn1 = Sparlectra.getNodeVn(net.nodeVec[br.fromBus])
    tf.side1.taps = Sparlectra.PowerTransformerTaps(
      Vn_kV = vn1,
      step = step_of(br.tap_ratio),
      lowStep = step_of(br.tap_max),
      highStep = step_of(br.tap_min),
      neutralStep = 0,
      voltageIncrement_kV = vn1 * br.tap_step,
    )
    applied += 1
  end
  return applied
end

# The importers name lines, loads and machines after their voltage level
# (ACL_110.0, Gen_110), so an export of the plain import carries one name
# on every line of a level. The delivery gets the names of the source case
# instead:
#   - a line or transformer takes the name of its branch when the case gives
#     it one (SCF branch names); a generated branch name
#     (B_<kind>_<kV>_<from>_<to>, bus indices) is replaced by
#     <prefix>_<from bus>_<to bus> with the prefix of the importer's name
#     (ACL, 2WT), with _<k> for the k-th parallel element;
#   - a load, machine or shunt keeps its name when no other element of its
#     class carries it, else it becomes <prefix>_<bus name> with the prefix
#     of the importer's name (Gen, Ld, Sh), with _<k> for the k-th such
#     element on the bus.
# The element names leave the mRIDs alone: the exporter mints them from bus
# names and per-bus counters. The bus names do enter them, so sp_case118,
# built with the bus names of its MATPOWER file (apply_bus_names), carries
# mRIDs from those names (1204 of its 1211 rdf:IDs changed when they came in).
const _GENERATED_BRANCH_NAME = r"^B_[A-Za-z0-9]+_\d+_\d+_\d+$"

function _unique_fixture_names!(net::Net)
  busname = Sparlectra.bus_name_by_idx(net)
  parallel = Dict{Tuple{String,String},Int}()
  pair_count = Dict{Tuple{String,String},Int}()
  for br in net.branchVec
    key = (busname[br.fromBus], busname[br.toBus])
    pair_count[key] = get(pair_count, key, 0) + 1
  end
  function branch_name(br, element_name)
    source = br.comp.cName
    !occursin(_GENERATED_BRANCH_NAME, source) && count(b -> b.comp.cName == source, net.branchVec) == 1 && return source
    key = (busname[br.fromBus], busname[br.toBus])
    k = parallel[key] = get(parallel, key, 0) + 1
    base = string(first(split(element_name, '_')), "_", key[1], "_", key[2])
    return pair_count[key] == 1 ? base : string(base, "_", k)
  end
  line_branch = SparlectraAdapters.CGMESImporter._cgmesLineBranchIdx(net, busname)
  trafo_branches = [br for br in net.branchVec if Sparlectra._branch_build_kind(br) === :transformer]
  length(trafo_branches) == length(net.trafos) || error(string(net.name, ": ", length(net.trafos), " transformers against ", length(trafo_branches), " transformer branches"))
  for (i, line) in enumerate(net.linesAC)
    line.comp.cName = branch_name(net.branchVec[line_branch[i]], line.comp.cName)
  end
  for (tf, br) in zip(net.trafos, trafo_branches)
    tf.comp.cName = branch_name(br, tf.comp.cName)
  end
  function bus_element_names!(comps, bus_of)
    names = [c.cName for c in comps]
    seen = Dict{Tuple{String,Int},Int}()
    on_bus = Dict{Tuple{String,Int},Int}()
    prefix(c) = first(split(c.cName, '_'))
    for c in comps
      key = (prefix(c), bus_of(c))
      on_bus[key] = get(on_bus, key, 0) + 1
    end
    for c in comps
      count(==(c.cName), names) == 1 && continue
      key = (prefix(c), bus_of(c))
      k = seen[key] = get(seen, key, 0) + 1
      c.cName = on_bus[key] == 1 ? string(key[1], "_", busname[key[2]]) : string(key[1], "_", busname[key[2]], "_", k)
    end
  end
  bus_element_names!([ps.comp for ps in net.prosumpsVec], c -> Int(c.cFrom_bus))
  bus_element_names!([sh.comp for sh in net.shuntVec], c -> Int(c.cFrom_bus))
  return nothing
end

# Every element name of a profile file once: the exporter suffixes the
# auxiliary objects of an element (_T1, _GU, _RC, _RTC) with its name, so a
# repeated name means two elements share one.
function _assert_unique_names(file::AbstractString)
  names = [m.captures[1] for m in eachmatch(r"<cim:IdentifiedObject.name>([^<]*)</cim:IdentifiedObject.name>", read(file, String)) if m.captures[1] != "PATL"]
  dup = sort!(unique(n for n in names if count(==(n), names) > 1))
  isempty(dup) || error(string(basename(file), ": names used more than once: ", join(first(dup, 10), ", ")))
  return length(names)
end

# A unit at a reactive limit in the fixture solve keeps its voltage control
# in the delivery (RegulatingControl, target); its SSH q states the limit it
# holds, the SV the voltage below or above the target. Several units on one
# bus hold their own limits together. The importer reads minQ/maxQ as the
# hull of both sign readings; a unit pinned on the narrower side of an
# asymmetric pair would not pin after a re-import, so the build refuses it.
function _units_at_qlimit!(net::Net)::Int
  n = 0
  for (bus, side) in net.qLimitEvents
    for ps in net.prosumpsVec
      Sparlectra.isGenerator(ps) && Sparlectra.getPosumerBusIndex(ps) == bus || continue
      (ps.minQ === nothing || ps.maxQ === nothing) && continue
      limit = side === :max ? ps.maxQ : ps.minQ
      hull = side === :max ? max(ps.maxQ, -ps.minQ) : min(ps.minQ, -ps.maxQ)
      limit == hull || error(string(net.name, ": ", ps.comp.cName, " holds its ", side, " limit ", limit, " MVAr, the import hull gives ", hull, " MVAr"))
      ps.qVal = limit
      n += 1
    end
  end
  return n
end

function build_cgmes_fixture(case::AbstractString, loader)
  net = loader()
  windings = _winding_taps_from_nameplate!(net)
  # the exporter names the profile files after the net, so the fixture
  # folder and the file prefix agree regardless of what the case file calls
  # itself
  net.name = String(case)
  _unique_fixture_names!(net)
  # The SV is the solution with the Q limits the EQ file declares, so no
  # SvPowerFlow of a machine lies outside its minQ/maxQ. A re-import solved
  # with Q limits reaches the same active set and reproduces the SV to the
  # rounding of the files (_units_at_qlimit! checks the limits against the
  # importer's hull).
  ite, erg = runpf!(net, 60, 1e-8, 0; method = :rectangular, qlimits_enabled = true)
  erg == 0 || error(string(case, ": power flow did not converge (erg = ", erg, ")"))
  pinned = _units_at_qlimit!(net)
  outdir = joinpath(_FIXTURE_ROOT, case)
  mkpath(outdir)
  # start from an empty folder so a renamed or dropped profile never lingers;
  # the diagram layout <case>_DL.xml stays: it is drawing data generated
  # once, its objects keep their mRIDs as long as the EQ does
  for f in readdir(outdir; join = true)
    basename(f) == string(case, "_DL.xml") || rm(f)
  end
  notices = String[]
  files = writeCGMESFiles(net; path = outdir, created = CGMES_FIXTURE_STAMP, notices = notices)
  total = 0
  println(case, ": ", length(net.nodeVec), " buses, ", length(net.branchVec), " branches, solved in ", ite, " iterations with Q limits, ", pinned, " unit(s) at a reactive limit, ", windings, " winding(s) with ratio-tap machinery from the branch nameplate")
  for f in files
    _assert_unique_names(f)
    sz = filesize(f)
    total += sz
    @printf("  %-22s %9d bytes\n", basename(f), sz)
  end
  @printf("  %-22s %9d bytes\n", "total", total)
  for n in notices
    println("  exporter notice: ", n)
  end
  return total
end

# --- sp_case6_igm: two operator models and a boundary set -------------------
#
# A hand-written CGM, not an export: the exporter writes one model, and the
# area of a bus in a CGMES import comes from the operator model that defines
# it (cgmes_import.area_source). Six 110 kV buses:
#
#   Nord (http://nord.example/sparlectra): Holm (ExternalNetworkInjection,
#     slack), Rabe (load); sub-regions Nord-West (Holm) and Nord-Ost (Rabe)
#     of the region Nord; control area CA_Nord
#   Sued (http://sued.example/sparlectra): Marbach and Nesselau (loads);
#     sub-region Sued of the region Sued; control area CA_Sued
#   boundary set: the X nodes XN_Rabe_Mar and XN_Holm_Nes
#
# Each tie line is two halves, one in each operator model, joined at its X
# node (L_Rabe_X1 + L_X1_Mar, L_Holm_X2 + L_X2_Nes); the TieFlow objects sit
# on the X-side terminals of the halves. Lines 0.12 + j0.4 ohm/km, 9.5 nF/km.
# The files carry no version stamp, so a release does not change them.

const _IGM_NS = """xmlns:cim="http://iec.ch/TC57/2013/CIM-schema-cim16#" xmlns:md="http://iec.ch/TC57/61970-552/ModelDescription/1#" xmlns:rdf="http://www.w3.org/1999/02/22-rdf-syntax-ns#\""""
const _IGM_PROFILE = Dict(
  :EQ => "http://entsoe.eu/CIM/EquipmentCore/3/1",
  :TP => "http://entsoe.eu/CIM/Topology/4/1",
  :SSH => "http://entsoe.eu/CIM/SteadyStateHypothesis/1/1",
  :EQ_BD => "http://entsoe.eu/CIM/EquipmentBoundary/3/1",
  :TP_BD => "http://entsoe.eu/CIM/TopologyBoundary/3/1",
)
const _IGM_AUTHORITY = Dict("Nord" => "http://nord.example/sparlectra", "Sued" => "http://sued.example/sparlectra", "BD" => "http://boundary.example/sparlectra")

# name, operator, sub-region
const _IGM_BUSES = [("Holm", "Nord", "Nord-West"), ("Rabe", "Nord", "Nord-Ost"), ("Marbach", "Sued", "Sued"), ("Nesselau", "Sued", "Sued")]
const _IGM_XNODES = ["XN_Rabe_Mar", "XN_Holm_Nes"]
# name, operator, from, to, km; an X node as end makes the line a tie half
const _IGM_LINES = [
  ("L_Holm_Rabe", "Nord", "Holm", "Rabe", 20.0),
  ("L_Rabe_X1", "Nord", "Rabe", "XN_Rabe_Mar", 15.0),
  ("L_Holm_X2", "Nord", "Holm", "XN_Holm_Nes", 25.0),
  ("L_X1_Mar", "Sued", "XN_Rabe_Mar", "Marbach", 10.0),
  ("L_X2_Nes", "Sued", "XN_Holm_Nes", "Nesselau", 20.0),
  ("L_Mar_Nes", "Sued", "Marbach", "Nesselau", 12.0),
]
# bus => (P MW, Q Mvar), load sign
const _IGM_LOADS = Dict("Rabe" => (30.0, 10.0), "Marbach" => (25.0, 8.0), "Nesselau" => (15.0, 5.0))

_igm_id(parts...) = string("_", join(parts, "_"))
_igm_fmt(x::Float64) = @sprintf("%.6g", x)

function _igm_head(io, profile::Symbol, op::AbstractString)
  println(io, """<?xml version="1.0" encoding="UTF-8"?>""")
  println(io, "<rdf:RDF ", _IGM_NS, ">")
  println(io, "  <md:FullModel rdf:about=\"urn:uuid:sp-case6-igm-", lowercase(op), "-", lowercase(String(profile)), "\">")
  println(io, "    <md:Model.scenarioTime>2026-01-01T12:00:00Z</md:Model.scenarioTime>")
  println(io, "    <md:Model.description>sp_case6_igm, operator model ", op, "</md:Model.description>")
  println(io, "    <md:Model.profile>", _IGM_PROFILE[profile], "</md:Model.profile>")
  println(io, "    <md:Model.modelingAuthoritySet>", _IGM_AUTHORITY[op], "</md:Model.modelingAuthoritySet>")
  println(io, "  </md:FullModel>")
end

_igm_name(io, name) = println(io, "    <cim:IdentifiedObject.name>", name, "</cim:IdentifiedObject.name>")

function _igm_terminal(io, eq::AbstractString, seq::Int)
  println(io, "  <cim:Terminal rdf:ID=\"", _igm_id("t", eq, seq), "\">")
  println(io, "    <cim:Terminal.ConductingEquipment rdf:resource=\"#", _igm_id(eq), "\"/>")
  println(io, "    <cim:ACDCTerminal.sequenceNumber>", seq, "</cim:ACDCTerminal.sequenceNumber>")
  println(io, "  </cim:Terminal>")
end

_igm_tn(bus) = _igm_id("tn", bus)

function _igm_eq(op::AbstractString)::String
  io = IOBuffer()
  _igm_head(io, :EQ, op)
  regions = op == "Nord" ? ["Nord-West", "Nord-Ost"] : ["Sued"]
  println(io, "  <cim:GeographicalRegion rdf:ID=\"", _igm_id("gr", op), "\">")
  _igm_name(io, op)
  println(io, "  </cim:GeographicalRegion>")
  for r in regions
    println(io, "  <cim:SubGeographicalRegion rdf:ID=\"", _igm_id("sgr", r), "\">")
    _igm_name(io, r)
    println(io, "    <cim:SubGeographicalRegion.Region rdf:resource=\"#", _igm_id("gr", op), "\"/>")
    println(io, "  </cim:SubGeographicalRegion>")
  end
  for (bus, o, r) in _IGM_BUSES
    o == op || continue
    println(io, "  <cim:Substation rdf:ID=\"", _igm_id("ss", bus), "\">")
    _igm_name(io, bus)
    println(io, "    <cim:Substation.Region rdf:resource=\"#", _igm_id("sgr", r), "\"/>")
    println(io, "  </cim:Substation>")
    println(io, "  <cim:VoltageLevel rdf:ID=\"", _igm_id("vl", bus), "\">")
    _igm_name(io, string(bus, "_110"))
    println(io, "    <cim:VoltageLevel.Substation rdf:resource=\"#", _igm_id("ss", bus), "\"/>")
    println(io, "    <cim:VoltageLevel.BaseVoltage rdf:resource=\"#_bv110\"/>")
    println(io, "  </cim:VoltageLevel>")
  end
  if op == "Nord"
    println(io, "  <cim:ExternalNetworkInjection rdf:ID=\"_eni_Holm\">")
    _igm_name(io, "Grid_Holm")
    println(io, "    <cim:ExternalNetworkInjection.referencePriority>1</cim:ExternalNetworkInjection.referencePriority>")
    println(io, "  </cim:ExternalNetworkInjection>")
    _igm_terminal(io, "eni_Holm", 1)
  end
  for (bus, _) in sort!(collect(_IGM_LOADS))
    any(b -> b[1] == bus && b[2] == op, _IGM_BUSES) || continue
    println(io, "  <cim:EnergyConsumer rdf:ID=\"", _igm_id("load", bus), "\">")
    _igm_name(io, string("Load_", bus))
    println(io, "  </cim:EnergyConsumer>")
    _igm_terminal(io, string("load_", bus), 1)
  end
  bch = 2pi * 50.0 * 9.5e-9
  for (name, o, _, _, km) in _IGM_LINES
    o == op || continue
    println(io, "  <cim:ACLineSegment rdf:ID=\"", _igm_id(name), "\">")
    _igm_name(io, name)
    println(io, "    <cim:ACLineSegment.r>", _igm_fmt(0.12 * km), "</cim:ACLineSegment.r>")
    println(io, "    <cim:ACLineSegment.x>", _igm_fmt(0.4 * km), "</cim:ACLineSegment.x>")
    println(io, "    <cim:ACLineSegment.bch>", _igm_fmt(bch * km), "</cim:ACLineSegment.bch>")
    println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_bv110\"/>")
    println(io, "  </cim:ACLineSegment>")
    _igm_terminal(io, name, 1)
    _igm_terminal(io, name, 2)
  end
  println(io, "  <cim:ControlArea rdf:ID=\"", _igm_id("ca", op), "\">")
  _igm_name(io, string("CA_", op))
  println(io, "    <cim:ControlArea.type rdf:resource=\"http://iec.ch/TC57/2013/CIM-schema-cim16#ControlAreaTypeKind.Interchange\"/>")
  println(io, "  </cim:ControlArea>")
  for (name, o, f, t, _) in _IGM_LINES
    o == op || continue
    for (seq, bus) in ((1, f), (2, t))
      bus in _IGM_XNODES || continue
      println(io, "  <cim:TieFlow rdf:ID=\"", _igm_id("tf", name), "\">")
      println(io, "    <cim:TieFlow.ControlArea rdf:resource=\"#", _igm_id("ca", op), "\"/>")
      println(io, "    <cim:TieFlow.positiveFlowIn>true</cim:TieFlow.positiveFlowIn>")
      println(io, "    <cim:TieFlow.Terminal rdf:resource=\"#", _igm_id("t", name, seq), "\"/>")
      println(io, "  </cim:TieFlow>")
    end
  end
  println(io, "</rdf:RDF>")
  return String(take!(io))
end

function _igm_tp(op::AbstractString)::String
  io = IOBuffer()
  _igm_head(io, :TP, op)
  for (bus, o, _) in _IGM_BUSES
    o == op || continue
    println(io, "  <cim:TopologicalNode rdf:ID=\"", _igm_tn(bus), "\">")
    _igm_name(io, bus)
    println(io, "    <cim:TopologicalNode.BaseVoltage rdf:resource=\"#_bv110\"/>")
    println(io, "    <cim:TopologicalNode.ConnectivityNodeContainer rdf:resource=\"#", _igm_id("vl", bus), "\"/>")
    println(io, "  </cim:TopologicalNode>")
  end
  term(eq, seq, bus) = println(io, "  <cim:Terminal rdf:about=\"#", _igm_id("t", eq, seq), "\">\n    <cim:Terminal.TopologicalNode rdf:resource=\"#", _igm_tn(bus), "\"/>\n  </cim:Terminal>")
  op == "Nord" && term("eni_Holm", 1, "Holm")
  for (bus, _) in sort!(collect(_IGM_LOADS))
    any(b -> b[1] == bus && b[2] == op, _IGM_BUSES) && term(string("load_", bus), 1, bus)
  end
  for (name, o, f, t, _) in _IGM_LINES
    o == op || continue
    term(name, 1, f)
    term(name, 2, t)
  end
  println(io, "</rdf:RDF>")
  return String(take!(io))
end

function _igm_ssh(op::AbstractString)::String
  io = IOBuffer()
  _igm_head(io, :SSH, op)
  if op == "Nord"
    println(io, "  <cim:ExternalNetworkInjection rdf:about=\"#_eni_Holm\">")
    println(io, "    <cim:ExternalNetworkInjection.p>-70</cim:ExternalNetworkInjection.p>")
    println(io, "    <cim:ExternalNetworkInjection.q>-23</cim:ExternalNetworkInjection.q>")
    println(io, "  </cim:ExternalNetworkInjection>")
  end
  for (bus, (p, q)) in sort!(collect(_IGM_LOADS))
    any(b -> b[1] == bus && b[2] == op, _IGM_BUSES) || continue
    println(io, "  <cim:EnergyConsumer rdf:about=\"#", _igm_id("load", bus), "\">")
    println(io, "    <cim:EnergyConsumer.p>", _igm_fmt(p), "</cim:EnergyConsumer.p>")
    println(io, "    <cim:EnergyConsumer.q>", _igm_fmt(q), "</cim:EnergyConsumer.q>")
    println(io, "  </cim:EnergyConsumer>")
  end
  eqs = String[]
  op == "Nord" && push!(eqs, "eni_Holm")
  append!(eqs, [string("load_", b) for (b, o, _) in _IGM_BUSES if o == op && haskey(_IGM_LOADS, b)])
  for e in eqs
    println(io, "  <cim:Terminal rdf:about=\"#", _igm_id("t", e, 1), "\">\n    <cim:ACDCTerminal.connected>true</cim:ACDCTerminal.connected>\n  </cim:Terminal>")
  end
  for (name, o, _, _, _) in _IGM_LINES
    o == op || continue
    for seq in 1:2
      println(io, "  <cim:Terminal rdf:about=\"#", _igm_id("t", name, seq), "\">\n    <cim:ACDCTerminal.connected>true</cim:ACDCTerminal.connected>\n  </cim:Terminal>")
    end
  end
  println(io, "</rdf:RDF>")
  return String(take!(io))
end

function _igm_eq_bd()::String
  io = IOBuffer()
  _igm_head(io, :EQ_BD, "BD")
  println(io, "  <cim:BaseVoltage rdf:ID=\"_bv110\">\n    <cim:BaseVoltage.nominalVoltage>110</cim:BaseVoltage.nominalVoltage>\n  </cim:BaseVoltage>")
  for x in _IGM_XNODES
    println(io, "  <cim:Line rdf:ID=\"", _igm_id("bdline", x), "\">")
    _igm_name(io, string("Line_", x))
    println(io, "  </cim:Line>")
    println(io, "  <cim:ConnectivityNode rdf:ID=\"", _igm_id("cn", x), "\">")
    _igm_name(io, x)
    println(io, "    <cim:ConnectivityNode.ConnectivityNodeContainer rdf:resource=\"#", _igm_id("bdline", x), "\"/>")
    println(io, "  </cim:ConnectivityNode>")
  end
  println(io, "</rdf:RDF>")
  return String(take!(io))
end

function _igm_tp_bd()::String
  io = IOBuffer()
  _igm_head(io, :TP_BD, "BD")
  for x in _IGM_XNODES
    println(io, "  <cim:TopologicalNode rdf:ID=\"", _igm_tn(x), "\">")
    _igm_name(io, x)
    println(io, "    <cim:TopologicalNode.BaseVoltage rdf:resource=\"#_bv110\"/>")
    println(io, "    <cim:TopologicalNode.ConnectivityNodeContainer rdf:resource=\"#", _igm_id("bdline", x), "\"/>")
    println(io, "  </cim:TopologicalNode>")
  end
  println(io, "</rdf:RDF>")
  return String(take!(io))
end

function build_igm_fixture(case::AbstractString)
  outdir = joinpath(_FIXTURE_ROOT, case)
  mkpath(outdir)
  # the diagram layout <case>_DL.xml stays (see build_cgmes_fixture)
  for f in readdir(outdir; join = true)
    basename(f) == string(case, "_DL.xml") || rm(f)
  end
  files = [
    "$(case)_Nord_EQ.xml" => _igm_eq("Nord"), "$(case)_Nord_TP.xml" => _igm_tp("Nord"), "$(case)_Nord_SSH.xml" => _igm_ssh("Nord"),
    "$(case)_Sued_EQ.xml" => _igm_eq("Sued"), "$(case)_Sued_TP.xml" => _igm_tp("Sued"), "$(case)_Sued_SSH.xml" => _igm_ssh("Sued"),
    "$(case)_BD_EQ.xml" => _igm_eq_bd(), "$(case)_BD_TP.xml" => _igm_tp_bd(),
  ]
  total = 0
  println(case, ": hand-written CGM, two operator models and a boundary set")
  for (name, text) in files
    write(joinpath(outdir, name), text)
    total += sizeof(text)
    @printf("  %-26s %9d bytes\n", name, sizeof(text))
  end
  @printf("  %-26s %9d bytes\n", "total", total)
  return total
end

# --- line breakers -----------------------------------------------------------
#
# A delivery with a diagram layout gets a closed breaker at every line end in
# a substation, in files of their own (<case>_SW_EQ, _SW_TP, _SW_SSH and
# _SW_DL), so the four exported profiles stay what the exporter writes. The
# bus of a line end becomes one topological node with a connectivity node for
# the busbar and one per line end, the breaker between the two. The import
# merges a closed breaker into its node, so buses, branches and results are
# those of the case; cgmes_import.switch_positions (a click on the switch in
# the line diagram of a run) splits the node and opens the line end. An
# X node of the boundary set gets no breaker.
const _SW_PROFILES = [
  "EQ" => "http://entsoe.eu/CIM/EquipmentOperation/3/1",
  "TP" => "http://entsoe.eu/CIM/Topology/4/1",
  "SSH" => "http://entsoe.eu/CIM/SteadyStateHypothesis/1/1",
  "DL" => "http://entsoe.eu/CIM/DiagramLayout/3/1",
]
# distance of the breaker from the busbar in diagram units; neighbouring
# line ends on one bar are at least 8.6 units apart
const _SW_DISTANCE = 16.0

_sw_id(parts...) = string("_", Base.UUID(SparlectraAdapters.CGMESImporter.UUIDs.uuid5(SparlectraAdapters.CGMESImporter.CGMES_UUID_NAMESPACE, join(parts, "|"))))

# connectivity nodes: when the import splits a node, the part with the
# smallest connectivity node keeps the bus name. The first digit makes that
# the busbar (0) and never a line end (1 instead of 0)
_sw_bar_node(case, tn) = (id = _sw_id(case, "bar", tn); string("_0", id[3:end]))
_sw_end_node(case, t) = (id = _sw_id(case, "end", t); id[2] == '0' ? string("_1", id[3:end]) : id)

# the point `d` along a route from its first point, at most the middle of
# the first segment
function _sw_point(route::Vector{Tuple{Float64,Float64}}, d::Float64)
  (x1, y1), (x2, y2) = route[1], route[2]
  len = hypot(x2 - x1, y2 - y1)
  t = min(d / len, 0.5)
  return (round(x1 + t * (x2 - x1); digits = 2), round(y1 + t * (y2 - y1); digits = 2))
end

# distance of a point from the busbar drawn through `bar`
function _sw_bar_distance(p, bar)
  length(bar) == 1 && return hypot(p[1] - bar[1][1], p[2] - bar[1][2])
  (x1, y1), (x2, y2) = first(bar), last(bar)
  l2 = (x2 - x1)^2 + (y2 - y1)^2
  t = l2 == 0.0 ? 0.0 : clamp(((p[1] - x1) * (x2 - x1) + (p[2] - y1) * (y2 - y1)) / l2, 0.0, 1.0)
  return hypot(p[1] - x1 - t * (x2 - x1), p[2] - y1 - t * (y2 - y1))
end

function write_line_breakers(case::AbstractString)::Int
  dir = joinpath(_FIXTURE_ROOT, case)
  isfile(joinpath(dir, "$(case)_DL.xml")) || return 0
  I = SparlectraAdapters.CGMESImporter
  base = [f for f in sort(readdir(dir; join = true)) if endswith(f, ".xml") && !occursin("_SW_", basename(f))]
  store = I.loadCGMES(base)
  dl = I.loadCGMES([joinpath(dir, "$(case)_DL.xml")]; profile_filter = Set([:DL]))
  # routes and busbars of the drawing by the element they show
  points = Dict{String,Vector{Tuple{Int,Float64,Float64}}}()
  for p in I.objectsOf(dl, :DiagramObjectPoint)
    push!(get!(() -> Tuple{Int,Float64,Float64}[], points, p.refs[:DiagramObject]), (parse(Int, p.attrs[:sequenceNumber]), parse(Float64, p.attrs[:xPosition]), parse(Float64, p.attrs[:yPosition])))
  end
  drawn = Dict{String,Vector{Tuple{Float64,Float64}}}()
  for o in I.objectsOf(dl, :DiagramObject)
    pts = [(x, y) for (_, x, y) in sort(points[o.mrid])]
    length(pts) > length(get(drawn, o.refs[:IdentifiedObject], [])) && (drawn[o.refs[:IdentifiedObject]] = pts)
  end
  diagram = only(I.objectsOf(dl, :Diagram)).mrid
  terminals = sort(collect(I.objectsOf(store, :Terminal)); by = t -> t.mrid)
  io = Dict(tag => IOBuffer() for (tag, _) in _SW_PROFILES)
  for (tag, uri) in _SW_PROFILES
    println(io[tag], """<?xml version="1.0" encoding="UTF-8"?>""")
    println(io[tag], "<rdf:RDF ", _IGM_NS, ">")
    println(io[tag], "  <md:FullModel rdf:about=\"urn:uuid:", chop(_sw_id(case, "model", tag); head = 1, tail = 0), "\">")
    println(io[tag], "    <md:Model.scenarioTime>2026-01-01T12:00:00Z</md:Model.scenarioTime>")
    println(io[tag], "    <md:Model.description>", case, ", line breakers</md:Model.description>")
    println(io[tag], "    <md:Model.profile>", uri, "</md:Model.profile>")
    println(io[tag], "    <md:Model.modelingAuthoritySet>http://sparlectra.local/</md:Model.modelingAuthoritySet>")
    println(io[tag], "  </md:FullModel>")
  end
  ref(tag, name, id) = println(io[tag], "    <cim:", name, " rdf:resource=\"#", id, "\"/>")
  val(tag, name, v) = println(io[tag], "    <cim:", name, ">", v, "</cim:", name, ">")
  open_(tag, cls, id; about = false) = println(io[tag], "  <cim:", cls, about ? " rdf:about=\"#" : " rdf:ID=\"", id, "\">")
  close_(tag, cls) = println(io[tag], "  </cim:", cls, ">")
  node_of(t) = t.refs[:TopologicalNode]
  function connectivity_node(id, name, tn)
    open_("EQ", "ConnectivityNode", id)
    val("EQ", "IdentifiedObject.name", name)
    ref("EQ", "ConnectivityNode.ConnectivityNodeContainer", store.objects[tn].refs[:ConnectivityNodeContainer])
    close_("EQ", "ConnectivityNode")
    open_("TP", "ConnectivityNode", id; about = true)
    ref("TP", "ConnectivityNode.TopologicalNode", tn)
    close_("TP", "ConnectivityNode")
  end
  is_line_end(t) = store.objects[t.refs[:ConductingEquipment]].class === :ACLineSegment && !(node_of(t) in store.boundary)
  ends = filter(is_line_end, terminals)
  nodes = sort(unique(node_of(t) for t in ends))
  for tn in nodes
    connectivity_node(_sw_bar_node(case, tn), string(store.objects[tn].attrs[:name], "_BB"), tn)
  end
  attached(t, cn) = (open_("EQ", "Terminal", t.mrid; about = true); ref("EQ", "Terminal.ConnectivityNode", cn); close_("EQ", "Terminal"))
  for t in terminals
    (node_of(t) in nodes && !is_line_end(t)) && attached(t, _sw_bar_node(case, node_of(t)))
  end
  for t in ends
    tn, line = node_of(t), store.objects[t.refs[:ConductingEquipment]]
    name = string("CB_", line.attrs[:name], "_", t.attrs[:sequenceNumber])
    cn, cb = _sw_end_node(case, t.mrid), _sw_id(case, "breaker", t.mrid)
    connectivity_node(cn, string(name, "_CN"), tn)
    attached(t, cn)
    open_("EQ", "Breaker", cb)
    val("EQ", "IdentifiedObject.name", name)
    ref("EQ", "Equipment.EquipmentContainer", store.objects[tn].refs[:ConnectivityNodeContainer])
    val("EQ", "Switch.normalOpen", false)
    val("EQ", "Switch.retained", false)
    close_("EQ", "Breaker")
    open_("SSH", "Breaker", cb; about = true)
    val("SSH", "Switch.open", false)
    close_("SSH", "Breaker")
    for (k, node) in ((1, _sw_bar_node(case, tn)), (2, cn))
      id = _sw_id(case, "breaker terminal", t.mrid, k)
      open_("EQ", "Terminal", id)
      val("EQ", "IdentifiedObject.name", string(name, "_T", k))
      ref("EQ", "Terminal.ConductingEquipment", cb)
      ref("EQ", "Terminal.ConnectivityNode", node)
      val("EQ", "ACDCTerminal.sequenceNumber", k)
      close_("EQ", "Terminal")
      open_("TP", "Terminal", id; about = true)
      ref("TP", "Terminal.TopologicalNode", tn)
      close_("TP", "Terminal")
      open_("SSH", "Terminal", id; about = true)
      val("SSH", "ACDCTerminal.connected", true)
      close_("SSH", "Terminal")
    end
    # the end of the route that touches the busbar of this terminal; both
    # ends can lie near one bar, the bar of the other end decides then
    route, bar = drawn[line.mrid], drawn[tn]
    _sw_bar_distance(first(route), bar) <= _sw_bar_distance(last(route), bar) || (route = reverse(route))
    _sw_bar_distance(first(route), bar) < 1.0 || error(string(case, ": the route of ", line.attrs[:name], " does not reach the busbar ", store.objects[tn].attrs[:name]))
    (x, y) = _sw_point(route, _SW_DISTANCE)
    obj = _sw_id(case, "diagram object", t.mrid)
    open_("DL", "DiagramObject", obj)
    ref("DL", "DiagramObject.Diagram", diagram)
    ref("DL", "DiagramObject.IdentifiedObject", cb)
    close_("DL", "DiagramObject")
    open_("DL", "DiagramObjectPoint", _sw_id(case, "diagram point", t.mrid))
    ref("DL", "DiagramObjectPoint.DiagramObject", obj)
    val("DL", "DiagramObjectPoint.sequenceNumber", 1)
    val("DL", "DiagramObjectPoint.xPosition", x)
    val("DL", "DiagramObjectPoint.yPosition", y)
    close_("DL", "DiagramObjectPoint")
  end
  for (tag, _) in _SW_PROFILES
    println(io[tag], "</rdf:RDF>")
    write(joinpath(dir, "$(case)_SW_$(tag).xml"), take!(io[tag]))
  end
  println(case, ": ", length(ends), " line breakers in ", length(nodes), " substations")
  return length(ends)
end

const CGMES_HANDWRITTEN_CASES = ["sp_case6_igm" => build_igm_fixture]

function main(args)
  known = vcat(first.(CGMES_FIXTURE_CASES), first.(CGMES_HANDWRITTEN_CASES))
  selected = isempty(args) ? known : String.(args)
  for (case, loader) in CGMES_FIXTURE_CASES
    case in selected || continue
    build_cgmes_fixture(case, loader)
  end
  for (case, builder) in CGMES_HANDWRITTEN_CASES
    case in selected && builder(case)
  end
  foreach(write_line_breakers, filter(in(known), selected))
  unknown = setdiff(selected, known)
  isempty(unknown) || error(string("unknown fixture case(s): ", join(unknown, ", ")))
  return nothing
end

# The shipped files are written with 9 significant digits and values below
# 1e-9 as 0 (with_export_significant_digits, output.export_significant_digits):
# 9 is the most digits at which the unrounded builds of two machines
# agree in every value after rounding; at 10 four
# of about 13400 values split. A solver leaves different last digits on
# another CPU or linear-algebra library.
const SHIPPED_EXPORT_DIGITS = 9

if abspath(PROGRAM_FILE) == @__FILE__
  Base.invokelatest(() -> with_export_significant_digits(() -> main(ARGS), SHIPPED_EXPORT_DIGITS))
end
