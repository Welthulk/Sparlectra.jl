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

# file: lib/SparlectraAdapters/test/test_powsybl_importer.jl
# purpose: the PowSyBl adapter on the five shipped bundles under
#          test/fixtures/powsybl: bundle reader failures, the regulation
#          model of IIDM 1.18 and 1.19, the flat start on every fixture, the slack override, the N-1 outage of the PST,
#          the SE self-test, the short-circuit sources, the import_case
#          dispatch on both sources with the Web UI format hint, selector
#          and staging, and the tap changer sets of the state estimation.
#          The voltages, the Y-bus and the branch flows against their
#          references are in fast/ref_openloadflow.jl.

using Sparlectra
using Test
using DelimitedFiles
using LinearAlgebra
using Random
using Dates

const _POWSYBL_FIXTURES = joinpath(@__DIR__, "fixtures", "powsybl")
const _POWSYBL_CASES = ("ieee14", "ieee57", "four_substations", "micro_grid_be", "eurostag_tie_lines")

_powsybl_fixture(case::AbstractString) = joinpath(_POWSYBL_FIXTURES, case * ".powsybl")

# reference_buses.csv of a bundle: bus-breaker id => (v_pu, v_angle_deg, component, bus-view id)
function _powsybl_reference(dir::AbstractString)
  data, header = readdlm(joinpath(dir, "reference_buses.csv"), ',', String; quotes = true, header = true)
  cols = Dict(Symbol(strip(h)) => k for (k, h) in enumerate(vec(header)))
  rows = Dict{String,NamedTuple{(:v_pu, :va, :comp, :bus_view),Tuple{Float64,Float64,Int,String}}}()
  for i in axes(data, 1)
    rows[String(data[i, cols[:bus_breaker_id]])] = (v_pu = parse(Float64, data[i, cols[:v_pu]]), va = parse(Float64, data[i, cols[:v_angle_deg]]), comp = parse(Int, data[i, cols[:synchronous_component]]), bus_view = String(data[i, cols[:id]]))
  end
  return rows
end

# The OLF reference bus per synchronous component, from the manifest.
function _powsybl_reference_buses(tables)
  refs = Dict{Int,String}()
  for c in get(get(tables.manifest, "reference", Dict()), "components", [])
    refs[Int(c["synchronous_component_num"])] = String(c["reference_bus_id"])
  end
  return refs
end

# Largest voltage and angle deviation of a solved net against the OLF
# reference; angles relative to the OLF reference bus of each component.
function _powsybl_voltage_deviation(net, tables, dir)
  ref = _powsybl_reference(dir)
  refbuses = _powsybl_reference_buses(tables)
  offsets = Dict{Int,Float64}()
  for (bus, r) in ref
    haskey(net.busDict, bus) || continue
    r.bus_view == get(refbuses, r.comp, "") && (offsets[r.comp] = net.nodeVec[net.busDict[bus]]._va_deg - r.va)
  end
  max_dv = 0.0
  max_da = 0.0
  worst = ""
  for (bus, r) in ref
    haskey(net.busDict, bus) || continue
    node = net.nodeVec[net.busDict[bus]]
    dv = abs(node._vm_pu - r.v_pu)
    da = abs(node._va_deg - r.va - get(offsets, r.comp, 0.0))
    dv > max_dv && (max_dv = dv; worst = bus)
    max_da = max(max_da, da)
  end
  return (max_dv = max_dv, max_da = max_da, worst = worst)
end

# The run configuration that reproduces OpenLoadFlow's defaults: every
# synchronous component solved, the P imbalance shared the way OLF shares
# it (participation factors of the import, proportional to max_p over the
# units with a nonzero target), and a limit switch without hysteresis.
function _powsybl_olf_config(; hysteresis_pu::Float64 = 1e-6)
  pf = PowerFlowConfig(max_iter = 60, tol = 1e-9, islands_enabled = true, qlimits = Sparlectra.QLimitConfig(hysteresis_pu = hysteresis_pu), distributed_slack = Sparlectra.DistributedSlackConfig(enabled = true, p_mode = :imported))
  return SparlectraConfig(powerflow = pf, output = OutputConfig(logfile_results = :off, startup_latency_hint = false), control = ControlConfig())
end

# a copy of a fixture folder the test may edit: an installed package is read
# only, and cp keeps the mode of its files
function _writable_copy(src::AbstractString, dst::AbstractString)
  cp(src, dst)
  chmod(dst, 0o755; recursive = true)
  return dst
end

# The text of an IIDM 1.17 file with its regulation in the form of schema
# 1.18 and newer: the set points of the element as localTargetV and
# localTargetQ, the regulation as a voltageRegulation child that carries
# mode, regulating flag, deadband and, for a remote regulation, the target
# and the terminal. `version` ("1_18", "1_19") goes into the namespace.
function _iidm_with_regulation_child(source::String, version::String)::String
  X = SparlectraAdapters.EzXML
  doc = X.parsexml(source)
  local_name(el) = last(split(X.nodename(el), ':'))
  take!(el, key) = haskey(el, key) ? (v = el[key]; delete!(el, key); v) : nothing
  set!(el, key, v) = v === nothing || (el[key] = v)
  function child(el, name)
    for c in X.eachelement(el)
      local_name(c) == name && return c
    end
    return nothing
  end
  function regulation!(el, ref, attrs)
    vr = X.addelement!(el, "voltageRegulation")
    for (k, v) in attrs
      set!(vr, k, v)
    end
    if ref !== nothing
      X.unlink!(ref)
      X.setnodename!(ref, "terminalRef")
      X.link!(vr, ref)
    end
    return vr
  end
  function walk(el)
    for c in collect(X.eachelement(el))
      walk(c)
    end
    name = local_name(el)
    if name == "generator" || name == "vscConverterStation"
      v = take!(el, name == "generator" ? "targetV" : "voltageSetpoint")
      set!(el, "localTargetQ", take!(el, name == "generator" ? "targetQ" : "reactivePowerSetpoint"))
      on = take!(el, "voltageRegulatorOn")
      ref = child(el, "regulatingTerminal")
      set!(el, "localTargetV", ref === nothing ? v : take!(el, "equivalentLocalTargetV"))
      regulation!(el, ref, ["targetValue" => (ref === nothing ? nothing : v), "mode" => "VOLTAGE", "regulating" => something(on, "false")])
    elseif name == "shuntCompensator" && haskey(el, "voltageRegulatorOn")
      v = take!(el, "targetV")
      ref = child(el, "regulatingTerminal")
      set!(el, "localTargetV", ref === nothing ? v : nothing)
      regulation!(el, ref, ["targetValue" => (ref === nothing ? nothing : v), "targetDeadband" => take!(el, "targetDeadband"), "mode" => "VOLTAGE", "regulating" => take!(el, "voltageRegulatorOn")])
    elseif name == "staticVarCompensator" && haskey(el, "regulationMode")
      mode = take!(el, "regulationMode")
      v = take!(el, "voltageSetpoint")
      q = take!(el, "reactivePowerSetpoint")
      ref = child(el, "regulatingTerminal")
      remote_v = ref !== nothing && mode == "VOLTAGE"
      remote_q = ref !== nothing && mode == "REACTIVE_POWER"
      set!(el, "localTargetV", remote_v ? nothing : v)
      set!(el, "localTargetQ", remote_q ? nothing : q)
      regulation!(el, ref, ["targetValue" => (remote_v ? v : remote_q ? q : nothing), "mode" => mode, "regulating" => something(take!(el, "regulating"), "false")])
    elseif startswith(name, "ratioTapChanger") && (haskey(el, "regulationMode") || child(el, "terminalRef") !== nothing)
      regulation!(el, child(el, "terminalRef"), ["targetValue" => take!(el, "regulationValue"), "targetDeadband" => take!(el, "targetDeadband"), "mode" => something(take!(el, "regulationMode"), "VOLTAGE"), "regulating" => something(take!(el, "regulating"), "false")])
    end
    return nothing
  end
  walk(X.root(doc))
  return replace(string(doc), "schema/iidm/1_17" => "schema/iidm/" * version)
end

# The tables of an IIDM file with the given text.
function _iidm_tables_of(text::String)
  return mktempdir() do dir
    f = joinpath(dir, "case.xiidm")
    write(f, text)
    SparlectraAdapters.read_iidm_tables(f)
  end
end

# A two-substation IIDM text for the constructs the fixtures do not carry:
# generator G at bus B1 (level V1, 400 kV), load L at bus B2 (level V2), line
# L12. `v1`, `v2`: more elements in the levels, `net`: more elements of the
# network, `head`: attributes of the generator's regulation.
function _iidm_small(version::String; v1::String = "", v2::String = "", net::String = "", gen::String = """voltageRegulatorOn="true" targetV="400.0" targetQ="0.0\"""")::String
  return """
  <?xml version="1.0" encoding="UTF-8"?>
  <iidm:network xmlns:iidm="http://www.powsybl.org/schema/iidm/$(version)" id="small" caseDate="2026-01-01T00:00:00.000Z" forecastDistance="0" sourceFormat="test">
    <iidm:substation id="S1">
      <iidm:voltageLevel id="V1" nominalV="400.0" topologyKind="BUS_BREAKER">
        <iidm:busBreakerTopology><iidm:bus id="B1"/></iidm:busBreakerTopology>
        <iidm:generator id="G" energySource="OTHER" minP="0.0" maxP="500.0" targetP="100.0" $(gen) bus="B1" connectableBus="B1">
          <iidm:minMaxReactiveLimits minQ="-300.0" maxQ="300.0"/>$(version in ("1_18", "1_19") ? "<iidm:voltageRegulation mode=\"VOLTAGE\" regulating=\"true\"/>" : "")
        </iidm:generator>
        $(v1)
      </iidm:voltageLevel>
    </iidm:substation>
    <iidm:substation id="S2">
      <iidm:voltageLevel id="V2" nominalV="400.0" topologyKind="BUS_BREAKER">
        <iidm:busBreakerTopology><iidm:bus id="B2"/></iidm:busBreakerTopology>
        <iidm:load id="L" loadType="UNDEFINED" p0="100.0" q0="20.0" bus="B2" connectableBus="B2"/>
        $(v2)
      </iidm:voltageLevel>
    </iidm:substation>
    <iidm:line id="L12" r="1.0" x="10.0" g1="0.0" b1="0.0" g2="0.0" b2="0.0" bus1="B1" connectableBus1="B1" voltageLevelId1="V1" bus2="B2" connectableBus2="B2" voltageLevelId2="V2"/>
    $(net)
  </iidm:network>
  """
end

function run_powsybl_importer_tests()
  @testset "bundle reader failures (ieee14)" begin (function ()
    mktempdir() do dir
      bad = joinpath(dir, "ieee14.powsybl")
      _writable_copy(_powsybl_fixture("ieee14"), bad)
      vl = joinpath(bad, "voltage_levels.csv")
      lines = readlines(vl)
      lines[1] = replace(lines[1], "\"nominal_v\"" => "\"nominal_kv\"")
      write(vl, join(lines, "\n") * "\n")
      err = @test_throws ArgumentError read_powsybl_bundle(bad)
      @test occursin("voltage_levels", err.value.msg) && occursin("nominal_v", err.value.msg)
      # the version check comes before any table
      m = joinpath(bad, "manifest.json")
      write(m, replace(read(m, String), "\"format_version\": 1" => "\"format_version\": 2"))
      err2 = @test_throws ArgumentError read_powsybl_bundle(bad)
      @test occursin("format_version 2", err2.value.msg)
      # detection reads the manifest marker, not the directory name alone
      @test !Sparlectra.can_import_case(PowsyblAdapter, dir)
    end
  end)() end

  # the voltages against OpenLoadFlow are checked in fast/ref_openloadflow.jl;
  # here the same networks from a flat start with the default Q-limit hysteresis
  # IIDM 1.18 moved the voltage regulation from attributes of the element
  # into a voltageRegulation child. The same network in the forms of 1.17,
  # 1.18 and 1.19 gives the same tables, so the same regulating generators,
  # converter stations, compensators, shunts and tap changers.
  @testset "regulation model of IIDM 1.18 and 1.19 (every fixture)" begin (function ()
    for case in _POWSYBL_CASES
      file = joinpath(_powsybl_fixture(case), case * ".xiidm")
      source = read(file, String)
      old = SparlectraAdapters.read_iidm_tables(file)
      @test count(old.generators.voltage_regulator_on) > 0
      for version in ("1_18", "1_19")
        text = _iidm_with_regulation_child(source, version)
        @test !occursin("voltageRegulatorOn", text) && !occursin("regulatingTerminal", text)
        new = mktempdir() do dir
          f = joinpath(dir, case * ".xiidm")
          write(f, text)
          SparlectraAdapters.read_iidm_tables(f)
        end
        @test new.manifest["iidm_version"] == version
        differing = [name for name in SparlectraAdapters.POWSYBL_TABLE_NAMES if !isequal(SparlectraAdapters.powsybl_table(old, name), SparlectraAdapters.powsybl_table(new, name))]
        @test isempty(differing)
        # a network without complete set points carries another schema name
        case == "ieee14" && @test _iidm_tables_of(replace(text, "schema/iidm/" => "schema/iidm/equipment/")).generators.voltage_regulator_on == old.generators.voltage_regulator_on
        isempty(differing) || println("      IIDM $(version) of $(case) differs in: ", join(differing, ", "))
      end
    end
    # a schema version above the newest one the reader knows is refused by name
    mktempdir() do dir
      f = joinpath(dir, "newer.xiidm")
      write(f, replace(read(joinpath(_powsybl_fixture("ieee14"), "ieee14.xiidm"), String), "schema/iidm/1_17" => "schema/iidm/1_20"))
      err = @test_throws ArgumentError SparlectraAdapters.read_iidm_tables(f)
      @test occursin("1.20", err.value.msg) && occursin("iidm.export.xml.version", err.value.msg)
    end
  end)() end

  @testset "constructs of the IIDM schema versions" begin (function ()
    SA = SparlectraAdapters
    build(t) = build_net_from_powsybl(t, PowsyblAdapterOptions())
    same(a, b) = all(name -> isequal(SA.powsybl_table(a, name), SA.powsybl_table(b, name)), SA.POWSYBL_TABLE_NAMES)
    ieee14 = read(joinpath(_powsybl_fixture("ieee14"), "ieee14.xiidm"), String)
    base14 = _iidm_tables_of(ieee14)
    # the shunt element is named <shunt> up to 1.15
    @test !isempty(base14.shunt_compensators.id)
    @test same(base14, _iidm_tables_of(replace(ieee14, "iidm:shuntCompensator" => "iidm:shunt")))
    # a subnetwork is part of the network
    first_child = first(findfirst("<iidm:substation", ieee14))
    closing = first(findlast("</iidm:network>", ieee14))
    nested = ieee14[1:first_child-1] * "<iidm:network id=\"sub\">" * ieee14[first_child:closing-1] * "</iidm:network>" * ieee14[closing:end]
    @test same(base14, _iidm_tables_of(nested))
    # set points of a static var compensator up to 1.2
    four = read(joinpath(_powsybl_fixture("four_substations"), "four_substations.xiidm"), String)
    old_names = replace(four, r"<iidm:staticVarCompensator[^>]*>" => s -> replace(s, "voltageSetpoint" => "voltageSetPoint", "reactivePowerSetpoint" => "reactivePowerSetPoint"))
    @test old_names != four
    @test same(_iidm_tables_of(four), _iidm_tables_of(old_names))

    # generation at a boundary: subtracted from the injection there
    boundary = """<iidm:danglingLine id="D" p0="50.0" q0="30.0" r="1.0" x="10.0" g="0.0" b="0.0" generationMinP="0.0" generationMaxP="900.0" generationVoltageRegulationOn="true" generationTargetP="440.0" generationTargetV="400.0" generationTargetQ="10.0" bus="B2" connectableBus="B2"/>"""
    t = _iidm_tables_of(_iidm_small("1_15"; v2 = boundary))
    @test (t.dangling_lines.p0, t.dangling_lines.q0) == ([-390.0], [20.0])
    _, report = build(t)
    @test any(m -> occursin("boundary line D", m) && occursin("fixed injection", m), report.messages)

    # a tie line with its halves inline (before 1.10) is the pair of
    # boundary lines newer versions write
    inline = """<iidm:tieLine id="T" name="tie" ucteXnodeCode="X" bus1="B1" connectableBus1="B1" voltageLevelId1="V1" bus2="B2" connectableBus2="B2" voltageLevelId2="V2" id_1="T1" r_1="0.5" x_1="5.0" g1_1="0.0" b1_1="1.0E-5" g2_1="0.0" b2_1="1.0E-5" id_2="T2" r_2="0.7" x_2="7.0" g1_2="1.0E-6" b1_2="1.0E-5" g2_2="0.0" b2_2="1.0E-5"><iidm:currentLimits1 permanentLimit="1000.0"/></iidm:tieLine>"""
    half(id, r, x, g, b, bus, limit) = """<iidm:danglingLine id="$(id)" p0="0.0" q0="0.0" r="$(r)" x="$(x)" g="$(g)" b="$(b)" pairingKey="X" bus="$(bus)" connectableBus="$(bus)">$(limit)</iidm:danglingLine>"""
    old_tie = _iidm_tables_of(_iidm_small("1_9"; net = inline))
    new_tie = _iidm_tables_of(_iidm_small("1_11"; v1 = half("T1", 0.5, 5.0, 0.0, 2.0e-5, "B1", "<iidm:currentLimits permanentLimit=\"1000.0\"/>"), v2 = half("T2", 0.7, 7.0, 1.0e-6, 2.0e-5, "B2", ""), net = """<iidm:tieLine id="T" name="tie" danglingLineId1="T1" danglingLineId2="T2"/>"""))
    @test same(old_tie, new_tie)
    onet, _ = build(old_tie)
    @test length(onet.branchVec) == 3
    @test onet.branchVec[2].sn_MVA ≈ sqrt(3.0) * 400.0 * 1000.0 / 1000.0

    # state on the busbar sections (1.0), fictitious injections of nodes
    nodes = """<iidm:voltageLevel id="V3" nominalV="400.0" topologyKind="NODE_BREAKER"><iidm:nodeBreakerTopology><iidm:busbarSection id="BB" node="0" v="396.0" angle="-2.5"/><iidm:switch id="SW" kind="BREAKER" retained="false" open="false" node1="0" node2="1"/><iidm:inj node="1" fictitiousP0="3.0" fictitiousQ0="1.0"/></iidm:nodeBreakerTopology><iidm:load id="L3" loadType="UNDEFINED" p0="1.0" q0="0.0" node="1"/></iidm:voltageLevel>"""
    t = _iidm_tables_of(_iidm_small("1_0"; net = nodes))
    k = findfirst(==("V3_0"), t.bus_breaker_view_buses.id)
    @test (t.bus_breaker_view_buses.v_mag[k], t.bus_breaker_view_buses.v_angle[k]) == (396.0, -2.5)
    @test (t.bus_breaker_view_buses.fictitious_p0[k], t.bus_breaker_view_buses.fictitious_q0[k]) == (3.0, 1.0)
    fnet, _ = build(t)
    @test sum(something(p.pVal, 0.0) for p in fnet.prosumpsVec if !Sparlectra.isGenerator(p)) ≈ 100.0 + 1.0 + 3.0

    # elements the reader does not know are named
    t = _iidm_tables_of(_iidm_small("1_17"; net = "<iidm:dcNode id=\"N1\" nominalV=\"500.0\"/><iidm:dcNode id=\"N2\" nominalV=\"500.0\"/>"))
    @test any(m -> occursin("2 element(s) dcNode", m), last(build(t)).messages)
  end)() end

  @testset "batteries, limit groups and capability planes of IIDM" begin (function ()
    SA = SparlectraAdapters
    build(t) = build_net_from_powsybl(t, PowsyblAdapterOptions())
    battery(attrs, children = "") = """<iidm:battery id="B" $(attrs) minP="-50.0" maxP="50.0" bus="B2" connectableBus="B2"><iidm:minMaxReactiveLimits minQ="-40.0" maxQ="40.0"/>$(children)</iidm:battery>"""
    unit(net) = net.prosumpsVec[findfirst(p -> p.maxP == 50.0, net.prosumpsVec)]
    type_of(net, bus) = Sparlectra.getNodeType(net.nodeVec[net.busDict[bus]])
    # the set points: p0, q0 before 1.8, targetP, targetQ up to 1.17,
    # localTargetQ from 1.18
    gen18 = """localTargetV="400.0" localTargetQ="0.0\""""
    for (version, attrs, gen) in (("1_7", "p0=\"30.0\" q0=\"5.0\"", nothing), ("1_15", "targetP=\"30.0\" targetQ=\"5.0\"", nothing), ("1_19", "targetP=\"30.0\" localTargetQ=\"5.0\"", gen18))
      t = _iidm_tables_of(gen === nothing ? _iidm_small(version; v2 = battery(attrs)) : _iidm_small(version; v2 = battery(attrs), gen = gen))
      net, report = build(t)
      @test (t.batteries.target_p, t.batteries.target_q, t.batteries.voltage_regulator_on) == ([30.0], [5.0], [false])
      @test (unit(net).pVal, unit(net).qVal, unit(net).minQ, unit(net).maxQ) == (30.0, 5.0, -40.0, 40.0)
      @test type_of(net, "B2") == Sparlectra.PQ
      @test report.counts["battery"].built == 1
      # the flow over the line: load minus battery
      _, erg = runpf!(net, 20, 1.0e-10, 0)
      @test erg == 0
    end
    # voltage regulation: the extension before 1.18, a child since
    extension = """<iidm:extension id="B"><vr:voltageRegulation xmlns:vr="http://www.itesla_project.eu/schema/iidm/ext/voltage_regulation/1_12" voltageRegulatorOn="true" targetV="404.0"/></iidm:extension>"""
    old = _iidm_tables_of(_iidm_small("1_15"; v2 = battery("targetP=\"30.0\" targetQ=\"5.0\""), net = extension))
    new = _iidm_tables_of(_iidm_small("1_19"; v2 = battery("targetP=\"30.0\" localTargetQ=\"5.0\" localTargetV=\"404.0\"", "<iidm:voltageRegulation mode=\"VOLTAGE\" regulating=\"true\"/>"), gen = gen18))
    @test isequal(old.batteries, new.batteries)
    vnet, _ = build(old)
    @test type_of(vnet, "B2") == Sparlectra.PV
    @test unit(vnet).vm_pu ≈ 404.0 / 400.0
    # a bundle keeps the table, one written without it reads as empty
    mktempdir() do dir
      SA.write_powsybl_bundle(old, dir)
      @test isequal(read_powsybl_bundle(dir).batteries, old.batteries)
      manifest = SA.scf_json_parse(read(joinpath(dir, "manifest.json"), String))
      delete!(manifest["tables"], "batteries")
      write(joinpath(dir, "manifest.json"), SA.scf_json_string(manifest))
      @test isempty(read_powsybl_bundle(dir).batteries.id)
    end

    # limit groups: only the selected ones rate the branch
    groups = """<iidm:operationalLimitsGroup1 id="summer"><iidm:currentLimits permanentLimit="500.0"/></iidm:operationalLimitsGroup1><iidm:operationalLimitsGroup1 id="winter, &quot;cold&quot;"><iidm:currentLimits permanentLimit="800.0"/></iidm:operationalLimitsGroup1>"""
    line(selection) = """<iidm:line id="LG" $(selection) r="1.0" x="10.0" bus1="B1" connectableBus1="B1" voltageLevelId1="V1" bus2="B2" connectableBus2="B2" voltageLevelId2="V2">$(groups)</iidm:line>"""
    rating(version, selection) = last(first(build(_iidm_tables_of(_iidm_small(version; net = line(selection))))).branchVec).sn_MVA
    mva(ampere) = sqrt(3.0) * 400.0 * ampere / 1000.0
    @test rating("1_15", "selectedOperationalLimitsGroupId1=\"summer\"") ≈ mva(500.0)
    @test rating("1_17", "selectedOperationalLimitsGroupIds1=\"&quot;winter, &quot;&quot;cold&quot;&quot;&quot;\"") ≈ mva(800.0)
    @test rating("1_17", "selectedOperationalLimitsGroupIds1=\"&quot;winter, &quot;&quot;cold&quot;&quot;&quot;,summer\"") ≈ mva(500.0)
    @test rating("1_17", "") === nothing

    # capability planes at P = 100 MW and U = 400 kV:
    # Q + 0.5 P >= -100 gives Q >= -150, Q + 0.1 U + 0.2 P <= 160 gives Q <= 100
    planes = """<iidm:reactiveCapabilityShape><iidm:plane coeffU="0.0" coeffP="0.5" coeffQ="1.0" rhs="-100.0" isGreaterOrEqual="true"/><iidm:plane coeffU="0.1" coeffP="0.2" coeffQ="1.0" rhs="160.0" isGreaterOrEqual="false"/></iidm:reactiveCapabilityShape>"""
    t = _iidm_tables_of(replace(_iidm_small("1_19"; gen = gen18), "<iidm:minMaxReactiveLimits minQ=\"-300.0\" maxQ=\"300.0\"/>" => planes))
    @test only(t.generators.min_q_at_target_p) ≈ -150.0
    @test only(t.generators.max_q_at_target_p) ≈ 100.0
  end)() end

  @testset "equipment of IIDM files beyond the fixtures" begin (function ()
    build(t; opts...) = build_net_from_powsybl(t, PowsyblAdapterOptions(; opts...))
    named(report, text) = count(m -> occursin(text, m), report.messages)
    level(id, kv, bus, inner) = """<iidm:voltageLevel id="$(id)" nominalV="$(kv)" topologyKind="BUS_BREAKER"><iidm:busBreakerTopology><iidm:bus id="$(bus)"/></iidm:busBreakerTopology>$(inner)</iidm:voltageLevel>"""

    # a section of a nonlinear shunt states the sum up to itself
    shunt(n) = """<iidm:shuntCompensator id="C" sectionCount="$(n)" voltageRegulatorOn="false" bus="B2" connectableBus="B2"><iidm:shuntNonLinearModel><iidm:section b="1.0E-4"/><iidm:section b="2.5E-4" g="1.0E-6"/><iidm:section b="4.0E-4"/></iidm:shuntNonLinearModel></iidm:shuntCompensator>"""
    sh = _iidm_tables_of(_iidm_small("1_17"; v2 = shunt(2))).shunt_compensators
    @test (only(sh.b), only(sh.g)) == (2.5e-4, 1.0e-6)
    @test named(last(build(_iidm_tables_of(_iidm_small("1_17"; v2 = shunt(5))))), "sectionCount 5 of 3 sections") == 1

    # what is no number, and a namespace without a version, is refused
    small = _iidm_small("1_17")
    for (from, to, what) in (("r=\"1.0\"", "r=\"1,0\"", "r=\"1,0\" of <line> L12 is not a number"), ("schema/iidm/1_17", "schema/iidm", "no schema version"))
      err = @test_throws ArgumentError _iidm_tables_of(replace(small, from => to; count = 1))
      @test occursin(what, err.value.msg)
    end

    # load models are named, the load stays constant power
    zip = replace(small, "bus=\"B2\" connectableBus=\"B2\"/>" => "bus=\"B2\" connectableBus=\"B2\"><iidm:zipModel c0p=\"0.0\" c1p=\"0.0\" c2p=\"1.0\" c0q=\"0.0\" c1q=\"0.0\" c2q=\"1.0\"/></iidm:load>"; count = 1)
    @test named(last(build(_iidm_tables_of(zip))), "load L: zipModel not read") == 1

    # two retained switches in series keep the node between them
    series = """<iidm:voltageLevel id="V3" nominalV="400.0" topologyKind="NODE_BREAKER"><iidm:nodeBreakerTopology><iidm:busbarSection id="BB" node="0"/><iidm:switch id="S1" kind="BREAKER" retained="true" open="false" node1="0" node2="1"/><iidm:switch id="S2" kind="BREAKER" retained="true" open="false" node1="1" node2="2"/></iidm:nodeBreakerTopology><iidm:load id="L3" p0="7.0" q0="1.0" node="2"/></iidm:voltageLevel>"""
    link3 = """<iidm:line id="L13" r="1.0" x="10.0" bus1="B1" connectableBus1="B1" voltageLevelId1="V1" node2="0" voltageLevelId2="V3"/>"""
    t = _iidm_tables_of(_iidm_small("1_17"; net = series * link3))
    @test filter(startswith("V3"), t.bus_breaker_view_buses.id) == ["V3_0", "V3_1", "V3_2"]
    net, _ = build(t)
    @test length(net.linkVec) == 2
    _, erg = runpf!(net, 20, 1.0e-10, 0)
    @test erg == 0
    @test net.nodeVec[net.busDict["V3_2"]]._vm_pu ≈ net.nodeVec[net.busDict["V3_0"]]._vm_pu

    # a static var compensator that regulates a bus of another nominal
    # voltage: 396 kV at a 400 kV bus are 0.99 pu
    svc = """<iidm:staticVarCompensator id="SV" bMin="-0.002" bMax="0.002" voltageSetpoint="396.0" regulationMode="VOLTAGE" regulating="true" bus="B3" connectableBus="B3"><iidm:regulatingTerminal id="L"/></iidm:staticVarCompensator>"""
    l23 = """<iidm:line id="L23" r="1.0" x="10.0" bus1="B2" connectableBus1="B2" voltageLevelId1="V2" bus2="B3" connectableBus2="B3" voltageLevelId2="V3"/>"""
    remote = _iidm_tables_of(_iidm_small("1_17"; net = level("V3", 380.0, "B3", svc) * l23))
    net, report = build(remote)
    @test named(report, "svc SV: remote voltage control of bus B2 at 0.99 pu attached") == 1
    ctl = only(Sparlectra.machine_controllers(net))
    @test ctl.target_vm_pu ≈ 0.99
    net, report = build(remote; remote_regulation = :pq)
    @test isempty(Sparlectra.machine_controllers(net))
    @test named(report, "svc SV regulates bus") == 1

    # the limits of a three-winding transformer rate its own legs
    leg(k, bus, lv) = "r$(k)=\"0.5\" x$(k)=\"10.0\" g$(k)=\"0.0\" b$(k)=\"0.0\" ratedU$(k)=\"400.0\" bus$(k)=\"$(bus)\" connectableBus$(k)=\"$(bus)\" voltageLevelId$(k)=\"$(lv)\""
    t3 = """<iidm:threeWindingsTransformer id="T3" ratedU0="400.0" $(leg(1, "B1", "V1")) $(leg(2, "B2", "V2")) $(leg(3, "B3", "V3"))><iidm:operationalLimitsGroup1 id="A"><iidm:currentLimits permanentLimit="500.0"/></iidm:operationalLimitsGroup1><iidm:operationalLimitsGroup2 id="A"><iidm:currentLimits permanentLimit="300.0"><iidm:temporaryLimit name="T" acceptableDuration="600" value="400.0"/></iidm:currentLimits></iidm:operationalLimitsGroup2></iidm:threeWindingsTransformer>"""
    t3 = replace(t3, "ratedU0=" => "selectedOperationalLimitsGroupId1=\"A\" selectedOperationalLimitsGroupId2=\"A\" ratedU0=")
    net, report = build(_iidm_tables_of(_iidm_small("1_15"; net = level("V3", 400.0, "B3", """<iidm:load id="L3" p0="7.0" q0="1.0" bus="B3" connectableBus="B3"/>""") * t3)))
    legs = Dict(getCompName(br.comp) => br.sn_MVA for br in net.branchVec)
    @test legs["T3_leg1"] ≈ sqrt(3.0) * 400.0 * 500.0 / 1000.0
    @test legs["T3_leg2"] ≈ sqrt(3.0) * 400.0 * 300.0 / 1000.0
    @test legs["T3_leg3"] === nothing
    @test report.temporary_limits["T3_leg2"] == [(600, 400.0)]

    # two tie lines with one key meet at two X-nodes; the injection at a
    # paired boundary line stands for the network the other half brings
    half(id, bus, p0) = """<iidm:danglingLine id="$(id)" p0="$(p0)" q0="0.0" r="0.5" x="5.0" g="0.0" b="0.0" pairingKey="X" bus="$(bus)" connectableBus="$(bus)"/>"""
    tie(k) = """<iidm:tieLine id="T$(k)" danglingLineId1="A$(k)" danglingLineId2="B$(k)"/>"""
    net, report = build(_iidm_tables_of(_iidm_small("1_11"; v1 = half("A1", "B1", 25.0) * half("A2", "B1", 0.0), v2 = half("B1", "B2", 0.0) * half("B2", "B2", 0.0), net = tie(1) * tie(2))))
    @test issubset(["X_xnode", "T2_xnode"], keys(net.busDict))
    @test length(net.branchVec) == 5
    @test named(report, "tie_line T1: injection of A1 (25.0 MW, 0.0 MVAr) not used") == 1
    @test sum(something(p.pVal, 0.0) for p in net.prosumpsVec if !Sparlectra.isGenerator(p)) ≈ 100.0
  end)() end

  # the powers of the converter stations against the solution in the file
  @testset "HVDC losses and converter limits (four_substations)" begin (function ()
    source = read(joinpath(_powsybl_fixture("four_substations"), "four_substations.xiidm"), String)
    solved = read_powsybl_bundle(_powsybl_fixture("four_substations"))
    net, _ = build_net_from_powsybl(solved, PowsyblAdapterOptions())
    injected(id) = only(p for p in net.prosumpsVec if getCompName(p.comp) == id)
    for table in (solved.lcc_converter_stations, solved.vsc_converter_stations), i in eachindex(table.id)
      ps = injected(table.id[i])
      drawn = Sparlectra.isGenerator(ps) ? -ps.pVal : ps.pVal
      @test drawn ≈ table.p[i] atol = 1.0e-3
    end
    # without results in the file the reactive limits of a station are those
    # at the set point of its line
    with_p = _iidm_tables_of(source).vsc_converter_stations
    bare = replace(source, r"<iidm:vscConverterStation[^>]*>" => s -> replace(s, r" p=\"[^\"]*\"" => "", r" q=\"[^\"]*\"" => ""))
    @test bare != source
    without = _iidm_tables_of(bare).vsc_converter_stations
    @test without.min_q_at_target_p ≈ with_p.min_q_at_target_p rtol = 0.05
    @test without.max_q_at_target_p ≈ with_p.max_q_at_target_p rtol = 0.05
  end)() end

  @testset "XML layer of the IIDM reader" begin (function ()
    SA = SparlectraAdapters
    text = _iidm_small("1_17")
    base = _iidm_tables_of(text)
    # what XML allows around the elements changes nothing
    dressed = replace(text, "<iidm:substation id=\"S2\">" => "<!-- a <comment> with -- > --><?tool x?><![CDATA[a < b]]><iidm:substation id='S2' >", "r=\"1.0\" x=\"10.0\"" => "\n   r = \"1.0\"\tx\n=\n\"10.0\"")
    @test isequal(_iidm_tables_of(dressed).lines, base.lines)
    @test _iidm_tables_of(dressed).substations.id == ["S1", "S2"]
    # entities, and an encoding other than UTF-8
    @test _iidm_tables_of(replace(text, "id=\"L12\"" => "id=\"A&amp;B &lt;&#228;&#x20AC;&gt;\"")).lines.id == ["A&B <ä€>"]
    latin = replace(replace(text, "encoding=\"UTF-8\"" => "encoding=\"ISO-8859-1\""), "id=\"L12\"" => "id=\"Köln\"")
    mktempdir() do dir
      f = joinpath(dir, "latin.xiidm")
      write(f, UInt8[UInt8(c) for c in lstrip(latin)])
      @test SA.read_iidm_tables(f).lines.id == ["Köln"]
    end
    # a text that is not well-formed fails with the line
    for (from, to, what) in (("</iidm:substation>", "", "does not match"), ("id=\"L12\"", "id=L12", "without quotes"), ("id=\"L12\"", "id=\"&nix;\"", "unknown entity"), ("</iidm:network>", "", "not closed"), ("</iidm:network>", "</iidm:network><b/>", "second root"))
      err = @test_throws ArgumentError _iidm_tables_of(replace(text, from => to; count = 1))
      @test occursin("not well-formed XML, line", err.value.msg) && occursin(what, err.value.msg)
    end
    # numbers are the nearest Float64, as parse gives it
    numbers = String["0", "-0.0", "1", "1.1", "-12.5e-3", "1E22", "1e23", "123456789012345678901", "0.1234567890123456789", "4.9E-324", "1.7976931348623157E308", "9007199254740993", "+3.5", ".5", "5.", "0.30000000000000004", "9.65E-5"]
    append!(numbers, string.(reinterpret.(Float64, hash.(1:2000))))
    filter!(s -> tryparse(Float64, s) !== nothing, numbers)
    doc = SA._iidm_scan("<a>" * join("<b p=\"$(s)\"/>" for s in numbers) * "</a>", "numbers")
    read_back = Float64[SA._iidm_float(a, SparlectraAdapters.key"p") for (_, a, _) in SA._IidmChildren(doc, 1)]
    @test all(isequal.(read_back, parse.(Float64, numbers)))
  end)() end

  @testset "flat start converges (every fixture)" begin (function ()
    for case in _POWSYBL_CASES
      tables = read_powsybl_bundle(_powsybl_fixture(case))
      # remote regulation as OLF does it (voltageRemoteControl on by default)
      opts = case == "micro_grid_be" ? PowsyblAdapterOptions(remote_regulation = :remote) : PowsyblAdapterOptions()
      flat, _ = build_net_from_powsybl(tables, opts)
      for nd in flat.nodeVec
        Sparlectra.setVmVa!(node = nd, vm_pu = 1.0, va_deg = 0.0)
      end
      flat_cfg = SparlectraConfig(powerflow = PowerFlowConfig(max_iter = 60, tol = 1e-8, islands_enabled = true), output = OutputConfig(logfile_results = :off, startup_latency_hint = false), control = ControlConfig())
      @test (case, run_sparlectra(net = flat, config = flat_cfg).numerical_converged) == (case, true)
    end
  end)() end

  @testset "slack override (ieee14)" begin (function ()
    tables = read_powsybl_bundle(_powsybl_fixture("ieee14"))
    net, report = build_net_from_powsybl(tables, PowsyblAdapterOptions(slack_ids = ["B2-G"]))
    @test length(report.slack) == 1
    @test report.slack[1].generator == "B2-G"
    @test report.slack[1].reason == "override"
    @test net.slackVec == [net.busDict["B2"]]
    _, plain = build_net_from_powsybl(tables, PowsyblAdapterOptions())
    @test plain.slack[1].generator == "B1-G"
    @test plain.slack[1].reason != "override"
    # an unknown id is a notice, the default choice stays
    _, unknown = build_net_from_powsybl(tables, PowsyblAdapterOptions(slack_ids = ["NOPE"]))
    @test unknown.slack[1].generator == "B1-G"
    @test any(m -> occursin("NOPE", m), unknown.messages)
  end)() end

  # the slackTerminal extension names a terminal: of a unit, a load, or one
  # side of a line; the best voltage-holding unit of that bus gets the
  # reference, and a bus without one leaves the choice to the ranking
  @testset "slack bus of the file (ieee14)" begin (function ()
    text = read(joinpath(_powsybl_fixture("ieee14"), "ieee14.xiidm"), String)
    terminal = "<slt:slackTerminal id=\"B1-G\"/>"
    @test occursin(terminal, text)
    slack(entry; opts...) = build_net_from_powsybl(_iidm_tables_of(replace(text, terminal => entry)), PowsyblAdapterOptions(; opts...))
    for (entry, unit) in (
      (terminal, "B1-G"),
      ("<slt:slackTerminal id=\"B6-L\"/>", "B6-G"),
      ("<slt:slackTerminal id=\"L6-12-1\" side=\"ONE\"/>", "B6-G"),
      ("<slt:slackTerminal id=\"L2-3-1\" side=\"TWO\"/>", "B3-G"),
    )
      net, report = slack(entry)
      @test (entry, only(report.slack).generator, only(report.slack).reason) == (entry, unit, "slack bus of the file")
      @test net.slackVec == [net.busDict[first(split(unit, '-'))]]
    end
    _, override = slack("<slt:slackTerminal id=\"B6-L\"/>"; slack_ids = ["B2-G"])
    @test (override.slack[1].generator, override.slack[1].reason) == ("B2-G", "override")
    for entry in ("<slt:slackTerminal id=\"L6-12-1\" side=\"TWO\"/>", "")
      _, ranked = slack(entry)
      @test ranked.slack[1].generator == "B1-G"
      @test startswith(ranked.slack[1].reason, "largest unit")
      @test any(m -> occursin("slack bus B12 of the file not used", m), ranked.messages) == !isempty(entry)
    end
  end)() end

  @testset "elements carry the ids of the file" begin (function ()
    ids(v) = sort(collect(String, v))
    for case in ("ieee14", "four_substations", "eurostag_tie_lines")
      tables = SparlectraAdapters.read_iidm_tables(joinpath(_powsybl_fixture(case), case * ".xiidm"))
      net, _ = build_net_from_powsybl(tables, PowsyblAdapterOptions())
      branches = ids(br.comp.cName for br in net.branchVec)
      @test branches == ids(vcat(tables.lines.id, tables.two_windings_transformers.id, tables.dangling_lines.id))
      units = Set(ps.comp.cName for ps in net.prosumpsVec)
      @test issubset(vcat(tables.generators.id, tables.loads.id, tables.vsc_converter_stations.id, tables.lcc_converter_stations.id), units)
      @test ids(sh.comp.cName for sh in net.shuntVec) == ids(tables.shunt_compensators.id)
    end
    # the names of the N-1 output are the ids of the file
    net, _ = build_net_from_powsybl(read_powsybl_bundle(_powsybl_fixture("ieee14")), PowsyblAdapterOptions())
    @test "L1-2-1" in [only(c.elements) for c in generateN1Branches(net)]
  end)() end

  # block E.1 (0.20.0): the PST of four_substations carries its magnetizing
  # admittance on the branch, so its outage takes the admittance away and
  # leaves the shunt list alone; the property is the diagonal difference
  # of the Y-bus at both PST buses, exactly the PST's own two-port entries
  @testset "N-1 outage of the PST leaves no branch-derived shunt (four_substations)" begin (function ()
    tables = read_powsybl_bundle(_powsybl_fixture("four_substations"))
    net, _ = build_net_from_powsybl(tables, PowsyblAdapterOptions())
    k = findfirst(br -> occursin("TWT", getCompName(br.comp)) || (br.ratio != 0.0 && br.angle != 0.0), net.branchVec)
    @test k !== nothing
    pst = net.branchVec[k]
    @test length(net.shuntVec) == length(tables.shunt_compensators.id)
    Ybase = createYBUS(net = net, sparse = false)
    out = deepcopy(net)
    setBranchStatus!(out.branchVec[k], false)
    Yout = createYBUS(net = out, sparse = false)
    @test length(out.shuntVec) == length(net.shuntVec)
    y11, _, _, y22 = calcAdmittance(pst, pst.comp.cVN, net.baseMVA)
    f = Int(pst.fromBus)
    t = Int(pst.toBus)
    @test isapprox(Ybase[f, f] - Yout[f, f], y11; atol = 1e-12)
    @test isapprox(Ybase[t, t] - Yout[t, t], y22; atol = 1e-12)
    @test Yout[f, t] == 0.0
    # the engine solves the outage
    cases = [ContingencyCase(getCompName(pst.comp), :branch, getCompName(pst.comp))]
    res = runContingencies!(net, cases; parallel_enabled = false)
    @test length(res) == 1
    @test length(net.shuntVec) == length(tables.shunt_compensators.id)
  end)() end

  # remote_regulation = :remote falls back to the :hold_local mapping when
  # the framework would refuse the control: the fallback net must be the
  # net the :hold_local import builds (bus types, node voltages and power
  # sums, the units, the Q limits, the SCF export) and solve to the same
  # state. Two patches of four_substations: (1) GH1 regulates S2VL1_0 at
  # 410 kV (1.025 pu) with an empty reactive range (min_q = max_q = 10
  # MVAr); (2) the same for GH2, moved onto the bus of GH1 (a PV bus when
  # GH2 is added, so the unit is an additional PV unit, apu_node in the SCF
  # export), with GH3 moved there too as a PQ unit with target_q 0 (the bus
  # Q sum is 0.0, not nothing).
  @testset "refused remote control falls back to the hold_local net (four_substations)" begin (function ()
    function patched(two_units::Bool)
      t = read_powsybl_bundle(_powsybl_fixture("four_substations"))
      g = t.generators
      i = findfirst(==(two_units ? "GH2" : "GH1"), g.id)
      g.regulated_bus_id[i] = "S2VL1_0"
      g.regulated_bus_breaker_bus_id[i] = "S2VL1_0"
      g.target_v[i] = 410.0
      g.min_q[i] = g.max_q[i] = g.min_q_at_target_p[i] = g.max_q_at_target_p[i] = 10.0
      if two_units
        bus = g.bus_breaker_bus_id[findfirst(==("GH1"), g.id)]
        g.bus_breaker_bus_id[i] = bus
        k = findfirst(==("GH3"), g.id)
        g.bus_breaker_bus_id[k] = bus
        g.voltage_regulator_on[k] = false
        g.target_q[k] = 0.0
      end
      return t
    end
    node_state(net) = [(n._nodeType, n._vm_pu, n._va_deg, n._pƩGen, n._qƩGen) for n in net.nodeVec]
    unit_state(net) = [(Sparlectra.getPosumerBusIndex(p), p.qVal, p.vm_pu, p.isRegulated, p.isAPUNode) for p in net.prosumpsVec]
    scf(net) = (d = mktempdir(); read(exportSCF(net; file = joinpath(d, "c.scf.json")), String))
    for (two_units, unit) in ((false, "GH1"), (true, "GH2"))
      net_r, rep_r = build_net_from_powsybl(patched(two_units), PowsyblAdapterOptions(remote_regulation = :remote))
      net_h, _ = build_net_from_powsybl(patched(two_units), PowsyblAdapterOptions(remote_regulation = :hold_local))
      @test any(m -> occursin("$(unit): remote voltage control not attached (empty reactive range", m), rep_r.messages)
      @test isempty(Sparlectra.machine_controllers(net_r))
      @test node_state(net_r) == node_state(net_h)
      @test unit_state(net_r) == unit_state(net_h)
      @test Sparlectra.getQLimits_pu(net_r) == Sparlectra.getQLimits_pu(net_h)
      @test scf(net_r) == scf(net_h)
      if two_units
        # the patch reaches the cases it is meant for
        g = patched(true).generators
        b = net_h.busDict[g.bus_breaker_bus_id[findfirst(==("GH1"), g.id)]]
        @test count(p -> Sparlectra.getPosumerBusIndex(p) == b, net_h.prosumpsVec) == 3
        @test any(p -> p.isAPUNode, net_h.prosumpsVec)
        @test net_h.nodeVec[b]._qƩGen == 0.0
      end
      for net in (net_r, net_h)
        @test runpf!(net, 30, 1e-9, 0; method = :rectangular, islands_enabled = true)[2] == 0
      end
      @test getfield.(net_r.nodeVec, :_vm_pu) == getfield.(net_h.nodeVec, :_vm_pu)
    end
  end)() end

  # block E.3 (0.20.0): with the magnetizing admittances on the branches a
  # measurement set drawn from the solved power flow (Gaussian noise at
  # the stated sigmas, so the objective sits inside the chi-square band)
  # passes the estimator's global test with no suspicious row
  @testset "SE self-test on ieee14 and micro_grid_be" begin (function ()
    std = measurementStdDevs(vm = 1e-4, pinj = 1e-3, qinj = 1e-3, pflow = 1e-3, qflow = 1e-3)
    for (case, opts) in (("ieee14", PowsyblAdapterOptions()), ("micro_grid_be", PowsyblAdapterOptions(remote_regulation = :remote)))
      tables = read_powsybl_bundle(_powsybl_fixture(case))
      net, _ = build_net_from_powsybl(tables, opts)
      res = run_sparlectra(net = net, config = _powsybl_olf_config())
      @test res.numerical_converged
      meas = generateMeasurementsFromPF(net; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = true, stddev = std, rng = MersenneTwister(7))
      diag = runse_diagnostics(net, meas)
      summary = summarize_se_diagnostics(diag)
      @test summary.global_consistency
      @test summary.suspicious_count == 0
    end
  end)() end

  # the generators of a PowSyBl case are its short-circuit sources: the
  # reactances of the IIDM extension generatorShortCircuit (ohm at the
  # generator's voltage level) reach the engine in pu on the machine base,
  # a generator without the extension is evaluated with the engine's
  # default and flags the rows, and the columns survive a bundle
  @testset "short-circuit sources from generatorShortCircuit (ieee14)" begin (function ()
    source = read(joinpath(_powsybl_fixture("ieee14"), "ieee14.xiidm"), String)
    ids = [String(m.captures[1]) for m in eachmatch(r"<iidm:generator id=\"([^\"]+)\"", source)]
    @test length(ids) == 5
    extension(id, attrs) = "    <iidm:extension id=\"$(id)\">\n        <gsc:generatorShortCircuit xmlns:gsc=\"http://www.powsybl.org/schema/iidm/ext/generator_short_circuit/1_0\" $(attrs)/>\n    </iidm:extension>\n"
    mktempdir() do dir
      one = joinpath(dir, "one.xiidm")
      write(one, replace(source, "</iidm:network>" => extension(ids[1], "directSubtransX=\"20.0\" directTransX=\"30.0\" stepUpTransformerX=\"5.0\"") * "</iidm:network>"))
      tables = SparlectraAdapters.read_iidm_tables(one)
      row = findfirst(==(ids[1]), tables.generators.id)
      @test tables.generators.direct_subtrans_x[row] == 20.0
      @test tables.generators.direct_trans_x[row] == 30.0
      @test tables.generators.step_up_transformer_x[row] == 5.0
      @test count(isnan, tables.generators.direct_subtrans_x) == 4
      net, _ = build_net_from_powsybl(tables, PowsyblAdapterOptions())
      machines = net.sc_sources.synchronous_machines
      @test length(machines) == 5
      machine = only(m for m in machines if m.mrid == ids[1])
      vn = Sparlectra.getNodeVn(net.nodeVec[net.busDict[machine.bus]])
      base = something(machine.ratedS_MVA, net.baseMVA)
      # the step-up reactance lies in series with the subtransient one
      @test machine.satDirectSubtransX_pu ≈ 25.0 * base / vn^2 rtol = 1e-12
      @test machine.satDirectTransX_pu ≈ 30.0 * base / vn^2 rtol = 1e-12
      @test count(m -> m.satDirectSubtransX_pu === nothing, machines) == 4
      # the four generators without the extension carry no rating either
      # (the file states none), which is a reason of its own
      flagged = run_with_expected_warnings(["has no usable x''_d", "has no usable ratedS", "has neither x''_d nor ratedS"]) do
        runShortCircuit!(net; case = :max)
      end
      @test all(r -> r.status === :ok, flagged.rows)
      @test any(r -> r.contains_defaulted_data, flagged.rows)
      @test any(r -> any(why -> occursin("has neither x''_d nor ratedS", why), r.reasons), flagged.rows)
      # the columns are part of the bundle form
      write_powsybl_bundle(tables, joinpath(dir, "one.powsybl"))
      again = read_powsybl_bundle(joinpath(dir, "one.powsybl"))
      @test again.generators.direct_subtrans_x[findfirst(==(ids[1]), again.generators.id)] == 20.0
      # every generator with data and a rating: nothing is substituted
      all_file = joinpath(dir, "all.xiidm")
      rated = replace(source, r"<iidm:generator id=" => "<iidm:generator ratedS=\"100.0\" id=")
      write(all_file, replace(rated, "</iidm:network>" => join(extension(id, "directSubtransX=\"20.0\"") for id in ids) * "</iidm:network>"))
      full, _ = build_net_from_powsybl(SparlectraAdapters.read_iidm_tables(all_file), PowsyblAdapterOptions())
      clean = run_with_expected_warnings(String[]) do
        runShortCircuit!(full; case = :max)
      end
      @test all(r -> r.status === :ok && !r.contains_defaulted_data, clean.rows)
      # a wind generator is a converter unit: its record carries the mark
      # and the engine takes it as a current source, k times the rated
      # current from ratedS (as a CGMES machine on a WindGeneratingUnit)
      wind_file = joinpath(dir, "wind.xiidm")
      write(wind_file, replace(source, "<iidm:generator id=\"$(ids[2])\" energySource=\"OTHER\"" => "<iidm:generator id=\"$(ids[2])\" energySource=\"WIND\" ratedS=\"60.0\""))
      wnet, _ = build_net_from_powsybl(SparlectraAdapters.read_iidm_tables(wind_file), PowsyblAdapterOptions())
      wrec = only(m for m in wnet.sc_sources.synchronous_machines if m.mrid == ids[2])
      @test wrec.converter_unit == "WindGeneratingUnit"
      @test count(m -> m.converter_unit !== nothing, wnet.sc_sources.synchronous_machines) == 1
      wrow = k -> only(run_with_expected_warnings(() -> runShortCircuit!(wnet; buses = [wrec.bus], case = :max, converter_current_factor = k), ["short-circuit: "]).rows)
      @test isapprox(wrow(1.5).ik_kA - wrow(0.0).ik_kA, 1.5 * 60.0 / (sqrt(3.0) * wrec.ratedU_kV); rtol = 1e-9)
      # the short-circuit data and the ratings change nothing in the power
      # flow: the same voltages as the file without them, bit for bit
      plain, _ = build_net_from_powsybl(SparlectraAdapters.read_iidm_tables(joinpath(_powsybl_fixture("ieee14"), "ieee14.xiidm")), PowsyblAdapterOptions())
      for net in (plain, full)
        _, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
        @test erg == 0
      end
      @test [n._vm_pu for n in plain.nodeVec] == [n._vm_pu for n in full.nodeVec]
      @test [n._va_deg for n in plain.nodeVec] == [n._va_deg for n in full.nodeVec]
      # the shipped demo file is this network; it has no reference
      # solution of its own, its power flow is the one of ieee14
      shipped = joinpath(dirname(@__DIR__), "data", "powsybl", "sp_ieee14_sc.xiidm")
      demo_bundle, _ = build_net_from_powsybl(SparlectraAdapters.read_iidm_tables(shipped), PowsyblAdapterOptions())
      _, demo_erg = runpf!(demo_bundle, 40, 1e-10, 0; method = :rectangular)
      @test demo_erg == 0
      @test maximum(abs.([n._vm_pu for n in demo_bundle.nodeVec] .- [n._vm_pu for n in plain.nodeVec])) < 1e-12
      @test count(m -> m.satDirectSubtransX_pu !== nothing && m.ratedS_MVA !== nothing, demo_bundle.sc_sources.synchronous_machines) == 5
      # the CGMES export keeps what the network carries: reactance and
      # rating of every machine come back from the delivery
      mkpath(joinpath(dir, "cgmes"))
      delivery = writeCGMESFiles(full; path = joinpath(dir, "cgmes"), created = Dates.DateTime(2026, 1, 1, 12, 0, 0), notices = String[], zip = true)
      back = SparlectraAdapters.importCGMES(path = delivery[end], require_boundary = false).net
      returned = back.sc_sources.synchronous_machines
      @test length(returned) == 5
      @test all(m -> m.satDirectSubtransX_pu !== nothing && m.ratedS_MVA !== nothing, returned)
      @test sort([m.satDirectSubtransX_pu for m in returned]) ≈ sort([m.satDirectSubtransX_pu for m in full.sc_sources.synchronous_machines]) rtol = 1e-12
    end
  end)() end


  # The import stores per transformer branch the tap changers of the state
  # estimation (se_tap_changers, origin :powsybl): one table
  # changer per IIDM ratio or phase tap changer, side :to. The truth is a
  # re-import of the .xiidm with one changer at another tapPosition: at the
  # import step and at the two table ends the stored set gives the ratio
  # and shift of the re-imported branch (1e-12) and its r, x, g, b relative
  # to the import step. four_substations has a ratio and a phase changer on
  # one transformer (the phase table carries r and x), micro_grid_be a
  # ratio table with r, x, g, b, a phase changer and a tapped 3W leg,
  # eurostag_tie_lines one ratio changer. A transformer without changer and
  # a line across voltage levels (ieee14) get an empty set. The bundle
  # gives the same sets as the .xiidm.
  @testset "tap changer sets of the tap estimation" begin (function ()
    S = Sparlectra
    source_of(case) = read(joinpath(_powsybl_fixture(case), case * ".xiidm"), String)
    build(text) = mktempdir() do dir
      f = joinpath(dir, "case.xiidm")
      write(f, text)
      first(build_net_from_powsybl(SparlectraAdapters.read_iidm_tables(f), PowsyblAdapterOptions()))
    end
    # `text` with the tap changer element `elem` of transformer `id` at tapPosition k
    function at_step(text, id, elem, k)
      a = findfirst("Transformer id=\"$(id)\"", text)
      t = findnext("<iidm:$(elem) ", text, last(a))
      e = findnext(">", text, last(t))
      tag = replace(text[first(t):first(e)], r" tapPosition=\"-?\d+\"" => " tapPosition=\"$(k)\"")
      return text[1:first(t)-1] * tag * text[first(e)+1:end]
    end
    function agrees(text, net, k, c)
      b0 = net.branchVec[k]
      set = b0.se_tap_changers
      ch = set.changers[c]
      s0 = Float64[x.step - x.neutral for x in set.changers]
      F0 = S._tap_impedance_factors(set, s0)
      ok = true
      for st in unique([Int(ch.step), ch.table[1].step, ch.table[end].step])
        bk = build(at_step(text, ch.mrid, ch.name, st)).branchVec[k]
        s = copy(s0)
        s[c] = st - ch.neutral
        R, P = S.tap_set_ratio_shift(set, s)
        F = S._tap_impedance_factors(set, s)
        ok &= isapprox(R, bk.tap_ratio; rtol = 1e-12) && abs(P - bk.phase_shift_deg) <= 1e-12
        ok &= isapprox(b0.r_pu * F[1] / F0[1], bk.r_pu; rtol = 1e-12) && isapprox(b0.x_pu * F[2] / F0[2], bk.x_pu; rtol = 1e-12)
        ok &= isapprox(b0.g_from_pu * F[3] / F0[3], bk.g_from_pu; rtol = 1e-12, atol = 1e-15) && isapprox(b0.b_from_pu * F[4] / F0[4], bk.b_from_pu; rtol = 1e-12, atol = 1e-15)
      end
      ok || println("      tap changer set of branch ", k, ", changer ", ch.name, ": no match with the re-import")
      return ok
    end
    trafo_idx(net) = [k for (k, b) in enumerate(net.branchVec) if b.ratio != 0.0]
    checked = 0
    for case in ("four_substations", "micro_grid_be", "eurostag_tie_lines")
      text = source_of(case)
      net = build(text)
      for k in trafo_idx(net), c in eachindex(net.branchVec[k].se_tap_changers.changers)
        @test agrees(text, net, k, c)
        checked += 1
      end
      # the bundle carries the same sets
      bnet, _ = build_net_from_powsybl(read_powsybl_bundle(_powsybl_fixture(case)), PowsyblAdapterOptions())
      for k in trafo_idx(net)
        a, b = net.branchVec[k].se_tap_changers, bnet.branchVec[k].se_tap_changers
        @test b.origin === :powsybl && isapprox(a.ratio_n, b.ratio_n; rtol = 1e-12) && length(a.changers) == length(b.changers)
        for (x, y) in zip(a.changers, b.changers)
          @test (x.name, x.mrid, x.role, x.neutral, x.low, x.high, x.step, x.impedance) == (y.name, y.mrid, y.role, y.neutral, y.low, y.high, y.step, y.impedance)
          @test all(((p, q),) -> p.step == q.step && isapprox(p.ratio, q.ratio; rtol = 1e-12) && isapprox(p.angle_deg, q.angle_deg; atol = 1e-12) && isapprox(p.x, q.x; rtol = 1e-12), zip(x.table, y.table))
        end
      end
    end
    @test checked == 7
    # four_substations: ratio then phase changer, neutral where rho is 1 and
    # alpha 0, the ratio at rho 1 from the rated voltages
    net = build(source_of("four_substations"))
    k = only(trafo_idx(net))
    set = net.branchVec[k].se_tap_changers
    vn(b) = net.nodeVec[b].comp.cVN
    @test set.origin === :powsybl && set.shift_n_deg == 0.0
    @test isapprox(set.ratio_n, vn(net.branchVec[k].toBus) / (400.0 / 225.0 * vn(net.branchVec[k].fromBus)); rtol = 1e-14)
    @test [(c.name, c.kind, c.role, c.side, c.neutral, c.low, c.high, c.step, c.impedance) for c in set.changers] == [("ratioTapChanger", :tabular, :ratio, :to, 1, 0, 2, 1.0, :none), ("phaseTapChanger", :tabular, :phase, :to, 16, 0, 32, 15.0, :table)]
    @test S._tap_release_mode(net.branchVec[k]) === :both
    @test S.tap_s_from_branch(set, net.branchVec[k]) == [0.0, -1.0]
    # micro_grid_be: the tapped 3W leg carries its changer, the two other
    # legs an empty set
    mg = build(source_of("micro_grid_be"))
    star = mg.busDict["84ed55f4-61f5-4d9d-8755-bba7b877a246_star"]
    legs = [b.se_tap_changers for b in mg.branchVec if b.toBus == star]
    @test length(legs) == 3 && count(st -> isempty(st.changers), legs) == 2
    @test only(only(filter(st -> !isempty(st.changers), legs)).changers).name == "ratioTapChanger2"
    # ieee14: three transformers without changer and two lines across voltage
    # levels map to ratio branches with an empty set, never released
    ieee = build(source_of("ieee14"))
    sets = [ieee.branchVec[k].se_tap_changers for k in trafo_idx(ieee)]
    @test length(sets) == 5 && all(st -> st.origin === :powsybl && isempty(st.changers), sets)
    @test all(k -> S._tap_release_mode(ieee.branchVec[k]) === nothing, trafo_idx(ieee))
    # a phase changer with a step the estimation cannot use (rho -1 away
    # from the import step) is left out with a notice; its import factor
    # stays fixed in the set, which still gives the branch at the import step
    text = source_of("four_substations")
    p = findfirst("<iidm:phaseTapChanger ", text)
    s1 = findnext("<iidm:step ", text, last(p))
    q = findnext("rho=\"", text, last(s1))
    v = findnext("\"", text, last(q) + 1)
    bad = text[1:last(q)] * "-1.0" * text[first(v):end]
    tables = mktempdir() do dir
      f = joinpath(dir, "bad.xiidm")
      write(f, bad)
      SparlectraAdapters.read_iidm_tables(f)
    end
    bnet, rep = build_net_from_powsybl(tables, PowsyblAdapterOptions())
    bb = bnet.branchVec[only(trafo_idx(bnet))]
    bset = bb.se_tap_changers
    @test [c.name for c in bset.changers] == ["ratioTapChanger"]
    @test any(m -> occursin("TWT/phaseTapChanger is not estimable", m), rep.messages)
    R, P = S.tap_set_ratio_shift(bset, [0.0])
    @test isapprox(R, bb.tap_ratio; rtol = 1e-12) && abs(P - bb.phase_shift_deg) <= 1e-12 && bset.shift_n_deg != 0.0
    # a changer without tapPosition: IIDM has no neutral
    # step, so the middle of the step list (four_substations phase changer,
    # steps 0 to 32: 16); the branch equals the re-import at tapPosition 16,
    # the changer is marked and named in the import report
    pt = findfirst("<iidm:phaseTapChanger ", text)
    pe = findnext(">", text, last(pt))
    nopos = text[1:first(pt)-1] * replace(text[first(pt):first(pe)], r" tapPosition=\"-?\d+\"" => "") * text[first(pe)+1:end]
    @test count("tapPosition=", nopos) == count("tapPosition=", text) - 1
    ntables = mktempdir() do dir
      f = joinpath(dir, "nopos.xiidm")
      write(f, nopos)
      SparlectraAdapters.read_iidm_tables(f)
    end
    nnet, nrep = build_net_from_powsybl(ntables, PowsyblAdapterOptions())
    kn = only(trafo_idx(nnet))
    ref = build(at_step(text, "TWT", "phaseTapChanger", 16)).branchVec[kn]
    nb = nnet.branchVec[kn]
    @test (nb.tap_ratio, nb.phase_shift_deg, nb.x_pu) == (ref.tap_ratio, ref.phase_shift_deg, ref.x_pu)
    @test [(c.step, c.step_assumed) for c in nb.se_tap_changers.changers] == [(1.0, false), (16.0, true)]
    @test "notice: tap changer TWT/phase: step not transferred, middle position 16 assumed" in nrep.messages
    @test !any(c -> c.step_assumed, net.branchVec[k].se_tap_changers.changers)
    # the same in the bundle: an empty tap cell puts the changer at the
    # middle of low_tap..high_tap, and the transformer columns at the
    # current tap follow the step rows; branch and set equal the re-import
    # at tapPosition 16
    bnet_a, brep_a = mktempdir() do dir
      b = joinpath(dir, "nopos.powsybl")
      _writable_copy(_powsybl_fixture("four_substations"), b)
      f = joinpath(b, "phase_tap_changers.csv")
      lines = readlines(f)
      k_row = only(i for i in eachindex(lines) if startswith(lines[i], "\"TWT\","))
      cells = split(lines[k_row], ",")
      cells[3] = ""
      lines[k_row] = join(cells, ",")
      write(f, join(lines, "\n") * "\n")
      build_net_from_powsybl(read_powsybl_bundle(b), PowsyblAdapterOptions())
    end
    bb_a = bnet_a.branchVec[kn]
    @test isapprox(bb_a.tap_ratio, ref.tap_ratio; rtol = 1e-12) && abs(bb_a.phase_shift_deg - ref.phase_shift_deg) <= 1e-12 && isapprox(bb_a.x_pu, ref.x_pu; rtol = 1e-12)
    @test [(c.step, c.step_assumed) for c in bb_a.se_tap_changers.changers] == [(1.0, false), (16.0, true)]
    @test "notice: tap changer TWT/phase: step not transferred, middle position 16 assumed" in brep_a.messages
  end)() end
end
