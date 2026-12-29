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

# file: test/test_scf.jl
# purpose: Sparlectra Case Format writer (issue #342, stage 1): deterministic
#          ids and byte-identical repeat exports, SI unit conversion against
#          hand-computed references, PGM subset shape, the namespaced
#          sparlectra block (roles, tap cascade, extra names, measurements),
#          the FACTS base-impedance guard, and the Web UI export route

# the shared capture helper needs both stdlibs when this file runs standalone
using Logging
# the Web UI export test packs a shipped CGMES delivery into a zip, the form
# the case directory holds it in
import ZipArchives

# the fixture comparison lives with the demo-case tests, so both use one rule
isdefined(@__MODULE__, :scf_roundtrip_field_diffs) || include("test_scf_support.jl")
# warmup_casePST as the SCF fixture converted once from its MATPOWER file
# (F5, test/fixtures/scf), read through the import path of the SE service
function _scf_test_net()
  cfg = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
  path = joinpath(@__DIR__, "fixtures", "scf", "warmup_casePST.scf.json")
  return Sparlectra.import_case(path, cfg; run_kind = :state_estimation).net
end

function run_scf_tests()

  @testset "own bus names vs external_id" begin (function ()
    # the shipped demo cases use the split deliberately: extra.name is the
    # invented place name (the reference name), external_id the short
    # technical handle. The import must apply the place name everywhere
    # AND restore the handle, so a re-export preserves both fields.
    net = Sparlectra.importSCF(joinpath(dirname(@__DIR__), "data", "scf", "sp_case5.scf.json"))
    @test haskey(net.busDict, "Sandau_110")
    @test haskey(net.busDict, "Lindhof_20")
    slack = net.nodeVec[net.busDict["Sandau_110"]]
    @test slack.comp.cID == "HV1"
    @test Sparlectra.getCompName(slack.comp) == "Sandau_110"
    d = mktempdir()
    f = exportSCF(net; file = joinpath(d, "names.scf.json"))
    root = Sparlectra.scf_json_parse(read(f, String))
    node_extra = [v for v in values(root["sparlectra"]["extra"]) if haskey(v, "bus_index")]
    by_handle = Dict(String(v["external_id"]) => String(v["name"]) for v in node_extra)
    @test by_handle["HV1"] == "Sandau_110"
    @test by_handle["MV1"] == "Lindhof_20"
    # no component_name rows appear: reference name and component name
    # agree on purpose in the shipped files
    @test all(!haskey(v, "component_name") for v in node_extra)

    # branches, appliances and links keep the name of the file as well, not
    # the generated one (B_2WT_110_4_5 before 0.60.0), and the external_id
    # as their component id; the kind of a named branch still reads from its
    # build (Trafo, Line), and the re-export writes the names back
    tr = net.branchVec[5]
    @test tr.comp.cName == "Lindhof_110_20" && tr.comp.cID == "#B_2WT_110_4_5#5"
    @test Sparlectra._branch_kind_label(net, tr) == "Trafo"
    @test net.branchVec[1].comp.cName == "Sandau_Borntal" && Sparlectra._branch_kind_label(net, net.branchVec[1]) == "Line"
    br_extra = Dict(Int(v["branch_index"]) => String(v["name"]) for v in values(root["sparlectra"]["extra"]) if haskey(v, "branch_index"))
    @test br_extra[5] == "Lindhof_110_20" && br_extra[1] == "Sandau_Borntal"
    f6 = joinpath(dirname(@__DIR__), "data", "scf", "sp_case6tap.scf.json")
    net6 = Sparlectra.importSCF(f6)
    @test [b.comp.cName for b in net6.branchVec[5:7]] == ["T1_Nordwerk_Kreuzau", "T2_Suedfeld_Ostheim", "T3_Mittelbach_Lindenau"]
    @test [p.comp.cName for p in net6.prosumpsVec] == ["Gen_Nordwerk", "Gen_Suedfeld", "Ld_Mittelbach", "Ld_Ostheim", "Ld_Lindenau"]

    # a generic_branch without a tap_changer row has no changer: the
    # constructor's default grid (0.9 to 1.1, read as positions -14..17)
    # was kept before 0.60.0. T2 of sp_case6tap declares one (+-12 steps of
    # 1.25 %); with its row taken out of the file it has none
    t2 = net6.branchVec[6]
    @test t2.has_ratio_tap && !t2.has_phase_tap && t2.tap_step == 0.0125
    @test t2.tap_min ≈ 1 / 1.15 && t2.tap_max ≈ 1 / 0.85
    root6 = Sparlectra.scf_json_parse(read(f6, String))
    filter!(r -> r["branch"] != 12, root6["sparlectra"]["components"]["tap_changer"])
    bare = Sparlectra.scf_to_net(root6)
    @test !bare.branchVec[6].has_ratio_tap && !bare.branchVec[6].has_phase_tap
    @test bare.branchVec[7].has_ratio_tap && !bare.branchVec[7].has_phase_tap
  end)() end

  @testset "deterministic ids and byte-identical repeat export" begin (function ()
    net = _scf_test_net()
    d = mktempdir()
    a = exportSCF(net; file = joinpath(d, "a.scf.json"), source_format = "matpower")
    b = exportSCF(net; file = joinpath(d, "b.scf.json"), source_format = "matpower")
    @test read(a, String) == read(b, String)
    # a freshly imported net of the same case must produce the same bytes:
    # ids come from the component names, not from Dict iteration order
    net2 = _scf_test_net()
    c = exportSCF(net2; file = joinpath(d, "c.scf.json"), source_format = "matpower")
    @test read(a, String) == read(c, String)
    # the file ends with a newline and parses as the documented root shape
    txt = read(a, String)
    @test endswith(txt, "\n")
    @test startswith(txt, "{\n  \"version\": \"1.0\",\n  \"type\": \"input\",\n  \"is_batch\": false,")
  end)() end


  @testset "PGM subset shape and SI unit conversion" begin (function ()
    net = _scf_test_net()
    root = Sparlectra.net_to_scf(net; f_nom = 50.0)
    data = root["data"]
    @test root["version"] == "1.0"
    @test root["type"] == "input"
    @test root["is_batch"] === false
    @test haskey(data, "node") && haskey(data, "line") && haskey(data, "generic_branch")
    # only components of the documented Rev. 1 subset appear
    allowed = Set(["node", "line", "generic_branch", "link", "source", "sym_load", "sym_gen", "shunt", "voltage_regulator", "sym_voltage_sensor", "sym_power_sensor", "sym_current_sensor", "fault"])
    @test all(k -> k in allowed, keys(data))
    # ids are unique across every component of the file, including the
    # sparlectra-only ones
    ids = Int[]
    for (_, rows) in data
      append!(ids, Int[r["id"] for r in rows])
    end
    for (_, rows) in get(root["sparlectra"], "components", Dict{String,Any}())
      append!(ids, Int[r["id"] for r in rows])
    end
    @test length(ids) == length(unique(ids))
    # node voltages in V
    nodes = Dict(r["id"] => r for r in data["node"])
    names = root["sparlectra"]["extra"]
    bus1 = parse(Int, only(id for (id, e) in names if get(e, "bus_index", 0) == 1))
    @test nodes[bus1]["u_rated"] ≈ Sparlectra.getNodeVn(net.nodeVec[1]) * 1000.0
    # line impedance in ohm on the TO-side base (Sparlectra stamps the tap
    # on the from side, so r_pu/x_pu are to-side referenced like PGM's
    # generic_branch); check one line against the hand computation
    lrow = first(data["line"])
    lidx = only(get(e, "branch_index", 0) for (id, e) in names if string(lrow["id"]) == id)
    br = net.branchVec[lidx]
    vn = Sparlectra.getNodeVn(net.nodeVec[Int(br.toBus)])
    zb = (vn * 1000.0)^2 / (net.baseMVA * 1.0e6)
    @test lrow["r1"] ≈ br.r_base_pu * zb
    @test lrow["x1"] ≈ br.x_base_pu * zb
    # charging susceptance becomes a capacitance in farad
    @test lrow["c1"] ≈ (br.b_pu / zb) / (2 * pi * 50.0)
    # transformer: k and theta describe the LIVE tap position
    grow = first(data["generic_branch"])
    gidx = only(get(e, "branch_index", 0) for (id, e) in names if string(grow["id"]) == id)
    t = Sparlectra.calcBranchRatio(net.branchVec[gidx])
    @test grow["k"] ≈ abs(t)
    @test grow["theta"] ≈ angle(t)
    # appliance powers in SI: the internal MW/MVar become W/var
    if haskey(data, "sym_load")
      ids = Sparlectra.scf_id_map(net)
      byid = Dict(v => k for (k, v) in ids.prosumer)
      lo = first(data["sym_load"])
      ps = net.prosumpsVec[byid[lo["id"]]]
      @test lo["p_specified"] ≈ (ps.pVal === nothing ? 0.0 : ps.pVal) * 1.0e6
      @test lo["q_specified"] ≈ (ps.qVal === nothing ? 0.0 : ps.qVal) * 1.0e6
    end
  end)() end

  @testset "sparlectra block: roles, taps, names" begin (function ()
    net = _scf_test_net()
    root = Sparlectra.net_to_scf(net; intended_calculations = String["power_flow", "state_estimation"])
    sp = root["sparlectra"]
    # a net without a layout is written as 1.3, the last revision that
    # Sparlectra 1.4.1 and older read
    @test net.layout === nothing && sp["format_version"] == Sparlectra.SCF_FORMAT_VERSION_NO_LAYOUT == "1.3"
    @test sp["meta"]["s_base"] ≈ net.baseMVA * 1.0e6
    @test sp["meta"]["f_nom"] == 50.0
    @test "state_estimation" in sp["meta"]["intended_calculations"]
    # the slack is stated explicitly, never inferred by the reader
    @test sp["roles"]["slack"]["mode"] == "single"
    @test length(sp["roles"]["slack"]["nodes"]) == 1
    # every component carries its reference name, the resolution table the
    # controller and contingency sections rely on
    @test all(e -> haskey(e, "name"), values(sp["extra"]))
    # the tap cascade: the demo case has a ratio changer and a Delta-u PST
    taps = sp["components"]["tap_changer"]
    @test length(taps) == 2
    ratio_tc = only(t for t in taps if any(c -> c["index"] == 1, t["controllers"]))
    @test only(c for c in ratio_tc["controllers"] if c["index"] == 1)["step"] > 0.0
    pst_tc = only(t for t in taps if any(c -> c["index"] == 2, t["controllers"]))
    pstc = only(c for c in pst_tc["controllers"] if c["index"] == 2)
    @test pstc["alpha_deg"] == 90.0
    @test pstc["step"] == 0.01
    @test pstc["pos_min"] == -10 && pstc["pos_max"] == 10
    # start state is opt-in and never called a result
    @test !haskey(sp, "start_state")
    root2 = Sparlectra.net_to_scf(net; include_start_state = true)
    @test haskey(root2["sparlectra"], "start_state")
    @test root2["sparlectra"]["start_state"]["source"] == "solved_power_flow"
    @test !haskey(root2["sparlectra"], "results")
  end)() end

  @testset "three-winding grouping and reference names" begin (function ()
    # the star equivalent as Sparlectra builds it (and as PGM documents
    # it): three generic_branch legs plus one auxiliary star node
    net = Net(name = "t3w", baseMVA = 100.0)
    addBus!(net = net, busName = "HV", vn_kV = 380.0)
    addBus!(net = net, busName = "MV", vn_kV = 110.0)
    addBus!(net = net, busName = "LV", vn_kV = 30.0)
    addBus!(net = net, busName = "AUX3WT_T1", vn_kV = 380.0, isAux = true)
    for (term, r, x) in (("HV", 0.001, 0.05), ("MV", 0.002, 0.04), ("LV", 0.003, 0.03))
      addPIModelTrafo!(net = net, fromBus = "AUX3WT_T1", toBus = term, r_pu = r, x_pu = x, b_pu = 0.0, status = 1, ratio = 1.0, ratedS = 300.0)
    end
    addProsumer!(net = net, busName = "HV", type = "ExternalNetworkInjection", referencePri = "HV", vm_pu = 1.0, va_deg = 0.0)
    addProsumer!(net = net, busName = "MV", type = "ENERGYCONSUMER", p = 50.0, q = 10.0)
    root = Sparlectra.net_to_scf(net)
    sp = root["sparlectra"]
    groups = sp["components"]["transformer3w"]
    @test length(groups) == 1
    g = only(groups)
    # the star node is declared auxiliary, so reports and observability
    # statistics can exclude it
    @test g["star_node"] in sp["roles"]["aux_nodes"]
    @test length(g["ends"]) == 3
    @test [e["role"] for e in g["ends"]] == ["hv", "mv", "lv"]
    # roles follow the terminal voltage, highest first
    @test [e["u_rated"] for e in g["ends"]] == [380000.0, 110000.0, 30000.0]
    # the electrical values live exactly once, in the three legs
    legs = Set(e["branch"] for e in g["ends"])
    @test length(legs) == 3
    @test all(r -> r["id"] in legs, root["data"]["generic_branch"])
    @test g["leg_direction"] == "star_to_terminal"
    # every leg starts at the star node, so no reader has to guess
    for row in root["data"]["generic_branch"]
      @test row["from_node"] == g["star_node"]
    end
    # a leg turned to terminal → star (a tapped CGMES leg) is reported
    turned = deepcopy(net)
    br = turned.branchVec[2]
    br.fromBus, br.toBus = br.toBus, br.fromBus
    @test only(Sparlectra.net_to_scf(turned)["sparlectra"]["components"]["transformer3w"])["leg_direction"] == "mixed"
    # reference names (the busDict keys every other section resolves
    # against) are what `extra.name` carries; addBus! names the node after
    # its busName, so no separate component name travels
    byname = Dict(e["name"] => e for e in values(sp["extra"]))
    @test haskey(byname, "AUX3WT_T1")
    @test !haskey(byname["AUX3WT_T1"], "component_name")
    @test haskey(byname, "HV") && haskey(byname, "MV") && haskey(byname, "LV")
  end)() end

  @testset "round-trip identity: bytes, power flow, state estimation" begin (function ()
    # the format's core promise: build, write, read, write produces the
    # same bytes, and a run on the re-read network reproduces the original
    # numerically, not just approximately
    net = _scf_test_net()
    Sparlectra.readMeasurementTable!(net; file = joinpath(@__DIR__, "fixtures", "scf", "warmup_casePST.measurements.csv"), zero_injection = false)
    d = mktempdir()
    kw = (source_format = "matpower", source_reference = "warmup_casePST.m", include_start_state = true)
    a = exportSCF(net; file = joinpath(d, "a.scf.json"), kw...)
    back = importSCF(a)
    b = exportSCF(back; file = joinpath(d, "b.scf.json"), kw...)
    @test read(a, String) == read(b, String)
    # structure survives element by element
    @test length(back.nodeVec) == length(net.nodeVec)
    @test length(back.branchVec) == length(net.branchVec)
    @test length(back.prosumpsVec) == length(net.prosumpsVec)
    @test length(back.shuntVec) == length(net.shuntVec)
    @test length(back.linkVec) == length(net.linkVec)
    @test length(back.measurements) == length(net.measurements)
    @test Set(keys(back.busDict)) == Set(keys(net.busDict))
    # the model the solver sees is bit-identical
    @test Sparlectra.createYBUS(net = net, sparse = true) == Sparlectra.createYBUS(net = back, sparse = true)
    @test [b_.tap_ratio for b_ in back.branchVec] == [b_.tap_ratio for b_ in net.branchVec]
    @test [b_.phase_shift_deg for b_ in back.branchVec] == [b_.phase_shift_deg for b_ in net.branchVec]
    @test [b_.has_phase_tap for b_ in back.branchVec] == [b_.has_phase_tap for b_ in net.branchVec]
    @test [b_.phase_du_step for b_ in back.branchVec] == [b_.phase_du_step for b_ in net.branchVec]
    # measurements survive with value, sigma, order, and id
    @test [m.id for m in back.measurements] == [m.id for m in net.measurements]
    @test [m.value for m in back.measurements] == [m.value for m in net.measurements]
    @test [m.sigma for m in back.measurements] == [m.sigma for m in net.measurements]
    # the measurements as PGM sensors: P and Q of one location pair into a
    # single power sensor, so there are fewer sensors than measurements, and
    # every sensor is named by a row
    adoc = Sparlectra.scf_json_parse(read(a, String))
    adata = adoc["data"]
    arows = adoc["sparlectra"]["measurements"]["rows"]
    sensor_kinds = ("sym_voltage_sensor", "sym_power_sensor", "sym_current_sensor")
    @test sum(length(get(adata, k, [])) for k in sensor_kinds) < length(net.measurements)
    @test Set(r["sensor"] for r in arows) == Set(s["id"] for k in sensor_kinds for s in get(adata, k, []))
    # units without a base: U and its sigma in kV of the node, voltage
    # sensors in volt, power sensors at a node or a branch end
    ku = findfirst(r -> r["type"] == "U", arows)
    @test arows[ku]["sigma"] ≈ net.measurements[ku].sigma * Sparlectra.getNodeVn(net.nodeVec[net.measurements[ku].busIdx])
    @test first(adata["sym_voltage_sensor"])["u_measured"] > 1000.0
    @test first(adata["sym_power_sensor"])["measured_terminal_type"] in ("node", "branch_from", "branch_to")
    # every measurement kind, shunt-bay rows included: the export used to
    # drop ShuntQMeas and the bus-referenced ImagMeas without a word
    full = importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")))
    runpf!(full, 60, 1e-8, 0)
    full_meas = Sparlectra.generateMeasurementsFromPF(full; includeImag = true, includeIa = true, includeShuntQ = true, includeVa = true)
    empty!(full.measurements)
    append!(full.measurements, full_meas)
    bay = first(sh.busIdx for sh in full.shuntVec if sh.status == 1)
    Sparlectra.addMeasurement!(full.measurements; typ = Sparlectra.ImagMeas, value = 12.5, sigma = 0.5, busIdx = bay, id = "Imag_shunt_probe")
    Sparlectra.addMeasurement!(full.measurements; typ = Sparlectra.IaMeas, value = 91.0, sigma = 0.05, busIdx = bay, active = false, id = "Ia_shunt_probe")
    @test any(m -> m.typ == Sparlectra.ShuntQMeas, full.measurements)
    # redundant readings without an explicit id share the default id; one of
    # each pair goes first. The file position follows the row, not the id
    # (keyed by id, both rows got the last position and the reader moved the
    # first one to the back)
    dup = Sparlectra.Measurement[]
    for (typ, v) in ((Sparlectra.ShuntQMeas, 4.0), (Sparlectra.VmMeas, 1.01), (Sparlectra.ShuntQMeas, 4.2), (Sparlectra.VmMeas, 1.02))
      Sparlectra.addMeasurement!(dup; typ = typ, value = v, sigma = 0.5, busIdx = bay)
    end
    @test dup[1].id == dup[3].id && dup[2].id == dup[4].id
    pushfirst!(full.measurements, dup[1], dup[2])
    append!(full.measurements, dup[3:4])
    # a derived and a restored row (1.1.1): the origin crosses the file, so
    # both keep their protection from bad-data elimination; before, every
    # row came back as a reading and lost it
    Sparlectra.addMeasurement!(full.measurements; typ = Sparlectra.ShuntQMeas, value = 4.1, sigma = 0.5, busIdx = bay, id = "ShuntQ_derived_probe", origin = :derived)
    Sparlectra.addMeasurement!(full.measurements; typ = Sparlectra.PinjMeas, value = 0.0, sigma = 5.0, busIdx = bay, id = "Pinj_restore_probe", origin = :pseudo_restore)
    fa = exportSCF(full; file = joinpath(d, "full_a.scf.json"))
    full_back = importSCF(fa)
    @test length(full_back.measurements) == length(full.measurements)
    @test [(m.typ, m.busIdx, m.branchIdx, m.direction, m.id, m.value, m.sigma, m.active) for m in full_back.measurements] == [(m.typ, m.busIdx, m.branchIdx, m.direction, m.id, m.value, m.sigma, m.active) for m in full.measurements]
    @test read(exportSCF(full_back; file = joinpath(d, "full_b.scf.json")), String) == read(fa, String)
    @test [m.origin for m in full_back.measurements] == [m.origin for m in full.measurements]
    probes = filter(m -> m.id in ("ShuntQ_derived_probe", "Pinj_restore_probe"), full_back.measurements)
    @test [m.origin for m in probes] == [:derived, :pseudo_restore] && all(Sparlectra._elimination_protected, probes)
    # a set of readings writes no origin key, and a row without one reads
    # as a reading (every file before 1.1.1)
    @test !any(r -> haskey(r, "origin"), arows) && all(m -> m.origin === :measured, back.measurements)
    mtuple(n) = [(m.typ, m.busIdx, m.branchIdx, m.direction, m.id, m.value, m.sigma, m.active) for m in n.measurements]
    # SCF since 1.2: one row per measurement with the table semantics; the shunt
    # bay is a row of its own with the value, current sensors carry ampere
    fdoc = Sparlectra.scf_json_parse(read(fa, String))
    @test fdoc["sparlectra"]["format_version"] == Sparlectra.SCF_FORMAT_VERSION == "1.4"
    rows = fdoc["sparlectra"]["measurements"]["rows"]
    @test !haskey(fdoc["sparlectra"]["measurements"], "shunt_bay_rows")
    @test length(rows) == length(full.measurements)
    @test String[r["type"] for r in rows] == String[Sparlectra._scf_table_type(m) for m in full.measurements]
    # an id is written only where it is not the default of its location
    # (the generated rows), and it reads back either way
    @test [get(r, "id", nothing) for r in rows] == [m.id == Sparlectra._default_measurement_id(m.typ; busIdx = m.busIdx, branchIdx = m.branchIdx, direction = m.branchIdx === nothing ? :none : m.direction) ? nothing : m.id for m in full.measurements]
    # the two shunt-bay probes and the two origin probes
    @test count(r -> haskey(r, "id"), rows) == 4
    bay_row = only(r for r in rows if get(r, "id", "") == "Imag_shunt_probe")
    @test haskey(bay_row["terminal"], "shunt_bay") && bay_row["type"] == "I" && bay_row["value"] == 12.5 && !haskey(bay_row, "sensor")
    @test only(r for r in rows if get(r, "id", "") == "Ia_shunt_probe")["valid"] == false
    @test all(r -> !haskey(r, "sensor") && haskey(r, "value"), [r for (r, m) in zip(rows, full.measurements) if m.typ == Sparlectra.ShuntQMeas])
    ki = findfirst(r -> r["type"] == "I" && haskey(r, "sensor"), rows)
    isensor = only(s for s in fdoc["data"]["sym_current_sensor"] if s["id"] == rows[ki]["sensor"])
    @test isensor["i_measured"] == full.measurements[ki].value
    # a U value no Float64 divides back to its per-unit value is written
    # with 18 digits and read at 256 bits, as the measurement table does
    vn = Sparlectra.getNodeVn(full.nodeVec[bay])
    pu18 = first(x for x in (0.9 + k * 1.0e-6 for k in 1:200_000) if Sparlectra._measurement_table_digits(Sparlectra._measurement_table_kv_text(x, vn * 1.0e3 / 1.0e3)) > 17)
    long = deepcopy(full)
    # (the sigma is always written in kV, the value only where the sensor
    # does not read back, so the sigma carries the long number here)
    Sparlectra.addMeasurement!(long.measurements; typ = Sparlectra.VmMeas, value = pu18, sigma = pu18, busIdx = bay, id = "Vm_long")
    fl = exportSCF(long; file = joinpath(d, "long.scf.json"))
    @test occursin("\"sigma\": " * Sparlectra._measurement_table_kv_text(pu18, vn * 1.0e3 / 1.0e3) * ",", read(fl, String))
    @test last(importSCF(fl).measurements).value === pu18 && last(importSCF(fl).measurements).sigma === pu18
    @test read(exportSCF(importSCF(fl); file = joinpath(d, "long_b.scf.json")), String) == read(fl, String)
    # a zero-injection row carries its flag in the row (written only when
    # true); in 1.2 the id decides nothing, so a row with the ZI id shape
    # but without the flag stays an ordinary measurement
    zinet = deepcopy(full)
    empty!(zinet.measurements)
    Sparlectra.addZeroInjectionMeasurements!(zinet.measurements; net = zinet, busIdxs = [bay])
    Sparlectra.addMeasurement!(zinet.measurements; typ = Sparlectra.PinjMeas, value = 0.0, sigma = 0.001, busIdx = bay, id = "ZI_PINJ_bus_99")
    Sparlectra.addMeasurement!(zinet.measurements; typ = Sparlectra.QinjMeas, value = 0.5, sigma = 0.001, busIdx = bay, id = "meter_q", zero_injection = true)
    fz = exportSCF(zinet; file = joinpath(d, "zi.scf.json"))
    @test [get(r, "zero_injection", false) for r in Sparlectra.scf_json_parse(read(fz, String))["sparlectra"]["measurements"]["rows"]] == [true, true, false, true]
    @test [m.zero_injection for m in importSCF(fz).measurements] == [true, true, false, true]
    @test read(exportSCF(importSCF(fz); file = joinpath(d, "zi_b.scf.json")), String) == read(fz, String)
    # only value and sigma of measurements.rows keep a long literal as
    # text; anywhere else it is a Float64 (parsed as before), and the writer
    # never refuses what the reader produced
    for lit in ("0.10000000000000000000", "0.123456789012345678", "110.000000000000000000", "1.0000000000000000001e-8", "12345678901234567890.5")
      doc = Sparlectra.scf_json_parse("{\"a\": $(lit), \"sparlectra\": {\"measurements\": {\"rows\": [{\"value\": $(lit), \"type\": \"P\"}]}}}")
      @test doc["a"] isa Float64 && doc["a"] === parse(Float64, lit)
      cell = doc["sparlectra"]["measurements"]["rows"][1]["value"]
      @test cell isa Sparlectra.ScfDecimalText && cell.text == lit && cell.value === parse(Float64, lit)
      out = Sparlectra.scf_json_string(doc)
      @test occursin("\"a\": $(repr(parse(Float64, lit)))", out) && occursin("\"value\": $(lit)", out)
    end
    # a 1.2 file whose U row carries such a literal (a hand edit) reads and
    # writes back unchanged through the typed reader and writer
    hand = replace(read(fl, String), r"\"type\": \"U\"\n( *)\}" => s"\"type\": \"U\",\n\1  \"value\": 110.000000000000000000\n\1}"; count = 1)
    @test occursin("110.000000000000000000", hand)
    fh = joinpath(d, "hand.scf.json")
    write(fh, hand)
    @test any(m -> m.typ == Sparlectra.VmMeas, importSCF(fh).measurements)
    fh2 = joinpath(d, "hand_b.scf.json")
    write_scf_json(read_scf_json(fh), fh2)
    @test read(fh2, String) == hand
    # reader validation: a wrong type at a node, an undefined node, a sensor
    # at another location and an unknown key are named
    # (row 2 is a U at a node with its sensor, row 1 a shunt-bay Q)
    @test rows[2]["type"] == "U" && haskey(rows[1]["terminal"], "shunt_bay")
    psens = first(r["sensor"] for r in rows if r["type"] == "P")
    for (k, f) in ((2, r -> r["zero_injection"] = true), (2, r -> r["type"] = "I"), (2, r -> r["node"] = 99999), (2, r -> r["sensor"] = psens), (2, r -> r["mystery"] = 1), (1, r -> r["terminal"] = Dict("shunt_bay" => 99999)), (1, r -> r["type"] = "P"))
      bad = deepcopy(fdoc)
      f(bad["sparlectra"]["measurements"]["rows"][k])
      @test_throws ArgumentError Sparlectra.scf_to_net(bad)
    end
    # a sensor no row names (added by hand) is read after the rows with its
    # default id; the rows keep their values
    dropped = deepcopy(fdoc)
    gone = popat!(dropped["sparlectra"]["measurements"]["rows"], 2)
    moved = Sparlectra.scf_to_net(dropped).measurements
    @test length(moved) == length(full.measurements)
    @test last(moved).typ == Sparlectra.VmMeas && isapprox(last(moved).value, full.measurements[2].value; rtol = 1e-14) && last(moved).id != full.measurements[2].id && !haskey(gone, "id")
    @test mtuple((measurements = moved[1:(end-1)],)) == mtuple((measurements = full.measurements[[1; 3:end]],))
    # power flow: identical iterations and identical voltages
    i1, e1 = runpf!(net, 60, 1e-8, 0)
    i2, e2 = runpf!(back, 60, 1e-8, 0)
    @test (i1, e1) == (i2, e2)
    @test [n._vm_pu for n in back.nodeVec] == [n._vm_pu for n in net.nodeVec]
    @test [n._va_deg for n in back.nodeVec] == [n._va_deg for n in net.nodeVec]
    # a row the file has no slot for (a link flow) is named, not dropped
    # silently
    @test !isempty(back.linkVec)
    Sparlectra.addMeasurement!(back.measurements; typ = Sparlectra.PflowMeas, value = 1.0, sigma = 0.1, linkIdx = 1)
    nf = @test_logs (:warn, r"link flow row\(s\) are not written") match_mode = :any exportSCF(back; file = joinpath(d, "noslot.scf.json"), kw...)
    @test length(importSCF(nf).measurements) == length(back.measurements) - 1
    # The shunt of a shunt voltage controller belongs to the controller: the
    # export leaves it out and the controller entry rebuilds it. Written as a
    # plain shunt too, sp_case60 gained one shunt per round trip, and after a
    # control run that row held the solved susceptance (twice the
    # compensation). The present susceptance travels as the start value.
    svc = importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case60.scf.json")))
    n_shunts = length(svc.shuntVec)
    sa = exportSCF(svc; file = joinpath(d, "svc_a.scf.json"), include_start_state = true)
    svc_back = importSCF(sa)
    svc_again = importSCF(exportSCF(svc_back; file = joinpath(d, "svc_b.scf.json"), include_start_state = true))
    @test (length(svc_back.shuntVec), length(svc_again.shuntVec)) == (n_shunts, n_shunts)
    @test read(joinpath(d, "svc_b.scf.json"), String) == read(sa, String)
    runpf!(svc, 60, 1e-8, 0)
    runpf!(svc_again, 60, 1e-8, 0)
    @test [n._vm_pu for n in svc_again.nodeVec] == [n._vm_pu for n in svc.nodeVec]
    exact = PowerFlowConfig(tol = 1e-8)
    @test Sparlectra.run_control!(svc; pf_config = exact, verbose = 0).converged
    svc_ctrl = only(c for c in collect_outer_controllers(svc) if c isa Sparlectra.ShuntVoltageControl)
    @test svc_ctrl.bs_mvar != 0.0
    solved = importSCF(exportSCF(svc; file = joinpath(d, "svc_solved.scf.json")))
    @test length(solved.shuntVec) == n_shunts
    @test only(c for c in collect_outer_controllers(solved) if c isa Sparlectra.ShuntVoltageControl).bs_mvar == svc_ctrl.bs_mvar
    Sparlectra.run_control!(solved; pf_config = exact, verbose = 0)
    @test maximum(abs(solved.nodeVec[i]._vm_pu - svc.nodeVec[i]._vm_pu) for i in eachindex(svc.nodeVec)) < 1e-8
    # the strict PGM file drops the controller, so there the shunt stays as
    # a plain shunt with its present susceptance
    strict_svc = @test_logs (:warn, r"strict_pgm = true") match_mode = :any exportSCF(svc; file = joinpath(d, "svc.pgm.json"), strict_pgm = true)
    @test length(Sparlectra.scf_json_parse(read(strict_svc, String))["data"]["shunt"]) == n_shunts
    # The state of a controller shunt travels in its controller entry: the
    # SVC shunt out of service, a switched bank (MSC) shunt released for
    # estimation. The bank sits one ulp off its block grid, as after a
    # solve, and a plain shunt added after both controllers gets another
    # index on import; all of it survives export, import, export bytewise.
    st_net = importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case60.scf.json")))
    st_svc = only(c for c in collect_outer_controllers(st_net) if c isa Sparlectra.ShuntVoltageControl)
    st_net.shuntVec[st_svc.shunt_idx].status = 0
    msc = addShuntVoltageControl!(st_net; bus = "Waldsee_110", target_vm_pu = 1.0, bs_min_mvar = -10.0, bs_max_mvar = 10.0, step_mvar = 5.0)
    st_net.shuntVec[msc.shunt_idx].estimate = true
    msc.bs_mvar = nextfloat(5.0)
    addShunt!(net = st_net, busName = "Lindeck_110", pShunt = 0.0, qShunt = 3.0)
    sta = exportSCF(st_net; file = joinpath(d, "st_a.scf.json"))
    st_back = importSCF(sta)
    stb = exportSCF(st_back; file = joinpath(d, "st_b.scf.json"))
    @test read(stb, String) == read(sta, String)
    ctrl_shunt(n, bus) = n.shuntVec[only(c for c in collect_outer_controllers(n) if c isa Sparlectra.ShuntVoltageControl && c.bus == bus).shunt_idx]
    @test (ctrl_shunt(st_back, st_svc.bus).status, ctrl_shunt(st_back, st_svc.bus).estimate) == (0, false)
    @test (ctrl_shunt(st_back, "Waldsee_110").status, ctrl_shunt(st_back, "Waldsee_110").estimate) == (1, true)
    @test length(st_back.shuntVec) == length(st_net.shuntVec)
    # the entry key is for the shunt of a shunt voltage controller only
    st_root = Sparlectra.scf_json_parse(read(sta, String))
    st_bad = deepcopy(st_root)
    st_bad["sparlectra"]["components"]["controllers"][st_svc.name]["shunt_state"]["position"] = 1
    @test_throws ArgumentError Sparlectra.scf_to_net(st_bad)
    # state estimation: identical objective and identical state
    se_src = _scf_test_net()
    Sparlectra.readMeasurementTable!(se_src; file = joinpath(@__DIR__, "fixtures", "scf", "warmup_casePST.measurements.csv"), zero_injection = false)
    se_file = exportSCF(se_src; file = joinpath(d, "se.scf.json"), kw...)
    se_back = importSCF(se_file)
    expected_se = (r"topology precheck reported",)
    s1 = run_with_expected_warnings(() -> runse!(se_src), expected_se)
    s2 = run_with_expected_warnings(() -> runse!(se_back), expected_se)
    @test s1.objectiveJ == s2.objectiveJ
    @test s1.dof == s2.dof
    @test s1.iterations == s2.iterations
    @test s1.voltages == s2.voltages
  end)() end


  @testset "line shunt conductance without capacitance (g1)" begin (function ()
    # tan1 = g/b cannot spell a conductance when b == 0 (a CGMES gch with
    # no bch, say): the writer falls back to the direct g1 field, the
    # reader prefers it, and the strict-PGM writer strips it BY NAME
    gnet = Net(name = "pure_g", baseMVA = 100.0)
    addBus!(net = gnet, busName = "A", vn_kV = 110.0)
    addBus!(net = gnet, busName = "B", vn_kV = 110.0)
    addPIModelACLine!(net = gnet, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.05, b_pu = 0.0, g_pu = 3.0e-4, status = 1)
    addProsumer!(net = gnet, busName = "A", type = "ExternalNetworkInjection", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
    addProsumer!(net = gnet, busName = "B", type = "ENERGYCONSUMER", p = 20.0, q = 5.0)
    dg = mktempdir()
    fg = exportSCF(gnet; file = joinpath(dg, "pure_g.scf.json"))
    row = only(Sparlectra.scf_json_parse(read(fg, String))["data"]["line"])
    @test row["tan1"] == 0.0
    @test haskey(row, "g1")
    gback = importSCF(fg)
    gb = only(gback.branchVec)
    @test (gb.g_pu, gb.b_pu) == (3.0e-4, 0.0)
    # the write-read-write fixed point holds with the extension field
    fg2 = exportSCF(gback; file = joinpath(dg, "pure_g2.scf.json"))
    @test read(fg, String) == read(fg2, String)
    fstrict = @test_logs (:warn, r"line shunt conductance") match_mode = :any exportSCF(gnet; file = joinpath(dg, "pure_g.pgm.json"), strict_pgm = true)
    srow = only(Sparlectra.scf_json_parse(read(fstrict, String))["data"]["line"])
    @test !haskey(srow, "g1")
  end)() end

  @testset "reader validation: unknown keys and broken references" begin (function ()
    fixture = abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_casePST.scf.json"))
    base = Sparlectra.scf_json_parse(read(fixture, String))
    # unknown keys are hard errors, at the root and inside the namespace
    bad_root = deepcopy(base)
    bad_root["unexpected"] = 1
    @test_throws ArgumentError Sparlectra.scf_to_net(bad_root)
    bad_ns = deepcopy(base)
    bad_ns["sparlectra"]["mystery"] = Dict{String,Any}()
    @test_throws ArgumentError Sparlectra.scf_to_net(bad_ns)
    bad_comp = deepcopy(base)
    bad_comp["data"]["asym_line"] = Any[]
    @test_throws ArgumentError Sparlectra.scf_to_net(bad_comp)
    # a dangling reference is named, not silently dropped
    bad_ref = deepcopy(base)
    bad_ref["data"]["line"][1]["to_node"] = 99999
    @test_throws ArgumentError Sparlectra.scf_to_net(bad_ref)
    # duplicate ids across component types are rejected
    dup = deepcopy(base)
    dup["data"]["line"][1]["id"] = dup["data"]["node"][1]["id"]
    @test_throws ArgumentError Sparlectra.scf_to_net(dup)
    # batch datasets are not an input form
    batch = deepcopy(base)
    batch["is_batch"] = true
    @test_throws ArgumentError Sparlectra.scf_to_net(batch)
    # the JSON parser reports the position of a malformed file
    @test_throws ArgumentError Sparlectra.scf_json_parse("{\"a\": }")
    @test_throws ArgumentError Sparlectra.scf_json_parse("[1, 2]")
    # the case configuration is readable without building the network
    cfgkeys = scf_case_config(fixture)
    @test cfgkeys isa Dict{String,Any}
    # the revision decides whether this reader may read the file at all, and
    # a setpoint without the regulation flag is a contradiction the reader
    # refuses instead of promoting the machine (moved from test_legacy_scf.jl)
    dv = mktempdir()
    shipped_export = exportSCF(importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case5.scf.json"))); file = joinpath(dv, "a_sp_case5.json"))
    stale = Sparlectra.scf_json_parse(read(shipped_export, String))
    stale["sparlectra"]["format_version"] = "0.9"
    staleF = joinpath(dv, "stale.scf.json")
    write(staleF, Sparlectra.scf_json_string(stale))
    @test_throws ["format revision 0.9 found", Sparlectra.SCF_FORMAT_VERSION] importSCF(staleF)
    @test_throws r"re-export"i importSCF(staleF)
    contra = Sparlectra.scf_json_parse(read(shipped_export, String))
    target = first(k for (k, v) in contra["sparlectra"]["extra"] if v isa AbstractDict && haskey(v, "prosumption_type") && v["prosumption_class"] == "Consumption")
    contra["sparlectra"]["extra"][target]["vm_pu"] = 1.0
    contraF = joinpath(dv, "contra.scf.json")
    write(contraF, Sparlectra.scf_json_string(contra))
    @test_throws ["voltage setpoint", "regulated"] importSCF(contraF)
    # revision 1.3 stays readable: a file Sparlectra 1.4.1 wrote (the
    # external grid a sym_gen, prosumption_type "Load" and "Generator") reads
    # without a warning, builds the same net and power flow as the shipped
    # revision 1.4 file of the case (external grid a source) and is written
    # back unchanged, without a layout again as 1.3
    rev13F = joinpath(@__DIR__, "fixtures", "scf", "sp_case5_rev13.scf.json")
    @test occursin("\"format_version\": \"1.3\"", read(rev13F, String))
    rev13 = @test_logs min_level = Logging.Warn importSCF(rev13F)
    shipped5 = importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case5.scf.json")))
    @test (length(rev13.nodeVec), length(rev13.branchVec), length(rev13.prosumpsVec)) == (5, 5, 4)
    @test (length(rev13.nodeVec), length(rev13.branchVec), length(rev13.prosumpsVec)) == (length(shipped5.nodeVec), length(shipped5.branchVec), length(shipped5.prosumpsVec))
    @test runpf!(rev13, 50, 1e-10, 0)[2] == 0 && runpf!(shipped5, 50, 1e-10, 0)[2] == 0
    @test all(isapprox(a._vm_pu, b._vm_pu; atol = 1e-10) && isapprox(a._va_deg, b._va_deg; atol = 1e-8) for (a, b) in zip(rev13.nodeVec, shipped5.nodeVec))
    back13 = read(exportSCF(importSCF(rev13F); file = joinpath(dv, "rev13_back.scf.json")), String)
    created = Sparlectra.scf_json_parse(back13)["sparlectra"]["meta"]["created_by"]
    @test back13 == replace(read(rev13F, String), "\"created_by\": \"Sparlectra 1.4.1\"" => "\"created_by\": \"$(created)\"")
    # a non-finite number never reaches the file as null: it is either
    # encoded or refused by name
    @test Sparlectra.scf_infinity_sentinel(Inf) == "inf"
    @test Sparlectra.scf_infinity_sentinel(-Inf) == "-inf"
    @test Sparlectra.scf_infinity_sentinel(2.5) == 2.5
    @test Sparlectra.scf_number_or_sentinel("inf", "x") == Inf
    @test_throws ArgumentError Sparlectra.scf_infinity_sentinel(NaN)
    @test_throws ArgumentError Sparlectra.scf_json_string(Dict{String,Any}("data" => Dict{String,Any}("bad" => Inf)))
  end)() end


  # DynamicData on the machines (#506): defaults and rules of the record,
  # and the block extra.<machine>.dynamics of revision 1.3. A machine with
  # every field, one with a subset and one without go through write and read
  # bit for bit; a case without the block writes none, and the same case as
  # a revision 1.2 file reads to the same network
  @testset "dynamic unit data and the SCF dynamics block" begin (function ()
    @test DynamicData().unit_type == GridFollowingUnit
    @test DynamicData(inertia_s = 4).unit_type == SynchronousUnit
    local dflt = DynamicData()
    @test (dflt.inertia_s, dflt.damping_pu, dflt.rating_mva, dflt.droop_pu, dflt.deadband_hz, dflt.primary_reserve_mw, dflt.governor_time_s, dflt.agc_participation, dflt.secondary_reserve_mw, dflt.virtual_inertia_s, dflt.black_start, dflt.min_stable_mw) == (nothing, 0.0, nothing, nothing, 0.0, 0.0, nothing, 0.0, 0.0, nothing, false, nothing)
    @test DynamicData(damping_pu = -0.0).damping_pu === 0.0
    # each rule fails with a DynamicDataError naming the field
    for (field, value) in ((:inertia_s, -1.0), (:virtual_inertia_s, -0.5), (:governor_time_s, -0.1), (:primary_reserve_mw, -1.0), (:secondary_reserve_mw, -2.0), (:deadband_hz, -0.01),
                           (:droop_pu, 0.0), (:droop_pu, -0.05), (:rating_mva, 0.0), (:agc_participation, 1.5), (:agc_participation, -0.1), (:damping_pu, NaN), (:min_stable_mw, Inf))
      local kw = NamedTuple{(field,)}((value,))
      @test_throws DynamicDataError DynamicData(; kw...)
      @test_throws Regex("^DynamicDataError: $(field) = ") DynamicData(; kw...)
    end

    local d = mktempdir()
    # the shipped case written once without start state, so the network
    # read back from it is the reference of every comparison below
    local plain = exportSCF(importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json"))); file = joinpath(d, "plain.scf.json"))
    # a case without dynamic data writes no block
    @test !occursin("\"dynamics\"", read(plain, String))
    local net = importSCF(plain)
    local gens = [ps for ps in net.prosumpsVec if Sparlectra.isGenerator(ps)]
    @test length(gens) >= 3
    # 0.1 + 0.2 and 1/23 have no short decimal form: they test bit identity
    local full = DynamicData(inertia_s = 0.1 + 0.2, damping_pu = 0.7, rating_mva = 247.5, droop_pu = 0.045, deadband_hz = 0.01, primary_reserve_mw = 12.5, governor_time_s = 0.35,
                             agc_participation = 0.2, secondary_reserve_mw = 30.0, unit_type = GridFormingUnit, virtual_inertia_s = 2.1, black_start = true, min_stable_mw = 40.0)
    local part = DynamicData(inertia_s = 4.25, droop_pu = 1 / 23)
    gens[1].dynamics = full
    gens[2].dynamics = part
    # machines are told apart by their source id (several share a name)
    local id(ps) = ps.comp.cID
    local f = exportSCF(net; file = joinpath(d, "dyn.scf.json"))
    local doc = Sparlectra.scf_json_parse(read(f, String))
    @test doc["sparlectra"]["format_version"] == "1.4"
    local blocks = Dict(e["external_id"] => e["dynamics"] for e in values(doc["sparlectra"]["extra"]) if e isa AbstractDict && haskey(e, "dynamics"))
    @test sort(collect(keys(blocks))) == sort([id(gens[1]), id(gens[2])])
    @test sort(collect(keys(blocks[id(gens[1])]))) == sort(String.(collect(fieldnames(DynamicData))))
    @test sort(collect(keys(blocks[id(gens[2])]))) == ["agc_participation", "black_start", "damping_pu", "deadband_hz", "droop_pu", "inertia_s", "primary_reserve_mw", "secondary_reserve_mw", "unit_type"]
    @test (blocks[id(gens[1])]["unit_type"], blocks[id(gens[2])]["unit_type"]) == ("grid_forming", "synchronous")
    local back = importSCF(f)
    local by_id = Dict(id(ps) => ps for ps in back.prosumpsVec)
    @test length(by_id) == length(back.prosumpsVec)
    # === compares every field bit for bit
    @test by_id[id(gens[1])].dynamics === full
    @test by_id[id(gens[2])].dynamics === part
    @test by_id[id(gens[3])].dynamics === nothing
    @test count(ps -> ps.dynamics !== nothing, back.prosumpsVec) == 2
    @test isempty(scf_roundtrip_field_diffs(net, back))
    @test read(exportSCF(back; file = joinpath(d, "dyn_again.scf.json")), String) == read(f, String)
    # the round-trip comparison sees the field: a lost block is a difference
    local lost = importSCF(plain)
    @test any(m -> startswith(m, "prosumer.dynamics"), scf_roundtrip_field_diffs(net, lost))
    # a broken block is named: unknown key, a value against the rules, an
    # unknown unit type, a flag that is no Bool, a number given as text
    local gid = only(k for (k, e) in doc["sparlectra"]["extra"] if e isa AbstractDict && get(e, "external_id", "") == id(gens[2]))
    for (key, value, msg) in (("inertia", 4.0, "unknown key \"inertia\""), ("inertia_s", -1.0, "inertia_s = -1.0 must be >= 0"),
                              ("unit_type", "synchron", "unit_type must be"), ("black_start", 1, "black_start"), ("droop_pu", "0.05", "droop_pu"))
      local bad = deepcopy(doc)
      bad["sparlectra"]["extra"][gid]["dynamics"][key] = value
      @test_throws ArgumentError Sparlectra.scf_to_net(bad)
      @test_throws msg Sparlectra.scf_to_net(bad)
    end
  end)() end

  @testset "power-grid-model interoperability" begin (function ()
    # A PGM `source` is the reference by definition: its u_ref is the slack
    # voltage whether or not a hand-written sparlectra block marks the
    # machine `regulated`. Found on a delivered file: a
    # hand-written feeder with u_ref 1.02 and an extra entry without the
    # flag solved with the slack at 1.0 pu, every other bus 0.02 pu low,
    # while the plain PGM twin of the same network solved at 1.02.
    let hand = mktempdir()
      text = """
{"version": "1.0", "type": "input", "is_batch": false, "attributes": {},
 "data": {
  "node": [{"id": 1, "u_rated": 110000.0}, {"id": 2, "u_rated": 110000.0}],
  "line": [{"id": 3, "from_node": 1, "to_node": 2, "from_status": 1, "to_status": 1, "r1": 1.21, "x1": 9.68, "c1": 0.0, "tan1": 0.0}],
  "source": [{"id": 4, "node": 1, "status": 1, "u_ref": 1.02, "u_ref_angle": 0.0}],
  "sym_load": [{"id": 5, "node": 2, "status": 1, "type": 0, "p_specified": 20000000.0, "q_specified": 5000000.0}]
 },
 "sparlectra": {"format_version": "1.0", "meta": {"case_name": "hand", "s_base": 100000000.0, "f_nom": 50.0, "intended_calculations": ["power_flow"]},
  "roles": {"slack": {"mode": "single", "nodes": [1]}},
  "extra": {"1": {"name": "B1"}, "2": {"name": "B2"}, "4": {"name": "Grid", "reference_pri": true}}}
}
"""
      hf = joinpath(hand, "hand.scf.json")
      write(hf, text)
      hnet = importSCF(hf)
      # the setpoint reaches the node when the bus types are resolved for
      # the solve; what the reader must get right is the machine itself
      hsrc = only(filter(p -> p.referencePri !== nothing, hnet.prosumpsVec))
      @test hsrc.vm_pu == 1.02 && hsrc.isRegulated
      runpf!(hnet, 30, 1e-10, 0)
      @test getNodeVm(hnet.nodeVec[1]) == 1.02
      # the same network without the sparlectra block is a plain PGM file and
      # has always solved at u_ref; both must agree
      plain = replace(text, r",\s*\"sparlectra\": \{.*\}\}\s*\}\s*$"s => "}")
      pf = joinpath(hand, "plain.json")
      write(pf, plain)
      pnet = importSCF(pf)
      runpf!(pnet, 30, 1e-10, 0)
      @test abs(getNodeVm(pnet.nodeVec[2]) - getNodeVm(hnet.nodeVec[2])) < 1e-12
    end
    # A file written by PGM itself: no namespaced block at all, `source`
    # instead of a slack flag, and a generic_branch (the component PGM users
    # have the fewest examples for).
    file = abspath(joinpath(dirname(@__DIR__), "data", "scf", "pgm_interop.json"))
    root = Sparlectra.scf_json_parse(read(file, String))
    @test !haskey(root, "sparlectra")
    net = importSCF(file)
    @test length(net.nodeVec) == 3
    # PGM has no slack flag: an in-service source IS the reference
    @test net.slackVec == [1]
    @test getNodeType(net.nodeVec[1]) === Sparlectra.Slack
    trafo = net.branchVec[2]
    @test trafo.ratio == 1.025                       # k is the from-side ratio
    @test isapprox(trafo.x_pu, 0.11 / (10.5e3^2 / 100.0e6); rtol = 1e-15)   # to-side referenced
    it, _ = runpf!(net, 40, 1e-12, 0)
    @test it <= 10
    # independent model of the same network: ideal ratio k on the from side,
    # impedance on the to side, constant-power load. No Sparlectra internals.
    zl = (15.0 + 45.0im) / (150.0e3^2 / 100.0e6)
    zt = (0.0 + 0.11im) / (10.5e3^2 / 100.0e6)
    k = 1.025
    s_load = (5.0 + 1.0im) / 100.0
    v3 = 1.0 + 0.0im
    v2 = 1.0 + 0.0im
    for _ in 1:5000
      il = conj(s_load / v3)
      v2 = 1.0 - zl * (il / k)
      v3 = v2 / k - zt * il
    end
    @test isapprox(getNodeVm(net.nodeVec[2]), abs(v2); atol = 1e-12)
    @test isapprox(getNodeVm(net.nodeVec[3]), abs(v3); atol = 1e-12)
    @test isapprox(net.nodeVec[3]._va_deg, rad2deg(angle(v3)); atol = 1e-10)
    # PGM's `source` IS Sparlectra's external network injection: the case
    # must come back as the same model, not as a generator (which is what
    # made the exported file a DIFFERENT network than the one read in)
    @test net.prosumpsVec[1].comp.cTyp === Sparlectra.ExternalNetworkInjection
    d0 = mktempdir()
    re = Sparlectra.scf_json_parse(read(exportSCF(net; file = joinpath(d0, "src.scf.json")), String))
    @test haskey(re["data"], "source") && length(re["data"]["source"]) == 1
    @test !haskey(re["data"], "sym_gen")
    @test re["data"]["source"][1]["u_ref"] == 1.0
    # a source we WRITE is complete in the same sense: sk and rx_ratio
    @test re["data"]["source"][1]["sk"] == 2.0e9
    @test re["data"]["source"][1]["rx_ratio"] == 0.1
    # A complete PGM source states its short-circuit power and R/X ratio:
    # PGM models it as a voltage source BEHIND that impedance, so the
    # numbers belong to the model. They arrive as declared case data.
    feeder = only(net.sc_sources.external_network_injections)
    @test String(feeder.bus) == Sparlectra._scf_bus_name(net, 1)
    @test isapprox(sqrt(3.0) * 150.0 * feeder.maxInitialSymShCCurrent_A / 1000.0, 2000.0; rtol = 1e-9)
    @test feeder.maxR1ToX1Ratio == 0.1
    @test Sparlectra._declared_slack_feeder(net, net.sc_sources).sk_MVA ≈ 2000.0
    # ... so the case is short-circuit ready as it stands
    sc = runShortCircuit!(importSCF(file); case = :max)
    @test count(r -> r.status === :ok, sc.rows) == 3
    # ... and power_flow.external_grid computes with the FILE's numbers
    cfg_eg = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true,
      overrides = Dict{String,Any}("power_flow" => Dict{String,Any}("external_grid" => Dict{String,Any}("enabled" => true, "source" => "auto"))))
    nonideal = importSCF(file)
    note = Sparlectra._apply_external_grid_config!(nonideal, cfg_eg.powerflow; declared = Sparlectra._declared_slack_feeder(nonideal, nonideal.sc_sources))
    @test occursin("declared by the case data", note)
    @test occursin("2000.0 MVA", note)
    runpf!(nonideal, 40, 1e-12, 0)
    # the same independent model, now with the source impedance in front
    zs = 100.0 / 2000.0
    xs = zs / sqrt(1.0 + 0.1^2)
    rs = 0.1 * xs
    w3 = 1.0 + 0.0im
    w1 = 1.0 + 0.0im
    for _ in 1:5000
      il = conj(s_load / w3)
      w1 = 1.0 - (rs + xs * im) * (il / k)
      w3 = (w1 - zl * (il / k)) / k - zt * il
    end
    @test isapprox(getNodeVm(nonideal.nodeVec[1]), abs(w1); atol = 1e-10)
    @test isapprox(getNodeVm(nonideal.nodeVec[3]), abs(w3); atol = 1e-10)
    # the ideal reading (the default) is the one WITHOUT that impedance
    @test getNodeVm(net.nodeVec[1]) == 1.0

    # exporting it adds the namespaced block; the result still solves the same
    d = mktempdir()
    again = importSCF(exportSCF(net; file = joinpath(d, "pgm_again.scf.json"), source_format = "pgm"))
    it2, _ = runpf!(again, 40, 1e-12, 0)
    @test it2 == it
    @test isapprox(getNodeVm(again.nodeVec[3]), getNodeVm(net.nodeVec[3]); atol = 1e-12)

    # PGM's own JSON stores enums as integers (MeasuredTerminalType node = 9,
    # FaultType three_phase = 0); the reader aborted with a MethodError on
    # String(::Int). The integer form must read as the same case as the name.
    case14 = Sparlectra.scf_json_parse(read(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json"), String))
    terminals = Sparlectra._SCF_PGM_ENUMS["measured_terminal_type"]
    as_int = deepcopy(case14)
    for s in as_int["data"]["sym_power_sensor"]
      s["measured_terminal_type"] = findfirst(==(s["measured_terminal_type"]), terminals) - 1
    end
    as_int["data"]["fault"][1]["fault_type"] = 0
    mkey(m) = (m.typ, m.value, m.sigma, m.busIdx, m.branchIdx, m.direction, m.id)
    @test map(mkey, Sparlectra.scf_to_net(as_int).measurements) == map(mkey, Sparlectra.scf_to_net(case14).measurements)
    # a value outside the enum is refused with the field name
    off = deepcopy(case14)
    off["data"]["sym_power_sensor"][1]["measured_terminal_type"] = 42
    @test_throws ArgumentError Sparlectra.scf_to_net(off)
    @test_throws r"measured_terminal_type.*got 42" Sparlectra.scf_to_net(off)
  end)() end

  @testset "strict PGM writer mode" begin (function ()
    net = _scf_test_net()
    d = mktempdir()
    it0, _ = runpf!(net, 30, 1e-10, 0)
    strict = @test_logs (:warn,) match_mode = :any exportSCF(net; file = joinpath(d, "strict.json"), strict_pgm = true)
    root = Sparlectra.scf_json_parse(read(strict, String))
    # the plain dataset: no namespaced block at all
    @test !haskey(root, "sparlectra")
    @test sort(collect(keys(root))) == ["attributes", "data", "is_batch", "type", "version"]
    # PGM knows no slack flag, so a slack generator becomes a source, and
    # its sym_gen/voltage_regulator rows are gone (or the node would inject twice)
    @test haskey(root["data"], "source") && !isempty(root["data"]["source"])
    src_nodes = Set(Int(r["node"]) for r in root["data"]["source"])
    @test all(!(Int(r["node"]) in src_nodes) for r in get(root["data"], "sym_gen", []))
    # ... and the file still solves, to the same voltages
    back = importSCF(strict)
    it, _ = runpf!(back, 30, 1e-10, 0)
    @test it == it0
    @test maximum(abs(getNodeVm(net.nodeVec[i]) - getNodeVm(back.nodeVec[i])) for i in eachindex(net.nodeVec)) < 1e-12
    # the full form is unaffected and still carries everything
    full = Sparlectra.scf_json_parse(read(exportSCF(net; file = joinpath(d, "full.scf.json")), String))
    @test haskey(full, "sparlectra") && haskey(full["sparlectra"], "extra")
    @test filesize(joinpath(d, "strict.json")) < filesize(joinpath(d, "full.scf.json"))

    # a voltage-dependent controller has no PGM counterpart; the strict
    # writer names it among what the plain dataset does not carry
    qnet = importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14_qu.scf.json")))
    @test any(has_qu_controller, qnet.prosumpsVec)
    @test_logs (:warn, r"voltage-dependent Q\(U\)/P\(U\) control") match_mode = :any exportSCF(qnet; file = joinpath(d, "strict_qu.json"), strict_pgm = true)

    # an unregulated external network injection (a CGMES boundary or area
    # equivalent, built the way the CGMES importer builds it) is a PQ
    # injection, not a voltage source: the full file keeps it unregulated
    # and the solution unchanged, the strict file has one source only.
    # Before 0.31.3 both wrote it as a PGM source: it came back regulated
    # at 1.0 pu (CGMES MiniGrid: 0.039 pu off), and a strict file had one
    # reference per injection
    eni = Net(name = "scf_unregulated_eni", baseMVA = 100.0)
    addBus!(net = eni, busName = "A", vn_kV = 110.0)
    addBus!(net = eni, busName = "B", vn_kV = 110.0)
    addPIModelACLine!(net = eni, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
    addProsumer!(net = eni, busName = "A", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "A")
    addProsumer!(net = eni, busName = "B", type = "EXTERNALNETWORKINJECTION", p = -5.0, q = -1.0, isRegulated = false)
    eni.prosumpsVec[end].comp.cTyp = Sparlectra.ExternalNetworkInjection
    addProsumer!(net = eni, busName = "B", type = "ENERGYCONSUMER", p = 20.0, q = 4.0)
    runpf!(eni, 30, 1e-10, 0)
    vm_b = getNodeVm(eni.nodeVec[2])
    back_eni = importSCF(exportSCF(eni; file = joinpath(d, "eni.scf.json")))
    kept = only(ps for ps in back_eni.prosumpsVec if Int(ps.comp.cFrom_bus) == 2 && ps.comp.cTyp == Sparlectra.ExternalNetworkInjection)
    @test kept.isRegulated === false
    runpf!(back_eni, 30, 1e-10, 0)
    @test abs(getNodeVm(back_eni.nodeVec[2]) - vm_b) < 1e-12
    strict_eni_file = @test_logs (:warn,) match_mode = :any exportSCF(eni; file = joinpath(d, "eni.pgm.json"), strict_pgm = true)
    strict_eni = Sparlectra.scf_json_parse(read(strict_eni_file, String))
    @test length(strict_eni["data"]["source"]) == 1

    # a regulated external network injection without the reference next to
    # a slack generator in the same island (the CGMES pattern): the reader
    # takes every source of a strict file as a reference, so the injection
    # goes out as a regulated sym_gen and the slack generator as the one
    # source, with its own setpoint and angle. 1.1.0 wrote two sources (the
    # file failed with two angle references in one island) and gave the
    # converted slack u_ref = 1.0 instead of its 1.02.
    two = Net(name = "scf_eni_and_slack_gen", baseMVA = 100.0)
    for b in ("A", "B", "C")
      addBus!(net = two, busName = b, vn_kV = 110.0)
    end
    addPIModelACLine!(net = two, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = two, fromBus = "B", toBus = "C", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
    addProsumer!(net = two, busName = "A", type = "SYNCHRONOUSMACHINE", p = 10.0, vm_pu = 1.02, va_deg = 0.0, referencePri = "A")
    addProsumer!(net = two, busName = "C", type = "EXTERNALNETWORKINJECTION", p = 15.0, q = 0.0, vm_pu = 1.01, isRegulated = true)
    two.prosumpsVec[end].comp.cTyp = Sparlectra.ExternalNetworkInjection
    addProsumer!(net = two, busName = "B", type = "ENERGYCONSUMER", p = 30.0, q = 8.0)
    _, erg_two = runpf!(two, 30, 1e-10, 0)
    @test erg_two == 0
    strict_two_file = @test_logs (:warn, r"1 external network injection\(s\) without the reference written as regulated PGM generators") match_mode = :any exportSCF(two; file = joinpath(d, "two.pgm.json"), strict_pgm = true)
    strict_two = Sparlectra.scf_json_parse(read(strict_two_file, String))
    src_two = only(strict_two["data"]["source"])
    @test (src_two["u_ref"], src_two["u_ref_angle"]) == (1.02, 0.0)
    @test only(strict_two["data"]["voltage_regulator"])["u_ref"] == 1.01
    @test Int(only(strict_two["data"]["sym_gen"])["node"]) != Int(src_two["node"])
    back_two = importSCF(strict_two_file)
    _, erg_back = runpf!(back_two, 30, 1e-10, 0)
    @test erg_back == 0
    @test maximum(abs(getNodeVm(two.nodeVec[i]) - getNodeVm(back_two.nodeVec[i])) for i in eachindex(two.nodeVec)) < 1e-12
    @test maximum(abs(two.nodeVec[i]._va_deg - back_two.nodeVec[i]._va_deg) for i in eachindex(two.nodeVec)) < 1e-10
  end)() end

  @testset "three-winding transformer from a nameplate" begin (function ()
    # the convenience form: one block in CGMES PowerTransformerEnd terms
    # instead of three generic_branch legs plus a star node
    d = mktempdir()
    plate = Dict{String,Any}("ends" => Any[
      Dict{String,Any}("role" => "hv", "rated_u" => 220000.0, "rated_s" => 1.0e8, "r" => 0.6, "x" => 30.0, "b" => 0.0),
      Dict{String,Any}("role" => "mv", "rated_u" => 110000.0, "rated_s" => 1.0e8, "r" => 0.4, "x" => 15.0, "b" => 0.0),
      Dict{String,Any}("role" => "lv", "rated_u" => 10500.0, "rated_s" => 4.0e7, "r" => 0.2, "x" => 8.0, "b" => 0.0),
    ])
    root = Dict{String,Any}(
      "version" => Sparlectra.SCF_PGM_VERSION, "type" => "input", "is_batch" => false, "attributes" => Dict{String,Any}(),
      "data" => Dict{String,Any}(
        "node" => Any[Dict{String,Any}("id" => 1, "u_rated" => 220000.0), Dict{String,Any}("id" => 2, "u_rated" => 110000.0), Dict{String,Any}("id" => 3, "u_rated" => 10500.0)],
        "source" => Any[Dict{String,Any}("id" => 4, "node" => 1, "status" => 1, "u_ref" => 1.0)],
        "sym_load" => Any[Dict{String,Any}("id" => 5, "node" => 2, "status" => 1, "type" => 0, "p_specified" => 3.0e7, "q_specified" => 8.0e6)],
      ),
      "sparlectra" => Dict{String,Any}(
        "format_version" => Sparlectra.SCF_FORMAT_VERSION,
        "meta" => Dict{String,Any}("case_name" => "t3w", "s_base" => 1.0e8, "f_nom" => 50.0),
        "transformer_types" => Dict{String,Any}("cgmes_220_110_10" => plate),
        "components" => Dict{String,Any}("transformer3w" => Any[Dict{String,Any}("id" => 7, "type" => "cgmes_220_110_10",
          "nodes" => Any[Dict{String,Any}("role" => "hv", "node" => 1), Dict{String,Any}("role" => "mv", "node" => 2), Dict{String,Any}("role" => "lv", "node" => 3)])]),
        "extra" => Dict{String,Any}("1" => Dict{String,Any}("name" => "HV", "bus_index" => 1), "2" => Dict{String,Any}("name" => "MV", "bus_index" => 2),
          "3" => Dict{String,Any}("name" => "LV", "bus_index" => 3), "4" => Dict{String,Any}("name" => "Feeder", "element_index" => 1, "prosumption_type" => "ExternalNetworkInjection"),
          "5" => Dict{String,Any}("name" => "LoadMV", "element_index" => 2, "prosumption_type" => "EnergyConsumer")),
        "roles" => Dict{String,Any}("slack" => Dict{String,Any}("nodes" => Any[1])),
      ),
    )
    file = joinpath(d, "t3w.json")
    write(file, Sparlectra.scf_json_string(root))
    net = importSCF(file)
    # the star equivalent: an auxiliary node plus three legs, built through
    # the SAME constructor a hand-written network would use
    @test length(net.nodeVec) == 4
    @test length(net.branchVec) == 3
    it, _ = runpf!(net, 40, 1e-10, 0)
    @test it <= 10
    # an export writes the explicit legs again (the nameplate is an INPUT
    # shorthand, not a second representation), and that file runs the same
    again = importSCF(exportSCF(net; file = joinpath(d, "t3w_out.scf.json")))
    it2, _ = runpf!(again, 40, 1e-10, 0)
    @test it2 == it
    @test maximum(abs(getNodeVm(net.nodeVec[i]) - getNodeVm(again.nodeVec[i])) for i in eachindex(net.nodeVec)) == 0.0
    # the two forms are exclusive, and a broken nameplate fails on load
    bad = deepcopy(root)
    bad["sparlectra"]["components"]["transformer3w"][1]["ends"] = Any[]
    @test_throws ArgumentError Sparlectra.scf_to_net(bad)
    unknown = deepcopy(root)
    unknown["sparlectra"]["components"]["transformer3w"][1]["type"] = "does_not_exist"
    @test_throws ArgumentError Sparlectra.scf_to_net(unknown)
    missing_role = deepcopy(root)
    missing_role["sparlectra"]["transformer_types"]["cgmes_220_110_10"]["ends"][3]["role"] = "hv"
    @test_throws ArgumentError Sparlectra.scf_to_net(missing_role)
  end)() end

  @testset "shunt state and PGM fault rows" begin (function ()
    d = mktempdir()
    # suite migration: the shipped sp_case14 carries a shunt too, so the
    # shunt-state export runs off the bundle without any download
    net = Sparlectra.importSCF(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json"))
    net.shuntVec[1].status = 0
    setShuntEstimation!(net; busName = Sparlectra._scf_bus_name(net, net.shuntVec[1].busIdx), enabled = true)
    ids = Sparlectra.scf_id_map(net)
    sc = Dict{String,Any}("case" => "max", "sweep" => "explicit", "buses" => Any[ids.node[2]])
    f = exportSCF(net; file = joinpath(d, "state.scf.json"), short_circuit = sc)
    root = Sparlectra.scf_json_parse(read(f, String))
    # what PGM's g1/b1 cannot say travels in the namespaced block, and only
    # for shunts that deviate from the defaults
    state = root["sparlectra"]["components"]["shunt_state"]
    @test length(state) == 1
    @test state[1]["status"] == 0 && state[1]["estimate"] == true
    # the bus selection also exists in PGM's own vocabulary
    fault = root["data"]["fault"]
    @test length(fault) == 1
    @test fault[1]["fault_type"] == "three_phase" && fault[1]["r_f"] == 0.0
    @test fault[1]["fault_object"] == ids.node[2]
    @test scf_fault_nodes(f) == [ids.node[2]]
    back = importSCF(f)
    @test back.shuntVec[1].status == 0
    @test back.shuntVec[1].estimate
    @test read(f, String) == read(exportSCF(back; file = joinpath(d, "state2.scf.json"), short_circuit = sc), String)
    # an unbalanced or non-bolted fault is refused rather than ignored
    bad = deepcopy(root)
    bad["data"]["fault"][1]["fault_type"] = "single_phase_to_ground"
    @test_throws ArgumentError Sparlectra.scf_to_net(bad)
    bad2 = deepcopy(root)
    bad2["data"]["fault"][1]["x_f"] = 0.5
    @test_throws ArgumentError Sparlectra.scf_to_net(bad2)
  end)() end


  @testset "study definitions are carried and validated" begin (function ()
    net = _scf_test_net()
    d = mktempdir()
    sc = Dict{String,Any}("case" => "max", "sweep" => "all_buses")
    f = exportSCF(net; file = joinpath(d, "study.scf.json"), short_circuit = sc)
    studies = scf_case_studies(f)
    @test studies.short_circuit["case"] == "max"
    # a case without study blocks reports empty, never a guessed default
    plain = scf_case_studies(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_casePST.scf.json")))
    @test isempty(plain.short_circuit)
    # broken study definitions fail on load, not at the start of a sweep
    root = Sparlectra.scf_json_parse(read(f, String))
    bad_case = deepcopy(root)
    bad_case["sparlectra"]["short_circuit"]["case"] = "bogus"
    @test_throws ArgumentError Sparlectra.scf_to_net(bad_case)
    bad_cf = deepcopy(root)
    bad_cf["sparlectra"]["short_circuit"]["c_factor"] = 3.0
    @test_throws ArgumentError Sparlectra.scf_to_net(bad_cf)
  end)() end

  @testset "tap positions of a case file (model.tap_positions)" begin (function ()
    file(name) = abspath(joinpath(dirname(@__DIR__), "data", "scf", name))
    fpst, f60 = file("sp_casePST.scf.json"), file("sp_case60.scf.json")
    config(f, positions) = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, f, Dict{String,Any}("model.tap_positions" => positions)).config
    imported(f, positions) = redirect_stdout(() -> Sparlectra.import_case(f, config(f, positions)), devnull)
    function solved(f, positions)
      i = imported(f, positions)
      redirect_stdout(() -> run_sparlectra(net = i.net, config = i.config), devnull)
      return i.net
    end
    state(net) = [(n._vm_pu, n._va_deg) for n in net.nodeVec]

    # the phase shifter of sp_casePST: additional voltage of 0.01 per step at
    # 90 degrees behind a fixed -5.729578 degrees, so step n gives
    # t = cis(-5.729578 deg) / (1 + 0.01 n j)
    for n in (-10, 0, 3)
      br = solved(fpst, ["17.phase=$(n)"]).branchVec[8]
      @test br.phase_shift_deg ≈ -5.729578 - atand(0.01 * n) atol = 1e-10
      @test br.tap_ratio ≈ 1 / hypot(1, 0.01 * n) atol = 1e-12
    end
    # the same result as a file that states the step
    mktempdir() do dir
      case = read_scf_json(fpst)
      row = only(r for r in case.sparlectra.components.tap_changer if r.branch == 17)
      only(row.controllers).pos = 3
      stated = joinpath(dir, "sp_casePST.scf.json")
      write_scf_json(case, stated)
      held, read_back = state(solved(fpst, ["17.phase=3"])), state(solved(stated, String[]))
      @test all(isapprox(a[k], b[k]; atol = 1e-10) for (a, b) in zip(held, read_back) for k in 1:2)
    end

    # sp_case60: 132 regulates its active power, 133 voltage and power. The
    # changer set by hand stays, the other one keeps its controller.
    br(net, id) = net.branchVec[id - 60]
    net = solved(f60, ["132.phase=4", "133.ratio=2"])
    @test br(net, 132).phase_shift_deg == 4.0
    @test br(net, 133).tap_ratio ≈ 1 / (1 + 2 * 0.0125)
    @test [(c.enabled, c.mode, c.control_phase) for c in Sparlectra.tap_controllers(net)] == [(false, :branch_active_power, false), (true, :branch_active_power, true)]
    @test br(solved(f60, String[]), 132).phase_shift_deg != 4.0

    # what a page needs to offer the steps
    pst = only(tap_changer_positions(imported(fpst, String[]).net, 8; id = "17"))
    @test (pst.name, pst.role, pst.low, pst.high, pst.step) == ("17.phase", :phase, -10, 10, 0.0)
    @test last(pst.effect)[2] ≈ -5.729578 - atand(0.1)
    @test isempty(tap_changer_positions(imported(fpst, String[]).net, 1; id = "10"))

    # a name or step the case does not have is refused, never dropped
    for bad in ("17.ratio=1", "17=1", "999999.phase=1", "17.phase=11")
      @test_throws ArgumentError imported(fpst, [bad])
    end
    for bad in (["17.phase=1.5"], ["17.phase"], ["17.phase=1", "17.phase=2"])
      @test_throws Sparlectra.ConfigResolveError config(fpst, bad)
    end
  end)() end

  @testset "loads and infeeds of a case file (model.unit_setpoints)" begin (function ()
    f14 = abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json"))
    config(entries) = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, f14, Dict{String,Any}("model.unit_setpoints" => entries)).config
    imported(entries; f = f14) = redirect_stdout(() -> Sparlectra.import_case(f, config(entries)), devnull)
    function solved(entries; f = f14)
      i = imported(entries; f)
      _, erg = redirect_stdout(() -> runpf!(i.net, 30, 1e-10), devnull)
      @test erg == 0
      return i.net
    end
    state(net) = [(n._vm_pu, n._va_deg) for n in net.nodeVec]
    close(a, b) = all(isapprox(x[k], y[k]; atol = 1e-9) for (x, y) in zip(state(a), state(b)) for k in 1:2)

    # load 36 at bus 10, machine 41 regulating bus 4, slack 32 at bus 1
    entries = ["36.p=9.5", "36.q=-1", "41.p=22", "41.vm=1.015", "32.vm=1.03"]
    net = solved(entries)
    @test (net.nodeVec[4]._vm_pu, net.nodeVec[1]._vm_pu) == (1.015, 1.03)
    @test (net.nodeVec[10]._pƩLoad, net.nodeVec[10]._qƩLoad) == (9.5, -1.0)
    # the same result as a file that states the values
    mktempdir() do dir
      case = read_scf_json(f14)
      row(rows, id) = only(r for r in rows if r.id == id)
      row(case.data.sym_load, 36).p_specified = 9.5e6
      row(case.data.sym_load, 36).q_specified = -1.0e6
      row(case.data.sym_gen, 41).p_specified = 22.0e6
      only(r for r in case.data.voltage_regulator if r.regulated_object == 41).u_ref = 1.015
      row(case.data.source, 32).u_ref = 1.03
      stated = joinpath(dir, "sp_case14.scf.json")
      write_scf_json(case, stated)
      @test close(net, solved(String[]; f = stated))
    end
    @test !close(net, solved(String[]))

    # what a page offers: the slack its voltage, a regulating machine P and
    # the voltage, a load P and Q
    base = imported(String[]).net
    unit(id) = only(it.index for it in base.layout.diagrams[1].items if it.kind === :unit && it.mrid == id)
    @test values(unit_setpoints(base, unit("32"))) == (nothing, nothing, 1.02, nothing, nothing)
    @test values(unit_setpoints(base, unit("41"))) == (30.0, nothing, 1.01, -25.0, 25.0)
    @test values(unit_setpoints(base, unit("36"))) == (6.0, 2.0, nothing, nothing, nothing)

    # a unit or value the run would not read is refused, never dropped
    for bad in ("999.p=1", "32.p=5", "41.q=3", "36.vm=1.0", "36.qmax=5", "41.qmin=30")
      @test_throws ArgumentError imported([bad])
    end
    for bad in (["36.p"], ["36.p=x"], ["36.p=NaN"], ["41.vm=110"], ["36.p=1", "36.p=2"])
      @test_throws Sparlectra.ConfigResolveError config(bad)
    end
  end)() end

  @testset "Q limits and branch parameters of a case file (model.branch_parameters)" begin (function ()
    file(name) = abspath(joinpath(dirname(@__DIR__), "data", "scf", name))
    config(f, over) = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, f, Dict{String,Any}(over)).config
    imported(f, over...) = redirect_stdout(() -> Sparlectra.import_case(f, config(f, over)), devnull)
    function solved(f, over...)
      i = imported(f, over...)
      redirect_stdout(() -> run_sparlectra(net = i.net, config = i.config), devnull)
      return i.net
    end
    f14, fpst = file("sp_case14.scf.json"), file("sp_casePST.scf.json")

    # machine 41 gives 5.139 Mvar for 1.01 pu; held at 3 Mvar the voltage falls
    net = solved(f14, "model.unit_setpoints" => ["41.qmax=3"])
    @test net.nodeVec[4]._qƩGen ≈ 3.0 atol = 1e-6
    @test net.nodeVec[4]._vm_pu < 1.01 - 1e-4
    # the band of a bus follows the fixed Q of a unit beside a regulating one
    mktempdir() do dir
      case = read_scf_json(f14)
      gens = case.data.sym_gen
      row = deepcopy(first(gens))
      row.id = 9001
      row.node = only(r for r in gens if r.id == 41).node
      row.q_specified = 2.0e6
      push!(gens, row)
      case.data.voltage_regulator = [r for r in case.data.voltage_regulator if r.regulated_object != 9001]
      two = joinpath(dir, "two_units.scf.json")
      write_scf_json(case, two)
      n = imported(two, "model.unit_setpoints" => ["9001.q=7"]).net
      band = (copy(n.qmin_pu), copy(n.qmax_pu))
      buildQLimits!(n)
      @test band == (n.qmin_pu, n.qmax_pu)
      plain = imported(two).net
      @test (band[1][4] - plain.qmin_pu[4]) * n.baseMVA ≈ 5.0
    end

    # the flow at both ends of the line from the four values by hand:
    # S1 = V1 conj(V1 (y + y0/2) - V2 y), y = 1/(r + jx), y0 = g + jb
    line = first(read_scf_json(f14).data.line).id
    r, x, g, b = 0.031, 0.12, 0.004, 0.02
    net = solved(f14, "model.branch_parameters" => ["$(line).r=$(r)", "$(line).x=$(x)", "$(line).g=$(g)", "$(line).b=$(b)", "$(line).rating=12.5"])
    k = only(it.index for it in net.layout.diagrams[1].items if it.kind === :branch && it.mrid == string(line))
    br = net.branchVec[k]
    v(i) = net.nodeVec[i]._vm_pu * cis(deg2rad(net.nodeVec[i]._va_deg))
    y, y0 = 1 / complex(r, x), complex(g, b)
    s1 = v(br.fromBus) * conj(v(br.fromBus) * (y + y0 / 2) - v(br.toBus) * y) * net.baseMVA
    s2 = v(br.toBus) * conj(v(br.toBus) * (y + y0 / 2) - v(br.fromBus) * y) * net.baseMVA
    @test complex(br.fBranchFlow.pFlow, br.fBranchFlow.qFlow) ≈ s1 atol = 1e-6
    @test complex(br.tBranchFlow.pFlow, br.tBranchFlow.qFlow) ≈ s2 atol = 1e-6
    @test (br.r_base_pu, br.x_base_pu, br.sn_MVA) == (r, x, 12.5)
    @test values(branch_parameters(net, k)) == (r, x, g, b, 12.5)

    # the free values of every branch take a new value and nothing else
    # moves, also behind a tap changer that corrects the impedance
    for f in (f14, fpst, file("sp_case60.scf.json"))
      n = imported(f, "model.tap_changer_model" => "impedance_correction").net
      for j in eachindex(n.branchVec), field in (:r, :x, :g, :b, :rating)
        before = branch_parameters(n, j)
        old = getproperty(before, field)
        old === nothing && continue
        new = isfinite(old) ? 1.25 * old + 0.001 : 50.0
        Sparlectra._set_branch_parameter!(n.branchVec[j], String(field), new)
        after = branch_parameters(n, j)
        good = all(q -> begin
          want = q === field ? new : getproperty(before, q)
          want === nothing ? getproperty(after, q) === nothing : isapprox(getproperty(after, q), want; atol = 1e-12)
        end, (:r, :x, :g, :b, :rating))
        good || @test (f, j, field) === after
      end
      @test true
    end

    for bad in (["999.r=0.1"], ["$(line).r=0", "$(line).x=0"])
      @test_throws ArgumentError imported(f14, "model.branch_parameters" => bad)
    end
    for bad in (["$(line).y=1"], ["$(line).r=x"], ["$(line).rating=0"], ["$(line).r=1", "$(line).r=2"])
      @test_throws Sparlectra.ConfigResolveError config(f14, ("model.branch_parameters" => bad,))
    end
  end)() end

  @testset "switch positions of a case file (model.switch_positions)" begin (function ()
    file(name) = abspath(joinpath(dirname(@__DIR__), "data", "scf", name))
    f14, f188 = file("sp_case14.scf.json"), file("sp_case188.scf.json")
    config(f, positions) = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, f, Dict{String,Any}("model.switch_positions" => positions)).config
    function solved(f, positions)
      return redirect_stdout(devnull) do
        imported = Sparlectra.import_case(f, config(f, positions))
        run_sparlectra(net = imported.net, config = imported.config)
        imported.net
      end
    end
    state(net) = [(n._vm_pu, n._va_deg, n._pƩGen, n._qƩGen, n._nodeType) for n in net.nodeVec]

    # a position from the configuration gives the result of a file that
    # states it, for a branch end and for a bus link
    case = read_scf_json(f14)
    branch = first(case.data.line)
    branch.to_status = 0
    mktempdir() do dir
      # the config file next to a case names it, so the copy keeps the name
      copy14 = joinpath(dir, "sp_case14.scf.json")
      write_scf_json(case, copy14)
      cp(file("sp_case14.config.yaml"), joinpath(dir, "sp_case14.config.yaml"))
      @test isequal(state(solved(f14, ["$(branch.id).to=open"])), state(solved(copy14, String[])))
    end
    @test !isequal(state(solved(f14, ["$(branch.id).to=open"])), state(solved(f14, String[])))
    link = first(read_scf_json(f188).data.link)
    flip = link.from_status == 1 && link.to_status == 1 ? "open" : "closed"
    moved = redirect_stdout(() -> Sparlectra.import_case(f188, config(f188, ["$(link.id)=$(flip)"])).net, devnull)
    plain = redirect_stdout(() -> Sparlectra.import_case(f188, config(f188, String[])).net, devnull)
    @test count(k -> moved.linkVec[k].status != plain.linkVec[k].status, eachindex(plain.linkVec)) == 1

    # an entry that names no switch is refused, never dropped
    for bad in ("$(branch.id)=open", "$(branch.id).middle=open", "999999.from=open")
      @test_throws ArgumentError solved(f14, [bad])
    end
    @test_throws Sparlectra.ConfigResolveError config(f14, ["$(branch.id).from"])

    # the drawing gets one switch per branch end, in the position of the run
    net = redirect_stdout(() -> Sparlectra.import_case(f14, config(f14, ["$(branch.id).to=open"])).net, devnull)
    drawn = [it for it in only(layout_with_branch_switches(net).diagrams).items if it.kind === :switch]
    @test length(drawn) == 2 * length(net.branchVec) && allunique(it.mrid for it in drawn)
    @test [it.mrid for it in drawn if it.open === true] == ["$(branch.id).to"]
    @test !any(it -> it.kind === :switch, only(net.layout.diagrams).items)

    # kept documents and taken-over islands: every run of a sequence of
    # switching actions equals the run that reads and solves everything
    documents, islands = Sparlectra.DocumentCache(), Sparlectra.IslandMemory()
    kept(positions) = Sparlectra.with_document_cache(() -> Sparlectra.with_island_memory(() -> solved(f188, positions), islands), documents)
    ids = [r.id for r in read_scf_json(f188).data.line][1:12:end]
    reused = 0
    for positions in vcat([String[]], [["$(id).from=open"] for id in ids], [String[]])
      @test isequal(state(kept(positions)), state(solved(f188, positions)))
      reused += islands.reused
    end
    @test documents.hits > 0 && reused > 0
    # a changed file is read again
    mktempdir() do dir
      f = joinpath(dir, "changed.scf.json")
      cache = Sparlectra.DocumentCache()
      count_buses(source) = (cp(source, f; force = true); length(Sparlectra.with_document_cache(() -> redirect_stdout(() -> Sparlectra.import_case(f, config(f, String[])).net, devnull), cache).nodeVec))
      @test count_buses(f14) == 14 && count_buses(f188) == 188
    end
  end)() end

  return nothing
end
