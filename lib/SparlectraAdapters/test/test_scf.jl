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

# file: lib/SparlectraAdapters/test/test_scf.jl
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
# the synthetic CGMES deliveries with tap changers (estimation round trip)
isdefined(@__MODULE__, :_cgmes_synth_tapside_dir) || include(joinpath(@__DIR__, "cgmes_synth3w_fixture.jl"))

# a case imported the way the state estimation imports it (the SE service of
# SparlectraApp calls the same import_case with run_kind = :state_estimation)
_se_case_net(path::AbstractString, cfg) = Sparlectra.import_case(String(path), cfg; run_kind = :state_estimation).net

# warmup_casePST.m is TRACKED and lives in the checkout; anything else has to
# come from SPARLECTRA_LARGE_CASES_DIR, so a caller passing another name gates
# on large_case_path first
function _scf_test_net(name::AbstractString = "warmup_casePST.m")
  cfg = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
  path = name == "warmup_casePST.m" ? abspath(joinpath(dirname(@__DIR__), "data", "mpower", name)) : large_case_path(name)
  path === nothing && error(string("_scf_test_net: ", name, " is not in the large-case directory; gate on large_case_path before calling"))
  return _se_case_net(path, cfg)
end

function run_scf_tests()
  @testset "units declaration" begin (function ()
    # absent means si: every existing file reads unchanged
    plain = Sparlectra.importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case5.scf.json"))
    case_plain = Sparlectra.read_scf_json(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case5.scf.json"))
    @test Sparlectra.scf_case_units(case_plain) === :si
    @test !haskey(case_plain.sparlectra.meta, "units")
    # explicit si is accepted
    case_plain.sparlectra.meta["units"] = "si"
    @test Sparlectra.scf_case_units(case_plain) === :si
    # pu with a complete base is accepted
    case_plain.sparlectra.meta["units"] = "pu"
    @test Sparlectra.scf_case_units(case_plain) === :pu
    # junk is a hard error, not a silent si
    case_plain.sparlectra.meta["units"] = "furlongs"
    @test_throws ArgumentError Sparlectra.scf_case_units(case_plain)
    case_plain.sparlectra.meta["units"] = 42
    @test_throws ArgumentError Sparlectra.scf_case_units(case_plain)
    # pu without its base names the missing field
    case_plain.sparlectra.meta["units"] = "pu"
    s_base_kept = pop!(case_plain.sparlectra.meta, "s_base")
    err = try
      Sparlectra.scf_case_units(case_plain)
      nothing
    catch e
      e
    end
    @test err isa ArgumentError
    @test occursin("s_base", sprint(showerror, err))
    case_plain.sparlectra.meta["s_base"] = s_base_kept
    # pu with a broken node base names the node
    u_kept = case_plain.data.node[1].u_rated
    case_plain.data.node[1].u_rated = 0.0
    err2 = try
      Sparlectra.scf_case_units(case_plain)
      nothing
    catch e
      e
    end
    @test err2 isa ArgumentError
    @test occursin("u_rated", sprint(showerror, err2))
    case_plain.data.node[1].u_rated = u_kept
    @test plain isa Sparlectra.Net

    # units = pu: build_net reads the pu block as it stands. The case is
    # annotated with pu values formed from its own SI view by the reader's
    # SI formula, so both builds must agree bit for bit (the SI regression),
    # and one planted value the SI path cannot express must arrive unchanged
    src = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case5.scf.json")
    case_si = Sparlectra.read_scf_json(src)
    case_pu = Sparlectra.read_scf_json(src)
    s_base = Sparlectra._scf_num(case_pu.sparlectra.meta["s_base"], "s_base")
    u_by = Dict(n.id => n.u_rated for n in case_pu.data.node)
    zb(id) = u_by[id]^2 / s_base
    w_nom = 2.0 * pi * Sparlectra._scf_num(get(case_pu.sparlectra.meta, "f_nom", 50.0), "f_nom")
    magic = 0.015404508911002418
    magic_id = nothing
    for row in case_pu.data.line
      z = zb(row.to_node)
      e = get!(case_pu.sparlectra.extra, string(row.id), Dict{String,Any}())
      b_s = row.c1 === nothing ? 0.0 : row.c1 * w_nom
      tan1 = row.tan1 === nothing ? 0.0 : row.tan1
      pu = Dict{String,Any}("r_pu" => row.r1 / z, "x_pu" => row.x1 / z, "b_pu" => b_s * z, "g_pu" => row.g1 === nothing ? tan1 * b_s * z : row.g1 * z)
      if magic_id === nothing
        pu["x_pu"] = magic
        magic_id = row.id
      end
      e["pu"] = pu
    end
    for row in case_pu.data.generic_branch
      z = zb(row.to_node)
      e = get!(case_pu.sparlectra.extra, string(row.id), Dict{String,Any}())
      e["pu"] = Dict{String,Any}("r_pu" => row.r1 / z, "x_pu" => row.x1 / z, "b_pu" => row.b1 === nothing ? 0.0 : row.b1 * z, "g_pu" => row.g1 === nothing ? 0.0 : row.g1 * z)
    end
    for row in case_pu.data.shunt
      z = zb(row.node)
      e = get!(case_pu.sparlectra.extra, string(row.id), Dict{String,Any}())
      e["pu"] = Dict{String,Any}("g_pu" => something(row.g1, 0.0) * z, "b_pu" => something(row.b1, 0.0) * z)
    end
    case_pu.sparlectra.meta["units"] = "pu"
    net_si = Sparlectra.build_net(case_si)
    net_pu = Sparlectra.build_net(case_pu)
    @test length(net_si.branchVec) == length(net_pu.branchVec)
    @test length(net_si.shuntVec) == length(net_pu.shuntVec)
    planted = 0
    for i in eachindex(net_si.branchVec)
      a = net_si.branchVec[i]
      b = net_pu.branchVec[i]
      if b.x_pu === magic && a.x_pu !== magic
        planted += 1
      else
        @test a.x_pu === b.x_pu
      end
      @test a.r_pu === b.r_pu
      @test a.b_pu === b.b_pu
      @test a.g_pu === b.g_pu
    end
    @test planted == 1
    for i in eachindex(net_si.shuntVec)
      @test net_si.shuntVec[i].y_pu_shunt === net_pu.shuntVec[i].y_pu_shunt
    end
    # a pu file whose branch lacks its pu block is refused, naming the id
    broken = Sparlectra.read_scf_json(src)
    broken.sparlectra.meta["units"] = "pu"
    err3 = try
      Sparlectra.build_net(broken)
      nothing
    catch e
      e
    end
    @test err3 isa ArgumentError
    @test occursin("pu block", sprint(showerror, err3))

    # MATPOWER states its parameters per unit. Both ways into a case file,
    # the adapter (convert_case) and the export of the directly imported
    # net with units = :pu, must read back to the direct import's values
    # bit for bit; through SI, sp_case118 loses the last bit on 123 of its
    # 744 branch values (no exact preimage)
    mfile = joinpath(dirname(@__DIR__), "data", "mpower", "sp_case118.m")
    cfg = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, mfile).config
    mpc = SparlectraAdapters.MatpowerIO.read_case(mfile; legacy_compat = true)
    direct = SparlectraAdapters.import_net(MatpowerAdapter(), mpc, SparlectraAdapters.matpower_adapter_options(cfg))
    d = mktempdir()
    adapter_file = Sparlectra.write_scf_json(SparlectraAdapters.convert_case(MatpowerAdapter(), mpc, SparlectraAdapters.matpower_adapter_options(cfg)), joinpath(d, "adapter.scf.json"))
    export_file = Sparlectra.exportSCF(direct; file = joinpath(d, "export.scf.json"), units = :pu)
    si_file = Sparlectra.exportSCF(direct; file = joinpath(d, "export_si.scf.json"))
    # the default export stays SI and declares nothing (shipped files unchanged)
    @test !haskey(Sparlectra.read_scf_json(si_file).sparlectra.meta, "units")
    for f in (adapter_file, export_file)
      case_m = Sparlectra.read_scf_json(f)
      @test Sparlectra.scf_case_units(case_m) === :pu
      back = Sparlectra.build_net(case_m; config = cfg)
      @test length(back.branchVec) == length(direct.branchVec)
      @test count(i -> any(fld -> !isequal(getfield(direct.branchVec[i], fld), getfield(back.branchVec[i], fld)), (:r_pu, :x_pu, :b_pu, :g_pu)), eachindex(direct.branchVec)) == 0
      @test length(back.shuntVec) == length(direct.shuntVec)
      @test all(i -> isequal(direct.shuntVec[i].y_pu_shunt, back.shuntVec[i].y_pu_shunt), eachindex(direct.shuntVec))
    end
    # the SI export of the same net is the case the pu block exists for
    back_si = Sparlectra.build_net(Sparlectra.read_scf_json(si_file); config = cfg)
    @test any(i -> !isequal(direct.branchVec[i].x_pu, back_si.branchVec[i].x_pu) || !isequal(direct.branchVec[i].r_pu, back_si.branchVec[i].r_pu) || !isequal(direct.branchVec[i].b_pu, back_si.branchVec[i].b_pu), eachindex(direct.branchVec))
    # the pu values live in the sparlectra block, which strict PGM drops
    @test_throws ArgumentError Sparlectra.exportSCF(direct; file = joinpath(d, "strict.pgm.json"), units = :pu, strict_pgm = true)
  end)() end

  @testset "rounded export: output.export_significant_digits" begin (function ()
    # with_export_significant_digits(8) rounds every float the four case
    # writers print (SCF JSON, measurement CSV v1, CGMES RDF/XML) to 8
    # significant digits, so a solver's last digits do not reach the file;
    # outside the block the shortest round-trip form stays (the round-trip
    # tests above). sp_case14 solved, with its measurement set.
    scf14 = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")
    net = redirect_stdout(() -> Sparlectra.importSCF(scf14), devnull)
    runpf!(net, 30, 1e-10, 0; method = :rectangular)
    append!(net.measurements, generateMeasurementsFromPF(net; noise = false))
    d = mktempdir()
    full = exportSCF(net; file = joinpath(d, "full.scf.json"))
    files = with_export_significant_digits(8) do
      @test Sparlectra._EXPORT_SIGNIFICANT_DIGITS[] == 8
      (exportSCF(net; file = joinpath(d, "r8.scf.json")), writeMeasurementsCSV(net; file = joinpath(d, "r8.csv"), format = "technical"), writeCGMESFiles(net; path = mkpath(joinpath(d, "cgmes"))))
    end
    @test Sparlectra._EXPORT_SIGNIFICANT_DIGITS[] == 0
    floats(x, acc = Float64[]) = (x isa AbstractDict ? foreach(v -> floats(v, acc), values(x)) : x isa AbstractVector ? foreach(v -> floats(v, acc), x) : x isa AbstractFloat && push!(acc, x); acc)
    rounded8(v) = all(x -> round(x; sigdigits = 8) == x, v)
    @test !rounded8(floats(Sparlectra.scf_json_parse(read(full, String))))
    @test rounded8(floats(Sparlectra.scf_json_parse(read(files[1], String))))
    csv_lines = [split(l, ',') for l in eachline(joinpath(d, "r8.csv")) if !startswith(l, '#')]
    cols = [findfirst(==(c), csv_lines[1]) for c in ("value", "sigma")]
    @test length(csv_lines) > 1 && rounded8([parse(Float64, r[c]) for r in csv_lines[2:end] for c in cols])
    xml_floats = Float64[parse(Float64, m[1]) for f in files[3] if endswith(f, ".xml") for m in eachmatch(r">(-?\d+\.\d*(?:[eE][-+]?\d+)?)<", read(f, String))]
    @test !isempty(xml_floats) && rounded8(xml_floats)
    # the rounded case reads back and solves to the same voltages within the
    # rounding (8 digits of a pu value: 1e-7 pu)
    net8 = redirect_stdout(() -> Sparlectra.importSCF(files[1]), devnull)
    runpf!(net8, 30, 1e-10, 0; method = :rectangular)
    @test maximum(abs.(getfield.(net8.nodeVec, :_vm_pu) .- getfield.(net.nodeVec, :_vm_pu))) < 1e-6
    @test_throws ArgumentError with_export_significant_digits(() -> nothing, 18)
  end)() end

  # The tap changer sets of the state estimation (Branch.se_tap_changers)
  # travel in the optional key `estimation` of a tap_changer_models entry
  # A hand-built net with a stored set of every kind
  # (ratio on the to side with the typed impedance correction, an additive
  # ratio with a linear phase changer, asymmetrical and symmetrical with
  # reactance curves, a phase table with r, x, g, b, a ratio table with its
  # outside increment, an empty set) and two typed windings off their
  # neutral steps, one with a stored set: write, read, write gives the same
  # bytes, the same live ratio and shift, and every set field by field
  # (before base_ratio and base_shift_deg each trip applied the steps once
  # more, and the writer refused an r or x set by the model). The same net without stored sets writes no key, reads with no
  # set and the same admittance matrix (the key does not touch the power
  # flow model). A set of origin typed or fields is refused on write and on
  # read. The CGMES deliveries of A4b (the own export of typed models, the
  # 2W RatioTapChangerTable with r, x, g, b, the 3W with two tapped legs)
  # keep their sets, and the first export is the fixed point of the writer
  # (with meta.cgmes_ids the re-read keeps the mRIDs). A tap estimation on
  # the re-read delivery gives the voltages and tap rows of the original.
  @testset "SCF tap_changer_models estimation round trip" begin (function ()
    S = Sparlectra
    # every field of two sets (tables and curves included)
    function same_set(a, b)
      (a === nothing || b === nothing) && return a === b
      (a.ratio_n, a.shift_n_deg, a.origin, length(a.changers)) == (b.ratio_n, b.shift_n_deg, b.origin, length(b.changers)) || return false
      return all(k -> all(f -> getfield(a.changers[k], f) == getfield(b.changers[k], f), fieldnames(S.SETapChanger)), eachindex(a.changers))
    end
    sets_of(n) = [br.se_tap_changers for br in n.branchVec]
    models_of(file) = S.scf_json_parse(read(file, String))["sparlectra"]["tap_changer_models"]
    d = mktempdir()

    # --- hand-built stored sets
    net = Net(name = "scf_sets", baseMVA = 100.0)
    for b in ("A", "B", "C", "D", "E", "F", "G", "H", "I", "J")
      addBus!(net = net, busName = b, vn_kV = 110.0)
    end
    addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
    addProsumer!(net = net, busName = "J", type = "ENERGYCONSUMER", p = 10.0, q = 2.0)
    # the typed windings sit off their neutral steps: branch 8 a ratio model
    # and a symmetrical changer with its reactance curve, branch 9 an
    # asymmetrical changer with the impedance correction (both set r or x
    # from the model)
    buses = ("A", "B", "C", "D", "E", "F", "G", "H", "I", "J")
    for k in 1:7
      addPIModelTrafo!(net = net, fromBus = buses[k], toBus = buses[k + 1], r_pu = 0.002, x_pu = 0.05, b_pu = 0.0, status = 1, ratio = 1.0, shift_deg = k == 7 ? -3.0 : 0.0)
    end
    addPIModelTrafo!(net = net, fromBus = "H", toBus = "I", r_pu = 0.002, x_pu = 0.05, b_pu = 0.0, status = 1, ratio = 1.0, shift_deg = 0.0, taps = PowerTransformerTaps(Vn_kV = 110.0, step = 2, lowStep = -5, highStep = 5, neutralStep = 0, voltageIncrement_kV = 1.1), phase_taps = PhaseTapChangerModel(kind = :symmetrical, step = 3, lowStep = -8, highStep = 8, neutralStep = 0, voltage_step_increment = 0.02, x_min = 0.05, x_max = 0.06))
    addPIModelTrafo!(net = net, fromBus = "I", toBus = "J", r_pu = 0.002, x_pu = 0.05, b_pu = 0.0, status = 1, ratio = 1.0, shift_deg = 0.0, phase_taps = PhaseTapChangerModel(kind = :asymmetrical, step = 3, lowStep = -10, highStep = 10, neutralStep = 0, voltage_step_increment = 0.01, winding_connection_angle_deg = 60.0, convention = :reciprocal_from_side), tap_changer_model = :impedance_correction)
    @test net.branchVec[8].x_pu != net.branchVec[8].x_base_pu && net.branchVec[9].r_pu != net.branchVec[9].r_base_pu
    pts(f) = [S.SETapPoint(step = k, ratio = f(k), angle_deg = 0.5 * k, r = 1.0 + 0.01 * k, x = 1.0 + 0.02 * k, g = 1.0 - 0.03 * k, b = 1.0 + 0.04 * k) for k in -2:2]
    C(; kw...) = S.SETapChanger(; kw...)
    stored = Dict(
      1 => S.SETapChangerSet(ratio_n = 1.02, shift_n_deg = 0.0, origin = :cgmes, changers = [C(name = "rtc", mrid = "_m1", kind = :ratio, role = :ratio, side = :to, du = 0.0125, neutral = 0, low = -10, high = 10, step = 2.5, rx_correction = true)]),
      2 => S.SETapChangerSet(ratio_n = 0.98, shift_n_deg = 1.5, origin = :powsybl, changers = [C(name = "lin", kind = :ratio, role = :ratio, side = :from, additive = true, step_abs = 0.01, neutral = 0, low = -5, high = 5, step = -1.0), C(name = "ptc", kind = :linear, role = :phase, side = :to, dphi_deg = 1.2, neutral = 2, low = 0, high = 4, step = 3.0, x_curve = (0.04, 0.05, 2.4), x_curve_form = :tan2, impedance = :x_curve)]),
      3 => S.SETapChangerSet(ratio_n = 1.0, origin = :cgmes, changers = [C(name = "asym", kind = :asymmetrical, role = :phase, side = :from, du = 0.015, alpha_deg = 60.0, neutral = 13, low = 1, high = 25, step = 16.0, x_curve = (0.05, 0.06, 18.2), impedance = :x_curve, rx_correction = true)]),
      4 => S.SETapChangerSet(ratio_n = 1.0, origin = :cgmes, changers = [C(name = "sym", kind = :symmetrical, role = :phase, side = :to, du = 0.02, neutral = 0, low = -8, high = 8, step = -3.0)]),
      5 => S.SETapChangerSet(ratio_n = 1.0, origin = :cgmes, changers = [C(name = "ptab", kind = :tabular, role = :phase, side = :from, neutral = 0, low = -2, high = 2, step = 1.0, table = pts(k -> 1.0 + 0.001 * k^2), impedance = :table)]),
      6 => S.SETapChangerSet(ratio_n = 1.01, origin = :cgmes, changers = [C(name = "rtab", kind = :tabular, role = :ratio, side = :from, neutral = 0, low = -10, high = 10, step = -4.0, table = pts(k -> 1.0 + 0.015 * k), outside_du = 0.015, impedance = :table)]),
      7 => S.SETapChangerSet(ratio_n = 1.0, shift_n_deg = -3.0, origin = :cgmes),
      9 => S.SETapChangerSet(ratio_n = 1.0, origin = :cgmes, changers = [C(name = "asym9", kind = :asymmetrical, role = :phase, side = :to, du = 0.01, alpha_deg = 90.0, neutral = 0, low = -10, high = 10, step = 3.0)]),
    )
    for (k, st) in stored
      net.branchVec[k].se_tap_changers = st
    end
    a = exportSCF(net; file = joinpath(d, "sets_a.scf.json"))
    back = importSCF(a)
    b = exportSCF(back; file = joinpath(d, "sets_b.scf.json"))
    @test read(a, String) == read(b, String)
    # phase_tap_declared: branches 1 to 7 carry the undeclared default phase
    # grid, which the writer marks (before, the re-read declared it)
    live(n) = [(br.tap_ratio, br.phase_shift_deg, br.r_pu, br.x_pu, br.phase_tap_declared) for br in n.branchVec]
    @test live(back) == live(net)
    @test all(k -> same_set(sets_of(net)[k], sets_of(back)[k]), eachindex(net.branchVec))
    # restoreBaseImpedances! puts the base r and x on the typed windings; the
    # file describes the same equipment (before, the guard refused it)
    rest = restoreBaseImpedances!(deepcopy(net))
    @test read(exportSCF(rest; file = joinpath(d, "sets_rest.scf.json")), String) == read(a, String)
    @test count(st -> st !== nothing, sets_of(back)) == 8
    # entry shape: only the key on a branch without typed models, both on
    # branch 9, none on the typed branch 8 without a stored set
    ids = Dict(get(e, "branch_index", 0) => k for (k, e) in S.scf_json_parse(read(a, String))["sparlectra"]["extra"] if e isa AbstractDict)
    m = models_of(a)
    @test all(k -> collect(keys(m[ids[k]])) == ["estimation"], 1:7)
    @test isempty(m[ids[7]]["estimation"]["changers"])
    @test !haskey(m[ids[8]], "estimation") && haskey(m[ids[8]], "phase")
    @test haskey(m[ids[9]], "estimation") && haskey(m[ids[9]], "phase")
    # a typed winding still resolves; without a stored set its set is derived
    @test back.branchVec[8].taps_derived && back.branchVec[9].taps_derived
    @test S.effective_tap_changers(back.branchVec[8]).origin === :typed
    @test S.effective_tap_changers(back.branchVec[9]).origin === :cgmes
    # an empty set stays the declaration "no tap changer"
    @test S._tap_release_mode(back.branchVec[7]) === nothing
    # without stored sets: no key, no set, the same model
    plain = deepcopy(net)
    foreach(br -> br.se_tap_changers = nothing, plain.branchVec)
    p1 = exportSCF(plain; file = joinpath(d, "plain_a.scf.json"))
    @test all(e -> !haskey(e, "estimation"), values(models_of(p1))) && length(models_of(p1)) == 2
    pback = importSCF(p1)
    @test all(st -> st === nothing, sets_of(pback))
    @test S.createYBUS(net = pback, sparse = true) == S.createYBUS(net = back, sparse = true)
    @test [br.tap_ratio for br in pback.branchVec] == [br.tap_ratio for br in back.branchVec]
    @test read(exportSCF(pback; file = joinpath(d, "plain_b.scf.json")), String) == read(p1, String)
    # the reader names a broken estimation object
    root = S.scf_json_parse(read(a, String))
    function refused(f)
      r = deepcopy(root)
      f(r["sparlectra"]["tap_changer_models"])
      try
        S.scf_to_net(r)
      catch err
        err isa ArgumentError && return err.msg
        rethrow()
      end
      return ""
    end
    # no step: a stored changer without `step` sits at its
    # neutral step, typed models without `step` at their neutral_step, a
    # nameplate controller without `pos` at its neutral position 0; each is
    # marked and named in one info line, the rest of the file is unchanged
    r0 = deepcopy(root)
    tm = r0["sparlectra"]["tap_changer_models"]
    delete!(tm[ids[3]]["estimation"]["changers"][1], "step")
    delete!(tm[ids[8]]["ratio"], "step")
    delete!(tm[ids[8]]["phase"], "step")
    row4 = only(t for t in r0["sparlectra"]["components"]["tap_changer"] if t["branch"] == parse(Int, ids[4]))
    foreach(c -> delete!(c, "pos"), row4["controllers"])
    nb = @test_logs (:info, "SCF: tap changer branch $(ids[3])/asym: step not transferred, middle position 13 assumed") (:info, "SCF: tap changer branch $(ids[8]): step not transferred, middle position 0 assumed") (:info, "SCF: tap changer branch $(ids[4]): step not transferred, middle position 0 assumed") match_mode = :any S.scf_to_net(r0)
    c3 = nb.branchVec[3].se_tap_changers.changers[1]
    @test (c3.step, c3.step_assumed) == (13.0, true)
    @test (nb.branchVec[8].tap_winding.taps.step, nb.branchVec[8].tap_winding.phase_taps.step) == (0, 0)
    @test nb.branchVec[8].ratio_step_assumed && nb.branchVec[8].phase_step_assumed
    @test nb.branchVec[4].ratio_step_assumed && nb.branchVec[4].tap_ratio == nb.branchVec[4].ratio
    @test !any(br -> br.ratio_step_assumed || br.phase_step_assumed, back.branchVec) && !back.branchVec[3].se_tap_changers.changers[1].step_assumed
    # the writer puts the middle position into the file with the mark
    # step_assumed next to it; the re-read marks the same changers at the
    # same steps, names them again, and a second write is the first byte
    # for byte
    ma = exportSCF(nb; file = joinpath(d, "assumed_a.scf.json"))
    mroot = S.scf_json_parse(read(ma, String))
    mm = mroot["sparlectra"]["tap_changer_models"]
    c3w = mm[ids[3]]["estimation"]["changers"][1]
    @test c3w["step_assumed"] === true && c3w["step"] == 13
    @test mm[ids[8]]["ratio"]["step_assumed"] === true && mm[ids[8]]["phase"]["step_assumed"] === true && mm[ids[8]]["ratio"]["step"] == 0
    mrow4 = only(t for t in mroot["sparlectra"]["components"]["tap_changer"] if t["branch"] == parse(Int, ids[4]))
    @test all(c -> get(c, "step_assumed", false) === true && c["pos"] == 0, mrow4["controllers"])
    @test !occursin("step_assumed", read(a, String))
    mb = @test_logs (:info, "SCF: tap changer branch $(ids[3])/asym: step not transferred, middle position 13 assumed") (:info, "SCF: tap changer branch $(ids[8]): step not transferred, middle position 0 assumed") (:info, "SCF: tap changer branch $(ids[4]): step not transferred, middle position 0 assumed") match_mode = :any importSCF(ma)
    marks(n) = [(br.ratio_step_assumed, br.phase_step_assumed, br.se_tap_changers === nothing ? Bool[] : [c.step_assumed for c in br.se_tap_changers.changers]) for br in n.branchVec]
    @test marks(mb) == marks(nb)
    @test live(mb) == live(nb)
    @test mb.branchVec[3].se_tap_changers.changers[1].step == 13.0
    @test read(exportSCF(mb; file = joinpath(d, "assumed_b.scf.json")), String) == read(ma, String)
    # the write path of a QSTS carry moves the typed ratio model off its
    # middle position: its mark goes, the phase model keeps it
    nc = deepcopy(nb)
    @test S._set_model_tap_steps!(nc.branchVec[8], 1, typemin(Int))
    @test !nc.branchVec[8].ratio_step_assumed && nc.branchVec[8].phase_step_assumed
    mc = S.scf_json_parse(read(exportSCF(nc; file = joinpath(d, "assumed_c.scf.json")), String))["sparlectra"]["tap_changer_models"][ids[8]]
    @test (mc["ratio"]["step"], haskey(mc["ratio"], "step_assumed"), get(mc["phase"], "step_assumed", false)) == (1, false, true)
    e1 = ids[1]
    @test occursin("tap_changer_models $(e1) estimation.changers[1] has the unknown key \"dU\"", refused(t -> t[e1]["estimation"]["changers"][1]["dU"] = 0.01))
    @test occursin("tap_changer_models $(e1) estimation.changers[1]: SETapChanger rtc: kind must be one of", refused(t -> t[e1]["estimation"]["changers"][1]["kind"] = "rotary"))
    @test occursin("tap_changer_models $(e1) estimation is missing the required key \"origin\"", refused(t -> delete!(t[e1]["estimation"], "origin")))
    for o in ("typed", "fields", "scf")
      @test occursin("tap_changer_models $(e1) estimation.origin must be \"cgmes\" or \"powsybl\", got \"$(o)\"", refused(t -> t[e1]["estimation"]["origin"] = o))
    end
    # the tap impedance correction is defined for the reciprocal convention:
    # branch 9 (asymmetrical, impedance_correction) in the direct convention
    # reads with exactly one warning naming its entry, the file as written
    # (reciprocal) reads without a warning
    e9 = ids[9]
    direct = deepcopy(root)
    direct["sparlectra"]["tap_changer_models"][e9]["phase"]["convention"] = "direct_regulating_vector"
    @test_logs (:warn, Regex("SCF: tap_changer_models $(e9): the tap impedance correction is defined for the convention reciprocal_from_side")) min_level = Logging.Warn S.scf_to_net(direct)
    @test_logs min_level = Logging.Warn S.scf_to_net(deepcopy(root))
    # a derived set put on a branch is no import record: the writer refuses it
    hand = deepcopy(net)
    hand.branchVec[8].se_tap_changers = S.effective_tap_changers(back.branchVec[8])
    @test hand.branchVec[8].se_tap_changers.origin === :typed
    @test_throws ArgumentError exportSCF(hand; file = joinpath(d, "hand.scf.json"))

    # --- the CGMES deliveries of A4b
    cn = Net(name = "sets", baseMVA = 100.0)
    for bn in ("A", "B", "C", "D", "E", "F", "G", "H")
      addBus!(net = cn, busName = bn, vn_kV = 110.0)
    end
    addProsumer!(net = cn, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
    addProsumer!(net = cn, busName = "H", type = "ENERGYCONSUMER", p = 10.0, q = 2.0)
    casym() = PhaseTapChangerModel(kind = :asymmetrical, step = 16, lowStep = 1, highStep = 25, neutralStep = 13, voltage_step_increment = 0.0125, winding_connection_angle_deg = 90.0, convention = :direct_regulating_vector)
    sym = PhaseTapChangerModel(kind = :symmetrical, step = 3, lowStep = -8, highStep = 8, neutralStep = 0, voltage_step_increment = 0.02, x_min = 0.05, x_max = 0.06, convention = :direct_regulating_vector)
    tab = PhaseTapChangerModel(kind = :tabular, step = 2, neutralStep = 0, convention = :direct_regulating_vector, table = [TapTablePoint(step = k, ratio = 1.0 + 0.001 * k^2, angle_deg = 2.0 * k) for k in -3:3])
    rtc = PowerTransformerTaps(Vn_kV = 110.0, step = 2, lowStep = -5, highStep = 5, neutralStep = 0, voltageIncrement_kV = 1.1)
    tr(f, t; shift = 0.0, phase_taps = nothing, taps = nothing) = addPIModelTrafo!(net = cn, fromBus = f, toBus = t, r_pu = 0.002, x_pu = 0.05, b_pu = 0.0, status = 1, ratio = 1.0, shift_deg = shift, phase_taps = phase_taps, taps = taps)
    tr("A", "B"; phase_taps = casym())
    tr("B", "C"; phase_taps = sym)
    tr("C", "D"; phase_taps = tab)
    tr("D", "E"; taps = rtc)
    tr("E", "F")
    tr("F", "G"; shift = -3.0)
    tr("G", "H"; phase_taps = casym())
    cn.trafos[end].side2.taps = PowerTransformerTaps(Vn_kV = 110.0, step = -1, lowStep = -4, highStep = 4, neutralStep = 0, voltageIncrement_kV = 1.65)
    cdir = mktempdir()
    writeCGMESFiles(cn; path = cdir)
    deliveries = [
      ("typed export", importCGMES(path = cdir, name = "sets", require_boundary = false).net),
      ("2W ratio table", importCGMES(path = _cgmes_synth_tapside_dir(:two_winding; table = (r = 4.0, x = 10.0, g = -20.0, b = 15.0), control_kv = 21.2), name = "tap2w_table").net),
      ("3W two tapped legs", importCGMES(path = _cgmes_synth3w_dir(end1_tap_step = 13), name = "synth3w_sets").net),
    ]
    for (label, src) in deliveries
      f1 = exportSCF(src; file = joinpath(d, "cg_1.scf.json"), source_format = "cgmes")
      n1 = importSCF(f1)
      f2 = exportSCF(n1; file = joinpath(d, "cg_2.scf.json"), source_format = "cgmes")
      f3 = exportSCF(importSCF(f2); file = joinpath(d, "cg_3.scf.json"), source_format = "cgmes")
      ok = read(f1, String) == read(f2, String) == read(f3, String)
      ok &= all(k -> same_set(sets_of(src)[k], sets_of(n1)[k]), eachindex(src.branchVec))
      ok &= count(st -> st !== nothing, sets_of(n1)) == count(br -> br.ratio != 0.0, src.branchVec)
      @test ok
      ok || println("      SCF estimation round trip of the ", label, " delivery: sets or bytes differ")
    end
    # tap estimation on the delivery and on its re-read: a phase and a
    # ratio changer released, exact measurements of the import state. The
    # release travels in tap_changer[].tap_est_mode: the re-read is not
    # released again (until 1.2.0 the reader dropped the key)
    src = deliveries[1][2]
    setTapEstimation!(src; trafo = 1, mode = :pst)
    setTapEstimation!(src; trafo = 4, mode = :ratio)
    reread = importSCF(exportSCF(src; file = joinpath(d, "cg_se.scf.json"), source_format = "cgmes"))
    @test [br.tap_est_mode for br in reread.branchVec] == [br.tap_est_mode for br in src.branchVec]
    truth = deepcopy(src)
    ite, erg = runpf!(truth, 40, 1e-12, 0; method = :rectangular)
    @test erg == 0
    meas = generateMeasurementsFromPF(truth; includeImag = true, includeVa = true)
    runs = map((src, reread)) do n
      with_state_estimation_config(max_iter = 40, tol = 1e-8, update_net = false) do
        runse!(n, meas)
      end
    end
    @test runs[1].converged && runs[2].converged
    @test maximum(abs.(runs[1].voltages .- runs[2].voltages)) <= 1e-12
    @test [(r.branch, r.kind, r.step_fixed) for r in runs[1].tapEstimates] == [(r.branch, r.kind, r.step_fixed) for r in runs[2].tapEstimates] == [(1, :asymmetrical, 16.0), (4, :ratio, 2.0)]
    @test all(k -> abs(runs[1].tapEstimates[k].s_est - runs[2].tapEstimates[k].s_est) <= 1e-9, 1:2)
  end)() end

  # The MATPOWER quirks the round trip once failed on, on a small net of its
  # own. They came from case14 and case57 in the large-case directory, which
  # a fresh install does not have: numeric bus names ("10" sorts before "2"),
  # an unlimited rating (rateA = 0), a neutral ratio 0.895 outside the 0.9 to
  # 1.1 band (the case57 transformer), and a bus shunt, read once with each
  # shunt model so the per-shunt model travels in shunt_state.
  @testset "round trip of MATPOWER quirks on a small net" begin (function ()
    d = mktempdir()
    src = joinpath(d, "scf_quirks.m")
    write(src, """
    function mpc = scf_quirks
    mpc.version = '2';
    mpc.baseMVA = 100;
    mpc.bus = [
    2 3 0 0 0 0 1 1.02 0 110 1 1.1 0.9;
    10 1 40 15 0 19 1 1.0 0 110 1 1.1 0.9;
    7 2 20 5 0 0 2 1.01 0 20 1 1.1 0.9;
    ];
    mpc.gen = [
    2 40 0 300 -300 1.02 100 1 300 0;
    7 20 0 20 -20 1.01 100 1 50 0;
    ];
    mpc.branch = [
    2 10 0.01 0.05 0.02 0 0 0 0 0 1 -360 360;
    10 7 0.005 0.08 0.0 100 100 100 0.895 0 1 -360 360;
    ];
    """)
    base_cfg = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
    vdi_cfg = Sparlectra.SparlectraConfig(Dict("model" => Dict("bus_shunt_model" => "voltage_dependent_injection")))
    for (label, cfg) in (("admittance", base_cfg), ("voltage_dependent_injection", vdi_cfg))
      net = _se_case_net(src, cfg)
      a = exportSCF(net; file = joinpath(d, "a_$(label).json"), source_format = "matpower")
      # the reader restores the band as stated in the file and says so
      back = @test_logs (:warn, r"neutral tap position lies outside") match_mode = :any importSCF(a)
      b = exportSCF(back; file = joinpath(d, "b_$(label).json"), source_format = "matpower")
      @test read(a, String) == read(b, String)
      # the MATPOWER area column travels in extra.<node>.area (the
      # multi-area estimation reads it); bus 7 sits in area 2
      @test [n._area for n in back.nodeVec] == [n._area for n in net.nodeVec]
      @test sort(unique(n._area for n in back.nodeVec)) == [1, 2]
      # the generated component names embed the source bus number, so losing
      # it renamed everything and reshuffled the ids
      @test [getCompName(n.comp) for n in net.nodeVec] == [getCompName(n.comp) for n in back.nodeVec]
      @test [getCompName(br.comp) for br in net.branchVec] == [getCompName(br.comp) for br in back.branchVec]
      # bus order is identity: ids are name-sorted
      @test [Sparlectra._scf_bus_name(net, i) for i in eachindex(net.nodeVec)] == [Sparlectra._scf_bus_name(back, i) for i in eachindex(back.nodeVec)]
      @test isapprox(Matrix(createYBUS(net = net)), Matrix(createYBUS(net = back)); rtol = 1e-12)
      # every field by reflection, on the network as the service builds it
      # (the switching parameters are stamped on that path), with the start
      # state on both sides
      full = exportSCF(net; file = joinpath(d, "full_$(label).json"), source_format = "matpower", include_start_state = true)
      via_service = run_with_expected_warnings(() -> Sparlectra._import_sparlectra_net(full, nothing, cfg), (r"neutral tap position",))
      @test (label, scf_roundtrip_field_diffs(net, via_service)) == (label, String[])
      # a setpoint and a reactive band are written only for regulated units
      extra_written = Sparlectra.scf_json_parse(read(a, String))["sparlectra"]["extra"]
      @test !any(v isa AbstractDict && haskey(v, "vm_pu") && get(v, "regulated", false) !== true for (_, v) in extra_written)
      @test !any(v isa AbstractDict && haskey(v, "max_q_mvar") && !isa(v["max_q_mvar"], Real) for (_, v) in extra_written)
      # an unlimited rating has no PGM representation: it travels in the
      # namespaced block, no null is written, and it comes back as Inf
      unlimited = [i for i in eachindex(net.branchVec) if net.branchVec[i].sn_MVA !== nothing && !isfinite(net.branchVec[i].sn_MVA)]
      @test !isempty(unlimited)
      @test !occursin("\"i_n\": null", read(a, String))
      @test all(back.branchVec[i].sn_MVA == Inf for i in unlimited)
    end
    # the copy with the start state solves to the same point
    net = _se_case_net(src, base_cfg)
    withstart = exportSCF(net; file = joinpath(d, "s_quirks.json"), source_format = "matpower", include_start_state = true)
    solved = run_with_expected_warnings(() -> importSCF(withstart), (r"neutral tap position",))
    it_a, _ = runpf!(net, 40, 1e-10, 0)
    it_b, _ = runpf!(solved, 40, 1e-10, 0)
    @test it_a == it_b
    @test maximum(abs(getNodeVm(net.nodeVec[i]) - getNodeVm(solved.nodeVec[i])) for i in eachindex(net.nodeVec)) < 1e-12
    @test maximum(abs(net.nodeVec[i]._va_deg - solved.nodeVec[i]._va_deg) for i in eachindex(net.nodeVec)) < 1e-10
  end)() end


  @testset "system frequency: meta.f_nom, the key, and the MATPOWER path" begin (function ()
    d = mktempdir()
    key_cfg(f; user_set = false) = SparlectraConfig(model = ModelConfig(nominal_frequency_hz = f), user_set_keys = user_set ? Set(["model.nominal_frequency_hz"]) : Set{String}())
    sp14 = abspath(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json"))
    vstate(n) = ([nd._vm_pu for nd in n.nodeVec], [nd._va_deg for nd in n.nodeVec])

    # round trip at 60 Hz: export, import, the net carries 60, and the
    # power flow is bit identical to the same export at 50 Hz (b in pu does
    # not depend on f; c1 = b/(2*pi*f) and back). sp_case14 has no line
    # charging; the Zeng case14 has six lines with c1 > 0.
    zeng = abspath(joinpath(pkgdir(Sparlectra), "data", "scf", "case14_zeng_p306_activeSet_A.scf.json"))
    f60 = ""
    net60 = nothing
    for (tag, file) in (("sp14", sp14), ("zeng", zeng))
      orig = importSCF(file)
      @test orig.nominal_frequency_hz == 50.0
      f50 = exportSCF(orig; file = joinpath(d, "$(tag)_50.scf.json"))
      src60 = importSCF(file)
      src60.nominal_frequency_hz = 60.0
      f60 = exportSCF(src60; file = joinpath(d, "$(tag)_60.scf.json"))
      net60 = src60
      r50 = Sparlectra.scf_json_parse(read(f50, String))
      r60 = Sparlectra.scf_json_parse(read(f60, String))
      @test (r50["sparlectra"]["meta"]["f_nom"], r60["sparlectra"]["meta"]["f_nom"]) == (50.0, 60.0)
      c50 = [row["c1"] for row in get(r50["data"], "line", Any[])]
      c60 = [row["c1"] for row in get(r60["data"], "line", Any[])]
      tag == "zeng" && @test count(>(0.0), c50) == 6
      @test all(isapprox.(c60, c50 .* (5 / 6); rtol = 1e-14))
      back50 = importSCF(f50)
      back60 = importSCF(f60)
      @test back60.nominal_frequency_hz == 60.0
      @test Sparlectra.createYBUS(net = back60, sparse = true) == Sparlectra.createYBUS(net = orig, sparse = true)
      @test runpf!(back60, 30, 1e-10, 0) == runpf!(back50, 30, 1e-10, 0)
      @test vstate(back60) == vstate(back50)
    end
    root60 = Sparlectra.scf_json_parse(read(f60, String))

    # the file outranks the key: a configured 60 does not move a 50 Hz file,
    # and a key nobody set explicitly gives no warning
    at50 = @test_logs min_level = Logging.Warn Sparlectra.build_net(read_scf_json(sp14); config = key_cfg(60.0))
    @test at50.nominal_frequency_hz == 50.0
    # a file with 60 and an explicitly set key 50: the file wins, with
    # exactly one warning that names both values
    case60 = read_scf_json(f60)
    won = @test_logs min_level = Logging.Warn (:warn, r"meta\.f_nom = 60\.0 Hz.*model\.nominal_frequency_hz = 50\.0 Hz") Sparlectra.build_net(case60; config = key_cfg(50.0; user_set = true))
    @test won.nominal_frequency_hz == 60.0
    # a file without f_nom takes the key, silently
    delete!(root60["sparlectra"]["meta"], "f_nom")
    nofreq = joinpath(d, "nofreq.scf.json")
    write(nofreq, Sparlectra.scf_json_string(root60))
    taken = @test_logs min_level = Logging.Warn Sparlectra.build_net(read_scf_json(nofreq); config = key_cfg(60.0; user_set = true))
    @test taken.nominal_frequency_hz == 60.0
    @test Sparlectra.build_net(read_scf_json(nofreq); config = key_cfg(50.0)).nominal_frequency_hz == 50.0

    # a value that is not a positive number is a named error on load
    for bad in (0.0, 0, -50.0, true, "50", nothing)
      broken = Sparlectra.scf_json_parse(read(sp14, String))
      broken["sparlectra"]["meta"]["f_nom"] = bad
      err = try
        Sparlectra.scf_to_net(broken)
        nothing
      catch e
        e
      end
      @test err isa ArgumentError
      @test err isa ArgumentError && occursin("meta.f_nom", err.msg)
    end

    # every shipped case states 50 Hz and imports with it under any key
    shipped = sort!(filter(f -> endswith(f, ".scf.json"), readdir(dirname(sp14); join = true)))
    @test length(shipped) >= 10
    for f in shipped
      root = Sparlectra.scf_json_parse(read(f, String))
      @test root["sparlectra"]["meta"]["f_nom"] == 50.0
      n50 = Sparlectra.build_net(read_scf_json(f); config = key_cfg(50.0))
      n60 = Sparlectra.build_net(read_scf_json(f); config = key_cfg(60.0))
      @test n50.nominal_frequency_hz == n60.nominal_frequency_hz == 50.0
      @test Sparlectra.createYBUS(net = n60, sparse = true) == Sparlectra.createYBUS(net = n50, sparse = true)
    end

    # a plain PGM file (no sparlectra block) follows the key: c1 > 0 gives
    # 6/5 times b at 60 Hz
    pgm = joinpath(d, "plain_c1.json")
    write(pgm, """
{"version": "1.0", "type": "input", "is_batch": false, "attributes": {},
 "data": {
  "node": [{"id": 1, "u_rated": 110000.0}, {"id": 2, "u_rated": 110000.0}],
  "line": [{"id": 3, "from_node": 1, "to_node": 2, "from_status": 1, "to_status": 1, "r1": 1.21, "x1": 9.68, "c1": 2.0e-7, "tan1": 0.0}],
  "source": [{"id": 4, "node": 1, "status": 1, "u_ref": 1.0, "u_ref_angle": 0.0}],
  "sym_load": [{"id": 5, "node": 2, "status": 1, "type": 0, "p_specified": 20000000.0, "q_specified": 5000000.0}]
 }
}
""")
    p50 = Sparlectra.build_net(read_scf_json(pgm); config = key_cfg(50.0))
    p60 = Sparlectra.build_net(read_scf_json(pgm); config = key_cfg(60.0; user_set = true))
    @test (p50.nominal_frequency_hz, p60.nominal_frequency_hz) == (50.0, 60.0)
    @test isapprox(only(p60.branchVec).b_pu / only(p50.branchVec).b_pu, 6 / 5; rtol = 1e-14)
    @test only(p60.branchVec).x_pu == only(p50.branchVec).x_pu

    # the export refuses a frequency that is not positive (the keyword, or
    # an adapter option such as DTFAdapterOptions(f_nom = 0.0)), instead
    # of writing c1 as NaN or negative
    for bad in (0.0, -60.0)
      err = try
        Sparlectra.net_to_scf(net60; f_nom = bad)
        nothing
      catch e
        e
      end
      @test err isa ArgumentError && occursin("f_nom", err.msg)
    end

    # strict PGM drops meta.f_nom and says so with the value
    @test_logs (:warn, r"system frequency \(f_nom = 60\.0 Hz\)") match_mode = :any exportSCF(net60; file = joinpath(d, "sp14_60.pgm.json"), strict_pgm = true)

    # MATPOWER carries no frequency: the key decides, the power flow is
    # bit identical at 50 and 60 Hz, and the conversion to SCF writes the
    # key value as meta.f_nom (c1 needs one)
    mfile = abspath(joinpath(dirname(@__DIR__), "data", "mpower", "warmup_casePST.m"))
    m50 = Sparlectra._import_sparlectra_net(mfile, nothing, key_cfg(50.0))
    m60 = Sparlectra._import_sparlectra_net(mfile, nothing, key_cfg(60.0))
    @test (m50.nominal_frequency_hz, m60.nominal_frequency_hz) == (50.0, 60.0)
    @test runpf!(m60, 30, 1e-10, 0) == runpf!(m50, 30, 1e-10, 0)
    @test vstate(m60) == vstate(m50)
    mpc = SparlectraAdapters.MatpowerIO.read_case(mfile; legacy_compat = true)
    conv = SparlectraAdapters.convert_case(MatpowerAdapter(), mpc, SparlectraAdapters.matpower_adapter_options(key_cfg(60.0)))
    @test conv.sparlectra.meta["f_nom"] == 60.0
    @test Sparlectra.build_net(conv; config = key_cfg(60.0)).nominal_frequency_hz == 60.0
  end)() end

  @testset "controllers round-trip through the declarative schema" begin (function ()
    # FACTS is what PGM cannot express at all; the case format carries the
    # controllers in the control.controllers schema verbatim, and the
    # reader instantiates them through applyConfiguredControllers!
    net = _scf_test_net()
    addSeriesReactanceControl!(net; fromBus = "3", toBus = "4", p_target_mw = 35.0, x_min_pu = 0.003, x_max_pu = 0.02, name = "tcsc_3_4", priority = 2)
    restoreBaseImpedances!(net)
    d = mktempdir()
    f = exportSCF(net; file = joinpath(d, "ctrl.scf.json"))
    entry = Sparlectra.scf_json_parse(read(f, String))["sparlectra"]["components"]["controllers"]["tcsc_3_4"]
    # the entry uses the same type name and keyword names as the YAML form
    @test entry["type"] == "series_reactance"
    @test entry["from_bus"] == "3" && entry["to_bus"] == "4"
    @test entry["p_target_mw"] == 35.0
    @test entry["x_min_pu"] == 0.003 && entry["x_max_pu"] == 0.02
    # the outer-loop rank is written when set (rank 0 stays out of the file)
    @test entry["priority"] == 2
    back = importSCF(f)
    c1 = only(collect_outer_controllers(net))
    c2 = only(collect_outer_controllers(back))
    @test c2.name == c1.name
    @test c2.p_target_mw == c1.p_target_mw
    @test (c2.x_min_pu, c2.x_max_pu) == (c1.x_min_pu, c1.x_max_pu)
    @test c2.limit_mode == c1.limit_mode
    @test c2.priority == c1.priority == 2
    restoreBaseImpedances!(back)
    @test read(exportSCF(back; file = joinpath(d, "ctrl2.scf.json")), String) == read(f, String)

    # the control range of a tap controller travels with it: a
    # configuration narrows the range of the Moorau controller of the
    # shipped sp_case14, export writes tap_min/tap_max, import restores
    # them, and a controller without a range writes neither key
    tnet = importSCF(abspath(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")))
    tctrl = only(Sparlectra.tap_controllers(tnet))
    tf0 = exportSCF(tnet; file = joinpath(d, "tap0.scf.json"))
    c0 = Sparlectra.scf_json_parse(read(tf0, String))["sparlectra"]["components"]["controllers"]
    @test !any(v -> haskey(v, "tap_min") || haskey(v, "tap_max"), values(c0))
    range_entry = Dict{String,Any}("type" => "power_transformer", "name" => "tap_range", "trafo" => tctrl.trafo, "mode" => "voltage", "tap_min" => 1.0, "tap_max" => 1.05)
    @test applyConfiguredControllers!(tnet, ControlConfig(enabled = true, controllers = Any[range_entry])) == 0
    tf = exportSCF(tnet; file = joinpath(d, "tap.scf.json"))
    tentry = only(v for v in values(Sparlectra.scf_json_parse(read(tf, String))["sparlectra"]["components"]["controllers"]) if v["type"] == "power_transformer")
    @test (tentry["tap_min"], tentry["tap_max"]) == (1.0, 1.05)
    tback = only(Sparlectra.tap_controllers(importSCF(tf)))
    @test (tback.tap_min, tback.tap_max) == (1.0, 1.05)

    # Voltage-dependent control travels in extra.<machine> as its points,
    # its interpolation mode and its limits. Before
    # that, exporting a network with a Q(U) machine and reading it back lost
    # the control silently. sp_case14 is the base because warmup_casePST
    # carries active links, which the solver refuses next to voltage-
    # dependent injections.
    qnet = importSCF(abspath(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")))
    qu = QUController(make_characteristic([(0.95, 0.30), (1.00, 0.0), (1.05, -0.20)]; interpolation = :spline); qmin_MVAr = -50.0, qmax_MVAr = 50.0, sbase_MVA = qnet.baseMVA)
    pu = PUController(make_characteristic([(0.90, 0.10), (1.10, 0.10)]); pmin_MW = 0.0, pmax_MW = 20.0, sbase_MVA = qnet.baseMVA)
    addProsumer!(net = qnet, busName = "Ilmrode_110", type = "SYNCHRONOUSMACHINE", p = 10.0, q = 0.0, qu_controller = qu, pu_controller = pu)
    @test validate!(net = qnet)[1]
    qf = exportSCF(qnet; file = joinpath(d, "qu.scf.json"))
    qroot = Sparlectra.scf_json_parse(read(qf, String))
    qentry = only(v for v in values(qroot["sparlectra"]["extra"]) if haskey(v, "qu_control"))
    @test qentry["qu_control"]["points"] == [[0.95, 0.30], [1.0, 0.0], [1.05, -0.20]]
    @test qentry["qu_control"]["interpolation"] == "spline"
    @test qentry["qu_control"]["qmin_mvar"] == -50.0 && qentry["qu_control"]["qmax_mvar"] == 50.0
    # linear is the default and is not written, like every other default
    @test !haskey(qentry["pu_control"], "interpolation")
    @test qentry["pu_control"]["pmin_mw"] == 0.0 && qentry["pu_control"]["pmax_mw"] == 20.0
    @test !haskey(qentry, "pq_gen_controller")
    qback = importSCF(qf)
    qps = only(filter(has_qu_controller, qback.prosumpsVec))
    @test qps.quController.characteristic.points == qu.characteristic.points
    @test qps.quController.characteristic.interpolation === :spline
    @test (qps.quController.qmin_pu, qps.quController.qmax_pu) == (qu.qmin_pu, qu.qmax_pu)
    @test qps.puController.characteristic.points == pu.characteristic.points
    @test (qps.puController.pmin_pu, qps.puController.pmax_pu) == (pu.pmin_pu, pu.pmax_pu)
    runpf!(qnet, 30, 1e-10, 0)
    runpf!(qback, 30, 1e-10, 0)
    @test maximum(abs(getNodeVm(qnet.nodeVec[i]) - getNodeVm(qback.nodeVec[i])) for i in eachindex(qnet.nodeVec)) < 1e-9
    @test read(exportSCF(qback; file = joinpath(d, "qu2.scf.json")), String) == read(qf, String)

    # the file is validated when it is read, by component name, not when
    # it is solved
    text = read(qf, String)
    # the writer puts one point per line; the block is matched as a whole
    qu_points = r"\"points\": \[\s*\[0\.95, 0\.3\],\s*\[1\.0, 0\.0\],\s*\[1\.05, -0\.2\]\s*\]"
    @test occursin(qu_points, text)
    broken = (
      ("one point", replace(text, qu_points => "\"points\": [[1.0, 0.0]]")),
      ("unknown mode", replace(text, "\"interpolation\": \"spline\"" => "\"interpolation\": \"cubic\"")),
      ("limits crossed", replace(text, "\"qmin_mvar\": -50.0" => "\"qmin_mvar\": 60.0")),
      ("voltages not increasing", replace(text, qu_points => "\"points\": [[1.0, 0.3], [0.95, 0.0], [1.05, -0.2]]")),
    )
    for (label, content) in broken
      @test content != text
      bf = joinpath(d, "broken.scf.json")
      write(bf, content)
      @test_throws ArgumentError importSCF(bf)
      err = try; importSCF(bf); nothing; catch e; e; end
      @test occursin("SCF: ", sprint(showerror, err))
    end

    # The MATPOWER converter's constant controllers (a PQ-bus generator's
    # limits) keep their short form: the flag, not an object, so every
    # existing case file written from MATPOWER stays byte for byte. The
    # shipped MATPOWER cases in the checkout have no PQ-bus generator, so
    # the case is built here.
    write(joinpath(d, "case_pq.m"), """
function mpc = case_pq
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1.0 0 110 1 1.1 0.9;
2 1 40 15 0 0 1 1.0 0 110 1 1.1 0.9;
3 1 30 10 0 0 1 1.0 0 110 1 1.1 0.9;
];
mpc.gen = [
1 100 0 300 -300 1.02 100 1 300 0;
2 20 5 30 -30 1.0 100 1 50 0;
];
mpc.branch = [
1 2 0.01 0.05 0.0 999 999 999 0 0 1 -360 360;
2 3 0.01 0.05 0.0 999 999 999 0 0 1 -360 360;
];
""")
    mnet = _se_case_net(joinpath(d, "case_pq.m"), Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true))
    @test count(has_qu_controller, mnet.prosumpsVec) == 1 && count(has_pu_controller, mnet.prosumpsVec) == 1
    mf = exportSCF(mnet; file = joinpath(d, "pq.scf.json"))
    mextra = values(Sparlectra.scf_json_parse(read(mf, String))["sparlectra"]["extra"])
    @test count(v -> get(v, "pq_gen_controller", false) === true, mextra) == 1
    @test count(v -> haskey(v, "qu_control") || haskey(v, "pu_control"), mextra) == 0
    mback = importSCF(mf)
    @test count(has_qu_controller, mback.prosumpsVec) == 1
    @test read(exportSCF(mback; file = joinpath(d, "pq2.scf.json")), String) == read(mf, String)

    # two entries on one transformer with disjoint actuators (ratio for U,
    # phase for P) are two controllers: the existence check of the
    # declarative path took the second for a repeat of the first. sp_case6tap
    # holds U Kreuzau_110 and P over T1 with T1 and U Lindenau_20 with T3; a
    # second apply adds nothing, the outer loop settles inside the deadbands
    # and the controllers survive a write and read
    c6 = importSCF(abspath(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case6tap.scf.json")))
    @test length(Sparlectra.tap_controllers(c6)) == 3
    entries6 = Sparlectra.scf_json_parse(read(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case6tap.scf.json"), String))["sparlectra"]["components"]["controllers"]
    @test Sparlectra._scf_apply_controllers!(c6, entries6; branch_by_name = Dict("T1_Nordwerk_Kreuzau" => 5, "T3_Mittelbach_Lindenau" => 7)) == 0
    f6c = exportSCF(c6; file = joinpath(d, "case6tap.scf.json"))
    c6b = importSCF(f6c)
    @test length(Sparlectra.tap_controllers(c6b)) == 3
    @test read(exportSCF(c6b; file = joinpath(d, "case6tap2.scf.json")), String) == read(f6c, String)
    res6 = redirect_stdout(() -> run_control!(c6), devnull)
    @test res6.status === :converged
    row(n) = only(r for r in res6.controllers if r.controller_name == n)
    @test abs(row("T1_Nordwerk_Kreuzau OLTC").achieved_vm_pu - 1.0) <= 0.01
    @test abs(row("T3_Mittelbach_Lindenau OLTC").achieved_vm_pu - 1.0) <= 0.01
    @test abs(row("T1_Nordwerk_Kreuzau PST").achieved_p_mw - 60.0) <= 4.0
  end)() end

  return nothing
end
