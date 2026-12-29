# Copyright 2023–2026 Udo Schmitz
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

# file: lib/SparlectraAdapters/test/test_matpower_metadata.jl
# purpose: tests MATPOWER parsing and metadata import/export: tokenizer and
#          comment-stripping edge cases, the Sparlectra transformer-loss
#          extension, write_solution, and the tap-changer-model marker
function _metadata_case(; branch_kind = ["L"], dcline = nothing)
  return SparlectraAdapters.MatpowerIO.MatpowerCase(
    "metadata_case",
    100.0,
    [2 1 0.0 0.0 0.0 0.0 1 1.0 0.0 110.0 1 1.1 0.9;
     1 3 0.0 0.0 0.0 0.0 1 1.0 0.0 110.0 1 1.1 0.9],
    [1 10.0 0.0 100.0 -100.0 1.0 100.0 1 100.0 0.0 0 0 0 0 0 0 0 0 0 0 0],
    [1 2 0.01 0.05 0.0 100.0 0.0 0.0 0.0 0.0 1 -60.0 60.0],
    nothing,
    ["LoadBus", "SlackBus"],
    ["L1 SlackBus -> LoadBus"],
    branch_kind,
    ["L1 SlackBus -> LoadBus"],
    dcline,
  )
end

# Y-bus of the mpc.branch rows of a written file with plain MATPOWER
# semantics: TAP (column 9) is the ratio, SHIFT (column 10) the shift in
# degrees, TAP 0 means 1; only the transformer conductance comes from the
# Sparlectra loss block, MATPOWER has no column for it (#513)
function _mp_rows_ybus(path::AbstractString)
  mpc = SparlectraAdapters.MatpowerIO.read_case_m(path; legacy_compat = false)
  g = Dict{Int,Float64}()
  if mpc.sparlectra !== nothing
    for row in mpc.sparlectra.transformer_losses
      g[Int(row.branch_row)] = Float64(row.g_pu)
    end
  end
  n = size(mpc.bus, 1)
  Y = zeros(ComplexF64, n, n)
  for b in eachrow(mpc.bus)
    Y[Int(b[1]), Int(b[1])] += (b[5] + im * b[6]) / mpc.baseMVA
  end
  for (r, l) in enumerate(eachrow(mpc.branch))
    l[11] == 0.0 && continue
    f, t = Int(l[1]), Int(l[2])
    ys = 1 / (l[3] + im * l[4])
    ysh = (get(g, r, 0.0) + im * l[5]) / 2
    tap = (l[9] == 0.0 ? 1.0 : l[9]) * cis(deg2rad(l[10]))
    Y[f, f] += (ys + ysh) / abs2(tap)
    Y[t, t] += ys + ysh
    Y[f, t] -= ys / conj(tap)
    Y[t, f] -= ys / tap
  end
  return Y
end

function run_matpower_metadata_tests()
  @testset "Newline-separated matrix rows (RTS-GMLC style)" begin (function ()
    # MATLAB accepts bare newlines as matrix row separators; official MATPOWER
    # cases terminate rows with ';' but e.g. RTS-GMLC does not. Splitting on
    # ';' alone silently collapsed such matrices into a single row.
    mktempdir() do dir
      path = joinpath(dir, "case_newline_rows.m")
      write(path, """
function mpc = case_newline_rows
mpc.version = '2';
mpc.baseMVA = 100.0;
mpc.bus = [
\t1\t3\t0.0\t0.0\t0.0\t0.0\t1\t1.0\t0.0\t110.0\t1\t1.05\t0.95
\t2\t1\t10.0\t3.0\t0.0\t0.0\t1\t1.0\t0.0\t110.0\t1\t1.05\t0.95
];
mpc.gen = [
\t1\t10.0\t3.0\t99\t-99\t1.0\t100.0\t1\t99\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0
];
mpc.branch = [
\t1\t2\t0.01\t0.1\t0.0\t100\t100\t100\t0.0\t0.0\t1\t-360\t360
];
""")
      mpc = SparlectraAdapters.MatpowerIO.read_case_m(path; legacy_compat = false)
      @test size(mpc.bus) == (2, 13)
      @test size(mpc.gen) == (1, 21)
      @test size(mpc.branch) == (1, 13)
      @test mpc.bus[2, 1] == 2.0
      @test mpc.bus[2, 3] == 10.0
      # Mixed style (';' plus newlines) keeps working unchanged.
      net = createNetFromMatPowerFile(filename = path)
      @test length(net.nodeVec) == 2
    end

    # MATLAB comments: '%' up to the line end, also in CRLF files and after
    # multibyte characters
    strip_comments = SparlectraAdapters.MatpowerIO._strip_matlab_comments
    @test strip_comments("no comments\nat all\n") === "no comments\nat all\n"
    @test strip_comments("abc%x\ndef\n") == "abc\ndef\n"
    @test strip_comments("abc%x\r\ndef\n") == "abc\ndef\n"
    @test strip_comments("%full line\nkeep\n") == "\nkeep\n"
    @test strip_comments("tail%no newline") == "tail"
    @test strip_comments("a%%b\nc%d") == "a\nc"
    @test strip_comments("ümläut%kommentar\nzeile") == "ümläut\nzeile"

    mktempdir() do dir
      path = joinpath(dir, "case_tokenizer_edges.m")
      write(path, """
function mpc = case_tokenizer_edges
mpc.version = '2';
mpc.baseMVA = 100.0; % inline comment after statement
% full-line comment
mpc.bus = [
\t1\t3\t0.0\t0.0\t0.0\t0.0\t1\t1.0\t0.0\t110.0\t1\t1.05\t0.95; % row comment

\t2\t1\t10.0\t3.0\t0.0\t0.0\t1\t1.0\t0.0\t110.0\t1\t1.05\t0.95
\t3\t1\t5.0\t1.0\t0.0\t0.0\t1\t1.0\t0.0\t110.0\t1\t1.05\t0.95\t99.0\t88.0
\t4\t1\t2.0
];
mpc.gen = [
\t1\t10.0\t3.0\t99\t-99\t1.0\t100.0\t1\t99\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0\t0
];
mpc.branch = [
\t1\t2\t0.01\t0.1\t0.0\t100\t100\t100\t0.0\t0.0\t1\t-360\t360;
\t2\t3\t0.01\t0.1\t0.0\t100\t100\t100\t0.0\t0.0\t1\t-360\t360;
\t3\t4\t0.01\t0.1\t0.0\t100\t100\t100\t0.0\t0.0\t1\t-360\t360
];
mpc.gencost = [
\t2\t0\t0\t3\t0.1\t5.0\t0.0;
\t2\t0\t0\t2\t4.0\t0.0
];
""")
      mpc = SparlectraAdapters.MatpowerIO.read_case_m(path; legacy_compat = false)
      # blank line + comment-only rows ignored; short row zero-padded;
      # overlong row truncated to the fixed 13 columns
      @test size(mpc.bus) == (4, 13)
      @test mpc.bus[3, 13] == 0.95
      @test mpc.bus[4, 3] == 2.0
      @test mpc.bus[4, 4] == 0.0
      # auto-width block: ragged rows padded with 0.0 to maxcols
      @test size(mpc.gencost) == (2, 7)
      @test mpc.gencost[2, 5] == 4.0
      @test mpc.gencost[2, 7] == 0.0
    end
  end)() end

  @testset "MATPOWER metadata import" begin (function ()
    mktempdir() do dir
      path = joinpath(dir, "case_meta.m")
      write(path, """
function mpc = case_meta
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
2 1 0 0 0 0 1 1 0 110 1 1.1 0.9;
1 3 0 0 0 0 1 1 0 110 1 1.1 0.9;
];
mpc.gen = [
1 10 0 100 -100 1 100 1 100 0 0 0 0 0 0 0 0 0 0 0 0;
];
mpc.branch = [
1 2 0.01 0.05 0 100 0 0 0 0 1 -60 60;
];
mpc.bus_name = {
'LoadBus';
'SlackBus';
};
mpc.branch_name = {
'L1 SlackBus -> LoadBus';
};
mpc.branch_kind = {
'T';
};
mpc.for001_contingencies = {
'L1 SlackBus -> LoadBus';
};
mpc.dcline = [
1 2 1 100 0 0 0 1 1 0 200 -50 50 -50 50 2 0.01;
2 1 0 50 49 0 0 1 1 0 200;
];
""")
      mpc_unsorted = SparlectraAdapters.MatpowerIO.read_case_m(path; legacy_compat = false)
      @test mpc_unsorted.bus_name == ["LoadBus", "SlackBus"]
      @test mpc_unsorted.branch_name == ["L1 SlackBus -> LoadBus"]
      @test mpc_unsorted.branch_kind == ["T"]
      @test mpc_unsorted.for001_contingencies == ["L1 SlackBus -> LoadBus"]
      @test size(mpc_unsorted.dcline) == (2, 17)
      mpc_sorted = SparlectraAdapters.MatpowerIO.legacy_sort_bus(mpc_unsorted)
      @test mpc_sorted.bus[:, 1] == [1.0, 2.0]
      @test mpc_sorted.bus_name == ["SlackBus", "LoadBus"]
      @test SparlectraAdapters.MatpowerIO.for001_contingency_branch_indices(mpc_sorted) == [1]
    end

    mpc = SparlectraAdapters.MatpowerIO.legacy_sort_bus(_metadata_case())
    net_default = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc)
    @test haskey(net_default.busDict, "1")
    @test haskey(net_default.busDict, "2")
    # Regression: a local loop variable used to build bus_original_name_by_orig
    # from mpc.bus_name shared its name with the outer case-name variable, so
    # net.name ended up as the last bus's original name (e.g. "LoadBus")
    # instead of the case name, whenever mpc.bus_name metadata was present
    # (independent of apply_bus_names).
    @test net_default.name == "metadata_case"

    net_named = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc, apply_bus_names = true, apply_branch_names = true)
    @test net_named.name == "metadata_case"
    @test haskey(net_named.busDict, "SlackBus")
    @test haskey(net_named.busDict, "LoadBus")
    @test net_named.busOrigIdxDict[net_named.busDict["SlackBus"]] == 1
    @test first(values(net_named.matpower_branch_metadata)).orig_name == "L1 SlackBus -> LoadBus"
    @test net_named.for001Contingencies == ["L1 SlackBus -> LoadBus"]

    net_heuristic = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc, apply_bus_names = true, apply_branch_kind = false)
    @test length(net_heuristic.linesAC) == 1
    @test length(net_heuristic.trafos) == 0
    net_kind = SparlectraAdapters.createNetFromMatPowerCase(mpc = _metadata_case(branch_kind = ["T"]), apply_bus_names = true, apply_branch_kind = true)
    @test length(net_kind.linesAC) == 0
    @test length(net_kind.trafos) == 1

    # missing bus_name with apply_bus_names (0.60.0): the fallback warns once
    # per case and process, a repeated import of the same case logs it at
    # debug level only (the Web UI imports a case for the start page and for
    # every run), a different case warns again. Case names unique to this
    # check, so no earlier import has used up the warning.
    nobus(case) = SparlectraAdapters.MatpowerIO.MatpowerCase(case, mpc.baseMVA, mpc.bus, mpc.gen, mpc.branch, nothing, nothing)
    fallback = (:warn, r"bus_name metadata missing")
    @test_logs fallback match_mode = :any SparlectraAdapters.createNetFromMatPowerCase(mpc = nobus("bus_name_once_a"), apply_bus_names = true)
    @test_logs min_level = Logging.Warn SparlectraAdapters.createNetFromMatPowerCase(mpc = nobus("bus_name_once_a"), apply_bus_names = true)
    @test_logs (:debug, r"bus_name metadata missing") match_mode = :any min_level = Logging.Debug SparlectraAdapters.createNetFromMatPowerCase(mpc = nobus("bus_name_once_a"), apply_bus_names = true)
    @test_logs fallback match_mode = :any SparlectraAdapters.createNetFromMatPowerCase(mpc = nobus("bus_name_once_b"), apply_bus_names = true)

    # line or transformer without a branch kind (0.60.0): TAP 0 or exactly 1,
    # SHIFT 0 and one voltage level is a line (case6495rte writes TAP 1 on
    # every line); TAP 1 between 110 and 20 kV is a transformer with ratio 1,
    # TAP 1 with a shift and any other TAP are transformers. Both readers
    # agree, an explicit kind still wins, and the Y-bus equals the one of the
    # rows with plain MATPOWER semantics (the kind changes no admittance).
    mktempdir() do dir
      path_kind = joinpath(dir, "kind_rule.m")
      write(path_kind, """
      function mpc = kind_rule
      mpc.version = '2';
      mpc.baseMVA = 100;
      mpc.bus = [
      1 3 0 0 0 0 1 1.0 0 110 1 1.1 0.9;
      2 1 20 5 0 0 1 1.0 0 110 1 1.1 0.9;
      3 1 10 2 0 0 1 1.0 0 20 1 1.1 0.9;
      ];
      mpc.gen = [
      1 30 0 100 -100 1.0 100 1 100 0 0 0 0 0 0 0 0 0 0 0 0;
      ];
      mpc.branch = [
      1 2 0.01 0.05 0.02 100 0 0 1 0 1 -360 360;
      2 3 0.005 0.08 0 100 0 0 1 0 1 -360 360;
      1 2 0.01 0.06 0 100 0 0 1 2 1 -360 360;
      1 2 0.02 0.07 0.01 100 0 0 0 0 1 -360 360;
      1 2 0.01 0.05 0 100 0 0 0.98 0 1 -360 360;
      ];
      """)
      cfg_kind = Sparlectra.active_sparlectra_config()
      net_dir = SparlectraAdapters.createNetFromMatPowerFile(filename = path_kind)
      net_conv = Sparlectra.build_net(SparlectraAdapters.convert_case(SparlectraAdapters.MatpowerAdapter(), SparlectraAdapters.MatpowerIO.read_case(path_kind; legacy_compat = true), SparlectraAdapters.matpower_adapter_options(cfg_kind)); config = cfg_kind)
      for n in (net_dir, net_conv)
        @test [br.ratio != 0.0 for br in n.branchVec] == [false, true, true, false, true]
        @test n.branchVec[2].ratio == 1.0
        @test maximum(abs.(Matrix(createYBUS(net = n, sparse = true)) .- _mp_rows_ybus(path_kind))) <= 1e-12
      end
      # an explicit kind overrides the rule in both directions
      mpc_kind = SparlectraAdapters.MatpowerIO.read_case(path_kind)
      mpc_kind = SparlectraAdapters.MatpowerIO.MatpowerCase(mpc_kind.name, mpc_kind.baseMVA, mpc_kind.bus, mpc_kind.gen, mpc_kind.branch, nothing, nothing, nothing, ["T", "T", "T", "L", "T"], nothing, nothing)
      net_k = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_kind, apply_branch_kind = true)
      @test [br.ratio != 0.0 for br in net_k.branchVec] == [true, true, true, false, true]
    end

    @testset "Sparlectra transformer-loss extension" begin (function ()
      net_loss = Sparlectra.Net(name = "loss_extension", baseMVA = 100.0)
      Sparlectra.addBus!(net = net_loss, busName = "FROM", vn_kV = 110.0, oBusIdx = 1)
      Sparlectra.addBus!(net = net_loss, busName = "TO", vn_kV = 110.0, oBusIdx = 2)
      Sparlectra.addProsumer!(net = net_loss, busName = "FROM", type = "GENERATOR", p = 0.0, q = 0.0, referencePri = "FROM", vm_pu = 1.0)
      Sparlectra._addPIModelTrafo_by_idx!(net = net_loss, from = 1, to = 2, r_pu = 0.01, x_pu = 0.05, b_pu = -0.002, g_pu = 0.005, status = 1, ratedS = 100.0, ratio = 1.0, shift_deg = 0.0)
      net_loss.matpower_branch_metadata[1] = (
        orig_name = "T1A FROM -> TO",
        source_label = "T1A",
        orig_kind = :transformer,
        orig_index = 1,
        dtf_kind = 'T',
        u_ref_kV = 110.0,
        from_bus_vn_kV = 110.0,
        to_bus_vn_kV = 110.0,
        r_ohm = 1.21,
        x_ohm = 6.05,
        g_s = 4.132231404958678e-5,
        b_s = -1.652892561983471e-5,
        g_pu = 0.005,
        b_pu = -0.002,
        active_no_load_g_pu = 0.005,
        transformer_loss_allocation = :native_branch_pi,
        tap_ratio = 1.0,
        actual_tap_step = 0,
        max_tap_step = 9,
        phase_shift_deg = 0.0,
      )
      @test net_loss.branchVec[1].g_pu ≈ 0.005
      @test only(net_loss.trafos).side1.g ≈ 0.005
      @test Sparlectra.getTrafoRXBG(only(net_loss.trafos).side1)[4] ≈ 0.005
      @test Sparlectra.getTrafoRXBG_pu(only(net_loss.trafos).side1, 110.0, 100.0)[4] ≈ 0.005
      @test Sparlectra.bus_shunt_totals_pu(net_loss).total_g_pu ≈ 0.0
      mktempdir() do dir
        path = joinpath(dir, "loss_extension.m")
        SparlectraAdapters.writeMatpowerCasefile(net_loss, path; write_solution = false)
        txt = read(path, String)
        @test occursin("SPARLECTRA EXTENSION WARNING", txt)
        @test occursin("mpc.sparlectra.format_version = 1;", txt)
        @test occursin("mpc.sparlectra.transformer_losses", txt)
        mpc_loss = SparlectraAdapters.MatpowerIO.read_case_m(path; legacy_compat = false)
        @test mpc_loss.sparlectra !== nothing
        @test length(mpc_loss.sparlectra.transformer_losses) == 1
        net_roundtrip = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_loss, apply_bus_names = true, apply_branch_names = true, apply_branch_kind = true)
        @test net_roundtrip.branchVec[1].g_pu ≈ 0.005
        @test only(net_roundtrip.trafos).side1.g ≈ 0.005
        @test Sparlectra.bus_shunt_totals_pu(net_roundtrip).total_g_pu ≈ 0.0
        @test only(values(net_roundtrip.matpower_branch_metadata)).transformer_loss.g_pu ≈ 0.005
        path2 = joinpath(dir, "loss_extension_roundtrip.m")
        SparlectraAdapters.writeMatpowerCasefile(net_roundtrip, path2; write_solution = false)
        mpc_loss2 = SparlectraAdapters.MatpowerIO.read_case_m(path2; legacy_compat = false)
        @test length(mpc_loss2.sparlectra.transformer_losses) == 1
        net_roundtrip2 = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_loss2, apply_bus_names = true, apply_branch_names = true, apply_branch_kind = true)
        @test net_roundtrip2.branchVec[1].g_pu ≈ 0.005
        @test only(net_roundtrip2.trafos).side1.g ≈ 0.005
        @test Sparlectra.bus_shunt_totals_pu(net_roundtrip2).total_g_pu ≈ 0.0
      end
    end)() end

    @testset "Sparlectra links extension (busbar coupler)" begin (function ()
      mktempdir() do dir
        # Bus 2 carries the load but has no branch: it is fed only through
        # the closed impedance-less link onto busbar bus 3, so the test
        # covers the galvanic link contraction end to end.
        path = joinpath(dir, "case_link.m")
        write(path, """
function mpc = case_link
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1 0 110 1 1.1 0.9;
2 1 40 10 0 0 1 1 0 110 1 1.1 0.9;
3 1 0 0 0 0 1 1 0 110 1 1.1 0.9;
];
mpc.gen = [
1 50 0 100 -100 1 100 1 100 0 0 0 0 0 0 0 0 0 0 0 0;
];
mpc.branch = [
1 3 0.01 0.05 0 100 0 0 0 0 1 -360 360;
];
mpc.sparlectra = struct();
mpc.sparlectra.format_version = 1;
mpc.sparlectra.links = [
2 3 1;
];
""")
        mpc_link = SparlectraAdapters.MatpowerIO.read_case_m(path; legacy_compat = false)
        @test mpc_link.sparlectra !== nothing
        @test mpc_link.sparlectra.links == [2.0 3.0 1.0]

        net_link = SparlectraAdapters.createNetFromMatPowerFile(filename = path)
        @test length(net_link.linkVec) == 1
        l = only(net_link.linkVec)
        @test l.status == 1
        @test Set([Int(l.fromBus), Int(l.toBus)]) == Set([net_link.busDict["2"], net_link.busDict["3"]])

        _, erg = runpf!(net_link, 30, 1e-8, 0)
        @test erg == 0
        # closed link => the two buses are one electrical node
        @test Sparlectra.get_bus_vm_pu(net_link, "2") ≈ Sparlectra.get_bus_vm_pu(net_link, "3") atol = 1e-12

        path2 = joinpath(dir, "case_link_roundtrip.m")
        SparlectraAdapters.writeMatpowerCasefile(net_link, path2; write_solution = false)
        txt = read(path2, String)
        @test occursin("mpc.sparlectra.links", txt)
        net_link2 = SparlectraAdapters.createNetFromMatPowerFile(filename = path2)
        @test length(net_link2.linkVec) == 1
        @test only(net_link2.linkVec).status == 1

        # the fourth column is the current limit in kA, 0 is none
        @test l.iMax_kA === nothing
        setLinkLimit!(l, 0.63)
        SparlectraAdapters.writeMatpowerCasefile(net_link, path2; write_solution = false)
        @test only(SparlectraAdapters.createNetFromMatPowerFile(filename = path2).linkVec).iMax_kA == 0.63
        write(path2, replace(read(path, String), "2 3 1;" => "2 3 1 0;"))
        @test only(SparlectraAdapters.createNetFromMatPowerFile(filename = path2).linkVec).iMax_kA === nothing

        # malformed block: wrong column count must be rejected, not guessed
        bad = joinpath(dir, "case_link_bad.m")
        write(bad, replace(read(path, String), "2 3 1;" => "2 3;"))
        @test_throws ArgumentError SparlectraAdapters.MatpowerIO.read_case_m(bad; legacy_compat = false)
      end
    end)() end


    # one active row (status 1 in column 3) counts as active
    @test SparlectraAdapters.MatpowerIO.matpower_dcline_diagnostics((; dcline = [1 2 1 10 9 0 0 1 1 0 100]))["matpower_dcline_active_count"] == 1
    dcline = [1.0 2.0 1.0 100.0 0.0 4.0 5.0 1.0 1.0 0.0 200.0 -50.0 50.0 -50.0 50.0 2.0 0.01]
    mpc_dcline = SparlectraAdapters.MatpowerIO.legacy_sort_bus(_metadata_case(dcline = dcline))
    @test_throws SparlectraAdapters.MatpowerIO.UnsupportedMatpowerDclineError SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_dcline, matpower_dcline_mode = :reject_active)
    net_dcline = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_dcline, apply_bus_names = true, matpower_dcline_mode = :pf_injections)
    meta = only(net_dcline.matpowerDclineMetadata)
    @test meta.pf_mw == 100.0
    @test meta.input_pt_mw == 0.0
    @test meta.effective_pt_mw == 97.0
    @test meta.pt_mw == 97.0
    @test meta.loss_mw == 3.0
    @test meta.qf_mvar == 4.0
    @test meta.qt_mvar == 5.0
    @test meta.vf_pu == 1.0
    @test meta.vt_pu == 1.0
    @test meta.qminf_mvar == -50.0
    @test meta.qmaxf_mvar == 50.0
    @test meta.qmint_mvar == -50.0
    @test meta.qmaxt_mvar == 50.0
    @test meta.from_voltage_controlled === false
    @test meta.to_voltage_controlled === true
    @test net_dcline.prosumpsVec[meta.from_prosumer].pVal == -100.0
    @test net_dcline.prosumpsVec[meta.to_prosumer].pVal == 97.0
    @test net_dcline.prosumpsVec[meta.from_prosumer].qVal == 4.0
    @test net_dcline.prosumpsVec[meta.to_prosumer].qVal == 5.0
    @test net_dcline.prosumpsVec[meta.from_prosumer].minQ == -50.0
    @test net_dcline.prosumpsVec[meta.to_prosumer].maxQ == 50.0
    @test Sparlectra.getNodeType(net_dcline.nodeVec[net_dcline.busDict["SlackBus"]]) == Sparlectra.Slack
    @test Sparlectra.getNodeType(net_dcline.nodeVec[net_dcline.busDict["LoadBus"]]) == Sparlectra.PV

    inactive = [1.0 2.0 0.0 100.0 99.0]
    net_inactive = SparlectraAdapters.createNetFromMatPowerCase(mpc = SparlectraAdapters.MatpowerIO.legacy_sort_bus(_metadata_case(dcline = inactive)), matpower_dcline_mode = :reject_active)
    @test isempty(net_inactive.matpowerDclineMetadata)

    short_dcline = [1.0 2.0 1.0 25.0 24.0 1.5 2.5 1.01 1.02 0.0 100.0 -8.0 9.0 -6.0 7.0]
    net_short = SparlectraAdapters.createNetFromMatPowerCase(mpc = SparlectraAdapters.MatpowerIO.legacy_sort_bus(_metadata_case(dcline = short_dcline)), apply_bus_names = true, matpower_dcline_mode = :pf_injections)
    short_meta = only(net_short.matpowerDclineMetadata)
    @test short_meta.input_pt_mw == 24.0
    @test short_meta.effective_pt_mw == 24.0
    @test short_meta.loss0_mw == 0.0
    @test short_meta.loss1 == 0.0
    @test net_short.prosumpsVec[short_meta.from_prosumer].pVal == -25.0
    @test net_short.prosumpsVec[short_meta.to_prosumer].pVal == 24.0

    unknown_dcline = [1.0 999.0 1.0 25.0 24.0]
    @test_throws ArgumentError SparlectraAdapters.createNetFromMatPowerCase(mpc = SparlectraAdapters.MatpowerIO.legacy_sort_bus(_metadata_case(dcline = unknown_dcline)), matpower_dcline_mode = :pf_injections)

    isolated_case = SparlectraAdapters.MatpowerIO.MatpowerCase(
      "isolated_dcline_case",
      100.0,
      [1 3 0.0 0.0 0.0 0.0 1 1.0 0.0 110.0 1 1.1 0.9;
       2 4 0.0 0.0 0.0 0.0 1 1.0 0.0 110.0 1 1.1 0.9],
      [1 10.0 0.0 100.0 -100.0 1.0 100.0 1 100.0 0.0 0 0 0 0 0 0 0 0 0 0 0],
      zeros(0, 13),
      nothing,
      nothing,
      nothing,
      nothing,
      nothing,
      [1.0 2.0 1.0 5.0 4.0 0.0 0.0 1.0 1.03],
    )
    net_isolated = SparlectraAdapters.createNetFromMatPowerCase(mpc = isolated_case, matpower_dcline_mode = :pf_injections)
    isolated_meta = only(net_isolated.matpowerDclineMetadata)
    @test isolated_meta.to_voltage_controlled === false
    @test Sparlectra.getNodeType(net_isolated.nodeVec[net_isolated.busDict["2"]]) != Sparlectra.PV

    @testset "MATPOWER export write_solution" begin (function ()
      net_ws = Sparlectra.Net(name = "write_solution_case", baseMVA = 100.0)
      Sparlectra.addBus!(net = net_ws, busName = "SLACK", vn_kV = 110.0, oBusIdx = 1)
      Sparlectra.addBus!(net = net_ws, busName = "LOAD", vn_kV = 110.0, oBusIdx = 2)
      Sparlectra.addProsumer!(net = net_ws, busName = "SLACK", type = "GENERATOR", p = 0.0, q = 0.0, referencePri = "SLACK", vm_pu = 1.0)
      Sparlectra.addProsumer!(net = net_ws, busName = "LOAD", type = "ENERGYCONSUMER", p = 10.0, q = 2.0)
      Sparlectra._addPIModelACLine_by_idx!(net = net_ws, from = 1, to = 2, r_pu = 0.01, x_pu = 0.05, b_pu = 0.0, status = 1, ratedS = 100.0)
      ite, erg = Sparlectra.runpf!(net_ws, 20, 1e-8, 0)
      @test erg == 0
      Sparlectra.calcNetLosses!(net_ws)

      mktempdir() do dir
        path_true = joinpath(dir, "solved_true.m")
        SparlectraAdapters.writeMatpowerCasefile(net_ws, path_true; write_solution = true)
        txt_true = read(path_true, String)
        @test occursin("%fbus\ttbus\tr\tx\tb\trateA\trateB\trateC\tratio\tangle\tstatus\tangmin\tangmax\tPF\tQF\tPT\tQT\n", txt_true)
        @test occursin("mpc.sparlectra.solution_written = 1;", txt_true)
        mpc_true = SparlectraAdapters.MatpowerIO.read_case_m(path_true; legacy_compat = false)
        @test mpc_true.sparlectra !== nothing
        @test mpc_true.sparlectra.solution_written === true

        path_false = joinpath(dir, "solved_false.m")
        SparlectraAdapters.writeMatpowerCasefile(net_ws, path_false; write_solution = false)
        txt_false = read(path_false, String)
        @test occursin("%fbus\ttbus\tr\tx\tb\trateA\trateB\trateC\tratio\tangle\tstatus\tangmin\tangmax\n", txt_false)
        @test !occursin("\tPF\tQF\tPT\tQT", txt_false)
        @test !occursin("mpc.sparlectra.solution_written", txt_false)
        mpc_false = SparlectraAdapters.MatpowerIO.read_case_m(path_false; legacy_compat = false)
        @test mpc_false.sparlectra === nothing || !mpc_false.sparlectra.solution_written
        load_row = findfirst(==(2.0), mpc_false.bus[:, 1])
        @test mpc_false.bus[load_row, 8] == 1.0 # Vm reset for non-slack/PV bus
        @test mpc_false.bus[load_row, 9] == 0.0 # Va reset for non-slack/PV bus
        slack_row = findfirst(==(1.0), mpc_false.bus[:, 1])
        @test mpc_false.bus[slack_row, 8] == net_ws.nodeVec[1]._vm_pu # slack setpoint preserved
        # a unit without an active-power limit is written with the MATPOWER
        # "unlimited" convention, not with +-baseMVA
        gen_row = findfirst(==(1.0), mpc_false.gen[:, 1])
        @test (mpc_false.gen[gen_row, 9], mpc_false.gen[gen_row, 10]) == (9999.0, -9999.0)

        # a hand-built net exported before any solve: its node voltages are
        # still 1.0, the setpoints (1.03 for every CIGRE unit) live on the
        # generators; Vg and the PV and slack bus Vm must carry them
        cigre = createCIGRE()
        path_cigre = joinpath(dir, "cigre_unsolved.m")
        SparlectraAdapters.writeMatpowerCasefile(cigre, path_cigre; write_solution = false)
        mpc_cigre = SparlectraAdapters.MatpowerIO.read_case_m(path_cigre; legacy_compat = false)
        @test size(mpc_cigre.gen, 1) == 4
        @test all(==(1.03), mpc_cigre.gen[:, 6])
        regulated = [r for r in axes(mpc_cigre.bus, 1) if mpc_cigre.bus[r, 2] in (2.0, 3.0)]
        @test length(regulated) == 4
        @test all(==(1.03), mpc_cigre.bus[regulated, 8])
        # the round trip keeps the result: the reimported net solves to the
        # same voltages as the net it was written from
        cfg = SparlectraConfig(powerflow = PowerFlowConfig(max_iter = 50, tol = 1e-10, qlimits = Sparlectra.QLimitConfig(ignore_q_limits = true)), output = OutputConfig(logfile_results = :off, startup_latency_hint = false))
        back = SparlectraAdapters.createNetFromMatPowerFile(filename = path_cigre)
        @test run_sparlectra(net = cigre, config = cfg).numerical_converged
        @test run_sparlectra(net = back, config = cfg).numerical_converged
        @test maximum(abs(a._vm_pu - b._vm_pu) for (a, b) in zip(cigre.nodeVec, back.nodeVec)) < 1e-8
        @test maximum(abs(a._va_deg - b._va_deg) for (a, b) in zip(cigre.nodeVec, back.nodeVec)) < 1e-6
      end

      # three-winding star points through a model-only round trip: two star
      # equivalents whose 110 kV windings (r 0.00044 pu, ratio 0.9649) close
      # a loop. At 1.0 pu the star points drive a large circulating current
      # and Newton does not converge; the solver's flat start puts them at
      # the ratio of that winding. Before the fix the file wrote 1.0 pu and
      # the reader built plain buses, so the re-read net failed both from the
      # file voltages and from a flat start (50 iterations, status 1, as the
      # CGMES MiniGrid did).
      n3 = Sparlectra.Net(name = "star_roundtrip", baseMVA = 100.0)
      for (b, vn, aux) in (("S10", 10.0, false), ("M110", 110.0, false), ("H380", 380.0, false), ("X1", 380.0, true), ("X2", 380.0, true), ("T1", 30.0, false), ("T2", 30.0, false), ("L10", 10.0, false), ("N110", 110.0, false))
        Sparlectra.addBus!(net = n3, busName = b, vn_kV = vn, isAux = aux)
      end
      Sparlectra.addProsumer!(net = n3, busName = "S10", type = "SYNCHRONOUSMACHINE", p = 0.0, q = 0.0, vm_pu = 1.0, va_deg = 0.0, referencePri = "S10")
      Sparlectra.addProsumer!(net = n3, busName = "L10", type = "ENERGYCONSUMER", p = 9.0, q = 5.0)
      Sparlectra.addPIModelTrafo!(net = n3, fromBus = "M110", toBus = "S10", r_pu = 0.0055, x_pu = 0.132, b_pu = 0.0, status = 1, ratio = 1.039)
      Sparlectra.addPIModelTrafo!(net = n3, fromBus = "M110", toBus = "L10", r_pu = 0.0175, x_pu = 0.42, b_pu = 0.0, status = 1, ratio = 0.9957)
      for (x, t) in (("X1", "T1"), ("X2", "T2"))
        Sparlectra.addPIModelTrafo!(net = n3, fromBus = "H380", toBus = x, r_pu = 0.00041, x_pu = 0.0665, b_pu = 0.0, status = 1, ratio = 1.0)
        Sparlectra.addPIModelTrafo!(net = n3, fromBus = x, toBus = "M110", r_pu = 0.00044, x_pu = 1.0e-5, b_pu = 0.0, status = 1, ratio = 0.9649)
        Sparlectra.addPIModelTrafo!(net = n3, fromBus = x, toBus = t, r_pu = 0.0028, x_pu = 0.14, b_pu = 0.0, status = 1, ratio = 1.0526)
      end
      # a line beside the star: the exporter must tell it from the ratio
      # 1.0 legs (a native line carries ratio 0, no metadata on either)
      Sparlectra.addPIModelACLine!(net = n3, fromBus = "M110", toBus = "N110", r_pu = 0.01, x_pu = 0.05, b_pu = 0.0, status = 1)
      # since 0.50.0 addBus! gives the node its busName, and an isAux bus is
      # auxiliary by its component type whatever it is called (X1, X2 carry
      # no Aux_ prefix)
      @test [Sparlectra.getCompName(n.comp) for n in n3.nodeVec] == ["S10", "M110", "H380", "X1", "X2", "T1", "T2", "L10", "N110"]
      aux3 = [Sparlectra._is_aux_node(n) for n in n3.nodeVec]
      @test aux3 == [false, false, false, true, true, false, false, false, false]
      @test Sparlectra.runpf!(n3, 50, 1e-8, 0; opt_flatstart = true) == (5, 0)
      # the re-read net from the file voltages and from a flat start
      solves_like_n3(net) = for flat in (false, true)
        nb = deepcopy(net)
        @test Sparlectra.runpf!(nb, 50, 1e-8, 0; opt_flatstart = flat) == (5, 0)
        @test maximum(abs(nb.nodeVec[i]._vm_pu - n3.nodeVec[i]._vm_pu) for i in eachindex(n3.nodeVec)) < 1e-8
      end
      cfg3 = Sparlectra.active_sparlectra_config()
      mktempdir() do dir
        path3 = joinpath(dir, "star.m")
        SparlectraAdapters.writeMatpowerCasefile(n3, path3; write_solution = false)
        stars = [n3.busDict["X1"], n3.busDict["X2"]]
        mpc3 = SparlectraAdapters.MatpowerIO.read_case_m(path3; legacy_compat = false)
        @test all(mpc3.bus[stars, 8] .≈ 0.9649)
        # the role travels as the bus list mpc.sparlectra.aux_buses
        @test vec(mpc3.sparlectra.aux_buses) == stars
        # mpc.branch_kind and TAP row by row: the eight transformers "T"
        # with their ratio (the 380 kV legs at 1.0), the line "L" with TAP
        # 0. Judging by ratio != 1 wrote the line as "T" and the legs as
        # lines with TAP 0, which the re-read then built as lines.
        @test mpc3.branch_kind == vcat(fill("T", 8), ["L"])
        @test mpc3.branch[:, 9] == [1.039, 0.9957, 1.0, 0.9649, 1.0526, 1.0, 0.9649, 1.0526, 0.0]
        back3 = SparlectraAdapters.createNetFromMatPowerFile(filename = path3)
        @test (length(back3.trafos), length(back3.linesAC)) == (8, 1)
        @test [Sparlectra._is_aux_node(n) for n in back3.nodeVec] == aux3
        solves_like_n3(back3)
        # the SCF converter path reads the same role
        conv3 = Sparlectra.build_net(SparlectraAdapters.convert_case(SparlectraAdapters.MatpowerAdapter(), SparlectraAdapters.MatpowerIO.read_case(path3; legacy_compat = true), SparlectraAdapters.matpower_adapter_options(cfg3)); config = cfg3)
        @test [Sparlectra._is_aux_node(n) for n in conv3.nodeVec] == aux3
        # an SCF round trip keeps the role (roles.aux_nodes)
        scf3 = Sparlectra.scf_to_net(Sparlectra.net_to_scf(n3))
        @test [Sparlectra._is_aux_node(n) for n in scf3.nodeVec] == aux3
      end
    end)() end

    @testset "Tap-changer-model marker prevents double correction on reimport" begin (function ()
      tap_bus = [1 3 0.0 0.0 0.0 0.0 1 1.0 0.0 110.0 1 1.1 0.9; 2 1 0.0 0.0 0.0 0.0 1 1.0 0.0 110.0 1 1.1 0.9]
      tap_gen = [1 10.0 0.0 100.0 -100.0 1.0 100.0 1 100.0 0.0 0 0 0 0 0 0 0 0 0 0 0]
      tap_branch = [1 2 0.01 0.05 0.0 100.0 0.0 0.0 0.9 0.0 1 -60.0 60.0]
      mpc_tap = SparlectraAdapters.MatpowerIO.MatpowerCase("tap_marker_case", 100.0, tap_bus, tap_gen, tap_branch, nothing, nothing)

      # a case without the marker: :ideal keeps x, the correction changes it
      @test mpc_tap.sparlectra === nothing
      @test SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_tap, tap_changer_model = :ideal).branchVec[1].x_pu ≈ 0.05

      net_native = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_tap, tap_changer_model = :impedance_correction)
      @test length(net_native.trafos) == 1
      x_pu_corrected = net_native.branchVec[1].x_pu
      @test x_pu_corrected != 0.05 # correction actually applied

      mktempdir() do dir
        path = joinpath(dir, "tap_marker.m")
        SparlectraAdapters.writeMatpowerCasefile(net_native, path; write_solution = false)
        txt = read(path, String)
        @test occursin("mpc.sparlectra.tap_changer_model = 'impedance_correction';", txt)
        mpc_reimport = SparlectraAdapters.MatpowerIO.read_case_m(path; legacy_compat = false)
        @test mpc_reimport.sparlectra !== nothing
        @test mpc_reimport.sparlectra.tap_changer_model == "impedance_correction"

        # Reimport with impedance_correction active in the config path too: the
        # marker must make the importer skip a second correction, so x_pu/r_pu
        # match the already-corrected native values exactly (no double factor).
        net_roundtrip = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_reimport, tap_changer_model = :impedance_correction)
        @test net_roundtrip.branchVec[1].x_pu ≈ x_pu_corrected
        @test net_roundtrip.branchVec[1].r_pu ≈ net_native.branchVec[1].r_pu
      end
    end)() end

    @testset "one reference per synchronous area (#465)" begin (function ()
      # each island keeps the type-3 bus of the file; a second type-3 bus in
      # the same AC island stays a voltage-regulated PV bus, with a warning
      dir = mktempdir()
      two_refs = """
function mpc = case_b2b
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1.0 0 380 1 1.1 0.9;
2 1 40 10 0 0 1 1.0 0 380 1 1.1 0.9;
3 3 0 0 0 0 1 1.0 0 380 1 1.1 0.9;
4 1 50 12 0 0 1 1.0 0 380 1 1.1 0.9;
];
mpc.gen = [
1 60 0 300 -300 1.0 100 1 300 0;
3 40 0 300 -300 1.0 100 1 300 0;
];
mpc.branch = [
1 2 0.01 0.08 0 250 250 250 0 0 1 -360 360;
3 4 0.01 0.08 0 250 250 250 0 0 1 -360 360;
];
mpc.dcline = [
2 4 1 80 76 0 0 1.0 1.0 0 100 -50 50 -50 50 3 0.0125;
];
"""
      path_refs = joinpath(dir, "case_b2b_two_refs.m")
      write(path_refs, two_refs)
      net_refs = createNetFromMatPowerFile(filename = path_refs, matpower_dcline_mode = :pf_injections)
      @test Sparlectra.getNodeType(net_refs.nodeVec[1]) == Sparlectra.Slack
      @test Sparlectra.getNodeType(net_refs.nodeVec[3]) == Sparlectra.Slack
      _, erg_refs = runpf!(net_refs, 40, 1e-9, 0; method = :rectangular, islands_enabled = true)
      @test erg_refs == 0
      # the SCF conversion of the case carries the same two references
      mpc_refs = SparlectraAdapters.MatpowerIO.read_case(path_refs; legacy_compat = true)
      scf_refs = SparlectraAdapters.convert_case(SparlectraAdapters.MatpowerAdapter(), mpc_refs, SparlectraAdapters.matpower_adapter_options(Sparlectra.active_sparlectra_config()))
      @test length(scf_refs.sparlectra.roles.slack.nodes) == 2
      path_tied = joinpath(dir, "case_b2b_tied.m")
      write(path_tied, replace(two_refs, "3 4 0.01 0.08 0 250 250 250 0 0 1 -360 360;" => "3 4 0.01 0.08 0 250 250 250 0 0 1 -360 360;\n2 3 0.01 0.08 0 250 250 250 0 0 1 -360 360;"))
      net_tied = @test_logs (:warn, r"second reference bus 3 in the AC island of reference bus 1") match_mode = :any createNetFromMatPowerFile(filename = path_tied, matpower_dcline_mode = :pf_injections)
      @test Sparlectra.getNodeType(net_tied.nodeVec[1]) == Sparlectra.Slack
      @test Sparlectra.getNodeType(net_tied.nodeVec[3]) == Sparlectra.PV
      # type 3 is reference priority 1 for every unit of the bus, the demoted
      # second reference included; the SCF conversion writes the same
      @test [ps.referencePriority for ps in net_tied.prosumpsVec if Sparlectra.getPosumerBusIndex(ps) in (1, 3)] == [1, 1]
      @test count(e -> e isa AbstractDict && get(e, "reference_priority", 0) == 1, values(scf_refs.sparlectra.extra)) == 2
    end)() end
  end)() end
end
