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

# file: test/test_demo_cases.jl
# purpose: the shipped demo cases (data/scf/sp_case*) are read through
#          import_case like any other SCF file; power flow, state estimation
#          on the measurements the file carries, and the declared controllers
#          must converge; sp_case6tap holds its three tap control targets.
#          The file checks (provenance, case config, size budget, bad-data
#          twin) live in test_repository_hygiene.jl.

isdefined(@__MODULE__, :_DEMO_CASE_DIR) || include("demo_case_support.jl")

function run_demo_case_tests()
  # one outer set, so a failing case still runs the sets after it
  @testset "Shipped demo cases" begin (function ()
    # the format fixture sp_casePST takes part in the power flow only
    for name in (_DEMO_CASE_NAMES..., "sp_casePST")
      @testset "$(name)" begin (function ()
        scf_path = joinpath(_DEMO_CASE_DIR, "$(name).scf.json")

        # 1) power flow through the standard import path (start_state applies)
        net = Sparlectra.import_case(scf_path, _DEMO_REF_CONFIG()).net
        _, erg = runpf!(net; verbose = 0)
        @test erg == 0
        # every Newton step factorizes a regular Jacobian (sp_case60,
        # sp_case188 and sp_casePST have a closed coupler, whose second bus
        # once stayed in the system as a zero block and sent every step to the
        # QR fallback)
        st = Sparlectra.rectangular_pf_status(net)
        @test st.linear_solver === :umfpack_reuse && st.linear_solver_fallback_count == 0
        name in _DEMO_CASE_NAMES || return nothing

        # 2) state estimation on the measurements the file itself carries;
        # the topology precheck advises on two of the shipped cases by design,
        # captured, anything else that warns fails
        meas_file = joinpath(_DEMO_CASE_DIR, "$(name).measurements.csv")
        @test isfile(meas_file)
        name in _DEMO_CASES_TABLE_ONLY && readMeasurementTable!(net; file = meas_file)
        se = run_with_expected_warnings(() -> runse!(net), (r"topology precheck reported",))
        @test se.converged

        # 3) the declared controllers of a shipped case must settle: a
        # comparison with a recorded run once froze a non-converging SSSC as
        # the reference. sp_case5 is the one case without a controller.
        ctrl_net = Sparlectra.import_case(scf_path, _DEMO_REF_CONFIG()).net
        controllers = Sparlectra.collect_outer_controllers(ctrl_net)
        @test isempty(controllers) == (name == "sp_case5")
        if !isempty(controllers)
          cres = Sparlectra.run_control!(ctrl_net; verbose = 0)
          @test cres.converged
        end
      end)() end
    end

    # every shipped sp_ case has a line diagram that can be switched: each bus
    # and branch drawn, a switch at both ends of every branch, none on another
    # switch or under the symbol of a unit or shunt
    @testset "line diagrams of the shipped cases" begin (function ()
      dist(a, b) = hypot(a[1] - b[1], a[2] - b[2])
      for file in filter(f -> startswith(f, "sp_") && endswith(f, ".scf.json"), readdir(_DEMO_CASE_DIR))
        net = Sparlectra.importSCF(joinpath(_DEMO_CASE_DIR, file))
        L = Sparlectra.layout_with_branch_switches(net)
        items = L === nothing ? Sparlectra.LayoutItem[] : only(L.diagrams).items
        drawn(kind) = length(unique(i.index for i in items if i.kind === kind && i.index != 0))
        @test (file, drawn(:node), drawn(:branch)) == (file, length(net.nodeVec), length(net.branchVec))
        ends = [i.points[1] for i in items if i.kind === :switch && i.index == 0]
        @test (file, length(ends)) == (file, 2 * length(net.branchVec))
        symbols = [i.points[1] for i in items if i.kind in (:unit, :shunt)]
        covered = count(k -> any(q -> dist(ends[k], q) < 11.0, symbols) || any(j -> dist(ends[k], ends[j]) < 8.0, (k+1):length(ends)), eachindex(ends))
        @test (file, covered) == (file, 0)
      end
    end)() end

    # every shipped sp_ case has data for all its sources: a short circuit
    # needs no assumption, in the maximum and in the minimum case
    @testset "short circuit of the shipped cases" begin (function ()
      for file in filter(f -> startswith(f, "sp_") && endswith(f, ".scf.json"), readdir(_DEMO_CASE_DIR)), case in (:max, :min)
        r = runShortCircuit!(Sparlectra.importSCF(joinpath(_DEMO_CASE_DIR, file)); case)
        @test (file, case, r.status, r.status_reason, count(row -> row.contains_defaulted_data || row.status !== :ok, r.rows)) == (file, case, :succeeded, nothing, 0)
      end
    end)() end

    # sp_case6tap, the tap control case (diagram
    # data/scf/sp_case6tap_single_line.svg): its names, the ratio changer of
    # T2 that no controller drives, and the three targets of the case file
    # met inside their deadbands after the outer control loop
    @testset "sp_case6tap names, T2 changer and control targets" begin (function ()
      net = Sparlectra.import_case(joinpath(_DEMO_CASE_DIR, "sp_case6tap.scf.json"), _DEMO_REF_CONFIG()).net
      @test [n.comp.cName for n in net.nodeVec] == ["Nordwerk_220", "Suedfeld_220", "Kreuzau_110", "Mittelbach_110", "Ostheim_110", "Lindenau_20"]
      @test [b.comp.cName for b in net.branchVec] == ["Nordwerk_Suedfeld", "Kreuzau_Mittelbach", "Mittelbach_Ostheim", "Kreuzau_Ostheim", "T1_Nordwerk_Kreuzau", "T2_Suedfeld_Ostheim", "T3_Mittelbach_Lindenau"]
      # T2: declared ratio changer, +-12 steps of 1.25 percent around the
      # neutral ratio 1.0, at position 0, no phase changer; no controller
      # names it (the controllers sit on branch 5, T1, and 7, T3)
      t2 = net.branchVec[6]
      @test t2.has_ratio_tap && t2.ratio_tap_declared && !t2.has_phase_tap
      @test t2.tap_step == 0.0125 && t2.tap_ratio == 1.0
      @test Sparlectra._tap_position(t2.tap_ratio, 1.0, t2.tap_step) == 0
      @test t2.tap_min ≈ 1 / (1 + 12 * 0.0125) && t2.tap_max ≈ 1 / (1 - 12 * 0.0125)
      controllers = Sparlectra.collect_outer_controllers(net)
      @test sort([(c.trafo, c.mode) for c in controllers]) == [("5", :branch_active_power), ("5", :voltage), ("7", :voltage)]
      cres = Sparlectra.run_control!(net; verbose = 0)
      @test cres.converged
      row(n) = only(r for r in cres.controllers if r.controller_name == n)
      @test abs(row("T1_Nordwerk_Kreuzau OLTC").achieved_vm_pu - 1.0) <= 0.01
      @test abs(row("T3_Mittelbach_Lindenau OLTC").achieved_vm_pu - 1.0) <= 0.01
      @test abs(row("T1_Nordwerk_Kreuzau PST").achieved_p_mw - 60.0) <= 4.0
      # the result rows read the solved net: the bus voltages and the T1
      # flow agree with them
      vm(b) = only(n for n in net.nodeVec if n.comp.cName == b)._vm_pu
      @test row("T1_Nordwerk_Kreuzau OLTC").achieved_vm_pu ≈ vm("Kreuzau_110")
      @test row("T3_Mittelbach_Lindenau OLTC").achieved_vm_pu ≈ vm("Lindenau_20")
      @test row("T1_Nordwerk_Kreuzau PST").achieved_p_mw ≈ Sparlectra.get_branch_p_from_to_mw(net, "Nordwerk_220", "Kreuzau_110")
    end)() end

    # sp_case16_islands, the island case (diagram
    # data/scf/sp_case16_islands_single_line.svg): sp_case6tap plus network B
    # (machine Gen_Weidach) on the tie Ostheim_Haldorf and network C (loads
    # only) on the tie Lindenau_Erlbach. By hand: the table has every U row,
    # every flow and injection except both flows of Ostheim_Haldorf and the
    # P and Q injections at its two ends. No remaining row contains the
    # angle difference over that tie, so B floats against the rest: two
    # observable islands (11 and 5 buses), the tie unobservable, angle
    # deficit 1; every magnitude has its U row, magnitude deficit 0.
    @testset "sp_case16_islands observable islands and tie scenarios" begin (function ()
      path = joinpath(_DEMO_CASE_DIR, "sp_case16_islands.scf.json")
      table = joinpath(_DEMO_CASE_DIR, "sp_case16_islands.measurements.csv")
      cfg = _DEMO_REF_CONFIG()
      net = Sparlectra.import_case(path, cfg).net
      @test (length(net.nodeVec), length(net.branchVec)) == (16, 18)
      _, erg = runpf!(net; verbose = 0)
      @test erg == 0
      # the sp_case6tap part is that case unchanged: its buses and branches
      # come first, with the per-unit values of the shipped sp_case6tap.
      # sp_case16_islands is written with 9 significant digits
      # (tools/build_demo_cases.jl), so a value agrees to half a unit of the
      # 9th digit, at most 5e-9 relative
      six = Sparlectra.import_case(joinpath(_DEMO_CASE_DIR, "sp_case6tap.scf.json"), cfg).net
      @test [n.comp.cName for n in net.nodeVec[1:6]] == [n.comp.cName for n in six.nodeVec]
      @test [b.comp.cName for b in net.branchVec[1:7]] == [b.comp.cName for b in six.branchVec]
      @test all(isapprox(getfield(a, f), getfield(b, f); rtol = 1.0e-8, atol = 1.0e-15) for (a, b) in zip(net.branchVec[1:7], six.branchVec) for f in (:r_pu, :x_pu, :b_pu, :g_pu, :ratio, :tap_min, :tap_max))
      tie(n, name) = n.branchVec[findfirst(b -> b.comp.cName == name, n.branchVec)]
      Sparlectra.with_sparlectra_config(cfg) do
        # base state: one network island, two observable islands
        readMeasurementTable!(net; file = table)
        isl = identify_observable_islands(net)
        @test length(isl.network_islands) == 1
        @test isl.island_labels == ["1.1", "1.2"] && length.(isl.island_buses) == [11, 5]
        @test isl.unobservable_branch_names == ["Ostheim_110 - Haldorf_110"]
        @test (isl.rank_deficit, isl.angle_rank_deficit, isl.magnitude_rank_deficit) == (1, 1, 0)

        icase = read_scf_json(path)
        scen = Dict(s.name => s for s in Sparlectra.scf_case_scenarios(icase).scenarios)
        index = Sparlectra.ScenarioIndex(icase)
        # only the tie to B open: two network islands, B solved on its own
        # machine; the set without the tie rows observes both, no deficit
        one = Sparlectra.import_case(path, cfg).net
        Sparlectra.apply!(one, scen["tie_Ostheim_Haldorf_out"].ops, index)
        @test tie(one, "Ostheim_Haldorf").status == 0
        _, erg1 = runpf!(one; verbose = 0)
        @test erg1 == 0
        readMeasurementTable!(one; file = table)
        isl1 = identify_observable_islands(one)
        @test [(r.measured, r.n_islands, r.rank_deficit) for r in isl1.network_islands] == [(true, 1, 0), (true, 1, 0)]
        @test isempty(isl1.unobservable_branches)

        # both ties open: three network islands. C has no source then, but
        # the unchanged table was taken with both ties closed: its five U
        # rows in C read about 0.94 pu (largest Wiesbach_20, 18.906 kV). The
        # measurements contradict the topology, so the estimator keeps the
        # rows of C, reports the contradiction (network island 3, five
        # voltages above 0.1 pu) and estimates C like a net without a
        # source model; nothing is dropped silently (the
        # 0 kV counterpart is in the observability tests). The four rows of
        # the open tie never enter, the reader drops rows of an
        # out-of-service branch.
        three = Sparlectra.import_case(path, cfg).net
        Sparlectra.apply!(three, scen["ties_out_three_islands"].ops, index)
        readMeasurementTable!(three; file = table)
        netC = Set(findall(n -> split(n.comp.cName, "_")[1] in ("Erlbach", "Kranzbach", "Moosried", "Wiesbach", "Ulmenau"), three.nodeVec))
        vmC = [m for m in three.measurements if m.typ == Sparlectra.VmMeas && m.busIdx in netC]
        _, rc3 = Sparlectra._se_range_check(three, Measurement[m for m in three.measurements])
        @test [(r.reason, r.id, length(r.vm_above), r.value) for r in rc3] == [(:topology_contradiction, "3", 5, maximum(m.value for m in vmC))]
        @test only(Sparlectra._se_range_check_lines(three, rc3)) == "topology check: measurement contradicts the topology: network island 3 (bus Erlbach_20) has no source in the model, but 5 voltage measurement(s) above 0.1 pu (largest 0.945303 pu); its measurements stay in the estimation (topology_contradiction)"
        isl3 = identify_observable_islands(three)
        @test [(r.n_bus, r.measured, r.n_islands, r.rank_deficit) for r in isl3.network_islands] == [(6, true, 1, 0), (5, true, 1, 0), (5, true, 1, 0)]
        @test isempty(isl3.unmeasured_network_islands) && isl3.rank_deficit == 0
        res3 = @test_logs (:warn, r"runse!: topology check: measurement contradicts the topology: network island 3") match_mode = :any runse!(three)
        @test res3.converged && all(i -> i.estimated, res3.islands)
        @test Set(b for b in eachindex(three.nodeVec) if isl3.network_island_of_bus[b] == 3) == netC
      end
    end)() end


    # REPLACES the former testset "hostile general config cannot move the
    # shipped fixtures" . That test could not fail:
    # it handed a hostile configuration to `import_case` and then called
    # `runpf!(net; verbose = 0)`, and that call form solved under the GLOBAL
    # configuration, so the hostile values never reached the solver. Its
    # premise was wrong twice over: `import_case` does not merge the case
    # sidecar at all (that happens in `resolve_config`, on the service path),
    # and a sidecar that pins only `power_flow.tol` cannot neutralize a
    # hostile `distributed_slack` anyway. Measured: with the
    # hostile configuration actually applied, sp_case14 throws
    # "distributed slack: no valid participant ... p_mode=pmax_weighted".
    #
    # What holds instead, and what this testset guards: the configuration a
    # net was imported with is the one it is solved under.
    @testset "the imported configuration reaches the solver" begin (function ()
      scf_path = joinpath(_DEMO_CASE_DIR, "sp_case14.scf.json")

      # structural: the net carries what it was built with
      strict = Sparlectra.SparlectraConfig(Dict{String,Any}("power_flow" => Dict{String,Any}("max_iter" => 1)))
      cold_net = Sparlectra.import_case(scf_path, strict).net
      carried = cold_net._import_config
      @test carried isa Sparlectra.SparlectraConfig
      @test carried.powerflow.max_iter == 1

      # behavioural, and the actual regression: a cold start cannot converge
      # in a single iteration. Under the old behaviour this run silently used
      # the global max_iter and converged, which is exactly what hid the bug.
      for nd in cold_net.nodeVec
        Sparlectra.setVmVa!(node = nd, vm_pu = 1.0, va_deg = 0.0)
      end
      _, erg_strict = runpf!(cold_net; verbose = 0)
      @test erg_strict != 0

      # the same cold start converges under the package defaults, so the
      # failure above comes from the configuration and not from the case
      ref_net = Sparlectra.import_case(scf_path, _DEMO_REF_CONFIG()).net
      for nd in ref_net.nodeVec
        Sparlectra.setVmVa!(node = nd, vm_pu = 1.0, va_deg = 0.0)
      end
      ite_ref, erg_ref = runpf!(ref_net; verbose = 0)
      @test erg_ref == 0
      @test ite_ref > 1

      # an explicit `config` still wins over the carried one
      loose = Sparlectra.SparlectraConfig(Dict{String,Any}("power_flow" => Dict{String,Any}("max_iter" => 50)))
      win_net = Sparlectra.import_case(scf_path, strict).net
      for nd in win_net.nodeVec
        Sparlectra.setVmVa!(node = nd, vm_pu = 1.0, va_deg = 0.0)
      end
      _, erg_win = runpf!(win_net, loose; verbose = 0)
      @test erg_win == 0
    end)() end
  end)() end
end
