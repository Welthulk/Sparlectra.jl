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

# file: test/test_contingency.jl
# purpose: N-1 contingency batch API (multi-core Phase 4): case generation
#          (all branches, transformer filter, FOR001 mapping), serial vs
#          parallel result equality on the shipped sp_case14 (load_fixture_net), islanding-without-reference
#          and non-convergence reported (not thrown), base net immutability,
#          table printer and CSV writer.

using Sparlectra
using Test

_contingency_results_equal(a::ContingencyResult, b::ContingencyResult) = all(isequal(getfield(a, f), getfield(b, f)) for f in fieldnames(ContingencyResult))

function run_contingency_tests()
  @testset "N-1 contingency batch (Phase 4)" begin (function ()

    run_contingency_parallel_tests()

    @testset "a part with load only is cut off, the rest is solved" begin (function ()
      net = Net(name = "n1_island", baseMVA = 100.0)
      for b in ("A", "B", "C", "D")
        addBus!(net = net, busName = b, vn_kV = 110.0)
      end
      addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
      addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
      # cutting B-C leaves {C, D} without any unit
      addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 5.0, q = 1.0)
      addProsumer!(net = net, busName = "D", type = "ENERGYCONSUMER", p = 4.0, q = 1.0)
      addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "B", toBus = "C", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "C", toBus = "D", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      ok, _ = validate!(net = net)
      @test ok
      name(f, t) = getCompName(getNetBranch(net = net, fromBus = f, toBus = t).comp)
      # what is left, A and B, solved on its own
      rest = Net(name = "n1_island_rest", baseMVA = 100.0)
      foreach(b -> addBus!(net = rest, busName = b, vn_kV = 110.0), ("A", "B"))
      addProsumer!(net = rest, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
      addProsumer!(net = rest, busName = "B", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
      addPIModelACLine!(net = rest, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      validate!(net = rest)
      runpf!(rest, 30, 1e-10, 0)
      # one case runs on the working copy, four and more on arrays
      for n in (1, 4), r in runContingencies!(net, fill(ContingencyCase(name("B", "C")), n); parallel_enabled = false, tol = 1e-8)
        @test r.converged
        @test isapprox(r.min_vm_pu, rest.nodeVec[2]._vm_pu; atol = 1e-9)
        @test r.shed_load_mw == 9.0
        @test r.island_count == 2
        @test r.error == "islanded: buses C, D cut off, 9.0 MW load disconnected; the remaining network solved"
      end
      # behind A nothing is left that could be solved
      for n in (1, 4), r in runContingencies!(net, fill(ContingencyCase(name("A", "B")), n); parallel_enabled = false)
        @test !r.converged
        @test r.error == "islanded: load-only, 19.0 MW load disconnected"
        @test r.shed_load_mw == 19.0
      end
      # a unit at a single bus the same outage cuts off is named with the load
      pair = Net(name = "n1_nothing_left", baseMVA = 100.0)
      foreach(b -> addBus!(net = pair, busName = b, vn_kV = 110.0), ("A", "B", "G"))
      addProsumer!(net = pair, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
      addProsumer!(net = pair, busName = "B", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
      addProsumer!(net = pair, busName = "G", type = "GENERATOR", p = 4.0, q = 1.0)
      addPIModelACLine!(net = pair, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = pair, fromBus = "B", toBus = "G", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      validate!(net = pair)
      both = contingency_names(pair).branch
      for n in (1, 4), r in runContingencies!(pair, fill(ContingencyCase("all", :pair, both), n); parallel_enabled = false)
        @test !r.converged
        @test r.error == "islanded: load-only, 10.0 MW load disconnected, 1 generating unit(s) with 4.0 MW out of service"
      end

      # counterpart: an island WITH a PV generator is promoted to its own
      # reference by the matpower_like policy and the case solves
      net_pv = Net(name = "n1_island_pv", baseMVA = 100.0)
      for b in ("A", "B", "C", "D")
        addBus!(net = net_pv, busName = b, vn_kV = 110.0)
      end
      addProsumer!(net = net_pv, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
      addProsumer!(net = net_pv, busName = "B", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
      addProsumer!(net = net_pv, busName = "C", type = "GENERATOR", p = 5.0, vm_pu = 1.0, qMin = -10.0, qMax = 10.0)
      addProsumer!(net = net_pv, busName = "D", type = "ENERGYCONSUMER", p = 4.0, q = 1.0)
      addPIModelACLine!(net = net_pv, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net_pv, fromBus = "B", toBus = "C", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net_pv, fromBus = "C", toBus = "D", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      ok_pv, _ = validate!(net = net_pv)
      @test ok_pv
      cut_pv = getCompName(getNetBranch(net = net_pv, fromBus = "B", toBus = "C").comp)
      promoted = runContingencies!(net_pv, [ContingencyCase(cut_pv)]; parallel_enabled = false)
      @test promoted[1].converged
      @test promoted[1].island_count == 2
    end)() end

    @testset "what an outage cut off is reported when the rest does not solve" begin (function ()
      # the pair outage takes one of two circuits A-B, on which B cannot be
      # supplied any more, and the line to the load behind it
      for behind in (("C",), ("C", "D"))
        net = Net(name = "n1_cut_off_diverge", baseMVA = 100.0)
        foreach(b -> addBus!(net = net, busName = b, vn_kV = 110.0), ("A", "B", behind...))
        addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 600.0, q = 100.0)
        foreach(b -> addProsumer!(net = net, busName = b, type = "ENERGYCONSUMER", p = 6.0, q = 1.0), behind)
        for (f, t, x) in (("A", "B", 0.05), ("A", "B", 0.3), zip(("B", behind...), behind, (0.05, 0.05))...)
          addPIModelACLine!(net = net, fromBus = f, toBus = t, r_pu = 0.002, x_pu = x, b_pu = 0.0, status = 1)
        end
        ok, msg = validate!(net = net)
        @test ok
        names = contingency_names(net).branch
        case = ContingencyCase("pair", :pair, [names[1], names[3]])
        cut = length(behind) == 1 ? "bus C cut off, 6.0 MW" : "buses C, D cut off, 12.0 MW"
        for n in (1, 4), ladder in ([:warm], [:warm, :flat])
          results = runContingencies!(net, fill(case, n); parallel_enabled = false, rescue_ladder = ladder)
          for r in results
            @test !r.converged
            @test r.shed_load_mw == 6.0 * length(behind)
            @test startswith(r.error, "power flow did not converge")
            @test endswith(r.error, "; $(cut) load disconnected")
          end
          # a failure, not a solved case that lost load
          report = buildContingencyReport(results)
          @test (report.n_nonconverged, report.n_islanded) == (n, 0)
          @test report.total_shed_load_mw == 6.0 * length(behind) * n
        end
      end
    end)() end

    @testset "a branch inside the part without supply carries nothing" begin (function ()
      # C and D are joined by a closed link and by a branch next to it, whose
      # flow of the base case is far above its rating. With and without a bus
      # behind them.
      for tail in (false, true)
        net = Net(name = "n1_dead_part", baseMVA = 100.0)
        foreach(b -> addBus!(net = net, busName = b, vn_kV = 110.0), tail ? ("A", "B", "C", "D", "E") : ("A", "B", "C", "D"))
        lines = [("A", "B", 0.0), ("B", "C", 0.0), ("C", "D", 0.5)]
        tail && push!(lines, ("D", "E", 0.0))
        for (f, t, b) in lines
          addPIModelACLine!(net = net, fromBus = f, toBus = t, r_pu = 0.01, x_pu = 0.08, b_pu = b, status = 1, ratedS = b > 0.0 ? 20.0 : 200.0)
        end
        addLink!(net = net, fromBus = "C", toBus = "D", status = 1)
        addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 20.0, q = 2.0)
        addProsumer!(net = net, busName = tail ? "E" : "D", type = "ENERGYCONSUMER", p = 5.0, q = 1.0)
        ok, msg = validate!(net = net)
        @test ok
        case = ContingencyCase(contingency_names(net).branch[2])
        for compact in (true, false), r in runContingencies!(net, fill(case, 4); parallel_enabled = false, compact_outages = compact)
          @test r.converged
          @test isempty(r.overloads)
          @test isapprox(r.max_branch_loading_pct, 10.05; atol = 0.1)
          @test r.severity == 0.0
          @test r.shed_load_mw == 5.0
        end
      end
    end)() end

    @testset "lost load decides between cases of equal severity" begin (function ()
      row(name, severity, shed) = ContingencyResult(name, :branch, [name], 1.0, !isnan(severity), 3, :warm, 1.0, 1.0, 50.0, severity, OverloadRecord[], String[], 1, shed, nothing)
      results = [row("clean", 0.0, 0.0), row("small", 0.0, 2.0), row("overload", 5.0, 0.0), row("failed", NaN, 0.0), row("large", 0.0, 9.0), row("failed_load", NaN, 3.0)]
      lines = split(sprint(io -> printContingencyResults(io, results)), '\n')
      order = [String(first(split(l))) for l in lines if !isempty(l) && any(r -> startswith(l, string(r.name, " ")), results)]
      @test order == ["failed_load", "failed", "overload", "large", "small", "clean"]
    end)() end

    @testset "non-convergence and unknown elements are reported" begin (function ()
      net = Net(name = "n1_diverge", baseMVA = 100.0)
      for b in ("A", "B", "C")
        addBus!(net = net, busName = b, vn_kV = 110.0)
      end
      addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
      addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 350.0, q = 100.0)
      addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "B", toBus = "C", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "A", toBus = "C", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      ok, _ = validate!(net = net)
      @test ok
      direct = getCompName(getNetBranch(net = net, fromBus = "A", toBus = "C").comp)
      results = runContingencies!(net, [ContingencyCase(direct), ContingencyCase("NO_SUCH_BRANCH")]; parallel_enabled = false)
      @test length(results) == 2
      @test !results[1].converged
      @test results[1].error !== nothing
      @test !results[2].converged
      @test occursin("unknown branch", results[2].error)
    end)() end

    @testset "an outage that cuts off a bus is reported as islanding" begin (function ()
      # A (reference) feeds B, and B feeds the radial buses C (a load) and G
      # (a unit). The outage of B-C leaves C without a connection: the
      # remaining network solves, and the result names the bus and the load
      # it lost instead of reading as a clean case. The outage of B-G takes
      # the unit out of service the same way.
      net = Net(name = "n1_cut_off", baseMVA = 100.0)
      for b in ("A", "B", "C", "G")
        addBus!(net = net, busName = b, vn_kV = 110.0)
      end
      addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
      addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 20.0, q = 5.0)
      addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 7.0, q = 2.0)
      addProsumer!(net = net, busName = "G", type = "GENERATOR", p = 4.0, q = 1.0)
      addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "B", toBus = "C", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "B", toBus = "G", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      ok, _ = validate!(net = net)
      @test ok
      res = runContingencies!(net, generateN1Branches(net); parallel_enabled = false)
      @test length(res) == 4
      @test all(r -> r.converged, res)
      load_cut = only(r for r in res if r.shed_load_mw > 0.0)
      @test load_cut.shed_load_mw == 7.0
      @test startswith(load_cut.error, "islanded: bus C cut off, 7.0 MW load disconnected")
      # the same cut-off with a Q(U) controller anywhere in the net: the
      # controller rebuilds the injections every iteration, and the cut-off
      # load used to come back as a residual no step could remove (case6495rte
      # with its P(U)/Q(U) controllers: the outage stagnated at that load)
      qnet = deepcopy(net)
      addProsumer!(net = qnet, busName = "B", type = "GENERATOR", p = 2.0, q = 0.0, qu_controller = QUController(VoltageCharacteristic([(0.95, 0.05), (1.05, -0.05)]); qmin_pu = -0.1, qmax_pu = 0.1))
      qres = runContingencies!(qnet, [c for c in generateN1Branches(qnet) if only(c.elements) == only(r.name for r in res if r === load_cut)]; parallel_enabled = false)
      @test only(qres).converged
      @test startswith(only(qres).error, "islanded: bus C cut off, 7.0 MW load disconnected")
      unit_cut = only(r for r in res if r.error !== nothing && occursin("bus G cut off", r.error))
      @test occursin("1 generating unit(s) with 4.0 MW out of service", unit_cut.error)
      @test unit_cut.shed_load_mw == 0.0
      # the two parallel feeders cut off nothing
      @test count(r -> r.error === nothing, res) == 2
      report = buildContingencyReport(res)
      @test report.n_islanded == 2
      @test report.total_shed_load_mw == 7.0
      # the outage of the feeding unit removes the only reference: with
      # the unit at G takes over and the row names its bus; with
      # auto_slack = false the case ends on the missing reference
      units = generateN1Generators(net)
      handed = redirect_stdout(devnull) do
        runContingencies!(net, units; parallel_enabled = false)
      end
      taken = [r for r in handed if r.error !== nothing && occursin("reference taken over by bus G", r.error)]
      @test length(taken) == 1
      @test taken[1].converged
      @test !occursin("island", taken[1].error)
      plain = runContingencies!(net, units; parallel_enabled = false, auto_slack = false)
      @test any(r -> !r.converged && occursin("no slack bus", r.error), plain)

      # a three-winding transformer (star equivalent) trips as a whole: one
      # case named after it, no single-winding case unless asked for; with
      # the transformer out the isolated star point is dropped silently and
      # only the real bus behind it (B4, 2 MW) is reported
      star = three_winding_star_net()
      grp = only(Sparlectra._three_winding_groups(star))
      legs = Set(getCompName(star.branchVec[k].comp) for k in grp.legs)
      cases3 = generateN1Branches(star)
      t3 = only(c for c in cases3 if c.kind === :transformer3w)
      @test t3.name == "B2_B3_B4"
      @test !any(c -> only(c.elements) in legs, cases3)
      @test count(c -> only(c.elements) in legs, generateN1Branches(star; three_winding_legs = true)) == 3
      r3 = only(redirect_stdout(() -> runContingencies!(star, [t3]; parallel_enabled = false), devnull))
      @test r3.converged
      @test r3.shed_load_mw == 2.0
      @test r3.error == "islanded: bus B4 cut off, 2.0 MW load disconnected; the remaining network solved"
      # the star point never counts for the voltage band: an upper limit just
      # below its solved voltage flags the visible buses above it, not it
      runpf!(star, 30, 1e-8, 0)
      vstar = star.nodeVec[grp.star]._vm_pu
      m = Sparlectra.Batch._contingency_metrics(star, 0.9, vstar - 1e-6, fill(NaN, length(star.branchVec)), contingency_names(star))
      @test !("Aux3WT_B2_B3_B4" in m.violations)
      @test !isempty(m.violations)
      @test m.vmin == minimum(star.nodeVec[k]._vm_pu for k in eachindex(star.nodeVec) if k != grp.star)

      # a bus behind a closed link (C at B) is solved with its link group:
      # in the ring no branch outage cuts it off, opening the link does;
      # in the radial net the outage of A-B cuts off B and C together. The
      # import types C Isolated (branches only), which hid C's load from
      # every cut-off and counted C as cut off nowhere.
      ring = link_group_net(; ring = true)
      rres = runContingencies!(ring, vcat(generateN1Branches(ring), generateLinkOutages(ring)); parallel_enabled = false)
      @test all(r -> r.converged, rres)
      @test [(r.kind, r.shed_load_mw, r.error) for r in rres] == [(:branch, 0.0, nothing), (:branch, 0.0, nothing), (:branch, 0.0, nothing),
                                                                  (:link, 5.0, "islanded: bus C cut off, 5.0 MW load disconnected; the remaining network solved")]
      radial = link_group_net(; ring = false)
      # branch order: A-B, A-D
      @test [(r.shed_load_mw, r.error) for r in runContingencies!(radial, generateN1Branches(radial); parallel_enabled = false)] ==
            [(15.0, "islanded: buses B, C cut off, 15.0 MW load disconnected; the remaining network solved"),
             (20.0, "islanded: bus D cut off, 20.0 MW load disconnected; the remaining network solved")]
    end)() end

    @testset "Result tables stay aligned with long names" begin (function ()
      # CGMES bus and branch identifiers routinely exceed the column widths;
      # @sprintf pads but never truncates, so without fitting every following
      # column would shift (reported from a MicroGrid Assembled run).
      @test Sparlectra._fitColumn("short", 25) == "short"
      @test length(Sparlectra._fitColumn("TN_Border_ST23 -> BE-Busbar_2", 25)) == 25
      @test endswith(Sparlectra._fitColumn("TN_Border_ST23 -> BE-Busbar_2", 25), "…")
      @test Sparlectra._fitColumn("exactly_twenty_five_chars", 25) == "exactly_twenty_five_chars"
    end)() end

  end)() end
end

# The N-1 batch on worker threads against the serial batch.
# run_contingency_tests runs it in the pf profile; the threads profile
# (tools/run_gates.sh threads) repeats it with four threads.
function run_contingency_parallel_tests()
  @testset "sp_case14 full N-1: serial and parallel identical" begin (function ()
    net = load_fixture_net("sp_case14")
    before_branches = length(net.branchVec)
    before_vm = [n._vm_pu for n in net.nodeVec]
    cases = generateN1Branches(net)
    serial = runContingencies!(net, cases; parallel_enabled = false)
    @test length(serial) == length(cases)
    # three of the outages cut off a part of the feeder with load only
    @test all(r -> r.converged, serial)
    @test sort([r.shed_load_mw for r in serial if r.shed_load_mw > 0.0]) == [3.0, 7.0, 8.0, 12.0, 18.0]
    for max_tasks in (1, Threads.nthreads())
      par = runContingencies!(net, cases; parallel_enabled = true, parallel_max_tasks = max_tasks, parallel_min_work_items = 2)
      @test all(_contingency_results_equal(serial[i], par[i]) for i in eachindex(serial))
    end
    # progress callback (Web UI N-1 counter): one call per
    # finished outage, serial and parallel, each value of 1:total exactly
    # once with the right total, and the results unchanged by it.
    # Repeated 5x per path (threads rule: a single parallel run can pass
    # by luck); the callback runs on worker threads, so it locks.
    for parallel in (false, true), rep in 1:5
      seen = Tuple{Int,Int}[]
      seen_lock = ReentrantLock()
      cb = (done, total) -> lock(() -> push!(seen, (done, total)), seen_lock)
      with_progress = runContingencies!(net, cases; parallel_enabled = parallel, parallel_max_tasks = Threads.nthreads(), parallel_min_work_items = 2, progress = cb)
      @test length(seen) == length(cases)
      @test all(t -> t[2] == length(cases), seen)
      @test sort!(first.(seen)) == collect(1:length(cases))
      @test all(_contingency_results_equal(serial[i], with_progress[i]) for i in eachindex(serial))
    end
    # the same comparison over the case kind and the rescue ladder:
    # generator outages, and branch outages with the ladder [:warm, :dc]
    rows = [("generator outages", generateN1Generators(net), (;)), ("ladder [:warm, :dc]", cases, (; rescue_ladder = [:warm, :dc]))]
    for (label, kind_cases, kw) in rows
      ks = runContingencies!(net, kind_cases; parallel_enabled = false, kw...)
      kp = runContingencies!(net, kind_cases; parallel_enabled = true, parallel_max_tasks = 2, parallel_min_work_items = 2, kw...)
      @test length(ks) == length(kind_cases)
      @test all(_contingency_results_equal(ks[i], kp[i]) for i in eachindex(ks))
      parallel_comparison_report("N-1 $(label) on sp_case14")
    end
    # the base net is never mutated: same branch count, same voltages
    @test length(net.branchVec) == before_branches
    @test isequal([n._vm_pu for n in net.nodeVec], before_vm)
    parallel_comparison_report("N-1 batch on sp_case14 (5 repeats with progress)")
  end)() end
end

function run_contingency_case_tests()
  # case generation, weights, generator outages, overload report and the
  # start ladder of the N-1 batch
  (function ()
      @testset "case generation" begin (function ()
        net = load_fixture_net("sp_case14")
        cases = generateN1Branches(net)
        @test length(cases) == length(net.branchVec)
        @test all(c.kind === :branch for c in cases)
        lines_only = generateN1Branches(net; include_transformers = false)
        @test length(lines_only) == 15   # sp_case14: 15 lines, 2 transformers
        @test_throws ArgumentError ContingencyCase("x", :bus, "x")

        empty!(net.for001Contingencies)
        append!(net.for001Contingencies, [only(cases[1].elements), "NO_SUCH_BRANCH"])
        for001 = generateContingenciesFromFOR001(net)
        @test length(for001) == 2
        @test only(for001[2].elements) == "NO_SUCH_BRANCH"

        # parallel circuits share a component name; every circuit must get its
        # own disambiguated case and remove ITS branch, not always the first
        twin = Net(name = "n1_twin", baseMVA = 100.0)
        for b in ("A", "B")
          addBus!(net = twin, busName = b, vn_kV = 110.0)
        end
        addProsumer!(net = twin, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = twin, busName = "B", type = "ENERGYCONSUMER", p = 20.0, q = 5.0)
        addPIModelACLine!(net = twin, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = twin, fromBus = "A", toBus = "B", r_pu = 0.02, x_pu = 0.16, b_pu = 0.0, status = 1)
        ok_twin, _ = validate!(net = twin)
        @test ok_twin
        twin_names = [getCompName(b.comp) for b in twin.branchVec]
        if twin_names[1] == twin_names[2]
          twin_cases = generateN1Branches(twin)
          @test length(twin_cases) == 2
          @test only(twin_cases[1].elements) != only(twin_cases[2].elements)
          @test occursin("#", only(twin_cases[1].elements))
          twin_results = runContingencies!(twin, twin_cases; parallel_enabled = false)
          @test all(r -> r.converged, twin_results)
          # removing circuit 1 (low impedance) is a different case than
          # removing circuit 2: the remaining line differs, so do the voltages
          @test twin_results[1].min_vm_pu != twin_results[2].min_vm_pu
          println("contingency parallel-circuit disambiguation: RAN (shared component name)")
        else
          println("contingency parallel-circuit disambiguation: SKIPPED (builder gives parallel circuits unique names: $(twin_names))")
        end

        # screening filters (#331 Phase 2): a 380/110 kV net bridged by a
        # transformer, with rated lines, gives deterministic filter counts
        fnet = Net(name = "n1_filter", baseMVA = 100.0)
        addBus!(net = fnet, busName = "A", vn_kV = 380.0)
        addBus!(net = fnet, busName = "B", vn_kV = 380.0)
        addBus!(net = fnet, busName = "C", vn_kV = 110.0)
        addBus!(net = fnet, busName = "D", vn_kV = 110.0)
        addProsumer!(net = fnet, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = fnet, busName = "D", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
        addPIModelACLine!(net = fnet, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1, ratedS = 1200.0)
        addPIModelTrafo!(net = fnet, fromBus = "B", toBus = "C", r_pu = 0.01, x_pu = 0.10, b_pu = 0.0, status = 1, ratio = 1.0, shift_deg = 0.0)
        addPIModelACLine!(net = fnet, fromBus = "C", toBus = "D", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1, ratedS = 300.0)
        ok_f, _ = validate!(net = fnet)
        @test ok_f
        @test length(generateN1Branches(fnet)) == 3
        @test length(generateN1Branches(fnet; include_transformers = false)) == 2
        # voltage screen keeps the transformer (its high side is 380 kV) and the
        # 380 kV line, drops the 110 kV line
        @test length(generateN1Branches(fnet; min_vn_kV = 200.0)) == 2
        # rating screen: only the 1200 MVA line clears 500; the trafo is unrated
        @test length(generateN1Branches(fnet; min_sn_MVA = 500.0)) == 1
        @test length(generateN1Branches(fnet; min_sn_MVA = 1.0)) == 2
        # name pattern, regex and substring
        @test length(generateN1Branches(fnet; name_pattern = r"_ACL_")) == 2
        @test length(generateN1Branches(fnet; name_pattern = "_2WT_")) == 1
        @test length(generateN1Branches(fnet; name_pattern = "110")) == 1

        # per-case weight: default 1.0, explicit via the 4-arg constructor,
        # validated non-negative and finite
        @test ContingencyCase("x").weight == 1.0
        @test ContingencyCase("x", :branch, "x", 2.5).weight == 2.5
        @test_throws ArgumentError ContingencyCase("x", :branch, "x", -1.0)
      end)() end

      @testset "printer row limit and CSV writer" begin (function ()
        net = load_fixture_net("sp_case14")
        cases = generateN1Branches(net)[1:5]
        results = runContingencies!(net, cases; parallel_enabled = false)
        # max_rows caps the case rows: three of the five cases are printed
        txt = sprint(io -> printContingencyResults(io, results; max_rows = 3))
        @test count(l -> occursin(r"\sbranch\s", l), split(txt, '\n')) == 3
        # the writer follows output.csv_format: comma under the portable
        # locale, semicolon for excel_de; one row per case below the header
        csv = joinpath(mktempdir(), "n1.csv")
        @test withenv(() -> writeContingencyResultsCSV(csv, results), "LC_ALL" => "C.UTF-8") == csv
        lines = readlines(csv)
        @test length(lines) == length(results) + 1
        @test startswith(lines[1], "name,kind,elements,weight,converged,iterations,start_used")
        csv_de = joinpath(mktempdir(), "n1_de.csv")
        @test writeContingencyResultsCSV(csv_de, results; format = "excel_de") == csv_de
        @test startswith(readlines(csv_de)[1], "name;kind;elements;weight;converged;iterations;start_used")
      end)() end

      @testset "case weights (#331 Phase 2)" begin (function ()
        net = load_fixture_net("sp_case14")
        cases = generateN1Branches(net)[1:5]

        # applyContingencyWeights: looked up by name, default for unlisted names
        weights = Dict(cases[1].name => 3.0, cases[2].name => 0.25)
        weighted = applyContingencyWeights(cases, weights; default = 0.5)
        @test length(weighted) == length(cases)
        @test weighted[1].weight == 3.0
        @test weighted[2].weight == 0.25
        @test weighted[3].weight == 0.5           # unlisted name -> default

        # readContingencyWeightsCSV: semicolon, header + comment lines skipped
        dir = mktempdir()
        p1 = joinpath(dir, "w.csv")
        open(p1, "w") do io
          println(io, "name;weight")
          println(io, "# outage rates")
          println(io, cases[1].name, ";4.0")
          println(io, cases[2].name, ";1.5")
        end
        w1 = readContingencyWeightsCSV(p1)
        @test length(w1) == 2
        @test w1[cases[1].name] == 4.0
        # comma delimiter, no header line
        p2 = joinpath(dir, "w2.csv")
        open(p2, "w") do io
          println(io, cases[1].name, ",2.0")
        end
        @test readContingencyWeightsCSV(p2)[cases[1].name] == 2.0
        # a negative weight is rejected
        p3 = joinpath(dir, "w3.csv")
        open(p3, "w") do io
          println(io, cases[1].name, ";-2.0")
        end
        @test_throws ArgumentError readContingencyWeightsCSV(p3)

        # the weight is carried through to the result and shown in the table
        results = runContingencies!(net, weighted; parallel_enabled = false)
        @test all(results[i].weight == weighted[i].weight for i in eachindex(results))
        @test occursin("weight", sprint(io -> printContingencyResults(io, results)))

        # weight 0 is a pure ranking weight, NOT a skip switch: solving a case
        # with weight 0 gives the same outcome as weight 1, only the weight field
        # differs, so nothing is skipped. Dropping an outage is the filters' job.
        r1 = runContingencies!(net, [ContingencyCase(cases[1].name, :branch, only(cases[1].elements), 1.0)]; parallel_enabled = false)[1]
        r0 = runContingencies!(net, [ContingencyCase(cases[1].name, :branch, only(cases[1].elements), 0.0)]; parallel_enabled = false)[1]
        @test r0.weight == 0.0
        @test r1.weight == 1.0
        @test r0.converged == r1.converged    # same solve outcome, not skipped
        @test r0.iterations == r1.iterations
        @test r0.error == r1.error
      end)() end

      @testset "generator outages (#331 Phase 3)" begin (function ()
        net = load_fixture_net("sp_case14")
        gcases = generateN1Generators(net)
        # sp_case14 has 3 generator-type units (external grid plus two
        # machines); every case is kind = :gen
        @test length(gcases) == 3
        @test all(c -> c.kind === :gen, gcases)
        # generator names are not unique, so they are disambiguated by index
        @test all(c -> occursin("#", only(c.elements)), gcases)

        # Pg and name filters
        @test length(generateN1Generators(net; min_pg_MW = 1e9)) == 0
        @test length(generateN1Generators(net; name_pattern = r"NoSuchGen")) == 0

        # distributed slack flows through as a keyword; the batch still solves
        res_ds = redirect_stdout(devnull) do
          runContingencies!(net, gcases; parallel_enabled = false, distributed_slack_enabled = true)
        end
        @test count(r -> r.converged, res_ds) == 3

        # serial vs parallel identity for generator cases: run_contingency_parallel_tests

        # unknown generator element is reported, not thrown
        unk = runContingencies!(net, [ContingencyCase("NO_SUCH_GEN", :gen, "NO_SUCH_GEN")]; parallel_enabled = false)
        @test !unk[1].converged
        @test occursin("unknown generator", unk[1].error)

        # reference hand-over fixture (non-pegase): two separate areas, area
        # 2 = bus C (a regulating PV generator AND a fixed-injection PQ
        # generator) feeding load at D. Both areas carry a reference in the base
        # case. A generator outage that removes C's PV generator leaves area 2
        # with injection (the PQ unit) but no voltage reference: the island
        # takes that unit as its reference, with or without auto_slack (islands
        # always find themselves a reference); an area with load only goes
        # without supply.
        sg = Net(name = "n1_stranded_gen", baseMVA = 100.0)
        for b in ("A", "A2", "C", "D")
          addBus!(net = sg, busName = b, vn_kV = 110.0)
        end
        addProsumer!(net = sg, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = sg, busName = "A2", type = "ENERGYCONSUMER", p = 5.0, q = 1.0)
        addPIModelACLine!(net = sg, fromBus = "A", toBus = "A2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        addProsumer!(net = sg, busName = "C", type = "GENERATOR", p = 30.0, vm_pu = 1.02)  # PV (regulating, the area reference)
        addProsumer!(net = sg, busName = "C", type = "GENERATOR", p = 12.0, q = 3.0)         # PQ (fixed injection)
        addProsumer!(net = sg, busName = "D", type = "ENERGYCONSUMER", p = 20.0, q = 6.0)
        addPIModelACLine!(net = sg, fromBus = "C", toBus = "D", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        ok_sg, _ = validate!(net = sg)
        @test ok_sg
        sres = redirect_stdout(devnull) do
          runContingencies!(sg, generateN1Generators(sg); parallel_enabled = false, auto_slack = false)
        end
        smsgs = [r.error === nothing ? "converged" : r.error for r in sres]
        # slack generator removed: area 1 goes dead, and without auto_slack
        # area 2 alone has no slack to solve on
        @test any(m -> occursin("no slack bus registered", m), smsgs)
        # PV generator removed, the PQ unit survives and takes the reference;
        # PQ generator removed, the PV reference survives: both solve
        @test count(r -> r.converged, sres) == 2
        @test !any(m -> occursin("generation stranded", m), smsgs)
        # the default (auto_slack) solves area 2 on its own reference
        sauto = redirect_stdout(devnull) do
          runContingencies!(sg, generateN1Generators(sg); parallel_enabled = false)
        end
        @test all(r -> r.converged, sauto)
        @test only(r for r in sauto if r.error !== nothing).error == "islanded: buses A, A2 cut off, 5.0 MW load disconnected; the remaining network solved"

        # 0.30.2 reference priority on the shipped two-island case: the outage
        # of the north slack hands its island to the unit with the stated
        # priority (Brunntal_110, 2), not to the largest unit (Kesselau_110),
        # which takes over once the priorities are cleared
        pnet = importSCF(joinpath(dirname(@__DIR__), "data", "scf", "two_islands_prio.scf.json"))
        pslack = findfirst(Sparlectra.isSlack, pnet.prosumpsVec)
        pname = getCompName(pnet.prosumpsVec[pslack].comp)
        pcase = only(c for c in generateN1Generators(pnet) if only(c.elements) in (pname, string(pname, "#", pslack)))
        pplain = deepcopy(pnet)
        foreach(ps -> ps.referencePriority = 0, pplain.prosumpsVec)
        for (n, bus) in ((pnet, "Brunntal_110"), (pplain, "Kesselau_110"))
          r = only(redirect_stdout(devnull) do
            runContingencies!(n, [pcase]; parallel_enabled = false)
          end)
          @test r.converged
          @test occursin("reference taken over by bus $(bus) ", r.error)
        end
      end)() end

      @testset "overload reporting (#331 Phase 4)" begin (function ()
        # two parallel rated lines feed a load; removing one overloads the other
        net = Net(name = "n1_overload", baseMVA = 100.0)
        addBus!(net = net, busName = "A", vn_kV = 220.0)
        addBus!(net = net, busName = "B", vn_kV = 220.0)
        addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 100.0, q = 20.0)
        addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.005, x_pu = 0.04, b_pu = 0.0, status = 1, ratedS = 60.0)
        addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.005, x_pu = 0.04, b_pu = 0.0, status = 1, ratedS = 60.0)
        ok_o, _ = validate!(net = net)
        @test ok_o
        cases = generateN1Branches(net)
        @test length(cases) == 2
        res = runContingencies!(net, cases; parallel_enabled = false)
        # the surviving line is overloaded, reported as a structured OverloadRecord
        over = [r for r in res if !isempty(r.overloads)]
        @test !isempty(over)
        @test isa(over[1].overloads[1], OverloadRecord)
        @test over[1].overloads[1].loading_pct > 100.0
        @test over[1].max_branch_loading_pct == over[1].overloads[1].loading_pct
        # the record carries the base loading and the delta to it
        o1 = over[1].overloads[1]
        @test isfinite(o1.loading_base_pct) && o1.loading_base_pct < 100.0   # base within limits
        @test o1.delta_pct ≈ o1.loading_pct - o1.loading_base_pct
        @test o1.sn_MVA == 60.0
        @test o1.s_MVA ≈ o1.loading_pct / 100.0 * o1.sn_MVA
        # severity = weight * max(0, max_loading - 100) for a converged overload
        @test over[1].severity ≈ over[1].weight * (over[1].max_branch_loading_pct - 100.0)
        @test over[1].severity > 0.0

        # aggregate report over the batch
        rep = buildContingencyReport(res)
        @test rep.n_cases == 2
        @test rep.n_with_overload >= 1
        @test rep.worst_loading_pct > 100.0
        @test rep.worst_severity > 0.0
        @test rep.worst_severity_case != ""
        @test !isempty(rep.top_overloaded)
        txt = sprint(printContingencyReport, rep)
        @test occursin("Contingency report", txt)
        @test occursin("most-overloaded branches", txt)
        # parallel circuits share a name: three overload records of one name in
        # ONE contingency count that contingency once (case6495rte reported a
        # branch overloaded by 21045 of 9019 contingencies)
        rec = OverloadRecord("PAR", 112.0, 90.0, 22.0, 112.0, 100.0)
        twins = [ContingencyResult("out$(k)", :branch, ["out$(k)"], 1.0, true, 3, :warm, 1.0, 0.95, 112.0, 12.0, [rec, rec, rec], String[], 1, 0.0, nothing) for k in 1:2]
        @test buildContingencyReport(twins).top_overloaded == ["PAR" => 2]

        # the printer sorts a failed case to the top: cutting S-M leaves
        # nothing but load behind the slack
        isl = Net(name = "n1_shed", baseMVA = 100.0)
        for b in ("S", "M", "L1", "L2")
          addBus!(net = isl, busName = b, vn_kV = 110.0)
        end
        addProsumer!(net = isl, busName = "S", type = "EXTERNALNETWORKINJECTION", referencePri = "S", vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = isl, busName = "M", type = "ENERGYCONSUMER", p = 2.0, q = 1.0)
        addProsumer!(net = isl, busName = "L1", type = "ENERGYCONSUMER", p = 7.0, q = 2.0)
        addProsumer!(net = isl, busName = "L2", type = "ENERGYCONSUMER", p = 3.0, q = 1.0)
        addPIModelACLine!(net = isl, fromBus = "S", toBus = "M", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = isl, fromBus = "M", toBus = "L1", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = isl, fromBus = "L1", toBus = "L2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        validate!(net = isl)
        cut = getCompName(getNetBranch(net = isl, fromBus = "S", toBus = "M").comp)
        sres = runContingencies!(isl, [ContingencyCase(cut)]; parallel_enabled = false)
        # a failed/islanded case has NaN severity so it sorts to the TOP
        @test isnan(sres[1].severity)
        combined = vcat(sres, res)
        out = sprint(io -> printContingencyResults(io, combined))          # default :severity sort
        @test findfirst(sres[1].name, out)[1] < findfirst(over[1].name, out)[1]
        # :none keeps input order (islanded case first, as given)
        out_input = sprint(io -> printContingencyResults(io, combined; sort_by = :none))
        @test findfirst(sres[1].name, out_input)[1] < findfirst(res[end].name, out_input)[1]
      end)() end

      @testset "start-value ladder (#331 Phase 1)" begin (function ()
        net = load_fixture_net("sp_case14")
        cases = generateN1Branches(net)

        # default [:warm]: converged cases report :warm, failed cases :none
        base = runContingencies!(net, cases; tol = 1e-8)
        @test all(r -> r.converged ? r.start_used === :warm : r.start_used === :none, base)
        # :warm starts from the solved base voltages even when the imported
        # net carries a flat-start flag (power_flow.flatstart = true): the
        # flag only changes how the BASE case starts, so every outage takes
        # the same iterations and lands on the same solution. Before 0.31.1
        # the flag turned each :warm stage into a plain flat start
        # (case6495rte: no outage converged).
        flagged = load_fixture_net("sp_case14")
        flagged.flatstart = true
        warm_flag = runContingencies!(flagged, cases; tol = 1e-8)
        @test [r.iterations for r in warm_flag] == [r.iterations for r in base]
        @test all(isapprox(a.min_vm_pu, b.min_vm_pu; atol = 1e-9) || (isnan(a.min_vm_pu) && isnan(b.min_vm_pu)) for (a, b) in zip(warm_flag, base))
        # the table gains a start column, the CSV a start_used field
        @test occursin("start", sprint(io -> printContingencyResults(io, base[1:3])))

        # ladder validation: non-empty, allowed stages only, no duplicates
        @test_throws ArgumentError runContingencies!(net, cases[1:1]; rescue_ladder = Symbol[])
        @test_throws ArgumentError runContingencies!(net, cases[1:1]; rescue_ladder = [:warm, :warm])
        @test_throws ArgumentError runContingencies!(net, cases[1:1]; rescue_ladder = [:warm, :bogus])
        # the config section validates the same way
        @test Sparlectra.SparlectraConfig(Dict("contingency" => Dict("rescue_ladder" => ["warm", "dc"]))).contingency.rescue_ladder == [:warm, :dc]
        @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict("contingency" => Dict("rescue_ladder" => ["warm", "warm"])))

        # a longer ladder never loses a case that already converged warm, and its
        # extra stages only ever help (bitwise-equal for the warm-converging cases)
        longer = runContingencies!(net, cases; rescue_ladder = [:warm, :dc, :flat], tol = 1e-8)
        @test count(r -> r.converged, longer) >= count(r -> r.converged, base)
        @test all(base[i].converged ? _contingency_results_equal(base[i], longer[i]) : true for i in eachindex(base))
        # serial vs parallel identity with a multi-stage ladder:
        # run_contingency_parallel_tests
      end)() end

      @testset "non-converged base case runs the solver rescue ladder (#331)" begin (function ()
        # a mild net seeded with a deliberately bad start: the plain solve from
        # that seed diverges, but the solver rescue ladder (alternate start)
        # recovers it. runContingencies! must rescue the base rather than fall
        # straight to the flat template.
        function _bad_seed_net()
          n = Net(name = "n1_base_rescue", baseMVA = 100.0)
          for b in ("S", "M", "L")
            addBus!(net = n, busName = b, vn_kV = 110.0)
          end
          addProsumer!(net = n, busName = "S", type = "EXTERNALNETWORKINJECTION", referencePri = "S", vm_pu = 1.0, va_deg = 0.0)
          addProsumer!(net = n, busName = "L", type = "ENERGYCONSUMER", p = 40.0, q = 15.0)
          addPIModelACLine!(net = n, fromBus = "S", toBus = "M", r_pu = 0.02, x_pu = 0.10, b_pu = 0.0, status = 1)
          addPIModelACLine!(net = n, fromBus = "M", toBus = "L", r_pu = 0.02, x_pu = 0.10, b_pu = 0.0, status = 1)
          validate!(net = n)
          n.flatstart = false
          for node in n.nodeVec
            getNodeType(node) === Sparlectra.Slack && continue
            node._vm_pu = 0.02
            node._va_deg = -179.0
          end
          return n
        end
        # pre-conditions: plain fails, the rescue ladder converges
        _, erg_plain = runpf!(_bad_seed_net(), 30, 1e-8, 0; islands_enabled = true)
        @test erg_plain != 0
        _, erg_rescue = runpf!(_bad_seed_net(), PowerFlowConfig(rescue = true, islands_enabled = true, max_iter = 30, tol = 1e-8))
        @test erg_rescue == 0

        # the batch must take the rescue branch (no flat-fallback warning) and
        # produce converged, warm-started contingencies
        base_net = _bad_seed_net()
        ccases = generateN1Branches(base_net)
        logs, results = Test.collect_test_logs() do
          runContingencies!(base_net, ccases; parallel_enabled = false)
        end
        # the base was rescued, so the FLAT-fallback warning must NOT fire (the
        # direct proof that the rescue branch was taken before the flat fallback)
        @test !any(occursin("did not converge even with the solver rescue ladder", string(l.message)) for l in logs)
        # the batch ran the outages on the rescued (warm) base: at least one
        # outage keeps the net solvable and converges warm from it (had the base
        # fallen to the flat template, there would be no rescued warm state)
        @test length(results) == length(ccases)
        @test any(r -> r.converged && r.start_used === :warm, results)

        # #456: the rescue and the :apslf stage solve on the batch's own
        # keywords. sp_case14 with distributed slack, seeded so badly that the
        # base solve fails: the rescued template must carry the distributed
        # solution (the flat-start reference), not the single-slack one the
        # rescue used to fall back to (template angles were 4.8 degrees off the
        # distributed reference and equal to the single-slack one).
        function _bad_seed_14()
          n = load_fixture_net("sp_case14")
          n.flatstart = false
          for node in n.nodeVec
            getNodeType(node) === Sparlectra.Slack && continue
            node._vm_pu = 0.02
            node._va_deg = -179.0
          end
          return n
        end
        function _flat_ref(; kw...)
          n = load_fixture_net("sp_case14")
          n.flatstart = true
          _, erg = runpf!(n, 30, 1e-8, 0; islands_enabled = true, kw...)
          return (n, erg)
        end
        # the participation warnings of pg-weighted sharing on this case are
        # expected and not the subject here
        _, (ref_ds, ref_ss, erg_seed, engine) = Test.collect_test_logs() do
          redirect_stdout(devnull) do
            ds = _flat_ref(distributed_slack_enabled = true)
            ss = _flat_ref()
            _, e = runpf!(_bad_seed_14(), 30, 1e-8, 0; islands_enabled = true, distributed_slack_enabled = true)
            eng = Sparlectra.Batch.ScenarioEngine(_bad_seed_14(); pf_kwargs = (; distributed_slack_enabled = true))
            (ds, ss, e, eng)
          end
        end
        # pre-conditions: the seed defeats the plain solve, and the two slack
        # models give clearly different angles on this case
        @test ref_ds[2] == 0 && ref_ss[2] == 0
        ref_ds, ref_ss = ref_ds[1], ref_ss[1]
        @test erg_seed != 0
        dva(a, b) = maximum(abs(a.nodeVec[i]._va_deg - b.nodeVec[i]._va_deg) for i in eachindex(a.nodeVec))
        @test dva(ref_ds, ref_ss) > 1.0
        @test engine.base_converged
        @test dva(engine.template, ref_ds) < 1e-4
        # the :apslf stage reaches the same distributed-slack solution as the
        # :warm stage on every outage both solve (it used to differ by up to
        # 30 loading points: a single-slack solve)
        net14 = load_fixture_net("sp_case14")
        cases14 = generateN1Branches(net14)
        _, (warm14, apslf14) = Test.collect_test_logs() do
          redirect_stdout(devnull) do
            w = runContingencies!(net14, cases14; parallel_enabled = false, distributed_slack_enabled = true, rescue_ladder = [:warm], tol = 1e-8)
            a = runContingencies!(net14, cases14; parallel_enabled = false, distributed_slack_enabled = true, rescue_ladder = [:apslf], tol = 1e-8)
            (w, a)
          end
        end
        both = [i for i in eachindex(warm14) if warm14[i].converged && apslf14[i].converged]
        @test !isempty(both)
        @test all(i -> apslf14[i].start_used === :apslf, both)
        @test maximum(abs(warm14[i].max_branch_loading_pct - apslf14[i].max_branch_loading_pct) for i in both) < 1e-3
      end)() end

  end)()
  return true
end

# The array path of the N-1 batch (outage_solver.jl, block_lu.jl) against
# the power flow on a working copy, which stays reachable with
# compact_outages = false, and its factorization against a dense solve.
function run_outage_solver_tests()
  B = Sparlectra.Batch

  @testset "block factorization against a dense solve" begin (function ()
    # a ring with chords, 12 buses, diagonally dominant 2x2 blocks with
    # fixed, uneven numbers
    n = 12
    links = vcat([(i, i % n + 1) for i in 1:n], [(1, 6), (3, 9), (4, 11)])
    neighbours = [sort!(unique(vcat(i, [b for (a, b) in links if a == i], [a for (a, b) in links if b == i]))) for i in 1:n]
    order = B._block_elimination_order([filter(!=(i), neighbours[i]) for i in 1:n])
    @test sort(order) == 1:n
    pos = invperm(order)
    rows = [sort!(pos[neighbours[order[p]]]) for p in 1:n]
    ptr = cumsum(vcat(1, length.(rows)))
    col = reduce(vcat, rows)
    p = B.BlockPattern(n, ptr, col, [ptr[i] - 1 + findfirst(==(i), rows[i]) for i in 1:n])
    sym = B.BlockLuSymbolic(p)
    block(i, j, s) = i == j ? (9.0 + s * i, 1.0, -2.0, 8.0 + 0.5i) : (sin(i + 2j), cos(3i - j), sin(2i * j), -cos(i + j) * s)
    matrix(s) = NTuple{4,Float64}[block(i, j, s(i, j)) for i in 1:n for j in rows[i]]
    function dense(a)
      A = zeros(2n, 2n)
      for i in 1:n, q in ptr[i]:(ptr[i+1]-1)
        j = col[q]
        A[2i-1, 2j-1], A[2i-1, 2j], A[2i, 2j-1], A[2i, 2j] = a[q]
      end
      return A
    end
    b = [(cos(1.0i), sin(3.0i)) for i in 1:n]
    solution(f) = collect(Iterators.flatten(B._block_solve!(copy(b), f, sym)))
    a = matrix((i, j) -> 1.0)
    w = Vector{NTuple{4,Float64}}(undef, n)
    f = B.BlockLuFactor(sym)
    @test B._block_factor_rows!(f, sym, p, a, w, 1:n)
    @test solution(f) ≈ dense(a) \ collect(Iterators.flatten(b)) rtol = 1.0e-12

    # a change at two buses: only the dependent rows, the same solution, and
    # the copy of these rows brings the first factorization back
    changed = [2, 5]
    a2 = matrix((i, j) -> i in changed && j in changed ? 3.0 : 1.0)
    rows_again = B._block_dependent_rows!(Int[], sym, changed, fill(false, n))
    @test issorted(rows_again) && changed ⊆ rows_again
    g = copy(f)
    @test B._block_factor_rows!(g, sym, p, a2, w, rows_again)
    @test solution(g) ≈ dense(a2) \ collect(Iterators.flatten(b)) rtol = 1.0e-12
    B._block_copy_rows!(g, f, sym, rows_again)
    @test solution(g) == solution(f)

    # a singular pivot block is reported, not divided by
    a2[p.diag[1]] = (1.0, 2.0, 2.0, 4.0)
    @test !B._block_factor_rows!(g, sym, p, a2, w, 1:1)
  end)() end

  # the outages of a net the batch can meet: branches, units, both at once,
  # correlated events and a sample of the pairs
  function outage_cases(net)
    cases = vcat(generateN1Branches(net), generateN1Generators(net), generateCorrelatedEvents(net; busbars = true, substations = true, links = false))
    pairs = generateBranchPairs(net)
    return vcat(cases, pairs[1:max(1, length(pairs) ÷ 40):end])
  end
  close_to(a::Float64, b::Float64, tol) = isequal(a, b) || abs(a - b) <= tol
  function same_result(a::ContingencyResult, b::ContingencyResult)
    exact = (:name, :kind, :elements, :weight, :converged, :iterations, :start_used, :voltage_violations, :island_count, :error)
    all(isequal(getfield(a, f), getfield(b, f)) for f in exact) || return false
    [o.name for o in a.overloads] == [o.name for o in b.overloads] || return false
    return close_to(a.max_vm_pu, b.max_vm_pu, 1.0e-10) && close_to(a.min_vm_pu, b.min_vm_pu, 1.0e-10) && close_to(a.max_branch_loading_pct, b.max_branch_loading_pct, 1.0e-6) && close_to(a.shed_load_mw, b.shed_load_mw, 1.0e-9)
  end
  # how many of the cases the arrays solve; -1 without an outage solver
  function solved_on_arrays(net, cases; kwargs...)
    engine = B._engine_with_outage_solver(B.ScenarioEngine(net; pf_kwargs = (; auto_slack = true, kwargs...)))
    engine.outage_solver === nothing && return -1
    work = B.OutageWork(engine.outage_solver)
    return count(it -> B._compact_outage_result(engine, work, it; cold = false) !== nothing, B._engine_items_from_cases(engine.template, engine.names, cases))
  end

  @testset "outages on arrays equal the power flow on a working copy" begin (function ()
    # per case the options that take a different way through the solver
    limits_off = (; qlimits_enabled = false)
    shared = (; distributed_slack_enabled = true)
    rows = [
      ("sp_case14", [(;), shared, (; warm_active_set = false)]),
      ("sp_case14_qu", [(;)]),              # Q(U) units
      ("sp_case16_islands", [(;), shared]),         # three islands
      ("sp_case60", [(;), limits_off, (; warm_cold_check = true)]),   # closed links, a three-winding transformer
      ("sp_case188", [(;), shared, (; rescue_ladder = [:warm, :dc])]),
    ]
    for (name, options) in rows
      net = load_fixture_net(name)
      cases = outage_cases(net)
      for kw in options
        # warnings about P limits (distributed slack) are not the subject
        _, (arrays, full) = Test.collect_test_logs() do
          redirect_stdout(devnull) do
            map(compact -> runContingencies!(net, cases; parallel_enabled = false, compact_outages = compact, kw...), (true, false))
          end
        end
        different = [a.name for (a, b) in zip(arrays, full) if !same_result(a, b)]
        @test (name, kw, different) == (name, kw, String[])
        @test any(r -> r.converged, arrays)
      end
      _, handled = Test.collect_test_logs(() -> solved_on_arrays(net, cases))
      @test handled >= 0.95 * length(cases)
    end
  end)() end

  # an outage that splits the network is solved in islands on the working
  # copy; options that address a bus hold there as on the arrays
  @testset "bus names and distributed slack weights in split networks" begin (function ()
    compare(net, cases; kw...) = Test.collect_test_logs() do
      redirect_stdout(devnull) do
        map(compact -> runContingencies!(net, cases; parallel_enabled = false, compact_outages = compact, kw...), (true, false))
      end
    end
    event(net, ks) = ContingencyCase("out " * join(ks, "+"), :explicit, contingency_names(net).branch[ks])
    # the case file names bus 3 "3" and its component "Bus_3_1"; the clamp of
    # the warm active set reaches the bus under its own name
    zeng = Sparlectra.importSCF(joinpath(@__DIR__, "fixtures", "scf", "case14_zeng.scf.json"))
    @test any(getCompName(zeng.nodeVec[i].comp) != name for (name, i) in zeng.busDict)
    cases = [event(zeng, ks) for ks in ([10, 16, 20], [10, 11, 17], [9, 10, 15], [1], [2])]
    _, (arrays, full) = compare(zeng, cases)
    @test [a.name for (a, b) in zip(arrays, full) if !same_result(a, b)] == String[]
    # weights by bus index and by bus name are the same weights
    net = load_fixture_net("sp_case14")
    by_index = Dict("1" => 1.0, "2" => 1.0, "3" => 1.0, "6" => 3.0, "8" => 2.0)
    name_of = Dict(i => name for (name, i) in net.busDict)
    by_name = Dict(name_of[parse(Int, k)] => w for (k, w) in by_index)
    cases = [event(net, ks) for ks in ([3, 9, 10], [4, 7, 11], [1], [2])]
    rows = map((by_index, by_name)) do weights
      last(compare(net, cases; qlimits_enabled = false, distributed_slack_enabled = true, distributed_slack_p_mode = :explicit, distributed_slack_weights = weights))
    end
    for other in (rows[1][2], rows[2][1], rows[2][2])
      @test [a.name for (a, b) in zip(rows[1][1], other) if !same_result(a, b)] == String[]
    end
  end)() end

  @testset "couplers with a current limit" begin (function ()
    # three sections A1, A2, A3 in a ring of couplers with the reference on
    # A1, a unit with a wide and one with a narrow Q band on A2 and A3, a
    # shunt, and three lines to B and C, one of them open at B
    net = Net(name = "coupler_limit", baseMVA = 100.0)
    foreach(b -> addBus!(net = net, busName = b, vn_kV = 110.0), ("A1", "A2", "A3", "B", "C"))
    line(f, t; kw...) = addPIModelACLine!(net = net, fromBus = f, toBus = t, r_pu = 0.01, x_pu = 0.06, b_pu = 0.02, status = 1, ratedS = 200.0; kw...)
    for (f, t) in (("A1", "A2"), ("A2", "A3"), ("A3", "A1"))
      addLink!(net = net, fromBus = f, toBus = t)
    end
    @test_throws ArgumentError addLink!(net = net, fromBus = "A1", toBus = "A2", iMax_kA = -1.0)
    line("A1", "B")
    line("A2", "B")
    line("A3", "C")
    line("B", "C")
    line("A2", "C"; to_status = 0)
    addProsumer!(net = net, busName = "A1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "A1")
    addProsumer!(net = net, busName = "A2", type = "SYNCHRONOUSMACHINE", p = 30.0, vm_pu = 1.02, qMin = -60.0, qMax = 60.0)
    addProsumer!(net = net, busName = "A3", type = "SYNCHRONOUSMACHINE", p = 20.0, vm_pu = 1.02, qMin = -10.0, qMax = 20.0)
    addProsumer!(net = net, busName = "A3", type = "ENERGYCONSUMER", p = 40.0, q = 12.0)
    addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 50.0, q = 15.0)
    addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 35.0, q = 10.0)
    addShunt!(net = net, busName = "A2", pShunt = 0.0, qShunt = 12.0)
    @test all(l -> l.iMax_kA === nothing && isnan(linkLoading(l)), net.linkVec)
    @test_throws ArgumentError setLinkLimit!(net.linkVec[1], 0.0)
    @test length(net.linkVec) == 3
    cases = vcat(generateN1Branches(net), generateN1Generators(net))
    plain = redirect_stdout(() -> runContingencies!(net, cases; compact_outages = false), devnull)
    @test all(r -> !any(o -> o.name in contingency_names(net).link, r.overloads), plain)

    # low limits, so that every coupler reports its loading
    foreach(l -> setLinkLimit!(l, 0.0005), net.linkVec)
    names = contingency_names(net)
    arrays, full = map(c -> redirect_stdout(() -> runContingencies!(net, cases; parallel_enabled = false, compact_outages = c, tol = 1.0e-8), devnull), (true, false))
    @test [a.name for (a, b) in zip(arrays, full) if !same_result(a, b)] == String[]
    # the units of the station are left to the working copy, no other outage is
    @test solved_on_arrays(net, cases) == length(generateN1Branches(net))
    # the loading is the one of a power flow with the branch taken out
    for (k, r) in enumerate(arrays[1:4])
      hand = deepcopy(net)
      br = hand.branchVec[k]
      br.status = br.from_status = br.to_status = 0
      @test last(redirect_stdout(() -> runpf!(hand, 40, 1.0e-10, 0), devnull)) == 0
      calcNetLosses!(hand)
      calcLinkFlowsKCL!(hand)
      for (n, l) in zip(names.link, hand.linkVec)
        s = hypot(l.pFlow_MW, l.qFlow_MVar)
        want = 100.0 * s / (sqrt(3.0) * 110.0 * hand.nodeVec[l.fromBus]._vm_pu) / 0.0005
        @test linkLoading(l) ≈ want rtol = 1.0e-9
        found = [o.loading_pct for o in r.overloads if o.name == n]
        @test want <= 100.0 ? isempty(found) : isapprox(only(found), want; rtol = 1.0e-6)
      end
    end
    # the base value next to the outage, and the report of a power flow
    base = deepcopy(net)
    redirect_stdout(() -> runpf!(base, 40, 1.0e-10, 0), devnull)
    calcNetLosses!(base)
    calcLinkFlowsKCL!(base)
    o = first(o for o in arrays[1].overloads if o.name in names.link)
    @test o.loading_base_pct ≈ linkLoading(base.linkVec[findfirst(==(o.name), names.link)]) rtol = 1.0e-6

    # no outage that overloads a coupler is screened away: limits between the
    # base value and the highest value of an outage
    for scale in (1.05, 1.2, 1.5, 2.0)
      foreach((l, b) -> setLinkLimit!(l, scale * max(b.iFrom_kA, 1.0e-3)), net.linkVec, base.linkVec)
      truth = redirect_stdout(() -> runContingencies!(net, cases), devnull)
      flagged = redirect_stdout(() -> runContingencies!(net, cases; screening_mode = :flag), devnull)
      @test [t.name for (t, f) in zip(truth, flagged) if f.screened && (!t.converged || !isempty(t.overloads))] == String[]
    end

    # the limit survives the case file
    path = joinpath(mktempdir(), "coupler_limit.scf.json")
    exportSCF(net; file = path, case_name = "coupler_limit")
    @test [l.iMax_kA for l in importSCF(path).linkVec] == [l.iMax_kA for l in net.linkVec]
  end)() end

  @testset "outages left to the power flow" begin (function ()
    net = load_fixture_net("sp_case60")
    engine = B._engine_with_outage_solver(B.ScenarioEngine(net))
    work = B.OutageWork(engine.outage_solver)
    handed_back(case) = B._compact_outage_result(engine, work, only(B._engine_items_from_cases(engine.template, engine.names, [case])); cold = false) === nothing
    # an open coupler splits a bus the arrays hold as one, a slack unit takes
    # the reference with it
    @test all(handed_back, generateLinkOutages(net))
    slack = findfirst(isSlack, net.prosumpsVec)
    @test handed_back(only(filter(c -> only(c.elements) == engine.names.gen[slack], generateN1Generators(net))))
    # solver options that change the step or the start keep the whole batch
    # on the power flow
    for kw in ((; merit_enabled = true), (; trust_region_enabled = true), (; start_projection = true), (; qlimit_enforcement_mode = :classic_simultaneous), (; not_a_keyword = 1))
      @test B._outage_kw_unsupported(kw) === only(keys(kw))
    end
    # a Q(U) unit under damping: the trial step holds the injection
    @test solved_on_arrays(load_fixture_net("sp_case14_qu"), ContingencyCase[]; autodamp = true) == -1
  end)() end

  @testset "a bus held at the voltage limit is inside the band" begin (function ()
    # two buses held at exactly 1.1 pu, the upper limit: whether the last
    # digit of |V| lands above it must not decide
    net = load_fixture_net("sp_case14")
    for u in net.prosumpsVec
      (isSlack(u) || Sparlectra.isRegulating(u)) && (u.vm_pu = 1.1)
    end
    for compact in (true, false)
      results = runContingencies!(net, generateN1Branches(net); parallel_enabled = false, compact_outages = compact, qlimits_enabled = false)
      solved = filter(r -> r.converged, results)
      @test !isempty(solved)
      held = Set(Sparlectra.getPosumerBusIndex(u) for u in net.prosumpsVec if isSlack(u) || Sparlectra.isRegulating(u))
      names = Set(name for (name, i) in net.busDict if i in held)
      @test all(r -> isdisjoint(r.voltage_violations, names), solved)
    end
  end)() end
  return true
end
