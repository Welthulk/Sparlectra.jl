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

# file: test/test_multi_area.jl
# purpose: multi-area state estimation, two-level method (1.2.0): the area
#          partition against the area column of the MATPOWER file, the
#          link-group rule, the border information against the Schur
#          complement of the integrated gain matrix, and the estimate
#          against the power flow (noise-free rows) and against runse!
#          on the same noisy rows.

using Test
using Sparlectra
using Random
using LinearAlgebra
using Logging

const _MA_CASE118 = Ref{Any}(nothing)

# the solved sp_case118, imported and solved once per process; every caller
# gets its own copy
function _ma_case118()
  path = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case118.scf.json")
  if _MA_CASE118[] === nothing
    net = Sparlectra.import_case(path, Sparlectra.load_sparlectra_config()).net
    runpf!(net, 60, 1e-10, 0)
    _MA_CASE118[] = net
  end
  return deepcopy(_MA_CASE118[]), path
end

# The area runs of one pass on worker threads against the serial loop. Run
# in the se profile and, repeated with four threads, in the threads profile
# (tools/run_gates.sh threads).
function run_multi_area_parallel_tests()
  @testset "multi-area estimation, parallel equals serial" begin (function ()
    net, _ = _ma_case118()
    meas = generateMeasurementsFromPF(net; noise = true, rng = MersenneTwister(5))
    function _ma_with(parallel::Bool)
      active = Sparlectra.active_sparlectra_config()
      pf = Sparlectra._copy_powerflow_with(active.powerflow; islands_parallel_min_buses = 1)
      rt = Sparlectra.RuntimeConfig(parallel = Sparlectra.ParallelRuntimeConfig(enabled = parallel))
      cfg = Sparlectra._sparlectra_config_with(active; powerflow = pf, runtime = rt)
      return Sparlectra.with_sparlectra_config(() -> runse_multi_area!(deepcopy(net), meas; compare_integrated = false, update_net = false), cfg)
    end
    serial = _ma_with(false)
    # single-threaded both sides take the serial loop, one comparison is enough
    repeats = Threads.nthreads() > 1 ? 5 : 1
    for _ = 1:repeats
      par = _ma_with(true)
      @test par.voltages == serial.voltages
      @test par.objectiveJ == serial.objectiveJ
      @test par.border_change == serial.border_change
    end
    parallel_comparison_report("multi-area SE, three areas ($(repeats) repeat$(repeats == 1 ? "" : "s"))")
  end)() end
end

function run_multi_area_tests()
  @testset "multi-area state estimation" begin

    @testset "a closed link group is never cut" begin (function ()
      # A1-A2-A3-A4 ring with the coupler A3-A3a. The list puts A3a in area
      # 1 and A3 in area 2: the group goes to the area of its representative
      # A3 (lowest bus index), with a note.
      net = Net(name = "ma_link", baseMVA = 100.0)
      for b in ("A1", "A2", "A3", "A3a", "A4")
        addBus!(net = net, busName = b, vn_kV = 110.0)
      end
      addPIModelACLine!(net = net, fromBus = "A1", toBus = "A2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "A2", toBus = "A3", r_pu = 0.012, x_pu = 0.09, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "A3", toBus = "A4", r_pu = 0.011, x_pu = 0.085, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "A4", toBus = "A1", r_pu = 0.01, x_pu = 0.07, b_pu = 0.0, status = 1)
      addProsumer!(net = net, busName = "A1", type = "EXTERNALNETWORKINJECTION", referencePri = "A1", vm_pu = 1.02, va_deg = 0.0)
      addProsumer!(net = net, busName = "A2", type = "ENERGYCONSUMER", p = 30.0, q = 10.0)
      addProsumer!(net = net, busName = "A3", type = "ENERGYCONSUMER", p = 12.0, q = 4.0)
      addProsumer!(net = net, busName = "A3a", type = "ENERGYCONSUMER", p = 3.0, q = 1.0)
      addProsumer!(net = net, busName = "A4", type = "ENERGYCONSUMER", p = 20.0, q = 6.0)
      addLink!(net = net, fromBus = "A3", toBus = "A3a", status = 1)
      _, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
      @test erg == 0
      part = area_partition(net; areas = Dict("A1" => 1, "A2" => 1, "A3" => 2, "A3a" => 1, "A4" => 2))
      @test part.area_of_bus == [1, 1, 2, 2, 2]
      @test length(part.notes) == 1 && occursin("A3a", only(part.notes))
      Vpf = [nd._vm_pu * cis(deg2rad(nd._va_deg)) for nd in net.nodeVec]
      meas = generateMeasurementsFromPF(net)
      r = runse_multi_area!(deepcopy(net), meas; partition = part)
      @test r.converged
      @test maximum(abs.(r.voltages .- Vpf)) < 1e-5
    end)() end

    @testset "sp_case118: border information, power flow, runse!" begin (function ()
      net, _ = _ma_case118()
      Vpf = [nd._vm_pu * cis(deg2rad(nd._va_deg)) for nd in net.nodeVec]
      part = area_partition(net)
      cfg = Sparlectra.state_estimation_config()
      tol = cfg.tol
      # noise-free rows: the optimum of both estimates is the power flow
      # state (J = 0), an independent truth. Both runs stop once their step
      # is below tol, approaching from different sides: 10 tol per state.
      clean = generateMeasurementsFromPF(net)
      ma = Sparlectra._runse_two_level(net, clean, cfg, part)
      @test ma.converged
      @test maximum(abs.(abs.(ma.V) .- abs.(Vpf))) < 10 * tol
      @test maximum(abs.(angle.(ma.V ./ Vpf))) < 10 * tol
      # the sum of the area models is the Schur complement of the gain
      # matrix of the integrated estimate onto the border variables (rows
      # and interiors of the areas are disjoint), both at the power flow
      # state. The integrated gain comes from the estimator core, not from
      # the area code; the reference angle column of an area without the
      # slack is derived, so this checks it too.
      lin = Ref{Any}(nothing)
      Sparlectra._runse_with_config!(deepcopy(net), clean, cfg; linearization = lin)
      l = lin[]
      nb, s = l.nbus, l.slackIdx
      col(b, q) = q === :vm ? nb - 1 + b : (b < s ? b : b - 1)
      H = l.cap.H
      G = Matrix(H' * Diagonal(l.cap.w) * H)
      bcols = [col(b, q) for (b, q) in ma.vars]
      icols = setdiff(1:size(G, 1), bcols)
      Sint = G[bcols, bcols] - G[bcols, icols] * (G[icols, icols] \ G[icols, bcols])
      Asum, _ = Sparlectra._se_coordinator_system([ma.runs[a].model for a in part.areas], ma.vix, length(ma.vars))
      @test norm(Asum - Sint) / norm(Sint) < 1e-6
      # noisy rows: the fixed point is the estimate of runse! on the same
      # rows, J and dof included
      noisy = generateMeasurementsFromPF(net; noise = true, rng = MersenneTwister(1))
      ri = runse!(deepcopy(net), noisy)
      Vi = ri.voltages
      r = runse_multi_area!(deepcopy(net), noisy)
      @test r.converged && r.passes <= 6
      @test maximum(abs.(abs.(r.voltages) .- abs.(Vi))) < 10 * tol
      @test maximum(abs.(angle.(r.voltages ./ Vi))) < 10 * tol
      @test isapprox(r.objectiveJ, ri.objectiveJ; rtol = 1e-6) && r.dof == ri.dof
      @test r.comparison.max_dvm_pu < 10 * tol && r.comparison.integrated_converged
      @test all(x -> !isfinite(x.difference_sigma) || abs(x.difference_sigma) < 1e-2, r.comparison.rows)
      @test length(r.borders) == length(part.border_buses) && sum(a.rows for a in r.areas) == length(noisy)
      # PMU angles in one area without the slack (its offset is an interior
      # state of that area)
      sb = findfirst(nd -> getNodeType(nd) == Sparlectra.Slack, net.nodeVec)
      pa = first(a for a in part.areas if a != part.area_of_bus[sb])
      pmu = [b for b in eachindex(net.nodeVec) if part.area_of_bus[b] == pa][1:5:end]
      withPmu = generateMeasurementsFromPF(net; noise = true, rng = MersenneTwister(3), includeVa = true, vaBusIdxs = pmu, vaRefOffsetDeg = 7.0)
      rp = runse_multi_area!(deepcopy(net), withPmu; compare_integrated = false)
      rpi = runse!(deepcopy(net), withPmu)
      @test rp.converged && maximum(abs.(rp.voltages .- rpi.voltages)) < 10 * tol
      # refused: PMU rows in two areas, an area without rows
      both = generateMeasurementsFromPF(net; includeVa = true, vaBusIdxs = [b for b in eachindex(net.nodeVec) if !(b in part.border_buses)][1:20:end])
      @test_throws "more than one area" runse_multi_area!(deepcopy(net), both; compare_integrated = false)
      none1 = [m for m in clean if Sparlectra._se_area_owner(net, part, m) != 1]
      @test_throws "area 1 has no active measurement" runse_multi_area!(deepcopy(net), none1; compare_integrated = false)
      # bad data: three gross errors, one on the P flow of a tie branch.
      # The normalized residuals use the exact covariance of the whole
      # estimate, so the elimination sequence, the residuals and the stop
      # reason are those of runse_diagnostics on the same rows.
      bad = copy(noisy)
      kt = findfirst(m -> m.typ == Sparlectra.PflowMeas && m.branchIdx == first(part.tie_branches) && m.direction === :from, bad)
      kp = findfirst(m -> m.typ == Sparlectra.PinjMeas && m.busIdx == 30, bad)
      kq = findfirst(m -> m.typ == Sparlectra.QflowMeas && m.branchIdx == 50, bad)
      for (k, d) in ((kt, 40.0), (kp, -35.0), (kq, 25.0))
        m = bad[k]
        bad[k] = Sparlectra.Measurement(typ = m.typ, value = m.value + d * m.sigma, sigma = m.sigma, busIdx = m.busIdx, branchIdx = m.branchIdx, direction = m.direction, id = m.id)
      end
      di = runse_diagnostics(deepcopy(net), bad)
      dm = runse_multi_area_diagnostics(deepcopy(net), bad)
      @test [t.id for t in dm.trace] == [t.id for t in di.eliminations]
      @test bad[kt].id in [t.id for t in dm.trace]
      @test all(isapprox(a.normalized_residual_before, b.normalized_residual_before; rtol = 1e-4) for (a, b) in zip(dm.trace, di.eliminations))
      @test dm.stop_reason === di.stop_reason === :consistent
    end)() end

    @testset "tap regulators: inside an area estimated, on a tie branch not" begin (function ()
      # sp_case118 with stored ratio changers (1 % per step) on all nine
      # transformers, true steps between -3 and +3 (trafo 162, 8-28, at 0).
      # Bus 28 moved to area 2 makes 162 a tie branch (rule 1 of the
      # concept: its step would couple two areas, reason :tie_branch). The
      # reference is runse! with 162 excluded, the same model. The passes
      # keep the regulators continuous and fix them once at the converged
      # border: fixed every pass, nine regulators settled 1 to 5 steps off.
      stored(ratio, step) = Sparlectra.SETapChangerSet(ratio_n = ratio, changers = [Sparlectra.SETapChanger(name = "RTC", mrid = "_rtc", kind = :ratio, role = :ratio, side = :from, du = 0.01, neutral = 0, low = -8, high = 8, step = step)], origin = :cgmes)
      net, _ = _ma_case118()
      truth = Dict(162 => 0, 163 => 2, 164 => -3, 165 => 1, 166 => -2, 167 => 3, 168 => -1, 169 => 2, 170 => -2)
      for (k, st) in truth
        b = net.branchVec[k]
        b.se_tap_changers = stored(b.ratio, st)
        b.tap_ratio = b.ratio * (1 + st * 0.01)
      end
      runpf!(net, 60, 1e-10, 0)
      meas = generateMeasurementsFromPF(net; noise = true, rng = MersenneTwister(4))
      for k in keys(truth)
        b = net.branchVec[k]
        b.se_tap_changers = stored(b.ratio, 0)
        b.tap_ratio = b.ratio
        setTapEstimation!(net; trafo = k, mode = :ratio)
      end
      areas = Dict(getCompName(nd.comp) => (getCompName(nd.comp) == "28" ? 2 : Int(nd._area)) for nd in net.nodeVec)
      part = area_partition(net; areas = areas)
      @test 162 in part.tie_branches && all(k -> !(k in part.tie_branches), 163:170)
      r = with_logger(NullLogger()) do
        runse_multi_area!(deepcopy(net), meas; partition = part)
      end
      tie = getCompName(net.branchVec[162].comp)
      ri = with_logger(NullLogger()) do
        with_state_estimation_config(tap_estimation = Sparlectra.TapEstimationConfig(exclude = [tie])) do
          runse!(deepcopy(net), meas)
        end
      end
      tol = Sparlectra.state_estimation_config().tol
      @test r.converged && ri.converged
      @test maximum(abs.(r.voltages .- ri.voltages)) < 10 * tol
      @test r.comparison.integrated_converged && r.comparison.max_dvm_pu < 10 * tol
      step(rows, k) = only(t.step_fixed for t in rows if t.name == getCompName(net.branchVec[k].comp))
      @test all(step(r.tapEstimates, k) == step(ri.tapEstimates, k) == truth[k] for k in 163:170)
      @test all(t.reason === :tie_branch && t.status === :not_estimated for t in r.tapEstimates if t.name == tie)
      # the tie transformer sits in two subnets but has one row; the release
      # per area matches the integrated decision for all nine
      @test count(t -> t.name == tie, r.tapEstimates) == 1
      @test length(r.comparison.tap_release) == 9 && r.comparison.tap_release_differences == 0
      # a release that differs is a row with same = false: here the
      # integrated side kept 163 out
      maRows = [t for t in r.tapEstimates]
      intRows = [t.name == getCompName(net.branchVec[163].comp) ? merge(t, (status = :not_estimated, reason = :unobservable)) : t for t in maRows]
      rel = Sparlectra._se_tap_release_compare(maRows, intRows)
      @test count(t -> !t.same, rel) == 1 && only(t.branch for t in rel if !t.same) == 163
    end)() end

    @testset "sp_case10_areas, the shipped small case" begin (function ()
      # data/scf/sp_case10_areas (tools/build_demo_cases.jl): three areas
      # from the bus areas of the file, three tie lines, the coupler
      # Marbach_110 - Marbach_110b inside area 2, the released ratio changer
      # of Oberried_110_20 in area 3. The file holds step 0, the table comes
      # from the power flow at step +2: the step is known by construction.
      dir = joinpath(pkgdir(Sparlectra), "data", "scf")
      ref = Sparlectra.SparlectraConfig(Dict())
      net = Sparlectra.import_case(joinpath(dir, "sp_case10_areas.scf.json"), ref).net
      name(b) = getCompName(net.nodeVec[b].comp)
      part = area_partition(net)
      @test part.areas == [1, 2, 3]
      @test sort([getCompName(net.branchVec[k].comp) for k in part.tie_branches]) == ["Kirchau_Marbach", "Lindwerk_Oberried", "Nesselau_Pfaffing"]
      @test sort(name.(part.border_buses)) == sort(["Kirchau_110", "Marbach_110", "Lindwerk_110", "Oberried_110", "Nesselau_110", "Pfaffing_110"])
      @test part.area_of_bus[net.busDict["Marbach_110b"]] == 2
      trafo = only(k for (k, br) in enumerate(net.branchVec) if getCompName(br.comp) == "Oberried_110_20")
      @test net.branchVec[trafo].tap_est_mode === :ratio
      res = Sparlectra.with_sparlectra_config(ref) do
        readMeasurementTable!(net; file = joinpath(dir, "sp_case10_areas.measurements.csv"))
        meas = Measurement[m for m in net.measurements]
        with_logger(NullLogger()) do
          (ri = runse!(deepcopy(net), meas), rm = runse_multi_area!(deepcopy(net), meas))
        end
      end
      ri, rm = res.ri, res.rm
      tol = Sparlectra.state_estimation_config().tol
      @test ri.converged && rm.converged
      step(rows) = only(t.step_fixed for t in rows if t.name == "Oberried_110_20")
      @test step(ri.tapEstimates) == step(rm.tapEstimates) == 2
      # runse! reports the coupled busbars as one voltage, the comparison
      # inside the result holds the integrated estimate per bus
      @test rm.comparison.max_dvm_pu < 10 * tol && rm.comparison.max_dva_deg < rad2deg(10 * tol)
      @test rm.dof == ri.dof && isapprox(rm.objectiveJ, ri.objectiveJ; rtol = 1e-6)
      @test rm.comparison.tap_release_differences == 0
    end)() end

    run_multi_area_parallel_tests()
  end
end
