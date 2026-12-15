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

# file: lib/SparlectraAdapters/test/test_legacy_solver_interface.jl
# purpose: legacy profile: the testsets of test/test_solver_interface.jl that pin an earlier
#          change (an issue, a bug, a bit-identity or off-path guarantee).
#          They moved here unchanged from test_solver_interface.jl; the helpers they use
#          are defined in that file, which the legacy group includes first.
using Sparlectra
using Test

function run_legacy_solver_interface_tests()

    @testset "Q-limit guard and active-set status" begin (function ()
      net = createTest3BusNet()
      bus = geNetBusIdx(net = net, busName = "STATION1")
      qmin_pu = [-Inf, 0.0, -Inf]
      qmax_pu = [Inf, 0.0, Inf]
      bus_types = [:PQ, :PV, :Slack]
      S = ComplexF64[0.0 + 0.0im, 0.1 + 0.0im, 0.0 + 0.0im]
      guarded = Sparlectra._apply_qlimit_guard_to_rectangular_active_set!(
        net,
        bus_types,
        S,
        zeros(Float64, 3),
        qmin_pu,
        qmax_pu;
        min_q_range_pu = 1e-4,
        zero_range_mode = :lock_pq,
        narrow_range_mode = :prefer_pq,
        log = false,
        verbose = 0,
      )
      @test guarded == [bus]
      @test bus_types[bus] == :PQ
      @test length(net.qLimitLog) == 1

      # The locked bus starts from the voltage its own fixed injection gives
      # against its neighbours, not from the machine setpoint: its bus
      # equation holds at the start, every other bus keeps its start value.
      Y3 = Sparlectra.createYBUS(net = net, sparse = true, printYBUS = false)
      V3 = ComplexF64[1.02, 1.04, 1.0]
      V3_before = copy(V3)
      sweeps = Sparlectra._start_guarded_buses_from_fixed_injection!(V3, Y3, S, guarded)
      @test sweeps >= 1
      @test abs(V3[bus] * conj((Y3 * V3)[bus]) - S[bus]) < 1e-9
      @test all(V3[k] == V3_before[k] for k in eachindex(V3) if k != bus)

      # Regression (case_SyntheticUSA island 1 did not converge with the
      # guard on): every PV machine of sp_case1354 with a zero Q band at 0
      # and a setpoint of 1.06 pu it cannot hold, its bus voltage at that
      # setpoint (as the importer starts a PV bus). Locked at the setpoint
      # Newton stopped at the iteration limit, damped or not; started from
      # the fixed injection it converges in 7 iterations and every guarded
      # bus ends PQ with zero generator Q. The run uses autodamp = true, the
      # template default, on purpose: with 259 of 260 machines locked the
      # network is almost all PQ and undamped Newton fails here from either
      # start. With the bus voltages left at 1.0 pu below the setpoint (a
      # state the importer does not produce) the old start converged
      # undamped in 10 iterations and the new one does not, because the
      # corrected magnitudes make the first full step larger; damped, both
      # starts converge there (measured).
      zb_net = SparlectraAdapters.createNetFromMatPowerFile(filename = joinpath(dirname(@__DIR__), "data", "mpower", "sp_case1354.m"))
      zb_pv = Set(k for (k, n) in enumerate(zb_net.nodeVec) if Sparlectra.getNodeType(n) == Sparlectra.PV)
      for ps in zb_net.prosumpsVec
        (Sparlectra.isGenerator(ps) && ps.comp.cFrom_bus in zb_pv) || continue
        ps.minQ = 0.0
        ps.maxQ = 0.0
        ps.vm_pu = 1.06
      end
      foreach(k -> Sparlectra.setVmVa!(node = zb_net.nodeVec[k], vm_pu = 1.06), zb_pv)
      Sparlectra.buildQLimits!(zb_net)
      _, zb_erg = runpf!(zb_net, 30, 1e-8, 0; qlimits_enabled = true, qlimit_guard = true, qlimit_guard_min_q_range_pu = 0.02, autodamp = true)
      @test zb_erg == 0
      @test Sparlectra.rectangular_pf_status(zb_net).guarded_narrow_q_pv_buses == length(zb_pv)
      @test all(Sparlectra.getNodeType(zb_net.nodeVec[k]) == Sparlectra.PQ for k in zb_pv)
      @test all(abs(something(zb_net.nodeVec[k]._qƩGen, NaN)) < 1e-9 for k in zb_pv)

      bus_types[bus] = :PV
      changed, reenabled = Sparlectra.active_set_q_limits!(
        net,
        2,
        3;
        get_qreq_pu = _ -> 0.2,
        is_pv = b -> (bus_types[b] == :PV),
        make_pq! = (b, _qclamp, _side) -> (bus_types[b] = :PQ),
        make_pv! = b -> (bus_types[b] = :PV),
        qmin_pu = qmin_pu,
        qmax_pu = qmax_pu,
        pv_orig_mask = trues(3),
        allow_reenable = false,
        q_hyst_pu = 0.0,
        cooldown_iters = 0,
        qlimit_guard_max_switches = 1,
        qlimit_guard_freeze_after_repeated_switching = true,
      )
      @test !changed
      @test !reenabled
      @test bus_types[bus] == :PV
      @test length(net.qLimitLog) == 1

      function zero_range_pv_net()
        guarded_net = createTest3BusNet()
        guarded_bus = geNetBusIdx(net = guarded_net, busName = "STATION1")
        guarded_net.nodeVec[guarded_bus]._nodeType = Sparlectra.PV
        empty!(guarded_net.qmin_pu)
        append!(guarded_net.qmin_pu, [-Inf, 0.0, -Inf])
        empty!(guarded_net.qmax_pu)
        append!(guarded_net.qmax_pu, [Inf, 0.0, Inf])
        return guarded_net
      end

      # switching the guard off leaves the zero-headroom bus unlocked
      opt_out_net = zero_range_pv_net()
      redirect_stdout(devnull) do
        runpf!(opt_out_net; config = PowerFlowConfig(max_iter = 0, qlimits = QLimitConfig(guard = false)))
      end
      @test isempty(opt_out_net.qLimitLog)

      # a run stopped by the switching cap names the key, its value and the
      # buses that reached it (the guard's lock counts as the bus's first
      # switch, so a cap of 1 stops the run)
      capped_net = zero_range_pv_net()
      redirect_stdout(devnull) do
        runpf!(capped_net; config = PowerFlowConfig(qlimits = QLimitConfig(guard = true, guard_max_switches = 1)))
      end
      capped = Sparlectra.rectangular_pf_status(capped_net)
      @test capped.reason === :max_switching_exceeded
      @test occursin("power_flow.qlimits.guard.max_switches = 1", capped.reason_text)
      @test occursin("STATION1 (1x)", capped.reason_text)
    end)() end

  return true
end
