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
#
# file: test/test_short_circuit.jl
# purpose: short-circuit verification beyond the hand values of
#          fast/ref_hand_calculations.jl: bus selection and argument checks,
#          the safety-flag contract (default, warning, result flag),
#          asynchronous-machine lower-bound flagging, converter sources,
#          short_circuit.c_factor and converter_current_factor config
#          coverage, and the contraction of closed-link groups. This file
#          needs no CGMES fixtures.

using Test
using Sparlectra

const _SC = SparlectraAdapters.CGMESImporter.CGMESShortCircuitData

_sc_feeder(; bus, ikmax_A = nothing, ikmin_A = nothing, rx_max = nothing, rx_min = nothing, name = "Feeder") =
  (mrid = name, name = name, bus = bus, maxInitialSymShCCurrent_A = ikmax_A, minInitialSymShCCurrent_A = ikmin_A, maxR1ToX1Ratio = rx_max, minR1ToX1Ratio = rx_min, maxR0ToX0Ratio = nothing, maxZ0ToZ1Ratio = nothing, ikSecond = nothing, governorSCD = nothing)

_sc_machine(; bus, xdpp = nothing, ratedS = nothing, ratedU = nothing, name = "G1") =
  (mrid = name, name = name, bus = bus, satDirectSubtransX_pu = xdpp, satDirectTransX_pu = nothing, r0_pu = nothing, x0_pu = nothing, r2_pu = nothing, x2_pu = nothing, earthing = nothing, ratedS_MVA = ratedS, ratedU_kV = ratedU)

_sc_asm(; bus, ilr = nothing, rx = nothing, ratedS = nothing, ratedU = nothing, p_mech = nothing, efficiency = nothing, cosphi = nothing, pole_pairs = nothing, name = "M1") =
  (mrid = name, name = name, bus = bus, iaIrRatio = ilr, rxLockedRotorRatio = rx, efficiency_percent = efficiency, ratedMechanicalPower_MW = p_mech, polePairNumber = pole_pairs, ratedS_MVA = ratedS, ratedU_kV = ratedU, ratedPowerFactor = cosphi)

_sc_pec(; bus, maxIFault = nothing, ratedS = nothing, ratedU = nothing, name = "PEC1") =
  (mrid = name, name = name, bus = bus, maxIFault_pu = maxIFault, ratedS_MVA = ratedS, ratedU_kV = ratedU)

_sc_data(; enis = NamedTuple[], machines = NamedTuple[], asms = NamedTuple[], pecs = NamedTuple[]) = _SC(enis, machines, NamedTuple[], NamedTuple[], NamedTuple[], asms, pecs)

# 110 kV feeder bus with one line to a second 110 kV bus.
function _sc_two_bus_net(; r_pu = 0.05, x_pu = 0.5)
  net = Net(name = "sc_two_bus", baseMVA = 100.0)
  addBus!(net = net, busName = "B1", vn_kV = 110.0)
  addBus!(net = net, busName = "B2", vn_kV = 110.0)
  # b_pu deliberately non-zero: IEC drops line charging, so it must not
  # change the result (asserted in fast/ref_hand_calculations.jl).
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B2", r_pu = r_pu, x_pu = x_pu, b_pu = 0.2, status = 1)
  return net
end

# 110 kV chain B1 - B2 - B3, both lines (0.05 + j0.5) pu, and the feeder at
# B1 (10 kA, R/X 0.1) of the converter tests.
function _sc_pec_chain()
  net = Net(name = "sc_pec", baseMVA = 100.0)
  for b in ("B1", "B2", "B3")
    addBus!(net = net, busName = b, vn_kV = 110.0)
  end
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B2", r_pu = 0.05, x_pu = 0.5, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "B2", toBus = "B3", r_pu = 0.05, x_pu = 0.5, b_pu = 0.0, status = 1)
  feeder = _sc_feeder(bus = "B1", ikmax_A = 10_000.0, ikmin_A = 8_000.0, rx_max = 0.1, rx_min = 0.1)
  return net, feeder
end

# multi-island SC fixture: n feeder-fed rings of m buses with declared Sk''
function _sc_sweep_net(n, m)
  net = Net(name = "sc_sweep_$(n)x$(m)", baseMVA = 100.0)
  for k in 1:n
    name = i -> "S$(k)_B$(i)"
    for i in 1:m
      addBus!(net = net, busName = name(i), vn_kV = 110.0)
    end
    addExternalGrid!(net = net, busName = name(1), vm_pu = 1.0, sk_max_MVA = 2000.0 + 100.0 * k, sk_min_MVA = 1500.0, rx_max = 0.1, internal_impedance = false)
    for i in 1:m
      addPIModelACLine!(net = net, fromBus = name(i), toBus = name(i == m ? 1 : i + 1), r_pu = 0.001, x_pu = 0.004, b_pu = 0.0, status = 1)
    end
  end
  ok, _ = validate!(net = net)
  @test ok
  return net
end

function run_short_circuit_tests()
  @testset "Short circuit (IEC 60909-0)" begin (function ()
    @testset "bus selection, argument checks and system frequency" begin (function ()
      # the hand values of this two-bus net are in fast/ref_hand_calculations.jl;
      # here only what the reference does not cover
      net = _sc_two_bus_net()
      sc = _sc_data(enis = [_sc_feeder(bus = "B1", ikmax_A = 10_000.0, rx_max = 0.1)])
      r = runShortCircuit!(net, sc; case = :max)
      row2 = only(row for row in r.rows if row.bus == "B2")
      @test row2.status === :ok
      # buses list variant selects a single bus and gives the all-bus value
      rb = runShortCircuit!(net, sc; buses = ["B2"], case = :max)
      @test length(rb.rows) == 1 && rb.rows[1].bus == "B2"
      @test isapprox(rb.rows[1].ik_kA, row2.ik_kA; rtol = 1e-12)
      @test_throws ArgumentError runShortCircuit!(net, sc; buses = ["NOPE"], case = :max)
      @test_throws ArgumentError runShortCircuit!(net, sc; case = :typical)
      # System frequency: Ik'' uses R and X as given (X already at the network
      # frequency), drops the line capacitance, and kappa by method b,
      # 1.02 + 0.98·e^(-3R/X), contains no f. A line from per-km capacitance
      # gets 6/5 times b at 60 Hz; Ik'' and kappa stay bit identical.
      sc_at(f) = begin
        n = Net(name = "sc_freq", baseMVA = 100.0, nominal_frequency_hz = f)
        addBus!(net = n, busName = "B1", vn_kV = 110.0)
        addBus!(net = n, busName = "B2", vn_kV = 110.0)
        addACLinePerKm!(net = n, fromBus = "B1", toBus = "B2", length_km = 30.0, r_ohm_per_km = 0.12, x_ohm_per_km = 0.39, c_nf_per_km = 9.5)
        (n, runShortCircuit!(n, sc; case = :max))
      end
      n50, r50 = sc_at(50.0)
      n60, r60 = sc_at(60.0)
      @test isapprox(n60.branchVec[1].b_pu / n50.branchVec[1].b_pu, 6 / 5; rtol = 1e-14)
      @test [row.ik_kA for row in r60.rows] == [row.ik_kA for row in r50.rows]
      @test [row.kappa for row in r60.rows] == [row.kappa for row in r50.rows]
      @test [row.ip_kA for row in r60.rows] == [row.ip_kA for row in r50.rows]
    end)() end


    @testset "asynchronous machine: default R/X, missing data, minimum case" begin (function ()
      # the hand motor impedance Z_M and S from P/(eta cos phi) are in
      # fast/ref_hand_calculations.jl
      net = Net(name = "sc_motor", baseMVA = 100.0)
      addBus!(net = net, busName = "M1", vn_kV = 10.0)

      # Missing locked-rotor R/X: §6.7.2 default (0.10 — MV, ≥ 1 MW per pole
      # pair) is substituted AND flagged; the motor still contributes.
      sc_rx = _sc_data(asms = [_sc_asm(bus = "M1", ilr = 5.0, ratedS = 5.0, ratedU = 10.0, p_mech = 4.0, pole_pairs = 2.0)])
      rrx = @test_logs (:warn, r"no usable rxLockedRotorRatio") match_mode = :any runShortCircuit!(net, sc_rx; case = :max)
      @test rrx.rows[1].status === :ok
      @test rrx.rows[1].contains_defaulted_data == true
      @test isapprox(rrx.rows[1].rx_ratio, 0.10; rtol = 1e-9)

      # Incomplete |Z_M| data (no iaIrRatio): skipped with the island-wide
      # lower-bound flag — never a silent guess.
      sc_bad = _sc_data(asms = [_sc_asm(bus = "M1", ratedS = 5.0, ratedU = 10.0)])
      rbad = @test_logs (:warn, r"no usable iaIrRatio") match_mode = :any runShortCircuit!(net, sc_bad; case = :max)
      @test rbad.rows[1].status === :no_source   # motor was the only source
      @test rbad.rows[1].contains_defaulted_data == true
      @test any(occursin("lower bound", reason) for reason in rbad.rows[1].reasons)

      # Motors never contribute to the minimum case: with a feeder present
      # the max/min gap at the motor bus exceeds the pure c-factor ratio.
      net2 = _sc_two_bus_net()
      sc2 = _sc_data(enis = [_sc_feeder(bus = "B1", ikmax_A = 10_000.0, ikmin_A = 10_000.0, rx_max = 0.1, rx_min = 0.1)], asms = [_sc_asm(bus = "B2", ilr = 5.0, rx = 0.1, ratedS = 20.0, ratedU = 110.0)])
      r2max = runShortCircuit!(net2, sc2; case = :max)
      r2min = runShortCircuit!(net2, sc2; case = :min)
      b2max = only(row for row in r2max.rows if row.bus == "B2")
      b2min = only(row for row in r2min.rows if row.bus == "B2")
      # identical declared feeder currents → without the motor the ratio would
      # be exactly c_max/c_min = 1.10; the motor lifts only the max case
      @test b2max.ik_kA / b2min.ik_kA > 1.2
      @test b2max.contains_defaulted_data == false && b2min.contains_defaulted_data == false
    end)() end

    @testset "island without a source reports :no_source, isolated buses :isolated" begin (function ()
      net = Net(name = "sc_islands", baseMVA = 100.0)
      addBus!(net = net, busName = "A1", vn_kV = 110.0)
      addBus!(net = net, busName = "A2", vn_kV = 110.0)
      addBus!(net = net, busName = "C1", vn_kV = 110.0)
      addPIModelACLine!(net = net, fromBus = "A1", toBus = "A2", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
      sc = _sc_data(enis = [_sc_feeder(bus = "A1", ikmax_A = 5_000.0, rx_max = 0.1)])
      r = runShortCircuit!(net, sc; case = :max)
      by_bus = Dict(row.bus => row for row in r.rows)
      @test by_bus["A1"].status === :ok
      @test by_bus["A2"].status === :ok
      @test by_bus["C1"].status === :no_source
      @test isnan(by_bus["C1"].ik_kA)
      @test by_bus["C1"].contains_defaulted_data == true
      @test any(occursin("no short-circuit source", reason) for reason in by_bus["C1"].reasons)
      # an island of converter units alone:
      # a PowerElectronicsConnection without maxIFault at C1 (20 MVA) and a
      # machine on a wind unit at C2 (30 MVA), both 110 kV, k = 1.2. No
      # voltage source, so every bus gets the arithmetic sum of the
      # converter currents, Ik'' = k (S1 + S2) / (sqrt(3) 110 kV)
      # = 1.2 * 50 / 190.526 = 0.31492 kA, ip = sqrt(2) Ik'' without kappa,
      # flagged, no lower bound; with the factor off nothing feeds and the
      # island stays :no_source
      addBus!(net = net, busName = "C2", vn_kV = 110.0)
      addPIModelACLine!(net = net, fromBus = "C1", toBus = "C2", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
      conv = _sc_data(enis = [_sc_feeder(bus = "A1", ikmax_A = 5_000.0, rx_max = 0.1)], pecs = [_sc_pec(bus = "C1", ratedS = 20.0, ratedU = 110.0)], machines = [merge(_sc_machine(bus = "C2", ratedS = 30.0, ratedU = 110.0, name = "W1"), (converter_unit = "WindGeneratingUnit",))])
      ik_hand = 1.2 * (20.0 + 30.0) / (sqrt(3.0) * 110.0)
      on = Dict(row.bus => row for row in run_with_expected_warnings(() -> runShortCircuit!(net, conv; case = :max, converter_current_factor = 1.2), ["short-circuit: "]).rows)
      for b in ("C1", "C2")
        @test on[b].status === :ok
        @test isapprox(on[b].ik_kA, ik_hand; rtol = 1e-12)
        @test isapprox(on[b].ip_kA, sqrt(2.0) * ik_hand; rtol = 1e-12)
        @test on[b].contains_defaulted_data && !on[b].lower_bound
        @test "short-circuit: converter-only island, arithmetic sum, no voltage source" in on[b].reasons
      end
      @test on["A1"].ik_kA == by_bus["A1"].ik_kA
      off = Dict(row.bus => row for row in run_with_expected_warnings(() -> runShortCircuit!(net, conv; case = :max), ["short-circuit: "]).rows)
      @test all(off[b].status === :no_source && off[b].lower_bound for b in ("C1", "C2"))
    end)() end

    @testset "closed-link groups are one node, as in the power flow" begin (function ()
      # Ring A-B-D-A (ring = false drops B-D) with bus C on B through a
      # closed link only, plus E-F: two buses joined by a closed link and no
      # branch. Feeder at A (10 kA max, 8 kA min), optional feeder at C
      # (5 kA max, 4 kA min), R/X 0.1 for both.
      function link_net(ring::Bool)
        net = Net(name = "sc_link_group", baseMVA = 100.0)
        for b in ("A", "B", "C", "D", "E", "F")
          addBus!(net = net, busName = b, vn_kV = 110.0)
        end
        addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = net, fromBus = "A", toBus = "D", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
        ring && addPIModelACLine!(net = net, fromBus = "B", toBus = "D", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
        addLink!(net = net, fromBus = "B", toBus = "C", status = 1)
        addLink!(net = net, fromBus = "E", toBus = "F", status = 1)
        # the marking the power flow sees: C, E and F have no branch
        markIsolatedBuses!(net = net)
        return net
      end
      feeder_a = _sc_feeder(bus = "A", ikmax_A = 10_000.0, ikmin_A = 8_000.0, rx_max = 0.1, rx_min = 0.1, name = "QA")
      feeder_c = _sc_feeder(bus = "C", ikmax_A = 5_000.0, ikmin_A = 4_000.0, rx_max = 0.1, rx_min = 0.1, name = "QC")
      rows(net, enis, case; sweep = :solves) = Dict(row.bus => row for row in runShortCircuit!(net, _sc_data(enis = enis); case = case, sweep_method = sweep).rows)

      @testset "switch-only bus reports the Ik'' of its group ($(ring ? "ring" : "radial"))" for ring in (true, false)
        net = link_net(ring)
        @test net.isoNodes == sort([net.busDict[b] for b in ("C", "E", "F")])
        for case in (:max, :min)
          r = rows(net, [feeder_a], case)
          @test r["C"].status === :ok
          @test r["C"].ik_kA == r["B"].ik_kA
          @test r["C"].island == r["B"].island
          @test isfinite(r["C"].ik_kA)
          ring || continue
          # a source on the switch-only bus C: the hand Ik'' with and without
          # it is in fast/ref_hand_calculations.jl. Here the impedance of the
          # contracted node, Z_B' = Z_QC parallel (Z_QA + (2/3) Z_L) with
          # Z_Q = c Un/(sqrt(3) Ik_declared) at R/X 0.1 and Z_L = (0.01 + j0.1) 121 ohm,
          # and the selected-inverse sweep on the same contracted matrix
          c, ia, ic = case === :max ? (1.10, 10_000.0, 5_000.0) : (1.00, 8_000.0, 4_000.0)
          zq = ik_A -> (z = c * 110_000.0 / (sqrt(3.0) * ik_A); x = z / sqrt(1.0 + 0.1^2); 0.1 * x + im * x)
          zb_c = 1.0 / (1.0 / zq(ic) + 1.0 / (zq(ia) + (2.0 / 3.0) * (0.01 + 0.1im) * 121.0))
          r1 = rows(net, [feeder_a, feeder_c], case)
          @test isapprox(r1["B"].zk_ohm, abs(zb_c); rtol = 1e-9)
          @test r1["C"].ik_kA == r1["B"].ik_kA
          rt = rows(net, [feeder_a, feeder_c], case; sweep = :takahashi)
          @test all(isapprox(rt[b].ik_kA, r1[b].ik_kA; rtol = 1e-10) for b in ("A", "B", "C", "D"))
        end
      end

      @testset "group without a branch stays isolated" begin
        net = link_net(true)
        r = rows(net, [feeder_a, _sc_feeder(bus = "E", ikmax_A = 5_000.0, rx_max = 0.1, name = "QE")], :max)
        for b in ("E", "F")
          @test r[b].status === :isolated
          @test isnan(r[b].ik_kA)
        end
        # one group, one island
        @test r["E"].island == r["F"].island
        @test r["E"].island != r["A"].island
      end
    end)() end

    run_short_circuit_parallel_tests()
  end)() end
end

# The parallel sweeps against the serial sweep. run_short_circuit_tests runs
# them in the pf profile; the threads profile (tools/run_gates.sh threads)
# repeats them with four threads.
function run_short_circuit_parallel_tests()
  @testset "converter sweep: parallel equals serial" begin (function ()
    # the threaded sweep only reads the converter sums formed before the
    # spawn and gives the serial rows bitwise, over repeated runs
    net, feeder = _sc_pec_chain()
    pec_data = _sc_data(enis = [feeder], pecs = [_sc_pec(bus = "B2", maxIFault = 1.2, ratedS = 20.0, ratedU = 110.0)])
    serial = runShortCircuit!(net, pec_data; case = :max, parallel_enabled = false)
    for _ in 1:5
      par = runShortCircuit!(net, pec_data; case = :max, parallel_enabled = true, parallel_max_tasks = Threads.nthreads(), parallel_min_work_items = 2)
      @test isequal(par.rows, serial.rows)
    end
    parallel_comparison_report("sc converter sweep (5 repeats)")
  end)() end

end
