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

# file: lib/SparlectraAdapters/test/test_legacy_upfc_control.jl
# purpose: legacy profile: the testsets of test/test_upfc_control.jl that pin an earlier
#          change (an issue, a bug, a bit-identity or off-path guarantee).
#          They moved here unchanged from test_upfc_control.jl; the helpers they use
#          are defined in that file, which the legacy group includes first.
using Sparlectra
using Test

function run_legacy_upfc_control_tests()
  # cut from testset: UPFC composite controller (#325)
  (function ()
    # two parallel corridors between source A and sink B (the series-reactance
    # loop fixture) plus a PQ machine at M2: the shunt converter of the UPFC on
    # corridor A-M2. Series target on A->M2, shunt target at the load bus B.
    function _build_upfc_net(; load_p = 80.0, load_q = 20.0)
      net = Net(name = "upfc_test_loop", baseMVA = 100.0)
      for b in ("A", "M1", "M2", "B")
        addBus!(net = net, busName = b, vn_kV = 110.0)
      end
      addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
      addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = load_p, q = load_q)
      addProsumer!(net = net, busName = "M2", type = "GENERATOR", p = 0.0, q = 0.0)
      addPIModelACLine!(net = net, fromBus = "A", toBus = "M1", r_pu = 0.01, x_pu = 0.10, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "M1", toBus = "B", r_pu = 0.01, x_pu = 0.10, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "A", toBus = "M2", r_pu = 0.02, x_pu = 0.20, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = net, fromBus = "M2", toBus = "B", r_pu = 0.02, x_pu = 0.20, b_pu = 0.0, status = 1)
      ok, msg = validate!(net = net)
      ok || error("test net invalid: $msg")
      return net
    end
    _solved_state(net) = ([n._vm_pu for n in net.nodeVec], [n._va_deg for n in net.nodeVec])
      # ---- full model (#326): DC-link-coupled UPFC ---------------------------
      # a meshed corridor with the shunt converter at the SENDING bus I and the
      # UPFC on the line I->J; the parallel path S->L lets the UPFC steer the
      # I->J flow. Diagram:
      #   S(slack) --- I ==[UPFC]== J --- L(load)      S ---------------- L
      #                (shunt at I)                     (parallel path)
      function _build_upfc_mesh(; load_p = 90.0, load_q = 30.0)
        net = Net(name = "upfc_full_mesh", baseMVA = 100.0)
        for b in ("S", "I", "J", "L")
          addBus!(net = net, busName = b, vn_kV = 110.0)
        end
        addProsumer!(net = net, busName = "S", type = "EXTERNALNETWORKINJECTION", referencePri = "S", vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = net, busName = "I", type = "GENERATOR", p = 0.0, q = 0.0)   # shunt converter
        addProsumer!(net = net, busName = "L", type = "ENERGYCONSUMER", p = load_p, q = load_q)
        addPIModelACLine!(net = net, fromBus = "S", toBus = "I", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = net, fromBus = "I", toBus = "J", r_pu = 0.02, x_pu = 0.18, b_pu = 0.0, status = 1)  # UPFC line
        addPIModelACLine!(net = net, fromBus = "J", toBus = "L", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = net, fromBus = "S", toBus = "L", r_pu = 0.02, x_pu = 0.16, b_pu = 0.0, status = 1)  # parallel path
        ok, msg = validate!(net = net)
        ok || error("mesh net invalid: $msg")
        return net
      end

      @testset "full UPFC: SC and export use the physical base impedance (#329)" begin (function ()
        # The full model stamps the series converter's active injection onto the
        # LIVE branch impedance (its resistance part can go negative). Short
        # circuit and the interchange exports must read the PHYSICAL BASE impedance
        # (r_base_pu/x_base_pu) instead, so a UPFC control run no longer
        # contaminates fault or export data. The base net (no UPFC) and the
        # compensated net must then agree.
        _feeder(bus) = (mrid = bus, name = "F_" * bus, bus = bus, maxInitialSymShCCurrent_A = 20_000.0, minInitialSymShCCurrent_A = 16_000.0, maxR1ToX1Ratio = 0.1, minR1ToX1Ratio = 0.1, maxR0ToX0Ratio = nothing, maxZ0ToZ1Ratio = nothing, ikSecond = nothing, governorSCD = nothing)
        scd = SparlectraAdapters.CGMESImporter.CGMESShortCircuitData([_feeder("S")], NamedTuple[], NamedTuple[], NamedTuple[], NamedTuple[], NamedTuple[], NamedTuple[])
        # base network (no UPFC): the short circuit reference result
        base = _build_upfc_mesh()
        rb = runShortCircuit!(base, scd; case = :max)
        @test length(rb.rows) >= 1
        base_brij = getNetBranch(net = base, fromBus = "I", toBus = "J")

        # after a full-UPFC control run the I->J branch carries a live r that
        # differs from its physical base (the sign of Re(z_add) depends on the
        # operating point: until 0.32.1 it was negative here as a consequence of
        # the inverted DC-link balance), while the base is preserved
        net = _build_upfc_mesh()
        addUpfcControl!(net; model = :full, fromBus = "I", toBus = "J", shunt_bus = "I",
                        p_target_mw = 48.0, q_target_mvar = 8.0, q_shunt_mvar = 0.0,
                        v_inj_max_pu = 0.30, s_max_mva = 120.0, deadband_p_mw = 1e-2, deadband_q_mvar = 1e-2, max_outer_iters = 80)
        run_control!(net; control_config = ControlConfig(max_outer_iterations = 80))
        brij = getNetBranch(net = net, fromBus = "I", toBus = "J")
        @test !isapprox(brij.r_pu, brij.r_base_pu; atol = 1e-9)  # live operating point differs from the base
        @test brij.r_base_pu > 0.0                               # physical base preserved
        @test isapprox(brij.r_base_pu, base_brij.r_pu; atol = 1e-12)
        @test isapprox(brij.x_base_pu, base_brij.x_pu; atol = 1e-12)

        # short circuit now SUCCEEDS on the compensated net (it reads the base) and
        # matches the base-net fault currents bus for bus
        ru = runShortCircuit!(net, scd; case = :max)
        @test length(ru.rows) == length(rb.rows)
        for (a, b) in zip(sort(rb.rows; by = r -> r.bus_idx), sort(ru.rows; by = r -> r.bus_idx))
          @test a.bus_idx == b.bus_idx
          @test (isnan(a.ik_kA) && isnan(b.ik_kA)) || isapprox(a.ik_kA, b.ik_kA; atol = 1e-9)
        end

        # both interchange exports now SUCCEED on the compensated net, writing the
        # base impedance instead of rejecting the negative-r operating point
        mktempdir() do d
          base_ok = _build_upfc_mesh()
          runpf!(base_ok, 30, 1e-8, 0)
          calcNetLosses!(base_ok)
          writeCGMESFiles(base_ok; path = mkpath(joinpath(d, "base_cgmes")))
          writeMatpowerCasefile(base_ok, joinpath(d, "base.m"))
          calcNetLosses!(net)
          @test (writeCGMESFiles(net; path = mkpath(joinpath(d, "upfc_cgmes"))); true)
          @test (writeMatpowerCasefile(net, joinpath(d, "upfc.m")); true)
        end

        # restoreBaseImpedances! and clearUpfcFullControllers! return the live
        # field to the physical base (#329)
        restoreBaseImpedances!(net)
        @test isapprox(brij.r_pu, brij.r_base_pu; atol = 1e-12)
        @test isapprox(brij.x_pu, brij.x_base_pu; atol = 1e-12)
        clearUpfcFullControllers!(net)
        @test isempty([c for c in net.machineControls if c isa Sparlectra.UpfcFullControl])
      end)() end

  end)()
  return true
end
