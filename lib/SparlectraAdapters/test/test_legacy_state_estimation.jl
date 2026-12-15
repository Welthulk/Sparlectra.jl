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

# file: lib/SparlectraAdapters/test/test_legacy_state_estimation.jl
# purpose: legacy profile: the tap PF equivalence gate of the core suite with
#          the CGMES-like stored changer sets on an in-memory store of the
#          importer (the core runs the nameplate and typed cases). The
#          helpers are defined in test_state_estimation.jl of this suite,
#          which the legacy group includes first.
using Sparlectra
using SparlectraAdapters
using Test

function test_state_estimation_tap_pf_equivalence()::Bool
  # PF-equivalence gate of the step states: at the start position s0 of the
  # changer set the unstamped-Ybus + overlay predictions reproduce the
  # STAMPED power flow to 1e-10 for every changer case (kinds a to f, the
  # nameplate, typed and stored data paths), and setTapEstimation! returns
  # that s0. This is the correctness anchor of the whole tap overlay.
  @testset "State estimation tap PF equivalence gate" begin (function ()
    for c in _tap_changer_cases()
      net = c.net()
      c.build(net, c.n, true)
      ite, erg = runpf!(net, 40, 1e-12, 0; method = :rectangular)
      @test erg == 0
      V = buildVoltageVector(net)
      meas = generateMeasurementsFromPF(net; includeImag = true, noise = false)
      z = [m.value for m in meas]
      rel = setTapEstimation!(net; trafo = 3, mode = c.mode)
      @test rel.s0 !== nothing && isapprox(rel.s0[1], c.n; atol = 1e-9)
      nbus = length(net.nodeVec)
      tapMap, out, _ = Sparlectra._build_tap_state_map(net, (nbus - 1) + nbus + 1, :auto)
      @test tapMap !== nothing && isempty(out)
      Ybus = createYBUS(net = net)
      Sparlectra._tap_unstamp!(Ybus, net, tapMap)
      x = Sparlectra._initial_state_vector(net, Sparlectra._find_slack_idx(net); flatstart = false, tapSInit = Sparlectra._tap_s_init(tapMap))
      h = Sparlectra._predict_measurements(meas, net, V, Ybus; tapOverlay = Sparlectra._tap_overlay(x, tapMap, net))
      # 1e-10: the start position is read back from the live branch, one
      # floating-point roundtrip (about 5e-12 on the MVA scale)
      ok = maximum(abs.(h .- z)) <= 1e-10
      @test ok
      ok || println("      PF gate failed: ", c.name, " max ", maximum(abs.(h .- z)))
    end

    # regression (case57 corner finding at the parallel-trafo buses 4/18):
    # a LIVE tap off neutral (tap_ratio moved by a generator deviation or a
    # tap-controller step) must keep generated measurements self-consistent.
    # branchFlow_pu used to read the NEUTRAL ratio/angle while the Ybus
    # stamps the live tap, so the measured KCL missed at the trafo corners.
    knet = _tap_gate_net()
    kbr = knet.branchVec[3]
    kbr.tap_ratio = kbr.ratio / (1.0 + 2.0 * kbr.tap_step)   # 2 mechanical steps off neutral
    _, kerg = runpf!(knet, 40, 1e-10, 0)
    @test kerg == 0
    kmeas = generateMeasurementsFromPF(knet; noise = false)
    for bus in eachindex(knet.nodeVec)
      kpinj = only(m.value for m in kmeas if m.typ == Sparlectra.PinjMeas && m.busIdx == bus)
      kqinj = only(m.value for m in kmeas if m.typ == Sparlectra.QinjMeas && m.busIdx == bus)
      kpfl = 0.0
      kqfl = 0.0
      for m in kmeas
        m.typ in (Sparlectra.PflowMeas, Sparlectra.QflowMeas) || continue
        kbrm = knet.branchVec[m.branchIdx]
        ((m.direction == :from && Int(kbrm.fromBus) == bus) || (m.direction == :to && Int(kbrm.toBus) == bus)) || continue
        m.typ == Sparlectra.PflowMeas ? (kpfl += m.value) : (kqfl += m.value)
      end
      @test isapprox(kpinj, kpfl; atol = 1e-8)
      @test isapprox(kqinj, kqfl; atol = 1e-8)
    end
  end)() end

  return true
end

function run_legacy_state_estimation_tests()
  @testset "Tap PF equivalence gate" begin (function ()
    @test _se_run_quiet(test_state_estimation_tap_pf_equivalence) == true
  end)() end
  return true
end
