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
#          importer (the core runs the nameplate and typed cases and the
#          KCL regression of a live tap), and the release count of the SE
#          service import of case6495rte. The helpers are defined in
#          test_state_estimation.jl of this suite, which the legacy group
#          includes first.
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
    # the nameplate and typed cases of the list run in the core suite
    for c in filter(c -> occursin("CGMES", c.name), _tap_changer_cases())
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
  end)() end

  return true
end

function test_state_estimation_matpower_release_count()::Bool
  # case6495rte (not shipped; read from the large-case directory, the Web UI
  # case cache under the user's home, so a gate worktree finds it too): TAP 1
  # on all 9019 branches, which made every branch a transformer before the
  # MATPOWER line rule; 1603 transformers after it. The file has no
  # mpc.sparlectra.tap_changers block, so the import of the SE service
  # releases none of them (once all 9019 were released and the rank test ran
  # for days).
  @testset "Tap changer data: case6495rte release count" begin (function ()
    path = large_case_path("case6495rte.m")
    if path === nothing
      println("      tap changer data: case6495rte SKIPPED (case6495rte not in the MATPOWER cache)")
    else
      net = Sparlectra.import_case(path, SparlectraConfig(); run_kind = :state_estimation).net
      @test length(net.branchVec) == 9019
      @test length(net.trafos) == 1603
      @test count(br -> Sparlectra._tap_release_mode(br) !== nothing, net.branchVec) == 0
      println("      tap changer data: case6495rte RAN (", path, ")")
    end
  end)() end

  return true
end

function run_legacy_state_estimation_tests()
  @testset "Tap PF equivalence gate" begin (function ()
    @test _se_run_quiet(test_state_estimation_tap_pf_equivalence) == true
  end)() end
  @testset "MATPOWER release count" begin (function ()
    @test test_state_estimation_matpower_release_count() == true
  end)() end
  return true
end
