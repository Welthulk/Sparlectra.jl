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

# file: test/test_legacy_hvdc_pair_control.jl
# purpose: legacy profile: the testsets of test/test_hvdc_pair_control.jl that pin an earlier
#          change (an issue, a bug, a bit-identity or off-path guarantee).
#          They moved here unchanged from test_hvdc_pair_control.jl; the helpers they use
#          are defined in that file, which the legacy group includes first.
using Sparlectra
using Test

function run_legacy_hvdc_pair_control_tests()
  # cut from testset: HVDC pair controller (#297 Draft B)
    @testset "disabled controller keeps the baseline bit-identical" begin (function ()
      net_a, _, _ = _build_hvdc_two_area_net("hvdc_base_a")
      net_b, _, _ = _build_hvdc_two_area_net("hvdc_base_b")
      addHvdcPairControl!(net_b; from_bus = "B2", to_bus = "B4", p_transfer_mw = 999.0, enabled = false)
      # the fixture is two islands by design; the raw legacy runpf! call
      # needs island solving enabled explicitly (PowerFlowConfig defaults
      # to enabled, the positional API does not)
      ite_a, erg_a = runpf!(net_a, 40, 1e-9, 0; method = :rectangular, islands_enabled = true)
      ite_b, erg_b = runpf!(net_b, 40, 1e-9, 0; method = :rectangular, islands_enabled = true)
      @test erg_a == 0 && erg_b == 0
      @test ite_a == ite_b
      vm_a = [something(n._vm_pu, NaN) for n in net_a.nodeVec]
      vm_b = [something(n._vm_pu, NaN) for n in net_b.nodeVec]
      @test vm_a == vm_b
    end)() end

    @testset "YAML declaration round trip (#305 schema)" begin (function ()
      # declared via control.controllers, run through the real config path,
      # compared against the programmatic twin
      net_prog, f_idx, t_idx = _build_hvdc_two_area_net("hvdc_yaml_prog")
      addHvdcPairControl!(net_prog; from_bus = "B2", to_bus = "B4", p_transfer_mw = 90.0, loss_mw = 5.0)
      _hvdc_run!(net_prog)
      net_yaml, yf_idx, yt_idx = _build_hvdc_two_area_net("hvdc_yaml_decl")
      cfg = ControlConfig(controllers = Any[Dict{String,Any}("type" => "hvdc_pair", "name" => "b2b_main", "from_bus" => "B2", "to_bus" => "B4", "p_transfer_mw" => 90.0, "loss_mw" => 5.0)])
      @test applyConfiguredControllers!(net_yaml, cfg) == 1
      ctrl = only(Sparlectra._hvdc_pair_controllers(net_yaml))
      @test ctrl.name == "b2b_main"
      _hvdc_run!(net_yaml)
      @test net_yaml.prosumpsVec[yf_idx].pVal == net_prog.prosumpsVec[f_idx].pVal == -90.0
      @test net_yaml.prosumpsVec[yt_idx].pVal == net_prog.prosumpsVec[t_idx].pVal == 85.0
      # idempotent re-apply
      @test applyConfiguredControllers!(net_yaml, cfg) == 0
    end)() end


  return true
end
