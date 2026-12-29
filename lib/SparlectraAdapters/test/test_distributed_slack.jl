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
#
# file: test/test_distributed_slack.jl
# purpose: the distributed active-power slack (issue #192) with weights
# imported from the MATPOWER APF column. The other modes are tested in the
# core package.

# Per-bus P residual P_calc(V) - P_spec at the solved voltages. With
# distributed slack this must equal alpha .* lambda_P; classically it is the
# whole imbalance sitting on the REF bus.
function _dslack_p_residual(net)
  Y = Sparlectra.createYBUS(net = net, sparse = true, printYBUS = false)
  V = [n._vm_pu * cis(deg2rad(n._va_deg)) for n in net.nodeVec]
  return real.(Sparlectra.calc_injections(Y, V)) .- real.(Sparlectra.buildComplexSVec(net))
end

# MATPOWER fixture with the optional 21st gen column (APF). `apf2`/`apf3` are
# the participation factors of the two PV generators; the slack unit stays 0.
function _dslack_write_matpower_case(dir::String, name::String; apf2::Float64, apf3::Float64)
  path = joinpath(dir, name * ".m")
  write(path, """
function mpc = $(name)
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1.00 0 110 1 1.1 0.9;
2 2 0 0 0 0 1 1.01 0 110 1 1.1 0.9;
3 2 0 0 0 0 1 1.00 0 110 1 1.1 0.9;
4 1 70 20 0 0 1 1.00 0 110 1 1.1 0.9;
];
mpc.gen = [
1 0 0 300 -300 1.00 100 1 250 -250 0 0 0 0 0 0 0 0 0 0 $(0.0);
2 30 0 50 -50 1.01 100 1 100 0 0 0 0 0 0 0 0 0 0 0 $(apf2);
3 20 0 50 -50 1.00 100 1 100 0 0 0 0 0 0 0 0 0 0 0 $(apf3);
];
mpc.branch = [
1 2 0.01 0.08 0.02 0 0 0 0 0 1 -360 360;
2 3 0.02 0.10 0.02 0 0 0 0 0 1 -360 360;
3 4 0.01 0.06 0.02 0 0 0 0 0 1 -360 360;
1 4 0.03 0.12 0.02 0 0 0 0 0 1 -360 360;
];
""")
  return path
end

function run_distributed_slack_tests()
  @testset "Distributed slack (#192)" begin (function ()
    @testset "modes: imported via MATPOWER APF column" begin (function ()
      dir = mktempdir()
      path_apf = _dslack_write_matpower_case(dir, "case4_apf", apf2 = 0.75, apf3 = 0.25)
      path_zero = _dslack_write_matpower_case(dir, "case4_apf_zero", apf2 = 0.0, apf3 = 0.0)
      net_apf = SparlectraAdapters.createNetFromMatPowerFile(filename = path_apf)
      net_zero = SparlectraAdapters.createNetFromMatPowerFile(filename = path_zero)
      # import-side arrival: positive APF lands, zero maps to unknown
      pf_by_gen = [ps.participationFactor for ps in net_apf.prosumpsVec if Sparlectra.isGenerator(ps)]
      @test any(==(0.75), skipmissing(replace(pf_by_gen, nothing => missing)))
      @test any(==(0.25), skipmissing(replace(pf_by_gen, nothing => missing)))
      @test all(pf === nothing for pf in (ps.participationFactor for ps in net_zero.prosumpsVec if Sparlectra.isGenerator(ps)))
      # enabled with :imported: shares proportional to APF (0.75 : 0.25)
      _, ergi = runpf_rectangular!(net_apf, 30, 1e-8, 0; distributed_slack_enabled = true, distributed_slack_p_mode = :imported)
      @test ergi == 0
      resid = _dslack_p_residual(net_apf)
      @test isapprox(resid[2] / resid[3], 3.0; atol = 1e-4)
    end)() end

  end)() end
end
