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

# file: lib/SparlectraAdapters/test/test_scenarios.jl
# purpose: the screening acceptance of the scenario engine on the shipped
#          MATPOWER case sp_case300; the patch model and the other checks
#          of the engine are in test/test_scenarios.jl of the core.

function run_scenario_engine_extended_tests()

  @testset "scenario engine sp_case300 screening acceptance" begin (function ()
    # the operated-grid acceptance case per the test-network rule
    # (the test-network rule): case300 judges screening QUALITY, no false negatives at
    # margin 10 with the 0.005 pu trust gate (its outage 57-63 forced the
    # gate: buses 63/64/526 collapse to 0.84 pu behind a 0.0104 pu one-step
    # residual); runs on the shipped data/mpower/sp_case300.m (synthetic
    # 300-bus operated grid, 411 branches, 69 generators)
    case_path = abspath(joinpath(dirname(@__DIR__), "data", "mpower", "sp_case300.m"))
    @test isfile(case_path)
    begin
      net = SparlectraAdapters.createNetFromMatPowerFile(filename = case_path, flatstart = false, enable_pq_gen_controllers = true, bus_shunt_model = :admittance, matpower_shift_sign = 1.0, matpower_shift_unit = :deg, matpower_ratio = :normal, tap_changer_model = :ideal)
      cases = vcat(Sparlectra.Batch.generateN1Branches(net), Sparlectra.Batch.generateN1Generators(net))
      full = Sparlectra.Batch.runContingencies!(net, cases)
      flagged = Sparlectra.Batch.runContingencies!(net, cases; screening_mode = :flag, screening_margin_pct = 10.0)
      violating = Set(r.name for r in full if !isempty(r.overloads) || !isempty(r.voltage_violations) || !r.converged)
      false_negatives = intersect(violating, Set(r.name for r in flagged if r.screened))
      @test sort(collect(false_negatives)) == String[]
      screened = count(r -> r.screened, flagged)
      fp = count(r -> !r.screened && !(r.name in violating), flagged)
      println("      scenario engine sp_case300: RAN (", length(cases), " cases, ", screened, " screened, ", fp, " false positives, 0 false negatives)")
    end
  end)() end

  return nothing
end
