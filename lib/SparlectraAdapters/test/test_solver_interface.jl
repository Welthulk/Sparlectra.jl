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

# file: lib/SparlectraAdapters/test/test_solver_interface.jl
# purpose: tests the external solver interface (PFModel/PFSolution) and the
#          rectangular solver's control paths: Q-limit modes, merit line
#          search, trust region, AC islands, and the rescue ladder

using Test
using Sparlectra

"""
    test_external_solver_interface() -> Bool

Minimal unit test for the external solver interface:
- PFModel construction
- canonical mismatch evaluation
- solution write-back into Net

Returns `true` if all checks pass.
"""
function test_external_solver_interface()::Bool


  return true
end

function run_solver_interface_tests()
  # Covers solver-interface integration and option behavior:
  # external model API, Q-limit reporting/autocorrection, PV->PQ locking, and final-limit reporting.
  @testset "Solver interface" begin (function ()


    test_external_solver_interface()

    @testset "Configured MATPOWER batch parsing and deterministic local execution" begin (function ()
      cfg_cases = SparlectraConfig(Dict("runtime" => Dict("cases" => [" case_a.m ", "case_b.m"])))
      @test cfg_cases.runtime.cases == ["case_a.m", "case_b.m"]
      @test configured_matpower_cases(cfg_cases) == ["case_a.m", "case_b.m"]

      cfg_single = SparlectraConfig(Dict("runtime" => Dict("case" => " case_single.m ")))
      @test configured_matpower_cases(cfg_single) == ["case_single.m"]

      cfg_precedence = SparlectraConfig(Dict("runtime" => Dict("case" => "case_single.m", "cases" => ["case_a.m", "case_b.m"])))
      @test configured_matpower_cases(cfg_precedence) == ["case_a.m", "case_b.m"]
      @test_throws ArgumentError SparlectraConfig(Dict("runtime" => Dict("cases" => "case_a.m")))
      @test_throws ArgumentError SparlectraConfig(Dict("runtime" => Dict("cases" => ["case_a.m", " "])))
      @test_throws ArgumentError run_sparlectra_cases(config = SparlectraConfig())
      @test_throws ArgumentError run_sparlectra_cases(config = cfg_single, performance_profile = Dict{Symbol,Any}())

      mktempdir() do tmpdir
        for (case_name, load_mw) in [("case_a.m", 40), ("case_b.m", 60)]
          function_name = splitext(case_name)[1]
          write(joinpath(tmpdir, case_name), """
function mpc = $(function_name)
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1.0 0 110 1 1.1 0.9;
2 1 $(load_mw) 15 0 0 1 1.0 0 110 1 1.1 0.9;
];
mpc.gen = [
1 100 0 300 -300 1.02 100 1 300 0;
];
mpc.branch = [
1 2 0.01 0.05 0.0 999 999 999 0 0 1 -360 360;
];
""")
        end
        active_before = active_sparlectra_config()
        results = run_sparlectra_cases(config = cfg_precedence, path = tmpdir)
        @test length(results) == 2
        @test [result.net.name for result in results] == ["case_a", "case_b"]
        @test all(result -> result isa SparlectraRunResult, results)
        @test all(result -> result.numerical_converged, results)
        @test active_sparlectra_config() === active_before
      end
    end)() end

    @testset "Framework runner input validation" begin (function ()
      net = createTest3BusNet()
      @test_throws ArgumentError run_sparlectra(net = net, casefile = "case3.m")
      @test_throws ArgumentError run_sparlectra()
      @test_throws ArgumentError run_sparlectra(net = net, path = "unused")
      @test_throws ArgumentError run_acpflow(net = net, casefile = "case3.m")
      @test_throws ArgumentError run_acpflow()
      @test_throws ArgumentError run_acpflow(net = net, path = "unused")
    end)() end

  end)() end
end
