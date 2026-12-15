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

# file: lib/SparlectraAdapters/test/test_parallel_foundation.jl
# purpose: thread-safety foundation of the parallel execution paths: the
#          per-worker performance-profile child/merge helpers, the condest
#          thunk on a copied Net, and the island fan-out against the serial
#          island loop.

using Sparlectra
using Test

function run_parallel_foundation_tests()
end

# The island fan-out of the power flow against the serial island loop.
# run_parallel_foundation_tests runs it in the pf profile; the threads profile
# (tools/run_gates.sh threads) repeats it with four threads.
function run_parallel_island_tests()
  @testset "two islands of 300 buses: parallel equals serial (0.30.2)" begin (function ()
    # two copies of the shipped sp_case300 in one net (bus numbers of the
    # second shifted by 1000, names suffixed): two islands of 300 buses,
    # each with its own slack, above the default threshold of 200 buses
    mpc = SparlectraAdapters.MatpowerIO.read_case(joinpath(dirname(@__DIR__), "data", "mpower", "sp_case300.m"); legacy_compat = true)
    off = 1000.0
    bus2 = copy(mpc.bus); bus2[:, 1] .+= off
    gen2 = copy(mpc.gen); gen2[:, 1] .+= off
    br2 = copy(mpc.branch); br2[:, 1] .+= off; br2[:, 2] .+= off
    names2 = mpc.bus_name === nothing ? nothing : vcat(mpc.bus_name, [n * "_B" for n in mpc.bus_name])
    two = SparlectraAdapters.MatpowerIO.MatpowerCase("two_islands_300", mpc.baseMVA, vcat(mpc.bus, bus2), vcat(mpc.gen, gen2), vcat(mpc.branch, br2), nothing, names2, nothing, nothing, nothing, nothing, nothing)
    solve = function (parallel::Bool)
      net = SparlectraAdapters.createNetFromMatPowerCase(mpc = two)
      profile = Dict{Symbol,Any}(:enabled => true)
      it, erg = runpf!(net, 30, 1e-8, 0; islands_enabled = true, islands_parallel_enabled = parallel, performance_profile = profile)
      return (; net, profile, it, erg)
    end
    serial = solve(false)
    @test serial.erg == 0
    @test length(Sparlectra.detect_ac_islands(serial.net).rows) == 2
    if Threads.nthreads() > 1
      for _ = 1:3
        par = solve(true)
        @test haskey(par.profile[:timings], :parallel_wall_time)
        @test par.erg == 0 && par.it == serial.it
        @test all(par.net.nodeVec[i]._vm_pu == serial.net.nodeVec[i]._vm_pu && par.net.nodeVec[i]._va_deg == serial.net.nodeVec[i]._va_deg for i in eachindex(serial.net.nodeVec))
        @test length(par.net.qLimitLog) == length(serial.net.qLimitLog)
        @test Set(keys(par.profile[:ac_island_solver_statuses])) == Set(keys(serial.profile[:ac_island_solver_statuses]))
        @test all(par.profile[:ac_island_solver_statuses][k].status === serial.profile[:ac_island_solver_statuses][k].status for k in keys(serial.profile[:ac_island_solver_statuses]))
      end
    end
    parallel_comparison_report("power flow, two islands of 300 buses (3 repeats)")
  end)() end

end
