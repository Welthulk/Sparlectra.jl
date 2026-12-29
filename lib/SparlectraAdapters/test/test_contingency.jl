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

# file: lib/SparlectraAdapters/test/test_contingency.jl
# purpose: the N-1 contingency batch on an imported MATPOWER case, serial
#          against parallel; the checks of the batch itself are in
#          test/test_contingency.jl of the core.

using Sparlectra
using Test

_contingency_results_equal(a::ContingencyResult, b::ContingencyResult) = all(isequal(getfield(a, f), getfield(b, f)) for f in fieldnames(ContingencyResult))

# A small N-1 identity slice on the shipped sp_case1354. Serial vs parallel
# field equality on a branch subset with max_tasks = 1 and auto, plus a
# flat stage in the ladder (must not change converged cases). The threads
# profile runs it five times with four threads.
function run_contingency_extended_tests()
  @testset "N-1 identity on sp_case1354 (extended)" begin (function ()
    # the shipped data/mpower/sp_case1354.m (synthetic 1354-bus grid, 2040
    # branches), so the identity check runs on every checkout
    case_path = abspath(joinpath(dirname(@__DIR__), "data", "mpower", "sp_case1354.m"))
    @test isfile(case_path)
    net = createNetFromMatPowerFile(filename = case_path, flatstart = false, enable_pq_gen_controllers = true, bus_shunt_model = :admittance, matpower_shift_sign = 1.0, matpower_shift_unit = :deg, matpower_ratio = :normal, tap_changer_model = :ideal)
    cases = generateN1Branches(net)[1:60]
    serial = runContingencies!(net, cases; parallel_enabled = false)
    @test length(serial) == 60
    for max_tasks in unique((1, Threads.nthreads()))
      par = runContingencies!(net, cases; parallel_enabled = true, parallel_max_tasks = max_tasks, parallel_min_work_items = 2)
      @test all(_contingency_results_equal(serial[i], par[i]) for i in eachindex(serial))
    end
    retried = runContingencies!(net, cases; parallel_enabled = true, parallel_min_work_items = 2, rescue_ladder = [:warm, :flat])
    @test all(!serial[i].converged || _contingency_results_equal(serial[i], retried[i]) for i in eachindex(serial))
    println("contingency extended case1354: RAN (", count(r -> r.converged, serial), "/60 converged, threads = ", Threads.nthreads(), ")")
    parallel_comparison_report("N-1 slice of 60 outages on sp_case1354")
  end)() end
end
