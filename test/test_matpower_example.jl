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

# file: test/test_matpower_example.jl
# purpose: the core part of the runner tests: the texts of the Q-limit stop
#          reasons and the runtime thread status (the MATPOWER runner itself
#          is tested in the SparlectraAdapters suite)
using Sparlectra
using LinearAlgebra
using Test

function run_matpower_example_tests()
  @testset "Q-limit stop reasons at the iteration limit have their own text" begin (function ()
    # the three reasons of a run at max_iter (they replace
    # :nr_mismatch_not_converged_active_set_unstable) have their own text,
    # not the underscore fallback
    for reason in Sparlectra.QLIMIT_MAX_ITER_STOP_REASONS
      @test Sparlectra._rectangular_rejection_reason_text(reason) != replace(String(reason), "_" => " ")
    end
  end)() end

  @testset "Runtime thread status reporting" begin (function ()
    # defaults: nothing requested, the parallel sites are on with one task
    # per Julia thread
    status_default = Sparlectra.runtime_thread_status(Sparlectra.RuntimeConfig(Dict{String,Any}()))
    @test status_default.parallel_enabled === true
    @test status_default.parallel_max_tasks == Threads.nthreads()
    @test occursin("parallel: enabled=true max_tasks=$(Threads.nthreads())", sprint(Sparlectra.print_runtime_thread_config, status_default))

    cfg_keep = Sparlectra.RuntimeConfig(; print_thread_config = true, julia_threads = "keep", blas_threads = "keep")
    status_keep = Sparlectra.runtime_thread_status(cfg_keep)
    @test status_keep.julia_applied === true
    @test status_keep.julia_startup_required === false

    # a Julia thread count can only be set at process start
    requested = Threads.nthreads() == 1 ? 2 : 1
    cfg_julia = Sparlectra.RuntimeConfig(; print_thread_config = true, julia_threads = string(requested), blas_threads = "keep")
    status_julia = Sparlectra.runtime_thread_status(cfg_julia)
    @test status_julia.requested_julia_threads_resolved == requested
    @test status_julia.julia_applied === false
    @test status_julia.julia_startup_required === true
    @test occursin("julia --threads=$(requested)", sprint(Sparlectra.print_runtime_thread_config, status_julia))

    # a BLAS thread count applies at run time
    cfg_blas = Sparlectra.RuntimeConfig(; print_thread_config = true, julia_threads = "keep", blas_threads = string(LinearAlgebra.BLAS.get_num_threads()))
    status_blas = Sparlectra.runtime_thread_status(cfg_blas)
    @test status_blas.blas_applied === true
  end)() end
end

# Executed from test/runtests.jl to avoid duplicate execution and
# Julia 1.12 world-age warnings when this file is included into Main.
