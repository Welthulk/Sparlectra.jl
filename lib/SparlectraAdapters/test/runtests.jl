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

# file: lib/SparlectraAdapters/test/runtests.jl
# purpose: test suite entry point of SparlectraAdapters: the testsets of
#          the format adapters that left the core suite in 2.0.0, one
#          group per test file. Profiles: fast (the reference tests),
#          legacy (the test_legacy_ files), all (default), threads (the
#          parallel-vs-serial comparisons five times with several threads).
#          The gate `sh tools/run_gates.sh adapters` runs all, then
#          threads with four threads.
using Sparlectra
using Sparlectra.Batch
using SparlectraAdapters
using Test
using Logging
using Printf
using LinearAlgebra
using SparseArrays

ENV["LC_ALL"] = "C.UTF-8"
# BenchmarkTools and KLU are weak dependencies of Sparlectra (the extensions
# behind the benchmark mode of run_matpower_case and the sparse LU of power
# mode). A run as `julia --project=. test/runtests.jl`, the way the gates
# run, cannot load an [extras] entry, so the runner stacks the small depot
# environments the core suite sets up (same names) onto the load path.
import Pkg
for (_pkg, _envname) in (("BenchmarkTools", "sparlectra-test-benchmarktools"), ("KLU", "sparlectra-test-klu"))
  Base.find_package(_pkg) === nothing || continue
  _env = joinpath(first(DEPOT_PATH), "environments", _envname)
  if !isfile(joinpath(_env, "Manifest.toml"))
    Pkg.activate(_env) do
      Pkg.add(_pkg; io = devnull)
    end
  end
  push!(LOAD_PATH, _env)
end

# Warnings the packages raise ON PURPOSE while a test exercises the behaviour
# behind them are part of what is tested, not of the report (same filter as
# the core suite, for Sparlectra and SparlectraAdapters). They are dropped
# unless SPARLECTRA_TEST_SHOW_WARNINGS=1. Errors, and anything logged from
# outside these modules, still reach stderr. A testset that asserts a warning
# installs its own logger through @test_logs and is not affected.
struct QuietPackageWarnings <: Logging.AbstractLogger
  inner::Logging.AbstractLogger
end
_logged_from_package(m) = m isa Module && string(Base.moduleroot(m)) in ("Sparlectra", "SparlectraAdapters")
Logging.min_enabled_level(l::QuietPackageWarnings) = Logging.min_enabled_level(l.inner)
Logging.catch_exceptions(l::QuietPackageWarnings) = Logging.catch_exceptions(l.inner)
function Logging.shouldlog(l::QuietPackageWarnings, level, _module, group, id)
  level == Logging.Warn && _logged_from_package(_module) && return false
  return Logging.shouldlog(l.inner, level, _module, group, id)
end
Logging.handle_message(l::QuietPackageWarnings, args...; kwargs...) = Logging.handle_message(l.inner, args...; kwargs...)
const SHOW_PACKAGE_WARNINGS = get(ENV, "SPARLECTRA_TEST_SHOW_WARNINGS", "0") == "1"
global_logger(SHOW_PACKAGE_WARNINGS ? ConsoleLogger(stderr, Logging.Warn) : QuietPackageWarnings(ConsoleLogger(stderr, Logging.Warn)))

include("test_runner_helpers.jl")
# the local DTF reference decks: run where they are found, recorded as
# skipped without them (with_dtf_data)
include("dtf_test_data.jl")

struct TestGroup
  name::String
  files::Vector{String}
  runners::Vector{Symbol}
end

const TEST_GROUPS = TestGroup[
  TestGroup("hand_calculations", ["fast/ref_hand_calculations.jl"], [:run_ref_hand_calculation_tests]),
  TestGroup("matpower_header", ["fast/ref_matpower_header.jl"], [:run_ref_matpower_header_tests]),
  TestGroup("entsoe_sv", ["fast/ref_entsoe_sv.jl"], [:run_ref_entsoe_sv_tests]),
  TestGroup("openloadflow", ["fast/ref_openloadflow.jl"], [:run_ref_openloadflow_tests]),
  TestGroup("core_model", ["testgrid.jl"], [:run_grid_fast_tests, :run_grid_extended_tests]),
  TestGroup("terminal_status", ["test_terminal_status.jl"], [:run_terminal_status_tests]),
  TestGroup("powerflow_rectangular", ["test_solver_interface.jl"], [:run_solver_interface_tests]),
  TestGroup("factorized_linear_solver", ["test_factorized_linear_solver.jl"], [:run_factorized_linear_solver_tests]),
  TestGroup("distributed_slack", ["test_distributed_slack.jl"], [:run_distributed_slack_tests]),
  TestGroup("external_grid", ["test_external_grid.jl"], [:run_external_grid_tests]),
  TestGroup("matpower_metadata", ["testgrid.jl", "test_matpower_metadata.jl"], [:run_matpower_metadata_tests]),
  TestGroup("auto_powerflow", ["test_auto_powerflow.jl"], [:run_auto_powerflow_tests, :run_auto_powerflow_ladder_tests]),
  TestGroup("short_circuit", ["test_short_circuit.jl"], [:run_short_circuit_tests]),
  TestGroup("parallel_foundation", ["test_parallel_foundation.jl"], [:run_parallel_foundation_tests]),
  TestGroup("contingency", ["test_contingency.jl"], [:run_contingency_tests, :run_contingency_case_tests, :run_contingency_extended_tests]),
  TestGroup("scenarios", ["test_scenarios.jl"], [:run_scenario_patch_tests, :run_scenario_engine_extended_tests, :run_injection_batch_tests]),
  TestGroup("transformer_phase_shift", ["test_transformer_phase_shift.jl"], [:run_transformer_phase_shift_tests]),
  TestGroup("apslf", ["test_apslf.jl"], [:run_apslf_tests]),
  TestGroup("state_estimation", ["test_state_estimation.jl"], [:run_state_estimation_tests]),
  TestGroup("observability", ["test_observability.jl"], [:run_observability_tests, :run_observability_rank_tests]),
  TestGroup("measurement_table", ["test_measurement_table.jl"], [:run_measurement_table_tests]),
  TestGroup("multi_area", ["test_multi_area.jl"], [:run_multi_area_tests]),
  TestGroup("configuration", ["test_configuration_coverage.jl"], [:run_configuration_coverage_tests]),
  TestGroup("scf", ["test_scf.jl"], [:run_scf_tests]),
  TestGroup("matpower_examples", ["test_matpower_example.jl"], [:run_matpower_example_tests]),
  TestGroup("cgmes_importer", ["test_cgmes_importer.jl"], [:run_cgmes_importer_tests]),
  TestGroup("cgmes_export", ["test_cgmes_export.jl"], [:run_cgmes_export_tests]),
  TestGroup("cgmes_series", ["test_cgmes_series.jl"], [:run_cgmes_series_tests, :run_cgmes_union_tests]),
  TestGroup("cgmes_ssh_series", ["test_cgmes_ssh_series.jl"], [:run_cgmes_ssh_series_tests]),
  TestGroup("cgmes_reader_hook", ["test_cgmes_reader_hook.jl"], [:run_cgmes_reader_hook_tests]),
  TestGroup("powsybl_importer", ["test_powsybl_importer.jl"], [:run_powsybl_importer_tests]),
  TestGroup("dtf_importer", ["test_dtf_importer.jl"], [:run_dtf_importer_tests]),
  TestGroup("ucte_importer", ["test_ucte_importer.jl"], [:run_ucte_importer_tests]),
  TestGroup("legacy_apslf", ["test_apslf.jl", "test_legacy_apslf.jl"], [:run_legacy_apslf_tests]),
  TestGroup("legacy_cgmes_export", ["test_cgmes_export.jl", "test_legacy_cgmes_export.jl"], [:run_legacy_cgmes_export_tests]),
  TestGroup("legacy_cgmes_importer", ["test_cgmes_importer.jl", "test_legacy_cgmes_importer.jl"], [:run_legacy_cgmes_importer_tests]),
  TestGroup("legacy_dtf_importer", ["test_dtf_importer.jl", "test_legacy_dtf_importer.jl"], [:run_legacy_dtf_importer_tests]),
  TestGroup("legacy_hvdc_pair_control", ["test_legacy_hvdc_pair_control.jl"], [:run_legacy_hvdc_pair_control_tests]),
  TestGroup("legacy_matpower_metadata", ["test_matpower_metadata.jl", "test_legacy_matpower_metadata.jl"], [:run_legacy_matpower_metadata_tests]),
  TestGroup("legacy_measurement_table", ["test_measurement_table.jl", "test_legacy_measurement_table.jl"], [:run_legacy_measurement_table_tests]),
  TestGroup("legacy_powsybl_importer", ["test_powsybl_importer.jl", "test_legacy_powsybl_importer.jl"], [:run_legacy_powsybl_importer_tests]),
  TestGroup("legacy_pv_voltage_residuals", ["testgrid.jl", "test_legacy_pv_voltage_residuals.jl"], [:run_legacy_pv_voltage_residuals_tests]),
  TestGroup("legacy_solver_interface", ["test_solver_interface.jl", "test_legacy_solver_interface.jl"], [:run_legacy_solver_interface_tests]),
  TestGroup("legacy_state_estimation", ["test_state_estimation.jl", "test_legacy_state_estimation.jl"], [:run_legacy_state_estimation_tests]),
  TestGroup("legacy_upfc_control", ["test_legacy_upfc_control.jl"], [:run_legacy_upfc_control_tests]),
  TestGroup("legacy_voltage_dependent_control", ["test_legacy_voltage_dependent_control.jl"], [:run_legacy_voltage_dependent_control_tests]),
]

const TEST_PROFILES = Dict{Symbol,Vector{String}}(
  :fast => ["hand_calculations", "matpower_header", "entsoe_sv", "openloadflow"],
  :legacy => String[g.name for g in TEST_GROUPS if startswith(g.name, "legacy_")],
  :all => String[g.name for g in TEST_GROUPS],
)

# The parallel-vs-serial comparisons of the adapters (short-circuit converter
# sweep, island power flow on sp_case300, the N-1 slice on sp_case1354, QSTS
# on two CGMES unions) as in the threads profile of the core suite: every
# group THREAD_REPEATS times in one process with several threads, because a
# single threaded run can pass by chance. The other profiles run them once;
# single-threaded they report SKIPPED.
const THREAD_GROUPS = TestGroup[
  TestGroup("short_circuit_parallel", ["test_short_circuit.jl"], [:run_short_circuit_parallel_tests]),
  TestGroup("island_powerflow_parallel", ["test_parallel_foundation.jl"], [:run_parallel_island_tests]),
  TestGroup("contingency_parallel", ["test_contingency.jl"], [:run_contingency_extended_tests]),
  TestGroup("cgmes_ssh_series_parallel", ["test_cgmes_ssh_series.jl"], [:run_cgmes_ssh_series_parallel_tests]),
]
const THREAD_REPEATS = 5

function main()
  profile = Symbol(isempty(ARGS) ? get(ENV, "SPARLECTRA_TEST_PROFILE", "all") : ARGS[1])
  (haskey(TEST_PROFILES, profile) || profile === :threads) || error("unknown profile $(profile); allowed: " * join(string.(sort(vcat(collect(keys(TEST_PROFILES)), :threads))), ", "))
  if profile === :threads
    Threads.nthreads() > 1 || error("the threads profile needs a multi-threaded process (julia --threads=4 ...); with one thread every comparison checks the serial path against itself")
    groups = THREAD_GROUPS
  else
    groups = [g for name in TEST_PROFILES[profile] for g in TEST_GROUPS if g.name == name]
  end
  done = Set{String}()
  for g in groups, f in g.files
    f in done && continue
    include(f)
    push!(done, f)
  end
  run_group(g) = () -> foreach(r -> Base.invokelatest(Base.invokelatest(getfield, @__MODULE__, r)), g.runners)
  @testset "SparlectraAdapters $(profile) profile" begin
    if profile === :threads
      println("threads: ", Threads.nthreads(), ", ", THREAD_REPEATS, " repeats")
      total = THREAD_REPEATS * length(groups)
      for rep in 1:THREAD_REPEATS, (k, g) in enumerate(groups)
        run_profile_group((rep - 1) * length(groups) + k, total, string(g.name, " (run ", rep, "/", THREAD_REPEATS, ")"), run_group(g))
      end
    else
      for (i, g) in enumerate(groups)
        run_profile_group(i, length(groups), g.name, run_group(g))
      end
    end
  end
end

Base.invokelatest(main)
