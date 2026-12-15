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

# file: src/performance_report.jl
# purpose: the performance profile and runtime report of a run: phase timings,
#          the profile printout, thread status, output capture for benchmarks,
#          the config copy helpers of the run variants and the synthetic grid
#          and controller demos (moved from the MATPOWER runner, which keeps
#          only the MATPOWER parts)

"""
    new_performance_profile(cfg::PerformanceConfig)

Create a lightweight mutable performance profile dictionary used by runner APIs.
"""
function new_performance_profile(cfg::PerformanceConfig)
  return Dict{Symbol,Any}(
    :enabled => cfg.enabled,
    :level => cfg.level,
    :show_allocations => cfg.show_allocations,
    :show_iteration_table => cfg.show_iteration_table,
    :compact_logging => cfg.compact_logging,
    :max_diagnostic_rows => cfg.max_diagnostic_rows,
    :started_at => time(),
    :events => NamedTuple[],
    :timings => Dict{Symbol,Any}(),
    :iterations => NamedTuple[],
  )
end

"""
    _record_perf!(profile, label, seconds)

Append a benchmark/performance event to `profile[:events]` when a mutable
profile dictionary is available.
"""
function _record_perf!(profile, label::Symbol, seconds::Real)
  profile isa AbstractDict || return profile
  events = get!(profile, :events, NamedTuple[])
  push!(events, (label = label, seconds = Float64(seconds)))
  return profile
end

_perf_timing_seconds(row)::Float64 = row isa NamedTuple && hasproperty(row, :elapsed_s) ? Float64(getproperty(row, :elapsed_s)) : 0.0
_perf_timing_bytes(row)::Int = row isa NamedTuple && hasproperty(row, :bytes) ? Int(getproperty(row, :bytes)) : 0

const _SESSION_REPRESENTATIVE_TIMING_SEEN = Set{Tuple{Symbol,Symbol}}()
# The Set is process-global session state; the lock makes the
# check-then-insert atomic under concurrent runner starts (Phase 1).
const _SESSION_REPRESENTATIVE_TIMING_LOCK = ReentrantLock()

function _auto_timing_mode(method::Symbol, warmup_runs::Int)::Symbol
  warmup_runs > 0 && return :warm_steady_state

  active_project = Base.active_project()
  project_key = Symbol(isnothing(active_project) ? "__no_project__" : active_project)
  key = (method, project_key)

  lock(_SESSION_REPRESENTATIVE_TIMING_LOCK) do
    if key in _SESSION_REPRESENTATIVE_TIMING_SEEN
      return :auto_warm_session_reuse
    end
    push!(_SESSION_REPRESENTATIVE_TIMING_SEEN, key)
    return :auto_cold_session_first
  end
end

function _timing_mode_label(mode::Symbol)::String
  mode === :warm_steady_state && return "warm / steady-state"
  mode === :auto_warm_session_reuse && return "auto: warm session-reuse (already executed in this Julia session)"
  mode === :auto_cold_session_first && return "auto: cold first session-run (first execution in this Julia session)"
  return "cold / representative"
end

function _is_top_level_perf_phase(phase::Symbol)::Bool
  return phase in (:network_construction, :start_projection, :solver_total, :result_output)
end

"""
    _sum_perf_timings(profile; top_level_only=false)

Return accumulated timing seconds from `profile[:timings]`.

When `top_level_only=true`, only major runner phases are included so coverage
can be compared against representative wall time.
"""
function _sum_perf_timings(profile; top_level_only::Bool = false)::Float64
  profile isa AbstractDict || return 0.0
  timings = get(profile, :timings, Dict{Symbol,Any}())
  total = 0.0
  for (phase, row) in timings
    top_level_only && !_is_top_level_perf_phase(phase) && continue
    total += _perf_timing_seconds(row)
  end
  return total
end

"""
    _sum_perf_events(profile)

Return total seconds across benchmark events recorded in `profile[:events]`.
"""
function _sum_perf_events(profile)::Float64
  profile isa AbstractDict || return 0.0
  events = get(profile, :events, NamedTuple[])
  total = 0.0
  for row in events
    total += row isa NamedTuple && hasproperty(row, :seconds) ? Float64(getproperty(row, :seconds)) : 0.0
  end
  return total
end

"""
    _print_timing_coverage(io, profile; level=:compact)

Print coverage diagnostics that compare representative wall time against
recorded phase timings and benchmark-event totals.
"""
function _print_timing_coverage(io::IO, profile; level::Symbol = :compact)
  profile isa AbstractDict || return nothing
  representative_elapsed_s = Float64(get(profile, :representative_elapsed_s, 0.0))
  sum_top_level = _sum_perf_timings(profile; top_level_only = true)
  result_output_s = haskey(get(profile, :timings, Dict{Symbol,Any}()), :result_output) ? _perf_timing_seconds(profile[:timings][:result_output]) : 0.0
  sum_top_level_ex_output = sum_top_level - result_output_s
  sum_all = _sum_perf_timings(profile; top_level_only = false)
  benchmark_total = _sum_perf_events(profile)
  coverage = representative_elapsed_s > 0.0 ? sum_top_level / representative_elapsed_s : 0.0
  delta_s = representative_elapsed_s - sum_top_level
  status = coverage >= 0.9 ? "OK" : coverage >= 0.7 ? "PARTIAL" : "WARNING"
  status_detail = representative_elapsed_s > 0.0 ? "$(status), top-level timings explain $(round(coverage * 100.0; digits = 1))% of wall time" : "$(status), representative wall time unavailable"

  println(io)
  println(io, "Timing coverage")
  println(io, "---------------")
  timing_mode = get(profile, :timing_mode, :cold_representative)
  warmup_runs = Int(get(profile, :representative_warmup_runs, 0))
  warmup_override_reason = haskey(profile, :warmup_override_reason) ? String(get(profile, :warmup_override_reason, "")) : ""
  println(io, "Timing mode                    : ", _timing_mode_label(timing_mode))
  println(io, "Representative warmup runs     : ", warmup_runs)
  timing_mode in (:cold_representative, :auto_cold_session_first) && println(io, "Timing note                    : first representative run may include JIT, sparse/BLAS init, and cache construction")
  if warmup_runs == 0
    if !isempty(warmup_override_reason)
      println(io, "Warmup override reason         : ", warmup_override_reason)
    else
      println(io, "Warmup guidance                : This timing is a cold first-run measurement. To measure steady-state runtime, set performance.representative_warmup_runs >= 1.")
    end
  end
  println(io, "Representative wall time       : ", round(representative_elapsed_s; digits = 6), " s")
  println(io, "Top-level measured time        : ", round(sum_top_level; digits = 6), " s")
  println(io, "Top-level excluding output     : ", round(sum_top_level_ex_output; digits = 6), " s")
  println(io, "Result output time             : ", round(result_output_s; digits = 6), " s")
  println(io, "Sum of all recorded phase timings : ", round(sum_all; digits = 6), " s")
  println(io, "Benchmark events total         : ", round(benchmark_total; digits = 6), " s")
  if delta_s >= 0.0
    println(io, "Unaccounted / overhead time    : ", round(delta_s; digits = 6), " s")
  else
    println(io, "Nested/overlapping excess      : ", round(abs(delta_s); digits = 6), " s")
  end
  println(io, "Coverage status                : ", status_detail)
  println(io, "Nested timing note             : recorded phases include nested timings; their sum may exceed wall time")
  if haskey(profile, :last_warmup_elapsed_s)
    println(io)
    println(io, "Warmup")
    println(io, "------")
    println(io, "runs              : ", warmup_runs)
    println(io, "last_warmup_time  : ", round(Float64(get(profile, :last_warmup_elapsed_s, 0.0)); digits = 6), " s")
  end
  level === :compact && println(io, "  (compact mode: iteration diagnostics omitted)")
  println(io)
  println(io, "Rectangular workspace")
  println(io, "---------------------")
  println(io, "reuse         : ", get(profile, :rectangular_workspace_reuse, false))
  println(io, "preallocated  : ", get(profile, :rectangular_workspace_preallocated, false))
  println(io, "reason        : ", get(profile, :rectangular_workspace_reason, :unsupported_solver))
  haskey(profile, :rectangular_workspace_nbus) && println(io, "nbus          : ", get(profile, :rectangular_workspace_nbus, 0))
  haskey(profile, :rectangular_workspace_nstate) && println(io, "nstate        : ", get(profile, :rectangular_workspace_nstate, 0))
  return nothing
end

"""
    print_performance_profile(io, profile; ...)

Render a human-readable performance report from the MATPOWER runner profile.

Supports compact and full output levels, optional allocation columns, and
optional iteration diagnostics.
"""
function print_performance_profile(io::IO, profile; title::AbstractString = "Performance Summary", max_rows::Int = 25, level::Union{Symbol,Nothing} = nothing)
  println(io, title)
  println(io, "-"^length(title))
  if !(profile isa AbstractDict)
    println(io, "(no recorded events)")
    return nothing
  end
  effective_level = isnothing(level) ? get(profile, :level, :compact) : level
  show_allocations = Bool(get(profile, :show_allocations, false))
  show_iteration_table = Bool(get(profile, :show_iteration_table, false))
  timings = get(profile, :timings, Dict{Symbol,Any}())
  events = get(profile, :events, NamedTuple[])
  iterations = get(profile, :iterations, NamedTuple[])

  has_timing_rows = false
  for row in values(timings)
    if row isa NamedTuple && hasproperty(row, :calls) && hasproperty(row, :elapsed_s)
      has_timing_rows = true
      break
    end
  end

  if has_timing_rows || !isempty(events)
    phase_w = 42
    println(io, rpad("Phase", phase_w), lpad("Calls", 8), lpad("Time [s]", 14), show_allocations ? lpad("Bytes", 14) * lpad("Bytes/Call", 14) : "")
    shown = 0
    for phase in sort!(collect(keys(timings)); by = string)
      shown >= max_rows && break
      row = timings[phase]
      row isa NamedTuple || continue
      hasproperty(row, :calls) || continue
      hasproperty(row, :elapsed_s) || continue
      calls = getproperty(row, :calls)
      elapsed_s = getproperty(row, :elapsed_s)
      bytes = _perf_timing_bytes(row)
      bytes_per_call = calls > 0 ? Int(fld(bytes, calls)) : 0
      bytes_str = show_allocations ? lpad(string(bytes), 14) * lpad(string(bytes_per_call), 14) : ""
      println(io, rpad(string(phase), phase_w), lpad(string(calls), 8), lpad(string(round(elapsed_s; digits = 6)), 14), bytes_str)
      shown += 1
    end
    for row in events
      shown >= max_rows && break
      phase = hasproperty(row, :label) ? getproperty(row, :label) : :event
      elapsed_s = hasproperty(row, :seconds) ? getproperty(row, :seconds) : 0.0
      bytes_str = show_allocations ? lpad("-", 14) * lpad("-", 14) : ""
      println(io, rpad(string(phase), phase_w), lpad("1", 8), lpad(string(round(elapsed_s; digits = 6)), 14), bytes_str)
      shown += 1
    end
    total_rows = length(timings) + length(events)
    if total_rows > shown
      println(io, "  ... ", total_rows - shown, " additional rows")
    end
  else
    println(io, "(no recorded events)")
  end

  if effective_level === :full && !isempty(events)
    println(io)
    println(io, "Benchmark events")
    println(io, "----------------")
    rows = min(length(events), max_rows)
    for i = 1:rows
      row = events[i]
      label = hasproperty(row, :label) ? getproperty(row, :label) : :event
      seconds = hasproperty(row, :seconds) ? getproperty(row, :seconds) : 0.0
      println(io, "  ", label, ": ", round(seconds; digits = 6), " s")
    end
  end

  if effective_level === :full && show_iteration_table && !isempty(iterations)
    println(io)
    println(io, "Iteration diagnostics")
    println(io, "---------------------")
    rows = min(length(iterations), max_rows)
    for i = 1:rows
      row = iterations[i]
      println(io, "  ", row)
    end
    if length(iterations) > rows
      println(io, "  ... ", length(iterations) - rows, " additional iterations")
    end
  end
  _print_timing_coverage(io, profile; level = effective_level)
  return nothing
end

"""
    emit_performance_summary(profile; ...)

Emit performance output to console and/or logfile according to runner output
configuration.
"""
function emit_performance_summary(profile; logfile::AbstractString = "", print_to_console::Bool = true, write_to_logfile::Bool = true, max_rows::Int = 25, console_level::Symbol = :compact, logfile_level::Union{Symbol,Nothing} = nothing)
  if print_to_console
    if console_level === :compact && Bool(get(profile, :compact_logging, false))
      println(stdout, "Performance Summary (compact)")
      println(stdout, "-----------------------------")
      _print_timing_coverage(stdout, profile; level = :compact)
    else
      print_performance_profile(stdout, profile; max_rows = max_rows, level = console_level)
    end
  end
  if write_to_logfile && !isempty(logfile)
    open(logfile, "a") do io
      print_performance_profile(io, profile; max_rows = max_rows, level = logfile_level)
      println(io)
    end
  end
  return nothing
end

"""
    parse_runtime_threads_request(raw)

Parse runtime-thread configuration tokens (`"keep"`, `"auto"`, integer-like
strings) into `Int` thread counts or `nothing`.
"""
function parse_runtime_threads_request(raw)::Union{Int,Nothing}
  sval = lowercase(strip(string(raw)))
  sval in ("", "keep", "default", "false", "off") && return nothing
  sval == "auto" && return Sys.CPU_THREADS
  iv = tryparse(Int, sval)
  isnothing(iv) && return nothing
  return iv > 0 ? iv : nothing
end

"""
    runtime_thread_status(cfg)

Resolve requested Julia/BLAS thread settings, apply BLAS runtime changes, and
return a status tuple for reporting.
"""
function runtime_thread_status(cfg::RuntimeConfig)
  requested_julia = parse_runtime_threads_request(cfg.julia_threads)
  active_julia = Threads.nthreads()
  julia_applied = isnothing(requested_julia) || requested_julia == active_julia
  julia_startup_required = !isnothing(requested_julia) && requested_julia != active_julia

  req_blas = lowercase(strip(cfg.blas_threads))
  requested_blas = parse_runtime_threads_request(cfg.blas_threads)
  before = BLAS.get_num_threads()
  # BLAS threads are runtime-mutable; Julia threads are startup-only.
  if req_blas != "" && req_blas != "keep" && !isnothing(requested_blas)
    BLAS.set_num_threads(requested_blas)
  end
  active_blas = BLAS.get_num_threads()
  blas_applied = isnothing(requested_blas) || requested_blas == active_blas
  return (;
    cpu_threads = Sys.CPU_THREADS,
    julia_threads = active_julia,
    blas_threads_before = before,
    blas_threads = active_blas,
    requested_blas_threads = cfg.blas_threads,
    requested_julia_threads = cfg.julia_threads,
    requested_julia_threads_resolved = requested_julia,
    requested_blas_threads_resolved = requested_blas,
    julia_applied = julia_applied,
    julia_startup_required = julia_startup_required,
    blas_applied = blas_applied,
    parallel_enabled = cfg.parallel.enabled,
    parallel_max_tasks = parallel_max_tasks(cfg.parallel),
  )
end

# once per process, not per solve: parallel enabled but only one Julia thread
const _PARALLEL_SINGLE_THREAD_HINTED = Ref(false)

"""
    print_runtime_thread_config(io, status)

Print runtime thread request/active/apply status, including startup guidance
when Julia thread requests cannot be applied in-process.
"""
function print_runtime_thread_config(io::IO, status)
  println(io, "Runtime thread configuration")
  println(io, "CPU threads   : ", status.cpu_threads)
  println(io, "Julia threads : requested=", isnothing(status.requested_julia_threads_resolved) ? "keep" : status.requested_julia_threads_resolved, " active=", status.julia_threads, " applied=", status.julia_applied, " startup_required=", status.julia_startup_required)
  println(io, "BLAS threads  : requested=", isnothing(status.requested_blas_threads_resolved) ? "keep" : status.requested_blas_threads_resolved, " active=", status.blas_threads, " applied=", status.blas_applied)
  println(io, "parallel: enabled=", status.parallel_enabled, " max_tasks=", status.parallel_max_tasks)
  if status.parallel_enabled && status.julia_threads == 1 && !_PARALLEL_SINGLE_THREAD_HINTED[]
    _PARALLEL_SINGLE_THREAD_HINTED[] = true
    println(io, "Hint: runtime.parallel.enabled is true but Julia runs with 1 thread; start with julia --threads=auto to use it.")
  end
  if status.julia_startup_required
    println(io, "Request not applied: Julia threads must be set at process startup.")
    println(io, "Start with:")
    println(io, "  julia --threads=", status.requested_julia_threads_resolved, " --project=<project> <script>.jl")
  end
  return nothing
end

"""
    run_with_output_capture(f; capture_stdout=true, capture_stderr=true)

Run `f()` with redirected stdio and return `(result, stdout, stderr)`.

Used by the runner to isolate diagnostic output for logfile routing.
"""
function run_with_output_capture(f::Function; capture_stdout::Bool = true, capture_stderr::Bool = true)
  stdout_text = ""
  stderr_text = ""
  result = nothing
  mktemp() do out_path, out_io
    mktemp() do err_path, err_io
      out_target = capture_stdout ? out_io : stdout
      err_target = capture_stderr ? err_io : stderr
      result = redirect_stdio(stdout = out_target, stderr = err_target) do
        f()
      end
      flush(out_io)
      flush(err_io)
      capture_stdout && (stdout_text = read(out_path, String))
      capture_stderr && (stderr_text = read(err_path, String))
    end
  end
  return (result = result, stdout = stdout_text, stderr = stderr_text)
end

"""
    run_silent_for_benchmark(f)

Execute benchmark payload `f` via `invokelatest` while suppressing captured
stdio output.
"""
run_silent_for_benchmark(f::Function) = run_with_output_capture(() -> Base.invokelatest(f); capture_stdout = true, capture_stderr = true).result

"""
    benchmark_trial_seconds(f; samples, seconds) -> (median_s, min_s)

Repeated timing of `f()` with BenchmarkTools: median and minimum of the
trial in seconds. The method comes with the package extension
`SparlectraBenchmarkToolsExt`, which Julia loads once `BenchmarkTools` is
loaded next to Sparlectra (`using BenchmarkTools`). Sparlectra does not
depend on BenchmarkTools, so an installation does not compile it and the
packages it brings.
"""
function benchmark_trial_seconds end

# the benchmark mode needs the extension; without it the run stops before
# any work, with the way to get it, instead of timing some other way
function _require_benchmark_extension()
  Base.get_extension(@__MODULE__, :SparlectraBenchmarkToolsExt) === nothing || return nothing
  throw(ArgumentError("benchmark.enabled needs the package BenchmarkTools: load it next to Sparlectra (`using BenchmarkTools`) and run again, or set benchmark.enabled to false. Sparlectra does not install it; add it with `import Pkg; Pkg.add(\"BenchmarkTools\")` where it is missing."))
end

"""
    append_captured_output_to_logfile(logfile, captured; section_title="")

Append captured stdout/stderr chunks to the MATPOWER logfile.
"""
function append_captured_output_to_logfile(logfile::AbstractString, captured; section_title::AbstractString = "")
  chunks = String[]
  !isempty(captured.stdout) && push!(chunks, captured.stdout)
  !isempty(captured.stderr) && push!(chunks, captured.stderr)
  isempty(chunks) && return nothing
  open(logfile, "a") do io
    !isempty(section_title) && println(io, section_title)
    for chunk in chunks
      print(io, chunk)
      endswith(chunk, '\n') || println(io)
    end
    println(io)
  end
  return nothing
end

"""
    _compact_run_summary(status)

Build a single-line compact summary string from a MATPOWER run status object.
"""
function _compact_run_summary(status)::String
  isnothing(status) && return "summary status=unavailable"
  representative_elapsed_s = hasproperty(status, :elapsed_s) ? getproperty(status, :elapsed_s) : 0.0
  solver_elapsed_s = hasproperty(status, :solver_elapsed_s) ? getproperty(status, :solver_elapsed_s) : nothing
  benchmark_median_s = hasproperty(status, :benchmark_median_s) ? getproperty(status, :benchmark_median_s) : nothing
  method = hasproperty(status, :method) ? getproperty(status, :method) : :rectangular
  outcome = hasproperty(status, :outcome) ? getproperty(status, :outcome) : :not_converged
  numerical_solution = hasproperty(status, :numerical_converged) ? (getproperty(status, :numerical_converged) ? "OK" : "FAIL") : "FAIL"
  solution_available = hasproperty(status, :solution_available) ? Bool(getproperty(status, :solution_available)) : (numerical_solution == "OK")
  limit_validation = hasproperty(status, :limit_validation_status) ? uppercase(String(getproperty(status, :limit_validation_status))) : (hasproperty(status, :q_limit_active_set_ok) ? (getproperty(status, :q_limit_active_set_ok) ? "OK" : "FAIL") : "SKIP")
  final_converged = hasproperty(status, :final_converged) ? getproperty(status, :final_converged) : true
  final_mismatch = hasproperty(status, :final_mismatch) ? getproperty(status, :final_mismatch) : NaN
  reason_text = hasproperty(status, :reason_text) ? getproperty(status, :reason_text) : "none"
  iterations = hasproperty(status, :iterations) ? getproperty(status, :iterations) : -1
  pv2pq_events = hasproperty(status, :pv2pq_events) ? getproperty(status, :pv2pq_events) : 0
  pv2pq_buses = hasproperty(status, :pv2pq_buses) ? getproperty(status, :pv2pq_buses) : 0
  qlimit_active_set_changes = hasproperty(status, :qlimit_active_set_changes) ? getproperty(status, :qlimit_active_set_changes) : 0
  qlimit_reenable_events = hasproperty(status, :qlimit_reenable_events) ? getproperty(status, :qlimit_reenable_events) : 0
  benchmark_fragment = isnothing(benchmark_median_s) ? "" : " benchmark_median=$(round(benchmark_median_s * 1000.0; digits = 6)) ms"
  solver_fragment = isnothing(solver_elapsed_s) ? " solver_time=unavailable" : " solver_time=$(round(Float64(solver_elapsed_s); digits = 6)) s"
  result_output_s = hasproperty(status, :result_output_s) ? getproperty(status, :result_output_s) : nothing
  result_output_fragment = isnothing(result_output_s) ? "" : " result_output_time=$(round(Float64(result_output_s); digits = 6)) s"
  return "summary method=$(method) outcome=$(outcome) numerical_solution=$(numerical_solution) solution_available=$(solution_available) limit_validation=$(limit_validation) final_converged=$(final_converged) final_mismatch=$(round(final_mismatch; digits = 9)) iterations=$(iterations) representative_time=$(round(representative_elapsed_s; digits = 6)) s$(solver_fragment)$(result_output_fragment)$(benchmark_fragment) pv2pq_events=$(pv2pq_events) pv2pq_buses=$(pv2pq_buses) qlimit_active_set_changes=$(qlimit_active_set_changes) qlimit_reenable_events=$(qlimit_reenable_events) reason=\"$(reason_text)\""
end

"""
    with_powerflow_method(cfg, method)

Create a configuration copy with `powerflow.method` replaced by `method`.
"""
function with_powerflow_method(cfg::SparlectraConfig, method::Symbol)::SparlectraConfig
  pf = cfg.powerflow
  pf_kwargs = NamedTuple{fieldnames(PowerFlowConfig)}(getfield.(Ref(pf), fieldnames(PowerFlowConfig)))
  pf2 = PowerFlowConfig(; pf_kwargs..., method = method)
  return SparlectraConfig(; powerflow = pf2, state_estimation = cfg.state_estimation, matpower = cfg.matpower, matpower_export = cfg.matpower_export, model = cfg.model, performance = cfg.performance, benchmark = cfg.benchmark, runtime = cfg.runtime, diagnostics = cfg.diagnostics, output = cfg.output, control = cfg.control)
end

function _copy_model_with(model::ModelConfig; kwargs...)
  fields = NamedTuple{fieldnames(ModelConfig)}(getfield.(Ref(model), fieldnames(ModelConfig)))
  return ModelConfig(; fields..., kwargs...)
end

function _copy_config_with(cfg::SparlectraConfig; powerflow = cfg.powerflow, matpower = cfg.matpower, model = cfg.model)
  return SparlectraConfig(; powerflow = powerflow, state_estimation = cfg.state_estimation, matpower = matpower, matpower_export = cfg.matpower_export, model = model, performance = cfg.performance, benchmark = cfg.benchmark, runtime = cfg.runtime, diagnostics = cfg.diagnostics, output = cfg.output, control = cfg.control)
end

function _auto_profile_row_value(rows, option::AbstractString, field::Symbol)
  for row in rows
    row.option == option && return getfield(row, field)
  end
  return ""
end

function _synthetic_pf_perf_row(limit, meta, result)
  return (
    limit = limit,
    nbus = meta.actual_buses,
    converged = result.final_converged,
    numerical_converged = result.numerical_converged,
    solution_available = result.solution_available,
    outcome = result.outcome,
    reason = result.reason,
    iterations = result.iterations,
    solve_ms = result.elapsed_s * 1000.0,
  )
end

"""
    run_synthetic_tiled_grid_pf_perf(; config_file, args, outdir)

Generate a tiled synthetic grid and measure the power flow on it; the
performance harness entry.
"""
function run_synthetic_tiled_grid_pf_perf(; config_file::AbstractString = "", args = String[], outdir::AbstractString = "")
  !isempty(strip(config_file)) && load_sparlectra_config!(String(config_file); reload = true)
  limits = isempty(args) ? [20] : Int[parse(Int, a) for a in args if !startswith(a, "--")]
  isempty(limits) && (limits = [20])
  # the output folder of the run, else tempdir: never the package folder
  dir = isempty(strip(outdir)) ? joinpath(tempdir(), "sparlectra_logs") : String(outdir)
  mkpath(dir)
  logfile = joinpath(dir, "synthetic_tiled_grid_pf_perf_$(Dates.format(now(), "yyyymmdd_HHMMSS")).log")
  rows = NamedTuple[]
  for limit in limits
    net, meta = build_synthetic_tiled_grid_net(limit)
    result = _run_sparlectra(net = net; emit_output = false)
    push!(rows, _synthetic_pf_perf_row(limit, meta, result))
  end
  open(logfile, "w") do io
    println(io, "limit nbus converged numerical_converged solution_available outcome reason iterations solve_ms")
    for r in rows
      println(io, "$(r.limit) $(r.nbus) $(r.converged) $(r.numerical_converged) $(r.solution_available) $(r.outcome) $(r.reason) $(r.iterations) $(round(r.solve_ms;digits=3))")
    end
  end
  println("Synthetic tiled-grid benchmark")
  println("limit nbus converged numerical_converged solution_available outcome reason iterations solve_ms")
  for r in rows
    println("$(r.limit) $(r.nbus) $(r.converged) $(r.numerical_converged) $(r.solution_available) $(r.outcome) $(r.reason) $(r.iterations) $(round(r.solve_ms;digits=3))")
  end
  println("Wrote log file: ", logfile)
  return (rows = rows, logfile = logfile)
end

"""
    run_voltage_dependent_control_demo(; config_file, plot_curve)

Run the Q(U)/P(U) controller demonstration case and print its outcome.
"""
function run_voltage_dependent_control_demo(; config_file::AbstractString = "", plot_curve::Union{Bool,Nothing} = nothing)
  !isempty(strip(config_file)) && load_sparlectra_config!(String(config_file); reload = true)
  qu_points = [(103.4, 35.0), (110.0, 0.0), (116.6, -25.0)]
  pu_points = [(103.4, 25.0), (110.0, 10.0), (116.6, 0.0)]
  net = Net(name = "voltage_dependent_control", baseMVA = 100.0)
  addBus!(net = net, busName = "Slack", vn_kV = 110.0)
  addBus!(net = net, busName = "Prosumer", vn_kV = 110.0)
  # 30 km at 110 kV: 6.05 + j54.45 ohm (0.05 + j0.45 pu on 100 MVA)
  addACLine!(net = net, fromBus = "Slack", toBus = "Prosumer", r_ohm = 6.05, x_ohm = 54.45, length_km = 30.0)
  addProsumer!(net = net, busName = "Slack", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "Slack")
  qu_curve = make_characteristic(qu_points; voltage_unit = :kV, value_unit = :MVAr, vn_kV = 110.0, sbase_MVA = net.baseMVA)
  pu_curve = make_characteristic(pu_points; voltage_unit = :kV, value_unit = :MW, vn_kV = 110.0, sbase_MVA = net.baseMVA)
  addProsumer!(net = net, busName = "Prosumer", type = "SYNCHRONOUSMACHINE", p = 10.0, q = 0.0, qu_controller = QUController(qu_curve; qmin_MVAr = -50.0, qmax_MVAr = 50.0, sbase_MVA = net.baseMVA), pu_controller = PUController(pu_curve; pmin_MW = 0.0, pmax_MW = 50.0, sbase_MVA = net.baseMVA))
  addProsumer!(net = net, busName = "Prosumer", type = "ENERGYCONSUMER", p = 45.0, q = 18.0)
  cfg = SparlectraConfig(powerflow = PowerFlowConfig(max_iter = 40, tol = 1e-9), output = OutputConfig(logfile_results = :off))
  result = run_sparlectra(net = net, config = cfg)
  println("Voltage-dependent control demo converged=", result.numerical_converged, " iterations=", result.iterations, " plot_curve=", isnothing(plot_curve) ? "default" : string(plot_curve))
  return net
end
