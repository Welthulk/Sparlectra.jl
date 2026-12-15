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

# Author: Udo Schmitz (https://github.com/Welthulk)
# Date: 20.5.2026
# file: lib/SparlectraAdapters/src/matpower/matpower_runner.jl
# purpose: config-driven MATPOWER case runner (run_matpower_case): log file,
#          header and the import auto-profile convention scan; the
#          performance report it prints is in the core
#          (src/performance_report.jl)


"""
    matpower_run_logfile_path(casefile, cfg; outdir = "")

Build the per-run MATPOWER logfile path in the output folder of the run
(`outdir`), or in `sparlectra_logs` under `tempdir()` when the run names
none. Never the package folder: an installed package may be read-only.
"""
function matpower_run_logfile_path(casefile::AbstractString, cfg::OutputConfig; outdir::AbstractString = "")
  log_dir = isempty(strip(outdir)) ? joinpath(tempdir(), "sparlectra_logs") : String(outdir)
  mkpath(log_dir)
  stem = splitext(basename(casefile))[1]
  return joinpath(log_dir, "run_$(stem)_$(Dates.format(now(), "yyyymmdd_HHMMSS")).log")
end

"""
    print_matpower_runner_header(io; ...)

Print the standard MATPOWER runner banner with resolved config, case, method,
and logging/performance settings.
"""
function print_matpower_runner_header(io::IO; default_config::AbstractString, user_config::AbstractString, casefile::AbstractString, logfile::AbstractString, methods::AbstractVector{Symbol}, benchmark::BenchmarkConfig, performance::PerformanceConfig)
  println(io, "-"^94)
  println(io, "Sparlectra version: ", pkgversion(Sparlectra))
  println(io, "config default    : ", default_config)
  println(io, "config user       : ", isempty(user_config) ? "not found" : user_config)
  println(io, "casefile          : ", casefile)
  println(io, "logfile           : ", logfile)
  println(io, "method(s)         : ", join(string.(methods), ", "))
  println(io, "benchmark         : ", benchmark.enabled ? "enabled" : "disabled")
  println(io, "performance       : ", performance.enabled ? "enabled" : "disabled", ", level=", performance.level)
  println(io, "-"^94)
  return nothing
end


# the user file of the active project when it exists, else ""
_existing_user_config()::String = (p = Sparlectra.user_config_path(); p !== nothing && isfile(p) ? p : "")

"""
    _run_matpower_single(local_case, cfg, profile, status_ref)

Run one MATPOWER power-flow solve and update `status_ref` with elapsed-time and
result-output timing metadata.
"""
function _run_matpower_single(local_case::AbstractString, cfg::SparlectraConfig, profile, status_ref; show_results::Bool = true)
  result = Ref{SparlectraRunResult}()
  t = @elapsed result[] = _run_sparlectra(; casefile = String(local_case), config = cfg, performance_profile = profile, emit_output = show_results)
  status_ref[] = _sparlectra_status_row(result[])
  status = status_ref[]
  if isnothing(status)
    status_ref[] = (method = cfg.powerflow.method, elapsed_s = t)
  else
    timings = get(profile, :timings, Dict{Symbol,Any}())
    result_output_s = haskey(timings, :result_output) ? _perf_timing_seconds(timings[:result_output]) : nothing
    status_ref[] = merge(status, (method = cfg.powerflow.method, elapsed_s = t, result_output_s = result_output_s))
  end
  return t
end

"""
    _run_matpower_single_routed(local_case, cfg, profile, status_ref; ...)

Run one solve either directly to console or through captured stdio for later
logfile emission.
"""
function _run_matpower_single_routed(local_case::AbstractString, cfg::SparlectraConfig, profile, status_ref; to_console::Bool = false, capture_for_log::Bool = false, show_results::Bool = true)
  if to_console && !capture_for_log
    return _run_matpower_single(local_case, cfg, profile, status_ref; show_results = show_results)
  end
  captured = run_with_output_capture(capture_stdout = true, capture_stderr = true) do
    _run_matpower_single(local_case, cfg, profile, status_ref; show_results = show_results)
  end
  return (elapsed = captured.result, captured = captured)
end


_auto_profile_value_string(x)::String = x isa AbstractFloat ? string(round(x; digits = 8)) : string(x)

function _matpower_import_auto_profile_residual_score(stats)::Float64
  stats isa NamedTuple || return Inf
  get(stats, :ok, false) || return Inf
  return max(Float64(get(stats, :max_p_mis_pu, Inf)), Float64(get(stats, :max_q_mis_pu, Inf)))
end

function _matpower_import_auto_profile_convention_scan(mpc; vmva_stats = MatpowerIO.vmva_power_mismatch_stats)
  rows = NamedTuple[]
  for shift_unit in (:deg, :rad), shift_sign in (1.0, -1.0), ratio in (:normal, :reciprocal)
    stats = vmva_stats(mpc; matpower_shift_unit = shift_unit, matpower_shift_sign = shift_sign, matpower_ratio = ratio)
    push!(rows, (shift_unit = shift_unit, shift_sign = shift_sign, ratio = ratio, stats = stats, score = _matpower_import_auto_profile_residual_score(stats)))
  end
  sort!(rows; by = row -> row.score)
  return rows
end

# Marker prefix of the convention rows when the stored state fits no reading;
# the compact console writer and the tests look for it (like the
# `matpower_auto_profile_scan_skipped:` prefix of the OOM path).
const _AUTO_PROFILE_SCAN_INCONCLUSIVE = "matpower_auto_profile_scan_inconclusive:"

function _matpower_import_auto_profile_scan_skipped_rows(mode::Symbol, mat::MatpowerImportConfig, model::ModelConfig; reason::AbstractString)
  rows = NamedTuple[]
  evidence = "matpower_auto_profile_scan_skipped: $(reason); using configured/default MATPOWER conventions"
  _push_auto_profile_row!(rows, mode, "matpower_import.shift_unit", mat.shift_unit, mat.shift_unit; safe_to_apply = false, reason = evidence)
  _push_auto_profile_row!(rows, mode, "matpower_import.shift_sign", mat.shift_sign, mat.shift_sign; safe_to_apply = false, reason = evidence)
  _push_auto_profile_row!(rows, mode, "matpower_import.ratio", mat.ratio, mat.ratio; safe_to_apply = false, reason = evidence)
  _push_auto_profile_row!(rows, mode, "model.bus_shunt_model", model.bus_shunt_model, model.bus_shunt_model; safe_to_apply = false, reason = evidence)
  return rows
end

function _matpower_import_auto_profile_shunt_score(mpc, include_shunts::Bool; shift_unit, shift_sign, ratio)::Float64
  bus = copy(mpc.bus)
  if !include_shunts && size(bus, 2) >= 6
    bus[:, 5] .= 0.0
    bus[:, 6] .= 0.0
  end
  mpc2 = MatpowerIO.MatpowerCase(mpc.name, mpc.baseMVA, bus, mpc.gen, mpc.branch, mpc.gencost, mpc.bus_name, mpc.branch_name, mpc.branch_kind, mpc.for001_contingencies, mpc.dcline)
  return _matpower_import_auto_profile_residual_score(MatpowerIO.vmva_power_mismatch_stats(mpc2; matpower_shift_unit = shift_unit, matpower_shift_sign = shift_sign, matpower_ratio = ratio))
end

function _matpower_import_auto_profile_action(mode::Symbol, current, recommended; safe_to_apply::Bool)::Symbol
  current == recommended && return :keep
  mode === :apply && safe_to_apply && return :applied
  mode === :apply && return :skipped
  return :recommend
end

function _push_auto_profile_row!(rows, mode::Symbol, option::AbstractString, current, recommended; safe_to_apply::Bool, reason::AbstractString, evidence::AbstractString = "")
  push!(
    rows,
    (
      option = String(option),
      current = _auto_profile_value_string(current),
      recommended = _auto_profile_value_string(recommended),
      action = _matpower_import_auto_profile_action(mode, current, recommended; safe_to_apply = safe_to_apply),
      reason = String(reason),
      evidence = String(evidence),
      raw_current = current,
      raw_recommended = recommended,
    ),
  )
  return rows
end

function _matpower_import_auto_profile_has_vg_mismatch(mpc; tol::Float64)
  rows = MatpowerIO.pv_voltage_reference_rows(mpc; matpower_pv_voltage_source = :gen_vg, tol = tol, warn = false)
  mismatches = [row for row in rows if isfinite(row.dvg_bus) && abs(row.dvg_bus) > tol]
  return (rows = rows, mismatches = mismatches)
end

function _copy_matpower_with(mat::MatpowerImportConfig; kwargs...)
  fields = NamedTuple{fieldnames(MatpowerImportConfig)}(getfield.(Ref(mat), fieldnames(MatpowerImportConfig)))
  return MatpowerImportConfig(; fields..., kwargs...)
end


function matpower_import_auto_profile(mpc, cfg::SparlectraConfig; mode::Symbol = cfg.matpower.auto_profile, convention_scan = _matpower_import_auto_profile_convention_scan)
  mode in (:off, :recommend, :apply) || throw(ArgumentError("matpower auto-profile mode must be off, recommend, or apply."))
  mode === :off && return (config = cfg, rows = NamedTuple[], applied = NamedTuple[])

  mat = cfg.matpower
  model = cfg.model
  pf = cfg.powerflow
  rows = NamedTuple[]
  applied_pairs = Pair{Symbol,Any}[]

  convention_rows = try
    convention_scan(mpc)
  catch err
    if err isa OutOfMemoryError
      @warn "matpower_auto_profile_scan_skipped: convention scan skipped because memory allocation failed; using configured/default MATPOWER conventions"
      return (config = cfg, rows = _matpower_import_auto_profile_scan_skipped_rows(mode, mat, model; reason = "convention scan skipped because memory allocation failed"), applied = ())
    end
    rethrow()
  end
  current_row = only([row for row in convention_rows if row.shift_unit === mat.shift_unit && row.shift_sign == mat.shift_sign && row.ratio === mat.ratio])
  best = first(convention_rows)
  current_score = current_row.score
  best_score = best.score
  # The scan ranks the readings by how well the STORED VM/VA columns balance
  # the power equations. That ranking is evidence about the file's convention
  # only when the columns are a solved state under some reading: the PEGASE
  # files score 0.5 to 3.9 pu under their best
  # reading, and a state that fits nothing must not pick a convention. Above
  # the threshold the configured values stay and the rows say why.
  max_fit = cfg.matpower.auto_profile_max_fit_pu
  fit_inconclusive = isfinite(best_score) && best_score > max_fit
  strong_convention = !fit_inconclusive && isfinite(current_score) && isfinite(best_score) && best_score + 1.0e-8 < min(current_score * 0.25, current_score - 1.0e-6)
  convention_reason = if fit_inconclusive
    string(_AUTO_PROFILE_SCAN_INCONCLUSIVE, " stored VM/VA are not a solved state under any reading (best score ", round(best_score; digits = 4), " pu above model.auto_profile_max_fit_pu = ", max_fit, "); convention kept")
  elseif strong_convention
    "residual scan found a clearly better MATPOWER branch convention"
  else
    "residual scan is ambiguous or current convention is best"
  end
  convention_evidence = "current=$(round(current_score; digits = 8)) best=$(round(best_score; digits = 8))"
  rec_shift_unit = strong_convention ? best.shift_unit : mat.shift_unit
  rec_shift_sign = strong_convention ? best.shift_sign : mat.shift_sign
  rec_ratio = strong_convention ? best.ratio : mat.ratio
  _push_auto_profile_row!(rows, mode, "matpower_import.shift_unit", mat.shift_unit, rec_shift_unit; safe_to_apply = strong_convention, reason = convention_reason, evidence = convention_evidence)
  _push_auto_profile_row!(rows, mode, "matpower_import.shift_sign", mat.shift_sign, rec_shift_sign; safe_to_apply = strong_convention, reason = convention_reason, evidence = convention_evidence)
  _push_auto_profile_row!(rows, mode, "matpower_import.ratio", mat.ratio, rec_ratio; safe_to_apply = strong_convention, reason = convention_reason, evidence = convention_evidence)
  if mode === :apply && strong_convention
    push!(applied_pairs, :shift_unit => rec_shift_unit, :shift_sign => rec_shift_sign, :ratio => rec_ratio)
  end

  shunt_adm_score = _matpower_import_auto_profile_shunt_score(mpc, true; shift_unit = rec_shift_unit, shift_sign = rec_shift_sign, ratio = rec_ratio)
  shunt_vdi_score = _matpower_import_auto_profile_shunt_score(mpc, false; shift_unit = rec_shift_unit, shift_sign = rec_shift_sign, ratio = rec_ratio)
  current_shunt_score = model.bus_shunt_model === :admittance ? shunt_adm_score : shunt_vdi_score
  best_shunt_model = shunt_adm_score <= shunt_vdi_score ? :admittance : :voltage_dependent_injection
  best_shunt_score = min(shunt_adm_score, shunt_vdi_score)
  # same threshold as the convention scan: both shunt readings are judged on
  # the stored state, so a state that fits neither is no evidence either
  shunt_inconclusive = isfinite(best_shunt_score) && best_shunt_score > max_fit
  strong_shunt = !shunt_inconclusive && isfinite(current_shunt_score) && isfinite(best_shunt_score) && best_shunt_score + 1.0e-8 < min(current_shunt_score * 0.25, current_shunt_score - 1.0e-6)
  rec_shunt = strong_shunt ? best_shunt_model : model.bus_shunt_model
  _push_auto_profile_row!(
    rows,
    mode,
    "model.bus_shunt_model",
    model.bus_shunt_model,
    rec_shunt;
    safe_to_apply = strong_shunt,
    reason = shunt_inconclusive ? string(_AUTO_PROFILE_SCAN_INCONCLUSIVE, " stored VM/VA are not a solved state under either shunt model (best score ", round(best_shunt_score; digits = 4), " pu above model.auto_profile_max_fit_pu = ", max_fit, "); model kept") :
             strong_shunt ? "bus-shunt residual scan found a clearly better model" : "bus-shunt residual scan is ambiguous or current model is best",
    evidence = "admittance=$(round(shunt_adm_score; digits = 8)) voltage_dependent_injection=$(round(shunt_vdi_score; digits = 8))",
  )
  mode === :apply && strong_shunt && push!(applied_pairs, :bus_shunt_model => rec_shunt)

  vg = _matpower_import_auto_profile_has_vg_mismatch(mpc; tol = mat.pv_voltage_mismatch_tol_pu)
  has_online_vg = any(row -> !isempty(row.gen_vgs), vg.rows)
  rec_pv_source = has_online_vg ? :gen_vg : mat.pv_voltage_source
  pv_reason = has_online_vg ? "online GEN.VG values are available for PV/REF buses" : "no online GEN.VG values available for PV/REF buses"
  _push_auto_profile_row!(rows, mode, "matpower_import.pv_voltage_source", mat.pv_voltage_source, rec_pv_source; safe_to_apply = false, reason = pv_reason, evidence = "pv_ref_buses=$(length(vg.rows)) vg_bus_mismatches=$(length(vg.mismatches))")
  rec_compare = isempty(vg.mismatches) ? mat.compare_voltage_reference : :hybrid
  _push_auto_profile_row!(
    rows,
    mode,
    "matpower_import.compare_voltage_reference",
    mat.compare_voltage_reference,
    rec_compare;
    safe_to_apply = true,
    reason = isempty(vg.mismatches) ? "BUS.VM and GEN.VG are consistent within tolerance" : "BUS.VM / GEN.VG mismatch detected; hybrid comparison keeps PQ buses on BUS.VM",
    evidence = "vg_bus_mismatches=$(length(vg.mismatches)) tol=$(mat.pv_voltage_mismatch_tol_pu)",
  )
  mode === :apply && rec_compare !== mat.compare_voltage_reference && push!(applied_pairs, :compare_voltage_reference => rec_compare)

  nbus = size(mpc.bus, 1)
  npv = count(r -> Int(mpc.bus[r, 2]) == 2, axes(mpc.bus, 1))
  fragile_start = nbus >= 1000 || npv >= 100 || (isfinite(best_score) && best_score > 1.0e-3)
  if fragile_start
    robust_start = (angle_mode = :dc, voltage_mode = :profile_blend, start_projection = true, try_dc_start = true, try_blend_scan = true, branch_guard = true, measure_candidates = true, reuse_import_data = true)
    for (field, rec) in pairs(robust_start)
      cur = getfield(pf.start_mode, field)
      # Auto-profile may recommend solver-start settings, but applying them can
      # change the Newton basin. Keep solver-start overrides conservative unless
      # the user explicitly opted into them.
      _push_auto_profile_row!(rows, mode, "power_flow.start_mode.$(field)", cur, rec; safe_to_apply = false, reason = "large or fragile MATPOWER case; robust imported/DC start is only a recommendation", evidence = "nbus=$(nbus) npv=$(npv) best_residual=$(round(best_score; digits = 8))")
    end
  end

  q_ranges = Float64[]
  if size(mpc.gen, 2) >= 5
    for g in axes(mpc.gen, 1)
      size(mpc.gen, 2) >= 8 && mpc.gen[g, 8] <= 0.0 && continue
      push!(q_ranges, abs(Float64(mpc.gen[g, 4] - mpc.gen[g, 5])) / mpc.baseMVA)
    end
  end
  narrow_q = count(x -> x <= 0.02, q_ranges)
  qlimit_risk = npv >= 100 || narrow_q >= 1
  if qlimit_risk
    q_recs = (
      start_iter = 3,
      start_mode = :iteration_or_auto,
      hysteresis_pu = 0.01,
      cooldown_iters = 1,
      guard = true,
      guard_min_q_range_pu = 0.02,
      guard_narrow_range_mode = :lock_pq,
      guard_zero_range_mode = :lock_pq,
      guard_violation_mode = :lock_pq,
      guard_max_switches = DEFAULT_QLIMIT_CONFIG.guard_max_switches,
      guard_max_remaining_violations = 0,
    )
    for (field, rec) in pairs(q_recs)
      cur = getfield(pf.qlimits, field)
      option = field in (:guard_min_q_range_pu, :guard_narrow_range_mode, :guard_zero_range_mode, :guard_violation_mode, :guard_max_switches, :guard_max_remaining_violations) ? "power_flow.qlimits.guard.$(replace(String(field), "guard_" => ""))" : "power_flow.qlimits.$(field)"
      # Explicit user/sidecar settings win over auto-profile recommendations.
      # This prevents Web UI profile detection from silently changing convergence behavior.
      _push_auto_profile_row!(rows, mode, option, cur, rec; safe_to_apply = false, reason = "many PV buses or narrow Q ranges; Q-limit guard change is only a recommendation", evidence = "npv=$(npv) narrow_q_ranges=$(narrow_q)")
    end
  end

  # the recommendations pass through the precedence-level helper, so
  # an explicitly set key (user_set_keys) always survives the auto profile;
  # skipped recommendations become visible rows instead of silent rewrites
  leveled = apply_auto_profile_level(cfg, applied_pairs)
  for pair in leveled.skipped
    option = get(_AUTO_PROFILE_FIELD_KEYS, first(pair), String(first(pair)))
    _push_auto_profile_row!(rows, mode, option, "explicit", last(pair); safe_to_apply = false, reason = "explicitly set by the user; the auto profile yields (precedence level)", evidence = "user_set_keys")
  end
  return (config = leveled.config, rows = rows, applied = Tuple(leveled.applied))
end

function print_matpower_import_auto_profile(io::IO, rows)
  isempty(rows) && return nothing
  println(io, "MATPOWER auto-profile recommendations")
  println(io, "-------------------------------------")
  @printf(io, "%-46s %-14s %-14s %-10s %s\n", "option", "current", "recommended", "action", "reason")
  for row in rows
    reason = isempty(row.evidence) ? row.reason : string(row.reason, " (", row.evidence, ")")
    @printf(io, "%-46s %-14s %-14s %-10s %s\n", row.option, row.current, row.recommended, string(row.action), reason)
  end
  println(io)
  return nothing
end


function print_matpower_import_auto_profile_summary(io::IO, auto_profile_result, cfg::SparlectraConfig)
  rows = auto_profile_result.rows
  isempty(rows) && return nothing
  println(io, "Original MATPOWER import options:")
  println(io, "  auto_profile = ", cfg.matpower.auto_profile)
  println(io, "  ratio        = ", _auto_profile_row_value(rows, "matpower_import.ratio", :current))
  println(io, "  shift_unit   = ", _auto_profile_row_value(rows, "matpower_import.shift_unit", :current))
  println(io, "  shift_sign   = ", _auto_profile_row_value(rows, "matpower_import.shift_sign", :current))
  println(io)
  println(io, "Auto-profile recommendation:")
  println(io, "  ratio        = ", _auto_profile_row_value(rows, "matpower_import.ratio", :recommended))
  println(io, "  shift_unit   = ", _auto_profile_row_value(rows, "matpower_import.shift_unit", :recommended))
  println(io, "  shift_sign   = ", _auto_profile_row_value(rows, "matpower_import.shift_sign", :recommended))
  println(io)
  println(io, "Final effective MATPOWER import options:")
  println(io, "  auto_profile = ", cfg.matpower.auto_profile)
  println(io, "  ratio        = ", cfg.matpower.ratio)
  println(io, "  shift_unit   = ", cfg.matpower.shift_unit)
  println(io, "  shift_sign   = ", cfg.matpower.shift_sign)
  if cfg.matpower.auto_profile === :apply && isempty(auto_profile_result.applied)
    println(io, "  applied      = none (all safe recommendations already matched the runtime options or the scan was ambiguous)")
  elseif cfg.matpower.auto_profile === :apply
    println(io, "  applied      = ", join((string(first(pair), "=", last(pair)) for pair in auto_profile_result.applied), ", "))
  end
  println(io)
  return nothing
end

function print_matpower_import_auto_profile_effective_options(io::IO, cfg::SparlectraConfig)
  println(io, "Final effective MATPOWER auto-profile options")
  println(io, "---------------------------------------------")
  println(io, "model.auto_profile: ", cfg.matpower.auto_profile)
  println(io, "matpower_import.shift_unit: ", cfg.matpower.shift_unit)
  println(io, "matpower_import.shift_sign: ", cfg.matpower.shift_sign)
  println(io, "matpower_import.ratio: ", cfg.matpower.ratio)
  println(io, "model.bus_shunt_model: ", cfg.model.bus_shunt_model)
  println(io, "matpower_import.pv_voltage_source: ", cfg.matpower.pv_voltage_source)
  println(io, "matpower_import.compare_voltage_reference: ", cfg.matpower.compare_voltage_reference)
  println(io, "matpower_import.apply_bus_names: ", cfg.matpower.apply_bus_names)
  println(io, "matpower_import.apply_branch_names: ", cfg.matpower.apply_branch_names)
  println(io, "matpower_import.apply_branch_kind: ", cfg.matpower.apply_branch_kind)
  println(io, "matpower_import.import_for001_contingencies: ", cfg.matpower.import_for001_contingencies)
  println(io, "matpower_import.matpower_dcline_mode: ", cfg.matpower.matpower_dcline_mode)
  println(io, "power_flow.start_mode.angle_mode: ", cfg.powerflow.start_mode.angle_mode)
  println(io, "power_flow.start_mode.voltage_mode: ", cfg.powerflow.start_mode.voltage_mode)
  println(io, "power_flow.start_mode.start_projection: ", cfg.powerflow.start_mode.start_projection)
  println(io, "power_flow.start_mode.try_dc_start: ", cfg.powerflow.start_mode.try_dc_start)
  println(io, "power_flow.start_mode.try_blend_scan: ", cfg.powerflow.start_mode.try_blend_scan)
  println(io, "power_flow.start_mode.branch_guard: ", cfg.powerflow.start_mode.branch_guard)
  println(io, "power_flow.start_mode.measure_candidates: ", cfg.powerflow.start_mode.measure_candidates)
  println(io, "power_flow.start_mode.reuse_import_data: ", cfg.powerflow.start_mode.reuse_import_data)
  println(io, "power_flow.qlimits.start_iter: ", cfg.powerflow.qlimits.start_iter)
  println(io, "power_flow.qlimits.start_mode: ", cfg.powerflow.qlimits.start_mode)
  println(io, "power_flow.qlimits.hysteresis_pu: ", cfg.powerflow.qlimits.hysteresis_pu)
  println(io, "power_flow.qlimits.cooldown_iters: ", cfg.powerflow.qlimits.cooldown_iters)
  println(io, "power_flow.qlimits.guard.enabled: ", cfg.powerflow.qlimits.guard)
  println(io)
  return nothing
end

function print_matpower_import_runtime_options(io::IO, title::AbstractString, cfg::SparlectraConfig)
  println(io, title)
  println(io, "-" ^ textwidth(title))
  println(io, "model.auto_profile: ", cfg.matpower.auto_profile)
  println(io, "matpower_import.ratio: ", cfg.matpower.ratio)
  println(io, "matpower_import.shift_sign: ", cfg.matpower.shift_sign)
  println(io, "matpower_import.shift_unit: ", cfg.matpower.shift_unit)
  println(io, "model.bus_shunt_model: ", cfg.model.bus_shunt_model)
  println(io, "matpower_import.pv_voltage_source: ", cfg.matpower.pv_voltage_source)
  println(io, "matpower_import.compare_voltage_reference: ", cfg.matpower.compare_voltage_reference)
  println(io, "matpower_import.apply_bus_names: ", cfg.matpower.apply_bus_names)
  println(io, "matpower_import.apply_branch_names: ", cfg.matpower.apply_branch_names)
  println(io, "matpower_import.apply_branch_kind: ", cfg.matpower.apply_branch_kind)
  println(io, "matpower_import.import_for001_contingencies: ", cfg.matpower.import_for001_contingencies)
  println(io, "matpower_import.matpower_dcline_mode: ", cfg.matpower.matpower_dcline_mode)
  println(io)
  return nothing
end

function run_matpower_import_auto_profile(mpc, cfg::SparlectraConfig)
  cfg.matpower.auto_profile === :off && return (config = cfg, rows = NamedTuple[], applied = NamedTuple[])
  return matpower_import_auto_profile(mpc, cfg; mode = cfg.matpower.auto_profile)
end

"""
    write_matpower_import_auto_profile(io, auto_profile_result, cfg; casefile)

Report the import-convention analysis, at the verbosity
`output.console_auto_profile` asks for. That setting existed with values
`:off`, `:compact` (the default) and `:full` but was read by nobody, so
every run printed the full block: about seventy console lines for a case
where every single check said "keep". A study tool should not narrate its
importer that loudly, least of all in another product's vocabulary.

- `:off` prints nothing.
- `:compact` prints only the rows that actually RECOMMEND a change, plus
  one line saying how many checks were made and kept.
- `:full` prints the original block: option list before, recommendation
  table, and effective options after.
"""
function write_matpower_import_auto_profile(io::IO, auto_profile_result, cfg::SparlectraConfig; casefile::AbstractString = "", verbosity::Union{Nothing,Symbol} = nothing)
  # `verbosity` overrides the console setting for writers that are NOT the
  # console: the matpower_auto_profile.log artifact keeps the full block,
  # because a file is read on purpose while the console is read by everyone.
  # The rule is compact console output by default, with the detail kept in
  # the run artifacts.
  mode = something(verbosity, cfg.output.console_auto_profile)
  mode === :off && return nothing
  if mode === :full
    !isempty(casefile) && println(io, "Runtime casefile: ", casefile, "\n")
    print_matpower_import_auto_profile_summary(io, auto_profile_result, cfg)
    print_matpower_import_auto_profile(io, auto_profile_result.rows)
    print_matpower_import_auto_profile_effective_options(io, cfg)
    return nothing
  end
  rows = auto_profile_result.rows
  isempty(rows) && return nothing
  changed = [row for row in rows if row.action !== :keep]
  # a scan that fit nothing keeps every convention row at :keep, so the
  # compact line would hide the finding; say it once (the row reason repeats
  # on every convention row, so the first one is enough)
  inconclusive = findfirst(row -> startswith(row.reason, _AUTO_PROFILE_SCAN_INCONCLUSIVE), rows)
  if isempty(changed)
    println(io, "experimental: Import conventions: ", length(rows), " checks, current settings kept.")
    inconclusive === nothing || println(io, "  ", rows[inconclusive].reason)
    return nothing
  end
  println(io, "experimental: Import conventions: ", length(changed), " of ", length(rows), " checks recommend a change.")
  for row in changed
    reason = isempty(row.evidence) ? row.reason : string(row.reason, " (", row.evidence, ")")
    println(io, "  ", row.option, ": ", row.current, " -> ", row.recommended, "  ", reason)
  end
  inconclusive === nothing || println(io, "  ", rows[inconclusive].reason)
  println(io)
  return nothing
end

"""
    run_matpower_case(; casefile::AbstractString = "", config_file::AbstractString = "", outdir::AbstractString = "")

Run MATPOWER import and power-flow with central typed configuration plus
runner-level operational output and logging. The run log goes to `outdir`,
the output folder of the run; without one to `sparlectra_logs` under
`tempdir()` (see `matpower_run_logfile_path`).
"""
function run_matpower_case(; casefile::AbstractString = "", config_file::AbstractString = "", outdir::AbstractString = "")
  if !isempty(strip(config_file))
    load_sparlectra_config!(String(config_file); reload = true)
  else
    load_sparlectra_config!()
  end
  cfg = active_sparlectra_config()
  # before the case is fetched or read: a benchmark run without its
  # extension stops here, with the way to get it
  cfg.benchmark.enabled && _require_benchmark_extension()
  resolved_case = isempty(strip(casefile)) ? cfg.runtime.case : String(casefile)
  isempty(strip(resolved_case)) && throw(ArgumentError("No MATPOWER case selected. Set runtime.case in the active configuration or pass casefile."))
  local_case = FetchMatpowerCase.ensure_casefile(resolved_case)
  logfile = matpower_run_logfile_path(local_case, cfg.output; outdir = outdir)
  auto_profile_result = nothing
  if cfg.matpower.auto_profile !== :off
    mpc_for_profile = MatpowerIO.read_case(local_case; legacy_compat = true)
    auto_profile_result = run_matpower_import_auto_profile(mpc_for_profile, cfg)
    cfg = auto_profile_result.config
  end
  print_matpower_runner_header(
    stdout;
    default_config = DEFAULT_SPARLECTRA_CONFIG_PATH,
    user_config = _existing_user_config(),
    casefile = local_case,
    logfile = logfile,
    methods = cfg.benchmark.methods,
    benchmark = cfg.benchmark,
    performance = cfg.performance,
  )
  open(logfile, "w") do io
    print_matpower_runner_header(
      io;
      default_config = DEFAULT_SPARLECTRA_CONFIG_PATH,
      user_config = _existing_user_config(),
      casefile = local_case,
      logfile = logfile,
      methods = cfg.benchmark.methods,
      benchmark = cfg.benchmark,
      performance = cfg.performance,
    )
  end
  if auto_profile_result !== nothing && cfg.matpower.auto_profile_log
    write_matpower_import_auto_profile(stdout, auto_profile_result, cfg; casefile = local_case)
    open(logfile, "a") do io
      write_matpower_import_auto_profile(io, auto_profile_result, cfg; casefile = local_case, verbosity = :full)
      print_effective_config(io, cfg)
    end
  end
  if cfg.runtime.print_thread_config
    status = runtime_thread_status(cfg.runtime)
    print_runtime_thread_config(stdout, status)
    open(logfile, "a") do io
      print_runtime_thread_config(io, status)
    end
  end
  cfg.diagnostics.log_effective_config && open(logfile, "a") do io
    print_effective_config(io, cfg)
  end

  profile = new_performance_profile(cfg.performance)
  status_ref = Ref{Any}(nothing)

  # Benchmark mode runs one representative solve per method and then measures
  # steady repeated solves separately so benchmark statistics are not polluted by
  # runner/logging output.
  if cfg.benchmark.enabled
    profile[:representative_warmup_runs] = max(0, cfg.performance.representative_warmup_runs)
    if cfg.performance.representative_warmup_runs > 0
      profile[:warmup_override_reason] = "Benchmark mode uses BenchmarkTools repeated samples; dedicated representative warmup loops are not run."
    end
    open(logfile, "a") do io
      println(io, "Benchmark results")
    end
    println("Benchmark results")
    for method in cfg.benchmark.methods
      method_cfg = with_powerflow_method(cfg, method)
      warm_run = _run_matpower_single_routed(local_case, method_cfg, profile, status_ref; to_console = cfg.output.console_diagnostics === :full, capture_for_log = cfg.output.logfile_diagnostics !== :off || cfg.output.logfile_warnings !== :off)
      warm = warm_run isa NamedTuple ? warm_run.elapsed : warm_run
      profile[:representative_elapsed_s] = warm
      if warm_run isa NamedTuple && cfg.output.logfile_diagnostics === :full
        append_captured_output_to_logfile(logfile, warm_run.captured; section_title = "Representative solve diagnostics (method=$(method))")
      end
      bench_status_ref = Ref{Any}(nothing)
      case_for_benchmark = String(local_case)
      payload = () -> run_silent_for_benchmark() do
        Base.invokelatest(_run_sparlectra; casefile = case_for_benchmark, config = method_cfg, performance_profile = nothing, emit_output = false)
      end
      med, mn = Base.invokelatest(benchmark_trial_seconds, payload; samples = max(1, cfg.benchmark.samples), seconds = max(0.01, cfg.benchmark.seconds))
      line = "benchmark method=$(method) representative=$(round(warm;digits=6))s median=$(round(med * 1000.0;digits=6)) ms min=$(round(mn * 1000.0;digits=6)) ms samples=$(cfg.benchmark.samples) seconds=$(cfg.benchmark.seconds)"
      println(line)
      open(logfile, "a") do io
        println(io, line)
      end
      _record_perf!(profile, Symbol("benchmark_$(method)"), med)
      if !isnothing(status_ref[])
        status_ref[] = merge(status_ref[], (benchmark_median_s = med, benchmark_min_s = mn, representative_elapsed_s = warm))
      end
    end
  else
    # Non-benchmark mode keeps one representative solve and optional warmup
    # preparation for cold-vs-warm comparison diagnostics.
    cold_solver_time = nothing
    warm_solver_time = nothing
    warmup_runs = max(0, cfg.performance.representative_warmup_runs)
    cold_profile = nothing
    profile[:representative_warmup_runs] = warmup_runs
    if warmup_runs > 0
      last_warmup_elapsed_s = 0.0
      for _ = 1:warmup_runs
        warm_status_ref = Ref{Any}(nothing)
        cold_profile = Dict{Symbol,Any}()
        warmup_elapsed_s = _run_matpower_single(local_case, cfg, cold_profile, warm_status_ref; show_results = false)
        last_warmup_elapsed_s = warmup_elapsed_s
        if cfg.performance.compare_cold_warm
          st = warm_status_ref[]
          if !isnothing(st) && hasproperty(st, :solver_elapsed_s) && isnothing(cold_solver_time)
            cold_solver_time = getproperty(st, :solver_elapsed_s)
          end
        end
      end
      profile[:last_warmup_elapsed_s] = last_warmup_elapsed_s
    end
    profile[:timing_mode] = _auto_timing_mode(cfg.powerflow.method, warmup_runs)
    run_single = _run_matpower_single_routed(local_case, cfg, profile, status_ref; to_console = cfg.output.console_diagnostics === :full, capture_for_log = cfg.output.logfile_diagnostics !== :off || cfg.output.logfile_warnings !== :off)
    if run_single isa NamedTuple
      profile[:representative_elapsed_s] = run_single.elapsed
      st = status_ref[]
      if !isnothing(st) && hasproperty(st, :solver_elapsed_s)
        warm_solver_time = getproperty(st, :solver_elapsed_s)
      end
      if cfg.output.logfile_diagnostics === :full
        append_captured_output_to_logfile(logfile, run_single.captured; section_title = "Solve diagnostics")
      elseif cfg.output.logfile_diagnostics === :compact
        compact = _compact_run_summary(status_ref[])
        open(logfile, "a") do io
          println(io, "Solve diagnostics (compact)")
          println(io, compact)
          println(io)
        end
      end
    else
      profile[:representative_elapsed_s] = run_single
    end
    if cfg.performance.compare_cold_warm && warmup_runs > 0
      cold_status_ref = Ref{Any}(nothing)
      cold_profile = new_performance_profile(cfg.performance)
      _run_matpower_single(local_case, cfg, cold_profile, cold_status_ref; show_results = false)
      st = cold_status_ref[]
      if !isnothing(st) && hasproperty(st, :solver_elapsed_s)
        cold_solver_time = getproperty(st, :solver_elapsed_s)
      end
      if !(isnothing(cold_solver_time) || isnothing(warm_solver_time) || warm_solver_time == 0)
        speedup = cold_solver_time / warm_solver_time
        println("Cold run solver time : ", round(cold_solver_time; digits = 6), " s")
        println("Warm run solver time : ", round(warm_solver_time; digits = 6), " s")
        println("Warmup speedup       : ", round(speedup; digits = 3), "x")
      end
    end
  end

  summary_line = _compact_run_summary(status_ref[])
  cfg.output.console_summary && println(summary_line)
  open(logfile, "a") do io
    println(io, summary_line)
  end

  write_perf_log = cfg.performance.write_to_logfile && cfg.output.logfile_performance !== :off
  try
    emit_performance_summary(
      profile;
      logfile = logfile,
      print_to_console = cfg.performance.print_to_console,
      write_to_logfile = write_perf_log,
      max_rows = cfg.performance.max_diagnostic_rows,
      console_level = cfg.performance.compact_logging ? :compact : cfg.performance.level,
      logfile_level = cfg.output.logfile_performance,
    )
    println("Wrote log file: ", logfile)
  catch err
    if err isa InterruptException
      println(stderr, "Interrupted by user while writing console output.")
      println(stderr, "Log file already written: ", logfile)
      rethrow()
    end
    rethrow()
  end
  return (status_ref = status_ref[], logfile = logfile, performance_profile = profile)
end

