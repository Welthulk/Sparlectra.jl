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

# file: src/webui/options.jl
# purpose: central Web UI run-option metadata (WEBUI_OPTION_SPECS) mapping
#          form fields to configuration keys, defaults, and allowed values
"""Central metadata for one Web UI run-option form field."""
struct WebUIOptionSpec
  config_key::Union{Nothing,String}
  field::String
  value_type::Type
  control::Symbol
  default::Any
  allowed_values::Any
  section::Symbol
  # placement scope: :adapter = format-bound, generated on the
  # Case page from options_type(adapter); :session = machine scope (the
  # output/runtime/webui prefixes), never written to a case
  # configuration file; :case = everything a run of one case may carry.
  # Visibility stays in `section` (:basic / :expert).
  scope::Symbol
  save_in_case_sidecar::Bool
end

const _WEBUI_QLIMIT_ENFORCEMENT_MODE_VALUES = (:active_set, :classic_simultaneous, :classic_one_at_a_time)

const _WEBUI_PERFORMANCE_TIMING_VALUES = WEBUI_PERFORMANCE_TIMING_VALUES

# Visibility: :basic exactly for
# the config keys that appear in at least one workshop under docs/lit or
# in configuration.yaml.example without a default; every other config-key
# spec is :expert. Request-only fields (config_key nothing) keep their own
# visibility, the criterion covers the 63 config-backed form options.
# A Vector, not a Tuple: Julia unrolls tuple iteration, and the filtered
# comprehensions below over a hundred-element tuple cost seconds of
# inference at every load
const WEBUI_OPTION_SPECS = WebUIOptionSpec[
  WebUIOptionSpec("power_flow.mode", "power_flow_mode", String, :select, "manual", ("manual", "auto"), :expert, :case, true),
  WebUIOptionSpec("power_flow.tol", "power_flow_tol", Float64, :number, "1e-8", (), :basic, :case, true),
  # The UNIT of the tolerance value above. Not a configuration key of its
  # own: it decides which key the value becomes, power_flow.tol (pu) or
  # power_flow.tol_MW (megawatt, converted with the case base at run time).
  # One value field with a unit beats two fields side by side, which is how
  # this started and read like two competing tolerances.
  WebUIOptionSpec(nothing, "power_flow_tol_unit", String, :select, "pu", ("pu", "MW"), :basic, :case, true),
  WebUIOptionSpec("power_flow.max_iter", "power_flow_max_iter", Int, :number, 80, (), :basic, :case, true),
  WebUIOptionSpec("power_flow.autodamp", "power_flow_autodamp", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.autodamp_min", "power_flow_autodamp_min", Float64, :number, 0.05, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.enabled", "power_flow_qlimits_enabled", Bool, :checkbox, true, (), :basic, :case, true),
  WebUIOptionSpec("power_flow.qlimits.enforcement_mode", "power_flow_qlimits_enforcement_mode", String, :select, "active_set", _WEBUI_QLIMIT_ENFORCEMENT_MODE_VALUES, :expert, :case, true),
  # the rest of the Q-limit block (0.20.2, PV/PQ switching studies);
  # defaults are the template values, the floats as text in scientific
  # notation like the tolerance, the bus lists as comma-separated text
  WebUIOptionSpec("power_flow.qlimits.start_iter", "power_flow_qlimits_start_iter", Int, :number, 3, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.start_mode", "power_flow_qlimits_start_mode", String, :select, "iteration_or_auto", QLIMIT_START_MODE_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.auto_q_delta_pu", "power_flow_qlimits_auto_q_delta_pu", Float64, :number, "1e-4", (), :expert, :case, true),
  # `auto` or a bound in pu: read by every mode, the classic ones included
  WebUIOptionSpec("power_flow.qlimits.final_q_accept_pu", "power_flow_qlimits_final_q_accept_pu", Union{Float64,String}, :text, "auto", (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.hysteresis_pu", "power_flow_qlimits_hysteresis_pu", Float64, :number, "1e-2", (), :expert, :case, true),
  # pass limit of the classic outer loop: read by the classic modes only
  WebUIOptionSpec("power_flow.qlimits.classic_max_passes", "power_flow_qlimits_classic_max_passes", Int, :number, 30, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.cooldown_iters", "power_flow_qlimits_cooldown_iters", Int, :number, 1, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.reenable_v_hyst_pu", "power_flow_qlimits_reenable_v_hyst_pu", Float64, :number, "1e-4", (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.trace_buses", "power_flow_qlimits_trace_buses", Vector{Int}, :text, "", (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.lock_pv_to_pq_buses", "power_flow_qlimits_lock_pv_to_pq_buses", Vector{Int}, :text, "", (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.enabled", "power_flow_qlimits_guard_enabled", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.min_q_range_pu", "power_flow_qlimits_guard_min_q_range_pu", Float64, :number, "2e-2", (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.narrow_range_mode", "power_flow_qlimits_guard_narrow_range_mode", String, :select, "lock_pq", QLIMIT_GUARD_NARROW_RANGE_MODE_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.zero_range_mode", "power_flow_qlimits_guard_zero_range_mode", String, :select, "lock_pq", QLIMIT_GUARD_ZERO_RANGE_MODE_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.violation_mode", "power_flow_qlimits_guard_violation_mode", String, :select, "lock_pq", QLIMIT_GUARD_VIOLATION_MODE_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.violation_threshold_pct", "power_flow_qlimits_guard_violation_threshold_pct", Float64, :number, "1", (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.max_switches", "power_flow_qlimits_guard_max_switches", Int, :number, 3, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.max_remaining_violations", "power_flow_qlimits_guard_max_remaining_violations", Int, :number, 0, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.accept_bounded_violations", "power_flow_qlimits_guard_accept_bounded_violations", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.freeze_after_repeated_switching", "power_flow_qlimits_guard_freeze_after_repeated_switching", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.qlimits.guard.log", "power_flow_qlimits_guard_log", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.solver", "power_flow_solver", String, :select, "rectangular", POWERFLOW_SOLVER_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.apslf.order", "power_flow_apslf_order", Int, :number, 24, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.apslf.nr_polish", "power_flow_apslf_nr_polish", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.apslf.convergence_radius", "power_flow_apslf_convergence_radius", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.apslf.precision", "power_flow_apslf_precision", String, :select, "float64", APSLF_PRECISION_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.flatstart", "power_flow_flatstart", Bool, :checkbox, false, (), :basic, :case, true),
  WebUIOptionSpec("power_flow.start_mode.ratio_profile", "power_flow_ratio_profile", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_mode.rotate_behind_pst", "power_flow_rotate_behind_pst", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.apslf_start.enabled", "power_flow_apslf_start_enabled", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.apslf_start.order", "power_flow_apslf_start_order", Int, :number, 40, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.wrong_branch_detection", "power_flow_wrong_branch_detection", String, :select, "warn", WRONG_BRANCH_DETECTION_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.start_mode.angle_mode", "power_flow_start_angle_mode", String, :select, "dc", POWERFLOW_START_ANGLE_MODE_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.start_mode.voltage_mode", "power_flow_start_voltage_mode", String, :select, "profile_blend", POWERFLOW_START_VOLTAGE_MODE_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.start_mode.dc_seed_unconditional", "power_flow_dc_seed_unconditional", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.enabled", "power_flow_start_current_iteration_enabled", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.max_iter", "power_flow_start_current_iteration_max_iter", Int, :number, 10, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.tol", "power_flow_start_current_iteration_tol", Float64, :number, "1e-3", (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.damping", "power_flow_start_current_iteration_damping", Float64, :number, 0.5, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.accept_only_if_improved", "power_flow_start_current_iteration_accept_only_if_improved", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.min_improvement_factor", "power_flow_start_current_iteration_min_improvement_factor", Float64, :number, 0.98, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.vm_min_pu", "power_flow_start_current_iteration_vm_min_pu", Float64, :number, 0.5, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.vm_max_pu", "power_flow_start_current_iteration_vm_max_pu", Float64, :number, 1.5, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.max_angle_step_deg", "power_flow_start_current_iteration_max_angle_step_deg", Float64, :number, 30.0, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.start_current_iteration.only_for_large_cases", "power_flow_start_current_iteration_only_for_large_cases", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.merit.enabled", "power_flow_merit_enabled", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.merit.armijo_c1", "power_flow_merit_armijo_c1", Float64, :number, "1e-4", (), :expert, :case, true),
  WebUIOptionSpec("power_flow.merit.fallback_max_mismatch", "power_flow_merit_fallback_max_mismatch", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.trust_region.enabled", "power_flow_trust_region_enabled", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.trust_region.initial_radius", "power_flow_trust_region_initial_radius", Float64, :number, 1.0, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.trust_region.eta_accept", "power_flow_trust_region_eta_accept", Float64, :number, 0.1, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.trust_region.step_mode", "power_flow_trust_region_step_mode", String, :select, "scaled", TRUST_REGION_STEP_MODE_VALUES, :expert, :case, true),
  # Startup option: unlike the run options around it, this one takes effect at
  # the NEXT Web UI start, so it is not stored per case.
  WebUIOptionSpec("power_flow.rescue", "power_flow_rescue", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.power_mode", "power_flow_power_mode", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.power_mode_lu", "power_flow_power_mode_lu", String, :select, String(DEFAULT_POWER_MODE_LU), POWER_MODE_LU_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.jacobian_reuse", "power_flow_jacobian_reuse", Bool, :checkbox, DEFAULT_JACOBIAN_REUSE, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.jacobian_reuse_min_reduction", "power_flow_jacobian_reuse_min_reduction", Float64, :number, DEFAULT_JACOBIAN_REUSE_MIN_REDUCTION, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.jacobian_reuse_max_steps", "power_flow_jacobian_reuse_max_steps", Int, :number, DEFAULT_JACOBIAN_REUSE_MAX_STEPS, (), :expert, :case, true),
  # auto, true, false as written in the configuration (the struct holds
  # :auto, :on, :off)
  WebUIOptionSpec("power_flow.jacobian_fixed_pattern", "power_flow_jacobian_fixed_pattern", String, :select, String(DEFAULT_JACOBIAN_FIXED_PATTERN), ("auto", "true", "false"), :expert, :case, true),
  WebUIOptionSpec("power_flow.jacobian_fixed_pattern_min_buses", "power_flow_jacobian_fixed_pattern_min_buses", Int, :number, DEFAULT_JACOBIAN_FIXED_PATTERN_MIN_BUSES, (), :expert, :case, true),
  WebUIOptionSpec("contingency.screening.mode", "contingency_screening_mode", String, :select, "off", CONTINGENCY_SCREENING_MODE_VALUES, :expert, :case, true),
  WebUIOptionSpec("contingency.screening.margin_pct", "contingency_screening_margin_pct", Float64, :number, 10.0, (), :expert, :case, true),
  WebUIOptionSpec("contingency.max_iter", "contingency_max_iter", Int, :number, 30, (), :expert, :case, true),
  WebUIOptionSpec("contingency.warm_active_set", "contingency_warm_active_set", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("contingency.warm_cold_check", "contingency_warm_cold_check", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("contingency.warm_cold_check_margin_pu", "contingency_warm_cold_check_margin_pu", Float64, :number, 0.02, (), :expert, :case, true),
  # correlated events and N-2 pairs (#355); the defaults come from the
  # configuration structs, one source
  WebUIOptionSpec("contingency.events.enabled", "contingency_events_enabled", Bool, :checkbox, ContingencyEventsConfig().enabled, (), :expert, :case, true),
  WebUIOptionSpec("contingency.events.double_circuits", "contingency_events_double_circuits", Bool, :checkbox, ContingencyEventsConfig().double_circuits, (), :expert, :case, true),
  WebUIOptionSpec("contingency.events.busbars", "contingency_events_busbars", Bool, :checkbox, ContingencyEventsConfig().busbars, (), :expert, :case, true),
  WebUIOptionSpec("contingency.events.substations", "contingency_events_substations", Bool, :checkbox, ContingencyEventsConfig().substations, (), :expert, :case, true),
  WebUIOptionSpec("contingency.events.links", "contingency_events_links", Bool, :checkbox, ContingencyEventsConfig().links, (), :expert, :case, true),
  WebUIOptionSpec("contingency.events.name_groups", "contingency_events_name_groups", Bool, :checkbox, ContingencyEventsConfig().name_groups, (), :expert, :case, true),
  WebUIOptionSpec("contingency.events.max_members", "contingency_events_max_members", Int, :number, ContingencyEventsConfig().max_members, (), :expert, :case, true),
  WebUIOptionSpec("contingency.pairs.enabled", "contingency_pairs_enabled", Bool, :checkbox, ContingencyPairsConfig().enabled, (), :expert, :case, true),
  WebUIOptionSpec("contingency.pairs.rule", "contingency_pairs_rule", String, :select, String(ContingencyPairsConfig().rule), CONTINGENCY_PAIR_RULE_VALUES, :expert, :case, true),
  WebUIOptionSpec("contingency.pairs.max_pairs", "contingency_pairs_max_pairs", Int, :number, ContingencyPairsConfig().max_pairs, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.auto_slack", "power_flow_auto_slack", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("runtime.parallel.enabled", "runtime_parallel_enabled", Bool, :checkbox, true, (), :expert, :session, true),
  WebUIOptionSpec("runtime.parallel.executor", "runtime_parallel_executor", String, :select, "auto", (:auto, :threads, :processes), :expert, :session, true),
  WebUIOptionSpec("power_flow.dc.fallback", "power_flow_dc_fallback", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.distributed_slack.enabled", "power_flow_distributed_slack_enabled", Bool, :checkbox, false, (), :basic, :case, true),
  WebUIOptionSpec("power_flow.distributed_slack.p_mode", "power_flow_distributed_slack_p_mode", String, :select, "pg_weighted", DISTRIBUTED_SLACK_P_MODE_VALUES, :basic, :case, true),
  WebUIOptionSpec("power_flow.external_grid.enabled", "power_flow_external_grid_enabled", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.external_grid.source", "power_flow_external_grid_source", String, :select, "auto", EXTERNAL_GRID_SOURCE_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.external_grid.sk_MVA", "power_flow_external_grid_sk_mva", Float64, :number, 2000.0, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.external_grid.rx", "power_flow_external_grid_rx", Float64, :number, 0.1, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.linear_solver", "power_flow_linear_solver", String, :select, "umfpack_reuse", POWERFLOW_LINEAR_SOLVER_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.compute_backend.mode", "power_flow_compute_backend_mode", String, :select, "cpu", COMPUTE_BACKEND_MODE_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.compute_backend.gpu_precision", "power_flow_compute_backend_gpu_precision", String, :select, "float64", GPU_PRECISION_VALUES, :expert, :case, true),
  WebUIOptionSpec("power_flow.compute_backend.gpu_fallback_to_cpu", "power_flow_compute_backend_gpu_fallback_to_cpu", Bool, :checkbox, true, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.compute_backend.gpu_fast_mode", "power_flow_compute_backend_gpu_fast_mode", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec("power_flow.newton_update", "power_flow_newton_update", String, :select, "polar", POWERFLOW_NEWTON_UPDATE_VALUES, :expert, :case, true),
  WebUIOptionSpec("cgmes_import.start_values", "cgmes_start_values", String, :select, "auto", CGMES_START_VALUES_VALUES, :expert, :adapter, true),
  WebUIOptionSpec("cgmes_import.require_boundary", "cgmes_require_boundary", Bool, :checkbox, true, (), :basic, :adapter, true),
  WebUIOptionSpec("cgmes_import.infer_base_voltages", "cgmes_infer_base_voltages", Bool, :checkbox, false, (), :expert, :adapter, true),
  WebUIOptionSpec("cgmes_import.read_dynamics", "cgmes_read_dynamics", Bool, :checkbox, false, (), :expert, :adapter, true),
  WebUIOptionSpec("cgmes_import.equivalent_injection_as_source", "cgmes_equivalent_injection_as_source", Bool, :checkbox, false, (), :expert, :adapter, true),
  WebUIOptionSpec("cgmes_import.hvdc_mode", "cgmes_hvdc_mode", String, :select, "injections", CGMES_HVDC_MODE_VALUES, :basic, :adapter, true),
  WebUIOptionSpec("cgmes_import.area_source", "cgmes_area_source", String, :select, "model_authority", CGMES_AREA_SOURCE_VALUES, :expert, :adapter, true),
  # PowSyBl (IIDM) import: the field names carry the config prefix so the
  # form map and the help registry read the same way as the CGMES keys
  WebUIOptionSpec("powsybl_import.hvdc_mode", "powsybl_import_hvdc_mode", String, :select, "fixed_injection", POWSYBL_HVDC_MODE_VALUES, :basic, :adapter, true),
  WebUIOptionSpec("powsybl_import.remote_regulation", "powsybl_import_remote_regulation", String, :select, "remote", POWSYBL_REMOTE_REGULATION_VALUES, :basic, :adapter, true),
  WebUIOptionSpec("powsybl_import.multi_slack", "powsybl_import_multi_slack", Bool, :checkbox, true, (), :expert, :adapter, true),
  WebUIOptionSpec("powsybl_import.slack_ids", "powsybl_import_slack_ids", String, :text, "", (), :expert, :adapter, true),
  WebUIOptionSpec("powsybl_import.base_mva", "powsybl_import_base_mva", Float64, :number, 100.0, (), :expert, :adapter, true),
  WebUIOptionSpec("matpower_import.matpower_dcline_mode", "matpower_import_dcline_mode", String, :select, "pf_injections", MATPOWER_DCLINE_MODE_VALUES, :basic, :adapter, true),
  WebUIOptionSpec("model.auto_profile", "matpower_import_auto_profile", String, :select, "off", MATPOWER_AUTO_PROFILE_VALUES, :expert, :adapter, true),
  WebUIOptionSpec("matpower_import.ratio", "matpower_import_ratio", String, :select, "normal", MATPOWER_RATIO_VALUES, :expert, :adapter, true),
  WebUIOptionSpec("matpower_import.shift_sign", "matpower_import_shift_sign", Float64, :number, 1.0, (), :expert, :adapter, true),
  WebUIOptionSpec("matpower_import.shift_unit", "matpower_import_shift_unit", String, :select, "deg", MATPOWER_SHIFT_UNIT_VALUES, :expert, :adapter, true),
  WebUIOptionSpec("model.bus_shunt_model", "matpower_import_bus_shunt_model", String, :select, "admittance", MATPOWER_BUS_SHUNT_MODEL_VALUES, :expert, :adapter, true),
  WebUIOptionSpec("matpower_import.pv_voltage_source", "matpower_import_pv_voltage_source", String, :select, "gen_vg", MATPOWER_PV_VOLTAGE_SOURCE_VALUES, :expert, :adapter, true),
  WebUIOptionSpec("matpower_import.compare_voltage_reference", "matpower_import_compare_voltage_reference", String, :select, "imported_setpoint", MATPOWER_COMPARE_VOLTAGE_REFERENCE_VALUES, :expert, :adapter, true),
  WebUIOptionSpec("matpower_import.apply_bus_names", "matpower_import_apply_bus_names", Bool, :checkbox, false, (), :expert, :adapter, true),
  WebUIOptionSpec("model.tap_changer_model", "transformer_tap_changer_model", String, :select, "ideal", TRANSFORMER_TAP_CHANGER_MODEL_VALUES, :basic, :adapter, true),
  # the system frequency, for every case format (Case page, own section);
  # the configuration takes any positive value, the form offers 50 and 60.
  # :expert by the visibility rule above (no workshop sets it, the template
  # carries its default); its own section renders it either way
  WebUIOptionSpec("model.nominal_frequency_hz", "model_nominal_frequency_hz", Float64, :select, 50.0, (50.0, 60.0), :expert, :case, true),
  WebUIOptionSpec("matpower_export.write_solution", "matpower_export_write_solution", Bool, :checkbox, true, (), :expert, :adapter, true),
  WebUIOptionSpec("output.logfile_results", "output_logfile_results", String, :select, "compact", OUTPUT_LOGFILE_RESULTS_VALUES, :expert, :session, true),
  # state-estimation run options and measurement-generator options: request
  # keys (not config overrides), persisted in the form block of the case
  # configuration file so a case reload restores what the user set on the
  # SE page.
  #
  # These defaults MUST match `state_estimation` in the configuration: they
  # are what a form shows before the user touches anything, and a value that
  # differs here silently outranks the configured one. That is exactly how a
  # 25000-bus run kept estimating with k_suppress 6.0 while the
  # configuration said 4.0. A test walks this list
  # against StateEstimationConfig.
  # issue #377: these six carry a REAL config_key, so webui_form_state's
  # generic config resolution (_webui_config_field_values /
  # _webui_case_config_field_values) seeds them from configuration.yaml and
  # the case sidecar instead of only ever showing the literal default below;
  # _webui_se_form_state merges that resolution into gen_values as its base
  # layer. The rest (se_tol, se_max_iter, se_robust_k1/k2,
  # se_suppression_sigma, se_update_shunts) stay config_key = nothing:
  # issue #377 does not ask for them, and widening the case-scope surface
  # beyond what was asked is its own review. "estimate taps" is the switch
  # state_estimation.tap_estimation.enabled (0.60.0), its fallback the key
  # next to it.
  WebUIOptionSpec("state_estimation.flatstart", "se_flatstart", Bool, :checkbox, true, (), :basic, :case, true),
  # the SE flat start turned behind phase shifters (0.60.0), a config key
  # like flatstart, so it rides in config_overrides
  WebUIOptionSpec("state_estimation.start_mode.rotate_behind_pst", "se_rotate_behind_pst", Bool, :checkbox, false, (), :expert, :case, true),
  WebUIOptionSpec(nothing, "se_tol", Float64, :number, 1.0e-6, (), :basic, :case, true),
  # the finite-difference step of the SE Jacobian, a request key like se_tol
  # (state_estimation.jac_eps); it is also the floor of tol, so a tighter tol
  # needs a smaller step
  WebUIOptionSpec(nothing, "se_jac_eps", Float64, :number, 1.0e-6, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "se_max_iter", Int, :number, 50, (), :basic, :case, true),
  WebUIOptionSpec("state_estimation.robust_mode", "se_robust_mode", String, :select, "off", ("off", "staged", "replacement"), :basic, :case, true),
  WebUIOptionSpec("state_estimation.k_eliminate", "se_k_eliminate", Float64, :number, 3.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "se_robust_k1", Float64, :number, 3.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "se_robust_k2", Float64, :number, 6.0, (), :basic, :case, true),
  WebUIOptionSpec("state_estimation.k_suppress", "se_k_suppress", Float64, :number, 4.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "se_suppression_sigma", Float64, :number, 2000.0, (), :basic, :case, true),
  WebUIOptionSpec("state_estimation.max_eliminations", "se_max_eliminations", Int, :number, 5, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "se_update_shunts", Bool, :checkbox, true, (), :basic, :case, true),
  WebUIOptionSpec("state_estimation.tap_estimation.enabled", "se_tap_estimation", Bool, :checkbox, true, (), :basic, :case, true),
  WebUIOptionSpec("state_estimation.tap_estimation.fallback", "se_tap_fallback", Bool, :checkbox, true, (), :expert, :case, true),
  # the impedance rule of the released regulators; a config key (case
  # scope), so it rides in config_overrides like the other config fields
  WebUIOptionSpec("state_estimation.tap_estimation.impedance_correction", "se_tap_impedance_correction", String, :select, "auto", ("auto", "off"), :expert, :case, true),
  WebUIOptionSpec("state_estimation.report_residual_correlation", "se_report_correlation", Bool, :checkbox, true, (), :basic, :case, true),
  # the sigma of a zero-injection row under zero_injection = on, case
  # scope like the switch; rides in config_overrides like the other
  # config fields
  WebUIOptionSpec("state_estimation.zero_injection_sigma_mva", "se_zero_injection_sigma_mva", Float64, :number, ZERO_INJECTION_SIGMA, (), :expert, :case, true),
  # what a run does with a set that is not observable (1.1.0): stop with
  # the observable islands named (default), estimate them one by one, or
  # close the gaps with scheduled values first; a config key, so it rides
  # in config_overrides and the repeat buttons of the result page set it
  WebUIOptionSpec("state_estimation.observability.on_unobservable", "se_on_unobservable", String, :select, "abort", ("abort", "observable_islands", "scheduled"), :expert, :case, true),
  # default ON: a noise-free set puts J near 0 instead of near dof, which
  # reads like a broken statistic (the low-band note explains it, but the
  # recommended demo profile is noisy)
  WebUIOptionSpec(nothing, "noise", Bool, :checkbox, true, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gross_error_k", Float64, :number, 0.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gross_error_count", Int, :number, 1, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "tap_error_steps", Float64, :number, 0.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "tap_error_count", Int, :number, 1, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "sigma_u_pct", Float64, :number, 0.5, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "include_currents", Bool, :checkbox, false, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "sigma_i_pct", Float64, :number, 1.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "sigma_ia_deg", Float64, :number, 0.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "sigma_p_pct", Float64, :number, 1.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "sigma_q_pct", Float64, :number, 1.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_truth_source", String, :select, "fresh_solve", ("fresh_solve", "from_run"), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_flow_ends", String, :select, "both", ("both", "one_balance_aware"), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_passive_sigma", Float64, :number, 0.05, (), :basic, :case, true),
  # the generator checkbox IS the zero-injection switch of the case: it is
  # seeded from state_estimation.zero_injection, and a generation writes it
  # into the case configuration, so the SE runs of the case (measurement
  # CSV, case file, measurement table) follow the same setting
  WebUIOptionSpec("state_estimation.zero_injection", "gen_passive_as_zi", Bool, :checkbox, true, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_seed", Int, :number, 42, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_critical_count", Int, :number, 0, (), :basic, :case, true),
  # display resolution of the generated values (U kV, P MW, Q Mvar, I A,
  # angles deg); 0.0 is no rounding, the set stays as without the option
  WebUIOptionSpec(nothing, "gen_resolution_u_kv", Float64, :number, 0.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_resolution_p_mw", Float64, :number, 0.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_resolution_q_mvar", Float64, :number, 0.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_resolution_i_a", Float64, :number, 0.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "gen_resolution_angle_deg", Float64, :number, 0.0, (), :basic, :case, true),
  WebUIOptionSpec(nothing, "performance_timing", String, :select, "compact", _WEBUI_PERFORMANCE_TIMING_VALUES, :basic, :case, true),
  WebUIOptionSpec(nothing, "detailed_result_csv", Bool, :checkbox, true, (), :basic, :case, true),
  # the ONE CSV setting (issue #386): a machine-scope configuration key like
  # the other output keys, saved to the configuration file, posted as a run
  # override like every other configuration field; a run type that does not
  # render the field (state estimation) reads the same configured value
  WebUIOptionSpec("output.csv_format", "detailed_result_csv_format", String, :select, "auto", ("auto", "technical", "excel_de", "excel_us"), :basic, :session, false),
  WebUIOptionSpec(nothing, "export_cgmes", Bool, :checkbox, false, (), :basic, :case, true),
]

const _WEBUI_OPTION_BY_FIELD = Dict{String,WebUIOptionSpec}(spec.field => spec for spec in WEBUI_OPTION_SPECS)
const _WEBUI_FORM_CONFIG_FIELDS = Tuple{String,String,Type}[(spec.config_key, spec.field, spec.value_type) for spec in WEBUI_OPTION_SPECS if spec.config_key !== nothing]
const _WEBUI_CASE_PROFILE_EXTRA_FIELDS = String[spec.field for spec in WEBUI_OPTION_SPECS if spec.config_key === nothing && spec.save_in_case_sidecar]
const _WEBUI_CASE_PROFILE_FIELDS = String[spec.field for spec in WEBUI_OPTION_SPECS if spec.save_in_case_sidecar]
const _WEBUI_CASE_PROFILE_FIELD_TYPES = Dict{String,Type}(
  spec.field => spec.value_type for spec in WEBUI_OPTION_SPECS if spec.save_in_case_sidecar
)

const _WEBUI_CASE_PROFILE_SELECT_VALUES = Dict{String,Set{String}}(
  spec.field => Set(string.(collect(spec.allowed_values))) for spec in WEBUI_OPTION_SPECS if spec.control == :select
)

# hygiene assert: the scope column must stay consistent with the
# central case-scope predicate. Every :session key is machine scope, and no
# case-config key may claim :session; a machine-scope key MAY sit in
# :adapter when its placement is format-bound (matpower_export.*: the
# checkbox lives on the Case page, the save drops it from case files
# through the same predicate).
for _spec in WEBUI_OPTION_SPECS
  _spec.config_key === nothing && continue
  is_case_key = scf_is_case_config_key(String(_spec.config_key))
  _spec.scope == :session && @assert !is_case_key "case-config key $(_spec.config_key) must not be :session scope"
  is_case_key && @assert _spec.scope != :session "machine-scope column mismatch for $(_spec.config_key)"
  !is_case_key && @assert _spec.scope in (:session, :adapter) "machine-scope key $(_spec.config_key) must be :session or :adapter"
end

_webui_option_spec(field::AbstractString)::WebUIOptionSpec = _WEBUI_OPTION_BY_FIELD[String(field)]
_webui_option_default(field::AbstractString) = _webui_option_spec(field).default
_webui_option_allowed_values(field::AbstractString) = _webui_option_spec(field).allowed_values
