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

# file: src/webui/docs.jl
# purpose: Web UI help registry: the hover hint and the documentation link
#          of every form control. The Web UI carries no documentation of
#          its own (by design): the hint is the
#          operating text, the `doc` target opens the published
#          documentation in a new tab. Every `doc` anchor is a Documenter
#          `@id` label in docs/src, checked by tools/check_webui_doc_links.jl
#          in the docs gate.

# Registry of help topics. `hint` is plain text, at most 160 characters,
# English, no backticks; `doc` is "<page>/#<anchor>" relative to the
# documentation base URL, or "" for a control with nothing technical behind it.
const WEBUI_HELP_TOPICS = Dict(
  # state-estimation page (0.10.0): estimator options come from the config
  # table (one row per key), workflow topics from state_estimation.md
  "webui.se_measurement_file" => (label = "Measurement set", hint = "Measurement set the estimation runs on. Only sets of the selected case are listed (by the # case: line, else by file name), each with its case.", doc = "state_estimation_measurements/#se-measurement-files"),
  "webui.se_noise_seed" => (label = "Noise seed", hint = "Seed of the noise draw. The same seed reproduces the same noisy set, a different seed draws a fresh realization.", doc = "state_estimation_measurements/#se-case-file-measurements"),
  "state_estimation.flatstart" => (label = "SE flat start", hint = "Start the estimator from a flat voltage profile instead of the model's current state. Uncheck when a trusted start state exists.", doc = "state_estimation_configuration/#se-config"),
  "state_estimation.start_mode.rotate_behind_pst" => (label = "SE flat start turned behind phase shifters", hint = "SE flat start: a bus reached only across phase shifters starts at their shift sum, as in the power flow flat start. Off (default): every angle at 0.", doc = "state_estimation_configuration/#se-config"),
  "state_estimation.tol" => (label = "SE convergence tolerance", hint = "WLS convergence tolerance on the state step. The default 1e-6 is the noise floor of the finite-difference Jacobian; a tighter value is raised with a log line.", doc = "state_estimation_configuration/#se-config"),
  "state_estimation.jac_eps" => (label = "SE finite-difference step", hint = "Step of the finite-difference Jacobian. It is also the floor of tol: for a tighter tol set a smaller step, for example 1e-8 for tol 1e-8.", doc = "state_estimation_configuration/#se-config"),
  "state_estimation.max_iter" => (label = "SE maximum iterations", hint = "Iteration cap of the estimator, the same limit the service and the configuration use. A solve with released transformer taps can need close to 40 iterations.", doc = "state_estimation_configuration/#se-config"),
  "state_estimation.robust" => (label = "Robust R modification", hint = "Deprecated alias for the down-weighting mode staged, read only while that mode is off. Set the down-weighting mode instead, never both.", doc = "state_estimation/#se-bad-data"),
  "state_estimation.robust_mode" => (label = "Down-weighting (off / staged / replacement)", hint = "Treatment of a large residual: off is plain WLS, staged down-weights the row gradually between two knees, replacement gives it a fixed large sigma.", doc = "state_estimation/#se-bad-data"),
  "state_estimation.k_eliminate" => (label = "Elimination limit (normalized residual)", hint = "Normalized residual from which a measurement is removed from the estimate, not just down-weighted. Applies while the band test is high, within the budget.", doc = "state_estimation/#se-bad-data"),
  "state_estimation.suppression" => (label = "Down-weight limit and replacement sigma", hint = "Replacement mode: from this normalized residual a row is solved with the replacement sigma and loses its influence, but is not removed. Sigma in the row's unit.", doc = "state_estimation/#se-bad-data"),
  "webui.se_generator_truth" => (label = "Generator: truth state", hint = "Where the truth state comes from: fresh solve solves the case now, from run adopts the solved voltages of a successful run of this case without re-solving.", doc = "state_estimation_measurements/#se-generator-v2"),
  "webui.se_generator_flow_ends" => (label = "Generator: flows per branch", hint = "Flows per branch: both ends writes P and Q at from and to; one end keeps one flow group per branch, preferring the end whose bus has injection telemetry.", doc = "state_estimation_measurements/#se-generator-v2"),
  "state_estimation.sigma_by_voltage_level" => (label = "Measurement sigma by voltage level", hint = "Sigma per level in MW, MVAr, A and kV for rows without their own sigma; an empty cell keeps the default. Saved into the case configuration.", doc = "state_estimation_configuration/#se-sigma-by-level"),
  "webui.se_generator_passive" => (label = "Generator: passive nodes", hint = "Sigma of generated passive-bus rows. Box off: balance rows Pinj = Qinj = 0 at this sigma; on: zero-injection rows at max(this, zero_injection_sigma_mva).", doc = "state_estimation_measurements/#se-generator-v2"),
  "state_estimation.zero_injection" => (label = "Zero injection", hint = "on: passive buses get zero-injection rows weighted by zero_injection_sigma_mva; constraint: same balances as equality constraints; off: no zero-injection rows.", doc = "state_estimation/#se_zero_injection"),
  "state_estimation.update_shunts" => (label = "Write estimated shunts back", hint = "Write the estimated shunt susceptances back into the model after a converged run. Off keeps the model data authoritative.", doc = "state_estimation_configuration/#se-config"),
  "state_estimation.report_residual_correlation" => (label = "Residual-correlation (K-matrix) report", hint = "Add residual-correlation columns to the bad-data report: rows correlated above 0.707 form a group where a gross error cannot be told apart. Reporting only.", doc = "state_estimation/#se-k-report"),
  "webui.se_max_eliminations" => (label = "Sequential elimination budget", hint = "Upper bound of the sequential bad-data elimination: the worst localizable row is removed and the estimation rerun, up to this many times. 0 disables it.", doc = "state_estimation/#se-max-eliminations"),
  "webui.se_generator_noise" => (label = "Generator: seeded noise", hint = "Add seeded Gaussian noise at the sigmas below. Without noise the measurements match the model exactly and J lands near 0 instead of near dof.", doc = "state_estimation_measurements/#se-generator-noise"),
  "webui.se_generator_gross_error" => (label = "Generator: bad data (k·sigma)", hint = "Corrupt seed-randomly drawn measurements by k times their sigma. 0 is off; 10 gives clearly detectable bad data for the elimination and robust workflow.", doc = "state_estimation_measurements/#se-generator-gross-error"),
  "webui.se_generator_tap_error" => (label = "Generator: tap deviation", hint = "Generate from a state whose seed-selected transformers run this many mechanical tap steps off the model position; 0 is off. Needs truth state fresh solve.", doc = "state_estimation_measurements/#se-generator-tap-error"),
  "webui.power_flow_mode" => (label = "Auto mode", hint = "Pick start-value, step-control and Q-limit strategy from the network, retrying with stronger strategies on non-convergence. Explicit options below always win.", doc = "powerflow_configuration/#pf-solver-core"),
  "webui.se_generator_gross_count" => (label = "Generator: bad data rows", hint = "How many measurement rows get the gross error; the seed decides which rows. Used only when bad data k is above 0.", doc = "state_estimation_measurements/#se-generator-gross-error"),
  "webui.se_generator_tap_count" => (label = "Generator: tap deviation transformers", hint = "At most this many transformers get the tap deviation; the seed picks them among transformers the tap estimation can absorb. Unused when the deviation is 0.", doc = "state_estimation_measurements/#se-generator-tap-error"),
  "state_estimation.tap_estimation.impedance_correction" => (label = "Tap impedance per step", hint = "Tap tables and curves always follow the step. auto adds the analytic correction of typed models under tap_changer_model impedance_correction, off does not.", doc = "state_estimation_extensions/#se-tap-estimation"),
  "state_estimation.zero_injection_sigma_mva" => (label = "Zero-injection sigma", hint = "Sigma of one zero-injection row in MVA (MW, Mvar) when the rows are weighted (zero_injection on). Smaller binds the balance harder and worsens the conditioning.", doc = "state_estimation/#se_zero_injection"),
  # observability gaps (1.1.0): both point to the section of
  # observability.md that explains the three modes and the placement
  "state_estimation.observability.on_unobservable" => (label = "On gaps", hint = "Set not observable: abort names the observable islands, observable_islands estimates them one by one, scheduled first adds scheduled values.", doc = "observability/#se_observability_gaps"),
  "webui.se_timestamp" => (label = "Timestamp", hint = "Set of a table with several timestamps that the run estimates. The earlier timestamps are the history for the last valid value.", doc = "state_estimation_measurement_table/#se_table_service"),
  "webui.se_placement" => (label = "Measurement placement", hint = "Suggests meter places step by step (injection, flow or PMU) until the set is observable or no row is critical. Places only, no readings.", doc = "observability/#se_observability_gaps"),
  "webui.se_tap_estimation" => (label = "Estimate transformer taps", hint = "On: each observable tap changer not excluded is estimated and fixed to a step. Off: each keeps its transferred step.", doc = "state_estimation/#se-tap-fallback"),
  "state_estimation.tap_estimation.fallback" => (label = "Tap fallback", hint = "Without convergence, or a worse fit than the transferred steps (worse_fit), a run without tap estimation is the result. Off: the first run is shown as it is.", doc = "state_estimation/#se-tap-fallback"),
  "state_estimation.tap_estimation.exclude" => (label = "Tap estimation per transformer", hint = "Unchecked transformers keep their transferred step (reason excluded). Machine transformers are unchecked by default; their step is calculated if Q is measured.", doc = "state_estimation/#se-tap-exclude"),
  "state_estimation.tap_estimation.include_machine_transformers" => (label = "Estimate machine transformers", hint = "Off (default): not estimated; the step is calculated after the run when Q is measured on every bus of the machine node, else it stays. On: estimated.", doc = "state_estimation/#se-tap-exclude"),
  "webui.se_generator_sigmas" => (label = "Generator: measurement sigmas (U, I, P, Q)", hint = "Measurement accuracy per quantity in percent of the measured value, like a transducer class; written into the sigma column of every row and used for the noise.", doc = "state_estimation_measurements/#se-generator-sigmas"),
  "webui.se_generator_resolution" => (label = "Generator: measurement resolution (U, P, Q, I, angle)", hint = "Round generated values after noise to the step an online system delivers (U kV, P MW, Q Mvar, I A, angle deg); 0 is off. The sigma stays.", doc = "state_estimation_measurements/#se-generator-resolution"),
  "webui.casefile" => (label = "MATPOWER case file", hint = "Choose a case from the list, or type a bare case name or a local path and press Enter to download or copy it into the case directory.", doc = "webui_reference/#webui-form-options"),
  "webui.config_file" => (label = "Configuration template file", hint = "Configuration YAML the run starts from. Form values become per-run overrides on top of it; the file itself stays unchanged.", doc = "webui_reference/#webui-form-options"),
  "webui.import_case_files" => (label = "Import case files", hint = "Copy MATPOWER, DTF, CGMES (ZIP or profile XML), SCF/PGM JSON or PowSyBl IIDM files into the case directory. Nothing is run; no existing file is overwritten.", doc = "webui_reference/#webui-import-case-files"),
  # the case-export controls: what the two files contain and what a plain PGM
  # export deliberately leaves out
  "webui.scf_export" => (label = "Case export (SCF / plain PGM)", hint = "Write the selected case into the case directory as an SCF file (.scf.json) or as a plain power-grid-model dataset (.pgm.json) without the sparlectra block.", doc = "scf/#scf-writing"),
  "webui.case_format" => (label = "Case input format", hint = "Auto tells MATPOWER, CGMES, SCF/PGM JSON, PowSyBl and DTF apart from the file content. Pick a format only when the file does not say what it is.", doc = "webui_reference/#webui-form-options"),
  "webui.for002_reference_file" => (label = "Optional FOR002 reference file", hint = "Optional FOR002 file for the legacy reference comparison of a DTF run: absolute path, path in the case cache, or an offered candidate. Not a primary case.", doc = "webui_reference/#webui-form-options"),
  "webui.dtf_outage_selection" => (label = "Selected DTF outage labels/indices", hint = "One outage label or index of the DTF case, used with the run mode selected. The result page shows a compact outage summary; the rows stay in the artifacts.", doc = "webui_reference/#webui-form-options"),
  "webui.config_maintenance" => (label = "Configuration maintenance", hint = "Check compares the YAML with the template and previews the refresh without writing; Refresh adds missing keys after a backup; the Editor edits the file.", doc = "webui_reference/#webui-configuration"),
  "webui.ignore_webui_settings" => (label = "Ignore Web UI settings and use configuration defaults", hint = "Run with the configuration file's values only: the form values and the saved case settings are ignored for this run.", doc = "webui_reference/#webui-configuration"),
  "power_flow.tol" => (label = "PowerFlow tolerance", hint = "Convergence bound for the largest single bus mismatch, active and reactive alike. 1e-8 pu equals 1 W at a 100 MVA base.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.tol_MW" => (label = "PowerFlow tolerance in MW", hint = "Unit of the tolerance value. MW states the bound physically, converted with the case base at run time (1 MW at 100 MVA is 1e-2 pu); pu is the classic form.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.max_iter" => (label = "Maximum iterations", hint = "Iteration cap of the Newton-Raphson solve; a run that reaches it ends as non-converged. Very low values cut off hard cases.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.autodamp" => (label = "Autodamping enabled", hint = "Adaptive damping of the Newton step. Helps difficult convergence at a small overhead; switch it off only for strict algorithm comparisons.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.autodamp_min" => (label = "Autodamping minimum", hint = "Minimum damping factor while autodamping is active. Lower values stabilize hard cases but can increase the iteration count.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.qlimits.enabled" => (label = "Q-limit handling enabled", hint = "Master switch for generator Q-limit enforcement (PV to PQ switching). Off gives an unconstrained power flow; on can add switching iterations.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.enforcement_mode" => (label = "Q-limit enforcement mode", hint = "Selects active-set or classical Q-limit switching; the classical modes may need repeated solves. off disables the handling like the checkbox above.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.final_q_accept_pu" => (label = "Final check bound (pu)", hint = "Bound of the final Q-limit check every mode ends with, the classic ones too: an overshoot up to it is accepted with a warning. auto: twice the hysteresis.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.classic_max_passes" => (label = "Classic outer-loop passes", hint = "Classic modes only: solves after the base solve, one per Q-limit update. Violations after the last one stop the loop (max_outer_iterations, not converged).", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.start_iter" => (label = "First switching iteration", hint = "Newton iteration from which PV to PQ switching may run. Later values let the solve settle first; the classic modes switch between solves and ignore it.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.start_mode" => (label = "Switching start rule", hint = "iteration starts at the first switching iteration, auto once the Q change falls below the auto threshold, iteration_or_auto at whichever comes first.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.auto_q_delta_pu" => (label = "Auto start threshold (pu)", hint = "Reactive-power change per iteration below which the auto start rule lets switching begin. Used by the start rules auto and iteration_or_auto.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.hysteresis_pu" => (label = "Q hysteresis (pu)", hint = "Q overshoot before a switch; lock_pq (default) switches at violation_threshold_pct percent of the bus Q band, at most this value. Also the final-check margin.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.cooldown_iters" => (label = "Cooldown iterations", hint = "Iterations a bus waits after a switch before it may switch again. Reduces back-and-forth on machines close to a limit.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.reenable_v_hyst_pu" => (label = "Release voltage margin (pu)", hint = "Voltage margin for releasing a clamped machine back to PV: at Qmax when Vm exceeds Vset by it, at Qmin when Vm falls below Vset by it.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.trace_buses" => (label = "Traced buses", hint = "Comma-separated bus numbers of the case file whose switching events are written in detail to the Q-limit trace. Empty traces nothing.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.lock_pv_to_pq_buses" => (label = "Buses locked to PQ", hint = "Comma-separated buses run as PQ from the start: case bus numbers for a MATPOWER file, otherwise internal positions (1 = first bus of the network).", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.enabled" => (label = "Narrow-range guard enabled", hint = "Before the solve, run machines with a narrow or zero Q range as PQ (the range rules below). The switch cap, freezing and violation rule act without it.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.min_q_range_pu" => (label = "Narrow Q range (pu)", hint = "A machine whose Q range (Qmax minus Qmin) lies below this counts as narrow and follows the narrow-range rule. Needs the guard.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.narrow_range_mode" => (label = "Narrow-range rule", hint = "lock_pq: PV inside the band, clamped at a reached limit, released only on a converged iterate; prefer_pq: PQ at the band middle from the start.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.zero_range_mode" => (label = "Zero-range rule", hint = "A machine with Qmin equal to Qmax cannot hold a voltage; lock_pq runs it as PQ at that Q from the start. The only rule offered.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.violation_mode" => (label = "Violation rule", hint = "lock_pq switches a machine once Q exceeds its limit by the violation threshold; delayed_switch waits until Q exceeds the limit by the hysteresis.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.violation_threshold_pct" => (label = "Violation threshold (% of Q band)", hint = "Q overshoot beyond the limit, in percent of the Q band Qmax - Qmin, from which lock_pq switches a machine to PQ. Unused under delayed_switch.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.max_switches" => (label = "Maximum switches per bus", hint = "Switches of one bus after which it counts as oscillating. With freezing on, a converged run that reaches it ends as max_switching_exceeded.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.max_remaining_violations" => (label = "Accepted remaining violations", hint = "How many PV buses may still violate a Q limit at the end when bounded violations are accepted. 0 accepts none.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.accept_bounded_violations" => (label = "Accept bounded violations", hint = "Accept a converged run with up to the allowed number of remaining Q-limit violations instead of rejecting it.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.freeze_after_repeated_switching" => (label = "Freeze after repeated switching", hint = "Freeze a bus that reached the maximum switch count in its current type. The run then ends as max_switching_exceeded unless the Q check passes.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.qlimits.guard.log" => (label = "Guard log line", hint = "Print how many narrow-range machines the guard runs as PQ from the start or keeps PV inside their band; appears with verbose console output.", doc = "powerflow_configuration/#pf-qlimits"),
  "power_flow.solver" => (label = "Solver", hint = "Selects the executing solver: AC Newton-Raphson, the APSLF power series (needs AnalyticLoadFlow.jl), or a DC linear model without voltages and reactive results.", doc = "powerflow_configuration/#pf-solver-selection"),
  "power_flow.linear_solver" => (label = "Linear solver backend", hint = "Sparse backend of the Newton step. umfpack_reuse keeps the symbolic analysis across iterations, faster on large cases; umfpack analyzes every iteration anew.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.compute_backend.mode" => (label = "Compute backend", hint = "Where the Newton system is solved: CPU (UMFPACK), GPU (NVIDIA cuDSS, needs CUDA and CUDSS loaded) or Auto (GPU only where measured faster).", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.compute_backend.gpu_precision" => (label = "GPU precision", hint = "float64, or float32_mixed: Jacobian factorized in Float32 on the GPU, mismatch in Float64, same tolerance.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.compute_backend.gpu_fallback_to_cpu" => (label = "Fall back to CPU", hint = "Without a usable GPU or on a GPU error the run continues on the CPU and names the reason; off makes it an error.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.compute_backend.gpu_fast_mode" => (label = "GPU fast mode", hint = "cuDSS without its deterministic mode: faster, but the last bits vary from run to run and a bus at its Q limit can end on either side.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.newton_update" => (label = "Newton update", hint = "How a Newton step is applied: polar (default) as magnitude and angle, MATPOWER's update, safer on flat starts; rectangular adds it to the complex voltage.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.apslf.order" => (label = "APSLF highest coefficient (order)", hint = "Highest power-series coefficient computed by the APSLF solver. Higher orders help stressed cases but increase the solve cost.", doc = "powerflow_configuration/#pf-solver-selection"),
  "power_flow.apslf.nr_polish" => (label = "APSLF NR polish", hint = "Run a Newton-Raphson polishing step on the APSLF series result. Default off: the series alone is a load-flow solution.", doc = "powerflow_configuration/#pf-solver-selection"),
  "power_flow.apslf.convergence_radius" => (label = "APSLF convergence radius", hint = "Evaluate the APSLF convergence radius, the distance of the nearest Padé pole to the evaluation point. Costs about as much as the solve; shown with the result.", doc = "powerflow_configuration/#pf-solver-selection"),
  "power_flow.apslf.precision" => (label = "APSLF precision", hint = "Arithmetic of the series: float64 or double_double. double_double helps where float64 stops at its precision limit; without NR polish it needs order 48 or 56.", doc = "powerflow_configuration/#pf-solver-selection"),
  "power_flow.flatstart" => (label = "Flat start", hint = "Slack angle everywhere, PQ buses at the mean setpoint of their island, stored voltages ignored, no projection or DC start.", doc = "webui_reference/#webui-flat-start"),
  "power_flow.start_mode.rotate_behind_pst" => (label = "Flat start turned behind phase shifters", hint = "Flat start: a bus reached only across phase shifters starts at the slack angle plus their shifts; a bus a path without shifter reaches keeps the slack angle.", doc = "powerflow_configuration/#pf-start-mode"),
  "power_flow.start_mode.ratio_profile" => (label = "Ratio profile as a start candidate", hint = "PQ buses scaled by the transformer ratios as a start candidate. Off under a flat start; otherwise used only by the rescue alternate start and the auto mode.", doc = "powerflow_configuration/#pf-start-mode"),
  "power_flow.apslf_start.enabled" => (label = "Use APSLF start values", hint = "APSLF solver as a guarded start-value generator ahead of Newton-Raphson: the candidate is kept only if it improves the mismatch. Not with solver APSLF.", doc = "powerflow_configuration/#pf-apslf-start"),
  "power_flow.apslf_start.order" => (label = "APSLF start highest coefficient (order)", hint = "Highest series coefficient of the APSLF start-value generator; higher orders cost more before the candidate is judged. No effect unless the generator is on.", doc = "powerflow_configuration/#pf-apslf-start"),
  "power_flow.wrong_branch_detection" => (label = "Wrong-branch detection", hint = "Plausibility check of the converged solution on the highest voltage level: warn reports a suspicious result, fail treats it as non-converged, off skips it.", doc = "configuration/#config-wrong-branch"),
  "power_flow.start_mode.angle_mode" => (label = "Start angle mode", hint = "Source of the start angles: classic zero angles, a DC pre-pass (default), or the imported angles. Ignored while the flat start is on.", doc = "powerflow_configuration/#pf-start-mode"),
  "power_flow.start_mode.voltage_mode" => (label = "Start voltage mode", hint = "Source of the start voltage magnitudes: classic flat, generator or bus setpoints, or a blend of the imported profile. Ignored while the flat start is on.", doc = "powerflow_configuration/#pf-start-mode"),
  "power_flow.start_mode.dc_seed_unconditional" => (label = "DC start values", hint = "Always run a full DC power flow first and seed the Newton-Raphson start angles from it, bypassing the start angle mode and its quality gate.", doc = "powerflow_configuration/#pf-start-mode"),
  "power_flow.start_current_iteration.enabled" => (label = "Enable current-iteration pre-solve", hint = "Guarded current-iteration pre-solve improving the start profile before Newton-Raphson; the result is kept only if it passes the guards and lowers the mismatch.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.max_iter" => (label = "Current-iteration max iterations", hint = "Maximum number of pre-solve steps before Newton-Raphson starts. Keep it small; raise it only when the mismatch keeps improving but the pre-solve stops early.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.tol" => (label = "Current-iteration tolerance", hint = "Stopping tolerance of the pre-solve, not the final Newton-Raphson tolerance. A loose value is enough; the goal is a better start, not a solved power flow.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.damping" => (label = "Current-iteration damping", hint = "Damping factor of the pre-solve voltage update; 1.0 applies the full update. Lower it if the candidate is rejected by the voltage or angle guards.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.accept_only_if_improved" => (label = "Accept only if improved", hint = "Accept the pre-solve candidate only when it improves the mismatch; otherwise the original start values are restored. Keep it on outside expert experiments.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.min_improvement_factor" => (label = "Minimum improvement factor", hint = "Required improvement ratio of the candidate mismatch; 0.98 means at least about 2 percent better. Smaller values demand a stronger improvement.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.vm_min_pu" => (label = "Minimum voltage guard [pu]", hint = "Lower voltage guard: a candidate with any bus voltage below it is rejected and the original start values are restored.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.vm_max_pu" => (label = "Maximum voltage guard [pu]", hint = "Upper voltage guard: a candidate with any bus voltage above it is rejected and the original start values are restored.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.max_angle_step_deg" => (label = "Maximum angle-step guard [deg]", hint = "Largest allowed angle change of one pre-solve update; a larger jump rejects the candidate. Lower it for a more conservative pre-solve.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.start_current_iteration.only_for_large_cases" => (label = "Only for large cases", hint = "Run the pre-solve only for cases classified as large. Small cases keep their normal start values.", doc = "powerflow_configuration/#pf-current-iteration-start"),
  "power_flow.distributed_slack.enabled" => (label = "Distributed active-power slack enabled", hint = "Spread the active-power imbalance over participating generators instead of the single slack bus. Off is bit-identical to the classical single-slack solver.", doc = "powerflow_configuration/#pf-distributed-slack"),
  "power_flow.distributed_slack.p_mode" => (label = "Distributed-slack weight mode", hint = "Weight source of the participation factors: scheduled Pg, maximum P, remaining headroom, the imported factors, or an explicit weights table from the YAML.", doc = "powerflow_configuration/#pf-distributed-slack"),
  "power_flow.external_grid.enabled" => (label = "External grid source enabled", hint = "Model the slack as a non-ideal source behind a feeder impedance, so its voltage droops under load. Off keeps the ideal slack; not with the distributed slack.", doc = "powerflow_configuration/#pf-external-grid"),
  "power_flow.external_grid.source" => (label = "External grid Sk''/R-X source", hint = "Where Sk'' and R/X come from: auto prefers values the case declares on the slack bus, else the numbers below; config always uses the numbers below.", doc = "powerflow_configuration/#pf-external-grid"),
  "power_flow.external_grid.sk_MVA" => (label = "External grid short-circuit power Sk'' [MVA]", hint = "Initial symmetrical short-circuit power of the feeder in MVA. It sets the series impedance of the external grid source (z = baseMVA/Sk'').", doc = "powerflow_configuration/#pf-external-grid"),
  "power_flow.external_grid.rx" => (label = "External grid R/X ratio", hint = "R/X ratio of the feeder impedance of the external grid source.", doc = "powerflow_configuration/#pf-external-grid"),
  "power_flow.merit.enabled" => (label = "Enable Armijo merit-function line search", hint = "Armijo merit-function line search for step acceptance on difficult flat-start cases. Requires autodamping; adds one residual-norm evaluation per trial.", doc = "powerflow_configuration/#pf-merit"),
  "power_flow.merit.armijo_c1" => (label = "Armijo sufficient-decrease constant", hint = "Sufficient-decrease constant of the Armijo condition. Larger values reject more trial steps and increase the backtracking.", doc = "powerflow_configuration/#pf-merit"),
  "power_flow.merit.fallback_max_mismatch" => (label = "Merit fallback behavior", hint = "When no trial satisfies the Armijo condition, fall back to the max-mismatch criterion (first improving trial). Off takes the most conservative finite trial.", doc = "powerflow_configuration/#pf-merit"),
  "power_flow.trust_region.enabled" => (label = "Enable trust-region step control", hint = "Scaled-Newton trust-region step control as an alternative to autodamping; enabling one disables the other. Suited to difficult flat-start cases.", doc = "powerflow_configuration/#pf-trust-region"),
  "power_flow.trust_region.initial_radius" => (label = "Initial trust-region radius", hint = "Starting trust-region radius in per-unit state-vector norm. Larger values risk more rejected or shrunk first steps on hard cases.", doc = "powerflow_configuration/#pf-trust-region"),
  "power_flow.trust_region.eta_accept" => (label = "Trust-region acceptance ratio (eta)", hint = "Minimum actual-to-predicted reduction ratio to accept a trial step. Higher values reject more trials and add shrink-and-retry iterations.", doc = "powerflow_configuration/#pf-trust-region"),
  "power_flow.trust_region.step_mode" => (label = "Trust-region step mode", hint = "Trial-step construction: scaled rescales the full Newton direction to the radius; dogleg blends it with a steepest-descent step when the radius shrinks.", doc = "powerflow_configuration/#pf-trust-region"),
  "cgmes_import.start_values" => (label = "CGMES start values", hint = "auto starts from the delivery's SvVoltage state when it carries one, else flat; sv always uses the imported state, flat always starts flat.", doc = "cgmes_import/#cgmes-import-config"),
  "cgmes_import.hvdc_mode" => (label = "HVDC converters", hint = "HVDC converter model: fixed injections reproduce the delivery snapshot; a paired controller couples both converters of a link and makes the transfer steerable.", doc = "cgmes_import/#cgmes-import-config"),
  "matpower_import.matpower_dcline_mode" => (label = "DC-line mode", hint = "Model of active mpc.dcline rows: pf_injections adds two fixed terminal injections per row; paired_control also couples each pair as a steerable HVDC link.", doc = "matpower/#matpower-options"),
  "cgmes_import.require_boundary" => (label = "Require boundary set", hint = "Fail the CGMES import when topology references stay unresolved (boundary set missing). Uncheck to import an incomplete delivery anyway.", doc = "cgmes_import/#cgmes-import-config"),
  "cgmes_import.infer_base_voltages" => (label = "Infer missing base voltages", hint = "Reconstruct missing nominal voltages from SV voltages and transformer ratings when the delivery has no BaseVoltage catalog. Pair with an unchecked boundary set.", doc = "cgmes_import/#cgmes-import-config"),
  "cgmes_import.equivalent_injection_as_source" => (label = "Equivalent injections as source", hint = "An EquivalentInjection on the SV angle reference or a boundary node becomes a regulating source at its SV voltage; the one on the reference is the slack.", doc = "cgmes_import/#cgmes-import-config"),
  "cgmes_import.read_dynamics" => (label = "Read dynamic data (DY profile)", hint = "Read the DY profile and give the machines their dynamic data (inertia, damping, rating, droop). No calculation reads it; off, the DY file is skipped.", doc = "cgmes_import/#cgmes_dynamics"),
  "cgmes_import.area_source" => (label = "Bus areas", hint = "Area of each bus for the multi-area estimation: the operator model of a CGM, the sub-region or region of the substation, or none.", doc = "cgmes_import/#cgmes-import-config"),
  "powsybl_import.hvdc_mode" => (label = "HVDC converters (PowSyBl)", hint = "HVDC converter model of a PowSyBl network: fixed injections reproduce the OpenLoadFlow snapshot; a paired controller is not implemented yet.", doc = "powsybl_import/#powsybl-import-config"),
  "powsybl_import.remote_regulation" => (label = "Remote voltage regulation (PowSyBl)", hint = "Generator regulating another bus: remote (default) controls the regulated bus in the outer loop, hold_local keeps it PV at its own bus, pq fixes P and Q.", doc = "powsybl_import/#powsybl-import-config"),
  "powsybl_import.multi_slack" => (label = "One slack per synchronous component", hint = "Every synchronous component gets its own slack generator, the regulating unit with the largest max_p; unchecked, only the first component has a reference.", doc = "powsybl_import/#powsybl-import-config"),
  "powsybl_import.slack_ids" => (label = "Slack generator ids (PowSyBl)", hint = "Generator ids that become the slack of their component, separated by semicolons; empty lets the largest max_p decide.", doc = "powsybl_import/#powsybl-import-config"),
  "powsybl_import.base_mva" => (label = "System base MVA (PowSyBl)", hint = "Per-unit base of the built network; PowSyBl files carry no base, 100 MVA is the default.", doc = "powsybl_import/#powsybl-import-config"),
  "power_flow.auto_slack" => (label = "Auto slack: promote a reference when none is registered", hint = "Case without a slack bus: promote the strongest unit as reference (logged); off aborts such a run. Islands always pick their own reference, with or without it.", doc = "powerflow_configuration/#pf-solver-core"),
  "power_flow.power_mode" => (label = "Power mode for repeated solves", hint = "Keeps Ybus, LU analysis and work arrays on the network between solves and skips the ranked mismatch diagnostics. Same solution; off for a single run.", doc = "performance_profiling/#power-mode"),
  "power_flow.power_mode_lu" => (label = "Power-mode LU", hint = "auto chooses once per network from KLU's symbolic flop estimate (UMFPACK above 5e7 flops); klu or umfpack fix it. Greyed while power mode is off.", doc = "performance_profiling/#power_mode_lu"),
  "power_flow.jacobian_reuse" => (label = "Dishonest Newton (reuse Jacobian factorisation)", hint = "Reuses the previous LU while the mismatch falls fast; changes iteration counts, not the solution. For repeated solves of one large case, not for N-1.", doc = "performance_profiling/#dishonest_newton"),
  "power_flow.jacobian_reuse_min_reduction" => (label = "Minimum mismatch reduction per step", hint = "Factor by which a step must cut the maximum mismatch so that the next step reuses the factorisation (default 10, above 1).", doc = "performance_profiling/#dishonest_newton"),
  "power_flow.jacobian_reuse_max_steps" => (label = "Maximum reused steps in a row", hint = "Reused steps in a row before a forced refactorisation (default 3).", doc = "performance_profiling/#dishonest_newton"),
  "power_flow.jacobian_fixed_pattern" => (label = "Fixed Jacobian pattern", hint = "One LU analysis per solve across PV/PQ switches; same solution. auto from the bus count below, true always, false never. No effect with linear_solver umfpack.", doc = "performance_profiling/#fixed_jacobian_pattern"),
  "power_flow.jacobian_fixed_pattern_min_buses" => (label = "Fixed pattern from buses", hint = "Bus count of the solved network (island) from which auto uses the fixed pattern (default 5000).", doc = "performance_profiling/#fixed_jacobian_pattern"),
  "contingency.max_iter" => (label = "Outage max iterations", hint = "Iteration cap of every N-1 outage and scenario solve; the base case keeps Maximum iterations. Lower keeps a large batch fast.", doc = "contingency/#contingency_iteration_limits"),
  "contingency.screening.mode" => (label = "N-1 screening", hint = "off: every outage solved in full. flag: estimate each outage first, solve only those near a limit. only: estimates. Check the share once.", doc = "contingency/#contingency_screening"),
  "contingency.screening.margin_pct" => (label = "Screening margin (percent)", hint = "Full solve when an estimate comes near a limit: voltage within this percent of the band, loading plus the outage's change (capped here) at 100 %.", doc = "contingency/#contingency_screening"),
  "contingency.warm_active_set" => (label = "Warm active set", hint = "Outages start from the base case's PV/PQ state: about half the Newton steps. Outages near a limit are checked cold as well (margin below).", doc = "contingency/#contingency_warm_active_set"),
  "contingency.warm_cold_check" => (label = "Cold check of tight outages", hint = "Solve a warm outage near the voltage limit, or with a violation, cold as well and report the less favourable result. Off by default: the warm result alone.", doc = "contingency/#contingency_warm_active_set"),
  "contingency.warm_cold_check_margin_pu" => (label = "Cold check margin (pu)", hint = "A warm outage this close above the lower voltage limit, or with a violation, is solved cold as well; the less favourable result counts.", doc = "contingency/#contingency_warm_active_set"),
  "contingency.events.enabled" => (label = "Correlated events", hint = "Add elements that trip together to a branch N-1 of an SCF case: the classes below, each as one case.", doc = "contingency/#contingency_events"),
  "contingency.events.double_circuits" => (label = "Double circuits", hint = "Branches with the same two endpoints trip together.", doc = "contingency/#contingency_events"),
  "contingency.events.busbars" => (label = "Busbar sections", hint = "One busbar section out: its branches and its closed couplers; the other sections stay.", doc = "contingency/#contingency_events"),
  "contingency.events.substations" => (label = "Whole stations", hint = "A whole station out: every branch at all its busbar sections.", doc = "contingency/#contingency_events"),
  "contingency.events.links" => (label = "Couplers", hint = "Each closed busbar coupler (bus link) opens alone.", doc = "contingency/#contingency_events"),
  "contingency.events.name_groups" => (label = "Name groups", hint = "Branches whose file names differ only in a circuit number, same voltage and same stations.", doc = "contingency/#contingency_events"),
  "contingency.events.max_members" => (label = "Event size limit", hint = "Events with more elements are skipped.", doc = "contingency/#contingency_events"),
  "contingency.pairs.enabled" => (label = "N-2 pairs", hint = "Add every pair of closed branches to a branch N-1 of an SCF case. The count grows with the square of the branches.", doc = "contingency/#contingency_pairs"),
  "contingency.pairs.rule" => (label = "Pair rule", hint = "all: every unordered pair of closed branches.", doc = "contingency/#contingency_pairs"),
  "contingency.pairs.max_pairs" => (label = "Pair limit", hint = "A run with more pairs stops before solving, with the count in the message.", doc = "contingency/#contingency_pairs"),
  "power_flow.rescue" => (label = "Rescue ladder for failed AC solves", hint = "After a non-converged AC solve, retry from the original start through a fixed ladder: alternate start, autodamp, DC seed, settled Q-limits. First success wins.", doc = "powerflow_configuration/#pf-solver-core"),
  "runtime.parallel.enabled" => (label = "Parallel execution of independent work items", hint = "Use Julia threads for independent work items: island solves, short-circuit sweeps, contingency batches. Off forces every site onto the serial path.", doc = "performance_profiling/#perf-runtime"),
  "runtime.parallel.executor" => (label = "Batch executor", hint = "Where N-1 and scenario batches run: threads, worker processes (faster on large networks) or auto (processes from 1000 buses once the pool runs).", doc = "parallel_execution/#parallel_execution_processes"),
  "power_flow.dc.fallback" => (label = "Standalone-DC fallback", hint = "When AC and the rescue ladder fail, keep a standalone DC result: angles and branch P flows at 1 pu, no reactive results. The AC status stays non-converged.", doc = "powerflow_configuration/#pf-solver-core"),
  "model.auto_profile" => (label = "MATPOWER auto-profile", hint = "Experimental scan of the stored voltages, off by default: recommend logs convention recommendations, apply changes only safe conventions with clear evidence.", doc = "matpower/#matpower-options"),
  "matpower_import.ratio" => (label = "Transformer ratio convention", hint = "Interpretation of the branch ratio column: normal is the standard MATPOWER convention, reciprocal inverts it. Change it only for a known alternate convention.", doc = "matpower/#matpower-options"),
  "matpower_import.apply_bus_names" => (label = "Apply bus names", hint = "Use the case file's mpc.bus_name entries as bus names in results and logs instead of numeric BUS_I ids. Requires a bus_name block matching the bus count.", doc = "matpower/#matpower-options"),
  "matpower_import.shift_sign" => (label = "Phase-shift sign", hint = "Sign convention of the phase-shift column, 1 or -1. Flip it only to align with another tool's convention.", doc = "matpower/#matpower-options"),
  "matpower_import.shift_unit" => (label = "Phase-shift unit", hint = "Unit of the phase-shift column, degrees or radians. A wrong declaration shifts every phase shifter.", doc = "matpower/#matpower-options"),
  "model.bus_shunt_model" => (label = "Bus-shunt model", hint = "Interpretation of bus shunts: constant admittance (default) or a voltage-dependent injection. Change it only with residual evidence.", doc = "matpower/#matpower-options"),
  "matpower_import.pv_voltage_source" => (label = "PV voltage source", hint = "Source of the PV voltage setpoint: the generator VG (standard MATPOWER) or the bus VM; auto and strict_check use VG and warn when VG and VM differ.", doc = "matpower/#matpower-options"),
  "matpower_import.compare_voltage_reference" => (label = "Voltage reference comparison", hint = "Voltage reference used when results are compared with the case data: bus VM, generator VG, the imported setpoint, or hybrid when VM and VG disagree.", doc = "matpower/#matpower-options"),
  "model.tap_changer_model" => (label = "Tap-changer model", hint = "Tap-changer model applied to all transformers after import: ideal, or impedance correction that scales R and X with the tap position.", doc = "matpower/#matpower-options"),
  "model.nominal_frequency_hz" => (label = "System frequency", hint = "Acts only where capacitance is used: lines from per-km capacitance, PGM/SCF c1. Short circuit is frequency independent; ohm, siemens or pu cases are unchanged.", doc = "configuration/#system_frequency"),
  "matpower_export.write_solution" => (label = "Write solution into MATPOWER export", hint = "Write the solved bus VM/VA state and the branch flow columns into the MATPOWER export. Off exports a pure model file with flat voltages.", doc = "matpower/#matpower-options"),
  "output.logfile_results" => (label = "Logfile output mode", hint = "Detail of the solved result tables in run.log: off, compact, classic (result report plus timing summary) or full (adds the effective configuration).", doc = "performance_profiling/#perf-output"),
  "webui.performance_timing" => (label = "Performance timing", hint = "Write performance.log with the phases of one request (parsing, case loading, solve, artifacts); full adds internal profile entries, off writes nothing.", doc = "webui_reference/#webui-output-modes"),
  "webui.detailed_result_csv" => (label = "Bus/branch CSV files", hint = "Write bus_voltages_complex.csv and branch_flows.csv with per-bus voltages and per-branch flows. Off by default because large networks produce large files.", doc = "webui_reference/#webui-output-modes"),
  "webui.detailed_result_csv_format" => (label = "CSV format (every CSV file of a run)", hint = "Delimiter and decimal separator of every CSV a run writes: auto (default, regional settings), technical, excel_de or excel_us. A machine-wide setting.", doc = "webui_reference/#webui-output-modes"),
  "webui.update_check" => (label = "Check for updates", hint = "Asks GitHub for the latest release, only on this click. An installed copy can install it after a confirm; a git checkout shows the commands.", doc = "webui_reference/#webui_update"),
  "webui.export_cgmes" => (label = "CGMES export artifact", hint = "Write the case as one re-importable CGMES delivery (EQ, TP, SSH, SV in a ZIP) into the run's artifacts, for every case format and also on non-converged runs.", doc = "cgmes_export/#cgmes-export-webui"),
)

const WEBUI_FORM_HELP_TOPICS = Dict(
  # labels the case-export actions row, not a single input
  "scf_export" => "webui.scf_export",
  "measurement_file" => "webui.se_measurement_file",
  "se_timestamp" => "webui.se_timestamp",
  "noise_seed" => "webui.se_noise_seed",
  "se_flatstart" => "state_estimation.flatstart",
  "se_rotate_behind_pst" => "state_estimation.start_mode.rotate_behind_pst",
  "se_tol" => "state_estimation.tol",
  "se_jac_eps" => "state_estimation.jac_eps",
  "se_max_iter" => "state_estimation.max_iter",
  "se_robust" => "state_estimation.robust",
  "se_robust_mode" => "state_estimation.robust_mode",
  "se_k_eliminate" => "state_estimation.k_eliminate",
  "se_robust_k1" => "state_estimation.robust_mode",
  "se_robust_k2" => "state_estimation.robust_mode",
  "se_k_suppress" => "state_estimation.suppression",
  "se_suppression_sigma" => "state_estimation.suppression",
  "se_generator_truth" => "webui.se_generator_truth",
  "se_generator_truth_run" => "webui.se_generator_truth",
  "se_generator_flow_ends" => "webui.se_generator_flow_ends",
  "se_generator_passive_sigma" => "webui.se_generator_passive",
  "se_generator_passive_zi" => "state_estimation.zero_injection",
  "se_max_eliminations" => "webui.se_max_eliminations",
  "se_update_shunts" => "state_estimation.update_shunts",
  "se_report_correlation" => "state_estimation.report_residual_correlation",
  "se_generator_noise" => "webui.se_generator_noise",
  "se_generator_gross_error" => "webui.se_generator_gross_error",
  "se_generator_tap_error" => "webui.se_generator_tap_error",
  "power_flow_mode" => "webui.power_flow_mode",
  "se_generator_gross_count" => "webui.se_generator_gross_count",
  "se_generator_tap_count" => "webui.se_generator_tap_count",
  "se_tap_estimation" => "webui.se_tap_estimation",
  "se_on_unobservable" => "state_estimation.observability.on_unobservable",
  "se_placement_kind" => "webui.se_placement",
  "se_placement_target" => "webui.se_placement",
  "se_tap_fallback" => "state_estimation.tap_estimation.fallback",
  "se_tap_impedance_correction" => "state_estimation.tap_estimation.impedance_correction",
  "se_zero_injection_sigma_mva" => "state_estimation.zero_injection_sigma_mva",
  # the tap estimation table of the Case page (se_tap_trafo_* fields; the
  # legend carries the help link)
  "se_tap_trafo_n" => "state_estimation.tap_estimation.exclude",
  "se_tap_machine_configured" => "state_estimation.tap_estimation.include_machine_transformers",
  # the sigma table of the SE section (se_sigma_lvl_* cells; the legend
  # carries the help link)
  "se_sigma_lvl_n" => "state_estimation.sigma_by_voltage_level",
  "se_generator_sigmas" => "webui.se_generator_sigmas",
  "se_generator_resolution" => "webui.se_generator_resolution",
  "casefile" => "webui.casefile",
  "config_file" => "webui.config_file",
  "casefiles" => "webui.import_case_files",
  "case_format" => "webui.case_format",
  "for002_reference_file" => "webui.for002_reference_file",
  "dtf_outage_selection" => "webui.dtf_outage_selection",
  "config_maintenance" => "webui.config_maintenance",
  "ignore_webui_settings" => "webui.ignore_webui_settings",
  "power_flow_tol" => "power_flow.tol",
  # its own topic: the field states the bound in MW, and pointing at the
  # per-unit entry sent the reader to the wrong row of the table
  "power_flow_tol_unit" => "power_flow.tol_MW",
  "power_flow_max_iter" => "power_flow.max_iter",
  "power_flow_autodamp" => "power_flow.autodamp",
  "power_flow_autodamp_min" => "power_flow.autodamp_min",
  "power_flow_qlimits_enabled" => "power_flow.qlimits.enabled",
  "power_flow_qlimits_enforcement_mode" => "power_flow.qlimits.enforcement_mode",
  "power_flow_qlimits_final_q_accept_pu" => "power_flow.qlimits.final_q_accept_pu",
  "power_flow_qlimits_classic_max_passes" => "power_flow.qlimits.classic_max_passes",
  "power_flow_qlimits_start_iter" => "power_flow.qlimits.start_iter",
  "power_flow_qlimits_start_mode" => "power_flow.qlimits.start_mode",
  "power_flow_qlimits_auto_q_delta_pu" => "power_flow.qlimits.auto_q_delta_pu",
  "power_flow_qlimits_hysteresis_pu" => "power_flow.qlimits.hysteresis_pu",
  "power_flow_qlimits_cooldown_iters" => "power_flow.qlimits.cooldown_iters",
  "power_flow_qlimits_reenable_v_hyst_pu" => "power_flow.qlimits.reenable_v_hyst_pu",
  "power_flow_qlimits_trace_buses" => "power_flow.qlimits.trace_buses",
  "power_flow_qlimits_lock_pv_to_pq_buses" => "power_flow.qlimits.lock_pv_to_pq_buses",
  "power_flow_qlimits_guard_enabled" => "power_flow.qlimits.guard.enabled",
  "power_flow_qlimits_guard_min_q_range_pu" => "power_flow.qlimits.guard.min_q_range_pu",
  "power_flow_qlimits_guard_narrow_range_mode" => "power_flow.qlimits.guard.narrow_range_mode",
  "power_flow_qlimits_guard_zero_range_mode" => "power_flow.qlimits.guard.zero_range_mode",
  "power_flow_qlimits_guard_violation_mode" => "power_flow.qlimits.guard.violation_mode",
  "power_flow_qlimits_guard_violation_threshold_pct" => "power_flow.qlimits.guard.violation_threshold_pct",
  "power_flow_qlimits_guard_max_switches" => "power_flow.qlimits.guard.max_switches",
  "power_flow_qlimits_guard_max_remaining_violations" => "power_flow.qlimits.guard.max_remaining_violations",
  "power_flow_qlimits_guard_accept_bounded_violations" => "power_flow.qlimits.guard.accept_bounded_violations",
  "power_flow_qlimits_guard_freeze_after_repeated_switching" => "power_flow.qlimits.guard.freeze_after_repeated_switching",
  "power_flow_qlimits_guard_log" => "power_flow.qlimits.guard.log",
  "power_flow_solver" => "power_flow.solver",
  "power_flow_linear_solver" => "power_flow.linear_solver",
  "power_flow_compute_backend_mode" => "power_flow.compute_backend.mode",
  "power_flow_compute_backend_gpu_precision" => "power_flow.compute_backend.gpu_precision",
  "power_flow_compute_backend_gpu_fallback_to_cpu" => "power_flow.compute_backend.gpu_fallback_to_cpu",
  "power_flow_compute_backend_gpu_fast_mode" => "power_flow.compute_backend.gpu_fast_mode",
  "power_flow_newton_update" => "power_flow.newton_update",
  "power_flow_apslf_order" => "power_flow.apslf.order",
  "power_flow_apslf_nr_polish" => "power_flow.apslf.nr_polish",
  "power_flow_apslf_convergence_radius" => "power_flow.apslf.convergence_radius",
  "power_flow_apslf_precision" => "power_flow.apslf.precision",
  "power_flow_flatstart" => "power_flow.flatstart",
  "power_flow_ratio_profile" => "power_flow.start_mode.ratio_profile",
  "power_flow_rotate_behind_pst" => "power_flow.start_mode.rotate_behind_pst",
  "power_flow_apslf_start_enabled" => "power_flow.apslf_start.enabled",
  "power_flow_apslf_start_order" => "power_flow.apslf_start.order",
  "power_flow_wrong_branch_detection" => "power_flow.wrong_branch_detection",
  "power_flow_start_angle_mode" => "power_flow.start_mode.angle_mode",
  "power_flow_start_voltage_mode" => "power_flow.start_mode.voltage_mode",
  "power_flow_dc_seed_unconditional" => "power_flow.start_mode.dc_seed_unconditional",
  "power_flow_start_current_iteration_enabled" => "power_flow.start_current_iteration.enabled",
  "power_flow_start_current_iteration_max_iter" => "power_flow.start_current_iteration.max_iter",
  "power_flow_start_current_iteration_tol" => "power_flow.start_current_iteration.tol",
  "power_flow_start_current_iteration_damping" => "power_flow.start_current_iteration.damping",
  "power_flow_start_current_iteration_accept_only_if_improved" => "power_flow.start_current_iteration.accept_only_if_improved",
  "power_flow_start_current_iteration_min_improvement_factor" => "power_flow.start_current_iteration.min_improvement_factor",
  "power_flow_start_current_iteration_vm_min_pu" => "power_flow.start_current_iteration.vm_min_pu",
  "power_flow_start_current_iteration_vm_max_pu" => "power_flow.start_current_iteration.vm_max_pu",
  "power_flow_start_current_iteration_max_angle_step_deg" => "power_flow.start_current_iteration.max_angle_step_deg",
  "power_flow_start_current_iteration_only_for_large_cases" => "power_flow.start_current_iteration.only_for_large_cases",
  "power_flow_distributed_slack_enabled" => "power_flow.distributed_slack.enabled",
  "power_flow_distributed_slack_p_mode" => "power_flow.distributed_slack.p_mode",
  "power_flow_external_grid_enabled" => "power_flow.external_grid.enabled",
  "power_flow_external_grid_source" => "power_flow.external_grid.source",
  "power_flow_external_grid_sk_mva" => "power_flow.external_grid.sk_MVA",
  "power_flow_external_grid_rx" => "power_flow.external_grid.rx",
  "power_flow_merit_enabled" => "power_flow.merit.enabled",
  "power_flow_merit_armijo_c1" => "power_flow.merit.armijo_c1",
  "power_flow_merit_fallback_max_mismatch" => "power_flow.merit.fallback_max_mismatch",
  "power_flow_trust_region_enabled" => "power_flow.trust_region.enabled",
  "power_flow_trust_region_initial_radius" => "power_flow.trust_region.initial_radius",
  "power_flow_trust_region_eta_accept" => "power_flow.trust_region.eta_accept",
  "power_flow_trust_region_step_mode" => "power_flow.trust_region.step_mode",
  "cgmes_start_values" => "cgmes_import.start_values",
  "cgmes_hvdc_mode" => "cgmes_import.hvdc_mode",
  "cgmes_area_source" => "cgmes_import.area_source",
  "matpower_import_dcline_mode" => "matpower_import.matpower_dcline_mode",
  "cgmes_require_boundary" => "cgmes_import.require_boundary",
  "cgmes_infer_base_voltages" => "cgmes_import.infer_base_voltages",
  "cgmes_read_dynamics" => "cgmes_import.read_dynamics",
  "cgmes_equivalent_injection_as_source" => "cgmes_import.equivalent_injection_as_source",
  "powsybl_import_hvdc_mode" => "powsybl_import.hvdc_mode",
  "powsybl_import_remote_regulation" => "powsybl_import.remote_regulation",
  "powsybl_import_multi_slack" => "powsybl_import.multi_slack",
  "powsybl_import_slack_ids" => "powsybl_import.slack_ids",
  "powsybl_import_base_mva" => "powsybl_import.base_mva",
  "power_flow_rescue" => "power_flow.rescue",
  "power_flow_power_mode" => "power_flow.power_mode",
  "power_flow_power_mode_lu" => "power_flow.power_mode_lu",
  "power_flow_jacobian_reuse" => "power_flow.jacobian_reuse",
  "power_flow_jacobian_reuse_min_reduction" => "power_flow.jacobian_reuse_min_reduction",
  "power_flow_jacobian_reuse_max_steps" => "power_flow.jacobian_reuse_max_steps",
  "power_flow_jacobian_fixed_pattern" => "power_flow.jacobian_fixed_pattern",
  "power_flow_jacobian_fixed_pattern_min_buses" => "power_flow.jacobian_fixed_pattern_min_buses",
  "contingency_max_iter" => "contingency.max_iter",
  "contingency_screening_mode" => "contingency.screening.mode",
  "contingency_screening_margin_pct" => "contingency.screening.margin_pct",
  "contingency_warm_active_set" => "contingency.warm_active_set",
  "contingency_warm_cold_check" => "contingency.warm_cold_check",
  "contingency_warm_cold_check_margin_pu" => "contingency.warm_cold_check_margin_pu",
  "contingency_events_enabled" => "contingency.events.enabled",
  "contingency_events_double_circuits" => "contingency.events.double_circuits",
  "contingency_events_busbars" => "contingency.events.busbars",
  "contingency_events_substations" => "contingency.events.substations",
  "contingency_events_links" => "contingency.events.links",
  "contingency_events_name_groups" => "contingency.events.name_groups",
  "contingency_events_max_members" => "contingency.events.max_members",
  "contingency_pairs_enabled" => "contingency.pairs.enabled",
  "contingency_pairs_rule" => "contingency.pairs.rule",
  "contingency_pairs_max_pairs" => "contingency.pairs.max_pairs",
  "power_flow_auto_slack" => "power_flow.auto_slack",
  "runtime_parallel_enabled" => "runtime.parallel.enabled",
  "runtime_parallel_executor" => "runtime.parallel.executor",
  "power_flow_dc_fallback" => "power_flow.dc.fallback",
  "matpower_import_auto_profile" => "model.auto_profile",
  "matpower_import_ratio" => "matpower_import.ratio",
  "matpower_import_shift_sign" => "matpower_import.shift_sign",
  "matpower_import_shift_unit" => "matpower_import.shift_unit",
  "matpower_import_bus_shunt_model" => "model.bus_shunt_model",
  "matpower_import_pv_voltage_source" => "matpower_import.pv_voltage_source",
  "matpower_import_compare_voltage_reference" => "matpower_import.compare_voltage_reference",
  "matpower_import_apply_bus_names" => "matpower_import.apply_bus_names",
  "transformer_tap_changer_model" => "model.tap_changer_model",
  "model_nominal_frequency_hz" => "model.nominal_frequency_hz",
  "matpower_export_write_solution" => "matpower_export.write_solution",
  "output_logfile_results" => "output.logfile_results",
  "performance_timing" => "webui.performance_timing",
  "detailed_result_csv" => "webui.detailed_result_csv",
  "detailed_result_csv_format" => "webui.detailed_result_csv_format",
  "export_cgmes" => "webui.export_cgmes",
  # the button of the Info panel, not a form field
  "update_check" => "webui.update_check",
)

"""Resolve an allowlisted Web UI help topic to its label, hint and documentation link."""
resolve_webui_help_topic(topic::AbstractString) = get(WEBUI_HELP_TOPICS, String(topic), nothing)

# The documentation base URL the help icons open. Set from the running
# server's configuration (`webui.docs_base_url`) on every request; the
# environment variable wins for headless renders and tests. A link only,
# nothing is ever fetched.
const _WEBUI_DOCS_BASE_URL = Ref{String}("https://welthulk.github.io/Sparlectra.jl/")

function _webui_docs_base_url()::String
  base = get(ENV, "SPARLECTRA_WEBUI_DOCS_BASE_URL", _WEBUI_DOCS_BASE_URL[])
  return endswith(base, "/") ? base : base * "/"
end

# Refresh the base URL from a runtime's configuration file; a file that
# cannot be loaded keeps the previous value (the link is not worth failing a
# page for).
function _webui_refresh_docs_base_url!(runtime)
  runtime === nothing && return nothing
  config_file = String(something(getproperty(runtime, :config_file), ""))
  isempty(config_file) && return nothing
  isfile(config_file) || return nothing
  try
    _WEBUI_DOCS_BASE_URL[] = load_sparlectra_config(config_file).webui.docs_base_url
  catch err
    # a broken configuration file is reported by the pages that load it;
    # the help link falls back to the packaged default
    @debug "webui.docs_base_url not read" config_file exception = err
  end
  return nothing
end

"""Absolute documentation URL of a help topic, or "" when the topic has no `doc` target."""
function webui_help_doc_url(topic::AbstractString)::String
  metadata = resolve_webui_help_topic(topic)
  (metadata === nothing || isempty(metadata.doc)) && return ""
  return _webui_docs_base_url() * String(metadata.doc)
end

"""
    webui_help_page_url(topic) -> String

The in-app help page of a topic (`/help/<topic>`), or "" when the topic has
no `doc` target. The page shows the hint, the documentation section shipped
with the application (`WEBUI_HELP_EXCERPTS`) and the link to the same
section online, so the help does not depend on the published site carrying
the anchors of the version that is running.
"""
function webui_help_page_url(topic::AbstractString)::String
  metadata = resolve_webui_help_topic(topic)
  (metadata === nothing || isempty(metadata.doc)) && return ""
  return "/help/" * _webui_urlencode(String(topic))
end
