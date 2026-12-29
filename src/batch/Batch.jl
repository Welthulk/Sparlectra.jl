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

# file: src/batch/Batch.jl
# purpose: the provisional submodule Sparlectra.Batch: N-1 and correlated
#          events, the scenario engine, the injection and process batch and
#          the QSTS engine with its metrics and charts. Provisional in 2.0.0:
#          it moves to the package SparlectraBatch in 2.1.0, then
#          `using SparlectraBatch` replaces `using Sparlectra.Batch`. It works
#          on the core through the internal names imported below; the core
#          reaches it only through the QSTS engine hook
#          (`_register_batch_backend!`).

"""
    Sparlectra.Batch

N-1 and correlated events (`runContingencies!`), the scenario engine
(`runScenarios!`), the injection and process batch (`runInjectionBatch`) and
the QSTS engine behind `runQsts`, with its metrics, charts and result
writers. Load it with `using Sparlectra.Batch`.

The package `SparlectraBatch` exports the same names. The code moves there in a
later release; the names stay the same.
"""
module Batch

using ..Sparlectra
using Dates
using LinearAlgebra
using Logging
using Printf
using Random
import Serialization
using SHA: sha256
using SparseArrays

# BEGIN core internals used by the Batch area (generated list, keep sorted)
import ..Sparlectra: CONTINGENCY_KINDS, CONTINGENCY_PAIR_RULE_VALUES, CONTINGENCY_SCREENING_MODE_VALUES,
  CONTINGENCY_SINGLE_KINDS, DEFAULT_NEWTON_UPDATE, DEFAULT_POWERFLOW_TOL, DEFAULT_QLIMIT_CONFIG, DEFAULT_WARM_COLD_CHECK_MARGIN_PU,
  DistributedSlackState, InjectionBatchGpuInput, Isolated, PQ, PV, PowerFlowAborted, QLimitEvent, Slack, StaticVarCompensator, TapStepImpedance,
  _DEVICE_NEWTON, _GC_PAUSE_OVERRIDE, _GPU_BACKEND, _QB_SV_DVA, _QB_SV_DVM, _QB_VA, _QB_VM, _QC_AT_LIMIT,
  _QC_BS, _QC_DPOS_REF, _QC_LOCKED, _QC_MOVES, _QC_POSITION, _QC_REF, _QR_LOADING, _QR_P_FROM, _QR_P_LOSS,
  _QR_P_TO, _QR_Q_FROM, _QR_Q_LOSS, _QR_Q_TO, _QR_SHIFT, _QR_SV_DP_FROM, _QR_SV_DP_TO, _QR_SV_DQ_FROM,
  _QR_SV_DQ_TO, _QR_TAP, _QSTS_ELEMENTS_HEADER, _QSTS_METRICS_HEADER, _QSTS_RESULT_FORMAT,
  _QSTS_RESULT_FORMAT_VERSION, _QSTS_STEPS_HEADER, _QSTS_SWITCHING_HEADER, _QSTS_VALUES_HEADER, _QS_CONVERGED,
  _QS_FROZEN, _QS_ITERATIONS, _QS_LOW_VM, _QS_MAX_DP_STEP, _QS_MAX_DVM_STEP, _QS_N_ISLANDS, _QS_N_ISOLATED,
  _QS_N_MOVES, _QS_N_OVERLOAD, _QS_N_VM_HIGH, _QS_N_VM_LOW, _QS_OUTER, _QS_P_LOSS, _QS_Q_LOSS, _QS_RESYNC,
  _QS_SHED_LOAD, _QS_SV_MAX_DP, _QS_SV_MAX_DQ, _QS_SV_MAX_DVA, _QS_SV_MAX_DVM, _QS_SV_N_NODES,
  _QS_SV_N_TERMINALS, _QS_SV_OFFSET, _QS_SV_RMS_DP, _QS_SV_RMS_DQ, _QS_SV_RMS_DVA, _QS_SV_RMS_DVM,
  _QS_SV_SPREAD, _QstsInput, _QstsMetricRow, _QstsRunOptions, _QstsSwitchRow, _TAP_START_WARNINGS,
  _TapStartWarnings, _active_link_representative_map, _apply_qlimit_guard_to_rectangular_active_set!,
  _apply_rectangular_delta, _apply_tap_step_impedance!, _apply_voltage_magnitude_preserving_angle,
  _armed_abort_token, _aux_bus_flat_start!, branch_terminal_state, _buildQLimits!,
  _bus_voltage_setpoints_from_prosumers, _canonical_qlimit_enforcement_mode, _closed_branch_flow_pu,
  _copy_powerflow_with, _copy_qlimits_with, _copy_start_current_iteration_with, _copy_start_mode_with,
  _dc_seed_rectangular_angles!, _derived_tap_model, _execute_sparlectra_powerflow!,
  _expand_ybus_for_isolated_nodes, _find_controlled_shunt, find_trafo_branch, _fitColumn,
  _flatstart_profile_config, _format_csv_number, _gc_pause_guard!, _gc_pause_settings, _is_aux_node,
  _is_transformer_branch, _island_dslack_weights, _island_local_buses, _island_net_base, _island_prosumer_indices, _island_reference_choice, _isolated_buses,
  _lock_listed_pv_buses_as_pq!, _merged_pf_net, _model_step_at_window_edge, _model_step_value,
  _open_terminal_yin, _plausibility_diagnostics, _power_flow_island_of_bus, _power_flow_islands,
  _prepare_island_net, _qsts_cgmes_option, _qsts_check_config, _ratio_outside_control_range,
  _ratio_steps_moved, _rescue_kwargs_variants, _resolve_detailed_csv_format, _resolve_parallel_runtime,
  _resolve_tolerance_for_net, _restore_start_voltages!, _runpf_effective_config, _safe_vm,
  _scenario_branch_tap_controller, _scenario_bridge_branches, _scenario_ids_by_internal, _scf_is_transformer, _set_model_tap_steps!,
  _set_phase_shift!, _set_ratio_tap!, _set_shunt_susceptance!, _shunt_step_ceil, _shunt_step_floor,
  _snapshot_start_voltages, _sparlectra_config_with, _start_isolated_link_members!, _station_map,
  _struct_with, _sv_align_angles, _sv_branch_terminal_flow, _table_point_at_window_edge, _tap_control_range,
  tap_controllers, _tap_position, _tap_step_factors, _three_winding_groups, _three_winding_star_points,
  _validate_contingency_ladder, _validate_scenarios_net, _warn_participant_p_limits, build_distributed_slack_state,
  build_rectangular_jacobian_pq_pv, control_name, control_status, detect_ac_islands, non_slack_indices,
  rectangular_pf_status, result_csv_format, scf_json_string, sparlectra_arm_abort_token!,
  sparlectra_check_abort, sparlectra_disarm_abort_token!, write_result_csv
# the block factorization of the outage solver
import ..Sparlectra: BlockLuFactor, BlockLuSymbolic, BlockPattern, _Block, _UNIT_BLOCK, _ZERO_BLOCK, _block_copy_rows!, _block_dependent_rows!, _block_elimination_order,
  _block_factor_rows!, _block_solve!, _block_unit!
# END core internals

export
  # contingency.jl, names.jl, events.jl (N-1 batch, correlated events, N-2 pairs)
  ContingencyCase,                        # One outage case: name, kind, the outaged elements, weight.
  ContingencyResult,                      # Outcome of one case: kind, elements, convergence, envelope, overloads, shed load, weight.
  ContingencyNames,                       # Display names of the outage elements (file names of an SCF case).
  contingency_names,                      # The display-name map of a net, optionally with the file names of its SCF case.
  generateDoubleCircuits,                 # Events: branches with the same two endpoints.
  generateBusbarEvents,                   # Events: one busbar section with its branches and couplers.
  generateSubstationEvents,               # Events: a whole station (buses joined by closed links).
  generateLinkOutages,                    # One case per closed bus link (busbar coupler).
  generateNameGroups,                     # Events: branches whose file names share a stem.
  generateBranchPairs,                    # N-2 pairs of closed branches, with a cap.
  generateCorrelatedEvents,               # The union of the event classes, duplicates removed.
  OverloadRecord,                         # One overloaded branch under a case (name + loading %).
  ContingencyReport,                      # Aggregate over a batch (counts, load shed, worst loading, top overloads).
  runContingencies!,                      # Evaluate a case batch on template copies, optionally threaded.
  generateN1Branches,                     # One case per in-service branch (transformer/voltage/rating/name filters).
  generateN1Generators,                   # One case per in-service generator (kind = :gen; Pg/name filters).
  generateContingenciesFromFOR001,        # Cases from imported MATPOWER FOR001 metadata.
  applyContingencyWeights,                # Attach per-case weights (by name) to a case list.
  readContingencyWeightsCSV,              # Read case name -> outage weight from a two-column CSV.
  printContingencyResults,                # Fixed-width result table (style of printShortCircuitResult).
  writeContingencyResultsCSV,             # CSV writer for the result batch (output.csv_format).
  buildContingencyReport,                 # Aggregate a result batch into a ContingencyReport.
  printContingencyReport,                 # Print the aggregate report summary block.

  # patch_batch.jl, engine.jl (scenario expansion and the scenario engine)
  scenario_from_case,                     # The scenario form of a contingency case (one status op per element).
  expand_scenarios,                       # Expand the N-1 modes and event classes through the generators.
  runScenarios!,                          # Evaluate a scenario set on the engine; N-1 status ops match runContingencies! exactly.
  ScenarioResult,                         # ContingencyResult surface plus screened flag and screening estimate.

  # remedial.jl (actions after an outage)
  RemedialResult,                         # One outage with the action chosen for it and the state after it.
  RemedialTrial,                          # One action tried after one outage.
  runRemedialActions,                     # Try a list of actions on every outage that violates a limit.
  printRemedialActions,                   # Table of the outages that needed an action.
  writeRemedialActionsCSV,                # CSV writer, one row per outage (output.csv_format).

  # injection_batch.jl, process_pool.jl (injection batch, process batch)
  InjectionScenarios,                     # N load-scaling scenarios of one network (factor per bus and scenario).
  random_load_scenarios,                  # Seeded random load factors per bus, uniform in a band around 1.
  load_ramp_scenarios,                    # One load factor for all buses, rising over N steps (QSTS stand-in).
  runInjectionBatch,                      # Solve N injection scenarios, Q limits off, on the CPU threads or the GPU.
  InjectionBatchResult,                   # States, convergence, iterations and Q-limit report per scenario.
  start_batch_processes!,                 # Start the worker processes of the process batch (pool lives across batches).
  stop_batch_processes!,                  # Stop the worker processes of the process batch.
  batch_process_ids,                      # Process ids of the running batch workers.

  # qsts_snapshot_run.jl, qsts_metrics.jl, qsts_chart.jl (QSTS result tables, charts, writer)
  qstsSwitching,                          # Tap and bank moves of a sequential run (step, element, old, new, steps, trigger) as a column table.
  qstsMetrics,                            # Metrics of a sequential run (switch counts, hunting, violations, loss energy) as a column table.
  qstsChart,                              # One quantity of one element of a QSTS result as an SVG time series chart with its band.
  QstsChart,                              # The chart of qstsChart: values, band and the SVG text; shows as image/svg+xml.
  qstsLongTable,                          # Long format (step, element_id, quantity, value) as a column table.
  qstsValues,                             # One quantity of one element over all steps, NaN in gaps.
  writeQstsResults                        # Write values, steps and elements as CSV plus the manifest of a snapshot run.

include("contingency/names.jl")
include("contingency/contingency.jl")
include("contingency/events.jl")
include("scenario/patch_batch.jl")
# the outage solver of the engine: islands as arrays
include("scenario/coupler_loading.jl")
include("scenario/outage_solver.jl")
include("scenario/engine.jl")
include("scenario/process_pool.jl")
include("scenario/remedial.jl")
# the injection batch (load scaling scenarios, CPU and GPU path)
include("scenario/injection_batch.jl")
# QSTS mode A, the long result format, then mode B with its metrics, then the charts
include("qsts/qsts_snapshot_run.jl")
include("qsts/qsts_metrics.jl")
include("qsts/qsts_sequential.jl")
include("qsts/qsts_chart.jl")

# called from Sparlectra.__init__: the QSTS engine behind the core hook
_register!() = Sparlectra._register_batch_backend!((run_qsts = _run_qsts_engine, run_qsts_sequential = _run_qsts_sequential_engine))

end # module Batch
