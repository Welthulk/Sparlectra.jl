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

# Naming Conventions:
# The project follows the Julia Naming Conventions for the most part,
# but it's important to note that the naming convention for functions might deviate.
# In this module, functions are written in CamelCase with a lowercase initial letter.

# file: src/Sparlectra.jl
# purpose: main package module: dependency loading, package-wide constants,
#          include order of all source files, and the public export surface
#! format: off

module Sparlectra

using AnalyticLoadFlow
using Dates
using DelimitedFiles
import EzXML                      # IIDM reader of the PowSyBl adapter (the CGMES submodule imports it on its own)
import ZipArchives                # SCF time series zips (the CGMES submodule imports it on its own)
using LinearAlgebra
using Logging
using Printf
import Serialization              # payload of the process batch (src/scenario/process_pool.jl)
using SparseArrays
using TOML

const SPARLECTRA_ROOT = normpath(joinpath(@__DIR__, ".."))
const MPOWER_DIR = normpath(joinpath(SPARLECTRA_ROOT, "data", "mpower"))

"""
The square root of three, the line-to-line factor of three-phase power.
"""
const Wurzel3 = 1.7320508075688772

function _read_project_version()::VersionNumber
    project_file = joinpath(SPARLECTRA_ROOT, "Project.toml")

    isfile(project_file) ||
        error("Project.toml wurde nicht gefunden: $project_file")

    project_data = TOML.parsefile(project_file)

    haskey(project_data, "version") ||
        error("In $project_file fehlt der Eintrag 'version'.")

    return VersionNumber(project_data["version"])
end

# SparlectraVersion is baked in at precompile time; declare Project.toml as a
# precompile dependency so a version bump alone invalidates the cache and
# version() cannot report a stale number.
Base.include_dependency(joinpath(SPARLECTRA_ROOT, "Project.toml"))
const SparlectraVersion = _read_project_version()

"""
    version() -> VersionNumber

The version of the loaded Sparlectra package.
"""
version() = SparlectraVersion

"""
Supertype of every branch-like element (lines, transformers).
"""
abstract type AbstractBranch end

const _MODULE_DOC = """
    Sparlectra $(SparlectraVersion)

Sparlectra is a Julia package for the calculation of electrical networks.
It is designed to be used in the context of power system analysis and optimization.

- GitHub Repository: https://github.com/welthulk/Sparlectra.jl
- Website: https://welthulk.github.io/Sparlectra.jl

"""
@doc _MODULE_DOC Sparlectra
export
  version,                                # Return the package version.

  # constants
  Wurzel3,
  ComponentTyp,

  # classes

  # Component
  AbstractComponent,
  Component,
  ImpPGMComp,
  ImpPGMComp3WT,

  # Node
  Node,

  # Line
  ACLineSegment,

  # Trafo
  TrafoTyp,
  AbstractTapChangerModel,
  PowerTransformerTaps,
  PhaseTapChangerModel,
  TapTablePoint,
  PowerTransformerWinding,
  PowerTransformer,
  TransformerModelParameters,

  # ProSumer
  ProSumer,
  GenCost,                               # MATPOWER generator cost rows of a unit, kept for the export (no OPF reads them).
  DynamicData,                           # Optional dynamic parameters of a unit (inertia, droop, reserves); no calculation reads them.
  DynamicUnitType,                       # Unit type of DynamicData: synchronous, grid following, grid forming.
  SynchronousUnit,
  GridFollowingUnit,
  GridFormingUnit,
  DynamicDataError,                      # Thrown when a DynamicData value breaks the rule of its field.
  AbstractVoltageDependentController,
  VoltageCharacteristic,                 # Q(U)/P(U) characteristic: points plus linear, spline or polynomial interpolation.
  QUController,
  PUController,
  VoltageAdjustConfig,

  # Tap controller
  AbstractOuterController,
  AbstractControlState,
  AbstractControlUpdate,
  PowerTransformerControl,
  MachineVoltageControl,                  # Remote voltage control via machine Q.
  ShuntVoltageControl,                    # SVC-style variable-shunt voltage control.

  # Branch
  AbstractBranch,
  Branch,
  BranchModel,
  BranchFlow,
  getBranchFlow,
  setBranchFlow!,
  getBranchLosses,
  setBranchLosses!,
  setBranchStatus!,
  setBranchTerminalStatus!,               # Open or close individual branch terminals (r0.9.10, one-sided open branches).

  # Link
  BusLink,
  setLinkStatus!,
  setLinkFlow!,
  setLinkCurrent!,

  # Shunt
  Shunt,

  # Net
  Net,

  # functions

  # performance_profile.jl

  # yamlparams.jl
  parse_yaml_scalar,
  load_yaml_dict,
  yaml_quoted,                            # The one quoting rule of the YAML writers (escapes backslash and quote).
  yaml_string_text,                       # A string scalar as the writers emit it: bare or quoted, read back unchanged.
  merge_yaml_dict!,
  as_bool,
  as_int_vector,

  # configuration.jl
  StartModeConfig,
  QLimitConfig,
  PowerFlowConfig,
  ComputeBackendConfig,                   # power_flow.compute_backend: Newton linear solve on CPU or GPU (cuDSS extension).
  gpu_status,                             # Whether the CUDA extension is loaded and a GPU is usable, with the reason.
  gpu_advice,                             # Measured verdict GPU faster/slower for a bus count and batch size.
  ControlConfig,
  ObservabilityConfig,
  TapEstimationConfig,                    # state_estimation.tap_estimation settings (enabled, fallback, impedance_correction).
  StateEstimationConfig,
  MatpowerImportConfig,
  MatpowerExportConfig,                   # MATPOWER export settings (write_solution).
  ModelConfig,                            # Model-construction settings (shunt model, tap-changer model, auto profile, cache, preallocation).
  PerformanceConfig,
  BenchmarkConfig,
  RuntimeConfig,
  ParallelRuntimeConfig,                  # runtime.parallel.* settings (enabled, max_tasks, min_work_items, executor, max_processes).
  GcPauseConfig,                          # runtime.gc_pause.* settings (enabled, max_resident_gb).
  parallel_max_tasks,                     # Resolve max_tasks (auto = Threads.nthreads()) to a task count.
  DiagnosticsConfig,
  OutputConfig,
  with_export_significant_digits,         # Round the floats the case writers print (output.export_significant_digits).
  ContingencyConfig,                      # contingency.* settings (ladder, screening, warm start, events, pairs).
  ContingencyEventsConfig,                # contingency.events.*: correlated event classes.
  ContingencyPairsConfig,                 # contingency.pairs.*: N-2 pairs with a cap.
  SparlectraConfig,
  load_sparlectra_config,                 # Load a configuration file without activating it.
  load_sparlectra_config!,                # Load and activate a configuration file.
  refresh_sparlectra_config_file,        # Check or explicitly refresh a user YAML configuration file.
  refresh_sparlectra_config_text,        # Dry-run refresh for uploaded/browser YAML text.
  set_sparlectra_config!,                 # Replace the active global configuration.
  with_sparlectra_config,                 # Run f with a configuration installed, restore afterwards.
  with_state_estimation_config,           # Run f with state-estimation settings replaced.
  active_sparlectra_config,               # Return the currently active configuration.
  powerflow_config,                       # Access the active power-flow settings.
  matpower_import_config,                 # Access MATPOWER import settings.
  matpower_export_config,                 # Access MATPOWER export settings.
  model_config,                           # Access model-construction settings.
  configured_matpower_cases,              # Resolve configured MATPOWER batch order.
  state_estimation_config,
  diagnostics_config,
  output_config,
  performance_config,
  benchmark_config,
  runtime_config,
  print_effective_config,                 # Print the resolved effective configuration.
  configuration_path_from_inputs,         # Resolve the configuration file path.
  run_matpower_case,                      # Run a MATPOWER case through the high-level workflow.
  run_synthetic_tiled_grid_pf_perf,       # Run synthetic-grid PF performance tests.
  run_voltage_dependent_control_demo,

  # synthetic_grids.jl
  synthetic_tiled_grid_bus_index,
  build_synthetic_tiled_grid_net,         # Build a synthetic benchmark network.
  build_tiled_grid_net,

  # BusData
  BusData,
  getBusData,
  getBusTypeVec,
  countNodes,
  map_NR_voltage_to_net!,                 # Copy NR voltage results back into the network.
  buildVoltageVector_from_busVec,         # Build a voltage vector from bus data.

  # Compomnent
  toComponentTyp,
  getCompName,
  getCompID,

  # Transformers
  getSideNumber2WT,
  getWinding2WT,
  calcTransformerRatio,                   # Compute transformer off-nominal ratio.
  create2WTRatioTransformerNoTaps,
  create3WTWindings!,
  getTrafoImpPGMComp,
  getWT3AuxBusID,
  isPerUnit_RXGB,
  getWindingRatedS,
  getTrafoRXBG,
  getTrafoRXBG_pu,

  # Nodes
  setVmVa!,                               # Set voltage magnitude and angle on a node.
  addShuntPower!,
  addLoadPower!,
  addGenPower!,
  getNodeVn,
  isSlack,
  isPVNode,
  isPQNode,
  isIsolated,
  toNodeType,
  setNodeType!,
  getNodeType,
  busComparison,
  toString,

  # Branch
  getBranchIdx,
  calcBranchYser,
  calcBranchYserBase,                     # Series admittance from the physical base impedance (#329).
  restoreBaseImpedances!,                 # Reset live branch impedance to the physical base, discarding a series-FACTS operating point (#329).
  calcBranchYshunt,
  calcBranchRatio,
  calcAdmittance,

  # Link
  BusLink,
  setLinkStatus!,
  setLinkFlow!,
  setLinkCurrent!,

  # Shunt
  getGBShunt,
  getPQShunt,
  updatePQShunt!,

  # ACLineSegment
  get_line_parameters,
  isLinePIModel,
  getLineRXBG,
  getLineRXBG_pu,

  # ProSumer
  isSlack,
  isGenerator,
  isAPUNode,
  isRegulating,
  setQGenReplacement!,
  getQGenReplacement,
  toProSumptionType,
  updatePQ!,
  getPosumerBusIndex,
  setPQResult!,
  evaluate_characteristic,                # Evaluate a voltage-dependent characteristic.
  evaluate_controller,                    # Evaluate a voltage-dependent controller.
  make_characteristic,                    # Create a controller characteristic.
  has_qu_controller,
  has_pu_controller,

  # Network
  addBus!,                                # Add a bus to the network.
  addShunt!,                              # Add a shunt element.
  addACLine!,                             # Add an AC line from its totals in ohm and siemens.
  addACLinePerKm!,                        # Add an AC line from values per km and its length.
  addPIModelACLine!,                      # Add an AC line as a PI model.
  add2WTrafo!,                            # Add a two-winding transformer.
  addPIModelTrafo!,                       # Add a transformer PI model.
  applyTapNameplate!,                     # Declare a transformer's tap-changer nameplate (step size, position band, live position) - the one path importers and hand-built nets share.
  addProsumer!,                           # Add generator/load prosumer data.
  addExternalGrid!,                       # Add an external grid: slack-or-source PF side + native SC feeder data (#299).
  convertSlackToExternalGrid!,            # Replace the marked slack by a non-ideal external-grid source (#299).
  lockNet!,                               # Finalize network topology before solving.
  validate!,                              # Validate network consistency.
  hasBusInNet,
  addBusGenPower!,
  addBusLoadPower!,
  setNodeVoltage!,
  setNodeAngle!,
  getNetOrigBusIdx,
  geNetBusIdx,
  setNetBranchStatus!,
  getNetBranch,
  getNetBranchNumberVec,
  setTotalLosses!,
  getTotalLosses,
  getBusType,
  getEffectiveBusType,
  getBusProsumers,
  refreshBusTypesFromProsumers!,          # Rebuild effective bus types from prosumers.
  get_bus_vn_kV,
  get_vn_kV,
  updateBranchParameters!,
  hasShunt!,
  getShunt!,
  markIsolatedBuses!,
  ensureSlack!,                           # Auto-promote a reference when no slack is registered.
  reference_candidate_rank,               # The one ranking of reference candidates (import, auto_slack, islands).
  setTotalBusPower!,
  setPVBusVset!,                          # Set PV voltage target.
  setQLimits!,                            # Set generator reactive-power limits.
  getNodeVm,
  distributeBusResults!,
  getTotalBusPower,
  getTotalLosses,
  buildVoltageVector,                     # Build complex bus-voltage vector.
  initialVrect,                           # Build the rectangular initial voltage vector.
  buildComplexSVec,                       # Build specified complex power vector.
  buildControlledSVec,                    # Build controlled specified power vector.
  has_voltage_dependent_control,
  addShuntMatpower!,
  normalize_bus_shunt_model,              # Normalize bus-shunt modeling mode.
  bus_shunt_totals_pu,
  log_bus_shunt_model,
  add2WTPIModelTrafo!,
  add3WTPiModelTrafo!,
  showNet,                                # Print a network summary.
  buildQLimits!,                          # Build Q-limit arrays for the solver.
  updateShuntPowers!,
  addLink!,
  setNetLinkStatus!,
  setSwitchStatus!,                       # Open or close a retained switch by its mRID (online switching).
  listSwitches,                           # Retained switches with mRID and status.
  # single-line diagram (1.5.0): the layout of a CGMES DL profile or an SCF
  # sparlectra.layout block, and its drawing
  NetLayout,                              # Diagrams of a network with their drawn objects.
  NetDiagram,                             # One diagram of a layout.
  LayoutItem,                             # One drawn object of a diagram.
  netDiagramSVG,                          # One diagram of net.layout as SVG.
  getNetLinks,
  calcLinkFlowsKCL!,                      # Compute bus-link flows from KCL.
  calcLinkFlowsSE!,                       # W2 link-flow allocation with link measurements (SE phase 3).
  se_view,                                # Static SE view: frozen controllers, shunt releases, link clusters, excluded measurements.
  print_se_view,                          # Formatted se_view report.
  collect_outer_controllers,
  run_control!,                           # Run outer-loop control workflow.
  latest_control_result,
  ControlRunResult,
  addPowerTransformerControl!,            # Add transformer control data.
  addTapController!,                      # Add a tap-controller wrapper.
  clearTapControllers!,
  get_bus_vm_pu,
  get_branch_p_from_to_mw,
  get_branch_q_from_to_mvar,
  buildTapControllerReportRows,
  printTapControllerSummary,
  addMachineVoltageControl!,              # Add a machine remote voltage controller.
  clearMachineControllers!,
  addShuntVoltageControl!,                # Add an SVC-style shunt voltage controller.
  addSeriesReactanceControl!,             # Add a TCSC-like series-reactance controller on a line branch (#297).
  clearSeriesReactanceControllers!,       # Remove all TCSC/SSSC controllers, restoring each branch to its base impedance (#329).
  addUpfcControl!,                        # Register a UPFC: model=:quadrature SSSC+STATCOM composite (#325) or model=:full DC-link-coupled independent-P/Q model (#326).
  clearUpfcFullControllers!,              # Remove all full-UPFC controllers, restoring each branch to its base impedance (#329).
  addHvdcPairControl!,                    # Add a back-to-back HVDC pairing controller on two converter injections (#297).
  addHvdcLink!,                           # Register a Stage-0 HVDC link record on a hand-built net (r0.9.9 result reporting).
  HvdcPairControl,                        # Controller type of the HVDC pair (element rows, isa checks).
  clearHvdcPairControllers!,              # Remove all HVDC pair controllers from a net.
  printHvdcPairControllerSummary,         # Engineering summary of the registered HVDC pairs.
  applyConfiguredControllers!,            # Instantiate controllers declared under control.controllers (#305).
  printSeriesReactanceControllerSummary,  # Engineering-style summary of the registered TCSC controllers.
  printUpfcFullControllerSummary,         # Engineering-style summary of the registered full UPFC controllers (#326).
  printShuntVoltageControllerSummary,     # Engineering-style summary of the registered SVC/MSC shunt controllers.
  clearShuntControllers!,
  controllableElements,                   # Generic controllable-element records of all registered controllers.
  buildMachineControllerReportRows,
  printMachineControllerSummary,

  # remove_functions.jl
  removeBus!,                             # Remove a bus and dependent data.
  removeBranch!,                          # Remove a branch.
  removeACLine!,                          # Remove an AC line.
  removeTrafo!,                           # Remove a transformer.
  removeShunt!,                           # Remove a shunt.
  removeProsumer!,                        # Remove prosumer data.
  clearIsolatedBuses!,                    # Remove isolated imported buses.

  # import.jl
  createNetFromMatPowerFile,              # Import a MATPOWER case file as Net.
  DTFImporter,                            # Native DTF parser and Net builder.
  createNetFromDTFFile,                   # Import a legacy DTF file as Net.
  CGMESImporter,                          # Lean CGMES reader and diagnostics (Stage 0).
  summarizeCGMES,                         # Diagnose a CGMES delivery without building a Net.
  analyzeCGMES,                           # Explain why a delivery cannot import (missing dependencies, unresolved refs).
  createNetFromCGMES,                     # Import a CGMES delivery as Net (Stage 1).
  importCGMES,                            # CGMES import with full result (Net + SC data + report).
  compareWithSV,                          # Compare a solved CGMES import against its SV profile.
  shortCircuitCoverage,                   # Completeness of harvested short-circuit data (#277 input).
  writeCGMESFiles,                        # Export a Net as CGMES EQ+TP+SSH profile files.
  CGMESLineShortCircuit,                  # Optional per-line zero-sequence data for the CGMES export.
  cgmesLineShortCircuitData,              # Harvested zero-sequence line data as writeCGMESFiles input.
  writeCGMESStateProfiles,                # SSH, SV (and TP, DL) of the state of an imported net against the delivered EQ.
  writeCGMESDiagramLayout,                # DL profile from diagram coordinates per mRID.
  printShortCircuitCoverage,              # Readable rendering of the coverage rows.
  dynamicsReportLines,                    # DY section of the CGMES import report (cgmes_import.read_dynamics).
  runShortCircuit!,                       # IEC 60909 balanced Ik'' max/min per fault bus (#277).
  exportSCF,                              # Write a Net as a Sparlectra Case Format file (PGM-compatible, #342).
  net_to_scf,                             # Build the SCF root object of a Net without writing it (#342).
  importSCF,                              # Read a Sparlectra Case Format file into a Net (#342).
  scf_to_net,                             # Build a Net from a parsed SCF root object (#342).
  SCFCase,                                # Typed in-memory form of one SCF document.
  read_scf_json,                          # Read a case file into its typed SCFCase form.
  write_scf_json,                         # Serialize an SCFCase to its canonical file bytes.
  build_net,                              # The one network constructor of the run path over an SCFCase (or the base net of an SCFSeries).
  net_to_scfcase,                         # The typed case a Net exports as (same keywords as exportSCF).
  FormatAdapter,                          # Abstract input-format adapter contract.
  MatpowerAdapter,                        # MATPOWER adapter: convert_case(mpc) -> SCFCase.
  MatpowerAdapterOptions,                 # Adapter-scope options of the MATPOWER conversion.
  convert_case,                           # Adapter contract: source -> SCFCase.
  matpower_adapter_options,               # MatpowerAdapterOptions from an effective run configuration.
  DTFAdapter,                             # DTF adapter: convert_case(DTFCase) -> SCFCase.
  DTFAdapterOptions,                      # Adapter-scope options of the DTF conversion.
  dtf_adapter_options,                    # DTFAdapterOptions from an effective run configuration.
  CGMESAdapter,                           # CGMES adapter: configured import captured as SCFCase.
  CGMESAdapterOptions,                    # Adapter-scope options of the CGMES conversion.
  cgmes_adapter_options,                  # CGMESAdapterOptions from an effective run configuration.
  cgmes_enrich_case!,                     # Attach the mRID registry and per-component mRIDs to a typed case.
  PGMAdapter,                             # power-grid-model adapter: plain dataset through the shared pipeline.
  PGMAdapterOptions,                      # Contract options of the PGM conversion (none).
  PowsyblAdapter,                         # PowSyBl adapter: IIDM files (.xiidm) read in Julia.
  PowsyblAdapterOptions,                  # Adapter-scope options of the PowSyBl import.
  powsybl_adapter_options,                # PowsyblAdapterOptions from an effective run configuration.
  PowsyblTables,                          # A PowSyBl table bundle in memory (one NamedTuple of columns per table).
  read_powsybl_bundle,                    # Read a .powsybl bundle directory.
  write_powsybl_bundle,                   # Write a .powsybl bundle directory.
  build_net_from_powsybl,                 # Build a Net from PowSyBl tables, with the import report.
  PowsyblImportReport,                    # Counts, skipped elements, slack decisions and notices of a PowSyBl import.
  format_powsybl_report,                  # The console block of a PowSyBl import report.
  PatchOp,                                # One scenario patch operation on an SCF component id.
  Scenario,                               # Named, weighted, ordered patch list.
  ScenarioSet,                            # Scenario vector plus N-1 mode, exclusions and event classes.
  scenario_from_case,                     # The scenario form of a contingency case (one status op per element).
  ScenarioIndex,                          # SCF id to component class and internal index, from the typed case.
  validate_scenarios,                     # Load-time validation with scenario name and op index in every error.
  expand_scenarios,                       # Expand the N-1 modes and event classes through the generators.
  scf_case_scenarios,                     # The scenario set a typed case carries (the scenarios block).
  scenario_set_dict,                      # Document form of a scenario set.
  scenario_set_from_dict,                 # Read a sparlectra.scenarios block.
  UndoLog,                                # Reversible record of one apply!.
  apply!,                                 # Apply patch operations to a working copy with an undo log.
  restore!,                               # Replay the undo log in reverse; the copy returns to the base bitwise.
  runScenarios!,                          # Evaluate a scenario set on the engine; N-1 status ops match runContingencies! exactly.
  ScenarioResult,                         # ContingencyResult surface plus screened flag and screening estimate.
  InjectionScenarios,                     # N load-scaling scenarios of one network (factor per bus and scenario).
  random_load_scenarios,                  # Seeded random load factors per bus, uniform in a band around 1.
  load_ramp_scenarios,                    # One load factor for all buses, rising over N steps (QSTS stand-in).
  runInjectionBatch,                      # Solve N injection scenarios, Q limits off, on the CPU threads or the GPU.
  InjectionBatchResult,                   # States, convergence, iterations and Q-limit report per scenario.
  start_batch_processes!,                 # Start the worker processes of the process batch (pool lives across batches).
  stop_batch_processes!,                  # Stop the worker processes of the process batch.
  batch_process_ids,                      # Process ids of the running batch workers.
  with_gc_paused,                         # Run a function with the GC paused as a run (runtime.gc_pause).
  gc_pause_status,                        # Active runs, guard limit and collections of the GC pause.

  # scf_series.jl (SCF time series for QSTS: base case plus one delta per step, one zip)
  SCFSeries,                              # A series in memory: base case, series index, steps and their patch ops.
  SCFSeriesStep,                          # One step: number, ISO 8601 UTC timestamp, axis label.
  read_scf_series,                        # Read and check a series zip (series.json, base.scf.json, delta.csv).
  write_scf_series,                       # Write a series zip, compressed, with deterministic entries.
  is_scf_series,                          # Whether a file is a series zip, by content.
  scf_case_config,                        # The dotted configuration overrides a case file carries (#342).
  scf_is_case_config_key,                 # Whether a configuration key describes the case or the installation (#342).
  scf_case_studies,                       # The short-circuit study definition of a case file (#342).
  scf_extra_names,                        # Component id to reference name, so study blocks can be resolved against a network (#342).
  scf_validate_dataset,                   # File-level validation of a parsed case file, without building the network (#342).
  scf_fault_nodes,                        # The buses a case file's PGM fault rows point at (#342).
  ShortCircuitResult,                     # Result type of runShortCircuit! (safety-flagged rows).

  # qsts_snapshots.jl, qsts_metrics.jl, qsts_sequential.jl (QSTS: mode A every step on its own,
  # mode B the steps in order with the controller state carried; long result format)
  runQsts,                                # Run an SCF series or a CGMES series union (qsts.mode = snapshots), or SCF series in order (qsts.mode = sequential).
  QstsResult,                             # Result of runQsts: base and step infos, elements, values per bus, branch, controller and step, switching, metrics, notes.
  QstsStepInfo,                           # One solve of a snapshot run: status, controller status, iterations, frozen buses, references.
  QstsElements,                           # Addresses, names, nominal voltages and ratings of the buses and branches, and the controllers of a sequential run.
  QstsSVReference,                        # SV state of one snapshot, the reference of the SV comparison of a snapshot run.
  QSTS_BUS_QUANTITIES,                    # Quantity names per bus of the long format, in array order.
  QSTS_BRANCH_QUANTITIES,                 # Quantity names per branch of the long format, in array order.
  QSTS_STEP_QUANTITIES,                   # Quantity names per step of the long format, in array order.
  QSTS_CONTROLLER_QUANTITIES,             # Quantity names per tap and bank controller of a sequential run, in array order.
  qstsSwitching,                          # Tap and bank moves of a sequential run (step, element, old, new, steps, trigger) as a column table.
  qstsMetrics,                            # Metrics of a sequential run (switch counts, hunting, violations, loss energy) as a column table.
  QstsEventList,                          # The events of a sequential run (step, element, open/close/in/out) with their CSV lines.
  readQstsEvents,                         # Read an event list CSV step,element_id,action,value with the line in every error.
  qstsEventSeries,                        # A series from an event list, on an SCF case or a CGMES union, for a sequential run.
  CGMESEventSeries,                       # An event series on a CGMES union (template, full delta per step, event source).
  qstsChart,                              # One quantity of one element of a QSTS result as an SVG time series chart with its band.
  QstsChart,                              # The chart of qstsChart: values, band and the SVG text; shows as image/svg+xml.
  qstsLongTable,                          # Long format (step, element_id, quantity, value) as a column table.
  qstsValues,                             # One quantity of one element over all steps, NaN in gaps.
  writeQstsResults,                       # Write values, steps and elements as CSV plus the manifest of a snapshot run.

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
  NativeShortCircuitData,                 # Native SC source container on Net (filled by addExternalGrid!, #299).
  printShortCircuitResult,                # Pretty-printer for ShortCircuitResult (CSV via the service run).
  _createDict,

  # exportMatPower.jl
  writeMatpowerCasefile,                  # Export a network as MATPOWER case file.

  # equicircuit.jl
  calcComplexRatio,
  calcSkewAngleTap,
  calcTapImpedanceCorrectionFactor,       # Tap-changer impedance-correction factor (central model).
  calcTapCorrectedRX,                     # Apply the tap-changer impedance correction to R/X.
  calcRatioTapCorrection,                 # Ratio-tap correction factor for the :neutral_relative convention.
  calcRatioTapRange,                      # Ratio-terms tap range (tap_min, tap_max, tap_step).
  calcPhaseTapFraction,                   # CGMES phase-tap-changer n-n0 tap fraction.
  calcPhaseTapAngleRatio,                 # CGMES phase-tap-changer effective ratio/shift/regulating vector.
  tap_changer_kind,                       # Source tap-changer name to Sparlectra kind (one table for every importer and exporter).
  TAP_CHANGER_KIND_TABLE,
  calcPhaseTapReactance,                  # CGMES phase-tap-changer series-reactance dependence on tap angle.
  calcPhaseTapTable,                      # Tabular phase-tap-changer exact lookup (overrides formulas).
  calcNeutralU,
  electricalIslandComponents,             # Island decomposition counting closed links as connections.
  electricalIslandOfBus,                  # Bus -> electrical island number.
  createYBUS,                             # Build the network admittance matrix.
  adjacentBranches,
  toPU_RXBG,
  fromPU_RXBG,
  branchFlow_pu,                          # Compute branch flow in per unit.

  # nbi.jl

  # jacobian.jl
  runpf!,                                 # Run the classic Newton-Raphson PF solver.

  # jacobian_full.jl

  # condition_number.jl
  condestJacobian,                        # Hager 1-norm condition estimate for NR Jacobians.
  reportCondition,                        # Print condition estimate with digits-lost verdict.

  # limits.jl
  printQLimitLog,
  printPVQLimitsTable,                    # Print PV Q-limit diagnostics.
  printFinalLimitValidation,              # Print final Q-limit validation.
  qvCharacteristicViolations,             # Generators at a Q-limit on the wrong voltage side (non-physical solution).
  classify_final_q_limits,                # The final Q-limit check every enforcement mode ends with (two thresholds).
  final_q_check_line,                     # That check in one line (text report, run.log, metadata, result page).
  printQVCharacteristicCheck,             # Print that check; part of the result print and the run report.
  qlimitStabilityReport,                  # Stability conditions (6)/(7) of Zhao et al. at every voltage-regulated bus.
  qlimit_stability_line,                  # That check in one line (result print, run.log, metadata, result page).
  printQLimitStabilityLine,               # Print that line; part of the result print.
  validate_q_limit_signs!,                # Validate Q-limit sign conventions.
  logQLimitHit!,
  lastQLimitIter,
  getQLimits_pu,
  logQLimitHit!,
  lastQLimitIter,
  resetQLimitLog!,                        # Clear Q-limit event log.
  pv_hit_q_limit,
  has_q_limits,
  active_set_q_limits!,                   # Apply active-set PV/PQ Q-limit logic.

  # losses.jl
  calcNetLosses!,                         # Compute total network losses.

  # results.jl
  ACPFlowReport,
  buildACPFlowReport,                     # Build structured AC PF report.
  printACPFlowResults,                    # Print AC PF result report.
  printProsumerResults,

  # powerflow_dc/: standalone DC power flow (MATPOWER rundcpf/makeBdc equivalent).
  rundcpf!,                               # Solve standalone DC power flow; optional AC-NR seeding via seed_ac_start.
  DcPowerFlowConfig,                      # power_flow.dc.* configuration.
  DcPowerFlowReport,                      # Structured DC PF report (angles + lossless branch flows).
  buildDcPowerFlowReport,                 # Build structured DC PF report.
  printDcPowerFlowResults,                # Print DC PF result report.
  dc_pf_status,                           # Most recent DC PF status for a network.
  solve_dc_powerflow,                     # Core linear DC PF solve (theta, Pf, Pt, slack injection).
  assemble_dc_bbus,                       # MATPOWER makeBdc-equivalent B' + phase-shift injection assembly.

  # Configuration-driven framework runner.
  run_sparlectra,                         # Preferred public import/control/solve/output workflow.
  run_sparlectra_cases,                   # Run configured MATPOWER cases sequentially.
  run_acpflow,                            # Thin AC power-flow alias for run_sparlectra.
  SparlectraRunResult,                    # Stable typed framework-run result.
  GUI_EDITABLE_CONFIG_KEYS,               # Controlled allowlist for GUI configuration overrides.
  validate_gui_config_overrides,          # Validate and nest dotted GUI configuration overrides.
  run_matpower_case,                      # Run a MATPOWER case through the high-level workflow.

  # solver_core.jl
  calc_injections,                        # Compute complex bus injections.
  calc_currents,                          # Compute bus currents.
  solve_linear,
  solve_sparse_system,                    # Solve a sparse linear system.
  UmfpackReuseNewtonContext,              # Reusable UMFPACK lu! factorization context for the rectangular Newton step.
  solve_newton_factorized!,               # Analyze/refactor solve (UMFPACK lu! reuse) with shared fallback chain.
  build_pos_map,
  slack_elimination_indices,
  extract_bus_types_and_vset,             # Extract solver bus types and V targets.
  build_qload_pu,
  build_voltage_vector,                   # Build solver voltage vector.
  compute_sbus_and_totals,                # Build Sbus and aggregate P/Q totals.

  # measurements.jl / state_estimation.jl
  MeasurementType,
  Measurement,
  measurementStdDevs,
  measurementSigmaFloors,                 # Per-type sigma floors for relative-sigma measurement generation.
  generateMeasurementsFromPF,             # Generate synthetic SE measurements from PF.
  setMeasurementsFromPF!,                 # Replace measurements from PF results.
  addMeasurementNoise!,                   # Perturb the measurement values a net already holds, without a power flow (an ideal set becomes a realistic one).
  addMeasurement!,
  addVmMeasurement!,                      # Add voltage-magnitude measurement.
  addVaMeasurement!,                      # Add PMU voltage-angle measurement.
  addPmuPhasorMeasurement!,               # Add PMU voltage phasor (Vm + Va pair).
  addPinjMeasurement!,                    # Add active-power injection measurement.
  addQinjMeasurement!,                    # Add reactive-power injection measurement.
  addPflowMeasurement!,                   # Add active branch-flow measurement.
  addQflowMeasurement!,                   # Add reactive branch-flow measurement.
  addImagMeasurement!,                    # Add current-magnitude measurement (ampere, auxiliary): branch or shunt-bay variant (SE phases 1/2).
  addIaMeasurement!,                      # Add PMU current-phasor angle measurement (degrees, alpha-referenced like VaMeas).
  addCurrentPhasorMeasurement!,           # Add a full PMU current phasor as the ImagMeas + IaMeas pair.
  setTapEstimation!,                      # Release transformer tap changers as SE states (state = electrical step).
  calcMachineTrafoTapFromSE,              # Back-calculate a machine (GSU) transformer tap after an SE (mutually exclusive with a release).
  validate_topology,                      # Stage-1 topology pre-checks (advisory: findings only, never a mutation).
  test_topology_hypotheses,               # Stage-3 status-toggle hypothesis test on working copies (recommendations only).
  addShuntQMeasurement!,                  # Add shunt-bay reactive-power measurement (MVar; SE phase 2 case A).
  deriveShuntPseudoMeasurements!,         # Derive ShuntQ pseudo-measurements from bay current plus Vm (SE phase 2 case B).
  writeMeasurementsCSV,                   # Write net.measurements in the CSV v1 layout (input of convertMeasurementsV1; the v1 reader was removed in 0.50.0).
  # measurement table (several snapshots per file, keys resolved through a
  # MeasurementKeyIndex: cgmesMeasurementKeys for mRIDs, nameMeasurementKeys
  # for element names)
  MeasurementRow,                         # One row of a measurement table, with its format problem if any.
  MeasurementKeyIndex,                    # Resolution of terminal, node and Analog keys (mRIDs or names) to network locations.
  MeasurementTarget,                      # Where a terminal mRID points (branch end, injection, shunt, not modelled).
  MeasurementSet,                         # The SE measurements of one timestamp, with counts and problem rows.
  MeasurementTableImport,                 # All sets of a table plus the rows no set could take.
  readMeasurementTable,                   # Read a measurement table (rows with format problems are kept, not dropped).
  readMeasurementTable!,                  # Read a measurement table into net.measurements (import plus apply of one set).
  writeMeasurementTable,                  # Write rows as a measurement table.
  isMeasurementTable,                     # True when a file carries the measurement-table version line and header (decided by content).
  importMeasurementTable,                 # Resolve table rows into one MeasurementSet per timestamp.
  applyMeasurementSet!,                   # Put a MeasurementSet into net.measurements.
  measurementImportReport,                # Plain-text import report (counts per set and every problem row).
  cgmesMeasurementKeys,                   # Key index of a CGMES import for importMeasurementTable.
  nameMeasurementKeys,                    # Key index of element names (bus, <branch>:from/:to, prosumer, shunt) for a case without CGMES.
  generateMeasurementTableFromSV,         # Synthetic measurement table from the SV profile of a CGMES delivery.
  generateMeasurementTableFromPF,         # Synthetic measurement table (name keys) from a solved power flow of any net.
  generatePseudoMeasurementTable,         # Pseudo rows (source pseudo;ssh) for loads and generators a measurement table does not observe.
  convertMeasurementsV1,                  # Write the measurement table of a measurement CSV v1 file and its case (same measurements, comments carried over).
  # QSTS series check of CGMES snapshot deliveries (qsts.series.*)
  CGMESSeriesInput,                       # One snapshot (source, model key, time, label) for checkCGMESSeries.
  CGMESSeriesClassDiff,                   # One class compared between two snapshots (only a, only b, common, renamed, ambiguous, drifted).
  CGMESSeriesPair,                        # Two consecutive snapshots: overlap, churn, time step, split reason.
  CGMESSeriesReport,                      # Snapshots, pairs and series of a series check.
  checkCGMESSeries,                       # Group snapshots by model and time; split where the structure differs.
  printCGMESSeriesReport,                 # Plain-text series report.
  writeCGMESSeriesReport,                 # Series report as CSV.
  # QSTS union network of one series: template plus one delta per snapshot
  CGMESSeriesError,                       # A series that cannot become a union network (named reason).
  CGMESSnapshotDelta,                     # One snapshot as patch ops against the union template.
  CGMESSeriesUnion,                       # Union template, its index, the deltas and the node identity of a series.
  buildCGMESSeriesUnion,                  # Build the union network and the delta of every snapshot.
  compareSnapshotReproduction,            # Check that template plus delta reproduces the direct import of a snapshot.
  QstsConfig,                             # Configuration block qsts.* (run mode, base step, snapshot controls, series check).
  QstsSeriesConfig,                       # Configuration block qsts.series.*.
  runpf_from_se!,                         # Power flow starting from the last SE result (:se_state or :se_snapshot).
  takahashi_diag,                         # Diagonal of inv(A) from a UMFPACK factorization (shared Takahashi recursion).
  takahashi_selected_inverse,             # Selected inverse on the factor pattern (SE diagnostics Omega_ii).
  writeSEStateCSV,                        # Persist the last SE start state as a CSV artifact (SE -> PF chain).
  readSEStateCSV!,                        # Restore an SE start state from CSV and register it for runpf_from_se!.
  setShuntEstimation!,                    # Release a shunt susceptance as an estimator state (SE phase 2 case A).
  findPassiveBuses,
  addZeroInjectionMeasurements!,          # Add zero-injection constraints.
  SEResult,
  runse!,                                 # Run weighted least-squares state estimation.
  numeric_rank,
  runse_diagnostics,                      # Run SE diagnostics.
  validate_measurements,
  summarize_se_diagnostics,
  print_se_diagnostics,
  numerical_observable,
  structural_observable,
  numerical_row_redundant,
  structural_row_redundant,
  evaluate_observability_matrix,
  evaluate_local_observability_matrix,
  evaluate_global_observability,          # Evaluate global SE observability.
  evaluate_weak_observability,            # Weak class of a measurement set at the stored (or estimated) state.
  identify_observable_islands,            # Observable islands, unobservable branches and rank deficit of a measurement set.
  print_observable_islands,               # REPL printout of the observable islands.
  restore_observability,                  # Replacement values from the schedule that close the rank deficit of a not-observable set.
  suggest_measurement_placement,          # Meter or PMU locations, step by step, until a set is observable or has no critical row.
  print_measurement_placement,            # REPL printout of the placement steps.
  runse_multi_area!,                      # Multi-area state estimation, two-level method (areas estimate, a coordinator joins the borders).
  area_partition,                         # Areas, tie branches and border buses of a net for the multi-area estimation.
  AreaPartition,                          # Result type of area_partition.
  MultiAreaSEResult,                      # Result type of runse_multi_area!.
  read_area_list,                         # Area list file (bus name, area) for area_partition.
  runse_multi_area_diagnostics,           # Bad-data elimination for the multi-area estimation (exact normalized residuals over all areas).
  measurement_jacobian,                   # Labeled measurement Jacobian H (rows/cols described) for matrix reports.
  evaluate_local_observability,           # Evaluate local SE observability.

  # rectangular network solver
  runpf_rectangular!,                     # Run rectangular complex-state NR PF.
  mismatch_rectangular,                   # Compute rectangular PF mismatch vector.
  project_rectangular_start,              # Build/select rectangular start candidate.

  # External solver interface
  PFModel,
  PFSolution,
  AbstractExternalSolver,
  buildPfModel,                           # Build external PF solver model.
  mismatchInf,                            # Compute infinity-norm mismatch.
  applyPfSolution!,                       # Apply an external PF solution to Net.
  solvePf,                                # Solve through an external solver interface.
  runpf_external!,                        # Run PF via external solver interface.
  apslf_solver,                           # Constructor for the AnalyticLoadFlow.jl-backed analytic power-series solver.
  ApslfSolver,                            # The solver type itself (analytic power series with optional Pade evaluation and NR polishing).
  ensure_casefile                         # Resolve or fetch a case file.


# ---------------------------------------------------------------------------
# Include order: four blocks with a fixed direction of
# dependency, core -> adapters -> api -> webui. No file of an earlier
# block references a later block at DEFINITION time; runtime calls flow
# forward only through function names resolved at call time. Within each
# block the relative order of the previous layout is preserved, and the
# load-bearing adjacency comments travel with their lines.
# ---------------------------------------------------------------------------

# --- core: types, configuration, network model, solvers, SE, SC, N-1 ------
include("performance_profile.jl")
# session facts (abort hook, session kind) and the CSV writers: library
# code depends on both, so they sit ahead of every consumer
include("session.jl")
# the GC pause of a run (runtime.gc_pause); its macro wraps runpf! below
include("gc_pause.jl")
include("config/yamlparams.jl")
include("controller/control_framework.jl")
include("config/configuration.jl")
include("csv_output.jl")
include("result_csv.jl")
# configuration resolution (the precedence chain) lives with the
# configuration it resolves
include("config/config_overrides.jl")
include("component.jl")
include("lines.jl")
include("transformer.jl")
include("tap_changer_kinds.jl")
include("dynamic_data.jl")
include("prosumer.jl")
include("node.jl")
include("branch.jl")
include("link.jl")
include("shunt.jl")
# Native short-circuit source container (issue #299), must precede
# network.jl because Net carries a typed sc_sources field.
include("shortcircuit/native_sc_data.jl")
# HVDC link record: must precede network.jl for the same reason (typed
# hvdcLinks field); the pair controller itself loads later.
include("hvdc_link.jl")
include("netlayout.jl")
include("network.jl")
include("synthetic/synthetic_grids.jl")
include("controller/tap_control.jl")
include("controller/machine_control.jl")
include("controller/shunt_control.jl")
include("controller/series_reactance_control.jl")
# the UPFC composite registers a series plus a machine controller, so it
# loads after both device files
include("controller/upfc_control.jl")
# the full UPFC (#326) is a single multi-actuator controller; addUpfcControl!
# forwards to it for model = :full (resolved at call time, so include order
# after upfc_control.jl is fine)
include("controller/upfc_full_control.jl")
include("controller/hvdc_pair_control.jl")
include("controller/controller_config.jl")
include("busdata.jl")
include("equicircuit.jl")
include("limits.jl")
include("losses.jl")
include("netlayout_svg.jl")
include("numerics/condition_number.jl")
include("results.jl")
include("adapters/scf/scf.jl")
include("acpflow/acpflow.jl")
include("acpflow/island_diagnostics.jl")
include("remove_functions.jl")
include("acpflow/solver_core.jl")
# Rectangular power-flow helper layers. Keep dependency order:
# factorized linear-solver backend -> core equations -> voltage helpers -> Jacobian builders -> Newton step -> diagnostics/start/result helpers -> solver loop.
# The factorized backend comes first: it only depends on solve_sparse_system from
# solver_core.jl (its fallback chain) and is referenced by the Newton step.
include("powerflow_rectangular/rectangular_factorized_solver.jl")
include("powerflow_rectangular/rectangular_compute_backend.jl")
include("powerflow_rectangular/rectangular_power_mode.jl")
include("powerflow_rectangular/rectangular_distributed_slack.jl")
include("powerflow_rectangular/rectangular_core_equations.jl")
include("powerflow_rectangular/rectangular_voltage_helpers.jl")
include("powerflow_rectangular/rectangular_jacobian_builders.jl")
include("powerflow_rectangular/rectangular_newton_step.jl")
include("powerflow_rectangular/rectangular_standalone_solver.jl")
include("powerflow_rectangular/rectangular_wrong_branch.jl")
include("powerflow_rectangular/rectangular_start_projection.jl")
include("powerflow_rectangular/rectangular_result_updates.jl")
include("powerflow_rectangular/rectangular_voltage_setpoints.jl")
include("powerflow_rectangular/rectangular_qlimit_trace.jl")
include("powerflow_rectangular/rectangular_qlimit_trace_logging.jl")
include("powerflow_rectangular/rectangular_qlimit_vset_adjustment.jl")
include("powerflow_rectangular/rectangular_qlimit_guard.jl")
include("powerflow_rectangular/rectangular_qlimit_iteration.jl")
include("powerflow_rectangular/rectangular_qlimit_outer_loop.jl")
include("powerflow_rectangular/current_iteration_start.jl")
include("powerflow_rectangular/rectangular_status_workspace.jl")
include("powerflow_rectangular/rectangular_finalization.jl")
include("powerflow_rectangular/rectangular_final_status.jl")
include("powerflow_rectangular/rectangular_diagnostics.jl")
include("powerflow_rectangular/ac_islands.jl")
include("powerflow_rectangular/rectangular_device_newton.jl")
include("powerflow_rectangular/rectangular_network_solver.jl")
# Standalone DC power flow (rundcpf!). Reuses solver_core.jl's shared
# slack-reduction helper and powerflow_rectangular/ac_islands.jl's island
# detection; does not hook into the AC Newton orchestration loop above.
include("powerflow_dc/dc_bmatrix.jl")
include("powerflow_dc/dc_solve.jl")
include("powerflow_dc/dc_status_workspace.jl")
include("powerflow_dc/dc_network_solver.jl")
include("powerflow_dc/dc_report.jl")
include("acpflow/solver_interface.jl")
# the AnalyticLoadFlow.jl adapter: a package extension while that package was
# a weak dependency, a normal part of the module since it became a required one
include("acpflow/apslf_solver.jl")
include("stateestimation/measurements.jl")
include("stateestimation/measurement_table.jl")
include("stateestimation/measurement_convert.jl")
include("numerics/takahashi.jl")
include("stateestimation/tap_changer_data.jl")
include("stateestimation/tap_estimation.jl")
include("stateestimation/state_estimation.jl")
include("stateestimation/measurement_placement.jl")
include("stateestimation/multi_area.jl")
include("stateestimation/topology_validation.jl")
# IEC 60909 balanced short-circuit evaluation (issue #277). Consumes
# Net + the CGMES short-circuit harvest; reuses the equicircuit branch
# helpers and the AC-island decomposition, the PF solver stays untouched.
include("shortcircuit/short_circuit.jl")
# N-1 contingency batch API (multi-core Phase 4): needs the rectangular
# solver, remove functions, island detection, and the parallel runtime
# helpers included above.
include("contingency/names.jl")
include("contingency/contingency.jl")
include("contingency/events.jl")
# model flow at a branch terminal and per-island angle alignment against an
# SV state: shared by compareWithSV and the QSTS snapshot comparison
include("sv_compare_core.jl")
include("scenario/patch.jl")
include("scenario/apply.jl")
include("scenario/engine.jl")
include("scenario/process_pool.jl")
# the injection batch (load scaling scenarios, CPU and GPU path)
include("scenario/injection_batch.jl")
include("adapters/scf/scf_series.jl")
# QSTS mode A and the result format; before the adapters, whose series union holds the SV reference type
include("qsts/qsts_snapshots.jl")
# QSTS mode B: metrics, the sequential run and the event list
include("qsts/qsts_metrics.jl")
include("qsts/qsts_sequential.jl")
include("qsts/qsts_events.jl")
include("qsts/qsts_chart.jl")

# --- adapters: format readers, converters, the registry --------------------
include("adapters/matpower/MatpowerIO.jl")
include("adapters/matpower/createnet_powermat.jl")
include("adapters/dtf/DTFImporter.jl")
include("adapters/cgmes/CGMESImporter.jl")
import .CGMESImporter: summarizeCGMES, createNetFromCGMES, importCGMES, compareWithSV, cgmesMeasurementKeys, generateMeasurementTableFromSV, CGMESSeriesInput, CGMESSeriesClassDiff, CGMESSeriesPair, CGMESSeriesReport, checkCGMESSeries, printCGMESSeriesReport, writeCGMESSeriesReport, CGMESSeriesError, CGMESSnapshotDelta, CGMESSeriesUnion, buildCGMESSeriesUnion, compareSnapshotReproduction, analyzeCGMES, shortCircuitCoverage, printShortCircuitCoverage, writeCGMESFiles, CGMESLineShortCircuit, cgmesLineShortCircuitData, writeCGMESStateProfiles, writeCGMESDiagramLayout, dynamicsReportLines
include("adapters/cgmes/glue.jl")
include("adapters/cgmes/qsts_glue.jl")
include("adapters/matpower/exportMatPower.jl")
include("adapters/adapters.jl")
include("import/case_import.jl")
include("adapters/matpower/FetchMatpowerCase.jl")
using .FetchMatpowerCase: ensure_casefile, large_cases_dir
include("adapters/matpower/matpower_runner.jl")

# the service layer, the Web UI and the sysimage build live in the
# application package under app/; the core knows nothing of them
include("build/precompile.jl")

# Runs on every load, native session and sysimage alike. The one check here
# is the AnalyticLoadFlow version (APSLF_MIN_VERSION in
# acpflow/apslf_solver.jl): Julia does not test a Manifest against the
# Project.toml compat, so this is the place that refuses an outdated
# environment before it computes anything.
function __init__()
  check_apslf_version()
  return nothing
end
#! format: on
end # module Sparlectra
