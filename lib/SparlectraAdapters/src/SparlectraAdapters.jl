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

# file: lib/SparlectraAdapters/src/SparlectraAdapters.jl
# purpose: the format adapters of Sparlectra: MATPOWER, DTF, UCTE, PowSyBl, CGMES
#          and PGM import, conversion to SCF and export. Registers its case
#          importers and configuration sections with the core in __init__.
#          The files were part of the module Sparlectra up to 1.5; they work
#          on the core through the internal names imported below.
#! format: off

"""
    SparlectraAdapters

The format adapters of Sparlectra: MATPOWER (`.m`, `.jl`), DTF decks,
PowSyBl (`.xiidm`, `.powsybl` bundles), CGMES deliveries, UCTE-DEF files
(`.uct`) and PGM, each with
its importer, its converter to the Sparlectra Case Format and, where the
format has one, its exporter. `using SparlectraAdapters` registers the
importers with `Sparlectra.import_case` and `run_sparlectra` and the
configuration sections `matpower_import`, `cgmes_import`, `powsybl_import`
and `matpower_export`.
"""
module SparlectraAdapters

using Sparlectra
using Dates
using DelimitedFiles
import EzXML
import ZipArchives
using LinearAlgebra
using Logging
using Printf
import Random
import Scratch
using SHA
using SparseArrays
using TOML
import UUIDs

# BEGIN core internals used by the adapters (generated list, keep sorted)
import Sparlectra: ApslfStartConfig, CaseImporter, 
  DEFAULT_QLIMIT_CONFIG, DEFAULT_SPARLECTRA_CONFIG_PATH, HvdcLink, ImportedCase, Isolated, PQ, 
  SCFApplianceRow, SCFGenericBranchRow, SCFLineRow, SCFLinkRow, SCFNodeRow, SCFParticipationEntry, SCFShuntRow, 
  SCFSlackRole, SCFStartNode, SCFTapChangerRow, SCFTapControllerRow, SCFVoltageRegulatorRow, SETapChanger, 
  SETapChangerSet, SETapPoint, Slack, _EMPTY_CASE_STUDIES, _QstsInput, 
  _QstsRunOptions, _addPIModelACLine_by_idx!, _addPIModelTrafo_by_idx!, apply_config_net_parameters!, 
  _apply_start_modes!, _as_auto_profile_symbol_cfg, _as_bool_cfg, _as_float_cfg, _as_string_cfg, 
  _as_symbol_cfg, _auto_profile_row_value, _auto_timing_mode, _aux_bus_flat_start!, branch_terminal_state, 
  _buildQLimits!, _cgmesOrderedPair, _cgmesTrafoPairKey, _compact_run_summary, _config_flat_difference, 
  _DOCUMENT_CACHE, _cached_document, _apply_tap_positions!, _apply_unit_setpoints!, _apply_branch_parameters!, _parse_switch_position, _validate_switch_positions,
  _config_id_list, _copy_config_with, _copy_model_with, _copy_powerflow_with, _copy_sparlectra_with_powerflow, 
  _copy_start_current_iteration_with, _copy_start_mode_with, _du_tap_split, _flatstart_profile_config, 
  _import_sparlectra_context, _is_aux_node, machine_controllers, _merged_section, _open_terminal_yin, 
  _perf_profile_time!, _perf_timing_seconds, _qsts_check_config, _qsts_event_ops, _qsts_event_record, _raw_get, 
  _record_perf!, _require_benchmark_extension, _run_qsts, _run_qsts_sequential, _run_sparlectra, _scf_int, 
  _scf_stable, _sparlectra_status_row, _tap_r1_band, _tap_r1_model, _tap_r1_position, tap_set_ratio_shift, 
  _tap_step_assumed_export_text, _tap_step_assumed_lines, _tap_step_assumed_text, _validate_allowed_symbol, 
  _validate_nonnegative, _validate_override_type, _validate_positive, append_captured_output_to_logfile, 
  assertPhysicalBranchImpedances, benchmark_trial_seconds, branch_flows, can_import_case, 
  case_import_options_type, cgmesCanonicalMrid, cgmesKeyACLineSegment, cgmesKeyBaseVoltage, 
  cgmesKeyBusEquipment, cgmesKeyEquivalentBranch, cgmesKeyEquivalentBranchTransformer, cgmesKeyLineContainer, 
  cgmesKeyModel, cgmesKeyPowerTransformer, cgmesKeyPowerTransformer3W, cgmesKeyTerminal, 
  cgmesKeyTopologicalNode, cgmesKeyTransformerEnd, cgmesKeyVoltageLevel, cgmesNextBusEquipmentIndex!, 
  cgmesNextParallelIndex!, detect_case_format, emit_performance_summary, format_version, gencost_row_problem, 
  has_symmetric_shunt, new_performance_profile, pi_branch_pu_between_levels, 
  print_runtime_thread_config, qstsEventSeries, register_case_importer!, register_config_section!, 
  runQsts, runShortCircuit!, run_silent_for_benchmark, run_with_output_capture, runtime_thread_status, 
  scf_encode_value, scf_json_parse, scf_json_string, set_branch_shunt_total!, 
  with_powerflow_method
# END core internals

# Download caches (the ENTSO-E CGMES test configurations, MATPOWER cases
# fetched without a target folder) live in scratch spaces of this package, so
# an installed package folder is never written to; `Pkg.gc` removes them with
# the package.
_adapter_scratch_dir(key::AbstractString)::String = Scratch.get_scratch!(@__MODULE__, key)

# the MATPOWER case files of the repository (examples, test cases)
const MPOWER_DIR = normpath(joinpath(@__DIR__, "..", "data", "mpower"))

include("config/adapter_config.jl")
include("config/auto_profile_level.jl")
include("matpower/MatpowerIO.jl")
include("matpower/createnet_powermat.jl")
include("matpower/matpower_start.jl")
include("dtf/DTFImporter.jl")
include("ucte/UCTEImporter.jl")
include("cgmes/CGMESImporter.jl")
import .CGMESImporter: summarizeCGMES, createNetFromCGMES, importCGMES, compareWithSV, cgmesMeasurementKeys, generateMeasurementTableFromSV, CGMESSeriesInput, CGMESSeriesClassDiff, CGMESSeriesPair, CGMESSeriesReport, checkCGMESSeries, printCGMESSeriesReport, writeCGMESSeriesReport, CGMESSeriesError, CGMESSnapshotDelta, CGMESSeriesUnion, buildCGMESSeriesUnion, compareSnapshotReproduction, analyzeCGMES, shortCircuitCoverage, printShortCircuitCoverage, writeCGMESFiles, CGMESLineShortCircuit, cgmesLineShortCircuitData, writeCGMESStateProfiles, writeCGMESDiagramLayout, dynamicsReportLines, condenseImportMessages
include("cgmes/glue.jl")
include("cgmes/qsts_glue.jl")
include("matpower/exportMatPower.jl")
include("adapters.jl")
include("import_context.jl")
include("case_import.jl")
include("matpower/FetchMatpowerCase.jl")
using .FetchMatpowerCase: ensure_casefile, large_cases_dir
include("matpower/matpower_runner.jl")
include("matpower/matpower_batch.jl")
include("registration.jl")
include("precompile.jl")

# BEGIN exports (generated list): the names Sparlectra exported up to 1.5
export CGMESAdapter, CGMESAdapterOptions, CGMESEventSeries, CGMESImporter, CGMESLineShortCircuit, 
  CGMESSeriesClassDiff, CGMESSeriesError, CGMESSeriesInput, CGMESSeriesPair, CGMESSeriesReport, 
  CGMESSeriesUnion, CGMESSnapshotDelta, DTFAdapter, DTFAdapterOptions, DTFImporter, FormatAdapter, 
  MatpowerAdapter, MatpowerAdapterOptions, MatpowerExportConfig, MatpowerImportConfig, PGMAdapter, 
  PGMAdapterOptions, PowsyblAdapter, PowsyblAdapterOptions, PowsyblImportReport, PowsyblTables, _createDict, 
  analyzeCGMES, buildCGMESSeriesUnion, build_net_from_powsybl, cgmesLineShortCircuitData, cgmesMeasurementKeys, 
  cgmes_adapter_options, cgmes_enrich_case!, checkCGMESSeries, compareSnapshotReproduction, compareWithSV, 
  configured_matpower_cases, convert_case, createNetFromCGMES, createNetFromDTFFile, createNetFromMatPowerFile, 
  condenseImportMessages, dtf_adapter_options, dynamicsReportLines, ensure_casefile, format_powsybl_report, 
  generateMeasurementTableFromSV, importCGMES, matpower_adapter_options, matpower_export_config, 
  matpower_import_config, powsybl_adapter_options, printCGMESSeriesReport, printShortCircuitCoverage, 
  read_powsybl_bundle, run_matpower_case, run_sparlectra_cases, shortCircuitCoverage, summarizeCGMES, 
  writeCGMESDiagramLayout, writeCGMESFiles, writeCGMESSeriesReport, writeCGMESStateProfiles, 
  writeMatpowerCasefile, write_powsybl_bundle
# the UCTE-DEF adapter
export UCTEAdapter, UCTEAdapterOptions, UCTEImporter, createNetFromUCTEFile, ucte_adapter_options
# END exports

function __init__()
  _register_adapters!()
  return nothing
end

end # module SparlectraAdapters
