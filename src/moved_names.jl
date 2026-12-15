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

# file: src/moved_names.jl
# purpose: the names that left the top level of Sparlectra in 2.0.0 and where
#          they are now. Registered in __init__ as an UndefVarError hint: a
#          call of a moved name says which package to load, a renamed one
#          names its new spelling. The table names packages only, no format
#          internals; it can go one major version later.

# moved to another package (the package to add and load)
const MOVED_NAMES = Dict{Symbol,Symbol}(
  :CGMESAdapter => :SparlectraAdapters,
  :CGMESAdapterOptions => :SparlectraAdapters,
  :CGMESEventSeries => :SparlectraAdapters,
  :CGMESImportConfig => :SparlectraAdapters,
  :CGMESImporter => :SparlectraAdapters,
  :CGMESLineShortCircuit => :SparlectraAdapters,
  :CGMESSeriesClassDiff => :SparlectraAdapters,
  :CGMESSeriesError => :SparlectraAdapters,
  :CGMESSeriesInput => :SparlectraAdapters,
  :CGMESSeriesPair => :SparlectraAdapters,
  :CGMESSeriesReport => :SparlectraAdapters,
  :CGMESSeriesUnion => :SparlectraAdapters,
  :CGMESSnapshotDelta => :SparlectraAdapters,
  :CGMES_AREA_SOURCE_VALUES => :SparlectraAdapters,
  :CGMES_HVDC_MODE_VALUES => :SparlectraAdapters,
  :CGMES_PLACEHOLDER_GUARDS_VALUES => :SparlectraAdapters,
  :CGMES_START_VALUES_VALUES => :SparlectraAdapters,
  :DTFAdapter => :SparlectraAdapters,
  :DTFAdapterOptions => :SparlectraAdapters,
  :DTFImporter => :SparlectraAdapters,
  :FetchMatpowerCase => :SparlectraAdapters,
  :FormatAdapter => :SparlectraAdapters,
  :MATPOWER_AUTO_PROFILE_VALUES => :SparlectraAdapters,
  :MATPOWER_COMPARE_VOLTAGE_REFERENCE_VALUES => :SparlectraAdapters,
  :MATPOWER_DCLINE_MODE_VALUES => :SparlectraAdapters,
  :MATPOWER_PV_VOLTAGE_SOURCE_VALUES => :SparlectraAdapters,
  :MATPOWER_RATIO_VALUES => :SparlectraAdapters,
  :MATPOWER_SHIFT_UNIT_VALUES => :SparlectraAdapters,
  :MatpowerAdapter => :SparlectraAdapters,
  :MatpowerAdapterOptions => :SparlectraAdapters,
  :MatpowerExportConfig => :SparlectraAdapters,
  :MatpowerIO => :SparlectraAdapters,
  :MatpowerImportConfig => :SparlectraAdapters,
  :PGMAdapter => :SparlectraAdapters,
  :PGMAdapterOptions => :SparlectraAdapters,
  :POWSYBL_HVDC_MODE_VALUES => :SparlectraAdapters,
  :POWSYBL_REMOTE_REGULATION_VALUES => :SparlectraAdapters,
  :PowsyblAdapter => :SparlectraAdapters,
  :PowsyblAdapterOptions => :SparlectraAdapters,
  :PowsyblImportConfig => :SparlectraAdapters,
  :PowsyblImportReport => :SparlectraAdapters,
  :PowsyblTables => :SparlectraAdapters,
  :_cgmes_delivery_paths => :SparlectraAdapters,
  :_createDict => :SparlectraAdapters,
  :_measurement_key_index => :SparlectraAdapters,
  :analyzeCGMES => :SparlectraAdapters,
  :apply_auto_profile_level => :SparlectraAdapters,
  :buildCGMESSeriesUnion => :SparlectraAdapters,
  :build_net_from_powsybl => :SparlectraAdapters,
  :cgmesLineShortCircuitData => :SparlectraAdapters,
  :cgmesMeasurementKeys => :SparlectraAdapters,
  :cgmes_adapter_options => :SparlectraAdapters,
  :cgmes_enrich_case! => :SparlectraAdapters,
  :checkCGMESSeries => :SparlectraAdapters,
  :comment => :SparlectraAdapters,
  :compareSnapshotReproduction => :SparlectraAdapters,
  :compareWithSV => :SparlectraAdapters,
  :configured_matpower_cases => :SparlectraAdapters,
  :convert_case => :SparlectraAdapters,
  :createNetFromCGMES => :SparlectraAdapters,
  :createNetFromDTFFile => :SparlectraAdapters,
  :createNetFromMatPowerFile => :SparlectraAdapters,
  :dtf_adapter_options => :SparlectraAdapters,
  :dynamicsReportLines => :SparlectraAdapters,
  :ensure_casefile => :SparlectraAdapters,
  :format_powsybl_report => :SparlectraAdapters,
  :generateMeasurementTableFromSV => :SparlectraAdapters,
  :importCGMES => :SparlectraAdapters,
  :large_cases_dir => :SparlectraAdapters,
  :matpower_adapter_options => :SparlectraAdapters,
  :matpower_export_config => :SparlectraAdapters,
  :matpower_import_auto_profile => :SparlectraAdapters,
  :matpower_import_config => :SparlectraAdapters,
  :powsybl_adapter_options => :SparlectraAdapters,
  :printCGMESSeriesReport => :SparlectraAdapters,
  :printShortCircuitCoverage => :SparlectraAdapters,
  :read_powsybl_bundle => :SparlectraAdapters,
  :run_matpower_case => :SparlectraAdapters,
  :run_sparlectra_cases => :SparlectraAdapters,
  :shortCircuitCoverage => :SparlectraAdapters,
  :summarizeCGMES => :SparlectraAdapters,
  :writeCGMESDiagramLayout => :SparlectraAdapters,
  :writeCGMESFiles => :SparlectraAdapters,
  :writeCGMESSeriesReport => :SparlectraAdapters,
  :writeCGMESStateProfiles => :SparlectraAdapters,
  :writeMatpowerCasefile => :SparlectraAdapters,
  :write_matpower_import_auto_profile => :SparlectraAdapters,
  :write_powsybl_bundle => :SparlectraAdapters,
  :WebUIConfig => :SparlectraApp,
  :WEBUI_REMOTE_MODES => :SparlectraApp,
  :_self_check_forced_overrides => :SparlectraApp,
)

# moved into the provisional submodule Sparlectra.Batch (SparlectraBatch from 2.1.0)
const BATCH_NAMES = Set{Symbol}([
  :ContingencyCase,
  :ContingencyNames,
  :ContingencyReport,
  :ContingencyResult,
  :InjectionBatchResult,
  :InjectionScenarios,
  :OverloadRecord,
  :QstsChart,
  :ScenarioResult,
  :applyContingencyWeights,
  :batch_process_ids,
  :buildContingencyReport,
  :contingency_names,
  :expand_scenarios,
  :generateBranchPairs,
  :generateBusbarEvents,
  :generateContingenciesFromFOR001,
  :generateCorrelatedEvents,
  :generateDoubleCircuits,
  :generateLinkOutages,
  :generateN1Branches,
  :generateN1Generators,
  :generateNameGroups,
  :generateSubstationEvents,
  :load_ramp_scenarios,
  :printContingencyReport,
  :printContingencyResults,
  :qstsChart,
  :qstsLongTable,
  :qstsMetrics,
  :qstsSwitching,
  :qstsValues,
  :random_load_scenarios,
  :readContingencyWeightsCSV,
  :runContingencies!,
  :runInjectionBatch,
  :runScenarios!,
  :scenario_from_case,
  :start_batch_processes!,
  :stop_batch_processes!,
  :writeContingencyResultsCSV,
  :writeQstsResults,
])

# renamed in 2.0.0 (old name => new name)
const RENAMED_NAMES = Dict{Symbol,Symbol}(
  :_detect_case_format => :detect_case_format,
  :detect => :can_import_case,
  :options_type => :case_import_options_type,
  :registerLayoutRenderer! => :register_layout_renderer!,
  :layoutRenderer => :layout_renderer,
  :layoutItemInfo => :layout_item_info,
  # internal accessors that SparlectraAdapters and SparlectraApp call across
  # the package boundary: declared public without the underscore. Not listed
  # in docs/src/migration_2_0.md, the names were never part of the API.
  :_branch_terminal_state => :branch_terminal_state,
  :_effective_tap_changers => :effective_tap_changers,
  :_measurement_key => :measurement_key,
  :_tap_s_from_branch => :tap_s_from_branch,
  :_tap_set_ratio_shift => :tap_set_ratio_shift,
)

# The hint appended to an UndefVarError of a moved or renamed name, raised in
# Sparlectra itself (`Sparlectra.importCGMES`) or in a module that loaded it
# (a bare `importCGMES(...)` after `using Sparlectra`). Other modules keep
# their plain error: a name like `comment` means something else there.
function _moved_name_hint(io::IO, exc::UndefVarError)
  scope = isdefined(exc, :scope) ? exc.scope : nothing
  scope isa Module || return nothing
  (scope === Sparlectra || isdefined(scope, :Sparlectra)) || return nothing
  name = exc.var
  if haskey(MOVED_NAMES, name)
    pkg = MOVED_NAMES[name]
    print(io, "\n`", name, "` is no longer part of Sparlectra since 2.0.0; it is provided by ", pkg,
          ". Add it to the environment and run `using ", pkg, "`.")
  elseif name in BATCH_NAMES
    print(io, "\n`", name, "` is in the submodule Sparlectra.Batch since Sparlectra 2.0.0: run `using Sparlectra.Batch`.")
  elseif haskey(RENAMED_NAMES, name)
    print(io, "\n`", name, "` was renamed to `", RENAMED_NAMES[name], "` in Sparlectra 2.0.0.")
  end
  return nothing
end
