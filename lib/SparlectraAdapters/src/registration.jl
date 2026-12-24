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

# file: lib/SparlectraAdapters/src/registration.jl
# purpose: registration of the adapters with the core: the configuration
#          sections matpower_import, cgmes_import, powsybl_import and
#          matpower_export with their override checks, and the case importers
#          of PowSyBl, CGMES, UCTE, MATPOWER and DTF

# the dotted keys of the adapter sections the Web UI and a case
# configuration file may set (they were part of the core key set up to 1.5)
const _ADAPTER_GUI_KEYS = Dict{Symbol,Vector{String}}(
  :matpower => ["model.auto_profile", "matpower_import.ratio", "matpower_import.shift_sign", "matpower_import.shift_unit",
                "matpower_import.pv_voltage_source", "matpower_import.compare_voltage_reference", "matpower_import.apply_bus_names",
                "matpower_import.apply_branch_names", "matpower_import.apply_branch_kind", "matpower_import.import_for001_contingencies",
                "matpower_import.matpower_dcline_mode"],
  :cgmes => ["cgmes_import.start_values", "cgmes_import.require_boundary", "cgmes_import.infer_base_voltages", "cgmes_import.map_energy_source",
             "cgmes_import.map_power_electronics", "cgmes_import.shunt_control", "cgmes_import.tap_control", "cgmes_import.machine_control", "cgmes_import.read_dynamics",
             "cgmes_import.equivalent_injection_as_source", "cgmes_import.hvdc_mode", "cgmes_import.area_source", "cgmes_import.switch_positions"],
  :powsybl => ["powsybl_import.base_mva", "powsybl_import.hvdc_mode", "powsybl_import.slack_ids", "powsybl_import.multi_slack",
               "powsybl_import.remote_regulation"],
  :matpower_export => ["matpower_export.write_solution"],
)

const _ADAPTER_BOOL_KEYS = ("cgmes_import.require_boundary", "cgmes_import.infer_base_voltages", "cgmes_import.map_energy_source",
  "cgmes_import.map_power_electronics", "cgmes_import.shunt_control", "cgmes_import.tap_control", "cgmes_import.machine_control", "cgmes_import.read_dynamics", "cgmes_import.equivalent_injection_as_source",
  "powsybl_import.multi_slack", "matpower_import.apply_bus_names", "matpower_import.apply_branch_names", "matpower_import.apply_branch_kind",
  "matpower_import.import_for001_contingencies", "matpower_export.write_solution")

const _ADAPTER_SYMBOL_KEYS = Dict{String,Any}(
  "matpower_import.ratio" => MATPOWER_RATIO_VALUES,
  "matpower_import.shift_unit" => MATPOWER_SHIFT_UNIT_VALUES,
  "matpower_import.pv_voltage_source" => MATPOWER_PV_VOLTAGE_SOURCE_VALUES,
  "matpower_import.compare_voltage_reference" => MATPOWER_COMPARE_VOLTAGE_REFERENCE_VALUES,
  "matpower_import.matpower_dcline_mode" => MATPOWER_DCLINE_MODE_VALUES,
  "cgmes_import.hvdc_mode" => CGMES_HVDC_MODE_VALUES,
  "cgmes_import.area_source" => CGMES_AREA_SOURCE_VALUES,
  "powsybl_import.hvdc_mode" => POWSYBL_HVDC_MODE_VALUES,
  "powsybl_import.remote_regulation" => POWSYBL_REMOTE_REGULATION_VALUES,
)

# the override validator of the adapter sections: the checks the core
# validator held for these keys up to 1.5; `true` for a key it knows
function _validate_adapter_override(key::String, value)::Bool
  if key in _ADAPTER_BOOL_KEYS
    _validate_override_type(key, value, Bool)
  elseif key == "matpower_import.shift_sign"
    _validate_override_type(key, value, Float64)
    isfinite(value) && value in (-1.0, 1.0) || throw(ArgumentError("Override $(key) must be -1.0 or 1.0; got $(value)."))
  elseif key == "model.auto_profile"
    _validate_allowed_symbol(key, _as_auto_profile_symbol_cfg(value), MATPOWER_AUTO_PROFILE_VALUES)
  elseif haskey(_ADAPTER_SYMBOL_KEYS, key)
    _validate_allowed_symbol(key, _as_symbol_cfg(value), _ADAPTER_SYMBOL_KEYS[key])
  elseif key == "cgmes_import.switch_positions"
    # a list or one string with ; between the entries, each mRID=open|closed
    _validate_switch_positions(_config_id_list(value), key)
  elseif key == "cgmes_import.reader"
    # the registry can grow at run time, so the allowed names are read now
    _validate_allowed_symbol(key, CGMESImporter.canonical_cgmes_reader_name(_as_symbol_cfg(value)), CGMESImporter.cgmes_reader_names())
  else
    return false
  end
  return true
end

# DTF decks by their content; a .DAT file the DTF reader does not read (a
# result report, an outage list, any other text) is refused by name instead
# of being handed to the MATPOWER parser
function _detect_dtf_deck(path::AbstractString)::Bool
  DTFImporter.is_dtf_deck(path) && return true
  lowercase(splitext(path)[2]) == ".dat" && throw(ArgumentError("$(basename(path)) is not a DTF network deck: the DTF reader does not accept its header and counted cards. A result report (FOR002) or an outage list is a reference, not a case."))
  return false
end

# UCTE-DEF files by their extension and their first block key line; a .uct
# file without one is refused by name instead of reaching another parser
function _detect_ucte_file(path::AbstractString)::Bool
  UCTEImporter.is_ucte_file(path) && return true
  lowercase(splitext(path)[2]) == ".uct" && isfile(path) && throw(ArgumentError("$(basename(path)) is not a UCTE-DEF file: its first line is not a block key line (##C or ##N)."))
  return false
end

_detect_matpower_case(path::AbstractString)::Bool = lowercase(splitext(path)[2]) in (".m", ".jl")

"""
    _register_adapters!()

Register the configuration sections and the case importers of the adapters
with the core. Runs in `__init__` and once in the precompile workload (an
`__init__` does not run while its own package precompiles). The importer
order is the detection order of Sparlectra 1.5: PowSyBl before the SCF
series check, CGMES and UCTE after it, then MATPOWER by extension and DTF by
content;
MATPOWER is the default.
"""
function _register_adapters!()
  register_config_section!(:matpower, MatpowerImportConfig, "matpower_import"; validator = _validate_adapter_override, gui_keys = _ADAPTER_GUI_KEYS[:matpower])
  register_config_section!(:cgmes, CGMESImportConfig, "cgmes_import"; validator = _validate_adapter_override, gui_keys = _ADAPTER_GUI_KEYS[:cgmes])
  register_config_section!(:powsybl, PowsyblImportConfig, "powsybl_import"; validator = _validate_adapter_override, gui_keys = _ADAPTER_GUI_KEYS[:powsybl])
  register_config_section!(:matpower_export, MatpowerExportConfig, "matpower_export"; validator = _validate_adapter_override, gui_keys = _ADAPTER_GUI_KEYS[:matpower_export])
  register_case_importer!(CaseImporter(format = :powsybl, stage = :first, detect = p -> can_import_case(PowsyblAdapter, p),
                                       import_case = _import_powsybl_case, import_context = _import_powsybl_context, resolve = _resolve_powsybl_casefile))
  register_case_importer!(CaseImporter(format = :cgmes, stage = :claims, detect = _looks_like_cgmes, import_case = _import_cgmes_case))
  register_case_importer!(CaseImporter(format = :ucte, stage = :claims, detect = _detect_ucte_file, import_case = _import_ucte_case,
                                       import_context = _import_ucte_context, resolve = _resolve_ucte_casefile))
  register_case_importer!(CaseImporter(format = :matpower, stage = :fallback, detect = _detect_matpower_case, import_case = _import_matpower_case,
                                       import_context = _import_matpower_context, resolve = _resolve_matpower_casefile, default = true))
  register_case_importer!(CaseImporter(format = :dtf_for001, stage = :fallback, detect = _detect_dtf_deck, import_case = _import_dtf_case,
                                       import_context = _import_dtf_context, resolve = _resolve_dtf_casefile))
  return nothing
end
