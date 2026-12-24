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

# file: lib/SparlectraAdapters/src/config/adapter_config.jl
# purpose: the configuration sections of the format adapters (matpower_import,
#          cgmes_import, powsybl_import, matpower_export): typed structs,
#          their YAML parsers and option values; registered with the core
#          through register_config_section! (moved from
#          src/config/configuration.jl)

"""
    CGMESImportConfig

Options of the `cgmes_import` configuration block, the ENTSO-E CGMES import
(see `importCGMES`). `path` accepts a folder, a ZIP, or several of both
(base case plus boundary set) separated by `;`.

# Fields
- `path::String`: delivery location(s); `;`-separated for multi-part deliveries.
- `base_mva::Float64`: system base, which CGMES does not define.
- `require_boundary::Bool`: fail when topology references stay unresolved.
- `tap_control::Bool`: start from the SSH tap positions and attach the
  CGMES-defined outer-loop tap controllers instead of importing the solved
  `SvTapStep` positions as fixed taps.
- `machine_control::Bool`: attach outer-loop remote voltage controllers
  (`MachineVoltageControl`) for machines whose voltage `RegulatingControl`
  points at a different bus, instead of holding those machines PV at their
  own bus.
- `ignore_connected::Bool`: diagnostic override that treats every terminal as
  connected, for snapshots whose SSH flags contradict their own SV state.
- `map_energy_source::Bool`: map every in-service, connected `EnergySource`
  as a fixed PQ injection (`p = -activePower`, `q = -reactivePower` from the
  SSH, load sign convention). Off by default: the objects are then left out
  and counted in one import notice.
- `map_power_electronics::Bool`: map every in-service, connected CGMES 3.0
  `PowerElectronicsConnection` as an injection (`p = -p`, `q = -q` from the
  SSH, load sign convention), PV with an enabled voltage
  `RegulatingControl`, else PQ. Off by default: the objects are then left
  out and counted in one import notice.
- `shunt_control::Bool`: attach a switched-bank voltage controller
  (`ShuntVoltageControl`) to every mapped `LinearShuntCompensator` whose
  `controlEnabled` and voltage `RegulatingControl` are set and regulate its
  own bus. Off by default: the banks stay at their SSH sections.
- `read_dynamics::Bool`: read the DY profile and give the machines their
  `DynamicData` (inertia, damping, droop, governor time constant; see
  `importCGMES`). Off by default: the DY file is skipped. No calculation
  reads the data; the island slack choice reads the unit type.
- `equivalent_injection_as_source::Bool`: import an `EquivalentInjection`
  on the SV angle reference node or on a boundary node as a
  voltage-regulating source at the SV voltage of its node (the one on the
  SV angle reference is the slack), with the short-circuit power from its
  `r`/`x` where the EQ states them. Off by default: the injection stays as
  mapped (PQ at the SSH p and q, PV with `regulationStatus`, slack when it
  holds the SV angle reference).
- `area_source::Symbol`: where the area of a bus (`Node._area`, the
  partition of the multi-area state estimation) comes from.
  `:model_authority` (default): the model of each operator in a CGM
  (`Model.modelingAuthoritySet` of the EQ that defines the bus container);
  `:sub_geographical_region` and `:geographical_region`: the region of the
  substation; `:none`: no area. A boundary node takes the smallest area
  among its neighbours; the areas are numbered by name, the names go to
  `net.area_names`.
- `vset_min_pu`, `vset_max_pu::Float64`: plausibility band for a voltage
  `RegulatingControl.targetValue`, in p.u. of the regulated bus's nominal
  voltage. A target outside the band is treated as a placeholder: it is ignored
  and the unit is held PV at the bus voltage derived from the nominal data, with
  a `warning:` message. Widen the band to accept a delivery's own values, or set
  `vset_min_pu = 0` and a large `vset_max_pu` to disable the check entirely.
- `multi_slack::Bool`: give every electrical island its own SV-declared angle
  reference (at most one per island). Required for multi-island deliveries:
  without it every island beyond the primary one has no reference and the
  island-wise power flow refuses to run. Disable only to force the legacy
  single-reference behavior.
- `equivalent_branch_min_z_pu::Float64`: an `EquivalentBranch` whose
  impedance (`|z12|` and `|z21|`, per unit on the base of terminal 1) lies
  below this value builds no branch: its two buses are joined as a link,
  with a notice, like a closed switch. Default `1e-6`; 0 switches it off.
- `start_values::Symbol`: Newton-Raphson start state for CGMES runs. `:flat`
  (default) uses a synthetic flat start: the solver earns the solution
  itself; `:sv` starts from the delivery's imported `SvVoltage` state and
  force-disables the competing start-value machines for the run. On CGMES
  runs this key wins over `power_flow.flatstart` /
  `power_flow.start_mode.flatstart`; MATPOWER and DTF runs ignore it. The
  SV comparison artifact (`sv_compare.csv`) is written either way.
- `switch_positions::Vector{String}`: switches to keep as bus links with a
  given position, each `mRID=open` or `mRID=closed` (a YAML list or one
  string with `;` between the entries). The import keeps exactly these
  switches (`retain_switches` of `importCGMES`) and sets them; every other
  switch is imported as delivered. Empty by default.
"""
Base.@kwdef struct CGMESImportConfig
  path::String = ""
  base_mva::Float64 = 100.0
  require_boundary::Bool = true
  tap_control::Bool = false
  machine_control::Bool = false
  ignore_connected::Bool = false
  map_energy_source::Bool = false
  map_power_electronics::Bool = false
  shunt_control::Bool = false
  read_dynamics::Bool = false
  equivalent_injection_as_source::Bool = false
  vset_min_pu::Float64 = 0.5
  vset_max_pu::Float64 = 1.5
  multi_slack::Bool = true
  equivalent_branch_min_z_pu::Float64 = 1e-6
  start_values::Symbol = :auto
  placeholder_guards::Symbol = :warn_skip
  # Reconstruct missing nominal voltages (SV snap + transformer ratedU +
  # propagation) when the BaseVoltage catalog is absent, see
  # _inferNominalVoltages. Pair with require_boundary = false.
  infer_base_voltages::Bool = false
  # HVDC converter handling (#297 Draft B): :injections keeps the Stage-0
  # fixed PCC injections, :paired_control additionally attaches one
  # steerable HvdcPairControl per detected converter pair.
  hvdc_mode::Symbol = :injections
  # area per bus from the operator model or the region, see the docstring
  area_source::Symbol = :model_authority
  # reader of the CGMES store (header pass and documents); a name
  # registered with the internal hook `CGMESImporter.register_cgmes_reader!`,
  # :default is the built-in one (:ezxml in a file selects it as well)
  reader::Symbol = :default
  # switches kept as links with a set position, "mRID=open|closed"
  switch_positions::Vector{String} = String[]
end

"""
    MatpowerImportConfig

Typed MATPOWER import/example configuration for case selection and import
conventions.
"""
Base.@kwdef struct MatpowerImportConfig
  pv_voltage_source::Symbol = :gen_vg
  pv_voltage_mismatch_tol_pu::Float64 = 1.0e-4
  compare_voltage_reference::Symbol = :imported_setpoint
  shift_unit::Symbol = :deg
  shift_sign::Float64 = 1.0
  ratio::Symbol = :normal
  enable_pq_gen_controllers::Bool = true
  apply_bus_names::Bool = false
  apply_branch_names::Bool = false
  apply_branch_kind::Bool = false
  import_for001_contingencies::Bool = true
  matpower_dcline_mode::Symbol = :pf_injections
  # read from the model: block of the YAML file (model.auto_profile*):
  # auto_profile (:off, :recommend, :apply) drives the read-only import
  # analysis with convention recommendations, auto_profile_log writes its
  # artifact, auto_profile_max_fit_pu (default 0.1) is the largest power
  # mismatch (pu, worst bus) at which the stored VM/VA columns still count as
  # a solved state
  auto_profile::Symbol = :off
  auto_profile_log::Bool = true
  auto_profile_max_fit_pu::Float64 = 0.1
end

"""
    MatpowerExportConfig

Typed MATPOWER export configuration.

`write_solution` selects whether [`writeMatpowerCasefile`](@ref) writes the
solved AC power-flow state back into the exported case:
- `true` (default): `mpc.bus` `VM`/`VA` reflect the solved node state and
  `mpc.branch` gains the standard MATPOWER result columns 14-17
  (`PF`, `QF`, `PT`, `QT`), sourced from the existing branch-flow report path.
  A `mpc.sparlectra.solution_written = 1` marker documents this. If the network
  has not been solved, the exporter warns and falls back to the 13-column
  model-only export instead of writing empty result columns.
- `false`: the export is a pure model file. `mpc.branch` keeps its historical
  13 columns, and `VM = 1.0`/`VA = 0.0` for all non-slack/non-PV buses (slack
  and PV setpoints are preserved).
"""
Base.@kwdef struct MatpowerExportConfig
  write_solution::Bool = true
end

"""
    PowsyblImportConfig

Options of the `powsybl_import` configuration block (alias of the
canonical section `powsybl`): the PowSyBl IIDM import (see
`docs/src/powsybl_import.md`).

# Fields
- `base_mva::Float64`: system base in MVA.
- `hvdc_mode::Symbol`: `:fixed_injection` (converter stations as fixed PCC
  injections, the rectifier drawing `target_p / (1 - loss_factor / 100)`,
  the inverter delivering `target_p * (1 - loss_factor / 100)`) or
  `:paired_control` (not implemented for PowSyBl sources in this release,
  rejected with the mode named).
- `slack_ids::Vector{String}`: generator ids that override the slack
  choice of their synchronous component; a YAML list or one string with
  `;` between the ids.
- `multi_slack::Bool`: one slack per synchronous component; `false` keeps
  only the component of the first slack and reports the others.
- `remote_regulation::Symbol`: a generator whose regulated bus is not its
  own: `:remote` (default) makes it PQ and attaches an outer-loop
  `MachineVoltageControl` on the regulated bus (the same machinery as
  `cgmes_import.machine_control`; reproduces OpenLoadFlow's remote voltage
  control, and falls back to `:hold_local` where the control cannot be
  attached), `:hold_local` keeps it PV at its own bus with the target in pu
  of the regulated bus, `:pq` makes it PQ with `target_q`.
"""
Base.@kwdef struct PowsyblImportConfig
  base_mva::Float64 = 100.0
  hvdc_mode::Symbol = :fixed_injection
  slack_ids::Vector{String} = String[]
  multi_slack::Bool = true
  remote_regulation::Symbol = :remote
end

# CGMES-only start-value selection: :flat = synthetic flat start (the solver
# earns the solution itself), :dc = the flat start magnitudes with the angles
# of a DC power flow (power_flow.start_mode.dc_seed_unconditional), :sv =
# start from the delivery's imported SvVoltage state. Wins over
# power_flow(.start_mode).flatstart on CGMES runs.
const CGMES_START_VALUES_VALUES = (:auto, :flat, :dc, :sv)
# placeholder-guard behavior: warn_skip keeps completeness-set filler values
# out of the solve with a warning; strict aborts the import instead, for
# deliveries where silently dropping data is not acceptable
const CGMES_PLACEHOLDER_GUARDS_VALUES = (:warn_skip, :strict)
const CGMES_HVDC_MODE_VALUES = (:injections, :paired_control)
const CGMES_AREA_SOURCE_VALUES = (:model_authority, :sub_geographical_region, :geographical_region, :none)
const POWSYBL_HVDC_MODE_VALUES = (:fixed_injection, :paired_control)
const POWSYBL_REMOTE_REGULATION_VALUES = (:hold_local, :pq, :remote)

const MATPOWER_PV_VOLTAGE_SOURCE_VALUES = (:gen_vg, :bus_vm, :auto, :strict_check)
const MATPOWER_COMPARE_VOLTAGE_REFERENCE_VALUES = (:bus_vm, :gen_vg, :imported_setpoint, :hybrid)
const MATPOWER_SHIFT_UNIT_VALUES = (:deg, :rad)
const MATPOWER_RATIO_VALUES = (:normal, :reciprocal)

const MATPOWER_AUTO_PROFILE_VALUES = (:off, :recommend, :apply)
const MATPOWER_DCLINE_MODE_VALUES = (:reject_active, :ignore_inactive, :pf_injections, :paired_control)

"""
    matpower_import_config() -> MatpowerImportConfig

The `matpower_import` section of the active configuration.
"""
matpower_import_config()::MatpowerImportConfig = active_sparlectra_config().matpower
"""
    matpower_export_config() -> MatpowerExportConfig

The `matpower_export` section of the active configuration.
"""
matpower_export_config()::MatpowerExportConfig = active_sparlectra_config().matpower_export

function CGMESImportConfig(raw::AbstractDict)
  merged = _merged_section(raw, "cgmes")
  return CGMESImportConfig(
    path = strip(_as_string_cfg(_raw_get(merged, "path", ""))),
    base_mva = _validate_positive("cgmes_import.base_mva", _as_float_cfg(_raw_get(merged, "base_mva", 100.0))),
    require_boundary = _as_bool_cfg(_raw_get(merged, "require_boundary", true)),
    tap_control = _as_bool_cfg(_raw_get(merged, "tap_control", false)),
    machine_control = _as_bool_cfg(_raw_get(merged, "machine_control", false)),
    ignore_connected = _as_bool_cfg(_raw_get(merged, "ignore_connected", false)),
    map_energy_source = _as_bool_cfg(_raw_get(merged, "map_energy_source", false)),
    map_power_electronics = _as_bool_cfg(_raw_get(merged, "map_power_electronics", false)),
    shunt_control = _as_bool_cfg(_raw_get(merged, "shunt_control", false)),
    read_dynamics = _as_bool_cfg(_raw_get(merged, "read_dynamics", false)),
    equivalent_injection_as_source = _as_bool_cfg(_raw_get(merged, "equivalent_injection_as_source", false)),
    vset_min_pu = _validate_nonnegative("cgmes_import.vset_min_pu", _as_float_cfg(_raw_get(merged, "vset_min_pu", 0.5))),
    vset_max_pu = _validate_positive("cgmes_import.vset_max_pu", _as_float_cfg(_raw_get(merged, "vset_max_pu", 1.5))),
    multi_slack = _as_bool_cfg(_raw_get(merged, "multi_slack", true)),
    equivalent_branch_min_z_pu = _validate_nonnegative("cgmes_import.equivalent_branch_min_z_pu", _as_float_cfg(_raw_get(merged, "equivalent_branch_min_z_pu", 1e-6))),
    start_values = _validate_allowed_symbol("cgmes_import.start_values", _as_symbol_cfg(_raw_get(merged, "start_values", :auto)), CGMES_START_VALUES_VALUES),
    placeholder_guards = _validate_allowed_symbol("cgmes_import.placeholder_guards", _as_symbol_cfg(_raw_get(merged, "placeholder_guards", :warn_skip)), CGMES_PLACEHOLDER_GUARDS_VALUES),
    infer_base_voltages = _as_bool_cfg(_raw_get(merged, "infer_base_voltages", false)),
    hvdc_mode = _validate_allowed_symbol("cgmes_import.hvdc_mode", _as_symbol_cfg(_raw_get(merged, "hvdc_mode", :injections)), CGMES_HVDC_MODE_VALUES),
    area_source = _validate_allowed_symbol("cgmes_import.area_source", _as_symbol_cfg(_raw_get(merged, "area_source", :model_authority)), CGMES_AREA_SOURCE_VALUES),
    # validated against the readers registered when the configuration is
    # read; an alias (ezxml, the earlier name of the built-in reader) is
    # stored as the name it stands for
    reader = _validate_allowed_symbol("cgmes_import.reader", CGMESImporter.canonical_cgmes_reader_name(_as_symbol_cfg(_raw_get(merged, "reader", :default))), CGMESImporter.cgmes_reader_names()),
    switch_positions = _validate_switch_positions(_config_id_list(_raw_get(merged, "switch_positions", nothing)), "cgmes_import.switch_positions"),
  )
end


function PowsyblImportConfig(raw::AbstractDict)
  merged = _merged_section(raw, "powsybl")
  return PowsyblImportConfig(
    base_mva = _validate_positive("powsybl_import.base_mva", _as_float_cfg(_raw_get(merged, "base_mva", 100.0))),
    hvdc_mode = _validate_allowed_symbol("powsybl_import.hvdc_mode", _as_symbol_cfg(_raw_get(merged, "hvdc_mode", :fixed_injection)), POWSYBL_HVDC_MODE_VALUES),
    slack_ids = _config_id_list(_raw_get(merged, "slack_ids", nothing)),
    multi_slack = _as_bool_cfg(_raw_get(merged, "multi_slack", true)),
    remote_regulation = _validate_allowed_symbol("powsybl_import.remote_regulation", _as_symbol_cfg(_raw_get(merged, "remote_regulation", :remote)), POWSYBL_REMOTE_REGULATION_VALUES),
  )
end

function MatpowerImportConfig(raw::AbstractDict)
  merged = _merged_section(raw, "matpower")
  model = _merged_section(raw, "model")
  return MatpowerImportConfig(
    pv_voltage_source = _validate_allowed_symbol("matpower_import.pv_voltage_source", _as_symbol_cfg(_raw_get(merged, "pv_voltage_source", _raw_get(merged, "matpower_pv_voltage_source", :gen_vg))), MATPOWER_PV_VOLTAGE_SOURCE_VALUES),
    pv_voltage_mismatch_tol_pu = _validate_nonnegative("matpower.pv_voltage_mismatch_tol_pu", _as_float_cfg(_raw_get(merged, "pv_voltage_mismatch_tol_pu", _raw_get(merged, "matpower_pv_voltage_mismatch_tol_pu", 1.0e-4)))),
    compare_voltage_reference = _validate_allowed_symbol("matpower_import.compare_voltage_reference", _as_symbol_cfg(_raw_get(merged, "compare_voltage_reference", :imported_setpoint)), MATPOWER_COMPARE_VOLTAGE_REFERENCE_VALUES),
    shift_unit = _validate_allowed_symbol("matpower_import.shift_unit", _as_symbol_cfg(_raw_get(merged, "shift_unit", _raw_get(merged, "matpower_shift_unit", :deg))), MATPOWER_SHIFT_UNIT_VALUES),
    shift_sign = _as_float_cfg(_raw_get(merged, "shift_sign", _raw_get(merged, "matpower_shift_sign", 1.0))),
    ratio = _validate_allowed_symbol("matpower_import.ratio", _as_symbol_cfg(_raw_get(merged, "ratio", _raw_get(merged, "matpower_ratio", :normal))), MATPOWER_RATIO_VALUES),
    enable_pq_gen_controllers = _as_bool_cfg(_raw_get(merged, "enable_pq_gen_controllers", true)),
    apply_bus_names = _as_bool_cfg(_raw_get(merged, "apply_bus_names", false)),
    apply_branch_names = _as_bool_cfg(_raw_get(merged, "apply_branch_names", false)),
    apply_branch_kind = _as_bool_cfg(_raw_get(merged, "apply_branch_kind", false)),
    import_for001_contingencies = _as_bool_cfg(_raw_get(merged, "import_for001_contingencies", true)),
    matpower_dcline_mode = _validate_allowed_symbol("matpower_import.matpower_dcline_mode", _as_symbol_cfg(_raw_get(merged, "matpower_dcline_mode", :pf_injections)), MATPOWER_DCLINE_MODE_VALUES),
    # the auto-profile keys keep their YAML place in the model: block
    auto_profile = _validate_allowed_symbol("model.auto_profile", _as_auto_profile_symbol_cfg(_raw_get(model, "auto_profile", :off)), MATPOWER_AUTO_PROFILE_VALUES),
    auto_profile_log = _as_bool_cfg(_raw_get(model, "auto_profile_log", true)),
    auto_profile_max_fit_pu = _validate_nonnegative("model.auto_profile_max_fit_pu", _as_float_cfg(_raw_get(model, "auto_profile_max_fit_pu", 0.1))),
  )
end

function MatpowerExportConfig(raw::AbstractDict)
  merged = _merged_section(raw, "matpower_export")
  return MatpowerExportConfig(
    write_solution = _as_bool_cfg(_raw_get(merged, "write_solution", true)),
  )
end

"""
    configured_matpower_cases(config) -> Vector{String}

Return configured cases in deterministic execution order. A non-empty
`runtime.cases` list takes precedence over the compatible single-case
`runtime.case` setting.
"""
function configured_matpower_cases(runtime_cfg::RuntimeConfig)::Vector{String}
  !isempty(runtime_cfg.cases) && return copy(runtime_cfg.cases)
  case_name = strip(runtime_cfg.case)
  return isempty(case_name) ? String[] : [case_name]
end

configured_matpower_cases(cfg::SparlectraConfig)::Vector{String} = configured_matpower_cases(cfg.runtime)
