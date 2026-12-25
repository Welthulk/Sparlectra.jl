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

# file: lib/SparlectraAdapters/src/case_import.jl
# purpose: the importers SparlectraAdapters registers with the core importer
#          registry: the import_case functions of MATPOWER, CGMES, PowSyBl and
#          DTF, the configured CGMES import and the DTF DC-line refusal (moved
#          from src/import/case_import.jl)

# MATPOWER: the shared context (auto profile, projected start, configuration
# stamping), as for the case format
function _import_matpower_case(path::String, input_config::SparlectraConfig, general_config::SparlectraConfig, provenance::Dict{String,Any}; name::AbstractString = basename(path), run_kind::Symbol = :powerflow, performance_profile = nothing, phase_callback = phase -> nothing)
  fmt = :matpower
  ctx = _import_sparlectra_context(String(path), nothing, general_config; performance_profile = performance_profile)
  provenance["auto_profile_result"] = ctx.auto_profile_result
  provenance["projected_start_applied"] = ctx.projected_start_applied
  studies = fmt === :scf ? scf_case_studies(String(path)) : _EMPTY_CASE_STUDIES
  # the auto profile's decisions ride on the imported case as dotted
  # overrides (the context still applies them to its effective config)
  return ImportedCase(ctx.net, ctx.config, fmt, provenance, studies, ctx.auto_profile_overrides)
end

# the import_case functions of the registered importers: the bodies of the
# per-format branches import_case had before the split, unchanged
function _import_cgmes_case(path::String, input_config::SparlectraConfig, general_config::SparlectraConfig, provenance::Dict{String,Any}; name::AbstractString = basename(path), run_kind::Symbol = :powerflow, performance_profile = nothing, phase_callback = phase -> nothing)
  fmt = :cgmes
  phase_callback("reading_cgmes_delivery")
  cg = _import_cgmes(String(path), input_config; name = name, run_kind = run_kind, phase_callback = phase_callback)
  # the flat start as start_values decided it: :sv clears it (empty list),
  # :flat sets it, so the list names what the run really switches off
  cg_run_config, cg_flatstart_overrides = _flatstart_profile_config(cg.run_config)
  provenance["flatstart_overrides"] = cg_flatstart_overrides
  provenance["cgmes_result"] = cg.result
  provenance["cgmes_paths"] = cg.paths
  provenance["cgmes_boundary_autodetected"] = cg.boundary_autodetected
  provenance["cgmes_sv_bus_count"] = cg.sv_bus_count
  provenance["cgmes_effective_start_values"] = cg.effective_start_values
  provenance["cgmes_start_decision"] = cg.start_decision
  provenance["cgmes_start_overridden"] = cg.start_overridden
  # the CGMES importer built this network natively;
  # it IS the result. The old capture into an SCFCase plus a second
  # build_net doubled the construction (0.9 to 1.8 s and about 190 MB on
  # RealGrid) for nothing anybody asked: converting to SCF is an explicit
  # action, never a step inside an import.
  # stamped exactly once PER IMPORTER, and this is the CGMES
  # importer's once (with the run
  # config, exactly what the discarded second build used to apply).
  apply_config_net_parameters!(cg.result.net, cg_run_config)
  return ImportedCase(cg.result.net, cg_run_config, fmt, provenance, _EMPTY_CASE_STUDIES, Dict{String,Any}())
end

function _import_powsybl_case(path::String, input_config::SparlectraConfig, general_config::SparlectraConfig, provenance::Dict{String,Any}; name::AbstractString = basename(path), run_kind::Symbol = :powerflow, performance_profile = nothing, phase_callback = phase -> nothing)
  fmt = :powsybl
  phase_callback("reading_powsybl_bundle")
  net, report, tables = _import_powsybl(String(path), powsybl_adapter_options(general_config); name = name)
  # stamped exactly once PER IMPORTER, and this is the PowSyBl
  # importer's once
  apply_config_net_parameters!(net, general_config)
  provenance["powsybl_report"] = report
  provenance["powsybl_manifest"] = tables.manifest
  return ImportedCase(net, general_config, fmt, provenance, _EMPTY_CASE_STUDIES, Dict{String,Any}())
end

function _import_dtf_case(path::String, input_config::SparlectraConfig, general_config::SparlectraConfig, provenance::Dict{String,Any}; name::AbstractString = basename(path), run_kind::Symbol = :powerflow, performance_profile = nothing, phase_callback = phase -> nothing)
  fmt = :dtf_for001
  _reject_dtf_dcline_like_content!(String(path))
  dtf_case = DTFImporter.read_dtf(String(path))
  # the DTF importer builds its network directly; the
  # model options come from the same config keys the old conversion read
  net = DTFImporter.build_net(dtf_case; bus_shunt_model = general_config.model.bus_shunt_model, tap_changer_model = general_config.model.tap_changer_model)
  # stamped exactly once PER IMPORTER, and this is the DTF
  # importer's once
  apply_config_net_parameters!(net, general_config)
  provenance["dtf_case"] = dtf_case
  return ImportedCase(net, general_config, fmt, provenance, _EMPTY_CASE_STUDIES, Dict{String,Any}())
end
function _import_ucte_case(path::String, input_config::SparlectraConfig, general_config::SparlectraConfig, provenance::Dict{String,Any}; name::AbstractString = basename(path), run_kind::Symbol = :powerflow, performance_profile = nothing, phase_callback = phase -> nothing)
  phase_callback("reading_ucte_file")
  ucte_case = UCTEImporter.read_ucte(path)
  messages = String[]
  net = import_net(UCTEAdapter(), ucte_case, ucte_adapter_options(general_config); messages = messages)
  # stamped exactly once PER IMPORTER, and this is the UCTE importer's once
  apply_config_net_parameters!(net, general_config)
  provenance["ucte_case"] = ucte_case
  provenance["ucte_notices"] = messages
  _log_ucte_notices(path, messages)
  return ImportedCase(net, general_config, :ucte, provenance, _EMPTY_CASE_STUDIES, Dict{String,Any}())
end

# the importer notices, condensed by kind, as one info entry
function _log_ucte_notices(path::AbstractString, messages::Vector{String})
  isempty(messages) && return nothing
  @info "UCTE import of $(basename(path)): $(length(messages)) notice(s)\n" * join(condenseImportMessages(messages), "\n")
  return nothing
end

function _looks_like_cgmes(case_path::AbstractString)::Bool
  isdir(case_path) && return true
  ext = lowercase(splitext(case_path)[2])
  ext == ".zip" && return true
  ext == ".xml" && return true
  return false
end

"""
    importCGMES(config; path, name, hvdc_mode, ignore_connected) -> CGMESImportResult

Import a CGMES delivery with everything the configuration says about it, in
one place: the seventeen `cgmes_import` values and the bus shunt model (the
net-parameter stamping lives with the import dispatch:
once per importer). The four service call sites used
to unpack the same values by hand, and a new option had to be added in four
places or it silently kept its default at three of them (the accompanying
stamp was found in the wrong function once already).
The keyword form of `importCGMES` stays for programmatic use.

`path` takes everything the keyword form takes, including a `CGMESStore`
from `loadCGMES`, which is not modified. `hvdc_mode` and `ignore_connected`
default to `cgmes_import.hvdc_mode` and `cgmes_import.ignore_connected`; a
caller that needs every element built whatever its SSH state passes
`ignore_connected = true`.
"""
function CGMESImporter.importCGMES(config::SparlectraConfig; path, name::AbstractString, hvdc_mode::Symbol = config.cgmes.hvdc_mode, ignore_connected::Bool = config.cgmes.ignore_connected)
  cgmes_cfg = config.cgmes
  options = (;
    baseMVA = cgmes_cfg.base_mva,
    bus_shunt_model = config.model.bus_shunt_model,
    require_boundary = cgmes_cfg.require_boundary,
    tap_control = cgmes_cfg.tap_control,
    machine_control = cgmes_cfg.machine_control,
    ignore_connected = ignore_connected,
    vset_min_pu = cgmes_cfg.vset_min_pu,
    vset_max_pu = cgmes_cfg.vset_max_pu,
    multi_slack = cgmes_cfg.multi_slack,
    equivalent_branch_min_z_pu = cgmes_cfg.equivalent_branch_min_z_pu,
    strict_placeholder_guards = cgmes_cfg.placeholder_guards === :strict,
    infer_base_voltages = cgmes_cfg.infer_base_voltages,
    hvdc_mode = hvdc_mode,
    map_energy_source = cgmes_cfg.map_energy_source,
    map_power_electronics = cgmes_cfg.map_power_electronics,
    shunt_control = cgmes_cfg.shunt_control,
    read_dynamics = cgmes_cfg.read_dynamics,
    equivalent_injection_as_source = cgmes_cfg.equivalent_injection_as_source,
    area_source = cgmes_cfg.area_source,
    reader = cgmes_cfg.reader,
    retain_switches = String[first(_parse_switch_position(e, "cgmes_import.switch_positions")) for e in cgmes_cfg.switch_positions],
    name = String(name),
  )
  result = if path isa CGMESImporter.CGMESStore || _DOCUMENT_CACHE[] === nothing
    importCGMES(; path = path, options...)
  else
    # a caller that imports the delivery again keeps the network as built:
    # with the same options only the switch positions below differ
    kept = _cached_document(() -> importCGMES(; path = path, options...), path isa AbstractString ? (path,) : path, :cgmes_import, options)
    _copy_import_result(kept)
  end
  _apply_switch_positions!(result, cgmes_cfg.switch_positions)
  _apply_cgmes_tap_positions!(result, config.model.tap_positions)
  _apply_cgmes_branch_parameters!(result, config.model.branch_parameters)
  _apply_cgmes_unit_setpoints!(result, config.model.unit_setpoints)
  return result
end

# an import result of its own that shares the object store, which nothing
# changes after the import and which is most of its size
function _copy_import_result(r)
  seen = IdDict{Any,Any}(r.store => r.store)
  return Base.deepcopy_internal(r, seen)
end

# model.tap_positions onto the transformers of the delivery, named by the
# mRID of the tap changer
function _apply_cgmes_tap_positions!(result, entries::Vector{String})
  isempty(entries) && return result
  _apply_tap_positions!(result.net, entries, function (id)
    kind, k = get(result.element_by_mrid, id, (:none, 0))
    return kind in (:transformer, :branch) ? k : 0
  end)
  push!(result.messages, "notice: model.tap_positions: $(length(entries)) tap changer(s) held at the step of the configuration")
  return result
end

# model.branch_parameters onto the lines and transformers of the delivery,
# named by their mRID
function _apply_cgmes_branch_parameters!(result, entries::Vector{String})
  isempty(entries) && return result
  _apply_branch_parameters!(result.net, entries, function (id)
    kind, k = get(result.element_by_mrid, id, (:none, 0))
    return kind in (:transformer, :branch) ? k : 0
  end)
  push!(result.messages, "notice: model.branch_parameters: $(length(entries)) value(s) of lines and transformers set by the configuration")
  return result
end

# model.unit_setpoints onto the loads and infeeds of the delivery, named by
# their mRID
function _apply_cgmes_unit_setpoints!(result, entries::Vector{String})
  isempty(entries) && return result
  _apply_unit_setpoints!(result.net, entries, function (id)
    kind, k = get(result.element_by_mrid, id, (:none, 0))
    return kind in (:load, :generator, :external_grid) ? k : 0
  end)
  push!(result.messages, "notice: model.unit_setpoints: $(length(entries)) value(s) of loads and infeeds set by the configuration")
  return result
end

# cgmes_import.switch_positions onto the links the import kept for them. A
# switch the import could not keep as a link (not in the delivery, or a node
# that does not split at it) is refused with its mRID: a position that is
# asked for and silently not applied would give a result of another topology.
function _apply_switch_positions!(result, entries::Vector{String})
  isempty(entries) && return result
  net = result.net
  nopen = 0
  for e in entries
    mrid, open = _parse_switch_position(e, "cgmes_import.switch_positions")
    k = Sparlectra._switch_link_index(net, mrid)
    k === nothing && throw(ArgumentError("cgmes_import.switch_positions: switch $(mrid) did not become a bus link in this import (not in the delivery, or its node does not split at it; see the import messages)."))
    Sparlectra.setLinkStatus!(net.linkVec[k], open ? 0 : 1)
    nopen += open
  end
  push!(result.messages, "notice: cgmes_import.switch_positions: $(length(entries)) switch(es) set, $(nopen) open, $(length(entries) - nopen) closed")
  return result
end

"""
    _import_cgmes(path, cfg; name, phase_callback) -> NamedTuple

The one CGMES import of the run path: delivery-path resolution, the
configured import, and the `cgmes_import.start_values` decision, which
belongs to the import because `auto` can only resolve against the delivery
that was actually read (does it carry a usable SvVoltage state or not).
Returns the import result, the run configuration with the start decision
applied, and the records the service artifacts need. Import errors
propagate; the caller owns the failure reporting (the power-flow service
writes a diagnostic cgmes_import_report.md from what can still be read).
"""
function _import_cgmes(path::AbstractString, cfg::SparlectraConfig; name::AbstractString, run_kind::Symbol = :powerflow, phase_callback = phase -> nothing)
  cgmes_cfg = cfg.cgmes
  paths, boundary_autodetected = _cgmes_delivery_paths(path, cgmes_cfg)
  boundary_autodetected && phase_callback("cgmes_boundary_autodetected")
  # Only the power-flow run models HVDC per the configured mode; every other
  # run kind keeps the plain injection form, exactly the behavior the
  # services had before the shared mapping.
  hvdc_mode = run_kind === :powerflow ? cgmes_cfg.hvdc_mode : :injections
  hvdc_mode === cgmes_cfg.hvdc_mode || @info "CGMES hvdc_mode $(hvdc_mode) for run kind $(run_kind) (configured $(cgmes_cfg.hvdc_mode) applies to power-flow runs only)"
  result = importCGMES(cfg; path = length(paths) == 1 ? paths[1] : paths, name = name, hvdc_mode = hvdc_mode)
  # cgmes_import.start_values wins over power_flow(.start_mode).flatstart on
  # CGMES runs: :flat = synthetic flat start, :dc = flat start magnitudes
  # with DC angles, :sv = the imported SvVoltage state with every competing
  # start-value machine forced off. `auto` resolves only now: whether the
  # delivery actually carries a usable SvVoltage state is an import result,
  # not a configuration property. A delivery is built around its own
  # operating point, so starting there is the honest default; a delivery
  # without SV takes the flat start. Not the DC start: on a large delivery
  # without SV the flat start (PV and PQ buses at the island mean)
  # converged and the DC start from the same magnitudes diverged.
  sv_bus_count = length(result.net.nodeVec) - length(result.no_sv_buses)
  # power_flow.flatstart is the one start switch the Settings page offers;
  # under auto it asks for the flat start on a CGMES run as well, an explicit
  # sv, dc or flat here still wins
  flat_asked = cfg.powerflow.start_mode.flatstart
  effective_start_values = if cgmes_cfg.start_values === :auto
    sv_bus_count > 0 && !flat_asked ? :sv : :flat
  else
    cgmes_cfg.start_values
  end
  run_powerflow, start_overridden = _cgmes_start_values_powerflow(cfg.powerflow, effective_start_values)
  run_config = _copy_sparlectra_with_powerflow(cfg, run_powerflow)
  start_decision = string(
    "CGMES start values: ", effective_start_values,
    cgmes_cfg.start_values === :auto ? string(" (auto: ", sv_bus_count > 0 ? (flat_asked ? "power_flow.flatstart asks for the flat start" : "delivery carries SvVoltage for $(sv_bus_count) bus(es)") : "no SvVoltage in this delivery", ")") : "",
    effective_start_values === :sv ? " (imported SvVoltage state; start-value machines forced off: start_projection, dc_seed_unconditional, start_current_iteration, apslf_start)" :
    effective_start_values === :dc ? " (flat start magnitudes with DC power flow angles)" : " (synthetic flat start)",
    isempty(start_overridden) ? "" : string(", overrides: ", join(start_overridden, ", ")),
  )
  return (result = result, run_config = run_config, paths = paths, boundary_autodetected = boundary_autodetected, sv_bus_count = sv_bus_count, effective_start_values = effective_start_values, start_decision = start_decision, start_overridden = start_overridden)
end

const DTF_FOR001_UNSUPPORTED_DCLINE_MESSAGE = "DC lines are currently not supported by the native DTF/MATPOWER power-flow path."

# Resolve the delivery parts of one CGMES run: the case itself, any extra
# parts from cgmes_import.path (typically the boundary set), and, for a bare
# base case, a boundary delivery sitting next to it in the same directory
# (ENTSO-E names them "...Boundary..." or "..._BD_..."). Returns the path list
# plus whether the boundary was autodetected. Shared by the power-flow CGMES
# branch and the short-circuit service run.
function _cgmes_delivery_paths(case_path::AbstractString, cgmes_cfg)::Tuple{Vector{String},Bool}
  extra = filter(!isempty, strip.(split(cgmes_cfg.path, ';')))
  paths = String[String(case_path)]
  for p in extra
    p == case_path || push!(paths, String(p))
  end
  length(paths) > 1 && return paths, false
  neighbours = try
    readdir(dirname(abspath(case_path)))
  catch
    String[]
  end
  candidates = String[]
  for n in neighbours
    occursin(r"(?i)boundary|_bd_|_bd\.", n) || continue
    cand = joinpath(dirname(abspath(case_path)), n)
    cand == abspath(case_path) && continue
    (isdir(cand) || endswith(lowercase(n), ".zip")) || continue
    push!(candidates, cand)
  end
  isempty(candidates) && return paths, false
  # Several boundary sets in one directory (the MicroGrid and the MiniGrid
  # test configurations side by side): take the first one that resolves the
  # topology references of this case. The first by name alone paired MiniGrid
  # with the MicroGrid boundary and the import failed. None resolves: keep the
  # first, the import then reports what is missing.
  if length(candidates) > 1
    for cand in candidates
      CGMESImporter.summarizeCGMES(path = [String(case_path), cand]).boundary_missing_hint && continue
      push!(paths, cand)
      return paths, true
    end
  end
  push!(paths, first(candidates))
  return paths, true
end

function _reject_dtf_dcline_like_content!(case_path::AbstractString)
  # open(...) do closes the handle even when the ArgumentError below aborts
  # the scan mid-file; eachline(path) would keep the descriptor open until GC
  # (blocks file deletion on Windows, EBUSY).
  open(case_path) do io
    for (line_no, line) in enumerate(eachline(io))
      if occursin(r"(?i)\b(HVDC|DCLINE|DC\s*LINE)\b", line)
        throw(ArgumentError("unsupported_dtf_dc_line at line $(line_no): $(DTF_FOR001_UNSUPPORTED_DCLINE_MESSAGE)"))
      end
    end
  end
  return nothing
end
# The key index a measurement table of an imported case is read with: mRIDs
# when the import kept a CGMES model (provenance "cgmes_result"), element
# names otherwise. The SE service decides the same way.
function _measurement_key_index(imported)::MeasurementKeyIndex
  cg = get(imported.provenance, "cgmes_result", nothing)
  return cg === nothing ? nameMeasurementKeys(imported.net) : cgmesMeasurementKeys(cg)
end
