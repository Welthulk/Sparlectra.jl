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

# file: lib/SparlectraAdapters/src/import_context.jl
# purpose: the run_sparlectra side of the format importers: case file
#          resolution and the import contexts of MATPOWER, PowSyBl and DTF,
#          registered with the core importer registry (moved from
#          src/acpflow/import_context.jl)

# The standard MATPOWER reading: degrees, sign +1, ratio as stored, bus shunt
# as admittance. It satisfies the power balance of every case of the
# grid-bench study; a run at this reading says nothing about conventions
# (0.30.0), a run away from it marks the experimental feature in its logs.
function _matpower_conventions_standard(cfg::SparlectraConfig)::Bool
  mat = cfg.matpower
  return mat.shift_unit === :deg && mat.shift_sign == 1.0 && mat.ratio === :normal && cfg.model.bus_shunt_model === :admittance
end

"""
    _cgmes_start_values_powerflow(pf_cfg, start_values) -> (PowerFlowConfig, overridden::Vector{String})

Apply `cgmes_import.start_values` to the power-flow configuration of one CGMES
run. `:flat` forces a synthetic flat start; `:dc` the DC start of
`_dc_seed_rectangular_angles!` (`start_mode.dc_seed_unconditional`, flat start
magnitudes, DC angles, the solve reads them with `flatstart = false`); it
needs the rectangular solver without `apslf_start` and throws an
`ArgumentError` otherwise. `:sv` keeps the imported SvVoltage
state and force-disables every competing start-value machine, the same set the
fixed-reference self-check forces off in `_self_check_forced_overrides`
(run_self_check.jl); keep the two lists aligned. Returns the adjusted config
plus the effective config keys that were overridden (for the decision line in
run.log/cgmes_import_report.md). MATPOWER/DTF runs never call this.
"""
function _cgmes_start_values_powerflow(pf_cfg::PowerFlowConfig, start_values::Symbol)
  overridden = String[]
  if start_values === :flat
    pf_cfg.start_mode.flatstart || push!(overridden, "power_flow.flatstart=false")
    return _copy_powerflow_with(pf_cfg; start_mode = _copy_start_mode_with(pf_cfg.start_mode; flatstart = true)), overridden
  end
  if start_values === :dc
    _cgmes_dc_start_possible(pf_cfg) || throw(ArgumentError("cgmes_import.start_values=dc needs power_flow.solver=rectangular and power_flow.apslf_start.enabled=false (the DC start seeds the rectangular Newton-Raphson solve); got solver=$(pf_cfg.solver), apslf_start.enabled=$(pf_cfg.apslf_start.enabled)."))
    pf_cfg.start_mode.flatstart && push!(overridden, "power_flow.flatstart=true")
    pf_cfg.start_mode.dc_seed_unconditional || push!(overridden, "power_flow.start_mode.dc_seed_unconditional=false")
    return _copy_powerflow_with(pf_cfg; start_mode = _copy_start_mode_with(pf_cfg.start_mode; flatstart = false, dc_seed_unconditional = true)), overridden
  end
  start_values === :sv || throw(ArgumentError("cgmes_import.start_values must be one of $(CGMES_START_VALUES_VALUES); got $(start_values)."))
  pf_cfg.start_mode.flatstart && push!(overridden, "power_flow.flatstart=true")
  pf_cfg.start_mode.start_projection && push!(overridden, "power_flow.start_mode.start_projection=true")
  pf_cfg.start_mode.dc_seed_unconditional && push!(overridden, "power_flow.start_mode.dc_seed_unconditional=true")
  pf_cfg.start_mode.rotate_behind_pst && push!(overridden, "power_flow.start_mode.rotate_behind_pst=true")
  pf_cfg.start_current_iteration.enabled && push!(overridden, "power_flow.start_current_iteration.enabled=true")
  pf_cfg.apslf_start.enabled && push!(overridden, "power_flow.apslf_start.enabled=true")
  start_mode = _copy_start_mode_with(pf_cfg.start_mode; flatstart = false, start_projection = false, dc_seed_unconditional = false, rotate_behind_pst = false)
  return _copy_powerflow_with(pf_cfg; start_mode = start_mode, start_current_iteration = _copy_start_current_iteration_with(pf_cfg.start_current_iteration; enabled = false), apslf_start = ApslfStartConfig(enabled = false, order = pf_cfg.apslf_start.order)), overridden
end

# the DC start seeds the rectangular Newton-Raphson solve and excludes the
# APSLF start (the checks of power_flow.start_mode.dc_seed_unconditional)
_cgmes_dc_start_possible(pf_cfg::PowerFlowConfig)::Bool = pf_cfg.solver === :rectangular && !pf_cfg.apslf_start.enabled

function _uses_projected_matpower_start(start::StartModeConfig)::Bool
  return start.flatstart && (start.voltage_mode in (:all_bus_vm, :profile_blend) || start.angle_mode in (:bus_va_blend, :matpower_va))
end

function _copy_sparlectra_with_projected_matpower_start(cfg::SparlectraConfig)::SparlectraConfig
  start_mode = _copy_start_mode_with(cfg.powerflow.start_mode; flatstart = false)
  return _copy_sparlectra_with_powerflow(cfg, _copy_powerflow_with(cfg.powerflow; start_mode = start_mode))
end

# the context functions take the resolved file and the run configuration and
# return what _import_sparlectra_context returns; registered as
# `import_context` of their importer (SparlectraAdapters.__init__)

  # PowSyBl bundle or IIDM file: the adapter builds the network directly;
  # the net parameters are stamped here, once, with the run configuration
function _import_powsybl_context(filename::String, cfg::SparlectraConfig; performance_profile = nothing)
  phase_callback = performance_profile isa AbstractDict ? get(performance_profile, :phase_callback, phase -> nothing) : phase -> nothing
  phase_callback("reading_powsybl_bundle")
  net, _, _ = _perf_profile_time!(performance_profile, :powsybl_import) do
    _import_powsybl(filename, powsybl_adapter_options(cfg); name = basename(filename))
  end
  apply_config_net_parameters!(net, cfg)
  return (net = net, config = cfg, projected_start_applied = false, auto_profile_result = nothing, auto_profile_overrides = Dict{String,Any}())
end

  # DTF deck (the resolution above has let it through by its content): the
  # importer builds the network directly, with the model options of the
  # run configuration, as import_case does for the services
function _import_dtf_context(filename::String, cfg::SparlectraConfig; performance_profile = nothing)
  phase_callback = performance_profile isa AbstractDict ? get(performance_profile, :phase_callback, phase -> nothing) : phase -> nothing
  model_cfg = cfg.model
  phase_callback("reading_dtf_deck")
  net = _perf_profile_time!(performance_profile, :dtf_import) do
    _reject_dtf_dcline_like_content!(filename)
    DTFImporter.build_net(DTFImporter.read_dtf(filename); bus_shunt_model = model_cfg.bus_shunt_model, tap_changer_model = model_cfg.tap_changer_model)
  end
  apply_config_net_parameters!(net, cfg)
  return (net = net, config = cfg, projected_start_applied = false, auto_profile_result = nothing, auto_profile_overrides = Dict{String,Any}())
end

# a UCTE-DEF file: direct build with the model options of the run
# configuration, as import_case does for the services
function _import_ucte_context(filename::String, cfg::SparlectraConfig; performance_profile = nothing)
  phase_callback = performance_profile isa AbstractDict ? get(performance_profile, :phase_callback, phase -> nothing) : phase -> nothing
  phase_callback("reading_ucte_file")
  messages = String[]
  net = _perf_profile_time!(performance_profile, :ucte_import) do
    import_net(UCTEAdapter(), UCTEImporter.read_ucte(filename), ucte_adapter_options(cfg); messages = messages)
  end
  _log_ucte_notices(filename, messages)
  apply_config_net_parameters!(net, cfg)
  return (net = net, config = cfg, projected_start_applied = false, auto_profile_result = nothing, auto_profile_overrides = Dict{String,Any}())
end

# a MATPOWER case (.m or .jl): parse, optional auto profile, direct build
function _import_matpower_context(filename::String, cfg::SparlectraConfig; performance_profile = nothing)
  phase_callback = performance_profile isa AbstractDict ? get(performance_profile, :phase_callback, phase -> nothing) : phase -> nothing
  extension = lowercase(splitext(filename)[2])
  pf_cfg = cfg.powerflow
  mat_cfg = cfg.matpower
  model_cfg = cfg.model
  phase_callback("reading_matpower_case")
  phase_callback(extension == ".jl" ? "loading_julia_case" : "parsing_matpower_file")
  mpc = _perf_profile_time!(performance_profile, :matpower_case_parse) do
    MatpowerIO.read_case(filename; legacy_compat = true)
  end
  if mpc !== nothing && mat_cfg.matpower_dcline_mode !== :pf_injections
    try
      MatpowerIO.assert_no_active_dcline(mpc; casefile = filename)
    catch err
      if err isa MatpowerIO.UnsupportedMatpowerDclineError
        details = err.details
        println(stdout, "matpower_dcline_detected")
        println(stdout, "matpower_dcline_unsupported")
        println(stdout, "powerflow_aborted_unsupported_matpower_dcline")
        println(stdout, err.message)
        if performance_profile isa AbstractDict
          performance_profile[:unsupported_matpower_dcline] = details
        end
      end
      rethrow()
    end
  end
  auto_profile_result = nothing
  auto_profile_overrides = Dict{String,Any}()
  # The importer's option dump is DIAGNOSTIC output, so it follows
  # output.console_auto_profile like the analysis below: at :full the whole
  # list, otherwise one line naming the case. Printing twelve MATPOWER
  # option lines before every run made the tool read like a MATPOWER
  # front end.
  # 0.30.1: with the scan off and every convention at its standard value the
  # option dump stays silent whatever console_auto_profile says (an option
  # that is off prints no sub-parameters)
  conventions_in_play = cfg.matpower.auto_profile !== :off || !_matpower_conventions_standard(cfg)
  if cfg.output.console_auto_profile === :full && conventions_in_play
    println(stdout, "Runtime casefile: ", filename)
    print_matpower_import_runtime_options(stdout, "experimental: Original MATPOWER import options", cfg)
  else
    println(stdout, "Case: ", filename)
  end
  if cfg.matpower.auto_profile !== :off
    phase_callback("matpower_auto_profile")
    auto_profile_result = _perf_profile_time!(performance_profile, :matpower_auto_profile) do
      run_matpower_import_auto_profile(mpc, cfg)
    end
    # the profile's decisions as dotted overrides, computed as
    # the flat difference between the incoming and the rewritten effective
    # configuration; carried on the imported case for the services
    auto_profile_overrides = _config_flat_difference(cfg, auto_profile_result.config)
    for (k, v) in sort!(collect(auto_profile_overrides); by = first)
      println(stdout, "experimental auto_profile: ", k, " = ", v)
    end
    cfg = auto_profile_result.config
    pf_cfg = cfg.powerflow
    mat_cfg = cfg.matpower
    model_cfg = cfg.model
    if performance_profile isa AbstractDict
      performance_profile[:matpower_auto_profile_result] = auto_profile_result
      performance_profile[:matpower_auto_profile_casefile] = filename
    end
    if mat_cfg.auto_profile_log
      write_matpower_import_auto_profile(stdout, auto_profile_result, cfg; casefile = filename)
    end
  elseif cfg.output.console_auto_profile === :full && conventions_in_play
    print_matpower_import_runtime_options(stdout, "experimental: Final effective MATPOWER import options", cfg)
  elseif cfg.output.console_auto_profile !== :off && !_matpower_conventions_standard(cfg)
    # the scan is off and a convention was set away from the standard
    # reading: name the three that move results, on ONE line, marked as
    # the experimental feature they are. At the standard reading nothing is
    # written about conventions (0.30.0 rule: the standard reading passes
    # the power-balance check on every case of the study, so there is
    # nothing to report); the full set stays in effective_config.yaml.
    println(stdout, "experimental: Import conventions: ratio=", cfg.matpower.ratio, ", shift=", cfg.matpower.shift_unit,
            " (sign ", cfg.matpower.shift_sign, "), bus shunt=", cfg.model.bus_shunt_model)
  end
  phase_callback("building_sparlectra_net")
  # the MATPOWER importer builds its network DIRECTLY;
  # no intermediate SCFCase, no re-encoding, no loss. Converting into SCF
  # is an explicit action elsewhere (convert_case), never a step in here.
  net = _perf_profile_time!(performance_profile, :network_construction) do
    createNetFromMatPowerCase(
      mpc = mpc,
      log = false,
      flatstart = pf_cfg.start_mode.flatstart,
      cooldown = pf_cfg.qlimits.cooldown_iters,
      q_hyst_pu = pf_cfg.qlimits.hysteresis_pu,
      enable_pq_gen_controllers = mat_cfg.enable_pq_gen_controllers,
      bus_shunt_model = model_cfg.bus_shunt_model,
      matpower_shift_sign = mat_cfg.shift_sign,
      matpower_shift_unit = mat_cfg.shift_unit,
      matpower_ratio = mat_cfg.ratio,
      tap_changer_model = model_cfg.tap_changer_model,
      matpower_pv_voltage_source = mat_cfg.pv_voltage_source,
      matpower_pv_voltage_mismatch_tol_pu = mat_cfg.pv_voltage_mismatch_tol_pu,
      apply_bus_names = mat_cfg.apply_bus_names,
      apply_branch_names = mat_cfg.apply_branch_names,
      apply_branch_kind = mat_cfg.apply_branch_kind,
      import_for001_contingencies = mat_cfg.import_for001_contingencies,
      matpower_dcline_mode = mat_cfg.matpower_dcline_mode,
      preallocate_network = model_cfg.preallocate_network,
      preallocate_min_buses = model_cfg.preallocate_min_buses,
    )
  end
  MatpowerIO.apply_mp_isolated_buses!(net, mpc)
  MatpowerIO.apply_mp_bus_vmva_init!(net, mpc; flatstart = pf_cfg.start_mode.flatstart)
  # the net-parameter stamping happens
  # exactly once PER IMPORTER, and this is the MATPOWER importer's once. Do
  # not pull the four format call sites back together; each importer owns
  # its stamping where it finishes.
  apply_config_net_parameters!(net, cfg)
  net.bus_shunt_model = normalize_bus_shunt_model(model_cfg.bus_shunt_model)
  if performance_profile isa AbstractDict
    # the construction-report shape (counts plus the per-stage placeholder
    # block the performance log prints); the real timing is
    # :network_construction of the direct importer
    performance_profile[:network_construction_nbus] = length(net.nodeVec)
    performance_profile[:network_construction_nbranch] = length(net.branchVec)
    performance_profile[:network_construction_ngen] = count(ps -> isGenerator(ps), net.prosumpsVec)
    performance_profile[:network_construction_subtimings] = Dict(
      :matpower_data_normalization => 0.0,
      :net_object_creation => 0.0,
      :bus_import => 0.0,
      :branch_import => 0.0,
      :generator_prosumer_import => 0.0,
      :shunt_import => 0.0,
      :pq_generator_controller_setup => 0.0,
      :bus_branch_dictionary_construction => 0.0,
      :validation_post_import_consistency => 0.0,
    )
  end
  # the flat-start decision is the RUN's, not the case's
  net.flatstart = pf_cfg.start_mode.flatstart
  phase_callback("applying_import_options")
  projected_start_applied = false
  if pf_cfg.start_mode.flatstart && (pf_cfg.start_mode.voltage_mode != :classic || pf_cfg.start_mode.angle_mode != :classic)
    phase_callback("preparing_start_values")
    _apply_start_modes!(net, _matpower_raw_starts(mpc), pf_cfg.start_mode; performance_profile = performance_profile)
    if _uses_projected_matpower_start(pf_cfg.start_mode)
      net.flatstart = false
      projected_start_applied = true
    end
  end
  run_cfg = projected_start_applied ? _copy_sparlectra_with_projected_matpower_start(cfg) : cfg
  projected_start_applied && @debug "MATPOWER projected start applied; effective solver flatstart disabled for this run."
  return (net = net, config = run_cfg, projected_start_applied = projected_start_applied, auto_profile_result = auto_profile_result, auto_profile_overrides = auto_profile_overrides)
end

# run_sparlectra case arguments per format (the `resolve` of each registered
# importer); `nothing` hands the argument on to the next format
# a PowSyBl source (a .powsybl bundle directory or an IIDM file) is handed
# to its adapter as given; the content decides, not the suffix
_resolve_powsybl_casefile(c::String, path::Union{Nothing,String}) = can_import_case(PowsyblAdapter, c) ? abspath(c) : nothing

# a DTF deck is taken by what it holds: the same detection as for the
# services, which refuses a .DAT file without the marks of the format (a
# result report, any other text) with the reason
function _resolve_dtf_casefile(c::String, path::Union{Nothing,String})
  lowercase(splitext(c)[2]) == ".dat" || return nothing
  deck = path === nothing ? c : joinpath(path, c)
  isfile(deck) || error("File $(deck) not found")
  return detect_case_format(deck) === :dtf_for001 ? abspath(deck) : nothing
end

# a UCTE-DEF file (.uct): next to `path` or as given, detected by content
function _resolve_ucte_casefile(c::String, path::Union{Nothing,String})
  lowercase(splitext(c)[2]) == ".uct" || return nothing
  file = path === nothing ? c : joinpath(path, c)
  isfile(file) || error("File $(file) not found")
  return detect_case_format(file) === :ucte ? abspath(file) : nothing
end

# a MATPOWER case (.m, .jl): next to `path`, explicit or cwd-relative, the
# legacy data/mpower folder of a checkout, or a bare case name from the case
# cache (download on demand)
function _resolve_matpower_casefile(c::String, path::Union{Nothing,String})
  lowercase(splitext(c)[2]) in (".m", ".jl") || return nothing
  if path !== nothing
    filename = joinpath(path, c)
    isfile(filename) || error("File $(filename) not found")
    return filename
  end
  # explicit or cwd-relative path
  isfile(c) && return abspath(c)
  # legacy dev-checkout convention: <cwd>/data/mpower/<case>
  legacy = joinpath(pwd(), "data", "mpower", c)
  isfile(legacy) && return legacy
  # a path-like argument that does not exist must fail explicitly instead of
  # being treated as a downloadable bare case name
  occursin(r"[\\/]", c) && error("File $(c) not found")
  # bare case name: same resolution as run_sparlectra_cases (case cache,
  # download on demand); removes the pwd() dependency for registered installs
  return ensure_casefile(c)
end
