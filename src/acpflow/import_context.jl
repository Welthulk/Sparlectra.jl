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

# file: src/acpflow/import_context.jl
# purpose: casefile resolution and import-context helpers for the framework
#          runner: SCF and SCF series import into a Net (every other format
#          through the importer registry), config copy helpers, and PV/PQ
#          lock-bus resolution

function _resolve_sparlectra_casefile(casefile::String, path::Union{Nothing,String})::String
  ext = lowercase(splitext(casefile)[2])
  c = String(strip(casefile))
  # an SCF time series zip, decided by its manifest
  series = path === nothing ? c : joinpath(path, c)
  is_scf_series(series) && return abspath(series)
  # the formats a package registered decide on their own files (PowSyBl
  # bundle or IIDM file, DTF deck, MATPOWER case)
  for imp in _case_importers()
    imp.resolve === nothing && continue
    found = imp.resolve(c, path)
    found === nothing || return found
  end
  # .json is the Sparlectra Case Format (#342), handled by its own reader
  if ext != ".json"
    isempty(_case_importers()) && throw(ArgumentError(_no_case_importer_message(string("run_sparlectra: ", repr(c), " is not a Sparlectra case file."))))
    throw(ArgumentError("run_sparlectra: file extension $(ext) is not supported; use .m, .jl, .json (Sparlectra Case Format), an SCF time series (.zip with series.json), a DTF deck (.DAT), a .powsybl bundle directory or an .xiidm file."))
  end
  if path !== nothing
    filename = joinpath(path, c)
    isfile(filename) || error("File $(filename) not found")
    return filename
  end
  isfile(c) && return abspath(c)
  error("File $(c) not found")
end

function _resolve_matpower_lock_pv_to_pq_buses(net::Net, buses::AbstractVector{Int}; verbose::Int = 0)::Vector{Int}
  isempty(buses) && return Int[]

  orig_to_net = Dict{Int,Int}()
  sizehint!(orig_to_net, length(net.busOrigIdxDict))
  for (net_idx, orig_idx) in net.busOrigIdxDict
    orig_to_net[Int(orig_idx)] = Int(net_idx)
  end

  resolved = Int[]
  nb = length(net.nodeVec)
  for bus in buses
    b = Int(bus)
    if haskey(orig_to_net, b)
      push!(resolved, orig_to_net[b])
    elseif 1 <= b <= nb
      push!(resolved, b)
    else
      verbose > 0 && @warn "Configured MATPOWER PV/PQ lock bus was not found and will be ignored" bus = b
    end
  end
  unique!(resolved)
  sort!(resolved)
  return resolved
end


function _copy_qlimits_with(ql::QLimitConfig; kwargs...)::QLimitConfig
  fields = NamedTuple{fieldnames(QLimitConfig)}(getfield.(Ref(ql), fieldnames(QLimitConfig)))
  return QLimitConfig(; fields..., kwargs...)
end

function _copy_start_mode_with(start::StartModeConfig; kwargs...)::StartModeConfig
  fields = NamedTuple{fieldnames(StartModeConfig)}(getfield.(Ref(start), fieldnames(StartModeConfig)))
  return StartModeConfig(; fields..., kwargs...)
end

function _copy_powerflow_with(pf::PowerFlowConfig; kwargs...)::PowerFlowConfig
  fields = NamedTuple{fieldnames(PowerFlowConfig)}(getfield.(Ref(pf), fieldnames(PowerFlowConfig)))
  return PowerFlowConfig(; fields..., kwargs...)
end

function _copy_sparlectra_with_powerflow(cfg::SparlectraConfig, powerflow::PowerFlowConfig)::SparlectraConfig
  # Field splat instead of an explicit keyword list: the old hand-written list
  # silently dropped `cgmes` and `webui`, resetting them to defaults on every
  # copy (latent: the previous callers never read those fields afterwards).
  fields = NamedTuple{fieldnames(SparlectraConfig)}(getfield.(Ref(cfg), fieldnames(SparlectraConfig)))
  return SparlectraConfig(; fields..., powerflow = powerflow)
end

function _copy_start_current_iteration_with(cfg::StartCurrentIterationConfig; kwargs...)::StartCurrentIterationConfig
  fields = NamedTuple{fieldnames(StartCurrentIterationConfig)}(getfield.(Ref(cfg), fieldnames(StartCurrentIterationConfig)))
  return StartCurrentIterationConfig(; fields..., kwargs...)
end


"""
    _flatstart_profile_config(cfg) -> (SparlectraConfig, overridden::Vector{String})

The one place that decides what a flat start means for a run. With
`power_flow.flatstart = true` the run really starts flat: every PQ and PV
bus at the mean setpoint of its island and the slack angle (behind phase
shifters plus their shifts when `power_flow.start_mode.rotate_behind_pst`
is set, see `initialVrect`), the slack at its setpoint, and the voltages stored in the case file (MATPOWER `VM`/`VA`, SCF start
state) are ignored.
For this run the flat start switches off every machine that would replace
the flat profile by another one:

- the start projection with its DC and blend candidates
  (`start_mode.start_projection`),
- the unconditional DC seed (`start_mode.dc_seed_unconditional`),
- the two start modes (`start_mode.angle_mode`, `start_mode.voltage_mode`
  go `classic`; the non-classic ones read the stored columns or request
  DC angles),
- the ratio-profile candidate (`start_mode.ratio_profile`). The first
  solve runs no projection and would not use it anyway; switching it off
  here keeps it out of the projections that the rescue ladder
  (`:settled_qlimits`, `:dc_seed`) and the auto mode (`L3_full_projection`)
  run from the flat profile later in the same run.

One thing stays because it keeps the flat profile's meaning on networks
with off-nominal transformers: auxiliary buses (three-winding star points)
start at the ratio of their stiffest winding (`_aux_bus_flat_start!`, on
every flat start of the solver). Under a flat start the ratio profile acts
on auxiliary buses only, PQ buses keep 1.0 pu.

The current-iteration pre-solve (`start_current_iteration.enabled`) and the
APSLF start (`apslf_start.enabled`) follow their own keys, both off by
default: they iterate from the flat vector instead of replacing it by a
projected one, and a user who switches them on asks for them explicitly.

This reverses #463 (flat start sets only the profile, every start machine
follows its own key): the configuration template carries
`start_projection: true`, the Web UI has no control for it, and a flat start
selected in the Web UI still ran from the DC start (seen on sp_case118).

Called at the run boundary (`import_case`, `_run_sparlectra`, the QSTS
runners `_run_qsts` and `_run_qsts_series`), so the service, the library
entry points, QSTS and the Web UI see the same start. A CGMES import applies
it after the `cgmes_import.start_values` decision. The
rescue ladder after a failed first solve and `power_flow.mode = auto` set
their own start machines on top and are recorded as such. The stored
configuration is left as it is; the returned list names every overridden
key for the run log.
"""
function _flatstart_profile_config(cfg::SparlectraConfig)
  pf = cfg.powerflow
  sm = pf.start_mode
  sm.flatstart || return cfg, String[]
  overridden = String[]
  sm.start_projection && push!(overridden, "power_flow.start_mode.start_projection=false")
  sm.dc_seed_unconditional && push!(overridden, "power_flow.start_mode.dc_seed_unconditional=false")
  sm.angle_mode === :classic || push!(overridden, "power_flow.start_mode.angle_mode=classic")
  sm.voltage_mode === :classic || push!(overridden, "power_flow.start_mode.voltage_mode=classic")
  sm.ratio_profile && push!(overridden, "power_flow.start_mode.ratio_profile=false")
  isempty(overridden) && return cfg, overridden
  start_mode = _copy_start_mode_with(sm; start_projection = false, dc_seed_unconditional = false, angle_mode = :classic, voltage_mode = :classic, ratio_profile = false)
  return _copy_sparlectra_with_powerflow(cfg, _copy_powerflow_with(pf; start_mode = start_mode)), overridden
end

function _resolve_matpower_powerflow_ids_after_import(net::Net, cfg::SparlectraConfig; verbose::Int = 0)::SparlectraConfig
  qlimits = cfg.powerflow.qlimits
  resolved = _resolve_matpower_lock_pv_to_pq_buses(net, qlimits.lock_pv_to_pq_buses; verbose = verbose)
  resolved == qlimits.lock_pv_to_pq_buses && return cfg
  qlimits2 = _copy_qlimits_with(qlimits; lock_pv_to_pq_buses = resolved)
  return _copy_sparlectra_with_powerflow(cfg, _copy_powerflow_with(cfg.powerflow; qlimits = qlimits2))
end


# flat dotted difference of two typed configurations over the sections the
# auto profile may rewrite: the override surface and its log lines
function _config_struct_diff!(out::Dict{String,Any}, prefix::String, a, b)
  for f in fieldnames(typeof(a))
    va = getfield(a, f)
    vb = getfield(b, f)
    path = string(prefix, ".", f)
    if va isa Union{Symbol,AbstractString,Number,Bool,Nothing,AbstractVector,AbstractDict,Tuple} || typeof(va) != typeof(vb)
      isequal(va, vb) || (out[path] = vb isa Symbol ? String(vb) : vb)
    else
      _config_struct_diff!(out, path, va, vb)
    end
  end
  return out
end

function _config_flat_difference(a::SparlectraConfig, b::SparlectraConfig)::Dict{String,Any}
  out = Dict{String,Any}()
  _config_struct_diff!(out, "power_flow", a.powerflow, b.powerflow)
  # the sections other packages registered (the MATPOWER import section)
  for sec in _config_sections()
    _config_struct_diff!(out, sec.yaml_key, getproperty(a, sec.key), getproperty(b, sec.key))
  end
  _config_struct_diff!(out, "model", a.model, b.model)
  return out
end

function _import_sparlectra_context(casefile::AbstractString, path::Union{Nothing,AbstractString}, cfg::SparlectraConfig; performance_profile = nothing)
  filename = _resolve_sparlectra_casefile(casefile, path)
  phase_callback = performance_profile isa AbstractDict ? get(performance_profile, :phase_callback, phase -> nothing) : phase -> nothing
  extension = lowercase(splitext(filename)[2])

  # SCF time series: the power flow runs the base case, with the units the
  # base case parks parked; build_net stamps the net parameters as for SCF.
  # The line names the series in the console and in run.log.
  if is_scf_series(filename)
    phase_callback("reading_scf_series")
    series = _perf_profile_time!(performance_profile, :scf_case_read) do
      read_scf_series(filename)
    end
    println(stdout, "SCF time series ", series.name, ": ", length(series.steps), " steps; the power flow runs the base case")
    net = _perf_profile_time!(performance_profile, :scf_case_build) do
      build_net(series; config = cfg)
    end
    return (net = net, config = cfg, projected_start_applied = false, auto_profile_result = nothing, auto_profile_overrides = Dict{String,Any}())
  end

  # Sparlectra Case Format (#342): a self-describing case file that carries
  # its own model, so it bypasses the MATPOWER parse chain entirely. The
  # reader builds through the same constructors and validates itself.
  if extension == ".json"
    phase_callback("reading_scf_case")
    # build_net applies the net parameters and the shunt-model default with
    # the RESOLVED run configuration (exactly once PER IMPORTER; for SCF
    # that once lives inside build_net)
    scfcase = _perf_profile_time!(performance_profile, :scf_case_read) do
      _cached_document(() -> read_scf_json(filename), (filename,), :scf_case)::SCFCase
    end
    net = _perf_profile_time!(performance_profile, :scf_case_build) do
      build_net(scfcase; config = cfg)
    end
    return (net = net, config = cfg, projected_start_applied = false, auto_profile_result = nothing, auto_profile_overrides = Dict{String,Any}())
  end

  # every other format: the importer a package registered for it
  # (SparlectraAdapters: MATPOWER, PowSyBl, DTF)
  for imp in _case_importers()
    imp.import_context === nothing && continue
    imp.detect(filename) || continue
    return imp.import_context(filename, cfg; performance_profile = performance_profile)
  end
  throw(ArgumentError(_no_case_importer_message(string("run_sparlectra: no registered importer reads ", basename(filename), "."))))
end

# AbstractString on the outside, String on the inside: the service entry
# points hand paths through as AbstractString, and a SubString must not turn
# a run into a MethodError (it did, on a case file carrying its own config).
function _import_sparlectra_net(casefile::AbstractString, path::Union{Nothing,AbstractString}, cfg::SparlectraConfig; performance_profile = nothing)::Net
  return _import_sparlectra_context(String(casefile), path === nothing ? nothing : String(path), cfg; performance_profile = performance_profile).net
end

