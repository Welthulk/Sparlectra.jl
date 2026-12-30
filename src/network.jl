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
# Date: 01.04.2024
# file: src/network.jl
# purpose: the central Net container and its construction API: addBus!,
#          addACLine!, addACLinePerKm!, add2WTrafo!, addProsumer!, addShunt!, addLink! and
#          friends, plus validation, locking, and bus/branch lookup helpers
"""
    Net

The in-memory network: buses, branches, prosumers, shunts, links and the
run-level state the solvers read (Q-limit parameters, flat-start flag,
measurements, solver status). Built by the importers or by the `add*!`
constructors.

# Fields (selection)
- `name::String`: Name of the network.
- `baseMVA::Float64`: Base MVA of the network.
- `nominal_frequency_hz::Float64`: System frequency in Hz. Read where a value given per capacitance becomes a susceptance (`addACLinePerKm!`, the line `c1` of an SCF or PGM file). Set by an SCF file (`meta.f_nom`), otherwise by `model.nominal_frequency_hz` at import (default 50).
- `_frequency_used::Bool`: `true` once a nonzero capacitance became a susceptance with `nominal_frequency_hz`; a network without capacitance in farad (pu values, or `c1 = 0`) leaves it `false`. Read by `nominal_frequency_line` for the run header.
- `_sv_vm_pu::Dict{Int,Float64}`: bus voltage magnitudes of the imported state in pu by bus index (the `SvVoltage` of a CGMES import), empty for other sources; the substitute of the state-estimation range check.
- `slackVec::Vector{Int}`: Vector containing indices of slack buses.
- `vmin_pu::Float64`: Minimum voltage limit in per unit.
- `vmax_pu::Float64`: Maximum voltage limit in per unit.
- `nodeVec::Vector{Node}`: Vector containing nodes in the network.
- `linesAC::Vector{ACLineSegment}`: Vector containing AC line segments.
- `trafos::Vector{PowerTransformer}`: Vector containing power transformers.
- `branchVec::Vector{Branch}`: Vector containing branches in the network.
- `linkVec::Vector{BusLink}`: impedance-less bus links (busbar couplers), see `addLink!`.
- `prosumpsVec::Vector{ProSumer}`: Vector containing prosumers in the network.
- `shuntVec::Vector{Shunt}`: Vector containing shunts in the network.
- `busDict::Dict{String,Int}`: Dictionary mapping bus names to indices.
- `busOrigIdxDict::Dict{Int,Int}`: Dictionary mapping current bus indices to original indices.
- `busOriginalNameDict::Dict{Int,String}`: Optional original source-file bus names keyed by current bus index.
- `totalLosses::Vector{Tuple{Float64,Float64}}`: Vector containing tuples of total power losses.
- `_locked::Bool`: Boolean indicating if the network is locked.
- `flatstart::Bool`: start mode of the power flow (1 pu, and 0 degrees plus the transformer phase shifts on the path from the reference, instead of the stored bus voltages).
- `bus_shunt_model::Symbol`: how bus shunts enter the power flow (`:admittance` or `:voltage_dependent_injection`).
- `measurements::Vector`: State-estimation measurements stored on the network.
- `matpower_branch_metadata::Dict{Int,NamedTuple}`: Optional MATPOWER branch metadata keyed by imported branch index.
- `for001Contingencies::Vector{String}`: Optional FOR001 contingency branch names imported from MATPOWER metadata.
- `matpowerDclineMetadata::Vector{NamedTuple}`: Optional imported MATPOWER DC-line terminal-injection metadata.
- `cgmes_ids::Dict{String,String}`: CGMES mRIDs keyed by structural identity (e.g. `"TN|<bus>"`, `"ACL|<busA>|<busB>|<k>"`); filled by the CGMES importer and reused by the CGMES exporter so exported ids stay stable.
- `equivalent_branch_metadata::Dict{Int,NamedTuple}`: The delivered values of every branch built from a CGMES `EquivalentBranch`, keyed by branch index: `r`, `x`, `r21`, `x21` in ohm on the base `vn_kV` of terminal 1, and `stamped` for the phase stamp of an asymmetric one. The power flow never reads it; it marks the branch as an equivalent branch in the results and lets the CGMES export write the delivered values.
- `distributed_lines::Dict{Int,NamedTuple}`: The total values of every line computed with distributed parameters ([`set_line_model!`](@ref)), keyed by branch index: `r_pu`, `x_pu` and the shunt arms `g_from_pu`, `b_from_pu`, `g_to_pu`, `b_to_pu` of the plain pi circuit. The branch itself holds the pi circuit that is exact at both ends.
- `layout::Union{Nothing,NetLayout}`: the single-line diagram layout ([`NetLayout`](@ref)) from a CGMES DL profile or the `sparlectra.layout` block of an SCF file; `nothing` without one.

# Constructors
- `Net(; name::String, baseMVA::Float64, vmin_pu = 0.9, vmax_pu = 1.1, flatstart = false, bus_shunt_model = :admittance, nominal_frequency_hz = model_config().nominal_frequency_hz, ...)`: Creates an empty `Net` with the given name, base MVA and voltage limits; the remaining keywords set the Q-limit parameters. `nominal_frequency_hz` must be positive (`ArgumentError` otherwise).

# Functions
- `addBus!(; net::Net, ...)`: Adds a bus to the network.
- `addShunt!(; net::Net, ...)`: Adds a shunt to the network.
- `addBranch!(; net::Net, ...)`: Adds a branch to the network.
- `addPIModelACLine!(; net::Net, ...)`: Adds a PI model AC line to the network.
- `addACLine!(; net::Net, ...)`: Adds an AC line from its totals in ohm and siemens.
- `addACLinePerKm!(; net::Net, ...)`: Adds an AC line from values per km and its length.
- `addPIModelTrafo!(; net::Net, ...)`: Adds a transformer with PI model to the network.
- `add2WTrafo!(; net::Net, ...)`: Adds a two-winding transformer to the network.
- `addProsumer!(; net::Net, ...)`: Adds a prosumer to the network.
- `addLink!(; net::Net, fromBus::String, toBus::String, status, iMax_kA)`: Adds a bus link to the network.
- `lockNet!(; net::Net, locked::Bool)`: Locks or unlocks the network.
- `validate!(; net::Net)`: Validates the network.
- `get_bus_vn_kV(; net::Net, busName::String)`: Gets the voltage level of a bus by name.
- `get_vn_kV(; net::Net, busIdx::Int)`: Gets the voltage level of a bus by index.
- `getBusType(; net::Net, busName::String)`: Gets the type of a bus by name.
- `updateBranchParameters!(; net::Net, branchNr::Int, branch::BranchModel)`: Updates the parameters of a branch in the network.
- `setNetBranchStatus!(; net::Net, branchNr::Int, status::Int)`: Sets the status of a branch.
- `setTotalLosses!(; net::Net, pLosses::Float64, qLosses::Float64)`: Sets the total losses of the network.
- `getTotalLosses(; net::Net)`: Gets the total losses of the network.
- `getNetOrigBusIdx(; net::Net, busName::String)`: Gets the original index of a bus in the network.
- `geNetBusIdx(; net::Net, busName::String)`: Gets the index of a bus in the network.
- `hasBusInNet(; net::Net, busName::String)`: Checks if a bus exists in the network.
- `addBusGenPower!(; net::Net, busName::String, p::Float64, q::Float64)`: Adds generator power to a bus.
- `addBusLoadPower!(; net::Net, busName::String, p::Float64, q::Float64)`: Adds load power to a bus.
- `getNetBranch(; net::Net, fromBus::String, toBus::String)`: Retrieves the branch between two specified buses in the network.
"""
mutable struct Net
  name::String
  baseMVA::Float64
  # system frequency in Hz: a property of the network, read wherever a
  # capacitance turns into a susceptance (addACLinePerKm!, SCF/PGM c1)
  nominal_frequency_hz::Float64
  slackVec::Vector{Int}
  vmin_pu::Float64
  vmax_pu::Float64
  nodeVec::Vector{Node}
  linesAC::Vector{ACLineSegment}
  trafos::Vector{PowerTransformer}
  branchVec::Vector{Branch}
  linkVec::Vector{BusLink}
  prosumpsVec::Vector{ProSumer}
  shuntVec::Vector{Shunt}
  busDict::Dict{String,Int}
  busOrigIdxDict::Dict{Int,Int}
  busOriginalNameDict::Dict{Int,String}
  totalLosses::Vector{Tuple{Float64,Float64}}
  totalBusPower::Vector{Tuple{Float64,Float64}}
  _locked::Bool
  flatstart::Bool                     # flatstart flag for power flow initialization
  shuntDict::Dict{Int,Int}
  isoNodes::Vector{Int}
  qLimitLog::Vector{Any}
  cooldown_iters::Int
  q_hyst_pu::Float64
  reenable_v_hyst_pu::Float64         # voltage margin of the PQ->PV release (#375)
  final_q_accept_pu::Float64          # size bound of the final Q-limit check (bounded class up to here)
  qmin_pu::Vector{Float64}            # pro Bus Qmin (p.u.)
  qmax_pu::Vector{Float64}            # pro Bus Qmax (p.u.)
  qLimitInitialPVRows::Vector{Any}    # pre-solve PV Q-limit snapshot
  qLimitEvents::Dict{Int,Symbol}      # BusIdx -> :min | :max (PV→PQ Change)  
  measurements::Vector
  bus_shunt_model::Symbol
  control_result::Union{Nothing,ControlRunResult}
  matpower_branch_metadata::Dict{Int,NamedTuple}
  for001Contingencies::Vector{String}
  matpowerDclineMetadata::Vector{NamedTuple}
  # Outer-loop machine voltage controllers (remote Q-regulation). Typed with
  # the abstract controller type because the concrete MachineVoltageControl is
  # defined after this file; filled via addMachineVoltageControl!.
  machineControls::Vector{AbstractOuterController}
  # CGMES mRIDs keyed by structural identity ("TN|<bus>", "ACL|<busA>|<busB>|<k>", ...).
  # Filled by the CGMES importer, read by the CGMES exporter; empty for nets
  # from other sources (the exporter then mints deterministic uuid5 ids).
  cgmes_ids::Dict{String,String}
  # Delivered r, x, r21, x21 of the branches built from a CGMES
  # EquivalentBranch, keyed by branch index (see the docstring). Export
  # metadata and element-kind marker only: the solver model is the branch.
  equivalent_branch_metadata::Dict{Int,NamedTuple}
  # The plain totals of the lines with distributed parameters, keyed by
  # branch index (see the docstring); the branch holds the exact pi circuit.
  distributed_lines::Dict{Int,NamedTuple}
  # Native short-circuit source records (issue #299): filled by
  # addExternalGrid!, read by runShortCircuit!(net). Carrying data here must
  # never change power-flow results by itself (participationFactor precedent).
  sc_sources::NativeShortCircuitData
  # Persistent HVDC link records (r0.9.9): one entry per link regardless of
  # source (MATPOWER dcline, CGMES DC-topology pair, API) or mode (Stage-0
  # fixed injections or attached pair controller). Read by the result layer;
  # live values always come from the prosumers/controller.
  hvdcLinks::Vector{HvdcLink}
  # Solver status of the most recent rectangular/DC solve on this Net
  # (thread-safety Phase 1: replaces the former global weak-ref registries,
  # which raced under concurrent solves). Contract: one Net is solved by at
  # most one task at a time; deepcopy(net) deliberately carries the status
  # with the copy (the island path relies on per-copy status), and any
  # future saveNet-style serializer must SKIP both fields: they hold solver
  # internals including closures (condition-estimate thunk), not model data.
  _rectangular_pf_status::Any
  _dc_pf_status::Any
  # The configuration this network was BUILT with (`import_case` fills it).
  # `runpf!(net; ...)` without an explicit `config` uses it instead of the
  # globally active configuration, so a net imported under one configuration
  # is not silently solved under another. Found in practice: a whole
  # measurement series ran with the package defaults although every net had
  # been imported with an explicit configuration, and nothing said so; the
  # tell was identical residuals to the last digit across settings that must
  # differ. Same skip rule as the two status fields above: solver/session
  # state, not model data.
  _import_config::Any
  # notices of the tap-model resolver (0.20.0): one line per transformer
  # whose constructed ratio or shift the typed model replaced at build
  tapModelNotices::Vector{String}
  # power mode (0.30.1): the state a repeated solve on this network keeps
  # between solves (Ybus with its fingerprint, the linear-solver context
  # with the symbolic analysis and the Jacobian buffers, the Newton
  # workspace); nothing until the first power-mode solve
  _power_cache::Any
  # the buses markIsolatedBuses! typed Isolated itself because no branch
  # reached them; only these are typed back once a branch of their own
  # connects them again. An import, a bus op or a user call that types a
  # bus Isolated does not enter this list, so that type sticks.
  _marked_iso::Vector{Int}
  # true when the case file stated the frequency (SCF meta.f_nom): the
  # configuration stamp of an import then leaves nominal_frequency_hz alone
  _frequency_from_case::Bool
  # true once a capacitance in farad became a susceptance with
  # nominal_frequency_hz (addACLinePerKm!, the SCF/PGM line c1): a network
  # with susceptances in pu never reads the frequency, and the run header
  # says so
  _frequency_used::Bool
  # link measurement rows of a state-estimation working net (0.60.0): the
  # row models `_se_prepare` builds when it contracts closed-link clusters,
  # read by the prediction of the rows and by a nested `_se_prepare` on the
  # same working net (diagnostics). `nothing` on every other net. Session
  # state like `_power_cache`, not model data.
  _se_link_rows::Any
  # the bus voltage magnitudes of the imported state in pu, keyed by bus
  # index: the SvVoltage of a CGMES import (_ensureBus!), empty for nets
  # from other sources. Unlike _vm_pu of the nodes no solve overwrites it;
  # the range check of the state estimation takes it as the substitute of
  # an implausible voltage measurement (1.0 pu where it has no entry).
  _sv_vm_pu::Dict{Int,Float64}
  # the names of the bus areas (`_area` of the nodes), keyed by area
  # number: the model authority or region of a CGMES import, the SCF block
  # `sparlectra.areas`. Empty when the source names no area (MATPOWER, an
  # SCF file with numbers only); the numbers alone stay valid then.
  area_names::Dict{Int,String}
  # switch actions that changed a link status through setSwitchStatus!
  # (online switching): a caller that caches topology-dependent data
  # compares it with the count it saw; 0 on a new network
  switch_changes::Int
  # the single-line diagram layout (1.5.0): the diagrams of a CGMES DL
  # profile mapped onto the elements, or the `sparlectra.layout` block of an
  # SCF file; nothing for a net without one
  layout::Union{Nothing,NetLayout}

  #! format: off
  function Net(; name::String, baseMVA::Float64, vmin_pu::Float64 = 0.9, vmax_pu::Float64 = 1.1, cooldown_iters::Int = DEFAULT_QLIMIT_CONFIG.cooldown_iters, q_hyst_pu::Float64 = DEFAULT_QLIMIT_CONFIG.hysteresis_pu, reenable_v_hyst_pu::Float64 = DEFAULT_QLIMIT_CONFIG.reenable_v_hyst_pu, final_q_accept_pu::Float64 = 2 * q_hyst_pu, flatstart::Bool = false, bus_shunt_model = :admittance, nominal_frequency_hz::Real = model_config().nominal_frequency_hz)
    shunt_model = normalize_bus_shunt_model(bus_shunt_model)
    _check_nominal_frequency(nominal_frequency_hz, "Net")
    
    new(name, # name
        baseMVA, # baseMVA
        Float64(nominal_frequency_hz), # nominal_frequency_hz
        [], # slackVec
        vmin_pu, # vmin_pu
        vmax_pu, # vmax_pu
        [], # nodeVec
        [], # linesAC
        [], # trafos
        [], # branchVec
        [], # linkVec
        [], # prosumpsVec
        [], # shuntVec
        Dict{String,Int}(), # busDict
        Dict{Int,Int}(), # busOrigIdxDict
        Dict{Int,String}(), # busOriginalNameDict
        [], # totalLosses
        [], # totalBusPower
        false, # _locked
        flatstart,                     # flatstart
        Dict{Int,Int}(),  # shuntDict
        [],                                    # isoNodes
        Any[],                                 # qLimitLog                     
        cooldown_iters,                        # cooldown_iters
        q_hyst_pu,
        reenable_v_hyst_pu,                    # reenable_v_hyst_pu
        final_q_accept_pu,                     # final_q_accept_pu
        [],                                    # qmin_pu
        [],                                    # qmax_pu
        Any[],                                 # qLimitInitialPVRows
        Dict{Int,Symbol}(),
        [],
        shunt_model,
        nothing,
        Dict{Int,NamedTuple}(),
        String[],
        NamedTuple[],
        AbstractOuterController[],                 # machineControls
        Dict{String,String}(),                     # cgmes_ids
        Dict{Int,NamedTuple}(),                    # equivalent_branch_metadata
        Dict{Int,NamedTuple}(),                    # distributed_lines
        NativeShortCircuitData(),                  # sc_sources
        HvdcLink[],                                # hvdcLinks
        nothing,                                   # _rectangular_pf_status
        nothing,                                   # _dc_pf_status
        nothing,                                   # _import_config
        String[],                                  # tapModelNotices
        nothing,                                   # _power_cache
        Int[],                                     # _marked_iso
        false,                                     # _frequency_from_case
        false,                                     # _frequency_used
        nothing,                                   # _se_link_rows
        Dict{Int,Float64}(),                       # _sv_vm_pu
        Dict{Int,String}(),                        # area_names
        0,                                         # switch_changes
        nothing)                                   # layout
  end
  #! format: on
  function Base.show(io::IO, net::Net)
    println(io, "Net: ", net.name)
    println(io, "Base MVA: ", net.baseMVA)
    println(io, "Nodes: ", length(net.nodeVec), ", Lines: ", length(net.linesAC), ", Transformers: ", length(net.trafos), ", Branches: ", length(net.branchVec), ", Links: ", length(net.linkVec), ", Prosumers: ", length(net.prosumpsVec), ", Shunts: ", length(net.shuntVec))
    println(io, "Slack buses: ", net.slackVec, ", flatstart: ", net.flatstart, ", locked: ", net._locked)
    println(io, "Vmin / Vmax: ", net.vmin_pu, " / ", net.vmax_pu)
    println(io, "cooldown_iters: ", net.cooldown_iters, ", q_hyst_pu: ", net.q_hyst_pu, ", reenable_v_hyst_pu: ", net.reenable_v_hyst_pu, ", final_q_accept_pu: ", net.final_q_accept_pu)
    println(io, "Measurements: ", length(net.measurements))
    println(io, "Tap controllers: ", sum(length, (t.side1.controls for t in net.trafos); init = 0) + sum(length, (t.side2.controls for t in net.trafos); init = 0) + sum((isnothing(t.side3) ? 0 : length(t.side3.controls) for t in net.trafos); init = 0))
    isempty(net.machineControls) || println(io, "Machine controllers: ", length(net.machineControls))
  end
end

# deepcopy of a net: the identifier map (cgmes_ids, strings per element of a
# CGMES import) goes over as a Dict of its own that holds the same String
# objects, not string by string. Strings are immutable, so the copy is as
# independent as before. Why: on a CGMES model of 22000 buses the map holds
# 213000 pairs and took more than half of a copy (0.65 s, without it 0.3 s),
# and a run copies the net several times (link merge, island cut, reports).
function Base.deepcopy_internal(net::Net, stackdict::IdDict)
  haskey(stackdict, net) && return stackdict[net]::Net
  haskey(stackdict, net.cgmes_ids) || (stackdict[net.cgmes_ids] = copy(net.cgmes_ids))
  return invoke(Base.deepcopy_internal, Tuple{Any,IdDict}, net, stackdict)
end

# a frequency that is not a positive finite number would turn every line
# capacitance into a wrong susceptance without any other sign (0 gives b = 0)
function _check_nominal_frequency(f, context::AbstractString)
  (f isa Real && !(f isa Bool) && isfinite(f) && f > 0) || throw(ArgumentError("$(context): nominal_frequency_hz must be a positive number in Hz, got $(repr(f))."))
  return nothing
end

# the source name and the header text from the three facts, shared by the
# Net methods below and the SCFCase methods of the SCF reader (a QSTS run
# reports from the series base case, it keeps no Net)
_frequency_source_name(used::Bool, from_case::Bool) = !used ? "not_used" : (from_case ? "case_file" : "configuration")

# 50.0 -> "50 Hz", 59.94 -> "59.94 Hz"
_frequency_hz_text(f::Real) = string(isinteger(f) ? Int(f) : f, " Hz")

function _frequency_line_text(f::Real, used::Bool, from_case::Bool)::String
  used && return string(_frequency_hz_text(f), from_case ? " (case file)" : " (configuration)")
  return from_case ? string("not used (no capacitance in farad); case file states ", _frequency_hz_text(f)) : "not used (no capacitance in farad)"
end

"""
    nominal_frequency_source(net::Net) -> String

Where the system frequency of `net` came from, as the run metadata names it:
`"case_file"` (the case file stated it, SCF `meta.f_nom`) or
`"configuration"` (`model.nominal_frequency_hz`, or the
`nominal_frequency_hz` argument of `Net` in a script) when a capacitance was
converted with it, `"not_used"` when no capacitance in farad entered the
model (susceptances in pu, or `c1 = 0` on every line).
"""
nominal_frequency_source(net::Net)::String = _frequency_source_name(net._frequency_used, net._frequency_from_case)

"""
    nominal_frequency_line(net::Net) -> String

The system frequency for the run header (`run.log`, the result print, the
Web UI result page): `"50 Hz (case file)"` or `"60 Hz (configuration)"`
when a capacitance was converted with it, otherwise
`"not used (no capacitance in farad)"`, followed by
`"; case file states 50 Hz"` when the case file names a frequency all the
same.
"""
nominal_frequency_line(net::Net)::String = _frequency_line_text(net.nominal_frequency_hz, net._frequency_used, net._frequency_from_case)

const BUS_SHUNT_ADMITTANCE = :admittance
const BUS_SHUNT_VOLTAGE_DEPENDENT_INJECTION = :voltage_dependent_injection
const BUS_SHUNT_MODEL_VALUES = (BUS_SHUNT_ADMITTANCE, BUS_SHUNT_VOLTAGE_DEPENDENT_INJECTION)

"""
    normalize_bus_shunt_model(value) -> Symbol

Validate and normalize the bus-shunt modeling option. Supported values are
`"admittance"` and `"voltage_dependent_injection"`.
"""
normalize_bus_shunt_model(model::Symbol)::Symbol = model in BUS_SHUNT_MODEL_VALUES ? model : _normalize_bus_shunt_model(model)
normalize_bus_shunt_model(value)::Symbol = _normalize_bus_shunt_model(value)
function _normalize_bus_shunt_model(value)::Symbol
  s = lowercase(String(value))
  s = replace(s, "-" => "_")
  model = Symbol(s)
  model in BUS_SHUNT_MODEL_VALUES || error("Invalid bus_shunt_model=$(value). Supported values are \"admittance\" and \"voltage_dependent_injection\".")
  return model
end

_shunt_component_model(model::Symbol)::Symbol = model == BUS_SHUNT_ADMITTANCE ? :Y : :VoltageDependentInjection

"""
    bus_shunt_totals_pu(net) -> NamedTuple

Return the count and total per-unit conductance/susceptance of in-service bus
shunts. The totals are based on the stored shunt admittances and are useful for
compact import/configuration logging.
"""
function bus_shunt_totals_pu(net::Net)
  g = 0.0
  b = 0.0
  count = 0
  for sh in net.shuntVec
    sh.status == 0 && continue
    count += 1
    g += real(sh.y_pu_shunt)
    b += imag(sh.y_pu_shunt)
  end
  return (count = count, total_g_pu = g, total_b_pu = b)
end

"""
    log_bus_shunt_model(net) -> Nothing

Emit a compact log message with the selected bus-shunt modeling mode, in-service
bus-shunt count, and aggregate per-unit conductance/susceptance.
"""
function log_bus_shunt_model(net::Net)
  totals = bus_shunt_totals_pu(net)
  @info "Bus shunt model" bus_shunt_model = String(net.bus_shunt_model) bus_shunt_count = totals.count bus_shunt_total_g_pu = totals.total_g_pu bus_shunt_total_b_pu = totals.total_b_pu
end

"""
    showNet(io, net; verbose = false)

Print a component summary of the network; `verbose` lists the elements.
"""
function showNet(io::IO, net::Net; verbose::Bool = false)
  if !verbose
    show(io, net)
    return
  end

  println(io, "==================== Net ====================")
  println(io, "Name:          ", net.name)
  println(io, "Base MVA:      ", net.baseMVA)
  println(io, "Slack buses:   ", net.slackVec)
  println(io, "Vmin / Vmax:   ", net.vmin_pu, " / ", net.vmax_pu)
  println(io, "flatstart:     ", net.flatstart)
  println(io, "_locked:       ", net._locked)

  println(io, "\n--- Dictionaries ---")
  println(io, "busDict:        ", net.busDict)
  println(io, "busOrigIdxDict: ", net.busOrigIdxDict)
  println(io, "shuntDict:      ", net.shuntDict)

  println(io, "\n--- Topology / State ---")
  println(io, "isoNodes:       ", net.isoNodes)

  println(io, "\n--- Q-limit handling ---")
  println(io, "cooldown_iters: ", net.cooldown_iters)
  println(io, "q_hyst_pu:      ", net.q_hyst_pu)
  println(io, "qmin_pu:        ", net.qmin_pu)
  println(io, "qmax_pu:        ", net.qmax_pu)
  println(io, "qLimitEvents:   ", net.qLimitEvents)
  println(io, "measurements:   ", length(net.measurements))

  println(io, "\n--- Aggregates ---")
  println(io, "totalLosses:    ", net.totalLosses)
  println(io, "totalBusPower:  ", net.totalBusPower)

  println(io, "\n--- Q-limit log (", length(net.qLimitLog), ") ---")
  for (i, e) in enumerate(net.qLimitLog)
    println(io, "  [", i, "] ", e)
  end

  println(io, "\n==================== Nodes (", length(net.nodeVec), ") ====================")
  for (i, n) in enumerate(net.nodeVec)
    println(io, "\n[node ", i, "]")
    show(io, n)
  end

  println(io, "\n==================== AC Lines (", length(net.linesAC), ") ====================")
  for (i, l) in enumerate(net.linesAC)
    println(io, "\n[line ", i, "]")
    show(io, l)
  end

  println(io, "\n==================== Transformers (", length(net.trafos), ") ====================")
  for (i, t) in enumerate(net.trafos)
    println(io, "\n[trafo ", i, "]")
    show(io, t)
  end

  println(io, "\n==================== Branches (", length(net.branchVec), ") ====================")
  for (i, b) in enumerate(net.branchVec)
    println(io, "\n[branch ", i, "]")
    show(io, b)
  end

  println(io, "\n==================== Prosumers (", length(net.prosumpsVec), ") ====================")
  for (i, p) in enumerate(net.prosumpsVec)
    println(io, "\n[prosumer ", i, "]")
    show(io, p)
  end

  println(io, "\n==================== Shunts (", length(net.shuntVec), ") ====================")
  for (i, s) in enumerate(net.shuntVec)
    println(io, "\n[shunt ", i, "]")
    show(io, s)
  end

  println(io, "\n==================== Links (", length(net.linkVec), ") ====================")
  for (i, l) in enumerate(net.linkVec)
    println(io, "\n[link ", i, "]")
    show(io, l)
  end
  if length(net.measurements) == 0
    println(io, "\n==================== No measurements ====================")
    return
  else
    Println(io, "\n==================== Mesurements ====================")
    for (i, m) in enumerate(net.measurements)
      println(io, "\n[measurement ", i, "]")
      show(io, m)
    end
  end
  println(io, "\n==================== END Net ====================")
end
# convenience overloads
showNet(net::Net; verbose::Bool = false) = showNet(stdout, net; verbose = verbose)

# --- helpers (lokal) ---
@inline function _push_unique!(v::Vector{Int}, x::Int)
  (findfirst(==(x), v) === nothing) && push!(v, x)
  return v
end
@inline function _delete_item!(v::Vector{Int}, x::Int)
  idx = findfirst(==(x), v)
  (idx !== nothing) && deleteat!(v, idx)
  return v
end

const _setbus_bus_type_warned = Ref(false)
const _legacy_bus_type_trace_keys = ("1", "true", "yes", "on")

@inline function _trace_legacy_bus_type_warnings()::Bool
  return lowercase(get(ENV, "SPARLECTRA_TRACE_LEGACY_BUSTYPE", "0")) in _legacy_bus_type_trace_keys
end

function _legacy_bus_type_caller_hint()::String
  bt = stacktrace()
  for fr in bt
    f = String(fr.file)
    if !occursin("src/network.jl", f)
      return "$(basename(f)):$(fr.line)"
    end
  end
  return "unknown"
end

"""
Sets the type of a bus in the network.

# Parameters:
- `net::Net`: Network object.
- `bus::Int`: Index of the bus.
- `busType::String`: Type of the bus (e.g., "Slack", "PQ", "PV")
"""
function setBusType!(net::Net, bus::Int, busType::String)
  if !_setbus_bus_type_warned[]
    msg = "setBusType! only updates the static node label. Power-flow bus typing is derived from attached prosumers."
    if _trace_legacy_bus_type_warnings()
      msg *= " caller=" * _legacy_bus_type_caller_hint()
    end
    @warn msg
    _setbus_bus_type_warned[] = true
  end
  @assert 1 <= bus <= length(net.nodeVec) "The $bus index is invalid. It must be between 1 and $(length(net.nodeVec))."
  node  = net.nodeVec[bus]
  oldTy = getfield(node, :_nodeType)

  setNodeType!(node, busType)

  newTy = getfield(node, :_nodeType)
  if newTy == Slack && oldTy != Slack
    _push_unique!(net.slackVec, bus)
  elseif oldTy == Slack && newTy != Slack
    _delete_item!(net.slackVec, bus)
  end
  return nothing
end

function setBusType!(net::Net, busName::String, busType::String)
  bus = geNetBusIdx(net = net, busName = busName)
  return setBusType!(net, bus, busType)
end

"""
hasBusInNet: Checks if a bus exists in the network.

Parameters:
- `net::Net`: Network object.
- `busName::String`: Name of the bus to check.

Returns:
- `Bool`: True if the bus exists in the network, otherwise false.
"""
function hasBusInNet(; net::Net, busName::String)::Bool
  return haskey(net.busDict, busName)
end

"""
geNetBusIdx: Gets the index of a bus in the network.

Parameters:
- `net::Net`: Network object.
- `busName::String`: Name of the bus.

Returns:
- `Int`: Index of the bus in the network.
"""
function geNetBusIdx(; net::Net, busName::String)::Int
  idx = get(net.busDict, busName, 0)
  idx == 0 && error("Bus $(busName) not found in the network")
  return idx
end

"""
getNetOrigBusIdx: Gets the original index of a bus in the network.

Parameters:
- `net::Net`: Network object.
- `busName::String`: Name of the bus.

Returns:
- `Int`: Original index of the bus in the network.
"""
function getNetOrigBusIdx(; net::Net, busName::String)::Int
  id = geNetBusIdx(net = net, busName = busName)
  return net.busOrigIdxDict[id]
end

"""
    getBusProsumers(net, busIdx) -> Vector{ProSumer}

Every prosumer attached to the bus.
"""
function getBusProsumers(net::Net, busIdx::Int)::Vector{ProSumer}
  bus_ps = ProSumer[]
  for ps in net.prosumpsVec
    if getPosumerBusIndex(ps) == busIdx
      push!(bus_ps, ps)
    end
  end
  return bus_ps
end

"""
    getEffectiveBusType(net, busIdx) -> NodeType

The bus type as the solver sees it, derived from the attached prosumers
(slack wins over PV, PV over PQ).
"""
function getEffectiveBusType(net::Net, busIdx::Int)::NodeType
  has_slack = false
  has_regulating = false

  for ps in net.prosumpsVec
    getPosumerBusIndex(ps) == busIdx || continue
    if isSlack(ps)
      has_slack = true
    end
    if isGenerator(ps) && isRegulating(ps)
      has_regulating = true
    end
  end

  if has_slack
    return Slack
  elseif has_regulating
    return PV
  else
    return PQ
  end
end

function getEffectiveBusType(; net::Net, busName::String)::NodeType
  busIdx = geNetBusIdx(net = net, busName = busName)
  return getEffectiveBusType(net, busIdx)
end

"""
    _apply_qlimit_net_parameters!(net, qlim::QLimitConfig) -> Net

Stamp the four Q-limit switching parameters of `power_flow.qlimits` onto a
network: `cooldown_iters`, `hysteresis_pu` (field `q_hyst_pu`),
`reenable_v_hyst_pu` and `final_q_accept_pu`. The solver reads these four
from the network only (active set, classic outer loop and the final Q-limit
check), so this function is the one place where the configuration reaches
them. Two callers: `apply_config_net_parameters!` at import, and every
configured solve (`_runpf_config_once!`) right before it starts, so the run
configuration wins over the values the network was imported with.
"""
function _apply_qlimit_net_parameters!(net::Net, qlim::QLimitConfig)
  net.cooldown_iters = qlim.cooldown_iters
  net.q_hyst_pu = qlim.hysteresis_pu
  net.reenable_v_hyst_pu = qlim.reenable_v_hyst_pu
  # the size bound of the final Q-limit check travels with the hysteresis:
  # both are read off the net by every enforcement mode
  net.final_q_accept_pu = qlim.final_q_accept_pu
  return net
end

"""
    apply_config_net_parameters!(net, pf_cfg) -> Net

Stamp the solver-behaviour parameters the configuration owns onto a network:
the Q-limit switching parameters (`_apply_qlimit_net_parameters!`) and the
flat-start flag. The method for a full `SparlectraConfig` also stamps the
system frequency (`model.nominal_frequency_hz`) unless the case file stated
one. Every construction path calls this, and no path carries its own copy of
the assignments, because four paths setting them differently is exactly how a
case file came to run with hysteresis 0 whatever the configuration said.

`bus_shunt_model` is NOT among them on purpose: it is consumed while the
shunts are built (`addShuntMatpower!` reads it from the network at that
moment) and never again, so it has to reach the constructor of the path in
question. Setting it afterwards would change the field without changing a
single shunt.

Reach of the stamps: a CONFIGURED run overrides both. The solver entry passes
`opt_flatstart = start.flatstart` from the run configuration directly (see
`rectangular_network_solver.jl`), and on CGMES runs the
`cgmes_import.start_values` rewrite wins on that route as intended. The
Q-limit switching parameters are stamped again from the run configuration
before every configured solve. The import stamp is what makes config-less
direct solves (`runpf!(net, ...)`, library use, SE internals) follow the
configuration that was in hand at import.
"""
function apply_config_net_parameters!(net::Net, pf_cfg)
  _apply_qlimit_net_parameters!(net, pf_cfg.qlimits)
  net.flatstart = pf_cfg.start_mode.flatstart
  return net
end

function apply_config_net_parameters!(net::Net, cfg::SparlectraConfig)
  apply_config_net_parameters!(net, cfg.powerflow)
  # the system frequency of the run, unless the case file stated its own
  # (SCF meta.f_nom, rank 1); formats without a statement take the key
  net._frequency_from_case || (net.nominal_frequency_hz = cfg.model.nominal_frequency_hz)
  return net
end

"""
    refreshBusTypesFromProsumers!(net)

Rebuild the effective bus types (slack, PV, PQ) from the attached
prosumers. Called once per import; per-element calls made the reader
quadratic.
"""
function refreshBusTypesFromProsumers!(net::Net)
  nbus = length(net.nodeVec)
  has_slack = falses(nbus)
  has_regulating = falses(nbus)

  @inbounds for ps in net.prosumpsVec
    bus = getPosumerBusIndex(ps)
    (1 <= bus <= nbus) || continue
    if isSlack(ps)
      has_slack[bus] = true
    end
    if isGenerator(ps) && isRegulating(ps)
      has_regulating[bus] = true
    end
  end

  empty!(net.slackVec)
  @inbounds for busIdx in eachindex(net.nodeVec)
    if net.nodeVec[busIdx]._nodeType == Isolated
      continue
    end
    node_type = has_slack[busIdx] ? Slack : (has_regulating[busIdx] ? PV : PQ)
    net.nodeVec[busIdx]._nodeType = node_type
    if node_type == Slack
      push!(net.slackVec, busIdx)
    end
  end
  return nothing
end

const _addbus_bus_type_warned = Ref(false)

"""
    addBus!(; net, busName, vn_kV, ...)

Add a bus to the network. Voltage limits default to the network's; `area`,
`zone` and the source bus number are optional identity data.

`busName` is the key of `net.busDict` and the component name of the node.
Only an empty `busName` gives the schematic name `Bus_<idx>_<kV>`
(`Aux_<idx>_<kV>` for an auxiliary bus).

Parameters:
- `net::Net`: Network object.
- `busName::String`: Name of the bus.
- `vn_kV::Float64`: Nominal voltage of the bus in kV.
- `busType::Union{Nothing,String} = nothing`: Legacy static bus label (deprecated, ignored for PF typing).
- `vm_pu::Float64 = 1.0`: Voltage magnitude of the bus in per unit (default is 1.0).
- `va_deg::Float64 = 0.0`: Voltage angle of the bus in degrees (default is 0.0).
- `vmin_pu::Union{Nothing,Float64} = nothing`: Minimum voltage limit in per unit (default is network's vmin_pu).
- `vmax_pu::Union{Nothing,Float64} = nothing`: Maximum voltage limit in per unit (default is network's vmax_pu).
- `isAux::Bool = false`: The bus is auxiliary (three-winding star point, internal node of an importer). The node then carries the component type `AuxBus`, which marks it auxiliary whatever its name.
- `oBusIdx::Union{Nothing,Int} = nothing`: Original bus index (default is nothing).
- `zone::Union{Nothing,Int} = nothing`: Zone index (default is nothing).
- `area::Union{Nothing,Int} = nothing`: Area index (default is nothing).
- `ratedS::Union{Nothing,Float64} = nothing`: Rated power of the bus in MVA (default is nothing).
"""
function addBus!(;
  net::Net,
  busName::String,
  vn_kV::Float64,
  busType::Union{Nothing,String} = nothing,
  vm_pu::Float64 = 1.0,
  va_deg::Float64 = 0.0,
  vmin_pu::Union{Nothing,Float64} = nothing,
  vmax_pu::Union{Nothing,Float64} = nothing,
  isAux::Bool = false,
  oBusIdx::Union{Nothing,Int} = nothing,
  zone::Union{Nothing,Int} = nothing,
  area::Union{Nothing,Int} = nothing,
  ratedS::Union{Nothing,Float64} = nothing,
)
  if !isnothing(busType)
    @assert busType in ["Slack", "SLACK", "PQ", "PV"] "Invalid bus type: $busType"
    if !_addbus_bus_type_warned[]
      msg = "addBus!: `busType` is a legacy input. Power-flow bus typing is derived from attached prosumers."
      if _trace_legacy_bus_type_warnings()
        msg *= " caller=" * _legacy_bus_type_caller_hint()
      end
      @warn msg
      _addbus_bus_type_warned[] = true
    end
  end

  if net._locked
    @error "Network is locked"
  end
  if haskey(net.busDict, busName)
    @error "Bus $busName already exists in the network"
  end
  busIdx = length(net.nodeVec) + 1
  net.busDict[busName] = busIdx

  vmin_pu = isnothing(vmin_pu) ? net.vmin_pu : vmin_pu
  vmax_pu = isnothing(vmax_pu) ? net.vmax_pu : vmax_pu

  if !isnothing(oBusIdx)
    if !haskey(net.busOrigIdxDict, busIdx)
      net.busOrigIdxDict[busIdx] = oBusIdx
    else
      @warn "Original bus index already set for bus $busName"
    end
  end

  static_bus_type = isnothing(busType) ? "PQ" : busType
  if uppercase(static_bus_type) == "SLACK"
    push!(net.slackVec, busIdx)
  end

  node = Node(busIdx = busIdx, vn_kV = vn_kV, nodeType = toNodeType(static_bus_type), vm_pu = vm_pu, va_deg = va_deg, vmin_pu = vmin_pu, vmax_pu = vmax_pu, isAux = isAux, oBusIdx = oBusIdx, zone = zone, area = area, ratedS = ratedS, name = busName)
  push!(net.nodeVec, node)
end

"""
    addShunt!(; net, busName, pShunt, qShunt, in_service=1)

Adds a *Y-model* shunt to the network.

Semantics:
- `pShunt`, `qShunt` are interpreted as MW/MVar at V = 1.0 pu (MATPOWER-style).
- Internally, the shunt is represented as a pu-admittance stamped into YBUS:
      y_pu = (pShunt + j*qShunt) / baseMVA
  when `bus_shunt_model = "admittance"`.
- When `bus_shunt_model = "voltage_dependent_injection"`, the same
  pu-admittance is excluded from YBUS and contributes
  `-|V|^2 * conj(y_pu)` to the specified net injection.
- The shunt power is *not* constant; it depends on |V|² and will be computed
  after solving via `updateShuntPowers!(net)`.

IMPORTANT:
- This does NOT call `addShuntPower!` or add a constant-power shunt load.
- In voltage-dependent injection mode, the solver adds only the voltage-dependent
  equivalent term to the injection/mismatch path.
"""
function addShunt!(; net::Net, busName::String, pShunt::Float64, qShunt::Float64, in_service::Int = 1, bus_shunt_model = net.bus_shunt_model)
  @assert in_service in (0, 1) "in_service must be 0 or 1"
  shunt_model = normalize_bus_shunt_model(bus_shunt_model)

  busIdx = geNetBusIdx(net = net, busName = busName)
  idShunt = length(net.shuntVec) + 1
  net.shuntDict[busIdx] = idShunt

  vn_kV = getNodeVn(net.nodeVec[busIdx])

  # Build shunt as Y-model:
  # y_pu = (P+jQ)/baseMVA  (P,Q in MW/MVar at 1pu)
  ypu = ComplexF64(pShunt, qShunt) / net.baseMVA

  # Create via constructor (p/q here are ONLY used to set y_pu_shunt in this new semantics)
  sh = Shunt(fromBus = busIdx, id = idShunt, base_MVA = net.baseMVA, vn_kV_shunt = vn_kV, p_shunt = pShunt, q_shunt = qShunt, model = _shunt_component_model(shunt_model), status = in_service)

  # Enforce the intended semantics explicitly (in case constructor changes again)
  sh.y_pu_shunt = ypu
  sh.model = _shunt_component_model(shunt_model)

  # Optional: keep the "G/B" fields consistent with y_pu (pu values)
  sh.G_shunt = real(ypu)
  sh.B_shunt = imag(ypu)

  # NOTE:
  # Do NOT call addShuntPower!(...) here, otherwise you'd treat it as constant PQ.
  # p_shunt/q_shunt will be updated after PF using updateShuntPowers!(net).
  push!(net.shuntVec, sh)

  return nothing
end
"""
    setShuntEstimation!(net; busName, enabled=true)

Release (or freeze) the shunt at `busName` for state-estimation susceptance
estimation (SE phase 2, case A). A released shunt contributes one additional
state (its susceptance `B` in pu) to `runse!`, provided at least one active
direct shunt measurement (`ShuntQMeas` or a bus-referenced `ImagMeas`)
references its bus; without one the estimator freezes it at the model value
with a warning. Errors when the bus carries no shunt. Returns the `Shunt`.
"""
function setShuntEstimation!(net::Net; busName::String, enabled::Bool = true)
  busIdx = geNetBusIdx(net = net, busName = busName)
  haskey(net.shuntDict, busIdx) || error("setShuntEstimation!: no shunt at bus $(busName)")
  sh = net.shuntVec[net.shuntDict[busIdx]]
  sh.estimate = enabled
  return sh
end

"""
    hasShunt!(; net::Net, busName::String)::Bool

Checks if a shunt exists at the specified bus in the network.

# Arguments
- `net::Net`: The network.
- `busName::String`: The name of the bus.

# Returns
- `Bool`: True if a shunt exists at the specified bus, false otherwise.

# Example
```julia
hasShunt!(net = network, busName = "Bus1")
"""
function hasShunt!(; net::Net, busName::String)::Bool
  busIdx = geNetBusIdx(net = net, busName = busName)
  return haskey(net.shuntDict, busIdx)
end

"""
    getShunt!(; net::Net, busName::String)::Shunt

Retrieves the shunt at the specified bus in the network.

# Arguments
- `net::Net`: The network.
- `busName::String`: The name of the bus.

# Returns
- `Shunt`: The shunt at the specified bus.

# Example
```julia
getShunt!(net = network, busName = "Bus1")
"""
function getShunt!(; net::Net, busName::String)::Shunt
  busIdx  = geNetBusIdx(net = net, busName = busName)
  idShunt = net.shuntDict[busIdx]
  return net.shuntVec[idShunt]
end

"""
addBranch!: Adds a branch to the network.

Parameters:
- `net::Net`: Network object.
- `from::Int`: Index of the "from" bus.
- `to::Int`: Index of the "to" bus.
- `branch::AbstractBranch`: Branch object to add.
- `status::Int = 1`: Status of the branch (default is 1).
- `ratio::Union{Nothing,Float64} = nothing`: Ratio of the branch (default is nothing).
- `side::Union{Nothing,Int} = nothing`: Side of the branch (default is nothing).
- `vn_kV::Union{Nothing,Float64} = nothing`: Nominal voltage of the branch in kV (default is nothing).
- `values_are_pu = false`: Boolean indicating if the transformer values are in per unit (default is false). Ignored for an `ACLineSegment`, which carries the unit of its values itself.
"""
function addBranch!(; net::Net, from::Int, to::Int, branch::AbstractBranch, status::Integer = 1, ratio = nothing, side = nothing, vn_kV = nothing, values_are_pu::Bool = false, from_status::Union{Nothing,Integer} = nothing, to_status::Union{Nothing,Integer} = nothing, shunt_split::Union{Nothing,NTuple{4,Float64}} = nothing, tap_changer_model::Symbol = :ideal)
  @assert from != to "From and to bus must be different"
  idBrunch = length(net.branchVec) + 1
  fOrig = nothing
  tOrig = nothing
  if haskey(net.busOrigIdxDict, from)
    fOrig = net.busOrigIdxDict[from]
  end
  if haskey(net.busOrigIdxDict, to)
    tOrig = net.busOrigIdxDict[to]
  end

  if isnothing(vn_kV)
    vn_kV = getNodeVn(net.nodeVec[from])
  end
  br = Branch(branchIdx = idBrunch, from = from, to = to, baseMVA = net.baseMVA, branch = branch, id = idBrunch, status = status, ratio = ratio, side = side, vn_kV = vn_kV, fromOid = fOrig, toOid = tOrig, values_are_pu = values_are_pu, from_status = from_status, to_status = to_status, shunt_split = shunt_split)
  push!(net.branchVec, br)
  # a typed tap model on the winding drives the branch (0.20.0): ratio,
  # shift, impedance correction and the tap grid come from the model at its
  # step, and the winding stays reachable for the controllers
  if branch isa PowerTransformer
    tap_side = side === nothing ? (branch.isBiWinder ? getSideNumber2WT(branch) : 1) : side
    w = tap_side == 1 ? branch.side1 : (tap_side == 2 ? branch.side2 : branch.side3)
    if w !== nothing
      note = resolve_branch_taps!(br, w; tap_changer_model = tap_changer_model)
      note === nothing || push!(net.tapModelNotices, note)
    end
  end
  return nothing
end

"""
    addLink!(; net, fromBus, toBus, status = 1, iMax_kA = nothing) -> Int

Add an impedance-less topological busbar link (e.g. a busbar coupler)
between two buses of the SAME bus type, used for post-power-flow KCL
allocation, and return its index in `net.linkVec`. `iMax_kA` is the permanent
current limit of the coupler in kA: the power flow reports the loading, the
N-1 counts a coupler above it as overloaded.

Links are NOT branches: they live in `net.linkVec`, carry no component
object and no name, and the solver contracts closed-link clusters onto one
electrical node. In particular, `net.branchVec[end]` right after this call
is an UNRELATED branch; renaming or mutating it there silently corrupts a
different element (this exact slip broke a demo case's same-name
double-circuit exercise). Address links by the returned index,
e.g. through [`setNetLinkStatus!`](@ref).
"""
function addLink!(; net::Net, fromBus::String, toBus::String, status::Int = 1, iMax_kA::Union{Nothing,Real} = nothing)::Int
  @assert !net._locked "Network is locked"
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)
  @assert from != to "fromBus and toBus must be different"
  @assert !(from in net.slackVec || to in net.slackVec) "Links connected to a slack bus are not allowed"
  @assert getNodeType(net.nodeVec[from]) == getNodeType(net.nodeVec[to]) "Linked buses must have the same bus type"

  idLink = length(net.linkVec) + 1
  push!(net.linkVec, BusLink(linkIdx = idLink, fromBus = from, toBus = to, status = status, iMax_kA = iMax_kA))
  return idLink
end

"""
    setNetLinkStatus!(; net::Net, linkNr::Int, status::Int)

Sets an existing link status (0/1).
"""
function setNetLinkStatus!(; net::Net, linkNr::Int, status::Int)
  @assert 1 <= linkNr <= length(net.linkVec) "linkNr out of range"
  setLinkStatus!(net.linkVec[linkNr], status)
end

# the link of a switch mRID: retained switches of a CGMES import carry the
# canonical mRID as cID (importCGMES retain_reported_switches/retain_switches)
function _switch_link_index(net::Net, mrid::AbstractString)::Union{Nothing,Int}
  key = lowercase(replace(String(mrid), r"^(urn:uuid:|_)" => ""))
  for (k, l) in enumerate(net.linkVec)
    lowercase(replace(l.cID, r"^(urn:uuid:|_)" => "")) == key && return k
  end
  return nothing
end

"""
    setSwitchStatus!(net, mrid; open::Bool) -> Bool

Open or close the switch with CGMES mRID `mrid`: the bus link it became
(a switch retained by `importCGMES(...; retain_reported_switches = true)` or
`retain_switches = [...]`) gets status 0 (open) or 1 (closed). Returns
whether the status changed; a change counts in `net.switch_changes`, an
unchanged status leaves the network untouched. The next power flow or state
estimation builds its topology (link groups, islands, Ybus, the assignment
of measurements to buses, observability) from the new status. Throws an
`ArgumentError` when no link of the network carries the mRID.
"""
function setSwitchStatus!(net::Net, mrid::AbstractString; open::Bool)::Bool
  k = _switch_link_index(net, mrid)
  k === nothing && throw(ArgumentError("setSwitchStatus!: no switch with mRID $(mrid) in the network (only switches retained at the import are links)"))
  st = open ? 0 : 1
  net.linkVec[k].status == st && return false
  setLinkStatus!(net.linkVec[k], st)
  net.switch_changes += 1
  return true
end

"""
    listSwitches(net) -> Vector{NamedTuple}

The switches of the network that are bus links with a CGMES mRID (retained
at the import), one `(mrid, name, link, fromBus, toBus, open)` per link, in
link order. `open` is the current status.
"""
function listSwitches(net::Net)::Vector{NamedTuple}
  out = NamedTuple[]
  for (k, l) in enumerate(net.linkVec)
    l.cID == string(l.linkIdx) && continue
    push!(out, (mrid = l.cID, name = l.cName, link = k, fromBus = Int(l.fromBus), toBus = Int(l.toBus), open = l.status != 1))
  end
  return out
end

"""
    getNetLinks(; net::Net, fromBus::String, toBus::String)::Vector{BusLink}

Returns all links between two buses (both directions).
"""
function getNetLinks(; net::Net, fromBus::String, toBus::String)::Vector{BusLink}
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)
  return [l for l in net.linkVec if (l.fromBus == from && l.toBus == to) || (l.fromBus == to && l.toBus == from)]
end

"""
    updateBranchParameters!(;net::Net, fromBus::String, toBus::String, branch::AbstractBranch)

Updates the parameters of a branch in the network.

# Arguments
- `net::Net`: The network.
- `fromBus::String`: The name of the bus where the branch starts.
- `toBus::String`: The name of the bus where the branch ends.
- `branch::BranchModel`: The branch with the updated parameters.

# Example
```julia
updateBranchParameters!(net = network, fromBus = "Bus1", toBus = "Bus2", branch = updatedBranch)
```
"""
function updateBranchParameters!(; net::Net, branchNr::Int, branch::BranchModel)
  br = net.branchVec[branchNr]
  br.r_pu = branch.r_pu
  br.x_pu = branch.x_pu
  # a real equipment edit moves the physical base too (#329), so short circuit
  # and export follow the new model; a later series-FACTS stamp overwrites only
  # the live r_pu/x_pu, leaving this base intact
  br.r_base_pu = branch.r_pu
  br.x_base_pu = branch.x_pu
  set_branch_shunt!(br; g_from_pu = branch.g_from_pu, b_from_pu = branch.b_from_pu, g_to_pu = branch.g_to_pu, b_to_pu = branch.b_to_pu)
  br.ratio = branch.ratio
  br.angle = branch.angle
  br.tap_ratio = branch.ratio == 0.0 ? 1.0 : branch.ratio
  br.phase_shift_deg = branch.ratio == 0.0 ? 0.0 : branch.angle
  br.sn_MVA = branch.sn_MVA
end

# Keywords of the per-unit addACLine! before 0.50.0. They are rejected by
# name instead of being translated: r = 0.05 meant per unit there and would
# mean ohm now, a silent reading would change the network by Z_base.
const _ACLINE_REMOVED_KEYWORDS = (:length, :r, :x, :b, :g, :c_nf_per_km, :tanδ)

# Throw for keywords a line builder does not take. A removed keyword gets a
# message that names the three builders and their units.
function _reject_acline_keywords(fname::AbstractString, extra, removed)
  isempty(extra) && return nothing
  given = collect(keys(extra))
  old = [k for k in given if k in removed]
  if !isempty(old)
    throw(ArgumentError(string(fname, ": keyword ", join(string.(old), ", "), " is no longer accepted (0.50.0). ",
      "Use addACLine! with the line totals r_ohm, x_ohm, b_s, g_s (ohm and siemens), ",
      "addACLinePerKm! with length_km, r_ohm_per_km, x_ohm_per_km, c_nf_per_km and g_us_per_km or tanδ, ",
      "or addPIModelACLine! with per-unit values r_pu, x_pu, b_pu.")))
  end
  throw(ArgumentError(string(fname, ": unsupported keyword ", join(string.(given), ", "), ".")))
end

"""
    addACLine!(; net::Net, fromBus::String, toBus::String, r_ohm::Float64, x_ohm::Float64,
               b_s::Float64 = 0.0, g_s::Float64 = 0.0, length_km = nothing, ratedS = nothing,
               status::Int = 1, from_status = nothing, to_status = nothing)

Adds an AC line between two buses of the same voltage level from the totals
of the whole line in physical units. The values are converted to per unit on
the bus voltage and `net.baseMVA` with [`toPU_RXBG`](@ref); the line keeps
the ohm and siemens values (see [`ACLineSegment`](@ref)).

For data given per km use [`addACLinePerKm!`](@ref), for per-unit data
[`addPIModelACLine!`](@ref).

# Arguments
- `net::Net`: The network.
- `fromBus::String`, `toBus::String`: Names of the two buses.
- `r_ohm::Float64`, `x_ohm::Float64`: Series resistance and reactance of the line in ohm.
- `b_s::Float64 = 0.0`: Total shunt susceptance in siemens, split half and half onto the two ends.
- `g_s::Float64 = 0.0`: Total shunt conductance in siemens, split the same way.
- `length_km::Union{Nothing,Float64} = nothing`: Length in km. Information only: used by `show` and as CGMES `Conductor.length` in the export; it does not scale the values.
- `ratedS::Union{Nothing,Float64} = nothing`: Rated power in MVA.
- `status::Int = 1`: 1 in service, 0 out of service.
- `from_status`, `to_status`: The switch state of each end (0 or 1); `nothing` (default) takes `status`.

The keywords of the per-unit form before 0.50.0 (`r`, `x`, `b`, `length`,
`c_nf_per_km`, `tanδ`) throw an `ArgumentError` that names the replacement.

# Example
```julia
addACLine!(net = net, fromBus = "B1", toBus = "B2", r_ohm = 2.4, x_ohm = 7.8, b_s = 5.7e-5, length_km = 20.0)
```
"""
function addACLine!(; net::Net, fromBus::String, toBus::String, r_ohm::Union{Nothing,Float64} = nothing, x_ohm::Union{Nothing,Float64} = nothing, b_s::Float64 = 0.0, g_s::Float64 = 0.0, length_km::Union{Nothing,Float64} = nothing, ratedS::Union{Nothing,Float64} = nothing, status::Int = 1, from_status::Union{Nothing,Integer} = nothing, to_status::Union{Nothing,Integer} = nothing, kwargs...)
  # r_ohm and x_ohm are required but declared with a nothing default: a call
  # with the removed keywords must reach this message, not stop at Julia's
  # UndefKeywordError for r_ohm
  _reject_acline_keywords("addACLine!", kwargs, _ACLINE_REMOVED_KEYWORDS)
  r_ohm === nothing && throw(UndefKeywordError(:r_ohm))
  x_ohm === nothing && throw(UndefKeywordError(:x_ohm))
  @assert fromBus != toBus "From and to bus must be different"
  length_km === nothing || length_km >= 0.0 || throw(ArgumentError("addACLine!: length_km must not be negative, got $(length_km)."))
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)
  vn_kV = getNodeVn(net.nodeVec[from])
  vn_2_kV = getNodeVn(net.nodeVec[to])
  @assert vn_kV == vn_2_kV "Voltage level of the from bus $(vn_kV) does not match the to bus $(vn_2_kV)"
  acseg = ACLineSegment(vn_kv = vn_kV, from = from, to = to, r = r_ohm, x = x_ohm, b = b_s, g = g_s, length_km = length_km, ratedS = ratedS, isPIModel = false)
  push!(net.linesAC, acseg)

  # the branch converts the ohm and siemens totals through getLineRXBG_pu
  addBranch!(net = net, from = from, to = to, branch = acseg, vn_kV = vn_kV, status = status, from_status = from_status, to_status = to_status)
end

"""
    addACLinePerKm!(; net::Net, fromBus::String, toBus::String, length_km::Float64,
                    r_ohm_per_km::Float64, x_ohm_per_km::Float64, c_nf_per_km::Float64,
                    g_us_per_km = nothing, tanδ = nothing, ratedS = nothing,
                    status::Int = 1, from_status = nothing, to_status = nothing)

Adds an AC line from values per km (the form of pandapower line types and of
most cable and overhead-line data sheets). Every value is multiplied by
`length_km`, then the line takes the same path as [`addACLine!`](@ref).

The susceptance comes from the capacitance, `b = 2π·f·C`, with the system
frequency `f` of the network (`net.nominal_frequency_hz`; a new `Net` takes
`model.nominal_frequency_hz`, default 50 Hz). The conductance comes from `g_us_per_km` or from the loss
factor, `g = tanδ·b`; without either it is zero. Giving both is an error.

# Arguments
- `net::Net`: The network.
- `fromBus::String`, `toBus::String`: Names of the two buses.
- `length_km::Float64`: Length in km, greater than zero.
- `r_ohm_per_km::Float64`, `x_ohm_per_km::Float64`: Series resistance and reactance in ohm/km.
- `c_nf_per_km::Float64`: Capacitance in nF/km (0.0 for a line without charging).
- `g_us_per_km::Union{Nothing,Float64} = nothing`: Shunt conductance in µS/km.
- `tanδ::Union{Nothing,Float64} = nothing`: Loss factor of the capacitance.
- `ratedS`, `status`, `from_status`, `to_status`: as for [`addACLine!`](@ref).

# Example
```julia
# 20 km of a 110 kV overhead line
addACLinePerKm!(net = net, fromBus = "B1", toBus = "B2", length_km = 20.0, r_ohm_per_km = 0.12, x_ohm_per_km = 0.39, c_nf_per_km = 9.5)
```
"""
function addACLinePerKm!(; net::Net, fromBus::String, toBus::String, length_km::Union{Nothing,Float64} = nothing, r_ohm_per_km::Union{Nothing,Float64} = nothing, x_ohm_per_km::Union{Nothing,Float64} = nothing, c_nf_per_km::Union{Nothing,Float64} = nothing, g_us_per_km::Union{Nothing,Float64} = nothing, tanδ::Union{Nothing,Float64} = nothing, ratedS::Union{Nothing,Float64} = nothing, status::Int = 1, from_status::Union{Nothing,Integer} = nothing, to_status::Union{Nothing,Integer} = nothing, kwargs...)
  # required keywords with a nothing default, for the reason given in addACLine!
  _reject_acline_keywords("addACLinePerKm!", kwargs, _ACLINE_REMOVED_KEYWORDS)
  for (name, value) in ((:length_km, length_km), (:r_ohm_per_km, r_ohm_per_km), (:x_ohm_per_km, x_ohm_per_km), (:c_nf_per_km, c_nf_per_km))
    value === nothing && throw(UndefKeywordError(name))
  end
  length_km > 0.0 || throw(ArgumentError("addACLinePerKm!: length_km must be greater than zero, got $(length_km)."))
  g_us_per_km === nothing || tanδ === nothing || throw(ArgumentError("addACLinePerKm!: give g_us_per_km or tanδ, not both."))
  f_hz = net.nominal_frequency_hz
  b_s = 2.0 * pi * f_hz * c_nf_per_km * 1.0e-9 * length_km
  c_nf_per_km == 0.0 || (net._frequency_used = true)
  g_s = if g_us_per_km !== nothing
    g_us_per_km * 1.0e-6 * length_km
  elseif tanδ !== nothing
    tanδ * b_s
  else
    0.0
  end
  return addACLine!(net = net, fromBus = fromBus, toBus = toBus, r_ohm = r_ohm_per_km * length_km, x_ohm = x_ohm_per_km * length_km, b_s = b_s, g_s = g_s, length_km = length_km, ratedS = ratedS, status = status, from_status = from_status, to_status = to_status)
end

function _addPIModelACLine_by_idx!(; net::Net, from::Int, to::Int, r_pu::Float64, x_pu::Float64, b_pu::Float64, g_pu::Union{Nothing,Float64} = nothing, status::Int, ratedS::Union{Nothing,Float64} = nothing, from_status::Union{Nothing,Integer} = nothing, to_status::Union{Nothing,Integer} = nothing, g_from_pu = nothing, b_from_pu = nothing, g_to_pu = nothing, b_to_pu = nothing)
  @assert from != to "From and to bus must be different"
  vn_kV = getNodeVn(net.nodeVec[from])
  vn_2_kV = getNodeVn(net.nodeVec[to])
  @assert vn_kV == vn_2_kV "Voltage level of the from bus $(vn_kV) does not match the to bus $(vn_2_kV)"
  # an explicit per-terminal split (0.20.0): the totals stored on the line
  # segment are then the sums of the four values, whatever the caller passed
  split = _branch_shunt_split_kw("addPIModelACLine! $(from)-$(to)", g_from_pu, b_from_pu, g_to_pu, b_to_pu)
  if split !== nothing
    g_pu = split[1] + split[3]
    b_pu = split[2] + split[4]
  end
  acseg = ACLineSegment(vn_kv = vn_kV, from = from, to = to, r = r_pu, x = x_pu, b = b_pu, g = something(g_pu, 0.0), ratedS = ratedS, isPIModel = true)
  push!(net.linesAC, acseg)

  addBranch!(net = net, from = from, to = to, branch = acseg, vn_kV = vn_kV, status = status, values_are_pu = true, from_status = from_status, to_status = to_status, shunt_split = split)
end

"""
    addPIModelACLine!(; net::Net, fromBus::String, toBus::String, r_pu::Float64, x_pu::Float64, b_pu::Float64, status::Int,
                      g_pu=nothing, ratedS=nothing, from_status=nothing, to_status=nothing,
                      g_from_pu=nothing, b_from_pu=nothing, g_to_pu=nothing, b_to_pu=nothing)

Adds an AC line branch to the network from PI-model per-unit parameters. Both
buses must exist, differ and lie on the same voltage level.

# Arguments
- `net::Net`: The network.
- `fromBus::String`: The name of the bus where the line starts.
- `toBus::String`: The name of the bus where the line ends.
- `r_pu::Float64`: The per unit resistance of the line.
- `x_pu::Float64`: The per unit reactance of the line.
- `b_pu::Float64`: The per unit total line charging susceptance of the line.
- `status::Int`: The status of the line. 1 = in service, 0 = out of service.
- `g_pu::Union{Nothing,Float64}`: The per unit total shunt conductance of the line (e.g. CGMES `gch` after conversion). Default is `nothing` (treated as 0.0).
- `ratedS::Union{Nothing,Float64}`: The rated power of the line in MVA. Default is `nothing`.
- `from_status`, `to_status`: The switch state of each end (0 or 1); `nothing` (default) takes `status`. One open end leaves the line connected at the other.
- `g_from_pu`, `b_from_pu`, `g_to_pu`, `b_to_pu`: An explicit split of the shunt admittance onto the two ends, all four together or none (an `ArgumentError` otherwise); when given, the stored totals `g_pu` and `b_pu` are their sums.

# Example
```julia
addPIModelACLine!(net = network, fromBus = "Bus1", toBus = "Bus2", r_pu = 0.01, x_pu = 0.1, b_pu = 0.02, status = 1, ratedS = 100.0)
```
"""
function addPIModelACLine!(; net::Net, fromBus::String, toBus::String, r_pu::Float64, x_pu::Float64, b_pu::Float64, g_pu::Union{Nothing,Float64} = nothing, status::Int, ratedS::Union{Nothing,Float64} = nothing, from_status::Union{Nothing,Integer} = nothing, to_status::Union{Nothing,Integer} = nothing, g_from_pu = nothing, b_from_pu = nothing, g_to_pu = nothing, b_to_pu = nothing)
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)
  return _addPIModelACLine_by_idx!(net = net, from = from, to = to, r_pu = r_pu, x_pu = x_pu, b_pu = b_pu, g_pu = g_pu, status = status, ratedS = ratedS, from_status = from_status, to_status = to_status, g_from_pu = g_from_pu, b_from_pu = b_from_pu, g_to_pu = g_to_pu, b_to_pu = b_to_pu)
end

"""
Add a transformer with PI model to the network.

# Arguments
- `net::Net`: The network to which the transformer will be added.
- `fromBus::String`: The name of the bus where the transformer originates.
- `toBus::String`: The name of the bus where the transformer terminates.
- `r_pu::Float64`: The per-unit resistance of the transformer.
- `x_pu::Float64`: The per-unit reactance of the transformer.
- `b_pu::Float64`: The per-unit susceptance of the transformer.
- `status::Int`: The status of the transformer.
- `ratedU::Union{Nothing, Float64}`: Rated voltage of the transformer. Default is `nothing`.
- `ratedS::Union{Nothing, Float64}`: Rated apparent power of the transformer. Default is `nothing`.
- `ratio::Union{Nothing, Float64}`: Ratio of the transformer. Default is `nothing`.
- `shift_deg::Union{Nothing, Float64}`: Phase shift angle of the transformer. Default is `nothing`.
- `isAux::Bool`: Whether the transformer is an auxiliary transformer. Default is `false`.
"""
function _addPIModelTrafo_by_idx!(;
  net::Net,
  from::Int,
  to::Int,
  r_pu::Float64,
  x_pu::Float64,
  b_pu::Float64,
  g_pu::Float64 = 0.0,
  status::Int,
  ratedU::Union{Nothing,Float64} = nothing,
  ratedS::Union{Nothing,Float64} = nothing,
  ratio::Union{Nothing,Float64} = nothing,
  shift_deg::Union{Nothing,Float64} = nothing,
  isAux::Bool = false,
  side::Int = 1,
  controls::Union{Nothing,Vector{PowerTransformerControl}} = nothing,
  from_status::Union{Nothing,Integer} = nothing,
  to_status::Union{Nothing,Integer} = nothing,
  g_from_pu = nothing,
  b_from_pu = nothing,
  g_to_pu = nothing,
  b_to_pu = nothing,
  taps::Union{Nothing,PowerTransformerTaps} = nothing,
  phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing,
  tap_changer_model::Symbol = :ideal,
)
  @assert from != to "From and to bus must be different"
  vn_hv_kV = getNodeVn(net.nodeVec[from])
  vn_lv_kV = getNodeVn(net.nodeVec[to])
  # an explicit per-terminal split (0.20.0), typically the whole magnetizing
  # admittance on the from side; the winding keeps the totals
  split = _branch_shunt_split_kw("addPIModelTrafo! $(from)-$(to)", g_from_pu, b_from_pu, g_to_pu, b_to_pu)
  if split !== nothing
    g_pu = split[1] + split[3]
    b_pu = split[2] + split[4]
  end
  # typed tap models (0.20.0) sit on the from-side winding; `ratio` and
  # `shift_deg` are then the neutral point the resolver moves from
  w1 = PowerTransformerWinding(vn_hv_kV, r_pu, x_pu, b_pu, g_pu, ratio, shift_deg, ratedU, ratedS, taps, true)
  phase_taps === nothing || (w1.phase_taps = phase_taps)
  w2 = PowerTransformerWinding(vn_lv_kV, 0.0, 0.0)
  if !isnothing(controls)
    if side == 1
      w1.controls = copy(controls)
    elseif side == 2
      w2.controls = copy(controls)
    end
  end
  comp = getTrafoImpPGMComp(isAux, vn_hv_kV, from, to)
  trafo = PowerTransformer(comp, false, w1, w2, nothing, Sparlectra.PIModel)
  push!(net.trafos, trafo)

  addBranch!(net = net, from = from, to = to, branch = trafo, status = status, ratio = ratio, side = side, vn_kV = vn_hv_kV, values_are_pu = true, from_status = from_status, to_status = to_status, shunt_split = split, tap_changer_model = tap_changer_model)
  if !isnothing(controls)
    br = net.branchVec[end]
    target_controls = side == 1 ? net.trafos[end].side1.controls : net.trafos[end].side2.controls
    for ctrl in target_controls
      ctrl.trafo = string(br.branchIdx)
    end
  end
end

"""
    addPIModelTrafo!(; net, fromBus, toBus, r_pu, x_pu, ...)

Add a two-winding transformer branch from PI-model per-unit parameters.
"""
function addPIModelTrafo!(;
  net::Net,
  fromBus::String,
  toBus::String,
  r_pu::Float64,
  x_pu::Float64,
  b_pu::Float64,
  status::Int,
  ratedU::Union{Nothing,Float64} = nothing,
  ratedS::Union{Nothing,Float64} = nothing,
  ratio::Union{Nothing,Float64} = nothing,
  shift_deg::Union{Nothing,Float64} = nothing,
  isAux::Bool = false,
  side::Int = 1,
  controls::Union{Nothing,Vector{PowerTransformerControl}} = nothing,
  from_status::Union{Nothing,Integer} = nothing,
  to_status::Union{Nothing,Integer} = nothing,
  g_pu::Float64 = 0.0,
  g_from_pu = nothing,
  b_from_pu = nothing,
  g_to_pu = nothing,
  b_to_pu = nothing,
  taps::Union{Nothing,PowerTransformerTaps} = nothing,
  phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing,
  tap_changer_model::Symbol = :ideal,
)
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)
  return _addPIModelTrafo_by_idx!(net = net, from = from, to = to, r_pu = r_pu, x_pu = x_pu, b_pu = b_pu, g_pu = g_pu, status = status, ratedU = ratedU, ratedS = ratedS, ratio = ratio, shift_deg = shift_deg, isAux = isAux, side = side, controls = controls, from_status = from_status, to_status = to_status, g_from_pu = g_from_pu, b_from_pu = b_from_pu, g_to_pu = g_to_pu, b_to_pu = b_to_pu, taps = taps, phase_taps = phase_taps, tap_changer_model = tap_changer_model)
end

"""
Add a transformer with PI model to the network.

# Arguments
- `net::Net`: The network to which the transformer will be added.
- `fromBus::String`: The name of the bus where the transformer originates.
- `toBus::String`: The name of the bus where the transformer terminates.
- `r_pu::Float64`: The per-unit resistance of the transformer.
- `x_pu::Float64`: The per-unit reactance of the transformer.
- `b_pu::Float64`: The per-unit susceptance of the transformer.
- `status::Int`: The status of the transformer.
- `ratedU::Union{Nothing, Float64}`: Rated voltage of the transformer. Default is `nothing`.
- `ratedS::Union{Nothing, Float64}`: Rated apparent power of the transformer. Default is `nothing`.
- `ratio::Union{Nothing, Float64}`: Ratio of the transformer. Default is `nothing`.
- `shift_deg::Union{Nothing, Float64}`: Phase shift angle of the transformer. Default is `nothing`.
- `isAux::Bool`: Whether the transformer is an auxiliary transformer. Default is `false`.
"""
function add2WTPIModelTrafo!(;
  net::Net,
  fromBus::String,
  toBus::String,
  side::Int = 1,
  r::Float64,
  x::Float64,
  b::Float64 = 0.0,
  status::Int = 1,
  ratedU::Union{Nothing,Float64} = nothing,
  ratedS::Union{Nothing,Float64} = nothing,
  ratio::Union{Nothing,Float64} = nothing,
  shift_deg::Union{Nothing,Float64} = nothing,
)
  @assert fromBus != toBus "From and to bus must be different"
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)
  if isnothing(ratedU)
    ratedU = side == 1 ? getNodeVn(net.nodeVec[from]) : getNodeVn(net.nodeVec[to])
  end
  r_pu, x_pu, b_pu, g_pu = toPU_RXBG(r = r, x = x, g = 0.0, b = b, v_kv = ratedU, baseMVA = net.baseMVA)
  addPIModelTrafo!(net = net, fromBus = fromBus, toBus = toBus, r_pu = r_pu, x_pu = x_pu, b_pu = b_pu, status = status, ratedU = ratedU, ratedS = ratedS, ratio = ratio, shift_deg = shift_deg, isAux = false, side = side)
end

"""
Add a 3-winding transformer using a star-equivalent with an internal AUX bus.

Implementation strategy:
- Ensure an AUX bus exists (PQ, isAux=true) at the HV-side nominal voltage.
- Add three 2-winding PI-model transformers:
    AUX -- HB, AUX -- MB, AUX -- LV
- Convert r/x/b to PU (using toPU_RXBG) for each branch (mainly for validation/logging).
  The actual insertion uses add2WTPIModelTrafo!, which performs the conversion internally.

Notes:
- `ratio` is set to U_aux / U_side (HV/MV/LV) for MV and LV, and 1.0 for HB.
- `ratedU` passed to add2WTPIModelTrafo! is the AUX-side rated voltage (HV), because the
  branch is defined from AUX (HV base) to the respective side.
"""
function add3WTPiModelTrafo!(; net::Net, HBBus::String, MBBus::String, LVBus::String, r::NTuple{3,Float64}, x::NTuple{3,Float64}, b::NTuple{3,Float64}, ratedU_kV::NTuple{3,Float64}, ratedS_MVA::NTuple{3,Float64}, status::Int = 1)
  @assert status in (0, 1) "status must be 0 or 1"

  # --- basic existence checks (will throw from geNetBusIdx if missing) ---
  hb_idx = geNetBusIdx(net = net, busName = HBBus)
  mb_idx = geNetBusIdx(net = net, busName = MBBus)
  lv_idx = geNetBusIdx(net = net, busName = LVBus)

  # --- choose AUX-side (HV) voltage base ---
  # Prefer ratedU_kV[1] as HV side, but be robust and take the maximum.
  U_aux_kV = maximum(ratedU_kV)
  @assert U_aux_kV > 0.0 "ratedU_kV must be > 0"

  # --- build a deterministic AUX bus name (unique-ish, stable) ---
  # Keep it simple and reproducible; avoid special chars.
  function _sanitize(s::AbstractString)
    return replace(String(s), r"[^A-Za-z0-9_]" => "_")
  end

  aux_bus = "Aux3WT_" * _sanitize(HBBus) * "_" * _sanitize(MBBus) * "_" * _sanitize(LVBus)

  # --- create AUX bus if missing ---
  if !hasBusInNet(net = net, busName = aux_bus)
    addBus!(net = net, busName = aux_bus, vn_kV = U_aux_kV, isAux = true)
  end

  # --- define ratios for each branch AUX->side ---
  # ratio is interpreted as turns ratio; here we use U_aux / U_side.
  # For the HV bus branch, this is typically ~1 if HB is the HV side.

  ratio_hb = 1.0 #U_aux_kV / ratedU_kV[1]
  ratio_mb = 1.0 #U_aux_kV / ratedU_kV[2]
  ratio_lv = 1.0 #U_aux_kV / ratedU_kV[3]

  # --- optional PU conversion (for validation/logging/debug) ---
  # Note: add2WTPIModelTrafo! will do this conversion again internally.
  r1_pu, x1_pu, b1_pu, _g1_pu = toPU_RXBG(r = r[1], x = x[1], g = 0.0, b = b[1], v_kv = U_aux_kV, baseMVA = net.baseMVA)
  r2_pu, x2_pu, b2_pu, _g2_pu = toPU_RXBG(r = r[2], x = x[2], g = 0.0, b = b[2], v_kv = U_aux_kV, baseMVA = net.baseMVA)
  r3_pu, x3_pu, b3_pu, _g3_pu = toPU_RXBG(r = r[3], x = x[3], g = 0.0, b = b[3], v_kv = U_aux_kV, baseMVA = net.baseMVA)

  # If you want: add @debug lines here using (r*_pu, x*_pu, b*_pu)

  # --- add three 2W PI branches (AUX -> side buses) ---
  # Use side=1 because fromBus is the AUX (HV base).
  add2WTPIModelTrafo!(net = net, fromBus = aux_bus, toBus = HBBus, side = 1, r = r[1], x = x[1], b = b[1], status = status, ratedU = U_aux_kV, ratedS = ratedS_MVA[1], ratio = ratio_hb, shift_deg = 0.0)

  add2WTPIModelTrafo!(net = net, fromBus = aux_bus, toBus = MBBus, side = 1, r = r[2], x = x[2], b = b[2], status = status, ratedU = U_aux_kV, ratedS = ratedS_MVA[2], ratio = ratio_mb, shift_deg = 0.0)

  add2WTPIModelTrafo!(net = net, fromBus = aux_bus, toBus = LVBus, side = 1, r = r[3], x = x[3], b = b[3], status = status, ratedU = U_aux_kV, ratedS = ratedS_MVA[3], ratio = ratio_lv, shift_deg = 0.0)

  return aux_bus
end


"""
Add a two-winding transformer to the network.

# Arguments
- `net::Net`: The network to which the transformer will be added.
- `fromBus::String`: The name of the bus where the transformer originates.
- `toBus::String`: The name of the bus where the transformer terminates.
- `sn_mva::Float64`: Rated power of the transformer in MVA.
- `vk_percent::Float64`: Short-circuit voltage in percent of the rated voltage.
- `vkr_percent::Float64`: Resistive part of the short-circuit voltage in
  percent (0 for a lossless series impedance).
- `pfe_kw::Float64`: Iron (no-load) loss in kW; with `i0_percent` it forms the
  magnetizing branch (`g`, `b` of the winding), 0 for none.
- `i0_percent::Float64`: No-load current in percent of the rated current.
- `status::Int`: The status of the transformer. Default is 1.
"""
function add2WTrafo!(; net::Net, fromBus::String, toBus::String, sn_mva::Float64, vk_percent::Float64, vkr_percent::Float64, pfe_kw::Float64, i0_percent::Float64, status::Int = 1, controls::Union{Nothing,Vector{PowerTransformerControl}} = nothing, from_status::Union{Nothing,Integer} = nothing, to_status::Union{Nothing,Integer} = nothing)
  @assert fromBus != toBus "From and to bus must be different"
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)
  vn_hv_kV = getNodeVn(net.nodeVec[from])
  vn_lv_kV = getNodeVn(net.nodeVec[to])

  trafo = create2WTRatioTransformerNoTaps(from = from, to = to, vn_hv_kV = vn_hv_kV, vn_lv_kV = vn_lv_kV, sn_mva = sn_mva, vk_percent = vk_percent, vkr_percent = vkr_percent, pfe_kw = pfe_kw, i0_percent = i0_percent)
  side = getSideNumber2WT(trafo)
  if !isnothing(controls)
    if side == 1
      trafo.side1.controls = copy(controls)
    elseif side == 2
      trafo.side2.controls = copy(controls)
    end
  end
  ratio = calcTransformerRatio(trafo)
  push!(net.trafos, trafo)

  addBranch!(net = net, from = from, to = to, branch = trafo, status = status, ratio = ratio, side = side, vn_kV = vn_hv_kV, from_status = from_status, to_status = to_status)
  if !isnothing(controls)
    br = net.branchVec[end]
    target_controls = side == 1 ? net.trafos[end].side1.controls : net.trafos[end].side2.controls
    for ctrl in target_controls
      ctrl.trafo = string(br.branchIdx)
    end
  end
end

"""
Add a prosumer (combination of a producer and consumer) to the network.

# Arguments
- `net::Net`: The network to which the prosumer will be added.
- `busName::String`: The name of the bus where the prosumer is connected.
- `type::String`: The type of the prosumer, a component type name such as
  `"GENERATOR"`, `"SYNCHRONOUSMACHINE"`, `"EXTERNALNETWORKINJECTION"`,
  `"STATICVARCOMPENSATOR"`, `"LOAD"` or `"ENERGYCONSUMER"`. It decides
  injection or consumption and is kept as the component type
  (`ps.comp.cTyp`), which the reference choice, the exports and the
  short-circuit calculation read.
- `p::Union{Nothing, Float64}`: Active power produced or consumed. Default is `nothing`.
- `q::Union{Nothing, Float64}`: Reactive power produced or consumed. Default is `nothing`.
- `pMin::Union{Nothing, Float64}`: Minimum active power. Default is `nothing`.
- `pMax::Union{Nothing, Float64}`: Maximum active power. Default is `nothing`.
- `qMin::Union{Nothing, Float64}`: Minimum reactive power. Default is `nothing`.
- `qMax::Union{Nothing, Float64}`: Maximum reactive power. Default is `nothing`.
- `referencePri::Union{Nothing, String}`: Reference bus for the prosumer. Default is `nothing`.
- `vm_pu::Union{Nothing, Float64}`: Voltage magnitude setpoint. Default is `nothing`.
- `va_deg::Union{Nothing, Float64}`: Voltage angle setpoint. Default is `nothing`.
- `isRegulated::Bool`: Marks a prosumer as voltage-regulating for PV bus resolution. Default is `false`.
- `referencePriority::Int`: Reference priority of the unit, CGMES semantics (0 = no preference,
  1 = strongest, larger = weaker). It decides which unit becomes the reference of an AC island
  without one and which unit replaces an outaged slack; it does not make the unit a slack by
  itself (that is `referencePri`). Default is `0`. Throws `ArgumentError` for a negative value.
"""
function addProsumer!(;
  net::Net,
  busName::String,
  type::String,
  p::Union{Nothing,Float64} = nothing,
  q::Union{Nothing,Float64} = nothing,
  pMin::Union{Nothing,Float64} = nothing,
  pMax::Union{Nothing,Float64} = nothing,
  qMin::Union{Nothing,Float64} = nothing,
  qMax::Union{Nothing,Float64} = nothing,
  referencePri::Union{Nothing,String} = nothing,
  vm_pu::Union{Nothing,Float64} = nothing,
  va_deg::Union{Nothing,Float64} = nothing,
  vstep_pu::Union{Nothing,Float64} = nothing,
  tap_steps_down::Union{Nothing,Int} = nothing,
  tap_steps_up::Union{Nothing,Int} = nothing,
  qu_controller::Union{Nothing,QUController} = nothing,
  pu_controller::Union{Nothing,PUController} = nothing,
  isRegulated::Bool = false,
  participationFactor::Union{Nothing,Float64} = nothing,
  referencePriority::Int = 0,
  defer_bus_type_refresh::Bool = false,
)
  busIdx = geNetBusIdx(net = net, busName = busName)
  idProsSum = length(net.prosumpsVec) + 1
  isAPUNode = false
  if !isnothing(vm_pu)
    node = net.nodeVec[busIdx]
    isAPUNode = isPVNode(node)
    nodeVm = getNodeVm(node)
    if !isnothing(nodeVm) && abs(nodeVm - vm_pu) > 1e-6
      @debug "Voltage setpoint already present at bus $busName: keep vm=$(nodeVm), ignore vm=$(vm_pu)"
    else
      setVmVa!(node = node, vm_pu = vm_pu, va_deg = va_deg)
    end
  end
  proTy = toProSumptionType(type)
  refPriIdx = isnothing(referencePri) ? nothing : geNetBusIdx(net = net, busName = referencePri)
  vn_kV = getNodeVn(net.nodeVec[busIdx])
  has_vm_setpoint = !isnothing(vm_pu)
  has_vstep_with_taps = !isnothing(vstep_pu) && (!isnothing(tap_steps_down) || !isnothing(tap_steps_up))
  auto_regulated = isRegulated || has_vm_setpoint || has_vstep_with_taps
  vset_adjust_cfg = if !isnothing(vstep_pu) && !isnothing(tap_steps_down) && !isnothing(tap_steps_up)
    VoltageAdjustConfig(vstep_pu, tap_steps_down, tap_steps_up)
  else
    nothing
  end
  ps = ProSumer(
    vn_kv = vn_kV,
    busIdx = busIdx,
    oID = idProsSum,
    type = proTy,
    p = p,
    q = q,
    minP = pMin,
    maxP = pMax,
    minQ = qMin,
    maxQ = qMax,
    referencePri = refPriIdx,
    vm_pu = vm_pu,
    va_deg = va_deg,
    vstep_pu = vstep_pu,
    tap_steps_down = tap_steps_down,
    tap_steps_up = tap_steps_up,
    vset_adjust = vset_adjust_cfg,
    isRegulated = auto_regulated,
    isAPUNode = isAPUNode,
    quController = qu_controller,
    puController = pu_controller,
    participationFactor = participationFactor,
    referencePriority = referencePriority,
  )
  # the constructor builds a generator or a load component; the named type
  # is the component type (an external network injection stays one)
  proTy == UnknownP || (ps.comp.cTyp = toComponentTyp(type))
  push!(net.prosumpsVec, ps)
  node = net.nodeVec[busIdx]
  if (isGenerator(proTy))
    addGenPower!(node = node, p = p, q = q)
  else
    addLoadPower!(node = node, p = p, q = q)
  end

  if !defer_bus_type_refresh
    refreshBusTypesFromProsumers!(net)
    _buildQLimits!(net)
  end
end

"""
    addExternalGrid!(; net, busName, sk_max_MVA, kwargs...)

Add an external grid (IEC 60909-0 network feeder, issue #299): the ideal
voltage source of the superordinate network plus its declared short-circuit
data.

Load-flow side: by default the connection bus becomes the reference (REF)
bus, exactly as a manually added slack-type prosumer does: the external
grid is ideal in the power flow, and the short-circuit attributes change
**no** power-flow result (`participationFactor` precedent). With
`internal_impedance = true` the source instead becomes non-ideal: a hidden
auxiliary bus `<busName>__extgrid_int` carries the reference voltage, and a
series branch with `z_pu = baseMVA / sk_max_MVA` (voltage factor `c = 1`,
the c-factor is a short-circuit concept), split by `rx_max`, connects it to
the terminal bus. The terminal bus then stays an ordinary solved bus. The
auxiliary bus is tagged `isAux`; expect it in reports under its generated
name. Very large `sk_max_MVA` values degrade Jacobian conditioning. Use
the default ideal representation when ideal behavior is wanted.

Short-circuit side: `sk_max_MVA` (and optionally `sk_min_MVA`) with the
`rx_max`/`rx_min` ratios are converted **at add time** into the feeder
record consumed by [`runShortCircuit!`](@ref), anchored at the physical
connection bus also in the `internal_impedance` variant (the auxiliary
branch is a dead end in the short-circuit network and carries no fault
current).

# Arguments
- `net::Net`: the network.
- `busName::String`: connection bus (must exist).
- `vm_pu::Float64 = 1.0`, `va_deg::Float64 = 0.0`: reference voltage.
- `sk_max_MVA::Float64`: declared initial symmetrical short-circuit power,
  maximum case. Mandatory: without it the feeder cannot contribute to any
  short circuit.
- `sk_min_MVA::Union{Nothing,Float64} = nothing`: minimum case; without it
  the `:min` case skips the feeder with the engine's safety flag.
- `rx_max::Float64 = 0.1`: R/X ratio, maximum case (IEC 60909-0 default).
- `rx_min::Union{Nothing,Float64} = nothing`: R/X ratio, minimum case.
  Defaults to `rx_max` when `sk_min_MVA` is given, so a deliberately
  declared minimum feeder does not carry a spurious defaulted-data flag.
- `name::Union{Nothing,String} = nothing`: feeder name (default `busName`).
- `internal_impedance::Bool = false`: non-ideal load-flow variant (above).
- `referencePriority::Int = 0`: reference priority of the source (CGMES
  semantics, 1 = strongest), forwarded to [`addProsumer!`](@ref).

Failure behavior: throws `ArgumentError` for a non-positive/non-finite
`sk_max_MVA`, `sk_min_MVA > sk_max_MVA`, or negative R/X ratios. Multiple
external grids on one bus are allowed and stack as parallel feeders.
"""
function addExternalGrid!(;
  net::Net,
  busName::String,
  vm_pu::Float64 = 1.0,
  va_deg::Float64 = 0.0,
  sk_max_MVA::Float64,
  sk_min_MVA::Union{Nothing,Float64} = nothing,
  rx_max::Float64 = 0.1,
  rx_min::Union{Nothing,Float64} = nothing,
  name::Union{Nothing,String} = nothing,
  internal_impedance::Bool = false,
  referencePriority::Int = 0,
)
  busIdx = geNetBusIdx(net = net, busName = busName)
  (isfinite(sk_max_MVA) && sk_max_MVA > 0.0) || throw(ArgumentError("addExternalGrid!: sk_max_MVA must be finite and > 0; got $(sk_max_MVA)."))
  if sk_min_MVA !== nothing
    (isfinite(sk_min_MVA) && 0.0 < sk_min_MVA <= sk_max_MVA) || throw(ArgumentError("addExternalGrid!: sk_min_MVA must be finite and within (0, sk_max_MVA]; got $(sk_min_MVA) with sk_max_MVA = $(sk_max_MVA)."))
  end
  (isfinite(rx_max) && rx_max >= 0.0) || throw(ArgumentError("addExternalGrid!: rx_max must be finite and >= 0; got $(rx_max)."))
  if rx_min !== nothing
    (isfinite(rx_min) && rx_min >= 0.0) || throw(ArgumentError("addExternalGrid!: rx_min must be finite and >= 0; got $(rx_min)."))
  end

  # Issue #299: a declared minimum feeder without its own
  # ratio inherits rx_max instead of `nothing`, so the :min case does not
  # flag "no usable R/X ratio" for data the user deliberately provided.
  eff_rx_min = rx_min !== nothing ? rx_min : (sk_min_MVA !== nothing ? rx_max : nothing)

  if internal_impedance
    # Non-ideal variant (Stage 2): the reference voltage moves to a hidden
    # internal bus, the actual slack, behind z = c·Un²/Sk with c = 1. On
    # the per-voltage-level impedance base (z_base = Un²/baseMVA) that is
    # simply z_pu = baseMVA/Sk, independent of Un.
    internalName = busName * "__extgrid_int"
    haskey(net.busDict, internalName) && throw(ArgumentError("addExternalGrid!: internal bus $(internalName) already exists. One internal-impedance external grid per bus."))
    vn_kV = getNodeVn(net.nodeVec[busIdx])
    addBus!(net = net, busName = internalName, vn_kV = vn_kV, vm_pu = vm_pu, va_deg = va_deg, isAux = true)
    z_pu = net.baseMVA / sk_max_MVA
    x_pu = z_pu / sqrt(1.0 + rx_max^2)
    r_pu = rx_max * x_pu
    addPIModelACLine!(net = net, fromBus = internalName, toBus = busName, r_pu = r_pu, x_pu = x_pu, b_pu = 0.0, status = 1)
    addProsumer!(net = net, busName = internalName, type = "EXTERNALNETWORKINJECTION", referencePri = internalName, vm_pu = vm_pu, va_deg = va_deg, referencePriority = referencePriority)
  else
    # Ideal variant (Stage 1): exactly the manual slack path, the prosumer
    # with referencePri marks the connection bus REF via
    # refreshBusTypesFromProsumers!.
    addProsumer!(net = net, busName = busName, type = "EXTERNALNETWORKINJECTION", referencePri = busName, vm_pu = vm_pu, va_deg = va_deg, referencePriority = referencePriority)
  end

  # Feeder record for the short-circuit engine: full CGMES ENI tuple contract
  # (all eleven keys, unknowns as `nothing`). `bus` must be the busDict key:
  # the engine resolves it through net.busDict. The mrid is deterministic and
  # unique per bus; the stamping falls back to it via something(name, mrid),
  # so it must never be nothing. Parallel feeders continue after the highest
  # existing suffix (not the record count) so the id stays unique even after
  # a record is removed and another feeder added.
  ik_max_A = sk_max_MVA * 1.0e6 / (sqrt(3.0) * getNodeVn(net.nodeVec[busIdx]) * 1.0e3)
  ik_min_A = sk_min_MVA === nothing ? nothing : sk_min_MVA * 1.0e6 / (sqrt(3.0) * getNodeVn(net.nodeVec[busIdx]) * 1.0e3)
  mrid_base = "native-eni-$(busName)"
  max_suffix = 0
  for e in net.sc_sources.external_network_injections
    e.bus == busName || continue
    m = String(e.mrid)
    startswith(m, mrid_base) || continue
    rest = m[(lastindex(mrid_base) + 1):end]
    n = isempty(rest) ? 1 : something(tryparse(Int, lstrip(rest, '-')), 0)
    max_suffix = max(max_suffix, n)
  end
  mrid = max_suffix == 0 ? mrid_base : "$(mrid_base)-$(max_suffix + 1)"
  push!(
    net.sc_sources.external_network_injections,
    (
      mrid = mrid,
      name = name === nothing ? busName : name,
      bus = busName,
      maxInitialSymShCCurrent_A = ik_max_A,
      minInitialSymShCCurrent_A = ik_min_A,
      maxR1ToX1Ratio = rx_max,
      minR1ToX1Ratio = eff_rx_min,
      maxR0ToX0Ratio = nothing,
      maxZ0ToZ1Ratio = nothing,
      ikSecond = nothing,
      governorSCD = nothing,
    ),
  )
  return nothing
end

"""
    convertSlackToExternalGrid!(; net, sk_max_MVA, kwargs...) -> String

Replace the marked slack bus by a non-ideal external-grid source (issue
#299): the slack marker moves to a hidden internal bus behind the feeder
impedance, so the former slack bus becomes an ordinary solved bus whose
voltage reacts to loading.

Steps: the slack prosumers at the bus are demoted (reference marker and
voltage regulation removed, their scheduled `p`/`q` injections stay), the
external-network and equivalent-injection short-circuit records of the bus
are dropped (the new source replaces them), and
`addExternalGrid!` with `internal_impedance = true` is added at the bus,
carrying the former slack's voltage setpoint as the source's reference
voltage. With multiple slack buses (island references) only the addressed
bus is converted, every other island keeps its reference.

# Arguments
- `net::Net`: the network.
- `busName::Union{Nothing,String} = nothing`: slack bus to convert; default
  is the primary (first registered) slack bus.
- `sk_max_MVA`, `sk_min_MVA`, `rx_max`, `rx_min`, `name`: forwarded to
  [`addExternalGrid!`](@ref).

Returns a short human-readable note describing the conversion (for run
logs). Failure behavior: throws `ArgumentError` when the net has no slack
bus or `busName` is not a slack bus.
"""
function convertSlackToExternalGrid!(;
  net::Net,
  busName::Union{Nothing,String} = nothing,
  sk_max_MVA::Float64,
  sk_min_MVA::Union{Nothing,Float64} = nothing,
  rx_max::Float64 = 0.1,
  rx_min::Union{Nothing,Float64} = nothing,
  name::Union{Nothing,String} = nothing,
)
  isempty(net.slackVec) && throw(ArgumentError("convertSlackToExternalGrid!: the network has no slack bus to convert."))
  busIdx = busName === nothing ? net.slackVec[1] : geNetBusIdx(net = net, busName = busName)
  busIdx in net.slackVec || throw(ArgumentError("convertSlackToExternalGrid!: bus $(busName) is not a slack bus."))
  bus_names = Dict{Int,String}(idx => n for (n, idx) in net.busDict)
  target = bus_names[busIdx]

  # The former slack's voltage setpoint becomes the source's reference
  # voltage; fall back to the node's start voltage when no prosumer carries
  # a setpoint (the ProSumer constructor defaults vm to 1.0 anyway).
  vref = 1.0
  varef = 0.0
  demoted = 0
  for ps in net.prosumpsVec
    (isSlack(ps) && getPosumerBusIndex(ps) == busIdx) || continue
    ps.vm_pu === nothing || (vref = ps.vm_pu)
    ps.va_deg === nothing || (varef = ps.va_deg)
    # Demote: no reference marker, no voltage holding, otherwise the bus
    # would stay PV-held and the source's finite stiffness could never show.
    ps.referencePri = nothing
    ps.isRegulated = false
    demoted += 1
  end
  # Re-derive bus types and Q-limits right after the demotion instead of
  # relying on the addExternalGrid! → addProsumer! call below to do it as a
  # side effect: the demotion must leave a consistent net on its own.
  refreshBusTypesFromProsumers!(net)
  _buildQLimits!(net)

  # The new source replaces the external feeders of the bus: the short
  # circuit stamps every external-network and equivalent-injection record of
  # a bus, so a record left behind would count the source twice.
  filter!(e -> e.bus != target, net.sc_sources.external_network_injections)
  filter!(e -> e.bus != target, net.sc_sources.equivalent_injections)

  addExternalGrid!(net = net, busName = target, vm_pu = vref, va_deg = varef, sk_max_MVA = sk_max_MVA, sk_min_MVA = sk_min_MVA, rx_max = rx_max, rx_min = rx_min, name = name, internal_impedance = true)
  return "external grid: slack bus $(target) converted to a non-ideal source (Sk'' = $(sk_max_MVA) MVA, R/X = $(rx_max), $(demoted) slack prosumer(s) demoted; reference moved to $(target)__extgrid_int)"
end

"""
    _apply_external_grid_config!(net, pf::PowerFlowConfig; declared = nothing) -> Union{Nothing,String}

Apply `power_flow.external_grid` to a freshly imported net: when enabled,
convert the marked slack bus into a non-ideal source via
[`convertSlackToExternalGrid!`](@ref). `declared` optionally carries
`(sk_MVA, rx)` read from the case data (CGMES `ExternalNetworkInjection`);
it wins over the config numbers when `source = :auto`. Idempotent: a net
that already contains an external-grid internal bus is left untouched, so
re-runs and rescue retries cannot stack sources. Returns the conversion
note (or `nothing` when nothing was done).
"""
function _apply_external_grid_config!(net::Net, pf; declared::Union{Nothing,NamedTuple} = nothing)::Union{Nothing,String}
  eg = pf.external_grid
  eg.enabled || return nothing
  any(endswith(n, "__extgrid_int") for n in keys(net.busDict)) && return nothing
  if isempty(net.slackVec)
    @warn "power_flow.external_grid.enabled: the net registers no slack bus, nothing to convert (enable power_flow.auto_slack or mark a slack first)."
    return nothing
  end
  use_declared = eg.source === :auto && declared !== nothing
  sk = use_declared ? declared.sk_MVA : eg.sk_MVA
  rx = use_declared ? declared.rx : eg.rx
  note = convertSlackToExternalGrid!(net = net, sk_max_MVA = sk, rx_max = rx)
  note *= use_declared ? " [Sk''/RX declared by the case data]" : " [Sk''/RX from power_flow.external_grid]"
  @info note
  return note
end

"""
Add active/reactive power to the NODE-level generation sum of a bus
(`node._pƩGen`/`node._qƩGen`).

!!! warning "Report layer only: no solver reads this"
    Every solver builds its injections from the PROSUMER objects
    (`buildComplexSVec` reads `net.prosumpsVec`; since 0.9.12 the DC solver
    uses the same source, issue #323), so this edit does NOT change any
    solve. The node sums feed reporting, MATPOWER export, and measurement
    generation. To change what the solvers compute, edit the prosumer
    (e.g. `ps.pVal`/`ps.qVal`) or add one (`addProsumer!`).

# Arguments
- `net::Net`: The network object.
- `busName::String`: The name of the bus.
- `p::Union{Nothing, Float64}`: active power to add in MW. Default `nothing`.
- `q::Union{Nothing, Float64}`: reactive power to add in MVAr. Default `nothing`.
"""
function addBusGenPower!(; net::Net, busName::String, p::Union{Nothing,Float64} = nothing, q::Union{Nothing,Float64} = nothing)
  busIdx = geNetBusIdx(net = net, busName = busName)
  addGenPower!(node = net.nodeVec[busIdx], p = p, q = q)
end

"""
Add active/reactive power to the NODE-level load sum of a bus
(`node._pƩLoad`/`node._qƩLoad`).

!!! warning "Report layer only: no solver reads this"
    Every solver builds its injections from the PROSUMER objects
    (`buildComplexSVec` reads `net.prosumpsVec`; since 0.9.12 the DC solver
    uses the same source, issue #323), so this edit does NOT change any
    solve. The node sums feed reporting, MATPOWER export, and measurement
    generation. To add load the solvers see, add a prosumer instead:
    `addProsumer!(net = net, busName = ..., type = "LOAD", p = ..., q = ...)`.

# Arguments
- `net::Net`: The network object.
- `busName::String`: The name of the bus.
- `p::Union{Nothing, Float64}`: active power to add in MW. Default `nothing`.
- `q::Union{Nothing, Float64}`: reactive power to add in MVAr. Default `nothing`.
"""
function addBusLoadPower!(; net::Net, busName::String, p::Union{Nothing,Float64} = nothing, q::Union{Nothing,Float64} = nothing)
  busIdx = geNetBusIdx(net = net, busName = busName)
  addLoadPower!(node = net.nodeVec[busIdx], p = p, q = q)
end

"""
    addShuntMatpower!(; net, busName, Gs, Bs, in_service=1)

MATPOWER semantics:
- Gs/Bs are shunt admittance parameters given as MW/MVAr at V = 1.0 pu.
- Internally we stamp them as pu-admittance: y_pu = (Gs + j*Bs)/baseMVA.
- IMPORTANT: do NOT add fixed P/Q to the bus power balance.
"""
function addShuntMatpower!(; net::Net, busName::String, Gs::Float64, Bs::Float64, in_service::Int = 1, bus_shunt_model = net.bus_shunt_model)
  shunt_model = normalize_bus_shunt_model(bus_shunt_model)
  busIdx = geNetBusIdx(net = net, busName = busName)
  idShunt = length(net.shuntVec) + 1
  net.shuntDict[busIdx] = idShunt

  vn_kV = getNodeVn(net.nodeVec[busIdx])

  # Create shunt as "PQ-style" just to populate p_shunt/q_shunt fields meaningfully
  # (report values at 1.0 pu). This is NOT used for stamping.
  sh = Shunt(fromBus = busIdx, id = idShunt, base_MVA = net.baseMVA, vn_kV_shunt = vn_kV, p_shunt = Gs, q_shunt = Bs, model = _shunt_component_model(shunt_model), status = in_service)

  # Override stamping admittance to MATPOWER semantics:
  # MATPOWER: Gs/Bs are MW/MVAr at 1 pu -> y_pu = (Gs + j Bs)/baseMVA
  sh.y_pu_shunt = ComplexF64(Gs, Bs) / net.baseMVA
  sh.model = _shunt_component_model(shunt_model)
  sh.G_shunt = real(sh.y_pu_shunt)
  sh.B_shunt = imag(sh.y_pu_shunt)

  push!(net.shuntVec, sh)

  #if in_service == 1
  #    # IMPORTANT: report only (do NOT affect bus injection spec)
  #    addShuntReportPower!(node = net.nodeVec[busIdx], p = Gs, q = Bs)
  #end

  return nothing
end

"""
    setNetBranchStatus!(; net::Net, branchNr::Int, status::Int)

Sets the status of a branch in the network and refreshes the isolated-bus
marks of the network afterwards.

# Arguments
- `net::Net`: The network.
- `branchNr::Int`: The number of the branch (its position in `net.branchVec`).
- `status::Int`: The status of the branch: 1 = in service, any other value =
  out of service.

# Example
```julia
setNetBranchStatus!(net = network, branchNr = 1, status = 1)
brVec = getNetBranchNumberVec(net = network, fromBus = "B1", toBus = "B2")
setNetBranchStatus!(net = network, branchNr = brVec[1], status = 0)
```
"""
function setNetBranchStatus!(; net::Net, branchNr::Int, status::Int)
  @assert branchNr > 0 "Branch number must be greater than 0"
  @assert branchNr <= length(net.branchVec) "Branch $branchNr not found in the network"
  # aggregate switch: keeps the per-terminal flags consistent (r0.9.10)
  setBranchStatus!(net.branchVec[branchNr], status == 1)
  markIsolatedBuses!(net = net, log = false)
end

"""
    setNodeVoltage!(; net, busName, vm_pu, va_deg)

Set the voltage state of one bus by name.
"""
function setNodeVoltage!(; net::Net, busName::String, vm_pu::Float64, va_deg::Float64)
  @debug "Set bus voltage for $busName to vm_pu = $vm_pu and va_deg = $va_deg"
  busIdx = geNetBusIdx(net = net, busName = busName)
  node = net.nodeVec[busIdx]
  setVmVa!(node = node, vm_pu = vm_pu, va_deg = va_deg)
end

"""
    setNodeAngle!(; net::Net, busName::String, va_deg::Float64)
Sets the voltage angle of a bus in the network.
# Arguments
- `net::Net`: The network.
- `busName::String`: The name of the bus.
- `va_deg::Float64`: The voltage angle in degrees.
# Example
```julia
setBusAngle!(net = network, busName = "Bus1", va_deg = 5.0)
```
"""
function setNodeAngle!(; net::Net, busName::String, va_deg::Float64)
  @debug "Set bus angle for $busName to va_deg = $va_deg"
  @assert va_deg >= -360 && va_deg <= 360 "Voltage angle must be between -360 and 360 degrees"
  busIdx = geNetBusIdx(net = net, busName = busName)
  node = net.nodeVec[busIdx]
  vm_pu = node._vm_pu
  setVmVa!(node = node, vm_pu = vm_pu, va_deg = va_deg)
end

"""
    getNetBranchNumberVec(; net::Net, fromBus::String, toBus::String) -> Vector{Int}

The numbers (positions in `net.branchVec`) of every branch that runs from
`fromBus` to `toBus`, in this direction; parallel branches give several
numbers, none gives an empty vector. An unknown bus name is an error.

# Example
```julia
brVec = getNetBranchNumberVec(net = net, fromBus = "B1", toBus = "B2")
setNetBranchStatus!(net = net, branchNr = brVec[1], status = 0)
```
"""
function getNetBranchNumberVec(; net::Net, fromBus::String, toBus::String)::Vector{Int}
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)
  brNumberVec = Int[]
  for (i, br) in enumerate(net.branchVec)
    if br.fromBus == from && br.toBus == to
      push!(brNumberVec, i)
    end
  end
  return brNumberVec
end

"""
    getNetBranch(; net::Net, fromBus::String, toBus::String)::Union{Branch,Nothing}

Retrieves the first branch found between two specified buses in the network.

# Arguments
- `net::Net`: The network.
- `fromBus::String`: The name of the bus where the branch starts.
- `toBus::String`: The name of the bus where the branch ends.

# Returns
- `Union{Branch,Nothing}`: The branch between the specified buses, or `nothing` if no such branch exists.

# Example
```julia
getNetBranch(net = network, fromBus = "Bus1", toBus = "Bus2")
"""
function getNetBranch(; net::Net, fromBus::String, toBus::String)::Union{Branch,Nothing}
  from = geNetBusIdx(net = net, busName = fromBus)
  to = geNetBusIdx(net = net, busName = toBus)

  for (i, br) in enumerate(net.branchVec)
    if br.fromBus == from && br.toBus == to
      return br
    end
  end
  return nothing
end

"""
Validate the network configuration.

# Arguments
- `net::Net`: The network to be validated.

# Returns
A tuple `(valid::Bool, message::String)` where `valid` is a boolean indicating whether the network is valid, and `message` is a string containing an error message if the network is invalid.

One slack bus per AC island is normal. An island with more than one slack
bus gets a warning naming the buses (the power flow rejects it); with
`log = true` the number of slack buses and islands is logged as well.
"""
function validate!(; net = Net, log::Bool = false)::Tuple{Bool,String}
  if length(net.nodeVec) == 0
    return false, "No buses defined in the network"
  end
  if length(net.slackVec) == 0
    return false, "No slack bus defined in the network"
  end
  if length(net.branchVec) == 0
    return false, "No branches defined in the network"
  end
  # Check if bus indices in ascending sequence
  sort!(net.nodeVec, by = x -> x.busIdx)
  for (i, key) in enumerate(net.nodeVec)
    if i != key.busIdx
      return false, "Bus index mismatch for bus $(key.busIdx)"
    end
  end
  markIsolatedBuses!(net = net, log = log)
  _validate_slacks_per_island(net; log = log)
  return true, "Network is valid"
end

# Several slack buses are normal when each sits in its own AC island (open
# couplers, back-to-back HVDC). Two in one island (closed links merged) are
# rejected by the solver (_validate_single_reference_per_island!), so that
# case warns already here, naming the buses; the count per island is only
# logged with log = true.
function _validate_slacks_per_island(net::Net; log::Bool = false)
  length(net.slackVec) > 1 || return nothing
  islands, _, refs = _power_flow_islands(net)
  for (k, r) in enumerate(refs)
    length(r) > 1 || continue
    names = join((getCompName(net.nodeVec[b].comp) for b in r), ", ")
    @warn "validate!: AC island $(k) has $(length(r)) slack buses ($(names)); the power flow accepts one reference per island"
  end
  log && @info "validate!: $(length(net.slackVec)) slack buses in $(length(islands)) AC island(s)"
  return nothing
end

"""
Get the voltage magnitude of a specific bus in the network.

# Arguments
- `net::Net`: The network from which to retrieve the voltage magnitude.
- `busName::String`: The name of the bus.

# Returns
The voltage magnitude of the specified bus.
"""
function get_bus_vn_kV(; net::Net, busName::String)
  busIdx = geNetBusIdx(net = net, busName = busName)
  return getNodeVn(net.nodeVec[busIdx])
end

"""
Get the voltage magnitude of a specific bus in the network.

# Arguments
- `net::Net`: The network from which to retrieve the voltage magnitude.
- `busIdx::Int`: The index of the bus.

# Returns
The voltage magnitude of the specified bus.
"""
function get_vn_kV(; net::Net, busIdx::Int)
  return getNodeVn(net.nodeVec[busIdx])
end

"""
Get the type of a specific bus in the network.

# Arguments
- `net::Net`: The network from which to retrieve the bus type.
- `busName::String`: The name of the bus.

# Returns
The type of the specified bus.
"""
function getBusType(; net::Net, busName::String)
  return getEffectiveBusType(net = net, busName = busName)
end

"""
Lock or unlock the network.

# Arguments
- `net::Net`: The network to be locked or unlocked.
- `locked::Bool`: Boolean indicating whether to lock the network.
"""
function lockNet!(; net::Net, locked::Bool)
  net._locked = locked
end

"""
    setTotalBusPower!(; net::Net, p::Float64, q::Float64)

Sets the total active and reactive power at the buses in the network.

# Arguments
- `net::Net`: The network.
- `p::Float64`: The total active power for the network.
- `q::Float64`: The total reactive power for the network.

# Example
```julia
setTotalBusPower!(net = network, p = 100.0, q = 50.0)
```
"""
function setTotalBusPower!(; net::Net, p::Float64, q::Float64)
  push!(net.totalBusPower, (p, q))
end

"""
    getTotalBusPower(; net::Net)::Tuple{Float64, Float64}

Gets the total active and reactive power for the network.

# Arguments
- `net::Net`: The network.

# Returns
- `n::Tuple{Float64, Float64}`: 

# Example
```julia
getTotalBusPower(net = network)
```
"""
function getTotalBusPower(; net::Net)
  if !isempty(net.totalBusPower)
    n = net.totalBusPower[end]
  else
    n = (0.0, 0.0)
  end
end

"""
Set the total losses in the network.

# Arguments
- `net::Net`: The network to which the losses will be added.
- `pLosses::Float64`: Total active power losses.
- `qLosses::Float64`: Total reactive power losses.
"""
function setTotalLosses!(; net::Net, pLosses::Float64, qLosses::Float64)
  push!(net.totalLosses, (pLosses, qLosses))
end

"""
Get the total losses in the network.

# Arguments
- `net::Net`: The network from which to retrieve the losses.

# Returns
A tuple `(pLosses::Float64, qLosses::Float64)` containing the total active and reactive power losses in the network.
"""
function getTotalLosses(; net::Net)
  if !isempty(net.totalLosses)
    n = net.totalLosses[end]
  else
    n = (0.0, 0.0)
  end
end

"""
    markIsolatedBuses!(; net::Net, log::Bool = false, links::Bool = false)

Finds and marks isolated buses in the network: a bus without an in-service
branch becomes `Isolated` with voltage 0 and is listed in `net.isoNodes`.

# Arguments
- `net::Net`: The network.
- `log::Bool`: log every isolated bus with `@info`.
- `links::Bool`: apply the rule of the power flow to closed bus links
  (`net.linkVec`, status 1): the buses joined by closed links form one
  group, the node the power flow contracts them to, and every bus of a
  group is in service when the group has an in-service branch. A bus that
  hangs on the rest only through a closed link therefore stays in service,
  a group of linked buses without any branch is isolated as a whole.
  Default `false`: only branches connect.

A bus this function typed `Isolated` in an earlier call is typed back to
`PQ` once an in-service branch of its own reaches it again (a closed link
alone does not); `refreshBusTypesFromProsumers!`, which every `runpf!` runs,
then gives it its type from its prosumers. A bus typed `Isolated` by an
import, a bus op or a user call keeps that type; only `net.isoNodes` is
rebuilt for it. An `Isolated` bus in a closed-link group with a bus that is not
`Isolated` starts at the voltage of the first such bus instead of 0: the
power flow contracts the group onto its smallest bus and starts it from
there. Returns `net.isoNodes`, sorted.
"""
function markIsolatedBuses!(; net::Net, log::Bool = false, links::Bool = false)
  empty!(net.isoNodes)
  isolated = Set(_isolated_buses(net; links = links))
  # without a branch of its own (links do not count): a bus of the earlier
  # marking that is still in here keeps its type even when a closed link
  # joins it to a fed group (the start of the group relies on that)
  by_branch = links ? Set(_isolated_buses(net)) : isolated
  marked_before = Set(net._marked_iso)
  marked = Int[]

  # Iterate through all buses in nodeVec and mark the isolated buses
  for bus in net.nodeVec
    i = bus.busIdx
    if i in isolated
      # typed here, or typed by an earlier marking: the rule owns the type
      (i in marked_before || !isIsolated(bus)) && push!(marked, i)
      setNodeType!(bus, "Isolated")
      setVmVa!(node = bus, vm_pu = 0.0, va_deg = 0.0)
      push!(net.isoNodes, i)
      if log
        @info "Bus $(getCompName(bus.comp)) is isolated"
      end
    elseif i in marked_before && isIsolated(bus)
      if i in by_branch
        push!(marked, i)
      else
        # a branch reaches the bus again: PQ takes it out of the skip of
        # refreshBusTypesFromProsumers!, which then types it (Slack, PV, PQ)
        setNodeType!(bus, "PQ")
      end
    end
  end
  net._marked_iso = marked
  _start_isolated_link_members!(net)

  sort!(net.isoNodes)
end

# The rule of markIsolatedBuses! without touching the net: the sorted bus
# indices it marks. The scenario engine reads the isolated buses of its
# solved template through it, where marking would zero the warm start.
function _isolated_buses(net::Net; links::Bool = false)::Vector{Int}
  # links = true: the bus groups of the power flow (_active_link_representative_map,
  # the map _merged_pf_net contracts with). Every bus counts through the
  # representative of its group, so the rule below runs on the contracted
  # network exactly as the solver's own marking of its merged copy does.
  # links = false: every bus is its own group.
  reps = links ? _active_link_representative_map(net) : Int[]
  group(i::Int) = links ? reps[i] : i
  # the contraction only happens when a closed link joins two buses
  merged = links && any(reps[i] != i for i in eachindex(reps))

  # the groups that appear in the in-service branches of branchVec
  connected = Set{Int}()

  # A one-sided open branch (r0.9.10) connects only its CLOSED bus, and
  # only when something can energize that bus: a prosumer there or another
  # closed branch. A dead closed end (no injection, no other connection)
  # stays isolated exactly like before the feature, its charging has no
  # source to draw from.
  partial_closed = Int[]
  for br in net.branchVec
    state = branch_terminal_state(br)
    f = group(Int(br.fromBus))
    t = group(Int(br.toBus))
    # a closed branch with both ends in one group is a self-loop of the
    # contracted node; _merged_pf_net takes it out of service, so it
    # connects nothing here either
    (merged && f == t && state == :closed) && continue
    if state == :open
      continue
    elseif state == :open_to
      push!(partial_closed, f)
    elseif state == :open_from
      push!(partial_closed, t)
    else
      push!(connected, f)
      push!(connected, t)
    end
  end
  if !isempty(partial_closed)
    # only a reference can balance an island on its own; a machine or load
    # behind a dead partial branch stays de-energized (pre-feature behavior)
    reference_groups = Set{Int}(group(getPosumerBusIndex(ps)) for ps in net.prosumpsVec if ps.referencePri !== nothing)
    for g in partial_closed
      (g in connected || g in reference_groups) && push!(connected, g)
    end
  end

  return sort!(Int[bus.busIdx for bus in net.nodeVec if !(group(bus.busIdx) in connected)])
end

# markIsolatedBuses! counts branches only, so it also marks a bus that hangs
# on the network through a closed switch alone (a unit or load node behind a
# retained breaker). The solver does not leave such a bus out: it contracts
# every closed-link group onto one node (`_merged_pf_net`), solves it with
# the loads, shunts and units of all members and copies the group voltage
# back to each member. Returns, for every such bus, the first member of its
# group that is not isolated. That member carries the group voltage also
# before a solve, where the marking has set the bus itself to zero. A group
# without any branch is not in the result: the solver isolates its merged
# node as well.
function _linkFedIsolatedBuses(net::Net)::Dict{Int,Int}
  fed = Dict{Int,Int}()
  (isempty(net.isoNodes) || isempty(net.linkVec)) && return fed
  reps = _active_link_representative_map(net)
  iso = Set(net.isoNodes)
  live = Dict{Int,Int}()   # group representative => first non-isolated member
  for b in eachindex(reps)
    b in iso && continue
    haskey(live, reps[b]) || (live[reps[b]] = b)
  end
  for b in net.isoNodes
    m = get(live, reps[b], 0)
    m > 0 && (fed[b] = m)
  end
  return fed
end

# net.isoNodes without the link-fed buses (`_linkFedIsolatedBuses`): the
# buses that are really dead. The measurement build of the estimator skips
# these and only these; a link-fed bus is part of its fused node and keeps
# its voltage, injection and zero-injection rows.
_unfed_isolated_buses(net::Net)::Set{Int} = setdiff(Set{Int}(net.isoNodes), keys(_linkFedIsolatedBuses(net)))

# Start values of the isolated buses in a closed-link group with a bus that
# is not isolated (a fed group). _merged_pf_net contracts the group onto its
# smallest bus and starts the merged node from that bus. A bus typed
# Isolated starts at 0 V (markIsolatedBuses!, the bus isolation op of
# apply!); when it is the smallest of a fed group, the group starts at 0 V
# and the solve can end on the low-voltage branch. Every isolated member of
# a fed group takes the start of the first bus of the group that is not
# isolated. Types and isoNodes stay; isolated buses without a fed group keep
# 0 V. Returns the number of buses set.
function _start_isolated_link_members!(net::Net)::Int
  isempty(net.linkVec) && return 0
  reps = _active_link_representative_map(net)
  first_live = Dict{Int,Int}()
  for i in eachindex(reps)
    isIsolated(net.nodeVec[i]) || get!(first_live, reps[i], i)
  end
  n = 0
  for i in eachindex(reps)
    isIsolated(net.nodeVec[i]) || continue
    j = get(first_live, reps[i], 0)
    j == 0 && continue
    net.nodeVec[i]._vm_pu = net.nodeVec[j]._vm_pu
    net.nodeVec[i]._va_deg = net.nodeVec[j]._va_deg
    n += 1
  end
  return n
end

function _buildQLimits!(net::Net; reset::Bool = true)
  # Number of buses from nodeVec
  nbus = length(net.nodeVec)

  # Ensure arrays have correct length
  if length(net.qmin_pu) != nbus
    resize!(net.qmin_pu, nbus)
  end
  if length(net.qmax_pu) != nbus
    resize!(net.qmax_pu, nbus)
  end

  # Reinitialize limits on every call (derived data -> safe to overwrite).
  # A bus without a generator-type unit keeps the inverted pair +Inf/-Inf,
  # which every reader takes as "no limit" (isfinite fails on both ends).
  fill!(net.qmin_pu, Inf)
  fill!(net.qmax_pu, -Inf)

  # Optionally reset Q-limit log
  if reset
    resetQLimitLog!(net)
  end

  # Buses held by a regulating or reference unit. The band of such a bus
  # bounds its total generator Q (net injection plus bus load, the quantity
  # every Q-limit check compares). A unit that does not regulate runs at a
  # fixed Q: it shifts that total by its Q and adds nothing to the range the
  # regulating units can cover, so it enters both ends with its scheduled
  # qVal, and its own limits (or their absence) do not count. Summing them
  # instead widened the band, to -Inf/Inf for a fixed unit without limits.
  # A unit with a Q(U) characteristic is fixed as well: the bus voltage is
  # held at its setpoint, so the unit runs at Q(Vset), its characteristic
  # (with the controller's clamp) evaluated at the held voltage. A bus
  # without a regulating or reference unit keeps the plain sum of its units'
  # limits; it is PQ, and only reports read its band.
  held = Set{Int}()
  for ps in net.prosumpsVec
    isGenerator(ps) || continue
    (isRegulating(ps) || isSlack(ps)) && push!(held, getPosumerBusIndex(ps))
  end

  # Held voltages, built only when a Q(U) unit sits on a held bus: the same
  # per-bus setpoints the solver holds (regulating unit setpoint, else the
  # node voltage, as in _bus_voltage_setpoints_from_prosumers)
  vheld = nothing
  # Aggregate generator Q-limits per bus. `seen` marks buses with at least
  # one unit; the sums start at zero, so a missing limit (-Inf/Inf) stays
  # unbounded whatever the order of the units on the bus.
  seen = falses(nbus)
  for ps in net.prosumpsVec
    isGenerator(ps) || continue
    bus = getPosumerBusIndex(ps)
    # Safety: allow for buses beyond nodeVec if that can happen in your data
    if bus > nbus
      # grow arrays if needed
      resize!(net.qmin_pu, bus)
      resize!(net.qmax_pu, bus)
      for b = (nbus+1):bus
        net.qmin_pu[b] = Inf
        net.qmax_pu[b] = -Inf
      end
      resize!(seen, bus)
      seen[(nbus+1):bus] .= false
      nbus = bus
    end
    fixed_q = bus in held && !isRegulating(ps) && !isSlack(ps)
    # Convert to p.u., handle 'no limit' as ±Inf
    qmin_pu, qmax_pu = if fixed_q && has_qu_controller(ps)
      vheld === nothing && (vheld = _bus_voltage_setpoints_from_prosumers(net))
      q_pu = first(evaluate_controller(ps.quController, vheld[bus]))
      (q_pu, q_pu)
    elseif fixed_q
      q_pu = something(ps.qVal, 0.0) / net.baseMVA
      (q_pu, q_pu)
    else
      (isnothing(ps.minQ) ? -Inf : ps.minQ / net.baseMVA, isnothing(ps.maxQ) ? Inf : ps.maxQ / net.baseMVA)
    end
    if !seen[bus]
      seen[bus] = true
      net.qmin_pu[bus] = 0.0
      net.qmax_pu[bus] = 0.0
    end
    net.qmin_pu[bus] += qmin_pu
    net.qmax_pu[bus] += qmax_pu
  end

  return nothing
end

"""
    buildQLimits!(net; reset=true)

Public wrapper to (re)build aggregated per-bus Q limits in p.u.

The band of a bus bounds its total generator Q. On a bus with a regulating
or reference unit it is the sum of the `minQ`/`maxQ` of its regulating
and reference units (a missing limit makes that end unbounded) plus the
fixed Q of every other generator-type unit at both ends: its scheduled
`qVal`, or for a unit with a `QUController` its Q at the held bus voltage.
Such a unit does not widen the range, whatever its own limits. On a bus
without a regulating or reference unit the band is the sum of all its
units' limits.
"""
function buildQLimits!(net::Net; reset::Bool = true)
  return _buildQLimits!(net; reset = reset)
end

"""
    setQLimits!(; net, qmin_MVar, qmax_MVar, busName = nothing)

Set the reactive band of the regulating machines, at one bus, a list of
buses, or everywhere when no name is given.
"""
function setQLimits!(; net::Net, qmin_MVar::Float64, qmax_MVar::Float64, busName::Union{Nothing,AbstractString,AbstractVector{<:AbstractString}} = nothing)

  # Normalize busName to a set of bus indices or `nothing`
  busIdxSet = nothing
  if !isnothing(busName)
    # Ensure we always iterate over a collection of names
    names = busName isa AbstractString ? (busName,) : busName
    busIdxSet = Set(geNetBusIdx(net = net, busName = bn) for bn in names)
  end

  for ps in net.prosumpsVec
    #TODO is load also possible?
    isGenerator(ps) || continue

    if isnothing(busIdxSet)
      # No bus filter: apply to all generators
      ps.minQ = qmin_MVar
      ps.maxQ = qmax_MVar
    else
      # Apply only to generators connected to the selected buses
      c = ps.comp
      if !isnothing(c.cFrom_bus) && (c.cFrom_bus in busIdxSet)
        ps.minQ = qmin_MVar
        ps.maxQ = qmax_MVar
      end
    end
  end

  _buildQLimits!(net; reset = true)

  return nothing
end

"""
    setPVBusVset!(; net, busName, vm_pu)

Set the voltage setpoint of the regulating machine at the bus.
"""
function setPVBusVset!(; net::Net, busName::String, vm_pu::Float64)
  bus = geNetBusIdx(net = net, busName = busName)
  net.nodeVec[bus]._vm_pu = vm_pu
  for ps in net.prosumpsVec
    getPosumerBusIndex(ps) == bus || continue
    (isSlack(ps) || (isGenerator(ps) && isRegulating(ps))) || continue
    ps.vm_pu = vm_pu
  end
end

function _wattterfillQ(Q_target::Float64, q_spec::Vector{Float64}, qmin::Vector{Float64}, qmax::Vector{Float64}; tol::Float64 = 1e-6, maxiter::Int = 50)
  n = length(q_spec)
  @assert length(qmin) == n && length(qmax) == n

  # Start: clamp specs in their box
  q = similar(q_spec)
  for i = 1:n
    q[i] = clamp(q_spec[i], qmin[i], qmax[i])
  end

  for it = 1:maxiter
    Δ = Q_target - sum(q)
    if abs(Δ) <= tol
      return q
    end

    # Frei je nach Richtung (nach oben oder unten noch Bewegungsfreiheit)
    free = if Δ > 0
      [i for i = 1:n if q[i] < qmax[i] - tol]
    else
      [i for i = 1:n if q[i] > qmin[i] + tol]
    end

    isempty(free) && return q  # nichts mehr zu holen, Ziel nicht exakt erreichbar

    step = Δ / length(free)
    for i in free
      q[i] = clamp(q[i] + step, qmin[i], qmax[i])
    end
  end

  return q
end

function _generators_at_bus(net::Net, bus::Int)
  idx = Int[]
  for (k, ps) in enumerate(net.prosumpsVec)
    if isGenerator(ps) && getPosumerBusIndex(ps) == bus
      push!(idx, k)
    end
  end
  return idx
end

function _loads_at_bus(net::Net, bus::Int)
  idx = Int[]
  for (k, ps) in enumerate(net.prosumpsVec)
    if !isGenerator(ps) && getPosumerBusIndex(ps) == bus
      push!(idx, k)
    end
  end
  return idx
end

# `total` split in proportion to `spec`, equally when the specs sum to zero
function _split_proportional(total::Float64, spec::Vector{Float64})
  s = sum(spec)
  return abs(s) < 1e-9 ? fill(total / length(spec), length(spec)) : total .* (spec ./ s)
end

# `unit_shares`: distributed-slack participation of the last solve per unit
# (prosumer index to (alpha, dp_mw), `_distributed_slack_unit_shares`)
function distribute_bus_generation!(net::Net, bus::Int; unit_shares::AbstractDict{Int,NTuple{2,Float64}} = Dict{Int,NTuple{2,Float64}}())
  node = net.nodeVec[bus]

  gens_idx = _generators_at_bus(net, bus)
  isempty(gens_idx) && return

  # bus targets: the generation of the bus as the solve wrote it (node sums)
  P_target = node._pƩGen === nothing ? 0.0 : node._pƩGen
  Q_target = node._qƩGen === nothing ? 0.0 : node._qƩGen

  # Eingabewerte + Limits pro Generator
  P_spec = Float64[]
  Q_spec = Float64[]
  qmin   = Float64[]
  qmax   = Float64[]

  # A unit with a P(U) or Q(U) characteristic runs at that characteristic
  # at the solved voltage, as the solve takes it and as the converged
  # solver writes it into the bus sums (_write_controlled_generation!).
  # Its P counts with that value, a reference unit's P excepted (the slack
  # balance stays free). Its Q is fixed at the characteristic and the other
  # units share the rest of the bus Q, a unit that holds the voltage
  # excepted (its Q is part of the solved bus value, like at a clamped bus).
  # Spread over the schedules, the gap between the characteristic and the
  # schedule landed on the units without one: a fixed 10 MVAr unit next to
  # a Q(U) unit at sp_case118 bus 4 got 1.02 MVAr.
  vm = _safe_vm(Float64(something(node._vm_pu, 1.0)))
  base = net.baseMVA
  q_fixed = falses(length(gens_idx))
  for (k, idx) in enumerate(gens_idx)
    ps = net.prosumpsVec[idx]
    p_spec = isnothing(ps.pVal) ? 0.0 : ps.pVal
    has_pu_controller(ps) && !isSlack(ps) && (p_spec = first(evaluate_controller(ps.puController, vm)) * base)
    push!(P_spec, p_spec)
    q_spec = isnothing(ps.qVal) ? 0.0 : ps.qVal
    if has_qu_controller(ps) && !isRegulating(ps) && !isSlack(ps)
      q_spec = first(evaluate_controller(ps.quController, vm)) * base
      q_fixed[k] = true
    end
    push!(Q_spec, q_spec)
    push!(qmin, isnothing(ps.minQ) ? -Inf : ps.minQ)
    push!(qmax, isnothing(ps.maxQ) ? Inf : ps.maxQ)
  end

  # --- P split ---
  # The reference units (isSlack) take what the solve gave the bus beyond the
  # output of the other units, which deliver their scheduled P. A
  # proportional split of the whole bus value gave a reference unit without a
  # schedule nothing and a 10 MW unit next to it the whole slack balance.
  # Under a distributed slack a participating unit delivers its schedule
  # plus its own share of lambda_P (dP), so the units add up to the
  # delivered bus generation. At a bus without a reference unit that is
  # what each unit gets: the bus value there is the schedule, or, at a bus
  # an island solve promoted to reference, the solved value, which is the
  # same schedule plus shares.
  dP = [get(unit_shares, idx, (0.0, 0.0))[2] for idx in gens_idx]
  P_alloc = similar(P_spec)
  is_ref = [isSlack(net.prosumpsVec[idx]) for idx in gens_idx]
  if any(is_ref) && !all(is_ref)
    residual = P_target - sum(P_spec[.!is_ref] .+ dP[.!is_ref])
    P_alloc[.!is_ref] .= P_spec[.!is_ref] .+ dP[.!is_ref]
    P_alloc[is_ref] .= _split_proportional(residual, P_spec[is_ref])
  elseif !any(is_ref) && any(!iszero, dP)
    P_alloc .= P_spec .+ dP
  else
    P_alloc .= _split_proportional(P_target, P_spec)
  end

  # --- Q-Verteilung mit Waterfilling ---
  # units on a characteristic keep it, the others share what is left
  Q_alloc = copy(Q_spec)
  free_q = .!q_fixed
  if any(free_q)
    Q_alloc[free_q] .= _wattterfillQ(Q_target - sum(Q_spec[q_fixed]; init = 0.0), Q_spec[free_q], qmin[free_q], qmax[free_q])
  end

  # Ergebnisse zurück in Prosumer
  for (pq, idx) in enumerate(gens_idx)
    ps = net.prosumpsVec[idx]
    setPQResult!(ps, P_alloc[pq], Q_alloc[pq])
  end
end

function distribute_bus_loads!(net::Net, bus::Int)
  node = net.nodeVec[bus]
  loads_idx = _loads_at_bus(net, bus)
  isempty(loads_idx) && return

  P_target = node._pƩLoad === nothing ? 0.0 : node._pƩLoad
  Q_target = node._qƩLoad === nothing ? 0.0 : node._qƩLoad

  P_spec = [isnothing(ps.pVal) ? 0.0 : ps.pVal for ps in net.prosumpsVec[loads_idx]]
  Q_spec = [isnothing(ps.qVal) ? 0.0 : ps.qVal for ps in net.prosumpsVec[loads_idx]]

  P_alloc = similar(P_spec)
  Q_alloc = similar(Q_spec)

  # einfache Variante: spec = result
  if abs(sum(P_spec)) < 1e-9
    P_alloc .= P_target / length(P_alloc)
  else
    P_alloc .= P_target .* (P_spec ./ sum(P_spec))
  end

  if abs(sum(Q_spec)) < 1e-9
    Q_alloc .= Q_target / length(Q_alloc)
  else
    Q_alloc .= Q_target .* (Q_spec ./ sum(Q_spec))
  end

  for (pq, idx) in enumerate(loads_idx)
    ps = net.prosumpsVec[idx]
    setPQResult!(ps, -P_alloc[pq], -Q_alloc[pq])  # Vorzeichen je nach Konvention
  end
end

"""
    distributeBusResults!(net)

Write the solved bus results back onto the attached prosumers and shunts
(per-machine P/Q, shunt injections). Under a distributed slack a
participating unit gets its schedule plus its share of `lambda_P`; a
reference unit gets what the bus delivers beyond the other units at its
bus.
"""
function distributeBusResults!(net::Net)
  # reset results
  for ps in net.prosumpsVec
    ps.pRes = nothing
    ps.qRes = nothing
  end

  _, unit_shares = _distributed_slack_unit_shares(net)
  for node in net.nodeVec
    distribute_bus_generation!(net, node.busIdx; unit_shares = unit_shares)
    distribute_bus_loads!(net, node.busIdx)
  end
end

"""
    buildVoltageVector(net::Net) -> Vector{ComplexF64}

Builds the complex bus voltage vector V[k] = vm_pu[k] * exp(j * va_rad[k])
using the current nodal state stored in `net.nodeVec`.
"""
function buildVoltageVector(net::Net)
  V = Vector{ComplexF64}(undef, length(net.nodeVec))
  @inbounds for n in net.nodeVec
    V[n.busIdx] = n._vm_pu * cis(deg2rad(n._va_deg))
  end
  return V
end

# Case-specific diagnosis for "no solvable slack": the generic message hid
# the two real situations: a selected slack sitting on an isolated bus
# (single-bus/branch-less deliveries such as one side of a DC border), and a
# net where no slack was ever registered.
function _no_slack_message(where_::String, net::Net)::String
  n = length(net.nodeVec)
  iso = length(net.isoNodes)
  if n > 0 && iso == n
    return "$(where_): all $(n) bus(es) of this network are isolated (no in-service branch). There is no energized AC system to solve. A branch-less delivery (e.g. a single-bus area or one side of a DC border crossing) is only solvable in its assembled model."
  end
  if !isempty(net.slackVec)
    slack_names = join((getCompName(net.nodeVec[i].comp) for i in net.slackVec if 1 <= i <= n), ", ")
    return "$(where_): the selected slack ($(slack_names)) lies on an isolated bus ($(iso) of $(n) buses isolated). No energized bus carries the reference. Check the isolation report (ac_islands.csv) or choose a slack in the energized part."
  end
  return "$(where_): no slack bus registered. The network needs one voltage reference (referencePriority, an ExternalNetworkInjection, or a generator marked as slack). Enable power_flow.auto_slack to let the solver pick the strongest candidate itself."
end

# Rank a slack candidate by its dispatchable size. Rated apparent power is the
# most honest capacity figure; active-power capability and the current dispatch
# are the fallbacks when a data source does not carry a rating.
"""
    reference_candidate_rank(; external, regulates_locally, size) -> Tuple

The one ranking for every place that has to choose a reference unit: the
slack of an imported network, the unit `ensureSlack!` promotes, the unit an
island takes when an outage removed its reference. The larger tuple wins:

1. an external network injection before any other unit (a grid equivalent
   is the natural reference);
2. a unit that regulates the voltage of its OWN bus before one that does
   not (a reference bus keeps the voltage it starts with, so a unit that
   regulates elsewhere, or not at all, leaves its own bus wherever the
   start put it);
3. the size of the unit: its rated power where it states one, else its
   maximum active power, else its scheduled output.

For the units of a network a stated reference priority comes first
(`ProSumer.referencePriority`, CGMES semantics: 1 is the strongest, 0 states
none): the unit with the smallest positive priority wins, and this ranking
decides between units of equal priority and among units without one. An
importer that picks the slack of a file uses the ranking alone.
"""
reference_candidate_rank(; external::Bool, regulates_locally::Bool, size::Real) = (external ? 1 : 0, regulates_locally ? 1 : 0, Float64(size))

# the rank of a unit of the network
_reference_rank(ps::ProSumer) = reference_candidate_rank(external = ps.comp.cTyp == ExternalNetworkInjection, regulates_locally = isRegulating(ps), size = _slack_candidate_strength(ps))

# A stated reference priority as a key in which the larger value wins, like
# the rank: priority p >= 1 maps to -p (1 beats 2), and a unit without a
# stated priority (0, CGMES "no preference") ranks below every stated one.
_reference_priority_key(ps::ProSumer)::Int = ps.referencePriority > 0 ? -ps.referencePriority : typemin(Int)

# The one key of every choice among the units of a network (an island
# without a reference, the unit ensureSlack! promotes, so the replacement of
# an outaged slack in N-1): the stated priority first, then the rank. The
# larger tuple wins; equal keys are broken by the caller (smallest bus).
_reference_choice_key(ps::ProSumer)::Tuple{Int,Int,Int,Float64} = (_reference_priority_key(ps), _reference_rank(ps)...)

function _slack_candidate_strength(ps::ProSumer)::Float64
  ps.ratedS !== nothing && ps.ratedS > 0.0 && return Float64(ps.ratedS)
  ps.maxP !== nothing && ps.maxP > 0.0 && return Float64(ps.maxP)
  ps.pVal !== nothing && return abs(Float64(ps.pVal))
  return 0.0
end

"""
    ensureSlack!(net::Net; log::Bool = true) -> Union{Nothing,Int}

Make sure the network has a usable voltage reference. When at least one slack
is already registered on a non-isolated bus, nothing changes and `nothing` is
returned. Otherwise the best injection candidate on a non-isolated bus is
promoted to slack (`referencePri = 1`) and its bus index is returned.

Candidate order: a stated reference priority first (`referencePriority`,
CGMES semantics: the smallest positive value wins, 0 states none), then
[`reference_candidate_rank`](@ref), the ranking of the importers as well:
`ExternalNetworkInjection` units win over generators and
synchronous machines, a unit that regulates the voltage of its own bus wins
over one that does not, and then the largest unit wins, sized by `ratedS`,
then `maxP`, then the current dispatch `|p|`. Static var compensators are
never promoted: they carry no active power. When no candidate exists the network is left untouched
and the regular no-slack error will name the situation. The N-1 run uses
this promotion when an outage removes the slack (`auto_slack`, default on
there).

The promotion mutates the network: the chosen prosumer becomes the reference
and the bus voltage gets a `1.0 pu / 0.0°` setpoint if it has none. Enabled at
solve time via the `power_flow.auto_slack` configuration key (default `false`)
or the `auto_slack` keyword of [`runpf!`](@ref).
"""
function ensureSlack!(net::Net; log::Bool = true)::Union{Nothing,Int}
  nbus = length(net.nodeVec)
  usable(bus) = (1 <= bus <= nbus) && !(bus in net.isoNodes)
  for ps in net.prosumpsVec
    isSlack(ps) && usable(getPosumerBusIndex(ps)) && return nothing
  end
  best = nothing
  best_key = (typemin(Int), -1, -1, -Inf)
  for ps in net.prosumpsVec
    isGenerator(ps) || continue
    # SVCs are injections in the prosumption typing but cannot carry the
    # island's active-power balance.
    ps.comp.cTyp == StaticVarCompensator && continue
    bus = getPosumerBusIndex(ps)
    usable(bus) || continue
    # stated reference priority first, then the rank; the strict `>` keeps
    # the first unit in prosumer order among equal keys, as before
    key = _reference_choice_key(ps)
    if key > best_key
      best_key = key
      best = ps
    end
  end
  best === nothing && return nothing
  best.referencePri = 1
  bus = getPosumerBusIndex(best)
  node = net.nodeVec[bus]
  if node._vm_pu === nothing || node._vm_pu <= 0.0
    vm = (best.vm_pu !== nothing && best.vm_pu > 0.0) ? Float64(best.vm_pu) : 1.0
    setVmVa!(node = node, vm_pu = vm, va_deg = 0.0)
  end
  refreshBusTypesFromProsumers!(net)
  if log
    kind = best.comp.cTyp == ExternalNetworkInjection ? "external network injection" : "generator"
    strength = _slack_candidate_strength(best)
    why = best.referencePriority > 0 ? ", reference priority $(best.referencePriority)" : ""
    println("auto_slack: no usable slack registered: promoted $(kind) '$(getCompName(best.comp))' at bus '$(getCompName(node.comp))' ($(round(strength; digits = 1)) MVA/MW$(why)) to slack.")
  end
  return bus
end

# Flat-start angle of every bus in radians: the transformer phase shifts on a
# path from the reference bus `slack_idx` that crosses the FEWEST phase
# shifters (0-1 breadth-first search over the in-service branches: a branch
# without shift costs 0, a shifting branch 1). A bus reachable without
# crossing a shifter keeps 0; a bus reachable only across shifters gets the
# shift sum of the first such path the search finds. A branch with the
# complex ratio t = |t| e^(j phi) (calcBranchRatio, the ratio the Ybus
# stamps) carries no current at V_to = V_from / t, so the step from its from
# bus to its to bus subtracts phi and the reverse step adds it. Buses the
# search does not reach (another island) keep 0. Returns `nothing` when no
# in-service branch has a phase shift, so such a net keeps its flat start
# vector bit-identical. On a radial net the path is unique, so the rule
# only matters in a mesh.
# Why: with every angle at 0, a 110/20 kV transformer with a 30 degree shift
# puts the whole shift across its series impedance, and Newton from there
# converged to the low-voltage root of the load equations (0.044 pu instead
# of 0.953 pu on the 3-bus net of the pf flat-start test). Why the fewest
# shifters: in a mesh a parallel path without shifter fixes the angle, so a
# bus turned by a shifter on that mesh starts the whole shift across the
# parallel path; the stamped 90 degree equivalent branch B1-B3 next to the
# lines B1-B2-B3 of the cgmes test "EquivalentBranch with negative
# parameters" started B3 at 90 degrees and runpf! converged 0.87 pu off.
function _flat_start_shift_angles(net::Net, slack_idx::Int)::Union{Nothing,Vector{Float64}}
  n = length(net.nodeVec)
  _has_in_service_phase_shift(net) || return nothing
  # (neighbour, angle step, shifting)
  adjacency = [Tuple{Int,Float64,Bool}[] for _ = 1:n]
  for br in net.branchVec
    br.status == 1 || continue
    f = Int(br.fromBus)
    t = Int(br.toBus)
    (1 <= f <= n && 1 <= t <= n && f != t) || continue
    phi = angle(calcBranchRatio(br))
    # a non-finite ratio is no path (the bus keeps 0 unless another branch reaches it)
    isfinite(phi) || continue
    push!(adjacency[f], (t, -phi, phi != 0.0))
    push!(adjacency[t], (f, phi, phi != 0.0))
  end
  theta = fill(NaN, n)
  theta[slack_idx] = 0.0
  # level c holds every bus whose best path crosses c shifters: first the
  # closure over the branches without shift, then one shifting branch to the
  # buses not yet reached, which form level c + 1
  frontier = [slack_idx]
  while !isempty(frontier)
    level = frontier
    head = 1
    while head <= length(level)
      k = level[head]
      head += 1
      for (j, _, shifting) in adjacency[k]
        (shifting || !isnan(theta[j])) && continue
        theta[j] = theta[k]
        push!(level, j)
      end
    end
    frontier = Int[]
    for k in level, (j, step, shifting) in adjacency[k]
      (shifting && isnan(theta[j])) || continue
      theta[j] = theta[k] + step
      push!(frontier, j)
    end
  end
  @inbounds for k in eachindex(theta)
    isnan(theta[k]) && (theta[k] = 0.0)
  end
  return theta
end

# true when an in-service branch carries a phase shift (the complex ratio
# calcBranchRatio stamps into the Ybus has a nonzero angle)
_has_in_service_phase_shift(net::Net)::Bool = any(br -> br.status == 1 && angle(calcBranchRatio(br)) != 0.0, net.branchVec)

# true when a start vector holds no angle: every bus but the slack at
# 0 degrees (the addBus! default, an unsolved case file) or at the slack
# angle `va_slack` in radians (a flat start, the start a model-only MATPOWER
# export writes when the slack angle is not 0). The second test has a
# tolerance because the export writes the angle in degrees and the read-back
# converts it again (a few ulp). Used by initialVrect and by the wrong-branch
# hint of the rectangular solver (_wrong_branch_pst_start_hint).
function _start_without_angles(V0::AbstractVector{ComplexF64}, slack_idx::Int, va_slack::Float64 = angle(V0[slack_idx]))::Bool
  no_angle(k) = k == slack_idx || angle(V0[k]) == 0.0 || abs(angle(V0[k] * cis(-va_slack))) <= 1e-12
  return all(no_angle, eachindex(V0))
end

# Start magnitude of the PQ and PV buses in the flat start and the DC start,
# per bus: the mean voltage setpoint of the regulated buses of its AC island,
# with the setpoints the solver holds them at
# (_bus_voltage_setpoints_from_prosumers). `islands` are the bus groups that
# share a mean, by default the connected components over in-service branches
# and closed links (electricalIslandComponents), which is the partition of a
# net the solver has link-merged. On a net that is not link-merged the
# caller passes the islands of the power flow (_power_flow_islands): the
# branch-only marking types a bus Isolated that hangs on the network through
# closed switches alone, the default splits the network at such a bus, and
# the part behind it would start at another magnitude than the buses its
# switches short it to. A PQ bus in an island without a regulated bus, and a
# bus of no island, start at 1.0 pu. Why: on case_ACTIVSg70k the setpoints
# average 1.039 pu and every PQ bus at 1.0 pu made Newton diverge even from
# the stored angles; at the mean setpoint the DC start converges.
#
# A regulated bus is one the import types slack or PV: a slack unit or a
# voltage-regulating generator on it (refreshBusTypesFromProsumers!), or a
# bus typed Slack or PV now. The units count, not the current type alone: a
# PV bus that a Q limit moved to PQ stays in the mean, so a rescue rerun
# from a flat start starts its PQ buses where the first solve did.
function _pq_start_magnitudes(net::Net; islands::Vector{Vector{Int}} = electricalIslandComponents(net))::Vector{Float64}
  nodes = net.nodeVec
  n = length(nodes)
  vm = ones(Float64, n)
  member = falses(n)
  for island in islands, k in island
    member[k] = true
  end
  regulated = BitVector(getNodeType(node) in (Slack, PV) for node in nodes)
  for ps in net.prosumpsVec
    b = getPosumerBusIndex(ps)
    (1 <= b <= n && member[b]) || continue
    (isSlack(ps) || (isGenerator(ps) && isRegulating(ps))) && (regulated[b] = true)
  end
  any(regulated) || return vm
  Vset = _bus_voltage_setpoints_from_prosumers(net)
  for island in islands
    total = 0.0
    count = 0
    for k in island
      regulated[k] || continue
      v = Vset[k]
      (isfinite(v) && v > 0.0) || continue
      total += v
      count += 1
    end
    count == 0 && continue
    mean = total / count
    for k in island
      vm[k] = mean
    end
  end
  return vm
end

"""
    initialVrect(net; flatstart = net.flatstart, rotate_behind_pst = false) -> (V0, slack_idx)

Build the initial complex voltage vector V0 from the network bus data
(Vm, Va), and detect the slack bus index.

With `flatstart = true` every PQ and PV bus starts at the mean voltage
setpoint of the slack and PV buses of its AC island (connected over
in-service branches and closed links), 1.0 pu in an island without such a
bus; the slack keeps its magnitude and angle. Every other bus starts at the
slack angle. A PV bus starts at the island mean, not at its setpoint: a
stiff branch between a PV bus and a PQ bus at different start magnitudes
carries a large reactive mismatch into the first iteration, and on a large
model with such couplings Newton diverged from the mixed start and
converged from the uniform one. With `rotate_behind_pst = true`
(`power_flow.start_mode.rotate_behind_pst`, default `false`) a bus that the reference reaches
only across phase-shifting transformers gets the slack angle plus the sum
of the shifts on a path with the fewest shifters
(`_flat_start_shift_angles`); a bus that a path without shifter reaches
keeps the slack angle, since in a mesh the parallel path fixes its angle.
On a radial net no shifter then carries its shift across its series
impedance at the start.

With `flatstart = false` the stored Vm and Va are used. A stored start that
holds no angle (every bus but the slack at 0 degrees, the `addBus!`
default or an unsolved case file, or at the slack angle, the flat start of a
model-only MATPOWER export) on a net with phase shifters gets the
angles of the flat start when `rotate_behind_pst = true`, since it puts the
whole shift across the transformer impedance in the same way. With
`rotate_behind_pst = false` no bus is turned, and the whole shift of a
phase shifter lies across its series impedance at the start.

Returns:
- V0::Vector{ComplexF64}
- slack_idx::Int
"""
function initialVrect(net::Net; flatstart::Bool = net.flatstart, rotate_behind_pst::Bool = false)
  nodes = net.nodeVec
  n = length(nodes)

  slack_idx = findfirst(n -> getNodeType(n) == Slack, nodes)
  slack_idx === nothing && error(_no_slack_message("initialVrect", net))
  slack_node = nodes[slack_idx]
  # the reference angle the flat profile counts from (radians)
  va_slack = deg2rad(slack_node._va_deg === nothing ? 0.0 : Float64(slack_node._va_deg))
  # nothing on a net without phase shift, so its start stays bit-identical
  theta = rotate_behind_pst && flatstart ? _flat_start_shift_angles(net, slack_idx) : nothing
  pq_vm = flatstart ? _pq_start_magnitudes(net) : Float64[]

  V0 = Vector{ComplexF64}(undef, n)

  @inbounds for k = 1:n
    node = nodes[k]

    # Voltage magnitude guess
    vm = (node._vm_pu === nothing || node._vm_pu <= 0.0) ? 1.0 : Float64(node._vm_pu)

    if flatstart
      if k == slack_idx
        # The slack/reference bus remains fixed during the solve. Even for a
        # flat start, keep its imported or explicitly configured reference
        # angle together with its voltage magnitude.
        V0[k] = ComplexF64(vm * cos(va_slack), vm * sin(va_slack))
      else
        # PQ and PV buses at the mean setpoint of their island
        # (_pq_start_magnitudes); Newton moves a PV bus to its setpoint
        mag = pq_vm[k]
        va = theta === nothing ? va_slack : va_slack + theta[k]
        V0[k] = va == 0.0 ? ComplexF64(mag, 0.0) : ComplexF64(mag * cos(va), mag * sin(va))
      end
    else
      # Use stored angle if available, else 0
      va_deg = (node._va_deg === nothing) ? 0.0 : Float64(node._va_deg)
      va = deg2rad(va_deg)
      V0[k] = ComplexF64(vm * cos(va), vm * sin(va))
    end
  end

  # a stored start without any angle (_start_without_angles) on a net with
  # phase shifters gets the angles of the flat start; a solved or imported
  # state with angles is left as it is
  if !flatstart && rotate_behind_pst && _start_without_angles(V0, slack_idx, va_slack)
    theta = _flat_start_shift_angles(net, slack_idx)
    if theta !== nothing
      @inbounds for k = 1:n
        k == slack_idx && continue
        va = va_slack + theta[k]
        va == 0.0 && continue
        V0[k] = abs(V0[k]) * cis(va)
      end
    end
  end

  return V0, slack_idx
end

"""
    buildComplexSVec(net) -> S::Vector{ComplexF64}

Build the specified complex power injection vector S = P + jQ in per-unit
for each bus, based on the net's bus load / generation / shunt data.
Positive P/Q means net injection into the bus (generation),
negative means net consumption (load).

"""
function buildComplexSVec(net::Net)
  n = length(net.nodeVec)
  Pgen = zeros(Float64, n)
  Qgen = zeros(Float64, n)
  Pload = zeros(Float64, n)
  Qload = zeros(Float64, n)
  baseMVA = net.baseMVA

  @inbounds for ps in net.prosumpsVec
    bus = getPosumerBusIndex(ps)
    (1 <= bus <= n) || continue
    p = isnothing(ps.pVal) ? 0.0 : ps.pVal
    q = isnothing(ps.qVal) ? 0.0 : ps.qVal

    if isGenerator(ps)
      Pgen[bus] += p
      Qgen[bus] += q
    else
      Pload[bus] += p
      Qload[bus] += q
    end
  end

  S = Vector{ComplexF64}(undef, n)
  @inbounds for bus in eachindex(S)
    Pinj = (Pgen[bus] - Pload[bus]) / baseMVA
    Qinj = (Qgen[bus] - Qload[bus]) / baseMVA
    S[bus] = ComplexF64(Pinj, Qinj)
  end

  # Voltage-dependent bus shunts are represented as specified injections so
  # they are not double-counted in Ybus. Their equivalent complex-power term is
  # S_sh = |V|^2 * conj(y_sh), so the net specified injection gets the negative
  # of that contribution. Without a voltage argument this base vector uses
  # |V| = 1 pu; the rectangular solver updates it per iteration.
  for sh in net.shuntVec
    sh.status == 0 && continue
    sh.model == :VoltageDependentInjection || continue
    (sh.busIdx in net.isoNodes) && continue
    S[sh.busIdx] -= conj(sh.y_pu_shunt)
  end

  return S
end

"""
    has_voltage_dependent_control(net) -> Bool

Whether any prosumer carries a Q(U) or P(U) controller.
"""
function has_voltage_dependent_control(net::Net)::Bool
  for sh in net.shuntVec
    if sh.status != 0 && sh.model == :VoltageDependentInjection
      return true
    end
  end
  for ps in net.prosumpsVec
    if has_qu_controller(ps) || has_pu_controller(ps)
      return true
    end
  end
  return false
end

@inline _safe_vm(vm::Float64; eps::Float64 = 1e-9) = vm > eps ? vm : eps

# Power each bus draws apart from its branches and its admittance shunts, in
# MW and MVAr, at the voltage magnitudes stored in the nodes: the
# non-generator prosumers (a P(U)/Q(U) characteristic evaluated at that
# voltage when `controllers` is set, else the scheduled pVal/qVal) and the
# voltage-dependent shunts (|V|^2 conj(y)). This is the load part of the
# specification the solvers build (buildControlledSVec, buildComplexSVec),
# with the opposite sign, so the generation of a bus whose generation the
# solve sets (slack P and Q, PV Q) is the solved injection V conj(Y V) plus
# this value. A bus without a stored voltage counts at 1 pu, and every bus
# does with `unit_voltage` set: the static specification of
# buildComplexSVec, which the external-solver model (buildPfModel) hands
# over, so its write-back (applyPfSolution!) adds back exactly the load
# the solve saw.
function _bus_consumption_MVA(net::Net, nb::Int = length(net.nodeVec); controllers::Bool = true, unit_voltage::Bool = false)
  base = net.baseMVA
  nodes = net.nodeVec
  p = zeros(Float64, nb)
  q = zeros(Float64, nb)
  vm_of(bus) = (unit_voltage || nodes[bus]._vm_pu === nothing) ? 1.0 : Float64(nodes[bus]._vm_pu)
  for ps in net.prosumpsVec
    isGenerator(ps) && continue
    bus = getPosumerBusIndex(ps)
    (1 <= bus <= nb) || continue
    p_mw = something(ps.pVal, 0.0)
    q_mvar = something(ps.qVal, 0.0)
    controllers && has_pu_controller(ps) && (p_mw = first(evaluate_controller(ps.puController, _safe_vm(vm_of(bus)))) * base)
    controllers && has_qu_controller(ps) && (q_mvar = first(evaluate_controller(ps.quController, _safe_vm(vm_of(bus)))) * base)
    p[bus] += p_mw
    q[bus] += q_mvar
  end
  for sh in net.shuntVec
    sh.status == 0 && continue
    sh.model == :VoltageDependentInjection || continue
    bus = sh.busIdx
    (1 <= bus <= nb) || continue
    s = vm_of(bus)^2 * conj(sh.y_pu_shunt) * base
    p[bus] += real(s)
    q[bus] += imag(s)
  end
  return p, q
end

"""
    buildControlledSVec(net, V) -> (Sspec, dPinj_dVm, dQinj_dVm)

Evaluate bus injections for the current voltage state. If a prosumer carries a
`PUController` and/or `QUController`, the corresponding active/reactive setpoint
is evaluated as a function of local bus voltage magnitude. The derivative
vectors contain `dP_spec/d|V|` and `dQ_spec/d|V|` (both in p.u. per p.u.).
"""
function buildControlledSVec(net::Net, V::Vector{ComplexF64})
  n = length(net.nodeVec)
  length(V) == n || error("buildControlledSVec: voltage vector length mismatch.")

  Sspec = zeros(ComplexF64, n)
  dPinj_dVm = zeros(Float64, n)
  dQinj_dVm = zeros(Float64, n)
  base = net.baseMVA

  for ps in net.prosumpsVec
    bus = getPosumerBusIndex(ps)
    (1 <= bus <= n) || continue

    vm = abs(V[bus])
    vm_safe = _safe_vm(vm)

    p_mw = isnothing(ps.pVal) ? 0.0 : ps.pVal
    q_mvar = isnothing(ps.qVal) ? 0.0 : ps.qVal
    dp_dvm_mw = 0.0
    dq_dvm_mvar = 0.0

    if has_pu_controller(ps)
      p_pu, dp_dvm_pu = evaluate_controller(ps.puController, vm_safe)
      p_mw = p_pu * base
      dp_dvm_mw = dp_dvm_pu * base
    end

    if has_qu_controller(ps)
      q_pu, dq_dvm_pu = evaluate_controller(ps.quController, vm_safe)
      q_mvar = q_pu * base
      dq_dvm_mvar = dq_dvm_pu * base
    end

    sign = isGenerator(ps) ? 1.0 : -1.0
    Sspec[bus] += ComplexF64(sign * p_mw / base, sign * q_mvar / base)
    dPinj_dVm[bus] += sign * dp_dvm_mw / base
    dQinj_dVm[bus] += sign * dq_dvm_mvar / base
  end

  for sh in net.shuntVec
    sh.status == 0 && continue
    sh.model == :VoltageDependentInjection || continue
    bus = sh.busIdx
    (1 <= bus <= n) || continue
    (bus in net.isoNodes) && continue
    vm = abs(V[bus])
    vm_safe = _safe_vm(vm)
    # The shunt contribution follows the same sign as admittance stamping:
    # S_sh,p.u. = |V|^2 * conj(y_sh). The mismatch uses
    # F = S_calc - S_spec, so this contribution is subtracted from S_spec.
    yconj = conj(sh.y_pu_shunt)
    Sspec[bus] -= vm^2 * yconj
    dS_dVm = -2.0 * vm_safe * yconj
    dPinj_dVm[bus] += real(dS_dVm)
    dQinj_dVm[bus] += imag(dS_dVm)
  end

  return Sspec, dPinj_dVm, dQinj_dVm
end

"""
    updateShuntPowers!(net; reset_node=true)

Recomputes shunt P/Q (MW/MVar) from solved bus voltages and shunt pu-admittances.
Writes back:
- sh.p_shunt / sh.q_shunt (results)
- node._pShunt / node._qShunt (for reporting)
"""
function updateShuntPowers!(; net::Net, reset_node::Bool = true)
  # Optionally reset node aggregates (recommended)
  if reset_node
    for n in net.nodeVec
      n._pShunt = 0.0
      n._qShunt = 0.0
    end
  end

  base = net.baseMVA

  for sh in net.shuntVec
    sh.status == 0 && continue
    sh.model in (:Y, :VoltageDependentInjection) || continue

    bus = sh.busIdx
    # ignore isolated buses if you want:
    (bus in net.isoNodes) && continue

    vm = net.nodeVec[bus]._vm_pu
    vm2 = vm * vm

    # S_pu = |V|^2 * conj(y_pu)
    S_pu = vm2 * conj(sh.y_pu_shunt)
    P = real(S_pu) * base
    Q = imag(S_pu) * base

    sh.p_shunt = P
    sh.q_shunt = Q

    # add to node report aggregate
    net.nodeVec[bus]._pShunt += P
    net.nodeVec[bus]._qShunt += Q
  end
end
