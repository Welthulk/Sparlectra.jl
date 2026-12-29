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

# file: src/qsts/qsts_snapshots.jl
# purpose: QSTS mode A (qsts.mode = snapshots): every step of a series is
#          solved on its own, from a fresh copy of the unsolved template
#          plus the full delta of that step, warm started from the solution
#          of the base case (SCF) or started from the state of its own
#          snapshot (CGMES). The steps run in parallel through the batch
#          loop of the scenario engine (_engine_parallel_map); the
#          ScenarioEngine itself is not used. The result is one long table
#          (step, element_id, quantity, value), written as CSV with a step
#          table, an element table and a manifest. The result types and the
#          writer serve mode B (qsts_sequential.jl) as well. The CGMES method
#          of runQsts lives in src/adapters/cgmes/glue.jl.

"""
    QSTS_BUS_QUANTITIES

Quantities per bus of a snapshot run, in the order of the second axis of
`QstsResult.bus_values`: `vm_pu`, `va_deg` (the solved state) and
`sv_dvm_pu`, `sv_dva_deg` (model minus SV of the snapshot, the angle
aligned per electrical island).
"""
const QSTS_BUS_QUANTITIES = ["vm_pu", "va_deg", "sv_dvm_pu", "sv_dva_deg"]

"""
    QSTS_BRANCH_QUANTITIES

Quantities per branch of a snapshot run, in the order of the second axis
of `QstsResult.branch_values`: the terminal flows `p_from_mw`,
`q_from_mvar`, `p_to_mw`, `q_to_mvar` (from `calcNetLosses!`),
`loading_pct` (only with a rating), `p_loss_mw`, `q_loss_mvar`,
`tap_ratio` and `shift_deg` (only for a transformer with a tap
controller), and the SV flow differences `sv_dp_from_mw`,
`sv_dq_from_mvar`, `sv_dp_to_mw`, `sv_dq_to_mvar`. A coupler with a current
limit follows the branches; it has the terminal flows and `loading_pct`, the
larger end current in percent of the limit ([`linkLoading`](@ref)).
"""
const QSTS_BRANCH_QUANTITIES = ["p_from_mw", "q_from_mvar", "p_to_mw", "q_to_mvar", "loading_pct", "p_loss_mw", "q_loss_mvar", "tap_ratio", "shift_deg",
                                "sv_dp_from_mw", "sv_dq_from_mvar", "sv_dp_to_mw", "sv_dq_to_mvar"]

"""
    QSTS_STEP_QUANTITIES

Quantities per step of a QSTS run, in the order of the first axis of
`QstsResult.step_values`: `converged` (0 or 1), `iterations`,
`outer_iterations`, `n_frozen`, `total_p_loss_mw`, `total_q_loss_mvar`,
`n_low_vm` (energized buses below `power_flow.plausibility.vmin_warn` in a
converged step, no value when the threshold is 0), and the SV comparison
`sv_n_nodes`, `sv_max_dvm_pu`, `sv_rms_dvm_pu`, `sv_max_dva_deg`,
`sv_rms_dva_deg`, `sv_va_offset_deg`, `sv_tn_spread_pu`, `sv_n_terminals`,
`sv_max_dp_mw`, `sv_rms_dp_mw`, `sv_max_dq_mvar`, `sv_rms_dq_mvar`.

A sequential run (`qsts.mode = sequential`) adds, for a converged step:
`resync` (1 in a resync step), `n_moves` (the counted tap and bank steps of
the step), `n_islands` (electrical islands, one without a source included),
`n_isolated` (buses without a value because they are isolated, in an SCF or
event series also those of an island without a source) and `shed_load_mw`
(the load on them),
`max_dvm_step_pu` and `max_dp_step_mw` (largest change of a bus voltage and
of a branch flow `p_from_mw` against the step before, only when that step
converged), `n_vm_low`, `n_vm_high` (buses outside `qsts.vm_min_pu`,
`qsts.vm_max_pu`) and `n_overload` (branches and couplers above
`qsts.loading_max_pct`). A snapshot run leaves them without a value.
"""
const QSTS_STEP_QUANTITIES = ["converged", "iterations", "outer_iterations", "n_frozen", "total_p_loss_mw", "total_q_loss_mvar", "n_low_vm",
                              "sv_n_nodes", "sv_max_dvm_pu", "sv_rms_dvm_pu", "sv_max_dva_deg", "sv_rms_dva_deg", "sv_va_offset_deg", "sv_tn_spread_pu",
                              "sv_n_terminals", "sv_max_dp_mw", "sv_rms_dp_mw", "sv_max_dq_mvar", "sv_rms_dq_mvar",
                              "resync", "n_moves", "n_islands", "n_isolated", "shed_load_mw", "max_dvm_step_pu", "max_dp_step_mw", "n_vm_low", "n_vm_high", "n_overload"]

"""
    QSTS_CONTROLLER_QUANTITIES

Quantities per tap and bank controller of a sequential run, in the order of
the second axis of `QstsResult.controller_values`: `position` (model step
of a modelled transformer, else the tap position counted from the ratio 1.0
as in `buildTapControllerReportRows`; a switched bank `bs_mvar /
step_mvar`; no value for a continuous SVC), `bs_mvar` (banks), `ref_position`
(the position the series gives the step), `dpos_ref` (simulated minus
reference position in steps), `moves` (net move in the step with its sign,
0 in a resync step), `at_limit` and `locked` (0 or 1; locked by the dead
time). A
snapshot run has no controller elements.
"""
const QSTS_CONTROLLER_QUANTITIES = ["position", "bs_mvar", "ref_position", "dpos_ref", "moves", "at_limit", "locked"]

# column positions in the value arrays, resolved once from the lists above
# so the two cannot drift apart
_qsts_col(list::Vector{String}, name::String)::Int = something(findfirst(==(name), list))
const _QB_VM = _qsts_col(QSTS_BUS_QUANTITIES, "vm_pu")
const _QB_VA = _qsts_col(QSTS_BUS_QUANTITIES, "va_deg")
const _QB_SV_DVM = _qsts_col(QSTS_BUS_QUANTITIES, "sv_dvm_pu")
const _QB_SV_DVA = _qsts_col(QSTS_BUS_QUANTITIES, "sv_dva_deg")
const _QR_P_FROM = _qsts_col(QSTS_BRANCH_QUANTITIES, "p_from_mw")
const _QR_Q_FROM = _qsts_col(QSTS_BRANCH_QUANTITIES, "q_from_mvar")
const _QR_P_TO = _qsts_col(QSTS_BRANCH_QUANTITIES, "p_to_mw")
const _QR_Q_TO = _qsts_col(QSTS_BRANCH_QUANTITIES, "q_to_mvar")
const _QR_LOADING = _qsts_col(QSTS_BRANCH_QUANTITIES, "loading_pct")
const _QR_P_LOSS = _qsts_col(QSTS_BRANCH_QUANTITIES, "p_loss_mw")
const _QR_Q_LOSS = _qsts_col(QSTS_BRANCH_QUANTITIES, "q_loss_mvar")
const _QR_TAP = _qsts_col(QSTS_BRANCH_QUANTITIES, "tap_ratio")
const _QR_SHIFT = _qsts_col(QSTS_BRANCH_QUANTITIES, "shift_deg")
const _QR_SV_DP_FROM = _qsts_col(QSTS_BRANCH_QUANTITIES, "sv_dp_from_mw")
const _QR_SV_DQ_FROM = _qsts_col(QSTS_BRANCH_QUANTITIES, "sv_dq_from_mvar")
const _QR_SV_DP_TO = _qsts_col(QSTS_BRANCH_QUANTITIES, "sv_dp_to_mw")
const _QR_SV_DQ_TO = _qsts_col(QSTS_BRANCH_QUANTITIES, "sv_dq_to_mvar")
const _QS_CONVERGED = _qsts_col(QSTS_STEP_QUANTITIES, "converged")
const _QS_ITERATIONS = _qsts_col(QSTS_STEP_QUANTITIES, "iterations")
const _QS_OUTER = _qsts_col(QSTS_STEP_QUANTITIES, "outer_iterations")
const _QS_FROZEN = _qsts_col(QSTS_STEP_QUANTITIES, "n_frozen")
const _QS_P_LOSS = _qsts_col(QSTS_STEP_QUANTITIES, "total_p_loss_mw")
const _QS_Q_LOSS = _qsts_col(QSTS_STEP_QUANTITIES, "total_q_loss_mvar")
const _QS_LOW_VM = _qsts_col(QSTS_STEP_QUANTITIES, "n_low_vm")
const _QS_SV_N_NODES = _qsts_col(QSTS_STEP_QUANTITIES, "sv_n_nodes")
const _QS_SV_MAX_DVM = _qsts_col(QSTS_STEP_QUANTITIES, "sv_max_dvm_pu")
const _QS_SV_RMS_DVM = _qsts_col(QSTS_STEP_QUANTITIES, "sv_rms_dvm_pu")
const _QS_SV_MAX_DVA = _qsts_col(QSTS_STEP_QUANTITIES, "sv_max_dva_deg")
const _QS_SV_RMS_DVA = _qsts_col(QSTS_STEP_QUANTITIES, "sv_rms_dva_deg")
const _QS_SV_OFFSET = _qsts_col(QSTS_STEP_QUANTITIES, "sv_va_offset_deg")
const _QS_SV_SPREAD = _qsts_col(QSTS_STEP_QUANTITIES, "sv_tn_spread_pu")
const _QS_SV_N_TERMINALS = _qsts_col(QSTS_STEP_QUANTITIES, "sv_n_terminals")
const _QS_SV_MAX_DP = _qsts_col(QSTS_STEP_QUANTITIES, "sv_max_dp_mw")
const _QS_SV_RMS_DP = _qsts_col(QSTS_STEP_QUANTITIES, "sv_rms_dp_mw")
const _QS_SV_MAX_DQ = _qsts_col(QSTS_STEP_QUANTITIES, "sv_max_dq_mvar")
const _QS_SV_RMS_DQ = _qsts_col(QSTS_STEP_QUANTITIES, "sv_rms_dq_mvar")
const _QS_RESYNC = _qsts_col(QSTS_STEP_QUANTITIES, "resync")
const _QS_N_MOVES = _qsts_col(QSTS_STEP_QUANTITIES, "n_moves")
const _QS_N_ISLANDS = _qsts_col(QSTS_STEP_QUANTITIES, "n_islands")
const _QS_N_ISOLATED = _qsts_col(QSTS_STEP_QUANTITIES, "n_isolated")
const _QS_SHED_LOAD = _qsts_col(QSTS_STEP_QUANTITIES, "shed_load_mw")
const _QS_MAX_DVM_STEP = _qsts_col(QSTS_STEP_QUANTITIES, "max_dvm_step_pu")
const _QS_MAX_DP_STEP = _qsts_col(QSTS_STEP_QUANTITIES, "max_dp_step_mw")
const _QS_N_VM_LOW = _qsts_col(QSTS_STEP_QUANTITIES, "n_vm_low")
const _QS_N_VM_HIGH = _qsts_col(QSTS_STEP_QUANTITIES, "n_vm_high")
const _QS_N_OVERLOAD = _qsts_col(QSTS_STEP_QUANTITIES, "n_overload")
const _QC_POSITION = _qsts_col(QSTS_CONTROLLER_QUANTITIES, "position")
const _QC_BS = _qsts_col(QSTS_CONTROLLER_QUANTITIES, "bs_mvar")
const _QC_REF = _qsts_col(QSTS_CONTROLLER_QUANTITIES, "ref_position")
const _QC_DPOS_REF = _qsts_col(QSTS_CONTROLLER_QUANTITIES, "dpos_ref")
const _QC_MOVES = _qsts_col(QSTS_CONTROLLER_QUANTITIES, "moves")
const _QC_AT_LIMIT = _qsts_col(QSTS_CONTROLLER_QUANTITIES, "at_limit")
const _QC_LOCKED = _qsts_col(QSTS_CONTROLLER_QUANTITIES, "locked")

const _QSTS_RESULT_FORMAT = "sparlectra-qsts-result"
# a format break (other columns, a renamed quantity, another unit, another
# address or gap rule) raises the major version; new quantities, new
# element kinds (the controllers of mode B), new files (qsts_switching.csv,
# qsts_metrics.csv) and new manifest keys do not
const _QSTS_RESULT_FORMAT_VERSION = "1.0"
const _QSTS_VALUES_HEADER = ["step", "element_id", "quantity", "value"]
const _QSTS_STEPS_HEADER = ["step", "label", "timestamp", "is_base", "status", "control_status", "iterations", "outer_iterations", "residual", "n_frozen", "reference", "message"]
const _QSTS_ELEMENTS_HEADER = ["element_id", "kind", "name", "from", "to", "vn_kv", "rating_mva"]
const _QSTS_SWITCHING_HEADER = ["step", "element_id", "old", "new", "steps", "trigger"]
const _QSTS_METRICS_HEADER = ["element_id", "metric", "value"]

# one net move of a controller in one step (qsts_switching.csv) and one
# metric (qsts_metrics.csv); positions and steps as in
# QSTS_CONTROLLER_QUANTITIES
const _QstsSwitchRow = NamedTuple{(:step, :element_id, :old, :new, :steps, :trigger),Tuple{Int,String,Int,Int,Int,Symbol}}
const _QstsMetricRow = NamedTuple{(:element_id, :metric, :value),Tuple{String,String,Float64}}

"""
    QstsSVReference

The SV state of one snapshot, the reference of the SV comparison of a
snapshot run. Built by `buildCGMESSeriesUnion` (SparlectraAdapters) from the direct
import of each snapshot, with the exclusions of `compareWithSV` (SparlectraAdapters):

- `tn_buses`, `vm_pu`, `va_deg`: one entry per topological node of the
  snapshot with an `SvVoltage` (`v / vn` and `angle`), with the union buses
  that node covers;
- `branch`, `side`, `p_mw`, `q_mvar`: one entry per `SvPowerFlow` at a line
  or transformer terminal, with the branch position in the union template
  and the side (`:from`, `:to`) the snapshot import gives the terminal.
"""
struct QstsSVReference
  tn_buses::Vector{Vector{Int}}
  vm_pu::Vector{Float64}
  va_deg::Vector{Float64}
  branch::Vector{Int}
  side::Vector{Symbol}
  p_mw::Vector{Float64}
  q_mvar::Vector{Float64}
end

# The input of a snapshot run, the same for both sources: the unsolved
# template, its index and the full delta of every step against it. The
# template is never changed. `start_ops` empty: a snapshot step starts warm
# from the base solution (SCF series, event series); one list per step: a
# snapshot step starts from these bus start values instead (a CGMES union,
# the state of each snapshot), and a sequential step leaves them out.
struct _QstsInput
  name::String
  origin::Symbol                                    # :cgmes_series, :scf_series
  template::Net
  index::ScenarioIndex
  ops::Vector{Vector{PatchOp}}
  start_ops::Vector{Vector{PatchOp}}
  labels::Vector{String}
  timestamps::Vector{String}                        # ISO 8601 UTC, "" without time
  base_step::Int                                    # 0: the base case is no step (SCF)
  mark_isolated::Bool                               # false: the delta carries the isolation (CGMES)
  residual::Vector{Int}                             # differences a delta cannot express, per step
  sv::Vector{Union{Nothing,QstsSVReference}}
  step_minutes::Union{Nothing,Float64}
  event_list::Dict{String,Any}                      # source and row count of an event series, empty otherwise
end

"""
    QstsStepInfo

One solve of a snapshot run (step 0 is the base case):

- `step`, `label`, `timestamp` (ISO 8601 UTC, empty without time), `is_base`
  (the step whose snapshot is the base case);
- `status`: `:solved`, `:not_converged` (the solve, or one AC island of a
  net with several, ended without convergence) or `:solver_error` (the
  solver threw; `message` holds the first line);
- `control_status`: the status of the controller run (`:converged`,
  `:max_outer_iterations`, `:blocked`, ...) with `qsts.snapshot_controls =
  true`, `:none` without controllers; a controller status other than
  convergence does not change `status`;
- `iterations`: Newton iterations (with controllers the larger of the sum
  over all passes and the last pass; for a non-converged AC island the
  iterations of that island), `outer_iterations`;
- `residual`: differences between the snapshot and template plus delta
  that the delta cannot express (CGMES), else 0;
- `n_frozen`: buses in electrical islands without a slack and without a PV
  bus; the solver holds their start voltage, so they get no values;
- `reference`: slack buses after the solve (bus positions);
- `message`: first line of the solver error; for AC islands that did not
  converge the message of the solve (island, buses, iterations) and status,
  iterations, reason and final mismatch of each such island; empty
  otherwise.
"""
struct QstsStepInfo
  step::Int
  label::String
  timestamp::String
  is_base::Bool
  status::Symbol
  control_status::Symbol
  iterations::Int
  outer_iterations::Int
  residual::Int
  n_frozen::Int
  reference::Vector{Int}
  message::String
end

"""
    QstsElements

The elements of a QSTS run, by position in the template. Bus fields:
`bus_ids` (the address, see [`runQsts`](@ref)), `bus_names`, `bus_vn_kv`,
`bus_reported` (`false` for the star point of a three-winding transformer,
which has values in `bus_values` but no rows in the long table). Branch
fields: `branch_ids`, `branch_names`, `branch_kind` (`:line`,
`:transformer`, `:equivalent_branch` for a CGMES `EquivalentBranch`,
`:coupler`), `branch_from`, `branch_to` (bus positions) and
`branch_rating_mva` (`NaN` without a rating). The couplers with a current
limit follow the branches, their rating is the power of the limit at rated
voltage; a coupler without a limit is not listed.

Controller fields, filled by a sequential run only, one entry per tap
controller (followers belong to their master) and per shunt bank
controller in the order of `collect_outer_controllers`:
`controller_ids` (`<actuator address>#OLTC`, `#PST`, `#SCHRAEG`, `#MSC` or
`#SVC`), `controller_names` (`control_name`), `controller_kind` (`:OLTC`,
`:PST`, `:SCHRAEG`, `:MSC`, `:SVC`), `controller_actuator` (address of the
transformer, of the bank's shunt when the series addresses it, else of the
bank's bus) and `controller_target` (address of the regulated bus, empty
without one).
"""
struct QstsElements
  bus_ids::Vector{String}
  bus_names::Vector{String}
  bus_vn_kv::Vector{Float64}
  bus_reported::BitVector
  branch_ids::Vector{String}
  branch_names::Vector{String}
  branch_kind::Vector{Symbol}
  branch_from::Vector{Int}
  branch_to::Vector{Int}
  branch_rating_mva::Vector{Float64}
  controller_ids::Vector{String}
  controller_names::Vector{String}
  controller_kind::Vector{Symbol}
  controller_actuator::Vector{String}
  controller_target::Vector{String}
end

"""
    QstsResult

The result of [`runQsts`](@ref):

- `name`, `origin` (`:cgmes_series`, `:scf_series`), `mode` (`:snapshots`,
  `:sequential`),
  `base_step` (0 for an SCF series, whose base case is no step),
  `step_minutes` (`nothing` for irregular steps);
- `base`: the base case solve as a [`QstsStepInfo`](@ref) with step 0;
- `steps`: one [`QstsStepInfo`](@ref) per step;
- `elements`: the [`QstsElements`](@ref);
- `bus_values[bus, q, step]`, `branch_values[branch, q, step]`,
  `step_values[q, step]`, `controller_values[controller, q, step]` with `q`
  the position in [`QSTS_BUS_QUANTITIES`](@ref),
  [`QSTS_BRANCH_QUANTITIES`](@ref), [`QSTS_STEP_QUANTITIES`](@ref),
  [`QSTS_CONTROLLER_QUANTITIES`](@ref); `NaN` is no value;
- `switching`: the net moves of a sequential run, see [`qstsSwitching`](@ref Sparlectra.Batch.qstsSwitching);
  `metrics`: its metrics, see [`qstsMetrics`](@ref Sparlectra.Batch.qstsMetrics); both empty in a
  snapshot run;
- `max_iter`, `tol`, `snapshot_controls`, `tap_control`,
  `map_energy_source`, `qsts` (the `qsts` section of the run),
  `event_list` (source file and row count of an event series, see
  [`qstsEventSeries`](@ref), empty otherwise): the settings the manifest
  records;
- `notes`: the changes of the step configuration against the passed one,
  a base case without convergence and similar, and one note per converged
  solve (base case or step) with an energized bus below
  `power_flow.plausibility.vmin_warn`, naming the lowest bus and its
  voltage; the same text is logged as a warning.

[`qstsLongTable`](@ref Sparlectra.Batch.qstsLongTable) and [`qstsValues`](@ref Sparlectra.Batch.qstsValues) read it,
[`writeQstsResults`](@ref Sparlectra.Batch.writeQstsResults) writes it.
"""
struct QstsResult
  name::String
  origin::Symbol
  mode::Symbol
  base_step::Int
  step_minutes::Union{Nothing,Float64}
  base::QstsStepInfo
  steps::Vector{QstsStepInfo}
  elements::QstsElements
  bus_values::Array{Float64,3}
  branch_values::Array{Float64,3}
  step_values::Matrix{Float64}
  controller_values::Array{Float64,3}
  switching::Vector{_QstsSwitchRow}
  metrics::Vector{_QstsMetricRow}
  max_iter::Int
  tol::Float64
  snapshot_controls::Bool
  tap_control::Bool
  map_energy_source::Bool
  qsts::QstsConfig
  event_list::Dict{String,Any}
  notes::Vector{String}
end

# the loosely typed keywords of runQsts behind one concrete struct, so the
# run body compiles once (compile rule 2)
struct _QstsRunOptions
  parallel_enabled::Union{Nothing,Bool}
  parallel_max_tasks::Union{Nothing,Int}
  parallel_min_work_items::Union{Nothing,Int}
  progress::Any                                     # nothing, or callable (done, total)
end


# The settings a snapshot run (mode :snapshots) or a sequential run (mode
# :sequential) cannot use, each with its key named.
_qsts_check_config(config::SparlectraConfig) = _qsts_check_config(config, :snapshots)
function _qsts_check_config(config::SparlectraConfig, mode::Symbol)
  run = mode === :snapshots ? "a snapshot run" : "a sequential run"
  # off (the default) reaches this check from runQsts; name both run modes
  config.qsts.mode === :off && throw(ArgumentError("runQsts: qsts.mode is off; set qsts.mode = snapshots or sequential"))
  config.qsts.mode === mode || throw(ArgumentError(string("runQsts: qsts.mode is ", config.qsts.mode, "; ", run, " needs qsts.mode = ", mode)))
  pf = config.powerflow
  # DC refuses controllers and APSLF leaves them out (execution.jl)
  pf.solver === :rectangular || throw(ArgumentError(string("runQsts: power_flow.solver is ", pf.solver, "; ", run, " needs power_flow.solver = rectangular")))
  # auto chooses the start and step strategy per net, so each step would get its own
  pf.mode === :auto && throw(ArgumentError(string("runQsts: power_flow.mode = auto chooses the strategy per step; ", run, " needs power_flow.mode = manual")))
  # the external grid adds buses inside run_sparlectra only, so the template
  # and the run would not match
  pf.external_grid.enabled && throw(ArgumentError(string("runQsts: power_flow.external_grid.enabled = true adds buses the series does not know; ", run, " needs it off")))
  return nothing
end


"""
    runQsts(series::SCFSeries; config, parallel_enabled = nothing, parallel_max_tasks = nothing, parallel_min_work_items = nothing, progress = nothing) -> QstsResult
    runQsts(union::CGMESSeriesUnion; config, ...) -> QstsResult

QSTS mode A (`qsts.mode = snapshots`): solve every step of a series on its
own. The input is not changed.

1. Checks, each an `ArgumentError` with the key named: `qsts.mode =
   snapshots`, `power_flow.solver = rectangular`, `power_flow.mode` not
   `auto`, `power_flow.external_grid.enabled = false`; for a CGMES union
   also `cgmes_import.*` equal to the configuration the union was built
   with. The deltas pass [`validate_scenarios`](@ref) against the template,
   but a `tap_pos` op on a transformer with a tap controller (of the case
   or of `control.controllers`) is refused only when the controllers run
   (`qsts.snapshot_controls = true` with `control.enabled`).
2. The base case: the template solved with `config` (for an SCF series the
   base case of the file, for a CGMES union the snapshot of its base step).
3. Every step: a fresh copy of the unsolved template, the full delta of
   the step ([`apply!`](@ref)), one solve. A step of an SCF series starts
   from the bus voltages of the base solution. A step of a CGMES union
   starts from the state of its own snapshot: its delta carries the start
   of every bus the snapshot keeps in service (the SV voltage, without one
   the neighbour start of the importer), whatever the base case gives;
   there is no warm start and no fallback to one. Steps of an SCF series are marked for
   isolation again by the rule of the power flow (`markIsolatedBuses!`
   with `links = true`: a bus behind a closed link is in service with its
   link group), and a part of the net without a source (no unit with
   P > 0 or voltage regulation) is isolated with its injections zeroed,
   as the CGMES import does; one note per such step names the buses and
   the load left unsupplied. A CGMES delta carries the isolation itself,
   and a bus it isolates only for lack of a branch of its own gets the
   values of its link group while the group is solved. An isolated bus in a closed-link
   group with a live member starts at the voltage of the first live member,
   since the solver starts the group from its smallest bus.

Taps and shunt banks stay at the values of each snapshot: base and steps
run with `control.enabled = false`. With `qsts.snapshot_controls = true`
the `control` section of `config` applies in the base case and in every
step. The step configuration switches off the start generators and the
rescue paths (`power_flow.rescue`, `dc.fallback`, `wrong_branch_rescue`),
power mode and the island parallelism, and switches the flat start off
when the steps have a start (a converged base case, a CGMES snapshot);
[`QstsResult`](@ref) `notes` list every key that differs from `config`.

The steps run in parallel over Julia threads under the
`runtime.parallel` switches of `config` (the keywords override them);
parallel and serial runs give identical results. `progress(done, total)`
is called once per finished step.

Element addresses: for a CGMES union the mRID (union topological node, line,
two-winding transformer, transformer end of a three-winding leg,
`<PowerTransformer mRID>#star`, `<mRID>#<class>` for a reused mRID); the
node addresses follow the base step. For an SCF series the component id.

With `qsts.mode = sequential` the SCF method runs QSTS mode B instead: the
steps in order, taps and banks carried from step to step; see
[`runQsts(::AbstractVector{SCFSeries})`](@ref); the CGMES method does the
same.
"""
function runQsts(series::SCFSeries; config::SparlectraConfig, parallel_enabled::Union{Nothing,Bool} = nothing, parallel_max_tasks::Union{Nothing,Integer} = nothing,
                 parallel_min_work_items::Union{Nothing,Integer} = nothing, @nospecialize(progress = nothing))::QstsResult
  config.qsts.mode === :sequential && return only(runQsts([series]; config = config, parallel_enabled = parallel_enabled, parallel_max_tasks = parallel_max_tasks,
                                                          parallel_min_work_items = parallel_min_work_items, progress = progress))
  _qsts_check_config(config)
  opts = _QstsRunOptions(parallel_enabled, parallel_max_tasks === nothing ? nothing : Int(parallel_max_tasks), parallel_min_work_items === nothing ? nothing : Int(parallel_min_work_items), progress)
  return _run_qsts(_qsts_scf_input(series, config), config, opts)
end

# the input of a run on an SCF series: the base case built under `config`,
# the deltas of the file, no SV reference
function _qsts_scf_input(series::SCFSeries, config::SparlectraConfig)::_QstsInput
  n = length(series.steps)
  return _QstsInput(series.name, :scf_series, build_net(series; config = config), series.index, series.ops, Vector{PatchOp}[], String[s.label for s in series.steps],
                    String[s.timestamp for s in series.steps], 0, true, zeros(Int, n), Union{Nothing,QstsSVReference}[nothing for _ in 1:n], series.step_minutes,
                    Dict{String,Any}(get(series.provenance, "event_list", Dict{String,Any}())))
end

"""
    runQsts(series::AbstractVector{SCFSeries}; config, parallel_enabled = nothing, parallel_max_tasks = nothing, parallel_min_work_items = nothing, progress = nothing) -> Vector{QstsResult}

QSTS on several SCF series, one [`QstsResult`](@ref) per series. With
`qsts.mode = snapshots` each series is a snapshot run (see
[`runQsts`](@ref)), one after the other. With `qsts.mode = sequential` it is
QSTS mode B; `runQsts(series::SCFSeries; config)` with that mode is the run
on one series.

Mode B solves the steps of a series in order, each on a fresh copy of the
template with the full delta of the step and the outer-loop controllers of
the `control` section running (`control.enabled = false` runs without them).
The state of the tap controllers (masters and followers) and the shunt bank
controllers goes from the last solved step to the next:

1. The base case is solved with the controllers; its solution is the start
   of step 1.
2. Every step: the start voltages (`qsts.sequential_start = previous`: the
   solution of the last solved step, `snapshot`: the solution of the same
   step in a snapshot run without controllers; a bus without a value there
   takes the base solution), the full delta (for a CGMES union without the
   snapshot start values of a snapshot run), the taps and banks the series
   gives the step read as reference, then the carried taps and banks written
   absolutely, then one solve with the controllers.
3. Resync steps (step 1 always, and with `qsts.resync_every = n` every step
   with `(k - 1) % n == 0`) keep the taps and banks of the series and clear
   the dead time and the hunting memory.
4. `qsts.dead_time_steps = d` locks a controller for the d steps after a
   counted move (`enabled = false` in those steps). A locked controller that
   does not stand at an end of its range also holds every controller with a
   larger priority number in that step.
5. A step that does not converge holds taps, banks and start voltages of
   the last solved step; its dead time runs on.

A `tap_pos` op on a transformer with a tap controller is the reference
position of its step (`notes` says so). The step configuration is the one
of a snapshot run with controllers, the island parallelism follows
`runtime.parallel` for one series and is off for several. The checks of a
snapshot run apply, with `qsts.mode = sequential`.

The result adds controller elements (`QstsElements.controller_ids`), the
values of [`QSTS_CONTROLLER_QUANTITIES`](@ref), the step quantities of mode
B in [`QSTS_STEP_QUANTITIES`](@ref), the switching list
([`qstsSwitching`](@ref Sparlectra.Batch.qstsSwitching)) and the metrics ([`qstsMetrics`](@ref Sparlectra.Batch.qstsMetrics)).

Several series run in parallel over Julia threads under `runtime.parallel`
(the keywords override it); the steps of one series run in order. Parallel
and serial runs give identical results. `progress(done, total)` is called
once per finished step over all series in mode B, once per step and series
in mode A.
"""
function runQsts(series::AbstractVector{SCFSeries}; config::SparlectraConfig, parallel_enabled::Union{Nothing,Bool} = nothing, parallel_max_tasks::Union{Nothing,Integer} = nothing,
                 parallel_min_work_items::Union{Nothing,Integer} = nothing, @nospecialize(progress = nothing))::Vector{QstsResult}
  if config.qsts.mode !== :sequential
    return QstsResult[runQsts(s; config = config, parallel_enabled = parallel_enabled, parallel_max_tasks = parallel_max_tasks, parallel_min_work_items = parallel_min_work_items,
                              progress = progress) for s in series]
  end
  _qsts_check_config(config, :sequential)
  return _run_qsts_sequential(_QstsInput[_qsts_scf_input(s, config) for s in series], config, parallel_enabled, parallel_max_tasks, parallel_min_work_items, progress)
end

# --- the engine hook -------------------------------------------------------
# The QSTS engine lives in Sparlectra.Batch (2.0.0, provisional; the package
# SparlectraBatch from 2.1.0 on). The core keeps the series source contract
# above and reaches the engine through this hook only, the pattern of the
# GPU hook `_GPU_BACKEND`: Batch registers its two entry points in
# `__init__`, so a precompiled or sysimage session has them too. The return
# annotations keep the callers inferable despite the `Ref{Any}`.
const _BATCH_BACKEND = Ref{Any}(nothing)

_register_batch_backend!(backend::NamedTuple{(:run_qsts, :run_qsts_sequential)}) = (_BATCH_BACKEND[] = backend; nothing)

function _batch_backend()
  b = _BATCH_BACKEND[]
  # registered by Sparlectra.Batch in __init__; unset only when a session
  # bypassed module initialization
  b === nothing && error("runQsts: the QSTS engine of Sparlectra.Batch is not registered; load Sparlectra normally (`using Sparlectra`) so its __init__ runs")
  return b
end

_run_qsts(input::_QstsInput, config::SparlectraConfig, opts::_QstsRunOptions)::QstsResult = _batch_backend().run_qsts(input, config, opts)

_run_qsts_sequential(inputs::Vector{_QstsInput}, config::SparlectraConfig, parallel_enabled::Union{Nothing,Bool}, parallel_max_tasks::Union{Nothing,Integer},
                     parallel_min_work_items::Union{Nothing,Integer}, @nospecialize(progress))::Vector{QstsResult} =
  _batch_backend().run_qsts_sequential(inputs, config, parallel_enabled, parallel_max_tasks, parallel_min_work_items, progress)

# The CGMES import options a QSTS result records (tap control, energy source
# mapping). Only a CGMES series can set them, so they read as off (their
# defaults) while SparlectraAdapters has not registered its cgmes section.
_qsts_cgmes_option(config::SparlectraConfig, name::Symbol)::Bool = _config_section(:cgmes) === nothing ? false : Bool(getproperty(config.cgmes, name))
