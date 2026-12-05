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
# Date: 20.5.2026
# file: src/config/configuration.jl
# purpose: typed configuration surface: all *Config structs including
#          SparlectraConfig, YAML loading and validation, and the active
#          global configuration state

using SHA

"""
    StartModeConfig

Typed power-flow start-option configuration. These fields collect the
flat-start and rectangular start-projection controls that otherwise tend to be
forwarded as long keyword lists through example and benchmark call chains.
"""
Base.@kwdef struct StartModeConfig
  flatstart::Bool = false
  angle_mode::Symbol = :dc
  voltage_mode::Symbol = :profile_blend
  profile_source::Symbol = :matpower_reference
  start_projection::Bool = false
  try_dc_start::Bool = true
  try_blend_scan::Bool = true
  branch_guard::Bool = true
  measure_candidates::Bool = true
  accept_unmeasured_dc_start::Bool = false
  dc_seed_unconditional::Bool = false
  # a candidate of the start projection on a flat seed (rescue ladder,
  # auto mode, keyword calls): the flat profile with every PQ magnitude
  # scaled by the product of the off-nominal transformer ratios on its path
  # from the reference; a run-level flat start switches it off for the whole
  # run (_flatstart_profile_config). See _ratio_profile_factors
  ratio_profile::Bool = true
  # flat start (and a stored start without angles): a bus the reference
  # reaches only across phase-shifting transformers starts at the slack angle
  # plus the shift sum of a path with the fewest shifters
  # (_flat_start_shift_angles); off, every bus starts at the slack angle
  rotate_behind_pst::Bool = false
  reuse_import_data::Bool = true
  blend_lambdas::Vector{Float64} = [0.25, 0.5, 0.75]
  dc_angle_limit_deg::Float64 = 60.0
end

"""
    StartCurrentIterationConfig

Guarded fixed-point current-injection pre-solve configuration. The stage is
disabled by default and, when enabled, only prepares the initial voltage profile
before the normal rectangular Newton-Raphson solve.
"""
Base.@kwdef struct StartCurrentIterationConfig
  enabled::Bool = false
  max_iter::Int = 10
  tol::Float64 = 1.0e-3
  damping::Float64 = 0.5
  accept_only_if_improved::Bool = true
  min_improvement_factor::Float64 = 0.98
  vm_min_pu::Float64 = 0.5
  vm_max_pu::Float64 = 1.5
  max_angle_step_deg::Float64 = 30.0
  only_for_large_cases::Bool = false
end

"""
    MeritLineSearchConfig

Typed configuration for the optional Armijo merit-function line search used
as an alternative acceptance criterion inside the rectangular Newton-Raphson
autodamp backtracking loop. Disabled by default; when disabled the solver
behaves exactly as before this feature was added. See
[Merit-Function Line Search](@ref) for the theoretical background.
"""
Base.@kwdef struct MeritLineSearchConfig
  enabled::Bool = false
  armijo_c1::Float64 = 1.0e-4
  scale_p::Float64 = 1.0
  scale_q::Float64 = 1.0
  scale_v::Float64 = 1.0
  fallback_max_mismatch::Bool = true
end

"""
    TrustRegionConfig

Typed configuration for the optional scaled-Newton trust-region step control
in the rectangular Newton-Raphson solver: an alternative to `autodamp` that
caps the Newton step norm at an adaptive radius and accepts/rejects steps by
merit decrease. Disabled by default; mutually exclusive with `autodamp`. See
[Trust-Region Step Control](@ref) for the theoretical background.

`step_mode = :scaled` (default) rescales the full Newton direction to the
radius when it exceeds it, leaving pre-existing behavior byte-for-byte
unchanged. `step_mode = :dogleg` blends the Newton direction with a
steepest-descent (Cauchy) step along the dogleg path when the radius shrinks
below the Newton step norm, trading some convergence speed for graceful
degradation when the Newton direction becomes a poor descent direction. See
[Trust-Region Step Control](@ref), "Dogleg step mode".
"""
Base.@kwdef struct TrustRegionConfig
  enabled::Bool = false
  initial_radius::Float64 = 1.0
  min_radius::Float64 = 1e-4
  max_radius::Float64 = 10.0
  eta_accept::Float64 = 0.1
  shrink_factor::Float64 = 0.5
  expand_factor::Float64 = 2.0
  expand_threshold::Float64 = 0.75
  step_mode::Symbol = :scaled
end

# default of power_flow.qlimits.guard.violation_threshold_pct, shared by the
# struct default and the loader
const DEFAULT_QLIMIT_GUARD_VIOLATION_THRESHOLD_PCT = 1.0

"""
    QLimitConfig

Typed reactive-power limit switching configuration used by power-flow runners.
"""
Base.@kwdef struct QLimitConfig
  start_iter::Int = 3
  start_mode::Symbol = :iteration_or_auto
  auto_q_delta_pu::Float64 = 1e-4
  hysteresis_pu::Float64 = 0.01
  cooldown_iters::Int = 1
  # voltage margin of the PQ->PV release of a clamped machine (#375): at
  # Qmax the bus is released when Vm > Vset + margin, at Qmin when
  # Vm < Vset - margin
  reenable_v_hyst_pu::Float64 = 1e-4
  # size bound of the final Q-limit check every enforcement mode ends with:
  # an overshoot up to hysteresis_pu is within_hysteresis, up to this value
  # bounded (accepted with a warning), beyond it a remaining violation
  final_q_accept_pu::Float64 = 0.02
  # pass limit of the classic outer loop (classic_simultaneous,
  # classic_one_at_a_time): the power-flow solves after the base solve, one
  # per Q-limit update; reaches the solver keyword qlimit_max_outer
  classic_max_passes::Int = 30
  guard::Bool = true
  guard_min_q_range_pu::Float64 = 0.02
  guard_zero_range_mode::Symbol = :lock_pq
  guard_narrow_range_mode::Symbol = :lock_pq
  guard_max_switches::Int = 3
  guard_freeze_after_repeated_switching::Bool = true
  guard_accept_bounded_violations::Bool = false
  guard_max_remaining_violations::Int = 0
  guard_violation_mode::Symbol = :lock_pq
  # overshoot beyond a limit, in percent of the bus Q band Qmax - Qmin,
  # from which the lock_pq violation rule switches a PV bus to PQ
  guard_violation_threshold_pct::Float64 = DEFAULT_QLIMIT_GUARD_VIOLATION_THRESHOLD_PCT
  guard_log::Bool = true
  trace_buses::Vector{Int} = Int[]
  # PV buses (internal positions) that run as PQ from the start of every
  # solve, at their scheduled Q clamped into their limits, never released
  # back to PV; read only while Q limits are enforced
  lock_pv_to_pq_buses::Vector{Int} = Int[]
  ignore_q_limits::Bool = false
  enforcement_mode::Symbol = :active_set
end

# islands of at least this many buses run on their own tasks (0.30.2);
# defined before the struct that uses it as a default
const DEFAULT_ISLANDS_PARALLEL_MIN_BUSES = 200

"""
    IslandPowerFlowConfig

Configuration for AC-island-aware power-flow diagnostics.
"""
Base.@kwdef struct IslandPowerFlowConfig
  enabled::Bool = true
  # ignored since 0.30.2 (islands run in parallel by size, see
  # parallel_min_buses); kept so that struct users keep compiling
  mode::Symbol = :solve_independent
  # islands of at least this many buses run on their own tasks when two
  # or more of them exist and Julia has more than one thread (0.30.2)
  parallel_min_buses::Int = DEFAULT_ISLANDS_PARALLEL_MIN_BUSES
  reference_policy::Symbol = :matpower_like
  diagnostic_continue_after_failure::Bool = true
end

"""
    DcPowerFlowConfig

Typed configuration for the standalone DC power flow ([`rundcpf!`](@ref)),
used when `power_flow.solver == :dc`.

`angle_reference_deg` is the uniform angle offset added to every bus after
the slack-referenced linear solve (the slack bus itself is fixed at this
reference), see [`solve_dc_powerflow`](@ref) for why this post-hoc shift is
exact. `ignore_out_of_service` documents that `status == 0` branches are
always excluded from the B′ assembly (there is currently no supported way
to include them; the field exists for forward compatibility with the YAML
schema, not as a live toggle).
"""
Base.@kwdef struct DcPowerFlowConfig
  angle_reference_deg::Float64 = 0.0
  ignore_out_of_service::Bool = true
  # Run the standalone DC power flow when the AC solve (and the rescue
  # ladder, if enabled) did not converge. The AC status stays "not
  # converged": the fallback only leaves a usable DC state in the net.
  fallback::Bool = false
end

"""
    DistributedSlackConfig

Distributed active-power slack (issue #192): the REF bus keeps the angle
reference while the island's active-power imbalance is absorbed by a set of
participating generators via one scalar `lambda_P` per island.

# Fields
- `enabled::Bool`: off by default, disabled reproduces the classical
  single-slack behavior bit-for-bit.
- `p_mode::Symbol`: how raw participation weights are derived:
  `:pg_weighted` (scheduled Pg), `:pmax_weighted` (maxP),
  `:headroom_weighted` (`max(maxP − Pg, 0)`), `:imported`
  (`ProSumer.participationFactor`, filled from MATPOWER `APF` /
  CGMES `GeneratingUnit.normalPF`), `:explicit` (the `weights` table).
- `respect_p_limits::Bool`: diagnostic only, WARN when a participant's
  corrected P leaves `[minP, maxP]`; no re-dispatch.
- `fallback::Symbol`: `:error` throws when an island has no valid participant;
  `:ref_only` falls back to the classical slack for that island with a warning.
- `weights::Dict{String,Float64}`: `:explicit` mode only, bus name (or bus
  index as string) → weight.
"""
Base.@kwdef struct DistributedSlackConfig
  enabled::Bool = false
  p_mode::Symbol = :pg_weighted
  respect_p_limits::Bool = true
  fallback::Symbol = :error
  weights::Dict{String,Float64} = Dict{String,Float64}()
end

const DISTRIBUTED_SLACK_P_MODE_VALUES = (:pg_weighted, :pmax_weighted, :headroom_weighted, :imported, :explicit)
const DISTRIBUTED_SLACK_FALLBACK_VALUES = (:error, :ref_only)

"""
    ContingencyEventsConfig

Correlated contingency events (`contingency.events.*`): elements that trip
together, added to a generated N-1 list of an SCF case
([`generateCorrelatedEvents`](@ref)).

# Fields
- `enabled::Bool`: add the events at all (default `false`).
- `double_circuits::Bool`: branches with the same two endpoints (default
  `true`, effective once `enabled`).
- `busbars::Bool`: one busbar section: its branches and its closed
  couplers (default `false`).
- `substations::Bool`: a whole station, every branch at all its sections
  (default `false`).
- `links::Bool`: each closed coupler alone (default `false`).
- `name_groups::Bool`: branches whose file names share a stem (default
  `false`).
- `name_stem_pattern::String`: the regular expression of the circuit
  suffix a name group strips (default `"[ _#(-]?[0-9]{1,2}[)]?\$"`).
- `max_members::Int`: events with more members are skipped (default `6`).
"""
Base.@kwdef struct ContingencyEventsConfig
  enabled::Bool = false
  double_circuits::Bool = true
  busbars::Bool = false
  substations::Bool = false
  links::Bool = false
  name_groups::Bool = false
  name_stem_pattern::String = "[ _#(-]?[0-9]{1,2}[)]?\$"
  max_members::Int = 6
end

const CONTINGENCY_PAIR_RULE_VALUES = (:all,)

"""
    ContingencyPairsConfig

N-2 branch pairs (`contingency.pairs.*`) added to a generated N-1 list of an
SCF case ([`generateBranchPairs`](@ref)).

# Fields
- `enabled::Bool`: add the pairs (default `false`).
- `rule::Symbol`: which pairs; `:all` is every unordered pair of closed
  branches (the full enumeration).
- `max_pairs::Int`: a run with more pairs stops with a message before
  anything is solved (default `50000`); there is no silent truncation.
"""
Base.@kwdef struct ContingencyPairsConfig
  enabled::Bool = false
  rule::Symbol = :all
  max_pairs::Int = 50000
end

"""
    ContingencyConfig

Configuration of the contingency batch (issue #331), with the correlated
events (`events`, a [`ContingencyEventsConfig`](@ref)) and the N-2 pairs
(`pairs`, a [`ContingencyPairsConfig`](@ref)) of #355.

# Fields
- `max_iter::Int`: iteration limit of every outage and scenario solve
  (default `30`); the base case of the batch is solved with
  `power_flow.max_iter`, so a lower value here keeps a batch fast without
  touching the base case.
- `rescue_ladder::Vector{Symbol}`: the per-case start-value ladder, an ordered,
  duplicate-free subset of `(:warm, :apslf, :dc, :flat)`. Default `[:warm]`
  reproduces the pre-#331 single warm solve. Each stage is one bounded solve
  with a distinct start recipe, tried in order until one converges. The allowed
  stages and their recipes are documented on [`runContingencies!`](@ref); the
  set is validated (subset, no duplicates) by `_validate_contingency_ladder`.
- `screening_mode::Symbol`: contingency screening on the base factorization
  `:off` (default) gives every scenario the full solve,
  `:flag` estimates every non-islanding outage with one Woodbury-corrected
  Newton step on the base Jacobian and runs the full solve only for flagged
  scenarios, `:only` reports the estimates without full runs (islanding and
  failed-screen scenarios still get the full solve). `:off` is the default
  DELIBERATELY: the gate calibration showed classes of outages
  a residual step cannot see (Q-capability loss behind a zero residual), so
  `:flag` is an opt-in for networks where the user has checked the
  screening share and the margins once. This config key drives the SERVICE
  path; the programmatic keyword default is `:off` as well.
- `warm_active_set::Bool`: start every outage and scenario from the base
  case's PV/PQ state (default `true` since 0.30.3); see [N-1 Contingency
  Analysis](@ref contingency_warm_active_set).
- `warm_cold_check::Bool`: switch for the cold check below (default `false`:
  the warm result counts alone); `true` recomputes tight outages cold.
- `warm_cold_check_margin_pu::Float64`: with the warm active set, an outage
  or scenario whose lowest voltage comes within this margin of the lower
  voltage limit, or that has an overload or a voltage violation, is solved
  a second time cold (from the file's PV/PQ state) and the less favourable of
  the two results counts (default `0.02`).
- `screening_margin_pct::Float64`: the flagging margin (default `10.0`): a
  scenario is flagged for the full run when a branch's estimated loading
  plus the change the outage causes on it (at least 1 point, at most the
  margin) reaches 100 percent, or an estimated voltage comes within
  `margin` percent of the band width of a band limit.
"""
Base.@kwdef struct ContingencyConfig
  rescue_ladder::Vector{Symbol} = [:warm]
  # iteration limit of every outage and scenario solve; the base case of the
  # batch keeps power_flow.max_iter (30 is the limit the batch always used)
  max_iter::Int = 30
  screening_mode::Symbol = :off
  screening_margin_pct::Float64 = 10.0
  # warm active set (0.30.2): outages and scenarios start from the base
  # case's PV/PQ state (its clamped machines as PQ at the reached limit);
  # the release rule stays free to undo a clamp. Default since 0.30.3:
  # about half the Newton steps; where the active set is not unique the warm
  # start can land on a different solution than the cold one
  warm_active_set::Bool = true
  # the cold check of the warm active set, an option (default off): when on,
  # a warm result within this margin (pu) above the lower voltage limit, or
  # with a violation, is solved again cold and the less favourable result
  # counts
  warm_cold_check::Bool = false
  warm_cold_check_margin_pu::Float64 = 0.02
  events::ContingencyEventsConfig = ContingencyEventsConfig()
  pairs::ContingencyPairsConfig = ContingencyPairsConfig()
end

# the default of the cold-check margin, one source with the struct above
const DEFAULT_WARM_COLD_CHECK_MARGIN_PU = ContingencyConfig().warm_cold_check_margin_pu

const CONTINGENCY_SCREENING_MODE_VALUES = (:off, :flag, :only)

"""
    ExternalGridConfig

Compute the marked slack bus as a non-ideal external-grid source (issue
#299): the reference voltage moves to a hidden internal bus behind the
feeder impedance `z = Un²/Sk''`, so the connection-bus voltage reacts to
loading instead of being held ideally stiff.

# Fields
- `enabled::Bool`: off by default, the classical ideal slack.
- `source::Symbol`: where `Sk''`/`R/X` come from: `:auto` prefers the
  values a CGMES delivery declares on the slack bus's
  `ExternalNetworkInjection` and falls back to the config numbers below
  (MATPOWER/DTF carry no such data); `:config` always uses the config
  numbers.
- `sk_MVA::Float64`: initial symmetrical short-circuit power of the feeder.
- `rx::Float64`: its R/X ratio.
"""
Base.@kwdef struct ExternalGridConfig
  enabled::Bool = false
  source::Symbol = :auto
  sk_MVA::Float64 = 2000.0
  rx::Float64 = 0.1
end

const EXTERNAL_GRID_SOURCE_VALUES = (:auto, :config)

# power_flow.plausibility.vmin_warn: one source for the struct and the loader
const DEFAULT_PLAUSIBILITY_VMIN_WARN_PU = 0.7

"""
    PowerFlowPlausibilityConfig

Plausibility check of a numerically converged AC power-flow solution. The
check never changes the run status; it only reports.

# Fields
- `vmin_warn::Float64`: lowest acceptable voltage magnitude in pu at an
  energized bus, on every voltage level. A converged solution with a bus
  below it gets a warning that names the lowest bus and its voltage, in the
  run result (`diagnostics.plausibility_warning`) and in the log. A Newton
  solve can converge on the low-voltage branch of a heavily loaded network;
  this check makes such a result visible. `0` switches the check off.
"""
Base.@kwdef struct PowerFlowPlausibilityConfig
  vmin_warn::Float64 = DEFAULT_PLAUSIBILITY_VMIN_WARN_PU
end

"""
    ApslfConfig

Typed configuration for the AnalyticLoadFlow.jl-backed analytic power-series
solver (`ApslfSolver`), used when `power_flow.solver == :apslf`. The series
is evaluated with Padé approximants (AnalyticLoadFlow has no other
evaluation), so there is no evaluation switch.

`precision` (`power_flow.apslf.precision`) is the arithmetic of the series
and the Padé evaluation: `:float64` (default) or `:double_double`
(AnalyticLoadFlow 0.11). Double-double helps where a Float64 run stagnates
above the tolerance (diagnosis `precision_limit`); without NR polish it needs
order 48 or 56. The loader rejects any other value.
"""
Base.@kwdef struct ApslfConfig
  order::Int = 24
  nr_polish::Bool = false
  # Padé-pole margin (APSLF convergence radius) evaluated after the solve;
  # costs about as much as the solve, hence switchable
  convergence_radius::Bool = true
  precision::Symbol = :float64
end

"""
    ComputeBackendConfig

Where the sparse linear system of each Newton step is solved
(`power_flow.compute_backend`):

- `mode`: `:cpu` (default, the UMFPACK path of `power_flow.linear_solver`),
  `:gpu` (NVIDIA cuDSS through the CUDA extension) or `:auto` (the GPU
  advisor decides from the bus count, see [`gpu_advice`](@ref)).
- `gpu_precision`: `:float64` or `:float32_mixed` (Jacobian factorized and
  solved in Float32 on the GPU, mismatch and voltage update in Float64,
  same convergence criterion).
- `gpu_fallback_to_cpu`: without the extension, without a working GPU or on
  a GPU error the step runs on the CPU and the reason is recorded; `false`
  makes these cases an error.
- `gpu_fast_mode`: `false` (default) runs cuDSS in its deterministic mode,
  so two runs of one case give the same bits. `true` drops that mode:
  refactorization and solve are faster, but the last bits of a step vary
  from run to run, and a bus within rounding distance of its Q limit can
  end on either side.
"""
Base.@kwdef struct ComputeBackendConfig
  mode::Symbol = :cpu
  gpu_precision::Symbol = :float64
  gpu_fallback_to_cpu::Bool = true
  gpu_fast_mode::Bool = false
end

"""
    ApslfStartConfig

Typed configuration for using the analytic power-series solver as a start-value
generator ahead of the rectangular Newton-Raphson solve. Deliberately has no
`nr_polish` field: polishing is left to the downstream NR solve, so
the generator always runs with `nr_polish=false` internally.
"""
Base.@kwdef struct ApslfStartConfig
  enabled::Bool = false
  order::Int = 40
end

"""
    PowerFlowConfig

Typed power-flow configuration. It owns solver tolerances, sparse execution
settings, automatic damping, start-mode controls, and Q-limit behavior.
"""
Base.@kwdef struct PowerFlowConfig
  method::Symbol = :rectangular
  # :manual keeps every option as configured; :auto inspects the imported
  # network and fills the start/step/Q-limit strategy for keys the user
  # did not set explicitly (see auto_powerflow.jl and integration.md)
  mode::Symbol = :manual
  solver::Symbol = :rectangular
  linear_solver::Symbol = :umfpack_reuse
  compute_backend::ComputeBackendConfig = ComputeBackendConfig()
  apslf::ApslfConfig = ApslfConfig()
  apslf_start::ApslfStartConfig = ApslfStartConfig()
  # convergence bound for the LARGEST SINGLE bus mismatch (infinity norm
  # over active and reactive residuals alike; PV voltage rows share the
  # same per-unit bound as a voltage quantity). Readable physically as
  # tol * baseMVA: the 1e-8 default equals 1 W at a 100 MVA base
  # (the run log and diagnostics print the equivalent)
  tol::Float64 = 1.0e-8
  # Physical spelling of the same bound: when set,
  # tol_MW WINS over tol and is converted with the network's own base
  # (tol = tol_MW / baseMVA) at the moment the tolerance meets the net,
  # because the base is unknown while the configuration is read. `nothing`
  # means "not set" and changes nothing.
  tol_MW::Union{Nothing,Float64} = nothing
  max_iter::Int = 30
  autodamp::Bool = false
  autodamp_min::Float64 = 0.05
  # how the Newton step is applied to the complex bus voltages:
  # :polar (default since 0.21) applies it as the polar Newton update
  # (magnitude times 1 + Re(dV/V), angle plus Im(dV/V)), which reproduces
  # MATPOWER's newtonpf iterates with the same Jacobian; :rectangular adds
  # the step (V + dV), the update up to 0.20.5
  newton_update::Symbol = :polar
  # power mode (0.30.1): a repeated solve on one network keeps the Ybus,
  # the symbolic analysis of the sparse LU (KLU when the extension is
  # loaded) and its work arrays between solves and skips the ranked
  # mismatch diagnostics; off for a single run
  power_mode::Bool = false
  # sparse LU of power mode (0.30.2): `auto` chooses once per network from
  # KLU's symbolic flop estimate of the first Jacobian against
  # POWER_MODE_LU_KLU_MAX_FLOPS (UMFPACK when the KLU extension is not
  # loaded); `klu` and `umfpack` fix the backend. Read only with power mode
  power_mode_lu::Symbol = DEFAULT_POWER_MODE_LU
  # dishonest Newton (0.30.2, off by default): after a Newton step that cut
  # the maximum mismatch by at least `jacobian_reuse_min_reduction`, the
  # next step solves with the factorization of the previous Jacobian
  # instead of building and refactorizing a new one; at most
  # `jacobian_reuse_max_steps` reused steps in a row. Never in the first two
  # steps, never after an active-set switch, never with the trust region
  # (its dogleg needs the current Jacobian). Same tolerance, same solution;
  # works with and without power mode on the factorization-reuse backends.
  jacobian_reuse::Bool = DEFAULT_JACOBIAN_REUSE
  jacobian_reuse_min_reduction::Float64 = DEFAULT_JACOBIAN_REUSE_MIN_REDUCTION
  jacobian_reuse_max_steps::Int = DEFAULT_JACOBIAN_REUSE_MAX_STEPS
  # fixed Jacobian pattern (1.2.3): the Jacobian keeps the entries of both
  # bus types (the PQ pattern, explicit zeros where a PV bus has none), so a
  # PV/PQ switch keeps the LU analysis of the factorization-reuse backends.
  # Same values, same solution. `:auto` (YAML `auto`, the default) uses it
  # on a solved network (island) of at least
  # `jacobian_fixed_pattern_min_buses` buses, `:on` (`true`) always, `:off`
  # (`false`) never. A Symbol, not a Bool, because of the third value; `:on`
  # and `:off` instead of `true` and `false` because `:true` is the Bool
  # literal in Julia (same values as rectangular_preallocate_workspace).
  # No effect with linear_solver umfpack; KLU still analyses after a
  # switch, because its refactorization keeps the old pivots.
  jacobian_fixed_pattern::Symbol = DEFAULT_JACOBIAN_FIXED_PATTERN
  jacobian_fixed_pattern_min_buses::Int = DEFAULT_JACOBIAN_FIXED_PATTERN_MIN_BUSES
  # Promote the strongest injection to slack when none is registered
  # (ensureSlack!); off by default so data errors stay visible.
  auto_slack::Bool = false
  # Retry a non-converged AC solve from the original start state with a fixed
  # strategy ladder (alternate start, autodamp, DC-seeded projection,
  # settled Q-limits). ON by default: only failed runs pay for the retries,
  # and a user who gets a result instead of a divergence message is the
  # whole point. Turn off for solver studies that must see the raw failure.
  rescue::Bool = true
  wrong_branch_detection::Symbol = :warn
  wrong_branch_rescue::Bool = false
  wrong_branch_min_vm_pu::Float64 = 0.70
  wrong_branch_max_vm_pu::Float64 = 1.30
  wrong_branch_max_angle_spread_deg::Float64 = 180.0
  wrong_branch_max_branch_angle_deg::Float64 = 90.0
  wrong_branch_min_low_vm_count::Int = 1
  # levels judged by the wrong-branch check: nominal voltage at or above
  # this floor (below it distribution feeders sit at 0.67 to 0.78 pu by
  # design); when no level reaches the floor, the highest level is judged
  wrong_branch_min_vn_kV::Float64 = 100.0
  # a level counts as collapsed when this share of its buses is below
  # wrong_branch_min_vm_pu (the single-bus rule min_low_vm_count stays)
  wrong_branch_low_vm_share::Float64 = 0.05
  # any judged bus angle beyond this bound (relative to the slack) is a
  # wrong-branch indicator
  wrong_branch_max_bus_angle_deg::Float64 = 120.0
  # Newton steps without a Q-limit switching event above this bound are
  # reported as a warning (a well-posed case takes 7 to 14); status unchanged
  wrong_branch_max_plain_steps::Int = 20
  # a bus below this magnitude is a wrong branch on EVERY level, floor or
  # not (case2848rte's flat-start branch sits on its 63 kV level at 0.02 pu;
  # the generated distribution feeders stay above 0.67)
  wrong_branch_collapse_vm_pu::Float64 = 0.5
  # issue #462: the angle across every in-service branch at the reference
  # bus, phase shift compensated, on ANY voltage level (the branch-angle
  # rule above sees only branches with both ends on the highest level, so a
  # reference transformer into a lower level was never judged). Beyond
  # 90 degrees a branch sits past the maximum of its P-delta curve. A
  # finding is a warning (reason reference_branch_angle_exceeded); 0
  # switches the rule off.
  wrong_branch_max_reference_branch_angle_deg::Float64 = 90.0
  wrong_branch_rescue_max_attempts::Int = 2
  rectangular_workspace_reuse::Bool = true
  rectangular_preallocate_workspace::Symbol = :auto
  rectangular_workspace_min_buses::Int = 1000
  islands_enabled::Bool = true
  islands_mode::Symbol = :solve_independent
  islands_parallel_min_buses::Int = DEFAULT_ISLANDS_PARALLEL_MIN_BUSES
  islands_reference_policy::Symbol = :matpower_like
  start_mode::StartModeConfig = StartModeConfig()
  start_current_iteration::StartCurrentIterationConfig = StartCurrentIterationConfig()
  merit::MeritLineSearchConfig = MeritLineSearchConfig()
  trust_region::TrustRegionConfig = TrustRegionConfig()
  qlimits::QLimitConfig = QLimitConfig()
  islands::IslandPowerFlowConfig = IslandPowerFlowConfig()
  dc::DcPowerFlowConfig = DcPowerFlowConfig()
  distributed_slack::DistributedSlackConfig = DistributedSlackConfig()
  external_grid::ExternalGridConfig = ExternalGridConfig()
  plausibility::PowerFlowPlausibilityConfig = PowerFlowPlausibilityConfig()
end

const WRONG_BRANCH_DETECTION_VALUES = [:off, :warn, :fail, :rescue]
const POWERFLOW_SOLVER_VALUES = (:rectangular, :apslf, :dc)
const POWERFLOW_LINEAR_SOLVER_VALUES = (:umfpack, :umfpack_reuse)
const POWERFLOW_NEWTON_UPDATE_VALUES = (:rectangular, :polar)
# power_flow.apslf.precision, the values AnalyticLoadFlow 0.11 accepts
const APSLF_PRECISION_VALUES = (:float64, :double_double)
# power_flow.power_mode_lu (0.30.2): one source for the struct, the loader,
# the override validation and the solver keyword default
const POWER_MODE_LU_VALUES = (:auto, :klu, :umfpack)
const DEFAULT_POWER_MODE_LU = :auto

# Jacobian reuse (dishonest Newton) defaults (0.30.2), one source for the
# struct, the loader and the solver keyword defaults.
const DEFAULT_JACOBIAN_REUSE = false
const DEFAULT_JACOBIAN_REUSE_MIN_REDUCTION = 10.0
const DEFAULT_JACOBIAN_REUSE_MAX_STEPS = 3
# Fixed Jacobian pattern (1.2.3), one source for the struct, the loader,
# the override validation and the solver keyword defaults. Below about 3000
# buses the extra entries make the LU factor several percent larger, from
# about 6500 buses on the size stays within a percent; the threshold lies
# between the two.
const JACOBIAN_FIXED_PATTERN_VALUES = (:auto, :on, :off)
const DEFAULT_JACOBIAN_FIXED_PATTERN = :auto
const DEFAULT_JACOBIAN_FIXED_PATTERN_MIN_BUSES = 5000

# power_flow.jacobian_fixed_pattern: `auto`, `true` or `false` as Bool or
# string (also yes/no and on/off, the words as_bool reads) and the Symbols
# :auto, :on, :off to :auto, :on or :off; anything else throws.
function _jacobian_fixed_pattern_mode(x)::Symbol
  x isa Symbol && x in JACOBIAN_FIXED_PATTERN_VALUES && return x
  x isa Bool && return x ? :on : :off
  if x isa AbstractString
    word = lowercase(strip(x))
    word == "auto" && return :auto
    word == "true" && return :on
    word == "false" && return :off
  end
  throw(ArgumentError("power_flow.jacobian_fixed_pattern must be auto, true or false, got $(repr(x))"))
end

function _validate_jacobian_fixed_pattern_min_buses(x::Int)::Int
  x >= 1 || throw(ArgumentError("power_flow.jacobian_fixed_pattern_min_buses must be at least 1, got $(x)"))
  return x
end

# A reduction factor of 1 or less would reuse the factorization after a step
# that did not converge at all, the case the rule is there to exclude.
function _validate_jacobian_reuse_min_reduction(x::Float64)::Float64
  x > 1.0 || throw(ArgumentError("power_flow.jacobian_reuse_min_reduction must be greater than 1, got $(x)"))
  return x
end

function _validate_jacobian_reuse_max_steps(x::Int)::Int
  x >= 1 || throw(ArgumentError("power_flow.jacobian_reuse_max_steps must be at least 1, got $(x)"))
  return x
end
# The one source of the Q-limit and Newton-update defaults for the keyword
# entry points (runpf!, runpf_rectangular!, run_control!): their keyword
# defaults read these instead of carrying literals, so a library call
# without a configuration gets the template's values. Literals that had
# drifted from the template (start_iter 2 against 3, guard off against on,
# min_q_range 1e-4 against 0.02) had drifted apart before 0.30.0; the
# coverage test pins template, struct and loader fallback to each other.
const DEFAULT_QLIMIT_CONFIG = QLimitConfig()
const DEFAULT_NEWTON_UPDATE = PowerFlowConfig().newton_update
# (single definition further below, next to the other island constants; a
# duplicate Vector-typed definition used to live here)

# the values of state_estimation.observability.on_unobservable
const SE_ON_UNOBSERVABLE_VALUES = (:abort, :observable_islands, :scheduled)

"""
    ObservabilityConfig(; weak_flow_sigma_mw = 20.0, weak_vm_sigma_pu = 0.01, weak_check_after_estimation = true, on_unobservable = :abort, restore_sigma_rel = 0.30, restore_vm_sigma_nominal_pu = 0.05, placement_max_steps = 20)

State-estimation observability diagnostic configuration
(`state_estimation.observability`).

`weak_flow_sigma_mw` (MW, positive) and `weak_vm_sigma_pu` (pu, positive)
are the bounds of the weak class of [`evaluate_weak_observability`](@ref):
a branch whose active flow has a standard deviation above
`weak_flow_sigma_mw` in the covariance of the estimate, or a bus whose
voltage magnitude has one above `weak_vm_sigma_pu`, makes the set
`:weakly_observable`. The magnitude bound is twice the default sigma of a
Vm measurement.

`weak_check_after_estimation` (default `true`) lets [`runse!`](@ref)
determine the weak class at the estimated state after a converged run
with `update_net` (field `weakObservability` of the result) under
`on_unobservable = abort`. It only reports; `false` switches it off for
mass runs. Under `observable_islands` and `scheduled` runse! always
determines the class at the estimate and estimates again without the
affected buses while one is above the bounds.

`on_unobservable` decides what [`runse!`](@ref) does with a set that is not
observable (a null direction of the decoupled P-theta or Q-V model):
- `:abort` (default): the estimation runs as without this setting, with no
  observability check before it.
- `:observable_islands`: the network islands are refined by the observable
  islands of [`evaluate_global_observability`](@ref), and each observable
  island is estimated on its own with its own reference; see `runse!`.
- `:scheduled`: replacement values from the schedule close the deficit
  first ([`restore_observability`](@ref)), the rest is estimated like
  `:observable_islands`.

`restore_sigma_rel` (positive, default 0.30) is the sigma of a P or Q
replacement value as a share of its scheduled value; the floor is the
default sigma of a P or Q measurement (`measurementStdDevs`), so a
replacement value is never more accurate than a meter.
`restore_vm_sigma_nominal_pu` (pu, positive, default 0.05, half of a
+-10 % band) is the sigma of a U replacement value at the nominal voltage,
the last rule of the U order.

`placement_max_steps` (positive integer, default 20) is the default cap on
the steps of [`suggest_measurement_placement`](@ref).
"""
Base.@kwdef struct ObservabilityConfig
  weak_flow_sigma_mw::Float64 = 20.0
  weak_vm_sigma_pu::Float64 = 0.01
  weak_check_after_estimation::Bool = true
  on_unobservable::Symbol = :abort
  restore_sigma_rel::Float64 = 0.30
  restore_vm_sigma_nominal_pu::Float64 = 0.05
  placement_max_steps::Int = 20
  # the keyword constructor checks what the file loader checks
  function ObservabilityConfig(weak_flow_sigma_mw, weak_vm_sigma_pu, weak_check_after_estimation, on_unobservable, restore_sigma_rel, restore_vm_sigma_nominal_pu, placement_max_steps)
    for (k, v) in (("weak_flow_sigma_mw", weak_flow_sigma_mw), ("weak_vm_sigma_pu", weak_vm_sigma_pu), ("restore_sigma_rel", restore_sigma_rel), ("restore_vm_sigma_nominal_pu", restore_vm_sigma_nominal_pu), ("placement_max_steps", placement_max_steps))
      v > 0 || throw(ArgumentError("state_estimation.observability.$(k) must be positive; got $(v)."))
    end
    on_unobservable in SE_ON_UNOBSERVABLE_VALUES || throw(ArgumentError("state_estimation.observability.on_unobservable must be one of $(join(SE_ON_UNOBSERVABLE_VALUES, ", ")); got $(on_unobservable)."))
    return new(weak_flow_sigma_mw, weak_vm_sigma_pu, weak_check_after_estimation, on_unobservable, restore_sigma_rel, restore_vm_sigma_nominal_pu, placement_max_steps)
  end
end

"""
    BadDataConfig(; substitute_sigma_factor = 3.0)

Settings of the `state_estimation.bad_data` block.

`substitute_sigma_factor` (default 3.0, at least 1): a voltage measurement
outside 0.5 to 1.5 pu (0 kV and non-finite values included) on a bus the
switching state energizes is a gross error. Before the WLS it is replaced
by a pseudo measurement at the imported state of the bus (the `SvVoltage`
of a CGMES import, else 1.0 pu) whose sigma is the sigma of the row times
this factor (reason `range_check_substituted`).

Library callers set it for one call with
`with_state_estimation_config(bad_data = Sparlectra.BadDataConfig(substitute_sigma_factor = 5.0)) do ... end`.
"""
Base.@kwdef struct BadDataConfig
  # the substitute is a model value, not a reading: three times the sigma
  # of the meter keeps it from pulling the bus harder than the meter would
  # have, and leaves it well inside the WLS (default 3)
  substitute_sigma_factor::Float64 = 3.0
  # the keyword constructor checks what the file loader checks (until
  # 1.1.1 a factor below 1 passed here and gave the substitute a smaller
  # sigma than the meter)
  function BadDataConfig(substitute_sigma_factor)
    (isfinite(substitute_sigma_factor) && substitute_sigma_factor >= 1.0) || throw(ArgumentError("state_estimation.bad_data.substitute_sigma_factor must be a finite number >= 1; got $(substitute_sigma_factor)."))
    return new(substitute_sigma_factor)
  end
end

"""
    LastValueConfig(; enabled = false, max_age_min = 60.0, sigma_factor = 3.0)

Settings of the `state_estimation.last_value` block: the last valid value of
a measurement stands in for a missing or invalid one in a measurement table
with several timestamps (see [`importMeasurementTable`](@ref)).

`enabled` (default `false`) switches the fill-in on. `max_age_min` (minutes,
default 60, finite and positive): a value older than this at the timestamp
it would fill is not used, the gap stays. `sigma_factor` (default 3, finite,
at least 1): the sigma of the filled value is the sigma of the original
times this fixed factor, independent of the age. Both values are a proposal
without a standard behind them.

Library callers set it for one call with
`with_state_estimation_config(last_value = Sparlectra.LastValueConfig(enabled = true)) do ... end`.
"""
Base.@kwdef struct LastValueConfig
  enabled::Bool = false
  max_age_min::Float64 = 60.0
  sigma_factor::Float64 = 3.0
  # the keyword constructor checks what the file loader checks
  function LastValueConfig(enabled, max_age_min, sigma_factor)
    (isfinite(max_age_min) && max_age_min > 0) || throw(ArgumentError("state_estimation.last_value.max_age_min must be finite and positive; got $(max_age_min)."))
    (isfinite(sigma_factor) && sigma_factor >= 1.0) || throw(ArgumentError("state_estimation.last_value.sigma_factor must be a finite number >= 1; got $(sigma_factor)."))
    return new(enabled, max_age_min, sigma_factor)
  end
end

const SE_MULTI_AREA_MODE_VALUES = (:off, :two_level)

"""
    MultiAreaConfig(; mode = :off, partition = "bus_area", max_passes = 20, compare_integrated = true)

Settings of the `state_estimation.multi_area` block (multi-area state
estimation, see [`runse_multi_area!`](@ref)).

`mode` (`off` or `two_level`, default `off`): with `two_level` the SE
service runs the multi-area estimation after the normal one on the same
final rows and writes the area tables, which the Web UI shows; `runse!`
itself is unaffected.
`partition` (default `bus_area`): the areas stored with the buses, or the
path of an area list (one line per bus: bus name and area number, separated
by `;`, `,` or a tab; a header line and `#` comments are allowed).
`max_passes` (positive integer, default 20): the most passes before the run
stops unconverged. `compare_integrated` (default `true`): the result
carries the integrated estimate on the same rows and the difference per
state.
"""
Base.@kwdef struct MultiAreaConfig
  mode::Symbol = :off
  partition::String = "bus_area"
  max_passes::Int = 20
  compare_integrated::Bool = true
  # the keyword constructor checks what the file loader checks
  function MultiAreaConfig(mode, partition, max_passes, compare_integrated)
    mode in SE_MULTI_AREA_MODE_VALUES || throw(ArgumentError("state_estimation.multi_area.mode must be one of $(join(SE_MULTI_AREA_MODE_VALUES, ", ")); got $(mode)."))
    isempty(strip(partition)) && throw(ArgumentError("state_estimation.multi_area.partition must be bus_area or the path of an area list; got an empty value."))
    max_passes > 0 || throw(ArgumentError("state_estimation.multi_area.max_passes must be positive; got $(max_passes)."))
    return new(mode, String(partition), max_passes, compare_integrated)
  end
end

"""
    SEStartModeConfig(; rotate_behind_pst = false)

Settings of the `state_estimation.start_mode` block, the start value of the
estimator next to `state_estimation.flatstart`.

`rotate_behind_pst` (default `false`): on the flat start a bus that the
slack reaches only across phase-shifting transformers starts at the sum of
their shifts on a path with the fewest shifters, a bus that a path without
shifter reaches keeps the slack angle. The angles come from the same
function as the power flow flat start under
`power_flow.start_mode.rotate_behind_pst`. Off, every angle of the flat
start is 0. No effect on a start from the stored state.

Library callers set it for one call with
`with_state_estimation_config(start_mode = Sparlectra.SEStartModeConfig(rotate_behind_pst = true)) do ... end`.
"""
Base.@kwdef struct SEStartModeConfig
  rotate_behind_pst::Bool = false
end

"""
    TapEstimationConfig(; enabled = true, fallback = true, impedance_correction = :auto, exclude = String[], include_machine_transformers = false)

Settings of the transformer tap estimation, the
`state_estimation.tap_estimation` block of the configuration.

`enabled` (default `true`) switches the tap estimation on. With `false` no
regulator becomes a state, even one released with `setTapEstimation!`:
every changer keeps its transferred step, nothing is written back, and each
released changer is reported with `status = :not_estimated`,
`reason = :disabled`.

`fallback` (default `true`): when the run with tap estimation does not
converge (the estimation run, the fixation run, or non-finite values),
`runse!` solves once more without tap estimation on the same measurements
and start values, and that second run is the result
(`tapFixation.fallback_used`, every changer `reason = :fallback_not_converged`).
The SE service also falls back when the fixed estimate fits worse than its
staged pre-solve (acceptance rule `worse_fit`, `reason = :fallback_worse_fit`).
With `false` neither runs and the first run is returned as it is.

`impedance_correction` (`:auto` or `:off`, see
`STATE_ESTIMATION_TAP_IMPEDANCE_CORRECTION_VALUES`) acts on the analytic
correction only. A transformer with per-step data (tap table rows with r
and x, the reactance curve of a phase tap changer with `xMin`/`xMax`,
`TapStepImpedance` factors) always moves its impedance with the step by
these data, and the analytic correction is off for it under both values.
A typed model follows the power flow (`resolve_winding_taps`): its
`x_min`/`x_max` curve or x table follows the step under both values, and
the correction factor on r next to the curve applies under `:auto` only.
Without per-step data `:auto` applies the impedance correction of typed
models under `model.tap_changer_model = impedance_correction`, and `:off`
keeps the impedance of the start position. The rows of `tapEstimates` name
the source per transformer (`reactance_source`: `:table`, `:analytic`,
`:nominal`).

`exclude` (default empty) lists transformers that never become tap states,
by name or CGMES mRID. Such a changer keeps its transferred step and is
reported with `status = :not_estimated`, `reason = :excluded`; its step is
not calculated either. An entry that matches no transformer of the net gives
a warning naming it (`runse!`, `runse_diagnostics`, the SE service).

`include_machine_transformers` (default `false`): a machine (generator
step-up) transformer is not estimated. Its step is calculated after the
estimation from the AVR setpoint and the machine telemetry (the method of
`calcMachineTrafoTapFromSE`, run by `runse!` with `update_net = true`),
`status = :calculated`, `reason = :machine_transformer`; without a result it
stays `:not_estimated` with that reason. Without a Q measurement on every
bus of the machine node it stays `:not_estimated` with
`reason = :q_not_measured_in_group` and its transferred step; without a P
measurement the scheduled P is used (`note = :p_from_schedule`). `true` estimates machine
transformers like the others. Both keys act on released changers, also on
one released with `setTapEstimation!`, also in the run of the fallback; with
`enabled = false` every changer says `:disabled` and nothing is calculated.

Library callers set it for one call with
`with_state_estimation_config(tap_estimation = TapEstimationConfig(impedance_correction = :off)) do ... end`.
The keyword constructor does not validate; the configuration parser and the
override validation refuse other values with the key named.
"""
Base.@kwdef struct TapEstimationConfig
  enabled::Bool = true
  fallback::Bool = true
  impedance_correction::Symbol = :auto
  exclude::Vector{String} = String[]
  include_machine_transformers::Bool = false
end

"""
    SESigmaLevel(; vn_kv, p_mw = nothing, q_mvar = nothing, i_a = nothing, u_kv = nothing, rel_pct = 0.0)

One row of `state_estimation.sigma_by_voltage_level`: the measurement
standard deviations of one voltage level in physical units. `vn_kv` is the
nominal voltage of the level in kV (in a configuration file the key of the
row), matched against the bus nominal voltage (to 1e-6 kV). `p_mw` (MW, P flows and injections), `q_mvar` (MVAr,
Q flows, injections and shunt bays), `i_a` (A, current magnitudes) and
`u_kv` (kV, voltage magnitudes) are the absolute sigmas; `nothing` leaves
that measurement type on the global default. `rel_pct` (percent of the
measured value, default 0) raises a set column to
`max(absolute, rel_pct / 100 * |value|)`.

The keyword constructor validates like the configuration parser: `vn_kv`
and every set sigma finite and positive, at least one absolute sigma set,
`rel_pct` finite and not negative; a violation is an `ArgumentError`. The State-Estimation
Configuration page of the manual describes the table.
"""
struct SESigmaLevel
  vn_kv::Float64
  p_mw::Union{Nothing,Float64}
  q_mvar::Union{Nothing,Float64}
  i_a::Union{Nothing,Float64}
  u_kv::Union{Nothing,Float64}
  rel_pct::Float64
end

SESigmaLevel(; vn_kv, p_mw = nothing, q_mvar = nothing, i_a = nothing, u_kv = nothing, rel_pct = 0.0) = _parse_sigma_level_row("row", _sigma_level_vn("row", vn_kv), Dict{String,Any}("p_mw" => p_mw, "q_mvar" => q_mvar, "i_a" => i_a, "u_kv" => u_kv, "rel_pct" => rel_pct))

"""
    ZERO_INJECTION_SIGMA

Default sigma of a zero-injection pseudo-measurement in MVA (MW for the
active, Mvar for the reactive row), the unit of the injection rows.

A passive bus injects nothing, so the row is a CONSTRAINT rather than a
reading, and the sigma only says how hard it is enforced. The former 1e-6
means a weight of 1e12, and on a large network that is not "tight", it is
crushing: on a 25000-bus case with 27268 such rows the estimation did not
converge in 30 iterations, reported an objective of 3.8e15 per degree of
freedom and losses 2069 percent above the reference. The same set with 1e-3
converges in 7 iterations to J/dof 4.97 and losses within 0.02 percent.

1e-3 still binds the bus far tighter than any real transducer (the tightest
real rows in that set carry 0.01), while leaving the normal equations
solvable.

It is the default of `state_estimation.zero_injection_sigma_mva`, the sigma
the code that adds zero-injection rows reads. Change the default here.
"""
const ZERO_INJECTION_SIGMA = 1.0e-3

"""
    StateEstimationConfig

Typed state-estimation configuration for future SE runners and diagnostics.

`imag_activation_iteration` is the first WLS iteration in which branch
current-magnitude measurements (`ImagMeas`) enter the update step; earlier
iterations run without them (flat-start protection).
`report_residual_correlation` enables the residual-correlation (K-matrix)
columns in the bad-data diagnostics report.

No `sparse` field: sparse matrices are mandatory since 0.9.x, and a field
that can never be anything but true is not a setting. The old key is still
refused by name in the parser, so a stored configuration carrying it says
what happened instead of failing with "unknown key".
"""
Base.@kwdef struct StateEstimationConfig
  enabled::Bool = true
  method::Symbol = :wls
  # tol at the finite-difference noise floor, not below it. The estimator
  # builds its Jacobian by forward differences with step `jac_eps`, so the
  # fixed point is only located to about that accuracy; a tighter tolerance
  # is unreachable and the run clamps it with a log line. The former 1.0e-8
  # therefore only LOOKED tighter than the 1.0e-6 it actually got.
  tol::Float64 = 1.0e-6
  # One cap, everywhere. The service used 30 and the Web UI form 50 while
  # this said 20, so the same run reached three different limits depending
  # on the entry point.
  #
  # The value is 50, the largest of the three, and NOT 30: a CGMES run with
  # released taps needs between 36 and 40 iterations in its first solve and
  # failed at 30 (a Web UI run). The earlier
  # reasoning here, "a run that has not converged by 30 does not converge at
  # 50 either", was measured on sets without released taps and is wrong in
  # general. What the run reports afterwards is the iteration count of the
  # LAST solve (3 in that case), so the first solve's cost is invisible in
  # the result, which is what made 30 look sufficient.
  max_iter::Int = 50
  flatstart::Bool = true
  # start ladder: a WLS from the flat start that does not converge is solved
  # once more from the voltages stored in the net (the case state of the
  # import), when the net has such a state. Measured on case6495rte with a
  # generated set: 50 iterations from the flat start without convergence,
  # 3 iterations from the case voltages.
  start_ladder::Bool = true
  # start_mode.rotate_behind_pst: the flat start turned behind phase
  # shifters like the power flow flat start (SEStartModeConfig)
  start_mode::SEStartModeConfig = SEStartModeConfig()
  jac_eps::Float64 = 1.0e-6
  update_net::Bool = true
  pmu_ref_offset::Symbol = :auto
  imag_activation_iteration::Int = 2
  report_residual_correlation::Bool = true
  update_shunts::Bool = true
  # tap write-back: estimation must never silently overwrite model
  # data; the FIXED mechanical positions reach the branch fields only on
  # explicit request and only from a converged, fixed run
  update_taps::Bool = false
  # read measurement tables (CSV keyed by mRID or name, one set per timestamp) in the
  # SE service; on by default since 0.50.0 (the table is the measurement
  # format the generator writes and the shipped sets use), a table given
  # while off is refused with this key named
  measurement_table::Bool = true
  # zero-injection rows (ZI) at passive buses without an injection
  # measurement: :on adds them in every SE path (measurement generator,
  # measurement CSV, case file, measurement table) as weighted rows,
  # :constraint adds the same rows and solves every ZI row as an equality
  # constraint (Lagrange), :off adds none
  zero_injection::Symbol = :on
  # sigma of one zero-injection row under zero_injection = on, in MVA (MW,
  # Mvar), the unit of the injection rows. Default ZERO_INJECTION_SIGMA, the
  # value every ZI row carried before the key existed. Read where ZI rows
  # are made: addZeroInjectionMeasurements!, applyMeasurementSet!, the
  # measurement generator (as its floor) and the sigma floor of a
  # measurement table.
  zero_injection_sigma_mva::Float64 = ZERO_INJECTION_SIGMA
  # measurement sigmas per voltage level in physical units, keyed by the
  # nominal voltage in the file (rows sorted by vn_kv, highest first); empty: every row without its own sigma takes the
  # global default, as before the key existed
  sigma_by_voltage_level::Vector{SESigmaLevel} = SESigmaLevel[]
  robust::Bool = false
  robust_start_iteration::Int = 3
  # bad-data thresholds (0.10.0, GUI-exposed). Two decisions, and
  # both read the SAME quantity, the normalized
  # residual rn = r_i/sqrt(Omega_ii):
  #   k_eliminate  from here a row is REMOVED from the estimate
  #   k_suppress   from here a row is DOWN-WEIGHTED (:replacement mode)
  # robust_mode selects the solve-weight family: :off plain WLS, :staged the
  # two-stage tangential/constant R modification with configurable knees
  # robust_k1/robust_k2 (3/6 reproduces the historical `robust = true`
  # bitwise; those knees deliberately keep their classic |r|/sigma scale),
  # :replacement pins rows past k_suppress to the fixed suppression_sigma
  # (in the measurement's unit) during the solve. Statistics and reports
  # always use the original sigma; virtual rows (sigma <= 1e-6) stay exempt.
  # The Bool `robust` remains a legacy alias for :staged and applies only
  # while robust_mode is :off.
  #
  # k_suppress = 4.0 is calibrated, not chosen: measured over four networks
  # (sp_case14, sp_case60, sp_case188 and case118) with gross errors seeded
  # at 5, 10 and 20 sigma. At 3.0 the false suppressions start, up to 21
  # healthy rows on the largest of them; from 5.0 upward the weak 5 sigma
  # errors are missed. 4.0 is the only value that catches the weak errors
  # without suppressing healthy rows on any of the four. The former 6.0 was a threshold on the RAW ratio |r|/sigma and
  # corresponds to rn 6 to 11 depending on redundancy, which is why the
  # suppression was weakest exactly at nearly critical rows.
  k_eliminate::Float64 = 3.0
  robust_mode::Symbol = :off
  robust_k1::Float64 = 3.0
  robust_k2::Float64 = 6.0
  k_suppress::Float64 = 4.0
  suppression_sigma::Float64 = 2000.0
  # budget of the sequential elimination: how many rows one diagnostics run
  # may remove at most. Not a threshold but a stop condition, so it is an
  # Int and 0 disables the elimination entirely. One row per round, so this
  # is also the round limit of the elimination loop: at most 5 rounds
  # (since the range check of the voltage measurements; the default was 3
  # before). A set that needs more removals to become plausible is usually a
  # model or topology problem, not bad telemetry.
  max_eliminations::Int = 5
  rank_tol_factor::Float64 = 10.0
  takahashi_min_states::Int = 200
  # sparse LU of the WLS normal equations when the gain matrix is not
  # exactly symmetric (an exactly symmetric one goes to CHOLMOD on either
  # setting): :umfpack, or :klu through the KLU package extension
  # (`using KLU`); :klu without the extension falls back to UMFPACK with one
  # warning. UMFPACK is the default even with KLU loaded, so a session that
  # loads KLU for power mode does not silently change the estimator's
  # arithmetic.
  linear_solver::Symbol = :umfpack
  # build the WLS gain matrix G = H'WH exactly symmetric (upper triangle
  # mirrored) so it always takes the Cholesky route; the plain product is
  # symmetric only up to rounding and then goes to LU. Off by default: the
  # estimates move at the 1e-10 pu level against the plain product.
  symmetric_gain::Bool = false
  # critical-measurement classification (issue #394): :omega reads the
  # diagonal of the residual covariance from one selected-inverse pass,
  # :rank runs the former per-row rank tests (budgeted) as a cross-check
  criticality_method::Symbol = :omega
  # observability rank (issue #399): :decomposition is the SVD or sparse QR
  # of the Jacobian, :pivots reads the rank from the LDLt of the gain matrix
  # and falls back to the decomposition on a singular gain matrix
  rank_method::Symbol = :decomposition
  # IaMeas activity gate fallback: threshold is 3 * sigma of the paired
  # ImagMeas at the same end, or 3 * this floor (ampere) when no magnitude
  # measurement is paired (a current angle is meaningless near zero current)
  ia_current_floor_A::Float64 = 10.0
  # Ia gate cycle guard: inside one solve a gated row returns
  # only above 1.2 times its threshold, and from this iteration on the gate
  # set is kept; 0 switches both off
  ia_gate_freeze_iteration::Int = 8
  # topology validation (all three stages ADVISORY: findings and
  # warnings only, never a status/measurement/model mutation). The k values
  # are sigma multiples of the respective plausibility checks; open
  # (out-of-service) elements are exempt from the plausibility checks, only
  # the status-contradiction check looks at them.
  topology_precheck::Bool = true
  topology_open_flow_k::Float64 = 4.0
  topology_dead_flow_k::Float64 = 4.0
  topology_voltage_k::Float64 = 4.0
  topology_kcl_k::Float64 = 4.0
  topology_cluster_min::Int = 3
  observability::ObservabilityConfig = ObservabilityConfig()
  tap_estimation::TapEstimationConfig = TapEstimationConfig()
  bad_data::BadDataConfig = BadDataConfig()
  last_value::LastValueConfig = LastValueConfig()
  multi_area::MultiAreaConfig = MultiAreaConfig()
end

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
end

"""
    ShortCircuitConfig

Options of the `short_circuit` configuration block, the IEC 60909 balanced
short-circuit evaluation (`runShortCircuit!`).

# Fields
- `c_factor::Float64`: scalar override for the IEC 60909-0 voltage factor
  `c`. `0.0` (default) selects the hardcoded Table-1 values by nominal
  voltage level and case (`c_max`/`c_min`); a positive value replaces the
  table for every bus, intended for expert/verification runs where a worked
  example prescribes the factor. A configurable per-voltage-level table is
  not configurable.
- `converter_current_factor::Float64`: fault current of a converter-connected
  unit (`PowerElectronicsConnection` without `maxIFault`, synchronous
  machine on a wind or solar unit), as a multiple of its rated current
  `ratedS/(sqrt(3)*ratedU)`. `0.0` (default) is off: such a unit feeds
  nothing and its island is flagged as a lower bound. A positive value
  makes it a current source of that size, flagged as a substitute; a
  stated `maxIFault` always wins. The value is a manufacturer figure to be
  set per case; about 1.0 to 1.5 is the usual range, as orientation only.
"""
Base.@kwdef struct ShortCircuitConfig
  c_factor::Float64 = 0.0
  converter_current_factor::Float64 = 0.0
  # all-bus Thevenin sweep strategy: :auto picks the Takahashi selected
  # inverse for islands with at least takahashi_min_buses buses (measured
  # 34x to 264x over per-bus solves, machine-precision identical, automatic
  # per-island fallback where inapplicable) and plain solves below;
  # :solves and :takahashi force one method for every island
  sweep_method::Symbol = :auto
  takahashi_min_buses::Int = 50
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
end

"""
    ModelConfig

Typed model-construction configuration, the `model:` block: how any imported
case becomes a network, independent of its format (the keys lived in `matpower_import` and `transformer` before,
version-0 files are rewritten through the alias table).

`bus_shunt_model` selects how bus shunts enter the admittance model.

`tap_changer_model` selects how transformer tap changers act on the
equivalent circuit:
- `:ideal`: tap steps only change the complex winding ratio; the series
  impedance keeps its neutral-position value (no impedance feedback;
  previous Sparlectra behavior).
- `:impedance_correction`: tap steps additionally re-refer the transformer
  series impedance through the tapped winding (R and X scaled with
  `|1 + f·e^(jφ)|²`, implemented centrally in `src/equicircuit.jl`).
The option applies to all transformers of an imported case and is read by
every importer.

`auto_profile` (`:off`, `:recommend`, `:apply`) drives the read-only import
analysis with convention recommendations; `auto_profile_log` writes its
artifact. `auto_profile_max_fit_pu` (default 0.1) is the largest power
mismatch (pu, worst bus) at which the stored VM/VA columns still count as a
solved state: when the best of the eight convention readings scores above
it, the scan recommends no convention change, because a state that fits no
reading says nothing about the file's convention.
`preallocate_network`/`preallocate_min_buses` control container
preallocation for large cases.

`nominal_frequency_hz` (default 50.0, positive) is the system frequency of
the network. An import sets `net.nominal_frequency_hz` from it when the case
states no frequency (an SCF `meta.f_nom` wins); a new `Net` starts with it.
The field turns a line capacitance into a susceptance (`addACLinePerKm!`,
SCF/PGM `c1`); the MATPOWER conversion to SCF writes it as `f_nom`.
"""
Base.@kwdef struct ModelConfig
  bus_shunt_model::Symbol = :admittance
  tap_changer_model::Symbol = :ideal
  auto_profile::Symbol = :off
  auto_profile_log::Bool = true
  auto_profile_max_fit_pu::Float64 = 0.1
  preallocate_network::Symbol = :auto
  preallocate_min_buses::Int = 500
  nominal_frequency_hz::Float64 = 50.0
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
    PerformanceConfig

Typed performance and diagnostic-volume configuration.
"""
Base.@kwdef struct PerformanceConfig
  enabled::Bool = false
  level::Symbol = :summary
  print_to_console::Bool = true
  write_to_logfile::Bool = true
  show_allocations::Bool = false
  show_iteration_table::Bool = false
  compact_logging::Bool = true
  representative_warmup_runs::Int = 0
  compare_cold_warm::Bool = false
  skip_reference_comparison::Bool = false
  skip_expensive_diagnostics::Bool = true
  skip_branch_neighborhood_report::Bool = true
  max_diagnostic_rows::Int = 25
end

"""
The `benchmark` configuration section: repeated-run measurement of a case
(`enabled`, `samples`, `seconds`).
"""
Base.@kwdef struct BenchmarkConfig
  # off by default: the benchmark mode needs BenchmarkTools, a weak
  # dependency that an installation of Sparlectra does not bring
  enabled::Bool = false
  methods::Vector{Symbol} = [:rectangular]
  seconds::Float64 = 2.0
  samples::Int = 30
  show_once::Bool = false
  show_once_output::Symbol = :classic
  show_once_max_nodes::Int = 0
end

"""
    ParallelRuntimeConfig

Typed configuration of the in-process parallel execution of independent
work items (island solves, short-circuit sweeps, contingency batches).
`enabled = false` forces every parallel site onto the serial path (the
serial functions themselves, not copies). `max_tasks = "auto"` resolves to
`Threads.nthreads()`; an integer string caps the task count (applied via
chunking, so it caps `Threads.@threads` sites too). Work lists shorter than
`min_work_items` run serially to avoid task overhead on tiny cases.
`executor` picks how the batches of the scenario engine and the injection
batch run: `"threads"` (Julia threads of this process), `"processes"` (the
worker processes of the batch pool, one Julia thread each) or `"auto"` (the
rule of [Parallel Execution](@ref parallel_execution_processes)).
`max_processes = "auto"` resolves to `Sys.CPU_THREADS`, fewer when the free
memory holds fewer workers of the size of the network; an integer string
caps the number of worker processes.
"""
Base.@kwdef struct ParallelRuntimeConfig
  enabled::Bool = true
  max_tasks::String = "auto"
  min_work_items::Int = 4
  executor::String = "auto"
  max_processes::String = "auto"
end

"""
    GcPauseConfig

Typed configuration of the GC pause of a run (`runtime.gc_pause`): with
`enabled` the garbage collector is off while a power flow or a batch runs
and on again when the last run of the process ends. `max_resident_gb` is
the limit of the memory guard: `"auto"` is half of the physical memory, a
number the limit in GB, `"0"` no guard. Above the limit the guard collects
once and the pause goes on.
"""
Base.@kwdef struct GcPauseConfig
  enabled::Bool = true
  max_resident_gb::String = "auto"
end

"""
    parallel_max_tasks(cfg::ParallelRuntimeConfig) -> Int

Resolve the configured `runtime.parallel.max_tasks` to a concrete task
count: `"auto"` yields `Threads.nthreads()`, an integer string yields that
number (validation guarantees it is positive).
"""
function parallel_max_tasks(cfg::ParallelRuntimeConfig)::Int
  value = lowercase(strip(cfg.max_tasks))
  value == "auto" && return Threads.nthreads()
  return parse(Int, value)
end

"""
    RuntimeConfig

Typed runtime/threading configuration for example and benchmark entry points.
"""
Base.@kwdef struct RuntimeConfig
  julia_threads::String = "keep"
  blas_threads::String = "keep"
  print_thread_config::Bool = true
  # the configured case selection (runtime.case / runtime.cases); lived in
  # matpower_import before the version-1 layout, aliased for old files
  case::String = ""
  cases::Vector{String} = String[]
  casefile::String = ""
  case_name::String = ""
  case_source::String = ""
  configured_default_casefile::String = ""
  parallel::ParallelRuntimeConfig = ParallelRuntimeConfig()
  gc_pause::GcPauseConfig = GcPauseConfig()
end

# Console/logfile output options are owned by `output.*` alone. The
# `diagnostics` block used to carry duplicates of six of them; none of those
# was ever read (every consumer resolves `config.output.*`), so setting them
# silently did nothing. They are deprecated: the parser warns and ignores
# them (see `DiagnosticsConfig(raw)`).
"""
    DiagnosticsConfig

The `diagnostics` configuration section (deprecated keys live on in
`output`); retained so old files keep loading.
"""
Base.@kwdef struct DiagnosticsConfig
  log_effective_config::Bool = false
end

"""
    OutputConfig

Typed output and logfile-format configuration. Console and logfile result
streams are intentionally independent so example runners can disable classic
logfile tables without suppressing compact console progress.
"""
Base.@kwdef struct OutputConfig
  console_summary::Bool = true
  # Mirror the captured run output (everything that goes into run.log) live
  # to the real console while an API/service run executes. The archive stays
  # identical; default off keeps API runs quiet like before.
  console_live::Bool = false
  console_auto_profile::Symbol = :compact
  console_diagnostics::Symbol = :compact
  console_q_limit_events::Symbol = :summary
  console_max_rows::Int = 100
  logfile_results::Symbol = :off
  result_table_max_rows::Int = 200
  result_table_large_case_threshold_buses::Int = 1000
  result_table_large_case_mode::Symbol = :summary
  detailed_result_csv_write_mode::Symbol = :auto
  detailed_result_csv_exporter::Symbol = :auto
  detailed_result_csv_direct_threshold_buses::Int = 10_000
  detailed_result_csv_buffer_initial_bytes::Int = 8 * 1024 * 1024
  detailed_result_csv_buffer_max_bytes::Int = 64 * 1024 * 1024
  detailed_result_csv_streaming_threshold_rows::Int = 100_000
  # Single format for every CSV artifact a run writes (bus_voltages_complex,
  # branch_flows, bus_powers, q_limit_*, SE exports, contingency/scenario
  # tables, short-circuit, island diagnostics). Previously the format only
  # reached the two detailed-result CSVs via the request-only
  # `detailed_result_csv_format`/`detailed_result_csv_semicolon` parameters;
  # those are still accepted as a per-request override (deprecated alias,
  # issue #376) and, when given, win over this config value for the whole
  # run so existing API/Web UI callers keep working unchanged. `auto` (the
  # default since 0.32.0) follows the regional settings of the machine at
  # write time, see `system_csv_format`.
  csv_format::Symbol = :auto
  logfile_diagnostics::Symbol = :compact
  logfile_performance::Symbol = :compact
  logfile_warnings::Symbol = :table
  # one info line per process when running without a sysimage or compiled
  # executable (first run pays JIT warm-up); false silences it
  startup_latency_hint::Bool = true
  # significant digits of the floats the case exports write (SCF, CGMES,
  # measurement tables); 0 keeps the shortest round-trip form
  export_significant_digits::Int = 0
end

# Significant digits of the floats the case writers print: SCF JSON,
# measurement CSV v1, measurement table, CGMES RDF/XML. 0 (default) prints
# the shortest round-trip form, so an export reads back bit for bit.
# Set for a block with with_export_significant_digits; the service sets it
# from output.export_significant_digits around its exports.
const _EXPORT_SIGNIFICANT_DIGITS = Base.ScopedValues.ScopedValue(0)

# Below this magnitude a rounded export writes 0: what lies there in a solved
# case is the residual of the solver (zero-injection flows of 1e-13 MW), and
# its sign and digits change from machine to machine.
const _EXPORT_ZERO_BELOW = 1.0e-9

# the float a case writer prints under the current setting
function _export_float(x::Real)::Float64
  d = _EXPORT_SIGNIFICANT_DIGITS[]
  v = Float64(x)
  d == 0 && return v
  return abs(v) < _EXPORT_ZERO_BELOW ? 0.0 : round(v; sigdigits = d)
end

function _validate_export_significant_digits(d::Int)::Int
  (d == 0 || 1 <= d <= 17) || throw(ArgumentError("output.export_significant_digits must be 0 (full precision) or between 1 and 17; got $(d)."))
  return d
end

"""
    with_export_significant_digits(f, digits::Integer)

Run `f()` with the case writers (`exportSCF`, `writeCGMESFiles`,
`writeMeasurementTable`, `writeMeasurementsCSV`) printing every float
rounded to `digits` significant digits, and a value below `1e-9` in
magnitude as `0` (solver residuals). `0` prints the shortest round-trip
form (the default outside such a block). Rounded files do not read back
bit for bit, but the same values give the same bytes on every machine:
the last digits a solver leaves depend on the CPU and the linear-algebra
library. The setting is scoped to `f` and its tasks. Throws an
`ArgumentError` for a value other than 0 or 1 to 17. Configuration key:
`output.export_significant_digits`.
"""
function with_export_significant_digits(f, digits::Integer)
  d = _validate_export_significant_digits(Int(digits))
  return Base.ScopedValues.with(f, _EXPORT_SIGNIFICANT_DIGITS => d)
end

"""
    WebUIConfig

Web UI presentation preferences that are not part of the solver/API contract.
"""
Base.@kwdef struct WebUIConfig
  show_case_settings_notice::Bool = true
  # How far the operation log reaches back. Every Web UI start drops entries
  # older than this; 0 keeps only the current session. The environment
  # variable SPARLECTRA_WEBUI_OPERATION_LOG_RETENTION_DAYS still wins, for
  # headless runs that never read this file.
  operation_log_retention_days::Int = 10
  # Base URL of the published documentation the help icons open (the Web UI
  # carries no documentation of its own). Override for a local docs build,
  # the dev site or a pinned version folder. A link only, never fetched.
  docs_base_url::String = "https://welthulk.github.io/Sparlectra.jl/"
  # Size (pixels) of the app window the Web UI opens, and its position once
  # Stop Web UI has saved one (nothing = the browser places the window).
  # Stop Web UI writes the current size and position here unless the window
  # is minimized; Ctrl+C and close(server) write nothing.
  window_width::Int = 1500
  window_height::Int = 950
  window_x::Union{Nothing,Int} = nothing
  window_y::Union{Nothing,Int} = nothing
  # Remote mode (start with --remote or start_sparlectra_webui(remote = true)).
  # ssh: the server stays on 127.0.0.1 and the user connects through an SSH
  # tunnel. Without a token every user with a login on the host and every
  # local process can open 127.0.0.1:<port>; remote_ssh_require_token = true
  # asks for the access token in this mode too. direct: the server binds
  # remote_bind_address and asks for the access token; the traffic is plain
  # HTTP. An empty token makes the server generate one at every start.
  remote_mode::Symbol = :ssh
  remote_bind_address::String = "0.0.0.0"
  remote_port::Int = 8080
  remote_access_token::String = ""
  remote_ssh_require_token::Bool = false
end

const WEBUI_REMOTE_MODES = [:ssh, :direct]

# A configured access token goes into a URL and a cookie, so it is limited to
# characters both carry unescaped; 16 characters is the floor for a secret
# that guards a server on the network. The YAML reader types an unquoted
# scalar: a token of digits comes back as a number (leading zeros lost), so
# anything but text is refused with the hint to quote it.
function _validate_webui_access_token(token)::String
  token === nothing && return ""
  token isa AbstractString || throw(ArgumentError("webui.remote_access_token must be text, the configuration gives a value of type $(typeof(token)) (the value is not shown, it is a secret). Write the token in quotes, for example remote_access_token: \"0123456789abcdef\": unquoted digits are read as a number."))
  isempty(token) && return ""
  occursin(r"^[A-Za-z0-9._~-]{16,}$", token) || throw(ArgumentError("webui.remote_access_token must be empty (generated at start) or at least 16 characters of A-Z, a-z, 0-9, '.', '_', '~', '-'."))
  return String(token)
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

"""
    QstsSeriesConfig

Series check of CGMES snapshot deliveries (`qsts.series.*`,
[`checkCGMESSeries`](@ref)): consecutive snapshots of one model belong to
one series while their structure agrees.

# Fields
- `min_structural_overlap::Float64`: share of common mRIDs over the union
  of the structural classes (lines, transformers and their ends, busbar
  sections, breakers, disconnectors, connectivity nodes); below it a new
  series starts (default `0.95`).
- `max_injection_churn::Union{Nothing,Float64}`: churn (1 minus the share of
  common injection mRIDs) above which a pair is flagged in the report; it
  never splits a series (default `nothing`, no limit).
- `max_gap::Union{Nothing,Float64}`: largest time step between two
  snapshots in minutes; a larger step starts a new series (default
  `nothing`, no limit).
"""
Base.@kwdef struct QstsSeriesConfig
  min_structural_overlap::Float64 = 0.95
  max_injection_churn::Union{Nothing,Float64} = nothing
  max_gap::Union{Nothing,Float64} = nothing
end

"""
    QstsConfig

Quasi-static time series (`qsts.*`).

# Fields
- `mode::Symbol`: run mode of a QSTS run, `:off` (default, a run is
  refused), `:snapshots` (every step solved on its own from the solution
  of the base step) or `:sequential` (the steps in order, the controller
  state carried from step to step).
- `base_step::Int`: the step of a CGMES snapshot series whose snapshot is
  the base case, counted from 1 (default `1`, the first snapshot);
  `buildCGMESSeriesUnion` takes it unless its `base_step` keyword is given.
- `snapshot_controls::Bool`: run the outer-loop controllers of the `control`
  section in the base case and in every step of a snapshot run (default
  `false`: taps and shunt banks stay at the values of each snapshot).
- `sequential_start::Symbol`: start voltages of a step in a sequential
  run, `:previous` (default, the solution of the last solved step) or
  `:snapshot` (the solution of the same step in a snapshot run without
  controllers).
- `resync_every::Int`: in a sequential run, every n-th step (steps 1,
  n + 1, 2n + 1, ...) puts the taps and banks back on the values of the
  series instead of the carried ones; `0` (default) resyncs step 1 only.
- `dead_time_steps::Int`: steps a controller stays locked after a counted
  move in a sequential run (default `0`, no dead time).
- `hunting_window::Int`: three net moves of one controller with
  alternating sign within this many steps count as one hunting pattern
  (default `3`, at least 3).
- `vm_min_pu::Float64`, `vm_max_pu::Float64`: voltage band of the
  violation metrics of a sequential run (defaults `0.9`, `1.1`).
- `loading_max_pct::Float64`: branch loading above which a sequential run
  counts an overload (default `100.0`).
- `series::QstsSeriesConfig`: the series check, a
  [`QstsSeriesConfig`](@ref).
"""
Base.@kwdef struct QstsConfig
  mode::Symbol = :off
  base_step::Int = 1
  snapshot_controls::Bool = false
  sequential_start::Symbol = :previous
  resync_every::Int = 0
  dead_time_steps::Int = 0
  hunting_window::Int = 3
  vm_min_pu::Float64 = 0.9
  vm_max_pu::Float64 = 1.1
  loading_max_pct::Float64 = 100.0
  series::QstsSeriesConfig = QstsSeriesConfig()
end

const QSTS_MODE_VALUES = (:off, :snapshots, :sequential)
const QSTS_SEQUENTIAL_START_VALUES = (:previous, :snapshot)

"""
    SparlectraConfig

Central typed configuration assembled once at application or example boundaries.
Module-specific sections own their parsing and validation through constructors
such as `PowerFlowConfig(raw)` and `MatpowerImportConfig(raw)`.
"""
Base.@kwdef struct SparlectraConfig
  powerflow::PowerFlowConfig = PowerFlowConfig()
  state_estimation::StateEstimationConfig = StateEstimationConfig()
  matpower::MatpowerImportConfig = MatpowerImportConfig()
  cgmes::CGMESImportConfig = CGMESImportConfig()
  powsybl::PowsyblImportConfig = PowsyblImportConfig()
  shortcircuit::ShortCircuitConfig = ShortCircuitConfig()
  matpower_export::MatpowerExportConfig = MatpowerExportConfig()
  model::ModelConfig = ModelConfig()
  performance::PerformanceConfig = PerformanceConfig()
  benchmark::BenchmarkConfig = BenchmarkConfig()
  contingency::ContingencyConfig = ContingencyConfig()
  qsts::QstsConfig = QstsConfig()
  runtime::RuntimeConfig = RuntimeConfig()
  diagnostics::DiagnosticsConfig = DiagnosticsConfig()
  output::OutputConfig = OutputConfig()
  control::ControlConfig = ControlConfig()
  webui::WebUIConfig = WebUIConfig()
  # dotted keys the USER set explicitly (user YAML file, cli_overrides, or
  # API overrides), filled by load_sparlectra_config. The auto power-flow
  # mode only fills keys NOT in this set: explicit user choices always win.
  # Empty for configs built directly from keywords (conservative: auto may
  # then fill everything).
  user_set_keys::Set{String} = Set{String}()
end

const _SPARLECTRA_CONFIG_CACHE = Ref{Union{Nothing,NamedTuple}}(nothing)
const ACTIVE_SPARLECTRA_CONFIG = Ref{SparlectraConfig}(SparlectraConfig())
const DEFAULT_SPARLECTRA_CONFIG_PATH = normpath(joinpath(@__DIR__, "configuration.yaml.example"))
const USER_SPARLECTRA_CONFIG_PATH = normpath(joinpath(@__DIR__, "..", "..", "examples", "configuration.yaml"))

const SUPPORTED_POWERFLOW_METHOD = :rectangular
const POWERFLOW_MODE_VALUES = (:manual, :auto)
const SHORT_CIRCUIT_SWEEP_METHOD_VALUES = (:auto, :solves, :takahashi)
const POWERFLOW_START_ANGLE_MODE_VALUES = (:classic, :dc, :bus_va_blend, :matpower_va)
const POWERFLOW_START_VOLTAGE_MODE_VALUES = (:classic, :pv_gen_vg, :pv_bus_vm, :all_bus_vm, :profile_blend)
const POWERFLOW_START_PROFILE_SOURCE_VALUES = (:flat, :dc, :bus_metadata, :historical_profile, :matpower_reference, :state_estimation, :se_snapshot, :scada_snapshot)
# CGMES-only start-value selection: :flat = synthetic flat start (the solver
# earns the solution itself), :sv = start from the delivery's imported
# SvVoltage state. Wins over power_flow(.start_mode).flatstart on CGMES runs.
const CGMES_START_VALUES_VALUES = (:auto, :flat, :sv)
# placeholder-guard behavior: warn_skip keeps completeness-set filler values
# out of the solve with a warning; strict aborts the import instead, for
# deliveries where silently dropping data is not acceptable
const CGMES_PLACEHOLDER_GUARDS_VALUES = (:warn_skip, :strict)
const CGMES_HVDC_MODE_VALUES = (:injections, :paired_control)
const CGMES_AREA_SOURCE_VALUES = (:model_authority, :sub_geographical_region, :geographical_region, :none)
const POWSYBL_HVDC_MODE_VALUES = (:fixed_injection, :paired_control)
const POWSYBL_REMOTE_REGULATION_VALUES = (:hold_local, :pq, :remote)
const TRUST_REGION_STEP_MODE_VALUES = (:scaled, :dogleg)
const QLIMIT_START_MODE_VALUES = (:iteration, :auto, :iteration_or_auto)
const QLIMIT_ENFORCEMENT_MODE_VALUES = (:active_set, :classic_simultaneous, :classic_one_at_a_time)
const QLIMIT_GUARD_ZERO_RANGE_MODE_VALUES = (:lock_pq,)
const QLIMIT_GUARD_NARROW_RANGE_MODE_VALUES = (:prefer_pq, :lock_pq)
const QLIMIT_GUARD_VIOLATION_MODE_VALUES = (:delayed_switch, :lock_pq)
const POWERFLOW_ISLAND_MODE_VALUES = (:solve_independent, :solve_parallel)


function _validate_islands_parallel_min_buses(x::Int)::Int
  x >= 1 || throw(ArgumentError("power_flow.islands.parallel_min_buses must be at least 1, got $(x)"))
  return x
end
const POWERFLOW_ISLAND_REFERENCE_POLICY_VALUES = (:matpower_like,)
const RECTANGULAR_PREALLOCATE_WORKSPACE_VALUES = (:off, :on, :auto)
const STATE_ESTIMATION_METHOD_VALUES = (:wls,)
const STATE_ESTIMATION_ROBUST_MODE_VALUES = (:off, :staged, :replacement)
const STATE_ESTIMATION_ZERO_INJECTION_VALUES = (:on, :off, :constraint)
const STATE_ESTIMATION_PMU_REF_OFFSET_VALUES = (:auto, :off)
const STATE_ESTIMATION_LINEAR_SOLVER_VALUES = (:umfpack, :klu)
# no :on, see TapEstimationConfig
const STATE_ESTIMATION_TAP_IMPEDANCE_CORRECTION_VALUES = [:auto, :off]
const MATPOWER_PV_VOLTAGE_SOURCE_VALUES = (:gen_vg, :bus_vm, :auto, :strict_check)
const MATPOWER_COMPARE_VOLTAGE_REFERENCE_VALUES = (:bus_vm, :gen_vg, :imported_setpoint, :hybrid)
const MATPOWER_SHIFT_UNIT_VALUES = (:deg, :rad)
const MATPOWER_RATIO_VALUES = (:normal, :reciprocal)
const MATPOWER_BUS_SHUNT_MODEL_VALUES = (:admittance, :voltage_dependent_injection)
const MATPOWER_AUTO_PROFILE_VALUES = (:off, :recommend, :apply)
const MATPOWER_DCLINE_MODE_VALUES = (:reject_active, :ignore_inactive, :pf_injections, :paired_control)

const TRANSFORMER_TAP_CHANGER_MODEL_VALUES = (:ideal, :impedance_correction)
const PERFORMANCE_LEVEL_VALUES = (:off, :summary, :iteration, :full)
const OUTPUT_CONSOLE_AUTO_PROFILE_VALUES = (:off, :compact, :full)
const OUTPUT_CONSOLE_DIAGNOSTICS_VALUES = (:off, :compact, :summary, :full)
const OUTPUT_CONSOLE_Q_LIMIT_EVENTS_VALUES = (:off, :summary, :full)
const OUTPUT_LOGFILE_RESULTS_VALUES = (:off, :compact, :classic, :full)
const OUTPUT_RESULT_TABLE_LARGE_CASE_MODE_VALUES = (:summary, :classic, :full)
const OUTPUT_DETAILED_RESULT_CSV_WRITE_MODE_VALUES = (:auto, :buffered, :streaming)
const OUTPUT_DETAILED_RESULT_CSV_EXPORTER_VALUES = (:auto, :report, :direct)
const OUTPUT_CSV_FORMAT_VALUES = (:auto, :technical, :excel_de, :excel_us)
const OUTPUT_LOGFILE_DIAGNOSTICS_VALUES = (:off, :compact, :full)
const OUTPUT_LOGFILE_PERFORMANCE_VALUES = (:off, :compact, :full)
const OUTPUT_LOGFILE_WARNINGS_VALUES = (:off, :summary, :table, :full)
const BENCHMARK_SHOW_ONCE_OUTPUT_VALUES = (:classic, :dataframe, :compact)

_powerflow_method_label(method)::Symbol = Symbol(method) === :polar ? :polar_full : Symbol(method)

function unsupported_powerflow_method_message(method)::String
  return "Only the rectangular AC power-flow solver is supported in this version.\nRequested method: $(_powerflow_method_label(method))."
end

_as_symbol_vector_cfg(x)::Vector{Symbol} = x isa AbstractVector ? Symbol[_as_symbol_cfg(item) for item in x] : [_as_symbol_cfg(x)]

function _validate_rectangular_powerflow_options(; method::Symbol = SUPPORTED_POWERFLOW_METHOD, sparse::Bool = true)
  requested = _powerflow_method_label(method)
  requested === SUPPORTED_POWERFLOW_METHOD || throw(ArgumentError(unsupported_powerflow_method_message(requested)))
  sparse || throw(ArgumentError("Only sparse power-flow matrices are supported in this version. Requested sparse=false."))
  return nothing
end

function _validate_powerflow_solver_config!(raw::AbstractDict)
  pf = _merged_section(raw, "powerflow")
  method = _as_symbol_cfg(_raw_get(pf, "method", SUPPORTED_POWERFLOW_METHOD))
  if haskey(pf, "sparse") || haskey(pf, :sparse) || haskey(pf, "opt_sparse") || haskey(pf, :opt_sparse)
    throw(ArgumentError("power_flow.sparse/opt_sparse is obsolete and no longer configurable. Sparse matrices are mandatory."))
  end
  _validate_rectangular_powerflow_options(method = method, sparse = true)
  benchmark = _raw_section(raw, "benchmark")
  if haskey(benchmark, "methods")
    for m in _as_symbol_vector_cfg(benchmark["methods"])
      requested = _powerflow_method_label(m)
      requested === SUPPORTED_POWERFLOW_METHOD || throw(ArgumentError(unsupported_powerflow_method_message(requested)))
    end
  end
  return nothing
end

"""
    set_sparlectra_config!(cfg) -> SparlectraConfig

Install `cfg` as the active configuration of the process, replacing the one
every `*_config()` accessor returns.
"""
function set_sparlectra_config!(cfg::SparlectraConfig)
  ACTIVE_SPARLECTRA_CONFIG[] = cfg
  return cfg
end

"""
    with_sparlectra_config(f, cfg) -> f()

Run `f()` with `cfg` installed as the active configuration and put the
previous one back afterwards, also when `f` throws. This is how a run gets
its own settings (#381): the modules read the registry
(`state_estimation_config()`, `powerflow_config()`, ...) themselves, the
caller installs the effective configuration for the duration of the run.
The service and the Web UI do exactly that with the resolved configuration
of the case (general file, case sidecar, form values). One Net, one run at
a time: the registry is process-global.

`f` is not specialized on: every do-block call site brings its own closure
type, and the closure body was inlined into a fresh specialization of this
function each time (91 of them in one test group, ten seconds of
compilation for a three-line body). One dynamic call is cheaper.
"""
function with_sparlectra_config(@nospecialize(f), cfg::SparlectraConfig)
  previous = ACTIVE_SPARLECTRA_CONFIG[]
  ACTIVE_SPARLECTRA_CONFIG[] = cfg
  try
    return f()
  finally
    ACTIVE_SPARLECTRA_CONFIG[] = previous
  end
end

# a copy of `base` with the given fields replaced (nothing = keep); every
# other field keeps its value, so the copy never falls back to a struct
# default behind the caller's back
function _se_config_with(base::StateEstimationConfig; kwargs...)
  vals = Dict{Symbol,Any}(f => getfield(base, f) for f in fieldnames(StateEstimationConfig))
  for (k, v) in kwargs
    v === nothing && continue
    haskey(vals, k) || throw(ArgumentError("unknown state_estimation setting $(k)"))
    vals[k] = v
  end
  return StateEstimationConfig(; vals...)
end

# a copy of any keyword-constructible configuration struct with fields replaced
function _struct_with(cfg::T; kwargs...) where {T}
  vals = Dict{Symbol,Any}(f => getfield(cfg, f) for f in fieldnames(T))
  for (k, v) in kwargs
    haskey(vals, k) || throw(ArgumentError("unknown $(T) field $(k)"))
    vals[k] = v
  end
  return T(; vals...)
end

# a copy of a whole SparlectraConfig with top-level blocks replaced
function _sparlectra_config_with(cfg::SparlectraConfig; kwargs...)
  vals = Dict{Symbol,Any}(f => getfield(cfg, f) for f in fieldnames(SparlectraConfig))
  for (k, v) in kwargs
    haskey(vals, k) || throw(ArgumentError("unknown configuration block $(k)"))
    vals[k] = v
  end
  return SparlectraConfig(; vals...)
end

"""
    with_state_estimation_config(f; kwargs...) -> f()

Run `f()` with the active state-estimation settings replaced by `kwargs`
(field names of `StateEstimationConfig`: `max_iter`, `tol`, `flatstart`,
`update_net`, `robust_mode`, `max_eliminations`, ...) and the previous
configuration restored afterwards. The one-liner for a deviating run:

    se = with_state_estimation_config(max_iter = 12, update_net = false) do
      runse!(net)
    end
"""
function with_state_estimation_config(f; kwargs...)
  active = ACTIVE_SPARLECTRA_CONFIG[]
  return with_sparlectra_config(f, _sparlectra_config_with(active; state_estimation = _se_config_with(active.state_estimation; kwargs...)))
end

"""
    _resolve_parallel_runtime(enabled, max_tasks, min_work_items) -> (on, cap, min_items)

Resolve per-call parallel overrides against the ACTIVE
`runtime.parallel` configuration (`nothing` = take the configured value).
Meant to be called ONCE by the orchestrating (serial) code of a parallel
site before any task spawns; workers never touch the config globals.
"""
function _resolve_parallel_runtime(enabled::Union{Nothing,Bool}, max_tasks::Union{Nothing,Int}, min_work_items::Union{Nothing,Int})
  pcfg = runtime_config().parallel
  on = something(enabled, pcfg.enabled)
  cap = max_tasks === nothing ? parallel_max_tasks(pcfg) : max_tasks
  min_items = something(min_work_items, pcfg.min_work_items)
  return (on, cap, min_items)
end

"""
    active_sparlectra_config() -> SparlectraConfig

The configuration the process currently runs with, as set by
[`set_sparlectra_config!`](@ref) or the last [`load_sparlectra_config!`](@ref).
"""
active_sparlectra_config()::SparlectraConfig = ACTIVE_SPARLECTRA_CONFIG[]
"""
    powerflow_config() -> PowerFlowConfig

The `power_flow` section of the active configuration.
"""
powerflow_config()::PowerFlowConfig = active_sparlectra_config().powerflow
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
"""
    model_config() -> ModelConfig

The `model` section of the active configuration: how an imported case
becomes a network (bus shunt model, tap changer model, auto profile,
preallocation, nominal frequency).
"""
model_config()::ModelConfig = active_sparlectra_config().model
"""
    state_estimation_config() -> StateEstimationConfig

The `state_estimation` section of the active configuration.
"""
state_estimation_config()::StateEstimationConfig = active_sparlectra_config().state_estimation
"""
    contingency_config() -> ContingencyConfig

The `contingency` section of the active configuration.
"""
contingency_config()::ContingencyConfig = active_sparlectra_config().contingency
"""
    diagnostics_config() -> DiagnosticsConfig

The `diagnostics` section of the active configuration.
"""
diagnostics_config()::DiagnosticsConfig = active_sparlectra_config().diagnostics
"""
    output_config() -> OutputConfig

The `output` section of the active configuration.
"""
output_config()::OutputConfig = active_sparlectra_config().output
"""
    performance_config() -> PerformanceConfig

The `performance` section of the active configuration.
"""
performance_config()::PerformanceConfig = active_sparlectra_config().performance
"""
    benchmark_config() -> BenchmarkConfig

The `benchmark` section of the active configuration.
"""
benchmark_config()::BenchmarkConfig = active_sparlectra_config().benchmark
"""
    runtime_config() -> RuntimeConfig

The `runtime` section of the active configuration.
"""
runtime_config()::RuntimeConfig = active_sparlectra_config().runtime
control_config()::ControlConfig = active_sparlectra_config().control

"""
    configuration_path_from_inputs(; env_var, fallback_paths) -> String

Resolve which configuration file a process should load: the environment
variable first, then the first existing fallback path, then the packaged
default template.
"""
function configuration_path_from_inputs(; env_var::AbstractString = "SPARLECTRA_CONFIGURATION_YAML", fallback_paths::AbstractVector{<:AbstractString} = String[])
  candidate = strip(get(ENV, env_var, ""))
  !isempty(candidate) && return candidate
  for path in fallback_paths
    file = strip(String(path))
    isempty(file) && continue
    isfile(file) && return file
  end
  return ""
end

_config_key(key::Symbol) = String(key)
_config_key(key) = String(key)

function _raw_get(raw::AbstractDict, key::AbstractString, default)
  haskey(raw, key) && return raw[key]
  symkey = Symbol(key)
  haskey(raw, symkey) && return raw[symkey]
  return default
end

function _raw_section(raw::AbstractDict, key::AbstractString, aliases::AbstractVector{<:AbstractString} = String[])
  value = _raw_get(raw, key, nothing)
  if value === nothing
    for alias in aliases
      value = _raw_get(raw, alias, nothing)
      value === nothing || break
    end
  end
  value === nothing && (value = Dict{String,Any}())
  value isa AbstractDict && return value
  throw(ArgumentError("Configuration section $(repr(key)) must be a dictionary."))
end

_as_string_cfg(x)::String = x isa AbstractString ? String(x) : string(x)
function _as_string_vector_cfg(x)::Vector{String}
  x isa AbstractVector || throw(ArgumentError("matpower_import.cases must be a vector of non-empty case names."))
  values = String[strip(_as_string_cfg(item)) for item in x]
  any(isempty, values) && throw(ArgumentError("matpower_import.cases must not contain empty case names."))
  return values
end
_as_symbol_cfg(x)::Symbol = x isa Symbol ? x : (x isa Bool ? (x ? :on : :off) : Symbol(lowercase(String(x))))
function _as_auto_profile_symbol_cfg(x)::Symbol
  x === false && return :off
  x === true && return :apply
  sym = _as_symbol_cfg(x)
  sym in (:false, :no, :none) && return :off
  sym in (:true, :yes) && return :apply
  return sym
end
_as_bool_cfg(x)::Bool = as_bool(x)
_as_int_cfg(x)::Int = x isa Integer ? Int(x) : parse(Int, String(x))
# null, an empty string or missing stays nothing (a key that is set to "unset")
_as_optional_int_cfg(x)::Union{Nothing,Int} = (x === nothing || (x isa AbstractString && isempty(strip(x)))) ? nothing : _as_int_cfg(x)
_as_float_cfg(x)::Float64 = x isa Real ? Float64(x) : parse(Float64, String(x))

function _as_float_vector_cfg(x)::Vector{Float64}
  x isa AbstractVector || throw(ArgumentError("Expected a vector of floating-point values; got $(repr(x))."))
  return Float64[_as_float_cfg(item) for item in x]
end

function _as_int_vector_cfg(x)::Vector{Int}
  return as_int_vector(x)
end

function _validate_nonnegative(name::AbstractString, value::Real)
  value >= 0 || throw(ArgumentError("$(name) must be non-negative; got $(value)."))
  return value
end
# finite non-negative float from a raw configuration value; a string that
# does not parse (the YAML reader keeps .inf as text), Inf, NaN, negative
# values and anything that is neither number nor text (true, null, a list, a
# mapping) are refused with an error naming the key
function _finite_nonnegative_cfg(name::AbstractString, x)::Float64
  value = (x isa Real && !(x isa Bool)) ? Float64(x) : x isa AbstractString ? something(tryparse(Float64, strip(x)), NaN) : NaN
  (isfinite(value) && value >= 0) || throw(ArgumentError("$(name) must be a finite number >= 0; got $(repr(x))."))
  return value
end
function _validate_allowed_symbol(name::AbstractString, value::Symbol, allowed::Tuple)
  if !(value in allowed)
    guidance = name == "power_flow.start_mode.voltage_mode" && value === :bus_vm_va_blend ?
      " The former bus_vm_va_blend alias has been removed; use voltage_mode: profile_blend with profile_source: matpower_reference." : ""
    allowed_text = join(string.(allowed), ", ")
    throw(ArgumentError("Invalid value:\n$(name) = \"$(value)\"\n\nAllowed values:\n$(allowed_text)\n\n$(name) must be one of $(collect(allowed)); got $(value).$(guidance)"))
  end
  return value
end

function _validate_allowed_symbol(name::AbstractString, value::Symbol, allowed::AbstractVector{Symbol})
  if !(value in allowed)
    allowed_text = join(string.(allowed), ", ")
    throw(ArgumentError("Invalid value:\n$(name) = \"$(value)\"\n\nAllowed values:\n$(allowed_text)\n\n$(name) must be one of $(allowed); got $(value)."))
  end
  return value
end

function _canonical_qlimit_enforcement_mode(value::Symbol)::Symbol
  value in QLIMIT_ENFORCEMENT_MODE_VALUES && return value
  throw(ArgumentError("power_flow.qlimits.enforcement_mode must be one of $(collect(QLIMIT_ENFORCEMENT_MODE_VALUES)); got $(value)."))
end

## power_flow.tol_MW: the tolerance in physical
## units. Zero or negative is an error naming the key; an implausibly
## large bound is a WARNING, not an error, because "coarse on purpose" is
## a legitimate choice and only the user knows the network's size.
function _validate_tol_mw(raw)
  raw === nothing && return nothing
  value = _as_float_cfg(raw)
  value > 0.0 || throw(ArgumentError("power_flow.tol_MW must be > 0 (got $(value)); it is a convergence bound in MW, and zero or negative can never be reached."))
  value >= 1.0 && @warn "power_flow.tol_MW = $(value) MW is a very coarse convergence bound; a solution accepted at this mismatch may be far from solved. The per-unit equivalent depends on the case base (tol = tol_MW / baseMVA)."
  return value
end

function _validate_positive(name::AbstractString, value::Real)
  value > 0 || throw(ArgumentError("$(name) must be positive; got $(value)."))
  return value
end

function _validate_finite_positive(name::AbstractString, value::Real)
  (isfinite(value) && value > 0) || throw(ArgumentError("$(name) must be finite and positive; got $(value)."))
  return Float64(value)
end

## state_estimation.sigma_by_voltage_level. One row per voltage level, keyed
## by the nominal voltage in kV:
##   sigma_by_voltage_level:
##     380:
##       p_mw: 2.0
## The YAML reader returns the key as text ("380", "10.5"; quotes around a
## key are stripped) and reads no "- item" lists and no flow mappings. In
## code a key may be any positive number (a Real or its text), and a vector of SESigmaLevel
## works as well. Every problem is an ArgumentError that names the key, the
## row (its key in a mapping, its position in a vector), a stable reason
## word and, for a table read from a file, the file and the line of the row
## or column.
const _SE_SIGMA_LEVEL_KEY = "state_estimation.sigma_by_voltage_level"
const _SE_SIGMA_LEVEL_COLUMNS = ("p_mw", "q_mvar", "i_a", "u_kv", "rel_pct")
# two rows whose nominal voltages differ by less than this name the same
# level, and a bus belongs to a row within the same distance
const SE_SIGMA_LEVEL_VN_TOL_KV = 1.0e-6

# `at` is the location suffix (" (file line n)"), empty for a table that
# does not come from a file
function _sigma_level_error(row::AbstractString, reason::AbstractString, detail::AbstractString, at::AbstractString = "")
  throw(ArgumentError(string(_SE_SIGMA_LEVEL_KEY, isempty(row) ? "" : string(" ", row), ": ", reason, ": ", detail, at)))
end

# a value that the YAML reader returned as text because it starts with "{"
# is a flow mapping, which the subset does not parse; it is refused with the
# block form instead of being read as a string
function _sigma_level_flow_error(row::AbstractString, text::AbstractString, at::AbstractString = "")
  _sigma_level_error(row, "flow_style", string(repr(String(text)), " is a flow mapping ({...}), which Sparlectra's YAML subset does not read. Write the table in block style, one row per level keyed by the nominal voltage in kV and one column per line:\n  sigma_by_voltage_level:\n    380:\n      p_mw: 2.0\n      u_kv: 0.5"), at)
end

function _sigma_level_number(row::AbstractString, column::AbstractString, value; allow_zero::Bool = false, at::AbstractString = "")::Float64
  (value isa Real && !(value isa Bool)) || _sigma_level_error(row, "bad_value", string(column, " = ", repr(value), " is not a number"), at)
  v = Float64(value)
  isfinite(v) || _sigma_level_error(row, "bad_value", string(column, " = ", v, " is not finite"), at)
  if allow_zero
    v >= 0.0 || _sigma_level_error(row, "bad_value", string(column, " = ", v, " must not be negative"), at)
  else
    v > 0.0 || _sigma_level_error(row, "bad_value", string(column, " = ", v, " must be greater than zero"), at)
  end
  return v
end

# The nominal voltage of a row key in kV: a positive finite number, given
# as a Real or as its text (the YAML reader returns the key 380 as "380").
function _sigma_level_vn(row::AbstractString, key; at::AbstractString = "")::Float64
  v = (key isa Real && !(key isa Bool)) ? Float64(key) : key isa AbstractString ? something(tryparse(Float64, strip(key)), NaN) : NaN
  (isfinite(v) && v > 0.0) || _sigma_level_error(row, "bad_vn_kv", string(repr(key isa AbstractString ? String(key) : key), " is not a nominal voltage; the key of a row is the nominal voltage of the level in kV, a positive number"), at)
  return v
end

# The row key the writers use for the nominal voltage `vn`: integer kV
# without decimals ("380", the form the YAML reader reads as a key), any
# other value as its shortest decimal text ("10.5"), which the YAML reader
# accepts as a key and _sigma_level_vn reads back to the same Float64.
_sigma_level_key(vn::Real)::String = (v = Float64(vn); (isinteger(v) && abs(v) < 1.0e15) ? string(Int(v)) : string(v))

# One row (a mapping or a NamedTuple of the sigma columns) of the level
# `vn` (kV, validated) to a validated row. `at(column)` is the location
# suffix of a column, `at("")` that of the row.
function _parse_sigma_level_row(row::AbstractString, vn::Float64, entry; at::Function = _ -> "")::SESigmaLevel
  entry isa NamedTuple && (entry = Dict{String,Any}(String(k) => v for (k, v) in pairs(entry)))
  if entry isa AbstractString
    startswith(strip(entry), "{") && _sigma_level_flow_error(row, entry, at(""))
    _sigma_level_error(row, "not_a_row", string(repr(String(entry)), " is no row; a row is a mapping of the sigma columns below the nominal voltage key"), at(""))
  end
  entry isa AbstractDict || _sigma_level_error(row, "not_a_row", string(repr(entry), " is no row; a row is a mapping of the sigma columns below the nominal voltage key"), at(""))
  cols = Dict{String,Any}(String(k) => v for (k, v) in entry)
  unknown = sort!([k for k in keys(cols) if !(k in _SE_SIGMA_LEVEL_COLUMNS)])
  # vn_kv was a column until the key became the nominal voltage; it is
  # refused like any other unknown column, with that reason named
  isempty(unknown) || _sigma_level_error(row, "unknown_column", string(join(unknown, ", "), " (the columns are ", join(_SE_SIGMA_LEVEL_COLUMNS, ", "), "; the nominal voltage is the key of the row)"), at(first(unknown)))
  sigma(c) = get(cols, c, nothing) === nothing ? nothing : _sigma_level_number(row, c, cols[c]; at = at(c))
  rel = get(cols, "rel_pct", nothing) === nothing ? 0.0 : _sigma_level_number(row, "rel_pct", cols["rel_pct"]; allow_zero = true, at = at("rel_pct"))
  absolute = (sigma("p_mw"), sigma("q_mvar"), sigma("i_a"), sigma("u_kv"))
  # a row without an absolute sigma would change nothing (rel_pct only
  # raises a set column), so it is refused instead of read as a no-op
  all(isnothing, absolute) && _sigma_level_error(row, "no_sigma", string(_sigma_level_key(vn), " kV sets none of p_mw, q_mvar, i_a, u_kv; rel_pct acts only together with one of them"), at(""))
  return SESigmaLevel(vn, absolute..., rel)
end

# The line of every key below the dotted `prefix` in the YAML file `path`,
# keyed by the dotted path after the prefix ("" for the prefix key itself,
# "380", "380.p_mw"; a key with a dot such as 10.5 is joined as it is,
# "10.5.p_mw"). The YAML reader returns no line numbers, so the table
# validation finds the line of a row here, for the message only. Lines that
# are no "key:" line are skipped; the key forms are those of the reader
# (_yaml_mapping_key, quotes stripped). A path that appears again keeps its
# first line; when `repeated` is a vector, every repetition is pushed to it
# as (path, line, depth), depth counting the keys below the prefix (1 for a
# row), since the reader keeps only the last of two equal keys.
function _yaml_key_lines(path::AbstractString, prefix::AbstractString; repeated::Union{Nothing,Vector{Tuple{String,Int,Int}}} = nothing)::Dict{String,Int}
  out = Dict{String,Int}()
  isfile(path) || return out
  stack = Tuple{Int,String}[]
  prefix_depth = count(==('.'), prefix) + 1
  for (lineno, line) in enumerate(eachline(path))
    content = lstrip(line, ' ')
    m = _yaml_mapping_key(content)
    m === nothing && continue
    indent = length(line) - length(content)
    while !isempty(stack) && stack[end][1] >= indent
      pop!(stack)
    end
    push!(stack, (indent, m[1]))
    dotted = join(last.(stack), ".")
    sub = dotted == prefix ? "" : startswith(dotted, string(prefix, ".")) ? dotted[(length(prefix) + 2):end] : nothing
    sub === nothing && continue
    if haskey(out, sub)
      repeated === nothing || push!(repeated, (sub, lineno, length(stack) - prefix_depth))
    else
      out[sub] = lineno
    end
  end
  return out
end

"""
    _parse_sigma_by_voltage_level(raw; source = "", lines = Dict{String,Int}()) -> Vector{SESigmaLevel}

The rows of `state_estimation.sigma_by_voltage_level`, validated and sorted
by nominal voltage (highest first). `raw` is the mapping of the YAML block
form (nominal voltage in kV => row of sigma columns; the key is a positive
number or its text, `"380"` as the YAML reader returns it), a vector of
`SESigmaLevel`, `nothing`, or the empty placeholder `"{}"` of the template
(both give no rows). A key that is not a positive number is the error
`bad_vn_kv`, two keys of the same voltage (`380` and `380.0`) the error
`duplicate_vn_kv` naming both, a `vn_kv` column the error `unknown_column`.
Any other text, in particular a flow mapping `{p_mw: 2.0, ...}`, is
refused with the block form in the message, never read as a string.

For a table read from a file, `source` is the file and `lines` the line of
each key below the table (`_yaml_key_lines`); every error then ends with
the file name and the line of the offending column, row or table key.
"""
function _parse_sigma_by_voltage_level(raw; source::AbstractString = "", lines::AbstractDict = Dict{String,Int}())::Vector{SESigmaLevel}
  raw === nothing && return SESigmaLevel[]
  # the location suffix of a dotted path below the table, falling back to
  # the row and then to the table key when the path has no line of its own
  at_path(paths...) = begin
    isempty(source) && return ""
    for p in paths
      n = get(lines, p, 0)
      n > 0 && return string(" (", basename(String(source)), " line ", n, ")")
    end
    return ""
  end
  if raw isa AbstractString
    s = strip(raw)
    (isempty(s) || s == "{}") && return SESigmaLevel[]
    startswith(s, "{") && _sigma_level_flow_error("", s, at_path(""))
    _sigma_level_error("", "not_a_table", string(repr(String(s)), " is no table; write one row per level in block style, keyed by the nominal voltage in kV"), at_path(""))
  end
  rows = SESigmaLevel[]
  names = String[]
  add!(r, name, where) = begin
    k = findfirst(x -> abs(x.vn_kv - r.vn_kv) < SE_SIGMA_LEVEL_VN_TOL_KV, rows)
    k === nothing || _sigma_level_error(name, "duplicate_vn_kv", string(_sigma_level_key(r.vn_kv), " kV is already the level of ", names[k]), where)
    push!(rows, r)
    push!(names, string(name, where))
  end
  if raw isa AbstractDict
    # file order where the lines are known (the duplicate names the later
    # row), otherwise the order of the key text
    for k in sort!(collect(keys(raw)); by = k -> (get(lines, string(k), 0), string(k)))
      key = string(k)
      name = string("row ", key)
      at(c) = isempty(c) ? at_path(key, "") : at_path(string(key, ".", c), key, "")
      vn = _sigma_level_vn(name, k; at = at(""))
      add!(_parse_sigma_level_row(name, vn, raw[k]; at = at), name, at(""))
    end
  elseif raw isa AbstractVector
    for (i, v) in enumerate(raw)
      name = string("row ", i)
      v isa SESigmaLevel || _sigma_level_error(name, "not_a_row", string(repr(v), " is no SESigmaLevel; a vector holds SESigmaLevel rows, a configuration table is a mapping keyed by the nominal voltage in kV"))
      # validated again: the positional constructor does not check
      cols = Dict{String,Any}("p_mw" => v.p_mw, "q_mvar" => v.q_mvar, "i_a" => v.i_a, "u_kv" => v.u_kv, "rel_pct" => v.rel_pct)
      add!(_parse_sigma_level_row(name, _sigma_level_vn(name, v.vn_kv), cols), name, "")
    end
  else
    _sigma_level_error("", "not_a_table", string(repr(raw), " is no table; write one row per level in block style, keyed by the nominal voltage in kV"), at_path(""))
  end
  return sort!(rows; by = r -> -r.vn_kv)
end

# Validate the table of one configuration file as soon as the file is
# read, so an error names the file and the line (the merged configuration
# no longer knows where a value came from). Nothing when the file does not
# set the key. A row key written twice is refused here: the YAML reader
# keeps only the second row, so the first would vanish without a word.
function _check_sigma_levels_in_file(raw::AbstractDict, path::AbstractString)::Nothing
  se = get(raw, "state_estimation", nothing)
  (se isa AbstractDict && haskey(se, "sigma_by_voltage_level")) || return nothing
  repeated = Tuple{String,Int,Int}[]
  lines = _yaml_key_lines(path, _SE_SIGMA_LEVEL_KEY; repeated = repeated)
  for (sub, n, depth) in repeated
    # a row key is one level below the table; a repeated column of a row
    # is left to the reader (10.5 is a row key, 10.5.p_mw a column)
    depth == 1 || continue
    _sigma_level_error(string("row ", sub), "duplicate_vn_kv", string("the key ", sub, " appears again; it is already the level of row ", sub, " (", basename(String(path)), " line ", lines[sub], ")"), string(" (", basename(String(path)), " line ", n, ")"))
  end
  _parse_sigma_by_voltage_level(se["sigma_by_voltage_level"]; source = path, lines = lines)
  return nothing
end

function StartModeConfig(raw::AbstractDict)
  angle_mode = _validate_allowed_symbol("power_flow.start_mode.angle_mode", _as_symbol_cfg(_raw_get(raw, "angle_mode", :dc)), POWERFLOW_START_ANGLE_MODE_VALUES)
  voltage_mode = _validate_allowed_symbol("power_flow.start_mode.voltage_mode", _as_symbol_cfg(_raw_get(raw, "voltage_mode", :profile_blend)), POWERFLOW_START_VOLTAGE_MODE_VALUES)
  profile_source = _validate_allowed_symbol("power_flow.start_mode.profile_source", _as_symbol_cfg(_raw_get(raw, "profile_source", :matpower_reference)), POWERFLOW_START_PROFILE_SOURCE_VALUES)
  return StartModeConfig(
    flatstart = _as_bool_cfg(_raw_get(raw, "flatstart", _raw_get(raw, "opt_flatstart", false))),
    angle_mode = angle_mode,
    voltage_mode = voltage_mode,
    profile_source = profile_source,
    start_projection = _as_bool_cfg(_raw_get(raw, "start_projection", false)),
    try_dc_start = _as_bool_cfg(_raw_get(raw, "try_dc_start", _raw_get(raw, "start_projection_try_dc_start", true))),
    try_blend_scan = _as_bool_cfg(_raw_get(raw, "try_blend_scan", _raw_get(raw, "start_projection_try_blend_scan", true))),
    branch_guard = _as_bool_cfg(_raw_get(raw, "branch_guard", _raw_get(raw, "start_projection_branch_guard", true))),
    measure_candidates = _as_bool_cfg(_raw_get(raw, "measure_candidates", _raw_get(raw, "start_projection_measure_candidates", true))),
    accept_unmeasured_dc_start = _as_bool_cfg(_raw_get(raw, "accept_unmeasured_dc_start", _raw_get(raw, "start_projection_accept_unmeasured_dc_start", false))),
    dc_seed_unconditional = _as_bool_cfg(_raw_get(raw, "dc_seed_unconditional", false)),
    ratio_profile = _as_bool_cfg(_raw_get(raw, "ratio_profile", true)),
    rotate_behind_pst = _as_bool_cfg(_raw_get(raw, "rotate_behind_pst", false)),
    reuse_import_data = _as_bool_cfg(_raw_get(raw, "reuse_import_data", _raw_get(raw, "start_projection_reuse_import_data", true))),
    blend_lambdas = _as_float_vector_cfg(_raw_get(raw, "blend_lambdas", _raw_get(raw, "start_projection_blend_lambdas", [0.25, 0.5, 0.75]))),
    dc_angle_limit_deg = _validate_positive("start_projection_dc_angle_limit_deg", _as_float_cfg(_raw_get(raw, "dc_angle_limit_deg", _raw_get(raw, "start_projection_dc_angle_limit_deg", 60.0)))),
  )
end

function StartCurrentIterationConfig(raw::AbstractDict)
  max_iter = _as_int_cfg(_raw_get(raw, "max_iter", 10))
  max_iter >= 0 || throw(ArgumentError("power_flow.start_current_iteration.max_iter must be non-negative; got $(max_iter)."))
  damping = _as_float_cfg(_raw_get(raw, "damping", 0.5))
  isfinite(damping) && 0.0 < damping <= 1.0 || throw(ArgumentError("power_flow.start_current_iteration.damping must be finite and in (0, 1]; got $(damping)."))
  min_improvement_factor = _as_float_cfg(_raw_get(raw, "min_improvement_factor", 0.98))
  isfinite(min_improvement_factor) && min_improvement_factor >= 0.0 || throw(ArgumentError("power_flow.start_current_iteration.min_improvement_factor must be finite and non-negative; got $(min_improvement_factor)."))
  vm_min_pu = _validate_positive("power_flow.start_current_iteration.vm_min_pu", _as_float_cfg(_raw_get(raw, "vm_min_pu", 0.5)))
  vm_max_pu = _validate_positive("power_flow.start_current_iteration.vm_max_pu", _as_float_cfg(_raw_get(raw, "vm_max_pu", 1.5)))
  vm_min_pu <= vm_max_pu || throw(ArgumentError("power_flow.start_current_iteration.vm_min_pu must be <= vm_max_pu."))
  return StartCurrentIterationConfig(
    enabled = _as_bool_cfg(_raw_get(raw, "enabled", false)),
    max_iter = max_iter,
    tol = _validate_positive("power_flow.start_current_iteration.tol", _as_float_cfg(_raw_get(raw, "tol", 1.0e-3))),
    damping = damping,
    accept_only_if_improved = _as_bool_cfg(_raw_get(raw, "accept_only_if_improved", true)),
    min_improvement_factor = min_improvement_factor,
    vm_min_pu = vm_min_pu,
    vm_max_pu = vm_max_pu,
    max_angle_step_deg = _validate_positive("power_flow.start_current_iteration.max_angle_step_deg", _as_float_cfg(_raw_get(raw, "max_angle_step_deg", 30.0))),
    only_for_large_cases = _as_bool_cfg(_raw_get(raw, "only_for_large_cases", false)),
  )
end

function MeritLineSearchConfig(raw::AbstractDict)
  armijo_c1 = _as_float_cfg(_raw_get(raw, "armijo_c1", 1.0e-4))
  isfinite(armijo_c1) && 0.0 < armijo_c1 < 0.5 || throw(ArgumentError("power_flow.merit.armijo_c1 must be finite and in (0, 0.5); got $(armijo_c1)."))
  return MeritLineSearchConfig(
    enabled = _as_bool_cfg(_raw_get(raw, "enabled", false)),
    armijo_c1 = armijo_c1,
    scale_p = _validate_positive("power_flow.merit.scale_p", _as_float_cfg(_raw_get(raw, "scale_p", 1.0))),
    scale_q = _validate_positive("power_flow.merit.scale_q", _as_float_cfg(_raw_get(raw, "scale_q", 1.0))),
    scale_v = _validate_positive("power_flow.merit.scale_v", _as_float_cfg(_raw_get(raw, "scale_v", 1.0))),
    fallback_max_mismatch = _as_bool_cfg(_raw_get(raw, "fallback_max_mismatch", true)),
  )
end

function TrustRegionConfig(raw::AbstractDict)
  initial_radius = _validate_positive("power_flow.trust_region.initial_radius", _as_float_cfg(_raw_get(raw, "initial_radius", 1.0)))
  min_radius = _validate_positive("power_flow.trust_region.min_radius", _as_float_cfg(_raw_get(raw, "min_radius", 1e-4)))
  max_radius = _validate_positive("power_flow.trust_region.max_radius", _as_float_cfg(_raw_get(raw, "max_radius", 10.0)))
  min_radius < initial_radius <= max_radius || throw(ArgumentError("power_flow.trust_region must satisfy min_radius < initial_radius <= max_radius; got min_radius=$(min_radius), initial_radius=$(initial_radius), max_radius=$(max_radius)."))
  eta_accept = _validate_positive("power_flow.trust_region.eta_accept", _as_float_cfg(_raw_get(raw, "eta_accept", 0.1)))
  shrink_factor = _as_float_cfg(_raw_get(raw, "shrink_factor", 0.5))
  isfinite(shrink_factor) && 0.0 < shrink_factor < 1.0 || throw(ArgumentError("power_flow.trust_region.shrink_factor must be finite and in (0, 1); got $(shrink_factor)."))
  expand_factor = _as_float_cfg(_raw_get(raw, "expand_factor", 2.0))
  isfinite(expand_factor) && expand_factor > 1.0 || throw(ArgumentError("power_flow.trust_region.expand_factor must be finite and > 1; got $(expand_factor)."))
  expand_threshold = _as_float_cfg(_raw_get(raw, "expand_threshold", 0.75))
  isfinite(expand_threshold) && 0.0 < expand_threshold < 1.0 || throw(ArgumentError("power_flow.trust_region.expand_threshold must be finite and in (0, 1); got $(expand_threshold)."))
  step_mode = _validate_allowed_symbol("power_flow.trust_region.step_mode", _as_symbol_cfg(_raw_get(raw, "step_mode", :scaled)), TRUST_REGION_STEP_MODE_VALUES)
  return TrustRegionConfig(
    enabled = _as_bool_cfg(_raw_get(raw, "enabled", false)),
    initial_radius = initial_radius,
    min_radius = min_radius,
    max_radius = max_radius,
    eta_accept = eta_accept,
    shrink_factor = shrink_factor,
    expand_factor = expand_factor,
    expand_threshold = expand_threshold,
    step_mode = step_mode,
  )
end

# power_flow.compute_backend: the values the loader and the override
# validation accept
const COMPUTE_BACKEND_MODE_VALUES = (:cpu, :gpu, :auto)
const GPU_PRECISION_VALUES = (:float64, :float32_mixed)

function ComputeBackendConfig(raw::AbstractDict)
  return ComputeBackendConfig(
    mode = _validate_allowed_symbol("power_flow.compute_backend.mode", _as_symbol_cfg(_raw_get(raw, "mode", :cpu)), COMPUTE_BACKEND_MODE_VALUES),
    gpu_precision = _validate_allowed_symbol("power_flow.compute_backend.gpu_precision", _as_symbol_cfg(_raw_get(raw, "gpu_precision", :float64)), GPU_PRECISION_VALUES),
    gpu_fallback_to_cpu = _as_bool_cfg(_raw_get(raw, "gpu_fallback_to_cpu", true)),
    gpu_fast_mode = _as_bool_cfg(_raw_get(raw, "gpu_fast_mode", false)),
  )
end

function ApslfConfig(raw::AbstractDict)
  order = _as_int_cfg(_raw_get(raw, "order", 24))
  order >= 1 || throw(ArgumentError("power_flow.apslf.order must be >= 1; got $(order)."))
  return ApslfConfig(
    order = order,
    nr_polish = _as_bool_cfg(_raw_get(raw, "nr_polish", false)),
    convergence_radius = _as_bool_cfg(_raw_get(raw, "convergence_radius", true)),
    precision = _validate_allowed_symbol("power_flow.apslf.precision", _as_symbol_cfg(_raw_get(raw, "precision", :float64)), APSLF_PRECISION_VALUES),
  )
end

function ApslfStartConfig(raw::AbstractDict)
  order = _as_int_cfg(_raw_get(raw, "order", 40))
  order >= 1 || throw(ArgumentError("power_flow.apslf_start.order must be >= 1; got $(order)."))
  return ApslfStartConfig(
    enabled = _as_bool_cfg(_raw_get(raw, "enabled", false)),
    order = order,
  )
end

# At least one pass: the outer loop runs the base solve and then up to this
# many Q-limit updates, and the solver rejects qlimit_max_outer < 1.
function _validate_classic_max_passes(x::Int)::Int
  x >= 1 || throw(ArgumentError("power_flow.qlimits.classic_max_passes must be at least 1; got $(x)."))
  return x
end

function QLimitConfig(raw::AbstractDict)
  # `enforcement_mode: off` means "no Q-limit handling", the same as
  # `enabled: false`. The Web UI offers "off" in its mode control, and its
  # settings pages up to 0.11.1 saved the word into configuration files,
  # which this loader then rejected on every following run of that case.
  mode_raw = _as_symbol_cfg(_raw_get(raw, "enforcement_mode", :active_set))
  mode_off = mode_raw === :off
  qlimits_enabled = mode_off ? false : _raw_get(raw, "enabled", true)
  guard_raw = _raw_get(raw, "guard", Dict{String,Any}())
  guard_enabled_default = guard_raw isa AbstractDict ? _as_bool_cfg(_raw_get(guard_raw, "enabled", true)) : _as_bool_cfg(guard_raw)
  guard_cfg = guard_raw isa AbstractDict ? guard_raw : Dict{String,Any}()
  merged = merge(Dict{Any,Any}(raw), Dict{Any,Any}(guard_cfg))
  hysteresis_value = _validate_nonnegative("power_flow.qlimits.hysteresis_pu", _as_float_cfg(_raw_get(merged, "hysteresis_pu", _raw_get(merged, "q_hyst_pu", 0.01))))
  # default twice the hysteresis; a bound below the hysteresis would reject
  # what the switching logic tolerates on purpose. `auto` (the template
  # value) keeps the bound tied to the hysteresis: a literal in the packaged
  # defaults would be inherited by every user file that raises hysteresis_pu
  # alone and reject that file (found by test_matpower_example).
  final_q_raw = _raw_get(merged, "final_q_accept_pu", "auto")
  final_q_auto = final_q_raw isa AbstractString && lowercase(strip(final_q_raw)) == "auto"
  final_q_accept_value = final_q_auto ? 2 * hysteresis_value : _validate_nonnegative("power_flow.qlimits.final_q_accept_pu", _as_float_cfg(final_q_raw))
  final_q_accept_value >= hysteresis_value || throw(ArgumentError("power_flow.qlimits.final_q_accept_pu must be >= hysteresis_pu ($(hysteresis_value)); got $(final_q_accept_value)."))
  return QLimitConfig(
    start_iter = _as_int_cfg(_raw_get(merged, "start_iter", _raw_get(merged, "qlimit_start_iter", 3))),
    start_mode = _validate_allowed_symbol(
      "power_flow.qlimits.start_mode",
      _as_symbol_cfg((_raw_get(merged, "start_mode", nothing) isa AbstractDict) ? _raw_get(merged, "qlimit_start_mode", :iteration_or_auto) : _raw_get(merged, "start_mode", _raw_get(merged, "qlimit_start_mode", :iteration_or_auto))),
      QLIMIT_START_MODE_VALUES,
    ),
    auto_q_delta_pu = _validate_nonnegative("qlimit_auto_q_delta_pu", _as_float_cfg(_raw_get(merged, "auto_q_delta_pu", _raw_get(merged, "qlimit_auto_q_delta_pu", 1e-4)))),
    hysteresis_pu = hysteresis_value,
    cooldown_iters = _as_int_cfg(_raw_get(merged, "cooldown_iters", 1)),
    reenable_v_hyst_pu = _validate_nonnegative("power_flow.qlimits.reenable_v_hyst_pu", _as_float_cfg(_raw_get(merged, "reenable_v_hyst_pu", 1e-4))),
    final_q_accept_pu = final_q_accept_value,
    classic_max_passes = _validate_classic_max_passes(_as_int_cfg(_raw_get(merged, "classic_max_passes", 30))),
    guard = _as_bool_cfg(_raw_get(raw, "qlimit_guard", guard_enabled_default)),
    guard_min_q_range_pu = _validate_nonnegative("qlimit_guard_min_q_range_pu", _as_float_cfg(_raw_get(merged, "min_q_range_pu", _raw_get(merged, "guard_min_q_range_pu", _raw_get(merged, "qlimit_guard_min_q_range_pu", 0.02))))),
    guard_zero_range_mode = _validate_allowed_symbol("power_flow.qlimits.guard.zero_range_mode", _as_symbol_cfg(_raw_get(merged, "zero_range_mode", _raw_get(merged, "guard_zero_range_mode", _raw_get(merged, "qlimit_guard_zero_range_mode", :lock_pq)))), QLIMIT_GUARD_ZERO_RANGE_MODE_VALUES),
    guard_narrow_range_mode = _validate_allowed_symbol(
      "power_flow.qlimits.guard.narrow_range_mode",
      _as_symbol_cfg(_raw_get(merged, "narrow_range_mode", _raw_get(merged, "guard_narrow_range_mode", _raw_get(merged, "qlimit_guard_narrow_range_mode", :lock_pq)))),
      QLIMIT_GUARD_NARROW_RANGE_MODE_VALUES,
    ),
    guard_max_switches = _as_int_cfg(_raw_get(merged, "max_switches", _raw_get(merged, "guard_max_switches", _raw_get(merged, "qlimit_guard_max_switches", 3)))),
    guard_freeze_after_repeated_switching = _as_bool_cfg(_raw_get(merged, "freeze_after_repeated_switching", _raw_get(merged, "guard_freeze_after_repeated_switching", _raw_get(merged, "qlimit_guard_freeze_after_repeated_switching", true)))),
    guard_accept_bounded_violations = _as_bool_cfg(_raw_get(merged, "accept_bounded_violations", _raw_get(merged, "guard_accept_bounded_violations", _raw_get(merged, "qlimit_guard_accept_bounded_violations", false)))),
    guard_max_remaining_violations = _as_int_cfg(_raw_get(merged, "max_remaining_violations", _raw_get(merged, "guard_max_remaining_violations", _raw_get(merged, "qlimit_guard_max_remaining_violations", 0)))),
    guard_violation_mode = _validate_allowed_symbol("power_flow.qlimits.guard.violation_mode", _as_symbol_cfg(_raw_get(merged, "violation_mode", _raw_get(merged, "guard_violation_mode", _raw_get(merged, "qlimit_guard_violation_mode", :lock_pq)))), QLIMIT_GUARD_VIOLATION_MODE_VALUES),
    guard_violation_threshold_pct = _finite_nonnegative_cfg("power_flow.qlimits.guard.violation_threshold_pct", _raw_get(merged, "violation_threshold_pct", DEFAULT_QLIMIT_GUARD_VIOLATION_THRESHOLD_PCT)),
    guard_log = _as_bool_cfg(_raw_get(merged, "log", _raw_get(merged, "guard_log", _raw_get(merged, "qlimit_guard_log", true)))),
    trace_buses = _as_int_vector_cfg(_raw_get(merged, "trace_buses", _raw_get(merged, "qlimit_trace_buses", Int[]))),
    lock_pv_to_pq_buses = _as_int_vector_cfg(_raw_get(merged, "lock_pv_to_pq_buses", Int[])),
    ignore_q_limits = mode_off || _as_bool_cfg(_raw_get(raw, "ignore_q_limits", qlimits_enabled == false)),
    enforcement_mode = mode_off ? :active_set : _canonical_qlimit_enforcement_mode(mode_raw),
  )
end

function _merged_section(raw::AbstractDict, section_name::AbstractString)
  aliases = section_name == "powerflow" ? ["power_flow"] : section_name == "matpower" ? ["matpower_import"] : section_name == "cgmes" ? ["cgmes_import"] : section_name == "powsybl" ? ["powsybl_import"] : String[]
  canonical = section_name == "power_flow" ? "powerflow" : section_name == "matpower_import" ? "matpower" : section_name == "cgmes_import" ? "cgmes" : section_name == "powsybl_import" ? "powsybl" : section_name
  primary = Dict{Any,Any}(_raw_section(raw, canonical))
  for alias in aliases
    merge!(primary, Dict{Any,Any}(_raw_section(raw, alias)))
  end
  return primary
end

function PowerFlowConfig(raw::AbstractDict)
  merged = _merged_section(raw, "powerflow")
  method = _as_symbol_cfg(_raw_get(merged, "method", SUPPORTED_POWERFLOW_METHOD))
  if haskey(merged, "sparse") || haskey(merged, :sparse) || haskey(merged, "opt_sparse") || haskey(merged, :opt_sparse)
    throw(ArgumentError("power_flow.sparse/opt_sparse is obsolete and no longer configurable. Sparse matrices are mandatory."))
  end
  _validate_rectangular_powerflow_options(method = method, sparse = true)
  start_raw = _raw_get(merged, "start_values", _raw_section(merged, "start_mode"))
  start_current_iteration_raw = _raw_section(merged, "start_current_iteration")
  merit_raw = _raw_section(merged, "merit")
  trust_region_raw = _raw_section(merged, "trust_region")
  qlimit_raw = _raw_section(merged, "qlimits")
  islands_raw = _raw_section(merged, "islands")
  apslf_raw = _raw_section(merged, "apslf")
  compute_backend_raw = _raw_section(merged, "compute_backend")
  apslf_start_raw = _raw_section(merged, "apslf_start")
  dc_raw = _raw_section(merged, "dc")
  distributed_slack_raw = _raw_section(merged, "distributed_slack")
  external_grid_raw = _raw_section(merged, "external_grid")
  plausibility_raw = _raw_section(merged, "plausibility")
  solver = _validate_allowed_symbol("power_flow.solver", _as_symbol_cfg(_raw_get(merged, "solver", :rectangular)), POWERFLOW_SOLVER_VALUES)
  apslf_cfg = ApslfConfig(apslf_raw)
  apslf_start_cfg = ApslfStartConfig(apslf_start_raw)
  if apslf_start_cfg.enabled && solver === :apslf
    throw(ArgumentError("power_flow.apslf_start.enabled=true is incompatible with power_flow.solver=apslf. The APSLF start-value generator only makes sense ahead of the rectangular Newton-Raphson solve; set power_flow.apslf_start.enabled=false or power_flow.solver=rectangular."))
  end
  wrong_branch_min_vm_pu = _validate_nonnegative("power_flow.wrong_branch_min_vm_pu", _as_float_cfg(_raw_get(merged, "wrong_branch_min_vm_pu", 0.70)))
  wrong_branch_max_vm_pu = _validate_positive("power_flow.wrong_branch_max_vm_pu", _as_float_cfg(_raw_get(merged, "wrong_branch_max_vm_pu", 1.30)))
  wrong_branch_min_vm_pu <= wrong_branch_max_vm_pu || throw(ArgumentError("power_flow.wrong_branch_min_vm_pu must be <= power_flow.wrong_branch_max_vm_pu."))
  wrong_branch_min_low_vm_count = _as_int_cfg(_raw_get(merged, "wrong_branch_min_low_vm_count", 1))
  wrong_branch_min_low_vm_count >= 0 || throw(ArgumentError("power_flow.wrong_branch_min_low_vm_count must be >= 0."))
  wrong_branch_min_vn_kV = _validate_nonnegative("power_flow.wrong_branch_min_vn_kV", _as_float_cfg(_raw_get(merged, "wrong_branch_min_vn_kV", 100.0)))
  wrong_branch_low_vm_share = _validate_nonnegative("power_flow.wrong_branch_low_vm_share", _as_float_cfg(_raw_get(merged, "wrong_branch_low_vm_share", 0.05)))
  wrong_branch_low_vm_share <= 1.0 || throw(ArgumentError("power_flow.wrong_branch_low_vm_share must be <= 1."))
  wrong_branch_max_bus_angle_deg = _validate_positive("power_flow.wrong_branch_max_bus_angle_deg", _as_float_cfg(_raw_get(merged, "wrong_branch_max_bus_angle_deg", 120.0)))
  wrong_branch_max_plain_steps = _as_int_cfg(_raw_get(merged, "wrong_branch_max_plain_steps", 20))
  wrong_branch_max_plain_steps >= 0 || throw(ArgumentError("power_flow.wrong_branch_max_plain_steps must be >= 0."))
  wrong_branch_collapse_vm_pu = _validate_nonnegative("power_flow.wrong_branch_collapse_vm_pu", _as_float_cfg(_raw_get(merged, "wrong_branch_collapse_vm_pu", 0.5)))
  # issue #462, the reference-branch angle bound (0 = rule off)
  wrong_branch_max_reference_branch_angle_deg = _validate_nonnegative("power_flow.wrong_branch_max_reference_branch_angle_deg", _as_float_cfg(_raw_get(merged, "wrong_branch_max_reference_branch_angle_deg", 90.0)))
  wrong_branch_rescue_max_attempts = _as_int_cfg(_raw_get(merged, "wrong_branch_rescue_max_attempts", 2))
  wrong_branch_rescue_max_attempts >= 0 || throw(ArgumentError("power_flow.wrong_branch_rescue_max_attempts must be >= 0."))
  autodamp = _as_bool_cfg(_raw_get(merged, "autodamp", false))
  merit_cfg = MeritLineSearchConfig(merit_raw)
  if merit_cfg.enabled && !autodamp
    throw(ArgumentError("power_flow.merit.enabled=true requires power_flow.autodamp=true. The merit-function line search only acts as an acceptance criterion inside the autodamp backtracking loop; set power_flow.autodamp=true or power_flow.merit.enabled=false."))
  end
  trust_region_cfg = TrustRegionConfig(trust_region_raw)
  if trust_region_cfg.enabled && autodamp
    throw(ArgumentError("power_flow.trust_region.enabled=true is incompatible with power_flow.autodamp=true. Both are Newton step-control mechanisms; layering them is undefined. Set power_flow.autodamp=false or power_flow.trust_region.enabled=false."))
  end
  distributed_slack_cfg = DistributedSlackConfig(distributed_slack_raw)
  external_grid_cfg = ExternalGridConfig(external_grid_raw)
  if external_grid_cfg.enabled && distributed_slack_cfg.enabled
    throw(
      ArgumentError(
        "power_flow.external_grid.enabled=true is incompatible with power_flow.distributed_slack.enabled=true. Both decide who covers the island's power imbalance: the external-grid source imports it through the feeder, the distributed slack spreads it over the island's generators. Combined, the source's import would be forced to its participation share of zero and the source degenerates to a bare angle anchor. Enable at most one.",
      ),
    )
  end
  start_mode_cfg = StartModeConfig(merge(Dict{Any,Any}(merged), Dict{Any,Any}(start_raw)))
  if start_mode_cfg.dc_seed_unconditional
    solver === :dc && throw(ArgumentError("power_flow.start_mode.dc_seed_unconditional=true is redundant with power_flow.solver=dc: the solver already is the standalone DC power flow. Set power_flow.start_mode.dc_seed_unconditional=false or power_flow.solver=rectangular."))
    solver === :apslf && throw(ArgumentError("power_flow.start_mode.dc_seed_unconditional=true is incompatible with power_flow.solver=apslf. DC-seeding only makes sense ahead of the rectangular Newton-Raphson solve; set power_flow.start_mode.dc_seed_unconditional=false or power_flow.solver=rectangular."))
    apslf_start_cfg.enabled && throw(ArgumentError("power_flow.start_mode.dc_seed_unconditional=true is incompatible with power_flow.apslf_start.enabled=true. These are two mutually exclusive start-value sources for the rectangular Newton-Raphson solve; enable at most one."))
  end
  return PowerFlowConfig(
    method = method,
    mode = _validate_allowed_symbol("power_flow.mode", _as_symbol_cfg(_raw_get(merged, "mode", :manual)), POWERFLOW_MODE_VALUES),
    solver = solver,
    linear_solver = _validate_allowed_symbol("power_flow.linear_solver", _as_symbol_cfg(_raw_get(merged, "linear_solver", :umfpack_reuse)), POWERFLOW_LINEAR_SOLVER_VALUES),
    compute_backend = ComputeBackendConfig(compute_backend_raw),
    apslf = apslf_cfg,
    apslf_start = apslf_start_cfg,
    tol = _validate_positive("powerflow.tol", _as_float_cfg(_raw_get(merged, "tol", 1.0e-8))),
    tol_MW = _validate_tol_mw(_raw_get(merged, "tol_MW", nothing)),
    max_iter = _as_int_cfg(_raw_get(merged, "max_iter", _raw_get(merged, "max_ite", 30))),
    autodamp = autodamp,
    autodamp_min = _validate_positive("powerflow.autodamp_min", _as_float_cfg(_raw_get(merged, "autodamp_min", 0.05))),
    newton_update = _validate_allowed_symbol("power_flow.newton_update", _as_symbol_cfg(_raw_get(merged, "newton_update", :polar)), POWERFLOW_NEWTON_UPDATE_VALUES),
    power_mode = _as_bool_cfg(_raw_get(merged, "power_mode", false)),
    power_mode_lu = _validate_allowed_symbol("power_flow.power_mode_lu", _as_symbol_cfg(_raw_get(merged, "power_mode_lu", DEFAULT_POWER_MODE_LU)), POWER_MODE_LU_VALUES),
    jacobian_reuse = _as_bool_cfg(_raw_get(merged, "jacobian_reuse", DEFAULT_JACOBIAN_REUSE)),
    jacobian_reuse_min_reduction = _validate_jacobian_reuse_min_reduction(_as_float_cfg(_raw_get(merged, "jacobian_reuse_min_reduction", DEFAULT_JACOBIAN_REUSE_MIN_REDUCTION))),
    jacobian_reuse_max_steps = _validate_jacobian_reuse_max_steps(_as_int_cfg(_raw_get(merged, "jacobian_reuse_max_steps", DEFAULT_JACOBIAN_REUSE_MAX_STEPS))),
    jacobian_fixed_pattern = _jacobian_fixed_pattern_mode(_raw_get(merged, "jacobian_fixed_pattern", DEFAULT_JACOBIAN_FIXED_PATTERN)),
    jacobian_fixed_pattern_min_buses = _validate_jacobian_fixed_pattern_min_buses(_as_int_cfg(_raw_get(merged, "jacobian_fixed_pattern_min_buses", DEFAULT_JACOBIAN_FIXED_PATTERN_MIN_BUSES))),
    auto_slack = _as_bool_cfg(_raw_get(merged, "auto_slack", false)),
    rescue = _as_bool_cfg(_raw_get(merged, "rescue", false)),
    wrong_branch_detection = _validate_allowed_symbol("power_flow.wrong_branch_detection", _as_symbol_cfg(_raw_get(merged, "wrong_branch_detection", :warn)), WRONG_BRANCH_DETECTION_VALUES),
    wrong_branch_rescue = _as_bool_cfg(_raw_get(merged, "wrong_branch_rescue", false)),
    wrong_branch_min_vm_pu = wrong_branch_min_vm_pu,
    wrong_branch_max_vm_pu = wrong_branch_max_vm_pu,
    wrong_branch_max_angle_spread_deg = _validate_nonnegative("power_flow.wrong_branch_max_angle_spread_deg", _as_float_cfg(_raw_get(merged, "wrong_branch_max_angle_spread_deg", 180.0))),
    wrong_branch_max_branch_angle_deg = _validate_nonnegative("power_flow.wrong_branch_max_branch_angle_deg", _as_float_cfg(_raw_get(merged, "wrong_branch_max_branch_angle_deg", 90.0))),
    wrong_branch_min_low_vm_count = wrong_branch_min_low_vm_count,
    wrong_branch_min_vn_kV = wrong_branch_min_vn_kV,
    wrong_branch_low_vm_share = wrong_branch_low_vm_share,
    wrong_branch_max_bus_angle_deg = wrong_branch_max_bus_angle_deg,
    wrong_branch_max_plain_steps = wrong_branch_max_plain_steps,
    wrong_branch_collapse_vm_pu = wrong_branch_collapse_vm_pu,
    wrong_branch_max_reference_branch_angle_deg = wrong_branch_max_reference_branch_angle_deg,
    wrong_branch_rescue_max_attempts = wrong_branch_rescue_max_attempts,
    rectangular_workspace_reuse = _as_bool_cfg(_raw_get(merged, "rectangular_workspace_reuse", true)),
    rectangular_preallocate_workspace = _validate_allowed_symbol("power_flow.rectangular_preallocate_workspace", _as_symbol_cfg(_raw_get(merged, "rectangular_preallocate_workspace", :auto)), RECTANGULAR_PREALLOCATE_WORKSPACE_VALUES),
    rectangular_workspace_min_buses = _as_int_cfg(_raw_get(merged, "rectangular_workspace_min_buses", 1000)),
    islands_enabled = _as_bool_cfg(_raw_get(islands_raw, "enabled", true)),
    islands_parallel_min_buses = _validate_islands_parallel_min_buses(_as_int_cfg(_raw_get(islands_raw, "parallel_min_buses", DEFAULT_ISLANDS_PARALLEL_MIN_BUSES))),
    islands_reference_policy = _validate_allowed_symbol("power_flow.islands.reference_policy", _as_symbol_cfg(_raw_get(islands_raw, "reference_policy", :matpower_like)), POWERFLOW_ISLAND_REFERENCE_POLICY_VALUES),
    start_mode = start_mode_cfg,
    start_current_iteration = StartCurrentIterationConfig(start_current_iteration_raw),
    merit = merit_cfg,
    trust_region = trust_region_cfg,
    qlimits = QLimitConfig(merge(Dict{Any,Any}(merged), Dict{Any,Any}(qlimit_raw))),
    islands = IslandPowerFlowConfig(islands_raw),
    dc = DcPowerFlowConfig(dc_raw),
    distributed_slack = distributed_slack_cfg,
    external_grid = external_grid_cfg,
    plausibility = PowerFlowPlausibilityConfig(plausibility_raw),
  )
end

function PowerFlowPlausibilityConfig(raw::AbstractDict)
  vmin_warn = _as_float_cfg(_raw_get(raw, "vmin_warn", DEFAULT_PLAUSIBILITY_VMIN_WARN_PU))
  isfinite(vmin_warn) && vmin_warn >= 0.0 || throw(ArgumentError("power_flow.plausibility.vmin_warn must be finite and non-negative (0 switches the check off); got $(vmin_warn)."))
  return PowerFlowPlausibilityConfig(vmin_warn = vmin_warn)
end

function DcPowerFlowConfig(raw::AbstractDict)
  return DcPowerFlowConfig(
    angle_reference_deg = _as_float_cfg(_raw_get(raw, "angle_reference_deg", 0.0)),
    ignore_out_of_service = _as_bool_cfg(_raw_get(raw, "ignore_out_of_service", true)),
    fallback = _as_bool_cfg(_raw_get(raw, "fallback", false)),
  )
end

function ExternalGridConfig(raw::AbstractDict)
  source = _validate_allowed_symbol("power_flow.external_grid.source", _as_symbol_cfg(_raw_get(raw, "source", :auto)), EXTERNAL_GRID_SOURCE_VALUES)
  sk = _validate_positive("power_flow.external_grid.sk_MVA", _as_float_cfg(_raw_get(raw, "sk_MVA", 2000.0)))
  rx = _validate_nonnegative("power_flow.external_grid.rx", _as_float_cfg(_raw_get(raw, "rx", 0.1)))
  return ExternalGridConfig(enabled = _as_bool_cfg(_raw_get(raw, "enabled", false)), source = source, sk_MVA = sk, rx = rx)
end

function DistributedSlackConfig(raw::AbstractDict)
  enabled = _as_bool_cfg(_raw_get(raw, "enabled", false))
  p_mode = _validate_allowed_symbol("power_flow.distributed_slack.p_mode", _as_symbol_cfg(_raw_get(raw, "p_mode", :pg_weighted)), DISTRIBUTED_SLACK_P_MODE_VALUES)
  fallback = _validate_allowed_symbol("power_flow.distributed_slack.fallback", _as_symbol_cfg(_raw_get(raw, "fallback", :error)), DISTRIBUTED_SLACK_FALLBACK_VALUES)
  weights_raw = _raw_get(raw, "weights", Dict{Any,Any}())
  # The minimal in-repo YAML reader has no flow-mapping support: an empty
  # `weights: {}` arrives as the literal string "{}", a bare `weights:` as
  # nothing/"". All of these mean "no weights"; real tables use block style.
  if weights_raw === nothing || (weights_raw isa AbstractString && strip(weights_raw) in ("", "{}"))
    weights_raw = Dict{Any,Any}()
  end
  weights_raw isa AbstractDict || throw(ArgumentError("power_flow.distributed_slack.weights must be a mapping of bus name/index to weight (block style, one `bus: weight` line per entry)."))
  weights = Dict{String,Float64}()
  for (k, v) in weights_raw
    w = _as_float_cfg(v)
    (isfinite(w) && w >= 0.0) || throw(ArgumentError("power_flow.distributed_slack.weights[$(k)] must be finite and >= 0, got $(v)."))
    weights[string(k)] = w
  end
  if enabled && p_mode === :explicit
    (!isempty(weights) && any(>(0.0), values(weights))) || throw(ArgumentError("power_flow.distributed_slack.p_mode=explicit requires non-empty weights with at least one weight > 0."))
  end
  return DistributedSlackConfig(enabled = enabled, p_mode = p_mode, respect_p_limits = _as_bool_cfg(_raw_get(raw, "respect_p_limits", true)), fallback = fallback, weights = weights)
end

function IslandPowerFlowConfig(raw::AbstractDict)
  merged = haskey(raw, "islands") || haskey(raw, :islands) ? _merged_section(raw, "islands") : raw
  return IslandPowerFlowConfig(
    enabled = _as_bool_cfg(_raw_get(merged, "enabled", true)),
    parallel_min_buses = _validate_islands_parallel_min_buses(_as_int_cfg(_raw_get(merged, "parallel_min_buses", DEFAULT_ISLANDS_PARALLEL_MIN_BUSES))),
    reference_policy = _validate_allowed_symbol("power_flow.islands.reference_policy", _as_symbol_cfg(_raw_get(merged, "reference_policy", :matpower_like)), POWERFLOW_ISLAND_REFERENCE_POLICY_VALUES),
    diagnostic_continue_after_failure = _as_bool_cfg(_raw_get(merged, "diagnostic_continue_after_failure", true)),
  )
end

function ObservabilityConfig(raw::AbstractDict)
  merged = _merged_section(raw, "observability")
  return ObservabilityConfig(
    weak_flow_sigma_mw = Float64(_validate_positive("state_estimation.observability.weak_flow_sigma_mw", _as_float_cfg(_raw_get(merged, "weak_flow_sigma_mw", 20.0)))),
    weak_vm_sigma_pu = Float64(_validate_positive("state_estimation.observability.weak_vm_sigma_pu", _as_float_cfg(_raw_get(merged, "weak_vm_sigma_pu", 0.01)))),
    weak_check_after_estimation = _as_bool_cfg(_raw_get(merged, "weak_check_after_estimation", true)),
    on_unobservable = _validate_allowed_symbol("state_estimation.observability.on_unobservable", _as_symbol_cfg(_raw_get(merged, "on_unobservable", :abort)), SE_ON_UNOBSERVABLE_VALUES),
    restore_sigma_rel = Float64(_validate_positive("state_estimation.observability.restore_sigma_rel", _as_float_cfg(_raw_get(merged, "restore_sigma_rel", 0.30)))),
    restore_vm_sigma_nominal_pu = Float64(_validate_positive("state_estimation.observability.restore_vm_sigma_nominal_pu", _as_float_cfg(_raw_get(merged, "restore_vm_sigma_nominal_pu", 0.05)))),
    placement_max_steps = Int(_validate_positive("state_estimation.observability.placement_max_steps", _as_int_cfg(_raw_get(merged, "placement_max_steps", 20)))),
  )
end

# `raw` is the merged state_estimation section. A factor below 1 would make
# an old value more trusted than the reading it replaces.
function MultiAreaConfig(raw::AbstractDict)
  section = _raw_get(raw, "multi_area", nothing)
  section === nothing || section isa AbstractDict || throw(ArgumentError("state_estimation.multi_area must be a block with the keys mode, partition, max_passes and compare_integrated; got $(repr(section))."))
  merged = _merged_section(raw, "multi_area")
  mode = _validate_allowed_symbol("state_estimation.multi_area.mode", _as_symbol_cfg(_raw_get(merged, "mode", :off)), SE_MULTI_AREA_MODE_VALUES)
  passes = Int(_validate_positive("state_estimation.multi_area.max_passes", _as_int_cfg(_raw_get(merged, "max_passes", 20))))
  return MultiAreaConfig(mode = mode, partition = string(_raw_get(merged, "partition", "bus_area")), max_passes = passes, compare_integrated = _as_bool_cfg(_raw_get(merged, "compare_integrated", true)))
end

function LastValueConfig(raw::AbstractDict)
  section = _raw_get(raw, "last_value", nothing)
  section === nothing || section isa AbstractDict || throw(ArgumentError("state_estimation.last_value must be a block with the keys enabled, max_age_min and sigma_factor; got $(repr(section))."))
  merged = _merged_section(raw, "last_value")
  age = Float64(_validate_finite_positive("state_estimation.last_value.max_age_min", _as_float_cfg(_raw_get(merged, "max_age_min", 60.0))))
  key = "state_estimation.last_value.sigma_factor"
  f = Float64(_validate_positive(key, _as_float_cfg(_raw_get(merged, "sigma_factor", 3.0))))
  (isfinite(f) && f >= 1.0) || throw(ArgumentError("$(key) must be a finite number >= 1; got $(f)."))
  return LastValueConfig(enabled = _as_bool_cfg(_raw_get(merged, "enabled", false)), max_age_min = age, sigma_factor = f)
end

# `raw` is the merged state_estimation section. A factor below 1 would make
# the substitute of an implausible voltage more trusted than the meter.
function BadDataConfig(raw::AbstractDict)
  merged = _merged_section(raw, "bad_data")
  key = "state_estimation.bad_data.substitute_sigma_factor"
  f = Float64(_validate_positive(key, _as_float_cfg(_raw_get(merged, "substitute_sigma_factor", 3.0))))
  (isfinite(f) && f >= 1.0) || throw(ArgumentError("$(key) must be a finite number >= 1; got $(f)."))
  return BadDataConfig(substitute_sigma_factor = f)
end

# `raw` is the merged state_estimation section; a scalar where the block
# belongs (`start_mode: true`) is refused with the full path
function SEStartModeConfig(raw::AbstractDict)
  section = _raw_get(raw, "start_mode", nothing)
  section === nothing || section isa AbstractDict || throw(ArgumentError("state_estimation.start_mode must be a block with the key rotate_behind_pst; got $(repr(section))."))
  merged = _merged_section(raw, "start_mode")
  return SEStartModeConfig(rotate_behind_pst = _as_bool_cfg(_raw_get(merged, "rotate_behind_pst", false)))
end

# `raw` is the merged state_estimation section. A scalar where the block
# belongs (`tap_estimation: true`, the shape of the Web UI checkbox) is
# refused with the full path; `_raw_section` would name only "tap_estimation".
function TapEstimationConfig(raw::AbstractDict)
  section = _raw_get(raw, "tap_estimation", nothing)
  section === nothing || section isa AbstractDict || throw(ArgumentError("state_estimation.tap_estimation must be a block with the keys enabled, fallback, impedance_correction, exclude and include_machine_transformers; got $(repr(section))."))
  merged = _merged_section(raw, "tap_estimation")
  key = "state_estimation.tap_estimation.impedance_correction"
  return TapEstimationConfig(
    enabled = _as_bool_cfg(_raw_get(merged, "enabled", true)),
    fallback = _as_bool_cfg(_raw_get(merged, "fallback", true)),
    impedance_correction = _validate_allowed_symbol(key, _as_symbol_cfg(_raw_get(merged, "impedance_correction", :auto)), STATE_ESTIMATION_TAP_IMPEDANCE_CORRECTION_VALUES),
    # a YAML list, or one string with ";" between the entries (a dotted
    # override); the same reader as powsybl_import.slack_ids
    exclude = _powsybl_id_list(_raw_get(merged, "exclude", nothing)),
    include_machine_transformers = _as_bool_cfg(_raw_get(merged, "include_machine_transformers", false)),
  )
end

function StateEstimationConfig(raw::AbstractDict)
  merged = _merged_section(raw, "state_estimation")
  if haskey(merged, "sparse") || haskey(merged, :sparse)
    throw(ArgumentError("state_estimation.sparse is obsolete and no longer configurable. Sparse matrices are mandatory."))
  end
  # robust-mode precedence: an explicit robust_mode wins; otherwise the
  # legacy Bool `robust: true` selects the staged modification
  se_robust = _as_bool_cfg(_raw_get(merged, "robust", false))
  se_robust_mode_raw = _raw_get(merged, "robust_mode", nothing)
  se_robust_mode = se_robust_mode_raw === nothing ? (se_robust ? :staged : :off) : _validate_allowed_symbol("state_estimation.robust_mode", _as_symbol_cfg(se_robust_mode_raw), STATE_ESTIMATION_ROBUST_MODE_VALUES)
  se_robust_k1 = Float64(_validate_positive("state_estimation.robust_k1", _as_float_cfg(_raw_get(merged, "robust_k1", 3.0))))
  se_robust_k2 = Float64(_validate_positive("state_estimation.robust_k2", _as_float_cfg(_raw_get(merged, "robust_k2", 6.0))))
  se_robust_k2 >= se_robust_k1 || throw(ArgumentError("state_estimation.robust_k2 must be >= robust_k1 (got k1=$(se_robust_k1), k2=$(se_robust_k2))."))
  return StateEstimationConfig(
    enabled = _as_bool_cfg(_raw_get(merged, "enabled", true)),
    method = _validate_allowed_symbol("state_estimation.method", _as_symbol_cfg(_raw_get(merged, "method", :wls)), STATE_ESTIMATION_METHOD_VALUES),
    tol = _validate_positive("state_estimation.tol", _as_float_cfg(_raw_get(merged, "tol", 1.0e-6))),
    max_iter = _as_int_cfg(_raw_get(merged, "max_iter", 50)),
    flatstart = _as_bool_cfg(_raw_get(merged, "flatstart", true)),
    start_ladder = _as_bool_cfg(_raw_get(merged, "start_ladder", true)),
    start_mode = SEStartModeConfig(merged),
    jac_eps = _validate_positive("state_estimation.jac_eps", _as_float_cfg(_raw_get(merged, "jac_eps", 1.0e-6))),
    update_net = _as_bool_cfg(_raw_get(merged, "update_net", true)),
    pmu_ref_offset = _validate_allowed_symbol("state_estimation.pmu_ref_offset", _as_symbol_cfg(_raw_get(merged, "pmu_ref_offset", :auto)), STATE_ESTIMATION_PMU_REF_OFFSET_VALUES),
    imag_activation_iteration = Int(_validate_positive("state_estimation.imag_activation_iteration", _as_int_cfg(_raw_get(merged, "imag_activation_iteration", 2)))),
    report_residual_correlation = _as_bool_cfg(_raw_get(merged, "report_residual_correlation", true)),
    update_shunts = _as_bool_cfg(_raw_get(merged, "update_shunts", true)),
    update_taps = _as_bool_cfg(_raw_get(merged, "update_taps", false)),
    measurement_table = _as_bool_cfg(_raw_get(merged, "measurement_table", true)),
    zero_injection = _validate_allowed_symbol("state_estimation.zero_injection", _as_symbol_cfg(_raw_get(merged, "zero_injection", :on)), STATE_ESTIMATION_ZERO_INJECTION_VALUES),
    zero_injection_sigma_mva = _validate_finite_positive("state_estimation.zero_injection_sigma_mva", _as_float_cfg(_raw_get(merged, "zero_injection_sigma_mva", ZERO_INJECTION_SIGMA))),
    sigma_by_voltage_level = _parse_sigma_by_voltage_level(_raw_get(merged, "sigma_by_voltage_level", nothing)),
    robust = se_robust,
    robust_start_iteration = Int(_validate_positive("state_estimation.robust_start_iteration", _as_int_cfg(_raw_get(merged, "robust_start_iteration", 3)))),
    k_eliminate = Float64(_validate_positive("state_estimation.k_eliminate", _as_float_cfg(_raw_get(merged, "k_eliminate", 3.0)))),
    robust_mode = se_robust_mode,
    robust_k1 = se_robust_k1,
    robust_k2 = se_robust_k2,
    k_suppress = Float64(_validate_positive("state_estimation.k_suppress", _as_float_cfg(_raw_get(merged, "k_suppress", 4.0)))),
    suppression_sigma = Float64(_validate_positive("state_estimation.suppression_sigma", _as_float_cfg(_raw_get(merged, "suppression_sigma", 2000.0)))),
    max_eliminations = Int(_validate_nonnegative("state_estimation.max_eliminations", _as_int_cfg(_raw_get(merged, "max_eliminations", 5)))),
    rank_tol_factor = Float64(_validate_positive("state_estimation.rank_tol_factor", _as_float_cfg(_raw_get(merged, "rank_tol_factor", 10.0)))),
    takahashi_min_states = Int(_validate_positive("state_estimation.takahashi_min_states", _as_int_cfg(_raw_get(merged, "takahashi_min_states", 200)))),
    linear_solver = _validate_allowed_symbol("state_estimation.linear_solver", _as_symbol_cfg(_raw_get(merged, "linear_solver", :umfpack)), STATE_ESTIMATION_LINEAR_SOLVER_VALUES),
    symmetric_gain = _as_bool_cfg(_raw_get(merged, "symmetric_gain", false)),
    criticality_method = _validate_allowed_symbol("state_estimation.criticality_method", _as_symbol_cfg(_raw_get(merged, "criticality_method", :omega)), [:omega, :rank]),
    rank_method = _validate_allowed_symbol("state_estimation.rank_method", _as_symbol_cfg(_raw_get(merged, "rank_method", :decomposition)), (:decomposition, :pivots)),
    ia_current_floor_A = Float64(_validate_positive("state_estimation.ia_current_floor_A", _as_float_cfg(_raw_get(merged, "ia_current_floor_A", 10.0)))),
    ia_gate_freeze_iteration = Int(_validate_nonnegative("state_estimation.ia_gate_freeze_iteration", _as_int_cfg(_raw_get(merged, "ia_gate_freeze_iteration", 8)))),
    topology_precheck = _as_bool_cfg(_raw_get(merged, "topology_precheck", true)),
    topology_open_flow_k = Float64(_validate_positive("state_estimation.topology_open_flow_k", _as_float_cfg(_raw_get(merged, "topology_open_flow_k", 4.0)))),
    topology_dead_flow_k = Float64(_validate_positive("state_estimation.topology_dead_flow_k", _as_float_cfg(_raw_get(merged, "topology_dead_flow_k", 4.0)))),
    topology_voltage_k = Float64(_validate_positive("state_estimation.topology_voltage_k", _as_float_cfg(_raw_get(merged, "topology_voltage_k", 4.0)))),
    topology_kcl_k = Float64(_validate_positive("state_estimation.topology_kcl_k", _as_float_cfg(_raw_get(merged, "topology_kcl_k", 4.0)))),
    topology_cluster_min = Int(_validate_positive("state_estimation.topology_cluster_min", _as_int_cfg(_raw_get(merged, "topology_cluster_min", 3)))),
    observability = ObservabilityConfig(merged),
    tap_estimation = TapEstimationConfig(merged),
    bad_data = BadDataConfig(merged),
    last_value = LastValueConfig(merged),
    multi_area = MultiAreaConfig(merged),
  )
end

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
  )
end

# slack_ids arrives as a YAML list or, from a dotted override, as one
# string with ";" between the ids
function _powsybl_id_list(x)::Vector{String}
  x === nothing && return String[]
  x isa AbstractVector && return String[strip(_as_string_cfg(item)) for item in x if !isempty(strip(_as_string_cfg(item)))]
  text = strip(_as_string_cfg(x))
  isempty(text) && return String[]
  return String[strip(part) for part in split(text, ';') if !isempty(strip(part))]
end

function PowsyblImportConfig(raw::AbstractDict)
  merged = _merged_section(raw, "powsybl")
  return PowsyblImportConfig(
    base_mva = _validate_positive("powsybl_import.base_mva", _as_float_cfg(_raw_get(merged, "base_mva", 100.0))),
    hvdc_mode = _validate_allowed_symbol("powsybl_import.hvdc_mode", _as_symbol_cfg(_raw_get(merged, "hvdc_mode", :fixed_injection)), POWSYBL_HVDC_MODE_VALUES),
    slack_ids = _powsybl_id_list(_raw_get(merged, "slack_ids", nothing)),
    multi_slack = _as_bool_cfg(_raw_get(merged, "multi_slack", true)),
    remote_regulation = _validate_allowed_symbol("powsybl_import.remote_regulation", _as_symbol_cfg(_raw_get(merged, "remote_regulation", :remote)), POWSYBL_REMOTE_REGULATION_VALUES),
  )
end

function ShortCircuitConfig(raw::AbstractDict)
  merged = _merged_section(raw, "short_circuit")
  c = _as_float_cfg(_raw_get(merged, "c_factor", 0.0))
  # 0.0 is the "use the IEC 60909-0 Table 1 defaults" sentinel; a real
  # override must stay within the physically sensible band around 1.0.
  (c == 0.0 || (isfinite(c) && 0.5 <= c <= 1.2)) || throw(ArgumentError("short_circuit.c_factor must be 0 (automatic IEC 60909-0 Table 1) or within [0.5, 1.2]; got $(c)."))
  # 0.0 is "off" (no converter current without maxIFault); anything else
  # is a multiple of the rated current and must be a finite positive number
  f = _as_float_cfg(_raw_get(merged, "converter_current_factor", 0.0))
  (f == 0.0 || (isfinite(f) && f > 0.0)) || throw(ArgumentError("short_circuit.converter_current_factor must be 0 (off) or a positive multiple of the converter rated current; got $(f)."))
  return ShortCircuitConfig(
    c_factor = c,
    converter_current_factor = f,
    sweep_method = _validate_allowed_symbol("short_circuit.sweep_method", _as_symbol_cfg(_raw_get(merged, "sweep_method", :auto)), SHORT_CIRCUIT_SWEEP_METHOD_VALUES),
    takahashi_min_buses = Int(_validate_positive("short_circuit.takahashi_min_buses", _as_int_cfg(_raw_get(merged, "takahashi_min_buses", 50)))),
  )
end

function MatpowerImportConfig(raw::AbstractDict)
  merged = _merged_section(raw, "matpower")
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
  )
end

function ModelConfig(raw::AbstractDict)
  merged = _merged_section(raw, "model")
  return ModelConfig(
    bus_shunt_model = _validate_allowed_symbol("model.bus_shunt_model", _as_symbol_cfg(_raw_get(merged, "bus_shunt_model", :admittance)), MATPOWER_BUS_SHUNT_MODEL_VALUES),
    tap_changer_model = _validate_allowed_symbol("model.tap_changer_model", _as_symbol_cfg(_raw_get(merged, "tap_changer_model", :ideal)), TRANSFORMER_TAP_CHANGER_MODEL_VALUES),
    auto_profile = _validate_allowed_symbol("model.auto_profile", _as_auto_profile_symbol_cfg(_raw_get(merged, "auto_profile", :off)), MATPOWER_AUTO_PROFILE_VALUES),
    auto_profile_log = _as_bool_cfg(_raw_get(merged, "auto_profile_log", true)),
    auto_profile_max_fit_pu = _validate_nonnegative("model.auto_profile_max_fit_pu", _as_float_cfg(_raw_get(merged, "auto_profile_max_fit_pu", 0.1))),
    preallocate_network = _validate_allowed_symbol("model.preallocate_network", _as_symbol_cfg(_raw_get(merged, "preallocate_network", :auto)), [:off, :on, :auto]),
    preallocate_min_buses = _as_int_cfg(_raw_get(merged, "preallocate_min_buses", 500)),
    nominal_frequency_hz = _validate_positive("model.nominal_frequency_hz", _as_float_cfg(_raw_get(merged, "nominal_frequency_hz", 50.0))),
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

function PerformanceConfig(raw::AbstractDict)
  merged = _merged_section(raw, "performance")
  return PerformanceConfig(
    enabled = _as_bool_cfg(_raw_get(merged, "enabled", _raw_get(merged, "performance_enabled", false))),
    level = _validate_allowed_symbol("performance.level", _as_symbol_cfg(_raw_get(merged, "level", _raw_get(merged, "performance_level", :summary))), PERFORMANCE_LEVEL_VALUES),
    print_to_console = _as_bool_cfg(_raw_get(merged, "print_to_console", _raw_get(merged, "performance_print_to_console", true))),
    write_to_logfile = _as_bool_cfg(_raw_get(merged, "write_to_logfile", _raw_get(merged, "performance_write_to_logfile", true))),
    show_allocations = _as_bool_cfg(_raw_get(merged, "show_allocations", _raw_get(merged, "performance_show_allocations", false))),
    show_iteration_table = _as_bool_cfg(_raw_get(merged, "show_iteration_table", _raw_get(merged, "performance_show_iteration_table", false))),
    compact_logging = _as_bool_cfg(_raw_get(merged, "compact_logging", _raw_get(merged, "performance_compact_logging", true))),
    representative_warmup_runs = _as_int_cfg(_raw_get(merged, "representative_warmup_runs", 0)),
    compare_cold_warm = _as_bool_cfg(_raw_get(merged, "compare_cold_warm", false)),
    skip_reference_comparison = _as_bool_cfg(_raw_get(merged, "skip_reference_comparison", _raw_get(merged, "performance_skip_reference_comparison", false))),
    skip_expensive_diagnostics = _as_bool_cfg(_raw_get(merged, "skip_expensive_diagnostics", _raw_get(merged, "performance_skip_expensive_diagnostics", true))),
    skip_branch_neighborhood_report = _as_bool_cfg(_raw_get(merged, "skip_branch_neighborhood_report", _raw_get(merged, "performance_skip_branch_neighborhood_report", true))),
    max_diagnostic_rows = _as_int_cfg(_raw_get(merged, "max_diagnostic_rows", _raw_get(merged, "performance_max_diagnostic_rows", 25))),
  )
end

function ParallelRuntimeConfig(raw::AbstractDict)
  max_tasks = _as_string_cfg(_raw_get(raw, "max_tasks", "auto"))
  normalized = lowercase(strip(max_tasks))
  if normalized != "auto"
    parsed = tryparse(Int, normalized)
    (parsed !== nothing && parsed >= 1) || throw(ArgumentError("runtime.parallel.max_tasks must be \"auto\" or a positive integer string, got $(repr(max_tasks))."))
  end
  min_work_items = _as_int_cfg(_raw_get(raw, "min_work_items", 4))
  min_work_items >= 1 || throw(ArgumentError("runtime.parallel.min_work_items must be >= 1, got $(min_work_items)."))
  executor = lowercase(strip(_as_string_cfg(_raw_get(raw, "executor", "auto"))))
  executor in ("auto", "threads", "processes") || throw(ArgumentError("runtime.parallel.executor must be auto, threads or processes, got $(repr(executor))."))
  max_processes = lowercase(strip(_as_string_cfg(_raw_get(raw, "max_processes", "auto"))))
  if max_processes != "auto"
    parsed = tryparse(Int, max_processes)
    (parsed !== nothing && parsed >= 1) || throw(ArgumentError("runtime.parallel.max_processes must be \"auto\" or a positive integer string, got $(repr(max_processes))."))
  end
  return ParallelRuntimeConfig(enabled = _as_bool_cfg(_raw_get(raw, "enabled", true)), max_tasks = normalized == "auto" ? "auto" : normalized, min_work_items = min_work_items, executor = executor, max_processes = max_processes)
end

function GcPauseConfig(raw::AbstractDict)
  limit = lowercase(strip(_as_string_cfg(_raw_get(raw, "max_resident_gb", "auto"))))
  if limit != "auto"
    parsed = tryparse(Float64, limit)
    (parsed !== nothing && isfinite(parsed) && parsed >= 0) || throw(ArgumentError("runtime.gc_pause.max_resident_gb must be \"auto\" or a number >= 0, got $(repr(limit))."))
  end
  return GcPauseConfig(enabled = _as_bool_cfg(_raw_get(raw, "enabled", true)), max_resident_gb = limit)
end

function RuntimeConfig(raw::AbstractDict)
  merged = _merged_section(raw, "runtime")
  parallel_raw = _raw_get(merged, "parallel", Dict{String,Any}())
  parallel_raw isa AbstractDict || throw(ArgumentError("runtime.parallel must be a mapping (enabled/max_tasks/min_work_items/executor/max_processes)."))
  gc_raw = _raw_get(merged, "gc_pause", Dict{String,Any}())
  gc_raw isa AbstractDict || throw(ArgumentError("runtime.gc_pause must be a mapping (enabled/max_resident_gb)."))
  return RuntimeConfig(
    julia_threads = _as_string_cfg(_raw_get(merged, "julia_threads", "keep")),
    blas_threads = _as_string_cfg(_raw_get(merged, "blas_threads", "keep")),
    print_thread_config = _as_bool_cfg(_raw_get(merged, "print_thread_config", true)),
    case = strip(_as_string_cfg(_raw_get(merged, "case", ""))),
    cases = _as_string_vector_cfg(_raw_get(merged, "cases", String[])),
    casefile = _as_string_cfg(_raw_get(merged, "casefile", "")),
    case_name = _as_string_cfg(_raw_get(merged, "case_name", "")),
    case_source = _as_string_cfg(_raw_get(merged, "case_source", "")),
    configured_default_casefile = _as_string_cfg(_raw_get(merged, "configured_default_casefile", "")),
    parallel = ParallelRuntimeConfig(parallel_raw),
    gc_pause = GcPauseConfig(gc_raw),
  )
end

function BenchmarkConfig(raw::AbstractDict)
  merged = _merged_section(raw, "benchmark")
  methods = _as_symbol_vector_cfg(_raw_get(merged, "methods", [:rectangular]))
  for method in methods
    _validate_rectangular_powerflow_options(method = method, sparse = true)
  end
  return BenchmarkConfig(
    enabled = _as_bool_cfg(_raw_get(merged, "enabled", true)),
    methods = methods,
    seconds = _validate_positive("benchmark.seconds", _as_float_cfg(_raw_get(merged, "seconds", 2.0))),
    samples = _as_int_cfg(_raw_get(merged, "samples", 30)),
    show_once = _as_bool_cfg(_raw_get(merged, "show_once", false)),
    show_once_output = _validate_allowed_symbol("benchmark.show_once_output", _as_symbol_cfg(_raw_get(merged, "show_once_output", :classic)), BENCHMARK_SHOW_ONCE_OUTPUT_VALUES),
    show_once_max_nodes = _as_int_cfg(_raw_get(merged, "show_once_max_nodes", 0)),
  )
end

function ContingencyConfig(raw::AbstractDict)
  merged = _merged_section(raw, "contingency")
  ladder = _as_symbol_vector_cfg(_raw_get(merged, "rescue_ladder", [:warm]))
  # validate the ladder the same way the runContingencies! keyword does
  # (non-empty, allowed stages only, no duplicates)
  ladder = _validate_contingency_ladder(ladder; context = "contingency.rescue_ladder")
  screening = _raw_section(merged, "screening")
  mode = _validate_allowed_symbol("contingency.screening.mode", _as_symbol_cfg(_raw_get(screening, "mode", :off)), CONTINGENCY_SCREENING_MODE_VALUES)
  margin = _as_float_cfg(_raw_get(screening, "margin_pct", 10.0))
  (isfinite(margin) && margin >= 0.0) || throw(ArgumentError("contingency.screening.margin_pct must be a finite value >= 0; got $(margin)."))
  warm = _as_bool_cfg(_raw_get(merged, "warm_active_set", true))
  cold_check = _as_bool_cfg(_raw_get(merged, "warm_cold_check", false))
  cold_margin = _as_float_cfg(_raw_get(merged, "warm_cold_check_margin_pu", DEFAULT_WARM_COLD_CHECK_MARGIN_PU))
  (isfinite(cold_margin) && cold_margin >= 0.0) || throw(ArgumentError("contingency.warm_cold_check_margin_pu must be a finite value >= 0; got $(cold_margin)."))
  max_iter = _as_int_cfg(_raw_get(merged, "max_iter", 30))
  max_iter >= 1 || throw(ArgumentError("contingency.max_iter must be >= 1; got $(max_iter)."))
  return ContingencyConfig(rescue_ladder = ladder, max_iter = max_iter, screening_mode = mode, screening_margin_pct = margin, warm_active_set = warm, warm_cold_check = cold_check, warm_cold_check_margin_pu = cold_margin,
    events = ContingencyEventsConfig(_raw_section(merged, "events")), pairs = ContingencyPairsConfig(_raw_section(merged, "pairs")))
end

# qsts.mode is off, snapshots or sequential, qsts.base_step a step number
# from 1 (the series length is checked where the series is known); the keys
# of the sequential run: the start a name, resync and dead time counts from
# 0, the hunting window at least 3 (a pattern is three moves), the band
# finite with vm_min below vm_max, the loading limit a positive percentage;
# qsts.series.*: overlap and churn are shares in [0, 1], the gap a positive
# number of minutes; null keeps "no limit"
function QstsConfig(raw::AbstractDict)
  merged = _merged_section(raw, "qsts")
  dq = QstsConfig()
  mode = _validate_allowed_symbol("qsts.mode", _as_symbol_cfg(_raw_get(merged, "mode", dq.mode)), QSTS_MODE_VALUES)
  base_step = _as_int_cfg(_raw_get(merged, "base_step", dq.base_step))
  base_step >= 1 || throw(ArgumentError("qsts.base_step must be >= 1; got $(base_step)."))
  snapshot_controls = _as_bool_cfg(_raw_get(merged, "snapshot_controls", dq.snapshot_controls))
  sequential_start = _validate_allowed_symbol("qsts.sequential_start", _as_symbol_cfg(_raw_get(merged, "sequential_start", dq.sequential_start)), QSTS_SEQUENTIAL_START_VALUES)
  resync_every = _as_int_cfg(_raw_get(merged, "resync_every", dq.resync_every))
  resync_every >= 0 || throw(ArgumentError("qsts.resync_every must be >= 0 (0 resyncs step 1 only); got $(resync_every)."))
  dead_time_steps = _as_int_cfg(_raw_get(merged, "dead_time_steps", dq.dead_time_steps))
  dead_time_steps >= 0 || throw(ArgumentError("qsts.dead_time_steps must be >= 0 (0 is no dead time); got $(dead_time_steps)."))
  hunting_window = _as_int_cfg(_raw_get(merged, "hunting_window", dq.hunting_window))
  hunting_window >= 3 || throw(ArgumentError("qsts.hunting_window must be >= 3 (a hunting pattern is three moves); got $(hunting_window)."))
  vm_min = Float64(_as_float_cfg(_raw_get(merged, "vm_min_pu", dq.vm_min_pu)))
  vm_max = Float64(_as_float_cfg(_raw_get(merged, "vm_max_pu", dq.vm_max_pu)))
  (isfinite(vm_min) && vm_min > 0.0) || throw(ArgumentError("qsts.vm_min_pu must be a finite value > 0; got $(vm_min)."))
  (isfinite(vm_max) && vm_max > vm_min) || throw(ArgumentError("qsts.vm_max_pu must be finite and above qsts.vm_min_pu = $(vm_min); got $(vm_max)."))
  loading_max = Float64(_as_float_cfg(_raw_get(merged, "loading_max_pct", dq.loading_max_pct)))
  (isfinite(loading_max) && loading_max > 0.0) || throw(ArgumentError("qsts.loading_max_pct must be a finite percentage > 0; got $(loading_max)."))
  series = _raw_section(merged, "series")
  d = QstsSeriesConfig()
  overlap = Float64(_as_float_cfg(_raw_get(series, "min_structural_overlap", d.min_structural_overlap)))
  0.0 <= overlap <= 1.0 || throw(ArgumentError("qsts.series.min_structural_overlap must be in [0, 1]; got $(overlap)."))
  churn_raw = _raw_get(series, "max_injection_churn", nothing)
  churn = churn_raw === nothing ? nothing : Float64(_as_float_cfg(churn_raw))
  (churn === nothing || 0.0 <= churn <= 1.0) || throw(ArgumentError("qsts.series.max_injection_churn must be in [0, 1] or null; got $(churn)."))
  gap_raw = _raw_get(series, "max_gap", nothing)
  gap = gap_raw === nothing ? nothing : Float64(_as_float_cfg(gap_raw))
  (gap === nothing || (isfinite(gap) && gap > 0.0)) || throw(ArgumentError("qsts.series.max_gap must be a positive number of minutes or null; got $(gap)."))
  return QstsConfig(mode = mode, base_step = base_step, snapshot_controls = snapshot_controls, sequential_start = sequential_start, resync_every = resync_every,
                    dead_time_steps = dead_time_steps, hunting_window = hunting_window, vm_min_pu = vm_min, vm_max_pu = vm_max, loading_max_pct = loading_max,
                    series = QstsSeriesConfig(min_structural_overlap = overlap, max_injection_churn = churn, max_gap = gap))
end

# contingency.events.*: the defaults live in the struct, read once here
function ContingencyEventsConfig(raw::AbstractDict)
  d = ContingencyEventsConfig()
  pattern = String(_as_string_cfg(_raw_get(raw, "name_stem_pattern", d.name_stem_pattern)))
  try
    Regex(pattern)
  catch err
    # the expected failure: a pattern the regex compiler rejects
    err isa ErrorException || rethrow()
    throw(ArgumentError("contingency.events.name_stem_pattern is not a valid regular expression: $(sprint(showerror, err))"))
  end
  return ContingencyEventsConfig(
    enabled = _as_bool_cfg(_raw_get(raw, "enabled", d.enabled)),
    double_circuits = _as_bool_cfg(_raw_get(raw, "double_circuits", d.double_circuits)),
    busbars = _as_bool_cfg(_raw_get(raw, "busbars", d.busbars)),
    substations = _as_bool_cfg(_raw_get(raw, "substations", d.substations)),
    links = _as_bool_cfg(_raw_get(raw, "links", d.links)),
    name_groups = _as_bool_cfg(_raw_get(raw, "name_groups", d.name_groups)),
    name_stem_pattern = pattern,
    max_members = Int(_validate_positive("contingency.events.max_members", _as_int_cfg(_raw_get(raw, "max_members", d.max_members)))),
  )
end

# contingency.pairs.*: the defaults live in the struct, read once here
function ContingencyPairsConfig(raw::AbstractDict)
  d = ContingencyPairsConfig()
  return ContingencyPairsConfig(
    enabled = _as_bool_cfg(_raw_get(raw, "enabled", d.enabled)),
    rule = _validate_allowed_symbol("contingency.pairs.rule", _as_symbol_cfg(_raw_get(raw, "rule", d.rule)), CONTINGENCY_PAIR_RULE_VALUES),
    max_pairs = Int(_validate_positive("contingency.pairs.max_pairs", _as_int_cfg(_raw_get(raw, "max_pairs", d.max_pairs)))),
  )
end

# The deprecated diagnostics.* duplicates of output.* are warned about (and
# ignored) once, in `_validate_known_config_keys`, see
# `_DEPRECATED_CONFIG_KEYS`. This constructor only reads the surviving key.
function DiagnosticsConfig(raw::AbstractDict)
  merged = _merged_section(raw, "diagnostics")
  return DiagnosticsConfig(log_effective_config = _as_bool_cfg(_raw_get(merged, "log_effective_config", false)))
end

_output_nonnegative_or_default(value::Integer, default::Integer) = value < 0 ? default : value
_output_positive_or_default(value::Integer, default::Integer) = value <= 0 ? default : value

function OutputConfig(raw::AbstractDict)
  merged = _merged_section(raw, "output")
  return OutputConfig(
    console_summary = _as_bool_cfg(_raw_get(merged, "console_summary", true)),
    console_live = _as_bool_cfg(_raw_get(merged, "console_live", false)),
    console_auto_profile = _validate_allowed_symbol("output.console_auto_profile", _as_symbol_cfg(_raw_get(merged, "console_auto_profile", :compact)), OUTPUT_CONSOLE_AUTO_PROFILE_VALUES),
    console_diagnostics = _validate_allowed_symbol("output.console_diagnostics", _as_symbol_cfg(_raw_get(merged, "console_diagnostics", :compact)), OUTPUT_CONSOLE_DIAGNOSTICS_VALUES),
    console_q_limit_events = _validate_allowed_symbol("output.console_q_limit_events", _as_symbol_cfg(_raw_get(merged, "console_q_limit_events", :summary)), OUTPUT_CONSOLE_Q_LIMIT_EVENTS_VALUES),
    console_max_rows = _as_int_cfg(_raw_get(merged, "console_max_rows", 100)),
    logfile_results = _validate_allowed_symbol("output.logfile_results", _as_symbol_cfg(_raw_get(merged, "logfile_results", :off)), OUTPUT_LOGFILE_RESULTS_VALUES),
    result_table_max_rows = _as_int_cfg(_raw_get(merged, "result_table_max_rows", 200)),
    result_table_large_case_threshold_buses = _as_int_cfg(_raw_get(merged, "result_table_large_case_threshold_buses", 1000)),
    result_table_large_case_mode = _validate_allowed_symbol("output.result_table_large_case_mode", _as_symbol_cfg(_raw_get(merged, "result_table_large_case_mode", :summary)), OUTPUT_RESULT_TABLE_LARGE_CASE_MODE_VALUES),
    detailed_result_csv_write_mode = _validate_allowed_symbol("output.detailed_result_csv_write_mode", _as_symbol_cfg(_raw_get(merged, "detailed_result_csv_write_mode", :auto)), OUTPUT_DETAILED_RESULT_CSV_WRITE_MODE_VALUES),
    detailed_result_csv_exporter = _validate_allowed_symbol("output.detailed_result_csv_exporter", _as_symbol_cfg(_raw_get(merged, "detailed_result_csv_exporter", :auto)), OUTPUT_DETAILED_RESULT_CSV_EXPORTER_VALUES),
    detailed_result_csv_direct_threshold_buses = _output_positive_or_default(_as_int_cfg(_raw_get(merged, "detailed_result_csv_direct_threshold_buses", 10_000)), 10_000),
    detailed_result_csv_buffer_initial_bytes = _output_nonnegative_or_default(_as_int_cfg(_raw_get(merged, "detailed_result_csv_buffer_initial_bytes", 8 * 1024 * 1024)), 8 * 1024 * 1024),
    detailed_result_csv_buffer_max_bytes = _output_positive_or_default(_as_int_cfg(_raw_get(merged, "detailed_result_csv_buffer_max_bytes", 64 * 1024 * 1024)), 64 * 1024 * 1024),
    detailed_result_csv_streaming_threshold_rows = _output_positive_or_default(_as_int_cfg(_raw_get(merged, "detailed_result_csv_streaming_threshold_rows", 100_000)), 100_000),
    logfile_diagnostics = _validate_allowed_symbol("output.logfile_diagnostics", _as_symbol_cfg(_raw_get(merged, "logfile_diagnostics", :compact)), OUTPUT_LOGFILE_DIAGNOSTICS_VALUES),
    logfile_performance = _validate_allowed_symbol("output.logfile_performance", _as_symbol_cfg(_raw_get(merged, "logfile_performance", :compact)), OUTPUT_LOGFILE_PERFORMANCE_VALUES),
    logfile_warnings = _validate_allowed_symbol("output.logfile_warnings", _as_symbol_cfg(_raw_get(merged, "logfile_warnings", :table)), OUTPUT_LOGFILE_WARNINGS_VALUES),
    startup_latency_hint = _as_bool_cfg(_raw_get(merged, "startup_latency_hint", true)),
    # `detailed_result_csv_format` under `output.` is the pre-#376 key name;
    # accepted here as a deprecated alias so an existing config file keeps
    # working. `csv_format` wins if both are set.
    csv_format = _validate_allowed_symbol(
      "output.csv_format",
      _as_symbol_cfg(_raw_get(merged, "csv_format", _raw_get(merged, "detailed_result_csv_format", :auto))),
      OUTPUT_CSV_FORMAT_VALUES,
    ),
    export_significant_digits = _validate_export_significant_digits(_as_int_cfg(_raw_get(merged, "export_significant_digits", 0))),
  )
end

function ControlConfig(raw::AbstractDict)
  merged = _merged_section(raw, "control")
  # Named-mapping schema (issue #305): controllers is a mapping of
  # name => {type, kwargs}. Normalization also accepts the empty "{}"
  # placeholder and pre-normalized vectors; structural validation (known
  # type, allowed keys, required keys) happens here at load time so a bad
  # declaration fails before any solve. Network references are validated
  # at apply time by applyConfiguredControllers!.
  controllers = _normalize_controller_entries(_raw_get(merged, "controllers", nothing))
  _validate_controller_entries(controllers)
  return ControlConfig(
    enabled = _as_bool_cfg(_raw_get(merged, "enabled", true)),
    max_outer_iterations = _as_int_cfg(_raw_get(merged, "max_outer_iterations", 20)),
    trace = _as_bool_cfg(_raw_get(merged, "trace", true)),
    log_iterations = _as_bool_cfg(_raw_get(merged, "log_iterations", true)),
    stop_on_pf_failure = _as_bool_cfg(_raw_get(merged, "stop_on_pf_failure", true)),
    verbose_passes = _as_bool_cfg(_raw_get(merged, "verbose_passes", false)),
    controllers = Any[controllers...],
  )
end

function WebUIConfig(raw::AbstractDict)
  merged = _merged_section(raw, "webui")
  return WebUIConfig(
    show_case_settings_notice = _as_bool_cfg(_raw_get(merged, "show_case_settings_notice", true)),
    operation_log_retention_days = Int(_validate_nonnegative("webui.operation_log_retention_days", _as_int_cfg(_raw_get(merged, "operation_log_retention_days", 10)))),
    docs_base_url = String(_as_string_cfg(_raw_get(merged, "docs_base_url", "https://welthulk.github.io/Sparlectra.jl/"))),
    window_width = Int(_validate_positive("webui.window_width", _as_int_cfg(_raw_get(merged, "window_width", 1500)))),
    window_height = Int(_validate_positive("webui.window_height", _as_int_cfg(_raw_get(merged, "window_height", 950)))),
    window_x = _as_optional_int_cfg(_raw_get(merged, "window_x", nothing)),
    window_y = _as_optional_int_cfg(_raw_get(merged, "window_y", nothing)),
    remote_mode = _validate_allowed_symbol("webui.remote_mode", _as_symbol_cfg(_raw_get(merged, "remote_mode", :ssh)), WEBUI_REMOTE_MODES),
    remote_bind_address = _validate_webui_bind_address(_raw_get(merged, "remote_bind_address", "0.0.0.0")),
    remote_port = _validate_webui_port("webui.remote_port", _as_int_cfg(_raw_get(merged, "remote_port", 8080))),
    remote_access_token = _validate_webui_access_token(_raw_get(merged, "remote_access_token", nothing)),
    remote_ssh_require_token = _as_bool_cfg(_raw_get(merged, "remote_ssh_require_token", false)),
  )
end

# The address syntax is checked when the server binds (the application owns
# the socket layer); here an empty value is refused, and a value that is not
# text: the YAML reader takes an unquoted ::1 or :: for a Symbol (":1", ":").
# The message shows such a Symbol as written in the file (::1), not as its
# repr (:(:) for ::).
function _validate_webui_bind_address(x)::String
  shown = x isa Symbol ? string(":", x) : repr(x)
  x === nothing || x isa AbstractString || throw(ArgumentError("webui.remote_bind_address must be text, the configuration gives a value of type $(typeof(x)) ($(shown)). Write the address in quotes, for example remote_bind_address: \"::1\": an unquoted ::1 or :: is not read as text."))
  address = x === nothing ? "" : strip(x)
  isempty(address) && throw(ArgumentError("webui.remote_bind_address must not be empty; use 0.0.0.0 for every interface or the address of one."))
  return String(address)
end

function _validate_webui_port(name::AbstractString, port::Int)::Int
  1 <= port <= 65535 || throw(ArgumentError("$(name) must be between 1 and 65535; got $(port)."))
  return port
end

function SparlectraConfig(raw::AbstractDict)
  return SparlectraConfig(
    powerflow = PowerFlowConfig(raw),
    state_estimation = StateEstimationConfig(raw),
    matpower = MatpowerImportConfig(raw),
    cgmes = CGMESImportConfig(raw),
    powsybl = PowsyblImportConfig(raw),
    shortcircuit = ShortCircuitConfig(raw),
    matpower_export = MatpowerExportConfig(raw),
    model = ModelConfig(raw),
    performance = PerformanceConfig(raw),
    benchmark = BenchmarkConfig(raw),
    contingency = ContingencyConfig(raw),
    qsts = QstsConfig(raw),
    runtime = RuntimeConfig(raw),
    diagnostics = DiagnosticsConfig(raw),
    output = OutputConfig(raw),
    control = ControlConfig(raw),
    webui = WebUIConfig(raw),
  )
end

"""
    _copy_sparlectra_with_user_keys(cfg, keys) -> SparlectraConfig

Attach the set of dotted keys the USER set explicitly. Kept out of the raw
configuration dictionary on purpose: anything in there is written to
`effective_config.yaml`, and a reload of that file would reject an unknown
key.
"""
function _copy_sparlectra_with_user_keys(cfg::SparlectraConfig, keys::AbstractSet{String})::SparlectraConfig
  fields = NamedTuple{fieldnames(SparlectraConfig)}(getfield.(Ref(cfg), fieldnames(SparlectraConfig)))
  return SparlectraConfig(; fields..., user_set_keys = Set{String}(keys))
end

_canonical_config_key(key::AbstractString)::String = key == "powerflow" ? "power_flow" : key == "matpower" ? "matpower_import" : String(key)

function _merge_config_overrides(raw::Dict{String,Any}, overrides::AbstractDict; prefix::String = "")
  merged = deepcopy(raw)
  for (key, value) in overrides
    skey = _canonical_config_key(_config_key(key))
    path = isempty(prefix) ? skey : string(prefix, ".", skey)
    if value isa AbstractDict && !(path in _TABLE_VALUED_CONFIG_KEYS)
      section = get!(merged, skey, Dict{String,Any}())
      section isa AbstractDict || throw(ArgumentError("Cannot merge override section $(repr(skey)) into scalar value."))
      merged[skey] = _merge_config_overrides(Dict{String,Any}(String(k) => v for (k, v) in section), value; prefix = path)
    else
      merged[skey] = value
    end
  end
  return merged
end

# Free-form mapping keys: the child keys are user data (e.g. bus names), not
# configuration keys, so they are exempt from unknown-key validation. The
# default file keeps a scalar "{}" placeholder because the minimal YAML
# reader has no flow-mapping support.
const _FREEFORM_MAPPING_CONFIG_KEYS = ("power_flow.distributed_slack.weights", "control.controllers", "state_estimation.sigma_by_voltage_level")

# Table-valued keys: the whole mapping is ONE value. Flattening stops at the
# key (a case configuration carries it as one case-scope key, not as one
# key per row and column) and an override replaces the table instead of
# merging it row by row into the template's "{}" placeholder.
const _TABLE_VALUED_CONFIG_KEYS = ("state_estimation.sigma_by_voltage_level",)

# Deprecated keys stay ACCEPTED so existing user/webui configuration files
# keep loading (a hard "unknown key" error here would brick every stored
# config that still carries them). They are ignored with a warning naming the
# replacement. The diagnostics.* entries were never-read duplicates of
# output.* (logging cleanup).
# Removed keys that are ignored WITHOUT a warning: the feature became
# always-on or went away entirely, so a leftover key in an existing
# user/webui configuration file carries no intent worth nagging about
# (output.condition_number, 0.9.7: the condition line is now printed
# unconditionally; webui.warmup, 0.10.0: the startup warm-up is gone,
# the sysimage does that work now). Without these entries every stored
# configuration carrying the key would fail to load with "unknown key".
# powsybl_import.python_exe, 0.20.0: the PythonCall extension is gone, the
# IIDM reader needs no Python; the Web UI had written the key into every
# saved configuration and case sidecar of 0.19.0.
const _REMOVED_SILENT_CONFIG_KEYS = ("output.condition_number", "webui.warmup", "powsybl_import.python_exe")

# Removed keys that are ignored WITH a warning naming the reason, in a
# stored file as well as in an editor or override call (strict): a minor
# version must not refuse a file of the previous one.
# state_estimation.observability.enabled, 1.1.0: the key was never read, the
# observability check always runs.
const _REMOVED_WARN_CONFIG_KEYS = Dict(
  "state_estimation.observability.enabled" => "removed in 1.1.0, the observability check always runs",
)

const _DEPRECATED_CONFIG_KEYS = Dict(
  "diagnostics.console_summary" => "output.console_summary",
  "diagnostics.console_auto_profile" => "output.console_auto_profile",
  "diagnostics.console_diagnostics" => "output.console_diagnostics",
  "diagnostics.console_q_limit_events" => "output.console_q_limit_events",
  "diagnostics.console_max_rows" => "output.console_max_rows",
  "diagnostics.logfile_diagnostics" => "output.logfile_diagnostics",
)

"""
Current version of the configuration file format. Files declare theirs with
the top-level key `config_version`; a file without it reads as version 0 and
the alias tables below are applied stepwise, so old files keep loading while
only this file knows old key names.
"""
const CONFIG_VERSION_CURRENT = 1

# One alias list per version step, old dotted key => new dotted key. Applied
# in ascending order (0 => 1, later 1 => 2, ...) before unknown-key
# validation, each application warns once naming both keys. The 0 => 1 moves
# are the model-block and runtime-case moves.
const _CONFIG_ALIASES = Dict{Int,Vector{Pair{String,String}}}(
  0 => [
    "matpower_import.bus_shunt_model" => "model.bus_shunt_model",
    "matpower_import.auto_profile" => "model.auto_profile",
    "matpower_import.auto_profile_log" => "model.auto_profile_log",
    "matpower_import.preallocate_network" => "model.preallocate_network",
    "matpower_import.preallocate_min_buses" => "model.preallocate_min_buses",
    "transformer.tap_changer_model" => "model.tap_changer_model",
    "matpower_import.case" => "runtime.case",
    "matpower_import.cases" => "runtime.cases",
  ],
)

_dotted_path_parts(key::AbstractString) = String.(split(String(key), '.'))

function _dotted_config_get(raw::AbstractDict, key::AbstractString)
  current = raw
  parts = _dotted_path_parts(key)
  for (i, part) in enumerate(parts)
    current isa AbstractDict || return nothing
    haskey(current, part) || return nothing
    i == length(parts) && return current[part]
    current = current[part]
  end
  return nothing
end

function _dotted_config_set!(raw::AbstractDict, key::AbstractString, value)
  parts = _dotted_path_parts(key)
  current = raw
  for part in parts[1:end-1]
    next = get(current, part, nothing)
    if !(next isa AbstractDict)
      next = Dict{String,Any}()
      current[part] = next
    end
    current = next
  end
  current[parts[end]] = value
  return raw
end

function _dotted_config_delete!(raw::AbstractDict, key::AbstractString)
  parts = _dotted_path_parts(key)
  stack = AbstractDict[raw]
  current = raw
  for part in parts[1:end-1]
    next = get(current, part, nothing)
    next isa AbstractDict || return raw
    push!(stack, next)
    current = next
  end
  haskey(current, parts[end]) && delete!(current, parts[end])
  # drop section dicts the deletion emptied so an aliased-away section does
  # not linger as an unknown empty key
  for i in length(stack):-1:2
    isempty(stack[i]) || break
    delete!(stack[i-1], parts[i-1])
  end
  return raw
end

"""
    _config_file_version(raw, context) -> Int

The declared `config_version` of a configuration dictionary. Missing reads
as 0 with one warning (pre-versioning file); a version newer than
[`CONFIG_VERSION_CURRENT`](@ref) is an error, not a guess.
"""
function _config_file_version(raw::AbstractDict, context::AbstractString)::Int
  haskey(raw, "config_version") || begin
    # maxlog: the statement is the same for every file, and a session that
    # reads dozens of version-less files (the test suite writes one per
    # case) drowned the real output in identical warnings. The first one
    # carries the information; the rest carried only noise.
    @warn "Configuration file $(context) declares no config_version; reading it as version 0 and applying the documented key aliases. Further version-less files in this session are read the same way without repeating this." maxlog = 1
    return 0
  end
  value = raw["config_version"]
  version = value isa Integer ? Int(value) : tryparse(Int, strip(string(value)))
  version === nothing && throw(ArgumentError("config_version in $(context) must be an integer, got $(repr(value))."))
  version > CONFIG_VERSION_CURRENT && throw(ArgumentError("Configuration file $(context) declares config_version $(version); this Sparlectra reads at most $(CONFIG_VERSION_CURRENT). Update Sparlectra or lower the file version."))
  version < 0 && throw(ArgumentError("config_version in $(context) must be >= 0, got $(version)."))
  return version
end

function _validate_config_scope(raw::AbstractDict, expected::AbstractString, context::AbstractString)
  haskey(raw, "scope") || return nothing
  scope = lowercase(strip(string(raw["scope"])))
  scope == expected || throw(ArgumentError("Configuration file $(context) declares scope $(repr(scope)); expected $(repr(String(expected))) here (a case configuration belongs next to its case file, not in its place)."))
  return nothing
end

# The flat (dotted-key) twin for the deprecated `sparlectra.config` block of
# an SCF case file, which is version-less and therefore never went through
# the versioned alias pass: every alias step applies, one warning names the
# old keys, an existing new key wins over its alias. Without this a case
# exported by 0.10.x with `matpower_import.auto_profile` in the block was
# refused as "not case scope" although the key merely has a new name.
function _apply_flat_config_aliases!(out::AbstractDict, context::AbstractString)
  applied = Pair{String,String}[]
  for step in sort!(collect(keys(_CONFIG_ALIASES)))
    for (old_key, new_key) in _CONFIG_ALIASES[step]
      haskey(out, old_key) || continue
      value = pop!(out, old_key)
      haskey(out, new_key) || (out[new_key] = value)
      push!(applied, old_key => new_key)
    end
  end
  if !isempty(applied)
    mapping = join((string(o, " -> ", n) for (o, n) in applied), ", ")
    @warn "$(context) uses $(length(applied)) legacy configuration key name(s), applied through the documented aliases: $(mapping). Re-export the case once to update the file." maxlog = 1 _id = Symbol("flat_alias_", join(first.(applied), ","))
  end
  return out
end

"""
    _apply_config_aliases!(raw, version, context) -> raw

Rewrite a version-`version` configuration dictionary to the current layout
by applying every alias step in order. A value is moved only when the new
key is not set (an explicitly set new key wins over a stale old one).
"""
function _apply_config_aliases!(raw::AbstractDict, version::Int, context::AbstractString)
  # Collected, not warned one by one. A file carrying nine version-0 names
  # produced nine boxed warnings at EVERY start, which is what a user reports
  # as "still all those warnings" (Windows). The information that
  # matters is WHICH old keys are still in use, and that fits in one line per
  # file; the per-key form only multiplied the same statement.
  applied = Pair{String,String}[]
  for step in version:(CONFIG_VERSION_CURRENT-1)
    for (old_key, new_key) in get(_CONFIG_ALIASES, step, Pair{String,String}[])
      value = _dotted_config_get(raw, old_key)
      value === nothing && continue
      push!(applied, old_key => new_key)
      _dotted_config_delete!(raw, old_key)
      _dotted_config_get(raw, new_key) === nothing && _dotted_config_set!(raw, new_key, value)
    end
  end
  if !isempty(applied)
    mapping = join((string(o, " -> ", n) for (o, n) in applied), ", ")
    # maxlog keyed on the SET of old keys: a session that reads many files
    # with the same legacy names (the test suite writes one per case) says it
    # once, while a file with a different set still gets its own line.
    @warn "Configuration file $(context) uses $(length(applied)) legacy key name(s), applied through the documented aliases: $(mapping). Update the file once with refresh_sparlectra_config_file." maxlog = 1 _id = Symbol("cfg_alias_", hash(mapping))
  end
  return raw
end

# Move version-alias source keys to their current names, keeping their
# values. Unlike the loader's _apply_config_aliases! this runs over EVERY
# alias step regardless of the declared config_version: a source key is
# invalid at any version that knows the target, so finding one always
# means an unmigrated or half-migrated file. Half-migrated files exist in
# the field: the refresh before this helper existed stamped config_version
# 1 and filled the model block from template defaults while leaving the
# old matpower_import keys (and their user values) in place. Rules per
# key: the user's stale value wins over a target that is missing or still
# equals the template default; an explicitly set target wins over the
# stale source. The source key is removed either way.
function _migrate_versioned_config_aliases!(raw::AbstractDict, defaults::AbstractDict)::Vector{String}
  migrated = String[]
  for step in 0:(CONFIG_VERSION_CURRENT-1)
    for (old_key, new_key) in get(_CONFIG_ALIASES, step, Pair{String,String}[])
      value = _dotted_config_get(raw, old_key)
      value === nothing && continue
      target = _dotted_config_get(raw, new_key)
      if target === nothing || isequal(target, _dotted_config_get(defaults, new_key))
        _dotted_config_set!(raw, new_key, value)
      end
      _dotted_config_delete!(raw, old_key)
      push!(migrated, old_key)
    end
  end
  return migrated
end

# Unknown keys: a configuration FILE (strict = false) is data a user or an
# earlier release wrote, so a key the loader does not know is warned about
# and dropped, never a failure (a removed
# key made every stored Web UI configuration unloadable); programmatic and
# command-line overrides (strict = true) are calls, and a key nobody reads
# there is a bug, so they still throw.
function _validate_known_config_keys(user::AbstractDict, defaults::AbstractDict; path::String = "", strict::Bool = true)
  drop = Any[]
  for (key, value) in user
    skey = _canonical_config_key(_config_key(key))
    isempty(path) && skey in ("_config_sources", "_config_metadata") && continue
    current_path = isempty(path) ? skey : string(path, ".", skey)
    if current_path == "matpower_import.benchmark"
      hint = "Use top-level benchmark.enabled instead, e.g.\n\nbenchmark:\n  enabled: true"
      strict && throw(ArgumentError("Removed Sparlectra configuration key: matpower_import.benchmark.\n" * hint))
      @warn "Removed Sparlectra configuration key matpower_import.benchmark is ignored. $(hint)" maxlog = 1
      push!(drop, key)
      continue
    end
    if isempty(path) && skey == "methods"
      for m in _as_symbol_vector_cfg(value)
        requested = _powerflow_method_label(m)
        requested === SUPPORTED_POWERFLOW_METHOD || throw(ArgumentError(unsupported_powerflow_method_message(requested)))
      end
      continue
    end
    if haskey(_DEPRECATED_CONFIG_KEYS, current_path)
      @warn "Configuration key $(current_path) is deprecated and ignored; use $(_DEPRECATED_CONFIG_KEYS[current_path])."
      continue
    end
    current_path in _REMOVED_SILENT_CONFIG_KEYS && continue
    if haskey(_REMOVED_WARN_CONFIG_KEYS, current_path)
      @warn "Configuration key $(current_path) is ignored: $(_REMOVED_WARN_CONFIG_KEYS[current_path])." maxlog = 1 _id = Symbol("removed_config_key_", current_path)
      push!(drop, key)
      continue
    end
    if !haskey(defaults, skey)
      strict && throw(ArgumentError("Unknown Sparlectra configuration key: $(current_path)"))
      @warn "Unknown Sparlectra configuration key $(current_path) is ignored (not a key of this Sparlectra version; check the spelling or remove it from the file)." maxlog = 1 _id = Symbol("unknown_config_key_", current_path)
      push!(drop, key)
      continue
    end
    if value isa AbstractDict
      current_path in _FREEFORM_MAPPING_CONFIG_KEYS && continue
      defaults[skey] isa AbstractDict || throw(ArgumentError("Configuration key $(current_path) must be a scalar value."))
      _validate_known_config_keys(value, defaults[skey]; path = current_path, strict = strict)
    end
  end
  # dropped after the loop so the dictionary is not mutated while iterated
  for key in drop
    delete!(user, key)
  end
  return nothing
end

_config_file_hash(path::AbstractString) = isfile(path) ? bytes2hex(sha256(read(path))) : ""
_config_file_mtime(path::AbstractString) = isfile(path) ? stat(path).mtime : 0.0

# `strict_keys = true` makes an unknown key of the user file an error too;
# the Web UI configuration editor uses it to reject a typo while the text
# is being edited. A stored file at run time loads with `false`.
function _load_and_validate_config(default_path::AbstractString, user_path::AbstractString; cli_overrides::AbstractDict, overrides::AbstractDict, user_set_out::Union{Nothing,Set{String}} = nothing, case_scope_from_defaults::Bool = false, strict_keys::Bool = false)
  isfile(default_path) || throw(ArgumentError("Default Sparlectra config file not found: $(default_path)"))
  if abspath(user_path) != abspath(USER_SPARLECTRA_CONFIG_PATH) && !isfile(user_path)
    throw(ArgumentError("Sparlectra user config file not found: $(user_path)"))
  end
  defaults = load_yaml_dict(default_path)
  user = isfile(user_path) ? load_yaml_dict(user_path) : Dict{String,Any}()
  if isfile(user_path)
    user_version = _config_file_version(user, user_path)
    _validate_config_scope(user, "general", user_path)
    # the sigma table names its file and line on an error
    _check_sigma_levels_in_file(user, user_path)
    user_version < CONFIG_VERSION_CURRENT && _apply_config_aliases!(user, user_version, user_path)
  end
  _validate_known_config_keys(user, defaults; strict = strict_keys)
  _validate_known_config_keys(cli_overrides, defaults)
  _validate_known_config_keys(overrides, defaults)
  canon_user = Dict{String,Any}(String(_canonical_config_key(_config_key(k))) => v for (k, v) in user)
  if case_scope_from_defaults
    # Runs with a case configuration file (resolved against `defaults`,
    # format independent): the general file's CASE-scope keys
    # do not participate, so the same case-plus-config pair reads to the
    # same numbers on every installation. A case-scope key resolves
    # case configuration -> packaged defaults; only machine-scope keys
    # (output, benchmark, runtime, webui, matpower_export) still come from
    # this machine's file. Masking BEFORE the merge also keeps the masked
    # keys out of user_set below, so the auto profile stays free on them.
    for k in collect(keys(_flatten_config_values!(Dict{String,Any}(), canon_user)))
      scf_is_case_config_key(k) && _dotted_config_delete!(canon_user, k)
    end
  end
  raw = merge_yaml_dict!(deepcopy(defaults), canon_user)
  raw = _merge_config_overrides(raw, cli_overrides)
  raw = _merge_config_overrides(raw, overrides)
  _validate_powerflow_solver_config!(raw)
  if user_set_out !== nothing
    # every dotted key the USER decided; the auto power-flow mode treats
    # these as untouchable. User YAML files are usually full template
    # copies (the refresh tooling writes every key), so a file key counts
    # only when its value DIFFERS from the template default; override keys
    # always count (their presence is the decision).
    dflat = _flatten_config_values!(Dict{String,Any}(), defaults)
    uflat = _flatten_config_values!(Dict{String,Any}(), canon_user)
    for (k, v) in uflat
      (haskey(dflat, k) && isequal(dflat[k], v)) || push!(user_set_out, k)
    end
    _flatten_config_keys!(user_set_out, cli_overrides)
    _flatten_config_keys!(user_set_out, overrides)
  end
  return raw, isfile(user_path)
end

# Form fields of Web UI options that were taken out. Older Web UI states can
# have left them in a stored configuration (a `form:` block, for example);
# the refresh removes them wherever they stand and names each one. The
# `benchmark:` section of the configuration is not among them: it stays for
# run_matpower_case.
const _RETIRED_WEBUI_FIELDS = Set(["benchmark_enabled", "benchmark_samples", "benchmark_seconds"])

function _remove_retired_webui_fields!(raw::AbstractDict, prefix::String, removed::Vector{String})
  for key in collect(keys(raw))
    path = isempty(prefix) ? String(key) : string(prefix, ".", key)
    if String(key) in _RETIRED_WEBUI_FIELDS
      delete!(raw, key)
      push!(removed, path)
    elseif raw[key] isa AbstractDict
      _remove_retired_webui_fields!(raw[key], path, removed)
    end
  end
  return removed
end

# Keys a refresh deletes because no loader reads them: the same decisions as
# _validate_known_config_keys (removed keys, noted and silent; deprecated
# keys that are ignored; keys the packaged template does not know), so a
# refreshed file loads without a single ignored-key warning. A `form` block
# counts as unknown here: the Web UI reads form defaults from CASE files
# only, so in the configuration file it is never read and warned about on
# every load. The free-form mappings are left alone; `methods` is validated
# on its own.
function _remove_superfluous_config_keys!(user::AbstractDict, defaults::AbstractDict, path::String, removed::Vector{String}, reasons::Vector{String})
  for key in collect(keys(user))
    skey = _canonical_config_key(_config_key(key))
    isempty(path) && skey in ("_config_sources", "_config_metadata", "methods") && continue
    current_path = isempty(path) ? skey : string(path, ".", skey)
    reason = if current_path == "form"
      "the Web UI reads form defaults from case files only"
    elseif current_path == "matpower_import.benchmark"
      "use benchmark.enabled"
    elseif haskey(_DEPRECATED_CONFIG_KEYS, current_path)
      "deprecated and ignored; use $(_DEPRECATED_CONFIG_KEYS[current_path])"
    elseif current_path in _REMOVED_SILENT_CONFIG_KEYS
      "no longer a configuration key"
    elseif haskey(_REMOVED_WARN_CONFIG_KEYS, current_path)
      _REMOVED_WARN_CONFIG_KEYS[current_path]
    elseif !haskey(defaults, skey)
      "not a key of this Sparlectra version"
    else
      nothing
    end
    if reason !== nothing
      delete!(user, key)
      push!(removed, current_path)
      push!(reasons, string("Removed ", current_path, ": ", reason, endswith(reason, ".") ? "" : "."))
      continue
    end
    value = user[key]
    if value isa AbstractDict && !(current_path in _FREEFORM_MAPPING_CONFIG_KEYS) && defaults[skey] isa AbstractDict
      _remove_superfluous_config_keys!(value, defaults[skey], current_path, removed, reasons)
    end
  end
  return removed
end

# nested config dict -> flat dotted-key => scalar value map (read-only helper
# for the user-set detection above)
function _flatten_config_values!(out::Dict{String,Any}, raw::AbstractDict, prefix::String = "")
  for (key, value) in raw
    path = isempty(prefix) ? String(key) : string(prefix, ".", key)
    (value isa AbstractDict && !(path in _TABLE_VALUED_CONFIG_KEYS)) ? _flatten_config_values!(out, value, path) : (out[path] = value)
  end
  return out
end

"""
    refresh_sparlectra_config_file(path; write=false, backup=true, normalize_deprecated=true, default_path=DEFAULT_SPARLECTRA_CONFIG_PATH)

Compare a user YAML configuration with the current Sparlectra template, add
missing keys from the template, and optionally normalize documented deprecated
aliases. Dry-run mode returns the refreshed YAML without writing. Writes are
explicit and create a timestamped backup unless `backup=false` is requested.
Form fields of options the Web UI no longer has (`benchmark_enabled`,
`benchmark_samples`, `benchmark_seconds`, wherever they stand in the file)
are removed and listed in `removed_keys` and `warnings`; the refresh does
not stop for them.
"""
function refresh_sparlectra_config_file(path::AbstractString; write::Bool = false, backup::Bool = true, normalize_deprecated::Bool = true, default_path::AbstractString = DEFAULT_SPARLECTRA_CONFIG_PATH)
  isfile(path) || throw(ArgumentError("Sparlectra config file not found: $(path)"))
  isfile(default_path) || throw(ArgumentError("Default Sparlectra config file not found: $(default_path)"))
  duplicate_keys = _detect_yaml_duplicate_keys(path)
  warnings = String[]
  for key in duplicate_keys
    push!(warnings, "Duplicate YAML key detected: $(key). Refresh did not write because duplicate keys require manual review.")
  end
  defaults = load_yaml_dict(default_path)
  user = load_yaml_dict(path)
  refreshed = deepcopy(user)
  # migrate version-alias keys BEFORE filling from the template: filling
  # first would stamp config_version 1 and seed the new keys with defaults
  # while the user's values are still parked under the old names
  normalized_keys = normalize_deprecated ? _migrate_versioned_config_aliases!(refreshed, defaults) : String[]
  removed_keys = String[]
  _remove_retired_webui_fields!(refreshed, "", removed_keys)
  for key in removed_keys
    push!(warnings, "Removed $(key): the Web UI has no benchmark option since 0.20.2 (the benchmark section of the configuration stays for run_matpower_case).")
  end
  missing_keys = String[]
  _add_missing_config_keys!(refreshed, defaults, missing_keys)
  normalize_deprecated && append!(normalized_keys, _normalize_deprecated_config_aliases!(refreshed))
  # keys no loader reads any more (removed, deprecated-and-ignored, unknown):
  # a refresh deletes them and names each one; AFTER the alias
  # normalization, which moves a deprecated key's value to its replacement
  _remove_superfluous_config_keys!(refreshed, defaults, "", removed_keys, warnings)
  refreshed_text = _yaml_dict_text(refreshed)
  original_text = read(path, String)
  changed = !isempty(missing_keys) || !isempty(normalized_keys) || !isempty(removed_keys) || refreshed_text != original_text
  backup_path = nothing
  written = false
  success = true
  if write && changed
    if !isempty(duplicate_keys)
      success = false
    else
      if backup
        backup_path = string(path, ".bak-", Dates.format(now(), "yyyymmdd-HHMMSS"))
        cp(path, backup_path; force = false)
      end
      Base.write(path, refreshed_text)
      written = true
    end
  end
  return (;
    success,
    changed,
    written,
    backup_path,
    missing_keys = sort!(missing_keys),
    normalized_keys = sort!(normalized_keys),
    removed_keys = sort!(removed_keys),
    duplicate_keys = sort!(duplicate_keys),
    warnings,
    refreshed_text,
  )
end

"""
    refresh_sparlectra_config_text(text; normalize_deprecated, default_path) -> String

Rewrite a configuration YAML text against the packaged template: missing keys
are added with their defaults and comments, deprecated keys are normalized,
user values are kept. Used by the Web UI configuration refresh.
"""
function refresh_sparlectra_config_text(text::AbstractString; normalize_deprecated::Bool = true, default_path::AbstractString = DEFAULT_SPARLECTRA_CONFIG_PATH)
  mktemp() do path, io
    write(io, text)
    close(io)
    return refresh_sparlectra_config_file(path; write = false, backup = false, normalize_deprecated, default_path)
  end
end

function _detect_yaml_duplicate_keys(path::AbstractString)::Vector{String}
  duplicates = String[]
  stack_names = Dict{Int,Vector{String}}(0 => String[])
  seen = Dict{Int,Set{String}}(0 => Set{String}())
  open(path, "r") do io
    for (lineno, rawline) in enumerate(eachline(io))
      line = rstrip(_strip_yaml_comment(rawline))
      isempty(strip(line)) && continue
      indent_count = count(==(' '), first(line, something(findfirst(!=(' '), line), lastindex(line) + 1) - 1))
      indent_count % 2 == 0 || continue
      content = strip(line)
      m = match(r"^([A-Za-z0-9_\-]+)\s*:\s*(.*)$", content)
      isnothing(m) && continue
      level = indent_count ÷ 2
      key = String(m.captures[1])
      parent_path = get(stack_names, level, String[])
      level_seen = get!(seen, level, Set{String}())
      compound = isempty(parent_path) ? key : string(join(parent_path, "."), ".", key)
      if key in level_seen
        push!(duplicates, compound)
      else
        push!(level_seen, key)
      end
      if isempty(String(m.captures[2]))
        stack_names[level + 1] = [parent_path; key]
        seen[level + 1] = Set{String}()
      end
      for old_level in collect(keys(stack_names))
        old_level > level + 1 && delete!(stack_names, old_level)
      end
      for old_level in collect(keys(seen))
        old_level > level + 1 && delete!(seen, old_level)
      end
    end
  end
  return unique(duplicates)
end

function _add_missing_config_keys!(dst::Dict{String,Any}, defaults::Dict{String,Any}, missing::Vector{String}; prefix::String = "")
  for key in sort(collect(keys(defaults)))
    path = isempty(prefix) ? key : string(prefix, ".", key)
    if !haskey(dst, key)
      dst[key] = deepcopy(defaults[key])
      push!(missing, path)
    elseif dst[key] isa Dict{String,Any} && defaults[key] isa Dict{String,Any}
      _add_missing_config_keys!(dst[key], defaults[key], missing; prefix = path)
    end
  end
  return dst
end

function _ensure_config_section!(root::Dict{String,Any}, keys::AbstractVector{<:AbstractString})::Dict{String,Any}
  current = root
  for key in keys
    if !haskey(current, key) || !(current[key] isa Dict{String,Any})
      current[key] = Dict{String,Any}()
    end
    current = current[key]
  end
  return current
end

function _normalize_deprecated_config_aliases!(root::Dict{String,Any})::Vector{String}
  normalized = String[]
  pf = haskey(root, "power_flow") ? root["power_flow"] : get(root, "powerflow", nothing)
  if pf isa Dict{String,Any}
    start_mode = get(pf, "start_mode", nothing)
    if start_mode isa Dict{String,Any} && get(start_mode, "voltage_mode", nothing) in ("bus_vm_va_blend", :bus_vm_va_blend)
      start_mode["voltage_mode"] = "profile_blend"
      start_mode["profile_source"] = "matpower_reference"
      push!(normalized, "power_flow.start_mode.voltage_mode")
      push!(normalized, "power_flow.start_mode.profile_source")
    end
  end
  # The deprecated diagnostics.* duplicates of output.* are DROPPED, not
  # migrated: they were never read, so copying their values into output.*
  # would silently change behavior a stored config never had.
  diag = get(root, "diagnostics", nothing)
  if diag isa Dict{String,Any}
    for path in sort!(collect(keys(_DEPRECATED_CONFIG_KEYS)))
      startswith(path, "diagnostics.") || continue
      key = split(path, '.'; limit = 2)[2]
      if haskey(diag, key)
        delete!(diag, key)
        push!(normalized, path)
      end
    end
  end
  return unique(normalized)
end

# the scalar text of the library writer; strings follow the one quoting rule
# of the YAML module (yaml_string_text), so writer and reader are inverse
function _yaml_scalar_text(value)
  value === nothing && return "null"
  value isa Bool && return value ? "true" : "false"
  value isa Symbol && return yaml_string_text(String(value))
  value isa AbstractString && return yaml_string_text(value)
  value isa AbstractVector && return string("[", join((_yaml_scalar_text(v) for v in value), ", "), "]")
  return string(value)
end

function _write_yaml_dict(io::IO, data::Dict{String,Any}; indent::Int = 0)
  pad = repeat(" ", indent)
  for key in sort(collect(keys(data)))
    value = data[key]
    # bare or quoted as the reader reads it back (_yaml_key_text)
    ktext = _yaml_key_text(key)
    if value isa Dict{String,Any}
      println(io, pad, ktext, ":")
      _write_yaml_dict(io, value; indent = indent + 2)
    else
      println(io, pad, ktext, ": ", _yaml_scalar_text(value))
    end
  end
end

function _yaml_dict_text(data::Dict{String,Any})::String
  io = IOBuffer()
  _write_yaml_dict(io, data)
  return String(take!(io))
end
"""
    load_sparlectra_config(user_path; default_path, reload, cli_overrides, overrides) -> SparlectraConfig

Load the configuration from the user YAML over the packaged defaults, apply
overrides, and return it WITHOUT installing it as the active configuration.
Results are cached per path unless `reload` is set.
"""
function load_sparlectra_config(user_path::AbstractString = USER_SPARLECTRA_CONFIG_PATH; default_path::AbstractString = DEFAULT_SPARLECTRA_CONFIG_PATH, reload::Bool = false, cli_overrides::AbstractDict = Dict{String,Any}(), overrides::AbstractDict = Dict{String,Any}())
  abspath_default = abspath(default_path)
  abspath_user = abspath(user_path)
  default_mtime = _config_file_mtime(abspath_default)
  user_mtime = _config_file_mtime(abspath_user)
  default_digest = _config_file_hash(abspath_default)
  user_digest = _config_file_hash(abspath_user)
  cached = _SPARLECTRA_CONFIG_CACHE[]
  if !reload &&
     cached !== nothing &&
     cached.default_path == abspath_default &&
     cached.user_path == abspath_user &&
     cached.default_mtime == default_mtime &&
     cached.user_mtime == user_mtime &&
     cached.default_hash == default_digest &&
     cached.user_hash == user_digest &&
     isempty(cli_overrides) &&
     isempty(overrides)
    return cached.config
  end

  user_set = Set{String}()
  raw, user_found = _load_and_validate_config(abspath_default, abspath_user; cli_overrides = cli_overrides, overrides = overrides, user_set_out = user_set)
  # the user-set key list never enters the raw dict: it would travel into
  # effective_config.yaml and be rejected as an unknown key on reload
  config = _copy_sparlectra_with_user_keys(SparlectraConfig(raw), user_set)
  if isempty(cli_overrides) && isempty(overrides)
    _SPARLECTRA_CONFIG_CACHE[] = (; default_path = abspath_default, user_path = abspath_user, default_mtime, user_mtime, default_hash = default_digest, user_hash = user_digest, user_found, config)
  end
  return config
end


"""
    load_sparlectra_config!(user_path; default_path, reload, cli_overrides, overrides) -> SparlectraConfig

Like [`load_sparlectra_config`](@ref), and additionally installs the result
as the active configuration of the process.
"""
function load_sparlectra_config!(user_path::AbstractString = USER_SPARLECTRA_CONFIG_PATH; default_path::AbstractString = DEFAULT_SPARLECTRA_CONFIG_PATH, reload::Bool = false, cli_overrides::AbstractDict = Dict{String,Any}(), overrides::AbstractDict = Dict{String,Any}())
  return set_sparlectra_config!(load_sparlectra_config(user_path; default_path = default_path, reload = reload, cli_overrides = cli_overrides, overrides = overrides))
end

function _print_config_section(io::IO, name::AbstractString, value; indent::AbstractString = "")
  println(io, indent, name, ":")
  child_indent = string(indent, "  ")
  for field in fieldnames(typeof(value))
    field_value = getfield(value, field)
    if field_value isa StartModeConfig || field_value isa QLimitConfig || field_value isa ObservabilityConfig || field_value isa TapEstimationConfig || field_value isa BadDataConfig || field_value isa LastValueConfig || field_value isa MultiAreaConfig
      _print_config_section(io, String(field), field_value; indent = child_indent)
    else
      println(io, child_indent, field, ": ", field_value)
    end
  end
  return nothing
end

"""
    print_effective_config([io], config::SparlectraConfig)

Print an `Effective Sparlectra Configuration` block with typed module sections.
"""
function print_effective_config(io::IO, config::SparlectraConfig)
  println(io, "==================== Effective Sparlectra Configuration ====================")
  println(io, "default_file: ", DEFAULT_SPARLECTRA_CONFIG_PATH)
  println(io, "user_file: ", USER_SPARLECTRA_CONFIG_PATH)
  println(io, "user_file_found: ", isfile(USER_SPARLECTRA_CONFIG_PATH))
  _print_config_section(io, "power_flow", config.powerflow)
  _print_config_section(io, "state_estimation", config.state_estimation)
  _print_config_section(io, "matpower_import", config.matpower)
  _print_config_section(io, "model", config.model)
  _print_config_section(io, "performance", config.performance)
  _print_config_section(io, "runtime", config.runtime)
  _print_config_section(io, "diagnostics", config.diagnostics)
  _print_config_section(io, "output", config.output)
  println(io, "==========================================================================")
  return nothing
end

print_effective_config(config::SparlectraConfig) = print_effective_config(stdout, config)
