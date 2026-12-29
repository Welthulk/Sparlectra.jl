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

#
# file: src/powerflow_rectangular/rectangular_network_solver.jl
# purpose: network-level orchestration and public entry glue for the
#          rectangular power flow: runpf_rectangular! plus the standalone
#          array-level Newton driver run_complex_nr_rectangular
#

# rectangular_network_solver.jl: Rectangular PF network-level orchestration and public entry glue
#
# Current split architecture:
# - `runpf_rectangular!` is the network-integrated rectangular solver entry point.
# - `run_complex_nr_rectangular` is the standalone array-level Newton driver.
# - Most rectangular helper layers (Jacobian builders, Newton-step/autodamping,
#   start projection, Q-limit iteration/trace/guard helpers, finalization, and
#   status/workspace helpers) live under `src/powerflow_rectangular/`.
#
# Historical note:
# - `run_complex_nr_rectangular_for_net!` was an intermediate naming layer and is
#   removed from the active code path.
# Date: 29.5.2026
# file: src/powerflow_rectangular/rectangular_network_solver.jl

using LinearAlgebra
using SparseArrays
using Printf

# Treat only solver linear-system singularities as recoverable NR step failures.
# All other exceptions are considered real errors and are rethrown.
_is_rectangular_linear_step_failure(e) = e isa LinearAlgebra.SingularException || e isa LinearAlgebra.LAPACKException

const QLIMIT_ENFORCEMENT_MODES = (:active_set, :classic_simultaneous, :classic_one_at_a_time)

function _print_rectangular_qlimit_summary(
  io::IO,
  net::Net,
  V::Vector{ComplexF64},
  Sbus_pu::Vector{ComplexF64},
  bus_types::Vector{Symbol},
  qmin_pu::AbstractVector,
  qmax_pu::AbstractVector,
  Qload_pu::Vector{Float64};
  q_hyst_pu::Float64,
  tolerance_pu::Float64 = 0.0,
  final_q_accept_pu::Float64 = tolerance_pu,
  max_rows::Int = 30,
  max_console_rows::Union{Nothing,Int} = nothing,
)
  checked_pv = 0
  checked_ref = 0
  rows = NamedTuple[]
  for bus in eachindex(bus_types)
    bus_type = bus_types[bus]
    bus_type in (:PV, :Slack) || continue
    (bus <= length(qmin_pu)) && (bus <= length(qmax_pu)) || continue
    isfinite(qmin_pu[bus]) && isfinite(qmax_pu[bus]) || continue

    if bus_type == :PV
      checked_pv += 1
    else
      checked_ref += 1
    end

    qcalc = imag(Sbus_pu[bus]) + Qload_pu[bus]
    qmin = qmin_pu[bus]
    qmax = qmax_pu[bus]

    side = :none
    amount = 0.0
    if qcalc < qmin - tolerance_pu
      side = :low
      amount = qmin - qcalc
    elseif qcalc > qmax + tolerance_pu
      side = :high
      amount = qcalc - qmax
    end
    side == :none && continue

    last_it = lastQLimitIter(net, bus)
    lo_return, hi_return = q_limit_band(qmin_pu, qmax_pu, bus, q_hyst_pu)
    in_return_band = (qcalc > lo_return) && (qcalc < hi_return)
    push!(rows, (bus = bus, busI = _qlimit_original_bus_id(net, bus), type = bus_type, qcalc = qcalc, qmin = qmin, qmax = qmax, side = side, amount = amount, switched = !isnothing(last_it), last_it = last_it, in_return_band = in_return_band))
  end

  sort!(rows; by = r -> -abs(r.amount * net.baseMVA))
  # every overshoot beyond the tolerance is listed; a PV violation is one
  # beyond final_q_accept_pu (the size bound of the final check)
  pv_violations = count(r -> r.type == :PV && r.amount > final_q_accept_pu, rows)
  ref_violations = count(r -> r.type == :Slack, rows)
  # REF/slack buses anchor the angle reference and are not moved through the
  # PV→PQ active-set path; report their Q-limit residuals as diagnostics unless
  # a future slack-control mode explicitly handles them.
  status_text = pv_violations > 0 ? "FAIL" : (ref_violations > 0 ? "WARN" : "OK")

  println(io, "Final PV Q-limit active-set check: ", status_text == "FAIL" ? "FAIL" : "OK")
  @printf(io, "  active PV buses checked with finite Qmin/Qmax: %d\n", checked_pv)
  @printf(io, "  PV violations: %d (tolerance %.6g pu / %.6g MVAr)\n", pv_violations, tolerance_pu, tolerance_pu * net.baseMVA)
  println(io, "Final REF Q-limit diagnostic: ", ref_violations > 0 ? "WARN" : "OK")
  @printf(io, "  active REF buses checked with finite Qmin/Qmax: %d\n", checked_ref)
  @printf(io, "  REF violations: %d (tolerance %.6g pu / %.6g MVAr)\n", ref_violations, tolerance_pu, tolerance_pu * net.baseMVA)

  if isempty(rows)
    println(io, "Final PV/REF Q-limit check: OK")
  else
    if pv_violations > 0
      println(io, "Final PV/REF Q-limit check: FAIL")
    else
      println(io, "Final PV/REF Q-limit check: WARN (REF/slack violations are reported but do not fail the active PV set by default)")
    end
    @printf(io, "  active PV/REF buses checked with finite Qmin/Qmax: %d\n", checked_pv + checked_ref)
    @printf(io, "  remaining violations: %d (PV %d, REF %d)\n", length(rows), pv_violations, ref_violations)
    println(io, "  BUS_I │ type │ Qcalc pu │ Qcalc MVAr │ Qmin pu │ Qmin MVAr │ Qmax pu │ Qmax MVAr │ dir │ viol pu │ viol MVAr │ switched │ last it │ return band")
    row_limit = isnothing(max_console_rows) ? max_rows : max_console_rows
    shown = row_limit < 0 ? length(rows) : min(row_limit, length(rows))
    for row in Iterators.take(rows, shown)
      last_text = isnothing(row.last_it) ? "-" : string(row.last_it)
      band_text = row.in_return_band ? "inside" : "outside"
      type_text = row.type == :Slack ? "REF" : String(row.type)
      @printf(
        io,
        " %6d │ %4s │ %8.5f │ %10.3f │ %7.5f │ %9.3f │ %7.5f │ %9.3f │ %4s │ %7.5f │ %9.3f │ %8s │ %7s │ %s\n",
        row.busI,
        type_text,
        row.qcalc,
        row.qcalc * net.baseMVA,
        row.qmin,
        row.qmin * net.baseMVA,
        row.qmax,
        row.qmax * net.baseMVA,
        String(row.side),
        row.amount,
        row.amount * net.baseMVA,
        string(row.switched),
        last_text,
        band_text
      )
    end
    if shown < length(rows)
      @printf(io, "  (%d more violation rows omitted; increase max_rows/max_console_rows for full output)\n", length(rows) - shown)
    end
  end
  return (
    checked = checked_pv + checked_ref,
    checked_pv = checked_pv,
    checked_ref = checked_ref,
    violating = length(rows),
    pv_violations = pv_violations,
    ref_violations = ref_violations,
    violating_hyst = count(r -> !r.in_return_band, rows),
    switches = qlimit_pv_to_pq_event_count(net),
    status = Symbol(lowercase(status_text)),
  )
end

# The Ybus is assembled over active buses only, so its dimension is smaller than
# the bus count whenever de-energized buses exist. Reporting, diagnostics and the
# state estimator index by net-wide bus number, so re-embed the reduced matrix
# into full n x n space with zero rows/columns for the isolated buses. Zero is
# the physically correct entry: a de-energized bus is galvanically disconnected.
function _expand_ybus_for_isolated_nodes(Yred, n::Int, iso_nodes::Vector{Int})
  isempty(iso_nodes) && return Yred

  iso_mask = falses(n)
  for bus in iso_nodes
    if 1 <= bus <= n
      iso_mask[bus] = true
    end
  end

  # Ascending order of active buses -- this must match the order in which the
  # Ybus builder walked the buses, otherwise the embedding silently transposes
  # rows onto the wrong nodes.
  active = Int[]
  for bus in eachindex(iso_mask)
    iso_mask[bus] || push!(active, bus)
  end

  # Reduced Ybus is expected in active-bus order; enforce dimensional consistency
  # before embedding to avoid silent index skew for disconnected topologies.
  size(Yred, 1) == length(active) || error("_expand_ybus_for_isolated_nodes: size mismatch between reduced Ybus and active buses.")
  size(Yred, 2) == length(active) || error("_expand_ybus_for_isolated_nodes: Ybus is not square in active-bus space.")

  # Reconstruct full-size matrix with zero rows/cols for isolated buses.
  Yfull = issparse(Yred) ? spzeros(ComplexF64, n, n) : zeros(ComplexF64, n, n)
  Yfull[active, active] = Yred
  return Yfull
end

function _try_adjust_vset_on_q_limit!(net::Net, bus::Int, side::Symbol, it::Int, controllers::Dict{Int,NamedTuple{(:prosumer_idx, :config),Tuple{Int,VoltageAdjustConfig}}}, base_vset::Vector{Float64}, Vset::Vector{Float64}, adjust_counter::Vector{Int}, qlimit_max_outer::Int, verbose::Int)::Bool
  cname = _bus_label(net, bus)
  if !haskey(controllers, bus)
    # No controller means this bus cannot resolve Q-limit violations by V-set shifts.
    # The caller then falls back to PV→PQ active-set switching.
    if verbose > 0
      @info "Bus $cname: no voltage adjustment controller -> fallback PV→PQ (it=$it)"
    end
    return false
  end

  ctrl = controllers[bus].config
  vm_base = base_vset[bus]
  vm_min = vm_base - ctrl.tap_steps_down * ctrl.vstep_pu
  vm_max = vm_base + ctrl.tap_steps_up * ctrl.vstep_pu
  vm_old = Vset[bus]
  vm_new = side == :max ? vm_old - ctrl.vstep_pu : vm_old + ctrl.vstep_pu
  can_step = (vm_new >= vm_min - 1e-12) && (vm_new <= vm_max + 1e-12)

  # Limit the number of outer adjustments per bus to keep the active-set loop bounded.
  if can_step && adjust_counter[bus] < qlimit_max_outer
    vm_new = clamp(vm_new, vm_min, vm_max)
    Vset[bus] = vm_new
    net.nodeVec[bus]._vm_pu = vm_new
    adjust_counter[bus] += 1
    if verbose > 0
      event = side == :max ? "Qmax violated" : "Qmin violated"
      @info "Bus $cname: $event -> voltage adjusted from $vm_old to $vm_new (it=$it, step=$(adjust_counter[bus]))"
    end
    return true
  end

  if verbose > 0
    @info "Bus $cname: no further voltage steps (vm_min=$vm_min, vm_max=$vm_max, vm=$vm_old) -> fallback PV→PQ (it=$it)"
  end
  return false
end

"""
    runpf_rectangular!(net; maxiter=20, tol=1e-4, damp=0.2, verbose=0)

Run a complex-state Newton-Raphson power flow in rectangular coordinates on a Sparlectra network.

# Arguments
- `net::Net`: Network object containing bus, branch, and generation data
- `maxiter::Int=20`: Maximum number of Newton-Raphson iterations
- `tol::Float64=1e-4`: Convergence tolerance for the LARGEST SINGLE bus
  mismatch (infinity norm over the stacked active/reactive residual
  vector; PV rows contribute their voltage residual in pu). Readable
  physically as `tol * baseMVA`: 1e-4 pu equals 10 kW at a 100 MVA base
- `damp::Float64=0.2`: Damping factor for Newton step (0 < damp ≤ 1)
- `verbose::Int=0`: Verbosity level (0=quiet, 1=basic info, 2=detailed)

# Returns
- `Tuple{Int, Int}`: (iterations_used, error_code)
  - error_code: 0=converged, 1=max_iterations_reached

# Details
This function implements a complete power flow solver using complex voltages in rectangular 
coordinates (Vr + jVi) as state variables, providing an alternative to conventional 
polar formulations.

## Mathematical Foundation
- **State vector**: x = [Vr(non-slack); Vi(non-slack)] ∈ ℝ^(2(n-1))
- **Complex power**: S = V .* conj(Y * V) where Y is the bus admittance matrix
- **PQ buses**: ΔP = Re(S_calc - S_spec), ΔQ = Im(S_calc - S_spec)
- **PV buses**: ΔP = Re(S_calc - S_spec), ΔV = |V| - V_set
- **Slack bus**: Voltage held constant throughout iterations

## Active Set Q-Limit Management
- **PV→PQ switching**: When reactive power demand violates generator Q-limits
- **Optional PQ→PV re-enable**: With hysteresis band and cooldown mechanisms
- **Robust handling**: Guards against inappropriate switching of non-generator buses

## Algorithm Steps
1. **Initialization**: Extract voltages, build Y-bus, classify bus types
2. **Power specification**: Build S = P + jQ from network loads/generation
3. **Iterative solution**: Newton-Raphson with mismatch function for PQ/PV constraints
4. **Q-limit enforcement**: Active-set management during iterations
5. **Result update**: Write final voltages and computed powers back to network

## Network Integration
- **Input**: Uses `net.nodeVec` for bus data, `net.baseMVA` for per-unit conversion
- **Output**: Updates `node._vm_pu`, `node._va_deg`, `node._pƩGen`, `node._qƩGen`
- **Q-limits**: Integrates with `net.qLimitEvents` and `net.qLimitLog` for tracking
- **Compatibility**: Maintains same interface as `runpf!()` for easy substitution

# See Also
- `runpf_rectangular!(net, maxIte, tolerance, verbose; ...)`: compatibility overload matching `runpf!()` signature
- `mismatch_rectangular()`: Core mismatch function for PQ/PV constraints
- `build_rectangular_jacobian_pq_pv()`: Analytic Jacobian construction
"""
function runpf_rectangular!(
  net::Net;
  method::Symbol = :rectangular,
  maxiter::Int = 20,
  tol::Float64 = DEFAULT_POWERFLOW_TOL,
  damp::Float64 = 0.2,
  verbose::Int = 0,
  autodamp::Bool = false,
  autodamp_min::Float64 = 0.05,
  newton_update::Symbol = DEFAULT_NEWTON_UPDATE,
  power_mode::Bool = false,
  power_mode_lu::Symbol = DEFAULT_POWER_MODE_LU,
  jacobian_reuse::Bool = DEFAULT_JACOBIAN_REUSE,
  jacobian_reuse_min_reduction::Float64 = DEFAULT_JACOBIAN_REUSE_MIN_REDUCTION,
  jacobian_reuse_max_steps::Int = DEFAULT_JACOBIAN_REUSE_MAX_STEPS,
  jacobian_fixed_pattern::Symbol = DEFAULT_JACOBIAN_FIXED_PATTERN,
  jacobian_fixed_pattern_min_buses::Int = DEFAULT_JACOBIAN_FIXED_PATTERN_MIN_BUSES,
  qlimit_warm_clamps::Dict{String,Symbol} = Dict{String,Symbol}(),
  merit_enabled::Bool = false,
  merit_armijo_c1::Float64 = 1.0e-4,
  merit_scale_p::Float64 = 1.0,
  merit_scale_q::Float64 = 1.0,
  merit_scale_v::Float64 = 1.0,
  merit_fallback_max_mismatch::Bool = true,
  trust_region_enabled::Bool = false,
  trust_region_initial_radius::Float64 = 1.0,
  trust_region_min_radius::Float64 = 1e-4,
  trust_region_max_radius::Float64 = 10.0,
  trust_region_eta_accept::Float64 = 0.1,
  trust_region_shrink_factor::Float64 = 0.5,
  trust_region_expand_factor::Float64 = 2.0,
  trust_region_expand_threshold::Float64 = 0.75,
  trust_region_step_mode::Symbol = :scaled,
  opt_flatstart::Bool = net.flatstart,
  pv_table_rows::Int = 30,
  lock_pv_to_pq_buses::AbstractVector{Int} = Int[],
  qlimit_mode::Symbol = :switch_to_pq,
  qlimit_max_outer::Int = 30,
  start_projection::Bool = false,
  start_projection_try_dc_start::Bool = true,
  start_projection_try_blend_scan::Bool = true,
  start_projection_branch_guard::Bool = true,
  start_projection_measure_candidates::Bool = true,
  start_projection_accept_unmeasured_dc_start::Bool = false,
  start_projection_blend_lambdas::AbstractVector{<:Real} = [0.25, 0.5, 0.75],
  start_projection_dc_angle_limit_deg::Float64 = 60.0,
  start_projection_requested_angle_mode::Symbol = :classic,
  start_projection_requested_voltage_mode::Symbol = :classic,
  start_projection_ratio_profile::Bool = false,
  start_rotate_behind_pst::Bool = false,
  start_current_iteration_enabled::Bool = false,
  start_current_iteration_max_iter::Int = 10,
  start_current_iteration_tol::Float64 = 1.0e-3,
  start_current_iteration_damping::Float64 = 0.5,
  start_current_iteration_accept_only_if_improved::Bool = true,
  start_current_iteration_min_improvement_factor::Float64 = 0.98,
  start_current_iteration_vm_min_pu::Float64 = 0.5,
  start_current_iteration_vm_max_pu::Float64 = 1.5,
  start_current_iteration_max_angle_step_deg::Float64 = 30.0,
  start_current_iteration_only_for_large_cases::Bool = false,
  apslf_start_enabled::Bool = false,
  apslf_start_order::Int = 40,
  qlimit_start_iter::Int = DEFAULT_QLIMIT_CONFIG.start_iter,
  qlimit_start_mode::Symbol = DEFAULT_QLIMIT_CONFIG.start_mode,
  qlimit_auto_q_delta_pu::Float64 = 1e-4,
  qlimit_trace_buses::AbstractVector{Int} = Int[],
  qlimit_lock_reason::Symbol = :manual,
  qlimit_guard::Bool = DEFAULT_QLIMIT_CONFIG.guard,
  qlimit_guard_min_q_range_pu::Float64 = DEFAULT_QLIMIT_CONFIG.guard_min_q_range_pu,
  qlimit_guard_zero_range_mode::Symbol = :lock_pq,
  qlimit_guard_narrow_range_mode::Symbol = DEFAULT_QLIMIT_CONFIG.guard_narrow_range_mode,
  qlimit_guard_log::Bool = true,
  qlimit_guard_max_switches::Int = DEFAULT_QLIMIT_CONFIG.guard_max_switches,
  qlimit_guard_accept_bounded_violations::Bool = false,
  qlimit_guard_max_remaining_violations::Int = 0,
  qlimit_guard_freeze_after_repeated_switching::Bool = true,
  qlimit_guard_violation_mode::Symbol = DEFAULT_QLIMIT_CONFIG.guard_violation_mode,
  qlimit_guard_violation_threshold_pct::Float64 = DEFAULT_QLIMIT_CONFIG.guard_violation_threshold_pct,
  qlimits_enabled::Bool = true,
  qlimit_enforcement_mode::Symbol = :active_set,
  wrong_branch_detection::Symbol = :warn,
  wrong_branch_rescue::Bool = false,
  wrong_branch_min_vm_pu::Float64 = 0.70,
  wrong_branch_max_vm_pu::Float64 = 1.30,
  wrong_branch_max_angle_spread_deg::Float64 = 180.0,
  wrong_branch_max_branch_angle_deg::Float64 = 90.0,
  wrong_branch_min_low_vm_count::Int = 1,
  wrong_branch_min_vn_kV::Float64 = 100.0,
  wrong_branch_low_vm_share::Float64 = 0.05,
  wrong_branch_max_bus_angle_deg::Float64 = 120.0,
  wrong_branch_max_plain_steps::Int = 20,
  wrong_branch_collapse_vm_pu::Float64 = 0.5,
  wrong_branch_max_reference_branch_angle_deg::Float64 = 90.0,
  wrong_branch_rescue_max_attempts::Int = 2,
  performance_profile = nothing,
  rectangular_workspace_reuse::Bool = true,
  rectangular_preallocate_workspace::Symbol = :auto,
  rectangular_workspace_min_buses::Int = 1000,
  linear_solver::Symbol = :umfpack_reuse,
  distributed_slack_enabled::Bool = false,
  distributed_slack_p_mode::Symbol = :pg_weighted,
  distributed_slack_respect_p_limits::Bool = true,
  distributed_slack_fallback::Symbol = :error,
  distributed_slack_weights::AbstractDict{String,Float64} = Dict{String,Float64}(),
)
  merit_enabled && !autodamp && throw(ArgumentError("runpf_rectangular!: merit_enabled=true requires autodamp=true."))
  trust_region_enabled && autodamp && throw(ArgumentError("runpf_rectangular!: trust_region_enabled=true is incompatible with autodamp=true."))
  linear_solver in (:umfpack, :umfpack_reuse) || throw(ArgumentError("runpf_rectangular!: unsupported linear_solver=$(linear_solver). Supported: :umfpack, :umfpack_reuse."))
  newton_update in (:rectangular, :polar) || throw(ArgumentError("runpf_rectangular!: unsupported newton_update=$(newton_update). Supported: :rectangular, :polar."))
  _validate_rectangular_powerflow_options(method = method, sparse = true)
  qlimit_enforcement_mode = _canonical_qlimit_enforcement_mode(qlimit_enforcement_mode)
  qlimit_enforcement_mode in QLIMIT_ENFORCEMENT_MODES || error("Unsupported qlimit_enforcement_mode=$(qlimit_enforcement_mode). Supported: $(QLIMIT_ENFORCEMENT_MODES).")
  if qlimits_enabled && qlimit_enforcement_mode in (:classic_simultaneous, :classic_one_at_a_time)
    # Classical Q-limit handling is an outer orchestration layer around whole
    # rectangular solves. Keep it delegated so the Newton driver below continues
    # to represent exactly one active-set attempt.
    return _run_q_limits_matpower_outer_loop!(
      net;
      mode = qlimit_enforcement_mode,
      method = method,
      maxiter = maxiter,
      tol = tol,
      damp = damp,
      verbose = verbose,
      autodamp = autodamp,
      autodamp_min = autodamp_min,
      newton_update = newton_update,
      power_mode = power_mode,
      power_mode_lu = power_mode_lu,
      jacobian_reuse = jacobian_reuse,
      jacobian_reuse_min_reduction = jacobian_reuse_min_reduction,
      jacobian_reuse_max_steps = jacobian_reuse_max_steps,
      jacobian_fixed_pattern = jacobian_fixed_pattern,
      jacobian_fixed_pattern_min_buses = jacobian_fixed_pattern_min_buses,
      qlimit_warm_clamps = qlimit_warm_clamps,
      merit_enabled = merit_enabled,
      merit_armijo_c1 = merit_armijo_c1,
      merit_scale_p = merit_scale_p,
      merit_scale_q = merit_scale_q,
      merit_scale_v = merit_scale_v,
      merit_fallback_max_mismatch = merit_fallback_max_mismatch,
      trust_region_enabled = trust_region_enabled,
      trust_region_initial_radius = trust_region_initial_radius,
      trust_region_min_radius = trust_region_min_radius,
      trust_region_max_radius = trust_region_max_radius,
      trust_region_eta_accept = trust_region_eta_accept,
      trust_region_shrink_factor = trust_region_shrink_factor,
      trust_region_expand_factor = trust_region_expand_factor,
      trust_region_expand_threshold = trust_region_expand_threshold,
      trust_region_step_mode = trust_region_step_mode,
      opt_flatstart = opt_flatstart,
      pv_table_rows = pv_table_rows,
      qlimit_max_outer = qlimit_max_outer,
      start_projection = start_projection,
      start_projection_try_dc_start = start_projection_try_dc_start,
      start_projection_try_blend_scan = start_projection_try_blend_scan,
      start_projection_branch_guard = start_projection_branch_guard,
      start_projection_measure_candidates = start_projection_measure_candidates,
      start_projection_accept_unmeasured_dc_start = start_projection_accept_unmeasured_dc_start,
      start_projection_blend_lambdas = start_projection_blend_lambdas,
      start_projection_dc_angle_limit_deg = start_projection_dc_angle_limit_deg,
      start_projection_requested_angle_mode = start_projection_requested_angle_mode,
      start_projection_requested_voltage_mode = start_projection_requested_voltage_mode,
      start_projection_ratio_profile = start_projection_ratio_profile,
      start_rotate_behind_pst = start_rotate_behind_pst,
      start_current_iteration_enabled = start_current_iteration_enabled,
      start_current_iteration_max_iter = start_current_iteration_max_iter,
      start_current_iteration_tol = start_current_iteration_tol,
      start_current_iteration_damping = start_current_iteration_damping,
      start_current_iteration_accept_only_if_improved = start_current_iteration_accept_only_if_improved,
      start_current_iteration_min_improvement_factor = start_current_iteration_min_improvement_factor,
      start_current_iteration_vm_min_pu = start_current_iteration_vm_min_pu,
      start_current_iteration_vm_max_pu = start_current_iteration_vm_max_pu,
      start_current_iteration_max_angle_step_deg = start_current_iteration_max_angle_step_deg,
      start_current_iteration_only_for_large_cases = start_current_iteration_only_for_large_cases,
      apslf_start_enabled = apslf_start_enabled,
      apslf_start_order = apslf_start_order,
      wrong_branch_detection = wrong_branch_detection,
      wrong_branch_rescue = wrong_branch_rescue,
      wrong_branch_min_vm_pu = wrong_branch_min_vm_pu,
      wrong_branch_max_vm_pu = wrong_branch_max_vm_pu,
      wrong_branch_max_angle_spread_deg = wrong_branch_max_angle_spread_deg,
      wrong_branch_max_branch_angle_deg = wrong_branch_max_branch_angle_deg,
      wrong_branch_min_low_vm_count = wrong_branch_min_low_vm_count,
      wrong_branch_min_vn_kV = wrong_branch_min_vn_kV,
      wrong_branch_low_vm_share = wrong_branch_low_vm_share,
      wrong_branch_max_bus_angle_deg = wrong_branch_max_bus_angle_deg,
      wrong_branch_max_plain_steps = wrong_branch_max_plain_steps,
      wrong_branch_collapse_vm_pu = wrong_branch_collapse_vm_pu,
      wrong_branch_max_reference_branch_angle_deg = wrong_branch_max_reference_branch_angle_deg,
      wrong_branch_rescue_max_attempts = wrong_branch_rescue_max_attempts,
      performance_profile = performance_profile,
      rectangular_workspace_reuse = rectangular_workspace_reuse,
      rectangular_preallocate_workspace = rectangular_preallocate_workspace,
      rectangular_workspace_min_buses = rectangular_workspace_min_buses,
      linear_solver = linear_solver,
      distributed_slack_enabled = distributed_slack_enabled,
      distributed_slack_p_mode = distributed_slack_p_mode,
      distributed_slack_respect_p_limits = distributed_slack_respect_p_limits,
      distributed_slack_fallback = distributed_slack_fallback,
      distributed_slack_weights = distributed_slack_weights,
      # the outer loop converts the listed buses itself: its inner solves
      # run with the active set off and would never see the list (#458)
      lock_pv_to_pq_buses = lock_pv_to_pq_buses,
    )
  end
  cancellation_check = performance_profile isa AbstractDict ? get(performance_profile, :cancellation_check, nothing) : nothing
  phase_callback = performance_profile isa AbstractDict ? get(performance_profile, :phase_callback, phase -> nothing) : phase -> nothing
  check_cancel = () -> (cancellation_check === nothing ? nothing : cancellation_check())
  set_phase = phase -> (phase_callback(String(phase)); check_cancel())
  set_phase("building_ybus")
  if verbose > 1
    @info "Running complex rectangular NR power flow..."
  end

  nodes = net.nodeVec
  n = length(nodes)
  Sbase = net.baseMVA
  set_phase("building_ybus")
  # power mode (0.30.1): the Ybus of the previous solve is reused when the
  # fingerprint of its inputs (branch admittances, terminals, shunts,
  # isolated buses) is unchanged; the assembly is 8 to 21 percent of a
  # warm solve on the benchmark cases
  power_cache = power_mode ? _power_cache!(net) : nothing
  ybus_fp = power_mode ? _ybus_fingerprint(net) : UInt64(0)
  # a rebuilt Ybus may have another sparsity pattern (a branch out of
  # service removes its entries), and the kept Jacobian assembly replays
  # recorded positions of the old pattern: it is invalidated below
  ybus_rebuilt = true
  if power_mode && power_cache.ybus !== nothing && power_cache.ybus_fingerprint == ybus_fp && power_cache.n == n
    Ybus = power_cache.ybus
    power_cache.ybus_reuse_count += 1
    ybus_rebuilt = false
  else
    Yred = _perf_profile_time!(performance_profile, :ybus_assembly) do
      createYBUS(net = net, sparse = true, printYBUS = (verbose > 1))
    end
    Ybus = _perf_profile_time!(performance_profile, :ybus_expand_isolated) do
      (size(Yred, 1) == n) ? Yred : _expand_ybus_for_isolated_nodes(Yred, n, net.isoNodes)
    end
    if power_mode
      power_cache.ybus = Ybus
      power_cache.ybus_fingerprint = ybus_fp
      power_cache.n = n
    end
  end
  set_phase("solver_initialization")

  # 1) Initial complex voltages V0 and slack index
  V0, slack_idx = _perf_profile_time!(performance_profile, :solver_initial_voltage) do
    initialVrect(net; flatstart = opt_flatstart, rotate_behind_pst = start_rotate_behind_pst)
  end

  # 2) Specified complex power injections S (p.u.). For Q(U)/P(U) controllers
  # this vector becomes state-dependent and is re-evaluated per Newton iteration.
  S = _perf_profile_time!(performance_profile, :solver_initial_injections) do
    buildComplexSVec(net)
  end
  dPinj_dVm = zeros(Float64, n)
  dQinj_dVm = zeros(Float64, n)
  has_vdep_control = has_voltage_dependent_control(net)

  # 3) Bus types from Node data, and PV setpoints from regulating prosumers.
  # Node voltages may be temporary start guesses for MATPOWER flat-start modes.
  bus_types = Vector{Symbol}(undef, n)
  Vset = _perf_profile_time!(performance_profile, :solver_voltage_setpoint_lookup) do
    _bus_voltage_setpoints_from_prosumers(net; performance_profile = performance_profile)
  end

  # isolated rows: their injection is zero; kept as a list because a
  # voltage-dependent controller rebuilds S every iteration (see the Newton
  # loop) and the zero has to be applied again there
  isolated_rows = Int[]
  _perf_profile_time!(performance_profile, :solver_bus_type_scan) do
    @inbounds for (k, node) in enumerate(nodes)
      BusType = getNodeType(node)
      if BusType == Slack
        bus_types[k] = :Slack
      elseif BusType == PV
        bus_types[k] = :PV
      elseif BusType == PQ
        bus_types[k] = :PQ
      elseif BusType == Isolated
        # Keep isolated buses in the rectangular state vector as neutral PQ rows.
        # Their injections are forced to zero so they do not affect the solved grid;
        # the Jacobian builder pins their voltage with unit rows (empty Ybus column).
        bus_types[k] = :PQ
        S[k] = 0.0 + 0.0im
        push!(isolated_rows, k)
      else
        error("runpf_rectangular!: unsupported bus type at bus $k, given: $(BusType)")
      end
    end
  end

  # The slack/reference voltage is fixed rather than solved by a residual row.
  # Keep its magnitude at the regulating prosumer setpoint even if a MATPOWER
  # flat-start mode temporarily changed node._vm_pu as an initial guess.
  _perf_profile_time!(performance_profile, :solver_slack_voltage_fix) do
    V0[slack_idx] = _apply_voltage_magnitude_preserving_angle(V0[slack_idx], Vset[slack_idx])
  end

  # Flat start: auxiliary PQ buses (three-winding star points) start at the
  # current-free value of their stiffest winding instead of 1.0 pu, with or
  # without the start projection; visible buses keep their flat values and a
  # net without auxiliary buses keeps its start vector bit-identical. After
  # the slack fix, so a star point next to the reference sees its setpoint.
  if opt_flatstart
    n_aux_start = _perf_profile_time!(performance_profile, :solver_aux_bus_flat_start) do
      _aux_bus_flat_start!(V0, net, slack_idx; rotate_behind_pst = start_rotate_behind_pst)
    end
    verbose > 0 && n_aux_start > 0 && @info "flat start: $(n_aux_start) auxiliary bus(es) start at the ratio of their lowest-impedance branch"
  end

  # Distributed slack (issue #192): discover participants on the FINAL bus
  # types and freeze the alpha vector for the whole solve: later PV→PQ
  # switching does not change participation. `nothing` (disabled, or ref_only
  # fallback with no valid participant) leaves the classical path untouched.
  dslack = if distributed_slack_enabled
    build_distributed_slack_state(net, bus_types; p_mode = distributed_slack_p_mode, fallback = distributed_slack_fallback, weights = distributed_slack_weights, respect_p_limits = distributed_slack_respect_p_limits, island_label = net.name)
  else
    nothing
  end

  # The phase and its timing key exist only when the projection runs: a
  # run-level flat start switches it off (_flatstart_profile_config), and its
  # run.log must not show a start projection that did not run.
  start_projection && set_phase("start_projection")
  # The projection's DC candidate solves the net's own DC model (Bbus plus
  # the phase-shift injections, assembled once here through assemble_dc_bbus,
  # the same model rundcpf! solves); without a net it would fall back to
  # imag(Ybus) and miss every shifter injection. Assembled only when a DC
  # candidate is going to be built.
  wants_dc_candidate = start_projection && (start_projection_try_dc_start || start_projection_requested_angle_mode === :dc)
  projection_dc_model = if wants_dc_candidate
    _perf_profile_time!(performance_profile, :start_projection_dc_matrix_assembly) do
      _projection_dc_model(net)
    end
  else
    nothing
  end
  # The ratio-profile candidate (power_flow.start_mode.ratio_profile) is a
  # candidate of the start projection on a FLAT seed: the flat magnitudes
  # ignore the off-nominal transformer ratios, and the candidate scales them
  # per voltage level. A start from stored voltages carries its own
  # magnitudes. This is the one decision point: under a run-level flat start
  # the projection is off (_flatstart_profile_config) and no candidate is
  # built, so PQ and PV buses start at the mean setpoint of their island,
  # the slack at its setpoint, every angle at the slack angle, and only the
  # auxiliary buses carry a ratio
  # (_aux_bus_flat_start! above). The
  # projection meets a flat seed in the rescue ladder's alternate start, in
  # the auto mode and in direct keyword calls. The factors need the net's
  # branches, so they are built here and handed to the projection; an empty
  # vector means "no candidate".
  ratio_profile_factors = if start_projection && opt_flatstart && start_projection_ratio_profile
    _perf_profile_time!(performance_profile, :start_projection_ratio_profile) do
      _ratio_profile_factors(net, slack_idx)
    end
  else
    Float64[]
  end
  V0 = !start_projection ? V0 : _perf_profile_time!(performance_profile, :start_projection) do
    project_rectangular_start(
      Ybus,
      V0,
      S,
      bus_types,
      Vset,
      slack_idx;
      dc_model = projection_dc_model,
      ratio_profile_factors = ratio_profile_factors,
      enabled = true,
      try_dc_start = start_projection_try_dc_start,
      try_blend_scan = start_projection_try_blend_scan,
      branch_guard = start_projection_branch_guard,
      measure_candidates = start_projection_measure_candidates,
      accept_unmeasured_dc_start = start_projection_accept_unmeasured_dc_start,
      blend_lambdas = start_projection_blend_lambdas,
      dc_angle_limit_deg = start_projection_dc_angle_limit_deg,
      requested_angle_mode = start_projection_requested_angle_mode,
      requested_voltage_mode = start_projection_requested_voltage_mode,
      verbose = verbose,
      performance_profile = performance_profile,
    )
  end
  check_cancel()

  set_phase("current_iteration_start")
  V0, _ = _perf_profile_time!(performance_profile, :current_iteration_start) do
    # Current-iteration is a guarded start-value preconditioner, not a solver.
    # The helper owns accept/reject and exact restore semantics before Newton
    # state is constructed from the returned voltage vector.
    _run_guarded_current_iteration_start(
      Ybus,
      V0,
      S,
      bus_types,
      Vset,
      slack_idx;
      enabled = start_current_iteration_enabled,
      max_iter = start_current_iteration_max_iter,
      tol = start_current_iteration_tol,
      damping = start_current_iteration_damping,
      accept_only_if_improved = start_current_iteration_accept_only_if_improved,
      min_improvement_factor = start_current_iteration_min_improvement_factor,
      vm_min_pu = start_current_iteration_vm_min_pu,
      vm_max_pu = start_current_iteration_vm_max_pu,
      max_angle_step_deg = start_current_iteration_max_angle_step_deg,
      only_for_large_cases = start_current_iteration_only_for_large_cases,
      large_case_min_buses = rectangular_workspace_min_buses,
      verbose = verbose,
      performance_profile = performance_profile,
    )
  end
  check_cancel()

  set_phase("apslf_start")
  V0, _ = _perf_profile_time!(performance_profile, :apslf_start) do
    # APSLF start is a guarded start-value improver, not a solver: it only
    # candidates a profile for the Newton-Raphson solve below and is accepted
    # only if it strictly improves the rectangular mismatch.
    _run_guarded_apslf_start(Ybus, V0, S, bus_types, Vset, slack_idx; enabled = apslf_start_enabled, order = apslf_start_order, baseMVA = Sbase, verbose = verbose, performance_profile = performance_profile)
  end
  check_cancel()

  # Fixed-reference self-check support: record the full per-bus mismatch at
  # the exact start state Newton will see, after every start-value machine ran
  # or was bypassed. Opt-in via the profile flag, normal runs pay nothing.
  if performance_profile isa AbstractDict && get(performance_profile, :capture_initial_residual_rows, false) === true
    _perf_profile_time!(performance_profile, :initial_residual_capture) do
      _capture_initial_residual_rows!(performance_profile, Ybus, V0, S, bus_types, Vset, slack_idx, net)
    end
  end

  # 4) Q-limit data
  qmin_pu, qmax_pu = _perf_profile_time!(performance_profile, :solver_qlimit_extraction) do
    getQLimits_pu(net)
  end
  # Start fresh each PF run before guard pre-processing records locked buses.
  # Skipped for inner classical-outer-loop solves (qlimit_lock_reason ===
  # :classical_outer_loop): the outer loop already reset the log once at its
  # own start and accumulates qLimitLog entries across outer rounds via
  # logQLimitHit!; resetting here on every inner solve would silently wipe
  # out earlier rounds' switching events (only the final, violation-free
  # round would ever survive).
  _perf_profile_time!(performance_profile, :solver_qlimit_log_reset) do
    qlimit_lock_reason === :classical_outer_loop || resetQLimitLog!(net)
    snapshotPVQLimits!(net)
  end
  if verbose > 1
    printPVQLimitsTable(net; max_rows = typemax(Int), full_details = "q_limit.log")
  elseif verbose > 0 && qlimits_enabled
    printPVQLimitsTable(net; max_rows = pv_table_rows, full_details = "q_limit.log")
  elseif verbose > 0 && qlimit_lock_reason === :classical_outer_loop
    println("Inner PF active-set Q-limit switching: disabled for classical outer-loop solve")
    println("Classical Q-limit outer loop: enabled")
  elseif verbose > 0
    println("Q-limit handling: disabled")
  end

  # Machines with a zero or narrow Q range run as PQ at a fixed reactive
  # injection when the guard is on (`qlimits.guard`). Treating them so is
  # physically sound (no reactive headroom, no voltage control); what broke
  # convergence on case_SyntheticUSA (island 1: 80 iterations, active set
  # unstable, with only the 309 zero-range buses locked) was their start
  # voltage: the bus kept the setpoint of a machine that cannot hold it, a
  # reactive mismatch of up to 145 pu at the start. The locked buses
  # therefore start from the voltage their own fixed injection gives
  # against their neighbours (_start_guarded_buses_from_fixed_injection!);
  # the island then converges in 9 iterations with the guard on.

  guarded_qlimit_buses = Int[]
  # narrow-range PV buses under narrow_range_mode = lock_pq: they stay PV,
  # a limit they reach clamps them, and the active set releases them only
  # on a converged iterate (narrow_band_mask below)
  qlimit_lock_on_hit_buses = Int[]
  if qlimits_enabled && qlimit_guard
    guarded_qlimit_buses = _perf_profile_time!(performance_profile, :qlimit_guard_preprocess) do
      _apply_qlimit_guard_to_rectangular_active_set!(net, bus_types, S, build_qload_pu(net), qmin_pu, qmax_pu; min_q_range_pu = qlimit_guard_min_q_range_pu, zero_range_mode = qlimit_guard_zero_range_mode, narrow_range_mode = qlimit_guard_narrow_range_mode, log = qlimit_guard_log, verbose = verbose, lock_on_hit = qlimit_lock_on_hit_buses)
    end
    # V0 is still the start vector here (V = copy(V0) follows below), so
    # the corrected start reaches the first Newton iteration
    _perf_profile_time!(performance_profile, :qlimit_guard_start_voltage) do
      _start_guarded_buses_from_fixed_injection!(V0, Ybus, S, guarded_qlimit_buses)
    end
  end

  # power_flow.qlimits.lock_pv_to_pq_buses (#458): the listed PV buses run
  # as PQ from the start, at their scheduled Q clamped into their limits.
  # Before #458 the list only took the buses out of PV->PQ switching, so a
  # listed bus stayed PV and the run could end with a reactive violation at
  # exactly that bus. Converted here, BEFORE the PV origin mask below, so the
  # release rule never hands a listed bus back to PV. Only with Q limits
  # enforced: the list is a Q-limit setting, like the guard above.
  if qlimits_enabled && !isempty(lock_pv_to_pq_buses)
    _lock_listed_pv_buses_as_pq!(net, bus_types, S, qmin_pu, qmax_pu, lock_pv_to_pq_buses; verbose = verbose)
  end

  # --- Active-set bookkeeping (rectangular solver) ------------------------
  nb = n  # number of buses

  # PV origin mask (guards for PQ->PV re-enable)
  pv_orig_mask = _perf_profile_time!(performance_profile, :solver_active_set_origin_mask) do
    mask = falses(nb)
    @inbounds for k in eachindex(mask)
      mask[k] = (bus_types[k] == :PV)
    end
    mask
  end
  # the narrow-range buses of the guard (lock_pq) keep their PV origin; the
  # active set releases them by the voltage rule on a converged iterate
  # only, so a band they cross with every small voltage change cannot
  # chatter in the unsettled iterates (active_set_q_limits!)
  narrow_band_mask = falses(nb)
  for bus in qlimit_lock_on_hit_buses
    narrow_band_mask[bus] = true
  end

  # Warm active set (0.30.2, N-1 and scenario workers): the base case's
  # clamped machines start as PQ at the limit they reached, set AFTER the
  # PV origin mask so they keep their PV origin and the release rule of
  # the active set stays free to undo a clamp (PQ->PV when the voltage
  # recovers). Keyed by bus NAME, which survives the island subnets'
  # renumbering. The clamp is the active set's own: PQ type, injection at
  # the limit minus the load, generator Q on the node, an event at
  # iteration 0 with its side.
  if qlimits_enabled && !isempty(qlimit_warm_clamps)
    qload_warm = build_qload_pu(net)
    for (name, side) in qlimit_warm_clamps
      bus = get(net.busDict, name, 0)
      (1 <= bus <= nb && bus_types[bus] == :PV) || continue
      (bus <= length(qmin_pu) && bus <= length(qmax_pu)) || continue
      qclamp = side === :max ? qmax_pu[bus] : qmin_pu[bus]
      isfinite(qclamp) || continue
      bus_types[bus] = :PQ
      S[bus] = ComplexF64(real(S[bus]), qclamp - qload_warm[bus])
      net.nodeVec[bus]._qƩGen = qclamp * net.baseMVA
      logQLimitHit!(net, 0, bus, side)
    end
  end

  # The four Q-limit switching parameters come from the network only. A
  # configured solve stamps them from its run configuration first
  # (_apply_qlimit_net_parameters! in _runpf_config_once!), so an auto-mode
  # rewrite of the keys reaches the attempt, and the classic outer loop and
  # the final Q-limit check read the same values as the active set here.
  cooldown_iters = net.cooldown_iters
  q_hyst_pu = net.q_hyst_pu
  # voltage margin of the PQ->PV release (#375)
  reenable_v_hyst_pu = net.reenable_v_hyst_pu
  # size bound of the final Q-limit check; never below the hysteresis in use
  final_q_accept_pu = max(net.final_q_accept_pu, q_hyst_pu)
  allow_reenable = (cooldown_iters > 0) || (q_hyst_pu > 0.0)
  qlimit_mode in (:switch_to_pq, :adjust_vset) || error("Unsupported qlimit_mode=$(qlimit_mode). Supported: :switch_to_pq, :adjust_vset.")
  qlimit_max_outer > 0 || error("qlimit_max_outer must be > 0 (got $(qlimit_max_outer)).")
  qlimit_start_iter > 0 || error("qlimit_start_iter must be > 0 (got $(qlimit_start_iter)).")
  qlimit_start_mode = qlimit_start_mode === :auto_q_delta ? :auto : qlimit_start_mode
  qlimit_start_mode in (:iteration, :auto, :iteration_or_auto) || error("Unsupported qlimit_start_mode=$(qlimit_start_mode). Supported: :iteration, :auto, :iteration_or_auto.")
  qlimit_auto_q_delta_pu >= 0.0 || error("qlimit_auto_q_delta_pu must be >= 0 (got $(qlimit_auto_q_delta_pu)).")
  qlimit_guard_violation_mode in (:delayed_switch, :lock_pq, :ignore) || error("Unsupported qlimit_guard_violation_mode=$(qlimit_guard_violation_mode). Supported: :delayed_switch, :lock_pq, :ignore.")
  isfinite(qlimit_guard_violation_threshold_pct) && qlimit_guard_violation_threshold_pct >= 0.0 || error("qlimit_guard_violation_threshold_pct must be finite and >= 0 (got $(qlimit_guard_violation_threshold_pct)).")

  controllers, base_vset, adjust_counter, qlimit_trace_internal = _perf_profile_time!(performance_profile, :solver_active_set_setup) do
    controllers_ = qlimit_mode == :adjust_vset ? _build_vset_adjust_controllers(net) : Dict{Int,NamedTuple{(:prosumer_idx, :config),Tuple{Int,VoltageAdjustConfig}}}()
    (controllers_, copy(Vset), zeros(Int, nb), _resolve_qlimit_trace_buses(net, qlimit_trace_buses))
  end
  qlimit_trace_enabled = !isempty(qlimit_trace_internal)
  if qlimit_trace_enabled
    missing = setdiff(collect(qlimit_trace_buses), [_qlimit_original_bus_id(net, bus) for bus in qlimit_trace_internal])
    isempty(missing) || @warn "qlimit_trace_buses entries not found in network" missing = missing
    println("Q-limit trace enabled for BUS_I values: ", [_qlimit_original_bus_id(net, bus) for bus in qlimit_trace_internal])
  end

  # for the wrong-branch hint only (_wrong_branch_pst_start_hint): Newton
  # starts without angles on a net with phase shifters while
  # power_flow.start_mode.rotate_behind_pst is off. Tested on the final start
  # vector, after the start projection, the current-iteration and APSLF
  # starts and the Q-limit guard start, since each of them can replace the
  # angles of initialVrect (the DC candidate carries the shift angles).
  start_without_angles_behind_pst = !start_rotate_behind_pst && _has_in_service_phase_shift(net) && _start_without_angles(V0, slack_idx)

  # 5) NR-Loop
  V = copy(V0)
  history = Float64[]
  # per iteration: the largest mismatch before the Q-limit handling switched
  # a bus (history[end] is overwritten with the value after the switch) and
  # whether it switched one; the reason of a run at max_iter is read from
  # both (_max_iter_stop_reason)
  pre_switch_history = Float64[]
  type_switched = Bool[]
  step_diagnostics = NamedTuple[]
  merit_step_diagnostics = merit_enabled ? NamedTuple[] : nothing
  tr_radius_ref = trust_region_enabled ? Ref(trust_region_initial_radius) : nothing
  tr_step_diagnostics = trust_region_enabled ? NamedTuple[] : nothing
  best_finite_mismatch = Inf
  best_finite_iteration = 0
  best_finite_voltage = nothing
  last_finite_iteration = 0
  last_finite_voltage = nothing
  first_nonfinite_iteration = 0
  first_nonfinite_voltage = nothing
  # the buffers of the two finite snapshots of the host loop below, filled in
  # place each iteration instead of a new copy of V (two per iteration)
  last_finite_buffer = ComplexF64[]
  best_finite_buffer = ComplexF64[]
  converged = false
  iters = 0
  rejection_reason = :nr_mismatch_not_converged
  rectangular_workspace_reason = :disabled
  rectangular_workspace_preallocated = false
  if !rectangular_workspace_reuse || rectangular_preallocate_workspace == :off
    rectangular_workspace_reason = rectangular_workspace_reuse ? :off : :reuse_disabled
  elseif rectangular_preallocate_workspace == :on
    rectangular_workspace_preallocated = true
    rectangular_workspace_reason = :forced_on
  elseif rectangular_preallocate_workspace == :auto
    # Auto mode keeps small systems allocation-light and preallocates only when
    # state size is large enough to benefit from repeated buffer reuse.
    rectangular_workspace_preallocated = nb >= rectangular_workspace_min_buses
    rectangular_workspace_reason = rectangular_workspace_preallocated ? :auto_threshold : :auto_below_threshold
  else
    error("Unsupported rectangular_preallocate_workspace=$(rectangular_preallocate_workspace). Supported: :off, :on, :auto.")
  end

  # power mode keeps the workspace and the linear-solver context (symbolic
  # analysis, factorization object, Jacobian assembly buffers) on the net
  # across solves; the context re-analyses by itself when the Jacobian
  # pattern differs, the assembly replay is invalidated when the bus types
  # changed since the last solve. Without power mode the context lifetime
  # is exactly this solve (per island on the island path); nothing is
  # shared across runpf_rectangular! invocations or threads either way.
  if power_mode
    if !(power_cache.workspace isa RectangularIterationWorkspace) || length(power_cache.workspace.qload_pu) != nb
      power_cache.workspace = RectangularIterationWorkspace(nb)
    end
    workspace = power_cache.workspace
    fill!(workspace.qload_pu, 0.0)
    fill!(workspace.current_pv_qreq_pu, NaN)
    fill!(workspace.prev_pv_qreq_pu, NaN)
    fill!(workspace.lock_mask, false)
    power_cache.linear_ctx isa PowerModeLuContext && (power_cache.context_reuse_count += 1)
    # the sparse LU of this solve (power_flow.power_mode_lu, 0.30.2): under
    # `auto` decided once per network at the first factorization of its
    # first power-mode solve (KLU's symbolic flop estimate against
    # POWER_MODE_LU_KLU_MAX_FLOPS), then kept for every later solve, also
    # after outages and other pattern changes
    linear_ctx = _power_mode_lu_select!(power_cache, power_mode_lu)
    # dishonest Newton bookkeeping (0.30.2): maximum mismatch before the
    # previous Newton step, steps taken, reused steps in total and in a row,
    # and whether the last step was a reused one
    jr_enabled = jacobian_reuse && !trust_region_enabled && linear_ctx !== nothing
    jr_prev_mis = Inf
    jr_newton_steps = 0
    jr_reused_steps = 0
    jr_consecutive = 0
    jr_last_reused = false
    jr_discarded_steps = 0
    # The kept Jacobian assembly was last built with the bus types the
    # PREVIOUS solve ENDED with (an active-set switch inside that solve
    # rebuilt it), so the fingerprint is stored at the end of every solve
    # (after the loop) and compared here with this solve's start types. It
    # used to be stored here, at the start: a solve that switched buses
    # left the assembly of its final types behind while the fingerprint
    # still named its start types, and the next solve starting from those
    # start types reused an assembly of the wrong pattern (found with the
    # warm active set: N-1 outages diverged after an earlier outage on the
    # same worker had switched buses). The sentinel 0 forces a rebuild
    # when a solve leaves by an exception before the end.
    bus_type_fp = hash(bus_types)
    if power_cache.bus_type_fingerprint != bus_type_fp || ybus_rebuilt
      linear_ctx.assembly.valid = false
    end
    power_cache.bus_type_fingerprint = UInt64(0)
  else
    workspace = RectangularIterationWorkspace(nb)
    linear_ctx = newton_linear_solver_context(linear_solver; nbus = nb)
    # dishonest Newton bookkeeping (0.30.2): maximum mismatch before the
    # previous Newton step, steps taken, reused steps in total and in a row,
    # and whether the last step was a reused one
    jr_enabled = jacobian_reuse && !trust_region_enabled && linear_ctx !== nothing
    jr_prev_mis = Inf
    jr_newton_steps = 0
    jr_reused_steps = 0
    jr_consecutive = 0
    jr_last_reused = false
    jr_discarded_steps = 0
  end
  # fixed Jacobian pattern (1.2.3): decided for this solve (auto: by the
  # bus count of the solved network) and set on its context; a change
  # against the previous power-mode solve invalidates the assembly
  fp_used, fp_reason = _set_jacobian_fixed_pattern!(linear_ctx, jacobian_fixed_pattern, jacobian_fixed_pattern_min_buses, nb, linear_solver, verbose)
  # dishonest Newton in the run log: one line when it is on, one line when
  # it is on but cannot act (no factorization object, or the trust region,
  # whose dogleg needs the current Jacobian); nothing when it is off
  if verbose > 0 && jacobian_reuse
    if trust_region_enabled
      println("Jacobian reuse ignored: the trust region needs the current Jacobian in every step.")
    elseif linear_ctx === nothing
      println("Jacobian reuse ignored: linear_solver $(linear_solver) keeps no factorisation; use umfpack_reuse or KLU.")
    else
      @printf("Jacobian reuse: on, min reduction %g, max %d steps\n", jacobian_reuse_min_reduction, jacobian_reuse_max_steps)
    end
  end
  if performance_profile !== nothing
    performance_profile[:rectangular_workspace_reuse] = rectangular_workspace_reuse
    performance_profile[:rectangular_workspace_preallocated] = rectangular_workspace_preallocated
    performance_profile[:rectangular_workspace_reason] = rectangular_workspace_reason
    performance_profile[:rectangular_workspace_nbus] = nb
    performance_profile[:rectangular_workspace_nstate] = 2 * max(nb - 1, 0)
    # the backend at the start of the solve; the final one (after an `auto`
    # decision) replaces it in _merge_linear_solver_diagnostics
    performance_profile[:linear_solver_backend] = power_mode ? _newton_context_backend(linear_ctx) : linear_solver
    performance_profile[:power_mode] = power_mode
    performance_profile[:power_mode_lu] = power_mode_lu
    performance_profile[:jacobian_reuse_min_reduction] = jacobian_reuse_min_reduction
    performance_profile[:jacobian_reuse_max_steps] = jacobian_reuse_max_steps
    # the effective update and Q-limit settings of this solve, so a library
    # caller can read what the keyword defaults resolved to (0.30.0: the
    # defaults come from DEFAULT_QLIMIT_CONFIG and DEFAULT_NEWTON_UPDATE)
    performance_profile[:newton_update] = newton_update
    performance_profile[:qlimit_start_iter] = qlimit_start_iter
    performance_profile[:qlimit_start_mode] = qlimit_start_mode
    performance_profile[:qlimit_guard] = qlimit_guard
    performance_profile[:qlimit_guard_min_q_range_pu] = qlimit_guard_min_q_range_pu
    performance_profile[:qlimit_guard_narrow_range_mode] = qlimit_guard_narrow_range_mode
    performance_profile[:qlimit_guard_violation_mode] = qlimit_guard_violation_mode
    performance_profile[:qlimit_guard_max_switches] = qlimit_guard_max_switches
    performance_profile[:final_q_accept_pu] = final_q_accept_pu
  end

  if verbose > 1
    @info "Starting rectangular complex NR power flow..."
    @info "Initial complex voltages V0:" V0
    @info "Slack bus index:" slack_idx
    @info "maxiter = $maxiter, tol = $tol ($(format_tolerance_physical(tol, Sbase))), damp = $damp, autodamp = $autodamp, autodamp_min = $autodamp_min, newton_update = $newton_update, start_projection = $start_projection"
  end

  qlimit_active_set_changes = 0
  qlimit_reenable_events = 0
  # iterations in which the active set converted or released a bus; the
  # wrong-branch check counts the plain Newton steps without them
  qlimit_switch_iterations = 0
  # Main Newton-Raphson loop in rectangular coordinates. One iteration:
  #   injections (if voltage-dependent) -> mismatch -> Q-limit active set ->
  #   Jacobian + linear solve -> step acceptance -> voltage update.
  # The Q-limit handling sits INSIDE the loop because a PV->PQ switch changes
  # the equation system and hence the Jacobian's sparsity pattern.
  # A network (or AC island) that is its reference bus alone has no unknown:
  # magnitude and angle are fixed by the reference, and its infeed covers
  # whatever load sits at the bus. Newton has nothing to solve, and the loop
  # below reduced over the empty mismatch vector (ArgumentError on
  # case_ACTIVSg2000, N-1 outage B_2WT_13_1006_1005, a generator left alone
  # behind its outaged unit transformer, a common N-1 case). Such a run is
  # converged in 0 iterations; the status names it (`no_unknowns`).
  no_unknowns = isempty(mismatch_rectangular(Ybus, V, S, bus_types, Vset, slack_idx; dslack = dslack))
  if no_unknowns
    converged = true
    rejection_reason = :none
  end
  # GPU study: inside _with_device_newton a GPU solve runs its Newton loop
  # on the device (rectangular_device_newton.jl). The loop below then starts
  # at maxiter + 1 (nothing left to do), or continues from the iterate the
  # device loop reached when a GPU error stopped it. The device loop changes
  # the solve's arrays in place; here only names that are already assigned
  # more than once in this function are rebound. A second assignment of a
  # name a closure below captures (history, bus_types, ...) would box it and
  # slow this loop for every CPU run.
  it_first = 1
  if !no_unknowns && _DEVICE_NEWTON[]
    device_req = _device_newton_request(linear_ctx; power_mode = power_mode, autodamp = autodamp, merit_enabled = merit_enabled, trust_region_enabled = trust_region_enabled, start_projection = start_projection, distributed_slack = dslack !== nothing, jacobian_reuse = jacobian_reuse, qlimit_mode = qlimit_mode, isolated_rows = isolated_rows)
    if device_req.use
      # the arguments of _handle_rectangular_qlimit_iteration! after
      # `history`, in call order (the CPU call is in the loop below)
      device_qlimit_args = (
        qmin_pu = qmin_pu,
        qmax_pu = qmax_pu,
        pv_orig_mask = pv_orig_mask,
        narrow_band_mask = narrow_band_mask,
        qlimit_mode = qlimit_mode,
        allow_reenable = allow_reenable,
        q_hyst_pu = q_hyst_pu,
        cooldown_iters = cooldown_iters,
        reenable_v_hyst_pu = reenable_v_hyst_pu,
        lock_pv_to_pq_buses = lock_pv_to_pq_buses,
        qlimit_start_mode = qlimit_start_mode,
        qlimit_start_iter = qlimit_start_iter,
        qlimit_auto_q_delta_pu = qlimit_auto_q_delta_pu,
        qlimit_trace_enabled = qlimit_trace_enabled,
        qlimit_trace_internal = qlimit_trace_internal,
        qlimit_lock_reason = qlimit_lock_reason,
        qlimit_max_outer = qlimit_max_outer,
        controllers = controllers,
        base_vset = base_vset,
        adjust_counter = adjust_counter,
        qlimit_guard_max_switches = qlimit_guard_max_switches,
        qlimit_guard_freeze_after_repeated_switching = qlimit_guard_freeze_after_repeated_switching,
        qlimit_guard_violation_mode = qlimit_guard_violation_mode,
        qlimit_guard_violation_threshold_pct = qlimit_guard_violation_threshold_pct,
        tol = tol,
        verbose = verbose,
        max_console_rows = pv_table_rows,
        performance_profile = performance_profile,
        dslack = dslack,
      )
      device_in = DeviceNewtonInput(net, Ybus, V, V0, S, bus_types, Vset, slack_idx, maxiter, tol, damp, autodamp_min, newton_update, has_vdep_control, isolated_rows, dPinj_dVm, dQinj_dVm, qlimits_enabled, device_qlimit_args, workspace, performance_profile, linear_ctx, check_cancel, set_phase, verbose)
      device_out = _run_device_newton(device_in)
      if device_out !== nothing
        V = device_out.V
        it_first = device_out.next_it
        iters = device_out.iters
        converged = device_out.converged
        rejection_reason = device_out.rejection_reason
        append!(history, device_out.history)
        append!(pre_switch_history, device_out.pre_switch_history)
        append!(type_switched, device_out.type_switched)
        append!(step_diagnostics, device_out.step_diagnostics)
        best_finite_mismatch = device_out.best_finite_mismatch
        best_finite_iteration = device_out.best_finite_iteration
        best_finite_voltage = device_out.best_finite_voltage
        last_finite_iteration = device_out.last_finite_iteration
        last_finite_voltage = device_out.last_finite_voltage
        first_nonfinite_iteration = device_out.first_nonfinite_iteration
        first_nonfinite_voltage = device_out.first_nonfinite_voltage
        qlimit_active_set_changes = device_out.qlimit_active_set_changes
        qlimit_reenable_events = device_out.qlimit_reenable_events
        qlimit_switch_iterations = device_out.qlimit_switch_iterations
        jr_newton_steps = device_out.newton_steps
      end
    elseif linear_ctx isa AbstractGpuNewtonContext
      linear_ctx.note = string(linear_ctx.note, "; device Newton loop not used: ", device_req.reason)
    end
  end
  for it = it_first:(no_unknowns ? 0 : maxiter)
    set_phase("newton_iteration")
    iters = it

    # Q(U)/P(U) controllers make the specified injection a function of the
    # current voltage, so S has to be rebuilt each iteration instead of once.
    if has_vdep_control
      S, dPinj_dVm, dQinj_dVm = _perf_profile_time!(performance_profile, :iteration_controlled_injections) do
        buildControlledSVec(net, V)
      end
      # the rebuild covers every bus; an isolated bus stays a neutral row.
      # Without this its schedule came back each iteration and left a
      # residual no Newton step can remove (N-1 on case6495rte with its 91
      # P(U)/Q(U) controllers: every outage that cut off a loaded bus
      # stagnated at that load instead of solving the remaining network)
      @inbounds for k in isolated_rows
        S[k] = 0.0 + 0.0im
        dPinj_dVm[k] = 0.0
        dQinj_dVm[k] = 0.0
      end
      # the same for a Q-limit clamp (active set, guard, lock list, warm
      # clamps): without this the regulating unit of a clamped bus was back
      # at its scheduled Q each iteration
      _reapply_qlimit_clamps!(S, dQinj_dVm, net, bus_types, V)
    end

    # Mismatch with current bus_types and (possibly) voltage-dependent S.
    # With distributed slack: at the accepted lambda (trial scale 0).
    _dslack_set_trial!(dslack, 0.0)
    F = _perf_profile_time!(performance_profile, :iteration_mismatch) do
      mismatch_rectangular(Ybus, V, S, bus_types, Vset, slack_idx; dslack = dslack)
    end
    # abort check per Newton iteration (see sparlectra_check_abort): a
    # long run on a large network stops within one iteration instead of
    # running to max_iter after the user pressed abort
    sparlectra_check_abort()
    # the memory guard of the GC pause (runtime.gc_pause), once per iteration
    _gc_pause_guard!()
    # the same maximum as maximum(abs.(F)), without the temporary vector
    max_mis = maximum(abs, F)
    push!(history, max_mis)
    push!(pre_switch_history, max_mis)
    push!(type_switched, false)
    if isfinite(max_mis)
      # Keep the best and the most recent finite state. A diverging run can
      # still be reported usefully ("best iterate was X at iteration k"), and
      # the rescue paths fall back on these snapshots.
      last_finite_iteration = it
      last_finite_voltage = copyto!(resize!(last_finite_buffer, length(V)), V)
      if max_mis < best_finite_mismatch
        best_finite_mismatch = max_mis
        best_finite_iteration = it
        best_finite_voltage = copyto!(resize!(best_finite_buffer, length(V)), V)
      end
    else
      # NaN/Inf mismatch: the iteration has blown up. Continuing would only
      # propagate non-finite values, so stop here and keep the last good state
      # for the diagnostics.
      first_nonfinite_iteration == 0 && (first_nonfinite_iteration = it; first_nonfinite_voltage = copy(V))
      converged = false
      rejection_reason = :nr_nonfinite
      break
    end
    if rectangular_workspace_preallocated
      resize!(workspace.rhs_vector, length(F))
      copyto!(workspace.rhs_vector, F)
    end

    (verbose > 1) && @debug "Rectangular NR iteration" iter = it max_mismatch = max_mis

    # --- Q-Limit Active Set: PV -> PQ, optional PQ -> PV (rectangular) ------
    set_phase("q_limit_processing")
    qlimit_iter =
      qlimits_enabled ?
      _handle_rectangular_qlimit_iteration!(
        net,
        it,
        nb,
        Ybus,
        V,
        S,
        bus_types,
        Vset,
        slack_idx,
        workspace,
        history,
        qmin_pu,
        qmax_pu,
        pv_orig_mask,
        narrow_band_mask,
        qlimit_mode,
        allow_reenable,
        q_hyst_pu,
        cooldown_iters,
        reenable_v_hyst_pu,
        lock_pv_to_pq_buses,
        qlimit_start_mode,
        qlimit_start_iter,
        qlimit_auto_q_delta_pu,
        qlimit_trace_enabled,
        qlimit_trace_internal,
        qlimit_lock_reason,
        qlimit_max_outer,
        controllers,
        base_vset,
        adjust_counter,
        qlimit_guard_max_switches,
        qlimit_guard_freeze_after_repeated_switching,
        qlimit_guard_violation_mode,
        qlimit_guard_violation_threshold_pct,
        tol,
        verbose,
        pv_table_rows,
        performance_profile,
        dslack,
      ) : (F = F, max_mis = max_mis, changed = false, reenabled = false, converged_this_iter = max_mis <= tol)
    check_cancel()
    F = qlimit_iter.F
    max_mis = qlimit_iter.max_mis
    changed = qlimit_iter.changed
    reenabled = qlimit_iter.reenabled
    converged_this_iter = qlimit_iter.converged_this_iter
    changed && (qlimit_active_set_changes += 1)
    reenabled && (qlimit_reenable_events += 1)
    (changed || reenabled) && (qlimit_switch_iterations += 1; type_switched[end] = true)
    # Converged only counts when the active set stayed put in the same
    # iteration: a small mismatch right after a PV<->PQ switch describes the
    # OLD equation system, not the one now in force.
    # dishonest Newton: an iterate reached by a reused (chord) step is within
    # the tolerance but not as close to the solution as an honest Newton
    # step would bring it; one honest step follows before the run counts as
    # converged, so the final state equals the honest solution within the
    # tolerance (measured without this step: 7.0e-8 pu on mvlv1004 against
    # honest Newton at tol 1e-8). Not on the last allowed iteration, which
    # accepts as before.
    jr_polish = jr_last_reused && converged_this_iter && !(changed || reenabled) && it < maxiter
    if converged_this_iter && !(changed || reenabled) && !jr_polish
      converged = true
      rejection_reason = :none
      break
    end
    # --- Newton step (FD or analytic) -----------------------------------
    # Builds the Jacobian, solves the linear system and applies the step,
    # including the optional globalization strategies (damping, Armijo merit
    # line search, trust region). Two failure modes are not bugs but legitimate
    # non-convergence and are caught below; anything else is rethrown.
    # dishonest Newton: the previous step cut the maximum mismatch by at
    # least jacobian_reuse_min_reduction, so this step solves with the
    # previous factorization. A reused step that did not reduce the mismatch
    # by the factor fails the same test, so the next step refactorizes; the
    # reused step itself is kept (its iterate is where the mismatch was
    # measured, and the honest step from there is the normal Newton path).
    # Never in the first two steps, never right after an active-set switch,
    # at most jacobian_reuse_max_steps in a row, never for the honest final
    # step that follows a converged chord step.
    jr_reuse_now = jr_enabled && jr_newton_steps >= 2 && !(changed || reenabled) && !jr_polish &&
                   jr_consecutive < jacobian_reuse_max_steps && isfinite(max_mis) && jr_prev_mis >= jacobian_reuse_min_reduction * max_mis
    try
      set_phase("linear_solve")
      # the iterate before the step and its lambda: a discarded reused step
      # restarts from them (the step returns a new vector, V is not mutated)
      V_before = V
      lambda_before = dslack === nothing ? 0.0 : dslack.lambda
      V = _perf_profile_time!(performance_profile, :iteration_newton_step) do
        complex_newton_step_rectangular(
          Ybus,
          V,
          S;
          slack_idx = slack_idx,
          damp = damp,
          autodamp = autodamp,
          autodamp_min = autodamp_min,
          newton_update = newton_update,
          bus_types = bus_types,
          Vset = Vset,
          dPinj_dVm = dPinj_dVm,
          dQinj_dVm = dQinj_dVm,
          performance_profile = performance_profile,
          step_diagnostics = step_diagnostics,
          merit_enabled = merit_enabled,
          armijo_c1 = merit_armijo_c1,
          scale_p = merit_scale_p,
          scale_q = merit_scale_q,
          scale_v = merit_scale_v,
          fallback_max_mismatch = merit_fallback_max_mismatch,
          active_set_changed = (changed || reenabled),
          merit_log = merit_step_diagnostics,
          trust_region_enabled = trust_region_enabled,
          tr_radius_ref = tr_radius_ref,
          tr_min_radius = trust_region_min_radius,
          tr_max_radius = trust_region_max_radius,
          tr_eta_accept = trust_region_eta_accept,
          tr_shrink_factor = trust_region_shrink_factor,
          tr_expand_factor = trust_region_expand_factor,
          tr_expand_threshold = trust_region_expand_threshold,
          tr_step_mode = trust_region_step_mode,
          tr_log = tr_step_diagnostics,
          linear_ctx = linear_ctx,
          dslack = dslack,
          reuse_factorization = jr_reuse_now,
        )
      end
      # dishonest Newton, rule 3: a reused step that did not cut the maximum
      # mismatch by jacobian_reuse_min_reduction is discarded and replaced
      # by the honest step from the same iterate, so the path continues as
      # honest Newton would (case2848rte: a kept weak chord step moved the
      # run onto another low-voltage root). One mismatch evaluation per
      # reused step pays for the check.
      if jr_reuse_now
        _dslack_set_trial!(dslack, 0.0)
        F_check = mismatch_rectangular(Ybus, V, S, bus_types, Vset, slack_idx; dslack = dslack)
        if !(maximum(abs, F_check) * jacobian_reuse_min_reduction <= max_mis)
          jr_discarded_steps += 1
          jr_reuse_now = false
          dslack !== nothing && (dslack.lambda = lambda_before)
          V = _perf_profile_time!(performance_profile, :iteration_newton_step) do
            complex_newton_step_rectangular(
              Ybus,
              V_before,
              S;
              slack_idx = slack_idx,
              damp = damp,
              autodamp = autodamp,
              autodamp_min = autodamp_min,
              newton_update = newton_update,
              bus_types = bus_types,
              Vset = Vset,
              dPinj_dVm = dPinj_dVm,
              dQinj_dVm = dQinj_dVm,
              performance_profile = performance_profile,
              step_diagnostics = step_diagnostics,
              merit_enabled = merit_enabled,
              armijo_c1 = merit_armijo_c1,
              scale_p = merit_scale_p,
              scale_q = merit_scale_q,
              scale_v = merit_scale_v,
              fallback_max_mismatch = merit_fallback_max_mismatch,
              active_set_changed = (changed || reenabled),
              merit_log = merit_step_diagnostics,
              trust_region_enabled = trust_region_enabled,
              tr_radius_ref = tr_radius_ref,
              tr_min_radius = trust_region_min_radius,
              tr_max_radius = trust_region_max_radius,
              tr_eta_accept = trust_region_eta_accept,
              tr_shrink_factor = trust_region_shrink_factor,
              tr_expand_factor = trust_region_expand_factor,
              tr_expand_threshold = trust_region_expand_threshold,
              tr_step_mode = trust_region_step_mode,
              tr_log = tr_step_diagnostics,
              linear_ctx = linear_ctx,
              dslack = dslack,
              reuse_factorization = false,
            )
          end
        end
      end
      jr_prev_mis = max_mis
      jr_newton_steps += 1
      jr_reuse_now && (jr_reused_steps += 1)
      jr_consecutive = jr_reuse_now ? jr_consecutive + 1 : 0
      jr_last_reused = jr_reuse_now
      check_cancel()
    catch step_error
      if _is_rectangular_linear_step_failure(step_error)
        verbose > 0 && @warn "Rectangular Newton step failed because the linear Jacobian solve was singular; returning non-convergence." iteration = it max_mismatch = max_mis exception = (typeof(step_error), sprint(showerror, step_error))
        converged = false
        rejection_reason = :singular_newton_step
        break
      end
      if step_error isa RectangularTrustRegionCollapsed
        verbose > 0 && @warn "Rectangular Newton step failed because the trust-region radius collapsed below min_radius; returning non-convergence." iteration = it max_mismatch = max_mis radius = tr_radius_ref[]
        converged = false
        rejection_reason = :trust_region_collapsed
        break
      end
      rethrow(step_error)
    end

    # Keep slack voltage fixed (safety belt).
    # The slack has no residual row, so the step must not move it. Rounding in
    # the linear solve can still nudge it; resetting it explicitly costs
    # nothing and keeps the reference exact.
    _perf_profile_time!(performance_profile, :iteration_state_update) do
      V[slack_idx] = V0[slack_idx]
      _perf_profile_push_iteration!(performance_profile, (iteration = it, max_mismatch = max_mis, qlimit_changed = changed, qlimit_reenabled = reenabled))
    end
  end

  if verbose > 0 && jr_enabled
    println("Jacobian reuse: ", jr_reused_steps, " reused steps, ", jr_newton_steps - jr_reused_steps, " refactorisations, ", jr_discarded_steps, " reused steps discarded")
  end
  # the loop used up max_iter (every other exit sets its own reason): the
  # last iterations decide between iteration limit, type identification
  # divergence and numerical divergence
  if !converged && rejection_reason === :nr_mismatch_not_converged
    rejection_reason = _max_iter_stop_reason(pre_switch_history, type_switched, tol)
  end

  # The loop above can exit (converged break, non-converged break, or normal
  # exhaustion) while "q_limit_processing" or "newton_iteration" is still the
  # active phase label: with no further set_phase() call afterward, all of
  # steps 6-8 below (voltage/injection writeback, Q-limit summary
  # finalization, wrong-branch checks, mismatch diagnostics) would otherwise
  # be misattributed to whichever phase happened to be active on the last
  # iteration, inflating that phase's reported time in performance.log.
  set_phase("solver_finalization")

  # 6) Update voltages back to network
  check_cancel()
  # --- mirror bus_types back into Net/node types (PV->PQ switching) ---
  _perf_profile_time!(performance_profile, :solver_final_active_set_sync) do
    _sync_rectangular_bus_types_to_net!(net, bus_types)
    # power mode: the assembly in the kept context matches the final types
    power_cache === nothing || (power_cache.bus_type_fingerprint = hash(bus_types))
  end
  # "numerical" convergence means the mismatch norm fell below tol. That is
  # necessary but not sufficient: the checks below can still reject the result.
  numerical_converged = converged
  # A PV bus must actually sit at its setpoint. If the active set ended up in a
  # state where a still-PV bus misses its target voltage, the mismatch may be
  # small while the solution is not the one that was asked for.
  final_pv_voltage_residual = _perf_profile_time!(performance_profile, :solver_final_status_checks) do
    _max_rectangular_pv_voltage_residual(V, Vset, bus_types, net.qLimitEvents)
  end
  if numerical_converged && final_pv_voltage_residual > tol
    verbose > 0 && @warn "Rectangular NR convergence rejected because active PV voltage setpoint residual exceeds tolerance." max_pv_voltage_residual = final_pv_voltage_residual tolerance = tol
    converged = false
    rejection_reason = :active_pv_voltage_residual
  end

  _perf_profile_time!(performance_profile, :solver_voltage_writeback) do
    _finalize_rectangular_voltage_writeback!(net, V)
  end

  # 7) Compute bus injections from final voltages  
  Sbus_pu, Sbus_MVA = _perf_profile_time!(performance_profile, :solver_final_injection_vectors) do
    _compute_rectangular_final_injections(Ybus, V, Sbase)
  end

  @debug "Final Voltages Mag = " [abs.(V)...]
  @debug "Final Voltages Ang = " [angle.(V) .* (180.0 / π)...]

  _perf_profile_time!(performance_profile, :solver_result_bus_writeback) do
    _write_rectangular_bus_power_results!(net, nodes, Sbus_MVA)
  end

  # 8) Update total bus power (sum of complex injections in p.u.)
  p, q = _write_rectangular_total_bus_power!(net, Sbus_pu, Sbase, verbose, performance_profile)

  qlimit_summary = nothing
  final_q_check = nothing
  branch_quality = _wrong_branch_not_checked_result()
  wrong_branch_rescue_attempted = false
  wrong_branch_rescue_reason = :disabled
  if numerical_converged && qlimits_enabled
    qlimit_status = _perf_profile_time!(performance_profile, :solver_final_qlimit_summary) do
      _finalize_rectangular_qlimit_summary(
        net,
        V,
        Sbus_pu,
        bus_types,
        qmin_pu,
        qmax_pu,
        converged,
        rejection_reason;
        verbose = verbose,
        qlimit_trace_enabled = qlimit_trace_enabled,
        q_hyst_pu = q_hyst_pu,
        final_q_accept_pu = final_q_accept_pu,
        tol = tol,
        pv_table_rows = pv_table_rows,
        qlimit_guard_accept_bounded_violations = qlimit_guard_accept_bounded_violations,
        qlimit_guard_max_remaining_violations = qlimit_guard_max_remaining_violations,
      )
    end
    qlimit_summary = qlimit_status.qlimit_summary
    final_q_check = qlimit_status.final_q_check
    converged = qlimit_status.converged
    rejection_reason = qlimit_status.rejection_reason
  end
  # The wrong-branch check judges every numerically converged AC state,
  # with or without Q limits: a low-voltage branch satisfies the equations
  # to the tolerance either way (case1888rte from a flat start: min Vm
  # 0.06 pu at 1e-8, unreported while the check sat inside the Q-limit
  # block).
  if numerical_converged
    wrong_branch_status = _finalize_rectangular_wrong_branch_diagnostics(
      V,
      bus_types,
      Vset,
      slack_idx,
      converged,
      rejection_reason;
      wrong_branch_detection = wrong_branch_detection,
      wrong_branch_min_vm_pu = wrong_branch_min_vm_pu,
      wrong_branch_max_vm_pu = wrong_branch_max_vm_pu,
      wrong_branch_max_angle_spread_deg = wrong_branch_max_angle_spread_deg,
      wrong_branch_max_branch_angle_deg = wrong_branch_max_branch_angle_deg,
      wrong_branch_min_low_vm_count = wrong_branch_min_low_vm_count,
      wrong_branch_min_vn_kV = wrong_branch_min_vn_kV,
      wrong_branch_low_vm_share = wrong_branch_low_vm_share,
      wrong_branch_max_bus_angle_deg = wrong_branch_max_bus_angle_deg,
      wrong_branch_max_plain_steps = wrong_branch_max_plain_steps,
      wrong_branch_collapse_vm_pu = wrong_branch_collapse_vm_pu,
      wrong_branch_max_reference_branch_angle_deg = wrong_branch_max_reference_branch_angle_deg,
      plain_steps = max(iters - qlimit_switch_iterations, 0),
      net = net,
    )
    branch_quality = wrong_branch_status.branch_quality
    converged = wrong_branch_status.converged
    rejection_reason = wrong_branch_status.rejection_reason
    wrong_branch_rescue_attempted = wrong_branch_status.wrong_branch_rescue_attempted
    wrong_branch_rescue_reason = wrong_branch_status.wrong_branch_rescue_reason
  end

  mismatch_diagnostics = _perf_profile_time!(performance_profile, :solver_final_mismatch_diagnostics) do
    _rectangular_mismatch_diagnostics(Ybus, V, S, bus_types, Vset, slack_idx, final_pv_voltage_residual; light = power_mode, net, history, step_diagnostics, best_finite_iteration, best_finite_voltage, last_finite_iteration, last_finite_voltage, first_nonfinite_iteration, first_nonfinite_voltage)
  end

  switch_counts, oscillating_buses, max_switching_exceeded, q_limit_active_set_ok, converged, rejection_reason, final_reason, final_status, status = _perf_profile_time!(performance_profile, :solver_status_bookkeeping) do
    switch_counts_ = qlimit_switch_counts(net)
    oscillating_buses_ = count(>=(max(qlimit_guard_max_switches, 1)), values(switch_counts_))
    max_switching_exceeded_ = qlimit_guard_freeze_after_repeated_switching && oscillating_buses_ > 0
    q_limit_active_set_ok_ = numerical_converged && final_pv_voltage_residual <= tol && (isnothing(final_q_check) || final_q_check.violations == 0 || (qlimit_guard_accept_bounded_violations && final_q_check.violations <= qlimit_guard_max_remaining_violations)) && !max_switching_exceeded_
    converged_ = converged
    rejection_reason_ = rejection_reason
    if numerical_converged && max_switching_exceeded_ && !q_limit_active_set_ok_
      rejection_reason_ = :max_switching_exceeded
      converged_ = false
    end
    status_build_ = _build_rectangular_final_status(
      net,
      numerical_converged,
      q_limit_active_set_ok_,
      converged_,
      rejection_reason_,
      qlimit_summary,
      final_q_check,
      final_pv_voltage_residual,
      history,
      qlimit_active_set_changes,
      qlimit_reenable_events,
      oscillating_buses_,
      guarded_qlimit_buses,
      branch_quality,
      wrong_branch_detection,
      wrong_branch_rescue_attempted,
      wrong_branch_rescue_reason,
      mismatch_diagnostics,
      # a converged run without Q-limit handling skipped the final check on
      # purpose; the status must say so, not "no converged solution"
      (numerical_converged && !qlimits_enabled) ? :qlimits_disabled : :no_converged_solution;
      switch_counts = switch_counts_,
      max_switches = qlimit_guard_max_switches,
      pre_switch_history = pre_switch_history,
      type_switched = type_switched,
    )
    status_build_ = _merge_current_iteration_diagnostics(status_build_, performance_profile)
    status_build_ = _merge_merit_linesearch_diagnostics(status_build_, performance_profile, merit_step_diagnostics, merit_enabled)
    status_build_ = _merge_trust_region_diagnostics(status_build_, performance_profile, tr_step_diagnostics, trust_region_enabled)
    status_build_ = _merge_linear_solver_diagnostics(status_build_, performance_profile, linear_solver, linear_ctx; jacobian_reuse = jacobian_reuse, jacobian_reuse_steps = jr_reused_steps, jacobian_reuse_refactorisations = jr_newton_steps - jr_reused_steps, jacobian_reuse_discarded = jr_discarded_steps, jacobian_fixed_pattern_mode = jacobian_fixed_pattern, jacobian_fixed_pattern_reason = fp_reason, jacobian_fixed_pattern_line = _jacobian_fixed_pattern_line(jacobian_fixed_pattern, fp_reason, fp_used, nb, jacobian_fixed_pattern_min_buses, linear_solver))
    # a reference bus alone: converged without a Newton step, said in the
    # status so a run log and the island report can name the reason
    no_unknowns && (status_build_ = merge(status_build_, (status = (; status_build_.status..., no_unknowns = true),)))
    # power-mode LU (0.30.2): the choice, its source and the KLU estimate,
    # only when power mode is on (an option that is off reports nothing)
    if power_mode
      lu_status = _power_mode_lu_status(power_cache, linear_ctx, power_mode_lu)
      status_build_ = merge(status_build_, (status = (; status_build_.status..., lu_status...),))
      if performance_profile isa AbstractDict
        for (k, v) in pairs(lu_status)
          performance_profile[k] = v
        end
      end
    end
    status_build_ = _merge_distributed_slack_diagnostics(status_build_, performance_profile, net, dslack, Sbase, verbose)
    # Lazy Jacobian condition estimate over the EXACT system this solve
    # factored (post-merge topology, final Q-limit active set, final
    # voltages). Stored as a cached closure: the solve pays nothing, the
    # estimate is computed only when a report asks for it (classic result
    # log, run metadata, diagnose.log). The closure reduces to the
    # active (non-isolated) subsystem first, because de-energized buses
    # make the full Jacobian structurally singular; with distributed slack
    # it rates the core PF Jacobian without the appended lambda row and
    # column. See _make_rectangular_condest_thunk in condition_number.jl.
    status_build_ = merge(status_build_, (status = (; status_build_.status..., jacobian_condest = _make_rectangular_condest_thunk(Ybus, V, bus_types, Vset, slack_idx, net.isoNodes)),))
    status_build_ = merge(status_build_, (status = (; status_build_.status..., start_without_angles_behind_pst = start_without_angles_behind_pst),))
    final_reason_ = status_build_.final_reason
    final_status_ = status_build_.final_status
    status_ = _store_and_print_rectangular_final_status!(net, status_build_.status, verbose)
    (switch_counts_, oscillating_buses_, max_switching_exceeded_, q_limit_active_set_ok_, converged_, rejection_reason_, final_reason_, final_status_, status_)
  end
  # P(U)/Q(U) generation at the solved voltage onto the nodes, only when the
  # solve converged and every final check accepted it. It runs after the
  # Q-limit summary and the wrong-branch check, which read the injections,
  # not these node values.
  converged && _write_controlled_generation!(net)
  if verbose > 0
    qlimits_enabled && _print_qlimit_active_set_summary(stdout, status)
  end
  # a switched-off detection prints nothing (issue #387): the block used to
  # appear with NOT_CHECKED and NaN metrics on every solve
  rescue_requested = wrong_branch_rescue || wrong_branch_detection == :rescue
  if verbose > 0 && wrong_branch_detection !== :off && status.branch_quality_status === :not_checked
    # not evaluated (no converged solution): one line, no metrics (0.30.1)
    println(stdout, "Wrong-branch check: not checked (", String(status.branch_quality_reason), ")")
  elseif verbose > 0 && wrong_branch_detection !== :off
    println(stdout, "Wrong-branch check:")
    @printf(stdout, "  status           = %s\n", uppercase(String(status.branch_quality_status)))
    @printf(stdout, "  detection_mode   = %s\n", String(status.wrong_branch_detection))
    @printf(stdout, "  reason           = %s\n", String(status.branch_quality_reason))
    @printf(stdout, "  min_vm_pu        = %.6f\n", status.branch_quality_metrics.min_vm_pu)
    @printf(stdout, "  max_vm_pu        = %.6f\n", status.branch_quality_metrics.max_vm_pu)
    @printf(stdout, "  low_vm_count     = %d\n", status.branch_quality_metrics.low_vm_count)
    @printf(stdout, "  angle_spread_deg = %.6f\n", status.branch_quality_metrics.angle_spread_deg)
    @printf(stdout, "  max_branch_angle = %.6f\n", status.branch_quality_metrics.max_branch_angle_deg)
    @printf(stdout, "  violation_count  = %d\n", status.branch_quality_metrics.branch_angle_violation_count)
    # issue #462: the angle across the reference bus's own branches
    isfinite(status.branch_quality_metrics.reference_branch_angle_deg) && @printf(stdout, "  ref_branch_angle = %.6f (branch %s)\n", status.branch_quality_metrics.reference_branch_angle_deg, status.branch_quality_metrics.reference_branch)
    !isnothing(status.branch_quality_metrics.worst_branch) && @printf(stdout, "  worst_branch     = %s\n", string(status.branch_quality_metrics.worst_branch))
    # the rescue lines only when a rescue was requested (off prints no
    # sub-parameters, 0.30.1)
    if rescue_requested
      @printf(stdout, "  rescue_requested = %s\n", string(rescue_requested))
      @printf(stdout, "  rescue_attempted = %s\n", string(status.wrong_branch_rescue_attempted))
      @printf(stdout, "  rescue_reason    = %s\n", String(status.wrong_branch_rescue_reason))
    end
  end

  return iters, converged ? 0 : 1
end

"""
    runpf_rectangular!(net, maxIte, tolerance=1e-4, verbose=0; kwargs...) -> (iterations, status)

Positional overload of `runpf_rectangular!` with the signature and solver
keywords of the positional `runpf!`. It forwards to the keyword method on
`net` as given: no link contraction, no island split, no `auto_slack`.
`runpf!` calls it once per contracted network or island. `status == 0`
indicates convergence.
"""
function runpf_rectangular!(
  net::Net,
  maxIte::Int,
  tolerance::Float64 = DEFAULT_POWERFLOW_TOL,
  verbose::Int = 0;
  method::Symbol = :rectangular,
  damp = 1.0,
  autodamp::Bool = false,
  autodamp_min::Float64 = 0.05,
  newton_update::Symbol = DEFAULT_NEWTON_UPDATE,
  power_mode::Bool = false,
  power_mode_lu::Symbol = DEFAULT_POWER_MODE_LU,
  jacobian_reuse::Bool = DEFAULT_JACOBIAN_REUSE,
  jacobian_reuse_min_reduction::Float64 = DEFAULT_JACOBIAN_REUSE_MIN_REDUCTION,
  jacobian_reuse_max_steps::Int = DEFAULT_JACOBIAN_REUSE_MAX_STEPS,
  jacobian_fixed_pattern::Symbol = DEFAULT_JACOBIAN_FIXED_PATTERN,
  jacobian_fixed_pattern_min_buses::Int = DEFAULT_JACOBIAN_FIXED_PATTERN_MIN_BUSES,
  qlimit_warm_clamps::Dict{String,Symbol} = Dict{String,Symbol}(),
  merit_enabled::Bool = false,
  merit_armijo_c1::Float64 = 1.0e-4,
  merit_scale_p::Float64 = 1.0,
  merit_scale_q::Float64 = 1.0,
  merit_scale_v::Float64 = 1.0,
  merit_fallback_max_mismatch::Bool = true,
  trust_region_enabled::Bool = false,
  trust_region_initial_radius::Float64 = 1.0,
  trust_region_min_radius::Float64 = 1e-4,
  trust_region_max_radius::Float64 = 10.0,
  trust_region_eta_accept::Float64 = 0.1,
  trust_region_shrink_factor::Float64 = 0.5,
  trust_region_expand_factor::Float64 = 2.0,
  trust_region_expand_threshold::Float64 = 0.75,
  trust_region_step_mode::Symbol = :scaled,
  opt_flatstart::Bool = net.flatstart,
  pv_table_rows::Int = 30,
  validate_limits_after_pf::Bool = false,
  q_limit_violation_headroom::Float64 = 0.0,
  lock_pv_to_pq_buses::AbstractVector{Int} = Int[],
  qlimit_mode::Symbol = :switch_to_pq,
  qlimit_max_outer::Int = 30,
  start_projection::Bool = false,
  start_projection_try_dc_start::Bool = true,
  start_projection_try_blend_scan::Bool = true,
  start_projection_branch_guard::Bool = true,
  start_projection_measure_candidates::Bool = true,
  start_projection_accept_unmeasured_dc_start::Bool = false,
  start_projection_blend_lambdas::AbstractVector{<:Real} = [0.25, 0.5, 0.75],
  start_projection_dc_angle_limit_deg::Float64 = 60.0,
  start_projection_requested_angle_mode::Symbol = :classic,
  start_projection_requested_voltage_mode::Symbol = :classic,
  start_projection_ratio_profile::Bool = false,
  start_rotate_behind_pst::Bool = false,
  start_current_iteration_enabled::Bool = false,
  start_current_iteration_max_iter::Int = 10,
  start_current_iteration_tol::Float64 = 1.0e-3,
  start_current_iteration_damping::Float64 = 0.5,
  start_current_iteration_accept_only_if_improved::Bool = true,
  start_current_iteration_min_improvement_factor::Float64 = 0.98,
  start_current_iteration_vm_min_pu::Float64 = 0.5,
  start_current_iteration_vm_max_pu::Float64 = 1.5,
  start_current_iteration_max_angle_step_deg::Float64 = 30.0,
  start_current_iteration_only_for_large_cases::Bool = false,
  apslf_start_enabled::Bool = false,
  apslf_start_order::Int = 40,
  qlimit_start_iter::Int = DEFAULT_QLIMIT_CONFIG.start_iter,
  qlimit_start_mode::Symbol = DEFAULT_QLIMIT_CONFIG.start_mode,
  qlimit_auto_q_delta_pu::Float64 = 1e-4,
  qlimit_trace_buses::AbstractVector{Int} = Int[],
  qlimit_lock_reason::Symbol = :manual,
  qlimit_guard::Bool = DEFAULT_QLIMIT_CONFIG.guard,
  qlimit_guard_min_q_range_pu::Float64 = DEFAULT_QLIMIT_CONFIG.guard_min_q_range_pu,
  qlimit_guard_zero_range_mode::Symbol = :lock_pq,
  qlimit_guard_narrow_range_mode::Symbol = DEFAULT_QLIMIT_CONFIG.guard_narrow_range_mode,
  qlimit_guard_log::Bool = true,
  qlimit_guard_max_switches::Int = DEFAULT_QLIMIT_CONFIG.guard_max_switches,
  qlimit_guard_accept_bounded_violations::Bool = false,
  qlimit_guard_max_remaining_violations::Int = 0,
  qlimit_guard_freeze_after_repeated_switching::Bool = true,
  qlimit_guard_violation_mode::Symbol = DEFAULT_QLIMIT_CONFIG.guard_violation_mode,
  qlimit_guard_violation_threshold_pct::Float64 = DEFAULT_QLIMIT_CONFIG.guard_violation_threshold_pct,
  qlimits_enabled::Bool = true,
  qlimit_enforcement_mode::Symbol = :active_set,
  wrong_branch_detection::Symbol = :warn,
  wrong_branch_rescue::Bool = false,
  wrong_branch_min_vm_pu::Float64 = 0.70,
  wrong_branch_max_vm_pu::Float64 = 1.30,
  wrong_branch_max_angle_spread_deg::Float64 = 180.0,
  wrong_branch_max_branch_angle_deg::Float64 = 90.0,
  wrong_branch_min_low_vm_count::Int = 1,
  wrong_branch_min_vn_kV::Float64 = 100.0,
  wrong_branch_low_vm_share::Float64 = 0.05,
  wrong_branch_max_bus_angle_deg::Float64 = 120.0,
  wrong_branch_max_plain_steps::Int = 20,
  wrong_branch_collapse_vm_pu::Float64 = 0.5,
  wrong_branch_max_reference_branch_angle_deg::Float64 = 90.0,
  wrong_branch_rescue_max_attempts::Int = 2,
  rectangular_workspace_reuse::Bool = true,
  rectangular_preallocate_workspace::Symbol = :auto,
  rectangular_workspace_min_buses::Int = 1000,
  linear_solver::Symbol = :umfpack_reuse,
  performance_profile = nothing,
  distributed_slack_enabled::Bool = false,
  distributed_slack_p_mode::Symbol = :pg_weighted,
  distributed_slack_respect_p_limits::Bool = true,
  distributed_slack_fallback::Symbol = :error,
  distributed_slack_weights::AbstractDict{String,Float64} = Dict{String,Float64}(),
)
  # the solver options in one NamedTuple, built once and splatted into the
  # keyword method; keys and order are those of the former explicit call
  solver_opts = (;
    method,
    maxiter = maxIte,
    tol = tolerance,
    damp,
    autodamp,
    autodamp_min,
    newton_update,
    power_mode,
    power_mode_lu,
    jacobian_reuse,
    jacobian_reuse_min_reduction,
    jacobian_reuse_max_steps,
    jacobian_fixed_pattern,
    jacobian_fixed_pattern_min_buses,
    qlimit_warm_clamps,
    merit_enabled,
    merit_armijo_c1,
    merit_scale_p,
    merit_scale_q,
    merit_scale_v,
    merit_fallback_max_mismatch,
    trust_region_enabled,
    trust_region_initial_radius,
    trust_region_min_radius,
    trust_region_max_radius,
    trust_region_eta_accept,
    trust_region_shrink_factor,
    trust_region_expand_factor,
    trust_region_expand_threshold,
    trust_region_step_mode,
    verbose,
    opt_flatstart,
    pv_table_rows,
    lock_pv_to_pq_buses,
    qlimit_mode,
    qlimit_max_outer,
    start_projection,
    start_projection_try_dc_start,
    start_projection_try_blend_scan,
    start_projection_branch_guard,
    start_projection_measure_candidates,
    start_projection_accept_unmeasured_dc_start,
    start_projection_blend_lambdas,
    start_projection_dc_angle_limit_deg,
    start_projection_requested_angle_mode,
    start_projection_requested_voltage_mode,
    start_projection_ratio_profile,
    start_rotate_behind_pst,
    start_current_iteration_enabled,
    start_current_iteration_max_iter,
    start_current_iteration_tol,
    start_current_iteration_damping,
    start_current_iteration_accept_only_if_improved,
    start_current_iteration_min_improvement_factor,
    start_current_iteration_vm_min_pu,
    start_current_iteration_vm_max_pu,
    start_current_iteration_max_angle_step_deg,
    start_current_iteration_only_for_large_cases,
    apslf_start_enabled,
    apslf_start_order,
    qlimit_start_iter,
    qlimit_start_mode,
    qlimit_auto_q_delta_pu,
    qlimit_trace_buses,
    qlimit_lock_reason,
    qlimit_guard,
    qlimit_guard_min_q_range_pu,
    qlimit_guard_zero_range_mode,
    qlimit_guard_narrow_range_mode,
    qlimit_guard_log,
    qlimit_guard_max_switches,
    qlimit_guard_accept_bounded_violations,
    qlimit_guard_max_remaining_violations,
    qlimit_guard_freeze_after_repeated_switching,
    qlimit_guard_violation_mode,
    qlimit_guard_violation_threshold_pct,
    qlimits_enabled,
    qlimit_enforcement_mode,
    wrong_branch_detection,
    wrong_branch_rescue,
    wrong_branch_min_vm_pu,
    wrong_branch_max_vm_pu,
    wrong_branch_max_angle_spread_deg,
    wrong_branch_max_branch_angle_deg,
    wrong_branch_min_low_vm_count,
    wrong_branch_min_vn_kV,
    wrong_branch_low_vm_share,
    wrong_branch_max_bus_angle_deg,
    wrong_branch_max_plain_steps,
    wrong_branch_collapse_vm_pu,
    wrong_branch_max_reference_branch_angle_deg,
    wrong_branch_rescue_max_attempts,
    rectangular_workspace_reuse,
    rectangular_preallocate_workspace,
    rectangular_workspace_min_buses,
    linear_solver,
    performance_profile,
    distributed_slack_enabled,
    distributed_slack_p_mode,
    distributed_slack_respect_p_limits,
    distributed_slack_fallback,
    distributed_slack_weights,
  )
  iters, erg = runpf_rectangular!(net; solver_opts...)
  return iters, erg
end

## The Q-limit keywords of `runpf!` for one QLimitConfig: the single source
## for the single run (_runpf_config_once!) and the batch engines (N-1 and
## scenarios through the contingency service), so no Q-limit setting can be
## lost on one of the two paths. Before 0.30.2 the batch path forwarded none
## of them and ran on the keyword defaults, so `lock_pv_to_pq_buses` or a
## changed guard threshold in the configuration had no effect on N-1 (the
## class of #456: configuration lost on the way to the solver).
## `qlimit_lock_reason` is the caller's (the auto mode passes its own); with
## Q limits ignored it is always :ignore_q_limits, as before.
## The four switching parameters (cooldown, hysteresis, release voltage
## margin, final-check bound) are NOT keywords: the solver reads them off the
## network, which _runpf_config_once! stamps from its configuration and the
## importer stamps from the configuration of the import (the contingency
## service imports with its run configuration, so the batch engines see the
## same values).
function _qlimit_solver_kwargs(qlim::QLimitConfig; qlimit_lock_reason::Symbol = :manual)
  qlimit_disabled = qlim.ignore_q_limits
  qlimits_enabled = !qlimit_disabled
  return (;
    # pass limit of the classic outer loop; only the classic modes read it
    # on this path (qlimit_mode stays :switch_to_pq, so the adjust_vset
    # step budget that shares the keyword is not reached from a config)
    qlimit_max_outer = qlim.classic_max_passes,
    lock_pv_to_pq_buses = qlim.lock_pv_to_pq_buses,
    qlimit_start_iter = qlimit_disabled ? typemax(Int) : qlim.start_iter,
    qlimit_start_mode = qlim.start_mode,
    qlimit_auto_q_delta_pu = qlim.auto_q_delta_pu,
    qlimit_trace_buses = qlim.trace_buses,
    qlimit_lock_reason = qlimit_disabled ? :ignore_q_limits : qlimit_lock_reason,
    qlimit_guard = qlimits_enabled && qlim.guard,
    qlimit_guard_min_q_range_pu = qlim.guard_min_q_range_pu,
    qlimit_guard_zero_range_mode = qlim.guard_zero_range_mode,
    qlimit_guard_narrow_range_mode = qlim.guard_narrow_range_mode,
    qlimit_guard_log = qlim.guard_log,
    qlimit_guard_max_switches = qlim.guard_max_switches,
    qlimit_guard_accept_bounded_violations = qlim.guard_accept_bounded_violations,
    qlimit_guard_max_remaining_violations = qlim.guard_max_remaining_violations,
    qlimit_guard_freeze_after_repeated_switching = qlim.guard_freeze_after_repeated_switching,
    qlimit_guard_violation_mode = qlim.guard_violation_mode,
    qlimit_guard_violation_threshold_pct = qlim.guard_violation_threshold_pct,
    qlimits_enabled = qlimits_enabled,
    qlimit_enforcement_mode = qlim.enforcement_mode,
  )
end

function _runpf_config_once!(net::Net, config::PowerFlowConfig; verbose::Int = 0, damp = 1.0, pv_table_rows::Int = 30, validate_limits_after_pf::Bool = false, q_limit_violation_headroom::Float64 = 0.0, qlimit_lock_reason::Symbol = :manual, performance_profile = nothing, islands_parallel_enabled::Union{Nothing,Bool} = nothing, islands_parallel_max_tasks::Union{Nothing,Int} = nothing, islands_parallel_min_work_items::Union{Nothing,Int} = nothing)
  start = config.start_mode
  start_ci = config.start_current_iteration
  start_apslf = config.apslf_start
  qlim = config.qlimits
  # the run configuration owns the Q-limit switching parameters: stamp them
  # before every solve (rescue variants and auto-mode attempts included), so
  # a network imported with other values, or built by hand, runs with the
  # configured ones on every enforcement mode
  _apply_qlimit_net_parameters!(net, qlim)
  # power_flow.compute_backend reaches the Newton linear solve of every
  # island of this run through a scoped value (see
  # rectangular_compute_backend.jl), not through the keyword chain
  return _with_compute_backend(config.compute_backend) do
    runpf!(
      net,
      config.max_iter,
      config.tol,
      verbose;
      method = config.method,
      opt_flatstart = start.flatstart,
      # every Q-limit keyword comes from the one mapping the batch engines
      # (N-1, scenarios) use as well, see _qlimit_solver_kwargs
      _qlimit_solver_kwargs(qlim; qlimit_lock_reason = qlimit_lock_reason)...,
      damp = damp,
      autodamp = config.autodamp,
      autodamp_min = config.autodamp_min,
      newton_update = config.newton_update,
      power_mode = config.power_mode,
      power_mode_lu = config.power_mode_lu,
      jacobian_reuse = config.jacobian_reuse,
      jacobian_reuse_min_reduction = config.jacobian_reuse_min_reduction,
      jacobian_reuse_max_steps = config.jacobian_reuse_max_steps,
      jacobian_fixed_pattern = config.jacobian_fixed_pattern,
      jacobian_fixed_pattern_min_buses = config.jacobian_fixed_pattern_min_buses,
      merit_enabled = config.merit.enabled,
      merit_armijo_c1 = config.merit.armijo_c1,
      merit_scale_p = config.merit.scale_p,
      merit_scale_q = config.merit.scale_q,
      merit_scale_v = config.merit.scale_v,
      merit_fallback_max_mismatch = config.merit.fallback_max_mismatch,
      trust_region_enabled = config.trust_region.enabled,
      trust_region_initial_radius = config.trust_region.initial_radius,
      trust_region_min_radius = config.trust_region.min_radius,
      trust_region_max_radius = config.trust_region.max_radius,
      trust_region_eta_accept = config.trust_region.eta_accept,
      trust_region_shrink_factor = config.trust_region.shrink_factor,
      trust_region_expand_factor = config.trust_region.expand_factor,
      trust_region_expand_threshold = config.trust_region.expand_threshold,
      trust_region_step_mode = config.trust_region.step_mode,
      wrong_branch_detection = config.wrong_branch_detection,
      wrong_branch_rescue = config.wrong_branch_rescue,
      wrong_branch_min_vm_pu = config.wrong_branch_min_vm_pu,
      wrong_branch_max_vm_pu = config.wrong_branch_max_vm_pu,
      wrong_branch_max_angle_spread_deg = config.wrong_branch_max_angle_spread_deg,
      wrong_branch_max_branch_angle_deg = config.wrong_branch_max_branch_angle_deg,
      wrong_branch_min_low_vm_count = config.wrong_branch_min_low_vm_count,
      wrong_branch_min_vn_kV = config.wrong_branch_min_vn_kV,
      wrong_branch_low_vm_share = config.wrong_branch_low_vm_share,
      wrong_branch_max_bus_angle_deg = config.wrong_branch_max_bus_angle_deg,
      wrong_branch_max_plain_steps = config.wrong_branch_max_plain_steps,
      wrong_branch_collapse_vm_pu = config.wrong_branch_collapse_vm_pu,
      wrong_branch_max_reference_branch_angle_deg = config.wrong_branch_max_reference_branch_angle_deg,
      wrong_branch_rescue_max_attempts = config.wrong_branch_rescue_max_attempts,
      pv_table_rows = pv_table_rows,
      validate_limits_after_pf = validate_limits_after_pf,
      q_limit_violation_headroom = q_limit_violation_headroom,
      start_projection = start.start_projection,
      start_projection_try_dc_start = start.try_dc_start,
      start_projection_try_blend_scan = start.try_blend_scan,
      start_projection_branch_guard = start.branch_guard,
      start_projection_measure_candidates = start.measure_candidates,
      start_projection_accept_unmeasured_dc_start = start.accept_unmeasured_dc_start,
      start_projection_blend_lambdas = start.blend_lambdas,
      start_projection_dc_angle_limit_deg = start.dc_angle_limit_deg,
      start_projection_requested_angle_mode = start.angle_mode,
      start_projection_requested_voltage_mode = start.voltage_mode,
      start_projection_ratio_profile = start.ratio_profile,
      start_rotate_behind_pst = start.rotate_behind_pst,
      start_current_iteration_enabled = start_ci.enabled,
      start_current_iteration_max_iter = start_ci.max_iter,
      start_current_iteration_tol = start_ci.tol,
      start_current_iteration_damping = start_ci.damping,
      start_current_iteration_accept_only_if_improved = start_ci.accept_only_if_improved,
      start_current_iteration_min_improvement_factor = start_ci.min_improvement_factor,
      start_current_iteration_vm_min_pu = start_ci.vm_min_pu,
      start_current_iteration_vm_max_pu = start_ci.vm_max_pu,
      start_current_iteration_max_angle_step_deg = start_ci.max_angle_step_deg,
      start_current_iteration_only_for_large_cases = start_ci.only_for_large_cases,
      apslf_start_enabled = start_apslf.enabled,
      apslf_start_order = start_apslf.order,
      rectangular_workspace_reuse = config.rectangular_workspace_reuse,
      rectangular_preallocate_workspace = config.rectangular_preallocate_workspace,
      rectangular_workspace_min_buses = config.rectangular_workspace_min_buses,
      linear_solver = config.linear_solver,
      islands_enabled = config.islands_enabled,
      islands_mode = config.islands_mode,
      islands_parallel_min_buses = config.islands_parallel_min_buses,
      islands_reference_policy = config.islands_reference_policy,
      islands_diagnostic_continue_after_failure = config.islands.diagnostic_continue_after_failure,
      islands_parallel_enabled = islands_parallel_enabled,
      islands_parallel_max_tasks = islands_parallel_max_tasks,
      islands_parallel_min_work_items = islands_parallel_min_work_items,
      distributed_slack_enabled = config.distributed_slack.enabled,
      distributed_slack_p_mode = config.distributed_slack.p_mode,
      distributed_slack_respect_p_limits = config.distributed_slack.respect_p_limits,
      distributed_slack_fallback = config.distributed_slack.fallback,
      distributed_slack_weights = config.distributed_slack.weights,
      auto_slack = config.auto_slack,
      performance_profile = performance_profile,
    )
  end
end

# --- AC rescue ladder and DC fallback (power_flow.rescue / power_flow.dc.fallback) ---

# The retries must restart from the state the caller handed in, not from the
# garbage a failed Newton run leaves behind, so the start voltages are
# snapshotted before the first attempt and restored before every retry.
_snapshot_start_voltages(net::Net) = (Union{Nothing,Float64}[n._vm_pu for n in net.nodeVec], Union{Nothing,Float64}[n._va_deg for n in net.nodeVec])

function _restore_start_voltages!(net::Net, snap)
  vm, va = snap
  @inbounds for i in eachindex(net.nodeVec)
    net.nodeVec[i]._vm_pu = vm[i]
    net.nodeVec[i]._va_deg = va[i]
  end
  return nothing
end

"""
Ordered rescue strategies for a non-converged AC solve. Each entry is a
`(name, config)` pair derived from the failed run's configuration:

1. `:alternate_start`: toggle the flat-start flag: a stalled imported start
   often solves from flat, and a failed flat start may solve from the
   imported voltages.
2. `:autodamp`: adaptive damping with the default floor (skipped when the
   failed run already used autodamp; the competing trust-region step control
   is disabled for this attempt).
3. `:dc_seed`: flat voltage magnitudes with DC-projected start angles via
   the existing start-projection machinery.
4. `:settled_qlimits`: the globalization package for large, Q-limit-noisy
   systems: Armijo merit line search, a low damping floor, and Q-limit
   switching held back until the reactive requests have settled
   (`qlimits.start_mode = :auto`). Measured on an 82000-bus case whose
   Q limits are not even binding at the solution: the shipped early
   switching produced 8445 PV/PQ flips and diverged, this combination
   converges in ~60 iterations with the limits fully enforced.
"""
function _rescue_config_variants(config::PowerFlowConfig)
  variants = Tuple{Symbol,PowerFlowConfig}[]
  alt_start = _copy_start_mode_with(config.start_mode; flatstart = !config.start_mode.flatstart)
  push!(variants, (:alternate_start, _copy_powerflow_with(config; start_mode = alt_start)))
  if !config.autodamp
    push!(variants, (:autodamp, _copy_powerflow_with(config; autodamp = true, trust_region = TrustRegionConfig())))
  end
  settled_start = _copy_start_mode_with(config.start_mode; angle_mode = :bus_va_blend, voltage_mode = :all_bus_vm, start_projection = true, try_dc_start = true, try_blend_scan = true)
  settled_qlim = _copy_qlimits_with(config.qlimits; start_mode = :auto)
  push!(variants, (:settled_qlimits, _copy_powerflow_with(config; autodamp = true, autodamp_min = 0.001, trust_region = TrustRegionConfig(), merit = MeritLineSearchConfig(enabled = true), qlimits = settled_qlim, start_mode = settled_start)))
  seeded = _copy_start_mode_with(config.start_mode; flatstart = true, start_projection = true, try_dc_start = true, accept_unmeasured_dc_start = true, angle_mode = :dc)
  push!(variants, (:dc_seed, _copy_powerflow_with(config; start_mode = seeded)))
  return variants
end

"""
    _rescue_kwargs_variants(kw, flatstart) -> Vector{Tuple{Symbol,NamedTuple}}

The rescue ladder of `_rescue_config_variants` for callers that solve
through the positional `runpf!(net, maxIte, tol, verbose; kw...)` form (the
scenario engine's base case). Each entry is `(name, merged)` with `merged` the
caller's own keywords `kw` plus the overrides of that strategy, so every
setting the strategy does not name (distributed slack, `auto_slack`, the
Q-limit settings, `newton_update`, `power_mode`, ...) stays exactly as the
failed solve had it. `flatstart` is the flat-start flag the failed solve ran
with (`kw.opt_flatstart` when given, else the net's own flag); the
alternate start toggles it.

The strategy names, their order and the values they set are the ones of
`_rescue_config_variants`; the reset values (trust region off, merit line
search on with its defaults) are read from the configuration structs, so a
changed default there reaches both ladders. Keep the two functions in step:
a strategy added to one belongs in the other.
"""
function _rescue_kwargs_variants(kw::NamedTuple, flatstart::Bool)
  # the trust region is switched off wholesale (TrustRegionConfig()) by the
  # damping strategies: it is a competing step control
  tr = TrustRegionConfig()
  tr_reset = (;
    trust_region_enabled = tr.enabled,
    trust_region_initial_radius = tr.initial_radius,
    trust_region_min_radius = tr.min_radius,
    trust_region_max_radius = tr.max_radius,
    trust_region_eta_accept = tr.eta_accept,
    trust_region_shrink_factor = tr.shrink_factor,
    trust_region_expand_factor = tr.expand_factor,
    trust_region_expand_threshold = tr.expand_threshold,
    trust_region_step_mode = tr.step_mode,
  )
  # the settled strategy runs the Armijo merit line search with the
  # defaults of MeritLineSearchConfig (not the positional defaults, whose
  # fallback_max_mismatch differs)
  merit = MeritLineSearchConfig(enabled = true)
  merit_on = (;
    merit_enabled = merit.enabled,
    merit_armijo_c1 = merit.armijo_c1,
    merit_scale_p = merit.scale_p,
    merit_scale_q = merit.scale_q,
    merit_scale_v = merit.scale_v,
    merit_fallback_max_mismatch = merit.fallback_max_mismatch,
  )
  variants = Tuple{Symbol,NamedTuple}[]
  push!(variants, (:alternate_start, merge(kw, (; opt_flatstart = !flatstart))))
  # skipped when the failed solve already damped adaptively (same rule as
  # the config ladder)
  if !(get(kw, :autodamp, false) === true)
    push!(variants, (:autodamp, merge(kw, (; autodamp = true), tr_reset)))
  end
  settled = (;
    autodamp = true,
    autodamp_min = 0.001,
    qlimit_start_mode = :auto,
    start_projection = true,
    start_projection_try_dc_start = true,
    start_projection_try_blend_scan = true,
    start_projection_requested_angle_mode = :bus_va_blend,
    start_projection_requested_voltage_mode = :all_bus_vm,
  )
  push!(variants, (:settled_qlimits, merge(kw, tr_reset, merit_on, settled)))
  seeded = (;
    opt_flatstart = true,
    start_projection = true,
    start_projection_try_dc_start = true,
    start_projection_accept_unmeasured_dc_start = true,
    start_projection_requested_angle_mode = :dc,
  )
  push!(variants, (:dc_seed, merge(kw, seeded)))
  return variants
end

# The rescue ladder on the solver status of the net, so the result header,
# run.log and the service metadata can say that the solution did NOT come
# from the configured start: `rescue_used`, the winning `rescue_strategy`
# (`:none` when no strategy converged), the start of the failed first solve
# (`rescue_first_flatstart`) and its iteration count
# (`rescue_first_iterations`; the reported iterations are the rescue
# solve's). Without this a flat start rescued by 'alternate_start' (a start
# from the file's voltages) read "Flatstart: Yes" with the rescue's 3
# iterations (case6495rte).
function _record_rescue!(net::Net, strategy::Symbol, first_flatstart::Bool, first_iterations::Int)
  status = rectangular_pf_status(net)
  status === nothing && return nothing
  _set_rectangular_pf_status!(net, merge(status, (; rescue_used = true, rescue_strategy = strategy, rescue_first_flatstart = first_flatstart, rescue_first_iterations = first_iterations)))
  return nothing
end

## Resolve power_flow.tol_MW against the network base. Returns the configuration unchanged when the key is not set, so the
## default path allocates nothing and behaves exactly as before.
function _resolve_tolerance_for_net(config::PowerFlowConfig, net::Net; verbose::Int = 0)
  config.tol_MW === nothing && return config
  base = net.baseMVA
  base > 0.0 || throw(ArgumentError("power_flow.tol_MW needs a positive network base (baseMVA = $(base)) to convert into per unit."))
  converted = config.tol_MW / base
  verbose > 0 && @info "power_flow.tol_MW overrides power_flow.tol: $(config.tol_MW) MW at $(base) MVA base is $(converted) pu (configured tol $(config.tol) pu is not used)."
  return _copy_powerflow_with(config; tol = converted)
end

function _runpf_with_config!(net::Net, config::PowerFlowConfig; verbose::Int = 0, damp = 1.0, pv_table_rows::Int = 30, validate_limits_after_pf::Bool = false, q_limit_violation_headroom::Float64 = 0.0, qlimit_lock_reason::Symbol = :manual, performance_profile = nothing, islands_parallel_enabled::Union{Nothing,Bool} = nothing, islands_parallel_max_tasks::Union{Nothing,Int} = nothing, islands_parallel_min_work_items::Union{Nothing,Int} = nothing)
  # power_flow.tol_MW wins over power_flow.tol and is converted HERE, the
  # first place where the configuration meets a network and its base is
  # known (a conversion at configuration load time is
  # impossible, the base belongs to the case)
  config = _resolve_tolerance_for_net(config, net; verbose = verbose)
  runtime = (; verbose, damp, pv_table_rows, validate_limits_after_pf, q_limit_violation_headroom, qlimit_lock_reason, performance_profile, islands_parallel_enabled, islands_parallel_max_tasks, islands_parallel_min_work_items)
  wants_recovery = config.rescue || config.dc.fallback
  wants_recovery || return _runpf_config_once!(net, config; runtime...)

  snap = _snapshot_start_voltages(net)
  # Solver failures surface as ErrorException (island failures throw instead
  # of returning a status); anything else is a caller/programming error and
  # must not be swallowed by the ladder.
  first_error = nothing
  ite, erg = try
    _runpf_config_once!(net, config; runtime...)
  catch err
    err isa ErrorException || rethrow()
    first_error = err
    (0, 1)
  end
  erg == 0 && return (ite, erg)

  if config.rescue
    for (name, variant) in _rescue_config_variants(config)
      _restore_start_voltages!(net, snap)
      println("rescue: AC solve did not converge, retrying with strategy '", name, "'.")
      rite, rerg = try
        _runpf_config_once!(net, variant; runtime...)
      catch err
        err isa ErrorException || rethrow()
        (0, 1)
      end
      if rerg == 0
        println("rescue: strategy '", name, "' converged after ", rite, " iteration(s).")
        performance_profile isa AbstractDict && (performance_profile[:ac_rescue_strategy] = name)
        _record_rescue!(net, name, config.start_mode.flatstart, ite)
        return (rite, 0)
      end
    end
    println("rescue: no strategy converged.")
    performance_profile isa AbstractDict && (performance_profile[:ac_rescue_strategy] = :none)
    _record_rescue!(net, :none, config.start_mode.flatstart, ite)
  end

  if config.dc.fallback
    _restore_start_voltages!(net, snap)
    dc_ok = true
    try
      _run_dc_powerflow!(net, config; verbose = verbose, performance_profile = performance_profile)
    catch err
      err isa ErrorException || rethrow()
      dc_ok = false
      println("dc fallback: the DC power flow failed as well: ", sprint(showerror, err))
    end
    if dc_ok
      println("dc fallback: AC did not converge. The net now carries the standalone DC solution (angles and branch P only, vm = 1 pu, no reactive results). The AC status stays non-converged.")
      performance_profile isa AbstractDict && (performance_profile[:dc_fallback_applied] = true)
    end
    # The field is set whether the DC solve worked or not: the start voltages
    # were restored above, so the net no longer holds the last Newton iterate
    # and the Q-limit stability check must not read it as one
    # (_qlimit_stability_diagnostics).
    status = rectangular_pf_status(net)
    status !== nothing && _set_rectangular_pf_status!(net, merge(status, (; dc_fallback_applied = dc_ok)))
    # Honest return: erg = 1 keeps every `erg == 0` reader truthful about the
    # AC solve; the DC state and the profile flag carry the fallback result.
    return (ite, 1)
  end

  first_error === nothing || throw(first_error)
  return (ite, erg)
end

runpf!(net::Net, config::PowerFlowConfig; kwargs...) = _runpf_with_config!(net, config; kwargs...)
# A full SparlectraConfig carries the runtime.parallel switches: forward them
# so an explicitly passed (non-active) configuration governs the island
# fan-out; caller kwargs still win (later keywords override earlier ones).
runpf!(net::Net, config::SparlectraConfig; kwargs...) = _runpf_with_config!(
  net,
  config.powerflow;
  islands_parallel_enabled = config.runtime.parallel.enabled,
  islands_parallel_max_tasks = parallel_max_tasks(config.runtime.parallel),
  islands_parallel_min_work_items = config.runtime.parallel.min_work_items,
  kwargs...,
)

"""
    _runpf_effective_config(net, config) -> Union{Nothing,PowerFlowConfig,SparlectraConfig}

Which configuration a `runpf!(net; ...)` call actually solves under. Precedence:

1. an explicitly passed `config`,
2. the configuration the net was IMPORTED with (`Net._import_config`),
3. the globally active configuration.

Step 2 exists since 0.10.1. Before it, a net imported under an explicit
configuration was solved under the global one, silently: the Q-limit
enforcement mode, the tolerance and even "Q limits off" never reached the
solver, and every run looked plausible. The tell was identical residuals to
the last digit across settings that cannot produce the same answer.
"""
function _runpf_effective_config(net::Net, config)
  config === nothing || return config
  carried = net._import_config
  (carried isa SparlectraConfig || carried isa PowerFlowConfig) && return carried
  return nothing
end

"""
    runpf!(net; config=nothing, kwargs...) -> (iterations, status)

Run the Newton-Raphson power flow with the solver options read from a
configuration; the run-level values (flat start, Q-limit switching) are
passed to the solver explicitly. Only the runtime keywords `verbose`, `damp`,
`pv_table_rows`, `validate_limits_after_pf`, `q_limit_violation_headroom`,
`qlimit_lock_reason` and `performance_profile` are accepted as `kwargs`; any
other keyword is an `ArgumentError`, solver options belong in the
configuration. The positional form `runpf!(net, maxIte, ...)` takes them as
keywords instead.

Without an explicit `config` the net's own imported configuration is used
(see [`_runpf_effective_config`](@ref)), and only if the net carries none
does the globally active configuration apply. A full `SparlectraConfig` also
forwards its `runtime.parallel` switches to the island fan-out.
"""
@_gc_paused_run function runpf!(net::Net; config::Union{Nothing,PowerFlowConfig,SparlectraConfig} = nothing, kwargs...)
  # Keep this entry strict: only runtime-only knobs are accepted as kwargs.
  # All solver-behavior options must come from config objects for consistency.
  runtime_keys = Set((:verbose, :damp, :pv_table_rows, :validate_limits_after_pf, :q_limit_violation_headroom, :qlimit_lock_reason, :performance_profile))
  effective = _runpf_effective_config(net, config)
  cfg0 = effective === nothing ? powerflow_config() : (effective isa SparlectraConfig ? effective.powerflow : effective)
  # A full SparlectraConfig also carries the island fan-out switches; forward
  # them exactly as the two-argument method does, so both ways of supplying
  # the same configuration behave alike.
  parallel = effective isa SparlectraConfig ?
             (; islands_parallel_enabled = effective.runtime.parallel.enabled,
    islands_parallel_max_tasks = parallel_max_tasks(effective.runtime.parallel),
    islands_parallel_min_work_items = effective.runtime.parallel.min_work_items) : NamedTuple()

  if !isempty(kwargs)
    raw = Dict{String,Any}(String(k) => v for (k, v) in pairs(kwargs))
    if all(k -> k in runtime_keys, keys(kwargs))
      return _runpf_with_config!(
        net,
        cfg0;
        verbose = Int(get(raw, "verbose", 0)),
        damp = get(raw, "damp", 1.0),
        pv_table_rows = Int(get(raw, "pv_table_rows", 30)),
        validate_limits_after_pf = Bool(get(raw, "validate_limits_after_pf", false)),
        q_limit_violation_headroom = Float64(get(raw, "q_limit_violation_headroom", 0.0)),
        qlimit_lock_reason = Symbol(get(raw, "qlimit_lock_reason", :manual)),
        performance_profile = get(raw, "performance_profile", nothing),
        parallel...,
      )
    else
      throw(ArgumentError("runpf!: solver options must be supplied through PowerFlowConfig or set_sparlectra_config!; only runtime keywords $(collect(runtime_keys)) are accepted."))
    end
  end
  return _runpf_with_config!(net, cfg0; parallel...)
end

"""
Map every bus to the representative of its closed-link cluster.

Links (busbar couplers, retained CGMES switches) are impedance-less: their two
buses are one electrical node. The solver cannot represent a zero-impedance
branch -- it would make the Ybus singular -- so such clusters are contracted
onto a single representative bus before the Ybus is built.

Returns a vector `reps` with `reps[bus]` = representative bus. Buses without a
closed link map to themselves, so `reps == 1:n` means "nothing to merge".
"""
function _active_link_representative_map(net::Net)
  n = length(net.nodeVec)
  parent = collect(1:n)

  function find_root(i::Int)
    while parent[i] != i
      parent[i] = parent[parent[i]]
      i = parent[i]
    end
    return i
  end

  function union_set(a::Int, b::Int)
    ra = find_root(a)
    rb = find_root(b)
    ra == rb && return
    # Use the smaller index as deterministic representative for stable mappings.
    if ra < rb
      parent[rb] = ra
    else
      parent[ra] = rb
    end
  end

  # Only CLOSED links connect. An open switch is a real separation and must
  # leave the two buses in different clusters.
  for l in net.linkVec
    l.status == 1 || continue
    union_set(Int(l.fromBus), Int(l.toBus))
  end

  # Resolve every bus to its final root; find_root also compresses the paths a
  # last time, so repeated lookups by callers are cheap.
  return [find_root(i) for i = 1:n]
end

# A copy of the mutable struct `x` one level deep: plain values are copied,
# every field that holds an object (strings, vectors, components) stays shared
# with `x`. The new object is allocated uninitialised and filled field by
# field through the runtime, which also sets const fields and leaves undefined
# fields undefined; deepcopy_internal with an IdDict per element did the same
# at four times the cost.
function _copy_one_level(x::T)::T where {T}
  ismutabletype(T) || return x
  y = ccall(:jl_new_struct_uninit, Any, (Any,), T)::T
  for i = 1:fieldcount(T)
    isdefined(x, i) || continue
    ccall(:jl_set_nth_field, Cvoid, (Any, Csize_t, Any), y, i - 1, getfield(x, i))
  end
  return y
end

# `v` with every element copied one level deep, the unit or shunt component
# (`comp`, whose bus fields the merge rewrites) one level deep as well.
function _copy_elements_one_level(v::AbstractVector; with_comp::Bool = false)
  out = similar(v)
  for i in eachindex(v)
    e = _copy_one_level(v[i])
    with_comp && (e.comp = _copy_one_level(v[i].comp))
    out[i] = e
  end
  return out
end

# The working net of a read-only merge. _merged_pf_net writes plain fields of
# the nodes (injections, type, voltage), of the branches (ends, status), of
# the shunts and units and their components (bus), and replaces or refills
# the slack list, the isolated lists, the HVDC records, the Q bands and the
# Q-limit log; refreshBusTypesFromProsumers! and detect_ac_islands write node
# types and the slack list. Those are copied, all else (lines, transformers,
# the CGMES identifier map, the names inside every element) is the caller's.
# On a CGMES delivery of 22584 buses with closed switches a merge took
# 0.24 s with deepcopy, and a run merges for reports three times.
function _merge_readonly_copy(net::Net)::Net
  wnet = Net(name = net.name, baseMVA = net.baseMVA)
  for f in fieldnames(Net)
    setfield!(wnet, f, getfield(net, f))
  end
  wnet.nodeVec = _copy_elements_one_level(net.nodeVec)
  wnet.branchVec = _copy_elements_one_level(net.branchVec)
  wnet.shuntVec = _copy_elements_one_level(net.shuntVec; with_comp = true)
  wnet.prosumpsVec = _copy_elements_one_level(net.prosumpsVec; with_comp = true)
  for f in (:slackVec, :isoNodes, :_marked_iso, :hvdcLinks, :qmin_pu, :qmax_pu, :qLimitLog, :qLimitEvents)
    setfield!(wnet, f, copy(getfield(net, f)))
  end
  return wnet
end

"""
Return a working net in which all closed-link clusters are contracted.

Yields `(wnet, reps, has_merges)`. When nothing has to be merged the ORIGINAL
net is returned unchanged (`has_merges == false`) -- callers must therefore not
assume they own a private copy, and must consult `has_merges` before syncing
results back through `reps`.

The contraction moves every cluster's injections onto its representative and
marks the remaining cluster members `Isolated`. Bus indices deliberately stay
untouched, so the caller can map results back one-to-one via `reps`.

`readonly = true` is for callers that only read the merged net (island
partition, bus types, island reports): the merged net then shares every
container the merge does not write with `net`, so such a caller must not
change anything but bus types and the slack list in it. The solver takes the
full copy (the default).
"""
function _merged_pf_net(net::Net; readonly::Bool = false)
  reps = _active_link_representative_map(net)
  # Fast path: no closed link anywhere -> hand back the original net untouched
  # and save the deepcopy on the (common) merge-free case.
  all(reps[i] == i for i in eachindex(reps)) && return net, reps, false

  # From here on the net is modified, so work on a copy: the caller keeps its
  # own net as the place where results are collected.
  wnet = readonly ? _merge_readonly_copy(net) : deepcopy(net)
  n = length(wnet.nodeVec)
  # Invert reps: representative -> its cluster members (including itself).
  # Non-representative slots stay empty and are skipped below.
  cluster_members = [Int[] for _ = 1:n]
  for bus = 1:n
    push!(cluster_members[reps[bus]], bus)
  end

  for rep = 1:n
    members = cluster_members[rep]
    isempty(members) && continue

    ref = wnet.nodeVec[rep]
    p_load = 0.0
    q_load = 0.0
    p_gen = 0.0
    q_gen = 0.0
    p_sh = 0.0
    q_sh = 0.0
    has_slack = false
    has_pv = false

    # Sum the whole cluster. The `isnothing` guards matter: unset injections are
    # `nothing`, not 0.0, and a bus that carries no load at all is the norm.
    for b in members
      nref = wnet.nodeVec[b]
      p_load += isnothing(nref._pƩLoad) ? 0.0 : nref._pƩLoad
      q_load += isnothing(nref._qƩLoad) ? 0.0 : nref._qƩLoad
      p_gen += isnothing(nref._pƩGen) ? 0.0 : nref._pƩGen
      q_gen += isnothing(nref._qƩGen) ? 0.0 : nref._qƩGen
      p_sh += isnothing(nref._pShunt) ? 0.0 : nref._pShunt
      q_sh += isnothing(nref._qShunt) ? 0.0 : nref._qShunt
      has_slack |= (nref._nodeType == Slack)
      has_pv |= (nref._nodeType == PV)
    end

    # Aggregate electrical injections of each merged cluster at its representative.
    # Non-representative buses are neutralized and marked Isolated to keep topology
    # and solver dimensions coherent after link contraction.
    #
    # Bus type of the merged node: the strongest type in the cluster wins.
    # Slack beats PV beats PQ -- a cluster containing the reference IS the
    # reference, and a cluster with a voltage-controlling machine holds voltage.
    ref._pƩLoad = p_load
    ref._qƩLoad = q_load
    ref._pƩGen = p_gen
    ref._qƩGen = q_gen
    ref._pShunt = p_sh
    ref._qShunt = q_sh
    ref._nodeType = has_slack ? Slack : (has_pv ? PV : PQ)

    # Zero the members instead of deleting them: bus indices stay stable, which
    # is what lets the caller map results back through `reps`. Isolated keeps
    # them out of the Ybus and out of island detection.
    for b in members
      b == rep && continue
      nref = wnet.nodeVec[b]
      nref._pƩLoad = 0.0
      nref._qƩLoad = 0.0
      nref._pƩGen = 0.0
      nref._qƩGen = 0.0
      nref._pShunt = 0.0
      nref._qShunt = 0.0
      nref._nodeType = Isolated
    end
  end

  # Re-attach every branch to the representatives of its two ends, so branches
  # that merely touched a merged bus keep working.
  for br in wnet.branchVec
    f = reps[Int(br.fromBus)]
    t = reps[Int(br.toBus)]
    br.fromBus = f
    br.toBus = t
    if f == t
      # Internal branch of a merged cluster collapses to a self-loop and is disabled.
      # (Both ends in the same cluster: a parallel line next to a closed
      # coupler. Its impedance is shorted out by the coupler anyway.)
      br.status = 0
    end
  end

  # Shunts move to the representative as well; their admittance acts on the
  # merged node. The component's own bus reference is kept in sync so reporting
  # does not fall back on a stale index.
  for sh in wnet.shuntVec
    sh.busIdx = reps[Int(sh.busIdx)]
    if hasproperty(sh.comp, :cFrom_bus) && getfield(sh.comp, :cFrom_bus) !== nothing
      setfield!(sh.comp, :cFrom_bus, sh.busIdx)
    end
  end

  # Prosumers (generators, loads, injections) follow their bus. This is what
  # makes refreshBusTypesFromProsumers! type the representative correctly
  # afterwards -- bus typing is derived from the prosumers, not from _nodeType.
  for ps in wnet.prosumpsVec
    if hasproperty(ps.comp, :cFrom_bus) && getfield(ps.comp, :cFrom_bus) !== nothing
      new_bus = reps[Int(getfield(ps.comp, :cFrom_bus))]
      setfield!(ps.comp, :cFrom_bus, new_bus)
    end
    if hasproperty(ps.comp, :cTo_bus) && getfield(ps.comp, :cTo_bus) !== nothing
      new_bus = reps[Int(getfield(ps.comp, :cTo_bus))]
      setfield!(ps.comp, :cTo_bus, new_bus)
    end
  end

  # slackVec still carries pre-merge bus indices at this point. A slack that was
  # not chosen as its cluster's representative has just been neutralized and
  # marked Isolated above, while the Slack type moved to the representative --
  # leaving slackVec pointing at a bus the solver no longer sees. Map every entry
  # onto its representative so the returned net is self-consistent on its own.
  #
  # In practice both call sites (runpf!, _run_apslf_powerflow!) run
  # refreshBusTypesFromProsumers! right afterwards, which rebuilds slackVec from
  # the (already remapped) prosumer bus indices and would mask a stale entry.
  # Do not rely on that: _merged_pf_net is also called directly (tests,
  # diagnostics), and a future caller may skip the refresh.
  if !isempty(wnet.slackVec)
    remapped = Int[]
    for bus in wnet.slackVec
      # Guard against out-of-range indices left behind by earlier edits; reps is
      # only defined for the current bus range.
      (1 <= bus <= n) || continue
      # Several slacks of one cluster collapse onto the same representative.
      _push_unique!(remapped, reps[bus])
    end
    # Ascending order matches how refreshBusTypesFromProsumers! builds slackVec,
    # so both routes yield an identical vector.
    sort!(remapped)
    wnet.slackVec = remapped
  end

  # Recompute the isolated-bus list from scratch: the merge both created new
  # isolated buses (the neutralized cluster members) and can leave whole
  # branch-less pockets behind. The inherited list from the copy is stale.
  empty!(wnet.isoNodes)
  markIsolatedBuses!(net = wnet, log = false)
  # HVDC link records carry bus indices too; map them onto the cluster
  # representatives so the merged workspace stays self-consistent for
  # diagnostics (prosumer indices are unaffected by the merge).
  for (i, l) in enumerate(wnet.hvdcLinks)
    fb = (1 <= l.from_bus <= n) ? reps[l.from_bus] : l.from_bus
    tb = (1 <= l.to_bus <= n) ? reps[l.to_bus] : l.to_bus
    if fb != l.from_bus || tb != l.to_bus
      wnet.hvdcLinks[i] = HvdcLink(l.name, fb, tb, l.from_prosumer, l.to_prosumer, l.status, l.source, l.kind, l.controller_name)
    end
  end
  # The per-bus Q bands are derived from the units of each bus and the copy
  # still holds those of the original buses: the representative kept the
  # band of its own units, the members' bands sat on Isolated buses, and a
  # voltage-controlled cluster clamped at the representative's limit alone.
  # Rebuild them from the units now on the representative.
  buildQLimits!(wnet)
  return wnet, reps, true
end

# Inverse of the injection sums in _merged_pf_net: hand the solved bus powers
# of `wnet` back to the buses of `net` (the representative returns its sums
# to the members, not only vm and va). A bus
# outside every link cluster takes the solver's values as they are. In a
# cluster every member keeps its own scheduled generation and load. The
# solver wrote the representative's outcome as the generation of the
# cluster (slack P and Q, PV Q, the clamp of a bus at a Q limit). Hence:
#  - P of a cluster with a reference: the reference member gets the cluster
#    generation minus the generation of the other members (their schedule,
#    under a distributed slack plus their share of lambda_P);
#  - Q of a cluster with a voltage-controlled or reference member: the
#    members holding the voltage share the generator Q the other members do
#    not schedule, each at the same relative position in its Q band (each at
#    its own limit when the cluster is clamped), equally where a band is open
#    or empty;
#  - a Q-limit event of the representative goes to its voltage-controlled
#    members, its log entries to the first of them, so result tables see the
#    clamp as on a bus without link;
#  - after a converged solve (`converged`), a member with a P(U) or Q(U)
#    unit takes its generation at the solved voltage
#    (_controlled_bus_generation) instead of the schedule: P at a member
#    outside the references, Q at a member that does not hold the voltage.
#    The solve ran these units on their characteristic, so the reference
#    and the voltage-holding members get the cluster value minus that.
#    Without it the original node kept the schedule while the report
#    evaluated the characteristic (a Q(U) unit at a PQ member of a cluster
#    in an island-wise solve).
function _split_merged_bus_powers!(net::Net, wnet::Net, reps::Vector{Int}; converged::Bool = false)
  n = length(net.nodeVec)
  nodes = net.nodeVec
  members = [Int[] for _ = 1:n]
  for b = 1:n
    push!(members[reps[b]], b)
  end
  # reference buses and buses held by a regulating or reference unit (the
  # held set of _buildQLimits!), taken from the units like the bus types
  is_ref = falses(n)
  held = falses(n)
  for ps in net.prosumpsVec
    isGenerator(ps) || continue
    b = getPosumerBusIndex(ps)
    1 <= b <= n || continue
    isSlack(ps) && (is_ref[b] = true)
    (isSlack(ps) || isRegulating(ps)) && (held[b] = true)
  end
  val(x) = something(x, 0.0)
  # distributed slack: a member outside the references delivers its
  # schedule plus its share of lambda_P, and the solved cluster generation
  # holds that share; the solver status is already on `net` here
  _, ds_shares = _distributed_slack_bus_shares(net)
  ds_dp(b) = get(ds_shares, b, (0.0, 0.0))[2]
  # per-bus Q bands of the original net (MVAr), kept current by addProsumer!
  bands = length(net.qmin_pu) == n && length(net.qmax_pu) == n
  # bus that carries the Q-limit log entries of a representative
  log_bus = collect(1:n)
  # members' generation at the solved voltage; `net` holds the solved
  # voltages already (_sync_merged_results_to_original! copies them first)
  pc, qc, has_pc, has_qc = converged ? _controlled_bus_generation(net) : (Float64[], Float64[], falses(n), falses(n))
  resetQLimitLog!(net)
  for r = 1:n
    M = members[r]
    isempty(M) && continue
    w = wnet.nodeVec[r]
    side = get(wnet.qLimitEvents, r, nothing)
    if length(M) == 1
      # only values the solver changed; the merge wrote 0.0 where the bus
      # had `nothing`
      w._pƩGen === nothing || w._pƩGen == val(nodes[r]._pƩGen) || (nodes[r]._pƩGen = w._pƩGen)
      w._qƩGen === nothing || w._qƩGen == val(nodes[r]._qƩGen) || (nodes[r]._qƩGen = w._qƩGen)
      side === nothing || (net.qLimitEvents[r] = side)
      continue
    end
    # an isolated cluster was not solved, its members keep their values
    r in wnet.isoNodes && continue
    for b in M
      has_pc[b] && !is_ref[b] && (nodes[b]._pƩGen = pc[b])
      has_qc[b] && !held[b] && (nodes[b]._qƩGen = qc[b])
    end
    if getNodeType(w) == Slack && w._pƩGen !== nothing
      refs = filter(b -> is_ref[b], M)
      isempty(refs) && (refs = [r])
      others = sum((val(nodes[b]._pƩGen) + ds_dp(b) for b in M if !(b in refs)); init = 0.0)
      # generation of each reference member (several share it equally)
      gen = (w._pƩGen - others) / length(refs)
      for b in refs
        nodes[b]._pƩGen = gen
      end
    end
    regs = filter(b -> held[b], M)
    clamped = side !== nothing
    if w._qƩGen !== nothing && !isempty(regs) && (clamped || getNodeType(w) in (Slack, PV))
      # total generator Q of the cluster, then the part of the held members
      total = w._qƩGen
      q_held = total - sum((val(nodes[b]._qƩGen) for b in M if !held[b]); init = 0.0)
      lo = bands ? [net.qmin_pu[b] * net.baseMVA for b in regs] : Float64[]
      hi = bands ? [net.qmax_pu[b] * net.baseMVA for b in regs] : Float64[]
      span = bands ? sum(hi .- lo) : 0.0
      q = if bands && all(isfinite, lo) && all(isfinite, hi) && span > 0.0
        lo .+ ((q_held - sum(lo)) / span) .* (hi .- lo)
      else
        fill(q_held / length(regs), length(regs))
      end
      for (b, qb) in zip(regs, q)
        nodes[b]._qƩGen = qb
        clamped && !is_ref[b] && (net.qLimitEvents[b] = side)
      end
      log_bus[r] = first(regs)
    end
  end
  for ev in wnet.qLimitLog
    push!(net.qLimitLog, QLimitEvent(iter = ev.iter, bus = log_bus[ev.bus], side = ev.side, kind = ev.kind))
  end
  isempty(wnet.totalBusPower) || setTotalBusPower!(net = net, p = last(wnet.totalBusPower)[1], q = last(wnet.totalBusPower)[2])
  return nothing
end

# The Q-limit outcome of a solve on the merged copy `wnet`, handed to the
# buses and units of `net`. The solve changes bus types (PV to PQ at a
# reached limit, back to PV on a release, a new reference under the classic
# modes) and, under the classic modes, the scheduled Q of a clamped unit
# (rectangular_qlimit_outer_loop.jl). Both happened on the copy only: the
# net kept the clamped bus as PV, and the result report took the Q of a PV
# bus from the node, which the classic modes leave at the value of the
# base solve. Every bus of a net with a closed link was affected, also one
# outside every link cluster: sp_case60 (one coupler, at Neubach_110) with
# a 4.0 .. 5.5 MVAr band at Birkkamp_110 ended PV with 7.258 MVAr in the
# report under classic_simultaneous, where the voltages give 5.500 MVAr at
# Qmax. The types start from the units, as runpf! types a net without
# links, then take the type the solve gave the representative: a bus
# outside every cluster takes it as it is, in a cluster the members that
# hold the voltage turn PQ when the cluster ended PQ, and the first of them
# becomes the reference when the cluster became one.
function _sync_merged_qlimit_outcome!(net::Net, wnet::Net, reps::Vector{Int})
  # _merged_pf_net moves the units of the copy onto the representatives
  # and keeps their order, so the unit k of the copy is the unit k of the net
  for (ps, wps) in zip(net.prosumpsVec, wnet.prosumpsVec)
    ps.qVal == wps.qVal || (ps.qVal = wps.qVal)
  end
  refreshBusTypesFromProsumers!(net)
  n = length(net.nodeVec)
  nodes = net.nodeVec
  held = falses(n)
  for ps in net.prosumpsVec
    isGenerator(ps) || continue
    b = getPosumerBusIndex(ps)
    1 <= b <= n || continue
    (isSlack(ps) || isRegulating(ps)) && (held[b] = true)
  end
  members = [Int[] for _ = 1:n]
  for b = 1:n
    push!(members[reps[b]], b)
  end
  for r = 1:n
    M = members[r]
    isempty(M) && continue
    wt = getNodeType(wnet.nodeVec[r])
    # an isolated bus or cluster was not solved and keeps its type
    wt in (Slack, PV, PQ) || continue
    if length(M) == 1
      nodes[r]._nodeType = wt
      continue
    end
    regs = filter(b -> held[b], M)
    if wt == PQ
      for b in regs
        getNodeType(nodes[b]) in (Slack, PV) && (nodes[b]._nodeType = PQ)
      end
    elseif wt == Slack && !any(b -> getNodeType(nodes[b]) == Slack, M)
      nodes[isempty(regs) ? r : first(regs)]._nodeType = Slack
    end
  end
  return nothing
end

"""
    runpf!(net, maxIte, tolerance=1e-4, verbose=0; method=:rectangular, kwargs...) -> (iterations, status)

Unified AC power flow interface with the solver options as keywords. Active
bus links are contracted before the solve, and the solved voltages are copied
back to every bus of a link cluster. A network that splits into several AC
islands is solved island by island only with `islands_enabled = true`;
otherwise the call ends with an error.

Arguments:
- `net::Net`: network
- `maxIte::Int`: maximum iterations
- `tolerance::Float64`: mismatch tolerance
- `verbose::Int`: verbosity level
- `method::Symbol`: must be `:rectangular`
- `autodamp::Bool`: enable residual-based backtracking for rectangular Newton steps
- `autodamp_min::Float64`: minimum automatic damping factor when `autodamp = true`
- `newton_update::Symbol`: how a Newton step is applied, `:polar` (default: magnitude times 1 + Re(dV/V), angle plus Im(dV/V); MATPOWER's update, keeps magnitudes in range on the large rotations of a flat start) or `:rectangular` (V + dV, the update up to 0.20.5)
- `power_mode::Bool`: keep the Ybus, the symbolic LU analysis and the work arrays on the net between solves, for repeated solves of one network (default `false`)
- `linear_solver::Symbol`: sparse linear-algebra backend for the Newton step, `:umfpack_reuse` (default: symbolic-analysis reuse across iterations via `lu!`) or `:umfpack` (full analysis every iteration, the historical path)
- `start_rotate_behind_pst::Bool`: on a flat start (and a stored start without angles), start a bus that the reference reaches only across phase shifters at the slack angle plus the shift sum of a path with the fewest shifters (key `power_flow.start_mode.rotate_behind_pst`, default `false`)
- `qlimit_start_iter::Int`: first Newton iteration where PV→PQ Q-limit switching may run in `:iteration` mode
- `qlimit_start_mode::Symbol`: `:iteration`, `:auto`, or `:iteration_or_auto` start criterion for PV→PQ switching
- `qlimit_auto_q_delta_pu::Float64`: PV reactive-power request change threshold for automatic switching start
- `islands_enabled::Bool`: solve a network with several AC islands island by island (default `false`)
- `auto_slack::Bool`: promote a reference bus first when the network has none (default `false`)

Link flows are not computed here: `calcLinkFlowsKCL!` recovers them from the
solved state afterwards.

Returns:
    (iterations::Int, status::Int)
where `status == 0` indicates convergence.
"""
@_gc_paused_run function runpf!(
  net::Net,
  maxIte::Int,
  tolerance::Float64 = DEFAULT_POWERFLOW_TOL,
  verbose::Int = 0;
  method::Symbol = :rectangular,
  damp = 1.0,
  autodamp::Bool = false,
  autodamp_min::Float64 = 0.05,
  newton_update::Symbol = DEFAULT_NEWTON_UPDATE,
  power_mode::Bool = false,
  power_mode_lu::Symbol = DEFAULT_POWER_MODE_LU,
  jacobian_reuse::Bool = DEFAULT_JACOBIAN_REUSE,
  jacobian_reuse_min_reduction::Float64 = DEFAULT_JACOBIAN_REUSE_MIN_REDUCTION,
  jacobian_reuse_max_steps::Int = DEFAULT_JACOBIAN_REUSE_MAX_STEPS,
  jacobian_fixed_pattern::Symbol = DEFAULT_JACOBIAN_FIXED_PATTERN,
  jacobian_fixed_pattern_min_buses::Int = DEFAULT_JACOBIAN_FIXED_PATTERN_MIN_BUSES,
  qlimit_warm_clamps::Dict{String,Symbol} = Dict{String,Symbol}(),
  merit_enabled::Bool = false,
  merit_armijo_c1::Float64 = 1.0e-4,
  merit_scale_p::Float64 = 1.0,
  merit_scale_q::Float64 = 1.0,
  merit_scale_v::Float64 = 1.0,
  merit_fallback_max_mismatch::Bool = true,
  trust_region_enabled::Bool = false,
  trust_region_initial_radius::Float64 = 1.0,
  trust_region_min_radius::Float64 = 1e-4,
  trust_region_max_radius::Float64 = 10.0,
  trust_region_eta_accept::Float64 = 0.1,
  trust_region_shrink_factor::Float64 = 0.5,
  trust_region_expand_factor::Float64 = 2.0,
  trust_region_expand_threshold::Float64 = 0.75,
  trust_region_step_mode::Symbol = :scaled,
  opt_flatstart::Bool = net.flatstart,
  pv_table_rows::Int = 30,
  validate_limits_after_pf::Bool = false,
  q_limit_violation_headroom::Float64 = 0.0,
  # the Q-limit defaults of this entry read DEFAULT_QLIMIT_CONFIG (one source
  # with the template since 0.30.0); the vector defaults stay fresh literals,
  # a shared constant vector would be the same object in every call
  lock_pv_to_pq_buses::AbstractVector{Int} = Int[],
  qlimit_mode::Symbol = :switch_to_pq,
  qlimit_max_outer::Int = 30,
  start_projection::Bool = false,
  start_projection_try_dc_start::Bool = true,
  start_projection_try_blend_scan::Bool = true,
  start_projection_branch_guard::Bool = true,
  start_projection_measure_candidates::Bool = true,
  start_projection_accept_unmeasured_dc_start::Bool = false,
  start_projection_blend_lambdas::AbstractVector{<:Real} = [0.25, 0.5, 0.75],
  start_projection_dc_angle_limit_deg::Float64 = 60.0,
  start_projection_requested_angle_mode::Symbol = :classic,
  start_projection_requested_voltage_mode::Symbol = :classic,
  start_projection_ratio_profile::Bool = false,
  start_rotate_behind_pst::Bool = false,
  start_current_iteration_enabled::Bool = false,
  start_current_iteration_max_iter::Int = 10,
  start_current_iteration_tol::Float64 = 1.0e-3,
  start_current_iteration_damping::Float64 = 0.5,
  start_current_iteration_accept_only_if_improved::Bool = true,
  start_current_iteration_min_improvement_factor::Float64 = 0.98,
  start_current_iteration_vm_min_pu::Float64 = 0.5,
  start_current_iteration_vm_max_pu::Float64 = 1.5,
  start_current_iteration_max_angle_step_deg::Float64 = 30.0,
  start_current_iteration_only_for_large_cases::Bool = false,
  apslf_start_enabled::Bool = false,
  apslf_start_order::Int = 40,
  qlimit_start_iter::Int = DEFAULT_QLIMIT_CONFIG.start_iter,
  qlimit_start_mode::Symbol = DEFAULT_QLIMIT_CONFIG.start_mode,
  qlimit_auto_q_delta_pu::Float64 = DEFAULT_QLIMIT_CONFIG.auto_q_delta_pu,
  qlimit_trace_buses::AbstractVector{Int} = Int[],
  qlimit_lock_reason::Symbol = :manual,
  qlimit_guard::Bool = DEFAULT_QLIMIT_CONFIG.guard,
  qlimit_guard_min_q_range_pu::Float64 = DEFAULT_QLIMIT_CONFIG.guard_min_q_range_pu,
  qlimit_guard_zero_range_mode::Symbol = DEFAULT_QLIMIT_CONFIG.guard_zero_range_mode,
  qlimit_guard_narrow_range_mode::Symbol = DEFAULT_QLIMIT_CONFIG.guard_narrow_range_mode,
  qlimit_guard_log::Bool = DEFAULT_QLIMIT_CONFIG.guard_log,
  qlimit_guard_max_switches::Int = DEFAULT_QLIMIT_CONFIG.guard_max_switches,
  qlimit_guard_accept_bounded_violations::Bool = DEFAULT_QLIMIT_CONFIG.guard_accept_bounded_violations,
  qlimit_guard_max_remaining_violations::Int = DEFAULT_QLIMIT_CONFIG.guard_max_remaining_violations,
  qlimit_guard_freeze_after_repeated_switching::Bool = DEFAULT_QLIMIT_CONFIG.guard_freeze_after_repeated_switching,
  qlimit_guard_violation_mode::Symbol = DEFAULT_QLIMIT_CONFIG.guard_violation_mode,
  qlimit_guard_violation_threshold_pct::Float64 = DEFAULT_QLIMIT_CONFIG.guard_violation_threshold_pct,
  qlimits_enabled::Bool = true,
  qlimit_enforcement_mode::Symbol = DEFAULT_QLIMIT_CONFIG.enforcement_mode,
  wrong_branch_detection::Symbol = :warn,
  wrong_branch_rescue::Bool = false,
  wrong_branch_min_vm_pu::Float64 = 0.70,
  wrong_branch_max_vm_pu::Float64 = 1.30,
  wrong_branch_max_angle_spread_deg::Float64 = 180.0,
  wrong_branch_max_branch_angle_deg::Float64 = 90.0,
  wrong_branch_min_low_vm_count::Int = 1,
  wrong_branch_min_vn_kV::Float64 = 100.0,
  wrong_branch_low_vm_share::Float64 = 0.05,
  wrong_branch_max_bus_angle_deg::Float64 = 120.0,
  wrong_branch_max_plain_steps::Int = 20,
  wrong_branch_collapse_vm_pu::Float64 = 0.5,
  wrong_branch_max_reference_branch_angle_deg::Float64 = 90.0,
  wrong_branch_rescue_max_attempts::Int = 2,
  performance_profile = nothing,
  rectangular_workspace_reuse::Bool = true,
  rectangular_preallocate_workspace::Symbol = :auto,
  rectangular_workspace_min_buses::Int = 1000,
  linear_solver::Symbol = :umfpack_reuse,
  islands_enabled::Bool = false,
  islands_mode::Symbol = :solve_independent,
  islands_reference_policy::Symbol = :matpower_like,
  islands_diagnostic_continue_after_failure::Bool = false,
  # runtime.parallel.* overrides for the solve_parallel island path; nothing
  # resolves from the ACTIVE configuration (runtime_config().parallel) at the
  # fan-out site, read once by the orchestrator before any task spawns
  islands_parallel_enabled::Union{Nothing,Bool} = nothing,
  islands_parallel_max_tasks::Union{Nothing,Int} = nothing,
  islands_parallel_min_work_items::Union{Nothing,Int} = nothing,
  # islands of at least this many buses run on their own tasks when two or
  # more of them exist (0.30.2, power_flow.islands.parallel_min_buses);
  # `nothing` takes the default
  islands_parallel_min_buses::Union{Nothing,Int} = nothing,
  distributed_slack_enabled::Bool = false,
  distributed_slack_p_mode::Symbol = :pg_weighted,
  distributed_slack_respect_p_limits::Bool = true,
  distributed_slack_fallback::Symbol = :error,
  distributed_slack_weights::AbstractDict{String,Float64} = Dict{String,Float64}(),
  auto_slack::Bool = false,
)
  _validate_rectangular_powerflow_options(method = :rectangular, sparse = true)
  # Promote a reference before the merged working copy is built, so the
  # original net and the solve see the same slack.
  auto_slack && ensureSlack!(net; log = true)
  wnet, reps, has_merges = _merged_pf_net(net)
  refreshBusTypesFromProsumers!(wnet)

  # Keep this definition ahead of the island branch below. A nested `function`
  # creates its local binding only when the definition statement *executes* --
  # unlike a top-level method, it is not hoisted. Defining it further down (after
  # the island branch, next to the non-island call site) therefore made every
  # island-wise run with an active link merge die with an UndefVarError, after
  # all islands had already converged.
  function _sync_merged_results_to_original!(converged::Bool)
    # wnet holds the contracted topology, so every original bus reads its
    # voltage from the representative of its link cluster. All buses of a
    # cluster are electrically the same node, hence they legitimately share
    # vm/va.
    for i in eachindex(net.nodeVec)
      src = wnet.nodeVec[reps[i]]
      net.nodeVec[i]._vm_pu = src._vm_pu
      net.nodeVec[i]._va_deg = src._va_deg
    end
    # the bus powers go back split over the members (slack P, PV/slack Q,
    # Q-limit events, total bus power)
    _split_merged_bus_powers!(net, wnet, reps; converged = converged)
    # bus types and the clamped Q schedules of the classic modes
    _sync_merged_qlimit_outcome!(net, wnet, reps)
    # Shunt powers depend on the bus voltage and were computed on the merged net,
    # where they sit on the representative. Recompute them on the original net so
    # reporting attributes them to the bus the user actually modelled.
    updateShuntPowers!(net = net)
  end

  # An island always finds itself a reference:
  # one that lost its slack borrows a PV bus, and one without any
  # voltage-controlled unit takes its strongest generating unit, whatever
  # auto_slack says. auto_slack keeps governing the whole network without a
  # registered slack (ensureSlack! above); a load-only island still has no
  # candidate and is rejected by _validate_island_references!.
  island_report = detect_ac_islands(wnet; promote_generators = true)
  # one angle reference per synchronous island, enforced on BOTH paths
  # (single- and multi-island): a second reference would otherwise surface
  # later as the generic unsupported-bus-type abort in the mismatch assembly
  _validate_single_reference_per_island!(wnet, island_report)
  # The solver options in one NamedTuple, built once here and splatted into
  # the three runpf_rectangular! calls below (island, merged, plain), so an
  # option is forwarded to every path by one entry (#456: an option missing
  # from a call ran on the callee's default without any message). The island
  # call overrides four of them. Keys and order are those of the former
  # explicit calls.
  solver_opts = (;
    damp,
    autodamp,
    autodamp_min,
    newton_update,
    power_mode,
    power_mode_lu,
    jacobian_reuse,
    jacobian_reuse_min_reduction,
    jacobian_reuse_max_steps,
    jacobian_fixed_pattern,
    jacobian_fixed_pattern_min_buses,
    qlimit_warm_clamps,
    merit_enabled,
    merit_armijo_c1,
    merit_scale_p,
    merit_scale_q,
    merit_scale_v,
    merit_fallback_max_mismatch,
    trust_region_enabled,
    trust_region_initial_radius,
    trust_region_min_radius,
    trust_region_max_radius,
    trust_region_eta_accept,
    trust_region_shrink_factor,
    trust_region_expand_factor,
    trust_region_expand_threshold,
    trust_region_step_mode,
    wrong_branch_detection,
    wrong_branch_rescue,
    wrong_branch_min_vm_pu,
    wrong_branch_max_vm_pu,
    wrong_branch_max_angle_spread_deg,
    wrong_branch_max_branch_angle_deg,
    wrong_branch_min_low_vm_count,
    wrong_branch_min_vn_kV,
    wrong_branch_low_vm_share,
    wrong_branch_max_bus_angle_deg,
    wrong_branch_max_plain_steps,
    wrong_branch_collapse_vm_pu,
    wrong_branch_max_reference_branch_angle_deg,
    wrong_branch_rescue_max_attempts,
    opt_flatstart,
    pv_table_rows,
    lock_pv_to_pq_buses,
    qlimit_mode,
    qlimit_max_outer,
    start_projection,
    start_projection_try_dc_start,
    start_projection_try_blend_scan,
    start_projection_branch_guard,
    start_projection_measure_candidates,
    start_projection_accept_unmeasured_dc_start,
    start_projection_blend_lambdas,
    start_projection_dc_angle_limit_deg,
    start_projection_requested_angle_mode,
    start_projection_requested_voltage_mode,
    start_projection_ratio_profile,
    start_rotate_behind_pst,
    start_current_iteration_enabled,
    start_current_iteration_max_iter,
    start_current_iteration_tol,
    start_current_iteration_damping,
    start_current_iteration_accept_only_if_improved,
    start_current_iteration_min_improvement_factor,
    start_current_iteration_vm_min_pu,
    start_current_iteration_vm_max_pu,
    start_current_iteration_max_angle_step_deg,
    start_current_iteration_only_for_large_cases,
    apslf_start_enabled,
    apslf_start_order,
    qlimit_start_iter,
    qlimit_start_mode,
    qlimit_auto_q_delta_pu,
    qlimit_trace_buses,
    qlimit_lock_reason,
    qlimit_guard,
    qlimit_guard_min_q_range_pu,
    qlimit_guard_zero_range_mode,
    qlimit_guard_narrow_range_mode,
    qlimit_guard_log,
    qlimit_guard_max_switches,
    qlimit_guard_accept_bounded_violations,
    qlimit_guard_max_remaining_violations,
    qlimit_guard_freeze_after_repeated_switching,
    qlimit_guard_violation_mode,
    qlimit_guard_violation_threshold_pct,
    qlimits_enabled,
    qlimit_enforcement_mode,
    rectangular_workspace_reuse,
    rectangular_preallocate_workspace,
    rectangular_workspace_min_buses,
    linear_solver,
    distributed_slack_enabled,
    distributed_slack_p_mode,
    distributed_slack_respect_p_limits,
    distributed_slack_fallback,
    distributed_slack_weights,
    performance_profile,
  )

  if length(island_report.rows) > 1 && any(row -> row.n_branch > 0, island_report.rows)
    # a run prints the table once itself (_execute_sparlectra_powerflow!)
    verbose > 0 && _print_ac_island_summary(island_report)
    # the artifact goes into the run's output directory only; without one
    # (library calls, N-1 and scenario workers) nothing is written: the
    # former fallback tempdir() was one fixed path every solve overwrote
    artifact_dir = performance_profile isa AbstractDict ? get(performance_profile, :output_dir, nothing) : nothing
    if artifact_dir !== nothing
      try
        mkpath(String(artifact_dir))
        island_artifact = joinpath(String(artifact_dir), "ac_islands.csv")
        write_ac_island_report(island_artifact, island_report)
        println("AC island diagnostic artifact: ", island_artifact)
      catch err
        @warn "Unable to write AC island diagnostic artifact" exception = (err, catch_backtrace())
      end
    end
    if !islands_enabled
      error(AC_ISLAND_DISABLED_MESSAGE)
    end
    islands_mode in (:solve_independent, :solve_parallel) || error("Unsupported power_flow.islands.mode=$(islands_mode).")
    islands_reference_policy === :matpower_like || error("Unsupported power_flow.islands.reference_policy=$(islands_reference_policy).")
    _validate_island_references!(island_report)
    # a fresh Q-limit log per solve, like the single-island path: the
    # islands' events are copied in by _sync_island_solution!
    resetQLimitLog!(wnet)
    total_iters = 0
    first_failure = nothing
    island_statuses = Dict{Int,Any}()
    performance_profile isa AbstractDict && (performance_profile[:ac_island_solver_statuses] = island_statuses)
    # Phase 2: the island solve body is one closure shared by the serial and
    # the parallel path (the serial path runs the SAME function, not a copy).
    # A worker writes only into its own worker_profile: the shared profile on
    # the serial path (today's behavior), a _perf_profile_child on the
    # parallel path; the diagnostic prefix is therefore a per-worker value.
    # power mode: the island nets are fresh copies in every solve; they
    # record their `power_mode_lu = auto` decision into the memo of the
    # caller's network under the island's smallest bus index, so each island
    # decides once per network and not in every solve. Taken here, before
    # any island task starts (the memo has its own lock).
    island_lu_memo = power_mode ? _power_cache!(net).lu_memo : nothing
    # every island net starts from one copy of wnet without the containers
    # the cut replaces (_island_net_base), not from a copy of the whole net
    # per island. The results of an island go back into those containers
    # only (_sync_island_solution!, _sync_island_qlimit_outcome!), so the
    # base stays valid while the islands are solved one after the other.
    island_base = _island_net_base(wnet)
    # islands taken over from the previous run (with_island_memory). The
    # power mode keeps state across solves, and a diagnosed run records
    # what a solve does: both solve every island.
    diagnosed = performance_profile isa AbstractDict && get(performance_profile, :capture_initial_residual_rows, false) === true
    memory = (power_mode || diagnosed) ? nothing : _ISLAND_MEMORY[]
    memory_options = memory === nothing ? zero(UInt64) : _content_hash((maxIte, tolerance, Base.structdiff(solver_opts, (; performance_profile = nothing, lock_pv_to_pq_buses = nothing))), zero(UInt64), 0)
    solve_island = function (row, worker_profile)
      local it = 0
      local status = 2
      local stage = :island_net_setup
      local inet = nothing
      # Islands share one output_dir; without a per-island prefix, fixed-name
      # diagnostic artifacts (merit_linesearch.log, trust_region.log,
      # current_iteration_start.log, apslf_start.log) would be silently
      # overwritten by each subsequent island's solve.
      worker_profile isa AbstractDict && (worker_profile[:diagnostic_artifact_prefix] = "ac_island_$(row.island_id)_")
      try
        inet = _prepare_island_net(wnet, row; base = island_base)
        island_lu_memo === nothing || _share_power_mode_lu_memo!(inet, island_lu_memo, minimum(row.buses))
        local_locks = _island_local_buses(row, lock_pv_to_pq_buses)
        local_weights = _island_dslack_weights(wnet, inet, row, distributed_slack_weights)
        memory_key = zero(UInt64)
        if memory !== nothing
          memory_key = _island_input_hash(inet, _content_hash((local_locks, local_weights), memory_options, 0))
          known = _island_memory_take!(memory, memory_key)
          known === nothing || return known
        end
        stage = :pre_nr_setup
        it, status = runpf_rectangular!(
          inet,
          maxIte,
          tolerance,
          verbose;
          solver_opts...,
          # an island solve runs without the wrong-branch rescue
          wrong_branch_rescue = false,
          wrong_branch_rescue_max_attempts = 0,
          # internal positions of the whole net -> positions in this island
          # (the island renumbers its buses 1..n_island)
          lock_pv_to_pq_buses = local_locks,
          distributed_slack_weights = local_weights,
          performance_profile = worker_profile,
        )
        if status == 0
          stage = :post_solve_validation
          all(isfinite(something(wnode._vm_pu, NaN)) && isfinite(something(wnode._va_deg, NaN)) for wnode in inet.nodeVec) || error("AC island $(row.island_id) produced nonfinite voltage results.")
        end
        result = (; it, status, inet, stage, error = nothing, stacktrace_top = "")
        (memory !== nothing && status == 0) && _island_memory_put!(memory, memory_key, result)
        return result
      catch err
        frames = stacktrace(catch_backtrace())
        top = isempty(frames) ? "" : sprint(show, first(frames))
        return (; it, status, inet, stage, error = err, stacktrace_top = top)
      end
    end

    # Post-processing of one island result: status bookkeeping, outer-net
    # status, solution write-back, failure collection. Runs serially in
    # island-report order on BOTH paths, so status sequences and the merged
    # solution are identical serial vs parallel.
    handle_island_result! = function (row, res; throw_immediately::Bool)
      if res.error !== nothing
        err = res.error
        island_rect_status = res.inet === nothing ? nothing : rectangular_pf_status(res.inet)
        base_status = island_rect_status === nothing ? NamedTuple() : island_rect_status
        failure_status = merge(
          base_status,
          (;
            island_id = row.island_id,
            final_mismatch = hasproperty(base_status, :final_mismatch) ? base_status.final_mismatch : NaN,
            iterations = res.it,
            reason = :solver_exception,
            status = :failed,
            stage = res.stage,
            exception_type = nameof(typeof(err)),
            exception_message = sprint(showerror, err),
            stacktrace_top = res.stacktrace_top,
          ),
        )
        island_statuses[Int(row.island_id)] = failure_status
        _set_rectangular_pf_status!(net, failure_status)
        first_failure === nothing && (first_failure = err)
        throw_immediately && throw(err)
        return nothing
      end
      total_iters += res.it
      island_rect_status = rectangular_pf_status(res.inet)
      if res.status != 0
        failure_stage = res.it == 0 ? :pre_nr_setup : :newton_iteration
        failure_reason = island_rect_status !== nothing && hasproperty(island_rect_status, :reason) ? island_rect_status.reason : :nr_not_converged
        failure_outcome = island_rect_status !== nothing && hasproperty(island_rect_status, :status) ? island_rect_status.status : :not_converged
        failure_status = merge(island_rect_status === nothing ? NamedTuple() : island_rect_status, (; island_id = row.island_id, iterations = res.it, reason = failure_reason, status = failure_outcome, stage = failure_stage, exception_type = "", exception_message = "", stacktrace_top = ""))
        island_statuses[Int(row.island_id)] = failure_status
        _set_rectangular_pf_status!(net, failure_status)
        err = ErrorException("AC island $(row.island_id) power-flow solve failed:\n  buses=$(row.n_bus) branches=$(row.n_branch) ref=$(row.chosen_ref_bus)\n  bus_types: PV=$(row.n_pv) PQ=$(row.n_pq) REF=$(row.n_ref)\n  iterations=$(res.it) final_status=$(res.status)")
        first_failure === nothing && (first_failure = err)
        throw_immediately && throw(err)
        return nothing
      end
      success_status = merge(island_rect_status === nothing ? NamedTuple() : island_rect_status, (; island_id = row.island_id, iterations = res.it, status = :converged, reason = :none, stage = :post_solve_validation, exception_type = "", exception_message = "", stacktrace_top = ""))
      island_statuses[Int(row.island_id)] = success_status
      _sync_island_solution!(wnet, res.inet, row)
      _sync_island_qlimit_outcome!(wnet, res.inet, row)
      return nothing
    end

    # runtime.parallel resolution: explicit kwargs win, otherwise the ACTIVE
    # configuration decides. Read ONCE here by the orchestrator, before any
    # task spawns; workers never touch the config globals.
    parallel_runtime = runtime_config().parallel
    parallel_on = something(islands_parallel_enabled, parallel_runtime.enabled)
    parallel_cap = islands_parallel_max_tasks === nothing ? parallel_max_tasks(parallel_runtime) : islands_parallel_max_tasks
    # 0.30.2: parallel island solving is not a mode any more. Islands of at
    # least `islands_parallel_min_buses` buses run on their own tasks
    # whenever two or more of them exist, the process has more than one
    # thread and runtime.parallel.enabled is on (the only master switch);
    # smaller islands run afterwards on this task. With one thread, or
    # below the threshold, the solve is the serial loop below.
    min_buses = something(islands_parallel_min_buses, DEFAULT_ISLANDS_PARALLEL_MIN_BUSES)
    rows = island_report.rows
    big_islands = [i for i in eachindex(rows) if rows[i].n_bus >= min_buses]
    use_parallel = parallel_on && Threads.nthreads() > 1 && parallel_cap > 1 && length(big_islands) >= 2

    if use_parallel
      # spawn the large islands in DESCENDING bus-count order (largest first
      # for load balance); every island owns its subnet, workspace, linear
      # context and status (solve_island works on _prepare_island_net, a
      # copy); fetch and post-process in island-report order so the merged
      # results, statuses and logs stay deterministic
      spawn_order = sort(big_islands; by = i -> rows[i].n_bus, rev = true)
      children = Vector{Any}(undef, length(rows))
      tasks = Vector{Union{Nothing,Task}}(nothing, length(rows))
      # the semaphore enforces runtime.parallel.max_tasks
      sem = Base.Semaphore(max(1, parallel_cap))
      t_fanout = time_ns()
      for i in spawn_order
        let row_i = rows[i], child = _perf_profile_child(performance_profile)
          children[i] = child
          tasks[i] = Threads.@spawn begin
            Base.acquire(sem)
            try
              solve_island(row_i, child)
            finally
              Base.release(sem)
            end
          end
        end
      end
      results = Vector{Any}(undef, length(rows))
      for i in big_islands
        results[i] = fetch(tasks[i])
      end
      # the small islands after the parallel ones, on this task, in island
      # order
      for i in eachindex(rows)
        tasks[i] === nothing || continue
        children[i] = _perf_profile_child(performance_profile)
        results[i] = solve_island(rows[i], children[i])
      end
      _perf_profile_add!(performance_profile, :parallel_wall_time, (time_ns() - t_fanout) / 1e9, 0)
      for i in eachindex(rows)
        _perf_profile_merge!(performance_profile, children[i], "ac_island_$(rows[i].island_id)_")
      end
      # diagnostic_continue_after_failure = false under parallel: every
      # island is already in flight when the first failure surfaces, so all
      # islands are recorded with their REAL status (never
      # skipped_after_previous_failure); the failure is thrown after the
      # aggregate merge below, exactly like the continue-after case.
      for i in eachindex(rows)
        handle_island_result!(rows[i], results[i]; throw_immediately = false)
      end
    else
      for row in island_report.rows
        if first_failure !== nothing && !islands_diagnostic_continue_after_failure
          skipped_status = (;
            island_id = row.island_id,
            final_mismatch = NaN,
            iterations = 0,
            reason = :skipped_after_previous_failure,
            status = :skipped_after_previous_failure,
            stage = :skipped_after_previous_failure,
            exception_type = "",
            exception_message = "previous island failed and diagnostic continuation is disabled",
            stacktrace_top = "",
          )
          island_statuses[Int(row.island_id)] = skipped_status
          _set_rectangular_pf_status!(net, skipped_status)
          continue
        end
        handle_island_result!(row, solve_island(row, performance_profile); throw_immediately = !islands_diagnostic_continue_after_failure)
      end
    end
    performance_profile isa AbstractDict && delete!(performance_profile, :diagnostic_artifact_prefix)
    if first_failure !== nothing
      island_message = _islandwise_failure_message(performance_profile)
      throw(ErrorException(island_message === nothing ? sprint(showerror, first_failure) : island_message))
    end
    updateShuntPowers!(net = wnet)
    island_final_mismatches = Float64[Float64(getproperty(status, :final_mismatch)) for status in values(island_statuses) if hasproperty(status, :final_mismatch) && isfinite(Float64(getproperty(status, :final_mismatch)))]
    aggregate_final_mismatch = isempty(island_final_mismatches) ? NaN : maximum(island_final_mismatches)
    aggregate_base_status = first(values(island_statuses))
    aggregate_status = merge(
      aggregate_base_status,
      (;
        numerical_converged = true,
        nr_converged = true,
        active_set_converged = true,
        q_limit_active_set_ok = true,
        final_converged = true,
        status = :converged,
        reason = :none,
        reason_text = "All AC islands converged independently.",
        final_mismatch = aggregate_final_mismatch,
        nr_final_mismatch = aggregate_final_mismatch,
        iterations = total_iters,
        island_wise_all_converged = true,
        post_merge_validation_status = :not_applicable,
        post_merge_final_mismatch = NaN,
        post_merge_mismatch_status = :not_applicable,
        stage = :island_wise_complete,
        exception_type = "",
        exception_message = "",
        stacktrace_top = "",
      ),
    )
    # Distributed slack (#192): the aggregate base status is an arbitrary
    # island's status, so its distributed_slack_* fields describe only that
    # island (measured: the top level reported the 2-bus mini island's
    # lambda_P = 0 while the 266-bus island carried the actual correction).
    # Aggregate over all islands: lambda_p sums to the total redistributed
    # power; per-island values remain in the per-island statuses.
    ds_islands = [st for st in values(island_statuses) if hasproperty(st, :distributed_slack_active) && st.distributed_slack_active]
    if any(st -> hasproperty(st, :distributed_slack_active), values(island_statuses))
      # the participation tables carry island bus and unit numbers; the
      # aggregate holds all of them in the numbering of the net, so the
      # result tables put each share on its own bus and unit (the base
      # status alone put one island's shares on buses 1, 2, ... of the net)
      island_row = Dict(Int(r.island_id) => r for r in island_report.rows)
      ds_participation = reduce(vcat, (_island_participation_to_net(st.distributed_slack_participation, island_row[Int(st.island_id)].buses, _island_prosumer_indices(wnet, Set(island_row[Int(st.island_id)].buses))) for st in ds_islands); init = NamedTuple[])
      aggregate_status = merge(
        aggregate_status,
        (;
          distributed_slack_active = !isempty(ds_islands),
          distributed_slack_lambda_p_pu = isempty(ds_islands) ? 0.0 : sum(st.distributed_slack_lambda_p_pu for st in ds_islands),
          distributed_slack_lambda_p_mw = isempty(ds_islands) ? 0.0 : sum(st.distributed_slack_lambda_p_mw for st in ds_islands),
          distributed_slack_participants = isempty(ds_islands) ? 0 : sum(st.distributed_slack_participants for st in ds_islands),
          distributed_slack_dropped = isempty(ds_islands) ? 0 : sum(st.distributed_slack_dropped for st in ds_islands),
          distributed_slack_p_limit_violations = isempty(ds_islands) ? 0 : sum(st.distributed_slack_p_limit_violations for st in ds_islands),
          distributed_slack_participation = ds_participation,
        ),
      )
    end
    # Wrong-branch verdict: the base status is one island's, so its
    # wrong_branch_* and branch_quality_* fields described that island only
    # (case_SyntheticUSA: the run read ok while its 70000-bus island read
    # warn). The aggregate takes them from the island with the worst verdict
    # (fail, warn, ok, not checked), among equals from the largest island.
    wb_islands = [(id, st) for (id, st) in island_statuses if hasproperty(st, :wrong_branch_status)]
    if !isempty(wb_islands)
      wb_rank(s) = s === :fail ? 3 : s === :warn ? 2 : s === :ok ? 1 : 0
      wb_size = Dict(Int(r.island_id) => length(r.buses) for r in island_report.rows)
      _, wb_worst = argmax(p -> (wb_rank(p[2].wrong_branch_status), get(wb_size, Int(p[1]), 0)), wb_islands)
      wb_keys = Tuple(k for k in propertynames(wb_worst) if startswith(String(k), "wrong_branch_") || startswith(String(k), "branch_quality_"))
      aggregate_status = merge(aggregate_status, NamedTuple{wb_keys}(Tuple(getproperty(wb_worst, k) for k in wb_keys)))
    end
    # power-mode LU (0.30.2): the base status is one island's; the
    # aggregate carries every island's choice in one run-log line and the
    # per-island rows, the estimates stay per island
    lu_islands = sort([(id, st) for (id, st) in island_statuses if hasproperty(st, :power_mode_lu_line)]; by = first)
    if !isempty(lu_islands)
      common(f) = (vals = unique(getproperty(st, f) for (_, st) in lu_islands); length(vals) == 1 ? only(vals) : :mixed)
      aggregate_status = merge(
        aggregate_status,
        (;
          power_mode_lu_choice = common(:power_mode_lu_choice),
          power_mode_lu_source = common(:power_mode_lu_source),
          power_mode_lu_klu_est_flops = NaN,
          power_mode_lu_line = join(("island $(id): $(st.power_mode_lu_line)" for (id, st) in lu_islands), "; "),
          power_mode_lu_islands = [(island_id = id, choice = st.power_mode_lu_choice, source = st.power_mode_lu_source, klu_est_flops = st.power_mode_lu_klu_est_flops) for (id, st) in lu_islands],
        ),
      )
    end
    # fixed Jacobian pattern (1.2.3): decided per island (auto by the bus
    # count of the island); the aggregate names every island's decision
    fp_islands = sort([(id, st) for (id, st) in island_statuses if hasproperty(st, :jacobian_fixed_pattern_line)]; by = first)
    if length(fp_islands) > 1
      fp_reasons = unique(st.jacobian_fixed_pattern_reason for (_, st) in fp_islands)
      aggregate_status = merge(
        aggregate_status,
        (;
          jacobian_fixed_pattern = any(st.jacobian_fixed_pattern for (_, st) in fp_islands),
          jacobian_fixed_pattern_reason = length(fp_reasons) == 1 ? only(fp_reasons) : :mixed,
          jacobian_fixed_pattern_line = join(("island $(id): $(st.jacobian_fixed_pattern_line)" for (id, st) in fp_islands), "; "),
        ),
      )
      # the profile holds the keys of the island solved last; the aggregate
      # replaces them like in the status
      if performance_profile isa AbstractDict
        performance_profile[:jacobian_fixed_pattern] = aggregate_status.jacobian_fixed_pattern
        performance_profile[:jacobian_fixed_pattern_reason] = aggregate_status.jacobian_fixed_pattern_reason
      end
    end
    _set_rectangular_pf_status!(net, aggregate_status)
    if performance_profile isa AbstractDict
      performance_profile[:island_wise_all_converged] = true
      performance_profile[:post_merge_validation_status] = :not_applicable
      performance_profile[:post_merge_final_mismatch] = NaN
      performance_profile[:post_merge_mismatch_status] = :not_applicable
    end
    if has_merges
      # every island converged here
      _sync_merged_results_to_original!(true)
    elseif wnet !== net
      for i in eachindex(net.nodeVec)
        net.nodeVec[i]._vm_pu = wnet.nodeVec[i]._vm_pu
        net.nodeVec[i]._va_deg = wnet.nodeVec[i]._va_deg
      end
    end
    return total_iters, 0
  end

  if method === :rectangular
    if has_merges
      # P(U)/Q(U) units and voltage-dependent shunts solve on the merged
      # copy like on any net: the merge moves them onto the representative,
      # whose voltage they read (buildControlledSVec, the bus of a unit and
      # sh.busIdx). The refusal that stood here came with the P(U)/Q(U)
      # controllers (00fd7d9a), when a merged net fell back to the polar
      # full solver, which had no voltage-dependent terms. 890aa2ce moved
      # merged nets onto the rectangular solver, which builds those terms,
      # and kept the refusal; the island-wise solve of a merged net already
      # ran them.
      # the merged working copy is fresh in every solve: it takes the LU memo
      # of the caller's network (see the island path)
      power_mode && _share_power_mode_lu_memo!(wnet, _power_cache!(net).lu_memo, 0)
      iters, erg = runpf_rectangular!(wnet, maxIte, tolerance, verbose; solver_opts...)
    else
      iters, erg = runpf_rectangular!(wnet, maxIte, tolerance, verbose; solver_opts...)
    end
    rect_status = rectangular_pf_status(wnet)
    if rect_status !== nothing
      # A network with at most one AC island never enters the independent
      # per-island solve branch above, so this trivial case must report its
      # own convergence here instead of leaving the default `false` behind.
      if islands_enabled && erg == 0 && length(island_report.rows) <= 1
        rect_status = merge(rect_status, (; island_wise_all_converged = true))
      end
      _set_rectangular_pf_status!(net, rect_status)
    end
    # also after a failed solve: the unmerged path leaves the last iterate
    # on the net, and the merged one has to do the same, or the net keeps
    # its start voltages and an empty Q-limit log (sp_case60 with a closed
    # coupler: the log of a run stopped at max_iter was empty)
    if has_merges && (erg == 0 || rect_status !== nothing)
      _sync_merged_results_to_original!(erg == 0)
    end
    if validate_limits_after_pf && (verbose > 0)
      printFinalLimitValidation(has_merges ? net : wnet; q_headroom = q_limit_violation_headroom)
    end
    return iters, erg
  else
    throw(ArgumentError(unsupported_powerflow_method_message(method)))
  end
end
