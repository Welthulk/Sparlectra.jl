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
# This file is included inside module Sparlectra. Do not add a module wrapper here.
#
# DC power-flow per-island orchestration and Net write-back.
# Mirrors _run_apslf_powerflow! (src/acpflow/apslf_execution.jl)'s shape:
# detect_ac_islands -> per island _prepare_island_net/solve/_sync_island_solution!
# -> failure aggregation, INCLUDING the closed-link contraction
# (_merged_pf_net) the AC/APSLF paths use: without it the DC graph treats
# the two sections of one closed busbar coupler as separate nodes, which
# either splits off a false reference-less island (warmup_casePST) or
# silently solves the sections at different angles (found:
# 13.6 deg across the closed sp_case188 coupler).

# file: src/powerflow_dc/dc_network_solver.jl
# purpose: DC power-flow per-island orchestration: island preparation and
#          solve, solution write-back into the Net, and DC status assembly
#          with failure aggregation

# Minimal status NamedTuple for a DC solve. Deliberately does not reuse
# _apslf_pf_status/rectangular_pf_status's field shape: DC has no
# nr_converged/q_limit_active_set_ok/wrong_branch_* concepts.
function _dc_pf_status(converged::Bool, iterations::Int; extra::NamedTuple = NamedTuple())
  base = (
    numerical_converged = converged,
    final_converged = converged,
    status = converged ? :converged : :not_converged,
    reason = converged ? :none : :dc_solve_failed,
    reason_text = converged ? "DC power-flow linear solve completed." : "DC power-flow linear solve failed.",
    iterations = iterations,
    solver = :dc,
    stage = :dc_solve,
    exception_type = "",
    exception_message = "",
    stacktrace_top = "",
  )
  return merge(base, extra)
end

# Writes theta (deg) + vm_pu=1.0 into every bus, Pf/Pt (qFlow=0, lossless)
# into every in-service branch, and the slack generation, all on
# `inet` (an island-local net, or `net` itself in the single-island case).
# Populating the same four branch-flow fields the AC path uses is what lets
# _sync_island_solution! be reused completely unmodified for the multi-island
# case.
function _write_dc_solution!(inet::Net, slack_idx::Int, theta::Vector{Float64}, Pf::Vector{Float64}, Pt::Vector{Float64}, slack_p_mw::Float64, terms::Vector{_DcBranchTerm})
  @inbounds for (k, node) in enumerate(inet.nodeVec)
    node._vm_pu = 1.0
    node._va_deg = rad2deg(theta[k])
  end
  @inbounds for (l, term) in enumerate(terms)
    br = inet.branchVec[term.branch_idx]
    br.fBranchFlow = BranchFlow(1.0, rad2deg(theta[term.from]), Pf[l], 0.0)
    br.tBranchFlow = BranchFlow(1.0, rad2deg(theta[term.to]), Pt[l], 0.0)
    br.pLosses = 0.0
    br.qLosses = 0.0
  end
  # slack_p_mw is the injection into the branches; the slack bus's
  # generation adds what the bus draws itself (its loads at the 1 pu just
  # written, the static schedule buildComplexSVec gives the DC solve)
  p_cons, _ = _bus_consumption_MVA(inet; controllers = false)
  inet.nodeVec[slack_idx]._pƩGen = slack_p_mw + p_cons[slack_idx]
  return nothing
end

_dc_island_local_slack(inet::Net)::Int = something(findfirst(n -> getNodeType(n) == Slack, inet.nodeVec), 0)

"""
    _run_dc_powerflow!(net::Net, pf_cfg::PowerFlowConfig; verbose=0, performance_profile=nothing, spread_imbalance=false, zero_x_pu=0.0) -> (iterations::Int, erg::Int)

Solve `net`'s DC power flow (`power_flow.solver = :dc`), respecting
`power_flow.islands`: closed busbar couplers are contracted first
(`_merged_pf_net`, same as the AC/APSLF paths, solution mirrored back onto
the caller's net), then each AC island (`detect_ac_islands`, reused
unmodified) is solved independently via [`solve_dc_powerflow`](@ref) with
its own `matpower_like` reference bus, and the result is written back via
`_write_dc_solution!` + `_sync_island_solution!` (reused unmodified).
Sets [`dc_pf_status`](@ref) on `net`. `iterations` is always `1` (a direct
linear solve, not an iterative process); `erg == 0` means every island
solved (a linear solve either succeeds or throws, there is no partial
convergence state to report). `spread_imbalance` is forwarded to
`solve_dc_powerflow` per island: `false` (MATPOWER `dcpf`) for the standalone
DC power flow, `true` for the DC start of the AC solve
(`_dc_seed_rectangular_angles!`); `zero_x_pu` likewise (`0.0` refuses a
branch without series reactance, see [`assemble_dc_bbus`](@ref)).
"""
function _run_dc_powerflow!(net::Net, pf_cfg::PowerFlowConfig; verbose::Int = 0, performance_profile = nothing, spread_imbalance::Bool = false, zero_x_pu::Float64 = 0.0)::Tuple{Int,Int}
  foreach(_clear_branch_flow!, net.branchVec)
  refreshBusTypesFromProsumers!(net)
  # closed busbar couplers are contracted exactly like the AC/APSLF paths
  # do it (the merged working net aggregates the members' injections onto
  # the representative); the solution is mirrored back below. On the
  # merge-free common case _merged_pf_net hands back `net` itself.
  wnet, reps, has_merges = _merged_pf_net(net)
  angle_reference_rad = deg2rad(pf_cfg.dc.angle_reference_deg)
  island_report = detect_ac_islands(wnet)
  multi_island = length(island_report.rows) > 1 && any(row -> row.n_branch > 0, island_report.rows)

  # every cluster member takes its representative's solved state; the
  # branch flows travel by index (the merge rewires endpoints, it never
  # reorders the branch vector). Only the real slack node carries the
  # solved slack injection.
  sync_merges_back! = () -> begin
    for i in eachindex(net.nodeVec)
      src = wnet.nodeVec[reps[i]]
      net.nodeVec[i]._vm_pu = src._vm_pu
      net.nodeVec[i]._va_deg = src._va_deg
      getNodeType(net.nodeVec[i]) == Slack && (net.nodeVec[i]._pƩGen = src._pƩGen)
    end
    for i in eachindex(net.branchVec)
      src = wnet.branchVec[i]
      dst = net.branchVec[i]
      dst.fBranchFlow = src.fBranchFlow
      dst.tBranchFlow = src.tBranchFlow
      dst.pLosses = src.pLosses
      dst.qLosses = src.qLosses
    end
  end

  if !multi_island
    slack_idx = _dc_island_local_slack(wnet)
    slack_idx == 0 && error("DC power flow requires a Slack/REF bus; none found.")
    theta, Pf, Pt, slack_p_mw, terms = solve_dc_powerflow(wnet, slack_idx; angle_reference_rad, spread_imbalance, zero_x_pu, performance_profile)
    _write_dc_solution!(wnet, slack_idx, theta, Pf, Pt, slack_p_mw, terms)
    has_merges && sync_merges_back!()
    _set_dc_pf_status!(net, _dc_pf_status(true, 1))
    verbose > 0 && println("DC power flow solved: 1 island, ", length(terms), " branches, slack bus ", slack_idx, ", slack injection = ", round(slack_p_mw; digits = 4), " MW")
    return 1, 0
  end

  pf_cfg.islands.enabled || error(AC_ISLAND_DISABLED_MESSAGE)
  pf_cfg.islands.mode === :solve_independent || error("Unsupported power_flow.islands.mode=$(pf_cfg.islands.mode).")
  pf_cfg.islands.reference_policy === :matpower_like || error("Unsupported power_flow.islands.reference_policy=$(pf_cfg.islands.reference_policy).")
  _validate_island_references!(island_report)

  first_failure = nothing
  island_statuses = Dict{Int,Any}()
  performance_profile isa AbstractDict && (performance_profile[:ac_island_solver_statuses] = island_statuses)

  for row in island_report.rows
    if first_failure !== nothing && !pf_cfg.islands.diagnostic_continue_after_failure
      skipped = _dc_pf_status(false, 0; extra = (island_id = row.island_id, reason = :skipped_after_previous_failure, status = :skipped_after_previous_failure, stage = :skipped_after_previous_failure, reason_text = "previous island failed and diagnostic continuation is disabled"))
      island_statuses[Int(row.island_id)] = skipped
      _set_dc_pf_status!(net, skipped)
      continue
    end
    try
      inet = _prepare_island_net(wnet, row)
      slack_idx = _dc_island_local_slack(inet)
      slack_idx == 0 && error("AC island $(row.island_id) has no Slack/REF bus after preparation.")
      theta, Pf, Pt, slack_p_mw, terms = solve_dc_powerflow(inet, slack_idx; angle_reference_rad, spread_imbalance, zero_x_pu, performance_profile)
      _write_dc_solution!(inet, slack_idx, theta, Pf, Pt, slack_p_mw, terms)
      success = _dc_pf_status(true, 1; extra = (island_id = row.island_id,))
      island_statuses[Int(row.island_id)] = success
      _sync_island_solution!(wnet, inet, row)
    catch err
      frames = stacktrace(catch_backtrace())
      top = isempty(frames) ? "" : sprint(show, first(frames))
      failure = _dc_pf_status(false, 0; extra = (island_id = row.island_id, reason = :solver_exception, status = :failed, exception_type = nameof(typeof(err)), exception_message = sprint(showerror, err), stacktrace_top = top))
      island_statuses[Int(row.island_id)] = failure
      _set_dc_pf_status!(net, failure)
      first_failure === nothing && (first_failure = ErrorException("AC island $(row.island_id) DC power-flow solve failed:\n  buses=$(row.n_bus) branches=$(row.n_branch) ref=$(row.chosen_ref_bus)\n  $(sprint(showerror, err))"))
      pf_cfg.islands.diagnostic_continue_after_failure || rethrow()
    end
  end

  if first_failure !== nothing
    island_message = _islandwise_failure_message(performance_profile)
    throw(ErrorException(island_message === nothing ? sprint(showerror, first_failure) : island_message))
  end

  has_merges && sync_merges_back!()
  aggregate = _dc_pf_status(true, 1; extra = (reason_text = "All AC islands solved independently.", island_wise_all_converged = true, stage = :island_wise_complete))
  _set_dc_pf_status!(net, aggregate)
  performance_profile isa AbstractDict && (performance_profile[:island_wise_all_converged] = true)
  verbose > 0 && println("DC power flow solved: ", length(island_report.rows), " islands, all solved independently")
  return 1, 0
end
