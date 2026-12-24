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
# DC power-flow reporting and the public rundcpf! entry point.

# file: src/powerflow_dc/dc_report.jl
# purpose: DC power-flow result reporting (DcPowerFlowReport,
#          buildDcPowerFlowReport, printDcPowerFlowResults) and the public
#          rundcpf! entry point with optional AC-start seeding

"""
    DcPowerFlowReport

Structured container for DC power-flow results (see [`rundcpf!`](@ref)).

Deliberately not [`ACPFlowReport`](@ref): the DC model has no voltage
magnitude solution (always 1.0 pu by definition), no reactive power, no
losses (exactly zero, lossless model), and no iteration/tolerance concept
(a direct linear solve, not a Newton iteration), so those columns are
simply absent rather than filled with placeholder values.

# Fields
- `metadata`: Run/case metadata (`case`, `baseMVA`, `converged`, `elapsed_s`,
  `iterations`, `solver`, `timestamp`, plus `seed_ac_start`/`ac_converged`/
  `ac_iterations`/`ac_elapsed_s` when `rundcpf!` was called with
  `seed_ac_start=true`).
- `nodes`: Per-bus angle and specified generation/load.
- `branches`: Per-branch directional MW flow (`p_to_MW == -p_from_MW`, lossless).
"""
struct DcPowerFlowReport
  metadata::NamedTuple
  nodes::Vector{NamedTuple}
  branches::Vector{NamedTuple}
end

function Base.show(io::IO, report::DcPowerFlowReport)
  print(io, "DcPowerFlowReport(", "case=", report.metadata.case, ", converged=", report.metadata.converged, ", nodes=", length(report.nodes), ", branches=", length(report.branches), ")")
end

"""
    buildDcPowerFlowReport(net::Net; ct=0.0, converged=true) -> DcPowerFlowReport

Builds a structured report from a `net` already solved by [`rundcpf!`](@ref)
(or `_run_dc_powerflow!`). Reuses the same bus-name/power-component helpers
as [`buildACPFlowReport`](@ref) so DC and AC reports stay visually
consistent, but only includes the columns the DC model actually defines.
"""
function buildDcPowerFlowReport(net::Net; ct::Float64 = 0.0, converged::Bool = true)::DcPowerFlowReport
  busNameByIdx = bus_name_by_idx(net)
  nodes_sorted = sort(net.nodeVec, by = x -> x.busIdx)
  # no distributed-slack shares: a DC solve has none, and the status of an
  # earlier AC solve on the same net may still be there
  power_components = _bus_power_component_cache(net; distributed_slack = false)

  node_rows = NamedTuple[]
  for n in nodes_sorted
    p_gen, _, p_load, _ = _bus_power_components(power_components, n.busIdx)
    push!(node_rows, (bus = n.busIdx, bus_name = effective_bus_name(busNameByIdx, net, n.busIdx), type = toString(n._nodeType), va_deg = n._va_deg, p_gen_MW = p_gen, p_load_MW = p_load, original_bus_name = _original_bus_name(busNameByIdx, net, n.busIdx)))
  end

  branch_rows = NamedTuple[]
  for br in net.branchVec
    f = br.fBranchFlow
    t = br.tBranchFlow
    p_from = isnothing(f) || isnothing(f.pFlow) ? 0.0 : f.pFlow
    p_to = isnothing(t) || isnothing(t.pFlow) ? 0.0 : t.pFlow
    rated = isnothing(br.sn_MVA) ? 0.0 : br.sn_MVA
    overload = rated > 0.0 && max(abs(p_from), abs(p_to)) > rated
    from_name = effective_bus_name(busNameByIdx, net, br.fromBus)
    to_name = effective_bus_name(busNameByIdx, net, br.toBus)
    push!(branch_rows, (branch = br.comp.cName, branch_index = br.branchIdx, from_bus = br.fromBus, to_bus = br.toBus, status = br.status, p_from_MW = p_from, p_to_MW = p_to, rated_MVA = rated, overloaded = overload, from_bus_name = from_name, to_bus_name = to_name, branch_kind = _branch_kind_name(net, br)))
  end

  metadata = (case = net.name, baseMVA = net.baseMVA, converged = converged, elapsed_s = ct, iterations = 1, solver = :dc, timestamp = Dates.now())
  return DcPowerFlowReport(metadata, node_rows, branch_rows)
end

"""
    printDcPowerFlowResults(net::Net, ct::Float64; toFile=false, path="")

Compact text summary of a solved DC power flow, printed to `stdout` (or a
`result_<net.name>.txt` file when `toFile=true`, mirroring
`printACPFlowResults`'s file-output convention). Omits the Q/tap-
controller/wrong-branch sections that don't apply to the DC model.
"""
function printDcPowerFlowResults(net::Net, ct::Float64; toFile::Bool = false, path::String = "")
  if toFile
    filename = strip("result_$(net.name).txt")
    io = open(joinpath(path, filename), "w")
    @info "Results are written to $(joinpath(path, filename))"
  else
    io = Base.stdout
  end

  report = buildDcPowerFlowReport(net; ct = ct, converged = true)
  println(io, "=== DC power flow results for \"$(net.name)\" ===")
  @printf(io, "solver = dc, elapsed = %.4f s\n\n", ct)
  println(io, "Bus results:")
  @printf(io, "%6s  %-20s  %10s  %10s  %10s\n", "Bus", "Name", "Va[deg]", "Pgen[MW]", "Pload[MW]")
  for row in report.nodes
    @printf(io, "%6d  %-20s  %10.4f  %10.4f  %10.4f\n", row.bus, row.bus_name, _default0(row.va_deg), row.p_gen_MW, row.p_load_MW)
  end
  println(io, "\nBranch flows:")
  @printf(io, "%6s  %-12s  %6s  %6s  %10s  %10s\n", "Branch", "Name", "From", "To", "Pfrom[MW]", "Pto[MW]")
  for row in report.branches
    @printf(io, "%6d  %-12s  %6d  %6d  %10.4f  %10.4f\n", row.branch_index, row.branch, row.from_bus, row.to_bus, row.p_from_MW, row.p_to_MW)
  end

  toFile && close(io)
  return nothing
end

# Reactance floor of a branch without series reactance in the DC start
# (assemble_dc_bbus zero_x_pu): about the smallest series reactance of
# transmission couplings in grid operator models, so the substitute is
# stiff but not stiffer than branches the model already carries.
const _DC_START_ZERO_X_PU = 1e-4

"""
    _dc_seed_rectangular_angles!(net, pf_cfg; verbose=0, performance_profile=nothing)

Write a DC start for the Newton-Raphson solve into `net`: DC angles, the
slack at the magnitude stored at its bus (the solve holds it at its
setpoint), PV and PQ buses at the mean voltage
setpoint of the slack and PV buses of their AC island (1.0 pu in an island
without one), the magnitudes of the flat start (`initialVrect`). A PV bus
whose solver setpoint is its stored magnitude (no regulating generator with
a setpoint) keeps that magnitude. The islands are those the power flow
solves (closed bus links contracted): a part that hangs on the network
through a bus with switches alone starts at the mean of that network, and
the bus itself at the start of the buses its switches join it to.

The angles come from the DC power flow with the active power imbalance of
the schedule (the losses) shared by the generators at the slack and PV buses
in proportion to their scheduled Pg (`spread_imbalance = true` of
`solve_dc_powerflow`), not left at the slack as in MATPOWER `dcpf`; an
island whose slack has no scheduled Pg keeps the imbalance at the slack.
A branch without series reactance gets its impedance magnitude, at least
`_DC_START_ZERO_X_PU` (`zero_x_pu` of [`assemble_dc_bbus`](@ref)), instead of
refusing the net. The DC write sets `vm_pu = 1.0` on every bus, so the slack
magnitude is snapshotted before the solve and restored after it
(`initialVrect`'s non-flatstart path reads `node._vm_pu` directly). Shared by
[`rundcpf!`](@ref)'s `seed_ac_start=true` path, the config-driven
`power_flow.start_mode.dc_seed_unconditional` path in `execution.jl`, the
rescue ladder and the `:dc` stage of the scenario engine.
"""
function _dc_seed_rectangular_angles!(net::Net, pf_cfg::PowerFlowConfig; verbose::Int = 0, performance_profile = nothing)
  refreshBusTypesFromProsumers!(net)
  # the setpoint lookup (_bus_voltage_setpoints_from_prosumers) falls back
  # to node._vm_pu where no regulating generator carries a setpoint, and
  # the DC write overwrites node._vm_pu with 1.0: such buses and the slack
  # keep their stored magnitude, a PV bus with a generator setpoint starts
  # at the island mean like a PQ bus
  nodes = net.nodeVec
  has_setpoint = falses(length(nodes))
  for ps in net.prosumpsVec
    b = getPosumerBusIndex(ps)
    1 <= b <= length(nodes) && isGenerator(ps) && isRegulating(ps) && !isnothing(ps.vm_pu) && (has_setpoint[b] = true)
  end
  keep_vm = [(getNodeType(n) == Slack || (getNodeType(n) == PV && !has_setpoint[k])) ? n._vm_pu : nothing for (k, n) in enumerate(nodes)]
  # the islands as the power flow solves them: this net is not link-merged,
  # and a part that hangs on the network through a switch-only bus belongs
  # to the island of the buses its switches short it to
  start_vm = _pq_start_magnitudes(net; islands = first(_power_flow_islands(net)))
  _run_dc_powerflow!(net, pf_cfg; verbose, performance_profile, spread_imbalance = true, zero_x_pu = _DC_START_ZERO_X_PU)
  @inbounds for (k, n) in enumerate(nodes)
    vm = keep_vm[k]
    if vm !== nothing
      vm > 0.0 && (n._vm_pu = vm)
    elseif getNodeType(n) in (PV, PQ)
      n._vm_pu = start_vm[k]
    end
  end
  # a switch-only bus is typed Isolated and was not written above; the power
  # flow contracts its link group onto the smallest bus, so it takes the
  # start of the group
  _start_isolated_link_members!(net)
  return net
end

"""
    rundcpf!(net::Net; angle_reference_deg=0.0, verbose=0, performance_profile=nothing,
             seed_ac_start=false, ac_kwargs=NamedTuple()) -> DcPowerFlowReport

Solve the standalone, MATPOWER-`rundcpf`-equivalent DC power flow and write
the bus angles (voltage magnitude implicitly 1.0 pu everywhere, by DC-model
definition) and lossless branch flows back into `net`. The run is flagged
via [`dc_pf_status`](@ref), a status registry kept separate from
`rectangular_pf_status`, so AC reporting/status code never mistakes a DC
solution for an AC one. Respects `power_flow.islands` (each AC island is
solved independently, `matpower_like` reference bus). Ported from
MATPOWER's `rundcpf`/`makeBdc` (BSD-3-Clause; algorithm only, no code
copied).

# Keyword arguments
- `angle_reference_deg`: uniform angle offset added to every bus after the
  slack-referenced solve (see [`solve_dc_powerflow`](@ref) for why this is
  exact, not approximate). The slack bus itself is fixed at this reference.
- `seed_ac_start`: if `true`, after the DC solve succeeds, immediately runs
  the AC rectangular Newton-Raphson solve ([`runpf_rectangular!`](@ref))
  from the DC start of `_dc_seed_rectangular_angles!` (`opt_flatstart=false`,
  so the solver picks up `net`'s `_va_deg`/`_vm_pu` as its starting point).
  That start is a second DC solve with the active power imbalance shared by
  the generators in proportion to Pg, Slack/PV buses at their setpoints and
  PQ buses at the mean setpoint of their island. The AC call
  also defaults to `damp=1.0` (full Newton steps, matching what
  `run_sparlectra`'s config-driven path uses, `runpf_rectangular!`'s own
  bare keyword default, `damp=0.2`, is deliberately conservative for
  unmediated direct calls and would waste a good start on needlessly small
  steps). On return, `net` holds the **AC-converged** solution (not the DC
  one) when this option is used; the returned `DcPowerFlowReport` still
  reflects the MATPOWER DC solution (a useful before/after comparison
  point), with the AC outcome recorded in
  `report.metadata.ac_converged`/`ac_iterations`/`ac_elapsed_s`.
- `ac_kwargs`: extra keyword arguments forwarded to `runpf_rectangular!`
  when `seed_ac_start=true` (e.g. `(tol = 1e-9, maxiter = 40)`).
  `opt_flatstart` is always forced to `false` and cannot be overridden this
  way, since that is the entire point of seeding; `damp` defaults to `1.0`
  as described above but can be overridden here.
- `verbose`, `performance_profile`: forwarded to both the DC solve and (when
  `seed_ac_start=true`) the AC solve.

Does not support outer-loop controllers (tap/PST/shunt/... control):
the *static* effect of a phase-shifting transformer's current
`phase_shift_deg` is correctly represented in the DC model (it enters the
B′/injection math), but no outer loop adjusts it, which mirrors the existing
`power_flow.solver=:apslf` restriction.
"""
function rundcpf!(net::Net; angle_reference_deg::Float64 = 0.0, verbose::Int = 0, performance_profile = nothing, seed_ac_start::Bool = false, ac_kwargs::NamedTuple = NamedTuple())::DcPowerFlowReport
  t0 = time()
  pf_cfg = PowerFlowConfig(dc = DcPowerFlowConfig(angle_reference_deg = angle_reference_deg))
  # the report is always the MATPOWER dcpf solution; the AC seed below is a
  # second DC solve with the imbalance spread (_dc_seed_rectangular_angles!).
  # The DC write sets every magnitude to 1.0, so the seed gets the
  # magnitudes from before it (its setpoint snapshot reads them).
  vm_before = seed_ac_start ? [n._vm_pu for n in net.nodeVec] : nothing
  _run_dc_powerflow!(net, pf_cfg; verbose, performance_profile)
  ct = time() - t0
  report = buildDcPowerFlowReport(net; ct = ct, converged = true)

  if seed_ac_start
    for (k, n) in enumerate(net.nodeVec)
      n._vm_pu = vm_before[k]
    end
    _dc_seed_rectangular_angles!(net, pf_cfg; verbose, performance_profile)
    t1 = time()
    # runpf_rectangular!'s own bare keyword default (damp=0.2) is deliberately
    # conservative for unmediated direct calls; the config-driven run_sparlectra
    # path always uses damp=1.0 (full Newton steps, PowerFlowConfig has no damp
    # field of its own: the outer active-set/framework loop supplies it as a
    # runtime kwarg). Match that here so a good DC-angle start isn't wasted on
    # needlessly damped steps; still overridable via ac_kwargs.
    ac_damp = get(ac_kwargs, :damp, 1.0)
    ac_kwargs_clean = Base.structdiff(ac_kwargs, NamedTuple{(:opt_flatstart, :damp)})
    ac_iters, ac_erg = Base.invokelatest(runpf_rectangular!, net; opt_flatstart = false, damp = ac_damp, verbose = verbose, performance_profile = performance_profile, ac_kwargs_clean...)
    ac_ct = time() - t1
    verbose > 0 && println("DC-seeded AC power flow: ", ac_erg == 0 ? "converged" : "did NOT converge", " in ", ac_iters, " iteration(s), ", round(ac_ct; digits = 4), " s")
    metadata = merge(report.metadata, (seed_ac_start = true, ac_converged = ac_erg == 0, ac_iterations = ac_iters, ac_elapsed_s = ac_ct))
    report = DcPowerFlowReport(metadata, report.nodes, report.branches)
  end

  return report
end
