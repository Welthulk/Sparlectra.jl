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

# file: lib/SparlectraAdapters/src/powsybl/powsybl_mapping.jl
# purpose: build a Net from PowSyBl tables. Bus model: one bus per
#          bus-breaker bus, retained switches as links. Every element
#          mapper counts what it read, built and skipped, and every skip
#          carries a reason in the report. Units arrive as pypowsybl
#          delivers them (ohm, siemens, kV, degrees, MW, MVar, A) and are
#          converted here, once, to Sparlectra's per-unit convention:
#          branch impedance on the to-side nominal voltage, the complex
#          ratio at the from side (the MATPOWER model calcAdmittance uses).
#          Every transformer branch gets the tap changer set of the state
#          estimation from the IIDM step tables (empty without a changer).

# Conventions settled against the OpenLoadFlow references of the shipped
# example bundles (the numbers are the worst bus deviations measured):
# - two-winding ratio: Sparlectra's ratio is V_from_pu / V_to_pu at no load
#   (the MATPOWER tap), IIDM gives V2 = rho * V1 in kV with rho already
#   carrying rated_u2 / rated_u1, so ratio = vn_to / (rho * vn_from); the
#   two alternatives considered first (rho on the bus nominal voltages, rho
#   as is) were 0.78 pu off on four_substations and could not converge
#   micro_grid_be, and only this form reproduces the case14 taps (0.978).
# - phase shift: IIDM alpha turns V2 against V1, MATPOWER's shift turns the
#   from side against the internal to side: shift = -alpha (+alpha was 5.4
#   degrees off at the four_substations PST).
# - magnetizing admittance: OpenLoadFlow places the whole g, b on pi side 1,
#   behind the ideal transformer on the side-2 base (1.5e-7 pu on
#   four_substations; side 2 gave 3.4e-4, a split 1.7e-4). Since 0.20.0 it
#   is the from arm of the branch (g_from_pu, b_from_pu), no bus shunt.
# - dangling line: g, b at the network terminal, nothing at the boundary
#   (3e-11 pu on the eurostag tie lines; split 9e-4, boundary side 1.8e-3);
#   the from arm of the dangling branch.
# - lines with unequal g1/g2 or b1/b2 keep each value on its own terminal
#   arm (ieee14 branches 7-8 and 7-9, which are lines in the IIDM file and
#   transformers in MATPOWER: the identity with case14 holds through the
#   arms alone).
# - lines across nominal voltages: the physical conductor, which is the
#   ratio branch on the to-side base of pi_branch_pu_between_levels; the
#   geometric base vn1 * vn2 / S of PowSyBl's importers is not a load-flow
#   model (0.93 pu off on ieee14).

# A limit or reactive bound at or beyond this magnitude is "unbounded"
# (pypowsybl writes 1.797693e308 for a missing bound).
const _POWSYBL_UNBOUNDED = 1.0e300

_powsybl_finite(x::Float64) = isfinite(x) && abs(x) < _POWSYBL_UNBOUNDED
_powsybl_optional(x::Float64) = _powsybl_finite(x) ? x : nothing

# The rows of operational_limits by element: `first` names the first row of
# an element, `next` the one after a row (0 at the end). `selected` says
# whether the limit group of a row is in force; a table without that column
# has every row in force.
struct _PowsyblLimits
  first::Dict{String,Int}
  next::Vector{Int}
  type::Vector{String}
  side::Vector{String}
  duration::Vector{Int}
  value::Vector{Float64}
  selected::Vector{Bool}
end

function _PowsyblLimits(ol::NamedTuple)
  n = length(ol.element_id)
  first_row = Dict{String,Int}()
  next = zeros(Int, n)
  # from the last row to the first, so that a chain runs in table order
  for i in n:-1:1
    next[i] = get(first_row, ol.element_id[i], 0)
    first_row[ol.element_id[i]] = i
  end
  return _PowsyblLimits(first_row, next, ol.type, ol.side, ol.acceptable_duration, ol.value, haskey(ol, :selected) ? ol.selected : fill(true, n))
end

struct _PowsyblBuildContext
  net::Net
  tables::PowsyblTables
  opts::PowsyblAdapterOptions
  report::PowsyblImportReport
  idx::Dict{String,Int}                 # bus-breaker id to Sparlectra bus index
  vn::Vector{Float64}                   # nominal voltage by bus index
  component::Vector{Int}                # synchronous component by bus index (-1 when none)
  vl_nominal::Dict{String,Float64}      # voltage level id to nominal voltage
  bus_view_vn::Dict{String,Float64}     # bus-view id to nominal voltage
  limits::_PowsyblLimits
  machine_plans::Vector{NamedTuple}     # remote voltage controls to attach once every prosumer exists
  held::Dict{String,String}             # unit id to refusal reason, mapped as :hold_local in this pass
  refused::Dict{String,String}          # unit id to refusal reason, found in this pass
end

_powsybl_vn(ctx::_PowsyblBuildContext, bus::Int)::Float64 = ctx.vn[bus]

# The index of the bus of an element, or 0 with the skip recorded.
function _powsybl_bus(ctx::_PowsyblBuildContext, kind::String, id::String, bus::String)::Int
  k = get(ctx.idx, bus, 0)
  k == 0 && _powsybl_skip!(ctx.report, kind, id, isempty(bus) ? "no bus" : "bus $(bus) not built")
  return k
end

# The element just built keeps the id of the file as its name.
_powsybl_name_branch!(ctx::_PowsyblBuildContext, id::AbstractString) = (ctx.net.branchVec[end].comp.cName = id; nothing)
_powsybl_name_unit!(ctx::_PowsyblBuildContext, id::AbstractString) = (ctx.net.prosumpsVec[end].comp.cName = id; nothing)

# An auxiliary bus (star point, boundary) at the voltage `vn` in the
# component of bus `at`.
function _powsybl_add_aux_bus!(ctx::_PowsyblBuildContext, name::String, vn::Float64, at::Int)::Int
  addBus!(net = ctx.net, busName = name, vn_kV = vn, isAux = true)
  k = length(ctx.net.nodeVec)
  ctx.idx[name] = k
  push!(ctx.vn, vn)
  push!(ctx.component, ctx.component[at])
  return k
end

# Branch status from the two terminal flags: both closed is in service,
# both open is out of service, one open is a one-sided open branch.
function _powsybl_terminal_status(c1::Bool, c2::Bool)
  status = (c1 || c2) ? 1 : 0
  return (status = status, from_status = c1 ? 1 : 0, to_status = c2 ? 1 : 0)
end

"""
    build_net_from_powsybl(tables::PowsyblTables, opts::PowsyblAdapterOptions; name = "") -> (Net, PowsyblImportReport)

Build a Sparlectra network from PowSyBl tables: buses and links, lines,
two- and three-winding transformers, generators (with the slack per
synchronous component), loads, shunts, static var compensators,
dangling and tie lines, HVDC links. The report says what was built,
what was skipped and why, and which generator carries the reference of
each component. `name` defaults to the manifest's case name.

With `remote_regulation = :remote` a remote voltage control the control
framework refuses is mapped as with `:hold_local`: the net is built again
with that unit held at its own bus, so it is the net the `:hold_local`
import builds for that unit.
"""
function build_net_from_powsybl(tables::PowsyblTables, opts::PowsyblAdapterOptions; name::AbstractString = "")::Tuple{Net,PowsyblImportReport}
  net_name = isempty(name) ? String(get(tables.manifest, "case", "powsybl")) : String(name)
  # unit id => reason the remote control was refused; every pass adds at
  # least one id, so the loop ends after at most one pass per unit
  held = Dict{String,String}()
  while true
    ctx = _build_powsybl_pass(tables, opts, net_name, held)
    isempty(ctx.refused) && return (ctx.net, ctx.report)
    merge!(held, ctx.refused)
  end
end

# One build of the net; the units in `held` are mapped as :hold_local.
function _build_powsybl_pass(tables::PowsyblTables, opts::PowsyblAdapterOptions, net_name::String, held::Dict{String,String})
  net = Net(name = net_name, baseMVA = opts.base_mva)
  report = PowsyblImportReport()
  vl_nominal, bus_view_vn = _powsybl_nominal_voltages(tables.voltage_levels, tables.buses)
  ctx = _PowsyblBuildContext(net, tables, opts, report, Dict{String,Int}(), Float64[], Int[], vl_nominal, bus_view_vn, _PowsyblLimits(tables.operational_limits), NamedTuple[], held, Dict{String,String}())
  # the tables have no concrete type in PowsyblTables: each mapper takes the
  # ones it reads as arguments, so that its loop is compiled for their types
  taps = _powsybl_tap_index(tables)
  _map_powsybl_buses!(ctx, tables.bus_breaker_view_buses, tables.buses, tables.voltage_levels)
  _powsybl_reader_notices!(ctx)
  _map_powsybl_links!(ctx, tables.switches)
  _map_powsybl_lines!(ctx, tables.lines)
  _map_powsybl_two_winding_transformers!(ctx, tables.two_windings_transformers, taps)
  _map_powsybl_three_winding_transformers!(ctx, tables.three_windings_transformers, taps)
  _map_powsybl_generators!(ctx, tables.generators)
  _map_powsybl_batteries!(ctx, tables.batteries)
  _map_powsybl_loads!(ctx, tables.loads)
  _map_powsybl_fictitious_injections!(ctx, tables.bus_breaker_view_buses)
  _map_powsybl_shunts!(ctx, tables.shunt_compensators)
  _map_powsybl_svcs!(ctx, tables.static_var_compensators)
  _map_powsybl_dangling_lines!(ctx, tables.dangling_lines, tables.tie_lines)
  _map_powsybl_hvdc!(ctx)
  # the only refresh of the build: every addProsumer! above defers it, since
  # one refresh per element makes the build quadratic in the network size
  refreshBusTypesFromProsumers!(net)
  _buildQLimits!(net)
  _mark_powsybl_units_on_held_buses!(net)
  _attach_powsybl_machine_controls!(ctx)
  return ctx
end

function _powsybl_nominal_voltages(vl::NamedTuple, bv::NamedTuple)
  vl_nominal = Dict{String,Float64}(vl.id[i] => vl.nominal_v[i] for i in eachindex(vl.id))
  return (vl_nominal, Dict{String,Float64}(bv.id[i] => get(vl_nominal, bv.voltage_level_id[i], NaN) for i in eachindex(bv.id)))
end

# addProsumer! marks a unit with a voltage setpoint whose bus an earlier
# regulating or reference unit already holds (isAPUNode). It reads that from
# the bus type, which is not known while the refresh is deferred, so the
# mark is set here in the order of the units.
function _mark_powsybl_units_on_held_buses!(net::Net)
  held = falses(length(net.nodeVec))
  for ps in net.prosumpsVec
    (Sparlectra.isGenerator(ps) && (Sparlectra.isRegulating(ps) || Sparlectra.isSlack(ps))) || continue
    bus = Sparlectra.getPosumerBusIndex(ps)
    ps.isAPUNode = held[bus]
    held[bus] = true
  end
  return nothing
end

# remote_regulation = :remote: the unit is a PQ injection with an outer-loop
# MachineVoltageControl that drives the regulated bus onto the target, the
# way cgmes_import.machine_control does it. Attached last, once every
# prosumer exists and the bus types are settled. A control the framework
# refuses (target bus not built, voltage-held or already regulated by
# another unit, empty reactive range) goes to ctx.refused with the reason;
# build_net_from_powsybl then builds the net again with the unit on the
# :hold_local mapping (PV at the own bus with the target in pu of the
# regulated bus, target_q is no operating point to keep). Holding a unit
# only adds voltage-held buses, so a refusal of this pass stays a refusal
# in the next one; a held unit can cause a new refusal in a later pass (a
# unit regulating its bus is refused once that bus is voltage-held), and the
# loop in build_net_from_powsybl runs until no new refusal appears.
function _attach_powsybl_machine_controls!(ctx::_PowsyblBuildContext)
  for plan in ctx.machine_plans
    tidx = get(ctx.net.busDict, plan.target_bus, nothing)
    # the refusals of addMachineVoltageControl! a file can produce, checked
    # here so that each one is a notice and a fallback, not an import error
    other = findfirst(c -> c.enabled && c.target_bus == plan.target_bus, machine_controllers(ctx.net))
    reason = if tidx === nothing
      "target bus $(plan.target_bus) not built"
    elseif ctx.net.nodeVec[tidx]._nodeType != PQ
      "target bus $(plan.target_bus) is already voltage-held"
    elseif other !== nothing
      "target bus $(plan.target_bus) is already regulated by $(machine_controllers(ctx.net)[other].name)"
    elseif !(plan.qmin < plan.qmax)
      "empty reactive range [$(plan.qmin), $(plan.qmax)] MVAr"
    else
      nothing
    end
    if reason !== nothing
      ctx.refused[plan.name] = reason
      continue
    end
    # the deadband follows the power-flow tolerance (_powsybl_remote_deadband)
    addMachineVoltageControl!(ctx.net; bus = plan.bus, target_bus = plan.target_bus, target_vm_pu = plan.target_vm_pu, qmin_mvar = plan.qmin, qmax_mvar = plan.qmax, deadband_vm_pu = ctx.opts.remote_deadband_vm_pu, prosumer_index = plan.prosumer_index, name = plan.name)
    _powsybl_notice!(ctx.report, "$(plan.kind) $(plan.name): remote voltage control of bus $(plan.target_bus) at $(round(plan.target_vm_pu; digits = 5)) pu attached (outer loop)")
  end
  return nothing
end

# --- 2.1 buses and links ------------------------------------------------------

function _map_powsybl_buses!(ctx::_PowsyblBuildContext, bb::NamedTuple, bv::NamedTuple, vl::NamedTuple)
  sync = Dict{String,Int}(bv.id[i] => bv.synchronous_component[i] for i in eachindex(bv.id))
  vl_sub = Dict{String,String}(vl.id[i] => vl.substation_id[i] for i in eachindex(vl.id))
  for d in (ctx.net.busDict, ctx.idx, ctx.report.bus_view, ctx.report.bus_substation)
    sizehint!(d, length(bb.id))
  end
  unconnected = 0
  for i in eachindex(bb.id)
    id = bb.id[i]
    vlid = bb.voltage_level_id[i]
    vn = get(ctx.vl_nominal, vlid, NaN)
    if !(vn > 0.0)
      _powsybl_skip!(ctx.report, "bus", id, haskey(ctx.vl_nominal, vlid) ? "voltage level $(vlid) has nominal_v $(vn)" : "voltage level $(vlid) not in voltage_levels")
      continue
    end
    # the IIDM state seeds the start voltages the way SV does on the CGMES path
    vm = (isfinite(bb.v_mag[i]) && bb.v_mag[i] > 0.0) ? bb.v_mag[i] / vn : 1.0
    va = isfinite(bb.v_angle[i]) ? bb.v_angle[i] : 0.0
    addBus!(net = ctx.net, busName = id, vn_kV = vn, vm_pu = vm, va_deg = va)
    busIdx = length(ctx.net.nodeVec)
    # the bus-view id travels in the component id, the external-id channel
    # the SCF export writes, so results join back to the OLF bus table
    ctx.net.nodeVec[busIdx].comp.cID = bb.bus_id[i]
    ctx.idx[id] = busIdx
    ctx.report.bus_view[id] = bb.bus_id[i]
    ctx.report.bus_substation[id] = get(vl_sub, vlid, "")
    comp = get(sync, bb.bus_id[i], bb.synchronous_component[i])
    push!(ctx.vn, vn)
    push!(ctx.component, comp < 0 ? -1 : comp)
    comp < 0 && (unconnected += 1)
  end
  _powsybl_count!(ctx.report, "bus"; read = length(bb.id), built = length(ctx.net.nodeVec))
  unconnected > 0 && _powsybl_notice!(ctx.report, "$(unconnected) bus(es) belong to no synchronous component (built, unconnected)")
  return nothing
end

# What the IIDM reader has to say about the file; a bundle carries none of it.
function _powsybl_reader_notices!(ctx::_PowsyblBuildContext)
  # the reader says when it dropped the file's bus state (solved at
  # other tap positions)
  note = get(ctx.tables.manifest, "state_note", "")
  (note isa AbstractString && !isempty(note)) && _powsybl_notice!(ctx.report, String(note))
  # elements it does not read and parts it simplified
  for note in get(ctx.tables.manifest, "reader_notes", Any[])
    note isa AbstractString && _powsybl_notice!(ctx.report, note)
  end
  # tap changers the IIDM reader put on their middle position (no
  # tapPosition in the file): one notice each, or one for all of them
  items = Tuple{String,Int}[(string(d["id"], isempty(d["side"]) ? "" : "/" * d["side"], "/", d["role"]), Int(d["tap"])) for d in _powsybl_tap_assumed_list(ctx)]
  for line in Sparlectra._tap_step_assumed_lines(items)
    _powsybl_notice!(ctx.report, line)
  end
  return nothing
end

# the tap changers without a tapPosition (manifest key tap_position_assumed
# of the IIDM reader; a bundle written from such tables keeps it), each
# with id, side, role and the middle position
_powsybl_tap_assumed_list(ctx::_PowsyblBuildContext) = get(ctx.tables.manifest, "tap_position_assumed", Any[])

_powsybl_tap_assumed(ctx::_PowsyblBuildContext, id::AbstractString, side::AbstractString, role::Symbol)::Bool = any(d -> d["id"] == id && d["side"] == side && d["role"] == String(role), _powsybl_tap_assumed_list(ctx))

function _map_powsybl_links!(ctx::_PowsyblBuildContext, sw::NamedTuple)
  retained = 0
  contracted = 0
  for i in eachindex(sw.id)
    if !sw.retained[i]
      contracted += 1
      continue
    end
    retained += 1
    id = sw.id[i]
    b1 = sw.bus_breaker_bus1_id[i]
    b2 = sw.bus_breaker_bus2_id[i]
    if b1 == b2
      _powsybl_skip!(ctx.report, "switch", id, "both ends on bus-breaker bus $(b1)")
      continue
    end
    k1 = _powsybl_bus(ctx, "switch", id, b1)
    k1 == 0 && continue
    k2 = _powsybl_bus(ctx, "switch", id, b2)
    k2 == 0 && continue
    _powsybl_vn(ctx, k1) == _powsybl_vn(ctx, k2) || throw(ArgumentError("powsybl import: retained switch $(id) joins bus-breaker buses $(b1) ($(_powsybl_vn(ctx, k1)) kV) and $(b2) ($(_powsybl_vn(ctx, k2)) kV) of different nominal voltage"))
    addLink!(net = ctx.net, fromBus = b1, toBus = b2, status = sw.open[i] ? 0 : 1)
    ctx.net.linkVec[end].cName = id
    _powsybl_count!(ctx.report, "switch"; built = 1)
  end
  _powsybl_count!(ctx.report, "switch"; read = length(sw.id))
  contracted > 0 && _powsybl_notice!(ctx.report, "$(contracted) non-retained switch(es) contracted by PowSyBl")
  return nothing
end

# --- limits -------------------------------------------------------------------

# Permanent current limits become the branch rating in MVA at the nominal
# voltage of the limit's side (the smallest of both sides and of the limit
# groups in force wins); temporary limits are kept as (duration_s, value_A)
# pairs in the report. Limits of a group that is not selected do not apply.
# With `side` only the rows of that side count and the temporary limits are
# kept under `name`: the leg of a three-winding transformer.
function _powsybl_branch_rating(ctx::_PowsyblBuildContext, id::String, vn1::Float64, vn2::Float64; side::String = "", name::String = id)::Union{Nothing,Float64}
  ol = ctx.limits
  i = get(ol.first, id, 0)
  i == 0 && return nothing
  rating = Inf
  others = String[]
  temps = Tuple{Int,Float64}[]
  while i != 0
    if !ol.selected[i] || !(isempty(side) || ol.side[i] == side)
      # not in force, or of another leg
    elseif ol.type[i] != "CURRENT"
      ol.type[i] in others || push!(others, ol.type[i])
    elseif _powsybl_finite(ol.value[i])
      if ol.duration[i] < 0
        rating = min(rating, sqrt(3.0) * (ol.side[i] == "TWO" ? vn2 : vn1) * ol.value[i] / 1000.0)
      else
        push!(temps, (ol.duration[i], ol.value[i]))
      end
    end
    i = ol.next[i]
  end
  isempty(temps) || (ctx.report.temporary_limits[name] = temps)
  for t in sort!(others)
    _powsybl_notice!(ctx.report, "limit type $(t) of $(name) skipped (only CURRENT limits are mapped)")
  end
  return isfinite(rating) ? rating : nothing
end

# --- 2.2 lines ------------------------------------------------------------------

function _map_powsybl_lines!(ctx::_PowsyblBuildContext, ln::NamedTuple)
  built = 0
  for i in eachindex(ln.id)
    id = ln.id[i]
    b1 = _powsybl_bus(ctx, "line", id, ln.bus_breaker_bus1_id[i])
    b1 == 0 && continue
    b2 = _powsybl_bus(ctx, "line", id, ln.bus_breaker_bus2_id[i])
    b2 == 0 && continue
    if b1 == b2
      _powsybl_skip!(ctx.report, "line", id, "both ends on bus $(ln.bus_breaker_bus1_id[i])")
      continue
    end
    vn1 = _powsybl_vn(ctx, b1)
    vn2 = _powsybl_vn(ctx, b2)
    st = _powsybl_terminal_status(ln.connected1[i], ln.connected2[i])
    rating = _powsybl_branch_rating(ctx, id, vn1, vn2)
    # each end's g, b stays on its own terminal arm (0.20.0); a missing
    # value is no admittance
    _powsybl_add_pi_line!(ctx, b1, b2, ln.r[i], ln.x[i], _powsybl_siemens(ln.g1[i]), _powsybl_siemens(ln.b1[i]), _powsybl_siemens(ln.g2[i]), _powsybl_siemens(ln.b2[i]), st, rating)
    _powsybl_name_branch!(ctx, id)
    built += 1
  end
  _powsybl_count!(ctx.report, "line"; read = length(ln.id), built = built)
  return nothing
end

# An admittance value from a table: NaN or infinite means none.
_powsybl_siemens(x::Float64)::Float64 = isfinite(x) ? x : 0.0

# A pi line in ohm and siemens between two buses, with the shunt admittance
# of each end (g1, b1 at bus b1, g2, b2 at bus b2). Across different nominal
# voltages PowSyBl keeps a plain conductor (no ideal transformer), and
# OpenLoadFlow's default line model (linePerUnitMode = IMPEDANCE) is exactly
# that physical line; on Sparlectra's convention the physical line is the
# ratio branch of the CGMES path: impedance on the to-side base with the
# ratio vn_to / vn_from at the from side (I1 = (V1 - V2) / Z in kV and A
# reproduces term by term), each end's admittance on its own terminal arm.
function _powsybl_add_pi_line!(ctx::_PowsyblBuildContext, b1::Int, b2::Int, r::Float64, x::Float64, g1::Float64, b1s::Float64, g2::Float64, b2s::Float64, st, rating::Union{Nothing,Float64})
  pu = pi_branch_pu_between_levels(r = r, x = x, g_from = g1, b_from = b1s, g_to = g2, b_to = b2s, vn_from_kV = _powsybl_vn(ctx, b1), vn_to_kV = _powsybl_vn(ctx, b2), baseMVA = ctx.net.baseMVA)
  if pu.ratio === nothing
    _addPIModelACLine_by_idx!(net = ctx.net, from = b1, to = b2, r_pu = pu.r_pu, x_pu = pu.x_pu, b_pu = pu.b_pu, g_pu = pu.g_pu, status = st.status, ratedS = rating, from_status = st.from_status, to_status = st.to_status, g_from_pu = pu.g_from_pu, b_from_pu = pu.b_from_pu, g_to_pu = pu.g_to_pu, b_to_pu = pu.b_to_pu)
  else
    _addPIModelTrafo_by_idx!(net = ctx.net, from = b1, to = b2, r_pu = pu.r_pu, x_pu = pu.x_pu, b_pu = pu.b_pu, g_pu = pu.g_pu, status = st.status, ratedS = rating, ratio = pu.ratio, shift_deg = 0.0, from_status = st.from_status, to_status = st.to_status, g_from_pu = pu.g_from_pu, b_from_pu = pu.b_from_pu, g_to_pu = pu.g_to_pu, b_to_pu = pu.b_to_pu)
    # a line has no tap changer: the empty set keeps the ratio branch out
    # of the tap estimation (the constructor gives every transformer branch
    # a default ratio grid, which is no changer model)
    br = ctx.net.branchVec[end]
    br.se_tap_changers = SETapChangerSet(ratio_n = br.ratio, shift_n_deg = br.angle, changers = SETapChanger[], origin = :powsybl)
  end
  return nothing
end

# --- 2.3 two-winding transformers ------------------------------------------------

# Sparlectra's ratio (the MATPOWER tap, V_from_pu / V_to_pu at no load)
# from the IIDM ratio rho at side 1 (V2 = rho * V1 in kV).
_powsybl_2wt_ratio(rho::Float64, vn_from::Float64, vn_to::Float64)::Float64 = vn_to / (rho * vn_from)

function _map_powsybl_two_winding_transformers!(ctx::_PowsyblBuildContext, tw::NamedTuple, taps)
  built = 0
  for i in eachindex(tw.id)
    id = tw.id[i]
    b1 = _powsybl_bus(ctx, "2wt", id, tw.bus_breaker_bus1_id[i])
    b1 == 0 && continue
    b2 = _powsybl_bus(ctx, "2wt", id, tw.bus_breaker_bus2_id[i])
    b2 == 0 && continue
    if b1 == b2
      _powsybl_skip!(ctx.report, "2wt", id, "both ends on bus $(tw.bus_breaker_bus1_id[i])")
      continue
    end
    vn1 = _powsybl_vn(ctx, b1)
    vn2 = _powsybl_vn(ctx, b2)
    # the series impedance and the magnetizing admittance are given at side
    # 2 (the to side): pu on the to-side base. OpenLoadFlow puts the whole
    # magnetizing admittance on pi side 1, behind the ideal transformer: that
    # is the from arm of the branch, stamped through ratio^2, the to arm zero
    g_sh = _powsybl_siemens(tw.g_at_current_tap[i])
    b_sh = _powsybl_siemens(tw.b_at_current_tap[i])
    r_pu, x_pu, b_pu, g_pu = toPU_RXBG(r = tw.r_at_current_tap[i], x = tw.x_at_current_tap[i], g = g_sh, b = b_sh, v_kv = vn2, baseMVA = ctx.net.baseMVA)
    ratio = _powsybl_2wt_ratio(tw.rho[i], vn1, vn2)
    shift = -(isfinite(tw.alpha[i]) ? tw.alpha[i] : 0.0)
    st = _powsybl_terminal_status(tw.connected1[i], tw.connected2[i])
    rating = _powsybl_branch_rating(ctx, id, vn1, vn2)
    rated_s = _powsybl_optional(tw.rated_s[i])
    _addPIModelTrafo_by_idx!(net = ctx.net, from = b1, to = b2, r_pu = r_pu, x_pu = x_pu, b_pu = b_pu, g_pu = g_pu, status = st.status, ratedU = tw.rated_u1[i], ratedS = rating === nothing ? rated_s : rating, ratio = ratio, shift_deg = shift, from_status = st.from_status, to_status = st.to_status, g_from_pu = g_pu, b_from_pu = b_pu, g_to_pu = 0.0, b_to_pu = 0.0)
    _powsybl_name_branch!(ctx, id)
    # tap changers of the tap estimation on the ratio at rho 1 of both changers
    _attach_powsybl_se_tap_changers!(ctx, taps, ctx.net.branchVec[end], id, "", _powsybl_2wt_ratio(tw.rated_u2[i] / tw.rated_u1[i], vn1, vn2), "")
    built += 1
  end
  _powsybl_count!(ctx.report, "2wt"; read = length(tw.id), built = built)
  return nothing
end

# --- 2.4 three-winding transformers ----------------------------------------------

function _map_powsybl_three_winding_transformers!(ctx::_PowsyblBuildContext, t3::NamedTuple, taps)
  _powsybl_count!(ctx.report, "3wt"; read = length(t3.id))
  for i in eachindex(t3.id)
    id = t3.id[i]
    legs = [(k = k, bus = t3[Symbol("bus_breaker_bus$(k)_id")][i], connected = t3[Symbol("connected$(k)")][i]) for k in 1:3]
    missing = [l.bus for l in legs if !haskey(ctx.idx, l.bus)]
    if !isempty(missing)
      _powsybl_skip!(ctx.report, "3wt", id, "bus $(first(missing)) not built")
      continue
    end
    vn_star = t3.rated_u0[i]
    if !(vn_star > 0.0)
      _powsybl_skip!(ctx.report, "3wt", id, "rated_u0 $(vn_star) is not a voltage")
      continue
    end
    star = _powsybl_add_aux_bus!(ctx, id * "_star", vn_star, ctx.idx[legs[1].bus])
    for l in legs
      k = l.k
      vn_k = _powsybl_vn(ctx, ctx.idx[l.bus])
      # every leg is a two-winding transformer from its bus to the star
      # point: impedance at the star side (rated_u0), ratio at the bus side
      rho = t3[Symbol("rho$(k)")][i]
      ratio = _powsybl_2wt_ratio(rho, vn_k, vn_star)
      # the leg's magnetizing admittance sits on the bus side of the leg's
      # pi behind the ideal transformer, like the two-winding case: the from
      # arm on the star-side base, the star arm zero
      g_sh = _powsybl_siemens(t3[Symbol("g$(k)_at_current_tap")][i])
      b_sh = _powsybl_siemens(t3[Symbol("b$(k)_at_current_tap")][i])
      r_pu, x_pu, b_pu, g_pu = toPU_RXBG(r = t3[Symbol("r$(k)_at_current_tap")][i], x = t3[Symbol("x$(k)_at_current_tap")][i], g = g_sh, b = b_sh, v_kv = vn_star, baseMVA = ctx.net.baseMVA)
      alpha = t3[Symbol("alpha$(k)")][i]
      shift = -(isfinite(alpha) ? alpha : 0.0)
      # a disconnected leg is open at its own terminal, the network side
      st = _powsybl_terminal_status(l.connected, true)
      rating = _powsybl_branch_rating(ctx, id, vn_k, vn_k; side = _IIDM_SIDES[k], name = "$(id)_leg$(k)")
      _addPIModelTrafo_by_idx!(net = ctx.net, from = ctx.idx[l.bus], to = star, r_pu = r_pu, x_pu = x_pu, b_pu = b_pu, g_pu = g_pu, status = st.status, ratedU = t3[Symbol("rated_u$(k)")][i], ratedS = something(rating, Some(_powsybl_optional(t3[Symbol("rated_s$(k)")][i]))), ratio = ratio, shift_deg = shift, from_status = st.from_status, to_status = st.to_status, g_from_pu = g_pu, b_from_pu = b_pu, g_to_pu = 0.0, b_to_pu = 0.0)
      _powsybl_name_branch!(ctx, "$(id)_leg$(k)")
      # the leg's tap changers (changer side ONE, TWO, THREE of leg k)
      _attach_powsybl_se_tap_changers!(ctx, taps, ctx.net.branchVec[end], id, _IIDM_SIDES[k], _powsybl_2wt_ratio(vn_star / t3[Symbol("rated_u$(k)")][i], vn_k, vn_star), string(k))
    end
    _powsybl_count!(ctx.report, "3wt"; built = 1)
  end
  return nothing
end

# --- tap changer sets of the tap estimation ------------------------------------
#
# The import stores on every transformer branch the tap changers the state
# estimation releases (`se_tap_changers`, a Sparlectra.SETapChangerSet with
# origin :powsybl). Each IIDM ratio or phase tap changer becomes a table
# changer (kind :tabular) over its step rows. The mapping divides the branch
# ratio by rho and subtracts alpha (_powsybl_2wt_ratio, shift = -alpha), so
# every changer sits on side :to. Power flow, controllers and export do not
# read the set; the branch keeps the ratio, shift and impedance of the
# current step.

# rows of a tap changer table (changers or steps) by (transformer id, side);
# the side is "" for a two-winding transformer, ONE, TWO or THREE for a leg
function _powsybl_tap_rows(t)::Dict{Tuple{String,String},Vector{Int}}
  d = Dict{Tuple{String,String},Vector{Int}}()
  for i in eachindex(t.id)
    push!(get!(d, (t.id[i], t.side[i]), Int[]), i)
  end
  return d
end

# The four row indexes of the tap changer tables, built once per mapper.
function _powsybl_tap_index(tables::PowsyblTables)
  return (ratio = _powsybl_tap_rows(tables.ratio_tap_changers), ratio_steps = _powsybl_tap_rows(tables.ratio_tap_changer_steps), phase = _powsybl_tap_rows(tables.phase_tap_changers), phase_steps = _powsybl_tap_rows(tables.phase_tap_changer_steps))
end

# The table changer of one IIDM tap changer row `i` (role :ratio from
# ratio_tap_changers, :phase from phase_tap_changers) with its step rows
# `rows`, or the reason why the estimation cannot use it. Points: position,
# rho, alpha (0 for a ratio changer) and the step corrections as factors
# 1 + p/100. IIDM has no neutral step: the neutral is the position whose
# (rho, alpha in rad) lies nearest to (1, 0), the lowest on a tie.
function _powsybl_se_tap_changer(ctx::_PowsyblBuildContext, tc::NamedTuple, st::NamedTuple, role::Symbol, i::Int, rows::Vector{Int}, name::String)::Union{SETapChanger,String}
  isempty(rows) && return "it has no step rows"
  pts = SETapPoint[]
  for j in rows
    rho = st.rho[j]
    alpha = role === :ratio ? 0.0 : st.alpha[j]
    vals = (st.r[j], st.x[j], st.g[j], st.b[j])
    (isfinite(rho) && rho > 0.0 && isfinite(alpha) && all(isfinite, vals)) || return "step $(st.position[j]) has no finite positive rho or no finite alpha, r, x, g, b"
    push!(pts, SETapPoint(step = st.position[j], ratio = rho, angle_deg = alpha, r = 1.0 + vals[1] / 100.0, x = 1.0 + vals[2] / 100.0, g = 1.0 + vals[3] / 100.0, b = 1.0 + vals[4] / 100.0))
  end
  sort!(pts; by = p -> p.step)
  all(k -> pts[k].step < pts[k + 1].step, 1:length(pts) - 1) || return "two step rows share a position"
  tap = tc.tap[i]
  any(p -> p.step == tap, pts) || return "its tap position $(tap) has no step row"
  neutral = pts[1].step
  dist = Inf
  for p in pts
    d = hypot(p.ratio - 1.0, deg2rad(p.angle_deg))
    d < dist && (dist = d; neutral = p.step)
  end
  lo, hi = minmax(tc.low_tap[i], tc.high_tap[i])
  imp = any(p -> (p.r, p.x, p.g, p.b) != (1.0, 1.0, 1.0, 1.0), pts) ? :table : :none
  return SETapChanger(name = name, mrid = tc.id[i], kind = :tabular, role = role, side = :to, neutral = neutral, low = lo, high = hi, step = tap, table = pts, impedance = imp, step_assumed = _powsybl_tap_assumed(ctx, tc.id[i], tc.side[i], role))
end

# Store the tap changer set of transformer branch `br` with the IIDM id
# `id` and changer side `side` ("" for a two-winding transformer, the leg
# side of a three-winding one): the ratio changer, then the phase changer,
# on `ratio_n`, the branch ratio with both at rho 1 (rated voltages only).
# `suffix` is the leg number in the changer names (ratioTapChanger2). A
# changer the estimation cannot use is left out with a notice; the import
# applied it, so the part of the branch ratio and shift the stored changers
# do not explain stays fixed in ratio_n and shift_n_deg, and the set still
# gives the branch at the import steps. A transformer without changers gets
# an empty set and is never released.
function _attach_powsybl_se_tap_changers!(ctx::_PowsyblBuildContext, index, br, id::AbstractString, side::AbstractString, ratio_n::Float64, suffix::AbstractString)
  key = (String(id), String(side))
  chs = SETapChanger[]
  left_out = false
  for (role, changers, steps, elem) in ((:ratio, index.ratio, index.ratio_steps, "ratioTapChanger"), (:phase, index.phase, index.phase_steps, "phaseTapChanger"))
    for i in get(changers, key, Int[])
      name = elem * suffix
      ch = role === :ratio ? _powsybl_se_tap_changer(ctx, ctx.tables.ratio_tap_changers, ctx.tables.ratio_tap_changer_steps, role, i, get(steps, key, Int[]), name) : _powsybl_se_tap_changer(ctx, ctx.tables.phase_tap_changers, ctx.tables.phase_tap_changer_steps, role, i, get(steps, key, Int[]), name)
      if ch isa SETapChanger
        push!(chs, ch)
      else
        left_out = true
        _powsybl_notice!(ctx.report, "tap changer $(id)/$(name) is not estimable, $(ch): it stays fixed at its import step")
      end
    end
  end
  if isempty(chs)
    br.se_tap_changers = SETapChangerSet(ratio_n = br.ratio, shift_n_deg = br.angle, changers = SETapChanger[], origin = :powsybl)
    return nothing
  end
  shift_n = 0.0
  if left_out
    set = SETapChangerSet(ratio_n = ratio_n, changers = chs, origin = :powsybl)
    R, Phi = tap_set_ratio_shift(set, Float64[ch.step - ch.neutral for ch in chs])
    ratio_n *= br.tap_ratio / R
    shift_n = br.phase_shift_deg - Phi
  end
  br.se_tap_changers = SETapChangerSet(ratio_n = ratio_n, shift_n_deg = shift_n, changers = chs, origin = :powsybl)
  return nothing
end

# --- 2.5 generators and the slack -------------------------------------------------

# Reactive limits of a unit: the plain bounds for MIN_MAX, the bounds at the
# active setpoint for CURVE; an unbounded or NaN value is no limit.
function _powsybl_q_limits(kind::AbstractString, min_q::Float64, max_q::Float64, min_q_at::Float64, max_q_at::Float64)
  lo, hi = kind == "CURVE" ? (min_q_at, max_q_at) : (min_q, max_q)
  return (_powsybl_optional(lo), _powsybl_optional(hi))
end

function _powsybl_choose_slacks(ctx::_PowsyblBuildContext, g::NamedTuple)::Dict{Int,Int}
  # candidates per component: regulating, connected, on a built bus. A unit
  # whose setpoint applies to its own bus ranks before a unit that regulates
  # a remote bus: the slack bus keeps the voltage it starts with, so a
  # remotely regulating slack would leave its own bus wherever the file's
  # state put it (micro_grid_be: 0.03 pu off OpenLoadFlow from the CGMES
  # state, which belongs to other tap positions). Within a rank the largest
  # max_p wins. A slack bus named in the file goes before, slack_ids first.
  best = Dict{Int,Int}()
  local_reg = Dict{Int,Bool}()
  rank = Dict{Int,Any}()
  # the size of a unit as the network ranks it: the rated power where the
  # file states one, else the maximum active power
  size_of = i -> (haskey(g, :rated_s) && _powsybl_finite(g.rated_s[i]) && g.rated_s[i] > 0.0) ? g.rated_s[i] : g.max_p[i]
  is_local = i -> isempty(g.regulated_bus_id[i]) || g.regulated_bus_id[i] == ctx.net.nodeVec[ctx.idx[g.bus_breaker_bus_id[i]]].comp.cID
  # the ranking every reference choice uses (reference_candidate_rank)
  rank_of = i -> reference_candidate_rank(external = false, regulates_locally = is_local(i), size = size_of(i))
  order = sortperm(collect(g.id))
  for i in order
    (g.connected[i] && g.voltage_regulator_on[i] && g.target_v[i] > 0.0) || continue
    bus = g.bus_breaker_bus_id[i]
    k = get(ctx.idx, bus, 0)
    k == 0 && continue
    comp = ctx.component[k]
    comp < 0 && continue
    current = get(best, comp, 0)
    candidate = rank_of(i)
    if current == 0 || candidate > rank[comp]
      best[comp] = i
      local_reg[comp] = is_local(i)
      rank[comp] = candidate
    end
  end
  reasons = Dict{Int,String}(comp => (local_reg[comp] ? "largest unit among locally regulating units" : "largest unit among regulating units (all regulate a remote bus)") for comp in keys(best))
  _powsybl_file_slacks!(best, reasons, ctx, g, rank_of)
  for want in ctx.opts.slack_ids
    j = findfirst(==(want), g.id)
    if j === nothing
      _powsybl_notice!(ctx.report, "slack override $(want) is not a generator id")
      continue
    end
    bus = g.bus_breaker_bus_id[j]
    if !(g.connected[j] && haskey(ctx.idx, bus))
      _powsybl_notice!(ctx.report, "slack override $(want) is disconnected or on a bus that was not built")
      continue
    end
    comp = ctx.component[ctx.idx[bus]]
    best[comp] = j
    reasons[comp] = "override"
  end
  if !ctx.opts.multi_slack && length(best) > 1
    keep = minimum(keys(best))
    for comp in sort!(collect(keys(best)))
      comp == keep && continue
      _powsybl_notice!(ctx.report, "multi_slack is off: component $(comp) keeps no slack (reference stays in component $(keep))")
      delete!(best, comp)
    end
  end
  for comp in sort!(collect(keys(best)))
    i = best[comp]
    push!(ctx.report.slack, (component = comp, generator = g.id[i], bus = g.bus_breaker_bus_id[i], reason = reasons[comp]))
  end
  # components with buses but no candidate
  comps = Set{Int}(c for c in ctx.component if c >= 0)
  for comp in sort!(collect(setdiff(comps, keys(best))))
    ctx.opts.multi_slack || continue
    vsc = ctx.tables.vsc_converter_stations
    has_vsc = any(k -> vsc.voltage_regulator_on[k] && haskey(ctx.idx, vsc.bus_breaker_bus_id[k]) && ctx.component[ctx.idx[vsc.bus_breaker_bus_id[k]]] == comp, eachindex(vsc.id))
    push!(ctx.report.slack, (component = comp, generator = "", bus = "", reason = has_vsc ? "no regulating generator, a VSC station regulates the voltage" : "no slack candidate"))
  end
  return best
end

# The slack buses the file names (manifest key slack_buses). Such a bus takes
# the reference of its component when a unit holds its voltage: the best one
# by `rank_of` among those at the bus.
function _powsybl_file_slacks!(best::Dict{Int,Int}, reasons::Dict{Int,String}, ctx::_PowsyblBuildContext, g::NamedTuple, rank_of)
  bus_view(k) = ctx.net.nodeVec[k].comp.cID
  named = Set{Int}()
  for bus in get(ctx.tables.manifest, "slack_buses", String[])
    k = get(ctx.idx, String(bus), 0)
    (k == 0 || ctx.component[k] < 0) && continue
    comp = ctx.component[k]
    if comp in named
      _powsybl_notice!(ctx.report, "slack bus $(bus) of the file not used: component $(comp) has another one")
      continue
    end
    found = 0
    for i in eachindex(g.id)
      j = get(ctx.idx, g.bus_breaker_bus_id[i], 0)
      (j != 0 && bus_view(j) == bus_view(k) && g.connected[i] && g.voltage_regulator_on[i] && g.target_v[i] > 0.0) || continue
      (found == 0 || rank_of(i) > rank_of(found)) && (found = i)
    end
    if found == 0
      _powsybl_notice!(ctx.report, "slack bus $(bus) of the file not used: no unit holds its voltage")
      continue
    end
    push!(named, comp)
    best[comp] = found
    reasons[comp] = "slack bus of the file"
  end
  return nothing
end

function _map_powsybl_generators!(ctx::_PowsyblBuildContext, g::NamedTuple)
  slack_rows = Set{Int}(values(_powsybl_choose_slacks(ctx, g)))
  sc = _powsybl_sc_columns(g)
  sizehint!(ctx.net.prosumpsVec, length(g.id))
  for (i, bus) in _map_powsybl_units!(ctx, "generator", g, slack_rows)
    _powsybl_sc_machine!(ctx, sc, i, g.bus_breaker_bus_id[i], _powsybl_vn(ctx, bus))
  end
  return nothing
end

# A battery is an injection at its set point, or holds the voltage of its bus
# where it regulates; it does not carry the reference. A bundle without the
# regulation columns has batteries at their set point.
function _map_powsybl_batteries!(ctx::_PowsyblBuildContext, b::NamedTuple)
  n = length(b.id)
  n == 0 && return nothing
  text(name) = haskey(b, name) ? b[name] : fill("", n)
  units = merge(b, (target_v = haskey(b, :target_v) ? b.target_v : fill(NaN, n), voltage_regulator_on = haskey(b, :voltage_regulator_on) ? b.voltage_regulator_on : fill(false, n), regulated_bus_id = haskey(b, :regulated_bus_id) ? b.regulated_bus_id : b.bus_id, regulated_bus_breaker_bus_id = text(:regulated_bus_breaker_bus_id)))
  _map_powsybl_units!(ctx, "battery", units, Set{Int}())
  return nothing
end

# The voltage a regulating unit (generator, battery, static var compensator or
# VSC station) holds at its own bus `k`, in pu, or nothing when it is mapped
# with its reactive set point: with remote_regulation = :pq or :remote (the
# control is planned here for the prosumer built next), and when the
# regulated terminal has no bus. `target_v` is in kV at the regulated bus,
# which may lie in another voltage level.
function _powsybl_voltage_setpoint!(ctx::_PowsyblBuildContext, kind::String, id::String, k::Int, bus::String, target_v::Float64, regulated::String, regulated_bus::String, q_lo::Union{Nothing,Float64}, q_hi::Union{Nothing,Float64})::Union{Nothing,Float64}
  vn = _powsybl_vn(ctx, k)
  own_view = ctx.net.nodeVec[k].comp.cID
  regulated == own_view && return target_v / vn
  if isempty(regulated)
    _powsybl_notice!(ctx.report, "$(kind) $(id) regulates a terminal without a bus: mapped as PQ with target_q")
    return nothing
  end
  if ctx.opts.remote_regulation === :pq
    _powsybl_notice!(ctx.report, "$(kind) $(id) regulates bus $(regulated) (own bus $(own_view)): mapped as PQ with target_q")
    return nothing
  end
  vn_reg = get(ctx.bus_view_vn, regulated, vn)
  vn_reg > 0.0 || (vn_reg = vn)
  vset = target_v / vn_reg
  held_reason = get(ctx.held, id, nothing)
  if ctx.opts.remote_regulation === :remote && held_reason === nothing
    qwide = 10.0 * ctx.net.baseMVA
    push!(ctx.machine_plans, (kind = kind, name = id, bus = bus, target_bus = regulated_bus, target_vm_pu = vset, qmin = something(q_lo, -qwide), qmax = something(q_hi, qwide), prosumer_index = length(ctx.net.prosumpsVec) + 1))
    return nothing
  end
  if held_reason !== nothing
    # a remote control the framework refused in an earlier pass
    _powsybl_notice!(ctx.report, "$(kind) $(id): remote voltage control not attached ($(held_reason)); setpoint $(round(vset; digits = 5)) pu held at the own bus")
  else
    _powsybl_notice!(ctx.report, "$(kind) $(id) regulates bus $(regulated) (own bus $(own_view)): setpoint $(round(vset; digits = 5)) pu held at the own bus")
  end
  return vset
end

# The units of a table (generators or batteries) as injections with their
# limits and voltage regulation. Returns row and bus index of the ones built.
function _map_powsybl_units!(ctx::_PowsyblBuildContext, kind::String, g::NamedTuple, slack_rows::Set{Int})::Vector{Tuple{Int,Int}}
  done = Tuple{Int,Int}[]
  sizehint!(done, length(g.id))
  for i in eachindex(g.id)
    id = g.id[i]
    if !g.connected[i]
      _powsybl_skip!(ctx.report, kind, id, "disconnected")
      continue
    end
    k = _powsybl_bus(ctx, kind, id, g.bus_breaker_bus_id[i])
    k == 0 && continue
    bus = g.bus_breaker_bus_id[i]
    vn = _powsybl_vn(ctx, k)
    q_lo, q_hi = _powsybl_q_limits(g.reactive_limits_kind[i], g.min_q[i], g.max_q[i], g.min_q_at_target_p[i], g.max_q_at_target_p[i])
    (q_lo === nothing && q_hi === nothing) && _powsybl_notice!(ctx.report, "$(kind) $(id) carries no reactive limits")
    p = isfinite(g.target_p[i]) ? g.target_p[i] : 0.0
    q = isfinite(g.target_q[i]) ? g.target_q[i] : 0.0
    vset = nothing
    if g.voltage_regulator_on[i] && g.target_v[i] > 0.0
      vset = _powsybl_voltage_setpoint!(ctx, kind, id, k, bus, g.target_v[i], g.regulated_bus_id[i], g.regulated_bus_breaker_bus_id[i], q_lo, q_hi)
    end
    addProsumer!(
      net = ctx.net,
      busName = bus,
      type = "GENERATOR",
      p = p,
      q = vset === nothing ? q : nothing,
      pMin = _powsybl_optional(g.min_p[i]),
      pMax = _powsybl_optional(g.max_p[i]),
      qMin = q_lo,
      qMax = q_hi,
      referencePri = i in slack_rows ? bus : nothing,
      vm_pu = vset,
      defer_bus_type_refresh = true,
      # OpenLoadFlow's default balance (distributed slack proportional to
      # max_p over the generators with a nonzero target; measured on ieee57:
      # four equal shares of 85.5 MW, none for the three units at target_p
      # 0): carried as the participation factor, so
      # power_flow.distributed_slack.p_mode = imported reproduces it
      participationFactor = (p != 0.0 && _powsybl_finite(g.max_p[i]) && g.max_p[i] > 0.0) ? g.max_p[i] : 0.0,
    )
    _powsybl_name_unit!(ctx, id)
    push!(done, (i, k))
  end
  _powsybl_count!(ctx.report, kind; read = length(g.id), built = length(done))
  return done
end

# The generator columns the short-circuit record reads. All of them are
# optional: a bundle written without one gets an empty column.
function _powsybl_sc_columns(g::NamedTuple)
  n = length(g.id)
  number(name) = haskey(g, name) ? g[name] : fill(NaN, n)
  text(name) = haskey(g, name) ? g[name] : fill("", n)
  return (id = g.id, name = text(:name), max_p = g.max_p, rated_s = number(:rated_s), direct_subtrans_x = number(:direct_subtrans_x), direct_trans_x = number(:direct_trans_x), step_up_transformer_x = number(:step_up_transformer_x), energy_source = haskey(g, :energy_source) ? uppercase.(g.energy_source) : fill("", n))
end

# The short-circuit record of a generator, in the shape runShortCircuit!
# reads for synchronous machines. IIDM states the reactances in ohm at the
# generator's voltage level (extension generatorShortCircuit); the engine
# takes x''d in pu on the machine base, so the value is converted with the
# rated power where the file gives one and with the network base otherwise
# (the engine then substitutes the same base for the missing rating and
# flags it, the ohmic value is the same either way). A step-up transformer
# reactance of the extension lies in series and is added. A generator
# without the extension carries no reactance: the engine substitutes its
# documented default and flags every row that depends on it.
function _powsybl_sc_machine!(ctx::_PowsyblBuildContext, g::NamedTuple, i::Int, bus::String, vn::Float64)
  rated = (_powsybl_finite(g.rated_s[i]) && g.rated_s[i] > 0.0) ? g.rated_s[i] : nothing
  base = something(rated, ctx.net.baseMVA)
  to_pu = x_ohm -> (_powsybl_finite(x_ohm) && x_ohm > 0.0 && vn > 0.0) ? x_ohm * base / vn^2 : nothing
  xdpp_ohm = g.direct_subtrans_x[i]
  step_up = g.step_up_transformer_x[i]
  (_powsybl_finite(xdpp_ohm) && xdpp_ohm > 0.0 && _powsybl_finite(step_up) && step_up > 0.0) && (xdpp_ohm += step_up)
  # a wind or solar generator is a converter unit: the engine takes it as a
  # current source, as a CGMES machine on a WindGeneratingUnit or
  # SolarGeneratingUnit (the classes pypowsybl maps energySource WIND and
  # SOLAR from), rated current from ratedS, else from maxP
  source = g.energy_source[i]
  converter_unit = source == "WIND" ? "WindGeneratingUnit" : source == "SOLAR" ? "SolarGeneratingUnit" : nothing
  push!(ctx.net.sc_sources.synchronous_machines, (
    mrid = g.id[i],
    name = isempty(g.name[i]) ? g.id[i] : g.name[i],
    bus = bus,
    satDirectSubtransX_pu = to_pu(xdpp_ohm),
    satDirectTransX_pu = to_pu(g.direct_trans_x[i]),
    r0_pu = nothing,
    x0_pu = nothing,
    r2_pu = nothing,
    x2_pu = nothing,
    earthing = nothing,
    ratedS_MVA = rated,
    ratedU_kV = vn > 0.0 ? vn : nothing,
    # the size a default reactance refers to when the file states no rated
    # power
    pmax_MW = (_powsybl_finite(g.max_p[i]) && g.max_p[i] > 0.0) ? g.max_p[i] : nothing,
    converter_unit = converter_unit,
  ))
  return nothing
end

# --- 2.6 loads, shunts, static var compensators --------------------------------------

function _map_powsybl_loads!(ctx::_PowsyblBuildContext, ld::NamedTuple)
  built = 0
  types = Dict{String,Int}()
  for i in eachindex(ld.id)
    id = ld.id[i]
    if !ld.connected[i]
      _powsybl_skip!(ctx.report, "load", id, "disconnected")
      continue
    end
    _powsybl_bus(ctx, "load", id, ld.bus_breaker_bus_id[i]) == 0 && continue
    types[ld.type[i]] = get(types, ld.type[i], 0) + 1
    addProsumer!(net = ctx.net, defer_bus_type_refresh = true, busName = ld.bus_breaker_bus_id[i], type = "ENERGYCONSUMER", p = isfinite(ld.p0[i]) ? ld.p0[i] : 0.0, q = isfinite(ld.q0[i]) ? ld.q0[i] : 0.0)
    _powsybl_name_unit!(ctx, id)
    built += 1
  end
  _powsybl_count!(ctx.report, "load"; read = length(ld.id), built = built)
  isempty(types) || _powsybl_notice!(ctx.report, "load types: " * join(("$(k) $(v)" for (k, v) in sort!(collect(types))), ", "))
  return nothing
end

# The fictitious injections of a bus (load convention) are a load.
function _map_powsybl_fictitious_injections!(ctx::_PowsyblBuildContext, bb::NamedTuple)
  (haskey(bb, :fictitious_p0) && haskey(bb, :fictitious_q0)) || return nothing
  count = 0
  for i in eachindex(bb.id)
    p = isfinite(bb.fictitious_p0[i]) ? bb.fictitious_p0[i] : 0.0
    q = isfinite(bb.fictitious_q0[i]) ? bb.fictitious_q0[i] : 0.0
    ((p != 0.0 || q != 0.0) && haskey(ctx.idx, bb.id[i])) || continue
    addProsumer!(net = ctx.net, defer_bus_type_refresh = true, busName = bb.id[i], type = "ENERGYCONSUMER", p = p, q = q)
    count += 1
  end
  count > 0 && _powsybl_notice!(ctx.report, "fictitious injections of $(count) bus(es) mapped as loads")
  return nothing
end

function _map_powsybl_shunts!(ctx::_PowsyblBuildContext, sh::NamedTuple)
  built = 0
  for i in eachindex(sh.id)
    id = sh.id[i]
    if !sh.connected[i]
      _powsybl_skip!(ctx.report, "shunt", id, "disconnected")
      continue
    end
    k = _powsybl_bus(ctx, "shunt", id, sh.bus_breaker_bus_id[i])
    k == 0 && continue
    vn = _powsybl_vn(ctx, k)
    g = isfinite(sh.g[i]) ? sh.g[i] : 0.0
    b = isfinite(sh.b[i]) ? sh.b[i] : 0.0
    sh.model_type[i] == "LINEAR" || _powsybl_notice!(ctx.report, "shunt $(id) has model $(sh.model_type[i]): g and b taken as delivered")
    # siemens at the bus nominal voltage: MW and MVar at 1 pu
    addShuntMatpower!(net = ctx.net, busName = sh.bus_breaker_bus_id[i], Gs = g * vn^2, Bs = b * vn^2)
    ctx.net.shuntVec[end].comp.cName = id
    built += 1
  end
  _powsybl_count!(ctx.report, "shunt"; read = length(sh.id), built = built)
  return nothing
end

function _map_powsybl_svcs!(ctx::_PowsyblBuildContext, sv::NamedTuple)
  _powsybl_count!(ctx.report, "svc"; read = length(sv.id))
  qwide = 10.0 * ctx.net.baseMVA
  regulated = haskey(sv, :regulated_bus_id) ? sv.regulated_bus_id : sv.bus_id
  regulated_bus = haskey(sv, :regulated_bus_breaker_bus_id) ? sv.regulated_bus_breaker_bus_id : fill("", length(sv.id))
  for i in eachindex(sv.id)
    id = sv.id[i]
    if !sv.connected[i]
      _powsybl_skip!(ctx.report, "svc", id, "disconnected")
      continue
    end
    k = _powsybl_bus(ctx, "svc", id, sv.bus_breaker_bus_id[i])
    k == 0 && continue
    vn = _powsybl_vn(ctx, k)
    # Q = b * U^2 with b in siemens and U the nominal voltage in kV
    q_lo = isfinite(sv.b_min[i]) ? sv.b_min[i] * vn^2 : -qwide
    q_hi = isfinite(sv.b_max[i]) ? sv.b_max[i] * vn^2 : qwide
    if max(abs(q_lo), abs(q_hi)) > qwide
      _powsybl_notice!(ctx.report, "svc $(id): Q range $(round(q_lo; digits = 1))..$(round(q_hi; digits = 1)) MVar from b_min/b_max clamped to ±$(qwide)")
      q_lo = max(q_lo, -qwide)
      q_hi = min(q_hi, qwide)
    end
    vset = nothing
    if sv.regulation_mode[i] == "VOLTAGE" && sv.regulating[i] && sv.target_v[i] > 0.0
      vset = _powsybl_voltage_setpoint!(ctx, "svc", id, k, sv.bus_breaker_bus_id[i], sv.target_v[i], regulated[i], regulated_bus[i], q_lo, q_hi)
    end
    addProsumer!(net = ctx.net, defer_bus_type_refresh = true, busName = sv.bus_breaker_bus_id[i], type = "STATICVARCOMPENSATOR", p = 0.0, q = vset === nothing ? (isfinite(sv.target_q[i]) ? sv.target_q[i] : 0.0) : nothing, qMin = q_lo, qMax = q_hi, vm_pu = vset)
    _powsybl_name_unit!(ctx, id)
    _powsybl_count!(ctx.report, "svc"; built = 1)
  end
  return nothing
end

# --- 2.7 dangling lines and tie lines --------------------------------------------------

# A dangling line as a branch from its bus to an auxiliary bus; PowSyBl's
# model keeps the whole shunt admittance at the network terminal, which is
# the from arm of the branch (the boundary arm is zero).
function _powsybl_add_dangling_branch!(ctx::_PowsyblBuildContext, id::AbstractString, bus::Int, aux::Int, r::Float64, x::Float64, g::Float64, b::Float64, connected::Bool, rating)
  st = _powsybl_terminal_status(connected, true)
  _powsybl_add_pi_line!(ctx, bus, aux, r, x, _powsybl_siemens(g), _powsybl_siemens(b), 0.0, 0.0, st, rating)
  _powsybl_name_branch!(ctx, id)
  return nothing
end

function _map_powsybl_dangling_lines!(ctx::_PowsyblBuildContext, dl::NamedTuple, tl::NamedTuple)
  _powsybl_count!(ctx.report, "dangling_line"; read = length(dl.id))
  _powsybl_count!(ctx.report, "tie_line"; read = length(tl.id))
  row = Dict{String,Int}(dl.id[i] => i for i in eachindex(dl.id))
  # tie lines: the two paired dangling lines in series through the X-node
  for i in eachindex(tl.id)
    id = tl.id[i]
    k1 = get(row, tl.dangling_line1_id[i], nothing)
    k2 = get(row, tl.dangling_line2_id[i], nothing)
    if k1 === nothing || k2 === nothing
      _powsybl_skip!(ctx.report, "tie_line", id, "dangling line $(k1 === nothing ? tl.dangling_line1_id[i] : tl.dangling_line2_id[i]) not in dangling_lines")
      continue
    end
    b1 = _powsybl_bus(ctx, "tie_line", id, dl.bus_breaker_bus_id[k1])
    b1 == 0 && continue
    b2 = _powsybl_bus(ctx, "tie_line", id, dl.bus_breaker_bus_id[k2])
    b2 == 0 && continue
    vn1, vn2 = _powsybl_vn(ctx, b1), _powsybl_vn(ctx, b2)
    # every tie line has an X-node of its own, also where two carry one key
    name = (isempty(tl.pairing_key[i]) ? id : tl.pairing_key[i]) * "_xnode"
    haskey(ctx.idx, name) && (name = id * "_xnode")
    while haskey(ctx.idx, name)
      name *= "_"
    end
    xnode = _powsybl_add_aux_bus!(ctx, name, vn1, b1)
    _powsybl_add_dangling_branch!(ctx, dl.id[k1], b1, xnode, dl.r[k1], dl.x[k1], dl.g[k1], dl.b[k1], tl.connected1[i] && dl.connected[k1], _powsybl_branch_rating(ctx, dl.id[k1], vn1, vn1))
    _powsybl_add_dangling_branch!(ctx, dl.id[k2], b2, xnode, dl.r[k2], dl.x[k2], dl.g[k2], dl.b[k2], tl.connected2[i] && dl.connected[k2], _powsybl_branch_rating(ctx, dl.id[k2], vn2, vn2))
    # the injection of a boundary line replaces the network behind it, which
    # the other half brings
    for h in (k1, k2)
      any(v -> isfinite(v) && v != 0.0, (dl.p0[h], dl.q0[h])) && _powsybl_notice!(ctx.report, "tie_line $(id): injection of $(dl.id[h]) ($(dl.p0[h]) MW, $(dl.q0[h]) MVAr) not used, its half is paired")
    end
    _powsybl_count!(ctx.report, "tie_line"; built = 1)
  end
  for i in eachindex(dl.id)
    id = dl.id[i]
    if dl.paired[i]
      _powsybl_skip!(ctx.report, "dangling_line", id, "paired into tie line $(dl.tie_line_id[i])")
      continue
    end
    if !dl.connected[i]
      _powsybl_skip!(ctx.report, "dangling_line", id, "disconnected")
      continue
    end
    bus = _powsybl_bus(ctx, "dangling_line", id, dl.bus_breaker_bus_id[i])
    bus == 0 && continue
    vn = _powsybl_vn(ctx, bus)
    name = id * "_boundary"
    aux = _powsybl_add_aux_bus!(ctx, name, vn, bus)
    _powsybl_add_dangling_branch!(ctx, id, bus, aux, dl.r[i], dl.x[i], dl.g[i], dl.b[i], true, _powsybl_branch_rating(ctx, id, vn, vn))
    p0 = isfinite(dl.p0[i]) ? dl.p0[i] : 0.0
    q0 = isfinite(dl.q0[i]) ? dl.q0[i] : 0.0
    if p0 != 0.0 || q0 != 0.0
      addProsumer!(net = ctx.net, defer_bus_type_refresh = true, busName = name, type = "ENERGYCONSUMER", p = p0, q = q0)
      _powsybl_name_unit!(ctx, id)
    end
    _powsybl_count!(ctx.report, "dangling_line"; built = 1)
  end
  return nothing
end

# --- 2.8 HVDC -----------------------------------------------------------------------------

function _powsybl_station(ctx::_PowsyblBuildContext, id::AbstractString)
  vsc = ctx.tables.vsc_converter_stations
  k = findfirst(==(id), vsc.id)
  k === nothing || return (kind = :vsc, row = k)
  lcc = ctx.tables.lcc_converter_stations
  k = findfirst(==(id), lcc.id)
  k === nothing || return (kind = :lcc, row = k)
  return nothing
end

# The reactive limits of element `id` on its capability curve at the active
# power `p` (generator convention), nothing without curve points.
function _powsybl_curve_limits(points::NamedTuple, id::String, p::Float64)::Union{Nothing,Tuple{Float64,Float64}}
  rows = findall(==(id), points.id)
  isempty(rows) && return nothing
  pts = sort!(NTuple{3,Float64}[(points.p[j], points.min_q[j], points.max_q[j]) for j in rows]; by = first)
  return (_iidm_curve_at(pts, p, 2), _iidm_curve_at(pts, p, 3))
end

# One converter station as a fixed PCC injection. `p_ac` is the active
# power the station exchanges with the AC grid in load convention
# (positive draws from the grid).
function _powsybl_add_station!(ctx::_PowsyblBuildContext, station, id::AbstractString, p_ac::Float64)
  if station.kind === :vsc
    vsc = ctx.tables.vsc_converter_stations
    k = station.row
    bus = _powsybl_bus(ctx, "hvdc", String(id), vsc.bus_breaker_bus_id[k])
    bus == 0 && return false
    at_p = _powsybl_curve_limits(ctx.tables.reactive_capability_curve_points, vsc.id[k], -p_ac)
    at_p === nothing && (at_p = (vsc.min_q_at_target_p[k], vsc.max_q_at_target_p[k]))
    q_lo, q_hi = _powsybl_q_limits(vsc.reactive_limits_kind[k], vsc.min_q[k], vsc.max_q[k], at_p[1], at_p[2])
    (q_lo === nothing && q_hi === nothing) && _powsybl_notice!(ctx.report, "vsc station $(vsc.id[k]) carries no reactive limits")
    vset = nothing
    if vsc.voltage_regulator_on[k] && vsc.target_v[k] > 0.0
      regulated_bus = haskey(vsc, :regulated_bus_breaker_bus_id) ? vsc.regulated_bus_breaker_bus_id[k] : ""
      vset = _powsybl_voltage_setpoint!(ctx, "vsc station", vsc.id[k], bus, vsc.bus_breaker_bus_id[k], vsc.target_v[k], vsc.regulated_bus_id[k], regulated_bus, q_lo, q_hi)
    end
    # generator convention on the prosumer: injection positive
    addProsumer!(net = ctx.net, defer_bus_type_refresh = true, busName = vsc.bus_breaker_bus_id[k], type = "GENERATOR", p = -p_ac, q = vset === nothing ? (isfinite(vsc.target_q[k]) ? vsc.target_q[k] : 0.0) : nothing, qMin = q_lo, qMax = q_hi, vm_pu = vset)
    _powsybl_name_unit!(ctx, vsc.id[k])
  else
    lcc = ctx.tables.lcc_converter_stations
    k = station.row
    _powsybl_bus(ctx, "hvdc", String(id), lcc.bus_breaker_bus_id[k]) == 0 && return false
    pf = lcc.power_factor[k]
    # a line-commutated converter always absorbs reactive power
    q_abs = (isfinite(pf) && 0.0 < pf <= 1.0) ? abs(p_ac) * tan(acos(pf)) : 0.0
    addProsumer!(net = ctx.net, defer_bus_type_refresh = true, busName = lcc.bus_breaker_bus_id[k], type = "ENERGYCONSUMER", p = p_ac, q = q_abs)
    _powsybl_name_unit!(ctx, lcc.id[k])
  end
  return true
end

function _map_powsybl_hvdc!(ctx::_PowsyblBuildContext)
  hv = ctx.tables.hvdc_lines
  _powsybl_count!(ctx.report, "hvdc"; read = length(hv.id))
  isempty(hv.id) && return nothing
  ctx.opts.hvdc_mode === :fixed_injection || throw(ArgumentError("powsybl import: hvdc_mode $(ctx.opts.hvdc_mode) is not implemented for PowSyBl bundles in this release; use fixed_injection"))
  for i in eachindex(hv.id)
    id = hv.id[i]
    if !(hv.connected1[i] && hv.connected2[i])
      _powsybl_skip!(ctx.report, "hvdc", id, "a converter station is disconnected")
      continue
    end
    s1 = _powsybl_station(ctx, hv.converter_station1_id[i])
    s2 = _powsybl_station(ctx, hv.converter_station2_id[i])
    if s1 === nothing || s2 === nothing
      _powsybl_skip!(ctx.report, "hvdc", id, "converter station $(s1 === nothing ? hv.converter_station1_id[i] : hv.converter_station2_id[i]) not found")
      continue
    end
    mode = hv.converters_mode[i]
    rect_first = mode != "SIDE_1_INVERTER_SIDE_2_RECTIFIER"
    rect, inv = rect_first ? (s1, s2) : (s2, s1)
    rect_id, inv_id = rect_first ? (hv.converter_station1_id[i], hv.converter_station2_id[i]) : (hv.converter_station2_id[i], hv.converter_station1_id[i])
    loss(st) = st.kind === :vsc ? ctx.tables.vsc_converter_stations.loss_factor[st.row] : ctx.tables.lcc_converter_stations.loss_factor[st.row]
    lf_rect = isfinite(loss(rect)) ? loss(rect) : 0.0
    lf_inv = isfinite(loss(inv)) ? loss(inv) : 0.0
    target = isfinite(hv.target_p[i]) ? hv.target_p[i] : 0.0
    # the set point is the power the rectifier draws; its loss, the loss
    # r (P / U)^2 of the DC line and the loss of the inverter follow (the
    # reference results of four_substations carry these values)
    p_rect = target
    p_dc = target * (1.0 - lf_rect / 100.0)
    r_dc, v_dc = hv.r[i], hv.nominal_v[i]
    (isfinite(r_dc) && v_dc > 0.0) && (p_dc -= r_dc * (p_dc / v_dc)^2)
    p_inv = p_dc * (1.0 - lf_inv / 100.0)
    ok = _powsybl_add_station!(ctx, rect, id, p_rect)
    ok = _powsybl_add_station!(ctx, inv, id, -p_inv) && ok
    ok || continue
    _powsybl_notice!(ctx.report, "hvdc $(id): $(rect_id) draws $(round(p_rect; digits = 3)) MW, $(inv_id) delivers $(round(p_inv; digits = 3)) MW (fixed injections)")
    _powsybl_count!(ctx.report, "hvdc"; built = 1)
  end
  return nothing
end
