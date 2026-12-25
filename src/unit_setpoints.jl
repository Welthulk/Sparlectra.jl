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

# file: src/unit_setpoints.jl
# purpose: powers and voltage setpoints set by hand for one run
#          (model.unit_setpoints): which values of a load or infeed a run
#          reads as given, and the write of the list onto the network

# whether an outer controller (remote voltage regulation, HVDC pair, UPFC)
# writes the operating point of unit `k`
function _unit_under_control(net::Net, k::Int)::Bool
  return any(net.machineControls) do c
    c.enabled && any(f -> hasproperty(c, f) && getproperty(c, f) == k, (:prosumer_idx, :from_prosumer, :to_prosumer, :shunt_prosumer_idx))
  end
end

"""
    unit_setpoints(net, unit) -> NamedTuple

The values of unit number `unit` (index into `net.prosumpsVec`) that a run
takes as given and that `model.unit_setpoints` can therefore set: `p` in MW,
`q` in Mvar (a load positive as consumption, an infeed as generation) and
`vm`, the voltage setpoint in pu. A value the run computes itself is
`nothing`: P and Q of the slack unit, Q of a unit that regulates its bus
voltage, `vm` of a unit that does not, P or Q that follow a voltage
characteristic, and everything an outer controller moves. `qmin` and `qmax`
are the Q limits in Mvar of a unit that regulates its bus voltage, infinite
without a limit, and `nothing` for every other unit.
"""
function unit_setpoints(net::Net, unit::Integer)
  ps = net.prosumpsVec[unit]
  Row = @NamedTuple{p::Union{Nothing,Float64}, q::Union{Nothing,Float64}, vm::Union{Nothing,Float64}, qmin::Union{Nothing,Float64}, qmax::Union{Nothing,Float64}}
  _unit_under_control(net, Int(unit)) && return Row((nothing, nothing, nothing, nothing, nothing))
  bus = getPosumerBusIndex(ps)
  slack = isSlack(ps)
  regulating = slack || (isGenerator(ps) && isRegulating(ps))
  p = slack || ps.puController !== nothing ? nothing : something(ps.pVal, 0.0)
  q = regulating || ps.quController !== nothing ? nothing : something(ps.qVal, 0.0)
  vm = regulating ? something(ps.vm_pu, net.nodeVec[bus]._vm_pu, 1.0) : nothing
  # the solver holds the limits of a regulating unit only; the slack takes
  # what is left
  limited = regulating && !slack
  return Row((p, q, vm, limited ? something(ps.minQ, -Inf) : nothing, limited ? something(ps.maxQ, Inf) : nothing))
end

# The entries of model.unit_setpoints onto the units of `net`; `unit_by_id`
# gives the unit of an id of the source, 0 without one. A name the net does
# not have and a value the run would not read are refused: a setpoint asked
# for and not applied would give the result of another state.
function _apply_unit_setpoints!(net::Net, entries::Vector{String}, unit_by_id)::Net
  isempty(entries) && return net
  key = "model.unit_setpoints"
  vm_at = Dict{Int,Float64}()
  limits = Set{Int}()
  for e in entries
    id, field, value = _parse_unit_setpoint(e, key)
    k = unit_by_id(id)
    k == 0 && throw(ArgumentError("$(key): the case has no load or infeed $(repr(id))."))
    ps = net.prosumpsVec[k]
    bus = getPosumerBusIndex(ps)
    present = getproperty(unit_setpoints(net, k), Symbol(field))
    present === nothing && throw(ArgumentError("$(key): $(field) of $(id) ($(ps.comp.cName)) is not an input of the run; the slack, the voltage regulation or a controller determines it."))
    node = net.nodeVec[bus]
    if field == "vm"
      # one bus has one voltage: every unit that regulates it takes the value
      get(vm_at, bus, value) == value || throw(ArgumentError("$(key): two different voltage setpoints for units at bus $(node.comp.cName)."))
      vm_at[bus] = value
      node._vm_pu = value
      for o in net.prosumpsVec
        getPosumerBusIndex(o) == bus && (isSlack(o) || (isGenerator(o) && isRegulating(o))) && (o.vm_pu = value)
      end
    elseif field == "qmin"
      ps.minQ = value
      push!(limits, k)
    elseif field == "qmax"
      ps.maxQ = value
      push!(limits, k)
    elseif field == "p"
      ps.pVal = value
      isGenerator(ps) ? addGenPower!(node = node, p = value - present, q = nothing) : addLoadPower!(node = node, p = value - present, q = nothing)
    else
      ps.qVal = value
      isGenerator(ps) ? addGenPower!(node = node, p = nothing, q = value - present) : addLoadPower!(node = node, p = nothing, q = value - present)
    end
  end
  for k in limits
    ps = net.prosumpsVec[k]
    something(ps.minQ, -Inf) <= something(ps.maxQ, Inf) || throw(ArgumentError("$(key): qmin of $(ps.comp.cName) is larger than its qmax."))
  end
  # the band per bus holds the limits and the fixed Q of the other units
  isempty(net.qmin_pu) || _buildQLimits!(net)
  return net
end
