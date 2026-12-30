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

# file: src/long_line.jl
# purpose: the lines of a net that are computed with distributed parameters
#          (long overhead lines and cables; net.distributed_lines keeps
#          their plain values), the wave quantities of a line and the
#          voltage along it. The pi circuit that is exact at both ends is
#          long_line_pi in equicircuit.jl

# a line that can take distributed parameters: no transformer, no tap, no
# network equivalent, and nothing that moves or tabulates its impedance
function _is_uniform_line(net::Net, k::Int)::Bool
  br = net.branchVec[k]
  _branch_kind_label(net, br) in ("Line", "PI") || return false
  (br.has_ratio_tap || br.has_phase_tap || br.tap_step_impedance !== nothing || calcBranchRatio(br) != 1.0) && return false
  return !_branch_impedance_under_control(net, k)
end

# the plain totals of a line: those kept for a line with distributed
# parameters, else the values of the branch
function _line_plain_values(net::Net, k::Int)
  kept = get(net.distributed_lines, k, nothing)
  kept === nothing || return kept
  br = net.branchVec[k]
  return (r_pu = br.r_pu, x_pu = br.x_pu, g_from_pu = br.g_from_pu, b_from_pu = br.b_from_pu, g_to_pu = br.g_to_pu, b_to_pu = br.b_to_pu)
end

# the branch of a line from its plain totals `v`, with distributed
# parameters or as the plain pi circuit
function _stamp_line!(br::Branch, v, distributed::Bool)::Branch
  z = v.r_pu + im * v.x_pu
  yf = v.g_from_pu + im * v.b_from_pu
  yt = v.g_to_pu + im * v.b_to_pu
  ks, kp = distributed ? _line_factors(z * (yf + yt)) : (1.0 + 0.0im, 1.0 + 0.0im)
  br.r_pu = br.r_base_pu = real(z * ks)
  br.x_pu = br.x_base_pu = imag(z * ks)
  return set_branch_shunt!(br; g_from_pu = real(yf * kp), b_from_pu = imag(yf * kp), g_to_pu = real(yt * kp), b_to_pu = imag(yt * kp))
end

"""
    set_line_model!(net, branch, model) -> Net

The model of the line with branch number `branch`: `:distributed` for
distributed parameters ([`long_line_pi`](@ref)), `:pi` for the plain pi
circuit of its total values. A line with distributed parameters keeps its
total values in `net.distributed_lines`; an SCF file has them with the mark
`line_model`, every other export writes the pi circuit that is exact at both
ends. A transformer, a network equivalent and a line whose impedance a
controller moves are refused.
"""
function set_line_model!(net::Net, branch::Integer, model::Symbol)::Net
  k = Int(branch)
  model in (:distributed, :pi) || throw(ArgumentError("set_line_model!: model must be :distributed or :pi, got $(repr(model))."))
  _is_uniform_line(net, k) || throw(ArgumentError("set_line_model!: $(net.branchVec[k].comp.cName) is no plain line; distributed parameters need a line without a tap changer and without a controller on its impedance."))
  v = _line_plain_values(net, k)
  _stamp_line!(net.branchVec[k], v, model === :distributed)
  model === :distributed ? (net.distributed_lines[k] = v) : delete!(net.distributed_lines, k)
  return net
end

"""
    long_line_data(net, branch) -> Union{Nothing,NamedTuple}

The wave quantities of the line with branch number `branch`, from its total
values: `electrical_length_deg` (360 degrees are one wavelength),
`surge_impedance_ohm`, `natural_load_MW` (at it the line needs no reactive
power), `x_change_pct` and `b_change_pct` (how far the plain pi circuit is
from the exact one in its reactance and its susceptance) and `distributed`
(whether the line is computed with distributed parameters). `nothing` for a
transformer and for a line without capacitance.
"""
function long_line_data(net::Net, branch::Integer)
  k = Int(branch)
  _is_uniform_line(net, k) || return nothing
  v = _line_plain_values(net, k)
  z = v.r_pu + im * v.x_pu
  y = (v.g_from_pu + v.g_to_pu) + im * (v.b_from_pu + v.b_to_pu)
  (imag(y) > 0.0 && imag(z) > 0.0) || return nothing
  ks, kp = _line_factors(z * y)
  vn = getNodeVn(net.nodeVec[Int(net.branchVec[k].fromBus)])
  zc = abs(sqrt(z / y)) * vn^2 / net.baseMVA
  return (
    electrical_length_deg = rad2deg(abs(imag(sqrt(z * y)))),
    surge_impedance_ohm = zc,
    natural_load_MW = vn^2 / zc,
    x_change_pct = (imag(z) / imag(z * ks) - 1.0) * 100.0,
    b_change_pct = (imag(y) / imag(y * kp) - 1.0) * 100.0,
    distributed = haskey(net.distributed_lines, k),
  )
end

"""
    long_line_voltage(net, branch; points = 101, v_from = nothing, v_to = nothing) -> Union{Nothing,NamedTuple}

The voltage along the line with branch number `branch`: `vm_pu` at `points`
places from the from bus to the to bus, the highest value `vm_max_pu` and its
place `at` (0 at the from bus, 1 at the to bus). On a weakly loaded long line
the highest voltage is inside the line, where no bus shows it. The end
voltages are those of the solved state of `net`, or `v_from` and `v_to`
(complex, in pu) of a result read from elsewhere. `nothing` without end
voltages, for a line that is open at an end and where
[`long_line_data`](@ref) gives `nothing`.
"""
function long_line_voltage(net::Net, branch::Integer; points::Int = 101, v_from::Union{Nothing,Number} = nothing, v_to::Union{Nothing,Number} = nothing)
  k = Int(branch)
  points >= 2 || throw(ArgumentError("long_line_voltage: points must be at least 2, got $(points)."))
  long_line_data(net, k) === nothing && return nothing
  br = net.branchVec[k]
  branch_terminal_state(br) == :closed || return nothing
  solved(nd) = (nd._vm_pu === nothing || nd._va_deg === nothing) ? nothing : nd._vm_pu * cis(deg2rad(nd._va_deg))
  vf = something(v_from, solved(net.nodeVec[Int(br.fromBus)]), missing)
  vt = something(v_to, solved(net.nodeVec[Int(br.toBus)]), missing)
  (vf === missing || vt === missing) && return nothing
  v = _line_plain_values(net, k)
  t = sqrt((v.r_pu + im * v.x_pu) * ((v.g_from_pu + v.g_to_pu) + im * (v.b_from_pu + v.b_to_pu)))
  # the wave between the two end voltages
  back = (vt - vf * cosh(t)) / sinh(t)
  vm = [abs(vf * cosh(t * u) + back * sinh(t * u)) for u in range(0.0, 1.0; length = points)]
  top = argmax(vm)
  return (vm_pu = vm, vm_max_pu = vm[top], at = (top - 1) / (points - 1))
end
