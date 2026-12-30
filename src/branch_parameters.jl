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

# file: src/branch_parameters.jl
# purpose: impedance, charging admittance and rating of branches set by hand
#          for one run (model.branch_parameters): which values of a branch
#          can be set, and the write of the list onto the network

# whether a series-FACTS controller writes the impedance of branch `k`; it
# keeps the natural impedance it was registered with
function _branch_impedance_under_control(net::Net, k::Int)::Bool
  return any(c -> c.enabled && c isa Union{SeriesReactanceControl,UpfcFullControl} && c.branch_idx == k, net.machineControls)
end

# factors (r, x, g, b) between the equipment data of a branch and its live
# values at the present tap position; `nothing` where the value comes from a
# table of the tap model and not from the equipment data
function _branch_parameter_factors(br::Branch)::NTuple{4,Union{Nothing,Float64}}
  t = br.tap_step_impedance
  if t !== nothing
    ra = _tap_step_factors(t.ratio_values, t.ratio_factors, br.tap_ratio)
    ph = _tap_step_factors(t.phase_values, t.phase_factors, br.phase_shift_deg)
    return ntuple(i -> ra[i] * ph[i] == 0.0 ? nothing : ra[i] * ph[i], 4)
  end
  (br.taps_derived && br.tap_winding !== nothing) || return (1.0, 1.0, 1.0, 1.0)
  res = resolve_winding_taps(br.tap_winding; tap_changer_model = br.tap_correction)
  res === nothing && return (1.0, 1.0, 1.0, 1.0)
  f = res.rx_factor == 0.0 ? nothing : res.rx_factor
  return (f, res.x_alpha === nothing ? f : nothing, 1.0, 1.0)
end

"""
    branch_parameters(net, branch) -> NamedTuple

The values of branch number `branch` that `model.branch_parameters` can set:
`r`, `x` (series impedance), `g`, `b` (total charging admittance), all in pu
at the present tap position, and `rating` in MVA (`Inf` without a rating). A
value that is not free is `nothing`: r and x of a branch whose impedance a
series-FACTS controller moves, and a value that a table of the tap changer
gives for every step.
"""
function branch_parameters(net::Net, branch::Integer)
  br = net.branchVec[branch]
  Row = @NamedTuple{r::Union{Nothing,Float64}, x::Union{Nothing,Float64}, g::Union{Nothing,Float64}, b::Union{Nothing,Float64}, rating::Float64}
  f = _branch_parameter_factors(br)
  series = !_branch_impedance_under_control(net, Int(branch))
  free(i, v) = f[i] === nothing ? nothing : v
  rating = br.sn_MVA === nothing || !isfinite(br.sn_MVA) || br.sn_MVA <= 0.0 ? Inf : br.sn_MVA
  # a line with distributed parameters shows and takes its total values
  kept = get(net.distributed_lines, Int(branch), nothing)
  kept === nothing || return Row((kept.r_pu, kept.x_pu, kept.g_from_pu + kept.g_to_pu, kept.b_from_pu + kept.b_to_pu, rating))
  return Row((series ? free(1, br.r_pu) : nothing, series ? free(2, br.x_pu) : nothing, free(3, br.g_pu), free(4, br.b_pu), rating))
end

# the two terminal parts of a total `v`: split as before, in halves when
# there was none
_split_total(from::Float64, to::Float64, v::Float64)::Tuple{Float64,Float64} = from + to == 0.0 ? (0.5 * v, 0.5 * v) : (v * (from / (from + to)), v * (to / (from + to)))

# One value onto a branch. The equipment data moves with the live value, so
# short circuit and the exports read the same branch, and a tap changer that
# corrects the impedance corrects the new one.
function _set_branch_parameter!(br::Branch, field::String, v::Float64)::Branch
  field == "rating" && (br.sn_MVA = v; return br)
  f = _branch_parameter_factors(br)
  if field == "r"
    br.r_pu = v
    br.r_base_pu = br.tap_step_impedance === nothing ? v / f[1] : v
  elseif field == "x"
    br.x_pu = v
    br.x_base_pu = br.tap_step_impedance === nothing ? v / f[2] : v
  elseif field == "g"
    gf, gt = _split_total(br.g_from_pu, br.g_to_pu, v)
    set_branch_shunt!(br; g_from_pu = gf, b_from_pu = br.b_from_pu, g_to_pu = gt, b_to_pu = br.b_to_pu)
  else
    bf, bt = _split_total(br.b_from_pu, br.b_to_pu, v)
    set_branch_shunt!(br; g_from_pu = br.g_from_pu, b_from_pu = bf, g_to_pu = br.g_to_pu, b_to_pu = bt)
  end
  t = br.tap_step_impedance
  if t !== nothing
    at(i, live, table) = f[i] === nothing ? table : live / f[i]
    br.tap_step_impedance = TapStepImpedance(at(1, br.r_pu, t.r_pu), at(2, br.x_pu, t.x_pu), at(3, br.g_from_pu, t.g_from_pu), at(4, br.b_from_pu, t.b_from_pu), at(3, br.g_to_pu, t.g_to_pu), at(4, br.b_to_pu, t.b_to_pu),
      t.ratio_values, t.ratio_factors, t.phase_values, t.phase_factors)
  end
  return br
end

# The entries of model.branch_parameters onto the branches of `net`;
# `branch_by_id` gives the branch of an id of the source, 0 without one.
# Called after the tap positions, so a value is the one the run starts with.
# An unknown branch and a value that is not free are refused: a value asked
# for and not applied would give the result of another network.
function _apply_branch_parameters!(net::Net, entries::Vector{String}, branch_by_id)::Net
  key = "model.branch_parameters"
  touched = Set{Int}()
  for e in entries
    id, field, value = _parse_branch_parameter(e, key)
    k = branch_by_id(id)
    k == 0 && throw(ArgumentError("$(key): the case has no line or transformer $(repr(id))."))
    br = net.branchVec[k]
    getproperty(branch_parameters(net, k), Symbol(field)) === nothing && throw(ArgumentError("$(key): $(field) of $(id) ($(br.comp.cName)) cannot be set; a controller or a table of the tap changer determines it."))
    # the value of a line with distributed parameters is a total of the
    # line: set it on the plain pi circuit and build the exact one again
    distributed = haskey(net.distributed_lines, k)
    distributed && set_line_model!(net, k, :pi)
    _set_branch_parameter!(br, field, value)
    distributed && set_line_model!(net, k, :distributed)
    push!(touched, k)
  end
  for k in touched
    br = net.branchVec[k]
    br.r_pu == 0.0 && br.x_pu == 0.0 && throw(ArgumentError("$(key): r and x of $(br.comp.cName) are both zero; a connection without impedance is a bus link."))
  end
  return net
end
