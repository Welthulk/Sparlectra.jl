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

# file: src/tap_positions.jl
# purpose: tap positions set by hand for one run (model.tap_positions):
#          the tap changers of a network with their names, ranges and effect
#          per step, and the write of the list onto the branches

# The name of changer c of a transformer in model.tap_positions: its mRID
# when the source has one, else "<transformer id>.ratio" or ".phase". ""
# when neither names it alone (no id, or two changers of the same role).
function _tap_changer_key(set::SETapChangerSet, c::Int, id::AbstractString)::String
  ch = set.changers[c]
  isempty(ch.mrid) || return ch.mrid
  (isempty(id) || count(x -> x.role === ch.role, set.changers) > 1) && return ""
  return string(id, ".", ch.role)
end

"""
    tap_changer_positions(net, branch; id = "", ratio, shift_deg) -> Vector{NamedTuple}

The tap changers of transformer branch number `branch` as the case declares
them, empty for a line and for a transformer without a tap changer. Each row
has `name` (what `model.tap_positions` takes: the mRID of the changer, else
`id` with `.ratio` or `.phase`; empty when neither names it), `role`
(`:ratio` or `:phase`), `low`, `high`, `neutral`, `step` (the present
position, `nothing` when the ratio and angle of the branch lie on no
position) and `effect`, the pair (ratio, angle in degrees) of the branch at
every step from `low` to `high` with the other changers as they stand.
`ratio` and `shift_deg` take the present position from other values than
those of the branch, for example from the result of a run. Call it on the
network as imported: a tap controller that moves a transformer without a
typed tap model moves the point its steps are counted from as well.
"""
function tap_changer_positions(net::Net, branch::Integer; id::AbstractString = "", ratio::Real = net.branchVec[branch].tap_ratio, shift_deg::Real = net.branchVec[branch].phase_shift_deg)
  Row = @NamedTuple{name::String, role::Symbol, low::Int, high::Int, neutral::Int, step::Union{Nothing,Float64}, effect::Vector{Tuple{Float64,Float64}}}
  br = net.branchVec[branch]
  set = effective_tap_changers(br)
  (set === nothing || isempty(set.changers)) && return Row[]
  s = tap_s_from_values(set, Float64(ratio), Float64(shift_deg))
  at = s === nothing ? Float64[ch.step - ch.neutral for ch in set.changers] : s
  rows = Row[]
  for (c, ch) in enumerate(set.changers)
    x = copy(at)
    effect = map(ch.low:ch.high) do n
      x[c] = n - ch.neutral
      tap_set_ratio_shift(set, x)
    end
    push!(rows, (name = _tap_changer_key(set, c, id), role = ch.role, low = ch.low, high = ch.high, neutral = ch.neutral, step = s === nothing ? nothing : s[c] + ch.neutral, effect = effect))
  end
  return rows
end

# Take the tap changer that was set by hand out of the automatic control: a
# controller of that actuator would move it back. A controller of both
# actuators keeps the other one; a follower leaves its group.
function _release_tap_controllers!(net::Net, br::Branch, actuator::Symbol)
  for ctrl in tap_controllers(net)
    actuator === :ratio && filter!(f -> find_trafo_branch(net, f) !== br, ctrl.followers)
    (ctrl.enabled && find_trafo_branch(net, ctrl.trafo) === br) || continue
    if actuator === :ratio && ctrl.control_ratio
      ctrl.control_ratio = false
      ctrl.mode === :voltage_and_branch_active_power ? (ctrl.mode = :branch_active_power) : (ctrl.enabled = false)
    elseif actuator === :phase && ctrl.control_phase
      ctrl.control_phase = false
      ctrl.mode === :voltage_and_branch_active_power ? (ctrl.mode = :voltage) : (ctrl.enabled = false)
    end
  end
  return net
end

# an mRID without the prefix a writer may put in front
_plain_mrid(id::AbstractString)::String = lowercase(replace(id, r"^(urn:uuid:|#?_)" => ""))

# The entries of model.tap_positions onto the branches of `net`.
# `branch_by_id` gives the branch of a transformer id of the source; a
# changer with an mRID is found by it. A name the net does not have or a
# step outside the range is refused: a position asked for and not applied
# would give the result of another state.
function _apply_tap_positions!(net::Net, entries::Vector{String}, branch_by_id)::Net
  isempty(entries) && return net
  key = "model.tap_positions"
  hit = Dict{String,Tuple{Int,Int}}()
  for (k, br) in enumerate(net.branchVec)
    set = effective_tap_changers(br)
    set === nothing && continue
    for (c, ch) in enumerate(set.changers)
      isempty(ch.mrid) || (hit[_plain_mrid(ch.mrid)] = (k, c))
    end
  end
  for e in entries
    name, step = _parse_tap_position(e, key)
    k, c = get(hit, _plain_mrid(name), (0, 0))
    if k == 0
      m = match(r"^(.+)\.(ratio|phase)$", name)
      m === nothing && throw(ArgumentError("$(key): no tap changer $(repr(name)); expected the mRID of a tap changer, or the id of a transformer with the changer (12.ratio, 12.phase)."))
      k = branch_by_id(m.captures[1])
      k == 0 && throw(ArgumentError("$(key): the case has no transformer with the id $(m.captures[1])."))
      set = effective_tap_changers(net.branchVec[k])
      found = set === nothing ? Int[] : findall(ch -> ch.role === Symbol(m.captures[2]), set.changers)
      isempty(found) && throw(ArgumentError("$(key): transformer $(m.captures[1]) has no $(m.captures[2]) tap changer."))
      length(found) > 1 && throw(ArgumentError("$(key): transformer $(m.captures[1]) has $(length(found)) $(m.captures[2]) tap changers; name one by its mRID."))
      c = only(found)
    end
    br = net.branchVec[k]
    set = effective_tap_changers(br)
    ch = set.changers[c]
    ch.low <= step <= ch.high || throw(ArgumentError("$(key): step $(step) of $(name) is outside its range $(ch.low) to $(ch.high)."))
    s = tap_s_from_branch(set, br)
    s === nothing && throw(ArgumentError("$(key): the ratio and angle of $(name) in the case lie on no position of its tap changers, so a step cannot be set."))
    s_new = copy(s)
    s_new[c] = step - ch.neutral
    _tap_apply_position!(br, set, s_new; s_from = s, impedance = :auto)
    # a typed phase model along the real axis changes the ratio (role
    # :ratio), but the phase actuator of a controller moves it
    actuator = (set.origin === :typed && br.tap_winding.phase_taps !== nothing && c == length(set.changers)) ? :phase : ch.role
    _release_tap_controllers!(net, br, actuator)
  end
  return net
end
