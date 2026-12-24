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

# file: src/switching_positions.jl
# purpose: entries of the position lists in the configuration: switches
#          (model.switch_positions, cgmes_import.switch_positions), tap
#          changers (model.tap_positions) and the powers and voltage
#          setpoints of units (model.unit_setpoints)

# one entry of a switch position list, "<switch>=open" or "<switch>=closed",
# as (switch, open); an entry of another form is refused with the key named
function _parse_switch_position(entry::AbstractString, key::AbstractString)::Tuple{String,Bool}
  m = match(r"^\s*(.+?)\s*=\s*(open|closed)\s*$"i, entry)
  m === nothing && throw(ArgumentError("$(key): entry $(repr(entry)) is not of the form <switch>=open or <switch>=closed."))
  return (String(m.captures[1]), lowercase(m.captures[2]) == "open")
end

# the entries checked, a switch named twice refused
function _validate_switch_positions(entries::Vector{String}, key::AbstractString)::Vector{String}
  seen = Set{String}()
  for e in entries
    name, _ = _parse_switch_position(e, key)
    name in seen && throw(ArgumentError("$(key): switch $(name) is named twice."))
    push!(seen, name)
  end
  return entries
end

# one entry of a tap position list, "<tap changer>=<step>", as (name, step)
function _parse_tap_position(entry::AbstractString, key::AbstractString)::Tuple{String,Int}
  m = match(r"^\s*(.+?)\s*=\s*([+-]?\d+)\s*$", entry)
  step = m === nothing ? nothing : tryparse(Int, m.captures[2])
  step === nothing && throw(ArgumentError("$(key): entry $(repr(entry)) is not of the form <tap changer>=<step> with a whole step."))
  return (String(m.captures[1]), step)
end

# the entries checked, a tap changer named twice refused
function _validate_tap_positions(entries::Vector{String}, key::AbstractString)::Vector{String}
  seen = Set{String}()
  for e in entries
    name, _ = _parse_tap_position(e, key)
    name in seen && throw(ArgumentError("$(key): tap changer $(name) is named twice."))
    push!(seen, name)
  end
  return entries
end

# the voltage setpoints a run accepts, in pu; a value in kV by mistake or a
# lost decimal point is refused instead of solved
const _UNIT_SETPOINT_VM_RANGE = (0.5, 1.5)

# one entry of a unit setpoint list, "<unit>.p=<MW>", "<unit>.q=<Mvar>" or
# "<unit>.vm=<pu>", as (unit, field, value)
function _parse_unit_setpoint(entry::AbstractString, key::AbstractString)::Tuple{String,String,Float64}
  m = match(r"^\s*(.+)\.(p|q|vm)\s*=\s*(\S+)\s*$", entry)
  value = m === nothing ? nothing : tryparse(Float64, m.captures[3])
  (value === nothing || !isfinite(value)) && throw(ArgumentError("$(key): entry $(repr(entry)) is not of the form <unit>.p=<MW>, <unit>.q=<Mvar> or <unit>.vm=<pu>."))
  lo, hi = _UNIT_SETPOINT_VM_RANGE
  (m.captures[2] != "vm" || lo <= value <= hi) || throw(ArgumentError("$(key): $(repr(entry)): a voltage setpoint is given in pu, $(lo) to $(hi)."))
  return (String(m.captures[1]), String(m.captures[2]), value)
end

# the entries checked, a value set twice refused
function _validate_unit_setpoints(entries::Vector{String}, key::AbstractString)::Vector{String}
  seen = Set{Tuple{String,String}}()
  for e in entries
    unit, field, _ = _parse_unit_setpoint(e, key)
    (unit, field) in seen && throw(ArgumentError("$(key): $(field) of $(unit) is given twice."))
    push!(seen, (unit, field))
  end
  return entries
end
