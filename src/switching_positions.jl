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
#          changers (model.tap_positions), the powers, voltage setpoints and
#          Q limits of units (model.unit_setpoints) and the parameters of
#          branches (model.branch_parameters)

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

# one entry "<element>.<field>=<number>" of a list of values, as (element,
# field, value); `fields` are the allowed ones and `form` names the entry in
# the message
function _parse_value_entry(entry::AbstractString, key::AbstractString, fields::Regex, form::AbstractString)::Tuple{String,String,Float64}
  m = match(r"^\s*(.+)\.([a-z]+)\s*=\s*(\S+)\s*$", entry)
  value = m === nothing || !occursin(fields, m.captures[2]) ? nothing : tryparse(Float64, m.captures[3])
  (value === nothing || !isfinite(value)) && throw(ArgumentError("$(key): entry $(repr(entry)) is not of the form $(form)."))
  return (String(m.captures[1]), String(m.captures[2]), value)
end

# one entry of a unit setpoint list, "<unit>.p=<MW>", "<unit>.q=<Mvar>",
# "<unit>.vm=<pu>", "<unit>.qmin=<Mvar>" or "<unit>.qmax=<Mvar>", as (unit,
# field, value)
function _parse_unit_setpoint(entry::AbstractString, key::AbstractString)::Tuple{String,String,Float64}
  unit, field, value = _parse_value_entry(entry, key, r"^(p|q|vm|qmin|qmax)$", "<unit>.p=<MW>, <unit>.q=<Mvar>, <unit>.vm=<pu>, <unit>.qmin=<Mvar> or <unit>.qmax=<Mvar>")
  lo, hi = _UNIT_SETPOINT_VM_RANGE
  (field != "vm" || lo <= value <= hi) || throw(ArgumentError("$(key): $(repr(entry)): a voltage setpoint is given in pu, $(lo) to $(hi)."))
  return (unit, field, value)
end

# one entry of a branch parameter list, "<branch>.r=<pu>" (also x, g, b) or
# "<branch>.rating=<MVA>", as (branch, field, value)
function _parse_branch_parameter(entry::AbstractString, key::AbstractString)::Tuple{String,String,Float64}
  branch, field, value = _parse_value_entry(entry, key, r"^(r|x|g|b|rating)$", "<branch>.r=<pu>, <branch>.x=<pu>, <branch>.g=<pu>, <branch>.b=<pu> or <branch>.rating=<MVA>")
  (field != "rating" || value > 0.0) || throw(ArgumentError("$(key): $(repr(entry)): a rating is a positive number in MVA."))
  return (branch, field, value)
end

# the entries checked with their parser, a value set twice refused
function _validate_value_entries(entries::Vector{String}, key::AbstractString, parser)::Vector{String}
  seen = Set{Tuple{String,String}}()
  for e in entries
    element, field, _ = parser(e, key)
    (element, field) in seen && throw(ArgumentError("$(key): $(field) of $(element) is given twice."))
    push!(seen, (element, field))
  end
  return entries
end
_validate_unit_setpoints(entries::Vector{String}, key::AbstractString)::Vector{String} = _validate_value_entries(entries, key, _parse_unit_setpoint)
_validate_branch_parameters(entries::Vector{String}, key::AbstractString)::Vector{String} = _validate_value_entries(entries, key, _parse_branch_parameter)
