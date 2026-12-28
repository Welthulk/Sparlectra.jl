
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

# Author: Udo Schmitz (https://github.com/Welthulk)
# Date: 10.05.2023
# file: src/component.jl
# purpose: component base types and enums (ComponentTyp, TrafoTyp, NodeType,
#          ProSumptionType) plus the AbstractComponent/Component foundation
#          used by all network elements


"""
The component vocabulary of the model (buses, lines, transformers, machine
and load kinds), shared by every importer.
"""
@enum ComponentTyp begin
  UnknownC
  NodeC
  LineC
  Trafo
  Busbarsection
  Generator
  Load
  ExternalNetworkInjection
  AsynchronousMachine
  SynchronousMachine
  EnergyConsumer
  LinearShuntCompensator
  StaticVarCompensator
  AuxBus
  BranchC
  LinkC
  SymmetricalPhaseShifterC
  # converter-connected unit (CGMES 3.0 PowerElectronicsConnection: wind,
  # solar, battery); an injection like Generator, but no synchronous
  # short-circuit source, so the short-circuit engine tells them apart
  PowerElectronicsConnection
end

"""
Transformer kinds: ratio transformer, phase shifter, phase tap changer, or
a plain PI-model branch.
"""
@enum TrafoTyp UnknownT = 0 Ratio = 1 PhaseShifter = 2 PhaseTapChanger = 3 PIModel = 4

@enum NodeType UnknownN = 0 PQ = 1 PV = 2 Slack = 3 Isolated = 4

@enum ProSumptionType UnknownP = 0 Injection = 1 Consumption = 2

"""
Supertype of every identifiable network component (name, id, type).
"""
abstract type AbstractComponent end
"""
    Component

A structure representing a component in a power system.

# Fields
- `cID::String`: The ID of the component.
- `cName::String`: The name of the component.
- `cTyp::ComponentTyp`: The type of the component.
- `cVN::Float64`: The nominal voltage of the component in kV.

# Constructors
- `Component(id::String, name::String, typ::ComponentTyp, vn::Float64)`: Creates a new `Component` instance with a specified nominal voltage.
- `Component(id::String, name::String, typ::ComponentTyp)`: Creates a new `Component` instance with a nominal voltage of 1 kV.
- `Component(id, name, cmp::String, Unenn::Float64)`: Creates a new `Component` instance with a specified nominal voltage and component type as a string.

# Methods
- `Base.show(io::IO, x::Component)`: Prints the `Component` instance.

# Example
```julia
Component("1", "Generator", "GENERATOR", 110.0)
```
"""
mutable struct Component <: AbstractComponent
  cID::String
  cName::String
  cTyp::ComponentTyp
  cVN::Float64           # nominal voltage in kV

  function Component(id::String, name::String, typ::ComponentTyp, vn::Float64)
    new(id, name, typ, vn)
  end

  function Component(id::String, name::String, typ::ComponentTyp)
    new(id, name, typ, 1)
  end

  function Component(id, name, cmp::String, Unenn::Float64)
    typ = toComponentTyp(cmp)
    new(id, name, typ, Unenn)
  end

  function Base.show(io::IO, x::Component)
    print(io, "Component(")
    print(io, "ID=$(x.cID), ")
    print(io, "Name=$(x.cName), ")
    print(io, "Typ=$(x.cTyp), ")
    print(io, "Vn=$(x.cVN)")
    print(io, ")")
  end
end

"""
Component identity in the power-grid-model style: generated name, external
id, component type, and the bus indices the element connects.
"""
mutable struct ImpPGMComp <: AbstractComponent
  cID::String
  cName::String
  cTyp::ComponentTyp
  cVN::Float64           # nominal voltage in kV  
  cFrom_bus::Union{Nothing,Int64}
  cTo_bus::Union{Nothing,Int64}

  function ImpPGMComp(id::String, name::String, typ::ComponentTyp, vn::Float64)
    new(id, name, typ, vn, nothing, nothing)
  end

  function ImpPGMComp(id::String, name::String, typ::ComponentTyp, vn::Float64, fBus::Int64, tBus::Int64)
    new(id, name, typ, vn, fBus, tBus)
  end

  function ImpPGMComp(cmp::Component, fBus::Int64, tBus::Int64, newID::Union{Nothing,String} = nothing)
    if isnothing(newID)
      new(cmp.cID, cmp.cName, cmp.cTyp, cmp.cVN, fBus, tBus)
    else
      new(newID, cmp.cName, cmp.cTyp, cmp.cVN, fBus, tBus)
    end
  end

  function Base.show(io::IO, x::ImpPGMComp)
    print(io, "Component(")
    print(io, "ID=$(x.cID), ")
    print(io, "Name=$(x.cName), ")
    print(io, "Typ=$(x.cTyp), ")
    print(io, "Vn=$(x.cVN), ")
    if !isnothing(x.cFrom_bus)
      print(io, "From_bus=$(x.cFrom_bus), ")
    end
    if !isnothing(x.cTo_bus)
      print(io, "To_bus=$(x.cTo_bus), ")
    end
    print(io, ")")
  end
end

"""
Component identity of a three-winding transformer, carrying all three bus
indices next to the common identity fields.
"""
mutable struct ImpPGMComp3WT <: AbstractComponent
  cID::String
  cName::String
  cTyp::ComponentTyp
  cVN::Float64           # nominal voltage in kV  
  cHV_bus::Int64
  cMV_bus::Int64
  cLV_bus::Int64

  function ImpPGMComp3WT(id::String, name::String, typ::ComponentTyp, vn::Float64, hvBus::Int64, mvBus::Int64, lvBus::Int64)
    new(id, name, typ, vn, hvBus, mvBus, lvBus)
  end

  function Base.show(io::IO, x::ImpPGMComp3WT)
    print(io, "Component(")
    print(io, "ID=$(x.cID), ")
    print(io, "Name=$(x.cName), ")
    print(io, "Typ=$(x.cTyp), ")
    print(io, "Vn=$(x.cVN), ")
    print(io, "HV_bus=$(x.cHV_bus), ")
    print(io, "MV_bus=$(x.cMV_bus), ")
    print(io, "LV_bus=$(x.cLV_bus) ")
    print(io, ")")
  end
end

# helper

# The parts of a generated component name ("B_ACL_380_12_34#7") joined into
# one string: every element of a network gets one or two of these, and
# string interpolation costs more than the rest of the element.
function _join_name(parts::Vararg{Union{String,Int},N})::String where {N}
  bytes = Base.StringVector(sum(_name_length, parts))
  _write_name!(bytes, 1, parts...)
  return String(bytes)
end
_name_length(s::String)::Int = ncodeunits(s)
_name_length(n::Int)::Int = ndigits(n) + (n < 0)
_write_name!(::Vector{UInt8}, ::Int) = nothing
function _write_name!(bytes::Vector{UInt8}, i::Int, s::String, rest...)
  n = ncodeunits(s)
  copyto!(bytes, i, codeunits(s), 1, n)
  return _write_name!(bytes, i + n, rest...)
end
function _write_name!(bytes::Vector{UInt8}, i::Int, k::Int, rest...)
  n = _name_length(k)
  k < 0 && (bytes[i] = UInt8('-'))
  u = unsigned(abs(k))
  for j in i+n-1:-1:i+(k<0)
    u, d = divrem(u, UInt(10))
    bytes[j] = UInt8('0') + (d % UInt8)
  end
  return _write_name!(bytes, i + n, rest...)
end

# string(round(x, digits = 1)), the voltage in a generated name.
function _tenth_string(x::Float64)::String
  0.1 <= x < 1.0e5 || return string(round(x, digits = 1))
  t = round(Int, x * 10.0)
  return _join_name(t ÷ 10, ".", t % 10)
end

"""
    toComponentTyp(s) -> ComponentTyp

Map a component-type name (case insensitive) onto the enum.
"""
function toComponentTyp(o::String)::ComponentTyp
  # the callers write the names in capitals, only another spelling is converted
  t = _component_typ(o)
  return t == UnknownC ? _component_typ(uppercase(o)) : t
end

function _component_typ(val::String)::ComponentTyp
  if val == "ACLINESEGMENT"
    return LineC
  elseif val == "BUS" || val == "BUSBARSECTION"
    return Busbarsection
  elseif val == "POWERTRANSFORMER" || val == "TRANSFORMER"
    return Trafo
  elseif val == "ASYNCHRONOUSMACHINE"
    return AsynchronousMachine
  elseif val == "SYNCHRONOUSMACHINE"
    return SynchronousMachine
  elseif val == "GENERATOR"
    return Generator
  elseif val == "LOAD"
    return Load
  elseif val == "EXTERNALNETWORKINJECTION"
    return ExternalNetworkInjection
  elseif val == "ENERGYCONSUMER"
    return EnergyConsumer
  elseif val == "SHUNT"
    return LinearShuntCompensator
  elseif val == "LINEARSHUNTCOMPENSATOR"
    return LinearShuntCompensator
  elseif val == "STATICVARCOMPENSATOR"
    return StaticVarCompensator
  elseif val == "NODE"
    return NodeC
  elseif val == "AUXBUS"
    return AuxBus
  elseif val == "BRANCH"
    return BranchC
  elseif val == "LINK" || val == "BUSLINK"
    return LinkC
  elseif val == "SYMMETRICALPHASESHIFTER"
    return SymmetricalPhaseShifterC
  elseif val == "POWERELECTRONICSCONNECTION"
    return PowerElectronicsConnection
  else
    return UnknownC
  end
end

"""
    getCompName(c) -> String

The reference name of the component.
"""
function getCompName(c::AbstractComponent)::String
  return c.cName
end

"""
    getCompID(c) -> String

The external (source-system) id of the component.
"""
function getCompID(c::AbstractComponent)::String
  return c.cID
end
