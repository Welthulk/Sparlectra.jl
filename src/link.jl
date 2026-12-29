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
# Date: 08.03.2026
# file: src/link.jl
# purpose: BusLink, an impedance-less bus-to-bus connection outside the YBUS
#          branch model, with status/flow/current setters used by
#          post-power-flow KCL allocation

"""
    BusLink

Topological, impedance-less connection between two buses. Bus links are not part
of the electrical branch model (YBUS). They are intended for post-power-flow KCL
allocation, e.g. busbar couplers / sectionalizers. `iMax_kA` is the permanent
current limit in kA, `nothing` without one.
"""
mutable struct BusLink <: AbstractComponent
  cID::String
  cName::String
  cTyp::ComponentTyp
  cVN::Float64
  linkIdx::Int
  fromBus::Int
  toBus::Int
  status::Int
  pFlow_MW::Union{Nothing,Float64}
  qFlow_MVar::Union{Nothing,Float64}
  iFrom_kA::Union{Nothing,Float64}
  iTo_kA::Union{Nothing,Float64}
  iMax_kA::Union{Nothing,Float64}

  function BusLink(; linkIdx::Int, fromBus::Int, toBus::Int, status::Int = 1, cID::String = string(linkIdx), cName::String = "Link_$(linkIdx)", cVN::Float64 = 1.0, iMax_kA::Union{Nothing,Real} = nothing)
    @assert fromBus != toBus "fromBus and toBus must differ"
    @assert status in (0, 1) "status must be 0 or 1"
    link = new(cID, cName, LinkC, cVN, linkIdx, fromBus, toBus, status, nothing, nothing, nothing, nothing, nothing)
    setLinkLimit!(link, iMax_kA)
    return link
  end

  function Base.show(io::IO, l::BusLink)
    print(io, "BusLink(")
    print(io, "ID=", l.cID, ", ")
    print(io, "Name=", l.cName, ", ")
    print(io, "Typ=", l.cTyp, ", ")
    print(io, "idx=", l.linkIdx, ", ")
    print(io, "from=", l.fromBus, ", ")
    print(io, "to=", l.toBus, ", ")
    print(io, "status=", l.status)
    if !isnothing(l.pFlow_MW)
      print(io, ", P=", l.pFlow_MW, " MW")
    end
    if !isnothing(l.qFlow_MVar)
      print(io, ", Q=", l.qFlow_MVar, " MVar")
    end
    if !isnothing(l.iFrom_kA)
      print(io, ", Ifrom=", l.iFrom_kA, " kA")
    end
    if !isnothing(l.iTo_kA)
      print(io, ", Ito=", l.iTo_kA, " kA")
    end
    if !isnothing(l.iMax_kA)
      print(io, ", Imax=", l.iMax_kA, " kA")
    end
    print(io, ")")
  end
end

"""
    setLinkStatus!(link, status)

Set the in-service status of a busbar link.
"""
function setLinkStatus!(link::BusLink, status::Int)
  @assert status in (0, 1) "status must be 0 or 1"
  link.status = status
end

"""
    setLinkLimit!(link, iMax_kA)

Set the permanent current limit of a busbar link in kA, `nothing` for none.
"""
function setLinkLimit!(link::BusLink, iMax_kA::Union{Nothing,Real})
  iMax_kA === nothing || (isfinite(iMax_kA) && iMax_kA > 0) || throw(ArgumentError("setLinkLimit!: the current limit of $(link.cName) must be positive, got $(iMax_kA) kA"))
  link.iMax_kA = iMax_kA === nothing ? nothing : Float64(iMax_kA)
  return nothing
end

"""
    linkLoading(link) -> Float64

Loading of a busbar link in percent of its current limit, from the larger end
current of the last solve; `NaN` for an open link and without a limit or a
solved flow.
"""
function linkLoading(link::BusLink)::Float64
  (link.status != 1 || link.iMax_kA === nothing || link.iFrom_kA === nothing || link.iTo_kA === nothing) && return NaN
  return 100.0 * max(link.iFrom_kA, link.iTo_kA) / link.iMax_kA
end

"""
    setLinkFlow!(link, pFlow_MW, qFlow_MVar)

Store the solved flow of a busbar link.
"""
function setLinkFlow!(link::BusLink, pFlow_MW::Float64, qFlow_MVar::Float64)
  link.pFlow_MW = pFlow_MW
  link.qFlow_MVar = qFlow_MVar
end

"""
    setLinkCurrent!(link, iFrom_kA, iTo_kA)

Store the solved end currents of a busbar link.
"""
function setLinkCurrent!(link::BusLink, iFrom_kA::Float64, iTo_kA::Float64)
  link.iFrom_kA = iFrom_kA
  link.iTo_kA = iTo_kA
end
