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
# file: src/prosumer.jl
# purpose: ProSumer component model with voltage-dependent Q(U)/P(U)
#          controllers, piecewise characteristics (linear, spline,
#          polynomial), and type/query helpers

"""
Supertype of the voltage-dependent prosumer controllers (Q(U), P(U)).
"""
abstract type AbstractVoltageDependentController end

"""
    VoltageCharacteristic(points; interpolation = :linear)

Characteristic `y = f(u)` of a Q(U) or P(U) controller, given by ordered
`(u, y)` points and an interpolation mode: `:linear` (straight segments),
`:spline` (natural cubic spline) or `:polynomial` (Newton form through the
points); `make_characteristic` builds one from engineering units. Outside
the point range, values are clamped to the edge points and the derivative
is `0.0`.
"""
struct VoltageCharacteristic
  points::Vector{Tuple{Float64,Float64}}
  interpolation::Symbol
  spline_second_derivatives::Vector{Float64}
  polynomial_nodes::Vector{Float64}
  polynomial_coefficients::Vector{Float64}

  function VoltageCharacteristic(points::Vector{Tuple{Float64,Float64}}; interpolation::Symbol = :linear)
    length(points) >= 2 || error("VoltageCharacteristic requires at least 2 points.")
    u_prev = points[1][1]
    for i in 2:length(points)
      u = points[i][1]
      u > u_prev || error("VoltageCharacteristic points must have strictly increasing voltage values.")
      u_prev = u
    end

    if interpolation === :linear
      return new(points, interpolation, Float64[], Float64[], Float64[])
    elseif interpolation === :spline
      if length(points) == 2
        return new(points, :linear, Float64[], Float64[], Float64[])
      end
      return new(points, interpolation, _natural_spline_second_derivatives(points), Float64[], Float64[])
    elseif interpolation === :polynomial
      if length(points) == 2
        return new(points, :linear, Float64[], Float64[], Float64[])
      end
      nodes, coeffs = _newton_polynomial_coefficients(points)
      return new(points, interpolation, Float64[], nodes, coeffs)
    else
      error("VoltageCharacteristic: unsupported interpolation $(interpolation). Use :linear, :spline, or :polynomial.")
    end
  end
end

function _natural_spline_second_derivatives(points::Vector{Tuple{Float64,Float64}})
  n = length(points)
  h = Vector{Float64}(undef, n - 1)
  for i in 1:(n-1)
    h[i] = points[i+1][1] - points[i][1]
  end

  lower = Vector{Float64}(undef, n - 3)
  diag = Vector{Float64}(undef, n - 2)
  upper = Vector{Float64}(undef, n - 3)
  rhs = Vector{Float64}(undef, n - 2)

  for i in 1:(n-2)
    him1 = h[i]
    hi = h[i+1]
    diag[i] = 2.0 * (him1 + hi)
    rhs[i] = 6.0 * (((points[i+2][2] - points[i+1][2]) / hi) - ((points[i+1][2] - points[i][2]) / him1))
    if i <= n - 3
      upper[i] = hi
      lower[i] = hi
    end
  end

  m = zeros(Float64, n)
  m[2:n-1] = Tridiagonal(lower, diag, upper) \ rhs
  return m
end

function _newton_polynomial_coefficients(points::Vector{Tuple{Float64,Float64}})
  n = length(points)
  nodes = [p[1] for p in points]
  coeffs = [p[2] for p in points]

  for j in 2:n
    for i in n:-1:j
      coeffs[i] = (coeffs[i] - coeffs[i-1]) / (nodes[i] - nodes[i-j+1])
    end
  end

  return nodes, coeffs
end

function _evaluate_newton_polynomial(nodes::Vector{Float64}, coeffs::Vector{Float64}, x::Float64)
  n = length(coeffs)
  value = coeffs[n]
  slope = 0.0

  for i in (n-1):-1:1
    slope = slope * (x - nodes[i]) + value
    value = value * (x - nodes[i]) + coeffs[i]
  end

  return value, slope
end

struct QUController <: AbstractVoltageDependentController
  characteristic::VoltageCharacteristic
  qmin_pu::Union{Nothing,Float64}
  qmax_pu::Union{Nothing,Float64}
end

struct PUController <: AbstractVoltageDependentController
  characteristic::VoltageCharacteristic
  pmin_pu::Union{Nothing,Float64}
  pmax_pu::Union{Nothing,Float64}
end

"""
Step-voltage regulation data of a prosumer: step size in per unit and the
number of steps below and above the neutral position.
"""
struct VoltageAdjustConfig
  vstep_pu::Float64
  tap_steps_down::Int
  tap_steps_up::Int
end

@inline _to_pu_power(value::Float64, sbase_MVA::Float64) = value / sbase_MVA
@inline _to_pu_voltage(value::Float64, vn_kV::Float64) = value / vn_kV

function _convert_power_limit_to_pu(name::String, value::Union{Nothing,Float64}, unit::Symbol, sbase_MVA::Union{Nothing,Float64})
  isnothing(value) && return nothing
  if unit === :pu
    return value
  elseif (unit === :MW) || (unit === :MVAr)
    isnothing(sbase_MVA) && error("$(name): sbase_MVA is required when using $(unit) limits.")
    return _to_pu_power(value, sbase_MVA)
  else
    error("$(name): unsupported unit $(unit). Use :pu, :MW, or :MVAr.")
  end
end

"""
    QUController(characteristic; qmin_pu=nothing, qmax_pu=nothing,
                 qmin_MVAr=nothing, qmax_MVAr=nothing, sbase_MVA=nothing)

Convenience constructor for `QUController` that accepts limits either in p.u. or in MVAr.
"""
function QUController(characteristic::VoltageCharacteristic; qmin_pu::Union{Nothing,Float64} = nothing, qmax_pu::Union{Nothing,Float64} = nothing, qmin_MVAr::Union{Nothing,Float64} = nothing, qmax_MVAr::Union{Nothing,Float64} = nothing, sbase_MVA::Union{Nothing,Float64} = nothing)
  (!isnothing(qmin_pu) && !isnothing(qmin_MVAr)) && error("QUController: specify either qmin_pu or qmin_MVAr, not both.")
  (!isnothing(qmax_pu) && !isnothing(qmax_MVAr)) && error("QUController: specify either qmax_pu or qmax_MVAr, not both.")
  qmin = isnothing(qmin_MVAr) ? qmin_pu : _convert_power_limit_to_pu("QUController", qmin_MVAr, :MVAr, sbase_MVA)
  qmax = isnothing(qmax_MVAr) ? qmax_pu : _convert_power_limit_to_pu("QUController", qmax_MVAr, :MVAr, sbase_MVA)
  return QUController(characteristic, qmin, qmax)
end

"""
    PUController(characteristic; pmin_pu=nothing, pmax_pu=nothing,
                 pmin_MW=nothing, pmax_MW=nothing, sbase_MVA=nothing)

Convenience constructor for `PUController` that accepts limits either in p.u. or in MW.
"""
function PUController(characteristic::VoltageCharacteristic; pmin_pu::Union{Nothing,Float64} = nothing, pmax_pu::Union{Nothing,Float64} = nothing, pmin_MW::Union{Nothing,Float64} = nothing, pmax_MW::Union{Nothing,Float64} = nothing, sbase_MVA::Union{Nothing,Float64} = nothing)
  (!isnothing(pmin_pu) && !isnothing(pmin_MW)) && error("PUController: specify either pmin_pu or pmin_MW, not both.")
  (!isnothing(pmax_pu) && !isnothing(pmax_MW)) && error("PUController: specify either pmax_pu or pmax_MW, not both.")
  pmin = isnothing(pmin_MW) ? pmin_pu : _convert_power_limit_to_pu("PUController", pmin_MW, :MW, sbase_MVA)
  pmax = isnothing(pmax_MW) ? pmax_pu : _convert_power_limit_to_pu("PUController", pmax_MW, :MW, sbase_MVA)
  return PUController(characteristic, pmin, pmax)
end

@inline function _apply_limits(value_pu::Float64, slope_pu::Float64, min_pu::Union{Nothing,Float64}, max_pu::Union{Nothing,Float64})
  if !isnothing(min_pu) && value_pu < min_pu
    return min_pu, 0.0
  end
  if !isnothing(max_pu) && value_pu > max_pu
    return max_pu, 0.0
  end
  return value_pu, slope_pu
end

"""
    evaluate_characteristic(ch, u_pu) -> (value, slope)

Evaluate piecewise linear characteristic at `u_pu`.

For interior breakpoints (turning points), the implementation uses the segment
found first during the left-to-right scan, i.e. the slope of the segment on
the left side of the breakpoint. Outside the point range, the value is clamped
and the returned slope is `0.0`.
"""
function evaluate_characteristic(ch::VoltageCharacteristic, u_pu::Float64)
  pts = ch.points
  u1 = pts[1][1]
  uN = pts[end][1]

  if u_pu <= u1
    return pts[1][2], 0.0
  elseif u_pu >= uN
    return pts[end][2], 0.0
  end

  if ch.interpolation === :polynomial
    return _evaluate_newton_polynomial(ch.polynomial_nodes, ch.polynomial_coefficients, u_pu)
  end

  for i in 1:(length(pts)-1)
    uk, yk = pts[i]
    uk1, yk1 = pts[i+1]
    if uk <= u_pu <= uk1
      if ch.interpolation === :spline
        h = uk1 - uk
        m = ch.spline_second_derivatives
        a = (uk1 - u_pu) / h
        b = (u_pu - uk) / h
        value = a * yk + b * yk1 + (((a^3 - a) * m[i] + (b^3 - b) * m[i+1]) * h^2 / 6.0)
        slope = (yk1 - yk) / h + (((-3.0 * a^2 + 1.0) * m[i] + (3.0 * b^2 - 1.0) * m[i+1]) * h / 6.0)
        return value, slope
      else
        slope = (yk1 - yk) / (uk1 - uk)
        value = yk + slope * (u_pu - uk)
        return value, slope
      end
    end
  end

  return pts[end][2], 0.0
end

"""
    evaluate_controller(ctrl, u_pu) -> Float64

Evaluate a voltage-dependent controller characteristic at the voltage
`u_pu` and return the controlled quantity (Q or P) it demands there.
"""
function evaluate_controller(ctrl::QUController, u_pu::Float64)
  value, slope = evaluate_characteristic(ctrl.characteristic, u_pu)
  return _apply_limits(value, slope, ctrl.qmin_pu, ctrl.qmax_pu)
end

function evaluate_controller(ctrl::PUController, u_pu::Float64)
  value, slope = evaluate_characteristic(ctrl.characteristic, u_pu)
  return _apply_limits(value, slope, ctrl.pmin_pu, ctrl.pmax_pu)
end

"""
    make_characteristic(points; voltage_unit=:pu, value_unit=:pu, vn_kV=nothing, sbase_MVA=nothing, interpolation=:linear)

Create a piecewise linear characteristic from points in p.u. or physical units.

- `voltage_unit = :pu` expects voltage in per-unit.
- `voltage_unit = :kV` expects voltage in kV and requires `vn_kV`.
- `value_unit = :pu` expects power output in per-unit.
- `value_unit = :MW` or `:MVAr` expects physical power values and requires `sbase_MVA`.
- `interpolation = :linear` uses piecewise linear interpolation.
- `interpolation = :spline` uses natural cubic spline interpolation through all points.
  If only two points are provided, linear interpolation is used automatically.
- `interpolation = :polynomial` uses one global polynomial through all points.
  If only two points are provided, linear interpolation is used automatically.
"""
function make_characteristic(points::Vector{Tuple{Float64,Float64}}; voltage_unit::Symbol = :pu, value_unit::Symbol = :pu, vn_kV::Union{Nothing,Float64} = nothing, sbase_MVA::Union{Nothing,Float64} = nothing, interpolation::Symbol = :linear)
  converted = Tuple{Float64,Float64}[]
  for (u, y) in points
    u_pu = if voltage_unit === :pu
      u
    elseif voltage_unit === :kV
      isnothing(vn_kV) && error("make_characteristic: vn_kV is required when voltage_unit=:kV.")
      _to_pu_voltage(u, vn_kV)
    else
      error("make_characteristic: unsupported voltage_unit $(voltage_unit). Use :pu or :kV.")
    end

    y_pu = if value_unit === :pu
      y
    elseif (value_unit === :MW) || (value_unit === :MVAr)
      isnothing(sbase_MVA) && error("make_characteristic: sbase_MVA is required when value_unit=$(value_unit).")
      _to_pu_power(y, sbase_MVA)
    else
      error("make_characteristic: unsupported value_unit $(value_unit). Use :pu, :MW, or :MVAr.")
    end
    push!(converted, (u_pu, y_pu))
  end
  return VoltageCharacteristic(converted; interpolation = interpolation)
end

"""
    GenCost(p, q = nothing)

Generator cost data of one generating unit in MATPOWER `mpc.gencost` form,
kept so a MATPOWER or SCF export writes it back unchanged. Sparlectra has no
OPF: no calculation reads it.

- `p::Vector{Float64}`: the active-power cost row: `MODEL`, `STARTUP`,
  `SHUTDOWN`, `NCOST`, then `NCOST` (x, y) points for model 1 (piecewise
  linear) or `NCOST` polynomial coefficients, highest order first, for
  model 2. Kept as read, trailing zero padding included.
- `q::Union{Nothing,Vector{Float64}}`: the reactive-power cost row in the same
  form, `nothing` when the case has none.

Throws `ArgumentError` when a row is not a valid model 1 or 2 row (see
`gencost_row_problem`).
"""
struct GenCost
  p::Vector{Float64}
  q::Union{Nothing,Vector{Float64}}
  function GenCost(p::AbstractVector{<:Real}, q::Union{Nothing,AbstractVector{<:Real}} = nothing)
    pv = validate_gencost_row(Float64.(collect(p)), "P cost row")
    qv = q === nothing ? nothing : validate_gencost_row(Float64.(collect(q)), "Q cost row")
    return new(pv, qv)
  end
end

"""
    gencost_row_problem(row) -> Union{Nothing,String}

What is wrong with one MATPOWER `gencost` row, or `nothing` for a valid one:
`MODEL` is 1 (piecewise linear) or 2 (polynomial), `NCOST` is a non-negative
integer (at least 2 points for model 1), the row holds the `2*NCOST`
(model 1) or `NCOST` (model 2) values after the four leading columns, and values
beyond them are zero padding.
"""
function gencost_row_problem(row::Vector{Float64})::Union{Nothing,String}
  length(row) >= 4 || return "at least 4 values (MODEL STARTUP SHUTDOWN NCOST), got $(length(row))"
  all(isfinite, row) || return "non-finite value"
  model = row[1]
  model in (1.0, 2.0) || return "MODEL must be 1 (piecewise linear) or 2 (polynomial), got $(model)"
  ncost = row[4]
  (isinteger(ncost) && ncost >= 0) || return "NCOST must be a non-negative integer, got $(ncost)"
  n = Int(ncost)
  model == 1.0 && n < 2 && return "a piecewise linear cost needs NCOST >= 2 points, got $(n)"
  needed = 4 + (model == 1.0 ? 2n : n)
  length(row) >= needed || return "MODEL $(Int(model)) with NCOST $(n) needs $(needed) values, got $(length(row))"
  all(iszero, @view row[(needed + 1):end]) || return "values beyond the $(needed) of MODEL $(Int(model)) with NCOST $(n) must be zero padding"
  return nothing
end

# the row unchanged, or an ArgumentError naming `label` and the problem
function validate_gencost_row(row::Vector{Float64}, label::AbstractString)::Vector{Float64}
  problem = gencost_row_problem(row)
  problem === nothing || throw(ArgumentError("gencost $(label): $(problem)."))
  return row
end

# Data type to describe producers and consumers
"""
    ProSumer

A mutable structure representing a prosumer in a power system. A prosumer is an entity that either produces or consumes power.

# Fields
- `comp::AbstractComponent`: The component of the prosumer.
- `busIdx::Int`: The index of the bus where the prosumer is connected.
- `pGen::Float64`: The active power generation of the prosumer.
- `qGen::Float64`: The reactive power generation of the prosumer.
- `pLoad::Float64`: The active power consumption of the prosumer.
- `qLoad::Float64`: The reactive power consumption of the prosumer.
- `status::Int`: The status of the prosumer. 1 = in service, 0 = out of service.
- `referencePri`: marker of the unit that holds the reference (slack) role; it
  stores a bus index, see `isSlack`.
- `referencePriority::Int`: reference priority with CGMES `referencePriority`
  semantics (0 = no preference, 1 = strongest, larger = weaker). It orders the
  units that may take over a reference: an AC island without one and the
  replacement of an outaged slack ([`ensureSlack!`](@ref)). Default 0.
- `gencost::Union{Nothing,GenCost}`: MATPOWER generator cost rows of a
  generating unit ([`GenCost`](@ref)), kept for the export; no calculation
  reads it. `nothing` when the source has none.
- `dynamics::Union{Nothing,DynamicData}`: dynamic parameters of the unit
  ([`DynamicData`](@ref)): inertia, damping, droop, reserves, unit type. No
  calculation reads them. `nothing` when the source has none.

# Constructors
- `ProSumer(comp::AbstractComponent, busIdx::Int, pGen::Float64, qGen::Float64, pLoad::Float64, qLoad::Float64, status::Int)`: Creates a new `ProSumer` instance.

# Methods
- `Base.show(io::IO, prosumer::ProSumer)`: Prints the `ProSumer` instance.

# Example
```julia
prosumer = ProSumer(comp, 1, 100.0, 50.0, 80.0, 40.0, 1)
```
"""
mutable struct ProSumer
  comp::AbstractComponent
  ratedS::Union{Nothing,Float64}
  ratedU::Union{Nothing,Float64}
  qPercent::Union{Nothing,Float64}
  pVal::Union{Nothing,Float64}
  qVal::Union{Nothing,Float64}
  maxP::Union{Nothing,Float64}
  minP::Union{Nothing,Float64}
  maxQ::Union{Nothing,Float64}
  minQ::Union{Nothing,Float64}
  ratedPowerFactor::Union{Nothing,Float64}
  referencePri::Union{Nothing,Integer}
  vm_pu::Union{Nothing,Float64}
  va_deg::Union{Nothing,Float64}
  vstep_pu::Union{Nothing,Float64}
  tap_steps_down::Union{Nothing,Int}
  tap_steps_up::Union{Nothing,Int}
  vset_adjust::Union{Nothing,VoltageAdjustConfig}
  isRegulated::Bool
  proSumptionType::ProSumptionType
  isAPUNode::Bool
  quController::Union{Nothing,QUController}
  puController::Union{Nothing,PUController}
  # Distributed-slack participation weight (issue #192): raw, un-normalized.
  # Filled by the importers (MATPOWER gen `APF`, CGMES `GeneratingUnit.normalPF`)
  # or set explicitly; `nothing` means "no factor known". Carrying the value has
  # NO effect on the power flow unless power_flow.distributed_slack selects the
  # `imported` mode: importing must never change results by itself.
  participationFactor::Union{Nothing,Float64}
  # Reference priority (0.30.2), CGMES `referencePriority` semantics: 0 = no
  # stated preference, 1 = the strongest candidate, larger = weaker. It is a
  # RANK, not a marker: `referencePri` above holds the bus index of the unit
  # that IS the reference, this field orders the units that may BECOME one
  # (an island without a reference, the replacement of an outaged slack).
  # Imported from MATPOWER type 3 (1) and CGMES, written by SCF and CGMES.
  referencePriority::Int
  # MATPOWER mpc.gencost rows of this unit (0.30.3, #471): carried for the
  # MATPOWER and SCF export only, never read by a calculation (no OPF)
  gencost::Union{Nothing,GenCost}
  # dynamic parameters (#506 part 1): filled by SCF and the CGMES DY import,
  # never read by a calculation; the CGMES island slack choice reads the
  # unit type only. An adapter without such data leaves it at nothing.
  dynamics::Union{Nothing,DynamicData}
  qGenRepl::Union{Nothing,Float64}
  pRes::Union{Nothing,Float64}
  qRes::Union{Nothing,Float64}

  function ProSumer(;
    vn_kv::Float64,
    busIdx::Int,
    oID::Int,
    type::ProSumptionType,
    ratedS::Union{Nothing,Float64} = nothing,
    ratedU::Union{Nothing,Float64} = nothing,
    qPercent::Union{Nothing,Float64} = nothing,
    p::Union{Nothing,Float64} = nothing,
    q::Union{Nothing,Float64} = nothing,
    maxP::Union{Nothing,Float64} = nothing,
    minP::Union{Nothing,Float64} = nothing,
    maxQ::Union{Nothing,Float64} = nothing,
    minQ::Union{Nothing,Float64} = nothing,
    ratedPowerFactor::Union{Nothing,Float64} = nothing,
    referencePri::Union{Nothing,Integer} = nothing,
    vm_pu::Union{Nothing,Float64} = nothing,
    va_deg::Union{Nothing,Float64} = nothing,
    vstep_pu::Union{Nothing,Float64} = nothing,
    tap_steps_down::Union{Nothing,Int} = nothing,
    tap_steps_up::Union{Nothing,Int} = nothing,
    vset_adjust::Union{Nothing,VoltageAdjustConfig} = nothing,
    isRegulated::Bool = false,
    isAPUNode::Bool = false,
    quController::Union{Nothing,QUController} = nothing,
    puController::Union{Nothing,PUController} = nothing,
    participationFactor::Union{Nothing,Float64} = nothing,
    referencePriority::Integer = 0,
    gencost::Union{Nothing,GenCost} = nothing,
    dynamics::Union{Nothing,DynamicData} = nothing,
  )
    referencePriority >= 0 || throw(ArgumentError("ProSumer: referencePriority must be >= 0 (0 = no preference, 1 = strongest), got $(referencePriority)"))
    if participationFactor !== nothing
      (isfinite(participationFactor) && participationFactor >= 0.0) || throw(ArgumentError("ProSumer: participationFactor must be finite and >= 0, got $(participationFactor)"))
    end
    comp = getProSumPGMComp(vn_kv, busIdx, isGenerator(type), oID)

    if isnothing(vm_pu)
      vm_pu = 1.0
    end

    if isnothing(va_deg)
      va_deg = 0.0
    end

    new(comp, ratedS, ratedU, qPercent, p, q, maxP, minP, maxQ, minQ, ratedPowerFactor, referencePri, vm_pu, va_deg, vstep_pu, tap_steps_down, tap_steps_up, vset_adjust, isRegulated, type, isAPUNode, quController, puController, participationFactor, Int(referencePriority), gencost, dynamics, nothing, nothing, nothing)
  end

  function Base.show(io::IO, prosumption::ProSumer)
    print(io, "ProSumption( ")
    print(io, prosumption.comp, ", ")

    if (!isnothing(prosumption.ratedS))
      print(io, "ratedS: ", prosumption.ratedS, " MVA, ")
    end

    if (!isnothing(prosumption.ratedU))
      print(io, "ratedU: ", prosumption.ratedU, " kV, ")
    end

    if (!isnothing(prosumption.qPercent))
      print(io, "qPercent: ", prosumption.qPercent, " %, ")
    end

    if (!isnothing(prosumption.pVal))
      print(io, "pVal: ", prosumption.pVal, " MW, ")
    end

    if (!isnothing(prosumption.qVal))
      print(io, "qVal: ", prosumption.qVal, " MVar, ")
    end

    if (!isnothing(prosumption.maxP))
      print(io, "maxP: ", prosumption.maxP, " MW, ")
    end

    if (!isnothing(prosumption.minP))
      print(io, "minP: ", prosumption.minP, " MW, ")
    end

    if (!isnothing(prosumption.maxQ))
      print(io, "maxQ: ", prosumption.maxQ, " MVar, ")
    end

    if (!isnothing(prosumption.minQ))
      print(io, "minQ: ", prosumption.minQ, " MVar, ")
    end

    if (!isnothing(prosumption.ratedPowerFactor))
      print(io, "ratedPowerFactor: ", prosumption.ratedPowerFactor, ", ")
    end

    if (!isnothing(prosumption.referencePri))
      print(io, "referencePri: ", prosumption.referencePri, ", ")
    end

    if prosumption.referencePriority > 0
      print(io, "referencePriority: ", prosumption.referencePriority, ", ")
    end

    if (!isnothing(prosumption.vm_pu))
      print(io, "vm_pu: ", prosumption.vm_pu, ", ")
    end

    if (!isnothing(prosumption.va_deg))
      print(io, "va_deg: ", prosumption.va_deg, ", ")
    end
    if (!isnothing(prosumption.vstep_pu))
      print(io, "vstep_pu: ", prosumption.vstep_pu, ", ")
    end
    if (!isnothing(prosumption.tap_steps_down))
      print(io, "tap_steps_down: ", prosumption.tap_steps_down, ", ")
    end
    if (!isnothing(prosumption.tap_steps_up))
      print(io, "tap_steps_up: ", prosumption.tap_steps_up, ", ")
    end
    if !isnothing(prosumption.vset_adjust)
      print(io, "vset_adjust: ", prosumption.vset_adjust, ", ")
    end
    if prosumption.isRegulated
      print(io, "isRegulated: true, ")
    end
    if !isnothing(prosumption.quController)
      print(io, "quController: yes, ")
    end
    if !isnothing(prosumption.puController)
      print(io, "puController: yes, ")
    end
    if !isnothing(prosumption.dynamics)
      print(io, "dynamics: ", dynamic_unit_type_name(prosumption.dynamics.unit_type), ", ")
    end

    if (!isnothing(prosumption.qGenRepl))
      print(io, "qGenRepl: ", prosumption.qGenRepl, ", ")
    end

    if (!isnothing(prosumption.pRes))
      print(io, "pRes: ", prosumption.pRes, " MW, ")
    end
    if (!isnothing(prosumption.qRes))
      print(io, "qRes: ", prosumption.qRes, " MVar, ")
    end

    print(io, "proSumptionType: ", prosumption.proSumptionType, ")")
  end
end

"""
    setPQResult!(ps, p, q)

Store the solved injection of the machine (MW/MVar) as its result fields.
"""
function setPQResult!(ps::ProSumer, p::Float64, q::Float64)
  ps.pRes = p
  ps.qRes = q
end

"""
    getPosumerBusIndex(ps) -> Int

The bus index a prosumer is attached to.
"""
function getPosumerBusIndex(ps::ProSumer)::Int
  # the component behind a function barrier: read through the abstract
  # field, its bus fields were boxed on every call (Q-limit handling calls
  # this per unit and iteration)
  return _component_bus_index(ps.comp)
end

function _component_bus_index(c)::Int
  if hasproperty(c, :cFrom_bus) && getfield(c, :cFrom_bus) !== nothing
    return Int(getfield(c, :cFrom_bus))
  elseif hasproperty(c, :cTo_bus) && getfield(c, :cTo_bus) !== nothing
    return Int(getfield(c, :cTo_bus))
  end
  error("ProSumer: cannot determine bus index (component has neither :cFrom_bus nor :cTo_bus).")
end

"""
    isAPUNode(o) -> Bool

Whether the prosumer marks its bus as an active-power/voltage (APU) node.
"""
function isAPUNode(o::ProSumer)
  return o.isAPUNode
end

"""
    isGenerator(x) -> Bool

Whether a prosumer (or prosumption type) injects power, as opposed to
consuming it.
"""
function isGenerator(c::Sparlectra.ProSumptionType)::Bool
  if c == Injection
    return true
  else
    return false
  end
end # isGenerator

function isGenerator(o::ProSumer)::Bool
  return isGenerator(o.proSumptionType)
end # isGenerator

"""
    has_qu_controller(ps) -> Bool

Whether the prosumer carries a Q(U) controller.
"""
@inline has_qu_controller(ps::ProSumer)::Bool = !isnothing(ps.quController)
"""
    has_pu_controller(ps) -> Bool

Whether the prosumer carries a P(U) controller.
"""
@inline has_pu_controller(ps::ProSumer)::Bool = !isnothing(ps.puController)

function getProSumPGMComp(Vn::Float64, from::Int, isGen::Bool, id::Int)
  cTyp = isGen ? Generator : Load
  cName = isGen ? _join_name("Gen_", convert(Int, trunc(Vn))) : _join_name("Ld_", _tenth_string(Vn))
  cID = _join_name("#", cName, "\\_", from, "\\_#", id)
  return ImpPGMComp(cID, cName, cTyp, Vn, from, from)
end

"""
    setQGenReplacement!(o, q)

Fix the machine's reactive output at `q` after a Q-limit switch.
"""
function setQGenReplacement!(o::ProSumer, q::Float64)
  o.qGenRepl = q
end

"""
    getQGenReplacement(o) -> Union{Nothing,Float64}

The reactive output a Q-limit switch fixed for this machine, `nothing`
while it regulates freely.
"""
function getQGenReplacement(o::ProSumer)::Union{Nothing,Float64}
  return o.qGenRepl
end

"""
    updatePQ!(o, p, q)

Update the specified P/Q of the prosumer; `nothing` leaves a value as is.
"""
function updatePQ!(o::ProSumer, p::Union{Nothing,Float64}, q::Union{Nothing,Float64})
  if !isnothing(p)
    o.pVal = p
  end
  if !isnothing(q)
    o.qVal = q
  end
end

"""
    isSlack(o) -> Bool

Whether this prosumer carries the reference (slack) role.
"""
function isSlack(o::ProSumer)
  if !isnothing(o.referencePri) && o.referencePri > 0
    return true
  else
    return false
  end
end

"""
    isRegulating(o) -> Bool

Whether the machine takes part in voltage regulation: it is marked
regulated or carries a step/tap voltage controller.
"""
function isRegulating(o::ProSumer)::Bool
  has_controller = !isnothing(o.vset_adjust) || !isnothing(o.vstep_pu) || !isnothing(o.tap_steps_down) || !isnothing(o.tap_steps_up)
  return o.isRegulated || has_controller
end

"""
    toProSumptionType(t) -> ProSumptionType

Map a component type (Generator, EnergyConsumer, ...) onto the coarse
Injection/Consumption class.
"""
function toProSumptionType(o::ComponentTyp)::ProSumptionType
  if o == Generator || o == ExternalNetworkInjection || o == SynchronousMachine || o == StaticVarCompensator || o == PowerElectronicsConnection
    return Injection
  elseif o == AsynchronousMachine || o == Load || o == EnergyConsumer
    return Consumption
  else
    return UnknownP
  end
end

function toProSumptionType(o::String)::ProSumptionType
  t = _prosumption_type(o)
  return t == UnknownP ? _prosumption_type(uppercase(o)) : t
end

function _prosumption_type(val::String)::ProSumptionType
  if val == "GENERATOR" || val == "EXTERNALNETWORKINJECTION" || val == "SYNCHRONOUSMACHINE" || val == "STATICVARCOMPENSATOR" || val == "POWERELECTRONICSCONNECTION"
    return Injection
  elseif val == "ASYNCHRONOUSMACHINE" || val == "LOAD" || val == "ENERGYCONSUMER"
    return Consumption
  else
    return UnknownP
  end
end

function toString(o::ProSumptionType)::String
  if o == Injection
    return "Injection"
  elseif o == Consumption
    return "Consumption"
  else
    return "UnknownP"
  end
end
