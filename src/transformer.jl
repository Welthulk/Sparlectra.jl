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
# file: src/transformer.jl
# purpose: power transformer models: windings, ratio and phase tap changers,
#          R/X/G/B calculation from nameplate data, and 2WT/3WT construction
#          helpers


"""
Nameplate model parameters of a transformer (short-circuit voltage, copper
and iron losses, no-load current) used to derive the PI-model impedances.
"""
mutable struct TransformerModelParameters
  sn_MVA::Float64 # PGM-Parameter sn in VA
  vk_percent::Float64 # PGM-Parameter sn in percent  
  pk_kW::Union{Nothing,Float64} # PGM-Parameter sn in W
  i0_percent::Float64 # PGM-Parameter sn in A
  p0_kW::Float64 # PGM-Parameter sn in W
  vkr_percent::Union{Nothing,Float64} # real Part of the short-circuit voltage in percent of the rated voltage, nothing = not given

  function TransformerModelParameters(; sn_MVA::Float64, vk_percent::Float64, vkr_percent::Union{Nothing,Float64} = nothing, pk_kW::Union{Nothing,Float64} = nothing, i0_percent::Float64, p0_kW::Float64)
    @assert sn_MVA > 0.0 "sn_mva must be > 0.0"
    @assert vk_percent > 0.0 "uk_percent must be > 0.0"
    @assert !(pk_kW === nothing && vkr_percent === nothing) "At least one of the parameters pk_kW or vkr_percent must be set"

    new(sn_MVA, vk_percent, pk_kW, i0_percent, p0_kW, vkr_percent)
  end

  function Base.show(io::IO, x::TransformerModelParameters)
    print(io, "TransformerModelParameters(")
    print(io, "sn_MVA=$(x.sn_MVA), ")
    print(io, "vk_percent=$(x.vk_percent), ")
    print(io, "pk_kW=$(x.pk_kW), ")
    print(io, "i0_percent=$(x.i0_percent), ")
    print(io, "p0_kW=$(x.p0_kW)")
    if !isnothing(x.vkr_percent)
      print(io, ", vkr_percent=$(x.vkr_percent)")
    end
    print(io, ")")
  end
end


"""
    calcTransformerRXGB(Vn_kV, modelData) -> (rk, xk, gm, bm)

The series resistance and reactance in ohm and the magnetizing conductance
and susceptance in siemens of a winding from its nameplate data, referred
to `Vn_kV`: `z_k = v_k/100 * Vn^2/S_n`, `r_k = v_kr/100 * Vn^2/S_n` (or from
the short-circuit loss, `r_k = P_k * Vn^2/S_n^2`), `x_k = sqrt(z_k^2 - r_k^2)`,
`g_m = P_fe/Vn^2`, `b_m = -sqrt((i_0/100 * S_n/Vn^2)^2 - g_m^2)` (inductive,
hence negative). `P_k`, `P_fe` in kW, `Vn` in kV, `S_n` in MVA; the unit
factors are applied here. Without `vkr_percent` and `pk_kW` the winding is
lossless (`r_k = 0`); without `p0_kW` or `i0_percent` there is no
magnetizing branch. A no-load current too small for the iron loss
(`|Y_m| < g_m`) leaves `b_m = 0` with a warning naming the winding data.
"""
function calcTransformerRXGB(Vn_kV::Float64, modelData::TransformerModelParameters)::Tuple{Float64,Float64,Float64,Float64}
  z_base = Vn_kV^2 / modelData.sn_MVA
  # short-circuit impedance
  zk = modelData.vk_percent * 1e-2 * z_base

  # resistance: from the real part of the short-circuit voltage, else from
  # the short-circuit loss r_k = P_k U^2 / S^2 (kW * kV^2 / MVA^2 = 1e-3 ohm),
  # else lossless
  if !isnothing(modelData.vkr_percent) && modelData.vkr_percent > 0.0
    rk = modelData.vkr_percent * 1e-2 * z_base
  elseif !isnothing(modelData.pk_kW) && modelData.pk_kW > 0.0
    rk = (Vn_kV^2 / modelData.sn_MVA^2) * modelData.pk_kW * 1e-3
  else
    rk = 0.0
  end

  # reactance
  xk = 0.0
  if rk < zk
    xk = sqrt(zk^2 - rk^2)
  else
    @warn "rk >= zk, xk is set to 0.0"
  end

  # magnetizing branch: g_m = P_fe / U^2 (kW / kV^2 = 1e-3 S), |Y_m| = I_0 / U
  # = i_0/100 * S_n / U^2 (MVA / kV^2 = S), b_m the remaining part, inductive
  if !isnothing(modelData.p0_kW) && modelData.p0_kW > 0.0 && !isnothing(modelData.i0_percent) && modelData.i0_percent > 0.0
    v_quad = Vn_kV^2
    gm = modelData.p0_kW * 1e-3 / v_quad
    Yabs = modelData.i0_percent * 1e-2 * modelData.sn_MVA / v_quad
    if Yabs >= gm
      bm = -sqrt(Yabs^2 - gm^2)
    else
      # the expected failure: a no-load current that cannot even carry the
      # iron loss (inconsistent nameplate); the conductance stays, the
      # susceptance cannot be derived
      @warn "transformer nameplate: no-load current i0 = $(modelData.i0_percent) % gives |Y_m| = $(Yabs) S below the iron-loss conductance $(gm) S (P_fe = $(modelData.p0_kW) kW at $(Vn_kV) kV); magnetizing susceptance set to 0"
      bm = 0.0
    end
  else
    gm = 0.0
    bm = 0.0
  end

  return (rk, xk, gm, bm)
end
"""
    AbstractTapChangerModel

Supertype for tap-changer model structs attached to a `PowerTransformerWinding`
(`PowerTransformerTaps` for the ratio-tap-changer case; further variants, e.g.
a CGMES-style phase-tap-changer model, are staged separately). See
`docs/src/branchmodel.md` for the overall layering.
"""
abstract type AbstractTapChangerModel end

"""
    PowerTransformerTaps

A mutable structure representing the tap settings of a power transformer.

# Fields
- `step::Int`: The actual step/position.
- `lowStep::Int`: The lowest step/position.
- `highStep::Int`: The highest step/position.
- `neutralStep::Int`: The neutral step/position.
- `voltageIncrement_kV::Float64`: The voltage increment per step in kV.
- `neutralU::Float64`: The voltage at the neutral step, usually equal to the rated voltage of the transformer end, but can deviate.
- `neutralU_ratio::Float64`: The ratio of the neutral voltage to the rated voltage.
- `tapStepPercent::Float64`: The percentage change in voltage per step.
- `tapSign::Integer`: The direction of the tap changer, 1 for increasing voltage with increasing step, -1 for decreasing.
- `convention::Symbol`: The ratio-tap correction convention. Only `:neutral_relative` is currently supported: the [`calcRatioTapCorrection`](@ref) factor multiplies the winding ratio in the resolver that drives the branch (`resolve_winding_taps`, `ratio * corr`); `calcTransformerRatio` divides by it (`ratio / corr`).

# Constructors
- `PowerTransformerTaps(; Vn_kV::Float64, step::Int, lowStep::Int, highStep::Int, neutralStep::Int, voltageIncrement_kV::Float64, neutralU::Union{Nothing,Float64} = nothing, neutralU_ratio::Union{Nothing,Float64} = nothing, convention::Symbol = :neutral_relative)`: Creates a new `PowerTransformerTaps` instance.

# Methods
- `Base.show(io::IO, x::PowerTransformerTaps)`: Prints the `PowerTransformerTaps` instance.
"""
mutable struct PowerTransformerTaps <: AbstractTapChangerModel
  step::Int                          # actual step/position
  lowStep::Int                       # cim:TapChanger.lowStep
  highStep::Int                      # cim:TapChanger.highStep
  neutralStep::Int                   # cim:TapChanger.neutralStep #
  voltageIncrement_kV::Float64       # cim:RatioTapChanger.stepVoltageIncrement in kV

  neutralU::Float64                  # cim:TapChanger.neutralU, usually = ratedU of the transformer end, but can deviate
  neutralU_ratio::Float64
  tapStepPercent::Float64
  tapSign::Integer
  convention::Symbol                 # ratio-tap correction convention, see docs/src/branchmodel.md

  function PowerTransformerTaps(;
    Vn_kV::Float64,
    step::Int,
    lowStep::Int,
    highStep::Int,
    neutralStep::Int,
    voltageIncrement_kV::Float64,
    neutralU::Union{Nothing,Float64} = nothing,
    neutralU_ratio::Union{Nothing,Float64} = nothing,
    convention::Symbol = :neutral_relative,
  )
    @assert Vn_kV > 0.0 "Vn_kV must be > 0.0"
    @assert highStep != lowStep "tap high position equals low position $(highStep) = $(lowStep)"
    convention == :neutral_relative || throw(ArgumentError("PowerTransformerTaps: unsupported convention=$(convention). Allowed values: :neutral_relative."))

    tapStepPercent = 0.0
    if voltageIncrement_kV != 0.0
      tapStepPercent = (voltageIncrement_kV / Vn_kV) * 100.0
    end

    if isnothing(neutralU)
      neutralU_ratio = isnothing(neutralU_ratio) ? 1.0 : neutralU_ratio
      neutralU = neutralU_ratio * Vn_kV
    elseif isnothing(neutralU_ratio)
      neutralU_ratio = neutralU / Vn_kV
    end
    tapSign = (highStep > lowStep) ? 1 : -1
    new(step, lowStep, highStep, neutralStep, voltageIncrement_kV, neutralU, neutralU_ratio, tapStepPercent, tapSign, convention)
  end

  function Base.show(io::IO, x::PowerTransformerTaps)
    print(io, "PowerTransformerTaps(")
    print(io, "step=$(x.step), ")
    print(io, "lowStep=$(x.lowStep), ")
    print(io, "highStep=$(x.highStep), ")
    print(io, "neutralStep=$(x.neutralStep), ")
    print(io, "voltageIncrement_kV=$(x.voltageIncrement_kV), ")
    print(io, "neutralU=$(x.neutralU), ")
    print(io, "neutralU_ratio=$(x.neutralU_ratio), ")
    print(io, "tapStepPercent=$(x.tapStepPercent), ")
    print(io, "convention=$(x.convention) ")
    print(io, ")")
  end
end

"""
    TapTablePoint

An immutable row of a tabular phase-tap-changer characteristic
(cim:PhaseTapChangerTablePoint / cim:TapChangerTablePoint): `step` maps to
`ratio`/`angle_deg` (and optionally `x_pu`), overriding formula-based
reconstruction whenever present on a [`PhaseTapChangerModel`](@ref).

# Fields
- `step::Int`: cim:TapChangerTablePoint.step.
- `ratio::Float64`: effective off-nominal ratio at this step, cim:TapChangerTablePoint.ratio.
- `angle_deg::Float64`: effective phase shift in degrees at this step, cim:TapChangerTablePoint.angle.
- `x_pu::Union{Nothing,Float64}`: series reactance in per unit at this step, cim:TapChangerTablePoint.x; `nothing` if not provided.

# Constructors
- `TapTablePoint(; step::Int, ratio::Float64, angle_deg::Float64, x_pu::Union{Nothing,Float64} = nothing)`: Creates a new `TapTablePoint` instance.
"""
struct TapTablePoint
  step::Int
  ratio::Float64
  angle_deg::Float64
  x_pu::Union{Nothing,Float64}

  TapTablePoint(; step::Int, ratio::Float64, angle_deg::Float64, x_pu::Union{Nothing,Float64} = nothing) = new(step, ratio, angle_deg, x_pu)
end

"""
    PhaseTapChangerModel

A mutable structure representing a CGMES-style phase-tap-changer (PST) model,
data only: the CGMES formulas are implemented in `equicircuit.jl`
(`calcPhaseTapFraction`, `calcPhaseTapAngleRatio`, `calcPhaseTapReactance`,
`calcPhaseTapTable`). See `docs/src/branchmodel.md`.

# Fields
- `kind::Symbol`: `:symmetrical`, `:asymmetrical`, or `:tabular`.
- `step::Int`: The actual step/position.
- `lowStep::Int`: The lowest step/position (auto-derived from `table` for `:tabular` if omitted).
- `highStep::Int`: The highest step/position (auto-derived from `table` for `:tabular` if omitted).
- `neutralStep::Int`: The neutral step/position; for `:tabular` it must be a step present in `table`.
- `voltage_step_increment::Union{Nothing,Float64}`: `u`, per step, in per unit of rated voltage (cim:PhaseTapChangerNonLinear.voltageStepIncrement); must be `nothing` for `:tabular`.
- `step_phase_shift_increment::Union{Nothing,Float64}`: Degrees per step for linear models (cim:PhaseTapChangerLinear.stepPhaseShiftIncrement).
- `winding_connection_angle_deg::Union{Nothing,Float64}`: `ψ`, required for `:asymmetrical` (cim:PhaseTapChangerAsymmetrical.windingConnectionAngle). A quadrature booster is `:asymmetrical` with `ψ = 90°`. Must be `nothing` for `:tabular`.
- `x_min::Union{Nothing,Float64}`: `X(0)` in per unit; must be `nothing` for `:tabular`.
- `x_max::Union{Nothing,Float64}`: `X(αmax)` in per unit; must be `nothing` for `:tabular`.
- `convention::Symbol`: sign/reciprocal convention forwarded to `calcSkewAngleTap` for `:asymmetrical` models, and used to reconstruct the regulating vector for `:tabular` models; default `:reciprocal_from_side`.
- `table::Union{Nothing,Vector{TapTablePoint}}`: required, non-empty, strictly ascending/unique-by-`step` for `:tabular`; must be `nothing` otherwise. The table is the single source of truth whenever present: no formula reconstruction and no interpolation between steps.

# Constructors
- `PhaseTapChangerModel(; kind::Symbol, step::Int, lowStep::Union{Nothing,Int} = nothing, highStep::Union{Nothing,Int} = nothing, neutralStep::Int, voltage_step_increment::Union{Nothing,Float64} = nothing, step_phase_shift_increment::Union{Nothing,Float64} = nothing, winding_connection_angle_deg::Union{Nothing,Float64} = nothing, x_min::Union{Nothing,Float64} = nothing, x_max::Union{Nothing,Float64} = nothing, convention::Symbol = :reciprocal_from_side, table::Union{Nothing,Vector{TapTablePoint}} = nothing)`: Creates a new `PhaseTapChangerModel` instance. `lowStep`/`highStep` are required for `:symmetrical`/`:asymmetrical`; for `:tabular` they are derived from `table` when omitted, and validated against it otherwise.

# Methods
- `Base.show(io::IO, x::PhaseTapChangerModel)`: Prints the `PhaseTapChangerModel` instance.
"""
mutable struct PhaseTapChangerModel <: AbstractTapChangerModel
  kind::Symbol
  step::Int
  lowStep::Int
  highStep::Int
  neutralStep::Int
  voltage_step_increment::Union{Nothing,Float64}
  step_phase_shift_increment::Union{Nothing,Float64}
  winding_connection_angle_deg::Union{Nothing,Float64}
  x_min::Union{Nothing,Float64}
  x_max::Union{Nothing,Float64}
  convention::Symbol
  table::Union{Nothing,Vector{TapTablePoint}}

  function PhaseTapChangerModel(;
    kind::Symbol,
    step::Int,
    lowStep::Union{Nothing,Int} = nothing,
    highStep::Union{Nothing,Int} = nothing,
    neutralStep::Int,
    voltage_step_increment::Union{Nothing,Float64} = nothing,
    step_phase_shift_increment::Union{Nothing,Float64} = nothing,
    winding_connection_angle_deg::Union{Nothing,Float64} = nothing,
    x_min::Union{Nothing,Float64} = nothing,
    x_max::Union{Nothing,Float64} = nothing,
    convention::Symbol = :reciprocal_from_side,
    table::Union{Nothing,Vector{TapTablePoint}} = nothing,
  )
    kind in (:symmetrical, :asymmetrical, :tabular) || throw(ArgumentError("PhaseTapChangerModel: unsupported kind=$(kind). Allowed values: :symmetrical, :asymmetrical, :tabular."))

    if kind === :tabular
      isnothing(table) && throw(ArgumentError("PhaseTapChangerModel: kind=:tabular requires a table."))
      isempty(table) && throw(ArgumentError("PhaseTapChangerModel: kind=:tabular requires a non-empty table."))
      steps = [p.step for p in table]
      for i in axes(steps, 1)[1:end-1]
        steps[i] < steps[i + 1] || throw(ArgumentError("PhaseTapChangerModel: table steps must be strictly ascending and unique (got $(steps))."))
      end
      isnothing(voltage_step_increment) || throw(ArgumentError("PhaseTapChangerModel: kind=:tabular must not set voltage_step_increment (the table is the single source of truth)."))
      isnothing(winding_connection_angle_deg) || throw(ArgumentError("PhaseTapChangerModel: kind=:tabular must not set winding_connection_angle_deg (the table is the single source of truth)."))
      isnothing(x_min) || throw(ArgumentError("PhaseTapChangerModel: kind=:tabular must not set x_min (the table is the single source of truth)."))
      isnothing(x_max) || throw(ArgumentError("PhaseTapChangerModel: kind=:tabular must not set x_max (the table is the single source of truth)."))
      derivedLowStep = first(steps)
      derivedHighStep = last(steps)
      lowStep = isnothing(lowStep) ? derivedLowStep : lowStep
      highStep = isnothing(highStep) ? derivedHighStep : highStep
      lowStep == derivedLowStep || throw(ArgumentError("PhaseTapChangerModel: lowStep=$(lowStep) inconsistent with table (first step=$(derivedLowStep))."))
      highStep == derivedHighStep || throw(ArgumentError("PhaseTapChangerModel: highStep=$(highStep) inconsistent with table (last step=$(derivedHighStep))."))
      neutralStep in steps || throw(ArgumentError("PhaseTapChangerModel: neutralStep=$(neutralStep) is not a step present in table."))
    else
      isnothing(table) || throw(ArgumentError("PhaseTapChangerModel: kind=$(kind) must not set a table (table models require kind=:tabular)."))
      kind === :asymmetrical && isnothing(winding_connection_angle_deg) && throw(ArgumentError("PhaseTapChangerModel: kind=:asymmetrical requires winding_connection_angle_deg."))
      isnothing(lowStep) && throw(ArgumentError("PhaseTapChangerModel: lowStep is required for kind=$(kind)."))
      isnothing(highStep) && throw(ArgumentError("PhaseTapChangerModel: highStep is required for kind=$(kind)."))
      lowStep <= highStep || throw(ArgumentError("PhaseTapChangerModel: lowStep must be <= highStep ($(lowStep) > $(highStep))."))
    end
    new(kind, step, lowStep, highStep, neutralStep, voltage_step_increment, step_phase_shift_increment, winding_connection_angle_deg, x_min, x_max, convention, table)
  end

  function Base.show(io::IO, x::PhaseTapChangerModel)
    print(io, "PhaseTapChangerModel(")
    print(io, "kind=$(x.kind), ")
    print(io, "step=$(x.step), ")
    print(io, "lowStep=$(x.lowStep), ")
    print(io, "highStep=$(x.highStep), ")
    print(io, "neutralStep=$(x.neutralStep), ")
    if x.kind === :tabular
      print(io, "table=$(length(x.table)) points, ")
    end
    print(io, "convention=$(x.convention) ")
    print(io, ")")
  end
end

"""
    PowerTransformerControl

Transformer outer-loop transformer controller channel.
"""
mutable struct PowerTransformerControl <: AbstractOuterController
  trafo::String
  # master/slave group (#322): follower transformer ids that mirror this
  # controller's ratio moves step-synchronously; empty for a single unit
  followers::Vector{String}
  mode::Symbol
  target_bus::Union{Nothing,String}
  target_branch::Union{Nothing,Tuple{String,String}}
  target_vm_pu::Union{Nothing,Float64}
  p_target_mw::Union{Nothing,Float64}
  q_target_mvar::Union{Nothing,Float64}
  control_ratio::Bool
  control_phase::Bool
  is_discrete::Bool
  deadband_vm_pu::Float64
  deadband_p_mw::Float64
  voltage_error_metric::Symbol
  max_outer_iters::Int
  enabled::Bool
  # rank in the outer loop, 0 acts first (control_priority)
  priority::Int
  # dead time of a sequential QSTS run: evaluated, proposes nothing, holds
  # the larger ranks while out of band and not at its limit (run_control!)
  locked::Bool
  # control range of the ratio tap inside the branch's tap_min/tap_max;
  # nothing on a side means the physical limit (_tap_control_range)
  tap_min::Union{Nothing,Float64}
  tap_max::Union{Nothing,Float64}
  converged::Bool
  at_limit::Bool
  status::Symbol
  achieved_vm_pu::Union{Nothing,Float64}
  achieved_p_mw::Union{Nothing,Float64}
  outer_iters::Int
end

function PowerTransformerControl(; trafo::String, followers::Vector{String} = String[], mode::Symbol, target_bus::Union{Nothing,String} = nothing, target_branch::Union{Nothing,Tuple{String,String}} = nothing,
  target_vm_pu::Union{Nothing,Float64} = nothing, p_target_mw::Union{Nothing,Float64} = nothing, q_target_mvar::Union{Nothing,Float64} = nothing,
  control_ratio::Bool = true, control_phase::Bool = false, is_discrete::Bool = true, deadband_vm_pu::Float64 = 1e-3, deadband_p_mw::Float64 = 0.5,
  voltage_error_metric::Symbol = :vm, max_outer_iters::Int = 20, enabled::Bool = true, priority::Int = 0)
  voltage_error_metric in (:vm, :vm2) || error("PowerTransformerControl: unsupported voltage_error_metric=$(voltage_error_metric). Use :vm or :vm2.")
  _check_control_priority(priority, "PowerTransformerControl")
  return PowerTransformerControl(trafo, followers, mode, target_bus, target_branch, target_vm_pu, p_target_mw, q_target_mvar, control_ratio, control_phase, is_discrete,
    deadband_vm_pu, deadband_p_mw, voltage_error_metric, max_outer_iters, enabled, priority, false, nothing, nothing, false, false, :idle, nothing, nothing, 0)
end

@inline function expected_controller_count(trafoTyp::TrafoTyp)::Int
  if trafoTyp == Ratio || trafoTyp == PhaseShifter
    return 1
  elseif trafoTyp == PhaseTapChanger
    return 2
  end
  return 0
end


"""
    PowerTransformerWinding

A mutable structure representing a winding of a power transformer.

# Fields
- `Vn::Float64`: The rated voltage of the winding in kV.
- `r::Float64`: The resistance of the winding in Ohm.
- `x::Float64`: The reactance of the winding in Ohm.
- `b::Union{Nothing,Float64}`: The susceptance of the winding in S.
- `g::Union{Nothing,Float64}`: The conductance of the winding in S.
- `ratio::Union{Nothing,Float64}`: The turns ratio of the winding.
- `shift_degree::Union{Nothing,Float64}`: The phase shift of the winding in degrees.
- `ratedU::Union{Nothing,Float64}`: The rated voltage of the winding.
- `ratedS::Union{Nothing,Float64}`: The rated power of the winding.
- `taps::Union{Nothing,PowerTransformerTaps}`: The tap settings of the winding.
- `controls::Vector{PowerTransformerControl}`: Controllers assigned to this winding side.
- `isPu_RXGB::Union{Nothing,Bool}`: Whether the resistance, reactance, susceptance, and conductance are given in per unit.
- `modelData::Union{Nothing,TransformerModelParameters}`: The model parameters of the transformer.
- `_isEmpty::Bool`: Whether the has no model data.
- `phase_taps::Union{Nothing,PhaseTapChangerModel}`: The phase-tap-changer (PST) model of the winding, parallel to `taps`; `nothing` if this winding has no PST.

# Constructors
- `PowerTransformerWinding(Vn::Float64, r::Float64, x::Float64, b::Union{Nothing,Float64} = nothing, g::Union{Nothing,Float64} = nothing, ratio::Union{Nothing,Float64} = nothing, shift_degree::Union{Nothing,Float64} = nothing, ratedU::Union{Nothing,Float64} = nothing, ratedS::Union{Nothing,Float64} = nothing, taps::Union{Nothing,PowerTransformerTaps} = nothing, isPu_RXGB::Union{Nothing,Bool} = nothing, modelData::Union{Nothing,TransformerModelParameters} = nothing, controls::Union{Nothing,Vector{PowerTransformerControl}} = nothing, phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing)`: Creates a new `PowerTransformerWinding` instance.
- `PowerTransformerWinding(; Vn_kV::Float64, modelData::Union{Nothing,TransformerModelParameters} = nothing, ratio::Union{Nothing,Float64} = nothing, shift_degree::Union{Nothing,Float64} = nothing, ratedU::Union{Nothing,Float64} = nothing, ratedS::Union{Nothing,Float64} = nothing, taps::Union{Nothing,PowerTransformerTaps} = nothing, controls::Union{Nothing,Vector{PowerTransformerControl}} = nothing, phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing)`: Creates a new `PowerTransformerWinding` instance.

# Methods
- `Base.show(io::IO, x::PowerTransformerWinding)`: Prints the `PowerTransformerWinding` instance.
"""
mutable struct PowerTransformerWinding
  Vn::Float64                                # cim:PowerTransformerEnd.ratedU in kV
  r::Float64                                 # cim:PowerTransformerEnd.r in Ohm
  x::Float64                                 # cim:PowerTransformerEnd.x in Ohm
  b::Union{Nothing,Float64}                  # cim:PowerTransformerEnd.b in S
  g::Union{Nothing,Float64}                  # cim:PowerTransformerEnd.g in S
  ratio::Union{Nothing,Float64}              # cim:PowerTransformerEnd.ratio
  shift_degree::Union{Nothing,Float64}       # cim:PowerTransformerEnd.phaseAngleClock 
  ratedU::Union{Nothing,Float64}             # cim:PowerTransformerEnd.ratedU
  ratedS::Union{Nothing,Float64}             # cim:PowerTransformerEnd.ratedS  
  taps::Union{Nothing,PowerTransformerTaps}
  controls::Vector{PowerTransformerControl}
  isPu_RXGB::Union{Nothing,Bool}          # r,x,b in p.u. given? nothing = false
  modelData::Union{Nothing,TransformerModelParameters}
  _isEmpty::Bool
  phase_taps::Union{Nothing,PhaseTapChangerModel}   # PST model, parallel to `taps`; see docs/src/branchmodel.md

  function PowerTransformerWinding(
    Vn::Float64,
    r::Float64,
    x::Float64,
    b::Union{Nothing,Float64} = nothing,
    g::Union{Nothing,Float64} = nothing,
    ratio::Union{Nothing,Float64} = nothing,
    shift_degree::Union{Nothing,Float64} = nothing,
    ratedU::Union{Nothing,Float64} = nothing,
    ratedS::Union{Nothing,Float64} = nothing,
    taps::Union{Nothing,PowerTransformerTaps} = nothing,
    isPu_RXGB::Union{Nothing,Bool} = nothing,
    modelData::Union{Nothing,TransformerModelParameters} = nothing,
    controls::Union{Nothing,Vector{PowerTransformerControl}} = nothing,
    phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing,
  )
    ctrls = isnothing(controls) ? PowerTransformerControl[] : controls
    new(Vn, r, x, b, g, ratio, shift_degree, ratedU, ratedS, taps, ctrls, isPu_RXGB, modelData, isnothing(modelData), phase_taps)
  end

  function PowerTransformerWinding(;
    Vn_kV::Float64,
    modelData::Union{Nothing,TransformerModelParameters} = nothing,
    ratio::Union{Nothing,Float64} = nothing,
    shift_degree::Union{Nothing,Float64} = nothing,
    ratedU::Union{Nothing,Float64} = nothing,
    ratedS::Union{Nothing,Float64} = nothing,
    taps::Union{Nothing,PowerTransformerTaps} = nothing,
    controls::Union{Nothing,Vector{PowerTransformerControl}} = nothing,
    phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing,
  )
    @assert Vn_kV > 0.0 "Vn_kv must be > 0.0"
    if isnothing(ratedU)
      ratedU = Vn_kV
    end

    if isnothing(modelData)
      ctrls = isnothing(controls) ? PowerTransformerControl[] : controls
      new(Vn_kV, 0.0, 0.0, 0.0, 0.0, ratio, shift_degree, ratedU, ratedS, taps, ctrls, false, nothing, true, phase_taps)
    else
      # calcTransformerRXGB returns (r, x, g, b); the field order is (b, g).
      # The destructuring read `r, x, b, g` until 0.32.1 and swapped the two,
      # unnoticed while both were always 0 (see calcTransformerRXGB).
      r, x, g, b = calcTransformerRXGB(ratedU, modelData)
      ctrls = isnothing(controls) ? PowerTransformerControl[] : controls
      new(Vn_kV, r, x, b, g, ratio, shift_degree, ratedU, ratedS, taps, ctrls, false, modelData, false, phase_taps)
    end
  end

  function Base.show(io::IO, x::PowerTransformerWinding)
    print(io, "PowerTransformerWinding(")
    print(io, "Vn=$(x.Vn), ")
    print(io, "r=$(x.r), ")
    print(io, "x=$(x.x), ")
    if !isnothing(x.b)
      print(io, "b=$(x.b), ")
    end
    if !isnothing(x.g)
      print(io, "g=$(x.g), ")
    end
    if !isnothing(x.ratio)
      print(io, "ratio=$(x.ratio), ")
    end
    if !isnothing(x.shift_degree)
      print(io, "shift_degree=$(x.shift_degree), ")
    end
    if !isnothing(x.ratedU)
      print(io, "ratedU=$(x.ratedU), ")
    end
    if !isnothing(x.ratedS)
      print(io, "ratedS=$(x.ratedS), ")
    end
    if !isnothing(x.taps)
      print(io, "taps=$(x.taps), ")
    end
    if !isnothing(x.phase_taps)
      print(io, "phase_taps=$(x.phase_taps), ")
    end
    if !isempty(x.controls)
      print(io, "controls=$(length(x.controls)), ")
    end
    if !isnothing(x.isPu_RXGB)
      print(io, "isPu_RXGB=$(x.isPu_RXGB), ")
    end
    if !isnothing(x.modelData)
      print(io, "modelData=$(x.modelData), ")
    end
    print(io, ")")
  end
end


"""
    getTrafoRXBG(o) -> (r, x, b, g)

The winding impedance and magnetising admittance as stored on the winding.
"""
function getTrafoRXBG(o::PowerTransformerWinding)::Tuple{Float64,Float64,Union{Nothing,Float64},Union{Nothing,Float64}}
  return (o.r, o.x, o.b, o.g)
end

"""
    getTrafoRXBG_pu(o, vn_kV, baseMVA) -> (r, x, b, g)

The winding impedance and magnetising admittance converted to per unit on
the given base.
"""
function getTrafoRXBG_pu(o::PowerTransformerWinding, vn_kV::Float64, baseMVA::Float64)::Tuple{Float64,Float64,Union{Nothing,Float64},Union{Nothing,Float64}}
  if isPerUnit_RXGB(o)
    return (o.r, o.x, o.b, o.g)
  else
    return toPU_RXBG(r = o.r, x = o.x, g = o.g, b = o.b, v_kv = vn_kV, baseMVA = baseMVA)
  end
end

# helper
function hasTaps(x::Union{Nothing,PowerTransformerWinding})::Bool
  if isnothing(x)
    return false
  else
    return !(isnothing(x.taps))
  end
end

@inline function hasControls(x::Union{Nothing,PowerTransformerWinding})::Bool
  return !(isnothing(x)) && !isempty(x.controls)
end

@inline function countWindingControls(x::Union{Nothing,PowerTransformerWinding})::Int
  return isnothing(x) ? 0 : length(x.controls)
end

"""
    isPerUnit_RXGB(o) -> Union{Nothing,Bool}

Whether the winding stores its R/X/G/B already in per unit.
"""
function isPerUnit_RXGB(o::PowerTransformerWinding)
  if isnothing(o.isPu_RXGB)
    return false
  else
    return o.isPu_RXGB
  end
end

"""
    getWindingRatedS(o) -> Union{Nothing,Float64}

The rated apparent power of the winding in MVA.
"""
function getWindingRatedS(o::PowerTransformerWinding)
  if isnothing(o.ratedS)
    if isnothing(o.modelData)
      return nothing
    else
      return o.modelData.sn_MVA
    end
  else
    return o.ratedS
  end
end
"""
    PowerTransformer

A mutable structure representing a power transformer in a power system.

# Fields
- `comp::AbstractComponent`: The component of the power transformer.
- `trafoTyp::TrafoTyp`: The type of the transformer.
- `isControlled::Bool`: Whether the tap changer is enabled.
- `nS::Integer`: The number of active sides, >=2.
- `nController::Integer`: The number of sides controlled.
- `isBiWinder::Bool`: Whether the transformer is a bi-winder.
- `HVSideNumber::Integer`: The number of the high voltage side [1,2,3]. For a 3-winding transformer, HV =1, MV=2, LV=3.
- `tapSideNumber::Integer`: The number of the tap side [1,2,3]. It is 0 if there is no tap.
- `side1::PowerTransformerWinding`: The first winding of the transformer.
- `side2::PowerTransformerWinding`: The second winding of the transformer.
- `side3::Union{Nothing,PowerTransformerWinding}`: The third winding of the transformer. It can be `Nothing` or a `PowerTransformerWinding` instance.
- `_equiParms::Integer`: The winding side with short-circuit parameters. 1 for side1, 2 for side2, 3 for all sides (3-winding transformer).

# Constructors
- `PowerTransformer(comp::AbstractComponent, tapEnable::Bool, s1::PowerTransformerWinding, s2::PowerTransformerWinding, s3::Union{Nothing,PowerTransformerWinding} = nothing, trafoTyp::TrafoTyp = Sparlectra.Ratio)`: Creates a new `PowerTransformer` instance.

# Methods
- `Base.show(io::IO, x::PowerTransformer)`: Prints the `PowerTransformer` instance.

A power transformer with up to three windings, its tap changers and the
nameplate data the importers deliver.
"""
mutable struct PowerTransformer <: AbstractBranch
  comp::AbstractComponent
  trafoTyp::TrafoTyp
  isControlled::Bool              # cim:TapChanger.controlEnabled 
  nS::Integer                     # Number of (aktive) Sides >=2   
  nController::Integer            # Number of Sides controlled
  isBiWinder::Bool
  HVSideNumber::Integer           # Number of HV Side [1,2,3], for 3WT HV =1, MV=2, LV=3 
  tapSideNumber::Integer          # Number of Tap Side [1,2,3], = 0 if no Tap  
  side1::PowerTransformerWinding
  side2::PowerTransformerWinding
  side3::Union{Nothing,PowerTransformerWinding}
  _equiParms::Integer             # Winding-Side with Short-Circuit-Parameters, 1 for side1,2 for side2, 3 for all sides (3WT)

  function PowerTransformer(comp::AbstractComponent, tapEnable::Bool, s1::PowerTransformerWinding, s2::PowerTransformerWinding, s3::Union{Nothing,PowerTransformerWinding} = nothing, trafoTyp::TrafoTyp = Sparlectra.Ratio)
    equiParms = 0
    if isnothing(s3)
      n = 2
      isBi = true
      if s1.r != 0.0 || s1.x != 0.0
        equiParms = 1
      elseif s2.r != 0.0 || s2.x != 0.0
        equiParms = 2
      end
    else
      isBi = false
      n = 3
      equiParms = 3
    end

    taps_controller = 0
    winding_controller = 0
    TapSideNumber = 0
    for x in [s1, s2, s3]
      has_ctrl = hasControls(x)
      if hasTaps(x)
        taps_controller += 1
      end
      if has_ctrl
        winding_controller += countWindingControls(x)
      end
      if hasTaps(x) || has_ctrl
        if TapSideNumber == 0
          TapSideNumber = x == s1 ? 1 : (x == s2 ? 2 : 3)
        end
      end
    end
    controller = tapEnable ? max(taps_controller + winding_controller, expected_controller_count(trafoTyp)) : (taps_controller + winding_controller)

    v1 = s1.Vn
    v2 = s2.Vn
    if !isnothing(s3)
      v3 = s3.Vn
    else
      v3 = 0.0
    end
    # find HV Side

    if v1 >= v2 && v1 >= v3
      HVSideNumber = 1
    elseif v2 >= v1 && v2 >= v3
      HVSideNumber = 2
    else
      HVSideNumber = 3
    end

    new(comp, trafoTyp, tapEnable, n, controller, isBi, HVSideNumber, TapSideNumber, s1, s2, s3, equiParms)
  end

  function Base.show(io::IO, x::PowerTransformer)
    print(io, "PowerTransformer(")
    print(io, x.comp)
    print(io, " trafoTyp=", toString(x.trafoTyp), ", ")
    print(io, "isControlled=$(x.isControlled), ")
    print(io, "ns=$(x.nS), ")
    print(io, "nController=$(x.nController), ")
    print(io, "isBiWinder=$(x.isBiWinder), ")
    print(io, "HVSideNumber=$(x.HVSideNumber), ")
    print(io, "tapSideNumber=$(x.tapSideNumber), ")
    print(io, "equiParms=$(x._equiParms), ")
    println(io, "") # next line
    println(io, "side1=$(x.side1), ")
    if (isnothing(x.side3))
      print(io, "side2=$(x.side2) ")
    else
      println(io, "side2=$(x.side2), ")
      print(io, "side3=$(x.side3) ")
    end

    print(io, ")")
  end
end

"""
    getWinding2WT(x) -> PowerTransformerWinding

The winding that models a two-winding transformer (the one carrying the
impedance).
"""
function getWinding2WT(x::PowerTransformer)
  @assert x.isBiWinder "Transformer is not a 2WT"
  return !x.side1._isEmpty ? x.side1 : x.side2
end

"""
    getSideNumber2WT(x) -> Int

Which side (1 or 2) of a two-winding transformer carries the tapped winding.
"""
function getSideNumber2WT(x::PowerTransformer)
  @assert x.isBiWinder "Transformer is not a 2WT"
  return !x.side1._isEmpty ? 1 : 2
end

function getVn2WT(x::PowerTransformer)
  side = getSideNumber2WT(x)
  vn = (side == 1) ? x.side1.Vn : x.side2.Vn
  return vn
end

function getTapStepPercent(x::PowerTransformer)
  @assert x.isBiWinder "Transformer is not a 2WT"
  tap = x.tapSideNumber == 1 ? x.side1.taps : (x.tapSideNumber == 2 ? x.side2.taps : nothing)
  if isnothing(tap)
    return (false, 0.0)
  end
  vn = getVn2WT(x)
  return (true, (tap.voltageIncrement_kV / vn) * 100.0)
end

function isTapInNeutralPosition(x::PowerTransformer)
  @assert x.isBiWinder "Transformer is not a 2WT"
  tap = x.tapSideNumber == 1 ? x.side1.taps : (x.tapSideNumber == 2 ? x.side2.taps : nothing)
  if isnothing(tap)
    return true
  else
    return (tap.step == tap.neutralStep) ? true : false
  end
end

"""
    calcTransformerRatio(x) -> Float64

The winding ratio of a two-winding transformer at its current tap, computed as
`(Vn1 * ratedU2) / (Vn2 * ratedU1)` divided by the ratio-tap correction of the
tap winding. This is the reciprocal of the off-nominal ratio `|tau|` of the
branch stamp (`(ratedU1 / ratedU2) / (Vn1 / Vn2)`, as the CGMES importer and
`resolve_winding_taps` use it); the two agree only at rated voltages equal to the
bus voltages and the neutral step. `add2WTrafo!` calls it on windings without
taps whose rated voltages are the bus voltages, where it returns 1.
"""
function calcTransformerRatio(x::PowerTransformer)
  @assert x.isBiWinder "Transformer is not a 2WT"
  @assert !isnothing(x.side1.Vn) "Vn must be set for winding 1"
  @assert !isnothing(x.side2.Vn) "Vn must be set for winding 2"
  @assert !isnothing(x.side1.ratedU) "ratedU must be set for winding 1"
  @assert !isnothing(x.side2.ratedU) "ratedU must be set for winding 2"

  v1 = x.side1.Vn
  v2 = x.side2.Vn
  r1 = x.side1.ratedU
  r2 = x.side2.ratedU
  ratio = (v1 * r2) / (v2 * r1)
  taps = x.tapSideNumber == 1 ? x.side1.taps : (x.tapSideNumber == 2 ? x.side2.taps : nothing)
  if isTapInNeutralPosition(x)
    return ratio
  else
    stat, _ = getTapStepPercent(x)
    if stat
      corr = calcRatioTapCorrection(taps)
      return ratio / corr
    else
      @warn "no taps, but tapSideNumber != 0!"
      return ratio
    end
  end
end

"""
    toString(x) -> String

Human-readable name of an enum value (transformer type, prosumption type).
"""
function toString(o::TrafoTyp)::String
  if o == Ratio
    return "Ratio"
  elseif o == PhaseShifter
    return "PhaseShifter"
  elseif o == PhaseTapChanger
    return "PhaseTapChanger"
  else
    return "UnknownT"
  end
end

"""
    create2WTRatioTransformerNoTaps(; from, to, vn_hv_kV, vn_lv_kV, sn_mva, vk_percent, vkr_percent, pfe_kw, i0_percent) -> PowerTransformer

Build a two-winding ratio transformer from nameplate data, without a tap
changer.
"""
function create2WTRatioTransformerNoTaps(; from::Int, to::Int, vn_hv_kV::Float64, vn_lv_kV::Float64, sn_mva::Float64, vk_percent::Float64, vkr_percent::Float64, pfe_kw::Float64, i0_percent::Float64)::PowerTransformer
  c = getTrafoImpPGMComp(false, vn_hv_kV, from, to)

  # pfe_kw is the iron (no-load) loss: it belongs to the magnetizing branch
  # (p0_kW), not to the short-circuit resistance; until 0.32.0 it was passed
  # as pk_kW with p0_kW = 0, so the magnetizing branch was always empty
  modelData = TransformerModelParameters(sn_MVA = sn_mva, vk_percent = vk_percent, vkr_percent = vkr_percent, pk_kW = nothing, i0_percent = i0_percent, p0_kW = pfe_kw)
  w1 = PowerTransformerWinding(Vn_kV = vn_hv_kV, modelData = (vn_hv_kV >= vn_lv_kV ? modelData : nothing))
  w2 = PowerTransformerWinding(Vn_kV = vn_lv_kV, modelData = (vn_hv_kV >= vn_lv_kV ? nothing : modelData))

  trafo = PowerTransformer(c, false, w1, w2, nothing, Sparlectra.Ratio)
  return trafo
end

# purpose: creates Windings for 3WT using MVA Method, see: "MVA Method for Three-Winding Transformer" by Ver Pangonilo
#
#                              hv_bus
#                                |
#                                T1                               
#                                |    
#                                *auxilary_bus -> V = hv_bus
#                               / \
#                              /   \ 
#                             T2    T3
#                            /       \  
#                         mv_bus    lv_bus   
#

#ajustVkTap = 1.0 # FIXME: implement adjustVkTap!

"""
    create3WTWindings!(; u_kV::Array{Float64,1}, sn_MVA::Array{Float64,1}, addEx_Side::Array{TransformerModelParameters,1}, sh_deg::Array{Float64,1}, tap_side::Int, tap::PowerTransformerTaps, phase_tap_side::Int = 0, phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing)::Tuple{PowerTransformerWinding,PowerTransformerWinding,PowerTransformerWinding}

Creates windings for a three-winding transformer using the MVA method.

# Arguments
- `u_kV::Array{Float64,1}`: The rated voltages of the windings in kV.
- `sn_MVA::Array{Float64,1}`: The rated powers of the windings in MVA.
- `addEx_Side::Array{TransformerModelParameters,1}`: The additional parameters for each side of the transformer.
- `sh_deg::Array{Float64,1}`: The phase shift of each winding in degrees.
- `tap_side::Int`: The number of the tap side [1,2,3]. It is 0 if there is no tap.
- `tap::PowerTransformerTaps`: The tap settings of the winding.
- `phase_tap_side::Int = 0`: Winding index `[1,2,3]` carrying a [`PhaseTapChangerModel`](@ref) (Schrägregler);
  `0` means none. Uses the same 1-based winding-index convention as `tap_side`. May equal `tap_side`,
  a ratio tap and a phase tap on the same winding is a valid configuration and is not rejected.
- `phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing`: The phase-tap-changer model attached at
  `phase_tap_side`. Must be `nothing` iff `phase_tap_side == 0`; a `PhaseTapChangerModel` is required
  whenever `phase_tap_side != 0`.

# Returns
Returns a tuple of `PowerTransformerWinding` instances for the three windings of the transformer.

!!! note
    Resolving `phase_taps` into an effective ratio/shift on the AUX-bus branch is out of scope for
    this function; it only stores the model on the selected winding's `phase_taps` field.

# Example
```julia
create3WTWindings!(u_kV = [110.0, 20.0, 10.0], sn_MVA = [100.0, 80.0, 20.0], addEx_Side = [tmp1, tmp2, tmp3], sh_deg = [0.0, 0.0, 0.0], tap_side = 1, tap = tapSettings)
```

With a phase-tap-changer model attached to winding 2:
```julia
psc = PhaseTapChangerModel(kind = :asymmetrical, step = 0, lowStep = -8, highStep = 8, neutralStep = 0, winding_connection_angle_deg = 60.0)
create3WTWindings!(u_kV = [110.0, 20.0, 10.0], sn_MVA = [100.0, 80.0, 20.0], addEx_Side = [tmp1, tmp2, tmp3], sh_deg = [0.0, 0.0, 0.0], tap_side = 1, tap = tapSettings, phase_tap_side = 2, phase_taps = psc)
```
"""
function create3WTWindings!(; u_kV::Array{Float64,1}, sn_MVA::Array{Float64,1}, addEx_Side::Array{TransformerModelParameters,1}, sh_deg::Array{Float64,1}, tap_side::Int, tap::PowerTransformerTaps, phase_tap_side::Int = 0, phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing)::Tuple{PowerTransformerWinding,PowerTransformerWinding,PowerTransformerWinding}
  phase_tap_side in 0:3 || throw(ArgumentError("create3WTWindings!: phase_tap_side must be in 0:3 (winding index 1..3, 0 = none), got $(phase_tap_side)"))
  (phase_tap_side == 0) == (phase_taps === nothing) || throw(ArgumentError("create3WTWindings!: phase_tap_side and phase_taps must be set together, phase_tap_side != 0 requires a PhaseTapChangerModel, and phase_taps requires phase_tap_side != 0"))

  for side = 1:3
    if isnothing(addEx_Side[side].vkr_percent)
      @assert !isnothing(addEx_Side[side].pk_kW) "Either pk_kW or vkr_percent must be set!"
      # Rk = (U^2/S^2) * Pk; Rk = Ukr * U^2/S * 1e-2 => Ukr = Pk * 100 / S
      # pk -> kW, S -> MVA; kW/MVA = 1e-3 => faktor = 1e-3*100 = 0.1
      addEx_Side[side].vkr_percent = addEx_Side[side].pk_kW * 0.1 / addEx_Side[side].sn_MVA
    end
  end

  vkVec = Float64[]
  vkrVec = Float64[]
  for side = 1:3
    fak = addEx_Side[1].sn_MVA / (min(addEx_Side[side].sn_MVA, addEx_Side[(side%3)+1].sn_MVA))
    push!(vkVec, (addEx_Side[side].vk_percent * fak))
    push!(vkrVec, (addEx_Side[side].vkr_percent * fak))
  end

  vkVec[1] = 0.5 * (vkVec[1] + vkVec[3] - vkVec[2]) * 1.0
  vkVec[2] = 0.5 * (vkVec[2] + vkVec[1] - vkVec[3]) * addEx_Side[2].sn_MVA / addEx_Side[1].sn_MVA
  vkVec[3] = 0.5 * (vkVec[2] + vkVec[3] - vkVec[1]) * addEx_Side[3].sn_MVA / addEx_Side[1].sn_MVA

  vkrVec[1] = 0.5 * (vkrVec[1] + vkrVec[3] - vkVec[2]) * 1.0
  vkrVec[2] = 0.5 * (vkrVec[2] + vkrVec[1] - vkVec[3]) * addEx_Side[2].sn_MVA / addEx_Side[1].sn_MVA
  vkrVec[3] = 0.5 * (vkrVec[2] + vkrVec[3] - vkVec[1]) * addEx_Side[3].sn_MVA / addEx_Side[1].sn_MVA

  pVec = NTuple{4,Float64}[]
  for side = 1:3
    push!(pVec, calcTransformerRXGB(u_kV[side], addEx_Side[side]))
  end

  wVec = PowerTransformerWinding[]
  for side = 1:3
    tap = (side - 1 == tap_side) ? tap : nothing
    wpt = (side == phase_tap_side) ? phase_taps : nothing
    # pVec holds (r, x, g, b); the positional constructor takes (Vn, r, x, b, g)
    w = PowerTransformerWinding(u_kV[side], pVec[side][1], pVec[side][2], pVec[side][4], pVec[side][3], nothing, sh_deg[side], u_kV[side], sn_MVA[side], tap, false, addEx_Side[side], nothing, wpt)
    push!(wVec, w)
  end

  return (wVec[1], wVec[2], wVec[3])
end

function getWT2BusID(Vn::Float64, from::Int, to::Int)
  name = "2WT_$(string(convert(Int,trunc(Vn))))"
  id = "#$name\\_$from\\_$to"
  return name, id
end

function getWT3BusID(Vn::Float64, from::Int, to::Int, to3::Int)
  name = "3WT_$(string(convert(Int,trunc(Vn))))"
  id = "#$name\\_$from\\_$to\\_$to3"
  return name, id
end

# in the case of parallel transformers, the `to3` connections should always be distinct
"""
    getWT3AuxBusID(Vn, from, to, to3) -> String

The generated identity of the auxiliary star bus of a three-winding
transformer.
"""
function getWT3AuxBusID(Vn::Float64, from::Int, to::Int, to3::Int)
  name = "3WT_Aux_$(string(convert(Int, trunc(Vn))))"
  id = "#$name\\_$from\\_$to\\_$to3"
  return name, id
end

"""
    getTrafoImpPGMComp(aux, Vn, from, to, to3 = nothing) -> ImpPGMComp

Build the component identity of a transformer branch (name embeds voltage
and bus numbers; `aux` marks a three-winding star leg).
"""
function getTrafoImpPGMComp(aux::Bool, Vn::Float64, from::Int, to::Int, to3::Union{Nothing,Int} = nothing)
  cName, cID = aux ? getWT3AuxBusID(Vn, from, to, to3) : isnothing(to3) ? getWT2BusID(Vn, from, to) : getWT3BusID(Vn, from, to, to3)
  return aux ? ImpPGMComp3WT(cID, cName, toComponentTyp("POWERTRANSFORMER"), Vn, from, to, to3) : ImpPGMComp(cID, cName, toComponentTyp("POWERTRANSFORMER"), Vn, from, to)
end
