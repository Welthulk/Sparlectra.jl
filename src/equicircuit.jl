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
# Date: 22.05.2023
# file: src/equicircuit.jl
# purpose: equivalent-circuit and per-unit conversion helpers: tap and phase
#          tap changer ratio/correction math, toPU_RXBG/fromPU_RXBG, the pi
#          circuit of a long line (long_line_pi), and admittance matrix
#          assembly via createYBUS

"""
    cubicSplineCoefs(x::Vector{Float64}, y::Vector{Float64})::Tuple{Vector{Float64}, Vector{Float64}, Vector{Float64}, Vector{Float64}}

Calculates the coefficients of the cubic spline interpolation for the given data points.

# Arguments
- `x::Vector{Float64}`: A vector of x-coordinates of the data points.
- `y::Vector{Float64}`: A vector of y-coordinates of the data points.

# Returns
- `a::Vector{Float64}`: The coefficients for the cubic term.
- `b::Vector{Float64}`: The coefficients for the quadratic term.
- `c::Vector{Float64}`: The coefficients for the linear term.
- `d::Vector{Float64}`: The coefficients for the constant term.

# Example
```julia
x = [1.0, 2.0, 3.0, 4.0]
y = [1.0, 4.0, 9.0, 16.0]
a, b, c, d = cubicSplineCoefs(x, y)
"""
function cubicSplineCoefs(x, y)
  n = length(x)
  h = diff(x)

  # Create a system of equations to calculate the second derivatives
  A = zeros(n, n)
  A[1, 1] = 1.0
  A[n, n] = 1.0

  for i = 2:(n-1)
    A[i, i-1] = h[i-1]
    A[i, i] = 2 * (h[i-1] + h[i])
    A[i, i+1] = h[i]
  end

  b = zeros(n)

  for i = 2:(n-1)
    b[i] = 3 * ((y[i+1] - y[i]) / h[i] - (y[i] - y[i-1]) / h[i-1])
  end

  # Solve the system of equations
  c = A \ b

  # Calculate the remaining coefficients
  a = y[1:(n-1)]
  b = (y[2:n] - y[1:(n-1)]) ./ h - h .* (c[2:n] + 2 * c[1:(n-1)]) / 3
  d = (c[2:n] - c[1:(n-1)]) ./ (3 * h)

  return a, b, c, d
end

function evaluateCubicSpline(x, a, b, c, d, x_new)
  n = length(x)
  y_new = similar(x_new)
  range = eachindex(x_new)
  for i in range
    if x_new[i] < x[1] || x_new[i] > x[n]
      error("x_new value is out of range")
    end

    index = searchsortedlast(x, x_new[i])

    if index == 0
      index = 1
    elseif index == n
      index = n - 1
    end

    t = (x_new[i] - x[index]) / (x[index+1] - x[index])

    y_new[i] = a[index] + b[index] * t + c[index] * t^2 + d[index] * t^3
  end

  return y_new
end

"""
    calcVKDependence(xTaps::Vector{Int}, yVKs::Vector{Float64}, tapPos::Float64)::Float64

Calculates the voltage dependence on the tap position using cubic spline interpolation.

# Arguments
- `xTaps::Vector{Int}`: A vector of tap positions.
- `yVKs::Vector{Float64}`: A vector of corresponding voltage values.
- `tapPos::Float64`: The current tap position for which the voltage is to be calculated.

# Returns
- `Float64`: The interpolated voltage value at the given tap position.

# Example
```julia
xTaps = [1, 2, 3, 4, 5]
yVKs = [1.0, 1.1, 1.2, 1.3, 1.4]
tapPos = 2.5
voltage = calcVKDependence(xTaps, yVKs, tapPos)
"""
function calcVKDependence(xTaps::Vector{Int}, yVKs::Vector{Float64}, tapPos::Float64)::Float64
  a, b, c, d = cubicSplineCoefs(xTaps, yVKs)
  vk = evaluateCubicSpline(xTaps, a, b, c, d, [tapPos])[1]
  return vk
end

"""
    calcComplexRatio(; tapRatio, angleInDegrees) -> ComplexF64

The complex winding ratio from a magnitude ratio and a phase-shift angle.
"""
function calcComplexRatio(; tapRatio::Float64, angleInDegrees::Float64)::ComplexF64
  return tapRatio * cis(deg2rad(angleInDegrees))
end

"""
    calcSkewAngleTap(; tap_fraction::Real, skew_angle_deg::Real, convention::Symbol = :reciprocal_from_side)

Convert a longitudinal regulating-voltage fraction and skew angle into the
effective complex tap quantities used by transformer equivalent circuits.

The regulating vector is `1 + tap_fraction * cis(skew_angle_deg)`.  With the
default `:reciprocal_from_side` convention, the returned magnitude/angle
represent the from-side off-nominal tap convention used by Sparlectra: the
effective ratio multiplier is `1 / abs(regulating_vector)` and the effective
phase shift is `-angle(regulating_vector)`.
"""
function calcSkewAngleTap(; tap_fraction::Real, skew_angle_deg::Real, convention::Symbol = :reciprocal_from_side)
  regulating_vector = 1.0 + Float64(tap_fraction) * cis(deg2rad(Float64(skew_angle_deg)))
  if convention == :reciprocal_from_side
    effective_ratio = 1.0 / abs(regulating_vector)
    effective_shift_deg = -rad2deg(angle(regulating_vector))
  elseif convention == :direct_regulating_vector
    effective_ratio = abs(regulating_vector)
    effective_shift_deg = rad2deg(angle(regulating_vector))
  else
    throw(ArgumentError("Unsupported skew-angle tap convention: $(convention)"))
  end
  return (
    regulating_vector = ComplexF64(regulating_vector),
    effective_ratio = effective_ratio,
    effective_shift_deg = effective_shift_deg,
    convention = convention,
  )
end

# Tap estimation (0.60.0): the factor of the tapped winding of one changer at
# the continuous step s (relative to neutral), as magnitude m and angle a in
# degrees, and its slope (dm/ds, da/ds). The set evaluation
# (tap_set_ratio_shift) multiplies or divides the branch ratio by m and
# adds or subtracts a, as the import does. The formulas are the importers':
# :asymmetrical is calcSkewAngleTap with :direct_regulating_vector (the
# CGMES path, cgmes_mapping.jl _phaseTapRatioShift), :symmetrical is
# calcPhaseTapAngleRatio's 2 atan(f/2), :linear the degree grid. m is
# exactly 1.0 for :symmetrical and :linear, so a pure angle changer leaves
# the branch ratio untouched bitwise. An additive changer has no factor; the
# set evaluation adds its step itself.
function _tap_changer_factor(ch::SETapChanger, s::Real)::Tuple{Float64,Float64}
  ch.additive && throw(ArgumentError("_tap_changer_factor: changer $(ch.name) is additive and has no factor; use the set evaluation."))
  k = ch.kind
  k === :ratio && return (1.0 + s * ch.du, 0.0)
  if k === :asymmetrical
    r = calcSkewAngleTap(; tap_fraction = s * ch.du, skew_angle_deg = ch.alpha_deg, convention = :direct_regulating_vector)
    return (r.effective_ratio, r.effective_shift_deg)
  end
  k === :symmetrical && return (1.0, 2.0 * atand(s * ch.du / 2.0))
  k === :linear && return (1.0, s * ch.dphi_deg)
  ratio, angle_deg, _, _ = _tap_table_eval(ch, s)
  return (ratio, angle_deg)
end

function _tap_changer_slope(ch::SETapChanger, s::Real)::Tuple{Float64,Float64}
  ch.additive && throw(ArgumentError("_tap_changer_slope: changer $(ch.name) is additive and has no factor; use the set tangent."))
  k = ch.kind
  k === :ratio && return (ch.du, 0.0)
  if k === :asymmetrical
    # v = 1 + s du e^(j alpha): d|v|/ds = Re(conj(v) v') / |v| and
    # d arg(v)/ds = Im(conj(v) v') / |v|^2
    dv = ch.du * cis(deg2rad(ch.alpha_deg))
    v = 1.0 + s * dv
    w = conj(v) * dv
    return (real(w) / abs(v), rad2deg(imag(w) / abs2(v)))
  end
  k === :symmetrical && return (0.0, rad2deg(ch.du / (1.0 + (s * ch.du / 2.0)^2)))
  k === :linear && return (0.0, ch.dphi_deg)
  _, _, dratio, dangle = _tap_table_eval(ch, s)
  return (dratio, dangle)
end

# Table changer at the absolute position p = neutral + s: (ratio, angle_deg,
# dratio/ds, dangle/ds), linear between the points (magnitude and angle
# separately). The slope is that of the current interval, the one to the
# right on a point. A ratio table (outside_du set, CGMES
# RatioTapChangerTable) continues with the import's formula 1 + s outside_du
# from the next whole step beyond its end points on, linear between the end
# point and that step, so the curve is continuous and still equals the
# import at every whole step. A phase table continues its end interval
# (for the Jacobian only; its fixation band is the table range).
function _tap_table_eval(ch::SETapChanger, s::Real)::NTuple{4,Float64}
  pts = ch.table
  n = length(pts)
  p = ch.neutral + Float64(s)
  if ch.outside_du !== nothing && (p >= pts[end].step || p < pts[1].step)
    upper = p >= pts[end].step
    e = upper ? pts[end] : pts[1]
    q = upper ? e.step + 1 : e.step - 1
    if upper ? p < q : p >= q
      # linear from the end point to the formula value at the next whole step
      fq = 1.0 + (q - ch.neutral) * ch.outside_du
      w = (p - e.step) / (q - e.step)
      dw = 1.0 / (q - e.step)
      return (e.ratio + (fq - e.ratio) * w, e.angle_deg * (1.0 - w), (fq - e.ratio) * dw, -e.angle_deg * dw)
    end
    return (1.0 + s * ch.outside_du, 0.0, ch.outside_du, 0.0)
  end
  n == 1 && return (pts[1].ratio, pts[1].angle_deg, 0.0, 0.0)
  k = _tap_table_interval(pts, p)
  a, b = pts[k], pts[k + 1]
  h = Float64(b.step - a.step)
  dr = (b.ratio - a.ratio) / h
  da = (b.angle_deg - a.angle_deg) / h
  return (a.ratio + dr * (p - a.step), a.angle_deg + da * (p - a.step), dr, da)
end

# index k of the interval [pts[k], pts[k+1]) that holds p, the one to the
# right on a point; below the table the first, from the last point on the
# last interval
function _tap_table_interval(pts::Vector{SETapPoint}, p::Float64)::Int
  n = length(pts)
  for k in 1:n - 1
    p < pts[k + 1].step && return k
  end
  return n - 1
end

"""
    calcTapImpedanceCorrectionFactor(; tap_changer_model::Symbol, tap_fraction::Union{Nothing,Real} = nothing, skew_angle_deg::Real = 0.0, ratio::Union{Nothing,Real} = nothing)::Float64

Return the multiplicative correction factor applied to the transformer series
impedance (R and X) for the selected tap-changer model.

Sparlectra distinguishes two tap-changer models:
- `:ideal`: the tap changer only changes the complex winding ratio; the
  short-circuit impedance keeps its neutral-position value (factor `1.0`).
- `:impedance_correction`: the tap changer acts on a physical winding, so the
  short-circuit impedance is re-referred through the tapped winding. R and X
  are scaled with ``|1 + f e^{j\\varphi}|^2``, where `f` is the
  additional-voltage fraction (`tap_fraction`) and ``\\varphi`` the skew angle
  in degrees (`skew_angle_deg`).

Callers provide either the regulating-vector parameters (`tap_fraction` and
`skew_angle_deg`; used by the native DTF importer) or the effective Sparlectra
off-nominal tap `ratio` (used by the MATPOWER importer). With Sparlectra's
reciprocal from-side tap convention (`ratio = 1 / |1 + f e^{jφ}|`, see
[`calcSkewAngleTap`](@ref)) both forms are equivalent; the ratio form yields
`1 / ratio^2`. A `ratio` of `0.0` (MATPOWER "no tap") or `1.0` is treated as
neutral. When neither `tap_fraction` nor `ratio` is given, the factor is `1.0`.

# Arguments
- `tap_changer_model::Symbol`: `:ideal` or `:impedance_correction`.
- `tap_fraction::Union{Nothing,Real}`: longitudinal regulating-voltage fraction `f`.
- `skew_angle_deg::Real`: skew angle of the additional voltage in degrees.
- `ratio::Union{Nothing,Real}`: effective Sparlectra off-nominal tap ratio.

# Returns
- `Float64`: multiplicative factor for the series resistance and reactance.

# Failure behavior
Throws an `ArgumentError` for an unsupported `tap_changer_model` value.
"""
function calcTapImpedanceCorrectionFactor(; tap_changer_model::Symbol, tap_fraction::Union{Nothing,Real} = nothing, skew_angle_deg::Real = 0.0, ratio::Union{Nothing,Real} = nothing)::Float64
  tap_changer_model === :ideal && return 1.0
  tap_changer_model === :impedance_correction || throw(ArgumentError("Unsupported tap-changer model: $(tap_changer_model). Allowed values: ideal, impedance_correction."))
  if tap_fraction !== nothing
    return abs2(1.0 + Float64(tap_fraction) * cis(deg2rad(Float64(skew_angle_deg))))
  elseif ratio !== nothing
    r = Float64(ratio)
    # ratio == 0.0 is the MATPOWER "no transformer tap" marker; treat as neutral.
    (r == 0.0 || r == 1.0) && return 1.0
    return 1.0 / (r * r)
  end
  return 1.0
end

"""
    calcTapCorrectedRX(; r_pu::Real, x_pu::Real, tap_changer_model::Symbol, tap_fraction::Union{Nothing,Real} = nothing, skew_angle_deg::Real = 0.0, ratio::Union{Nothing,Real} = nothing)

Apply the tap-changer impedance correction of
[`calcTapImpedanceCorrectionFactor`](@ref) to a transformer series impedance.
This is the central implementation used by both the MATPOWER and the native
DTF importer; importers must not duplicate the correction math.

# Returns
- NamedTuple `(r_pu, x_pu, factor)` with the corrected per-unit series
  resistance/reactance and the applied correction factor.
"""
function calcTapCorrectedRX(; r_pu::Real, x_pu::Real, tap_changer_model::Symbol, tap_fraction::Union{Nothing,Real} = nothing, skew_angle_deg::Real = 0.0, ratio::Union{Nothing,Real} = nothing)
  factor = calcTapImpedanceCorrectionFactor(; tap_changer_model, tap_fraction, skew_angle_deg, ratio)
  return (r_pu = Float64(r_pu) * factor, x_pu = Float64(x_pu) * factor, factor = factor)
end

"""
    calcRatioTapCorrection(taps::PowerTransformerTaps; step::Int = taps.step) -> Float64

Multiplicative ratio-tap correction `1 + (step - neutralStep) * tapStepPercent/100`
for the `:neutral_relative` convention (the only convention `PowerTransformerTaps`
currently supports). The resolver `resolve_winding_taps`, which drives the branch,
multiplies the winding ratio by it (the factor k_tap of the complex ratio tau, see
`docs/src/branchmodel.md`); `calcTransformerRatio` divides by it. This is the
single source of truth for the formula.

# Arguments
- `taps::PowerTransformerTaps`: the tap-changer model.
- `step::Int`: tap position to evaluate at; defaults to `taps.step`.

# Returns
- `Float64`: the correction factor (`1.0` at the neutral step).
"""
function calcRatioTapCorrection(taps::PowerTransformerTaps; step::Int = taps.step)::Float64
  return 1.0 + (step - taps.neutralStep) * taps.tapStepPercent / 100.0
end

"""
    calcRatioTapRange(taps::PowerTransformerTaps) -> NamedTuple

Ratio-terms tap range `(tap_min, tap_max, tap_step)`, evaluated with
[`calcRatioTapCorrection`](@ref) at `lowStep` and `highStep`:
`tap_min = min(corr(lowStep), corr(highStep))`, `tap_max = max(...)`,
`tap_step = abs(tapStepPercent / 100)`.

# Returns
- NamedTuple `(tap_min, tap_max, tap_step)`.
"""
function calcRatioTapRange(taps::PowerTransformerTaps)
  low_ratio = calcRatioTapCorrection(taps; step = taps.lowStep)
  high_ratio = calcRatioTapCorrection(taps; step = taps.highStep)
  return (tap_min = min(low_ratio, high_ratio), tap_max = max(low_ratio, high_ratio), tap_step = abs(taps.tapStepPercent / 100.0))
end

"""
    calcPhaseTapFraction(m::PhaseTapChangerModel; step::Int = m.step) -> Float64

`(step - neutralStep) * voltage_step_increment`, the CGMES `n-n₀` tap fraction
`f` shared by the `:symmetrical` and `:asymmetrical` formulas in
[`calcPhaseTapAngleRatio`](@ref).

# Failure behavior
Errors if `m.voltage_step_increment` is `nothing`. Always throws
`ArgumentError` for `kind == :tabular`: a tabular model has no linear tap
fraction, only discrete `(ratio, angle_deg)` rows (see
[`calcPhaseTapTable`](@ref)).
"""
function calcPhaseTapFraction(m::PhaseTapChangerModel; step::Int = m.step)::Float64
  m.kind === :tabular && throw(ArgumentError("calcPhaseTapFraction: kind=:tabular has no linear tap fraction; use calcPhaseTapTable instead."))
  isnothing(m.voltage_step_increment) && error("calcPhaseTapFraction: voltage_step_increment is not set for this PhaseTapChangerModel.")
  return (step - m.neutralStep) * m.voltage_step_increment
end

"""
    calcPhaseTapTable(m::PhaseTapChangerModel; step::Int = m.step) -> NamedTuple

Exact lookup of the `m.table` row for `step` (no interpolation between table
steps: taps are discrete; continuous interpolation is deferred to a later,
outer-loop-facing stage). Implemented as a linear `findfirst` scan over the
already-validated, strictly ascending table, no `Dict` caching in this
stage.

# Returns
- NamedTuple `(effective_ratio, effective_shift_deg, x_pu)`, taken verbatim
  from the matching `TapTablePoint` (`ratio`, `angle_deg`, `x_pu`).

# Failure behavior
Throws `ArgumentError` if `m.table === nothing` or if no row matches `step`.
"""
function calcPhaseTapTable(m::PhaseTapChangerModel; step::Int = m.step)
  isnothing(m.table) && throw(ArgumentError("calcPhaseTapTable: model has no table (m.table === nothing)."))
  idx = findfirst(p -> p.step == step, m.table)
  isnothing(idx) && throw(ArgumentError("calcPhaseTapTable: step=$(step) has no matching table row."))
  row = m.table[idx]
  return (effective_ratio = row.ratio, effective_shift_deg = row.angle_deg, x_pu = row.x_pu)
end

# Inverse of calcSkewAngleTap's regulating-vector -> (ratio, shift_deg) mapping,
# used to reconstruct a regulating vector from a table row's (ratio, angle_deg).
function _regulating_vector_from_ratio_shift(ratio::Float64, shift_deg::Float64, convention::Symbol)::ComplexF64
  if convention === :reciprocal_from_side
    return ComplexF64((1.0 / ratio) * cis(-deg2rad(shift_deg)))
  elseif convention === :direct_regulating_vector
    return ComplexF64(ratio * cis(deg2rad(shift_deg)))
  else
    throw(ArgumentError("Unsupported skew-angle tap convention: $(convention)"))
  end
end

"""
    calcPhaseTapAngleRatio(m::PhaseTapChangerModel; step::Int = m.step) -> NamedTuple

Effective ratio/shift/regulating-vector of a CGMES phase-tap-changer model
(ENTSO-E PST Modelling, CGMES v2.4, 2014-05-28) at the given tap `step`.

- `kind == :symmetrical` (ch. 4.2): `α = 2·atand(f/2)`, magnitude is always
  `1.0` (`effective_ratio == 1.0` regardless of `convention`). With the
  default `:reciprocal_from_side` convention the returned
  `effective_shift_deg` is `-α` (mirroring `calcSkewAngleTap`'s sign
  convention); `:direct_regulating_vector` returns `+α`.
- `kind == :asymmetrical` (ch. 6.2, quadrature booster = `ψ = 90°`):
  delegates to `calcSkewAngleTap(tap_fraction = f, skew_angle_deg =
  winding_connection_angle_deg, convention = m.convention)` unchanged.
- `kind == :tabular`: table OVERRIDES the formula path, delegates to
  [`calcPhaseTapTable`](@ref) for `(effective_ratio, effective_shift_deg)`
  and reconstructs `regulating_vector` as the exact inverse of
  `calcSkewAngleTap`'s regulating-vector-to-(ratio,shift) mapping for
  `m.convention` (`:reciprocal_from_side`:
  `regulating_vector = (1/ratio) * cis(-deg2rad(shift_deg))`;
  `:direct_regulating_vector`: `regulating_vector = ratio * cis(deg2rad(shift_deg))`).

# Returns
- NamedTuple `(effective_ratio, effective_shift_deg, regulating_vector)`.
"""
function calcPhaseTapAngleRatio(m::PhaseTapChangerModel; step::Int = m.step)
  if m.kind === :tabular
    row = calcPhaseTapTable(m; step = step)
    return (
      effective_ratio = row.effective_ratio,
      effective_shift_deg = row.effective_shift_deg,
      regulating_vector = _regulating_vector_from_ratio_shift(row.effective_ratio, row.effective_shift_deg, m.convention),
    )
  end
  f = calcPhaseTapFraction(m; step = step)
  if m.kind === :symmetrical
    alpha_deg = 2.0 * atand(f / 2.0)
    regulating_vector = ComplexF64(cis(deg2rad(alpha_deg)))
    if m.convention === :reciprocal_from_side
      effective_shift_deg = -alpha_deg
    elseif m.convention === :direct_regulating_vector
      effective_shift_deg = alpha_deg
    else
      throw(ArgumentError("Unsupported skew-angle tap convention: $(m.convention)"))
    end
    effective_ratio = 1.0
  else # :asymmetrical (only remaining possibility)
    tap_result = calcSkewAngleTap(; tap_fraction = f, skew_angle_deg = m.winding_connection_angle_deg, convention = m.convention)
    effective_ratio = tap_result.effective_ratio
    effective_shift_deg = tap_result.effective_shift_deg
    regulating_vector = tap_result.regulating_vector
  end
  return (effective_ratio = effective_ratio, effective_shift_deg = effective_shift_deg, regulating_vector = regulating_vector)
end

"""
    calcPhaseTapReactance(m::PhaseTapChangerModel, alpha_deg::Real) -> Union{Nothing,Float64}

CGMES series-reactance dependence on the phase-tap angle (ch. 3 summary
table), evaluated at the given `alpha_deg` (typically the `effective_shift_deg`
of [`calcPhaseTapAngleRatio`](@ref) at some step):

- `:symmetrical`:  `X(α) = x_min + (x_max - x_min) * (sind(α/2) / sind(αmax/2))^2`
- `:asymmetrical`: `X(α) = x_min + (x_max - x_min) * (tand(α) / tand(αmax))^2`
- `:tabular`: returns the `x_pu` of the `m.table` row at `m.step` (may be
  `nothing`); `alpha_deg` is ignored: the table is the single source of
  truth and carries no continuous angle dependence.

where (for the formula kinds) `αmax` is
`calcPhaseTapAngleRatio(m; step = m.highStep).effective_shift_deg`. Squaring
cancels any sign flip from `m.convention`, so the result does not depend on
which convention was used to obtain `alpha_deg` as long as it is consistent
with `m`.

# Returns
- `Float64`, or `nothing` if `m.x_min`/`m.x_max` (formula kinds) or the table
  row's `x_pu` (`:tabular`) is `nothing`.
"""
function calcPhaseTapReactance(m::PhaseTapChangerModel, alpha_deg::Real)::Union{Nothing,Float64}
  m.kind === :tabular && return calcPhaseTapTable(m; step = m.step).x_pu
  (isnothing(m.x_min) || isnothing(m.x_max)) && return nothing
  alphamax_deg = calcPhaseTapAngleRatio(m; step = m.highStep).effective_shift_deg
  frac = if m.kind === :symmetrical
    sind(Float64(alpha_deg) / 2.0) / sind(alphamax_deg / 2.0)
  else # :asymmetrical
    tand(Float64(alpha_deg)) / tand(alphamax_deg)
  end
  return m.x_min + (m.x_max - m.x_min) * frac^2
end

"""
    resolve_winding_taps(w::PowerTransformerWinding; tap_changer_model = :ideal, ratio_step = nothing, phase_step = nothing) -> Union{Nothing,NamedTuple}

The branch quantities the typed tap models of a winding give at a step,
without touching anything: `ratio`, `shift_deg`, the tap grid
(`tap_min`, `tap_max`, `tap_step`, `phase_min_deg`, `phase_max_deg`,
`phase_step_deg`), the impedance correction factor `rx_factor` of
`model.tap_changer_model` (`calcTapCorrectedRX` at the model's tap
fraction and winding angle, 1.0 for `:ideal`), and `x_alpha`, the
tap-dependent reactance of a model that carries `x_min`/`x_max` or a
table (`nothing` otherwise). The winding's `ratio` (default 1) and
`shift_degree` (default 0) are the neutral point: the ratio-tap
correction and the phase model's effective ratio multiply it, the phase
model's shift adds to it. `ratio_step` and `phase_step` evaluate another
step than the models' current one (a controller asking where a step
would take the branch). Returns `nothing` for a winding without models.
"""
function resolve_winding_taps(w::PowerTransformerWinding; tap_changer_model::Symbol = :ideal, ratio_step::Union{Nothing,Int} = nothing, phase_step::Union{Nothing,Int} = nothing)
  (w.taps === nothing && w.phase_taps === nothing) && return nothing
  base_ratio = w.ratio === nothing ? 1.0 : w.ratio
  base_shift = w.shift_degree === nothing ? 0.0 : w.shift_degree
  ratio = base_ratio
  shift = base_shift
  tap_min, tap_max, tap_step = 0.9, 1.1, 0.00625
  if w.taps !== nothing
    st = ratio_step === nothing ? w.taps.step : ratio_step
    ratio *= calcRatioTapCorrection(w.taps; step = st)
    rng = calcRatioTapRange(w.taps)
    tap_min = base_ratio * rng.tap_min
    tap_max = base_ratio * rng.tap_max
    tap_step = rng.tap_step
  end
  phase_min, phase_max, phase_step_deg = -30.0, 30.0, 1.25
  rx_factor = 1.0
  x_alpha = nothing
  if w.phase_taps !== nothing
    m = w.phase_taps
    st = phase_step === nothing ? m.step : phase_step
    res = calcPhaseTapAngleRatio(m; step = st)
    ratio *= res.effective_ratio
    shift += res.effective_shift_deg
    lo = calcPhaseTapAngleRatio(m; step = m.lowStep).effective_shift_deg
    hi = calcPhaseTapAngleRatio(m; step = m.highStep).effective_shift_deg
    phase_min = base_shift + min(lo, hi)
    phase_max = base_shift + max(lo, hi)
    # the degree grid of the legacy controller path is the mean shift per
    # step; the formula kinds are not uniform, which is why a controller on a
    # modelled transformer moves steps, not degrees
    nsteps = max(m.highStep - m.lowStep, 1)
    phase_step_deg = abs(hi - lo) / nsteps
    phase_step_deg > 0.0 || (phase_step_deg = 1.25)
    # the tap-impedance correction of model.tap_changer_model (DTF) uses the
    # regulating vector 1 + f e^(j psi) of the asymmetrical kind; a
    # symmetrical changer keeps |1 + f e^(j alpha)| = 1 and a table carries
    # its reactance itself
    if m.kind === :asymmetrical
      f = calcPhaseTapFraction(m; step = st)
      psi = m.winding_connection_angle_deg === nothing ? 0.0 : m.winding_connection_angle_deg
      rx_factor = calcTapCorrectedRX(r_pu = 1.0, x_pu = 1.0, tap_changer_model = tap_changer_model, tap_fraction = f, skew_angle_deg = psi).factor
    end
    x_alpha = calcPhaseTapReactance(m, res.effective_shift_deg)
  end
  return (ratio = ratio, shift_deg = shift, tap_min = tap_min, tap_max = tap_max, tap_step = tap_step, phase_min_deg = phase_min, phase_max_deg = phase_max, phase_step_deg = phase_step_deg, rx_factor = rx_factor, x_alpha = x_alpha)
end

"""
    resolve_branch_taps!(br::Branch, w::PowerTransformerWinding; tap_changer_model = :ideal) -> Union{Nothing,String}

Write the quantities of [`resolve_winding_taps`](@ref) onto the branch:
`ratio`, `angle`, the live `tap_ratio`/`phase_shift_deg`, the tap grid,
and `r_pu`/`x_pu` from the equipment base `r_base_pu`/`x_base_pu` through
the correction factor (or the model's own `X(alpha)`); marks the branch
`taps_derived` and keeps the winding on it. Called at build for every
transformer branch and by the tap controllers after they move a model
step; a winding without models leaves the branch untouched with
`taps_derived = false`. Returns the precedence line (one sentence naming
branch, old and new values and the step) when the branch held other
values than the model gives, `nothing` when they were equal within 1e-9.
"""
function resolve_branch_taps!(br::Branch, w::PowerTransformerWinding; tap_changer_model::Symbol = :ideal)::Union{Nothing,String}
  res = resolve_winding_taps(w; tap_changer_model = tap_changer_model)
  if res === nothing
    br.taps_derived = false
    return nothing
  end
  old_ratio = br.ratio
  old_angle = br.angle
  br.ratio = res.ratio
  br.angle = res.shift_deg
  br.tap_ratio = res.ratio
  br.phase_shift_deg = res.shift_deg
  br.tap_min = res.tap_min
  br.tap_max = res.tap_max
  br.tap_step = res.tap_step
  br.phase_min_deg = res.phase_min_deg
  br.phase_max_deg = res.phase_max_deg
  br.phase_step_deg = res.phase_step_deg
  # the live impedance follows the model from the equipment base (#329)
  br.r_pu = br.r_base_pu * res.rx_factor
  br.x_pu = res.x_alpha === nothing ? br.x_base_pu * res.rx_factor : res.x_alpha
  br.tap_winding = w
  br.tap_correction = tap_changer_model
  br.taps_derived = true
  (abs(old_ratio - res.ratio) > 1e-9 || abs(old_angle - res.shift_deg) > 1e-9) || return nothing
  steps = String[]
  w.taps === nothing || push!(steps, "ratio step $(w.taps.step)")
  w.phase_taps === nothing || push!(steps, "phase step $(w.phase_taps.step)")
  return "transformer branch $(br.branchIdx) ($(br.comp.cName)): ratio $(round(old_ratio; digits = 6)) / shift $(round(old_angle; digits = 4)) replaced by model at $(join(steps, ", ")): $(round(res.ratio; digits = 6)) / $(round(res.shift_deg; digits = 4))"
end

"""
    calcNeutralU(neutralU_ratio::Float64, vn_hv::Float64, tap_min::Integer, tap_max::Integer, tap_step_percent::Float64)::Float64

Calculates the neutral voltage of a transformer based on the given parameters.

# Arguments
- `neutralU_ratio::Float64`: The ratio of the neutral voltage to the rated high voltage.
- `vn_hv::Float64`: The rated high voltage of the transformer.
- `tap_min::Integer`: The minimum tap position.
- `tap_max::Integer`: The maximum tap position.
- `tap_step_percent::Float64`: The percentage change in voltage per tap step.

# Returns
- `Float64`: The calculated neutral voltage.

# Example
```julia
neutral_voltage = calcNeutralU(1.0, 110.0, -10, 10, 1.25)
"""
function calcNeutralU(neutralU_ratio::Float64, vn_hv::Float64, tap_min::Integer, tap_max::Integer, tap_step_percent::Float64)::Float64
  return round(neutralU_ratio * vn_hv + (tap_max - tap_min) * tap_step_percent / 100.0, digits = 0)
end

"""
    toPU_RXBG(; r::Float64, x::Float64, g::Union{Nothing, Float64}=nothing, b::Union{Nothing, Float64}=nothing, v_kv::Float64, baseMVA::Float64)::Tuple{Float64, Float64, Float64, Float64}

Converts the resistance, reactance, conductance, and susceptance from physical units to per unit.

# Arguments
- `r::Float64`: The resistance in Ohm.
- `x::Float64`: The reactance in Ohm.
- `g::Union{Nothing, Float64}`: The conductance in S. It can be `Nothing` or a `Float64` value.
- `b::Union{Nothing, Float64}`: The susceptance in S. It can be `Nothing` or a `Float64` value.
- `v_kv::Float64`: The voltage in kV.
- `baseMVA::Float64`: The base power in MVA.

# Returns
- `r_pu::Float64`: The per unit resistance.
- `x_pu::Float64`: The per unit reactance.
- `g_pu::Float64`: The per unit conductance.
- `b_pu::Float64`: The per unit susceptance.

# Example
```julia
toPU_RXGB(r = 0.01, x = 0.1, g = 0.02, b = 0.02, v_kv = 110.0, baseMVA = 100.0)
```
"""
function toPU_RXBG(; r::T, x::T, g::Union{Nothing,T} = nothing, b::Union{Nothing,T} = nothing, v_kv::T, baseMVA::T)::NTuple{4,T} where {T<:Real}
  z_base = (v_kv * v_kv) / baseMVA
  y_base = inv(z_base)

  r_pu = r * y_base          # r / z_base
  x_pu = x * y_base          # x / z_base
  g_pu = isnothing(g) ? zero(T) : g * z_base   # g / y_base
  b_pu = isnothing(b) ? zero(T) : b * z_base   # b / y_base

  return r_pu, x_pu, b_pu, g_pu
end

"""
    calc2WTEndsReferredRXGB(; r1, x1, g1, b1, r2, x2, g2, b2, U1, U2) -> (r, x, g, b, g_from, b_from, g_to, b_to)

Refer the impedance/admittance contributions of both `PowerTransformerEnd`s
of a CGMES two-winding transformer to the **end-2** voltage base. Each
end's `r`,`x` [Ω] and `g`,`b` [S] are given on that end's own `ratedU`
base (`U1`, `U2` [kV]); real exports often put everything on one end, but
this referral must not rely on it. Impedances scale with `(U2/U1)²`,
admittances with the inverse. The series values are summed (`r`, `x`); the
shunt admittance is returned per end on the end-2 base (`g_from`, `b_from`
for end 1, `g_to`, `b_to` for end 2, both in siemens) next to the totals
`g`, `b`. The CGMES import uses the totals and puts half of them on each
terminal arm (since 0.41.0), the placement the SV of the ENTSO-E test
configurations is computed with. The end-2 (to-side) base matches the
branch-model convention of `calcAdmittance` (series/shunt admittance on the
to side, complex ratio at the from side, the from arm behind it).
"""
function calc2WTEndsReferredRXGB(; r1::Float64, x1::Float64, g1::Float64, b1::Float64, r2::Float64, x2::Float64, g2::Float64, b2::Float64, U1::Float64, U2::Float64)
  k = (U2 / U1)^2
  g_from = g1 / k
  b_from = b1 / k
  return (r = r2 + r1 * k, x = x2 + x1 * k, g = g2 + g_from, b = b2 + b_from, g_from = g_from, b_from = b_from, g_to = g2, b_to = b2)
end

"""
    pi_branch_pu_between_levels(; r, x, g_from, b_from, g_to, b_to, vn_from_kV, vn_to_kV, baseMVA) -> NamedTuple

The per-unit parameters of a pi branch given in ohm and siemens between
two buses, on Sparlectra's branch convention: series admittance and both
shunt arms on the TO-side voltage base, and, when the two buses sit on
different nominal voltages, the ratio `vn_to / vn_from` at the from side
(the same physical conductor seen through the two bases, so the 2WT
formula with equal rated voltages degenerates to that ratio). The from
arm is stamped behind that ratio, which is exactly a shunt of `g_from`,
`b_from` siemens at the from bus on its own voltage: converting both
arms with the to-side base is therefore right for both ends. `ratio` is
`nothing` for equal nominal voltages; `b_pu`, `g_pu` are the totals.
Shared by the CGMES line mapping and the PowSyBl builder.
"""
function pi_branch_pu_between_levels(; r::Float64, x::Float64, g_from::Float64, b_from::Float64, g_to::Float64, b_to::Float64, vn_from_kV::Float64, vn_to_kV::Float64, baseMVA::Float64)
  r_pu, x_pu, b_from_pu, g_from_pu = toPU_RXBG(r = r, x = x, g = g_from, b = b_from, v_kv = vn_to_kV, baseMVA = baseMVA)
  _, _, b_to_pu, g_to_pu = toPU_RXBG(r = 0.0, x = 0.0, g = g_to, b = b_to, v_kv = vn_to_kV, baseMVA = baseMVA)
  ratio = vn_from_kV == vn_to_kV ? nothing : vn_to_kV / vn_from_kV
  return (r_pu = r_pu, x_pu = x_pu, b_pu = b_from_pu + b_to_pu, g_pu = g_from_pu + g_to_pu, g_from_pu = g_from_pu, b_from_pu = b_from_pu, g_to_pu = g_to_pu, b_to_pu = b_to_pu, ratio = ratio)
end

"""
    fromPU_RXBG(r_pu::Float64, x_pu::Float64, g_pu::Union{Nothing,Float64} = nothing, b_pu::Union{Nothing,Float64} = nothing, v_kv::Float64, baseMVA::Float64)::Tuple{Float64,Float64,Float64,Float64}

Converts the resistance, reactance, conductance, and susceptance from per unit to physical units.

# Arguments
- `r_pu::Float64`: The per unit resistance.
- `x_pu::Float64`: The per unit reactance.
- `g_pu::Union{Nothing, Float64}`: The per unit conductance. It can be `Nothing` or a `Float64` value.
- `b_pu::Union{Nothing, Float64}`: The per unit susceptance. It can be `Nothing` or a `Float64` value.
- `v_kv::Float64`: The voltage in kV.
- `baseMVA::Float64`: The base power in MVA.

# Returns
- `r::Float64`: The resistance in Ohm.
- `x::Float64`: The reactance in Ohm.
- `g::Float64`: The conductance in S.
- `b::Float64`: The susceptance in S.

# Example
```julia
fromPU_RXBG(r_pu = 0.01, x_pu = 0.1, g_pu = 0.02, b_pu = 0.02, v_kv = 110.0, baseMVA = 100.0)
```
"""
function fromPU_RXBG(; r_pu::T, x_pu::T, g_pu::Union{Nothing,T} = nothing, b_pu::Union{Nothing,T} = nothing, v_kv::T, baseMVA::T)::NTuple{4,T} where {T<:Real}
  z_base = (v_kv * v_kv) / baseMVA
  y_base = inv(z_base)

  r = r_pu * z_base
  x = x_pu * z_base
  g = isnothing(g_pu) ? zero(T) : g_pu * y_base
  b = isnothing(b_pu) ? zero(T) : b_pu * y_base

  return r, x, b, g
end

# sinh(t)/t and tanh(t/2)/(t/2) as functions of t² = z·y, so that no square
# root has to choose a branch; the series for a short line, where the closed
# form loses digits
function _line_factors(t2::ComplexF64)::Tuple{ComplexF64,ComplexF64}
  abs(t2) < 1e-4 && return (1.0 + t2 / 6.0 + t2^2 / 120.0 + t2^3 / 5040.0, 1.0 - t2 / 12.0 + t2^2 / 120.0 - 17.0 * t2^3 / 20160.0)
  t = sqrt(t2)
  return (sinh(t) / t, tanh(t / 2.0) / (t / 2.0))
end

"""
    long_line_pi(z, y) -> (z, y, series_factor, shunt_factor)

The pi circuit of a uniform line with distributed parameters, exact at both
ends. `z` is the total series impedance and `y` the total shunt admittance
of the line, both in the same unit system. With `γl = sqrt(z·y)`

- the series impedance is `z · sinh(γl)/(γl)`,
- the shunt admittance, half at each end, is `y · tanh(γl/2)/(γl/2)`.

A short line gives the factors 1, a 600 km overhead line at 50 Hz about
0.93 and 1.035.
"""
function long_line_pi(z::Number, y::Number)
  ks, kp = _line_factors(ComplexF64(z) * ComplexF64(y))
  return (z = ComplexF64(z) * ks, y = ComplexF64(y) * kp, series_factor = ks, shunt_factor = kp)
end

"""
    branchFlow_pu(branch::Branch, from::Int, to::Int, tapSide::Int, V::Vector{ComplexF64})

Calculate branch flow in per unit for a given branch and voltage vector.

# Arguments
- `branch::Branch`: The branch for which to calculate flow
- `from::Int`: From bus index
- `to::Int`: To bus index  
- `tapSide::Int`: Tap side (1 or 2)
- `V::Vector{ComplexF64}`: Voltage vector in per unit

# Returns
- `ComplexF64`: Branch flow in per unit
"""
@inline function branchFlow_pu(branch::Branch, from::Int, to::Int, tapSide::Int, V::Vector{ComplexF64})
  @assert tapSide == 1 || tapSide == 2
  state = branch_terminal_state(branch)
  if state == :open
    return 0.0 + 0.0im
  elseif state == :open_to || state == :open_from
    # one-sided open (r0.9.10): the closed terminal sees the Schur input
    # admittance, the open terminal carries zero by definition
    closed = state == :open_to ? Int(branch.fromBus) : Int(branch.toBus)
    from == closed || return 0.0 + 0.0im
    return abs2(V[closed]) * conj(_open_terminal_yin(branch))
  end

  ui = V[from]
  uj = V[to]

  # LIVE tap position via calcBranchRatio (tap_ratio/phase_shift_deg), the
  # same complex ratio the Ybus stamps. Reading the neutral ratio/angle
  # here made generated flow measurements and SE flow predictions
  # inconsistent with the (Ybus-based) injections whenever the live tap
  # left neutral (generator tap deviation, tap-controller moves): the
  # measured KCL then missed at the transformer corners (case57 4/18).
  tap = calcBranchRatio(branch)

  if tapSide == 1
    ui /= tap
  else
    uj /= tap
  end

  Yik = inv(branch.r_pu + im * branch.x_pu)
  # the shunt arm of the measured end (0.20.0): tapSide 1 means the flow
  # leaves the from end, whose arm sits behind the tap, tapSide 2 the to end
  Y0ik = tapSide == 1 ? _branch_y0_from(branch) : _branch_y0_to(branch)
  return abs(ui)^2 * conj(Y0ik + Yik) - ui * conj(uj) * conj(Yik)
end

"""
    createYBUS(; net::Net, sparse::Bool = true, printYBUS::Bool = false)

Build the bus admittance matrix (YBUS) of `net`.

Branches and `:Y`-model shunts in service are stamped; isolated buses
(`net.isoNodes`) are left out and the remaining bus indices are shifted down,
so the matrix has `length(net.nodeVec) - length(net.isoNodes)` rows. A branch
open at one end stamps only its reduced admittance on the diagonal of the
closed bus.

# Keywords
- `net::Net`: the network.
- `sparse::Bool = true`: return a `SparseMatrixCSC{ComplexF64}`; `false` returns a dense `Matrix{ComplexF64}`.
- `printYBUS::Bool = false`: print the matrix (suppressed above 30 buses).

# Returns
The bus admittance matrix, sparse or dense as requested.

"""
function createYBUS(; net::Net, sparse::Bool = true, printYBUS::Bool = false)

  # Determine active bus count from node list and isolated-bus markers.
  # Using max(branch bus index) is not robust after link-based bus merging,
  # where branch endpoints can be remapped to low representative indices.
  n = length(net.nodeVec) - length(net.isoNodes)
  n = max(n, 0)

  n == 0 && return sparse ? spzeros(ComplexF64, n, n) : zeros(ComplexF64, n, n)

  # isolated-node bookkeeping, hoisted out of the branch/shunt loops: the
  # membership test and the index shift below were linear scans per branch
  # terminal, executed on every Y-bus rebuild (once per outer iteration).
  # A local sorted copy makes both O(log n) without assuming net.isoNodes
  # arrives sorted from every producer.
  iso_sorted = sort(net.isoNodes)
  @inline is_iso(b::Int) = insorted(b, iso_sorted)
  @inline iso_shift(b::Int) = b - (searchsortedfirst(iso_sorted, b) - 1)

  # The contributions are collected as (row, column, value) triplets and
  # summed by one sparse(I, J, V) call. Writing them one by one with
  # Y[i, j] += y into a SparseMatrixCSC inserted each new entry into the
  # stored arrays and shifted the column pointers of all later columns, which
  # is O(nnz * n) and dominated the solve on large nets. The triplet build
  # gives the same matrix bit for bit:
  # - sparse() adds duplicates in input order, the order of the old +=
  #   sequence (parallel branches, several shunts on one bus);
  # - each value is stored as zero + y, the value the old Y[i, j] += y wrote
  #   on an unstored entry (a -0.0 part becomes +0.0);
  # - a zero contribution is dropped: the old setindex! stored nothing for it
  #   on an unstored entry and left a stored entry unchanged. Zeros from
  #   cancellation stay stored in both versions.
  nterm = 4 * length(net.branchVec) + length(net.shuntVec)
  I = sizehint!(Int[], nterm)
  J = sizehint!(Int[], nterm)
  V = sizehint!(ComplexF64[], nterm)
  @inline function stamp!(i::Int, j::Int, y)
    iszero(y) && return nothing
    push!(I, i)
    push!(J, j)
    push!(V, zero(ComplexF64) + y)
    return nothing
  end

  for branch in net.branchVec
    @assert branch isa AbstractBranch "branch $(branch) is not of type AbstractBranch"
    fromNode = branch.fromBus
    toNode = branch.toBus
    state = branch_terminal_state(branch)
    # Skip branches that are out of service (both terminals open)
    if state == :open
      @debug "createYBUS: Branch $(branch) out of service, skipping "
      continue
    end
    if state == :open_from || state == :open_to
      # one-sided open branch (r0.9.10): the exact pi reduction stamps only
      # the Schur complement Y_in onto the diagonal of the CLOSED bus; the
      # open bus gets no entry from this branch and there are no
      # off-diagonals. Only the closed-bus index is ever read here, so
      # island subnets may remap the open-side index freely.
      closed = state == :open_to ? Int(fromNode) : Int(toNode)
      is_iso(closed) && continue
      closed = iso_shift(closed)
      stamp!(closed, closed, _open_terminal_yin(branch))
      continue
    end
    # skip isolated nodes
    if is_iso(Int(fromNode)) || is_iso(Int(toNode))
      continue
    end

    # correct the indices based on the isolated nodes
    fromNode = iso_shift(Int(fromNode))
    toNode = iso_shift(Int(toNode))
    # Y-Matrix
    y_11, y_12, y_21, y_22 = calcAdmittance(branch, branch.comp.cVN, net.baseMVA)
    stamp!(fromNode, fromNode, y_11)
    stamp!(toNode, toNode, y_22)
    stamp!(fromNode, toNode, y_12)
    stamp!(toNode, fromNode, y_21)
  end

  for sh in net.shuntVec
    sh.status == 0 && continue
    # In voltage-dependent injection mode the same physical shunt is represented
    # in the mismatch/injection path, so it must not also be stamped into Ybus.
    sh.model == :Y || continue
    bus = sh.busIdx
    is_iso(bus) && continue
    bus = iso_shift(bus)

    # Shunt-Admittanz diagonal addieren
    stamp!(bus, bus, sh.y_pu_shunt)
  end

  if sparse
    Y = SparseArrays.sparse(I, J, V, n, n)
  else
    # the dense matrix takes the same triplets in the same order, so both
    # paths sum identically
    Y = zeros(ComplexF64, n, n)
    for k in eachindex(I)
      Y[I[k], J[k]] += V[k]
    end
  end

  if printYBUS && n > 30
    # a dense n x n dump is unreadable and slow beyond toy sizes; the flag
    # stays honored for the small nets it was made for
    println("\nYBUS: suppressed (", n, " x ", n, " buses > 30; the dense dump is for toy nets)")
  elseif printYBUS
    println("\nYBUS:\n")
    red_text = "\x1b[31m"  # ANSI escape code for red text
    reset_text = "\x1b[0m"  # ANSI escape code to reset text color

    for j = 1:n
      farbe = reset_text
      if j > 1
        print("\t\t$farbe$j:$reset_text")
      else
        print("\t$farbe$j:$reset_text")
      end
    end
    println()

    for i = 1:n
      farbe = reset_text
      print("$farbe$i$reset_text:\t")
      for j = 1:n
        mag = abs(Y[i, j])
        real_part = real(Y[i, j])
        if real_part <= 0
          mag = -mag
          phase = angle(-1 * Y[i, j])
        else
          phase = angle(Y[i, j])
        end
        mag = round(mag, digits = 2)
        phase_deg = round(rad2deg(phase), digits = 3)

        farbe = reset_text

        if isnan(mag) || isnan(phase_deg)
          print("$red_text NaN \t\t$reset_text")
        elseif mag == 0
          print("$(farbe)0.0$(reset_text) \t\t")  # Print extra space for pure zeros
        else
          print("$(farbe)$(mag)∠$(phase_deg)$(reset_text)\t")
        end
      end
      println()
    end
  end

  return Y
end

"""
adjacentBranches: Find adjacent branches for each node in the network.

Parameters:
- `Y::AbstractMatrix{ComplexF64}`: Admittance matrix of the network.
- `log::Bool = false`: Optional parameter indicating whether to print the adjacent branches (default is false).

Returns:
- `adjList::Vector{Vector{Int}}`: Vector of vectors containing the indices of adjacent branches for each node.

"""
function adjacentBranches(Y::AbstractMatrix{ComplexF64}, log::Bool = false)::Vector{Vector{Int}}
  adjList = Vector{Vector{Int}}(undef, size(Y, 1))

  for i in axes(Y, 1)
    adjList[i] = Vector{Int}()

    for j in axes(Y, 2)
      if Y[i, j] != 0.0
        push!(adjList[i], j)
      end
    end
  end
  if log
    println("\nadjacentBranches:\n")
    for (i, adj) in enumerate(adjList)
      println("node $i -> adjacent: $adj")
    end
  end
  return adjList
end
