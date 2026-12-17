# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraOnline/src/SparlectraOnline.jl
# purpose: running state estimation on a Sparlectra network: measurement
#          snapshots arrive one after the other, each is estimated with the
#          weighted least squares of the core, started from the estimate of
#          the snapshot before. The first snapshot starts flat. The package
#          knows no transport: the caller hands over the values.

"""
    SparlectraOnline

Running state estimation: one estimate per measurement snapshot, each started
from the previous one. See [`OnlineEstimator`](@ref), [`update!`](@ref),
[`run_online`](@ref) and [`snapshot`](@ref).
"""
module SparlectraOnline

using Sparlectra

export OnlineEstimator, OnlineStep, update!, run_online, snapshot

"""
    OnlineStep

Result of one snapshot: `step` (1, 2, ...), `converged`, `iterations`,
`objectiveJ`, `dof`, `jWithin3Sigma` (the chi-square check of J), `start`
(`:flat` for the first snapshot, `:stored` when it started from the previous
estimate, `:stored_after_flat` see `SEResult`), `voltages` (complex bus
voltages in pu) and `result`, the full `SEResult`.
"""
struct OnlineStep
  step::Int
  converged::Bool
  iterations::Int
  objectiveJ::Float64
  dof::Int
  jWithin3Sigma::Bool
  start::Symbol
  voltages::Vector{ComplexF64}
  result::SEResult
end

"""
    OnlineEstimator(net; config = Dict())

Running estimator on `net`. `config` is a configuration in the form of the
YAML file, as read by `SparlectraConfig(raw)` (for example
`Dict("state_estimation" => Dict("max_iter" => 30))`); the estimator sets
`state_estimation.flatstart` (true for the first snapshot, false after it)
and `state_estimation.update_net = true`, so each estimate is written into
`net` and is the start of the next one. `net` is changed by every
[`update!`](@ref).
"""
mutable struct OnlineEstimator
  net::Net
  config::Dict{String,Any}
  steps::Int
end

OnlineEstimator(net::Net; config::AbstractDict = Dict{String,Any}()) = OnlineEstimator(net, Dict{String,Any}(deepcopy(config)), 0)

# the configuration of one snapshot: the caller's sections with the start
# and the write-back of the estimator on top
function _step_config(est::OnlineEstimator)::SparlectraConfig
  d = deepcopy(est.config)
  se = Dict{String,Any}(get(d, "state_estimation", Dict{String,Any}()))
  d["state_estimation"] = se
  se["flatstart"] = est.steps == 0
  se["update_net"] = true
  return SparlectraConfig(d)
end

"""
    update!(est, measurements) -> OnlineStep

Estimates one snapshot. `measurements` is the full measurement vector of the
snapshot (see [`snapshot`](@ref) for a fixed set with new values). A snapshot
that does not converge is returned with `converged = false`; the net then
keeps what the estimation wrote, and the next snapshot starts from it.
"""
function update!(est::OnlineEstimator, measurements::Vector{Measurement})::OnlineStep
  cfg = _step_config(est)
  res = with_sparlectra_config(() -> runse!(est.net, measurements), cfg)
  est.steps += 1
  return OnlineStep(est.steps, res.converged, res.iterations, res.objectiveJ, res.dof, res.jWithin3Sigma, res.start, copy(res.voltages), res)
end

"""
    snapshot(template, values) -> Vector{Measurement}

The measurement set `template` with the values of the next snapshot:
`values[i]` replaces the value of `template[i]` (in the unit of its type);
sigma, location, activity and origin stay. A meter that has no value in this
snapshot is passed as `NaN` and is set inactive for it.
"""
function snapshot(template::Vector{Measurement}, values::AbstractVector{<:Real})::Vector{Measurement}
  length(values) == length(template) || throw(ArgumentError("snapshot: $(length(values)) values for $(length(template)) measurements"))
  return [begin
    v = Float64(values[i])
    m = template[i]
    Measurement(m.typ, isnan(v) ? m.value : v, m.sigma, m.weight, m.active && !isnan(v), m.busIdx, m.branchIdx, m.direction, m.id, m.linkIdx, m.zero_injection, m.origin)
  end for i in eachindex(template)]
end

"""
    run_online(net, snapshots; config = Dict()) -> Vector{OnlineStep}

Estimates the measurement vectors in `snapshots` one after the other with an
[`OnlineEstimator`](@ref) on `net`, one [`OnlineStep`](@ref) per snapshot.
"""
function run_online(net::Net, snapshots::AbstractVector{Vector{Measurement}}; config::AbstractDict = Dict{String,Any}())::Vector{OnlineStep}
  est = OnlineEstimator(net; config = config)
  return [update!(est, s) for s in snapshots]
end

end # module
