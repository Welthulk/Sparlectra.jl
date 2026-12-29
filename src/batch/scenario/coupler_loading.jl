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

# file: src/batch/scenario/coupler_loading.jl
# purpose: loading of couplers with a current limit from the bus voltages of
#          an outage, without a solved net: the values calcLinkFlowsKCL!
#          gives after a power flow. Closed couplers join their buses into one
#          node, so their flow follows from the power balance of every bus of
#          the group: what its units feed in minus what leaves over its
#          branches and shunts.

# the four admittances (from-from, from-to, to-from, to-to) in pu a branch has
# in its present terminal state, zero for an open one
function _terminal_admittances(br::Branch, baseMVA::Float64)::NTuple{4,ComplexF64}
  state = branch_terminal_state(br)
  state === :open && return (0.0im, 0.0im, 0.0im, 0.0im)
  state === :closed && return calcAdmittance(br, br.comp.cVN, baseMVA)
  yin = _open_terminal_yin(br)
  return state === :open_to ? (yin, 0.0im, 0.0im, 0.0im) : (0.0im, 0.0im, 0.0im, yin)
end

# One group of buses joined by closed couplers, at least one with a limit.
# Positions count within `buses`.
struct CouplerGroup
  buses::Vector{Int}
  links::Vector{Int}                                     # couplers with a limit, index in linkVec
  s_limit::Vector{Float64}                               # their limit as a power at 1 pu in MVA
  flow::Matrix{Float64}                                  # bus balances -> flows of `links`
  ends::Vector{Tuple{Int,Int,Int,ComplexF64,ComplexF64}} # position, branch, bus at the other end, own and mutual admittance
  y_shunt::Vector{ComplexF64}
  parts::Vector{Tuple{Int,Int,ComplexF64}}               # position, branch, the part of the bus shunt that leaves with it
  sched::Vector{ComplexF64}                              # scheduled power in MVA, without the P of `refs` and the Q of `held`
  refs::Vector{Int}                                      # positions with the reference unit
  held::Vector{Int}                                      # positions with a unit that holds the voltage
  q_band::Vector{Tuple{Float64,Float64}}                 # Q band of `held` in MVAr
  units::Vector{Int}                                     # units of the group, by position in prosumpsVec
  controlled::Bool                                       # a unit or shunt follows the voltage
end

function _coupler_groups(net::Net)::Vector{CouplerGroup}
  any(l -> l.status == 1 && l.iMax_kA !== nothing, net.linkVec) || return CouplerGroup[]
  # one pass over every list: a delivery can hold thousands of couplers
  reps = _active_link_representative_map(net)
  group = zeros(Int, length(reps))                  # by representative, then by bus
  n = 0
  for l in net.linkVec
    r = reps[l.fromBus]
    l.status == 1 && l.iMax_kA !== nothing && group[r] == 0 && (group[r] = n += 1)
  end
  at = zeros(Int, length(reps))
  buses = [Int[] for _ = 1:n]
  group = map(b -> group[reps[b]], eachindex(reps))
  for (b, g) in enumerate(group)
    g == 0 && continue
    push!(buses[g], b)
    at[b] = length(buses[g])
  end
  links = [Int[] for _ = 1:n]
  for (k, l) in enumerate(net.linkVec)
    l.status == 1 && group[l.fromBus] != 0 && push!(links[group[l.fromBus]], k)
  end
  ends = [Tuple{Int,Int,Int,ComplexF64,ComplexF64}[] for _ = 1:n]
  for (k, br) in enumerate(net.branchVec)
    f, t = Int(br.fromBus), Int(br.toBus)
    group[f] == 0 && group[t] == 0 && continue
    y = _terminal_admittances(br, net.baseMVA)
    group[f] == 0 || push!(ends[group[f]], (at[f], k, t, y[1], y[2]))
    group[t] == 0 || push!(ends[group[t]], (at[t], k, f, y[4], y[3]))
  end
  y_shunt = [zeros(ComplexF64, length(b)) for b in buses]
  parts = [Tuple{Int,Int,ComplexF64}[] for _ = 1:n]
  controlled = falses(n)
  for sh in net.shuntVec
    b = Int(sh.busIdx)
    (sh.status != 0 && group[b] != 0) || continue
    y_shunt[group[b]][at[b]] += sh.y_pu_shunt
    append!(parts[group[b]], [(at[b], k, part) for (k, part) in sh.branch_parts])
    sh.model == :VoltageDependentInjection && (controlled[group[b]] = true)
  end
  units, refs, held = [Int[] for _ = 1:n], [Int[] for _ = 1:n], [Int[] for _ = 1:n]
  for (k, ps) in enumerate(net.prosumpsVec)
    b = getPosumerBusIndex(ps)
    g = group[b]
    g == 0 && continue
    push!(units[g], k)
    (has_qu_controller(ps) || has_pu_controller(ps)) && (controlled[g] = true)
    isGenerator(ps) || continue
    isSlack(ps) && push!(refs[g], at[b])
    (isSlack(ps) || isRegulating(ps)) && push!(held[g], at[b])
  end
  bands = length(net.qmin_pu) == length(net.nodeVec) == length(net.qmax_pu)
  band(b) = bands ? (net.qmin_pu[b] * net.baseMVA, net.qmax_pu[b] * net.baseMVA) : (-Inf, Inf)
  return map(1:n) do g
    A = zeros(length(buses[g]), length(links[g]))
    for (j, k) in enumerate(links[g])
      A[at[net.linkVec[k].fromBus], j] += 1.0
      A[at[net.linkVec[k].toBus], j] -= 1.0
    end
    rated = findall(k -> net.linkVec[k].iMax_kA !== nothing, links[g])
    s_limit = map(links[g][rated]) do k
      l = net.linkVec[k]
      sqrt(3.0) * min(net.nodeVec[l.fromBus].comp.cVN, net.nodeVec[l.toBus].comp.cVN) * l.iMax_kA
    end
    r, h = unique!(sort!(refs[g])), unique!(sort!(held[g]))
    sched = map(enumerate(buses[g])) do (i, b)
      nd = net.nodeVec[b]
      p = (i in r ? 0.0 : something(nd._pƩGen, 0.0)) - something(nd._pƩLoad, 0.0)
      q = (i in h ? 0.0 : something(nd._qƩGen, 0.0)) - something(nd._qƩLoad, 0.0)
      complex(p, q)
    end
    CouplerGroup(buses[g], links[g][rated], s_limit, pinv(A)[rated, :], ends[g], y_shunt[g], parts[g], sched, r, h, band.(buses[g][h]), units[g], controlled[g])
  end
end

# a rest of the balance above this in MVA has no unit of the group that could
# deliver it: a new reference, a share of the distributed slack. A solve with
# a wider tolerance leaves more than this (`rest_tol` of _coupler_powers)
const _COUPLER_REST_TOL_MVA = 1.0e-3

# The powers (MVA) of the couplers with a limit at the bus voltages `V` with
# the branches `out` and units `gens` out of service; `nothing` when the split
# of the infeed over the buses of the group is not known here. The reference
# and the voltage-holding units take the rest of the balance as
# _split_merged_bus_powers! shares it out. `estimate`: V is no solution, a
# rest without a unit is spread over the buses. `rest_tol`: the rest in MVA
# that counts as the mismatch of the solve.
function _coupler_powers(g::CouplerGroup, V::Vector{ComplexF64}, baseMVA::Float64, out, gens; dslack::Bool = false, estimate::Bool = false, rest_tol::Float64 = _COUPLER_REST_TOL_MVA)::Union{Nothing,Vector{ComplexF64}}
  if !estimate
    (g.controlled || (dslack && !isempty(g.refs)) || any(in(g.units), gens)) && return nothing
  end
  b = copy(g.sched)
  for (i, bus) in enumerate(g.buses)
    b[i] -= abs2(V[bus]) * conj(g.y_shunt[i]) * baseMVA
  end
  for (i, k, part) in g.parts
    k in out && (b[i] += abs2(V[g.buses[i]]) * conj(part) * baseMVA)
  end
  for (i, k, other, y, ym) in g.ends
    k in out && continue
    v = V[g.buses[i]]
    b[i] -= v * conj(y * v + ym * V[other]) * baseMVA
  end
  rest = -sum(b)
  if !isempty(g.refs)
    b[g.refs] .+= real(rest) / length(g.refs)
  elseif !estimate && abs(real(rest)) > rest_tol
    return nothing
  end
  if !isempty(g.held)
    lo, hi = first.(g.q_band), last.(g.q_band)
    span = sum(hi .- lo)
    q = if all(isfinite, lo) && all(isfinite, hi) && span > 0.0
      # the generation the held units share is the rest of the balance
      lo .+ ((imag(rest) - sum(lo)) / span) .* (hi .- lo)
    else
      fill(imag(rest) / length(g.held), length(g.held))
    end
    b[g.held] .+= im .* q
  elseif !estimate && abs(imag(rest)) > rest_tol
    return nothing
  end
  return g.flow * (b .- sum(b) / length(b))
end
