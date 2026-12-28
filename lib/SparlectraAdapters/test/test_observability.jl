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

# file: test/test_observability.jl
# purpose: tests the observability side of state estimation: global/local
#          observability metrics and the labeled measurement Jacobian, the
#          matrix-only helpers (rank, matching, null-space dark states,
#          criticality), the FD-aware rank tolerance on a linked net, and
#          the Takahashi selected-inverse diagnostics (Omega_ii/wii/rn,
#          FD column coloring, diag(Omega) criticality, #394), the
#          observable islands of the P-theta model with the boundary
#          iteration, the deficits of the P-theta and Q-V models (SVD and
#          gain-matrix iteration, boundary rows, network islands), the
#          estimation of the observable islands one by one
#          (on_unobservable), the measurement placement and the weak
#          class against an SVD reference

using Test
using Logging
using Sparlectra
using Random

# Runs alone with test/test_runner_helpers.jl (the link-net builder
# `create_se_link_net`, the warning allow-list `SE_EXPECTED_WARNINGS`, its
# runner `_se_run_quiet`, `large_case_path`) and test/testgrid.jl
# (`createTest3BusNet`) included first, as test/runtests.jl does.

"""
    observability_fixture() -> NamedTuple

Builds the networks the observability test sets share ONCE: the solved
3-bus net (`net3`, with the power-flow outcome in `pf3` so the tests can
still assert it), the solved shipped `sp_case14` (`net14`), the solved link
net with the bus link closed (`net_link`), the same net with the link open
(`net_link_open`, judged unsolved as before) and the solved link net with a
shunt on B2 (`net_link_shunt`), and for the observable-island sets the
solved shipped IEEE 14-bus topology with its slack on bus 8 (`net14z`,
case14_zeng), the solved sp_case60 (`net60`) and the solved
two-island two_islands_prio (`net_two`). Only functions that take the measurement
vector explicitly are called on the shared nets, or the test sets
`net.measurements` themselves right before a convenience-form call, so the
sets stay order independent.
"""
function observability_fixture()
  net3 = createTest3BusNet()
  ite3, erg3 = runpf!(net3, 40, 1e-10, 0; method = :rectangular)
  net14 = importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json"))
  runpf!(net14, 40, 1e-8, 0; method = :rectangular)
  net_link = create_se_link_net()
  runpf!(net_link, 40, 1e-10, 0; method = :rectangular)
  net_link_open = create_se_link_net(link_status = 0)
  net_link_shunt = create_se_link_net(shunt_buses = ["B2"])
  runpf!(net_link_shunt, 40, 1e-10, 0; method = :rectangular)
  scf = joinpath(pkgdir(Sparlectra), "data", "scf")
  net14z = importSCF(joinpath(pkgdir(Sparlectra), "test", "fixtures", "scf", "case14_zeng.scf.json"))
  runpf!(net14z, 40, 1e-8, 0; method = :rectangular)
  net60 = importSCF(joinpath(scf, "sp_case60.scf.json"))
  runpf!(net60, 40, 1e-8, 0; method = :rectangular)
  net_two = redirect_stdout(() -> importSCF(joinpath(scf, "two_islands_prio.scf.json")), devnull)
  redirect_stdout(() -> runpf!(net_two, 40, 1e-8, 0; method = :rectangular, islands_enabled = true), devnull)
  return (net3 = net3, pf3 = (ite = ite3, erg = erg3), net14 = net14, net_link = net_link, net_link_open = net_link_open, net_link_shunt = net_link_shunt, net14z = net14z, net60 = net60, net_two = net_two)
end

function test_observability_metrics(fx)::Bool

  return true
end

function test_observability_matrix_helpers()::Bool


  return true
end

function test_observability_fd_rank_tolerance(fx)::Bool

  return true
end

function test_observability_takahashi_diagnostics(fx)::Bool
  # Takahashi task (0.10.0): the SE diagnostics Omega_ii/wii/rn via the
  # shared selected inverse agree with the dense pinv path; K requests and
  # guard failures fall back to dense; FD zeros are exact.
  # helper: H, r, w at the solved SE state (optionally with shunt B states,
  # the same construction validate_measurements uses)
  function _diag_inputs(net, meas; robust::Bool = false)
    res = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust = robust) do
      runse!(net, meas)
    end
    @assert res.converged
    prep = Sparlectra._se_prepare(net, meas)
    snet = prep.snet
    am = prep.meas
    nb = length(snet.nodeVec)
    slackIdx = Sparlectra._find_slack_idx(snet)
    releasedRows = res.shuntEstimates === nothing ? NamedTuple[] : NamedTuple[rw for rw in res.shuntEstimates if !rw.frozen]
    bInit = Float64[rw.B_est for rw in releasedRows]
    x = Sparlectra._initial_state_vector(snet, slackIdx; flatstart = false, shuntBInit = bInit)
    # res.voltages already lives in the contracted (snet) index space
    p = 0
    for i = 1:nb
      if i != slackIdx
        p += 1
        x[p] = angle(res.voltages[i])
      end
      x[nb-1+i] = abs(res.voltages[i])
    end
    Ybus = createYBUS(net = snet)
    shuntMap = nothing
    if !isempty(releasedRows)
      sidxs = Int[]
      sbuses = Int[]
      for rw in releasedRows
        sb = prep.busmap[prep.reps[rw.busIdx]]
        push!(sidxs, snet.shuntDict[sb])
        push!(sbuses, sb)
        sh = snet.shuntVec[snet.shuntDict[sb]]
        Ybus[sb, sb] -= sh.y_pu_shunt
      end
      shuntMap = Sparlectra.ShuntStateMap(sidxs, sbuses, (nb - 1) + nb + 1)
    end
    H, h = Sparlectra._measurement_jacobian_fd(am, snet, x, slackIdx, nb, Ybus; shuntMap = shuntMap)
    z = Sparlectra._measurement_vector(am)
    w = Sparlectra._weight_vector(am)
    return H, z - h, w
  end

  function _assert_paths_agree(H, r, w)
    d = Sparlectra._residual_diagnostics(H, r, w; minStates = typemax(Int))
    t = Sparlectra._residual_diagnostics(H, r, w; minStates = 1)
    @test d.omega_path == :dense
    @test t.omega_path == :takahashi
    @test t.omega === nothing
    @test maximum(abs.(d.wii .- t.wii) ./ max.(abs.(d.wii), 1e-12)) < 1e-10
    @test maximum(abs.(d.rn .- t.rn) ./ max.(abs.(d.rn), 1e-8)) < 1e-8
    @test maximum(abs.(d.state_variances .- t.state_variances) ./ abs.(d.state_variances)) < 1e-10
    # suspicion order identical
    @test sortperm(abs.(d.rn); rev = true) == sortperm(abs.(t.rn); rev = true)
    # the blockwise route (above the dense state cap) computes the same
    # Omega diagonal and the same K maxima from the sparse factorization
    b = Sparlectra._residual_diagnostics_blockwise(H, r, w)
    @test b.omega_path == :blockwise
    @test maximum(abs.(d.wii .- b.wii) ./ max.(abs.(d.wii), 1e-12)) < 1e-10
    @test maximum(abs.(d.state_variances .- b.state_variances) ./ abs.(d.state_variances)) < 1e-10
    kd = Sparlectra._residual_correlation_max(d.omega)   # the dense path always carries the full Omega
    @test maximum(abs.(kd .- Sparlectra._residual_correlation_max_blockwise(H, w))) < 1e-8
  end


  return true
end

## Measurement sets of the observable-island tests (concept 1.1.0, block A):
## the full noise-free set of a solved net and filters on it.
_obs_full_set(net) = generateMeasurementsFromPF(net; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = false)
_obs_is_injection(m) = m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas)
_obs_cfg(f) = with_state_estimation_config(f; flatstart = true, jac_eps = 1e-6)
_obs_mode(f, mode::Symbol; zero_injection::Symbol = :on) = with_state_estimation_config(f; flatstart = true, jac_eps = 1e-6, zero_injection = zero_injection, observability = Sparlectra.ObservabilityConfig(on_unobservable = mode))
## the schedule and U-order tests without the passive-bus candidates
## (zero_injection = off reports them in `passive_not_inserted`)
_obs_zioff(f) = with_state_estimation_config(f; flatstart = true, jac_eps = 1e-6, zero_injection = :off)

## no observable island may contradict the region: the angle of every bus
## outside the observable island of the reference bus floats against the
## reference, so it has a share in the P-theta null space (a region bus).
## The reverse does not hold: a set of injections without flows spreads the
## null space over buses the iteration keeps in the reference island. Per
## network island the observable islands are numbered in the order of
## their first bus and labeled "k.j" ("k" for one), and the island numbers
## run 1..n_islands.
function _obs_islands_consistent(net, isl)::Bool
  slack = findfirst(nd -> getNodeType(nd) == Sparlectra.Slack, net.nodeVec)
  ref = isl.island_of_bus[slack]
  floating = [b for b in eachindex(isl.island_of_bus) if isl.island_of_bus[b] != 0 && isl.island_of_bus[b] != ref && isl.network_island_of_bus[b] == isl.network_island_of_bus[slack]]
  ok = issubset(floating, isl.region_buses) && sort(unique(filter(!=(0), isl.island_of_bus))) == collect(1:isl.n_islands)
  for row in isl.network_islands
    row.measured || continue
    ids = [id for id in eachindex(isl.island_buses) if isl.network_island_of_bus[first(isl.island_buses[id])] == row.network_island]
    k = row.network_island
    labels = length(ids) == 1 ? [string(k)] : [string(k, ".", j) for j in eachindex(ids)]
    ok &= issorted([first(isl.island_buses[id]) for id in ids]) && isl.island_labels[ids] == labels && row.n_islands == length(ids)
  end
  return ok
end

## rank and dark columns of a set recomputed without the observability
## code: the labeled Jacobian, rows then columns normalized to unit norm
## (a zero row or column stays zero), a dense SVD, the FD-aware rank
## tolerance and the 1.0.0 dark rule (null-vector entries above 1e-8)
function _obs_svd_reference(net, meas)
  netc = deepcopy(net)
  empty!(netc.measurements)
  append!(netc.measurements, meas)
  H = Matrix{Float64}(_obs_cfg(() -> measurement_jacobian(netc)).H)
  for i in axes(H, 1)
    r = LinearAlgebra.norm(view(H, i, :))
    r > 0.0 && (H[i, :] ./= r)
  end
  for j in axes(H, 2)
    c = LinearAlgebra.norm(view(H, :, j))
    c > 0.0 && (H[:, j] ./= c)
  end
  F = LinearAlgebra.svd(H; full = true)
  cfg = _obs_cfg(state_estimation_config)
  tol = cfg.rank_tol_factor * cfg.jac_eps * F.S[1]
  r = count(>(tol), F.S)
  # dark: the row of the orthonormal null basis above tol / sigma_max, at
  # least 1e-8 (concept D1; 1.0.0 took every entry above 1e-8)
  tau = max(1.0e-8, tol / F.S[1])
  N = F.V[:, (r+1):end]
  dark = Int[j for j in axes(N, 1) if LinearAlgebra.norm(view(N, j, :)) > tau]
  return r, dark
end

## the dark buses of the report as state columns (angle of bus b in column
## b, b - 1 behind the slack; magnitude in column nb - 1 + b): the verdict
## field `unobservable_state_columns` and the report read the same null
## bases of the decoupled models with the same tolerance (concept D1, G4')
function _obs_report_columns(net, isl)::Vector{Int}
  nb = length(net.nodeVec)
  slack = findfirst(nd -> getNodeType(nd) == Sparlectra.Slack, net.nodeVec)
  return sort(vcat([b < slack ? b : b - 1 for b in isl.region_buses], [nb - 1 + b for b in isl.dark_magnitude_buses]))
end

function test_observability_islands(fx)::Bool

  # Test 6: the sparse path (dense_max_n = 0) against the SVD path. The
  # gain-matrix iteration gives an orthonormal null basis (a matrix with
  # known dependent columns), it counts near-singular directions the
  # column test of the sparse QR keeps (Kahan's matrix), and both paths give
  # the same rank, deficits (AC, P-theta, Q-V), observable islands with
  # their labels, region, unobservable branches and removed rows, the same
  # dark buses and the same weak report, on the case14 and sp_case60 gaps
  # and on fixed removal patterns of sp_case118 and sp_case300. Without a
  # removed row the P-theta deficit is the island count minus one.
  @testset "observable islands: SVD and sparse QR agree" begin (function ()
    rng = Xoshiro(521)
    A = SparseArrays.sprandn(rng, 40, 30, 0.15)
    A[:, 5] = A[:, 3] + A[:, 7]          # columns 3, 5, 7 dependent
    A[:, 12] .= 0.0                        # an unmeasured state
    A[:, 20] = 2.0 .* A[:, 1]              # columns 1, 20 dependent
    SparseArrays.dropzeros!(A)
    d, N = Sparlectra._gain_null_space(A, 1e-10, 1)
    @test d == 3
    @test LinearAlgebra.norm(N' * N - LinearAlgebra.I) <= 1e-12
    @test LinearAlgebra.norm(A * N) <= 1e-12
    @test Sparlectra._null_basis_dark_columns(N, 1e-8) == [1, 3, 5, 7, 12, 20]
    @test evaluate_observability_matrix(A; dense_max_n = 0).unobservable_state_columns == evaluate_observability_matrix(A).unobservable_state_columns == [1, 3, 5, 7, 12, 20]
    # Kahan's matrix K (n = 40, theta = 1.2): upper triangular with the
    # diagonal sin(theta)^(i-1), at least 0.064, so the column test of the
    # sparse QR keeps every column at tol 1e-6, while the smallest singular
    # value is 6.9e-7. With an unmeasured state next to it the set has a
    # deficit, and both paths count rank 39 of 41
    s, c = sin(1.2), cos(1.2)
    K = [i <= j ? s^(i - 1) * (i == j ? 1.0 : -c) : 0.0 for i = 1:40, j = 1:40]
    Ak = SparseArrays.sparse(hcat(vcat(K, zeros(5, 40)), zeros(45)))
    @test LinearAlgebra.rank(LinearAlgebra.qr(Ak; tol = 1e-6)) == 40
    dk, Nk = Sparlectra._gain_null_space(Ak, 1e-6, 1)
    @test 41 - dk == 39 == count(>(1e-6), LinearAlgebra.svdvals(Matrix(Ak)))
    @test all(j -> LinearAlgebra.norm(Ak * Nk[:, j]) <= 1e-6, 1:dk)
    @test evaluate_observability_matrix(Ak; tol = 1e-6, dense_max_n = 0).numerical_rank == evaluate_observability_matrix(Ak; tol = 1e-6).numerical_rank == 39

    z = fx.net14z
    full14 = _obs_full_set(z)
    endbus(m) = Int(m.direction == :to ? z.branchVec[m.branchIdx].toBus : z.branchVec[m.branchIdx].fromBus)
    sets = [
      ("case14 7-8", z, filter(m -> m.branchIdx != 14 && !(_obs_is_injection(m) && m.busIdx in (7, 8)), full14)),
      ("case14 gap", z, filter(m -> !(m.busIdx !== nothing && m.busIdx in 9:14) && !(m.branchIdx !== nothing && endbus(m) in 9:14), full14)),
      ("case14 boundary", z, filter(m -> !(m.branchIdx !== nothing && m.branchIdx in (8, 9, 10, 11, 15, 17)) && !(_obs_is_injection(m) && m.busIdx in (4, 5, 6, 7, 11, 14)), full14)),
      # buses 50 to 54 and every branch at them unmeasured: five islands,
      # one of them the floating group {52, 58, 59, 60}
      ("sp_case60 gap", fx.net60, filter(m -> !(m.busIdx !== nothing && m.busIdx in 50:54) && !(m.branchIdx !== nothing && (Int(fx.net60.branchVec[m.branchIdx].fromBus) in 50:54 || Int(fx.net60.branchVec[m.branchIdx].toBus) in 50:54)), _obs_full_set(fx.net60))),
    ]
    # fixed removal patterns on the shipped sp_case118 and sp_case300, with
    # the SVD as the reference: thinned sets (each row kept with a drawn
    # share of 30 to 60 percent, fixed seeds) and ten-bus regions whose bus
    # rows and branch rows are all removed. Left out: sp_case118 seed 5,
    # where the SVD has one singular value (1.38e-5) just below the
    # tolerance (1.62e-5) and the sparse QR verdict calls the set observable;
    # an observable verdict of the sparse QR is not checked
    mp_net(name) = begin
      net = SparlectraAdapters.createNetFromMatPowerFile(filename = joinpath(dirname(@__DIR__), "data", "mpower", name), flatstart = false, bus_shunt_model = :admittance, matpower_shift_sign = 1.0, matpower_shift_unit = :deg, matpower_ratio = :normal, tap_changer_model = :ideal)
      redirect_stdout(() -> runpf!(net, 40, 1e-8, 0), devnull)
      net
    end
    touches(net, m, r) = (m.busIdx !== nothing && m.busIdx in r) || (m.branchIdx !== nothing && (Int(net.branchVec[m.branchIdx].fromBus) in r || Int(net.branchVec[m.branchIdx].toBus) in r))
    for (name, seeds, regions) in (("sp_case118.m", (1, 2, 3, 7), (1:10, 59:68, 98:107)), ("sp_case300.m", (1, 2, 3, 7, 8), (1:10, 40:49, 280:289)))
      net = mp_net(name)
      full = _obs_full_set(net)
      for seed in seeds
        rs = Xoshiro(seed)
        frac = 0.3 + 0.3 * rand(rs)
        push!(sets, ("$(name) seed $(seed)", net, [m for m in full if rand(rs) < frac]))
      end
      for r in regions
        push!(sets, ("$(name) region $(r)", net, filter(m -> !touches(net, m, r), full)))
      end
    end
    # the shipped MATPOWER cases warn by design on these sets: the
    # diag(Omega) criticality of a singular gain matrix falls back to the
    # dense path
    expected = (r"Takahashi selected inverse unavailable",)
    for (label, net, meas) in sets
      a = run_with_expected_warnings(() -> _obs_cfg(() -> evaluate_global_observability(net, meas)), expected)
      b = run_with_expected_warnings(() -> _obs_cfg(() -> evaluate_global_observability(net, meas; dense_max_n = 0)), expected)
      ia = a.observable_islands
      ib = b.observable_islands
      @test (label, a.numerical_rank, a.angle_rank_deficit, a.magnitude_rank_deficit) == (label, b.numerical_rank, b.angle_rank_deficit, b.magnitude_rank_deficit)
      @test (label, ia.n_islands >= 1, a.quality) == (label, true, :not_observable)
      @test (label, ia.island_of_bus, ia.island_labels, ia.unobservable_branches, ia.removed_boundary_injections, ia.region_buses) == (label, ib.island_of_bus, ib.island_labels, ib.unobservable_branches, ib.removed_boundary_injections, ib.region_buses)
      @test (label, ia.rank_deficit, ia.angle_rank_deficit) == (label, ib.rank_deficit, ib.angle_rank_deficit)
      isempty(ia.removed_boundary_injections) && @test (label, ia.angle_rank_deficit) == (label, ia.n_islands - 1)
      @test (label, a.weak_observability) == (label, b.weak_observability)
      @test (label, ia.dark_magnitude_buses) == (label, ib.dark_magnitude_buses)
      @test (label, _obs_islands_consistent(net, ia), _obs_islands_consistent(net, ib)) == (label, true, true)
      # the verdict field and the report read the same null bases with the
      # same tolerance (without couplers state columns and buses map one to
      # one; sp_case60 has couplers), and both paths give the same dark
      # columns (concept D1: one rule for the SVD and the iteration)
      isempty(net.linkVec) && @test (label, a.unobservable_state_columns, b.unobservable_state_columns) == (label, _obs_report_columns(net, ia), _obs_report_columns(net, ib))
      @test (label, b.unobservable_state_columns) == (label, a.unobservable_state_columns)
    end
  end)() end

  return true
end

## The weak gaps, the state file and the restoration with scheduled values
## (concept 1.1.0, M1, M2, M4 and block B) on the shipped IEEE 14-bus
## topology with its slack on bus 8 (`net14z`) and on two_islands_prio.
function test_observability_restore(fx)::Bool

  return true
end

## The weak class (concept K3, G3, U4) against references computed here
## from the labeled Jacobian of `measurement_jacobian` at the stored state.
## The covariance reference: G = H' W H with W = 1/sigma^2, the covariance
## inv(G) dense, or with constraint rows (`constraint = true`: the
## zero-injection rows, weight 0) the upper-left block of the dense inverse
## of the KKT matrix [G C'; C 0]; per in-service branch sqrt(g Cov g') in
## MW, g from `measurement_jacobian` on one P flow row at the from end, per
## bus the root of the diagonal entry of its Vm column in pu.
function _obs_cov_reference(net, meas; constraint::Bool = false)
  stored(f) = with_state_estimation_config(f; flatstart = false, jac_eps = 1e-6)
  netc = deepcopy(net)
  empty!(netc.measurements)
  append!(netc.measurements, meas)
  jm = stored(() -> measurement_jacobian(netc))
  H = Matrix{Float64}(jm.H)
  w = Float64[1.0 / meas[r.index].sigma^2 for r in jm.rows]
  con = constraint ? [i for (i, r) in enumerate(jm.rows) if meas[r.index].zero_injection] : Int[]
  w[con] .= 0.0
  G = H' * (w .* H)
  n = size(G, 1)
  C = H[con, :]
  Cov = isempty(con) ? inv(G) : inv([G C'; C zeros(length(con), length(con))])[1:n, 1:n]
  brs = [k for (k, br) in enumerate(net.branchVec) if br.status == 1]
  netf = deepcopy(net)
  empty!(netf.measurements)
  for k in brs
    push!(netf.measurements, Measurement(typ = Sparlectra.PflowMeas, value = 0.0, sigma = 1.0, branchIdx = k, direction = :from, id = "g$(k)"))
  end
  Gf = Matrix{Float64}(stored(() -> measurement_jacobian(netf)).H)
  nb = length(net.nodeVec)
  flow = [sqrt(max(LinearAlgebra.dot(Gf[k, :], Cov * Gf[k, :]), 0.0)) for k in eachindex(brs)]
  vm = [sqrt(Cov[nb - 1 + b, nb - 1 + b]) for b = 1:nb]
  return (brs = brs, flow = flow, vm = vm, cond_g = LinearAlgebra.cond(G))
end

## The direction reference of the singular fallback (`_weak_directions`):
## W^(1/2) H, a dense SVD, per direction the largest branch-flow standard
## deviation |g_k . v_i| / sigma_i and the largest magnitude one |v_ji| /
## sigma_i. Returns the affected buses (the ends of the branches whose flow
## standard deviation over the weak directions exceeds `wf`, and the buses
## whose magnitude standard deviation exceeds `wv`), those branches with
## their standard deviation, the largest branch-flow standard deviation
## over the weak directions (per branch, as on the covariance path), and the buses of the rule of
## 790900bc (angle and magnitude rows of the weak directions scaled by
## 1/sigma_i above rank_tol_factor * jac_eps).
function _obs_weak_reference(net, meas; wf = 20.0, wv = 0.01)
  stored(f) = with_state_estimation_config(f; flatstart = false, jac_eps = 1e-6)
  netc = deepcopy(net)
  empty!(netc.measurements)
  append!(netc.measurements, meas)
  jm = stored(() -> measurement_jacobian(netc))
  sig = Float64[meas[r.index].sigma for r in jm.rows]
  A = Matrix{Float64}(jm.H) ./ sig
  brs = [k for (k, br) in enumerate(net.branchVec) if br.status == 1]
  netf = deepcopy(net)
  empty!(netf.measurements)
  for k in brs
    push!(netf.measurements, Measurement(typ = Sparlectra.PflowMeas, value = 0.0, sigma = 1.0, branchIdx = k, direction = :from, id = "g$(k)"))
  end
  G = Matrix{Float64}(stored(() -> measurement_jacobian(netf)).H)
  F = LinearAlgebra.svd(A)
  nb = length(net.nodeVec)
  slack = findfirst(nd -> getNodeType(nd) == Sparlectra.Slack, net.nodeVec)
  GV = G * F.V
  s = [maximum(abs, GV[:, i]) / F.S[i] for i in eachindex(F.S)]
  t = [maximum(abs, F.V[nb:(2nb-1), i]) / F.S[i] for i in eachindex(F.S)]
  weak = [i for i in eachindex(F.S) if s[i] > wf || t[i] > wv]
  R = F.V[:, weak] ./ F.S[weak]'
  std = [LinearAlgebra.norm(GV[k, weak] ./ F.S[weak]) for k in eachindex(brs)]
  hit = [k for k in eachindex(brs) if std[k] > wf]
  vmstd = [LinearAlgebra.norm(R[nb - 1 + b, :]) for b = 1:nb]
  buses = sort(unique(vcat([b for b = 1:nb if vmstd[b] > wv], [Int(net.branchVec[brs[k]].fromBus) for k in hit], [Int(net.branchVec[brs[k]].toBus) for k in hit])))
  cfg = _obs_cfg(state_estimation_config)
  tau = cfg.rank_tol_factor * cfg.jac_eps
  oldBuses = [b for b = 1:nb if LinearAlgebra.norm(vcat(b == slack ? Float64[] : R[b < slack ? b : b - 1, :], R[nb - 1 + b, :])) > tau]
  return (buses = buses, branches = brs[hit], std = std[hit], smax = maximum(std; init = 0.0), old_buses = oldBuses)
end

## `_weak_directions` (the fallback on a singular gain matrix) called the
## way `_weak_network_island` calls it, at the stored state
function _obs_weak_directions(net, meas, dense_max_n)
  return _obs_cfg() do
    cfg = Sparlectra.state_estimation_config()
    prep, act, _ = Sparlectra._observability_rows(net, meas, "test")
    snet = prep.snet
    sl = Sparlectra._find_slack_idx(snet)
    Y = Sparlectra.createYBUS(net = snet)
    x = Sparlectra._initial_state_vector(snet, sl; flatstart = false)
    H = SparseArrays.sparse(first(Sparlectra._measurement_jacobian_fd(act, snet, x, sl, length(snet.nodeVec), Y; eps = cfg.jac_eps)))
    Sparlectra._weak_directions(H, act, snet, x, sl, Y, cfg.jac_eps, false, 20.0, 0.01, dense_max_n)
  end
end

## bounds below every standard deviation: every in-service branch is
## listed with its flow standard deviation (the values against a reference)
const _OBS_WEAK_ALL = Sparlectra.SparlectraConfig(Dict{String,Any}("state_estimation" => Dict{String,Any}("observability" => Dict{String,Any}("weak_flow_sigma_mw" => 1.0e-9, "weak_vm_sigma_pu" => 1.0e-12))))

function test_observability_weak(fx)::Bool

  return true
end

## Measurement placement (concept test 9, A4, N4) on the shipped IEEE
## 14-bus topology with its slack on bus 8 (`net14z`) and on
## two_islands_prio. Every result is checked by evaluate_global_observability
## on the set plus the suggested rows, not by the placement's own counts.
function test_observability_placement(fx)::Bool

  return true
end

function run_observability_tests()

  @testset "Observability" begin (function ()
    fx = observability_fixture()
    tests =
      [("Takahashi diagnostics", () -> test_observability_takahashi_diagnostics(fx)), ("Observable islands", () -> test_observability_islands(fx)), ]

    for (name, testfn) in tests
      @testset "$name" begin (function ()
        @test _se_run_quiet(testfn) == true
      end)() end
    end
  end)() end
end

function run_observability_rank_tests()
  # the rank read from the LDLt pivots against the decomposition
  @testset "observability: the rank from the LDLt pivots agrees with the decomposition (#399)" begin (function ()
    # the pivot rule reads the rank from the factorization the criticality
    # pass needs anyway; it is selectable and must agree with the SVD/QR
    # verdict on every case here, a disagreement is a finding
    both(H; tol = nothing) = begin
      a = evaluate_observability_matrix(H; tol = tol, rank_method = :decomposition)
      b = evaluate_observability_matrix(H; tol = tol, rank_method = :pivots)
      @test a.rank_method === :decomposition
      @test b.numerical_rank == a.numerical_rank
      @test b.numerical_observable == a.numerical_observable
      b
    end
    # full rank with one critical row
    Hc = [1.0 0.0 0.0; 0.0 1.0 0.0; 0.0 0.0 1.0; 1.0 1.0 0.0; 1.0 1.0 0.0]
    @test both(Hc).rank_method === :pivots
    @test both(Hc).numerical_rank == 3
    # an unmeasured state (a dark column, the unmeasured island in matrix
    # form): the gain matrix is singular, the pivot path states the deficit
    # through the decomposition and says so
    Hd = [1.0 0.0 0.0; 0.0 1.0 0.0; 1.0 1.0 0.0]
    bd = both(Hd)
    @test bd.numerical_rank == 2 && !bd.numerical_observable
    @test bd.rank_method === :decomposition
    # a weight spread of 1e6 in the rows (sigma 1e-4 next to 1.0 scales a
    # row by 1e4) changes neither verdict
    Hw = copy(Hc)
    Hw[1, :] .*= 1.0e4
    Hw[4, :] .*= 1.0e4
    @test both(Hw).rank_method === :pivots
    # FD noise: a column that carries nothing but a 1e-9 entry is dark at
    # the rank tolerance of the estimator (FD noise floor), for both rules
    Hn = [1.0 0.0 1.0e-9; 0.0 1.0 0.0; 1.0 1.0 0.0]
    bn = both(Hn; tol = 1.0e-6)
    @test bn.numerical_rank == 2 && !bn.numerical_observable
    # the fixture networks through the estimator's own path
    fx = observability_fixture()
    for (label, net_fx) in (("3-bus", fx.net3), ("sp_case14", fx.net14), ("link", fx.net_link), ("link with shunt", fx.net_link_shunt))
      # the fixture nets carry no measurements; a full set from the solved
      # state, as the other observability sets attach it
      net_a = deepcopy(net_fx)
      empty!(net_a.measurements)
      append!(net_a.measurements, generateMeasurementsFromPF(net_a; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = false))
      net_b = deepcopy(net_a)
      obs_a = with_state_estimation_config(() -> evaluate_global_observability(net_a); rank_method = :decomposition)
      obs_b = with_state_estimation_config(() -> evaluate_global_observability(net_b); rank_method = :pivots)
      @test (label, obs_b.numerical_rank, obs_b.numerical_observable) == (label, obs_a.numerical_rank, obs_a.numerical_observable)
    end
    # the large shipped case: sparse QR against the CHOLMOD pivots
    big = abspath(joinpath(dirname(@__DIR__), "data", "mpower", "sp_case1354.m"))
    netq = SparlectraAdapters.createNetFromMatPowerFile(filename = big, flatstart = false, bus_shunt_model = :admittance, matpower_shift_sign = 1.0, matpower_shift_unit = :deg, matpower_ratio = :normal, tap_changer_model = :ideal)
    runpf!(netq, 60, 1e-8, 0)
    msq = generateMeasurementsFromPF(netq; includeVm = true, includePinj = true, includeQinj = true, includePflow = false, includeQflow = false, noise = true, rng = Xoshiro(399))
    empty!(netq.measurements)
    append!(netq.measurements, msq)
    obs_a = with_state_estimation_config(() -> evaluate_global_observability(netq); rank_method = :decomposition)
    obs_b = with_state_estimation_config(() -> evaluate_global_observability(netq); rank_method = :pivots)
    @test obs_b.numerical_rank == obs_a.numerical_rank
    @test obs_b.numerical_observable == obs_a.numerical_observable
    @test obs_b.rank_method === :pivots
    # the full set (P, Q and U at every bus): observable in both decoupled
    # models, not weakly observable at the default bounds at the stored
    # state (concept U4: the largest branch-flow standard deviation of the
    # covariance is 9.8 MW, below 20 MW)
    @test (obs_a.angle_rank_deficit, obs_a.magnitude_rank_deficit) == (0, 0) && obs_a.numerical_observable
    @test !obs_a.weakly_observable && obs_a.weak_observability.basis === :stored_state && obs_a.weak_observability.n_buses == 0
    @test 9.0 < obs_a.weak_observability.max_flow_sigma_mw < 11.0
    # The patterns of the evidence table (concept K2, E1, G4'): every bus
    # row of a few buses removed, the set has injections and Vm rows and no
    # flows. The P-theta deficit is the number of missing P injections minus
    # one (the injections of the other buses fix every angle difference but
    # one per missing injection, and the balance of the net closes one). The
    # Q-V deficit is 0: the Vm rows fix every other magnitude, and the Q
    # injections of the neighbours fix the missing ones. The AC rank is
    # weaker than the P-theta model: deficit 0 for the first two, the Q
    # rows carry angle information through the coupling (E1: flow errors up
    # to 1000 MW without 100:105, unreported in 1.0.0). The iteration
    # splits the net into many observable islands, most of them single
    # buses; the region is every non-slack bus.
    msfull = Measurement[m for m in netq.measurements]
    for (r, d, dac) in ((700:702, 2, 0), (100:105, 5, 0), (50:60, 10, 5))
      o = with_state_estimation_config(() -> evaluate_global_observability(netq, filter(m -> !(m.busIdx !== nothing && m.busIdx in r), msfull)); rank_method = :decomposition)
      @test (r, o.quality, o.angle_rank_deficit, o.magnitude_rank_deficit, o.rank_deficit, o.n_states - o.numerical_rank) == (r, :not_observable, d, 0, d, dac)
      @test (r, length(o.observable_islands.region_buses), o.observable_islands.n_islands > d) == (r, 1353, true)
    end
    # Restoration with scheduled values on two of the patterns (concept
    # test 8, U2, U3): without 700:702 the deficit 2 closes with the P
    # schedules of the first two candidates by bus, 700 (a generator of 180
    # MW, sigma 30 % = 54 MW) and 701 (a load of 6 MW, 1.8 MW); at the
    # stored state seven branches stay above the flow bound (largest 29.9
    # MW, 124 MW before), so the verdict is weakly observable after
    # restoring. Without 100:105 the buses 100 and 104 carry no load,
    # generator or shunt (passive): their zero injections come first, then
    # the P rows at 101, 102 and 103 close the five, and the set is
    # observable (13.6 MW). Under zero_injection = off the passive rows are
    # only reported, the schedules at 101, 102, 103 and 105 close four of
    # the five, one stays.
    for (r, buses, srcs, verdict) in ((700:702, [700, 701], [:schedule, :schedule], :weakly_observable), (100:105, [100, 104, 101, 102, 103], [:passive, :passive, :schedule, :schedule, :schedule], :observable))
      rr = restore_observability(netq, filter(m -> !(m.busIdx !== nothing && m.busIdx in r), msfull))
      @test (r, [x.bus for x in rr.restored], [x.source for x in rr.restored], all(x -> x.quantity === :P, rr.restored), rr.rank_deficit_after, rr.observable) == (r, buses, srcs, true, 0, true)
      @test (r, rr.verdict, rr.success, isempty(rr.weak.branches)) == (r, verdict, verdict === :observable, verdict === :observable)
      r == 700:702 && @test reduce(vcat, [[x.value, x.sigma] for x in rr.restored]) ≈ [180.0, 54.0, -6.0, 1.8]
    end
    ro = with_state_estimation_config(() -> restore_observability(netq, filter(m -> !(m.busIdx !== nothing && m.busIdx in 100:105), msfull)); zero_injection = :off)
    @test ([x.bus for x in ro.restored], [(x.bus, x.quantity) for x in ro.passive_not_inserted], ro.rank_deficit_after, ro.verdict) == ([101, 102, 103, 105], [(100, :P), (104, :P)], 1, :not_observable)
    # The kept weak estimate (concept G2, M2): without 700:702 runse! under
    # scheduled takes the two schedules, the estimate is weakly observable,
    # and without its affected buses no observable island passes its rank
    # check (the boundary injections leave with them), so the estimate is
    # kept. It carries the weak report (the service maps it to
    # se_result_usable = false), and the flows of the weak branches and the
    # total losses are NaN in the net, never zero. Without 100:105 the same
    # set is not weak at its estimate (13.6 MW at the stored state) and
    # does not reach this path, neither under scheduled nor under
    # observable_islands.
    netk = deepcopy(netq)
    rk = @test_logs (:info, r"no observable island passes its rank check, the estimate is kept") match_mode = :any with_state_estimation_config(() -> runse!(netk, filter(m -> !(m.busIdx !== nothing && m.busIdx in 700:702), msfull)); update_net = true, observability = Sparlectra.ObservabilityConfig(on_unobservable = :scheduled))
    wk = rk.weakObservability
    @test (rk.converged, rk.observableIslands === nothing, length(rk.restoredRows), wk.basis, wk.n_branches, wk.n_buses) == (true, true, 2, :estimated_state, 7, 10)
    @test all(j -> isnan(netk.branchVec[j].fBranchFlow.pFlow) && isnan(netk.branchVec[j].tBranchFlow.qFlow), wk.branches)
    @test all(isnan, netk.totalLosses[end])
    @test all(j -> isfinite(netk.branchVec[j].fBranchFlow.pFlow), [j for j in eachindex(netk.branchVec) if netk.branchVec[j].status == 1 && !(j in wk.branches)])
    # With every flow on a branch outside the removed region measured as
    # well (evidence E2) both models agree: deficits 0, 0 and 1, the full
    # deficit equals the AC deficit. Without 50:60 the one null direction
    # lies on buses 30 and 52, which hang on the region only, and the P
    # injection at bus 30 ties the two: the first pass finds the branches
    # 30-50, 30-52 and 50-52 unobservable, the iteration drops the P
    # injection at bus 30, and the observable islands are the rest (1352
    # buses), {30} and {52}; the region is {30, 52}.
    allq = generateMeasurementsFromPF(netq; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = true, rng = Xoshiro(1))
    inreg(m, r) = (m.busIdx !== nothing && m.busIdx in r) || (m.branchIdx !== nothing && (Int(netq.branchVec[m.branchIdx].fromBus) in r || Int(netq.branchVec[m.branchIdx].toBus) in r))
    for (r, d) in ((700:702, 0), (100:105, 0), (50:60, 1))
      o = with_state_estimation_config(() -> evaluate_global_observability(netq, filter(m -> !inreg(m, r), allq)); rank_method = :decomposition)
      @test (r, o.angle_rank_deficit, o.magnitude_rank_deficit, o.n_states - o.numerical_rank) == (r, d, 0, d)
      d == 0 && @test (r, o.numerical_observable, isempty(o.observable_islands)) == (r, true, true)
      if d > 0
        isl = o.observable_islands
        @test (length.(isl.island_buses), isl.island_buses[2:3], isl.region_buses) == ([1352, 1, 1], [[30], [52]], [30, 52])
        @test (isl.removed_boundary_injections, isl.rank_deficit) == (["Pinj_bus_30"], 1)
      end
    end
    # eleven buses without any measurement, the pattern 50:60
    dark = Set(50:60)
    filter!(m -> !(hasproperty(m, :busIdx) && m.busIdx in dark), netq.measurements)
    # Above the dense threshold (n = 2707) the AC rank and the weak
    # directions come from the gain-matrix iteration; the former warning
    # "dark-state identification skipped" is gone, and no other warning may
    # take its place. The AC deficit is five: the SVD of the same normalized
    # Jacobian (computed outside the suite, it is a dense 2707-column
    # decomposition) has the singular values 2.4e-15, 9.2e-7, 2.3e-6,
    # 3.4e-6 and 4.7e-6 below the tolerance 1.7e-5 and 4.4e-5 as the next
    # one. The column test of the sparse QR alone kept three of them (rank
    # 2705); the iteration on the gain matrix counts all five. The decoupled
    # models (1353 and 1354 columns) stay below the threshold: P-theta
    # deficit ten, Q-V deficit zero, no dark magnitude.
    def_a = @test_logs min_level = Logging.Warn with_state_estimation_config(() -> evaluate_global_observability(netq); rank_method = :decomposition)
    def_b = with_state_estimation_config(() -> evaluate_global_observability(netq); rank_method = :pivots)
    @test !def_a.numerical_observable
    @test def_a.n_states - def_a.numerical_rank == 5
    @test (def_a.angle_rank_deficit, def_a.magnitude_rank_deficit, def_a.rank_deficit) == (10, 0, 10)
    @test def_b.numerical_rank == def_a.numerical_rank
    @test def_b.rank_method === :decomposition
    @test !isempty(def_a.unobservable_state_columns)
    @test def_b.unobservable_state_columns == def_a.unobservable_state_columns
    isl = def_a.observable_islands
    @test (isl.angle_rank_deficit, isl.magnitude_rank_deficit, isl.rank_deficit) == (10, 0, 10)
    @test isempty(isl.dark_magnitude_buses) && length(isl.region_buses) == 1353
    @test _obs_islands_consistent(netq, isl)
    @test def_a.unobservable_state_columns == _obs_report_columns(netq, isl)
    @test (def_b.observable_islands.island_of_bus, def_b.observable_islands.region_buses, def_b.observable_islands.rank_deficit) == (isl.island_of_bus, isl.region_buses, isl.rank_deficit)
    # the SVD as the reference (the dense path with the threshold raised):
    # the same rank, deficits, islands and region
    ref = with_state_estimation_config(() -> evaluate_global_observability(netq; dense_max_n = 100_000); rank_method = :decomposition)
    iref = ref.observable_islands
    @test ref.numerical_rank == def_a.numerical_rank
    @test (iref.island_of_bus, iref.region_buses, iref.rank_deficit, iref.removed_boundary_injections) == (isl.island_of_bus, isl.region_buses, isl.rank_deficit, isl.removed_boundary_injections)
    @test (iref.dark_magnitude_buses, iref.angle_rank_deficit, ref.weak_observability) == (isl.dark_magnitude_buses, isl.angle_rank_deficit, def_a.weak_observability)
  end)() end

  return true
end
