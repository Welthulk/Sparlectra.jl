# Copyright 2023–2026 Udo Schmitz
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

# file: lib/SparlectraAdapters/test/test_factorized_linear_solver.jl
# purpose: tests the umfpack_reuse linear-solver backend of the rectangular
#          Newton step: UMFPACK equivalence, factorization reuse,
#          pattern-drift guards, singular fallback, the estimator's linear
#          solver. KLU is the sparse LU of power mode through a package
#          extension (loaded by `using KLU`); the last testset below runs it
#          when KLU is loadable and says so.

using Sparlectra
const _KLU_AVAILABLE = Base.find_package("KLU") !== nothing
_KLU_AVAILABLE && @eval using KLU
using Test
using SparseArrays
using LinearAlgebra
using Random

function _reuse_two_island_net()::Net
  island_net = Net(name = "reuse_islands", baseMVA = 100.0)
  for busName in ("A1", "A2", "B1", "B2")
    addBus!(net = island_net, busName = busName, vn_kV = 110.0)
  end
  addPIModelACLine!(net = island_net, fromBus = "A1", toBus = "A2", r_pu = 0.01, x_pu = 0.10, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = island_net, fromBus = "B1", toBus = "B2", r_pu = 0.01, x_pu = 0.10, b_pu = 0.0, status = 1)
  addProsumer!(net = island_net, busName = "A1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "A1")
  addProsumer!(net = island_net, busName = "A2", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
  addProsumer!(net = island_net, busName = "B1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "B1")
  addProsumer!(net = island_net, busName = "B2", type = "ENERGYCONSUMER", p = 8.0, q = 2.0)
  return island_net
end

function run_factorized_linear_solver_tests()

  @testset "Q-limit active-set pattern change re-analyzes" begin (function ()
    net = createTest3BusNet()
    setQLimits!(net = net, qmin_MVar = -1.0, qmax_MVar = 1.0, busName = "STATION1")
    # the old path explicitly (power_flow.jacobian_fixed_pattern: false)
    _, erg = runpf!(net, 20, 1e-6, 0; method = :rectangular, linear_solver = :umfpack_reuse, jacobian_fixed_pattern = :off)
    @test erg == 0
    @test getNodeType(net.nodeVec[2]) == Sparlectra.PQ
    status = Sparlectra.rectangular_pf_status(net)
    @test status.linear_solver === :umfpack_reuse
    @test status.linear_solver_analyze_count >= 2
    @test (status.jacobian_fixed_pattern, status.jacobian_fixed_pattern_mode, status.jacobian_fixed_pattern_reason) == (false, :off, :off)
    state(n) = [b._vm_pu * cis(deg2rad(b._va_deg)) for b in n.nodeVec]
    types(n) = [getNodeType(b) for b in n.nodeVec]

    # Fixed Jacobian pattern (power_flow.jacobian_fixed_pattern, 1.2.3).
    # The builder: with fixed_pattern the PV and the all-PQ type vectors give
    # one pattern, and the values equal the structural build of each type
    # vector (only explicit zeros are added). Nonzero injection derivatives,
    # so the chain-rule entries are in the comparison too.
    ref = createTest3BusNet()
    runpf!(ref, 20, 1e-10, 0; qlimits_enabled = false)
    Y = createYBUS(net = ref, sparse = true)
    V = Sparlectra.buildVoltageVector(ref)
    nt = types(ref)
    slack = findfirst(==(Sparlectra.Slack), nt)
    bt_pv = [t == Sparlectra.PV ? :PV : :PQ for t in nt]
    bt_pq = fill(:PQ, length(V))
    @test count(==(:PV), bt_pv) >= 1   # precondition: a PV row to switch
    nb = length(V)
    build(bt; kw...) = Sparlectra.build_rectangular_jacobian_pq_pv(Y, V, bt, abs.(V), slack; dPinj_dVm = fill(0.3, nb), dQinj_dVm = fill(-0.2, nb), structural_pattern = true, kw...)
    Jf_pv = build(bt_pv; fixed_pattern = true)
    Jf_pq = build(bt_pq; fixed_pattern = true)
    @test (Jf_pv.colptr, Jf_pv.rowval) == (Jf_pq.colptr, Jf_pq.rowval)
    @test nnz(Jf_pv) > nnz(build(bt_pv))
    @test Matrix(Jf_pv) == Matrix(build(bt_pv)) && Matrix(Jf_pq) == Matrix(build(bt_pq))
    # the in-place replay survives a type flip without invalidation
    asm = Sparlectra.RectangularJacobianAssembly()
    asm.fixed_pattern = true
    J1 = build(bt_pv; assembly = asm)
    J2 = build(bt_pq; assembly = asm)
    @test J2 === J1 && asm.valid
    @test nonzeros(J2) == nonzeros(Jf_pq)
    # distributed slack: a new participant set with the same number of
    # participants (power mode between solves) gives the same emit count; the
    # replay must rebuild instead of writing -alpha into the old rows
    others = [i for i in 1:nb if i != slack]
    gt = NamedTuple{(:bus, :gen_index, :weight, :alpha),Tuple{Int,Int,Float64,Float64}}[]
    dsl_at(bus) = Sparlectra.DistributedSlackState([i == bus ? 0.6 : (i == slack ? 0.4 : 0.0) for i in 1:nb], :pg_weighted, true, gt, 0)
    asm_dsl = Sparlectra.RectangularJacobianAssembly()
    asm_dsl.fixed_pattern = true
    build(bt_pv; assembly = asm_dsl, dslack = dsl_at(others[1]))
    J_moved = build(bt_pv; assembly = asm_dsl, dslack = dsl_at(others[2]))
    @test Matrix(J_moved) == Matrix(build(bt_pv; fixed_pattern = true, dslack = dsl_at(others[2])))

    # The run: the switch of STATION1 keeps the one analysis, same result
    fixed_net = createTest3BusNet()
    setQLimits!(net = fixed_net, qmin_MVar = -1.0, qmax_MVar = 1.0, busName = "STATION1")
    _, erg = runpf!(fixed_net, 20, 1e-6, 0; method = :rectangular, linear_solver = :umfpack_reuse, jacobian_fixed_pattern = :on)
    @test erg == 0
    st = Sparlectra.rectangular_pf_status(fixed_net)
    @test st.jacobian_fixed_pattern && st.qlimit_active_set_changes > 0
    @test (st.jacobian_fixed_pattern_reason, st.jacobian_fixed_pattern_line) == (:on, "on (true)")
    @test (st.linear_solver_analyze_count, st.linear_solver_fallback_count) == (1, 0)
    @test types(fixed_net) == types(net)
    @test maximum(abs.(state(fixed_net) .- state(net))) <= 1e-8

    # sp_case300 from the flat start (three PV/PQ switches), with and
    # without distributed slack. The default `auto` with the threshold
    # lowered to the 300 buses of the case: same bus types, same state, one
    # analysis across the switches. The default threshold (5000 buses)
    # keeps the old path: the analysis count and the state of `false`, bit
    # for bit.
    path300 = joinpath(dirname(@__DIR__), "data", "mpower", "sp_case300.m")
    for dsl in (false, true)
      c1 = SparlectraAdapters.createNetFromMatPowerFile(filename = path300)
      runpf!(c1, 30, 1e-8, 0; opt_flatstart = true, distributed_slack_enabled = dsl, jacobian_fixed_pattern = :off)
      fx = SparlectraAdapters.createNetFromMatPowerFile(filename = path300)
      _, erg = runpf!(fx, 30, 1e-8, 0; opt_flatstart = true, distributed_slack_enabled = dsl, jacobian_fixed_pattern_min_buses = 300)
      @test erg == 0
      st_c1 = Sparlectra.rectangular_pf_status(c1)
      st = Sparlectra.rectangular_pf_status(fx)
      @test st.qlimit_active_set_changes > 0 && st_c1.linear_solver_analyze_count > 1
      @test (st.linear_solver_analyze_count, st.linear_solver_fallback_count) == (1, 0)
      @test (st.jacobian_fixed_pattern_mode, st.jacobian_fixed_pattern_reason, st.jacobian_fixed_pattern_line) == (:auto, :auto_threshold, "on (auto, 300 buses, threshold 300)")
      @test types(fx) == types(c1)
      @test maximum(abs.(state(fx) .- state(c1))) <= 1e-8
      below = SparlectraAdapters.createNetFromMatPowerFile(filename = path300)
      runpf!(below, 30, 1e-8, 0; opt_flatstart = true, distributed_slack_enabled = dsl)
      st_below = Sparlectra.rectangular_pf_status(below)
      @test (st_below.jacobian_fixed_pattern, st_below.jacobian_fixed_pattern_reason) == (false, :auto_below_threshold)
      @test (st_below.linear_solver_analyze_count, st_below.linear_solver_refactor_count) == (st_c1.linear_solver_analyze_count, st_c1.linear_solver_refactor_count)
      @test state(below) == state(c1) && st_below.mismatch_history == st_c1.mismatch_history
    end

    # linear_solver umfpack keeps no factorisation: no effect, the status
    # says so, and the verbose run log names the reason
    um = createTest3BusNet()
    log = mktemp() do tmp, io
      redirect_stdout(io) do
        runpf_rectangular!(um; maxiter = 20, tol = 1e-8, verbose = 1, linear_solver = :umfpack, jacobian_fixed_pattern = :on)
      end
      close(io)
      read(tmp, String)
    end
    @test occursin("Fixed Jacobian pattern ignored: linear_solver umfpack keeps no factorisation", log)
    st = Sparlectra.rectangular_pf_status(um)
    @test st.jacobian_fixed_pattern == false && st.linear_solver_analyze_count == 0
    @test st.jacobian_fixed_pattern_reason === :no_context
  end)() end

  @testset "power mode: KLU extension and power_mode_lu" begin (function ()
    path = joinpath(dirname(@__DIR__), "data", "mpower", "sp_case118.m")
    state(n) = [b._vm_pu * cis(deg2rad(b._va_deg)) for b in n.nodeVec]
    lu_status(n) = Sparlectra.rectangular_pf_status(n)
    ref_net = SparlectraAdapters.createNetFromMatPowerFile(filename = path)
    it_ref, erg_ref = runpf!(ref_net, 30, 1e-10, 0; qlimits_enabled = false)
    @test erg_ref == 0
    # without the extension (hook cleared, as in a session without
    # `using KLU`): auto is UMFPACK without a decision, klu falls back to
    # UMFPACK with one warning naming the extension
    saved = Sparlectra._POWER_MODE_LINEAR_CONTEXT[]
    try
      Sparlectra._POWER_MODE_LINEAR_CONTEXT[] = nothing
      @test Sparlectra.power_mode_linear_solver_backend() === :umfpack_reuse
      net = SparlectraAdapters.createNetFromMatPowerFile(filename = path)
      runpf!(net, 30, 1e-10, 0; qlimits_enabled = false, power_mode = true)
      st = lu_status(net)
      @test (st.power_mode_lu, st.power_mode_lu_choice, st.power_mode_lu_source) == (:auto, :umfpack, :klu_not_loaded)
      @test isnan(st.power_mode_lu_klu_est_flops)
      @test maximum(abs.(state(net) .- state(ref_net))) <= 1e-12
      net = SparlectraAdapters.createNetFromMatPowerFile(filename = path)
      @test_logs (:warn, r"SparlectraKLUExt") match_mode = :any runpf!(net, 30, 1e-10, 0; qlimits_enabled = false, power_mode = true, power_mode_lu = :klu)
      @test lu_status(net).power_mode_lu_choice === :umfpack
    finally
      Sparlectra._POWER_MODE_LINEAR_CONTEXT[] = saved
    end
    @test_throws ArgumentError runpf!(SparlectraAdapters.createNetFromMatPowerFile(filename = path), 30, 1e-10, 0; qlimits_enabled = false, power_mode = true, power_mode_lu = :pardiso)
    # Fixed Jacobian pattern in power mode, Q limits on (sp_case300 switches
    # three buses from the flat start). Fresh nets, because the power-mode
    # counters add up over the solves of one net. UMFPACK pivots in every
    # refactorization and keeps its one analysis across the switches and
    # across solves. KLU refactorizes on its old pivots, so it factorizes
    # afresh whenever the bus types differ from those of its last analysis,
    # also at the start of the next solve: as many analyses as without the
    # switch, never a fallback.
    path300 = joinpath(dirname(@__DIR__), "data", "mpower", "sp_case300.m")
    # (KLU only when loadable; the line below says whether it ran)
    for lu in (_KLU_AVAILABLE ? (:umfpack, :klu) : (:umfpack,))
      c1 = SparlectraAdapters.createNetFromMatPowerFile(filename = path300)
      fx = SparlectraAdapters.createNetFromMatPowerFile(filename = path300)
      for round in 1:2
        runpf!(c1, 30, 1e-8, 0; opt_flatstart = true, power_mode = true, power_mode_lu = lu, jacobian_fixed_pattern = :off)
        _, erg = runpf!(fx, 30, 1e-8, 0; opt_flatstart = true, power_mode = true, power_mode_lu = lu, jacobian_fixed_pattern = :on)
        @test erg == 0 && lu_status(fx).qlimit_active_set_changes > 0
        @test maximum(abs.(state(fx) .- state(c1))) <= 1e-8
        @test [getNodeType(b) for b in fx.nodeVec] == [getNodeType(b) for b in c1.nodeVec]
        ctx_c1 = c1._power_cache.linear_ctx
        ctx = fx._power_cache.linear_ctx
        @test ctx.fallback_count == 0 && lu_status(fx).jacobian_fixed_pattern
        if lu === :umfpack
          @test ctx.analyze_count == 1 && ctx_c1.analyze_count > round
        else
          @test ctx.analyze_count == ctx_c1.analyze_count && ctx.analyze_count >= 2 * round
        end
      end
    end
    if !_KLU_AVAILABLE
      println("      power mode KLU extension: SKIPPED (KLU.jl not loadable in this session)")
      return nothing
    end
    println("      power mode KLU extension: RAN")
    @test Sparlectra.power_mode_linear_solver_backend() === :klu
    # the rule of auto: KLU up to the threshold of KLU's symbolic flop
    # estimate, UMFPACK above
    thr = Sparlectra.POWER_MODE_LU_KLU_MAX_FLOPS
    @test Sparlectra._power_mode_lu_choice(thr) === :klu && Sparlectra._power_mode_lu_choice(nextfloat(thr)) === :umfpack
    # every value gives the same solution; klu and umfpack say so, auto
    # decides on the first solve from the symbolic estimate (sp_case118 is
    # far below the threshold: KLU)
    for (lu, backend) in ((:klu, :klu), (:umfpack, :umfpack_reuse), (:auto, :klu))
      net = SparlectraAdapters.createNetFromMatPowerFile(filename = path)
      prof = Dict{Symbol,Any}()
      it_pm, erg_pm = runpf!(net, 30, 1e-10, 0; qlimits_enabled = false, power_mode = true, power_mode_lu = lu, performance_profile = prof)
      @test erg_pm == 0 && it_pm == it_ref
      @test maximum(abs.(state(net) .- state(ref_net))) <= 1e-12
      st = lu_status(net)
      @test st.power_mode_lu === lu && prof[:linear_solver_backend] === backend
      @test Sparlectra._newton_context_backend(net._power_cache.linear_ctx) === backend
      if lu === :auto
        @test st.power_mode_lu_source === :decided && st.power_mode_lu_choice === :klu
        @test 0 < st.power_mode_lu_klu_est_flops <= thr && occursin("KLU symbolic estimate", st.power_mode_lu_line)
      else
        @test st.power_mode_lu_source === :configured && isnan(st.power_mode_lu_klu_est_flops)
      end
    end
    # warm solves on the same net: KLU refactors on the kept analysis; under
    # auto the second solve takes the decision of the first, also after a
    # branch outage (once per network), on a copy of the net (the N-1 and
    # scenario workers) and not after reset_power_mode!
    for lu in (:klu, :auto)
      net = SparlectraAdapters.createNetFromMatPowerFile(filename = path)
      runpf!(net, 30, 1e-10, 0; qlimits_enabled = false, power_mode = true, power_mode_lu = lu)
      first_status = lu_status(net)
      fresh = SparlectraAdapters.createNetFromMatPowerFile(filename = path)
      for (a, b) in zip(net.nodeVec, fresh.nodeVec)
        a._vm_pu = b._vm_pu
        a._va_deg = b._va_deg
      end
      worker = deepcopy(net)
      it2, erg2 = runpf!(net, 30, 1e-10, 0; qlimits_enabled = false, power_mode = true, power_mode_lu = lu)
      @test erg2 == 0 && it2 == it_ref
      @test maximum(abs.(state(net) .- state(ref_net))) <= 1e-12
      ctx = net._power_cache.linear_ctx
      @test ctx.analyze_count == 1 && ctx.refactor_count >= it_ref && ctx.fallback_count == 0
      st = lu_status(net)
      @test st.power_mode_lu_choice === first_status.power_mode_lu_choice
      lu === :klu && continue
      @test st.power_mode_lu_source === :earlier_decision && st.power_mode_lu_klu_est_flops == first_status.power_mode_lu_klu_est_flops
      @test occursin("earlier solve", st.power_mode_lu_line)
      setBranchStatus!(net.branchVec[1], false)
      runpf!(net, 30, 1e-10, 0; qlimits_enabled = false, power_mode = true)
      @test lu_status(net).power_mode_lu_source === :earlier_decision
      runpf!(worker, 30, 1e-10, 0; qlimits_enabled = false, power_mode = true)
      @test lu_status(worker).power_mode_lu_source === :earlier_decision
      # from the file start again (a converged state needs no factorization,
      # and a solve without one decides nothing)
      Sparlectra.reset_power_mode!(net)
      for (a, b) in zip(net.nodeVec, fresh.nodeVec)
        a._vm_pu = b._vm_pu
        a._va_deg = b._va_deg
      end
      runpf!(net, 30, 1e-10, 0; qlimits_enabled = false, power_mode = true)
      @test lu_status(net).power_mode_lu_source === :decided
    end
    # island path: the island nets are fresh in every solve and record
    # into the memo of the caller's network, one decision per island
    island_net = _reuse_two_island_net()
    for round in 1:2
      _, erg = runpf!(island_net, 20, 1e-8, 0; islands_enabled = true, power_mode = true)
      @test erg == 0
      rows = lu_status(island_net).power_mode_lu_islands
      @test length(rows) == 2
      @test all(r -> r.source === (round == 1 ? :decided : :earlier_decision), rows)
      @test occursin("island 1:", lu_status(island_net).power_mode_lu_line) && occursin("island 2:", lu_status(island_net).power_mode_lu_line)
    end
    @test sort(collect(keys(island_net._power_cache.lu_memo.decisions))) == [1, 3]
  end)() end
end
