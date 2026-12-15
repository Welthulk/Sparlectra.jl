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

# file: test/test_factorized_linear_solver.jl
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
  @testset "umfpack_reuse equivalence and counters" begin (function ()
    net_umf = createTest3BusNet()
    _, erg_umf = runpf!(net_umf, 20, 1e-8, 0; method = :rectangular, linear_solver = :umfpack)
    net_reuse = createTest3BusNet()
    _, erg_reuse = runpf!(net_reuse, 20, 1e-8, 0; method = :rectangular, linear_solver = :umfpack_reuse)
    @test erg_umf == 0
    @test erg_reuse == 0
    for i in eachindex(net_umf.nodeVec)
      @test isapprox(net_umf.nodeVec[i]._vm_pu, net_reuse.nodeVec[i]._vm_pu; atol = 1e-10)
      @test isapprox(net_umf.nodeVec[i]._va_deg, net_reuse.nodeVec[i]._va_deg; atol = 1e-10)
    end
    status_umf = Sparlectra.rectangular_pf_status(net_umf)
    status_reuse = Sparlectra.rectangular_pf_status(net_reuse)
    @test status_umf.status == status_reuse.status
    @test status_umf.linear_solver === :umfpack
    @test status_reuse.linear_solver === :umfpack_reuse
    @test status_reuse.linear_solver_analyze_count >= 1
    @test status_reuse.linear_solver_fallback_count == 0
    @test status_umf.linear_solver_analyze_count == 0
    @test status_umf.linear_solver_refactor_count == 0
    # one more reuse run without Q limits: with the structural
    # (value-independent) Jacobian pattern exactly one symbolic analysis
    # runs, everything else is numeric refactorization
    net = createTest3BusNet()
    _, erg = runpf!(net, 20, 1e-10, 0; method = :rectangular, linear_solver = :umfpack_reuse, qlimits_enabled = false)
    @test erg == 0
    status = Sparlectra.rectangular_pf_status(net)
    @test status.linear_solver_analyze_count == 1
    @test status.linear_solver_refactor_count >= 1
    @test status.linear_solver_fallback_count == 0
  end)() end


  @testset "Singular system falls back to the umfpack chain" begin (function ()
    ctx = UmfpackReuseNewtonContext()
    J_singular = sparse([1.0 1.0; 1.0 1.0])
    rhs = [1.0, 1.0]
    x = solve_newton_factorized!(ctx, J_singular, rhs; pattern_changed = false)
    @test ctx.fallback_count >= 1
    @test ctx.fact === nothing
    @test all(isfinite, x)
    # The context recovers after a fallback: the next solve re-analyzes.
    J_ok = sparse([2.0 0.0; 0.0 3.0])
    x_ok = solve_newton_factorized!(ctx, J_ok, [2.0, 3.0]; pattern_changed = false)
    @test ctx.analyze_count >= 1
    @test norm(J_ok * x_ok - [2.0, 3.0]) < 1e-12
  end)() end

  @testset "State estimation linear solver: umfpack default, klu switch" begin (function ()
    @test Sparlectra.StateEstimationConfig(Dict{String,Any}()).linear_solver === :umfpack
    raw_klu = Dict{String,Any}("state_estimation" => Dict{String,Any}("linear_solver" => "klu"))
    @test Sparlectra.StateEstimationConfig(raw_klu).linear_solver === :klu
    raw_bad = Dict{String,Any}("state_estimation" => Dict{String,Any}("linear_solver" => "nonsense"))
    @test_throws ArgumentError Sparlectra.StateEstimationConfig(raw_bad)
    # the default is UMFPACK even in a session that loaded KLU for power
    # mode (this file loads it when it can): the estimator's arithmetic
    # must not depend on what else the session loaded
    @test Sparlectra._newton_context_backend(Sparlectra._SENormalEquationsSolver().lu_ctx) === :umfpack_reuse
    scf_dir = joinpath(dirname(@__DIR__), "data", "scf")
    load14() = begin
      net = importSCF(joinpath(scf_dir, "sp_case14.scf.json"))
      readMeasurementTable!(net; file = joinpath(scf_dir, "sp_case14.measurements.csv"), zero_injection = false)
      net
    end
    ref = runse!(load14())
    # klu without the extension: UMFPACK and one warning naming the
    # extension; driven through the configuration, so the key's way into
    # the solver is what is tested
    saved = Sparlectra._POWER_MODE_LINEAR_CONTEXT[]
    try
      Sparlectra._POWER_MODE_LINEAR_CONTEXT[] = nothing
      res = @test_logs (:warn, r"SparlectraKLUExt") match_mode = :any with_state_estimation_config(() -> runse!(load14()); linear_solver = :klu)
      @test res.converged == ref.converged && res.iterations == ref.iterations
      @test res.voltages == ref.voltages
    finally
      Sparlectra._POWER_MODE_LINEAR_CONTEXT[] = saved
    end
    if _KLU_AVAILABLE
      println("      state estimation klu backend: RAN")
      @test Sparlectra._newton_context_backend(Sparlectra._SENormalEquationsSolver(:klu).lu_ctx) === :klu
      res = with_state_estimation_config(() -> runse!(load14()); linear_solver = :klu)
      @test res.converged == ref.converged && res.iterations == ref.iterations
      @test maximum(abs.(res.voltages .- ref.voltages)) <= 1e-10
    else
      println("      state estimation klu backend: SKIPPED (KLU.jl not loadable in this session)")
    end
  end)() end

  @testset "State estimation gain matrix: symmetric_gain mirrors the upper triangle" begin (function ()
    # the plain product H'WH is symmetric only up to rounding; this H
    # is chosen so it is not (precondition, otherwise the test proves
    # nothing), and then the plain G goes to LU
    rng = Random.Xoshiro(1)
    H = sprand(rng, 60, 20, 0.3)
    w = rand(rng, 60) .* 1e3
    G0 = Sparlectra._se_gain_matrix(H, w, false)
    @test !ishermitian(G0)
    @test G0 == H' * (Diagonal(w) * H)
    G = Sparlectra._se_gain_matrix(H, w, true)
    @test ishermitian(G)
    @test triu(G) == triu(G0)   # the upper triangle as computed, bit for bit
    g = H' * (w .* ones(60))
    ctx = Sparlectra._SENormalEquationsSolver()
    dx = Sparlectra._se_solve_normal_equations!(ctx, G, g)
    @test ctx.chol_analyze_count == 1 && ctx.lu_ctx.analyze_count == 0
    dx0 = Sparlectra._se_solve_normal_equations!(Sparlectra._SENormalEquationsSolver(), G0, g)
    @test norm(dx - dx0) <= 1e-10 * norm(dx0)
    @test Sparlectra.StateEstimationConfig(Dict{String,Any}()).symmetric_gain === false
    @test Sparlectra.StateEstimationConfig(Dict{String,Any}("state_estimation" => Dict{String,Any}("symmetric_gain" => true))).symmetric_gain === true
    # the key reaches the estimator: same iterations, estimates at the
    # rounding level of the other factorization
    scf_dir = joinpath(dirname(@__DIR__), "data", "scf")
    load14() = begin
      net = importSCF(joinpath(scf_dir, "sp_case14.scf.json"))
      readMeasurementTable!(net; file = joinpath(scf_dir, "sp_case14.measurements.csv"), zero_injection = false)
      net
    end
    ref = runse!(load14())
    res = with_state_estimation_config(() -> runse!(load14()); symmetric_gain = true)
    @test res.converged == ref.converged && res.iterations == ref.iterations
    @test maximum(abs.(res.voltages .- ref.voltages)) <= 1e-9
  end)() end

  @testset "compute_backend without the CUDA extension" begin (function ()
    # power_flow.compute_backend asks for the GPU; without the extension
    # (the test environment does not load CUDA) the Newton solve runs on
    # UMFPACK, gives the voltages of the CPU run bit for bit, and the status
    # names the reason. With fallback off the request is an error before
    # any step; auto without a study measurement stays on the CPU.
    if Sparlectra.gpu_status().status !== :unavailable
      println("      compute_backend without the CUDA extension: SKIPPED (the extension is loaded in this process)")
      return nothing
    end
    println("      compute_backend without the CUDA extension: RAN")
    @test Sparlectra.gpu_status().reason == "CUDA extension not loaded (load CUDA and CUDSS next to Sparlectra)"
    @test Sparlectra.gpu_advice(14).decision === :no_measurement
    scf14 = joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")
    quiet = OutputConfig(logfile_results = :off, console_summary = false, startup_latency_hint = false)
    cfg(cb) = SparlectraConfig(powerflow = PowerFlowConfig(compute_backend = cb), output = quiet)
    solve(cb) = run_sparlectra(net = Sparlectra.importSCF(scf14), config = cfg(cb))
    cpu = solve(Sparlectra.ComputeBackendConfig())
    gpu = @test_logs (:warn, r"GPU not used: CUDA extension not loaded") solve(Sparlectra.ComputeBackendConfig(mode = :gpu))
    auto = solve(Sparlectra.ComputeBackendConfig(mode = :auto))
    V(r) = Sparlectra.buildVoltageVector(r.net)
    @test gpu.final_converged && V(gpu) == V(cpu) && V(auto) == V(cpu)
    st_cpu, st_gpu, st_auto = (Sparlectra.rectangular_pf_status(r.net) for r in (cpu, gpu, auto))
    @test !hasproperty(st_cpu, :compute_backend)
    @test (st_gpu.compute_backend, st_gpu.linear_solver) === (:cpu, :umfpack_reuse)
    @test startswith(st_gpu.compute_backend_reason, "GPU not used: CUDA extension not loaded")
    @test st_auto.compute_backend_reason == st_gpu.compute_backend_reason
    # the device Newton loop of the GPU study needs the extension as well:
    # with the switch on, the run stays on the CPU, bit for bit
    dev = @test_logs (:warn, r"GPU not used: CUDA extension not loaded") Sparlectra._with_device_newton(() -> solve(Sparlectra.ComputeBackendConfig(mode = :gpu)))
    @test V(dev) == V(cpu) && startswith(Sparlectra.rectangular_pf_status(dev.net).compute_backend_reason, "GPU not used: CUDA extension not loaded")
    @test_throws ArgumentError solve(Sparlectra.ComputeBackendConfig(mode = :gpu, gpu_fallback_to_cpu = false))
    # power mode keeps its own backend; a GPU request there is named, not
    # silently ignored
    pm = run_sparlectra(net = Sparlectra.importSCF(scf14), config = SparlectraConfig(powerflow = PowerFlowConfig(compute_backend = Sparlectra.ComputeBackendConfig(mode = :gpu), power_mode = true), output = quiet))
    st_pm = Sparlectra.rectangular_pf_status(pm.net)
    @test pm.final_converged && st_pm.compute_backend === :cpu
    @test startswith(st_pm.compute_backend_reason, "power_flow.power_mode is on and uses its own backend")
    # the advisor branch behind an available GPU, with a stand-in backend
    # registered for the check and removed afterwards: no study row covers
    # the size, so auto stays on the CPU and says why
    Sparlectra._GPU_BACKEND[] = (status = () -> (status = :available, reason = "", device = "stand-in"), context = (p, f, fast, n) -> error("not used"))
    try
      @test Sparlectra._compute_backend_choice(Sparlectra.ComputeBackendConfig(mode = :auto), 14) == (use_gpu = false, reason = "auto: no GPU measurement for 14 buses, CPU")
      @test Sparlectra._compute_backend_choice(Sparlectra.ComputeBackendConfig(mode = :gpu), 14) == (use_gpu = true, reason = "GPU requested: stand-in")
    finally
      Sparlectra._GPU_BACKEND[] = nothing
    end
  end)() end

  @testset "Multi-island run carries per-island counters" begin (function ()
    island_net = _reuse_two_island_net()
    profile = Dict{Symbol,Any}()
    _, erg = runpf!(island_net, 20, 1e-8, 0; method = :rectangular, linear_solver = :umfpack_reuse, islands_enabled = true, performance_profile = profile)
    @test erg == 0
    statuses = profile[:ac_island_solver_statuses]
    @test length(statuses) == 2
    for (_, island_status) in statuses
      @test island_status.status == :converged
      @test island_status.linear_solver === :umfpack_reuse
      @test island_status.linear_solver_analyze_count >= 1
    end
  end)() end

end
