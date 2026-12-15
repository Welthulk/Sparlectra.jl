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

# file: test/test_state_estimation.jl
# purpose: tests WLS state estimation (runse!): measurement add helpers,
#          zero-injection handling, bad-data diagnostics, PMU/current
#          measurements, shunt and link handling, robust R, island-wise SE,
#          measurement CSV, the SE-to-PF chain and tap estimation; the
#          observability side lives in test/test_observability.jl

using Test
using Logging
using Sparlectra
using Random
import ZipArchives
import LinearAlgebra

function test_state_estimation_wls_first_version()::Bool
  # Verifies the baseline WLS state-estimation workflow:
  # PF reference generation, synthetic measurements, convergence, and voltage accuracy.
  @testset "State estimation WLS first version" begin (function ()
    net = createTest3BusNet()

    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    @test ite > 0

    Vref = buildVoltageVector(net)

    std = measurementStdDevs(vm = 1e-5, pinj = 1e-4, qinj = 1e-4, pflow = 1e-4, qflow = 1e-4)
    meas = generateMeasurementsFromPF(net; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = false, stddev = std, rng = MersenneTwister(42))

    @test !isempty(meas)
    @test all(m -> m.active, meas)
    # resolution: the same rows rounded to the step in table units (U in kV
    # through the bus Vn, P in MW), each within half a step of the unrounded
    # value, the sigma unchanged, other types untouched
    res = Dict(Sparlectra.VmMeas => 0.1, Sparlectra.PflowMeas => 0.5)
    mr = generateMeasurementsFromPF(net; noise = false, stddev = std, resolution = res)
    @test length(mr) == length(meas)
    for (a, b) in zip(meas, mr)
      @test a.id == b.id && a.sigma == b.sigma
      step = get(res, a.typ, 0.0)
      scale = a.typ == Sparlectra.VmMeas ? net.nodeVec[a.busIdx].comp.cVN : 1.0
      k = b.value * scale / step
      @test step == 0.0 ? a.value == b.value : (abs(k - round(k)) < 1e-9 && abs(b.value - a.value) * scale <= step / 2 + 1e-9)
    end

    result = with_state_estimation_config(max_iter = 12, tol = 1e-8, flatstart = true, jac_eps = 1e-6, update_net = true) do
      runse!(net, meas)
    end

    @test result.converged == true
    @test result.iterations > 0
    @test length(result.voltages) == length(Vref)
    @test result.objectiveJ >= 0.0
    @test result.dof == length(meas) - (2 * length(net.nodeVec) - 1)

    vm_ref = abs.(Vref)
    vm_est = abs.(result.voltages)
    @test maximum(abs.(vm_ref .- vm_est)) < 2e-4

    for i in eachindex(Vref)
      nt = getNodeType(net.nodeVec[i])
      if nt != :Slack
        @test abs(rad2deg(angle(Vref[i])) - rad2deg(angle(result.voltages[i]))) < 1e-2
      end
    end
  end)() end

  return true
end

## The start ladder (state_estimation.start_ladder, 0.60.0): a WLS from the
## flat start that does not converge is solved once more from the voltages
## stored in the net. sp_case14 with its shipped set (measured): 4
## iterations from the flat start, 3 from the stored state of the case, so a
## cap of 3 fails flat and converges on the second try. The second try
## restores the stored voltages the failed try overwrote (update_net) and
## is the run with flatstart = false bit for bit; a net without stored
## voltages gets no second try. Also the abort point of the rank test of the
## tap columns, the loop a Web UI abort of case6495rte could not stop.
function test_state_estimation_start_ladder()::Bool
  @testset "State estimation start ladder" begin (function ()
    data = joinpath(dirname(@__DIR__), "data", "scf")
    net0 = Sparlectra.import_case(joinpath(data, "sp_case14.scf.json"), Sparlectra.SparlectraConfig()).net
    readMeasurementTable!(net0; file = joinpath(data, "sp_case14.measurements.csv"))
    @test Sparlectra._se_has_stored_state(net0)
    solve(net; kw...) = with_state_estimation_config(() -> runse!(net); merge((max_iter = 3,), kw)...)
    lad = solve(deepcopy(net0))
    @test lad.converged && lad.start === :stored_after_flat
    warm = solve(deepcopy(net0); flatstart = false)
    @test warm.converged && warm.start === :stored
    @test lad.voltages == warm.voltages && lad.objectiveJ == warm.objectiveJ && lad.iterations == warm.iterations
    off = solve(deepcopy(net0); start_ladder = false)
    @test !off.converged && off.start === :flat
    flat = solve(deepcopy(net0); max_iter = 50)
    @test flat.converged && flat.start === :flat
    # no stored voltages: the second try would start where the first did
    bare = deepcopy(net0)
    for nd in bare.nodeVec
      nd._vm_pu = 1.0
      nd._va_deg = 0.0
    end
    @test !Sparlectra._se_has_stored_state(bare)
    nb = solve(bare)
    @test !nb.converged && nb.start === :flat

    # a set abort token stops the rank test of the tap columns
    H = SparseArrays.sparse([1.0 0.0 1.0; 0.0 1.0 1.0; 1.0 1.0 0.0; 0.5 0.0 1.0])
    @test Sparlectra._tap_rank_kept(H, [1, 2], [3]) == [true]
    tok = Threads.Atomic{Bool}(true)
    err = fetch(@async begin
      Sparlectra.sparlectra_arm_abort_token!(tok)
      try
        Sparlectra._tap_rank_kept(H, [1, 2], [3])
      catch e
        e
      finally
        Sparlectra.sparlectra_disarm_abort_token!()
      end
    end)
    @test err isa Sparlectra.PowerFlowAborted
  end)() end
  return true
end

function test_state_estimation_measurement_add_helpers()::Bool
  # Verifies measurement insertion helper APIs for Vm/Pinj/Qinj/Pflow/Qflow,
  # field mapping, storage in net.measurements, and invalid-branch error handling.
  @testset "State estimation measurement add helpers" begin (function ()
    net = createTest3BusNet()
    @test isempty(net.measurements)

    vm = addVmMeasurement!(net; busName = "ASTADT", value = 1.01, sigma = 0.002)
    pinj = addPinjMeasurement!(net; busName = "STATION1", value = -25.0, sigma = 1.0, id = "PINJ_STATION1")
    qinj = addQinjMeasurement!(net; busName = "STATION1", value = -8.0, sigma = 1.2)
    pflow = addPflowMeasurement!(net; fromBus = "ASTADT", toBus = "STATION1", value = 24.0, sigma = 0.8, direction = :from)
    qflow = addQflowMeasurement!(net; branchNr = 1, value = 6.0, sigma = 0.9, direction = :to, active = false)

    @test length(net.measurements) == 5
    @test vm.typ == Sparlectra.VmMeas
    @test vm.busIdx == Sparlectra.geNetBusIdx(net = net, busName = "ASTADT")
    @test pinj.typ == Sparlectra.PinjMeas
    @test pinj.id == "PINJ_STATION1"
    @test qinj.typ == Sparlectra.QinjMeas
    @test pflow.typ == Sparlectra.PflowMeas
    @test pflow.branchIdx == 1
    @test pflow.direction == :from
    @test qflow.typ == Sparlectra.QflowMeas
    @test qflow.direction == :to
    @test qflow.active == false
    @test net.measurements[end] == qflow

    @test_throws ErrorException addPflowMeasurement!(Measurement[]; net = net, fromBus = "ASTADT", toBus = "UNKNOWN", value = 1.0, sigma = 0.1)
  end)() end

  return true
end

function create_state_estimation_passive_transit_net()::Net
  net = Net(name = "se_passive_transit", baseMVA = 100.0)

  addBus!(net = net, busName = "Slack", vn_kV = 110.0)
  addBus!(net = net, busName = "Transit", vn_kV = 110.0)
  addBus!(net = net, busName = "Load", vn_kV = 110.0)

  addPIModelACLine!(net = net, fromBus = "Slack", toBus = "Transit", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "Transit", toBus = "Load", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)

  addProsumer!(net = net, busName = "Slack", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "Slack")
  # Moderate loading keeps the flat start inside the Gauss-Newton basin of
  # attraction for the undamped WLS iteration. At 40 MW the flat start lies
  # outside the basin and the iteration wanders chaotically before it locks
  # in; the count then depends on BLAS/LAPACK rounding details (45 on Julia
  # 1.12.6, 69 on 1.12.7 locally, >100 on the CI runner). At 10 MW it
  # converges in 5 iterations on every platform tested. The passive-bus and
  # observability properties this fixture exists for do not depend on the
  # loading level.
  addProsumer!(net = net, busName = "Load", type = "ENERGYCONSUMER", p = 10.0, q = 4.0)

  return net
end

function test_state_estimation_passive_bus_zero_injection_helpers()::Bool
  # Checks passive-bus detection and automatic zero-injection measurement addition,
  # and confirms improved observability/SE convergence after augmentation.
  @testset "State estimation passive bus zero-injection helpers" begin (function ()
    net = create_state_estimation_passive_transit_net()

    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    @test ite > 0

    passive = findPassiveBuses(net)
    @test passive == [2]

    std = measurementStdDevs(vm = 1e-5, pinj = 1e-5, qinj = 1e-5, pflow = 1e-5, qflow = 1e-5)
    all_meas = setMeasurementsFromPF!(net; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = false, stddev = std, rng = MersenneTwister(7))

    base_meas = Measurement[]
    for m in all_meas
      keep = (m.typ == Sparlectra.VmMeas && m.busIdx == 1) ||
             ((m.typ == Sparlectra.PflowMeas || m.typ == Sparlectra.QflowMeas) && m.branchIdx == 1 && m.direction == :from) ||
             ((m.typ == Sparlectra.PflowMeas || m.typ == Sparlectra.QflowMeas) && m.branchIdx == 2 && m.direction == :to)
      keep && push!(base_meas, m)
    end

    @test length(base_meas) == 5
    empty!(net.measurements)
    append!(net.measurements, base_meas)

    base_obs = with_state_estimation_config(flatstart = true, jac_eps = 1e-6) do
      evaluate_global_observability(net)
    end
    @test base_obs.quality == :critical
    @test base_obs.redundancy == 0
    @test !isempty(base_obs.numerical_critical_measurement_indices)

    added = addZeroInjectionMeasurements!(net; sigma = 1e-6)
    @test length(added) == 2
    @test all(m -> m.busIdx == 2, added)
    @test sort([m.typ for m in added]) == sort([Sparlectra.PinjMeas, Sparlectra.QinjMeas])

    zi_obs = with_state_estimation_config(flatstart = true, jac_eps = 1e-6) do
      evaluate_global_observability(net)
    end
    @test zi_obs.quality == :good
    @test zi_obs.redundancy == 2
    @test isempty(zi_obs.numerical_critical_measurement_indices)
    @test isempty(zi_obs.structural_critical_measurement_indices)

    # 5 iterations measured; budget 20 leaves margin without accepting a
    # chaotic wander (see the fixture comment on the loading level). The
    # solution stays exact (J = 0, noise-free measurement set).
    result = with_state_estimation_config(max_iter = 20, tol = 1e-8, flatstart = true, jac_eps = 1e-6, update_net = false) do
      runse!(deepcopy(net))
    end
    @test result.converged == true
    @test result.objectiveJ < 1e-6
    @test result.residualNorm < 1e-6
  end)() end

  return true
end

"""
`state_estimation.zero_injection = constraint` against `on` (weighted ZI
rows at 1 kW): on the shipped sp_case14 and sp_case60 with noisy sets whose
passive buses carry only ZI rows, the same state within 1e-6 pu (measured
4.2e-7 and below), the same iterations
and dof, the constraint rows hold to 1e-6 MW and are marked as constraints
in the ranking, never suspicious. A wrong constraint (ZI at a load bus) plus
a gross error: the bad-data elimination never removes a constraint. A
two-island net with a passive bus per island: each island holds its
constraint and recovers the power flow.
"""
function test_state_estimation_zero_injection_constraint()::Bool
  @testset "Zero injection as equality constraint" begin (function ()
    for name in ("sp_case14", "sp_case60")
      path = joinpath(dirname(@__DIR__), "data", "scf", name * ".scf.json")
      net = Sparlectra.import_case(path, Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, path).config; run_kind = :state_estimation).net
      _, erg = runpf!(net, 60, 1e-8, 0; method = :rectangular)
      @test erg == 0
      meas = generateMeasurementsFromPF(net; noise = true, relativeSigma = true, rng = MersenneTwister(7))
      passive = Set(findPassiveBuses(net))
      @test !isempty(passive)
      filter!(m -> !(m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx in passive), meas)
      @test Sparlectra._add_missing_zero_injections!(meas, net) == 2 * length(passive)
      runs = Dict{Symbol,Any}()
      for mode in (:on, :constraint)
        n2 = deepcopy(net)
        r = with_state_estimation_config(zero_injection = mode) do
          runse!(n2, meas)
        end
        @test r.converged
        runs[mode] = (r = r, vm = Float64[nd._vm_pu for nd in n2.nodeVec])
      end
      @test runs[:on].r.iterations == runs[:constraint].r.iterations
      @test runs[:on].r.dof == runs[:constraint].r.dof
      @test maximum(abs.(runs[:on].vm .- runs[:constraint].vm)) < 1e-6
      d = with_state_estimation_config(zero_injection = :constraint) do
        validate_measurements(net, meas)
      end
      con = [row for row in d.measurement_ranking if row.constraint]
      # every ZI row is a constraint; on sp_case60 the passive buses 7 and 21
      # sit in one closed-link cluster and enter as its aggregate, which
      # carries the zero-injection flag of its members
      aggs = name == "sp_case60" ? ["LINKAGG_Pinj_rep_7", "LINKAGG_Qinj_rep_7"] : String[]
      for a in aggs
        @test only(row for row in d.measurement_ranking if row.id == a).constraint
      end
      @test length(con) == count(row -> startswith(String(row.id), "ZI"), d.measurement_ranking) + length(aggs)
      @test all(row -> abs(row.residual) < 1e-6 && row.normalized_residual == 0.0 && !row.suspicious, con)
      # with on the same rows are measurements
      don = with_state_estimation_config(zero_injection = :on) do
        validate_measurements(net, meas)
      end
      @test !any(row -> row.constraint, don.measurement_ranking)
      # under on the aggregate keeps its id and is protected by the flag
      for a in aggs
        @test Sparlectra._elimination_protected(only(m for m in Sparlectra._se_prepare(net, meas).meas if m.id == a))
      end
      # SEResult.conditioning: the gain matrix under on, the scaled KKT
      # matrix under constraint, and the KKT matrix is not worse conditioned
      # than the gain matrix with rows at 1e-3 (Jacobi-scaled 1-norm
      # estimates, measured 6.2e3 against 2.3e9 on sp_case14, 9.0e6 against
      # 4.9e10 on sp_case60)
      con_c = runs[:constraint].r.conditioning
      on_c = runs[:on].r.conditioning
      @test (on_c.zero_injection, on_c.matrix, con_c.zero_injection, con_c.matrix) == (:on, :gain, :constraint, :kkt)
      @test isfinite(con_c.condition_number) && con_c.condition_number <= on_c.condition_number
      # the multipliers: one entry per passive bus, the fused coupler bus of
      # sp_case60 once as its LINKAGG pair; none under on
      @test runs[:on].r.zeroInjectionMultipliers === nothing
      zm = runs[:constraint].r.zeroInjectionMultipliers
      @test length(zm) == length(passive) - (isempty(aggs) ? 0 : 1)
      @test count(z -> z.kind === :link_aggregate, zm) == (isempty(aggs) ? 0 : 1)
      @test all(z -> isfinite(z.lambda_p) && isfinite(z.lambda_q) && !isempty(z.bus), zm)
    end

    # J bookkeeping: constraint rows are not part of J. After one iteration
    # from the flat start the constraints are not yet met, so their weighted
    # residuals are large; J must equal the sum over the measurement rows.
    path14 = joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")
    net14 = Sparlectra.import_case(path14, Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, path14).config; run_kind = :state_estimation).net
    _, erg = runpf!(net14, 60, 1e-8, 0; method = :rectangular)
    @test erg == 0
    m14 = generateMeasurementsFromPF(net14; noise = true, relativeSigma = true, rng = MersenneTwister(7))
    p14 = Set(findPassiveBuses(net14))
    filter!(m -> !(m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx in p14), m14)
    Sparlectra._add_missing_zero_injections!(m14, net14)
    r1 = with_state_estimation_config(zero_injection = :constraint, max_iter = 1, update_net = false) do
      runse!(deepcopy(net14), m14)
    end
    @test length(r1.residuals) == length(m14)   # no contraction on sp_case14: rows in input order
    jM = sum(m.zero_injection ? 0.0 : r1.residuals[i]^2 / m.sigma^2 for (i, m) in enumerate(m14))
    jC = sum(m.zero_injection ? r1.residuals[i]^2 / m.sigma^2 : 0.0 for (i, m) in enumerate(m14))
    @test jC > 1e-3 * jM   # the check below would see constraint rows in J
    @test isapprox(r1.objectiveJ, jM; rtol = 1e-12)

    # on with a small sigma (1e-5 MW per row, the rows added under
    # state_estimation.zero_injection_sigma_mva) gives the state of
    # constraint to 1e-6 pu (measured 2.7e-11 in 6 iterations), and
    # constraint holds the balance exactly: the injection at every passive
    # bus from the Ybus and the estimated voltages is below 1e-9 pu
    # (measured 4.2e-13). The sigma is chosen where the gain matrix still has
    # digits to spare. Sweep on sp_case14 (Jacobi-scaled 1-norm
    # condition, max |dV| against constraint): 1e-4: 2.3e11, 6.4e-11;
    # 1e-5: 2.3e13, 2.7e-11; 1e-6: 2.2e15, 2.1e-9; 1e-7: 1.7e17, 4.8e-5
    # after 70 iterations; 1e-8: does not converge. At 1e-7 the condition
    # is above 1/eps (4.5e15), the gain is singular to working precision and
    # the distance only reflects the last digits of the data (1.2e-7 to
    # 4.8e-5 for the same case built on two machines); no bound holds there.
    # On sp_case60 the gain at 1e-7 is singular as well (estimate 1.9e31).
    m7 = Measurement[m for m in m14 if !m.zero_injection]
    with_state_estimation_config(zero_injection_sigma_mva = 1e-5) do
      @test Sparlectra._add_missing_zero_injections!(m7, net14) == 2 * length(p14)
    end
    @test all(m -> m.sigma == 1e-5, (m for m in m7 if m.zero_injection))
    v7 = Dict{Symbol,Vector{ComplexF64}}()
    for mode in (:on, :constraint)
      r7 = with_state_estimation_config(zero_injection = mode, zero_injection_sigma_mva = 1e-5, max_iter = 100) do
        runse!(deepcopy(net14), m7)
      end
      @test r7.converged
      v7[mode] = r7.voltages
    end
    @test maximum(abs.(v7[:on] .- v7[:constraint])) < 1e-6
    s7 = v7[:constraint] .* conj.(createYBUS(net = net14) * v7[:constraint])
    @test maximum(abs.(s7[collect(p14)])) < 1e-9

    # a real injection measurement whose id happens to start with ZI (a
    # measurement table uses the meter mRID as id) stays a weighted row
    mreal = copy(m14)
    k = findfirst(m -> m.typ == Sparlectra.PinjMeas && !m.zero_injection && m.value < -5.0, mreal)
    g = mreal[k]
    mreal[k] = Measurement(typ = g.typ, value = g.value, sigma = g.sigma, busIdx = g.busIdx, id = "ZI_real")
    dreal = with_state_estimation_config(zero_injection = :constraint) do
      validate_measurements(net14, mreal)
    end
    @test !only(row for row in dreal.measurement_ranking if row.id == "ZI_real").constraint
    @test !Sparlectra._elimination_protected(mreal[k])

    # dependent constraints (one balance stated twice): the singular KKT
    # step falls back to least squares and the run says why
    mdup = copy(m14)
    zi1 = first(m for m in m14 if m.zero_injection)
    push!(mdup, Measurement(typ = zi1.typ, value = 0.0, sigma = zi1.sigma, busIdx = zi1.busIdx, id = zi1.id * "_dup", zero_injection = true))
    @test_logs (:warn, r"KKT matrix of the zero-injection constraints was singular, dependent constraints") match_mode = :any with_state_estimation_config(zero_injection = :constraint, update_net = false) do
      runse!(deepcopy(net14), mdup)
    end

    # a wrong constraint (zero injection at a load bus) and one gross error:
    # the elimination works on the telemetry and never on a constraint
    path = joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")
    net = Sparlectra.import_case(path, Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, path).config; run_kind = :state_estimation).net
    _, erg = runpf!(net, 60, 1e-8, 0; method = :rectangular)
    @test erg == 0
    meas = generateMeasurementsFromPF(net; noise = true, relativeSigma = true, rng = MersenneTwister(11))
    loadBus = first(m.busIdx for m in meas if m.typ == Sparlectra.PinjMeas && m.value < -5.0)
    filter!(m -> !(m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx == loadBus), meas)
    addZeroInjectionMeasurements!(meas; net = net, busIdxs = [loadBus])
    k = findfirst(m -> m.typ == Sparlectra.PflowMeas && abs(m.value) > 5.0, meas)
    g = meas[k]
    meas[k] = Measurement(typ = g.typ, value = g.value + 30.0 * g.sigma, sigma = g.sigma, busIdx = g.busIdx, branchIdx = g.branchIdx, direction = g.direction, id = g.id, active = g.active, origin = g.origin)
    dd = with_state_estimation_config(zero_injection = :constraint) do
      runse_diagnostics(net, meas)
    end
    @test !isempty(dd.eliminations)
    @test !any(t -> startswith(String(t.id), "ZI"), dd.eliminations)
    @test all(row -> !row.suspicious, (row for row in dd.final_diagnostics.measurement_ranking if row.constraint))
    # the multiplier is the pull of the measurements against a balance:
    # without the gross error and with the passive buses as constraints
    # too, the wrong constraint at the load bus carries the largest one
    # (measured |lambda_q| 1.45 per Mvar against at most 0.77 elsewhere)
    mw = copy(meas)
    mw[k] = g
    pw = Set(findPassiveBuses(net))
    filter!(m -> !(m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx in pw), mw)
    Sparlectra._add_missing_zero_injections!(mw, net)
    rw = with_state_estimation_config(zero_injection = :constraint) do
      runse!(deepcopy(net), mw)
    end
    @test rw.converged
    zw = rw.zeroInjectionMultipliers
    @test length(zw) == length(pw) + 1
    @test zw[argmax([max(abs(z.lambda_p), abs(z.lambda_q)) for z in zw])].bus == getCompName(net.nodeVec[loadBus].comp)

    # two islands, one passive transit bus each, constraint in both
    function _two_island_transit_net()
      tnet = Net(name = "se_zi_islands", baseMVA = 100.0)
      for sfx in ("a", "b")
        for b in ("Slack", "Transit", "Load")
          addBus!(net = tnet, busName = b * sfx, vn_kV = 110.0)
        end
        addPIModelACLine!(net = tnet, fromBus = "Slack" * sfx, toBus = "Transit" * sfx, r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = tnet, fromBus = "Transit" * sfx, toBus = "Load" * sfx, r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
        addProsumer!(net = tnet, busName = "Slack" * sfx, type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "Slack" * sfx)
        addProsumer!(net = tnet, busName = "Load" * sfx, type = "ENERGYCONSUMER", p = sfx == "a" ? 10.0 : 6.0, q = sfx == "a" ? 4.0 : 2.0)
      end
      return tnet
    end
    inet = _two_island_transit_net()
    _, erg = runpf!(inet, 40, 1e-10, 0; method = :rectangular, islands_enabled = true)
    @test erg == 0
    @test findPassiveBuses(inet) == [2, 5]
    truth = Float64[nd._vm_pu for nd in inet.nodeVec]
    std = measurementStdDevs(vm = 1e-5, pinj = 1e-5, qinj = 1e-5, pflow = 1e-5, qflow = 1e-5)
    all_meas = generateMeasurementsFromPF(inet; noise = false, stddev = std)
    imeas = Measurement[m for m in all_meas if (m.typ == Sparlectra.VmMeas && m.busIdx in (1, 4)) ||
                                              (m.typ in (Sparlectra.PflowMeas, Sparlectra.QflowMeas) && ((m.branchIdx in (1, 3) && m.direction == :from) || (m.branchIdx in (2, 4) && m.direction == :to)))]
    @test length(imeas) == 10
    @test Sparlectra._add_missing_zero_injections!(imeas, inet) == 4
    # the island remap keeps the origin of bus and branch rows
    omeas = Measurement[Measurement(typ = m.typ, value = m.value, sigma = m.sigma, active = m.active, busIdx = m.busIdx, branchIdx = m.branchIdx, direction = m.direction, id = m.id, linkIdx = m.linkIdx, zero_injection = m.zero_injection, origin = :pseudo_restore) for m in imeas]
    ipart = Sparlectra._se_island_partition(inet, omeas)
    @test length(ipart.rows) == 2
    for (iid, row) in enumerate(ipart.rows)
      remapped_i, _ = Sparlectra._se_remap_island_measurements(Sparlectra._se_island_subnet(inet, row), omeas, ipart.perIsland[iid])
      @test length(remapped_i) == 7 && all(m -> m.origin === :pseudo_restore, remapped_i)
    end
    snet = _two_island_transit_net()
    ri = with_state_estimation_config(zero_injection = :constraint, max_iter = 20, tol = 1e-8, jac_eps = 1e-6) do
      runse!(snet, imeas)
    end
    @test ri.converged
    @test ri.islands !== nothing && length(ri.islands) == 2
    # the residuals of both islands point back into imeas: every active row
    # once, none unused
    @test length(ri.residualIndex) == length(ri.residuals)
    @test sort(ri.residualIndex) == findall(m -> m.active, imeas)
    @test isempty(ri.unusedMeasurements)
    @test ri.objectiveJ < 1e-6
    @test maximum(abs.(Float64[nd._vm_pu for nd in snet.nodeVec] .- truth)) < 1e-6
    di = with_state_estimation_config(zero_injection = :constraint, max_iter = 20, tol = 1e-8, jac_eps = 1e-6) do
      validate_measurements(_two_island_transit_net(), imeas)
    end
    icon = [row for row in di.measurement_ranking if row.constraint]
    @test length(icon) == 4
    @test sort(unique(row.island for row in icon)) == [1, 2]
    @test all(row -> abs(row.residual) < 1e-6, icon)
    @test occursin("4 row(s) solved as equality constraints", sprint(io -> print_se_diagnostics(io, di; format = :markdown)))
  end)() end
  return true
end

function test_state_estimation_bad_data_diagnostics()::Bool
  # Injects a controlled bad measurement and verifies diagnostics:
  # residual ranking, suspect identification, formatted reporting, and rerun improvement.
  @testset "State estimation bad-data diagnostics" begin (function ()
    net = createTest3BusNet()

    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    @test ite > 0

    std = measurementStdDevs(vm = 1e-5, pinj = 1e-4, qinj = 1e-4, pflow = 1e-4, qflow = 1e-4)
    meas = generateMeasurementsFromPF(net; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = false, stddev = std, rng = MersenneTwister(42))
    @test !isempty(meas)

    bad_idx = findfirst(m -> m.typ == Sparlectra.VmMeas, meas)
    @test !isnothing(bad_idx)
    idx = something(bad_idx, 0)
    bad_meas = meas[idx]
    meas[idx] = Measurement(
      typ = bad_meas.typ,
      value = bad_meas.value + 0.15,
      sigma = bad_meas.sigma,
      active = bad_meas.active,
      busIdx = bad_meas.busIdx,
      branchIdx = bad_meas.branchIdx,
      direction = bad_meas.direction,
      id = bad_meas.id,
      origin = bad_meas.origin,
    )

    report = with_state_estimation_config(max_iter = 12, tol = 1e-8, flatstart = true, jac_eps = 1e-6, k_eliminate = 3.0) do
      validate_measurements(net, meas)
    end
    @test report.converged == true
    @test report.objective.dof == report.result.dof
    @test report.global_consistency == false
    @test !isempty(report.measurement_ranking)
    @test report.largest_normalized_residual.measurement_index == idx
    @test any(x -> x.measurement_index == idx, report.suspicious_measurements)

    summary = summarize_se_diagnostics(report)
    @test summary.global_consistency == false
    @test summary.suspicious_count > 0
    @test occursin("Objective J is outside", summary.reason)

    io = IOBuffer()
    print_se_diagnostics(io, report; topN = 5)
    txt = String(take!(io))
    @test occursin("State-estimation diagnostics", txt)
    @test occursin("Global consistency: false", txt)
    @test occursin("Flag", txt)
    # nothing was eliminated, so a row over the threshold is "over k", not BAD
    @test occursin("over k", txt)
    @test !occursin("BAD", txt)

    io_md = IOBuffer()
    print_se_diagnostics(io_md, report; topN = 5, format = :markdown)
    txt_md = String(take!(io_md))
    @test occursin("## State-estimation diagnostics", txt_md)
    @test occursin("| Idx | ID | Type |", txt_md)
    @test occursin("|", txt_md)

    diag = with_state_estimation_config(max_eliminations = 1, max_iter = 12, tol = 1e-8, flatstart = true, jac_eps = 1e-6, k_eliminate = 3.0) do
      runse_diagnostics(net, meas)
    end
    @test !isnothing(diag.rerun)
    @test diag.rerun.deactivated_measurement_index == idx
    @test diag.rerun.diagnostics.objective.value < diag.diagnostics.objective.value

    io2 = IOBuffer()
    print_se_diagnostics(io2, diag; topN = 5)
    txt2 = String(take!(io2))
    @test occursin("Deactivate-and-rerun", txt2)

    io2_md = IOBuffer()
    print_se_diagnostics(io2_md, diag; topN = 5, format = :markdown)
    txt2_md = String(take!(io2_md))
    @test occursin("### Deactivate-and-rerun", txt2_md)
    # BAD marks exactly the eliminated rows of the ranking; the rows the
    # gross error smeared into stay "over k"
    bad_rows = filter(l -> startswith(l, "| ") && endswith(l, "| BAD |"), split(txt2_md, '\n'))
    @test length(bad_rows) == length(diag.eliminations) == 1
    @test startswith(only(bad_rows), "| $(idx) |")
  end)() end

  return true
end

function test_state_estimation_imag_measurements()::Bool
  # Verifies the branch current-magnitude measurement (ImagMeas, ampere):
  # generator/prediction roundtrip against an independent current computation,
  # the 3-sigma value gate, the busIdx-only rejection (phase 2 door), and
  # that observability is invariant under ImagMeas (currents never carry it).
  @testset "State estimation current-magnitude measurements (ImagMeas)" begin (function ()
    net = createTest3BusNet()
    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    @test ite > 0
    calcNetLosses!(net)

    # 1) roundtrip: generated value == prediction, and both match the current
    # computed independently from the calcNetLosses! branch flows
    std = measurementStdDevs(vm = 1e-5, pinj = 1e-4, qinj = 1e-4, pflow = 1e-4, qflow = 1e-4, imag = 1e-3)
    meas = generateMeasurementsFromPF(net; includeImag = true, noise = false, stddev = std)
    imags = [m for m in meas if m.typ == Sparlectra.ImagMeas]
    @test length(imags) == 2 * length(net.branchVec)
    V = buildVoltageVector(net)
    Sbus_MVA = Sparlectra.calc_injections(createYBUS(net = net), V) .* net.baseMVA
    for m in imags
      pred = Sparlectra._measurement_prediction(m, net, V, Sbus_MVA)
      @test isapprox(pred, m.value; rtol = 1e-8)
      # independent reference from the stored branch-end flows
      br = net.branchVec[m.branchIdx]
      bf = m.direction == :from ? br.fBranchFlow : br.tBranchFlow
      endBus = m.direction == :from ? Int(br.fromBus) : Int(br.toBus)
      i_ref = 1000.0 * sqrt(bf.pFlow^2 + bf.qFlow^2) / (sqrt(3.0) * getNodeVn(net.nodeVec[endBus]) * abs(V[endBus]))
      @test isapprox(pred, i_ref; rtol = 1e-6)
    end

    # SE with currents converges to the same state as without
    resWith = with_state_estimation_config(max_iter = 20, tol = 1e-8, update_net = false) do
      runse!(net, meas)
    end
    @test resWith.converged

    # 2) value gate: a current below 3 sigma never enters the active set
    weak = copy(meas)
    addImagMeasurement!(weak; net = net, value = 1.0, sigma = 10.0, fromBus = "ASTADT", toBus = "STATION1", id = "Imag_weak")
    gated = Test.@test_logs (:info, r"Imag_weak excluded") match_mode = :any with_state_estimation_config(() -> runse!(net, weak); max_iter = 20, tol = 1e-8, update_net = false)
    @test gated.converged
    report = with_state_estimation_config(max_iter = 20, tol = 1e-8) do
      validate_measurements(net, weak)
    end
    @test length(report.measurement_ranking) == length(meas)   # weak row filtered out
    @test all(row.id != "Imag_weak" for row in report.measurement_ranking)

    # 3) busIdx-only ImagMeas is the shunt-bay variant (SE phase 2): valid
    # without a direction, rejected with one (the phase-1 not-yet-supported
    # error was replaced by the implementation, by design)
    mshunt = addMeasurement!(copy(meas); typ = Sparlectra.ImagMeas, value = 100.0, sigma = 1.0, busIdx = 1)
    @test mshunt.direction == :none
    @test startswith(mshunt.id, "Imag_shunt_bus_")
    err = try
      addMeasurement!(copy(meas); typ = Sparlectra.ImagMeas, value = 100.0, sigma = 1.0, busIdx = 1, direction = :from)
      nothing
    catch e
      e
    end
    @test err !== nothing
    @test occursin("takes no direction", sprint(showerror, err))

    # 4) observability invariance: identical verdict with and without currents
    noImag = [m for m in meas if m.typ != Sparlectra.ImagMeas]
    obsWith = evaluate_global_observability(net, meas)
    obsWithout = evaluate_global_observability(net, noImag)
    @test obsWith.numerical_rank == obsWithout.numerical_rank
    @test obsWith.quality == obsWithout.quality
    @test obsWith.n_measurements == obsWithout.n_measurements
  end)() end

  return true
end

function create_se_shunt_net(; qShunt::Float64 = 30.0, shunt_model = nothing)::Net
  # meshed 3-bus net with one shunt at LoadB (reactor-style for qShunt > 0)
  net = Net(name = "se_shunt", baseMVA = 100.0)
  for b in ("Slack", "LoadA", "LoadB")
    addBus!(net = net, busName = b, vn_kV = 110.0)
  end
  addPIModelACLine!(net = net, fromBus = "Slack", toBus = "LoadA", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "LoadA", toBus = "LoadB", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "Slack", toBus = "LoadB", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
  addProsumer!(net = net, busName = "Slack", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "Slack")
  addProsumer!(net = net, busName = "LoadA", type = "ENERGYCONSUMER", p = 35.0, q = 12.0)
  addProsumer!(net = net, busName = "LoadB", type = "ENERGYCONSUMER", p = 28.0, q = 9.0)
  if shunt_model === nothing
    addShunt!(net = net, busName = "LoadB", pShunt = 0.0, qShunt = qShunt)
  else
    addShunt!(net = net, busName = "LoadB", pShunt = 0.0, qShunt = qShunt, bus_shunt_model = shunt_model)
  end
  ok, msg = validate!(net = net)
  ok || error("se_shunt net invalid: $msg")
  return net
end

function test_state_estimation_shunt_estimation()::Bool
  # SE phase 2 case A: released shunt susceptance as an estimator state
  # (recovery, freeze guards, write-back gate, voltage sensitivity) plus the
  # bus-referenced ImagMeas prediction and the injection-mode rejection.
  _se_shunt_std() = measurementStdDevs(vm = 1e-4, pinj = 1e-3, qinj = 1e-3, pflow = 1e-3, qflow = 1e-3, shuntq = 1e-3, imag = 1e-2)

  @testset "State estimation shunt estimation (case A)" begin (function ()
    # --- 1) roundtrip: model B off by 20 percent, direct ShuntQ + Vm recover it
    net = create_se_shunt_net()
    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    @test ite > 0
    meas = generateMeasurementsFromPF(net; includeShuntQ = true, noise = false, stddev = _se_shunt_std())
    sh = net.shuntVec[1]
    btrue = imag(sh.y_pu_shunt)
    sh.y_pu_shunt = complex(real(sh.y_pu_shunt), 1.2 * btrue)   # perturbed model
    y_before = sh.y_pu_shunt                                    # snapshot before the run
    setShuntEstimation!(net; busName = "LoadB")
    # update_shunts is on by default since 0.17.4; this run pins the switched-off case
    res = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false, update_shunts = false) do
      runse!(net, meas)
    end
    @test res.converged
    @test res.shuntEstimates !== nothing
    row = only(res.shuntEstimates)
    @test row.busName == "LoadB"
    @test !row.frozen
    @test isapprox(row.B_model, 1.2 * btrue; rtol = 1e-12)
    @test abs(row.B_est - btrue) / abs(btrue) < 1e-3
    @test isapprox(row.delta, row.B_est - row.B_model; atol = 1e-12)
    # with the write-back switched off the estimation never touches the model:
    # the full complex model admittance is bitwise unchanged after the run
    @test sh.y_pu_shunt == y_before
    @test imag(sh.y_pu_shunt) == 1.2 * btrue
    # write-back only behind updateShunts
    with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false, update_shunts = true) do
      runse!(net, meas)
    end
    @test abs(imag(sh.y_pu_shunt) - btrue) / abs(btrue) < 1e-3
    @test isapprox(sh.B_shunt, imag(sh.y_pu_shunt); rtol = 1e-12)
    dev_with_vm = abs(row.B_est - btrue)

    # --- 2) freeze guard: released without any direct shunt measurement
    net2 = create_se_shunt_net()
    runpf!(net2, 40, 1e-10, 0; method = :rectangular)
    meas2 = generateMeasurementsFromPF(net2; includeShuntQ = false, noise = false, stddev = _se_shunt_std())
    setShuntEstimation!(net2; busName = "LoadB")
    res2 = Test.@test_logs (:warn, r"no active direct shunt measurement") match_mode = :any with_state_estimation_config(() -> runse!(net2, meas2); max_iter = 30, tol = 1e-10, update_net = false)
    @test res2.converged
    frow = only(res2.shuntEstimates)
    @test frow.frozen
    @test frow.B_est == frow.B_model
    # identical estimate to a run without the release
    net2b = create_se_shunt_net()
    runpf!(net2b, 40, 1e-10, 0; method = :rectangular)
    res2b = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
      runse!(net2b, meas2)
    end
    @test maximum(abs.(res2.voltages .- res2b.voltages)) <= 1e-12

    # --- 3) voltage sensitivity: no Vm measurement at the shunt bus degrades B
    #        (the concept's Vm recommendation; V enters Q = -B V^2 squared).
    #        The local Vm measurement is the only voltage anchor here, so its
    #        absence must visibly degrade B; averaged over seeds because a
    #        single noise draw is not meaningful.
    meanDev = Dict{Bool,Float64}()
    for dropVm in (false, true)
      acc = 0.0
      nseeds = 10
      for seed = 1:nseeds
        netv = create_se_shunt_net()
        runpf!(netv, 40, 1e-10, 0; method = :rectangular)
        Vv = buildVoltageVector(netv)
        stdn = measurementStdDevs(pinj = 0.5, qinj = 0.5, pflow = 0.5, qflow = 0.5, shuntq = 0.5)
        rngv = MersenneTwister(1000 + seed)
        mv = generateMeasurementsFromPF(netv; includeVm = false, includeShuntQ = true, noise = true, stddev = stdn, rng = rngv)
        shuntBus = netv.shuntVec[1].busIdx
        if !dropVm
          # the recommended companion measurement: Vm at the shunt bus
          σvm = 0.002
          addVmMeasurement!(mv; net = netv, busName = "LoadB", value = abs(Vv[shuntBus]) + randn(rngv) * σvm, sigma = σvm)
        end
        shv = netv.shuntVec[1]
        btruev = imag(shv.y_pu_shunt)
        shv.y_pu_shunt = complex(real(shv.y_pu_shunt), 1.2 * btruev)
        setShuntEstimation!(netv; busName = "LoadB")
        resv = with_state_estimation_config(max_iter = 60, tol = 1e-8, update_net = false) do
          runse!(netv, mv)
        end
        @test resv.converged
        acc += abs(only(resv.shuntEstimates).B_est - btruev)
      end
      meanDev[dropVm] = acc / nseeds
    end
    @test meanDev[true] > meanDev[false]

    # --- 4) bus-referenced ImagMeas: prediction matches the PF shunt current
    net4 = create_se_shunt_net()
    runpf!(net4, 40, 1e-10, 0; method = :rectangular)
    updateShuntPowers!(net = net4)
    sh4 = net4.shuntVec[1]
    V4 = buildVoltageVector(net4)
    i4 = sh4.busIdx
    # independent reference from the post-solve shunt powers
    s_ref = sqrt(sh4.p_shunt^2 + sh4.q_shunt^2)
    i_ref = 1000.0 * s_ref / (sqrt(3.0) * getNodeVn(net4.nodeVec[i4]) * abs(V4[i4]))
    m4 = addImagMeasurement!(Measurement[]; net = net4, value = i_ref, sigma = 1.0, busName = "LoadB")
    Sbus4 = Sparlectra.calc_injections(createYBUS(net = net4), V4) .* net4.baseMVA
    pred = Sparlectra._measurement_prediction(m4, net4, V4, Sbus4)
    @test isapprox(pred, i_ref; rtol = 1e-8)
    # shunt-bay variant rejects a direction and a shuntless bus
    @test_throws ErrorException addImagMeasurement!(Measurement[]; net = net4, value = 1.0, sigma = 1.0, busName = "LoadA")
    @test_throws ErrorException addImagMeasurement!(Measurement[]; net = net4, value = 1.0, sigma = 1.0, busName = "LoadB", branchNr = 1)

    # --- 5) injection-mode shunts are rejected for estimation
    net5 = create_se_shunt_net(shunt_model = "voltage_dependent_injection")
    runpf!(net5, 40, 1e-10, 0; method = :rectangular)
    meas5 = generateMeasurementsFromPF(net5; includeShuntQ = true, noise = false, stddev = _se_shunt_std())
    setShuntEstimation!(net5; busName = "LoadB")
    err5 = try
      with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
        runse!(net5, meas5)
      end
      nothing
    catch e
      e
    end
    @test err5 !== nothing
    @test occursin("voltage-dependent injection", sprint(showerror, err5))
  end)() end

  return true
end

function test_state_estimation_shunt_back_calculation()::Bool
  # SE phase 2 case B: deriveShuntPseudoMeasurements! (bay current plus Vm to
  # a SHDERIV ShuntQ pseudo-measurement), sign for reactor and capacitor,
  # the hard Vm prerequisite, and the SHDERIV elimination protection.
  @testset "State estimation shunt back-calculation (case B)" begin (function ()
    for (qShunt, kind) in ((30.0, "reactor"), (-25.0, "capacitor"))
      net = create_se_shunt_net(qShunt = qShunt)
      runpf!(net, 40, 1e-10, 0; method = :rectangular)
      updateShuntPowers!(net = net)
      sh = net.shuntVec[1]
      V = buildVoltageVector(net)
      i = sh.busIdx
      # synthetic bay telemetry from the solved state
      i_A = 1000.0 * sqrt(sh.p_shunt^2 + sh.q_shunt^2) / (sqrt(3.0) * getNodeVn(net.nodeVec[i]) * abs(V[i]))
      σ_i = 2.0
      σ_vm = 0.002
      addImagMeasurement!(net; value = i_A, sigma = σ_i, busName = "LoadB")
      addVmMeasurement!(net; busName = "LoadB", value = abs(V[i]), sigma = σ_vm)
      added = deriveShuntPseudoMeasurements!(net)
      @test length(added) == 1
      d = added[1]
      @test startswith(d.id, "SHDERIV")
      @test d.origin === :derived
      @test d.typ == Sparlectra.ShuntQMeas
      # sign matches the q_shunt convention for both device kinds
      @test sign(d.value) == sign(sh.q_shunt)
      # value matches the solved q_shunt within the propagated sigma
      @test abs(d.value - sh.q_shunt) <= d.sigma
      @test d.sigma > 0.0
      kind == "reactor" && @test d.value < 0.0
      kind == "capacitor" && @test d.value > 0.0
    end

    # a direct ShuntQ measurement takes precedence: nothing derived
    netd = create_se_shunt_net()
    runpf!(netd, 40, 1e-10, 0; method = :rectangular)
    updateShuntPowers!(net = netd)
    addShuntQMeasurement!(netd; busName = "LoadB", value = netd.shuntVec[1].q_shunt, sigma = 0.5)
    addImagMeasurement!(netd; value = 100.0, sigma = 2.0, busName = "LoadB")
    addVmMeasurement!(netd; busName = "LoadB", value = 1.0, sigma = 0.002)
    @test isempty(deriveShuntPseudoMeasurements!(netd))

    # missing Vm at the bus: hard prerequisite, skip with warning
    netm = create_se_shunt_net()
    runpf!(netm, 40, 1e-10, 0; method = :rectangular)
    addImagMeasurement!(netm; value = 100.0, sigma = 2.0, busName = "LoadB")
    addedm = Test.@test_logs (:warn, r"no active Vm measurement") match_mode = :any deriveShuntPseudoMeasurements!(netm)
    @test isempty(addedm)

    # derived pseudo-measurements (origin :derived) are protected from
    # sequential elimination
    nete = create_se_shunt_net()
    runpf!(nete, 40, 1e-10, 0; method = :rectangular)
    updateShuntPowers!(net = nete)
    stdn = measurementStdDevs(vm = 0.002, pinj = 0.5, qinj = 0.5, pflow = 0.5, qflow = 0.5)
    mease = generateMeasurementsFromPF(nete; noise = true, stddev = stdn, rng = MersenneTwister(17))
    append!(nete.measurements, mease)
    Ve = buildVoltageVector(nete)
    she = nete.shuntVec[1]
    ie = she.busIdx
    iA = 1000.0 * sqrt(she.p_shunt^2 + she.q_shunt^2) / (sqrt(3.0) * getNodeVn(nete.nodeVec[ie]) * abs(Ve[ie]))
    addImagMeasurement!(nete; value = iA, sigma = 2.0, busName = "LoadB")
    derived = deriveShuntPseudoMeasurements!(nete)
    @test length(derived) == 1
    # corrupt the derived value grossly; the elimination must not remove it
    didx = findfirst(m -> m.origin === :derived, nete.measurements)
    dm = nete.measurements[didx]
    nete.measurements[didx] = Measurement(typ = dm.typ, value = dm.value + 20.0 * dm.sigma, sigma = dm.sigma, active = dm.active, busIdx = dm.busIdx, branchIdx = dm.branchIdx, direction = dm.direction, id = dm.id, origin = dm.origin)
    diag = with_state_estimation_config(max_eliminations = 3, max_iter = 30, tol = 1e-8) do
      runse_diagnostics(nete)
    end
    @test all(!startswith(t.id, "SHDERIV") for t in diag.eliminations)
  end)() end

  return true
end

function test_state_estimation_link_contraction()::Bool
  # Link contraction: the estimator runs on the contracted net. Closed link
  # clusters fuse onto their representative (member voltages identical after
  # write-back), open links stay real separations (observability reports the
  # unobservable second island), cluster injections aggregate only as a
  # whole, and link measurements are WLS rows (a single link, and a coupler
  # ring with circulation states).
  _lstd() = measurementStdDevs(vm = 1e-4, pinj = 1e-3, qinj = 1e-3, pflow = 1e-3, qflow = 1e-3, shuntq = 1e-3)

  @testset "State estimation link contraction" begin (function ()
    # --- 1) closed link: SE converges on the fused net, members share V
    net = create_se_link_net()
    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    @test ite > 0
    calcNetLosses!(net)
    vref = [n._vm_pu for n in net.nodeVec]
    meas = generateMeasurementsFromPF(net; noise = false, stddev = _lstd())
    res = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(net, meas)
    end
    @test res.converged
    b1 = geNetBusIdx(net = net, busName = "B1")
    b1a = geNetBusIdx(net = net, busName = "B1a")
    @test net.nodeVec[b1]._vm_pu == net.nodeVec[b1a]._vm_pu
    @test net.nodeVec[b1]._va_deg == net.nodeVec[b1a]._va_deg
    @test abs(net.nodeVec[b1]._vm_pu - vref[b1]) < 1e-6

    # the aggregated cluster injection is reported, not the swallowed members
    report = with_state_estimation_config(max_iter = 30, tol = 1e-8) do
      validate_measurements(net, meas)
    end
    aggRows = [r for r in report.measurement_ranking if startswith(r.id, "LINKAGG")]
    @test length(aggRows) == 2   # Pinj and Qinj aggregate of the B1/B1a cluster
    @test all(r.measurement_index == 0 for r in aggRows)

    # --- 2) aggregation values: sum and root-sum-square sigma
    prep = Sparlectra._se_prepare(net, meas)
    @test prep.has_merges
    aggP = only(m for m in prep.meas if startswith(m.id, "LINKAGG_Pinj"))
    memberP = [m for m in meas if m.typ == Sparlectra.PinjMeas && m.busIdx in (b1, b1a)]
    @test isapprox(aggP.value, sum(m.value for m in memberP); atol = 1e-12)
    @test isapprox(aggP.sigma, sqrt(sum(m.sigma^2 for m in memberP)); atol = 1e-15)
    @test any(n -> n.reason == :aggregated_cluster_injection, prep.notes)
    # every copy in _se_prepare keeps the origin (bus and branch rows), and
    # the aggregate takes the common origin of its members, :pseudo when a
    # substitute value is mixed in
    withOrigin(m, o) = Measurement(typ = m.typ, value = m.value, sigma = m.sigma, active = m.active, busIdx = m.busIdx, branchIdx = m.branchIdx, direction = m.direction, id = m.id, linkIdx = m.linkIdx, zero_injection = m.zero_injection, origin = o)
    prepRestore = Sparlectra._se_prepare(net, [withOrigin(m, :pseudo_restore) for m in meas])
    @test any(m -> m.branchIdx !== nothing, prepRestore.meas) && any(m -> m.busIdx !== nothing, prepRestore.meas)
    @test all(m -> m.origin === :pseudo_restore, prepRestore.meas)
    @test aggP.origin === :measured
    measMix = [m.typ == Sparlectra.PinjMeas && m.busIdx == b1a ? withOrigin(m, :pseudo) : m for m in meas]
    @test only(m for m in Sparlectra._se_prepare(net, measMix).meas if startswith(m.id, "LINKAGG_Pinj")).origin === :pseudo

    # partial cluster: only one member measured -> excluded with warning,
    # WLS identical to a run without that measurement
    measPartial = [m for m in meas if !(m.typ == Sparlectra.PinjMeas && m.busIdx == b1a)]
    resPartial = Test.@test_logs (:warn, r"not every cluster member is measured") match_mode = :any with_state_estimation_config(() -> runse!(net, measPartial); max_iter = 30, tol = 1e-10, update_net = false)
    measNone = [m for m in meas if !(m.typ == Sparlectra.PinjMeas && m.busIdx in (b1, b1a))]
    resNone = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
      runse!(net, measNone)
    end
    @test resPartial.converged && resNone.converged
    @test maximum(abs.(resPartial.voltages .- resNone.voltages)) <= 1e-12
    @test resPartial.objectiveJ == resNone.objectiveJ

    # --- 3) link measurement as a WLS row (0.60.0), the study case: a
    # single link, its P measurement about 100 MW off the balance flow at
    # sigma 2 MW. A capacitor at B1a puts a shunt term into the row. The
    # truth is the KCL at B1 from the power flow: the line S-B1 arrives at
    # B1, the load there is 10 MW + 3 Mvar, the link takes the rest.
    netL = create_se_link_net(shunt_buses = ["B1a"])
    runpf!(netL, 40, 1e-10, 0; method = :rectangular)
    calcNetLosses!(netL)
    b1L = geNetBusIdx(net = netL, busName = "B1")
    brSL = only(br for br in netL.branchVec if Int(br.toBus) == b1L)
    fP = -brSL.tBranchFlow.pFlow - 10.0
    fQ = -brSL.tBranchFlow.qFlow - 3.0
    measL = generateMeasurementsFromPF(netL; noise = false, stddev = measurementStdDevs(vm = 2e-3, pinj = 1.0, qinj = 1.0, pflow = 1.0, qflow = 1.0))
    resL0 = with_state_estimation_config(max_iter = 30, tol = 1e-8, update_net = false) do
      runse!(netL, measL)
    end
    # a consistent link row is one more row of the WLS and fits
    measC = copy(measL)
    addPflowMeasurement!(measC; net = netL, value = fP, sigma = 2.0, linkNr = 1, id = "P_link")
    resC = with_state_estimation_config(max_iter = 30, tol = 1e-8, update_net = false) do
      runse!(netL, measC)
    end
    @test resC.converged
    @test resC.dof == resL0.dof + 1
    @test abs(resC.residuals[end]) < 1e-6
    # 100 MW off: the row has a normalized residual and is localizable
    measB = copy(measL)
    addPflowMeasurement!(measB; net = netL, value = fP - 100.0, sigma = 2.0, linkNr = 1, id = "P_link")
    repB = with_state_estimation_config(max_iter = 30, tol = 1e-8) do
      validate_measurements(netL, measB)
    end
    topB = first(repB.measurement_ranking)
    @test topB.id == "P_link"
    @test topB.measurement_index == length(measB)
    @test topB.suspicious && topB.localizable
    @test abs(topB.residual) > 50.0
    # the bad-data loop eliminates it first
    diagB = with_state_estimation_config(max_iter = 30, tol = 1e-8) do
      runse_diagnostics(netL, measB)
    end
    @test !isempty(diagB.eliminations)
    @test diagB.eliminations[1].id == "P_link"
    # after the elimination the flow stays on the balance value, P and Q
    # (the Q flow carries the capacitor at B1a)
    measF = copy(measB)
    measF[end] = Sparlectra._set_measurement_active(measF[end], false)
    append!(netL.measurements, measF)
    with_state_estimation_config(max_iter = 30, tol = 1e-8, update_net = true) do
      runse!(netL, measF)
    end
    rowsF = calcLinkFlowsSE!(netL)
    @test abs(rowsF[1].pFlow_MW - fP) < 1e-6
    @test abs(rowsF[1].qFlow_MVar - fQ) < 1e-6

    # --- 3b) coupler ring: R1 -> R2 -> R3 -> R1, fed and loaded through
    # lines. The balances fix the flows up to one circulation; P rows on all
    # three links with 5 MW added around the ring give one circulation
    # state, and the flows after the estimate carry it. A 30 MW error on
    # link 1 (sigma 1 MW) is the largest normalized residual, the loop
    # eliminates it and the other two rows keep the circulation.
    # the ring net; `island2` adds a second AC island T-U with its own
    # reference (case 3c), `pendant` a fourth link R3 -> R4 outside the ring
    # with a load at L4 behind R4 (case 3d)
    function _ring_net(; pL2 = 12.0, island2 = false, pendant = false)
      n = Net(name = "se_link_ring", baseMVA = 100.0)
      for b in (island2 ? ("S", "R1", "R2", "R3", "L2", "L3", "T", "U") : ("S", "R1", "R2", "R3", "L2", "L3"))
        addBus!(net = n, busName = b, vn_kV = 110.0)
      end
      if pendant
        addBus!(net = n, busName = "R4", vn_kV = 110.0)
        addBus!(net = n, busName = "L4", vn_kV = 110.0)
        addPIModelACLine!(net = n, fromBus = "R4", toBus = "L4", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
        addProsumer!(net = n, busName = "L4", type = "ENERGYCONSUMER", p = 9.0, q = 3.0)
      end
      addPIModelACLine!(net = n, fromBus = "S", toBus = "R1", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = n, fromBus = "R2", toBus = "L2", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = n, fromBus = "R3", toBus = "L3", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
      addProsumer!(net = n, busName = "S", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "S")
      addProsumer!(net = n, busName = "L2", type = "ENERGYCONSUMER", p = pL2, q = 4.0)
      addProsumer!(net = n, busName = "L3", type = "ENERGYCONSUMER", p = 18.0, q = 5.0)
      addLink!(net = n, fromBus = "R1", toBus = "R2", status = 1)
      addLink!(net = n, fromBus = "R2", toBus = "R3", status = 1)
      addLink!(net = n, fromBus = "R3", toBus = "R1", status = 1)
      pendant && addLink!(net = n, fromBus = "R3", toBus = "R4", status = 1)
      if island2
        addPIModelACLine!(net = n, fromBus = "T", toBus = "U", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
        addProsumer!(net = n, busName = "T", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "T")
        addProsumer!(net = n, busName = "U", type = "ENERGYCONSUMER", p = 15.0, q = 5.0)
      end
      island2 ? runpf!(n, 40, 1e-10, 0; method = :rectangular, islands_enabled = true) : runpf!(n, 40, 1e-10, 0; method = :rectangular)
      return n
    end
    netR = _ring_net()
    calcNetLosses!(netR)
    calcLinkFlowsKCL!(netR)
    fR = [l.pFlow_MW for l in netR.linkVec] .+ 5.0
    measR = generateMeasurementsFromPF(netR; noise = false, stddev = measurementStdDevs(vm = 2e-3, pinj = 1.0, qinj = 1.0, pflow = 1.0, qflow = 1.0))
    for j in 1:3
      addPflowMeasurement!(measR; net = netR, value = fR[j], sigma = 1.0, linkNr = j, id = "P_link_$(j)")
    end
    append!(netR.measurements, measR)
    resR = with_state_estimation_config(max_iter = 30, tol = 1e-8, update_net = true) do
      runse!(netR, measR)
    end
    @test resR.converged
    @test resR.linkCirculations !== nothing && length(resR.linkCirculations) == 1
    # the reported condition number is that of the Jacobi-scaled gain
    # matrix D^-1/2 G D^-1/2. Dense reference: G = H' W H at the estimated
    # state (the circulation column in MW, the others in rad and pu), its
    # exact 1-norm condition after scaling. Unscaled the unit mix alone
    # puts it about five orders higher (6.6e6 against 19 when written).
    mjR = with_state_estimation_config(flatstart = false) do
      measurement_jacobian(netR)
    end
    @test mjR.cols[end] == "circP(1)"
    GR = mjR.H' * (LinearAlgebra.Diagonal([1 / row.sigma^2 for row in mjR.rows]) * mjR.H)
    SR = LinearAlgebra.Diagonal(1 ./ sqrt.(LinearAlgebra.diag(GR)))
    @test resR.conditioning.scaling === :jacobi
    @test isapprox(resR.conditioning.condition_number, LinearAlgebra.cond(SR * GR * SR, 1); rtol = 1e-6)
    @test LinearAlgebra.cond(GR, 1) > 1e4 * resR.conditioning.condition_number
    rowsR = calcLinkFlowsSE!(netR)
    @test all(abs(rowsR[j].pFlow_MW - fR[j]) < 1e-6 for j in 1:3)
    @test all(r.source == :estimated for r in rowsR)
    i1 = findfirst(m -> m.id == "P_link_1", measR)
    measRB = copy(measR)
    measRB[i1] = Measurement(typ = measR[i1].typ, value = measR[i1].value + 30.0, sigma = 1.0, linkIdx = 1, direction = :from, id = "P_link_1")
    repR = with_state_estimation_config(max_iter = 30, tol = 1e-8) do
      validate_measurements(netR, measRB)
    end
    @test first(repR.measurement_ranking).id == "P_link_1"
    diagR = with_state_estimation_config(max_iter = 30, tol = 1e-8) do
      runse_diagnostics(netR, measRB)
    end
    @test diagR.eliminations[1].id == "P_link_1"
    measRF = copy(measRB)
    measRF[i1] = Sparlectra._set_measurement_active(measRF[i1], false)
    empty!(netR.measurements)
    append!(netR.measurements, measRF)
    with_state_estimation_config(max_iter = 30, tol = 1e-8, update_net = true) do
      runse!(netR, measRF)
    end
    rowsRF = calcLinkFlowsSE!(netR)
    @test all(abs(rowsRF[j].pFlow_MW - fR[j]) < 1e-6 for j in 1:3)
    # a power flow after the estimate replaces its state: the circulation
    # of the estimate no longer applies, and without link measurements the
    # flows are exactly the KCL split of the new state
    empty!(netR.measurements)
    runpf!(netR, 40, 1e-10, 0; method = :rectangular, opt_flatstart = true)
    calcNetLosses!(netR)
    calcLinkFlowsKCL!(netR)
    fKR = [(l.pFlow_MW, l.qFlow_MVar) for l in netR.linkVec]
    rowsPF = calcLinkFlowsSE!(netR)
    @test [(r.pFlow_MW, r.qFlow_MVar) for r in rowsPF] == fKR
    @test all(r.source == :kcl for r in rowsPF)

    # --- 3c) the same ring in a two-island net, measured at another
    # operating point (L2 load 32 instead of 12 MW) than the last power flow
    # of the net. The island path writes the estimate back and recomputes
    # the branch flows and shunt powers, so the link flows after the
    # estimate are the KCL split at the measured point plus the estimated
    # circulation, not the split of the old power flow.
    netI = _ring_net(island2 = true)
    netIB = _ring_net(pL2 = 32.0, island2 = true)
    calcNetLosses!(netIB)
    calcLinkFlowsKCL!(netIB)
    fI = [l.pFlow_MW for l in netIB.linkVec] .+ 5.0
    measI = generateMeasurementsFromPF(netIB; noise = false, stddev = measurementStdDevs(vm = 2e-3, pinj = 1.0, qinj = 1.0, pflow = 1.0, qflow = 1.0))
    for j in 1:3
      addPflowMeasurement!(measI; net = netIB, value = fI[j], sigma = 1.0, linkNr = j, id = "P_link_$(j)")
    end
    append!(netI.measurements, measI)
    resI = with_state_estimation_config(max_iter = 30, tol = 1e-8, update_net = true) do
      runse!(netI, measI)
    end
    @test resI.converged
    @test length(resI.islands) == 2
    rowsI = calcLinkFlowsSE!(netI)
    @test all(abs(rowsI[j].pFlow_MW - fI[j]) < 1e-6 for j in 1:3)

    # --- 3d) a P meter only on the pendant link R3 -> R4 of the ring net:
    # the link lies in no loop, so the row gets no circulation state (its
    # row of nullspace(A) is rounding, 4.8e-18, and a rank cut relative to
    # the largest singular value counted it as a loop, with a zero H column
    # and one dof too few). The row adds exactly one dof, and the flow after
    # the estimate is the balance flow to L4.
    netD = _ring_net(pendant = true)
    calcNetLosses!(netD)
    calcLinkFlowsKCL!(netD)
    fD4 = netD.linkVec[4].pFlow_MW
    @test abs(fD4 - 9.0) < 1.0
    measD0 = generateMeasurementsFromPF(netD; noise = false, stddev = measurementStdDevs(vm = 2e-3, pinj = 1.0, qinj = 1.0, pflow = 1.0, qflow = 1.0))
    measD = copy(measD0)
    addPflowMeasurement!(measD; net = netD, value = fD4, sigma = 1.0, linkNr = 4, id = "P_link_4")
    resD0 = with_state_estimation_config(max_iter = 30, tol = 1e-8, update_net = false) do
      runse!(netD, measD0)
    end
    append!(netD.measurements, measD)
    resD = with_state_estimation_config(max_iter = 30, tol = 1e-8, update_net = true) do
      runse!(netD, measD)
    end
    @test resD0.converged && resD.converged
    @test resD.linkCirculations === nothing
    @test resD.dof == resD0.dof + 1
    rowsD = calcLinkFlowsSE!(netD)
    @test abs(rowsD[4].pFlow_MW - fD4) < 1e-6

    # --- 4) open link: a real separation, never silently merged. The open
    # link leaves the representative map at identity (no contraction) and the
    # island detection reports the two synchronous islands.
    netO = create_se_link_net(link_status = 0)
    repsO = Sparlectra._active_link_representative_map(netO)
    @test all(repsO[i] == i for i in eachindex(repsO))
    prepO = Sparlectra._se_prepare(netO, [m for m in meas if m.linkIdx === nothing])
    @test !prepO.has_merges
    islands = Sparlectra.detect_ac_islands(netO)
    @test length(islands.rows) == 2

    # --- 5) released shunt on a cluster member resolves to the representative
    netS = create_se_link_net(shunt_buses = ["B1a"])
    runpf!(netS, 40, 1e-10, 0; method = :rectangular)
    measS = generateMeasurementsFromPF(netS; includeShuntQ = true, noise = false, stddev = _lstd())
    setShuntEstimation!(netS; busName = "B1a")
    resS = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
      runse!(netS, measS)
    end
    @test resS.converged
    rowS = only(resS.shuntEstimates)
    @test rowS.busIdx == min(geNetBusIdx(net = netS, busName = "B1"), geNetBusIdx(net = netS, busName = "B1a"))
    @test !rowS.frozen

    # update_shunts on a cluster with a link Q row: the estimated B reaches
    # the shunt draw calcLinkFlowsSE! reads. The model B is halved after the
    # measurements were taken, the estimate finds the true B again, and the
    # link Q flow is the one of the measured state (as in 3a).
    netU = create_se_link_net(shunt_buses = ["B1a"])
    runpf!(netU, 40, 1e-10, 0; method = :rectangular)
    calcNetLosses!(netU)
    b1U = geNetBusIdx(net = netU, busName = "B1")
    brSU = only(br for br in netU.branchVec if Int(br.toBus) == b1U)
    fQU = -brSU.tBranchFlow.qFlow - 3.0
    measU = generateMeasurementsFromPF(netU; includeShuntQ = true, noise = false, stddev = _lstd())
    addQflowMeasurement!(measU; net = netU, value = fQU, sigma = 2.0, linkNr = 1, id = "Q_link")
    append!(netU.measurements, measU)
    shU = only(netU.shuntVec)
    bTrue = imag(shU.y_pu_shunt)
    shU.y_pu_shunt = complex(real(shU.y_pu_shunt), 0.5 * bTrue)
    shU.B_shunt = 0.5 * bTrue
    setShuntEstimation!(netU; busName = "B1a")
    resU = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true, update_shunts = true) do
      runse!(netU, measU)
    end
    @test resU.converged
    @test abs(only(resU.shuntEstimates).B_est - bTrue) < 1e-6
    rowsU = calcLinkFlowsSE!(netU)
    @test abs(rowsU[1].qFlow_MVar - fQU) < 1e-6
    @test abs(rowsU[1].q_meas_residual) < 1e-6

    # two released shunts in one cluster: one B state per fused bus
    netS2 = create_se_link_net(shunt_buses = ["B1", "B1a"])
    runpf!(netS2, 40, 1e-10, 0; method = :rectangular)
    measS2 = generateMeasurementsFromPF(netS2; includeShuntQ = true, noise = false, stddev = _lstd())
    setShuntEstimation!(netS2; busName = "B1")
    setShuntEstimation!(netS2; busName = "B1a")
    errS2 = try
      with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
        runse!(netS2, measS2)
      end
      nothing
    catch e
      e
    end
    @test errS2 !== nothing
    @test occursin("same (fused) bus", sprint(showerror, errS2))

    # --- 6) link-fed passive bus: M has couplers only, no branch, so the
    # branch-only marking of a CGMES import types it Isolated. It is a member of its fused node: its
    # zero-injection rows belong to the cluster, otherwise the estimator
    # drops the ZI rows of every member as a partial sum. Truth: M is
    # passive, the link flows into M add up to 0. :chain is A = M = C with
    # lines S-A and C-L (the estimator split it at M into two islands, J
    # 2.6e4 on exact data); :parallel is A = M by two couplers with lines
    # S-A, A-C, C-L (the link flows into M did not add up to 0 on noisy
    # data). dof: states 2 * buses - 1 of the contracted net, rows Vm at
    # all five buses, Pinj/Qinj at S and L, P/Q flows at both ends of each
    # line, the LINKAGG pair, the ZI pair of C where C is outside the
    # cluster. :chain 5 + 4 + 8 + 2 - 5 = 14, :parallel 5 + 4 + 12 + 2 + 2 - 7 = 18.
    for (topo, dofExpected) in ((:chain, 14), (:parallel, 18))
      netF = Net(name = "se_link_fed", baseMVA = 100.0)
      for b in ("S", "A", "M", "C", "L")
        addBus!(net = netF, busName = b, vn_kV = 110.0)
      end
      addPIModelACLine!(net = netF, fromBus = "S", toBus = "A", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
      topo == :parallel && addPIModelACLine!(net = netF, fromBus = "A", toBus = "C", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = netF, fromBus = "C", toBus = "L", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
      addProsumer!(net = netF, busName = "S", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "S")
      addProsumer!(net = netF, busName = "L", type = "ENERGYCONSUMER", p = 30.0, q = 10.0)
      addLink!(net = netF, fromBus = "A", toBus = "M", status = 1)
      addLink!(net = netF, fromBus = "M", toBus = topo == :chain ? "C" : "A", status = 1)
      @test last(runpf!(netF, 40, 1e-10, 0; method = :rectangular)) == 0
      calcNetLosses!(netF)
      # the marking of a CGMES import counts branches only
      markIsolatedBuses!(net = netF)
      bM = geNetBusIdx(net = netF, busName = "M")
      @test netF.isoNodes == [bM]
      measF = generateMeasurementsFromPF(netF; noise = true, rng = MersenneTwister(3), stddev = measurementStdDevs(vm = 1e-3, pinj = 0.5, qinj = 0.5, pflow = 0.5, qflow = 0.5))
      @test count(m -> m.typ == Sparlectra.VmMeas && m.busIdx == bM, measF) == 1
      passive = Set(findPassiveBuses(netF))
      filter!(m -> !(m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx in passive), measF)
      @test Sparlectra._add_missing_zero_injections!(measF, netF) == 6   # A, M, C
      @test count(m -> m.zero_injection && m.busIdx == bM, measF) == 2
      prepF = Sparlectra._se_prepare(netF, measF)
      @test !any(n -> n.reason == :partial_cluster_injection, prepF.notes)
      append!(netF.measurements, measF)
      # bound of the sum: round-off under constraint, the ZI sigma
      # (1e-3 MVA) under on, where the sum was 0.084 MVA on :parallel
      # without the rows at M
      for (mode, bound) in ((:constraint, 1e-8), (:on, 1e-3))
        resF = with_state_estimation_config(zero_injection = mode, max_iter = 30, update_net = true) do
          runse!(netF, measF)
        end
        @test resF.converged
        @test resF.islands === nothing
        @test resF.dof == dofExpected
        intoM = sum((Int(netF.linkVec[r.linkIdx].toBus) == bM ? 1.0 : -1.0) * complex(r.pFlow_MW, r.qFlow_MVar) for r in calcLinkFlowsSE!(netF))
        @test abs(intoM) < bound
      end
    end

    # --- 6) loads off the model (1.4.1): the estimate runs on the model
    # with its scheduled loads, the measurements come from the same net at
    # 1.3 times the loads (an online case). A busbar coupler A - B whose
    # section B carries no units and a feeder breaker F - D whose line end
    # F carries none: the flow over each follows from the estimated state
    # alone and equals the flow of the measured operating point
    # (calcLinkFlowsKCL! there). Until 1.4.0 the scheduled loads entered
    # the balance and the mismatch was spread uniformly, the coupler then
    # carried a mean of model and state.
    function _off_model_net(f)
      n = Net(name = "se_link_off_model", baseMVA = 100.0)
      for b in ("S", "A", "B", "C", "F", "D")
        addBus!(net = n, busName = b, vn_kV = 110.0)
      end
      addPIModelACLine!(net = n, fromBus = "S", toBus = "A", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = n, fromBus = "B", toBus = "C", r_pu = 0.02, x_pu = 0.15, b_pu = 0.0, status = 1)
      addPIModelACLine!(net = n, fromBus = "A", toBus = "F", r_pu = 0.02, x_pu = 0.12, b_pu = 0.0, status = 1)
      addProsumer!(net = n, busName = "S", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "S")
      addProsumer!(net = n, busName = "A", type = "ENERGYCONSUMER", p = 20.0 * f, q = 6.0 * f)
      addProsumer!(net = n, busName = "C", type = "ENERGYCONSUMER", p = 10.0 * f, q = 3.0 * f)
      addProsumer!(net = n, busName = "D", type = "ENERGYCONSUMER", p = 5.0 * f, q = 2.0 * f)
      addLink!(net = n, fromBus = "A", toBus = "B", status = 1)
      addLink!(net = n, fromBus = "F", toBus = "D", status = 1)
      runpf!(n, 40, 1e-10, 0; method = :rectangular)
      return n
    end
    netT = _off_model_net(1.3)
    calcNetLosses!(netT)
    calcLinkFlowsKCL!(netT)
    fT = [complex(l.pFlow_MW, l.qFlow_MVar) for l in netT.linkVec]
    measT = generateMeasurementsFromPF(netT; noise = false, stddev = measurementStdDevs(vm = 2e-3, pinj = 0.1, qinj = 0.1, pflow = 0.1, qflow = 0.1))
    netM = _off_model_net(1.0)
    resM = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(netM, measT)
    end
    @test resM.converged
    rowsM = calcLinkFlowsSE!(netM)
    @test all(abs(complex(rowsM[j].pFlow_MW, rowsM[j].qFlow_MVar) - fT[j]) < 1e-6 for j in 1:2)
    @test all(r.source == :state for r in rowsM)

    # --- 7) reference chosen by the estimator: the slack injection sits on
    # G, which hangs on GT through a closed breaker only. The branch-only
    # marking of a CGMES import types G Isolated, so the net has no bus
    # typed Slack any more. The estimator takes the fed member GT of the
    # group of the marked unit and pins the angle there at its stored
    # value: on exact data the estimate is the power flow, angles included.
    # Core GT - A - B (meshed), E1 - E a radial spur off B, load at L.
    netR = Net(name = "se_reference", baseMVA = 100.0)
    for b in ("G", "GT", "A", "B", "E1", "E", "L")
      addBus!(net = netR, busName = b, vn_kV = 110.0)
    end
    for (f, t) in (("GT", "A"), ("A", "B"), ("B", "GT"), ("B", "E1"), ("E1", "E"), ("B", "L"))
      addPIModelACLine!(net = netR, fromBus = f, toBus = t, r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
    end
    # the breaker before the units: addLink! takes buses of one type only
    addLink!(net = netR, fromBus = "G", toBus = "GT", status = 1)
    addProsumer!(net = netR, busName = "G", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 5.0, referencePri = "G")
    addProsumer!(net = netR, busName = "A", type = "SYNCHRONOUSMACHINE", p = 10.0, q = 0.0, pMax = 100.0, vm_pu = 1.01)
    addProsumer!(net = netR, busName = "E", type = "SYNCHRONOUSMACHINE", p = 20.0, q = 0.0, pMax = 500.0, vm_pu = 1.0)
    addProsumer!(net = netR, busName = "L", type = "ENERGYCONSUMER", p = 60.0, q = 15.0)
    @test last(runpf!(netR, 40, 1e-10, 0; method = :rectangular)) == 0
    calcNetLosses!(netR)
    vR = [complex(n._vm_pu, n._va_deg) for n in netR.nodeVec]
    markIsolatedBuses!(net = netR)
    bG, bGT, bA = (geNetBusIdx(net = netR, busName = b) for b in ("G", "GT", "A"))
    @test netR.isoNodes == [bG]
    @test !any(n -> getNodeType(n) == Sparlectra.Slack, netR.nodeVec)
    @test Sparlectra._find_slack_idx(netR) == bGT
    measR = generateMeasurementsFromPF(netR; noise = false, stddev = _lstd())
    resR = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(netR, measR)
    end
    @test resR.converged
    live = [b for b in eachindex(netR.nodeVec) if b != bG]
    @test maximum(abs(netR.nodeVec[b]._vm_pu - real(vR[b])) for b in live) < 1e-6
    @test maximum(abs(netR.nodeVec[b]._va_deg - imag(vR[b])) for b in live) < 1e-6
    # without the marked unit the core unit at A wins over the larger unit
    # at E, which sits at the end of the spur (its only neighbour E1 is
    # outside the meshed core)
    filter!(ps -> ps.referencePri === nothing, netR.prosumpsVec)
    @test Sparlectra._se_choose_reference(netR) == bA

    # --- 8) rule 2 on a net that never had a reference (no referencePri,
    # no bus typed Slack). Core GT - A - B; M hangs on GT through one branch
    # (a unit behind its block transformer, not at the edge); E at the end
    # of the spur B - E1 - E (at the edge). Sizes A 100 < M 300 < E 500 MW:
    # E is the largest but at the edge, M wins over the smaller core unit A.
    function _ref_net()
      n = Net(name = "se_reference_core", baseMVA = 100.0)
      for b in ("GT", "A", "B", "M", "E1", "E")
        addBus!(net = n, busName = b, vn_kV = 110.0)
      end
      for (f, t) in (("GT", "A"), ("A", "B"), ("B", "GT"), ("GT", "M"), ("B", "E1"), ("E1", "E"))
        addPIModelACLine!(net = n, fromBus = f, toBus = t, r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
      end
      return n
    end
    netC = _ref_net()
    for (b, pmax) in (("A", 100.0), ("M", 300.0), ("E", 500.0))
      addProsumer!(net = netC, busName = b, type = "SYNCHRONOUSMACHINE", p = 10.0, q = 0.0, pMax = pmax)
    end
    @test !any(n -> getNodeType(n) == Sparlectra.Slack, netC.nodeVec)
    @test Sparlectra._find_slack_idx(netC) == geNetBusIdx(net = netC, busName = "M")

    # --- 9) rule 3 tie: two core units of equal priority and size at A and
    # B. The smaller bus index wins (A), independent of the prosumer order
    # and of earlier calls.
    netT2 = _ref_net()
    for b in ("B", "A")
      addProsumer!(net = netT2, busName = b, type = "SYNCHRONOUSMACHINE", p = 10.0, q = 0.0, pMax = 200.0)
    end
    bAt = geNetBusIdx(net = netT2, busName = "A")
    @test bAt < geNetBusIdx(net = netT2, busName = "B")
    @test Sparlectra._se_choose_reference(netT2) == bAt
    reverse!(netT2.prosumpsVec)
    @test Sparlectra._se_choose_reference(netT2) == bAt
    @test Sparlectra._se_choose_reference(netT2) == bAt

    # --- 10) two network islands without a bus typed Slack: in each the
    # slack unit hangs on the island through a closed breaker only. The
    # estimate runs island by island; every island gets its own angle
    # reference (the island subnet pins one of its buses at its stored
    # angle), so the estimate is the power flow in both islands, angles
    # included.
    netI = Net(name = "se_two_islands", baseMVA = 100.0)
    for b in ("G1", "T1", "A1", "B1", "L1", "G2", "T2", "A2", "B2", "L2")
      addBus!(net = netI, busName = b, vn_kV = 110.0)
    end
    for k in ("1", "2")
      for (f, t) in (("T", "A"), ("A", "B"), ("B", "T"), ("B", "L"))
        addPIModelACLine!(net = netI, fromBus = f * k, toBus = t * k, r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
      end
      addLink!(net = netI, fromBus = "G" * k, toBus = "T" * k, status = 1)
    end
    addProsumer!(net = netI, busName = "G1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "G1")
    addProsumer!(net = netI, busName = "G2", type = "SYNCHRONOUSMACHINE", p = 0.0, vm_pu = 1.01, va_deg = 0.0, referencePri = "G2")
    addProsumer!(net = netI, busName = "L1", type = "ENERGYCONSUMER", p = 40.0, q = 10.0)
    addProsumer!(net = netI, busName = "L2", type = "ENERGYCONSUMER", p = 25.0, q = 8.0)
    @test last(runpf!(netI, 40, 1e-10, 0; method = :rectangular, islands_enabled = true)) == 0
    calcNetLosses!(netI)
    vI = [complex(n._vm_pu, n._va_deg) for n in netI.nodeVec]
    markIsolatedBuses!(net = netI)
    @test !any(n -> getNodeType(n) == Sparlectra.Slack, netI.nodeVec)
    measI = generateMeasurementsFromPF(netI; noise = false, stddev = _lstd())
    resI = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(netI, measI)
    end
    @test resI.converged
    @test length(resI.islands) == 2
    @test all(r -> r.estimated && r.converged, resI.islands)
    liveI = [b for b in eachindex(netI.nodeVec) if !(b in netI.isoNodes)]
    @test maximum(abs(netI.nodeVec[b]._vm_pu - real(vI[b])) for b in liveI) < 1e-6
    @test maximum(abs(netI.nodeVec[b]._va_deg - imag(vI[b])) for b in liveI) < 1e-6

    # --- 10b) the island pin is the reference _se_choose_reference picks on
    # the island, not the first bus of the island: here every island starts
    # with its load bus at the edge, the unit sits behind a breaker at the
    # other end. Each island subnet pins the unit bus, and the estimate is
    # still the power flow.
    netJ = Net(name = "se_two_islands_pin", baseMVA = 100.0)
    for k in ("1", "2"), b in ("L", "B", "A", "T", "G")
      addBus!(net = netJ, busName = b * k, vn_kV = 110.0)
    end
    for k in ("1", "2")
      for (f, t) in (("T", "A"), ("A", "B"), ("B", "T"), ("B", "L"))
        addPIModelACLine!(net = netJ, fromBus = f * k, toBus = t * k, r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
      end
      addLink!(net = netJ, fromBus = "G" * k, toBus = "T" * k, status = 1)
    end
    addProsumer!(net = netJ, busName = "G1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "G1")
    addProsumer!(net = netJ, busName = "G2", type = "SYNCHRONOUSMACHINE", p = 0.0, vm_pu = 1.01, va_deg = 0.0, referencePri = "G2")
    addProsumer!(net = netJ, busName = "L1", type = "ENERGYCONSUMER", p = 40.0, q = 10.0)
    addProsumer!(net = netJ, busName = "L2", type = "ENERGYCONSUMER", p = 25.0, q = 8.0)
    @test last(runpf!(netJ, 40, 1e-10, 0; method = :rectangular, islands_enabled = true)) == 0
    calcNetLosses!(netJ)
    vJ = [complex(n._vm_pu, n._va_deg) for n in netJ.nodeVec]
    markIsolatedBuses!(net = netJ)
    @test !any(n -> getNodeType(n) == Sparlectra.Slack, netJ.nodeVec)
    measJ = generateMeasurementsFromPF(netJ; noise = false, stddev = _lstd())
    partJ = Sparlectra._se_island_partition(netJ, measJ)
    rowsJ = partJ.rows
    @test length(rowsJ) == 2
    for row in rowsJ
      sub = Sparlectra._se_island_subnet(netJ, row)
      pin = getCompName(sub.inet.nodeVec[last(sub.inet.slackVec)].comp)
      first_bus = getCompName(sub.inet.nodeVec[1].comp)
      @test startswith(first_bus, "L")
      @test startswith(pin, "G")
    end
    resJ = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(netJ, measJ)
    end
    @test resJ.converged
    @test length(resJ.islands) == 2
    @test all(r -> r.estimated && r.converged, resJ.islands)
    liveJ = [b for b in eachindex(netJ.nodeVec) if !(b in netJ.isoNodes)]
    @test maximum(abs(netJ.nodeVec[b]._vm_pu - real(vJ[b])) for b in liveJ) < 1e-6
    @test maximum(abs(netJ.nodeVec[b]._va_deg - imag(vJ[b])) for b in liveJ) < 1e-6
  end)() end

  return true
end

function test_state_estimation_se_view()::Bool
  # The static SE view classifies controllers (frozen),
  # shunt releases, link clusters, and excluded measurements. The controller
  # row uses a series-reactance controller (the view is type-agnostic via
  # collect_outer_controllers).
  @testset "State estimation se_view" begin (function ()
    net = create_se_link_net(shunt_buses = ["B2"])
    runpf!(net, 40, 1e-10, 0; method = :rectangular)
    meas = generateMeasurementsFromPF(net; includeShuntQ = true, noise = false)
    append!(net.measurements, meas)
    # post-PF additions: se_view itself never solves, so the injection-mode
    # shunt (which the merged PF path rejects) can be registered here
    addLink!(net = net, fromBus = "B1", toBus = "B2", status = 0)
    addShunt!(net = net, busName = "B1", pShunt = 0.0, qShunt = 5.0, bus_shunt_model = "voltage_dependent_injection")
    addSeriesReactanceControl!(net; fromBus = "S", toBus = "B1", p_target_mw = 5.0, x_min_pu = 0.05, x_max_pu = 0.4)
    addPflowMeasurement!(net; value = 1.0, sigma = 0.5, linkNr = 1)
    setShuntEstimation!(net; busName = "B2")
    setShuntEstimation!(net; busName = "B1")

    view = se_view(net)
    @test length(view.controllers) == 1
    @test view.controllers[1].enabled
    @test length(view.shunts) == 2
    statuses = Dict(s.busName => s.status for s in view.shunts)
    @test statuses["B2"] == :released
    @test statuses["B1"] == :injection_mode_rejected
    @test length(view.links.closed_clusters) == 1
    @test length(view.links.open_links) == 1
    cl = view.links.closed_clusters[1]
    @test sort(cl.members) == sort([geNetBusIdx(net = net, busName = "B1"), geNetBusIdx(net = net, busName = "B1a")])
    # the P row on the closed link is a WLS row, not an exclusion
    @test !any(n -> n.id == "Pflow_link_1", view.excluded_measurements)

    io = IOBuffer()
    print_se_view(io, view)
    txt = String(take!(io))
    @test occursin("SE view", txt)
    @test occursin("closed cluster", txt)
    io2 = IOBuffer()
    print_se_view(io2, view; format = :markdown)
    @test occursin("## SE view", String(take!(io2)))
  end)() end

  return true
end

function test_state_estimation_robust_r()::Bool
  # Two-stage robust R modification. The gate is the
  # solve/diagnosis separation: robust changes the estimate, never the
  # original-sigma statistics.
  @testset "State estimation robust R modification" begin (function ()
    # --- stage classification (unit level): t = 2, 4, 8 -> stages 0/1/2
    σ = 0.5
    s0 = Sparlectra._robust_stage(2.0 * σ, σ)
    s1 = Sparlectra._robust_stage(4.0 * σ, σ)
    s2 = Sparlectra._robust_stage(8.0 * σ, σ)
    @test s0 == (0, σ)
    @test s1[1] == 1
    @test isapprox(s1[2], σ * (2.0 * 4.0 / 3.0 - 1.0); rtol = 1e-12)
    @test s2[1] == 2
    @test isapprox(s2[2], 8.0 * σ / 3.0; rtol = 1e-12)
    # virtual measurements are exempt regardless of t
    @test Sparlectra._robust_stage(100.0, 1e-7) == (0, 1e-7)
    # the row-level method exempts what elimination protects: a
    # zero-injection row, a derived row and a restoration pseudo row with a
    # real sigma stay at stage 0 at t = 200, a plain row and a :pseudo row
    # with the same sigma reach stage 2. The origin decides, not the id: a
    # SHDERIV id on a measured row protects nothing
    ziRow = Measurement(typ = Sparlectra.PinjMeas, value = 0.0, sigma = σ, busIdx = 1, id = "ZI_PINJ_bus_1", zero_injection = true)
    shRow = Measurement(typ = Sparlectra.QinjMeas, value = 0.0, sigma = σ, busIdx = 1, id = "SHDERIV_bus_1", origin = :derived)
    restoreRow = Measurement(typ = Sparlectra.PinjMeas, value = 0.0, sigma = σ, busIdx = 1, id = "Pinj_bus_1", origin = :pseudo_restore)
    plainRow = Measurement(typ = Sparlectra.PinjMeas, value = 0.0, sigma = σ, busIdx = 1, id = "Pinj_bus_1")
    pseudoRow = Measurement(typ = Sparlectra.PinjMeas, value = 0.0, sigma = σ, busIdx = 1, id = "Pinj_bus_1", origin = :pseudo)
    idOnlyRow = Measurement(typ = Sparlectra.QinjMeas, value = 0.0, sigma = σ, busIdx = 1, id = "SHDERIV_bus_1")
    @test Sparlectra._robust_stage(ziRow, 100.0, 3.0, 6.0) == (0, σ)
    @test Sparlectra._robust_stage(shRow, 100.0, 3.0, 6.0) == (0, σ)
    @test Sparlectra._robust_stage(restoreRow, 100.0, 3.0, 6.0) == (0, σ)
    for row in (plainRow, pseudoRow, idOnlyRow)
      @test Sparlectra._robust_stage(row, 100.0, 3.0, 6.0) === Sparlectra._robust_stage(100.0, σ, 3.0, 6.0)
    end
    @test_throws ErrorException Measurement(typ = Sparlectra.PinjMeas, value = 0.0, sigma = σ, busIdx = 1, origin = :guessed)

    # --- integration: one 10 sigma gross error on a meshed case
    std = measurementStdDevs(vm = 0.002, pinj = 0.5, qinj = 0.5, pflow = 0.5, qflow = 0.5)
    net = createTest3BusNet()
    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    @test ite > 0
    Vref = buildVoltageVector(net)

    _meas() = generateMeasurementsFromPF(net; noise = true, stddev = std, rng = MersenneTwister(42))
    meas = _meas()
    badIdx = findfirst(m -> m.typ == Sparlectra.PflowMeas, meas)
    bm = meas[badIdx]
    meas[badIdx] = Measurement(typ = bm.typ, value = bm.value + 10.0 * bm.sigma, sigma = bm.sigma, active = bm.active, busIdx = bm.busIdx, branchIdx = bm.branchIdx, direction = bm.direction, id = bm.id, origin = bm.origin)

    resPlain = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust = false) do
      runse!(net, meas)
    end
    resRobust = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust = true) do
      runse!(net, meas)
    end
    # noise-only reference: the same measurement set without the gross error
    resClean0 = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust = false) do
      runse!(net, _meas())
    end
    @test resPlain.converged && resRobust.converged && resClean0.converged
    devPlain = maximum(abs.(resPlain.voltages .- Vref))
    devRobust = maximum(abs.(resRobust.voltages .- Vref))
    devClean = maximum(abs.(resClean0.voltages .- Vref))
    # robust suppresses the gross error: closer to the true state, and back
    # to the noise floor of the error-free run (within a factor of 2)
    @test devRobust < devPlain
    @test devRobust < 2.0 * devClean
    # the faulted measurement reaches stage 2 in the final iteration
    @test resPlain.robustRows === nothing
    @test resRobust.robustRows !== nothing
    rr = only(r for r in resRobust.robustRows if r.id == bm.id)
    @test rr.stage == 2
    @test rr.t > 6.0
    @test rr.measurement_index == badIdx
    @test rr.sigma_factor > 1.0

    # --- recovery: a consistent set has large flat-start residuals but every
    # measurement returns to stage 0 by the final iteration
    resClean = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust = true) do
      runse!(net, _meas())
    end
    @test resClean.converged
    @test isempty(resClean.robustRows)

    # --- statistics separation (the gate): with robust active, the
    # normalized residual of the faulted measurement still exceeds the
    # threshold (original sigmas) and the ranking names it first
    report = with_state_estimation_config(max_iter = 40, tol = 1e-8, robust = true) do
      validate_measurements(net, meas)
    end
    @test report.robust_rows !== nothing && !isempty(report.robust_rows)
    top = first(report.measurement_ranking)
    @test top.measurement_index == badIdx
    @test top.abs_normalized_residual >= 3.0
    @test top.suspicious

    # --- generalized knees (0.10.0): defaults reproduce the fixed 3/6
    # formulas bitwise, t = k1 is still stage 0, just above k1 the modified
    # sigma is continuous (sigma_mod -> sigma), and the constant stage
    # divides by k1
    @test Sparlectra._robust_stage(4.0 * σ, σ, 3.0, 6.0) === Sparlectra._robust_stage(4.0 * σ, σ)
    k1 = 2.5
    k2 = 5.0
    @test Sparlectra._robust_stage(k1 * σ, σ, k1, k2) == (0, σ)
    scont = Sparlectra._robust_stage((k1 + 1e-9) * σ, σ, k1, k2)
    @test scont[1] == 1
    @test isapprox(scont[2], σ; atol = 1e-6)
    shigh = Sparlectra._robust_stage((k2 + 1.0) * σ, σ, k1, k2)
    @test shigh[1] == 2
    @test isapprox(shigh[2], (k2 + 1.0) * σ / k1; rtol = 1e-12)

    # --- robust_mode selection (0.10.0): staged with default knees is
    # BITWISE the legacy Bool robust = true; an explicit robust_mode wins
    # over the Bool
    resStaged = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust_mode = :staged, robust_k1 = 3.0, robust_k2 = 6.0) do
      runse!(net, meas)
    end
    @test resStaged.voltages == resRobust.voltages
    @test resStaged.objectiveJ == resRobust.objectiveJ
    @test Sparlectra._se_effective_robust_mode(Sparlectra.StateEstimationConfig(robust = true)) === :staged
    @test Sparlectra._se_effective_robust_mode(Sparlectra.StateEstimationConfig(robust = true, robust_mode = :replacement)) === :replacement

    # --- staged leaves zero-injection rows alone: a ZI row with a real
    # sigma at a bus that injects about 30 MW (t near 60) is the row the
    # knees would widen most; it must not appear among the modified rows
    measZI = copy(meas)
    ziBus = meas[findlast(m -> m.typ == Sparlectra.PinjMeas, meas)].busIdx
    push!(measZI, Measurement(typ = Sparlectra.PinjMeas, value = 0.0, sigma = 0.5, busIdx = ziBus, id = "ZI_PINJ_bus_$(ziBus)", zero_injection = true))
    resZI = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust_mode = :staged, topology_precheck = false) do
      runse!(net, measZI)
    end
    @test resZI.converged
    @test resZI.robustRows !== nothing
    @test !any(r -> r.id == "ZI_PINJ_bus_$(ziBus)", resZI.robustRows)

    # --- replacement mode (0.10.0): judged on the CONVERGED state, it
    # suppresses exactly the corrupted row (stage 3, fixed suppression
    # sigma), pulls the estimate back toward the truth, and keeps all
    # statistics on the original sigmas. An unreachable threshold leaves
    # the solve bitwise plain.
    resReplHi = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust_mode = :replacement, k_suppress = 1.0e9) do
      runse!(net, meas)
    end
    @test resReplHi.voltages == resPlain.voltages
    resRepl = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, robust_mode = :replacement, k_suppress = 6.0, suppression_sigma = 2000.0) do
      runse!(net, meas)
    end
    @test resRepl.converged
    @test resRepl.robustRows !== nothing && length(resRepl.robustRows) == 1
    rrep = only(resRepl.robustRows)
    @test rrep.id == bm.id
    @test rrep.stage == 3
    @test rrep.sigma_factor ≈ 2000.0 / bm.sigma
    devRepl = maximum(abs.(resRepl.voltages .- Vref))
    @test devRepl < devPlain
    @test devRepl < 2.0 * devClean
    # J is reported on the ORIGINAL sigmas: removing the bad row's pull
    # makes its residual grow, so J exceeds the plain solve's J
    @test resRepl.objectiveJ > resPlain.objectiveJ
    # virtual rows stay exempt: a ZI pseudo-measurement far off the truth
    # would otherwise be suppressed; the classifier alone proves the guard
    @test Sparlectra._robust_stage(100.0, 1e-7, 3.0, 6.0) == (0, 1e-7)

    # --- k_eliminate exposure: a lowered threshold marks more rows
    # suspicious, a raised one clears the corrupted row from candidacy
    repLoose = with_state_estimation_config(max_iter = 40, tol = 1e-8, k_eliminate = 50.0) do
      validate_measurements(net, meas)
    end
    @test !any(r -> r.suspicious, repLoose.measurement_ranking)
    repTight = with_state_estimation_config(max_iter = 40, tol = 1e-8, k_eliminate = 1.0) do
      validate_measurements(net, meas)
    end
    @test count(r -> r.suspicious, repTight.measurement_ranking) >= count(r -> r.suspicious, report.measurement_ranking)
  end)() end

  return true
end

function test_state_estimation_wilson_hilferty()::Bool
  # The Wilson-Hilferty band test decides for all nu,
  # with the two-sided reasons and the redundancy notes.
  @testset "State estimation Wilson-Hilferty band test" begin (function ()
    # nu = 4: asymmetric acceptance interval. J = 15 exceeds the OLD
    # symmetric upper bound (nu + 3 sqrt(2 nu) = 12.49) but passes WH
    # (upper bound = nu (mu + 3 sigma)^3 = 18.02); the lower bound is above 0.
    v15 = Sparlectra._band_test_verdict(15.0, 4)
    @test v15.passed
    @test abs(v15.z_legacy) > 3.0   # the old test would have failed here
    vlow = Sparlectra._band_test_verdict(0.01, 4)
    @test !vlow.passed
    @test vlow.reason == :low
    vhigh = Sparlectra._band_test_verdict(30.0, 4)
    @test !vhigh.passed
    @test vhigh.reason == :high
    # nu = 0: no redundancy, test skipped and reported as not passed
    v0 = Sparlectra._band_test_verdict(0.0, 0)
    @test !v0.passed
    @test v0.reason == :no_redundancy
    # nu = 10 carries the small-redundancy note; nu = 40 does not
    @test Sparlectra._band_test_verdict(10.0, 10).small_redundancy
    @test !Sparlectra._band_test_verdict(40.0, 40).small_redundancy

    # integration: noise-free synthetic set fails :low, gross error :high
    net = createTest3BusNet()
    runpf!(net, 40, 1e-10, 0; method = :rectangular)
    std = measurementStdDevs(vm = 0.002, pinj = 0.5, qinj = 0.5, pflow = 0.5, qflow = 0.5)
    measClean = generateMeasurementsFromPF(net; noise = false, stddev = std)
    repLow = with_state_estimation_config(max_iter = 30, tol = 1e-8) do
      validate_measurements(net, measClean)
    end
    @test repLow.converged
    @test !repLow.global_consistency
    @test repLow.objective.reason == :low
    @test repLow.objective.small_redundancy   # nu = 16 < 30
    sLow = summarize_se_diagnostics(repLow)
    @test occursin("implausibly small", sLow.reason)
    @test occursin("overestimated", sLow.reason)
    # a :low band is not bad data: the sequential elimination does not start
    # (until 0.32.1 it ran on every band failure and reported the budget or
    # the missing suspects instead of the reason)
    diagLow = with_state_estimation_config(max_iter = 30, tol = 1e-8, max_eliminations = 3) do
      runse_diagnostics(net, measClean)
    end
    @test diagLow.stop_reason == :band_low
    @test isempty(diagLow.eliminations)

    measBad = generateMeasurementsFromPF(net; noise = true, stddev = std, rng = MersenneTwister(7))
    bi = findfirst(m -> m.typ == Sparlectra.VmMeas, measBad)
    bmm = measBad[bi]
    measBad[bi] = Measurement(typ = bmm.typ, value = bmm.value + 10.0 * bmm.sigma, sigma = bmm.sigma, active = bmm.active, busIdx = bmm.busIdx, branchIdx = bmm.branchIdx, direction = bmm.direction, id = bmm.id, origin = bmm.origin)
    repHigh = with_state_estimation_config(max_iter = 30, tol = 1e-8) do
      validate_measurements(net, measBad)
    end
    @test !repHigh.global_consistency
    @test repHigh.objective.reason == :high

    # printed report carries the Wilson-Hilferty line
    io = IOBuffer()
    print_se_diagnostics(io, repLow; topN = 3)
    txt = String(take!(io))
    @test occursin("Wilson-Hilferty", txt)
    @test occursin("reason=low", txt)
  end)() end

  return true
end

function test_state_estimation_diagnostics_unification()::Bool
  # Diagnostics share the estimator's extended state
  # definition (B states of released shunts, nu included).
  @testset "State estimation diagnostics unification" begin (function ()
    stdn = measurementStdDevs(vm = 0.002, pinj = 0.5, qinj = 0.5, pflow = 0.5, qflow = 0.5, shuntq = 0.5)
    net = create_se_shunt_net()
    runpf!(net, 40, 1e-10, 0; method = :rectangular)
    meas = generateMeasurementsFromPF(net; includeShuntQ = true, noise = true, stddev = stdn, rng = MersenneTwister(5))
    # gross error elsewhere (a Pflow), released shunt with direct measurement
    badIdx = findfirst(m -> m.typ == Sparlectra.PflowMeas, meas)
    bm = meas[badIdx]
    meas[badIdx] = Measurement(typ = bm.typ, value = bm.value + 10.0 * bm.sigma, sigma = bm.sigma, active = bm.active, busIdx = bm.busIdx, branchIdx = bm.branchIdx, direction = bm.direction, id = bm.id, origin = bm.origin)
    setShuntEstimation!(net; busName = "LoadB")

    report = with_state_estimation_config(max_iter = 40, tol = 1e-8) do
      validate_measurements(net, meas)
    end
    @test report.converged
    # nu counts the B state: m - (2 nbus - 1) - 1
    nbus = length(net.nodeVec)
    m = length(report.measurement_ranking)
    @test report.objective.dof == m - (2 * nbus - 1) - 1
    @test !only(r for r in report.result.shuntEstimates).frozen
    # ranking consistent with the estimator: the gross error tops the list
    @test first(report.measurement_ranking).measurement_index == badIdx

    # frozen case: no direct measurement, diagnostics behave exactly like the
    # estimator (frozen with warning, no B state in nu)
    measNoQ = [mm for mm in meas if mm.typ != Sparlectra.ShuntQMeas]
    repFrozen = Test.@test_logs (:warn, r"no active direct shunt measurement") match_mode = :any with_state_estimation_config(() -> validate_measurements(net, measNoQ); max_iter = 40, tol = 1e-8)
    @test only(r for r in repFrozen.result.shuntEstimates).frozen
    mF = length(repFrozen.measurement_ranking)
    @test repFrozen.objective.dof == mF - (2 * nbus - 1)
  end)() end

  @testset "Topology precheck notes the skipped flow rule at a flat start" begin (function ()
    # shipped sp_case14 with its measurement set; the readings of the most
    # loaded measured branch are set to zero. Under the stored solved
    # state the precheck names that branch (closed, no flow); with every
    # angle at 0 there is no expectation, the rule is skipped and the
    # summary says so instead of staying silent.
    net = importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json"))
    readMeasurementTable!(net; file = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.measurements.csv"), zero_injection = false)
    isflow(m) = m.typ in (Sparlectra.PflowMeas, Sparlectra.QflowMeas, Sparlectra.ImagMeas) && m.branchIdx !== nothing
    pf = [m for m in net.measurements if m.typ == Sparlectra.PflowMeas && m.branchIdx !== nothing]
    k = pf[argmax([abs(m.value) for m in pf])].branchIdx
    dead = [isflow(m) && m.branchIdx == k ? Measurement(typ = m.typ, value = 0.0, sigma = m.sigma, active = m.active, busIdx = m.busIdx, branchIdx = m.branchIdx, direction = m.direction, id = m.id) : m for m in net.measurements]
    rule2(pre) = [f for f in pre.findings if f.kind == :closed_element_without_flow]
    pre = validate_topology(net, dead)
    @test isempty(pre.notes)
    @test any(f -> occursin("branch $(k) ", f.location), rule2(pre))
    for n in net.nodeVec
      n._vm_pu = 1.0
      n._va_deg = 0.0
    end
    pre = validate_topology(net, dead)
    @test isempty(rule2(pre))
    @test length(pre.notes) == 1
    @test occursin("rule 2 (closed branch without flow) skipped: flat start, no expected state", pre.summary)
  end)() end

  return true
end

function test_state_estimation_se_chain()::Bool
  # PF started from the SE result. :se_state starts from
  # the estimated voltages (model injections authoritative), :se_snapshot
  # additionally takes the nodal balances (0/1 iterations, slack pickup at
  # tolerance, persistent model untouched). Both error without a preceding SE.
  @testset "State estimation SE-to-PF chain" begin (function ()
    net = create_se_shunt_net()
    iteFlat, ergFlat = runpf!(net, 40, 1e-10, 0; method = :rectangular, opt_flatstart = true)
    @test ergFlat == 0
    std = measurementStdDevs(vm = 1e-4, pinj = 1e-3, qinj = 1e-3, pflow = 1e-3, qflow = 1e-3, shuntq = 1e-3)
    meas = generateMeasurementsFromPF(net; includeShuntQ = true, noise = false, stddev = std)
    res = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(net, meas)
    end
    @test res.converged

    # :se_state: strictly fewer iterations than the flat start on this case
    r1 = runpf_from_se!(net, 40, 1e-10, 0; mode = :se_state, method = :rectangular)
    @test r1.converged
    @test r1.iterations < iteFlat
    @test r1.mode == :se_state

    # :se_snapshot: immediate convergence, tiny slack pickup, persistent
    # model loads bitwise untouched
    with_state_estimation_config(() -> runse!(net, meas); max_iter = 30, tol = 1e-10, update_net = true)   # re-register after the PF overwrote V
    loadsBefore = [(n._pƩLoad, n._qƩLoad) for n in net.nodeVec]
    r2 = runpf_from_se!(net, 40, 1e-10, 0; mode = :se_snapshot, method = :rectangular)
    @test r2.converged
    @test r2.iterations <= 1
    @test abs(r2.slack_pickup_mw) < 1e-6
    @test abs(r2.slack_pickup_mvar) < 1e-6
    @test loadsBefore == [(n._pƩLoad, n._qƩLoad) for n in net.nodeVec]

    # SE state CSV persistence: a fresh net restores and chains
    f = joinpath(mktempdir(), "se_state.csv")
    with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(net, meas)
    end
    writeSEStateCSV(net; file = f)
    net2 = create_se_shunt_net()
    readSEStateCSV!(net2; file = f)
    r3 = runpf_from_se!(net2, 40, 1e-10, 0; mode = :se_snapshot, method = :rectangular)
    @test r3.converged && r3.iterations <= 1

    # both modes error clearly without a preceding SE result
    net3 = create_se_shunt_net()
    for mode in (:se_state, :se_snapshot)
      err = try
        runpf_from_se!(net3, 40, 1e-10, 0; mode = mode)
        nothing
      catch e
        sprint(showerror, e)
      end
      @test err !== nothing && occursin("no preceding state-estimation", err)
    end

    # measurement/model DISCREPANCY: the case the original noise-free chain
    # test could not distinguish (takeover == model there), which left the
    # phase-5 snapshot takeover inert without any test noticing. With the
    # model drifting after the measurements were taken, the two modes must
    # converge differently: :se_state balances the drift through the slack,
    # :se_snapshot reproduces the estimated point with zero start mismatch.
    net4 = create_se_shunt_net()
    runpf!(net4, 40, 1e-10, 0; method = :rectangular)
    meas4 = generateMeasurementsFromPF(net4; noise = false, stddev = std)
    addProsumer!(net = net4, busName = "LoadA", type = "ENERGYCONSUMER", p = 7.0, q = 0.0)   # post-measurement drift
    with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(net4, meas4)
    end
    nPros4 = length(net4.prosumpsVec)
    rSt = runpf_from_se!(net4, 40, 1e-10, 0; mode = :se_state, method = :rectangular)
    vmSt = [n._vm_pu for n in net4.nodeVec]
    rSn = runpf_from_se!(net4, 40, 1e-10, 0; mode = :se_snapshot, method = :rectangular)
    vmSn = [n._vm_pu for n in net4.nodeVec]
    @test rSt.converged && rSn.converged
    @test abs(rSt.slack_pickup_mw) > 4.0          # the drift lands in the slack
    @test rSn.iterations <= 1                     # zero mismatch at the start
    @test abs(rSn.slack_pickup_mw) < 1e-6
    @test maximum(abs.(vmSt .- vmSn)) > 1e-5      # the modes are measurably different
    @test length(net4.prosumpsVec) == nPros4      # delta prosumers cleaned up
  end)() end

  return true
end

# two islands without a connection: A1-A2-A3 (meshed) and B1-B2, each with
# its own reference
function _se_two_island_net()
  net = Net(name = "se_islands", baseMVA = 100.0)
  for b in ("A1", "A2", "A3", "B1", "B2")
    addBus!(net = net, busName = b, vn_kV = 110.0)
  end
  addPIModelACLine!(net = net, fromBus = "A1", toBus = "A2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "A2", toBus = "A3", r_pu = 0.012, x_pu = 0.09, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "A1", toBus = "A3", r_pu = 0.011, x_pu = 0.085, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
  addProsumer!(net = net, busName = "A1", type = "EXTERNALNETWORKINJECTION", referencePri = "A1", vm_pu = 1.02, va_deg = 0.0)
  addProsumer!(net = net, busName = "A2", type = "ENERGYCONSUMER", p = 30.0, q = 10.0)
  addProsumer!(net = net, busName = "A3", type = "ENERGYCONSUMER", p = 20.0, q = 6.0)
  addProsumer!(net = net, busName = "B1", type = "EXTERNALNETWORKINJECTION", referencePri = "B1", vm_pu = 1.0, va_deg = 0.0)
  addProsumer!(net = net, busName = "B2", type = "ENERGYCONSUMER", p = 12.0, q = 4.0)
  return net
end

# two disconnected copies of the meshed tap topology (branches per island
# block: 1/2 lines, 3/4 trafos (a), 5/6 lines, 7/8 trafos (b)), every
# transformer with the fraction grid of `step`
function _se_two_island_tap_net(step::Float64)::Net
  net = Net(name = "tap_islands", baseMVA = 100.0)
  for sfx in ("a", "b")
    for (b, vn) in (("H1", 110.0), ("H2", 110.0), ("L1", 20.0), ("L2", 20.0))
      addBus!(net = net, busName = b * sfx, vn_kV = vn)
    end
    addProsumer!(net = net, busName = "H1" * sfx, type = "EXTERNALNETWORKINJECTION", referencePri = "H1" * sfx, vm_pu = 1.02, va_deg = 0.0)
    addProsumer!(net = net, busName = "L1" * sfx, type = "ENERGYCONSUMER", p = 25.0, q = 8.0)
    addProsumer!(net = net, busName = "L2" * sfx, type = "ENERGYCONSUMER", p = 15.0, q = 5.0)
    addPIModelACLine!(net = net, fromBus = "H1" * sfx, toBus = "H2" * sfx, r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "L1" * sfx, toBus = "L2" * sfx, r_pu = 0.02, x_pu = 0.1, b_pu = 0.0, status = 1)
    addPIModelTrafo!(net = net, fromBus = "H1" * sfx, toBus = "L1" * sfx, r_pu = 0.002, x_pu = 0.06, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
    addPIModelTrafo!(net = net, fromBus = "H2" * sfx, toBus = "L2" * sfx, r_pu = 0.002, x_pu = 0.06, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
  end
  for br in net.branchVec
    br.ratio == 0.0 && continue
    br.has_ratio_tap = true
    br.ratio_tap_declared = true
    br.tap_step = step
  end
  return net
end

# largest deviation in MW/MVAr of the branch flows (both ends) and losses of
# `net` from those of the solved truth net `tnet` (same topology); Inf when
# a value is missing, for example on a net that never got flows. The truth
# flows come from calcNetLosses! on the solved truth voltages (runpf! leaves
# the branch flows empty).
function _se_flow_deviation(net::Net, tnet::Net)::Float64
  _val(x) = x === nothing ? Inf : x
  calcNetLosses!(tnet)
  dev = 0.0
  for (br, tb) in zip(net.branchVec, tnet.branchVec)
    for (a, b) in ((br.fBranchFlow, tb.fBranchFlow), (br.tBranchFlow, tb.tBranchFlow))
      (a === nothing || b === nothing) && return Inf
      dev = max(dev, abs(_val(a.pFlow) - _val(b.pFlow)), abs(_val(a.qFlow) - _val(b.qFlow)))
    end
    dev = max(dev, abs(_val(br.pLosses) - _val(tb.pLosses)), abs(_val(br.qLosses) - _val(tb.qLosses)))
  end
  return dev
end

function test_state_estimation_islands_parallel()::Bool
  # The island-wise SE on worker threads against the serial island loop. Run
  # in the se profile and, repeated with four threads, in the threads profile
  # (tools/run_gates.sh threads).
  @testset "State estimation island-wise, parallel equals serial" begin (function ()
    net = _se_two_island_net()
    ite, erg = runpf!(net, 40, 1e-10, 0; islands_enabled = true)
    @test erg == 0
    meas = generateMeasurementsFromPF(net; noise = false)

    # 0.30.2: islands estimated on their own tasks equal the serial run.
    # The fixture's islands have 3 and 2 buses, so the size threshold is
    # lowered to 1; the serial reference switches runtime.parallel off.
    function _se_islands_with(parallel::Bool)
      active = Sparlectra.active_sparlectra_config()
      pf = Sparlectra._copy_powerflow_with(active.powerflow; islands_parallel_min_buses = 1)
      rt = Sparlectra.RuntimeConfig(parallel = Sparlectra.ParallelRuntimeConfig(enabled = parallel))
      cfg = Sparlectra._sparlectra_config_with(active; powerflow = pf, runtime = rt)
      return Sparlectra.with_sparlectra_config(cfg) do
        with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
          runse!(net, meas)
        end
      end
    end
    se_serial = _se_islands_with(false)
    for _ = 1:5
      se_par = _se_islands_with(true)
      @test se_par.voltages == se_serial.voltages
      @test se_par.residuals == se_serial.residuals
      @test se_par.objectiveJ == se_serial.objectiveJ
      @test [i.iterations for i in se_par.islands] == [i.iterations for i in se_serial.islands]
    end
    parallel_comparison_report("SE, two islands (5 repeats)")

    # tap regulators on worker threads (0.60.0): island a releases a set
    # derived from the branch fields (fraction grid, truth +2 steps), island
    # b a stored set (CGMES-like ratio changer of 1 %, truth -3 steps);
    # update_taps writes the fixed steps back through the island mirror. Rows
    # and the written-back taps equal the serial run, repeated.
    stored(step) = Sparlectra.SETapChangerSet(ratio_n = 1.0, changers = [Sparlectra.SETapChanger(name = "RTC", mrid = "_rtc_b", kind = :ratio, role = :ratio, side = :from, du = 0.01, neutral = 0, low = -8, high = 8, step = step)], origin = :cgmes)
    function _tap_island_net(truth::Bool)
      n = _se_two_island_tap_net(0.00625)
      a, b = n.branchVec[3], n.branchVec[7]
      truth && (a.tap_ratio = a.ratio / (1.0 + 2 * 0.00625))
      # the CGMES ratio formula 1 + (step - neutral) * stepVoltageIncrement / 100
      b.se_tap_changers = stored(truth ? -3 : 0)
      truth && (b.tap_ratio = 1.0 + (-3) * 0.01)
      return n
    end
    tmeas = _tap_truth_meas(_tap_island_net(true); islands = true)
    function _tap_islands_with(parallel::Bool)
      n = _tap_island_net(false)
      setTapEstimation!(n; trafo = 3, mode = :ratio)
      setTapEstimation!(n; trafo = 7, mode = :ratio)
      active = Sparlectra.active_sparlectra_config()
      pf = Sparlectra._copy_powerflow_with(active.powerflow; islands_parallel_min_buses = 1)
      rt = Sparlectra.RuntimeConfig(parallel = Sparlectra.ParallelRuntimeConfig(enabled = parallel))
      cfg = Sparlectra._sparlectra_config_with(active; powerflow = pf, runtime = rt)
      r = Sparlectra.with_sparlectra_config(cfg) do
        with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false, update_taps = true) do
          runse!(n, tmeas)
        end
      end
      return r, (n.branchVec[3].tap_ratio, n.branchVec[7].tap_ratio, n.branchVec[7].se_tap_changers.changers[1].step)
    end
    tap_serial, wb_serial = _tap_islands_with(false)
    @test [t.step_fixed for t in tap_serial.tapEstimates] == [2.0, -3.0]
    @test wb_serial[1] == 1.0 / (1.0 + 2 * 0.00625) && isapprox(wb_serial[2], 0.97; rtol = 1e-14) && wb_serial[3] == -3.0
    for _ = 1:5
      tap_par, wb_par = _tap_islands_with(true)
      @test tap_par.tapEstimates == tap_serial.tapEstimates
      @test tap_par.voltages == tap_serial.voltages
      @test wb_par == wb_serial
    end
    parallel_comparison_report("SE with tap regulators, two islands (5 repeats)")
  end)() end

  return true
end

function test_state_estimation_ia_measurements()::Bool
  # PMU current-phasor angles (IaMeas, 0.10.0). Alpha recovery from
  # a full phasor set, the paired and unpaired activity gates, observability
  # invariance, the exact angle-wrap helper, and the phasor pair helper.
  @testset "State estimation current-angle measurements (IaMeas)" begin (function ()
    net = Net(name = "ia_test", baseMVA = 100.0)
    for b in ("A", "B", "C")
      addBus!(net = net, busName = b, vn_kV = 110.0)
    end
    addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.02, va_deg = 0.0)
    addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 30.0, q = 10.0)
    addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 20.0, q = 6.0)
    addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "B", toBus = "C", r_pu = 0.012, x_pu = 0.09, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "A", toBus = "C", r_pu = 0.011, x_pu = 0.085, b_pu = 0.0, status = 1)
    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    Vref = buildVoltageVector(net)

    # 1) roundtrip and alpha recovery: current phasors share the PMU time
    # base with the voltage angles; a 3 degree shift comes back as alpha
    meas = generateMeasurementsFromPF(net; includeImag = true, includeIa = true, includeVa = true, vaRefOffsetDeg = 3.0, noise = false)
    nIa = count(m -> m.typ == Sparlectra.IaMeas, meas)
    @test nIa == 2 * length(net.branchVec)
    res = with_state_estimation_config(max_iter = 25, tol = 1e-9, update_net = false) do
      runse!(net, meas)
    end
    @test res.converged
    @test res.vaRefOffsetDeg !== nothing && isapprox(res.vaRefOffsetDeg, 3.0; atol = 1e-6)
    @test res.objectiveJ < 1e-12
    for i in eachindex(Vref)
      @test abs(rad2deg(angle(Vref[i]) - angle(res.voltages[i]))) < 1e-6
    end
    # generated value equals the prediction at the truth (shared helper)
    Sb = Sparlectra.calc_injections(createYBUS(net = net), Vref) .* net.baseMVA
    ia1 = first(m for m in meas if m.typ == Sparlectra.IaMeas)
    @test abs(Sparlectra._measurement_prediction(ia1, net, Vref, Sb, deg2rad(3.0)) - ia1.value) < 1e-9

    # 2) IaMeas ALONE also activates the offset state (with the warning)
    measIaOnly = Test.@test_logs (:warn, r"includeIa without includeImag") match_mode = :any generateMeasurementsFromPF(net; includeImag = false, includeIa = true, includeVa = false, vaRefOffsetDeg = 2.0, noise = false)
    resIa = with_state_estimation_config(max_iter = 25, tol = 1e-9, update_net = false) do
      runse!(net, [m for m in meas if m.typ != Sparlectra.IaMeas && m.typ != Sparlectra.VaMeas] ∪ [m for m in measIaOnly if m.typ == Sparlectra.IaMeas])
    end
    @test resIa.converged
    @test resIa.vaRefOffsetDeg !== nothing && isapprox(resIa.vaRefOffsetDeg, 2.0; atol = 1e-5)

    # 3) paired gate: a weak magnitude drops its angle row with it, dof
    # shrinks by both rows
    weak = copy(meas)
    addImagMeasurement!(weak; net = net, value = 1.0, sigma = 10.0, branchNr = 2, direction = :from, id = "Imag_weak")
    addIaMeasurement!(weak; net = net, value = 10.0, sigma = 0.05, branchNr = 2, direction = :from, id = "Ia_weak")
    resW = Test.@test_logs (:info, r"Ia_weak excluded") match_mode = :any with_state_estimation_config(() -> runse!(net, weak); max_iter = 25, tol = 1e-9, update_net = false)
    @test resW.converged
    @test resW.dof == res.dof   # both extra rows gated away again
    # both rows stand in the unused list with their reason, every other
    # active row has exactly one residual
    # (the base set already gates the weak current of branch 2)
    @test Set((weak[u.index].id, u.reason) for u in resW.unusedMeasurements) == union(Set((meas[u.index].id, u.reason) for u in res.unusedMeasurements), Set([("Imag_weak", :current_below_3_sigma), ("Ia_weak", :current_angle_with_gated_magnitude)]))
    @test sort(resW.residualIndex) == setdiff(findall(m -> m.active, weak), [u.index for u in resW.unusedMeasurements])

    # 4) observability invariance: identical verdict with and without Ia
    noIa = [m for m in meas if m.typ != Sparlectra.IaMeas]
    obsWith = evaluate_global_observability(net, meas)
    obsWithout = evaluate_global_observability(net, noIa)
    @test obsWith.numerical_rank == obsWithout.numerical_rank
    @test obsWith.n_measurements == obsWithout.n_measurements
    @test obsWith.quality == obsWithout.quality

    # 5) exact angle wrap: out-of-range residuals fold once, in-range stay
    # bitwise untouched (also for tiny values), non-angle rows never touched
    rw = [359.0, -359.0, 1e-12, 250.0]
    mw = Measurement[
      Measurement(typ = Sparlectra.IaMeas, value = 0.0, sigma = 1.0, branchIdx = 1, direction = :from),
      Measurement(typ = Sparlectra.VaMeas, value = 0.0, sigma = 1.0, busIdx = 1),
      Measurement(typ = Sparlectra.VaMeas, value = 0.0, sigma = 1.0, busIdx = 2),
      Measurement(typ = Sparlectra.PflowMeas, value = 0.0, sigma = 1.0, branchIdx = 1, direction = :from),
    ]
    Sparlectra._wrap_angle_residuals!(rw, mw)
    @test rw == [-1.0, 1.0, 1e-12, 250.0]

    # 6) phasor pair helper: PMU-prefixed ids, both rows appended
    n0 = length(net.measurements)
    mi, ma = addCurrentPhasorMeasurement!(net; i_A = 120.0, ia_deg = -15.0, branchNr = 1, direction = :from)
    @test length(net.measurements) == n0 + 2
    @test mi.typ == Sparlectra.ImagMeas && ma.typ == Sparlectra.IaMeas
    @test startswith(mi.id, "PMU_Imag_") && startswith(ma.id, "PMU_Ia_")
    empty!(net.measurements)

    # 7) gating notes surface in the diagnostics report and printout
    rep = with_state_estimation_config(max_iter = 25, tol = 1e-8) do
      validate_measurements(net, weak)
    end
    @test any(gn -> gn.reason == :ia_below_current_floor && gn.id == "Ia_weak", rep.gating_notes)
    io = IOBuffer()
    print_se_diagnostics(io, rep; topN = 3)
    @test occursin("Gated measurements", String(take!(io)))
  end)() end

  return true
end

function _tap_gate_net(; taps::Union{Nothing,PowerTransformerTaps} = nothing, phase_taps::Union{Nothing,PhaseTapChangerModel} = nothing, model::Symbol = :ideal)::Net
  # two voltage levels, meshed through two parallel transformer paths (the
  # closed loop that makes a tap observable), lines on both levels
  net = Net(name = "tap_gate", baseMVA = 100.0)
  for (b, vn) in (("H1", 110.0), ("H2", 110.0), ("L1", 20.0), ("L2", 20.0))
    addBus!(net = net, busName = b, vn_kV = vn)
  end
  addProsumer!(net = net, busName = "H1", type = "EXTERNALNETWORKINJECTION", referencePri = "H1", vm_pu = 1.02, va_deg = 0.0)
  addProsumer!(net = net, busName = "L1", type = "ENERGYCONSUMER", p = 25.0, q = 8.0)
  addProsumer!(net = net, busName = "L2", type = "ENERGYCONSUMER", p = 15.0, q = 5.0)
  addPIModelACLine!(net = net, fromBus = "H1", toBus = "H2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "L1", toBus = "L2", r_pu = 0.02, x_pu = 0.1, b_pu = 0.0, status = 1)
  # `taps`, `phase_taps`: typed models on the first transformer, which then
  # takes its changers from the models (`model` = model.tap_changer_model)
  addPIModelTrafo!(net = net, fromBus = "H1", toBus = "L1", r_pu = 0.002, x_pu = 0.06, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1, taps = taps, phase_taps = phase_taps, tap_changer_model = model)
  addPIModelTrafo!(net = net, fromBus = "H2", toBus = "L2", r_pu = 0.002, x_pu = 0.06, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
  net.branchVec[3].has_ratio_tap = true
  net.branchVec[3].ratio_tap_declared = true
  taps === nothing && (net.branchVec[3].tap_step = 0.00625)
  return net
end

# the gate net with a declared nameplate changer pair on branch 3: the
# fraction ratio changer of 0.625 % (-14..17, the constructor band) at step
# `nr` and a Delta-u changer of 1 % along `psi` (-10..10) at step `np`
function _tap_gate_pair_net(nr::Real, np::Real; psi::Float64 = 90.0)::Net
  net = _tap_gate_net()
  applyTapNameplate!(net.branchVec[3]; tap_step = 0.00625, tap_min_step = -14.0, tap_max_step = 17.0, tap_current_step = Float64(nr), phase_du_step = 0.01, phase_min_step = -10.0, phase_max_step = 10.0, phase_current_step = Float64(np), psi_deg = psi)
  return net
end

# exact measurements of `net` after a power flow (both flow ends, currents,
# optionally Va and Ia; `islands` solves a net of several islands)
function _tap_truth_meas(net::Net; includeVa::Bool = false, includeIa::Bool = false, noise::Bool = false, rng = Random.MersenneTwister(11), islands::Bool = false)
  ite, erg = runpf!(net, 40, 1e-12, 0; method = :rectangular, islands_enabled = islands)
  @test erg == 0
  return generateMeasurementsFromPF(net; includeImag = true, includeVa = includeVa, includeIa = includeIa, noise = noise, rng = rng)
end

# The changer cases of the tap estimation tests, each on
# branch 3 of the meshed gate net: `build(net, n, zstep)` puts the branch at
# step n (relative to neutral) through the importer's own path (nameplate
# rows through applyTapNameplate!, typed models through
# resolve_branch_taps!), with the impedance of step n (`zstep`) or of the
# start step 0. The CGMES-like stored sets on an in-memory store of the
# importer are cases of the SparlectraAdapters suite. `imp` says whether
# the case has per-step impedance data, so auto and off differ.
function _tap_changer_cases()
  S = Sparlectra
  typed_asym() = PhaseTapChangerModel(kind = :asymmetrical, step = 0, lowStep = -10, highStep = 10, neutralStep = 0, voltage_step_increment = 0.01, winding_connection_angle_deg = 60.0, convention = :reciprocal_from_side)
  cases = [
    (name = "a nameplate fraction grid", mode = :ratio, n = 3, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> applyTapNameplate!(net.branchVec[3]; tap_step = 0.0125, tap_min_step = -8.0, tap_max_step = 8.0, tap_current_step = Float64(n))),
    (name = "b nameplate Delta-u psi 60", mode = :pst, n = 4, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> applyTapNameplate!(net.branchVec[3]; phase_du_step = 0.01, phase_min_step = -10.0, phase_max_step = 10.0, phase_current_step = Float64(n), psi_deg = 60.0)),
    (name = "c nameplate Delta-u psi 90", mode = :pst, n = -3, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> applyTapNameplate!(net.branchVec[3]; phase_du_step = 0.01, phase_min_step = -10.0, phase_max_step = 10.0, phase_current_step = Float64(n), psi_deg = 90.0)),
    (name = "f nameplate degree form", mode = :pst, n = -5, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> applyTapNameplate!(net.branchVec[3]; phase_step_deg = 1.5, phase_min_step = -8.0, phase_max_step = 8.0, phase_current_step = Float64(n), psi_deg = 30.0)),
    # typed asymmetrical model under model.tap_changer_model = impedance_correction:
    # the power flow scales r and x with |1 + f e^(j psi)|^2 at every step
    (name = "b typed asymmetrical, impedance correction", mode = :pst, n = 7, imp = true, net = () -> _tap_gate_net(phase_taps = typed_asym(), model = :impedance_correction), build = function (net, n, z)
      br = net.branchVec[3]
      r0, x0 = br.r_pu, br.x_pu
      br.tap_winding.phase_taps.step = n
      Sparlectra.resolve_branch_taps!(br, br.tap_winding; tap_changer_model = :impedance_correction)
      z || (br.r_pu = r0; br.x_pu = x0)
      return br
    end),
  ]
  return cases
end

function test_state_estimation_tap_rounds()::Bool
  # The sequential tap fixation in rounds (1.3.4): every round fixes half of
  # the free step columns, closest to their step first, then one solve.
  # sp_case188, all 13 ratio regulators released, the truth 0.45 steps off
  # the grid and noise-free measurements with tight sigmas: the continuous
  # estimate meets the truth (J about 0), rounding every step at once raises
  # J far above the 95 % quantile of chi2(13), so the sequential fixation
  # runs. Rounds 13 -> 7 -> 4 -> 2 -> 1 -> 0 free columns: 5 rounds, the
  # bound ceil(log2(K)) + 1 = 5 (13 solves when fixing one column per solve).
  @testset "State estimation tap fixation in rounds" begin (function ()
    S = Sparlectra
    c188 = joinpath(dirname(@__DIR__), "data", "scf", "sp_case188.scf.json")
    cfg = S.resolve_config(S.DEFAULT_SPARLECTRA_CONFIG_PATH, c188).config
    mg = redirect_stdout(() -> S.import_case(c188, cfg; run_kind = :state_estimation), devnull)
    empty!(mg.net.measurements)
    regs = [k for (k, br) in enumerate(mg.net.branchVec) if br.has_ratio_tap]
    ic = mg.config.state_estimation.tap_estimation.impedance_correction
    tn = deepcopy(mg.net)
    for k in regs
      br = tn.branchVec[k]
      set = S.effective_tap_changers(br)
      s0 = S.tap_s_from_branch(set, br)
      S._tap_apply_position!(br, set, s0 .+ 0.45; s_from = s0, impedance = ic)
    end
    _, erg = redirect_stdout(() -> runpf!(tn; config = S._copy_powerflow_with(mg.config.powerflow; tol = 1e-10, max_iter = 40)), devnull)
    @test erg == 0
    meas = generateMeasurementsFromPF(tn; noise = false, stddev = measurementStdDevs(vm = 0.001, pinj = 0.1, qinj = 0.1, pflow = 0.1, qflow = 0.1), relativeSigma = false)
    net = deepcopy(mg.net)
    for k in regs
      setTapEstimation!(net; trafo = k, mode = S._tap_release_mode(net.branchVec[k]))
    end
    te = S.TapEstimationConfig(impedance_correction = ic, include_machine_transformers = true)
    res = Logging.with_logger(Test.TestLogger()) do
      S.with_sparlectra_config(mg.config) do
        with_state_estimation_config(() -> runse!(net, meas); max_iter = 50, tol = 1e-6, update_net = false, tap_estimation = te)
      end
    end
    tf = res.tapFixation
    K = tf.k_removed
    @test res.converged && K == length(regs) == 13
    @test tf.j_before < 1e-9 && tf.j_rise_exceeds_quantile
    # one solve per round: 5 rounds for 13 columns, at most ceil(log2(K)) + 1
    @test tf.sequential_rounds == 5 <= ceil(Int, log2(K)) + 1
    @test occursin("sequential fixation in 5 round(s)", tf.delta_j_notice)
    # rule of the take-over: the sequential result only with a smaller J
    # than the simultaneous one, else the simultaneous state stays
    @test tf.sequential ? tf.j_after < tf.j_simultaneous : isapprox(tf.j_after, tf.j_simultaneous; rtol = 1e-9)
    @test count(t -> t.role === :ratio && t.fixed, res.tapEstimates) == 13
  end)() end
  return true
end

function test_state_estimation_ia_gate_cycle()::Bool
  # Stall of the WLS iteration. sp_case118 with PMU current
  # angles (sigma 0.05 degree) and a closed-form pseudo noise (no RNG
  # stream, so the set is the same on every Julia version): the predicted
  # current at the to end of branch 53 sits at its Ia gate threshold, the
  # row enters and leaves the gate on alternate iterations and the solve
  # cycled with period 2 until max_iter (1.3.4: not converged after 50
  # iterations). The gate cycle guard (hysteresis 1.2 x threshold, gate set
  # kept from iteration 8) breaks the cycle and the solve converges. With the
  # guard off (ia_gate_freeze_iteration = 0) the same set is the
  # detection case: the stall test ends the solve with :stalled well before
  # max_iter (the finer finite-difference step does not help here).
  @testset "State estimation Ia gate cycle and stall stop" begin (function ()
    S = Sparlectra
    f = joinpath(dirname(@__DIR__), "data", "scf", "sp_case118.scf.json")
    cfg = S.resolve_config(S.DEFAULT_SPARLECTRA_CONFIG_PATH, f).config
    mg = redirect_stdout(() -> S.import_case(f, cfg; run_kind = :state_estimation), devnull)
    net = mg.net
    empty!(net.measurements)
    _, erg = redirect_stdout(() -> runpf!(net; config = S._copy_powerflow_with(mg.config.powerflow; tol = 1e-10, max_iter = 40)), devnull)
    @test erg == 0
    base = generateMeasurementsFromPF(net; noise = false, includeImag = true, includeIa = true, includeVa = true)
    u(k) = (x = sin(12.9898 * k + 78.233 * 3) * 43758.5453; 3.4 * (x - floor(x)) - 1.7)
    ms = map(enumerate(base)) do (k, m)
      s = m.typ == S.IaMeas ? 0.05 : m.sigma
      Measurement(typ = m.typ, value = m.value + s * u(k), sigma = s, active = true, busIdx = m.busIdx, branchIdx = m.branchIdx, direction = m.direction, id = m.id)
    end
    solve(freeze) = Logging.with_logger(Test.TestLogger(min_level = Logging.Debug)) do
      res = with_state_estimation_config(() -> runse!(deepcopy(net), ms); max_iter = 50, update_net = false, ia_gate_freeze_iteration = freeze, tap_estimation = S.TapEstimationConfig(enabled = false))
      res, Logging.current_logger().logs
    end
    res, _ = solve(8)
    @test res.converged && res.stopReason === :converged
    @test res.iterations < 12
    resOff, logsOff = solve(0)
    @test !resOff.converged && resOff.stopReason === :stalled
    @test resOff.iterations < 30
    @test any(l -> l.level == Logging.Warn && occursin(":stalled", string(l.message)), logsOff)
  end)() end
  return true
end

function test_state_estimation_tap_tests_own_step()::Bool
  # The tap determinability tests run on their own finite-difference step,
  # not on jac_eps. sp_case14 with its case measurements and the staged
  # start of the service (one solve with the taps frozen, then released
  # from that state): at jac_eps 1e-8 the rounding error of the central
  # difference (about eps(Float64) / 1e-8) lay above the rank tolerance, the
  # phase regulator Moorau_110_20/phase passed the rank test, was estimated
  # with steps capped at the step limit and ended at step -216, outside its
  # band of -24 to 24; tol 1e-8 was never reached. With the fixed step the
  # same regulators are frozen at jac_eps 1e-6 and 1e-8, and both converge
  # to the same J.
  @testset "Tap tests on their own finite-difference step" begin (function ()
    S = Sparlectra
    f = joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")
    cfg = S.resolve_config(S.DEFAULT_SPARLECTRA_CONFIG_PATH, f).config
    mg = redirect_stdout(() -> S.import_case(f, cfg; run_kind = :state_estimation), devnull)
    ms = Measurement[m for m in mg.net.measurements]
    released = [(k, S._tap_release_mode(br)) for (k, br) in enumerate(mg.net.branchVec) if br.has_ratio_tap]
    @test !isempty(released)
    function staged(je)
      net = deepcopy(mg.net)
      Logging.with_logger(Logging.NullLogger()) do
        S.with_sparlectra_config(mg.config) do
          for (k, _) in released
            setTapEstimation!(net; trafo = k, enabled = false)
          end
          pre = with_state_estimation_config(() -> runse!(net, ms); tol = je, jac_eps = je, max_iter = 50, update_net = true)
          for (k, mode) in released
            setTapEstimation!(net; trafo = k, mode = mode)
          end
          res = with_state_estimation_config(() -> runse!(net, ms); tol = je, jac_eps = je, max_iter = 50, update_net = false, flatstart = false, tap_estimation = S.TapEstimationConfig(fallback = false))
          pre, res
        end
      end
    end
    pre6, r6 = staged(1e-6)
    pre8, r8 = staged(1e-8)
    @test pre6.converged && pre8.converged
    @test r6.converged && r8.converged
    frozen(r) = sort([(t.branch, t.changer, t.status, t.reason) for t in r.tapEstimates])
    @test frozen(r6) == frozen(r8)
    @test isapprox(r6.objectiveJ, r8.objectiveJ; rtol = 1e-6)
  end)() end
  return true
end

function test_state_estimation_tap_islands()::Bool
  # Island aggregation of tap estimates. Two
  # disconnected copies of the meshed tap topology, one released trafo per
  # island with different true deviations; the merged result carries one
  # row per island with the island id, the fixation sums add, and the
  # islands stay numerically isolated from each other.
  @testset "State estimation tap estimation across islands" begin (function ()
    step = 0.00625

    _two_island_tap_net() = _se_two_island_tap_net(step)

    # branch layout per island block: 1/2 lines, 3/4 trafos (a), 5/6 lines,
    # 7/8 trafos (b). Truth: +2 steps on trafo 3 (island a), -1 on trafo 7.
    tnet = _two_island_tap_net()
    for (k, n) in ((3, 2.0), (7, -1.0))
      br = tnet.branchVec[k]
      # the fraction grid of the constructor: ratio / (1 + n step)
      br.tap_ratio = br.ratio / (1.0 + n * step)
    end
    ite, erg = runpf!(tnet, 40, 1e-12, 0; islands_enabled = true)
    @test erg == 0
    meas = generateMeasurementsFromPF(tnet; includeImag = true, noise = false)

    net = _two_island_tap_net()
    setTapEstimation!(net; trafo = 3, mode = :ratio)
    setTapEstimation!(net; trafo = 7, mode = :ratio)
    res = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false) do
      runse!(net, meas)
    end
    @test res.converged
    @test res.islands !== nothing && length(res.islands) == 2
    @test res.tapEstimates !== nothing && length(res.tapEstimates) == 2
    rowA = only(t for t in res.tapEstimates if t.branch == 3)
    rowB = only(t for t in res.tapEstimates if t.branch == 7)
    @test rowA.island != rowB.island
    @test rowA.step_fixed == 2
    @test rowB.step_fixed == -1
    @test rowA.fixed && rowB.fixed
    # every row field travels through the island merge (the field list
    # there used to drop the model steps)
    @test rowA.step_model == 0 && rowA.deviation_steps == 2 && rowA.notice == ""
    @test res.tapFixation.iterations_estimation >= res.tapFixation.iterations_fixation >= 1
    tf = res.tapFixation
    @test tf.fixed
    @test tf.dof_after == tf.dof_before + 2   # one freed state per island
    @test tf.j_after < 1e-10

    # since 0.60.0, with update_net and update_taps the island path mirrors
    # the fixed steps onto the parent net and recomputes the parent flows
    # and losses with them. The parent first carries the flows of a power
    # flow on the model taps; after the run its flows equal the truth.
    netW = _two_island_tap_net()
    ite, erg = runpf!(netW, 40, 1e-12, 0; islands_enabled = true)
    @test erg == 0
    calcNetLosses!(netW)
    setTapEstimation!(netW; trafo = 3, mode = :ratio)
    setTapEstimation!(netW; trafo = 7, mode = :ratio)
    resW = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = true, update_taps = true) do
      runse!(netW, meas)
    end
    @test resW.converged && resW.islands !== nothing && length(resW.islands) == 2
    @test _se_flow_deviation(netW, tnet) < 1e-6

    # numerical isolation: releasing ONLY island a's trafo must reproduce
    # island a's voltages bitwise (island b's model discrepancy stays in b)
    netA = _two_island_tap_net()
    setTapEstimation!(netA; trafo = 3, mode = :ratio)
    resA = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false) do
      runse!(netA, meas)
    end
    @test resA.converged
    @test length(resA.tapEstimates) == 1
    @test resA.tapEstimates[1].step_fixed == 2
    @test res.voltages[1:4] == resA.voltages[1:4]

    # switched off on two islands: rows in both islands say disabled, and
    # the merged result has no tapFixation (no island carried a tap state)
    netOff = _two_island_tap_net()
    setTapEstimation!(netOff; trafo = 3, mode = :ratio)
    setTapEstimation!(netOff; trafo = 7, mode = :ratio)
    resOff = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, tap_estimation = TapEstimationConfig(enabled = false)) do
      runse!(netOff, meas)
    end
    @test resOff.converged && resOff.tapFixation === nothing
    @test sort([t.branch for t in resOff.tapEstimates]) == [3, 7] && all(t -> t.status === :not_estimated && t.reason === :disabled, resOff.tapEstimates)

    # an island WITHOUT tap states that does not converge is no failure of
    # the tap estimation: only trafo 3 (island a) released, island b keeps
    # its -1 step model error and needs 6 iterations, island a estimates
    # and fixes in 3. At max_iter 3 the run does not converge, but the
    # merged failure is :none and no fallback runs; the estimate of island a
    # stays
    netF = _two_island_tap_net()
    setTapEstimation!(netF; trafo = 3, mode = :ratio)
    resF = with_state_estimation_config(max_iter = 3, tol = 1e-10, update_net = false) do
      runse!(netF, meas)
    end
    @test !resF.converged && [i.converged for i in resF.islands] == [true, false]
    @test resF.tapFixation.failure.reason === :none && !resF.tapFixation.fallback_used
    rowF = only(resF.tapEstimates)
    @test rowF.status === :estimated && rowF.fixed && rowF.step_fixed == 2

    # the whole-net fallback runs on the model of run 1: trafo 7 off by -20
    # steps, both trafos released, update_taps, max_iter 4. Island a
    # converges and writes step 2 of trafo 3 into the parent, island b does
    # not converge, so the net falls back. Run 2 must see trafo 3 on its
    # transferred step and equal the run with the switch off. With the
    # restore of the parent taps commented out, trafo 3 kept ratio 0.98765,
    # its row showed step_model 2 and J was 20567 instead of 20859.
    tnet20 = _two_island_tap_net()
    for (k, n) in ((3, 2.0), (7, -20.0))
      br = tnet20.branchVec[k]
      br.tap_ratio = br.ratio / (1.0 + n * step)
    end
    ite, erg = runpf!(tnet20, 40, 1e-12, 0; islands_enabled = true)
    @test erg == 0
    meas20 = generateMeasurementsFromPF(tnet20; includeImag = true, noise = false)
    function _run20(te)
      n = _two_island_tap_net()
      setTapEstimation!(n; trafo = 3, mode = :ratio)
      setTapEstimation!(n; trafo = 7, mode = :ratio)
      r = with_state_estimation_config(max_iter = 4, tol = 1e-10, update_net = true, update_taps = true, tap_estimation = te) do
        runse!(n, meas20)
      end
      return n, r
    end
    # the two fallback lines are warnings here (run 2 does not converge at
    # max_iter 4 either); captured, and both must be there
    fbLog = Test.TestLogger(min_level = Logging.Warn)
    netFb, resFb = Logging.with_logger(() -> _run20(TapEstimationConfig()), fbLog)
    fbLines = [r.message for r in fbLog.logs]
    @test fbLines == ["tap estimation: run 1 not converged (estimation_not_converged, 4 iterations), falling back", "run 2 without tap estimation: not converged (not_converged, 4 iterations)"]
    netOff20, resOff20 = run_with_expected_warnings(() -> _run20(TapEstimationConfig(enabled = false)), String[])
    @test resFb.tapFixation.fallback_used
    @test netFb.branchVec[3].tap_ratio == netOff20.branchVec[3].tap_ratio == 1.0
    @test all(t -> t.reason === :fallback_not_converged && t.step_model == 0, resFb.tapEstimates)
    @test resFb.voltages == resOff20.voltages && resFb.objectiveJ == resOff20.objectiveJ
  end)() end

  return true
end

function test_state_estimation_tap_completion()::Bool
  # Tap-estimation completion tests: tap write-back protection, PMU synergy on the
  # released tap, bad data next to a released trafo, the machine-trafo
  # back-calculation, and the se_view release listing.
  @testset "State estimation tap completion" begin (function ()
    step = 0.00625

    function _truth_net(r1)
      tnet = _tap_gate_net()
      br = tnet.branchVec[3]
      # the fraction grid of the constructor: ratio / (1 + n step)
      br.tap_ratio = br.ratio / (1.0 + r1)
      ite, erg = runpf!(tnet, 40, 1e-12, 0; method = :rectangular)
      @test erg == 0
      return tnet
    end
    function _truth_meas(r1; noise = false, rng = Random.MersenneTwister(1), grossQ = 0.0, includeIa = false)
      tnet = _truth_net(r1)
      meas = generateMeasurementsFromPF(tnet; includeImag = true, includeIa = includeIa, noise = noise, rng = rng)
      if grossQ != 0.0
        gi = findfirst(m -> m.typ == Sparlectra.QflowMeas && m.branchIdx == 3, meas)
        m0 = meas[gi]
        meas[gi] = Measurement(typ = m0.typ, value = m0.value + grossQ * m0.sigma, sigma = m0.sigma, active = m0.active, busIdx = m0.busIdx, branchIdx = m0.branchIdx, direction = m0.direction, id = m0.id, linkIdx = m0.linkIdx, origin = m0.origin)
      end
      return meas
    end

    # 1) write-back protection: without updateTaps the model stays bitwise
    # untouched; with it the FIXED cascade position lands in the branch and
    # a follow-up run without any release explains the same measurements
    meas = _truth_meas(2 * step)
    net = _tap_gate_net()
    setTapEstimation!(net; trafo = 3, mode = :ratio)
    ratio0 = net.branchVec[3].tap_ratio
    res = with_state_estimation_config(max_iter = 40, tol = 1e-10) do
      runse!(net, meas)
    end
    @test res.converged && res.tapEstimates[1].step_fixed == 2
    @test net.branchVec[3].tap_ratio === ratio0            # bitwise protection
    res = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_taps = true) do
      runse!(net, meas)
    end
    @test res.converged
    expect = net.branchVec[3].ratio / (1.0 + 2 * step)
    @test isapprox(net.branchVec[3].tap_ratio, expect; atol = 1e-14)
    # since 0.60.0 the flows and losses on the net use the written-back tap,
    # so they equal the truth power flow (before, calcNetLosses! ran with
    # the old tap and the voltages of the fixed-tap solve)
    @test _se_flow_deviation(net, _truth_net(2 * step)) < 1e-6
    net.branchVec[3].tap_est_mode = :none                  # no release: the written-back model
    res2 = with_state_estimation_config(() -> runse!(net, meas); max_iter = 40, tol = 1e-10)     # explains the set by itself
    @test res2.converged
    @test res2.objectiveJ < 1e-10

    # 2) PMU synergy: on a TWO-REGULATOR release (declared nameplate pair:
    # fraction ratio changer and Delta-u changer at psi 90) the phase
    # regulator lives in the angle information; an accurate current PHASOR
    # pair on the released trafo shrinks its estimate spread over noisy
    # realizations (a magnitude-only set leaves the angle soft). Until
    # 0.60.0 the truth sat on the degree grid of an undeclared branch,
    # which a :both release now refuses.
    function _truth_both()
      tn = _tap_gate_pair_net(2, -1)
      ite2, erg2 = runpf!(tn, 40, 1e-12, 0; method = :rectangular)
      @test erg2 == 0
      return tn
    end
    tnB = _truth_both()
    VB = buildVoltageVector(tnB)
    IendB = Sparlectra._end_current_A(tnB, tnB.branchVec[3], :from, VB)
    function _estimates(withPMU::Bool)
      out = Float64[]
      for seed = 1:6
        m = generateMeasurementsFromPF(_truth_both(); includeImag = true, noise = true, rng = Random.MersenneTwister(seed))
        n = _tap_gate_pair_net(0, 0)
        withPMU && addCurrentPhasorMeasurement!(n; i_A = abs(IendB), ia_deg = rad2deg(angle(IendB)), branchNr = 3, direction = :from, sigmaI = 0.5, sigmaIa = 0.02)
        setTapEstimation!(n; trafo = 3, mode = :both, alpha_deg = 90.0)
        append!(n.measurements, m)
        r = with_state_estimation_config(max_iter = 40, tol = 1e-10) do
          runse!(n)
        end
        @test r.converged
        push!(out, only(t for t in r.tapEstimates if t.role === :phase).s_est)
      end
      return out
    end
    base = _estimates(false)
    pmu = _estimates(true)
    spread(v) = maximum(abs.(v .- (-1.0)))
    @test spread(pmu) < spread(base)

    # 3) bad data NEXT TO the released trafo: the diagnostics (running on
    # the tap-unified net) name exactly the corrupted row, and the tap
    # estimate stays within half a step of the truth
    meas = _truth_meas(2 * step; noise = true, rng = Random.MersenneTwister(3), grossQ = 12.0)
    net = _tap_gate_net()
    setTapEstimation!(net; trafo = 3, mode = :ratio)
    append!(net.measurements, meas)
    diag = with_state_estimation_config(max_eliminations = 2, max_iter = 40, tol = 1e-10) do
      runse_diagnostics(net)
    end
    @test !isempty(diag.eliminations)
    @test occursin("Qflow", diag.eliminations[1].id)
    res = with_state_estimation_config(max_iter = 40, tol = 1e-10, robust = true) do
      runse!(net)
    end
    @test res.converged
    @test abs(res.tapEstimates[1].s_est - 2.0) < 0.5

    # 4) machine-trafo back-calculation: mutually exclusive with a release,
    # needs a registered SE, and recovers the GSU position from the AVR
    # setpoint plus the dispatch against the estimated network voltage
    gnet = _tap_gate_net()
    addBus!(net = gnet, busName = "G1", vn_kV = 10.0)
    addProsumer!(net = gnet, busName = "G1", type = "SYNCHRONOUSMACHINE", p = 20.0, q = 5.0, vm_pu = 1.02)
    addPIModelTrafo!(net = gnet, fromBus = "H2", toBus = "G1", r_pu = 0.001, x_pu = 0.09, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
    gnet.branchVec[5].has_ratio_tap = true
    gnet.branchVec[5].ratio_tap_declared = true
    # the second gate transformer is released below as well: declared too
    gnet.branchVec[4].ratio_tap_declared = true
    gnet.branchVec[5].tap_step = step
    # TRUE machine tap: 2 steps on the fraction grid; the machine holds
    # 1.02 pu at G1
    brg = gnet.branchVec[5]
    brg.tap_ratio = brg.ratio / (1.0 + 2 * step)
    ite, erg = runpf!(gnet, 40, 1e-12, 0; method = :rectangular)
    @test erg == 0
    gmeas = generateMeasurementsFromPF(gnet; includeImag = true, noise = false)
    append!(gnet.measurements, gmeas)
    # the back-calculation never reads the model tap: it scans the tap
    # fraction against the estimated NETWORK voltage plus AVR setpoint,
    # dispatch P, and the MEASURED machine Q (under AVR control Q is not
    # the schedule; the SCADA reading of the truth stands in for it here)
    vg = gnet.nodeVec[5]._vm_pu   # the AVR held terminal voltage of the truth
    Vtrue = buildVoltageVector(gnet)
    yg = Sparlectra.calcAdmittance(brg, brg.comp.cVN, gnet.baseMVA)
    q_scada = imag(Vtrue[5] * conj(yg[3] * Vtrue[2] + yg[4] * Vtrue[5]) * gnet.baseMVA)
    # mutual exclusion and the no-SE precondition give clear errors
    setTapEstimation!(gnet; trafo = 5, mode = :ratio)
    @test_throws ErrorException calcMachineTrafoTapFromSE(gnet; trafo = 5)
    setTapEstimation!(gnet; trafo = 5, enabled = false)
    @test_throws ErrorException calcMachineTrafoTapFromSE(gnet; trafo = 5)
    rse = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = true) do
      runse!(gnet)
    end
    @test rse.converged
    bt = calcMachineTrafoTapFromSE(gnet; trafo = 5, v_machine_pu = vg, q_mvar = q_scada)
    @test bt.fixed_step == 2
    @test abs(bt.electrical_step - 2.0) < 0.25 && bt.s_est == bt.electrical_step
    @test bt.machine_bus == 5
    @test bt.q_residual_mvar < 0.1

    # 4b) the configuration keeps transformers out of every release, an
    # explicit one included (state_estimation.tap_estimation.exclude and
    # include_machine_transformers). The machine transformer is not estimated
    # by default: a converged run with update_net calculates its step with
    # the method above (truth 2 steps, status :calculated); without
    # update_net nothing is calculated; include_machine_transformers = true
    # estimates it. An excluded transformer keeps its start step and is not
    # calculated, matched by name or by CGMES mRID; an entry that names no
    # transformer warns and has no effect.
    for k in (3, 4, 5)
      setTapEstimation!(gnet; trafo = k, mode = :ratio)
    end
    gnet.cgmes_ids[Sparlectra.cgmesKeyPowerTransformer("H2", "L2", Sparlectra.cgmesNextParallelIndex!(Dict{Tuple{String,String},Int}(), "H2", "L2"))] = "_T4"
    @test Sparlectra._transformer_mrids(gnet)[4] == "_T4"
    runx(te; update_net = true) = with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = update_net, tap_estimation = te) do
      runse!(deepcopy(gnet))
    end
    row(r, k) = only(t for t in r.tapEstimates if t.branch == k)
    rdef = runx(TapEstimationConfig())
    @test rdef.converged
    @test (row(rdef, 5).status, row(rdef, 5).reason) == (:calculated, :machine_transformer)
    @test row(rdef, 5).step_fixed == 2.0 && abs(row(rdef, 5).s_est - 2.0) < 0.25 && !row(rdef, 5).fixed
    @test all(k -> row(rdef, k).status === :estimated, (3, 4))
    # the end-step stamp of the SE service bad-data rounds
    # (`_tap_stamp_end_steps!`) leaves the calculated machine transformer at
    # the step the run solved with: model at step 0, truth at 2, branches 3
    # and 4 estimated and fixed. Before the fix the stamp moved branch 5 to
    # its calculated step 1.
    snet = deepcopy(gnet)
    snet.branchVec[5].tap_ratio = snet.branchVec[5].ratio
    rst = @test_logs (:info, r"tap fixation") match_mode = :any with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = true, tap_estimation = TapEstimationConfig()) do
      runse!(snet)
    end
    @test rst.converged && rst.tapFixation.fixed
    @test row(rst, 5).status === :calculated && row(rst, 5).step_fixed != row(rst, 5).step_model
    r5 = snet.branchVec[5].tap_ratio
    Sparlectra._tap_stamp_end_steps!(snet, rst, TapEstimationConfig().impedance_correction)
    @test snet.branchVec[5].tap_ratio == r5
    rnou = runx(TapEstimationConfig(); update_net = false)
    @test (row(rnou, 5).status, row(rnou, 5).reason) == (:not_estimated, :machine_transformer)
    # the same with a second measured island (B1-B2): the island runs force
    # update_net on their subnets, the calculation follows the caller
    mnet = deepcopy(gnet)
    addBus!(net = mnet, busName = "B1", vn_kV = 110.0)
    addBus!(net = mnet, busName = "B2", vn_kV = 110.0)
    addPIModelACLine!(net = mnet, fromBus = "B1", toBus = "B2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
    addProsumer!(net = mnet, busName = "B1", type = "EXTERNALNETWORKINJECTION", referencePri = "B1", vm_pu = 1.0, va_deg = 0.0)
    addProsumer!(net = mnet, busName = "B2", type = "ENERGYCONSUMER", p = 12.0, q = 4.0)
    ite, erg = runpf!(mnet, 40, 1e-12, 0; islands_enabled = true)
    @test erg == 0
    empty!(mnet.measurements)
    append!(mnet.measurements, generateMeasurementsFromPF(mnet; includeImag = true, noise = false))
    runm(update_net) = with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = update_net, tap_estimation = TapEstimationConfig()) do
      runse!(deepcopy(mnet))
    end
    rmno = runm(false)
    @test rmno.converged && length(rmno.islands) == 2
    @test (row(rmno, 5).status, row(rmno, 5).reason) == (:not_estimated, :machine_transformer)
    rmup = runm(true)
    @test (row(rmup, 5).status, row(rmup, 5).reason) == (:calculated, :machine_transformer) && row(rmup, 5).step_fixed == 2.0
    rinc = runx(TapEstimationConfig(include_machine_transformers = true))
    @test row(rinc, 5).status === :estimated && row(rinc, 5).step_fixed == 2.0
    rnam = runx(TapEstimationConfig(exclude = [getCompName(gnet.branchVec[3].comp)]))
    @test (row(rnam, 3).status, row(rnam, 3).reason) == (:not_estimated, :excluded)
    @test row(rnam, 3).step_fixed == row(rnam, 3).step_model && row(rnam, 4).status === :estimated
    rmr = @test_logs (:warn, r"exclude names \"nope\", which is no transformer") match_mode = :any runx(TapEstimationConfig(exclude = ["_T4", "nope"]))
    @test (row(rmr, 4).status, row(rmr, 4).reason) == (:not_estimated, :excluded)
    @test row(rmr, 3).status === :estimated && row(rmr, 5).status === :calculated
    # a user exclusion wins over the machine rule: no calculation
    rboth = runx(TapEstimationConfig(exclude = [getCompName(gnet.branchVec[5].comp)]))
    @test (row(rboth, 5).status, row(rboth, 5).reason) == (:not_estimated, :excluded)
    for k in (3, 4, 5)
      setTapEstimation!(gnet; trafo = k, enabled = false)
    end
    # the diagnostics decide on the caller's net like runse!: the GSU ends
    # at G1T, a closed link (the coupler) joins G1T to the machine bus G1.
    # The machine rule treats the closed-link cluster {G1, G1T} as one node,
    # so the GSU is a machine transformer on the net and on the
    # link-contracted copy the diagnostics solve on (G1T fused into G1 and
    # renamed). Before, the link counted as another connection of G1T on the
    # net only (runse! estimated, validate_measurements
    # machine_transformer). The mRID keyed on
    # (H2, G1T) is lost on the contracted copy, so the exclusion is still
    # decided on the caller's net (with exclude "_T5" runse! excluded,
    # validate_measurements estimated before that fix). Branch 5 keeps its
    # index on the contracted copy (a link is no branch).
    lnet = _tap_gate_net()
    addBus!(net = lnet, busName = "G1", vn_kV = 10.0)
    addBus!(net = lnet, busName = "G1T", vn_kV = 10.0)
    addLink!(net = lnet, fromBus = "G1", toBus = "G1T", status = 1)
    addProsumer!(net = lnet, busName = "G1", type = "SYNCHRONOUSMACHINE", p = 20.0, q = 5.0, vm_pu = 1.02)
    addPIModelTrafo!(net = lnet, fromBus = "H2", toBus = "G1T", r_pu = 0.001, x_pu = 0.09, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
    brl = lnet.branchVec[5]
    brl.has_ratio_tap = true
    brl.ratio_tap_declared = true
    lnet.branchVec[4].ratio_tap_declared = true
    brl.tap_step = step
    brl.tap_ratio = brl.ratio / (1.0 + 2 * step)
    ite, erg = runpf!(lnet, 40, 1e-12, 0; method = :rectangular)
    @test erg == 0
    append!(lnet.measurements, generateMeasurementsFromPF(lnet; includeImag = true, noise = false))
    for k in (3, 4, 5)
      setTapEstimation!(lnet; trafo = k, mode = :ratio)
    end
    lnet.cgmes_ids[Sparlectra.cgmesKeyPowerTransformer("H2", "G1T", 1)] = "_T5"
    both(te) = with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = false, tap_estimation = te) do
      (runse!(deepcopy(lnet)), validate_measurements(deepcopy(lnet)).result)
    end
    @test Sparlectra._is_machine_transformer(lnet, 5) && Sparlectra._machine_side(lnet, 5) == 6
    rl, dl = both(TapEstimationConfig())
    @test (row(rl, 5).status, row(rl, 5).reason) == (:not_estimated, :machine_transformer)
    @test (row(dl, 5).status, row(dl, 5).reason) == (:not_estimated, :machine_transformer)
    @test all(k -> row(rl, k).status === :estimated && row(dl, k).status === :estimated, (3, 4))
    # with update_net the step is calculated through the coupler: setpoint
    # and dispatch of the generator at G1, the measured injections of G1
    # and G1T summed (truth 2 steps)
    rlu = with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = true, tap_estimation = TapEstimationConfig()) do
      runse!(deepcopy(lnet))
    end
    @test (row(rlu, 5).status, row(rlu, 5).reason) == (:calculated, :machine_transformer) && row(rlu, 5).step_fixed == 2.0
    # only a fully measured cluster gives the machine P and Q (the rule of
    # the SE link contraction): without the Q row at G1 the zero-injection
    # row at G1T alone read as a machine at Q = 0 and gave step 1 (the sum
    # before that rule), the generator schedule then gave step 0 against
    # the truth 2 (without the Q row at G1). Without a measured Q nothing
    # is calculated: the row
    # stays not_estimated with q_not_measured_in_group, the transferred
    # step stays, and one info line names the bus without Q
    runl(n) = with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = true, tap_estimation = TapEstimationConfig()) do
      runse!(n)
    end
    qnet = deepcopy(lnet)
    filter!(m -> !(m.busIdx == 5 && m.typ == Sparlectra.QinjMeas), qnet.measurements)
    rlq = @test_logs (:warn, r"QinjMeas measurement\(s\) on the link cluster at G1 excluded") (:info, r"machine transformer .* not calculated, Q is not measured at G1 of its machine node") match_mode = :any runl(qnet)
    @test (row(rlq, 5).status, row(rlq, 5).reason) == (:not_estimated, :q_not_measured_in_group)
    @test row(rlq, 5).step_fixed == row(rlq, 5).step_model && abs(row(rlq, 5).step_model - 2.0) < 1e-9
    # a machine transformer marked as without a transferred step keeps the
    # step-assumed text in front of both machine notices
    qnet_a = deepcopy(qnet)
    qnet_a.branchVec[5].ratio_step_assumed = true
    rlq_a = @test_logs (:warn, r"QinjMeas measurement\(s\) on the link cluster at G1 excluded") (:info, r"machine transformer .* not calculated") match_mode = :any runl(qnet_a)
    @test row(rlq_a, 5).reason === :q_not_measured_in_group && startswith(row(rlq_a, 5).notice, "step not transferred, middle position assumed; " * Sparlectra._tap_notice_text(:q_not_measured_in_group))
    cnet_a = deepcopy(lnet)
    cnet_a.branchVec[5].ratio_step_assumed = true
    rlc_a = runl(cnet_a)
    @test row(rlc_a, 5).status === :calculated && startswith(row(rlc_a, 5).notice, "step not transferred, middle position assumed; calculated after the estimation")
    # without the P row at G1 the scheduled P is taken (20 MW, the truth
    # here): calculated at step 2 with the note p_from_schedule
    pnet = deepcopy(lnet)
    filter!(m -> !(m.busIdx == 5 && m.typ == Sparlectra.PinjMeas), pnet.measurements)
    rlp = @test_logs (:warn, r"PinjMeas measurement\(s\) on the link cluster at G1 excluded") match_mode = :any runl(pnet)
    @test (row(rlp, 5).status, row(rlp, 5).note, row(rlp, 5).step_fixed) == (:calculated, :p_from_schedule, 2.0)
    # include_machine_transformers: estimated where the measurements see it
    rli, dli = both(TapEstimationConfig(include_machine_transformers = true))
    @test (row(rli, 5).status, row(rli, 5).reason) == (:estimated, :none) && row(rli, 5).step_fixed == 2.0
    @test (row(dli, 5).status, row(dli, 5).reason) == (:estimated, :none) && row(dli, 5).step_fixed == 2.0
    # released, but no voltage row on the machine node {G1, G1T}: the GSU is
    # a bridge, but since the rank test decides the flows at both ends and
    # the Q row at G1 still tell the step apart
    # through the losses: estimated at the truth step on both paths
    vnet5 = deepcopy(lnet)
    filter!(m -> !(m.busIdx in (5, 6) && m.typ == Sparlectra.VmMeas), vnet5.measurements)
    rlv, dlv = with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = false, tap_estimation = TapEstimationConfig(include_machine_transformers = true)) do
      (runse!(deepcopy(vnet5)), validate_measurements(deepcopy(vnet5)).result)
    end
    @test (row(rlv, 5).status, row(rlv, 5).reason, row(rlv, 5).step_fixed) == (:estimated, :none, 2.0)
    @test (row(dlv, 5).status, row(dlv, 5).reason, row(dlv, 5).step_fixed) == (:estimated, :none, 2.0)
    rlx, dlx = both(TapEstimationConfig(exclude = ["_T5"]))
    @test (row(rlx, 5).status, row(rlx, 5).reason) == (:not_estimated, :excluded)
    @test (row(dlx, 5).status, row(dlx, 5).reason) == (:not_estimated, :excluded)

    # 5) se_view lists the release with its mode and one entry per released
    # regulator (declared Delta-u changer at psi 30 next to the ratio changer)
    vnet = _tap_gate_pair_net(0, 0; psi = 30.0)
    setTapEstimation!(vnet; trafo = 3, mode = :both, alpha_deg = 30.0)
    view = se_view(vnet)
    @test length(view.taps) == 1
    @test view.taps[1].branch == 3 && view.taps[1].mode == :both
    @test [g.kind for g in view.taps[1].regulators] == [:ratio, :asymmetrical] && view.taps[1].regulators[2].alpha_deg == 30.0
    io = IOBuffer()
    print_se_view(io, view)
    out = String(take!(io))
    @test occursin("Tap estimation releases: 1", out)
    @test occursin("mode both; ratio (a) du 0.00625 side to; asymmetrical (b) alpha 30.0 du 0.01 side to", out)
  end)() end

  return true
end

# --- Verification ladder of the tap estimation, stages 1 to 4. One case
# is a net with released transformers, the moves of the truth (steps per
# changer, NaN = the changer is not released and stays) and the measurement
# set: Vm, injections, P and Q at both ends, |I| at both ends, and Va at
# every bus where `va` is set. The truth is the model with the released changers moved
# by the given steps (clamped to the band), solved by a power flow; the
# model starts at its own steps.

# the 3-bus net S-F-T of the ladder: feeder line S-F, transformer F-T
# (branch 2) with the stored changer set `chs` at its start steps
function _lad_net3(chs)::Net
  S = Sparlectra
  net = Net(name = "lad3", baseMVA = 100.0)
  addBus!(net = net, busName = "S", vn_kV = 110.0)
  addBus!(net = net, busName = "F", vn_kV = 110.0)
  addBus!(net = net, busName = "T", vn_kV = 20.0)
  addProsumer!(net = net, busName = "S", type = "EXTERNALNETWORKINJECTION", referencePri = "S", vm_pu = 1.02, va_deg = 0.0)
  addProsumer!(net = net, busName = "T", type = "ENERGYCONSUMER", p = 30.0, q = 10.0)
  addPIModelACLine!(net = net, fromBus = "S", toBus = "F", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
  addPIModelTrafo!(net = net, fromBus = "F", toBus = "T", r_pu = 0.002, x_pu = 0.06, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
  set = S.SETapChangerSet(ratio_n = 1.0, changers = S.SETapChanger[chs...], origin = :cgmes)
  br = net.branchVec[2]
  br.se_tap_changers = set
  br.tap_ratio, br.phase_shift_deg = S.tap_set_ratio_shift(set, Float64[c.step - c.neutral for c in set.changers])
  return net
end

# the changers of the 3-bus net, one per kind (a to f; b at alpha 30 and
# 60, c is the asymmetrical changer at alpha 90), neutral 0, start step 0
function _lad_changer(k::Symbol)
  S = Sparlectra
  k === :a && return S.SETapChanger(name = "a", kind = :ratio, role = :ratio, side = :from, du = 0.0125, neutral = 0, low = -10, high = 10, step = 0)
  k === :b30 && return S.SETapChanger(name = "b30", kind = :asymmetrical, role = :phase, side = :from, du = 0.01, alpha_deg = 30.0, neutral = 0, low = -10, high = 10, step = 0)
  k === :b60 && return S.SETapChanger(name = "b60", kind = :asymmetrical, role = :phase, side = :from, du = 0.01, alpha_deg = 60.0, neutral = 0, low = -10, high = 10, step = 0)
  k === :c && return S.SETapChanger(name = "c", kind = :asymmetrical, role = :phase, side = :from, du = 0.01, alpha_deg = 90.0, neutral = 0, low = -10, high = 10, step = 0)
  k === :d && return S.SETapChanger(name = "d", kind = :symmetrical, role = :phase, side = :from, du = 0.02, neutral = 0, low = -8, high = 8, step = 0)
  k === :e && return S.SETapChanger(name = "e", kind = :tabular, role = :phase, side = :from, neutral = 0, low = -4, high = 5, step = 0, table = [S.SETapPoint(step = n, ratio = 1.0 + 0.002 * n^2, angle_deg = 3.0 * n - 0.1 * n^2) for n in -4:5])
  k === :f && return S.SETapChanger(name = "f", kind = :linear, role = :phase, side = :from, dphi_deg = 1.2, neutral = 0, low = -10, high = 10, step = 0)
  throw(ArgumentError("unknown ladder changer $(k)"))
end

# a shipped case through the import path of the SE service (case
# configuration), without its measurements; `nothing` when the file is
# missing (only the CGMES cache may be missing, _lad_nets fails a missing
# shipped file)
function _lad_import(path::AbstractString)
  S = Sparlectra
  isfile(path) || return nothing
  cfg = S.resolve_config(S.DEFAULT_SPARLECTRA_CONFIG_PATH, path).config
  m = redirect_stdout(() -> S.import_case(path, cfg; run_kind = :state_estimation), devnull)
  empty!(m.net.measurements)
  return (net = m.net, config = m.config)
end

# The ladder cases: name, net key, moves per branch, Va flag. The moves
# are +2 and -3 steps on the imported cases; on the 3-bus net 3 to 6 steps,
# the steps of the changer-type test. Va makes every released changer observable on the
# radial 3-bus net and on the radial 20 kV side of sp_case14; sp_casePST
# (warmup_casePST is the same net from MATPOWER) and MicroGrid BE need none.
# sp_case14 carries its step data in the case file (tap_changer block of the
# SCF, the nameplate fields of applyTapNameplate!): br16 and br17 each a
# ratio changer and a 1.25 deg phase changer.
function _lad_cases()
  return [
    (name = "3-bus a", net = :n3a, moves = Dict(2 => [4.0]), va = true),
    (name = "3-bus b30", net = :n3b30, moves = Dict(2 => [4.0]), va = true),
    (name = "3-bus b60", net = :n3b60, moves = Dict(2 => [4.0]), va = true),
    (name = "3-bus c", net = :n3c, moves = Dict(2 => [-3.0]), va = true),
    (name = "3-bus d", net = :n3d, moves = Dict(2 => [5.0]), va = true),
    (name = "3-bus e", net = :n3e, moves = Dict(2 => [3.0]), va = true),
    (name = "3-bus f", net = :n3f, moves = Dict(2 => [6.0]), va = true),
    (name = "3-bus pair a + d", net = :n3ad, moves = Dict(2 => [4.0, 5.0]), va = true),
    (name = "3-bus pair a + b60", net = :n3ab60, moves = Dict(2 => [4.0, -4.0]), va = true),
    (name = "sp_case14 ratio", net = :case14, moves = Dict(16 => [2.0, NaN], 17 => [-3.0, NaN]), va = false),
    (name = "sp_case14 phase", net = :case14, moves = Dict(16 => [NaN, 2.0], 17 => [NaN, -3.0]), va = true),
    (name = "sp_case14 pairs", net = :case14, moves = Dict(16 => [2.0, 2.0], 17 => [-3.0, -3.0]), va = true),
    (name = "sp_casePST ratio br7", net = :pst, moves = Dict(7 => [2.0]), va = false),
    (name = "sp_casePST phase br8", net = :pst, moves = Dict(8 => [-3.0]), va = false),
    (name = "sp_casePST pair", net = :pst, moves = Dict(7 => [2.0], 8 => [-3.0]), va = false),
    (name = "warmup_casePST ratio br7", net = :wpst, moves = Dict(7 => [2.0]), va = false),
    (name = "warmup_casePST phase br8", net = :wpst, moves = Dict(8 => [-3.0]), va = false),
    (name = "warmup_casePST pair", net = :wpst, moves = Dict(7 => [2.0], 8 => [-3.0]), va = false),
    (name = "MicroGrid BE phase br8", net = :mg, moves = Dict(8 => [2.0]), va = false),
    (name = "MicroGrid BE ratio br9", net = :mg, moves = Dict(9 => [2.0]), va = false),
    (name = "MicroGrid BE all four", net = :mg, moves = Dict(8 => [2.0], 9 => [2.0], 10 => [2.0], 12 => [2.0]), va = false),
  ]
end

# The nets of the ladder by key, imported once: (net, config) with config
# `nothing` for the 3-bus nets. The shipped case files must exist (a
# missing one fails here, its cases drop out after that failure).
# warmup_casePST is the SCF fixture converted once from its MATPOWER file
# (test/fixtures/scf). MicroGrid BE is a CGMES delivery: its cases run in
# the SparlectraAdapters suite, here its key is `nothing` and they drop out.
function _lad_nets()
  root = dirname(@__DIR__)
  nets = Dict{Symbol,Any}()
  for (key, kinds) in ((:n3a, [:a]), (:n3b30, [:b30]), (:n3b60, [:b60]), (:n3c, [:c]), (:n3d, [:d]), (:n3e, [:e]), (:n3f, [:f]), (:n3ad, [:a, :d]), (:n3ab60, [:a, :b60]))
    nets[key] = (net = _lad_net3([_lad_changer(k) for k in kinds]), config = nothing)
  end
  for (key, path) in ((:case14, joinpath(root, "data", "scf", "sp_case14.scf.json")), (:pst, joinpath(root, "data", "scf", "sp_casePST.scf.json")), (:wpst, joinpath(@__DIR__, "fixtures", "scf", "warmup_casePST.scf.json")))
    @test isfile(path)
    isfile(path) || println("      tap estimation ladder: shipped case ", path, " MISSING, its cases are not run")
    nets[key] = _lad_import(path)
  end
  nets[:mg] = nothing
  return nets
end

_lad_imp(cfg) = cfg === nothing ? :auto : cfg.state_estimation.tap_estimation.impedance_correction

# move the changers of `moves` from their start by the given steps (clamped
# to the band) and return the true step of each moved changer by
# (branch, changer)
function _lad_move!(net::Net, moves, imp::Symbol)::Dict{Tuple{Int,Int},Float64}
  S = Sparlectra
  truth = Dict{Tuple{Int,Int},Float64}()
  for (k, d) in moves
    br = net.branchVec[k]
    set = S.effective_tap_changers(br)
    s0 = S.tap_s_from_branch(set, br)
    s1 = copy(s0)
    for c in eachindex(s0)
      isnan(d[c]) && continue
      lo, hi = S._tap_band(set.changers[c])
      s1[c] = clamp(round(s0[c]) + d[c], lo, hi)
      truth[(k, c)] = set.changers[c].neutral + s1[c]
    end
    S._tap_apply_position!(br, set, s1; s_from = s0, impedance = imp)
  end
  return truth
end

# power flow of a ladder net: the 3-bus nets with the rectangular solver,
# the imported cases with their case configuration; returns the error code
function _lad_pf!(net::Net, cfg)::Int
  S = Sparlectra
  cfg === nothing && return last(runpf!(net, 40, 1e-12, 0; method = :rectangular))
  return last(redirect_stdout(() -> runpf!(net; config = S._copy_powerflow_with(cfg.powerflow; tol = 1e-10, max_iter = 40)), devnull))
end

# release the changers of `moves` (a NaN entry keeps that changer out)
function _lad_release!(net::Net, moves)
  S = Sparlectra
  for (k, d) in moves
    set = S.effective_tap_changers(net.branchVec[k])
    roles = Set(set.changers[c].role for c in eachindex(d) if !isnan(d[c]))
    setTapEstimation!(net; trafo = k, mode = length(roles) == 2 ? :both : (:ratio in roles ? :ratio : :pst))
  end
  return net
end

# One SE run of the ladder. Machine transformers (sp_casePST br7,
# MicroGrid br10) are let in: the ladder judges the estimator, the default
# keeps them out by rule, not by observability.
function _lad_se(net::Net, meas, cfg; tol::Float64 = 1e-10, fallback::Bool = true)
  S = Sparlectra
  te = S.TapEstimationConfig(impedance_correction = _lad_imp(cfg), include_machine_transformers = true, fallback = fallback)
  run() = Logging.with_logger(Logging.NullLogger()) do
    with_state_estimation_config(() -> runse!(net, meas); max_iter = 50, tol = tol, update_net = false, tap_estimation = te)
  end
  return _lad_with(run, cfg)
end

# run f under the case configuration `cfg` (`nothing`: the active one)
_lad_with(f, cfg) = cfg === nothing ? f() : Sparlectra.with_sparlectra_config(f, cfg)

# truth net and exact measurements of a case
function _lad_truth(base, moves, va::Bool; noise::Bool = false, rng = Random.MersenneTwister(1))
  truth = deepcopy(base.net)
  steps = _lad_move!(truth, moves, _lad_imp(base.config))
  @test _lad_pf!(truth, base.config) == 0
  return (net = truth, steps = steps, meas = generateMeasurementsFromPF(truth; includeImag = true, includeVa = va, noise = noise, rng = rng))
end

# Stage 1 on a ladder net: the derivative check of the tap columns
# (_tap_deriv_matrix) for every tap column of the released net `net` at the
# power-flow state of its start steps and every row of `meas`. The SE column
# (forward difference along the tangent) minus the forward difference error
# 0.5 hs g'' against Reference 1 (central difference with Richardson
# extrapolation of the exact prediction; h 0.1 steps for P and Q, 0.01 for
# |I|; at a table point the one-sided difference to the right, h 1e-3 and
# 1e-4). Relative deviation |a - b| / max(|b|, 1e-3 M), M the largest
# reference value of the same unit. Returns the largest deviation and its
# cell.
function _lad_deriv(net::Net, meas::Vector{Measurement}, imp::Symbol)
  S = Sparlectra
  jeps = S.state_estimation_config().jac_eps
  nbus = length(net.nodeVec)
  slack = S._find_slack_idx(net)
  Ybus = createYBUS(net = net)
  col0 = (nbus - 1) + nbus + 1
  map, _, _ = S._build_tap_state_map(net, col0, imp)
  S._tap_unstamp!(Ybus, net, map)
  s0 = zeros(map.ncols)
  for ts in map.trafos, c in eachindex(ts.cols)
    ts.cols[c] == 0 || (s0[ts.cols[c] - col0 + 1] = ts.s0[c])
  end
  x = S._initial_state_vector(net, slack; flatstart = false, tapSInit = s0)
  H, _, _ = S._measurement_jacobian_fd(meas, net, x, slack, nbus, Ybus; eps = jeps, tapMap = map)
  unit(m) = m.typ == S.ImagMeas ? 2 : m.typ == S.VmMeas ? 3 : m.typ == S.VaMeas ? 4 : 1
  u = unit.(meas)
  worst = (dev = 0.0, cell = "")
  for ts in map.trafos, c in eachindex(ts.cols)
    col = ts.cols[c]
    col == 0 && continue
    s = x[col]
    at(sv, ov) = (xv = copy(x); xv[col] = sv; S._predict_measurements(meas, net, S._state_to_voltage(xv, slack, nbus), Ybus; tapOverlay = ov(xv)))
    exact(sv) = at(sv, xv -> S._tap_overlay(xv, map, net))
    tangent(sv) = at(sv, xv -> S._tap_overlay_tangent(xv, x, map, net))
    cd(h) = (exact(s + h) .- exact(s - h)) ./ (2.0 * h)
    rich(h) = (4.0 .* cd(h / 2.0) .- cd(h)) ./ 3.0
    od(h) = (exact(s + h) .- exact(s)) ./ h
    right(h) = 2.0 .* od(h / 2.0) .- od(h)
    isI = u .== 2
    kink = ts.set.changers[c].kind === :tabular && isinteger(s)
    ref = kink ? ifelse.(isI, right(1e-4), right(1e-3)) : ifelse.(isI, rich(0.01), rich(0.1))
    hs = jeps / ts.sigma[c]
    trunc = 0.5 * hs .* (tangent(s + 0.01) .- 2.0 .* tangent(s) .+ tangent(s - 0.01)) ./ 1e-4
    M = [maximum((abs(ref[j]) for j in eachindex(ref) if u[j] == k); init = 0.0) for k in 1:4]
    for j in eachindex(meas)
      a, b = H[j, col], ref[j] + trunc[j]
      d = a == b ? 0.0 : abs(a - b) / max(abs(b), 1e-3 * M[u[j]], floatmin())
      d > worst.dev && (worst = (dev = d, cell = string("branch ", ts.branch, " changer ", c, " ", meas[j].id)))
    end
  end
  return worst
end

function test_tap_estimation_ladder()::Bool
  # Verification ladder of the tap estimation, stages 1, 2 and 4 (stage 3,
  # the noisy draws, is test_tap_estimation_ladder_noise). Cases:
  # _lad_cases (3-bus net per changer kind and two pairs, sp_case14 with the
  # step data of its case file, sp_casePST, warmup_casePST, MicroGrid BE from
  # the CGMES cache), ratio and phase changers alone and as a pair.
  # Stage 1: the derivative check of the tap columns on every case
  # (_lad_deriv), below 1e-6. Stage 2: exact measurements of the truth,
  # model at its own steps: every released changer is estimated and its
  # fixed step is the true step (s_est within 1e-6 of it), J after the
  # fixation below 1e-8. Stage 4: measurement sets in which one changer
  # drops out by the rank test (no measurement at the transformer and its
  # terminals; no angle anchor): that changer not_estimated with a rank
  # reason and its transferred step, the other changers estimated, the run
  # converged. A mesh without P flow rows does not make a changer drop out
  # (sp_casePST, warmup_casePST, MicroGrid BE): every changer is estimated
  # at the true step. Stage 4 asks for a case with a wrong start
  # step that triggers the fallback: no start step alone gave a run that
  # fails to converge on these nets or on sp_case5; the fallback is tested
  # in "State estimation tap fallback" (sp_case5, triggered by a gross Vm
  # error).
  @testset "Tap estimation ladder" begin (function ()
    S = Sparlectra
    nets = _lad_nets()
    for c in _lad_cases()
      base = nets[c.net]
      base === nothing && continue
      tr = _lad_truth(base, c.moves, c.va)
      # stage 1 at the start steps of the model
      dnet = deepcopy(base.net)
      @test _lad_pf!(dnet, base.config) == 0
      _lad_release!(dnet, c.moves)
      w = _lad_with(base.config) do
        with_state_estimation_config(() -> _lad_deriv(dnet, tr.meas, _lad_imp(base.config)); tap_estimation = S.TapEstimationConfig(impedance_correction = _lad_imp(base.config), include_machine_transformers = true))
      end
      @test w.dev < 1e-6
      w.dev < 1e-6 || println("      ladder stage 1 ", c.name, ": ", w.dev, " at ", w.cell)
      # stage 2
      net = _lad_release!(deepcopy(base.net), c.moves)
      res = _lad_se(net, tr.meas, base.config)
      rows = [t for t in res.tapEstimates if haskey(tr.steps, (t.branch, t.regulator))]
      ok = res.converged && length(rows) == length(tr.steps) && res.tapFixation.j_after < 1e-8
      ok &= all(t -> t.status === :estimated && t.step_fixed == tr.steps[(t.branch, t.regulator)] && abs(t.s_est + t.neutral_step - t.step_fixed) <= 1e-6, rows)
      @test ok
      ok || println("      ladder stage 2 ", c.name, ": converged ", res.converged, ", J after ", res.tapFixation === nothing ? nothing : res.tapFixation.j_after, ", ", [(t.branch, t.regulator, t.status, t.reason, t.s_est, t.step_fixed, get(tr.steps, (t.branch, t.regulator), NaN)) for t in res.tapEstimates])
    end

    # stage 4: (name, net, moves, Va, measurement filter on the truth net,
    # dropped changer (branch, changer), `nothing` when none drops out)
    nomeas(k) = t -> (b = t.branchVec[k]; ends = (Int(b.fromBus), Int(b.toBus)); m -> !((m.branchIdx !== nothing && m.branchIdx == k) || (m.branchIdx === nothing && m.busIdx !== nothing && m.busIdx in ends)))
    # a mesh without P flow: no P flow row on the branches of the mesh (Q
    # flows, |I|, Vm and the injections stay)
    nopf(ks) = t -> (m -> !(m.typ == S.PflowMeas && m.branchIdx in ks))
    keep = t -> (m -> true)
    variants = [
      # no angle anchor: a phase changer on a bridge has none, the radial
      # counterpart of the mesh without P flow. The 3-bus net has one
      # transformer and no mesh: without Va the phase changer of a pair has
      # no angle anchor; a transformer without measurements at its
      # terminals would leave bus T unobservable
      ("3-bus pair a + d, no angle anchor", :n3ad, Dict(2 => [4.0, 5.0]), false, keep, (2, 2)),
      ("3-bus pair a + b60, no angle anchor", :n3ab60, Dict(2 => [4.0, -4.0]), false, keep, (2, 2)),
      ("sp_case14, no measurement at br16", :case14, Dict(16 => [2.0, NaN], 17 => [-3.0, NaN]), false, nomeas(16), (16, 1)),
      # no mesh runs through a transformer of sp_case14 (the 20 kV sides hang
      # radially on br16 and br17), so no mesh variant exists there; without
      # Va the phase changer has no angle anchor (it sits on a bridge)
      ("sp_case14, no angle anchor", :case14, Dict(16 => [2.0, 2.0], 17 => [-3.0, NaN]), false, keep, (16, 2)),
      ("sp_casePST, no measurement at br8", :pst, Dict(7 => [2.0], 8 => [-3.0]), false, nomeas(8), (8, 1)),
      # br8 lies in the mesh 2-3-4-5-7 (br8, br6, br3, br5, br1). Without the
      # P flow rows of the mesh nothing drops out and br8 is estimated at the
      # true step. The P injections at the mesh buses carry it: it stays at
      # the truth without the |I| rows of the mesh as well, and as a
      # symmetrical changer without magnitude share. With the P injections
      # of the mesh gone too, no active power row is left at the mesh (bus 2
      # has none, and the P row of bus 9, linked to bus 2, is dropped as a
      # partial cluster sum); the WLS from the flat start then converges to
      # a second solution with the angle differences on br1 and br3 turned
      # over, and br8 ends at a wrong step: set C, tested below.
      ("sp_casePST, mesh of br8 without P flow", :pst, Dict(7 => [2.0], 8 => [-3.0]), false, nopf([1, 3, 5, 6, 8]), nothing),
      ("warmup_casePST, no measurement at br8", :wpst, Dict(7 => [2.0], 8 => [-3.0]), false, nomeas(8), (8, 1)),
      ("warmup_casePST, mesh of br8 without P flow", :wpst, Dict(7 => [2.0], 8 => [-3.0]), false, nopf([1, 3, 5, 6, 8]), nothing),
      ("MicroGrid BE, no measurement at br9", :mg, Dict(8 => [2.0], 9 => [2.0], 10 => [2.0], 12 => [2.0]), false, nomeas(9), (9, 1)),
      # br8 lies in the mesh 4-9-3-11 (br8, br9, br12, br11), asymmetrical
      # as on sp_casePST
      ("MicroGrid BE, mesh of br8 without P flow", :mg, Dict(8 => [2.0], 9 => [2.0], 10 => [2.0], 12 => [2.0]), false, nopf([8, 9, 11, 12]), nothing),
    ]
    npartner = 0
    for (name, key, moves, va, filt, drop) in variants
      base = nets[key]
      base === nothing && continue
      tr = _lad_truth(base, moves, va)
      meas = filter(filt(tr.net), tr.meas)
      res = _lad_se(_lad_release!(deepcopy(base.net), moves), meas, base.config)
      rows = [t for t in res.tapEstimates if haskey(tr.steps, (t.branch, t.regulator))]
      out = [t for t in rows if (t.branch, t.regulator) == drop]
      rest = [t for t in rows if (t.branch, t.regulator) != drop]
      ok = res.converged && length(out) == (drop === nothing ? 0 : 1) && length(rest) == length(tr.steps) - length(out)
      ok &= all(t -> t.status === :not_estimated && t.reason in S._TAP_RANK_REASONS && t.step_fixed == t.step_model && !isempty(t.notice), out)
      # the others are estimated; a ratio changer that only holds together
      # with the frozen phase position of its transformer carries the note
      # :conditional and is not compared with the truth
      ok &= all(t -> t.status === :estimated && (t.note === :conditional || t.step_fixed == tr.steps[(t.branch, t.regulator)]), rest)
      # an estimated partner on the transformer of the dropped changer
      # (the pairs on the 3-bus net and the ratio changer of sp_case14 br16
      # without Va) names it: the estimate holds for its transferred step
      for o in out, t in rest
        t.branch == o.branch || continue
        npartner += 1
        ok &= occursin(string(" of this transformer is not determinable (", o.reason, "), this estimate depends on its transferred step ", S._tap_notice_step(o.step_model)), t.notice)
      end
      @test ok
      ok || println("      ladder stage 4 ", name, ": converged ", res.converged, ", ", [(t.branch, t.regulator, t.status, t.reason, t.note, t.s_est, t.step_fixed, t.step_model, get(tr.steps, (t.branch, t.regulator), NaN)) for t in res.tapEstimates])
    end
    # the partner notice ran on the three pairs (3-bus a + d, a + b60,
    # sp_case14 br16)
    @test npartner == 3

    # Set C: the mesh of br8 without any active power row (no P flow and no
    # |I| on its branches, no P injection at its buses). On sp_casePST and
    # warmup_casePST bus 2 is linked to bus 9; the P row of bus 9 is dropped
    # as a partial cluster sum, so no P row the estimator uses is left in the
    # mesh 2-3-4-5-7. The precheck names that mesh (kind
    # :mesh_without_p_measurement), on the result of runse! as well. With
    # the P injection at bus 2 kept, the cluster 2-9 is fully measured, the
    # warning stays off and both changers end at the true step. A P row at
    # bus 3 or 4 alone also clears the warning, but the WLS from the flat
    # start still finds a second solution there (J 16.2 and 2.4 at dof 34):
    # the check is a necessary condition, not a proof of uniqueness.
    setc_mesh = Dict(:pst => [1, 3, 5, 6, 8], :wpst => [1, 3, 5, 6, 8], :mg => [8, 9, 11, 12])
    setc_moves = Dict(:pst => Dict(7 => [2.0], 8 => [-3.0]), :wpst => Dict(7 => [2.0], 8 => [-3.0]), :mg => Dict(8 => [2.0], 9 => [2.0], 10 => [2.0], 12 => [2.0]))
    meshbranches(fs) = [[parse(Int, x.captures[1]) for x in eachmatch(r"(\d+) \(", f.location)] for f in something(fs, NamedTuple[]) if f.kind === :mesh_without_p_measurement]
    for key in (:pst, :wpst, :mg)
      base = nets[key]
      base === nothing && continue
      tr = _lad_truth(base, setc_moves[key], false)
      mesh = setc_mesh[key]
      mbus = Set(b for k in mesh for b in (Int(tr.net.branchVec[k].fromBus), Int(tr.net.branchVec[k].toBus)))
      setc(kept) = filter(m -> !(m.typ in (S.PflowMeas, S.ImagMeas) && m.branchIdx in mesh) && !(m.typ == S.PinjMeas && m.busIdx in setdiff(mbus, kept)), tr.meas)
      # the warning fires on set C (MicroGrid BE as well) and names the mesh
      @test meshbranches(_lad_with(() -> validate_topology(tr.net, setc(Int[])).findings, base.config)) == [mesh]
      # the full set has a P row in every mesh
      @test isempty(meshbranches(_lad_with(() -> validate_topology(tr.net, tr.meas).findings, base.config)))
      key === :mg && continue
      C = setc(Int[])
      res = _lad_se(_lad_release!(deepcopy(base.net), setc_moves[key]), C, base.config)
      @test res.converged && meshbranches(res.topologyFindings) == [mesh]
      # the changer row of br8 (in the mesh) carries the mesh notice with
      # status and reason unchanged, br7 (outside) does not
      meshnote(t) = occursin("mesh without P measurement: the step may not be unique", t.notice)
      rows = [t for t in res.tapEstimates if haskey(tr.steps, (t.branch, t.regulator))]
      @test length(rows) == 2 && all(t -> meshnote(t) == (t.branch in mesh), rows)
      @test all(t -> t.status === :estimated && t.reason === :none, rows)
      # regression case: P at bus 2 kept, no warning, both changers at the
      # true step (exact data, J after the fixation at round-off level)
      res = _lad_se(_lad_release!(deepcopy(base.net), setc_moves[key]), setc([2]), base.config)
      rows = [t for t in res.tapEstimates if haskey(tr.steps, (t.branch, t.regulator))]
      @test isempty(meshbranches(res.topologyFindings))
      @test !any(meshnote, res.tapEstimates)
      @test res.converged && length(rows) == 2 && res.tapFixation.j_after < 1e-8
      @test all(t -> t.status === :estimated && t.step_fixed == tr.steps[(t.branch, t.regulator)], rows)
      # documented case, set C on the truth net, nothing released. Started
      # at the truth (the power-flow state the truth net holds) the WLS stays
      # there: exact data, J 9.3e-26. From the flat start it converges to a
      # second solution with the angle differences on br1 (truth +0.86 deg)
      # and br3 (+1.50 deg) turned over (-1.08 and -0.96 deg), J 15.42 at
      # dof 33 (flat start, tol 1e-10).
      for fs in (false, true)
        net = deepcopy(tr.net)
        r = _lad_with(base.config) do
          Logging.with_logger(Logging.NullLogger()) do
            with_state_estimation_config(() -> runse!(net, C); max_iter = 50, tol = 1e-10, update_net = false, flatstart = fs)
          end
        end
        dva(k) = (b = tr.net.branchVec[k]; (angle(r.voltages[Int(b.fromBus)]) - angle(r.voltages[Int(b.toBus)]), deg2rad(tr.net.nodeVec[Int(b.fromBus)]._va_deg - tr.net.nodeVec[Int(b.toBus)]._va_deg)))
        @test r.converged && r.dof == 33
        if fs
          @test isapprox(r.objectiveJ, 15.42; atol = 0.05)
          @test all(k -> (d = dva(k); sign(d[1]) == -sign(d[2])), (1, 3))
        else
          @test r.objectiveJ < 1e-20
        end
      end
    end
    # the conditional ratio changer of the pair a + b60 without Va: the
    # magnitude of the frozen b60 (truth -4) goes into the ratio step
    let base = nets[:n3ab60], tr = _lad_truth(base, Dict(2 => [4.0, -4.0]), false)
      row = first(t for t in _lad_se(_lad_release!(deepcopy(base.net), Dict(2 => [4.0, -4.0])), tr.meas, nothing).tapEstimates if t.regulator == 1)
      @test row.note === :conditional && occursin("frozen phase position", row.notice)
    end
    # The partner of a changer the recheck withdraws is estimated again with
    # it at its transferred step. 3-bus net, ratio changer a and a
    # quadrature changer q (2 % per step) whose reactance follows its angle
    # (x_curve, factor 1 to 2), so the pair is separable without an angle
    # row; truth (2, 4), start (0, 4), no Va, noisy rows (seed 4). The joint
    # estimate gives a -1.56 and q 14.86 (fixed at the band end 10); the
    # mirror step -10 fits as well, so q is withdrawn to its transferred 4.
    # Until 0.60.0 a kept the -2 of the joint estimate (sigma_s 3.43), J
    # 98.39 against 15.21 at the truth. Estimated again with q at 4 it is
    # 2.41 with sigma_s 0.5, fixed at the truth 2, and the state is the
    # state of the net at (2, 4) without a release
    let
      S = Sparlectra
      pq(r, q) = _lad_net3([S.SETapChanger(name = "a", kind = :ratio, role = :ratio, side = :from, du = 0.0125, neutral = 0, low = -10, high = 10, step = r), S.SETapChanger(name = "q", kind = :asymmetrical, role = :phase, side = :from, du = 0.02, alpha_deg = 90.0, neutral = 0, low = -10, high = 10, step = q, x_curve = (1.0, 2.0, atand(0.2)), x_curve_form = :tan2, impedance = :x_curve)])
      tn = pq(2, 4)
      @test _lad_pf!(tn, nothing) == 0
      meas = generateMeasurementsFromPF(tn; includeImag = true, noise = true, rng = Random.MersenneTwister(4))
      res = _lad_se(_lad_release!(pq(0, 4), Dict(2 => [2.0, 0.0])), meas, nothing)
      ra = only(t for t in res.tapEstimates if t.changer == "a")
      rq = only(t for t in res.tapEstimates if t.changer == "q")
      @test res.converged && rq.status === :not_estimated && rq.reason === :mirror_step_fits && rq.step_fixed == 4.0
      @test ra.status === :estimated && ra.step_fixed == 2.0 && occursin("changer q of this transformer is not determinable (mirror_step_fits), this estimate depends on its transferred step 4", ra.notice)
      # the row of a is the estimate with q held at 4: the run that releases
      # a alone gives the same value and sigma_s
      alone = only(_lad_se(_lad_release!(pq(0, 4), Dict(2 => [2.0, NaN])), meas, nothing).tapEstimates)
      @test isapprox(ra.s_est, alone.s_est; atol = 1e-6) && isapprox(ra.sigma_s, alone.sigma_s; rtol = 1e-4)
      ref = _lad_se(pq(2, 4), meas, nothing)
      @test isapprox(res.voltages, ref.voltages; atol = 1e-6) && isapprox(res.objectiveJ, ref.objectiveJ; rtol = 1e-9)
      # A partner with status out_of_range: ratio changer a (band -10 to
      # 10, the truth net -15 to 15) at the truth 13 and a symmetrical
      # changer d at 3, start (0, 0), exact rows with Va. The estimate of a
      # is 13 with sigma_s 0.6, 5 sigma_s beyond the band end, so a keeps
      # its transferred 0. Until 0.60.0 d kept the joint estimate 3.000 and
      # its row had no notice; now d is estimated again with a at 0 (3.126,
      # fixed at 3) and its notice names a
      ad(r, d; lo = -10, hi = 10) = _lad_net3([S.SETapChanger(name = "a", kind = :ratio, role = :ratio, side = :from, du = 0.0125, neutral = 0, low = lo, high = hi, step = r), _lad_changer(:d)])
      tn = ad(13, 0; lo = -15, hi = 15)
      _lad_move!(tn, Dict(2 => [NaN, 3.0]), :auto)
      @test _lad_pf!(tn, nothing) == 0
      meas = generateMeasurementsFromPF(tn; includeImag = true, includeVa = true)
      res = _lad_se(_lad_release!(ad(0, 0), Dict(2 => [13.0, 3.0])), meas, nothing)
      ra = only(t for t in res.tapEstimates if t.changer == "a")
      rd = only(t for t in res.tapEstimates if t.changer == "d")
      @test res.converged && ra.status === :out_of_range && ra.step_fixed == 0.0 && isapprox(ra.s_est, 13.0; atol = 1e-6)
      @test rd.status === :estimated && rd.step_fixed == 3.0 && occursin("changer a of this transformer is not determinable (out_of_range), this estimate depends on its transferred step 0", rd.notice)
      alone = only(_lad_se(_lad_release!(ad(0, 0), Dict(2 => [NaN, 3.0])), meas, nothing).tapEstimates)
      @test isapprox(rd.s_est, alone.s_est; atol = 1e-6) && isapprox(rd.sigma_s, alone.sigma_s; rtol = 1e-4)
      dn = ad(0, 0)
      _lad_move!(dn, Dict(2 => [NaN, 3.0]), :auto)
      ref = _lad_se(dn, meas, nothing)
      @test isapprox(res.voltages, ref.voltages; atol = 1e-6) && isapprox(res.objectiveJ, ref.objectiveJ; rtol = 1e-9)
    end
  end)() end
  return true
end

# erf(x) by the series with positive terms
# erf(x) = 2/sqrt(pi) exp(-x^2) sum_n 2^n x^(2n+1) / (2n+1)!!, no
# cancellation; 1 above x = 6, where 1 - erf(x) < 3e-17. Gives the share
# of a normal estimate that rounds onto the true step (stage 3).
function _lad_erf(x::Float64)::Float64
  x < 0.0 && return -_lad_erf(-x)
  x > 6.0 && return 1.0
  term = x
  s = term
  n = 0
  while term > 1e-17 * s
    n += 1
    term *= 2.0 * x^2 / (2n + 1)
    s += term
  end
  return 2.0 / sqrt(pi) * exp(-x^2) * s
end

# The q quantile of Binomial(n, p): the smallest k with P(X <= k) >= q,
# summed from k = 0 in log space ((1 - p)^n underflows for p near 1).
# Hand check: n = 100, p = 0.5, q = 0.001 gives 35 (P(X <= 34) = 8.9e-4,
# P(X <= 35) = 1.8e-3).
function _lad_binom_quantile(n::Int, p::Float64, q::Float64)::Int
  p >= 1.0 && return n
  p <= 0.0 && return 0
  lp = n * log1p(-p)
  c = 0.0
  for k in 0:n
    k > 0 && (lp += log((n - k + 1) / k) + log(p) - log1p(-p))
    c += exp(lp)
    c >= q && return k
  end
  return n
end

# Stage 3 counts of one ladder case: 100 draws with the sigmas of
# measurementStdDevs(), draw d with the fixed seed MersenneTwister(d) for d
# = 1 to 100, so the gate set gives the same counts on every run. Per
# released changer (branch, changer), over the draws that estimated it
# (status :estimated): their number, the draws with the estimate within two
# sigma_s of the true step, the rounding hits of the true step, the expected
# share of rounding hits (mean of 2 Phi(0.5 / sigma_i) - 1 = erf(0.5 /
# (sqrt(2) sigma_i)) over these draws, sigma_i the sigma_s of draw i), the
# mean sigma_s, the spread (sample standard deviation) of the estimates and
# their mean deviation from the true step; plus the draws that did not
# estimate the changer with their reasons (the fallback of runse! among
# them) and the number of converged runs.
function _lad_noise_counts(base, c)
  tr = _lad_truth(base, c.moves, c.va)
  nest = Dict(k => 0 for k in keys(tr.steps))
  hits = Dict(k => 0 for k in keys(tr.steps))
  in2 = Dict(k => 0 for k in keys(tr.steps))
  pexp = Dict(k => 0.0 for k in keys(tr.steps))
  sig = Dict(k => 0.0 for k in keys(tr.steps))
  est = Dict(k => Float64[] for k in keys(tr.steps))
  notest = Dict(k => Symbol[] for k in keys(tr.steps))
  nconv = 0
  for d in 1:100
    meas = generateMeasurementsFromPF(tr.net; includeImag = true, includeVa = c.va, noise = true, rng = Random.MersenneTwister(d))
    res = _lad_se(_lad_release!(deepcopy(base.net), c.moves), meas, base.config; tol = 1e-6)
    nconv += res.converged
    for t in res.tapEstimates
      key = (t.branch, t.regulator)
      haskey(tr.steps, key) || continue
      if t.status !== :estimated
        push!(notest[key], t.reason)
        continue
      end
      s = t.s_est + t.neutral_step
      nest[key] += 1
      hits[key] += t.step_fixed == tr.steps[key]
      # an estimated row without sigma_s counts as outside two sigma and
      # adds 0 to the expected rounding share
      in2[key] += t.sigma_s !== nothing && abs(s - tr.steps[key]) <= 2.0 * t.sigma_s
      pexp[key] += t.sigma_s === nothing ? 0.0 : _lad_erf(0.5 / (sqrt(2.0) * t.sigma_s))
      sig[key] += something(t.sigma_s, NaN)
      push!(est[key], s)
    end
  end
  function cell(k)
    n = nest[k]
    m = n == 0 ? NaN : sum(est[k]) / n
    return (nest = n, hits = hits[k], in2 = in2[k], pexp = n == 0 ? NaN : pexp[k] / n, sigma_s = n == 0 ? NaN : sig[k] / n, spread = n < 2 ? NaN : sqrt(sum(abs2, est[k] .- m) / (n - 1)), bias = m - tr.steps[k], notest = notest[k])
  end
  return (nconv = nconv, cells = Dict(k => cell(k) for k in keys(tr.steps)))
end

function test_tap_estimation_ladder_noise()::Bool
  # Stage 3 of the verification ladder: noisy measurements with the sigmas
  # a measurement row without its own sigma gets (measurementStdDevs():
  # Vm 0.005 pu, P and Q 1 MW and 1 Mvar, |I| 10 A, Va 0.02 deg), 100 draws
  # per case of _lad_cases with fixed seeds (_lad_noise_counts). Every run
  # converges. Per released changer, counted over the draws that estimated
  # it (n of 100; the draws without an estimate and their reasons are
  # printed, not asserted, apart from n > 0):
  # - coverage: the estimate within two sigma_s of the true step in at
  #   least 89 % of the n draws (89 of 100). A correct estimator lands
  #   there with p = 0.954 per draw and falls below 89 of 100 with about
  #   0.2 % probability per changer.
  # - rounding: the hits of the true step not below the 0.1 % quantile of
  #   Binomial(n, p_exp), p_exp the mean of 2 Phi(0.5 / sigma_i) - 1 over
  #   the n draws. A correct estimator fails this with at most 0.1 %
  #   probability per changer.
  # Changed after the first result (see docs/src/tests.md). Before, only
  # the rounding hits were asserted, at
  # least 95 of 100; the two-sigma count was printed and not asserted. A
  # normal estimate rounds onto its step in 95 % of the draws only for
  # sigma_s below 0.255 steps, so the fixed 95 is replaced by the binomial
  # bound. The two-sigma count is a new assertion at 89 of 100, not 95: a
  # correct covariance puts 95 of 100 draws within two sigma only with
  # about 70 % probability. The sigmas stay as they are. Every cell prints
  # one line with its counts.
  @testset "Tap estimation ladder, noisy measurements" begin (function ()
    nets = _lad_nets()
    for c in _lad_cases()
      base = nets[c.net]
      base === nothing && continue
      r = _lad_noise_counts(base, c)
      @test r.nconv == 100
      for key in sort(collect(keys(r.cells)))
        x = r.cells[key]
        need2 = ceil(Int, 0.89 * x.nest)
        lo = x.nest == 0 ? 0 : _lad_binom_quantile(x.nest, x.pexp, 0.001)
        ok = x.nest > 0 && x.in2 >= need2 && x.hits >= lo
        @test x.nest > 0
        @test x.in2 >= need2
        @test x.hits >= lo
        reasons = join(sort(unique(string.(x.notest))), " ")
        println("      ladder stage 3 ", c.name, " branch ", key[1], " changer ", key[2], ": ", ok ? "passed" : "FAILED", ", estimated ", x.nest, " of 100", isempty(x.notest) ? "" : string(" (not estimated ", length(x.notest), ": ", reasons, ")"), ", within 2 sigma ", x.in2, " (need ", need2, "), rounding hits ", x.hits, " (expected ", round(x.nest * x.pexp; digits = 1), ", need ", lo, "), mean sigma_s ", round(x.sigma_s; sigdigits = 3), " steps, spread ", round(x.spread; sigdigits = 3), ", mean deviation ", round(x.bias; sigdigits = 3))
      end
    end
  end)() end
  return true
end

## Replacement mode (robust_mode :replacement), two corrections. (1) A fully correlated pair stays weighted: on the 3-bus net
## (lossless lines) the angle of bus 2 is carried by the two flow rows of
## line 1 alone, Pflow from and to are one function up to sign, their
## residuals are fully correlated and their normalized residuals equal. A
## gross error on one of them cannot be placed; before, both rows were
## suppressed and the state lost all their information. Now both stay at
## their sigma, the result names the pair, nothing is suppressed. (2) A
## suppression round whose re-solve does not converge falls back to the
## converged estimate before it: the net holds the converged estimate of the
## contaminated set (update_net), so the first solve from the stored state
## converges in one iteration and the re-solve with the suppressed rows
## cannot within max_iter = 1. Before, the run returned that not converged
## state; now it is converged, equal to the estimate without suppression,
## with no suppressed row and the round named in the report.
function test_state_estimation_replacement_pair_and_fallback()::Bool
  @testset "Replacement mode: correlated pair kept, fallback after a failed round" begin (function ()
    net = createTest3BusNet()
    runpf!(net, 40, 1e-10, 0; method = :rectangular)
    std = measurementStdDevs(vm = 1e-3, pinj = 1e-2, qinj = 1e-2, pflow = 1e-2, qflow = 1e-2)
    full = generateMeasurementsFromPF(net; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = false, stddev = std)
    shifted(m, k) = Measurement(typ = m.typ, value = m.value + k * m.sigma, sigma = m.sigma, branchIdx = m.branchIdx, direction = m.direction, id = m.id)

    # (1) the pair: voltages, the two flow pairs of lines 1 and 2 and two
    # reactive injections; 30 sigma on Pflow of line 1 at its from end
    keep = ["Vm_bus_1", "Vm_bus_2", "Vm_bus_3", "Pflow_branch_1_from", "Pflow_branch_1_to", "Pflow_branch_2_from", "Pflow_branch_2_to", "Qinj_bus_2", "Qinj_bus_3"]
    meas = [m for m in full if m.id in keep]
    i = findfirst(m -> m.id == "Pflow_branch_1_from", meas)
    meas[i] = shifted(meas[i], 30.0)
    rep = with_state_estimation_config(max_iter = 40, tol = 1e-6) do
      validate_measurements(net, meas)
    end
    rn(id) = only(r for r in rep.measurement_ranking if r.id == id).abs_normalized_residual
    @test rn("Pflow_branch_1_from") > 4.0 && isapprox(rn("Pflow_branch_1_from"), rn("Pflow_branch_1_to"); rtol = Sparlectra._SE_CRITICAL_PAIR_RN_RTOL)
    plain = with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = false, robust_mode = :off, topology_precheck = false) do
      runse!(net, meas)
    end
    res = with_state_estimation_config(max_iter = 40, tol = 1e-6, update_net = false, robust_mode = :replacement, k_suppress = 4.0, topology_precheck = false) do
      runse!(net, meas)
    end
    @test res.converged && res.replacementReport !== nothing
    p = only(res.replacementReport.keptPairs)
    @test Set([p.id, p.partner_id]) == Set(["Pflow_branch_1_from", "Pflow_branch_1_to"])
    @test p.correlation >= Sparlectra._SE_CRITICAL_PAIR_CORR && abs(p.rn) > 4.0
    @test meas[p.measurement_index].id == p.id && meas[p.partner_index].id == p.partner_id
    @test isempty(res.robustRows) && res.activeObjective === nothing && isempty(res.replacementReport.fallbacks)
    # nothing suppressed: the estimate and J of the plain WLS
    @test maximum(abs.(res.voltages .- plain.voltages)) < 1e-9 && isapprox(res.objectiveJ, plain.objectiveJ; rtol = 1e-9)
    # the other modes carry no report
    @test plain.replacementReport === nothing

    # (2) the fallback: the full set, 50 sigma on Qflow of line 1
    mf = copy(full)
    j = findfirst(m -> m.id == "Qflow_branch_1_from", mf)
    mf[j] = shifted(mf[j], 50.0)
    est = with_state_estimation_config(max_iter = 20, tol = 1e-5, update_net = true, robust_mode = :off, topology_precheck = false) do
      runse!(net, mf)
    end
    @test est.converged
    fb = with_logger(NullLogger()) do
      with_state_estimation_config(max_iter = 1, tol = 1e-5, flatstart = false, start_ladder = false, update_net = false, robust_mode = :replacement, k_suppress = 4.0, topology_precheck = false) do
        runse!(net, mf)
      end
    end
    @test fb.converged && fb.stopReason === :converged
    f = only(fb.replacementReport.fallbacks)
    @test f.round == 1 && f.reason === :max_iterations && f.rows >= 1
    @test isempty(fb.robustRows) && fb.activeObjective === nothing
    @test maximum(abs.(fb.voltages .- est.voltages)) < 1e-8 && isapprox(fb.objectiveJ, est.objectiveJ; rtol = 1e-8)
  end)() end
  return true
end

function run_state_estimation_tests()
  # Aggregates all state-estimation unit tests to keep coverage explicit and ordered.

"""
Observability per changer and the step from the control target (for the
automatically excluded transformers), on the gate net with a radial transformer (bus L3
on L2 over branch 5, ratio changer of 0.625 %, the truth in steps). With the
Vm row of L3 the step is estimated exactly and carries `sigma_s` from the
covariance, the rounded step lies 0 sigma away. When only the from-end
flows of branch 5 see the far side (no row at L3, no to-end flow), the
step column lies in the span of the L3 voltage states (rank test, reason
`radial_no_voltage_pin`; with the injection and to-end rows of L3 the
losses would tell the step apart): the changer keeps its transferred
step and, with a voltage controller on L3 whose target is the true
voltage, `step_from_target` gives the true step after a run with
`update_net`: the transferred step equal to the truth, no notice; three
steps off, the notice says so; a phase controller on the same
transformer ahead of the voltage controller does not hide it; without a
controller the column is empty.
"""
function test_state_estimation_tap_step_from_target()::Bool
  @testset "Tap step from the control target" begin (function ()
    step = 0.00625
    function radial(n::Int)
      net = _tap_gate_net()
      addBus!(net = net, busName = "L3", vn_kV = 10.0)
      addProsumer!(net = net, busName = "L3", type = "ENERGYCONSUMER", p = 8.0, q = 2.0)
      addPIModelTrafo!(net = net, fromBus = "L2", toBus = "L3", r_pu = 0.004, x_pu = 0.08, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
      br = net.branchVec[5]
      br.has_ratio_tap = true
      br.ratio_tap_declared = true
      br.tap_step = step
      br.tap_ratio = br.ratio / (1.0 + n * step)
      return net
    end
    truth = radial(4)
    meas = _tap_truth_meas(truth)
    l3 = 5
    vtrue = truth.nodeVec[l3]._vm_pu
    run(net, ms) = with_state_estimation_config(() -> runse!(net, ms); max_iter = 40, tol = 1e-10, update_net = true)
    # with the Vm row of L3: estimated, sigma_s from the covariance
    net = radial(0)
    setTapEstimation!(net; trafo = 5, mode = :ratio)
    t = only(run(net, meas).tapEstimates)
    @test t.status === :estimated && t.step_fixed == 4 && t.step_from_target === nothing
    @test t.sigma_s isa Float64 && 0.0 < t.sigma_s < 1.0 && t.round_distance_sigma < 1e-3
    far_side = [m for m in meas if m.busIdx != l3 && !(m.branchIdx == 5 && m.direction == :to)]
    # (1, :both, ...): a phase controller on the same transformer comes
    # first; the ratio changer still takes the voltage controller (the
    # first controller by name gave an empty column before)
    for (start, ctrl, target, far) in ((4, :ratio, 4.0, false), (1, :ratio, 4.0, true), (1, :both, 4.0, true), (1, :none, nothing, false))
      net = radial(start)
      name5 = getCompName(net.branchVec[5].comp)
      ctrl === :both && addPowerTransformerControl!(net; trafo = name5, mode = :branch_active_power, target_branch = ("L2", "L3"), p_target_mw = 8.0, control_ratio = false, control_phase = true)
      ctrl === :none || addPowerTransformerControl!(net; trafo = name5, mode = :voltage, target_bus = "L3", target_vm_pu = vtrue)
      setTapEstimation!(net; trafo = 5, mode = :ratio)
      res = run(net, far_side)
      t = only(res.tapEstimates)
      @test res.converged && t.status === :not_estimated && t.reason === :radial_no_voltage_pin && abs(t.step_model - start) < 1e-9 && t.sigma_s === nothing
      @test t.step_from_target == target
      @test occursin("more than one step", t.notice) == far
    end
  end)() end
  return true
end

  @testset "State estimation" begin (function ()
    tests = [
      ("WLS", test_state_estimation_wls_first_version),
      ("Start ladder", test_state_estimation_start_ladder),
      ("Measurement add helpers", test_state_estimation_measurement_add_helpers),
      ("Passive bus zero injection helpers", test_state_estimation_passive_bus_zero_injection_helpers),
      ("Zero injection as equality constraint", test_state_estimation_zero_injection_constraint),
      ("Bad-data diagnostics", test_state_estimation_bad_data_diagnostics),
      ("Current-magnitude measurements (ImagMeas)", test_state_estimation_imag_measurements),
      ("Shunt estimation (case A)", test_state_estimation_shunt_estimation),
      ("Shunt back-calculation (case B)", test_state_estimation_shunt_back_calculation),
      ("Link contraction", test_state_estimation_link_contraction),
      ("se_view", test_state_estimation_se_view),
      ("Robust R modification", test_state_estimation_robust_r),
      ("Replacement mode: correlated pair and fallback", test_state_estimation_replacement_pair_and_fallback),
      ("Wilson-Hilferty band test", test_state_estimation_wilson_hilferty),
      ("Diagnostics unification", test_state_estimation_diagnostics_unification),
      ("SE-to-PF chain", test_state_estimation_se_chain),
      ("Island-wise SE, parallel against serial", test_state_estimation_islands_parallel),
      ("Current-angle measurements (IaMeas)", test_state_estimation_ia_measurements),
      ("Tap fixation in rounds", test_state_estimation_tap_rounds),
      ("Ia gate cycle and stall stop", test_state_estimation_ia_gate_cycle),
      ("Tap tests on their own finite-difference step", test_state_estimation_tap_tests_own_step),
      ("Tap estimation across islands", test_state_estimation_tap_islands),
      ("Tap completion (write-back, PMU, machine trafo)", test_state_estimation_tap_completion),
      ("Tap step from the control target", test_state_estimation_tap_step_from_target),
      ("Tap estimation ladder (stages 1, 2, 4)", test_tap_estimation_ladder),
      ("Tap estimation ladder, noisy measurements (stage 3)", test_tap_estimation_ladder_noise),
    ]

    for (name, testfn) in tests
      @testset "$name" begin (function ()
        @test _se_run_quiet(testfn) == true
      end)() end
    end
  end)() end
end

# The island-wise SE on worker threads against the serial loop, alone: the
# threads profile (tools/run_gates.sh threads) repeats it with four threads.
function run_state_estimation_parallel_tests()
  @testset "State estimation, parallel against serial" begin (function ()
    @test _se_run_quiet(test_state_estimation_islands_parallel) == true
  end)() end
end
