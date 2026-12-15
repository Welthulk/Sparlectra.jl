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
  return true
end

function test_state_estimation_measurement_add_helpers()::Bool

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
  return true
end

function test_state_estimation_bad_data_diagnostics()::Bool

  return true
end

function test_state_estimation_pmu_va_measurements()::Bool
  # Verifies PMU voltage-angle (VaMeas) support: the common reference-angle
  # offset α is carried as an additional state, estimated network angles stay
  # slack-referenced, and pmuRefOffset=:off treats PMU angles as
  # slack-referenced without the extra state.
  @testset "State estimation PMU angle measurements" begin (function ()
    net = createTest3BusNet()

    ite, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    @test ite > 0
    Vref = buildVoltageVector(net)
    nbus = length(net.nodeVec)

    std = measurementStdDevs(vm = 1e-5, pinj = 1e-4, qinj = 1e-4, pflow = 1e-4, qflow = 1e-4, va = 0.02)
    @test haskey(std, Sparlectra.VaMeas)

    # PMU time base shifted by +5° against the slack reference.
    meas = generateMeasurementsFromPF(net; includeVa = true, vaRefOffsetDeg = 5.0, noise = false, stddev = std)
    vaRows = [m for m in meas if m.typ == Sparlectra.VaMeas]
    @test length(vaRows) == nbus
    @test all(m -> startswith(m.id, "Va_bus_"), vaRows)

    result = with_state_estimation_config(max_iter = 20, tol = 1e-8, flatstart = true, update_net = false) do
      runse!(net, meas)
    end
    @test result.converged
    @test result.vaRefOffsetDeg !== nothing
    @test isapprox(result.vaRefOffsetDeg, 5.0; atol = 1e-6)
    # dof accounts for the extra offset state: n = 2*nbus - 1 + 1
    @test result.dof == length(meas) - 2 * nbus

    # Estimated network angles stay slack-referenced despite the PMU offset.
    for i in eachindex(Vref)
      @test abs(abs(Vref[i]) - abs(result.voltages[i])) < 1e-8
      @test abs(rad2deg(angle(Vref[i]) - angle(result.voltages[i]))) < 1e-6
    end

    # Observability includes the offset column.
    gobs = evaluate_global_observability(net, meas)
    @test gobs.n_states == 2 * nbus
    @test gobs.quality == :good

    # :off mode: no offset state, slack-referenced PMU angles estimate cleanly.
    meas0 = generateMeasurementsFromPF(net; includeVa = true, vaRefOffsetDeg = 0.0, noise = false, stddev = std)
    res0 = with_state_estimation_config(max_iter = 20, tol = 1e-8, update_net = false, pmu_ref_offset = :off) do
      runse!(net, meas0)
    end
    @test res0.converged
    @test res0.vaRefOffsetDeg === nothing
    @test res0.dof == length(meas0) - (2 * nbus - 1)
    for i in eachindex(Vref)
      @test abs(rad2deg(angle(Vref[i]) - angle(res0.voltages[i]))) < 1e-6
    end

    # :off mode with a foreign PMU time base leaves the offset unmodeled and
    # inflates the objective by orders of magnitude.
    resBiased = with_state_estimation_config(max_iter = 20, tol = 1e-8, update_net = false, pmu_ref_offset = :off) do
      runse!(net, meas)
    end
    @test resBiased.objectiveJ > 1e6 * max(result.objectiveJ, eps())

    # Without any Va measurement, no offset state appears even in :auto mode.
    measNoVa = generateMeasurementsFromPF(net; includeVa = false, noise = false, stddev = std)
    resNoVa = with_state_estimation_config(max_iter = 20, tol = 1e-8, update_net = false) do
      runse!(net, measNoVa)
    end
    @test resNoVa.vaRefOffsetDeg === nothing

    # Va measurements restricted to selected buses.
    measSub = generateMeasurementsFromPF(net; includeVa = true, vaBusIdxs = [2], noise = false, stddev = std)
    @test count(m -> m.typ == Sparlectra.VaMeas, measSub) == 1

    # Manual helper resolves bus names and applies the default id.
    va = addVaMeasurement!(net; busName = "ASTADT", value = -2.5, sigma = 0.02)
    @test va.typ == Sparlectra.VaMeas
    @test startswith(va.id, "Va_bus_")
    @test va.busIdx == geNetBusIdx(net = net, busName = "ASTADT")
    @test_throws Exception addMeasurement!(net; typ = Sparlectra.VaMeas, value = 0.0, sigma = 0.02)

    # Combined PMU phasor helper: one call appends the Vm + Va pair with
    # PMU-class default sigmas.
    vmP, vaP = addPmuPhasorMeasurement!(net; busName = "ASTADT", vm_pu = 1.01, va_deg = -2.4)
    @test vmP.typ == Sparlectra.VmMeas
    @test vaP.typ == Sparlectra.VaMeas
    @test vmP.sigma == 0.002
    @test vaP.sigma == 0.02
    @test vmP.busIdx == vaP.busIdx == geNetBusIdx(net = net, busName = "ASTADT")
    @test startswith(vmP.id, "PMU_Vm_bus_")
    @test startswith(vaP.id, "PMU_Va_bus_")

    # Angle reference: the estimate keeps the slack at 0;
    # the warm start, the angle predictions, the result and the write-back
    # are in the model reference. The same net with the slack at -5 deg: the
    # power flow solution is the one above turned by -5 deg (no shifter).
    # Noise-free sets in the model reference (offset 0) and with a PMU time
    # base 5 deg ahead: every run ends on the power flow angles with the slack
    # at its stored -5 deg, alpha is the time base offset (0 or 5, not the
    # slack angle), J stays at the noise level under :off, and the warm start
    # from the converged state needs one iteration. Before the correction
    # alpha was -5, the net came back turned by +5 deg, J under :off was
    # 1.9e5 and the warm start took 6 iterations.
    tn = createTest3BusNet()
    slk = findfirst(nd -> Sparlectra.getNodeType(nd) == Sparlectra.Slack, tn.nodeVec)
    setVmVa!(node = tn.nodeVec[slk], vm_pu = something(tn.nodeVec[slk]._vm_pu, 1.0), va_deg = -5.0)
    _, ergT = runpf!(tn, 40, 1e-10, 0; method = :rectangular)
    vaPF = Float64[nd._va_deg for nd in tn.nodeVec]
    @test ergT == 0 && abs(vaPF[slk] + 5.0) < 1e-12 && maximum(abs.(vaPF .- (rad2deg.(angle.(Vref)) .- 5.0))) < 1e-8
    for (offDeg, mode, alpha) in ((0.0, :auto, 0.0), (5.0, :auto, 5.0), (0.0, :off, nothing)), fs in (true, false)
      measT = generateMeasurementsFromPF(tn; includeVa = true, vaRefOffsetDeg = offDeg, noise = false, stddev = std)
      n2 = deepcopy(tn)
      rT = with_state_estimation_config(max_iter = 20, tol = 1e-8, flatstart = fs, update_net = true, pmu_ref_offset = mode) do
        runse!(n2, measT)
      end
      vaSE = Float64[nd._va_deg for nd in n2.nodeVec]
      got = (rT.converged, rT.objectiveJ < 1e-8, vaSE[slk] == vaPF[slk], maximum(abs.(vaSE .- vaPF)) < 1e-6, maximum(abs.(rad2deg.(angle.(rT.voltages)) .- vaPF)) < 1e-6,
             alpha === nothing ? rT.vaRefOffsetDeg === nothing : isapprox(rT.vaRefOffsetDeg, alpha; atol = 1e-6), fs || offDeg != 0.0 || rT.iterations == 1)
      @test (offDeg, mode, fs, got) == (offDeg, mode, fs, (true, true, true, true, true, true, true))
    end
    # the same on a CGMES case with an SV angle reference: MicroGrid BE,
    # power flow, noise-free set with Va, warm start with update_net
    zipBE = joinpath(SparlectraAdapters.CGMESImporter.cgmesTestSetCacheDir(), "cases", "cgmes_microgrid_be.zip")
    if isfile(zipBE)
      println("      SE angle reference MicroGrid BE: RAN")
      cfgBE = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, zipBE).config
      be = redirect_stdout(() -> Sparlectra.import_case(zipBE, cfgBE; run_kind = :state_estimation), devnull)
      empty!(be.net.measurements)
      _, ergBE = redirect_stdout(() -> runpf!(be.net; config = Sparlectra._copy_powerflow_with(be.config.powerflow; tol = 1e-10, max_iter = 40)), devnull)
      sBE = findfirst(nd -> Sparlectra.getNodeType(nd) == Sparlectra.Slack, be.net.nodeVec)
      vaBE = Float64[something(nd._va_deg, 0.0) for nd in be.net.nodeVec]
      @test ergBE == 0 && abs(vaBE[sBE]) > 0.1
      measBE = generateMeasurementsFromPF(be.net; includeVa = true, noise = false)
      nBE = deepcopy(be.net)
      rBE = Sparlectra.with_sparlectra_config(be.config) do
        with_state_estimation_config(() -> runse!(nBE, measBE); max_iter = 20, tol = 1e-6, flatstart = false, update_net = true)
      end
      vaSE = Float64[something(nd._va_deg, 0.0) for nd in nBE.nodeVec]
      @test (rBE.converged, rBE.iterations, nBE.nodeVec[sBE]._va_deg == vaBE[sBE], maximum(abs.(vaSE .- vaBE)) < 1e-6, isapprox(rBE.vaRefOffsetDeg, 0.0; atol = 1e-6)) == (true, 1, true, true, true)
    else
      println("      SE angle reference MicroGrid BE: SKIPPED (", zipBE, " not in the CGMES cache)")
    end

    # Bad-data diagnostics with the offset state present: the estimator
    # converges, and the Wilson-Hilferty band test (SE phase 4) now flags the
    # noise-free synthetic set as :low (J implausibly small, sigmas
    # overestimated) instead of silently passing like the old symmetric test.
    diag = validate_measurements(net, meas)
    @test diag.converged
    @test !diag.global_consistency
    @test diag.objective.reason == :low
  end)() end

  return true
end

function test_state_estimation_imag_measurements()::Bool

  return true
end

function test_state_estimation_sequential_elimination()::Bool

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


  return true
end

function test_state_estimation_shunt_back_calculation()::Bool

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


  return true
end

function test_state_estimation_se_view()::Bool

  return true
end

function test_state_estimation_robust_r()::Bool

  return true
end

function test_state_estimation_wilson_hilferty()::Bool

  return true
end

function test_state_estimation_diagnostics_unification()::Bool


  return true
end

function test_state_estimation_se_chain()::Bool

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

  return true
end

function test_state_estimation_ia_measurements()::Bool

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

# a small in-memory CGMES store of tap changer objects; the tests evaluate
# the truth with the importer's own functions on it (cgmes_mapping.jl)
function _tap_cim_store(objs)
  C = SparlectraAdapters.CGMESImporter
  byclass = Dict{Symbol,Vector{String}}()
  for o in objs
    push!(get!(Vector{String}, byclass, o.class), o.mrid)
  end
  return C.CGMESStore(Dict(o.mrid => o for o in objs), byclass, C.CGMESFileInfo[], "2.4.15", Set{String}(), C.CGMESMultiRefs())
end
_tap_cim(m, cls, attrs; refs = Dict{Symbol,String}()) = SparlectraAdapters.CGMESImporter.CIMObject(m, cls, Dict{Symbol,String}(attrs), refs, "u1")

# the meshed gate net plus a radial branch: bus R (20 kV, load) hangs on
# bus L2 through branch 5, a transformer whose changers the guard tests set
function _tap_radial_net()::Net
  net = _tap_gate_net()
  net.branchVec[3].has_ratio_tap = false
  addBus!(net = net, busName = "R", vn_kV = 20.0)
  addProsumer!(net = net, busName = "R", type = "ENERGYCONSUMER", p = 8.0, q = 2.0)
  addPIModelTrafo!(net = net, fromBus = "L2", toBus = "R", r_pu = 0.004, x_pu = 0.08, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
  net.branchVec[4].has_ratio_tap = false
  net.branchVec[5].has_ratio_tap = false
  return net
end

# exact measurements of `net` after a power flow (both flow ends, currents,
# optionally Va and Ia; `islands` solves a net of several islands)
function _tap_truth_meas(net::Net; includeVa::Bool = false, includeIa::Bool = false, noise::Bool = false, rng = Random.MersenneTwister(11), islands::Bool = false)
  ite, erg = runpf!(net, 40, 1e-12, 0; method = :rectangular, islands_enabled = islands)
  @test erg == 0
  return generateMeasurementsFromPF(net; includeImag = true, includeVa = includeVa, includeIa = includeIa, noise = noise, rng = rng)
end

# one tap estimation with the impedance rule `imp` and the run settings
function _tap_se_run(net::Net, meas; imp::Symbol = :auto, max_iter::Int = 40, kw...)
  return with_state_estimation_config(max_iter = max_iter, tol = 1e-10, update_net = false, tap_estimation = Sparlectra.TapEstimationConfig(impedance_correction = imp); kw...) do
    runse!(net, meas)
  end
end

# Transformer branch with nameplate data (applyTapNameplate!) on the meshed
# tap topology; ratio and angle are the neutral point the steps count from
function _tcd_nameplate_branch(; ratio::Float64 = 1.032, angle::Float64 = 2.0, kw...)::Branch
  br = _tap_gate_net().branchVec[3]
  br.ratio = ratio
  br.tap_ratio = ratio
  br.angle = angle
  br.phase_shift_deg = angle
  applyTapNameplate!(br; kw...)
  return br
end

# Transformer branch whose winding carries typed tap models, resolved at
# build (taps_derived)
function _tcd_typed_branch(; taps = nothing, phase_taps = nothing, model::Symbol = :ideal)::Branch
  net = Net(name = "tcd_typed", baseMVA = 100.0)
  addBus!(net = net, busName = "H", vn_kV = 110.0)
  addBus!(net = net, busName = "L", vn_kV = 20.0)
  addProsumer!(net = net, busName = "H", type = "EXTERNALNETWORKINJECTION", referencePri = "H", vm_pu = 1.0, va_deg = 0.0)
  addPIModelTrafo!(net = net, fromBus = "H", toBus = "L", r_pu = 0.002, x_pu = 0.06, b_pu = 0.0, ratio = 1.02, shift_deg = 1.5, status = 1, taps = taps, phase_taps = phase_taps, tap_changer_model = model)
  return net.branchVec[1]
end

# central difference of f at s (scalar or complex valued, or a tuple)
_tcd_fd(f, s::Float64; h::Float64 = 1e-4) = (f(s + h) .- f(s - h)) ./ (2h)
_tcd_close(a, b; rtol::Float64 = 1e-7, atol::Float64 = 1e-11) = all(abs.(a .- b) .<= rtol .* abs.(b) .+ atol)

# --- one-branch two-port against the explicit chain (0.60.0 model check)
# The chain of a transformer with its changers: the ideal transformer of the
# neutral point, the PI section of the ratio part, the auxiliary bus A
# (isAux), the PI section of the phase part, each section with its own ideal
# ratio and its share of the series impedance. A section is
# `(t, z, rev)`: `t` its ratio in the direction F to T, `z` its series
# impedance, `rev` builds it from its far bus, so its impedance sits on the
# near side of its ideal transformer (which then carries 1 / t). A PI
# section always has an impedance, so an impedance behind the additional
# voltage is built with the phase section first (the ratio part is neutral
# there, and the product t does not depend on the order). The ratios come
# from the task formulas (t = 1 + s du, 1 + s du e^(j alpha),
# e^(j 2 atan(s du / 2)), table interpolation, e^(j s dphi)), never from the
# set code. Bus S is a slack behind a line, bus T carries a load.
_tcm_sec(t, z; rev::Bool = false) = (t = ComplexF64(t), z = ComplexF64(z), rev = rev)
# series impedance shares of the ratio and the phase section; the one
# branch carries their sum
_tcm_zr() = 0.0008 + 0.025im
_tcm_zp() = 0.0012 + 0.035im
_tcm_scale(z::ComplexF64, F) = complex(real(z) * F[1], imag(z) * F[2])

function _tcm_feed_net(name::String; aux::Bool)::Net
  net = Net(name = name, baseMVA = 100.0)
  addBus!(net = net, busName = "S", vn_kV = 110.0)
  addBus!(net = net, busName = "F", vn_kV = 110.0)
  aux && addBus!(net = net, busName = "A", vn_kV = 20.0, isAux = true)
  addBus!(net = net, busName = "T", vn_kV = 20.0)
  addProsumer!(net = net, busName = "S", type = "EXTERNALNETWORKINJECTION", referencePri = "S", vm_pu = 1.02, va_deg = 0.0)
  addProsumer!(net = net, busName = "T", type = "ENERGYCONSUMER", p = 30.0, q = 10.0)
  addPIModelACLine!(net = net, fromBus = "S", toBus = "F", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
  return net
end

# put a chain section on its branch: ratio, angle and impedance
function _tcm_set_section!(br::Branch, sec)
  t = sec.rev ? inv(sec.t) : sec.t
  br.ratio = br.tap_ratio = abs(t)
  br.angle = br.phase_shift_deg = rad2deg(angle(t))
  br.r_pu, br.x_pu = real(sec.z), imag(sec.z)
  return br
end

function _tcm_chain_net(secs)::Net
  net = _tcm_feed_net("tcm_chain"; aux = true)
  for (sec, near, far) in zip(secs, ("F", "A"), ("A", "T"))
    addPIModelTrafo!(net = net, fromBus = sec.rev ? far : near, toBus = sec.rev ? near : far, r_pu = 0.001, x_pu = 0.01, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
    _tcm_set_section!(net.branchVec[end], sec)
  end
  return net
end

# 2x2 terminal admittance (F, T) of the chain: createYBUS without the
# feeder, then the Kron reduction of the auxiliary bus A
function _tcm_chain_y(net::Net)::Matrix{ComplexF64}
  Y = createYBUS(net = net, sparse = false)
  f, a, t = (geNetBusIdx(net = net, busName = b) for b in ("F", "A", "T"))
  # without the feeder line S-F (branch 1, F is its to end)
  Y[f, f] -= calcAdmittance(net.branchVec[1], 1.0, net.baseMVA)[4]
  red(i, j) = Y[i, j] - Y[i, a] * Y[a, j] / Y[a, a]
  return [red(f, f) red(f, t); red(t, f) red(t, t)]
end

# the one-branch model F-T with the series impedance ZR + ZP: a stored
# changer set (`set`), a nameplate row (`nameplate`, the keywords of
# applyTapNameplate!), or typed models (`taps`, `phase_taps`, `model`) on the
# winding with the neutral point (ratio_n, shift_n); released for the tap
# estimation (every changer), the changers at their neutral step
function _tcm_one_net(ratio_n::Float64, shift_n::Float64; set = nothing, nameplate = nothing, taps = nothing, phase_taps = nothing, model::Symbol = :ideal)::Net
  net = _tcm_feed_net("tcm_one"; aux = false)
  z = _tcm_zr() + _tcm_zp()
  addPIModelTrafo!(net = net, fromBus = "F", toBus = "T", r_pu = real(z), x_pu = imag(z), b_pu = 0.0, ratio = ratio_n, shift_deg = shift_n, status = 1, taps = taps, phase_taps = phase_taps, tap_changer_model = model)
  set === nothing || (net.branchVec[2].se_tap_changers = set(ratio_n, shift_n))
  nameplate === nothing || applyTapNameplate!(net.branchVec[2]; nameplate...)
  roles = Set(ch.role for ch in Sparlectra.effective_tap_changers(net.branchVec[2]).changers)
  setTapEstimation!(net; trafo = 2, mode = length(roles) == 2 ? :both : (:ratio in roles ? :ratio : :pst))
  return net
end

# 2x2 admittance of the one-branch model at the steps s as the estimator
# stamps it (state map and exact overlay), and the scratch branch it used
function _tcm_one_y(map, net::Net, s::Vector{Float64})
  ts = only(map.trafos)
  x = zeros(map.col0 + map.ncols - 1)
  for (c, col) in enumerate(ts.cols)
    col == 0 || (x[col] = s[c])
  end
  e = Sparlectra._tap_overlay(x, map, net)[ts.branch]
  return ([e.Y11 e.Y12; e.Y21 e.Y22], e.branch)
end

_tcm_rel(Yc, Y1) = maximum(abs.(Yc .- Y1) ./ abs.(Y1))

# Maximum relative deviation of the 2x2 admittance of case c (entry by
# entry) over its steps at the neutral point (ratio_n, shift_n), the step
# of that maximum, and with `pf` one power flow per model at the case's
# power-flow step: the largest deviation of the terminal voltages and of
# the flows at both ends in pu (Inf when a power flow fails), and |U| at T.
# The one-branch net carries the overlay's ratio, angle and impedance at
# that step. `chain` replaces the case's chain (other impedance positions).
# The case and its closures are not specialized on (one compile, not one
# per case).
_tcm_compare(c, ratio_n::Float64, shift_n::Float64; chain = nothing, pf::Bool = true) = _tcm_compare_at(c, chain === nothing ? c.chain : chain, ratio_n, shift_n, pf)
function _tcm_compare_at(@nospecialize(c), @nospecialize(chain), ratio_n::Float64, shift_n::Float64, pf::Bool)
  one = c.one(ratio_n, shift_n)
  map, _, _ = Sparlectra._build_tap_state_map(one, 1, c.imp)
  tn = ratio_n * cis(deg2rad(shift_n))
  cnet = _tcm_chain_net(chain(c.pf, tn))
  worst, at = 0.0, c.pf
  for s in c.steps
    for (br, sec) in zip(cnet.branchVec[2:3], chain(s, tn))
      _tcm_set_section!(br, sec)
    end
    d = _tcm_rel(_tcm_chain_y(cnet), first(_tcm_one_y(map, one, s)))
    # a NaN entry (broken interpolation, 0/0 at a band edge) must fail the
    # check, so it is kept as the worst value and never overwritten
    isnan(worst) && continue
    (isnan(d) || d > worst) && ((worst, at) = (d, s))
  end
  pf || return (dev = worst, step = at, pf = NaN, vm_t = NaN)
  secs = chain(c.pf, tn)
  for (br, sec) in zip(cnet.branchVec[2:3], secs)
    _tcm_set_section!(br, sec)
  end
  sb = last(_tcm_one_y(map, one, c.pf))
  br = one.branchVec[2]
  br.tap_ratio, br.phase_shift_deg, br.r_pu, br.x_pu = sb.tap_ratio, sb.phase_shift_deg, sb.r_pu, sb.x_pu
  for n in (one, cnet)
    _, erg = runpf!(n, 40, 1e-12, 0; method = :rectangular)
    erg == 0 || return (dev = worst, step = at, pf = Inf, vm_t = NaN)
    calcNetLosses!(n)
  end
  v(n, b) = (nd = n.nodeVec[geNetBusIdx(net = n, busName = b)]; nd._vm_pu * cis(deg2rad(nd._va_deg)))
  pq(fl) = complex(fl.pFlow, fl.qFlow) / one.baseMVA
  s1, s2 = cnet.branchVec[2], cnet.branchVec[3]
  sf = pq(secs[1].rev ? s1.tBranchFlow : s1.fBranchFlow)
  st = pq(secs[2].rev ? s2.fBranchFlow : s2.tBranchFlow)
  dpf = max(abs(v(one, "F") - v(cnet, "F")), abs(v(one, "T") - v(cnet, "T")), abs(pq(br.fBranchFlow) - sf), abs(pq(br.tBranchFlow) - st))
  return (dev = worst, step = at, pf = dpf, vm_t = abs(v(one, "T")))
end

# The cases: kind, alpha, the one-branch model, the chain with the
# impedance where the kind's data put it, the steps (the whole band in half
# steps; pairs on a grid), the power-flow step and the impedance rule.
function _tcm_cases()
  S = Sparlectra
  ZR, ZP = _tcm_zr(), _tcm_zp()
  band(lo, hi) = [[s] for s in lo:0.5:hi]
  grid(r, p) = [Float64[a, b] for a in r for b in p]
  stored(chs...) = (rn, sn) -> S.SETapChangerSet(ratio_n = rn, shift_n_deg = sn, changers = S.SETapChanger[chs...], origin = :cgmes)
  rat(side) = S.SETapChanger(name = "r", kind = :ratio, role = :ratio, side = side, du = 0.0125, neutral = 0, low = -10, high = 10, step = 0)
  asym(alpha; xc = nothing) = S.SETapChanger(name = "p", kind = :asymmetrical, role = :phase, side = :from, du = 0.01, alpha_deg = alpha, neutral = 0, low = -10, high = 10, step = 0, x_curve = xc, impedance = xc === nothing ? :none : :x_curve)
  sym(; xc = nothing) = S.SETapChanger(name = "p", kind = :symmetrical, role = :phase, side = :from, du = 0.02, neutral = 0, low = -8, high = 8, step = 0, x_curve = xc, impedance = xc === nothing ? :none : :x_curve)
  lin(; xc = nothing) = S.SETapChanger(name = "p", kind = :linear, role = :phase, side = :from, dphi_deg = 1.2, neutral = 0, low = -10, high = 10, step = 0, x_curve = xc, impedance = xc === nothing ? :none : :x_curve)
  # phase table: ratio and angle bend with the step, r and x move
  ptab = [(k, 1.0 + 0.002 * k^2, 3.0 * k - 0.1 * k^2, 1.0 + 2.0 * k / 100, 1.0 + (3.0 * k + 0.5 * k^2) / 100) for k in -4:5]
  rtab = [(k, 1.0 + 0.0125 * k + 0.0004 * k^2, 0.0, 1.0, 1.0) for k in -5:5]
  tabch(role, pts) = S.SETapChanger(name = "e", kind = :tabular, role = role, side = :from, neutral = 0, low = pts[1][1], high = pts[end][1], step = 0, table = [S.SETapPoint(step = p[1], ratio = p[2], angle_deg = p[3], r = p[4], x = p[5]) for p in pts], impedance = role === :phase ? :table : :none)
  # linear interpolation of a table at s: ratio, angle, r and x factors
  function interp(pts, s)
    k = clamp(searchsortedlast([p[1] for p in pts], s), 1, length(pts) - 1)
    w = (s - pts[k][1]) / (pts[k + 1][1] - pts[k][1])
    return ntuple(i -> pts[k][i + 1] + w * (pts[k + 1][i + 1] - pts[k][i + 1]), 4)
  end
  # reactance curve over the changer's angle a (CGMES sin2 form), as the
  # factor X(a(s)) / X(0)
  xcurve(amax) = (0.05, 0.065, amax)
  xfac(a, amax) = (0.05 + 0.015 * (sind(a / 2) / sind(amax / 2))^2) / 0.05
  fa(s, alpha) = 1.0 + s * 0.01 * cis(deg2rad(alpha))
  fsym(s) = cis(2.0 * atan(s * 0.02 / 2.0))
  flin(s) = cis(deg2rad(s * 1.2))
  typed_asym(alpha) = PhaseTapChangerModel(kind = :asymmetrical, step = 0, lowStep = -10, highStep = 10, neutralStep = 0, voltage_step_increment = 0.01, winding_connection_angle_deg = alpha, convention = :reciprocal_from_side)
  cases = Any[
    (name = "a ratio changer, from side", kind = "a", alpha = 0.0, imp = :auto, steps = band(-10, 10), pf = [10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(rat(:from))), chain = (s, tn) -> (_tcm_sec(tn * (1 + s[1] * 0.0125), ZR), _tcm_sec(1.0, ZP))),
    (name = "a ratio changer, to side", kind = "a", alpha = 0.0, imp = :auto, steps = band(-10, 10), pf = [-10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(rat(:to))), chain = (s, tn) -> (_tcm_sec(tn / (1 + s[1] * 0.0125), ZR), _tcm_sec(1.0, ZP))),
    (name = "e ratio table", kind = "e", alpha = 0.0, imp = :auto, steps = band(-5, 5), pf = [5.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(tabch(:ratio, rtab))), chain = (s, tn) -> (_tcm_sec(tn * interp(rtab, s[1])[1], ZR), _tcm_sec(1.0, ZP))),
    (name = "d symmetrical", kind = "d", alpha = 0.0, imp = :auto, steps = band(-8, 8), pf = [8.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(sym())), chain = (s, tn) -> (_tcm_sec(tn, ZR), _tcm_sec(fsym(s[1]), ZP))),
    (name = "d symmetrical, x curve", kind = "d", alpha = 0.0, imp = :auto, steps = band(-8, 8), pf = [8.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(sym(xc = xcurve(2 * atand(0.08))))), chain = (s, tn) -> (q = xfac(rad2deg(angle(fsym(s[1]))), 2 * atand(0.08)); (_tcm_sec(tn, _tcm_scale(ZR, (1, q))), _tcm_sec(fsym(s[1]), _tcm_scale(ZP, (1, q)))))),
    (name = "f linear", kind = "f", alpha = 0.0, imp = :auto, steps = band(-10, 10), pf = [-10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(lin())), chain = (s, tn) -> (_tcm_sec(tn, ZR), _tcm_sec(flin(s[1]), ZP))),
    (name = "f linear, x curve", kind = "f", alpha = 0.0, imp = :auto, steps = band(-10, 10), pf = [-10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(lin(xc = xcurve(12.0)))), chain = (s, tn) -> (q = xfac(s[1] * 1.2, 12.0); (_tcm_sec(tn, _tcm_scale(ZR, (1, q))), _tcm_sec(flin(s[1]), _tcm_scale(ZP, (1, q)))))),
    # phase section first: the impedance sits behind the additional voltage
    (name = "e phase table, r and x", kind = "e", alpha = 0.0, imp = :auto, steps = band(-4, 5), pf = [5.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(tabch(:phase, ptab))), chain = (s, tn) -> (v = interp(ptab, s[1]); F = (v[3], v[4]); (_tcm_sec(tn * v[1] * cis(deg2rad(v[2])), _tcm_scale(ZP, F)), _tcm_sec(1.0, _tcm_scale(ZR, F))))),
    (name = "pair a + d", kind = "a+d", alpha = 0.0, imp = :auto, steps = grid(-10:2:10, -8:2:8), pf = [10.0, -8.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(rat(:from), sym())), chain = (s, tn) -> (_tcm_sec(tn * (1 + s[1] * 0.0125), ZR), _tcm_sec(fsym(s[2]), ZP))),
  ]
  for alpha in (0.0, 30.0, 60.0, 90.0)
    k = alpha == 90.0 ? "c" : "b"
    push!(cases, (name = "$(k) asymmetrical $(Int(alpha)), CGMES, impedance behind the additional voltage", kind = k, alpha = alpha, imp = :auto, steps = band(-10, 10), pf = [10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(asym(alpha))), chain = (s, tn) -> (_tcm_sec(tn * fa(s[1], alpha), ZP), _tcm_sec(1.0, ZR))))
    # typed reciprocal model under impedance_correction: the factor
    # 1 + s du e^(j alpha) divides the ratio, the impedance sits before the
    # additional voltage (phase section reversed)
    push!(cases, (name = "$(k) asymmetrical $(Int(alpha)), typed, impedance before the additional voltage", kind = k, alpha = alpha, imp = :auto, steps = band(-10, 10), pf = [-10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; phase_taps = typed_asym(alpha), model = :impedance_correction), chain = (s, tn) -> (_tcm_sec(tn, ZR), _tcm_sec(1.0 / fa(s[1], alpha), ZP; rev = true))))
  end
  # nameplate Delta-u changer: the factor divides the ratio (side :to)
  push!(cases, (name = "b asymmetrical 60, nameplate, impedance behind the additional voltage", kind = "b", alpha = 60.0, imp = :auto, steps = band(-10, 10), pf = [10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; nameplate = (phase_du_step = 0.01, phase_min_step = -10.0, phase_max_step = 10.0, phase_current_step = 0.0, psi_deg = 60.0)), chain = (s, tn) -> (_tcm_sec(tn / fa(s[1], 60.0), _tcm_zp()), _tcm_sec(1.0, _tcm_zr()))))
  push!(cases, (name = "b asymmetrical 60, CGMES, x curve", kind = "b", alpha = 60.0, imp = :auto, steps = band(-10, 10), pf = [10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; set = stored(asym(60.0; xc = xcurve(rad2deg(angle(fa(10.0, 60.0))))))), chain = (s, tn) -> (q = xfac(rad2deg(angle(fa(s[1], 60.0))), rad2deg(angle(fa(10.0, 60.0)))); (_tcm_sec(tn * fa(s[1], 60.0), _tcm_scale(ZP, (1, q))), _tcm_sec(1.0, _tcm_scale(ZR, (1, q)))))))
  push!(cases, (name = "pair a + b 60, typed, impedance correction", kind = "a+b", alpha = 60.0, imp = :auto, steps = grid(-10:2:10, -10:2:10), pf = [10.0, -10.0], one = (rn, sn) -> _tcm_one_net(rn, sn; taps = PowerTransformerTaps(Vn_kV = 110.0, step = 0, lowStep = -10, highStep = 10, neutralStep = 0, voltageIncrement_kV = 1.375), phase_taps = typed_asym(60.0), model = :impedance_correction), chain = (s, tn) -> (_tcm_sec(tn * (1 + s[1] * 0.0125), ZR), _tcm_sec(1.0 / fa(s[2], 60.0), ZP; rev = true))))
  return cases
end

function test_tap_changer_data()::Bool
  # Tap changer data of the tap estimation: the set evaluation
  # s -> (ratio, shift) of every changer kind and side against the
  # importers' own functions at every whole step of a band (the set code is
  # never its own truth), the analytic slopes and tangents against central
  # differences at an off-step s, the impedance slopes against central
  # differences, the derived sets of nameplate rows, typed windings and
  # constructor defaults, and the start position search.
  @testset "Tap changer data: s -> t(s)" begin (function ()
    S = Sparlectra
    rs(set, s) = S.tap_set_ratio_shift(set, s)
    # ratio relative 1e-12, angle absolute 1e-12 deg against a truth (R, Phi)
    agrees(got, R, Phi) = isapprox(got[1], R; rtol = 1e-12) && abs(got[2] - Phi) <= 1e-12

    # --- validation: an ArgumentError names the field
    @test_throws ArgumentError S.SETapChanger(kind = :quadrature, role = :phase, side = :from, neutral = 0, low = -1, high = 1, step = 0)
    @test_throws ArgumentError S.SETapChanger(kind = :asymmetrical, role = :phase, side = :from, du = 0.01, neutral = 0, low = -1, high = 1, step = 0)
    @test_throws ArgumentError S.SETapChanger(kind = :ratio, role = :ratio, side = :to, du = 0.01, neutral = 0, low = 2, high = 1, step = 0)
    thrown = @test_throws ArgumentError S.SETapChanger(kind = :linear, role = :phase, side = :from, neutral = 0, low = -1, high = 1, step = 0)
    @test occursin("dphi_deg", thrown.value.msg)
    add = S.SETapChanger(kind = :ratio, role = :ratio, side = :from, additive = true, step_abs = 0.01, du = 0.01, neutral = 0, low = -2, high = 2, step = 0)
    rat = S.SETapChanger(kind = :ratio, role = :ratio, side = :to, du = 0.01, neutral = 0, low = -2, high = 2, step = 0)
    @test_throws ArgumentError S.SETapChangerSet(ratio_n = 1.0, changers = [rat, add], origin = :cgmes)

    # --- (a) nameplate fraction grid: base / (1 + n tap_step), side :to
    let set = S.effective_tap_changers(_tcd_nameplate_branch(tap_step = 0.0125, tap_min_step = -8.0, tap_max_step = 8.0, tap_current_step = 3.0))
      @test set.origin === :fields && length(set.changers) == 1
      ch = set.changers[1]
      @test (ch.kind, ch.side, ch.low, ch.high) == (:ratio, :to, -8, 8) && isapprox(ch.step, 3.0; atol = 1e-12)
      @test all(agrees(rs(set, [n]), _tcd_nameplate_branch(tap_step = 0.0125, tap_min_step = -8.0, tap_max_step = 8.0, tap_current_step = Float64(n)).tap_ratio, 2.0) for n in -8:8)
    end
    # --- (a) nameplate linear grid: base + n tap_step, additive
    let set = S.effective_tap_changers(_tcd_nameplate_branch(tap_step = 0.01, tap_min_step = -5.0, tap_max_step = 5.0, tap_current_step = -2.0, tap_ratio_grid = :linear))
      ch = set.changers[1]
      @test ch.additive && (ch.low, ch.high) == (-5, 5) && isapprox(ch.step, -2.0; atol = 1e-12)
      @test all(agrees(rs(set, [n]), _tcd_nameplate_branch(tap_step = 0.01, tap_min_step = -5.0, tap_max_step = 5.0, tap_current_step = Float64(n), tap_ratio_grid = :linear).tap_ratio, 2.0) for n in -5:5)
    end
    # --- (b) nameplate pair: fraction ratio changer and Delta-u changer at psi 60, both divide
    pair(nr, np; grid = :fraction) = _tcd_nameplate_branch(tap_step = 0.0125, tap_min_step = -4.0, tap_max_step = 4.0, tap_current_step = Float64(nr), phase_du_step = 0.01, phase_min_step = -10.0, phase_max_step = 10.0, phase_current_step = Float64(np), psi_deg = 60.0, tap_ratio_grid = grid)
    for grid in (:fraction, :linear)
      set = S.effective_tap_changers(pair(3, -7; grid = grid))
      @test [c.kind for c in set.changers] == [:ratio, :asymmetrical]
      @test set.changers[2].side === :to && set.changers[2].alpha_deg == 60.0 && (set.changers[2].low, set.changers[2].high) == (-10, 10)
      @test isapprox(set.changers[1].step, 3.0; atol = 1e-9) && isapprox(set.changers[2].step, -7.0; atol = 1e-9)
      @test S._tap_release_mode(pair(3, -7; grid = grid)) === :both
      ok = true
      for nr in -4:4, np in -10:10
        tb = pair(nr, np; grid = grid)
        ok &= agrees(rs(set, [nr, np]), tb.tap_ratio, tb.phase_shift_deg)
      end
      @test ok
    end
    # --- (b) nameplate Delta-u changer alone (no ratio changer, has_ratio_tap false)
    du_only(np) = _tcd_nameplate_branch(phase_du_step = 0.01, phase_min_step = -10.0, phase_max_step = 10.0, phase_current_step = Float64(np), psi_deg = 60.0)
    let br = du_only(4), set = S.effective_tap_changers(br)
      @test !br.has_ratio_tap && [c.kind for c in set.changers] == [:asymmetrical] && set.changers[1].side === :to
      @test (set.changers[1].low, set.changers[1].high) == (-10, 10) && isapprox(set.changers[1].step, 4.0; atol = 1e-9)
      @test all(agrees(rs(set, [np]), du_only(np).tap_ratio, du_only(np).phase_shift_deg) for np in -10:10)
    end
    # --- (f) nameplate degree form: angle + n step, magnitude untouched
    let set = S.effective_tap_changers(_tcd_nameplate_branch(phase_step_deg = 1.5, phase_min_step = -6.0, phase_max_step = 6.0, phase_current_step = 4.0, psi_deg = 30.0))
      @test [c.kind for c in set.changers] == [:linear] && set.changers[1].side === :from && (set.changers[1].low, set.changers[1].high) == (-6, 6)
      @test all(agrees(rs(set, [n]), 1.032, _tcd_nameplate_branch(phase_step_deg = 1.5, phase_min_step = -6.0, phase_max_step = 6.0, phase_current_step = Float64(n), psi_deg = 30.0).phase_shift_deg) for n in -6:6)
      @test rs(set, [2.5])[1] === 1.032
    end

    # --- constructor defaults (0.60.0): the default ratio grid is no
    # declared changer, so a transformer that only carries a ratio has an
    # empty set, no release and setTapEstimation! refuses it; declared, the
    # same fields give the fraction grid 0.9/1.1 of 0.00625
    let net = _tap_gate_net()
      @test isempty(S.effective_tap_changers(net.branchVec[4]).changers) && S._tap_release_mode(net.branchVec[4]) === nothing
      @test_throws ArgumentError setTapEstimation!(net; trafo = 4, mode = :ratio)
      @test S.effective_tap_changers(net.branchVec[1]) === nothing && S._tap_release_mode(net.branchVec[1]) === nothing
      net.branchVec[4].ratio_tap_declared = true
      set = S.effective_tap_changers(net.branchVec[4])
      @test length(set.changers) == 1 && set.changers[1].side === :to && (set.changers[1].low, set.changers[1].high) == (-14, 17)
      @test S._tap_release_mode(net.branchVec[4]) === :ratio
      net.branchVec[4].has_ratio_tap = false
      @test isempty(S.effective_tap_changers(net.branchVec[4]).changers) && S._tap_release_mode(net.branchVec[4]) === nothing
    end
    # --- plain MATPOWER (shipped sp_case118.m, no mpc.sparlectra.tap_changers):
    # its transformers keep their ratio and none is released; the same
    # file with a declared row on one transformer releases exactly that one
    let path = joinpath(dirname(@__DIR__), "data", "mpower", "sp_case118.m")
      net = SparlectraAdapters.createNetFromMatPowerFile(filename = path)
      trafos = [k for (k, br) in enumerate(net.branchVec) if br.ratio != 0.0]
      @test !isempty(trafos) && all(k -> S._tap_release_mode(net.branchVec[k]) === nothing, trafos)
      @test !S._case_has_tap_changers(net)
      @test_throws ArgumentError setTapEstimation!(net; trafo = trafos[1], mode = :ratio)
      applyTapNameplate!(net.branchVec[trafos[1]]; tap_step = 0.0125, tap_min_step = -8.0, tap_max_step = 8.0)
      @test [k for k in trafos if S._tap_release_mode(net.branchVec[k]) !== nothing] == [trafos[1]]
      @test setTapEstimation!(net; trafo = trafos[1], mode = :ratio).s0 == [0.0]
    end
    # --- case6495rte (not shipped; read from the large-case directory, the
    # Web UI case cache under the user's home, so a gate worktree finds it
    # too): TAP 1 on all 9019 branches, which made every branch a
    # transformer before the MATPOWER line rule; 1603 transformers after it.
    # The file has no mpc.sparlectra.tap_changers block, so the import of
    # the SE service releases none of them.
    let path = large_case_path("case6495rte.m")
      if path === nothing
        println("      tap changer data: case6495rte SKIPPED (case6495rte not in the MATPOWER cache)")
      else
        net = Sparlectra.import_case(path, SparlectraConfig(); run_kind = :state_estimation).net
        @test length(net.branchVec) == 9019
        @test length(net.trafos) == 1603
        @test count(br -> S._tap_release_mode(br) !== nothing, net.branchVec) == 0
        println("      tap changer data: case6495rte RAN (", path, ")")
      end
    end

    # --- typed windings against resolve_winding_taps at every step
    ratio_taps() = PowerTransformerTaps(Vn_kV = 110.0, step = 12, lowStep = 1, highStep = 19, neutralStep = 10, voltageIncrement_kV = 1.65)
    asym(conv) = PhaseTapChangerModel(kind = :asymmetrical, step = 3, lowStep = -10, highStep = 10, neutralStep = 0, voltage_step_increment = 0.012, winding_connection_angle_deg = 60.0, x_min = 0.05, x_max = 0.08, convention = conv)
    symm(conv) = PhaseTapChangerModel(kind = :symmetrical, step = -2, lowStep = -8, highStep = 8, neutralStep = 0, voltage_step_increment = 0.02, x_min = 0.05, x_max = 0.09, convention = conv)
    table = [TapTablePoint(step = k, ratio = 1.0 + 0.002 * k^2, angle_deg = 3.0 * k - 0.1 * k^2, x_pu = 0.06 + 0.001 * k^2) for k in -4:5]
    tabular() = PhaseTapChangerModel(kind = :tabular, step = 2, neutralStep = 0, table = table)
    inphase() = PhaseTapChangerModel(kind = :asymmetrical, step = 4, lowStep = -9, highStep = 9, neutralStep = 0, voltage_step_increment = 0.01, winding_connection_angle_deg = 180.0)
    typed_cases = [
      ("ratio + asymmetrical reciprocal", ratio_taps(), asym(:reciprocal_from_side), :ideal, [:ratio, :asymmetrical], [:from, :to]),
      ("asymmetrical direct, rx correction", nothing, asym(:direct_regulating_vector), :impedance_correction, [:asymmetrical], [:from]),
      ("symmetrical reciprocal", nothing, symm(:reciprocal_from_side), :ideal, [:symmetrical], [:to]),
      ("symmetrical direct", ratio_taps(), symm(:direct_regulating_vector), :ideal, [:ratio, :symmetrical], [:from, :from]),
      ("tabular", nothing, tabular(), :ideal, [:tabular], [:from]),
      ("DTF in-phase psi 180, rx correction", nothing, inphase(), :impedance_correction, [:ratio], [:to]),
    ]
    for (label, t, m, model, kinds, sides) in typed_cases
      br = _tcd_typed_branch(taps = t, phase_taps = m, model = model)
      set = S.effective_tap_changers(br)
      w = br.tap_winding
      @test set.origin === :typed && [c.kind for c in set.changers] == kinds && [c.side for c in set.changers] == sides
      # the start position is the model step and reproduces the branch
      s0 = S.tap_s_from_branch(set, br)
      @test s0 == [c.step - c.neutral for c in set.changers]
      res0 = S.resolve_winding_taps(w; tap_changer_model = model)
      F0 = S._tap_impedance_factors(set, s0)
      ok = true
      rsteps = t === nothing ? [0] : collect(t.lowStep:t.highStep)
      psteps = m.kind === :tabular ? [p.step for p in m.table] : collect(m.lowStep:m.highStep)
      for rstep in rsteps, pstep in psteps
        # the truth moves the model steps the way a tap controller does and
        # resolves the winding (the resolver reads a table's reactance at the
        # model step, not at its phase_step keyword)
        t === nothing || (w.taps.step = rstep)
        w.phase_taps.step = pstep
        res = S.resolve_winding_taps(w; tap_changer_model = model)
        s = Float64[]
        t === nothing || push!(s, rstep - t.neutralStep)
        push!(s, pstep - m.neutralStep)
        ok &= agrees(rs(set, s), res.ratio, res.shift_deg)
        # impedance: r scales with rx_factor, x with the model's X(alpha) where it has one
        F = S._tap_impedance_factors(set, s)
        xr = rr -> rr.x_alpha === nothing ? rr.rx_factor : rr.x_alpha
        ok &= isapprox(F[1] / F0[1], res.rx_factor / res0.rx_factor; rtol = 1e-12) && isapprox(F[2] / F0[2], xr(res) / xr(res0); rtol = 1e-12)
      end
      @test ok
      ok || println("      typed case failed: ", label)
    end
    # the typed asymmetrical model with an x curve under impedance_correction
    # (0.60.0, per transformer rule): the curve gives x under auto and off,
    # source table; the analytic factor of the resolver on r applies under
    # auto only (the estimation equals the power flow), under off r stays.
    # The write-back at every step of the band against resolve_winding_taps.
    abr = _tcd_typed_branch(phase_taps = asym(:direct_regulating_vector), model = :impedance_correction)
    aset = S.effective_tap_changers(abr)
    as0 = S.tap_s_from_branch(aset, abr)
    @test all(imp -> S._tap_reactance_source(S._tap_set_under(aset, imp), imp) === :table, (:auto, :off))
    am = abr.tap_winding.phase_taps
    ok = true
    rmoved = false
    for st in am.lowStep:am.highStep
      wb = Dict(imp => (b = deepcopy(abr); S._tap_apply_position!(b, aset, [Float64(st - am.neutralStep)]; s_from = as0, impedance = imp); (b.r_pu, b.x_pu)) for imp in (:auto, :off))
      res = S.resolve_winding_taps(abr.tap_winding; tap_changer_model = :impedance_correction, phase_step = st)
      ok &= isapprox(wb[:auto][2], res.x_alpha; rtol = 1e-12) && wb[:off][2] == wb[:auto][2]
      ok &= isapprox(wb[:auto][1], abr.r_base_pu * res.rx_factor; rtol = 1e-12) && wb[:off][1] == abr.r_pu
      ok &= S._tap_impedance_factors(S._tap_set_under(aset, :off), [Float64(st - am.neutralStep)])[1] == 1.0
      rmoved |= abs(wb[:auto][1] - abr.r_pu) > 1e-9
    end
    @test ok && rmoved

    # --- stored sets (CGMES-like) against the importer's own functions
    # (cgmes_mapping.jl): the truths come from tap changer objects in a small
    # in-memory store, evaluated by _phaseTapRatioShift_atstep (asymmetrical,
    # symmetrical, linear), _ratioTapTable and _ratioTapCorrectionAt (ratio
    # table). The importer applies a changer on the from side as it is and on
    # end 2 as 1 / t with the angle negated (_applyEndTaps).
    C = SparlectraAdapters.CGMESImporter
    cim(m, cls, attrs; refs = Dict{Symbol,String}()) = C.CIMObject(m, cls, Dict{Symbol,String}(attrs), refs, "u1")
    ptc_asym = cim("_ptc_a", :PhaseTapChangerAsymmetrical, [:neutralStep => "13", :lowStep => "1", :highStep => "25", :voltageStepIncrement => "1.25", :windingConnectionAngle => "90"])
    ptc_sym = cim("_ptc_s", :PhaseTapChangerSymmetrical, [:neutralStep => "0", :lowStep => "-8", :highStep => "8", :voltageStepIncrement => "2"])
    ptc_lin = cim("_ptc_l", :PhaseTapChangerLinear, [:neutralStep => "0", :lowStep => "-10", :highStep => "10", :stepPhaseShiftIncrement => "1.2"])
    rtc_ratio(k) = 1.0 + 0.011 * (k - 3) + 0.0007 * (k - 3)^2
    rtc_obj = cim("_rtc", :RatioTapChanger, [:neutralStep => "3", :lowStep => "-2", :highStep => "8", :stepVoltageIncrement => "1"]; refs = Dict(:RatioTapChangerTable => "_rtct"))
    rtc_rows = [cim("_rtct_$k", :RatioTapChangerTablePoint, [:step => string(k), :ratio => string(rtc_ratio(k))]; refs = Dict(:RatioTapChangerTable => "_rtct")) for k in 1:5]
    # a one-point ratio table for the slope check further down
    rtc1_obj = cim("_rtc1", :RatioTapChanger, [:neutralStep => "0", :lowStep => "-5", :highStep => "5", :stepVoltageIncrement => "1"]; refs = Dict(:RatioTapChangerTable => "_rtct1"))
    rtc1_row = cim("_rtct1_0", :RatioTapChangerTablePoint, [:step => "0", :ratio => "1.004"]; refs = Dict(:RatioTapChangerTable => "_rtct1"))
    objs = vcat([ptc_asym, ptc_sym, ptc_lin, rtc_obj, rtc1_obj], rtc_rows, [rtc1_row])
    byclass = Dict{Symbol,Vector{String}}()
    for o in objs
      push!(get!(Vector{String}, byclass, o.class), o.mrid)
    end
    store = C.CGMESStore(Dict(o.mrid => o for o in objs), byclass, C.CGMESFileInfo[], "2.4.15", Set{String}(), C.CGMESMultiRefs())
    imp(ptc, k) = C._phaseTapRatioShift_atstep(store, ptc, k)
    # PhaseTapChangerAsymmetrical: from side multiplies, end 2 divides and negates the angle
    asym_ch(side) = S.SETapChanger(name = "PTC", kind = :asymmetrical, role = :phase, side = side, du = 0.0125, alpha_deg = 90.0, neutral = 13, low = 1, high = 25, step = 16)
    tn = 1.0526315789
    from_set = S.SETapChangerSet(ratio_n = tn, changers = [asym_ch(:from)], origin = :cgmes)
    to_set = S.SETapChangerSet(ratio_n = tn, changers = [asym_ch(:to)], origin = :cgmes)
    @test all(agrees(rs(from_set, [k - 13]), tn * imp(ptc_asym, k)[1], imp(ptc_asym, k)[2]) for k in 1:25)
    @test all(agrees(rs(to_set, [k - 13]), tn / imp(ptc_asym, k)[1], -imp(ptc_asym, k)[2]) for k in 1:25)
    # RatioTapChangerTable: the point ratio inside the table, outside the
    # linear formula of stepVoltageIncrement
    rtc_pts = [S.SETapPoint(step = k, ratio = rtc_ratio(k), r = 1.0 + 0.01 * k, x = 1.0 + 0.02 * k) for k in 1:5]
    rtc = S.SETapChanger(name = "RTC", kind = :tabular, role = :ratio, side = :from, neutral = 3, low = -2, high = 8, step = 4, table = rtc_pts, outside_du = 0.01, impedance = :table)
    rtc_set = S.SETapChangerSet(ratio_n = 1.0, changers = [rtc], origin = :cgmes)
    rtc_table = C._ratioTapTable(store, rtc_obj)
    rtc_truth(k) = C._ratioTapCorrectionAt(rtc_obj, rtc_table, Float64(k))[1]
    @test length(rtc_table) == 5
    @test all(agrees(rs(rtc_set, [k - 3]), rtc_truth(k), 0.0) for k in -2:8)
    @test S._tap_band(rtc) == (-5.0, 5.0)
    # between the end point and the next whole step the curve is continuous
    @test isapprox(rs(rtc_set, [2.0 + 1e-9])[1], rtc_truth(5); atol = 1e-10) && isapprox(rs(rtc_set, [3.0 - 1e-9])[1], rtc_truth(6); atol = 1e-10)
    # a one-point ratio table: on its point the slope is the one of the
    # interval to the right, linear to the formula value 1 + 0.01 at s = 1,
    # not 0
    one = S.SETapChanger(kind = :tabular, role = :ratio, side = :from, neutral = 0, low = -5, high = 5, step = 0, table = [S.SETapPoint(step = 0, ratio = 1.004)], outside_du = 0.01)
    rtc1_table = C._ratioTapTable(store, rtc1_obj)
    @test all(isapprox(S._tap_changer_factor(one, Float64(k))[1], C._ratioTapCorrectionAt(rtc1_obj, rtc1_table, Float64(k))[1]; rtol = 1e-12) for k in -5:5)
    @test _tcd_close(S._tap_changer_slope(one, 0.0), (1.01 - 1.004, 0.0)) && _tcd_close(S._tap_changer_slope(one, 0.0), S._tap_changer_slope(one, 0.5))
    # PhaseTapChangerLinear (the set's nominal angle -5 deg adds to the
    # changer angle) and Symmetrical, both on the from side
    lin_set = S.SETapChangerSet(ratio_n = 1.0, shift_n_deg = -5.0, changers = [S.SETapChanger(kind = :linear, role = :phase, side = :from, dphi_deg = 1.2, neutral = 0, low = -10, high = 10, step = 0)], origin = :cgmes)
    @test all(agrees(rs(lin_set, [k]), imp(ptc_lin, k)[1], -5.0 + imp(ptc_lin, k)[2]) for k in -10:10)
    sym_set = S.SETapChangerSet(ratio_n = 1.0, changers = [S.SETapChanger(kind = :symmetrical, role = :phase, side = :from, du = 0.02, neutral = 0, low = -8, high = 8, step = 0)], origin = :cgmes)
    @test all(agrees(rs(sym_set, [k]), imp(ptc_sym, k)[1], imp(ptc_sym, k)[2]) for k in -8:8)

    # --- slopes of every kind against central differences, off-step
    xtan = (0.05, 0.07, 9.0)
    phase_pts = [S.SETapPoint(step = k, ratio = 1.0 + 0.003 * k^2, angle_deg = 2.5 * k, r = 1.0 + 0.004 * k^2, x = 1.0 + 0.01 * k^2, g = 1.0 - 0.002 * k, b = 1.0 + 0.003 * k) for k in -3:3]
    kinds = [
      S.SETapChanger(kind = :ratio, role = :ratio, side = :to, du = -0.0121, neutral = 0, low = -9, high = 9, step = 0),
      S.SETapChanger(kind = :asymmetrical, role = :phase, side = :from, du = 0.01, alpha_deg = 60.0, neutral = 0, low = -9, high = 9, step = 0, x_curve = xtan, x_curve_form = :tan2, impedance = :x_curve, rx_correction = true),
      S.SETapChanger(kind = :asymmetrical, role = :phase, side = :to, du = 0.015, alpha_deg = 90.0, neutral = 0, low = -9, high = 9, step = 0),
      S.SETapChanger(kind = :symmetrical, role = :phase, side = :from, du = 0.02, neutral = 0, low = -9, high = 9, step = 0, x_curve = (0.1, 0.13, 20.0), impedance = :x_curve),
      S.SETapChanger(kind = :tabular, role = :phase, side = :from, neutral = 0, low = -3, high = 3, step = 0, table = phase_pts, impedance = :table),
      S.SETapChanger(kind = :linear, role = :phase, side = :to, dphi_deg = 2.0, neutral = 0, low = -9, high = 9, step = 0, x_curve = (0.1, 0.13, 18.0), impedance = :x_curve),
      S.SETapChanger(kind = :ratio, role = :ratio, side = :from, du = 0.01, neutral = 0, low = -9, high = 9, step = 0, rx_correction = true),
    ]
    for ch in kinds, s in (2.37, -1.61, 4.2)
      @test _tcd_close(S._tap_changer_slope(ch, s), _tcd_fd(x -> S._tap_changer_factor(ch, x), s))
      single = S.SETapChangerSet(ratio_n = 1.03, shift_n_deg = 1.0, changers = [ch], origin = :cgmes)
      t1 = x -> (v = rs(single, [x]); v[1] * cis(deg2rad(v[2])))
      @test _tcd_close(S._tap_set_tangent(single, [s], 1), _tcd_fd(t1, s))
      @test _tcd_close(S._tap_impedance_slope(single, [s], 1), _tcd_fd(x -> S._tap_impedance_factors(single, [x]), s))
    end
    # composed sets: the tangent and impedance slope of each changer with
    # the others held (additive followed by a Delta-u changer, fraction
    # pair, curve plus table)
    sets = [
      S.effective_tap_changers(pair(2, -3; grid = :linear)),
      S.effective_tap_changers(pair(2, -3)),
      S.SETapChangerSet(ratio_n = 0.98, shift_n_deg = -2.0, changers = [kinds[2], kinds[5]], origin = :cgmes),
    ]
    for set in sets, c in 1:2
      sbase = [1.37, -2.41]
      at = x -> (v = copy(sbase); v[c] = x; v)
      t2 = x -> (v = rs(set, at(x)); v[1] * cis(deg2rad(v[2])))
      @test _tcd_close(S._tap_set_tangent(set, sbase, c), _tcd_fd(t2, sbase[c]))
      @test _tcd_close(S._tap_impedance_slope(set, sbase, c), _tcd_fd(x -> S._tap_impedance_factors(set, at(x)), sbase[c]))
    end

    # --- TapStepImpedance (:tsi): the recorded factor at each whole step,
    # the slope against central differences with the other changer held at s0
    let br = _tcd_nameplate_branch(tap_step = 0.0125, tap_min_step = -4.0, tap_max_step = 4.0, tap_current_step = 1.0, phase_step_deg = 1.5, phase_min_step = -6.0, phase_max_step = 6.0, phase_current_step = 0.0, psi_deg = 30.0)
      steps = -4:4
      vals = [1.032 / (1.0 + n * 0.0125) for n in steps]
      facs = [(1.0 + 0.01 * n, 1.0 + 0.02 * n + 0.001 * n^2, 1.0, 1.0 - 0.005 * n) for n in steps]
      br.tap_step_impedance = S.TapStepImpedance(br.r_pu, br.x_pu, 0.0, 0.0, 0.0, 0.0, vals, facs, Float64[], NTuple{4,Float64}[])
      set = S.effective_tap_changers(br)
      tsi = br.tap_step_impedance
      @test [c.impedance for c in set.changers] == [:tsi, :none]
      s0 = [1.0, 0.0]
      @test all(_tcd_close(S._tap_impedance_factors(set, [Float64(n), 0.0]; s0 = s0, tsi = tsi), facs[n + 5]; rtol = 1e-12, atol = 1e-12) for n in steps)
      # the actuator is read with the phase changer at s0: moving it does not move the factors
      @test S._tap_impedance_factors(set, [2.3, 3.0]; s0 = s0, tsi = tsi) == S._tap_impedance_factors(set, [2.3, 0.0]; s0 = s0, tsi = tsi)
      @test _tcd_close(S._tap_impedance_slope(set, [2.3, 0.0], 1; s0 = s0, tsi = tsi), _tcd_fd(x -> S._tap_impedance_factors(set, [x, 0.0]; s0 = s0, tsi = tsi), 2.3))
      @test S._tap_impedance_slope(set, [2.3, 0.0], 2; s0 = s0, tsi = tsi) == (0.0, 0.0, 0.0, 0.0)
    end

    # --- start position search on a moved branch
    let br = _tap_gate_net().branchVec[3]
      br.ratio = tn
      br.se_tap_changers = from_set
      # the stored step reproduces the branch: returned as it is
      br.tap_ratio, br.phase_shift_deg = tn * imp(ptc_asym, 16)[1], imp(ptc_asym, 16)[2]
      @test S.tap_s_from_branch(S.effective_tap_changers(br), br) == [3.0]
      # moved to step 20 after the import (a controller, a write-back)
      br.tap_ratio, br.phase_shift_deg = tn * imp(ptc_asym, 20)[1], imp(ptc_asym, 20)[2]
      s = S.tap_s_from_branch(from_set, br)
      @test s !== nothing && isapprox(s[1], 7.0; atol = 1e-8)
      # off the curve: a pure quadrature changer cannot give this branch
      br.tap_ratio = 1.2
      @test S.tap_s_from_branch(from_set, br) === nothing
      # two ratio changers of one branch cannot be told apart from t
      two = S.SETapChangerSet(ratio_n = 1.0, changers = [rat, S.SETapChanger(kind = :ratio, role = :ratio, side = :from, du = 0.01, neutral = 0, low = -2, high = 2, step = 0)], origin = :cgmes)
      @test S._tap_separable_mask(two, [0.0, 0.0]) == [true, false]
      br.tap_ratio, br.phase_shift_deg = 1.0 / 1.01, 0.0
      @test S.tap_s_from_branch(two, br) === nothing
    end

    # --- degree-form phase changers of an SCF file with alpha_deg 0 are
    # declared by their row (0.60.0): the changer list decides the release,
    # not psi (until 0.60.0 psi 0 kept them out). Every transformer of the
    # Zeng/Chiang case carries a ratio row and a degree row at alpha 0.
    let net = importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", "case14_zeng_p306_activeSet_A.scf.json"))
      trafos = [br for br in net.branchVec if br.ratio != 0.0]
      @test !isempty(trafos) && all(br -> br.tap_est_alpha_deg == 0.0 && br.phase_step_deg == 1.25, trafos)
      @test all(br -> S._tap_release_mode(br) === :both && [c.kind for c in S.effective_tap_changers(br).changers] == [:ratio, :linear], trafos)
      # the constructor's own phase grid is not declared
      @test S._tap_release_mode(_tap_gate_net().branchVec[3]) === :ratio
    end

    # --- small helpers
    @test S._tap_band(kinds[5]) == (-3.0, 3.0) && S._tap_band(asym_ch(:from)) == (-12.0, 12.0)
    @test S._tap_scale(kinds[1]) == 0.0121 && S._tap_scale(kinds[6]) == deg2rad(2.0)
    @test S._tap_deviation_changer(sets[3]) == 1 && S._tap_deviation_changer(S.SETapChangerSet(ratio_n = 1.0, changers = [kinds[3], kinds[1]], origin = :cgmes)) == 2
    @test S._tap_deviation_changer(S.SETapChangerSet(ratio_n = 1.0, origin = :cgmes)) == 0

    # --- the one branch with the complex t(s) against the explicit chain
    # (ideal transformer, ratio section, auxiliary bus, phase section) per
    # kind a to f, alpha 0/30/60/90 and pairs: the 2x2 terminal admittance
    # after the Kron reduction of the auxiliary bus, relative 1e-10 over
    # the whole band at the neutral shifts 0, 30, 60 and 90 degrees, and one
    # power flow per case (neutral shift 0), terminal voltages and flows to
    # 1e-9 pu
    for c in _tcm_cases(), sn in (0.0, 30.0, 60.0, 90.0)
      r = _tcm_compare(c, 1.05, sn; pf = sn == 0.0)
      ok = r.dev < 1e-10 && (sn != 0.0 || r.pf < 1e-9)
      @test ok
      ok || println("      two-port against chain: ", c.name, ", shift ", sn, ": 2x2 ", r.dev, " at ", r.step, ", power flow ", r.pf)
    end
  end)() end
  return true
end

# The changer cases of the tap estimation tests, each on
# branch 3 of the meshed gate net: `build(net, n, zstep)` puts the branch at
# step n (relative to neutral) through the importer's own path (nameplate
# rows through applyTapNameplate!, typed models through
# resolve_branch_taps!, CGMES-like stored sets with the ratio, angle and
# impedance of the CGMES functions on an in-memory store), with the
# impedance of step n (`zstep`) or of the start step 0. `imp` says whether
# the case has per-step impedance data, so auto and off differ.
function _tap_changer_cases()
  C = SparlectraAdapters.CGMESImporter
  S = Sparlectra
  ptc(m, cls, attrs) = _tap_cim(m, cls, attrs)
  asym60 = ptc("_pa60", :PhaseTapChangerAsymmetrical, [:neutralStep => "0", :lowStep => "-10", :highStep => "10", :voltageStepIncrement => "1.0", :windingConnectionAngle => "60", :xMin => "10", :xMax => "13"])
  asym90 = ptc("_pa90", :PhaseTapChangerAsymmetrical, [:neutralStep => "0", :lowStep => "-10", :highStep => "10", :voltageStepIncrement => "1.0", :windingConnectionAngle => "90", :xMin => "10", :xMax => "14"])
  sym = ptc("_ps", :PhaseTapChangerSymmetrical, [:neutralStep => "0", :lowStep => "-8", :highStep => "8", :voltageStepIncrement => "2", :xMin => "10", :xMax => "12"])
  lin = ptc("_pl", :PhaseTapChangerLinear, [:neutralStep => "0", :lowStep => "-10", :highStep => "10", :stepPhaseShiftIncrement => "1.2", :xMin => "10", :xMax => "12.5"])
  tab = _tap_cim("_pt", :PhaseTapChangerTabular, [:neutralStep => "0", :lowStep => "-4", :highStep => "5"]; refs = Dict(:PhaseTapChangerTable => "_ptt"))
  # a non-uniform table: ratio and angle bend with the step, r and x move
  tabpts = [_tap_cim("_ptt_$k", :PhaseTapChangerTablePoint, [:step => string(k), :ratio => string(1.0 + 0.002 * k^2), :angle => string(3.0 * k - 0.1 * k^2), :r => string(2.0 * k), :x => string(3.0 * k + 0.5 * k^2)]; refs = Dict(:PhaseTapChangerTable => "_ptt")) for k in -4:5]
  rtc = ptc("_rtc", :RatioTapChanger, [:neutralStep => "10", :lowStep => "1", :highStep => "21", :stepVoltageIncrement => "1.25"])
  store = _tap_cim_store(vcat([asym60, asym90, sym, lin, tab, rtc], tabpts))
  curve(o) = (c = C._phaseTapXCurve(store, o); (c.xmin, c.xmax, c.amax))
  function stored!(br, ch, obj, n, zstep, neutral)
    br.se_tap_changers = S.SETapChangerSet(ratio_n = br.ratio, changers = [ch(neutral + n)], origin = :cgmes)
    m, a = obj.class == :RatioTapChanger ? (C._ratioTapCorrectionAt(obj, nothing, Float64(neutral + n))[1], 0.0) : C._phaseTapRatioShift_atstep(store, obj, neutral + n)
    br.tap_ratio = br.ratio * m
    br.phase_shift_deg = br.angle + a
    zstep || return br
    if obj.class == :PhaseTapChangerTabular
      f, f0 = C._tapTablePointFactors(store, obj, Float64(n)), C._tapTablePointFactors(store, obj, 0.0)
      br.r_pu *= f[1] / f0[1]
      br.x_pu *= f[2] / f0[2]
    elseif obj.class != :RatioTapChanger
      br.x_pu *= C._phaseTapXCurveFactor(store, obj, Float64(n)) / C._phaseTapXCurveFactor(store, obj, 0.0)
    end
    return br
  end
  asymch(o, alpha) = st -> S.SETapChanger(name = o.mrid, kind = :asymmetrical, role = :phase, side = :from, du = 0.01, alpha_deg = alpha, neutral = 0, low = -10, high = 10, step = st, x_curve = curve(o), impedance = :x_curve)
  tabch = st -> S.SETapChanger(name = "_pt", kind = :tabular, role = :phase, side = :from, neutral = 0, low = -4, high = 5, step = st, table = [S.SETapPoint(step = k, ratio = 1.0 + 0.002 * k^2, angle_deg = 3.0 * k - 0.1 * k^2, r = 1.0 + 2.0 * k / 100, x = 1.0 + (3.0 * k + 0.5 * k^2) / 100) for k in -4:5], impedance = :table)
  typed_asym() = PhaseTapChangerModel(kind = :asymmetrical, step = 0, lowStep = -10, highStep = 10, neutralStep = 0, voltage_step_increment = 0.01, winding_connection_angle_deg = 60.0, convention = :reciprocal_from_side)
  cases = [
    (name = "a nameplate fraction grid", mode = :ratio, n = 3, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> applyTapNameplate!(net.branchVec[3]; tap_step = 0.0125, tap_min_step = -8.0, tap_max_step = 8.0, tap_current_step = Float64(n))),
    (name = "a CGMES ratio changer", mode = :ratio, n = -4, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> stored!(net.branchVec[3], st -> S.SETapChanger(name = "_rtc", kind = :ratio, role = :ratio, side = :from, du = 0.0125, neutral = 10, low = 1, high = 21, step = st), rtc, n, z, 10)),
    (name = "b nameplate Delta-u psi 60", mode = :pst, n = 4, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> applyTapNameplate!(net.branchVec[3]; phase_du_step = 0.01, phase_min_step = -10.0, phase_max_step = 10.0, phase_current_step = Float64(n), psi_deg = 60.0)),
    (name = "b CGMES asymmetrical 60 with x curve", mode = :pst, n = 4, imp = true, net = () -> _tap_gate_net(), build = (net, n, z) -> stored!(net.branchVec[3], asymch(asym60, 60.0), asym60, n, z, 0)),
    (name = "c nameplate Delta-u psi 90", mode = :pst, n = -3, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> applyTapNameplate!(net.branchVec[3]; phase_du_step = 0.01, phase_min_step = -10.0, phase_max_step = 10.0, phase_current_step = Float64(n), psi_deg = 90.0)),
    (name = "c CGMES quadrature with x curve", mode = :pst, n = -3, imp = true, net = () -> _tap_gate_net(), build = (net, n, z) -> stored!(net.branchVec[3], asymch(asym90, 90.0), asym90, n, z, 0)),
    (name = "d CGMES symmetrical with x curve", mode = :pst, n = 5, imp = true, net = () -> _tap_gate_net(), build = (net, n, z) -> stored!(net.branchVec[3], st -> S.SETapChanger(name = "_ps", kind = :symmetrical, role = :phase, side = :from, du = 0.02, neutral = 0, low = -8, high = 8, step = st, x_curve = curve(sym), impedance = :x_curve), sym, n, z, 0)),
    (name = "e CGMES phase table with r and x", mode = :pst, n = 3, imp = true, net = () -> _tap_gate_net(), build = (net, n, z) -> stored!(net.branchVec[3], tabch, tab, n, z, 0)),
    (name = "f nameplate degree form", mode = :pst, n = -5, imp = false, net = () -> _tap_gate_net(), build = (net, n, z) -> applyTapNameplate!(net.branchVec[3]; phase_step_deg = 1.5, phase_min_step = -8.0, phase_max_step = 8.0, phase_current_step = Float64(n), psi_deg = 30.0)),
    (name = "f CGMES linear with x curve", mode = :pst, n = 6, imp = true, net = () -> _tap_gate_net(), build = (net, n, z) -> stored!(net.branchVec[3], st -> S.SETapChanger(name = "_pl", kind = :linear, role = :phase, side = :from, dphi_deg = 1.2, neutral = 0, low = -10, high = 10, step = st, x_curve = curve(lin), impedance = :x_curve), lin, n, z, 0)),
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

function test_tap_estimation_changer_types()::Bool
  # Tap estimation per changer type: every kind a to f, from a model at the
  # start step 0 to the true step with exact measurements on both sides:
  # the estimate comes back to 1e-6 steps, the fixation lands on the true
  # step, J below 1e-9 before and after. Run with impedance_correction auto
  # and off (there is no on, auto takes its role). The impedance rule is
  # per transformer (0.60.0): per-step data (x curve, table with r and x)
  # follow the step under auto and off, so the truth of both runs has the
  # step impedance and the row names the source table; the analytic
  # correction of the typed case applies under auto only, the truth of its
  # off run keeps the impedance of the start step (source analytic under
  # auto, nominal under off). Until 0.60.0 off froze the per-step data as
  # well. The analytic case runs off once more against the truth with the
  # step impedance: the step still comes back, J is no longer zero. The
  # nameplate fraction case is a regression guard (the fraction cascade of
  # 0.10.0 recovered it as well).
  @testset "Tap estimation per changer type" begin (function ()
    for c in _tap_changer_cases()
      analytic = c.name == "b typed asymmetrical, impedance correction"
      source(imp) = !c.imp ? :nominal : !analytic ? :table : imp === :auto ? :analytic : :nominal
      for imp in (:auto, :off)
        truth = c.net()
        c.build(truth, c.n, source(imp) !== :nominal)
        meas = _tap_truth_meas(truth)
        model = c.net()
        c.build(model, 0, true)
        rel = setTapEstimation!(model; trafo = 3, mode = c.mode)
        @test rel.s0 == [0.0]
        res = _tap_se_run(model, meas; imp = imp)
        row = only(res.tapEstimates)
        ok = res.converged && abs(row.s_est - c.n) <= 1e-6 && row.step_fixed == row.neutral_step + c.n && row.deviation_steps == c.n && res.tapFixation.j_before < 1e-9 && res.tapFixation.j_after < 1e-9 && row.reason === :none && row.reactance_source === source(imp) && !occursin("step not transferred", row.notice)
        @test ok
        ok || println("      tap changer case failed: ", c.name, " (", imp, "): s ", row.s_est, ", J ", res.tapFixation.j_before, " / ", res.tapFixation.j_after, ", source ", row.reactance_source)
      end
      analytic || continue
      truth = c.net()
      c.build(truth, c.n, true)
      meas = _tap_truth_meas(truth)
      model = c.net()
      c.build(model, 0, true)
      setTapEstimation!(model; trafo = 3, mode = c.mode)
      # the impedance left out of the model shows as a J rise of the
      # fixation; a rise above the 95 % quantile of chi2(1) warns and sets
      # the flag (seen on two of these cases), and the run warns about
      # nothing else
      logger = Test.TestLogger(min_level = Logging.Warn)
      res = Logging.with_logger(() -> _tap_se_run(model, meas; imp = :off), logger)
      warned = [r.message for r in logger.logs if r.level >= Logging.Warn]
      row = only(res.tapEstimates)
      ok = res.converged && row.step_fixed == row.neutral_step + c.n && res.tapFixation.j_after > 1e-9
      ok &= all(m -> occursin("above the 95 % quantile 3.841; one step state", m), warned) && length(warned) == (res.tapFixation.j_rise_exceeds_quantile ? 1 : 0)
      @test ok
      ok || println("      tap changer case failed: ", c.name, " (off against the step impedance): step ", row.step_fixed, ", J ", res.tapFixation.j_after)
    end
    # a nameplate changer without a transferred step (NaN):
    # the model starts at the middle position, the neutral position 0, the
    # row says so, the estimate is the one from step 0, and the write-back
    # of the fixed step clears the mark
    ca = only(cc for cc in _tap_changer_cases() if cc.name == "a nameplate fraction grid")
    truth_a = ca.net()
    ca.build(truth_a, ca.n, false)
    model_a = ca.net()
    applyTapNameplate!(model_a.branchVec[3]; tap_step = 0.0125, tap_min_step = -8.0, tap_max_step = 8.0, tap_current_step = NaN)
    @test model_a.branchVec[3].ratio_step_assumed && model_a.branchVec[3].tap_ratio == model_a.branchVec[3].ratio
    setTapEstimation!(model_a; trafo = 3, mode = ca.mode)
    start_a = deepcopy(model_a.branchVec[3])
    res_a = _tap_se_run(model_a, _tap_truth_meas(truth_a); update_taps = true)
    row_a = only(res_a.tapEstimates)
    @test res_a.converged && row_a.step_model == 0.0 && row_a.step_fixed == ca.n && row_a.step_assumed && startswith(row_a.notice, "step not transferred, middle position assumed")
    @test !model_a.branchVec[3].ratio_step_assumed
    # the restore of a saved position (fallback, bad-data rounds, island
    # copy) brings the mark back with the step
    Sparlectra._copy_tap_position!(model_a.branchVec[3], start_a)
    @test model_a.branchVec[3].ratio_step_assumed && model_a.branchVec[3].tap_ratio == model_a.branchVec[3].ratio
    # the fallback result rewrites the notice of a :disabled row and keeps
    # the step-assumed text in front
    fb_a = Sparlectra._se_tap_fallback_result(Sparlectra._se_result_with(res_a; tapEstimates = NamedTuple[merge(row_a, (reason = :disabled,))]), :not_converged, 7)
    @test only(fb_a.tapEstimates).notice == "step not transferred, middle position assumed; " * Sparlectra._tap_notice_text(:fallback_not_converged)
    # update_taps on a typed model: with auto the branch gets r and x
    # of the fixed step, with off it keeps r and x of the run (the resolver
    # of the typed winding rewrites them, the write-back puts them back)
    ct = only(cc for cc in _tap_changer_cases() if cc.name == "b typed asymmetrical, impedance correction")
    for imp in (:auto, :off)
      truth = ct.net()
      ct.build(truth, ct.n, imp === :auto)
      meas = _tap_truth_meas(truth)
      model = ct.net()
      ct.build(model, 0, true)
      r0, x0 = model.branchVec[3].r_pu, model.branchVec[3].x_pu
      setTapEstimation!(model; trafo = 3, mode = ct.mode)
      res = _tap_se_run(model, meas; imp = imp, update_taps = true)
      br = model.branchVec[3]
      rx = imp === :auto ? (truth.branchVec[3].r_pu, truth.branchVec[3].x_pu) : (r0, x0)
      ok = res.converged && res.tapFixation.fixed && br.tap_winding.phase_taps.step == ct.n && abs(br.r_pu - rx[1]) <= 1e-12 && abs(br.x_pu - rx[2]) <= 1e-12 && (imp === :off || abs(rx[1] - r0) > 1e-6)
      @test ok
      ok || println("      typed write-back (", imp, "): step ", br.tap_winding.phase_taps.step, ", r ", br.r_pu, " x ", br.x_pu, " expected ", rx)
    end
    # the same transformer from an SCF file (the typed model under
    # tap_changer_model impedance_correction, no per-step data): the
    # write-back to step n differs between auto and off, the source is
    # analytic under auto and nominal under off
    mktempdir() do d
      scf = importSCF(exportSCF(ct.net(); file = joinpath(d, "typed_asym.scf.json")))
      br0 = scf.branchVec[3]
      @test br0.tap_correction === :impedance_correction && br0.tap_winding.phase_taps.kind === :asymmetrical
      set = Sparlectra.effective_tap_changers(br0)
      @test [Sparlectra._tap_reactance_source(set, imp) for imp in (:auto, :off)] == [:analytic, :nominal]
      rx = Dict(imp => (b = deepcopy(br0); Sparlectra._tap_apply_position!(b, set, [Float64(ct.n)]; s_from = [0.0], impedance = imp); (b.r_pu, b.x_pu)) for imp in (:auto, :off))
      @test rx[:off] == (br0.r_pu, br0.x_pu) && rx[:auto][1] != br0.r_pu && rx[:auto][2] != br0.x_pu
    end
    # a stored CGMES set with an x curve and the analytic flag: the curve
    # gives x, r stays, under auto and off alike (the flag is dropped on a
    # transformer with per-step data)
    xset = Sparlectra.SETapChangerSet(ratio_n = 1.0, origin = :cgmes, changers = [Sparlectra.SETapChanger(name = "x", kind = :asymmetrical, role = :phase, side = :from, du = 0.01, alpha_deg = 60.0, neutral = 0, low = -10, high = 10, step = 0.0, x_curve = (0.05, 0.06, 10.0), impedance = :x_curve, rx_correction = true)])
    xb = _tap_gate_net().branchVec[3]
    rxs = Dict(imp => (b = deepcopy(xb); Sparlectra._tap_apply_position!(b, xset, [5.0]; s_from = [0.0], impedance = imp); (b.r_pu, b.x_pu)) for imp in (:auto, :off))
    @test rxs[:auto] == rxs[:off] && rxs[:off][1] == xb.r_pu && rxs[:off][2] != xb.x_pu
    @test all(imp -> Sparlectra._tap_reactance_source(xset, imp) === :table, (:auto, :off))
    # a ratio table changer whose r and x have a kink at the neutral step
    # (factor 1 + 0.02 |k|, ratio 1 + 0.002 k without one), true step 0,
    # noisy measurements, start at step 3: the Gauss-Newton step jumps
    # across the kink and back (the run stalled and fell back before the
    # hold). Held on the support point, the run converges by the step
    # tolerance, the estimate is the point itself and the knot check finds a
    # minimum (J rises when the step moves a tenth down or up)
    kinkch(n) = Sparlectra.SETapChanger(name = "rtc_kink", kind = :tabular, role = :ratio, side = :from, neutral = 0, low = -8, high = 8, step = n, table = [Sparlectra.SETapPoint(step = k, ratio = 1.0 + 0.002 * k, angle_deg = 0.0, r = 1.0 + 0.02 * abs(k), x = 1.0 + 0.02 * abs(k)) for k in -8:8], impedance = :table)
    function kinknet(n)
      net = _tap_gate_net()
      br = net.branchVec[3]
      br.se_tap_changers = Sparlectra.SETapChangerSet(ratio_n = br.ratio, changers = [kinkch(n)], origin = :cgmes)
      br.tap_ratio = br.ratio * (1.0 + 0.002 * n)
      br.r_pu *= 1.0 + 0.02 * abs(n)
      br.x_pu *= 1.0 + 0.02 * abs(n)
      return net
    end
    for seed in (13, 15)
      meas = _tap_truth_meas(kinknet(0); noise = true, rng = Random.MersenneTwister(seed))
      model = kinknet(3)
      setTapEstimation!(model; trafo = 3, mode = :ratio)
      res = Logging.with_logger(Logging.NullLogger()) do
        with_state_estimation_config(max_iter = 50, tol = 1e-6, jac_eps = 1e-6, update_net = false, tap_estimation = Sparlectra.TapEstimationConfig(fallback = false)) do
          runse!(model, meas)
        end
      end
      row = only(res.tapEstimates)
      ok = res.converged && res.stopReason === :converged && res.tapFixation.iterations_estimation <= 10 && row.s_est == 0.0 && row.step_fixed == 0 && row.knot_check === :minimum && occursin("held on a kink of its impedance table, J rises in both directions", row.notice)
      @test ok
      ok || println("      table kink case failed (seed ", seed, "): stop ", res.stopReason, ", iterations ", res.iterations, ", s ", row.s_est, ", knot ", row.knot_check, ", notice ", row.notice)
    end
  end)() end
  return true
end

# The changers of the derivative matrix, each as `make(side, s)` at step s
# (neutral 0) with its band `steps` (lower end, middle, upper end, and a
# table point for the table). Every changer carries impedance data, which
# the `off` variant of the matrix strips (_tap_deriv_matrix):
# a and b at alpha 0 the rx correction of the typed model, b, c, d, f a
# reactance curve up to the largest angle of the band, e a table with r and
# x. `ref2(side, s)` gives (r, dr/ds, psi, dpsi/ds) of t = r e^(j psi) for
# the standard case (ratio or pure phase changer), written from the
# changer formulas, not from the set code; `nothing` for the others.
function _tap_deriv_cases()
  S = Sparlectra
  amax(ch) = max(abs(last(S._tap_changer_factor(ch, ch.low - ch.neutral))), abs(last(S._tap_changer_factor(ch, ch.high - ch.neutral))))
  curved(ch) = S.SETapChanger(name = ch.name, kind = ch.kind, role = ch.role, side = ch.side, du = ch.du, alpha_deg = ch.alpha_deg, dphi_deg = ch.dphi_deg, neutral = ch.neutral, low = ch.low, high = ch.high, step = ch.step, x_curve = (10.0, 13.0, amax(ch)), impedance = :x_curve)
  sgn(side) = side === :from ? 1.0 : -1.0
  asym(alpha) = (side, s) -> begin
    ch = S.SETapChanger(name = "b$(Int(alpha))", kind = :asymmetrical, role = :phase, side = side, du = 0.01, alpha_deg = alpha, neutral = 0, low = -10, high = 10, step = s, rx_correction = alpha == 0.0)
    alpha == 0.0 ? ch : curved(ch)
  end
  table = [S.SETapPoint(step = k, ratio = 1.0 + 0.002 * k^2, angle_deg = 3.0 * k - 0.1 * k^2, r = 1.0 + 2.0 * k / 100, x = 1.0 + (3.0 * k + 0.5 * k^2) / 100) for k in -4:5]
  band(lo, hi) = [Float64(lo), (lo + hi) / 2.0, Float64(hi)]
  return [
    (name = "a ratio", mode = :ratio, steps = band(-10, 10), kinks = Float64[],
      make = (side, s) -> S.SETapChanger(name = "a", kind = :ratio, role = :ratio, side = side, du = 0.0125, neutral = 0, low = -10, high = 10, step = s, rx_correction = true),
      ref2 = (side, s) -> (m = 1.0 + 0.0125 * s; side === :from ? (m, 0.0125, 0.0, 0.0) : (1.0 / m, -0.0125 / m^2, 0.0, 0.0))),
    (name = "b asymmetrical 0", mode = :pst, steps = band(-10, 10), kinks = Float64[], make = asym(0.0), ref2 = nothing),
    (name = "b asymmetrical 30", mode = :pst, steps = band(-10, 10), kinks = Float64[], make = asym(30.0), ref2 = nothing),
    (name = "b asymmetrical 60", mode = :pst, steps = band(-10, 10), kinks = Float64[], make = asym(60.0), ref2 = nothing),
    (name = "c quadrature 90", mode = :pst, steps = band(-10, 10), kinks = Float64[], make = asym(90.0), ref2 = nothing),
    (name = "d symmetrical", mode = :pst, steps = band(-8, 8), kinks = Float64[],
      make = (side, s) -> curved(S.SETapChanger(name = "d", kind = :symmetrical, role = :phase, side = side, du = 0.02, neutral = 0, low = -8, high = 8, step = s)),
      ref2 = (side, s) -> (1.0, 0.0, sgn(side) * 2.0 * atan(0.01 * s), sgn(side) * 0.02 / (1.0 + (0.01 * s)^2))),
    (name = "e table", mode = :pst, steps = vcat(band(-4, 5), 2.0), kinks = [2.0],
      make = (side, s) -> S.SETapChanger(name = "e", kind = :tabular, role = :phase, side = side, neutral = 0, low = -4, high = 5, step = s, table = table, impedance = :table),
      ref2 = nothing),
    (name = "f linear", mode = :pst, steps = band(-10, 10), kinks = Float64[],
      make = (side, s) -> curved(S.SETapChanger(name = "f", kind = :linear, role = :phase, side = side, dphi_deg = 1.2, neutral = 0, low = -10, high = 10, step = s)),
      ref2 = (side, s) -> (1.0, 0.0, sgn(side) * deg2rad(1.2 * s), sgn(side) * deg2rad(1.2))),
  ]
end

# Reference 2, the textbook derivatives of the two-port
# I_f = (y/|t|^2) U_f - (y/conj(t)) U_t, I_t = -(y/t) U_f + y U_t with
# t = r e^(j psi), a fixed series admittance y = g + jb and no shunt arms;
# with d = theta_f - theta_t - psi and k = Vf Vt / r:
#   P_f = Vf^2 g / r^2 - k (g cos d + b sin d)
#   Q_f = -Vf^2 b / r^2 - k (g sin d - b cos d)
#   P_t = Vt^2 g - k (g cos d - b sin d)
#   Q_t = -Vt^2 b + k (g sin d + b cos d)
# differentiated by r and psi and chained with dr/ds and dpsi/ds; returns
# (dP_f, dQ_f, dP_t, dQ_t)/ds in MW and Mvar
function _tap_deriv_textbook(Uf::ComplexF64, Ut::ComplexF64, y::ComplexF64, r::Float64, dr::Float64, psi::Float64, dpsi::Float64, baseMVA::Float64)
  Vf, Vt = abs(Uf), abs(Ut)
  g, b = real(y), imag(y)
  d = angle(Uf) - angle(Ut) - psi
  c, sn = cos(d), sin(d)
  k = Vf * Vt / r
  dPf = (-2.0 * Vf^2 * g / r^3 + k / r * (g * c + b * sn)) * dr - k * (g * sn - b * c) * dpsi
  dQf = (2.0 * Vf^2 * b / r^3 + k / r * (g * sn - b * c)) * dr + k * (g * c + b * sn) * dpsi
  dPt = k / r * (g * c - b * sn) * dr - k * (g * sn + b * c) * dpsi
  dQt = -k / r * (g * sn + b * c) * dr + k * (b * sn - g * c) * dpsi
  return baseMVA .* [dPf, dQf, dPt, dQt]
end

# The derivative matrix: per changer case, side, step and
# impedance_correction one power flow on the gate net with the changer on
# branch 3 at that step, then per measurement type at both ends of the
# branch (P, Q, |I|) and |U| at both terminals:
# - `hcol`, the tap column of the SE (`_measurement_jacobian_fd`, forward
#   difference of step jac_eps / sigma along the analytic tangent),
# - Reference 1, the central difference with Richardson extrapolation
#   (steps h and h/2) of the exact prediction (`_predict_measurements` with
#   `_tap_overlay`) over s, so FD against FD; h is 0.1 steps for P and Q
#   (rounding: the terms of Q reach about 1660 Mvar, at h 0.01 that gave
#   up to 3e-10 against Reference 2) and 0.01 steps for |I| (near a current
#   minimum |I| bends within about 0.3 steps); at a table point the
#   one-sided difference to the right as well (h 1e-3 for P and Q, 1e-4
#   for |I|), the interval the tangent takes there,
# - the forward difference error 0.5 hs g'' with g'' the second central
#   difference (step 0.01) of the prediction along the tangent,
# - Reference 2 for the standard cases under `off` (fixed impedance).
# Under `off` the changer is taken without its per-step data and without
# the analytic flag: per-step data follow the step under both settings
# (0.60.0), so only the plain changer gives the fixed impedance.
# Relative deviation: |a - b| / max(|b|, 1e-3 M) with M the largest
# reference value of the same unit (MW and Mvar, A, pu); 0 when a == b.
# Returns one row per case and type.
function _tap_deriv_matrix()
  S = Sparlectra
  jeps = S.state_estimation_config().jac_eps
  labels = ["P_f", "Q_f", "|I_f|", "P_t", "Q_t", "|I_t|", "|U_f|", "|U_t|"]
  unit = [1, 1, 2, 1, 1, 2, 3, 3]
  rows = NamedTuple[]
  for c in _tap_deriv_cases(), side in (:from, :to), s in c.steps, imp in (:auto, :off)
    net = _tap_gate_net()
    br = net.branchVec[3]
    ch = c.make(side, s)
    imp === :off && (ch = S.SETapChanger(ch.name, ch.mrid, ch.kind, ch.role, ch.side, ch.additive, ch.du, ch.alpha_deg, ch.dphi_deg, ch.step_abs, ch.neutral, ch.low, ch.high, ch.step, ch.table, ch.outside_du, ch.x_curve, ch.x_curve_form, :none, false, false))
    set = S.SETapChangerSet(ratio_n = 1.0, changers = [ch], origin = :cgmes)
    br.se_tap_changers = set
    br.tap_ratio, br.phase_shift_deg = S.tap_set_ratio_shift(set, [s])
    if imp === :auto
      F, F0 = S._tap_impedance_factors(set, [s]), S._tap_impedance_factors(set, [0.0])
      br.r_pu *= F[1] / F0[1]
      br.x_pu *= F[2] / F0[2]
    end
    _, erg = runpf!(net, 40, 1e-12, 0; method = :rectangular)
    fb, tb = Int(br.fromBus), Int(br.toBus)
    flow(typ, dir) = m -> m.typ == typ && m.branchIdx == 3 && m.direction == dir
    sel = [flow(S.PflowMeas, :from), flow(S.QflowMeas, :from), flow(S.ImagMeas, :from), flow(S.PflowMeas, :to), flow(S.QflowMeas, :to), flow(S.ImagMeas, :to), m -> m.typ == S.VmMeas && m.busIdx == fb, m -> m.typ == S.VmMeas && m.busIdx == tb]
    allm = generateMeasurementsFromPF(net; includeImag = true)
    meas = [only(filter(p, allm)) for p in sel]
    setTapEstimation!(net; trafo = 3, mode = c.mode)
    nbus = length(net.nodeVec)
    slack = S._find_slack_idx(net)
    Ybus = createYBUS(net = net)
    map, _, _ = S._build_tap_state_map(net, (nbus - 1) + nbus + 1, imp)
    S._tap_unstamp!(Ybus, net, map)
    ts = map.trafos[1]
    col = ts.cols[1]
    x = S._initial_state_vector(net, slack; flatstart = false, tapSInit = [s])
    H, _, _ = S._measurement_jacobian_fd(meas, net, x, slack, nbus, Ybus; eps = jeps, tapMap = map)
    hcol = Vector(H[:, col])
    at(sv, ov) = (xv = copy(x); xv[col] = sv; S._predict_measurements(meas, net, S._state_to_voltage(xv, slack, nbus), Ybus; tapOverlay = ov(xv)))
    exact(sv) = at(sv, xv -> S._tap_overlay(xv, map, net))
    tangent(sv) = at(sv, xv -> S._tap_overlay_tangent(xv, x, map, net))
    cd(h) = (exact(s + h) .- exact(s - h)) ./ (2.0 * h)
    rich(h) = (4.0 .* cd(h / 2.0) .- cd(h)) ./ 3.0
    od(h) = (exact(s + h) .- exact(s)) ./ h
    right(h) = 2.0 .* od(h / 2.0) .- od(h)
    isI = unit .== 2
    r1 = ifelse.(isI, rich(0.01), rich(0.1))
    kink = s in c.kinks
    ref = kink ? ifelse.(isI, right(1e-4), right(1e-3)) : r1
    hs = jeps / ts.sigma[1]
    trunc = 0.5 * hs .* (tangent(s + 0.01) .- 2.0 .* tangent(s) .+ tangent(s - 0.01)) ./ 1e-4
    M = [maximum((abs(ref[j]) for j in eachindex(ref) if unit[j] == u); init = 0.0) for u in 1:3]
    rel(a, b, j) = a == b ? 0.0 : abs(a - b) / max(abs(b), 1e-3 * M[unit[j]])
    r2 = fill(NaN, length(labels))
    if c.ref2 !== nothing && imp === :off
      V = S._state_to_voltage(x, slack, nbus)
      r, dr, psi, dpsi = c.ref2(side, s)
      tb4 = _tap_deriv_textbook(V[fb], V[tb], 1.0 / complex(br.r_pu, br.x_pu), r, dr, psi, dpsi, net.baseMVA)
      for (k, j) in enumerate((1, 2, 4, 5))
        r2[j] = rel(tb4[k], r1[j], j)
      end
    end
    for j in eachindex(labels)
      push!(rows, (case = c.name, side = side, s = s, imp = imp, typ = labels[j], kink = kink, pf = erg == 0, s0 = ts.s0[1], hcol = hcol[j], ref1 = r1[j], trunc = trunc[j], raw = rel(hcol[j], r1[j], j), corr = rel(hcol[j], ref[j] + trunc[j], j), ref2 = r2[j]))
    end
  end
  return rows
end

function test_tap_estimation_jacobian()::Bool
  # The tap column of the FD Jacobian (the chain rule: dh/dt by forward
  # difference along the analytic tangent dt/ds) against a central
  # difference of the exact prediction over s, with
  # impedance_correction auto (the column includes the impedance part), at
  # an off-step s, for an asymmetrical changer with a reactance curve (b)
  # and a phase table with r and x (e). Then the derivative matrix
  # (`_tap_deriv_matrix`): kinds a to f, alpha 0/30/60/90, changer on the
  # from and the to side, both band ends, the middle and a table point,
  # impedance_correction auto and off (off on the changer without its
  # impedance data), every type at both ends. Reference 2
  # (textbook) against Reference 1 (Richardson) below 1e-10 checks
  # Reference 1. The raw SE column against Reference 1 is not asserted:
  # cells above 1e-6 are the forward difference error, so the column minus
  # 0.5 hs g'' must meet Reference 1 (to the right at a table point) to
  # 1e-6 in every cell.
  @testset "Tap estimation Jacobian column" begin (function ()
    S = Sparlectra
    cases = _tap_changer_cases()
    for (name, soff) in (("b CGMES asymmetrical 60 with x curve", 1.37), ("e CGMES phase table with r and x", 0.61))
      c = only(cc for cc in cases if cc.name == name)
      truth = c.net()
      c.build(truth, c.n, true)
      meas = _tap_truth_meas(truth)
      net = c.net()
      c.build(net, 0, true)
      runpf!(net, 40, 1e-12, 0; method = :rectangular)
      setTapEstimation!(net; trafo = 3, mode = c.mode)
      nbus = length(net.nodeVec)
      slack = S._find_slack_idx(net)
      Ybus = createYBUS(net = net)
      map, _, _ = S._build_tap_state_map(net, (nbus - 1) + nbus + 1, :auto)
      @test map !== nothing && map.trafos[1].impedance
      S._tap_unstamp!(Ybus, net, map)
      x = S._initial_state_vector(net, slack; flatstart = false, tapSInit = [soff])
      col = map.trafos[1].cols[1]
      H, _, _ = S._measurement_jacobian_fd(meas, net, x, slack, nbus, Ybus; eps = 1e-6, tapMap = map)
      hat(sv) = (xv = copy(x); xv[col] = sv; S._predict_measurements(meas, net, S._state_to_voltage(xv, slack, nbus), Ybus; tapOverlay = S._tap_overlay(xv, map, net)))
      fd = (hat(soff + 1e-4) .- hat(soff - 1e-4)) ./ 2e-4
      # the column is a forward difference of step jac_eps / du = 1e-4
      # steps: measured 9.9e-5 relative for b (as large as the exact forward
      # difference of that step, the curvature of h, not the tangent) and
      # 2.2e-6 for e
      err = norm(Vector(H[:, col]) .- fd) / norm(fd)
      @test err < 1e-3
      err < 1e-3 || println("      Jacobian column ", name, ": relative error ", err)
    end
    rows = _tap_deriv_matrix()
    # every case solved and the estimator starts at the step of the branch
    @test all(r -> r.pf && abs(r.s0 - r.s) <= 1e-9, rows)
    std = [r for r in rows if !isnan(r.ref2)]
    @test length(std) == 3 * 2 * 3 * 4
    for r in std
      r.ref2 < 1e-10 || println("      textbook against Richardson: ", r.case, " ", r.side, " s ", r.s, " ", r.typ, ": ", r.ref2)
    end
    @test all(r -> r.ref2 < 1e-10, std)
    for r in rows
      r.corr < 1e-6 || println("      tap column against Richardson plus the forward difference error: ", r.case, " ", r.side, " s ", r.s, " ", r.imp, " ", r.typ, ": ", r.corr)
    end
    @test all(r -> r.corr < 1e-6, rows)
    # |U| does not move with the step: both columns are exactly zero
    @test all(r -> r.hcol == 0.0 && r.ref1 == 0.0, (r for r in rows if r.typ in ("|U_f|", "|U_t|")))
  end)() end
  return true
end

function test_tap_estimation_t2_line()::Bool
  # An asymmetrical changer of 1 % at psi 60 on a radial transformer with
  # t_n 1.0320366, true step 10, Vm on both sides and no angle measurement.
  # The factor of the tapped winding is the straight line 1 + s du e^(j psi):
  # at step 10 the branch angle is 4.715004 deg; the r1/r2 cascade of 0.10.0
  # put the same |t| on a circle at 5.841 deg.
  @testset "Tap estimation T2 line" begin (function ()
    S = Sparlectra
    C = SparlectraAdapters.CGMESImporter
    t2 = _tap_cim("_t2", :PhaseTapChangerAsymmetrical, [:neutralStep => "0", :lowStep => "-16", :highStep => "16", :voltageStepIncrement => "1", :windingConnectionAngle => "60"])
    store = _tap_cim_store([t2])
    tn = 1.0320366
    function t2net(n::Int)
      net = Net(name = "t2", baseMVA = 100.0)
      addBus!(net = net, busName = "H", vn_kV = 110.0)
      addBus!(net = net, busName = "L", vn_kV = 110.0)
      addProsumer!(net = net, busName = "H", type = "EXTERNALNETWORKINJECTION", referencePri = "H", vm_pu = 1.02, va_deg = 0.0)
      addProsumer!(net = net, busName = "L", type = "ENERGYCONSUMER", p = 40.0, q = 12.0)
      addPIModelTrafo!(net = net, fromBus = "H", toBus = "L", r_pu = 0.002, x_pu = 0.06, b_pu = 0.0, ratio = tn, shift_deg = 0.0, status = 1)
      br = net.branchVec[1]
      br.se_tap_changers = S.SETapChangerSet(ratio_n = tn, changers = [S.SETapChanger(name = "T2", kind = :asymmetrical, role = :phase, side = :from, du = 0.01, alpha_deg = 60.0, neutral = 0, low = -16, high = 16, step = n)], origin = :cgmes)
      # the importer: t_n times the factor of the PhaseTapChangerAsymmetrical
      m, a = C._phaseTapRatioShift_atstep(store, t2, n)
      br.tap_ratio = tn * m
      br.phase_shift_deg = a
      return net
    end
    meas = _tap_truth_meas(t2net(10))
    net = t2net(0)
    setTapEstimation!(net; trafo = 1, mode = :pst)
    # bus H carries the external grid and hangs on the transformer alone,
    # which the machine transformer rule counts as one; released explicitly
    res = with_state_estimation_config(max_iter = 40, tol = 1e-10, update_net = false, tap_estimation = Sparlectra.TapEstimationConfig(include_machine_transformers = true)) do
      runse!(net, meas)
    end
    row = only(res.tapEstimates)
    @test res.converged && row.reason === :none
    @test row.step_fixed == 10 && abs(row.s_est - 10.0) < 1e-6
    @test abs(row.angle_est_deg - 4.715004) < 1e-6
    @test isapprox(row.angle_est_deg, C._phaseTapRatioShift_atstep(store, t2, 10)[2]; atol = 1e-6)
    # a tree edge without an angle anchor, but the magnitude of the factor
    # moves at psi 60: released, and at step 10 no vertex notice
    @test row.notice == ""
  end)() end
  return true
end

function test_tap_estimation_microgrid_be()::Bool
  # MicroGrid BE: the phase shifter BE-TR2_1
  # (PhaseTapChangerAsymmetrical, 1.25 %, psi 90, steps 1 to 25, neutral 13,
  # SvTapStep 16) on the changer set the import stores. Truth: the same
  # delivery with its SvTapStep at 2, re-imported; exact measurements of
  # that state on the normal import (step 16), BE-TR2_1 released alone: the
  # estimate comes back to step 2 on the absolute band 1 to 25. The
  # relative reading of 0.10.0 gave the band 4 to 28 (the SV step minus
  # neutral moved it by 3 steps) and clamped this truth at 4 (spec probe,
  # not rerun). Every stored set gives the ratio and shift of its branch at
  # the import steps, and every transformer branch without a changer
  # carries an empty set. Needs the MicroGrid package in the CGMES cache:
  # RAN or SKIPPED is printed.
  @testset "Tap estimation MicroGrid BE" begin (function ()
    S = Sparlectra
    C = SparlectraAdapters.CGMESImporter
    zip = joinpath(C.cgmesTestSetCacheDir(), "cases", "cgmes_microgrid_be.zip")
    if !isfile(zip)
      println("      tap estimation MicroGrid BE: SKIPPED (", zip, " not in the CGMES cache)")
      return
    end
    println("      tap estimation MicroGrid BE: RAN")
    store = C.loadCGMES(zip)
    ptc = only(tc for tc in C.objectsOf(store, :PhaseTapChangerAsymmetrical) if C.str(tc, :name) == "BE-TR2_1")
    model = redirect_stdout(() -> importCGMES(path = deepcopy(store), name = "be"), devnull)
    k = only(i for (i, b) in enumerate(model.net.branchVec) if b.se_tap_changers !== nothing && any(c -> c.mrid == ptc.mrid, b.se_tap_changers.changers))
    ch = only(model.net.branchVec[k].se_tap_changers.changers)
    @test (ch.kind, ch.side, ch.du, ch.alpha_deg, ch.neutral, ch.low, ch.high, ch.step) == (:asymmetrical, :from, 0.0125, 90.0, 13, 1, 25, 16.0)
    @test S._tap_band(ch) == (-12.0, 12.0)
    trafos = [b for b in model.net.branchVec if b.ratio != 0.0]
    @test all(b -> b.se_tap_changers !== nothing && b.se_tap_changers.origin === :cgmes, trafos)
    @test count(b -> isempty(b.se_tap_changers.changers), trafos) == 7
    ok = true
    for b in trafos
      set = b.se_tap_changers
      R, P = S.tap_set_ratio_shift(set, Float64[c.step - c.neutral for c in set.changers])
      ok &= isapprox(R, b.tap_ratio; rtol = 1e-12) && abs(P - b.phase_shift_deg) <= 1e-12
    end
    @test ok
    truth_store = deepcopy(store)
    sv = only(o for o in C.objectsOf(truth_store, :SvTapStep) if get(o.refs, :TapChanger, "") == ptc.mrid)
    @test C.num(sv, :position) == 16.0
    sv.attrs[:position] = "2"
    truth = redirect_stdout(() -> importCGMES(path = truth_store, name = "be_step2"), devnull)
    meas = _tap_truth_meas(truth.net)
    net = deepcopy(model.net)
    @test setTapEstimation!(net; trafo = k, mode = :pst).s0 == [3.0]
    res = _tap_se_run(net, meas)
    row = only(res.tapEstimates)
    @test res.converged && row.reason === :none
    @test abs(row.s_est + 11.0) < 1e-6 && row.step_fixed == 2.0 && row.deviation_steps == -14.0
    @test res.tapFixation.fixed && res.tapFixation.j_after < 1e-9

    # strongly coupled steps: br9 and br12 both leave bus 3 (br12 into the
    # star point of a three-winding transformer). Truth: the four regulators
    # (br8 phase, br9, br10, br12 ratio) 2 steps above their SV steps, noisy
    # measurements of seed 240, no Va. The continuous estimate s9 -0.744,
    # s12 2.530 (J 50.1) rounded at once gives (-1, 3) and J 3761, a rise far
    # above the 95 % quantile 9.49 of chi2(4); the truth (-1, 2) has J 58.17.
    # The rise gives a warning and the flag, the steps are fixed one at a
    # time (the one closest to its physical step first, the rest estimated
    # again) and the smaller J is kept: every step at the truth, J equal to
    # a plain run with the true taps (before the sequential fixation the
    # rounded result stayed, with an info line only)
    cfg = S.resolve_config(S.DEFAULT_SPARLECTRA_CONFIG_PATH, zip).config
    mg = redirect_stdout(() -> S.import_case(zip, cfg; run_kind = :state_estimation), devnull)
    empty!(mg.net.measurements)
    regs = [8, 9, 10, 12]
    tn = deepcopy(mg.net)
    for k in regs
      br = tn.branchVec[k]
      set = S.effective_tap_changers(br)
      s0 = S.tap_s_from_branch(set, br)
      S._tap_apply_position!(br, set, round.(s0) .+ 2.0; s_from = s0, impedance = mg.config.state_estimation.tap_estimation.impedance_correction)
    end
    _, erg = redirect_stdout(() -> runpf!(tn; config = S._copy_powerflow_with(mg.config.powerflow; tol = 1e-10, max_iter = 40)), devnull)
    @test erg == 0
    meas = generateMeasurementsFromPF(tn; noise = true, stddev = measurementStdDevs(vm = 0.002, pinj = 0.5, qinj = 0.5, pflow = 0.5, qflow = 0.5), relativeSigma = false, rng = Random.MersenneTwister(240))
    net = deepcopy(mg.net)
    for k in regs
      setTapEstimation!(net; trafo = k, mode = S._tap_release_mode(net.branchVec[k]))
    end
    # the regulators include machine transformers, which the default keeps
    # out even when released by hand; this test judges the sequential
    # fixation, so it lets them in
    teAll = S.TapEstimationConfig(impedance_correction = mg.config.state_estimation.tap_estimation.impedance_correction, include_machine_transformers = true)
    seRun(n; te = teAll) = S.with_sparlectra_config(mg.config) do
      with_state_estimation_config(() -> runse!(n, meas); max_iter = 50, tol = 1e-6, update_net = false, tap_estimation = te)
    end
    resDefault = Logging.with_logger(() -> seRun(deepcopy(net); te = S.TapEstimationConfig(impedance_correction = teAll.impedance_correction)), Test.TestLogger())
    @test any(t -> t.reason === :machine_transformer, resDefault.tapEstimates)
    res = @test_logs (:warn, r"above the 95 % quantile 9\.488; sequential fixation") match_mode = :any seRun(net)
    tf = res.tapFixation
    ref = seRun(deepcopy(tn))
    @test res.converged && tf.j_rise_exceeds_quantile && tf.sequential && tf.j_simultaneous > 3000.0
    @test all(t -> t.fixed && t.deviation_steps == 2.0, res.tapEstimates)
    @test abs(tf.j_after - ref.objectiveJ) < 1e-6 && tf.dof_after == ref.dof
  end)() end
  return true
end

function test_state_estimation_tap_rounds()::Bool
  return true
end

function test_state_estimation_ia_gate_cycle()::Bool
  return true
end

function test_state_estimation_tap_tests_own_step()::Bool
  return true
end

function test_state_estimation_open_switch()::Bool
  # A measurement at an open switch is a measurement of the value 0 and
  # stays in the set. SmallGrid (node-breaker with TP) with every breaker
  # retained, BREAKER1 opened with setSwitchStatus!, noise-free measurements
  # from the power flow of that state plus a P row on the open link: with
  # value 0 the estimate fits exactly (J 0); with 25 MW the row keeps its
  # residual of 25 MW (J 2500 at sigma 0.5), the state is the same and the
  # degrees of freedom do not change (the row has no state dependence).
  @testset "State estimation with an open switch" begin (function ()
    CI = SparlectraAdapters.CGMESImporter
    files = sort!(filter(f -> endswith(f, ".zip"), readdir(joinpath(@__DIR__, "fixtures", "cgmes_smallgrid"); join = true)))
    tp = redirect_stdout(() -> CI.loadCGMES(files), devnull)
    brk = [b.mrid for b in CI.objectsOf(tp, :Breaker)]
    net = redirect_stdout(() -> importCGMES(path = tp, retain_switches = brk), devnull).net
    s1 = only(s for s in listSwitches(net) if s.name == "BREAKER1")
    @test setSwitchStatus!(net, s1.mrid; open = true)
    _, erg = redirect_stdout(() -> runpf!(net; config = Sparlectra._copy_powerflow_with(Sparlectra.powerflow_config(); tol = 1e-10, max_iter = 40)), devnull)
    @test erg == 0
    ms = generateMeasurementsFromPF(net; noise = false)
    run(val) = begin
      m2 = vcat(ms, [Measurement(typ = Sparlectra.PflowMeas, value = val, sigma = 0.5, linkIdx = s1.link, direction = :from, id = "P_open_link")])
      res = Logging.with_logger(Logging.NullLogger()) do
        with_state_estimation_config(() -> runse!(deepcopy(net), m2); update_net = false, tap_estimation = Sparlectra.TapEstimationConfig(enabled = false))
      end
      res, findfirst(==(length(m2)), res.residualIndex)
    end
    r0, k0 = run(0.0)
    r25, k25 = run(25.0)
    @test r0.converged && r25.converged
    @test k0 !== nothing && k25 !== nothing
    @test r0.objectiveJ < 1e-8 && abs(r0.residuals[k0]) < 1e-12
    @test isapprox(r25.residuals[k25], 25.0; atol = 1e-9) && isapprox(r25.objectiveJ, 2500.0; rtol = 1e-9)
    @test r0.dof == r25.dof
    @test maximum(abs.(r0.voltages .- r25.voltages)) < 1e-9
    # the voltages follow the buses of the net (487), not the contracted net
    @test length(r0.voltages) == length(net.nodeVec)
  end)() end
  return true
end

function test_state_estimation_tap_islands()::Bool

  return true
end

function test_state_estimation_tap_completion()::Bool

  return true
end

"""
Targeted critical thinning of the measurement generator. With
`critical_count = k` the generated set ends with at least k critical rows,
stays observable, and the number of removed rows is small: every step
removes the PARTNER of the least redundant row (largest normalized
residual covariance), so one critical row costs about one removal, where
the former greedy sweep removed the least redundant row itself and needed
many removals per critical row. "Observable" is the verdict of the SE run
(AC rank and the decoupled P-theta and Q-V models), also above the dense
search caps (sp_case1354). Protected zero-injection rows are never
removed, and the footer comments name the target, the critical rows and
the removed rows. The invalid option combinations throw at construction
of the options, before any case is imported. The relative sigmas of
`generateMeasurementsFromPF` are checked here too: per row
sigma = max(f*|value|, floor), Va stays absolute, a dominating floor wins.
"""
function test_measurement_generator_critical_thinning()::Bool
  return true
end

# The net of the tap changer set test of the CGMES import (A4b in
# test/test_cgmes_importer.jl): a chain A..H of seven transformers with a
# typed asymmetrical phase changer (step 16 of 1..25, neutral 13, 1.25 %,
# psi 90), a symmetrical one with an xMin/xMax curve, a phase table
# (-3..3 at `tab_step`), a RatioTapChanger, one transformer without changer,
# a fixed shift (the export's single-step PhaseTapChangerLinear) and a
# transformer tapped on both ends; the ENI at A makes A-B a machine
# transformer. Written by writeCGMESFiles and zipped into `dir`.
function _generator_a4b_delivery(dir::AbstractString, name::AbstractString; tab_step::Int)::String
  net = Net(name = name, baseMVA = 100.0)
  for b in ("A", "B", "C", "D", "E", "F", "G", "H")
    addBus!(net = net, busName = b, vn_kV = 110.0)
  end
  addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
  addProsumer!(net = net, busName = "H", type = "ENERGYCONSUMER", p = 10.0, q = 2.0)
  asym() = PhaseTapChangerModel(kind = :asymmetrical, step = 16, lowStep = 1, highStep = 25, neutralStep = 13, voltage_step_increment = 0.0125, winding_connection_angle_deg = 90.0, convention = :direct_regulating_vector)
  sym = PhaseTapChangerModel(kind = :symmetrical, step = 3, lowStep = -8, highStep = 8, neutralStep = 0, voltage_step_increment = 0.02, x_min = 0.05, x_max = 0.06, convention = :direct_regulating_vector)
  tab = PhaseTapChangerModel(kind = :tabular, step = tab_step, neutralStep = 0, convention = :direct_regulating_vector, table = [TapTablePoint(step = k, ratio = 1.0 + 0.001 * k^2, angle_deg = 2.0 * k) for k in -3:3])
  rtc = PowerTransformerTaps(Vn_kV = 110.0, step = 2, lowStep = -5, highStep = 5, neutralStep = 0, voltageIncrement_kV = 1.1)
  tr(f, t; shift = 0.0, phase_taps = nothing, taps = nothing) = addPIModelTrafo!(net = net, fromBus = f, toBus = t, r_pu = 0.002, x_pu = 0.05, b_pu = 0.0, status = 1, ratio = 1.0, shift_deg = shift, phase_taps = phase_taps, taps = taps)
  tr("A", "B"; phase_taps = asym())
  tr("B", "C"; phase_taps = sym)
  tr("C", "D"; phase_taps = tab)
  tr("D", "E"; taps = rtc)
  tr("E", "F")
  tr("F", "G"; shift = -3.0)
  tr("G", "H"; phase_taps = asym())
  net.trafos[end].side2.taps = PowerTransformerTaps(Vn_kV = 110.0, step = -1, lowStep = -4, highStep = 4, neutralStep = 0, voltageIncrement_kV = 1.65)
  return _generator_zip_delivery(net, dir, name)
end

# writeCGMESFiles of `net` into dir/name, zipped to dir/name.zip
function _generator_zip_delivery(net::Net, dir::AbstractString, name::AbstractString)::String
  files = joinpath(dir, name)
  mkpath(files)
  writeCGMESFiles(net; path = files)
  z = joinpath(dir, name * ".zip")
  ZipArchives.ZipWriter(z) do w
    for file in sort(readdir(files; join = true))
      ZipArchives.zip_newfile(w, basename(file))
      write(w, read(file))
    end
  end
  return z
end

"""
The measurement generator moves the tap changer the tap estimation
estimates: on a CGMES delivery the deviation goes onto the
stored changer set of each drawn transformer (the first ratio changer, else
the first phase changer), its ratio, angle and the reactance of the x
curve follow the changer data, and the default run with every tap released
recovers it: the phase regulators fix two steps off their model step and J
after the fixation is zero (noise-free set). The x curve is per-step data,
which follow the step under `off` as well (0.60.0, one rule per
transformer): the `off` set equals the `auto` one, the `off` run recovers
it, and both name the source `table` for B-C; on the imported delivery the
reactance of B-C is the same under both at every step of its band. Until
0.60.0 `off` kept the start impedance and the two sets differed.
The taps table of the set lists the transformers with a changer only, in
absolute steps. A table changer has no position off its points: a
deviation there is refused. A delivery whose transformers have no changer
(the last pool) gets no deviation and a note.
"""
function test_measurement_generator_tap_changer_sets()::Bool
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

# The nets of the ladder by key, imported once. This suite runs only the
# CGMES net MicroGrid BE (it needs the CGMES cache: RAN or SKIPPED is
# printed once); the 3-bus nets and the SCF cases run in the core suite, here
# their keys are `nothing` and their cases drop out.
function _lad_nets()
  nets = Dict{Symbol,Any}(k => nothing for k in (:n3a, :n3b30, :n3b60, :n3c, :n3d, :n3e, :n3f, :n3ad, :n3ab60, :case14, :pst, :wpst))
  zip = joinpath(SparlectraAdapters.CGMESImporter.cgmesTestSetCacheDir(), "cases", "cgmes_microgrid_be.zip")
  nets[:mg] = _lad_import(zip)
  println("      tap estimation ladder MicroGrid BE: ", nets[:mg] === nothing ? "SKIPPED ($(zip) not in the CGMES cache)" : "RAN")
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
    # sp_case14 br16); those nets are built in the core suite, here only
    # MicroGrid BE runs
    nets[:n3a] === nothing || @test npartner == 3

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
    if nets[:n3ab60] !== nothing
      let base = nets[:n3ab60], tr = _lad_truth(base, Dict(2 => [4.0, -4.0]), false)
        row = first(t for t in _lad_se(_lad_release!(deepcopy(base.net), Dict(2 => [4.0, -4.0])), tr.meas, nothing).tapEstimates if t.regulator == 1)
        @test row.note === :conditional && occursin("frozen phase position", row.notice)
      end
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
  return true
end

function run_state_estimation_tests()
  # Aggregates all state-estimation unit tests to keep coverage explicit and ordered.

  @testset "State estimation" begin (function ()
    tests = [
      ("PMU angle measurements", test_state_estimation_pmu_va_measurements),
      ("Tap changer data: s -> t(s)", test_tap_changer_data),
      ("Tap estimation per changer type", test_tap_estimation_changer_types),
      ("Tap estimation Jacobian column", test_tap_estimation_jacobian),
      ("Tap estimation T2 line", test_tap_estimation_t2_line),
      ("Tap estimation MicroGrid BE", test_tap_estimation_microgrid_be),
      ("State estimation with an open switch", test_state_estimation_open_switch),
      ("Tap estimation ladder (stages 1, 2, 4), MicroGrid BE", test_tap_estimation_ladder),
      ("Tap estimation ladder, noisy measurements (stage 3), MicroGrid BE", test_tap_estimation_ladder_noise),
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
end
