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

# file: test/test_legacy_state_estimation.jl
# purpose: legacy profile: the testsets of test/test_state_estimation.jl that pin an earlier
#          change (an issue, a bug, a bit-identity or off-path guarantee).
#          They moved here unchanged from test_state_estimation.jl; the helpers they use
#          are defined in that file, which the legacy group includes first.
using Sparlectra
using Test

function test_state_estimation_link_allocation_w2()::Bool
  # W2 allocation. Measurement-free runs equal the KCL
  # allocation bitwise (shared core); a link measurement steers the split of
  # a zero-impedance ring while the component KCL still holds.
  @testset "State estimation W2 link allocation" begin (function ()
    # ring of three link-joined buses, fed and loaded through real branches
    net = Net(name = "w2_ring", baseMVA = 100.0)
    for b in ("S", "R1", "R2", "R3", "L2", "L3")
      addBus!(net = net, busName = b, vn_kV = 110.0)
    end
    addPIModelACLine!(net = net, fromBus = "S", toBus = "R1", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "R2", toBus = "L2", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "R3", toBus = "L3", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
    addProsumer!(net = net, busName = "S", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "S")
    addProsumer!(net = net, busName = "L2", type = "ENERGYCONSUMER", p = 12.0, q = 4.0)
    addProsumer!(net = net, busName = "L3", type = "ENERGYCONSUMER", p = 18.0, q = 5.0)
    addLink!(net = net, fromBus = "R1", toBus = "R2", status = 1)
    addLink!(net = net, fromBus = "R2", toBus = "R3", status = 1)
    addLink!(net = net, fromBus = "R3", toBus = "R1", status = 1)
    ok, msg = validate!(net = net)
    @test ok
    _, erg = runpf!(net, 40, 1e-10, 0; method = :rectangular)
    @test erg == 0
    calcNetLosses!(net)

    # measurement-free: bitwise regression against the KCL allocation
    calcLinkFlowsKCL!(net)
    fK = [(l.pFlow_MW, l.qFlow_MVar) for l in net.linkVec]
    rep0 = calcLinkFlowsSE!(net)
    fS = [(l.pFlow_MW, l.qFlow_MVar) for l in net.linkVec]
    @test fS == fK
    @test all(r.source == :kcl for r in rep0)
    @test all(isnan(r.p_meas_residual) for r in rep0)

    # one P measurement on link 1 pins the ring circulation: the measured
    # link matches z within sigma and the nodal balances still hold
    z = fK[1][1] + 5.0
    σ = 0.01
    addPflowMeasurement!(net; value = z, sigma = σ, linkNr = 1)
    rep1 = calcLinkFlowsSE!(net)
    @test rep1[1].source == :measured_ls
    @test abs(net.linkVec[1].pFlow_MW - z) <= 3.0 * σ
    @test abs(rep1[1].p_meas_residual) <= 3.0 * σ
    @test rep1[2].source == :kcl && rep1[3].source == :kcl
    # component KCL invariance: the ring's null space is the pure circulation
    # (all three links oriented around the ring), so the measurement may only
    # ADD one common circulation to the minimum-norm split. Equal deltas on
    # all three links mean every nodal balance is untouched.
    fM = [l.pFlow_MW for l in net.linkVec]
    d = [fM[j] - fK[j][1] for j in 1:3]
    @test isapprox(d[1], d[2]; atol = 1e-8)
    @test isapprox(d[2], d[3]; atol = 1e-8)
    @test abs(d[1]) > 1.0   # the measurement really moved the circulation

    # a single link between two buses: the nodal balance fixes its flow, so
    # a gross measurement on it (100 MW off, sigma 2 MW) must not move it,
    # the error shows in the residual. With the two balance rows at weight 1
    # against 1/sigma^2 = 0.25 the measurement would pull the flow by
    # 100 * 0.25 / 2.25 = 11.1 MW.
    net1 = Net(name = "w2_single", baseMVA = 100.0)
    for b in ("S", "A", "B", "L")
      addBus!(net = net1, busName = b, vn_kV = 110.0)
    end
    addPIModelACLine!(net = net1, fromBus = "S", toBus = "A", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net1, fromBus = "B", toBus = "L", r_pu = 0.02, x_pu = 0.2, b_pu = 0.0, status = 1)
    addProsumer!(net = net1, busName = "S", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "S")
    addProsumer!(net = net1, busName = "L", type = "ENERGYCONSUMER", p = 50.0, q = 10.0)
    addLink!(net = net1, fromBus = "A", toBus = "B", status = 1)
    ok1, _ = validate!(net = net1)
    @test ok1
    _, erg1 = runpf!(net1, 40, 1e-10, 0; method = :rectangular)
    @test erg1 == 0
    calcNetLosses!(net1)
    calcLinkFlowsKCL!(net1)
    fK1 = net1.linkVec[1].pFlow_MW
    @test abs(fK1 - 50.0) < 1.0   # the load flow through the link
    addPflowMeasurement!(net1; value = fK1 - 100.0, sigma = 2.0, linkNr = 1)
    rep = calcLinkFlowsSE!(net1)
    @test rep[1].source == :measured_ls
    @test abs(net1.linkVec[1].pFlow_MW - fK1) < 1e-6
    @test abs(rep[1].p_meas_residual - 100.0) < 1e-6
  end)() end

  return true
end

function test_state_estimation_islands()::Bool
  # Island-wise SE (0.10.0): a two-island net (no connection between the
  # groups) is partitioned and every measured island is estimated with its
  # own reference; the merged SEResult carries per-island rows. Also covers
  # the snapshot-vs-state chain distinction on a measurement/model
  # discrepancy, which the noise-free phase-5 chain test could not see
  # (there takeover == model and the two modes trivially coincide).
  @testset "State estimation island-wise" begin (function ()
    net = _se_two_island_net()
    ite, erg = runpf!(net, 40, 1e-10, 0; islands_enabled = true)
    @test erg == 0
    vm_true = [n._vm_pu for n in net.nodeVec]
    meas = generateMeasurementsFromPF(net; noise = false)

    res = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
      runse!(net, meas)
    end
    @test res.converged
    @test res.islands !== nothing
    @test length(res.islands) == 2
    @test all(i.estimated for i in res.islands)
    @test all(i.converged for i in res.islands)
    # per-island accounting present (dof per island, own band verdict)
    @test all(i.dof > 0 for i in res.islands)
    @test all(hasproperty(i, :z_wh) for i in res.islands)
    @test res.dof == sum(i.dof for i in res.islands)
    # merged voltages are in ORIGINAL bus numbering and match the PF truth
    @test maximum(abs.(abs.(res.voltages) .- vm_true)) < 1e-6

    # a shunt measurement in the second island (0.30.2): the island subnet
    # looked shunts up in the dictionary of the whole net, keyed by the
    # net-wide bus numbers, and failed with "no shunt registered at this bus"
    netS = _se_two_island_net()
    addShunt!(net = netS, busName = "B2", pShunt = 0.0, qShunt = 5.0)
    runpf!(netS, 40, 1e-10, 0; islands_enabled = true)
    vm_shunt = [n._vm_pu for n in netS.nodeVec]
    measS = generateMeasurementsFromPF(netS; noise = false, includeShuntQ = true)
    @test any(m -> m.typ == Sparlectra.ShuntQMeas, measS)
    resS = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
      runse!(netS, measS)
    end
    @test resS.converged
    @test maximum(abs.(abs.(resS.voltages) .- vm_shunt)) < 1e-6

    # the printed diagnostics carry the per-island band test (no island can
    # hide inside the summed chi-square)
    rep = with_state_estimation_config(max_iter = 30, tol = 1e-8) do
      validate_measurements(net, meas)
    end
    @test rep.islands !== nothing && count(i -> i.measured, rep.islands) == 2
    io = IOBuffer()
    print_se_diagnostics(io, rep; topN = 3)
    txt = String(take!(io))
    @test occursin("island 1", txt) && occursin("island 2", txt)

    # unmeasured island: estimated where measured, skipped elsewhere
    bIdxs = Set([net.busDict["B1"], net.busDict["B2"]])
    measA = Measurement[m for m in meas if (m.busIdx !== nothing && !(m.busIdx in bIdxs)) || (m.branchIdx !== nothing && !(Int(net.branchVec[m.branchIdx].fromBus) in bIdxs))]
    resA = with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = false) do
      runse!(net, measA)
    end
    @test resA.converged
    @test count(i -> i.estimated, resA.islands) == 1
    skipped = only([i for i in resA.islands if !i.estimated])
    @test skipped.reason == :no_measurements

    # snapshot-vs-state distinction (regression for the inert phase-5
    # takeover): create a measurement/model discrepancy AFTER the
    # measurement set was taken, then chain both modes
    net2 = _se_two_island_net()
    runpf!(net2, 40, 1e-10, 0; islands_enabled = true)
    meas2 = generateMeasurementsFromPF(net2; noise = false)
    # model drifts after the measurements were taken: +8 MW load at A3
    addProsumer!(net = net2, busName = "A3", type = "ENERGYCONSUMER", p = 8.0, q = 0.0)
    with_state_estimation_config(max_iter = 30, tol = 1e-10, update_net = true) do
      runse!(net2, meas2)
    end
    nPros = length(net2.prosumpsVec)
    rState = runpf_from_se!(net2, 40, 1e-10, 0; mode = :se_state, islands_enabled = true)
    vmState = [n._vm_pu for n in net2.nodeVec]
    rSnap = runpf_from_se!(net2, 40, 1e-10, 0; mode = :se_snapshot, islands_enabled = true)
    vmSnap = [n._vm_pu for n in net2.nodeVec]
    @test rState.converged && rSnap.converged
    # state mode balances the drift through the slack; snapshot reproduces
    # the estimated operating point (zero mismatch at the start)
    @test abs(rState.slack_pickup_mw) > 4.0
    # the island-wise PF aggregates the per-island iteration counts, so the
    # zero-mismatch snapshot start allows one iteration per island
    @test rSnap.iterations <= 2
    @test rSnap.iterations < rState.iterations
    @test abs(rSnap.slack_pickup_mw) < 1e-6
    @test maximum(abs.(vmState .- vmSnap)) > 1e-5
    # the temporary delta prosumers are gone again
    @test length(net2.prosumpsVec) == nPros
  end)() end

  return true
end

function test_state_estimation_tap_pf_equivalence()::Bool
  # PF-equivalence gate of the step states: at the start position s0 of the
  # changer set the unstamped-Ybus + overlay predictions reproduce the
  # STAMPED power flow to 1e-10 for every changer case (kinds a to f, the
  # nameplate, typed and stored data paths), and setTapEstimation! returns
  # that s0. This is the correctness anchor of the whole tap overlay.
  @testset "State estimation tap PF equivalence gate" begin (function ()
    for c in _tap_changer_cases()
      net = c.net()
      c.build(net, c.n, true)
      ite, erg = runpf!(net, 40, 1e-12, 0; method = :rectangular)
      @test erg == 0
      V = buildVoltageVector(net)
      meas = generateMeasurementsFromPF(net; includeImag = true, noise = false)
      z = [m.value for m in meas]
      rel = setTapEstimation!(net; trafo = 3, mode = c.mode)
      @test rel.s0 !== nothing && isapprox(rel.s0[1], c.n; atol = 1e-9)
      nbus = length(net.nodeVec)
      tapMap, out, _ = Sparlectra._build_tap_state_map(net, (nbus - 1) + nbus + 1, :auto)
      @test tapMap !== nothing && isempty(out)
      Ybus = createYBUS(net = net)
      Sparlectra._tap_unstamp!(Ybus, net, tapMap)
      x = Sparlectra._initial_state_vector(net, Sparlectra._find_slack_idx(net); flatstart = false, tapSInit = Sparlectra._tap_s_init(tapMap))
      h = Sparlectra._predict_measurements(meas, net, V, Ybus; tapOverlay = Sparlectra._tap_overlay(x, tapMap, net))
      # 1e-10: the start position is read back from the live branch, one
      # floating-point roundtrip (about 5e-12 on the MVA scale)
      ok = maximum(abs.(h .- z)) <= 1e-10
      @test ok
      ok || println("      PF gate failed: ", c.name, " max ", maximum(abs.(h .- z)))
    end

    # regression (case57 corner finding at the parallel-trafo buses 4/18):
    # a LIVE tap off neutral (tap_ratio moved by a generator deviation or a
    # tap-controller step) must keep generated measurements self-consistent.
    # branchFlow_pu used to read the NEUTRAL ratio/angle while the Ybus
    # stamps the live tap, so the measured KCL missed at the trafo corners.
    knet = _tap_gate_net()
    kbr = knet.branchVec[3]
    kbr.tap_ratio = kbr.ratio / (1.0 + 2.0 * kbr.tap_step)   # 2 mechanical steps off neutral
    _, kerg = runpf!(knet, 40, 1e-10, 0)
    @test kerg == 0
    kmeas = generateMeasurementsFromPF(knet; noise = false)
    for bus in eachindex(knet.nodeVec)
      kpinj = only(m.value for m in kmeas if m.typ == Sparlectra.PinjMeas && m.busIdx == bus)
      kqinj = only(m.value for m in kmeas if m.typ == Sparlectra.QinjMeas && m.busIdx == bus)
      kpfl = 0.0
      kqfl = 0.0
      for m in kmeas
        m.typ in (Sparlectra.PflowMeas, Sparlectra.QflowMeas) || continue
        kbrm = knet.branchVec[m.branchIdx]
        ((m.direction == :from && Int(kbrm.fromBus) == bus) || (m.direction == :to && Int(kbrm.toBus) == bus)) || continue
        m.typ == Sparlectra.PflowMeas ? (kpfl += m.value) : (kqfl += m.value)
      end
      @test isapprox(kpinj, kpfl; atol = 1e-8)
      @test isapprox(kqinj, kqfl; atol = 1e-8)
    end
  end)() end

  return true
end

function test_state_estimation_tap_roundtrip()::Bool
  # Tap-estimation roundtrips: the TRUE network sits n steps off the
  # model's neutral position; measurements come from the true power flow
  # (noise-free). The estimator must recover the electrical step, the
  # mandatory fixation run must land on the exact step, and after the
  # fixation the regulator is no state any more: J after must be
  # numerically zero and the dof gains the freed state(s) back.
  @testset "State estimation tap roundtrip and fixation" begin (function ()
    step = 0.00625

    function truthmeas(n)
      tnet = _tap_gate_net()
      br = tnet.branchVec[3]
      # the fraction grid of the constructor: ratio / (1 + n step)
      br.tap_ratio = br.ratio / (1.0 + n * step)
      return _tap_truth_meas(tnet)
    end
    run(net, meas) = with_state_estimation_config(() -> runse!(net, meas); max_iter = 40, tol = 1e-10)

    # 1) :ratio, truth 2 steps up on the fraction grid
    meas = truthmeas(2)
    net = _tap_gate_net()
    setTapEstimation!(net; trafo = 3, mode = :ratio)
    res = run(net, meas)
    @test res.converged
    @test res.iterations < 40
    @test res.tapEstimates !== nothing && length(res.tapEstimates) == 1
    te = res.tapEstimates[1]
    @test te.branch == 3 && te.mode == :ratio && te.kind === :ratio && te.side === :to && te.fixed
    @test te.mrid == ""                       # not a CGMES case: no mRID
    @test abs(te.s_est - 2.0) < 0.05 && isapprox(te.du_est, te.s_est * step; rtol = 1e-14)
    @test te.step_fixed == 2
    # the model started at neutral, so the row says where the tap came from
    @test te.step_model == 0 && te.deviation_steps == 2
    @test !te.out_of_range
    tf = res.tapFixation
    @test tf !== nothing && tf.fixed
    @test tf.dof_after == tf.dof_before + 1 && tf.k_removed == 1
    @test tf.j_after < 1e-12
    @test !tf.j_rise_exceeds_quantile && !tf.sequential && tf.j_simultaneous == tf.j_after
    @test res.objectiveJ == tf.j_after && res.dof == tf.dof_after
    # Delta-J notice with k and the 95 % quantile of chi2(1) (3.841)
    @test occursin("k = 1 step state(s) removed, 95 % quantile of chi2(1) = 3.841", tf.delta_j_notice)

    # 2) :pst, truth 2 steps of a declared degree-form changer (kind f, no
    # direction to give); until 0.60.0 this ran on the undeclared degree
    # grid of the constructor with alpha 90 set by hand
    degree(n) = (tn = _tap_gate_net(); applyTapNameplate!(tn.branchVec[3]; phase_step_deg = 1.25, phase_min_step = -24.0, phase_max_step = 24.0, phase_current_step = Float64(n), psi_deg = 90.0); tn)
    meas = _tap_truth_meas(degree(2))
    net = degree(0)
    rel = setTapEstimation!(net; trafo = 3, mode = :pst)
    @test rel.alpha_deg === nothing && rel.s0 == [0.0]
    res = run(net, meas)
    @test res.converged && res.iterations < 40
    te = res.tapEstimates[1]
    @test te.mode == :pst && te.kind === :linear && te.du_est === nothing
    @test abs(te.s_est - 2.0) < 0.05
    @test te.step_fixed == 2
    tf = res.tapFixation
    @test tf.dof_after == tf.dof_before + 1
    @test tf.j_after < 1e-12

    # 3) :both, declared pair: truth 2 fraction steps and -1 Delta-u step
    # along psi 30 (both changers divide the branch ratio)
    meas = _tap_truth_meas(_tap_gate_pair_net(2, -1; psi = 30.0))
    net = _tap_gate_pair_net(0, 0; psi = 30.0)
    setTapEstimation!(net; trafo = 3, mode = :both, alpha_deg = 30.0)
    res = run(net, meas)
    @test res.converged && res.iterations < 40
    @test [t.kind for t in res.tapEstimates] == [:ratio, :asymmetrical] && all(t -> t.mode == :both, res.tapEstimates)
    @test abs(res.tapEstimates[1].s_est - 2.0) < 1e-6 && abs(res.tapEstimates[2].s_est - (-1.0)) < 1e-6
    @test [t.step_fixed for t in res.tapEstimates] == [2, -1]
    tf = res.tapFixation
    @test tf.dof_after == tf.dof_before + 2 && tf.k_removed == 2   # both regulators leave the state
    @test tf.j_after < 1e-10
    # enabled = false and mode = :ratio keep the stored direction, so a
    # release after them estimates the same as the first release (until
    # 0.60.0 both set alpha to 0, and this release was refused as collinear)
    te = res.tapEstimates
    net = _tap_gate_pair_net(0, 0; psi = 30.0)
    setTapEstimation!(net; trafo = 3, mode = :both, alpha_deg = 30.0)
    setTapEstimation!(net; trafo = 3, enabled = false)
    setTapEstimation!(net; trafo = 3, mode = :ratio)
    @test net.branchVec[3].tap_est_alpha_deg == 30.0
    setTapEstimation!(net; trafo = 3, mode = :both)
    res2 = run(net, meas)
    te2 = res2.tapEstimates
    @test res2.converged && [t.step_fixed for t in te2] == [2, -1]
    @test isapprox(te2[1].s_est, te[1].s_est; atol = 1e-9) && isapprox(te2[2].s_est, te[2].s_est; atol = 1e-9)
    # alpha comes from the import: a different one, one on a changer
    # without direction, and a phase release without phase data are refused
    @test_throws ArgumentError setTapEstimation!(net; trafo = 3, mode = :both, alpha_deg = 60.0)
    @test_throws ArgumentError setTapEstimation!(degree(0); trafo = 3, mode = :pst, alpha_deg = 90.0)
    @test_throws ArgumentError setTapEstimation!(_tap_gate_net(); trafo = 3, mode = :pst)

    # 4) off-grid truth (2.4 fraction steps): the electrical estimate sits
    # between steps, the fixation rounds to 2, and the residual J after is
    # honestly nonzero (the model cannot represent a half-step position)
    # The J rise above the 95 % quantile of chi2(1) gives a warning and the
    # flag; with one step state there is no sequential fixation
    meas = truthmeas(2.4)
    net = _tap_gate_net()
    setTapEstimation!(net; trafo = 3, mode = :ratio)
    res = @test_logs (:warn, r"above the 95 % quantile 3\.841; one step state") match_mode = :any run(net, meas)
    @test res.converged
    @test res.tapFixation.j_rise_exceeds_quantile && !res.tapFixation.sequential
    te = res.tapEstimates[1]
    @test abs(te.s_est - 2.4) < 0.05
    @test te.step_fixed == 2
    tf = res.tapFixation
    @test tf.j_before < 1e-12                 # continuous fit absorbs it fully
    @test tf.j_after > 1e-6                   # fixed step cannot
    @test res.objectiveJ == tf.j_after
    # noise-free sigmas overstate the errors, so the off-grid remainder
    # stays INSIDE the band here: no verdict flip, no off-grid note
    @test tf.offgrid_residual == false

    # 5) :offgrid_tap_residual: noisy set, truth half a
    # step off the grid, tightened sigmas. The continuous fit passes the
    # band, the fixation must round half a step away and fails it :high;
    # the note marks that flip as off-grid truth, NOT bad data.
    tightσ = measurementStdDevs(vm = 0.0025, pinj = 0.5, qinj = 0.5, pflow = 0.5, qflow = 0.5, imag = 5.0)
    tnet = _tap_gate_net()
    br = tnet.branchVec[3]
    br.tap_ratio = br.ratio / (1.0 + 2.5 * step)
    ite, erg = runpf!(tnet, 40, 1e-12, 0; method = :rectangular)
    @test erg == 0
    meas = generateMeasurementsFromPF(tnet; includeImag = true, noise = true, stddev = tightσ, rng = Random.MersenneTwister(7))
    net = _tap_gate_net()
    setTapEstimation!(net; trafo = 3, mode = :ratio)
    res = @test_logs (:warn, r"above the 95 % quantile 3\.841; one step state") match_mode = :any run(net, meas)
    @test res.converged
    tf = res.tapFixation
    @test tf.fixed && tf.j_rise_exceeds_quantile
    @test Sparlectra._band_test_verdict(tf.j_before, tf.dof_before).reason in (:ok, :low)
    @test Sparlectra._band_test_verdict(tf.j_after, tf.dof_after).reason == :high
    @test tf.offgrid_residual == true

    # 6) the fixation uses the steps of the changer, so a truth on them
    # comes back as its own step with J after zero: a CGMES changer
    # (tap_ratio_grid :linear, ratio + n * tap_step) at both range ends, a
    # CGMES table with uneven points, nameplate data with a neutral ratio
    # off 1 at its range end, and a typed ratio model. On the fraction grid
    # these came back as other steps (13 and 19 for the CGMES ends, the
    # nameplate end clamped to a band computed as if the ratio were 1).
    gridnet = function (kind::Symbol)
      if kind === :typed
        return _tap_gate_net(taps = PowerTransformerTaps(Vn_kV = 110.0, step = 0, lowStep = -16, highStep = 16, neutralStep = 0, voltageIncrement_kV = 1.1))
      end
      n = _tap_gate_net()
      br = n.branchVec[3]
      if kind === :nameplate
        br.ratio = 0.95
        br.tap_ratio = 0.95
        applyTapNameplate!(br; tap_step = 0.0125, tap_min_step = -8.0, tap_max_step = 8.0)
      else
        # the fields the CGMES import sets for a 1 % changer at its neutral
        br.tap_ratio_grid = :linear
        br.tap_step = 0.01
        br.tap_min, br.tap_max = 0.84, 1.16
        if kind === :table
          br.tap_ratio_points = [0.9, 0.93, 0.97, 1.0, 1.02, 1.05, 1.1]
          br.tap_min, br.tap_max = 0.9, 1.1
        end
      end
      return n
    end
    for (kind, n, truth) in ((:linear, 16, 1.16), (:linear, -16, 0.84), (:table, 2, 1.05), (:table, -3, 0.9), (:nameplate, -8, 0.95 / 0.9), (:typed, 16, 1.16))
      tnet = gridnet(kind)
      tnet.branchVec[3].tap_ratio = truth
      meas = _tap_truth_meas(tnet)
      net = gridnet(kind)
      setTapEstimation!(net; trafo = 3, mode = :ratio)
      res = run(net, meas)
      @test res.converged
      te = res.tapEstimates[1]
      @test abs(te.s_est - n) < 0.05
      @test te.step_fixed == n
      @test !te.out_of_range
      @test res.tapFixation.j_after < 1e-10
    end
  end)() end

  return true
end

function test_state_estimation_tap_guards()::Bool
  # Release guards: a bridge transformer without
  # a voltage pin on its cut-off side freezes structurally; partial freezes
  # re-pack the state columns; a fully frozen release is bitwise identical
  # to no release at all.
  @testset "State estimation tap release guards" begin (function ()
    step = 0.00625

    function _radial_net(; p = 8.0, q = 2.0)
      net = _tap_gate_net()
      addBus!(net = net, busName = "L3", vn_kV = 10.0)
      addProsumer!(net = net, busName = "L3", type = "ENERGYCONSUMER", p = p, q = q)
      addPIModelTrafo!(net = net, fromBus = "L2", toBus = "L3", r_pu = 0.004, x_pu = 0.08, b_pu = 0.0, ratio = 1.0, shift_deg = 0.0, status = 1)
      net.branchVec[5].has_ratio_tap = true
      net.branchVec[5].ratio_tap_declared = true
      net.branchVec[5].tap_step = step
      return net
    end

    # truth 2 steps on the radial transformer, full measurement set. With
    # the far-side Vm row the step is estimated ("Tap step from the control
    # target" in test_state_estimation.jl)
    tnet = _radial_net()
    br = tnet.branchVec[5]
    br.tap_ratio = br.ratio / (1.0 + 2 * step)
    meas = _tap_truth_meas(tnet)

    # 1) the release WITHOUT the far-side voltage measurement. At the flat
    # start no current flows, the start test keeps the tap out
    # (radial_no_voltage_pin); at the converged state the losses of the
    # 8 MW load tie the far-side voltage level to the measured flows, the
    # recheck at the estimate (0.60.0) finds the column determinable and
    # estimates it again. With exact rows the estimate is the truth step 2,
    # but sigma_s from the row sigmas is several steps, above the bound of
    # 0.5 for a re-estimate: the changer keeps its transferred step 0 with
    # :weak_at_estimate. Until the bound it was fixed at 2; until the recheck
    # ran on a run without a fixation the tap stayed frozen here. The
    # recheck reports the weak re-estimate with an info line.
    idxL3 = 5   # bus L3 is the fifth bus of _radial_net
    measNoVm = [m for m in meas if !(m.typ == Sparlectra.VmMeas && m.busIdx == idxL3)]
    net = _radial_net()
    setTapEstimation!(net; trafo = 5, mode = :ratio)
    resE = @test_logs (:info, r"^runse!: recheck at the estimate: tap regulator .* estimated again at step \S+ with sigma_s \S+ steps \(bound 0\.5\), not taken over \(weak_at_estimate\), the transferred step 0 stays$") match_mode = :any with_state_estimation_config(max_iter = 40, tol = 1e-10) do
      runse!(net, measNoVm)
    end
    rowE = only(resE.tapEstimates)
    @test resE.converged && rowE.status === :not_estimated && rowE.reason === :weak_at_estimate && rowE.step_fixed == 0
    @test (est = match(r"estimated again at step (\S+) with sigma_s (\S+) steps", rowE.notice); est !== nothing && abs(parse(Float64, est[1]) - 2.0) < 1e-3 && parse(Float64, est[2]) >= 0.5)
    # the row keeps the continuous estimate and its sigma_s; the final
    # state comes from a new solve with the transferred step, so it is the
    # state of the same net with the changer not released, within the
    # tolerance of the solves (1e-6, the floor at jac_eps; the two runs stop
    # after different iterations, max |dV| 2.0e-9, J 0.0915 in both with a
    # relative difference of 1.3e-9; with the step fixed at 2 J is zero)
    @test isapprox(rowE.s_est, 2.0; atol = 1e-3) && rowE.sigma_s >= 0.5 && rowE.s_fixed == 0.0 && !rowE.fixed
    resN = with_state_estimation_config(() -> runse!(_radial_net(), measNoVm); max_iter = 40, tol = 1e-10)
    @test isapprox(resE.voltages, resN.voltages; atol = 1e-6) && isapprox(resE.objectiveJ, resN.objectiveJ; rtol = 1e-6)
    # without load nothing flows at the estimate either, the tap is not
    # determinable there: noisy rows (seed 11) give the estimate a small
    # current, the recheck finds a rank, the joint estimate does not
    # converge and the state before it is put back.
    # The frozen run is BITWISE identical to a run without any release
    # (stamp restored, also after that failed joint estimate)
    tnet = _radial_net(p = 0.0, q = 0.0)
    br = tnet.branchVec[5]
    br.tap_ratio = br.ratio / (1.0 + 2 * step)
    measNoVm = [m for m in _tap_truth_meas(tnet; noise = true) if !(m.typ == Sparlectra.VmMeas && m.busIdx == idxL3)]
    net = _radial_net(p = 0.0, q = 0.0)
    setTapEstimation!(net; trafo = 5, mode = :ratio)
    resF = with_state_estimation_config(max_iter = 40, tol = 1e-10) do
      runse!(net, measNoVm)
    end
    @test resF.converged
    @test resF.tapEstimates !== nothing && length(resF.tapEstimates) == 1
    @test resF.tapEstimates[1].reason == :radial_no_voltage_pin
    @test occursin("bridge transformer", resF.tapEstimates[1].notice)
    # the voltage hint of a changer the rank test kept out: measured minus
    # estimated |V| at the terminal with a Vm
    # row, here only L2 (bus 4) is left
    idxL2 = 4
    hint = match(r"voltage hint: measured minus estimated \|V\| at L2 (\S+) pu", resF.tapEstimates[1].notice)
    mL2 = only(m for m in measNoVm if m.typ == Sparlectra.VmMeas && m.busIdx == idxL2)
    @test hint !== nothing && abs(parse(Float64, hint[1]) - (mL2.value - abs(resF.voltages[idxL2]))) <= 5e-3 * abs(mL2.value - abs(resF.voltages[idxL2])) + 1e-15
    @test resF.tapEstimates[1].fixed == false
    @test resF.tapFixation === nothing   # no tap state entered the solve
    ref = with_state_estimation_config(max_iter = 40, tol = 1e-10) do
      runse!(_radial_net(p = 0.0, q = 0.0), measNoVm)
    end
    @test resF.objectiveJ == ref.objectiveJ
    @test resF.dof == ref.dof
    @test resF.voltages == ref.voltages

    # 2) freezes per regulator re-pack the state columns (unit level): the
    # phase regulator of a :both release loses its column, the following
    # :ratio release moves up; freezing the rest restores the stamps bitwise
    net = _tap_gate_pair_net(0, 0; psi = 30.0)
    net.branchVec[4].tap_step = step
    net.branchVec[4].ratio_tap_declared = true
    setTapEstimation!(net; trafo = 3, mode = :both)
    setTapEstimation!(net; trafo = 4, mode = :ratio)
    col0 = (length(net.nodeVec) - 1) + length(net.nodeVec) + 1
    map0, _, _ = Sparlectra._build_tap_state_map(net, col0, :auto)
    @test map0 !== nothing && map0.ncols == 3
    Ybus = createYBUS(net = net)
    Yref = copy(Matrix(Ybus))
    Sparlectra._tap_unstamp!(Ybus, net, map0)
    map0.trafos[1].frozen[2] = :not_observable
    m1, moved = Sparlectra._tap_repack(map0, net, Ybus)
    @test m1.ncols == 2 && isempty(moved)
    @test m1.trafos[1].cols == [col0, 0] && m1.trafos[2].cols == [col0 + 1]
    m1.trafos[1].frozen[1] = :not_observable
    m1.trafos[2].frozen[1] = :not_observable
    m2, moved2 = Sparlectra._tap_repack(m1, net, Ybus)
    @test m2 === nothing && length(moved2) == 2
    @test Matrix(Ybus) == Yref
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

# #381: the estimator reads its settings from the registry; a deviating run
# installs them for its duration and the registry is the same afterwards
function test_state_estimation_config_argument()::Bool
  @testset "SE settings from the registry, scoped overrides (#381)" begin (function ()
    scf_dir = joinpath(dirname(@__DIR__), "data", "scf")
    before = state_estimation_config()
    # the registry is the same object after an error inside a scoped run
    @test_throws ErrorException with_state_estimation_config(() -> error("boom"); max_iter = 1)
    @test state_estimation_config() === before
    @test_throws ArgumentError with_state_estimation_config(() -> nothing; no_such_setting = 1)
    # a case sidecar with state_estimation.* reaches the run through the
    # resolved configuration installed for the run, the way the service
    # does it; no set_sparlectra_config! involved
    dir = mktempdir()
    for f in ("sp_case5.scf.json", "sp_case5.measurements.csv", "sp_case5.measurements.baddata.csv")
      cp(joinpath(scf_dir, f), joinpath(dir, f))
    end
    # (case-scope keys only, issue #377: the elimination budget and threshold)
    write(joinpath(dir, "sp_case5.config.yaml"), "config_version: 1\nscope: case\ncase: sp_case5.scf.json\nstate_estimation:\n  max_eliminations: 0\n  k_eliminate: 100.0\n")
    resolved = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, joinpath(dir, "sp_case5.scf.json")).config
    @test resolved.state_estimation.max_eliminations == 0
    @test resolved.state_estimation.k_eliminate == 100.0
    net = importSCF(joinpath(dir, "sp_case5.scf.json"))
    readMeasurementTable!(net; file = joinpath(dir, "sp_case5.measurements.baddata.csv"), zero_injection = false)
    dside = with_sparlectra_config(() -> runse_diagnostics(net), resolved)
    @test isempty(dside.eliminations)
    @test state_estimation_config() === before
  end)() end
  return true
end

function run_legacy_state_estimation_tests()
  # the same wrapper as the list in run_state_estimation_tests: each function
  # runs with the expected warnings of the group and must return true
  tests = [
    ("W2 link allocation", test_state_estimation_link_allocation_w2),
    ("Island-wise SE", test_state_estimation_islands),
    ("Tap PF equivalence gate", test_state_estimation_tap_pf_equivalence),
    ("Tap roundtrip and fixation", test_state_estimation_tap_roundtrip),
    ("Tap release guards", test_state_estimation_tap_guards),
    ("Tap tests on their own finite-difference step", test_state_estimation_tap_tests_own_step),
    ("Run configuration as an argument (#381)", test_state_estimation_config_argument),
  ]
  for (name, testfn) in tests
    @testset "$name" begin (function ()
      @test _se_run_quiet(testfn) == true
    end)() end
  end
  return true
end
