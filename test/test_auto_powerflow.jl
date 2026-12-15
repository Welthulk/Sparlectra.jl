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

# file: test/test_auto_powerflow.jl
# purpose: automatic power-flow mode: feature extraction on the four case
#          classes, ordered-rule decision engine, step-control exclusion,
#          escalation ladder with cap and skip reasons, Q-limit dimension,
#          hint generator ids, precedence, DC fallback, startup hint

function _autopf_features(f) # synthetic AutoPfFeatures with defaults
  d = Dict{Symbol,Any}(
    :n_bus => 100, :n_branch => 120, :n_ac_islands => 1, :rx_median => 0.3,
    :rx_p90 => 0.6, :share_r_gt_x => 0.1, :n_phase_shifters => 0, :n_pv => 20,
    :pv_share => 0.2, :n_q_zero_range => 0, :n_q_narrow_range => 0,
    :n_gen_with_q_limits => 10, :share_pv_with_limits => 1.0,
    :has_start_profile => false, :start_profile_plausible => false,
    :n_voltage_levels => 2,
  )
  merge!(d, Dict{Symbol,Any}(pairs(f)))
  return Sparlectra.AutoPfFeatures((d[k] for k in fieldnames(Sparlectra.AutoPfFeatures))...)
end

# a produced option set must never activate merit and trust-region together
# (transitive exclusion through autodamp is a validation error)
function _autopf_step_control_ok(options::AbstractDict)
  merit = get(options, "power_flow.merit.enabled", false) === true
  trust = get(options, "power_flow.trust_region.enabled", false) === true
  auto = get(options, "power_flow.autodamp", false) === true
  return !(merit && trust) && (!merit || auto) && !(trust && auto)
end

# The same exclusion rules as _autopf_step_control_ok, but on a PowerFlowConfig
# instead of an option dict: the escalation ladder hands configs around, not
# dicts, so the invariant has to be checkable on both sides.
function _autopf_config_step_control_ok(pf)
  merit = pf.merit.enabled
  trust = pf.trust_region.enabled
  return !(merit && trust) && (!merit || pf.autodamp) && !(trust && pf.autodamp)
end

function run_auto_powerflow_tests()

  @testset "feature extraction on the four case classes" begin (function ()
    cfg = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
    # class 1: small transmission case (load_fixture_net: the shipped
    # sp_case14 replaces the downloaded case14; 14 buses, machines with
    # Q bands, one synchronous island, all the features this classifier
    # reads)
    net14 = Sparlectra.import_case(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")), cfg; run_kind = :state_estimation).net
    f14 = Sparlectra.collect_auto_pf_features(net14)
    @test f14.n_bus == 14
    @test f14.n_ac_islands == 1
    @test f14.n_gen_with_q_limits > 0
    @test f14.rx_median > 0.0
    @test 0.0 <= f14.share_r_gt_x <= 1.0
    # class 2: phase-shifter case (tracked PST demo case)
    netpst = Sparlectra.import_case(joinpath(@__DIR__, "fixtures", "scf", "warmup_casePST.scf.json"), cfg; run_kind = :state_estimation).net
    fpst = Sparlectra.collect_auto_pf_features(netpst)
    @test fpst.n_phase_shifters >= 1
    # class 3: resistive network (R > X on every branch; test-local mutation
    # AFTER the read-only extraction contract was already exercised above)
    netres = Sparlectra.import_case(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")), cfg; run_kind = :state_estimation).net
    for br in netres.branchVec
      br.r_pu = 2.0 * abs(br.x_pu) + 0.01
    end
    fres = Sparlectra.collect_auto_pf_features(netres)
    @test fres.share_r_gt_x == 1.0
    @test fres.rx_median > 1.0
    # class 4: multi-island (open enough branches to isolate bus 14)
    netisl = Sparlectra.import_case(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")), cfg; run_kind = :state_estimation).net
    for br in netisl.branchVec
      (Int(br.fromBus) == 14 || Int(br.toBus) == 14) && (br.status = 0)
    end
    fisl = Sparlectra.collect_auto_pf_features(netisl)
    @test fisl.n_ac_islands >= 2
    # extraction is read-only on the untouched net: repeated calls agree
    @test Sparlectra.collect_auto_pf_features(net14) == f14
  end)() end

  @testset "decision rules (first match wins, exclusion by construction)" begin (function ()
    small = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 14,)))
    @test small.profile === :small_default
    assisted = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 300, has_start_profile = true, start_profile_plausible = true)))
    @test assisted.profile === :profile_assisted
    @test assisted.options["power_flow.start_mode.voltage_mode"] == "profile_blend"
    trans = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 300, share_r_gt_x = 0.05)))
    @test trans.profile === :transmission_flat
    @test trans.options["power_flow.start_mode.angle_mode"] == "dc"
    res = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 300, share_r_gt_x = 0.7, rx_median = 1.5)))
    @test res.profile === :resistive
    @test res.options["power_flow.start_current_iteration.enabled"] === true
    hard = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 5000,)))
    @test hard.profile === :hard_case
    # first match wins: a plausible profile beats the hard_case trigger
    both = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 5000, has_start_profile = true, start_profile_plausible = true)))
    @test both.profile === :profile_assisted
    # start-value core rule: plausible profile beats flat start everywhere
    @test !haskey(both.options, "power_flow.start_mode.flatstart")
    for d in (small, assisted, trans, res, hard, both)
      @test _autopf_step_control_ok(d.options)
      # the solver-internal rescue ladder stays active (calibration
      # sweep: case13659pegase converges only through it)
      @test !haskey(d.options, "power_flow.rescue")
      @test !isempty(d.reasons)
    end
    # islands gate independent of profile
    isl = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 14, n_ac_islands = 3)))
    @test isl.options["power_flow.islands.enabled"] === true
    # Q-limit dimension: no limits -> subsystem off; zero ranges -> locks
    noq = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 14, n_gen_with_q_limits = 0)))
    @test noq.options["power_flow.qlimits.enabled"] === false
    zq = Sparlectra.select_auto_pf_strategy(_autopf_features((n_bus = 14, n_q_zero_range = 2)))
    @test zq.options["power_flow.qlimits.guard_zero_range_mode"] == "lock_pq"
    @test zq.options["power_flow.qlimits.guard_narrow_range_mode"] == "lock_pq"
  end)() end


  @testset "stage builders: L4 locks, L5 gate, L6 seed-only" begin (function ()
    pf = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true).powerflow
    stages = Sparlectra._auto_pf_escalation_stages(pf)
    byid = Dict(s.id => s for s in stages)
    ev_chatter = (switching_events = 30, active_set_changes = 5, reenable_events = 0, switch_counts = Dict(5 => pf.qlimits.guard_max_switches + 2, 7 => 1))
    pf4, changed4 = byid[:L4_qlimit_relax].transform(pf, ev_chatter)
    @test 5 in pf4.qlimits.lock_pv_to_pq_buses
    @test !(7 in pf4.qlimits.lock_pv_to_pq_buses)
    @test pf4.qlimits.guard_freeze_after_repeated_switching
    @test any(c -> occursin("lock_pv_to_pq_buses", c), changed4)
    # L5 gate: evidence runs it, no evidence skips it with a stable reason
    ev_none = (switching_events = 0, active_set_changes = 0, reenable_events = 0, switch_counts = Dict{Int,Int}())
    @test byid[:L5_qlimit_mode].gate(ev_chatter, pf) == (true, "")
    @test byid[:L5_qlimit_mode].gate(ev_none, pf)[2] == "skipped_no_qlimit_evidence"
    pf5, _ = byid[:L5_qlimit_mode].transform(pf, ev_chatter)
    @test pf5.qlimits.enforcement_mode !== pf.qlimits.enforcement_mode
    # L6: APSLF is a seed only; the transform enables apslf_start and the
    # solver stays rectangular (label test). The stage used to be gated on
    # the AnalyticLoadFlow extension being loaded; the package is a required
    # dependency now, so the gate is always open
    @test byid[:L6_apslf_seed].gate(ev_none, pf) == (true, "")
    pf6, _ = byid[:L6_apslf_seed].transform(pf, ev_none)
    @test pf6.apslf_start.enabled
    @test pf6.solver === :rectangular
    @test occursin("apslf-seeded", Sparlectra._auto_pf_solver_label(pf6, nothing))
  end)() end

  @testset "hint generator: stable ids from synthetic diagnostics" begin (function ()
    ev(sc; se = 0, asc = 0) = (switching_events = se, active_set_changes = asc, reenable_events = 0, switch_counts = sc)
    f_no = _autopf_features((n_gen_with_q_limits = 0,))
    ids(h) = Set(x.id for x in h)
    h1 = Sparlectra.auto_pf_hints(f_no, ev(Dict{Int,Int}()), NamedTuple[]; converged = true)
    @test :q_no_limits_defined in ids(h1)
    f_zero = _autopf_features((n_q_zero_range = 2, n_q_narrow_range = 1))
    h2 = Sparlectra.auto_pf_hints(f_zero, ev(Dict{Int,Int}()), NamedTuple[]; converged = true)
    @test :q_zero_range_locked in ids(h2)
    @test :q_narrow_range in ids(h2)
    h3 = Sparlectra.auto_pf_hints(_autopf_features(NamedTuple()), ev(Dict(3 => 12)), NamedTuple[]; converged = true)
    @test :q_switching_frozen in ids(h3)
    attempts = NamedTuple[(stage = :L5_qlimit_mode, converged = true)]
    h4 = Sparlectra.auto_pf_hints(_autopf_features(NamedTuple()), ev(Dict{Int,Int}()), attempts; converged = true)
    @test :q_mode_pinned in ids(h4)
    h5 = Sparlectra.auto_pf_hints(_autopf_features(NamedTuple()), ev(Dict(4 => 2); se = 9), NamedTuple[]; converged = false)
    @test :q_failure_with_switching in ids(h5)
    for h in (h1..., h2..., h3..., h4..., h5...)
      @test h.id isa Symbol
      @test !isempty(h.text)
    end
  end)() end


  return nothing
end

function run_auto_powerflow_ladder_tests()
  # the escalation ladder and the DC fallback of the auto mode, run through
  # the service
    @testset "escalation ladder keeps the step-control exclusions (issue #5)" begin (function ()
      # A hard_case profile starts with autodamp AND merit, a consistent pair.
      # A ladder stage used to switch autodamp off while leaving merit on, and
      # runpf_rectangular! rightly refused with
      #   ArgumentError: merit_enabled=true requires autodamp=true
      # The profiles the suite exercised before (case14: profile_assisted,
      # small_default) never produced that pair, which is why nothing caught
      # it. warmup_casePST is the case that classifies as hard_case, and it is
      # tracked, so this runs everywhere.
      cfg = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
      case = joinpath(@__DIR__, "fixtures", "scf", "warmup_casePST.scf.json")
      net = redirect_stdout(devnull) do
        Sparlectra._import_sparlectra_net(case, nothing, cfg)
      end
      decision = Sparlectra.select_auto_pf_strategy(Sparlectra.collect_auto_pf_features(net))
      # the premise of the regression: if this case stops classifying as
      # hard_case the test silently stops testing anything
      @test decision.profile === :hard_case
      @test _autopf_step_control_ok(decision.options)

      pf = Sparlectra._apply_auto_pf_options(cfg.powerflow, decision.options, Set{String}())[1]
      @test _autopf_config_step_control_ok(pf)
      evidence = Sparlectra._auto_pf_qlimit_evidence(net)
      for stage in Sparlectra._auto_pf_escalation_stages(pf)
        open_gate, _ = stage.gate(evidence, pf)
        open_gate || continue
        pf = stage.transform(pf, evidence)[1]
        # the tuple form names the offending stage in the failure output
        @test (stage.id, _autopf_config_step_control_ok(pf)) == (stage.id, true)
      end
    end)() end


  return true
end
