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

# file: test/test_remedial.jl
# purpose: remedial actions after an outage (runRemedialActions): the trial
#          against a network with outage and action built in by hand, the
#          choice of the smallest action, actions that cannot run, the
#          actions key of the scenarios block, serial against parallel

using Sparlectra, Sparlectra.Batch, Test

_remedial_case(name) = (case = read_scf_json(joinpath(pkgdir(Sparlectra), "data", "scf", name * ".scf.json")); (case, build_net(case), ScenarioIndex(case)))
_remedial_op(idx, id; kwargs...) = PatchOp(; target = idx.kind_by_id[id], id = id, kwargs...)
_remedial_run(args...; kwargs...) = redirect_stdout(() -> runRemedialActions(args...; kwargs...), devnull)

# loading in percent of every rated branch and the lowest voltage of a solved net
function _remedial_hand_values(net)
  calcNetLosses!(net)
  s(f) = hypot(f.pFlow, f.qFlow)
  load = maximum(100 * max(s(b.fBranchFlow), s(b.tBranchFlow)) / b.sn_MVA for b in net.branchVec if b.status == 1 && b.sn_MVA !== nothing)
  return (load, minimum(n._vm_pu for n in net.nodeVec))
end

"""
    run_remedial_tests()

Remedial actions on sp_case5 (one line out, the last line to Lindhof carries
122 percent), sp_case14 (voltages below 0.9 pu) and sp_case60.
"""
function run_remedial_tests()
  @testset "a trial equals the network with outage and action built in" begin (function ()
    # sp_case5: without Sandau_Borntal the 20 MW and 12 MW at Lindhof hang on
    # Steinau_Lindhof (30 MVA) alone
    case, net, idx = _remedial_case("sp_case5")
    line = component_id(idx, "Sandau_Borntal")
    ld = only(r.id for r in case.data.sym_load if r.p_specified == 12.0e6)
    act = RemedialAction("half the load at 20 kV", [_remedial_op(idx, ld; op = :scale, factor = 0.5)])
    out = Scenario(name = "Sandau_Borntal", ops = [_remedial_op(idx, line; op = :status, value = 0.0)])
    r = only(_remedial_run(net, ScenarioSet(scenarios = [out]); index = idx, actions = [act], tol = 1e-10))
    @test (r.status, r.action, r.after.converged) == (:remedied, act.name, true)
    for (res, with_action) in ((r.outage, false), (r.after, true))
      hand = read_scf_json(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case5.scf.json"))
      row = only(b for b in hand.data.line if b.id == line)
      row.from_status = row.to_status = 0
      if with_action
        l = only(b for b in hand.data.sym_load if b.id == ld)
        l.p_specified *= 0.5
        l.q_specified *= 0.5
      end
      n = build_net(hand)
      @test last(redirect_stdout(() -> runpf!(n, 30, 1e-10, 0; method = :rectangular), devnull)) == 0
      load, vmin = _remedial_hand_values(n)
      @test isapprox(res.max_branch_loading_pct, load; atol = 1e-6)
      @test isapprox(res.min_vm_pu, vmin; atol = 1e-8)
    end
    @test r.outage.max_branch_loading_pct > 120 && r.after.max_branch_loading_pct < 100
    t = only(r.trials)
    @test (t.admissible, t.load_mw, t.redispatch_mw, t.operations) == (true, 6.0, 0.0, 0)
    # the network of the caller is unchanged
    @test all(b -> b.status == 1, net.branchVec) && scf_roundtrip_field_diffs(build_net(case), net) == String[]
  end)() end

  @testset "the smallest action that helps is chosen" begin (function ()
    case, net, idx = _remedial_case("sp_case60")
    tap = component_id(idx, "Waldhof_110_20")
    unit(bus) = only(g.id for g in case.data.sym_gen if g.node == only(parse(Int, k) for (k, e) in case.sparlectra.extra if e isa AbstractDict && get(e, "name", "") == bus && any(nd -> nd.id == parse(Int, k), case.data.node)))
    load(bus) = only(g.id for g in case.data.sym_load if g.node == only(nd.id for nd in case.data.node if get(get(case.sparlectra.extra, string(nd.id), Dict()), "name", "") == bus))
    west, birk = unit("Westtal_110"), unit("Birkkamp_110")
    actions = [
      RemedialAction("half the load at Ostdorf", [_remedial_op(idx, load("Ostdorf_110"); op = :scale, factor = 0.5)]),
      RemedialAction("more at Westtal", [_remedial_op(idx, west; op = :set, field = :p, value = 60.0)]),
      RemedialAction("voltage at two units", [_remedial_op(idx, g; op = :set, field = :vm_pu, value = 1.04) for g in (birk, west)]),
      RemedialAction("tap at Waldhof", [_remedial_op(idx, tap; op = :set, field = :tap_pos, value = 6.0)]),
    ]
    res = _remedial_run(net, ScenarioSet(mode = :n1_all); index = idx, actions = actions)
    plain = redirect_stdout(() -> runScenarios!(net, ScenarioSet(mode = :n1_all); index = idx), devnull)
    @test [r.outage.name for r in res] == [p.name for p in plain]
    @test all(isequal(getfield(r.outage, f), getfield(p, f)) for (r, p) in zip(res, plain) for f in (:converged, :max_branch_loading_pct, :min_vm_pu, :shed_load_mw))
    by = Dict(r.outage.name => r for r in res)
    @test count(r -> r.status === :not_needed, res) == length(res) - 4
    @test all(r -> r.status !== :not_needed || (r.action === nothing && r.after === nothing && isempty(r.trials)), res)
    # both actions without active power help here, the one with a single
    # operation comes first; the order of the list does not matter
    w = by["Westtal_Nordsee"]
    @test (w.status, w.action) == (:remedied, "tap at Waldhof")
    @test [t.action for t in w.trials] == ["tap at Waldhof", "voltage at two units", "more at Westtal", "half the load at Ostdorf"]
    @test [t.admissible for t in w.trials] == [true, true, false, true]
    @test [(t.load_mw, t.redispatch_mw, t.operations) for t in w.trials] == [(0.0, 0.0, 1), (0.0, 0.0, 2), (0.0, 20.0, 0), (12.5, 0.0, 0)]
    # only less load helps after this outage
    @test (by["Ostdorf_Westtal"].status, by["Ostdorf_Westtal"].action) == (:remedied, "half the load at Ostdorf")
    # without that action the closest one is named, with its result
    few = _remedial_run(net, ScenarioSet(mode = :n1_all); index = idx, actions = actions[2:4])
    o = only(r for r in few if r.outage.name == "Ostdorf_Westtal")
    @test (o.status, o.action) == (:not_remedied, "voltage at two units")
    @test o.after.min_vm_pu > o.outage.min_vm_pu && !isempty(o.after.voltage_violations)
    # an action on a unit that is out is not tried and says why
    gone = only(r for r in res if !r.outage.converged)
    @test (gone.status, gone.action, gone.after) == (:not_remedied, nothing, nothing)
    @test count(t -> t.result === nothing && occursin("which is out", t.note), gone.trials) == 2

    # results of an earlier run are taken over, wrong ones refused
    again = _remedial_run(net, ScenarioSet(mode = :n1_all); index = idx, actions = actions, results = plain)
    @test [(r.status, r.action) for r in again] == [(r.status, r.action) for r in res]
    @test_throws ArgumentError _remedial_run(net, ScenarioSet(mode = :n1_all); index = idx, actions = actions, results = plain[2:end])
    # screened outages need no action, the trials are full solutions
    scr = _remedial_run(net, ScenarioSet(mode = :n1_all); index = idx, actions = actions, screening_mode = :flag)
    @test [(r.status, r.action) for r in scr] == [(r.status, r.action) for r in res]

    # a case list instead of a scenario set
    cases = [c for c in generateN1Branches(net; names = contingency_names(net, idx)) if c.name == "Westtal_Nordsee"]
    @test only(_remedial_run(net, cases; index = idx, actions = actions)).action == "tap at Waldhof"

    text = sprint(io -> printRemedialActions(io, res; trials = true))
    @test occursin("85 outage(s), 4 with a violation or load to supply again, 3 remedied", text) && occursin("tap at Waldhof", text)
    mktempdir() do d
      lines = readlines(writeRemedialActionsCSV(joinpath(d, "actions.csv"), res; format = "technical"))
      @test length(lines) == length(res) + 1
      @test startswith(lines[1], "name,kind,status,action,load_mw,redispatch_mw,operations,tried,")
      @test any(l -> startswith(l, "Westtal_Nordsee,branch,remedied,tap at Waldhof,"), lines)
    end
  end)() end

  @testset "an action that cuts off load does not count" begin (function ()
    # sp_case14 without Moorau_Dallwitz: Torfloh_20 falls below 0.9 pu. Opening
    # its lines takes the bus out of the check, and its load with it.
    case, net, idx = _remedial_case("sp_case14")
    torfloh = only(b for b in eachindex(net.nodeVec) if net.nodeVec[b].comp.cName == "Torfloh_20")
    ids = Sparlectra._scenario_ids_by_internal(idx)
    lines = [ids.branch[k] for k in eachindex(net.branchVec) if torfloh in (net.branchVec[k].fromBus, net.branchVec[k].toBus)]
    cut = RemedialAction("cut Torfloh off", [_remedial_op(idx, l; op = :status, value = 0.0) for l in lines])
    out = Scenario(name = "out", ops = [_remedial_op(idx, component_id(idx, "Moorau_Dallwitz"); op = :status, value = 0.0)])
    r = only(_remedial_run(net, ScenarioSet(scenarios = [out]); index = idx, actions = [cut]))
    t = only(r.trials)
    @test t.result.converged && isempty(t.result.voltage_violations) && t.result.shed_load_mw == 3.0
    @test (r.status, r.action, t.admissible) == (:not_remedied, nothing, false)
  end)() end

  @testset "load cut off by an outage is supplied again" begin (function ()
    # the scenarios of sp_case188 with the actions of the file
    case, net, idx = _remedial_case("sp_case188")
    set = scf_case_scenarios(case)
    res = Dict(r.outage.name => r for r in _remedial_run(net, set; index = idx))
    @test Dict(k => (r.status, r.action) for (k, r) in res) == Dict(
      "double_system_Eichried_Falkwik_out" => (:remedied, "20 MW from Falkwik to Rossbach"),
      "coupler_Birkloh_out" => (:not_needed, nothing),
      "block_trip_Falkwik" => (:not_needed, nothing),
      "cable_Alttal_Falkau_out" => (:remedied, "close tie Falkau_Sanddorf"),
      "line_Eichwik_Bornau_out" => (:remedied, "voltage at Osthof 1.04 pu"),
      "Falkwik_bus_coupler_1_out" => (:remedied, "split the busbar at Falkwik"),
      "unit_Osthof_out" => (:not_remedied, "close tie Falkau_Sanddorf"),
    )
    # the lost cable takes the load of its spur end off, nothing is violated;
    # the only action tried is the one that connects the bus again
    r = res["cable_Alttal_Falkau_out"]
    @test isempty(r.outage.overloads) && isempty(r.outage.voltage_violations)
    @test r.outage.shed_load_mw ≈ 0.6 && r.after.shed_load_mw == 0.0
    @test [t.action for t in r.trials] == ["close tie Falkau_Sanddorf"]
    # with outage and action built in by hand every bus is in service
    hand = deepcopy(net)
    named(n) = only(b for b in hand.branchVec if getCompName(b.comp) == n)
    spur, tie = named("Alttal_Falkau"), named("Falkau_Sanddorf")
    @test tie.status == 0
    spur.status = spur.from_status = spur.to_status = 0
    tie.status = tie.from_status = tie.to_status = 1
    @test last(redirect_stdout(() -> runpf!(hand, 40, 1.0e-10, 0), devnull)) == 0
    @test minimum(n._vm_pu for n in hand.nodeVec) ≈ r.after.min_vm_pu atol = 1.0e-5
    # another cable is lost: the tie brings none of its load back
    ids = Dict(getCompName(b.comp) => id for (b, id) in ((net.branchVec[k], id) for (id, k) in idx.internal_by_id if idx.kind_by_id[id] === :branch))
    other = first(b for b in net.branchVec if b.status == 1 && startswith(getCompName(b.comp), "Rossfeld_") == false && getCompName(b.comp) != "Alttal_Falkau" && net.nodeVec[b.toBus].comp.cVN == 20.0 && count(x -> x.status == 1 && b.toBus in (x.fromBus, x.toBus), net.branchVec) == 1)
    out = Scenario(name = "other", ops = [_remedial_op(idx, ids[getCompName(other.comp)]; op = :status, value = 0.0)])
    o = only(_remedial_run(net, ScenarioSet(scenarios = [out]); index = idx, actions = set.actions))
    @test o.outage.shed_load_mw > 0 && (o.status, o.trials) == (:not_needed, RemedialTrial[])
  end)() end

  @testset "what an action may use and what counts" begin (function ()
    # a load the scenario only scales is in service, so an action may use it
    case, net, idx = _remedial_case("sp_case5")
    ld = only(r.id for r in case.data.sym_load if r.p_specified == 12.0e6)
    line = _remedial_op(idx, component_id(idx, "Sandau_Borntal"); op = :status, value = 0.0)
    peak = Scenario(name = "line out at peak", ops = [line, _remedial_op(idx, ld; op = :scale, factor = 1.1)])
    half = RemedialAction("half the load", [_remedial_op(idx, ld; op = :scale, factor = 0.5)])
    r = only(_remedial_run(net, ScenarioSet(scenarios = [peak]); index = idx, actions = [half]))
    @test (r.status, r.action) == (:remedied, "half the load") && 99 < r.after.max_branch_loading_pct < 100
    # 0.55 * 12 MW and 12 MW - 5.4 MW are the same size: fewer operations win
    a = RemedialAction("scaled", [_remedial_op(idx, ld; op = :scale, factor = 0.45)])
    b = RemedialAction("set", [_remedial_op(idx, ld; op = :set, field = :p, value = 5.4), _remedial_op(idx, ld; op = :set, field = :q, value = 0.0)])
    for list in ([a, b], [b, a])
      @test only(_remedial_run(net, ScenarioSet(scenarios = [Scenario(name = "out", ops = [line])]); index = idx, actions = list)).action == "scaled"
    end

    # the generated unit outages hold the external grid as well
    _, net60, idx60 = _remedial_case("sp_case60")
    names = contingency_names(net60, idx60)
    tap = RemedialAction("tap", [_remedial_op(idx60, component_id(idx60, "Waldhof_110_20"); op = :set, field = :tap_pos, value = 6.0)])
    cases = vcat(generateN1Branches(net60; names = names), generateN1Generators(net60; names = names))
    listed = _remedial_run(net60, cases; index = idx60, actions = [tap])
    @test [(x.outage.name, x.status) for x in listed] == [(x.outage.name, x.status) for x in _remedial_run(net60, ScenarioSet(mode = :n1_all); index = idx60, actions = [tap])]
    # without an overload the voltage tells which action comes closest
    low = [c for c in cases if c.name == "Ostdorf_Westtal"]
    unit(p) = RemedialAction("unit at $(p) MW", [_remedial_op(idx60, 162; op = :set, field = :p, value = p)])
    o = only(_remedial_run(net60, low; index = idx60, actions = [unit(39.0), unit(41.0)]))
    @test (o.status, o.action) == (:not_remedied, "unit at 41.0 MW") && o.after.min_vm_pu > o.outage.min_vm_pu

    # sp_case9 with a weak line 8-9: opening the transformer of a unit helps,
    # but the unit is gone; less power from it is the action that counts
    _, net9, idx9 = _remedial_case("sp_case9")
    ends(k) = minmax(Int(net9.branchVec[k].fromBus), Int(net9.branchVec[k].toBus))
    branch(f, t) = only(k for k in eachindex(net9.branchVec) if ends(k) == (f, t))
    bus_of(id) = Int(net9.prosumpsVec[idx9.internal_by_id[id]].comp.cFrom_bus)
    ids = Sparlectra._scenario_ids_by_internal(idx9)
    g3 = only(id for (id, kind) in idx9.kind_by_id if kind === :generator && bus_of(id) == 3)
    trafo = _remedial_op(idx9, ids.branch[branch(3, 9)]; op = :status, value = 0.0)
    net9.branchVec[branch(8, 9)].sn_MVA = 85.0
    less = RemedialAction("less at bus 3", [_remedial_op(idx9, g3; op = :set, field = :p, value = 75.0)])
    out = Scenario(name = "6-9", ops = [_remedial_op(idx9, ids.branch[branch(6, 9)]; op = :status, value = 0.0)])
    c = only(_remedial_run(net9, ScenarioSet(scenarios = [out]); index = idx9, actions = [RemedialAction("open the transformer", [trafo]), less]))
    @test (c.status, c.action) == (:remedied, "less at bus 3")
    t = c.trials[1]
    @test (t.action, t.admissible) == ("open the transformer", false) && isempty(t.result.overloads) && startswith(t.note, "cuts off ")
    @test occursin("cuts off ", sprint(io -> printRemedialActions(io, [c]; trials = true)))
    # a unit behind the transformer that is out cannot be used either
    net9.branchVec[branch(7, 8)].sn_MVA = 10.0
    d = only(_remedial_run(net9, ScenarioSet(scenarios = [Scenario(name = "3-9", ops = [trafo])]); index = idx9, actions = [less]))
    @test d.status === :not_remedied && only(d.trials).result === nothing && endswith(only(d.trials).note, "which is out")
  end)() end

  @testset "actions in the scenarios block" begin (function ()
    _, net, idx = _remedial_case("sp_case14")
    tap = component_id(idx, "Wehrden_110_20")
    set = ScenarioSet(mode = :n1_branches, actions = [RemedialAction("tap", [_remedial_op(idx, tap; op = :set, field = :tap_pos, value = 2.0)])])
    d = scenario_set_dict(set)
    back = scenario_set_from_dict(Sparlectra.scf_json_parse(Sparlectra.scf_json_string(d)))
    @test length(back.actions) == 1 && back.actions[1].name == "tap" && back.actions[1].ops == set.actions[1].ops
    @test !haskey(scenario_set_dict(ScenarioSet(mode = :n1_branches)), "actions")
    # the set carries its actions into the run
    @test length(_remedial_run(net, back; index = idx)) == length(expand_scenarios(back, net, idx))
    @test_throws "no action given" _remedial_run(net, ScenarioSet(mode = :n1_branches); index = idx)
    # a wrong action is named, before anything is solved
    bad(name, ops) = _remedial_run(net, ScenarioSet(mode = :n1_branches); index = idx, actions = [RemedialAction(name, ops)])
    @test_throws "remedial action \"x\": empty op list" bad("x", PatchOp[])
    @test_throws "remedial action \"x\" op 1: unknown component id 999999" bad("x", [PatchOp(op = :status, target = :branch, id = 999999, value = 0.0)])
    # Moorau_110_20 has a tap controller
    @test_throws "is regulated by controller" bad("x", [_remedial_op(idx, component_id(idx, "Moorau_110_20"); op = :set, field = :tap_pos, value = 1.0)])
    # ids by name
    @test_throws "no component is called" component_id(idx, "nowhere")
    @test_throws "elements are called" component_id(idx, "Gen_110")
    @test_throws "no generator is called" component_id(idx, "Wehrden_110_20"; target = :generator)
  end)() end

  run_remedial_parallel_tests()
  return nothing
end

"""
    run_remedial_parallel_tests()

The same outages and actions serial and on threads.
"""
function run_remedial_parallel_tests()
  @testset "remedial actions: serial and parallel identical" begin (function ()
    _, net, idx = _remedial_case("sp_case60")
    actions = [RemedialAction("tap", [_remedial_op(idx, component_id(idx, "Waldhof_110_20"); op = :set, field = :tap_pos, value = 6.0)]),
      RemedialAction("coupler", [PatchOp(op = :status, target = :link, id = only(id for (id, k) in idx.kind_by_id if k === :link), value = 0.0)])]
    run(p) = _remedial_run(net, ScenarioSet(mode = :n1_all); index = idx, actions = actions, parallel_enabled = p)
    a, b = run(false), run(true)
    @test all(x.status === y.status && x.action == y.action && all(isequal(getfield(s.result, f), getfield(t.result, f)) for (s, t) in zip(x.trials, y.trials) for f in (:converged, :iterations, :max_branch_loading_pct, :min_vm_pu)) for (x, y) in zip(a, b))
  end)() end
  return nothing
end
