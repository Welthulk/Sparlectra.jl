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

# file: test/test_dc_powerflow.jl
# purpose: tests the standalone DC power flow (rundcpf!): reference values
#          for hand-verified and MATPOWER cases, phase shifters, islands,
#          config and dispatch wiring, and DC-seeded AC starts
#
# Tests the standalone DC power flow (rundcpf!, power_flow.solver=:dc):
# reference-value comparisons, phase-shifter (Pfinj) coverage, island
# handling, config/dispatch wiring, and the seed_ac_start convenience path.
#
# Reference angles/flows below were computed with a from-scratch,
# Sparlectra-code-independent plain-LinearAlgebra script (textbook DC-PF /
# MATPOWER makeBdc formula: b=1/(x*tap), Bbus[f,f]+=b etc., theta_slack=0),
# cross-checked by the exact power-balance identity (slack injection ==
# total load - other generation), which matches to machine precision in
# every case below. This is a self-consistency check against an
# independently-implemented reference, not an actual MATPOWER/Octave binary
# comparison (neither is available in this environment).

using Sparlectra
using Test

"""
    _dc3_net(; shift_deg=0.0) -> Net

Small 3-bus programmatic fixture (slack B1, PV generator + load at B2, pure
load at B3) used as the hand-verified DC-PF reference case. `shift_deg != 0`
replaces the B2-B3 line with a phase-shifting transformer of the same
series reactance, to exercise `Pfinj`.
"""
function _dc3_net(; shift_deg::Float64 = 0.0)::Net
  net = Net(name = "dc3", baseMVA = 100.0)
  addBus!(net = net, busName = "B1", vn_kV = 110.0)
  addBus!(net = net, busName = "B2", vn_kV = 110.0)
  addBus!(net = net, busName = "B3", vn_kV = 110.0)
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B2", r_pu = 0.02, x_pu = 0.08, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B3", r_pu = 0.03, x_pu = 0.12, b_pu = 0.0, status = 1)
  if shift_deg == 0.0
    addPIModelACLine!(net = net, fromBus = "B2", toBus = "B3", r_pu = 0.02, x_pu = 0.10, b_pu = 0.0, status = 1)
  else
    addPIModelTrafo!(net = net, fromBus = "B2", toBus = "B3", r_pu = 0.02, x_pu = 0.10, b_pu = 0.0, status = 1, ratio = 1.0, shift_deg = shift_deg)
  end
  addProsumer!(net = net, busName = "B1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.02, va_deg = 0.0, referencePri = "B1")
  addProsumer!(net = net, busName = "B2", type = "GENERATOR", p = 25.0, q = 0.0, vm_pu = 1.01)
  addProsumer!(net = net, busName = "B2", type = "ENERGYCONSUMER", p = 20.0, q = 10.0)
  addProsumer!(net = net, busName = "B3", type = "ENERGYCONSUMER", p = 45.0, q = 15.0)
  refreshBusTypesFromProsumers!(net)
  return net
end

function run_dc_powerflow_tests()
  @testset "Phase-shifter coverage (Pfinj)" begin (function ()
    net = _dc3_net(shift_deg = 5.0)
    report = rundcpf!(net)
    @test report.metadata.converged
    va = Dict(row.bus_name => row.va_deg for row in report.nodes)
    @test isapprox(va["B2"], 0.676342; atol = 1e-4)
    @test isapprox(va["B3"], -3.764710; atol = 1e-4)
    pf = Dict((row.from_bus, row.to_bus) => row.p_from_MW for row in report.branches)
    @test isapprox(pf[(1, 2)], -14.755488; atol = 1e-3)
    @test isapprox(pf[(1, 3)], 54.755488; atol = 1e-3)
    @test isapprox(pf[(2, 3)], -9.755488; atol = 1e-3)
    # Total real power is conserved (lossless): shifting redistributes flow,
    # it never changes the slack's required injection.
    slack_row = only(filter(row -> row.bus_name == "B1", report.nodes))
    @test isapprox(slack_row.p_gen_MW, 40.0; atol = 1e-6)
  end)() end

  @testset "Branch without series reactance: refused by rundcpf!, substituted in the DC start" begin (function ()
    # B2-B3 (r 0.02 pu) loses its reactance. MATPOWER makeBdc has no
    # susceptance for it; the DC start gives it max(|r|, floor):
    # b = 1 / 0.02 = 50 pu, and 1 / 1e-4 = 1e4 pu when r is 0 as well.
    net = _dc3_net()
    br = only(b for b in net.branchVec if (b.fromBus, b.toBus) == (2, 3))
    br.x_pu = 0.0
    @test_throws ArgumentError rundcpf!(deepcopy(net))
    Bbus, _, _ = Sparlectra.assemble_dc_bbus(net; zero_x_pu = 1e-4)
    @test Bbus[2, 3] == -50.0
    net_r0 = deepcopy(net)
    only(b for b in net_r0.branchVec if (b.fromBus, b.toBus) == (2, 3)).r_pu = 0.0
    @test Sparlectra.assemble_dc_bbus(net_r0; zero_x_pu = 1e-4)[1][2, 3] == -1e4
    # the DC start runs on the net and the AC solve converges from it
    Sparlectra._dc_seed_rectangular_angles!(net, PowerFlowConfig())
    @test all(isfinite(n._va_deg) for n in net.nodeVec)
    ite, erg = runpf!(net, 20, 1e-8, 0; opt_flatstart = false)
    @test erg == 0
  end)() end

  @testset "Island coverage: two independent islands" begin (function ()
    island_net = Net(name = "dc_islands", baseMVA = 100.0)
    for busName in ("A1", "A2", "B1", "B2")
      addBus!(net = island_net, busName = busName, vn_kV = 110.0)
    end
    addPIModelACLine!(net = island_net, fromBus = "A1", toBus = "A2", r_pu = 0.01, x_pu = 0.10, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = island_net, fromBus = "B1", toBus = "B2", r_pu = 0.01, x_pu = 0.10, b_pu = 0.0, status = 1)
    addProsumer!(net = island_net, busName = "A1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "A1")
    addProsumer!(net = island_net, busName = "A2", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
    addProsumer!(net = island_net, busName = "B1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "B1")
    addProsumer!(net = island_net, busName = "B2", type = "ENERGYCONSUMER", p = 8.0, q = 2.0)
    refreshBusTypesFromProsumers!(island_net)

    report = rundcpf!(island_net)
    @test report.metadata.converged
    pf = Dict((row.from_bus, row.to_bus) => row.p_from_MW for row in report.branches)
    # Each island's slack supplies exactly its own island's load (no cross-island coupling).
    @test isapprox(only(v for (k, v) in pf if k[1] in (1, 2) || k[2] in (1, 2)), 10.0; atol = 1e-6)
    @test isapprox(only(v for (k, v) in pf if k[1] in (3, 4) || k[2] in (3, 4)), 8.0; atol = 1e-6)
  end)() end

  @testset "Controller + DC solver rejection" begin (function ()
    # load_fixture_net: the shipped sp_case14 carries a REAL declared tap
    # controller, so the rejection is tested against the file's own
    # controller instead of one hand-attached to a downloaded case
    net = Sparlectra.importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case14.scf.json")))
    @test length(Sparlectra.collect_outer_controllers(net)) == 1

    cfg = Sparlectra.SparlectraConfig(powerflow = Sparlectra.PowerFlowConfig(solver = :dc), output = OutputConfig(logfile_results = :off))
    @test_throws ArgumentError run_sparlectra(net = net, config = cfg)
  end)() end

  @testset "run_sparlectra dispatch: power_flow.solver=:dc" begin (function ()
    cfg = Sparlectra.SparlectraConfig(powerflow = Sparlectra.PowerFlowConfig(solver = :dc), output = OutputConfig(logfile_results = :off))
    result = run_sparlectra(casefile = "sp_case5.scf.json", path = joinpath(dirname(@__DIR__), "data", "scf"), config = cfg)
    @test result.method === :dc
    @test result.final_converged
    @test result.diagnostics.solver === :dc
    # hand-checkable: 32 MW load minus the 12 MW PV machine, lossless DC
    slack_row = result.net.nodeVec[result.net.busDict["Sandau_110"]]
    @test isapprox(slack_row._pƩGen, 20.0; atol = 1e-6)
  end)() end

  @testset "angle_reference_deg is an exact uniform shift" begin (function ()
    net0 = _dc3_net()
    report0 = rundcpf!(net0)
    netr = _dc3_net()
    reportr = rundcpf!(netr; angle_reference_deg = 10.0)
    for (row0, rowr) in zip(report0.nodes, reportr.nodes)
      @test isapprox(rowr.va_deg, row0.va_deg + 10.0; atol = 1e-9)
    end
    # Flows are unaffected by a uniform reference shift (only angle *differences* matter).
    for (b0, br) in zip(report0.branches, reportr.branches)
      @test isapprox(br.p_from_MW, b0.p_from_MW; atol = 1e-9)
    end
    # a DC run fills the DC status of the net and leaves the AC one empty
    @test dc_pf_status(net0) !== nothing
    @test dc_pf_status(net0).solver === :dc
    @test Sparlectra.rectangular_pf_status(net0) === nothing
  end)() end

  @testset "seed_ac_start: DC-seeded AC Newton-Raphson solve" begin (function ()
    # load_fixture_net: property-style, runs on the shipped case
    net = load_fixture_net("sp_case5")
    report = rundcpf!(net; seed_ac_start = true)
    @test report.metadata.seed_ac_start === true
    @test report.metadata.ac_converged === true
    @test report.metadata.ac_iterations isa Int
    # net now holds the AC-converged solution, not the DC one: voltage
    # magnitudes are no longer flattened to 1.0 everywhere.
    @test any(!isapprox(n._vm_pu, 1.0; atol = 1e-9) for n in net.nodeVec)
    @test dc_pf_status(net) !== nothing
    @test dc_pf_status(net).numerical_converged
  end)() end

  @testset "DC start: imbalance shared by Pg, PV and PQ buses at the mean setpoint (sp_case9)" begin (function ()
    # Hand calculation on the shipped sp_case9.m. Generators: bus 1 (slack)
    # Pg 78.602 Vg 1.04, bus 2 Pg 150 Vg 1.025, bus 3 Pg 90 Vg 1.025; loads
    # 90 + 100 + 125 = 315 MW. Imbalance D = 318.602 - 315 = 3.602 MW.
    # Each generator bus is a stub behind one transformer (1-4 x 0.06 tap 1,
    # 2-7 x 0.065 tap 0.98, 3-9 x 0.06 tap 1.025), so the DC flow through it
    # is the bus injection and theta_g - theta_h = P_g * x * tap (pu).
    # MATPOWER dcpf (rundcpf!, on the SCF conversion sp_case9.scf.json): the slack injects 78.602 - 3.602 = 75 MW.
    # DC start: every generator gives up D * Pg / 318.602.
    # PV and PQ start magnitude: (1.04 + 1.025 + 1.025) / 3 = 1.03 pu, the
    # slack keeps 1.04.
    path = joinpath(dirname(@__DIR__), "data", "scf", "sp_case9.scf.json")
    bus_of(net) = Dict(get(net.busOrigIdxDict, k, k) => k for k in eachindex(net.nodeVec))
    factor = 1.0 - 3.602 / 318.602
    dtheta(net, b, g, h) = deg2rad(net.nodeVec[b[g]]._va_deg - net.nodeVec[b[h]]._va_deg)

    net_mp = Sparlectra.importSCF(path)
    rundcpf!(net_mp)
    b = bus_of(net_mp)
    @test isapprox(dtheta(net_mp, b, 1, 4), 0.75 * 0.06; atol = 1e-12)

    net = Sparlectra.importSCF(path)
    Sparlectra._dc_seed_rectangular_angles!(net, PowerFlowConfig())
    b = bus_of(net)
    @test isapprox(dtheta(net, b, 1, 4), 0.78602 * factor * 0.06; atol = 1e-12)
    @test isapprox(dtheta(net, b, 2, 7), 1.50 * factor * 0.065 * 0.98; atol = 1e-12)
    @test isapprox(dtheta(net, b, 3, 9), 0.90 * factor * 0.06 * 1.025; atol = 1e-12)
    @test net.nodeVec[b[1]]._vm_pu == 1.04
    @test all(isapprox(net.nodeVec[b[k]]._vm_pu, 1.03; atol = 1e-12) for k in 2:9)
    # the solve still holds the PV buses at their setpoints
    @test Sparlectra._bus_voltage_setpoints_from_prosumers(net)[[b[2], b[3]]] == [1.025, 1.025]

    # the flat start puts the PV and PQ buses at the same magnitude, angles flat
    V0, _ = Sparlectra.initialVrect(Sparlectra.importSCF(path); flatstart = true)
    @test V0[b[1]] == 1.04 + 0.0im
    @test all(isapprox(V0[b[k]], 1.03 + 0.0im; atol = 1e-12) for k in 2:9)

    # a Q limit that moves the PV bus 2 to PQ does not move the mean: the
    # regulating machine still counts, (1.04 + 1.025 + 1.025) / 3 = 1.03 pu
    # before and after (the mean of the buses typed slack or PV after the
    # switch would be (1.04 + 1.025) / 2 = 1.0325 pu)
    net_q = Sparlectra.importSCF(path)
    b = bus_of(net_q)
    pq_before = Sparlectra._pq_start_magnitudes(net_q)
    Sparlectra.setNodeType!(net_q.nodeVec[b[2]], "PQ")
    @test Sparlectra.getNodeType(net_q.nodeVec[b[2]]) == Sparlectra.PQ
    pq_after = Sparlectra._pq_start_magnitudes(net_q)
    @test pq_after == pq_before
    @test all(isapprox(pq_after[b[k]], 1.03; atol = 1e-12) for k in 4:9)
    V0_q, _ = Sparlectra.initialVrect(net_q; flatstart = true)
    @test all(isapprox(V0_q[b[k]], 1.03 + 0.0im; atol = 1e-12) for k in 4:9)
  end)() end

  @testset "DC start: a part behind a switch-only bus starts at the mean of its power flow island" begin (function ()
    # A (reference, 1.05 pu) -- B, D -- E (regulating machine, 1.03 pu), and
    # the switch-only bus C between them: closed links B-C and C-D, no
    # branch at C. The branch-only marking types C Isolated. The power flow
    # contracts B, C and D onto one node, so A, B, C, D, E are one island
    # with the mean setpoint (1.05 + 1.03) / 2 = 1.04 pu.
    net = Net(name = "switch_only_bus", baseMVA = 100.0)
    for b in ("A", "B", "C", "D", "E")
      # the reference bus stores its magnitude, as an import writes it: the
      # DC start keeps the stored magnitude of the slack
      addBus!(net = net, busName = b, vn_kV = 110.0, vm_pu = b == "A" ? 1.05 : 1.0)
    end
    addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.0, x_pu = 0.1, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "D", toBus = "E", r_pu = 0.0, x_pu = 0.2, b_pu = 0.0, status = 1)
    # before the prosumers: addLink! wants both buses of one type
    addLink!(net = net, fromBus = "B", toBus = "C", status = 1)
    addLink!(net = net, fromBus = "C", toBus = "D", status = 1)
    addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.05, va_deg = 0.0, referencePri = "A")
    addProsumer!(net = net, busName = "E", type = "SYNCHRONOUSMACHINE", p = 30.0, vm_pu = 1.03, va_deg = 0.0)
    addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
    addProsumer!(net = net, busName = "D", type = "ENERGYCONSUMER", p = 40.0, q = 5.0)
    ok, msg = validate!(net = net)
    @test ok
    markIsolatedBuses!(net = net)
    a, b, c, d, e = (net.busDict[k] for k in ("A", "B", "C", "D", "E"))
    @test Sparlectra.getNodeType(net.nodeVec[c]) == Sparlectra.Isolated

    # the components of the net as it stands split at C: {A, B} holds the
    # reference alone (1.05), {D, E} the machine alone (1.03), C is in none
    @test Sparlectra.electricalIslandComponents(net) == [[a, b], [d, e]]
    @test Sparlectra._pq_start_magnitudes(net) == [1.05, 1.05, 1.0, 1.03, 1.03]
    # the islands of the power flow do not
    islands = first(Sparlectra._power_flow_islands(net))
    @test islands == [[a, b, c, d, e]]
    @test all(isapprox(v, 1.04; atol = 1e-12) for v in Sparlectra._pq_start_magnitudes(net; islands = islands))

    Sparlectra._dc_seed_rectangular_angles!(net, PowerFlowConfig())
    vm = [n._vm_pu for n in net.nodeVec]
    va = [n._va_deg for n in net.nodeVec]
    @test vm[a] == 1.05
    @test all(isapprox(vm[k], 1.04; atol = 1e-12) for k in (b, c, d, e))
    # B, C and D are one node. The schedule balances (the reference has no
    # scheduled Pg, loads 50 MW, machine 30 MW), so A feeds 20 MW over
    # x = 0.1 and E 30 MW over x = 0.2: theta_B = -0.2 * 0.1 rad,
    # theta_E - theta_D = 0.3 * 0.2 rad
    @test va[b] == va[c] == va[d]
    @test isapprox(deg2rad(va[b] - va[a]), -0.2 * 0.1; atol = 1e-12)
    @test isapprox(deg2rad(va[e] - va[d]), 0.3 * 0.2; atol = 1e-12)

    # the solve from this start ends where the flat start ends
    flat = deepcopy(net)
    it_flat, st_flat = redirect_stdout(() -> runpf!(flat, 30, 1e-10, 0; method = :rectangular, opt_flatstart = true), devnull)
    it_dc, st_dc = redirect_stdout(() -> runpf!(net, 30, 1e-10, 0; method = :rectangular, opt_flatstart = false), devnull)
    @test st_flat == 0
    @test st_dc == 0
    @test all(isapprox(net.nodeVec[k]._vm_pu, flat.nodeVec[k]._vm_pu; atol = 1e-8) for k in (a, b, c, d, e))
    @test all(isapprox(net.nodeVec[k]._va_deg, flat.nodeVec[k]._va_deg; atol = 1e-6) for k in (a, b, c, d, e))
  end)() end

  @testset "Config validation: solver=dc, dc.angle_reference_deg, dc_seed_unconditional" begin (function ()
    cfg_dc = Sparlectra.SparlectraConfig(Dict("power_flow" => Dict("solver" => "dc", "dc" => Dict("angle_reference_deg" => 3.5))))
    @test cfg_dc.powerflow.solver === :dc
    @test cfg_dc.powerflow.dc.angle_reference_deg == 3.5

    cfg_seed = Sparlectra.SparlectraConfig(Dict("power_flow" => Dict("start_mode" => Dict("dc_seed_unconditional" => true))))
    @test cfg_seed.powerflow.start_mode.dc_seed_unconditional === true
    @test cfg_seed.powerflow.solver === :rectangular

    # Redundant with solver=dc (the solver already is the standalone DC power flow).
    @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict("power_flow" => Dict("solver" => "dc", "start_mode" => Dict("dc_seed_unconditional" => true))))
    # Unsupported for solver=apslf.
    @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict("power_flow" => Dict("solver" => "apslf", "start_mode" => Dict("dc_seed_unconditional" => true))))
    # Mutually exclusive with the other rectangular-NR start-value source.
    @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict("power_flow" => Dict("apslf_start" => Dict("enabled" => true), "start_mode" => Dict("dc_seed_unconditional" => true))))
  end)() end

  @testset "closed busbar couplers are contracted" begin (function ()
    # the two sections of a CLOSED coupler are one DC node: on sp_case60
    # they get identical angles by construction (solved apart, they were
    # 3.1 deg off)
    rep60 = rundcpf!(load_fixture_net("sp_case60"))
    va = Dict(row.bus_name => row.va_deg for row in rep60.nodes)
    @test va["Neubach_110"] == va["Neubach_110b"]
    # warmup_casePST: the second section hangs on the link alone, so a
    # missing contraction splits off an island without reference; it
    # solves, and the lossless injections balance to zero
    rep_pst = rundcpf!(load_fixture_net("warmup_casePST"))
    @test rep_pst.metadata.converged
    @test isapprox(sum(row.p_gen_MW - row.p_load_MW for row in rep_pst.nodes), 0.0; atol = 1e-6)
  end)() end

end
