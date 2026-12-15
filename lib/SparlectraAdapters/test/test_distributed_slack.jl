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
#
# file: test/test_distributed_slack.jl
# purpose: regression and feature tests for the distributed active-power
# slack (issue #192): off-path identity, conservation, REF equivalence,
# weight modes (pg/explicit/imported via MATPOWER APF), fallback behavior,
# Q-limit interaction, and independent per-island lambda_P.

# Small 4-bus test net: REF (external injection) + two PV generators + one
# PQ load. The deliberate P imbalance (70 MW load vs 50 MW scheduled
# generation plus losses) is what lambda_P must absorb.
function _dslack_testnet(; qmax_b2::Float64 = 50.0)
  net = Net(name = "dslack_test", baseMVA = 100.0)
  for b in ("B1", "B2", "B3", "B4")
    addBus!(net = net, busName = b, vn_kV = 110.0)
  end
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "B2", toBus = "B3", r_pu = 0.02, x_pu = 0.10, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "B3", toBus = "B4", r_pu = 0.01, x_pu = 0.06, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B4", r_pu = 0.03, x_pu = 0.12, b_pu = 0.02, status = 1)
  addProsumer!(net = net, busName = "B1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "B1")
  addProsumer!(net = net, busName = "B2", type = "GENERATOR", p = 30.0, vm_pu = 1.01, qMin = -50.0, qMax = qmax_b2, pMax = 100.0, pMin = 0.0)
  addProsumer!(net = net, busName = "B3", type = "GENERATOR", p = 20.0, vm_pu = 1.0, qMin = -50.0, qMax = 50.0, pMax = 100.0, pMin = 0.0)
  addProsumer!(net = net, busName = "B4", type = "ENERGYCONSUMER", p = 70.0, q = 20.0)
  return net
end

_dslack_vmva(net) = ([n._vm_pu for n in net.nodeVec], [n._va_deg for n in net.nodeVec])

# Per-bus P residual P_calc(V) - P_spec at the solved voltages. With
# distributed slack this must equal alpha .* lambda_P; classically it is the
# whole imbalance sitting on the REF bus.
function _dslack_p_residual(net)
  Y = Sparlectra.createYBUS(net = net, sparse = true, printYBUS = false)
  V = [n._vm_pu * cis(deg2rad(n._va_deg)) for n in net.nodeVec]
  return real.(Sparlectra.calc_injections(Y, V)) .- real.(Sparlectra.buildComplexSVec(net))
end

# MATPOWER fixture with the optional 21st gen column (APF). `apf2`/`apf3` are
# the participation factors of the two PV generators; the slack unit stays 0.
function _dslack_write_matpower_case(dir::String, name::String; apf2::Float64, apf3::Float64)
  path = joinpath(dir, name * ".m")
  write(path, """
function mpc = $(name)
mpc.version = '2';
mpc.baseMVA = 100;
mpc.bus = [
1 3 0 0 0 0 1 1.00 0 110 1 1.1 0.9;
2 2 0 0 0 0 1 1.01 0 110 1 1.1 0.9;
3 2 0 0 0 0 1 1.00 0 110 1 1.1 0.9;
4 1 70 20 0 0 1 1.00 0 110 1 1.1 0.9;
];
mpc.gen = [
1 0 0 300 -300 1.00 100 1 250 -250 0 0 0 0 0 0 0 0 0 0 $(0.0);
2 30 0 50 -50 1.01 100 1 100 0 0 0 0 0 0 0 0 0 0 0 $(apf2);
3 20 0 50 -50 1.00 100 1 100 0 0 0 0 0 0 0 0 0 0 0 $(apf3);
];
mpc.branch = [
1 2 0.01 0.08 0.02 0 0 0 0 0 1 -360 360;
2 3 0.02 0.10 0.02 0 0 0 0 0 1 -360 360;
3 4 0.01 0.06 0.02 0 0 0 0 0 1 -360 360;
1 4 0.03 0.12 0.02 0 0 0 0 0 1 -360 360;
];
""")
  return path
end

# Hand case with lossless lines: reference A scheduled 30 MW, PV B 20 MW,
# load C 80 MW. pg_weighted gives alpha 0.6/0.4 and lambda_P = 30 MW, so A
# delivers 48 MW and B 32 MW. With `link = true` B sits behind a closed bus
# link at A (bus "A2"), so the solver sees both units at one bus.
function _dslack_hand_net(; link::Bool = false)
  b = link ? "A2" : "B"
  net = Net(name = link ? "dslack_hand_link" : "dslack_hand", baseMVA = 100.0)
  for name in ("A", b, "C")
    addBus!(net = net, busName = name, vn_kV = 110.0)
  end
  addPIModelACLine!(net = net, fromBus = "A", toBus = "C", r_pu = 0.0, x_pu = 0.1, b_pu = 0.0, status = 1)
  if link
    addLink!(net = net, fromBus = "A", toBus = b, status = 1)
  else
    addPIModelACLine!(net = net, fromBus = b, toBus = "C", r_pu = 0.0, x_pu = 0.1, b_pu = 0.0, status = 1)
  end
  addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", p = 30.0, vm_pu = 1.0, va_deg = 0.0, referencePri = "A")
  addProsumer!(net = net, busName = b, type = "SYNCHRONOUSMACHINE", p = 20.0, vm_pu = 1.0)
  addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 80.0, q = 0.0)
  return net
end

# Pg and Pg eff cells (MW) of one bus row of the printed bus table, NaN for
# an empty cell.
function _dslack_table_pg(rendered::String, bus::String)
  lines = split(rendered, '\n')
  header = strip.(split(lines[findfirst(l -> occursin("Pg eff MW", l), lines)], '|'))
  row = strip.(split(lines[findfirst(l -> length(split(l, '|')) > 3 && strip(split(l, '|')[3]) == bus, lines)], '|'))
  cell(name) = something(tryparse(Float64, row[findfirst(==(name), header)]), NaN)
  return cell("Pg [MW]"), cell("Pg eff MW")
end

# Two electrically disconnected islands, each with its own reference and one
# PV participant, so the per-island lambda_P values must be independent.
function _dslack_two_island_net()
  net = Net(name = "dslack_islands", baseMVA = 100.0)
  for b in ("A1", "A2", "A3", "C1", "C2", "C3")
    addBus!(net = net, busName = b, vn_kV = 110.0)
  end
  addPIModelACLine!(net = net, fromBus = "A1", toBus = "A2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "A2", toBus = "A3", r_pu = 0.02, x_pu = 0.10, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "C1", toBus = "C2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "C2", toBus = "C3", r_pu = 0.02, x_pu = 0.10, b_pu = 0.02, status = 1)
  addProsumer!(net = net, busName = "A1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "A1")
  addProsumer!(net = net, busName = "A2", type = "GENERATOR", p = 30.0, vm_pu = 1.0, qMin = -50.0, qMax = 50.0)
  addProsumer!(net = net, busName = "A3", type = "ENERGYCONSUMER", p = 50.0, q = 10.0)
  addProsumer!(net = net, busName = "C1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "C1")
  addProsumer!(net = net, busName = "C2", type = "GENERATOR", p = 10.0, vm_pu = 1.0, qMin = -50.0, qMax = 50.0)
  addProsumer!(net = net, busName = "C3", type = "ENERGYCONSUMER", p = 20.0, q = 5.0)
  return net
end

function run_distributed_slack_tests()
  @testset "Distributed slack (#192)" begin (function ()
    # Classical baseline shared by several sub-tests.
    net0 = _dslack_testnet()
    _, erg0 = runpf_rectangular!(net0, 30, 1e-8, 0)
    @test erg0 == 0
    vm0, va0 = _dslack_vmva(net0)
    resid0 = _dslack_p_residual(net0)
    # Classically the REF bus absorbs the whole imbalance alone.
    @test abs(sum(resid0) - resid0[1]) < 1e-7

    @testset "modes: imported via MATPOWER APF column" begin (function ()
      dir = mktempdir()
      path_apf = _dslack_write_matpower_case(dir, "case4_apf", apf2 = 0.75, apf3 = 0.25)
      path_zero = _dslack_write_matpower_case(dir, "case4_apf_zero", apf2 = 0.0, apf3 = 0.0)
      net_apf = SparlectraAdapters.createNetFromMatPowerFile(filename = path_apf)
      net_zero = SparlectraAdapters.createNetFromMatPowerFile(filename = path_zero)
      # import-side arrival: positive APF lands, zero maps to unknown
      pf_by_gen = [ps.participationFactor for ps in net_apf.prosumpsVec if Sparlectra.isGenerator(ps)]
      @test any(==(0.75), skipmissing(replace(pf_by_gen, nothing => missing)))
      @test any(==(0.25), skipmissing(replace(pf_by_gen, nothing => missing)))
      @test all(pf === nothing for pf in (ps.participationFactor for ps in net_zero.prosumpsVec if Sparlectra.isGenerator(ps)))
      # enabled with :imported: shares proportional to APF (0.75 : 0.25)
      net_imp = SparlectraAdapters.createNetFromMatPowerFile(filename = path_apf)
      _, ergi = runpf_rectangular!(net_imp, 30, 1e-8, 0; distributed_slack_enabled = true, distributed_slack_p_mode = :imported)
      @test ergi == 0
      resid = _dslack_p_residual(net_imp)
      @test isapprox(resid[2] / resid[3], 3.0; atol = 1e-4)
    end)() end

  end)() end
end
