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

# file: lib/SparlectraAdapters/test/test_ucte_importer.jl
# purpose: tests of the UCTE-DEF adapter: the fixed-column reader, the
#          mapping rules on the demo file, the phase and angle regulation
#          and a loaded line against hand calculations, detection, the
#          front doors and the conversion to SCF

const _UCTE_DEMO = joinpath(dirname(@__DIR__), "data", "ucte_demo", "sp_ucte8.uct")

# a slack of 400 kV at A, the B side without load: only the transformer
# ratio sets the voltage of B
const _UCTE_SLACK_A = "AAAAAA11 A            0 3 400.00 0.00000 0.00000 0.00000 0.00000"
const _UCTE_NODE_B380 = "BBBBBB11 B            0 0        0.00000 0.00000 0.00000 0.00000"
const _UCTE_NODE_B220 = "BBBBBB21 B 220        0 0        0.00000 0.00000 0.00000 0.00000"
const _UCTE_PST = "AAAAAA11 BBBBBB11 1 0 380.0 380.0 1000. 0.2000 15.000  0.00000 0.0000   1600 PST"

function _ucte_file(dir::AbstractString, name::AbstractString, lines::Vector{String})::String
  path = joinpath(dir, name)
  write(path, join(lines, "\n") * "\n")
  return path
end

# solved voltage magnitude (pu) and angle (deg) of every bus by name
function _ucte_solve(path::AbstractString)
  net = createNetFromUCTEFile(path)
  _, erg = runpf!(net, 50, 1e-10, 0)
  vm = Dict(name => net.nodeVec[idx]._vm_pu for (name, idx) in net.busDict)
  va = Dict(name => net.nodeVec[idx]._va_deg for (name, idx) in net.busDict)
  return (net = net, erg = erg, vm = vm, va = va)
end

function run_ucte_importer_tests()
  @testset "UCTE reader and mapping rules" begin (function ()
    case = SparlectraAdapters.UCTEImporter.read_ucte(_UCTE_DEMO)
    @test case.format_version == "2007.05.01"
    @test (length(case.nodes), length(case.lines), length(case.transformers), length(case.regulations)) == (8, 6, 3, 2)
    @test only(case.exchanges).p_mw == 100.0
    @test case.nodes[end].country == "XX"
    msgs = String[]
    net = SparlectraAdapters.UCTEImporter.build_net(case; messages = msgs)
    idx(name) = net.busDict[name]
    # nominal voltage from the 7th character of the node code
    @test [Sparlectra.getNodeVn(net.nodeVec[idx(b)]) for b in ("DNORDA11", "DSUEDA21", "DWESTA51", "XDEFR011")] == [380.0, 220.0, 110.0, 380.0]
    # generation negative in the file, positive in Sparlectra; the Q limits
    # of the file (min -100, max 100 as generation) give the band -100..100
    gen = only(p for p in net.prosumpsVec if Sparlectra.getPosumerBusIndex(p) == idx("DSUEDA21") && Sparlectra.isGenerator(p))
    @test (gen.pVal, gen.minQ, gen.maxQ) == (150.0, -100.0, 100.0)
    # equal Q limits (20/20) leave the band open, with one notice
    gen52 = only(p for p in net.prosumpsVec if Sparlectra.getPosumerBusIndex(p) == idx("DWESTA52"))
    @test gen52.minQ === nothing && gen52.maxQ === nothing
    @test any(occursin("reactive band open: DWESTA52", m) for m in msgs)
    # the coupler (status 2) is a closed bus link
    @test length(net.linkVec) == 1 && net.linkVec[1].status == 1
    # status 8 is out of service, the parallel line of order 1 in service
    st = sort([br.status for br in net.branchVec if Set((br.fromBus, br.toBus)) == Set((idx("DOSTEA11"), idx("DSUEDA11")))])
    @test st == [0, 1]
    # X = 0.01 ohm is raised to 0.05 ohm: x_pu = 0.05 / (380^2 / 100)
    tie = only(br for br in net.branchVec if Set((br.fromBus, br.toBus)) == Set((idx("DNORDA11"), idx("XDEFR011"))))
    @test tie.x_pu ≈ 0.05 / 1444.0 rtol = 1e-12
    @test any(occursin("raised to the format minimum", m) for m in msgs)
    # transformers run from the regulated node 2 to node 1; 220/115 kV on
    # 220/110 kV nodes: base ratio (115 * 220) / (220 * 110)
    t2 = only(br for br in net.branchVec if (br.fromBus, br.toBus) == (idx("DWESTA51"), idx("DSUEDA22")))
    @test t2.ratio ≈ 115.0 / 110.0 rtol = 1e-12
    @test t2.x_pu ≈ 40.0 / (220.0^2 / 100.0) rtol = 1e-12
    # the slack holds 400 kV, the units their setpoints, the coupled busbar
    # the voltage of its partner
    _, erg = runpf!(net, 50, 1e-10, 0)
    @test erg == 0
    vm(b) = net.nodeVec[idx(b)]._vm_pu
    @test vm("DNORDA11") ≈ 400.0 / 380.0 atol = 1e-10
    @test vm("DSUEDA21") ≈ 225.0 / 220.0 atol = 1e-10
    @test vm("DWESTA52") ≈ 112.0 / 110.0 atol = 1e-10
    @test vm("DSUEDA22") ≈ vm("DSUEDA21") atol = 1e-10
  end)() end

  # the format has no shunt element: a reactor or a capacitor is a line with
  # R = X = 0, its B is a shunt at the joined bus
  @testset "UCTE shunt written as a line without impedance" begin (function ()
    mktempdir() do d
      # -346.260 uS at 380 kV: a reactor of 50.0 MVAr at 380 kV
      build(status, b, shunt = "AAAAAA11") = begin
        line(n1, n2, k, st, r, x, b, name) = string(n1, " ", n2, " ", k, " ", st, " ", rpad(r, 6), " ", rpad(x, 6), " ", lpad(b, 8), "   2000 ", name)
        node = "RRRRRR11 REACTOR      0 0 380.00 0.00000 0.00000 0.00000 0.00000"
        p = _ucte_file(d, "shunt.uct", ["##C 2007.05.01", "##N", "##ZAA", _UCTE_SLACK_A, _UCTE_NODE_B380, node, "##L",
                                        line("AAAAAA11", "BBBBBB11", 1, 0, "3.0000", "30.000", "0.0000", "LINE"), line("BBBBBB11", shunt, 1, status, "0.0000", "0.0000", b, "REACTOR 1")])
        msgs = String[]
        net = createNetFromUCTEFile(p; messages = msgs)
        _, erg = runpf!(net, 50, 1e-10, 0)
        @test erg == 0
        (net = net, msgs = msgs, v = net.nodeVec[net.busDict["BBBBBB11"]]._vm_pu)
      end
      plain = build(0, "0.0000", "RRRRRR11")
      @test isempty(plain.net.shuntVec)
      with = build(0, "-346.260", "RRRRRR11")
      sh = only(with.net.shuntVec)
      @test sh.comp.cName == "REACTOR 1"
      @test imag(sh.y_pu_shunt) ≈ -0.5 atol = 1e-5
      @test any(m -> occursin("mapped as a bus link, reactor of -50.0 MVAr at 1 pu on BBBBBB11", m), with.msgs)
      # hand calculation at no load: V_B = V_A / |1 + z (jb)|, z = (3 + j30) / 1444
      z = complex(3.0, 30.0) / 1444.0
      @test plain.v ≈ 400.0 / 380.0 atol = 1e-9
      @test with.v ≈ (400.0 / 380.0) / abs(1 + z * im * imag(sh.y_pu_shunt)) atol = 1e-8
      # a capacitor raises the voltage, out of service there is no shunt
      @test build(0, "346.2600", "RRRRRR11").v > plain.v
      off = build(8, "-346.260", "RRRRRR11")
      @test isempty(off.net.shuntVec)
      # the same device as a line from the node to itself
      loop = build(0, "-346.260", "BBBBBB11")
      @test loop.v ≈ with.v atol = 1e-10
      @test isempty(loop.net.linkVec)
    end
  end)() end

  @testset "UCTE regulation against the format formulas" begin (function ()
    mktempdir() do d
      # hand calculation, UCTE-DEF chapter 4 with node 2 = (U2/U1) / rho *
      # exp(j alpha) * node 1 at no load
      # asymmetrical, theta = 60 deg, n' = 5, du = 1.5 %:
      #   alpha = atan(n'du sin(theta) / (1 + n'du cos(theta)))
      #   rho = 1 / sqrt((n'du sin(theta))^2 + (1 + n'du cos(theta))^2)
      a = 5 * 0.015
      alpha = atand(a * sind(60.0) / (1 + a * cosd(60.0)))
      rho = 1 / sqrt((a * sind(60.0))^2 + (1 + a * cosd(60.0))^2)
      p = _ucte_file(d, "asym.uct", ["##C 2007.05.01", "##N", "##ZAA", _UCTE_SLACK_A, _UCTE_NODE_B380, "##T", _UCTE_PST, "##R",
                                     "AAAAAA11 BBBBBB11 1                    1.500 60.00 12   5       ASYM"])
      r = _ucte_solve(p)
      @test r.erg == 0
      @test r.vm["BBBBBB11"] ≈ 400.0 / rho / 380.0 atol = 1e-9
      @test r.va["BBBBBB11"] ≈ alpha atol = 1e-7
      # symmetrical, n' = -3, du = 2 %: alpha = 2 atan(n'du / 2), rho = 1
      p = _ucte_file(d, "symm.uct", ["##C 2007.05.01", "##N", "##ZAA", _UCTE_SLACK_A, _UCTE_NODE_B380, "##T", _UCTE_PST, "##R",
                                     "AAAAAA11 BBBBBB11 1                    2.000 90.00 10  -3       SYMM"])
      r = _ucte_solve(p)
      @test r.vm["BBBBBB11"] ≈ 400.0 / 380.0 atol = 1e-9
      @test r.va["BBBBBB11"] ≈ 2 * atand(-3 * 0.02 / 2) atol = 1e-7
      # phase regulation on a 380/231 kV unit, n' = -2, du = 1.25 %:
      # rho = 1 / (1 + n'du), node 2 = 400 kV * 231 / 380 * (1 + n'du)
      p = _ucte_file(d, "phase.uct", ["##C 2007.05.01", "##N", "##ZAA", _UCTE_SLACK_A, _UCTE_NODE_B220, "##T",
                                      "AAAAAA11 BBBBBB21 1 0 380.0 231.0 500.0 0.4000 40.000  -2.0000 0.5000        T 380/220", "##R",
                                      "AAAAAA11 BBBBBB21 1 1.250 10  -2"])
      r = _ucte_solve(p)
      @test r.vm["BBBBBB21"] ≈ 400.0 * 231.0 / 380.0 * (1 - 2 * 0.0125) / 220.0 atol = 1e-9
      @test abs(r.va["BBBBBB21"]) < 1e-9
      # a ##TT table gives du, alpha, R and X per position: at n' = 5 the
      # angle 3.5 deg and |1 + du exp(j theta)| with du = 7 %
      p = _ucte_file(d, "table.uct", ["##C 2007.05.01", "##N", "##ZAA", _UCTE_SLACK_A, _UCTE_NODE_B380, "##T", _UCTE_PST, "##R",
                                      "AAAAAA11 BBBBBB11 1                    1.500 60.00 12   5       ASYM", "##TT",
                                      "AAAAAA11 BBBBBB11 1     4 0.2500 15.500 5.600 2.800",
                                      "AAAAAA11 BBBBBB11 1     5 0.3000 16.000 7.000 3.500"])
      r = _ucte_solve(p)
      @test r.va["BBBBBB11"] ≈ 3.5 atol = 1e-7
      @test r.vm["BBBBBB11"] ≈ 400.0 * abs(1 + 0.07 * cis(deg2rad(60.0))) / 380.0 atol = 1e-9
      br = only(r.net.branchVec)
      @test (br.r_pu, br.x_pu) == (0.3 / 1444.0, 16.0 / 1444.0)
    end
  end)() end

  @testset "UCTE loaded line against a hand calculation" begin (function ()
    mktempdir() do d
      p = _ucte_file(d, "line.uct", ["##C 2007.05.01", "##N", "##ZAA", _UCTE_SLACK_A,
                                     "BBBBBB11 B            0 0        300.000 80.0000 0.00000 0.00000", "##L",
                                     "AAAAAA11 BBBBBB11 1 0 4.0000 40.000  400.000   1800 LINE AB"])
      r = _ucte_solve(p)
      @test r.erg == 0
      # pi model on 380 kV and 100 MVA: z = (4 + j40) / 1444, B = 400 uS
      # total, half at each end; the load 300 + j80 MW at B; fixed point
      # V_B = V_A - z (conj(S_B / V_B) + j b/2 V_B)
      z = (4.0 + 40.0im) / 1444.0
      bh = 400e-6 * 1444.0 / 2
      va_ = 400.0 / 380.0 + 0im
      vb = va_
      for _ in 1:500
        vb = va_ - z * (conj((3.0 + 0.8im) / vb) + im * bh * vb)
      end
      @test r.vm["BBBBBB11"] ≈ abs(vb) atol = 1e-9
      @test r.va["BBBBBB11"] ≈ rad2deg(angle(vb)) atol = 1e-7
      # the slack infeed: P_A = Re(V_A conj(I_A)), I_A = (V_A - V_B) / z + j b/2 V_A
      sa = va_ * conj((va_ - vb) / z + im * bh * va_) * 100.0
      @test r.net.nodeVec[r.net.busDict["AAAAAA11"]]._pƩGen ≈ real(sa) atol = 1e-6
      # the current limit gives the rating sqrt(3) * 380 kV * 1800 A
      @test only(r.net.branchVec).sn_MVA ≈ sqrt(3.0) * 380.0 * 1.8 rtol = 1e-12
    end
  end)() end

  @testset "UCTE refusals, encoding and detection" begin (function ()
    mktempdir() do d
      head = ["##C 2007.05.01", "##N", "##ZAA", _UCTE_SLACK_A]
      R = SparlectraAdapters.UCTEImporter.read_ucte
      @test_throws ArgumentError R(_ucte_file(d, "code.uct", [head; "BBBBBBA1 B            0 0        0.00000 0.00000 0.00000 0.00000"]))
      @test_throws ArgumentError R(_ucte_file(d, "node.uct", [head; "##L"; "AAAAAA11 CCCCCC11 1 0 4.0000 40.000  400.000   1800 LINE AC"]))
      @test_throws ArgumentError R(_ucte_file(d, "block.uct", [head; "##Q"]))
      @test_throws ArgumentError R(_ucte_file(d, "twice.uct", [head; _UCTE_SLACK_A]))
      # a Latin-1 name is read by its columns
      latin = Vector{UInt8}(codeunits(join(head, "\n") * "\n"))
      append!(latin, codeunits("BBBBBB11 M"), [0xe4], codeunits("hren       0 0       0.00000 0.00000 0.00000 0.00000\n"))
      lp = joinpath(d, "latin.uct")
      write(lp, latin)
      @test R(lp).nodes[end].name == "M\u00e4hren"
      @test R(lp).nodes[end].node_type == 0
      # detection by extension and key line; a .uct without one is refused
      @test Sparlectra.detect_case_format(_UCTE_DEMO) === :ucte
      @test Sparlectra.can_import_case(UCTEAdapter, _UCTE_DEMO)
      bad = _ucte_file(d, "bad.uct", ["not a network"])
      @test !Sparlectra.can_import_case(UCTEAdapter, bad)
      @test_throws ArgumentError Sparlectra.detect_case_format(bad)
    end
  end)() end

  @testset "UCTE front doors and SCF conversion" begin (function ()
    cfg = load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
    imported = Sparlectra.import_case(_UCTE_DEMO, cfg)
    @test imported.format === :ucte
    @test length(imported.net.nodeVec) == 8
    run = redirect_stdout(devnull) do
      run_sparlectra(casefile = _UCTE_DEMO)
    end
    @test run isa Sparlectra.SparlectraRunResult
    case = SparlectraAdapters.UCTEImporter.read_ucte(_UCTE_DEMO)
    scf = SparlectraAdapters.convert_case(UCTEAdapter(), case, ucte_adapter_options(cfg))
    @test scf.sparlectra.meta["ucte_format_version"] == "2007.05.01"
    @test length(scf.sparlectra.meta["ucte_notices"]) == 2
    direct = createNetFromUCTEFile(_UCTE_DEMO)
    back = Sparlectra.build_net(scf)
    _, e1 = runpf!(direct, 50, 1e-10, 0)
    _, e2 = runpf!(back, 50, 1e-10, 0)
    @test (e1, e2) == (0, 0)
    for (name, i) in direct.busDict
      j = back.busDict[name]
      @test direct.nodeVec[i]._vm_pu ≈ back.nodeVec[j]._vm_pu atol = 1e-8
      @test direct.nodeVec[i]._va_deg ≈ back.nodeVec[j]._va_deg atol = 1e-6
    end
  end)() end

  # the estimator on a UCTE net: noise-free measurements of the power flow
  # (voltages, injections, flows at both ends) give the power flow state
  # back, across the coupler and both regulated transformers
  @testset "UCTE state estimation returns the power flow state" begin (function ()
    solved = createNetFromUCTEFile(_UCTE_DEMO)
    @test runpf!(solved, 50, 1e-10, 0)[2] == 0
    meas = generateMeasurementsFromPF(solved; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = false)
    est = createNetFromUCTEFile(_UCTE_DEMO)
    res = runse!(est, meas)
    @test res.converged
    @test res.dof > 0
    @test res.objectiveJ < 1e-10
    for (name, i) in solved.busDict
      j = est.busDict[name]
      @test est.nodeVec[j]._vm_pu ≈ solved.nodeVec[i]._vm_pu atol = 1e-8
      @test est.nodeVec[j]._va_deg ≈ solved.nodeVec[i]._va_deg atol = 1e-6
    end
  end)() end
end
