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

# file: lib/SparlectraAdapters/test/test_terminal_status.jl
# purpose: per-terminal branch status (r0.9.10, one-sided open branches):
#          the dangling-node reference anchor for lines and transformers,
#          bitwise equivalence of both-open with status 0, reuse-backend pattern
#          invalidation on terminal toggles, isolation of the open-side
#          bus, MATPOWER export shunt substitution, and the result surface
#          (flows, open-end voltage, table markers).

# Two-bus fixture: slack at A, the branch under test A -> B, optional load
# at B. The reference formulation keeps the FULL branch and adds a
# zero-injection auxiliary PQ bus at the open end (dangling-node
# formulation); for a pure pi branch both are exactly equivalent.
function _ts_line_net(name::String; to_status::Int = 1, from_status::Int = 1, load_at_b::Bool = false)
  net = Net(name = name, baseMVA = 100.0)
  addBus!(net = net, busName = "A", vn_kV = 380.0)
  addBus!(net = net, busName = "B", vn_kV = 380.0)
  addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.02, va_deg = 0.0)
  load_at_b && addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 20.0, q = 5.0)
  addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.02, x_pu = 0.16, b_pu = 0.9, g_pu = 0.004, status = 1, from_status = from_status, to_status = to_status)
  ok, msg = validate!(net = net)
  ok || error("fixture validation failed: $msg")
  return net
end

function run_terminal_status_tests()

  @testset "MATPOWER export: partial branch as status 0 plus exact Yin shunt" begin (function ()
    # three buses: A stays energized through A-C after the reimport turns
    # the partial branch fully off (its Yin travels as a bus shunt at A)
    net = Net(name = "ts_mpexport", baseMVA = 100.0)
    for b in ("A", "B", "C")
      addBus!(net = net, busName = b, vn_kV = 380.0)
    end
    addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.02, va_deg = 0.0)
    addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 25.0, q = 6.0)
    addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.02, x_pu = 0.16, b_pu = 0.9, g_pu = 0.004, status = 1, to_status = 0)
    addPIModelACLine!(net = net, fromBus = "A", toBus = "C", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
    ok, _ = validate!(net = net)
    @test ok
    _, erg = runpf!(net, 30, 1e-12, 0)
    @test erg == 0
    calcNetLosses!(net)
    vm_a = get_bus_vm_pu(net, "A")
    vm_c = get_bus_vm_pu(net, "C")
    dir = mktempdir()
    path = joinpath(dir, "ts_mpexport.m")
    writeMatpowerCasefile(net, path)
    txt = read(path, String)
    @test occursin("open_terminal=to", txt)
    net2 = createNetFromMatPowerFile(filename = path)
    _, erg2 = runpf!(net2, 30, 1e-12, 0)
    @test erg2 == 0
    # same voltages as the native net (shunt substitution correct); the
    # partial state itself is lost by design (branch back as out of
    # service plus a shunt)
    vms2 = sort([n._vm_pu for n in net2.nodeVec if !(n.busIdx in net2.isoNodes)])
    vms1 = sort([vm_a, vm_c])
    @test isapprox(vms2, vms1; atol = 1e-8)
    @test all(br -> Sparlectra.branch_terminal_state(br) in (:closed, :open), net2.branchVec)
  end)() end

  @testset "CGMES roundtrip preserves the terminal flags" begin (function ()
    # a net with one partially open line and one partially open 2WT plus
    # enough closed topology to stay importable
    net = Net(name = "ts_cgmes", baseMVA = 100.0)
    for (b, v) in (("A", 380.0), ("B", 380.0), ("C", 380.0), ("L", 110.0))
      addBus!(net = net, busName = b, vn_kV = v)
    end
    addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
    addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 15.0, q = 4.0)
    addPIModelACLine!(net = net, fromBus = "A", toBus = "C", r_pu = 0.01, x_pu = 0.08, b_pu = 0.1, status = 1)
    addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.02, x_pu = 0.16, b_pu = 0.6, status = 1, to_status = 0)
    addPIModelTrafo!(net = net, fromBus = "C", toBus = "L", r_pu = 0.004, x_pu = 0.1, b_pu = 0.02, status = 1, ratio = 1.0, to_status = 0)
    ok, _ = validate!(net = net)
    @test ok
    _, erg = runpf!(net, 30, 1e-10, 0)
    @test erg == 0
    calcNetLosses!(net)
    dir = mktempdir()
    files = writeCGMESFiles(net; path = dir)
    res = importCGMES(path = dir, name = "ts_cgmes_rt")
    states = sort([Sparlectra.branch_terminal_state(br) for br in res.net.branchVec])
    @test count(==(:closed), states) == 1
    @test count(s -> s in (:open_to, :open_from), states) == 2
    @test any(m -> occursin("one open terminal", m), res.messages)
  end)() end

  return true
end
