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

# file: lib/SparlectraBatch/test/runtests.jl
# purpose: tests of SparlectraBatch: the API of Sparlectra.Batch is exported
#          unchanged, and run_n1 gives the hand-derived result on a radial
#          four-bus net and the result of runContingencies! on a shipped case.

using Test
using Sparlectra
using SparlectraBatch

@testset "SparlectraBatch" begin
  @testset "exports the API of Sparlectra.Batch" begin (function ()
    for name in names(Sparlectra.Batch)
      name === :Batch && continue
      @test isdefined(SparlectraBatch, name)
      @test getfield(SparlectraBatch, name) === getfield(Sparlectra.Batch, name)
    end
    @test :runContingencies! in names(SparlectraBatch)
  end)() end

  @testset "run_n1 on a radial net" begin (function ()
    # A (reference) feeds B over a double line; B feeds the radial buses C
    # (7 MW load) and G (4 MW unit). Of the four outages only B-C cuts off
    # load: 7 MW at C. The double line keeps B supplied.
    net = Net(name = "n1_radial", baseMVA = 100.0)
    for b in ("A", "B", "C", "G")
      addBus!(net = net, busName = b, vn_kV = 110.0)
    end
    addProsumer!(net = net, busName = "A", type = "EXTERNALNETWORKINJECTION", referencePri = "A", vm_pu = 1.0, va_deg = 0.0)
    addProsumer!(net = net, busName = "B", type = "ENERGYCONSUMER", p = 20.0, q = 5.0)
    addProsumer!(net = net, busName = "C", type = "ENERGYCONSUMER", p = 7.0, q = 2.0)
    addProsumer!(net = net, busName = "G", type = "GENERATOR", p = 4.0, q = 1.0)
    addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "A", toBus = "B", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "B", toBus = "C", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
    addPIModelACLine!(net = net, fromBus = "B", toBus = "G", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
    ok, _ = validate!(net = net)
    @test ok
    r = run_n1(net; parallel_enabled = false)
    @test length(r.results) == 4
    @test all(x -> x.converged, r.results)
    @test sum(x -> x.shed_load_mw, r.results) == 7.0
    @test r.report.n_cases == 4
  end)() end

  @testset "run_n1 on a shipped case equals runContingencies!" begin (function ()
    case = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")
    r = run_n1(case; parallel_enabled = false)
    net = importSCF(case)
    direct = runContingencies!(net, generateN1Branches(net); parallel_enabled = false)
    @test length(r.results) == length(direct) > 0
    @test [x.converged for x in r.results] == [x.converged for x in direct]
    @test [x.shed_load_mw for x in r.results] == [x.shed_load_mw for x in direct]
    @test r.report.n_converged == count(x -> x.converged, direct)
  end)() end
end
