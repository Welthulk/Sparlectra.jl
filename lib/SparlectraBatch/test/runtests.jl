# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraBatch/test/runtests.jl
# purpose: tests of SparlectraBatch: the API of Sparlectra.Batch is exported
#          unchanged; run_n1 gives the hand-derived result on a radial
#          four-bus net and the result of runContingencies! on a shipped
#          case; run_n2 covers every branch pair; the code blocks of the
#          README run as written, among them a scenario set and a QSTS run
#          through the names of this package.

using Test
using Sparlectra
using SparlectraBatch

const CASE14 = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")

# the julia code blocks of a Markdown file, in order
function julia_blocks(path::AbstractString)::Vector{String}
  return [String(m.captures[1]) for m in eachmatch(r"```julia\n(.*?)```"s, read(path, String))]
end

@testset "SparlectraBatch" begin
  @testset "exports the API of Sparlectra.Batch" begin (function ()
    unchanged(name) = isdefined(SparlectraBatch, name) && getfield(SparlectraBatch, name) === getfield(Sparlectra.Batch, name)
    @test [name for name in names(Sparlectra.Batch) if name !== :Batch && !unchanged(name)] == Symbol[]
    @test :runContingencies! in names(SparlectraBatch)
    @test :run_n1 in names(SparlectraBatch) && :run_n2 in names(SparlectraBatch)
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
    r = run_n1(CASE14; parallel_enabled = false)
    net = importSCF(CASE14)
    direct = runContingencies!(net, generateN1Branches(net); parallel_enabled = false)
    @test length(r.results) == length(direct) > 0
    @test [x.converged for x in r.results] == [x.converged for x in direct]
    @test [x.shed_load_mw for x in r.results] == [x.shed_load_mw for x in direct]
    @test r.report.n_converged == count(x -> x.converged, direct)
  end)() end

  @testset "run_n2 on a shipped case" begin (function ()
    net = importSCF(CASE14)
    n = length(generateN1Branches(net))
    r = run_n2(CASE14; parallel_enabled = false)
    @test length(r.results) == div(n * (n - 1), 2)
    @test r.report.n_cases == length(r.results)
    @test r.report.n_converged == count(x -> x.converged, r.results)
    # the feeder has load only: a pair that cuts it off sheds its load and the
    # rest is solved
    @test r.report.n_converged == r.report.n_cases
    @test maximum(x -> x.shed_load_mw, r.results) == 26.0
    @test_throws ArgumentError run_n2(CASE14; max_pairs = 10)
  end)() end

  @testset "the README examples run as written" begin (function ()
    # N-1 and N-2, a scenario set and the shipped day series as a QSTS run
    blocks = julia_blocks(joinpath(pkgdir(SparlectraBatch), "README.md"))
    @test length(blocks) == 3
    # the installation block is not run
    for code in filter(b -> !occursin("Pkg.add", b), blocks)
      m = Module()
      @test redirect_stdout(() -> (Base.include_string(m, code); true), devnull)
    end
  end)() end
end
