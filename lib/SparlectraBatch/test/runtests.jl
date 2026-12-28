# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraBatch/test/runtests.jl
# purpose: tests of SparlectraBatch: the API of Sparlectra.Batch is exported
#          unchanged; run_n1 gives the hand-derived result on a radial
#          four-bus net and the result of runContingencies! on a shipped
#          case; run_n2 covers every branch pair; the scenario engine and the
#          QSTS tables answer through the names of this package; the code
#          blocks of the README run as written.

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
    for name in names(Sparlectra.Batch)
      name === :Batch && continue
      @test isdefined(SparlectraBatch, name)
      @test getfield(SparlectraBatch, name) === getfield(Sparlectra.Batch, name)
    end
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
    # N-2 on the same net: four branches give six pairs. Both lines A-B out
    # cut off everything behind B, and every pair with B-C sheds the 7 MW at C.
    p = run_n2(net; parallel_enabled = false)
    @test length(p.results) == 6
    @test all(x -> x.kind === :pair && length(x.elements) == 2, p.results)
    @test count(x -> x.shed_load_mw >= 7.0, p.results) >= 3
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

  @testset "scenarios: the N-1 set equals the contingency batch" begin (function ()
    net = importSCF(CASE14)
    index = ScenarioIndex(read_scf_json(CASE14))
    direct = runContingencies!(net, generateN1Branches(net); parallel_enabled = false)
    scen = redirect_stdout(() -> runScenarios!(net, ScenarioSet(mode = :n1_branches); index = index), devnull)
    @test length(scen) == length(direct)
    @test [x.converged for x in scen] == [x.converged for x in direct]
    @test [x.shed_load_mw for x in scen] == [x.shed_load_mw for x in direct]
  end)() end

  @testset "QSTS tables of the shipped day series" begin (function ()
    data = joinpath(pkgdir(Sparlectra), "data", "qsts")
    series = read_scf_series(joinpath(data, "sp_case14_day.qsts.zip"))
    config = load_sparlectra_config(joinpath(data, "sp_case14_day.control.yaml"); overrides = Dict("qsts" => Dict("mode" => "sequential")))
    day = redirect_stdout(() -> runQsts(series; config = config, parallel_enabled = false), devnull)
    @test length(day.steps) == 96
    metrics = qstsMetrics(day)
    @test propertynames(metrics) == (:element_id, :metric, :value)
    @test !isempty(metrics.metric)
    switching = qstsSwitching(day)
    @test all(1 .<= switching.step .<= 96)
    long = qstsLongTable(day)
    @test length(long.step) == length(long.value) > 96
    k = findfirst(==("converged"), long.quantity)
    @test qstsValues(day, long.element_id[k], "converged") == ones(96)
    files = writeQstsResults(joinpath(mktempdir(), "day"), day)
    @test all(isfile, files)
  end)() end

  @testset "the README examples run as written" begin (function ()
    blocks = julia_blocks(joinpath(pkgdir(SparlectraBatch), "README.md"))
    # the first block is the installation
    @test occursin("Pkg.add([\"Sparlectra\", \"SparlectraBatch\"])", blocks[1])
    @test length(blocks) == 3
    for code in blocks[2:end]
      m = Module()
      @test redirect_stdout(() -> (Base.include_string(m, code); true), devnull)
    end
  end)() end
end
