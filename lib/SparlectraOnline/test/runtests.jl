# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraOnline/test/runtests.jl
# purpose: tests of SparlectraOnline on the shipped sp_case14: noise-free
#          measurements of a power flow give back its voltages, the first
#          snapshot starts flat and the next from the estimate before it,
#          and snapshot replaces values and switches off missing meters.

using Test
using Random
using Sparlectra
using SparlectraOnline

const CASE = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")

# the power flow of the case and its noise-free measurement set
function solved_case()
  net = importSCF(CASE)
  ite, erg = runpf!(net, 30, 1e-8, 0)
  erg == 0 || error("sp_case14: power flow did not converge")
  return net
end

@testset "SparlectraOnline" begin
  @testset "noise-free snapshots give the power flow voltages" begin (function ()
    pf = solved_case()
    vpf = buildVoltageVector(pf)
    ideal = generateMeasurementsFromPF(pf; noise = false)
    se = importSCF(CASE)
    steps = run_online(se, [ideal, ideal])
    @test length(steps) == 2
    @test all(s -> s.converged, steps)
    @test [s.step for s in steps] == [1, 2]
    @test steps[1].start === :flat
    @test steps[2].start === :stored
    # the truth is the power flow: ideal measurements leave J at zero and
    # the estimate on the power flow state
    for s in steps
      @test s.objectiveJ < 1e-8
      @test maximum(abs.(s.voltages .- vpf)) < 1e-6
    end
    # started from the estimate of step 1, which already is the solution
    @test steps[2].iterations <= steps[1].iterations
  end)() end

  @testset "noisy snapshots of one measurement set" begin (function ()
    pf = solved_case()
    template = generateMeasurementsFromPF(pf; noise = false)
    snaps = [snapshot(template, [m.value for m in generateMeasurementsFromPF(pf; noise = true, rng = Xoshiro(k))]) for k in 1:3]
    # the advisory topology precheck is not under test here; on noisy
    # rows it may print a finding
    est = OnlineEstimator(importSCF(CASE); config = Dict("state_estimation" => Dict("topology_precheck" => false)))
    steps = [update!(est, s) for s in snaps]
    @test est.steps == 3
    @test all(s -> s.converged, steps)
    @test all(s -> isfinite(s.objectiveJ) && s.objectiveJ > 0.0, steps)
    @test [s.start for s in steps] == [:flat, :stored, :stored]
    @test all(s -> s.dof == steps[1].dof, steps)
  end)() end

  @testset "snapshot replaces values and switches off missing meters" begin (function ()
    template = generateMeasurementsFromPF(solved_case(); noise = false)
    vals = [m.value for m in template]
    same = snapshot(template, vals)
    @test [m.value for m in same] == vals
    @test [m.active for m in same] == [m.active for m in template]
    vals[1] = NaN
    vals[2] = 42.0
    s = snapshot(template, vals)
    @test !s[1].active && s[1].value == template[1].value
    @test s[2].value == 42.0 && s[2].sigma == template[2].sigma
    @test_throws ArgumentError snapshot(template, vals[1:end-1])
  end)() end
end
