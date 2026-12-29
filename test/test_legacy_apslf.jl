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

# file: test/test_legacy_apslf.jl
# purpose: legacy profile: the testsets of test/test_apslf.jl that pin an earlier
#          change (an issue, a bug, a bit-identity or off-path guarantee).
#          They moved here unchanged from test_apslf.jl; the helpers they use
#          are defined in that file, which the legacy group includes first.
using Sparlectra
using Test

function run_legacy_apslf_tests()
  # cut from testset: APSLF (AnalyticLoadFlow.jl) integration
  (function ()
      # the helpers of the no-polish set and the platform probe live at
      # function scope
      quiet = OutputConfig(logfile_results=:off, console_summary=false, startup_latency_hint=false)
      cfg_nr = SparlectraConfig(powerflow=PowerFlowConfig(solver=:rectangular, rescue=false, tol=1e-8), output=quiet)
      cfg_ap = SparlectraConfig(powerflow=PowerFlowConfig(solver=:apslf, tol=1e-8), output=quiet)
      scf5 = abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case5.scf.json"))

              @testset "AnalyticLoadFlow outer-fallback bounds" begin (function ()
                  # The size bounds of the outer-mode fallback (_apslf_solve runs
                  # it itself) are mirrored from AnalyticLoadFlow 0.10.0, which
                  # provides no binding for them: they are literal keyword
                  # defaults of solve_pf_apslf in src/solver_core.jl. The loaded
                  # package's source must still carry the same defaults, and a
                  # binding named like a fallback bound must not have appeared;
                  # either change fails here, and the constants then have to be
                  # re-checked or read from the package.
                  mirrored_from = v"0.10.0"
                  @test pkgversion(AnalyticLoadFlow) >= mirrored_from
                  @test (Sparlectra._APSLF_OUTER_FALLBACK_NBUS_MAX, Sparlectra._APSLF_OUTER_FALLBACK_PV_BUS_MAX) == (2000, 250)
                  alf_core = read(joinpath(pkgdir(AnalyticLoadFlow), "src", "solver_core.jl"), String)
                  alf_default(key) = (m = match(Regex("$(key)\\) \\? Int\\(kw_forward\\.$(key)\\) : (\\d+)"), alf_core); m === nothing ? nothing : parse(Int, m[1]))
                  @test alf_default("outer_fallback_nbus_max") == Sparlectra._APSLF_OUTER_FALLBACK_NBUS_MAX
                  @test alf_default("outer_fallback_pv_bus_max") == Sparlectra._APSLF_OUTER_FALLBACK_PV_BUS_MAX
                  @test isempty(filter(n -> occursin("fallback", lowercase(String(n))), names(AnalyticLoadFlow; all = true)))
              end)() end


              @testset "APSLF start-value generator guard and nr_polish=false in start mode" begin (function ()
                  net = Sparlectra.importSCF(abspath(joinpath(dirname(@__DIR__), "data", "scf", "sp_case5.scf.json")))
                  model = buildPfModel(net; flatstart=true, include_limits=false)

                  # Disabled: no-op, restores the exact incoming vector.
                  Vraw = copy(model.V0)
                  V_disabled, summary_disabled = Sparlectra._run_guarded_apslf_start(model.Ybus, Vraw, model.Sspec, model.busType, model.Vset, model.slack_idx; enabled=false, order=40, baseMVA=model.baseMVA)
                  @test !summary_disabled.apslf_start_enabled
                  @test !summary_disabled.apslf_start_attempted
                  @test V_disabled == Vraw

                  # Use an already-converged NR solution as the incoming start: its own
                  # mismatch sits at machine precision, so the raw (nr_polish=false)
                  # APSLF candidate — which does not reach that precision without
                  # polish — must always be rejected here, independent of any
                  # solver/case-specific magnitude details (unlike comparing against
                  # the flat start's own mismatch, which is not a stable invariant to
                  # hard-code). This doubles as the nr_polish=false contract check: if
                  # the generator used nr_polish=true internally, its candidate would
                  # reach comparable machine-precision accuracy and could spuriously
                  # "improve" on an already-converged start, defeating this test.
                  # tol 1e-12: the shipped case carries its solved voltages with 9
                  # significant digits, and at tol 1e-8 Newton stops after one
                  # step at 7.3e-10, which the raw candidate beats; at 1e-12 it
                  # takes two steps to 6e-16
                  net_converged = deepcopy(net)
                  runpf!(net_converged, 30, 1e-12, 0)
                  model_converged = buildPfModel(net_converged; flatstart=false, include_limits=false)
                  Vgood = copy(model_converged.V0)
                  @test Sparlectra.mismatchInf(model, Vgood) < 1e-6
                  V_good, summary_good = Sparlectra._run_guarded_apslf_start(model.Ybus, Vgood, model.Sspec, model.busType, model.Vset, model.slack_idx; enabled=true, order=40, baseMVA=model.baseMVA)
                  @test summary_good.apslf_start_enabled
                  @test summary_good.apslf_start_attempted
                  @test summary_good.apslf_start_accepted === false
                  @test summary_good.apslf_start_reason === :not_improved
                  @test V_good == Vgood

                  # A deliberately perturbed, worse-than-APSLF start must be accepted.
                  rng = Random.MersenneTwister(42)
                  bad = model.V0 .* cis.(0.6 .* (rand(rng, length(model.V0)) .- 0.5))
                  bad[model.slack_idx] = model.V0[model.slack_idx]
                  V_bad, summary_bad = Sparlectra._run_guarded_apslf_start(model.Ybus, bad, model.Sspec, model.busType, model.Vset, model.slack_idx; enabled=true, order=40, baseMVA=model.baseMVA)
                  @test summary_bad.apslf_start_accepted === true
                  @test summary_bad.apslf_start_reason === :improved
                  @test V_bad != bad
                  @test all(v -> isfinite(real(v)) && isfinite(imag(v)), V_bad)
              end)() end

              @testset "slack and PV voltage come from the generator (0.30.2)" begin (function ()
                  # 0.30.2: the slack and PV voltage come from the generator, not
                  # from the bus. A net built without a bus vm_pu used to solve
                  # APSLF with the slack at 1.0 pu while Newton held the
                  # generator's 1.02 pu.
                  function ring3_gen_vm()
                      net = Net(name="apslf_ring3_gen_vm", baseMVA=100.0)
                      addBus!(net=net, busName="B1", vn_kV=110.0)
                      addBus!(net=net, busName="B2", vn_kV=110.0)
                      addBus!(net=net, busName="B3", vn_kV=110.0)
                      addPIModelACLine!(net=net, fromBus="B1", toBus="B2", r_pu=0.010, x_pu=0.080, b_pu=0.0, status=1)
                      addPIModelACLine!(net=net, fromBus="B2", toBus="B3", r_pu=0.011, x_pu=0.085, b_pu=0.0, status=1)
                      addPIModelACLine!(net=net, fromBus="B3", toBus="B1", r_pu=0.012, x_pu=0.090, b_pu=0.0, status=1)
                      addProsumer!(net=net, busName="B1", type="EXTERNALNETWORKINJECTION", referencePri="B1", vm_pu=1.02, va_deg=0.0)
                      addProsumer!(net=net, busName="B2", type="SYNCHRONOUSMACHINE", p=20.0, vm_pu=1.03)
                      addProsumer!(net=net, busName="B3", type="LOAD", p=30.0, q=10.0)
                      ok, msg = validate!(net=net)
                      ok || error("ring3_gen_vm invalid: $msg")
                      return net
                  end
                  @test Sparlectra.buildPfModel(ring3_gen_vm(); include_limits=false).Vset[1:2] == [1.02, 1.03]
                  for cfg in (cfg_nr, cfg_ap)
                      r = run_sparlectra(net=ring3_gen_vm(), config=cfg)
                      @test r.final_converged
                      @test r.net.nodeVec[1]._vm_pu ≈ 1.02 atol = 1e-10
                      @test r.net.nodeVec[2]._vm_pu ≈ 1.03 atol = 1e-8
                  end
              end)() end

              @testset "slack angle reaches AnalyticLoadFlow (0.60.0)" begin (function ()
                  # 0.60.0: the slack angle reaches AnalyticLoadFlow (Vslack). With
                  # the sp_case5 slack at 10 degrees, APSLF fixed the slack at 0 and
                  # returned the solution rotated by 10 degrees (0.178 pu in
                  # complex V); through the start generator Newton then kept the
                  # rotated slack. Solver, framework run and start path are
                  # compared with Newton in complex V.
                  function case5_va10()
                      net = Sparlectra.importSCF(scf5)
                      foreach(n -> Sparlectra.isSlack(n) && (n._va_deg = 10.0), net.nodeVec)
                      return net
                  end
                  cvec(net) = [n._vm_pu * cis(deg2rad(n._va_deg)) for n in net.nodeVec]
                  slack5 = findfirst(Sparlectra.isSlack, case5_va10().nodeVec)
                  r_nr10 = run_sparlectra(net=case5_va10(), config=cfg_nr)
                  @test r_nr10.final_converged
                  V_nr10 = cvec(r_nr10.net)
                  @test rad2deg(angle(V_nr10[slack5])) ≈ 10.0 atol = 1e-12
                  net_d10 = case5_va10()
                  _, status_d10, _ = runpf_external!(net_d10, apslf_solver(); tol=1e-8)
                  @test status_d10 == 0
                  @test maximum(abs.(cvec(net_d10) .- V_nr10)) < 1e-5
                  r_ap10 = run_sparlectra(net=case5_va10(), config=cfg_ap)
                  @test r_ap10.final_converged
                  @test maximum(abs.(cvec(r_ap10.net) .- V_nr10)) < 1e-5
                  cfg_st = SparlectraConfig(powerflow=PowerFlowConfig(solver=:rectangular, rescue=false, apslf_start=Sparlectra.ApslfStartConfig(enabled=true, order=40)), output=quiet)
                  r_st10 = run_sparlectra(net=case5_va10(), config=cfg_st)
                  @test r_st10.final_converged
                  @test maximum(abs.(cvec(r_st10.net) .- V_nr10)) < 1e-5
                  m10 = Sparlectra.buildPfModel(case5_va10(); include_limits=false)
                  Vg10, sg10 = Sparlectra._run_guarded_apslf_start(m10.Ybus, m10.V0, m10.Sspec, m10.busType, m10.Vset, m10.slack_idx; enabled=true, order=40, baseMVA=m10.baseMVA)
                  @test sg10.apslf_start_accepted
                  @test maximum(abs.(Vg10 .- V_nr10[m10.busIdx_net])) < 1e-5
              end)() end

  end)()
  return true
end
