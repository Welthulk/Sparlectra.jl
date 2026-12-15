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

# file: lib/SparlectraAdapters/test/test_legacy_apslf.jl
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
      cfg_ap = SparlectraConfig(powerflow=PowerFlowConfig(solver=:apslf), output=quiet)


              @testset "residual judged against the final active set (0.13.0)" begin (function ()
                  # a PV machine with a band it cannot hold: AnalyticLoadFlow clamps it
                  # at Qmax and reports the bus as PQ. The adapter used to test the
                  # voltage setpoint of that bus anyway and labelled a solved case not
                  # converged (case118: 19 clamped machines, 0.027 pu "mismatch").
                  function _clamp_net()
                      net = Net(name="apslf_clamp", baseMVA=100.0)
                      addBus!(net=net, busName="B1", vn_kV=110.0)
                      addBus!(net=net, busName="B2", vn_kV=110.0)
                      addBus!(net=net, busName="B3", vn_kV=110.0)
                      addProsumer!(net=net, busName="B1", type="EXTERNALNETWORKINJECTION", vm_pu=1.02, va_deg=0.0, referencePri="B1")
                      addProsumer!(net=net, busName="B2", type="SYNCHRONOUSMACHINE", p=10.0, q=0.0, vm_pu=1.05, qMin=-10.0, qMax=10.0)
                      addProsumer!(net=net, busName="B3", type="ENERGYCONSUMER", p=80.0, q=25.0)
                      addPIModelACLine!(net=net, fromBus="B1", toBus="B2", r_pu=0.01, x_pu=0.08, b_pu=0.0, status=1)
                      addPIModelACLine!(net=net, fromBus="B2", toBus="B3", r_pu=0.02, x_pu=0.12, b_pu=0.0, status=1)
                      return net
                  end
                  net = _clamp_net()
                  cfg = SparlectraConfig(powerflow=PowerFlowConfig(solver=:apslf, tol=1e-8), output=OutputConfig(logfile_results=:off))
                  r = run_sparlectra(net=net, config=cfg)
                  @test r.final_converged
                  @test r.final_mismatch < 1e-8
                  b2 = net.busDict["B2"]
                  @test haskey(net.qLimitEvents, b2)
                  @test net.qLimitEvents[b2] === :max
                  st = Sparlectra.rectangular_pf_status(net)
                  @test hasproperty(st, :apslf_convergence_radius) && isfinite(st.apslf_convergence_radius)
                  @test occursin("dmin", String(st.apslf_convergence_line))
                  # #461: the clamp counts as a PV->PQ switching event of the status
                  @test r.diagnostics.pv_pq_switching_events == 1
                  @test isfinite(st.apslf_series_radius) && occursin("series radius R", String(st.apslf_convergence_line))
                  # #461 on the shipped sp_case118 with every case bus number
                  # shifted by 1000: the radius buses are case bus numbers (an
                  # internal index 1..118 cannot pass), and the PV->PQ count of
                  # the status equals the clamps in the Q-limit log
                  mpc = SparlectraAdapters.MatpowerIO.read_case(joinpath(dirname(@__DIR__), "data", "mpower", "sp_case118.m"))
                  mpc.bus[:, 1] .+= 1000
                  mpc.gen[:, 1] .+= 1000
                  mpc.branch[:, 1:2] .+= 1000
                  net118 = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc)
                  r118 = run_sparlectra(net = net118, config = cfg_ap)
                  @test r118.final_converged
                  st118 = Sparlectra.rectangular_pf_status(net118)
                  @test st118.apslf_convergence_bus in 1001:1118
                  @test st118.apslf_series_radius_bus in 1001:1118
                  @test occursin(string("at bus ", st118.apslf_convergence_bus, ","), String(st118.apslf_convergence_line))
                  @test !isempty(net118.qLimitLog)
                  @test r118.diagnostics.pv_pq_switching_events == length(net118.qLimitLog)
                  # switched off: the solve stays, the line says so
                  net = _clamp_net()
                  cfg_off = SparlectraConfig(powerflow=PowerFlowConfig(solver=:apslf, tol=1e-8, apslf=Sparlectra.ApslfConfig(convergence_radius=false)), output=OutputConfig(logfile_results=:off))
                  r = run_sparlectra(net=net, config=cfg_off)
                  @test r.final_converged
                  @test occursin("not evaluated", String(Sparlectra.rectangular_pf_status(net).apslf_convergence_line))
              end)() end


  end)()
  return true
end
