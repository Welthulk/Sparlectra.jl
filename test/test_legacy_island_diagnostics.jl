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

# file: test/test_legacy_island_diagnostics.jl
# purpose: legacy profile: the testsets of test/test_island_diagnostics.jl that pin an earlier
#          change (an issue, a bug, a bit-identity or off-path guarantee).
#          They moved here unchanged from test_island_diagnostics.jl; the helpers they use
#          are defined in that file, which the legacy group includes first.
using Sparlectra
using Test

function run_legacy_island_diagnostics_tests()
  # cut from testset: AC island diagnostics reporting
  (function ()
      failed_status = _island_diag_failed_status()

      @testset "failure message reports the failing island's own status (bug A)" begin (function ()
        # Combined run status as _rectangular_run_status builds it: it carries
        # no :iterations/:stage/:island_id -- the per-island record must win.
        run_status = (
          outcome = :not_converged,
          numerical_converged = false,
          solution_available = false,
          limit_validation_status = :skip,
          final_converged = false,
          reason = :type_identification_divergence,
          reason_text = "NR mismatch did not converge",
          final_mismatch = 240324.3267233851,
        )
        settings = (start_projection = true,)
        profile = Dict{Symbol,Any}(
          :ac_island_artifacts => ("ac_island_solver_summary.csv", "ac_island_1_solver.log"),
          :ac_island_diagnostics => [
            (island_id = 1, n_bus = 6051, n_branch = 8202, ref_bus = 696, n_pq = 6050, n_pv = 0, n_ref = 1, settings = settings),
            (island_id = 2, n_bus = 1, n_branch = 0, ref_bus = 37, n_pq = 1, n_pv = 0, n_ref = 0, settings = settings),
          ],
          :ac_island_solver_statuses => Dict(1 => failed_status),
        )
        out = Sparlectra._append_island_failure_message(run_status, profile)
        @test occursin("AC island 1 power-flow solve failed", out.reason_text)
        @test occursin("iterations=80", out.reason_text)
        @test occursin("stage=newton_iteration", out.reason_text)
        @test !occursin("iterations=0", out.reason_text)
        @test !occursin("stage=before_nr", out.reason_text)
        @test occursin("final_mismatch=240324.3267233851", out.reason_text)
        @test occursin("reason=type_identification_divergence", out.reason_text)

        # When the combined status is untagged, the failing island is looked up
        # in the per-island statuses -- not assumed to be the first row.
        profile_island2 = copy(profile)
        profile_island2[:ac_island_solver_statuses] = Dict(
          1 => (island_id = 1, status = :converged, iterations = 6, final_mismatch = 1.0e-9, reason = :none, stage = :post_solve_validation),
          2 => merge(failed_status, (island_id = 2, iterations = 40)),
        )
        out2 = Sparlectra._append_island_failure_message(run_status, profile_island2)
        @test occursin("AC island 2 power-flow solve failed", out2.reason_text)
        @test occursin("iterations=40", out2.reason_text)

        # Single-island runs store no per-island statuses; the combined status
        # (with the run iteration count merged in by _build_sparlectra_result)
        # must still never claim "before_nr" for a solve that ran N>0 iterations.
        profile_single = Dict{Symbol,Any}(
          :ac_island_artifacts => ("ac_island_solver_summary.csv",),
          :ac_island_diagnostics => [(island_id = 1, n_bus = 12, n_branch = 13, ref_bus = 10, n_pq = 10, n_pv = 1, n_ref = 1, settings = settings)],
        )
        out3 = Sparlectra._append_island_failure_message(merge(run_status, (iterations = 1,)), profile_single)
        @test occursin("iterations=1", out3.reason_text)
        @test occursin("stage=during_nr", out3.reason_text)
        @test !occursin("stage=before_nr", out3.reason_text)
      end)() end

      @testset "unsolved islands do not inherit the failed island's statistics (bug B)" begin (function ()
        mktempdir() do dir
          net = _island_diag_testnet()
          cfg = Sparlectra.PowerFlowConfig()
          profile = Dict{Symbol,Any}(
            :output_dir => dir,
            :ac_island_solver_statuses => Dict(1 => failed_status),
          )
          # Mirrors execution.jl on failure: the combined status handed to the
          # diagnostics writer is the failed island's own status (tagged with
          # island_id = 1), plus the run-level iteration count.
          Sparlectra._write_ac_island_diagnostics!(net, cfg, profile; status = failed_status, iterations = 80)
          col, rows = _island_diag_read_summary(joinpath(dir, "ac_island_solver_summary.csv"))
          @test length(rows) == 2
          row1 = rows[1]
          row2 = rows[2]

          # Solved island keeps its true record (regression guard).
          @test row1[col["island_id"]] == "1"
          @test row1[col["iterations"]] == "80"
          # 15 significant digits, the result-CSV writer (#386), in technical or excel_de
          @test row1[col["final_mismatch"]] in ("240324.326723385", "240.324,326723385")
          @test row1[col["final_status"]] == "not_converged"
          @test row1[col["failure_reason"]] == "type_identification_divergence"
          @test row1[col["stage"]] == "newton_iteration"
          @test row1[col["pv_pq_switching_events"]] == "435"

          # The never-attempted single-bus island must not repeat island 1's
          # mismatch/iteration/switching values.
          @test row2[col["island_id"]] == "2"
          @test row2[col["iterations"]] == "0"
          @test row2[col["final_status"]] == "not_attempted"
          @test row2[col["failure_reason"]] == "not_attempted"
          @test row2[col["stage"]] == "not_attempted"
          @test row2[col["final_mismatch"]] == "unavailable"
          @test row2[col["initial_mismatch"]] == "unavailable"
          @test row2[col["mismatch_status"]] == "unavailable"
          @test row2[col["pv_pq_switching_events"]] == "0"
          # the island 1 mismatch in technical or excel_de notation
          @test !any(cell -> occursin("240324", replace(cell, "." => "")), row2)

          # Attempted islands keep their per-island artifacts; never-attempted
          # islands are represented in the summary CSV only (open design
          # question 2: summary-only, no header-only file pairs).
          @test isfile(joinpath(dir, "ac_island_1_solver.log"))
          @test isfile(joinpath(dir, "ac_island_1_mismatch_history.csv"))
          @test !isfile(joinpath(dir, "ac_island_2_solver.log"))
          @test !isfile(joinpath(dir, "ac_island_2_mismatch_history.csv"))
          history = run_csv(joinpath(dir, "ac_island_1_mismatch_history.csv"))
          @test history.header == ["iteration", "max_mismatch"]
          # 15 significant digits in either format, so the parsed value is exact
          @test any(row -> history.number(row[1]) == 1 && history.number(row[2]) == 2220.61451058444, history.rows)

          # Bug C: q_limit_processing_status must not alias failure_reason.
          @test row1[col["qlimits_enabled"]] == "true"
          @test row1[col["q_limit_processing_status"]] == "unavailable"
          @test row2[col["q_limit_processing_status"]] == "not_attempted"
        end
      end)() end

      @testset "single-island run keeps the combined-status fallback" begin (function ()
        # A connected net solved outside the island-wise path stores no
        # per-island statuses; its one diagnostics row must still be filled
        # from the combined status.
        mktempdir() do dir
          net = Net(name = "island_diag_single", baseMVA = 100.0)
          for b in ("A1", "A2")
            addBus!(net = net, busName = b, vn_kV = 110.0)
          end
          addPIModelACLine!(net = net, fromBus = "A1", toBus = "A2", r_pu = 0.01, x_pu = 0.08, b_pu = 0.02, status = 1)
          addProsumer!(net = net, busName = "A1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "A1")
          addProsumer!(net = net, busName = "A2", type = "ENERGYCONSUMER", p = 50.0, q = 10.0)
          # a dead bus without unit and branch, an island of its own that the
          # solver isolates (a CGMES delivery has hundreds): the combined
          # status still belongs to the one island with a source, and the
          # dead bus stays not attempted (RealGrid showed every row not attempted)
          addBus!(net = net, busName = "D", vn_kV = 110.0)
          cfg = Sparlectra.PowerFlowConfig()
          profile = Dict{Symbol,Any}(:output_dir => dir)
          combined = (status = :converged, final_converged = true, iterations = 5, final_mismatch = 1.0e-10, reason = :none, stage = :post_solve_validation, wrong_branch_status = :ok, wrong_branch_reason = :none)
          Sparlectra._write_ac_island_diagnostics!(net, cfg, profile; status = combined, iterations = 5)
          col, rows = _island_diag_read_summary(joinpath(dir, "ac_island_solver_summary.csv"))
          @test length(rows) == 2
          main = only(r for r in rows if r[col["n_bus"]] == "2")
          dead = only(r for r in rows if r[col["n_bus"]] == "1")
          @test main[col["iterations"]] == "5"
          @test main[col["final_status"]] == "converged"
          @test main[col["stage"]] == "post_solve_validation"
          @test main[col["wrong_branch_status"]] == "ok"
          @test dead[col["final_status"]] == "not_attempted"
          @test dead[col["wrong_branch_status"]] == "not_checked"
          @test isfile(joinpath(dir, "ac_island_$(main[col["island_id"]])_solver.log"))
        end
      end)() end

      @testset "an island without unknowns: a lone generator and a lone load" begin (function ()
        # A PV generator left alone on its AC island (its only line out) is
        # the island's reference and nothing else: no unknown, Newton has
        # nothing to solve. The loop used to reduce over the empty mismatch
        # vector and the whole run failed with an ArgumentError (found on
        # case_ACTIVSg2000, a generator behind its outaged unit transformer).
        # Power mode builds the light final diagnostics, which took the worst
        # row of the same empty vector (argmax over nothing); both paths run.
        for pm in (false, true)
          net = Net(name = "pv_alone", baseMVA = 100.0)
          for b in ("S", "L", "G")
            addBus!(net = net, busName = b, vn_kV = 110.0)
          end
          addPIModelACLine!(net = net, fromBus = "S", toBus = "L", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
          addPIModelACLine!(net = net, fromBus = "L", toBus = "G", r_pu = 0.01, x_pu = 0.08, b_pu = 0.0, status = 1)
          addProsumer!(net = net, busName = "S", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "S")
          addProsumer!(net = net, busName = "L", type = "ENERGYCONSUMER", p = 30.0, q = 10.0)
          addProsumer!(net = net, busName = "G", type = "SYNCHRONOUSMACHINE", p = 20.0, vm_pu = 1.02, va_deg = 0.0)
          Sparlectra.setBranchStatus!(net.branchVec[2], false)
          prof = Dict{Symbol,Any}()
          _, erg = redirect_stdout(devnull) do
            runpf!(net, 30, 1e-8, 0; islands_enabled = true, power_mode = pm, performance_profile = prof)
          end
          @test erg == 0
          lone = [st for st in values(prof[:ac_island_solver_statuses]) if get(st, :no_unknowns, false) === true]
          @test length(lone) == 1
          @test lone[1].status === :converged
          @test lone[1].iterations == 0
          @test net.nodeVec[3]._vm_pu == 1.02
        end

        # The N-1 engine on the shipped sp_case60: an outage that cuts off a
        # generator bus and one that cuts off a pure load bus, both without
        # error and with their own note (the generator out of service, the
        # load not supplied; a bus without infeed is never promoted)
        net60 = Sparlectra.importSCF(joinpath(dirname(@__DIR__), "data", "scf", "sp_case60.scf.json"))
        cases = [c for c in generateN1Branches(net60) if c.name in ("Ostsee_Westhof", "Altfeld_Neudorf")]
        @test length(cases) == 2
        res = Dict(r.name => r for r in redirect_stdout(() -> runContingencies!(net60, cases), devnull))
        gen_out = res["Ostsee_Westhof"]
        load_out = res["Altfeld_Neudorf"]
        @test gen_out.converged && load_out.converged
        @test occursin("generating unit(s)", something(gen_out.error, "")) && gen_out.shed_load_mw == 0.0
        @test occursin("load disconnected", something(load_out.error, "")) && load_out.shed_load_mw > 0.0
      end)() end

      @testset "the run's wrong-branch verdict is the worst island's" begin (function ()
        # Island 1: B1 (machine 6 MW) -- B2 (load 5 MW), angles below 1 degree.
        # Island 2: A1 (reference) -- A2 -- A3, 120 MW on each load bus through
        # 0.1 pu lines, angles well above 3 degrees. With a bus angle bound of 3
        # degrees only island 2 warns; the run took the fields of an arbitrary
        # island and read ok (case_SyntheticUSA: ok at run level, warn on its
        # 70000-bus island).
        net = Net(name = "wrong_branch_two_islands", baseMVA = 100.0)
        for b in ("B1", "B2", "A1", "A2", "A3")
          addBus!(net = net, busName = b, vn_kV = 110.0)
        end
        addPIModelACLine!(net = net, fromBus = "B1", toBus = "B2", r_pu = 0.01, x_pu = 0.05, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = net, fromBus = "A1", toBus = "A2", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
        addPIModelACLine!(net = net, fromBus = "A2", toBus = "A3", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
        addProsumer!(net = net, busName = "B1", type = "SYNCHRONOUSMACHINE", p = 6.0, vm_pu = 1.0, va_deg = 0.0)
        addProsumer!(net = net, busName = "B2", type = "ENERGYCONSUMER", p = 5.0, q = 1.0)
        addProsumer!(net = net, busName = "A1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.05, va_deg = 0.0, referencePri = "A1")
        addProsumer!(net = net, busName = "A2", type = "ENERGYCONSUMER", p = 120.0, q = 20.0)
        addProsumer!(net = net, busName = "A3", type = "ENERGYCONSUMER", p = 120.0, q = 20.0)
        prof = Dict{Symbol,Any}()
        _, erg = redirect_stdout(devnull) do
          runpf!(net, 30, 1e-8, 0; islands_enabled = true, wrong_branch_detection = :warn, wrong_branch_max_bus_angle_deg = 3.0, performance_profile = prof)
        end
        @test erg == 0
        per_island = Dict(Int(id) => st.wrong_branch_status for (id, st) in prof[:ac_island_solver_statuses])
        @test sort(collect(values(per_island))) == [:ok, :warn]
        # the warning island is the one with the A buses (three buses)
        st = Sparlectra.rectangular_pf_status(net)
        @test st.wrong_branch_status === :warn
        @test st.wrong_branch_reason === :bus_angle_exceeded
        @test st.wrong_branch_max_bus_angle_deg > 3.0
      end)() end

  end)()
  return true
end
