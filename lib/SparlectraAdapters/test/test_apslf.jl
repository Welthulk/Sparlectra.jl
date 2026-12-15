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

# file: lib/SparlectraAdapters/test/test_apslf.jl
# purpose: the APSLF leg on the large MATPOWER case case6495rte (cut from the
#          core test/test_apslf.jl): Float64 order 32 without polish stops
#          with precision_limit. Runs when the MATPOWER cache has the case.

using Sparlectra
using SparlectraAdapters
using Test
import AnalyticLoadFlow

function run_apslf_tests()
    quiet = OutputConfig(logfile_results=:off, console_summary=false, startup_latency_hint=false)
    @testset "APSLF precision_limit on case6495rte" begin (function ()
        # the same on the real case, when the MATPOWER cache has it:
        # case6495rte, Float64 order 32 without polish, Q limits off,
        # stops at 1.66e-6 pu with precision_limit (AnalyticLoadFlow
        # 0.11.0 release measurement)
        let path = large_case_path("case6495rte.m")
            if path === nothing
                println("      APSLF precision_limit on case6495rte: SKIPPED (case6495rte not in the MATPOWER cache)")
            else
                println("      APSLF precision_limit on case6495rte: RAN (", path, ")")
                cfg32 = SparlectraConfig(powerflow=PowerFlowConfig(solver=:apslf, apslf=Sparlectra.ApslfConfig(order=32), qlimits=Sparlectra.QLimitConfig(ignore_q_limits=true)), output=quiet)
                r32 = @test_logs (:warn, r"runs without controllers") match_mode=:any redirect_stdout(() -> run_sparlectra(casefile=path, config=cfg32), devnull)
                @test !r32.final_converged
                st32 = Sparlectra.rectangular_pf_status(r32.net)
                @test st32.apslf_diagnosis_reason === :precision_limit
                @test occursin("precision = :double_double", st32.apslf_diagnosis_line)
                @test occursin(String(st32.apslf_diagnosis_line), r32.reason_text)
            end
        end
    end)() end
end
