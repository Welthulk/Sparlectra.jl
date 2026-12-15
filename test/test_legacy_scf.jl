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

# file: test/test_legacy_scf.jl
# purpose: legacy profile: the FACTS base-impedance guard of the SCF writer
#          and the Web UI save-as route (issue #378). The helpers they use
#          are defined in test_scf.jl, which the legacy group includes first.
using Sparlectra
using Test

function run_legacy_scf_tests()
    @testset "FACTS base-impedance guard is a hard error" begin (function ()
      net = _scf_test_net()
      d = mktempdir()
      # a compensated operating point must never be written as equipment data
      net.branchVec[1].x_pu = net.branchVec[1].x_base_pu * 0.5
      @test_throws ArgumentError exportSCF(net; file = joinpath(d, "bad.scf.json"))
      net.branchVec[1].x_pu = net.branchVec[1].x_base_pu
      @test isfile(exportSCF(net; file = joinpath(d, "good.scf.json")))
    end)() end


  return true
end
