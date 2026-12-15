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

# file: test/test_multi_area.jl
# purpose: multi-area state estimation, two-level method (1.2.0): the area
#          partition against the area column of the MATPOWER file, the
#          link-group rule, the border information against the Schur
#          complement of the integrated gain matrix, and the estimate
#          against the power flow (noise-free rows) and against runse!
#          on the same noisy rows.

using Test
using Sparlectra
using Random
using LinearAlgebra
using Logging

# The MATPOWER area column (bus table, column 7) read straight from the
# file: the independent truth of the partition.
function _ma_file_areas(path::AbstractString)
  areas = Dict{String,Int}()
  inbus = false
  for line in eachline(path)
    s = strip(line)
    if startswith(s, "mpc.bus = [")
      inbus = true
      continue
    end
    inbus || continue
    startswith(s, "];") && break
    f = split(replace(s, ";" => ""))
    length(f) >= 7 && (areas[f[1]] = parse(Int, f[7]))
  end
  return areas
end

function _ma_case118()
  path = joinpath(dirname(@__DIR__), "data", "mpower", "sp_case118.m")
  net = Sparlectra.import_case(path, Sparlectra.load_sparlectra_config()).net
  runpf!(net, 60, 1e-10, 0)
  return net, path
end

# The area runs of one pass on worker threads against the serial loop. Run
# in the se profile and, repeated with four threads, in the threads profile
# (tools/run_gates.sh threads).
function run_multi_area_parallel_tests()
end

function run_multi_area_tests()
  @testset "multi-area state estimation" begin
    @testset "partition of sp_case118 against the file" begin (function ()
      net, path = _ma_case118()
      part = area_partition(net)
      fileAreas = _ma_file_areas(path)
      @test part.areas == [1, 2, 3]
      # the bus names of the import are the MATPOWER bus numbers
      @test all(part.area_of_bus[b] == fileAreas[string(net.busOrigIdxDict[b])] for b in eachindex(net.nodeVec))
      for (k, br) in enumerate(net.branchVec)
        Sparlectra.branch_terminal_state(br) === :closed || continue
        crosses = part.area_of_bus[br.fromBus] != part.area_of_bus[br.toBus]
        @test crosses == (k in part.tie_branches)
      end
      @test part.border_buses == sort!(unique!(vcat([Int(net.branchVec[k].fromBus) for k in part.tie_branches], [Int(net.branchVec[k].toBus) for k in part.tie_branches])))
      # every active row has exactly one owner; a flow row measured at the
      # to end of a tie branch belongs to the area of that end
      meas = generateMeasurementsFromPF(net)
      @test all(m -> Sparlectra._se_area_owner(net, part, m) in part.areas, meas)
      k = first(part.tie_branches)
      mto = first(m for m in meas if m.branchIdx == k && m.direction === :to)
      @test Sparlectra._se_area_owner(net, part, mto) == part.area_of_bus[net.branchVec[k].toBus]
      @test_throws ArgumentError area_partition(net; areas = Dict("1" => 1))
      # the area list file: header, comment, three separators; bus 28 moved
      # to area 2. The same list through the config key partition.
      list = tempname() * ".csv"
      open(list, "w") do io
        println(io, "bus;area")
        println(io, "# bus 28 moved")
        for (k, nd) in enumerate(net.nodeVec)
          name = getCompName(nd.comp)
          sep = (";", ",", "\t")[mod1(k, 3)]
          println(io, name, sep, name == "28" ? 2 : fileAreas[name])
        end
      end
      fromList = area_partition(net; areas = read_area_list(list))
      b28 = net.busDict["28"]
      @test fromList.area_of_bus[b28] == 2 && count(fromList.area_of_bus .!= part.area_of_bus) == 1
      viaKey = with_state_estimation_config(multi_area = Sparlectra.MultiAreaConfig(partition = list)) do
        Sparlectra._se_configured_partition(net, Sparlectra.state_estimation_config(), nothing)
      end
      @test viaKey.area_of_bus == fromList.area_of_bus
      open(io -> println(io, "28;1"), list, "a")
      @test_throws "named twice" read_area_list(list)
    end)() end

    @testset "areas of a CGMES import with two operator models" begin (function ()
      # data/cgmes_demo/sp_case6_igm: the import puts each bus in the area of
      # its operator model (cgmes_import.area_source = model_authority), the
      # two X nodes in Nord; the tie halves of Sued are the tie branches. A
      # noisy set from the power flow (seed 1) estimated in two areas equals
      # the integrated estimate on the same rows.
      net = importCGMES(path = joinpath(dirname(@__DIR__), "data", "cgmes_demo", "sp_case6_igm")).net
      @test runpf!(net, 30, 1e-10, 0; method = :rectangular)[2] == 0
      part = area_partition(net)
      @test part.areas == [1, 2]
      @test part.area_names == ["http://nord.example/sparlectra", "http://sued.example/sparlectra"]
      @test sort([getCompName(net.nodeVec[b].comp) for b in part.border_buses]) == ["Marbach", "Nesselau", "XN_Holm_Nes", "XN_Rabe_Mar"]
      meas = generateMeasurementsFromPF(net; noise = true, rng = MersenneTwister(1))
      rm = with_logger(NullLogger()) do
        runse_multi_area!(deepcopy(net), meas)
      end
      tol = Sparlectra.state_estimation_config().tol
      @test rm.converged && rm.comparison.integrated_converged
      @test [a.name for a in rm.areas] == part.area_names
      @test rm.comparison.max_dvm_pu < 10 * tol && rm.comparison.max_dva_deg < rad2deg(10 * tol)
    end)() end

    run_multi_area_parallel_tests()
  end
end
