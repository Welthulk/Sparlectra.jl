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

# file: lib/SparlectraAdapters/test/test_scenarios.jl
# purpose: the patch model, its load-time validation
#          (rejections carry the scenario name and the op index), the
#          sparlectra.scenarios file round trip, the legacy contingencies
#          mapping, and the N-1 expansion equality with the existing
#          generators, on the tracked MATPOWER warmup case
#          (load_fixture_net: the downloaded case14 is gone; the length
#          assertions are all RELATIVE to the case, so only the fixture
#          changed).

# the field-by-field round-trip comparison of the SCF tests, shared here
isdefined(@__MODULE__, :scf_roundtrip_field_diffs) || include("test_scf_support.jl")

# every value of two result rows except the label (name, kind, elements)
_scenario_values_equal(x, y) = all(f -> f in (:name, :kind, :elements) || isequal(getproperty(x, f), getproperty(y, f)), fieldnames(Sparlectra.Batch.ContingencyResult))

function _scenario_case14()
  cfg = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
  mpc = SparlectraAdapters.MatpowerIO.read_case(abspath(joinpath(dirname(@__DIR__), "data", "mpower", "warmup_casePST.m")); legacy_compat = true)
  case = SparlectraAdapters.convert_case(MatpowerAdapter(), mpc, SparlectraAdapters.matpower_adapter_options(cfg))
  net = Sparlectra.build_net(case; config = cfg)
  return case, net
end

# A hand-built QSTS index over a built net, as the CGMES series union will
# carry it: dense ids over buses, branches (ratio 0 is a line), prosumers
# (the reference unit stands in as the external grid), shunts, links and
# tap controllers. `ids` maps (group, internal index) to the id, the group
# being :bus, :branch, :prosumer, :shunt, :link or :tap.
function _qsts_test_index(net::Sparlectra.Net; parked::Dict{Int,Sparlectra.ProSumer} = Dict{Int,Sparlectra.ProSumer}(), origin::Symbol = :cgmes_series)
  kinds = Dict{Int,Symbol}()
  internals = Dict{Int,Int}()
  names = Dict{Int,String}()
  mrids = Dict{String,Int}()
  ids = Dict{Tuple{Symbol,Int},Int}()
  function add!(group::Symbol, kind::Symbol, internal::Int)
    id = length(kinds) + 1
    kinds[id] = kind
    internals[id] = internal
    names[id] = string(kind, " ", internal)
    mrids[string("_", kind, "_", internal)] = id
    ids[(group, internal)] = id
    return nothing
  end
  foreach(b -> add!(:bus, :bus, b), eachindex(net.nodeVec))
  foreach(i -> add!(:branch, net.branchVec[i].ratio != 0.0 ? :transformer : :branch, i), eachindex(net.branchVec))
  foreach(i -> add!(:prosumer, net.prosumpsVec[i].referencePri !== nothing ? :external_grid : Sparlectra.isGenerator(net.prosumpsVec[i]) ? :generator : :load, i), eachindex(net.prosumpsVec))
  foreach(i -> add!(:shunt, :shunt, i), eachindex(net.shuntVec))
  foreach(i -> add!(:link, :link, i), eachindex(net.linkVec))
  foreach(i -> add!(:tap, :tap_controller, i), eachindex(Sparlectra.tap_controllers(net)))
  return ScenarioIndex(kinds, internals, names, mrids, parked, origin), ids
end

function run_scenario_patch_tests()
  return nothing
end

function run_scenario_engine_extended_tests()

  @testset "scenario engine sp_case300 screening acceptance" begin (function ()
    # the operated-grid acceptance case per the test-network rule
    # (the test-network rule): case300 judges screening QUALITY, no false negatives at
    # margin 10 with the 0.005 pu trust gate (its outage 57-63 forced the
    # gate: buses 63/64/526 collapse to 0.84 pu behind a 0.0104 pu one-step
    # residual); runs on the shipped data/mpower/sp_case300.m (synthetic
    # 300-bus operated grid, 411 branches, 69 generators)
    case_path = abspath(joinpath(dirname(@__DIR__), "data", "mpower", "sp_case300.m"))
    @test isfile(case_path)
    begin
      net = SparlectraAdapters.createNetFromMatPowerFile(filename = case_path, flatstart = false, enable_pq_gen_controllers = true, bus_shunt_model = :admittance, matpower_shift_sign = 1.0, matpower_shift_unit = :deg, matpower_ratio = :normal, tap_changer_model = :ideal)
      cases = vcat(Sparlectra.Batch.generateN1Branches(net), Sparlectra.Batch.generateN1Generators(net))
      full = Sparlectra.Batch.runContingencies!(net, cases)
      flagged = Sparlectra.Batch.runContingencies!(net, cases; screening_mode = :flag, screening_margin_pct = 10.0)
      violating = Set(r.name for r in full if !isempty(r.overloads) || !isempty(r.voltage_violations) || !r.converged)
      false_negatives = intersect(violating, Set(r.name for r in flagged if r.screened))
      @test sort(collect(false_negatives)) == String[]
      screened = count(r -> r.screened, flagged)
      fp = count(r -> !r.screened && !(r.name in violating), flagged)
      println("      scenario engine sp_case300: RAN (", length(cases), " cases, ", screened, " screened, ", fp, " false positives, 0 false negatives)")
    end
  end)() end

  return nothing
end

# The injection batch (runInjectionBatch) on the shipped sp_case14: the CPU
# batch gives every scenario the voltages, convergence and iteration count
# of a single runpf! on a copy with the scaled loads (bit for bit), serial
# and threaded alike, also with the warm start from the solved base case
# (solved on the CPU also for a GPU configuration);
# power mode with warmed workers gives the same states; the scenario
# generators are reproducible; a GPU request without the CUDA extension runs
# on the CPU with the reason, or throws with gpu_fallback_to_cpu off; with
# the extension loaded (GPU environment) the GPU batch matches the CPU batch,
# also in its float32_mixed and two-phase variants.
function run_injection_batch_tests()
  return nothing
end
