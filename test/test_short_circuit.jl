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
#
# file: test/test_short_circuit.jl
# purpose: short-circuit verification beyond the hand values of
#          fast/ref_hand_calculations.jl: bus selection and argument checks,
#          the safety-flag contract (default, warning, result flag),
#          asynchronous-machine lower-bound flagging, converter sources,
#          short_circuit.c_factor and converter_current_factor config
#          coverage, and the contraction of closed-link groups. This file
#          needs no CGMES fixtures.

using Test
using Sparlectra

# the short-circuit source records of a native net: field-identical to the
# CGMES harvest of SparlectraAdapters, the engine reads either
const _SC = Sparlectra.NativeShortCircuitData

_sc_machine(; bus, xdpp = nothing, ratedS = nothing, ratedU = nothing, name = "G1") =
  (mrid = name, name = name, bus = bus, satDirectSubtransX_pu = xdpp, satDirectTransX_pu = nothing, r0_pu = nothing, x0_pu = nothing, r2_pu = nothing, x2_pu = nothing, earthing = nothing, ratedS_MVA = ratedS, ratedU_kV = ratedU)

_sc_data(; enis = NamedTuple[], machines = NamedTuple[], asms = NamedTuple[], pecs = NamedTuple[]) = _SC(enis, machines, NamedTuple[], NamedTuple[], NamedTuple[], asms, pecs)

# multi-island SC fixture: n feeder-fed rings of m buses with declared Sk''
function _sc_sweep_net(n, m)
  net = Net(name = "sc_sweep_$(n)x$(m)", baseMVA = 100.0)
  for k in 1:n
    name = i -> "S$(k)_B$(i)"
    for i in 1:m
      addBus!(net = net, busName = name(i), vn_kV = 110.0)
    end
    addExternalGrid!(net = net, busName = name(1), vm_pu = 1.0, sk_max_MVA = 2000.0 + 100.0 * k, sk_min_MVA = 1500.0, rx_max = 0.1, internal_impedance = false)
    for i in 1:m
      addPIModelACLine!(net = net, fromBus = name(i), toBus = name(i == m ? 1 : i + 1), r_pu = 0.001, x_pu = 0.004, b_pu = 0.0, status = 1)
    end
  end
  ok, _ = validate!(net = net)
  @test ok
  return net
end

function run_short_circuit_tests()
  @testset "Short circuit (IEC 60909-0)" begin (function ()

    @testset "short_circuit.c_factor config coverage" begin (function ()
      @test Sparlectra.ShortCircuitConfig().c_factor == 0.0
      ok_yaml = test_scratch_path(".yaml")
      write(ok_yaml, "config_version: 1\nshort_circuit:\n  c_factor: 1.05\n")
      @test Sparlectra.load_sparlectra_config(ok_yaml; reload = true).shortcircuit.c_factor == 1.05
      bad_yaml = test_scratch_path(".yaml")
      write(bad_yaml, "config_version: 1\nshort_circuit:\n  c_factor: 1.4\n")
      err = @test_throws ArgumentError Sparlectra.load_sparlectra_config(bad_yaml; reload = true)
      @test occursin("short_circuit.c_factor", sprint(showerror, err.value))
      # the run keyword: a scalar c factor replaces the IEC table (1.10 for
      # the maximum case at 10.5 kV) linearly, 1.4 is out of range
      netm = Net(name = "sc_machine", baseMVA = 100.0)
      addBus!(net = netm, busName = "M1", vn_kV = 10.5)
      scm = _sc_data(machines = [_sc_machine(bus = "M1", xdpp = 0.15, ratedS = 50.0, ratedU = 10.5)])
      ik_table = runShortCircuit!(netm, scm; case = :max).rows[1].ik_kA
      @test isapprox(runShortCircuit!(netm, scm; case = :max, c_factor = 1.0).rows[1].ik_kA, ik_table / 1.10; rtol = 1e-9)
      @test_throws ArgumentError runShortCircuit!(netm, scm; c_factor = 1.4)
      # converter current factor: off by default, a positive multiple
      # accepted, a negative one rejected with the key named
      @test Sparlectra.ShortCircuitConfig().converter_current_factor == 0.0
      write(ok_yaml, "config_version: 1\nshort_circuit:\n  converter_current_factor: 1.2\n")
      @test Sparlectra.load_sparlectra_config(ok_yaml; reload = true).shortcircuit.converter_current_factor == 1.2
      write(bad_yaml, "config_version: 1\nshort_circuit:\n  converter_current_factor: -0.5\n")
      bad = @test_throws ArgumentError Sparlectra.load_sparlectra_config(bad_yaml; reload = true)
      @test occursin("short_circuit.converter_current_factor", sprint(showerror, bad.value))
      # a case key: the case configuration file and an API override carry it
      case_m = test_scratch_path(".m")
      write(Sparlectra.case_config_path(case_m), "config_version: 1\nscope: case\ncase: $(basename(case_m))\nshort_circuit:\n  converter_current_factor: 1.5\n")
      @test Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, case_m).config.shortcircuit.converter_current_factor == 1.5
      @test Sparlectra.validate_gui_config_overrides(Dict{String,Any}("short_circuit.converter_current_factor" => 1.5)) == Dict{String,Any}("short_circuit" => Dict{String,Any}("converter_current_factor" => 1.5))
      @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict{String,Any}("short_circuit.converter_current_factor" => -1.0))
    end)() end

    # Two feeding paths in series each, so every contribution follows by hand:
    # Q (feeder) - line - F1 = F2 (closed coupler) - transformer - G (machine),
    # a converter with a stated fault current at F1.
    @testset "contributions at a fault bus, hand calculation" begin (function ()
      net = Net(name = "sc_contrib", baseMVA = 100.0)
      foreach(b -> addBus!(net = net, busName = b, vn_kV = b == "G" ? 10.0 : 110.0), ("Q", "F1", "F2", "G"))
      addExternalGrid!(net = net, busName = "Q", sk_max_MVA = 3000.0, sk_min_MVA = 2000.0, rx_max = 0.1, name = "Feeder")
      addPIModelACLine!(net = net, fromBus = "Q", toBus = "F1", r_pu = 0.01, x_pu = 0.1, b_pu = 0.0, status = 1)
      addPIModelTrafo!(net = net, fromBus = "F2", toBus = "G", r_pu = 0.01, x_pu = 0.2, b_pu = 0.0, status = 1, ratio = 1.05)
      addLink!(net = net, fromBus = "F1", toBus = "F2")
      converter = merge(_sc_machine(bus = "F1", ratedS = 20.0, ratedU = 110.0, name = "Conv"), (converter_unit = "VsConverter", maxIFault_pu = 1.1))
      sc = _sc_data(enis = net.sc_sources.external_network_injections, machines = [_sc_machine(bus = "G", xdpp = 0.2, ratedS = 50.0, ratedU = 10.0, name = "Gen"), converter])
      to_kA = 100.0 / (sqrt(3.0) * 110.0)
      z_feeder = 1.1 * 100.0 / 3000.0 * (0.1 + im) / abs(0.1 + im)
      z_line = 0.01 + 0.1im
      # transformer and machine (x 0.4 pu, R_Gf 0.07 x) seen from the tap side
      z_unit = 1.05^2 * (0.01 + 0.2im + 0.028 + 0.4im)
      r = runShortCircuit!(net, sc; buses = ["F2", "Q", "F1"], contributions = true)
      at(bus) = Dict(f.kind => f for f in r.contributions if f.bus == bus)
      f2, q = at("F2"), at("Q")
      @test f2[:line].ik_kA ≈ 1.1 / abs(z_feeder + z_line) * to_kA rtol = 1e-9
      @test f2[:transformer].ik_kA ≈ 1.1 / abs(z_unit) * to_kA rtol = 1e-9
      @test f2[:converter].ik_kA ≈ 1.1 * 0.2 * to_kA rtol = 1e-9
      @test q[:feeder].ik_kA ≈ 1.1 / abs(z_feeder) * to_kA rtol = 1e-9
      # the line to Q also carries the part of the converter at F1 that the
      # unit does not take, in phase with the fault current at Q
      at_q = 1.1 / z_feeder + 1.1 / (z_line + z_unit)
      @test Set(keys(q)) == Set([:feeder, :line])
      @test q[:line].ik_kA ≈ abs(1.1 / (z_line + z_unit) + 0.22 * abs(z_unit / (z_line + z_unit)) * at_q / abs(at_q)) * to_kA rtol = 1e-9
      @test (f2[:line].busbar, f2[:line].remote_bus, f2[:transformer].busbar, f2[:transformer].remote_bus) == ("F1", "Q", "F2", "G")
      for row in r.rows
        @test sum(f.share_kA for f in r.contributions if f.bus == row.bus) ≈ row.ik_kA rtol = 1e-9
        # the converter states its current, so nothing is assumed
        @test !row.contains_defaulted_data
      end
      # the coupler carries what arrives at the other busbar: line and
      # converter for a fault at F2, the transformer for one at F1
      at_f = 1.1 / (z_feeder + z_line) + 1.1 / z_unit
      through = Dict(f.bus => f for f in r.coupler_currents)
      @test Set(keys(through)) == Set(["F1", "F2"])
      @test (through["F2"].from_bus, through["F2"].to_bus, through["F1"].from_bus, through["F1"].to_bus) == ("F1", "F2", "F2", "F1")
      @test through["F2"].ik_kA ≈ abs(1.1 / (z_feeder + z_line) + 0.22 * at_f / abs(at_f)) * to_kA rtol = 1e-9
      @test through["F1"].ik_kA ≈ 1.1 / abs(z_unit) * to_kA rtol = 1e-9
      @test !through["F1"].ring
      plain = runShortCircuit!(net, sc)
      @test isempty(plain.contributions) && isempty(plain.coupler_currents)
      # a second coupler beside the first: a ring, each carries half
      addLink!(net = net, fromBus = "F1", toBus = "F2")
      halves = runShortCircuit!(net, sc; buses = ["F1"], contributions = true).coupler_currents
      @test length(halves) == 2 && all(f -> f.ring && isapprox(f.ik_kA, through["F1"].ik_kA / 2; rtol = 1e-9), halves)
    end)() end

    run_short_circuit_parallel_tests()
  end)() end
end

# The parallel sweeps against the serial sweep. run_short_circuit_tests runs
# them in the pf profile; the threads profile (tools/run_gates.sh threads)
# repeats them with four threads.
function run_short_circuit_parallel_tests()

  @testset "parallel all-bus sweep identity (Phase 3)" begin (function ()
    net = _sc_sweep_net(3, 40)
    for case in (:max, :min)
      serial = runShortCircuit!(net; case = case, parallel_enabled = false)
      # row-by-row equality, == on all fields, NaN-aware via isequal,
      # for the capped-serial fallback AND the genuinely parallel sweep
      for max_tasks in (1, Threads.nthreads())
        par = runShortCircuit!(net; case = case, parallel_enabled = true, parallel_max_tasks = max_tasks, parallel_min_work_items = 2)
        @test length(par.rows) == length(serial.rows)
        @test isequal(serial.rows, par.rows)
      end
    end
    parallel_comparison_report("sc all-bus sweep, 3 rings of 40 buses")

    # sweep_method = :takahashi: one selected-inverse pass per island;
    # must agree with :solves to machine precision (documented: not
    # bitwise) with identical statuses/flags, serial and parallel alike
    @test_throws ArgumentError runShortCircuit!(net; sweep_method = :bogus)
    @test_throws ArgumentError runShortCircuit!(net; takahashi_min_buses = 0)
    solves_ref = runShortCircuit!(net; case = :max, sweep_method = :solves, parallel_enabled = false)
    # sweep_method = :auto (the default): below the island threshold it is
    # bitwise the solves sweep, with threshold 1 bitwise the takahashi
    # sweep; the strategy choice itself never changes a row
    auto_small = runShortCircuit!(net; case = :max, sweep_method = :auto, takahashi_min_buses = 10_000, parallel_enabled = false)
    @test isequal(auto_small.rows, solves_ref.rows)
    auto_tak = runShortCircuit!(net; case = :max, sweep_method = :auto, takahashi_min_buses = 1, parallel_enabled = false)
    tak_ref = runShortCircuit!(net; case = :max, sweep_method = :takahashi, parallel_enabled = false)
    @test isequal(auto_tak.rows, tak_ref.rows)
    for parallel in (false, true)
      tak = runShortCircuit!(net; case = :max, sweep_method = :takahashi, parallel_enabled = parallel, parallel_min_work_items = 2)
      @test length(tak.rows) == length(solves_ref.rows)
      # the serial takahashi sweep is deterministic: a repeated run is bitwise equal
      parallel || @test isequal(tak.rows, tak_ref.rows)
      for i in eachindex(solves_ref.rows)
        a, b = solves_ref.rows[i], tak.rows[i]
        @test a.status === b.status
        @test a.contains_defaulted_data == b.contains_defaulted_data
        if a.status === :ok
          @test isapprox(a.ik_kA, b.ik_kA; rtol = 1e-10)
          @test isapprox(a.zk_ohm, b.zk_ohm; rtol = 1e-10)
          @test isapprox(a.sk_MVA, b.sk_MVA; rtol = 1e-10)
        else
          @test isequal(a.ik_kA, b.ik_kA)
        end
      end
    end

    # parallel sweep equality with buses = :all on the shipped operated
    # grid (load_fixture_net: runs on every install; the case declares
    # its own IEC 60909 source, so no hand-attached external grid)
    net60 = load_fixture_net("sp_case60")
    s60 = runShortCircuit!(net60; buses = :all, case = :max, parallel_enabled = false)
    p60 = runShortCircuit!(net60; buses = :all, case = :max, parallel_enabled = true, parallel_min_work_items = 2)
    @test isequal(s60.rows, p60.rows)
    parallel_comparison_report("sc all-bus sweep, sp_case60")
  end)() end
end
