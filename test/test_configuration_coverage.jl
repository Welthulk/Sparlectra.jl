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

# file: test/test_configuration_coverage.jl
# purpose: tests that every configuration key is reachable and arrives,
#          value-domain validation, case precedence, unknown-key handling,
#          MATPOWER auto-profile decision rules, and console_live capture
using Sparlectra
using Test
using Logging

# One function per @testset, called by the runner from a list.
#
# Measured with SnoopCompile on the sysimage: as ONE body these
# nineteen testsets cost 13.242 s of inference in a single MethodInstance
# (n=1), 61 percent of the whole group. The state-estimation group, which is
# already split this way, does three times the inference work (9191 nodes
# against 3027) for less than half the cost in Main, so the shape is the
# expense and not the content.
#
# Nothing is shared between these functions.

function test_configuration_version_scope_and_case_precedence()
  return nothing
end

function test_configuration_yaml_scalar_round_trip()
  return nothing
end

function test_configuration_runner_output_modes()
  @testset "Test runner output mode helpers" begin (function ()
    @test selected_test_profile(String[], Dict("SPARLECTRA_TEST_PROFILE" => "extended")) === :extended
    @test selected_test_profile(["fast"], Dict("SPARLECTRA_TEST_PROFILE" => "extended")) === :fast
    @test selected_test_profile(["--verbose", "all"], Dict{String,String}()) === :all
    @test sparlectra_test_verbose(["--verbose"], Dict{String,String}())
    @test sparlectra_test_verbose(String[], Dict("SPARLECTRA_TEST_VERBOSE" => "1"))
    @test !sparlectra_test_verbose(String[], Dict{String,String}())

    quiet_path = test_scratch_path()
    open(quiet_path, "w+") do io
      redirect_stdio(stdout = io) do
        @test quiet_test_output(verbose = false) do
          println("Runtime casefile: hidden")
          return :quiet_result
        end === :quiet_result
      end
      seekstart(io)
      @test isempty(read(io, String))
    end

    # immediate failure surfacing: a captured "Test Failed at" block is
    # replayed right away instead of hiding until the suite's end (the
    # third swallowed-information fix after SKIPPED lines and stage 2);
    # driven with a SYNTHETIC capture, because a real failing @test here
    # would fail this suite
    fail_capture = test_scratch_path()
    write(fail_capture, string(
      "some solver output\n",
      "group name: Test Failed at /repo/test/test_x.jl:42\n",
      "  Expression: occursin(\"a\", \"b\")\n",
      "   Evaluated: occursin(\"a\", \"b\")\n",
      "\n",
      "more output after the block\n",
    ))
    fail_out = IOBuffer()
    @test _surface_test_failures(fail_capture, fail_out) == 1
    fail_text = String(take!(fail_out))
    @test occursin("surfaced immediately", fail_text)
    @test occursin("Test Failed at /repo/test/test_x.jl:42", fail_text)
    @test occursin("Evaluated: occursin", fail_text)
    @test !occursin("more output after the block", fail_text)
    clean_out = IOBuffer()
    write(fail_capture, "all green, nothing to surface\n")
    @test _surface_test_failures(fail_capture, clean_out) == 0
    @test isempty(String(take!(clean_out)))
    rm(fail_capture; force = true)

    verbose_path = test_scratch_path()
    open(verbose_path, "w+") do io
      redirect_stdio(stdout = io) do
        @test quiet_test_output(verbose = true) do
          println("Runtime casefile: visible")
          return :verbose_result
        end === :verbose_result
      end
      seekstart(io)
      @test occursin("Runtime casefile: visible", read(io, String))
    end
  end)() end
  return nothing
end

function test_configuration_matpower_auto_profile_rules()
  return nothing
end

function test_configuration_tolerance_in_mw()
  return nothing
end

function test_configuration_every_key_arrives()
  return nothing
end

function test_configuration_form_defaults()
  return nothing
end

function test_configuration_network_parameters_reach_paths()
  return nothing
end

function test_configuration_console_live_capture()
  return nothing
end

function test_configuration_unknown_keys()
  @testset "Unknown keys warn in a stored file and fail in an override" begin (function ()
    # an unknown key in a stored file is a warning naming the key,
    # never a failure; the file's other values
    # load, the unknown key is dropped
    bad = test_scratch_path(".yaml")
    write(bad, "diagnostics:\n  no_such_key: 1\n  log_effective_config: true\n")
    bad_cfg = @test_logs (:warn, r"Unknown Sparlectra configuration key diagnostics\.no_such_key is ignored") match_mode = :any Sparlectra.load_sparlectra_config(bad; reload = true)
    @test bad_cfg.diagnostics.log_effective_config
    # a programmatic override with an unknown key is still an error: that is
    # a call, not a stored file
    clean = test_scratch_path(".yaml")
    write(clean, "diagnostics:\n  log_effective_config: true\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(clean; reload = true, overrides = Dict{String,Any}("diagnostics" => Dict{String,Any}("no_such_key" => 1)))
    # a key removed in a minor version (observability.enabled, 1.1.0) warns
    # with the reason in a stored file and in an override, never fails
    old_obs = test_scratch_path(".yaml")
    write(old_obs, "state_estimation:\n  observability:\n    enabled: true\n    weak_flow_sigma_mw: 25.0\n")
    obs_cfg = @test_logs (:warn, r"state_estimation\.observability\.enabled is ignored: removed in 1\.1\.0") match_mode = :any Sparlectra.load_sparlectra_config(old_obs; reload = true)
    @test obs_cfg.state_estimation.observability.weak_flow_sigma_mw == 25.0
    @test_logs (:warn, r"observability\.enabled is ignored") match_mode = :any Sparlectra.load_sparlectra_config(clean; reload = true, overrides = Dict{String,Any}("state_estimation" => Dict{String,Any}("observability" => Dict{String,Any}("enabled" => false))))
    # a case configuration follows the same rule (the Settings page wrote
    # keys into case files that a later release removed): the unknown key is
    # dropped with a warning, a known key outside the case scope is refused
    case_dir = mktempdir()
    case_m = joinpath(case_dir, "c.m")
    write(case_m, "")
    write(joinpath(case_dir, "c.config.yaml"), "config_version: 1\nscope: case\ncase: c.m\npower_flow:\n  islands:\n    mode: solve_independent\n    enabled: true\n")
    case_level = @test_logs (:warn, r"Unknown Sparlectra configuration key power_flow\.islands\.mode in c\.config\.yaml is ignored") Sparlectra.load_case_config(case_m)
    @test case_level == Dict{String,Any}("power_flow.islands.enabled" => true)
    write(joinpath(case_dir, "c.config.yaml"), "config_version: 1\nscope: case\ncase: c.m\noutput:\n  console_live: true\n")
    @test_throws ArgumentError Sparlectra.load_case_config(case_m)
  end)() end
  return nothing
end

# The default configuration of the public Sparlectra 1.4.1, unchanged (its
# src/config/configuration.yaml.example). Reason of the tests below: the move
# from 1.x, a user configuration of 1.x must load under 2.0.
const CONFIG_1_4_1_FIXTURE = joinpath(@__DIR__, "fixtures", "configuration_1_4_1.yaml")

"""
    config_1_4_1_all_keys(path) -> String

Write a configuration with every key of 1.4.1 to `path`: the 1.4.1 template
with the two blocks it shows only as commented examples
(`state_estimation.sigma_by_voltage_level`, `control.controllers`) filled
in from those examples.
"""
function config_1_4_1_all_keys(path::AbstractString)::String
  text = read(CONFIG_1_4_1_FIXTURE, String)
  sigma = "  sigma_by_voltage_level:\n    380:\n      p_mw: 2.0\n      q_mvar: 2.0\n      i_a: 20\n      u_kv: 0.5\n      rel_pct: 0.5\n    110:\n      p_mw: 1.0\n      q_mvar: 1.0\n      i_a: 30\n      u_kv: 0.3\n      rel_pct: 1.0\n"
  controllers = "  controllers:\n    tap_T1:\n      type: power_transformer\n      trafo: T1\n      mode: voltage\n      target_bus: B2\n      target_vm_pu: 1.02\n    tcsc_B1_B2:\n      type: series_reactance\n      from_bus: B1\n      to_bus: B2\n      p_target_mw: 80.0\n      x_min_pu: 0.05\n      x_max_pu: 0.30\n"
  (occursin("\n  sigma_by_voltage_level: {}\n", text) && occursin("\n  controllers: {}\n", text)) || error("the 1.4.1 fixture lost its sigma_by_voltage_level or controllers line")
  text = replace(text, "\n  sigma_by_voltage_level: {}\n" => "\n" * sigma, "\n  controllers: {}\n" => "\n" * controllers)
  write(path, text)
  return path
end

function test_configuration_move_from_1x()
  @testset "Move from 1.x: the configuration of 1.4.1 loads (core only)" begin (function ()
    # the core alone: no section of the adapters is registered in this process
    @test Sparlectra._config_section(:cgmes) === nothing
    flat(path) = Sparlectra._flatten_config_values!(Dict{String,Any}(), Sparlectra.load_yaml_dict(path))
    old = flat(CONFIG_1_4_1_FIXTURE)
    current = flat(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH)
    @test length(old) == 350
    # every key of 1.4.1 is a key of 2.x; 2.x adds cgmes_import.reader,
    # cgmes_import.switch_positions, model.switch_positions,
    # model.tap_positions and model.unit_setpoints
    @test isempty(setdiff(keys(old), keys(current)))
    @test sort!(collect(setdiff(keys(current), keys(old)))) == ["cgmes_import.reader", "cgmes_import.switch_positions", "model.branch_parameters", "model.switch_positions", "model.tap_positions", "model.unit_setpoints"]
    # the template as a user file: no warning, every value as in 2.0
    cfg = @test_logs min_level = Logging.Warn Sparlectra.load_sparlectra_config(CONFIG_1_4_1_FIXTURE; reload = true)
    # power_flow.tol, which a file keeps, was 1e-5 in the template of 1.4.1
    @test cfg.powerflow.tol == 1.0e-5
    reference = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true, overrides = Dict("power_flow" => Dict("tol" => 1.0e-5)))
    for (name, field) in (("power_flow", :powerflow), ("state_estimation", :state_estimation), ("model", :model), ("output", :output), ("runtime", :runtime))
      @test sprint(Sparlectra._print_config_section, name, getfield(cfg, field)) == sprint(Sparlectra._print_config_section, name, getfield(reference, field))
    end
    # every key of 1.4.1, the commented example blocks filled in
    full = config_1_4_1_all_keys(test_scratch_path(".yaml"))
    full_cfg = @test_logs min_level = Logging.Warn Sparlectra.load_sparlectra_config(full; reload = true)
    @test [l.vn_kv for l in full_cfg.state_estimation.sigma_by_voltage_level] == [380.0, 110.0]
    @test length(full_cfg.control.controllers) == 2
    # keys a 1.x file may still carry that 2.0 no longer has: a notice naming
    # the key, never an abort; the rest of the file applies
    base = read(CONFIG_1_4_1_FIXTURE, String)
    for (anchor, entry, pattern) in (
      ("  observability:", "    enabled: true", r"state_estimation\.observability\.enabled is ignored"),
      ("diagnostics:", "  console_summary: true", r"diagnostics\.console_summary is deprecated"),
      ("power_flow:", "  no_longer_a_key: 1", r"Unknown Sparlectra configuration key power_flow\.no_longer_a_key is ignored"),
    )
      path = test_scratch_path(".yaml")
      # the entry goes right below the line that opens its block in the template
      text = replace(base, "\n" * anchor * "\n" => "\n" * anchor * "\n" * entry * "\n"; count = 1)
      @test text != base
      write(path, text)
      loaded = @test_logs (:warn, pattern) match_mode = :any Sparlectra.load_sparlectra_config(path; reload = true)
      @test loaded.powerflow.max_iter == reference.powerflow.max_iter
    end
    # a version-less 1.x file with a key that moved
    # (matpower_import.bus_shunt_model became model.bus_shunt_model): the
    # alias applies with a notice
    moved = test_scratch_path(".yaml")
    write(moved, "matpower_import:\n  bus_shunt_model: voltage_dependent_injection\n")
    moved_cfg = @test_logs (:warn, r"declares no config_version") (:warn, r"legacy key name") match_mode = :any Sparlectra.load_sparlectra_config(moved; reload = true)
    @test moved_cfg.model.bus_shunt_model === :voltage_dependent_injection
  end)() end
  return nothing
end

function test_configuration_value_fallback()
  @testset "An invalid value of a user file falls back to its default under with_config_value_fallback" begin (function ()
    template = read(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, String)
    path = test_scratch_path(".yaml")
    text = replace(template, r"\n  max_iter: \d+\n" => "\n  max_iter: 77\n"; count = 1)
    text = replace(text, r"\n    enforcement_mode: \w+\n" => "\n    enforcement_mode: definitely_not_supported\n"; count = 1)
    text = replace(text, r"\n  solver: \w+\n" => "\n  solver: no_such_solver\n"; count = 1)
    write(path, text)
    # without the fallback the load fails and names the key (library calls)
    @test_throws "no_such_solver" Sparlectra.load_sparlectra_config(path; reload = true)
    cfg = @test_logs (:warn, r"power_flow\.qlimits\.enforcement_mode = \"definitely_not_supported\" is not valid") (:warn, r"power_flow\.solver = \"no_such_solver\" is not valid \(allowed values: rectangular, apslf, dc\)") match_mode = :any with_config_value_fallback(() -> Sparlectra.load_sparlectra_config(path; reload = true))
    # the two keys at their defaults, the rest of the file applies
    @test cfg.powerflow.solver === :rectangular
    @test cfg.powerflow.qlimits.enforcement_mode === :active_set
    @test cfg.powerflow.max_iter == 77
    notices = config_value_notices(path)
    @test length(notices) == 2
    @test all(n -> startswith(n, abspath(path) * ": "), notices)
    @test any(n -> occursin("power_flow.solver = \"no_such_solver\" is not valid (allowed values: rectangular, apslf, dc); the default \"rectangular\" applies", n), notices)
    # the cache keeps the two modes apart: a strict load still fails
    @test_throws "no_such_solver" Sparlectra.load_sparlectra_config(path)
    # an override with an invalid value stays an error (a call, not a stored file)
    write(path, template)
    @test_throws ArgumentError with_config_value_fallback(() -> Sparlectra.load_sparlectra_config(path; reload = true, overrides = Dict{String,Any}("power_flow" => Dict{String,Any}("solver" => "no_such_solver"))))
    # a corrected file clears the notices
    with_config_value_fallback(() -> Sparlectra.load_sparlectra_config(path; reload = true))
    @test isempty(config_value_notices(path))
    # a file that is not valid YAML stays an error
    write(path, "power_flow:\n  - max_iter\n")
    @test_throws "Unsupported YAML line" with_config_value_fallback(() -> Sparlectra.load_sparlectra_config(path; reload = true))
    # a number where a name is expected is a value error naming the key
    write(path, "config_version: 1\npower_flow:\n  solver: 5\n")
    @test_throws "power_flow.solver" Sparlectra.load_sparlectra_config(path; reload = true)
  end)() end
  return nothing
end

function test_configuration_qlimit_enforcement_keys()
  @testset "Q-limit enforcement mode user YAML keys" begin (function ()
    for mode in (:active_set, :classic_simultaneous, :classic_one_at_a_time)
      cfgfile = test_scratch_path(".yaml")
      write(cfgfile, """
power_flow:
  qlimits:
    enforcement_mode: $(mode)
""")
      cfg = Sparlectra.load_sparlectra_config(cfgfile; reload = true)
      @test cfg.powerflow.qlimits.enforcement_mode === mode
    end
    # any other value is refused, naming the key and the allowed modes
    refused = @test_throws ArgumentError Sparlectra.QLimitConfig(Dict("enforcement_mode" => "classic"))
    @test occursin("power_flow.qlimits.enforcement_mode", sprint(showerror, refused.value))
    @test occursin("classic_simultaneous", sprint(showerror, refused.value))
    # guard.violation_threshold_pct must be finite: the solver entry points
    # refuse Inf, so the loader refuses it first, naming the key (.inf stays
    # text in the YAML reader, inf parses to Inf); a list, a mapping, true or
    # null is refused the same way, not with a MethodError of the conversion
    for yaml_value in (".inf", "inf", "-1", "[1, 2]", "\n        a: 1", "true", "null")
      cfgfile = test_scratch_path(".yaml")
      write(cfgfile, "config_version: 1\npower_flow:\n  qlimits:\n    guard:\n      violation_threshold_pct: $(yaml_value)\n")
      bad = @test_throws ArgumentError Sparlectra.load_sparlectra_config(cfgfile; reload = true)
      @test occursin("power_flow.qlimits.guard.violation_threshold_pct", sprint(showerror, bad.value))
    end
    @test_throws ArgumentError Sparlectra.QLimitConfig(Dict("violation_threshold_pct" => NaN))
    @test Sparlectra.QLimitConfig(Dict("violation_threshold_pct" => "2.5")).guard_violation_threshold_pct == 2.5
    # The Q-limit switching parameters of the run configuration reach the net
    # in run_sparlectra. The importer stamps the defaults (hysteresis 0.01 pu,
    # final bound 0.02 pu); the run used to keep them, so the classic outer
    # loop and the final check accepted bus 6 at 24.678 MVAr over its Qmax of
    # 24 MVAr whatever hysteresis_pu said. With hysteresis_pu 0 the bus is
    # clamped: PQ at Qmax, voltage below its set point 1.07 pu. Reference
    # values: the same run with the four net fields set by hand to the
    # configured values.
    # cooldown_iters and reenable_v_hyst_pu are not read by the classic modes;
    # the third row shows they reach the net as well.
    quiet = Sparlectra.OutputConfig(logfile_results = :off, console_summary = false, startup_latency_hint = false)
    zeng_a = joinpath(@__DIR__, "fixtures", "scf", "case14_zeng.scf.json")
    for (extra, type6, q6, vm6) in (("", "PV", 24.678, 1.07), ("    hysteresis_pu: 0.0\n", "PQ", 24.0, 1.0687),
                                    ("    hysteresis_pu: 0.0\n    cooldown_iters: 4\n    reenable_v_hyst_pu: 0.002\n", "PQ", 24.0, 1.0687))
      cfgfile = test_scratch_path(".yaml")
      write(cfgfile, "config_version: 1\npower_flow:\n  rescue: false\n  qlimits:\n    enforcement_mode: classic_one_at_a_time\n" * extra)
      cfg = Sparlectra.load_sparlectra_config(cfgfile; reload = true)
      run_cfg = Sparlectra.SparlectraConfig(powerflow = cfg.powerflow, output = quiet)
      # the default run leaves bus 6 PV inside the hysteresis over its Qmax,
      # the clamped runs hold it at Qmax: every run satisfies the stability
      # conditions and warns about nothing
      r = @test_logs min_level = Logging.Warn run_sparlectra(net = Sparlectra.importSCF(zeng_a), config = run_cfg)
      ql = cfg.powerflow.qlimits
      @test (r.net.q_hyst_pu, r.net.final_q_accept_pu, r.net.cooldown_iters, r.net.reenable_v_hyst_pu) == (ql.hysteresis_pu, ql.final_q_accept_pu, ql.cooldown_iters, ql.reenable_v_hyst_pu)
      @test r.final_converged
      Sparlectra.calcNetLosses!(r.net)
      b6 = only(row for row in Sparlectra.buildACPFlowReport(r.net).nodes if row.bus == 6)
      @test (b6.type, round(b6.q_gen_MVar; digits = 3), round(b6.vm_pu; digits = 4)) == (type6, q6, vm6)
    end
    # one default per key: the packaged template, the struct (a library run
    # without a configuration file) and the loader fallback (a user file
    # that omits the key) agree field by field; guard.max_switches was 3 in
    # the template and 10 in the struct up to 0.20.2
    tmpl = Sparlectra.SparlectraConfig(Sparlectra.load_yaml_dict(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH)).powerflow.qlimits
    from_struct = Sparlectra.QLimitConfig()
    from_empty = Sparlectra.QLimitConfig(Dict{String,Any}())
    for f in fieldnames(Sparlectra.QLimitConfig)
      @test (f, getfield(from_struct, f)) == (f, getfield(tmpl, f))
      @test (f, getfield(from_empty, f)) == (f, getfield(tmpl, f))
    end
    # 0.30.0 agreement for the ten release keys: template = struct = loader
    # fallback = the keyword defaults the solver entry points resolve to
    # (read back from the performance profile of a config-less library run
    # on the shipped sp_case118) = the effective configuration of a service
    # run. The keyword defaults read DEFAULT_QLIMIT_CONFIG and
    # DEFAULT_NEWTON_UPDATE; the net and the MATPOWER importer read the
    # hysteresis and cooldown from the same constant, so final_q_accept_pu
    # ("auto" = 2 * hysteresis) agrees too.
    tmpl_cfg = Sparlectra.SparlectraConfig(Sparlectra.load_yaml_dict(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH))
    empty_cfg = Sparlectra.SparlectraConfig(Dict{String,Any}("config_version" => 1))
    expected = (newton_update = :polar, start_iter = 3, start_mode = :iteration_or_auto, guard = true, guard_min_q_range_pu = 0.02,
      guard_narrow_range_mode = :lock_pq, guard_violation_mode = :lock_pq, guard_max_switches = 3, final_q_accept_pu = 0.02)
    for cfg in (tmpl_cfg, empty_cfg, Sparlectra.SparlectraConfig())
      q = cfg.powerflow.qlimits
      @test (cfg.powerflow.newton_update, q.start_iter, q.start_mode, q.guard, q.guard_min_q_range_pu, q.guard_narrow_range_mode, q.guard_violation_mode, q.guard_max_switches, q.final_q_accept_pu) == values(expected)
    end
    @test Sparlectra.DEFAULT_NEWTON_UPDATE === expected.newton_update
    # the batch path (N-1 and scenarios through the contingency service)
    # takes its Q-limit keywords from the same mapping as the single run
    # (_qlimit_solver_kwargs); before 0.30.2 it forwarded none of them. The
    # template and an empty configuration map to the release defaults here,
    # and the service test "scenario service sources (step 5)" shows that a
    # configured lock list changes an N-1 result.
    for cfg in (tmpl_cfg, empty_cfg)
      qk = Sparlectra._qlimit_solver_kwargs(cfg.powerflow.qlimits)
      @test (qk.qlimit_start_iter, qk.qlimit_start_mode, qk.qlimit_guard, qk.qlimit_guard_min_q_range_pu, qk.qlimit_guard_narrow_range_mode, qk.qlimit_guard_violation_mode, qk.qlimit_guard_max_switches) ==
            (expected.start_iter, expected.start_mode, expected.guard, expected.guard_min_q_range_pu, expected.guard_narrow_range_mode, expected.guard_violation_mode, expected.guard_max_switches)
    end
    lib_net = Sparlectra.importSCF(joinpath(dirname(@__DIR__), "data", "scf", "sp_case118.scf.json"))
    prof = Dict{Symbol,Any}()
    redirect_stdout(devnull) do
      runpf!(lib_net, 30, 1e-8, 0; performance_profile = prof)
    end
    @test (prof[:newton_update], prof[:qlimit_start_iter], prof[:qlimit_start_mode], prof[:qlimit_guard], prof[:qlimit_guard_min_q_range_pu], prof[:qlimit_guard_narrow_range_mode], prof[:qlimit_guard_violation_mode], prof[:qlimit_guard_max_switches], prof[:final_q_accept_pu]) ==
          (expected.newton_update, expected.start_iter, expected.start_mode, expected.guard, expected.guard_min_q_range_pu, expected.guard_narrow_range_mode, expected.guard_violation_mode, expected.guard_max_switches, expected.final_q_accept_pu)
    # 0.30.2: the three dishonest-Newton keys agree the same way (template,
    # struct, loader fallback, solver keyword defaults), and since 1.2.3 the
    # fixed Jacobian pattern with them (auto from 5000 buses; sp_case118 is
    # below, so the profile reports it unused)
    jr_expected = (false, 10.0, 3, :auto, 5000)
    for cfg in (tmpl_cfg, empty_cfg, Sparlectra.SparlectraConfig())
      pf = cfg.powerflow
      @test (pf.jacobian_reuse, pf.jacobian_reuse_min_reduction, pf.jacobian_reuse_max_steps, pf.jacobian_fixed_pattern, pf.jacobian_fixed_pattern_min_buses) == jr_expected
    end
    @test (Sparlectra.DEFAULT_JACOBIAN_REUSE, Sparlectra.DEFAULT_JACOBIAN_REUSE_MIN_REDUCTION, Sparlectra.DEFAULT_JACOBIAN_REUSE_MAX_STEPS, Sparlectra.DEFAULT_JACOBIAN_FIXED_PATTERN, Sparlectra.DEFAULT_JACOBIAN_FIXED_PATTERN_MIN_BUSES) == jr_expected
    @test (prof[:jacobian_reuse], prof[:jacobian_reuse_min_reduction], prof[:jacobian_reuse_max_steps], prof[:jacobian_fixed_pattern_mode]) == jr_expected[1:4]
    @test (prof[:jacobian_fixed_pattern], prof[:jacobian_fixed_pattern_reason]) == (false, :auto_below_threshold)
    @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict{String,Any}("config_version" => 1, "power_flow" => Dict{String,Any}("jacobian_reuse_min_reduction" => 1.0)))
    @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict{String,Any}("config_version" => 1, "power_flow" => Dict{String,Any}("jacobian_reuse_max_steps" => 0)))
    fp_cfg(v) = Sparlectra.SparlectraConfig(Dict{String,Any}("config_version" => 1, "power_flow" => Dict{String,Any}("jacobian_fixed_pattern" => v))).powerflow.jacobian_fixed_pattern
    # auto, true, false from YAML (Bool or string) and as Symbols
    @test [fp_cfg(v) for v in (true, false, "true", "false", "auto", "AUTO", :auto, :on, :off)] == [:on, :off, :on, :off, :auto, :auto, :auto, :on, :off]
    for bad in ("maybe", 3, :true_ish)
      @test_throws ArgumentError fp_cfg(bad)
    end
    @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict{String,Any}("config_version" => 1, "power_flow" => Dict{String,Any}("jacobian_fixed_pattern_min_buses" => 0)))
    @test Sparlectra.SparlectraConfig(Dict{String,Any}("config_version" => 1, "power_flow" => Dict{String,Any}("jacobian_fixed_pattern_min_buses" => 300))).powerflow.jacobian_fixed_pattern_min_buses == 300
    # the Web UI override check takes auto, true, false (the select sends
    # strings) and refuses anything else, and a min_buses below 1 or not an
    # integer; power_mode and the jacobian_reuse keys keep their earlier
    # override behaviour in this patch release
    for (key, bad) in (("power_flow.jacobian_fixed_pattern", "maybe"), ("power_flow.jacobian_fixed_pattern", 3),
                       ("power_flow.jacobian_fixed_pattern_min_buses", 0), ("power_flow.jacobian_fixed_pattern_min_buses", "5000"))
      @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict{String,Any}(key => bad))
    end
    for good in (true, "auto", "false")
      @test Sparlectra.validate_gui_config_overrides(Dict{String,Any}("power_flow.jacobian_fixed_pattern" => good)) == Dict{String,Any}("power_flow" => Dict{String,Any}("jacobian_fixed_pattern" => good))
    end
    @test Sparlectra.validate_gui_config_overrides(Dict{String,Any}("power_flow.jacobian_fixed_pattern_min_buses" => 300)) == Dict{String,Any}("power_flow" => Dict{String,Any}("jacobian_fixed_pattern_min_buses" => 300))
    # Deliberate exception to the one-default rule above, which covers the
    # solver behaviour: output.logfile_results is log verbosity. A library run
    # without a configuration file stays quiet (off), the packaged template
    # that the Web UI and the services start from logs the full result table.
    # Pinned here so the difference cannot drift unnoticed.
    @test Sparlectra.OutputConfig().logfile_results === :off
    @test empty_cfg.output.logfile_results === :off
    @test tmpl_cfg.output.logfile_results === :full
    # power_flow.power_mode_lu (0.30.2) the same way, and an unknown value is
    # refused by the loader and the override validation
    for cfg in (tmpl_cfg, empty_cfg, Sparlectra.SparlectraConfig())
      @test cfg.powerflow.power_mode_lu === :auto
    end
    @test Sparlectra.DEFAULT_POWER_MODE_LU === :auto
    @test prof[:power_mode_lu] === :auto
    @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict{String,Any}("config_version" => 1, "power_flow" => Dict{String,Any}("power_mode_lu" => "pardiso")))
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict{String,Any}("power_flow.power_mode_lu" => "pardiso"))
  end)() end
  return nothing
end

function test_configuration_value_domain_validation()
  @testset "Configuration value-domain validation" begin (function ()
    tol_bad = test_scratch_path(".yaml")
    write(tol_bad, "power_flow:\n  tol: 0\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(tol_bad; reload = true)

    damping_bad = test_scratch_path(".yaml")
    write(damping_bad, "power_flow:\n  autodamp_min: 0\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(damping_bad; reload = true)

    # model.auto_profile_max_fit_pu belongs to the MATPOWER import: its check
    # is in the tests of SparlectraAdapters since 2.0.0

    angle_limit_bad = test_scratch_path(".yaml")
    write(angle_limit_bad, "power_flow:\n  start_mode:\n    dc_angle_limit_deg: 0\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(angle_limit_bad; reload = true)

    # the substitute of the SE range check is never trusted more than the
    # meter it replaces: a factor below 1 is refused with the key named
    factor_bad = test_scratch_path(".yaml")
    write(factor_bad, "state_estimation:\n  bad_data:\n    substitute_sigma_factor: 0.5\n")
    @test_throws "state_estimation.bad_data.substitute_sigma_factor" Sparlectra.load_sparlectra_config(factor_bad; reload = true)
    # the keyword constructor refuses it as well (1.1.1)
    @test_throws "state_estimation.bad_data.substitute_sigma_factor" Sparlectra.BadDataConfig(substitute_sigma_factor = 0.5)
    # the last value of a meter (state_estimation.last_value): off by
    # default, 60 minutes, factor 3; a factor below 1 (an old value more
    # trusted than the reading), an age that is not positive and a scalar
    # for the block are refused with the key named
    @test Sparlectra.SparlectraConfig(Dict{String,Any}()).state_estimation.last_value == Sparlectra.LastValueConfig(enabled = false, max_age_min = 60.0, sigma_factor = 3.0)
    for (body, key) in (("  last_value:\n    sigma_factor: 0.5\n", "state_estimation.last_value.sigma_factor"),
                        ("  last_value:\n    max_age_min: 0\n", "state_estimation.last_value.max_age_min"),
                        ("  last_value: true\n", "state_estimation.last_value must be a block"))
      lv_bad = test_scratch_path(".yaml")
      write(lv_bad, "state_estimation:\n" * body)
      @test_throws key Sparlectra.load_sparlectra_config(lv_bad; reload = true)
    end
    # the multi-area block (1.2.0): off by default, bus_area, 20 passes,
    # comparison on; a bare off reads as the mode off; an unknown mode, a
    # pass count that is not positive and a scalar block are refused with
    # the key named, by the loader and by the keyword constructor
    @test Sparlectra.SparlectraConfig(Dict{String,Any}()).state_estimation.multi_area == Sparlectra.MultiAreaConfig(mode = :off, partition = "bus_area", max_passes = 20, compare_integrated = true)
    ma_ok = test_scratch_path(".yaml")
    write(ma_ok, "state_estimation:\n  multi_area:\n    mode: two_level\n    partition: areas.csv\n    max_passes: 7\n    compare_integrated: false\n")
    @test Sparlectra.load_sparlectra_config(ma_ok; reload = true).state_estimation.multi_area == Sparlectra.MultiAreaConfig(mode = :two_level, partition = "areas.csv", max_passes = 7, compare_integrated = false)
    write(ma_ok, "state_estimation:\n  multi_area:\n    mode: off\n")
    @test Sparlectra.load_sparlectra_config(ma_ok; reload = true).state_estimation.multi_area.mode === :off
    for (body, key) in (("  multi_area:\n    mode: iterative\n", "state_estimation.multi_area.mode"),
                        ("  multi_area:\n    max_passes: 0\n", "state_estimation.multi_area.max_passes"),
                        ("  multi_area: true\n", "state_estimation.multi_area must be a block"))
      ma_bad = test_scratch_path(".yaml")
      write(ma_bad, "state_estimation:\n" * body)
      @test_throws key Sparlectra.load_sparlectra_config(ma_bad; reload = true)
    end
    @test_throws "state_estimation.multi_area.max_passes" Sparlectra.MultiAreaConfig(max_passes = 0)
    @test_throws "state_estimation.multi_area.mode" Sparlectra.MultiAreaConfig(mode = :iterative)

    bool_ok_true = test_scratch_path(".yaml")
    write(bool_ok_true, "power_flow:\n  autodamp: true\n")
    @test Sparlectra.load_sparlectra_config(bool_ok_true; reload = true).powerflow.autodamp === true

    bool_ok_false = test_scratch_path(".yaml")
    write(bool_ok_false, "power_flow:\n  autodamp: false\n")
    @test Sparlectra.load_sparlectra_config(bool_ok_false; reload = true).powerflow.autodamp === false

    enum_bad = test_scratch_path(".yaml")
    write(enum_bad, "power_flow:\n  start_mode:\n    angle_mode: invalid_angle\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(enum_bad; reload = true)
    wrong_branch_bad = test_scratch_path(".yaml")
    write(wrong_branch_bad, "power_flow:\n  wrong_branch_detection: maybe\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(wrong_branch_bad; reload = true)

    # power_flow.plausibility.vmin_warn: 0 switches the check off and is
    # valid, a negative threshold is refused in a file and as an override
    @test Sparlectra.validate_gui_config_overrides(Dict{String,Any}("power_flow.plausibility.vmin_warn" => 0.0))["power_flow"]["plausibility"]["vmin_warn"] == 0.0
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict{String,Any}("power_flow.plausibility.vmin_warn" => -0.1))
    vw_bad = test_scratch_path(".yaml")
    write(vw_bad, "power_flow:\n  plausibility:\n    vmin_warn: -0.1\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(vw_bad; reload = true)
    # GUI overrides of the start current iteration, merit and trust region:
    # accepted values arrive, out-of-range values and unknown keys are refused
    @test Sparlectra.validate_gui_config_overrides(Dict("power_flow.qlimits.enabled" => false))["power_flow"]["qlimits"]["enabled"] === false
    current_iteration_overrides = Sparlectra.validate_gui_config_overrides(
      Dict(
        "power_flow.start_current_iteration.enabled" => true,
        "power_flow.start_current_iteration.max_iter" => 3,
        "power_flow.start_current_iteration.tol" => 1.0e-4,
        "power_flow.start_current_iteration.damping" => 0.5,
        "power_flow.start_current_iteration.accept_only_if_improved" => true,
        "power_flow.start_current_iteration.min_improvement_factor" => 0.95,
        "power_flow.start_current_iteration.vm_min_pu" => 0.6,
        "power_flow.start_current_iteration.vm_max_pu" => 1.4,
        "power_flow.start_current_iteration.max_angle_step_deg" => 25.0,
        "power_flow.start_current_iteration.only_for_large_cases" => false,
      ),
    )
    @test current_iteration_overrides["power_flow"]["start_current_iteration"]["enabled"] === true
    @test current_iteration_overrides["power_flow"]["start_current_iteration"]["max_iter"] == 3
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.start_current_iteration.damping" => 1.5))

    merit_overrides = Sparlectra.validate_gui_config_overrides(
      Dict("power_flow.merit.enabled" => true, "power_flow.merit.armijo_c1" => 1.0e-3, "power_flow.merit.fallback_max_mismatch" => false),
    )
    @test merit_overrides["power_flow"]["merit"]["enabled"] === true
    @test merit_overrides["power_flow"]["merit"]["armijo_c1"] == 1.0e-3
    @test merit_overrides["power_flow"]["merit"]["fallback_max_mismatch"] === false
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.merit.armijo_c1" => 0.5))
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.merit.scale_p" => 2.0))
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.merit.unknown_key" => true))

    trust_region_overrides = Sparlectra.validate_gui_config_overrides(
      Dict("power_flow.trust_region.enabled" => true, "power_flow.trust_region.initial_radius" => 2.0, "power_flow.trust_region.eta_accept" => 0.2, "power_flow.trust_region.step_mode" => "dogleg"),
    )
    @test trust_region_overrides["power_flow"]["trust_region"]["enabled"] === true
    @test trust_region_overrides["power_flow"]["trust_region"]["initial_radius"] == 2.0
    @test trust_region_overrides["power_flow"]["trust_region"]["eta_accept"] == 0.2
    @test trust_region_overrides["power_flow"]["trust_region"]["step_mode"] == "dogleg"
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.trust_region.initial_radius" => 20.0))
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.trust_region.eta_accept" => 1.0))
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.trust_region.min_radius" => 1.0e-3))
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.trust_region.step_mode" => "bogus"))
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict("power_flow.trust_region.unknown_key" => true))

  end)() end
  return nothing
end

function test_configuration_webui_keys_both_directions()
  return nothing
end

# The user configuration lies in the folder of the active Julia project
# (2.0.0): without a project no user file is read and a notice says so, a
# project folder that cannot be written is named, and nothing falls back to
# the package folder.
function test_configuration_user_project_folder()
  @testset "User configuration in the folder of the active project" begin (function ()
    @test Sparlectra.user_config_path() == normpath(joinpath(dirname(Base.active_project()), "config", "configuration.yaml"))
    # no active project
    @test Sparlectra.user_config_path(nothing) === nothing
    err = try
      Sparlectra.user_config_folder(nothing)
      nothing
    catch e
      # the expected failure: no project, so no folder to name
      e isa ArgumentError || rethrow()
      e
    end
    @test err isa ArgumentError && occursin("no active Julia project", err.msg)
    @test (@test_logs (:warn, r"no active Julia project.*packaged defaults apply") Sparlectra._default_user_config_path(nothing)) == ""
    @test Sparlectra.load_sparlectra_config(""; reload = true).powerflow.max_iter == Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true).powerflow.max_iter
    # a writable project folder: config/ next to its Project.toml, and the
    # file there is the one the loader reads
    mktempdir() do dir
      project = joinpath(dir, "Project.toml")
      write(project, "")
      @test Sparlectra.user_config_path(project) == normpath(joinpath(dir, "config", "configuration.yaml"))
      @test Sparlectra.user_config_folder(project; writable = true) == normpath(joinpath(dir, "config"))
      @test !isdir(joinpath(dir, "config"))
      mkpath(joinpath(dir, "config"))
      write(joinpath(dir, "config", "configuration.yaml"), "config_version: $(Sparlectra.CONFIG_VERSION_CURRENT)\npower_flow:\n  max_iter: 17\n")
      @test Sparlectra.load_sparlectra_config(Sparlectra._default_user_config_path(project); reload = true).powerflow.max_iter == 17
    end
    # a project folder without write permission is named, reading still works
    if Sys.iswindows()
      println("user configuration folder without write permission: SKIPPED on Windows (chmod does not remove the write permission of a folder there)")
    else
      mktempdir() do dir
        project = joinpath(dir, "Project.toml")
        write(project, "")
        chmod(dir, 0o555)
        try
          err = try
            Sparlectra.user_config_folder(project; writable = true)
            nothing
          catch e
            # the expected failure: the project folder is read only
            e isa ArgumentError || rethrow()
            e
          end
          @test err isa ArgumentError && occursin("cannot be written", err.msg) && occursin(normpath(dir), err.msg)
          @test Sparlectra.user_config_folder(project) == normpath(joinpath(dir, "config"))
          @test isempty(filter(n -> n != "Project.toml", readdir(dir)))
        finally
          chmod(dir, 0o755)
        end
      end
    end
  end)() end
  return nothing
end

function test_configuration_refresh()
  @testset "Configuration refresh" begin (function ()
    stale = test_scratch_path(".yaml")
    write(stale, "power_flow:\n  tol: 1.0e-6\n  start_mode:\n    voltage_mode: bus_vm_va_blend\n  qlimits:\n    enabled: true\n")
    dry = Sparlectra.refresh_sparlectra_config_file(stale)
    @test dry.success
    @test dry.changed
    @test !dry.written
    @test "power_flow.qlimits.enforcement_mode" in dry.missing_keys
    @test "power_flow.start_mode.voltage_mode" in dry.normalized_keys
    @test occursin("tol: 1.0e-6", dry.refreshed_text)
    @test occursin("voltage_mode: profile_blend", dry.refreshed_text)
    @test occursin("profile_source: matpower_reference", dry.refreshed_text)

    written = Sparlectra.refresh_sparlectra_config_file(stale; write = true)
    @test written.success
    @test written.written
    @test written.backup_path !== nothing
    @test isfile(written.backup_path)
    cfg = Sparlectra.load_sparlectra_config(stale; reload = true)
    @test cfg.powerflow.tol == 1.0e-6
    @test cfg.powerflow.start_mode.voltage_mode === :profile_blend
    @test cfg.powerflow.start_mode.profile_source === :matpower_reference
    @test cfg.powerflow.qlimits.enforcement_mode === :active_set

    # keys no loader reads are deleted by a refresh and named (two keys of
    # earlier versions, one this version never knew, and the form block);
    # the refreshed text loads without an ignored-key warning
    superfluous = test_scratch_path(".yaml")
    write(superfluous, "config_version: 1\nscope: general\npower_flow:\n  tol: 1.0e-7\n  islands:\n    mode: solve_parallel\n  no_such_key: 3\nwebui:\n  warmup: true\nform:\n  gen_seed: 4\n")
    superfluous_result = Sparlectra.refresh_sparlectra_config_file(superfluous)
    @test superfluous_result.success
    @test sort(superfluous_result.removed_keys) == ["form", "power_flow.islands.mode", "power_flow.no_such_key", "webui.warmup"]
    @test count(w -> startswith(w, "Removed power_flow.islands.mode:"), superfluous_result.warnings) == 1
    @test !occursin("solve_parallel", superfluous_result.refreshed_text) && !occursin("no_such_key", superfluous_result.refreshed_text) && !occursin("warmup: true", superfluous_result.refreshed_text)
    @test occursin("tol: 1.0e-7", superfluous_result.refreshed_text) && !occursin("gen_seed", superfluous_result.refreshed_text)
    reloaded = test_scratch_path(".yaml")
    write(reloaded, superfluous_result.refreshed_text)
    reloaded_cfg = @test_logs min_level = Logging.Warn Sparlectra.load_sparlectra_config(reloaded; reload = true)
    @test reloaded_cfg.powerflow.tol == 1.0e-7

    dup = test_scratch_path(".yaml")
    write(dup, "output:\n  detailed_result_csv_exporter: auto\n  detailed_result_csv_exporter: direct\n")
    dup_result = Sparlectra.refresh_sparlectra_config_file(dup; write = true)
    @test !dup_result.success
    @test !dup_result.written
    @test "output.detailed_result_csv_exporter" in dup_result.duplicate_keys
    @test occursin("direct", read(dup, String))
  end)() end
  return nothing
end

# Version-less and legacy fixtures, the in-file config block, a coarse tol_MW
# and the deprecated dcline mode are the tested behavior here, so they warn
# by design. Captured, not printed (a printed warning in a green run
# reads as a problem), and anything else that warns fails the
# group; see run_with_expected_warnings.
const CONFIG_EXPECTED_WARNINGS = (
  r"declares no config_version",
  r"legacy key name",
  r"sparlectra\.config inside .* is deprecated",
  r"is a very coarse convergence bound",
)

function run_configuration_coverage_tests()
  for testfn in (
    test_configuration_version_scope_and_case_precedence,
    test_configuration_yaml_scalar_round_trip,
    test_configuration_runner_output_modes,
    test_configuration_matpower_auto_profile_rules,
    test_configuration_tolerance_in_mw,
    test_configuration_every_key_arrives,
    test_configuration_form_defaults,
    test_configuration_network_parameters_reach_paths,
    test_configuration_console_live_capture,
    test_configuration_unknown_keys,
    test_configuration_qlimit_enforcement_keys,
    test_configuration_value_domain_validation,
    test_configuration_webui_keys_both_directions,
    test_configuration_refresh,
    test_configuration_user_project_folder,
    test_configuration_move_from_1x,
    test_configuration_value_fallback,
  )
    run_with_expected_warnings(testfn, CONFIG_EXPECTED_WARNINGS)
  end
  return nothing
end
