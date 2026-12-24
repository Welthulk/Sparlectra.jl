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

function _leaf_paths(x; prefix = "")
  paths = String[]
  if x isa AbstractDict
    for key in sort!(collect(keys(x)); by = k -> String(k))
      k = String(key)
      child = x[key]
      child_prefix = isempty(prefix) ? k : string(prefix, ".", k)
      append!(paths, _leaf_paths(child; prefix = child_prefix))
    end
  else
    push!(paths, prefix)
  end
  return paths
end

function _canonical_yaml_leaf_keys()
  yaml = Sparlectra.load_yaml_dict(joinpath(@__DIR__, "..", "src", "config", "configuration.yaml.example"))
  return Set(_leaf_paths(yaml))
end

function _auto_profile_shift_case()
  base = 100.0
  bus = [
    1.0 3.0 0.0 0.0 0.0 0.0 1.0 1.0 0.0 110.0 1.0 1.1 0.9
    2.0 1.0 0.0 0.0 0.0 0.0 1.0 1.0 -5.0 110.0 1.0 1.1 0.9
  ]
  branch = [1.0 2.0 0.01 0.10 0.0 999.0 999.0 999.0 1.0 10.0 1.0 -360.0 360.0]
  ybus = SparlectraAdapters.MatpowerIO.build_ybus_matpower(bus, branch, base; matpower_shift_unit = :deg, matpower_shift_sign = 1.0, matpower_ratio = :normal)
  v = bus[:, 8] .* cis.(bus[:, 9] .* (pi / 180.0))
  scalc = v .* conj.(ybus * v)
  bus[2, 3] = -real(scalc[2]) * base
  bus[2, 4] = -imag(scalc[2]) * base
  gen = [1.0 0.0 0.0 999.0 -999.0 1.0 100.0 1.0 999.0 0.0]
  return SparlectraAdapters.MatpowerIO.MatpowerCase("auto_profile_shift", base, bus, gen, branch, nothing, nothing)
end

function _auto_profile_pv_mismatch_case()
  mpc = _auto_profile_shift_case()
  bus = copy(mpc.bus)
  bus[2, 2] = 2.0
  bus[2, 8] = 1.00
  gen = [
    1.0 0.0 0.0 999.0 -999.0 1.0 100.0 1.0 999.0 0.0
    2.0 0.0 0.0 999.0 -999.0 1.04 100.0 1.0 999.0 0.0
  ]
  return SparlectraAdapters.MatpowerIO.MatpowerCase("auto_profile_pv", mpc.baseMVA, bus, gen, mpc.branch, nothing, nothing)
end

# The shipped nine-bus case with its stored VM/VA columns replaced by a
# state that is SOLVED under the given reading of the shift column and the
# ratio: the stored voltages are kept, and the loads of the PQ buses and the
# Pg of the PV buses are set to the injections those voltages produce with
# that reading's Ybus (the same construction as `_auto_profile_shift_case`).
# The exporter cannot write such a file, it always writes the shift in
# degrees with the standard sign, so the fixture is built here. Branch 2
# (the 2-7 step-up transformer) gets a shift of 0.05 in the file column:
# 0.05 rad under the rad readings, 0.05 deg under the deg readings, so the
# readings are distinguishable.
function _auto_profile_case9_solved_under(; shift_unit::Symbol, shift_sign::Float64, ratio::Symbol)
  mpc = SparlectraAdapters.MatpowerIO.read_case(abspath(joinpath(dirname(@__DIR__), "data", "mpower", "sp_case9.m")))
  base = mpc.baseMVA
  bus = copy(mpc.bus)
  gen = copy(mpc.gen)
  branch = copy(mpc.branch)
  branch[2, 10] = 0.05
  for r in axes(bus, 1)
    bus[r, 8] = 1.0 + 0.02 * sin(r)
    bus[r, 9] = Int(bus[r, 2]) == 3 ? 0.0 : 4.0 * cos(r)
  end
  ybus = SparlectraAdapters.MatpowerIO.build_ybus_matpower(bus, branch, base; matpower_shift_unit = shift_unit, matpower_shift_sign = shift_sign, matpower_ratio = ratio)
  v = bus[:, 8] .* cis.(bus[:, 9] .* (pi / 180.0))
  scalc = v .* conj.(ybus * v)
  for r in axes(bus, 1)
    btype = Int(bus[r, 2])
    if btype == 1
      bus[r, 3] = -real(scalc[r]) * base
      bus[r, 4] = -imag(scalc[r]) * base
    elseif btype == 2
      g = findfirst(row -> Int(gen[row, 1]) == Int(bus[r, 1]), axes(gen, 1))
      gen[g, 2] = real(scalc[r]) * base + bus[r, 3]
    end
  end
  return SparlectraAdapters.MatpowerIO.MatpowerCase(string("sp_case9_", shift_unit, "_", shift_sign, "_", ratio), base, bus, gen, branch, nothing, nothing)
end

# The same case with its VM/VA columns perturbed after the construction:
# the stored state then fits NO reading (the situation of the PEGASE
# files), and the scan must not pick a convention from it.
function _auto_profile_case9_perturbed()
  mpc = _auto_profile_case9_solved_under(shift_unit = :deg, shift_sign = 1.0, ratio = :normal)
  bus = copy(mpc.bus)
  for r in axes(bus, 1)
    Int(bus[r, 2]) == 3 && continue
    bus[r, 8] += isodd(r) ? 0.05 : -0.05
    bus[r, 9] += isodd(r) ? 10.0 : -10.0
  end
  return SparlectraAdapters.MatpowerIO.MatpowerCase("sp_case9_perturbed", mpc.baseMVA, bus, mpc.gen, mpc.branch, nothing, nothing)
end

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
  @testset "configuration version, scope, and case precedence" begin (function ()
    dir = mktempdir()
    # a version newer than the running Sparlectra is an error, not a guess
    v9 = joinpath(dir, "v9.yaml")
    write(v9, "config_version: 99\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(v9; reload = true)
    # a case-scope file cannot pose as the general configuration
    vc = joinpath(dir, "vc.yaml")
    write(vc, "config_version: 1\nscope: case\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(vc; reload = true)

    # case configuration file: header binding and scope policing
    case_m = joinpath(dir, "case57.m")
    write(case_m, "% fixture\n")
    cc = Sparlectra.case_config_path(case_m)
    # a MATPOWER case binds <file name>.config.yaml (0.15.0): it never shares
    # a file with the SCF export of the same stem
    @test basename(cc) == "case57.m.config.yaml"
    scf_cc = joinpath(dir, "case57.config.yaml")
    write(cc, "config_version: 1\nscope: case\ncase: other.m\npower_flow:\n  max_iter: 43\n")
    err_mismatch = try
      Sparlectra.load_case_config(case_m)
      nothing
    catch err
      err
    end
    @test err_mismatch isa ArgumentError
    @test occursin("case_config_mismatch", sprint(showerror, err_mismatch))
    # a session-scope key in a case configuration is a hard error
    write(cc, "config_version: 1\nscope: case\ncase: case57.m\noutput:\n  console_summary: false\n")
    err_scope = try
      Sparlectra.load_case_config(case_m)
      nothing
    catch err
      err
    end
    @test err_scope isa ArgumentError
    @test occursin("not case scope", sprint(showerror, err_scope))
    # the canonical .scf.json double extension binds <stem>.config.yaml
    @test basename(Sparlectra.case_config_path(joinpath(dir, "case57.scf.json"))) == "case57.config.yaml"
    # precedence, one key on each level, highest first: override,
    # case configuration file, deprecated in-file block, general file
    general = joinpath(dir, "general.yaml")
    write(general, "config_version: 1\nscope: general\npower_flow:\n  max_iter: 41\n")
    scf_case = joinpath(dir, "case57.scf.json")
    scf_root = string(
      "{\"version\": \"1.0\", \"type\": \"input\", \"is_batch\": false, \"attributes\": {}, \"data\": {}, ",
      "\"sparlectra\": {\"format_version\": \"", Sparlectra.SCF_FORMAT_VERSION, "\", \"config\": {\"power_flow.max_iter\": 42}}}",
    )
    write(scf_case, scf_root)
    write(scf_cc, "config_version: 1\nscope: case\ncase: case57.scf.json\npower_flow:\n  max_iter: 43\n")
    with_override = Sparlectra.resolve_config(general, scf_case, Dict{String,Any}("power_flow.max_iter" => 44))
    @test with_override.config.powerflow.max_iter == 44
    with_case_file = Sparlectra.resolve_config(general, scf_case)
    @test with_case_file.config.powerflow.max_iter == 43
    rm(scf_cc)
    with_block = Sparlectra.resolve_config(general, scf_case)
    @test with_block.config.powerflow.max_iter == 42
    # case-scope keys resolve against the defaults, format independent:
    # the PRESENCE of a case configuration file makes the case
    # self-contained, so a case-scope key the file does not set resolves
    # to the packaged default, NOT to the general file, for every input
    # format alike; machine-scope keys still come from the general file,
    # and a case WITHOUT a config file keeps the full chain
    write(general, "config_version: 1\nscope: general\npower_flow:\n  max_iter: 41\noutput:\n  console_max_rows: 33\n")
    write(scf_case, string("{\"version\": \"1.0\", \"type\": \"input\", \"is_batch\": false, \"attributes\": {}, \"data\": {}, ", "\"sparlectra\": {\"format_version\": \"", Sparlectra.SCF_FORMAT_VERSION, "\"}}"))
    tmpl_max_iter = Sparlectra.SparlectraConfig(Sparlectra.load_yaml_dict(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH)).powerflow.max_iter
    @test tmpl_max_iter != 41
    # no case config file: the general file participates, .scf.json included
    @test Sparlectra.resolve_config(general, scf_case).config.powerflow.max_iter == 41
    # with a case config file that sets ANOTHER key, the missing key falls
    # to the packaged default; the machine-scope key still applies
    write(scf_cc, "config_version: 1\nscope: case\ncase: case57.scf.json\npower_flow:\n  tol: 1.0e-6\n")
    two_stage = Sparlectra.resolve_config(general, scf_case)
    @test two_stage.config.powerflow.max_iter == tmpl_max_iter
    @test two_stage.config.powerflow.tol == 1.0e-6
    @test two_stage.config.output.console_max_rows == 33
    # the same rule on a MATPOWER case: format independent
    plain = joinpath(dir, "plain57.m")
    write(plain, "% fixture\n")
    plain_cc = Sparlectra.case_config_path(plain)
    write(plain_cc, "config_version: 1\nscope: case\ncase: plain57.m\npower_flow:\n  tol: 1.0e-6\n")
    @test Sparlectra.resolve_config(general, plain).config.powerflow.max_iter == tmpl_max_iter
    rm(plain_cc)
    # a case level or an explicit override still beats the default
    write(scf_cc, "config_version: 1\nscope: case\ncase: case57.scf.json\npower_flow:\n  max_iter: 43\n")
    @test Sparlectra.resolve_config(general, scf_case).config.powerflow.max_iter == 43
    @test Sparlectra.resolve_config(general, scf_case, Dict{String,Any}("power_flow.max_iter" => 44)).config.powerflow.max_iter == 44
    rm(scf_cc)
    # the QSTS run keys are case scope like qsts.series.*: the general file
    # reaches a case without a case file, a case file beats it, an override
    # beats the case file. Each level carries a value the level below does
    # not, so a level that is not read shows.
    qsts_keys(r) = (r.config.qsts.mode, r.config.qsts.base_step, r.config.qsts.snapshot_controls)
    general_text(mode, step, controls) = "config_version: 1\nscope: general\npower_flow:\n  max_iter: 41\noutput:\n  console_max_rows: 33\nqsts:\n  mode: $(mode)\n  base_step: $(step)\n  snapshot_controls: $(controls)\n"
    write(general, general_text("snapshots", 2, true))
    @test qsts_keys(Sparlectra.resolve_config(general, scf_case)) == (:snapshots, 2, true)
    write(general, general_text("off", 2, false))
    write(scf_cc, "config_version: 1\nscope: case\ncase: case57.scf.json\nqsts:\n  mode: snapshots\n  base_step: 3\n  snapshot_controls: true\n")
    @test qsts_keys(Sparlectra.resolve_config(general, scf_case)) == (:snapshots, 3, true)
    @test qsts_keys(Sparlectra.resolve_config(general, scf_case, Dict{String,Any}("qsts.mode" => "off", "qsts.base_step" => 4, "qsts.snapshot_controls" => false))) == (:off, 4, false)
    # the keys of the sequential run, the same three levels: defaults from
    # the general file, the case file beats it, an override beats the case
    seq_keys(r) = (r.config.qsts.mode, r.config.qsts.sequential_start, r.config.qsts.resync_every, r.config.qsts.dead_time_steps, r.config.qsts.hunting_window,
                   r.config.qsts.vm_min_pu, r.config.qsts.vm_max_pu, r.config.qsts.loading_max_pct)
    rm(scf_cc)
    @test seq_keys(Sparlectra.resolve_config(general, scf_case)) == (:off, :previous, 0, 0, 3, 0.9, 1.1, 100.0)
    write(general, general_text("off", 2, false) * "  sequential_start: snapshot\n  resync_every: 4\n  dead_time_steps: 1\n")
    @test seq_keys(Sparlectra.resolve_config(general, scf_case)) == (:off, :snapshot, 4, 1, 3, 0.9, 1.1, 100.0)
    write(scf_cc, "config_version: 1\nscope: case\ncase: case57.scf.json\nqsts:\n  mode: sequential\n  resync_every: 8\n  dead_time_steps: 2\n  hunting_window: 5\n  vm_min_pu: 0.95\n  vm_max_pu: 1.05\n  loading_max_pct: 80\n")
    # a case file makes the case self-contained: sequential_start, which it
    # does not set, is the packaged default again, not the general value
    @test seq_keys(Sparlectra.resolve_config(general, scf_case)) == (:sequential, :previous, 8, 2, 5, 0.95, 1.05, 80.0)
    local seq_override = Dict{String,Any}("qsts.sequential_start" => "snapshot", "qsts.resync_every" => 0, "qsts.dead_time_steps" => 3, "qsts.hunting_window" => 4,
                                          "qsts.vm_min_pu" => 0.92, "qsts.vm_max_pu" => 1.08, "qsts.loading_max_pct" => 90.0)
    @test seq_keys(Sparlectra.resolve_config(general, scf_case, seq_override)) == (:sequential, :snapshot, 0, 3, 4, 0.92, 1.08, 90.0)
    # the value domains, on the override path and in the typed parser, each
    # error with the key named
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict{String,Any}("qsts.base_step" => 0))
    @test_throws ArgumentError Sparlectra.validate_gui_config_overrides(Dict{String,Any}("qsts.mode" => "parallel"))
    @test_throws ArgumentError Sparlectra.QstsConfig(Dict{String,Any}("qsts" => Dict{String,Any}("base_step" => 0)))
    @test_throws ArgumentError Sparlectra.QstsConfig(Dict{String,Any}("qsts" => Dict{String,Any}("mode" => "parallel")))
    @test Sparlectra.QstsConfig(Dict{String,Any}("qsts" => Dict{String,Any}("mode" => "sequential"))).mode === :sequential
    for (key, value, words) in [("hunting_window", 2, "qsts.hunting_window must be >= 3"), ("resync_every", -1, "qsts.resync_every must be >= 0"),
                                ("dead_time_steps", -2, "qsts.dead_time_steps must be >= 0"), ("sequential_start", "base", "qsts.sequential_start must be one of"),
                                ("vm_min_pu", -0.1, "qsts.vm_min_pu must be"), ("vm_max_pu", 0.85, "qsts.vm_max_pu must be finite and above qsts.vm_min_pu"),
                                ("loading_max_pct", 0.0, "qsts.loading_max_pct must be")]
      @test_throws words Sparlectra.QstsConfig(Dict{String,Any}("qsts" => Dict{String,Any}(key => value)))
      @test_throws string("qsts.", key) Sparlectra.validate_gui_config_overrides(Dict{String,Any}(string("qsts.", key) => value == 0.85 ? -1.0 : value))
    end
    # the start strategy and the wrong-branch bounds are case scope (a case
    # file could neither switch the start projection off nor widen the bus
    # angle bound that the stored solution of case_ACTIVSg70k exceeds): the
    # case file beats the template, an override beats the case file
    start_keys(r) = (r.config.powerflow.start_mode.start_projection, r.config.powerflow.start_mode.try_dc_start, r.config.powerflow.start_mode.try_blend_scan,
                     r.config.powerflow.wrong_branch_max_bus_angle_deg, r.config.powerflow.wrong_branch_min_low_vm_count)
    write(scf_cc, "config_version: 1\nscope: case\ncase: case57.scf.json\npower_flow:\n  wrong_branch_max_bus_angle_deg: 180.0\n  wrong_branch_min_low_vm_count: 3\n  start_mode:\n    start_projection: false\n    try_dc_start: false\n    try_blend_scan: false\n")
    @test start_keys(Sparlectra.resolve_config(general, scf_case)) == (false, false, false, 180.0, 3)
    @test start_keys(Sparlectra.resolve_config(general, scf_case, Dict{String,Any}("power_flow.start_mode.start_projection" => true, "power_flow.wrong_branch_max_bus_angle_deg" => 150.0))) == (true, false, false, 150.0, 3)
    @test_throws "power_flow.wrong_branch_max_bus_angle_deg" Sparlectra.validate_gui_config_overrides(Dict{String,Any}("power_flow.wrong_branch_max_bus_angle_deg" => -1.0))
    # the source report of effective_config.yaml names the case file for a
    # bound it sets, and lists every wrong-branch key
    bound_report = Sparlectra._config_source_report("", Dict{String,Any}(), Dict{String,Any}("power_flow" => Dict{String,Any}("wrong_branch_max_bus_angle_deg" => 180.0));
                                                    case_config = Dict{String,Any}("power_flow.wrong_branch_max_bus_angle_deg" => 180.0))
    @test (bound_report["power_flow"]["wrong_branch_max_bus_angle_deg"]["source"], bound_report["power_flow"]["wrong_branch_max_bus_angle_deg"]["value"]) == ("case_sidecar", 180.0)
    @test all(in(Sparlectra.CONFIG_OVERRIDE_REPORT_KEYS), filter(k -> startswith(k, "power_flow.wrong_branch"), collect(Sparlectra.GUI_EDITABLE_CONFIG_KEYS)))
    @test_throws "power_flow.start_mode.try_dc_start" Sparlectra.validate_gui_config_overrides(Dict{String,Any}("power_flow.start_mode.try_dc_start" => "yes"))
    rm(scf_cc)
    plain = joinpath(dir, "plain57.m")
    write(plain, "% fixture\n")
    with_general = Sparlectra.resolve_config(general, plain)
    @test with_general.config.powerflow.max_iter == 41
    # write_case_config round trip: header written, case scope enforced,
    # empty settings remove the file
    written = Sparlectra.write_case_config(plain, Dict{String,Any}("power_flow.max_iter" => 77); form = Dict{String,Any}("se_tol" => 1.0e-7))
    content = read(written, String)
    @test occursin("scope: case", content)
    @test occursin("case: plain57.m", content)
    @test Sparlectra.load_case_config(plain) == Dict{String,Any}("power_flow.max_iter" => 77)
    @test Sparlectra.resolve_config(general, plain).config.powerflow.max_iter == 77
    # YAML 1.1 lookalikes: the enum value "off" is quoted on write and
    # survives the round trip as a string (bare `off` came back as the
    # boolean false)
    written_off = Sparlectra.write_case_config(plain, Dict{String,Any}("model.auto_profile" => "off"))
    @test occursin("auto_profile: \"off\"", read(written_off, String))
    @test Sparlectra.load_case_config(plain)["model.auto_profile"] == "off"
    Sparlectra.write_case_config(plain, Dict{String,Any}())
    @test !isfile(written)
    # a case file next to a CGMES zip sets the qsts.series keys; a zip
    # without one keeps the defaults (resolve_config does not open the zip,
    # so the zip itself is not created)
    zip_case = joinpath(dir, "series.zip")
    write(Sparlectra.case_config_path(zip_case), "config_version: 1\nscope: case\ncase: series.zip\nqsts:\n  series:\n    min_structural_overlap: 1.0\n    max_gap: 45\n")
    zcfg = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, zip_case).config
    @test zcfg.qsts.series.min_structural_overlap == 1.0 && zcfg.qsts.series.max_gap == 45.0 && zcfg.qsts.series.max_injection_churn === nothing
    @test Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, joinpath(dir, "other.zip")).config.qsts.series == Sparlectra.QstsSeriesConfig()
  end)() end
  return nothing
end

function test_configuration_yaml_scalar_round_trip()
  @testset "YAML scalar write/read round trip" begin (function ()
    # the writer's self-inverse contract: every string written by
    # _yaml_scalar_text must come back from the repository's own reader
    # with identical type and value (the bare enum value "off" once came
    # back as boolean false). Table per the review: the YAML 1.1 boolean
    # family, null spellings, number forms, dates, colon/hash strings,
    # symbol and list lookalikes, padded values, ordinary identifiers.
    for s in ("off", "on", "yes", "no", "Off", "TRUE", "false", "null", "~", "y", "n", "007", "-5", "+5", ".5", "1e3", "1.0", "0x1f", "2026-09-02", ":symbolish", "[1, 2]", " padded ", "with: colon", "hash # inside", "recommend", "case57.m", "excel_de")
      text = Sparlectra._yaml_scalar_text(s)
      back = Sparlectra.parse_yaml_scalar(text)
      @test back isa AbstractString
      @test String(back) == s
    end
    # non-strings keep their types through the same pair
    for v in (true, false, 42, 1.5)
      @test Sparlectra.parse_yaml_scalar(Sparlectra._yaml_scalar_text(v)) === v
    end
  end)() end
  return nothing
end

function test_configuration_runner_output_modes()
  return nothing
end

function test_configuration_matpower_auto_profile_rules()
  @testset "MATPOWER auto-profile decision rules" begin (function ()
    mpc = _auto_profile_shift_case()
    cfg = Sparlectra.SparlectraConfig(Dict(
      "model" => Dict("auto_profile" => "off"),
      "matpower_import" => Dict("shift_unit" => "rad"),
    ))
    off = SparlectraAdapters.matpower_import_auto_profile(mpc, cfg; mode = :off)
    @test isempty(off.rows)
    @test off.config.matpower.shift_unit === :rad

    rec = SparlectraAdapters.matpower_import_auto_profile(mpc, cfg; mode = :recommend)
    @test rec.config.matpower.shift_unit === :rad
    shift_unit_row = only(row for row in rec.rows if row.option == "matpower_import.shift_unit")
    @test shift_unit_row.recommended == "deg"
    @test shift_unit_row.action === :recommend

    apply_cfg = Sparlectra.SparlectraConfig(Dict(
      "model" => Dict("auto_profile" => "apply"),
      "matpower_import" => Dict("shift_unit" => "rad"),
    ))
    applied = SparlectraAdapters.matpower_import_auto_profile(mpc, apply_cfg; mode = :apply)
    @test applied.config.matpower.shift_unit === :deg
    applied_row = only(row for row in applied.rows if row.option == "matpower_import.shift_unit")
    @test applied_row.action === :applied
    @test any(pair -> first(pair) === :shift_unit && last(pair) === :deg, applied.applied)
    convention_rows = SparlectraAdapters._matpower_import_auto_profile_convention_scan(mpc)
    @test length(convention_rows) == 8

    ambiguous_cfg = Sparlectra.SparlectraConfig(Dict("model" => Dict("auto_profile" => "apply")))
    ambiguous = SparlectraAdapters.matpower_import_auto_profile(_auto_profile_pv_mismatch_case(), ambiguous_cfg; mode = :apply)
    compare_row = only(row for row in ambiguous.rows if row.option == "matpower_import.compare_voltage_reference")
    @test compare_row.recommended == "hybrid"
    @test compare_row.action === :applied
    @test ambiguous.config.matpower.compare_voltage_reference === :hybrid
    @test any(pair -> first(pair) === :compare_voltage_reference && last(pair) === :hybrid, ambiguous.applied)

    explicit_start_cfg = Sparlectra.SparlectraConfig(Dict(
      "model" => Dict("auto_profile" => "apply"),
      "power_flow" => Dict(
        "start_mode" => Dict(
          "angle_mode" => "classic",
          "voltage_mode" => "classic",
          "profile_source" => "flat",
        ),
        "qlimits" => Dict("start_mode" => "iteration"),
      ),
    ))
    fragile_scan = mpc -> [
      (shift_unit = :deg, shift_sign = 1.0, ratio = :normal, stats = (; ok = true), score = 0.01),
      (shift_unit = :deg, shift_sign = -1.0, ratio = :normal, stats = (; ok = true), score = 0.01),
      (shift_unit = :deg, shift_sign = 1.0, ratio = :reciprocal, stats = (; ok = true), score = 0.01),
      (shift_unit = :deg, shift_sign = -1.0, ratio = :reciprocal, stats = (; ok = true), score = 0.01),
      (shift_unit = :rad, shift_sign = 1.0, ratio = :normal, stats = (; ok = true), score = 0.01),
      (shift_unit = :rad, shift_sign = -1.0, ratio = :normal, stats = (; ok = true), score = 0.01),
      (shift_unit = :rad, shift_sign = 1.0, ratio = :reciprocal, stats = (; ok = true), score = 0.01),
      (shift_unit = :rad, shift_sign = -1.0, ratio = :reciprocal, stats = (; ok = true), score = 0.01),
    ]
    conservative_mpc = _auto_profile_pv_mismatch_case()
    conservative_mpc.gen[:, 4] .= 1.0
    conservative_mpc.gen[:, 5] .= 0.0
    conservative = SparlectraAdapters.matpower_import_auto_profile(conservative_mpc, explicit_start_cfg; mode = :apply, convention_scan = fragile_scan)
    @test conservative.config.powerflow.start_mode.angle_mode === :classic
    @test conservative.config.powerflow.start_mode.voltage_mode === :classic
    @test conservative.config.powerflow.start_mode.profile_source === :flat
    @test conservative.config.powerflow.qlimits.start_mode === :iteration
    start_angle_row = only(row for row in conservative.rows if row.option == "power_flow.start_mode.angle_mode")
    qlimit_row = only(row for row in conservative.rows if row.option == "power_flow.qlimits.start_mode")
    @test start_angle_row.recommended == "dc"
    @test start_angle_row.action === :skipped
    @test qlimit_row.action === :skipped
    oom_cfg = Sparlectra.SparlectraConfig(Dict(
      "model" => Dict("auto_profile" => "apply"),
      "matpower_import" => Dict("shift_unit" => "rad"),
    ))
    oom_result = @test_logs (:warn, r"matpower_auto_profile_scan_skipped") SparlectraAdapters.matpower_import_auto_profile(
      mpc,
      oom_cfg;
      mode = :apply,
      convention_scan = mpc -> throw(OutOfMemoryError()),
    )
    @test oom_result.config.matpower.shift_unit === :rad
    @test isempty(oom_result.applied)
    @test any(row -> occursin("matpower_auto_profile_scan_skipped", row.reason), oom_result.rows)

    # A stored state that fits NO reading is no evidence about the file's
    # convention (the four PEGASE files score
    # 0.5 to 3.9 pu under their best reading, rad/-1, and the scan picked
    # that wrong reading). Above model.auto_profile_max_fit_pu the scan
    # keeps the configured conventions and says why, in both modes.
    perturbed = _auto_profile_case9_perturbed()
    perturbed_rows = SparlectraAdapters._matpower_import_auto_profile_convention_scan(perturbed)
    @test first(perturbed_rows).score > 0.1
    default_apply_cfg = Sparlectra.SparlectraConfig(Dict("model" => Dict("auto_profile" => "apply")))
    @test default_apply_cfg.matpower.auto_profile_max_fit_pu == 0.1
    for mode in (:recommend, :apply)
      res = SparlectraAdapters.matpower_import_auto_profile(perturbed, default_apply_cfg; mode = mode)
      @test res.config.matpower.shift_unit === :deg
      @test res.config.matpower.shift_sign == 1.0
      @test res.config.matpower.ratio === :normal
      @test !any(pair -> first(pair) in (:shift_unit, :shift_sign, :ratio, :bus_shunt_model), res.applied)
      for option in ("matpower_import.shift_unit", "matpower_import.shift_sign", "matpower_import.ratio")
        row = only(r for r in res.rows if r.option == option)
        @test row.action === :keep
        @test row.recommended == row.current
        @test startswith(row.reason, "matpower_auto_profile_scan_inconclusive:")
        @test occursin("not a solved state under any reading", row.reason)
        @test occursin(string("best score ", round(first(perturbed_rows).score; digits = 4), " pu"), row.reason)
        @test occursin("model.auto_profile_max_fit_pu = 0.1", row.reason)
      end
    end
    # the compact console line (the default) carries the reason too, the
    # full table has it on every convention row
    inconclusive = SparlectraAdapters.matpower_import_auto_profile(perturbed, default_apply_cfg; mode = :apply)
    io = IOBuffer()
    SparlectraAdapters.write_matpower_import_auto_profile(io, inconclusive, inconclusive.config; casefile = "sp_case9_perturbed.m")
    @test occursin("not a solved state under any reading", String(take!(io)))

    # the decision rule on the study's own numbers (case1354pegase: best
    # rad/-1 at 0.9991 pu, deg/+1 at 13.0 pu): the default threshold keeps
    # deg/+1 and names the score; a threshold above the best score restores
    # the ranking and recommends rad/-1, so the threshold is what decides
    pegase_scan = mpc -> [
      (shift_unit = :rad, shift_sign = -1.0, ratio = :normal, stats = (; ok = true), score = 0.9991),
      (shift_unit = :rad, shift_sign = -1.0, ratio = :reciprocal, stats = (; ok = true), score = 4.2),
      (shift_unit = :rad, shift_sign = 1.0, ratio = :normal, stats = (; ok = true), score = 9.7),
      (shift_unit = :rad, shift_sign = 1.0, ratio = :reciprocal, stats = (; ok = true), score = 11.0),
      (shift_unit = :deg, shift_sign = 1.0, ratio = :normal, stats = (; ok = true), score = 13.0),
      (shift_unit = :deg, shift_sign = -1.0, ratio = :normal, stats = (; ok = true), score = 13.1),
      (shift_unit = :deg, shift_sign = 1.0, ratio = :reciprocal, stats = (; ok = true), score = 15.0),
      (shift_unit = :deg, shift_sign = -1.0, ratio = :reciprocal, stats = (; ok = true), score = 15.2),
    ]
    pegase_kept = SparlectraAdapters.matpower_import_auto_profile(perturbed, default_apply_cfg; mode = :apply, convention_scan = pegase_scan)
    @test pegase_kept.config.matpower.shift_unit === :deg
    @test pegase_kept.config.matpower.shift_sign == 1.0
    @test !any(pair -> first(pair) in (:shift_unit, :shift_sign, :ratio), pegase_kept.applied)
    pegase_unit_row = only(r for r in pegase_kept.rows if r.option == "matpower_import.shift_unit")
    @test pegase_unit_row.action === :keep
    @test occursin("best score 0.9991 pu above model.auto_profile_max_fit_pu = 0.1", pegase_unit_row.reason)
    raised_cfg = Sparlectra.SparlectraConfig(Dict("model" => Dict("auto_profile" => "apply", "auto_profile_max_fit_pu" => 2.0)))
    @test raised_cfg.matpower.auto_profile_max_fit_pu == 2.0
    pegase_applied = SparlectraAdapters.matpower_import_auto_profile(perturbed, raised_cfg; mode = :apply, convention_scan = pegase_scan)
    @test pegase_applied.config.matpower.shift_unit === :rad
    @test pegase_applied.config.matpower.shift_sign == -1.0
    @test any(pair -> first(pair) === :shift_unit && last(pair) === :rad, pegase_applied.applied)

    # a stored state that IS solved under rad/-1 scores below the threshold
    # under that reading and far above it under the default deg/+1, so the
    # scan still recommends rad/-1 and apply mode still switches to it
    rad_case = _auto_profile_case9_solved_under(shift_unit = :rad, shift_sign = -1.0, ratio = :normal)
    rad_rows = SparlectraAdapters._matpower_import_auto_profile_convention_scan(rad_case)
    @test first(rad_rows).shift_unit === :rad
    @test first(rad_rows).shift_sign == -1.0
    @test first(rad_rows).ratio === :normal
    @test first(rad_rows).score < 1.0e-6
    rad_rec = SparlectraAdapters.matpower_import_auto_profile(rad_case, default_apply_cfg; mode = :recommend)
    @test rad_rec.config.matpower.shift_unit === :deg
    rad_unit_row = only(r for r in rad_rec.rows if r.option == "matpower_import.shift_unit")
    rad_sign_row = only(r for r in rad_rec.rows if r.option == "matpower_import.shift_sign")
    @test rad_unit_row.recommended == "rad"
    @test rad_unit_row.action === :recommend
    @test rad_sign_row.recommended == "-1.0"
    @test rad_sign_row.action === :recommend
    rad_applied = SparlectraAdapters.matpower_import_auto_profile(rad_case, default_apply_cfg; mode = :apply)
    @test rad_applied.config.matpower.shift_unit === :rad
    @test rad_applied.config.matpower.shift_sign == -1.0
    @test rad_applied.config.matpower.ratio === :normal
    @test any(pair -> first(pair) === :shift_unit && last(pair) === :rad, rad_applied.applied)
    @test any(pair -> first(pair) === :shift_sign && last(pair) == -1.0, rad_applied.applied)
  end)() end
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
  @testset "Configuration-derived network parameters reach every construction path" begin (function ()
    # The table from the task, executed. Four paths set these differently once,
    # and a case built through the wrong one ran with hysteresis 0 whatever the
    # configuration said. `bus_shunt_model` is consumed while the shunts are
    # built, so it is checked on the constructed network, not stamped.
    cfg = Sparlectra.SparlectraConfig(Dict(
      "power_flow" => Dict("qlimits" => Dict("cooldown_iters" => 3, "hysteresis_pu" => 0.05),
        "start_mode" => Dict("flatstart" => true)),
      "model" => Dict("bus_shunt_model" => "voltage_dependent_injection", "nominal_frequency_hz" => 60.0),
    ))
    @test cfg.powerflow.qlimits.cooldown_iters == 3
    @test cfg.powerflow.qlimits.hysteresis_pu == 0.05

    # the stamping function itself: one source of truth for all paths
    stamped = Sparlectra.Net(name = "t", baseMVA = 100.0)
    Sparlectra.apply_config_net_parameters!(stamped, cfg)
    @test stamped.cooldown_iters == 3
    @test stamped.q_hyst_pu == 0.05
    @test stamped.flatstart
    # the system frequency is stamped too, unless the case file stated one
    @test stamped.nominal_frequency_hz == 60.0
    stated = Sparlectra.Net(name = "t_stated", baseMVA = 100.0, nominal_frequency_hz = 50.0)
    stated._frequency_from_case = true
    Sparlectra.apply_config_net_parameters!(stated, cfg)
    @test stated.nominal_frequency_hz == 50.0

    # MATPOWER and the case format run through the shared import helper
    warmup = abspath(joinpath(dirname(@__DIR__), "data", "mpower", "warmup_casePST.m"))
    if isfile(warmup)
      mp = Sparlectra._import_sparlectra_net(warmup, nothing, cfg)
      @test mp.cooldown_iters == 3
      @test mp.q_hyst_pu == 0.05
      @test mp.bus_shunt_model === :voltage_dependent_injection
      @test mp.nominal_frequency_hz == 60.0
      d = mktempdir()
      scf = exportSCF(mp; file = joinpath(d, "params.scf.json"))
      sc = Sparlectra._import_sparlectra_net(scf, nothing, cfg)
      @test sc.cooldown_iters == 3
      @test sc.q_hyst_pu == 0.05
      @test sc.nominal_frequency_hz == 60.0
    end

    # CGMES: the importer stamps the same parameters (checked-in sp_casePST
    # delivery); a config of its own keeps the shunt model and frequency
    # of `cfg` away from the CGMES import
    cg_cfg = Sparlectra.SparlectraConfig(Dict("power_flow" => Dict("qlimits" => Dict("cooldown_iters" => 3, "hysteresis_pu" => 0.05))))
    cg = Sparlectra.import_case(cgmes_fixture_dir("sp_casePST"), cg_cfg; requested_format = :cgmes).net
    @test (cg.cooldown_iters, cg.q_hyst_pu) == (3, 0.05)

    # without a configuration the MATPOWER importer takes the template
    # defaults of DEFAULT_QLIMIT_CONFIG
    mpc_plain = (
      name = "case2_defaults",
      baseMVA = 100.0,
      bus = [
        1 3 0.0 0.0 0.0 0.0 1 1.0 0.0 110.0 1 1.1 0.9
        2 1 20.0 10.0 0.0 0.0 1 1.0 0.0 110.0 1 1.1 0.9
      ],
      gen = [1 30.0 0.0 999.0 -999.0 1.0 100.0 1 999.0 0.0 0 0 0 0 0 0 0 0 0 0 0],
      branch = [1 2 0.01 0.05 0.0 9999.0 0.0 0.0 0.0 0.0 1 -60.0 60.0],
      gencost = nothing,
      bus_name = nothing,
    )
    plain = SparlectraAdapters.createNetFromMatPowerCase(mpc = mpc_plain, log = false, flatstart = false)
    @test plain.cooldown_iters == Sparlectra.DEFAULT_QLIMIT_CONFIG.cooldown_iters
    @test plain.q_hyst_pu == Sparlectra.DEFAULT_QLIMIT_CONFIG.hysteresis_pu
  end)() end
  return nothing
end

function test_configuration_console_live_capture()
  return nothing
end

function test_configuration_unknown_keys()
  return nothing
end

function test_configuration_qlimit_enforcement_keys()
  return nothing
end

function test_configuration_value_domain_validation()
  # the cgmes_import rows of the value-domain validation (cut from the core
  # test/test_configuration_coverage.jl: the section belongs to this package)
  @testset "Configuration value-domain validation: cgmes_import" begin (function ()
    # _copy_sparlectra_with_powerflow must carry EVERY field (regression: the
    # former hand-written keyword list silently reset cgmes and webui to
    # defaults on every copy).
    cgmes_cfg = Sparlectra.SparlectraConfig(cgmes = SparlectraAdapters.CGMESImportConfig(start_values = :sv, base_mva = 50.0))
    cgmes_copied = Sparlectra._copy_sparlectra_with_powerflow(cgmes_cfg, cgmes_cfg.powerflow)
    @test cgmes_copied.cgmes.start_values === :sv
    @test cgmes_copied.cgmes.base_mva == 50.0
    @test all(getfield(cgmes_copied, f) == getfield(cgmes_cfg, f) for f in fieldnames(Sparlectra.SparlectraConfig))

    # cgmes_import.start_values: default auto, flat, dc and sv accepted,
    # invalid rejected with the key name in the message.
    # auto is the shipped default: deliveries with an SvVoltage state are
    # solved from it, others take the flat start (resolved per run).
    @test SparlectraAdapters.CGMESImportConfig().start_values === :auto
    flat_forced = test_scratch_path(".yaml")
    write(flat_forced, "cgmes_import:\n  start_values: flat\n")
    @test Sparlectra.load_sparlectra_config(flat_forced; reload = true).cgmes.start_values === :flat
    sv_ok = test_scratch_path(".yaml")
    write(sv_ok, "cgmes_import:\n  start_values: sv\n")
    @test Sparlectra.load_sparlectra_config(sv_ok; reload = true).cgmes.start_values === :sv
    dc_ok = test_scratch_path(".yaml")
    write(dc_ok, "cgmes_import:\n  start_values: dc\n")
    @test Sparlectra.load_sparlectra_config(dc_ok; reload = true).cgmes.start_values === :dc
    # dc: the DC seed ahead of a solve from stored values, overriding a flat
    # start; refused where the seed cannot run (APSLF solver)
    dc_pf, dc_over = SparlectraAdapters._cgmes_start_values_powerflow(Sparlectra.PowerFlowConfig(start_mode = Sparlectra.StartModeConfig(flatstart = true)), :dc)
    @test (dc_pf.start_mode.flatstart, dc_pf.start_mode.dc_seed_unconditional) == (false, true)
    @test dc_over == ["power_flow.flatstart=true", "power_flow.start_mode.dc_seed_unconditional=false"]
    @test_throws ArgumentError SparlectraAdapters._cgmes_start_values_powerflow(Sparlectra.PowerFlowConfig(solver = :apslf), :dc)
    sv_bad = test_scratch_path(".yaml")
    write(sv_bad, "cgmes_import:\n  start_values: warm\n")
    err = try
      Sparlectra.load_sparlectra_config(sv_bad; reload = true)
      nothing
    catch e
      e
    end
    @test err isa ArgumentError
    @test occursin("cgmes_import.start_values", sprint(showerror, err))

    # cgmes_import.placeholder_guards: default warn_skip, strict accepted,
    # invalid rejected with the key name in the message.
    @test SparlectraAdapters.CGMESImportConfig().placeholder_guards === :warn_skip
    pg_ok = test_scratch_path(".yaml")
    write(pg_ok, "cgmes_import:\n  placeholder_guards: strict\n")
    @test Sparlectra.load_sparlectra_config(pg_ok; reload = true).cgmes.placeholder_guards === :strict
    pg_bad = test_scratch_path(".yaml")
    write(pg_bad, "cgmes_import:\n  placeholder_guards: ignore\n")
    pg_err = try
      Sparlectra.load_sparlectra_config(pg_bad; reload = true)
      nothing
    catch e
      e
    end
    @test pg_err isa ArgumentError
    @test occursin("cgmes_import.placeholder_guards", sprint(showerror, pg_err))

    # the MATPOWER auto profile keys (model block of the YAML file, read into
    # the matpower_import section of this package; cut from the core test in
    # 2.0.0): default off in template, empty configuration and struct, and a
    # negative fit bound refused
    tmpl_cfg = Sparlectra.SparlectraConfig(Sparlectra.load_yaml_dict(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH))
    empty_cfg = Sparlectra.SparlectraConfig(Dict{String,Any}("config_version" => 1))
    for cfg in (tmpl_cfg, empty_cfg, Sparlectra.SparlectraConfig())
      @test cfg.matpower.auto_profile === :off
    end
    fit_bad = test_scratch_path(".yaml")
    write(fit_bad, "model:\n  auto_profile_max_fit_pu: -0.1\n")
    @test_throws ArgumentError Sparlectra.load_sparlectra_config(fit_bad; reload = true)

  end)() end
  return nothing
end

function test_configuration_webui_keys_both_directions()
  return nothing
end

function test_configuration_refresh()
  return nothing
end

# The default configuration of the public Sparlectra 1.4.1, unchanged; the
# core keeps the fixture (test/fixtures of the Sparlectra checkout). Reason:
# the move from 1.x, here with the sections of this package registered.
const CONFIG_1_4_1_FIXTURE = joinpath(pkgdir(Sparlectra), "test", "fixtures", "configuration_1_4_1.yaml")

# A shipped MATPOWER case by its bare name, with an empty case folder (the
# first start of a new user: nothing was downloaded or copied yet): read
# where the package ships it, nothing is written into the folder.
function test_ensure_casefile_shipped_case()
  @testset "ensure_casefile reads a shipped case in place" begin (function ()
    empty_dir = mktempdir()
    shipped = joinpath(SparlectraAdapters.MPOWER_DIR, "sp_case9.m")
    @test isfile(shipped)
    @test SparlectraAdapters.ensure_casefile("sp_case9.m"; outdir = empty_dir) == shipped
    @test isempty(readdir(empty_dir))
    # a copy in the case folder wins (the user's own or an earlier download)
    cp(shipped, joinpath(empty_dir, "sp_case9.m"))
    @test SparlectraAdapters.ensure_casefile("sp_case9.m"; outdir = empty_dir) == abspath(joinpath(empty_dir, "sp_case9.m"))
  end)() end
  return nothing
end

function test_configuration_move_from_1x()
  @testset "Move from 1.x: the configuration of 1.4.1 loads (with SparlectraAdapters)" begin (function ()
    @test isfile(CONFIG_1_4_1_FIXTURE)
    @test Sparlectra._config_section(:cgmes) !== nothing
    reference = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
    cfg = @test_logs min_level = Logging.Warn Sparlectra.load_sparlectra_config(CONFIG_1_4_1_FIXTURE; reload = true)
    # the sections of this package read from the 1.4.1 file as from the 2.0 template
    same(x, y) = all(f -> isequal(getfield(x, f), getfield(y, f)), fieldnames(typeof(x)))
    for name in (:matpower, :cgmes, :powsybl, :matpower_export)
      @test same(getproperty(cfg, name), getproperty(reference, name))
    end
    # 1.4.1 has no cgmes_import.reader: the built-in reader
    @test cfg.cgmes.reader === :default
    # every key of 1.4.1: the template with its commented example blocks filled in
    text = read(CONFIG_1_4_1_FIXTURE, String)
    full = test_scratch_path(".yaml")
    write(full, replace(text, "\n  sigma_by_voltage_level: {}\n" => "\n  sigma_by_voltage_level:\n    110:\n      p_mw: 1.0\n", "\n  controllers: {}\n" => "\n  controllers:\n    tap_T1:\n      type: power_transformer\n      trafo: T1\n      mode: voltage\n      target_bus: B2\n      target_vm_pu: 1.02\n"))
    full_cfg = @test_logs min_level = Logging.Warn Sparlectra.load_sparlectra_config(full; reload = true)
    @test same(full_cfg.cgmes, reference.cgmes)
    @test length(full_cfg.control.controllers) == 1
    # a removed key of an adapter section (powsybl_import.python_exe, 1.x)
    # is ignored without an abort
    removed = test_scratch_path(".yaml")
    write(removed, replace(text, "\npowsybl_import:\n" => "\npowsybl_import:\n  python_exe: python3\n"; count = 1))
    @test same(Sparlectra.load_sparlectra_config(removed; reload = true).powsybl, reference.powsybl)
    # the earlier name of the built-in CGMES reader (ezxml) is accepted
    # without a notice, in a file and as an override
    ezxml = test_scratch_path(".yaml")
    write(ezxml, replace(text, "\ncgmes_import:\n" => "\ncgmes_import:\n  reader: ezxml\n"; count = 1))
    @test (@test_logs min_level = Logging.Warn Sparlectra.load_sparlectra_config(ezxml; reload = true)).cgmes.reader === :default
    @test Sparlectra.load_sparlectra_config(CONFIG_1_4_1_FIXTURE; reload = true, overrides = Dict{String,Any}("cgmes_import" => Dict{String,Any}("reader" => "ezxml"))).cgmes.reader === :default
    # an invalid value of an adapter key falls back to its default under the
    # value fallback of the Web UI, the rest of the file applies
    bad = test_scratch_path(".yaml")
    write(bad, replace(text, "\ncgmes_import:\n" => "\ncgmes_import:\n  reader: no_such_reader\n", "\n  start_values: auto\n" => "\n  start_values: sv\n"))
    @test_throws "cgmes_import.reader" Sparlectra.load_sparlectra_config(bad; reload = true)
    fallback_cfg = @test_logs (:warn, r"cgmes_import\.reader = \"no_such_reader\" is not valid \(allowed values: default\)") with_config_value_fallback(() -> Sparlectra.load_sparlectra_config(bad; reload = true))
    @test fallback_cfg.cgmes.reader === :default
    @test fallback_cfg.cgmes.start_values === :sv
    @test only(config_value_notices(bad)) == "$(abspath(bad)): cgmes_import.reader = \"no_such_reader\" is not valid (allowed values: default); the default \"default\" applies, the rest of the file is used."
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
    test_configuration_move_from_1x,
    test_ensure_casefile_shipped_case,
  )
    run_with_expected_warnings(testfn, CONFIG_EXPECTED_WARNINGS)
  end
  return nothing
end
