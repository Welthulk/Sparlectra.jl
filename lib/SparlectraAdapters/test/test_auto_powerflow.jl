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

# file: lib/SparlectraAdapters/test/test_auto_powerflow.jl
# purpose: automatic power-flow mode: feature extraction on the four case
#          classes, ordered-rule decision engine, step-control exclusion,
#          escalation ladder with cap and skip reasons, Q-limit dimension,
#          hint generator ids, precedence, DC fallback, startup hint

function _autopf_features(f) # synthetic AutoPfFeatures with defaults
  d = Dict{Symbol,Any}(
    :n_bus => 100, :n_branch => 120, :n_ac_islands => 1, :rx_median => 0.3,
    :rx_p90 => 0.6, :share_r_gt_x => 0.1, :n_phase_shifters => 0, :n_pv => 20,
    :pv_share => 0.2, :n_q_zero_range => 0, :n_q_narrow_range => 0,
    :n_gen_with_q_limits => 10, :share_pv_with_limits => 1.0,
    :has_start_profile => false, :start_profile_plausible => false,
    :n_voltage_levels => 2,
  )
  merge!(d, Dict{Symbol,Any}(pairs(f)))
  return Sparlectra.AutoPfFeatures((d[k] for k in fieldnames(Sparlectra.AutoPfFeatures))...)
end

# a produced option set must never activate merit and trust-region together
# (transitive exclusion through autodamp is a validation error)
function _autopf_step_control_ok(options::AbstractDict)
  merit = get(options, "power_flow.merit.enabled", false) === true
  trust = get(options, "power_flow.trust_region.enabled", false) === true
  auto = get(options, "power_flow.autodamp", false) === true
  return !(merit && trust) && (!merit || auto) && !(trust && auto)
end

# The same exclusion rules as _autopf_step_control_ok, but on a PowerFlowConfig
# instead of an option dict: the escalation ladder hands configs around, not
# dicts, so the invariant has to be checkable on both sides.
function _autopf_config_step_control_ok(pf)
  merit = pf.merit.enabled
  trust = pf.trust_region.enabled
  return !(merit && trust) && (!merit || pf.autodamp) && !(trust && pf.autodamp)
end

function run_auto_powerflow_tests()

  @testset "auto profile precedence level" begin (function ()
    base = Sparlectra.SparlectraConfig(Dict{String,Any}())
    pairs = Pair{Symbol,Any}[:ratio => :reciprocal, :shift_unit => :rad]
    # nothing explicitly set: both recommendations apply
    lev = SparlectraAdapters.apply_auto_profile_level(base, pairs)
    @test lev.config.matpower.ratio === :reciprocal
    @test lev.config.matpower.shift_unit === :rad
    @test isempty(lev.skipped)
    # a key set by the user to a NON-DEFAULT value survives; the rest applies
    user = Sparlectra._copy_sparlectra_with_user_keys(Sparlectra.SparlectraConfig(Dict{String,Any}("matpower" => Dict{String,Any}("shift_sign" => -1.0))), Set(["matpower_import.shift_sign"]))
    pairs2 = Pair{Symbol,Any}[:shift_sign => 1.0, :ratio => :reciprocal]
    lev2 = SparlectraAdapters.apply_auto_profile_level(user, pairs2)
    @test lev2.config.matpower.shift_sign == -1.0
    @test lev2.config.matpower.ratio === :reciprocal
    @test length(lev2.skipped) == 1
    @test first(first(lev2.skipped)) === :shift_sign
    # a key merely PRESENT at its default (refresh-written YAML) is no
    # choice: the recommendation still applies
    present = Sparlectra._copy_sparlectra_with_user_keys(base, Set(["matpower_import.ratio"]))
    lev3 = SparlectraAdapters.apply_auto_profile_level(present, pairs)
    @test lev3.config.matpower.ratio === :reciprocal
    @test isempty(lev3.skipped)
    # unknown field: hard error instead of a silent rewrite
    @test_throws ArgumentError SparlectraAdapters.apply_auto_profile_level(base, Pair{Symbol,Any}[:tol => 1.0e-9])
    # resolve_config carries the level; an explicit override wins over it
    mktempdir() do d
      case = joinpath(d, "caseX.m")
      write(case, "% fixture\n")
      r = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, case; auto_profile_overrides = Dict{String,Any}("matpower_import.ratio" => "reciprocal"))
      @test r.config.matpower.ratio === :reciprocal
      @test haskey(r.auto_profile_config, "matpower_import.ratio")
      r2 = Sparlectra.resolve_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH, case, Dict{String,Any}("matpower_import.ratio" => "normal"); auto_profile_overrides = Dict{String,Any}("matpower_import.ratio" => "reciprocal"))
      @test r2.config.matpower.ratio === :normal
      @test !haskey(r2.auto_profile_config, "matpower_import.ratio")
    end
  end)() end
  return nothing
end

function run_auto_powerflow_ladder_tests()


  return true
end
