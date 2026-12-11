# Copyright 2023–2026 Udo Schmitz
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

# Date: 2026-07-26
# file: examples/run_others_suite.jl
# purpose: suite runner that executes the remaining example programs (transformer/tap demos, exports, network analysis, diagnostics) in fresh subprocesses and reports a summary

include(joinpath(@__DIR__, "others", "example_suite_runner.jl"))

# Not registered here: the DTF validation examples
# (dtf_validation_report.jl, for002_matpower_metadata_validation.jl) are
# covered by examples/run_val_dtf_suite.jl; library files
# (internal/*) are not
# standalone programs.
const SUITE_SPECS = ExampleSpec[
  ExampleSpec(name = "3wt_phase_taps", file = "others/exp_3wt_phase_taps.jl", purpose = "3WT in three tap configurations (OLTC, PST/Schraegregler, combined) solved with runpf!"),
  ExampleSpec(name = "transformer_tap_changer_model", file = "others/exp_transformer_tap_changer_model.jl", purpose = "compares :ideal vs :impedance_correction tap_changer_model on an off-nominal-tap transformer"),
  ExampleSpec(name = "transformer_loss_extension", file = "others/exp_transformer_loss_extension.jl", purpose = "MATPOWER transformer-loss extension export/reimport round trip"),
  ExampleSpec(name = "tap_control_demo_grid", file = "others/tap_control_demo_grid.jl", purpose = "three-controller demo (OLTC + PST + Schraegregler) via run_sparlectra(net=...)"),
  ExampleSpec(name = "tap_control_schraeg_two_controllers", file = "others/tap_control_schraeg_two_controllers.jl", purpose = "split Schraegregelung: independent voltage (ratio tap) and active-power (phase tap) controllers on one transformer"),
  ExampleSpec(name = "pst_reactance_coupling", file = "others/exp_pst_reactance_coupling.jl", purpose = "PST outer-loop control with tap-dependent series reactance X(alpha) vs. a static-reactance run"),
  ExampleSpec(name = "machine_remote_voltage_control", file = "others/machine_remote_voltage_control.jl", purpose = "remote voltage control via machine reactive power (MachineVoltageControl + run_control!), incl. the honest at_limit outcome"),
  ExampleSpec(name = "svc_shunt_voltage_control", file = "others/exp_svc_shunt_voltage_control.jl", purpose = "SVC-style variable-shunt voltage control (in-range regulation, honest at_limit clamping) plus the generic controllable-element view"),
  ExampleSpec(name = "tcsc_series_reactance_control", file = "others/exp_tcsc_series_reactance_control.jl", purpose = "TCSC series-reactance control steering a loop-network flow split onto a branch target (issue #297), incl. honest at_limit and the controllable-element view"),
  ExampleSpec(name = "facts_limit_modes", file = "others/exp_facts_limit_modes.jl", purpose = "FACTS limit characteristics side by side (issue #297 Drafts A/E/F): constant-Q box vs STATCOM (V*S_max) vs SVC (V^2*B) on one sagging corridor, plus SSSC injected-voltage window vs TCSC fixed window"),
  ExampleSpec(name = "facts_base_impedance", file = "others/exp_facts_base_impedance.jl", purpose = "equipment impedance vs FACTS operating point (issue #329): after a full-UPFC control run, short circuit and MATPOWER export read the physical base impedance and match the equipment net; restoreBaseImpedances!/clearUpfcFullControllers!"),
  ExampleSpec(name = "hvdc_b2b_pairing", file = "others/exp_hvdc_b2b_pairing.jl", purpose = "back-to-back HVDC pairing controller: Stage-0 snapshot vs steerable transfer on a two-island net (issue #297 Draft B)"),
  ExampleSpec(name = "hvdc_meshed_ac_tie", file = "others/exp_hvdc_meshed_ac_tie.jl", purpose = "HVDC pair in parallel to an AC tie: one reference per synchronous island, setpoint pair as parallel PQ path, island_feed rejected"),
  ExampleSpec(name = "open_terminal_line", file = "others/exp_open_terminal_line.jl", purpose = "one-sided open line (r0.9.10): full charging draw at the closed bus, r loss of the charging current, Ferranti rise at the open end"),
  ExampleSpec(name = "auto_slack_selection", file = "others/exp_auto_slack_selection.jl", purpose = "automatic slack selection (power_flow.auto_slack / ensureSlack!) on a case whose data registers no voltage reference"),
  ExampleSpec(name = "matpower_gencost", file = "others/exp_matpower_gencost.jl", purpose = "MATPOWER generator costs on the shipped sp_case9: kept per generator, written back unchanged (also through SCF), a unit without costs named instead of shifting the rows"),
  ExampleSpec(name = "island_reference_priority", file = "others/exp_island_reference_priority.jl", purpose = "reference priority on the shipped two-island case: the reference each AC island takes and why, with and without stated priorities, in the power flow and in N-1"),
  ExampleSpec(name = "contingency_events", file = "others/exp_contingency_events.jl", purpose = "correlated contingency events (double circuits, busbar sections, stations, couplers, name groups) and N-2 pairs on the shipped SCF cases sp_case14 and sp_case60"),
  ExampleSpec(name = "case_scenarios", file = "others/exp_case_scenarios.jl", purpose = "the scenarios block of a case file run alone, as the Web UI Scenarios button does: hand-written events, a load increase and generated busbar sections on a copy of sp_case60"),
  ExampleSpec(name = "injection_batch", file = "others/exp_injection_batch.jl", purpose = "many load scenarios of one network (32 random, a 96-step ramp) on CPU threads with Q limits off and the share of Q-limit violations; on the GPU too when CUDA and CUDSS are loaded"),
  ExampleSpec(name = "scf_series", file = "others/exp_scf_series.jl", purpose = "the shipped SCF time series sp_case14_day.qsts.zip: one step solved by hand with apply! and runpf!, then all 96 steps with the snapshot run (runQsts), the result files and a few steps with the example controls (tap control range, bank at priority 1)"),
  ExampleSpec(name = "powsybl_iidm_import", file = "others/exp_powsybl_iidm_import.jl", purpose = "PowSyBl IIDM file read in Julia without Python: shipped ieee14.xiidm and micro_grid_be.xiidm imported, solved and compared with the OpenLoadFlow reference"),
  ExampleSpec(name = "jacobian_block", file = "others/exp_jacobian_block.jl", purpose = "2x2 block of the rectangular Jacobian between two buses: layout, finite-difference check, zero block of unconnected buses, network diagram with the position of every bus in the Jacobian"),
  ExampleSpec(name = "tap_influence_zone", file = "others/exp_tap_influence_zone.jl", purpose = "one transformer tap moved by a few steps, power flow before and after, the buses whose voltage changes beyond a threshold"),
  ExampleSpec(name = "tap_sensitivity", file = "others/exp_tap_sensitivity.jl", purpose = "sensitivity of every bus voltage to a transformer tap from the Jacobian at the solution, checked against a second power flow; reach by rings and voltage levels"),
  ExampleSpec(name = "ac_rescue_dc_fallback", file = "others/exp_ac_rescue_dc_fallback.jl", purpose = "non-convergence handling: power_flow.rescue strategy ladder plus power_flow.dc.fallback standalone-DC result"),
  ExampleSpec(name = "cgmes_import_analysis", file = "others/exp_cgmes_import_analysis.jl", purpose = "analyzeCGMES report naming the missing declared dependency of an incomplete CGMES delivery"),
  ExampleSpec(name = "cgmes_infer_base_voltages", file = "others/exp_cgmes_infer_base_voltages.jl", purpose = "cgmes_import.infer_base_voltages: reconstruct missing nominal voltages from the SV state and solve"),
  ExampleSpec(name = "cgmes_energy_source", file = "others/exp_cgmes_energy_source.jl", purpose = "cgmes_import.map_energy_source: EnergySource generation left out (default) and mapped as PQ injection, with the slack power of both runs; the same park as CGMES 3.0 PowerElectronicsConnection with cgmes_import.map_power_electronics, exported to CGMES 2.4.15 as EquivalentInjection and imported again"),
  ExampleSpec(name = "cgmes_shunt_control", file = "others/exp_cgmes_shunt_control.jl", purpose = "cgmes_import.shunt_control: SmallGrid banks with a voltage RegulatingControl as switched-bank regulators; a raised target switches blocks"),
  ExampleSpec(name = "dynamic_data", file = "others/exp_dynamic_data.jl", purpose = "DynamicData on sp_case14 generators: unit type, validation error, SCF round trip (format 1.3)"),
  ExampleSpec(name = "cgmes_topology_processor", file = "others/exp_cgmes_topology_processor.jl", purpose = "node-breaker import without a TP profile (#314): derived bus partition vs. the shipped TP on MiniGrid"),
  ExampleSpec(name = "export_solution", file = "others/export_solution.jl", args = ["sp_case9.m"], purpose = "exports a solver-agnostic PFModel/PFSolution for the shipped sp_case9"),
  ExampleSpec(name = "network_analyzer", file = "others/network_analyzer.jl", purpose = "topology analysis of a small network before and after removing a branch"),
  ExampleSpec(name = "using_links", file = "others/using_links.jl", purpose = "busbar coupler modeled as a bus link, demonstrating open/close link behavior"),
  ExampleSpec(name = "diagnose_self_check", file = "others/exp_diagnose_self_check.jl", project = "app", purpose = "run_fixed_reference_self_check and the narrative diagnose.log report"),
  ExampleSpec(name = "cgmes_export_demo", file = joinpath("cgmes", "cgmes_export_demo.jl"), optional = true, purpose = "CGMES 2.4.15 export (writeCGMESFiles) on a small net"),
  ExampleSpec(name = "cgmes_export_physical", file = joinpath("cgmes", "cgmes_export_physical.jl"), purpose = "CGMES export of a net built from line data in ohm/km and nF/km, with the re-import"),
  ExampleSpec(name = "cgmes_state_export", file = joinpath("cgmes", "cgmes_state_export.jl"), purpose = "state of an imported CGMES delivery as SSH, SV and DL against the delivered EQ (writeCGMESStateProfiles), with the re-import"),
]

const SUITE_NOTES = [
  "DTF validation examples are covered by `examples/run_val_dtf_suite.jl` and are not part of this suite.",
  "Short-circuit examples are covered by `examples/run_short_circuit_suite.jl` and are not part of this suite.",
]

# SPARLECTRA_EXAMPLE_SUITE_NO_MAIN=1 is a test-only escape hatch: it lets the
# test suite include this file to inspect the registry without running it.
if get(ENV, "SPARLECTRA_EXAMPLE_SUITE_NO_MAIN", "0") != "1"
  run_example(run_example_suite, "others_suite", "Others example suite (transformer, export, analysis)", SUITE_SPECS; notes = SUITE_NOTES)
end
nothing
