# Feature Matrix (Quick Overview)

What Sparlectra can do. Details are on the linked pages.

* ✅ available
* ◐ partial, the note says what is missing
* ❌ not available

## Power flow

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| AC power flow (Newton) | ✅ | `runpf!` | [Solver](solver.md) |
| DC power flow | ✅ | `rundcpf!` | [Power flow configuration](powerflow_configuration.md) |
| APSLF solver | ✅ | | [External solvers](external_solvers.md) |
| External solvers | ✅ | `PFModel` | [External solvers](external_solvers.md) |
| Q limits | ✅ | | [Power limits](powerlimits.md) |
| Step control | ✅ | | [Solver](solver.md) |
| Start and rescue | ✅ | | [Start strategies](start_strategies.md) |
| Slack handling | ✅ | | [Slack and sources](slack_vs_source.md) |
| Q(U), P(U) | ✅ | | [Voltage-dependent control](voltage_dependent_control.md) |
| Diagnostics | ✅ | | [Start strategies](start_strategies.md), [Solver](solver.md) |
| Parallel islands | ✅ | | [Parallel execution](parallel_execution.md) |
| Time series (QSTS) | ✅ | `runQsts` | [QSTS](qsts.md) |

## Short circuit (IEC 60909-0)

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Balanced faults | ✅ | `runShortCircuit!` | [Short circuit](short_circuit.md) |
| Source data, safety flags | ✅ | | [Short circuit](short_circuit.md) |
| All-bus sweeps | ✅ | | [Short circuit](short_circuit.md) |
| Web UI | ✅ | | [Web UI](webui.md) |
| Converter-connected units (IEC 60909) | ◐ | current source; set `converter_current_factor` | [Short circuit](short_circuit.md) |
| Unbalanced faults | ❌ | | [Short circuit](short_circuit.md) |

## N-1 contingency analysis

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Branch, generator outages | ✅ | `runContingencies!` | [Contingency](contingency.md) |
| Events, N-2 pairs | ✅ | | [Contingency](contingency.md) |
| Case lists, weights | ✅ | | [Contingency](contingency.md) |
| Failures per case | ✅ | | [Contingency](contingency.md) |
| Parallel execution | ✅ | | [Parallel execution](parallel_execution.md#parallel_execution_processes) |
| Injection batches | ✅ | `runInjectionBatch` | [Injection batch](injection_batch.md#contingency_injection_batch) |
| Remedial actions after an outage | ✅ | `runRemedialActions`, `actions` in the case file, **Scenarios** in the Web UI | [Remedial actions](contingency.md#contingency_remedial) |
| Search for the best remedial action | ❌ | open, planned in [issue 630](https://github.com/Welthulk/Sparlectra.jl/issues/630) | [Remedial actions](contingency.md#contingency_remedial) |
| Results, report | ✅ | | [Contingency](contingency.md) |
| Web UI | ✅ | | [Web UI](webui.md) |

## State estimation (WLS)

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| WLS estimator | ✅ | `runse!` | [State estimation](state_estimation.md) |
| SCADA and PMU | ✅ | | [Measurements](state_estimation_measurements.md) |
| Measurement table | ✅ | | [Measurement table](state_estimation_measurement_table.md) |
| Sigmas, synthetic sets | ✅ | | [State estimation](state_estimation.md) |
| Tap, shunt estimation | ✅ | | [State estimation](state_estimation.md) |
| Zero injections | ✅ | | [Zero injections](state_estimation.md#se_zero_injection) |
| Observability | ✅ | | [Observability](observability.md) |
| Meter placement | ◐ | flows not optimal | [Observability gaps](observability.md#se_observability_gaps) |
| Bad data | ✅ | | [Bad data](state_estimation.md#se-bad-data) |
| Topology validation | ✅ | | [State estimation](state_estimation.md) |
| Multi-area | ✅ | experimental | [Multi-area](state_estimation_extensions.md#se_multi_area) |
| Links, FACTS in SE | ✅ | | [SE extensions](state_estimation_extensions.md) |

## Controllers and FACTS (power flow)

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Tap regulation | ✅ | | [Control framework](control_framework.md) |
| Remote voltage control | ✅ | | [Remote voltage control](remote_voltage_control.md) |
| STATCOM, SVC, banks | ✅ | | [FACTS devices](facts.md) |
| TCSC, SSSC | ✅ | | [Series compensation](series_compensation.md) |
| UPFC | ✅ | | [FACTS devices](facts.md) |
| HVDC back-to-back | ✅ | | [HVDC back-to-back](hvdc_back_to_back.md) |
| YAML controllers | ✅ | | [Control framework](control_framework.md) |

### Transformer support

2- and 3-winding alike.

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| OLTC, PST | ✅ | | [Control framework](control_framework.md) |
| Combined regulation | ✅ | | [Control framework](control_framework.md) |
| Phase tap models | ✅ | | [Branch model](branchmodel.md) |
| Master/slave | ✅ | | [Control framework](control_framework.md) |
| Tap-dependent impedance | ✅ | | [Branch model](branchmodel.md) |

## Network model

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Network model | ✅ | `Net` | [Component types](component_types.md) |
| Physical units, 50/60 Hz | ✅ | | [Component types](component_types.md) |
| Branch model | ✅ | | [Branch model](branchmodel.md) |
| Long lines and cables with distributed parameters | ✅ | `line_model` in the case file, `set_line_model!`, `long_line_voltage` | [Long lines and cables](branchmodel.md#long_lines) |
| Bus links | ✅ | `addLink!` | [Links](links.md) |
| Switching | ✅ | `setSwitchStatus!`, `cgmes_import.switch_positions`, `model.switch_positions`, a click on the Web UI line diagram | [Retained switches](cgmes_import.md#cgmes_retained_switches) |
| Tap changers set by hand | ✅ | `model.tap_positions`, `tap_changer_positions`, the box of a transformer on the Web UI line diagram | [Tap positions](configuration.md#tap_positions) |
| Branch impedances and ratings set by hand | ✅ | `model.branch_parameters`, `branch_parameters`, the box of a branch on the Web UI line diagram | [Branch parameters](configuration.md#branch_parameters) |
| Loads, infeeds, voltage setpoints and Q limits set by hand | ✅ | `model.unit_setpoints`, `unit_setpoints`, the box of a unit on the Web UI line diagram | [Loads and infeeds](configuration.md#unit_setpoints) |
| Bus shunt models | ✅ | | [Branch model](branchmodel.md) |
| Dynamic unit data | ✅ | | [Dynamic data](dynamic_data.md#dynamic_data) |
| Synthetic grids | ✅ | | [Synthetic grids](synthetic_grids.md) |

## Data exchange

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| CGMES import | ✅ | `importCGMES` | [CGMES import](cgmes_import.md) |
| Node-breaker | ✅ | | [CGMES import](cgmes_import.md) |
| Import analysis | ✅ | `analyzeCGMES` | [CGMES import](cgmes_import.md) |
| Deliveries converted from UCTE | ✅ | detected, UCTE rules for nominal voltage and island references | [CGMES import](cgmes_import.md#cgmes_ucte_origin) |
| CGMES export | ✅ | | [CGMES export](cgmes_export.md) |
| State of an imported net (SSH, SV, TP, DL) | ✅ | `writeCGMESStateProfiles` | [CGMES export](cgmes_export.md#cgmes_state_export) |
| SCF format | ✅ | | [SCF](scf.md) |
| Diagram layout | ✅ | DL, `sparlectra.layout`, `register_layout_renderer!` | [Diagram layout](cgmes_import.md#cgmes_layout) |
| PowSyBl import | ✅ | IIDM 1.0 to 1.19, table bundle | [PowSyBl import](powsybl_import.md) |
| MATPOWER | ✅ | | [MATPOWER](matpower.md) |
| DTF import | ✅ | | [DTF format](dtf_format.md) |
| UCTE import | ✅ | `createNetFromUCTEFile` | [UCTE format](ucte_format.md) |

## Workflow and tooling

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Workflow | ✅ | `run_sparlectra` | [Configuration](configuration.md) |
| Configuration | ✅ | | [Configuration](configuration.md) |
| Parallel runtime | ✅ | | [Parallel execution](parallel_execution.md) |
| Reports | ✅ | | [Network reports](netreports.md) |
| Run API | ✅ | | [Programmatic API](programmatic_api.md) |
| Service | ✅ | | [Service](powerflow_service.md) |
| Web UI | ✅ | | [Web UI](webui.md) |
| Workshops in Jupyter | ✅ | page **Workshops** in the Web UI | [Workshops page](webui_reference.md#webui_workshops) |
