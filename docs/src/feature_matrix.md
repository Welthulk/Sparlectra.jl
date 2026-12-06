# Feature Matrix (Quick Overview)

What Sparlectra can do, by analysis domain. Details are on the linked pages.

* ✅ available
* ◐ partial, the note says what is missing
* ❌ not available

## Power flow

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Newton-Raphson solver, rectangular | ✅ | `runpf!` | [Solver](solver.md) |
| DC power flow | ✅ | `rundcpf!` | [Power flow configuration](powerflow_configuration.md) |
| APSLF power-series solver, double-double precision | ✅ | `runpf_external!` | [External solvers](external_solvers.md) |
| External solver interface | ✅ | `PFModel`, `PFSolution` | [External solvers](external_solvers.md) |
| PV/PQ reactive limits | ✅ | | [Power limits](powerlimits.md) |
| Step control: damping, line search, trust region | ✅ | | [Solver](solver.md) |
| Start strategies, rescue ladder, DC fallback | ✅ | | [Start strategies](start_strategies.md) |
| Slack: distributed, automatic, reference priority, external grid | ✅ | `ensureSlack!`, `addExternalGrid!` | [Slack and sources](slack_vs_source.md) |
| Voltage-dependent injections Q(U), P(U) | ✅ | | [Voltage-dependent control](voltage_dependent_control.md) |
| Diagnostics: wrong branch, condition, self-check | ✅ | `condestJacobian` | [Start strategies](start_strategies.md), [Solver](solver.md) |
| Parallel islands, GC pause | ✅ | `with_gc_paused` | [Parallel execution](parallel_execution.md) |
| Quasi-static time series | ✅ | `runQsts` | [QSTS](qsts.md) |

## Short circuit (IEC 60909-0)

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Balanced faults: `Ik''`, `Sk''`, `i_p`, max and min case | ✅ | `runShortCircuit!` | [Short circuit](short_circuit.md) |
| Source data from CGMES, PowSyBl, external grids; safety flags | ✅ | | [Short circuit](short_circuit.md) |
| All-bus sweeps on threads, sparse inverse | ✅ | | [Short circuit](short_circuit.md) |
| Web UI | ✅ | | [Web UI](webui.md) |
| Converter-connected units | ◐ | CGMES 3.0 deliveries carry no `maxIFault` | [Short circuit](short_circuit.md) |
| Unbalanced faults, `K_T`/`K_G` corrections | ❌ | no negative or zero sequence | [Short circuit](short_circuit.md) |

## N-1 contingency analysis

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Branch and generator outages | ✅ | `runContingencies!` | [Contingency](contingency.md) |
| Correlated events, N-2 pairs | ✅ | `generateCorrelatedEvents`, `generateBranchPairs` | [Contingency](contingency.md) |
| Case lists, filters, FOR001 import, weights | ✅ | `generateN1Branches` | [Contingency](contingency.md) |
| Failures and islanding reported per case | ✅ | | [Contingency](contingency.md) |
| Parallel execution: threads, worker processes | ✅ | | [Parallel execution](@ref parallel_execution_processes) |
| Injection batches on CPU or GPU | ✅ | `runInjectionBatch` | [Injection batch](@ref contingency_injection_batch) |
| Results, ranking, report, CSV | ✅ | `buildContingencyReport` | [Contingency](contingency.md) |
| Web UI | ✅ | | [Web UI](webui.md) |

## State estimation (WLS)

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Nonlinear WLS estimator | ✅ | `runse!` | [State estimation](state_estimation.md) |
| SCADA, current and PMU measurements | ✅ | `addPmuPhasorMeasurement!` | [Measurements](state_estimation_measurements.md) |
| Measurement table, measurements in SCF | ✅ | `readMeasurementTable!` | [Measurement table](state_estimation_measurement_table.md) |
| Sigmas by voltage level, synthetic sets, last valid value | ✅ | `generateMeasurementsFromPF` | [State estimation](state_estimation.md) |
| Tap and shunt estimation | ✅ | `setTapEstimation!`, `setShuntEstimation!` | [State estimation](state_estimation.md) |
| Zero injections, weighted or as constraint | ✅ | | [Zero injections](@ref se_zero_injection) |
| Observability, observable islands, restoration | ✅ | `identify_observable_islands` | [Observability](observability.md) |
| Measurement placement | ◐ | flow meters greedy, not optimal | [Observability gaps](@ref se_observability_gaps) |
| Bad data, critical measurements, robust modes | ✅ | `runse_diagnostics` | [Bad data](@ref se-bad-data) |
| Topology validation | ✅ | `validate_topology` | [State estimation](state_estimation.md) |
| Multi-area estimation (experimental) | ✅ | `runse_multi_area!` | [Multi-area](@ref se_multi_area) |
| Bus links, switches and FACTS in the estimate | ✅ | `calcLinkFlowsSE!`, `se_view` | [SE extensions](state_estimation_extensions.md) |

## Controllers and FACTS

All controllers run in the outer loop of the power flow.

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Transformer regulation, see the table below | ✅ | `addTapController!` | [Control framework](control_framework.md) |
| Remote voltage control by machines | ✅ | `MachineVoltageControl` | [Remote voltage control](remote_voltage_control.md) |
| STATCOM, SVC, switched shunt banks | ✅ | `addShuntVoltageControl!` | [FACTS devices](facts.md) |
| TCSC, SSSC | ✅ | `SeriesReactanceControl` | [Series compensation](series_compensation.md) |
| UPFC | ✅ | `addUpfcControl!` | [FACTS devices](facts.md) |
| HVDC back-to-back | ✅ | `HvdcPairControl` | [HVDC back-to-back](hvdc_back_to_back.md) |
| Equipment impedance kept beside the FACTS point | ✅ | `restoreBaseImpedances!` | [FACTS devices](facts.md) |
| YAML definitions, priorities, tap ranges | ✅ | | [Control framework](control_framework.md) |

### Transformer support

2- and 3-winding transformers alike; a 3-winding transformer is a star
equivalent.

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Fixed tap, OLTC, PST | ✅ | | [Control framework](control_framework.md) |
| Combined and split regulation (Schrägregler) | ✅ | | [Control framework](control_framework.md) |
| Phase tap models: symmetrical, asymmetrical, tabular | ✅ | `PhaseTapChangerModel` | [Branch model](branchmodel.md) |
| Master/slave voltage control of parallel units | ✅ | | [Control framework](control_framework.md) |
| Tap-dependent impedance | ✅ | `calcTapCorrectedRX` | [Branch model](branchmodel.md) |

## Network model

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Shared network model for all domains | ✅ | `Net` | [Component types](component_types.md) |
| Lines in physical units, 50/60 Hz | ✅ | `addACLinePerKm!` | [Component types](component_types.md) |
| Asymmetric branch shunt, per-terminal status | ✅ | | [Branch model](branchmodel.md) |
| Bus links (couplers, sectionalizers) | ✅ | `addLink!` | [Links](links.md) |
| Retained switches for online switching | ✅ | `setSwitchStatus!` | [Retained switches](@ref cgmes_retained_switches) |
| Bus shunt as admittance or injection | ✅ | | [Branch model](branchmodel.md) |
| Dynamic unit data | ✅ | `DynamicData` | [Dynamic data](@ref dynamic_data) |
| Synthetic tiled-grid generator | ✅ | `build_synthetic_tiled_grid_net` | [Synthetic grids](synthetic_grids.md) |

## Data exchange

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| CGMES 2.4.15 and 3.0 import | ✅ | `importCGMES` | [CGMES import](cgmes_import.md) |
| Node-breaker topology processor | ✅ | | [CGMES import](cgmes_import.md) |
| CGMES import options: sources, converters, banks | ✅ | | [CGMES import](cgmes_import.md) |
| CGMES import analysis | ✅ | `analyzeCGMES` | [CGMES import](cgmes_import.md) |
| CGMES export | ✅ | `writeCGMESFiles` | [CGMES export](cgmes_export.md) |
| SCF case format | ✅ | | [SCF](scf.md) |
| PowSyBl IIDM import | ✅ | `read_iidm_tables` | [PowSyBl import](powsybl_import.md) |
| MATPOWER import and export | ✅ | `writeMatpowerCasefile` | [MATPOWER](matpower.md) |
| DTF import | ✅ | | [DTF format](dtf_format.md) |

## Workflow and tooling

| Feature | Status | Note | Docs |
|---|:---:|---|---|
| Configuration-driven workflow | ✅ | `run_sparlectra` | [Configuration](configuration.md) |
| Typed configuration | ✅ | `SparlectraConfig` | [Configuration](configuration.md) |
| Parallel runtime switches | ✅ | | [Parallel execution](parallel_execution.md) |
| Machine-readable report | ✅ | `ACPFlowReport` | [Network reports](netreports.md) |
| Programmatic run API | ✅ | `run_sparlectra_api` | [Programmatic API](programmatic_api.md) |
| Local power flow service | ✅ | `start_powerflow_run` | [Service](powerflow_service.md) |
| Local browser Web UI, remote mode | ✅ | | [Web UI](webui.md) |
