# CGMES Import

Symbols and units follow the [Notation](notation.md) page.

Sparlectra reads ENTSO-E **CGMES 2.4.15** deliveries (Common Grid Model
Exchange Standard) and builds a bus-branch `Net` that solves with `runpf!`.
The importer reports everything it skips and validates against the
delivery's own solved state.

## Quick start

```julia
using Sparlectra

# 1. Diagnose first: works on incomplete or broken deliveries
summary = summarizeCGMES(path = ["grid_EQ_SSH_TP_SV.zip", "boundary.zip"])
show(stdout, MIME"text/plain"(), summary)

# 2. Import (Net only)
net = createNetFromCGMES(path = ["grid.zip", "boundary.zip"])

# 3. Import with full result: Net, store, topology, short-circuit data, notices
result = importCGMES(path = ["grid.zip", "boundary.zip"])
runpf!(result.net, 30, 1e-8, 0)

# 4. Validate against the delivery's own SV profile
cmp = compareWithSV(result)
@show cmp.max_dvm cmp.max_dva
```

`path` accepts a folder, a single ZIP, or a vector of either; nested ZIPs
are opened in memory. `importCGMES` also takes a store already loaded with
`loadCGMES` and leaves it unchanged. Profiles are classified from the
`md:Model` header. `result.element_by_mrid` maps the mRID of every imported
object to the element it became (kind and index).

## What is imported

| CGMES source | Result |
|---|---|
| `TopologicalNode` (TP) | buses, nominal voltage from `BaseVoltage`; without a TP profile the buses are derived from `ConnectivityNode`s and switch states ([topology processor](@ref topology_processor)) |
| `ACLineSegment`, `SeriesCompensator` | π-model branches; lines spanning two nominal voltages become ratio branches (boundary lines) |
| `EquivalentBranch` | branches without charging: on one voltage level a π branch with `r`, `x` on that base, across two levels a branch with per-unit ratio 1 and the impedance on the base of terminal 1; one with both terminals on one topological node builds nothing and gets a notice; one with an impedance below `cgmes_import.equivalent_branch_min_z_pu` joins its two buses as a bus link, with a notice; `r21`/`x21` other than `r`/`x` give a phase-stamped transformer branch (see [Asymmetric EquivalentBranch](@ref cgmes_eb_phase_stamp)); one notice counts mapped, skipped and stamped objects |
| `PowerTransformer` (2 and 3 windings) | π-model transformers; 3-winding as star equivalent with an AUX bus. A tap changer acts at the terminal of its own end, the series impedance lies on the inner side: a 3-winding leg with a tap changer runs from its bus to the star point, a 2-winding transformer with tap changers only on end 2 runs from end 2 to end 1 |
| `RatioTapChanger`, phase tap changers | fixed tap positions, or outer-loop controllers with `tap_control = true`; a `RatioTapChanger` with a `RatioTapChangerTable` takes the ratio of the table point at the tap position, and its controller steps from table point to table point; without a table the linear step formula applies; `PhaseTapChangerTabular` resolves its `PhaseTapChangerTable` row (ratio and angle) at the tap position. A `PhaseTapChangerLinear`, `PhaseTapChangerSymmetrical` or `PhaseTapChangerAsymmetrical` with `xMin` and `xMax` scales the series reactance along the curve $x(\alpha) = x_{min} + (x_{max} - x_{min}) (\sin(\alpha/2) / \sin(\alpha_{max}/2))^2$, relative to `xMin`, so the neutral step keeps the reactance of the transformer end; a pair with `xMax/xMin` outside 0.5 to 2 is taken for a placeholder and ignored with a warning (FullGrid carries 0.99/9.99). The `r`, `x`, `g`, `b` of a `RatioTapChangerTable` or `PhaseTapChangerTable` row are deviations in percent: the row of the step scales the series impedance and the magnetizing admittance (of a 3-winding leg, that leg's). With `tap_control = true` the import starts at the SSH step, and a controller that moves the tap sets the impedance of the step it reaches. The ENTSO-E `ExplicitLoadFlowCalculation` conformity set gives its phase tap table an `x` of 13.4036 at every step, the neutral step included; its SV does not apply that deviation, so the import differs from it by about 1.2 MW on the transformer. An end-2 (to-side) tap angle enters negated (`θ_eff = θ1 − θ2`), matching RealGrid's SV state; the ENTSO-E PSEI `PTE2` conformity sets expect the unflipped angle and deviate by about 0.3°. The import stores every tap changer it applies, with its kind, side, step size, direction, band, table and impedance data, as the tap changer set of the state estimation ([Transformer tap estimation](@ref se-tap-estimation)) |
| retained `Switch`/`Breaker`/… | zero-impedance bus links |
| `LinearShuntCompensator`, `NonlinearShuntCompensator` | shunts; the nonlinear characteristic sums its per-section points up to the active `sections` count (each point read as one switched group); with `shunt_control = true` a linear bank with a voltage `RegulatingControl` gets a bank regulator ([Bank regulators](@ref cgmes_shunt_control)) |
| `EnergyConsumer`, `ConformLoad`, `NonConformLoad`, `StationSupply` | loads (SSH values) |
| `SynchronousMachine`, `ExternalNetworkInjection`, `EquivalentInjection` | injections, PV where a local voltage control is active; a `SynchronousMachine` or `ExternalNetworkInjection` with SSH `controlEnabled = false` does not regulate and is a PQ injection at its SSH `p`/`q` (absent counts as `true`), it stays a slack candidate by `referencePriority` or SV angle reference and as slack holds its bus at the start voltage (the SV value where present); an `EquivalentInjection` has no `controlEnabled` and regulates only with EQ `regulationCapability = true`, SSH `regulationStatus = true` and a positive `regulationTarget` (absent counts as `false`, one notice counts the capable units without a status); a machine whose voltage `RegulatingControl` points at a *different* bus is held PV at its own bus by default, or becomes an outer-loop remote voltage controller with `machine_control = true`; Q limits from the `ReactiveCapabilityCurve` (evaluated at the scheduled P) where one exists, else the scalar `minQ`/`maxQ` hull; the `minP`/`maxP` of an `ExternalNetworkInjection` or `EquivalentInjection` are read as delivered, in generator sign (a pair 0/0 or with `maxP` below `minP` gives none); a P limit of 9999 MW and above in magnitude (also `GeneratingUnit.minOperatingP`/`maxOperatingP` and the `minP`/`maxP` of a `PowerElectronicsUnit`) is a placeholder and arrives as no limit, so it ranks no unit in the slack choice and weights none in the distributed slack (one notice counts these units per class; Q limits keep their delivered values); a positive `GeneratingUnit.normalPF` arrives as `ProSumer.participationFactor` for the [distributed slack](powerflow_configuration.md) (`p_mode: imported`), zero/absent maps to unknown |
| `StaticVarCompensator` | P = 0 reactive injection, Q limits from the Ω ratings; PQ at its SSH `q` with `controlEnabled = false` |
| `AsynchronousMachine` | fixed PQ operating point from the SSH `RotatingMachine.p`/`q` (load convention: a motor consumes with `p > 0`); no voltage regulation, no slack candidacy |
| `EnergySource` | only with `map_energy_source = true`: fixed PQ injection from the SSH `activePower`/`reactivePower`; no voltage regulation, a slack only in an island without other reference ([EnergySource](@ref cgmes_energy_source)) |
| `PowerElectronicsConnection` (CGMES 3.0) | only with `map_power_electronics = true`: injection from the SSH `p`/`q`; PV with an enabled voltage `RegulatingControl`, else fixed PQ; a slack only in an island without other reference ([PowerElectronicsConnection](@ref cgmes_power_electronics)) |
| `SvVoltage`, `SvPowerFlow`, `SvTapStep` | start values and validation reference; the tap step comes from `SvTapStep`, else from the SSH `step`, and a changer with neither sits at its middle position (`neutralStep`, the band middle without one), named in a notice |
| DL profile (`Diagram`, `DiagramObject`, `DiagramObjectPoint`) | the single-line diagrams on `net.layout`, always read when present ([Diagram layout](@ref cgmes_layout)) |
| DY profile (`SynchronousMachineDynamics` models, `GovSteam0`, `GovSteam1`, `GovHydro1`, `GovHydro2`) | only with `read_dynamics = true`: [`DynamicData`](@ref) of the machines, read by no calculation ([Dynamic data](@ref cgmes_dynamics)) |

Lines, transformers, loads, machines and shunts keep their
`IdentifiedObject.name` in the network, so reports and a CGMES re-export show
the delivery names; an object without a name gets the generated one
(`ACL_110.0`, `Gen_110`). Branch names stay generated (`B_ACL_110_1_2`): they
key the result tables and the measurement addresses, and delivery names need
not be unique.

Everything else is counted in the coverage report; `summarizeCGMES` shows
the full class histogram. Short-circuit source data is harvested on every
import (read, not evaluated); `shortCircuitCoverage` reports its
per-attribute completeness, shown in `cgmes_import_report.md`
([Short-Circuit Compendium](short_circuit.md)). The record of a
`SynchronousMachine` on a `WindGeneratingUnit` or `SolarGeneratingUnit`
names that class (`converter_unit`) and carries
`GeneratingUnit.maxOperatingP`: the short circuit takes such a machine as a
converter current source, `short_circuit.converter_current_factor` times
the rated current from `ratedS`, else from `maxOperatingP`. A class with terminals
or with SSH active power of which no object reached the network (for
example `EnergySource` with `map_energy_source` off, or
`PowerElectronicsConnection` with `map_power_electronics` off) gets one
`class not mapped:` row in the import messages and in `cgmes_import_report.md`, with its
object count and its SSH P sum; a class without SSH active power has no P
sum. One header line above the rows states the sign convention: load sign,
positive means flow out of the node.

Not counted as missing are the objects the topology consumes:
`BusbarSection`, `Junction`, and every switch (`Switch`, `Breaker`,
`Disconnector`, `LoadBreakSwitch`, `Jumper`, `ProtectedSwitch`, `Fuse`,
`GroundDisconnector`, `Cut`, `DisconnectingCircuitBreaker`) that is open,
disconnected or inside one TopologicalNode. A closed switch between two
nodes is a bus link for the first six classes; for the others the coupling
is missing and the class gets a row. Out-of-service or disconnected objects
of a class the importer maps are skipped on purpose and do not count.

## Conventions

| Convention | Sparlectra behaviour |
|---|---|
| Sign convention | CGMES uses the load convention (a machine with `p < 0` injects). Machine, external-injection, equivalent-injection, energy-source and power-electronics-connection values are inverted; a load with negative `p` passes through unchanged. |
| `Terminal.connected`, both ends open | Branch out of service. |
| `Terminal.connected`, exactly one end open | No longitudinal current; the charging arm of the closed terminal stays as a shunt at the closed bus. |
| `Terminal.connected`, both ends closed | Normal branch. |
| `Terminal.connected` of a three-winding end | An open end leaves its leg open at the side bus while another end of the unit is connected; the magnetizing admittance of that end stays at the star point. With every end open or the unit out of service all three legs are out of service. |
| `PowerTransformerEnd.g`, `.b` | The magnetizing admittance of both ends of a two-winding transformer is summed and put half on each terminal of the branch, the from half behind the tap, as in the SV of the ENTSO-E test configurations (since 0.41.0). A three-winding end puts its admittance at the star point, the leg's arm at its bus is zero (since 0.42.0). The export writes equal arms back per end; a branch with unequal arms (from PowSyBl) writes the smaller arm on both ends and the rest as a `LinearShuntCompensator` at the bus ([Where the magnetizing admittance sits](@ref magnetizing_placement)). |
| RDF/XML serialization | Besides the flat CGMES form, the abbreviated RDF/XML of a generic RDF writer such as Jena is read: any namespace prefix (the version comes from the CIM namespace URI), identifiers with a base URI (`rdf:about="xx://#_id"` is the object `_id`), objects written inside the property that refers to them, the model header anywhere in the file and several headers in one file (all their model ids satisfy `md:Model.DependentOn`). |
| Line with r = x = 0 | An `ACLineSegment` or `SeriesCompensator` whose impedance is below `equivalent_branch_min_z_pu` builds no branch. A series compensator, and a line shorter than 1 km or without a length with both ends in one substation, becomes a bus link; the line's `gch`, `bch` become a shunt element of its own with the line's name (a reactor for `bch < 0`, as a UCTE conversion writes shunt reactors). With one end open the shunt hangs on the closed bus and no link is built. A line of 1 km and more, or without a length between two substations, is a conductor without data: it gets standard values of its voltage level (Ohm/km: 0.03 + j0.26 from 300 kV, 0.06 + j0.30 from 200 kV, 0.12 + j0.40 from 60 kV, 0.25 + j0.35 below), without a length over 1 km, with a notice. |
| Nominal voltage | The `BaseVoltage` of a topological node is its nominal voltage. In a delivery converted from UCTE ([Deliveries converted from UCTE](@ref cgmes_ucte_origin)) it is only the voltage code of the node: where the rated voltages (`ratedU`) of the transformer ends of a galvanic zone (nodes joined by lines, switches and equivalent branches at one base voltage) agree (three quarters within 10 % of their median) and the median deviates by more than 15 % from the base voltage, the median becomes the nominal voltage of the zone, with one notice. A UCTE conversion writes the voltage code (27 kV, 60 or 70 kV) as base voltage of networks that run at 30 to 35 kV or 66 to 75 kV, so solved voltages read 1.2 to 1.4 pu there. Impedances are in Ohm, so only the per-unit base moves, the solution in kV stays the same. |
| Boundary sets | Cross-border deliveries reference topological nodes that live in the boundary files. Detected through unresolved references, not filenames; the import fails with an explicit message unless `require_boundary = false`. |
| Import analysis | On abort the importer prints the supplied model files (profile, version, model id), every `md:Model.DependentOn` prerequisite matched against the supplied models (a missing boundary set is named by its model id), an unresolved-reference histogram by class and property, and a verdict. `analyzeCGMES(path = ...)` does it on demand; the Web UI runs it on every upload ([Web UI Reference](webui_reference.md)). A large delivery repeats one notice per switch or sourceless component thousands of times: `condenseImportMessages(result.messages)` gives one line per kind with the count and the first element names, the Web UI import report lists that first and the full list folded; `result.messages` stays complete. |
| Unresolved `TopologicalNode.BaseVoltage` | Cannot be repaired with `require_boundary = false`: real ENTSO-E deliveries keep their base-voltage catalog in the boundary EQ file (see `infer_base_voltages`). |
| Slack selection | In order: the SV angle reference of the `TopologicalIsland` (`AngleRefTopologicalNode`) when its node carries a `SynchronousMachine`, an `ExternalNetworkInjection` or an `EquivalentInjection` (an X-node of the boundary, as in MicroGrid BE); then `referencePriority ≥ 1` (a notice on ties), a single `ExternalNetworkInjection`, the largest external injection (by `maxP`, else by `\|p\|`), the largest synchronous machine by `ratedS` (a rating of 9999 MVA and above is a placeholder and ranks as none). Several units at the strongest `referencePriority` are ranked by the bus count of their electrical island, then by rating, so a unit in a small fragment does not leave the main grid without a reference. Each island gets one reference; every other injection keeps the bus type its own control gives it. The choice is a `notice:` naming the island (the `TopologicalIsland` name from the SV, else the electrical island number). With `equivalent_injection_as_source` an `EquivalentInjection` on the reference node or on a boundary node becomes a voltage-regulating source at the SV voltage of its node; the one on the reference is the slack. The `referencePriority` of every machine and network injection also stays on its unit (`ProSumer.referencePriority`) for island references and N-1 ([Reference priority](slack_vs_source.md#Reference-priority)). |
| Sourceless parts | Components without a source are de-energized (injections zeroed, branches out of service, buses isolated at voltage 0) with one message each and one notice with their number, their buses and the load left unsupplied, instead of aborting the power flow. A source is a generator-type unit with P > 0 (generator sign) or with voltage regulation, also of a remote bus in its island with `machine_control = true` (see Machine remote voltage control below); a unit without regulation that has P = 0 or draws power is none, so an island whose units only draw power is de-energized. A load is never a source, also not one that feeds power in. The unsupplied load includes the power the drawing units drew; the power that loads fed in is reported separately as dropped load infeed. |
| Islands without a reference | With `multi_slack = true` (default), an energized electrical island with infeed (a unit with P > 0 in generator sign) but without slack and without a voltage-regulating unit gets a slack from the importer. Slack candidates are only units with infeed, `EnergySource` and `PowerElectronicsConnection` included, which the slack choice above passes over; a unit with P = 0 or drawing power is never one, also not by `referencePriority`. Among them: the strongest `referencePriority` (several units at that value are ranked by the rules that follow, so their size decides and not their order in the delivery), else the largest active power reserve (`maxP` minus P) on a bus of degree greater than 1, else the largest infeed on a bus of degree greater than 1, and only when no such bus carries infeed, the largest infeed on a bus of degree 1 (both buses of a two-bus island have degree 1). Its voltage setpoint is the start (SV) voltage of its bus. Each choice is a `warning:` in the import messages, one notice counts them; for a `PowerElectronicsConnection` the warning adds that its unit type is unknown and that it is assumed grid-following, because a converter that only follows the grid cannot hold an island. A unit whose [`DynamicData`](@ref) states it grid-following (`unit_type = GridFollowingUnit`) is no candidate; an island whose units are all grid-following is switched off like a sourceless part, with a warning, and one where such units carry all the infeed next to units of other type gets no slack and a warning ([Dynamic Unit Data](@ref dynamic_data)). Without a slack the island-wise solve would hold a promoted unit at its start voltage, and the result there would depend on the start value only. |
| Bus on a closed switch only | A bus without an in-service branch is marked isolated, also when a closed switch joins it to a bus with one. The solver still merges such a bus with that bus and solves it, and the SV comparison compares it at the voltage of its switch group. The import message counts these buses apart. |

## [Deliveries converted from UCTE](@id cgmes_ucte_origin)

Transmission network models are often built in the UCTE format and
converted to CGMES afterwards. Such a delivery keeps conventions of UCTE
that read wrong as CGMES. The import detects it and applies the UCTE rules.

**Detection.** A conversion keeps the UCTE node code as the name of a
topological node (eight characters, the 7th the voltage code) and writes
the voltage of that code as `BaseVoltage`. A delivery counts as converted
when at least 90 % of its topological nodes with a nominal voltage have
such a name (60 kV is taken for code 6 as well as the 70 kV of the format).
One notice states the verdict with the node counts.
`CGMESImporter.ucteOrigin(store)` answers the question alone, and
`result.topo.ucte_origin` states it for an import.
`importCGMES(...; ucte_origin = true)` or `false` sets the verdict instead
of the detection.

**Rules applied to a converted delivery.**

| Data | Meaning in UCTE | Import |
|---|---|---|
| `BaseVoltage` | the voltage code of the node (27 kV for networks at 33 or 35 kV, 60 or 70 kV for networks at 66 to 75 kV) | the nominal voltage of a galvanic zone comes from the rated voltages of its transformer windings where they agree and deviate by more than 15 % (row "Nominal voltage" above); any other delivery keeps its `BaseVoltage` |
| `referencePriority` 1 | the slack node of an island, not a rank among units; the delivery has no SV that names references | with `multi_slack` every such unit is the reference of its electrical island, at its voltage setpoint (the start voltage without one); the one in the largest island is the primary slack. Two of them in one island: the first holds it, the other regulates, with a notice |

Voltage setpoints well above 1 pu are regular there: a 380 kV network is
run near 400 to 410 kV, and the nominal voltage of the code stays 380 kV.

Other repairs such a conversion usually needs do not depend on the verdict,
they apply to every delivery: a line with r = x = 0 becomes a bus link with
its charging as a reactor (UCTE has no shunt element, a conversion writes
reactors as lines), and missing reactive limits leave the band of the
regulating machines open (rows "Line with r = x = 0" and the Q limits
below). The UCTE file itself is read by the UCTE adapter
([UCTE format](ucte_format.md)).

## [Asymmetric EquivalentBranch](@id cgmes_eb_phase_stamp)

`EquivalentBranch.r21` and `x21` are the impedance seen from terminal 2.
With $z_{12} = r + jx$ and $z_{21} = r_{21} + jx_{21}$ the object is the
two-port

```math
I_1 = \frac{V_1 - V_2}{z_{12}}, \qquad I_2 = \frac{V_2 - V_1}{z_{21}},
```

the reading that fits the `SvPowerFlow` of real deliveries best. Its
admittance matrix is not symmetric. The importer builds such an object as a
transformer branch with ratio 1 and the phase stamp

```math
\varphi = \tfrac{1}{2}\arg\frac{z_{21}}{z_{12}}, \quad
c = \frac{1}{z_{12}}\sqrt{\frac{|z_{12}|}{|z_{21}|}}, \quad
z_s = \frac{e^{j\varphi}}{c}, \quad
y_{0,f} = c\,(1 - e^{-j\varphi}), \quad
y_{0,t} = c\,e^{-j\varphi}(e^{-j\varphi} - 1),
```

with the phase shift $\varphi$, the series impedance $z_s$ and the shunt
arms $y_{0,f}$, $y_{0,t}$, both impedances on the base of terminal 1 (across
two voltage levels with per-unit ratio 1). $|z_s|$ is the geometric mean
$\sqrt{|z_{12}||z_{21}|}$, and the arms make both row sums of the two-port
zero: $Y_{ff} = -Y_{ft} = c$, $Y_{tt} = -Y_{tf} = c\,e^{-2j\varphi}$. For
$|z_{21}| = |z_{12}|$ (a pure rotation) this is the two-port exactly. A
branch always has $|Y_{ft}| = |Y_{tf}|$, so otherwise each entry is off in
magnitude by $\sqrt{|z_{21}|/|z_{12}|}$ or its inverse. The stamped branch
gets no tap changer and no controller.

An `EquivalentBranch` is a network equivalent, not equipment: a negative
`r` or `x`, normal in Ward and Kron reductions, is taken over unchanged.
The same holds for a leg of a three-winding transformer in its star
equivalent: a single leg of a real unit can have a negative `r` or `x`,
only the sum of two legs is physical. The CGMES and MATPOWER exports and
the short circuit accept both; the check for a negative series resistance
applies to lines and two-winding transformers.

Limit: the error per branch is of the order
$|V_1 - V_2| \cdot \delta / |z|$ with
$\delta = \left||z_{21}|/|z_{12}| - 1\right|$, up to 1.7 % in the real
deliveries checked so far. It scales with the voltage difference, like the
branch flow. A stamp that keeps $Y_{11}$, $Y_{12}$, $Y_{22}$ exact puts the
whole error on $Y_{21}$, where it acts on the whole voltage $V_1$ and is of
the order of the short-circuit current; on a test delivery with
$\delta = 1\,\%$ that moved the solved voltages by 0.069 pu instead of
0.0002 pu. The import notice counts the stamped objects, the ones with
$|z_{21}| \ne |z_{12}|$ and the largest $\delta$. The model symmetrizes the magnitudes, but
the delivered `r`, `x`, `r21`, `x21` stay with the branch
(`Net.equivalent_branch_metadata`), and the export writes them unchanged
([CGMES Export](cgmes_export.md)).

## [Node-breaker deliveries without a TP profile](@id topology_processor)

Some EMS and substation-level exports ship EQ+SSH only, topology as
`ConnectivityNode`s plus switches. The importer then derives the bus
partition itself.

- **Trigger.** Only when the delivery contains `ConnectivityNode`s and no
  non-boundary `TopologicalNode`; a TP-carrying delivery is unaffected.
- **Aggregation.** Connectivity nodes merge across closed, non-retained
  switches (`Switch`, `Breaker`, `Disconnector`, `LoadBreakSwitch`,
  `Jumper`, `ProtectedSwitch`); a switch counts as open when SSH
  `Switch.open` says so (overriding EQ `normalOpen`) or when it is out of
  service. Retained switches become zero-impedance bus links.
- **Result.** Each connectivity group becomes a synthetic
  `TopologicalNode`, named after a busbar section in the group where one
  exists; the nominal voltage resolves through `VoltageLevel` (hopping
  over `Bay` containers) to the `BaseVoltage`. Boundary connectivity nodes
  adopt the boundary set's TP_BD nodes, so cross-border stitching works as
  with a shipped TP.
- **Visibility.** The import messages announce the processor
  (`topology processor: derived N topological node(s) from M connectivity
  node(s) ...`); without that message the shipped TP was used. A delivery
  with neither a TP profile nor connectivity nodes aborts with the import
  analysis.

On MiniGrid and SmallGrid the derived partition reproduces the shipped TP
bus for bus. FullGrid's TP assigns the terminals of one connectivity node
(the shared load node of `BE-Load_1`/`BE_CL_1`/`BE_NC_1`) to two
topological nodes, which no processor can derive from the graph, so 10 MW
of load sit one bus apart; dead network fragments may be partitioned
differently than the sender's TP and show up as extra isolated,
de-energized buses.

## [Retained switches for online switching](@id cgmes_retained_switches)

An online estimation receives switch positions every cycle. The importer
can keep the switches that may change as bus links, so a later cycle opens
or closes them without a new import.

- **Option.** `importCGMES(...; retain_reported_switches = true)` keeps
  every switch a `Discrete` of type `SwitchPosition` reports (through
  `Measurement.PowerSystemResource` or its terminal; the operation profile
  must be among the files), `retain_switches = [mrid, ...]` the listed
  ones. Both together are allowed. Without them the import is unchanged:
  a closed switch between two topological nodes becomes a link, an open
  one or one inside a node is left out.
- **Retained switch.** Between two topological nodes it becomes a link
  with status 1 when it conducts and 0 when it is open, out of service or
  disconnected at a terminal. Inside one topological node the node is
  split at its connectivity nodes (grouped across the other closed
  switches of the node); each part becomes a bus that starts at the SV
  voltage of the node. A node without connectivity nodes, or one whose
  parts stay connected over another closed switch, is not split (import
  message). In a node-breaker delivery without TP the topology processor
  keeps retained switches as bus couplers.
- **Switching.** `setSwitchStatus!(net, mrid; open = true)` sets the
  status of the link of that switch and returns whether it changed;
  `net.switch_changes` counts the changes. `listSwitches(net)` lists the
  retained switches with mRID, name, link and position. The next power
  flow or state estimation builds its link groups, islands, Ybus,
  measurement assignment and observability from the new status.
- **From the configuration.** `cgmes_import.switch_positions` (default `[]`)
  lists switches as `mRID=open` or `mRID=closed`. A CGMES run keeps each of
  them as a link and sets it to the given position, whatever the delivery
  says; the import message counts the switches set. An entry the import
  cannot keep as a link (unknown mRID, a switch that is not part of the
  model) or a position other than `open` and `closed` stops the import. The
  line diagram of the Web UI writes this key when a switch is operated
  there ([Line diagram](@ref webui_line_diagram_switching)).
- **Measurements at an open switch.** A flow measurement on an open link
  stays in the set as a measurement of the value 0: its residual is the
  measured value, so a flow over a switch reported open shows in J and in
  the residual ranking.

On SmallGrid with all 369 breakers retained the nodes split from 118 to
487 buses and the power flow equals the plain import at every line end;
opening a coupler with `setSwitchStatus!` agrees with a re-import of the
delivery with that switch open in SSH to 1e-8 pu. See
[`examples/cgmes/cgmes_retained_switches.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/cgmes/cgmes_retained_switches.jl).

## [Configuration (`cgmes_import`)](@id cgmes-import-config)

The keys that steer a CGMES import: where the delivery is, the system base, whether unresolved boundary references fail the import, and the per-element handling described below. The Web UI carries the ones a delivery is usually adjusted with.

| Key | Default | Purpose |
|---|---|---|
| `cgmes_import.path` | `""` | Delivery location(s); `;`-separated for multi-part deliveries (base case plus boundary set). |
| `cgmes_import.base_mva` | `100.0` | System base in MVA (CGMES does not define one). |
| `cgmes_import.require_boundary` | `true` | Fail when topology references stay unresolved. Allowed values: `true`, `false`. |
| `cgmes_import.tap_control` | `false` | Start from the SSH tap positions and attach the CGMES-defined outer-loop tap controllers, instead of importing the solved `SvTapStep` positions as fixed taps. Allowed values: `true`, `false`. |
| `cgmes_import.machine_control` | `false` | Attach outer-loop remote voltage controllers (`MachineVoltageControl`) for machines whose voltage `RegulatingControl` points at a different bus, instead of holding those machines PV at their own bus. Allowed values: `true`, `false`. |
| `cgmes_import.ignore_connected` | `false` | Diagnostic override treating every terminal as connected, for snapshots whose SSH flags contradict their own SV state; also revives out-of-service equipment. Allowed values: `true`, `false`. |
| `cgmes_import.map_energy_source` | `false` | Map `EnergySource` objects as fixed PQ injections ([EnergySource](@ref cgmes_energy_source)). Allowed values: `true`, `false`. |
| `cgmes_import.map_power_electronics` | `false` | Map CGMES 3.0 `PowerElectronicsConnection` objects as PQ or voltage-regulating injections ([PowerElectronicsConnection](@ref cgmes_power_electronics)). Allowed values: `true`, `false`. |
| `cgmes_import.shunt_control` | `false` | Attach a switched-bank voltage controller to every `LinearShuntCompensator` with `controlEnabled` and a voltage `RegulatingControl` at its own bus ([Bank regulators](@ref cgmes_shunt_control)). Allowed values: `true`, `false`. |
| `cgmes_import.read_dynamics` | `false` | Read the DY profile and give the machines their `DynamicData`: inertia, damping and rating of the synchronous machine models, droop and governor time constant of some turbine governors ([Dynamic data](@ref cgmes_dynamics)). Off: the DY file is skipped and one notice names the switch. Allowed values: `true`, `false`. |
| `cgmes_import.equivalent_injection_as_source` | `false` | Import an `EquivalentInjection` on the SV angle reference node or on a boundary node (a node of the boundary set, or one with `boundaryPoint = true`) as a source: a regulated external network injection, PV at the SV voltage of its node with its SSH P; its SCF source row carries the SV angle as `u_ref_angle`. The source on the SV angle reference is the slack and holds voltage and angle. Its internal impedance `r`, `x` (x > 0) gives the short-circuit power `Sk = Un²/\|r + jx\|` and the R/X ratio of the source in an SCF export; without it the source has no internal impedance and a notice names it. Off: the injection stays as mapped (PQ at the SSH p and q, PV with `regulationStatus`, slack when it holds the SV angle reference). In the Web UI the switch is **Equivalent injections as source** in the CGMES section of the Case page, saved per case. Allowed values: `true`, `false`. |
| `cgmes_import.vset_min_pu` | `0.5` | Lower bound of the plausibility band for a voltage `RegulatingControl.targetValue`, in p.u. of the regulated bus's nominal voltage. |
| `cgmes_import.vset_max_pu` | `1.5` | Upper bound of that band. A target outside `[vset_min_pu, vset_max_pu]` is treated as a placeholder: it is ignored, the unit is held PV at the bus voltage derived from the nominal data, and the substitution is reported as a `warning:`. |
| `cgmes_import.multi_slack` | `true` | Give every electrical island its own SV-declared angle reference (at most one per island), and a slack to every island with infeed but without reference (see Islands without a reference above). Required for multi-island deliveries; `false` forces the single-reference behavior. Allowed values: `true`, `false`. |
| `cgmes_import.equivalent_branch_min_z_pu` | `1e-6` | An `EquivalentBranch` whose impedance in both directions (`r`, `x` and `r21`, `x21`, per unit on the base of terminal 1) lies below this value builds no branch: its two buses are joined as a bus link, with a notice. `0` switches it off. |
| `cgmes_import.placeholder_guards` | `warn_skip` | Behavior of the placeholder guards (implausible shunt admittances, tap corrections outside 0.5 … 2.0). `warn_skip`: keep the filler value out of the solve with a warning. `strict`: abort the import with an error naming the object. Allowed values: `warn_skip`, `strict`. |
| `cgmes_import.infer_base_voltages` | `false` | Reconstruct missing nominal voltages when the delivery ships without its `BaseVoltage` catalog: nodes are seeded from the SV voltages (kV, snapped to the standard level series) and transformer rated voltages, then the levels propagate across level-preserving equipment (anything but a transformer). All substitutions are summarized as one `warning:` with per-source and per-level counts. Pair with `require_boundary: false`; nodes that stay unresolved still abort with the import analysis. Allowed values: `true`, `false`. |
| `cgmes_import.area_source` | `model_authority` | Area of each bus, the partition of the multi-area state estimation ([Bus areas](@ref cgmes_bus_areas)): `model_authority` (the operator model), `sub_geographical_region`, `geographical_region` (the region of the substation), or `none`. |
| `cgmes_import.switch_positions` | `[]` | Switches kept as links and set to a position, each as `mRID=open` or `mRID=closed` ([Retained switches](@ref cgmes_retained_switches)). A switch named twice, an unknown mRID or another position is an error. |
| `cgmes_import.reader` | `default` | Reader that reads the headers of a delivery and builds the CGMES store from its documents. `default` is the built-in reader; another value names an alternative CGMES reader registered in the running session, an unknown name is an error. |
| `cgmes_import.hvdc_mode` | `injections` | HVDC converter handling. `injections`: fixed PCC injections with the SSH operating point; areas joined only through HVDC stay separate islands. `paired_control`: the same injections plus one steerable `HvdcPairControl` per detected converter pair; the DC topology (`ACDCConverterDCTerminal`, `DCNode`, `DCLineSegment`) groups the converters into links, the transfer and loss are derived from the two SSH operating points, and the outer loop keeps the pairing exact. Detection runs in both modes and names every pair in the import messages; a pair that cannot be attached (skipped converter, inconsistent snapshot) degrades to the fixed injections with a notice. Allowed values: `injections`, `paired_control`. |
| `cgmes_import.start_values` | `auto` | Newton-Raphson start state for CGMES runs. `auto`: the delivery's `SvVoltage` state when it carries one, else the flat start. `sv`: always the imported state. `dc`: the flat start magnitudes with the angles of a DC power flow (`power_flow.start_mode.dc_seed_unconditional`), whose phase-shifter injections a flat start leaves entirely across the shifter impedance; needs `solver: rectangular` without `apslf_start`. `flat`: always the flat start. With an SV start the other start-value machines (`start_projection`, `dc_seed_unconditional`, `start_mode.rotate_behind_pst`, `start_current_iteration`, `apslf_start`) are forced off for the run. An explicit `sv`, `dc` or `flat` wins over `power_flow.flatstart`; under `auto` a set `power_flow.flatstart` chooses the flat start although the delivery carries an SV state. MATPOWER and DTF runs ignore this key. The resolved decision (what `auto` chose, overridden keys) is logged to `run.log` and `cgmes_import_report.md`; the SV comparison (`sv_compare.csv`) runs in every mode. Allowed values: `auto`, `flat`, `dc`, `sv`. |

### Implausible voltage setpoints

A voltage `RegulatingControl.targetValue` outside the
`vset_min_pu`/`vset_max_pu` band is treated as a placeholder (see the
table); some deliveries park units with targets such as `0.001` kV. Real
targets in the tested deliveries span 0.92 … 1.15 p.u. Widen the band if
a delivery legitimately regulates outside it, or set `vset_min_pu: 0.0`
with a large `vset_max_pu` to accept every value.

### Placeholder guards: shunt admittances and tap corrections

Two guards catch filler values such as FullGrid's `X.99` attributes;
`cgmes_import.placeholder_guards: strict` aborts with an error naming the
object instead of skipping.

- a shunt whose admittance exceeds **10 × baseMVA** at nominal voltage is
  skipped (not clamped) with a `warning:`;
- a single tap correction factor outside **0.5 … 2.0** is ignored with a
  `warning:`; the transformer keeps its nominal ratio.

With the guards FullGrid solves from a flat start; its shipped SV profile
is internally inconsistent, so the SV start and comparison are meaningless
there.

### Machine Q limits: the `ReactiveCapabilityCurve` is Q(P), not Q(U)

A `ReactiveCapabilityCurve` gives reactive limits as a function of active
power: the `CurveData` x axis is the machine's own P in the CGMES machine
convention (it may span both signs), `y1`/`y2` are the Q limits there.
The importer evaluates the curve once, at the scheduled SSH P (linear
interpolation, clamped to the curve's P domain), passes the pair through
the same sign-convention hull as the scalar `minQ`/`maxQ`, and stores the
result as ordinary Q limits. Priority: curve, then scalar hull, then a
wide symmetric fallback when the scalars are the degenerate `0/0` pair.
An `EquivalentInjection` follows the same order without the fallback: it
has no rating to derive one from, so without a usable pair it keeps no Q
limits. A
machine may carry both a
Q(U) characteristic ([Voltage Dependent Control](voltage_dependent_control.md))
and curve-derived limits. Under [distributed slack](powerflow_configuration.md)
the λ_P correction shifts machine P; the curve limits stay at the SSH
operating point.

A synchronous machine without a usable pair (no curve, `minQ`/`maxQ`
missing, equal or inverted) gets the band ±max(`ratedS`, baseMVA). When
that holds for more than half of the voltage regulating machines, the
delivery states no reactive limits (a UCTE conversion writes the optional
UCTE limits for a few units only); a substitute band of baseMVA would then
hold back most units. Their band stays open instead (no Q limit), a unit
with remote voltage control keeps the substitute band because its
controller needs a finite range. Either way one notice counts the machines
and names the first five.

### [EnergySource](@id cgmes_energy_source)

Some deliveries carry generation as `EnergySource` instead of
`SynchronousMachine`. With `cgmes_import.map_energy_source: true` every
`EnergySource` that is in service, has a connected terminal and sits on a
TopologicalNode becomes a fixed PQ injection with
`p = -activePower` and `q = -reactivePower` from the SSH. CGMES states both
in load sign convention (positive means flow out of the node into the
source), like `SvPowerFlow` at the source's terminal, so a consistent
delivery reproduces `p = -SvPowerFlow.p`. The injection has no voltage
regulation and no Q limits, and the importer's slack choice passes it over. It
is addressed as `:generator` in `element_by_mrid`, and `compareWithSV`
counts it with the units of its bus.

A mapped `EnergySource` with P > 0 (injecting) is a source, so an island
it feeds stays energized (with the key off the same island is de-energized
as sourceless). In an island whose only infeed is `EnergySource` the importer
makes the largest one the slack, by the rule for islands without a
reference, with a warning; that source's P then follows the island balance
instead of the SSH value. With `multi_slack: false` such an island has no
slack after the import: the island-wise solve (`power_flow.islands`) makes
its strongest `EnergySource` the island reference, with
`power_flow.islands.enabled: false` the solve rejects the island, and the
import names each such island in a notice.

The key is off by default, because it changes the imported network of
every delivery that carries such objects. Off, they stay out of the
network and are listed in `skipped_equipment`; one notice in the import
messages (and in `cgmes_import_report.md`) names the key that maps them, and their
count and P sum stand in the table of classes not mapped. On, one notice
counts the mapped and skipped
objects with the P and Q sums. A delivery whose generation sits in
`EnergySource` objects reproduces its SV state only with the key on.

### [PowerElectronicsConnection](@id cgmes_power_electronics)

CGMES 3.0 models wind and solar parks and batteries behind a converter as
`PowerElectronicsConnection`, with `PowerElectronicsUnit`s (`BatteryUnit`,
`PhotoVoltaicUnit`, `PowerElectronicsWindUnit`) behind it. With
`cgmes_import.map_power_electronics: true` every connection that is in
service, has a connected terminal and sits on a TopologicalNode is mapped.
The injection is `p = -p` and `q = -q` from the SSH, which uses the load
sign like `EnergySource`.

- With `controlEnabled` and a voltage `RegulatingControl` that is enabled
  and has a target above zero, the connection regulates like a
  `SynchronousMachine`: PV at its bus on the target. A target outside
  `vset_min_pu`/`vset_max_pu` holds it PV at its bus voltage with a
  warning. A target at another bus holds it PV at its own bus, or with
  `machine_control = true` gives it an outer-loop controller.
- No target, a target of zero or below, `controlEnabled = false`, a
  disabled control or a control in another mode leave a fixed PQ
  injection.
- Q limits come from the `minQ`/`maxQ` hull of the machines. A regulating
  connection without them gets ±max(`ratedS`, `baseMVA`) with a notice.
- P limits are the sums of `minP` and `maxP` over its units.
- It is addressed as `:generator` in `element_by_mrid`, and
  `compareWithSV` counts it with the units of its bus. The importer's
  slack choice passes it over. An island whose only infeed are such PQ
  injections is treated like an `EnergySource` island: the largest one
  becomes its slack, with `multi_slack: false` the island gets the same
  notice.
- In the short circuit the connection is a current source of `maxIFault`
  (per unit of the rated current) times `ratedS/(√3·ratedU)`, in the
  maximum case only. Without `maxIFault` or `ratedS` it feeds nothing and
  flags its island, so `Ik''max` there is a lower bound (see
  [Short Circuit](short_circuit.md)). `maxIFault` is a CIM17 attribute
  that no CGMES 3.0 profile defines, so a conforming delivery has none and
  its connections take the flag, unless
  `short_circuit.converter_current_factor` sets a multiple of the rated
  current for them.
- The CGMES export (2.4.15) writes it as an `EquivalentInjection` with its
  regulation and `IdentifiedObject.description` =
  `PowerElectronicsConnection`; an `EquivalentInjection` with that
  description imports with the converter type again, so the short circuit
  flags its island (see [CGMES Export](cgmes_export.md)).

The key is off by default, like `map_energy_source`. Off, the connections
stay out of the network and are listed in `skipped_equipment`; one notice
names the key that maps them, and their count and P sum stand in the table
of classes not mapped. On, one notice counts the mapped, regulating and
skipped connections with their P and Q sums.

### Out-of-service equipment (`Equipment.inService`)

CGMES 3.0 carries the operational status on the equipment itself in the
SSH profile; 2.4.15 only has `Terminal.connected`. The importer treats
`inService = false` as out of service for every mapped class: injections,
loads and shunts are skipped, branches go out of service, switches count
as open, each skip reported. The `ignore_connected` override revives such
equipment.

### HVDC

The importer never maps the DC side (`DCLineSegment`, `DCNode`); each
converter station is a fixed injection at its AC connection point, and
areas joined only through HVDC stay separate islands. Model ladder,
pairing controller and the reason there is no angle coupling:
[HVDC Back-to-Back](hvdc_back_to_back.md). Three delivery patterns:

- **Explicit converters** (`VsConverter`, `CsConverter`): fixed injections
  with the SSH operating point (p, q); the setpoint difference between the
  two stations of a link is the DC loss.
- **Ends without an SSH power**: a DC-voltage-controlling end may carry
  `ACDCConverter.p = 0` in the SSH (its power is a result in CIM, not a
  setpoint); with `targetUdc > 0` it gets its power from the opposite
  end, reduced by both converters' `idleLoss`, with a message. A classic
  LCC link with
  `CsConverter.targetIdc` (`pPccControl = dcCurrent`) on one end and
  `ACDCConverter.targetUdc` (`pPccControl = dcVoltage`) on the other gets
  their product as the DC power, `CsConverter.operatingMode` saying which
  end draws (`rectifier`) and which delivers (`inverter`); the DC line
  resistance is not applied. A pair with neither target is reported as
  not recoverable.
- **DC border crossings in assembled multi-area models**: a boundary node
  whose equivalent-injection pair does not cancel is such a crossing (a
  cancelling pair declares the same AC exchange twice and is discarded);
  the node is split per side, each area keeping its tie line and its
  equivalent on its own bus. Side identity comes from the defining file
  (`CIMObject.source`), so the split needs separate files per area; a
  CGM merged into a single file loses the criterion, the split silently
  does not apply, and the crossing stays galvanically joined.

## [Bus areas](@id cgmes_bus_areas)

The import gives every bus an area (`Node._area`), the partition of the
multi-area state estimation ([Multi-area estimation](@ref se_multi_area)).
`cgmes_import.area_source` says where it comes from:

| Value | Area of a bus |
|---|---|
| `model_authority` (default) | the operator model: the `Model.modelingAuthoritySet` of the EQ file that defines the container of its TopologicalNode. In a CGM every operator ships its own EQ, so this is the operator border, where each operator holds its own measurements. |
| `sub_geographical_region` | the `SubGeographicalRegion` of its substation |
| `geographical_region` | the `GeographicalRegion` above that |
| `none` | no area |

- The areas count from 1 in the order of their names (the authority URI or
  the region name). The names go to `net.area_names`, to the partition and
  the area table of the estimation, and to SCF (`sparlectra.areas`).
- A bus without an area of its own takes, among the buses at the other
  ends of its lines and links that have an area, the smallest area, i.e.
  the one with the smallest name. That covers an X node of the boundary set,
  a per-side split bus and a transformer star point. In a CGM the X node
  of a tie line between two operators therefore belongs to the operator with
  the smaller name. The import lists every bus assigned this way in one
  notice.
- Neither rule depends on the order of the files: the same delivery in any
  file order gives the same areas, numbers and names.
- A delivery of one operator gives one area; a notice says so and points
  to `sub_geographical_region`.
- `ControlArea` and `TieFlow` are only a check: a notice counts the TieFlow
  terminals at a border bus of the areas and names those that are not.
  Nothing is changed.

`data/cgmes_demo/sp_case6_igm` is a small CGM for this: two operator models
(Nord with Holm and Rabe, Sued with Marbach and Nesselau), a boundary set
with two X nodes, two tie lines each split at its X node, sub-regions,
regions and one `ControlArea` with `TieFlow` per operator. See
[Shipped Demo Cases](@ref cgmes_demo_cases).

## Tap control

With `tap_control = true` the importer starts from the SSH tap positions
and attaches outer-loop controllers for every tap changer whose
`controlEnabled` and `TapChangerControl.enabled` flags are set: voltage
control on ratio tap changers, active-power control on phase shifters,
also on three-winding transformers. The run then goes through
`run_sparlectra` instead of a plain `runpf!`. A voltage controller whose
target bus is held by a generator (slack or PV) is disabled with a
notice; CGMES target deadbands are often wide, so a controller may settle
one step away from the recorded position.

Every tap changer, regulated or not and with or without `tap_control`,
gives its branch the tap range, the ratios of its `RatioTapChangerTable`
and the impedance per step. A controller added later through the
`control` section then steps on the delivered table; the solve itself
uses the imported tap position. A transformer without tap changer gets an
empty changer set and is not released for the tap estimation. The
single-step `PhaseTapChangerLinear` that Sparlectra's own CGMES export writes for a
fixed shift (steps 0 to 1, name ending in `_PTC`) is read as that fixed
shift, not as a tap changer, with a notice.

## [Bank regulators](@id cgmes_shunt_control)

With `shunt_control = true` every mapped `LinearShuntCompensator` with SSH
`controlEnabled = true` and an enabled voltage `RegulatingControl` at its
own bus becomes a switched bank: a
[`ShuntVoltageControl`](remote_voltage_control.md) in discrete mode that
takes over the imported shunt (`addShuntVoltageControl!` with `shunt_idx`).

| Controller | From |
|---|---|
| block (`step_mvar`) | `bPerSection` at the nominal voltage |
| range | 0 to `maximumSections` blocks |
| start | the SSH `sections` |
| target | `targetValue` in pu of the regulated bus |
| deadband | half of `targetDeadband`, at least 0.001 pu |

A bank stays a fixed shunt, with a notice, when its target lies at another
bus, its target lies outside the `vset_min_pu`/`vset_max_pu` band, it has a
conductance per section, its bus is held by a generator, or the bus has a
bank regulator already. A `NonlinearShuntCompensator` with a regulating
control stays fixed too, as its blocks are not uniform. One notice counts
the regulators and the banks kept fixed. With the default `false` every
bank stays at its SSH sections.

## [Diagram layout (DL profile)](@id cgmes_layout)

When the delivery has a DL profile, the import reads it and puts its
diagrams on `net.layout` ([`NetLayout`](@ref)). Each `DiagramObject` is
mapped onto the element its `IdentifiedObject` became in the net:

| DL target | Drawn as |
|---|---|
| `TopologicalNode`, `ConnectivityNode`, `BusbarSection` | the bus of the node |
| `ACLineSegment`, `EquivalentBranch`, two-winding `PowerTransformer` | the branch |
| three-winding `PowerTransformer` | one point at the star bus with its three legs |
| retained switch | the bus link; a switch the topology merged is drawn without element |
| load, machine, network injection | the unit |
| shunt compensator | the shunt |
| `Terminal`, `Junction` | a connection line without element |

The coordinates stay as delivered, without unit; a diagram with
`orientation` `positive` (y up) is mirrored, so the layout always has the
y axis pointing down. All diagrams are kept in delivery order, except one
that shows no network element (a block diagram of the dynamics models,
for example). An object without an element in the net is listed in
`NetLayout.skipped` and counted in one import notice.

`exportSCF` writes the layout into the SCF file
([Diagram layout](@ref scf_layout)). `net.layout` is not exported as DL;
[`writeCGMESDiagramLayout`](@ref) writes coordinates the caller computes.

### [Drawing the layout](@id layout_renderer)

Sparlectra keeps the layout but does not draw it. A renderer package draws
it and registers itself with [`register_layout_renderer!`](@ref) when it is
loaded; [`layout_renderer`](@ref) returns the registered one, `nothing`
without. Sparlectra does not depend on a renderer package.

The contract of a renderer:

- it is called as `f(net; diagram, width)` and returns the SVG of diagram
  number `diagram` of `net.layout` as a `String`, `width` pixels wide;
- every drawn object that refers to an element of the net
  (`LayoutItem.index != 0`) carries the attributes `data-kind` (the
  `LayoutItem.kind`) and `data-index` (the `LayoutItem.index`), so a page can
  attach values to it;
- a switch with an mRID (`LayoutItem.mrid`) carries `data-mrid` and
  `data-open`, and is drawn with `data-kind="switch"` also when the import
  did not keep it (`data-index="0"`), so the Web UI can operate it;
- it throws `ArgumentError` when the net has no layout or no diagram of that
  number;
- it reads the net through `net.layout` and [`layout_item_info`](@ref)
  (name, nominal voltage, transformer sides, kind of unit and switch state of
  one drawn object); a renderer that colours results reads them from the net
  as well.

The drawing itself is the package SparlectraDiagram
([Line diagram drawing](@ref line_diagram_drawing)).

In the Web UI the **Line diagram** button on the Case page opens the
diagram of the selected case in its own window; the same button on a run
result page shows the values of the run on click. Without a registered
renderer both buttons open an info box that says so
([Line diagram](@ref webui_line_diagram)).

`importCGMES` with file paths reads the DL profile on its own. Given a
loaded store, it takes the layout from that store, which has one only when
it was loaded with `:DL` in its `profile_filter`.

## [Dynamic data (DY profile)](@id cgmes_dynamics)

With `read_dynamics = true` the store reads the DY profile as well (profile
tag `DY`; without the switch the file is skipped, and one import notice
says that a DY profile is present and not read) and the machines get their [`DynamicData`](@ref)
([Dynamic Unit Data](@ref dynamic_data)). No calculation reads it; the
island slack choice reads the unit type. In the Web UI the switch is
**Read dynamic data (DY profile)** in the CGMES section of the Case page,
saved per case.

| DY class | Fills |
|---|---|
| `SynchronousMachineTimeConstantReactance`, `SynchronousMachineEquivalentCircuit`, `SynchronousMachineSimplified` | `inertia_s` from `RotatingMachineDynamics.inertia`, `damping_pu` from `damping` (absent: 0), `rating_mva` from `SynchronousMachine.ratedS` of the EQ (left out at 9999 MVA and above), `unit_type = SynchronousUnit`; the machine is the one of `SynchronousMachineDynamics.SynchronousMachine` |
| `GovSteam0` | `droop_pu` from `r` (permanent droop) |
| `GovHydro1`, `GovHydro2` | `droop_pu` from `rperm` (permanent droop) |
| `GovSteam1` | `droop_pu` as `1/k` (`k` is the reciprocal of the droop), `governor_time_s` from `t1` (governor lag) |

The specification states the droop per unit on `mwbase`; the import
converts it to the rating of the unit (`R * ratedS / mwbase`). With
`mwbase` 0 or absent, or without a usable `ratedS`, the droop is left out
and counted. The other time constants of these classes (steam bowl, gate
servo, water inertia) are stages of a multi-block model, not the
first-order governor lag of `DynamicData`, and are not taken. A governor
counts only on a mapped machine model.

Not mapped, and counted: a function block with `enabled = false`, a second
machine model or governor on one machine, an object whose machine is not
part of the network, `SynchronousMachineUserDefined`, and every other DY
class (excitation systems, stabilizers, voltage compensators, load models,
wind turbines). The import messages carry one line per DY class:

```text
notice: DY class GovSteam0: 0 mapped, 1 not mapped, 0 without counterpart in EQ
```

"Without counterpart in EQ" means: the referenced `SynchronousMachine` is
not in the delivery, or for a class that is not mapped, no reference path
leads from the object to an EQ object. Further notices count the reasons.
A record whose values break the rules of `DynamicData` (a negative
inertia) is dropped with a `warning:`.

The import report `cgmes_import_report.md` of a service run has a section **Dynamic
data (DY profile)** whenever the delivery carries a DY profile. With the
switch it lists the DY files, the machines that got `DynamicData` and the
lines above; without it one line says that the profile is present and not
read. `dynamicsReportLines(result)` returns the same lines, and
[`examples/run_cgmes_suite.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/run_cgmes_suite.jl) prints them for the MicroGrid runs, which
read the DY profile.

The ENTSO-E MicroGrid carries a DY profile (machine models with inertia
and damping, `GovSteam0`, `GovSteam1`, `GovHydro1`, `GovHydro2`, all with
`mwbase` 0, so no droop is taken); SmallGrid, RealGrid, FullGrid and
ReliCapGrid carry none. An import with the switch, written to SCF and read
back, keeps every value ([Sparlectra Case Format](@ref scf_dynamics)).

## Machine remote voltage control

With `machine_control = true` a machine whose voltage `RegulatingControl`
terminal sits at a foreign bus is imported as a PQ injection with the SSH
operating point and gets a
[`MachineVoltageControl`](remote_voltage_control.md) that moves its
reactive output within the imported Q limits until the remote bus reaches
the target. A machine with `controlEnabled = false` gets no controller
and stays PQ. By default, and when the target bus is already voltage-held
(PV/slack), isolated, not part of the built network or claimed by another
machine controller (one per target bus), the machine is held PV at its
own bus with a notice in `result.messages`. The same holds when its
regulation is the only source of its island (no slack, no PV bus, no unit
with P > 0, for example a pump): only units with infeed are slack
candidates, so the island gets no slack from the importer, and the machine
is held PV at its own bus at its start voltage. The target value passes
through the `vset_min_pu`/`vset_max_pu` band against the remote bus's
nominal voltage.

## Validation against the SV profile

`compareWithSV(result)` compares the solved state with the delivery's SV
profile:

- **Voltages**: per-bus Δvm/Δva against `SvVoltage`, with max and RMS.
  Angles are only defined up to one constant per island, so the
  comparison removes the median offset per island (`dva_aligned` drives
  `max_dva`/`rms_dva`) and reports it as `va_ref_offset_deg`
  (`cgmes_import_report.md`, run metadata, Web UI summary row); the raw
  `dva` column stays in `sv_compare.csv`.
- **Flows** (`.flows`): per-terminal comparison against `SvPowerFlow` in
  the CGMES sign convention (branch terminals, shunts at the solved
  voltage, loads as an SSH-SV consistency check, units aggregated per
  group of buses joined by closed switches, since a switch carries power
  the balance of a single bus does not see). The ENTSO-E conformity sets
  only ship injection terminals.
- **Tap steps**: a two-winding transformer whose `SvPowerFlow` at both
  terminals fits another tap step clearly better than its `SvTapStep`
  (mismatch at most a tenth and at least 1 MVA smaller, at the SV
  voltages) was solved with a step the delivery does not state. The
  import counts such tap changers in one notice in `result.messages` and
  lists them in `result.sv_tap_step_fits` with both steps and mismatches;
  the fixed-reference self-check lists them in `self_check.log`.

De-energized and isolated buses are excluded, except a bus that a closed
switch joins to a bus with a branch. [`examples/run_cgmes_suite.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/run_cgmes_suite.jl)
sweeps every cached or fetchable test set.

## Limitations

- CGMES 3.0 deliveries are read (`dcat:Dataset` headers, per-border
  boundary files, SSH `Equipment.inService`), validated against the
  ReliCapGrid/Svedala 3.0 sets only. These sets carry no
  `PowerElectronicsConnection`; its mapping is tested on connections added
  in memory.
- Node-breaker deliveries are imported at bus-branch granularity (shipped
  TP, or [the topology processor](@ref topology_processor)); switches do
  not become model elements (retained ones become bus links).
- Multi-valued references: `ref()` reads the first occurrence of a repeated
  property, `refsAll` the full list; the import emits one notice per
  affected class/property (typically `TopologicalIsland.TopologicalNodes`).
  No mapped path consumes a list-valued reference.
- An `EquivalentBranch` with $|z_{21}| \ne |z_{12}|$ is not reproduced
  exactly: the branch model has $|Y_{12}| = |Y_{21}|$, so it is built with
  the geometric mean of the two magnitudes ([Asymmetric EquivalentBranch](@ref cgmes_eb_phase_stamp)).
- Difference models (`dm:DifferenceModel`) are skipped with a report line.
