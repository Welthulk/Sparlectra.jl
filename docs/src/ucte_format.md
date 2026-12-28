# UCTE format

Sparlectra reads the UCTE data exchange format (UCTE-DEF, version 2 of
2007.05.01, files `*.uct`): `UCTEImporter.read_ucte` parses a file,
`UCTEImporter.build_net` or `createNetFromUCTEFile` builds the `Net`. The
format describes a bus-branch network in fixed columns: nodes with their
load, generation and voltage setpoint, lines, two-winding transformers,
their regulation and the scheduled exchanges. A demo network ships as
`data/ucte_demo/sp_ucte8.uct` ([Demo cases](demo_cases.md)).

## Example

```julia
using Sparlectra, SparlectraAdapters

file = joinpath(pkgdir(SparlectraAdapters), "data", "ucte_demo", "sp_ucte8.uct")

# through the front door, the format is detected
run_sparlectra(casefile = file)

# or step by step
notices = String[]
net = createNetFromUCTEFile(file; messages = notices)
runpf!(net, 30, 1e-8, 0)
foreach(println, notices)
```

A UCTE file is recognised by its extension `.uct` and its first line, a
block key line (`##C` or `##N`). A `.uct` file without one is refused by
name. `convert_case(UCTEAdapter(), case, opts)` gives the typed SCF case;
the format version and the notices of the build are in its
`sparlectra.meta` (`ucte_format_version`, `ucte_notices`).

## Blocks

| Block | Content | Mapping |
|---|---|---|
| `##C` | comment, the key line carries the format version | kept as `comments` and `format_version` |
| `##N`, `##Z<country>` | nodes by country, `##ZXX` holds the X-nodes on the borders | buses, loads, generating units |
| `##L` | lines and bus couplers | AC lines and bus links |
| `##T` | two-winding transformers | transformers |
| `##R` | phase and angle regulation of a transformer | tap models |
| `##TT` | tap tables: R, X, additional voltage and angle per position | tabular tap model |
| `##E` | scheduled exchange between two countries | read, kept on the case, not used by the power flow |

## Nodes

The nominal voltage is not a field: it is the voltage code, the 7th
character of the node code.

| Code | 0 | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
|---|---|---|---|---|---|---|---|---|---|---|
| kV | 750 | 380 | 220 | 150 | 120 | 110 | 70 | 27 | 330 | 500 |

The voltage column of a node is the setpoint of a regulating node in kV,
not its nominal voltage. A 380 kV network is usually run near 400 kV, so
setpoints of 1.05 pu and more are the rule, not an error.

| Node type | Meaning | Mapping |
|---|---|---|
| 0 | P and Q given | PQ |
| 1 | Q and angle given | PQ, with a notice |
| 2 | P and U given | regulating unit at the setpoint |
| 3 | U and angle given | slack |

Powers follow the sign convention of the format: generation is negative.
The import turns generation and its limits into positive values. Reactive
limits that are missing or equal leave the reactive band of a regulating
unit open, with one notice that names the nodes. A regulating node without
a setpoint becomes PQ.

## Lines and couplers

| Status | Meaning | Mapping |
|---|---|---|
| 0, 1 | real or equivalent element in service | line in service |
| 8, 9 | real or equivalent element out of service | line out of service |
| 2 | busbar coupler in service | closed bus link |
| 7 | busbar coupler out of service | open bus link |

R and X are in ohm, B in µS for the whole line, half at each end. The
format permits no reactance below 0.05 ohm: a smaller one is raised to
0.05 ohm, and a line whose impedance is below 0.05 ohm becomes a bus link,
each with a notice. The format has no shunt element, so reactors and
capacitors are written as lines with $R = X = 0$: their B becomes a shunt at
node 1 ([Bus shunts](@ref bus_shunts)). The current limit gives the rating $\sqrt{3}\,U_n I$.

## Transformers

Node 1 is the winding without regulation, node 2 the regulated one. R, X,
B and G refer to the rated voltage of winding 1. The branch runs from
node 2 to node 1 with the base ratio

```math
t_0 = \frac{U_{r2}}{U_{r1}} \cdot \frac{U_{n1}}{U_{n2}}
```

of the rated voltages $U_r$ and the nominal voltages $U_n$ of the two
nodes. Without a current limit the nominal power is the rating.

## Regulation

With $n'$ the tap position and $\delta u$ the voltage change per tap, the
no-load voltage of node 2 is $\underline{c}\,U_{r2}/U_{r1}$ times the
voltage of node 1. The format states the regulation by $\rho = 1/|c|$ and
$\alpha = \arg c$:

| Regulation | $\rho$ | $\alpha$ |
|---|---|---|
| Phase | $1/(1 + n'\delta u)$ | 0 |
| Angle, asymmetrical at $\Theta$ | $1/\sqrt{(n'\delta u \sin\Theta)^2 + (1 + n'\delta u \cos\Theta)^2}$ | $\arctan\dfrac{n'\delta u \sin\Theta}{1 + n'\delta u \cos\Theta}$ |
| Angle, symmetrical | 1 | $2\arctan(n'\delta u / 2)$ |

The phase regulation becomes a ratio tap changer on the regulated winding,
the angle regulation a tabular phase tap changer over the positions
$-n \ldots n$, both at the position of the file. A `##TT` table replaces
the formulas: it gives the additional voltage, the angle, R and X of every
position it lists. When a run moves the tap, X follows the table and R stays
at the value of the position in the file. `model.tap_changer_model` does not
act on UCTE transformers.

The voltage target of a phase regulation and the power target of an angle
regulation are read and kept, no controller is built from them.

## [Run kinds](@id ucte_run_kinds)

A UCTE case runs through these run kinds of the service and the Web UI.

| Run kind | What the case contributes |
|---|---|
| Power flow, Diagnose | the network as imported, from a flat start (the format carries no solved state) |
| State estimation | the network; measurements come from a generated or uploaded set and address buses, branches and units by name ([measurement table](state_estimation_measurement_table.md)). With the tap estimation of the service (on by default) the positions of the regulated transformers are estimated ([State Estimation Extensions](state_estimation_extensions.md)) |
| N-1 | branch and generator outages generated from the network; scenario files address component ids of a case file, so they need an export to the Sparlectra Case Format first |
| Exports | the Sparlectra Case Format file (Case page), the MATPOWER case and the CGMES delivery as run artifacts |

The short circuit is not offered: the short circuit power of a node is not
read (below).

In the library the estimator takes the net as any other:

```julia
net = createNetFromUCTEFile(file)
runpf!(net, 30, 1e-8, 0)
meas = generateMeasurementsFromPF(net; includeVm = true, includePinj = true, includeQinj = true, includePflow = true, includeQflow = true, noise = false)
res = runse!(createNetFromUCTEFile(file), meas)
```

## Not mapped

The primary control data of a node (static, nominal power), the short
circuit power, the X/R ratio and the plant type are not read. X-nodes are
ordinary buses: a file of one country ends at them, the merge of several
countries at their X-nodes is not part of the import.
