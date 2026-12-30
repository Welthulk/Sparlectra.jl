# Shipped Demo Cases

Sparlectra ships seven self-built networks in the [Sparlectra Case
Format](scf.md), tracked in `data/scf`, so a fresh install can run power
flow, state estimation, short circuit, N-1 and scenarios without
downloading anything.

!!! note "Provenance"
    These networks were built for Sparlectra. They are not the IEEE cases
    of the same bus count, and no data was taken from MATPOWER, DTF or any
    other source. Every number was chosen at construction or derived from
    a solved run of that construction, with fixed seeds.

The number in the name is the bus count, the `sp_` prefix marks them as
Sparlectra's own. Components carry invented place names: busbars
`<Ort>_<kV>` (`Ostheim_110`, `Moorau_20`; a second busbar section gets a
`b` suffix), lines by their endpoints (`Ostheim_Neuwiese_1`/`_2` for a
double circuit; sp_case60's deliberate same-name pair carries the bare
corridor name on both legs), transformers by station plus both voltage
levels (`Moorau_110_20`; `sp_case6tap` names them `T<n>_<from>_<to>`,
`T1_Nordwerk_Kreuzau`, after the labels of its single-line diagram); the
short technical handle (`H1`, `A12`, `MC9`) stays in the file as
`external_id`. Each case except `sp_case6tap` ships with measurements (a
noisy CSV with the seed in the header, plus a bad-data variant with one
gross reading), a scenarios block (explicit mode; N-1 expansions are
chosen on the Runs page), short-circuit study buses and a solved start
state. `sp_case6tap` ships with one measurement table and nothing else of
this list; `sp_case14_islands` ships with the thinned measurement table of
`sp_case14` and no bad-data variant, `sp_case16_islands` with a
measurement table, a scenarios block and a start state.

| Case | Buses | What it demonstrates |
|---|---|---|
| `sp_case5` | 5 | The hand-checkable entry: two voltage levels, an external grid as slack and IEC 60909 feeder, one PV machine, ratings chosen so that line outages overload the surviving parallel path (`line_Borntal_Lindhof_out`: 122 percent) while the base keeps 32 percent reserve. A [remedial action](@ref contingency_remedial) in the file clears the overload. |
| `sp_case6tap` | 6 | The tap control case: three transformers, two of them regulated, see [sp_case6tap](@ref sp_case6tap_tap_control). Power flow, short circuit and state estimation on a measurement table taken from the settled controller state (no bad-data variant). |
| `sp_case14` | 14 | The regulated feeder: a meshed 110 kV level, a radial 20 kV feeder behind a transformer with a discrete tap controller (deadband 0.01 pu, settles in 5 outer iterations), a fixed-tap transformer off neutral, and N-1 outages that island the load-only feeder. |
| `sp_case14_islands` | 14 | `sp_case14` with a measurement set that leaves the transformer `Wehrden_110_20` and the injections at both its ends unmeasured: two observable islands, the transformer unobservable. Its case configuration switches zero injection off and sets `state_estimation.observability.on_unobservable = observable_islands`, so an SE run estimates the islands one by one. The demo for the observability gap modes and the measurement placement, see [Observability](@ref se_observability_gaps). |
| `sp_case16_islands` | 16 | `sp_case6tap` plus two attached networks on switchable ties, see [sp_case16_islands](@ref sp_case16_islands_ties). The measurement table leaves one tie unmeasured: two observable islands, estimated one by one (`on_unobservable = observable_islands` in its case configuration); the scenarios open the ties into three network islands. |
| `sp_case60` | 60 | The feature-dense operated grid: 220/110/20 kV, a PST holding its corridor flow, a combined ratio-and-phase Schraegregler, an SVC, a 40 percent series-compensated corridor, a same-name double circuit across two busbar sections joined by an impedance-less link, and a bridge branch whose outage island solves via PV promotion. No branch above 80 percent in the base case: the screening fixture. |
| `sp_case188` | 192 | The benchmark: a 380 kV double ring with a station of four busbar sections in a ring of couplers, a far substation behind 600 km of overhead line and 80 km of cable ([long lines](@ref long_lines)), 20 kV networks with open tie cables, scenarios with [remedial actions](@ref sp_case188_actions), a steerable HVDC pair (60 MW setpoint), four parametric 110/20 kV zones, a STATCOM with a remote target, an SSSC, a PST and a series-compensated corridor. |

`data/mpower/sp_case118.m` is a shipped MATPOWER file: a synthetic
118-bus case with the cardinalities of the IEEE 118-bus system (118
buses, 186 branches of which 9 transformers, 54 generators with a good
third of synchronous condensers, 99 loads, three areas, an 11-bus 345 kV
backbone over a 138 kV grid) and its own topology, parameters and names.
It stands in for the downloaded IEEE case in the APSLF and scenarios
workshops: several machines sit at a reactive limit, every branch keeps
25 percent headroom, and a handful of N-1 outages island a bus or do not
converge.

In the Web UI the shipped cases appear in the case chooser
([Case selector](@ref webui-case-selector)). Programmatically, load them
like any other SCF file:

```julia
using Sparlectra
path = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")
res = Sparlectra.import_case(path, load_sparlectra_config())
runpf!(res.net)
```

Reference values (bus voltages, iterations, losses, N-1 summary counts,
state-estimation objective and degrees of freedom, short-circuit currents
at two buses) live in `test/fixtures/demo_cases/` and
`data/scf/README.md`.

## [Line diagrams and switches](@id demo_line_diagrams)

Every `sp_case*.scf.json` and every CGMES delivery of a demo case carries a
line diagram. It shows a switch at each line end; in a case file also at
each transformer end. In the Web UI switches are set by click and Recompute
calculates the case with them
([Switching on the diagram](@ref webui_line_diagram_switching)); in a
configuration `model.switch_positions` does the same
([Switch positions](@ref scf_switch_positions)). The drawings are generated:
the arrangement of the buses has no geographic meaning. The SVC of
`sp_case60` is not drawn, because the case file keeps it as a controller
without a shunt of its own. The MATPOWER, DTF and UCTE demo files have no
diagram; these formats have no place for one.

## [sp_case6tap: tap control and tap estimation](@id sp_case6tap_tap_control)

`sp_case6tap` is a small net for tap control and tap estimation, written
by hand. Two 220 kV buses feed a meshed 110 kV level through the coupling
transformers T1 and T2, which close a loop; T3 feeds a 20 kV load bus.

- `T1_Nordwerk_Kreuzau`, 220/110 kV, 200 MVA, with two tap changers: a
  ratio changer (+-12 steps of 1.25 percent) and a phase changer (+-20
  steps of 1 degree).
- `T2_Suedfeld_Ostheim`, 220/110 kV, 200 MVA, ratio changer +-12 steps of
  1.25 percent at position 0, no controller.
- `T3_Mittelbach_Lindenau`, 110/20 kV, 40 MVA, ratio changer +-12 steps
  of 1.25 percent.

Three controllers run in the outer loop: the T1 ratio changer holds
`Kreuzau_110` at 1.00 pu and the T3 ratio changer holds `Lindenau_20` at
1.00 pu (deadband 0.01 pu each), the T1 phase changer holds 60 MW over T1
(deadband 4 MW). All taps start at position 0.

![Single-line diagram of sp_case6tap](assets/sp_case6tap_single_line.svg)

## [sp_case16_islands: attached networks and ties](@id sp_case16_islands_ties)

`sp_case16_islands` is the `sp_case6tap` network unchanged plus two
attached networks of five buses each. Network B (110/20 kV, the machine
`Gen_Weidach`) hangs on the tie `Ostheim_Haldorf`, network C (20 kV, loads
only) on the tie `Lindenau_Erlbach`. Both ties are closed in the base
state. The measurement table leaves out the flows of `Ostheim_Haldorf` and
the P and Q injections at both its ends: two observable islands, the tie
unobservable, zero injection on. The scenario `ties_out_three_islands`
opens both ties (three network islands; C has no source, so its power flow
does not converge and its readings are gone), `tie_Ostheim_Haldorf_out`
only the tie to B. See [When the set is not observable](@ref se_observability_gaps).

![Single-line diagram of sp_case16_islands](assets/sp_case16_islands_single_line.svg)

## [sp_case10_areas: three areas for the multi-area estimation](@id sp_case10_areas_case)

`sp_case10_areas` is small enough to follow the
[multi-area estimation](@ref se_multi_area) by hand. Ten buses in three
areas, taken from the bus table of the file:

| Area | Buses | Border buses | Rows |
|---|---|---|---|
| 1 | `Holmfeld_110` (slack), `Rabenau_110`, `Kirchau_110`, `Lindwerk_110` | `Kirchau_110`, `Lindwerk_110` | 32 |
| 2 | `Marbach_110`, `Marbach_110b` (closed coupler), `Nesselau_110` (machine) | `Marbach_110`, `Nesselau_110` | 17 |
| 3 | `Oberried_110`, `Pfaffing_110`, `Oberried_20` | `Oberried_110`, `Pfaffing_110` | 21 |

The tie lines `Kirchau_Marbach`, `Lindwerk_Oberried` and
`Nesselau_Pfaffing` close a ring over the areas. The transformer
`Oberried_110_20` in area 3 carries a ratio changer (+-12 steps of 1.25
percent) released for estimation. The case file holds it at step 0; the
measurement table (70 rows, seed 20261110) comes from the power flow at
step +2. `runse!` and `runse_multi_area!` both fix the changer at +2 and
end with J 52.1 at dof 51; the multi-area run takes three passes with the
changer continuous and two with it fixed. The Literate workshop on state
estimation walks through it (Example 17).

## [sp_case188: remedial actions](@id sp_case188_actions)

Press **Scenarios** on the page **Runs**. Five of the seven outages need help:

| Outage | Problem | Action found |
|:---|:---|:---|
| `double_system_Eichried_Falkwik_out` | coupler at 107 % | 20 MW from Falkwik to Rossbach |
| `cable_Alttal_Falkau_out` | 0.6 MW without supply | close the tie Falkau_Sanddorf |
| `line_Eichwik_Bornau_out` | 0.891 pu | voltage at Osthof to 1.04 pu |
| `Falkwik_bus_coupler_1_out` | the next coupler at 107 % | split the busbar at Falkwik |
| `unit_Osthof_out` | 0.852 pu | none is enough |

Falkwik has four busbar sections in a ring of couplers with a current limit
(see [Links](@ref link_current_limit)). Each of the four 20 kV networks has
eight open tie cables, dotted in the line diagram. Close one in the case file or
the scenario editor and a load behind a lost cable is back.

## PowSyBl networks

`data/powsybl/` of SparlectraAdapters ships two of PowSyBl's example
networks as IIDM files (`sp_ieee14.xiidm`, `sp_micro_grid_be.xiidm`) and
`sp_ieee14_sc.xiidm`, the IEEE case with assumed short-circuit data on its
generators. The Web UI case selector offers them; in Julia:

```julia
using Sparlectra, SparlectraAdapters
folder = joinpath(pkgdir(SparlectraAdapters), "data")
run_sparlectra(casefile = joinpath(folder, "powsybl", "sp_ieee14.xiidm"))
```

What each covers: [PowSyBl Import](powsybl_import.md).

## DTF demo deck

`data/dtf_demo/sp_dtf5.DAT` is a self-built five-bus network in the
fixed-column DTF layout: a ring of 110 kV lines, one 110/20 kV transformer
with a longitudinal tap control, two outage records; `tools/build_dtf_demo.jl`
writes it card by card. It runs like every other case
(`casefile = joinpath(folder, "dtf_demo", "sp_dtf5.DAT")`) and is the deck
of the foreign-formats workshop; decks of other origin are external data
and do not ship. See [DTF legacy input format](dtf_format.md).

## UCTE demo network

`data/ucte_demo/sp_ucte8.uct` is a hand-written network of eight nodes in
the UCTE format: 380, 220 and 110 kV, a slack and two regulating units,
a line out of service, a bus coupler, an X-node, a transformer with phase
regulation and one with angle regulation. It runs like every other case
(`casefile = joinpath(folder, "ucte_demo", "sp_ucte8.uct")`). See
[UCTE format](ucte_format.md).

## [CGMES deliveries of the demo cases](@id cgmes_demo_cases)

`data/cgmes_demo/<case>/` holds CGMES 2.4.15 deliveries (EQ, TP, SSH, SV)
that `tools/gen_cgmes_fixtures.jl` exports from `sp_case14`, `sp_case118`
and `sp_casePST` with Sparlectra's own exporter; a regeneration is byte
identical apart from the Sparlectra version in the file header. Every
element carries a name of its own: the branch name of the source case
where it has one, else the bus names (`ACL_<from>_<to>`, `Gen_<bus>`),
and `sp_case118` carries the bus names of its MATPOWER file. The SV
profile is the power flow with the Q limits of the EQ file; a unit at a
limit keeps its voltage control and states the limit as its SSH `q`. They
appear in the Web UI case selector as `<case>_cgmes.zip`. The exporter
writes bus-branch deliveries only: no node-breaker topology, boundary sets
or DifferenceModel.

**Line breakers.** Every delivery carries a line diagram (DL) and a
closed breaker at every line end in a substation, in the files
`<case>_SW_EQ.xml`, `_SW_TP.xml`, `_SW_SSH.xml` and `_SW_DL.xml`. The import
merges a closed breaker into its node, so buses, branches and results are
those of the case. On the line diagram of a Web UI run each breaker can be
opened and the case computed again
([Switching on the diagram](@ref webui_line_diagram_switching)). With one
end open the line stays connected at the other end and carries only its
charging. Opening a line that alone feeds a part of the net leaves that part
without infeed.

`data/cgmes_demo/sp_case6_igm/` is written by hand by the same tool
(no export): a CGM of two operator models and a boundary set, for the bus
areas of the CGMES import ([Bus areas](@ref cgmes_bus_areas)) and the
multi-area state estimation. Six 110 kV buses: Holm (external grid,
slack) and Rabe (load 30 MW) in the model Nord, Marbach (25 MW) and
Nesselau (15 MW) in the model Sued, and the X nodes XN_Rabe_Mar and
XN_Holm_Nes. Each of the two tie lines is a half in each model, joined at
its X node; the lines are 0.12 + j0.4 ohm/km and 9.5 nF/km. Nord has the
sub-regions Nord-West (Holm) and Nord-Ost (Rabe). The delivery has no SV
profile and carries no version stamp.
