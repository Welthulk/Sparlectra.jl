# Shipped SCF cases

These networks were built for Sparlectra. They are NOT the IEEE cases of
the same bus count, and no data was taken from MATPOWER, DTF or any other
source; MATPOWER and the DTF test networks served only as orientation for
what a plausible network contains (voltage levels, transformer and line
data, shunts, load and generation mix, ratings). Every number was either
chosen when the case was constructed or derived from a solved run of that
construction; the construction uses fixed seeds and reproduces the shipped
files bit for bit.

The cases carry invented PLACE names as reference names
(naming scheme): busbars are `<Ort>_<kV>` (`Ostheim_110`,
`Moorau_20`; a second busbar section gets a `b` suffix), lines are
named by their endpoints (`Ostheim_Neuwiese_1`/`_2` for a double circuit;
sp_case60's deliberate same-name pair carries the bare corridor name on
BOTH legs), and transformers by their station plus both voltage levels
(`Moorau_110_20`, role suffix `_PST` where needed; sp_case6tap names
them `T<n>_<from>_<to>`, `T1_Nordwerk_Kreuzau`, after the labels of its
single-line diagram). The short technical handle (`H1`, `A12`, `MC9`)
stays as `external_id`, so every shipped file demonstrates the format's
name-vs-external_id channel. The three small cases use hand-picked
names, sp_case60 and sp_case188 draw from the deterministic prefix-root
pool in the builder; all names are deliberately compact (5 to 9
characters a place) and ASCII only, because they travel through ids,
CSVs and JSON.

Each `sp_case*` ships as four files: the case itself (`.scf.json`, with
roles, human component names, a solved `start_state`, a scenarios block,
short-circuit study buses, and its measurements), a noisy measurement CSV
(seed in the file header), a bad-data variant with one deliberately gross
reading for the diagnostics demo, and a tracked reference fixture under
`test/fixtures/demo_cases/`, written by `tools/build_demo_cases.jl`. The
`extd` group `demo_cases` runs the power flow, the state estimation and the
declared controllers on every case. A fresh install can run every run kind on them without
downloading anything; new tests should use them instead of downloaded
cases. `sp_case6tap` is the exception: written by hand, one measurement table
without a bad-data variant, no start state, no fixture (see its section).
`sp_case16_islands` and `sp_case10_areas` ship their case file, the case
configuration and one measurement table.

## sp_case5 (5 buses, the hand-checkable entry)

Two voltage levels: a 110 kV four-bus double path plus one 20 kV bus
behind the transformer. External grid as slack and IEC 60909 feeder
(2000 MVA, reproduced exactly at the connection bus by the SC chain),
one 12 MW PV machine, 32 MW load. The base case keeps reserve (max
loading 68 percent); three of the four line outages overload a surviving
parallel path (`line_Borntal_Lindhof_out`: 122 percent), the
transformer outage islands the 20 kV load. Reference: 0.94 MW losses,
SE J 37.1 at dof 26.

## sp_case6tap (6 buses, tap control and tap estimation)

Hand-written test net with its single-line diagram
`sp_case6tap_single_line.svg`. Two 220 kV buses (slack `Nordwerk_220`,
PV machine `Suedfeld_220`) feed the meshed 110 kV buses `Kreuzau_110`,
`Mittelbach_110` and `Ostheim_110` through two coupling transformers that
close a loop; `T3_Mittelbach_Lindenau` (110/20 kV) feeds `Lindenau_20`.
`T1_Nordwerk_Kreuzau` carries a ratio changer (+-12 steps of 1.25
percent) and a phase changer (+-20 steps of 1 degree),
`T2_Suedfeld_Ostheim` a ratio changer +-12 steps of 1.25 percent without
a controller, T3 a ratio changer of the same grid. Controllers: the T1
ratio changer holds `Kreuzau_110` at 1.00 pu, the T3 ratio changer
`Lindenau_20` at 1.00 pu (deadband 0.01 pu each), the T1 phase changer
holds 60 MW over T1 (deadband 4 MW). All taps start at position 0. With
the controllers the power flow settles at T1 ratio position 0, phase
position -1, T3 position -3: `Kreuzau_110` 1.008 pu, `Lindenau_20`
0.993 pu, 62.1 MW over T1. The measurement table `sp_case6tap.measurements.csv`
(seed 20261024) is taken from that settled state, so its tap steps differ
from the steps in the case file and the tap estimation has work to do. No
case configuration file.

## sp_case16_islands (16 buses, attached networks and ties)

Built by `tools/build_demo_cases.jl` (diagram
`sp_case16_islands_single_line.svg`): the sp_case6tap network unchanged
plus network B (`Haldorf_110`, `Weidach_110`, `Rotbuch_110`, `Rotbuch_20`,
`Lerchau_20`, machine `Gen_Weidach` 30 MW) on the 110 kV tie
`Ostheim_Haldorf` and network C (`Erlbach_20` with two radial feeders,
loads only, 5.1 MW) on the 20 kV tie `Lindenau_Erlbach`. The measurement
table (seed 20261116) lacks both flows of `Ostheim_Haldorf` and the P and Q
injections at `Ostheim_110` and `Haldorf_110`: two observable islands, the
tie unobservable. Zero injection stays on, both tie ends carry a load.
The case configuration sets
`state_estimation.observability.on_unobservable = observable_islands`, so an
SE run estimates both islands one by one. Scenarios: `ties_out_three_islands` (both ties open, C without a source)
and `tie_Ostheim_Haldorf_out`. No bad-data variant, no fixture.

## sp_case10_areas (10 buses, multi-area state estimation)

Built by `tools/build_demo_cases.jl`. Three areas in the bus table
(`extra.area`): area 1 `Holmfeld_110` (external grid, slack),
`Rabenau_110`, `Kirchau_110`, `Lindwerk_110`; area 2 `Marbach_110` and
`Marbach_110b` (two busbar sections on a closed coupler), `Nesselau_110`
(machine `Gen_Nesselau`, 40 MW); area 3 `Oberried_110`, `Pfaffing_110` and,
behind the transformer `Oberried_110_20` (ratio changer +-12 steps of 1.25
percent, released for estimation), `Oberried_20`. 114 MW load. The tie
lines `Kirchau_Marbach`, `Lindwerk_Oberried` and `Nesselau_Pfaffing` close
a ring over the areas; their six ends are the border buses. The case file
holds the changer at step 0, the measurement table (70 rows, seed
20261110) comes from the power flow at step +2, so the estimate has to
find the step. No bad-data variant, no fixture.

## sp_case14 (14 buses, the regulated feeder)

Meshed 110 kV level (ring, two chords, the double circuit
`Ostheim_Neuwiese_1`/`_2`), a radial 20 kV feeder behind the REGULATED
transformer `Moorau_110_20` (a real discrete tap controller
holding `Moorau_20` at 1.0 pu, deadband 0.01 pu, settles
in 5 outer iterations), a fixed-tap transformer one step off neutral,
and a capacitive shunt. Three N-1 outages island the load-only feeder
(14 of 17 converge). The fixture carries the controller PARAMETERS next
to the result numbers. Reference: 1.68 MW losses, SE J 78.4 at dof 83.

The QSTS example series `sp_case14_day.qsts.zip` and its control file live in `data/qsts`.

## sp_case60 (60 buses, the feature-dense operated grid)

Three voltage levels: a 220 kV double ring feeds the meshed 110 kV zone
A through two coupling transformers and the PST `Nordtal_220_110_PST`
(flow controller), the combined ratio-and-phase Schraegregler
`Steinhof_110_20` feeds the 20 kV group MA, an SVC regulates the
`Bornloh_110` pocket (handle A9), one corridor is 40 percent
series-compensated, the SAME-NAME double circuit `Neubach_Waldsee`
spans the two busbar sections of station Neubach (`Neubach_110` and
`Neubach_110b`, impedance-less coupler), and zone B
hangs on a single bridge branch with its own 40 MW unit (the
bridge-outage island solves via PV promotion). Base state keeps reserve
(no branch above 80 percent, worst converged N-1 loading 72 percent):
the intended screening fixture. 74 N-1 cases, 70 converge (in 20 of
them an island that lost its reference solves on its strongest unit, and
the row names the bus), the 4 others cut off load without a unit. With
`auto_slack = false` 51 converge. Reference: 11.1 MW losses, SE J 158.8
at dof 209 with the taps at their file steps (`runse!`, the fixture). The
SE service estimates the five released taps by default
(`state_estimation.tap_estimation.enabled`) and ends at J 154.1, dof 207,
after the fixation. Three 20 kV lines (`Osttal_Westsee`,
`Falkried_Bornwik`, `Ostsee_Westhof`) carry about 3 MW at a flow sigma of
1 MW, below the 4 sigma the topology precheck needs before it reports a
closed element without flow, so the precheck stays quiet on them.

## sp_case188 (188 buses, the benchmark)

The full family at benchmark size: a 380 kV double ring (double busbar
`Falkwik_380`/`Falkwik_380b`, handles V4/V4B, on an impedance-less
coupler), a steerable HVDC pair bridging Birkloh-Holtau (handles
V2-V6) at a 60 MW setpoint, four parametric 110/20 kV zones, a STATCOM
(remote target), an SSSC, a PST, and a series-compensated corridor.
Import plus power flow in about 20 ms. 217 N-1 cases, 209 converge (36 of
them on a reference that an island took over), the 8 others cut off load
without a unit; with `auto_slack = false` 173 converge. Ships an injection-based measurement
set (no flow rows, dof 189) to hold the size budget; all four bundles
together stay around 0.72 MB, inside the 0.9 MB budget. Reference:
23.8 MW losses, SE J 201.8.

## sp_casePST.scf.json (format fixture, not a demo case)

Renamed from warmup_casePST.scf.json (same bytes). The **permanent version 1 fixture** of the Sparlectra Case Format
(issue #342). Every future reader must keep loading this file unchanged;
it is the regression guard against accidental breaking changes to the
FORMAT (the `sp_case*` fixtures above guard BEHAVIOR instead). It is
generated from `data/mpower/warmup_casePST.m` plus its measurement set
and carries the tap cascade (a ratio changer and an additional-voltage
phase shifter), a busbar coupler, shunts, state-estimation measurements,
and a start state. Regenerate it only together with a documented format
version bump.

`pgm_interop.json` is the plain power-grid-model interoperability probe
used by the adapter detection tests.

## two_islands_prio (reference priority example)

Seven 110 kV buses in two AC islands (the tie `Kesselau_110`-`Dornberg_110`
is open). The north island has its slack, the grid infeed at `Almhof_110`
(reference priority 1), plus a 60 MW machine at `Brunntal_110` (priority 2)
and a 200 MW machine at `Kesselau_110` (none). The south island has no
slack: `Dornberg_110` (40 MW, priority 2), `Eschwald_110` (150 MW, no
priority, the largest unit) and `Fennwiese_110` (60 MW, priority 1) regulate
their voltage, `Gruenau_110` carries 100 MW load. The south island takes
`Fennwiese_110` as its reference (priority 1), `Eschwald_110` once the
priorities are cleared; the outage of the north infeed hands its island to
`Brunntal_110`. Power flow only, no measurements, no sidecar. Written by
`exportSCF(build_case(); case_name = "two_islands_prio")` with the builder of
`examples/others/exp_island_reference_priority.jl` of SparlectraWorkshops.jl,
the example that walks through it.

## sp_case14_qu

`sp_case14` plus one synchronous machine at the load bus `Ilmrode_110` (a PQ
bus) with a voltage-dependent Q(U) characteristic: three points in per unit
(`[0.95, 0.30], [1.00, 0.00], [1.05, -0.20]`), natural cubic spline, band
+-20 MVAr. It demonstrates that the case file carries the characteristic
(`extra.<machine>.qu_control`) and that the result names the machine as `Q(U)`
in the `Control` column, with `Qg` following the curve (2.86 MVAr at 0.994 pu).
Power flow only (no measurement rows); rectangular solver, 4 iterations. The
apslf and dc solvers refuse it by name, as they refuse every network with
voltage-dependent control. Built from `sp_case14` by a script that
adds the machine and exports the file; rerunning it reproduces the file.

## Feeder and Q-limit example cases

Small cases built for demonstrations. Each ships as the case plus its
case configuration sidecar (`<stem>.config.yaml`, the settings the Web
UI saved for it: rectangular solver, `tol 1e-6`, `max_iter 80`,
Q-limits on, no auto mode). They carry no measurements and no tracked
fixture; they are operating examples, not regression fixtures.

- `case14_zeng_p306_activeSet_A`, `case14_zeng_p306_simulatious_B`,
  `case14_zeng_p306_one_at_a_time_C`: one and the same 14-bus network
  (a MATPOWER-style case with the Q-limit situation of Zeng and Chiang,
  p. 306, five machines with tight Q bands) under the three Q-limit
  enforcement strategies. The three case files are byte-identical; only
  the sidecar differs (`power_flow.qlimits.enforcement_mode`:
  `active_set`, `classic_simultaneous`, `classic_one_at_a_time`). The
  strategy decides which PV buses end as PQ*, so the three runs reach
  different solutions of the same data.
- `feeder3_hardpv_A`: the three-bus 110 kV feeder of the workshop tour of
  SparlectraWorkshops.jl
  (chapter 5, `build_qu(80.0, 25.0)`), machine at B2 as a PV bus with a
  +-10 MVAr band that it cannot hold: B2 ends as PQ* at the upper limit
  (0.994 pu), B3 at 0.963 pu.
- `feeder3_remote_C`: the same feeder with the B2 machine as a PQ machine
  under remote voltage control; converges in 3 iterations with the
  machine pinned at 10 MVAr and B3 at 0.963 pu (`RVC` in the result).
- `feeder3_qu_B`: the same feeder and load with a Q(U) machine at B2
  (five points from 104.5 kV/+30 MVAr to 115.5 kV/-20 MVAr, polynomial,
  saturation +-50 MVAr); the characteristic travels in the file.
- `feeder3_hardpv_vsPGM`: the data part of `data/PGM/feeder3_hardpv_pgm.json`
  plus everything the Sparlectra Case Format adds (roles, names, start
  state, scenarios, contingencies, short-circuit study buses). Its
  settings live in the case configuration `feeder3_hardpv_vsPGM.config.yaml`,
  which enables the external-grid feeder (`power_flow.external_grid`) like
  the PGM sidecar, so both files run the same study.
