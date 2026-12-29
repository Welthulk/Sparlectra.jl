# N-1 Contingency Analysis

What happens when one line, transformer or unit fails? Sparlectra takes the
elements out one after the other, solves the power flow again and lists what
goes wrong.

![Steps of an N-1 run](assets/n1_flow.svg)

## Quick start

**Web UI:** choose a case, then press **Contingency (N-1)** on the page
**Runs** ([all controls](webui_reference.md#Scenarios-and-N-1)).

**Julia:**

```julia
using Sparlectra, Sparlectra.Batch

case = read_scf_json(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case60.scf.json"))
net = build_net(case)
names = contingency_names(net, case)
cases = generateN1Branches(net; names = names)
results = runContingencies!(net, cases; names = names)
printContingencyResults(results)
writeContingencyResultsCSV("n1.csv", results)
```

`net` stays as it is. Start Julia with `--threads=auto` to use all cores; the
results are the same.

## What is checked

| Check | Limit | In the result |
|:---|:---|:---|
| voltage | `vm_min_pu`, `vm_max_pu` (0.9 and 1.1 pu) | `min_vm_pu`, `max_vm_pu`, `voltage_violations` |
| loading | rating `sn_MVA` of the branch, the end with more MVA counts; [current limit](@ref link_current_limit) of a coupler; no rating, no check | `max_branch_loading_pct`, `overloads` |
| supply | | `shed_load_mw`, `island_count` |
| solution | `maxIte` | `converged`, `error` |

The table puts outages without a solution first, then the largest overload
(`severity`), then the most lost load. Voltage violations do not
change the order, look at the column `V-viol`.

A `weight` per outage, for example a failure rate, multiplies the severity. It
changes the order only, no outage is left out
(`applyContingencyWeights`, `readContingencyWeightsCSV`).

## Which outages

| Outages | Call |
|:---|:---|
| every branch in service | `generateN1Branches(net)`, filters `min_vn_kV`, `min_sn_MVA`, `name_pattern`, `include_transformers` |
| every unit in service | `generateN1Generators(net)`, filters `min_pg_MW`, `name_pattern` |
| several elements at once | [Correlated events](@ref contingency_events), [N-2 pairs](@ref contingency_pairs) |
| the scenarios of a case file | `runScenarios!`, button **Scenarios** |
| the list of a FOR001 file | `generateContingenciesFromFOR001(net)` |

A three-winding transformer trips as a whole. When a unit fails, the slack
takes over its power, or all participating units do with
[distributed slack](@ref contingency_generators).

## [Remedial actions](@id contingency_remedial)

Can the control centre repair the violation: switch a line or a coupler, move
a tap, shift generation, take off load? You list the actions, Sparlectra tries
each one and names the smallest that helps.

![One outage in sp_case5, without and with an action](assets/remedial_action.svg)

### In the Web UI

The picture is the demo case `sp_case5`. More to try is in `sp_case188`: a tie
that supplies a load again, a busbar to split, a voltage setpoint and a shift
of generation, see [sp_case188](@ref sp_case188_actions).

1. Choose `sp_case5.scf.json` on the page **Case**.
2. Press **Scenarios** on the page **Runs**.
3. Read the table **Remedial actions** on the result page. Every trial is in
   `run.log`, one row per outage in `remedial_actions.csv`.

For your own case write the actions into the [case file](scf.md). `n1_all`
tries them on every single outage. The button **Contingency (N-1)** does not
use them.

```json
"sparlectra": {
  "scenarios": {
    "mode": "n1_all",
    "actions": [
      {"name": "half the load at Lindhof_20",
       "ops": [{"op": "scale", "target": "load", "id": 13, "factor": 0.5}]}
    ]
  }
}
```

| Action | `target` | Operation |
|:---|:---|:---|
| switch a line, a transformer, a coupler | `branch`, `transformer`, `link` | `status` with `value` 0 or 1 |
| move a tap | `transformer` | `set`, `field` `tap_pos`: the position to go to |
| shift generation | `generator` | `set`, `field` `p` in MW |
| change a voltage setpoint | `generator`, `external_grid` | `set`, `field` `vm_pu` |
| take off load | `load` | `scale` with `factor`, or `set`, `field` `p` in MW |

The `id` is the one in `data`. An action can have several operations, for
example one unit up and another one down.

### In Julia

`net` and `case` from the quick start:

```julia
index = ScenarioIndex(case)
tap = component_id(index, "Waldhof_110_20")   # id by name
load = 142   # at Ostdorf_110; its name occurs nine times in the case file
actions = [
  RemedialAction("half load at Ostdorf",
    [PatchOp(op = :scale, target = :load, id = load, factor = 0.5)]),
  RemedialAction("tap at Waldhof",
    [PatchOp(op = :set, target = :transformer, id = tap, field = :tap_pos, value = 6.0)]),
]
outages = ScenarioSet(mode = :n1_all)
results = runRemedialActions(net, outages; index = index, actions = actions)
printRemedialActions(results; trials = true)
writeRemedialActionsCSV("remedial_actions.csv", results)
```

![Two outages of sp_case60 and the action chosen](assets/remedial_choice.svg)

Of the 85 outages three violate a limit and can be repaired, one has no
solution. More in the
[workshop](https://welthulk.github.io/Sparlectra.jl/generated/workshop_remedial_actions/).

Actions from the case file:
`runRemedialActions(net, scf_case_scenarios(case); index = index)`.

### Which action is chosen

An action helps when no limit is violated any more and it cuts off nothing
itself. Of these the one that leaves the least load without supply wins, then
the least changed load, the least changed generation, the fewest other
operations, and last the order of the list. If none helps, the status is `:not_remedied` and the closest one is
named, or none if nothing gets better.

- Only your values are tried, nothing is optimised
  ([open](https://github.com/Welthulk/Sparlectra.jl/issues/630)).
- Tap range and MW limits of the units are not checked.
- An outage that only cuts off load (`shed_load_mw`) is tried with the actions
  that connect it again, such as closing a tie. Without one its status is
  `:not_needed`.
- The slack covers the difference when generation changes. To shift power, name
  both units.
- Clear the base case first: its own violations come back after most outages.

## When the outage splits the network

![What an outage that splits the network does](assets/n1_islands.svg)

- **Only load behind it:** that part goes dark, the rest is solved. The row has
  `converged = true` and the lost load in `shed_load_mw`. So look at both.
- **A part with a unit behind it:** with two or more buses it gets its own
  reference bus and is solved too. A single bus goes dark with its unit.
- **Nothing left to solve:** no unit has a branch left at its bus, the row has
  `converged = false`.

## [Correlated events](@id contingency_events)

Some elements fail together. Such an event is one row with several elements.

![Double circuit, busbar, station and coupler](assets/n1_events.svg)

| Event | Call | Name |
|:---|:---|:---|
| double circuit: branches between the same two buses | [`generateDoubleCircuits`](@ref) | `DC <bus>-<bus>` |
| busbar: one section with its branches and couplers | [`generateBusbarEvents`](@ref) | `BB <bus>` |
| station: all branches at all its sections | [`generateSubstationEvents`](@ref) | `SUB <bus>` |
| coupler | [`generateLinkOutages`](@ref) | name of the coupler |
| name group: branches named alike up to a number (`_1`, `_2`) | [`generateNameGroups`](@ref) | `NG <stem>` |

[`generateCorrelatedEvents`](@ref) collects the kinds you switch on and lists
nothing twice. Double circuits are on by default:

```julia
events = generateCorrelatedEvents(net; names = names, busbars = true,
           substations = true, links = true, name_groups = true)
results = runContingencies!(net, vcat(cases, events); names = names)
```

In the Web UI set **Correlated events** on the Settings page (SCF cases only).
In Julia only name groups need an SCF case. An event with more than
`max_members` elements (6) is skipped. Loads and units at the buses stay
connected.

## [N-2 pairs](@id contingency_pairs)

[`generateBranchPairs`](@ref) lists every pair of branches. The number grows
fast: 75 branches give 2775 pairs, 217 give 23436. Above `max_pairs` (50000)
the run stops before it solves anything. No pair is left out silently. In the
Web UI set **N-2 pairs** on the Settings page (SCF cases only).

## Large networks

### [Screening](@id contingency_screening)

Screening estimates every outage with one Newton step and solves only the
outages close to a limit in full. It is off by default.

![When an outage is solved in full](assets/n1_screening.svg)

| `screening_mode` | Effect |
|:---|:---|
| `:off` | every outage is solved in full |
| `:flag` | estimate first, full power flow near a limit |
| `:only` | estimates, full power flow only where none is possible |

It is an approximation and can miss a violation, for example when a unit runs
into its Q limit. Compare it with a full run on your own network first. Rows
that show the estimate have `screened = true`.
[Which outages are always solved in full](@ref contingency_screening_details)

### [Warm active set](@id contingency_warm_active_set)

Units that sit at a Q limit in the base case start there in every outage too.
That saves up to half of the Newton steps when there are many of them. They can
leave the limit again. On by default (`contingency.warm_active_set`).

Close to the voltage limit a power flow can have two solutions, and the start
decides which one is found. The option **Cold check of tight outages** solves
such outages a second time without this start and keeps the worse result
([details](@ref contingency_warm_details)).

### [Iteration limits](@id contingency_iteration_limits)

The base case uses `power_flow.max_iter`, every outage `contingency.max_iter`
(30). A lower value keeps a large run fast; an outage that needs more steps ends
as not converged.

A direct call from Julia does not read the keys `contingency.*`. It takes
keywords: `maxIte`, `base_maxIte`, `warm_active_set`, `warm_cold_check`,
`screening_mode`.

## Results

| Output | Call |
|:---|:---|
| table | `printContingencyResults`, `sort_by = :none` for the order of the list |
| CSV | `writeContingencyResultsCSV`, always in the order of the list |
| counts and worst cases | `buildContingencyReport`, `printContingencyReport` |

Elements carry their names from the case file. If two share a name, the number
of the branch or unit follows: `name#12`.

## See also

- [How N-1 is solved](contingency_details.md): start values, islands, slack,
  threads and processes
- [Injection batch](injection_batch.md): many load cases on one network
- [Reference](reference_contingency.md): all types and functions
- [Settings](@ref config_contingency_keys): the keys `contingency.*`
- Examples: [`exp_contingency_n1.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/others/exp_contingency_n1.jl),
  [`exp_contingency_events.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/others/exp_contingency_events.jl)
