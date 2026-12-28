# N-1 Contingency Analysis

Symbols and units follow the [Notation](notation.md) page.

!!! note "Provisional submodule Sparlectra.Batch"
    N-1, the correlated events, the scenario engine and the injection and process batch live in the submodule `Sparlectra.Batch` since 2.0.0: load it
    with `using Sparlectra.Batch` after `using Sparlectra`. The package SparlectraBatch.jl
    exports the same names with `using SparlectraBatch`. The code moves there in
    a later release; the names stay the same.

The contingency batch API evaluates outages or scenarios on a solved base
case: which line, transformer or generator outage, which group of elements
that trip together, or which patch scenario violates voltage limits,
overloads other branches or splits the network. Case lists come from
`generateN1Branches` and `generateN1Generators`, from the event generators
([Correlated events](@ref contingency_events)), from N-2 pairs
([N-2 pairs](@ref contingency_pairs)), from imported FOR001 metadata, or
from a case file's scenarios block (`runScenarios!`).

## Quick start

```julia
using Sparlectra

net = createNetFromMatPowerFile(filename = "case14.m")
cases = generateN1Branches(net)                    # one case per in-service branch
results = runContingencies!(net, cases)            # parallel when Julia has threads
printContingencyResults(results; max_rows = 20)
writeContingencyResultsCSV("n1.csv", results)
```

Start Julia with `julia --threads=auto` to use all cores; one thread runs
serially with identical results. Screening is off by default. The
runnable showcase is [`examples/others/exp_contingency_n1.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/others/exp_contingency_n1.jl) (the shipped
`sp_case1354.m`, all branches, serial and parallel); its base case already
carries overloads, so it shows throughput, not N-1 evaluation on an
operated grid. [`examples/others/exp_contingency_events.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/others/exp_contingency_events.jl) runs correlated
events and N-2 pairs on the shipped SCF cases.

## Execution model

The base `net` is never mutated: the batch solves a template copy. An
outage is then solved on arrays taken from that solution, see
[Outages on arrays](@ref contingency_arrays); every other case runs on a
working copy that is reset to the template after each case. With more than
one Julia thread a batch on arrays runs on threads. Otherwise the cases of a network from 1000
buses run in worker processes of the batch pool when the pool already runs
or the batch is large enough to pay its start, otherwise on threads
(`runtime.parallel.executor` or the keyword `executor`, see
[Batches in worker processes](@ref parallel_execution_processes)).
On threads the case list fans out over `runtime.parallel.max_tasks`
chunks; in processes every worker takes the next case when it is free.
Both are gated by
`runtime.parallel.enabled` and `min_work_items`, overridable per call
with the `parallel_*` keywords; results come back in input order, bitwise
identical to the serial run. A branch
outage takes the branch's own charging arms with it
([Branch model](branchmodel.md)) and a bus shunt part a MATPOWER reimport
recorded for the branch (`mpc.sparlectra.branch_shunts`).

The batch first solves the base case on a template copy of the net. Three
outcomes decide where the cases start:

1. The base case converges: the template holds the solved base operating
   point, and every case starts from these voltages (stage `:warm`).
2. The base case does not converge: it is retried with the strategies of
   the solver rescue ladder (those of `runpf!` with `rescue = true`:
   alternate start, damping, settled Q limits, DC seed), each on a fresh
   copy and on the same keywords as the base solve. The first strategy
   that converges supplies the template, and the cases start from its
   solution as in case 1.
3. No rescue strategy converges either: the template is the unsolved net
   with `flatstart = true`, the batch writes one warning, and the stage
   `:warm` of every case is then a flat start. The warm active set is not
   carried over. The results of such a batch rest on a base case without a
   solution; correct the base case before reading them.

Per case, `contingency.rescue_ladder`
(an ordered subset of `(:warm, :apslf, :dc, :flat)`, default `[:warm]`)
runs one bounded `runpf!` per stage until one converges; the winning
stage is reported as `start_used`. All stages share `maxIte` and forward
the extra `runpf!` keywords; the solver-config variants
(`:settled_qlimits`, `:autodamp`) apply to the base case only.

| Ladder stage | Start values |
|---|---|
| `:warm` | the template (base-case) voltages |
| `:apslf` | an APSLF start (AnalyticLoadFlow.jl is a required dependency, so the stage is always available) |
| `:dc` | flat magnitudes with DC-projected start angles |
| `:flat` | `flatstart = true` |

Failures are reported, never thrown: a case that does not converge, that
leaves no unit in the whole network, or whose element
cannot be resolved comes back as a [`ContingencyResult`](@ref) with
`converged = false` and an `error` line; `island_count` reports the
post-outage island count either way.

- A part of the network that the outage leaves without a generating unit
  goes without supply: its branches open, its buses are cut off like the
  far bus of a radial branch below, and the rest of the network is solved.
  A static var compensator delivers no active power and is no such unit.
  When nothing but load is left behind the reference, there is no rest to
  solve; the row then has `converged = false` and reads
  `"islanded: load-only, X MW load disconnected"`, followed by the
  generating units that are out of service with it. The same holds when the
  base case itself did not solve. A static var compensator that controls the voltage
  of its bus can become the angle reference of an island whose only
  voltage-controlled unit it is
  ([Slack and External Grid Sources](slack_vs_source.md)).
- An island that keeps a generating unit takes its own reference, the bus
  of its best voltage-controlled unit, otherwise of its best generating
  unit, in the order every reference choice uses
  ([Reference priority](slack_vs_source.md#Reference-priority), then
  [`reference_candidate_rank`](@ref)); the row names the bus. The batch
  entries, the service and the Web UI solve with `auto_slack` (the
  default); `auto_slack = false` ends a case that lost the whole-network
  reference on the missing reference.
- The outage of a radial branch cuts off its far bus, or the part of the
  network behind it when that has load only. The result keeps
  four statements apart: `converged = true` says that the remaining
  network with a reference solved; the `error` line
  `"islanded: bus B cut off, X MW load disconnected, ..."` names the area
  cut off; `shed_load_mw` is the load no longer supplied; `island_count`
  is the number of electrical islands after the outage, a part of two or
  more buses without supply included. The case counts as islanded and has
  the severity of its overloads; at equal severity the printed table puts the
  larger `shed_load_mw` first. `converged = true` is no statement about supply: a case
  can converge and still leave load unsupplied. When the remaining network
  does not solve either, the row has `converged = false`, the solver message
  comes first and the area cut off with its load follows. Buses joined by closed
  links count as one node, as in the power flow: a bus that hangs on B
  through a closed link alone is cut off with B, and in service as long
  as B is.
- The service passes `power_flow.distributed_slack` to every post-outage
  solve; an outage that cuts the path of the reference unit's output can
  have a solution only with distributed slack (line 1-2 of the IEEE
  14-bus case).
- Parallel circuits sharing one name are disambiguated as
  `"<name>#<branchIdx>"`; a scenario file or block addresses components
  by SCF ids.

## [Outages on arrays](@id contingency_arrays)

One outage changes a few entries of the admittance matrix and leaves the
rest of the network as it was. A batch of four or more outages therefore
copies the solved base case once into arrays per island (admittances,
injections, setpoints, Q bands, elimination order) and solves each outage
there: it takes the admittances of the outaged branches out, runs Newton
steps from the base voltages and puts them back. The Jacobian is
factorized in 2x2 blocks, one per bus; the first step of an outage
refactorizes only the blocks that depend on the changed buses. Newton
steps, Q-limit switching and acceptance follow the rules of
[`runpf!`](@ref), so a case ends on the same iteration count and the same
voltages up to rounding.

| Solved on arrays | Solved on the working copy |
|---|---|
| branch, transformer and generator outages, events and pairs of them | an open bus link, the outage of the slack unit, patch scenarios |
| a bus or a group of buses the outage separates: with its own reference if it has a generating unit, otherwise without supply | a separated group that loses a unit with the same outage |
| Q limits with guard and lock list, warm and cold start, distributed slack | `:classic_*` Q-limit modes, merit function, trust region, start projection |
| Q(U) and P(U) units at a bus without voltage control | such a unit at a voltage-controlled bus, or with `autodamp` |
| the start stage `:warm` | the later stages of `contingency.rescue_ladder` |

The choice is made per case and changes only the run time.
`compact_outages = false` on `runContingencies!` or `runScenarios!` sends
every case to the working copy, which takes many times longer on a large
network.

## Evaluation per case

Every case is checked against the voltage band and the branch ratings of
the base case; a weight only reorders the severity ranking and never
skips a case (filter at generation time instead). Grid data carries no
outage rates, so weights are user-supplied: failure rates per 100 km and
year, or an importance rating by voltage level.

| Criterion | Keyword or config key | Result field |
|---|---|---|
| Voltage band | `vm_min_pu`, `vm_max_pu` (defaults 0.9/1.1); a bus held exactly at a limit is inside (tolerance 1e-8 pu) | `voltage_violations`; `min_vm_pu`, `max_vm_pu` over the non-isolated buses (a three-winding star point never counts) |
| Branch loading | `sn_MVA` rating (MATPOWER `RATE_A`, CGMES `ratedS`); loading is `100 · max(\|S_from\|, \|S_to\|) / sn_MVA` | `max_branch_loading_pct` (`NaN` without any rated branch); `overloads` as [`OverloadRecord`](@ref)s (name, loading, base-case loading, `delta_pct`, `s_MVA`, `sn_MVA`, worst first) |
| Severity | `severity = weight · max(0, max loading - 100)` | `severity` (`NaN` for a failed case; the table ranks by it, failures first, then by `shed_load_mw`) |
| Convergence | `maxIte`, `contingency.rescue_ladder` | `converged`, `iterations`, `start_used` |
| Islands | reference policy `matpower_like` | `island_count`, `shed_load_mw`, `error` |
| Weight | `weight` on [`ContingencyCase`](@ref) (default `1.0`); `applyContingencyWeights(cases, weights)` attaches rates in bulk, `readContingencyWeightsCSV` reads a two-column CSV | `weight`, carried into result, table and CSV |

| Case source | Call | Selection |
|---|---|---|
| in-service branches | `generateN1Branches(net; include_transformers = true)` | transformers by component type or a nonzero winding ratio; filters `min_vn_kV` (the higher endpoint counts), `min_sn_MVA`, `name_pattern` (`Regex` or substring); a three-winding transformer is one `kind = :transformer3w` case ([Three-winding transformers](@ref contingency_three_winding)) |
| generators | `generateN1Generators(net; min_pg_MW, name_pattern)` | one `kind = :gen` case per in-service generator, external-grid feed-in or synchronous machine |
| FOR001 metadata | `generateContingenciesFromFOR001(net)` | imported FOR001 contingency names; unresolvable names become failed rows |
| scenarios block or JSON | `runScenarios!` | the per-scenario `weight` of the block; a weight file applies to case-list runs only |

## [Three-winding transformers](@id contingency_three_winding)

A three-winding transformer is a star equivalent: three legs meeting in
an auxiliary star-point bus. It trips as a whole, so `generateN1Branches`
lists it as one case of kind `:transformer3w`, named after the
transformer, that opens all legs; single-winding outages need
`three_winding_legs = true`. The `n1_branches` scenario mode expands it to
one scenario with a status patch per leg. The result row lists the legs in
`elements`.

The star point is a computational node, not a bus: it never enters
`min_vm_pu`, `max_vm_pu` or `voltage_violations`, and with the transformer
out it is dropped silently (no island, no lost load). The bus tables show
it with the type `AUX`.

## [Iteration limits](@id contingency_iteration_limits)

The base case of a batch is solved with `power_flow.max_iter`, every
outage and scenario with `contingency.max_iter` (default `30`; keywords
`maxIte` and `base_maxIte` of `runContingencies!` and `runScenarios!`;
Web UI: **Outage max iterations** in the N-1 contingency box of the
Settings page). A lower outage limit keeps a large batch fast: an outage
that needs more steps ends as not converged instead of iterating on.

## [Screening](@id contingency_screening)

Screening is an approximation. One linearized Newton step from the base
case is not a full AC power flow, and it can miss effects that change the
operating point beyond the first step: PV/PQ switching, reactive limits
being reached, large voltage changes, nonlinear behaviour at high
loading, and a change in the distribution of the slack. The exclusions
below catch some of these cases; the procedure gives no general
guarantee of detecting every critical state.

With `screening_mode = :flag` (keyword on `runContingencies!` and
`runScenarios!`, or `contingency.screening.mode` for the service and the
Web UI) every non-islanding single outage is first estimated with one
Woodbury-corrected Newton step on the factorized base Jacobian; only
cases whose estimate comes close to a limit get the full solve: a voltage
within `screening.margin_pct` (default 10) percent of the band width, or
a branch whose estimated loading plus the change the outage causes on it
(at least 1 point, at most the margin) reaches 100 percent, because the
error of the estimate grows with that change. Switch screening on only
after checking, on your own network, the screening share and that the
flagged margins carry the violations (the reported `screened` count and
reason breakdown).

| Mode | Effect | Result |
|---|---|---|
| `:off` (default) | every case gets the full solve | results and CSV are the full-solve output |
| `:flag` | estimate first, full solve only for flagged cases | screened rows carry `start_used = :screen`, `screened = true` and the estimate; the CSV appends the `screened` and `screening_estimate` columns |
| `:only` | the estimates without full runs | same columns |

Always solved in full: a generator outage at a bus with regulating
generation (PV or already Q-clamped), bridge outages, slack units, and
cases whose one-step residual stays above the 0.005 pu trust gate or does
not shrink. Never screened: patch scenarios and distributed-slack
last-participant outages.

!!! details "Why it is built this way"
    A linearized step cannot see a bus-type switch: on case300 a generator
    outage left a one-step residual of 4e-13 and a bus minimum at 0.93 pu
    while the full solve dropped it to 0.87 pu, the bus having fallen to
    PQ; hence regulating generation at the outaged bus always gets the
    full solve. The 0.005 pu trust gate is the widest value of a
    calibration over five test networks and 1478 N-1 cases (margin 10) in
    which the screening produced no false negative. That is an empirical
    result for the tested networks; it does not guarantee the absence of
    false negatives on other networks or operating conditions.

## [Warm active set](@id contingency_warm_active_set)

The base case of an N-1 batch is solved with Q limits, and on a large
network many machines end clamped. Without the warm start every outage
starts from the base voltages but with the file's bus types and clamps
the same machines again (a jump of the mismatch, about twice the Newton
steps). The warm active set (`contingency.warm_active_set`, default
`true`; keyword `warm_active_set` on `runContingencies!` and
`runScenarios!`; Web UI: the checkbox in the N-1 contingency box of the
Settings page) starts every outage and scenario with the base case's
clamped machines as PQ at their limit. The active set stays free: a
machine whose voltage recovers goes back to PV, new clamps follow the
normal rules.

With reactive limits a power flow can have two valid solutions, and the
same outage solved from different starting bus types can end with a
machine clamped in one and holding its voltage in the other; the warm
start can therefore reach a different solution than the cold one, on the
measured cases the more favourable one. The cold check
(`contingency.warm_cold_check`, default `false`; keyword
`warm_cold_check`; Web UI: **Cold check of tight outages** next to the
margin field) solves a warm result whose lowest voltage comes within
`contingency.warm_cold_check_margin_pu` (default `0.02` pu) of the lower
limit, or that has an overload or a voltage violation, a second time from
the file's PV/PQ state, and the less favourable result counts (more
violations, then the lower lowest voltage, then the higher loading).

| Use | Effect |
|---|---|
| default | warm active set `true`, cold check `false` |
| applies when | the base case converged with Q limits on; otherwise one line in the run log says why not |
| result | the same where the limited solution is unique; where it is not, the warm one (with the cold check on, an outage near a limit or with a violation is checked cold) |
| an outage that does not converge from the warm state | is solved again at once from the file's PV/PQ state; `start_used` is `warm_cold` and the note says so |
| with the cold check on, an outage it judges less favourable cold | the cold result counts; `start_used` is `warm_cold_check` and the note names the warm result |

On case_ACTIVSg2000 (3206 outages) the warm start needs fewer Newton
steps per outage with the same convergence and violation list. Machines that clamped twice in early iterations get a
joint release at the converged point; one that hits its limit again stays
clamped and the group is released again without it, so both starts agree
where they used to differ. On
case300 one outage converged only from the file's state and another only
from the warm state: near the limit of solvability the start decides
which limited solution Newton reaches, and the retry above keeps every
outage the plain start solves.

## Generator outages

A generator outage removes only the unit's injection. The active-power
imbalance goes to the slack unit. With `distributed_slack_enabled = true`
it is shared over the surviving participating units in proportion to
their participation factors (it needs a surviving reference and does not
supply one). The participants' P limits do not bound the shares: with
`power_flow.distributed_slack.respect_p_limits = true` (the default) a
participant whose corrected output leaves `[minP, maxP]` gives one
warning and is counted in `distributed_slack_p_limit_violations`, but its
share is neither clamped nor redistributed. A converged case therefore
does not mean that every unit runs inside its operating limits; check them
in the results. Removing a bus's last voltage-regulating unit demotes it
to PQ. Removing the only slack is reported as `no slack bus registered`,
the N-1 answer that this unit is critical. With `auto_slack = true` the
strongest surviving generator is promoted to the slack reference: this
restores an angle reference and a unit that balances the active power,
a mechanism of the steady-state power flow, not a model of frequency
control (no droop, no primary control, no dynamics).

## [Correlated events](@id contingency_events)

Some elements trip together: two circuits on the same towers, every
branch at a faulted busbar, a whole station. Such an event is one case
with several elements, solved in one run on the same path as N-1. Five
generators build them from the topology; each returns a list of
[`ContingencyCase`](@ref)s:

| Class | Generator | Members | Name |
|---|---|---|---|
| `:double_circuit` | [`generateDoubleCircuits`](@ref) | closed branches with the same two endpoints | `DC <bus>-<bus>` |
| `:busbar` | [`generateBusbarEvents`](@ref) | one bus: its closed branches and its closed couplers; the other sections of the station stay | `BB <bus>` |
| `:substation` | [`generateSubstationEvents`](@ref) | a station (buses joined by closed links): every closed branch at any of its buses | `SUB <bus>` |
| `:link` | [`generateLinkOutages`](@ref) | one closed coupler | the link name |
| `:name_group` | [`generateNameGroups`](@ref) | branches whose file names differ only in a circuit number (`_1`, `_2`), with the same voltage and the same endpoint stations | `NG <stem>` |

[`generateCorrelatedEvents`](@ref) runs the selected classes and keeps
every member set once, as the first class in the order of the table
(double circuit, name group, busbar, station, link): a double circuit that
is also a name group stays a double circuit, a station with one bus is a
busbar event. Events with more than `max_members` elements are skipped; an
event of one branch is no event (that is the N-1 case). The legs of a
three-winding transformer are never members.

A busbar or station event opens branches and couplers only. Loads, units
and shunts at the buses stay in the model; the run reports what the event
cuts off (`shed_load_mw`, stranded units, or an island with its own
reference), as for a radial outage. Opening a coupler splits the station:
the two sections run as separate buses.

Name groups need the file names of an SCF case. For every other format
`generateNameGroups` returns an empty list.

```julia
case = read_scf_json(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case60.scf.json"))
net = build_net(case)
names = contingency_names(net, case)                 # the file names
cases = vcat(generateN1Branches(net; names = names),
             generateCorrelatedEvents(net; names = names, busbars = true, links = true, name_groups = true))
results = runContingencies!(net, cases; names = names)
```

The service adds the events to a branch N-1 of an SCF case (the
`n1_all` and `n1_branches` sources and the branch outage run) when
`contingency.events.enabled` is set; the class switches and the size limit
are the other `contingency.events.*` keys
([Configuration](configuration.md)). A generator-only run and the other
formats run plain N-1, and `run.log` says why. A scenarios block asks for
events with its `events` key ([Sparlectra Case Format](scf.md)).
Scenarios, and with them the events, are a feature of the SCF case: a
conversion to MATPOWER, CGMES or PowSyBl does not carry them.

## [N-2 pairs](@id contingency_pairs)

[`generateBranchPairs`](@ref) lists every unordered pair of closed branches
as a case of kind `:pair`, named `P <a> + <b>`. The count grows with the
square of the branch count: 75 branches give 2775 pairs, 217 give 23436.
More than `max_pairs` pairs (default 50000) throw before anything is
solved; the run never truncates silently. In the service,
`contingency.pairs.enabled` adds the pairs to a branch N-1 of an SCF case;
a pair with the same member set as an event is listed once, as the event.

A rule that skips pairs which cannot be harmful would make this usable on
larger networks. None ships: the candidates tested so far missed harmful
pairs on the shipped demo cases, so `contingency.pairs.rule` knows `all`
only, and no pair is dropped, the critical ones included. A pair known to
be critical can also be kept as a case of its own without the full pair
list: a [`ContingencyCase`](@ref) of kind `:pair` with both branches,
passed with the N-1 cases, is solved in every run.

## [Remedial actions](@id contingency_remedial)

Some outages violate a limit, and the control centre can act: switch a line or
a coupler, move a tap, shift generation, take off load. You list these actions.
Sparlectra tries them after every outage that violates a limit and names the
smallest one that helps.

![One outage in sp_case5, without and with an action](assets/remedial_action.svg)

### In the Web UI

The demo case `sp_case5` brings the action of the picture.

1. Choose `sp_case5.scf.json` on the page **Case**.
2. Press **Scenarios** on the page **Runs**.
3. The result page has a table **Remedial actions**: loading, voltage and
   violations without and with the chosen action. `remedial_actions.csv` has a
   row for every outage, `run.log` every trial.

For your own case write the actions into the
[scenarios block](scf.md) of the case file:

```json
"scenarios": {
  "mode": "n1_all",
  "actions": [
    {"name": "half the load at Lindhof_20",
     "ops": [{"op": "scale", "target": "load", "id": 13, "factor": 0.5}]}
  ]
}
```

With `n1_all` they are tried on every single outage, with `explicit` on the
scenarios of the block. The button **Contingency (N-1)** does not use them.

An action is a name and one or more operations, written like those of a
scenario. The `id` is the one in `data`, the names stand in
`sparlectra.extra`.

| Action | `target` | Operation |
|:---|:---|:---|
| open or close a line, a transformer, a coupler | `branch`, `transformer`, `link` | `status` with `value` 0 or 1 |
| move a tap | `transformer` | `set`, `field` `tap_pos` |
| shift generation | `generator` | `set`, `field` `p` |
| change a voltage setpoint | `generator`, `external_grid` | `set`, `field` `vm_pu` |
| take off load | `load` | `scale` with `factor` (P and Q), or `set`, `field` `p` (P only) |

Here `p` is in MW, not in W as in `data`. `tap_pos` is the position to go to,
not the number of steps.

### In Julia

`sp_case60` has no actions in its file, here they stand in the code:

```julia
using Sparlectra, Sparlectra.Batch

case = read_scf_json(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case60.scf.json"))
net = build_net(case)
index = ScenarioIndex(case)

tap = component_id(index, "Waldhof_110_20")   # the id by the name in the case file
# load 142 is the one at Ostdorf_110; its name occurs eight times
actions = [
  RemedialAction("half the load at Ostdorf", [PatchOp(op = :scale, target = :load, id = 142, factor = 0.5)]),
  RemedialAction("tap at Waldhof", [PatchOp(op = :set, target = :transformer, id = tap, field = :tap_pos, value = 6.0)]),
]
results = runRemedialActions(net, ScenarioSet(mode = :n1_all); index = index, actions = actions)
printRemedialActions(results)                  # trials = true shows every trial
writeRemedialActionsCSV("remedial_actions.csv", results)
```

Four of the 85 outages violate a limit:

| Outage | Without action | Action | With action |
|:---|:---|:---|:---|
| Ostdorf_Westtal | 0.814 pu, 20 violations | half the load at Ostdorf | 0.939 pu, none |
| Westtal_Nordsee | 0.871 pu, 7 violations | tap at Waldhof | 0.913 pu, none |
| Nordsee_Waldhof | 0.871 pu, 7 violations | tap at Waldhof | 0.913 pu, none |
| Gen_110#4 | no solution | none helps | |

A case file with actions of its own needs no list:
`runRemedialActions(net, scf_case_scenarios(case); index = index)`.

The [workshop on remedial actions](https://welthulk.github.io/Sparlectra.jl/generated/workshop_remedial_actions/)
goes on from here, with redispatch between two units among the examples.

### How the choice is made

An action helps when the power flow with outage and action converges, nothing
is overloaded, every voltage is in the band and its switching cuts off no
further load or generating unit. Of these the smallest is chosen:

1. less changed load,
2. then less changed generation,
3. then fewer other operations (lines, couplers, taps, voltage setpoints),
4. then the order of the list.

Good to know:

- Nothing is optimised. Only your list is tried, one action at a time, with
  your values. Two measures together are one action with both operations.
- The tap range and the MW limits of units are not checked. Write only what
  the equipment can do.
- Every trial is a full power flow: violated outages times actions.
- The slack covers the difference when an action changes generation. To shift
  power, name both units.
- An action on an element that is out or cut off is not tried.
- Load that the outage itself cuts off is no violation; see `shed_load_mw`.
- When nothing helps, the status is `:not_remedied`. The action that comes
  closest is named, or none if no action improves the case.
- Clear the base case first. A limit it violates is violated after most outages
  too.

## [Display names](@id contingency_names)

Contingency output names elements by [`contingency_names`](@ref): for an
SCF case the file names (`sparlectra.extra[<id>].name`), for every other
case the component names of the network: the ids of the file for an IIDM
case, mostly generated names for the other formats. A name shared by several elements
(parallel circuits, two legs named alike) carries `#<index>`. The case
names, the `elements` of a row, the overloaded branches, the report and the
Web UI table use these names; the network's own component names are not
changed, so the power flow, state estimation and every export keep the
generated names. A weight file saved under the generated names before
0.40.0 still applies: the run maps the old names to the cases and says so
in `run.log`, and the weights editor writes the file names.

## Reporting

| Output | Call | Content |
|---|---|---|
| table | `printContingencyResults` | fixed-width, severity ranked by default, `sort_by = :none` for input order |
| CSV | `writeContingencyResultsCSV` | input order: `name`, `kind`, `elements` (joined by `\|`), weight, convergence, voltages, loading, severity, overloads, voltage violations, islands, shed load, error |
| summary | `buildContingencyReport(results)`, `printContingencyReport` | a [`ContingencyReport`](@ref): counts by outcome (converged, islanded, non-converged, with overload, with voltage violation) and by kind, total and worst load shed, the worst branch loading, the worst weighted severity, and the branches overloaded by the most contingencies |

The structured fields (`overloads::Vector{OverloadRecord}` with base and
delta, `shed_load_mw`, `severity`) let a consumer rank and total without
parsing message strings.

## [Injection batch](@id contingency_injection_batch)

[`runInjectionBatch`](@ref) solves many power flows of one network that
differ only in the load: N scenarios, each with a load factor per bus
([`InjectionScenarios`](@ref)). [`random_load_scenarios`](@ref) draws the
factors uniformly from a band around 1 with a seed; [`load_ramp_scenarios`](@ref)
gives one factor for all buses that rises over N steps, a stand-in for a
day profile of 96 quarter hours. Every scenario starts from the start
iterate of the net, or with `start = :base` from the solved base case (flat
start and start helpers off, as in the QSTS steps; the base case is solved
on the CPU for both backends); the net itself is not changed.

```julia
net = importSCF("data/scf/sp_case60.scf.json")
sc = random_load_scenarios(net, 32; band = 0.2, seed = 1)
r = runInjectionBatch(net, sc)
count(r.converged), r.iterations, r.qlimit_violations
```

The batch runs with Q limits off and without the rescue ladder: a scenario
that does not converge is reported, not retried. Each scenario reports
how many PV buses would leave their reactive limits by more than
`qlimit_tol_pu` (default `1e-4` pu), so a caller can rerun those with the
limits on.

On the CPU (`backend = :cpu`) every scenario is a `runpf!` on a working
copy of the net, reset to the net after each scenario. On networks from
1000 buses (pool running or batch large enough, see
[Batches in worker processes](@ref parallel_execution_processes)) the
scenarios run in worker processes of the batch pool, one working copy per
worker, each worker taking the next scenario when it is free; otherwise the copies are reused within a chunk and the chunks run
on Julia threads (`executor` and `max_processes`, `runtime.parallel`, the
`parallel_*` keywords, see [Batches in worker processes](@ref parallel_execution_processes)).
BLAS runs with one thread inside the batch (`blas_threads`), in the main
process and in every worker. The result of a scenario is the same on
every executor and equals the single `runpf!` with the same loads and
configuration bit for bit if that `runpf!` also runs with BLAS at one
thread. With more BLAS threads UMFPACK can round differently, and on
larger networks the single `runpf!` then differs from the batch in the
last bits. With `power_flow.power_mode` on, every working copy solves the
base case once before its first scenario and keeps its Ybus and LU
analysis across its scenarios (a chunk on threads, all scenarios of a
worker process); every copy starts without the power-mode cache of the
net.

On the GPU (`backend = :gpu`, after `using CUDA, CUDSS`) the Ybus, the
Jacobian pattern and one cuDSS analysis are built once, and all scenarios
iterate side by side in device memory. `gpu_strategy = :sequential`
(default) refactorizes and solves the scenarios one after another with
the one analysis in cuDSS's deterministic mode, so a repeated batch gives
the same bits. `:nonuniform` and `:uniform` use the cuDSS batch modes; the
uniform batch exists only in the non-deterministic mode in cuDSS 1.0.0 and
skips the converged scenarios unless `gpu_uniform_mask = false`. The
precision follows `power_flow.compute_backend.gpu_precision`.
`gpu_two_phase` runs the scenarios in two phases instead: Float32 on the
device down to a mismatch of `gpu_switch_mismatch` (default `1e-5`) or
until the steps stall, then Float64 steps with the last Float32 LU
(`:g5`; `:g5r` refactorizes or goes to Float64 when a step reduces the
mismatch by less than half) or a Float64 Newton on the CPU (`:g6`).
A network the GPU path does not cover (links, more than one island,
Q(U) or P(U) controllers with a voltage-dependent characteristic,
distributed slack, damping or start helpers), or a device error such as
running out of GPU memory, runs the batch on the CPU, and the result's
`note` names the reason. With `power_flow.compute_backend.gpu_fallback_to_cpu
= false` a refusal throws and a device error is passed on.

## Web UI

**Contingency (N-1)** runs the batch on the loaded case (outage kind,
N-1 list, screening, weights editor), writes `contingency_n1.csv` and a
`run.log` report, and names a generator outage that removes the only
slack in its summary (rerun with `auto_slack = true`). For a case file
with a scenarios block, **Scenarios** runs that block alone and tries its
[remedial actions](@ref contingency_remedial). Controls:
[Scenarios and N-1](webui_reference.md#Scenarios-and-N-1).

## API

The contingency types and functions are documented on the
[Contingency reference page](reference_contingency.md).
