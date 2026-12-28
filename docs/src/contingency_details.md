# How N-1 Is Solved

Background to the [N-1 analysis](contingency.md). You do not need this page to
use it.

`Sparlectra.Batch` holds the N-1 functions since 2.0.0. The package
SparlectraBatch exports the same names; the code moves there later.

## Where the outages start

![Where the outages of a batch start](assets/n1_start.svg)

Each outage then runs through `contingency.rescue_ladder` until one start
converges; `start_used` names it. The default is `[:warm]` alone.

| Start | Values |
|:---|:---|
| `:warm` | voltages of the base case |
| `:apslf` | an APSLF solution |
| `:dc` | flat magnitudes, angles of the DC power flow |
| `:flat` | flat start |

An outage never throws. When it has no solution or an element is not found, the
row has `converged = false` and says why in `error`.

## [Outages on arrays](@id contingency_arrays)

An outage changes a few entries of the admittance matrix. From four outages on,
the solved base case is therefore copied once into arrays, and every outage is
solved there: take the admittances out, iterate from the base voltages, put
them back. The Jacobian is factorized in 2x2 blocks, the first step renews only
the blocks that depend on the changed buses. Rules and results are those of
[`runpf!`](@ref), up to rounding.

| On arrays | On a copy of the network |
|:---|:---|
| branches, transformers, units, events, pairs | opening a coupler, the slack unit, scenarios with changed values |
| a part that is cut off, with or without its own reference | a cut-off part that loses a unit with the same outage |
| Q limits, distributed slack, warm and cold start | `:classic_*` Q limit modes, merit function, trust region, start projection |
| Q(U) and P(U) units at a bus without voltage control | a network with such a unit at a voltage-controlled bus, or with `autodamp` |
| the start `:warm` | the other starts |

`compact_outages = false` solves everything on the copy, which takes many times
longer on a large network.

## Threads and processes

A batch of outages on arrays runs on threads. Any other batch runs in worker
processes from 1000 buses on, when the pool is running or the batch is worth its start, otherwise on
threads ([Batches in worker processes](@ref parallel_execution_processes)). The
results come in the order of the list and are bitwise those of a serial run.
Keys: `runtime.parallel.*`, or the `parallel_*` keywords and `executor`.

## Parts without supply

- A part is supplied when it has two or more buses and a generating unit. A
  static var compensator counts only when it controls the voltage.
- The reference of a separated part is the bus of its best voltage-controlled
  unit, otherwise of its best unit
  ([order](slack_vs_source.md#Reference-priority)). The row names the bus.
- `error` names what is cut off, for example
  `"islanded: bus B cut off, 3.0 MW load disconnected"`, and the units that go
  with it.
- `island_count` counts the parts after the outage, those without supply of two
  or more buses included.
- Buses joined by closed couplers count as one.
- A branch takes its own charging with it, also the shunt part that a MATPOWER
  file recorded for it.

## [Units and slack](@id contingency_generators)

The outage of a unit removes its injection. The slack delivers the difference.
With `distributed_slack_enabled = true` the participating units share it by
their factors. Their P limits are reported, not enforced: a unit beyond its
limit gives a warning, the result row does not show it.

- A bus that loses its last voltage-controlling unit becomes PQ.
- When the only slack fails, the strongest remaining unit takes over with
  `auto_slack = true`, the default of the batch and fixed in the Web UI.
  Otherwise the row reads `no slack bus registered`.
- This is a steady state. Droop, primary control and dynamics are not modelled.

## [Three-winding transformers](@id contingency_three_winding)

A three-winding transformer is a star of three legs around an auxiliary bus. It
is one outage of kind `:transformer3w` that opens all legs;
`three_winding_legs = true` adds the legs one by one. The auxiliary bus counts
neither for the voltages nor as an island.

## [Screening](@id contingency_screening_details)

The estimate is one Newton step on the factorized base Jacobian, corrected for
the outage (Woodbury). It does not exist for an outage that splits the network,
the slack unit, a coupler, a three-winding transformer, and in networks with
Q(U) or P(U) units. These are solved in full.

With `:flag` these are solved in full too:

- a unit at a bus already at its Q limit, or where a second unit controls the
  voltage,
- an outage whose first step leaves more than 0.005 pu mismatch or does not
  reduce it,
- scenarios with changed values, and with distributed slack the outage of the
  last participating unit.

The 0.005 pu come from 1478 outages on five test networks without a missed
violation. Other networks can behave differently.

The CSV gets the columns `screened` and `screening_estimate`.

## [Warm active set](@id contingency_warm_details)

- It applies when the base case converged with Q limits. Otherwise a line in
  `run.log` says why not.
- An outage that does not converge from it is solved again at once from the bus
  types of the file (`start_used = warm_cold`).
- The cold check (`contingency.warm_cold_check`, off) covers outages with a
  violation or with the lowest voltage less than
  `contingency.warm_cold_check_margin_pu` (0.02 pu) above the limit. When the
  second result is worse, it counts (`warm_cold_check`), and the note names the
  first one. Worse means more violations, then the lower voltage, then the
  higher loading.

## [Names](@id contingency_names)

[`contingency_names`](@ref) takes the names of an SCF file, for IIDM the ids, for
the other formats the names in the network, which are mostly generated. The
network itself keeps its names. A weight file with the generated names of a
version before 0.40.0 still works; `run.log` says so.
