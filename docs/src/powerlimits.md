# Reactive Power Limits (Q-Limits) and PV→PQ Switching

Symbols and units follow the [Notation](notation.md) page.

A PV bus that violates its reactive limits becomes a PQ bus during the
Newton-Raphson iteration (PV→PQ switching); events are logged, and
hysteresis and a cooldown period allow switching back.

## Data Structures in `Net`

The Q-limit state lives on the network:

| field | meaning |
|---|---|
| `qmin_pu`, `qmax_pu` | per-bus limits in p.u. of the total generator Q, aggregated by `buildQLimits!` (or set with `setQLimits!`) before the power flow. On a bus with a regulating or reference unit: the `qMin`/`qMax` of its regulating and reference units summed (a missing limit makes that end unbounded), plus the fixed Q of every other unit at both ends, for a Q(U) unit its Q at the held voltage (such a unit does not widen the band, whatever its own limits). On a bus without one: the sum of all its units' limits. |
| `q_hyst_pu`, `cooldown_iters` | hysteresis band in p.u. and minimum iterations between PV/PQ state changes |
| `reenable_v_hyst_pu`, `final_q_accept_pu` | voltage margin of the PQ→PV release and size bound of the final check |
| `qLimitLog`, `qLimitEvents` | chronological `QLimitEvent` records and the last side (`:min` or `:max`) per bus |

## Pre-run Q-limit Preview in MVAr

`verbose > 0` prints the PV limits in MVAr (via `baseMVA`) before the
Newton loop, all rows with `verbose > 1`: a check that catches pu/MVAr
mixups early.

## Logging Q-Limit Hits and Releases

```julia
Base.@kwdef struct QLimitEvent
  iter::Int
  bus::Int
  side::Symbol         # :min | :max
  kind::Symbol = :hit  # :group_hit when a member of a jointly released group hits its
                       # limit again, :group_revert when another member returns with it,
                       # :release for a PQ->PV release (side = the limit the bus was clamped at)
end
```

* `logQLimitHit!(net, iter, bus, side)`: appends a `QLimitEvent` to
  `net.qLimitLog` and sets `net.qLimitEvents[bus] = side`.
* PQ->PV releases of the active set are logged with `kind = :release`; a
  reader that wants the hits only filters on `kind`. `:group_hit` and
  `:group_revert` are PV->PQ switches but not hits: they do not count
  towards `guard.max_switches`.
* `lastQLimitIter(net, bus)`: last iteration in which `bus` hit a limit.
* `resetQLimitLog!(net)`: clears both.
* `pv_hit_q_limit(net, ["B3", "B10"])`: `true` if any listed bus appears
  in `net.qLimitEvents` (for tests).
* `printQLimitLog(net; sort_by = :iter, io = stdout)`: the events as a
  table.

## Conceptual Algorithm

In every Newton-Raphson iteration of the rectangular solver:

1. **Solve one NR step**; obtain the voltages `V` and bus powers
   `S = P + jQ`.
2. **Compute the generator Q** per PV bus: $Q_b^{gen}$, the net injection
   plus the bus load, is the total generator Q of the bus, the sum over its
   units.
3. **Check the limits**: $Q_b^{gen}$ is compared with the aggregated bus
   limits $Q_{min,b}$, $Q_{max,b}$ (`net.qmin_pu`, `net.qmax_pu`, see the
   table above). The overshoot is $d_b = Q_b^{gen} - Q_{max,b}$ above the
   band or $d_b = Q_{min,b} - Q_b^{gen}$ below it. Two thresholds decide
   when the bus switches:

   - the hysteresis margin $h_Q$ (`power_flow.qlimits.hysteresis_pu`,
     default `0.01` pu; `0` is the plain limit test), in every violation
     mode;
   - the guard threshold
     $\varepsilon_b = (p_{guard}/100) \, (Q_{max,b} - Q_{min,b})$ with
     $p_{guard}$ = `guard.violation_threshold_pct` (default `1`), only
     under `power_flow.qlimits.guard.violation_mode: lock_pq`.

   The switching criterion depends on the violation mode:

   ```math
   \text{delayed switch:} \quad d_b > h_Q, \qquad
   \text{lock pq (default):} \quad d_b > \min(h_Q, \varepsilon_b)
   ```

   Under `lock_pq` the bus switches on whichever threshold it crosses
   first: with the defaults the guard threshold for a band narrower than
   1 pu (100 MVAr on a 100 MVA base), the hysteresis margin for a wider
   one. A zero band switches on any overshoot; a band with one infinite
   limit has no finite $\varepsilon_b$ and switches on $h_Q$ only. Under
   `delayed_switch` only the hysteresis band counts.

4. **Clamp the bus and switch its type**: the total generator Q of the bus
   is fixed at the violated aggregated limit, $Q_b^{gen} := Q_{min,b}$ or
   $Q_b^{gen} := Q_{max,b}$. The specified injection of the bus becomes
   that value minus the bus load, its entry in the solver's `bus_types`
   becomes `:PQ`, and the hit is logged (`logQLimitHit!`). No single unit
   is set to the bus limit. The bus value is split over the units only when
   the results are written (`distribute_bus_generation!`): a unit with a
   Q(U) characteristic keeps its characteristic value, the others start
   from their scheduled Q clipped to their own `minQ`/`maxQ`, and the
   remaining difference to the bus value is spread in equal steps over the
   units that still have room, each clipped to its own limits. This split
   does not tell regulating from non-regulating units, so a unit without
   voltage control can receive a share beyond its schedule while a
   regulating unit stays below its own limit.

   From the next iteration on the residual of the bus switches from
   `(ΔP, ΔV)` to `(ΔP, ΔQ)` ([Solver Guide](solver.md)).

5. **PV→PQ→PV re-enable**, only with `net.q_hyst_pu > 0` or
   `net.cooldown_iters > 0` (both at zero disables switching back). In the
   active-set step a bus clamped at Qmax is released when
   `Vm > Vset + reenable_v_hyst_pu`, one clamped at Qmin when
   `Vm < Vset - reenable_v_hyst_pu` (`power_flow.qlimits.reenable_v_hyst_pu`,
   default `1e-4` pu): a machine at Qmax whose voltage sits above its
   setpoint needs less than Qmax to hold it (the back-off rule of Sundaresh
   and Rao, Sadhana 40(4), 2015). Callers that pass no voltages fall back to
   the Q band test

   ```math
   Qmin_b + q_\mathrm{hyst} < Q_b < Qmax_b - q_\mathrm{hyst}
   ```

   In both cases enough iterations must have passed since the last hit:

   ```math
   \text{iter} - \text{lastQLimitIter}(b) \ge \text{cooldown\_iters}
   ```

   Cooldown and the one-retry guard apply: a machine flipping between the
   clamp and the voltage constraint is held after its first retry. At the
   converged point the machines held this way whose voltage is on the
   release side are released together. A machine of the group that hits its
   limit again stays clamped for the rest of the solve; the others go back
   to their limits with it and are released again, without it, at the next
   converged point. A solve allows at most five such failed rounds, in bus
   order; after that the remaining machines stay clamped.
   A machine with a narrow Q band (below `guard.min_q_range_pu` under
   `guard.narrow_range_mode: lock_pq`) is released by the same voltage
   rule, but only at a converged point. Such a band is crossed by small
   voltage changes, so the voltage of an unsettled iterate would release
   and clamp it in turn; the converged voltage is the one the clamp must
   agree with. After that release the one-retry guard and the group
   release apply to it as to every other machine.
   [`examples/powerflow/example_qlimit_reenable_voltage_rule.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/powerflow/example_qlimit_reenable_voltage_rule.jl) shows the
   difference on the Zeng/Chiang 14-bus case.

6. **Repeat** with the updated bus types and Q values.

7. **Final check, the same for every enforcement mode.** After the solve
   the overshoot `d = Q - Qmax` (or `Qmin - Q`, in pu) of every PV bus is
   judged by its size, not by the number of buses:

   | class | condition | status | run |
   |---|---|---|---|
   | in order | `d <= hysteresis_pu` | `ok` (`within_hysteresis` when `d > tol`) | accepted |
   | bounded | `hysteresis_pu < d <= final_q_accept_pu` | `bounded_q_limit_violation` | accepted, warning with bus, `d` in pu and MVAr |
   | violation | `d > final_q_accept_pu` | `remaining_pv_q_limit_violations` | not accepted |

   `power_flow.qlimits.final_q_accept_pu` (default `auto`, twice
   `hysteresis_pu`; an explicit value must be `>= hysteresis_pu`) bounds
   what is still accepted; both at zero make the check strict. The
   count-based guard keys (`guard.accept_bounded_violations`,
   `guard.max_remaining_violations`) are not part of this classification.
   The check writes one line per bus (side, Q, limit, `d` in pu and MVAr,
   class) into the Q-limit block of the text report, `run.log`, the run
   metadata (`final_q_check_status`, with `qlimits_disabled` when Q-limit
   handling is off and `not_evaluated` without a converged solution,
   `final_q_check_buses`, `final_q_check_max_dev_pu`) and the Web UI result
   page, next to the voltage-side Q-V characteristic check.

## Alternative to immediate PV→PQ switching: `qlimit_mode = :adjust_vset`

```julia
runpf!(net, 40, 1e-8, 1; qlimit_mode = :adjust_vset)
```

When a PV bus reaches a limit, its voltage setpoint (`vm_pu`) is first
moved in steps of `vstep_pu` before the bus becomes PQ, which avoids a
switch where a small voltage correction keeps Q inside the limits. The
regulating generator or prosumer at the bus (one controller definition per
bus) provides `vstep_pu` and optionally `tap_steps_down` / `tap_steps_up`
(maximum number of adjustments). Without a valid controller, or once the
step limits are exhausted, standard PV→PQ switching applies. Rectangular
solver only; the default is `:switch_to_pq`.
