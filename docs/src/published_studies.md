# Published Studies

Two studies with Sparlectra are published with their scripts, input data or
download scripts, and result files, so every number can be computed again.

| Study | Question | Sparlectra | Repository | Article |
|---|---|---|---|---|
| PV/PQ switching | Does the Q-limit strategy change the solution? | 0.60.0 | [pvpq-study](https://github.com/Welthulk/pvpq-study) | LinkedIn, October 2026 |
| Batches and GPU | What makes many power flows fast on one workstation? | 1.3.0 | [sparlectra-batch-study](https://github.com/Welthulk/sparlectra-batch-study) | LinkedIn, November 2026 (German) |

The results belong to the version named in the table.

## PV/PQ switching: converged does not mean admissible

The study solves the same networks with three Q-limit strategies, from the
same start and with the same tolerance, and checks every solution for
admissibility: at the upper Q limit the voltage must be at or below its set
point, at the lower limit at or above it.

![Bus voltages of a 14 bus network, solved with three Q-limit strategies](assets/study_pvpq_voltages.png)

- On this 14 bus network the three strategies end on three different
  solutions. Only the one of the active set is admissible.
- On two other networks all three reach the same solution.
- With a narrow Q band the two classic strategies leave a machine above its
  upper limit. A Q hysteresis of 0 avoids that.
- With a Q(U) droop or a soft PV characteristic at every machine the strategy
  no longer matters. The solution then depends on the slope and the start
  value, and it can be voltage unstable.

One of the networks is `sp_case60` as it was in 0.60.0. Since 2.3.0 the case
has one more line, so a repeat needs the version of the table.

How Sparlectra treats the limits:
[Q-limits in power flow](q_limit_switching_strategy.md).

## Batches of power flows: processes, threads and a GPU

The study measures batches of load scenarios on networks from 1354 to 70 000
buses.

- Worker processes are faster than threads on every network of that range.
  The threads wait for each other at the memory lock of OpenBLAS inside the
  sparse factorization.
- Below about 1000 buses threads are the better choice: handing a scenario to
  a process takes about as long as solving it.
- The GPU is faster than the processes from about 3000 buses on.
- GPU and CPU give the same results up to rounding.

All of it was measured on one machine and with load scenarios only.

The run times and the machine are in the
[article](https://github.com/Welthulk/sparlectra-batch-study/blob/main/article/article.md).
Sparlectra picks threads or processes by a rule taken from this study, see
[Parallel Execution](parallel_execution.md).
