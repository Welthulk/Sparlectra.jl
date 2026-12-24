# SparlectraBatch

Batch studies on a [Sparlectra.jl](https://github.com/Welthulk/Sparlectra.jl)
network: N-1 and N-2 contingency analysis, correlated outage events,
scenarios, injection batches and the result tables of quasi-static time
series (QSTS).

Since Sparlectra 2.0 this code lives in the submodule `Sparlectra.Batch`.
SparlectraBatch exports its API unchanged and adds `run_n1` and `run_n2`,
the N-1 and the N-2 study in one call. The code moves into this package in
a later release; the names stay the same, so a study written against
SparlectraBatch keeps working.

## Installation

```julia
using Pkg
Pkg.add(["Sparlectra", "SparlectraBatch"])
```

It needs Julia 1.12 or newer and Sparlectra 2.0 or 2.1. The examples load both
packages, so both go into the environment.

## Example

An N-1 and an N-2 study on a case that ships with Sparlectra:

```julia
using Sparlectra, SparlectraBatch

case = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")

n1 = run_n1(case)
printContingencyReport(stdout, n1.report)

n2 = run_n2(case)
printContingencyReport(stdout, n2.report)
```

`run_n1` and `run_n2` take a case file or a `Net`. The N-1 cases are all
in-service branches (`generateN1Branches`), the N-2 cases all pairs of
closed branches (`generateBranchPairs`); both are evaluated with
`runContingencies!`.

A scenario set on the same case, and the day series that ships with
Sparlectra as a QSTS run with its metrics:

```julia
using Sparlectra, SparlectraBatch

case = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")
net = importSCF(case)
index = ScenarioIndex(read_scf_json(case))
scenarios = runScenarios!(net, ScenarioSet(mode = :n1_branches); index = index)
println(count(s -> s.converged, scenarios), " of ", length(scenarios), " scenarios converged")

data = joinpath(pkgdir(Sparlectra), "data", "qsts")
series = read_scf_series(joinpath(data, "sp_case14_day.qsts.zip"))
config = load_sparlectra_config(joinpath(data, "sp_case14_day.control.yaml");
  overrides = Dict("qsts" => Dict("mode" => "sequential")))
day = runQsts(series; config = config)
metrics = qstsMetrics(day)
println(length(day.steps), " steps, ", length(metrics.metric), " metric rows")
```

For other case lists (generators, double circuits, busbar events) use the
generators with `runContingencies!` directly. The pages
[Contingency analysis](https://welthulk.github.io/Sparlectra.jl/contingency/)
and [QSTS](https://welthulk.github.io/Sparlectra.jl/qsts/) of the Sparlectra
documentation describe them.

## Sponsoring

The work on this package can be supported through
[GitHub Sponsors](https://github.com/sponsors/Welthulk).

## License

GNU Affero General Public License v3.0 or later, see [LICENSE](LICENSE).
Other licence terms are available on request. Sparlectra itself stays under
the Apache License 2.0.
