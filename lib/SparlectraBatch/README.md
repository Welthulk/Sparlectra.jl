# SparlectraBatch

Batch studies on a [Sparlectra.jl](https://github.com/Welthulk/Sparlectra.jl)
network: N-1 and N-2 contingency analysis, correlated outage events,
scenarios, injection batches and the result tables of quasi-static time
series (QSTS).

In Sparlectra 2.0 this code still lives in the submodule `Sparlectra.Batch`.
SparlectraBatch exports its API unchanged and adds `run_n1`, the N-1 study in
one call. The code moves into this package in a later release; the names
stay the same, so a study written against SparlectraBatch keeps working.

## Installation

SparlectraBatch is not registered. It lives in the repository of Sparlectra and is
installed from there:

```julia
using Pkg
Pkg.add(url = "https://github.com/Welthulk/Sparlectra.jl", subdir = "lib/SparlectraBatch")
```

## Example

```julia
using Sparlectra, SparlectraBatch

case = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")
r = run_n1(case)
printContingencyReport(stdout, r.report)
```

`run_n1` takes a case file or a `Net`; the cases are all in-service branches
(`generateN1Branches`), evaluated with `runContingencies!`. For other case
lists (generators, double circuits, busbar events, N-2 pairs) and for
scenarios use the generators and `runContingencies!` or `runScenarios!`
directly. See the documentation of Sparlectra.

## License

Apache License 2.0, see [LICENSE](LICENSE).
