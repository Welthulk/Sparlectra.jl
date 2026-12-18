# SparlectraOnline

Running state estimation with [Sparlectra.jl](https://github.com/Welthulk/Sparlectra.jl):
measurement snapshots arrive one after the other, and each is estimated with
the weighted least squares of Sparlectra, started from the estimate of the
snapshot before. The first snapshot starts flat.

The package knows no transport or protocol: the caller hands over the values
of each snapshot, from a file, a database or a telemetry link.

## Installation

SparlectraOnline is not registered. It lives in the repository of Sparlectra and is
installed from there:

```julia
using Pkg
Pkg.add(url = "https://github.com/Welthulk/Sparlectra.jl", subdir = "lib/SparlectraOnline")
```

## Example

```julia
using Sparlectra, SparlectraOnline

case = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")
pf = importSCF(case)
runpf!(pf, 30, 1e-8, 0)
template = generateMeasurementsFromPF(pf; noise = false)   # the measurement set

est = OnlineEstimator(importSCF(case))
for k in 1:3
  values = [m.value for m in generateMeasurementsFromPF(pf; noise = true)]   # stands in for the telemetry
  s = update!(est, snapshot(template, values))
  println("step ", s.step, ": converged ", s.converged, ", J = ", round(s.objectiveJ; digits = 2), " (dof ", s.dof, ")")
end
```

`snapshot(template, values)` puts the values of one snapshot into a fixed
measurement set; a meter without a value (`NaN`) is inactive for that
snapshot. `update!` returns an `OnlineStep` with convergence, J, degrees of
freedom, the chi-square check, the start and the bus voltages.
`run_online(net, snapshots)` estimates a whole sequence. The options of the
estimation (bad data, tap estimation, observability) are those of Sparlectra,
passed as `config` in the form of its configuration file.

## License

GNU Affero General Public License v3.0 or later, see [LICENSE](LICENSE).
