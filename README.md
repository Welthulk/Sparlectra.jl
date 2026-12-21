# Sparlectra.jl

> **Note on version 2.0:** Sparlectra 2.0 is split into packages: the core `Sparlectra`,
> the formats `SparlectraAdapters` (MATPOWER, CGMES, PowSyBl, DTF), the Web UI
> `SparlectraApp` and `SparlectraWorkshops`. All four are registered; the section
> Installation below names the one to add. Changes for 1.x users:
> [Moving from 1.x to 2.0](docs/src/migration_2_0.md).

Power-system analysis in Julia: AC and DC power flow, quasi-static time series, WLS state estimation with tap estimation, IEC 60909 short circuit, scenarios and N-1 contingency; import of CGMES, MATPOWER, PowSyBl IIDM, DTF and SCF, export of CGMES, MATPOWER and SCF.

[![Documentation](https://github.com/Welthulk/Sparlectra.jl/actions/workflows/jekyll-gh-pages.yml/badge.svg)](https://welthulk.github.io/Sparlectra.jl/)
[![Version](https://img.shields.io/badge/dynamic/toml?url=https%3A%2F%2Fraw.githubusercontent.com%2FWelthulk%2FSparlectra.jl%2Fmain%2FProject.toml&query=%24.version&label=version&prefix=v&color=blue)](https://github.com/Welthulk/Sparlectra.jl/blob/main/Project.toml)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)
[![Julia](https://img.shields.io/badge/Julia-1.x-9558B2.svg)](https://julialang.org/)
[![SBOM: SPDX](https://img.shields.io/badge/SBOM-SPDX-blue.svg)](https://github.com/Welthulk/Sparlectra.jl/releases/latest/download/Sparlectra.spdx.json)

<a href="https://github.com/Welthulk/Sparlectra.jl/tree/main/"><img align="left" width="100" src="docs/src/assets/logo.png" style="margin-right: 20px" /></a>


Nothing in Sparlectra is a black box: model construction, Jacobian assembly,
PV/PQ switching and convergence are visible at runtime. Besides the rectangular
Newton-Raphson solver there is a DC power flow and the analytic APSLF backend
(AnalyticLoadFlow.jl). Runs are deterministic, configuration-driven and
machine-readable. Suited for grid studies, solver development and teaching.

The full capability list is in the [feature matrix](docs/src/feature_matrix.md).

---

## Workshops

Fourteen workshops as Jupyter notebooks, from a first network to state
estimation, QSTS and APSLF, and the example programs make up the package
[SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl).
One command sets up a workshop folder with Julia, the packages and the
notebooks; that command and the list of notebooks are in its
[README](https://github.com/Welthulk/SparlectraWorkshops.jl#readme). Every
workshop is also a page of the
[documentation](https://welthulk.github.io/Sparlectra.jl/workshops/).

---

## Installation

Sparlectra is four registered packages:

| Package | Content | Repository |
|---|---|---|
| `Sparlectra` | the library: power flow, state estimation, short circuit, QSTS, N-1, the SCF case format | this one |
| `SparlectraAdapters` | import and export of MATPOWER, CGMES, DTF, PowSyBl and PGM | this one, `lib/SparlectraAdapters` |
| `SparlectraApp` | Web UI, run API, sysimage build | [SparlectraApp.jl](https://github.com/Welthulk/SparlectraApp.jl) |
| `SparlectraWorkshops` | workshops and example programs | [SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl) |

Library, with the formats package when a case comes from a file format
other than SCF:

```julia
using Pkg
Pkg.add("Sparlectra")
Pkg.add("SparlectraAdapters")
```

Web UI; SparlectraApp brings Sparlectra and SparlectraAdapters along:

```julia
using Pkg
Pkg.add("SparlectraApp")
using SparlectraApp
server = start_sparlectra_webui(open_browser = true)
```

A one-line install of the Web UI that also installs Julia if it is missing,
the start from a checkout and the options: [README of SparlectraApp.jl](https://github.com/Welthulk/SparlectraApp.jl#readme).
Other REPL setups, sysimage use and embedding: [integration guide](docs/src/integration.md).
Julia compiles on first use; a [sysimage](docs/src/sysimage.md) removes that wait.

### SBOM and download verification

Every release ships an SPDX SBOM and `SHA256SUMS`; `Pkg.add` verifies the
registry tree hash. Details and security contact: [SECURITY.md](SECURITY.md).

---

## Quick start

`run_sparlectra` runs the whole chain: import, configuration, control loops, solve, report.

```julia
using Sparlectra

# ensure_casefile downloads case14.m if it is not present locally
case_path = ensure_casefile("case14.m")

result = run_sparlectra(
    casefile = basename(case_path),
    path = dirname(case_path),
)

println(result.outcome)
println(result.iterations)
println(result.final_mismatch)
```

A CGMES model: diagnose, import, solve, compare with the delivered SV profile.
The example uses the CGMES demo files shipped with SparlectraAdapters, the package of the import and export formats. Add it once next to Sparlectra:

```julia
using Pkg
Pkg.add("SparlectraAdapters")
```

```julia
using Sparlectra, SparlectraAdapters

demo    = joinpath(pkgdir(SparlectraAdapters), "data", "cgmes_demo", "sp_case14")
summary = summarizeCGMES(path = demo)
result  = importCGMES(path = demo)
runpf!(result.net, 30, 1e-8, 0)

cmp = compareWithSV(result)
@show cmp.max_dvm
```

For an ENTSO-E delivery of your own, `path` takes a folder, ZIP files or XML
files, for example `path = ["grid.zip", "boundary.zip"]`.

Embedding Sparlectra in your own tooling (scripts, sysimage, API): [integration guide](docs/src/integration.md).

---

## Web UI

The local Web UI of SparlectraApp: cases from MATPOWER, DTF, CGMES and
PowSyBl files, power flow, state estimation and QSTS runs, run history and
results in the browser. Screenshots and installation:
[SparlectraApp.jl](https://github.com/Welthulk/SparlectraApp.jl#readme);
operation: [Web UI](docs/src/webui.md).

---

## Documentation

Full documentation: <https://welthulk.github.io/Sparlectra.jl/>, with the
Web UI of SparlectraApp and the workshops and examples of SparlectraWorkshops.

- [Feature matrix](docs/src/feature_matrix.md)
- [Integration guide](docs/src/integration.md)
- [Web UI](docs/src/webui.md)
- [Workshops](https://welthulk.github.io/Sparlectra.jl/workshops/) and [examples](https://welthulk.github.io/Sparlectra.jl/examples_overview/)
- [MATPOWER cases](docs/src/matpower.md)
- [Solver guide](docs/src/solver.md)
- [State estimation](docs/src/state_estimation.md)
- [Short circuit](docs/src/short_circuit.md)
- [N-1 contingency analysis](docs/src/contingency.md)
- [Function reference](docs/src/reference.md)
- [Changelog](docs/src/changelog.md)

---

## Contributing

Bug reports, test networks and import edge cases (CGMES, MATPOWER, DTF, PowSyBl IIDM) are welcome. Questions: [Discussions](https://github.com/Welthulk/Sparlectra.jl/discussions). Please read [CONTRIBUTING.md](CONTRIBUTING.md) and [CODE_OF_CONDUCT.md](CODE_OF_CONDUCT.md) first.

## Development and maintenance

Sparlectra is developed and maintained by Udo Schmitz. Every change is reviewed, tested and released by the maintainer, who understands the code and is responsible for it.

AI coding tools are used as an aid during development. Substantial parts of the code were written with their assistance. No change enters a release without human review.

## Sponsors

<a href="https://www.soptim.de"><img src="docs/src/assets/SOPTIM_Logo2.png" alt="SOPTIM AG" width="180" /></a>

The development of Sparlectra.jl is supported by [SOPTIM AG](https://www.soptim.de), Aachen, Germany.

## Support and Integration

Community support is free: questions go to
[Discussions](https://github.com/Welthulk/Sparlectra.jl/discussions),
bugs to [Issues](https://github.com/Welthulk/Sparlectra.jl/issues).

Commercial integration and support are planned. If you are
interested, please get in touch via Discussions for now.

Workshops and training are offered separately by the maintainer.

## Citing

```bibtex
@software{sparlectra_jl,
  title  = {Sparlectra.jl: A Power-Flow and State-Estimation Framework in Julia},
  author = {Schmitz, Udo},
  year   = {2026},
  url    = {https://github.com/Welthulk/Sparlectra.jl}
}
```

## License

Apache License 2.0, see [LICENSE](LICENSE). This covers Sparlectra and
`lib/SparlectraAdapters`.

Three packages under `lib/` carry their own licence, the GNU Affero General
Public License v3.0 or later, each with its `LICENSE` file and README:
[`lib/SparlectraBatch`](lib/SparlectraBatch) (N-1, N-2, scenarios, QSTS
tables), [`lib/SparlectraDiagram`](lib/SparlectraDiagram) (line diagram
drawing) and [`lib/SparlectraOnline`](lib/SparlectraOnline) (running state
estimation).
