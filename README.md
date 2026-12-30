# Sparlectra.jl

Power-system analysis in Julia: AC and DC power flow, quasi-static time series, WLS state estimation with tap estimation, IEC 60909 short circuit, scenarios and N-1 contingency with remedial actions; import of CGMES, MATPOWER, PowSyBl IIDM, DTF, UCTE and SCF, export of CGMES, MATPOWER and SCF.

[![Documentation](https://github.com/Welthulk/Sparlectra.jl/actions/workflows/jekyll-gh-pages.yml/badge.svg)](https://welthulk.github.io/Sparlectra.jl/)
[![Version](https://img.shields.io/badge/dynamic/toml?url=https%3A%2F%2Fraw.githubusercontent.com%2FWelthulk%2FSparlectra.jl%2Fmain%2FProject.toml&query=%24.version&label=version&prefix=v&color=blue)](https://github.com/Welthulk/Sparlectra.jl/blob/main/Project.toml)
[![License: Apache-2.0](https://img.shields.io/badge/License-Apache--2.0-blue.svg)](LICENSE)
[![Julia](https://img.shields.io/badge/Julia-1.x-9558B2.svg)](https://julialang.org/)
[![SBOM: SPDX](https://img.shields.io/badge/SBOM-SPDX-blue.svg)](https://github.com/Welthulk/Sparlectra.jl/releases/latest/download/Sparlectra.spdx.json)

<a href="https://github.com/Welthulk/Sparlectra.jl/tree/main/"><img align="left" width="100" src="docs/src/assets/logo.png" style="margin-right: 20px" /></a>


The main solver is a Newton-Raphson power flow in rectangular coordinates; a DC
power flow and the analytic solver APSLF (AnalyticLoadFlow.jl) come with it. A
run is set up in a YAML file and writes its log and its results to files. Y-bus,
Jacobian and PV/PQ switching can be inspected along the way. Sparlectra is meant
for grid studies, for work on solvers and in teaching.

The full capability list is in the [feature matrix](https://welthulk.github.io/Sparlectra.jl/feature_matrix/).

---

## Workshops

Sixteen workshops as Jupyter notebooks, from a first network to state
estimation, QSTS and APSLF, and the example programs make up the package
[SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl).
One command sets up a workshop folder with Julia, the packages and the
notebooks; that command and the list of notebooks are in its
[README](https://github.com/Welthulk/SparlectraWorkshops.jl#readme). The
**Workshops** page of the Web UI does the same with a click. Every
workshop is also a page of the
[documentation](https://welthulk.github.io/Sparlectra.jl/workshops/).

---

## Installation

Since version 2.0 the file formats, the Web UI and the workshops are packages of
their own ([moving from 1.x](https://welthulk.github.io/Sparlectra.jl/migration_2_0/)):

| Package | Content | Repository |
|---|---|---|
| `Sparlectra` | the library: power flow, state estimation, short circuit, QSTS, N-1, the SCF case format | this one |
| `SparlectraAdapters` | import and export of MATPOWER, CGMES, DTF, UCTE, PowSyBl and PGM | this one, `lib/SparlectraAdapters` |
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
Other REPL setups, sysimage use and embedding: [integration guide](https://welthulk.github.io/Sparlectra.jl/integration/).
Julia compiles on first use; a [sysimage](https://welthulk.github.io/Sparlectra.jl/sysimage/) removes that wait.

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

Embedding Sparlectra in your own tooling (scripts, sysimage, API): [integration guide](https://welthulk.github.io/Sparlectra.jl/integration/).

---

## Web UI

The local Web UI of SparlectraApp: cases from MATPOWER, DTF, CGMES and
PowSyBl files, runs of power flow, state estimation, short circuit, QSTS and
N-1 with [remedial actions](https://welthulk.github.io/Sparlectra.jl/contingency/), run history and results in
the browser. The page **Workshops** opens the notebooks in Jupyter. Screenshots
and installation:
[SparlectraApp.jl](https://github.com/Welthulk/SparlectraApp.jl#readme);
operation: [Web UI](https://welthulk.github.io/Sparlectra.jl/webui/).

---

## Documentation

Full documentation: <https://welthulk.github.io/Sparlectra.jl/>, with the
Web UI of SparlectraApp and the workshops and examples of SparlectraWorkshops.

- [Feature matrix](https://welthulk.github.io/Sparlectra.jl/feature_matrix/)
- [Integration guide](https://welthulk.github.io/Sparlectra.jl/integration/)
- [Web UI](https://welthulk.github.io/Sparlectra.jl/webui/)
- [Workshops](https://welthulk.github.io/Sparlectra.jl/workshops/) and [examples](https://welthulk.github.io/Sparlectra.jl/examples_overview/)
- [MATPOWER cases](https://welthulk.github.io/Sparlectra.jl/matpower/)
- [Solver guide](https://welthulk.github.io/Sparlectra.jl/solver/)
- [State estimation](https://welthulk.github.io/Sparlectra.jl/state_estimation/)
- [Short circuit](https://welthulk.github.io/Sparlectra.jl/short_circuit/)
- [N-1 contingency analysis](https://welthulk.github.io/Sparlectra.jl/contingency/)
- [Function reference](https://welthulk.github.io/Sparlectra.jl/reference/)
- [Changelog](https://welthulk.github.io/Sparlectra.jl/changelog/)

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

Workshops and training are offered separately by the author.

## Citing

In a bachelor's or master's thesis, a report or a paper:

> Schmitz, U. (2026). *Sparlectra.jl: A Power-Flow and State-Estimation Framework in Julia* (Version 2.4.4) [Computer software]. <https://github.com/Welthulk/Sparlectra.jl>

In LaTeX:

```bibtex
@software{sparlectra_jl,
  title   = {Sparlectra.jl: A Power-Flow and State-Estimation Framework in Julia},
  author  = {Schmitz, Udo},
  year    = {2026},
  version = {2.4.4},
  url     = {https://github.com/Welthulk/Sparlectra.jl}
}
```

Take the version you worked with and the year it came out. Add the date you
opened the link if your university asks for it.

## License

Apache License 2.0, see [LICENSE](LICENSE). This covers Sparlectra and
`lib/SparlectraAdapters`.

Two packages under `lib/` carry their own licence, the GNU Affero General
Public License v3.0 or later, each with its `LICENSE` file and README:
[`lib/SparlectraBatch`](lib/SparlectraBatch) (N-1, N-2, scenarios, QSTS
tables) and [`lib/SparlectraDiagram`](lib/SparlectraDiagram) (line diagram
drawing).
