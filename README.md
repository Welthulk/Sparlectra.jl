# Sparlectra.jl

Power-system analysis in Julia: AC and DC power flow, quasi-static time series, WLS state estimation with tap estimation, IEC 60909 short circuit, scenarios and N-1 contingency; import of CGMES, MATPOWER, PowSyBl IIDM, DTF and SCF, export of CGMES, MATPOWER and SCF.

> **Note on version 2.0:** Sparlectra 2.0 is split into packages. The core is registered;
> SparlectraAdapters (MATPOWER, CGMES, PowSyBl, DTF), SparlectraApp (Web UI) and
> SparlectraWorkshops are still on their way into the General registry. Until they are
> registered, only the core can be installed with `Pkg.add`, and the import of those
> formats, the Web UI and the workshops are not available from the registry.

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

The workshops and the example programs live in the repository
[SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl).
The workshop notebooks run in Jupyter or VS Code. The Web UI installer of
SparlectraApp.jl has a workshop mode (`--workshops`): one command installs
Julia (if missing), Sparlectra, SparlectraWorkshops, IJulia and the
notebooks into `~/sparlectra-workshops` and starts Jupyter.

Linux/macOS:

```sh
curl -fsSL https://raw.githubusercontent.com/Welthulk/SparlectraApp.jl/main/tools/install_webui.sh | sh -s -- --workshops
```

Windows (PowerShell):

```powershell
iwr -useb https://raw.githubusercontent.com/Welthulk/SparlectraApp.jl/main/tools/install_webui.bat -OutFile install_webui.bat; .\install_webui.bat --workshops
```

Options: `--dir <folder>` for another folder, `--rev <branch>` for
Sparlectra from a branch instead of the registered release, `--no-start` to
set up only. Without a Jupyter installation IJulia offers to install one. In
VS Code, open the folder and select the kernel
"Sparlectra workshops (<folder> <hash>)": every workshop folder gets its
own kernel, named after the folder with a short hash of its path, and the
installer prints the name. Running the command again updates the packages
and the notebooks; a notebook you changed is kept next to the new copy as
`<name>.ipynb.<date>-<time>.bak`.

The workshop mode downloads and runs
[tools/install_workshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/tools/install_workshops.jl)
of SparlectraWorkshops.jl. From a checkout of that repository it runs
directly, with further options for local checkouts of Sparlectra and of the
workshops (see its
[README](https://github.com/Welthulk/SparlectraWorkshops.jl#installing-the-workshops)):

```sh
julia tools/install_workshops.jl
```

| Notebook | File |
|---|---|
| **Tour, basic**: first network, model editing, Q-limits, slack types, OLTC and Q(U) control | [workshop_tour.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_tour.ipynb) |
| **Tour, advanced**: remote voltage control, HVDC link, state estimation, FACTS incl. UPFC, N-1, threaded sweeps | [workshop_tour_advanced.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_tour_advanced.ipynb) |
| **Transformer control**: parallel units, master/slave groups, CGMES RegulatingControl | [workshop_tour_control.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_tour_control.ipynb) |
| **Foreign formats**: CGMES (anatomy of a delivery, bus-branch and node-breaker import, SV validation, export round trip), PowSyBl IIDM compared with OpenLoadFlow | [workshop_tour_cgmes.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_tour_cgmes.ipynb) |
| **Slack types and short circuit**: ideal, external grid, distributed slack, IEC 60909-0 currents | [workshop_slack_short_circuit.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_slack_short_circuit.ipynb) |
| **Distributed slack**: participation weights, normalization, fallback | [workshop_distributed_slack.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_distributed_slack.ipynb) |
| **Transformer taps**: OLTC, PST, X(α) characteristic, 3WT star equivalent | [workshop_transformers.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_transformers.ipynb) |
| **FACTS flow control**: TCSC to UPFC | [workshop_series_compensation.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_series_compensation.ipynb) |
| **Scenarios and N-1 screening** | [workshop_scenarios.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_scenarios.ipynb) |
| **QSTS**: a day on sp_case14, snapshot run and sequential run with tap and bank controllers | [workshop_qsts.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_qsts.ipynb) |
| **State estimation**: measurement sets, observability, WLS, bad data | [workshop_state_estimation.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_state_estimation.ipynb) |
| **SE bad data and parameter estimation**: normalized residuals, sequential elimination, robust estimation, shunt estimation | [workshop_se_diagnostics.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_se_diagnostics.ipynb) |
| **SE taps, phasors and topology**: J and its degrees of freedom, tap estimation, PMU phasors, topology errors, islands | [workshop_se_taps.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_se_taps.ipynb) |
| **APSLF**: analytic power-series solver on a Sparlectra model, convergence radius as a loadability margin, hybrid start | [workshop_apslf.ipynb](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/workshops/notebooks/workshop_apslf.ipynb) |

The notebooks are generated from the Literate sources in [workshops/lit/](https://github.com/Welthulk/SparlectraWorkshops.jl/tree/main/workshops/lit) of SparlectraWorkshops.jl; their pages are in the [documentation of SparlectraWorkshops.jl](https://welthulk.github.io/SparlectraWorkshops.jl/).

---

## Installation

Sparlectra is three packages: the library `Sparlectra` and the import and
export formats `SparlectraAdapters` under `lib/SparlectraAdapters`
(MATPOWER, CGMES, DTF, PowSyBl, PGM) in this repository, and the
application `SparlectraApp` (service API, Web UI, sysimage build) in the
repository [SparlectraApp.jl](https://github.com/Welthulk/SparlectraApp.jl).
The workshops and the example programs are in the repository
[SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl).

### Until SparlectraAdapters and SparlectraApp are registered

Sparlectra 2.0.0 is registered first, SparlectraAdapters and SparlectraApp
follow a few days later. Until then they install directly from GitHub,
SparlectraAdapters first: SparlectraApp needs it, and Pkg does not find it in
the registry yet.

```julia
using Pkg
Pkg.add("Sparlectra")
Pkg.add(url = "https://github.com/Welthulk/Sparlectra.jl", subdir = "lib/SparlectraAdapters")
Pkg.add(url = "https://github.com/Welthulk/SparlectraApp.jl")
```

The Web UI starts in that environment with

```julia
using SparlectraApp
server = start_sparlectra_webui(open_browser = true)
```

Once both are registered, `Pkg.free(["SparlectraAdapters", "SparlectraApp"])`
switches to the registered releases. The one-line install of the Web UI and
the workshop installer take the registered packages and work from then on.
This section is removed after the registration.

### Packages

Library, with the formats package when a case comes from a file format
other than SCF:

```julia
using Pkg
Pkg.add("Sparlectra")
Pkg.add("SparlectraAdapters")
```

Application (Web UI), from a checkout of SparlectraApp.jl:

```sh
git clone https://github.com/Welthulk/SparlectraApp.jl.git SparlectraApp
cd SparlectraApp
julia --project=. start_webui.jl
```

The first start installs and compiles and reports the time. Scripts that use
the service API run in that environment (`julia --project=<checkout>`) or
after `Pkg.add("SparlectraApp")`. Other REPL setups, sysimage
use and embedding: [integration guide](docs/src/integration.md).

### Web UI: one-line install

Installs Julia if missing, downloads the latest tagged release of SparlectraApp.jl into `SparlectraApp/` in the current directory, and starts the Web UI.

Linux/macOS:

```sh
curl -fsSL https://raw.githubusercontent.com/Welthulk/SparlectraApp.jl/main/tools/install_webui.sh | sh
```

Windows (PowerShell):

```powershell
iwr -useb https://raw.githubusercontent.com/Welthulk/SparlectraApp.jl/main/tools/install_webui.bat -OutFile install_webui.bat; .\install_webui.bat
```

> [!IMPORTANT]
> This downloads and runs a script. If you prefer to read it first: [install_webui.sh](https://github.com/Welthulk/SparlectraApp.jl/blob/main/tools/install_webui.sh), [install_webui.bat](https://github.com/Welthulk/SparlectraApp.jl/blob/main/tools/install_webui.bat).

The installer offers a desktop shortcut; re-running it updates the copy.
Options and unattended installs: [Web UI](docs/src/webui.md).
From a SparlectraApp checkout, `./start_webui.sh` or `start_webui.bat` starts the Web UI directly.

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

## Local Web UI

Case management, run history and results in the browser. Cases can be taken from the local cache, uploaded (MATPOWER, DTF, CGMES ZIP, PowSyBl IIDM `.xiidm`) or fetched by name; three PowSyBl networks ship under `data/powsybl`. IIDM files are read in Julia, no Python is needed.

<a href="docs/src/assets/webui_overview.png"><img src="docs/src/assets/webui_overview.png" alt="Sparlectra Web UI: case, settings, run and result" /></a>

Every run file opens in the browser: CSV as a sortable table, Markdown rendered.

<a href="docs/src/assets/webui_artifacts.png"><img src="docs/src/assets/webui_artifacts.png" alt="Sparlectra Web UI: CSV table, measurement verdict and Markdown report of a run" /></a>

A QSTS run shows its controllers, switching counts and a time-series chart per element.

<a href="docs/src/assets/webui_qsts.png"><img src="docs/src/assets/webui_qsts.png" alt="Sparlectra Web UI: QSTS run with time-series chart" /></a>

---

## Documentation

Full documentation: <https://welthulk.github.io/Sparlectra.jl/>

- [Feature matrix](docs/src/feature_matrix.md)
- [Integration guide](docs/src/integration.md)
- [Web UI](docs/src/webui.md)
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

Apache License 2.0, see [LICENSE](LICENSE).
