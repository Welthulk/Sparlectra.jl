# Examples Overview

The example programs and the workshops of Sparlectra live in the repository
[SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl)
since 2.0.0, as a package of their own with its own tests:

- [`examples/`](https://github.com/Welthulk/SparlectraWorkshops.jl/tree/main/examples):
  the example programs, grouped by topic (`powerflow/`, `state_estimation/`,
  `others/`, `cgmes/`, `dtf/`), and the suite runners that run a whole
  group (`examples/run_*_suite.jl`). The table of all examples with what
  each one demonstrates:
  [examples overview](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/docs/src/examples_overview.md)
  and [examples/README.md](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/examples/README.md).
- [`workshops/`](https://github.com/Welthulk/SparlectraWorkshops.jl/tree/main/workshops):
  the workshops as Literate sources, their Jupyter notebooks and their
  pages (the "Notebooks" group of this documentation), and
  [`tools/install_workshops.jl`](https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/tools/install_workshops.jl),
  the installer of a workshop folder.

The examples run in a checkout of that repository:

```bash
git clone https://github.com/Welthulk/SparlectraWorkshops.jl
cd SparlectraWorkshops.jl
julia --project=. -e 'using Pkg; Pkg.instantiate()'
julia --project=. examples/<folder>/<example>.jl
julia --project=. examples/run_powerflow_suite.jl
```

Development against a Sparlectra checkout, the examples that need
SparlectraApp and the workshop installer:
[README of SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl#readme).
