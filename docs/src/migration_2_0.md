# Moving from 1.x to 2.0

Sparlectra 2.0.0 is split into packages. `using Sparlectra` loads the core:
network model, power flow, state estimation, short circuit, the Sparlectra
Case Format (SCF) and the configuration. The format adapters and the
application are packages of their own. This page lists what a 1.x user has
to change.

## Packages to load

| Used in 1.x | Load in 2.0 |
|---|---|
| network model, power flow, state estimation, short circuit, SCF | `using Sparlectra` |
| MATPOWER, DTF, PowSyBl, CGMES and PGM import, their conversion to SCF, MATPOWER and CGMES export | `using SparlectraAdapters` (`lib/SparlectraAdapters`) |
| Web UI, run API, PowerFlow service | `using SparlectraApp` (repository [SparlectraApp.jl](https://github.com/Welthulk/SparlectraApp.jl)); it loads `SparlectraAdapters` itself |
| N-1 contingencies, scenarios, injection batches, QSTS | `using Sparlectra.Batch` |
| workshops, notebooks, example programs (`examples/`, `notebooks/`, `docs/lit/` of the 1.x repository) | repository [SparlectraWorkshops.jl](https://github.com/Welthulk/SparlectraWorkshops.jl), package `SparlectraWorkshops`; the workshop installer is its `tools/install_workshops.jl`, the workshop pages are in this documentation under [Workshops](https://welthulk.github.io/Sparlectra.jl/workshops/) |

- `using SparlectraAdapters` registers the importers with `import_case` and
  `run_sparlectra` and the configuration sections `matpower_import`,
  `cgmes_import`, `powsybl_import` and `matpower_export`. Without it the core
  imports SCF only. A configuration file with one of these sections still
  loads; reading the section (for example `cfg.matpower`) raises an error
  that names `SparlectraAdapters`.
- `SparlectraApp` registers the `webui` section itself.
- `Sparlectra.Batch` is provisional: it becomes the package
  `SparlectraBatch` in a later release, and its names may change until then.
  Its names are no longer exported by `Sparlectra`.
- An `UndefVarError` of a name that moved names the package or submodule to
  load.

## Renamed functions

| 1.x | 2.0 |
|---|---|
| `detect` | `can_import_case` |
| `options_type` | `case_import_options_type` |
| `_detect_case_format` | `detect_case_format` |
| `registerLayoutRenderer!` | `register_layout_renderer!` |
| `layoutRenderer` | `layout_renderer` |
| `layoutItemInfo` | `layout_item_info` |

Accessors the packages share lost their leading underscore, for example
`branch_terminal_state`, `machine_controllers` and `tap_set_ratio_shift`.

## Public names reached with the module prefix

The names the packages and user code build on without `using` bringing them
into scope are declared `public` (case import registry, configuration
sections, enum values, accessors, the SCF JSON dialect). They are reached as
`Sparlectra.name`.

## Configuration

- The fields `auto_profile`, `auto_profile_log` and `auto_profile_max_fit_pu`
  moved from the model part to `MatpowerImportConfig` of `SparlectraAdapters`.
  The YAML keys stay in the `model:` block.
- The user configuration is `config/configuration.yaml` in the folder of the
  active Julia project, `user_config_path()` (was `examples/configuration.yaml`
  of the library folder, the constant `USER_SPARLECTRA_CONFIG_PATH`, which is
  removed). A checkout started with `--project=.` keeps reading its own
  untracked `config/configuration.yaml`. Without an active project no user
  file is read and a notice says so; `user_config_folder(writable = true)`
  names the cause when the folder cannot be written. The template
  `src/config/configuration.yaml.example` is only read.
- A configuration file of 1.4.1 loads without change, with the core alone and
  with SparlectraAdapters. The only new key is `cgmes_import.reader`
  (`default`); `ezxml`, the name of the reader in 1.x, is accepted as another
  name of `default`, also in `importCGMES(reader = :ezxml)`.
- In the Web UI a value outside its allowed set no longer stops the page or
  the run: the key falls back to its default, the page and the start output
  name the file, the key and the allowed values, and the rest of the file
  applies. A file that is not valid YAML stays an error on the page. The
  library functions (`load_sparlectra_config`, `run_sparlectra`) stay
  strict; `with_config_value_fallback` gives them the behaviour of the Web UI
  and `config_value_notices(path)` lists the notices.

What is not taken over automatically:

- A user configuration kept as `examples/configuration.yaml` of the 1.x
  library folder: copy it to `config/configuration.yaml` of the project.
- MATPOWER cases that 1.x downloaded into the Web UI state folder: the Web
  UI finds them there, `ensure_casefile` outside the Web UI downloads them
  again into the scratch space unless `SPARLECTRA_LARGE_CASES_DIR` points to
  the old folder.
- Values that are refused only together (for example `distributed_slack`
  and `external_grid` both on) and invalid values in a programmatic override
  stay errors also in the Web UI: no single key can be reset to its default
  to repair them.

## Nothing is written into a package folder

| What | 1.x | 2.0 |
|---|---|---|
| `writeCGMESFiles`, `writeCGMESStateProfiles` | `path` defaulted to the working directory | `path` is required; a call without it raises an `ArgumentError` that names `path` |
| downloaded and large MATPOWER and DTF cases (`ensure_casefile`, Web UI downloads, test suites) | `large_cases_dir()`: the Web UI user state folder (`~/.local/state/sparlectra/webui/data/mpower` on Linux) | `SparlectraAdapters.large_cases_dir()`: the scratch space `mpower` of SparlectraAdapters in the Julia depot; `SPARLECTRA_LARGE_CASES_DIR` still overrides it. Cases kept in the old folder are not moved |
| Web UI case folder (uploads, saved copies, case settings, measurement sets) | `~/.local/state/sparlectra/webui/data/mpower` on Linux | the same folder; the Web UI finds the cases kept there. A bare case name is looked up there, then in the scratch space, then among the shipped cases, which are read in the package |
| shipped cases (`ensure_casefile`, Web UI) | copied into the case folder | read in the package; the Web UI copies one into the case folder only before it writes a file next to it |
| CGMES conformity test configurations | `data/CGMES` of the checkout | the scratch space `cgmes` of SparlectraAdapters; `SPARLECTRA_CGMES_CACHE` still overrides it |
| log of `run_matpower_case` and of the synthetic grid runner | the package folder | the `outdir` of the run, without one `sparlectra_logs` under `tempdir()` |
| Web UI settings of a configuration file from a package folder | written into that file | written into a copy in the user configuration folder |

## Dependencies

The core no longer depends on EzXML, DelimitedFiles, Downloads, Markdown,
Sockets and UUIDs. The adapters and the application carry what they use.

## Tests

The core tests run on SCF files of the test cases. The tests of the adapters
and of the application moved to their packages
(`lib/SparlectraAdapters/test`, `test/` of SparlectraApp.jl), those of the
workshops and the examples to `test/` of SparlectraWorkshops.jl. See [Tests](tests.md).
