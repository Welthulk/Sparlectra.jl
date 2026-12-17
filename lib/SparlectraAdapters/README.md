# SparlectraAdapters

[![codecov](https://codecov.io/gh/Welthulk/Sparlectra.jl/branch/main/graph/badge.svg?flag=adapters)](https://app.codecov.io/gh/Welthulk/Sparlectra.jl?flags%5B0%5D=adapters)

The format adapters of [Sparlectra.jl](https://github.com/Welthulk/Sparlectra.jl):
they read network data in external formats into a Sparlectra network and
write it back out. The library itself knows only its own case format (SCF);
everything else lives in this package, which ships in the folder
`lib/SparlectraAdapters` of the Sparlectra repository and is versioned with
the library.

## Installation

```julia
using Pkg
Pkg.add("SparlectraAdapters")   # adds Sparlectra as a dependency
```

```julia
using Sparlectra, SparlectraAdapters
file = joinpath(pkgdir(SparlectraAdapters), "data", "mpower", "sp_case9.m")
net = createNetFromMatPowerFile(filename = file)
ite, erg = runpf!(net, 30, 1e-8, 0)   # erg == 0: converged
```

The example reads a MATPOWER case shipped with the package. Other MATPOWER
cases are downloaded on demand with `ensure_casefile("case14.m")`.

Loading the package registers its adapters with the library, so
`import_case` and the conversion to SCF reach every format below.

## Formats

| Format | Import | Export |
|---|---|---|
| MATPOWER (`.m`) | `createNetFromMatPowerFile`, case download with `ensure_casefile` | `writeMatpowerCasefile` |
| DTF | `createNetFromDTFFile` | |
| PowSyBl (tables, `.xiidm` bundles) | `build_net_from_powsybl`, `read_powsybl_bundle` | `write_powsybl_bundle` |
| CGMES (CIM) | `importCGMES`, `createNetFromCGMES` | `writeCGMESFiles`, `writeCGMESStateProfiles` |
| PGM (power-grid-model JSON) | through `import_case` | |
| SCF | conversion of every imported case with `convert_case` | |

## Documentation

The documentation of Sparlectra covers the adapters as well:
<https://welthulk.github.io/Sparlectra.jl/> (pages MATPOWER, DTF format,
PowSyBl import, CGMES import and export, and the adapters reference).

## License

Apache License 2.0, see [LICENSE](LICENSE).
