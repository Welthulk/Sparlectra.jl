# CGMES test deliveries (download cache)

The deliveries are kept in a **local download cache** outside the package:
the scratch space `cgmes` of SparlectraAdapters (Scratch.jl), removed by
`Pkg.gc()` together with the package. This directory holds only this note;
nothing in the package or the test suite depends on the cache: the tests run on checked-in cases
only, and CGMES deliveries from third parties are never part of the
repository.

The deliveries are useful for trying the CGMES importer on real data. Two
public sources are known to Sparlectra and can be fetched on demand:

- the ENTSO-E CGMES conformity test configurations (CGMES 2.4.15:
  MicroGrid, SmallGrid, FullGrid, RealGrid, MiniGrid, the PST sets), one
  package that is downloaded once and extracted into the cache;
- the ENTSO-E ReliCapGrid models (CGMES 3.0: `svedala`, `espheim`,
  `belgovia`, `galia`, `britheim`, `nordheim`, `portheim`, the combined
  `relicapgrid_cgm` and `svedala_neighbours`), fetched file by file from
  GitHub and packed into one ZIP per alias.

```julia
using Sparlectra, SparlectraAdapters
SparlectraAdapters.CGMESImporter.allCGMESTestSetAliases()          # every alias
zip = SparlectraAdapters.CGMESImporter.fetchCGMESTestSet("microgrid_be"; outdir = mktempdir())
res = importCGMES(path = zip, name = "microgrid_be")
```

`fetchCGMESTestSet` downloads on first use and reuses the cache afterwards;
a ReliCapGrid ZIP is packed only when every member file (grid profiles,
boundary files, commonData) is in the cache, and a ZIP from an older cache
layout is refreshed. `CGMESImporter.cgmesTestSetCacheDir()` returns the cache location; it can
be moved with the environment variable `SPARLECTRA_CGMES_CACHE`.

The Web UI accepts the same ZIPs and folders as case input (see the CGMES
import page of the documentation). Both sources carry their own licenses
and terms; check them before redistributing anything from here.

The CGMES deliveries the test suite runs on are not here but under
`data/cgmes_demo/<case>/`: EQ, TP, SSH and SV profiles that
`tools/gen_cgmes_fixtures.jl` exports from the shipped cases sp_case14,
sp_case118 and sp_casePST with a fixed header stamp, so a regeneration is
byte identical. They are ordinary CGMES 2.4.15 bus-branch deliveries and
import through `importCGMES` and the Web UI like any other folder or ZIP.
