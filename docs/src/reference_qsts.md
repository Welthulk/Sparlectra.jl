# QSTS Reference

!!! note "Provisional submodule Sparlectra.Batch"
    The QSTS engine, metrics and charts on this page live in the submodule `Sparlectra.Batch` since 2.0.0: load it
    with `using Sparlectra.Batch` after `using Sparlectra`. The package SparlectraBatch.jl
    exports the same names with `using SparlectraBatch`. The code moves there in
    a later release; the names stay the same.

## Public API

```@autodocs
Modules = [Sparlectra, Sparlectra.Batch, SparlectraAdapters]
Pages = [
  "src/adapters/scf/scf_series.jl",
  "src/qsts/qsts_snapshots.jl",
  "src/batch/qsts/qsts_snapshot_run.jl",
  "src/batch/qsts/qsts_metrics.jl",
  "src/batch/qsts/qsts_sequential.jl",
  "src/qsts/qsts_events.jl",
  "src/batch/qsts/qsts_chart.jl",
  "lib/SparlectraAdapters/src/cgmes/qsts_glue.jl",
]
Public = true
Private = false
```

## Internals

```@autodocs
Modules = [Sparlectra, Sparlectra.Batch, SparlectraAdapters]
Pages = [
  "src/adapters/scf/scf_series.jl",
  "src/qsts/qsts_snapshots.jl",
  "src/batch/qsts/qsts_snapshot_run.jl",
  "src/batch/qsts/qsts_metrics.jl",
  "src/batch/qsts/qsts_sequential.jl",
  "src/qsts/qsts_events.jl",
  "src/batch/qsts/qsts_chart.jl",
  "lib/SparlectraAdapters/src/cgmes/qsts_glue.jl",
]
Public = false
Private = true
```
