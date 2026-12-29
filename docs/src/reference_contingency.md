# Contingency Reference

!!! note "Provisional submodule Sparlectra.Batch"
    The batch names on this page live in the submodule `Sparlectra.Batch` since 2.0.0: load it
    with `using Sparlectra.Batch` after `using Sparlectra`. The package SparlectraBatch.jl
    exports the same names with `using SparlectraBatch`. The code moves there in
    a later release; the names stay the same.

## Public API

```@autodocs
Modules = [Sparlectra, Sparlectra.Batch]
Pages = [
  "src/contingency_support.jl",
  "src/batch/Batch.jl",
  "src/batch/contingency/names.jl",
  "src/batch/contingency/contingency.jl",
  "src/batch/contingency/events.jl",
  "src/scenario/apply.jl",
  "src/block_lu.jl",
  "src/batch/scenario/coupler_loading.jl",
  "src/batch/scenario/outage_solver.jl",
  "src/batch/scenario/engine.jl",
  "src/batch/scenario/remedial.jl",
  "src/batch/scenario/injection_batch.jl",
  "src/scenario/injection_batch_gpu.jl",
  "src/batch/scenario/process_pool.jl",
  "src/scenario/patch.jl",
  "src/batch/scenario/patch_batch.jl",
  "src/sv_compare_core.jl",
]
Public = true
Private = false
```

## Internals

```@autodocs
Modules = [Sparlectra, Sparlectra.Batch]
Pages = [
  "src/contingency_support.jl",
  "src/batch/Batch.jl",
  "src/batch/contingency/names.jl",
  "src/batch/contingency/contingency.jl",
  "src/batch/contingency/events.jl",
  "src/scenario/apply.jl",
  "src/block_lu.jl",
  "src/batch/scenario/coupler_loading.jl",
  "src/batch/scenario/outage_solver.jl",
  "src/batch/scenario/engine.jl",
  "src/batch/scenario/remedial.jl",
  "src/batch/scenario/injection_batch.jl",
  "src/scenario/injection_batch_gpu.jl",
  "src/batch/scenario/process_pool.jl",
  "src/scenario/patch.jl",
  "src/batch/scenario/patch_batch.jl",
  "src/sv_compare_core.jl",
]
Public = false
Private = true
```
