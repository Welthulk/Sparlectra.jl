# Contingency Reference

!!! note "Provisional submodule Sparlectra.Batch"
    The batch names on this page live in the submodule `Sparlectra.Batch` since 2.0.0: load it
    with `using Sparlectra.Batch` after `using Sparlectra`. The submodule is
    provisional: in 2.1.0 it becomes the package SparlectraBatch.jl, loaded
    with `using SparlectraBatch`; the names stay the same.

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
  "src/batch/scenario/engine.jl",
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
  "src/batch/scenario/engine.jl",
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
