# [Injection Batch](@id contingency_injection_batch)

Many power flows of one network that differ only in the load.

![Many load sets on one network](assets/injection_batch.svg)

```julia
using Sparlectra, Sparlectra.Batch

net = importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case60.scf.json"))
sc = random_load_scenarios(net, 32; band = 0.2, seed = 1)
r = runInjectionBatch(net, sc)
count(r.converged), r.iterations, r.qlimit_violations
```

| Load sets | Call |
|:---|:---|
| random factors around 1 for every bus | [`random_load_scenarios`](@ref) |
| one factor for all buses, rising over N steps | [`load_ramp_scenarios`](@ref) |
| your own factors | [`InjectionScenarios`](@ref) |

- `start = :base` starts every set from the solved base case, otherwise each one
  starts like the network itself. The network is not changed.
- Q limits are off. `qlimit_violations` counts the voltage-controlled buses
  beyond their limits by more than `qlimit_tol_pu` (`1e-4` pu), so you can run
  those sets again with limits. It is -1 for a set without a solution.
- A set that does not converge is reported and not tried again.

## CPU

`backend = :cpu` solves every set with [`runpf!`](@ref) on a copy of the
network, on threads or from 1000 buses on in worker processes
([Batches in worker processes](@ref parallel_execution_processes)). The result
is bit for bit that of a single `runpf!` with BLAS on one thread; with more BLAS
threads the last bits can differ on larger networks.

With `power_flow.power_mode` every copy solves the base case once and keeps its
Ybus and LU analysis for all its sets.

## GPU

`backend = :gpu` needs `using CUDA, CUDSS`. Ybus, Jacobian pattern and the cuDSS
analysis are built once, all sets iterate side by side on the device.

| Keyword | Meaning |
|:---|:---|
| `gpu_strategy = :sequential` | default, one factorization after another, same bits in every run |
| `gpu_strategy = :nonuniform`, `:uniform` | the batch modes of cuDSS; `:uniform` does not repeat bit for bit and skips converged sets unless `gpu_uniform_mask = false` |
| `gpu_two_phase = :g5` | Float32 down to `gpu_switch_mismatch` (`1e-5`), then Float64 steps with the last Float32 LU |
| `gpu_two_phase = :g5r` | as `:g5`, with a new factorization when a step gains less than half |
| `gpu_two_phase = :g6` | the Float64 part on the CPU |

The precision is `power_flow.compute_backend.gpu_precision`.

Couplers, several islands, Q(U) and P(U) units, distributed slack, damping and
start helpers run on the CPU, and so does a batch after a device error. `note`
names the reason. With `power_flow.compute_backend.gpu_fallback_to_cpu = false`
the run stops instead.
