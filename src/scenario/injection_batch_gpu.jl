# Copyright 2023-2026 Udo Schmitz
#
# Licensed under the Apache License, Version 2.0 (the "License");
# you may not use this file except in compliance with the License.
# You may obtain a copy of the License at
#
#     http://www.apache.org/licenses/LICENSE-2.0
#
# Unless required by applicable law or agreed to in writing, software
# distributed under the License is distributed on an "AS IS" BASIS,
# WITHOUT WARRANTIES OR CONDITIONS OF ANY KIND, either express or implied.
# See the License for the specific language governing permissions and
# limitations under the License.

# file: src/scenario/injection_batch_gpu.jl
# purpose: the input record of the GPU injection batch, read by the CUDA
#          extension; the batch itself lives in Sparlectra.Batch

"""
    InjectionBatchGpuInput

What the GPU batch of the CUDA extension needs, built once per batch on
the CPU: the Ybus, the start iterate `V0` shared by all scenarios, the
specified injections `S` (n x N), the bus types (no switching, Q limits
off), the voltage setpoints, the slack, the Newton settings and the
linear-solve `strategy` (`:sequential`, `:nonuniform`, `:uniform`), the
precision (`:float64`, `:float32_mixed`), `fast_mode` (cuDSS
deterministic mode off), `uniform_mask` (the uniform batch skips the
retired scenarios through `ubatch_mask`; off, it refactorizes and solves
all N every iteration), `fallback_to_cpu` (a GPU error returns its
message instead of throwing, so the batch can run on the CPU), and
`two_phase` (`:off`, `:g5`, `:g5r`, `:g6`) with `switch_tol`, the Float32
mismatch norm at which the two-phase variants leave phase 1 (see
[`runInjectionBatch`](@ref Sparlectra.Batch.runInjectionBatch)). `ysh` is the conjugate admittance of the
voltage-dependent bus shunts per bus (zero without one): with such shunts
`S` holds the prosumer part only, and the device rebuilds
`S - abs(V)^2 * ysh` and the chain terms in every iteration, as
`buildControlledSVec` does on the CPU.
"""
struct InjectionBatchGpuInput
  Ybus::SparseMatrixCSC{ComplexF64,Int}
  V0::Vector{ComplexF64}
  S::Matrix{ComplexF64}
  bus_types::Vector{Symbol}
  Vset::Vector{Float64}
  slack_idx::Int
  maxiter::Int
  tol::Float64
  newton_update::Symbol
  strategy::Symbol
  precision::Symbol
  fast_mode::Bool
  ysh::Vector{ComplexF64}
  uniform_mask::Bool
  fallback_to_cpu::Bool
  two_phase::Symbol
  switch_tol::Float64
end
