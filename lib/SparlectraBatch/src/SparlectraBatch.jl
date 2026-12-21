# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraBatch/src/SparlectraBatch.jl
# purpose: the batch studies of Sparlectra as a package of their own: N-1
#          and N-2 contingency analysis, scenarios, injection batches and the
#          QSTS result tables. With Sparlectra 2.0 the code lives in the
#          submodule Sparlectra.Batch; this package exports its API unchanged
#          and adds run_n1 and run_n2, the N-1 and the N-2 study in one
#          call. The code moves here in a later release without a change of
#          the names.

"""
    SparlectraBatch

Batch studies on a Sparlectra network: N-1 and N-2 contingency analysis,
scenarios, injection batches and QSTS result tables. Exports the API of
`Sparlectra.Batch`, [`run_n1`](@ref) and [`run_n2`](@ref).
"""
module SparlectraBatch

using Sparlectra
using Sparlectra.Batch

# every exported name of Sparlectra.Batch is exported here as well, so
# `using SparlectraBatch` is all a study needs
for name in names(Sparlectra.Batch)
  name === :Batch && continue
  @eval export $name
end

export run_n1, run_n2

"""
    run_n1(case; include_transformers = true, kwargs...)

N-1 study over every in-service branch of a network. `case` is a `Net` or
the path of a Sparlectra case file (SCF). The cases come from
`generateN1Branches`, the evaluation from `runContingencies!`; `kwargs` go
to `runContingencies!` (voltage band, iteration limit, `parallel_enabled`).
A `Net` passed in is used as the template and is not changed by the cases.

Returns a named tuple `(results, report)`: the `ContingencyResult` per case
and the `ContingencyReport` over the batch. `printContingencyReport(stdout,
report)` prints the summary.
"""
function run_n1(net::Sparlectra.Net; include_transformers::Bool = true, kwargs...)
  cases = generateN1Branches(net; include_transformers = include_transformers)
  results = runContingencies!(net, cases; kwargs...)
  return (results = results, report = buildContingencyReport(results))
end

run_n1(path::AbstractString; kwargs...) = run_n1(importSCF(path); kwargs...)

"""
    run_n2(case; include_transformers = true, max_pairs = 50000, kwargs...)

N-2 study over every unordered pair of closed branches of a network. `case`
is a `Net` or the path of a Sparlectra case file (SCF). The cases come from
`generateBranchPairs`, the evaluation from `runContingencies!`; `kwargs` go
to `runContingencies!`. The pair count grows with the square of the branch
count; more than `max_pairs` pairs throw an `ArgumentError` before any case
is solved.

Returns a named tuple `(results, report)` as [`run_n1`](@ref).
"""
function run_n2(net::Sparlectra.Net; include_transformers::Bool = true, max_pairs::Int = 50000, kwargs...)
  cases = generateBranchPairs(net; include_transformers = include_transformers, max_pairs = max_pairs)
  results = runContingencies!(net, cases; kwargs...)
  return (results = results, report = buildContingencyReport(results))
end

run_n2(path::AbstractString; kwargs...) = run_n2(importSCF(path); kwargs...)

end # module
