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

# file: lib/SparlectraBatch/src/SparlectraBatch.jl
# purpose: the batch studies of Sparlectra as a package of their own: N-1
#          and N-2 contingency analysis, scenarios, injection batches and the
#          QSTS result tables. In 2.0 the code still lives in the submodule
#          Sparlectra.Batch; this package exports its API unchanged and adds
#          run_n1, the one-call N-1 study. The code moves here in a later
#          release without a change of the names.

"""
    SparlectraBatch

Batch studies on a Sparlectra network: N-1 and N-2 contingency analysis,
scenarios, injection batches and QSTS result tables. Exports the API of
`Sparlectra.Batch` and [`run_n1`](@ref).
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

export run_n1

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

end # module
