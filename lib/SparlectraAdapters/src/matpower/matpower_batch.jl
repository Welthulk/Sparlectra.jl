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

# file: lib/SparlectraAdapters/src/matpower/matpower_batch.jl
# purpose: run_sparlectra_cases: the power flow over a list of MATPOWER cases
#          from the case cache (moved from src/acpflow/entrypoint.jl)

"""
    run_sparlectra_cases(; config=nothing, path=nothing, performance_profile=nothing) -> Vector{SparlectraRunResult}

Run configured MATPOWER cases sequentially in deterministic order. A non-empty
`config.runtime.cases` list takes precedence over `config.runtime.case`. Bare
case names are resolved through [`ensure_casefile`](@ref), which downloads
standard MATPOWER cases on demand. Batch-level performance-profile aggregation
is not supported; profile individual [`run_sparlectra`](@ref) calls instead.
"""
function run_sparlectra_cases(; config::Union{Nothing,SparlectraConfig} = nothing, path::Union{Nothing,String} = nothing, performance_profile = nothing)::Vector{SparlectraRunResult}
  performance_profile === nothing || throw(ArgumentError("run_sparlectra_cases: batch-level performance_profile aggregation is not supported; profile individual run_sparlectra calls instead."))
  cfg = config === nothing ? active_sparlectra_config() : config
  case_names = configured_matpower_cases(cfg)
  isempty(case_names) && throw(ArgumentError("run_sparlectra_cases: configure matpower.cases or matpower.case before running a batch."))
  results = SparlectraRunResult[]
  sizehint!(results, length(case_names))
  for case_name in case_names
    requested_case = path === nothing ? case_name : joinpath(path, case_name)
    case_path = ensure_casefile(requested_case)
    push!(results, run_sparlectra(casefile = basename(case_path), path = dirname(case_path), config = cfg))
  end
  return results
end
