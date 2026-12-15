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

# file: lib/SparlectraAdapters/src/matpower/matpower_start.jl
# purpose: the raw start values of a MATPOWER case for the start modes of the
#          power flow (moved from src/acpflow/start_modes.jl)

"""
    _matpower_raw_starts(mpc) -> Vector

The raw per-bus start voltages of a parsed MATPOWER case, index-aligned
with the direct import's node order (which is the bus row order).
"""
function _matpower_raw_starts(mpc)
  busDict, _, _ = _createDict()
  VM = busDict["Vm"]
  VA = busDict["Va"]
  busData = convert(Matrix{Float64}, getproperty(mpc, :bus))
  return Union{Nothing,NamedTuple}[(vm_pu = row[VM], va_deg = row[VA]) for row in eachrow(busData)]
end
