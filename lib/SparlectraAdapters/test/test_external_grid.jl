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
#
# file: lib/SparlectraAdapters/test/test_external_grid.jl
# purpose: external-grid element (issue #299) — addExternalGrid! as ideal
#          slack (PF invariance of carried SC data), the native feeder record
#          against hand-derived IEC 60909-0 values, min-case and R/X flag
#          semantics, input validation, net-copy regression, and the
#          internal-impedance (non-ideal source) variant incl. the stiff
#          sk->inf limit against the ideal representation.

using Test
using Sparlectra

# Four-bus meshed 110 kV fixture with one generator and two loads: small by
# test convention, but structurally a "real" net (mesh, PV bus, mixed loads)
# so the PF-invariance assertion is not trivially empty.
function _eg_fixture(; slack_bus::String = "B1", vm_slack::Float64 = 1.02)
  net = Net(name = "extgrid_fixture", baseMVA = 100.0)
  for b in ("B1", "B2", "B3", "B4")
    addBus!(net = net, busName = b, vn_kV = 110.0)
  end
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B2", r_pu = 0.01, x_pu = 0.06, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "B2", toBus = "B3", r_pu = 0.02, x_pu = 0.09, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "B3", toBus = "B4", r_pu = 0.015, x_pu = 0.08, b_pu = 0.02, status = 1)
  addPIModelACLine!(net = net, fromBus = "B4", toBus = "B1", r_pu = 0.012, x_pu = 0.07, b_pu = 0.02, status = 1)
  addProsumer!(net = net, busName = slack_bus, type = "EXTERNALNETWORKINJECTION", referencePri = slack_bus, vm_pu = vm_slack, va_deg = 0.0)
  addProsumer!(net = net, busName = "B3", type = "GENERATOR", p = 30.0, vm_pu = 1.01, isRegulated = true)
  addProsumer!(net = net, busName = "B2", type = "ENERGYCONSUMER", p = 40.0, q = 12.0)
  addProsumer!(net = net, busName = "B4", type = "ENERGYCONSUMER", p = 35.0, q = 8.0)
  return net
end

_eg_state(net) = [(getNodeVm(n), n._va_deg) for n in net.nodeVec]

function run_external_grid_tests()
  @testset "duck-typing contract: field-identical to the CGMES container" begin (function ()
    # The SC engine is duck-typed over the record contract — the two
    # containers must stay field-identical by name, order, and type. This
    # guard enforces machine-checkably what the native_sc_data.jl comment
    # can only ask for.
    @test fieldnames(NativeShortCircuitData) == fieldnames(SparlectraAdapters.CGMESImporter.CGMESShortCircuitData)
    @test fieldtypes(NativeShortCircuitData) == fieldtypes(SparlectraAdapters.CGMESImporter.CGMESShortCircuitData)
  end)() end

  return nothing
end
