# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/examples/small_net.jl
# purpose: a small network with a hand-written single-line diagram layout,
#          used by the example and the tests: a 110 kV busbar with an
#          external grid, a transformer to a 20 kV busbar with a shunt, a
#          line to a second 20 kV busbar with a load, and an open switch to a
#          third 20 kV busbar with a generator.

using Sparlectra

"""
    small_net_with_layout() -> Net

The small network with its layout on `net.layout` (one diagram, y axis
pointing down, coordinates without unit).
"""
function small_net_with_layout()
  net = Net(name = "small", baseMVA = 100.0)
  addBus!(net = net, busName = "HV", vn_kV = 110.0)
  addBus!(net = net, busName = "MV", vn_kV = 20.0)
  addBus!(net = net, busName = "MV2", vn_kV = 20.0)
  addBus!(net = net, busName = "MV3", vn_kV = 20.0)
  add2WTrafo!(net = net, fromBus = "HV", toBus = "MV", sn_mva = 40.0, vk_percent = 12.0, vkr_percent = 0.5, pfe_kw = 20.0, i0_percent = 0.1)
  trafo = length(net.branchVec)
  addPIModelACLine!(net = net, fromBus = "MV", toBus = "MV2", r_pu = 0.01, x_pu = 0.05, b_pu = 0.0, status = 1)
  line = length(net.branchVec)
  switch = addLink!(net = net, fromBus = "MV2", toBus = "MV3", status = 0)
  addProsumer!(net = net, busName = "HV", type = "EXTERNALNETWORKINJECTION", referencePri = "HV", vm_pu = 1.0, va_deg = 0.0)
  addProsumer!(net = net, busName = "MV2", type = "ENERGYCONSUMER", p = 10.0, q = 3.0)
  addProsumer!(net = net, busName = "MV3", type = "SYNCHRONOUSMACHINE", p = 5.0, q = 0.0)
  addShunt!(net = net, busName = "MV", pShunt = 0.0, qShunt = 5.0)
  bus(name) = net.busDict[name]
  item(kind, index, points; rotation = 0.0) = LayoutItem(kind, index, Int[], [Float64.(p) for p in points], rotation)
  items = [
    item(:node, bus("HV"), [(0, 0), (200, 0)]),
    item(:branch, trafo, [(100, 40)]),
    item(:node, bus("MV"), [(0, 80), (200, 80)]),
    item(:branch, line, [(150, 80), (150, 160)]),
    item(:node, bus("MV2"), [(100, 160), (250, 160)]),
    item(:wire, 0, [(250, 160), (250, 220)]),
    item(:switch, switch, [(250, 190)]),
    item(:node, bus("MV3"), [(200, 220), (300, 220)]),
    item(:unit, 1, [(50, -20)]),
    item(:unit, 2, [(120, 190)]),
    item(:unit, 3, [(280, 250)]),
    item(:shunt, 1, [(30, 100)]),
  ]
  net.layout = NetLayout([NetDiagram("small", items)], true, String[])
  return net
end
