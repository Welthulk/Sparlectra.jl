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

# file: examples/cgmes/cgmes_retained_switches.jl
# purpose: keeps the breakers of the shipped SmallGrid as bus links, opens
#          one with setSwitchStatus! and solves the power flow before and
#          after (online switching without a new import).

using Sparlectra

include(joinpath(@__DIR__, "..", "others", "example_header.jl"))

function main()
  print_example_banner("examples/cgmes/cgmes_retained_switches.jl", "keeps the breakers of SmallGrid as links and switches one of them")
  fx = joinpath(pkgdir(Sparlectra), "test", "fixtures", "cgmes_smallgrid")
  files = sort!(filter(f -> endswith(f, ".zip"), readdir(fx; join = true)))
  store = Sparlectra.CGMESImporter.loadCGMES(files)
  breakers = [b.mrid for b in Sparlectra.CGMESImporter.objectsOf(store, :Breaker)]
  # a delivery with an operation profile would use retain_reported_switches = true
  res = importCGMES(path = store, retain_switches = breakers)
  net = res.net
  println("buses ", length(net.nodeVec), ", retained switches ", length(listSwitches(net)))
  _, erg = runpf!(net)
  println("power flow closed: ", erg == 0 ? "converged" : "failed")
  sw = first(s for s in listSwitches(net) if s.name == "BREAKER1")
  changed = setSwitchStatus!(net, sw.mrid; open = true)
  println("BREAKER1 opened: changed ", changed, ", switch changes ", net.switch_changes)
  _, erg = runpf!(net)
  println("power flow with BREAKER1 open: ", erg == 0 ? "converged" : "failed")
  return net
end

Base.invokelatest(main)
