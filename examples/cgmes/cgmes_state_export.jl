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

# file: examples/cgmes/cgmes_state_export.jl
# purpose: the state of an imported CGMES delivery as SSH, SV and DL
#          profiles against the delivered EQ (writeCGMESStateProfiles):
#          sp_casePST with a moved tap and a larger load, a diagram with the
#          nodes on a row and the lines between them, and the re-import of
#          EQ + TP + the new SSH and SV.

using Sparlectra

include(joinpath(@__DIR__, "..", "others", "example_header.jl"))

function main(; output_dir::AbstractString = joinpath(@__DIR__, "..", "_out", "cgmes_state_export"))
  print_example_banner("examples/cgmes/cgmes_state_export.jl", "the state of an imported CGMES delivery as SSH, SV and DL profiles against the delivered EQ")
  dir = joinpath(@__DIR__, "..", "..", "data", "cgmes_demo", "sp_casePST")
  delivery = sort!(filter(f -> endswith(f, ".xml"), readdir(dir; join = true)))
  r = importCGMES(path = delivery)
  net = r.net

  # the running state: the first ratio tap changer one step up (ratio and
  # angle of its branch from the changer set the import stored) and the
  # first load 10 MW up, then a power flow
  k = findfirst(b -> (s = Sparlectra._effective_tap_changers(b); s !== nothing && any(c -> c.role === :ratio, s.changers)), net.branchVec)
  br = net.branchVec[k]
  set = Sparlectra._effective_tap_changers(br)
  c = findfirst(ch -> ch.role === :ratio, set.changers)
  steps = Sparlectra._tap_s_from_branch(set, br)
  steps[c] += 1.0
  br.tap_ratio, br.phase_shift_deg = Sparlectra._tap_set_ratio_shift(set, steps)
  tap_mrid = set.changers[c].mrid
  load_mrid, (_, li) = first((m, e) for (m, e) in sort!(collect(r.element_by_mrid); by = first) if e[1] === :load)
  net.prosumpsVec[li].pVal += 10.0
  _, erg = runpf!(net, 30, 1e-8, 0)
  erg == 0 || error("power flow did not converge")

  # one diagram: the nodes on a row (by bus index), the lines and
  # transformers as polylines between their end nodes
  tn_of = Dict(b => tn for (tn, b) in r.topo.bus_name)
  pos = Dict(i => (100.0 * i, 0.0) for i in eachindex(net.nodeVec))
  nodes = [tn_of[b] => [pos[i]] for (b, i) in sort!(collect(net.busDict); by = last)]
  branches = [m => [pos[Int(net.branchVec[i].fromBus)], pos[Int(net.branchVec[i].toBus)]] for (m, (kind, i)) in sort!(collect(r.element_by_mrid); by = first) if kind in (:branch, :transformer)]
  mkpath(output_dir)
  out = writeCGMESStateProfiles(r; path = output_dir, name = "sp_casePST_state", diagrams = ["overview" => vcat(nodes, branches)], notices = String[])

  # the delivered EQ and TP with the new SSH and SV: the tap and the load
  # come back, and the power flow starts at the solution
  eq_tp = filter(f -> occursin(r"_(EQ|TP)\.xml$", f), delivery)
  r2 = importCGMES(path = vcat(eq_tp, [out.ssh, out.sv]))
  step = only(ch.step for b in r2.net.branchVec for ch in something(Sparlectra._effective_tap_changers(b), (changers = Sparlectra.SETapChanger[],)).changers if ch.mrid == tap_mrid)
  println("tap step after the re-import: ", step, " (written ", set.changers[c].neutral + steps[c], ")")
  println("load after the re-import: ", r2.net.prosumpsVec[r2.element_by_mrid[load_mrid][2]].pVal, " MW (written ", net.prosumpsVec[li].pVal, " MW)")
  ite2, erg2 = runpf!(r2.net, 30, 1e-8, 0)
  println("power flow of the re-import: ", ite2, " iteration(s), status ", erg2)
  return out
end

out = run_example(main)

for f in (out.ssh, out.sv, out.dl)
  println("written: ", f)
end
