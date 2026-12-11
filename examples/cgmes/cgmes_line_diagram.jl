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

# file: examples/cgmes/cgmes_line_diagram.jl
# purpose: reads the diagram layout (DL profile) of the shipped SmallGrid,
#          writes it as SVG, and carries it through an SCF file.

using Sparlectra

include(joinpath(@__DIR__, "..", "others", "example_header.jl"))

function main(; outdir::AbstractString = mktempdir())
  print_example_banner("examples/cgmes/cgmes_line_diagram.jl", "draws the line diagram of SmallGrid from its DL profile")
  fx = joinpath(pkgdir(Sparlectra), "test", "fixtures", "cgmes_smallgrid")
  files = sort!(filter(f -> endswith(f, ".zip"), readdir(fx; join = true)))
  net = importCGMES(path = files, name = "smallgrid").net
  L = net.layout
  for d in L.diagrams
    println("diagram ", d.name, ": ", length(d.items), " objects")
  end
  println("objects without network element: ", length(L.skipped))
  svg = joinpath(outdir, "smallgrid.svg")
  write(svg, netDiagramSVG(net))
  println("SVG written: ", svg)
  # the layout travels in the SCF file (layout = :embedded is the default)
  scf = exportSCF(net; file = joinpath(outdir, "smallgrid.scf.json"))
  back = importSCF(scf)
  println("layout after the SCF round trip: ", length(back.layout.diagrams[1].items), " objects")
  return net
end

Base.invokelatest(main)
