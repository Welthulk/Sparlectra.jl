# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/examples/line_diagram.jl
# purpose: draw the line diagram of a small network with a hand-written
#          layout as SVG, carry the layout through an SCF file and draw it
#          again.
#
# Run from the package folder: julia --project=. examples/line_diagram.jl

using Sparlectra
using SparlectraDiagram

include(joinpath(@__DIR__, "small_net.jl"))

function main(; outdir::AbstractString = mktempdir())
  net = small_net_with_layout()
  d = net.layout.diagrams[1]
  println("diagram ", d.name, ": ", length(d.items), " objects")
  svg = joinpath(outdir, "small.svg")
  write(svg, netDiagramSVG(net))
  println("SVG written: ", svg)
  # the layout travels in the SCF file (block sparlectra.layout)
  scf = exportSCF(net; file = joinpath(outdir, "small.scf.json"))
  back = importSCF(scf)
  println("objects after the SCF round trip: ", length(back.layout.diagrams[1].items))
  println("renderer registered: ", layout_renderer() === netDiagramSVG)
  return net
end

main()
