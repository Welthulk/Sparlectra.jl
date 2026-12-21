# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/src/SparlectraDiagram.jl
# purpose: the drawing of the single-line diagram layout of a Sparlectra
#          network (`net.layout`) as SVG. Loading the package registers the
#          drawing as layout renderer of Sparlectra.

"""
    SparlectraDiagram

Draws the single-line diagram layout of a Sparlectra network as SVG
([`netDiagramSVG`](@ref)). The layout comes from a CGMES DL profile or the
`sparlectra.layout` block of an SCF file; Sparlectra reads and writes it,
this package draws it. `using SparlectraDiagram` registers
[`netDiagramSVG`](@ref) with `Sparlectra.register_layout_renderer!`, which
makes the **Line diagram** buttons of the Sparlectra Web UI appear.
"""
module SparlectraDiagram

using Sparlectra

export netDiagramSVG

include("zoom.jl")
include("heat.jl")
include("legend.jl")
include("svg.jl")

# Registration at load time, not at precompile time: the renderer slot of
# Sparlectra is a run-time value and must not be baked into a package image.
function __init__()
  Sparlectra.register_layout_renderer!(netDiagramSVG)
  return nothing
end

end # module
