# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/docs/make_screenshots.jl
# purpose: the screenshots of the README: the line diagrams of the demo
#          cases sp_case14 and sp_case118 that ship with Sparlectra, after a
#          power flow, in the heatmap modes. The script solves the case,
#          writes the SVG and lets a headless Firefox take the picture,
#          because the heatmap is switched on by the script inside the SVG
#          (address hash #heat=v or #heat=l).
#
# Run from an environment with Sparlectra and SparlectraDiagram:
#   julia --project=<env> lib/SparlectraDiagram/docs/make_screenshots.jl
# SPARLECTRA_SCREENSHOT_BROWSER names the browser command (default
# `firefox`, for example "flatpak run org.mozilla.firefox"),
# SPARLECTRA_SCREENSHOT_DIR a working folder the browser can read and write
# (default a temporary folder; a Flatpak browser needs one below its own
# data folder).

using Sparlectra
using SparlectraDiagram

const WIDTH = 1200
# case stem, heat mode of the address hash, name of the picture
const SHOTS = [("sp_case14", "v", "line_diagram_sp_case14_voltage.png"), ("sp_case118", "v", "line_diagram_sp_case118_voltage.png"), ("sp_case118", "l", "line_diagram_sp_case118_loading.png")]

# the solved net of a shipped case and its diagram as SVG text
function solved_diagram(stem::AbstractString)::String
  net = importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", stem * ".scf.json"))
  _, erg = runpf!(net)
  erg == 0 || error("the power flow of $(stem) did not converge")
  calcNetLosses!(net)
  return netDiagramSVG(net; width = WIDTH)
end

function main()
  browser = split(get(ENV, "SPARLECTRA_SCREENSHOT_BROWSER", "firefox"))
  work = get(ENV, "SPARLECTRA_SCREENSHOT_DIR", "")
  isempty(work) && (work = mktempdir())
  mkpath(work)
  out = joinpath(@__DIR__, "images")
  mkpath(out)
  svgs = Dict{String,String}()
  for (stem, mode, name) in SHOTS
    svg = get!(() -> solved_diagram(stem), svgs, stem)
    height = ceil(Int, parse(Float64, match(r"height=\"([0-9.]+)\"", svg).captures[1]))
    file = joinpath(work, stem * ".svg")
    write(file, svg)
    png = joinpath(work, name)
    rm(png; force = true)
    url = string("file://", file, "#heat=", mode)
    run(pipeline(`$browser --headless --window-size=$(WIDTH),$(height) --screenshot $png $url`; stdout = devnull, stderr = devnull))
    isfile(png) || error("the browser wrote no picture for $(name)")
    cp(png, joinpath(out, name); force = true)
    println("written: ", joinpath(out, name))
  end
end

main()
