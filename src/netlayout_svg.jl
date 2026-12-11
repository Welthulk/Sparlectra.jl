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

# file: src/netlayout_svg.jl
# purpose: one diagram of `net.layout` as SVG: busbars, lines, transformers,
#          switches and units in the coordinates of the layout, coloured by
#          voltage level (single-line diagram, 1.5.0).

const _SLD_BG = "#0b0f14"
const _SLD_WIRE = "#8b949e"

# colour of a voltage level in kV: 380/345, 220, 110/138, medium voltage,
# low voltage
function _sld_color(kv::Real)::String
  kv >= 300 && return "#e5484d"
  kv >= 200 && return "#3fb950"
  kv >= 60 && return "#4c8dff"
  kv >= 1 && return "#d4a017"
  return _SLD_WIRE
end

_sld_esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
_sld_num(x) = string(round(x; digits = 1))

# nominal voltage of the element an item draws, NaN without one
function _sld_kv(net::Net, it::LayoutItem)::Float64
  it.index == 0 && return NaN
  it.kind in (:node, :transformer3w) && return net.nodeVec[it.index].comp.cVN
  it.kind === :branch && return net.nodeVec[Int(net.branchVec[it.index].fromBus)].comp.cVN
  it.kind === :switch && return net.nodeVec[net.linkVec[it.index].fromBus].comp.cVN
  it.kind === :unit && return net.nodeVec[getPosumerBusIndex(net.prosumpsVec[it.index])].comp.cVN
  it.kind === :shunt && return net.nodeVec[net.shuntVec[it.index].busIdx].comp.cVN
  return NaN
end

# name shown as tooltip
function _sld_name(net::Net, it::LayoutItem)::String
  it.index == 0 && return string(it.kind)
  it.kind in (:node, :transformer3w) && return net.nodeVec[it.index].comp.cName
  it.kind === :branch && return net.branchVec[it.index].comp.cName
  it.kind === :switch && return net.linkVec[it.index].cName
  it.kind === :unit && return net.prosumpsVec[it.index].comp.cName
  it.kind === :shunt && return net.shuntVec[it.index].comp.cName
  return string(it.kind)
end

"""
    netDiagramSVG(net; diagram = 1, width = 1600) -> String

Diagram number `diagram` of `net.layout` as an SVG document: busbars and
lines as drawn in the layout, transformers as two circles (a three-winding
transformer as three), loads as arrows, generators and network injections as
circles, shunts as a capacitor sign, switches as squares (hollow when open),
terminal connections as thin grey lines; colours by voltage level, the
layout scaled to `width` pixels. Every element carries `data-kind` and
`data-index` (its index in the net) and its name as tooltip, so a page can
attach values to it. Throws `ArgumentError` when the net has no layout or
no diagram of that number.
"""
function netDiagramSVG(net::Net; diagram::Integer = 1, width::Real = 1600)::String
  L = net.layout
  L === nothing && throw(ArgumentError("netDiagramSVG: the network has no diagram layout (a CGMES delivery with a DL profile or an SCF file with a sparlectra.layout block has one)"))
  1 <= diagram <= length(L.diagrams) || throw(ArgumentError("netDiagramSVG: diagram $(diagram) does not exist, the layout has $(length(L.diagrams))"))
  d = L.diagrams[diagram]
  allpts = [p for it in d.items for p in it.points]
  isempty(allpts) && throw(ArgumentError("netDiagramSVG: diagram $(diagram) has no points"))
  xmin, xmax = extrema(first.(allpts))
  ymin, ymax = extrema(last.(allpts))
  m = 30.0
  s = (width - 2m) / max(xmax - xmin, 1e-9)
  height = (ymax - ymin) * s + 2m
  # symbols grow with the scale of the layout (DL draws them at about four
  # units), between 6 and 14 pixels
  r = clamp(1.8 * s, 6.0, 14.0)
  # switches are smaller than DL draws them on dense diagrams
  h = clamp(1.2 * s, 3.0, 5.0)
  X(x) = m + (x - xmin) * s
  Y(y) = L.y_down ? m + (y - ymin) * s : m + (ymax - y) * s
  io = IOBuffer()
  print(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", _sld_num(width), "\" height=\"", _sld_num(height), "\" viewBox=\"0 0 ", _sld_num(width), " ", _sld_num(height), "\" style=\"background:", _SLD_BG, "\">\n")
  # draw order: connections first, symbols on top
  order = Dict(:wire => 1, :branch => 2, :node => 3, :transformer3w => 4, :shunt => 5, :unit => 5, :switch => 6)
  for it in sort(d.items; by = it -> get(order, it.kind, 9))
    kv = _sld_kv(net, it)
    c = isnan(kv) ? _SLD_WIRE : _sld_color(kv)
    attrs = it.index == 0 ? "" : string(" data-kind=\"", it.kind, "\" data-index=\"", it.index, "\" style=\"cursor:pointer\"")
    title = string("<title>", _sld_esc(_sld_name(net, it)), "</title>")
    pts = [(X(x), Y(y)) for (x, y) in it.points]
    x0, y0 = first(pts)
    poly(w) = string("<polyline points=\"", join((string(_sld_num(x), ",", _sld_num(y)) for (x, y) in pts), " "), "\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"", w, "\"")
    if it.kind === :wire
      print(io, poly(1), " opacity=\"0.7\"/>\n")
    elseif it.kind === :node
      if length(pts) >= 2
        print(io, poly(5), attrs, ">", title, "</polyline>\n")
      else
        print(io, "<circle cx=\"", _sld_num(x0), "\" cy=\"", _sld_num(y0), "\" r=\"3\" fill=\"", c, "\"", attrs, ">", title, "</circle>\n")
      end
    elseif it.kind === :branch && length(pts) >= 2
      print(io, poly(2), attrs, ">", title, "</polyline>\n")
    elseif it.kind === :branch || it.kind === :transformer3w
      # transformer symbol at its point, turned by its rotation
      n = it.kind === :transformer3w ? 3 : 2
      print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ") rotate(", _sld_num(it.rotation), ")\"", attrs, ">", title)
      k6 = r / 6
      offs = n == 2 ? ((0.0, -4.0k6), (0.0, 4.0k6)) : ((0.0, -4.0k6), (-3.5k6, 2.5k6), (3.5k6, 2.5k6))
      cols = n == 2 ? (_sld_kv_side(net, it, 1), _sld_kv_side(net, it, 2)) : (_sld_leg_color(net, it, 1), _sld_leg_color(net, it, 2), _sld_leg_color(net, it, 3))
      for (k, (dx, dy)) in enumerate(offs)
        print(io, "<circle cx=\"", dx, "\" cy=\"", dy, "\" r=\"", _sld_num(r), "\" fill=\"none\" stroke=\"", cols[k], "\" stroke-width=\"2\" pointer-events=\"all\"/>")
      end
      print(io, "</g>\n")
    elseif it.kind === :switch
      open = it.index != 0 && net.linkVec[it.index].status != 1
      fill = open ? _SLD_BG : (it.index == 0 ? _SLD_WIRE : "#e6edf3")
      print(io, "<rect x=\"", _sld_num(x0 - h), "\" y=\"", _sld_num(y0 - h), "\" width=\"", _sld_num(2h), "\" height=\"", _sld_num(2h), "\" fill=\"", fill, "\" stroke=\"#e6edf3\" stroke-width=\"1.5\"", attrs, ">", title, "</rect>\n")
    elseif it.kind === :unit
      ps = net.prosumpsVec[it.index]
      if isGenerator(ps) || isSlack(ps)
        label = occursin("EXTERNAL", uppercase(string(ps.comp.cTyp))) || occursin("EQUIVALENT", uppercase(string(ps.comp.cTyp))) ? "E" : "G"
        print(io, "<g", attrs, ">", title, "<circle cx=\"", _sld_num(x0), "\" cy=\"", _sld_num(y0), "\" r=\"7\" fill=\"", _SLD_BG, "\" stroke=\"", c, "\" stroke-width=\"2\"/><text x=\"", _sld_num(x0), "\" y=\"", _sld_num(y0 + 3.5), "\" fill=\"", c, "\" font-size=\"9\" font-family=\"monospace\" text-anchor=\"middle\">", label, "</text></g>\n")
      else
        print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ") rotate(", _sld_num(it.rotation), ")\"", attrs, ">", title, "<path d=\"M0,-6 L0,6 M-4,1 L0,6 L4,1\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"1.5\" pointer-events=\"all\"/></g>\n")
      end
    elseif it.kind === :shunt
      print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ") rotate(", _sld_num(it.rotation), ")\"", attrs, ">", title, "<path d=\"M-5,-2 L5,-2 M-5,2 L5,2 M0,-7 L0,-2\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"1.5\" pointer-events=\"all\"/></g>\n")
    end
  end
  print(io, "</svg>\n")
  return String(take!(io))
end

# colour of the second side of a two-winding transformer
function _sld_kv_side(net::Net, it::LayoutItem, side::Int)::String
  br = net.branchVec[it.index]
  return _sld_color(net.nodeVec[Int(side == 1 ? br.fromBus : br.toBus)].comp.cVN)
end

# colour of the outer bus of leg k of a three-winding transformer
function _sld_leg_color(net::Net, it::LayoutItem, k::Int)::String
  k <= length(it.legs) || return _SLD_WIRE
  br = net.branchVec[it.legs[k]]
  outer = Int(br.fromBus) == it.index ? Int(br.toBus) : Int(br.fromBus)
  return _sld_color(net.nodeVec[outer].comp.cVN)
end
