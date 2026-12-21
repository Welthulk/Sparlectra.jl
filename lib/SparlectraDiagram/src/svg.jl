# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/src/svg.jl
# purpose: one diagram of `net.layout` as SVG: busbars, lines, transformers,
#          switches and units in the coordinates of the layout, coloured by
#          voltage level. Reads the net through `net.layout`,
#          `Sparlectra.layout_item_info` and the status of the branches.

const _SLD_BG = "#0b0f14"
const _SLD_WIRE = "#8b949e"

# colour of a voltage level in kV: 380/345, 220, 110/138, medium voltage,
# low voltage; grey without a voltage
function _sld_color(kv::Real)::String
  isnan(kv) && return _SLD_WIRE
  kv >= 300 && return "#e5484d"
  kv >= 200 && return "#3fb950"
  kv >= 60 && return "#4c8dff"
  kv >= 1 && return "#d4a017"
  return _SLD_WIRE
end

_sld_esc(s) = replace(string(s), "&" => "&amp;", "<" => "&lt;", ">" => "&gt;", "\"" => "&quot;")
_sld_num(x) = string(round(x; digits = 1))

# colour of side k of a transformer (from/to of a two-winding one, the
# outer bus of leg k of a three-winding one); grey for a missing leg
_sld_side_color(info, k::Int)::String = k <= length(info.sides_kV) ? _sld_color(info.sides_kV[k]) : _SLD_WIRE

# the attributes of an item with the class cls added; a heat class already
# in them stays first, so an element never gets two class attributes
function _sld_with_class(attrs::AbstractString, cls::AbstractString)::String
  occursin(" class=\"", attrs) || return string(attrs, " class=\"", cls, "\"")
  return replace(attrs, r" class=\"([^\"]*)\"" => SubstitutionString(string(" class=\"\\1 ", cls, "\"")); count = 1)
end

"""
    netDiagramSVG(net; diagram = 1, width = 1600, vm = nothing, loading = nothing) -> String

Diagram number `diagram` of `net.layout` as an SVG document: busbars and
lines as drawn in the layout, transformers as two circles (a three-winding
transformer as three), loads as arrows, generators and network injections as
circles, shunts as a capacitor sign, switches as squares (hollow when open),
terminal connections as thin grey lines; colours by voltage level, the
layout scaled to `width` pixels. Every object that refers to an element of
the net (`LayoutItem.index != 0`) carries `data-kind` and `data-index` (its
index in the net) and its name as tooltip, so a page can attach values to
it; terminal connections carry neither. In a browser a script inside the
SVG zooms with the mouse wheel and pans by dragging, like a map: positions,
routes and busbar lengths spread out, while symbols, line and busbar widths
and texts keep their size on the screen. The bus names show from threefold
zoom on, and in an HTML page three buttons (zoom in, zoom out, whole
diagram) appear at the lower left. `#zoom=4@x,y` in the address opens the
diagram fourfold around the point (x, y) of the SVG. Throws `ArgumentError`
when the net has no layout, no diagram of that number, or the diagram has
no points.

Heatmap: when the net carries bus voltages (`vm` in pu per bus, default the
voltages of the net) or branch loadings (`loading` in percent of `sn_MVA`
per branch, default from the branch flows of the net as `calcNetLosses!`
leaves them; a net with voltages but without flows, as after `runpf!` alone
or an import with a state, gets them computed on a copy), busbars carry
`data-vm` and lines and transformers
`data-load`, and buttons at the upper left switch between the plain
diagram (the default), **Voltage** (busbars on a scale from 0.90 pu blue
over 1.00 pu green to 1.10 pu red, over a soft colour field) and
**Loading** (green below 80 %, yellow to 90 %, orange to 100 %, red and
thicker from 100 %), each with a legend; elements without a value turn
grey. `#heat=v` or `#heat=l` in the address opens a mode directly. On
the line-diagram page of the Web UI, which defines the value boxes of a run
(`B`, `RUN`), a mode shows the voltages and loadings of the run instead,
where the run has any for that mode, and the legend names the source.
Voltages that are all exactly 1.0 pu (the flat start of a net never solved)
count as no values; a net without values draws no buttons. A legend at the
upper left lists the voltage levels of the drawn elements; it shows in the
plain diagram and hides in the heatmap modes. A line out of service is drawn
dotted; in an HTML page with run values a line whose printed P and Q are all
zero is drawn dotted too, and a legend row names these lines.

This is the renderer SparlectraDiagram registers with
`Sparlectra.register_layout_renderer!` when it is loaded.
"""
function netDiagramSVG(net::Sparlectra.Net; diagram::Integer = 1, width::Real = 1600, vm::Union{Nothing,AbstractVector{<:Real}} = nothing, loading::Union{Nothing,AbstractVector{<:Real}} = nothing)::String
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
  # symbols, widths and texts keep their screen size while zooming (zoom.jl)
  print(io, _SLD_MAP_STYLE)
  # draw order: connections first, symbols on top
  order = Dict(:wire => 1, :branch => 2, :node => 3, :transformer3w => 4, :shunt => 5, :unit => 5, :switch => 6)
  items = sort(d.items; by = it -> get(order, it.kind, 9))
  infos = [Sparlectra.layout_item_info(net, it) for it in items]
  # heatmap values per item (heat.jl); NaN where an item has none
  busvm = vm === nothing ? _heat_bus_vm(net) : vm
  hv = [_heat_item_vm(it, busvm) for it in items]
  # every voltage at exactly 1.0 pu is the flat start of a net that was
  # never solved: no values
  hasv = any(v -> !isnan(v) && v != 1.0, hv)
  hasv || fill!(hv, NaN)
  brld = loading === nothing ? _heat_branch_loading(net) : loading
  # a net with a voltage state but without branch flows (an import with
  # its state, a net after runpf! alone): loadings from that state
  if loading === nothing && vm === nothing && hasv && all(isnan, brld)
    brld = _heat_branch_loading_from_state(net)
  end
  hl = [_heat_item_load(it, brld) for it in items]
  hasl = any(!isnan, hl)
  heat = hasv || hasl
  if heat
    print(io, _heat_style(), _heat_defs())
    # the colour field of the voltage mode under everything: a fading disc
    # per busbar at its middle; data-r for the mode script, which redraws the
    # discs from run values (heat.jl)
    rf = clamp(width / 40, 15.0, 60.0)
    print(io, "<g class=\"sld-field\" data-r=\"", _sld_num(rf), "\">")
    for (it, v) in zip(items, hv)
      isnan(v) && continue
      xs = [X(x) for (x, _) in it.points]
      ys = [Y(y) for (_, y) in it.points]
      print(io, "<circle cx=\"", _sld_num(sum(extrema(xs)) / 2), "\" cy=\"", _sld_num(sum(extrema(ys)) / 2), "\" r=\"", _sld_num(rf), "\" fill=\"url(#sld-hg", _heat_vstep(v), ")\"/>")
    end
    print(io, "</g>\n")
  end
  # with a heatmap the items go into one group per run of a category (kb
  # lines and transformers, kn busbars, ko the rest), which a mode dims
  kcat(k) = (k === :branch || k === :transformer3w) ? "sld-kb" : k === :node ? "sld-kn" : "sld-ko"
  group = ""
  labels = String[]
  # Every symbol is drawn around its anchor point: a group translated to the
  # anchor holds the attributes of the element, an inner group of class
  # sld-sym the drawing in local coordinates. The zoom script scales sld-sym
  # by 1/zoom (zoom.jl), so a symbol keeps its size on the screen and stays
  # on its anchor while the geometry spreads out.
  sym(content) = string("<g class=\"sld-sym\">", content, "</g>")
  for (j, it) in enumerate(items)
    info = infos[j]
    if heat && kcat(it.kind) != group
      isempty(group) || print(io, "</g>\n")
      group = kcat(it.kind)
      print(io, "<g class=\"", group, "\">\n")
    end
    c = _sld_color(info.vn_kV)
    attrs = it.index == 0 ? "" : string(" data-kind=\"", it.kind, "\" data-index=\"", it.index, "\" style=\"cursor:pointer\"", _heat_attrs(hv[j], hl[j]))
    title = string("<title>", _sld_esc(info.name), "</title>")
    pts = [(X(x), Y(y)) for (x, y) in it.points]
    x0, y0 = first(pts)
    poly(w) = string("<polyline points=\"", join((string(_sld_num(x), ",", _sld_num(y)) for (x, y) in pts), " "), "\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"", w, "\"")
    if it.kind === :wire
      print(io, poly(1), " opacity=\"0.7\"/>\n")
    elseif it.kind === :node
      if length(pts) >= 2
        print(io, poly(5), attrs, ">", title, "</polyline>\n")
      else
        # a junction dot keeps its size around its own middle (sld-mid)
        print(io, "<circle cx=\"", _sld_num(x0), "\" cy=\"", _sld_num(y0), "\" r=\"3\" fill=\"", c, "\"", _sld_with_class(attrs, "sld-mid"), ">", title, "</circle>\n")
      end
      # the bus name above the start of the busbar at 11 screen pixels,
      # drawn by the zoom script from _SLD_LABEL_ZOOM on (zoom.jl)
      push!(labels, string("<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ")\"><text class=\"sld-lbl sld-sym\" y=\"-6\" fill=\"#e6edf3\" font-size=\"11\" font-family=\"sans-serif\" pointer-events=\"none\" style=\"display:none\">", _sld_esc(info.name), "</text></g>\n"))
    elseif it.kind === :branch && length(pts) >= 2
      # a line out of service is drawn dotted (sld-off, zoom.jl); the script
      # of legend.jl adds lines without flow in the run and names them all
      if it.index != 0 && net.branchVec[it.index].status != 1
        print(io, poly(2), _sld_with_class(attrs, "sld-off"), "><title>", _sld_esc(info.name), " (out of service)</title></polyline>\n")
      else
        print(io, poly(2), attrs, ">", title, "</polyline>\n")
      end
    elseif it.kind === :branch || it.kind === :transformer3w
      # transformer symbol at its point, turned by its rotation; an item
      # without element has no sides and draws grey circles
      n = it.kind === :transformer3w ? 3 : 2
      print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ") rotate(", _sld_num(it.rotation), ")\"", attrs, ">", title, "<g class=\"sld-sym\">")
      k6 = r / 6
      offs = n == 2 ? ((0.0, -4.0k6), (0.0, 4.0k6)) : ((0.0, -4.0k6), (-3.5k6, 2.5k6), (3.5k6, 2.5k6))
      for (k, (dx, dy)) in enumerate(offs)
        print(io, "<circle cx=\"", dx, "\" cy=\"", dy, "\" r=\"", _sld_num(r), "\" fill=\"none\" stroke=\"", _sld_side_color(info, k), "\" stroke-width=\"2\" pointer-events=\"all\"/>")
      end
      print(io, "</g></g>\n")
    elseif it.kind === :switch
      # a switch carries no heat class; the square keeps its size around its
      # middle, which is its anchor (sld-mid)
      fill = info.open ? _SLD_BG : (it.index == 0 ? _SLD_WIRE : "#e6edf3")
      print(io, "<rect class=\"sld-mid\" x=\"", _sld_num(x0 - h), "\" y=\"", _sld_num(y0 - h), "\" width=\"", _sld_num(2h), "\" height=\"", _sld_num(2h), "\" fill=\"", fill, "\" stroke=\"#e6edf3\" stroke-width=\"1.5\"", attrs, ">", title, "</rect>\n")
    elseif it.kind === :unit
      if info.unit === :generator || info.unit === :external
        label = info.unit === :external ? "E" : "G"
        print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ")\"", attrs, ">", title, sym(string("<circle r=\"7\" fill=\"", _SLD_BG, "\" stroke=\"", c, "\" stroke-width=\"2\"/><text y=\"3.5\" fill=\"", c, "\" font-size=\"9\" font-family=\"monospace\" text-anchor=\"middle\">", label, "</text>")), "</g>\n")
      else
        print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ") rotate(", _sld_num(it.rotation), ")\"", attrs, ">", title, sym(string("<path d=\"M0,-6 L0,6 M-4,1 L0,6 L4,1\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"1.5\" pointer-events=\"all\"/>")), "</g>\n")
      end
    elseif it.kind === :shunt
      print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ") rotate(", _sld_num(it.rotation), ")\"", attrs, ">", title, sym(string("<path d=\"M-5,-2 L5,-2 M-5,2 L5,2 M0,-7 L0,-2\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"1.5\" pointer-events=\"all\"/>")), "</g>\n")
    end
  end
  isempty(group) || print(io, "</g>\n")
  # labels on top of every symbol, then the heatmap overlay and the scripts
  foreach(l -> print(io, l), labels)
  if heat
    vext = (lo = "", hi = "")
    if hasv
      ilo = argmin(map(v -> isnan(v) ? Inf : v, hv))
      ihi = argmax(map(v -> isnan(v) ? -Inf : v, hv))
      vext = (lo = string(round(hv[ilo]; digits = 3), " pu at ", infos[ilo].name), hi = string(round(hv[ihi]; digits = 3), " pu at ", infos[ihi].name))
    end
    lext = (hi = "", n = 0)
    if hasl
      ihi = argmax(map(v -> isnan(v) ? -Inf : v, hl))
      # count elements, not items: a branch can be drawn as several items
      nover = length(unique((items[j].kind, items[j].index) for j in eachindex(hl) if !isnan(hl[j]) && hl[j] >= 100))
      lext = (hi = string(round(hl[ihi]; digits = 1), " % at ", infos[ihi].name), n = nover)
    end
    print(io, _kv_legend_hud(_heat_overlay(hasv, hasl, vext, lext), items, infos), _SLD_HEAT_SCRIPT)
  end
  heat || print(io, _kv_legend_hud("", items, infos))
  print(io, _SLD_NOFLOW_SCRIPT, _SLD_ZOOM_SCRIPT)
  print(io, "</svg>\n")
  return String(take!(io))
end
