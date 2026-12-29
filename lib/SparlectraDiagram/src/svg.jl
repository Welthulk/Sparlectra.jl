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

# --- connections of units and shunts to their busbar -----------------------

const _SldPoint = Tuple{Float64,Float64}

# the drawn busbars per bus and the ends of all terminal connections, in
# picture coordinates
function _sld_bars_and_wires(items, X, Y)
  bars, wires = Dict{Int,Vector{Vector{_SldPoint}}}(), _SldPoint[]
  for it in items
    isempty(it.points) && continue
    pts = _SldPoint[(X(x), Y(y)) for (x, y) in it.points]
    it.kind === :node && it.index != 0 && push!(get!(Vector{Vector{_SldPoint}}, bars, it.index), pts)
    it.kind === :wire && push!(wires, first(pts), last(pts))
  end
  return bars, wires
end

# the bus of a unit or shunt item, 0 for an item without element
function _sld_bus(net, it)::Int
  it.index == 0 && return 0
  return it.kind === :unit ? Sparlectra.getPosumerBusIndex(net.prosumpsVec[it.index]) : Int(net.shuntVec[it.index].busIdx)
end

# the point of the busbars of a bus next to p, nothing when none is drawn
function _sld_foot(bus::Int, p::_SldPoint, bars)::Union{Nothing,_SldPoint}
  best, dist = nothing, Inf
  for pts in get(bars, bus, Vector{_SldPoint}[]), k in 1:max(1, length(pts) - 1)
    (x1, y1), (x2, y2) = pts[k], pts[min(k + 1, length(pts))]
    l2 = (x2 - x1)^2 + (y2 - y1)^2
    t = l2 == 0.0 ? 0.0 : clamp(((p[1] - x1) * (x2 - x1) + (p[2] - y1) * (y2 - y1)) / l2, 0.0, 1.0)
    q = (x1 + t * (x2 - x1), y1 + t * (y2 - y1))
    d = hypot(p[1] - q[1], p[2] - q[2])
    d < dist && ((best, dist) = (q, d))
  end
  return best
end

# the coupler (index of its bus link) whose symbol lies on the wire `pts`, 0 for
# a plain terminal connection; `couplers` holds the symbol points
function _sld_wire_link(pts::Vector{_SldPoint}, couplers::Vector{Tuple{_SldPoint,Int}})::Int
  bars = Dict(1 => [pts])
  k = findfirst(((p, _),) -> (q = _sld_foot(1, p, bars); hypot(p[1] - q[1], p[2] - q[2]) < 1.0), couplers)
  return k === nothing ? 0 : couplers[k][2]
end

# the line from the busbar to a unit or shunt, unless the layout itself draws
# a terminal connection that ends at the symbol
function _sld_connection(foot::Union{Nothing,_SldPoint}, p::_SldPoint, wires::Vector{_SldPoint}, color::AbstractString)::String
  foot === nothing && return ""
  any(w -> hypot(w[1] - p[1], w[2] - p[2]) < 12.0, wires) && return ""
  return string("<polyline class=\"sld-con\" points=\"", _sld_num(foot[1]), ",", _sld_num(foot[2]), " ", _sld_num(p[1]), ",", _sld_num(p[2]), "\" fill=\"none\" stroke=\"", color, "\" stroke-width=\"2\" pointer-events=\"none\"/>\n")
end

# the arrow of an infeed: on its connection, from the circle to the busbar,
# in the local coordinates of the symbol
function _sld_infeed_arrow(foot::Union{Nothing,_SldPoint}, p::_SldPoint, color::AbstractString)::String
  (foot === nothing || foot == p) && return ""
  a = rad2deg(atan(foot[2] - p[2], foot[1] - p[1]))
  return string("<path class=\"sld-in\" transform=\"rotate(", _sld_num(a), ")\" d=\"M9,-4 L17,0 L9,4 Z\" fill=\"", color, "\"/>")
end

"""
    netDiagramSVG(net; diagram = 1, width = 1600, vm = nothing, loading = nothing) -> String

Diagram number `diagram` of `net.layout` as an SVG document: busbars and
lines as drawn in the layout, transformers as two circles (a three-winding
transformer as three), loads as arrows, generators and network injections as
circles with an arrow to the busbar, shunts as a capacitor sign (each joined
to its busbar, also when the layout draws no connection), switches as squares (hollow when open),
terminal connections as thin grey lines, the one through a coupler like a
line (dotted when the coupler is open); colours by voltage level, the
layout scaled to `width` pixels. Every object that refers to an element of
the net (`LayoutItem.index != 0`) carries `data-kind` and `data-index` (its
index in the net) and its name as tooltip, so a page can attach values to
it; terminal connections carry neither, the line of a coupler carries
`data-link`, the index of its bus link. A switch with an mRID
(`LayoutItem.mrid`) carries `data-mrid` and `data-open` as well, also one
the import did not keep (`data-index="0"`, the mRID as tooltip), so a page
can operate it. In a browser a script inside the
SVG zooms with the mouse wheel and pans by dragging, like a map: positions,
routes and busbar lengths spread out, while symbols, line and busbar widths
and texts keep their size on the screen; made smaller than drawn (down to a
tenth) they shrink with it. The bus names show from threefold
zoom on, and in an HTML page three buttons (zoom in, zoom out, whole
diagram) appear at the lower left. `#zoom=4@x,y` in the address opens the
diagram fourfold around the point (x, y) of the SVG. Throws `ArgumentError`
when the net has no layout, no diagram of that number, or the diagram has
no points.

Heatmap: when the net carries bus voltages (`vm` in pu per bus, default the
voltages of the net) or branch loadings (`loading` in percent of `sn_MVA`
per branch, default from the branch flows of the net as `calcNetLosses!`
leaves them, with the couplers that have a current limit; a net with voltages but without flows, as after `runpf!` alone
or an import with a state, gets them computed on a copy), busbars carry
`data-vm` and lines, couplers and transformers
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
dotted; in an HTML page with run values a line in service or closed coupler
whose printed P and Q are all zero is drawn solid and pale. A legend row each
names these lines.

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
  # draw order: connections first, symbols on top
  order = Dict(:wire => 1, :branch => 2, :node => 3, :transformer3w => 4, :shunt => 5, :unit => 5, :switch => 6)
  items = sort(d.items; by = it -> get(order, it.kind, 9))
  infos = [Sparlectra.layout_item_info(net, it) for it in items]
  # a drawing that reaches under the mode buttons and the legend at the upper
  # left starts below them
  (wl, hl0) = _kv_legend_size(_kv_legend_rows(items, infos))
  covered = any(items) do it
    xs, ys = extrema(first, it.points; init = (Inf, -Inf)), extrema(last, it.points; init = (Inf, -Inf))
    m + (xs[1] - xmin) * s < wl && (L.y_down ? ys[1] - ymin : ymax - ys[2]) * s + m < hl0
  end
  top = covered ? hl0 + 14.0 : m
  height = (ymax - ymin) * s + top + m
  # symbols grow with the scale of the layout (DL draws them at about four
  # units), between 6 and 14 pixels
  r = clamp(1.8 * s, 6.0, 14.0)
  # switches are smaller than DL draws them on dense diagrams
  h = clamp(1.2 * s, 3.0, 5.0)
  X(x) = m + (x - xmin) * s
  Y(y) = L.y_down ? top + (y - ymin) * s : top + (ymax - y) * s
  io = IOBuffer()
  print(io, "<svg xmlns=\"http://www.w3.org/2000/svg\" width=\"", _sld_num(width), "\" height=\"", _sld_num(height), "\" viewBox=\"0 0 ", _sld_num(width), " ", _sld_num(height), "\" style=\"background:", _SLD_BG, "\">\n")
  # symbols, widths and texts keep their screen size while zooming (zoom.jl)
  print(io, _SLD_MAP_STYLE)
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
  # the coupler a wire is drawn for, 0 for any other item
  couplers = Tuple{_SldPoint,Int}[((X(it.points[1][1]), Y(it.points[1][2])), it.index) for it in items if it.kind === :switch && it.index != 0 && !isempty(it.points)]
  links = [it.kind === :wire ? _sld_wire_link(_SldPoint[(X(x), Y(y)) for (x, y) in it.points], couplers) : 0 for it in items]
  lkld = loading === nothing ? _heat_link_loading(net) : fill(NaN, length(net.linkVec))
  hl = [l == 0 ? _heat_item_load(it, brld) : lkld[l] for (it, l) in zip(items, links)]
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
  bars, wires = _sld_bars_and_wires(items, X, Y)
  for (j, it) in enumerate(items)
    info = infos[j]
    link = links[j]
    cat = link == 0 ? kcat(it.kind) : "sld-kb"
    if heat && cat != group
      isempty(group) || print(io, "</g>\n")
      group = cat
      print(io, "<g class=\"", group, "\">\n")
    end
    c = _sld_color(link == 0 ? info.vn_kV : net.nodeVec[net.linkVec[link].fromBus].comp.cVN)
    attrs = it.index == 0 ? "" : string(" data-kind=\"", it.kind, "\" data-index=\"", it.index, "\" style=\"cursor:pointer\"", _heat_attrs(hv[j], hl[j]))
    title = string("<title>", _sld_esc(info.name), "</title>")
    pts = [(X(x), Y(y)) for (x, y) in it.points]
    x0, y0 = first(pts)
    points = join((string(_sld_num(x), ",", _sld_num(y)) for (x, y) in pts), " ")
    poly(w) = string("<polyline points=\"", points, "\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"", w, "\"")
    # A thin line, a small square and a dot are hard to hit with the mouse.
    # Each gets an invisible, wider pointer target right before it (class
    # sld-hit, zoom.jl): it shows the same tooltip, lights the element up
    # under the pointer, and a page takes a click on it for the element that
    # follows. Symbols carry theirs inside their group (sld-pad).
    hitline(tip) = string("<polyline class=\"sld-hit\" points=\"", points, "\" fill=\"none\" stroke=\"#fff\" stroke-width=\"", _SLD_HIT_WIDTH, "\" pointer-events=\"stroke\">", tip, "</polyline>\n")
    pad = isempty(attrs) ? "" : string("<circle class=\"sld-pad\" r=\"", _SLD_HIT_RADIUS, "\" fill=\"none\" pointer-events=\"all\"/>")
    if link != 0
      ln = net.linkVec[link]
      open = ln.status != 1
      tip = string("<title>", _sld_esc(ln.cName), open ? " (open)" : "", "</title>")
      print(io, hitline(tip), poly(2), " data-link=\"", link, "\" style=\"cursor:pointer\"", open ? " class=\"sld-off\"" : _heat_attrs(NaN, hl[j]), ">", tip, "</polyline>\n")
    elseif it.kind === :wire
      print(io, poly(1), " opacity=\"0.7\"/>\n")
    elseif it.kind === :node
      if length(pts) >= 2
        print(io, isempty(attrs) ? "" : hitline(title), poly(5), attrs, ">", title, "</polyline>\n")
      else
        # a junction dot keeps its size around its own middle (sld-mid)
        isempty(attrs) || print(io, "<circle class=\"sld-hit sld-mid\" cx=\"", _sld_num(x0), "\" cy=\"", _sld_num(y0), "\" r=\"", _SLD_HIT_RADIUS - 2, "\" fill=\"none\" pointer-events=\"all\">", title, "</circle>\n")
        print(io, "<circle cx=\"", _sld_num(x0), "\" cy=\"", _sld_num(y0), "\" r=\"3\" fill=\"", c, "\"", _sld_with_class(attrs, "sld-mid"), ">", title, "</circle>\n")
      end
      # the bus name above the start of the busbar at 11 screen pixels,
      # drawn by the zoom script from _SLD_LABEL_ZOOM on (zoom.jl)
      push!(labels, string("<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ")\"><text class=\"sld-lbl sld-sym\" y=\"-6\" fill=\"#e6edf3\" font-size=\"11\" font-family=\"sans-serif\" pointer-events=\"none\" style=\"display:none\">", _sld_esc(info.name), "</text></g>\n"))
    elseif it.kind === :branch && length(pts) >= 2
      # a line out of service is drawn dotted (sld-off, zoom.jl); the script
      # of legend.jl marks lines without flow in the run and names both kinds
      if it.index != 0 && net.branchVec[it.index].status != 1
        tip = string("<title>", _sld_esc(info.name), " (out of service)</title>")
        print(io, hitline(tip), poly(2), _sld_with_class(attrs, "sld-off"), ">", tip, "</polyline>\n")
      else
        print(io, isempty(attrs) ? "" : hitline(title), poly(2), attrs, ">", title, "</polyline>\n")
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
      # middle, which is its anchor (sld-mid). With an mRID it names itself
      # and its position (data-mrid, data-open), also without element, so a
      # page can operate it; such a switch is clickable like an element
      fill = info.open ? _SLD_BG : (it.index == 0 ? _SLD_WIRE : "#e6edf3")
      swattrs = attrs
      if !isempty(it.mrid)
        it.index == 0 && (swattrs = string(" data-kind=\"switch\" data-index=\"0\" style=\"cursor:pointer\""))
        swattrs = string(swattrs, " data-mrid=\"", _sld_esc(it.mrid), "\" data-open=\"", info.open, "\"")
      end
      swtitle = it.index == 0 && !isempty(it.mrid) ? string("<title>", _sld_esc(it.mrid), info.open ? " (open)" : "", "</title>") : title
      hs = h + 5.0
      isempty(swattrs) || print(io, "<rect class=\"sld-hit sld-mid\" x=\"", _sld_num(x0 - hs), "\" y=\"", _sld_num(y0 - hs), "\" width=\"", _sld_num(2hs), "\" height=\"", _sld_num(2hs), "\" fill=\"none\" pointer-events=\"all\">", swtitle, "</rect>\n")
      print(io, "<rect class=\"sld-mid\" x=\"", _sld_num(x0 - h), "\" y=\"", _sld_num(y0 - h), "\" width=\"", _sld_num(2h), "\" height=\"", _sld_num(2h), "\" fill=\"", fill, "\" stroke=\"#e6edf3\" stroke-width=\"1.5\"", swattrs, ">", swtitle, "</rect>\n")
    elseif it.kind === :unit
      foot = _sld_foot(_sld_bus(net, it), (x0, y0), bars)
      print(io, _sld_connection(foot, (x0, y0), wires, c))
      if info.unit === :generator || info.unit === :external
        label = info.unit === :external ? "E" : "G"
        print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ")\"", attrs, ">", title, sym(string(pad, _sld_infeed_arrow(foot, (x0, y0), c), "<circle r=\"7\" fill=\"", _SLD_BG, "\" stroke=\"", c, "\" stroke-width=\"2\"/><text y=\"3.5\" fill=\"", c, "\" font-size=\"9\" font-family=\"monospace\" text-anchor=\"middle\">", label, "</text>")), "</g>\n")
      else
        print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ") rotate(", _sld_num(it.rotation), ")\"", attrs, ">", title, sym(string(pad, "<path d=\"M0,-6 L0,6 M-4,1 L0,6 L4,1\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"1.5\" pointer-events=\"all\"/>")), "</g>\n")
      end
    elseif it.kind === :shunt
      print(io, _sld_connection(_sld_foot(_sld_bus(net, it), (x0, y0), bars), (x0, y0), wires, c))
      print(io, "<g transform=\"translate(", _sld_num(x0), ",", _sld_num(y0), ") rotate(", _sld_num(it.rotation), ")\"", attrs, ">", title, sym(string(pad, "<rect x=\"-5\" y=\"-2\" width=\"10\" height=\"4\" fill=\"", _SLD_BG, "\"/><path d=\"M-5,-2 L5,-2 M-5,2 L5,2 M0,-7 L0,-2\" fill=\"none\" stroke=\"", c, "\" stroke-width=\"1.5\" pointer-events=\"all\"/>")), "</g>\n")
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
      nover = length(unique((items[j].kind, items[j].index, links[j]) for j in eachindex(hl) if !isnan(hl[j]) && hl[j] >= 100))
      lext = (hi = string(round(hl[ihi]; digits = 1), " % at ", links[ihi] == 0 ? infos[ihi].name : net.linkVec[links[ihi]].cName), n = nover)
    end
    print(io, _kv_legend_hud(_heat_overlay(hasv, hasl, vext, lext), items, infos), _SLD_HEAT_SCRIPT)
  end
  heat || print(io, _kv_legend_hud("", items, infos))
  print(io, _SLD_NOFLOW_SCRIPT, _SLD_ZOOM_SCRIPT)
  print(io, "</svg>\n")
  return String(take!(io))
end
