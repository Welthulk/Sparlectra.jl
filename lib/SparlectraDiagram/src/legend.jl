# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/src/legend.jl
# purpose: the legend of the voltage levels: one row per colour of
#          _sld_color (svg.jl) that the diagram draws, with the nominal
#          voltages of the drawn elements of that colour. It sits in the
#          overlay group (class sld-hud) that the zoom script keeps in place
#          (zoom.jl) and hides while a heatmap mode is on (heat.jl), where
#          the colours of the voltage levels are greyed out.

# the nominal voltages in kV that decide the colours of an item as svg.jl
# draws it: the bus voltage of busbars, lines, units and shunts, the side
# voltages of a transformer symbol (NaN for a side without element, drawn
# grey). Terminal connections and switches are not coloured by voltage level
# and give none, nor does a kind svg.jl does not draw.
function _kv_item_levels(it, info)::Vector{Float64}
  k = it.kind
  if k === :node || k === :unit || k === :shunt || (k === :branch && length(it.points) >= 2)
    return [Float64(info.vn_kV)]
  elseif k === :branch || k === :transformer3w
    n = k === :transformer3w ? 3 : 2
    return [j <= length(info.sides_kV) ? Float64(info.sides_kV[j]) : NaN for j = 1:n]
  end
  return Float64[]
end

# a voltage as the legend writes it: whole kV from 100 kV on, one decimal
# below, two decimals below 1 kV (219.99 gives 220, 10.5 stays 10.5)
_kv_round(v::Real)::Float64 = round(v; digits = v >= 100 ? 0 : v >= 1 ? 1 : 2)
_kv_text(v::Real)::String = isinteger(v) ? string(Int(v)) : string(v)

# the rows of the legend as (colour, text), from high to low voltage, the
# grey row of elements without a voltage last. At most four voltages per
# row are listed, more as a range.
function _kv_legend_rows(items, infos)::Vector{Tuple{String,String}}
  levels = Dict{String,Vector{Float64}}()
  for (it, info) in zip(items, infos), v in _kv_item_levels(it, info)
    push!(get!(levels, _sld_color(v), Float64[]), v)
  end
  rows = Tuple{String,String,Float64}[]
  for (c, vs) in levels
    kv = sort(unique(_kv_round.(filter(v -> isfinite(v) && v > 0, vs))); rev = true)
    parts = String[]
    if length(kv) > 4
      push!(parts, string(_kv_text(last(kv)), " to ", _kv_text(first(kv)), " kV"))
    elseif !isempty(kv)
      push!(parts, string(join(_kv_text.(kv), " / "), " kV"))
    end
    any(v -> !(isfinite(v) && v > 0), vs) && push!(parts, "no voltage")
    push!(rows, (c, join(parts, ", "), isempty(kv) ? -Inf : first(kv)))
  end
  sort!(rows; by = r -> r[3], rev = true)
  return [(c, s) for (c, s, _) in rows]
end

# width of the legend panel: about 7 pixels per character of the 12 pixel font
_kv_legend_width(rows)::Int = max(120, round(Int, 52 + 7 * maximum(length(s) for (_, s) in rows)))

# lower right corner of the buttons and the legend at the upper left of the
# picture; the three mode buttons reach to about 240 pixels
_kv_legend_size(rows)::Tuple{Float64,Float64} = isempty(rows) ? (0.0, 0.0) : (max(240.0, 8.0 + _kv_legend_width(rows)), 38.0 + 28 + 16 * length(rows))

# the legend panel at (x, y) of the overlay, in the style of the heatmap
# legends (heat.jl): title, then per row a short thick bar like a busbar in
# the colour and the voltages
function _kv_legend_panel(rows::Vector{Tuple{String,String}}, x::Real, y::Real)::String
  io = IOBuffer()
  w = _kv_legend_width(rows)
  print(io, "<g class=\"sld-leg-kv\" transform=\"translate(", x, ",", y, ")\">")
  print(io, "<rect x=\"0\" y=\"0\" width=\"", w, "\" height=\"", 28 + 16 * length(rows), "\" rx=\"4\" fill=\"#161b22\" fill-opacity=\"0.9\" stroke=\"#30363d\"/>")
  print(io, "<text x=\"10\" y=\"18\" fill=\"#e6edf3\">Voltage levels</text>")
  for (k, (c, s)) in enumerate(rows)
    yk = 18 + 16k
    print(io, "<rect x=\"10\" y=\"", yk - 7, "\" width=\"22\" height=\"5\" fill=\"", c, "\"/><text x=\"40\" y=\"", yk, "\" fill=\"#e6edf3\">", _sld_esc(s), "</text>")
  end
  print(io, "</g>")
  return String(take!(io))
end

# the overlay of svg.jl with the legend of the voltage levels. With a
# heatmap (`overlay` from _heat_overlay) the legend goes into that overlay
# group below the mode buttons, so the zoom script, which keeps the first
# sld-hud group in place, moves it too; a style rule hides it in the
# heatmap modes, where the heat legend takes the same place. Without a
# heatmap (`overlay` empty) it gets an overlay group of its own at the upper
# left; the second class keeps it apart from the heat layer. Returns the
# overlay unchanged when no item is coloured by voltage level.
function _kv_legend_hud(overlay::AbstractString, items, infos)::String
  rows = _kv_legend_rows(items, infos)
  isempty(rows) && return String(overlay)
  if isempty(overlay)
    return string("<g class=\"sld-hud sld-hud-kv\" font-family=\"sans-serif\" font-size=\"12\">", _kv_legend_panel(rows, 8, 8), "</g>\n")
  end
  # the overlay is one group: the legend goes before its closing tag
  k = findlast("</g>", overlay)
  k === nothing && throw(ArgumentError("_kv_legend_hud: the heatmap overlay is not a group"))
  style = "<style>.sld-hv .sld-leg-kv,.sld-hl .sld-leg-kv{display:none}</style>"
  return string(overlay[1:prevind(overlay, first(k))], style, _kv_legend_panel(rows, 8, 38), overlay[first(k):end])
end

# Lines without flow: svg.jl draws a line out of service with class sld-off
# (dotted, zoom.jl), an open coupler too. This script gives the lines in service
# and the closed couplers whose run values on
# the Web UI page (`B`, the value boxes) carry no flow, P and Q zero at both
# ends at the printed precision (a stub to a bus without load, an island
# without supply), the class sld-noflow: solid and pale, so that a closed line
# does not look like an open one. It names both kinds in a row each of the
# voltage level legend. On the SVG alone it names the lines out of service.
const _SLD_NOFLOW_SCRIPT = """
<script><![CDATA[
(function () {
  var NS = 'http://www.w3.org/2000/svg';
  // the boxes of the page script, null on the svg alone
  function boxes() {
    try {
      if (typeof B === 'object' && B !== null) { return B; }
    } catch (e) {
      // ReferenceError: B declared by the page but not yet initialised
    }
    return null;
  }
  // true when every P and Q result row of a line or coupler box is zero as printed
  function noFlow(box) {
    if (!box || !box.rows) { return false; }
    var n = 0;
    for (var i = 0; i < box.rows.length; i++) {
      var r = box.rows[i];
      if (r.length < 3 || !/^[PQ] (at|towards) /.test(r[0])) { continue; }
      var num = String(r[2]).replace(/[^0-9.,eE+\\-]/g, '');
      if (num === '' || /[1-9]/.test(num)) { return false; }
      n++;
    }
    return n > 0;
  }
  function run() {
    var svg = document;
    var b = boxes();
    if (b) {
      for (var key in b) {
        var kind = key.split(':')[0], index = key.slice(kind.length + 1);
        if ((kind !== 'branch' && kind !== 'switch') || !noFlow(b[key])) { continue; }
        // a line is a polyline of kind branch (a transformer is a group)
        var els = svg.querySelectorAll((kind === 'branch' ? 'polyline[data-index="' : 'polyline[data-link="') + index + '"]');
        for (var j = 0; j < els.length; j++) {
          if ((kind === 'switch' || els[j].getAttribute('data-kind') === 'branch') && !els[j].classList.contains('sld-off')) { els[j].classList.add('sld-noflow'); }
        }
      }
    }
    legendRow(svg, 'sld-off', 'out of service: ');
    legendRow(svg, 'sld-noflow', 'no flow: ');
  }
  // one more legend row that names the lines of a class, none without lines
  function legendRow(svg, cls, prefix) {
    var off = svg.querySelectorAll('polyline.' + cls);
    var leg = svg.querySelector('.sld-leg-kv');
    if (!off.length || !leg) { return; }
    var names = [], seen = {};
    for (var k = 0; k < off.length; k++) {
      var t = off[k].querySelector('title');
      var nm = t ? t.textContent.replace(/ \\(out of service\\)\$/, '') : '';
      if (nm && !seen[nm]) { seen[nm] = true; names.push(nm); }
    }
    var text = prefix + names.slice(0, 3).join(', ') + (names.length > 3 ? ' +' + (names.length - 3) + ' more' : '');
    var rect = leg.querySelector('rect');
    // the frame is a rect too, a row added here has a line instead
    var rows = leg.querySelectorAll('rect').length - 1 + leg.querySelectorAll('line').length;
    var y = 18 + 16 * (rows + 1);
    var line = document.createElementNS(NS, 'line');
    line.setAttribute('x1', '10'); line.setAttribute('x2', '32');
    line.setAttribute('y1', String(y - 4)); line.setAttribute('y2', String(y - 4));
    line.setAttribute('class', cls === 'sld-off' ? 'sld-leg-off' : 'sld-leg-noflow');
    var label = document.createElementNS(NS, 'text');
    label.setAttribute('x', '40'); label.setAttribute('y', String(y));
    label.setAttribute('fill', '#e6edf3');
    label.textContent = text;
    leg.appendChild(line);
    leg.appendChild(label);
    rect.setAttribute('height', String(28 + 16 * (rows + 1)));
    rect.setAttribute('width', String(Math.max(parseFloat(rect.getAttribute('width')) || 0, 52 + 7 * text.length)));
  }
  if (document.readyState === 'loading') { document.addEventListener('DOMContentLoaded', run); } else { run(); }
})();
]]></script>
"""
