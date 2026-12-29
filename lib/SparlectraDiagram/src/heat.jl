# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/src/heat.jl
# purpose: the heatmap layer of the diagram. Bus voltages and branch loadings
#          of a solved net become a class per drawn element (a colour step)
#          plus data-vm / data-load; a style sheet colours the steps only
#          while the svg element carries the class of a mode (sld-hv
#          voltage, sld-hl loading), so a mode switch in the browser is one
#          class change. Adds a soft colour field under the busbars, a
#          legend and three mode buttons that stay in place while zooming.

# voltage scale in pu: blue low, cyan, green at 1.0, yellow, red high;
# values outside are clamped. One colour step per 0.01 pu.
const _HEAT_LO = 0.90
const _HEAT_HI = 1.10
const _HEAT_NSTEP = 20
const _HEAT_STOPS = [(0.90, (47, 107, 255)), (0.95, (0, 200, 220)), (1.00, (60, 200, 80)), (1.05, (240, 220, 40)), (1.10, (230, 50, 50))]
# grey of an element without a value in a heatmap mode
const _HEAT_NONE = "#484f58"
# loading classes in percent of the rating: below 80, 80 to 90, 90 to 100,
# from 100 on; the bounds also go into the mode script (run values)
const _LOAD_BOUNDS = [80.0, 90.0, 100.0]
const _LOAD_COLORS = ["#3fb950", "#e3c000", "#f0883e", "#f85149"]
const _LOAD_LABELS = ["below 80 %", "80 to 90 %", "90 to 100 %", "100 % and more"]
# the last line of the loading legend after the count
const _HEAT_NOVER_TEXT = " at 100 % or more, grey: no rating"

function _heat_color(v::Real)::String
  v = clamp(v, _HEAT_LO, _HEAT_HI)
  for k = 1:length(_HEAT_STOPS)-1
    (a, ca), (b, cb) = _HEAT_STOPS[k], _HEAT_STOPS[k+1]
    if v <= b
      t = (v - a) / (b - a)
      return "#" * join(string(round(Int, ca[j] + t * (cb[j] - ca[j])); base = 16, pad = 2) for j = 1:3)
    end
  end
  return "#e63232"
end

# colour step 0.._HEAT_NSTEP of a voltage in pu
_heat_vstep(v::Real)::Int = round(Int, (clamp(v, _HEAT_LO, _HEAT_HI) - _HEAT_LO) / (_HEAT_HI - _HEAT_LO) * _HEAT_NSTEP)
_heat_step_vm(k::Int) = _HEAT_LO + k * (_HEAT_HI - _HEAT_LO) / _HEAT_NSTEP

# loading class 0..3 of a loading in percent
_heat_lclass(p::Real)::Int = p < _LOAD_BOUNDS[1] ? 0 : p < _LOAD_BOUNDS[2] ? 1 : p < _LOAD_BOUNDS[3] ? 2 : 3

# voltage of every bus in pu from the net; NaN without a value or for a
# dead bus (below 0.05 pu)
function _heat_bus_vm(net::Sparlectra.Net)::Vector{Float64}
  return [let v = nd._vm_pu
    (v === nothing || !isfinite(v) || v <= 0.05) ? NaN : Float64(v)
  end for nd in net.nodeVec]
end

# loading of every branch in percent of sn_MVA, the larger end, as the QSTS
# result tables compute it; NaN out of service, without rating or without
# flows (no power flow run yet)
function _heat_branch_loading(net::Sparlectra.Net)::Vector{Float64}
  s(f) = f === nothing ? 0.0 : hypot(something(f.pFlow, 0.0), something(f.qFlow, 0.0))
  out = fill(NaN, length(net.branchVec))
  for (j, br) in enumerate(net.branchVec)
    br.status == 1 || continue
    rating = br.sn_MVA
    (rating === nothing || !isfinite(rating) || rating <= 0.0) && continue
    (br.fBranchFlow === nothing && br.tBranchFlow === nothing) && continue
    out[j] = 100.0 * max(s(br.fBranchFlow), s(br.tBranchFlow)) / rating
  end
  return out
end

# loadings from the bus voltages of a net that carries no branch flows:
# calcNetLosses! on a copy, the net itself stays unchanged
function _heat_branch_loading_from_state(net::Sparlectra.Net)::Vector{Float64}
  c = deepcopy(net)
  Sparlectra.calcNetLosses!(c)
  return _heat_branch_loading(c)
end

# loading of every coupler in percent of its current limit (Sparlectra 2.4),
# NaN without a limit or without a flow
_heat_link_loading(net::Sparlectra.Net)::Vector{Float64} = isdefined(Sparlectra, :linkLoading) ? Float64[Sparlectra.linkLoading(l) for l in net.linkVec] : fill(NaN, length(net.linkVec))

# the heat value of a layout item: voltage of a node, loading of a branch,
# the largest leg loading of a three-winding transformer; NaN otherwise
function _heat_item_vm(it, vm::AbstractVector{<:Real})::Float64
  (it.kind === :node && 1 <= it.index <= length(vm)) || return NaN
  return Float64(vm[it.index])
end

function _heat_item_load(it, ld::AbstractVector{<:Real})::Float64
  if it.kind === :branch
    return 1 <= it.index <= length(ld) ? Float64(ld[it.index]) : NaN
  elseif it.kind === :transformer3w
    v = [Float64(ld[l]) for l in it.legs if 1 <= l <= length(ld) && !isnan(ld[l])]
    return isempty(v) ? NaN : maximum(v)
  end
  return NaN
end

# the attributes of an item for the heatmap: class of the colour step and
# the value; empty without a value
function _heat_attrs(vmv::Float64, ldv::Float64)::String
  isnan(vmv) || return string(" class=\"sld-v", _heat_vstep(vmv), "\" data-vm=\"", round(vmv; digits = 4), "\"")
  isnan(ldv) || return string(" class=\"sld-l", _heat_lclass(ldv), "\" data-load=\"", round(ldv; digits = 1), "\"")
  return ""
end

# style sheet of the modes. Without a mode class on the svg element no rule
# matches and the diagram keeps the colours of its voltage levels. A CSS
# rule overrides the stroke/fill attributes of the drawing, the later of
# two equally specific rules wins (grey for no value first).
function _heat_style()::String
  io = IOBuffer()
  print(io, "<style>\n")
  print(io, ".sld-field,.sld-leg-v,.sld-leg-l{display:none}\n")
  print(io, ".sld-hv .sld-field,.sld-hv .sld-leg-v,.sld-hl .sld-leg-l{display:inline}\n")
  print(io, ".sld-btn{cursor:pointer}\n")
  print(io, "svg:not(.sld-hv):not(.sld-hl) .sld-btn-p rect,.sld-hv .sld-btn-v rect,.sld-hl .sld-btn-l rect{stroke:#58a6ff;fill:#1f2d3d}\n")
  # what a mode does not colour turns grey and dimmed, so no colour of a
  # voltage level reads as a heat value
  print(io, ".sld-hv .sld-ko,.sld-hl .sld-ko{opacity:0.25}.sld-hv .sld-kb,.sld-hl .sld-kn{opacity:0.5}\n")
  print(io, ".sld-hv .sld-kn polyline,.sld-hv .sld-kb polyline,.sld-hv .sld-kb circle,.sld-hl .sld-kn polyline,.sld-hl .sld-kb polyline,.sld-hl .sld-kb circle{stroke:", _HEAT_NONE, "}\n")
  print(io, ".sld-hv .sld-kn circle,.sld-hl .sld-kn circle{fill:", _HEAT_NONE, "}\n")
  print(io, ".sld-hv .sld-ko *,.sld-hl .sld-ko *{stroke:", _HEAT_NONE, "}.sld-hv .sld-ko text,.sld-hl .sld-ko text{fill:", _HEAT_NONE, "}\n")
  for k = 0:_HEAT_NSTEP
    c = _heat_color(_heat_step_vm(k))
    print(io, ".sld-hv polyline.sld-v", k, "{stroke:", c, "}.sld-hv circle.sld-v", k, "{fill:", c, "}\n")
  end
  for (k, c) in enumerate(_LOAD_COLORS)
    print(io, ".sld-hl polyline.sld-l", k - 1, ",.sld-hl g.sld-l", k - 1, " circle{stroke:", c, "}\n")
  end
  # an overloaded line drawn thicker
  print(io, ".sld-hl polyline.sld-l3{stroke-width:4}\n")
  print(io, "</style>\n")
  return String(take!(io))
end

# gradients of the colour field, one per voltage step: the colour in the
# middle fading out to the edge
function _heat_defs()::String
  io = IOBuffer()
  print(io, "<defs>")
  for k = 0:_HEAT_NSTEP
    c = _heat_color(_heat_step_vm(k))
    print(io, "<radialGradient id=\"sld-hg", k, "\"><stop offset=\"0\" stop-color=\"", c, "\" stop-opacity=\"0.35\"/><stop offset=\"1\" stop-color=\"", c, "\" stop-opacity=\"0\"/></radialGradient>")
  end
  print(io, "</defs>\n")
  return String(take!(io))
end

# a button of the overlay at (x, y): mode class, label
function _heat_button(io::IO, x::Real, y::Real, cls::AbstractString, mode::AbstractString, label::AbstractString)
  print(io, "<g class=\"sld-btn ", cls, "\" data-mode=\"", mode, "\" transform=\"translate(", x, ",", y, ")\"><rect width=\"72\" height=\"22\" rx=\"4\" fill=\"#161b22\" stroke=\"#30363d\"/><text x=\"36\" y=\"15\" fill=\"#e6edf3\" text-anchor=\"middle\">", label, "</text></g>")
end

# the overlay in screen position (the zoom script keeps it in place): mode
# buttons for the modes with values, and the legend of each mode with the
# extreme values of the drawn elements
function _heat_overlay(hasv::Bool, hasl::Bool, vext, lext)::String
  io = IOBuffer()
  print(io, "<g class=\"sld-hud\" font-family=\"sans-serif\" font-size=\"12\">")
  x = 8
  for (on, cls, mode, label) in ((true, "sld-btn-p", "", "Plain"), (hasv, "sld-btn-v", "sld-hv", "Voltage"), (hasl, "sld-btn-l", "sld-hl", "Loading"))
    on || continue
    _heat_button(io, x, 8, cls, mode, label)
    x += 78
  end
  # the classes sld-bg, sld-vlo, sld-vhi, sld-lhi, sld-ln and sld-src are
  # the hooks of the mode script: on a page with run values it rewrites the
  # extremes, writes the source of the values into the empty last line and
  # grows the background by that line
  bg(h) = print(io, "<rect class=\"sld-bg\" x=\"0\" y=\"0\" width=\"300\" height=\"", h, "\" rx=\"4\" fill=\"#161b22\" fill-opacity=\"0.9\" stroke=\"#30363d\"/>")
  t(x, y, s; extra = "") = print(io, "<text x=\"", x, "\" y=\"", y, "\" fill=\"#e6edf3\"", extra, ">", _sld_esc(s), "</text>")
  if hasv
    print(io, "<g class=\"sld-leg-v\" transform=\"translate(8,38)\">")
    bg(96)
    t(10, 18, "Bus voltage in pu")
    w = 270 / (_HEAT_NSTEP + 1)
    for k = 0:_HEAT_NSTEP
      print(io, "<rect x=\"", round(10 + k * w; digits = 1), "\" y=\"26\" width=\"", round(w + 0.5; digits = 1), "\" height=\"12\" fill=\"", _heat_color(_heat_step_vm(k)), "\"/>")
    end
    for (v, s) in ((0.90, "0.90"), (0.95, "0.95"), (1.00, "1.00"), (1.05, "1.05"), (1.10, "1.10"))
      t(round(10 + (v - _HEAT_LO) / (_HEAT_HI - _HEAT_LO) * _HEAT_NSTEP * w + w / 2; digits = 1), 52, s; extra = " text-anchor=\"middle\"")
    end
    t(10, 70, string("lowest ", vext.lo); extra = " class=\"sld-vlo\"")
    t(10, 86, string("highest ", vext.hi); extra = " class=\"sld-vhi\"")
    t(10, 102, ""; extra = " class=\"sld-src\"")
    print(io, "</g>")
  end
  if hasl
    print(io, "<g class=\"sld-leg-l\" transform=\"translate(8,38)\">")
    bg(124)
    t(10, 18, "Loading in % of the rating")
    for (k, c) in enumerate(_LOAD_COLORS)
      y = 18 + 16k
      print(io, "<rect x=\"10\" y=\"", y - 9, "\" width=\"22\" height=\"", k == 4 ? 5 : 3, "\" fill=\"", c, "\"/>")
      t(40, y, _LOAD_LABELS[k])
    end
    t(10, 100, string("highest ", lext.hi); extra = " class=\"sld-lhi\"")
    t(10, 116, string(lext.n, _HEAT_NOVER_TEXT); extra = " class=\"sld-ln\"")
    t(10, 132, ""; extra = " class=\"sld-src\"")
    print(io, "</g>")
  end
  print(io, "</g>\n")
  return String(take!(io))
end

# the mode script: the buttons set the class of the svg element; #heat=v or
# #heat=l in the address (also ?heat=) opens a mode directly. The svg is
# found as in the zoom script.
#
# Run values: the line-diagram page of the Web UI draws the net of the case
# file and puts the results of the run as data into a page script after the
# svg (B, the value box rows per "<kind>:<index>", and RUN). On the first
# mode switch the script takes from B the "U pu" result of every busbar and
# the "loading" result of every line, coupler and transformer (the largest leg
# of a three-winding one). A mode with at least one run value shows the run for
# every element (grey where the run has none): colour step, data-vm or
# data-load, the colour field and the legend are rewritten with the steps of
# this file, emitted below. A mode without run values keeps the values of the
# net. The legend names the source in its last line; without B (the svg on
# its own) nothing changes.
const _SLD_HEAT_SCRIPT = """
<script><![CDATA[
(function () {
  var me = document.currentScript;
  var all = document.getElementsByTagName('svg');
  var svg = me ? (me.ownerSVGElement || me.parentNode) : all[all.length - 1];
  if (!svg || !svg.classList) { return; }
  var doc = svg.ownerDocument;
  // the scales of heat.jl
  var LO = $(_HEAT_LO), HI = $(_HEAT_HI), NSTEP = $(_HEAT_NSTEP);
  var LB = [$(join(_LOAD_BOUNDS, ", "))];
  var NOVER = '$(_HEAT_NOVER_TEXT)';
  // round(Int, x) of Julia: to the nearest, ties to even
  function rne(x) {
    var f = Math.floor(x), d = x - f;
    return (d > 0.5 || (d === 0.5 && f % 2 !== 0)) ? f + 1 : f;
  }
  function vstep(v) { return rne((Math.min(Math.max(v, LO), HI) - LO) / (HI - LO) * NSTEP); }
  function lclass(p) {
    var k = 0;
    while (k < LB.length && p >= LB[k]) { k++; }
    return k;
  }
  // a number as Julia prints round(x; digits = d)
  function jr(x, d) {
    var f = Math.pow(10, d), s = String(rne(x * f) / f);
    return /[.e]/.test(s) ? s : s + '.0';
  }
  // B and RUN of the page script, null on the svg alone and before the page
  // script ran
  function page() {
    try {
      if (typeof B === 'object' && B !== null && typeof RUN === 'boolean') { return {boxes: B, run: RUN}; }
    } catch (e) {
      // ReferenceError: B or RUN declared by the page but not yet initialised
    }
    return null;
  }
  // the largest result of the rows labelled lab (several for the legs of a
  // three-winding transformer); NaN for "", "-" and a missing row
  function result(box, lab) {
    var best = NaN;
    if (!box || !box.rows) { return best; }
    for (var i = 0; i < box.rows.length; i++) {
      var r = box.rows[i];
      if (r.length < 3 || r[0] !== lab) { continue; }
      var v = parseFloat(r[2]);
      if (isFinite(v) && !(v <= best)) { best = v; }
    }
    return best;
  }
  // voltage of a bus: none for an isolated or not estimated bus (a state
  // row) and, as in heat.jl, for a dead bus
  function busVm(box) {
    if (!box || !box.rows) { return NaN; }
    for (var i = 0; i < box.rows.length; i++) {
      if (box.rows[i][0] === 'state') { return NaN; }
    }
    var v = result(box, 'U pu');
    return v > 0.05 ? v : NaN;
  }
  // the key of an element in B; the wire of a coupler has the box of its switch
  function key(el) {
    var l = el.getAttribute('data-link');
    return l ? 'switch:' + l : el.getAttribute('data-kind') + ':' + el.getAttribute('data-index');
  }
  function name(el) {
    var t = el.querySelector('title');
    return t ? t.textContent : '';
  }
  function text(leg, cls, s) {
    var t = leg.querySelector(cls);
    if (t) { t.textContent = s; }
  }
  // middle of a busbar as the colour field of heat.jl places its disc
  function middle(el) {
    if (el.tagName.toLowerCase() === 'circle') { return [Number(el.getAttribute('cx')), Number(el.getAttribute('cy'))]; }
    var p = (el.getAttribute('points') || '').trim().split(/[ ,]+/).map(Number);
    var x0 = Infinity, x1 = -Infinity, y0 = Infinity, y1 = -Infinity;
    for (var i = 0; i + 1 < p.length; i += 2) {
      x0 = Math.min(x0, p[i]); x1 = Math.max(x1, p[i]);
      y0 = Math.min(y0, p[i + 1]); y1 = Math.max(y1, p[i + 1]);
    }
    return [(x0 + x1) / 2, (y0 + y1) / 2];
  }
  // run values of one mode (v voltage, l loading) onto the elements
  function useRun(volt, pg) {
    var leg = svg.querySelector(volt ? '.sld-leg-v' : '.sld-leg-l');
    if (!leg) { return; }
    var els = svg.querySelectorAll(volt ? '[data-kind="node"]' : '[data-kind="branch"],[data-kind="transformer3w"],[data-link]');
    var vals = [], any = false, i;
    for (i = 0; i < els.length; i++) {
      var box = pg.boxes[key(els[i])];
      var v = pg.run ? (volt ? busVm(box) : result(box, 'loading')) : NaN;
      vals.push(v);
      if (!isNaN(v)) { any = true; }
    }
    var src = leg.querySelector('.sld-src'), bg = leg.querySelector('.sld-bg');
    if (src && bg) {
      src.textContent = any ? 'values of the run' : 'values of the case file';
      bg.setAttribute('height', String(Number(bg.getAttribute('height')) + 16));
    }
    if (!any) { return; }
    var re = volt ? /^sld-v[0-9]+\$/ : /^sld-l[0-9]+\$/;
    var attr = volt ? 'data-vm' : 'data-load';
    var lo = -1, hi = -1, over = {}, nover = 0;
    var field = volt ? svg.querySelector('.sld-field') : null;
    var rf = field ? field.getAttribute('data-r') : null;
    if (field) { while (field.firstChild) { field.removeChild(field.firstChild); } }
    for (i = 0; i < els.length; i++) {
      var el = els[i], x = vals[i];
      // the step of the case value goes, other classes (the selection mark
      // of the page) stay
      var old = Array.prototype.slice.call(el.classList);
      for (var j = 0; j < old.length; j++) {
        if (re.test(old[j])) { el.classList.remove(old[j]); }
      }
      if (isNaN(x)) { el.removeAttribute(attr); continue; }
      var k = volt ? vstep(x) : lclass(x);
      el.classList.add((volt ? 'sld-v' : 'sld-l') + k);
      el.setAttribute(attr, jr(x, volt ? 4 : 1));
      if (lo < 0 || x < vals[lo]) { lo = i; }
      if (hi < 0 || x > vals[hi]) { hi = i; }
      if (!volt && x >= LB[LB.length - 1]) {
        var id = key(el);
        if (!over[id]) { over[id] = true; nover++; }
      }
      if (field && rf) {
        var m = middle(el), c = doc.createElementNS('http://www.w3.org/2000/svg', 'circle');
        c.setAttribute('cx', jr(m[0], 1));
        c.setAttribute('cy', jr(m[1], 1));
        c.setAttribute('r', rf);
        c.setAttribute('fill', 'url(#sld-hg' + k + ')');
        field.appendChild(c);
      }
    }
    if (volt) {
      text(leg, '.sld-vlo', 'lowest ' + jr(vals[lo], 3) + ' pu at ' + name(els[lo]));
      text(leg, '.sld-vhi', 'highest ' + jr(vals[hi], 3) + ' pu at ' + name(els[hi]));
    } else {
      text(leg, '.sld-lhi', 'highest ' + jr(vals[hi], 1) + ' % at ' + name(els[hi]));
      text(leg, '.sld-ln', nover + NOVER);
    }
  }
  // once per page, on the first mode switch after the page script ran
  var ready = false;
  function prepare() {
    if (ready) { return; }
    var pg = page();
    if (!pg) {
      // the svg alone; while the document still loads the page script may
      // follow, then the next call tries again
      if (doc.readyState !== 'loading') { ready = true; }
      return;
    }
    ready = true;
    useRun(true, pg);
    useRun(false, pg);
  }
  function set(m) {
    if (m) { prepare(); }
    svg.classList.remove('sld-hv', 'sld-hl');
    if (m) { svg.classList.add(m); }
  }
  var btns = svg.querySelectorAll('.sld-btn');
  for (var i = 0; i < btns.length; i++) {
    (function (b) {
      b.addEventListener('click', function (ev) { ev.stopPropagation(); set(b.getAttribute('data-mode')); });
    })(btns[i]);
  }
  var loc = svg.ownerDocument.location;
  var q = loc ? /[#?&]heat=(v|l)/.exec(loc.hash + loc.search) : null;
  if (q) { set(q[1] === 'v' ? 'sld-hv' : 'sld-hl'); }
  // a mode opened from the address runs before the page script defines B:
  // the run values follow once the document is parsed
  if (doc.readyState === 'loading') {
    doc.addEventListener('DOMContentLoaded', function () {
      if (svg.classList.contains('sld-hv') || svg.classList.contains('sld-hl')) { prepare(); }
    });
  }
})();
]]></script>
"""
