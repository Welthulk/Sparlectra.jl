# SPDX-License-Identifier: AGPL-3.0-or-later
# Copyright 2023-2026 Udo Schmitz
#
# file: lib/SparlectraDiagram/src/zoom.jl
# purpose: zoom and pan of a diagram in the browser: a script inside the SVG
#          that moves its viewBox. Mouse wheel zooms around the pointer,
#          dragging pans, the bus names (class sld-lbl) show from
#          _SLD_LABEL_ZOOM on. The zoom works like a map: the script sets
#          the CSS property --sld-s = 1/zoom on the svg element, and a style
#          sheet scales symbols, line widths and texts by it, so they keep
#          their screen size while the geometry spreads out. In an HTML page
#          it adds three buttons (zoom in, zoom out, whole diagram) at the
#          lower left. A drag does not count as a click, so the click
#          handler of a page (value boxes) only sees real clicks.

# zoom factor from which the bus names are drawn
const _SLD_LABEL_ZOOM = 3.0
# largest zoom factor
const _SLD_MAX_ZOOM = 80.0
# smallest zoom factor: a tenth of the width drawn at first
const _SLD_MIN_ZOOM = 0.1
# width of the pointer target of a line and radius of that of a symbol, in
# pixels on the screen
const _SLD_HIT_WIDTH = 12
const _SLD_HIT_RADIUS = 11

# The style sheet of the map zoom. --sld-s is 1/zoom, set by the zoom script
# on the svg element; without the script (an SVG file in an image viewer) it
# is 1 and the diagram looks as drawn.
# - sld-sym: a group without own transform inside a group translated to the
#   anchor of a symbol. A CSS transform of an SVG element scales around the
#   origin of its local user space (transform-origin 0 0), which is the
#   anchor, so the symbol stays on it.
# - sld-mid: a symbol drawn around its middle in absolute coordinates (switch
#   square, junction dot) scales around the middle of its own box.
# - polylines (wires, lines, busbars): the width in user units times 1/zoom
#   is the same width on the screen at every zoom. Selected by the width
#   attribute svg.jl draws (1, 2, 5); the thicker overloaded line of the
#   loading mode (heat.jl, 4) is repeated here with a higher specificity.
# - sld-hit, sld-pad: the invisible pointer targets svg.jl draws before a
#   thin element (sld-hit) and inside a symbol (sld-pad). They keep their
#   size on the screen like the element and are never painted, also not by
#   a rule that colours every element of a group (heat.jl). The element
#   under the pointer is drawn thicker.
# A zoom step changes one property on the svg element, no script loop over
# the elements.
const _SLD_MAP_STYLE = """
<style>
.sld-sym{transform-origin:0 0;transform:scale(var(--sld-s,1))}
.sld-mid{transform-box:fill-box;transform-origin:center;transform:scale(var(--sld-s,1))}
polyline[stroke-width="1"]{stroke-width:calc(1px*var(--sld-s,1))}
polyline[stroke-width="2"]{stroke-width:calc(2px*var(--sld-s,1))}
polyline[stroke-width="5"]{stroke-width:calc(5px*var(--sld-s,1))}
svg.sld-hl polyline.sld-l3{stroke-width:calc(4px*var(--sld-s,1))}
polyline.sld-off{stroke:#e6edf3 !important;stroke-width:calc(4px*var(--sld-s,1)) !important;stroke-linecap:round;stroke-dasharray:0 calc(8px*var(--sld-s,1))}
.sld-leg-off{stroke:#e6edf3;stroke-width:4;stroke-linecap:round;stroke-dasharray:0 8}
polyline.sld-noflow:not(.ld-chg){stroke-opacity:.6}
.sld-leg-noflow{stroke:#e6edf3;stroke-width:2;stroke-opacity:.6}
polyline.sld-hit{stroke-width:calc($(_SLD_HIT_WIDTH)px*var(--sld-s,1))}
.sld-hit,.sld-pad{stroke-opacity:0 !important;fill-opacity:0 !important;cursor:pointer}
.sld-hit:hover+polyline,polyline[data-kind]:hover,polyline[data-link]:hover{stroke-width:calc(5px*var(--sld-s,1)) !important;stroke-opacity:1}
.sld-hit:hover+polyline[stroke-width="5"],polyline[stroke-width="5"][data-kind]:hover{stroke-width:calc(8px*var(--sld-s,1)) !important}
.sld-hit:hover+rect,rect[data-kind]:hover,g[data-kind]:hover .sld-sym>:not(.sld-pad):not(text){stroke-width:3px}
.sld-hit:hover+circle,circle[data-kind]:hover{stroke:#e6edf3;stroke-width:3px}
</style>
"""

const _SLD_ZOOM_SCRIPT = """
<script><![CDATA[
(function () {
  // the svg element of this script; without currentScript the svg parsed
  // last, which is this one while the parser runs its script
  var me = document.currentScript;
  var all = document.getElementsByTagName('svg');
  var svg = me ? (me.ownerSVGElement || me.parentNode) : all[all.length - 1];
  if (!svg || !svg.viewBox || !svg.viewBox.baseVal) { return; }
  var W = svg.viewBox.baseVal.width, H = svg.viewBox.baseVal.height;
  var vb = {x: 0, y: 0, w: W, h: H};
  var labels = svg.querySelectorAll('.sld-lbl');
  // the overlay of the heatmap (heat.jl) keeps its screen position
  var hud = svg.querySelector('.sld-hud');
  var shown = null, scale = null, frame = 0;
  function apply() {
    svg.setAttribute('viewBox', vb.x + ' ' + vb.y + ' ' + vb.w + ' ' + vb.h);
    // symbols, widths and texts scale by 1/zoom (_SLD_MAP_STYLE); set only
    // on a change of the zoom, it restyles every element, a pan does not.
    // Below the first size they shrink with the drawing, or they would
    // cover each other
    var s = Math.min(1, vb.w / W);
    if (s !== scale) {
      scale = s;
      svg.style.setProperty('--sld-s', String(scale));
    }
    if (hud) { hud.setAttribute('transform', 'translate(' + vb.x + ',' + vb.y + ') scale(' + vb.w / W + ')'); }
    var show = W / vb.w >= $(_SLD_LABEL_ZOOM);
    if (show !== shown) {
      shown = show;
      for (var i = 0; i < labels.length; i++) { labels[i].style.display = show ? '' : 'none'; }
    }
  }
  // wheel and drag events draw once per frame: a touchpad sends several
  // events per frame, each would restyle the whole diagram
  function later() {
    if (frame) { return; }
    if (!window.requestAnimationFrame) { apply(); return; }
    frame = window.requestAnimationFrame(function () { frame = 0; apply(); });
  }
  // enlarged, the view stays inside the drawing; made smaller, the drawing
  // stays inside the view
  function clamp() {
    vb.x = Math.min(Math.max(vb.x, Math.min(0, W - vb.w)), Math.max(0, W - vb.w));
    vb.y = Math.min(Math.max(vb.y, Math.min(0, H - vb.h)), Math.max(0, H - vb.h));
  }
  // the part of the svg that the window shows, as fractions of its box
  function visible() {
    var r = svg.getBoundingClientRect();
    function part(a, len, size) {
      var lo = Math.min(1, Math.max(0, -a / len)), hi = Math.min(1, Math.max(0, (size - a) / len));
      return hi > lo ? {mid: (lo + hi) / 2, len: hi - lo} : {mid: 0.5, len: 1};
    }
    return {x: part(r.left, r.width || 1, window.innerWidth), y: part(r.top, r.height || 1, window.innerHeight)};
  }
  // zoom around the middle of the window; a drawing that fits into the
  // window stands in its middle
  function zoom(f) {
    var nw = Math.min(W / $(_SLD_MIN_ZOOM), Math.max(W / $(_SLD_MAX_ZOOM), vb.w / f));
    var v = visible(), px = vb.x + v.x.mid * vb.w, py = vb.y + v.y.mid * vb.h;
    vb.w = nw;
    vb.h = nw * H / W;
    if (W <= vb.w * v.x.len) { px = W / 2; }
    if (H <= vb.h * v.y.len) { py = H / 2; }
    vb.x = px - v.x.mid * vb.w;
    vb.y = py - v.y.mid * vb.h;
    clamp();
    later();
  }
  // the whole diagram in the visible part of the window: made smaller when
  // the picture is higher than the window
  function reset() {
    var r = svg.getBoundingClientRect(), z = 1;
    var free = window.innerHeight - Math.max(0, r.top + window.pageYOffset);
    if (r.height > 0 && free > 0) { z = Math.max($(_SLD_MIN_ZOOM), Math.min(1, free / r.height)); }
    window.scrollTo(0, 0);
    vb = {x: (W - W / z) / 2, y: 0, w: W / z, h: H / z};
    apply();
  }
  // zoom factor z with the point p of the svg in the middle
  function center(z, p) {
    vb.w = Math.min(W / $(_SLD_MIN_ZOOM), Math.max(W / $(_SLD_MAX_ZOOM), W / z));
    vb.h = vb.w * H / W;
    vb.x = p.x - vb.w / 2;
    vb.y = p.y - vb.h / 2;
    clamp();
    apply();
  }
  svg.addEventListener('wheel', function (ev) {
    ev.preventDefault();
    zoom(ev.deltaY < 0 ? 1.25 : 0.8);
  }, {passive: false});
  var drag = null, moved = false;
  svg.addEventListener('mousedown', function (ev) {
    if (ev.button !== 0) { return; }
    var r = svg.getBoundingClientRect();
    drag = {cx: ev.clientX, cy: ev.clientY, x: vb.x, y: vb.y, sx: vb.w / r.width, sy: vb.h / r.height};
    moved = false;
    ev.preventDefault();
  });
  window.addEventListener('mousemove', function (ev) {
    if (!drag) { return; }
    var dx = ev.clientX - drag.cx, dy = ev.clientY - drag.cy;
    // a hand that shakes a little while it clicks does not pan
    if (!moved && Math.abs(dx) + Math.abs(dy) < 6) { return; }
    moved = true;
    svg.style.cursor = 'grabbing';
    vb.x = drag.x - dx * drag.sx;
    vb.y = drag.y - dy * drag.sy;
    clamp();
    later();
  });
  window.addEventListener('mouseup', function () { drag = null; svg.style.cursor = ''; });
  // the click that ends a drag opens no value box
  svg.addEventListener('click', function (ev) {
    if (moved) { moved = false; ev.stopPropagation(); ev.preventDefault(); }
  }, true);
  apply();
  // #zoom=4@x,y in the address (also ?zoom=) opens the diagram fourfold
  // around the point (x, y) of the svg, without @x,y around its middle
  var loc = svg.ownerDocument.location;
  var q = loc ? /[#?&]zoom=([0-9.]+)(?:@(-?[0-9.]+),(-?[0-9.]+))?/.exec(loc.hash + loc.search) : null;
  if (q && parseFloat(q[1]) > 0) {
    center(parseFloat(q[1]), q[2] ? {x: parseFloat(q[2]), y: parseFloat(q[3])} : {x: W / 2, y: H / 2});
  }
  var body = svg.ownerDocument.body;
  if (!body) { return; }
  var bar = svg.ownerDocument.createElement('div');
  bar.style.cssText = 'position:fixed;left:10px;bottom:10px;display:flex;gap:4px;align-items:center;z-index:4;font:12px sans-serif;color:#8b949e';
  function button(text, title, act) {
    var b = svg.ownerDocument.createElement('button');
    b.type = 'button';
    b.textContent = text;
    b.title = title;
    b.style.cssText = 'min-width:30px;height:26px;background:#161b22;color:#e6edf3;border:1px solid #30363d;border-radius:4px;cursor:pointer';
    b.addEventListener('click', act);
    bar.appendChild(b);
  }
  button('+', 'Zoom in', function () { zoom(1.5); });
  button('\\u2212', 'Zoom out', function () { zoom(1 / 1.5); });
  button('\\u25a1', 'Whole diagram', reset);
  var hint = svg.ownerDocument.createElement('span');
  hint.textContent = 'wheel: zoom, drag: pan, names from ' + $(_SLD_LABEL_ZOOM) + 'x';
  bar.appendChild(hint);
  body.appendChild(bar);
})();
]]></script>
"""
