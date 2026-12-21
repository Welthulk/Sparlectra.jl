# [Line diagram drawing](@id line_diagram_drawing)

Line diagram drawing is not part of the open-source package. It is
available on request.

The drawing is a package of its own, SparlectraDiagram
([`lib/SparlectraDiagram`](https://github.com/Welthulk/Sparlectra.jl/tree/main/lib/SparlectraDiagram)
of the Sparlectra repository, AGPL-3.0-or-later, other licence terms on
request). Sparlectra and SparlectraApp 2.0 do not depend on it: the Web UI
draws the diagram when the package is installed in its environment and
`SPARLECTRA_LINE_DIAGRAM=SparlectraDiagram` is set; otherwise the **Line
diagram** buttons open an info box.

What Sparlectra itself provides:

- the single-line diagram layout of a case on `net.layout`: read from the
  DL profile of a CGMES delivery ([Diagram layout](@ref cgmes_layout)) and
  from the block `sparlectra.layout` of an SCF file
  ([Diagram layout](@ref scf_layout)), written by `exportSCF`;
- the registration point for a renderer, [`register_layout_renderer!`](@ref),
  with its contract and the network data of one drawn object,
  [`layout_item_info`](@ref) ([Drawing the layout](@ref layout_renderer));
- the **Line diagram** buttons of the Web UI on the Case page and on a run
  result page ([Line diagram](@ref webui_line_diagram)). Without a
  registered renderer they open an info box that links to this page.

A renderer package registers itself through `register_layout_renderer!`
when it is loaded and draws a diagram, in the Web UI with the set values of an element and the
results of a run on click. It is chosen with `SPARLECTRA_LINE_DIAGRAM=<package>`: when
Julia finds the named package through the load path, the Web UI start
script, the sysimage and the app load it; unset, empty or `off` leaves the
renderer out ([Sysimage](sysimage.md#Line-diagram-renderer)).
