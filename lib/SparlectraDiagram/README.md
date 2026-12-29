# SparlectraDiagram.jl

Draws the single-line diagram layout of a [Sparlectra.jl](https://github.com/Welthulk/Sparlectra.jl)
network as SVG. Sparlectra reads the layout from the DL profile of a CGMES
delivery or from the `sparlectra.layout` block of an SCF file and keeps it
on `net.layout`; this package draws it.

![Line diagram of the demo case sp_case118, buses coloured by voltage](docs/images/line_diagram_sp_case118_voltage.png)

The demo case `sp_case118` of Sparlectra after a power flow, in the voltage
mode of the heatmap.

## Installation

```julia
using Pkg
Pkg.add(["Sparlectra", "SparlectraDiagram"])
```

It needs Julia 1.12 or newer and Sparlectra 2.0. The example loads both
packages, so both go into the environment.

## Usage

A case that ships with Sparlectra, solved and drawn:

```julia
using Sparlectra, SparlectraDiagram

case = joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json")
net = importSCF(case)          # the case file carries a layout block
runpf!(net)
calcNetLosses!(net)
write("sp_case14.svg", netDiagramSVG(net; width = 1200))
```

Open `sp_case14.svg` in a browser: the wheel zooms, dragging moves the
section, and the buttons **Voltage** and **Loading** colour the diagram with
the result of the power flow.

| Voltage | Loading |
|---|---|
| ![sp_case14, buses coloured by voltage](docs/images/line_diagram_sp_case14_voltage.png) | ![sp_case118, branches coloured by loading](docs/images/line_diagram_sp_case118_loading.png) |

The pictures are made by `docs/make_screenshots.jl`. A CGMES delivery with a
DL profile is drawn the same way; the CGMES import is in SparlectraAdapters
(`importCGMES`).

`netDiagramSVG(net; diagram = 1, width = 1600)` returns diagram number
`diagram` of `net.layout` as one SVG document, scaled to `width` pixels:

| Object | Drawn as |
|---|---|
| bus | busbar as drawn in the layout, a dot for a single point |
| line | polyline |
| two-winding transformer | two circles, each in the colour of its side |
| three-winding transformer | three circles, one per leg |
| switch | square, hollow when open |
| load | arrow |
| generator, network injection | circle with `G` or `E` |
| shunt | capacitor sign |
| terminal connection | thin grey line |

Colours follow the nominal voltage: red from 300 kV, green from 200 kV,
blue from 60 kV, yellow from 1 kV, grey below and without a voltage. Every
object that refers to an element of the net carries the attributes
`data-kind` and `data-index` (its index in the net) and its name as tooltip,
so a page can attach values to it; terminal connections carry neither. A
switch with an mRID also carries `data-mrid` and `data-open`; one the
import did not keep as a link is drawn with `data-index="0"`.
`ArgumentError` when the net has no layout, no diagram of that number, or
the diagram has no points.

A legend at the upper left lists the voltage levels of the drawing: one row
per colour with the nominal voltages of the drawn elements (for example
`380 kV`, `110 / 138 kV`), a grey row `no voltage` only when such elements
are drawn. It keeps its place while zooming and hides in the heatmap modes.

A line out of service is drawn dotted, so it is found quickly; the legend row
`out of service` names these lines. In the Web UI page of a run a line in
service whose P and Q are all zero is drawn solid and pale, named in the
legend row `no flow`.

The example `examples/line_diagram.jl` builds a small network with a
hand-written layout (`examples/small_net.jl`), draws it, writes it to an SCF
file and reads it back:

```bash
julia --project=<environment with Sparlectra and SparlectraDiagram> examples/line_diagram.jl
```

## Sparlectra Web UI

Loading the package registers `netDiagramSVG` with
`Sparlectra.register_layout_renderer!`. While a renderer is registered, the
**Line diagram** buttons of the Sparlectra Web UI (package SparlectraApp,
case page and run result page) open the drawing with the set values of an
element and the results of a run on click; without one they open a note.
SparlectraApp 2.0 loads the package when `SPARLECTRA_LINE_DIAGRAM=SparlectraDiagram`
is set and the package is installed in the environment of the Web UI.

## Interface to Sparlectra

The drawing reads `net.layout` (`NetLayout`, `NetDiagram`, `LayoutItem`)
and `layout_item_info` for the name, voltage, transformer sides, kind of unit
and switch state of a drawn object, and registers itself with
`register_layout_renderer!`. The heat map reads the results of the last
calculation from the net as well: the bus voltages, the branch flows and the
branch losses, computed with `calcNetLosses!` on a copy. Some of these are
fields of the net, not documented functions, so the package is tied to
Sparlectra 2.1 to 2.4 (`~2.1, ~2.2, ~2.3, ~2.4` in its compat). Sparlectra does not depend on this
package.

## Sponsoring

The work on this package can be supported through
[GitHub Sponsors](https://github.com/sponsors/Welthulk).

## License

GNU Affero General Public License v3.0 or later, see [LICENSE](LICENSE).
Other licence terms are available on request. Sparlectra itself stays under
the Apache License 2.0.
