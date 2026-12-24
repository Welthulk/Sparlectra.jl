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

# file: src/netlayout.jl
# purpose: the drawing layout of a network for a single-line diagram: the
#          diagrams of a CGMES diagram layout (DL) profile, mapped onto the
#          elements of the net; kept on `net.layout`, written to and read from
#          the `sparlectra.layout` block of an SCF file.

"""
    LayoutItem(kind, index, legs, points, rotation[, mrid, open])

One drawn object of a diagram. `kind` is `:node` (a bus), `:branch` (a line
or two-winding transformer), `:transformer3w` (a three-winding transformer:
`index` its star bus, `legs` its three leg branches), `:switch` (a bus link;
index 0 for a switch the import did not keep), `:unit` (a load, generator or
network injection, index into `net.prosumpsVec`), `:shunt` or `:wire` (a
line without element: terminal connections and objects without a network
element, index 0). `points` are the diagram coordinates as delivered
(no unit, see `NetLayout.y_down`), `rotation` the angle of a symbol in
degrees. `mrid` is the identifier of the drawn object in its source (the
CGMES mRID; empty when the source has none), so a page can name a switch the
import did not keep. `open` is the delivered position of such a switch
(index 0); for an item with an element the status of the element counts.
Without the last two arguments `mrid` is empty and `open` false.
"""
struct LayoutItem
  kind::Symbol
  index::Int
  legs::Vector{Int}
  points::Vector{Tuple{Float64,Float64}}
  rotation::Float64
  mrid::String
  open::Bool
end

LayoutItem(kind::Symbol, index::Integer, legs::AbstractVector{<:Integer}, points, rotation::Real) = LayoutItem(kind, Int(index), Vector{Int}(legs), points, Float64(rotation), "", false)

"""
    NetDiagram(name, items)

One diagram of a layout with its drawn objects.
"""
struct NetDiagram
  name::String
  items::Vector{LayoutItem}
end

"""
    NetLayout(diagrams, y_down, skipped)

The single-line diagram layout of a network: its `diagrams` in delivery
order (the first is shown first), whether the y axis points down (`y_down`,
the CGMES orientation `negative`), and `skipped`, one line per delivered
object that has no element in the net (the import report names them).
"""
struct NetLayout
  diagrams::Vector{NetDiagram}
  y_down::Bool
  skipped::Vector{String}
end

"""Layout item kinds that refer to an element of the net (`:wire` does not)."""
const LAYOUT_ITEM_KINDS = [:node, :branch, :transformer3w, :switch, :unit, :shunt, :wire]
