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

# file: src/netlayout_renderer.jl
# purpose: the interface for a package that draws `net.layout`: one
#          registration point for a renderer and the network data of one
#          drawn object. Sparlectra draws nothing itself; it depends on no
#          renderer package, a renderer depends on Sparlectra and registers
#          itself when it is loaded.

# The renderer registered last, `nothing` while none is. Set at run time by
# the renderer package (in its __init__), never during precompilation, so the
# value is not cached in a package image.
const _LAYOUT_RENDERER = Ref{Any}(nothing)

"""
    register_layout_renderer!(f) -> f

Register `f` as the renderer of `net.layout`; `nothing` removes the
registered one. A later registration replaces an earlier one.

Contract of `f`:

    f(net::Net; diagram::Integer, width::Real) -> String

- returns diagram number `diagram` of `net.layout` (1-based, in the order
  of `net.layout.diagrams`) as one SVG document, `width` pixels wide;
- every drawn object that refers to an element of the net
  (`LayoutItem.index != 0`) carries the attributes `data-kind` (the item
  kind, for example `node` or `branch`) and `data-index` (the item index);
  the Web UI attaches the values of a run by these two attributes;
- throws `ArgumentError` when the net has no layout or no diagram of that
  number;
- reads the net through `net.layout` and [`layout_item_info`](@ref) and does
  not change it.

A renderer package calls `register_layout_renderer!` in its `__init__`. The
**Line diagram** buttons of the Web UI open the drawing while a renderer is
registered ([`layout_renderer`](@ref)) and an info box while none is.
"""
function register_layout_renderer!(f)
  _LAYOUT_RENDERER[] = f
  return f
end

"""
    layout_renderer() -> Union{Nothing,Any}

The renderer registered with [`register_layout_renderer!`](@ref), `nothing`
while none is.
"""
layout_renderer() = _LAYOUT_RENDERER[]

"""
    layout_item_info(net, item::LayoutItem) -> NamedTuple

The network data a renderer needs to draw `item`, with the fields

- `name::String`: name of the element (bus, branch, switch, unit, shunt;
  the star bus of a three-winding transformer); the item kind as text for
  an item without element (`index == 0`);
- `vn_kV::Float64`: nominal voltage of the element in kV: of the bus, of
  the from bus of a branch or switch, of the bus of a unit or shunt; `NaN`
  without element;
- `sides_kV::Vector{Float64}`: for a `:branch`, the nominal voltages of its
  from and to bus; for a `:transformer3w`, the nominal voltage of the outer
  bus of each leg in the order of `item.legs`; empty otherwise and without
  element (`index == 0`);
- `unit::Symbol`: for a `:unit`, `:external` (external network or
  equivalent injection), `:generator` (generator or slack) or `:load`;
  `:none` otherwise;
- `open::Bool`: `true` for a `:switch` with an element whose status is not
  closed, and for a `:switch` without element delivered open
  (`item.open`); `false` otherwise.
"""
function layout_item_info(net::Net, item::LayoutItem)
  k = item.kind
  i = item.index
  name = string(k)
  vn = NaN
  sides = Float64[]
  unit = :none
  open = k === :switch && i == 0 && item.open
  kv(b) = Float64(net.nodeVec[Int(b)].comp.cVN)
  if i != 0
    if k === :node || k === :transformer3w
      name = net.nodeVec[i].comp.cName
      vn = kv(i)
      if k === :transformer3w
        # the outer bus of a leg is the end that is not the star bus
        for l in item.legs
          br = net.branchVec[l]
          push!(sides, kv(Int(br.fromBus) == i ? br.toBus : br.fromBus))
        end
      end
    elseif k === :branch
      br = net.branchVec[i]
      name = br.comp.cName
      vn = kv(br.fromBus)
      sides = [kv(br.fromBus), kv(br.toBus)]
    elseif k === :switch
      ln = net.linkVec[i]
      name = ln.cName
      vn = kv(ln.fromBus)
      open = ln.status != 1
    elseif k === :unit
      ps = net.prosumpsVec[i]
      name = ps.comp.cName
      vn = kv(getPosumerBusIndex(ps))
      if isGenerator(ps) || isSlack(ps)
        typ = uppercase(string(ps.comp.cTyp))
        unit = occursin("EXTERNAL", typ) || occursin("EQUIVALENT", typ) ? :external : :generator
      else
        unit = :load
      end
    elseif k === :shunt
      sh = net.shuntVec[i]
      name = sh.comp.cName
      vn = kv(sh.busIdx)
    end
  end
  return (name = String(name), vn_kV = vn, sides_kV = sides, unit = unit, open = open)
end
