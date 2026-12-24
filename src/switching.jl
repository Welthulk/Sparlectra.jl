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

# file: src/switching.jl
# purpose: the switches a line diagram shows at the branch ends of a case
#          file (operated through model.switch_positions)

"""
    layout_with_branch_switches(net) -> Union{Nothing,NetLayout}

The layout of a network read from a Sparlectra Case Format file, with one
switch drawn at each end of every line and two-winding transformer. A case
file states a status per branch end instead of a breaker; the added item
(`kind = :switch`, `index = 0`) names that end the way
`model.switch_positions` takes it (`mrid = "<id>.from"` or `"<id>.to"`) and
shows its position in `open`. `net.layout` is not changed. A layout whose
branches carry no source id (every other source) is returned as it is;
`nothing` for a network without a layout.
"""
function layout_with_branch_switches(net::Net)::Union{Nothing,NetLayout}
  L = net.layout
  L === nothing && return nothing
  diagrams = NetDiagram[]
  for d in L.diagrams
    bars = Dict{Int,Vector{Tuple{Float64,Float64}}}(it.index => it.points for it in d.items if it.kind === :node && !isempty(it.points))
    items = copy(d.items)
    for it in d.items
      # a transformer is drawn as its connection and as a symbol of one
      # point; the switches sit on the connection
      (it.kind === :branch && it.index != 0 && !isempty(it.mrid) && length(it.points) >= 2) || continue
      br = net.branchVec[it.index]
      haskey(bars, Int(br.fromBus)) && haskey(bars, Int(br.toBus)) || continue
      ends = (it.points, reverse(it.points))
      # the drawing does not say which end of the line is the from end
      bar = bars[Int(br.fromBus)]
      _bar_distance(first(ends[1]), bar) <= _bar_distance(first(ends[2]), bar) || (ends = reverse(ends))
      for (side, route, status) in (("from", ends[1], br.from_status), ("to", ends[2], br.to_status))
        push!(items, LayoutItem(:switch, 0, Int[], [_route_point(route, _BRANCH_SWITCH_DISTANCE)], 0.0, string(it.mrid, ".", side), status != 1))
      end
    end
    push!(diagrams, NetDiagram(d.name, items))
  end
  return NetLayout(diagrams, L.y_down, L.skipped)
end

# distance of a branch switch from its busbar in diagram units, at most the
# middle of the first segment
const _BRANCH_SWITCH_DISTANCE = 16.0

function _route_point(route::Vector{Tuple{Float64,Float64}}, d::Float64)::Tuple{Float64,Float64}
  (x1, y1), (x2, y2) = route[1], route[2]
  len = hypot(x2 - x1, y2 - y1)
  t = len == 0.0 ? 0.0 : min(d / len, 0.5)
  return (x1 + t * (x2 - x1), y1 + t * (y2 - y1))
end

# distance of a point from a busbar, drawn as a segment or as one point
function _bar_distance(p::Tuple{Float64,Float64}, bar::Vector{Tuple{Float64,Float64}})::Float64
  (x1, y1), (x2, y2) = first(bar), last(bar)
  l2 = (x2 - x1)^2 + (y2 - y1)^2
  t = l2 == 0.0 ? 0.0 : clamp(((p[1] - x1) * (x2 - x1) + (p[2] - y1) * (y2 - y1)) / l2, 0.0, 1.0)
  return hypot(p[1] - x1 - t * (x2 - x1), p[2] - y1 - t * (y2 - y1))
end
