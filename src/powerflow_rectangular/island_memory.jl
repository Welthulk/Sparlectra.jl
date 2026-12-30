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

# file: src/powerflow_rectangular/island_memory.jl
# purpose: take over the result of an AC island whose input did not change
#          since the previous run. A switching action changes one or two
#          islands of a network; the others would be solved again from the
#          same data to the same result.

"""
    IslandMemory()

The solved AC islands of the previous run for the runs inside
[`with_island_memory`](@ref). The key of an island is a hash over everything
its solve reads (buses, branches, units, shunts, limits, start voltages, the
solver options), so an island is taken over only when a new solve would
repeat the previous one step by step; its result is the same to the last
bit. `reused` and `solved` count the islands of the last run.

Used by the island-wise solve of the rectangular solver. A network with one
AC island is always solved.
"""
mutable struct IslandMemory
  previous::Dict{UInt64,Any}
  current::Dict{UInt64,Any}
  reused::Int
  solved::Int
  lock::ReentrantLock
end
IslandMemory() = IslandMemory(Dict{UInt64,Any}(), Dict{UInt64,Any}(), 0, 0, ReentrantLock())

const _ISLAND_MEMORY = Base.ScopedValues.ScopedValue{Union{Nothing,IslandMemory}}(nothing)

"""
    with_island_memory(f, memory::IslandMemory)

Run `f()` (one power-flow run, with all solves of its control loop) with
`memory`. Afterwards the memory holds the islands of this run; a run that
fails adds its solved islands to the ones already there.
"""
function with_island_memory(f, memory::IslandMemory)
  lock(memory.lock) do
    empty!(memory.current)
    memory.reused = 0
    memory.solved = 0
  end
  done = false
  try
    result = Base.ScopedValues.with(f, _ISLAND_MEMORY => memory)
    done = true
    return result
  finally
    lock(memory.lock) do
      done ? (memory.previous = memory.current) : merge!(memory.previous, memory.current)
      memory.current = Dict{UInt64,Any}()
    end
  end
end

# Fields of an island net its solve does not read: records of the whole net
# (links, which the solve has contracted into the buses, drawing,
# measurements, short-circuit and exchange data), the element lists behind
# the branches, and the state of earlier solves. Every other field enters the
# hash, so a field added to Net is compared until it is named here.
const _ISLAND_HASH_SKIPPED = [
  :linkVec, :switch_changes, :layout, :measurements, :sc_sources, :cgmes_ids, :hvdcLinks, :_import_config,
  :linesAC, :trafos, :machineControls, :tapModelNotices, :area_names, :matpower_branch_metadata,
  :for001Contingencies, :matpowerDclineMetadata, :equivalent_branch_metadata, :distributed_lines, :control_result, :totalLosses,
  :totalBusPower, :_rectangular_pf_status, :_dc_pf_status, :_power_cache, :_se_link_rows, :_marked_iso,
]

const _CONTENT_HASH_DEPTH = 16

# Hash over the content of a value, not its identity: structs field by field,
# every element of an array (Base.hash reads only a sample of a long one). A
# value nested deeper than any network data is a cycle; it gets a random
# number, so the key matches nothing.
_content_hash(x::Union{Number,Symbol,AbstractString,AbstractChar,Nothing,Missing,Type}, h::UInt64, ::Int)::UInt64 = hash(x, h)
function _content_hash(x::Union{AbstractArray,Tuple}, h::UInt64, depth::Int)::UInt64
  depth > _CONTENT_HASH_DEPTH && return rand(UInt64)
  h = hash(length(x), h)
  for v in x
    h = _content_hash(v, h, depth + 1)
  end
  return h
end
function _content_hash(x::Union{AbstractDict,AbstractSet}, h::UInt64, depth::Int)::UInt64
  depth > _CONTENT_HASH_DEPTH && return rand(UInt64)
  # independent of the iteration order
  s = zero(UInt64)
  for v in x
    s += _content_hash(v, 0x9e3779b97f4a7c15, depth + 1)
  end
  return hash(s, hash(length(x), h))
end
@generated function _content_hash(x::T, h::UInt64, depth::Int)::UInt64 where {T}
  steps = [:(h = isdefined(x, $i) ? _content_hash(getfield(x, $i), h, depth + 1) : hash($i, h)) for i in 1:fieldcount(T)]
  return quote
    depth > _CONTENT_HASH_DEPTH && return rand(UInt64)
    h = hash($(QuoteNode(nameof(T))), h)
    $(steps...)
    return h
  end
end

function _island_input_hash(inet::Net, options::UInt64)::UInt64
  h = options
  for f in fieldnames(Net)
    f in _ISLAND_HASH_SKIPPED && continue
    h = _content_hash(getfield(inet, f), h, 0)
  end
  return h
end

# the solved island of the previous run (or of an earlier solve of this run)
# with this key, or nothing
function _island_memory_take!(m::IslandMemory, key::UInt64)
  return lock(m.lock) do
    hit = get(m.current, key, nothing)
    hit === nothing && (hit = get(m.previous, key, nothing))
    hit === nothing ? (m.solved += 1) : (m.reused += 1; m.current[key] = hit)
    hit
  end
end

_island_memory_put!(m::IslandMemory, key::UInt64, result) = lock(() -> (m.current[key] = result; nothing), m.lock)
