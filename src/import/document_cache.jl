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

# file: src/import/document_cache.jl
# purpose: keep the parsed documents of one case in memory, so that a caller
#          that imports the same unchanged files again (a switch operated on
#          the line diagram) skips reading and parsing them. Off unless a
#          caller installs a cache for its imports.

"""
    DocumentCache()

Parsed case documents (the typed SCF case, the CGMES object store) for the
imports inside [`with_document_cache`](@ref). An entry belongs to the state
of its files (path, modification time, size), so a changed file is read
again. The cache holds the documents of the import made last: a document of
other files or of an older state replaces them.
"""
mutable struct DocumentCache
  files::Vector{Tuple{String,Float64,Int}}
  documents::Dict{Symbol,Tuple{Any,Any}}  # what => (version, document)
  hits::Int
  lock::ReentrantLock
end
DocumentCache() = DocumentCache(Tuple{String,Float64,Int}[], Dict{Symbol,Tuple{Any,Any}}(), 0, ReentrantLock())

const _DOCUMENT_CACHE = Base.ScopedValues.ScopedValue{Union{Nothing,DocumentCache}}(nothing)

"""
    with_document_cache(f, cache::DocumentCache)

Run `f()`; every case import inside takes parsed documents from `cache` and
leaves the ones it reads there.
"""
with_document_cache(f, cache::DocumentCache) = Base.ScopedValues.with(f, _DOCUMENT_CACHE => cache)

# path, modification time and size of every file below the given paths
function _document_files(paths)::Vector{Tuple{String,Float64,Int}}
  out = Tuple{String,Float64,Int}[]
  for p in paths
    files = isdir(p) ? String[joinpath(root, f) for (root, _, fs) in walkdir(p) for f in fs] : String[abspath(p)]
    for f in sort!(files)
      st = stat(f)
      push!(out, (f, st.mtime, Int(st.size)))
    end
  end
  return out
end

# the document `what` of the files at `paths`: from the cache of this scope,
# else read with `read()`. `version` names the options it was read with; one
# version is kept per `what`. The caller must not change what it gets.
function _cached_document(read, paths, what::Symbol, version = nothing)
  cache = _DOCUMENT_CACHE[]
  cache === nothing && return read()
  # taken before the read: a file that changes during it has a newer state
  # than the entry and is read again next time
  files = _document_files(paths)
  return lock(cache.lock) do
    if cache.files != files
      empty!(cache.documents)
      cache.files = files
    end
    known = get(cache.documents, what, nothing)
    if known !== nothing && isequal(known[1], version)
      cache.hits += 1
      return known[2]
    end
    doc = read()
    cache.documents[what] = (version, doc)
    return doc
  end
end
