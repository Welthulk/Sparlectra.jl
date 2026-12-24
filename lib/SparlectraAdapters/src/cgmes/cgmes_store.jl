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

# file: lib/SparlectraAdapters/src/cgmes/cgmes_store.jl
# purpose: layer 3 of the CGMES importer, merged profile store with by-class
# index and deliberately dumb typed accessors. No query language. The API is
# shaped so that a later column-store swap stays invisible to layers 4/5.

# Transformer ends per PowerTransformer and tap changers per end, so the
# mapping looks them up instead of scanning all ends and changers per call
# (RealGrid: 1.6 s of a 2.6 s import). Built by _buildTrafoIndex!;
# `n_objects` is the object count of the store at that time (-1: not built),
# which lets a test see that importCGMES builds it after the topology
# processor has added its nodes.
mutable struct _TrafoIndex
  n_objects::Int
  ends::Dict{String,Vector{CIMObject}}
  changers::Dict{String,Vector{CIMObject}}
end
_TrafoIndex() = _TrafoIndex(-1, Dict{String,Vector{CIMObject}}(), Dict{String,Vector{CIMObject}}())

"""
Merged CGMES data set: all profiles of one delivery in a single object store.
`boundary` holds the mRIDs of objects defined in boundary-profile files
(EQ_BD/TP_BD), needed to recognize X-nodes in assembled models.
"""
struct CGMESStore
  objects::Dict{String,CIMObject}
  byclass::Dict{Symbol,Vector{String}}
  files::Vector{CGMESFileInfo}
  version::String                # "2.4.15" | "3.0" | "" (mixed/unknown)
  boundary::Set{String}
  multirefs::CGMESMultiRefs      # overflow of repeated reference properties, see refsAll
  trafo_index::_TrafoIndex       # derived lookup, see _buildTrafoIndex!
end

CGMESStore(objects, byclass, files, version, boundary, multirefs) = CGMESStore(objects, byclass, files, version, boundary, multirefs, _TrafoIndex())

"""
    loadCGMES(path; profile_filter=IMPORT_PROFILE_TAGS, reader=:default) -> CGMESStore

Load a CGMES delivery (folder / ZIP / vector of paths, see
`collectCGMESFiles`) into a merged store. EQ is read before the overlay
profiles so that `rdf:about` updates hit existing objects; DifferenceModel
files and out-of-filter profiles are recorded as skipped. `reader` names the
reader that does the header pass and parses the documents (see
`register_cgmes_reader!`).
"""
function loadCGMES(path; profile_filter::Set{Symbol} = IMPORT_PROFILE_TAGS, reader::Symbol = :default)::CGMESStore
  # resolve the reader first, so an unknown name fails before any file is read
  r = cgmes_reader(reader)
  # header pass: every document of the delivery with its profiles
  docs = r.read_headers === nothing ? _default_read_headers(path) : r.read_headers(path)
  (docs isa AbstractVector && all(d -> d isa CGMESDocument, docs)) || throw(ArgumentError("CGMES reader :$(reader): the header pass must return a vector of CGMESDocument, got $(typeof(docs))"))
  isempty(docs) && error("CGMES container: no XML files found in $path")
  objects = Dict{String,CIMObject}()
  byclass = Dict{Symbol,Vector{String}}()
  multirefs = CGMESMultiRefs()

  # Order: EQ-family first, then TP, then SSH/SV overlays.
  order = collect(eachindex(docs))
  # DY last: its rdf:about entries (EnergyConsumer.LoadDynamics) overlay EQ
  # objects, and its own objects point at EQ machines
  rank = Dict(:EQ => 0, :EQ_OP => 0, :EQ_SC => 0, :EQ_BD => 1, :EQ_BD_OP => 1, :TP_BD => 2, :TP => 2, :SSH => 3, :SV => 4, :DY => 5)
  sort!(order; by = i -> minimum(get(rank, t, 9) for t in docs[i].info.profiles; init = 9))

  # document pass: all documents at once, in read order
  read_infos = r.read_documents(path, docs[order]; profile_filter = profile_filter, objects = objects, byclass = byclass, multirefs = multirefs)
  (read_infos isa AbstractVector && length(read_infos) == length(order) && all(i -> i isa CGMESFileInfo, read_infos)) ||
    throw(ArgumentError("CGMES reader :$(reader): the document pass must return one CGMESFileInfo per document, in the order it was given"))
  infos = Vector{CGMESFileInfo}(undef, length(docs))
  infos[order] = read_infos

  # the objects a boundary document defines: an object records the name of
  # the document that created it (CIMObject.source)
  boundary_docs = Set(fi.name for fi in read_infos if !isempty(intersect(fi.profiles, (:EQ_BD, :EQ_BD_OP, :TP_BD))))
  boundary = Set{String}(m for (m, o) in objects if o.source in boundary_docs)

  versions = unique(filter(!isempty, [fi.version for fi in infos]))
  version = length(versions) == 1 ? versions[1] : ""
  return CGMESStore(objects, byclass, infos, version, boundary, multirefs)
end

# The model header (md:FullModel, md:DifferenceModel, dcat:Dataset) as a
# document of its own: the prolog with the root start tag, the header block,
# the root element closed; `nothing` when no closed header is found
# (headerless file, self-closing header). The root start tag is kept, so the
# cim namespace and with it the version stay the same. The header is looked
# for in the first bytes (CGMES writes it first), then in the last bytes (a
# Jena export writes it after the objects), then in the whole text; only the
# header is parsed, never the objects in front of it. In a file with several
# headers this is the first one found that way.
const _CGMES_HEADER_START = r"<(?:[A-Za-z_][\w.-]*:)?(FullModel|DifferenceModel|Dataset)(?=[\s/>])"
const _CGMES_ROOT_START = r"<(?![?!])([A-Za-z_][\w.:-]*)"
const _CGMES_HEADER_WINDOW = 262_144

# the header block found in text[from:to] (byte offsets), or nothing
function _cgmesHeaderBlock(text::String, from::Int, to::Int)::Union{Nothing,UnitRange{Int}}
  from = thisind(text, from)
  window = SubString(text, from, thisind(text, to))
  m = match(_CGMES_HEADER_START, window)
  m === nothing && return nothing
  start = from + m.offset - 1
  close = findnext(Regex("</(?:[A-Za-z_][\\w.-]*:)?" * m.captures[1] * "\\s*>"), text, start)
  close === nothing && return nothing
  return start:last(close)
end

function _cgmesHeadDocument(text::String)::Union{Nothing,String}
  root = match(_CGMES_ROOT_START, text)
  root === nothing && return nothing
  root_end = findnext('>', text, root.offset)
  root_end === nothing && return nothing
  n = ncodeunits(text)
  block = _cgmesHeaderBlock(text, root_end, min(n, root_end + _CGMES_HEADER_WINDOW))
  block === nothing && n > root_end + _CGMES_HEADER_WINDOW && (block = _cgmesHeaderBlock(text, max(root_end, n - _CGMES_HEADER_WINDOW), n))
  block === nothing && (block = _cgmesHeaderBlock(text, root_end, n))
  block === nothing && return nothing
  return string(SubString(text, 1, root_end), "\n", SubString(text, first(block), last(block)), "\n</", root.captures[1], ">")
end

"""
    readCGMESHeader(file) -> CGMESFileInfo

Header-only pass used for read ordering. Parses only the model header of
the document, at the start or, as a Jena export writes it, at the end, and
returns the file info `readCGMESFile!` gives with an empty profile filter:
for a header that names a profile, and for a difference model, that pass
stops after the header as well. A file without a closed header or without
a profile is read whole, as before. A file with several headers gives the
model id of one of them here; the document pass collects all.
"""
function readCGMESHeader(file::CGMESFile)::CGMESFileInfo
  head = _cgmesHeadDocument(file.content)
  if head !== nothing
    info = try
      readCGMESFile!(Dict{String,CIMObject}(), Dict{Symbol,Vector{String}}(), CGMESFile(file.name, file.source, head); profile_filter = Set{Symbol}())
    catch e
      # the expected failure: the cut header is not well-formed on its own
      # (a namespace declared outside the root start tag, a header nested in
      # another header element); the whole document is read below
      e isa EzXML.XMLError || rethrow()
      nothing
    end
    info !== nothing && info.skipped && return info
  end
  return readCGMESFile!(Dict{String,CIMObject}(), Dict{Symbol,Vector{String}}(), file; profile_filter = Set{Symbol}())
end

# --- accessors (kept deliberately dumb) -------------------------------------

"""
    refsAll(store, obj, name) -> Vector{String}

Every target mRID of the (possibly multi-valued) reference `name` on `obj`,
in document order. `obj.refs[name]` keeps only the first value: repeated
properties (`TopologicalIsland.TopologicalNodes`, `md:Model.DependentOn`)
overflow into `store.multirefs`. Returns an empty vector when the reference
is absent.
"""
function refsAll(store::CGMESStore, obj::CIMObject, name::Symbol)::Vector{String}
  first_val = get(obj.refs, name, nothing)
  extra = get(store.multirefs, (obj.mrid, name), nothing)
  first_val === nothing && return extra === nothing ? String[] : copy(extra)
  return extra === nothing ? [first_val] : vcat([first_val], extra)
end

"""All objects of `class`, in file order."""
objectsOf(store::CGMESStore, class::Symbol) = (store.objects[m] for m in get(store.byclass, class, String[]))

"""Number of objects of `class`."""
countOf(store::CGMESStore, class::Symbol)::Int = length(get(store.byclass, class, String[]))

"""Literal attribute as `Float64`, or `default` when absent/unparsable."""
function num(obj::CIMObject, key::Symbol, default::Union{Nothing,Float64} = nothing)
  v = get(obj.attrs, key, nothing)
  v === nothing && return default
  parsed = tryparse(Float64, v)
  return parsed === nothing ? default : parsed
end

"""Literal attribute as `String`, or `default` when absent."""
str(obj::CIMObject, key::Symbol, default::Union{Nothing,String} = nothing) = get(obj.attrs, key, default)

"""Literal attribute as `Bool` (`"true"`/`"false"`), or `default` when absent."""
function boolval(obj::CIMObject, key::Symbol, default::Union{Nothing,Bool} = nothing)
  v = get(obj.attrs, key, nothing)
  v === nothing && return default
  return lowercase(v) == "true"
end

"""Enum attribute value (stored as `Kind.value` fragment), or `default`."""
enumval(obj::CIMObject, key::Symbol, default::Union{Nothing,String} = nothing) = get(obj.attrs, key, default)

"""Follow the reference `key` of `obj`; returns the target `CIMObject` or `nothing`."""
function ref(store::CGMESStore, obj::CIMObject, key::Symbol)::Union{Nothing,CIMObject}
  target = get(obj.refs, key, nothing)
  target === nothing && return nothing
  return get(store.objects, target, nothing)
end

"""
    unresolvedReferences(store) -> Vector{@NamedTuple{mrid, class, key, target}}

All `rdf:resource` targets that do not exist in the store: the
"boundary set missing" detection signal.
"""
function unresolvedReferences(store::CGMESStore)
  out = NamedTuple{(:mrid, :class, :key, :target),Tuple{String,Symbol,Symbol,String}}[]
  for (mrid, obj) in store.objects
    for (k, target) in obj.refs
      haskey(store.objects, target) || push!(out, (mrid = mrid, class = obj.class, key = k, target = target))
    end
  end
  return out
end

# --- exchangeable reader of the CGMES store (internal hook) -------------------

"""
One document of a delivery after the header pass: `name` (file or archive
member name; the objects the document creates carry it in
`CIMObject.source`), `source` (folder, file or archive path, nested archives
joined by `!`), `info` (the header: profiles, header kind, version, model
identity, as `readCGMESHeader` gives it) and `file` (the XML content when
the header pass read it into memory, `nothing` when a reader with its own
header pass opens the documents itself).
"""
struct CGMESDocument
  name::String
  source::String
  info::CGMESFileInfo
  file::Union{Nothing,CGMESFile}
end

# A registered reader: the document pass and, optionally, the header pass
# (`nothing` selects the built-in one). See register_cgmes_reader!.
struct CGMESReader
  read_documents::Any
  read_headers::Any
end

# The built-in header pass: every XML document of the delivery (archives
# unpacked in memory) with its header.
_default_read_headers(path)::Vector{CGMESDocument} = [CGMESDocument(f.name, f.source, readCGMESHeader(f), f) for f in collectCGMESFiles(path)]

# The built-in document pass: the EzXML reader, one document after the other
# in the given order.
function _default_read_documents(path, docs::AbstractVector{CGMESDocument}; profile_filter::Set{Symbol}, objects::Dict{String,CIMObject}, byclass::Dict{Symbol,Vector{String}}, multirefs::CGMESMultiRefs)::Vector{CGMESFileInfo}
  out = CGMESFileInfo[]
  for d in docs
    d.file === nothing && throw(ArgumentError("the built-in CGMES document pass needs the content of $(d.name); a header pass that leaves `file` empty needs its own document pass"))
    push!(out, readCGMESFile!(objects, byclass, d.file; profile_filter = profile_filter, multirefs = multirefs))
    # the memory guard of the GC pause: a run that pauses the GC over its
    # import (run_sparlectra, the service runs of SparlectraApp) checks the
    # memory once per document, the import of a large delivery allocates
    # several GB
    Sparlectra._gc_pause_guard!()
  end
  return out
end

const _CGMES_READERS = Dict{Symbol,CGMESReader}(:default => CGMESReader(_default_read_documents, nothing))

# Other names of registered readers. `ezxml` is the name of the built-in
# reader in configuration files of earlier versions; it selects `:default`
# in a configuration file, in `loadCGMES` and in `importCGMES`.
const _CGMES_READER_ALIASES = Dict{Symbol,Symbol}(:ezxml => :default)

# The registered name behind `name` (an alias resolved, any other name as given).
canonical_cgmes_reader_name(name::Symbol)::Symbol = get(_CGMES_READER_ALIASES, name, name)

"""
    register_cgmes_reader!(name::Symbol; read_documents, read_headers = nothing)

Internal hook: register an alternative CGMES reader under `name`. It is
selected by `loadCGMES(path; reader = name)`, `importCGMES(; reader = name)`
or the configuration key `cgmes_import.reader`. The name `:default` is the
built-in reader and cannot be replaced; `:ezxml`, its name in earlier
configuration files, selects it as well and cannot be registered.

The reader works on the whole delivery:

- `read_headers(path) -> Vector{CGMESDocument}` (optional; `nothing` uses
  the built-in header pass, which unpacks archives in memory). `path` is
  what the caller gave `loadCGMES`: a folder, a `.zip` or `.xml` file, or a
  vector of them. One `CGMESDocument` per XML document of the delivery,
  with its header in `info`. `file` may stay `nothing` when the document
  pass of the same reader opens the documents itself.
- `read_documents(path, docs; profile_filter, objects, byclass, multirefs)
  -> Vector{CGMESFileInfo}`: parses all documents of the delivery. `docs`
  comes in read order (EQ family, boundary, TP, SSH, SV, DY). The reader
  fills `objects`, `byclass` and `multirefs` as `readCGMESFile!` does when
  it reads the documents one after the other in that order (parsing in
  parallel and merging in that order is fine), gives every object it
  creates the name of its document as `CIMObject.source`, and returns one
  `CGMESFileInfo` per document in the order of `docs`. A document outside
  `profile_filter`, or a difference model, comes back as skipped, as
  `readCGMESFile!` reports it.
"""
function register_cgmes_reader!(name::Symbol; read_documents, read_headers = nothing)
  name === :default && throw(ArgumentError("register_cgmes_reader!: the name :default is taken by the built-in CGMES reader"))
  haskey(_CGMES_READER_ALIASES, name) && throw(ArgumentError("register_cgmes_reader!: the name :$(name) is another name of the reader :$(_CGMES_READER_ALIASES[name])"))
  _CGMES_READERS[name] = CGMESReader(read_documents, read_headers)
  return name
end

# Names of the registered readers, sorted, for messages and validation.
cgmes_reader_names()::Vector{Symbol} = sort!(collect(keys(_CGMES_READERS)))

# The reader registered under `name` (or under the name an alias stands
# for), or an ArgumentError that names the registered readers.
function cgmes_reader(name::Symbol)::CGMESReader
  r = get(_CGMES_READERS, canonical_cgmes_reader_name(name), nothing)
  r === nothing && throw(ArgumentError("unknown CGMES reader :$(name); registered readers: $(join(string.(":", cgmes_reader_names()), ", "))"))
  return r
end
