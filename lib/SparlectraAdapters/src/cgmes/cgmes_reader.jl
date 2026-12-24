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

# file: lib/SparlectraAdapters/src/cgmes/cgmes_reader.jl
# purpose: layer 2 of the CGMES importer, generic RDF/XML property-bag
# reader. Every `<cim:Class rdf:ID|about>` becomes/updates one CIMObject;
# no per-class code. `rdf:ID` creates, `rdf:about` overlays (SSH/TP/SV on
# EQ). Verified against the ENTSO-E test sets (A2): flat structure, enum
# values as rdf:resource fragments, inherited attributes with foreign class
# prefixes. Also reads the abbreviated RDF/XML of a Jena export: generated
# namespace prefixes (`j.1:` instead of `cim:`), identifiers with a base URI
# (`rdf:about="xx://#_id"`), objects nested in the property that refers to
# them, and several model headers in one file.

"""
One CIM instance as a property bag. `attrs` holds literal values and enum
fragments, `refs` holds mRID targets of `rdf:resource="#…"` references.
Keys are the property local names without their class prefix
(`ACLineSegment.r` → `:r`, `IdentifiedObject.name` → `:name`); when two
different property names share a suffix inside one object, the full dotted
name is kept as an additional key.

`source` is the name of the file whose `rdf:ID` created the object (overlays
via `rdf:about` do not change it). In a multi-area delivery this is the only
way to tell which area contributed a piece of equipment: the sides of an
assembled border are otherwise indistinguishable.
"""
struct CIMObject
  mrid::String
  class::Symbol
  attrs::Dict{Symbol,String}
  refs::Dict{Symbol,String}
  source::String
end

"""Per-file metadata from the md:Model header (layer-1/2 handshake)."""
struct CGMESFileInfo
  name::String
  header::Symbol                 # :FullModel | :DifferenceModel | :Dataset (dcat) | :none
  profile_uris::Vector{String}
  profiles::Set{Symbol}          # mapped tags, see cgmes_schema.jl
  version::String                # "2.4.15" | "3.0" | ""
  object_count::Int
  skipped::Bool
  skip_reason::String
  # md:FullModel identity and declared prerequisites (urn:uuid stripped).
  # Empty for headerless/dcat files; drives the import-failure analysis that
  # names which declared dependency (typically the boundary set) is missing.
  # A file with several model headers (a Jena export can merge documents of
  # one profile) has the first id here and every id in `model_ids`.
  model_id::String
  dependent_on::Vector{String}
  # md:Model.scenarioTime and md:Model.modelingAuthoritySet as written in
  # the header ("" when absent); the series check orders snapshots by the
  # scenario time and groups models by the authority set
  scenario_time::String
  modeling_authority::String
  model_ids::Vector{String}
end

# Keep the legacy 8- and 10-argument constructions working for all existing call sites.
CGMESFileInfo(name, header, profile_uris, profiles, version, object_count, skipped, skip_reason) =
  CGMESFileInfo(name, header, profile_uris, profiles, version, object_count, skipped, skip_reason, "", String[], "", "", String[])
CGMESFileInfo(name, header, profile_uris, profiles, version, object_count, skipped, skip_reason, model_id, dependent_on) =
  CGMESFileInfo(name, header, profile_uris, profiles, version, object_count, skipped, skip_reason, model_id, dependent_on, "", "", isempty(model_id) ? String[] : [String(model_id)])

_strip_urn(v::AbstractString) = String(replace(v, "urn:uuid:" => ""))

# Object key of an rdf:about or rdf:resource value: the fragment after '#'.
# "#_x" (CGMES) and "xx://#_x" (Jena export with a base URI) both give "_x",
# so they meet the "_x" of an rdf:ID; a urn:uuid stays as written.
function _strip_mrid(v::AbstractString)::String
  i = findlast('#', v)
  return i === nothing ? String(v) : String(SubString(v, nextind(v, i)))
end

# Namespaces whose fragments are enum values, not object references, also
# when a document does not declare them on its root element.
const _CGMES_ENUM_NAMESPACE_STARTS = ["http://iec.ch/TC57/", "http://entsoe.eu/CIM/"]

# Whether an rdf:resource value names an enum value (a fragment of a schema
# namespace, e.g. cim16#WindingConnection.D) rather than an object. The
# base of a Jena export ("xx://#") is not a namespace, so its fragments stay
# references.
function _is_enum_resource(res::AbstractString, namespaces::Set{String})::Bool
  i = findlast('#', res)
  (i === nothing || i == 1) && return false
  ns = SubString(res, 1, i)
  return ns in namespaces || any(p -> startswith(ns, p), _CGMES_ENUM_NAMESPACE_STARTS)
end

# The name of an element as the reader needs it: the local name, its
# symbol (the class of a node element) and the key of a property (the part
# after the last dot). One per distinct name of a document.
struct _ElementName
  name::String
  symbol::Symbol
  key::Symbol
end

_ElementName(name::String) = _ElementName(name, Symbol(name), Symbol(last(split(name, '.'))))

const _NO_ELEMENT_NAME = _ElementName("")

# what a property of an object holds once its element is closed
const _PROP_ATTR = 0x01    # a literal value or an enum fragment, goes to `attrs`
const _PROP_REF = 0x02     # an object key, goes to `refs`
const _PROP_NESTED = 0x03  # an object written inside the property element, stored before the property refers to it

struct _PendingProp
  name::_ElementName
  kind::UInt8
  value::String
  nested::Int    # _PROP_NESTED: the index of that object in the document
end

# The objects of one document as `_parseCGMESDocument` reads them, before
# they go into the store, and what its model headers declare. Object k has
# the class name `names[k]`, the key `ids[k]` (the rdf:ID, or the fragment
# of the rdf:about when `about[k]`) and the properties
# `props[prop_start[k] .+ (0:prop_count[k]-1)]` in document order. `top`
# lists the objects of the root children in document order; every other
# object is written inside a property and is stored from there.
mutable struct _PendingDocument
  const namespaces::Set{String}
  version::String
  header::Symbol
  const profile_uris::Vector{String}
  const keywords::Vector{String}
  const model_ids::Vector{String}
  const dependent_on::Vector{String}
  scenario_time::String
  modeling_authority::String
  const names::Vector{_ElementName}
  const ids::Vector{String}
  const about::Vector{Bool}
  const prop_start::Vector{Int}
  const prop_count::Vector{Int}
  const props::Vector{_PendingProp}
  const top::Vector{Int}
end

_PendingDocument() = _PendingDocument(Set{String}(), "", :none, String[], String[], String[], String[], "", "", _ElementName[], String[], Bool[], Int[], Int[], _PendingProp[], Int[])

# Room for the objects and properties a document of `nbytes` bytes usually
# holds (CGMES: about one property per 110 bytes, one object element per 470),
# so the tables do not grow step by step while it is read.
function _PendingDocument(nbytes::Int)
  doc = _PendingDocument()
  nobj = nbytes ÷ 400
  for v in (doc.names, doc.ids, doc.about, doc.prop_start, doc.prop_count)
    sizehint!(v, nobj)
  end
  sizehint!(doc.props, nbytes ÷ 100)
  return doc
end

# what a root child is as a model header
const _HDR_NONE = 0x00
const _HDR_MODEL = 0x01    # md:FullModel or md:DifferenceModel, never stored
const _HDR_DATASET = 0x02  # dcat:Dataset, stored like an object when it has an identifier

# what a model header reads from one of its child elements
const _HC_NONE = 0x00
const _HC_PROFILE = 0x01
const _HC_SCENARIO = 0x02
const _HC_AUTHORITY = 0x03
const _HC_KEYWORD = 0x04

# the role of an open element
const _ROLE_IGNORED = 0x00       # nothing of it is stored; its text can still belong to an ancestor
const _ROLE_NODE = 0x01          # an object
const _ROLE_PROP = 0x02          # a property of the object its parent is
const _ROLE_HEADER = 0x03        # a model header that is not stored
const _ROLE_HEADER_CHILD = 0x04  # a child element of such a header

# One open element below the root. `content` gathers the text of the
# element and its descendants in document order while `collect` is set:
# the element needs its text itself (`own`) or an ancestor does. One
# record per depth, used again for every element of that depth.
mutable struct _OpenElement
  role::UInt8
  header::UInt8           # root child: what it is as a model header
  hc::UInt8               # what the model header reads from this element
  obj::Int                # node: its object; property: the object it belongs to
  name::_ElementName
  resource::Union{Nothing,String}  # the last rdf:resource
  own::Bool
  collect::Bool
  content::String
  seen_child::Bool        # property: an element child was opened
  nested::Int             # property: the object written inside it, -1 for a nested model header (refers to "")
  const props::Vector{_PendingProp}  # node: its closed properties
end

_OpenElement() = _OpenElement(_ROLE_IGNORED, _HDR_NONE, _HC_NONE, 0, _NO_ELEMENT_NAME, nothing, false, false, "", false, 0, _PendingProp[])

mutable struct _DocumentBuilder
  const doc::_PendingDocument
  const open::Vector{_OpenElement}  # open[d] is the open element of depth d
  depth::Int                        # number of open elements
  first_header::Bool                # the open model header is the first one with an identifier
end

# attribute names of a start tag, by what the reader does with them
const _ATTR_OTHER = 0x00
const _ATTR_ID = 0x01
const _ATTR_ABOUT = 0x02
const _ATTR_RESOURCE = 0x03
const _ATTR_XMLNS = 0x04

_xml_local_name(qname::String)::String = (i = findfirst(':', qname); i === nothing ? qname : String(SubString(qname, i + 1)))

function _xml_attribute_kind(qname::String)::UInt8
  (qname == "xmlns" || startswith(qname, "xmlns:")) && return _ATTR_XMLNS
  n = _xml_local_name(qname)
  return n == "ID" ? _ATTR_ID : n == "about" ? _ATTR_ABOUT : n == "resource" ? _ATTR_RESOURCE : _ATTR_OTHER
end

# The local name of the current element or attribute of the pull parser
# (with its prefix when that prefix is not declared). The parser keeps one
# copy of every name in its dictionary for its whole run, so the address of
# that copy identifies the name and the caller looks its own data up by it,
# without a new string per element. The qualified name would cost a lookup
# in that dictionary on every call.
_xml_local_name_ptr(reader::EzXML.StreamReader)::Ptr{UInt8} = ccall((:xmlTextReaderConstLocalName, EzXML.libxml2), Ptr{UInt8}, (Ptr{Cvoid},), reader)

# whether the current attribute is a namespace declaration (its local name is the prefix)
_xml_is_namespace_decl(reader::EzXML.StreamReader)::Bool = ccall((:xmlTextReaderIsNamespaceDecl, EzXML.libxml2), Cint, (Ptr{Cvoid},), reader) == 1

# the value of the current attribute or text node ("" when it has none)
function _xml_value(reader::EzXML.StreamReader)::String
  p = ccall((:xmlTextReaderConstValue, EzXML.libxml2), Ptr{UInt8}, (Ptr{Cvoid},), reader)
  return p == C_NULL ? "" : unsafe_string(p)
end

# Advance the pull parser by one node; false at the end of the document. A
# document that is not well-formed throws the EzXML.XMLError of the parser,
# as EzXML.parsexml does. The iteration of EzXML is not used: it refuses to
# go on after a warning, where parsexml reads the document.
function _xml_read!(reader::EzXML.StreamReader)::Bool
  ret = ccall((:xmlTextReaderRead, EzXML.libxml2), Cint, (Ptr{Cvoid},), reader)
  ret < 0 && EzXML.throw_xml_error()
  return ret == 1
end

function _pendingObject!(doc::_PendingDocument, name::_ElementName, id::String, is_about::Bool)::Int
  push!(doc.names, name)
  push!(doc.ids, id)
  push!(doc.about, is_about)
  push!(doc.prop_start, 0)
  push!(doc.prop_count, 0)
  return length(doc.ids)
end

function _headerChildKind(header::UInt8, n::String, first_header::Bool)::UInt8
  if header == _HDR_MODEL
    n == "Model.profile" && return _HC_PROFILE
    first_header && n == "Model.scenarioTime" && return _HC_SCENARIO
    first_header && n == "Model.modelingAuthoritySet" && return _HC_AUTHORITY
  elseif header == _HDR_DATASET
    n == "keyword" && return _HC_KEYWORD
  end
  return _HC_NONE
end

# The element the pull parser stands on, at depth `depth` below the root.
# Reads the object key (the first rdf:ID or rdf:about, an about reduced to
# its fragment) and the last rdf:resource, records what a model header
# declares, and decides the role of the element.
function _openElement!(b::_DocumentBuilder, reader::EzXML.StreamReader, depth::Int, name::_ElementName, attr_kinds::Dict{Ptr{UInt8},UInt8})
  doc = b.doc
  parent = depth >= 2 ? b.open[depth - 1] : nothing
  header = _HDR_NONE
  if depth == 1
    n = name.name
    header = (n == "FullModel" || n == "DifferenceModel") ? _HDR_MODEL : n == "Dataset" ? _HDR_DATASET : _HDR_NONE
    if header == _HDR_MODEL
      doc.header == :none && (doc.header = name.symbol)
      # scenario time and authority set are those of the first header
      b.first_header = isempty(doc.model_ids)
    elseif header == _HDR_DATASET
      doc.header == :none && (doc.header = :Dataset)
    end
  end
  dependent = depth == 2 && parent.header == _HDR_MODEL && name.name == "Model.DependentOn"
  id = ""
  has_id = false
  is_about = false
  resource = nothing
  if EzXML.hasnodeattributes(reader)
    # the iteration has to run to its end: that moves the parser back to the element
    for a in EzXML.eachattribute(reader)
      _xml_is_namespace_decl(a) && continue
      p = _xml_local_name_ptr(a)
      kind = get!(() -> _xml_attribute_kind(unsafe_string(p)), attr_kinds, p)
      # a local name "xmlns" (foo:xmlns) is an ordinary attribute, as the qualified name told
      (kind == _ATTR_OTHER || kind == _ATTR_XMLNS) && continue
      value = _xml_value(a)
      if kind == _ATTR_RESOURCE
        resource = value
        if dependent
          dep = _strip_urn(_strip_mrid(value))
          # an empty urn:uuid names no model
          isempty(dep) || dep in doc.dependent_on || push!(doc.dependent_on, dep)
        end
      elseif kind == _ATTR_ABOUT
        # the identity of a model header; other files' md:Model.DependentOn point at it
        header == _HDR_NONE || push!(doc.model_ids, _strip_urn(_strip_mrid(value)))
        if !has_id
          id = _strip_mrid(value)
          has_id = true
          is_about = true
        end
      elseif !has_id
        id = value
        has_id = true
      end
    end
  end

  b.depth = depth
  el = depth <= length(b.open) ? b.open[depth] : (push!(b.open, _OpenElement()); b.open[depth])
  el.name = name
  el.header = header
  el.hc = _HC_NONE
  el.obj = 0
  el.resource = resource
  el.own = false
  el.content = ""
  el.seen_child = false
  el.nested = 0
  role = _ROLE_IGNORED
  if depth == 1
    if header != _HDR_MODEL && !isempty(id)
      role = _ROLE_NODE
      el.obj = _pendingObject!(doc, name, id, is_about)
      push!(doc.top, el.obj)
    elseif header != _HDR_NONE
      role = _ROLE_HEADER
    end
  elseif parent.role == _ROLE_NODE
    role = _ROLE_PROP
    el.obj = parent.obj
    depth == 2 && parent.header == _HDR_DATASET && name.name == "keyword" && (el.hc = _HC_KEYWORD)
    el.own = resource === nothing || el.hc != _HC_NONE
  elseif parent.role == _ROLE_HEADER
    role = _ROLE_HEADER_CHILD
    el.hc = _headerChildKind(parent.header, name.name, b.first_header)
    el.own = el.hc != _HC_NONE
  elseif parent.role == _ROLE_PROP && !parent.seen_child
    parent.seen_child = true
    # abbreviated RDF/XML: the first element child of a property without
    # rdf:resource is the object it refers to, when it has an identifier
    if parent.resource === nothing && !isempty(id)
      if name.symbol === :FullModel || name.symbol === :DifferenceModel
        parent.nested = -1
      else
        role = _ROLE_NODE
        el.obj = _pendingObject!(doc, name, id, is_about)
        parent.nested = el.obj
      end
      # the property refers to that object and no longer needs its own text
      parent.own = parent.hc != _HC_NONE
      parent.collect = parent.own || b.open[depth - 2].collect
      parent.collect || (parent.content = "")
    end
  end
  el.role = role
  el.collect = el.own || (parent !== nothing && parent.collect)
  return nothing
end

# the property an element gives its object
function _pendingProp(doc::_PendingDocument, el::_OpenElement)::_PendingProp
  res = el.resource
  if res !== nothing
    # an enum value keeps its fragment (WindingConnection.D); an object
    # reference ("#_x", "xx://#_x" or an absolute URI such as a boundary
    # mRID in urn:uuid form) its object key
    kind = _is_enum_resource(res, doc.namespaces) ? _PROP_ATTR : _PROP_REF
    return _PendingProp(el.name, kind, _strip_mrid(res), 0)
  elseif el.nested > 0
    return _PendingProp(el.name, _PROP_NESTED, "", el.nested)
  elseif el.nested < 0
    return _PendingProp(el.name, _PROP_REF, "", 0)
  end
  return _PendingProp(el.name, _PROP_ATTR, el.content, 0)
end

function _readHeaderChild!(doc::_PendingDocument, el::_OpenElement)
  hc = el.hc
  if hc == _HC_PROFILE
    el.content in doc.profile_uris || push!(doc.profile_uris, el.content)
  elseif hc == _HC_SCENARIO
    doc.scenario_time = String(strip(el.content))
  elseif hc == _HC_AUTHORITY
    doc.modeling_authority = String(strip(el.content))
  elseif hc == _HC_KEYWORD
    push!(doc.keywords, el.content)
  end
  return nothing
end

# Close the open elements below depth `keep`. A property goes to its
# object, a node takes its properties along; the text of a closed element
# joins that of its parent when the parent gathers text. The root children
# take no text, nothing reads it.
function _closeElements!(b::_DocumentBuilder, keep::Int)
  doc = b.doc
  while b.depth > keep
    k = b.depth
    el = b.open[k]
    if el.role == _ROLE_PROP
      push!(b.open[k - 1].props, _pendingProp(doc, el))
      el.hc == _HC_KEYWORD && push!(doc.keywords, el.content)
    elseif el.role == _ROLE_NODE
      doc.prop_start[el.obj] = length(doc.props) + 1
      doc.prop_count[el.obj] = length(el.props)
      append!(doc.props, el.props)
      empty!(el.props)
    elseif el.role == _ROLE_HEADER_CHILD
      _readHeaderChild!(doc, el)
    end
    if k >= 3 && !isempty(el.content)
      parent = b.open[k - 1]
      parent.collect && (parent.content = isempty(parent.content) ? el.content : parent.content * el.content)
    end
    b.depth = k - 1
  end
  return nothing
end

# One pass of the pull parser over a document: neither a tree of the whole
# file nor one of its elements is built, the objects are read straight into
# a `_PendingDocument`.
function _parseCGMESDocument(file::CGMESFile)::_PendingDocument
  # the pull parser reads an empty input as a document without elements
  isempty(file.content) && throw(ArgumentError("CGMES reader: $(file.name) is empty"))
  reader = EzXML.StreamReader(IOBuffer(file.content))
  try
    return _parseCGMESDocument(reader; nbytes = sizeof(file.content))
  finally
    close(reader)
  end
end

function _parseCGMESDocument(reader::EzXML.StreamReader; nbytes::Int = 0)::_PendingDocument
  doc = _PendingDocument(nbytes)
  b = _DocumentBuilder(doc, _OpenElement[], 0, false)
  names = Dict{Ptr{UInt8},_ElementName}()
  attr_kinds = Dict{Ptr{UInt8},UInt8}()
  while _xml_read!(reader)
    typ = EzXML.nodetype(reader)
    depth = EzXML.nodedepth(reader)
    if typ == EzXML.READER_ELEMENT
      if depth == 0
        # the namespaces of the root, in the order they are declared
        if EzXML.hasnodeattributes(reader)
          for a in EzXML.eachattribute(reader)
            _xml_attribute_kind(EzXML.nodename(a)) == _ATTR_XMLNS || continue
            uri = _xml_value(a)
            push!(doc.namespaces, uri)
            v = cgmesVersionFromNamespace(uri)
            isempty(doc.version) && (doc.version = v)
          end
        end
        continue
      end
      # an empty element has no end tag event: whatever is still open at
      # this depth or below it is closed by the next node
      _closeElements!(b, depth - 1)
      p = _xml_local_name_ptr(reader)
      name = get!(() -> _ElementName(_xml_local_name(unsafe_string(p))), names, p)
      _openElement!(b, reader, depth, name, attr_kinds)
    elseif typ == EzXML.READER_END_ELEMENT
      _closeElements!(b, max(depth - 1, 0))
    elseif typ == EzXML.READER_TEXT || typ == EzXML.READER_CDATA || typ == EzXML.READER_SIGNIFICANT_WHITESPACE || typ == EzXML.READER_WHITESPACE
      # text of the root or of a root child is never read
      depth >= 3 || continue
      _closeElements!(b, depth - 1)
      top = b.open[depth - 1]
      if top.collect
        text = _xml_value(reader)
        top.content = isempty(top.content) ? text : top.content * text
      end
    elseif typ == EzXML.READER_ENTITY_REFERENCE
      throw(ArgumentError("CGMES reader: a reference to an entity of a document type definition is not supported"))
    end
  end
  _closeElements!(b, 0)
  # what the parser only warned about, as EzXML.parsexml reports it
  EzXML.show_warnings()
  return doc
end

"""Store-level overflow for multi-valued references (#294 point 9): RDF/XML
may repeat the same property on one object (`TopologicalIsland.
TopologicalNodes` lists thousands of members). `CIMObject.refs` keeps its
one-value-per-key shape (the 1:1 fast path stays allocation-free) and
every additional value lands here under `(mrid, key)`, in document order,
excluding the first value (which stays in `refs`). Query via `refsAll`."""
const CGMESMultiRefs = Dict{Tuple{String,Symbol},Vector{String}}

function _property_key!(attrs_or_refs::Dict{Symbol,String}, name::_ElementName, value::String; multi::Union{Nothing,CGMESMultiRefs} = nothing, mrid::AbstractString = "")
  key = name.key
  if haskey(attrs_or_refs, key) && attrs_or_refs[key] != value
    # legacy behavior kept bit-identical: the full dotted name carries the
    # latest extra value (suffix collisions inside one object rely on it)
    attrs_or_refs[name.symbol] = value
    # multi-valued reference: record EVERY additional value
    multi === nothing || push!(get!(Vector{String}, multi, (String(mrid), key)), value)
  else
    attrs_or_refs[key] = value
  end
  return nothing
end

"""
    readCGMESFile!(objects, byclass, file; profile_filter=IMPORT_PROFILE_TAGS) -> CGMESFileInfo

Parse one CGMES XML payload into the shared object store. DifferenceModel
files and files outside `profile_filter` are classified but not read into
the store (`skipped = true`). Returns the file metadata.

The document is read in one pass of the pull parser (`_parseCGMESDocument`),
without a tree of the file or of its elements; the store is written only
after the document was read to its end, so a file that is not well-formed
throws `EzXML.XMLError` and leaves the store as it was.

The CGMES version comes from the namespace URI of the CIM schema, whatever
its prefix. Objects nested in a property element (abbreviated RDF/XML) are
read like top-level objects, and the property refers to them. When a file
carries several model headers, profiles, model ids and prerequisites of all
of them are collected; scenario time and authority set are those of the
first.
"""
function readCGMESFile!(objects::Dict{String,CIMObject}, byclass::Dict{Symbol,Vector{String}}, file::CGMESFile; profile_filter::Set{Symbol} = IMPORT_PROFILE_TAGS, multirefs::Union{Nothing,CGMESMultiRefs} = nothing)::CGMESFileInfo
  doc = _parseCGMESDocument(file)
  model_ids = unique!(doc.model_ids)
  model_id = isempty(model_ids) ? "" : model_ids[1]
  profiles = Set{Symbol}(profileTagFromURI(u) for u in doc.profile_uris)
  # CGMES 3.0 / NC document header (dcat:Dataset) instead of md:FullModel:
  # ReliCapGrid boundary files ship like this. The profile is declared as a
  # short code in dcat:keyword ("BD", "EQ", …), there is no Model.profile.
  # Without it such a file gets an empty profile set, is parsed anyway, but
  # never classified, a boundary file then never reaches store.boundary and
  # the assembled-border equivalent-injection rule in the mapping cannot fire.
  for kw in doc.keywords
    tag = profileTagFromKeyword(kw)
    tag == :UNKNOWN || push!(profiles, tag)
  end
  header = doc.header
  version = doc.version

  # Skipped files keep their model identity: a supplied-but-skipped profile
  # (GL/DL, a difference model) still satisfies a md:Model.DependentOn
  # declaration and must not show up as "missing" in the import analysis.
  if header == :DifferenceModel
    return CGMESFileInfo(file.name, header, doc.profile_uris, profiles, version, 0, true, "difference models are not supported", model_id, doc.dependent_on, doc.scenario_time, doc.modeling_authority, model_ids)
  end
  if !isempty(profiles) && isempty(intersect(profiles, profile_filter))
    return CGMESFileInfo(file.name, header, doc.profile_uris, profiles, version, 0, true, "profile not in import set", model_id, doc.dependent_on, doc.scenario_time, doc.modeling_authority, model_ids)
  end

  count = 0
  for k in doc.top
    count += _storePendingObject!(objects, byclass, doc, k, file.name, multirefs)[2]
  end
  return CGMESFileInfo(file.name, header, doc.profile_uris, profiles, version, count, false, "", model_id, doc.dependent_on, doc.scenario_time, doc.modeling_authority, model_ids)
end

# Object k of a document into the store, with the objects nested in its
# properties before the property that refers to them. Returns the object
# key and the number of objects stored.
function _storePendingObject!(objects::Dict{String,CIMObject}, byclass::Dict{Symbol,Vector{String}}, doc::_PendingDocument, k::Int, source::String, multirefs::Union{Nothing,CGMESMultiRefs})::Tuple{String,Int}
  cls = doc.names[k].symbol
  mrid = doc.ids[k]
  obj = get(objects, mrid, nothing)
  if obj === nothing
    obj = CIMObject(mrid, cls, Dict{Symbol,String}(), Dict{Symbol,String}(), source)
    objects[mrid] = obj
    push!(get!(Vector{String}, byclass, cls), mrid)
  elseif !doc.about[k] && obj.class != cls
    # duplicate rdf:ID with a different class: keep first, count as object anyway
    @debug "CGMES reader: duplicate rdf:ID $(mrid) ($(obj.class) vs $(cls))"
  end
  count = 1
  start = doc.prop_start[k]
  for i in start:(start + doc.prop_count[k] - 1)
    p = doc.props[i]
    if p.kind == _PROP_NESTED
      child_mrid, n = _storePendingObject!(objects, byclass, doc, p.nested, source, multirefs)
      count += n
      _property_key!(obj.refs, p.name, child_mrid; multi = multirefs, mrid = mrid)
    elseif p.kind == _PROP_REF
      _property_key!(obj.refs, p.name, p.value; multi = multirefs, mrid = mrid)
    else
      _property_key!(obj.attrs, p.name, p.value)
    end
  end
  return (mrid, count)
end
