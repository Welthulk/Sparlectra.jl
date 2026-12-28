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

# file: lib/SparlectraAdapters/src/powsybl/iidm_xml.jl
# purpose: the XML layer of the IIDM reader: one pass over the bytes of the
#          file into flat arrays (elements in document order with the end of
#          their subtree, attributes as byte ranges of the text), no node
#          objects and no string per value. Attribute access parses numbers
#          and flags straight from the bytes. Namespace prefixes are dropped,
#          character data is skipped (IIDM carries none), a document that is
#          not well-formed fails with an ArgumentError naming the line.
#          A file in another encoding than UTF-8 or with a DOCTYPE is
#          converted by libxml2 (EzXML) first.

# The names the reader asks for, numbered at compile time: `key"r"` is the
# number of "r". Every document numbers its names from this list on, so a
# lookup compares integers and no strings.
const _IIDM_KEYS = String[]
macro key_str(name)
  k = findfirst(==(name), _IIDM_KEYS)
  k === nothing && (push!(_IIDM_KEYS, name); k = length(_IIDM_KEYS))
  return Int32(k)
end

struct _IidmDoc
  text::String
  names::Vector{String}        # distinct local names, _IIDM_KEYS first
  el_name::Vector{Int32}       # element: index into names
  el_attr::Vector{Int}         # element: its first attribute; one entry more than elements
  el_end::Vector{Int}          # element: the first element after its subtree
  at_name::Vector{Int32}
  at_from::Vector{Int}         # value bytes from..to in text; from < 0: decoded[-from]
  at_to::Vector{Int}
  decoded::Vector{String}      # values with entities or line breaks, resolved
  namespaces::Vector{String}   # the namespace names declared on the root element
end

# The attributes of one element.
struct _IidmAttrs
  doc::_IidmDoc
  element::Int
end

# The child elements of one element, iterated as (name number, attributes,
# children).
struct _IidmChildren
  doc::_IidmDoc
  element::Int
end
const _IidmChild = Tuple{Int32,_IidmAttrs,_IidmChildren}

Base.IteratorSize(::Type{_IidmChildren}) = Base.SizeUnknown()
Base.eltype(::Type{_IidmChildren}) = _IidmChild
@inline function Base.iterate(c::_IidmChildren, i::Int = c.element + 1)
  @inbounds i < c.doc.el_end[c.element] || return nothing
  @inbounds return ((c.doc.el_name[i], _IidmAttrs(c.doc, i), _IidmChildren(c.doc, i)), c.doc.el_end[i])
end

# --- attribute access -----------------------------------------------------------

# The index of attribute `key` in the attribute arrays, 0 when absent. An
# element has at most about twenty attributes: a scan beats a table.
@inline function _iidm_find(a::_IidmAttrs, key::Int32)::Int
  d = a.doc
  @inbounds for k in d.el_attr[a.element]:d.el_attr[a.element+1]-1
    d.at_name[k] == key && return k
  end
  return 0
end

function _iidm_value(d::_IidmDoc, k::Int)::String
  from = d.at_from[k]
  from < 0 && return d.decoded[-from]
  text = d.text
  n = d.at_to[k] - from + 1
  n == 0 && return ""
  return GC.@preserve text unsafe_string(pointer(text, from), n)
end

# Whether the value of attribute `k` is `s`, without building a string.
function _iidm_value_is(d::_IidmDoc, k::Int, s::String)::Bool
  from = d.at_from[k]
  from < 0 && return d.decoded[-from] == s
  n = d.at_to[k] - from + 1
  n == ncodeunits(s) || return false
  text = d.text
  return GC.@preserve text s ccall(:memcmp, Cint, (Ptr{UInt8}, Ptr{UInt8}, Csize_t), pointer(text, from), pointer(s), n) == 0
end

Base.haskey(a::_IidmAttrs, key::Int32)::Bool = _iidm_find(a, key) != 0
_iidm_str(a::_IidmAttrs, key::Int32, default::String = "")::String = (k = _iidm_find(a, key); k == 0 ? default : _iidm_value(a.doc, k))

function _iidm_int(a::_IidmAttrs, key::Int32, default::Int = -1)::Int
  k = _iidm_find(a, key)
  k == 0 && return default
  text = strip(_iidm_value(a.doc, k))
  isempty(text) && return default
  v = tryparse(Int, text)
  return v === nothing ? _iidm_number_error(a, k) : v
end

# An attribute that is there but holds no number: a default in its place
# would be a wrong value nobody sees.
@noinline function _iidm_number_error(a::_IidmAttrs, k::Int)
  d = a.doc
  id = _iidm_str(a, key"id")
  throw(ArgumentError("IIDM: $(d.names[d.at_name[k]])=\"$(_iidm_value(d, k))\" of <$(d.names[d.el_name[a.element]])>$(isempty(id) ? "" : " $(id)") is not a number"))
end

function _iidm_bool(a::_IidmAttrs, key::Int32, default::Bool = false)::Bool
  k = _iidm_find(a, key)
  k == 0 && return default
  _iidm_value_is(a.doc, k, "true") && return true
  _iidm_value_is(a.doc, k, "false") && return false
  return lowercase(strip(_iidm_value(a.doc, k))) == "true"
end

const _IIDM_POWERS_OF_TEN = Float64[10.0^k for k in 0:22]

# A decimal number of at most 2^53 as digits and a power of ten up to 22
# are both exact in Float64, so one multiplication or division gives the
# correctly rounded value; everything else goes to tryparse.
function _iidm_float(a::_IidmAttrs, key::Int32, default::Float64 = NaN)::Float64
  k = _iidm_find(a, key)
  k == 0 && return default
  d = a.doc
  i = d.at_from[k]
  if i > 0
    text = d.text
    stop = d.at_to[k]
    negative = false
    digits = UInt64(0)
    count = 0
    power = 0
    ok = i <= stop
    @inbounds if ok && codeunit(text, i) == UInt8('-')
      negative = true
      i += 1
    end
    @inbounds while i <= stop && codeunit(text, i) - 0x30 <= 0x09
      digits = 10 * digits + (codeunit(text, i) - 0x30)
      count += 1
      i += 1
    end
    @inbounds if i <= stop && codeunit(text, i) == UInt8('.')
      i += 1
      while i <= stop && codeunit(text, i) - 0x30 <= 0x09
        digits = 10 * digits + (codeunit(text, i) - 0x30)
        count += 1
        power -= 1
        i += 1
      end
    end
    ok = ok && 0 < count <= 18
    @inbounds if ok && i <= stop && (codeunit(text, i) | 0x20) == UInt8('e')
      i += 1
      exp_negative = false
      if i <= stop && (codeunit(text, i) == UInt8('-') || codeunit(text, i) == UInt8('+'))
        exp_negative = codeunit(text, i) == UInt8('-')
        i += 1
      end
      first_digit = i
      e = 0
      while i <= stop && codeunit(text, i) - 0x30 <= 0x09 && i - first_digit < 5
        e = 10 * e + Int(codeunit(text, i) - 0x30)
        i += 1
      end
      ok = i > first_digit
      power += exp_negative ? -e : e
    end
    if ok && i > stop && digits <= UInt64(1) << 53 && -22 <= power <= 22
      v = @inbounds power < 0 ? Float64(digits) / _IIDM_POWERS_OF_TEN[1-power] : Float64(digits) * _IIDM_POWERS_OF_TEN[1+power]
      return negative ? -v : v
    end
  end
  text = strip(_iidm_value(d, k))
  isempty(text) && return default
  v = tryparse(Float64, text)
  return v === nothing ? _iidm_number_error(a, k) : v
end

# The format stores a few factors as single precision; the table carries the
# value widened to double (1.1 arrives as 1.100000023841858).
_iidm_float32(a::_IidmAttrs, key::Int32, default::Float64 = NaN)::Float64 = (v = _iidm_float(a, key, default); isfinite(v) ? Float64(Float32(v)) : v)

# --- the scanner ------------------------------------------------------------------

mutable struct _IidmNames
  names::Vector{String}
  hashes::Vector{UInt32}
  slots::Vector{Int32}         # open addressing, power of two, 0 is free
end
function _IidmNames()
  t = _IidmNames(String[], UInt32[], zeros(Int32, 2048))
  for name in _IIDM_KEYS
    GC.@preserve name _iidm_intern!(t, pointer(name), ncodeunits(name), foldl((h, c) -> (h ⊻ c) * 0x01000193, codeunits(name); init = 0x811c9dc5))
  end
  return t
end

function _iidm_intern!(t::_IidmNames, p::Ptr{UInt8}, n::Int, h::UInt32)::Int32
  mask = length(t.slots) - 1
  i = Int(h & mask) + 1
  @inbounds while true
    k = t.slots[i]
    k == 0 && break
    if t.hashes[k] == h && ncodeunits(t.names[k]) == n
      s = t.names[k]
      GC.@preserve s (ccall(:memcmp, Cint, (Ptr{UInt8}, Ptr{UInt8}, Csize_t), p, pointer(s), n) == 0) && return k
    end
    i = (i & mask) + 1
  end
  push!(t.names, unsafe_string(p, n))
  push!(t.hashes, h)
  t.slots[i] = Int32(length(t.names))
  if 2 * length(t.names) > length(t.slots)
    t.slots = zeros(Int32, 2 * length(t.slots))
    mask = length(t.slots) - 1
    for (k, hk) in enumerate(t.hashes)
      j = Int(hk & mask) + 1
      while t.slots[j] != 0
        j = (j & mask) + 1
      end
      t.slots[j] = Int32(k)
    end
  end
  return Int32(length(t.names))
end

@noinline function _iidm_xml_error(file::String, text::String, i::Int, what::String)
  line = 1 + count(==(UInt8('\n')), view(codeunits(text), 1:min(i, ncodeunits(text))))
  throw(ArgumentError("IIDM file $(file) is not well-formed XML, line $(line): $(what)"))
end

const _IIDM_ENTITIES = Dict{String,String}("amp" => "&", "lt" => "<", "gt" => ">", "quot" => "\"", "apos" => "'")

# An attribute value with its entities resolved; a tab or line break written
# as such counts as a space, as XML prescribes for attributes.
function _iidm_decode(file::String, text::String, from::Int, to::Int)::String
  io = IOBuffer()
  i = from
  while i <= to
    c = codeunit(text, i)
    if c != UInt8('&')
      write(io, c < 0x20 ? UInt8(' ') : c)
      i += 1
      continue
    end
    j = i + 1
    while j <= to && codeunit(text, j) != UInt8(';')
      j += 1
    end
    name = j <= to ? String(codeunits(text)[i+1:j-1]) : ""
    code = startswith(name, "#x") ? tryparse(UInt32, name[3:end]; base = 16) : startswith(name, "#") ? tryparse(UInt32, name[2:end]) : nothing
    if code !== nothing && isvalid(Char, code)
      print(io, Char(code))
    elseif haskey(_IIDM_ENTITIES, name)
      print(io, _IIDM_ENTITIES[name])
    else
      _iidm_xml_error(file, text, i, "unknown entity &$(name);")
    end
    i = j + 1
  end
  return String(take!(io))
end

_iidm_space(c::UInt8)::Bool = c == 0x20 || c == 0x0a || c == 0x0d || c == 0x09

# The position after the next `mark`, searched from `i`.
function _iidm_skip_to(file::String, text::String, i::Int, mark::String)::Int
  r = findnext(mark, text, i)
  r === nothing && _iidm_xml_error(file, text, i, "no closing $(mark)")
  return last(r) + 1
end

# Scan the document `text`; `file` names it in errors. A String ends with a
# zero byte behind its last one, so the loops need no bound: no XML text
# contains a zero byte, and every loop stops at one.
function _iidm_scan(text::String, file::String)::_IidmDoc
  n = ncodeunits(text)
  guess = n ÷ 90 + 16
  names = _IidmNames()
  el_name, el_attr, el_end = Int32[], Int[], Int[]
  at_name, at_from, at_to = Int32[], Int[], Int[]
  foreach(v -> sizehint!(v, guess), (el_name, el_attr, el_end))
  foreach(v -> sizehint!(v, 5 * guess), (at_name, at_from, at_to))
  decoded, namespaces, open = String[], String[], Int[]
  GC.@preserve text begin
    p = pointer(text) - 1
    at(i) = unsafe_load(p + i)
    i = startswith(text, "\ufeff") ? 4 : 1
    while true
      # character data up to the next tag
      while (c = at(i); c != UInt8('<') && c != 0x00)
        isempty(open) && !_iidm_space(c) && _iidm_xml_error(file, text, i, "text outside the root element")
        i += 1
      end
      at(i) == 0x00 && break
      i += 1
      c = at(i)
      if c == UInt8('!')
        if at(i + 1) == UInt8('-') && at(i + 2) == UInt8('-')
          i = _iidm_skip_to(file, text, i + 3, "-->")
        elseif at(i + 1) == UInt8('[') && !isempty(open)
          i = _iidm_skip_to(file, text, i + 2, "]]>")
        else
          _iidm_xml_error(file, text, i, "unexpected markup declaration")
        end
        continue
      elseif c == UInt8('?')
        i = _iidm_skip_to(file, text, i + 1, "?>")
        continue
      end
      closing = c == UInt8('/')
      closing && (i += 1)
      # the local name of the element
      from = i
      h = 0x811c9dc5
      while (c = at(i); c > 0x20 && c != UInt8('>') && c != UInt8('/'))
        if c == UInt8(':')
          from = i + 1
          h = 0x811c9dc5
        else
          h = (h ⊻ c) * 0x01000193
        end
        i += 1
      end
      i > from || _iidm_xml_error(file, text, i, "a tag without a name")
      name = _iidm_intern!(names, p + from, i - from, h)
      if closing
        while _iidm_space(at(i))
          i += 1
        end
        (at(i) == UInt8('>') && !isempty(open) && el_name[open[end]] == name) || _iidm_xml_error(file, text, i, "closing tag </$(names.names[name])> does not match" * (isempty(open) ? "" : " <$(names.names[el_name[open[end]]])>"))
        el_end[pop!(open)] = length(el_name) + 1
        i += 1
        continue
      end
      isempty(open) && !isempty(el_name) && _iidm_xml_error(file, text, i, "a second root element")
      push!(el_name, name)
      push!(el_attr, length(at_name) + 1)
      push!(el_end, 0)
      while true
        blank = i
        while _iidm_space(at(i))
          i += 1
        end
        c = at(i)
        if c == UInt8('>')
          push!(open, length(el_name))
          i += 1
          break
        elseif c == UInt8('/')
          at(i + 1) == UInt8('>') || _iidm_xml_error(file, text, i, "a tag that does not end")
          el_end[end] = length(el_name) + 1
          i += 2
          break
        end
        i > blank || _iidm_xml_error(file, text, i, "no space before an attribute")
        start = i
        from = i
        h = 0x811c9dc5
        while (c = at(i); c > 0x20 && c != UInt8('=') && c != UInt8('>') && c != UInt8('<'))
          if c == UInt8(':')
            from = i + 1
            h = 0x811c9dc5
          else
            h = (h ⊻ c) * 0x01000193
          end
          i += 1
        end
        stop = i
        while _iidm_space(at(i))
          i += 1
        end
        (at(i) == UInt8('=') && stop > from) || _iidm_xml_error(file, text, i, "an attribute without a value")
        i += 1
        while _iidm_space(at(i))
          i += 1
        end
        quote_mark = at(i)
        (quote_mark == UInt8('"') || quote_mark == UInt8('\'')) || _iidm_xml_error(file, text, i, "an attribute value without quotes")
        i += 1
        v_from = i
        plain = true
        while (c = at(i); c != quote_mark && c != 0x00 && c != UInt8('<'))
          plain &= c != UInt8('&') && c >= 0x20
          i += 1
        end
        c == quote_mark || _iidm_xml_error(file, text, i, "an attribute value that does not end")
        # namespace declarations are no attributes
        if stop - start >= 5 && at(start) == UInt8('x') && (stop - start == 5 || at(start + 5) == UInt8(':')) && GC.@preserve(text, unsafe_string(p + start, 5)) == "xmlns"
          length(el_name) == 1 && push!(namespaces, _iidm_decode(file, text, v_from, i - 1))
        else
          push!(at_name, _iidm_intern!(names, p + from, stop - from, h))
          if plain
            push!(at_from, v_from)
          else
            push!(decoded, _iidm_decode(file, text, v_from, i - 1))
            push!(at_from, -length(decoded))
          end
          push!(at_to, i - 1)
        end
        i += 1
      end
    end
    i > n || _iidm_xml_error(file, text, i, "a zero byte")
  end
  isempty(open) || _iidm_xml_error(file, text, n, "<$(names.names[el_name[open[end]]])> is not closed")
  isempty(el_name) && _iidm_xml_error(file, text, n, "no root element")
  push!(el_attr, length(at_name) + 1)
  return _IidmDoc(text, names.names, el_name, el_attr, el_end, at_name, at_from, at_to, decoded, namespaces)
end

# The document of a file. The scanner reads UTF-8 without a DOCTYPE, which is
# what IIDM writers produce; anything else is handed to libxml2 and comes
# back as the UTF-8 text of its root element.
function _iidm_read_xml(path::String)::_IidmDoc
  file = basename(path)
  bytes = read(path)
  head = String(bytes[1:min(end, 1024)])
  encoding = match(r"^(?:\xef\xbb\xbf)?<\?xml[^>]*encoding\s*=\s*[\"']([^\"']+)[\"']"s, head)
  utf8 = !(length(bytes) >= 2 && (bytes[1], bytes[2]) in ((0xfe, 0xff), (0xff, 0xfe), (0x3c, 0x00), (0x00, 0x3c))) && (encoding === nothing || uppercase(encoding.captures[1]) in ("UTF-8", "UTF8", "US-ASCII", "ASCII"))
  (utf8 && !occursin("<!DOCTYPE", head)) && return _iidm_scan(String(bytes), file)
  return _iidm_scan(string(EzXML.root(EzXML.readxml(path))), file)
end
