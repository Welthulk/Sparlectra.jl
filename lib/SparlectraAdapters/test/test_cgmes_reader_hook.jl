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

# file: lib/SparlectraAdapters/test/test_cgmes_reader_hook.jl
# purpose: the internal hook for an alternative CGMES reader that works on the
#          whole delivery: a placeholder reader with its own header pass (and
#          one with only a document pass) registers, is selected by the keyword
#          of loadCGMES and importCGMES, by cgmes_import.reader and through the
#          case import, and gives the same store and the same net as the
#          built-in reader on every demo CGMES set and on a ZIP delivery with
#          boundary documents; an unknown name, the reserved name :default and
#          a reader that breaks the contract give clear errors.

using Test
using Sparlectra
using SparlectraAdapters
import ZipArchives

# structural equality of two freshly built values (store, net): numbers with
# isequal, containers element by element, structs field by field; the map of
# visited mutable objects keeps reference cycles finite
function _reader_hook_same(a, b, seen::IdDict{Any,Any} = IdDict{Any,Any}())::Bool
  typeof(a) === typeof(b) || return false
  (a isa Number || a isa AbstractString || a isa Symbol || a === nothing || a isa Function || a isa Type || a isa Module) && return isequal(a, b)
  if ismutable(a)
    haskey(seen, a) && return seen[a] === b
    seen[a] = b
  end
  a isa AbstractDict && return length(a) == length(b) && all(k -> haskey(b, k) && _reader_hook_same(a[k], b[k], seen), keys(a))
  a isa AbstractSet && return isequal(a, b)
  a isa AbstractArray && return size(a) == size(b) && all(i -> isassigned(a, i) == isassigned(b, i) && (!isassigned(a, i) || _reader_hook_same(a[i], b[i], seen)), eachindex(a))
  a isa Tuple && return length(a) == length(b) && all(_reader_hook_same(x, y, seen) for (x, y) in zip(a, b))
  fieldcount(typeof(a)) == 0 && return isequal(a, b)
  return all(f -> isdefined(a, f) == isdefined(b, f) && (!isdefined(a, f) || _reader_hook_same(getfield(a, f), getfield(b, f), seen)), fieldnames(typeof(a)))
end

function run_cgmes_reader_hook_tests()
  CI = SparlectraAdapters.CGMESImporter
  demo = joinpath(dirname(@__DIR__), "data", "cgmes_demo")
  cases = sort!(filter(c -> isdir(joinpath(demo, c)), readdir(demo)))
  # A placeholder for an alternative reader that works on the whole delivery.
  # Its header pass collects the documents itself and hands them on without
  # content (file = nothing); its document pass opens the delivery again and
  # parses the documents in the given order with the built-in XML reader.
  # The counters show which pass ran how often.
  header_calls = Ref(0)
  document_calls = Ref(0)
  documents_read = Ref(0)
  placeholder_headers = path -> begin
    header_calls[] += 1
    [CI.CGMESDocument(f.name, f.source, CI.readCGMESHeader(f), nothing) for f in CI.collectCGMESFiles(path)]
  end
  placeholder_documents = (path, docs; profile_filter, objects, byclass, multirefs) -> begin
    document_calls[] += 1
    content = Dict((f.source, f.name) => f for f in CI.collectCGMESFiles(path))
    map(docs) do d
      documents_read[] += 1
      CI.readCGMESFile!(objects, byclass, content[(d.source, d.name)]; profile_filter = profile_filter, multirefs = multirefs)
    end
  end
  reset_counters!() = (header_calls[] = 0; document_calls[] = 0; documents_read[] = 0)
  @testset "CGMES reader hook" begin (function ()
    @test CI.cgmes_reader_names() == [:default]
    @test CI.register_cgmes_reader!(:placeholder; read_documents = placeholder_documents, read_headers = placeholder_headers) === :placeholder
    # a reader that brings only the document pass: the built-in header pass
    # runs and hands the content on
    @test CI.register_cgmes_reader!(:placeholder_documents; read_documents = placeholder_documents) === :placeholder_documents
    try
      @test CI.cgmes_reader_names() == [:default, :placeholder, :placeholder_documents]
      @test CI.cgmes_reader(:placeholder).read_headers === placeholder_headers
      @test CI.cgmes_reader(:placeholder_documents).read_headers === nothing
      # the reserved name and an unknown name
      err = try
        CI.register_cgmes_reader!(:default; read_documents = placeholder_documents)
        nothing
      catch e
        # the expected failure: :default belongs to the built-in reader
        e isa ArgumentError || rethrow()
        e
      end
      @test err isa ArgumentError && occursin(":default is taken", err.msg)
      # ezxml, the name of the built-in reader in earlier configuration
      # files, selects it and cannot be registered for another reader
      @test CI.canonical_cgmes_reader_name(:ezxml) === :default
      @test CI.cgmes_reader(:ezxml) === CI.cgmes_reader(:default)
      @test :ezxml ∉ CI.cgmes_reader_names()
      @test_throws "another name of the reader :default" CI.register_cgmes_reader!(:ezxml; read_documents = placeholder_documents)
      @test _reader_hook_same(CI.loadCGMES(joinpath(demo, first(cases)); reader = :ezxml), CI.loadCGMES(joinpath(demo, first(cases))))
      @test _reader_hook_same(importCGMES(path = joinpath(demo, first(cases)), name = first(cases), reader = :ezxml).net, importCGMES(path = joinpath(demo, first(cases)), name = first(cases)).net)
      err = try
        CI.loadCGMES(joinpath(demo, first(cases)); reader = :unknown_reader)
        nothing
      catch e
        # the expected failure: the name is not registered
        e isa ArgumentError || rethrow()
        e
      end
      @test err isa ArgumentError && err.msg == "unknown CGMES reader :unknown_reader; registered readers: :default, :placeholder, :placeholder_documents"
      @test_throws ArgumentError importCGMES(path = joinpath(demo, first(cases)), reader = :unknown_reader)

      # selected by keyword: the same store and the same net on every demo
      # set; one header pass and one document pass per delivery
      @test length(cases) == 4
      for c in cases
        path = joinpath(demo, c)
        reset_counters!()
        s_default = CI.loadCGMES(path)
        @test header_calls[] == document_calls[] == 0
        s_alt = CI.loadCGMES(path; reader = :placeholder)
        @test header_calls[] == document_calls[] == 1
        @test documents_read[] == length(s_alt.files) > 0
        @test _reader_hook_same(s_default, s_alt)
        reset_counters!()
        n_default = importCGMES(path = path, name = c).net
        n_alt = importCGMES(path = path, name = c, reader = :placeholder).net
        @test header_calls[] == document_calls[] == 1
        @test _reader_hook_same(n_default, n_alt)
      end
      # the comparison tells two different deliveries apart
      @test !_reader_hook_same(CI.loadCGMES(joinpath(demo, cases[1])), CI.loadCGMES(joinpath(demo, cases[2])))

      # a ZIP delivery with boundary documents: the placeholder header pass
      # names archive members, the boundary objects come out the same
      igm = joinpath(demo, "sp_case6_igm")
      zip = joinpath(mktempdir(), "sp_case6_igm_CGMES.zip")
      ZipArchives.ZipWriter(zip) do w
        for f in sort(readdir(igm; join = true))
          ZipArchives.zip_newfile(w, basename(f))
          write(w, read(f))
        end
      end
      reset_counters!()
      docs = placeholder_headers(zip)
      @test length(docs) == length(readdir(igm)) && all(d -> d.source == zip && d.file === nothing, docs)
      @test count(d -> !isempty(intersect(d.info.profiles, (:EQ_BD, :TP_BD))), docs) == 2
      s_zip_default = CI.loadCGMES(zip)
      s_zip_alt = CI.loadCGMES(zip; reader = :placeholder)
      s_zip_docs = CI.loadCGMES(zip; reader = :placeholder_documents)
      @test header_calls[] == 2 && document_calls[] == 2
      @test !isempty(s_zip_default.boundary)
      @test s_zip_alt.boundary == s_zip_default.boundary == CI.loadCGMES(igm).boundary
      @test _reader_hook_same(s_zip_default, s_zip_alt)
      @test _reader_hook_same(s_zip_default, s_zip_docs)
      @test _reader_hook_same(importCGMES(path = zip, name = "sp_case6_igm").net, importCGMES(path = zip, name = "sp_case6_igm", reader = :placeholder).net)

      # contract violations of a reader give clear errors
      CI.register_cgmes_reader!(:placeholder_broken; read_documents = (path, docs; kw...) -> CI.CGMESFileInfo[], read_headers = placeholder_headers)
      err = try
        CI.loadCGMES(igm; reader = :placeholder_broken)
        nothing
      catch e
        # the expected failure: no file info per document
        e isa ArgumentError || rethrow()
        e
      end
      @test err isa ArgumentError && occursin("one CGMESFileInfo per document", err.msg)
      # the built-in document pass needs the content the header pass left out
      CI.register_cgmes_reader!(:placeholder_broken; read_documents = CI._default_read_documents, read_headers = placeholder_headers)
      @test_throws ArgumentError CI.loadCGMES(igm; reader = :placeholder_broken)

      # selected by cgmes_import.reader, through importCGMES(config), the
      # adapter options and the case import
      cfg = Sparlectra.SparlectraConfig(Dict{String,Any}("cgmes_import" => Dict{String,Any}("reader" => "placeholder")))
      @test cfg.cgmes.reader === :placeholder
      @test Sparlectra.SparlectraConfig(Dict{String,Any}()).cgmes.reader === :default
      @test SparlectraAdapters.cgmes_adapter_options(cfg).reader === :placeholder
      path14 = joinpath(demo, "sp_case14")
      reference = importCGMES(path = path14, name = "sp_case14").net
      reset_counters!()
      @test _reader_hook_same(importCGMES(cfg; path = path14, name = "sp_case14").net, reference)
      @test header_calls[] == 1
      reset_counters!()
      imported = Sparlectra.import_case(path14, cfg)
      @test header_calls[] == document_calls[] == 1
      @test length(imported.net.nodeVec) == length(reference.nodeVec)
      @test_throws ArgumentError Sparlectra.SparlectraConfig(Dict{String,Any}("cgmes_import" => Dict{String,Any}("reader" => "unknown_reader")))
      @test_throws ArgumentError SparlectraAdapters._validate_adapter_override("cgmes_import.reader", "unknown_reader")
      @test SparlectraAdapters._validate_adapter_override("cgmes_import.reader", "placeholder")
    finally
      # leave the registry as the package loads it
      for n in (:placeholder, :placeholder_documents, :placeholder_broken)
        delete!(CI._CGMES_READERS, n)
      end
    end
    @test CI.cgmes_reader_names() == [:default]
  end)() end
end
