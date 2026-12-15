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

# file: src/import/case_import.jl
# purpose: the one import entry point of the run path: format
#          detection, per-format construction, and the
#          ImportedCase record every service consumes. Format dispatch used
#          to exist five times across the services, and each copy applied a
#          different subset of the configuration.

"""
    ImportedCase

What one case import hands to a service run:

- `net`: the constructed network, configuration parameters stamped.
- `config`: the effective run configuration AFTER the import. It can differ
  from the general configuration that went in: the MATPOWER path may apply
  an auto profile and a projected start, the CGMES path resolves
  `cgmes_import.start_values` against the delivery it actually read.
- `format`: the detected (or requested) case format.
- `provenance`: source path, per-format import records (the CGMES import
  result with its short-circuit data and SV bookkeeping, the parsed DTF
  case, the auto-profile decision), for the artifacts a service writes.
- `studies`: the study definitions a case file carries (`short_circuit`);
  empty for every foreign format. Scenarios and contingency studies are read
  from the typed case (`scf_case_scenarios`), not from here.
- `overrides`: reserved for auto-profile recommendations as override level;
  empty while the MATPOWER context still rewrites the run configuration itself.
"""
struct ImportedCase
  net::Net
  config::SparlectraConfig
  format::Symbol
  provenance::Dict{String,Any}
  studies::NamedTuple
  overrides::Dict{String,Any}

  # The imported network carries the configuration it was built with, so a
  # later `runpf!(net; ...)` without an explicit `config` solves it under that
  # configuration instead of the globally active one. One inner constructor
  # covers every format path, so no importer can forget it.
  function ImportedCase(net::Net, config::SparlectraConfig, format::Symbol, provenance::Dict{String,Any}, studies::NamedTuple, overrides::Dict{String,Any})
    net._import_config = config
    return new(net, config, format, provenance, studies, overrides)
  end
end

const _EMPTY_CASE_STUDIES = (short_circuit = Dict{String,Any}(),)


"""
    _case_file_lead(case_path; nbytes = 4096) -> String

The first non-blank bytes of a case file, at most `nbytes`, with a UTF-8
byte order mark removed. Empty for a directory, a missing file or an empty
file. This is what format decisions look at: the extension is only a hint,
the content is the evidence. The bytes are not required to be valid UTF-8
(a MATPOWER comment in a Windows code page must not break detection).
"""
function _case_file_lead(case_path::AbstractString; nbytes::Int = 4096)::String
  isfile(case_path) || return ""
  bytes = open(io -> read(io, nbytes), case_path)
  if length(bytes) >= 3 && bytes[1] == 0xEF && bytes[2] == 0xBB && bytes[3] == 0xBF
    bytes = bytes[4:end]
  end
  return String(lstrip(String(bytes)))
end

# a JSON document, hence a Sparlectra or power-grid-model case file, opens
# with the root object
_case_file_looks_like_json(lead::AbstractString)::Bool = startswith(lead, "{")

"""
    _case_format_conflict(case_path, requested) -> Union{Nothing,String}

The reason an explicitly requested case format cannot apply to `case_path`,
or `nothing` when file and format agree. The verdict comes from the CONTENT,
not from the extension: a requested `:scf` needs a file that opens with a
JSON object, a requested `:matpower` one that does not (no MATPOWER reader
takes JSON). `:cgmes` and `:dtf_for001` are left alone on purpose, they
cover directories, ZIPs and the ambiguous `.DAT` files whose whole point is
the explicit choice. A missing file gets no verdict here; the reader names
it.

Found in practice: a per-case setting `case_format = scf` saved for
`sp_case118.m` sent the MATPOWER file into the SCF reader, which reported
`SCF JSON parse error at byte 1: invalid integer ""` (byte 1 is the `f` of
`function mpc`), a message that blames a JSON file nobody was reading. The
message here names the file, what it actually starts with, and the way out.
"""
function _case_format_conflict(case_path::AbstractString, requested::Symbol)::Union{Nothing,String}
  requested in (:scf, :matpower) || return nothing
  name = repr(basename(case_path))
  if isdir(case_path)
    requested === :scf || return nothing
    return string("The case input format is set to scf (Sparlectra Case Format, a JSON file), but ", name, " is a directory. Set the case input format to auto, or choose a .scf.json file.")
  end
  isfile(case_path) || return nothing
  lead = _case_file_lead(case_path)
  if requested === :scf && !_case_file_looks_like_json(lead)
    what = isempty(lead) ? "is empty" : string("starts with ", repr(first(lead, 24)))
    return string("The case input format is set to scf (Sparlectra Case Format, a JSON file), but ", name, " ", what,
      " and is not a JSON object. Set the case input format to auto so the file decides, or choose a .scf.json file.")
  elseif requested === :matpower && _case_file_looks_like_json(lead)
    return string("The case input format is set to matpower, but ", name, " starts with a JSON object (a Sparlectra case file). ",
      "Set the case input format to auto so the file decides, or choose a MATPOWER .m file.")
  end
  return nothing
end

"""
    CaseImporter(; format, stage, detect, import_case, import_context = nothing, resolve = nothing, default = false)

One case format that a package reads for [`import_case`](@ref) and
`run_sparlectra`. The core reads the Sparlectra Case Format (`.scf.json`,
plain power-grid-model JSON) and SCF time series itself; every other format
comes from a package that registers its importer with
[`register_case_importer!`](@ref) (SparlectraAdapters registers MATPOWER,
DTF, PowSyBl and CGMES in its `__init__`).

- `format`: the format symbol `import_case` reports (`:matpower`, ...).
- `stage`: where the probe runs in [`detect_case_format`](@ref): `:first`
  (before the SCF series manifest check), `:claims` (after it, before the
  JSON check) or `:fallback` (after the JSON check, in registration order).
- `detect(path)::Bool`: the probe; it reads at most the head of a file and
  may throw an `ArgumentError` that refuses a file by name.
- `import_case(path, input_config, general_config, provenance; name, run_kind, performance_profile, phase_callback)`:
  the import for a service run; returns an [`ImportedCase`](@ref).
- `import_context(filename, config; performance_profile, phase_callback)`:
  the import for `run_sparlectra`; returns the context named tuple
  `(net, config, projected_start_applied, auto_profile_result, auto_profile_overrides)`.
  `nothing` when `run_sparlectra` does not read the format.
- `resolve(casefile, path)`: the file a `run_sparlectra` case argument names,
  or `nothing` when the argument is not of this format.
- `default`: taken by detection when no probe claims the file.
"""
Base.@kwdef struct CaseImporter
  format::Symbol
  stage::Symbol
  detect::Function
  import_case::Function
  import_context::Union{Nothing,Function} = nothing
  resolve::Union{Nothing,Function} = nothing
  default::Bool = false
end

# the registered importers in registration order; a second registration of
# one format replaces the first in place, so the order stays stable when a
# package is reloaded
const _CASE_IMPORTERS = CaseImporter[]
const _CASE_IMPORTERS_LOCK = ReentrantLock()
const _CASE_IMPORTER_STAGES = (:first, :claims, :fallback)

"""
    register_case_importer!(importer::CaseImporter) -> CaseImporter

Register the importer of one case format (see [`CaseImporter`](@ref)). A
second registration of the same format replaces the first. Packages call it
in their `__init__`.
"""
function register_case_importer!(imp::CaseImporter)::CaseImporter
  imp.stage in _CASE_IMPORTER_STAGES || throw(ArgumentError("register_case_importer!: stage must be one of $(join(_CASE_IMPORTER_STAGES, ", ")); got $(imp.stage)."))
  imp.format in (:scf, :scf_series, :auto) && throw(ArgumentError("register_case_importer!: the format $(imp.format) is read by the core."))
  lock(_CASE_IMPORTERS_LOCK) do
    i = findfirst(x -> x.format === imp.format, _CASE_IMPORTERS)
    i === nothing ? push!(_CASE_IMPORTERS, imp) : (_CASE_IMPORTERS[i] = imp)
  end
  return imp
end

"""
    registered_case_formats() -> Vector{Symbol}

The formats of the registered case importers, in registration order.
"""
registered_case_formats()::Vector{Symbol} = lock(() -> [imp.format for imp in _CASE_IMPORTERS], _CASE_IMPORTERS_LOCK)

_case_importers()::Vector{CaseImporter} = lock(() -> copy(_CASE_IMPORTERS), _CASE_IMPORTERS_LOCK)
_case_importer(fmt::Symbol)::Union{Nothing,CaseImporter} = (i = findfirst(x -> x.format === fmt, _case_importers()); i === nothing ? nothing : _case_importers()[i])

# the hint for a file or a format no registered importer reads
function _no_case_importer_message(what::AbstractString)::String
  return string(what, " Sparlectra reads the Sparlectra Case Format (.scf.json) and SCF time series; ",
    "MATPOWER, DTF, PowSyBl and CGMES are read by the package SparlectraAdapters: add it to the environment and run `using SparlectraAdapters` first.")
end

"""
    can_import_case(adapter, path) -> Bool

Format adapter contract: content-based detection of a source of the
adapter's format, reading at most the first 4 KiB of a file. Format
adapters (SparlectraAdapters) add the methods.
"""
function can_import_case end

"""
    case_import_options_type(adapter) -> Type

Format adapter contract: the option struct of the adapter's importer.
Format adapters (SparlectraAdapters) add the methods.
"""
function case_import_options_type end

"""
    detect_case_format(case_path; requested = :auto) -> Symbol

The format of a case file or delivery, decided by its content; the
extension is only a hint. An explicit `requested` format is checked against
the file (`_case_format_conflict`) and returned. Order of the probes: the
registered importers of stage `:first` (PowSyBl), the SCF series manifest,
the importers of stage `:claims` (CGMES), a `.json` file or JSON content
(`:scf`), the importers of stage `:fallback` in registration order
(MATPOWER `.m`/`.jl`, DTF decks), then the importer registered as default.
A file no probe claims raises an `ArgumentError` that names the package of
the foreign formats.
"""
function detect_case_format(case_path::AbstractString; requested::Symbol = :auto)::Symbol
  importers = _case_importers()
  if requested !== :auto
    # an explicit format still has to fit the file, or the wrong reader
    # reports a parse error about a file of the other format
    conflict = _case_format_conflict(case_path, requested)
    conflict === nothing || throw(ArgumentError(conflict))
    (requested in (:scf, :scf_series) || any(imp -> imp.format === requested, importers)) ||
      throw(ArgumentError(_no_case_importer_message(string("The case format ", requested, " has no registered importer."))))
    return requested
  end
  # a PowSyBl bundle directory or IIDM file comes first: the CGMES probe
  # claims every directory and every .xml
  for imp in importers
    imp.stage === :first && imp.detect(case_path) && return imp.format
  end
  # an SCF time series is a zip as well; its manifest decides, before the
  # CGMES probe claims every .zip
  is_scf_series(case_path) && return :scf_series
  for imp in importers
    imp.stage === :claims && imp.detect(case_path) && return imp.format
  end
  ext = lowercase(splitext(case_path)[2])
  # Sparlectra Case Format (#342): self-describing JSON, recognized by its
  # extension (the canonical name is <case>.scf.json) ...
  ext == ".json" && return :scf
  # ... or by its content: a file that opens with a JSON object is a case
  # file whatever it is called (the extension is only a hint)
  _case_file_looks_like_json(_case_file_lead(case_path)) && return :scf
  # MATPOWER by its extension, then a DTF deck by its content (its probe
  # refuses a .DAT file the DTF reader does not read, by name)
  for imp in importers
    imp.stage === :fallback && imp.detect(case_path) && return imp.format
  end
  i = findfirst(imp -> imp.default, importers)
  i === nothing || return importers[i].format
  throw(ArgumentError(_no_case_importer_message(string(repr(basename(String(case_path))), " is not a Sparlectra case file."))))
end


"""
    import_case(path, general_config; requested_format, name, performance_profile, phase_callback) -> ImportedCase

Import a case of any format for a service run. Detection follows
`detect_case_format` unless `requested_format` names the format
explicitly. Construction goes through the same per-format paths the
power-flow service used, so every service gets the identical network for
the identical file: the shared context for MATPOWER and the case format
(auto profile, projected start, configuration stamping), the
configured CGMES import with the start-values decision, and the DTF build
with its DC-line rejection.

An SCF time series (`:scf_series`) imports as its base case, with the
units the base case parks parked (`build_net(series)`); the steps are not
applied.

Format policy stays with the caller: a service that does not accept a
format checks `ImportedCase.format` and words its own refusal, because the
wording of those refusals is part of each service's contract.
"""
function import_case(path::AbstractString, general_config::SparlectraConfig; requested_format::Symbol = :auto, run_kind::Symbol = :powerflow, name::AbstractString = basename(path), performance_profile = nothing, phase_callback = phase -> nothing)
  fmt = detect_case_format(String(path); requested = requested_format)
  provenance = Dict{String,Any}("source_path" => String(path))
  # a flat start is a flat start for every format: the projection, the DC
  # seed and the two start modes are off for this run
  # (_flatstart_profile_config); the caller reports the overridden keys in
  # its run log. CGMES decides the start only after the import
  # (cgmes_import.start_values), so its list is computed there.
  input_config = general_config
  general_config, flatstart_overrides = _flatstart_profile_config(general_config)
  provenance["flatstart_overrides"] = flatstart_overrides
  if fmt === :scf || fmt === :scf_series
    ctx = _import_sparlectra_context(String(path), nothing, general_config; performance_profile = performance_profile)
    provenance["auto_profile_result"] = ctx.auto_profile_result
    provenance["projected_start_applied"] = ctx.projected_start_applied
    studies = fmt === :scf ? scf_case_studies(String(path)) : _EMPTY_CASE_STUDIES
    # the auto profile's decisions ride on the imported case as dotted
    # overrides (the context still applies them to its effective config)
    return ImportedCase(ctx.net, ctx.config, fmt, provenance, studies, ctx.auto_profile_overrides)
  end
  # every other format: the importer a package registered for it
  imp = _case_importer(fmt)
  imp === nothing && throw(ArgumentError(_no_case_importer_message(string("import_case: the case format ", fmt, " of ", basename(String(path)), " has no registered importer."))))
  return imp.import_case(String(path), input_config, general_config, provenance; name = name, run_kind = run_kind, performance_profile = performance_profile, phase_callback = phase_callback)
end

