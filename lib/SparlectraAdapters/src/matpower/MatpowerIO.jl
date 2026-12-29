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

# file: lib/SparlectraAdapters/src/matpower/MatpowerIO.jl
# purpose: MatpowerIO module: reads MATPOWER .m and generated .jl case files
#          into MatpowerCase, builds the MATPOWER-side Ybus, and provides
#          reference mismatch statistics and contingency helpers

module MatpowerIO
using LinearAlgebra, Printf, SparseArrays

export MatpowerCase, UnsupportedMatpowerDclineError, read_case, read_case_m, read_case_julia, build_ybus_matpower, vmva_power_mismatch_stats, for001_contingency_branch_indices

using LinearAlgebra

const _matpower_trace_legacy_keys = ("1", "true", "yes", "on")

@inline function _trace_matpower_legacy_bus_type_warnings()::Bool
  return lowercase(get(ENV, "SPARLECTRA_TRACE_LEGACY_BUSTYPE", "0")) in _matpower_trace_legacy_keys
end

function _format_bus_vm_fallback_examples(rows; max_examples::Int = 8)::String
  examples = String[]
  for row in Iterators.take(rows, max(max_examples, 0))
    push!(examples, @sprintf("BUS_I=%d BUS.VM=%.5f", row.busI, row.bus_vm))
  end
  return isempty(examples) ? "none" : join(examples, "; ")
end

@inline function _angle_delta_deg(calc_deg::Real, ref_deg::Real)::Float64
  return mod(Float64(calc_deg) - Float64(ref_deg) + 180.0, 360.0) - 180.0
end

function _normalize_matpower_shift_unit(unit)::Symbol
  value = Symbol(lowercase(String(unit)))
  value in (:deg, :degree, :degrees) && return :deg
  value in (:rad, :radian, :radians) && return :rad
  error(string("matpower_shift_unit must be \"deg\" or \"rad\" (got ", unit, ")."))
end

function _matpower_shift_radians(raw_shift::Float64; sign::Float64 = 1.0, unit::Symbol = :deg)::Float64
  shift_rad = unit == :rad ? raw_shift : deg2rad(raw_shift)
  return sign * shift_rad
end

function _normalize_matpower_ratio_mode(mode)::Symbol
  value = Symbol(lowercase(String(mode)))
  value === :normal && return :normal
  value === :reciprocal && return :reciprocal
  error(string("matpower_ratio must be \"normal\" or \"reciprocal\" (got ", mode, ")."))
end

function _matpower_import_ratio(raw_ratio::Float64; mode::Symbol = :normal)::Float64
  ratio = raw_ratio == 0.0 ? 1.0 : raw_ratio
  return mode === :reciprocal ? inv(ratio) : ratio
end

import ..Sparlectra: setVmVa!, setNodeType!, getNodeType, PQ

"""
Container for a MATPOWER case (case format v2/v2-ish).
All matrices are stored as Float64 matrices, names as Vector{String} when available.
"""
struct MatpowerCase
  name::String
  baseMVA::Float64
  bus::Matrix{Float64}
  gen::Matrix{Float64}
  branch::Matrix{Float64}
  gencost::Union{Nothing,Matrix{Float64}}
  bus_name::Union{Nothing,Vector{String}}
  branch_name::Union{Nothing,Vector{String}}
  branch_kind::Union{Nothing,Vector{String}}
  for001_contingencies::Union{Nothing,Vector{String}}
  dcline::Union{Nothing,Matrix{Float64}}
  sparlectra::Union{Nothing,NamedTuple}
end

MatpowerCase(name::String, baseMVA::Float64, bus::Matrix{Float64}, gen::Matrix{Float64}, branch::Matrix{Float64}, gencost::Union{Nothing,Matrix{Float64}}, bus_name::Union{Nothing,Vector{String}}, dcline::Union{Nothing,Matrix{Float64}}) =
  MatpowerCase(name, baseMVA, bus, gen, branch, gencost, bus_name, nothing, nothing, nothing, dcline, nothing)

MatpowerCase(name::String, baseMVA::Float64, bus::Matrix{Float64}, gen::Matrix{Float64}, branch::Matrix{Float64}, gencost::Union{Nothing,Matrix{Float64}}, bus_name::Union{Nothing,Vector{String}}) =
  MatpowerCase(name, baseMVA, bus, gen, branch, gencost, bus_name, nothing)

MatpowerCase(name::String, baseMVA::Float64, bus::Matrix{Float64}, gen::Matrix{Float64}, branch::Matrix{Float64}, gencost::Union{Nothing,Matrix{Float64}}, bus_name::Union{Nothing,Vector{String}}, branch_name::Union{Nothing,Vector{String}}, branch_kind::Union{Nothing,Vector{String}}, for001_contingencies::Union{Nothing,Vector{String}}, dcline::Union{Nothing,Matrix{Float64}}) =
  MatpowerCase(name, baseMVA, bus, gen, branch, gencost, bus_name, branch_name, branch_kind, for001_contingencies, dcline, nothing)

struct UnsupportedMatpowerDclineError <: Exception
  message::String
  details::Dict{String,Any}
end

Base.showerror(io::IO, err::UnsupportedMatpowerDclineError) = print(io, err.message)

function matpower_dcline_diagnostics(mpc::MatpowerCase; casefile::Union{Nothing,AbstractString} = nothing)::Dict{String,Any}
  dcline = mpc.dcline
  details = Dict{String,Any}(
    "matpower_dcline_present" => dcline !== nothing,
    "matpower_dcline_unsupported" => false,
    "matpower_dcline_active_count" => 0,
    "failure_reason" => "none",
    "casefile" => casefile === nothing ? mpc.name : String(casefile),
  )
  dcline === nothing && return details
  details["matpower_dcline_rows"] = size(dcline, 1)
  status_col = size(dcline, 2) >= 3 ? 3 : 0
  active_rows = status_col == 0 ? Int[] : findall(row -> dcline[row, status_col] != 0.0, axes(dcline, 1))
  details["matpower_dcline_active_count"] = length(active_rows)
  isempty(active_rows) && return details
  details["matpower_dcline_unsupported"] = true
  details["failure_reason"] = "unsupported_matpower_dcline"
  if size(dcline, 2) >= 5
    total_pf = sum(dcline[active_rows, 4])
    total_pt = sum(dcline[active_rows, 5])
    details["total_pf_mw"] = total_pf
    details["total_pt_mw"] = total_pt
    details["total_loss_mw"] = total_pf - total_pt
  end
  return details
end

function matpower_dcline_diagnostics(mpc; casefile::Union{Nothing,AbstractString} = nothing)::Dict{String,Any}
  name = hasproperty(mpc, :name) ? String(getproperty(mpc, :name)) : "mpc"
  dcline = hasproperty(mpc, :dcline) ? getproperty(mpc, :dcline) : nothing
  case = MatpowerCase(name, 1.0, zeros(0, 13), zeros(0, 21), zeros(0, 13), nothing, nothing, dcline === nothing ? nothing : Matrix{Float64}(dcline))
  return matpower_dcline_diagnostics(case; casefile = casefile)
end

function unsupported_dcline_message(details::AbstractDict)::String
  casefile = get(details, "casefile", "unknown")
  active_count = get(details, "matpower_dcline_active_count", 0)
  parts = String[
    "MATPOWER case contains active `mpc.dcline` entries and matpower_import.matpower_dcline_mode is not `pf_injections`. The run was aborted before power-flow solution. Set `matpower_import.matpower_dcline_mode: pf_injections` (the shipped default) to model each DC line as a per-terminal injection pair instead.",
    "casefile = $(casefile)",
    "active_dcline_count = $(active_count)",
  ]
  haskey(details, "total_pf_mw") && push!(parts, string("total_pf_mw = ", get(details, "total_pf_mw", 0.0)))
  haskey(details, "total_pt_mw") && push!(parts, string("total_pt_mw = ", get(details, "total_pt_mw", 0.0)))
  haskey(details, "total_loss_mw") && push!(parts, string("total_loss_mw = ", get(details, "total_loss_mw", 0.0)))
  return join(parts, "\n")
end

function assert_no_active_dcline(mpc::MatpowerCase; casefile::Union{Nothing,AbstractString} = nothing)
  details = matpower_dcline_diagnostics(mpc; casefile = casefile)
  get(details, "matpower_dcline_unsupported", false) || return details
  throw(UnsupportedMatpowerDclineError(unsupported_dcline_message(details), details))
end

function assert_no_active_dcline(mpc; casefile::Union{Nothing,AbstractString} = nothing)
  details = matpower_dcline_diagnostics(mpc; casefile = casefile)
  get(details, "matpower_dcline_unsupported", false) || return details
  throw(UnsupportedMatpowerDclineError(unsupported_dcline_message(details), details))
end

"""
	legacy_sort_bus(mpc::MatpowerCase) -> MatpowerCase

Mimics the legacy `casefileparser` behavior:
- Sorts `bus` rows by BUS_I (column 1) ascending.
- Does NOT reorder `gen` or `branch`.
This keeps results compatible with the old importer.
"""
function legacy_sort_bus(mpc::MatpowerCase)::MatpowerCase
  bus = mpc.bus
  issorted(@view bus[:, 1]) && return mpc
  perm = sortperm(bus[:, 1])  # sort by BUS_I
  bus_sorted = bus[perm, :]
  bus_name = (mpc.bus_name !== nothing && length(mpc.bus_name) == size(bus, 1)) ? mpc.bus_name[perm] : mpc.bus_name
  return MatpowerCase(mpc.name, mpc.baseMVA, bus_sorted, mpc.gen, mpc.branch, mpc.gencost, bus_name, mpc.branch_name, mpc.branch_kind, mpc.for001_contingencies, mpc.dcline, mpc.sparlectra)
end

"""
	normalize_branch_tap!(branch)

MATPOWER semantics:
- column 9 (TAP) == 0 means "no transformer tap specified" and is treated electrically as 1.0 by Y-bus stamping and import code.

This helper is kept for callers that explicitly want normalized data, but `read_case` preserves raw TAP values so import code can tell `TAP == 1` between two voltage levels (a transformer with ratio 1) from `TAP == 0`.
"""
function normalize_branch_tap!(branch::AbstractMatrix{<:Real})
  ncol = size(branch, 2)
  ncol < 9 && return branch
  anz = size(branch, 1)
  @inbounds for e ∈ 1:anz
    if branch[e, 9] == 0.0
      branch[e, 9] = 1.0
    end
  end
  return branch
end

"""
	read_case(path::AbstractString; legacy_compat::Bool=true) -> MatpowerCase

Dispatches based on file extension:
- `.m`  => `read_case_m`
- `.jl` => `read_case_julia` (expects file returns `MatpowerCase` or `NamedTuple`)
"""
function read_case(path::AbstractString; legacy_compat::Bool = true)
  lpath = lowercase(path)
  mpc = if endswith(lpath, ".m")
    read_case_m(path; legacy_compat = legacy_compat)
  elseif endswith(lpath, ".jl")
    read_case_julia(path; legacy_compat = legacy_compat)
  else
    error("Unsupported case file extension. Expected .m or .jl, got: $path")
  end
  return mpc
end

"""
	read_case_julia(path::AbstractString; legacy_compat::Bool=true) -> MatpowerCase

The `.jl` file should either:
(A) return a `MatpowerCase`, OR
(B) return a `NamedTuple` with fields: `baseMVA, bus, gen, branch` and optional `gencost, bus_name, name`.
"""
function read_case_julia(path::AbstractString; legacy_compat::Bool = true)
  obj = include(abspath(path))

  mpc = if obj isa MatpowerCase
    obj
  elseif obj isa NamedTuple
    name = get(obj, :name, splitext(basename(path))[1])
    baseMVA = Float64(obj.baseMVA)
    bus = Matrix{Float64}(obj.bus)
    gen = Matrix{Float64}(obj.gen)
    branch = Matrix{Float64}(obj.branch)

    gencost = haskey(obj, :gencost) ? (obj.gencost === nothing ? nothing : Matrix{Float64}(obj.gencost)) : nothing
    bus_name = haskey(obj, :bus_name) ? (obj.bus_name === nothing ? nothing : Vector{String}(obj.bus_name)) : nothing
    branch_name = haskey(obj, :branch_name) ? (obj.branch_name === nothing ? nothing : Vector{String}(obj.branch_name)) : nothing
    branch_kind = haskey(obj, :branch_kind) ? (obj.branch_kind === nothing ? nothing : Vector{String}(obj.branch_kind)) : nothing
    for001_contingencies = haskey(obj, :for001_contingencies) ? (obj.for001_contingencies === nothing ? nothing : Vector{String}(obj.for001_contingencies)) : nothing
    dcline = haskey(obj, :dcline) ? (obj.dcline === nothing ? nothing : Matrix{Float64}(obj.dcline)) : nothing
    sparlectra = haskey(obj, :sparlectra) ? obj.sparlectra : nothing
    MatpowerCase(String(name), baseMVA, bus, gen, branch, gencost, bus_name, branch_name, branch_kind, for001_contingencies, dcline, sparlectra)
  else
    error("Julia case file must return MatpowerCase or NamedTuple, got: $(typeof(obj))")
  end

  return legacy_compat ? legacy_sort_bus(mpc) : mpc
end

"""
	read_case_m(path::AbstractString; legacy_compat::Bool=true) -> MatpowerCase

Best-effort parser for typical MATPOWER case files (*.m).
Parses:
- `mpc.baseMVA`
- `mpc.bus`
- `mpc.gen`
- `mpc.branch`
- optional: `mpc.gencost`
- optional: `mpc.bus_name`
"""
function read_case_m(path::AbstractString; legacy_compat::Bool = true)
  txt = read(path, String)
  name = splitext(basename(path))[1]

  # Remove MATLAB comments (%) but keep line structure
  txt = _strip_matlab_comments(txt)

  baseMVA = parse_baseMVA(txt)

  # fixed widths to match MATPOWER v2 tables
  bus    = parse_matrix_block(txt, "mpc.bus"; ncols = 13)
  gen    = parse_matrix_block(txt, "mpc.gen"; ncols = 21)
  branch = parse_matrix_block(txt, "mpc.branch"; ncols = 13)

  gencost = try_parse_matrix_block(txt, "mpc.gencost")
  # optional block: absent is normal, present but unreadable is reported
  # (it used to vanish without a message, #471)
  gencost === nothing && occursin(r"mpc\.gencost\s*=", txt) && @warn "MATPOWER case $(name): mpc.gencost is present but could not be parsed; the case is imported without generator costs."
  bus_name = try_parse_string_vector(txt, "mpc.bus_name")
  branch_name = try_parse_string_vector(txt, "mpc.branch_name")
  branch_kind = try_parse_string_vector(txt, "mpc.branch_kind")
  for001_contingencies = try_parse_string_vector(txt, "mpc.for001_contingencies")
  dcline = try_parse_matrix_block(txt, "mpc.dcline")
  sparlectra = try_parse_sparlectra_extension(txt)

  mpc = MatpowerCase(name, baseMVA, bus, gen, branch, gencost, bus_name, branch_name, branch_kind, for001_contingencies, dcline, sparlectra)
  apply_supported_postprocessing!(mpc, txt)
  return legacy_compat ? legacy_sort_bus(mpc) : mpc
end

function apply_supported_postprocessing!(mpc::MatpowerCase, txt::AbstractString)
  bus = mpc.bus
  branch = mpc.branch

  # Support common MATPOWER scripts that store branch r/x in Ohm
  # and convert to per-unit at the end of the case file.
  has_ohm_to_pu =
    occursin("mpc.branch(:, [BR_R BR_X])", txt) &&
    occursin("Vbase^2 / Sbase", txt)
  if has_ohm_to_pu
    base_kV = bus[1, 10]  # BASE_KV column in MATPOWER bus table
    vbase = base_kV * 1e3
    sbase = mpc.baseMVA * 1e6
    zbase = vbase^2 / sbase
    branch[:, 3] ./= zbase  # BR_R
    branch[:, 4] ./= zbase  # BR_X
  end

  # Support common MATPOWER scripts that declare loads in kW/kVAr (or kVA)
  # and convert to MW/MVAr by dividing by 1e3.
  has_pdqd_div_1e3 = occursin("mpc.bus(:, [PD, QD]) = mpc.bus(:, [PD, QD]) / 1e3", txt)
  if has_pdqd_div_1e3
    bus[:, 3] ./= 1e3  # PD
    bus[:, 4] ./= 1e3  # QD
  end

  # Support common conversion from apparent power at fixed pf to PD/QD.
  # Equivalent MATLAB pattern:
  #   pf = ...
  #   mpc.bus(:, QD) = mpc.bus(:, PD) * sin(acos(pf));
  #   mpc.bus(:, PD) = mpc.bus(:, PD) * pf;
  m_pf = match(r"\bpf\s*=\s*([0-9]+(?:\.[0-9]+)?)\s*;", txt)
  has_pf_conversion =
    m_pf !== nothing &&
    occursin("mpc.bus(:, QD) = mpc.bus(:, PD) * sin(acos(pf));", txt) &&
    occursin("mpc.bus(:, PD) = mpc.bus(:, PD) * pf;", txt)
  if has_pf_conversion
    pf = parse(Float64, m_pf.captures[1])
    bus[:, 4] .= bus[:, 3] .* sin(acos(pf))  # QD from PD and pf
    bus[:, 3] .*= pf                          # PD scaled by pf
  end

  return mpc
end

# Removes MATLAB `%` comments while keeping the line structure. Byte-identical
# to truncating every line at its first `%` (including `"abc%x\r\n"` →
# `"abc\n"`, since the skip runs up to the next `\n`). `%` and `\n` are ASCII,
# so the byte scan is UTF-8-safe. Files without any `%` are returned unchanged.
function _strip_matlab_comments(txt::String)::String
  bytes = codeunits(txt)
  any(==(UInt8('%')), bytes) || return txt
  out = Base.StringVector(length(bytes))
  n = 0
  i = 1
  nb = length(bytes)
  @inbounds while i <= nb
    b = bytes[i]
    if b == UInt8('%')
      while i <= nb && bytes[i] != UInt8('\n')
        i += 1
      end
    else
      n += 1
      out[n] = b
      i += 1
    end
  end
  resize!(out, n)
  return String(out)
end

function parse_baseMVA(txt::String)
  m = match(r"mpc\.baseMVA\s*=\s*([0-9]+(?:\.[0-9]+)?)\s*;", txt)
  m === nothing && error("Could not find `mpc.baseMVA = ...;` in MATPOWER file.")
  return parse(Float64, m.captures[1])
end

function try_parse_matrix_block(txt::String, key::String)
  try
    return parse_matrix_block(txt, key)
  catch
    return nothing
  end
end

function parse_matrix_block(txt::String, key::String; ncols::Int = 0)
  body = _find_matpower_matrix_body(txt, key)

  if ncols > 0
    return parse_numeric_matrix_ncols(body, key; ncols = ncols)
  else
    return parse_numeric_matrix(body, key)
  end
end

function _find_matpower_matrix_body(txt::String, key::String)::SubString{String}
  key_range = findfirst(key, txt)
  key_range === nothing && error("Could not find matrix block `$key = [ ... ];`")

  cursor = nextind(txt, last(key_range))
  while cursor <= lastindex(txt) && isspace(txt[cursor])
    cursor = nextind(txt, cursor)
  end

  cursor <= lastindex(txt) && txt[cursor] == '=' ||
    error("Could not find `=` after matrix block key `$key`.")

  cursor = nextind(txt, cursor)
  while cursor <= lastindex(txt) && isspace(txt[cursor])
    cursor = nextind(txt, cursor)
  end

  cursor <= lastindex(txt) && txt[cursor] == '[' ||
    error("Could not find `[` after matrix block key `$key`.")

  body_start = nextind(txt, cursor)
  close_range = findnext("];", txt, body_start)
  close_range === nothing && error("Could not find closing `];` for matrix block `$key`.")

  return SubString(txt, body_start:prevind(txt, first(close_range)))
end

# MATLAB accepts both `;` and bare newlines as matrix row separators. Official
# MATPOWER cases terminate every row with `;`, but e.g. RTS-GMLC relies on
# newline-separated rows only: splitting on `;` alone would silently collapse
# the whole matrix into a single row.
const _MATPOWER_ROW_SEPARATORS = in(";\r\n")

@inline function _row_has_token(row::AbstractString)::Bool
  for c in row
    isspace(c) || return true
  end
  return false
end

@inline function _count_row_tokens(row::AbstractString)::Int
  count = 0
  in_token = false
  for c in row
    if isspace(c)
      in_token = false
    elseif !in_token
      in_token = true
      count += 1
    end
  end
  return count
end

# Parses up to `maxvals` whitespace-separated numbers of `row` into `dest`
# (tokens beyond `maxvals` are ignored: MATPOWER fixed-width truncation).
# Returns the number of parsed values; 0 means a blank row. Allocation-free:
# tokens are SubString views of the row.
function _parse_matpower_row!(dest::AbstractVector{Float64}, row::AbstractString, maxvals::Int)::Int
  i = firstindex(row)
  last_i = lastindex(row)
  count = 0
  while i <= last_i && count < maxvals
    while i <= last_i && isspace(row[i])
      i = nextind(row, i)
    end
    i > last_i && break
    start = i
    while i <= last_i && !isspace(row[i])
      i = nextind(row, i)
    end
    count += 1
    @inbounds dest[count] = parse(Float64, SubString(row, start, prevind(row, i)))
  end
  return count
end

# best-effort: auto width; IMPORTANT: fill with 0.0 (not NaN)
function parse_numeric_matrix(body::AbstractString, key::AbstractString)
  row_count = 0
  maxcols = 0
  for rr in eachsplit(body, _MATPOWER_ROW_SEPARATORS)
    ntok = _count_row_tokens(rr)
    ntok == 0 && continue
    row_count += 1
    maxcols = max(maxcols, ntok)
  end
  row_count == 0 && error("Matrix `$key` appears empty or could not be parsed.")

  M = zeros(Float64, row_count, maxcols)
  rowbuf = Vector{Float64}(undef, maxcols)
  i = 0
  for rr in eachsplit(body, _MATPOWER_ROW_SEPARATORS)
    n = _parse_matpower_row!(rowbuf, rr, maxcols)
    n == 0 && continue
    i += 1
    @inbounds for j = 1:n
      M[i, j] = rowbuf[j]
    end
  end
  return M
end

# fixed width path: pad/truncate to exactly ncols with zeros
function parse_numeric_matrix_ncols(body::AbstractString, key::AbstractString; ncols::Int)
  row_count = 0
  for rr in eachsplit(body, _MATPOWER_ROW_SEPARATORS)
    _row_has_token(rr) && (row_count += 1)
  end
  row_count == 0 && error("Matrix `$key` appears empty or could not be parsed.")

  M = zeros(Float64, row_count, ncols)
  rowbuf = Vector{Float64}(undef, ncols)
  i = 0
  for rr in eachsplit(body, _MATPOWER_ROW_SEPARATORS)
    n = _parse_matpower_row!(rowbuf, rr, ncols)
    n == 0 && continue
    i += 1
    @inbounds for j = 1:n
      M[i, j] = rowbuf[j]
    end
  end
  return M
end

function try_parse_string_vector(txt::String, key::String)
  key_re = replace(key, "." => raw"\.")
  re = Regex(key_re * raw"\s*=\s*\{\s*(.*?)\s*\}\s*;", "s")
  m = match(re, txt)
  m === nothing && return nothing
  body = m.captures[1]

  names = String[]
  for mm in eachmatch(r"'([^']*)'", body)
    push!(names, mm.captures[1])
  end
  isempty(names) ? nothing : names
end

try_parse_bus_name(txt::String) = try_parse_string_vector(txt, "mpc.bus_name")

function _parse_matlab_struct_value(value::AbstractString)
  v = strip(String(value))
  if startswith(v, "'") && endswith(v, "'")
    return replace(v[2:prevind(v, lastindex(v))], "''" => "'")
  end
  if lowercase(v) == "nan"
    return NaN
  end
  return parse(Float64, v)
end

function _parse_sparlectra_transformer_loss_struct(body::AbstractString)
  pairs = Pair{Symbol,Any}[]
  for m in eachmatch(r"'([^']+)'\s*,\s*([^,]+)(?:,|$)", String(body))
    push!(pairs, Symbol(m.captures[1]) => _parse_matlab_struct_value(m.captures[2]))
  end
  return (; pairs...)
end

function try_parse_sparlectra_extension(txt::String)
  occursin("mpc.sparlectra", txt) || return nothing
  version_match = match(r"mpc\.sparlectra\.format_version\s*=\s*([0-9]+)\s*;", txt)
  version = version_match === nothing ? 0 : parse(Int, version_match.captures[1])
  version == 1 || throw(ArgumentError("Unsupported Sparlectra MATPOWER extension format_version=$(version)."))
  warning_match = match(r"mpc\.sparlectra\.warning\s*=\s*'((?:''|[^'])*)'\s*;", txt)
  warning = warning_match === nothing ? "" : replace(warning_match.captures[1], "''" => "'")
  losses = NamedTuple[]
  block_match = match(r"(?s)mpc\.sparlectra\.transformer_losses\s*=\s*\{(.*?)\}\s*;", txt)
  if block_match !== nothing
    for m in eachmatch(r"struct\((.*?)\)\s*;?", block_match.captures[1])
      push!(losses, _parse_sparlectra_transformer_loss_struct(m.captures[1]))
    end
  end
  tap_changer_model_match = match(r"mpc\.sparlectra\.tap_changer_model\s*=\s*'((?:''|[^'])*)'\s*;", txt)
  tap_changer_model = tap_changer_model_match === nothing ? nothing : replace(tap_changer_model_match.captures[1], "''" => "'")
  solution_written_match = match(r"mpc\.sparlectra\.solution_written\s*=\s*([0-9]+)\s*;", txt)
  solution_written = solution_written_match === nothing ? false : parse(Int, solution_written_match.captures[1]) == 1
  # Optional impedance-less busbar couplers (BusLink): one row per link,
  # columns fbus tbus status (status 1 = closed) and, since 2.4.0, the
  # current limit in kA (0 = none). Standard MATPOWER has no
  # switch concept, so this lives in the versioned extension namespace.
  # the blocks are presence-gated, so a present but malformed block (e.g.
  # ragged rows) must throw instead of silently disappearing
  links = nothing
  if occursin("mpc.sparlectra.links", txt)
    links = try
      parse_matrix_block(txt, "mpc.sparlectra.links")
    catch err
      throw(ArgumentError("mpc.sparlectra.links could not be parsed: $(sprint(showerror, err))"))
    end
  end
  if links !== nothing && !(size(links, 2) in (3, 4))
    throw(ArgumentError("mpc.sparlectra.links needs 3 or 4 columns (fbus tbus status imax_kA), got $(size(links, 2))."))
  end
  # Optional tap-changer nameplate data: standard MATPOWER carries only the
  # continuous TAP/SHIFT columns (current ratio/angle, no step grid, no
  # positions). One row per transformer branch, columns
  #   branch  tap_step  tap_min_step  tap_max_step  tap_current_step
  #   phase_step_deg  phase_min_step  phase_max_step  phase_current_step
  # where branch is the 1-based mpc.branch row, tap_step is the per-step
  # fraction of the estimator's r-grid (0 = no ratio tap changer),
  # phase_step_deg the degrees per phase step (0 = no phase tap changer),
  # and current steps may be fractional (a controller can leave a tap
  # between mechanical positions). Optional columns: 10 psi_deg, 11
  # phase_du_step, 12 ratio_grid (0 = the fraction grid above, 1 = the
  # linear grid of a CGMES changer, ratio = neutral + n * tap_step).
  # Columns 13 neutral_ratio and 14 neutral_shift_deg (0.50.0, #513) come
  # as a pair and are the marker of the current rule: TAP/SHIFT in
  # mpc.branch carry the ratio and shift in effect, the neutral position
  # stands here. A block of 9 to 12 columns is the rule before 0.50.0:
  # TAP/SHIFT are the neutral position and the steps move the tap off it.
  tap_changers = nothing
  if occursin("mpc.sparlectra.tap_changers", txt)
    tap_changers = try
      parse_matrix_block(txt, "mpc.sparlectra.tap_changers")
    catch err
      throw(ArgumentError("mpc.sparlectra.tap_changers could not be parsed: $(sprint(showerror, err))"))
    end
  end
  if tap_changers !== nothing && !(size(tap_changers, 2) in (9, 10, 11, 12, 14))
    throw(ArgumentError("mpc.sparlectra.tap_changers needs 9 columns (branch tap_step tap_min_step tap_max_step tap_current_step phase_step_deg phase_min_step phase_max_step phase_current_step) plus optional columns 10 psi_deg (PST regulating-vector direction, 0 = unspecified -> 90), 11 phase_du_step (additional-voltage amplitude per step for a Delta-u PST; exclusive with phase_step_deg), 12 ratio_grid (0 = fraction grid, 1 = linear grid) and the pair 13 neutral_ratio, 14 neutral_shift_deg (TAP/SHIFT then carry the position in effect), got $(size(tap_changers, 2))."))
  end
  if tap_changers !== nothing && size(tap_changers, 2) == 14
    for r in axes(tap_changers, 1)
      tap_changers[r, 13] != 0.0 || throw(ArgumentError("mpc.sparlectra.tap_changers row $(r): column 13 (neutral_ratio) must not be 0, the row names a transformer."))
    end
  end
  if tap_changers !== nothing && size(tap_changers, 2) >= 12
    for g in view(tap_changers, :, 12)
      g in (0.0, 1.0) || throw(ArgumentError("mpc.sparlectra.tap_changers column 12 (ratio_grid) must be 0 (fraction grid) or 1 (linear grid), got $(g)."))
    end
  end
  branch_shunts = nothing
  if occursin("mpc.sparlectra.branch_shunts", txt)
    branch_shunts = try
      parse_matrix_block(txt, "mpc.sparlectra.branch_shunts")
    catch err
      throw(ArgumentError("mpc.sparlectra.branch_shunts could not be parsed: $(sprint(showerror, err))"))
    end
    size(branch_shunts, 2) == 4 || throw(ArgumentError("mpc.sparlectra.branch_shunts needs 4 columns (branch bus Gs_MW Bs_MVar), got $(size(branch_shunts, 2))."))
  end
  # Optional auxiliary buses (0.50.0): one BUS_I per row, the buses Sparlectra
  # built as auxiliary (three-winding star points, internal nodes). The role
  # sets the solver's flat start of such a bus; the bus name no longer marks
  # it since a bus keeps its own name.
  aux_buses = nothing
  if occursin("mpc.sparlectra.aux_buses", txt)
    aux_buses = try
      parse_matrix_block(txt, "mpc.sparlectra.aux_buses")
    catch err
      throw(ArgumentError("mpc.sparlectra.aux_buses could not be parsed: $(sprint(showerror, err))"))
    end
    # a column (one bus per row, as the exporter writes it) or one row
    (isempty(aux_buses) || size(aux_buses, 1) == 1 || size(aux_buses, 2) == 1) || throw(ArgumentError("mpc.sparlectra.aux_buses needs one bus number per row, got $(size(aux_buses, 1))x$(size(aux_buses, 2))."))
  end
  return (format_version = version, warning = warning, transformer_losses = losses, tap_changer_model = tap_changer_model, solution_written = solution_written, links = links, tap_changers = tap_changers, branch_shunts = branch_shunts, aux_buses = aux_buses)
end

function for001_contingency_branch_indices(mpc::MatpowerCase)::Vector{Int}
  contingencies = mpc.for001_contingencies
  names = mpc.branch_name
  contingencies === nothing && return Int[]
  names === nothing && throw(ArgumentError("Cannot map FOR001 contingencies: mpc.branch_name is missing."))
  index_by_name = Dict{String,Int}()
  for (idx, name) in pairs(names)
    haskey(index_by_name, name) && throw(ArgumentError("Cannot map FOR001 contingencies: duplicate branch_name `$(name)`."))
    index_by_name[name] = idx
  end
  indices = Int[]
  for name in contingencies
    haskey(index_by_name, name) || throw(ArgumentError("Cannot map FOR001 contingency `$(name)`: no exact mpc.branch_name match."))
    push!(indices, index_by_name[name])
  end
  return indices
end

# -----------------------------------------------------------------------------
# MATPOWER Vm/Va comparison helpers
# -----------------------------------------------------------------------------

"""
	_mp_bus_row_index(mpc) -> Dict{Int,Int}

Map MATPOWER BUS_I -> row index in mpc.bus
"""
function _mp_bus_row_index(mpc)
  idx = Dict{Int,Int}()
  @inbounds for r in axes(mpc.bus, 1)
    idx[Int(mpc.bus[r, 1])] = r
  end
  return idx
end

"""
	compare_vm_va(net, mpc; show_diff=false, tol_vm=1e-6, tol_va=1e-4, maxlines=20)

Compare net results (node._vm_pu/_va_deg) against MATPOWER reference (mpc.bus VM/VA).
Skips isolated buses (BUS_TYPE==4) by default.
Returns (ok::Bool, stats::NamedTuple).
"""
function _normalize_pv_voltage_source(source)::Symbol
  value = Symbol(lowercase(String(source)))
  value in (:gen_vg, :bus_vm, :auto, :strict_check) && return value
  error(string("matpower_pv_voltage_source must be gen_vg, bus_vm, auto, or strict_check (got ", source, ")."))
end

function _normalize_compare_voltage_reference(mode)::Symbol
  value = Symbol(lowercase(String(mode)))
  value in (:bus_vm, :gen_vg, :imported_setpoint, :hybrid) && return value
  error(string("compare_voltage_reference must be bus_vm, gen_vg, imported_setpoint, or hybrid (got ", mode, ")."))
end

function _online_gen_vg_by_bus(mpc)
  by_bus = Dict{Int,Vector{Float64}}()
  size(mpc.gen, 2) >= 6 || return by_bus
  @inbounds for g in axes(mpc.gen, 1)
    if size(mpc.gen, 2) >= 8 && Float64(mpc.gen[g, 8]) <= 0.0
      continue
    end
    busI = Int(mpc.gen[g, 1])
    push!(get!(by_bus, busI, Float64[]), Float64(mpc.gen[g, 6]))
  end
  return by_bus
end

function _select_matpower_pv_vset(bus_vm::Float64, gen_vgs::Vector{Float64}; source = :gen_vg, tol::Float64 = 1e-4, busI::Int = 0, warn::Bool = false)
  src = _normalize_pv_voltage_source(source)
  has_gen = !isempty(gen_vgs)
  if has_gen && maximum(abs.(gen_vgs .- gen_vgs[1])) > tol
    warn && @warn "MATPOWER PV/REF bus has inconsistent online GEN.VG values; using the first online generator value." BUS_I = busI GEN_VG = gen_vgs tol
  end
  if src == :bus_vm
    return bus_vm, :BUS_VM
  end
  if !has_gen
    warn && _trace_matpower_legacy_bus_type_warnings() && @warn "MATPOWER PV/REF bus has no online generator; falling back to BUS.VM for the voltage setpoint." BUS_I = busI BUS_VM = bus_vm
    return bus_vm, :BUS_VM_FALLBACK
  end
  if (src == :auto || src == :strict_check) && abs(gen_vgs[1] - bus_vm) > tol
    @warn "MATPOWER PV/REF BUS.VM and GEN.VG differ." BUS_I = busI BUS_VM = bus_vm selected_GEN_VG = gen_vgs[1] difference = gen_vgs[1] - bus_vm source = src tol
  end
  return gen_vgs[1], :GEN_VG
end

function pv_voltage_reference_rows(mpc; net = nothing, matpower_pv_voltage_source = :gen_vg, tol::Float64 = 1e-4, warn::Bool = false)
  by_bus = _online_gen_vg_by_bus(mpc)
  rows = NamedTuple[]
  fallback_rows = NamedTuple[]
  @inbounds for r in axes(mpc.bus, 1)
    btype = Int(mpc.bus[r, 2])
    (btype == 2 || btype == 3) || continue
    busI = Int(mpc.bus[r, 1])
    bus_vm = Float64(mpc.bus[r, 8])
    bus_va = Float64(mpc.bus[r, 9])
    gen_vgs = get(by_bus, busI, Float64[])
    vset, kind = _select_matpower_pv_vset(bus_vm, gen_vgs; source = matpower_pv_voltage_source, tol = tol, busI = busI, warn = warn)
    vm_calc = NaN
    if net !== nothing
      for k in eachindex(net.nodeVec)
        busI_k = haskey(net.busOrigIdxDict, k) ? net.busOrigIdxDict[k] : k
        if busI_k == busI
          node = net.nodeVec[k]
          vm_calc = node._vm_pu === nothing ? NaN : Float64(node._vm_pu)
          break
        end
      end
    end
    row_out = (row = r, busI = busI, bus_type = btype, bus_vm = bus_vm, bus_va = bus_va, gen_vgs = copy(gen_vgs), imported_vset = vset, imported_kind = kind, dvg_bus = isempty(gen_vgs) ? NaN : gen_vgs[1] - bus_vm, vm_calc = vm_calc, dvm_bus = vm_calc - bus_vm, dvm_gen_vg = isempty(gen_vgs) ? NaN : vm_calc - gen_vgs[1], dvm_vset = vm_calc - vset)
    push!(rows, row_out)
    kind == :BUS_VM_FALLBACK && push!(fallback_rows, row_out)
  end
  if warn && !_trace_matpower_legacy_bus_type_warnings() && !isempty(fallback_rows)
    @warn string("MATPOWER PV/REF buses without online generators: ", length(fallback_rows), "; using BUS.VM fallback. First examples: ", _format_bus_vm_fallback_examples(fallback_rows))
  end
  return rows
end

function _comparison_vm_reference(mpc, r::Int, btype::Int, mode::Symbol, rows_by_bus, net, k::Int, node)
  busI = Int(mpc.bus[r, 1])
  bus_vm = Float64(mpc.bus[r, 8])
  final_type = getNodeType(node)
  final_pq_after_qlimit = btype == 2 && final_type == PQ && haskey(net.qLimitEvents, k)
  if final_pq_after_qlimit
    # A PV bus switched to PQ no longer regulates the imported GEN.VG/Vset;
    # classify it separately so compare diagnostics do not read it as an
    # active PV setpoint residual.
    return bus_vm, :final_pq_after_qlimit
  end
  if btype == 1
    return bus_vm, :pq_bus_vm
  end
  # Hybrid mode reaches this branch through imported-setpoint selection for
  # active PV/REF buses, while PQ and final PQ-after-Q-limit buses keep BUS.VM
  # references above.
  if mode == :bus_vm
    return bus_vm, btype == 3 ? :ref_slack_bus_vm : :active_pv_bus_vm
  end
  row = get(rows_by_bus, busI, nothing)
  row === nothing && return bus_vm, btype == 3 ? :ref_slack_bus_vm : :active_pv_bus_vm
  if mode == :gen_vg
    if isempty(row.gen_vgs)
      return bus_vm, btype == 3 ? :ref_slack_bus_vm_fallback : :active_pv_bus_vm_fallback
    end
    return row.gen_vgs[1], btype == 3 ? :ref_slack_gen_vg : :active_pv_gen_vg
  end
  return row.imported_vset, btype == 3 ? :ref_slack_imported_setpoint : :active_pv_imported_setpoint
end

function _compare_deviation_summary_by_kind(diffs)
  summary = Dict{Symbol,NamedTuple{(:count, :max_dvm, :max_dva),Tuple{Int,Float64,Float64}}}()
  for d in diffs
    current = get(summary, d.vm_ref_kind, (count = 0, max_dvm = 0.0, max_dva = 0.0))
    summary[d.vm_ref_kind] = (
      count = current.count + 1,
      max_dvm = max(current.max_dvm, abs(d.dvm)),
      max_dva = max(current.max_dva, abs(d.dva)),
    )
  end
  return summary
end

function _compare_status_for_diffs(diffs, compare_mode::Symbol, tol_vm::Float64, tol_va::Float64)
  vm_violation_kinds = Set{Symbol}()
  va_violation = false
  for d in diffs
    if !isnan(d.dvm) && abs(d.dvm) > tol_vm
      push!(vm_violation_kinds, d.vm_ref_kind)
    end
    if !isnan(d.dva) && abs(d.dva) > tol_va
      va_violation = true
    end
  end
  if va_violation
    return :fail, vm_violation_kinds, va_violation
  end
  if isempty(vm_violation_kinds)
    return :ok, vm_violation_kinds, va_violation
  end
  if compare_mode == :hybrid && all(kind -> kind == :final_pq_after_qlimit, vm_violation_kinds)
    return :warn, vm_violation_kinds, va_violation
  end
  return :fail, vm_violation_kinds, va_violation
end

function compare_vm_va(net, mpc; show_diff::Bool = false, tol_vm::Float64 = 1e-6, tol_va::Float64 = 1e-4, maxlines::Int = 20, compare_voltage_reference = :bus_vm, matpower_pv_voltage_source = :gen_vg, matpower_pv_voltage_mismatch_tol_pu::Float64 = 1e-4)
  busrow = _mp_bus_row_index(mpc)
  compare_mode = _normalize_compare_voltage_reference(compare_voltage_reference)
  pv_rows = pv_voltage_reference_rows(mpc; matpower_pv_voltage_source = matpower_pv_voltage_source, tol = matpower_pv_voltage_mismatch_tol_pu, warn = false)
  rows_by_bus = Dict(row.busI => row for row in pv_rows)

  # --- angle alignment on slack to remove global offset ---
  slack_row = findfirst(r -> Int(mpc.bus[r, 2]) == 3, axes(mpc.bus, 1))
  slack_busI = slack_row === nothing ? nothing : Int(mpc.bus[slack_row, 1])

  delta_va = 0.0
  have_delta = false
  if slack_busI !== nothing
    net_slack_k = nothing
    @inbounds for k in eachindex(net.nodeVec)
      busI_k = haskey(net.busOrigIdxDict, k) ? net.busOrigIdxDict[k] : k
      if busI_k == slack_busI
        net_slack_k = k
        break
      end
    end
    if net_slack_k !== nothing
      va_ref_slack  = Float64(mpc.bus[slack_row, 9])
      node_slack    = net.nodeVec[net_slack_k]
      va_calc_slack = (node_slack._va_deg === nothing) ? NaN : Float64(node_slack._va_deg)
      if isfinite(va_ref_slack) && isfinite(va_calc_slack)
        delta_va = _angle_delta_deg(va_calc_slack, va_ref_slack)
        have_delta = true
      end
    end
  end

  # Collect diffs
  diffs = NamedTuple[]

  @inbounds for k in eachindex(net.nodeVec)
    node = net.nodeVec[k]

    # Map to MATPOWER BUS_I if available; else assume k
    busI = haskey(net.busOrigIdxDict, k) ? net.busOrigIdxDict[k] : k
    haskey(busrow, busI) || continue
    r = busrow[busI]

    btype = Int(mpc.bus[r, 2])
    btype == 4 && continue  # skip isolated

    vm_ref, vm_ref_kind = _comparison_vm_reference(mpc, r, btype, compare_mode, rows_by_bus, net, k, node)
    va_ref = Float64(mpc.bus[r, 9])

    vm_calc = (node._vm_pu === nothing) ? NaN : Float64(node._vm_pu)
    va_calc = (node._va_deg === nothing) ? NaN : Float64(node._va_deg)

    va_calc_aligned = have_delta ? (va_calc - delta_va) : va_calc

    dvm = vm_calc - vm_ref
    dva = _angle_delta_deg(va_calc_aligned, va_ref)

    push!(diffs, (busIdx = k, busI = busI, vm_ref = vm_ref, vm_ref_kind = vm_ref_kind, vm_calc = vm_calc, dvm = dvm, va_ref = va_ref, va_calc = va_calc_aligned, dva = dva, type_ref = btype))
  end

  isempty(diffs) && return (false, (msg = "No comparable buses found.",))

  abs_dvm = [abs(d.dvm) for d in diffs]
  abs_dva = [abs(d.dva) for d in diffs]

  max_dvm = maximum(abs_dvm)
  max_dva = maximum(abs_dva)
  vm_ref_kind_counts = Dict{Symbol,Int}()
  for d in diffs
    vm_ref_kind_counts[d.vm_ref_kind] = get(vm_ref_kind_counts, d.vm_ref_kind, 0) + 1
  end
  vm_ref_kind_summary = _compare_deviation_summary_by_kind(diffs)

  compare_status, vm_violation_kinds, va_violation = _compare_status_for_diffs(diffs, compare_mode, tol_vm, tol_va)
  ok = compare_status != :fail

  println("\n==================== MATPOWER Vm/Va compare ====================")
  println("Compared buses   : ", length(diffs))
  println("Vm reference mode: ", compare_mode)
  println("tol_vm / tol_va  : ", tol_vm, " pu / ", tol_va, " deg")
  println("angle alignment  : ", have_delta ? "slack (raw slack Δva=$(delta_va) deg; max |dVa| below is slack-aligned)" : "none")
  println("Vm ref kinds     : ", join([string(k, "=", v) for (k, v) in sort(collect(vm_ref_kind_counts); by = x -> String(x[1]))], ", "))
  println("max |dVm|        : ", max_dvm, " pu")
  println("max |dVa|        : ", max_dva, " deg")
  if compare_mode == :hybrid
    println("max |dVm| by Vm reference kind:")
    for kind in (:active_pv_imported_setpoint, :final_pq_after_qlimit, :pq_bus_vm, :ref_slack_imported_setpoint)
      summary = get(vm_ref_kind_summary, kind, (count = 0, max_dvm = 0.0, max_dva = 0.0))
      @printf("  %-30s %6d buses  max |dVm| = %.8g pu  max |dVa| = %.8g deg\n", String(kind), summary.count, summary.max_dvm, summary.max_dva)
    end
  end
  if compare_status == :warn && vm_violation_kinds == Set([:final_pq_after_qlimit]) && !va_violation
    println("diagnostic       : Voltage deviations on final_pq_after_qlimit buses are expected: these buses no longer enforce the imported PV voltage setpoint after Q-limit switching.")
  end
  println("status           : ", compare_status == :ok ? "OK" : compare_status == :warn ? "WARN" : "FAIL")
  println("===============================================================\n")

  if show_diff
    ord = sortperm(eachindex(diffs); by = i -> max(abs(diffs[i].dvm), abs(diffs[i].dva)), rev = true)

    println("Top diffs (up to $maxlines lines):")
    println(" busIdx  BUS_I  type  Vm_ref_kind             Vm_ref   Vm_calc    dVm      Va_ref   Va_calc    dVa")
    nshow = min(maxlines, length(ord))
    @inbounds for ii = 1:nshow
      d = diffs[ord[ii]]
      @printf(" %6d  %5d   %2d  %-23s %7.4f  %7.4f  %+8.5f   %7.3f  %7.3f  %+8.5f\n", d.busIdx, d.busI, d.type_ref, String(d.vm_ref_kind), d.vm_ref, d.vm_calc, d.dvm, d.va_ref, d.va_calc, d.dva)
    end
    println()
  end

  return ok, (max_dvm = max_dvm, max_dva = max_dva, n = length(diffs), angle_alignment = have_delta ? :slack : :none, slack_delta_va = have_delta ? delta_va : NaN, vm_ref_kind_counts = vm_ref_kind_counts, vm_ref_kind_summary = vm_ref_kind_summary, compare_status = compare_status, vm_violation_kinds = vm_violation_kinds, va_violation = va_violation)
end

"""
	build_ybus_matpower(bus, branch, baseMVA) -> SparseMatrixCSC{ComplexF64,Int}

MATPOWER-style Ybus stamping (π-model + tap/shift + bus shunts):
- series r/x
- line charging b split as b/2 on each end
- off-nominal tap ratio and phase shift on from-side
- bus shunts GS/BS added on diagonal: (GS + j*BS)/baseMVA
Optional `matpower_shift_sign` and `matpower_shift_unit` convert branch `SHIFT` before stamping. `matpower_ratio` controls whether branch `TAP` is used as stored (`"normal"`, default) or inverted first (`"reciprocal"`). Defaults preserve MATPOWER degrees/from-side semantics.
"""
function build_ybus_matpower(bus::AbstractMatrix{<:Real}, branch::AbstractMatrix{<:Real}, baseMVA::Float64; matpower_shift_sign::Real = 1.0, matpower_shift_unit = :deg, matpower_ratio = :normal)
  shift_unit = _normalize_matpower_shift_unit(matpower_shift_unit)
  shift_sign = Float64(matpower_shift_sign)
  shift_sign in (-1.0, 1.0) || error(string("matpower_shift_sign must be 1 or -1 (got ", matpower_shift_sign, ")."))
  ratio_mode = _normalize_matpower_ratio_mode(matpower_ratio)

  nbus = size(bus, 1)
  rows = Int[]
  cols = Int[]
  vals = ComplexF64[]

  # MATPOWER BUS_I may be non-contiguous (e.g. 1, 2, 9001).
  # Build a mapping BUS_I -> row index so all stamping uses matrix rows.
  busrow = Dict{Int,Int}()
  for i in axes(bus, 1)
    busrow[Int(bus[i, 1])] = i
  end
  # bus columns (MATPOWER):
  # BUS_I=1, BUS_TYPE=2, PD=3, QD=4, GS=5, BS=6, ...
  # add shunts: (GS + j*BS)/baseMVA
  for i in axes(bus, 1)
    Gs = bus[i, 5]
    Bs = bus[i, 6]
    if Gs != 0.0 || Bs != 0.0
      push!(rows, i)
      push!(cols, i)
      push!(vals, (Gs + 1im * Bs) / baseMVA)
    end
  end

  # branch columns (MATPOWER):
  # F_BUS=1, T_BUS=2, BR_R=3, BR_X=4, BR_B=5, RATEA=6, RATEB=7, RATEC=8,
  # TAP=9, SHIFT=10, BR_STATUS=11, ...
  nbranch = size(branch, 1)
  for e in axes(branch, 1)
    status = (size(branch, 2) >= 11) ? branch[e, 11] : 1.0
    status == 0 && continue

    f_busI = Int(branch[e, 1])
    t_busI = Int(branch[e, 2])
    haskey(busrow, f_busI) || continue
    haskey(busrow, t_busI) || continue
    f = busrow[f_busI]
    t = busrow[t_busI]
    r = branch[e, 3]
    x = branch[e, 4]
    b = branch[e, 5]

    z = r + 1im * x
    y = inv(z)

    # line charging b -> j*b/2 at both ends
    ysh = 1im * b / 2

    tap_raw = (size(branch, 2) >= 9) ? Float64(branch[e, 9]) : 1.0
    shift_raw = (size(branch, 2) >= 10) ? Float64(branch[e, 10]) : 0.0
    tap = _matpower_import_ratio(tap_raw; mode = ratio_mode)

    shift = _matpower_shift_radians(shift_raw; sign = shift_sign, unit = shift_unit)
    a = tap * cis(shift)  # complex tap on from side

    # stamping with off-nominal tap
    append!(rows, (f, t, f, t))
    append!(cols, (f, t, t, f))
    append!(vals, ((y + ysh) / (a * conj(a)), y + ysh, -y / conj(a), -y / a))
  end

  return sparse(rows, cols, vals, nbus, nbus)
end

"""
    vmva_power_mismatch_stats(mpc::MatpowerCase) -> NamedTuple

Checks whether `mpc.bus[:, 8:9]` (VM/VA) are internally consistent with MATPOWER
power balance equations for this case data.

Important PF semantics:
- Active-power equation is enforced for PQ/PV buses (not slack).
- Reactive-power equation is enforced for PQ buses only.

Returns maxima of residuals in p.u. and MW/MVar for those enforced equation sets,
plus equation counts.
"""
function vmva_power_mismatch_stats(mpc::MatpowerCase; matpower_shift_sign::Real = 1.0, matpower_shift_unit = :deg, matpower_ratio = :normal)
  size(mpc.bus, 2) >= 9 || return (ok = false, msg = "mpc.bus has no VM/VA columns")

  busrow = bus_row_index(mpc)
  nbus = size(mpc.bus, 1)

  # Build Sspec from bus loads + in-service generator setpoints.
  Pinj = zeros(Float64, nbus)
  Qinj = zeros(Float64, nbus)

  @inbounds for r = 1:nbus
    Pinj[r] -= mpc.bus[r, 3] / mpc.baseMVA
    Qinj[r] -= mpc.bus[r, 4] / mpc.baseMVA
  end

  ngen = size(mpc.gen, 1)
  @inbounds for g = 1:ngen
    # GEN_STATUS column 8 in MATPOWER
    if size(mpc.gen, 2) >= 8 && mpc.gen[g, 8] <= 0.0
      continue
    end
    busI = Int(mpc.gen[g, 1])
    haskey(busrow, busI) || continue
    r = busrow[busI]
    Pinj[r] += mpc.gen[g, 2] / mpc.baseMVA
    Qinj[r] += mpc.gen[g, 3] / mpc.baseMVA
  end

  Sspec = ComplexF64.(Pinj, Qinj)
  Y = build_ybus_matpower(mpc.bus, mpc.branch, mpc.baseMVA; matpower_shift_sign = matpower_shift_sign, matpower_shift_unit = matpower_shift_unit, matpower_ratio = matpower_ratio)

  Vm = mpc.bus[:, 8]
  Va = mpc.bus[:, 9] .* (pi / 180)
  V = Vm .* cis.(Va)
  Scalc = V .* conj.(Y * V)
  mis = Scalc .- Sspec

  p_rows = Int[]  # PQ + PV
  q_rows = Int[]  # PQ only
  @inbounds for r = 1:nbus
    btype = Int(mpc.bus[r, 2])
    if btype == 1
      push!(p_rows, r)
      push!(q_rows, r)
    elseif btype == 2
      push!(p_rows, r)
    elseif btype == 3 || btype == 4
      # slack / isolated: no enforced equation here for this check
    end
  end

  isempty(p_rows) && return (ok = false, msg = "No enforceable P equations (PQ/PV) to check")
  isempty(q_rows) && return (ok = false, msg = "No enforceable Q equations (PQ) to check")

  p_abs = abs.(real.(mis[p_rows]))
  q_abs = abs.(imag.(mis[q_rows]))

  max_p_pu = maximum(p_abs)
  max_q_pu = maximum(q_abs)
  return (ok = true, n_p = length(p_rows), n_q = length(q_rows), max_p_mis_pu = max_p_pu, max_q_mis_pu = max_q_pu, max_p_mis_MW = max_p_pu * mpc.baseMVA, max_q_mis_MVar = max_q_pu * mpc.baseMVA)
end

# -----------------------------------------------------------------------------
# Voltage helpers (MATPOWER semantics)
# -----------------------------------------------------------------------------

"""
    has_vm_va(mpc::MatpowerCase) -> Bool

True if mpc.bus has VM/VA columns (8/9) and at least one finite entry.
"""
function has_vm_va(mpc::MatpowerCase)::Bool
  size(mpc.bus, 2) >= 9 || return false
  vm = mpc.bus[:, 8]
  va = mpc.bus[:, 9]
  return any(isfinite, vm) && any(isfinite, va)
end

"""
    bus_row_index(mpc::MatpowerCase) -> Dict{Int,Int}

Map MATPOWER BUS_I -> row index in mpc.bus.
"""
function bus_row_index(mpc::MatpowerCase)
  idx = Dict{Int,Int}()
  @inbounds for r in axes(mpc.bus, 1)
    idx[Int(mpc.bus[r, 1])] = r
  end
  return idx
end

# -----------------------------------------------------------------------------
# MATPOWER bus voltage import policy
# -----------------------------------------------------------------------------

"""
    apply_matpower_bus_voltage!(net, mpc; flatstart, verbose=0)

Policy:
- flatstart=true  -> do NOT write bus VM/VA into net (true flat start)
- flatstart=false -> write bus VM/VA as *initial guess* (only if node has no meaningful voltage yet)
Never warn; debug-only on conflicts.
"""
function apply_matpower_bus_voltage!(net, mpc::MatpowerIO.MatpowerCase; flatstart::Bool, verbose::Int = 0)
  flatstart && return nothing
  MatpowerIO.has_vm_va(mpc) || return nothing

  busrow = MatpowerIO.bus_row_index(mpc)

  @inbounds for k in eachindex(net.nodeVec)
    node = net.nodeVec[k]

    # Map to MATPOWER BUS_I if available (preferred), else assume same index
    busI = haskey(net.busOrigIdxDict, k) ? net.busOrigIdxDict[k] : k
    haskey(busrow, busI) || continue
    r = busrow[busI]

    btype = Int(mpc.bus[r, 2])
    btype == 4 && continue  # MATPOWER isolated

    vm = Float64(mpc.bus[r, 8])
    va = Float64(mpc.bus[r, 9])

    # Only set if missing/unset
    old_vm = node._vm_pu
    old_va = node._va_deg

    if old_vm === nothing || old_vm <= 0.0
      Sparlectra.setVmVa!(node = node, vm_pu = vm, va_deg = va)
    else
      # debug-only (no warnings)
      if verbose > 1 && (abs(Float64(old_vm) - vm) > 1e-6 || (old_va !== nothing && abs(Float64(old_va) - va) > 1e-6))
        @debug "MATPOWER bus VM/VA ignored at busIdx=$k (BUS_I=$busI): already have vm=$(old_vm),va=$(old_va); mpc has vm=$vm,va=$va"
      end
    end
  end

  return nothing
end

function apply_mp_isolated_buses!(net, mpc; verbose::Int = 0)
  size(mpc.bus, 2) >= 2 || return nothing
  busrow = bus_row_index(mpc)

  for k in eachindex(net.nodeVec)
    busI = haskey(net.busOrigIdxDict, k) ? net.busOrigIdxDict[k] : k
    haskey(busrow, busI) || continue
    r = busrow[busI]
    btype = Int(mpc.bus[r, 2])
    if btype == 4
      # mark isolated: keep consistent with your markIsolatedBuses! semantics
      setNodeType!(net.nodeVec[k], "Isolated")
      setVmVa!(node = net.nodeVec[k], vm_pu = 0.0, va_deg = 0.0)
      if !(k in net.isoNodes)
        push!(net.isoNodes, k)
      end
      verbose > 1 && @debug "MATPOWER marks BUS_I=$busI as isolated -> busIdx=$k"
    end
  end
  return nothing
end

function apply_mp_bus_vmva_init!(net, mpc; flatstart::Bool, verbose::Int = 0)
  flatstart && return nothing
  size(mpc.bus, 2) >= 9 || return nothing

  busrow = bus_row_index(mpc)
  for k in eachindex(net.nodeVec)
    node = net.nodeVec[k]

    # skip isolated (already handled)
    (k in net.isoNodes) && continue

    busI = haskey(net.busOrigIdxDict, k) ? net.busOrigIdxDict[k] : k
    haskey(busrow, busI) || continue
    r = busrow[busI]

    vm = Float64(mpc.bus[r, 8])
    va = Float64(mpc.bus[r, 9])

    # only write if missing/unset
    if node._vm_pu === nothing || node._vm_pu <= 0.0
      setVmVa!(node = node, vm_pu = vm, va_deg = va)
    elseif verbose > 1 && (abs(Float64(node._vm_pu) - vm) > 1e-6)
      @debug "Bus init Vm differs at busIdx=$k: keep $(node._vm_pu), ignore mpc $vm"
    end
  end
  return nothing
end

end # module MatpowerIO
