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

# Author: Udo Schmitz (https://github.com/Welthulk)
# Date: 01.10.2023
# file: lib/SparlectraAdapters/src/matpower/createnet_powermat.jl
# purpose: build a Net from MATPOWER case data: createNetFromMatPowerCase and
#          createNetFromMatPowerFile plus import helpers for ratio/shift
#          conventions, bus names, dclines, and Sparlectra branch metadata
# helper
#! format: off


"""
    _createDict() -> Dict

The MATPOWER column-index tables (bus, gen, branch) the parser uses.
"""
function _createDict()

  busKeys = ["bus", "type", "Pd", "Qd", "Gs", "Bs", "area", "Vm", "Va", "baseKV", "zone", "Vmax", "Vmin"]
  busDict = Dict{String,Int}()
  for (idx, key) in enumerate(busKeys)
    busDict[key] = idx
  end

  genKeys = ["bus", "Pg", "Qg", "Qmax", "Qmin", "Vg", "mBase", "status", "Pmax", "Pmin", "Pc1", "Pc2", "Qc1min", "Qc1max", "Qc2min", "Qc2max", "ramp_agc", "ramp_10", "ramp_30", "ramp_q", "apf"]
  genDict = Dict{String,Int}()
  for (idx, key) in enumerate(genKeys)    
    genDict[key] = idx
  end

  branchKey = ["fbus", "tbus", "r", "x", "b", "rateA", "rateB", "rateC", "ratio", "angle", "status", "angmin", "angmax"]
  branchDict = Dict{String,Int}()
  for (idx, key) in enumerate(branchKey)    
    branchDict[key] = idx
  end

  return busDict, genDict, branchDict
end

function _normalize_matpower_shift_unit(unit)::Symbol
  value = Symbol(lowercase(String(unit)))
  value in (:deg, :degree, :degrees) && return :deg
  value in (:rad, :radian, :radians) && return :rad
  error(string("matpower_shift_unit must be \"deg\" or \"rad\" (got ", unit, ")."))
end

function _matpower_shift_degrees(raw_shift::Float64; sign::Float64 = 1.0, unit::Symbol = :deg)::Float64
  shift_deg = unit == :rad ? rad2deg(raw_shift) : raw_shift
  return sign * shift_deg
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

# Line or transformer for a MATPOWER branch row without an explicit kind
# (0.60.0, shared by the direct import and the SCF converter). MATPOWER writes
# TAP = 0 for a line, but not every file does: case6495rte carries TAP = 1 on
# every branch, and as transformers its lines became tap changers for the
# state estimation. So TAP = 0 or exactly 1, no phase shift and the same
# nominal voltage at both ends is a line; any other TAP, a shift or two
# voltage levels is a transformer. TAP = 1 between two levels stays a
# transformer with ratio 1. Exact comparisons on purpose: a TAP of 0.9999 is
# a transformer. An explicit kind (mpc.branch_kind with apply_branch_kind)
# and Sparlectra transformer-loss metadata override this rule; on a TAP 1
# branch also a mpc.sparlectra.tap_changers row or an auxiliary (star point)
# bus at one end (see the callers).
_matpower_heuristic_is_line(tap_raw::Float64, shift_deg::Float64, vn_from::Float64, vn_to::Float64)::Bool =
  (tap_raw == 0.0 || tap_raw == 1.0) && shift_deg == 0.0 && vn_from == vn_to


#! format: on

# mpc.gencost (#471), shared by the direct import and the SCF converter: row
# g belongs to gen row g, rows ngen+1:2ngen (when present) are the
# reactive-power costs of the same units. `nothing` when the case has no cost
# block. A block that cannot be assigned (another row count) or holds a row
# that is not a valid model 1 or 2 row is dropped with a warning naming the
# reason: the costs feed no calculation, so they must not make a case that
# imported before unimportable, and they must not vanish silently either.
function _matpower_gencost_matrix(mpc, ngen::Int, name::AbstractString)::Union{Nothing,Matrix{Float64}}
  raw = hasproperty(mpc, :gencost) ? getproperty(mpc, :gencost) : nothing
  raw === nothing && return nothing
  m = convert(Matrix{Float64}, raw)
  if !(size(m, 1) in (ngen, 2 * ngen))
    @warn "MATPOWER case $(name): mpc.gencost has $(size(m, 1)) rows for $(ngen) generators (expected $(ngen) or $(2 * ngen)); the generator costs are not imported."
    return nothing
  end
  for r in axes(m, 1)
    problem = gencost_row_problem(m[r, :])
    if problem !== nothing
      @warn "MATPOWER case $(name): mpc.gencost row $(r): $(problem); the generator costs are not imported."
      return nothing
    end
  end
  return m
end

# the GenCost of gen row `gen_row` (validated by the GenCost constructor)
function _matpower_gencost_of_row(m::Matrix{Float64}, ngen::Int, gen_row::Int)::GenCost
  q = size(m, 1) == 2 * ngen ? m[ngen + gen_row, :] : nothing
  return GenCost(m[gen_row, :], q)
end

function _apply_matpower_reference_override!(net::Net, slack_orig_idx::Int, bus_idx_by_orig::Dict{Int,Int}; reference_vm_pu::Union{Nothing,Float64} = nothing, reference_va_deg::Union{Nothing,Float64} = nothing)
  slack_orig_idx != 0 || return nothing
  node_idx = get(bus_idx_by_orig, slack_orig_idx, 0)
  node_idx != 0 || return nothing

  node = net.nodeVec[node_idx]
  vm = isnothing(reference_vm_pu) ? (node._vm_pu === nothing ? 1.0 : Float64(node._vm_pu)) : reference_vm_pu
  va = isnothing(reference_va_deg) ? (node._va_deg === nothing ? 0.0 : Float64(node._va_deg)) : reference_va_deg
  setVmVa!(node = node, vm_pu = vm, va_deg = va)
  return nothing
end

function _matpower_metadata_vector(mpc, field::Symbol)
  return hasproperty(mpc, field) ? getproperty(mpc, field) : nothing
end

# Cases whose bus_name fallback was already reported in this process. The Web
# UI imports the same case for the start page and again for every run, so the
# warning would repeat on each import. The importer only sees the parsed mpc,
# not the file path, so the key is the case content: name, bus and branch
# matrices. Imports run on Web UI worker tasks, hence the lock.
const _MATPOWER_BUS_NAME_FALLBACK_WARNED = Set{UInt}()
const _MATPOWER_BUS_NAME_FALLBACK_LOCK = ReentrantLock()

# true on the first report of this case in the process, false afterwards.
# Nothing is recorded while a package image or sysimage is written: the set
# would be stored in the image and the first import of a session would then
# stay silent.
function _matpower_first_bus_name_fallback!(name::AbstractString, busData::Matrix{Float64}, brData::Matrix{Float64})::Bool
  ccall(:jl_generating_output, Cint, ()) == 1 && return true
  key = hash((name, busData, brData))
  return lock(_MATPOWER_BUS_NAME_FALLBACK_LOCK) do
    key in _MATPOWER_BUS_NAME_FALLBACK_WARNED && return false
    push!(_MATPOWER_BUS_NAME_FALLBACK_WARNED, key)
    return true
  end
end

function _matpower_bus_names(mpc, busData, BUS_I::Int; apply_bus_names::Bool, name::AbstractString, brData::Matrix{Float64})
  names = Dict{Int,String}()
  for row in eachrow(busData)
    names[Int(row[BUS_I])] = string(Int(row[BUS_I]))
  end
  apply_bus_names || return names
  bus_name = _matpower_metadata_vector(mpc, :bus_name)
  if bus_name === nothing || length(bus_name) != size(busData, 1)
    expected = size(busData, 1)
    actual = bus_name === nothing ? 0 : length(bus_name)
    if _matpower_first_bus_name_fallback!(name, busData, brData)
      @warn "MATPOWER bus_name metadata missing or length-mismatched; falling back to numeric BUS_I names." expected actual
    else
      @debug "MATPOWER bus_name metadata missing or length-mismatched; falling back to numeric BUS_I names (already reported for this case)." expected actual
    end
    return names
  end
  count = Dict{String,Int}()
  for (row_index, bname) in enumerate(bus_name)
    !isempty(bname) || throw(ArgumentError("MATPOWER bus_name at row $(row_index) is empty."))
    count[bname] = get(count, bname, 0) + 1
  end
  # Synthetic cases (ACTIVSg, SyntheticUSA) repeat substation names. A name
  # that occurs more than once gets the bus number appended on every bus that
  # carries it, so each bus keeps a readable, unique name.
  seen = Set{String}()
  ndup = 0
  for (row_index, row) in enumerate(eachrow(busData))
    bname = String(bus_name[row_index])
    if count[bname] > 1
      bname = string(bname, " #", Int(row[BUS_I]))
      ndup += 1
    end
    bname in seen && throw(ArgumentError("MATPOWER bus_name `$(bname)` is not unique after appending bus numbers to repeated names."))
    push!(seen, bname)
    names[Int(row[BUS_I])] = bname
  end
  if ndup > 0 && _matpower_first_bus_name_fallback!(name, busData, brData)
    @warn "MATPOWER bus_name repeats names; the bus number is appended to each repeated name." buses = ndup
  end
  return names
end

function _normalize_matpower_branch_kind(kind)::Symbol
  k = uppercase(strip(String(kind)))
  k in ("L", "LINE", "ACL") && return :line
  k in ("T", "TRAFO", "TRANSFORMER", "2WT") && return :transformer
  return :unknown
end

function _matpower_branch_kind_overrides(mpc, nbranch::Int; apply_branch_kind::Bool)
  kinds = _matpower_metadata_vector(mpc, :branch_kind)
  if !apply_branch_kind
    return nothing
  elseif kinds === nothing || length(kinds) != nbranch
    @warn "MATPOWER branch_kind metadata missing or length-mismatched; using electrical branch classification heuristic." expected = nbranch actual = kinds === nothing ? 0 : length(kinds)
    return nothing
  end
  return [_normalize_matpower_branch_kind(k) for k in kinds]
end

# mpc.sparlectra.links matrix (fbus tbus status imax_kA) or nothing. hasproperty
# guards keep MatpowerCase values built by older constructors (extension
# NamedTuple without a links field) importable.
function _matpower_sparlectra_links(mpc)::Union{Nothing,Matrix{Float64}}
  hasproperty(mpc, :sparlectra) || return nothing
  sp = getproperty(mpc, :sparlectra)
  sp === nothing && return nothing
  hasproperty(sp, :links) || return nothing
  return getproperty(sp, :links)
end

# the current limit in kA of a links row, nothing without the column or with 0
_matpower_link_limit(row)::Union{Nothing,Float64} = length(row) >= 4 && row[4] > 0.0 ? Float64(row[4]) : nothing

# The reference buses of a MATPOWER case (#465). MATPOWER carries one
# reference (BUS_TYPE 3) per synchronous area, so a case whose areas are
# joined only by DC lines (case_SyntheticUSA: three interconnections, nine DC
# lines, three type-3 buses) has one per AC island. Sparlectra allows one
# reference per island (since 0.9.9): every type-3 bus becomes the Slack of
# its island; a further type-3 bus in an island that already has one stays a
# voltage-regulated PV bus, with a warning. Islands are the connected
# components over the in-service branches and the in-service
# mpc.sparlectra.links, the same connectivity the AC island detection uses
# later. Returns the set of original bus numbers that become references, in
# file order of the type-3 rows.
function _matpower_island_references(busData, brData, links, BUS_I::Int, BUS_TYPE::Int, F_BUS::Int, T_BUS::Int, BR_STATUS::Int)::Set{Int}
  refs = [Int(busData[r, BUS_I]) for r in axes(busData, 1) if Int(busData[r, BUS_TYPE]) == 3]
  length(refs) <= 1 && return Set(refs)
  # union-find over the original bus numbers
  parent = Dict{Int,Int}(Int(busData[r, BUS_I]) => Int(busData[r, BUS_I]) for r in axes(busData, 1))
  function root(x::Int)
    while parent[x] != x
      parent[x] = parent[parent[x]]
      x = parent[x]
    end
    return x
  end
  function unite(a::Int, b::Int)
    (haskey(parent, a) && haskey(parent, b)) || return nothing
    ra, rb = root(a), root(b)
    ra == rb || (parent[ra] = rb)
    return nothing
  end
  for e in axes(brData, 1)
    Int(brData[e, BR_STATUS]) == 0 && continue
    unite(Int(brData[e, F_BUS]), Int(brData[e, T_BUS]))
  end
  if links !== nothing
    for row in eachrow(links)
      Int(row[3]) == 0 && continue
      unite(Int(row[1]), Int(row[2]))
    end
  end
  chosen = Set{Int}()
  first_by_island = Dict{Int,Int}()
  for bus in refs
    island = root(bus)
    if haskey(first_by_island, island)
      @warn "MATPOWER case has a second reference bus $(bus) in the AC island of reference bus $(first_by_island[island]); one island carries one reference, bus $(bus) stays a voltage-regulated PV bus."
    else
      first_by_island[island] = bus
      push!(chosen, bus)
    end
  end
  return chosen
end

# mpc.sparlectra.branch_shunts matrix (branch bus Gs_MW Bs_MVar) or nothing.
function _matpower_sparlectra_branch_shunts(mpc)::Union{Nothing,Matrix{Float64}}
  hasproperty(mpc, :sparlectra) || return nothing
  sp = getproperty(mpc, :sparlectra)
  sp === nothing && return nothing
  hasproperty(sp, :branch_shunts) || return nothing
  return getproperty(sp, :branch_shunts)
end

# mpc.sparlectra.tap_changers matrix (9 columns, see MatpowerIO) or nothing.
function _matpower_sparlectra_tap_changers(mpc)::Union{Nothing,Matrix{Float64}}
  hasproperty(mpc, :sparlectra) || return nothing
  sp = getproperty(mpc, :sparlectra)
  sp === nothing && return nothing
  hasproperty(sp, :tap_changers) || return nothing
  return getproperty(sp, :tap_changers)
end

# Branch rows that carry a mpc.sparlectra.tap_changers row: transformers by
# declaration when their TAP is not 0, whatever SHIFT and the bus voltages
# say (a row on a TAP 0 branch stays an error of the file).
_matpower_tap_changer_rows(sp_taps::Union{Nothing,AbstractMatrix})::Set{Int} =
  sp_taps === nothing ? Set{Int}() : Set{Int}(Int(r) for r in view(sp_taps, :, 1))

# BUS_I numbers of the auxiliary buses (three-winding star points, internal
# nodes) of a MATPOWER case, for both readers (direct import and SCF
# converter). A file of 0.50.0 or later lists them in
# mpc.sparlectra.aux_buses; a bus there keeps its own name. A file without
# that list marks them by a bus_name starting with "Aux_", the schematic
# name an auxiliary bus carried before 0.50.0 (Aux_<idx>_<kV>).
function _matpower_aux_bus_numbers(mpc, busData, BUS_I::Int)::Set{Int}
  out = Set{Int}()
  sp = hasproperty(mpc, :sparlectra) ? getproperty(mpc, :sparlectra) : nothing
  listed = sp === nothing || !hasproperty(sp, :aux_buses) ? nothing : getproperty(sp, :aux_buses)
  if listed !== nothing
    known = Set{Int}(Int(b) for b in view(busData, :, BUS_I))
    for b in listed
      k = Int(b)
      k in known || throw(ArgumentError("mpc.sparlectra.aux_buses references unknown bus $(k)."))
      push!(out, k)
    end
    return out
  end
  names = _matpower_metadata_vector(mpc, :bus_name)
  (names === nothing || length(names) != size(busData, 1)) && return out
  for (r, name) in enumerate(names)
    startswith(name, "Aux_") && push!(out, Int(busData[r, BUS_I]))
  end
  return out
end

# Branch matrix with TAP/SHIFT at the NEUTRAL position of every transformer
# with a mpc.sparlectra.tap_changers row (#513). Since 0.50.0 the exporter
# writes the ratio and shift in effect into TAP/SHIFT, so that a plain
# MATPOWER reader solves the same network, and the neutral position into
# columns 13 (neutral_ratio) and 14 (neutral_shift_deg); the two columns are
# the marker. A block of 9 to 12 columns comes from an older exporter, whose
# TAP/SHIFT already are the neutral position: the matrix is returned as it
# is. Both readers (direct import and SCF converter) take the result, build
# the transformer on the neutral position and apply the steps on top of it,
# as for an older file. The input is never written to (it may alias
# mpc.branch, and the caller keeps the mpc).
function _matpower_neutral_branch_data(brData::Matrix{Float64}, sp_taps::Union{Nothing,AbstractMatrix}, TAP::Int, SHIFT::Int)::Matrix{Float64}
  (sp_taps === nothing || size(sp_taps, 2) < 13) && return brData
  out = copy(brData)
  for row in eachrow(sp_taps)
    k = Int(row[1])
    1 <= k <= size(out, 1) || throw(ArgumentError("mpc.sparlectra.tap_changers references unknown branch $(k)."))
    out[k, TAP] = Float64(row[13])
    out[k, SHIFT] = Float64(row[14])
  end
  return out
end

function _matpower_sparlectra_transformer_losses(mpc)
  hasproperty(mpc, :sparlectra) || return NamedTuple[]
  ext = getproperty(mpc, :sparlectra)
  ext === nothing && return NamedTuple[]
  hasproperty(ext, :format_version) && ext.format_version != 1 && throw(ArgumentError("Unsupported Sparlectra MATPOWER extension format_version=$(ext.format_version)."))
  return hasproperty(ext, :transformer_losses) ? collect(ext.transformer_losses) : NamedTuple[]
end

"""
    _matpower_sparlectra_tap_changer_model_marker(mpc) -> Union{Nothing,String}

Read the optional `mpc.sparlectra.tap_changer_model` roundtrip marker written
by [`writeMatpowerCasefile`](@ref). When it is `"impedance_correction"`, the
exported `BR_R`/`BR_X` values already carry the tap-impedance correction, so
`createNetFromMatPowerCase` must not reapply [`calcTapCorrectedRX`](@ref) on
reimport (that would stack a second, differently-derived correction factor on
top of the already-corrected values). Absent the marker, import behavior is
unchanged so standard third-party MATPOWER cases are unaffected.
"""
function _matpower_sparlectra_tap_changer_model_marker(mpc)::Union{Nothing,String}
  hasproperty(mpc, :sparlectra) || return nothing
  ext = getproperty(mpc, :sparlectra)
  ext === nothing && return nothing
  hasproperty(ext, :tap_changer_model) || return nothing
  return ext.tap_changer_model
end

function _matpower_dcline_col(dcline::AbstractMatrix, row::Integer, col::Integer, name::AbstractString; required::Bool = false, default::Float64 = 0.0)
  if size(dcline, 2) >= col
    return Float64(dcline[row, col])
  end
  required && throw(ArgumentError("MATPOWER dcline row $(row) requires column $(col) ($(name)) for :pf_injections mode."))
  return default
end

function _matpower_dcline_terminal_voltage_control(net::Net, bus_idx::Int, bus_type::Int, vm::Union{Nothing,Float64})::Bool
  vm === nothing && return false
  bus_type == 4 && return false
  bus_type == 3 && return false
  (1 <= bus_idx <= length(net.nodeVec)) || return false
  getNodeType(net.nodeVec[bus_idx]) == Isolated && return false
  return true
end

"""
    createNetFromMatPowerCase(; mpc, log=false, flatstart=false, kwargs...) -> Net

Builds a Sparlectra `Net` from an already parsed MATPOWER case object `mpc`.
This is the construction core behind [`createNetFromMatPowerFile`](@ref): bus,
branch, generator and shunt import, PQ generator controllers, and the MATPOWER
convention switches below. `flatstart` is stored as the start mode of the
net: the solver then starts from 1 pu and the slack angle (see
`initialVrect`) instead of the case VM/VA, keeping the
reference bus voltage and the PV voltage magnitudes. `profile`
collects per-stage import timings when given. Throws on inconsistent case data.

`mpc` can be either:
- a [`MatpowerIO.MatpowerCase`](@ref) as [`MatpowerIO.read_case`](@ref) returns
- or a `NamedTuple` (or any struct) with the fields `baseMVA, bus, gen,
  branch`; `name` is optional (default `"mpc"`), and an optional `bus_name`
  vector names the buses when `apply_bus_names = true`

All matrices are expected in MATPOWER v2 column conventions.

`bus_shunt_model` controls how MATPOWER bus `Gs`/`Bs` values are represented:
`"admittance"` stamps them into Ybus (default), while
`"voltage_dependent_injection"` keeps them out of Ybus and evaluates their
|V|²-dependent contribution in the rectangular mismatch path.

`matpower_shift_sign` and `matpower_shift_unit` control how MATPOWER branch
`SHIFT` values are converted before they are stored as Sparlectra transformer
phase shifts. Defaults preserve MATPOWER convention: `SHIFT` is in degrees,
positive on the branch from side. PEGASE-style data sets may require
`matpower_shift_unit = "rad"` and/or `matpower_shift_sign = -1`.

`matpower_ratio` controls MATPOWER branch `TAP` import. The default `"normal"`
uses the `TAP` value directly (with MATPOWER `0` treated as `1`). Set
`matpower_ratio = "reciprocal"` when an input data set stores the inverse tap
ratio expected by Sparlectra.

`tap_changer_model` selects the tap-changer model applied to all transformers
(`model.tap_changer_model` in the central configuration). `:ideal`
(default) keeps the imported series impedance unchanged;
`:impedance_correction` re-refers R/X through the tapped winding via
[`calcTapCorrectedRX`](@ref), interpreting the effective off-nominal tap ratio
as the tap deviation of the tapped winding.
"""
function createNetFromMatPowerCase(; mpc, log::Bool=false, flatstart::Bool=false, cooldown::Int = DEFAULT_QLIMIT_CONFIG.cooldown_iters, q_hyst_pu::Float64 = DEFAULT_QLIMIT_CONFIG.hysteresis_pu, enable_pq_gen_controllers::Bool = true, bus_shunt_model = :admittance, matpower_shift_sign::Real = 1.0, matpower_shift_unit = :deg, matpower_ratio = :normal, tap_changer_model::Symbol = :ideal, reference_vm_pu::Union{Nothing,Float64} = nothing, reference_va_deg::Union{Nothing,Float64} = nothing, matpower_pv_voltage_source = :gen_vg, matpower_pv_voltage_mismatch_tol_pu::Float64 = 1e-4, preallocate_network::Symbol = :auto, preallocate_min_buses::Int = 1000, apply_bus_names::Bool = false, apply_branch_names::Bool = false, apply_branch_kind::Bool = false, import_for001_contingencies::Bool = true, matpower_dcline_mode::Symbol = :pf_injections, profile::Union{Nothing,AbstractDict}=nothing)::Net
  # Small logger helper
  pInfo(msg::String) = (log ? (@info msg) : nothing)

  # --- Extract fields from NamedTuple / struct uniformly ---
  # convert instead of the Matrix constructor: elides the full copy when the
  # field already is a Matrix{Float64} (the parser output). The matrices are
  # only read below, so aliasing mpc.bus/gen/branch is safe. Keep it that
  # way (the import context reads the mpc again after the build).
  name    = hasproperty(mpc, :name)    ? getproperty(mpc, :name)    : "mpc"
  baseMVA = hasproperty(mpc, :baseMVA) ? Float64(getproperty(mpc, :baseMVA)) : error("mpc.baseMVA missing")
  busData = hasproperty(mpc, :bus)     ? convert(Matrix{Float64}, getproperty(mpc, :bus)) : error("mpc.bus missing")
  genData = hasproperty(mpc, :gen)     ? convert(Matrix{Float64}, getproperty(mpc, :gen)) : error("mpc.gen missing")
  brData  = hasproperty(mpc, :branch)  ? convert(Matrix{Float64}, getproperty(mpc, :branch)) : error("mpc.branch missing")

  # --- Legacy-compatible dicts (same as your old importer) ---
  busDict, genDict, branchDict = _createDict()
  BUS_I = busDict["bus"]; BUS_TYPE = busDict["type"]; PD = busDict["Pd"]; QD = busDict["Qd"]; GS = busDict["Gs"]; BS = busDict["Bs"]
  BUS_AREA = busDict["area"]; VM = busDict["Vm"]; VA = busDict["Va"]; BASE_KV = busDict["baseKV"]; BUS_ZONE = busDict["zone"]; VMAX = busDict["Vmax"]; VMIN = busDict["Vmin"]
  GEN_BUS = genDict["bus"]; PG = genDict["Pg"]; QG = genDict["Qg"]; QMAX = genDict["Qmax"]; QMIN = genDict["Qmin"]; VG = genDict["Vg"]
  MBASE = genDict["mBase"]; GEN_STATUS = genDict["status"]; PMAX = genDict["Pmax"]; PMIN = genDict["Pmin"]; APF = genDict["apf"]
  F_BUS = branchDict["fbus"]; T_BUS = branchDict["tbus"]; BR_R = branchDict["r"]; BR_X = branchDict["x"]; BR_B = branchDict["b"]
  RATE_A = branchDict["rateA"]; TAP = branchDict["ratio"]; SHIFT = branchDict["angle"]; BR_STATUS = branchDict["status"]
  # TAP/SHIFT as written (the position in effect when the tap block carries
  # the 0.50.0 neutral columns, #513); the branches are built on the
  # neutral position and the tap block below moves them off it
  sp_taps = _matpower_sparlectra_tap_changers(mpc)
  brData_file = brData
  brData = _matpower_neutral_branch_data(brData, sp_taps, TAP, SHIFT)
  tap_changer_rows = _matpower_tap_changer_rows(sp_taps)

  mp_bus_type = Dict{Int,Int}()
  bus_row_by_i = Dict{Int,Int}()
  gen_rows_by_bus_i = Dict{Int,Vector{Int}}()
  branch_rows_by_from_to = Dict{Tuple{Int,Int},Vector{Int}}()
  nbus = size(busData, 1)
  nbranch = size(brData, 1)
  ngen = size(genData, 1)
  sizehint!(mp_bus_type, nbus)
  sizehint!(bus_row_by_i, nbus)
  @inbounds for r in axes(busData, 1)
    bus_i = Int(busData[r, BUS_I])
    mp_bus_type[bus_i] = Int(busData[r, BUS_TYPE])
    bus_row_by_i[bus_i] = r
  end
  @inbounds for g in axes(genData, 1)
    bus_i = Int(genData[g, GEN_BUS])
    push!(get!(gen_rows_by_bus_i, bus_i, Int[]), g)
  end
  @inbounds for e in axes(brData, 1)
    key = (Int(brData[e, F_BUS]), Int(brData[e, T_BUS]))
    push!(get!(branch_rows_by_from_to, key, Int[]), e)
  end

  shunt_model = normalize_bus_shunt_model(bus_shunt_model)
  shift_unit = _normalize_matpower_shift_unit(matpower_shift_unit)
  shift_sign = Float64(matpower_shift_sign)
  shift_sign in (-1.0, 1.0) || error(string("matpower_shift_sign must be 1 or -1 (got ", matpower_shift_sign, ")."))
  ratio_mode = _normalize_matpower_ratio_mode(matpower_ratio)
  pv_voltage_source = MatpowerIO._normalize_pv_voltage_source(matpower_pv_voltage_source)
  pv_voltage_rows = MatpowerIO.pv_voltage_reference_rows(mpc; matpower_pv_voltage_source = pv_voltage_source, tol = matpower_pv_voltage_mismatch_tol_pu, warn = log)
  pv_vset_by_bus = Dict(row.busI => row.imported_vset for row in pv_voltage_rows)
  matpower_dcline_mode in (:reject_active, :ignore_inactive, :pf_injections, :paired_control) || throw(ArgumentError("matpower_dcline_mode must be one of :reject_active, :ignore_inactive, :pf_injections, :paired_control."))
  matpower_dcline_mode in (:pf_injections, :paired_control) || MatpowerIO.assert_no_active_dcline(mpc)
  bus_name_by_orig = _matpower_bus_names(mpc, busData, BUS_I; apply_bus_names = apply_bus_names, name = string(name), brData = brData_file)
  aux_buses = _matpower_aux_bus_numbers(mpc, busData, BUS_I)
  bus_original_name_by_orig = Dict{Int,String}()
  raw_bus_names = _matpower_metadata_vector(mpc, :bus_name)
  if raw_bus_names !== nothing && length(raw_bus_names) == nbus
    for (row_index, row) in enumerate(eachrow(busData))
      orig_bus_name = raw_bus_names[row_index]
      isempty(orig_bus_name) || (bus_original_name_by_orig[Int(row[BUS_I])] = orig_bus_name)
    end
  end
  branch_kind_overrides = _matpower_branch_kind_overrides(mpc, nbranch; apply_branch_kind = apply_branch_kind)
  branch_names = _matpower_metadata_vector(mpc, :branch_name)
  branch_names_valid = branch_names !== nothing && length(branch_names) == nbranch
  apply_branch_names && !branch_names_valid && @warn "MATPOWER branch_name metadata missing or length-mismatched; branch metadata names will not be attached." expected = nbranch actual = branch_names === nothing ? 0 : length(branch_names)
  sparlectra_transformer_losses = _matpower_sparlectra_transformer_losses(mpc)
  transformer_loss_by_row = Dict{Int,NamedTuple}()
  for entry in sparlectra_transformer_losses
    hasproperty(entry, :branch_row) || continue
    transformer_loss_by_row[Int(entry.branch_row)] = entry
  end
  !isempty(transformer_loss_by_row) && @info "Sparlectra MATPOWER transformer-loss metadata found" transformer_loss_records = length(transformer_loss_by_row)
  sparlectra_tap_marker = _matpower_sparlectra_tap_changer_model_marker(mpc)
  skip_tap_rx_correction = sparlectra_tap_marker == "impedance_correction"
  skip_tap_rx_correction && @info "Sparlectra MATPOWER tap_changer_model marker found: BR_R/BR_X are already impedance-corrected; skipping calcTapCorrectedRX on reimport." tap_changer_model = sparlectra_tap_marker

  if log
    @info "Creating new Net: $(name) with baseMVA=$(baseMVA), flatstart=$(flatstart)"
  end
  
  myNet = Net(name = String(name), baseMVA = baseMVA, flatstart = flatstart, cooldown_iters = cooldown, q_hyst_pu = q_hyst_pu, bus_shunt_model = shunt_model)
  do_prealloc = preallocate_network === :on || (preallocate_network === :auto && nbus >= preallocate_min_buses)
  if do_prealloc
    sizehint!(myNet.nodeVec, nbus)
    sizehint!(myNet.busDict, nbus)
    sizehint!(myNet.busOrigIdxDict, nbus)
    sizehint!(myNet.branchVec, nbranch)
    sizehint!(myNet.linesAC, nbranch)
    sizehint!(myNet.trafos, nbranch)
    sizehint!(myNet.prosumpsVec, nbus + ngen)
    sizehint!(myNet.shuntVec, nbus)
    sizehint!(myNet.shuntDict, nbus)
  end
  bus_idx_by_orig = Dict{Int,Int}()
  sizehint!(bus_idx_by_orig, nbus)

  # --- Find slack bus index from BUS_TYPE==3 (MATPOWER) ---
  # slackIdx is the first type-3 bus (the primary reference the voltage
  # override below addresses); ref_buses holds every type-3 bus that becomes
  # the Slack of its own AC island (#465, see _matpower_island_references)
  slackIdx = 0
  for row in eachrow(busData)
    btype = Int(row[BUS_TYPE])
    if btype == 3
      slackIdx = Int(row[BUS_I])
      break
    end
  end
  ref_buses = _matpower_island_references(busData, brData, _matpower_sparlectra_links(mpc), BUS_I, BUS_TYPE, F_BUS, T_BUS, BR_STATUS)

  # --- Buses + Loads + Shunts (same semantics as your existing importer) ---
  mFak = 10.0

  for row in eachrow(busData)
    btype = Int(row[BUS_TYPE])
    kIdx  = Int(row[BUS_I])     # original bus number
    busName = bus_name_by_orig[kIdx]

    raw_vn = Float64(row[BASE_KV])
    vn_kv  = raw_vn <= 0.0 ? 1.0 : raw_vn

    va_deg = Float64(row[VA])
    vm_pu  = Float64(row[VM])
    vm_pu  = vm_pu <= 0.0 ? 1.0 : vm_pu

    pLoad  = Float64(row[PD])
    qLoad  = Float64(row[QD])

    pShunt = Float64(row[GS])
    qShunt = Float64(row[BS])

    zone = Int(row[BUS_ZONE])
    area = Int(row[BUS_AREA])
    vmin = Float64(row[VMIN])
    vmax = Float64(row[VMAX])


    addBus!(
      net = myNet,
      busName = busName,
      vn_kV = vn_kv,
      vm_pu = vm_pu,
      va_deg = va_deg,
      vmin_pu = vmin,
      vmax_pu = vmax,
      # an auxiliary bus keeps its role through the round trip
      # (_matpower_aux_bus_numbers). The flat start of the solver starts such
      # a star point at the ratio of its stiffest winding; read back as a
      # plain bus it started at 1.0 pu and the CGMES MiniGrid did not converge.
      isAux = kIdx in aux_buses,
      oBusIdx = kIdx,
      zone = zone,
      area = area,
    )
    # fix 04.02.2026: MATPOWER -> p.u. admittance components:
    #=
    pShunt_pu = pShunt / baseMVA
    qShunt_pu = qShunt / baseMVA
    if pShunt != 0.0 || qShunt != 0.0
      addShunt!(net=myNet, busName=busName, pShunt=pShunt_pu, qShunt=qShunt_pu)
    end
    =#
    # new 04.02.2026: directly add shunt as bus shunt
    pShunt = Float64(row[GS])
    qShunt = Float64(row[BS])

    bus_idx_by_orig[kIdx] = length(myNet.nodeVec)
    if haskey(bus_original_name_by_orig, kIdx)
      myNet.busOriginalNameDict[bus_idx_by_orig[kIdx]] = bus_original_name_by_orig[kIdx]
    end

    if pShunt != 0.0 || qShunt != 0.0
      addShuntMatpower!(net=myNet, busName=busName, Gs=pShunt, Bs=qShunt, bus_shunt_model = shunt_model)
    end
    
    if pLoad != 0.0 || qLoad != 0.0
      qMax = min(abs(mFak * qLoad), baseMVA)
      qMin = -qMax
      pMax = min(abs(mFak * pLoad), baseMVA)
      pMin = -pMax
      addProsumer!(
        net = myNet,
        busName = busName,
        type = "ENERGYCONSUMER",
        p = pLoad,
        q = qLoad,
        pMin = pMin,
        pMax = pMax,
        qMin = qMin,
        qMax = qMax,
        defer_bus_type_refresh = true,
      )
    end
  end

  # --- Branches (line vs transformer decision same as old importer) ---
  for (branch_row_index, row) in enumerate(eachrow(brData))
    fbus_orig = Int(row[F_BUS])
    tbus_orig = Int(row[T_BUS])
    from_idx = get(bus_idx_by_orig, fbus_orig, 0)
    to_idx = get(bus_idx_by_orig, tbus_orig, 0)

    from_idx != 0 || (@warn "bus $(fbus_orig) not found, branch ignored."; continue)
    to_idx != 0 || (@warn "bus $(tbus_orig) not found, branch ignored."; continue)

    r_pu = Float64(row[BR_R])
    x_pu = Float64(row[BR_X])
    b_pu = Float64(row[BR_B])
    g_pu = 0.0

    ratedS_raw = Float64(row[RATE_A])
    ratedS = ratedS_raw > 0.0 ? ratedS_raw : Inf

    tap_raw = Float64(row[TAP])
    ratio = _matpower_import_ratio(tap_raw; mode = ratio_mode)

    # MATPOWER defines SHIFT on the branch from side. Sparlectra uses the
    # same PI tap placement; changing PST orientation for ratio=1 is therefore
    # equivalent to changing the phase-shift sign. For off-nominal ratios,
    # reversing from/to also moves the ratio tap and is intentionally not done.
    angle  = _matpower_shift_degrees(Float64(row[SHIFT]); sign = shift_sign, unit = shift_unit)
    status = Int(row[BR_STATUS])

    vn_from = getNodeVn(myNet.nodeVec[from_idx])
    vn_to   = getNodeVn(myNet.nodeVec[to_idx])

    # TAP 0 or 1, no shift, one voltage level: a line (_matpower_heuristic_is_line)
    heuristic_is_line = _matpower_heuristic_is_line(tap_raw, angle, vn_from, vn_to)
    loss_meta = get(transformer_loss_by_row, branch_row_index, nothing)
    kind = branch_kind_overrides === nothing ? :unknown : branch_kind_overrides[branch_row_index]
    # loss metadata, a tap-changer nameplate row and an auxiliary bus end
    # (a three-winding star point, mpc.sparlectra.aux_buses) exist only for a
    # transformer. A Sparlectra export writes TAP = 1 for a transformer at
    # ratio 1 (the 380 kV leg of a star), which the rule above would read
    # back as a line. The tap block counts imported branches (the branchVec
    # index it is applied to). Both declare only on a TAP 1 branch (other
    # TAP values are transformers anyway); TAP 0 keeps the old rule, and the
    # block below rejects a tap row on such a line.
    declared_trafo = loss_meta !== nothing || (tap_raw != 0.0 && ((length(myNet.branchVec) + 1) in tap_changer_rows || fbus_orig in aux_buses || tbus_orig in aux_buses))
    kind = declared_trafo ? :transformer : kind
    isLine = kind === :line ? true : kind === :transformer ? false : heuristic_is_line

    tap_correction_model = nothing
    tap_correction_factor = 1.0
    if isLine
      _addPIModelACLine_by_idx!(
        net = myNet,
        from = from_idx,
        to = to_idx,
        r_pu = r_pu,
        x_pu = x_pu,
        b_pu = b_pu,
        status = status,
        ratedS = ratedS,
      )
    else
      # Central tap-changer impedance model (src/equicircuit.jl): :ideal keeps
      # R/X at the imported values; :impedance_correction re-refers the series
      # impedance through the tapped winding based on the effective tap ratio.
      # When the exporting Sparlectra run already applied this correction
      # (mpc.sparlectra.tap_changer_model marker on this case), skip reapplying
      # it here so reimport does not stack a second, differently-derived
      # correction on top of the already-corrected R/X.
      tap_rx = skip_tap_rx_correction ? (r_pu = r_pu, x_pu = x_pu, factor = 1.0) : calcTapCorrectedRX(r_pu = r_pu, x_pu = x_pu, tap_changer_model = tap_changer_model, ratio = ratio)
      tap_correction_model = skip_tap_rx_correction ? :impedance_correction : tap_changer_model
      tap_correction_factor = tap_rx.factor
      _addPIModelTrafo_by_idx!(
        net = myNet,
        from = from_idx,
        to = to_idx,
        r_pu = tap_rx.r_pu,
        x_pu = tap_rx.x_pu,
        b_pu = b_pu,
        g_pu = g_pu,
        status = status,
        ratedS = ratedS,
        ratio = ratio,
        shift_deg = angle,
      )
    end
    imported_branch_index = length(myNet.branchVec)
    if loss_meta !== nothing
      g_pu = hasproperty(loss_meta, :g_pu) ? Float64(loss_meta.g_pu) : 0.0
      b_loss_pu = hasproperty(loss_meta, :b_pu) ? Float64(loss_meta.b_pu) : 0.0
      # the loss metadata is a symmetric total (MATPOWER model), written
      # through the one shunt setter so both terminal arms follow
      loss_branch = myNet.branchVec[imported_branch_index]
      set_branch_shunt_total!(loss_branch; g_pu = g_pu, b_pu = loss_branch.b_pu)
      if !isempty(myNet.trafos)
        myNet.trafos[end].side1.g = g_pu
      end
      if b_loss_pu != 0.0 && loss_branch.b_pu == 0.0
        set_branch_shunt_total!(loss_branch; g_pu = loss_branch.g_pu, b_pu = b_loss_pu)
      end
      @info "Restored Sparlectra transformer-loss metadata into native branch PI conductance." branch_row = branch_row_index g_pu = g_pu
    end
    if branch_names_valid || branch_kind_overrides !== nothing || loss_meta !== nothing || !isLine
      myNet.matpower_branch_metadata[imported_branch_index] = (
        orig_name = branch_names_valid ? branch_names[branch_row_index] : nothing,
        orig_kind = kind,
        orig_index = branch_row_index,
        transformer_loss = loss_meta,
        tap_changer_model = tap_correction_model,
        tap_impedance_correction_factor = tap_correction_factor,
      )
    end
  end

  # --- Generators ---
  # generator costs (#471): kept on the generator for the MATPOWER and SCF
  # export, never read by a calculation
  gencost_mat = _matpower_gencost_matrix(mpc, size(genData, 1), name)
  pq_gen_controller_count = 0
  for (gen_row, row) in enumerate(eachrow(genData))
    status = Int(row[GEN_STATUS])
    status < 1 && continue

    bus = bus_name_by_orig[Int(row[GEN_BUS])]

    pGen = Float64(row[PG])
    qGen = Float64(row[QG])

    qMax = Float64(row[QMAX])
    qMin = Float64(row[QMIN])
    pMax = Float64(row[PMAX])
    pMin = Float64(row[PMIN])
    vm_pu_gen = Float64(row[VG])
    vm_pu = get(pv_vset_by_bus, Int(row[GEN_BUS]), vm_pu_gen)
    mBase = Float64(row[MBASE])
    btype = get(mp_bus_type, Int(row[GEN_BUS]), 1)

    referencePri = (Int(row[GEN_BUS]) in ref_buses) ? bus : nothing
    # a type-3 bus that is not its island's reference (a second one in the
    # same island) keeps its voltage control as a PV bus
    demoted_ref = btype == 3 && referencePri === nothing
    (mBase != baseMVA) && @debug "generator $(bus) has different mBase than network baseMVA (allowed in MATPOWER)" bus mBase baseMVA

    # MATPOWER APF (area participation factor, column 21) → distributed-slack
    # participation weight (issue #192). The column is optional (many cases
    # ship 10-column gen matrices), and 0.0 means "no factor", stored as
    # `nothing`. Carrying the value must not change results while
    # power_flow.distributed_slack is disabled.
    apf_raw = length(row) >= APF ? Float64(row[APF]) : 0.0
    participation = (isfinite(apf_raw) && apf_raw > 0.0) ? apf_raw : nothing

    pu_controller = nothing
    qu_controller = nothing
    if enable_pq_gen_controllers && btype == 1
      p_pu = pGen / baseMVA
      q_pu = qGen / baseMVA
      pu_controller = PUController(make_characteristic([(0.0, p_pu), (2.0, p_pu)]); pmin_MW = pMin, pmax_MW = pMax, sbase_MVA = baseMVA)
      qu_controller = QUController(make_characteristic([(0.0, q_pu), (2.0, q_pu)]); qmin_MVAr = qMin, qmax_MVAr = qMax, sbase_MVA = baseMVA)
      pq_gen_controller_count += 1
    end

    if btype == 2 || btype == 3
      # MATPOWER PV/slack voltage setpoints are configurable because some
      # solved cases store BUS.VM values that differ from GEN.VG setpoints.
      node_idx = get(bus_idx_by_orig, Int(row[GEN_BUS]), 0)
      node_idx != 0 && setVmVa!(node = myNet.nodeVec[node_idx], vm_pu = vm_pu)
    end

    addProsumer!(
      net = myNet,
      busName = bus,
      type = "GENERATOR",
      vm_pu = (btype == 2 || btype == 3) ? vm_pu : nothing,
      referencePri = referencePri,
      p = pGen,
      q = qGen,
      pMax = pMax,
      pMin = pMin,
      qMax = qMax,
      qMin = qMin,
      qu_controller = qu_controller,
      pu_controller = pu_controller,
      participationFactor = participation,
      # MATPOWER type 3 states "reference" and nothing finer: every unit on
      # such a bus gets the strongest reference priority, also on a demoted
      # second type-3 bus, so it is the first to take over when its island
      # loses the reference (an outage of the slack unit in N-1)
      referencePriority = btype == 3 ? 1 : 0,
      isRegulated = (btype == 2) || demoted_ref,
      defer_bus_type_refresh = true,
    )
    gencost_mat === nothing || (myNet.prosumpsVec[end].gencost = _matpower_gencost_of_row(gencost_mat, size(genData, 1), gen_row))
  end

  if matpower_dcline_mode in (:pf_injections, :paired_control)
    dcline = _matpower_metadata_vector(mpc, :dcline)
    if dcline !== nothing
      @inbounds for r in axes(dcline, 1)
        size(dcline, 2) >= 3 && dcline[r, 3] == 0.0 && continue
        size(dcline, 2) >= 4 || throw(ArgumentError("MATPOWER dcline row $(r) must have at least 4 columns (F_BUS, T_BUS, BR_STATUS, PF) for :pf_injections mode."))
        fbus = Int(dcline[r, 1])
        tbus = Int(dcline[r, 2])
        f_name = get(bus_name_by_orig, fbus, nothing)
        t_name = get(bus_name_by_orig, tbus, nothing)
        f_name !== nothing || throw(ArgumentError("MATPOWER dcline row $(r) references unknown F_BUS $(fbus)."))
        t_name !== nothing || throw(ArgumentError("MATPOWER dcline row $(r) references unknown T_BUS $(tbus)."))
        f_idx = bus_idx_by_orig[fbus]
        t_idx = bus_idx_by_orig[tbus]
        f_bus_type = get(mp_bus_type, fbus, 1)
        t_bus_type = get(mp_bus_type, tbus, 1)
        pf = Float64(dcline[r, 4])
        input_pt = _matpower_dcline_col(dcline, r, 5, "PT"; required = size(dcline, 2) < 17)
        loss0 = _matpower_dcline_col(dcline, r, 16, "LOSS0"; default = 0.0)
        loss1 = _matpower_dcline_col(dcline, r, 17, "LOSS1"; default = 0.0)
        pt = input_pt
        if size(dcline, 2) >= 17
          pt = pf - (loss0 + loss1 * pf)
        end
        qf = _matpower_dcline_col(dcline, r, 6, "QF")
        qt = _matpower_dcline_col(dcline, r, 7, "QT")
        vf = size(dcline, 2) >= 8 ? Float64(dcline[r, 8]) : nothing
        vt = size(dcline, 2) >= 9 ? Float64(dcline[r, 9]) : nothing
        qminf = size(dcline, 2) >= 12 ? Float64(dcline[r, 12]) : nothing
        qmaxf = size(dcline, 2) >= 13 ? Float64(dcline[r, 13]) : nothing
        qmint = size(dcline, 2) >= 14 ? Float64(dcline[r, 14]) : nothing
        qmaxt = size(dcline, 2) >= 15 ? Float64(dcline[r, 15]) : nothing
        from_voltage_controlled = _matpower_dcline_terminal_voltage_control(myNet, f_idx, f_bus_type, vf)
        to_voltage_controlled = _matpower_dcline_terminal_voltage_control(myNet, t_idx, t_bus_type, vt)
        from_vm = f_bus_type == 4 ? nothing : vf
        to_vm = t_bus_type == 4 ? nothing : vt
        addProsumer!(net = myNet, busName = f_name, type = "GENERATOR", p = -pf, q = qf, qMin = qminf, qMax = qmaxf, vm_pu = from_vm, isRegulated = from_voltage_controlled, defer_bus_type_refresh = true)
        from_prosumer = length(myNet.prosumpsVec)
        addProsumer!(net = myNet, busName = t_name, type = "GENERATOR", p = pt, q = qt, qMin = qmint, qMax = qmaxt, vm_pu = to_vm, isRegulated = to_voltage_controlled, defer_bus_type_refresh = true)
        to_prosumer = length(myNet.prosumpsVec)
        push!(myNet.matpowerDclineMetadata, (
          orig_index = r,
          from_bus = fbus,
          to_bus = tbus,
          from_bus_name = f_name,
          to_bus_name = t_name,
          status = size(dcline, 2) >= 3 ? Float64(dcline[r, 3]) : 1.0,
          pf_mw = pf,
          input_pt_mw = input_pt,
          effective_pt_mw = pt,
          pt_mw = pt,
          loss0_mw = loss0,
          loss1 = loss1,
          loss_mw = pf - pt,
          qf_mvar = qf,
          qt_mvar = qt,
          vf_pu = vf,
          vt_pu = vt,
          qminf_mvar = qminf,
          qmaxf_mvar = qmaxf,
          qmint_mvar = qmint,
          qmaxt_mvar = qmaxt,
          from_prosumer = from_prosumer,
          to_prosumer = to_prosumer,
          from_voltage_controlled = from_voltage_controlled,
          to_voltage_controlled = to_voltage_controlled,
        ))
        # persistent link record for the result layer (r0.9.9); in
        # paired_control mode addHvdcPairControl! below sets controller_name
        push!(myNet.hvdcLinks, HvdcLink(string("DCLINE_", r), geNetBusIdx(net = myNet, busName = f_name), geNetBusIdx(net = myNet, busName = t_name), from_prosumer, to_prosumer, 1, :matpower, :p2p, nothing))
      end
      !isempty(myNet.matpowerDclineMetadata) && @info "MATPOWER active mpc.dcline rows imported using toggle_dcline-compatible PF injections" active_dcline_count = length(myNet.matpowerDclineMetadata)
      # :paired_control (#297 Draft B): the same injections become steerable.
      # One HvdcPairControl per dcline row, seeded with the row's transfer,
      # loss model, and fixed terminal Q; a voltage-controlled terminal is
      # already PV via its injection, so that side stays P-only.
      if matpower_dcline_mode === :paired_control
        for m in myNet.matpowerDclineMetadata
          addHvdcPairControl!(
            myNet;
            from_bus = m.from_bus_name,
            to_bus = m.to_bus_name,
            p_transfer_mw = m.pf_mw,
            loss_mw = m.loss0_mw,
            loss_fraction = m.loss1,
            from_q_mvar = m.from_voltage_controlled ? nothing : m.qf_mvar,
            to_q_mvar = m.to_voltage_controlled ? nothing : m.qt_mvar,
            from_qmin_mvar = m.qminf_mvar,
            from_qmax_mvar = m.qmaxf_mvar,
            to_qmin_mvar = m.qmint_mvar,
            to_qmax_mvar = m.qmaxt_mvar,
            name = string("DCLINE_", m.orig_index),
            from_prosumer = m.from_prosumer,
            to_prosumer = m.to_prosumer,
          )
        end
        isempty(myNet.matpowerDclineMetadata) || @info "MATPOWER dcline rows attached as HVDC pair controllers (paired_control)" controller_count = length(myNet.matpowerDclineMetadata)
      end
    end
  end

  if import_for001_contingencies && hasproperty(mpc, :for001_contingencies) && getproperty(mpc, :for001_contingencies) !== nothing
    append!(myNet.for001Contingencies, getproperty(mpc, :for001_contingencies))
  end

  refreshBusTypesFromProsumers!(myNet)
  _buildQLimits!(myNet)

  if enable_pq_gen_controllers && pq_gen_controller_count > 0
    @info "MATPOWER import: PQ generator limits mapped to constant P(U)/Q(U) controllers" count = pq_gen_controller_count
  end

  _apply_matpower_reference_override!(myNet, slackIdx, bus_idx_by_orig; reference_vm_pu = reference_vm_pu, reference_va_deg = reference_va_deg)

  log && log_bus_shunt_model(myNet)

  # Optional mpc.sparlectra.links rows become impedance-less BusLinks (busbar
  # couplers). Applied after bus typing is final because addLink! asserts the
  # linked buses share one bus type and neither is the slack.
  sp_links = _matpower_sparlectra_links(mpc)
  if sp_links !== nothing
    for row in eachrow(sp_links)
      fb = Int(row[1])
      tb = Int(row[2])
      haskey(bus_name_by_orig, fb) || throw(ArgumentError("mpc.sparlectra.links references unknown fbus $(fb)."))
      haskey(bus_name_by_orig, tb) || throw(ArgumentError("mpc.sparlectra.links references unknown tbus $(tb)."))
      addLink!(net = myNet, fromBus = bus_name_by_orig[fb], toBus = bus_name_by_orig[tb], status = Int(row[3]), iMax_kA = _matpower_link_limit(row))
    end
  end

  # Optional mpc.sparlectra.tap_changers rows: nameplate tap-changer data
  # standard MATPOWER cannot express. The branches were built on the
  # NEUTRAL position (the TAP/SHIFT columns of a file before 0.50.0, columns
  # 13 and 14 of the block since, see _matpower_neutral_branch_data); the
  # current steps move the LIVE tap_ratio / phase_shift_deg off it on the
  # same grids the estimation fixes to (ratio: tap = neutral / (1 + n *
  # tap_step), or neutral + n * tap_step with ratio_grid 1; phase: additive
  # degrees).
  # A ratio tap_step of 0 explicitly declares "no ratio tap changer" and
  # keeps that transformer out of the estimator's mass release.
  if sp_taps !== nothing
    # a NaN current step (column 5 or 9): the file carried no step, the
    # changer sits at its middle position, the neutral position 0
    assumed = Tuple{String,Int}[]
    for row in eachrow(sp_taps)
      k = Int(row[1])
      1 <= k <= length(myNet.branchVec) || throw(ArgumentError("mpc.sparlectra.tap_changers references unknown branch $(k)."))
      br = myNet.branchVec[k]
      br.ratio != 0.0 || throw(ArgumentError("mpc.sparlectra.tap_changers row for branch $(k): not a transformer branch (its TAP column is 0)."))
      tstep = Float64(row[2])
      tminS = Float64(row[3])
      tmaxS = Float64(row[4])
      tcur = Float64(row[5])
      pstep = Float64(row[6])
      pminS = Float64(row[7])
      pmaxS = Float64(row[8])
      pcur = Float64(row[9])
      # one shared tap-nameplate application path (branch.jl); the SCF
      # reader routes through the same helper, so a nameplate means the
      # same thing no matter which format carried it
      psi = size(sp_taps, 2) >= 10 ? Float64(row[10]) : 0.0
      dustep = size(sp_taps, 2) >= 11 ? Float64(row[11]) : 0.0
      # column 12: the positions count on the linear grid of a CGMES changer
      # (1) or on the fraction grid (0, and every file without the column)
      tgrid = (size(sp_taps, 2) >= 12 && row[12] == 1.0) ? :linear : :fraction
      applyTapNameplate!(br; tap_step = tstep, tap_min_step = tminS, tap_max_step = tmaxS, tap_current_step = tcur, phase_step_deg = pstep, phase_min_step = pminS, phase_max_step = pmaxS, phase_current_step = pcur, psi_deg = psi, phase_du_step = dustep, tap_ratio_grid = tgrid, context = "mpc.sparlectra.tap_changers branch $(k)")
      (br.ratio_step_assumed || br.phase_step_assumed) && push!(assumed, ("branch $(k)", 0))
      # a 0.50.0 file states the position twice: TAP/SHIFT in effect and the
      # steps. They differ only after an edit of one of them; the steps are
      # kept, so the nameplate stays consistent, and the edit is named
      if size(sp_taps, 2) >= 13
        tap_file = _matpower_import_ratio(Float64(brData_file[k, TAP]); mode = ratio_mode)
        shift_file = _matpower_shift_degrees(Float64(brData_file[k, SHIFT]); sign = shift_sign, unit = shift_unit)
        if abs(br.tap_ratio - tap_file) > 1e-9 || abs(br.phase_shift_deg - shift_file) > 1e-7
          @warn "mpc.sparlectra.tap_changers branch $(k): TAP/SHIFT in mpc.branch differ from the ratio and shift of the tap position; the tap position is kept" tap_column = tap_file tap_of_position = br.tap_ratio shift_column_deg = shift_file shift_of_position_deg = br.phase_shift_deg
        end
      end
    end
    # one line per transformer, or one for all of them
    for line in _tap_step_assumed_lines(assumed)
      @info "MATPOWER: " * line
    end
  end

  # Optional mpc.sparlectra.branch_shunts rows (0.20.0): the terminal excess
  # of an asymmetric branch shunt that the exporter moved into the bus GS/BS;
  # the bus shunt keeps it as a part of that branch, so an outage study can
  # take it away with the branch
  sp_bsh = _matpower_sparlectra_branch_shunts(mpc)
  if sp_bsh !== nothing
    for row in eachrow(sp_bsh)
      k = Int(row[1])
      1 <= k <= length(myNet.branchVec) || throw(ArgumentError("mpc.sparlectra.branch_shunts references unknown branch $(k)."))
      bus_orig = Int(row[2])
      haskey(bus_idx_by_orig, bus_orig) || throw(ArgumentError("mpc.sparlectra.branch_shunts references unknown bus $(bus_orig)."))
      bus = bus_idx_by_orig[bus_orig]
      haskey(myNet.shuntDict, bus) || throw(ArgumentError("mpc.sparlectra.branch_shunts names bus $(bus_orig), which carries no shunt in mpc.bus."))
      sh = myNet.shuntVec[myNet.shuntDict[bus]]
      part = ComplexF64(Float64(row[3]), Float64(row[4])) / baseMVA
      sh.branch_parts[k] = get(sh.branch_parts, k, 0.0 + 0.0im) + part
    end
  end

  ok, msg = validate!(net = myNet)
  ok || @debug "network is invalid: $msg"
  if profile !== nothing
    profile[:network_construction_preallocated] = do_prealloc
    profile[:network_construction_nbus] = nbus
    profile[:network_construction_nbranch] = nbranch
    profile[:network_construction_ngen] = ngen
    profile[:network_construction_subtimings] = Dict(
      :matpower_data_normalization => 0.0,
      :net_object_creation => 0.0,
      :bus_import => 0.0,
      :branch_import => 0.0,
      :generator_prosumer_import => 0.0,
      :shunt_import => 0.0,
      :pq_generator_controller_setup => 0.0,
      :bus_branch_dictionary_construction => 0.0,
      :validation_post_import_consistency => 0.0,
    )
  end

  return myNet
end

"""
    createNetFromMatPowerFile(; filename, kwargs...) -> Net

Parse a MATPOWER `.m`/`.jl` case file and build the network; accepts the
same options as [`createNetFromMatPowerCase`](@ref).
"""
function createNetFromMatPowerFile(; filename::String,
    log::Bool=false,
    flatstart::Union{Nothing,Bool}=nothing,
    cooldown::Int = DEFAULT_QLIMIT_CONFIG.cooldown_iters,
    q_hyst_pu::Float64 = DEFAULT_QLIMIT_CONFIG.hysteresis_pu,
    enable_pq_gen_controllers::Union{Nothing,Bool}=nothing,
    bus_shunt_model = nothing,
    matpower_shift_sign::Union{Nothing,Real} = nothing,
    matpower_shift_unit = nothing,
    matpower_ratio = nothing,
    tap_changer_model::Union{Nothing,Symbol} = nothing,
    reference_vm_pu::Union{Nothing,Float64} = nothing,
    reference_va_deg::Union{Nothing,Float64} = nothing,
    matpower_pv_voltage_source = nothing,
    matpower_pv_voltage_mismatch_tol_pu::Union{Nothing,Float64} = nothing,
    apply_bus_names::Union{Nothing,Bool} = nothing,
    apply_branch_names::Union{Nothing,Bool} = nothing,
    apply_branch_kind::Union{Nothing,Bool} = nothing,
    import_for001_contingencies::Union{Nothing,Bool} = nothing,
    matpower_dcline_mode = nothing,
    verbose::Int = 0,
    profile::Union{Nothing,AbstractDict}=nothing)::Net

  mat_cfg = matpower_import_config()
  model_cfg = model_config()
  pf_cfg = powerflow_config()
  flatstart = isnothing(flatstart) ? pf_cfg.start_mode.flatstart : flatstart
  enable_pq_gen_controllers = isnothing(enable_pq_gen_controllers) ? mat_cfg.enable_pq_gen_controllers : enable_pq_gen_controllers
  bus_shunt_model = isnothing(bus_shunt_model) ? model_cfg.bus_shunt_model : bus_shunt_model
  matpower_shift_sign = isnothing(matpower_shift_sign) ? mat_cfg.shift_sign : matpower_shift_sign
  matpower_shift_unit = isnothing(matpower_shift_unit) ? mat_cfg.shift_unit : matpower_shift_unit
  matpower_ratio = isnothing(matpower_ratio) ? mat_cfg.ratio : matpower_ratio
  tap_changer_model = isnothing(tap_changer_model) ? model_cfg.tap_changer_model : tap_changer_model
  matpower_pv_voltage_source = isnothing(matpower_pv_voltage_source) ? mat_cfg.pv_voltage_source : matpower_pv_voltage_source
  matpower_pv_voltage_mismatch_tol_pu = isnothing(matpower_pv_voltage_mismatch_tol_pu) ? mat_cfg.pv_voltage_mismatch_tol_pu : matpower_pv_voltage_mismatch_tol_pu
  apply_bus_names = isnothing(apply_bus_names) ? mat_cfg.apply_bus_names : apply_bus_names
  apply_branch_names = isnothing(apply_branch_names) ? mat_cfg.apply_branch_names : apply_branch_names
  apply_branch_kind = isnothing(apply_branch_kind) ? mat_cfg.apply_branch_kind : apply_branch_kind
  import_for001_contingencies = isnothing(import_for001_contingencies) ? mat_cfg.import_for001_contingencies : import_for001_contingencies
  matpower_dcline_mode = isnothing(matpower_dcline_mode) ? mat_cfg.matpower_dcline_mode : matpower_dcline_mode
  preallocate_network = model_cfg.preallocate_network
  preallocate_min_buses = model_cfg.preallocate_min_buses

  mpc = MatpowerIO.read_case(filename; legacy_compat=true)

  # Build the network first
  net = createNetFromMatPowerCase(; mpc=mpc, log=log, flatstart=flatstart,
                                  cooldown=cooldown, q_hyst_pu=q_hyst_pu, enable_pq_gen_controllers=enable_pq_gen_controllers,
                                  bus_shunt_model=bus_shunt_model, matpower_shift_sign=matpower_shift_sign,
                                  matpower_shift_unit=matpower_shift_unit, matpower_ratio=matpower_ratio,
                                  tap_changer_model=tap_changer_model,
                                  reference_vm_pu=reference_vm_pu, reference_va_deg=reference_va_deg,
                                  matpower_pv_voltage_source=matpower_pv_voltage_source,
                                  matpower_pv_voltage_mismatch_tol_pu=matpower_pv_voltage_mismatch_tol_pu,
                                  apply_bus_names=apply_bus_names, apply_branch_names=apply_branch_names,
                                  apply_branch_kind=apply_branch_kind, import_for001_contingencies=import_for001_contingencies,
                                  matpower_dcline_mode=matpower_dcline_mode,
                                  preallocate_network=preallocate_network, preallocate_min_buses=preallocate_min_buses, profile=profile)

  # Always apply MATPOWER isolated flags (BUS_TYPE==4) onto net
  MatpowerIO.apply_mp_isolated_buses!(net, mpc; verbose=verbose)

  # Only if not flatstart: take VM/VA from mpc.bus as initial guess
  MatpowerIO.apply_mp_bus_vmva_init!(net, mpc; flatstart=flatstart, verbose=verbose)

  return net
end
