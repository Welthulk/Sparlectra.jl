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

# file: lib/SparlectraAdapters/src/dtf/DTFImporter.jl
# purpose: DTFImporter module: native importer for legacy DTF network files,
#          read_dtf parses the textual format and build_net constructs a
#          solvable Net; includes transformer-control and outage helpers

"""
Importer for the native DTF (FOR001) format: parser, network construction
and the outage bookkeeping of that format.
"""
module DTFImporter

using ..Sparlectra: Net, addBus!, addProsumer!, _addPIModelACLine_by_idx!, _addPIModelTrafo_by_idx!, geNetBusIdx, validate!, normalize_bus_shunt_model, PhaseTapChangerModel, _tap_step_assumed_lines, calcPhaseTapAngleRatio, calcPhaseTapFraction, calcTapCorrectedRX, model_config, setBranchStatus!, tap_changer_kind

export DTFCase, DTFParams, DTFSize, DTFBranch, DTFBus, DTFCompensation, DTFTransformerControl, DTFOutage, DTFTrailingRecord, read_dtf, build_net,
  dtf_branch_key, find_outage_branch_indices, outage_match_diagnostic, apply_single_branch_outage!, case_summary, outage_label, is_dtf_deck

const DTF_TRANSFORMER_RATIO_MODES = (:neutral_one, :winding_over_network)

function _normalize_transformer_ratio_mode(mode)::Symbol
  sym = mode isa Symbol ? mode : Symbol(mode)
  sym in DTF_TRANSFORMER_RATIO_MODES || throw(ArgumentError("transformer_ratio_mode must be one of $(collect(DTF_TRANSFORMER_RATIO_MODES)); got $(sym)."))
  return sym
end

"""Native DTF importer parameter card values preserved for auditing."""
struct DTFParams
  raw::String
  values::Vector{Float64}
end

struct DTFSize
  raw::String
  NGES::Int
  LGES::Int
  IKOMP::Int
  IRETRA::Int
  slack::String
end

struct DTFBranch
  raw::String
  index::Int
  kind::Char
  voltage_level_index::Int
  parallel_id::String
  from::String
  to::String
  r_ohm::Float64
  x_ohm::Float64
  g_s::Float64
  b_s::Float64
  imax_ka::Union{Nothing,Float64}
end

struct DTFBus
  raw::String
  index::Int
  bus_type::Int
  voltage_level_index::Int
  name::String
  start_kv::Float64
  angle_deg::Float64
  pd_mw::Float64
  qd_mvar::Float64
  pg_mw::Float64
  qg_mvar::Float64
  qmin_mvar::Union{Nothing,Float64}
  qmax_mvar::Union{Nothing,Float64}
end

struct DTFCompensation
  raw::String
  index::Int
  fields::Vector{String}
end

struct DTFTransformerControl
  raw::String
  index::Int
  regulated_side::String
  unregulated_side::String
  parallel_id::String
  phase_shifter_flag::String
  from::String
  to::String
  nominal_unregulated_kv::Union{Nothing,Float64}
  nominal_regulated_kv::Union{Nothing,Float64}
  longitudinal_range_percent::Union{Nothing,Float64}
  added_voltage_angle_deg::Union{Nothing,Float64}
  max_tap_step::Union{Nothing,Int}
  actual_tap_step::Union{Nothing,Int}
  quadrature_range_percent::Union{Nothing,Float64}
  quadrature_max_steps::Union{Nothing,Int}
  quadrature_actual_step::Union{Nothing,Int}
end

struct DTFOutage
  raw::String
  index::Int
  kind::Char
  voltage_level_index::Int
  parallel_id::String
  from::String
  to::String
end

struct DTFTrailingRecord
  raw::String
  index::Int
  kind::Symbol
  interpreted_kind::Symbol
  paired_marker_index::Union{Nothing,Int}
end

struct DTFCase
  source_path::String
  baseMVA::Float64
  params::DTFParams
  texts::Vector{String}
  nominal_voltages_kv::Vector{Float64}
  size::DTFSize
  branches::Vector{DTFBranch}
  compensations::Vector{DTFCompensation}
  transformer_controls::Vector{DTFTransformerControl}
  buses::Vector{DTFBus}
  outages::Vector{DTFOutage}
  trailing_records::Vector{DTFTrailingRecord}
end

_slice(s::AbstractString, a::Int, b::Int) = a > lastindex(s) ? "" : s[a:min(b, lastindex(s))]
_norm_name(s::AbstractString) = uppercase(replace(strip(String(s)), r"\s+" => ""))
_parse_float(s::AbstractString) = isempty(strip(s)) ? nothing : parse(Float64, replace(strip(s), 'D' => 'E', 'd' => 'E'))
_parse_int(s::AbstractString) = (x = _parse_float(s); x === nothing ? nothing : Int(round(x)))
_numbers(s::AbstractString) = [parse(Float64, replace(m.match, 'D' => 'E', 'd' => 'E')) for m in eachmatch(r"[-+]?\d*\.?\d+(?:[EeDd][-+]?\d+)?", s)]
function _nominal_voltages(s::AbstractString)
  vals = _numbers(s)
  length(vals) > 1 && occursin(r"\s", strip(s)) && return vals
  chunks = Float64[]
  for i in 1:5:lastindex(s)
    field = strip(_slice(s, i, i + 4))
    isempty(field) && continue
    push!(chunks, parse(Float64, field))
  end
  return chunks
end

# The name of the slack bus on the size card: what follows the counts. The
# card opens with its whole-number fields (four counts, in some decks a
# fifth number), the name is the rest. A bus name may hold a blank (names
# are eight columns wide), so the name is that rest and not the last word
# of the card. A name whose first word is a whole number cannot be told
# from a count and loses that word.
function _size_card_slack(line::AbstractString)::String
  counts = match(r"^\s*(?:[-+]?\d+\s+)+", line)
  counts === nothing && return ""
  return String(strip(line[nextind(line, ncodeunits(counts.match)):end]))
end

function _parse_branch(line::String, index::Int)::DTFBranch
  kind = isempty(line) || line[1] == ' ' ? 'L' : line[1]
  voltage_level_index = line[2] == ' ' ? 1 : parse(Int, string(line[2]))
  parallel_id = strip(_slice(line, 3, 3))
  from = String(strip(_slice(line, 6, 13)))
  to = String(strip(_slice(line, 16, 23)))
  vals = _numbers(_slice(line, 24, lastindex(line)))
  length(vals) >= 4 || error("DTF branch card $(index) has too few numeric fields: $(line)")
  imax = length(vals) >= 5 ? vals[5] : nothing
  return DTFBranch(line, index, kind, voltage_level_index, parallel_id, from, to, vals[1], vals[2], vals[3], vals[4], imax)
end

function _parse_outage(line::String, index::Int)::DTFOutage
  kind = isempty(line) || line[1] == ' ' ? 'L' : line[1]
  voltage_level_index = line[2] == ' ' ? 1 : parse(Int, string(line[2]))
  parallel_id = strip(_slice(line, 3, 3))
  from = String(strip(_slice(line, 6, 13)))
  to = String(strip(_slice(line, 16, 23)))
  return DTFOutage(line, index, kind, voltage_level_index, parallel_id, from, to)
end

"""Return the strict branch-matching key used for DTF parallel branches."""
dtf_branch_key(x) = (kind = x.kind, voltage_level_index = x.voltage_level_index,
  parallel_id = uppercase(strip(x.parallel_id)), from = _norm_name(x.from), to = _norm_name(x.to))

"""Return a concise human-readable DTF outage label."""
outage_label(o::DTFOutage) = string(o.kind, o.voltage_level_index, o.parallel_id, " ", o.from, " -> ", o.to)

"""Find native branch indices matching a DTF outage card with strict parallel-branch keys."""
function find_outage_branch_indices(case::DTFCase, outage::DTFOutage)::Vector{Int}
  key = dtf_branch_key(outage)
  return [i for (i, br) in enumerate(case.branches) if dtf_branch_key(br) == key]
end

"""Build a clear diagnostic for missing or ambiguous DTF outage branch matches."""
function outage_match_diagnostic(case::DTFCase, outage::DTFOutage, matches::Vector{Int}=find_outage_branch_indices(case, outage))
  if isempty(matches)
    return "No native DTF branch matches outage $(outage_label(outage)); key=$(dtf_branch_key(outage))"
  end
  if length(matches) > 1
    candidates = join(matches, ", ")
    return "Ambiguous native DTF branch match for outage $(outage_label(outage)); candidates=$(candidates)"
  end
  return "Matched native DTF branch $(only(matches)) for outage $(outage_label(outage))"
end

"""Safely set exactly one branch out of service and verify no other status changed."""
function apply_single_branch_outage!(net::Net, branch_index::Int)
  1 <= branch_index <= length(net.branchVec) || throw(ArgumentError("branch index $branch_index is outside 1:$(length(net.branchVec))"))
  before = [br.status for br in net.branchVec]
  before[branch_index] == 1 || throw(ArgumentError("matched branch $branch_index was not initially in service"))
  # aggregate outage: the setter keeps the terminal flags consistent (r0.9.10)
  setBranchStatus!(net.branchVec[branch_index], false)
  after = [br.status for br in net.branchVec]
  changed = findall(i -> before[i] != after[i], eachindex(before))
  length(changed) == 1 && only(changed) == branch_index || throw(ArgumentError("branch outage changed $(length(changed)) branches, expected exactly one"))
  net.branchVec[branch_index].status == 0 || throw(ArgumentError("matched branch $branch_index is still in service after outage"))
  return nothing
end

"""Return stable summary counts for a parsed DTF case."""
case_summary(case::DTFCase) = (baseMVA = case.baseMVA, bus_count = length(case.buses), branch_count = length(case.branches),
  line_count = count(b -> b.kind != 'T', case.branches), transformer_count = count(b -> b.kind == 'T', case.branches),
  outage_count = length(case.outages), trailing_record_count = length(case.trailing_records), slack_bus = case.size.slack)

function _parse_bus(line::String, index::Int)::DTFBus
  bus_type = line[1] == ' ' ? 0 : parse(Int, string(line[1]))
  voltage_level_index = line[2] == ' ' ? 1 : parse(Int, string(line[2]))
  name = String(strip(_slice(line, 6, 13)))
  vals = _numbers(_slice(line, 14, lastindex(line)))
  length(vals) >= 6 || error("DTF bus card $(index) has too few numeric fields: $(line)")
  qmin = length(vals) >= 7 ? vals[7] : nothing
  qmax = length(vals) >= 8 ? vals[8] : nothing
  return DTFBus(line, index, bus_type, voltage_level_index, name, vals[1], vals[2], vals[3], vals[4], vals[5], vals[6], qmin, qmax)
end

function _parse_transformer_control(line::String, index::Int)::DTFTransformerControl
  control_type = String(strip(_slice(line, 1, 1)))
  variable_flag = String(strip(_slice(line, 2, 2)))
  parallel_id = String(strip(_slice(line, 3, 3)))
  phase_shifter_flag = String(strip(_slice(line, 4, 4)))
  from = String(strip(_slice(line, 6, 13)))
  to = String(strip(_slice(line, 16, 23)))

  # DTF transformer-control cards are fixed-column records. Adjacent numeric
  # fields may appear without separators (for example `400.0231.012.50`), so
  # this parser must not use the generic `_numbers` scanner here.
  return DTFTransformerControl(line, index, control_type, variable_flag, parallel_id, phase_shifter_flag, from, to,
    _parse_float(_slice(line, 26, 30)),
    _parse_float(_slice(line, 31, 35)),
    _parse_float(_slice(line, 36, 40)),
    _parse_float(_slice(line, 41, 45)),
    _parse_int(_slice(line, 46, 50)),
    _parse_int(_slice(line, 51, 55)),
    _parse_float(_slice(line, 56, 60)),
    _parse_int(_slice(line, 61, 65)),
    _parse_int(_slice(line, 66, 70)))
end

function _find_control(branch::DTFBranch, controls::Vector{DTFTransformerControl})
  for c in controls
    if c.from == branch.from && c.to == branch.to && c.parallel_id == branch.parallel_id
      return c
    end
  end
  return nothing
end

"""
    read_dtf(path; baseMVA = 100.0, strict = true) -> DTFCase

Read a legacy DTF fixed-column input file into a typed `DTFCase`.
This MVP parses outage cards into `DTFOutage` records but intentionally does
not execute outage simulations.
"""
function read_dtf(path; baseMVA::Real = 100.0, strict::Bool = true)::DTFCase
  lines = readlines(path)
  length(lines) >= 7 || error("DTF file is too short: $(path)")
  params = DTFParams(lines[1], _numbers(lines[1]))
  texts = String.(lines[2:5])
  nominal = _nominal_voltages(lines[6])
  size_vals = _numbers(lines[7])
  length(size_vals) >= 4 || error("DTF network size card is incomplete")
  size = DTFSize(lines[7], Int(size_vals[1]), Int(size_vals[2]), Int(size_vals[3]), Int(size_vals[4]), _size_card_slack(lines[7]))
  i = 8
  branches = DTFBranch[]
  for idx in 1:size.LGES
    push!(branches, _parse_branch(lines[i], idx)); i += 1
  end
  comps = DTFCompensation[]
  for idx in 1:size.IKOMP
    push!(comps, DTFCompensation(lines[i], idx, split(strip(lines[i])))); i += 1
  end
  controls = DTFTransformerControl[]
  for idx in 1:size.IRETRA
    push!(controls, _parse_transformer_control(lines[i], idx)); i += 1
  end
  buses = DTFBus[]
  for idx in 1:size.NGES
    push!(buses, _parse_bus(lines[i], idx)); i += 1
  end
  outages = DTFOutage[]
  trailing = DTFTrailingRecord[]
  in_outage = false
  outage_index = 0
  trailing_index = 0
  pending_variant_marker = nothing
  while i <= length(lines)
    line = lines[i]
    token = uppercase(strip(line))
    if token == "AUSFALL"
      in_outage = true
      pending_variant_marker = nothing
    elseif token == "ENDE"
      in_outage = false
      pending_variant_marker = nothing
    elseif in_outage && !isempty(strip(line))
      outage_index += 1
      push!(outages, _parse_outage(line, outage_index))
    elseif token == "A"
      trailing_index += 1
      push!(trailing, DTFTrailingRecord(line, trailing_index, :variant_a_marker, :variant_branch_echo_marker, nothing))
      pending_variant_marker = trailing_index
    elseif pending_variant_marker !== nothing && !isempty(strip(line)) && first(strip(line)) in ('L', 'T')
      # legacy validation cases B-E contain post-bus standalone `A` cards followed by a
      # branch-like line for every in-service branch.  The payload duplicates
      # the already counted branch data in a tighter legacy print format; it is
      # preserved as a trailing branch echo for diagnostics, not added as an
      # electrical branch or outage.
      trailing_index += 1
      push!(trailing, DTFTrailingRecord(line, trailing_index, :variant_a_payload, :variant_branch_echo, pending_variant_marker))
      pending_variant_marker = nothing
    elseif strict && !isempty(strip(line))
      error("Unexpected DTF content after bus cards: $(line)")
    end
    i += 1
  end
  return DTFCase(String(path), Float64(baseMVA), params, texts, Float64.(nominal), size, branches, comps, controls, buses, outages, trailing)
end

"""
    is_dtf_deck(path) -> Bool

Whether the file is a DTF network deck, judged by the reader itself: true
when `read_dtf` takes the file and what it read is a network (the size
card counts at least one bus and one branch, every counted card was there,
and one of the bus cards is the slack bus). There is no
second description of the format: a file the importer reads is a deck, and
a file it does not read is none. A result report (FOR002), an outage list
without a network and any other text fail in the reader.
"""
function is_dtf_deck(path::AbstractString)::Bool
  isfile(path) || return false
  case = try
    read_dtf(path; strict = false)
  catch err
    # what the reader raises on a file that is no deck: its own errors (too
    # short, a card with too few fields), a number or a column that does
    # not parse, a size card that counts more cards than the file has, a
    # count that is no integer
    err isa Union{ErrorException,ArgumentError,BoundsError,StringIndexError,InexactError} || rethrow()
    return false
  end
  (case.size.NGES > 0 && case.size.LGES > 0) || return false
  (length(case.buses) == case.size.NGES && length(case.branches) == case.size.LGES) || return false
  # the reference of the network is the bus card of type 2; build_net takes
  # it from there, and so does this judgement; the slack name of the size
  # card is a label of the deck.
  return any(bus -> bus.bus_type == 2, case.buses)
end

function _dtf_nominal_voltage_levels(case::DTFCase; legacy_voltage_level_collapse_230kv::Bool = false)
  legacy_voltage_level_collapse_230kv || return case.nominal_voltages_kv
  levels = copy(case.nominal_voltages_kv)
  for i in eachindex(levels)
    (isapprox(levels[i], 231.0; atol = 1e-9) || isapprox(levels[i], 230.0; atol = 1e-9)) && (levels[i] = 230.0)
  end
  return levels
end

function _branch_pu(case::DTFCase, branch::DTFBranch; nominal_voltages_kv = case.nominal_voltages_kv)
  idx = branch.voltage_level_index
  1 <= idx <= length(nominal_voltages_kv) || error("DTF branch $(branch.index) references missing voltage level $(idx)")
  u_ref_kv = nominal_voltages_kv[idx]
  z_base_ohm = u_ref_kv^2 / case.baseMVA
  return (r = branch.r_ohm / z_base_ohm, x = branch.x_ohm / z_base_ohm, g = branch.g_s * z_base_ohm, b = branch.b_s * z_base_ohm, u_ref_kv = u_ref_kv)
end

function _dtf_effective_transformer_tap(case::DTFCase, branch::DTFBranch, control::Union{Nothing,DTFTransformerControl}, from_bus::DTFBus, to_bus::DTFBus; nominal_voltages_kv = case.nominal_voltages_kv, transformer_ratio_mode = :neutral_one)
  ratio_mode = _normalize_transformer_ratio_mode(transformer_ratio_mode)
  no_control = (ratio = nothing, shift_deg = 0.0, model = :fixed_ratio, tap_fraction = 0.0,
    skew_angle_deg = 0.0, effective_complex = 1.0 + 0.0im, convention = :dtf_regulating_vector_reciprocal,
    nominal_unregulated_kv = nothing, nominal_regulated_kv = nothing, from_bus_vn_kV = nominal_voltages_kv[from_bus.voltage_level_index],
    to_bus_vn_kV = nominal_voltages_kv[to_bus.voltage_level_index], winding_over_network_base_ratio = 1.0,
    transformer_ratio_mode = ratio_mode, base_ratio_used = 1.0, effective_ratio = 1.0, phase_model = nothing, step_assumed = false)
  control === nothing && return no_control
  control.nominal_unregulated_kv === nothing && return nothing
  control.nominal_regulated_kv === nothing && return nothing
  control.nominal_regulated_kv == 0.0 && return nothing
  from_vn = nominal_voltages_kv[from_bus.voltage_level_index]
  to_vn = nominal_voltages_kv[to_bus.voltage_level_index]
  to_vn == 0.0 && return nothing

  winding_over_network_base_ratio = (control.nominal_unregulated_kv / control.nominal_regulated_kv) / (from_vn / to_vn)
  base_ratio = ratio_mode == :neutral_one ? 1.0 : winding_over_network_base_ratio
  tap_fraction = 0.0
  skew_angle_deg = something(control.added_voltage_angle_deg, 0.0)
  model = :fixed_ratio
  effective_complex = 1.0 + 0.0im
  relative_ratio = 1.0
  shift_deg = 0.0
  # persisted onto the winding by build_net so the outer control loop can
  # reach the typed model later (X(α) coupling, issue reference in
  # transformer_pst_architecture.md)
  phase_model = nothing
  # a control with range and band but without its Stufe sits at the middle
  # position, Stufe 0 of the symmetric band; before, such
  # a control built no model and the branch kept the fixed base ratio
  step_assumed = false
  if control.longitudinal_range_percent !== nothing && control.max_tap_step !== nothing && control.max_tap_step != 0
    step_assumed = control.actual_tap_step === nothing
    # the regulator type through the one kind table: the longitudinal
    # regulator (angle 0) and the quadrature booster (90) are the
    # asymmetrical model with their nameplate angle, like every Schraegregler
    dtf_name = skew_angle_deg == 0.0 ? "Laengsregler" : (skew_angle_deg == 90.0 ? "Querregler" : "Schraegregler")
    phase_model = PhaseTapChangerModel(
      kind = tap_changer_kind(:dtf, dtf_name; angle = skew_angle_deg).kind,
      step = something(control.actual_tap_step, 0),
      lowStep = -control.max_tap_step,
      highStep = control.max_tap_step,
      neutralStep = 0,
      voltage_step_increment = control.longitudinal_range_percent / 100.0 / control.max_tap_step,
      winding_connection_angle_deg = skew_angle_deg,
      convention = :reciprocal_from_side,
    )
    tap_fraction = calcPhaseTapFraction(phase_model)
    if tap_fraction != 0.0
      model = skew_angle_deg == 0.0 ? :longitudinal : :skew_angle
      tap_result = calcPhaseTapAngleRatio(phase_model)
      effective_complex = tap_result.regulating_vector
      relative_ratio = tap_result.effective_ratio
      shift_deg = model == :skew_angle ? tap_result.effective_shift_deg : 0.0
    end
  end
  # DTF compatibility treats winding voltages as nameplate/control
  # metadata by default.  The off-nominal network tap is neutral at Stufe 0 and
  # only receives longitudinal/skew deviations relative to that neutral point.
  ratio = base_ratio * relative_ratio
  return (ratio = ratio, shift_deg = shift_deg, model = model, tap_fraction = tap_fraction,
    skew_angle_deg = skew_angle_deg, effective_complex = effective_complex,
    convention = :dtf_regulating_vector_reciprocal,
    nominal_unregulated_kv = control.nominal_unregulated_kv,
    nominal_regulated_kv = control.nominal_regulated_kv,
    from_bus_vn_kV = from_vn,
    to_bus_vn_kV = to_vn,
    winding_over_network_base_ratio = winding_over_network_base_ratio,
    transformer_ratio_mode = ratio_mode,
    base_ratio_used = base_ratio,
    effective_ratio = relative_ratio,
    phase_model = phase_model,
    step_assumed = step_assumed)
end


"""
    build_net(case; bus_shunt_model = :admittance) -> Net

Build a Sparlectra `Net` from a parsed native DTF case. Branch
R/X/G/B are converted with the branch voltage-level index as reference voltage,
not with the from-side bus voltage. Outages remain parsed metadata and are not
executed by this Task-1 MVP.

`tap_changer_model` selects the tap-changer model applied to all transformers
(`model.tap_changer_model` in the central configuration; `nothing` reads
the active configuration). `:ideal` keeps the neutral-position series
impedance; `:impedance_correction` re-refers R/X through the tapped winding via
the central `calcTapCorrectedRX` using the parsed regulating vector
`1 + f·e^(jφ)`.
"""
function build_net(case::DTFCase; bus_shunt_model = :admittance, legacy_voltage_level_collapse_230kv::Bool = false, transformer_ratio_mode = :neutral_one, tap_changer_model::Union{Nothing,Symbol} = nothing)::Net
  ratio_mode = _normalize_transformer_ratio_mode(transformer_ratio_mode)
  tap_model = tap_changer_model === nothing ? model_config().tap_changer_model : tap_changer_model
  shunt_model = normalize_bus_shunt_model(bus_shunt_model)
  nominal_voltages_kv = _dtf_nominal_voltage_levels(case; legacy_voltage_level_collapse_230kv = legacy_voltage_level_collapse_230kv)
  net = Net(name = isempty(case.source_path) ? "DTF" : basename(case.source_path), baseMVA = case.baseMVA, bus_shunt_model = shunt_model)
  bus_by_name = Dict(bus.name => bus for bus in case.buses)
  # transformers whose control carries no Stufe (middle position assumed)
  assumed = Tuple{String,Int}[]
  for bus in case.buses
    vn = nominal_voltages_kv[bus.voltage_level_index]
    vm = bus.start_kv > 0 ? bus.start_kv / vn : 1.0
    addBus!(net = net, busName = bus.name, vn_kV = vn, vm_pu = vm, va_deg = bus.angle_deg, isAux = false, oBusIdx = bus.index)
    net.busOriginalNameDict[geNetBusIdx(net = net, busName = bus.name)] = bus.name
    if bus.pd_mw != 0.0 || bus.qd_mvar != 0.0
      addProsumer!(net = net, busName = bus.name, type = "ENERGYCONSUMER", p = bus.pd_mw, q = bus.qd_mvar, defer_bus_type_refresh = true)
    end
    if bus.pg_mw != 0.0 || bus.qg_mvar != 0.0 || bus.bus_type == 2
      if bus.bus_type == 2
        addProsumer!(net = net, busName = bus.name, type = "SYNCHRONOUSMACHINE", p = bus.pg_mw, q = bus.qg_mvar, qMin = bus.qmin_mvar, qMax = bus.qmax_mvar, referencePri = bus.name, vm_pu = vm, va_deg = bus.angle_deg)
      elseif bus.bus_type == 1 || bus.bus_type == 4
        addProsumer!(net = net, busName = bus.name, type = "GENERATOR", p = bus.pg_mw, q = bus.qg_mvar, qMin = bus.qmin_mvar, qMax = bus.qmax_mvar, vm_pu = vm, va_deg = bus.angle_deg)
      else
        # DTF bus types 0 and 3 are PQ buses. Do not pass `vm_pu` here:
        # `addProsumer!` treats the presence of a voltage setpoint as voltage
        # regulation, which would incorrectly turn PQ generator injections into
        # PV buses solely because Pg/Qg are present.
        addProsumer!(net = net, busName = bus.name, type = "GENERATOR", p = bus.pg_mw, q = bus.qg_mvar, qMin = bus.qmin_mvar, qMax = bus.qmax_mvar, isRegulated = false)
      end
    end
  end
  for branch in case.branches
    pu = _branch_pu(case, branch; nominal_voltages_kv = nominal_voltages_kv)
    from = geNetBusIdx(net = net, busName = branch.from)
    to = geNetBusIdx(net = net, busName = branch.to)
    # TODO: confirm whether DTF branch current ratings should use the branch
    # voltage-level reference or a physical terminal voltage. Preserve Task-1
    # behavior for now and expose the chosen/reference voltages in metadata.
    ratedS = branch.imax_ka === nothing ? nothing : sqrt(3.0) * pu.u_ref_kv * branch.imax_ka
    control = nothing
    ratio = 1.0
    if branch.kind == 'T'
      control = _find_control(branch, case.transformer_controls)
      tap = _dtf_effective_transformer_tap(case, branch, control, bus_by_name[branch.from], bus_by_name[branch.to]; nominal_voltages_kv = nominal_voltages_kv, transformer_ratio_mode = ratio_mode)
      # the central tap-changer impedance model (src/equicircuit.jl) at the
      # parsed regulating vector 1 + f e^(j phi); its factor is metadata, and
      # without a typed model it is the branch impedance as before
      tap_rx = calcTapCorrectedRX(r_pu = pu.r, x_pu = pu.x, tap_changer_model = tap_model, tap_fraction = tap.tap_fraction, skew_angle_deg = tap.skew_angle_deg)
      if tap.phase_model === nothing
        # no typed model (fixed ratio, or a control without a range): the
        # numbers as before
        _addPIModelTrafo_by_idx!(net = net, from = from, to = to, r_pu = tap_rx.r_pu, x_pu = tap_rx.x_pu, b_pu = pu.b, g_pu = pu.g, status = 1, ratedU = pu.u_ref_kv, ratedS = ratedS, ratio = tap.ratio, shift_deg = tap.shift_deg)
      else
        # the typed model on the winding drives the branch (0.20.0): the
        # winding carries the neutral point (base ratio, shift 0) and the
        # resolver derives ratio, shift and the corrected impedance at the
        # model's step, the same numbers this importer computed itself before
        _addPIModelTrafo_by_idx!(net = net, from = from, to = to, r_pu = pu.r, x_pu = pu.x, b_pu = pu.b, g_pu = pu.g, status = 1, ratedU = pu.u_ref_kv, ratedS = ratedS, ratio = tap.base_ratio_used, shift_deg = 0.0, phase_taps = tap.phase_model, tap_changer_model = tap_model)
        if tap.step_assumed
          net.branchVec[end].phase_step_assumed = true
          push!(assumed, (string(branch.kind, branch.voltage_level_index, branch.parallel_id, " ", branch.from, " -> ", branch.to), 0))
        end
      end
    else
      _addPIModelACLine_by_idx!(net = net, from = from, to = to, r_pu = pu.r, x_pu = pu.x, b_pu = pu.b, status = 1, ratedS = ratedS)
    end
    from_bus = bus_by_name[branch.from]
    to_bus = bus_by_name[branch.to]
    net.matpower_branch_metadata[length(net.branchVec)] = (
      orig_name = string(branch.kind, branch.voltage_level_index, branch.parallel_id, " ", branch.from, " -> ", branch.to),
      source_label = string(branch.kind, branch.voltage_level_index, branch.parallel_id),
      orig_kind = branch.kind == 'T' ? :transformer : :line,
      orig_index = branch.index,
      dtf_kind = branch.kind,
      parallel_id = branch.parallel_id,
      voltage_level_index = branch.voltage_level_index,
      u_ref_kV = pu.u_ref_kv,
      rate_u_ref_kV = pu.u_ref_kv,
      from_bus_vn_kV = nominal_voltages_kv[from_bus.voltage_level_index],
      to_bus_vn_kV = nominal_voltages_kv[to_bus.voltage_level_index],
      g_pu = pu.g,
      b_pu = pu.b,
      transformer_loss_allocation = branch.kind == 'T' ? :native_branch_pi : :not_transformer,
      active_no_load_g_pu = branch.kind == 'T' ? pu.g : 0.0,
      r_ohm = branch.r_ohm,
      x_ohm = branch.x_ohm,
      g_s = branch.g_s,
      b_s = branch.b_s,
      tap_ratio = branch.kind == 'T' ? ratio : 1.0,
      nominal_unregulated_kv = branch.kind == 'T' ? tap.nominal_unregulated_kv : nothing,
      nominal_regulated_kv = branch.kind == 'T' ? tap.nominal_regulated_kv : nothing,
      winding_over_network_base_ratio = branch.kind == 'T' ? tap.winding_over_network_base_ratio : 1.0,
      transformer_ratio_mode = branch.kind == 'T' ? tap.transformer_ratio_mode : ratio_mode,
      base_ratio_used = branch.kind == 'T' ? tap.base_ratio_used : 1.0,
      actual_tap_step = control === nothing ? nothing : control.actual_tap_step,
      max_tap_step = control === nothing ? nothing : control.max_tap_step,
      phase_shift_deg = branch.kind == 'T' ? tap.shift_deg : 0.0,
      dtf_control_model = branch.kind == 'T' ? tap.model : :not_transformer,
      tap_fraction = branch.kind == 'T' ? tap.tap_fraction : 0.0,
      skew_angle_deg = branch.kind == 'T' ? tap.skew_angle_deg : 0.0,
      effective_ratio = branch.kind == 'T' ? tap.effective_ratio : 1.0,
      effective_complex_tap = branch.kind == 'T' ? tap.effective_complex : 1.0 + 0.0im,
      dtf_tap_convention = branch.kind == 'T' ? tap.convention : :not_transformer,
      tap_changer_model = tap_model,
      tap_impedance_correction_factor = branch.kind == 'T' ? tap_rx.factor : 1.0,
    )
  end
  # controls without a Stufe: one line each, or one for all of them
  for line in _tap_step_assumed_lines(assumed)
    @info "DTF: " * line
  end
  ok, msg = validate!(net = net)
  ok || error(msg)
  append!(net.for001Contingencies, outage_label.(case.outages))
  return net
end

end # module DTFImporter

"""
    createNetFromDTFFile(path; baseMVA = 100.0, strict = true, bus_shunt_model = :admittance, transformer_ratio_mode = :neutral_one) -> Net

Read a legacy DTF file and build a Sparlectra `Net` without routing
through MATPOWER. Outage cards are parsed and preserved in `DTFCase` by
`DTFImporter.read_dtf`, but are not executed by this Task-1 importer MVP.
"""
function createNetFromDTFFile(path; baseMVA::Real = 100.0, strict::Bool = true, bus_shunt_model = :admittance, legacy_voltage_level_collapse_230kv::Bool = false, transformer_ratio_mode = :neutral_one, tap_changer_model::Union{Nothing,Symbol} = nothing)::Net
  return DTFImporter.build_net(DTFImporter.read_dtf(path; baseMVA = baseMVA, strict = strict);
    bus_shunt_model = bus_shunt_model,
    legacy_voltage_level_collapse_230kv = legacy_voltage_level_collapse_230kv,
    transformer_ratio_mode = transformer_ratio_mode,
    tap_changer_model = tap_changer_model)
end
