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

# file: lib/SparlectraAdapters/src/ucte/UCTEImporter.jl
# purpose: UCTEImporter module: reader of the UCTE data exchange format
#          (UCTE-DEF version 2, 2007.05.01) and the direct build of a
#          solvable Net from it (nodes, lines, couplers, two-winding
#          transformers with phase and angle regulation, tap tables)

"""
Importer for the UCTE data exchange format (UCTE-DEF, version 2 of
2007.05.01): the fixed-column reader [`read_ucte`](@ref) and the network
build [`build_net`](@ref).
"""
module UCTEImporter

using ..Sparlectra: Net, addBus!, addProsumer!, addLink!, addShunt!, _addPIModelACLine_by_idx!, _addPIModelTrafo_by_idx!, geNetBusIdx, validate!, normalize_bus_shunt_model, PhaseTapChangerModel, PowerTransformerTaps, TapTablePoint, pi_branch_pu_between_levels, toPU_RXBG

export UCTECase, UCTENode, UCTELine, UCTETransformer, UCTERegulation, UCTETapRow, UCTEExchange, read_ucte, build_net, is_ucte_file, ucte_voltage_kv

# nominal voltage of the voltage code, the 7th character of a node code
const UCTE_VOLTAGE_CODES = Dict{Char,Float64}('0' => 750.0, '1' => 380.0, '2' => 220.0, '3' => 150.0, '4' => 120.0, '5' => 110.0, '6' => 70.0, '7' => 27.0, '8' => 330.0, '9' => 500.0)

# the smallest reactance the format permits for lines and transformers
const UCTE_MIN_X_OHM = 0.05

"""
    ucte_voltage_kv(code::AbstractString) -> Float64

Nominal voltage in kV of a UCTE node code, read from its 7th character
(0 = 750, 1 = 380, 2 = 220, 3 = 150, 4 = 120, 5 = 110, 6 = 70, 7 = 27,
8 = 330, 9 = 500 kV). Throws an `ArgumentError` for a code shorter than
seven characters or an unknown voltage code.
"""
function ucte_voltage_kv(code::AbstractString)::Float64
  cs = collect(code)
  length(cs) >= 7 || throw(ArgumentError("UCTE node code '$(code)' is shorter than 7 characters"))
  vn = get(UCTE_VOLTAGE_CODES, cs[7], nothing)
  vn === nothing && throw(ArgumentError("UCTE node code '$(code)' has the unknown voltage code '$(cs[7])'"))
  return vn
end

"""One node record of the `##N` block. Powers in the file's sign convention (generation negative)."""
struct UCTENode
  code::String
  name::String
  country::String
  status::Int
  node_type::Int
  voltage_kv::Union{Nothing,Float64}
  p_load::Float64
  q_load::Float64
  p_gen::Float64
  q_gen::Float64
  p_gen_min::Union{Nothing,Float64}
  p_gen_max::Union{Nothing,Float64}
  q_gen_min::Union{Nothing,Float64}
  q_gen_max::Union{Nothing,Float64}
  line::Int
end

"""One record of the `##L` block (R, X in ohm, B in µS, current limit in A)."""
struct UCTELine
  node1::String
  node2::String
  order::Char
  status::Int
  r_ohm::Float64
  x_ohm::Float64
  b_us::Float64
  i_max_a::Union{Nothing,Float64}
  name::String
  line::Int
end

"""One record of the `##T` block; R, X, B, G refer to the rated voltage of winding 1 (node 1, not regulated)."""
struct UCTETransformer
  node1::String
  node2::String
  order::Char
  status::Int
  u1_kv::Float64
  u2_kv::Float64
  s_mva::Float64
  r_ohm::Float64
  x_ohm::Float64
  b_us::Float64
  g_us::Float64
  i_max_a::Union{Nothing,Float64}
  name::String
  line::Int
end

"""
One record of the `##R` block. The phase regulation (`du_phase` in percent,
`n_phase` taps on each side of neutral, position `pos_phase`, optional
voltage target `u_target_kv` of node 2) and the angle regulation
(`du_angle`, `theta_deg`, `n_angle`, `pos_angle`, optional `p_target_mw`,
`angle_type` `:asym` or `:symm`) are both optional.
"""
struct UCTERegulation
  du_phase::Union{Nothing,Float64}
  n_phase::Union{Nothing,Int}
  pos_phase::Union{Nothing,Int}
  u_target_kv::Union{Nothing,Float64}
  du_angle::Union{Nothing,Float64}
  theta_deg::Union{Nothing,Float64}
  n_angle::Union{Nothing,Int}
  pos_angle::Union{Nothing,Int}
  p_target_mw::Union{Nothing,Float64}
  angle_type::Symbol
  line::Int
end

"""One row of the `##TT` block: R, X (ohm, winding 1), additional voltage `du` (%) and angle `alpha_deg` at tap position `pos`."""
struct UCTETapRow
  pos::Int
  r_ohm::Float64
  x_ohm::Float64
  du::Float64
  alpha_deg::Float64
end

"""One record of the `##E` block: scheduled exchange in MW from `country1` to `country2`."""
struct UCTEExchange
  country1::String
  country2::String
  p_mw::Float64
  comment::String
end

"""
A parsed UCTE-DEF file. `format_version` is the date of the `##C` key line
(empty for files before 2003.09.01). Regulations and tap tables are keyed
by the transformer key `(node1, node2, order)`.
"""
struct UCTECase
  source_path::String
  format_version::String
  comments::Vector{String}
  nodes::Vector{UCTENode}
  lines::Vector{UCTELine}
  transformers::Vector{UCTETransformer}
  regulations::Dict{Tuple{String,String,Char},UCTERegulation}
  tap_tables::Dict{Tuple{String,String,Char},Vector{UCTETapRow}}
  exchanges::Vector{UCTEExchange}
end

# --- fixed-column fields -------------------------------------------------------

# The characters of a line. UCTE files are mostly Latin-1; a line that is
# not valid UTF-8 is read byte by byte as Latin-1, so the columns stay
# columns either way.
_ucte_chars(line::AbstractString)::Vector{Char} = isvalid(line) ? collect(line) : Char.(codeunits(line))

# columns a..b (1-based, inclusive) of a line, empty past its end
function _ucte_raw(cs::Vector{Char}, a::Int, b::Int)::String
  a > length(cs) && return ""
  return String(cs[a:min(b, length(cs))])
end

_ucte_str(cs, a, b)::String = strip(_ucte_raw(cs, a, b))

function _ucte_real(cs, a, b, what::AbstractString, lineno::Int)::Union{Nothing,Float64}
  s = _ucte_str(cs, a, b)
  isempty(s) && return nothing
  v = tryparse(Float64, s)
  v === nothing && throw(ArgumentError("UCTE line $(lineno): $(what) in columns $(a)-$(b) is not a number: '$(s)'"))
  return v
end

function _ucte_int(cs, a, b, what::AbstractString, lineno::Int)::Union{Nothing,Int}
  v = _ucte_real(cs, a, b, what, lineno)
  v === nothing && return nothing
  isinteger(v) || throw(ArgumentError("UCTE line $(lineno): $(what) in columns $(a)-$(b) is not an integer: $(v)"))
  return Int(v)
end

function _ucte_need(v, what::AbstractString, lineno::Int)
  v === nothing && throw(ArgumentError("UCTE line $(lineno): $(what) is missing"))
  return v
end

_ucte_code(cs, a)::String = _ucte_raw(cs, a, a + 7)

function _ucte_order(cs, lineno::Int)::Char
  length(cs) >= 19 || throw(ArgumentError("UCTE line $(lineno): order code (column 19) is missing"))
  return cs[19]
end

# --- reader ----------------------------------------------------------------------

function _parse_node(cs, country::String, lineno::Int)::UCTENode
  code = _ucte_code(cs, 1)
  length(code) == 8 || throw(ArgumentError("UCTE line $(lineno): node code must have 8 characters"))
  ucte_voltage_kv(code)
  status = something(_ucte_int(cs, 23, 23, "node status", lineno), 0)
  node_type = _ucte_need(_ucte_int(cs, 25, 25, "node type", lineno), "node type (column 25)", lineno)
  node_type in 0:3 || throw(ArgumentError("UCTE line $(lineno): node type $(node_type) is not 0, 1, 2 or 3"))
  return UCTENode(
    code,
    _ucte_str(cs, 10, 21),
    country,
    status,
    node_type,
    _ucte_real(cs, 27, 32, "voltage", lineno),
    something(_ucte_real(cs, 34, 40, "active load", lineno), 0.0),
    something(_ucte_real(cs, 42, 48, "reactive load", lineno), 0.0),
    something(_ucte_real(cs, 50, 56, "active generation", lineno), 0.0),
    something(_ucte_real(cs, 58, 64, "reactive generation", lineno), 0.0),
    _ucte_real(cs, 66, 72, "minimum generation MW", lineno),
    _ucte_real(cs, 74, 80, "maximum generation MW", lineno),
    _ucte_real(cs, 82, 88, "minimum generation Mvar", lineno),
    _ucte_real(cs, 90, 96, "maximum generation Mvar", lineno),
    lineno,
  )
end

function _parse_line(cs, lineno::Int)::UCTELine
  i = _ucte_real(cs, 46, 51, "current limit", lineno)
  return UCTELine(
    _ucte_code(cs, 1),
    _ucte_code(cs, 10),
    _ucte_order(cs, lineno),
    _ucte_need(_ucte_int(cs, 21, 21, "line status", lineno), "line status (column 21)", lineno),
    something(_ucte_real(cs, 23, 28, "R", lineno), 0.0),
    something(_ucte_real(cs, 30, 35, "X", lineno), 0.0),
    something(_ucte_real(cs, 37, 44, "B", lineno), 0.0),
    (i === nothing || i <= 0.0) ? nothing : i,
    _ucte_str(cs, 53, 64),
    lineno,
  )
end

function _parse_transformer(cs, lineno::Int)::UCTETransformer
  i = _ucte_real(cs, 71, 76, "current limit", lineno)
  return UCTETransformer(
    _ucte_code(cs, 1),
    _ucte_code(cs, 10),
    _ucte_order(cs, lineno),
    _ucte_need(_ucte_int(cs, 21, 21, "transformer status", lineno), "transformer status (column 21)", lineno),
    _ucte_need(_ucte_real(cs, 23, 27, "rated voltage 1", lineno), "rated voltage 1", lineno),
    _ucte_need(_ucte_real(cs, 29, 33, "rated voltage 2", lineno), "rated voltage 2", lineno),
    something(_ucte_real(cs, 35, 39, "nominal power", lineno), 0.0),
    something(_ucte_real(cs, 41, 46, "R", lineno), 0.0),
    something(_ucte_real(cs, 48, 53, "X", lineno), 0.0),
    something(_ucte_real(cs, 55, 62, "B", lineno), 0.0),
    something(_ucte_real(cs, 64, 69, "G", lineno), 0.0),
    (i === nothing || i <= 0.0) ? nothing : i,
    _ucte_str(cs, 78, 89),
    lineno,
  )
end

function _parse_regulation(cs, lineno::Int)::UCTERegulation
  du_p = _ucte_real(cs, 21, 25, "phase regulation du", lineno)
  du_a = _ucte_real(cs, 40, 44, "angle regulation du", lineno)
  typ = uppercase(_ucte_str(cs, 65, 68))
  angle_type = typ == "SYMM" ? :symm : :asym
  isempty(typ) || typ in ("ASYM", "SYMM") || throw(ArgumentError("UCTE line $(lineno): angle regulation type '$(typ)' is neither ASYM nor SYMM"))
  return UCTERegulation(
    du_p,
    _ucte_int(cs, 27, 28, "phase regulation n", lineno),
    _ucte_int(cs, 30, 32, "phase regulation n'", lineno),
    _ucte_real(cs, 34, 38, "phase regulation U", lineno),
    du_a,
    _ucte_real(cs, 46, 50, "angle regulation theta", lineno),
    _ucte_int(cs, 52, 53, "angle regulation n", lineno),
    _ucte_int(cs, 55, 57, "angle regulation n'", lineno),
    _ucte_real(cs, 59, 63, "angle regulation P", lineno),
    angle_type,
    lineno,
  )
end

function _parse_tap_row(cs, lineno::Int)::UCTETapRow
  return UCTETapRow(
    _ucte_need(_ucte_int(cs, 23, 25, "tap position", lineno), "tap position", lineno),
    something(_ucte_real(cs, 27, 32, "R", lineno), 0.0),
    something(_ucte_real(cs, 34, 39, "X", lineno), 0.0),
    something(_ucte_real(cs, 41, 45, "du", lineno), 0.0),
    something(_ucte_real(cs, 47, 51, "alpha", lineno), 0.0),
  )
end

_ucte_tkey(cs, lineno) = (_ucte_code(cs, 1), _ucte_code(cs, 10), _ucte_order(cs, lineno))

"""
    read_ucte(path) -> UCTECase

Read a UCTE-DEF file (`.uct`). The blocks `##C`, `##N` (with its `##Z`
country sections), `##L`, `##T`, `##R`, `##TT` and `##E` are read by
their fixed columns. A line that is not valid UTF-8 is read as Latin-1.
Throws an `ArgumentError` naming the line for a malformed record, a node
defined twice, an unknown block or a branch whose node is not defined.
"""
function read_ucte(path::AbstractString)::UCTECase
  isfile(path) || throw(ArgumentError("UCTE file $(path) not found"))
  version = ""
  comments = String[]
  nodes = UCTENode[]
  lines = UCTELine[]
  trafos = UCTETransformer[]
  regs = Dict{Tuple{String,String,Char},UCTERegulation}()
  taps = Dict{Tuple{String,String,Char},Vector{UCTETapRow}}()
  exchanges = UCTEExchange[]
  block = :none
  country = ""
  seen_version = false
  lineno = 0
  for raw in eachline(path)
    lineno += 1
    line = rstrip(raw, ['\r', '\n'])
    cs = _ucte_chars(line)
    if length(cs) >= 2 && cs[1] == '#' && cs[2] == '#'
      key = uppercase(strip(String(cs[3:end])))
      if startswith(key, "C")
        block = :comment
        if !seen_version
          version = String(strip(key[2:end]))
          seen_version = true
        end
      elseif key == "N"
        block = :node
      elseif startswith(key, "Z")
        block == :node || throw(ArgumentError("UCTE line $(lineno): country section ##Z outside the ##N block"))
        country = String(strip(key[2:end]))
      elseif key == "L"
        block = :line
      elseif key == "TT"
        block = :taptable
      elseif key == "T"
        block = :trafo
      elseif key == "R"
        block = :regulation
      elseif key == "E"
        block = :exchange
      else
        throw(ArgumentError("UCTE line $(lineno): unknown block '##$(key)'"))
      end
      continue
    end
    isempty(strip(line)) && continue
    if block === :comment
      push!(comments, line)
    elseif block === :node
      push!(nodes, _parse_node(cs, country, lineno))
    elseif block === :line
      push!(lines, _parse_line(cs, lineno))
    elseif block === :trafo
      push!(trafos, _parse_transformer(cs, lineno))
    elseif block === :regulation
      k = _ucte_tkey(cs, lineno)
      haskey(regs, k) && throw(ArgumentError("UCTE line $(lineno): second regulation for transformer $(k[1]) - $(k[2]) $(k[3])"))
      regs[k] = _parse_regulation(cs, lineno)
    elseif block === :taptable
      push!(get!(taps, _ucte_tkey(cs, lineno), UCTETapRow[]), _parse_tap_row(cs, lineno))
    elseif block === :exchange
      p = _ucte_need(_ucte_real(cs, 7, 13, "exchange power", lineno), "exchange power", lineno)
      push!(exchanges, UCTEExchange(_ucte_str(cs, 1, 2), _ucte_str(cs, 4, 5), p, _ucte_str(cs, 15, 26)))
    else
      throw(ArgumentError("UCTE line $(lineno): data before the first block key line"))
    end
  end
  isempty(nodes) && throw(ArgumentError("$(basename(path)) holds no UCTE node (##N block missing or empty)"))
  known = Set{String}()
  for n in nodes
    n.code in known && throw(ArgumentError("UCTE line $(n.line): node $(n.code) is defined twice"))
    push!(known, n.code)
  end
  for l in lines, c in (l.node1, l.node2)
    c in known || throw(ArgumentError("UCTE line $(l.line): line node $(c) is not defined in ##N"))
  end
  tkeys = Set{Tuple{String,String,Char}}()
  for t in trafos
    for c in (t.node1, t.node2)
      c in known || throw(ArgumentError("UCTE line $(t.line): transformer node $(c) is not defined in ##N"))
    end
    push!(tkeys, (t.node1, t.node2, t.order))
  end
  for (k, r) in regs
    k in tkeys || throw(ArgumentError("UCTE line $(r.line): regulation of $(k[1]) - $(k[2]) $(k[3]) has no transformer in ##T"))
  end
  for (k, rows) in taps
    k in tkeys || throw(ArgumentError("UCTE ##TT: tap table of $(k[1]) - $(k[2]) $(k[3]) has no transformer in ##T"))
    sort!(rows; by = r -> r.pos)
  end
  return UCTECase(String(path), version, comments, nodes, lines, trafos, regs, taps, exchanges)
end

"""
    is_ucte_file(path) -> Bool

Whether `path` is a UCTE-DEF file: a `.uct` file (any case) whose first
non-empty line within the first 4 KiB is a block key line (`##C` or
`##N`). Reads at most 4 KiB.
"""
function is_ucte_file(path::AbstractString)::Bool
  lowercase(splitext(String(path))[2]) == ".uct" || return false
  isfile(path) || return false
  head = open(io -> String(read(io, 4096)), path)
  for l in split(head, '\n')
    s = strip(l)
    isempty(s) && continue
    return startswith(uppercase(s), "##C") || startswith(uppercase(s), "##N")
  end
  return false
end

# --- network build -----------------------------------------------------------

_ucte_bus(code::AbstractString)::String = rstrip(code)

# in service: lines 0, 1, 2 (coupler); transformers 0, 1
_ucte_in_service(status::Int)::Bool = status in (0, 1, 2)

# The susceptance of a line that builds no branch, as a shunt at the bus. The
# format has no shunt element: a file writes a reactor (B < 0) or a capacitor
# (B > 0) as a line with R = X = 0. Returns what was built for the notice.
function _ucte_line_shunt!(net::Net, l::UCTELine, bus::AbstractString, label::AbstractString)::String
  (l.b_us == 0.0 || !_ucte_in_service(l.status)) && return "no shunt"
  mvar = l.b_us * 1e-6 * ucte_voltage_kv(l.node1)^2
  addShunt!(net = net, busName = String(bus), pShunt = 0.0, qShunt = mvar)
  net.shuntVec[end].comp.cName = isempty(l.name) ? String(label) : l.name
  return "$(l.b_us < 0.0 ? "reactor" : "capacitor") of $(round(mvar; sigdigits = 4)) MVAr at 1 pu on $(bus)"
end

# The complex no-load factor of the regulated winding at one position: the
# voltage of node 2 is (U2/U1) * c times the voltage of node 1. Phase
# regulation adds n'du in phase, angle regulation n'du at the angle theta
# (ASYM) or splits it symmetrically (SYMM, |c| = 1, angle 2 atan(n'du/2)).
# This reads the UCTE-DEF formulas as rho = 1/|c|, alpha = arg c.
function _ucte_angle_factor(du_pct::Float64, theta_deg::Float64, angle_type::Symbol)::ComplexF64
  d = du_pct / 100.0
  angle_type === :symm && return cis(2.0 * atan(d / 2.0))
  return 1.0 + d * cis(deg2rad(theta_deg))
end

_ucte_phase_factor(du_pct::Float64)::ComplexF64 = ComplexF64(1.0 + du_pct / 100.0)

# The tap models of a regulated transformer, both on the regulated winding:
# the phase regulation as a ratio tap changer (factor 1 + k du/100, the
# same as the format), the angle regulation as a tabular phase-tap model
# over -n..n. A ##TT table describes the angle regulation when there is
# one, else the phase regulation, and then gives du, alpha, R and X per
# position (the phase regulation is then tabular as well).
function _ucte_tap_model(t::UCTETransformer, reg::UCTERegulation, rows::Union{Nothing,Vector{UCTETapRow}}, zbase::Float64, messages::Vector{String})
  label = "$(_ucte_bus(t.node1)) - $(_ucte_bus(t.node2)) $(t.order)"
  has_phase = reg.du_phase !== nothing && reg.n_phase !== nothing && reg.n_phase > 0
  has_angle = reg.du_angle !== nothing && reg.n_angle !== nothing && reg.n_angle > 0
  function position(p, n, what)
    p = something(p, 0)
    abs(p) <= n && return p
    push!(messages, "notice: transformer $(label) has $(what) tap position $(p) outside -$(n)..$(n), clamped")
    return clamp(p, -n, n)
  end
  pos_p = has_phase ? position(reg.pos_phase, reg.n_phase, "phase") : 0
  pos_a = has_angle ? position(reg.pos_angle, reg.n_angle, "angle") : 0
  # the regulation the ##TT table describes
  tabular_phase = !has_angle && has_phase && rows !== nothing
  by_pos = rows === nothing ? Dict{Int,UCTETapRow}() : Dict(r.pos => r for r in rows)
  table_pos = has_angle ? pos_a : pos_p
  if rows !== nothing && !haskey(by_pos, table_pos)
    push!(messages, "notice: tap table of transformer $(label) has no row for position $(table_pos), the ##R formulas are used")
    empty!(by_pos)
    tabular_phase = false
  end
  if rows !== nothing && !has_phase && !has_angle
    push!(messages, "notice: transformer $(label) has a ##TT table but no regulation in ##R, table ignored")
  end
  taps = nothing
  if has_phase && !tabular_phase
    taps = PowerTransformerTaps(Vn_kV = t.u2_kv, step = pos_p, lowStep = -reg.n_phase, highStep = reg.n_phase, neutralStep = 0, voltageIncrement_kV = reg.du_phase / 100.0 * t.u2_kv)
  end
  phase_taps = nothing
  if has_angle || tabular_phase
    n = has_angle ? reg.n_angle : reg.n_phase
    theta = something(reg.theta_deg, 90.0)
    points = TapTablePoint[]
    for k in (-n):n
      row = get(by_pos, k, nothing)
      if row !== nothing
        c = has_angle ? abs(_ucte_angle_factor(row.du, theta, reg.angle_type)) * cis(deg2rad(row.alpha_deg)) : _ucte_phase_factor(row.du)
        xk = row.x_ohm
        abs(xk) < UCTE_MIN_X_OHM && (xk = copysign(UCTE_MIN_X_OHM, xk == 0.0 ? 1.0 : xk))
        x_pu = xk / zbase
      else
        c = _ucte_angle_factor(k * reg.du_angle, theta, reg.angle_type)
        # positions the table leaves out keep the reactance of ##T
        x_pu = isempty(by_pos) ? nothing : max(abs(t.x_ohm), UCTE_MIN_X_OHM) * sign(t.x_ohm == 0.0 ? 1.0 : t.x_ohm) / zbase
      end
      push!(points, TapTablePoint(step = k, ratio = abs(c), angle_deg = rad2deg(angle(c)), x_pu = x_pu))
    end
    phase_taps = PhaseTapChangerModel(kind = :tabular, step = table_pos, neutralStep = 0, convention = :direct_regulating_vector, table = points)
  end
  taps === nothing && phase_taps === nothing && return nothing
  r_ohm = haskey(by_pos, table_pos) ? by_pos[table_pos].r_ohm : t.r_ohm
  return (taps = taps, phase_taps = phase_taps, r_ohm = r_ohm)
end

"""
    build_net(case::UCTECase; bus_shunt_model = :admittance, messages = String[]) -> Net

Build a Sparlectra `Net` from a parsed UCTE case.

- Nodes: the nominal voltage comes from the voltage code of the node code.
  Loads and generation are taken with the format's sign convention
  (generation negative) turned into Sparlectra's (generation positive).
  Node type 2 is a voltage-regulating unit at the setpoint of the voltage
  column, type 3 the reference (slack) unit, types 0 and 1 are PQ. A
  regulating node without a setpoint (below 0.0001 kV) becomes PQ.
  Reactive limits that are missing or equal leave the band open.
- Lines: status 0 and 1 are in service, 8 and 9 out of service, 2 and 7
  are bus couplers (closed and open) and become bus links. A line with
  |R + jX| below 0.05 ohm becomes a bus link and its B a shunt at node 1
  (the format writes reactors and capacitors this way), a reactance below
  0.05 ohm is raised to 0.05 ohm (the format minimum). The current limit gives the
  rating sqrt(3) U I.
- Transformers: built from node 2 (regulated winding, from side) to node 1
  (to side); R, X, B, G are referred to winding 1. The base ratio is
  `(U2 vn1) / (U1 vn2)`. On the regulated winding, the phase regulation of
  `##R` becomes a ratio tap changer and the angle regulation a tabular
  phase-tap model, positions `-n..n`, at the position of the file; a
  `##TT` table gives du, alpha, R and X per position.

Every deviation from the plain record (a link, a raised reactance, an open
Q band, a missing setpoint) appends one line to `messages`.
"""
function build_net(case::UCTECase; bus_shunt_model = :admittance, messages::Vector{String} = String[])::Net
  shunt_model = normalize_bus_shunt_model(bus_shunt_model)
  net = Net(name = isempty(case.source_path) ? "UCTE" : basename(case.source_path), baseMVA = 100.0, bus_shunt_model = shunt_model)
  vn_by_code = Dict{String,Float64}()
  for (k, nd) in enumerate(case.nodes)
    vn = ucte_voltage_kv(nd.code)
    vn_by_code[nd.code] = vn
    bus = _ucte_bus(nd.code)
    addBus!(net = net, busName = bus, vn_kV = vn, vm_pu = 1.0, va_deg = 0.0, oBusIdx = k)
    net.busOriginalNameDict[geNetBusIdx(net = net, busName = bus)] = isempty(nd.name) ? bus : nd.name
  end
  # couplers before the units: a link joins buses of one type and no slack
  # yet, the units then set the type of the joined group
  branch_lines = UCTELine[]
  for l in case.lines
    b1 = _ucte_bus(l.node1)
    b2 = _ucte_bus(l.node2)
    label = "$(b1) - $(b2) $(l.order)"
    if b1 == b2
      push!(messages, "notice: line $(label) connects a node with itself, $(_ucte_line_shunt!(net, l, b1, label))")
      continue
    end
    coupler = l.status in (2, 7)
    if !coupler && hypot(l.r_ohm, l.x_ohm) < UCTE_MIN_X_OHM
      push!(messages, "notice: line $(label) has an impedance below $(UCTE_MIN_X_OHM) ohm, mapped as a bus link, $(_ucte_line_shunt!(net, l, b1, label))")
      coupler = true
    end
    if coupler
      addLink!(net = net, fromBus = b1, toBus = b2, status = _ucte_in_service(l.status) ? 1 : 0, iMax_kA = (l.i_max_a === nothing || !(l.i_max_a > 0.0)) ? nothing : l.i_max_a / 1000.0)
    else
      push!(branch_lines, l)
    end
  end
  open_q = String[]
  for nd in case.nodes
    vn = vn_by_code[nd.code]
    bus = _ucte_bus(nd.code)
    regulating = nd.node_type in (2, 3)
    if regulating && (nd.voltage_kv === nothing || nd.voltage_kv < 0.0001)
      push!(messages, "notice: node $(bus) of type $(nd.node_type) has no voltage setpoint, mapped as PQ")
      regulating = false
    end
    nd.node_type == 1 && push!(messages, "notice: node $(bus) is a Q-theta node, mapped as PQ")
    if nd.p_load != 0.0 || nd.q_load != 0.0
      addProsumer!(net = net, busName = bus, type = "ENERGYCONSUMER", p = nd.p_load, q = nd.q_load, defer_bus_type_refresh = true)
    end
    (nd.p_gen != 0.0 || nd.q_gen != 0.0 || regulating) || continue
    q_lo = q_hi = nothing
    if nd.q_gen_min !== nothing && nd.q_gen_max !== nothing && abs(nd.q_gen_min - nd.q_gen_max) > 1e-9
      q_lo, q_hi = minmax(-nd.q_gen_min, -nd.q_gen_max)
    elseif regulating
      push!(open_q, bus)
    end
    p_lo = p_hi = nothing
    if nd.p_gen_min !== nothing && nd.p_gen_max !== nothing
      p_lo, p_hi = minmax(-nd.p_gen_min, -nd.p_gen_max)
    end
    slack = regulating && nd.node_type == 3
    vm = regulating ? nd.voltage_kv / vn : nothing
    addProsumer!(net = net, busName = bus, type = "GENERATOR", p = -nd.p_gen, q = regulating ? nothing : -nd.q_gen, pMin = p_lo, pMax = p_hi, qMin = q_lo, qMax = q_hi,
                 referencePri = slack ? bus : nothing, vm_pu = vm, va_deg = slack ? 0.0 : nothing, isRegulated = regulating)
  end
  isempty(open_q) || push!(messages, "notice: $(length(open_q)) voltage regulating node(s) without usable Q limits (missing or equal), reactive band open: " * join(first(open_q, 10), ", ") * (length(open_q) > 10 ? ", ..." : ""))
  for l in branch_lines
    b1 = _ucte_bus(l.node1)
    b2 = _ucte_bus(l.node2)
    label = "$(b1) - $(b2) $(l.order)"
    x = l.x_ohm
    if abs(x) < UCTE_MIN_X_OHM
      push!(messages, "notice: line $(label) has X = $(x) ohm, raised to the format minimum of $(UCTE_MIN_X_OHM) ohm")
      x = copysign(UCTE_MIN_X_OHM, x == 0.0 ? 1.0 : x)
    end
    vn1 = vn_by_code[l.node1]
    vn2 = vn_by_code[l.node2]
    b_half = l.b_us * 1e-6 / 2.0
    pu = pi_branch_pu_between_levels(r = l.r_ohm, x = x, g_from = 0.0, b_from = b_half, g_to = 0.0, b_to = b_half, vn_from_kV = vn1, vn_to_kV = vn2, baseMVA = net.baseMVA)
    rated = l.i_max_a === nothing ? nothing : sqrt(3.0) * vn2 * l.i_max_a / 1000.0
    st = _ucte_in_service(l.status) ? 1 : 0
    _addPIModelACLine_by_idx!(net = net, from = geNetBusIdx(net = net, busName = b1), to = geNetBusIdx(net = net, busName = b2), r_pu = pu.r_pu, x_pu = pu.x_pu, b_pu = pu.b_pu, status = st, ratedS = rated,
                              g_from_pu = pu.g_from_pu, b_from_pu = pu.b_from_pu, g_to_pu = pu.g_to_pu, b_to_pu = pu.b_to_pu)
    pu.ratio === nothing || push!(messages, "notice: line $(label) joins $(vn1) kV and $(vn2) kV nodes")
    isempty(l.name) || (net.linesAC[end].comp.cName = l.name)
  end
  for t in case.transformers
    b1 = _ucte_bus(t.node1)
    b2 = _ucte_bus(t.node2)
    label = "$(b1) - $(b2) $(t.order)"
    if b1 == b2
      push!(messages, "notice: transformer $(label) connects a node with itself, skipped")
      continue
    end
    vn1 = vn_by_code[t.node1]
    vn2 = vn_by_code[t.node2]
    x = t.x_ohm
    if abs(x) < UCTE_MIN_X_OHM
      push!(messages, "notice: transformer $(label) has X = $(x) ohm, raised to the format minimum of $(UCTE_MIN_X_OHM) ohm")
      x = copysign(UCTE_MIN_X_OHM, x == 0.0 ? 1.0 : x)
    end
    # series impedance and magnetizing admittance on the winding 1 side,
    # which is the to side of the branch
    zbase = vn1^2 / net.baseMVA
    base_ratio = (t.u2_kv * vn1) / (t.u1_kv * vn2)
    key = (t.node1, t.node2, t.order)
    reg = get(case.regulations, key, nothing)
    rows = get(case.tap_tables, key, nothing)
    built = reg === nothing ? nothing : _ucte_tap_model(t, reg, rows, zbase, messages)
    reg === nothing && rows !== nothing && push!(messages, "notice: transformer $(label) has a ##TT table but no regulation in ##R, table ignored")
    r_ohm = built === nothing ? t.r_ohm : built.r_ohm
    r_pu, x_pu, b_pu, g_pu = toPU_RXBG(r = r_ohm, x = x, g = t.g_us * 1e-6, b = t.b_us * 1e-6, v_kv = vn1, baseMVA = net.baseMVA)
    rated = t.i_max_a === nothing ? (t.s_mva > 0.0 ? t.s_mva : nothing) : sqrt(3.0) * vn1 * t.i_max_a / 1000.0
    st = _ucte_in_service(t.status) && t.status != 2 ? 1 : 0
    from = geNetBusIdx(net = net, busName = b2)
    to = geNetBusIdx(net = net, busName = b1)
    if built === nothing
      _addPIModelTrafo_by_idx!(net = net, from = from, to = to, r_pu = r_pu, x_pu = x_pu, b_pu = b_pu, g_pu = g_pu, status = st, ratedU = t.u2_kv, ratedS = rated, ratio = base_ratio, shift_deg = 0.0,
                               g_from_pu = 0.0, b_from_pu = 0.0, g_to_pu = g_pu, b_to_pu = b_pu)
    else
      _addPIModelTrafo_by_idx!(net = net, from = from, to = to, r_pu = r_pu, x_pu = x_pu, b_pu = b_pu, g_pu = g_pu, status = st, ratedU = t.u2_kv, ratedS = rated, ratio = base_ratio, shift_deg = 0.0,
                               g_from_pu = 0.0, b_from_pu = 0.0, g_to_pu = g_pu, b_to_pu = b_pu, taps = built.taps, phase_taps = built.phase_taps)
    end
    isempty(t.name) || (net.trafos[end].comp.cName = t.name)
  end
  ok, msg = validate!(net = net)
  ok || error(msg)
  return net
end

end # module UCTEImporter
