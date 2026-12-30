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

# file: src/adapters/scf/scf_export.jl
# purpose: Sparlectra Case Format (SCF) writer: serialize a Net into the
#          PGM-compatible case file (issue #342). The `data` section is a
#          valid power-grid-model input dataset in SI units; everything
#          Sparlectra adds lives under the namespaced `sparlectra` key.
#          Ids are assigned deterministically (component type, then name),
#          so rebuilding the same net produces byte-identical output.

# Format revision. Bumped whenever the written file changes shape or meaning,
# so a reader can refuse a file it does not understand instead of misreading
# it. "1.1" was the pre-release name of 1.0 and is read as 1.0, so the next
# revision is 1.2: the current sensors carry ampere (PGM's unit), and
# measurements.rows follows the measurement table (one row per value, table
# types and keys, kV/MW/MVAr/A/degrees; shunt-bay rows are rows of their
# own). Revisions 1.0 and 1.1 wrote the current 1000 times too large and the
# rows per sensor; the reader still accepts them (see _scf_current_divisor
# and _scf_read_measurements_v10!). 1.3 adds the optional block
# extra.<machine>.dynamics (DynamicData, #506); a 1.2 reader ignores unknown
# extra keys without a word and would drop it, so the revision moves. A 1.2
# file has no such block and reads unchanged. 1.3 also brings the unit
# declaration meta.units ("si", the default, or "pu") with the pu block
# extra.<branch or shunt>.pu; a 1.2 reader refuses a 1.3 file by its
# revision, so it never reads pu values as SI. 1.3 also carries the optional
# key `estimation` in sparlectra.tap_changer_models entries (the tap changer
# sets of the state estimation, 0.60.0). 1.4 adds the optional block
# sparlectra.layout and nothing else, so a file without that block is written
# as 1.3: Sparlectra 1.4.1 and older refuse a 1.4 file by its revision.
const SCF_FORMAT_VERSION = "1.4"
const SCF_FORMAT_VERSION_NO_LAYOUT = "1.3"

# The revision a file is written with. A case read from an older file keeps
# its revision (its rows have the shape of that revision); only a layout
# block lifts 1.2 and 1.3 to the current one.
function _scf_written_revision(revision::AbstractString, has_layout::Bool)::String
  has_layout && return revision in ("1.2", "1.3") ? SCF_FORMAT_VERSION : String(revision)
  return revision == SCF_FORMAT_VERSION ? SCF_FORMAT_VERSION_NO_LAYOUT : String(revision)
end

"""What `exportSCF(...; layout)` does with `net.layout`: `:embedded` writes the
`sparlectra.layout` block (default), `:none` leaves it out."""
const SCF_LAYOUT_MODES = [:embedded, :none]

# the sparlectra.layout block (SCF 1.4): the diagrams of net.layout with the
# ids of this file. An item whose element has no id here (a shunt the file
# does not write, for example) keeps its drawing as a wire.
function _scf_layout_block(net::Net, ids)::Dict{String,Any}
  L = net.layout
  idmap = Dict(:node => ids.node, :branch => ids.branch, :switch => ids.link, :unit => ids.prosumer, :shunt => ids.shunt, :transformer3w => ids.node)
  diagrams = Any[]
  for d in L.diagrams
    items = Any[]
    for it in d.items
      row = Dict{String,Any}("kind" => string(it.kind), "points" => [[x, y] for (x, y) in it.points])
      it.rotation == 0.0 || (row["rotation"] = it.rotation)
      id = it.index == 0 ? nothing : get(get(idmap, it.kind, Dict{Int,Int}()), it.index, nothing)
      legs = [get(ids.branch, b, nothing) for b in it.legs]
      if it.index != 0 && (id === nothing || any(isnothing, legs))
        row["kind"] = "wire"
      else
        id === nothing || (row["id"] = id)
        isempty(legs) || (row["legs"] = legs)
      end
      push!(items, row)
    end
    push!(diagrams, Dict{String,Any}("name" => d.name, "items" => items))
  end
  return Dict{String,Any}("layout_version" => 1, "orientation" => L.y_down ? "y_down" : "y_up", "diagrams" => diagrams)
end

# Configuration groups a case file may NOT carry: they describe the machine
# and the session, not the network. Logging and result-table shape, benchmark
# runs, parallelism, and the MATPOWER export are decided
# by the installation's configuration, so a delivered case cannot change how
# someone else's system reports, measures, or parallelizes.
const _SCF_NON_CASE_CONFIG_PREFIXES = ("output.", "benchmark.", "runtime.", "webui.", "matpower_export.")

"""
    scf_is_case_config_key(key) -> Bool

Whether a dotted configuration key describes the CASE (its model, import
conventions, solver, estimation, and short-circuit math) rather than the
installation. Only case-scope keys travel inside a case file; everything else
stays in the configuration file. The key must also be GUI-editable, which is
the same allowlist every other configuration surface uses.
"""
function scf_is_case_config_key(key::AbstractString)::Bool
  k = String(key)
  any(p -> startswith(k, p), _SCF_NON_CASE_CONFIG_PREFIXES) && return false
  return k in GUI_EDITABLE_CONFIG_KEYS
end
const SCF_PGM_VERSION = "1.0"

# id assignment order; a component's id is its position in this walk, so the
# file is stable against Dict iteration order and against rebuilds
const _SCF_ID_TYPE_ORDER = ("node", "line", "generic_branch", "link", "source", "sym_load", "sym_gen", "shunt", "voltage_regulator", "sym_voltage_sensor", "sym_power_sensor", "sym_current_sensor", "tap_changer", "transformer3w")

# A PGM `source` is a voltage source: it holds its node at u_ref. An external
# network injection is written as one only when it acts like that, i.e. it
# regulates its voltage or carries the reference. An unregulated injection
# with a fixed P/Q (a CGMES boundary or area equivalent: the MiniGrid's
# Gen_380/Gen_110 at P = 0) is a PQ injection and goes out as a `sym_gen`;
# its extra entry keeps the component type, so the reader rebuilds the
# external network injection, unregulated. As a source it came back
# regulated at 1.0 pu (0.039 pu off at its bus after the round trip) and a
# strict PGM file got one voltage source per such injection.
_scf_is_pgm_source(ps::ProSumer)::Bool = ps.comp.cTyp == ExternalNetworkInjection && (ps.isRegulated || ps.referencePri !== nothing)

## --- unit helpers ----------------------------------------------------------
## Sparlectra works in per-unit on net.baseMVA with kV bus bases; SCF is SI
## (V, W, var, VA, ohm, siemens, farad, A, rad) like PGM.

_scf_zbase(vn_kV::Float64, baseMVA::Float64) = (vn_kV * 1.0e3)^2 / (baseMVA * 1.0e6)
_scf_u_rated(vn_kV::Float64) = vn_kV * 1.0e3

"""
    _scf_branch_vn(net, branch) -> Float64

Voltage base of a branch's impedance in kV. Sparlectra stamps the tap on the
FROM side (`ui /= tap` in the Y-bus), so `r_pu`/`x_pu` are referenced to the
TO side, which is exactly PGM's `generic_branch` convention.
"""
function _scf_branch_vn(net::Net, branch::Branch)::Float64
  ti = Int(branch.toBus)
  (1 <= ti <= length(net.nodeVec)) && return getNodeVn(net.nodeVec[ti])
  return branch.comp.cVN
end

## --- deterministic ids -----------------------------------------------------

struct ScfIdMap
  node::Dict{Int,Int}          # bus index -> id
  branch::Dict{Int,Int}        # branch index -> id
  link::Dict{Int,Int}          # link index -> id
  prosumer::Dict{Int,Int}      # prosumer position -> id
  shunt::Dict{Int,Int}         # shunt position -> id
  regulator::Dict{Int,Int}     # prosumer position -> voltage_regulator id
  tap_changer::Dict{Int,Int}   # branch index -> tap_changer id
  transformer3w::Dict{Int,Int} # star bus index -> transformer3w group id
  names::Dict{Int,String}      # id -> reference name
end

_scf_prosumer_bus(ps::ProSumer)::Int = something(ps.comp.cFrom_bus, 0)

# a branch is a transformer when it carries a turns ratio; that is the same
# marker the solver and the auto power-flow feature extraction use
_scf_is_transformer(br::Branch)::Bool = br.ratio != 0.0

"""
    _scf_bus_name(net, i) -> String

The REFERENCE name of a bus: the `busDict` key. That is the name
measurements, controllers, scenarios, and reports resolve against, and
the name the reader has to restore. Since 0.50.0 `addBus!` gives the node
that name as its component name; a component name that differs (the
schematic "Bus_1_110" read from an older file) is kept separately in
`extra.component_name`.
"""
function _scf_bus_name(net::Net, i::Int)::String
  for (name, idx) in net.busDict
    idx == i && return String(name)
  end
  return getCompName(net.nodeVec[i].comp)
end

# The shunts that addShuntVoltageControl! created. Each belongs to its
# controller (shunt_idx): the controller entry rebuilds it on import, so
# writing it as a plain shunt as well put a second, fixed shunt on the bus
# with every round trip, and after a control run that row held the solved
# susceptance, which doubled the compensation.
_scf_controller_shunts(net::Net)::Set{Int} = Set{Int}(c.shunt_idx for c in _shunt_controllers(net))

"""
    scf_id_map(net; controller_shunts = false) -> ScfIdMap

Assign SCF ids deterministically: components are walked in a fixed type
order and, inside a type, in lexicographic name order (ties broken by the
internal index). Rebuilding the same net therefore produces the same ids and
the same file bytes.

A shunt owned by a shunt voltage controller gets no id and is not written:
the controller entry recreates it. `controller_shunts = true` (the strict
PGM writer, which drops the controllers) writes it as a plain shunt with its
present susceptance.
"""
function scf_id_map(net::Net; controller_shunts::Bool = false)::ScfIdMap
  next = 0
  nid = () -> (next += 1)
  names = Dict{Int,String}()
  nodes = Dict{Int,Int}()
  for i in sort(collect(eachindex(net.nodeVec)); by = i -> (_scf_bus_name(net, i), i))
    id = nid()
    nodes[i] = id
    names[id] = _scf_bus_name(net, i)
  end
  lines = Dict{Int,Int}()
  trafos = Dict{Int,Int}()
  lineidx = [i for i in eachindex(net.branchVec) if !_scf_is_transformer(net.branchVec[i])]
  trafoidx = [i for i in eachindex(net.branchVec) if _scf_is_transformer(net.branchVec[i])]
  for i in sort(lineidx; by = i -> (getCompName(net.branchVec[i].comp), i))
    id = nid()
    lines[i] = id
    names[id] = getCompName(net.branchVec[i].comp)
  end
  for i in sort(trafoidx; by = i -> (getCompName(net.branchVec[i].comp), i))
    id = nid()
    trafos[i] = id
    names[id] = getCompName(net.branchVec[i].comp)
  end
  branch = merge(lines, trafos)
  links = Dict{Int,Int}()
  for i in sort(collect(eachindex(net.linkVec)); by = i -> (net.linkVec[i].cName, i))
    id = nid()
    links[i] = id
    names[id] = net.linkVec[i].cName
  end
  # prosumers split into sources (external network injection at the slack),
  # generators, and loads; the type walk keeps ids stable per class
  srcidx = [i for i in eachindex(net.prosumpsVec) if _scf_is_pgm_source(net.prosumpsVec[i])]
  genidx = [i for i in eachindex(net.prosumpsVec) if isGenerator(net.prosumpsVec[i]) && !(i in srcidx)]
  loadidx = [i for i in eachindex(net.prosumpsVec) if !isGenerator(net.prosumpsVec[i]) && !(i in srcidx)]
  prosumer = Dict{Int,Int}()
  for group in (srcidx, loadidx, genidx)
    for i in sort(group; by = i -> (getCompName(net.prosumpsVec[i].comp), i))
      id = nid()
      prosumer[i] = id
      names[id] = getCompName(net.prosumpsVec[i].comp)
    end
  end
  shunts = Dict{Int,Int}()
  owned = controller_shunts ? Set{Int}() : _scf_controller_shunts(net)
  for i in sort([i for i in eachindex(net.shuntVec) if !(i in owned)]; by = i -> (getCompName(net.shuntVec[i].comp), i))
    id = nid()
    shunts[i] = id
    names[id] = getCompName(net.shuntVec[i].comp)
  end
  # voltage regulators: one per PV-controlling generator
  regulators = Dict{Int,Int}()
  for i in sort(genidx; by = i -> (getCompName(net.prosumpsVec[i].comp), i))
    ps = net.prosumpsVec[i]
    _scf_is_pv_generator(net, ps) || continue
    id = nid()
    regulators[i] = id
    names[id] = string("VR_", getCompName(ps.comp))
  end
  # tap changers: one per branch with a declared changer
  taps = Dict{Int,Int}()
  for i in sort(trafoidx; by = i -> (getCompName(net.branchVec[i].comp), i))
    br = net.branchVec[i]
    (br.has_ratio_tap || br.has_phase_tap) || continue
    id = nid()
    taps[i] = id
    names[id] = string("TC_", getCompName(br.comp))
  end
  # three-winding groups: one id per star node (an auxiliary node with
  # exactly three incident branches, i.e. the star point of the equivalent)
  t3w = Dict{Int,Int}()
  for i in sort(collect(eachindex(net.nodeVec)); by = i -> (getCompName(net.nodeVec[i].comp), i))
    _scf_is_aux_node(net, i) || continue
    count(k -> Int(net.branchVec[k].fromBus) == i || Int(net.branchVec[k].toBus) == i, eachindex(net.branchVec)) == 3 || continue
    id = nid()
    t3w[i] = id
    names[id] = string("T3W_", _scf_bus_name(net, i))
  end
  return ScfIdMap(nodes, branch, links, prosumer, shunts, regulators, taps, t3w, names)
end

# a generator counts as PV-controlling when its bus is a PV node
function _scf_is_pv_generator(net::Net, ps::ProSumer)::Bool
  bus = _scf_prosumer_bus(ps)
  (1 <= bus <= length(net.nodeVec)) || return false
  return getNodeType(net.nodeVec[bus]) == PV
end

## --- data section (the PGM subset) -----------------------------------------

function _scf_nodes(net::Net, ids::ScfIdMap)
  rows = Vector{Any}()
  for i in eachindex(net.nodeVec)
    nd = net.nodeVec[i]
    push!(rows, Dict{String,Any}("id" => ids.node[i], "u_rated" => _scf_u_rated(getNodeVn(nd))))
  end
  sort!(rows; by = r -> r["id"])
  return rows
end

"""
    _scf_stable(pu, to_si, to_pu) -> Float64

Return the SI number to WRITE for the per-unit value `pu`: the one that the
reader turns back into exactly `pu`. `to_si` is this writer's conversion,
`to_pu` the reader's.

Unit conversion is not exactly invertible in floating point, and the naive
value cost both guarantees at once: the re-read network differed in the last
bit (so the Y-bus was not bit-identical), and the next export wrote that
neighbour, so a file could drift on EVERY cycle instead of being a fixed
point (seen on case14/case118/case300). Checking the two neighbouring
floats finds an exact preimage in practice; if none exists, the value that
maps to itself keeps at least the byte-identical round trip. The correction
is at most one ulp.
"""
function _scf_stable(pu::Float64, to_si, to_pu)::Float64
  si = to_si(pu)
  to_pu(si) == pu && return si
  for candidate in (nextfloat(si), prevfloat(si))
    to_pu(candidate) == pu && return candidate
  end
  for _ in 1:3
    next = to_si(to_pu(si))
    next == si && return si
    si = next
  end
  # No exact preimage anywhere near: then the value must at least be a FIXED
  # POINT of write-read-write, or the file drifts by one ulp on every cycle
  # (measured on case1354pegase, transformer b1). The per-unit value can move
  # by one ulp here, which is the documented tolerance; the file cannot.
  for candidate in (si, nextfloat(si), prevfloat(si))
    to_si(to_pu(candidate)) == candidate && return candidate
  end
  return si
end

"""
    _scf_stable_step(pos, base, step) -> Int

The band position to WRITE. The reader rebuilds the ratio edge as
`base / (1 + pos * step)`, and a second export derives the position from that
edge again. Rounding can land on the other side of a tie there, so the file
would not be a fixed point (measured on case13659pegase: 6674 branches moved
their band edge by one step on re-export). Pick the neighbour that reproduces
itself; the ratio edge stays within the documented one-step snap either way.
"""
function _scf_stable_step(pos::Int, base::Float64, step::Float64)::Int
  step > 0.0 || return pos
  reproduces(p) = begin
    edge = base / (1.0 + p * step)
    edge == 0.0 && return false
    return Int(round((base / edge - 1.0) / step, RoundNearestTiesAway)) == p
  end
  reproduces(pos) && return pos
  for candidate in (pos - 1, pos + 1)
    reproduces(candidate) && return candidate
  end
  return pos
end

function _scf_lines(net::Net, ids::ScfIdMap, f_nom::Float64)
  rows = Vector{Any}()
  w_nom = 2.0 * pi * f_nom
  for i in eachindex(net.branchVec)
    br = net.branchVec[i]
    _scf_is_transformer(br) && continue
    zb = _scf_zbase(_scf_branch_vn(net, br), net.baseMVA)
    # divide by the base rather than multiply by its reciprocal: one rounding
    # less, and the written value is a fixed point of the read/write cycle
    b_s = br.b_pu / zb
    g_s = br.g_pu / zb
    row = Dict{String,Any}(
      "id" => ids.branch[i],
      "from_node" => ids.node[Int(br.fromBus)],
      "to_node" => ids.node[Int(br.toBus)],
      "from_status" => br.from_status,
      "to_status" => br.to_status,
      # base (physical) impedance, never a FACTS-compensated operating point;
      # each value is the fixed point of the reader's conversion (see _scf_stable)
      "r1" => _scf_stable(br.r_base_pu, v -> v * zb, v -> v / zb),
      "x1" => _scf_stable(br.x_base_pu, v -> v * zb, v -> v / zb),
      "c1" => _scf_stable(br.b_pu, v -> (v / zb) / w_nom, v -> (v * w_nom) * zb),
      "tan1" => b_s == 0.0 ? 0.0 : g_s / b_s,
    )
    # tan1 = g/b cannot carry a conductance without capacitance; the
    # direct field keeps it (the reader prefers g1 when present)
    b_s == 0.0 && g_s != 0.0 && (row["g1"] = _scf_stable(br.g_pu, v -> v / zb, v -> v * zb))
    # an unlimited rating (MATPOWER rateA = 0 arrives as Inf) has no PGM
    # representation: no i_n IS the statement "no limit"
    if br.sn_MVA !== nothing && br.sn_MVA > 0.0 && isfinite(br.sn_MVA)
      row["i_n"] = br.sn_MVA * 1.0e6 / (sqrt(3.0) * _scf_u_rated(_scf_branch_vn(net, br)))
    end
    push!(rows, row)
  end
  sort!(rows; by = r -> r["id"])
  return rows
end

function _scf_generic_branches(net::Net, ids::ScfIdMap)
  rows = Vector{Any}()
  for i in eachindex(net.branchVec)
    br = net.branchVec[i]
    _scf_is_transformer(br) || continue
    zb = _scf_zbase(_scf_branch_vn(net, br), net.baseMVA)
    # LIVE tap position: k and theta describe the branch as it computes,
    # the nameplate detail lives in sparlectra.components.tap_changer
    t = calcBranchRatio(br)
    row = Dict{String,Any}(
      "id" => ids.branch[i],
      "from_node" => ids.node[Int(br.fromBus)],
      "to_node" => ids.node[Int(br.toBus)],
      "from_status" => br.from_status,
      "to_status" => br.to_status,
      "r1" => _scf_stable(br.r_base_pu, v -> v * zb, v -> v / zb),
      "x1" => _scf_stable(br.x_base_pu, v -> v * zb, v -> v / zb),
      "g1" => _scf_stable(br.g_pu, v -> v / zb, v -> v * zb),
      "b1" => _scf_stable(br.b_pu, v -> v / zb, v -> v * zb),
      "k" => abs(t),
      "theta" => angle(t),
    )
    # same as i_n on a line: an unlimited rating is expressed by the ABSENCE
    # of sn here, and the namespaced meta keeps the distinction
    (br.sn_MVA === nothing || !isfinite(br.sn_MVA)) || (row["sn"] = br.sn_MVA * 1.0e6)
    push!(rows, row)
  end
  sort!(rows; by = r -> r["id"])
  return rows
end

function _scf_links(net::Net, ids::ScfIdMap)
  rows = Vector{Any}()
  for i in eachindex(net.linkVec)
    lk = net.linkVec[i]
    push!(rows, Dict{String,Any}("id" => ids.link[i], "from_node" => ids.node[lk.fromBus], "to_node" => ids.node[lk.toBus], "from_status" => lk.status, "to_status" => lk.status))
  end
  sort!(rows; by = r -> r["id"])
  return rows
end

"""
    _scf_cgmes_mrids(net) -> (buses, branches, links)

Resolve the CGMES mRIDs of a delivery-sourced net by their structural keys
(`TN|<bus>`, `ACL|<a>|<b>|<k>`, `PT|<a>|<b>|<k>`, `EQB|<a>|<b>|<k>`, `EQBT|<a>|<b>|<k>`, `SW|...`), so `external_id`
carries the source-system identity instead of the internal component id.
Empty dictionaries on nets from other formats.
"""
function _scf_cgmes_mrids(net::Net)
  buses = Dict{Int,String}()
  branches = Dict{Int,String}()
  links = Dict{Int,String}()
  isempty(net.cgmes_ids) && return buses, branches, links
  nby = Dict{Int,String}(idx => name for (name, idx) in net.busDict)
  for i in eachindex(net.nodeVec)
    name = get(nby, i, "")
    isempty(name) && continue
    m = get(net.cgmes_ids, cgmesKeyTopologicalNode(name), "")
    isempty(m) || (buses[i] = m)
  end
  # parallel index per bus pair, counted the same way the importer did
  cline = Dict{Tuple{String,String},Int}()
  ctrafo = Dict{Tuple{String,String},Int}()
  for (k, br) in enumerate(net.branchVec)
    a = get(nby, Int(br.fromBus), "")
    b = get(nby, Int(br.toBus), "")
    (isempty(a) || isempty(b)) && continue
    # an EquivalentBranch shares the counter of its branch kind
    if _scf_is_transformer(br)
      kk = cgmesNextParallelIndex!(ctrafo, a, b)
      m = get(net.cgmes_ids, cgmesKeyPowerTransformer(a, b, kk), "")
      isempty(m) && (m = get(net.cgmes_ids, cgmesKeyEquivalentBranchTransformer(a, b, kk), ""))
    else
      kk = cgmesNextParallelIndex!(cline, a, b)
      m = get(net.cgmes_ids, cgmesKeyACLineSegment(a, b, kk), "")
      isempty(m) && (m = get(net.cgmes_ids, cgmesKeyEquivalentBranch(a, b, kk), ""))
    end
    isempty(m) || (branches[k] = m)
  end
  return buses, branches, links
end

"""
    _scf_sc_sources(net, ids) -> Vector

Short-circuit source data (IEC 60909 feeders and machines) as a
`sparlectra.components.sc_source` list. The data is stored on the net by the
CGMES importer and by `addExternalGrid!`; PGM's `source` component carries
only `sk`/`rx_ratio`, so the full set travels here and stays lossless.
"""
function _scf_sc_sources(net::Net, ids::ScfIdMap)
  rows = Vector{Any}()
  sc = net.sc_sources
  sc === nothing && return rows
  nby = Dict{String,Int}(name => idx for (name, idx) in net.busDict)
  for (kind, entries) in (("external_network_injection", sc.external_network_injections), ("synchronous_machine", sc.synchronous_machines), ("asynchronous_machine", sc.asynchronous_machines), ("equivalent_injection", sc.equivalent_injections))
    for e in entries
      # a record the importer added for a unit without source data is not
      # part of the file
      (hasproperty(e, :declared) && e.declared === false) && continue
      row = Dict{String,Any}("kind" => kind)
      # empty fields are written as null rather than dropped: the consumer
      # reads a source record by field, so a record that comes back short a
      # field would fail the run. Writing null keeps the record SHAPE in the
      # file, and the field vocabulary stays in one place (the record itself).
      for key in propertynames(e)
        v = getproperty(e, key)
        v isa AbstractDict && continue
        row[String(key)] = v isa Symbol ? String(v) : scf_infinity_sentinel(v)
      end
      # resolve the bus name onto the file's node id where possible
      bname = get(row, "bus", nothing)
      if bname isa AbstractString
        bidx = get(nby, String(bname), nothing)
        bidx === nothing || (row["node"] = ids.node[bidx])
      end
      push!(rows, row)
    end
  end
  sort!(rows; by = r -> (String(r["kind"]), string(get(r, "node", 0)), string(get(r, "mrid", ""))))
  return rows
end

# The feeder record of a bus, as the (sk in VA, R/X) pair a PGM `source`
# states. Sparlectra keeps this in the short-circuit source data, which both
# the CGMES import and addExternalGrid! fill. A network injection record
# states the initial short-circuit current; an EquivalentInjection record
# (a CGMES EquivalentInjection imported as source, or the slack on an
# X-node) states its internal impedance r + jx in ohm, and then
# sk = Un^2 / |r + jx| and R/X = r / x. The short circuit stamps that record
# itself; the file only states it on the source as well.
function _scf_feeder_for_bus(net::Net, busIdx::Int)
  sc = net.sc_sources
  sc === nothing && return nothing
  names = Dict{Int,String}(idx => n for (n, idx) in net.busDict)
  bus = get(names, busIdx, nothing)
  bus === nothing && return nothing
  vn = getNodeVn(net.nodeVec[busIdx])
  for f in sc.external_network_injections
    (f.bus !== nothing && String(f.bus) == bus) || continue
    ik = f.maxInitialSymShCCurrent_A
    (ik === nothing || !isfinite(Float64(ik)) || Float64(ik) <= 0.0) && continue
    rx = f.maxR1ToX1Ratio
    z01 = f.maxZ0ToZ1Ratio
    return (sk_va = sqrt(3.0) * vn * 1.0e3 * Float64(ik), rx = (rx === nothing || !isfinite(Float64(rx))) ? 0.1 : Float64(rx), z01 = z01 === nothing ? nothing : Float64(z01))
  end
  for e in sc.equivalent_injections
    (e.bus !== nothing && String(e.bus) == bus) || continue
    f = _ei_record_sk_rx(e, vn)
    f === nothing && continue
    return (sk_va = f.sk_MVA * 1.0e6, rx = f.rx, z01 = nothing)
  end
  return nothing
end

# The sym_gen row of a generator (PGM type 0, set points in W and var) and the
# voltage_regulator row of its voltage control. One builder for the regular
# generators and for the external network injections the strict export
# demotes from source to generator.
function _scf_sym_gen_row(ps::ProSumer, id, node)::Dict{String,Any}
  p_w = (ps.pVal === nothing ? 0.0 : ps.pVal) * 1.0e6
  q_var = (ps.qVal === nothing ? 0.0 : ps.qVal) * 1.0e6
  return Dict{String,Any}("id" => id, "node" => node, "status" => 1, "type" => 0, "p_specified" => p_w, "q_specified" => q_var)
end

function _scf_regulator_row(ps::ProSumer, rid, regulated_id)::Dict{String,Any}
  row = Dict{String,Any}("id" => rid, "regulated_object" => regulated_id, "status" => 1, "u_ref" => ps.vm_pu === nothing ? 1.0 : ps.vm_pu)
  # An unlimited Q band is normal (a generator without Q limits, common in
  # the pegase cases) and arrives as +-Inf. JSON cannot carry that, and the
  # dataset says "no limit" by ABSENCE, which is exactly how the reader takes
  # a missing key. Writing it would abort the export.
  (ps.minQ === nothing || !isfinite(ps.minQ)) || (row["q_min"] = ps.minQ * 1.0e6)
  (ps.maxQ === nothing || !isfinite(ps.maxQ)) || (row["q_max"] = ps.maxQ * 1.0e6)
  return row
end

function _scf_appliances(net::Net, ids::ScfIdMap)
  sources = Vector{Any}()
  loads = Vector{Any}()
  gens = Vector{Any}()
  regs = Vector{Any}()
  for i in eachindex(net.prosumpsVec)
    ps = net.prosumpsVec[i]
    bus = _scf_prosumer_bus(ps)
    id = ids.prosumer[i]
    node = get(ids.node, bus, nothing)
    node === nothing && continue
    p_w = (ps.pVal === nothing ? 0.0 : ps.pVal) * 1.0e6
    q_var = (ps.qVal === nothing ? 0.0 : ps.qVal) * 1.0e6
    # PGM's `source` IS the external network injection that holds a voltage,
    # so the COMPONENT type and the regulation decide (proSumptionType only
    # says Injection or Consumption; see _scf_is_pgm_source)
    if _scf_is_pgm_source(ps)
      row = Dict{String,Any}("id" => id, "node" => node, "status" => 1, "u_ref" => ps.vm_pu === nothing ? 1.0 : ps.vm_pu)
      # the radian value that reads back to the same degrees: a source at a
      # nonzero angle (a CGMES slack at its SV angle) would otherwise move by
      # one ulp per write-read cycle and the file would not be a fixed point
      ps.va_deg === nothing || (row["u_ref_angle"] = _scf_stable(ps.va_deg, deg2rad, rad2deg))
      # PGM's source is a voltage source BEHIND its impedance, so a complete
      # source states sk and rx_ratio. The values are the feeder's own
      # short-circuit data, which is where Sparlectra keeps them.
      feeder = _scf_feeder_for_bus(net, bus)
      if feeder !== nothing
        row["sk"] = feeder.sk_va
        row["rx_ratio"] = feeder.rx
        feeder.z01 === nothing || (row["z01_ratio"] = feeder.z01)
      end
      push!(sources, row)
    elseif isGenerator(ps)
      push!(gens, _scf_sym_gen_row(ps, id, node))
      rid = get(ids.regulator, i, nothing)
      rid === nothing || push!(regs, _scf_regulator_row(ps, rid, id))
    else
      push!(loads, Dict{String,Any}("id" => id, "node" => node, "status" => 1, "type" => 0, "p_specified" => p_w, "q_specified" => q_var))
    end
  end
  for v in (sources, loads, gens, regs)
    sort!(v; by = r -> r["id"])
  end
  return sources, loads, gens, regs
end

# the state fields of one shunt that deviate from the defaults (status 1,
# model Y, not estimated); shared by the shunt_state rows and the shunt of a
# shunt voltage controller, which travels in its controller entry
function _scf_shunt_state_fields(sh::Shunt)::Dict{String,Any}
  d = Dict{String,Any}()
  sh.status == 1 || (d["status"] = sh.status)
  sh.model === :Y || (d["model"] = String(Symbol(sh.model)))
  sh.estimate && (d["estimate"] = true)
  return d
end

"""
    _scf_shunt_state(net, ids) -> Vector

Per-shunt state that PGM's `shunt` (g1/b1 only) has no slot for: whether the
shunt is in service, which model it uses (a voltage-dependent injection is
NOT an admittance), and whether its susceptance is released as a
state-estimation state. Only shunts that deviate from the defaults produce a
row, so an ordinary case file stays free of noise.
"""
function _scf_shunt_state(net::Net, ids::ScfIdMap)
  rows = Vector{Any}()
  for i in sort!(collect(keys(ids.shunt)))
    fields = _scf_shunt_state_fields(net.shuntVec[i])
    isempty(fields) && continue
    fields["shunt"] = ids.shunt[i]
    push!(rows, fields)
  end
  sort!(rows; by = r -> r["shunt"])
  return rows
end

"""
    _scf_faults(net, ids, buses) -> Vector

The buses a short-circuit study evaluates, in PGM's own `fault` vocabulary
(`fault_object`, `fault_type`, `r_f`/`x_f`). Sparlectra computes the
balanced three-phase bolted fault, so the rows state exactly that; the block
is only written when a study names buses, and it is the PGM-readable twin of
`short_circuit.buses`.
"""
function _scf_faults(net::Net, ids::ScfIdMap, buses)
  rows = Vector{Any}()
  known = Set(values(ids.node))
  for b in buses
    # a study block addresses buses by NODE ID (the file's own vocabulary); a
    # bus name is accepted too and resolved through the network
    node = if b isa Integer
      Int(b) in known || throw(ArgumentError("exportSCF: fault bus id $(b) is not a node of this network."))
      Int(b)
    else
      idx = get(net.busDict, String(b), nothing)
      idx === nothing && throw(ArgumentError("exportSCF: unknown fault bus $(repr(b))."))
      ids.node[idx]
    end
    push!(rows, Dict{String,Any}("id" => 0, "fault_object" => node, "status" => 1, "fault_type" => "three_phase", "r_f" => 0.0, "x_f" => 0.0))
  end
  return rows
end

function _scf_shunts(net::Net, ids::ScfIdMap)
  rows = Vector{Any}()
  # only the shunts the id map names (controller-owned ones are left out)
  for i in sort!(collect(keys(ids.shunt)))
    sh = net.shuntVec[i]
    zb_sh = _scf_zbase(sh.vn_kV, net.baseMVA)
    # The reader's arithmetic is not `si * zb`: it forms the shunt draw in
    # MW/MVar and `addShunt!` divides by baseMVA again. Multiplying and
    # dividing by the same base is not the identity in floating point, so
    # stabilizing against the short formula optimized the wrong function and
    # the file drifted by one ulp per cycle (case1354pegase shunts).
    to_pu = v -> (v * zb_sh * net.baseMVA) / net.baseMVA
    push!(rows, Dict{String,Any}("id" => ids.shunt[i], "node" => ids.node[sh.busIdx], "status" => 1, "g1" => _scf_stable(real(sh.y_pu_shunt), v -> v / zb_sh, to_pu), "b1" => _scf_stable(imag(sh.y_pu_shunt), v -> v / zb_sh, to_pu)))
  end
  sort!(rows; by = r -> r["id"])
  return rows
end

## --- measurements ----------------------------------------------------------
## PGM sensors carry value and sigma in SI for a PGM reader. The Sparlectra
## rows behind them are listed under sparlectra.measurements.rows with the
## semantics of the measurement table (src/stateestimation/measurement_table.jl):
## one entry per measured value in the order of the measurement vector,
## table types (U, P, Q, I, Ia, Va), a node or terminal key, and value and
## sigma in the units of the table (kV, MW, MVAr, A, degrees), no per-unit
## base. The round trip stays lossless.

# U (value or sigma, pu of the bus) as the kV number of the table: a Float64
# where that divides back to `pu`, else the longer decimal of
# _measurement_table_kv_text as ScfDecimalText, which the JSON writer
# prints as it is and the reader divides from its text at 256 bits, as the
# measurement table does. `vn` is the kV value the reader divides by,
# u_rated / 1e3 of the file.
function _scf_kv_number(pu::Float64, vn::Float64)
  t = _measurement_table_kv_text(pu, vn)
  _measurement_table_digits(t) <= 17 && return parse(Float64, t)
  return ScfDecimalText(t, parse(Float64, t))
end

# The table type of a measurement row in the SCF block
function _scf_table_type(m)::String
  m.typ == VmMeas && return "U"
  m.typ == VaMeas && return "Va"
  (m.typ == PinjMeas || m.typ == PflowMeas) && return "P"
  (m.typ == QinjMeas || m.typ == QflowMeas || m.typ == ShuntQMeas) && return "Q"
  m.typ == ImagMeas && return "I"
  m.typ == IaMeas && return "Ia"
  throw(ArgumentError("SCF export: measurement type $(m.typ) has no table type"))
end

# what the reader reconstructs from the SI value of a sensor; used to decide
# whether the exact internal value has to be recorded alongside it
function _scf_roundtrip_value(m, net::Net)::Float64
  if m.typ == VmMeas
    bus = m.busIdx
    bus === nothing && return m.value
    # the reader rebuilds its voltage base from the file's u_rated
    # (u_rated / 1e3 * 1e3), which is a different rounding path than ours
    u = _scf_u_rated(getNodeVn(net.nodeVec[bus]))
    return (m.value * u) / u
  elseif m.typ == VaMeas || m.typ == IaMeas
    return rad2deg(deg2rad(m.value))
  elseif m.typ == ImagMeas
    # ampere in the file and inside, written unchanged
    return m.value
  else
    return (m.value * 1.0e6) / 1.0e6
  end
end

function _scf_sensors(net::Net, ids::ScfIdMap, next_id::Ref{Int})
  volt = Vector{Any}()
  power = Vector{Any}()
  current = Vector{Any}()
  rows = Vector{Any}()
  meas = net.measurements
  isempty(meas) && return volt, power, current, rows
  # The groups below hold POSITIONS in the measurement vector, not the rows:
  # the WLS objective sums in that order, so restoring it is what makes an SE
  # round trip bit-identical. A lookup by id gave two rows with the same
  # default id (two readings at one bus) the same position, and the reader
  # reordered them.
  newid = () -> (next_id[] += 1)
  # Group by measured location so P/Q and Vm/Va become one PGM sensor. A
  # location can carry the quantity MORE than once (redundant transducers are
  # normal in telemetry), so every group holds a list and the n-th reading at
  # a location becomes its own PGM sensor - PGM allows several sensors on one
  # measured object. Keying by location alone silently dropped every reading
  # but the last.
  vm = Dict{Int,Vector{Int}}()
  va = Dict{Int,Vector{Int}}()
  pinj = Dict{Int,Vector{Int}}()
  qinj = Dict{Int,Vector{Int}}()
  pflow = Dict{Tuple{Int,Symbol},Vector{Int}}()
  qflow = Dict{Tuple{Int,Symbol},Vector{Int}}()
  imag_ = Dict{Tuple{Int,Symbol},Vector{Int}}()
  iang = Dict{Tuple{Int,Symbol},Vector{Int}}()
  add!(d, key, pos) = push!(get!(() -> Int[], d, key), pos)
  # readings at one location, in the order the measurement vector holds them
  nocc(d, key) = length(get(d, key, ()))
  at(d, key, i) = (v = get(d, key, nothing); v === nothing || i > length(v) ? nothing : v[i])
  row_at(pos) = pos === nothing ? nothing : meas[pos]
  # position -> PGM sensor id, and position -> node of a shunt-bay row
  sensor_of = Dict{Int,Int}()
  bay_node = Dict{Int,Int}()
  for (pos, m) in enumerate(meas)
    if m.typ == VmMeas && m.busIdx !== nothing
      add!(vm, m.busIdx, pos)
    elseif m.typ == VaMeas && m.busIdx !== nothing
      add!(va, m.busIdx, pos)
    elseif m.typ == PinjMeas && m.busIdx !== nothing
      add!(pinj, m.busIdx, pos)
    elseif m.typ == QinjMeas && m.busIdx !== nothing
      add!(qinj, m.busIdx, pos)
    elseif m.typ == PflowMeas && m.branchIdx !== nothing
      add!(pflow, (m.branchIdx, m.direction), pos)
    elseif m.typ == QflowMeas && m.branchIdx !== nothing
      add!(qflow, (m.branchIdx, m.direction), pos)
    elseif m.typ == ImagMeas && m.branchIdx !== nothing
      add!(imag_, (m.branchIdx, m.direction), pos)
    elseif m.typ == IaMeas && m.branchIdx !== nothing
      add!(iang, (m.branchIdx, m.direction), pos)
    elseif m.branchIdx === nothing && m.busIdx !== nothing && (m.typ == ShuntQMeas || m.typ == ImagMeas || m.typ == IaMeas)
      # Shunt-bay rows (bus referenced: the shunt Q is the sum over the
      # shunts of the bus). PGM has no current sensor on a shunt, and its
      # shunt power sensor would need the bus mapped to one shunt object and
      # a sign convention, so these rows have no PGM sensor; their row in
      # the namespaced block carries the value.
      node = get(ids.node, m.busIdx, nothing)
      node === nothing || (bay_node[pos] = node)
    end
    # anything else (a link flow, a row without a location) gets no row and
    # is named after the rows are built
  end
  # PGM carries ONE sigma per sensor in SI, which cannot hold two different
  # row sigmas (P and Q) exactly; the row of each measurement carries its own
  # sigma, so a round trip is exact. The weight is derived from sigma and is
  # never written.
  rowrec(sensor_id, positions::Int...) = begin
    for p in positions
      sensor_of[p] = sensor_id
    end
    return nothing
  end
  # voltage sensors (Vm always, Va when the bus carries a PMU angle)
  for bus in sort!(collect(keys(vm)))
    node = get(ids.node, bus, nothing)
    node === nothing && continue
    u_base = _scf_u_rated(getNodeVn(net.nodeVec[bus]))
    for k = 1:nocc(vm, bus)
      mpos = vm[bus][k]
      m = meas[mpos]
      sid = newid()
      row = Dict{String,Any}("id" => sid, "measured_object" => node, "u_measured" => m.value * u_base, "u_sigma" => m.sigma * u_base)
      apos = at(va, bus, k)
      if apos === nothing
        rowrec(sid, mpos)
      else
        row["u_angle_measured"] = deg2rad(meas[apos].value)
        rowrec(sid, mpos, apos)
      end
      push!(volt, row)
    end
  end
  for bus in sort!(collect(keys(va)))
    node = get(ids.node, bus, nothing)
    node === nothing && continue
    # angle readings that no magnitude sensor at this bus took along
    for k = (nocc(vm, bus) + 1):nocc(va, bus)
      apos = va[bus][k]
      sid = newid()
      push!(volt, Dict{String,Any}("id" => sid, "measured_object" => node, "u_measured" => nothing, "u_angle_measured" => deg2rad(meas[apos].value), "u_sigma" => nothing))
      rowrec(sid, apos)
    end
  end
  # injection power sensors
  for bus in sort!(unique(vcat(collect(keys(pinj)), collect(keys(qinj)))))
    node = get(ids.node, bus, nothing)
    node === nothing && continue
    for k = 1:max(nocc(pinj, bus), nocc(qinj, bus))
      ppos = at(pinj, bus, k)
      qpos = at(qinj, bus, k)
      p = row_at(ppos)
      q = row_at(qpos)
      sid = newid()
      row = Dict{String,Any}(
        "id" => sid,
        "measured_object" => node,
        "measured_terminal_type" => "node",
        "p_measured" => p === nothing ? nothing : p.value * 1.0e6,
        "q_measured" => q === nothing ? nothing : q.value * 1.0e6,
        "power_sigma" => (p === nothing ? q.sigma : p.sigma) * 1.0e6,
      )
      # PGM carries one sigma per sensor; when P and Q differ it also accepts
      # the individual ones, so a PGM reader sees the same weighting we do
      if p !== nothing && q !== nothing && p.sigma != q.sigma
        row["p_sigma"] = p.sigma * 1.0e6
        row["q_sigma"] = q.sigma * 1.0e6
      end
      push!(power, row)
      rowrec(sid, Int[x for x in (ppos, qpos) if x !== nothing]...)
    end
  end
  # branch flow power sensors
  for key in sort!(unique(vcat(collect(keys(pflow)), collect(keys(qflow)))); by = k -> (k[1], String(k[2])))
    bidx, dir = key
    bid = get(ids.branch, bidx, nothing)
    bid === nothing && continue
    for k = 1:max(nocc(pflow, key), nocc(qflow, key))
      ppos = at(pflow, key, k)
      qpos = at(qflow, key, k)
      p = row_at(ppos)
      q = row_at(qpos)
      sid = newid()
      frow = Dict{String,Any}(
        "id" => sid,
        "measured_object" => bid,
        "measured_terminal_type" => dir == :to ? "branch_to" : "branch_from",
        "p_measured" => p === nothing ? nothing : p.value * 1.0e6,
        "q_measured" => q === nothing ? nothing : q.value * 1.0e6,
        "power_sigma" => (p === nothing ? q.sigma : p.sigma) * 1.0e6,
      )
      if p !== nothing && q !== nothing && p.sigma != q.sigma
        frow["p_sigma"] = p.sigma * 1.0e6
        frow["q_sigma"] = q.sigma * 1.0e6
      end
      push!(power, frow)
      rowrec(sid, Int[x for x in (ppos, qpos) if x !== nothing]...)
    end
  end
  # current sensors (magnitude in A, as PGM expects and as the estimator
  # holds it; angle in degrees internally, radians in the file)
  for key in sort!(unique(vcat(collect(keys(imag_)), collect(keys(iang)))); by = k -> (k[1], String(k[2])))
    bidx, dir = key
    bid = get(ids.branch, bidx, nothing)
    bid === nothing && continue
    for k = 1:max(nocc(imag_, key), nocc(iang, key))
      ipos = at(imag_, key, k)
      apos = at(iang, key, k)
      im_ = row_at(ipos)
      ia = row_at(apos)
      sid = newid()
      row = Dict{String,Any}(
        "id" => sid,
        "measured_object" => bid,
        "measured_terminal_type" => dir == :to ? "branch_to" : "branch_from",
        "angle_measurement_type" => "global_angle",
        "i_measured" => im_ === nothing ? nothing : im_.value,
        "i_sigma" => im_ === nothing ? nothing : im_.sigma,
      )
      if ia !== nothing
        row["i_angle_measured"] = deg2rad(ia.value)
        row["i_angle_sigma"] = deg2rad(ia.sigma)
      end
      push!(current, row)
      rowrec(sid, Int[x for x in (ipos, apos) if x !== nothing]...)
    end
  end
  for v in (volt, power, current)
    sort!(v; by = r -> r["id"])
  end
  # One row per measurement, in the order of the measurement vector: the
  # WLS objective sums in that order, so the file order is part of the
  # numerical identity of an SE run (the table keeps file order the same way).
  for (pos, m) in enumerate(meas)
    sensor = get(sensor_of, pos, nothing)
    node = get(bay_node, pos, nothing)
    sensor === nothing && node === nothing && continue
    row = Dict{String,Any}("type" => _scf_table_type(m))
    # the id only where it is not the default id of its location, which the
    # reader restores (SCF writes no field equal to its documented default)
    rdir = m.branchIdx === nothing ? :none : (m.direction == :to ? :to : :from)
    m.id == _default_measurement_id(m.typ; busIdx = m.busIdx, branchIdx = m.branchIdx, direction = rdir) || (row["id"] = m.id)
    if node !== nothing
      row["terminal"] = Dict{String,Any}("shunt_bay" => node)
    elseif m.branchIdx !== nothing
      row["terminal"] = Dict{String,Any}("branch" => ids.branch[m.branchIdx], "side" => m.direction == :to ? "to" : "from")
    else
      row["node"] = ids.node[m.busIdx]
    end
    sensor === nothing || (row["sensor"] = sensor)
    # U in kV on the u_rated of the file (the reader divides by the same
    # number), everything else in the unit the estimator holds: MW, MVAr,
    # A, degrees
    vn = m.typ == VmMeas ? _scf_u_rated(getNodeVn(net.nodeVec[m.busIdx])) / 1.0e3 : 1.0
    unit(x) = m.typ == VmMeas ? _scf_kv_number(x, vn) : x
    row["sigma"] = unit(m.sigma)
    # The PGM sensor is the authority for the measured value. The SI
    # conversion (MW to W, per-unit to V, degrees to radians) is not always
    # bit-reversible, so the row carries a value ONLY when reading the sensor
    # back would not reproduce the exact internal number, and always for a
    # shunt-bay row, which has no sensor.
    (sensor === nothing || _scf_roundtrip_value(m, net) != m.value) && (row["value"] = unit(m.value))
    m.active || (row["valid"] = false)
    # a zero-injection row says so itself (the table has its source token;
    # the id decides nothing), written only when true
    m.zero_injection && (row["zero_injection"] = true)
    # the origin only when it is not a meter reading, so a set of readings
    # writes the same bytes as before 1.1.1; :derived and :pseudo_restore
    # keep their protection from bad-data elimination over a round trip
    m.origin === :measured || (row["origin"] = String(m.origin))
    push!(rows, row)
  end
  # Whatever is left has no slot in the file. A link flow is a WLS row of the
  # estimate (0.60.0) and the measurement table carries it on the link
  # terminals, but the case file has no sensor for a bus link; a row on a
  # bus or branch the file does not write has no key. Name them instead of
  # dropping them.
  written = Set{Int}(union(keys(sensor_of), keys(bay_node)))
  left = [m for (pos, m) in enumerate(meas) if !(pos in written)]
  links = [m for m in left if m.linkIdx !== nothing]
  isempty(links) || @warn "SCF export: $(length(links)) link flow row(s) are not written: the case file has no sensor for a bus link; write the set as a measurement table, which carries link rows" ids = first(String[m.id for m in links], 5)
  nokey = [m for m in left if m.linkIdx === nothing]
  isempty(nokey) || @warn "SCF export: $(length(nokey)) measurement row(s) have no key in the case file and are not written" types = sort!(unique(string.(getfield.(nokey, :typ)))) ids = first(String[m.id for m in nokey], 5)
  return volt, power, current, rows
end

## The islands of a written PGM data section: node id -> island number, over
## the line, generic_branch and link rows closed at both ends (the rows the
## reader connects). Used by the strict export to keep one source per island.
function _scf_data_islands(data::AbstractDict)::Dict{Int,Int}
  parent = Dict{Int,Int}(Int(r["id"]) => Int(r["id"]) for r in get(data, "node", Any[]))
  function root(n::Int)
    while parent[n] != n
      parent[n] = parent[parent[n]]
      n = parent[n]
    end
    return n
  end
  for kind in ("line", "generic_branch", "link"), r in get(data, kind, Any[])
    (Int(get(r, "from_status", 1)) == 1 && Int(get(r, "to_status", 1)) == 1) || continue
    a, b = root(Int(r["from_node"])), root(Int(r["to_node"]))
    a == b || (parent[a] = b)
  end
  return Dict{Int,Int}(n => root(n) for n in keys(parent))
end

## --- sparlectra section ----------------------------------------------------

function _scf_roles(net::Net, ids::ScfIdMap)
  slack_nodes = Int[ids.node[i] for i in eachindex(net.nodeVec) if getNodeType(net.nodeVec[i]) == Slack]
  sort!(slack_nodes)
  participation = Vector{Any}()
  for i in eachindex(net.prosumpsVec)
    ps = net.prosumpsVec[i]
    ps.participationFactor === nothing && continue
    ps.participationFactor == 0.0 && continue
    push!(participation, Dict{String,Any}("object" => ids.prosumer[i], "factor" => Float64(ps.participationFactor)))
  end
  sort!(participation; by = r -> r["object"])
  roles = Dict{String,Any}()
  if !isempty(participation)
    # `normalize` is the documented default (true) and therefore not written
    roles["slack"] = Dict{String,Any}("mode" => "distributed", "participation" => participation, "nodes" => slack_nodes)
  elseif length(slack_nodes) == 1
    roles["slack"] = Dict{String,Any}("mode" => "single", "nodes" => slack_nodes)
  elseif isempty(slack_nodes)
    roles["slack"] = Dict{String,Any}("mode" => "source")
  else
    # several ideal slacks (multi-island cases): still "single" per island,
    # listed explicitly so the reader restores every one of them
    roles["slack"] = Dict{String,Any}("mode" => "single", "nodes" => slack_nodes)
  end
  # auxiliary nodes: the AuxBus type every isAux build carries, plus a node
  # named AUX3WT_<transformer> (the CGMES importer's star point name)
  aux = Int[ids.node[i] for i in eachindex(net.nodeVec) if _scf_is_aux_node(net, i)]
  isempty(aux) || (roles["aux_nodes"] = sort!(aux))
  iso = Int[ids.node[b] for b in net.isoNodes if haskey(ids.node, b)]
  isempty(iso) || (roles["isolated_nodes"] = sort!(iso))
  return roles
end

const _SCF_STAR_NODE_PREFIX = "AUX3WT_"

# Documented defaults of the namespaced block (see docs/src/scf.md): a field
# whose value equals its default is not written, and the reader restores it.
const _SCF_DEFAULT_BRANCH_KIND = "BranchC"
const _SCF_DEFAULT_TAP_EST_MODE = "none"

# a node is auxiliary when it carries the AuxBus type (every isAux build,
# _is_aux_node) or is named as a three-winding star point of the CGMES
# importer, AUX3WT_<trafo>
function _scf_is_aux_node(net::Net, i::Int)::Bool
  _is_aux_node(net.nodeVec[i]) && return true
  return startswith(_scf_bus_name(net, i), _SCF_STAR_NODE_PREFIX)
end

"""
    _scf_transformer3w(net, ids) -> Vector

Group the three star legs of a three-winding transformer. Sparlectra builds
the same star equivalent PGM documents for `generic_branch`: three legs and
one auxiliary star node. The electrical parameters therefore live exactly
once, in `data.generic_branch`; this block only says which three branches
belong together, which node is their star point, and which end is which.

Leg direction is Sparlectra's own: `from_node` is usually the star node and
`to_node` the terminal, a leg with its tap at the terminal runs the other
way (`leg_direction` says which), and each end names both explicitly, so no
reader has to guess an orientation.
"""
function _scf_transformer3w(net::Net, ids::ScfIdMap)
  rows = Vector{Any}()
  for i in eachindex(net.nodeVec)
    haskey(ids.transformer3w, i) || continue
    legs = [k for k in eachindex(net.branchVec) if Int(net.branchVec[k].fromBus) == i || Int(net.branchVec[k].toBus) == i]
    length(legs) == 3 || continue
    ends = Vector{Any}()
    for k in sort(legs; by = k -> -_scf_branch_vn(net, net.branchVec[k]))
      br = net.branchVec[k]
      terminal = Int(br.fromBus) == i ? Int(br.toBus) : Int(br.fromBus)
      entry = Dict{String,Any}("branch" => ids.branch[k], "terminal_node" => ids.node[terminal], "u_rated" => _scf_u_rated(getNodeVn(net.nodeVec[terminal])))
      (br.sn_MVA === nothing || !isfinite(br.sn_MVA)) || (entry["sn"] = br.sn_MVA * 1.0e6)
      push!(ends, entry)
    end
    # role labels follow the terminal voltage order (highest first); they
    # are reporting labels, not an ordering constraint on the model
    for (j, role) in enumerate(("hv", "mv", "lv"))
      ends[j]["role"] = role
    end
    # a CGMES leg with a tap changer and every PowSyBl leg run terminal →
    # star, so the direction is read from the legs
    from_star = [Int(net.branchVec[k].fromBus) == i for k in legs]
    direction = all(from_star) ? "star_to_terminal" : (any(from_star) ? "mixed" : "terminal_to_star")
    row = Dict{String,Any}("id" => ids.transformer3w[i], "star_node" => ids.node[i], "ends" => ends, "leg_direction" => direction)
    tc = [get(ids.tap_changer, k, nothing) for k in legs]
    filter!(!isnothing, tc)
    isempty(tc) || (row["tap_changer"] = first(tc))
    push!(rows, row)
  end
  sort!(rows; by = r -> r["star_node"])
  return rows
end

# The branches whose two terminal shunt arms differ (above 1e-12 pu): the
# four pu values keyed by the branch id (0.20.0). The data section keeps
# the PGM totals; the block is the split.
function _scf_branch_shunt_split(net::Net, ids::ScfIdMap)
  out = Dict{String,Any}()
  for i in eachindex(net.branchVec)
    br = net.branchVec[i]
    id = get(ids.branch, i, nothing)
    id === nothing && continue
    (abs(br.g_from_pu - br.g_to_pu) > 1e-12 || abs(br.b_from_pu - br.b_to_pu) > 1e-12) || continue
    out[string(id)] = Dict{String,Any}("g_from_pu" => br.g_from_pu, "b_from_pu" => br.b_from_pu, "g_to_pu" => br.g_to_pu, "b_to_pu" => br.b_to_pu)
  end
  return out
end

# The typed tap-changer models of a winding as plain JSON objects: `ratio`
# with the PowerTransformerTaps constructor inputs, `phase` with the
# PhaseTapChangerModel fields (kind as a string, the table for :tabular),
# the impedance-correction option the resolver applied, and `step_assumed`
# on a model whose step was not transferred.
function _scf_tap_model_dict(br::Branch, w::PowerTransformerWinding)
  d = Dict{String,Any}()
  if w.taps !== nothing
    t = w.taps
    d["ratio"] = Dict{String,Any}("vn_kv" => w.Vn, "step" => t.step, "low_step" => t.lowStep, "high_step" => t.highStep, "neutral_step" => t.neutralStep, "voltage_increment_kv" => t.voltageIncrement_kV, "neutral_u_kv" => t.neutralU, "convention" => String(t.convention))
    # the step was not transferred: the written step is the middle position
    br.ratio_step_assumed && (d["ratio"]["step_assumed"] = true)
  end
  if w.phase_taps !== nothing
    m = w.phase_taps
    p = Dict{String,Any}("kind" => String(m.kind), "step" => m.step, "low_step" => m.lowStep, "high_step" => m.highStep, "neutral_step" => m.neutralStep, "convention" => String(m.convention))
    m.voltage_step_increment === nothing || (p["voltage_step_increment"] = m.voltage_step_increment)
    m.step_phase_shift_increment === nothing || (p["step_phase_shift_increment"] = m.step_phase_shift_increment)
    m.winding_connection_angle_deg === nothing || (p["winding_connection_angle_deg"] = m.winding_connection_angle_deg)
    m.x_min === nothing || (p["x_min"] = m.x_min)
    m.x_max === nothing || (p["x_max"] = m.x_max)
    m.table === nothing || (p["table"] = Any[_scf_table_point_dict(r) for r in m.table])
    br.phase_step_assumed && (p["step_assumed"] = true)
    d["phase"] = p
  end
  br.tap_correction === :ideal || (d["tap_changer_model"] = String(br.tap_correction))
  # the winding ratio and shift the models move from (the resolver's base);
  # k and theta of the data row are the live values with the steps applied
  d["base_ratio"] = something(w.ratio, 1.0)
  d["base_shift_deg"] = something(w.shift_degree, 0.0)
  return d
end

# one TapTablePoint as a JSON object; x_pu only when the row carries one
function _scf_table_point_dict(r::TapTablePoint)
  pt = Dict{String,Any}("step" => r.step, "ratio" => r.ratio, "angle_deg" => r.angle_deg)
  r.x_pu === nothing || (pt["x_pu"] = r.x_pu)
  return pt
end

# The tap changer set an import stored on a branch for the tap estimation
# (Branch.se_tap_changers) as a plain JSON object under the key
# `estimation`: origin, neutral ratio and shift, and one object per changer
# with every field that is set. Optional numbers that are `nothing` are left
# out (JSON has no NaN); `x_curve` carries its form (without a curve the
# form is not used and reads back as sin2). An empty changer list is
# written: it declares "no tap changer", the branch is never released.
function _scf_se_tap_changers_dict(set::SETapChangerSet, bid)
  # the reader takes only the sets of an import (cgmes, powsybl)
  set.origin in (:cgmes, :powsybl) || throw(ArgumentError("SCF: branch $(bid): a stored tap changer set has origin $(repr(set.origin)); only :cgmes and :powsybl sets are written."))
  chs = Any[]
  for ch in set.changers
    c = Dict{String,Any}("name" => ch.name, "mrid" => ch.mrid, "kind" => String(ch.kind), "role" => String(ch.role), "side" => String(ch.side), "neutral" => ch.neutral, "low" => ch.low, "high" => ch.high, "step" => ch.step, "impedance" => String(ch.impedance))
    ch.additive && (c["additive"] = true)
    for (key, v) in (("du", ch.du), ("alpha_deg", ch.alpha_deg), ("dphi_deg", ch.dphi_deg), ("step_abs", ch.step_abs), ("outside_du", ch.outside_du))
      v === nothing || (c[key] = v)
    end
    if ch.x_curve !== nothing
      c["x_curve"] = Dict{String,Any}("x_min" => ch.x_curve[1], "x_max" => ch.x_curve[2], "a_max_deg" => ch.x_curve[3], "form" => String(ch.x_curve_form))
    end
    ch.rx_correction && (c["rx_correction"] = true)
    ch.step_assumed && (c["step_assumed"] = true)
    ch.table === nothing || (c["table"] = Any[Dict{String,Any}("step" => p.step, "ratio" => p.ratio, "angle_deg" => p.angle_deg, "r" => p.r, "x" => p.x, "g" => p.g, "b" => p.b) for p in ch.table])
    push!(chs, c)
  end
  return Dict{String,Any}("origin" => String(set.origin), "ratio_n" => set.ratio_n, "shift_n_deg" => set.shift_n_deg, "changers" => chs)
end

# One entry per transformer branch with typed models (the typed dict) or a
# stored tap changer set (key `estimation`, 0.60.0), or both. A branch with
# neither has no entry. Sets derived on demand (origins typed and fields)
# are never on the branch and are not written: they come back from the
# typed block or the nameplate rows.
function _scf_tap_changer_models(net::Net, ids::ScfIdMap)
  out = Dict{String,Any}()
  for i in eachindex(net.branchVec)
    br = net.branchVec[i]
    w = br.tap_winding
    typed = w !== nothing && (w.taps !== nothing || w.phase_taps !== nothing)
    stored = br.se_tap_changers !== nothing && _scf_is_transformer(br)
    (typed || stored) || continue
    id = get(ids.branch, i, nothing)
    id === nothing && continue
    d = typed ? _scf_tap_model_dict(br, w) : Dict{String,Any}()
    stored && (d["estimation"] = _scf_se_tap_changers_dict(br.se_tap_changers, id))
    out[string(id)] = d
  end
  return out
end

function _scf_tap_changers(net::Net, ids::ScfIdMap)
  rows = Vector{Any}()
  for i in eachindex(net.branchVec)
    id = get(ids.tap_changer, i, nothing)
    id === nothing && continue
    br = net.branchVec[i]
    controllers = Vector{Any}()
    # a Delta-u changer divides the live ratio, so with one present the
    # ratio position comes from the split, not from tap_ratio
    du_split = (br.has_phase_tap && br.phase_du_step > 0.0) ? _du_tap_split(br, br.tap_est_alpha_deg) : nothing
    if br.has_ratio_tap && br.tap_step > 0.0
      cur = du_split !== nothing ? du_split[1] : (br.tap_ratio == 0.0 ? br.ratio : br.tap_ratio)
      if br.tap_ratio_grid === :linear && _tap_r1_model(br) === nothing
        # a CGMES changer: positions on the grid of the branch, counted
        # from ratio_base as the tap estimation reports them
        # (_tap_r1_position); the reader rebuilds ratio + pos * step, which
        # gives the position back without a tie, so no snap is needed.
        # Written on the fraction grid, the live ratio came back wrong at
        # second order in the step (3W fixture, 8 steps: 1.100 as 1.102).
        lo, hi = _tap_r1_band(br)
        push!(controllers, Dict{String,Any}(
          "index" => 1,
          "alpha_deg" => 0.0,
          "step" => br.tap_step,
          "pos" => cur == 0.0 ? 0 : Int(round(_tap_r1_position(br, br.ratio / cur - 1.0), RoundNearestTiesAway)),
          "pos_min" => Int(round(lo, RoundNearestTiesAway)),
          "pos_max" => Int(round(hi, RoundNearestTiesAway)),
          "grid" => "linear",
        ))
      else
        # position on the fraction grid: r1 = base/current - 1 over tap_step
        pos = cur == 0.0 ? 0 : Int(round((br.ratio / cur - 1.0) / br.tap_step, RoundNearestTiesAway))
        push!(controllers, Dict{String,Any}(
          "index" => 1,
          "alpha_deg" => 0.0,
          "step" => br.tap_step,
          "pos" => pos,
          "pos_min" => _scf_stable_step(Int(round((br.ratio / br.tap_max - 1.0) / br.tap_step, RoundNearestTiesAway)), br.ratio, br.tap_step),
          "pos_max" => _scf_stable_step(Int(round((br.ratio / br.tap_min - 1.0) / br.tap_step, RoundNearestTiesAway)), br.ratio, br.tap_step),
        ))
      end
    end
    if br.has_phase_tap
      if br.phase_du_step > 0.0
        # Delta-u phase shifter: the position lives on the additional-voltage
        # grid, the shift angle is a consequence (atan), not the grid
        r2 = du_split[2]
        push!(controllers, Dict{String,Any}(
          "index" => 2,
          "alpha_deg" => br.tap_est_alpha_deg,
          "step" => br.phase_du_step,
          "pos" => Int(round(r2 / br.phase_du_step, RoundNearestTiesAway)),
          "pos_min" => Int(round(br.phase_du_min_step, RoundNearestTiesAway)),
          "pos_max" => Int(round(br.phase_du_max_step, RoundNearestTiesAway)),
        ))
      elseif br.phase_step_deg > 0.0
        push!(controllers, Dict{String,Any}(
          "index" => 2,
          "alpha_deg" => br.tap_est_alpha_deg,
          "step_deg" => br.phase_step_deg,
          # The BAND is stored relative to the neutral already
          # (`phase_min_deg = pos_min * step`, see applyTapNameplate!), the
          # live shift is not (`phase_shift_deg = angle + pos * step`).
          # Subtracting the neutral shift from the band as well moved it by
          # angle/step on EVERY write: the file drifted, and with a case whose
          # neutral shift is not zero the band stopped bracketing the neutral,
          # which made the file unreadable (case13659pegase in its own rad /
          # -1.0 import convention).
          "pos" => Int(round((br.phase_shift_deg - br.angle) / br.phase_step_deg, RoundNearestTiesAway)),
          "pos_min" => Int(round(br.phase_min_deg / br.phase_step_deg, RoundNearestTiesAway)),
          "pos_max" => Int(round(br.phase_max_deg / br.phase_step_deg, RoundNearestTiesAway)),
        ))
      end
      # a phase changer no nameplate row declared (the constructor grid of a
      # MATPOWER branch, a CGMES phase range) is marked: the reader takes a
      # phase controller as declared nameplate data, and the re-read branch
      # would join the mass release of the tap estimation
      if !br.phase_tap_declared && !isempty(controllers) && controllers[end]["index"] == 2
        controllers[end]["declared"] = false
      end
    end
    # the same for a ratio changer no nameplate row declared (the default
    # ratio grid of a MATPOWER branch): without the mark the re-read branch
    # counts as a case with tap changers (_case_has_tap_changers)
    if !br.ratio_tap_declared && !isempty(controllers) && controllers[1]["index"] == 1
      controllers[1]["declared"] = false
    end
    # a changer whose step was not transferred keeps its mark: the written
    # pos is the assumed middle position, not a step of the source
    for c in controllers
      (c["index"] == 1 ? br.ratio_step_assumed : br.phase_step_assumed) && (c["step_assumed"] = true)
    end
    isempty(controllers) && continue
    row = Dict{String,Any}(
      "id" => id,
      "branch" => ids.branch[i],
      "side" => "from",
      "ratio_base" => br.ratio,
      "angle_base_deg" => br.angle,
      "controllers" => controllers,
      "control" => Dict{String,Any}("mode" => "fixed"),
    )
    String(br.tap_est_mode) == _SCF_DEFAULT_TAP_EST_MODE || (row["tap_est_mode"] = String(br.tap_est_mode))
    push!(rows, row)
  end
  sort!(rows; by = r -> r["id"])
  return rows
end

# The MATPOWER converter turns a PQ generator's limits into two constant
# controllers (points at 0.0 and 2.0 pu, the value being the machine's own
# setpoint). That pair is written back as the flag it came from, so every
# existing case file stays byte for byte; anything else is a real
# characteristic and is written as one. The check is EXACT on those two
# voltages: a constant two-point controller a user set deliberately at other
# voltages is a characteristic and stays one.
function _scf_matpower_constant(ch::VoltageCharacteristic, setpoint_pu::Float64)::Bool
  ch.interpolation === :linear && length(ch.points) == 2 || return false
  (u1, y1), (u2, y2) = ch.points
  return u1 == 0.0 && u2 == 2.0 && y1 == y2 && isapprox(y1, setpoint_pu; rtol = 1.0e-12, atol = 1.0e-15)
end

function _scf_characteristic_dict(ch::VoltageCharacteristic, lo, hi, lo_key::AbstractString, hi_key::AbstractString, s_base::Float64)
  d = Dict{String,Any}("points" => [[u, y] for (u, y) in ch.points])
  # the constructor's default is not written, like every other default
  ch.interpolation === :linear || (d["interpolation"] = String(ch.interpolation))
  # limits in MW / MVAr like max_q_mvar; an unlimited side is stated by absence
  (lo === nothing || !isfinite(lo)) || (d[lo_key] = lo * s_base)
  (hi === nothing || !isfinite(hi)) || (d[hi_key] = hi * s_base)
  return d
end

"Voltage-dependent control of a machine into its `extra` entry (see the note on the MATPOWER constant form above)."
function _scf_write_voltage_control!(d::Dict{String,Any}, ps::ProSumer, s_base::Float64)
  qu = ps.quController
  pu = ps.puController
  (qu === nothing && pu === nothing) && return d
  if qu !== nothing && pu !== nothing &&
     _scf_matpower_constant(qu.characteristic, something(ps.qVal, 0.0) / s_base) &&
     _scf_matpower_constant(pu.characteristic, something(ps.pVal, 0.0) / s_base)
    d["pq_gen_controller"] = true
    return d
  end
  qu === nothing || (d["qu_control"] = _scf_characteristic_dict(qu.characteristic, qu.qmin_pu, qu.qmax_pu, "qmin_mvar", "qmax_mvar", s_base))
  pu === nothing || (d["pu_control"] = _scf_characteristic_dict(pu.characteristic, pu.pmin_pu, pu.pmax_pu, "pmin_mw", "pmax_mw", s_base))
  return d
end

function _scf_extra(net::Net, ids::ScfIdMap)
  extra = Dict{String,Any}()
  put(id, d) = (extra[string(id)] = d)
  # CGMES deliveries: external_id must be the delivery's mRID, not the
  # internal component id, or the file loses its link to the source system
  mrid_bus, mrid_branch, _ = _scf_cgmes_mrids(net)
  for i in eachindex(net.nodeVec)
    nd = net.nodeVec[i]
    refname = _scf_bus_name(net, i)
    d = Dict{String,Any}("name" => refname, "external_id" => get(mrid_bus, i, nd.comp.cID), "bus_index" => i, "node_type" => String(Symbol(getNodeType(nd))))
    refname == getCompName(nd.comp) || (d["component_name"] = getCompName(nd.comp))
    # the SOURCE system's bus number (MATPOWER bus id, DTF node number). It
    # is what the generated component names embed, so losing it renamed every
    # component of a re-read case and changed the file's ids.
    haskey(net.busOrigIdxDict, i) && (d["source_index"] = net.busOrigIdxDict[i])
    haskey(mrid_bus, i) && (d["source_id_kind"] = "cgmes_mrid")
    nd._area === nothing || (d["area"] = nd._area)
    nd._lZone === nothing || (d["zone"] = nd._lZone)
    # a bus inherits the network's limits; only its own deviation is written
    (nd._vmin_pu === nothing || nd._vmin_pu == net.vmin_pu) || (d["vmin_pu"] = nd._vmin_pu)
    (nd._vmax_pu === nothing || nd._vmax_pu == net.vmax_pu) || (d["vmax_pu"] = nd._vmax_pu)
    # the auxiliary role travels in roles.aux_nodes, the one channel the
    # reader takes it from; no per-node flag here (it was written only for
    # an explicit AuxBus type before every isAux build carried that type, and
    # no reader looked at it)
    put(ids.node[i], d)
  end
  for i in eachindex(net.branchVec)
    br = net.branchVec[i]
    d = Dict{String,Any}("name" => getCompName(br.comp), "external_id" => get(mrid_branch, i, br.comp.cID), "branch_index" => i)
    # informational, and only when it differs from the documented default
    kindname = String(Symbol(br.comp.cTyp))
    kindname == _SCF_DEFAULT_BRANCH_KIND || (d["kind"] = kindname)
    haskey(mrid_branch, i) && (d["source_id_kind"] = "cgmes_mrid")
    # imported nameplate data Sparlectra stores but does not interpret
    # travels verbatim, so a round trip keeps what the source system said
    meta = Dict{String,Any}()
    br.sn_MVA === nothing || (meta["sn_mva"] = scf_infinity_sentinel(br.sn_MVA))
    br.ratio == 0.0 || (meta["neutral_ratio"] = br.ratio)
    br.angle == 0.0 || (meta["neutral_shift_deg"] = br.angle)
    isempty(meta) || (d["meta"] = meta)
    # the delivered values of a CGMES EquivalentBranch (export metadata and
    # element-kind marker, see Net.equivalent_branch_metadata)
    eb = get(net.equivalent_branch_metadata, Int(br.branchIdx), nothing)
    eb === nothing || (d["equivalent_branch"] = Dict{String,Any}("r_ohm" => eb.r, "x_ohm" => eb.x, "r21_ohm" => eb.r21, "x21_ohm" => eb.x21, "vn_kv" => eb.vn_kV, "stamped" => eb.stamped))
    put(ids.branch[i], d)
  end
  for i in eachindex(net.linkVec)
    lk = net.linkVec[i]
    d = Dict{String,Any}("name" => lk.cName, "external_id" => lk.cID, "link_index" => i)
    lk.iMax_kA === nothing || (d["i_max_ka"] = lk.iMax_kA)
    put(ids.link[i], d)
  end
  for i in eachindex(net.prosumpsVec)
    ps = net.prosumpsVec[i]
    # the COMPONENT type is what a constructor accepts back ("Generator",
    # "EnergyConsumer", ...); the coarse Injection/Consumption class is
    # derived from it and would not round-trip
    d = Dict{String,Any}("name" => getCompName(ps.comp), "external_id" => ps.comp.cID, "prosumption_type" => String(Symbol(ps.comp.cTyp)), "prosumption_class" => String(Symbol(ps.proSumptionType)), "element_index" => i)
    ps.ratedS === nothing || (d["rated_s_mva"] = scf_infinity_sentinel(ps.ratedS))
    ps.ratedU === nothing || (d["rated_u_kv"] = scf_infinity_sentinel(ps.ratedU))
    ps.maxP === nothing || (d["max_p_mw"] = scf_infinity_sentinel(ps.maxP))
    ps.minP === nothing || (d["min_p_mw"] = scf_infinity_sentinel(ps.minP))
    # The reactive band travels here as well, not only in a voltage_regulator
    # row: a machine written as a PGM `source` has no regulator row, and PGM
    # has no place for its Q limits. Without this a regulating generator at
    # its Q limit came back unlimited and a Q-limit run took a different path
    # (measured on case300).
    # An unlimited band is stated by ABSENCE, in the namespaced block exactly
    # as in the dataset: one rule, no sentinel to interpret. Verified that a
    # missing and an infinite limit produce the same qmin_pu/qmax_pu and the
    # same power flow.
    (ps.maxQ === nothing || !isfinite(ps.maxQ)) || (d["max_q_mvar"] = ps.maxQ)
    (ps.minQ === nothing || !isfinite(ps.minQ)) || (d["min_q_mvar"] = ps.minQ)
    # Same reason for the voltage setpoint: a machine without a
    # voltage_regulator row has nowhere else to keep it, and losing it moves
    # the solved voltage at that bus (measured on case300: 0.05 pu).
    # A setpoint is written only where it ACTS: the machine regulates and has
    # no voltage_regulator row of its own to keep it in. An unregulated
    # machine carries the constructor's 1.0, a value with no effect on the
    # calculation, and writing it made every such machine come back as a
    # regulated one (case1354pegase: 260 regulated machines became 933).
    # Slack sources are unaffected: their setpoint is the `source.u_ref`.
    (ps.vm_pu === nothing || !ps.isRegulated || haskey(ids.regulator, i)) || (d["vm_pu"] = ps.vm_pu)
    ps.isAPUNode && (d["apu_node"] = true)
    # Which appliance carries the reference is a property of the machine, not
    # of its bus: deriving it from "sits on a slack node" gave a LOAD at that
    # bus the reference as well (case57).
    ps.referencePri === nothing || (d["reference_pri"] = true)
    # the reference priority (CGMES semantics, 1 = strongest) is written only
    # where one is stated: 0 is the absent default, so a network without
    # priorities writes the bytes it wrote before the field existed
    ps.referencePriority > 0 && (d["reference_priority"] = ps.referencePriority)
    # MATPOWER generator costs (#471), written only where a unit carries them,
    # so a network without costs writes the bytes it wrote before
    if ps.gencost !== nothing
      gc = Dict{String,Any}("p" => ps.gencost.p)
      ps.gencost.q === nothing || (gc["q"] = ps.gencost.q)
      d["gencost"] = gc
    end
    # dynamic parameters (#506), written only where a unit carries them, so
    # a network without them writes the bytes it wrote before
    ps.dynamics === nothing || (d["dynamics"] = _scf_dynamics_dict(ps.dynamics))
    ps.isRegulated && (d["regulated"] = true)
    _scf_write_voltage_control!(d, ps, net.baseMVA)
    put(ids.prosumer[i], d)
  end
  # shunt_index is the rank among the WRITTEN shunts, which is the index
  # the reader gives the shunt (and the one scenario patches resolve to);
  # the net index would skip a controller-owned shunt left out above it
  for (k, i) in enumerate(sort!(collect(keys(ids.shunt))))
    sh = net.shuntVec[i]
    put(ids.shunt[i], Dict{String,Any}("name" => getCompName(sh.comp), "external_id" => sh.comp.cID, "shunt_index" => k))
  end
  return extra
end

# extra.<machine>.dynamics: one key per DynamicData field under the field
# name, a field at `nothing` left out, the unit type as its SCF spelling.
# Fields with a numeric default are written even at the default, so the
# block states the record as it is.
function _scf_dynamics_dict(dd::DynamicData)::Dict{String,Any}
  out = Dict{String,Any}()
  for f in fieldnames(DynamicData)
    v = getfield(dd, f)
    v === nothing && continue
    out[String(f)] = f === :unit_type ? dynamic_unit_type_name(v) : v
  end
  return out
end

## --- assembly --------------------------------------------------------------

"""
    net_to_scf(net; kwargs...) -> Dict{String,Any}

Build the SCF root object of `net` (see [`exportSCF`](@ref) for the keyword
arguments). Pure: the network is not modified.
"""
function net_to_scf(
  net::Net;
  case_name::AbstractString = "",
  f_nom::Float64 = net.nominal_frequency_hz,
  source_format::AbstractString = "",
  source_reference::AbstractString = "",
  intended_calculations::Vector{String} = String["power_flow"],
  notes::AbstractString = "",
  scenarios::Union{Nothing,AbstractDict} = nothing,
  short_circuit::Union{Nothing,AbstractDict} = nothing,
  include_start_state::Bool = false,
  measurement_provenance::AbstractDict = Dict{String,Any}(),
  strict_pgm::Bool = false,
  created_at::AbstractString = "",
  units::Symbol = :si,
  layout::Symbol = :embedded,
)::Dict{String,Any}
  units in (:si, :pu) || throw(ArgumentError("SCF export: units must be :si or :pu, got :$(units)."))
  layout in SCF_LAYOUT_MODES || throw(ArgumentError("SCF export: layout must be one of $(join(string.(":", SCF_LAYOUT_MODES), ", ")), got :$(layout)."))
  # the pu values live in the sparlectra block, which a strict PGM file drops
  (units === :pu && strict_pgm) && throw(ArgumentError("SCF export: units = :pu needs the sparlectra block, which strict_pgm = true leaves out."))
  # f_nom divides every line susceptance (c1 = b/(2*pi*f)): 0 gives NaN or
  # Inf, a negative value a negative capacitance. The adapters pass their
  # option here without going through the Net constructor check.
  _check_nominal_frequency(f_nom, "SCF export (f_nom)")
  _scf_assert_base_impedances(net)
  # A line with distributed parameters goes into the file with its total
  # values and the mark line_model, so the rows are written from a copy
  # that has the plain pi circuit. A strict PGM file has no place for the
  # mark and takes the pi circuit that is exact at both ends.
  distributed = strict_pgm ? Int[] : sort!(collect(keys(net.distributed_lines)))
  if !isempty(distributed)
    net = deepcopy(net)
    foreach(k -> set_line_model!(net, k, :pi), distributed)
  end
  ids = scf_id_map(net; controller_shunts = strict_pgm)
  next_id = Ref(isempty(ids.names) ? 0 : maximum(keys(ids.names)))
  data = Dict{String,Any}()
  nodes = _scf_nodes(net, ids)
  isempty(nodes) || (data["node"] = nodes)
  lines = _scf_lines(net, ids, f_nom)
  isempty(lines) || (data["line"] = lines)
  gbs = _scf_generic_branches(net, ids)
  isempty(gbs) || (data["generic_branch"] = gbs)
  links = _scf_links(net, ids)
  isempty(links) || (data["link"] = links)
  sources, loads, gens, regs = _scf_appliances(net, ids)
  isempty(sources) || (data["source"] = sources)
  isempty(loads) || (data["sym_load"] = loads)
  isempty(gens) || (data["sym_gen"] = gens)
  isempty(regs) || (data["voltage_regulator"] = regs)
  shunts = _scf_shunts(net, ids)
  isempty(shunts) || (data["shunt"] = shunts)
  volt, power, current, meas_rows = _scf_sensors(net, ids, next_id)
  isempty(volt) || (data["sym_voltage_sensor"] = volt)
  isempty(power) || (data["sym_power_sensor"] = power)
  isempty(current) || (data["sym_current_sensor"] = current)

  meta = Dict{String,Any}(
    "case_name" => isempty(case_name) ? net.name : String(case_name),
    "s_base" => net.baseMVA * 1.0e6,
    "f_nom" => f_nom,
    "created_by" => string("Sparlectra ", version()),
    "intended_calculations" => intended_calculations,
  )
  # Voltage limits are part of the case, not of the reader: pegase cases
  # declare 0.8/1.2 per bus, and losing them moved the solved voltages of half
  # the network (case13659pegase). Written only when they differ from the
  # documented default 0.9/1.1.
  net.vmin_pu == 0.9 || (meta["vmin_pu"] = net.vmin_pu)
  net.vmax_pu == 1.1 || (meta["vmax_pu"] = net.vmax_pu)
  isempty(source_format) || (meta["source_format"] = String(source_format))
  isempty(source_reference) || (meta["source_reference"] = String(source_reference))
  isempty(notes) || (meta["notes"] = String(notes))
  isempty(created_at) || (meta["created_at"] = String(created_at))
  # the CGMES mRID registry of an imported delivery: the reader restores it,
  # so the extra records of a re-read keep their mRIDs and source_id_kind
  # and the first export of a CGMES import is the fixed point of the writer
  isempty(net.cgmes_ids) || (meta["cgmes_ids"] = Dict{String,Any}(String(k) => String(v) for (k, v) in net.cgmes_ids))

  has_layout = layout === :embedded && net.layout !== nothing
  spar = Dict{String,Any}("format_version" => _scf_written_revision(SCF_FORMAT_VERSION, has_layout), "meta" => meta, "roles" => _scf_roles(net, ids), "extra" => _scf_extra(net, ids))
  units === :pu && _scf_write_pu_blocks!(spar, net, ids)
  foreach(k -> spar["extra"][string(ids.branch[k])]["line_model"] = "distributed", distributed)
  components = Dict{String,Any}()
  taps = _scf_tap_changers(net, ids)
  isempty(taps) || (components["tap_changer"] = taps)
  # IEC 60909 source data (CGMES deliveries, addExternalGrid!): PGM's source
  # carries only sk/rx_ratio, the full record travels here
  sc = _scf_sc_sources(net, ids)
  isempty(sc) || (components["sc_source"] = sc)
  # three-winding grouping: the electrical values stay in the three legs,
  # this only says which legs belong together and which end is which
  t3 = _scf_transformer3w(net, ids)
  isempty(t3) || (components["transformer3w"] = t3)
  # FACTS and regulation: PGM has no controller model, so they live here in
  # the declarative control.controllers schema, verbatim
  ctrls = _scf_controllers(net)
  isempty(ctrls) || (components["controllers"] = ctrls)
  shunt_state = _scf_shunt_state(net, ids)
  isempty(shunt_state) || (components["shunt_state"] = shunt_state)
  # PGM's own fault vocabulary for the buses a short-circuit study names
  if short_circuit !== nothing && haskey(short_circuit, "buses")
    faults = _scf_faults(net, ids, short_circuit["buses"])
    for row in faults
      next_id[] += 1
      row["id"] = next_id[]
    end
    isempty(faults) || (data["fault"] = faults)
  end
  isempty(components) || (spar["components"] = components)
  # the two 0.20.0 blocks: the asymmetric shunt split and the typed tap
  # models, both keyed by branch id, both absent when nothing deviates
  split_block = _scf_branch_shunt_split(net, ids)
  isempty(split_block) || (spar["branch_shunt_split"] = split_block)
  model_block = _scf_tap_changer_models(net, ids)
  isempty(model_block) || (spar["tap_changer_models"] = model_block)
  # the names of the bus areas (a CGMES import names its operator models);
  # the numbers are written per node in extra.<node>.area
  isempty(net.area_names) || (spar["areas"] = Dict{String,Any}(string(k) => v for (k, v) in net.area_names))
  # the single-line diagram layout (SCF 1.4), unless layout = :none
  has_layout && (spar["layout"] = _scf_layout_block(net, ids))
  if !isempty(meas_rows)
    block = Dict{String,Any}("rows" => meas_rows)
    # where the values came from, and above all WHETHER THEY CARRY NOISE: a
    # noise-free set has J = 0 by construction, which reads like a perfect
    # estimate and is nothing of the sort. The case file says so instead of
    # leaving that to be guessed from a suspiciously small J.
    isempty(measurement_provenance) || (block["provenance"] = Dict{String,Any}(String(k) => v for (k, v) in measurement_provenance))
    spar["measurements"] = block
  end
  # The writer emits no `sparlectra.config` block any more: a case's
  # settings live in its case configuration file (`<stem>.config.yaml`,
  # write_case_config). The reader still accepts the block as the
  # deprecated precedence level directly below that file.
  # study definitions: what to compute, not what came out. The result
  # contract is untouched; these blocks only describe the study.
  scenarios === nothing || (spar["scenarios"] = Dict{String,Any}(String(k) => v for (k, v) in scenarios))
  short_circuit === nothing || (spar["short_circuit"] = Dict{String,Any}(String(k) => v for (k, v) in short_circuit))
  if include_start_state
    nodes_state = Dict{String,Any}()
    for i in eachindex(net.nodeVec)
      nd = net.nodeVec[i]
      (nd._vm_pu === nothing || nd._va_deg === nothing) && continue
      nodes_state[string(ids.node[i])] = Dict{String,Any}("vm_pu" => nd._vm_pu, "va_deg" => nd._va_deg)
    end
    isempty(nodes_state) || (spar["start_state"] = Dict{String,Any}("source" => "solved_power_flow", "nodes" => nodes_state))
  end

  root = Dict{String,Any}("version" => SCF_PGM_VERSION, "type" => "input", "is_batch" => false, "attributes" => Dict{String,Any}(), "data" => data, "sparlectra" => spar)
  # Strict PGM: the plain input dataset, for a consumer that reads
  # power-grid-model and nothing else. What the namespaced block carries is
  # then genuinely gone from the file, so the dropped detail is NAMED rather
  # than silently omitted, and reading such a file back is a lossy import.
  if strict_pgm
    dropped = String[]
    haskey(spar, "roles") && push!(dropped, "slack roles and participation")
    haskey(spar, "extra") && push!(dropped, "component names and source ids")
    if haskey(spar, "components")
      comps = spar["components"]
      haskey(comps, "tap_changer") && push!(dropped, "tap-changer nameplates")
      haskey(comps, "transformer3w") && push!(dropped, "three-winding grouping")
      haskey(comps, "sc_source") && push!(dropped, "short-circuit source data")
      haskey(comps, "controllers") && push!(dropped, "controllers")
      haskey(comps, "shunt_state") && push!(dropped, "shunt state")
    end
    haskey(spar, "measurements") && push!(dropped, "measurement rows")
    haskey(spar, "branch_shunt_split") && push!(dropped, "asymmetric branch shunt split")
    if haskey(spar, "tap_changer_models")
      models = values(spar["tap_changer_models"])
      any(d -> haskey(d, "ratio") || haskey(d, "phase"), models) && push!(dropped, "typed tap-changer models")
      any(d -> haskey(d, "estimation"), models) && push!(dropped, "tap changer sets of the state estimation")
    end
    any(ps -> has_qu_controller(ps) || has_pu_controller(ps), net.prosumpsVec) && push!(dropped, "voltage-dependent Q(U)/P(U) control")
    haskey(spar, "start_state") && push!(dropped, "start state")
    (haskey(spar, "scenarios") || haskey(spar, "short_circuit")) && push!(dropped, "study definitions")
    # PGM has no frequency field: c1 is written with this value, and a
    # reader of the strict file has to bring the same frequency itself
    push!(dropped, "system frequency (f_nom = $(f_nom) Hz)")
    # g1 on a line row is the SCF extension for a conductance tan1 cannot
    # spell (b == 0); PGM's line has no such attribute, so a strict file
    # genuinely loses that conductance
    stripped_g1 = 0
    for r in get(data, "line", Any[])
      haskey(r, "g1") && (delete!(r, "g1"); stripped_g1 += 1)
    end
    stripped_g1 > 0 && push!(dropped, "$(stripped_g1) line shunt conductance(s) without capacitance (g1)")
    # PGM knows no slack FLAG: its reference is a `source`. A slack generator
    # is therefore rewritten as a source (and its sym_gen/voltage_regulator
    # rows drop out, or the node would inject twice) - otherwise the strict
    # file would have no reference at all and neither PGM nor this reader
    # could solve it.
    slack_nodes = Set(Int[Int(x) for x in get(get(spar["roles"], "slack", Dict{String,Any}()), "nodes", [])])
    if !isempty(slack_nodes)
      gens_rows = get(data, "sym_gen", Any[])
      regs_rows = get(data, "voltage_regulator", Any[])
      srcs = get(data, "source", Any[])
      # The reader takes every source of a file without the sparlectra block
      # as a reference, so an island with a slack node may carry no source
      # elsewhere. A regulated external network injection that is not the
      # reference (a CGMES ExternalNetworkInjection next to the slack
      # generator) is a PV unit: it goes out as a sym_gen with its voltage
      # regulator. 1.1.0 wrote it as a second source, and the strict file
      # failed with two angle references in one island.
      island_of = _scf_data_islands(data)
      pos_of_id = Dict(id => pos for (pos, id) in ids.prosumer)
      slack_islands = Set(island_of[n] for n in slack_nodes if haskey(island_of, n))
      demoted = Any[]
      for row in srcs
        node = Int(row["node"])
        (node in slack_nodes || !(get(island_of, node, 0) in slack_islands)) && continue
        push!(demoted, row)
      end
      if !isempty(demoted)
        for row in demoted
          ps = net.prosumpsVec[pos_of_id[Int(row["id"])]]
          push!(gens_rows, _scf_sym_gen_row(ps, row["id"], row["node"]))
          next_id[] += 1
          push!(regs_rows, _scf_regulator_row(ps, next_id[], row["id"]))
        end
        demoted_ids = Set(Int(r["id"]) for r in demoted)
        filter!(r -> !(Int(r["id"]) in demoted_ids), srcs)
        sort!(gens_rows; by = r -> r["id"])
        sort!(regs_rows; by = r -> r["id"])
        data["sym_gen"] = gens_rows
        data["voltage_regulator"] = regs_rows
        isempty(srcs) ? delete!(data, "source") : (data["source"] = srcs)
        push!(dropped, "$(length(demoted)) external network injection(s) without the reference written as regulated PGM generators")
      end
      converted = Any[]
      already = Set(Int(r["node"]) for r in srcs)
      for row in gens_rows
        Int(row["node"]) in slack_nodes || continue
        # a node that already carries a source keeps it: PGM's source IS
        # Sparlectra's external network injection, and adding a second
        # reference there would double the infeed
        Int(row["node"]) in already && continue
        # the setpoint and the angle of the slack: a slack generator has no
        # regulator row (it is no PV unit), so they come from the prosumer;
        # 1.1.0 wrote u_ref = 1.0 and no angle for it
        ps = net.prosumpsVec[pos_of_id[Int(row["id"])]]
        reg = findfirst(r -> Int(r["regulated_object"]) == Int(row["id"]), regs_rows)
        u_ref = reg !== nothing ? Float64(get(regs_rows[reg], "u_ref", 1.0)) : (ps.vm_pu === nothing ? 1.0 : Float64(ps.vm_pu))
        src = Dict{String,Any}("id" => row["id"], "node" => row["node"], "status" => row["status"], "u_ref" => u_ref)
        ps.va_deg === nothing || (src["u_ref_angle"] = _scf_stable(ps.va_deg, deg2rad, rad2deg))
        push!(converted, src)
      end
      if !isempty(converted)
        converted_ids = Set(Int(r["id"]) for r in converted)
        filter!(r -> !(Int(r["id"]) in converted_ids), gens_rows)
        filter!(r -> !(Int(r["regulated_object"]) in converted_ids), regs_rows)
        append!(srcs, converted)
        sort!(srcs; by = r -> r["id"])
        data["source"] = srcs
        isempty(gens_rows) ? delete!(data, "sym_gen") : (data["sym_gen"] = gens_rows)
        isempty(regs_rows) ? delete!(data, "voltage_regulator") : (data["voltage_regulator"] = regs_rows)
        push!(dropped, "$(length(converted)) slack generator(s) rewritten as PGM sources")
      end
    end
    isempty(dropped) || @warn "exportSCF(strict_pgm = true): writing the plain power-grid-model dataset; this file does NOT carry $(join(dropped, ", "))" case = String(case_name)
    delete!(root, "sparlectra")
  end
  return root
end

# units = :pu: the branch and shunt parameters as the net holds them, in the
# pu block of each extra entry, and the declaration in meta. The data
# section keeps the SI view; build_net reads the pu block instead of it.
function _scf_write_pu_blocks!(spar::Dict{String,Any}, net::Net, ids::ScfIdMap)
  spar["meta"]["units"] = "pu"
  extra = spar["extra"]
  for i in eachindex(net.branchVec)
    id = get(ids.branch, i, nothing)
    id === nothing && continue
    br = net.branchVec[i]
    # base impedance, the same quantity the SI rows carry
    extra[string(id)]["pu"] = Dict{String,Any}("r_pu" => br.r_base_pu, "x_pu" => br.x_base_pu, "b_pu" => br.b_pu, "g_pu" => br.g_pu)
  end
  for (i, id) in ids.shunt
    y = net.shuntVec[i].y_pu_shunt
    extra[string(id)]["pu"] = Dict{String,Any}("g_pu" => real(y), "b_pu" => imag(y))
  end
  return nothing
end

# A case file must describe the EQUIPMENT, not a FACTS operating point: a
# series-FACTS control run stamps its compensated impedance onto r_pu/x_pu
# while r_base_pu/x_base_pu keep the physical value. Writing a compensated
# net would silently misrepresent the network, so it is a hard error.
# A typed winding sets r_pu/x_pu from its model at the live step (impedance
# correction, reactance curve). The file carries the base and the model, and
# the reader resolves the model values, so both the base pair (after
# restoreBaseImpedances!, or the :off write-back of a tap estimation started
# at a factor of 1) and the model pair describe the same equipment there.
function _scf_assert_base_impedances(net::Net)
  near(a, b) = isapprox(a, b; atol = 1e-12, rtol = 1e-9)
  for (i, br) in enumerate(net.branchVec)
    near(br.r_pu, br.r_base_pu) && near(br.x_pu, br.x_base_pu) && continue
    res = (br.taps_derived && br.tap_winding !== nothing) ? resolve_winding_taps(br.tap_winding; tap_changer_model = br.tap_correction) : nothing
    if res === nothing
      throw(ArgumentError("exportSCF: branch $(i) ($(getCompName(br.comp))) carries a FACTS-compensated impedance (r_pu/x_pu differ from r_base_pu/x_base_pu). A case file must describe the equipment, not an operating point; call restoreBaseImpedances!(net) before exporting."))
    end
    x_model = res.x_alpha === nothing ? br.x_base_pu * res.rx_factor : res.x_alpha
    near(br.r_pu, br.r_base_pu * res.rx_factor) && near(br.x_pu, x_model) && continue
    throw(ArgumentError("exportSCF: branch $(i) ($(getCompName(br.comp))) has r_pu/x_pu that match neither r_base_pu/x_base_pu nor its typed tap changer model at the live step. A case file must describe the equipment, not an operating point; call restoreBaseImpedances!(net) before exporting."))
  end
  return nothing
end

"""
    exportSCF(net; file, kwargs...) -> String

Write `net` as a Sparlectra Case Format file (`.scf.json`, issue #342) and
return the path. The `data` section is a valid power-grid-model input
dataset in SI units; everything Sparlectra adds (slack roles, tap changers
and their sets, names and source ids, measurement detail) lives under the
namespaced `sparlectra` key. Case-scope configuration travels in the case
configuration file next to the case (`write_case_config`), not inside it.

Ids are deterministic (component type, then name), so exporting the same
network twice produces byte-identical files and Git diffs stay readable.

Keyword arguments:
- `case_name`, `source_format`, `source_reference`, `notes`: `meta` fields;
  `case_name` defaults to the network name.
- `f_nom`: system frequency in Hz, written as `meta.f_nom` and used to
  turn the line susceptance into the capacitance `c1`; default
  `net.nominal_frequency_hz`.
- `intended_calculations`: the contract of the file (default
  `["power_flow"]`).
- `measurement_provenance`: what is known about the measurement set (`noise`,
  `generator`, `seed`); it lands in `sparlectra.measurements.provenance` and
  is what tells a reader that a set is ideal rather than measured.
- `scenarios`, `short_circuit`: study definitions written as the
  `sparlectra.scenarios` and `sparlectra.short_circuit` blocks (the
  document form of [`scenario_set_dict`](@ref) for scenarios).
- `include_start_state`: write the current bus voltages as START values
  (never as results). Off by default, because a stale start state on an
  edited net is worse than none.
- `strict_pgm`: write ONLY the power-grid-model input dataset, without the
  namespaced `sparlectra` block, for a consumer that reads PGM and nothing
  else. Everything that block carries is then absent from the file,
  `meta.f_nom` included; the export names what it dropped in a warning.
  Off by default.
- `units`: `:si` (default) or `:pu`. With `:pu` the file declares
  `meta.units = "pu"` and carries the branch and shunt parameters per unit
  in the `pu` block of their `sparlectra.extra` entry, so a network that
  was built from per-unit data (MATPOWER) reads back bit for bit. The
  `data` section stays the SI view. Not combinable with `strict_pgm`.

Throws an `ArgumentError` when the network carries FACTS-compensated
impedances (call `restoreBaseImpedances!` first).
"""
function exportSCF(net::Net; file::AbstractString, kwargs...)::String
  return write_scf_json(net_to_scfcase(net; kwargs...), String(file))
end

"""
    net_to_scfcase(net; kwargs...) -> SCFCase

The typed case of `net`: what [`exportSCF`](@ref)
writes, as the in-memory [`SCFCase`](@ref). Takes the same keyword
arguments as [`exportSCF`](@ref); pure, the network is not modified. The
document assembly stays the deterministic dict builder (`net_to_scf`),
converted once at the end, so the typed form and the file bytes cannot
diverge.
"""
net_to_scfcase(net::Net; kwargs...)::SCFCase = scfcase_from_root(net_to_scf(net; kwargs...))
