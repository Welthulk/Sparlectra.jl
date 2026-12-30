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

# file: lib/SparlectraAdapters/src/cgmes/cgmes_export.jl
# purpose: CGMES 2.4.15 (RDF/XML) exporter for a Sparlectra Net: EQ, TP,
#          and SSH profiles covering buses, AC lines (incl. optional
#          zero-sequence attributes), two-winding transformers (fixed
#          effective ratio via end ratedU, phase shift as a single-step
#          linear phase tap changer), loads, machines, injections,
#          shunts and bus links (Breakers), plus the SSH operating point
#          and the SV state. The state of an imported net against its
#          delivered EQ is written by cgmes_state_export.jl.
#
# Object identity: every exported object resolves its mRID through
# `_cgmesId(net, key)` with a structural key (see cgmes_keys.jl). For nets
# imported from CGMES the importer has recorded the original mRIDs under the
# same keys, so the export reuses them; for all other nets deterministic
# uuid5 ids are minted from the key string. Renaming a component therefore
# never changes its exported mRID. Only structural changes do.
#
# Not produced (announced per unit via notices where applicable):
# tap-changer/controller machinery beyond the flattened ratio and shift.
#
# Accuracy note: class/attribute names follow CGMES 2.4.15 (cim16). Validate
# against the ENTSO-E test models before production use; individual profiles
# may require additional mandatory fields.

import UUIDs
import Dates

# Fixed namespace for deterministic mRIDs (uuid5). Same structural key
# => identical UUID on every export (roundtrip-/diff-stable).
const CGMES_UUID_NAMESPACE = UUIDs.UUID("6ba7b810-9dad-11d1-80b4-00c04fd430c8")

# RDF_NS / MD_NS / CIM16_NS come from cgmes_schema.jl (shared with the reader).
const EQ_PROFILES = [
  "http://entsoe.eu/CIM/EquipmentCore/3/1",
  "http://entsoe.eu/CIM/EquipmentShortCircuit/3/1",
  "http://entsoe.eu/CIM/EquipmentOperation/3/1",
]
const TP_PROFILES = ["http://entsoe.eu/CIM/Topology/4/1"]
const SSH_PROFILES = ["http://entsoe.eu/CIM/SteadyStateHypothesis/1/1"]
const SV_PROFILES = ["http://entsoe.eu/CIM/StateVariables/4/1"]

"""
    CGMESLineShortCircuit

Zero-sequence/short-circuit data for one line, for the EquipmentShortCircuit
profile. Physical units (Ohm, Siemens, °C). Only written when supplied. No
zero-sequence values are invented from positive-sequence data.
"""
Base.@kwdef struct CGMESLineShortCircuit
  r0_ohm::Float64
  x0_ohm::Float64
  b0ch_S::Float64 = 0.0
  g0ch_S::Float64 = 0.0
  endTemperature_C::Union{Nothing,Float64} = nothing
end

# ---------------------------------------------------------------------------
# Identity resolution
# ---------------------------------------------------------------------------

# Resolve the mRID for a structural key: reuse the recorded id (CGMES import)
# or mint a deterministic uuid5 from the key and record it on the net, so a
# later export of the same net stays identical.
function _cgmesId(net::Sparlectra.Net, key::AbstractString)::String
  return get!(net.cgmes_ids, String(key)) do
    string(UUIDs.uuid5(CGMES_UUID_NAMESPACE, String(key)))
  end
end

# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------

function xmlEscape(s::AbstractString)
  s = replace(s, "&" => "&amp;")
  s = replace(s, "<" => "&lt;")
  s = replace(s, ">" => "&gt;")
  s = replace(s, "\"" => "&quot;")
  return s
end

# rounded under Sparlectra.with_export_significant_digits
fmtVal(x::Real) = string(Sparlectra._export_float(x))

# write `<cim:TAG>value</cim:TAG>` only when the value is known
_optNum(io::IO, tag::AbstractString, v::Union{Nothing,Real}) = v === nothing ? nothing : println(io, "    <cim:", tag, ">", fmtVal(v), "</cim:", tag, ">")
_optBool(io::IO, tag::AbstractString, v::Union{Nothing,Bool}) = v === nothing ? nothing : println(io, "    <cim:", tag, ">", v, "</cim:", tag, ">")

# harvested short-circuit source records by canonical mRID, per class: the
# writer matches them against the exported unit ids (which ARE the canonical
# source mRIDs for captured units)
function _scSourceByMrid(sc::Union{Nothing,CGMESShortCircuitData,Sparlectra.NativeShortCircuitData})
  bymrid = kind -> sc === nothing ? Dict{String,NamedTuple}() : Dict{String,NamedTuple}(cgmesCanonicalMrid(r.mrid) => r for r in getfield(sc, kind))
  records = kind -> sc === nothing ? NamedTuple[] : getfield(sc, kind)
  return (machines = bymrid(:synchronous_machines), enis = bymrid(:external_network_injections), asms = bymrid(:asynchronous_machines), machine_records = records(:synchronous_machines), eni_records = records(:external_network_injections), asm_records = records(:asynchronous_machines))
end

# The short-circuit record of an exported unit. A record harvested from a
# delivery carries the unit's mRID. A record of another source (the feeder
# of a case file, the generators of a PowSyBl import) has an id of its own:
# it belongs to the unit of its bus that carries its name, or to the unit
# of its class on that bus when the bus has one record of the class.
function _scRecordOf(bymrid::Dict{String,NamedTuple}, records, rec, bus::AbstractString)
  hit = get(bymrid, rec.id, nothing)
  hit === nothing || return hit
  on_bus = [r for r in records if r.bus !== nothing && String(r.bus) == bus]
  isempty(on_bus) && return nothing
  named = [r for r in on_bus if r.name !== nothing && String(r.name) == rec.name]
  length(named) == 1 && return named[1]
  return length(on_bus) == 1 ? on_bus[1] : nothing
end

# The CIM class of the GeneratingUnit an exported machine is written with:
# the wind or solar class its short-circuit record names (`converter_unit`,
# set by the CGMES and the IIDM import), else the plain GeneratingUnit.
function _exportUnitClass(sm_sc)::String
  u = (sm_sc !== nothing && hasproperty(sm_sc, :converter_unit)) ? sm_sc.converter_unit : nothing
  return u in ("WindGeneratingUnit", "SolarGeneratingUnit") ? String(u) : "GeneratingUnit"
end

# WindGeneratingUnit.windGenUnitType is mandatory in CGMES 2.4.15: the
# delivered value where the record carries one, else onshore (a unit from
# an IIDM import or from a delivery without the attribute).
function _exportWindGenUnitType(sm_sc)::String
  t = (sm_sc !== nothing && hasproperty(sm_sc, :windGenUnitType)) ? sm_sc.windGenUnitType : nothing
  return t in ("onshore", "offshore") ? String(t) : "onshore"
end

function writeXmlHeader(io::IO, created::Dates.DateTime)
  println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
  # tool provenance; the stamp is the export date (`created` keyword), so a
  # pinned `created` keeps the file byte-reproducible
  println(io, "<!-- Generated by Sparlectra.jl v$(Sparlectra.version()) on $(Dates.format(created, "yyyy-mm-ddTHH:MM:SSZ")) -->")
  println(io, "<rdf:RDF xmlns:cim=\"$(CIM16_NS)\" xmlns:md=\"$(MD_NS)\" xmlns:rdf=\"$(RDF_NS)\">")
end

function writeFullModel(io::IO, modelId::AbstractString, profiles::Vector{String}, dependentOn::Vector{String}, created::Dates.DateTime)
  # One timestamp drives both header fields, with a caller-supplied `created`
  # the whole file becomes byte-reproducible.
  stamp = Dates.format(created, "yyyy-mm-ddTHH:MM:SSZ")
  println(io, "  <md:FullModel rdf:about=\"urn:uuid:$(modelId)\">")
  println(io, "    <md:Model.scenarioTime>$(stamp)</md:Model.scenarioTime>")
  println(io, "    <md:Model.created>$(stamp)</md:Model.created>")
  println(io, "    <md:Model.description>Sparlectra.jl v$(Sparlectra.version()) export</md:Model.description>")
  println(io, "    <md:Model.version>1</md:Model.version>")
  for p in profiles
    println(io, "    <md:Model.profile>$(p)</md:Model.profile>")
  end
  for d in dependentOn
    println(io, "    <md:Model.DependentOn rdf:resource=\"urn:uuid:$(d)\"/>")
  end
  println(io, "    <md:Model.modelingAuthoritySet>http://sparlectra.local/</md:Model.modelingAuthoritySet>")
  println(io, "  </md:FullModel>")
end

# Shared collection context so the EQ, TP, and SSH profiles use the same
# mRIDs. Trafo/prosumer/shunt records are precomputed NamedTuples because all
# three profile writers need consistent slices of the same data.
struct CGMESContext
  netName::String
  idx2busName::Dict{Int,String}
  baseVoltageIds::Dict{Float64,String}    # vn_kV -> mRID BaseVoltage
  voltageLevelIds::Dict{Float64,String}   # vn_kV -> mRID VoltageLevel
  substationId::String
  regionId::String
  subRegionId::String
  topoNodeIds::Dict{Int,String}           # busIdx -> mRID TopologicalNode
  lineTerminalIds::Vector{NTuple{2,String}} # per line (Terminal1, Terminal2)
  lineIds::Vector{String}                 # mRID ACLineSegment per net.linesAC index
  lineContainerIds::Vector{String}        # mRID cim:Line container per line
  lineBranchIdx::Vector{Int}              # per line: index of its branch in net.branchVec
  lineSymmetricArm::Vector{Union{Nothing,ComplexF64}} # per line: the terminal arm (pu) written on the segment when the two arms differ, nothing for a symmetric line
  lineEquivalent::Vector{Bool}            # per line: written as EquivalentBranch (imported as one)
  equivalentNetworkId::Union{Nothing,String} # container of the exported EquivalentBranch objects, nothing without any
  trafoRecs::Vector{NamedTuple}           # one record per exported 2W transformer branch
  trafo3Recs::Vector{NamedTuple}          # one record per reassembled 3W transformer (star group)
  starAuxBuses::Set{Int}                  # star buses consumed by trafo3Recs, no TN/SvVoltage
  prosumerRecs::Vector{NamedTuple}        # one record per exported prosumer
  shuntRecs::Vector{NamedTuple}           # one record per exported shunt
  linkRecs::Vector{NamedTuple}            # one record per exported bus link (Breaker)
  tapCtrlRecs::Vector{NamedTuple}         # one record per exported tap-changer control group (#322)
  notices::Vector{String}                 # what was NOT exported, one line each
  eqModelId::String
  tpModelId::String
  sshModelId::String
  svModelId::String
end

function _exportBusName(idx2busName::Dict{Int,String}, busIdx::Int)
  return get(idx2busName, busIdx, string("Bus_", busIdx))
end

function buildContext(net::Sparlectra.Net)
  idx2busName = Dict{Int,String}(v => k for (k, v) in net.busDict)

  # Every id resolution is collected so the duplicate guard can name BOTH
  # keys that map to a colliding mRID.
  claimed = Pair{String,String}[]
  claim(key) = begin
    id = _cgmesId(net, key)
    push!(claimed, key => id)
    return id
  end

  baseVoltageIds = Dict{Float64,String}()
  voltageLevelIds = Dict{Float64,String}()
  for node in net.nodeVec
    vn = node.comp.cVN
    if !haskey(baseVoltageIds, vn)
      baseVoltageIds[vn] = claim(cgmesKeyBaseVoltage(vn))
      voltageLevelIds[vn] = claim(cgmesKeyVoltageLevel(vn))
    end
  end

  topoNodeIds = Dict{Int,String}()
  for node in net.nodeVec
    busName = _exportBusName(idx2busName, node.busIdx)
    topoNodeIds[node.busIdx] = claim(cgmesKeyTopologicalNode(busName))
  end

  notices = String[]
  lineTerminalIds = NTuple{2,String}[]
  lineIds = String[]
  lineContainerIds = String[]
  lineEquivalent = Bool[]
  lineBranchIdx = _cgmesLineBranchIdx(net, idx2busName)
  parallel = Dict{Tuple{String,String},Int}()
  for (i, line) in enumerate(net.linesAC)
    busA = _exportBusName(idx2busName, line.comp.cFrom_bus)
    busB = _exportBusName(idx2busName, line.comp.cTo_bus)
    k = cgmesNextParallelIndex!(parallel, busA, busB)
    # a line the importer built from an EquivalentBranch (its key is
    # recorded) goes back out as one; that class has no charging, so a line
    # that carries some keeps the ACLineSegment class
    eqbKey = cgmesKeyEquivalentBranch(busA, busB, k)
    if haskey(net.cgmes_ids, eqbKey)
      br = net.branchVec[lineBranchIdx[i]]
      if iszero(br.g_from_pu) && iszero(br.b_from_pu) && iszero(br.g_to_pu) && iszero(br.b_to_pu)
        push!(lineEquivalent, true)
        push!(lineIds, claim(eqbKey))
        push!(lineContainerIds, "")
        push!(lineTerminalIds, (claim(cgmesKeyTerminal(eqbKey, 1)), claim(cgmesKeyTerminal(eqbKey, 2))))
        continue
      end
      push!(notices, "line $(line.comp.cName): imported as EquivalentBranch, exported as ACLineSegment because it carries a charging admittance")
    end
    aclKey = cgmesKeyACLineSegment(busA, busB, k)
    push!(lineEquivalent, false)
    push!(lineIds, claim(aclKey))
    push!(lineContainerIds, claim(cgmesKeyLineContainer(busA, busB, k)))
    push!(lineTerminalIds, (claim(cgmesKeyTerminal(aclKey, 1)), claim(cgmesKeyTerminal(aclKey, 2))))
  end

  # an ACLineSegment carries ONE charging value (bch, gch), which reads
  # back in two halves. A line whose two terminal arms differ (the
  # network-side admittance of a dangling line) therefore writes the
  # symmetric part on the segment and the excess of each terminal as a
  # LinearShuntCompensator at that bus, the rule of the MATPOWER export:
  # the Y-bus of the delivery is the one of the network. What the delivery
  # cannot say is that the compensator belongs to the line (an outage of
  # the line leaves it in place), and the export names every such line.
  # The 2W transformers follow the same rule (_collectTrafoRecs); their
  # excess joins this list.
  lineSymmetricArm = Union{Nothing,ComplexF64}[nothing for _ in net.linesAC]
  branchExcess = NamedTuple[]
  for (i, k) in enumerate(lineBranchIdx)
    br = net.branchVec[k]
    (abs(br.g_from_pu - br.g_to_pu) > 1e-12 || abs(br.b_from_pu - br.b_to_pu) > 1e-12) || continue
    gsym = _cgmesSymmetricArm(br.g_from_pu, br.g_to_pu)
    bsym = _cgmesSymmetricArm(br.b_from_pu, br.b_to_pu)
    lineSymmetricArm[i] = complex(gsym, bsym)
    for (busIdx, y) in ((Int(br.fromBus), complex(br.g_from_pu - gsym, br.b_from_pu - bsym)), (Int(br.toBus), complex(br.g_to_pu - gsym, br.b_to_pu - bsym)))
      iszero(y) && continue
      push!(branchExcess, (busIdx = busIdx, y_pu = y, name = string(br.comp.cName, "_shunt"), in_service = br.status == 1))
      push!(notices, "line $(br.comp.cName): the terminal shunt arms differ; the symmetric part is exported on the line and the excess as a LinearShuntCompensator at bus $(_exportBusName(idx2busName, busIdx)), which an outage of the line leaves in place")
    end
  end
  trafoRecs, trafo3Recs, starAuxBuses = _collectTrafoRecs(net, idx2busName, claim, notices, branchExcess)
  prosumerRecs = _collectProsumerRecs(net, idx2busName, claim, notices)
  shuntRecs = _collectShuntRecs(net, idx2busName, claim, branchExcess)
  linkRecs = _collectLinkRecs(net, idx2busName, claim)
  tapCtrlRecs = _collectTapControlRecs(net, trafoRecs, claim, notices)
  # one EquivalentNetwork holds every exported EquivalentBranch
  equivalentNetworkId = (any(lineEquivalent) || any(r -> r.equivalent, trafoRecs)) ? claim("EQUIVALENT_NETWORK") : nothing

  substationId = claim("SUBSTATION")
  regionId = claim("REGION")
  subRegionId = claim("SUBREGION")
  # The FullModel ids are minted from the net name plus the profile, not
  # from the profile alone: a fixed key gave every exported model the same
  # EQ id, and the Web UI binds measurement tables to a CGMES case by that
  # id. The id is still recorded under MODEL|<profile>, so a repeated export
  # of the same net stays byte-identical.
  modelId(profile) = begin
    key = cgmesKeyModel(profile)
    id = get!(net.cgmes_ids, key) do
      string(UUIDs.uuid5(CGMES_UUID_NAMESPACE, string(key, "|", net.name)))
    end
    push!(claimed, key => id)
    return id
  end
  eqModelId = modelId("EQ")
  tpModelId = modelId("TP")
  sshModelId = modelId("SSH")
  svModelId = modelId("SV")

  _assertUniqueIds(claimed)

  return CGMESContext(net.name, idx2busName, baseVoltageIds, voltageLevelIds, substationId, regionId, subRegionId, topoNodeIds, lineTerminalIds, lineIds, lineContainerIds, lineBranchIdx, lineSymmetricArm, lineEquivalent, equivalentNetworkId, trafoRecs, trafo3Recs, starAuxBuses, prosumerRecs, shuntRecs, linkRecs, tapCtrlRecs, notices, eqModelId, tpModelId, sshModelId, svModelId)
end

# Regulated tap groups (#322, export half): one shared TapChangerControl
# per active voltage tap controller. The master's AND every follower's
# RatioTapChanger reference the SAME control mRID and carry
# controlEnabled = true in SSH, so a reimport regroups them (the importer
# dedups by the shared TapChangerControl mRID; a follower with
# controlEnabled = false would stay FIXED instead of joining the group).
# The regulated bus travels as the control's Terminal reference; target
# and deadband are written in kV in SSH (the importer divides by the
# terminal bus's vn and halves the deadband).
function _collectTapControlRecs(net::Sparlectra.Net, trafoRecs::Vector{NamedTuple}, claim, notices::Vector{String})
  recs = NamedTuple[]
  recByBranch = Dict{Int,NamedTuple}(Int(r.branchIdx) => r for r in trafoRecs)
  for c in Sparlectra.tap_controllers(net)
    c.enabled || continue
    c.mode == :voltage || continue
    c.control_ratio || continue
    c.target_bus === nothing && continue
    c.target_vm_pu === nothing && continue
    mbr = Sparlectra.find_trafo_branch(net, c.trafo)
    members = Int[Int(mbr.branchIdx)]
    for fname in c.followers
      push!(members, Int(Sparlectra.find_trafo_branch(net, fname).branchIdx))
    end
    memberRtcIds = String[]
    ok = true
    for bidx in members
      r = get(recByBranch, bidx, nothing)
      if r === nothing || r.rtc === nothing
        ok = false
        break
      end
      push!(memberRtcIds, String(r.rtc.rtcId))
    end
    if !ok
      push!(notices, "tap controller of $(c.trafo) not exported (a group member has no exported ratio-tap machinery)")
      continue
    end
    tb = Sparlectra.geNetBusIdx(net = net, busName = c.target_bus)
    # control terminal: a transformer terminal sitting on the target bus
    # (the importer resolves the regulated bus through the terminal's TP
    # node); prefer the master's own terminal
    mrec = recByBranch[Int(mbr.branchIdx)]
    termId = mrec.fromIdx == tb ? mrec.terminalIds[1] : (mrec.toIdx == tb ? mrec.terminalIds[2] : nothing)
    if termId === nothing
      for r in trafoRecs
        r.equivalent && continue
        if r.fromIdx == tb
          termId = r.terminalIds[1]
          break
        elseif r.toIdx == tb
          termId = r.terminalIds[2]
          break
        end
      end
    end
    if termId === nothing
      push!(notices, "tap controller of $(c.trafo) not exported (no transformer terminal on target bus $(c.target_bus))")
      continue
    end
    vn = Sparlectra.getNodeVn(net.nodeVec[tb])
    push!(
      recs,
      (
        tccId = claim(string("TCC|", c.trafo)),
        name = string(c.trafo, "_TCC"),
        terminalId = String(termId),
        target_kV = c.target_vm_pu * vn,
        deadband_kV = c.deadband_vm_pu * vn * 2.0,
        memberRtcIds = memberRtcIds,
      ),
    )
  end
  return recs
end

# Bus links export as closed Breakers (the retained-switch model the importer
# maps back to addLink!). An out-of-service link exports open; the importer
# then keeps the buses separate, which is the same electrical result.
function _collectLinkRecs(net::Sparlectra.Net, idx2busName::Dict{Int,String}, claim)
  recs = NamedTuple[]
  counter = Dict{Tuple{String,String},Int}()
  for lnk in net.linkVec
    busA = _exportBusName(idx2busName, Int(lnk.fromBus))
    busB = _exportBusName(idx2busName, Int(lnk.toBus))
    pair = _cgmesTrafoPairKey(busA, busB)
    k = cgmesNextBusEquipmentIndex!(counter, "LNK", pair)
    key = cgmesKeyBusEquipment("LNK", pair, k)
    push!(
      recs,
      (
        id = claim(key),
        terminalIds = (claim(cgmesKeyTerminal(key, 1)), claim(cgmesKeyTerminal(key, 2))),
        fromIdx = Int(lnk.fromBus),
        toIdx = Int(lnk.toBus),
        name = lnk.cName,
        open = lnk.status != 1,
        i_max_ka = lnk.iMax_kA,
      ),
    )
  end
  return recs
end

# One record per transformer branch. The branch carries what the solver
# actually uses (pu impedance on the to-side base, effective ratio, shift), so
# every transformer variant (physical windings, PI-model imports, star legs
# of a 3W import) exports uniformly. The effective ratio is written as
# ratedU1 = ratio · vn1 with ratedU2 = vn2: the importer's reconstruction
# (ratedU1/ratedU2)/(vn1/vn2) then reproduces exactly the solved ratio, tap
# positions flattened in.
# live solver values of a transformer branch (calcBranchRatio semantics)
_liveRatio(br)::Float64 = br.ratio == 0.0 ? 1.0 : br.tap_ratio
_liveShift(br)::Float64 = br.ratio == 0.0 ? 0.0 : br.phase_shift_deg

# The delivered r, x and (asymmetric) r21, x21 in ohm of a branch built from
# an EquivalentBranch, while the branch still is the model the importer
# built from them; `nothing` without a record or when the branch changed
# since. `differs` says that the model is not exact (|z21| other than |z12|,
# built with the geometric mean).
function _ebDeliveredValues(net::Sparlectra.Net, br)
  m = get(net.equivalent_branch_metadata, Int(br.branchIdx), nothing)
  m === nothing && return nothing
  topu(r, x) = (p = Sparlectra.toPU_RXBG(r = r, x = x, v_kv = m.vn_kV, baseMVA = net.baseMVA); complex(p[1], p[2]))
  z12 = topu(m.r, m.x)
  z21 = topu(m.r21, m.x21)
  st = m.stamped ? _ebPhaseStamp(z12, z21) : (phi = 0.0, zs = z12, y0f = 0.0im, y0t = 0.0im)
  ys = iszero(st.zs) ? 1.0 : abs(1 / st.zs)
  fits = abs(complex(br.r_pu, br.x_pu) - st.zs) <= 1e-9 * abs(st.zs) && abs(deg2rad(_liveShift(br)) - st.phi) <= 1e-12 &&
         _liveRatio(br) == 1.0 && abs(complex(br.g_from_pu, br.b_from_pu) - st.y0f) <= 1e-9 * ys && abs(complex(br.g_to_pu, br.b_to_pu) - st.y0t) <= 1e-9 * ys
  fits || return nothing
  return (r = m.r, x = m.x, r21x21 = m.stamped ? (m.r21, m.x21) : nothing, differs = m.stamped && abs(abs(z21) / abs(z12) - 1.0) > 1e-9)
end

_isStarBusName(idx2busName::Dict{Int,String}, busIdx::Int)::Bool = startswith(uppercase(_exportBusName(idx2busName, busIdx)), "AUX3WT")

# Detect 3W star groups: an AUX3WT star bus with exactly three transformer
# legs and nothing else attached. A leg runs star → side bus, or side bus →
# star when the importer built it with the tap at its own terminal. Returns
# star busIdx → leg indices into `branches`.
function _starGroups(net::Sparlectra.Net, idx2busName::Dict{Int,String}, branches)
  legs_at = Dict{Int,Vector{Int}}()
  for (i, br) in enumerate(branches)
    if _isStarBusName(idx2busName, Int(br.fromBus))
      push!(get!(Vector{Int}, legs_at, Int(br.fromBus)), i)
    elseif _isStarBusName(idx2busName, Int(br.toBus))
      push!(get!(Vector{Int}, legs_at, Int(br.toBus)), i)
    end
  end
  groups = Dict{Int,Vector{Int}}()
  for (aux, legs) in legs_at
    length(legs) == 3 || continue
    # nothing but the three legs may touch the star bus
    touches = count(br -> Int(br.fromBus) == aux || Int(br.toBus) == aux, net.branchVec)
    touches == 3 || continue
    any(ps -> Int(ps.comp.cFrom_bus) == aux, net.prosumpsVec) && continue
    any(sh -> Int(sh.busIdx) == aux, net.shuntVec) && continue
    groups[aux] = legs
  end
  return groups
end

function _collectTrafoRecs(net::Sparlectra.Net, idx2busName::Dict{Int,String}, claim, notices::Vector{String}, excess::Vector{NamedTuple} = NamedTuple[])
  recs = NamedTuple[]
  recs3 = NamedTuple[]
  starAux = Set{Int}()
  # PowerTransformer-built branches (Sparlectra._branch_build_kind: the
  # "2WT" marker of a generated name, or the transformer ratio of a branch
  # with a name of its own); the comp cTyp is the generic BranchC for all
  branch_idx = [bi for (bi, br) in enumerate(net.branchVec) if Sparlectra._branch_build_kind(br) === :transformer]
  branches = [net.branchVec[bi] for bi in branch_idx]
  if length(branches) != length(net.trafos)
    # branch/trafo pairing is positional; a mismatch means an unknown
    # construction path: exporting a guess would corrupt the file
    isempty(net.trafos) || push!(notices, "$(length(net.trafos)) transformer(s) not exported (unrecognized branch structure)")
    return recs, recs3, starAux
  end

  # Star groups whose importer reconstruction is EXACT become one 3W
  # transformer; every other group stays in the 2W star representation.
  # Reconstruction check: the importer places its star bus at the end-1 bus
  # voltage base and derives leg-k ratio (U1/Uk)/(vn_1/vn_k), which forces
  # vn_star == vn_1 and leg-1 ratio 1; the remaining ratios are free via the
  # end ratedU values.
  in_3w = Set{Int}()
  pt3_counter = Dict{Tuple{String,String},Int}()
  for (aux, legs) in sort(collect(_starGroups(net, idx2busName, branches)); by = first)
    lbrs = [branches[i] for i in legs]
    vn_aux = Sparlectra.getNodeVn(net.nodeVec[aux])
    # A leg built side bus → star (tap at its own terminal) is written as the
    # equivalent star → side leg at its live tap: inverse ratio, negated
    # shift, the impedance moved to the side through ratio², the admittance
    # through 1/ratio². The circuit is the same at this tap; the 3W export
    # carries no ratio tap machinery, so the tap is flattened either way.
    turned = [Int(br.toBus) == aux for br in lbrs]
    sides = [t ? Int(br.fromBus) : Int(br.toBus) for (t, br) in zip(turned, lbrs)]
    vns = [Sparlectra.getNodeVn(net.nodeVec[s]) for s in sides]
    ratios_eq = [t ? 1.0 / _liveRatio(br) : _liveRatio(br) for (t, br) in zip(turned, lbrs)]
    shifts_eq = [t ? -_liveShift(br) : _liveShift(br) for (t, br) in zip(turned, lbrs)]
    # The star point carries no shunt and no injection, so a common complex
    # factor on all three star-side ratios only rescales the star voltage:
    # dividing by the leg-1 value gives the leg-1 ratio 1 the importer
    # rebuilds, also when end 1 carries an off-neutral tap
    ratios = ratios_eq ./ ratios_eq[1]
    shifts = shifts_eq .- shifts_eq[1]
    # the unit name comes from the star bus name (leg components carry only
    # generic names): unique per unit, and a re-import recreates the same
    # star bus name from it
    name = replace(_exportBusName(idx2busName, aux), r"^(AUX3WT_|Aux3WT_)" => "")
    if !(isapprox(vn_aux, vns[1]; rtol = 1e-9) && isapprox(ratios[1], 1.0; rtol = 1e-9))
      push!(notices, "3W transformer $(name): star reconstruction not exact (leg-1 ratio $(ratios[1]), star base $(vn_aux)/$(vns[1]) kV), exported as star equivalent")
      continue
    end
    side_buses = [_exportBusName(idx2busName, s) for s in sides]
    k3 = cgmesNextBusEquipmentIndex!(pt3_counter, "PT3", join(sort(side_buses), "|"))
    pt3Key = cgmesKeyPowerTransformer3W(side_buses[1], side_buses[2], side_buses[3], k3)
    ends = NamedTuple[]
    for (e, br) in enumerate(lbrs)
      # the end value is the total of both arms on the end base: the CGMES
      # importer puts it at the star (from arm of a star → side leg, to arm
      # of a side → star leg) and a re-import puts it there again; an arm at
      # the side bus (other sources) is folded in and comes back at the star
      zf, yf = turned[e] ? (_liveRatio(br)^2, 1.0 / _liveRatio(br)^2) : (1.0, 1.0)
      r, x, b, g = Sparlectra.fromPU_RXBG(r_pu = br.r_pu * zf, x_pu = br.x_pu * zf, g_pu = (br.g_from_pu + br.g_to_pu) * yf, b_pu = (br.b_from_pu + br.b_to_pu) * yf, v_kv = vns[e], baseMVA = net.baseMVA)
      shift = shifts[e]
      push!(
        ends,
        (
          endId = claim(cgmesKeyTransformerEnd(pt3Key, e)),
          terminalId = claim(cgmesKeyTerminal(pt3Key, e)),
          # an end with a phase tap changer comes back as a side → star leg
          # with the tap at its from side, so the star → side shift enters
          # negated
          ptcId = shift == 0.0 ? nothing : claim(string(pt3Key, "|PTC", e)),
          angle = -shift,
          busIdx = sides[e],
          # the branch side of the exported terminal, for its SV flow
          side = turned[e] ? :from : :to,
          vn = vns[e],
          ratedU = e == 1 ? vn_aux : vns[e] / ratios[e],
          r = r,
          x = x,
          g = g,
          b = b,
          ratedS = br.sn_MVA,
          connected = br.status == 1,
          branchIdx = Int(br.branchIdx),
        ),
      )
    end
    # the 3W unit carries no tap machinery: an assumed middle position goes
    # out in the end ratios, named once for the unit
    which3 = filter(!isnothing, [Sparlectra._tap_step_assumed_text(br) for br in lbrs])
    if !isempty(which3)
      r3, p3 = any(w -> occursin("ratio", w), which3), any(w -> occursin("phase", w), which3)
      push!(notices, Sparlectra._tap_step_assumed_export_text(name, r3 && p3 ? "ratio and phase" : (r3 ? "ratio" : "phase")))
    end
    push!(recs3, (pt3Id = claim(pt3Key), ends = ends, name = name))
    push!(starAux, aux)
    union!(in_3w, legs)
  end

  pair_counter = Dict{Tuple{String,String},Int}()
  n_eb_differs = Ref(0)
  for (i, br) in enumerate(branches)
    i in in_3w && continue
    tf = net.trafos[i]
    busA = _exportBusName(idx2busName, Int(br.fromBus))
    busB = _exportBusName(idx2busName, Int(br.toBus))
    vn1 = Sparlectra.getNodeVn(net.nodeVec[br.fromBus])
    vn2 = Sparlectra.getNodeVn(net.nodeVec[br.toBus])
    name = tf.comp.cName
    k = cgmesNextParallelIndex!(pair_counter, busA, busB)
    # an EquivalentBranch across two voltage levels or with r21, x21 came in
    # as this branch with ratio 1, its impedance on the base of terminal 1
    # (the from bus) and, for r21, x21, the phase stamp (_ebPhaseStamp). It
    # goes back out as EquivalentBranch while the arms still fit the stamp:
    # with the delivered values while the branch still is their model
    # (_ebDeliveredValues), otherwise with z12 and z21 from the branch, which
    # carry the geometric mean of the two magnitudes
    eqbKey = cgmesKeyEquivalentBranchTransformer(busA, busB, k)
    if haskey(net.cgmes_ids, eqbKey)
      zz = _liveRatio(br) == 1.0 ? _ebFromPhaseStamp(deg2rad(_liveShift(br)), complex(br.r_pu, br.x_pu), complex(br.g_from_pu, br.b_from_pu), complex(br.g_to_pu, br.b_to_pu)) : nothing
      if zz !== nothing
        dv = _ebDeliveredValues(net, br)
        if dv !== nothing
          r, x, r21x21 = dv.r, dv.x, dv.r21x21
          dv.differs && (n_eb_differs[] += 1)
        else
          haskey(net.equivalent_branch_metadata, Int(br.branchIdx)) && push!(notices, "transformer $(name): imported as EquivalentBranch and changed since, exported with r, x, r21, x21 of the branch model")
          r, x, _, _ = Sparlectra.fromPU_RXBG(r_pu = real(zz.z12), x_pu = imag(zz.z12), v_kv = vn1, baseMVA = net.baseMVA)
          # r21, x21 only where they differ, as the importer reads them
          r21x21 = nothing
          if abs(zz.z21 - zz.z12) > 1e-9 * abs(zz.z12)
            r21, x21, _, _ = Sparlectra.fromPU_RXBG(r_pu = real(zz.z21), x_pu = imag(zz.z21), v_kv = vn1, baseMVA = net.baseMVA)
            r21x21 = (r21, x21)
          end
        end
        push!(
          recs,
          (
            equivalent = true,
            ptId = claim(eqbKey),
            terminalIds = (claim(cgmesKeyTerminal(eqbKey, 1)), claim(cgmesKeyTerminal(eqbKey, 2))),
            ptcId = nothing,
            rtc = nothing,
            fromIdx = Int(br.fromBus),
            toIdx = Int(br.toBus),
            vn1 = vn1,
            r = r,
            x = x,
            r21x21 = r21x21,
            name = name,
            branchIdx = Int(br.branchIdx),
            arm = nothing,
          ),
        )
        continue
      end
      push!(notices, "transformer $(name): imported as EquivalentBranch, exported as PowerTransformer because it carries a ratio or shunt arms that do not fit the phase stamp")
    end
    # the solver reads the LIVE tap fields (calcBranchRatio), not the nominal
    # construction values: a tap-controller run must export its final state
    eff_ratio = _liveRatio(br)
    shift = _liveShift(br)
    # a typed phase model in the CGMES regulating-vector convention exports
    # as its own class with its step (0.20.0, D8: :tabular as
    # PhaseTapChangerTabular, a linear origin is not reconstructed); ratedU1
    # then carries the NEUTRAL ratio, the importer applies the model on top.
    # A model in the from-side reciprocal convention (DTF, hand-built) has
    # no CGMES class with that sign, so it keeps the single-step linear
    # changer that carries the solved shift exactly.
    ptc_model = nothing
    if br.taps_derived && br.tap_winding !== nothing && br.tap_winding.phase_taps !== nothing
      w = br.tap_winding
      pm = w.phase_taps
      if pm.convention === :direct_regulating_vector && (w.shift_degree === nothing || w.shift_degree == 0.0)
        ptc_model = pm
        eff_ratio = w.ratio === nothing ? 1.0 : w.ratio
      end
    end
    r, x, _, _ = Sparlectra.fromPU_RXBG(r_pu = br.r_pu, x_pu = br.x_pu, g_pu = br.g_pu, b_pu = br.b_pu, v_kv = vn2, baseMVA = net.baseMVA)
    # The importer reads the magnetizing admittance of both ends back as
    # one total and puts half of it on each terminal arm (0.41.0). A branch
    # with equal arms writes each arm on its own end. A branch whose arms
    # differ (PowSyBl, an explicit split) writes the symmetric part,
    # the arm closer to zero, on both ends and the excess of each terminal
    # as a LinearShuntCompensator at that bus, the rule of the line export:
    # the from excess seen through |t|^2 (the arm sits behind the tap), the
    # to excess as it is. The delivery then has the Y-bus of the network;
    # an outage of the transformer leaves the compensator in place.
    arm = nothing
    gf_arm, bf_arm, gt_arm, bt_arm = br.g_from_pu, br.b_from_pu, br.g_to_pu, br.b_to_pu
    if abs(br.g_from_pu - br.g_to_pu) > 1e-12 || abs(br.b_from_pu - br.b_to_pu) > 1e-12
      gsym = _cgmesSymmetricArm(br.g_from_pu, br.g_to_pu)
      bsym = _cgmesSymmetricArm(br.b_from_pu, br.b_to_pu)
      arm = complex(gsym, bsym)
      t2 = abs2(Sparlectra.calcBranchRatio(br))
      for (busIdx, y) in ((Int(br.fromBus), complex(br.g_from_pu - gsym, br.b_from_pu - bsym) / t2), (Int(br.toBus), complex(br.g_to_pu - gsym, br.b_to_pu - bsym)))
        iszero(y) && continue
        push!(excess, (busIdx = busIdx, y_pu = y, name = string(br.comp.cName, "_shunt"), in_service = br.status == 1))
        push!(notices, "transformer $(name): the terminal shunt arms differ; the symmetric part is exported on the ends and the excess as a LinearShuntCompensator at bus $(_exportBusName(idx2busName, busIdx)), which an outage of the transformer leaves in place")
      end
      gf_arm, bf_arm, gt_arm, bt_arm = gsym, bsym, gsym, bsym
    end
    # the to arm is end 2 on the to-side base as it is; the from arm sits
    # behind the ratio on the to-side base and is referred to the end-1 base
    # with (ratedU2 / ratedU1)^2, the inverse of the importer's referral
    _, _, b_to, g_to = Sparlectra.fromPU_RXBG(r_pu = 0.0, x_pu = 0.0, g_pu = gt_arm, b_pu = bt_arm, v_kv = vn2, baseMVA = net.baseMVA)
    _, _, b_from_tobase, g_from_tobase = Sparlectra.fromPU_RXBG(r_pu = 0.0, x_pu = 0.0, g_pu = gf_arm, b_pu = bf_arm, v_kv = vn2, baseMVA = net.baseMVA)
    ptKey = cgmesKeyPowerTransformer(busA, busB, k)
    ratedS = br.sn_MVA !== nothing ? br.sn_MVA : tf.side1.ratedS
    # A winding with ratio-tap data re-exports its tap machinery (range,
    # neutral, current step); ratedU1 absorbs the exact residual so the live
    # solved ratio survives regardless of the step correction the importer
    # will re-apply (end-1 changers multiply the ratedU ratio, end-2 divide).
    rtc = nothing
    ratedU1 = eff_ratio * vn1
    tapside = tf.side1.taps !== nothing ? (1, tf.side1.taps) : (tf.side2.taps !== nothing ? (2, tf.side2.taps) : nothing)
    if tapside !== nothing
      side, taps = tapside
      corr = 1.0 + (taps.step - taps.neutralStep) * taps.tapStepPercent / 100.0
      if corr > 0.0
        ratedU1 = side == 1 ? ratedU1 / corr : ratedU1 * corr
        rtc = (rtcId = claim(string(ptKey, "|RTC")), side = side, low = taps.lowStep, high = taps.highStep, neutral = taps.neutralStep, step = taps.step, pct = taps.tapStepPercent, neutralU = taps.neutralU)
      end
    end
    # CGMES has no mark for a step that was not transferred: SSH carries the
    # assumed middle position as TapChanger.step, one notice per transformer
    which = Sparlectra._tap_step_assumed_text(br)
    which === nothing || push!(notices, Sparlectra._tap_step_assumed_export_text(name, which))
    push!(
      recs,
      (
        equivalent = false,
        ptId = claim(ptKey),
        endIds = (claim(cgmesKeyTransformerEnd(ptKey, 1)), claim(cgmesKeyTransformerEnd(ptKey, 2))),
        terminalIds = (claim(cgmesKeyTerminal(ptKey, 1)), claim(cgmesKeyTerminal(ptKey, 2))),
        # phase shift travels as a single-step linear phase tap changer on
        # end 1 (step 1, neutral 0, increment = shift), the importer's end-1
        # tap application adds it back unnegated
        ptcId = (shift == 0.0 && ptc_model === nothing) ? nothing : claim(string(ptKey, "|PTC")),
        ptc_model = ptc_model,
        ptc_table_id = ptc_model !== nothing && ptc_model.kind === :tabular ? claim(string(ptKey, "|PTCT")) : nothing,
        angle = shift,
        rtc = rtc,
        fromIdx = Int(br.fromBus),
        toIdx = Int(br.toBus),
        vn1 = vn1,
        vn2 = vn2,
        ratedU1 = ratedU1,
        ratedU2 = vn2,
        r = r,
        x = x,
        g1 = g_from_tobase * (vn2 / ratedU1)^2,
        b1 = b_from_tobase * (vn2 / ratedU1)^2,
        g2 = g_to,
        b2 = b_to,
        ratedS = ratedS,
        name = name,
        connected = br.status == 1,
        branchIdx = Int(br.branchIdx),
        # the terminal arm the delivery carries when the arms differ (the
        # excess flows through its compensator), nothing otherwise
        arm = arm,
      ),
    )
  end
  n_eb_differs[] == 0 || push!(notices, "$(n_eb_differs[]) EquivalentBranch object(s) with |z21| other than |z12|: r, x, r21, x21 exported as delivered, the branch model uses the geometric mean of |z12| and |z21|")
  return recs, recs3, starAux
end

# Concrete export class per prosumer, from the component-type marker the
# importers maintain (programmatic/MATPOWER nets carry the generic
# Generator/Load pair and classify as machine/load). A CGMES 3.0
# PowerElectronicsConnection has no class in 2.4.15. It goes out as an
# EquivalentInjection (:ei): a SynchronousMachine would change the class
# without a trace and give the unit a machine's short-circuit contribution
# on a re-import. The EquivalentInjection carries P, Q, the P and Q limits
# and the voltage regulation of 2.4.15 (regulationCapability in EQ,
# regulationStatus and regulationTarget in kV in SSH), no fault current.
# Its IdentifiedObject.description names the class (_PEC_EI_DESCRIPTION),
# so a re-import keeps the converter type and the short circuit flags the
# lost fault current instead of dropping it unnoticed.
function _prosumerExportKind(cTyp)::Union{Nothing,Symbol}
  (cTyp == Sparlectra.SynchronousMachine || cTyp == Sparlectra.Generator) && return :sm
  cTyp == Sparlectra.PowerElectronicsConnection && return :ei
  cTyp == Sparlectra.ExternalNetworkInjection && return :eni
  cTyp == Sparlectra.AsynchronousMachine && return :asm
  (cTyp == Sparlectra.Load || cTyp == Sparlectra.EnergyConsumer) && return :ec
  cTyp == Sparlectra.StaticVarCompensator && return :svc
  return nothing
end

function _collectProsumerRecs(net::Sparlectra.Net, idx2busName::Dict{Int,String}, claim, notices::Vector{String})
  recs = NamedTuple[]
  slackset = Set{Int}(net.slackVec)
  counter = Dict{Tuple{String,String},Int}()
  # A feeder record of the network (the external grid of a case file: its
  # short-circuit power at the reference bus) has no class of its own among
  # the units when the reference unit is typed as a generator. CGMES has
  # the class for it: the reference unit of such a bus is written as the
  # ExternalNetworkInjection the record describes, so the delivery carries
  # the short-circuit data the source case carries.
  feeder_buses = Set{String}(String(f.bus) for f in net.sc_sources.external_network_injections if f.bus !== nothing)
  eni_buses = Set{Int}(Int(ps.comp.cFrom_bus) for ps in net.prosumpsVec if ps.comp.cTyp == Sparlectra.ExternalNetworkInjection)
  feeder_written = Set{Int}()
  for ps in net.prosumpsVec
    kind = _prosumerExportKind(ps.comp.cTyp)
    busIdx = Int(ps.comp.cFrom_bus)
    bus = _exportBusName(idx2busName, busIdx)
    if kind === :sm && busIdx in slackset && bus in feeder_buses && !(busIdx in eni_buses) && !(busIdx in feeder_written) && Sparlectra.isSlack(ps)
      kind = :eni
      push!(feeder_written, busIdx)
    end
    if kind === nothing
      push!(notices, "$(ps.comp.cTyp) $(ps.comp.cName) at $(bus) not exported")
      continue
    end
    kindTag = kind === :sm ? "SM" : kind === :eni ? "ENI" : kind === :ei ? "EI" : kind === :asm ? "ASM" : kind === :svc ? "SVC" : "EC"
    k = cgmesNextBusEquipmentIndex!(counter, kindTag, bus)
    key = cgmesKeyBusEquipment(kindTag, bus, k)
    vn = ps.comp.cVN
    pv = something(ps.pVal, 0.0)
    qv = something(ps.qVal, 0.0)
    # CGMES load convention in SSH: machine-kind units consume with p > 0,
    # so injections stored injection-positive flip sign (EquivalentInjection
    # included, the importer negates its p and q)
    machine_kind = kind === :sm || kind === :eni || kind === :svc || kind === :ei
    rc_target_kV = (machine_kind && ps.isRegulated && ps.vm_pu !== nothing) ? ps.vm_pu * vn : nothing
    push!(
      recs,
      (
        kind = kind,
        id = claim(key),
        terminalId = claim(cgmesKeyTerminal(key, 1)),
        guId = kind === :sm ? claim(string(key, "|GU")) : nothing,
        # an EquivalentInjection regulates through its own attributes and
        # has no RegulatingControl object
        rcId = (rc_target_kV === nothing || kind === :ei) ? nothing : claim(string(key, "|RC")),
        busIdx = busIdx,
        vn = vn,
        name = ps.comp.cName,
        p_ssh = machine_kind ? -pv : pv,
        q_ssh = machine_kind ? -qv : qv,
        referencePriority = (kind === :sm || kind === :eni) ? _exportReferencePriority(ps, busIdx in slackset) : 0,
        rc_target_kV = rc_target_kV,
        ratedS = ps.ratedS,
        minQ = ps.minQ,
        maxQ = ps.maxQ,
        minP = ps.minP,
        maxP = ps.maxP,
        normalPF = ps.participationFactor,
      ),
    )
  end
  _noticeReferencePriorityConflict!(notices, recs, slackset, idx2busName)
  n_ei = count(r -> r.kind === :ei, recs)
  n_ei == 0 || push!(notices, "$(n_ei) PowerElectronicsConnection prosumer(s) written as EquivalentInjection with description $(_PEC_EI_DESCRIPTION) (CGMES 2.4.15 has no class for them; a re-import keeps them as converters without the fault current maxIFault and ratedS, so Ik''max in their island is flagged as a lower bound)")
  return recs
end

# The referencePriority a machine or network injection is written with
# (0.30.2): its stored priority where it states one, so a re-import carries
# the order of the network; a unit on a slack bus without one keeps the 1
# the export wrote before priorities were stored, which is what makes the
# re-import find the same slack (this export writes no SV angle reference).
_exportReferencePriority(ps, on_slack_bus::Bool)::Int = ps.referencePriority > 0 ? ps.referencePriority : (on_slack_bus ? 1 : 0)

# The importer takes the strongest referencePriority of the delivery as its
# slack. A unit off the slack buses that states a priority as strong as the
# slack's (or stronger) can therefore move the slack on a re-import; the
# export writes the stored values as they are and names the case instead of
# rewriting a priority the network states.
function _noticeReferencePriorityConflict!(notices::Vector{String}, recs, slackset::Set{Int}, idx2busName::Dict{Int,String})
  slack_prio = [r.referencePriority for r in recs if r.referencePriority > 0 && r.busIdx in slackset]
  isempty(slack_prio) && return nothing
  best = minimum(slack_prio)
  for r in recs
    (r.referencePriority > 0 && !(r.busIdx in slackset) && r.referencePriority <= best) || continue
    push!(notices, "referencePriority $(r.referencePriority) of $(r.name) at $(_exportBusName(idx2busName, r.busIdx)) is as strong as the slack's ($(best)): a re-import may take that bus as its slack")
  end
  return nothing
end

function _collectShuntRecs(net::Sparlectra.Net, idx2busName::Dict{Int,String}, claim, branchExcess::Vector{NamedTuple} = NamedTuple[])
  recs = NamedTuple[]
  counter = Dict{Tuple{String,String},Int}()
  # the terminal excess of lines and 2W transformers with unequal arms,
  # after the shunts of the network so that their keys keep the numbers
  # they had
  function excess!()
    for ex in branchExcess
      bus = _exportBusName(idx2busName, ex.busIdx)
      key = cgmesKeyBusEquipment("SH", bus, cgmesNextBusEquipmentIndex!(counter, "SH", bus))
      vn = net.nodeVec[ex.busIdx].comp.cVN
      push!(recs, (id = claim(key), terminalId = claim(cgmesKeyTerminal(key, 1)), busIdx = ex.busIdx, vn = vn, name = ex.name, gPerSection = vn > 0.0 ? real(ex.y_pu) * net.baseMVA / vn^2 : 0.0, bPerSection = vn > 0.0 ? imag(ex.y_pu) * net.baseMVA / vn^2 : 0.0, sections = ex.in_service ? 1 : 0))
    end
    return recs
  end
  for sh in net.shuntVec
    busIdx = Int(sh.busIdx)
    bus = _exportBusName(idx2busName, busIdx)
    k = cgmesNextBusEquipmentIndex!(counter, "SH", bus)
    key = cgmesKeyBusEquipment("SH", bus, k)
    vn = sh.vn_kV
    # invert the MATPOWER-style stamping: y_pu = (Gs + jBs)/baseMVA with
    # Gs/Bs in MW/MVAr at 1 pu → per-section admittance in S at vn
    Gs = real(sh.y_pu_shunt) * net.baseMVA
    Bs = imag(sh.y_pu_shunt) * net.baseMVA
    push!(
      recs,
      (
        id = claim(key),
        terminalId = claim(cgmesKeyTerminal(key, 1)),
        busIdx = busIdx,
        vn = vn,
        name = sh.comp.cName,
        gPerSection = vn > 0.0 ? Gs / vn^2 : 0.0,
        bPerSection = vn > 0.0 ? Bs / vn^2 : 0.0,
        sections = sh.status == 1 ? 1 : 0,
      ),
    )
  end
  return excess!()
end

# The branch of every line of net.linesAC, as an index into net.branchVec.
# A line and its branch are added together, so both vectors keep the same
# relative order: the branch of line i is the next branch after the one of
# line i-1 that joins the same two buses and is not a transformer winding.
# The name of a line plays no part (a renamed line keeps its branch). The
# charging values, the terminal states and the terminal flows of a line
# all come from its branch, so a line without one cannot be exported: the
# export stops before any file is opened instead of writing a guess.
function _cgmesLineBranchIdx(net::Sparlectra.Net, idx2busName::Dict{Int,String})::Vector{Int}
  idx = Int[]
  last = 0
  for (i, line) in enumerate(net.linesAC)
    from, to = Int(line.comp.cFrom_bus), Int(line.comp.cTo_bus)
    k = findnext(br -> Int(br.fromBus) == from && Int(br.toBus) == to && Sparlectra._branch_build_kind(br) !== :transformer, net.branchVec, last + 1)
    k === nothing && error("CGMES export: line $(i) ($(line.comp.cName), $(_exportBusName(idx2busName, from)) to $(_exportBusName(idx2busName, to))) has no branch in the network after branch $(last); lines and branches do not line up, export aborted, no files written")
    push!(idx, k)
    last = k
  end
  return idx
end

# The symmetric part of two terminal arms: the arm closer to zero, with its
# sign (the rule of the MATPOWER export).
_cgmesSymmetricArm(a::Float64, b::Float64)::Float64 = abs(a) <= abs(b) ? a : b

# Hard guard: two different structural keys must never share one mRID:
# writing such a file would produce invalid RDF (duplicate rdf:ID). Aborts
# before any file is opened.
function _assertUniqueIds(claimed::Vector{Pair{String,String}})
  seen = Dict{String,String}()
  for (key, id) in claimed
    other = get(seen, id, nothing)
    if other !== nothing && other != key
      error("CGMES export: mRID $(id) is assigned to both \"$(other)\" and \"$(key)\" in net.cgmes_ids. Export aborted, no files written")
    end
    seen[id] = key
  end
  return nothing
end

# single-step linear phase tap changer carrying a branch phase shift; the
# step position (1) lives in SSH
function _writeLinearPtc(io::IO, ptcId::AbstractString, name::AbstractString, endId::AbstractString, increment::Float64)
  println(io, "  <cim:PhaseTapChangerLinear rdf:ID=\"_$(ptcId)\">")
  println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(name))_PTC</cim:IdentifiedObject.name>")
  println(io, "    <cim:PhaseTapChanger.TransformerEnd rdf:resource=\"#_$(endId)\"/>")
  println(io, "    <cim:TapChanger.lowStep>0</cim:TapChanger.lowStep>")
  println(io, "    <cim:TapChanger.highStep>1</cim:TapChanger.highStep>")
  println(io, "    <cim:TapChanger.neutralStep>0</cim:TapChanger.neutralStep>")
  println(io, "    <cim:TapChanger.normalStep>1</cim:TapChanger.normalStep>")
  println(io, "    <cim:PhaseTapChangerLinear.stepPhaseShiftIncrement>$(fmtVal(increment))</cim:PhaseTapChangerLinear.stepPhaseShiftIncrement>")
  println(io, "  </cim:PhaseTapChangerLinear>")
end

# The CGMES class of a phase tap changer record: the typed model's class
# through the kind table, the single-step linear changer otherwise.
function _ptcClassName(model)::String
  model === nothing && return "PhaseTapChangerLinear"
  for row in Sparlectra.TAP_CHANGER_KIND_TABLE
    (row.source === :cgmes && row.kind === model.kind && row.name != "PhaseTapChangerLinear") && return row.name
  end
  return "PhaseTapChangerTabular"
end

# A typed phase tap changer (0.20.0): symmetrical and asymmetrical with
# their formula parameters (voltageStepIncrement back in percent,
# windingConnectionAngle), tabular with its table and points; the step
# position lives in SSH like the linear changer's.
function _writeTypedPtc(io::IO, ptcId::AbstractString, name::AbstractString, endId::AbstractString, model, tableId)
  cls = _ptcClassName(model)
  println(io, "  <cim:$(cls) rdf:ID=\"_$(ptcId)\">")
  println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(name))_PTC</cim:IdentifiedObject.name>")
  println(io, "    <cim:PhaseTapChanger.TransformerEnd rdf:resource=\"#_$(endId)\"/>")
  println(io, "    <cim:TapChanger.lowStep>$(model.lowStep)</cim:TapChanger.lowStep>")
  println(io, "    <cim:TapChanger.highStep>$(model.highStep)</cim:TapChanger.highStep>")
  println(io, "    <cim:TapChanger.neutralStep>$(model.neutralStep)</cim:TapChanger.neutralStep>")
  println(io, "    <cim:TapChanger.normalStep>$(model.step)</cim:TapChanger.normalStep>")
  if model.kind === :tabular
    println(io, "    <cim:PhaseTapChangerTabular.PhaseTapChangerTable rdf:resource=\"#_$(tableId)\"/>")
    println(io, "  </cim:$(cls)>")
    println(io, "  <cim:PhaseTapChangerTable rdf:ID=\"_$(tableId)\">")
    println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(name))_PTCT</cim:IdentifiedObject.name>")
    println(io, "  </cim:PhaseTapChangerTable>")
    for (k, pt) in enumerate(model.table)
      println(io, "  <cim:PhaseTapChangerTablePoint rdf:ID=\"_$(tableId)_$(k)\">")
      println(io, "    <cim:TapChangerTablePoint.step>$(pt.step)</cim:TapChangerTablePoint.step>")
      println(io, "    <cim:TapChangerTablePoint.ratio>$(fmtVal(pt.ratio))</cim:TapChangerTablePoint.ratio>")
      println(io, "    <cim:PhaseTapChangerTablePoint.angle>$(fmtVal(pt.angle_deg))</cim:PhaseTapChangerTablePoint.angle>")
      println(io, "    <cim:PhaseTapChangerTablePoint.PhaseTapChangerTable rdf:resource=\"#_$(tableId)\"/>")
      println(io, "  </cim:PhaseTapChangerTablePoint>")
    end
    return nothing
  end
  model.voltage_step_increment === nothing || println(io, "    <cim:PhaseTapChangerNonLinear.voltageStepIncrement>$(fmtVal(100.0 * model.voltage_step_increment))</cim:PhaseTapChangerNonLinear.voltageStepIncrement>")
  model.x_min === nothing || println(io, "    <cim:PhaseTapChangerNonLinear.xMin>$(fmtVal(model.x_min))</cim:PhaseTapChangerNonLinear.xMin>")
  model.x_max === nothing || println(io, "    <cim:PhaseTapChangerNonLinear.xMax>$(fmtVal(model.x_max))</cim:PhaseTapChangerNonLinear.xMax>")
  if model.kind === :asymmetrical
    println(io, "    <cim:PhaseTapChangerAsymmetrical.windingConnectionAngle>$(fmtVal(something(model.winding_connection_angle_deg, 90.0)))</cim:PhaseTapChangerAsymmetrical.windingConnectionAngle>")
  end
  println(io, "  </cim:$(cls)>")
  return nothing
end

# The rating of line i (sn_MVA of its branch) as a permanent current limit
# on each terminal, I = S / (sqrt(3) * U_n) in A, and the current limit of a
# bus link the same way: one OperationalLimitSet per terminal with one
# CurrentLimit of the type PATL
# (_writePatlLimitType, written once before the lines). Ids are uuid5 over
# the terminal id, so an export stays byte-reproducible.
_lineRating(net::Sparlectra.Net, ctx::CGMESContext, i::Int) = net.branchVec[ctx.lineBranchIdx[i]].sn_MVA
_patlTypeId(ctx::CGMESContext) = _svObjectId("OperationalLimitType", string("PATL|", ctx.netName))

# The one OperationalLimitType of the limits, when any line or link is rated.
# It carries no entsoe limitType (the header declares no entsoe namespace);
# the importer takes a type without acceptableDuration named PATL as
# permanent.
function _writePatlLimitType(io::IO, ctx::CGMESContext, net::Sparlectra.Net)
  any(i -> (s = _lineRating(net, ctx, i); s !== nothing && s > 0.0), eachindex(net.linesAC)) || any(rec -> rec.i_max_ka !== nothing, ctx.linkRecs) || return nothing
  println(io, "  <cim:OperationalLimitType rdf:ID=\"_$(_patlTypeId(ctx))\">")
  println(io, "    <cim:IdentifiedObject.name>PATL</cim:IdentifiedObject.name>")
  println(io, "    <cim:OperationalLimitType.direction rdf:resource=\"$(CIM16_NS)OperationalLimitDirectionKind.absoluteValue\"/>")
  println(io, "  </cim:OperationalLimitType>")
  return nothing
end

function _writeLineCurrentLimits(io::IO, ctx::CGMESContext, net::Sparlectra.Net, i::Int, lname::AbstractString, vn::Float64)
  s = _lineRating(net, ctx, i)
  (s === nothing || !(s > 0.0) || !(vn > 0.0)) && return nothing
  return _writeCurrentLimits(io, ctx, ctx.lineTerminalIds[i], lname, s * 1000.0 / (sqrt(3.0) * vn))
end

function _writeCurrentLimits(io::IO, ctx::CGMESContext, terminalIds, lname::AbstractString, i_a::Float64)
  typeId = _patlTypeId(ctx)
  for (seq, termId) in enumerate(terminalIds)
    setId = _svObjectId("OperationalLimitSet", termId)
    println(io, "  <cim:OperationalLimitSet rdf:ID=\"_$(setId)\">")
    println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(lname))_T$(seq)_Ratings</cim:IdentifiedObject.name>")
    println(io, "    <cim:OperationalLimitSet.Terminal rdf:resource=\"#_$(termId)\"/>")
    println(io, "  </cim:OperationalLimitSet>")
    println(io, "  <cim:CurrentLimit rdf:ID=\"_$(_svObjectId("CurrentLimit", termId))\">")
    println(io, "    <cim:IdentifiedObject.name>PATL</cim:IdentifiedObject.name>")
    println(io, "    <cim:OperationalLimit.OperationalLimitSet rdf:resource=\"#_$(setId)\"/>")
    println(io, "    <cim:OperationalLimit.OperationalLimitType rdf:resource=\"#_$(typeId)\"/>")
    println(io, "    <cim:CurrentLimit.value>$(fmtVal(i_a))</cim:CurrentLimit.value>")
    println(io, "  </cim:CurrentLimit>")
  end
  return nothing
end

# One EquivalentBranch with its two terminals: r and x in Ohm on the base
# voltage `vn` of terminal 1, no charging; r21 and x21 on the same base when
# given, left out otherwise, which CGMES reads as equal to r and x.
function _writeEquivalentBranch(io::IO, ctx::CGMESContext, id::AbstractString, name::AbstractString, r::Float64, x::Float64, vn::Float64, terminalIds::NTuple{2,String}; r21x21::Union{Nothing,NTuple{2,Float64}} = nothing)
  println(io, "  <cim:EquivalentBranch rdf:ID=\"_$(id)\">")
  println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(name))</cim:IdentifiedObject.name>")
  println(io, "    <cim:EquivalentEquipment.EquivalentNetwork rdf:resource=\"#_$(ctx.equivalentNetworkId)\"/>")
  println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[vn])\"/>")
  println(io, "    <cim:EquivalentBranch.r>$(fmtVal(r))</cim:EquivalentBranch.r>")
  println(io, "    <cim:EquivalentBranch.x>$(fmtVal(x))</cim:EquivalentBranch.x>")
  if r21x21 !== nothing
    println(io, "    <cim:EquivalentBranch.r21>$(fmtVal(r21x21[1]))</cim:EquivalentBranch.r21>")
    println(io, "    <cim:EquivalentBranch.x21>$(fmtVal(r21x21[2]))</cim:EquivalentBranch.x21>")
  end
  println(io, "  </cim:EquivalentBranch>")
  for (seq, termId) in enumerate(terminalIds)
    println(io, "  <cim:Terminal rdf:ID=\"_$(termId)\">")
    println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(name))_T$(seq)</cim:IdentifiedObject.name>")
    println(io, "    <cim:Terminal.ConductingEquipment rdf:resource=\"#_$(id)\"/>")
    println(io, "    <cim:ACDCTerminal.sequenceNumber>$(seq)</cim:ACDCTerminal.sequenceNumber>")
    println(io, "  </cim:Terminal>")
  end
  return nothing
end

# Line parameters in Ohm and Siemens for ACLineSegment.r/x/bch/gch. A line
# from addACLine! or addACLinePerKm! stores its totals in ohm and siemens and
# is written with exactly those values; a PI-model line (addPIModelACLine!,
# every importer) stores per unit and is converted on the line's nominal
# voltage.
function lineParamsOhm(net::Sparlectra.Net, line)
  Sparlectra.isLinePIModel(line) || return Sparlectra.getLineRXBG(line)
  r_pu, x_pu, b_pu, g_pu = Sparlectra.getLineRXBG(line)
  return Sparlectra.fromPU_RXBG(r_pu = r_pu, x_pu = x_pu, g_pu = g_pu, b_pu = b_pu, v_kv = line.comp.cVN, baseMVA = net.baseMVA)
end

# ---------------------------------------------------------------------------
# EQ profile
# ---------------------------------------------------------------------------

function writeEQFile(net::Sparlectra.Net, ctx::CGMESContext, path::AbstractString, created::Dates.DateTime; sc_line_data::Dict{Int,CGMESLineShortCircuit} = Dict{Int,CGMESLineShortCircuit}(), sc_source::Union{Nothing,CGMESShortCircuitData,Sparlectra.NativeShortCircuitData} = nothing)
  sc_units = _scSourceByMrid(sc_source)
  open(path, "w") do io
    writeXmlHeader(io, created)
    writeFullModel(io, ctx.eqModelId, EQ_PROFILES, String[], created)

    # Regions / substation / voltage levels (minimal container hierarchy).
    println(io, "  <cim:GeographicalRegion rdf:ID=\"_$(ctx.regionId)\">")
    println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(ctx.netName))_Region</cim:IdentifiedObject.name>")
    println(io, "  </cim:GeographicalRegion>")

    println(io, "  <cim:SubGeographicalRegion rdf:ID=\"_$(ctx.subRegionId)\">")
    println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(ctx.netName))_SubRegion</cim:IdentifiedObject.name>")
    println(io, "    <cim:SubGeographicalRegion.Region rdf:resource=\"#_$(ctx.regionId)\"/>")
    println(io, "  </cim:SubGeographicalRegion>")

    println(io, "  <cim:Substation rdf:ID=\"_$(ctx.substationId)\">")
    println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(ctx.netName))_Substation</cim:IdentifiedObject.name>")
    println(io, "    <cim:Substation.Region rdf:resource=\"#_$(ctx.subRegionId)\"/>")
    println(io, "  </cim:Substation>")

    for (vn, bvId) in sort(collect(ctx.baseVoltageIds); by = first)
      println(io, "  <cim:BaseVoltage rdf:ID=\"_$(bvId)\">")
      println(io, "    <cim:IdentifiedObject.name>BV_$(vn)_kV</cim:IdentifiedObject.name>")
      println(io, "    <cim:BaseVoltage.nominalVoltage>$(fmtVal(vn))</cim:BaseVoltage.nominalVoltage>")
      println(io, "  </cim:BaseVoltage>")

      vlId = ctx.voltageLevelIds[vn]
      println(io, "  <cim:VoltageLevel rdf:ID=\"_$(vlId)\">")
      println(io, "    <cim:IdentifiedObject.name>VL_$(vn)_kV</cim:IdentifiedObject.name>")
      println(io, "    <cim:VoltageLevel.Substation rdf:resource=\"#_$(ctx.substationId)\"/>")
      println(io, "    <cim:VoltageLevel.BaseVoltage rdf:resource=\"#_$(bvId)\"/>")
      println(io, "  </cim:VoltageLevel>")
    end

    if ctx.equivalentNetworkId !== nothing
      println(io, "  <cim:EquivalentNetwork rdf:ID=\"_$(ctx.equivalentNetworkId)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(ctx.netName))_EquivalentNetwork</cim:IdentifiedObject.name>")
      println(io, "  </cim:EquivalentNetwork>")
    end

    # ACLineSegments + terminals.
    _writePatlLimitType(io, ctx, net)
    for (i, line) in enumerate(net.linesAC)
      lname = line.comp.cName
      vn = line.comp.cVN
      r, x, b, g = lineParamsOhm(net, line)
      # a line with distributed parameters is delivered as the pi circuit
      # that is exact at both ends, which its branch holds
      if haskey(net.distributed_lines, ctx.lineBranchIdx[i])
        br = net.branchVec[ctx.lineBranchIdx[i]]
        r, x, b, g = Sparlectra.fromPU_RXBG(r_pu = br.r_pu, x_pu = br.x_pu, g_pu = br.g_pu, b_pu = br.b_pu, v_kv = vn, baseMVA = net.baseMVA)
      end
      if ctx.lineEquivalent[i]
        # the delivered r, x while the branch still is their model
        dv = _ebDeliveredValues(net, net.branchVec[ctx.lineBranchIdx[i]])
        dv === nothing || ((r, x) = (dv.r, dv.x))
        _writeEquivalentBranch(io, ctx, ctx.lineIds[i], lname, r, x, vn, ctx.lineTerminalIds[i])
        continue
      end
      # unequal terminal arms: the segment carries twice the symmetric arm,
      # the excess is a compensator of its own (buildContext)
      arm = ctx.lineSymmetricArm[i]
      if arm !== nothing
        g = vn > 0.0 ? 2.0 * real(arm) * net.baseMVA / vn^2 : 0.0
        b = vn > 0.0 ? 2.0 * imag(arm) * net.baseMVA / vn^2 : 0.0
      end

      println(io, "  <cim:Line rdf:ID=\"_$(ctx.lineContainerIds[i])\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(lname))_Line</cim:IdentifiedObject.name>")
      println(io, "    <cim:Line.Region rdf:resource=\"#_$(ctx.subRegionId)\"/>")
      println(io, "  </cim:Line>")

      println(io, "  <cim:ACLineSegment rdf:ID=\"_$(ctx.lineIds[i])\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(lname))</cim:IdentifiedObject.name>")
      println(io, "    <cim:Equipment.EquipmentContainer rdf:resource=\"#_$(ctx.lineContainerIds[i])\"/>")
      println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[vn])\"/>")
      # Conductor.length is required in EQ; a line without a known length
      # (every PI-model line) is written with 1.0 as before 0.50.0
      println(io, "    <cim:Conductor.length>$(fmtVal(something(line.length_km, 1.0)))</cim:Conductor.length>")
      println(io, "    <cim:ACLineSegment.r>$(fmtVal(r))</cim:ACLineSegment.r>")
      println(io, "    <cim:ACLineSegment.x>$(fmtVal(x))</cim:ACLineSegment.x>")
      println(io, "    <cim:ACLineSegment.bch>$(fmtVal(b))</cim:ACLineSegment.bch>")
      println(io, "    <cim:ACLineSegment.gch>$(fmtVal(g))</cim:ACLineSegment.gch>")

      # Short-circuit/zero-sequence data (EquipmentShortCircuit), only when supplied.
      if haskey(sc_line_data, i)
        sc = sc_line_data[i]
        println(io, "    <cim:ACLineSegment.r0>$(fmtVal(sc.r0_ohm))</cim:ACLineSegment.r0>")
        println(io, "    <cim:ACLineSegment.x0>$(fmtVal(sc.x0_ohm))</cim:ACLineSegment.x0>")
        println(io, "    <cim:ACLineSegment.b0ch>$(fmtVal(sc.b0ch_S))</cim:ACLineSegment.b0ch>")
        println(io, "    <cim:ACLineSegment.g0ch>$(fmtVal(sc.g0ch_S))</cim:ACLineSegment.g0ch>")
        if !isnothing(sc.endTemperature_C)
          println(io, "    <cim:ACLineSegment.shortCircuitEndTemperature>$(fmtVal(sc.endTemperature_C))</cim:ACLineSegment.shortCircuitEndTemperature>")
        end
      end
      println(io, "  </cim:ACLineSegment>")

      # Terminals (EQ side: equipment association + sequence order).
      for (seq, termId) in enumerate(ctx.lineTerminalIds[i])
        println(io, "  <cim:Terminal rdf:ID=\"_$(termId)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(lname))_T$(seq)</cim:IdentifiedObject.name>")
        println(io, "    <cim:Terminal.ConductingEquipment rdf:resource=\"#_$(ctx.lineIds[i])\"/>")
        println(io, "    <cim:ACDCTerminal.sequenceNumber>$(seq)</cim:ACDCTerminal.sequenceNumber>")
        println(io, "  </cim:Terminal>")
      end
      _writeLineCurrentLimits(io, ctx, net, i, lname, vn)
    end

    # Transformers: two ends per unit; the full impedance sits on end 2 (the
    # branch model's to-side base), end 1 carries the effective ratio via its
    # ratedU. That is exactly the layout the importer referral reproduces.
    for rec in ctx.trafoRecs
      if rec.equivalent
        _writeEquivalentBranch(io, ctx, rec.ptId, rec.name, rec.r, rec.x, rec.vn1, rec.terminalIds; r21x21 = rec.r21x21)
        continue
      end
      println(io, "  <cim:PowerTransformer rdf:ID=\"_$(rec.ptId)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
      println(io, "    <cim:Equipment.EquipmentContainer rdf:resource=\"#_$(ctx.substationId)\"/>")
      println(io, "  </cim:PowerTransformer>")
      for e in 1:2
        vn_e = e == 1 ? rec.vn1 : rec.vn2
        println(io, "  <cim:PowerTransformerEnd rdf:ID=\"_$(rec.endIds[e])\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_E$(e)</cim:IdentifiedObject.name>")
        println(io, "    <cim:PowerTransformerEnd.PowerTransformer rdf:resource=\"#_$(rec.ptId)\"/>")
        println(io, "    <cim:TransformerEnd.Terminal rdf:resource=\"#_$(rec.terminalIds[e])\"/>")
        println(io, "    <cim:TransformerEnd.endNumber>$(e)</cim:TransformerEnd.endNumber>")
        println(io, "    <cim:TransformerEnd.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[vn_e])\"/>")
        println(io, "    <cim:PowerTransformerEnd.ratedU>$(fmtVal(e == 1 ? rec.ratedU1 : rec.ratedU2))</cim:PowerTransformerEnd.ratedU>")
        rec.ratedS === nothing || println(io, "    <cim:PowerTransformerEnd.ratedS>$(fmtVal(rec.ratedS))</cim:PowerTransformerEnd.ratedS>")
        println(io, "    <cim:PowerTransformerEnd.r>$(fmtVal(e == 1 ? 0.0 : rec.r))</cim:PowerTransformerEnd.r>")
        println(io, "    <cim:PowerTransformerEnd.x>$(fmtVal(e == 1 ? 0.0 : rec.x))</cim:PowerTransformerEnd.x>")
        println(io, "    <cim:PowerTransformerEnd.g>$(fmtVal(e == 1 ? rec.g1 : rec.g2))</cim:PowerTransformerEnd.g>")
        println(io, "    <cim:PowerTransformerEnd.b>$(fmtVal(e == 1 ? rec.b1 : rec.b2))</cim:PowerTransformerEnd.b>")
        println(io, "  </cim:PowerTransformerEnd>")
        println(io, "  <cim:Terminal rdf:ID=\"_$(rec.terminalIds[e])\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_T$(e)</cim:IdentifiedObject.name>")
        println(io, "    <cim:Terminal.ConductingEquipment rdf:resource=\"#_$(rec.ptId)\"/>")
        println(io, "    <cim:ACDCTerminal.sequenceNumber>$(e)</cim:ACDCTerminal.sequenceNumber>")
        println(io, "  </cim:Terminal>")
      end
      if rec.ptcId !== nothing
        if rec.ptc_model === nothing
          _writeLinearPtc(io, rec.ptcId, rec.name, rec.endIds[1], rec.angle)
        else
          _writeTypedPtc(io, rec.ptcId, rec.name, rec.endIds[1], rec.ptc_model, rec.ptc_table_id)
        end
      end
      if rec.rtc !== nothing
        rt = rec.rtc
        # shared group control (#322): master and followers reference ONE
        # TapChangerControl so a reimport regroups them
        tccRef = nothing
        for cr in ctx.tapCtrlRecs
          if String(rt.rtcId) in cr.memberRtcIds
            tccRef = cr.tccId
            break
          end
        end
        println(io, "  <cim:RatioTapChanger rdf:ID=\"_$(rt.rtcId)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_RTC</cim:IdentifiedObject.name>")
        println(io, "    <cim:RatioTapChanger.TransformerEnd rdf:resource=\"#_$(rec.endIds[rt.side])\"/>")
        println(io, "    <cim:TapChanger.lowStep>$(rt.low)</cim:TapChanger.lowStep>")
        println(io, "    <cim:TapChanger.highStep>$(rt.high)</cim:TapChanger.highStep>")
        println(io, "    <cim:TapChanger.neutralStep>$(rt.neutral)</cim:TapChanger.neutralStep>")
        println(io, "    <cim:TapChanger.normalStep>$(rt.neutral)</cim:TapChanger.normalStep>")
        println(io, "    <cim:TapChanger.neutralU>$(fmtVal(rt.neutralU))</cim:TapChanger.neutralU>")
        println(io, "    <cim:RatioTapChanger.stepVoltageIncrement>$(fmtVal(rt.pct))</cim:RatioTapChanger.stepVoltageIncrement>")
        tccRef === nothing || println(io, "    <cim:TapChanger.TapChangerControl rdf:resource=\"#_$(tccRef)\"/>")
        println(io, "  </cim:RatioTapChanger>")
      end
    end

    # regulated tap groups (#322): the shared TapChangerControl objects;
    # mode and terminal live here in EQ, enabled/target/deadband in SSH
    for cr in ctx.tapCtrlRecs
      println(io, "  <cim:TapChangerControl rdf:ID=\"_$(cr.tccId)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(cr.name))</cim:IdentifiedObject.name>")
      println(io, "    <cim:RegulatingControl.mode rdf:resource=\"$(CIM16_NS)RegulatingControlModeKind.voltage\"/>")
      println(io, "    <cim:RegulatingControl.Terminal rdf:resource=\"#_$(cr.terminalId)\"/>")
      println(io, "  </cim:TapChangerControl>")
    end

    # Three-winding transformers: one unit, three ends, each with its own
    # impedance and ratedU (see _collectTrafoRecs for the reconstruction
    # contract with the importer).
    for rec in ctx.trafo3Recs
      println(io, "  <cim:PowerTransformer rdf:ID=\"_$(rec.pt3Id)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
      println(io, "    <cim:Equipment.EquipmentContainer rdf:resource=\"#_$(ctx.substationId)\"/>")
      println(io, "  </cim:PowerTransformer>")
      for (e, endrec) in enumerate(rec.ends)
        println(io, "  <cim:PowerTransformerEnd rdf:ID=\"_$(endrec.endId)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_E$(e)</cim:IdentifiedObject.name>")
        println(io, "    <cim:PowerTransformerEnd.PowerTransformer rdf:resource=\"#_$(rec.pt3Id)\"/>")
        println(io, "    <cim:TransformerEnd.Terminal rdf:resource=\"#_$(endrec.terminalId)\"/>")
        println(io, "    <cim:TransformerEnd.endNumber>$(e)</cim:TransformerEnd.endNumber>")
        haskey(ctx.baseVoltageIds, endrec.vn) && println(io, "    <cim:TransformerEnd.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[endrec.vn])\"/>")
        println(io, "    <cim:PowerTransformerEnd.ratedU>$(fmtVal(endrec.ratedU))</cim:PowerTransformerEnd.ratedU>")
        endrec.ratedS === nothing || println(io, "    <cim:PowerTransformerEnd.ratedS>$(fmtVal(endrec.ratedS))</cim:PowerTransformerEnd.ratedS>")
        println(io, "    <cim:PowerTransformerEnd.r>$(fmtVal(endrec.r))</cim:PowerTransformerEnd.r>")
        println(io, "    <cim:PowerTransformerEnd.x>$(fmtVal(endrec.x))</cim:PowerTransformerEnd.x>")
        println(io, "    <cim:PowerTransformerEnd.g>$(fmtVal(endrec.g))</cim:PowerTransformerEnd.g>")
        println(io, "    <cim:PowerTransformerEnd.b>$(fmtVal(endrec.b))</cim:PowerTransformerEnd.b>")
        println(io, "  </cim:PowerTransformerEnd>")
        println(io, "  <cim:Terminal rdf:ID=\"_$(endrec.terminalId)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_T$(e)</cim:IdentifiedObject.name>")
        println(io, "    <cim:Terminal.ConductingEquipment rdf:resource=\"#_$(rec.pt3Id)\"/>")
        println(io, "    <cim:ACDCTerminal.sequenceNumber>$(e)</cim:ACDCTerminal.sequenceNumber>")
        println(io, "  </cim:Terminal>")
        if endrec.ptcId !== nothing
          _writeLinearPtc(io, endrec.ptcId, string(rec.name, "_E", e), endrec.endId, endrec.angle)
        end
      end
    end

    # Prosumers: loads, machines (with GeneratingUnit and optional voltage
    # RegulatingControl), external network injections, asynchronous machines.
    for rec in ctx.prosumerRecs
      vnKnown = haskey(ctx.baseVoltageIds, rec.vn)
      if rec.kind === :ec
        println(io, "  <cim:EnergyConsumer rdf:ID=\"_$(rec.id)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
        vnKnown && println(io, "    <cim:Equipment.EquipmentContainer rdf:resource=\"#_$(ctx.voltageLevelIds[rec.vn])\"/>")
        println(io, "  </cim:EnergyConsumer>")
      elseif rec.kind === :sm
        println(io, "  <cim:SynchronousMachine rdf:ID=\"_$(rec.id)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
        vnKnown && println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[rec.vn])\"/>")
        println(io, "    <cim:RotatingMachine.GeneratingUnit rdf:resource=\"#_$(rec.guId)\"/>")
        rec.ratedS === nothing || println(io, "    <cim:RotatingMachine.ratedS>$(fmtVal(rec.ratedS))</cim:RotatingMachine.ratedS>")
        rec.minQ === nothing || println(io, "    <cim:SynchronousMachine.minQ>$(fmtVal(rec.minQ))</cim:SynchronousMachine.minQ>")
        rec.maxQ === nothing || println(io, "    <cim:SynchronousMachine.maxQ>$(fmtVal(rec.maxQ))</cim:SynchronousMachine.maxQ>")
        rec.rcId === nothing || println(io, "    <cim:RegulatingCondEq.RegulatingControl rdf:resource=\"#_$(rec.rcId)\"/>")
        # harvested short-circuit source attributes ride along by mRID so a
        # re-imported delivery keeps its Ik'' evaluation inputs
        sm_sc = _scRecordOf(sc_units.machines, sc_units.machine_records, rec, _exportBusName(ctx.idx2busName, rec.busIdx))
        if sm_sc !== nothing
          # the prosumer model does not retain ratedS/ratedU: without them
          # the machine impedance x''d·U²/S is unusable on re-import
          rec.ratedS === nothing && _optNum(io, "RotatingMachine.ratedS", sm_sc.ratedS_MVA)
          _optNum(io, "SynchronousMachine.satDirectSubtransX", sm_sc.satDirectSubtransX_pu)
          _optNum(io, "SynchronousMachine.satDirectTransX", sm_sc.satDirectTransX_pu)
          _optNum(io, "SynchronousMachine.r0", sm_sc.r0_pu)
          _optNum(io, "SynchronousMachine.x0", sm_sc.x0_pu)
          _optNum(io, "SynchronousMachine.r2", sm_sc.r2_pu)
          _optNum(io, "SynchronousMachine.x2", sm_sc.x2_pu)
          _optBool(io, "SynchronousMachine.earthing", sm_sc.earthing)
          _optNum(io, "RotatingMachine.ratedU", sm_sc.ratedU_kV)
        end
        println(io, "  </cim:SynchronousMachine>")
        # the unit keeps the class it was delivered with when that is a wind
        # or solar unit: the short circuit treats such a machine as a
        # converter current source, a decision of the calculation, not of
        # the model
        gu_class = _exportUnitClass(sm_sc)
        println(io, "  <cim:$(gu_class) rdf:ID=\"_$(rec.guId)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_GU</cim:IdentifiedObject.name>")
        rec.minP === nothing || println(io, "    <cim:GeneratingUnit.minOperatingP>$(fmtVal(rec.minP))</cim:GeneratingUnit.minOperatingP>")
        rec.maxP === nothing || println(io, "    <cim:GeneratingUnit.maxOperatingP>$(fmtVal(rec.maxP))</cim:GeneratingUnit.maxOperatingP>")
        rec.normalPF === nothing || println(io, "    <cim:GeneratingUnit.normalPF>$(fmtVal(rec.normalPF))</cim:GeneratingUnit.normalPF>")
        gu_class == "WindGeneratingUnit" && println(io, "    <cim:WindGeneratingUnit.windGenUnitType rdf:resource=\"$(CIM16_NS)WindGenUnitKind.$(_exportWindGenUnitType(sm_sc))\"/>")
        println(io, "  </cim:$(gu_class)>")
      elseif rec.kind === :eni
        println(io, "  <cim:ExternalNetworkInjection rdf:ID=\"_$(rec.id)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
        vnKnown && println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[rec.vn])\"/>")
        rec.minP === nothing || println(io, "    <cim:ExternalNetworkInjection.minP>$(fmtVal(rec.minP))</cim:ExternalNetworkInjection.minP>")
        rec.maxP === nothing || println(io, "    <cim:ExternalNetworkInjection.maxP>$(fmtVal(rec.maxP))</cim:ExternalNetworkInjection.maxP>")
        rec.minQ === nothing || println(io, "    <cim:ExternalNetworkInjection.minQ>$(fmtVal(rec.minQ))</cim:ExternalNetworkInjection.minQ>")
        rec.maxQ === nothing || println(io, "    <cim:ExternalNetworkInjection.maxQ>$(fmtVal(rec.maxQ))</cim:ExternalNetworkInjection.maxQ>")
        rec.rcId === nothing || println(io, "    <cim:RegulatingCondEq.RegulatingControl rdf:resource=\"#_$(rec.rcId)\"/>")
        eni_sc = _scRecordOf(sc_units.enis, sc_units.eni_records, rec, _exportBusName(ctx.idx2busName, rec.busIdx))
        if eni_sc !== nothing
          _optNum(io, "ExternalNetworkInjection.maxInitialSymShCCurrent", eni_sc.maxInitialSymShCCurrent_A)
          _optNum(io, "ExternalNetworkInjection.minInitialSymShCCurrent", eni_sc.minInitialSymShCCurrent_A)
          _optNum(io, "ExternalNetworkInjection.maxR1ToX1Ratio", eni_sc.maxR1ToX1Ratio)
          _optNum(io, "ExternalNetworkInjection.minR1ToX1Ratio", eni_sc.minR1ToX1Ratio)
          _optNum(io, "ExternalNetworkInjection.maxR0ToX0Ratio", eni_sc.maxR0ToX0Ratio)
          _optNum(io, "ExternalNetworkInjection.maxZ0ToZ1Ratio", eni_sc.maxZ0ToZ1Ratio)
          _optBool(io, "ExternalNetworkInjection.ikSecond", eni_sc.ikSecond)
          _optNum(io, "ExternalNetworkInjection.governorSCD", eni_sc.governorSCD)
        end
        println(io, "  </cim:ExternalNetworkInjection>")
      elseif rec.kind === :asm
        println(io, "  <cim:AsynchronousMachine rdf:ID=\"_$(rec.id)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
        vnKnown && println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[rec.vn])\"/>")
        asm_sc = _scRecordOf(sc_units.asms, sc_units.asm_records, rec, _exportBusName(ctx.idx2busName, rec.busIdx))
        if asm_sc !== nothing
          _optNum(io, "AsynchronousMachine.iaIrRatio", asm_sc.iaIrRatio)
          _optNum(io, "AsynchronousMachine.rxLockedRotorRatio", asm_sc.rxLockedRotorRatio)
          _optNum(io, "AsynchronousMachine.efficiency", asm_sc.efficiency_percent)
          _optNum(io, "AsynchronousMachine.ratedMechanicalPower", asm_sc.ratedMechanicalPower_MW)
          _optNum(io, "AsynchronousMachine.polePairNumber", asm_sc.polePairNumber)
          _optNum(io, "RotatingMachine.ratedPowerFactor", asm_sc.ratedPowerFactor)
          _optNum(io, "RotatingMachine.ratedS", asm_sc.ratedS_MVA)
          _optNum(io, "RotatingMachine.ratedU", asm_sc.ratedU_kV)
        end
        println(io, "  </cim:AsynchronousMachine>")
      elseif rec.kind === :svc
        println(io, "  <cim:StaticVarCompensator rdf:ID=\"_$(rec.id)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
        vnKnown && println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[rec.vn])\"/>")
        # ratings are reactances (Q = vn²/X), the exact inverse of the
        # importer's Q-limit derivation
        (rec.maxQ !== nothing && rec.maxQ != 0.0) && _optNum(io, "StaticVarCompensator.capacitiveRating", rec.vn^2 / rec.maxQ)
        (rec.minQ !== nothing && rec.minQ != 0.0) && _optNum(io, "StaticVarCompensator.inductiveRating", rec.vn^2 / rec.minQ)
        rec.rcId === nothing || println(io, "    <cim:RegulatingCondEq.RegulatingControl rdf:resource=\"#_$(rec.rcId)\"/>")
        println(io, "  </cim:StaticVarCompensator>")
      elseif rec.kind === :ei
        println(io, "  <cim:EquivalentInjection rdf:ID=\"_$(rec.id)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
        # the marker the importer reads to keep the converter type
        println(io, "    <cim:IdentifiedObject.description>$(_PEC_EI_DESCRIPTION)</cim:IdentifiedObject.description>")
        vnKnown && println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[rec.vn])\"/>")
        rec.minP === nothing || println(io, "    <cim:EquivalentInjection.minP>$(fmtVal(rec.minP))</cim:EquivalentInjection.minP>")
        rec.maxP === nothing || println(io, "    <cim:EquivalentInjection.maxP>$(fmtVal(rec.maxP))</cim:EquivalentInjection.maxP>")
        rec.minQ === nothing || println(io, "    <cim:EquivalentInjection.minQ>$(fmtVal(rec.minQ))</cim:EquivalentInjection.minQ>")
        rec.maxQ === nothing || println(io, "    <cim:EquivalentInjection.maxQ>$(fmtVal(rec.maxQ))</cim:EquivalentInjection.maxQ>")
        println(io, "    <cim:EquivalentInjection.regulationCapability>$(rec.rc_target_kV !== nothing)</cim:EquivalentInjection.regulationCapability>")
        println(io, "  </cim:EquivalentInjection>")
      end
      if rec.rcId !== nothing
        # voltage regulation at the unit's own terminal; targetValue lives in SSH
        println(io, "  <cim:RegulatingControl rdf:ID=\"_$(rec.rcId)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_RC</cim:IdentifiedObject.name>")
        println(io, "    <cim:RegulatingControl.mode rdf:resource=\"$(CIM16_NS)RegulatingControlModeKind.voltage\"/>")
        println(io, "    <cim:RegulatingControl.Terminal rdf:resource=\"#_$(rec.terminalId)\"/>")
        println(io, "  </cim:RegulatingControl>")
      end
      println(io, "  <cim:Terminal rdf:ID=\"_$(rec.terminalId)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_T1</cim:IdentifiedObject.name>")
      println(io, "    <cim:Terminal.ConductingEquipment rdf:resource=\"#_$(rec.id)\"/>")
      println(io, "    <cim:ACDCTerminal.sequenceNumber>1</cim:ACDCTerminal.sequenceNumber>")
      println(io, "  </cim:Terminal>")
    end

    # Bus links: Breakers between the two topological nodes. EQ carries the
    # normal position, the present one (Switch.open) is SSH: written here,
    # the store kept the EQ value under :open and an SSH with another
    # position could not override it
    for rec in ctx.linkRecs
      println(io, "  <cim:Breaker rdf:ID=\"_$(rec.id)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
      println(io, "    <cim:Switch.normalOpen>$(rec.open)</cim:Switch.normalOpen>")
      println(io, "  </cim:Breaker>")
      for (seq, termId) in enumerate(rec.terminalIds)
        println(io, "  <cim:Terminal rdf:ID=\"_$(termId)\">")
        println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_T$(seq)</cim:IdentifiedObject.name>")
        println(io, "    <cim:Terminal.ConductingEquipment rdf:resource=\"#_$(rec.id)\"/>")
        println(io, "    <cim:ACDCTerminal.sequenceNumber>$(seq)</cim:ACDCTerminal.sequenceNumber>")
        println(io, "  </cim:Terminal>")
      end
      rec.i_max_ka === nothing || _writeCurrentLimits(io, ctx, rec.terminalIds, rec.name, 1000.0 * rec.i_max_ka)
    end

    # Shunts: one-section linear compensators; the switched state (sections)
    # lives in SSH.
    for rec in ctx.shuntRecs
      vnKnown = haskey(ctx.baseVoltageIds, rec.vn)
      println(io, "  <cim:LinearShuntCompensator rdf:ID=\"_$(rec.id)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))</cim:IdentifiedObject.name>")
      vnKnown && println(io, "    <cim:ConductingEquipment.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[rec.vn])\"/>")
      println(io, "    <cim:LinearShuntCompensator.bPerSection>$(fmtVal(rec.bPerSection))</cim:LinearShuntCompensator.bPerSection>")
      println(io, "    <cim:LinearShuntCompensator.gPerSection>$(fmtVal(rec.gPerSection))</cim:LinearShuntCompensator.gPerSection>")
      println(io, "    <cim:ShuntCompensator.normalSections>1</cim:ShuntCompensator.normalSections>")
      println(io, "    <cim:ShuntCompensator.maximumSections>1</cim:ShuntCompensator.maximumSections>")
      println(io, "  </cim:LinearShuntCompensator>")
      println(io, "  <cim:Terminal rdf:ID=\"_$(rec.terminalId)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(rec.name))_T1</cim:IdentifiedObject.name>")
      println(io, "    <cim:Terminal.ConductingEquipment rdf:resource=\"#_$(rec.id)\"/>")
      println(io, "    <cim:ACDCTerminal.sequenceNumber>1</cim:ACDCTerminal.sequenceNumber>")
      println(io, "  </cim:Terminal>")
    end

    println(io, "</rdf:RDF>")
  end
  return path
end

# ---------------------------------------------------------------------------
# TP profile
# ---------------------------------------------------------------------------

function writeTPFile(net::Sparlectra.Net, ctx::CGMESContext, path::AbstractString, created::Dates.DateTime)
  open(path, "w") do io
    writeXmlHeader(io, created)
    writeFullModel(io, ctx.tpModelId, TP_PROFILES, [ctx.eqModelId], created)

    # TopologicalNodes. Star buses consumed by a 3W reassembly stay internal
    # to the exported transformer and get no node of their own.
    for node in net.nodeVec
      node.busIdx in ctx.starAuxBuses && continue
      busName = _exportBusName(ctx.idx2busName, node.busIdx)
      vn = node.comp.cVN
      tnId = ctx.topoNodeIds[node.busIdx]
      println(io, "  <cim:TopologicalNode rdf:ID=\"_$(tnId)\">")
      println(io, "    <cim:IdentifiedObject.name>$(xmlEscape(busName))</cim:IdentifiedObject.name>")
      println(io, "    <cim:TopologicalNode.BaseVoltage rdf:resource=\"#_$(ctx.baseVoltageIds[vn])\"/>")
      println(io, "    <cim:TopologicalNode.ConnectivityNodeContainer rdf:resource=\"#_$(ctx.voltageLevelIds[vn])\"/>")
      println(io, "  </cim:TopologicalNode>")
    end

    # Terminal -> TopologicalNode association. ACDCTerminal.connected is an
    # SSH property (CGMES 2.4.15) and goes to writeSSHFile: the reader keeps
    # the first value of a property under its short key, so a flag in the TP
    # would win over the SSH of a later state (writeCGMESStateProfiles)
    for t in _exportTerminals(net, ctx)
      if t.busIdx === nothing || !haskey(ctx.topoNodeIds, t.busIdx)
        # only line terminals can miss their bus; the others are filtered
        t.warn && @warn "CGMES-TP: $(t.label) has no valid bus index, skipped"
        continue
      end
      println(io, "  <cim:Terminal rdf:about=\"#_$(t.id)\">")
      println(io, "    <cim:Terminal.TopologicalNode rdf:resource=\"#_$(ctx.topoNodeIds[t.busIdx])\"/>")
      println(io, "  </cim:Terminal>")
    end

    println(io, "</rdf:RDF>")
  end
  return path
end

# Every terminal the TP places on a topological node, in file order, with its
# bus and its connected flag. connected is PER TERMINAL from the branch flags
# (r0.9.10): a one-sided open branch exports one connected=false terminal,
# exactly what the importer maps back onto from_status/to_status;
# branch_terminal_state covers legacy nets whose aggregate was forced to 0
# without touching the flags. An out-of-service transformer exports as
# disconnected on both ends, which is how the importer reads branch status
# back. Single-terminal equipment and bus links are always connected (an
# out-of-service unit or shunt has its own SSH value). `warn` marks the line
# terminals, the only ones whose missing bus the TP writer reports.
function _exportTerminals(net::Sparlectra.Net, ctx::CGMESContext)
  terms = NamedTuple{(:id, :busIdx, :connected, :label, :warn),Tuple{String,Union{Nothing,Int},Bool,String,Bool}}[]
  terminal_connected = function (br, seq)
    st = Sparlectra.branch_terminal_state(br)
    return seq == 1 ? (st == :closed || st == :open_to) : (st == :closed || st == :open_from)
  end
  for (i, line) in enumerate(net.linesAC)
    br = net.branchVec[ctx.lineBranchIdx[i]]
    busIdxs = (line.comp.cFrom_bus, line.comp.cTo_bus)
    for (seq, termId) in enumerate(ctx.lineTerminalIds[i])
      bi = busIdxs[seq]
      push!(terms, (id = termId, busIdx = bi === nothing ? nothing : Int(bi), connected = terminal_connected(br, seq), label = "line $(line.comp.cName) terminal $(seq)", warn = true))
    end
  end
  for rec in ctx.trafoRecs
    br = net.branchVec[rec.branchIdx]
    for (e, busIdx) in ((1, rec.fromIdx), (2, rec.toIdx))
      haskey(ctx.topoNodeIds, busIdx) || continue
      push!(terms, (id = rec.terminalIds[e], busIdx = busIdx, connected = terminal_connected(br, e), label = "", warn = false))
    end
  end
  for rec in ctx.trafo3Recs, endrec in rec.ends
    haskey(ctx.topoNodeIds, endrec.busIdx) || continue
    push!(terms, (id = endrec.terminalId, busIdx = endrec.busIdx, connected = endrec.connected, label = "", warn = false))
  end
  for rec in ctx.prosumerRecs
    haskey(ctx.topoNodeIds, rec.busIdx) || continue
    push!(terms, (id = rec.terminalId, busIdx = rec.busIdx, connected = true, label = "", warn = false))
  end
  for rec in ctx.shuntRecs
    haskey(ctx.topoNodeIds, rec.busIdx) || continue
    push!(terms, (id = rec.terminalId, busIdx = rec.busIdx, connected = true, label = "", warn = false))
  end
  for rec in ctx.linkRecs, (seq, busIdx) in ((1, rec.fromIdx), (2, rec.toIdx))
    haskey(ctx.topoNodeIds, busIdx) || continue
    push!(terms, (id = rec.terminalIds[seq], busIdx = busIdx, connected = true, label = "", warn = false))
  end
  return terms
end

# ---------------------------------------------------------------------------
# SSH profile
# ---------------------------------------------------------------------------

function writeSSHFile(net::Sparlectra.Net, ctx::CGMESContext, path::AbstractString, created::Dates.DateTime)
  open(path, "w") do io
    writeXmlHeader(io, created)
    writeFullModel(io, ctx.sshModelId, SSH_PROFILES, [ctx.eqModelId], created)

    # the connected flag of every terminal on a node of the TP (see
    # _exportTerminals and the note in writeTPFile)
    for t in _exportTerminals(net, ctx)
      (t.busIdx === nothing || !haskey(ctx.topoNodeIds, t.busIdx)) && continue
      println(io, "  <cim:Terminal rdf:about=\"#_$(t.id)\">")
      println(io, "    <cim:ACDCTerminal.connected>$(t.connected)</cim:ACDCTerminal.connected>")
      println(io, "  </cim:Terminal>")
    end

    for rec in ctx.prosumerRecs
      if rec.kind === :ec
        println(io, "  <cim:EnergyConsumer rdf:about=\"#_$(rec.id)\">")
        println(io, "    <cim:EnergyConsumer.p>$(fmtVal(rec.p_ssh))</cim:EnergyConsumer.p>")
        println(io, "    <cim:EnergyConsumer.q>$(fmtVal(rec.q_ssh))</cim:EnergyConsumer.q>")
        println(io, "  </cim:EnergyConsumer>")
      elseif rec.kind === :sm
        println(io, "  <cim:SynchronousMachine rdf:about=\"#_$(rec.id)\">")
        println(io, "    <cim:RotatingMachine.p>$(fmtVal(rec.p_ssh))</cim:RotatingMachine.p>")
        println(io, "    <cim:RotatingMachine.q>$(fmtVal(rec.q_ssh))</cim:RotatingMachine.q>")
        rec.referencePriority == 0 || println(io, "    <cim:SynchronousMachine.referencePriority>$(rec.referencePriority)</cim:SynchronousMachine.referencePriority>")
        println(io, "  </cim:SynchronousMachine>")
      elseif rec.kind === :eni
        println(io, "  <cim:ExternalNetworkInjection rdf:about=\"#_$(rec.id)\">")
        println(io, "    <cim:ExternalNetworkInjection.p>$(fmtVal(rec.p_ssh))</cim:ExternalNetworkInjection.p>")
        println(io, "    <cim:ExternalNetworkInjection.q>$(fmtVal(rec.q_ssh))</cim:ExternalNetworkInjection.q>")
        rec.referencePriority == 0 || println(io, "    <cim:ExternalNetworkInjection.referencePriority>$(rec.referencePriority)</cim:ExternalNetworkInjection.referencePriority>")
        println(io, "  </cim:ExternalNetworkInjection>")
      elseif rec.kind === :asm
        println(io, "  <cim:AsynchronousMachine rdf:about=\"#_$(rec.id)\">")
        println(io, "    <cim:RotatingMachine.p>$(fmtVal(rec.p_ssh))</cim:RotatingMachine.p>")
        println(io, "    <cim:RotatingMachine.q>$(fmtVal(rec.q_ssh))</cim:RotatingMachine.q>")
        println(io, "  </cim:AsynchronousMachine>")
      elseif rec.kind === :svc
        println(io, "  <cim:StaticVarCompensator rdf:about=\"#_$(rec.id)\">")
        println(io, "    <cim:StaticVarCompensator.q>$(fmtVal(rec.q_ssh))</cim:StaticVarCompensator.q>")
        println(io, "  </cim:StaticVarCompensator>")
      elseif rec.kind === :ei
        # the SSH attributes of a SmallGrid EquivalentInjection: a unit that
        # does not regulate states false and a target of 0
        println(io, "  <cim:EquivalentInjection rdf:about=\"#_$(rec.id)\">")
        println(io, "    <cim:EquivalentInjection.regulationStatus>$(rec.rc_target_kV !== nothing)</cim:EquivalentInjection.regulationStatus>")
        println(io, "    <cim:EquivalentInjection.regulationTarget>$(fmtVal(something(rec.rc_target_kV, 0.0)))</cim:EquivalentInjection.regulationTarget>")
        println(io, "    <cim:EquivalentInjection.p>$(fmtVal(rec.p_ssh))</cim:EquivalentInjection.p>")
        println(io, "    <cim:EquivalentInjection.q>$(fmtVal(rec.q_ssh))</cim:EquivalentInjection.q>")
        println(io, "  </cim:EquivalentInjection>")
      end
      if rec.rcId !== nothing
        println(io, "  <cim:RegulatingControl rdf:about=\"#_$(rec.rcId)\">")
        println(io, "    <cim:RegulatingControl.enabled>true</cim:RegulatingControl.enabled>")
        println(io, "    <cim:RegulatingControl.targetValue>$(fmtVal(rec.rc_target_kV))</cim:RegulatingControl.targetValue>")
        println(io, "  </cim:RegulatingControl>")
      end
    end

    for rec in ctx.shuntRecs
      println(io, "  <cim:LinearShuntCompensator rdf:about=\"#_$(rec.id)\">")
      println(io, "    <cim:ShuntCompensator.sections>$(rec.sections)</cim:ShuntCompensator.sections>")
      println(io, "  </cim:LinearShuntCompensator>")
    end

    for rec in ctx.linkRecs
      println(io, "  <cim:Breaker rdf:about=\"#_$(rec.id)\">")
      println(io, "    <cim:Switch.open>$(rec.open)</cim:Switch.open>")
      println(io, "  </cim:Breaker>")
    end

    for rec in ctx.trafoRecs
      if rec.ptcId !== nothing
        cls = _ptcClassName(rec.ptc_model)
        println(io, "  <cim:$(cls) rdf:about=\"#_$(rec.ptcId)\">")
        println(io, "    <cim:TapChanger.step>$(rec.ptc_model === nothing ? 1 : rec.ptc_model.step)</cim:TapChanger.step>")
        println(io, "  </cim:$(cls)>")
      end
      if rec.rtc !== nothing
        member = any(cr -> String(rec.rtc.rtcId) in cr.memberRtcIds, ctx.tapCtrlRecs)
        println(io, "  <cim:RatioTapChanger rdf:about=\"#_$(rec.rtc.rtcId)\">")
        println(io, "    <cim:TapChanger.step>$(rec.rtc.step)</cim:TapChanger.step>")
        # every group member (master AND followers) carries controlEnabled:
        # the importer keeps controlEnabled = false changers FIXED, so a
        # false follower would fall out of the group on reimport
        member && println(io, "    <cim:TapChanger.controlEnabled>true</cim:TapChanger.controlEnabled>")
        println(io, "  </cim:RatioTapChanger>")
      end
    end
    for cr in ctx.tapCtrlRecs
      println(io, "  <cim:TapChangerControl rdf:about=\"#_$(cr.tccId)\">")
      println(io, "    <cim:RegulatingControl.enabled>true</cim:RegulatingControl.enabled>")
      println(io, "    <cim:RegulatingControl.targetValue>$(fmtVal(cr.target_kV))</cim:RegulatingControl.targetValue>")
      println(io, "    <cim:RegulatingControl.targetDeadband>$(fmtVal(cr.deadband_kV))</cim:RegulatingControl.targetDeadband>")
      println(io, "  </cim:TapChangerControl>")
    end
    for rec in ctx.trafo3Recs
      for endrec in rec.ends
        endrec.ptcId === nothing && continue
        println(io, "  <cim:PhaseTapChangerLinear rdf:about=\"#_$(endrec.ptcId)\">")
        println(io, "    <cim:TapChanger.step>1</cim:TapChanger.step>")
        println(io, "  </cim:PhaseTapChangerLinear>")
      end
    end

    println(io, "</rdf:RDF>")
  end
  return path
end

"""
    cgmesLineShortCircuitData(result::CGMESImportResult) -> Dict{Int,CGMESLineShortCircuit}

Build the `sc_line_data` input of [`writeCGMESFiles`](@ref) from the
zero-sequence line attributes harvested during a CGMES import, keyed by
`net.linesAC` index. Lines are matched through the structural identity keys
recorded on the network, so parallel lines keep their own data. Only lines
with a complete zero-sequence pair (`r0` and `x0`) are included, nothing is
invented for the rest.
"""
function cgmesLineShortCircuitData(result::CGMESImportResult)::Dict{Int,CGMESLineShortCircuit}
  out = Dict{Int,CGMESLineShortCircuit}()
  harvest = Dict{String,NamedTuple}()
  for rec in result.shortcircuit.ac_line_segments
    harvest[cgmesCanonicalMrid(rec.mrid)] = rec
  end
  isempty(harvest) && return out
  net = result.net
  idx2busName = Dict{Int,String}(v => k for (k, v) in net.busDict)
  parallel = Dict{Tuple{String,String},Int}()
  for (i, line) in enumerate(net.linesAC)
    busA = _exportBusName(idx2busName, line.comp.cFrom_bus)
    busB = _exportBusName(idx2busName, line.comp.cTo_bus)
    k = cgmesNextParallelIndex!(parallel, busA, busB)
    mrid = get(net.cgmes_ids, cgmesKeyACLineSegment(busA, busB, k), nothing)
    mrid === nothing && continue
    rec = get(harvest, mrid, nothing)
    rec === nothing && continue
    (rec.r0_ohm === nothing || rec.x0_ohm === nothing) && continue
    out[i] = CGMESLineShortCircuit(
      r0_ohm = rec.r0_ohm,
      x0_ohm = rec.x0_ohm,
      b0ch_S = something(rec.b0ch_S, 0.0),
      g0ch_S = something(rec.g0ch_S, 0.0),
      endTemperature_C = rec.shortCircuitEndTemperature_C,
    )
  end
  return out
end

# ---------------------------------------------------------------------------
# SV profile
# ---------------------------------------------------------------------------

# SvVoltage/SvPowerFlow objects are snapshot artifacts of one export: they
# carry no identity worth preserving across roundtrips, so their ids are
# minted deterministically from the referenced object's id instead of going
# through net.cgmes_ids.
_svObjectId(kind::AbstractString, refId::AbstractString)::String = string(UUIDs.uuid5(CGMES_UUID_NAMESPACE, string(kind, "|", refId)))

function _writeSvPowerFlow(io::IO, termId::AbstractString, p::Float64, q::Float64)
  println(io, "  <cim:SvPowerFlow rdf:ID=\"_$(_svObjectId("SVPF", termId))\">")
  println(io, "    <cim:SvPowerFlow.p>$(fmtVal(p))</cim:SvPowerFlow.p>")
  println(io, "    <cim:SvPowerFlow.q>$(fmtVal(q))</cim:SvPowerFlow.q>")
  println(io, "    <cim:SvPowerFlow.Terminal rdf:resource=\"#_$(termId)\"/>")
  println(io, "  </cim:SvPowerFlow>")
end

"""
Write the SV profile from the network's CURRENT voltage state: after a solve
this is the solution, right after an import it is the start state (for a
CGMES import: the delivery's own SV values). SvPowerFlow rows follow the
same conventions `compareWithSV` reads back (loads and units in load
convention, branch-terminal flows from the branch model at the current
voltages), so a re-import validates cleanly against this profile.

The state export of an imported net (`writeCGMESStateProfiles`) passes its
own header ids (`model_id`, `dependent_on`), a filter `keep(id)` that drops
every SvVoltage and SvPowerFlow row whose TopologicalNode or Terminal is
not an object of the delivery, and `extra(io)`, which writes further SV
objects (SvTapStep, SvShuntCompensatorSections) before the document closes.
"""
function writeSVFile(net::Sparlectra.Net, ctx::CGMESContext, path::AbstractString, created::Dates.DateTime; model_id::AbstractString = ctx.svModelId, dependent_on::Vector{String} = [ctx.tpModelId, ctx.sshModelId], @nospecialize(keep = nothing), @nospecialize(extra = nothing))
  iso = Set(net.isoNodes)
  # a bus that a closed switch joins to a bus with a branch is solved with
  # it although marked isolated: it carries the voltage of its switch group
  # and keeps the rows of its loads, shunts and units (_svBusState)
  V, S, fed = _svBusState(net)
  dead = Set(b for b in iso if !haskey(fed, b))
  kept(id) = keep === nothing || keep(id)
  open(path, "w") do io
    writeXmlHeader(io, created)
    writeFullModel(io, model_id, SV_PROFILES, dependent_on, created)
    # every flow row goes through the filter of the caller
    svpf(termId, p, q) = kept(termId) ? _writeSvPowerFlow(io, termId, p, q) : nothing

    for node in net.nodeVec
      node.busIdx in ctx.starAuxBuses && continue
      tnId = get(ctx.topoNodeIds, node.busIdx, nothing)
      (tnId === nothing || !kept(tnId)) && continue
      state = net.nodeVec[get(fed, node.busIdx, node.busIdx)]
      vm = something(state._vm_pu, 1.0)
      va = something(state._va_deg, 0.0)
      println(io, "  <cim:SvVoltage rdf:ID=\"_$(_svObjectId("SVV", tnId))\">")
      println(io, "    <cim:SvVoltage.v>$(fmtVal(vm * node.comp.cVN))</cim:SvVoltage.v>")
      println(io, "    <cim:SvVoltage.angle>$(fmtVal(va))</cim:SvVoltage.angle>")
      println(io, "    <cim:SvVoltage.TopologicalNode rdf:resource=\"#_$(tnId)\"/>")
      println(io, "  </cim:SvVoltage>")
    end

    # branch-terminal flows from the branch model at the current voltages,
    # the same expressions compareWithSV evaluates on the read side
    # `arm` is the terminal arm the delivery carries on a line with unequal
    # arms (the excess flows through its compensator, not the line terminal)
    branch_flows = function (br, arm = nothing)
      ys = inv(br.r_pu + im * br.x_pu)
      # per-terminal shunt arms (0.20.0), the from arm behind the tap
      ysh_from = arm === nothing ? Sparlectra._branch_y0_from(br) : arm
      ysh_to = arm === nothing ? Sparlectra._branch_y0_to(br) : arm
      tr = br.ratio == 0.0 ? 1.0 + 0im : br.tap_ratio * cis(deg2rad(br.phase_shift_deg))
      Vf, Vt = V[br.fromBus], V[br.toBus]
      Sfrom = Vf * conj(((ys + ysh_from) / abs2(tr)) * Vf - (ys / conj(tr)) * Vt) * net.baseMVA
      Sto = Vt * conj((ys + ysh_to) * Vt - (ys / tr) * Vf) * net.baseMVA
      return Sfrom, Sto
    end
    for (i, k) in enumerate(ctx.lineBranchIdx)
      br = net.branchVec[k]
      (br.status == 0 || br.fromBus in iso || br.toBus in iso) && continue
      Sfrom, Sto = branch_flows(br, ctx.lineSymmetricArm[i])
      svpf(ctx.lineTerminalIds[i][1], real(Sfrom), imag(Sfrom))
      svpf(ctx.lineTerminalIds[i][2], real(Sto), imag(Sto))
    end
    for rec in ctx.trafoRecs
      br = net.branchVec[rec.branchIdx]
      (br.status == 0 || br.fromBus in iso || br.toBus in iso) && continue
      Sfrom, Sto = branch_flows(br, rec.arm)
      svpf(rec.terminalIds[1], real(Sfrom), imag(Sfrom))
      svpf(rec.terminalIds[2], real(Sto), imag(Sto))
    end
    # 3W ends: each exported terminal sits on a leg's side bus, its flow is
    # the leg's flow at that side (the star bus is internal)
    for rec in ctx.trafo3Recs
      for endrec in rec.ends
        br = net.branchVec[endrec.branchIdx]
        (br.status == 0 || br.fromBus in iso || br.toBus in iso) && continue
        Sfrom, Sto = branch_flows(br)
        Sside = endrec.side === :from ? Sfrom : Sto
        svpf(endrec.terminalId, real(Sside), imag(Sside))
      end
    end

    # loads and shunts: model values at the current voltages
    for rec in ctx.prosumerRecs
      (rec.kind === :ec || rec.kind === :asm) || continue
      rec.busIdx in dead && continue
      svpf(rec.terminalId, rec.p_ssh, rec.q_ssh)
    end
    for rec in ctx.shuntRecs
      rec.busIdx in dead && continue
      vm2 = abs2(V[rec.busIdx])
      svpf(rec.terminalId, rec.gPerSection * rec.sections * rec.vn^2 * vm2, -rec.bPerSection * rec.sections * rec.vn^2 * vm2)
    end

    # units: the total of a closed-link cluster is what the model demands at
    # the current state (-(net injection + load) over the cluster, where the
    # link flows cancel; a bus without links is a cluster of one); the first
    # unit of a cluster absorbs the residual against the scheduled values,
    # so per-cluster sums are exact even when the solver moved Q or the
    # slack picked up P. compareWithSV balances units the same way.
    units = [rec for rec in ctx.prosumerRecs if rec.kind === :sm || rec.kind === :eni || rec.kind === :ei || rec.kind === :svc]
    if !isempty(units)
      load_sum = zeros(ComplexF64, length(net.nodeVec))
      for rec in ctx.prosumerRecs
        (rec.kind === :ec || rec.kind === :asm) || continue
        load_sum[rec.busIdx] += complex(rec.p_ssh, rec.q_ssh)
      end
      reps = Sparlectra._active_link_representative_map(net)
      cluster_members = Dict{Int,Vector{Int}}()
      for b in eachindex(reps)
        push!(get!(Vector{Int}, cluster_members, reps[b]), b)
      end
      scheduled = Dict{Int,ComplexF64}()
      for rec in units
        rep = reps[rec.busIdx]
        scheduled[rep] = get(scheduled, rep, zero(ComplexF64)) + complex(rec.p_ssh, rec.q_ssh)
      end
      first_in_cluster = Set{Int}()
      for rec in units
        rec.busIdx in dead && continue
        pf = complex(rec.p_ssh, rec.q_ssh)
        rep = reps[rec.busIdx]
        if !(rep in first_in_cluster)
          push!(first_in_cluster, rep)
          total = -sum(S[b] + load_sum[b] for b in cluster_members[rep])
          pf += total - scheduled[rep]
        end
        svpf(rec.terminalId, real(pf), imag(pf))
      end
    end

    extra === nothing || extra(io)
    println(io, "</rdf:RDF>")
  end
  return path
end

# ---------------------------------------------------------------------------
# Public API
# ---------------------------------------------------------------------------

# The message of a CGMES writer called without its target folder. `path` had
# a default up to 1.x (the working directory); since 2.0.0 the call must name
# the folder, and the error says which argument is missing instead of the
# generic "keyword argument not assigned" of a required keyword.
cgmes_missing_path_message(fname::AbstractString) = "$(fname): the keyword argument `path` (the target folder of the files) is missing; since Sparlectra 2.0.0 it has no default, so nothing is written into the working directory by accident"

"""
    writeCGMESFiles(net; path::AbstractString,
                    sc_line_data::Dict{Int,CGMESLineShortCircuit} = Dict(),
                    sc_source::Union{Nothing,CGMESShortCircuitData,Sparlectra.NativeShortCircuitData} = nothing,
                    created::Dates.DateTime = Dates.now(),
                    notices::Union{Nothing,Vector{String}} = nothing,
                    zip::Bool = false)

Exports a Sparlectra `Net` as CGMES-2.4.15 profile files: EQ + TP (buses, AC
lines, transformers, loads, machines, external network injections,
asynchronous machines, shunts), SSH (operating points p/q, the
`referencePriority` of every machine and network injection: its stored
`ProSumer.referencePriority`, 1 for a slack unit without one; a unit off the
slack buses that is as strong as the slack is named in `notices`,
voltage-regulation targets, shunt sections), and SV
(the network's current voltage state with per-terminal `SvPowerFlow` rows,
after a solve: the solution). `sc_line_data` supplies optional zero-sequence
data per line index (order of `net.linesAC`); `sc_source` writes the
machine/injection/motor short-circuit attributes of a CGMES import harvest
back onto the units by mRID. `zip = true` additionally packs everything into
a re-importable `<name>_CGMES.zip`. `created` sets the
`md:Model.scenarioTime`/`md:Model.created` header stamp. Pass a fixed value
to make the output byte-reproducible.

Object mRIDs come from `net.cgmes_ids` (structural keys, see
`cgmes_keys.jl`): ids recorded by the CGMES importer are reused, missing ids
are minted deterministically (uuid5 over the key) and recorded. The
md:FullModel ids are minted over the profile key plus `net.name`, so nets with
different names get different model ids. Two different
keys resolving to the same mRID abort the export before any file is written.

Works for any `Net` (built programmatically, or imported from CGMES,
MATPOWER, or DTF), since the export reads directly from the network model.

Returns a vector of the written file paths. `path`, the target folder, has no
default: the files never land in the working directory by accident.

Transformer phase shifts travel as single-step linear phase tap changers, so
the roundtrip preserves them exactly. What the profiles cannot carry yet is
reported per unit: static VAr compensators and bus links. Pass a `notices`
vector to collect these lines programmatically; without one they are emitted
as warnings. Ratio tap-changer machinery is flattened into the fixed
effective ratio.

Every file carries the tool provenance: a `Generated by Sparlectra.jl
v<version> on <stamp>` header comment and a matching `md:Model.description`,
where the stamp is the `created` timestamp.
"""
function writeCGMESFiles(net::Sparlectra.Net; path::Union{Nothing,AbstractString} = nothing, sc_line_data::Dict{Int,CGMESLineShortCircuit} = Dict{Int,CGMESLineShortCircuit}(), sc_source::Union{Nothing,CGMESShortCircuitData,Sparlectra.NativeShortCircuitData} = nothing, created::Dates.DateTime = Dates.now(), notices::Union{Nothing,Vector{String}} = nothing, zip::Bool = false)
  path === nothing && throw(ArgumentError(cgmes_missing_path_message("writeCGMESFiles")))
  # an interchange file must carry the physical equipment impedance, never a
  # full-UPFC compensated operating point (negative series resistance); refuse
  # loudly, symmetric with the short-circuit guard
  Sparlectra.assertPhysicalBranchImpedances(net, "CGMES export")
  ctx = buildContext(net)
  if notices === nothing
    for n in ctx.notices
      @warn "CGMES export: $(n)"
    end
  else
    append!(notices, ctx.notices)
  end

  eqPath = joinpath(path, string(net.name, "_EQ.xml"))
  tpPath = joinpath(path, string(net.name, "_TP.xml"))
  sshPath = joinpath(path, string(net.name, "_SSH.xml"))
  svPath = joinpath(path, string(net.name, "_SV.xml"))

  # without a harvest handed in, the records the network itself carries
  # (a case file's feeder, the generators of a PowSyBl import, the harvest
  # a CGMES import stored) are the source
  writeEQFile(net, ctx, eqPath, created; sc_line_data = sc_line_data, sc_source = sc_source === nothing ? net.sc_sources : sc_source)
  writeTPFile(net, ctx, tpPath, created)
  writeSSHFile(net, ctx, sshPath, created)
  writeSVFile(net, ctx, svPath, created)
  files = [eqPath, tpPath, sshPath, svPath]

  if zip
    # one re-importable delivery file (collectCGMESFiles reads ZIPs directly)
    zipPath = joinpath(path, string(net.name, "_CGMES.zip"))
    open(zipPath, "w") do io
      ZipArchives.ZipWriter(io) do w
        for f in files
          ZipArchives.zip_newfile(w, basename(f))
          write(w, read(f))
        end
      end
    end
    push!(files, zipPath)
  end

  return files
end
