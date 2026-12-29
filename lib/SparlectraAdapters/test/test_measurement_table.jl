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

# file: test/test_measurement_table.jl
# purpose: tests the mRID-keyed measurement table on the ENTSO-E SmallGrid
#          (test/fixtures/cgmes_smallgrid): the format rules of the reader,
#          the import report (valid, inactive and problem rows per
#          snapshot), the group sums of injections, the sign conventions
#          (a noise-free table reproduces the SV state), and the bad-data
#          detection on the synthetic fixture
#          (test/fixtures/measurements/smallgrid_synthetic.table.csv,
#          built by tools/gen_smallgrid_measurements.jl), and the name
#          addressing of a case without CGMES, the generator from a
#          solved power flow on the shipped sp_case14, and the pseudo rows
#          for unobserved injections on both

using Test
using Sparlectra

const _SMALLGRID_DIR = joinpath(@__DIR__, "fixtures", "cgmes_smallgrid")
const _SMALLGRID_TABLE = joinpath(@__DIR__, "fixtures", "measurements", "smallgrid_synthetic.table.csv")

const _SMALLGRID_IMPORT = Ref{Any}(nothing)

# the SmallGrid import, read from the four zip files once per process; every
# caller gets its own copy
function _smallgrid_import()
  if _SMALLGRID_IMPORT[] === nothing
    _SMALLGRID_IMPORT[] = redirect_stdout(() -> importCGMES(path = sort!(filter(f -> endswith(f, ".zip"), readdir(_SMALLGRID_DIR; join = true)))), devnull)
  end
  return deepcopy(_SMALLGRID_IMPORT[])
end

# the id importMeasurementTable gives a terminal or node row
_table_row_id(r) = string(r.type, "@", isempty(r.terminal_mrid) ? r.node_mrid : r.terminal_mrid)

# a solved 110 kV triangle whose bus B2 carries two generators and two loads:
# their generated names (Gen_110, Ld_110.0) repeat at the bus. With
# `shunt_q` bus B3 also carries one shunt per entry (MVAr at 1 pu; with two
# entries their generated names repeat too).
function _shared_name_net(; shunt_q::Vector{Float64} = Float64[])
  net = Net(name = "shared_names", baseMVA = 100.0)
  for b in ("B1", "B2", "B3")
    addBus!(net = net, busName = b, vn_kV = 110.0)
  end
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B2", r_pu = 0.1, x_pu = 0.4, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "B2", toBus = "B3", r_pu = 0.1, x_pu = 0.4, b_pu = 0.0, status = 1)
  addPIModelACLine!(net = net, fromBus = "B1", toBus = "B3", r_pu = 0.1, x_pu = 0.4, b_pu = 0.0, status = 1)
  addProsumer!(net = net, busName = "B1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "B1")
  addProsumer!(net = net, busName = "B2", type = "SYNCHRONOUSMACHINE", p = 20.0, q = 5.0)
  addProsumer!(net = net, busName = "B2", type = "SYNCHRONOUSMACHINE", p = 15.0, q = 2.0)
  addProsumer!(net = net, busName = "B2", type = "ENERGYCONSUMER", p = 30.0, q = 10.0)
  addProsumer!(net = net, busName = "B2", type = "ENERGYCONSUMER", p = 25.0, q = 8.0)
  addProsumer!(net = net, busName = "B3", type = "ENERGYCONSUMER", p = 40.0, q = 12.0)
  for q in shunt_q
    addShunt!(net = net, busName = "B3", pShunt = 0.0, qShunt = q)
  end
  _, erg = runpf!(net, 40, 1e-10, 0)
  erg == 0 || error("_shared_name_net: power flow did not converge")
  return net
end

# write, read, import with the name index and estimate one table; returns
# the set and the SE result
function _estimate_table(net, rows)
  file = test_scratch_path(".table.csv")
  writeMeasurementTable(file, rows)
  set = only(importMeasurementTable(readMeasurementTable(file), nameMeasurementKeys(net)).sets)
  work = deepcopy(net)
  applyMeasurementSet!(work, set)
  se = with_state_estimation_config(update_net = false) do
    runse!(work)
  end
  return set, se
end

# The estimate of a v1 measurement vector `a` and of its converted table set
# `b` on `net`: the same J, state and dof, and the same eliminations of the
# bad-data pass (by the id map of the converter). Returns the number of
# eliminations.
function _converted_same_estimate(net, a, b, ids)
  wa = deepcopy(net)
  empty!(wa.measurements)
  append!(wa.measurements, a)
  wb = deepcopy(net)
  empty!(wb.measurements)
  append!(wb.measurements, b)
  ra, rb = (with_state_estimation_config(update_net = false) do
    runse!(w)
  end for w in (wa, wb))
  @test ra.objectiveJ === rb.objectiveJ && ra.voltages == rb.voltages && ra.dof == rb.dof
  da, db = (with_state_estimation_config(update_net = false, max_eliminations = 10) do
    runse_diagnostics(w, Measurement[m for m in w.measurements])
  end for w in (wa, wb))
  @test [get(ids, e.id, e.id) for e in da.eliminations] == [e.id for e in db.eliminations]
  @test da.final_diagnostics.objective.value === db.final_diagnostics.objective.value
  return length(da.eliminations)
end

function run_measurement_table_tests()
  @testset "measurement table: format rules" begin
    (function ()
      file = tempname() * ".csv"
      write(file, """
      # sparlectra-measurement-table v1
      # a comment above the header
      timestamp,measurement_mrid,terminal_mrid,node_mrid,type,value,sigma,source,valid
      2026-01-01T12:00Z,,t1,,P,1.5,0.1,scada,true
      2026-01-01T12:00Z,,t1,n1,P,1.5,0.1,scada,true
      2026-01-01T12:00Z,,,n1,I,1.5,0.1,scada,true
      2026-01-01T12:00Z,,t1,,P,abc,0.1,scada,true
      2026-01-01T12:00Z,,t1,,P,1.5,-1,scada,true
      2026-01-01T12:00Z,,t1,,P,1.5,0.1,scada,yes
      2020-01-01 12:00,,t1,,P,1.5,0.1,scada,true
      2026-01-01T12:00Z,,t1,,P,1.5
      2026-01-01T12:00Z,m1,,,P,1.5,,scada,true
      ,,,n1,U,110.0,,"op, manual",false
      """)
      @test isMeasurementTable(file)
      rows = readMeasurementTable(file)
      @test [r.problem for r in rows] == [:none, :key_count, :unknown_type, :bad_value, :bad_sigma, :bad_valid, :bad_timestamp, :field_count, :unknown_type, :none]
      @test rows[end].source == "op, manual" && rows[end].valid == false && rows[end].sigma === nothing
      # a file with another header is not a measurement table at all
      other = tempname() * ".csv"
      write(other, "type;bus;value\n")
      @test !isMeasurementTable(other)
      @test_throws ArgumentError readMeasurementTable(other)
      # the version line: missing or another version is refused by name;
      # the CSV v1 marker is not a table version
      body = join(filter(l -> !startswith(l, "# sparlectra-measurement-table"), readlines(file)), "\n")
      unversioned = tempname() * ".csv"
      write(unversioned, body)
      @test !isMeasurementTable(unversioned)
      @test_throws "expected '# sparlectra-measurement-table v1' before the header" readMeasurementTable(unversioned)
      v2 = tempname() * ".csv"
      write(v2, "# sparlectra-measurement-table v2\n" * body)
      @test isMeasurementTable(v2)
      @test_throws "version 'v2', this reader reads v1" readMeasurementTable(v2)
      csv1 = tempname() * ".csv"
      write(csv1, "# sparlectra-measurements v1\n" * body)
      @test !isMeasurementTable(csv1)
      @test_throws ArgumentError readMeasurementTable(csv1)
      # trailing blanks after the version are fine, other text is named
      tail = tempname() * ".csv"
      write(tail, "# sparlectra-measurement-table v1 generated by hand\n" * body)
      @test isMeasurementTable(tail)
      @test_throws "text after the version" readMeasurementTable(tail)
      write(tail, "# sparlectra-measurement-table v1 \t\n" * body)
      @test length(readMeasurementTable(tail)) == length(rows)
      # timestamps: one instant in several ISO 8601 forms is one key, an
      # impossible date or time is refused
      tsf = tempname() * ".csv"
      write(tsf, "# sparlectra-measurement-table v1\ntimestamp,measurement_mrid,terminal_mrid,node_mrid,type,value,sigma,source,valid\n" *
        join(("$(t),,,n1,U,110.0,,,true" for t in ("2026-01-01T12:00Z", "2026-01-01T12:00:00Z", "2026-01-01T12:00:00.000Z", "2026-01-01T12:00:30.500Z", "2024-02-29T00:00Z", "2026-02-30T10:00Z", "2026-01-01T25:61Z")), "\n") * "\n")
      tsr = readMeasurementTable(tsf)
      @test [r.problem for r in tsr] == [:none, :none, :none, :none, :none, :bad_timestamp, :bad_timestamp]
      @test [r.timestamp for r in tsr[1:5]] == ["2026-01-01T12:00Z", "2026-01-01T12:00Z", "2026-01-01T12:00Z", "2026-01-01T12:00:30.5Z", "2024-02-29T00:00Z"]
      # U and I are magnitudes: a negative value is refused, a negative P is
      # a direction
      negf = tempname() * ".csv"
      write(negf, "# sparlectra-measurement-table v1\ntimestamp,measurement_mrid,terminal_mrid,node_mrid,type,value,sigma,source,valid\n,,,n1,U,-110.0,,,true\n,,t1,,I,-5.0,,,true\n,,t1,,P,-5.0,,,true\n")
      @test [r.problem for r in readMeasurementTable(negf)] == [:bad_value, :bad_value, :none]
      # round trip through the writer, quoting included
      back = tempname() * ".csv"
      writeMeasurementTable(back, rows[[1, 10]])
      again = readMeasurementTable(back)
      @test [(r.terminal_mrid, r.node_mrid, r.value, r.source, r.valid) for r in again] == [(r.terminal_mrid, r.node_mrid, r.value, r.source, r.valid) for r in rows[[1, 10]]]
      @test readline(back) == "# sparlectra-measurement-table v1"
      # a comma and a quote survive the round trip; a line break cannot be
      # read back line by line, so the writer refuses it and writes nothing
      odd = MeasurementRow(1, "", "", "t1", "", "P", 1.0, 0.1, "meter \"A\", bay 2", true, :none, "")
      writeMeasurementTable(back, [odd])
      @test only(readMeasurementTable(back)).source == odd.source
      # blanks around a cell: the reader strips them, so the writer does too
      # and a second write gives the same bytes
      padded = MeasurementRow(1, "", "", " t1 ", "", "P", 1.0, 0.1, " meter A ", true, :none, "")
      f1, f2 = tempname() * ".csv", tempname() * ".csv"
      writeMeasurementTable(f1, [padded])
      writeMeasurementTable(f2, readMeasurementTable(f1))
      @test read(f1) == read(f2)
      broken = tempname() * ".csv"
      for r in (MeasurementRow(1, "", "", "t1", "", "P", 1.0, 0.1, "meter\nA", true, :none, ""), odd)
        @test_throws ArgumentError writeMeasurementTable(broken, [r]; comments = r === odd ? ["two\nlines"] : String[])
      end
      @test !isfile(broken)
      # the fixture reads and writes back byte for byte (version line,
      # comments, every number in its shortest round-trip form)
      fixture_comments = [l[3:end] for l in readlines(_SMALLGRID_TABLE) if startswith(l, "# ") && !startswith(l, "# sparlectra-measurement-table")]
      copy_file = tempname() * ".csv"
      writeMeasurementTable(copy_file, readMeasurementTable(_SMALLGRID_TABLE); comments = fixture_comments)
      @test read(copy_file) == read(_SMALLGRID_TABLE)
    end)()
  end

  @testset "measurement table: SmallGrid import report and group sums" begin
    (function ()
      result = _smallgrid_import()
      index = cgmesMeasurementKeys(result)
      rows = readMeasurementTable(_SMALLGRID_TABLE)
      imp = importMeasurementTable(rows, index)
      @test isempty(imp.rejected)
      @test [s.timestamp for s in imp.sets] == ["2026-01-01T12:00Z", "2026-01-01T13:00Z"]
      s1, s2 = imp.sets
      # snapshot 1: one row switched off, three handmade rows with one fault each
      @test s1.counts[:inactive] == 1
      @test (s1.counts[:unknown_key], s1.counts[:not_modelled], s1.counts[:unknown_type]) == (1, 1, 1)
      @test s1.counts[:rows] == s1.counts[:active] + s1.counts[:inactive] + 3
      @test sort!([p.problem for p in s1.problems]) == [:not_modelled, :unknown_key, :unknown_type]
      # snapshot 2: every injection row lands in a bus sum, nothing is lost
      @test length(s2.problems) == 0
      ninj = count(r -> r.timestamp == s2.timestamp && !isempty(r.terminal_mrid) && index.terminals[r.terminal_mrid].kind in (:injection, :shunt), rows)
      sums = filter(m -> m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas, Sparlectra.ShuntQMeas), s2.measurements)
      @test ninj > 0
      @test sum(length(s2.sources[m.id]) for m in sums) == ninj
      # a member whose only value is marked invalid makes the bus sum
      # inactive; a member without any row leaves it partial. Neither drops
      # a row silently.
      bus, members = first(sort!([(k, v) for (k, v) in index.groups if k[1] === :injection && length(v) >= 2]; by = x -> x[1][2]))
      victim = first(sort(members))
      flip(r) = MeasurementRow(r.line, r.timestamp, r.measurement_mrid, r.terminal_mrid, r.node_mrid, r.type, r.value, r.sigma, r.source, false, r.problem, r.detail)
      is_victim(r) = r.timestamp == s2.timestamp && r.terminal_mrid == victim && r.type == "P"
      s2inv = importMeasurementTable([is_victim(r) ? flip(r) : r for r in rows], index).sets[2]
      sum_p = only(m for m in s2inv.measurements if m.typ == Sparlectra.PinjMeas && m.busIdx == bus[2])
      @test !sum_p.active
      @test s2inv.counts[:invalid_rows] == 1 && s2inv.counts[:inactive] == 1
      s2cut = importMeasurementTable(filter(!is_victim, rows), index).sets[2]
      @test s2cut.counts[:partial_injection] == length(members) - 1
      @test !any(m -> m.typ == Sparlectra.PinjMeas && m.busIdx == bus[2], s2cut.measurements)
      # redundancy: U at a busbar section and at its TopologicalNode are two
      # measurements of one bus, both kept; the same key twice is a duplicate
      bbs, bbus = first(sort!([(k, b) for (k, b) in index.nodes if b > 0 && !any(r -> r.node_mrid == k, rows)]; by = first))
      tn_row = first(r for r in rows if r.timestamp == s2.timestamp && r.type == "U" && get(index.nodes, r.node_mrid, 0) == bbus)
      extra = [MeasurementRow(9001, s2.timestamp, "", "", bbs, "U", tn_row.value, tn_row.sigma, "test", true, :none, ""),
        MeasurementRow(9002, tn_row.timestamp, "", "", tn_row.node_mrid, "U", tn_row.value, tn_row.sigma, "test", true, :none, "")]
      s2red = importMeasurementTable(vcat(rows, extra), index).sets[2]
      @test count(m -> m.typ == Sparlectra.VmMeas && m.busIdx == bbus, s2red.measurements) == 2
      @test s2red.counts[:duplicate] == 1 && only(s2red.problems).line == 9002
      # the report names every problem row with its line
      report = measurementImportReport(imp)
      @test all(p -> occursin("line $(p.line): $(p.problem)", report), s1.problems)
    end)()
  end

  @testset "measurement table: noise-free table reproduces the SV state" begin
    (function ()
      # sign and unit conventions: branch flows into the branch, U in kV;
      # an estimate on exact values has to land on the SV voltages
      result = _smallgrid_import()
      rows = generateMeasurementTableFromSV(result; noise = false)
      @test rows == generateMeasurementTableFromSV(result; noise = false)
      @test_throws ArgumentError generateMeasurementTableFromSV(result; sigma_u_rel = 0.0)
      @test_throws ArgumentError generateMeasurementTableFromSV(result; bad_data_sigmas = NaN)
      set = importMeasurementTable([MeasurementRow(i, r.timestamp, r.measurement_mrid, r.terminal_mrid, r.node_mrid, r.type, r.value, r.sigma, r.source, r.valid, :none, "") for (i, r) in enumerate(rows)], cgmesMeasurementKeys(result)).sets[1]
      @test length(set.measurements) == length(rows)
      # without zero-injection rows: the SV state of the delivery itself
      # leaves up to 0.14 MVAr at its passive buses, so ZI rows at 1 kW
      # would move the estimate off the SV voltages this test compares with
      applyMeasurementSet!(result.net, set; zero_injection = false)
      se = with_state_estimation_config(update_net = false) do
        runse!(result.net)
      end
      @test se.converged
      @test se.objectiveJ < 1e-8
      dvm = [abs(abs(se.voltages[m.busIdx]) - m.value) for m in set.measurements if m.typ == Sparlectra.VmMeas]
      @test maximum(dvm) < 1e-8
    end)()
  end

  @testset "measurement table: branch open at one end in a CGMES case" begin
    (function ()
      # runse! refuses flow measurements on a branch open at one terminal,
      # so the CGMES index and the SV generator leave both of its ends out
      # and name the reason; the estimate on the rest runs
      result = _smallgrid_import()
      net = result.net
      degree = zeros(Int, length(net.nodeVec))
      for br in net.branchVec
        br.status == 1 || continue
        degree[br.fromBus] += 1
        degree[br.toBus] += 1
      end
      k = first(k for (k, br) in enumerate(net.branchVec) if br.status == 1 && degree[br.fromBus] >= 3 && degree[br.toBus] >= 3)
      # the importer sets status 0 for such a branch; a net changed in code
      # can carry status 1 with one terminal flag 0 (branch_terminal_state
      # reads that as open_to), and only that state reached the guard
      net.branchVec[k].to_status = 0
      terms = [t for (t, (bidx, _)) in result.branch_side_of_terminal if bidx == net.branchVec[k].branchIdx]
      @test length(terms) == 2
      index = cgmesMeasurementKeys(result)
      @test all(t -> index.terminals[Sparlectra.measurement_key(t)].kind === :not_modelled && occursin("partially open", index.terminals[Sparlectra.measurement_key(t)].detail), terms)
      rows = generateMeasurementTableFromSV(result; noise = false)
      @test !any(r -> r.terminal_mrid in Set(Sparlectra.measurement_key(t) for t in terms), rows)
      # a row on such a terminal is reported, not handed to the estimator
      table = [MeasurementRow(i, r.timestamp, r.measurement_mrid, r.terminal_mrid, r.node_mrid, r.type, r.value, r.sigma, r.source, r.valid, :none, "") for (i, r) in enumerate(rows)]
      push!(table, MeasurementRow(length(rows) + 1, "", "", Sparlectra.measurement_key(terms[1]), "", "P", 1.0, 0.1, "test", true, :none, ""))
      set = only(importMeasurementTable(table, index).sets)
      @test only(set.problems).problem === :not_modelled && only(set.problems).line == length(rows) + 1
      # no ZI rows, as in the SV test above (SV mismatch at passive buses)
      applyMeasurementSet!(net, set; zero_injection = false)
      se = with_state_estimation_config(update_net = false) do
        runse!(net)
      end
      @test se.converged
      @test se.objectiveJ < 1e-8
    end)()
  end

  @testset "measurement table: pseudo rows for unobserved injections" begin
    (function ()
      # sp_case14 (name keys): the injection rows of the pure load buses are
      # cut; the generator writes exactly those members from the setpoints,
      # which equal the solved values at a load bus, so the noise-free state
      # is reproduced
      net = load_fixture_net("sp_case14")
      _, erg = runpf!(net, 40, 1e-10, 0)
      @test erg == 0
      Vpf = Sparlectra.buildVoltageVector(net)
      index = nameMeasurementKeys(net)
      exact = generateMeasurementTableFromPF(net; noise = false, include_injections = true)
      @test isempty(generatePseudoMeasurementTable(net, exact; sigma = 10.0))
      loads = Set(k for (k, t) in index.terminals if t.kind === :injection && t.detail == "load")
      @test length(loads) >= 3
      cut = filter(r -> !(r.terminal_mrid in loads), exact)
      pseudo = generatePseudoMeasurementTable(net, cut; sigma = 10.0, sigma_q = 20.0)
      @test Set((r.terminal_mrid, r.type) for r in pseudo) == Set((k, t) for k in loads for t in ("P", "Q"))
      @test all(r -> r.source == "pseudo;ssh" && r.valid && r.sigma == (r.type == "P" ? 10.0 : 20.0), pseudo)
      set, se = _estimate_table(net, vcat(cut, pseudo))
      @test isempty(set.problems)
      @test se.converged
      @test se.objectiveJ < 1e-8
      @test maximum(abs.(se.voltages .- Vpf)) < 1e-6
      # origin from the source token: the bus sums that use a pseudo row are
      # :pseudo, every other row :measured
      pbus = Set(index.terminals[k].busIdx for k in loads)
      isPseudoSum(m) = m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx in pbus
      @test count(isPseudoSum, set.measurements) == 2 * length(pbus)
      @test all(m -> m.origin === (isPseudoSum(m) ? :pseudo : :measured), set.measurements)
      # the origin survives the noise re-draw, and the table writer (the Web
      # UI noise path writes net.measurements back) keeps the token, so the
      # written set reads back with the same origins
      work = deepcopy(net)
      applyMeasurementSet!(work, set; zero_injection = false)
      addMeasurementNoise!(work)
      @test [m.origin for m in work.measurements] == [m.origin for m in set.measurements]
      conv = Sparlectra._measurement_table_from_measurements(work, work.measurements, index)
      @test isempty(conv.problems)
      @test count(r -> occursin("pseudo", r.source), conv.rows) == 2 * length(pbus)
      file0 = test_scratch_path(".table.csv")
      writeMeasurementTable(file0, conv.rows)
      back = only(importMeasurementTable(readMeasurementTable(file0), index).sets)
      @test Dict(conv.ids[m.id] => m.origin for m in work.measurements) == Dict(m.id => m.origin for m in back.measurements)
      for kw in ((sigma = 0.0,), (sigma = NaN,), (sigma = 1.0, sigma_q = -1.0))
        @test_throws ArgumentError generatePseudoMeasurementTable(net, cut; kw...)
      end

      # SmallGrid (mRID keys): set 2 observes every injection, so nothing is
      # written for it; set 1 has no injection rows, so every member gets P
      # and Q. Cutting the injection rows of some load buses of set 2 gives
      # pseudo rows for exactly their members, and the estimate on the
      # filled set stays consistent (real rows win at sigma 5 MW).
      result = _smallgrid_import()
      cindex = cgmesMeasurementKeys(result)
      rows = readMeasurementTable(_SMALLGRID_TABLE)
      ts1, ts2 = "2026-01-01T12:00Z", "2026-01-01T13:00Z"
      groups = sort!([(k[2], v) for (k, v) in cindex.groups if k[1] === :injection]; by = first)
      nmembers = sum(length(v) for (_, v) in groups)
      full = generatePseudoMeasurementTable(result, rows; sigma = 5.0)
      @test count(r -> r.timestamp == ts1, full) == 2 * nmembers
      @test count(r -> r.timestamp == ts2, full) == 0
      loadbuses = filter(g -> all(m -> cindex.terminals[m].detail == "EnergyConsumer", g[2]), groups)
      @test any(g -> length(g[2]) == 2, loadbuses)
      victims = Set(m for (_, v) in [loadbuses[1:2]; first(filter(g -> length(g[2]) == 2, loadbuses))] for m in v)
      rows2 = filter(r -> r.timestamp == ts2 && !(r.terminal_mrid in victims), rows)
      pseudo2 = generatePseudoMeasurementTable(result, rows2; sigma = 5.0)
      @test Set((r.terminal_mrid, r.type) for r in pseudo2) == Set((m, t) for m in victims for t in ("P", "Q"))
      @test all(r -> r.timestamp == ts2, pseudo2)
      # through the writer and the reader, like any table
      file = test_scratch_path(".table.csv")
      writeMeasurementTable(file, vcat(rows2, pseudo2))
      set2 = only(importMeasurementTable(readMeasurementTable(file), cindex).sets)
      @test isempty(set2.problems)
      @test count(m -> m.typ == Sparlectra.PinjMeas, set2.measurements) == length(groups)
      # one member of a two-member bus cut: its sum mixes a measured and a
      # pseudo row and is :pseudo, nothing else is
      two = first(filter(g -> length(g[2]) == 2, loadbuses))
      rows3 = filter(r -> r.timestamp == ts2 && r.terminal_mrid != two[2][1], rows)
      file3 = test_scratch_path(".table.csv")
      writeMeasurementTable(file3, vcat(rows3, generatePseudoMeasurementTable(result, rows3; sigma = 5.0)))
      set3 = only(importMeasurementTable(readMeasurementTable(file3), cindex).sets)
      @test sort!([(m.busIdx, m.typ) for m in set3.measurements if m.origin === :pseudo]; by = string) == sort!([(two[1], Sparlectra.PinjMeas), (two[1], Sparlectra.QinjMeas)]; by = string)
      work = deepcopy(result.net)
      applyMeasurementSet!(work, set2)
      se2 = with_state_estimation_config(update_net = false) do
        runse!(work)
      end
      @test se2.converged
      @test se2.objectiveJ / se2.dof < 1.5
    end)()
  end

  @testset "measurement table: bus balances, angles and the shunt bay current" begin
    (function ()
      # one shunt at B3: its bay current is a modelled quantity
      net = _shared_name_net(shunt_q = [6.0])
      V = Sparlectra.buildVoltageVector(net)
      busname = Dict(b => n for (n, b) in net.busDict)
      ref = generateMeasurementsFromPF(net; includeVa = true, includeImag = true, includeIa = true, noise = false)
      bay = Measurement(typ = Sparlectra.ImagMeas, value = 1.0, sigma = 1.0, busIdx = 3)
      ibay = abs(Sparlectra._end_current_A(net, bay, V, nothing))
      Row = NamedTuple{(:timestamp, :measurement_mrid, :terminal_mrid, :node_mrid, :type, :value, :sigma, :source, :valid),Tuple{String,String,String,String,String,Float64,Float64,String,Bool}}
      tname = Dict(Sparlectra.PflowMeas => "P", Sparlectra.QflowMeas => "Q", Sparlectra.ImagMeas => "I", Sparlectra.IaMeas => "Ia", Sparlectra.PinjMeas => "P", Sparlectra.QinjMeas => "Q", Sparlectra.VaMeas => "Va")
      rows = Row[]
      for m in ref
        if m.typ == Sparlectra.VmMeas
          vn = net.nodeVec[m.busIdx].comp.cVN
          push!(rows, Row(("", "", "", busname[m.busIdx], "U", m.value * vn, m.sigma * vn, "test", true)))
        elseif m.busIdx !== nothing
          push!(rows, Row(("", "", "", busname[m.busIdx], tname[m.typ], m.value, m.sigma, "test", true)))
        else
          push!(rows, Row(("", "", net.branchVec[m.branchIdx].comp.cName * ":" * string(m.direction), "", tname[m.typ], m.value, m.sigma, "test", true)))
        end
      end
      shunt = only(net.shuntVec).comp.cName
      push!(rows, Row(("", "", shunt, "", "I", ibay, 0.5, "test", true)))
      # an angle at an injection is no modelled quantity
      gen = only(k for (k, t) in nameMeasurementKeys(net).terminals if t.kind === :injection && t.busIdx == 1)
      push!(rows, Row(("", "", gen, "", "Ia", 10.0, 1.0, "test", true)))
      file = test_scratch_path(".table.csv")
      writeMeasurementTable(file, rows)
      imp = importMeasurementTable(readMeasurementTable(file), nameMeasurementKeys(net))
      set = only(imp.sets)
      @test get(set.counts, :unsupported, 0) == 1 && length(set.problems) == 1
      key(m) = (m.typ, m.busIdx, m.branchIdx, m.direction)
      got = Dict(key(m) => m for m in set.measurements)
      # every type of the generator arrives with the value it was written with
      for m in ref
        g = got[key(m)]
        @test g.value == (m.typ == Sparlectra.VmMeas ? (m.value * net.nodeVec[m.busIdx].comp.cVN) / net.nodeVec[m.busIdx].comp.cVN : m.value)
      end
      @test Set(m.typ for m in set.measurements) == Set([Sparlectra.VmMeas, Sparlectra.VaMeas, Sparlectra.PinjMeas, Sparlectra.QinjMeas, Sparlectra.PflowMeas, Sparlectra.QflowMeas, Sparlectra.ImagMeas, Sparlectra.IaMeas])
      sb = only(m for m in set.measurements if m.typ == Sparlectra.ImagMeas && m.busIdx == 3)
      @test sb.value == ibay && sb.sigma == 0.5
      # the bus balance P of B2 and its prosumer sum would both be redundant
      # meters; here only the balance is written, and the noise-free set
      # reproduces the solved state
      work = deepcopy(net)
      applyMeasurementSet!(work, set; zero_injection = false)
      se = with_state_estimation_config(update_net = false) do
        runse!(work)
      end
      @test se.converged && se.objectiveJ < 1e-8
      @test maximum(abs.(se.voltages .- V)) < 1e-7
      # two shunts at one bus: their bay current is not the sum of the
      # magnitudes, so I rows there are unsupported
      net2 = _shared_name_net(shunt_q = [6.0, 3.0])
      skeys = sort!([k for (k, t) in nameMeasurementKeys(net2).terminals if t.kind === :shunt])
      f2 = test_scratch_path(".table.csv")
      # a zero-injection balance keeps its sigma and gets the ZI id
      writeMeasurementTable(f2, vcat([Row(("", "", k, "", "I", 1.0, 0.5, "test", true)) for k in skeys], [Row(("", "", "", "B3", "P", 0.0, 0.05, "converted;v1;zero_injection", false))]))
      s2 = only(importMeasurementTable(readMeasurementTable(f2), nameMeasurementKeys(net2)).sets)
      @test s2.counts[:unsupported] == 2
      zi = only(s2.measurements)
      @test zi.id == "ZI_PINJ_bus_3" && zi.typ == Sparlectra.PinjMeas && zi.sigma == 0.05 && !zi.active
      # a bus link end is a link flow target: a P row at the to end becomes
      # a link measurement with the opposite sign (positive from the link's
      # from bus), Q at the from end keeps its sign, I is unsupported; the
      # set written back as a table carries both rows at the from end, an
      # open link resolves to not_modelled
      net3 = deepcopy(net)
      net3._locked = false
      addBus!(net = net3, busName = "B4", vn_kV = 110.0)
      addLink!(net = net3, fromBus = "B3", toBus = "B4")
      lname = net3.linkVec[1].cName
      idx3 = nameMeasurementKeys(net3)
      t = idx3.terminals[lname * ":to"]
      @test t.kind === :link && t.branchIdx == 1 && t.direction === :to
      f3 = test_scratch_path(".table.csv")
      writeMeasurementTable(f3, [Row(("", "", lname * ":to", "", "P", 5.0, 0.5, "test", true)), Row(("", "", lname * ":from", "", "Q", -2.0, 0.5, "test", true)), Row(("", "", lname * ":from", "", "I", 10.0, 1.0, "test", true))])
      s3 = only(importMeasurementTable(readMeasurementTable(f3), idx3).sets)
      @test s3.counts[:unsupported] == 1
      lp = only(m for m in s3.measurements if m.typ == Sparlectra.PflowMeas)
      lq = only(m for m in s3.measurements if m.typ == Sparlectra.QflowMeas)
      @test lp.linkIdx == 1 && lp.value == -5.0 && lp.direction === :from && lp.active && lp.branchIdx === nothing
      @test lq.linkIdx == 1 && lq.value == -2.0
      back3 = Sparlectra._measurement_table_from_measurements(net3, s3.measurements, idx3)
      @test isempty(back3.problems)
      @test sort!([(r.terminal_mrid, r.type, r.value) for r in back3.rows]) == [(lname * ":from", "P", "-5.0"), (lname * ":from", "Q", "-2.0")]
      net3.linkVec[1].status = 0
      @test nameMeasurementKeys(net3).terminals[lname * ":from"].kind === :not_modelled
      # CGMES: the closed breaker of sp_casePST is a bus link; its terminals
      # resolve to the link, one at each end
      pst = redirect_stdout(() -> importCGMES(path = cgmes_fixture_dir("sp_casePST")), devnull)
      lt = [t for t in values(cgmesMeasurementKeys(pst).terminals) if t.kind === :link]
      @test length(lt) == 2 && Set(t.direction for t in lt) == Set([:from, :to]) && all(t -> t.branchIdx == 1, lt)
    end)()
  end


  @testset "measurement table: converter from the measurement CSV v1" begin
    (function ()
      net = load_fixture_net("sp_case14")
      _, erg = runpf!(net, 40, 1e-10, 0)
      @test erg == 0
      # a v1 set with every type the table carries: voltages and angles,
      # bus balances, flows, currents and current angles at branch ends,
      # zero-injection rows with a sigma of their own, an inactive row, and
      # one row the table cannot take twice (a duplicate quantity)
      ms = generateMeasurementsFromPF(net; noise = true, includeVa = true, includeImag = true, includeIa = true, rng = Sparlectra.Batch.Random.Xoshiro(5))
      passive = findPassiveBuses(net)
      filter!(m -> !(m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx in passive), ms)
      addZeroInjectionMeasurements!(ms; net = net, busIdxs = passive, sigma = 0.05)
      ms[3] = Measurement(typ = ms[3].typ, value = ms[3].value, sigma = ms[3].sigma, active = false, busIdx = ms[3].busIdx, id = ms[3].id, origin = ms[3].origin)
      push!(ms, ms[1])
      empty!(net.measurements)
      append!(net.measurements, ms)
      d = mktempdir()
      v1 = joinpath(d, "sp_case14.v1.csv")
      truth = ["truth_value,$(m.id),$(repr(m.value))" for m in ms[1:5]]
      writeMeasurementsCSV(net; file = v1, headerComments = ["case: sp_case14.scf.json", "critical_rows: $(ms[2].id) $(ms[4].id)"], footerComments = truth)
      tbl = joinpath(d, "sp_case14.table.csv")
      res = convertMeasurementsV1(v1, net; out = tbl)
      # the duplicate and the negative currents the noise drew are listed
      # with their lines, in the result and the table
      neg = [k for (k, m) in enumerate(ms) if m.typ == Sparlectra.ImagMeas && m.value < 0.0]
      @test !isempty(neg)
      @test [(p.line, p.problem) for p in res.problems] == vcat([(k + 4, :bad_value) for k in neg], [(length(ms) + 4, :duplicate)])
      @test res.rows == length(ms) - 1 - length(neg)
      lines = readlines(tbl)
      @test lines[1] == "# sparlectra-measurement-table v1" && lines[2] == "# case: sp_case14.scf.json"
      @test any(l -> startswith(l, "# not converted: line $(length(ms) + 4) ") && occursin("duplicate", l), lines)
      # comment ids follow the rows
      @test "# critical_rows: $(res.ids[ms[2].id]) $(res.ids[ms[4].id])" in lines
      @test all("# truth_value,$(res.ids[m.id]),$(repr(m.value))" in lines for m in ms[1:5])
      @test count(r -> occursin("zero_injection", r.source), readMeasurementTable(tbl)) == 2 * length(passive)
      # back in pu: the import gives the v1 measurements bit for bit, in
      # their order, with the ids the converter announced
      # (the v1 side as the converter's private parse reads it; the public
      # v1 reader was removed in 0.50.0)
      ref_ms = Sparlectra._read_measurements_csv_v1(net, v1).measurements
      @test ref_ms == ms
      a = [m for (k, m) in enumerate(ref_ms[1:(end-1)]) if !(k in neg)]
      set = only(importMeasurementTable(readMeasurementTable(tbl), nameMeasurementKeys(net)).sets)
      b = set.measurements
      @test isempty(set.problems) && length(a) == length(b)
      @test all(x.typ == y.typ && x.value === y.value && x.sigma === y.sigma && x.active == y.active && x.busIdx == y.busIdx && x.branchIdx == y.branchIdx && x.direction == y.direction for (x, y) in zip(a, b))
      @test all(res.ids[x.id] == y.id for (x, y) in zip(a, b))
      @test count(m -> startswith(m.id, "ZI_") && m.sigma == 0.05, b) == 2 * length(passive)
      # the same estimate and the same eliminations
      _converted_same_estimate(net, a, b, res.ids)
      # a CGMES case keyed by mRID: the first SmallGrid set with its gross
      # errors, written as v1 with mRID bus references and converted back
      result = _smallgrid_import()
      index = cgmesMeasurementKeys(result)
      sg = first(importMeasurementTable(readMeasurementTable(_SMALLGRID_TABLE), index).sets)
      sgnet = result.net
      empty!(sgnet.measurements)
      append!(sgnet.measurements, sg.measurements)
      v1sg = joinpath(d, "smallgrid.v1.csv")
      writeMeasurementsCSV(sgnet; file = v1sg, busReference = :mrid)
      ressg = convertMeasurementsV1(v1sg, sgnet; out = joinpath(d, "smallgrid.table.csv"), index = index)
      # the group sums of the fixture are bus balances in v1 and stay so
      @test isempty(ressg.problems)
      refsg_ms = Sparlectra._read_measurements_csv_v1(sgnet, v1sg).measurements
      setsg = only(importMeasurementTable(readMeasurementTable(ressg.file), index).sets)
      @test length(refsg_ms) == length(setsg.measurements)
      @test all(x.typ == y.typ && x.value === y.value && x.sigma === y.sigma && x.active == y.active for (x, y) in zip(refsg_ms, setsg.measurements))
      elim = _converted_same_estimate(sgnet, refsg_ms, setsg.measurements, ressg.ids)
      @test elim >= 1
      # a link flow goes to a terminal row of its link; rows the table has
      # no place for (a current on a link) are listed, not dropped
      link = Measurement(typ = Sparlectra.PflowMeas, value = 1.0, sigma = 0.1, direction = :from, id = "link_row", linkIdx = 1)
      ilink = Measurement(typ = Sparlectra.ImagMeas, value = 1.0, sigma = 0.1, direction = :from, id = "link_i", linkIdx = 1)
      lnet = deepcopy(net)
      lnet._locked = false
      addBus!(net = lnet, busName = "LB", vn_kV = lnet.nodeVec[1].comp.cVN)
      addLink!(net = lnet, fromBus = lnet.nodeVec[2].comp.cName, toBus = "LB")
      conv = Sparlectra._measurement_table_from_measurements(lnet, [link, ilink], nameMeasurementKeys(lnet))
      @test length(conv.rows) == 1 && only(conv.rows).type == "P" && only(conv.problems).problem === :unsupported
    end)()
  end

end
