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

function run_measurement_table_tests()

  @testset "measurement table: U through a terminal follows its node" begin
    (function ()
      # an Analog U on a terminal reads the voltage of the terminal's node:
      # on a switch terminal at an energized node it is a VmMeas there, on a
      # terminal at a de-energized node it is not_modelled (the terminal
      # target keeps its real bus, as cgmesMeasurementKeys builds it)
      T = Sparlectra.MeasurementTarget
      index = Sparlectra.MeasurementKeyIndex(
        Dict("sw_live" => T(:not_modelled, 1, 0, :none, "Breaker is not a modelled equipment"), "ld_dead" => T(:not_modelled, 2, 0, :none, "EnergyConsumer at a node that is not energized")),
        Dict("tn_live" => 1, "tn_dead" => 0),
        Dict("a_live" => ("sw_live", "U", "LineToLineVoltage"), "a_dead" => ("ld_dead", "U", "LineToLineVoltage")),
        Dict{Tuple{Symbol,Int},Vector{String}}(), [110.0, 110.0])
      rows = [MeasurementRow(1, "", "a_live", "", "", "", 111.0, 0.5, "scada", true, :none, ""), MeasurementRow(2, "", "a_dead", "", "", "", 108.0, 0.5, "scada", true, :none, "")]
      set = only(importMeasurementTable(rows, index).sets)
      @test only(set.measurements).typ == Sparlectra.VmMeas && only(set.measurements).busIdx == 1
      @test only(set.problems).line == 2 && only(set.problems).problem === :not_modelled
      # the report names the terminal and the bus of its node, not the
      # terminal as a node
      @test occursin("terminal ld_dead", only(set.problems).detail) && occursin("bus 2", only(set.problems).detail)
      # a negative U through an Analog is refused like a negative U row
      neg_index = Sparlectra.MeasurementKeyIndex(index.terminals, index.nodes, merge(index.analogs, Dict("a_neg" => ("sw_live", "U", "LineToLineVoltage"))), index.groups, index.bus_kV)
      neg = only(importMeasurementTable([MeasurementRow(3, "", "a_neg", "", "", "", -111.0, 0.5, "scada", true, :none, "")], neg_index).sets)
      @test isempty(neg.measurements) && only(neg.problems).problem === :bad_value
    end)()
  end

  @testset "measurement table: invalid row next to a valid one of a member" begin
    (function ()
      # two Analogs on one load terminal, one marked invalid: the bus sum uses
      # the valid one and the invalid row is reported with its line
      T = Sparlectra.MeasurementTarget
      index = Sparlectra.MeasurementKeyIndex(
        Dict("ld1" => T(:injection, 1, 0, :none, "EnergyConsumer")), Dict("tn1" => 1),
        Dict("a1" => ("ld1", "P", "ThreePhaseActivePower"), "a2" => ("ld1", "P", "ThreePhaseActivePower")),
        Dict((:injection, 1) => ["ld1"]), [110.0])
      rows = [MeasurementRow(10, "", "a1", "", "", "", 5.0, 0.1, "a", true, :none, ""), MeasurementRow(11, "", "a2", "", "", "", 50.0, 0.1, "b", false, :none, "")]
      set = only(importMeasurementTable(rows, index).sets)
      m = only(set.measurements)
      @test m.typ == Sparlectra.PinjMeas && m.active && m.value == -5.0 && set.sources[m.id] == [10]
      @test only(set.problems).line == 11 && only(set.problems).problem === :invalid_unused
      @test occursin("line 11: invalid_unused", measurementImportReport(importMeasurementTable(rows, index)))
      # in an inactive sum (the second member has only an invalid row) the
      # first member still uses its valid row; its invalid row is reported
      index2 = Sparlectra.MeasurementKeyIndex(
        Dict("ld1" => T(:injection, 1, 0, :none, "EnergyConsumer"), "ld2" => T(:injection, 1, 0, :none, "EnergyConsumer")), Dict("tn1" => 1),
        Dict("a1" => ("ld1", "P", "ThreePhaseActivePower"), "a2" => ("ld1", "P", "ThreePhaseActivePower"), "b1" => ("ld2", "P", "ThreePhaseActivePower")),
        Dict((:injection, 1) => ["ld1", "ld2"]), [110.0])
      rows2 = [rows; MeasurementRow(12, "", "b1", "", "", "", 1.0, 0.1, "c", false, :none, "")]
      set2 = only(importMeasurementTable(rows2, index2).sets)
      m2 = only(set2.measurements)
      @test !m2.active && m2.value == -6.0 && set2.sources[m2.id] == [10, 12]
      @test only(set2.problems).line == 11 && only(set2.problems).problem === :invalid_unused
    end)()
  end

  @testset "measurement table: generator from a solved power flow" begin
    (function ()
      net = load_fixture_net("sp_case14")
      _, erg = runpf!(net, 40, 1e-10, 0)
      @test erg == 0
      Vpf = Sparlectra.buildVoltageVector(net)
      index = nameMeasurementKeys(net)
      estimate(rows) = begin
        file = test_scratch_path(".table.csv")
        writeMeasurementTable(file, rows)
        set = only(importMeasurementTable(readMeasurementTable(file), index).sets)
        work = deepcopy(net)
        applyMeasurementSet!(work, set)
        se = with_state_estimation_config(update_net = false) do
          runse!(work)
        end
        (set, se)
      end
      # noise 0 reproduces the solved state (acceptance 1e-6 pu), with and
      # without the injection rows (their sign: power into the equipment)
      for inj in (false, true)
        set, se = estimate(generateMeasurementTableFromPF(net; noise = false, include_injections = inj))
        @test isempty(set.problems)
        @test se.converged
        @test se.objectiveJ < 1e-8
        @test maximum(abs.(se.voltages .- Vpf)) < 1e-6
        @test inj == any(m -> m.typ == Sparlectra.PinjMeas, set.measurements)
      end
      # a sigma whose weight 1/sigma^2 overflows is lifted to the floor of the
      # CSV v1 reader and counted; the estimate keeps a finite J
      exact = generateMeasurementTableFromPF(net; noise = false)
      tiny_u = findfirst(r -> r.type == "U", exact)
      tiny_p = findfirst(r -> r.type == "P", exact)
      set, se = estimate([i in (tiny_u, tiny_p) ? merge(r, (sigma = 1e-200,)) : r for (i, r) in enumerate(exact)])
      @test set.counts[:sigma_lifted] == 2
      @test count(m -> m.sigma == Sparlectra.ZERO_INJECTION_SIGMA, set.measurements) == 2
      @test se.converged && isfinite(se.objectiveJ)
      # the floor follows state_estimation.zero_injection_sigma_mva below
      # ZERO_INJECTION_SIGMA (a zero-injection row written at 1e-7 keeps
      # it) and never rises above it (30 would lift every real row)
      tiny_file = test_scratch_path(".table.csv")
      writeMeasurementTable(tiny_file, [i in (tiny_u, tiny_p) ? merge(r, (sigma = 1e-200,)) : r for (i, r) in enumerate(exact)])
      for (zs, floor) in ((1e-7, 1e-7), (30.0, Sparlectra.ZERO_INJECTION_SIGMA))
        tiny_set = with_state_estimation_config(zero_injection_sigma_mva = zs) do
          only(importMeasurementTable(readMeasurementTable(tiny_file), index).sets)
        end
        @test tiny_set.counts[:sigma_lifted] == 2
        @test count(m -> m.sigma == floor, tiny_set.measurements) == 2
      end
      # the keyword is the sigma of the caller's configuration (the SE
      # service passes its case value) and wins over the active default
      kw_set = only(importMeasurementTable(readMeasurementTable(tiny_file), index; zero_injection_sigma = 1e-7).sets)
      @test count(m -> m.sigma == 1e-7, kw_set.measurements) == 2
      # coverage: the share of buses and branch ends, drawn by the seed
      full = generateMeasurementTableFromPF(net; noise = false)
      half = generateMeasurementTableFromPF(net; noise = false, coverage = 0.5, seed = 3)
      nU(rows) = count(r -> r.type == "U", rows)
      nP(rows) = count(r -> r.type == "P", rows)
      @test nU(full) == length(net.nodeVec) && nP(full) == 2 * length(net.branchVec)
      @test nU(half) == round(Int, 0.5 * nU(full)) && nP(half) == round(Int, 0.5 * nP(full))
      @test half == generateMeasurementTableFromPF(net; noise = false, coverage = 0.5, seed = 3)
      @test half != generateMeasurementTableFromPF(net; noise = false, coverage = 0.5, seed = 4)
      # noise and gross errors follow the seed as well
      noisy = generateMeasurementTableFromPF(net; bad_data_fraction = 0.05, seed = 7)
      @test noisy == generateMeasurementTableFromPF(net; bad_data_fraction = 0.05, seed = 7)
      @test count(r -> r.source == "synthetic;bad_data", noisy) == round(Int, 0.05 * length(noisy))
      @test_throws ArgumentError generateMeasurementTableFromPF(net; coverage = 1.5)
      # a sigma the reader would reject (0 floor, 0 relative U sigma) is refused
      for kw in ((sigma_u_rel = 0.0,), (sigma_pq_floor = 0.0,), (sigma_pq_rel = -0.01,), (bad_data_sigmas = NaN, bad_data_fraction = 0.5), (bad_data_sigmas = -1.0,))
        @test_throws ArgumentError generateMeasurementTableFromPF(net; kw...)
      end
    end)()
  end

  @testset "measurement table: repeated names at one bus" begin
    (function ()
      # two generators and two loads at B2 share their generated names; each
      # gets an addressable key with its order at the bus and stays a member
      # of the bus sum
      net = _shared_name_net()
      index = nameMeasurementKeys(net)
      gkeys = ["Gen_110@B2#1", "Gen_110@B2#2", "Ld_110.0@B2#1", "Ld_110.0@B2#2"]
      @test all(k -> index.terminals[k].kind === :injection && index.terminals[k].busIdx == 2, gkeys)
      @test sort(index.groups[(:injection, 2)]) == sort(gkeys)
      # noise 0 with the injection rows reproduces the solved state
      Vpf = Sparlectra.buildVoltageVector(net)
      rows = generateMeasurementTableFromPF(net; noise = false, include_injections = true)
      set, se = _estimate_table(net, rows)
      @test isempty(set.problems)
      @test se.converged
      @test maximum(abs.(se.voltages .- Vpf)) < 1e-6
      pinj = only(m for m in set.measurements if m.typ == Sparlectra.PinjMeas && m.busIdx == 2)
      @test isapprox(pinj.value, 20.0 + 15.0 - 30.0 - 25.0; atol = 1e-9)
      # a member without a row gives no sum (partial_injection), never a sum
      # over the remaining members
      cut, _ = _estimate_table(net, filter(r -> r.terminal_mrid != "Gen_110@B2#2", rows))
      @test !any(m -> m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx == 2, cut.measurements)
      @test cut.counts[:partial_injection] == 6
      # a prosumer without a name has no key, but it stays a member: the sum
      # at its bus is partial instead of being formed without it
      unnamed = deepcopy(net)
      unnamed.prosumpsVec[3].comp.cName = ""
      uindex = nameMeasurementKeys(unnamed)
      @test length(uindex.groups[(:injection, 2)]) == 4
      uset, _ = _estimate_table(unnamed, generateMeasurementTableFromPF(unnamed; noise = false, include_injections = true))
      @test !any(m -> m.typ in (Sparlectra.PinjMeas, Sparlectra.QinjMeas) && m.busIdx == 2, uset.measurements)
      @test uset.counts[:partial_injection] == 6
    end)()
  end

  @testset "measurement table: name keys keep their exact form" begin
    (function ()
      # bus names "_B9" and "B9" are two buses: the canonical mRID form (no
      # leading "_") must not merge them, or a U row lands on the other bus
      net = Net(name = "names", baseMVA = 100.0)
      for b in ("B1", "_B9", "B9", "B7", " B7")
        addBus!(net = net, busName = b, vn_kV = 110.0)
      end
      for b in ("_B9", "B9", "B7", " B7")
        addACLine!(net = net, fromBus = "B1", toBus = b, r_ohm = 1.0, x_ohm = 4.0)
      end
      addProsumer!(net = net, busName = "B1", type = "EXTERNALNETWORKINJECTION", vm_pu = 1.0, va_deg = 0.0, referencePri = "B1")
      addProsumer!(net = net, busName = "_B9", type = "ENERGYCONSUMER", p = 10.0, q = 2.0)
      addProsumer!(net = net, busName = "B9", type = "ENERGYCONSUMER", p = 30.0, q = 6.0)
      _, erg = runpf!(net, 40, 1e-10, 0)
      @test erg == 0
      index = nameMeasurementKeys(net)
      @test index.nodes["_B9"] == net.busDict["_B9"] && index.nodes["B9"] == net.busDict["B9"]
      R(l, node, v) = MeasurementRow(l, "", "", "", node, "U", v, 0.2, "t", true, :none, "")
      set = only(importMeasurementTable([R(1, "_B9", 109.0), R(2, "B9", 108.0), R(3, "B7", 110.0)], index).sets)
      bus_of(v) = only(m.busIdx for m in set.measurements if isapprox(m.value * 110.0, v))
      @test bus_of(109.0) == net.busDict["_B9"] && bus_of(108.0) == net.busDict["B9"]
      # "B7" and " B7" read as one key (the reader strips cells): ambiguous,
      # a named problem row, never one of the two buses
      p = only(set.problems)
      @test p.line == 3 && p.problem === :not_modelled && occursin("2 buses", p.detail)
      # the mRID index keeps the canonical form: "_tn1" finds "tn1"
      T = Sparlectra.MeasurementTarget
      cidx = Sparlectra.MeasurementKeyIndex(Dict{String,T}(), Dict("tn1" => 1), Dict{String,Tuple{String,String,String}}(), Dict{Tuple{Symbol,Int},Vector{String}}(), [110.0])
      @test only(only(importMeasurementTable([R(1, "_tn1", 110.0)], cidx).sets).measurements).busIdx == 1
    end)()
  end

  @testset "measurement table: two shunts at one bus" begin
    (function ()
      # the power flow stamps both shunts: two shunts of 6 and 3 MVAr solve
      # like one of 9 MVAr
      net = _shared_name_net(shunt_q = [6.0, 3.0])
      Vpf = Sparlectra.buildVoltageVector(net)
      @test maximum(abs.(Vpf .- Sparlectra.buildVoltageVector(_shared_name_net(shunt_q = [9.0])))) < 1e-10
      # the table sums both into one ShuntQMeas, and the estimator predicts
      # both: noise 0 reproduces the state
      rows = generateMeasurementTableFromPF(net; noise = false, include_injections = true)
      set, se = _estimate_table(net, rows)
      @test isempty(set.problems)
      @test se.converged
      @test se.objectiveJ < 1e-8
      @test maximum(abs.(se.voltages .- Vpf)) < 1e-6
      q9 = imag(abs2(Vpf[3]) * conj(9.0im / net.baseMVA) * net.baseMVA)
      @test isapprox(only(m for m in set.measurements if m.typ == Sparlectra.ShuntQMeas).value, q9; atol = 1e-9)
      # the measurement generator writes one ShuntQMeas per bus with the same sum
      gen = filter(m -> m.typ == Sparlectra.ShuntQMeas, generateMeasurementsFromPF(net; includeShuntQ = true, noise = false))
      @test length(gen) == 1 && isapprox(gen[1].value, q9; atol = 1e-9)
    end)()
  end

  @testset "measurement table: U in kV gives back the pu value bit for bit" begin
    (function ()
      # a Float64 kV value cannot give back every pu value; the kV text can
      net = load_fixture_net("sp_case14")
      busname = Dict(b => n for (n, b) in net.busDict)
      rng = Sparlectra.Random.Xoshiro(7)
      Row = NamedTuple{(:timestamp, :measurement_mrid, :terminal_mrid, :node_mrid, :type, :value, :sigma, :source, :valid),Tuple{String,String,String,String,String,String,String,String,Bool}}
      pus = Tuple{Int,Float64,Float64}[]
      rows = Row[]
      for k = 1:400
        b = mod1(k, length(net.nodeVec))
        vn = net.nodeVec[b].comp.cVN
        v = 0.9 + 0.2 * rand(rng)
        sg = 0.001 + 0.01 * rand(rng)
        push!(pus, (b, v, sg))
        # a fresh timestamp per row keeps every bus measured once per set
        push!(rows, Row((string("2026-01-01T", lpad(k ÷ 60, 2, '0'), ":", lpad(k % 60, 2, '0'), "Z"), "", "", busname[b], "U", Sparlectra._measurement_table_kv_text(v, vn), Sparlectra._measurement_table_kv_text(sg, vn), "test", true)))
      end
      # some values need more digits than a Float64 prints
      @test any(r -> Sparlectra._measurement_table_digits(r.value) > 17, rows)
      file = test_scratch_path(".table.csv")
      writeMeasurementTable(file, rows)
      read_rows = readMeasurementTable(file)
      # the long texts survive a read and a write byte for byte
      file2 = test_scratch_path(".table.csv")
      writeMeasurementTable(file2, read_rows)
      @test read(file) == read(file2)
      imp = importMeasurementTable(read_rows, nameMeasurementKeys(net))
      @test length(imp.sets) == length(pus)
      @test all(only(s.measurements).value == v && only(s.measurements).sigma == sg && only(s.measurements).busIdx == b for (s, (b, v, sg)) in zip(imp.sets, pus))
      # readMeasurementTable! applies one set, the first or the one named
      w = deepcopy(net)
      s5 = readMeasurementTable!(w; file = file, timestamp = "2026-01-01T00:05:00Z", zero_injection = false)
      @test s5.timestamp == "2026-01-01T00:05Z" && only(w.measurements).value == pus[5][2]
      @test readMeasurementTable!(w; file = file, zero_injection = false).timestamp == "2026-01-01T00:01Z"
      @test_throws ArgumentError readMeasurementTable!(w; file = file, timestamp = "2027-01-01T00:00Z")
      # a short cell is divided as the Float64 it parses to, as before
      @test Sparlectra._measurement_table_pu("112.5", 112.5, 110.0) == 112.5 / 110.0
      @test_throws ArgumentError writeMeasurementTable(test_scratch_path(".table.csv"), [Row(("", "", "", "B", "U", "abc", "", "test", true))])
    end)()
  end

  @testset "measurement table: last valid value for a missing one" begin
    (function ()
      # state_estimation.last_value on sp_case14: three timestamps, a branch
      # P missing at the second (filled from the first, 30 min) and at the
      # third (75 min after the reading, over the 60 min limit: the gap
      # stays), a U without a sigma cell invalid at the second, a branch P
      # with only a pseudo row at the second (the last value comes before
      # the schedule), a branch Q missing at the third only (filled from the
      # second, 45 min). The readings of the first timestamp are shifted so
      # a filled value shows where it came from.
      net = load_fixture_net("sp_case14")
      _, erg = runpf!(net, 40, 1e-10, 0)
      @test erg == 0
      index = nameMeasurementKeys(net)
      base = generateMeasurementTableFromPF(net; noise = false)
      t1, t2, t3 = "2026-01-01T12:00Z", "2026-01-01T12:30Z", "2026-01-01T13:15Z"
      branch_p = findall(r -> r.type == "P" && !isempty(r.terminal_mrid), base)
      ia, ip = branch_p[1], branch_p[2]
      iu = findfirst(r -> r.type == "U", base)
      ic = findlast(r -> r.type == "Q" && !isempty(r.terminal_mrid), base)
      row(i, ts; kw...) = merge(base[i], (timestamp = ts, sigma = i == iu ? nothing : base[i].sigma), (; kw...))
      # plus a zero-injection row at the node of the U row at the first
      # timestamp only: a property of the bus, never the original of a last
      # value (1.1.0 filled it at the second timestamp as a plain P row)
      zi_row = merge(base[iu], (timestamp = t1, type = "P", value = 0.0, sigma = 0.001, source = "zero_injection"))
      rows_t1 = vcat([row(i, t1; value = i in (ia, iu, ip) ? base[i].value + 0.5 : base[i].value) for i in eachindex(base)], [zi_row])
      rows_t2 = vcat([row(i, t2; valid = i != iu) for i in eachindex(base) if !(i in (ia, ip))], [row(ip, t2; value = 99.0, source = "pseudo;ssh")])
      rows_t3 = [row(i, t3) for i in eachindex(base) if !(i in (ia, ic))]
      file = test_scratch_path(".table.csv")
      writeMeasurementTable(file, vcat(rows_t1, rows_t2, rows_t3))
      rows = readMeasurementTable(file)
      on = Sparlectra.LastValueConfig(enabled = true)
      imp = importMeasurementTable(rows, index; last_value = on)
      s1, s2, s3 = imp.sets
      line_t1(i) = only(r.line for r in rows if r.timestamp == t1 && _table_row_id(r) == _table_row_id(base[i]))
      meas(set, i) = filter(m -> m.id == _table_row_id(base[i]), set.measurements)
      # second timestamp: three values filled from the first, sigma tripled
      @test s2.counts[:last_value] == 3
      @test [(e.timestamp, e.filled, e.oldest) for e in imp.last_value] == [(t2, 3, t1), (t3, 1, t2)]
      for i in (ia, ip)
        m = only(meas(s2, i))
        @test m.value == base[i].value + 0.5
        @test m.sigma == 3.0 * base[i].sigma
        @test m.origin === :last_value && m.active
        @test s2.sources[m.id] == [line_t1(i)]
      end
      mu1 = only(meas(s1, iu))
      mu2 = only(meas(s2, iu))
      @test mu2.typ == Sparlectra.VmMeas && mu2.value == mu1.value && mu2.active
      @test mu2.sigma ≈ 3.0 * mu1.sigma rtol = 1e-12
      @test mu2.origin === :last_value && mu1.origin === :measured
      @test count(m -> m.origin === :last_value, s2.measurements) == 3
      zi_bus = index.nodes[base[iu].node_mrid]
      @test any(m -> m.zero_injection && m.busIdx == zi_bus, s1.measurements)
      @test !any(m -> m.typ == Sparlectra.PinjMeas && m.busIdx == zi_bus, s2.measurements)
      # the rows a filled value takes the place of are counted: the invalid
      # U and the pseudo P of the second timestamp
      line_t2(i) = only(r.line for r in rows if r.timestamp == t2 && _table_row_id(r) == _table_row_id(base[i]))
      @test s2.counts[:last_value_replaced] == 2
      @test sort!([(p.line, p.problem) for p in s2.problems]) == sort!([(line_t2(iu), :last_value_replaced), (line_t2(ip), :last_value_replaced)])
      # third timestamp: the first P is 75 min old, its gap stays; the Q
      # comes from the second timestamp
      @test isempty(meas(s3, ia))
      mq = only(meas(s3, ic))
      @test mq.origin === :last_value && mq.sigma == 3.0 * base[ic].sigma
      @test s3.counts[:last_value] == 1
      @test !haskey(s1.counts, :last_value)
      @test occursin("oldest last value from $(t1)", measurementImportReport(imp))
      # the filled rows carry the source, and a table written from them
      # reads back to the same values with origin :last_value
      @test all(r -> r.source == "last_value;$(t1)", imp.last_value[1].rows)
      back_file = test_scratch_path(".table.csv")
      writeMeasurementTable(back_file, imp.last_value[1].rows)
      back = only(importMeasurementTable(readMeasurementTable(back_file), index).sets)
      @test all(m -> m.origin === :last_value, back.measurements)
      @test sort!([(m.id, m.value, m.sigma) for m in back.measurements]) == sort!([(m.id, m.value, m.sigma) for m in s2.measurements if m.origin === :last_value])
      # off (the default): every set is the set of its timestamp alone, bit
      # for bit, and a single timestamp gets nothing with the switch on
      off = importMeasurementTable(rows, index)
      setkey(s) = (s.timestamp, s.measurements, s.sources, s.counts, s.problems, s.sigma_origin)
      for (k, ts) in enumerate((t1, t2, t3))
        alone = only(importMeasurementTable([r for r in rows if r.timestamp == ts], index).sets)
        @test setkey(off.sets[k]) == setkey(alone)
      end
      @test isempty(off.last_value) && isempty(off.last_value_note)
      single = [r for r in rows if r.timestamp == t2]
      @test setkey(only(importMeasurementTable(single, index; last_value = on).sets)) == setkey(off.sets[2])
      # a set without a timestamp: nothing is filled, one warning
      untimed = [r.timestamp == t2 ? MeasurementRow(r.line, "", r.measurement_mrid, r.terminal_mrid, r.node_mrid, r.type, r.value, r.sigma, r.source, r.valid, r.problem, r.detail, r.value_text, r.sigma_text) : r for r in rows if r.timestamp != t3]
      skipped = @test_logs (:warn, r"last values not filled: set \(no timestamp\)") importMeasurementTable(untimed, index; last_value = on)
      @test isempty(skipped.last_value) && occursin("no timestamp that reads as a time", skipped.last_value_note)
      @test setkey.(skipped.sets) == setkey.(importMeasurementTable(untimed, index).sets)
      # no protection: a gross reading at the first timestamp, filled at
      # the second with three times its sigma, is eliminated as bad data
      ig = branch_p[3]
      gross = vcat([row(i, t1; value = i == ig ? base[i].value + 60.0 * base[i].sigma : base[i].value) for i in eachindex(base)],
                   [row(i, t2) for i in eachindex(base) if i != ig])
      gross_file = test_scratch_path(".table.csv")
      writeMeasurementTable(gross_file, gross)
      gs = importMeasurementTable(readMeasurementTable(gross_file), index; last_value = on).sets[2]
      @test only(meas(gs, ig)).origin === :last_value
      work = deepcopy(net)
      applyMeasurementSet!(work, gs)
      d = with_state_estimation_config(update_net = false, max_eliminations = 3) do
        runse_diagnostics(work, Measurement[m for m in work.measurements])
      end
      @test [e.id for e in d.eliminations] == [_table_row_id(base[ig])]
    end)()
  end

end
