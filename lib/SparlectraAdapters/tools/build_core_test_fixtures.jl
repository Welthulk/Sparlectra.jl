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

# file: lib/SparlectraAdapters/tools/build_core_test_fixtures.jl
# purpose: convert the MATPOWER cases the core test suite reads into SCF
#          files once, so the core tests run without the MATPOWER reader.
#          `--check` rebuilds nothing and compares every fixture with the
#          MATPOWER import it replaces (Y-bus and the solved power flow).
#
# usage:   julia --project=<env with SparlectraAdapters> lib/SparlectraAdapters/tools/build_core_test_fixtures.jl [--check]

using Sparlectra
# the MATPOWER reader lives in SparlectraAdapters from 2.0.0 on; before the
# split it was part of Sparlectra itself
const _ADAPTERS = Base.find_package("SparlectraAdapters") === nothing ? Sparlectra : (@eval begin
  using SparlectraAdapters
  SparlectraAdapters
end)
using LinearAlgebra

const REPO = normpath(joinpath(@__DIR__, "..", "..", ".."))
const MPOWER = joinpath(REPO, "lib", "SparlectraAdapters", "data", "mpower")
const MPOWER_OLD = joinpath(REPO, "data", "mpower")
_mpower(name) = isfile(joinpath(MPOWER, name)) ? joinpath(MPOWER, name) : joinpath(MPOWER_OLD, name)

# source .m, target SCF; every fixture is written in per-unit form
# (units = :pu reads a per-unit source back bit for bit) with the start
# state of the MATPOWER file, so flatstart = false keeps working
const FIXTURES = [
  (src = () -> _mpower("sp_case9.m"), dst = joinpath(REPO, "data", "scf", "sp_case9.scf.json")),
  (src = () -> _mpower("sp_case118.m"), dst = joinpath(REPO, "data", "scf", "sp_case118.scf.json")),
  (src = () -> _mpower("warmup_casePST.m"), dst = joinpath(REPO, "test", "fixtures", "scf", "warmup_casePST.scf.json")),
  (src = () -> joinpath(REPO, "test", "fixtures", "openloadflow", "case14.m"), dst = joinpath(REPO, "test", "fixtures", "openloadflow", "olf_case14.scf.json")),
  (src = () -> joinpath(REPO, "test", "fixtures", "openloadflow", "case118.m"), dst = joinpath(REPO, "test", "fixtures", "openloadflow", "olf_case118.scf.json")),
]

# the import the core tests used before: the configuration defaults of the
# packaged template, the same options createNetFromMatPowerFile applies
_import_matpower(path::AbstractString) = Sparlectra.import_case(path, Sparlectra.SparlectraConfig(Dict{String,Any}())).net

function _build(fx)
  net = _import_matpower(fx.src())
  name = splitext(basename(fx.src()))[1]
  # a line diagram layout of the existing fixture (drawing data, not in
  # the MATPOWER file) is carried over: same buses and elements in the same
  # order
  isfile(fx.dst) && (net.layout = Sparlectra.importSCF(fx.dst).layout)
  exportSCF(net; file = fx.dst, case_name = name, source_format = "matpower", source_reference = basename(fx.src()), include_start_state = true, units = :pu)
  println("wrote ", relpath(fx.dst, REPO))
end

function _solve(net)
  n = deepcopy(net)
  runpf!(n, 60, 1e-10, 0)
  return [nd._vm_pu for nd in n.nodeVec], [nd._va_deg for nd in n.nodeVec]
end

# the fixture replaces the MATPOWER import when both give the same Y-bus
# and the same solved state; returns the largest deviations
function _check(fx)
  mp = _import_matpower(fx.src())
  sc = Sparlectra.importSCF(fx.dst)
  length(mp.nodeVec) == length(sc.nodeVec) || return (ybus = Inf, vm = Inf, va = Inf)
  dy = maximum(abs.(Matrix(createYBUS(net = mp)) .- Matrix(createYBUS(net = sc))); init = 0.0)
  vm1, va1 = _solve(mp)
  vm2, va2 = _solve(sc)
  return (ybus = dy, vm = maximum(abs.(vm1 .- vm2); init = 0.0), va = maximum(abs.(va1 .- va2); init = 0.0))
end

function main(args)
  if "--check" in args
    bad = 0
    for fx in FIXTURES
      d = _check(fx)
      ok = d.ybus <= 1e-12 && d.vm <= 1e-10 && d.va <= 1e-8
      ok || (bad += 1)
      println(ok ? "PASS " : "FAIL ", relpath(fx.dst, REPO), ": max |dY| = ", d.ybus, ", max |dvm| = ", d.vm, " pu, max |dva| = ", d.va, " deg")
    end
    return bad == 0 ? 0 : 1
  end
  foreach(_build, FIXTURES)
  return 0
end

exit(Base.invokelatest(main, ARGS))
