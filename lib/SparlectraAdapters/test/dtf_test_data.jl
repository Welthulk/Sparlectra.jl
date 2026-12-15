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

# file: lib/SparlectraAdapters/test/dtf_test_data.jl
# purpose: the local DTF reference decks (FOR001.DAT to FOR001E.DAT,
#          FOR002.DAT) some DTF importer tests read. They are in no
#          repository; SPARLECTRA_DTF_DIR names their folder (default:
#          data/DTF of this package), test/fixtures/dtf/ is an accepted
#          drop-in place as well. A local or nightly run requires them:
#          without them the test group fails with the reason. A CI run
#          (ENV["CI"] == "true") without SPARLECTRA_DTF_DIR records the tests
#          that need them as skipped, one @test_skip per test, and prints a
#          SKIPPED line with the reason, so the test summary counts them in
#          its Broken column instead of dropping them.
using Test

const DTF_DIR_VARIABLE = "SPARLECTRA_DTF_DIR"

dtf_data_dir() = get(ENV, DTF_DIR_VARIABLE, joinpath(dirname(@__DIR__), "data", "DTF"))

# the path of one deck: test/fixtures/dtf/ first, then the data folder;
# the data folder path when neither holds it (for the message)
function dtf_data_file(name::AbstractString)
  candidates = (joinpath(@__DIR__, "fixtures", "dtf", name), joinpath(dtf_data_dir(), name))
  i = findfirst(isfile, candidates)
  return candidates[i === nothing ? 2 : i]
end

# CI is the only place where the decks may be absent; a variable that is set
# names a folder that must hold them, in CI as well
dtf_skipped_in_ci() = get(ENV, "CI", "") == "true" && !haskey(ENV, DTF_DIR_VARIABLE)

# every test a finished testset recorded, its child testsets included
function _dtf_recorded(ts)
  tc = Test.get_test_counts(ts)
  return (
    total = tc.passes + tc.fails + tc.errors + tc.broken + tc.cumulative_passes + tc.cumulative_fails + tc.cumulative_errors + tc.cumulative_broken,
    nonpass = tc.fails + tc.errors + tc.cumulative_fails + tc.cumulative_errors,
  )
end

"""
    with_dtf_data(f, label, names, ntests)

Runs `f(paths)` with the paths of the DTF decks `names` in the testset
"`label` with DTF data". `ntests` is the number of tests `f` records: a CI run
without the decks records that many skipped tests, and a run with the decks
checks that number, so the skip count cannot drift from the test code.
"""
function with_dtf_data(f::Function, label::AbstractString, names::Vector{String}, ntests::Int)
  if dtf_skipped_in_ci()
    # the quiet runner shows SKIPPED and RAN lines under the group
    println("      ", label, ": SKIPPED, ", ntests, " tests, CI run without ", DTF_DIR_VARIABLE, " (the DTF reference decks are in no repository)")
    @testset "$(label) with DTF data (skipped: CI without $(DTF_DIR_VARIABLE))" begin
      for _ in 1:ntests
        @test_skip "needs the DTF reference decks $(join(names, ", "))"
      end
    end
    return nothing
  end
  paths = [dtf_data_file(n) for n in names]
  absent = [basename(p) for p in paths if !isfile(p)]
  if !isempty(absent)
    # recorded as an error of the group: the reason is the message
    @testset "$(label) with DTF data" begin
      error("DTF reference decks missing: $(join(absent, ", ")) not found in $(dtf_data_dir()). Set $(DTF_DIR_VARIABLE) to the folder with $(join(names, ", ")); only a CI run (CI=true) without $(DTF_DIR_VARIABLE) skips these $(ntests) tests.")
    end
    return nothing
  end
  println("      ", label, ": RAN on ", dirname(first(paths)))
  ts = @testset "$(label) with DTF data" begin
    f(paths)
  end
  rec = _dtf_recorded(ts)
  # a failing run records a different number by itself; the count is
  # checked on a green run only
  if rec.nonpass == 0 && rec.total != ntests
    error("$(label): the DTF tests recorded $(rec.total) tests, the CI skip count is $(ntests); update the count in the call of with_dtf_data")
  end
  return nothing
end
