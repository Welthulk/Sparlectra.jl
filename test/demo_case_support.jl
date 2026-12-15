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

# file: test/demo_case_support.jl
# purpose: the shared helpers of the demo case tests (test_demo_cases.jl and
#          test_legacy_demo_cases.jl): folder and names of the shipped cases,
#          the cases read only through their measurement table, and the
#          machine-neutral reference configuration.
using Sparlectra

const _DEMO_CASE_DIR = normpath(joinpath(dirname(@__DIR__), "data", "scf"))
const _DEMO_CASE_NAMES = ("sp_case5", "sp_case6tap", "sp_case14", "sp_case60", "sp_case188")
# the hand-written tap control case carries no measurement rows in its file;
# its measurement table next to it is read instead
const _DEMO_CASES_TABLE_ONLY = ("sp_case6tap",)
# scf_with_foreign_stamp and the round-trip diffs for both test files
isdefined(@__MODULE__, :scf_roundtrip_field_diffs) || include("test_scf_support.jl")
# the cases are machine-neutral: they run against the PACKAGE defaults and
# never resolve through this machine's configuration.yaml
_DEMO_REF_CONFIG() = Sparlectra.SparlectraConfig(Dict())
