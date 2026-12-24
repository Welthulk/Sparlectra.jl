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

# file: lib/SparlectraAdapters/src/ucte/converter.jl
# purpose: the UCTE adapter: detection of a UCTE-DEF file, the direct
#          network build and convert_case into the typed SCFCase, with
#          the format version and the importer notices in its meta block

struct UCTEAdapter <: FormatAdapter end

"""
    UCTEAdapterOptions

The adapter-scope options of the UCTE conversion: the bus shunt model and
the system frequency `f_nom` in Hz the conversion writes into the case
(`model.nominal_frequency_hz`; UCTE states none, the grid it describes runs
at 50 Hz).
"""
Base.@kwdef struct UCTEAdapterOptions
  bus_shunt_model::Symbol = :admittance
  f_nom::Float64 = model_config().nominal_frequency_hz
end

can_import_case(::Type{UCTEAdapter}, path::AbstractString)::Bool = UCTEImporter.is_ucte_file(path)

case_import_options_type(::UCTEAdapter) = UCTEAdapterOptions

"""
    ucte_adapter_options(cfg::SparlectraConfig) -> UCTEAdapterOptions

The adapter options an effective run configuration implies (bus shunt
model and nominal frequency of the `model` section).
"""
ucte_adapter_options(cfg::SparlectraConfig) = UCTEAdapterOptions(bus_shunt_model = cfg.model.bus_shunt_model, f_nom = cfg.model.nominal_frequency_hz)

"""
    import_net(::UCTEAdapter, case::UCTEImporter.UCTECase, opts::UCTEAdapterOptions; messages = String[]) -> Net

The UCTE importer of the adapter contract: builds the network directly
through `UCTEImporter.build_net`; the notices of the build are appended to
`messages`.
"""
function import_net(::UCTEAdapter, case::UCTEImporter.UCTECase, opts::UCTEAdapterOptions; messages::Vector{String} = String[])::Net
  net = UCTEImporter.build_net(case; bus_shunt_model = opts.bus_shunt_model, messages = messages)
  net.nominal_frequency_hz = opts.f_nom
  return net
end

"""
    convert_case(::UCTEAdapter, case::UCTEImporter.UCTECase, opts::UCTEAdapterOptions) -> SCFCase

The typed case of a parsed UCTE file: the network of `import_net`, captured
with its start state, the format version and the importer notices in
`sparlectra.meta` (`ucte_format_version`, `ucte_notices`).
"""
function convert_case(a::UCTEAdapter, case::UCTEImporter.UCTECase, opts::UCTEAdapterOptions)::SCFCase
  messages = String[]
  net = import_net(a, case, opts; messages = messages)
  scf = net_to_scfcase(net; f_nom = opts.f_nom, source_format = "ucte", include_start_state = true)
  scf.sparlectra.meta["ucte_format_version"] = case.format_version
  isempty(messages) || (scf.sparlectra.meta["ucte_notices"] = messages)
  return scf
end

"""
    createNetFromUCTEFile(path; bus_shunt_model = :admittance, messages = String[]) -> Net

Read a UCTE-DEF file and build a Sparlectra `Net` from it (see
`UCTEImporter.read_ucte` and `UCTEImporter.build_net`). The notices of the
build are appended to `messages`.
"""
function createNetFromUCTEFile(path::AbstractString; bus_shunt_model = :admittance, messages::Vector{String} = String[])::Net
  return UCTEImporter.build_net(UCTEImporter.read_ucte(path); bus_shunt_model = bus_shunt_model, messages = messages)
end
