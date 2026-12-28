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

# file: lib/SparlectraAdapters/src/precompile.jl
# purpose: PrecompileTools workload of the adapters: the MATPOWER import of
#          the warmup case with the power flow, the IIDM import of the two
#          shipped networks (one with bus-breaker, one with node-breaker
#          topology)

using PrecompileTools: @setup_workload, @compile_workload

# The MATPOWER import of the warmup case with the power flow, the path every
# session with a MATPOWER file takes first (it was part of the core workload
# up to 1.5). `__init__` does not run while this package precompiles, so the
# workload registers the importers itself.
@setup_workload begin
  _pc_mpower = joinpath(MPOWER_DIR, "warmup_casePST.m")
  # the shipped IEEE case and, for the node-breaker topology, a test file
  _pc_iidm = filter(isfile, [joinpath(dirname(@__DIR__), "data", "powsybl", "sp_ieee14.xiidm"), joinpath(dirname(@__DIR__), "test", "fixtures", "powsybl", "four_substations.powsybl", "four_substations.xiidm")])
  @compile_workload begin
    for file in _pc_iidm
      build_net_from_powsybl(read_iidm_tables(file), PowsyblAdapterOptions())
    end
    if isfile(_pc_mpower)
      _register_adapters!()
      Logging.with_logger(Logging.NullLogger()) do
        redirect_stdout(devnull) do
          _pc_cfg = Sparlectra.load_sparlectra_config(Sparlectra.DEFAULT_SPARLECTRA_CONFIG_PATH; reload = true)
          _pc_imported = Sparlectra.import_case(_pc_mpower, _pc_cfg)
          runpf!(_pc_imported.net; config = _pc_imported.config)
          calcNetLosses!(_pc_imported.net)
        end
      end
    end
  end
end
