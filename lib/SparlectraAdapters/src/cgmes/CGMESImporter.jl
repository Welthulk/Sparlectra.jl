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

# file: lib/SparlectraAdapters/src/cgmes/CGMESImporter.jl
# purpose: lean CGMES (ENTSO-E CIM) import for Sparlectra, module root.
# Stage 0: container, generic RDF/XML reader, merged store, summarizeCGMES.
# User documentation: docs/src/cgmes_import.md.

"""
    CGMESImporter

Lean CGMES 2.4.15 / 3.0 import layer. Stage 0 provides reading and
diagnostics (`loadCGMES`, `summarizeCGMES`); Net mapping follows in later
stages.
"""
module CGMESImporter

import EzXML
import ZipArchives
import Random
import Dates
using Dates: DateTime
using Printf: @printf
import Downloads
import ..Sparlectra
# the CGMES import section of the configuration (the parent module SparlectraAdapters)
import ..CGMESImportConfig, ..CGMES_AREA_SOURCE_VALUES, .._adapter_scratch_dir
# the voltage codes of UCTE node codes, for the detection of a delivery converted from UCTE
using ..UCTEImporter: UCTE_VOLTAGE_CODES
# the structural identity keys of net.cgmes_ids live in the core (src/element_keys.jl)
using ..Sparlectra: _DOCUMENT_CACHE, _cached_document, _cgmesOrderedPair, _cgmesTrafoPairKey, cgmesCanonicalMrid, cgmesKeyACLineSegment, cgmesKeyBaseVoltage, cgmesKeyBusEquipment,
  cgmesKeyEquivalentBranch, cgmesKeyEquivalentBranchTransformer, cgmesKeyLineContainer, cgmesKeyModel, cgmesKeyPowerTransformer,
  cgmesKeyPowerTransformer3W, cgmesKeyTerminal, cgmesKeyTopologicalNode, cgmesKeyTransformerEnd, cgmesKeyVoltageLevel,
  cgmesNextBusEquipmentIndex!, cgmesNextParallelIndex!

export CGMESFile, CIMObject, CGMESFileInfo, CGMESStore, CGMESSummary
export collectCGMESFiles, loadCGMES, summarizeCGMES, cgmesEquipmentModelIds, cgmesModelKey
export objectsOf, countOf, num, str, boolval, enumval, ref, refsAll, unresolvedReferences
export analyzeCGMES, importFailureAnalysis
export CGMESTopology, buildTopology
export fetchCGMESTestSet, ensureCGMESTestConfigurations, CGMES_TESTSET_ALIASES
export fetchReliCapGridSet, RELICAPGRID_ALIASES, RELICAPGRID_COMBINED, allCGMESTestSetAliases
export condenseImportMessages
export CGMESImportResult, CGMESShortCircuitData, importCGMES, createNetFromCGMES, compareWithSV, cgmesMeasurementKeys, generateMeasurementTableFromSV, shortCircuitCoverage, printShortCircuitCoverage, dynamicsReportLines
export writeCGMESFiles, CGMESLineShortCircuit, cgmesLineShortCircuitData, writeCGMESStateProfiles, writeCGMESDiagramLayout
export CGMESSeriesInput, CGMESSeriesClassDiff, CGMESSeriesPair, CGMESSeriesReport, checkCGMESSeries, printCGMESSeriesReport, writeCGMESSeriesReport
export CGMESSeriesError, CGMESSnapshotDelta, CGMESSeriesUnion, buildCGMESSeriesUnion, compareSnapshotReproduction

include("cgmes_schema.jl")
include("cgmes_container.jl")
include("cgmes_reader.jl")
include("cgmes_store.jl")
include("cgmes_import_analysis.jl")
include("cgmes_voltage_inference.jl")
include("cgmes_topology.jl")
# the structural keys (cgmesKey*) are core names (src/element_keys.jl), imported above
include("cgmes_mapping.jl")
include("cgmes_layout.jl")
include("cgmes_areas.jl")
include("cgmes_dynamics.jl")
include("cgmes_report.jl")
include("cgmes_measurements.jl")
include("cgmes_series.jl")
include("cgmes_union.jl")
include("cgmes_export.jl")
include("cgmes_state_export.jl")
include("cgmes_testsets.jl")

end # module CGMESImporter
