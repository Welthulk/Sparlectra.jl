```@meta
CurrentModule = SparlectraApp
```

# API and Services Reference

The service layer, the Web UI and the build tools are the package
[SparlectraApp](https://github.com/Welthulk/SparlectraApp.jl), a repository of
its own; the file names below are relative to that repository.

## Public API

```@autodocs
Modules = [SparlectraApp]
Pages = [
  "src/api/api_types.jl",
  "src/config/webui_config.jl",
  "src/api/artifact_registry.jl",
  "src/api/artifacts.jl",
  "src/api/cgmes_import_report.jl",
  "src/api/cgmes_state_profiles.jl",
  "src/api/powerflow_service.jl",
  "src/api/run_api.jl",
  "src/api/run_bus_powers_export.jl",
  "src/api/run_contingency_service.jl",
  "src/api/run_csv_exports.jl",
  "src/api/run_diagnostic_artifacts.jl",
  "src/api/run_failures.jl",
  "src/api/run_finalization.jl",
  "src/api/run_import_analysis_service.jl",
  "src/api/run_index.jl",
  "src/api/run_lifecycle_metadata.jl",
  "src/api/run_matpower_artifacts.jl",
  "src/api/run_metadata.jl",
  "src/api/run_qsts_service.jl",
  "src/api/run_self_check.jl",
  "src/api/run_short_circuit_service.jl",
  "src/api/run_state_estimation_service.jl",
  "src/api/run_warmup.jl",
  "src/api/switch_memory.jl",
  "src/api/se_measurement_generator.jl",
  "src/api/serialization.jl",
  "src/api/service_json.jl",
  "src/api/webui_jobs.jl",
]
Public = true
Private = false
```

## Application entry points

The Web UI server and the build tools live outside the reference page set
(`src/webui/`, `src/sysimage_builder.jl` of SparlectraApp); their exported entry points render here.

```@docs
SparlectraApp.start_sparlectra_webui
SparlectraApp.webui_connection_info
SparlectraApp.default_webui_output_root
SparlectraApp.default_webui_config_path
SparlectraApp.default_webui_case_cache_dir
SparlectraApp.default_webui_operation_log_path
SparlectraApp.buildSysimage
```

## Internals

```@autodocs
Modules = [SparlectraApp]
Pages = [
  "src/api/api_types.jl",
  "src/config/webui_config.jl",
  "src/api/artifact_registry.jl",
  "src/api/artifacts.jl",
  "src/api/cgmes_import_report.jl",
  "src/api/cgmes_state_profiles.jl",
  "src/api/powerflow_service.jl",
  "src/api/run_api.jl",
  "src/api/run_bus_powers_export.jl",
  "src/api/run_contingency_service.jl",
  "src/api/run_csv_exports.jl",
  "src/api/run_diagnostic_artifacts.jl",
  "src/api/run_failures.jl",
  "src/api/run_finalization.jl",
  "src/api/run_import_analysis_service.jl",
  "src/api/run_index.jl",
  "src/api/run_lifecycle_metadata.jl",
  "src/api/run_matpower_artifacts.jl",
  "src/api/run_metadata.jl",
  "src/api/run_qsts_service.jl",
  "src/api/run_self_check.jl",
  "src/api/run_short_circuit_service.jl",
  "src/api/run_state_estimation_service.jl",
  "src/api/run_warmup.jl",
  "src/api/switch_memory.jl",
  "src/api/se_measurement_generator.jl",
  "src/api/serialization.jl",
  "src/api/service_json.jl",
  "src/api/webui_jobs.jl",
]
Public = false
Private = true
```
