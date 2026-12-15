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

# file: lib/SparlectraAdapters/src/config/auto_profile_level.jl
# purpose: the auto-profile level of the MATPOWER import: the dotted keys the
#          auto profile may set and apply_auto_profile_level, which lets an
#          explicitly set key win (moved from src/config/config_overrides.jl)

# The auto-profile recommendations form their own
# precedence level, the WEAKEST user-facing one. The mapping names the
# dotted key of every field the MATPOWER auto profile may apply; the level
# helper enforces that an explicitly set key (YAML, case file, sidecar, or
# override; the typed config carries them in user_set_keys) always wins.
const _AUTO_PROFILE_FIELD_KEYS = Dict{Symbol,String}(
  :shift_sign => "matpower_import.shift_sign",
  :shift_unit => "matpower_import.shift_unit",
  :ratio => "matpower_import.ratio",
  :bus_shunt_model => "model.bus_shunt_model",
  :compare_voltage_reference => "matpower_import.compare_voltage_reference",
)

# the five level keys with their template defaults, read once from a
# defaults-only config: a refresh-written YAML carries EVERY key, so
# "explicitly set" cannot mean mere presence; the level yields when the
# user's value actually DIFFERS from the template default (a key set to
# its default is not a choice the auto profile must respect), and always
# when the key arrives through a case level or an explicit override
# (resolve_config handles those levels)
function _auto_profile_current_value(cfg::SparlectraConfig, field::Symbol)
  field in fieldnames(MatpowerImportConfig) && return getfield(cfg.matpower, field)
  return getfield(cfg.model, field)
end
const _AUTO_PROFILE_TEMPLATE_DEFAULTS = Dict{Symbol,Any}()
function _auto_profile_template_default(field::Symbol)
  isempty(_AUTO_PROFILE_TEMPLATE_DEFAULTS) && for f in keys(_AUTO_PROFILE_FIELD_KEYS)
    _AUTO_PROFILE_TEMPLATE_DEFAULTS[f] = _auto_profile_current_value(SparlectraConfig(Dict{String,Any}()), f)
  end
  return _AUTO_PROFILE_TEMPLATE_DEFAULTS[field]
end

"""
    apply_auto_profile_level(cfg, applied_pairs) -> (config, applied, skipped)

Applies auto-profile recommendations as their own precedence level:
each pair lands only when the user did not set its key explicitly;
explicitly set keys are returned in `skipped` so the caller can report
the yield. The copy helpers resolve at call time (they live with the
MATPOWER engine), so this stays the single application site without a
definition-time dependency on the adapters block.
"""
function apply_auto_profile_level(cfg::SparlectraConfig, applied_pairs)
  applied = Pair{Symbol,Any}[]
  skipped = Pair{Symbol,Any}[]
  for pair in applied_pairs
    field = first(pair)
    key = get(_AUTO_PROFILE_FIELD_KEYS, field, nothing)
    key === nothing && throw(ArgumentError("auto profile applied unknown field $(field); add it to _AUTO_PROFILE_FIELD_KEYS."))
    explicit = key in cfg.user_set_keys && _auto_profile_current_value(cfg, field) != _auto_profile_template_default(field)
    explicit ? push!(skipped, pair) : push!(applied, pair)
  end
  isempty(applied) && return (config = cfg, applied = applied, skipped = skipped)
  mat_updates = Pair{Symbol,Any}[pair for pair in applied if first(pair) in fieldnames(MatpowerImportConfig)]
  model_updates = Pair{Symbol,Any}[pair for pair in applied if first(pair) in fieldnames(ModelConfig)]
  mat2 = isempty(mat_updates) ? cfg.matpower : _copy_matpower_with(cfg.matpower; mat_updates...)
  model2 = isempty(model_updates) ? cfg.model : _copy_model_with(cfg.model; model_updates...)
  return (config = _copy_config_with(cfg; matpower = mat2, model = model2), applied = applied, skipped = skipped)
end
