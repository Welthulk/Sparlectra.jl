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

# file: src/webui/views.jl
# purpose: HTML rendering for all Web UI pages: run form, results, artifacts,
#          history, docs and help, plus escaping and form-control helpers
function _webui_escape(value)::String
  text = string(something(value, ""))
  return replace(text, '&' => "&amp;", '<' => "&lt;", '>' => "&gt;", '"' => "&quot;", '\'' => "&#39;")
end

function _webui_urlencode(value)::String
  io = IOBuffer()
  for byte in codeunits(String(value))
    char = Char(byte)
    if isascii(char) && (isletter(char) || isdigit(char) || char in ('-', '_', '.', '~'))
      write(io, byte)
    else
      print(io, '%', uppercase(string(byte, base = 16, pad = 2)))
    end
  end
  return String(take!(io))
end

function _webui_option(value, label, selected)
  marker = _webui_form_string(value) == _webui_form_string(selected) ? " selected" : ""
  return "<option value=\"$(_webui_escape(value))\"$(marker)>$(_webui_escape(label))</option>"
end

function _webui_case_import_message(imported::Vector{String}, rejected)::String
  # One line per file with a leading status marker, so a CGMES pre-analysis
  # ("ready to compute" vs "boundary set missing") is readable at a glance
  # instead of hidden inside one long comma-separated sentence.
  lines = String[]
  for entry in imported
    marker = occursin("✅", entry) || occursin("⚠️", entry) || occursin("❌", entry) || occursin("🔗", entry) ? "" : "✔ "
    push!(lines, marker * entry)
  end
  for item in rejected
    push!(lines, "❌ $(first(item)): $(last(item))")
  end
  isempty(lines) && push!(lines, "No files were selected for import.")
  header = isempty(imported) ? "" : "Imported $(length(imported)) file$(length(imported) == 1 ? "" : "s")"
  if !isempty(rejected)
    header = isempty(header) ? "Rejected $(length(rejected)) file$(length(rejected) == 1 ? "" : "s")" : header * ", rejected $(length(rejected))"
  end
  return isempty(header) ? join(lines, " · ") : header * ": " * join(lines, " · ")
end

"""
    _webui_qlimit_mode_selection(profile_values) -> String

Which entry the Q-limit enforcement-mode control shows. The pair of controls
(a checkbox for `power_flow.qlimits.enabled`, a select for the mode) reads as
one setting to a user, and a mode picked while the handling is off does
nothing: the select therefore shows "off" in that state, and picking "off"
turns the handling off (see the form override mapping).
"""
function _webui_qlimit_mode_selection(profile_values)
  enabled = _webui_form_bool(get(profile_values, "power_flow_qlimits_enabled", _webui_option_default("power_flow_qlimits_enabled")))
  enabled || return "off"
  return _webui_selected(profile_values, "power_flow_qlimits_enforcement_mode", _webui_option_default("power_flow_qlimits_enforcement_mode"))
end

"""
    _webui_experimental_enabled(profile_values) -> Bool

Whether the Experimental block of the settings page renders editable. The
block is greyed out by default and opens only on an explicit opt-in; it
renders open when the profile already holds a non-default value for one of
its fields (today `power_flow.newton_update`), so a saved experimental
setting is never hidden behind a closed block.
"""
function _webui_experimental_enabled(profile_values)::Bool
  default = _webui_option_default("power_flow_newton_update")
  selected = _webui_selected(profile_values, "power_flow_newton_update", default)
  return _webui_form_string(selected) != _webui_form_string(default)
end

# The Newton-update select of the Experimental block. It carries the
# `disabled` attribute whenever the block is closed, server-side, so the
# state is right without JS: a disabled control is dropped from the form
# entry list, and the configured default applies.
function _webui_experimental_select(profile_values)
  select = _webui_select("power_flow_newton_update", _webui_option_allowed_values("power_flow_newton_update"), _webui_selected(profile_values, "power_flow_newton_update", _webui_option_default("power_flow_newton_update")))
  attrs = _webui_experimental_enabled(profile_values) ? "<select data-experimental-field " : "<select data-experimental-field disabled "
  return replace(select, "<select " => attrs; count = 1)
end

# The power-mode LU select (0.30.2) directly under the power-mode checkbox.
# Disabled server-side while power mode is off, so the state is right
# without JS (the form script keeps it in step with the checkbox): a
# disabled control is dropped from the form entry list, and the configured
# value applies.
function _webui_power_mode_lu_select(profile_values)
  select = _webui_select("power_flow_power_mode_lu", _webui_option_allowed_values("power_flow_power_mode_lu"), _webui_selected(profile_values, "power_flow_power_mode_lu", _webui_option_default("power_flow_power_mode_lu")))
  power_mode_on = _webui_form_string(_webui_selected(profile_values, "power_flow_power_mode", _webui_option_default("power_flow_power_mode"))) == "true"
  attrs = power_mode_on ? "<select data-power-mode-field " : "<select data-power-mode-field disabled "
  return replace(select, "<select " => attrs; count = 1)
end

# --- Q-limit block (0.20.2) -----------------------------------------------
# Grey-out markers read by the form script: data-qlimit-field (every field of
# the block; off while the handling is off), data-qlimit-active-set-field
# (no effect in the classic modes, whose inner solves run without Q limits
# and read only the hysteresis), data-qlimit-classic-field (the reverse: read
# by the classic modes only, the pass limit), data-qlimit-guard-field (only what
# guard.enabled switches: the narrow- and zero-range rules and their log;
# the switch cap, freezing and the violation rule act without it). A greyed
# control is not posted, so the hidden false of a checkbox carries the same
# marker: otherwise a save would overwrite a stored true with false.
function _webui_qlimit_markers(; active_set::Bool = true, guard::Bool = false, classic::Bool = false)::String
  return string(" data-qlimit-field", active_set ? " data-qlimit-active-set-field" : "", classic ? " data-qlimit-classic-field" : "", guard ? " data-qlimit-guard-field" : "")
end

function _webui_qlimit_checkbox(profile_values, field::String, label::String, markers::String; extra::String = "")::String
  return "<label class=\"check\"><input name=\"$(field)\" type=\"hidden\" value=\"false\"$(markers)><input name=\"$(field)\" type=\"checkbox\" value=\"true\"$(markers)$(extra)$(_webui_checked(profile_values, field, _webui_option_default(field)))>$(_webui_field_label(field, label))</label>"
end

function _webui_qlimit_int(profile_values, field::String, label::String, markers::String; min::Int = 0)::String
  return "<label>$(_webui_field_label(field, label))<input name=\"$(field)\" type=\"number\" min=\"$(min)\" step=\"1\"$(markers) value=\"$(_webui_input_value(profile_values, field, _webui_option_default(field)))\"></label>"
end

# a per-unit float the way the tolerance is entered: text in scientific
# notation, the arrows step the exponent
function _webui_qlimit_sci(profile_values, field::String, label::String, markers::String)::String
  return "<label>$(_webui_field_label(field, label))<span class=\"tolerance-field\"><input name=\"$(field)\" type=\"text\" inputmode=\"decimal\" autocomplete=\"off\" spellcheck=\"false\" data-tolerance-input$(markers) value=\"$(_webui_input_value(profile_values, field, _webui_option_default(field)))\"><span class=\"tolerance-spin\"><button type=\"button\" class=\"tolerance-spin-up\" data-tolerance-direction=\"up\" aria-label=\"Increase exponent\">&#9650;</button><button type=\"button\" class=\"tolerance-spin-down\" data-tolerance-direction=\"down\" aria-label=\"Decrease exponent\">&#9660;</button></span></span></label>"
end

function _webui_qlimit_select(profile_values, field::String, label::String, markers::String)::String
  return "<label>$(_webui_field_label(field, label))$(_webui_select(field, _webui_option_allowed_values(field), _webui_selected(profile_values, field, _webui_option_default(field)), strip(markers)))</label>"
end

function _webui_qlimit_buses(profile_values, field::String, label::String, markers::String, placeholder::String)::String
  return "<label>$(_webui_field_label(field, label))<input name=\"$(field)\" type=\"text\" autocomplete=\"off\" spellcheck=\"false\" placeholder=\"$(placeholder)\"$(markers) value=\"$(_webui_input_value(profile_values, field, _webui_option_default(field)))\"></label>"
end

"""
    _webui_qlimit_block_html(profile_values) -> String

The Q-limit block of the power-flow form below the master switch and the
mode: directly the two settings every mode reads (hysteresis, final check
bound), the pass limit only the classic modes read, and the four a PV/PQ switching
study turns first (first switching iteration, guard, switch cap, freezing),
everything else of `power_flow.qlimits` under Advanced. Values come from `profile_values`
(configuration file and case settings), defaults from the option specs.
"""
function _webui_qlimit_block_html(profile_values)::String
  as = _webui_qlimit_markers()
  both = _webui_qlimit_markers(active_set = false)
  cl = _webui_qlimit_markers(active_set = false, classic = true)
  gr = _webui_qlimit_markers(guard = true)
  guard_help = _webui_help_link("power_flow.qlimits.guard.enabled", "Q-limit guard")
  return string(
    "<fieldset class=\"span-2 qlimit-options\"><legend>PV/PQ switching", isempty(guard_help) ? "" : " " * guard_help, "</legend>",
    _webui_qlimit_sci(profile_values, "power_flow_qlimits_hysteresis_pu", "Q hysteresis (pu)", both),
    _webui_qlimit_buses(profile_values, "power_flow_qlimits_final_q_accept_pu", "Final check bound (pu, or auto)", both, "auto"),
    _webui_qlimit_int(profile_values, "power_flow_qlimits_classic_max_passes", "Classic outer-loop passes", cl; min = 1),
    _webui_qlimit_int(profile_values, "power_flow_qlimits_start_iter", "First switching iteration", as),
    _webui_qlimit_int(profile_values, "power_flow_qlimits_guard_max_switches", "Maximum switches per bus", as; min = 1),
    _webui_qlimit_checkbox(profile_values, "power_flow_qlimits_guard_freeze_after_repeated_switching", "Freeze after repeated switching", as),
    _webui_qlimit_checkbox(profile_values, "power_flow_qlimits_guard_enabled", "Narrow-range guard enabled", as; extra = " data-qlimit-guard-toggle"),
    "<p class=\"field-help span-2\">The classic modes solve the power flow completely and then check the Q limits, again after every clamp (MATPOWER style), so there is no start iteration for them; they read the hysteresis, the final check bound and their pass limit, the fields they do not read are greyed (the pass limit in the active-set mode). The guard switch covers the narrow- and zero-range rules; the switch cap, freezing and the violation rule act without it.</p>",
    "<details class=\"span-2 qlimit-advanced\"><summary>Advanced</summary>",
    _webui_qlimit_select(profile_values, "power_flow_qlimits_start_mode", "Switching start rule", as),
    _webui_qlimit_sci(profile_values, "power_flow_qlimits_auto_q_delta_pu", "Auto start threshold (pu)", as),
    _webui_qlimit_int(profile_values, "power_flow_qlimits_cooldown_iters", "Cooldown iterations", as),
    _webui_qlimit_sci(profile_values, "power_flow_qlimits_reenable_v_hyst_pu", "Release voltage margin (pu)", as),
    _webui_qlimit_buses(profile_values, "power_flow_qlimits_trace_buses", "Traced buses (case bus numbers)", as, "e.g. 101, 205"),
    _webui_qlimit_buses(profile_values, "power_flow_qlimits_lock_pv_to_pq_buses", "Buses locked to PQ", as, "e.g. 2, 5"),
    _webui_qlimit_select(profile_values, "power_flow_qlimits_guard_violation_mode", "Violation rule", as),
    _webui_qlimit_sci(profile_values, "power_flow_qlimits_guard_violation_threshold_pct", "Violation threshold (% of Q band)", as),
    _webui_qlimit_checkbox(profile_values, "power_flow_qlimits_guard_accept_bounded_violations", "Accept bounded violations", as),
    _webui_qlimit_int(profile_values, "power_flow_qlimits_guard_max_remaining_violations", "Accepted remaining violations", as),
    _webui_qlimit_sci(profile_values, "power_flow_qlimits_guard_min_q_range_pu", "Narrow Q range (pu)", gr),
    _webui_qlimit_select(profile_values, "power_flow_qlimits_guard_narrow_range_mode", "Narrow-range rule", gr),
    _webui_qlimit_select(profile_values, "power_flow_qlimits_guard_zero_range_mode", "Zero-range rule", gr),
    _webui_qlimit_checkbox(profile_values, "power_flow_qlimits_guard_log", "Guard log line", gr),
    "</details></fieldset>",
  )
end

# The GPU line under the compute-backend select: the device the GPU entries
# would use, or why they cannot (power_flow.compute_backend, gpu_status)
function _webui_gpu_status_line()::String
  st = gpu_status()
  st.status === :available && return string("GPU: ", _webui_escape(st.device), ".")
  return string("GPU not available: ", _webui_escape(st.reason), ". GPU and Auto run on the CPU.")
end

function _webui_select(name, values, selected, extra_attrs::AbstractString = "")
  options = join((_webui_option(value, replace(_webui_form_string(value), '_' => ' '), selected) for value in values), "")
  attrs = isempty(extra_attrs) ? "" : " $(extra_attrs)"
  return "<select id=\"$(name)\" name=\"$(name)\"$(attrs)>$(options)</select>"
end

# A normal form POST gives the browser nothing to show while the server
# works, so a slow action (generating a measurement set solves the case; the
# topology test runs several estimations) is indistinguishable from a page
# that is simply free. Every form carrying `data-busy` gets what the run form
# has: a spinner in the button, the busy text in place of the label, and its
# submit buttons disabled against a second click. Wired into the layout, so a
# new slow form only needs the attribute.
const _WEBUI_BUSY_FORM_SCRIPT = """<script>
(function () {
  var decorate = function (form) {
    var busy = form.getAttribute('data-busy') || 'Working…';
    form.querySelectorAll('button[type=submit]').forEach(function (b) {
      if (b.querySelector('.submit-label') !== null) return;
      var text = b.textContent;
      b.textContent = '';
      var spinner = document.createElement('span');
      spinner.className = 'submit-spinner';
      spinner.setAttribute('aria-hidden', 'true');
      var label = document.createElement('span');
      label.className = 'submit-label';
      label.textContent = text;
      var progress = document.createElement('span');
      progress.className = 'submit-progress-label';
      progress.setAttribute('role', 'status');
      progress.setAttribute('aria-live', 'polite');
      progress.textContent = busy;
      b.appendChild(spinner);
      b.appendChild(label);
      b.appendChild(progress);
    });
    form.addEventListener('submit', function (event) {
      // The submitter's name/value into a hidden input FIRST: a disabled
      // button is dropped from the serialized form data per the HTML spec,
      // which once turned a "Diagnose" click into a normal run.
      var submitter = event.submitter;
      if (submitter && submitter.name) {
        var hidden = form.querySelector('input[type=hidden][data-submitter-value]');
        if (hidden === null) {
          hidden = document.createElement('input');
          hidden.type = 'hidden';
          hidden.setAttribute('data-submitter-value', '');
          form.appendChild(hidden);
        }
        hidden.name = submitter.name;
        hidden.value = submitter.value;
      }
      form.classList.add('is-submitting');
      form.setAttribute('aria-busy', 'true');
      form.querySelectorAll('button[type=submit]').forEach(function (b) { b.disabled = true; });
    });
  };
  var init = function () { document.querySelectorAll('form[data-busy]').forEach(decorate); };
  if (document.readyState === 'loading') {
    document.addEventListener('DOMContentLoaded', init);
  } else {
    init();
  }
  // Back button and bfcache restore a page with the class still set; without
  // this the buttons would stay dead.
  window.addEventListener('pageshow', function () {
    document.querySelectorAll('form[data-busy]').forEach(function (form) {
      form.classList.remove('is-submitting');
      form.removeAttribute('aria-busy');
      form.querySelectorAll('button[type=submit]').forEach(function (b) { b.disabled = false; });
      var stale = form.querySelector('input[type=hidden][data-submitter-value]');
      if (stale !== null) stale.remove();
    });
  });
})();
</script>"""

# A native <input type="file"> renders its button and its "no file selected"
# text in the BROWSER's language, so on a German browser an otherwise English
# page said "Durchsuchen" and "Keine Datei ausgewählt" (as
# seen). The native input stays in the form (it is what carries the
# bytes and the `required` check) but is moved off screen; a label styled as
# a button opens it, and a span next to it names what was picked. The span is
# kept current by the script below, wired into the layout, so any page can
# use `_webui_file_input` without further work.
const _WEBUI_FILE_FIELD_SCRIPT = """<script>
(function () {
  var describe = function (input) {
    var field = input.closest('[data-file-field]');
    if (field === null) return;
    var name = field.querySelector('[data-file-field-name]');
    if (name === null) return;
    var files = input.files;
    if (!files || files.length === 0) {
      name.textContent = 'No file selected';
    } else if (files.length === 1) {
      name.textContent = files[0].name;
    } else {
      name.textContent = files.length + ' files selected';
    }
  };
  document.addEventListener('change', function (event) {
    var target = event.target;
    if (target && target.matches && target.matches('input[type=file][data-file-field-input]')) describe(target);
  });
  // bfcache restores the input's selection but not our text
  window.addEventListener('pageshow', function () {
    document.querySelectorAll('input[type=file][data-file-field-input]').forEach(describe);
  });
})();
</script>"""

"""
    _webui_file_input(name; accept, multiple, required, id) -> String

A file picker whose button and status text are in the page's language rather
than the browser's. `id` defaults to `name`; pass one when a page carries two
pickers with the same field name.
"""
function _webui_file_input(name::AbstractString; accept::AbstractString = "", multiple::Bool = false, required::Bool = false, id::AbstractString = name)::String
  input_id = "file-field-$(id)"
  attrs = string(
    isempty(accept) ? "" : " accept=\"$(_webui_escape(accept))\"",
    multiple ? " multiple" : "",
    required ? " required" : "",
  )
  return string(
    "<span class=\"file-field\" data-file-field>",
    "<input id=\"$(input_id)\" class=\"file-field-input\" data-file-field-input type=\"file\" name=\"$(_webui_escape(name))\"$(attrs)>",
    "<label for=\"$(input_id)\" class=\"button secondary-button file-field-button\">$(multiple ? "Choose files" : "Choose file")</label>",
    "<span class=\"file-field-name\" data-file-field-name>No file selected</span>",
    "</span>",
  )
end

const WEBUI_STATUS_AUTO_REFRESH_SECONDS = 2
const _WEBUI_ACTIVE_RUN_STATUSES = Set(("queued", "running", "aborting"))

function _format_elapsed_duration(seconds)::String
  seconds === nothing && return "-"
  elapsed = try
    Float64(seconds)
  catch
    tryparse(Float64, string(seconds))
  end
  (elapsed === nothing || !isfinite(elapsed)) && return "-"
  milliseconds_total = max(0, round(Int, elapsed * 1000))
  total_seconds, milliseconds = divrem(milliseconds_total, 1000)
  hours, remainder = divrem(total_seconds, 3600)
  minutes, secs = divrem(remainder, 60)
  return lpad(hours, 2, '0') * ":" * lpad(minutes, 2, '0') * ":" * lpad(secs, 2, '0') * "." * lpad(milliseconds, 3, '0')
end

function _webui_elapsed_seconds(result::AbstractDict, active::Bool)
  elapsed = get(result, "elapsed_seconds", nothing)
  elapsed === nothing || return elapsed
  active || return nothing
  started_at = get(result, "started_at", get(result, "submitted_at", nothing))
  started_at === nothing && return nothing
  started = if started_at isa Dates.DateTime
    started_at
  else
    try
      Dates.DateTime(replace(string(started_at), r"Z$" => ""))
    catch
      return nothing
    end
  end
  return max(0.0, Dates.value(Dates.now(Dates.UTC) - started) / 1000)
end

function _webui_phase_elapsed_seconds(result::AbstractDict, phase::AbstractString)
  timings = get(result, "service_phase_timings", Any[])
  timings isa AbstractVector || return nothing
  for timing in timings
    timing isa AbstractDict || continue
    get(timing, "phase", "") == phase || continue
    elapsed = get(timing, "elapsed_seconds", nothing)
    elapsed === nothing && return nothing
    parsed = elapsed isa Number ? Float64(elapsed) : tryparse(Float64, string(elapsed))
    return parsed !== nothing && isfinite(parsed) ? max(0.0, parsed) : nothing
  end
  return nothing
end

function _webui_solver_elapsed_seconds(result::AbstractDict)
  elapsed = get(result, "solver_elapsed_s", get(get(result, "metadata", Dict{String,Any}()), "solver_elapsed_s", nothing))
  elapsed === nothing && return nothing
  parsed = elapsed isa Number ? Float64(elapsed) : tryparse(Float64, string(elapsed))
  return parsed !== nothing && isfinite(parsed) ? max(0.0, parsed) : nothing
end

function _webui_total_elapsed_seconds(result::AbstractDict)
  total = _webui_phase_elapsed_seconds(result, "total_service")
  total !== nothing && return total
  elapsed = get(result, "elapsed_seconds", nothing)
  elapsed === nothing && return nothing
  parsed = elapsed isa Number ? Float64(elapsed) : tryparse(Float64, string(elapsed))
  return parsed !== nothing && isfinite(parsed) ? max(0.0, parsed) : nothing
end

# Everything the fallback Info menu shows is fixed for the life of the
# process, and building it is not free: resolving the case directory probes
# it with a temporary file. Without this memo the result page would do that
# probe on every one of its two-second auto-refreshes.
const _WEBUI_DEFAULT_INFO_MENU = Ref("")

function _webui_default_info_menu()::String
  if isempty(_WEBUI_DEFAULT_INFO_MENU[])
    root = default_webui_output_root()
    _WEBUI_DEFAULT_INFO_MENU[] = _webui_powerflow_info_menu(;
      output_root = root,
      config_file = DEFAULT_SPARLECTRA_CONFIG_PATH,
      case_directory = _webui_case_directory(),
      operation_log = webui_operation_log_path(root),
    )
  end
  return _WEBUI_DEFAULT_INFO_MENU[]
end

function _webui_layout(title::AbstractString, content::AbstractString; show_back::Bool = false, main_class::AbstractString = "page", refresh_url = nothing, refresh_seconds::Integer = WEBUI_STATUS_AUTO_REFRESH_SECONDS, header_info::AbstractString = "")::String
  back_button = show_back ? "<div class=\"page-toolbar\"><a class=\"button back-button\" href=\"/powerflow\" onclick=\"if (document.referrer.startsWith(location.origin)) { history.back(); return false; }\" aria-label=\"Go back to the previous page\">← Back</a></div>" : ""
  version_text = "Sparlectra.jl v$(version())"
  package_path = _sparlectra_package_path()
  commit_sha = _sparlectra_git_commit_sha()
  commit_text = commit_sha === nothing || isempty(strip(String(commit_sha))) ? "" : first(commit_sha, min(7, length(commit_sha)))
  commit_html = isempty(commit_text) ? "" : "<span class=\"runtime-commit\">commit $(_webui_escape(commit_text))</span>"
  # start flavor: standalone app / sysimage (each with its build
  # time) or a plain native session; detection never throws
  flavor = try
    webui_runtime_flavor()
  catch
    (kind = :native, built = nothing)
  end
  flavor_label = flavor.kind === :app ? "standalone app" : flavor.kind === :sysimage ? "sysimage" : "native session"
  flavor_built = flavor.built === nothing ? "" : ", built $(replace(first(String(flavor.built), 16), "T" => " "))"
  flavor_html = "<span class=\"runtime-flavor\">$(_webui_escape(string(flavor_label, flavor_built)))</span>"
  # startup latency hint (native sessions only, dismissible, suppressible
  # via output.startup_latency_hint = false); sysimage/app sessions never
  # see it, and a dismiss sticks per browser via localStorage
  latency_banner = ""
  if flavor.kind === :native
    hint_on = try
      active_sparlectra_config().output.startup_latency_hint
    catch
      true
    end
    hint_on && (latency_banner = "<div class=\"latency-banner\" id=\"latency-banner\"><span>First run in a fresh Julia process includes compilation and is slow; later runs are fast. Keep the process running, or start it again and let it build the sysimage.</span><button type=\"button\" onclick=\"try{localStorage.setItem('sparlectra-latency-dismissed','1')}catch(e){};document.getElementById('latency-banner').remove()\">Dismiss</button></div><script>try{localStorage.getItem('sparlectra-latency-dismissed')==='1'&&document.getElementById('latency-banner').remove()}catch(e){}</script>")
  end
  runtime_info = "<span class=\"runtime-info\" title=\"Package path: $(_webui_escape(package_path))\"><span class=\"runtime-title\">$(_webui_escape(version_text))</span>$(commit_html)$(flavor_html)</span>"
  # The Info control belongs to the HEADER, not to three particular pages.
  # It used to be passed in by the Case, Settings and Runs renderers only, so
  # it vanished the moment the user clicked Operation Log, Run history, Last
  # errors, Docs or a result page (as reported). Everything it shows
  # is a property of the running server, not of the page, so a page that
  # knows better still overrides `header_info` and every other page now gets
  # the same menu built from the defaults those pages would resolve to.
  isempty(header_info) && (header_info = _webui_default_info_menu())
  # the server section follows the server that renders this page (the menu
  # itself may be memoized), and so does the Stop confirmation of a remote mode
  header_info = replace(header_info, _WEBUI_SERVER_INFO_SLOT => _webui_server_info_html(); count = 1)
  stop_confirm = _webui_stop_confirm_attribute()
  refresh_attrs = refresh_url === nothing ? "" : " data-refresh-url=\"$(_webui_escape(refresh_url))\" data-refresh-seconds=\"$(refresh_seconds)\""
  return """<!doctype html>
<html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\">
<title>$(_webui_escape(title)) · Sparlectra</title><link rel=\"stylesheet\" href=\"/static/sparlectra.css\"></head>
<body><header class=\"site-header\"><a class=\"brand\" href=\"/powerflow\"><img class=\"brand-logo\" src=\"/assets/logo.png\" alt=\"Sparlectra.jl logo\">$(runtime_info)</a><nav><a href=\"/powerflow/case\">Case</a><a href=\"/powerflow/settings\">Settings</a><a href=\"/powerflow\">Runs</a><a href=\"/powerflow/history\">Run history</a><a href=\"/webui/operation-log\">Operation Log</a><a href=\"/help\">Help</a>$(_webui_help_search_form(""; header = true))<a class=\"project-docs-link\" href=\"$(_webui_escape(_webui_docs_base_url()))\" target=\"_blank\" rel=\"noopener noreferrer\"><svg class=\"github-icon\" viewBox=\"0 0 16 16\" aria-hidden=\"true\"><path fill=\"currentColor\" d=\"M8 0C3.58 0 0 3.64 0 8.13c0 3.59 2.29 6.64 5.47 7.72.4.08.55-.18.55-.39 0-.19-.01-.83-.01-1.51-2.01.38-2.53-.5-2.69-.96-.09-.23-.48-.96-.82-1.15-.28-.15-.68-.53-.01-.54.63-.01 1.08.59 1.23.83.72 1.23 1.87.88 2.33.67.07-.53.28-.88.51-1.08-1.78-.21-3.64-.91-3.64-4.02 0-.89.31-1.62.82-2.19-.08-.2-.36-1.04.08-2.16 0 0 .67-.22 2.2.84A7.4 7.4 0 0 1 8 3.93c.68 0 1.36.09 2 .27 1.53-1.06 2.2-.84 2.2-.84.44 1.12.16 1.96.08 2.16.51.57.82 1.3.82 2.19 0 3.12-1.87 3.81-3.65 4.02.29.25.54.74.54 1.5 0 1.08-.01 1.95-.01 2.22 0 .22.15.47.55.39A8.15 8.15 0 0 0 16 8.13C16 3.64 12.42 0 8 0Z\"/></svg><span>Project Docs</span></a>$(header_info)<a href=\"/webui/last-errors\">Last errors</a><form method="post" action="/webui/shutdown" class="exit-form"$(stop_confirm)><input type="hidden" name="window_width"><input type="hidden" name="window_height"><input type="hidden" name="window_x"><input type="hidden" name="window_y"><input type="hidden" name="window_hidden"><button type="submit" class="exit-button">Stop Web UI</button></form><script>document.querySelector('form.exit-form').addEventListener('submit', function () { this.window_width.value = window.outerWidth; this.window_height.value = window.outerHeight; this.window_x.value = window.screenX; this.window_y.value = window.screenY; this.window_hidden.value = document.hidden ? '1' : '0'; });</script></nav></header>
$(latency_banner)<main class="$(main_class)"$(refresh_attrs)>$(back_button)<h1>$(_webui_escape(title))</h1>$(content)</main><footer>$(_webui_escape(version_text)) · $(_webui_escape(_webui_footer_mode_text()))</footer>
<script>
(function () {
  const sendHeartbeat = function () {
    fetch('/webui/heartbeat', {method: 'POST', keepalive: true}).catch(function () {});
  };
  sendHeartbeat();
  window.setInterval(sendHeartbeat, 5000);
  const scheduleAutoRefresh = function () {
    const mainEl = document.querySelector('main[data-refresh-url]');
    if (mainEl === null) return;
    const seconds = parseFloat(mainEl.getAttribute('data-refresh-seconds')) || 2;
    window.setTimeout(function () {
      const target = document.querySelector('main[data-refresh-url]');
      if (target === null) return;
      fetch(target.getAttribute('data-refresh-url')).then(function (response) {
        return response.text();
      }).then(function (html) {
        const newMain = new DOMParser().parseFromString(html, 'text/html').querySelector('main');
        if (newMain === null) return;
        if (newMain.hasAttribute('data-refresh-url')) {
          // Still an interim page (warming up / run active): swap in place to
          // keep polling without stacking history entries.
          target.replaceWith(document.importNode(newMain, true));
          scheduleAutoRefresh();
        } else {
          // Terminal page reached. Do a REAL reload: scripts inside a
          // DOMParser-imported <main> are inert per the HTML spec (never
          // executed), so swapping the final page in place would render it
          // with dead JS: the case-combobox arrow, solver toggles and every
          // other in-page handler would not react until the user forced a
          // navigation (the reported "works only after typing + Enter").
          window.location.reload();
        }
      }).catch(function () {
        scheduleAutoRefresh();
      });
    }, seconds * 1000);
  };
  scheduleAutoRefresh();
})();
</script>$(_WEBUI_BUSY_FORM_SCRIPT)$(_WEBUI_FILE_FIELD_SCRIPT)$(_WEBUI_HELP_SEARCH_SCRIPT)</body></html>"""
end

function _webui_powerflow_info_menu(; output_root::AbstractString, config_file::AbstractString, case_directory::AbstractString, operation_log::AbstractString)::String
  # Which build is actually serving this page. The header carries the same
  # three facts, but a user reporting a defect reads the info panel, and
  # "am I running the code I just built" has to be answerable there: a
  # sysimage that predates the fix looks exactly like one that contains it.
  commit_sha = _sparlectra_git_commit_sha()
  commit_text = commit_sha === nothing || isempty(strip(String(commit_sha))) ? "unknown" : String(commit_sha)
  flavor = try
    webui_runtime_flavor()
  catch
    (kind = :native, built = nothing)
  end
  flavor_text = if flavor.kind === :native
    "native session (no sysimage)"
  else
    label = flavor.kind === :app ? "standalone app" : "sysimage"
    flavor.built === nothing ? label : string(label, ", built ", replace(first(String(flavor.built), 19), "T" => " "))
  end
  return """
<details class=\"topbar-info-menu\">
<summary>Info</summary>
<div class=\"topbar-info-panel\">
<h2>Run information</h2>
<dl>
<dt>Version</dt><dd><code>Sparlectra.jl v$(_webui_escape(string(version())))</code></dd>
<dt>Application</dt><dd><code>SparlectraApp v$(_webui_escape(string(pkgversion(@__MODULE__))))</code></dd>
<dt>AnalyticLoadFlow</dt><dd><code>v$(_webui_escape(string(pkgversion(AnalyticLoadFlow))))</code> <a href=\"https://github.com/SOPTIM/AnalyticLoadFlow.jl\" target=\"_blank\" rel=\"noopener noreferrer\">GitHub</a></dd>
<dt>Julia</dt><dd><code>$(_webui_escape(string(VERSION)))</code></dd>
<dt>Commit</dt><dd><code>$(_webui_escape(commit_text))</code></dd>
<dt>Started from</dt><dd><code>$(_webui_escape(flavor_text))</code> <a href=\"/webui/sysimage\">Sysimage</a></dd>
<dt>Updates</dt><dd><form method=\"post\" action=\"/webui/update/check\" class=\"update-check-form\" data-busy=\"Checking…\"><button type=\"submit\" class=\"link-button\">Check for updates</button></form> $(_webui_help_link("webui.update_check", "Check for updates"))$(_webui_info_last_update(operation_log))</dd>
<dt>Output root</dt><dd><code>$(_webui_escape(output_root))</code></dd>
<dt>Config file</dt><dd><code>$(_webui_escape(config_file))</code></dd>
<dt>Case cache</dt><dd><code>$(_webui_escape(case_directory))</code></dd>
<dt>Operation log</dt><dd><code>$(_webui_escape(operation_log))</code></dd>
</dl>
$(_WEBUI_SERVER_INFO_SLOT)
<p class=\"matpower-citation-note\">Using MATPOWER cases or data in publications? Please follow the <a href=\"https://matpower.org/citing/\" target=\"_blank\" rel=\"noopener noreferrer\">MATPOWER citation guidance</a>; the full reference is in the <a href=\"$(_webui_escape(_webui_docs_base_url()))matpower/#matpower-citation\" target=\"_blank\" rel=\"noopener noreferrer\">documentation</a> (MATPOWER import, Citation).</p>
<p class=\"matpower-citation-note sparlectra-citation-note\">Using Sparlectra in publications? Please cite <em>Sparlectra.jl: A Power-Flow and State-Estimation Framework in Julia</em> (Udo Schmitz, 2026); the BibTeX entry is in the <a href=\"https://github.com/Welthulk/Sparlectra.jl#citing\" target=\"_blank\" rel=\"noopener noreferrer\">README (Citing)</a>.</p>
</div>
</details>"""
end

# The `?` next to a control opens the in-app help page of its topic in a new
# tab (the form keeps its values); the help page carries the link into the
# published documentation. A control without a `doc` target gets no icon.
# The hover text sits on the label span, so it shows on the label and on
# the icon alike.
function _webui_help_link(topic::AbstractString, label::AbstractString)::String
  url = webui_help_page_url(topic)
  isempty(url) && return ""
  return "<a class=\"help-link\" href=\"$(_webui_escape(url))\" target=\"_blank\" rel=\"noopener noreferrer\" aria-label=\"Help for $(_webui_escape(label))\">?</a>"
end

"""
    render_webui_help(topic, metadata) -> String

The help page of one topic: label, hover hint, the documentation section
shipped with the application (rendered Markdown, links into the published
documentation) and the link to the section online. A topic whose section
was cut to the excerpt budget says so next to that link.
"""
function render_webui_help(topic::AbstractString, metadata)::String
  doc = String(metadata.doc)
  excerpt = get(WEBUI_HELP_EXCERPTS, doc, nothing)
  online = webui_help_doc_url(topic)
  parts = String["<p class=\"help-hint\">$(_webui_escape(String(metadata.hint)))</p>"]
  if excerpt !== nothing
    push!(parts, "<h2>$(_webui_escape(excerpt.title))</h2>")
    isempty(excerpt.markdown) || push!(parts, _webui_render_markdown(excerpt.markdown))
    # a library section is not duplicated here: its lead paragraph at most,
    # the reference (tables, option lists) stays in the documentation
    excerpt.truncated && push!(parts, "<p class=\"field-help help-more\">$(isempty(excerpt.markdown) ? "The section is a reference; open it in the documentation." : "Lead paragraph only; the section continues in the documentation.")</p>")
  end
  links = String[]
  # a section of the Web UI manual is also in the in-app manual, at its anchor
  page, anchor = _webui_help_doc_parts(doc)
  page == "webui" && !isempty(anchor) && push!(links, "<a class=\"button secondary\" href=\"/help#$(_webui_escape(anchor))\">Open in the Web UI help</a>")
  page == "webui_reference" && !isempty(anchor) && push!(links, "<a class=\"button secondary\" href=\"/help/reference#$(_webui_escape(anchor))\">Open in the Web UI reference</a>")
  isempty(online) || push!(links, "<a class=\"button\" href=\"$(_webui_escape(online))\" target=\"_blank\" rel=\"noopener noreferrer\">Open this section in the documentation</a>")
  isempty(links) || push!(parts, "<p class=\"help-links\">$(join(links, " "))</p>")
  content = "<section class=\"panel help-page rendered-markdown\">$(join(parts, ""))</section>"
  return _webui_layout(String(metadata.label), content; show_back = true)
end

# "page/#anchor" into its two parts ("" for a part that is not there)
function _webui_help_doc_parts(doc::AbstractString)
  m = match(r"^([A-Za-z0-9_]+)/#([A-Za-z0-9_.-]+)$", doc)
  m === nothing && return ("", "")
  return (String(m.captures[1]), String(m.captures[2]))
end

# The id a heading gets: the Documenter label when the source heading
# carried one (so in-page links of the manual and the topic pages agree
# with the published site), otherwise the text slugified the way
# Documenter does it (lowercase, runs of anything but letters and digits
# to one hyphen).
function _webui_heading_id(text::AbstractString, anchors::AbstractDict)::String
  haskey(anchors, text) && return anchors[text]
  slug = lowercase(replace(text, r"[^A-Za-z0-9]+" => "-"))
  return strip(slug, '-')
end

"""
    _webui_markdown_heading_ids(html, anchors) -> (html, headings)

Give every rendered heading an `id` and collect `(level, id, text)` for a
table of contents. The Markdown standard library renders headings without
ids; the text is taken with its inline markup stripped.
"""
function _webui_markdown_heading_ids(html::AbstractString, anchors::AbstractDict)
  headings = Tuple{Int,String,String}[]
  source = String(html)
  io = IOBuffer()
  last = 1
  for m in eachmatch(r"<h([1-6])>(.*?)</h\1>"s, source)
    print(io, SubString(source, last, prevind(source, m.offset)))
    level = parse(Int, m.captures[1])
    inner = String(m.captures[2])
    text = replace(inner, r"<[^>]+>" => "")
    text = replace(text, "&#40;" => "(", "&#41;" => ")", "&#61;" => "=", "&#36;" => "\$", "&amp;" => "&", "&lt;" => "<", "&gt;" => ">", "&quot;" => "\"")
    id = _webui_heading_id(text, anchors)
    push!(headings, (level, id, text))
    print(io, "<h$(level) id=\"$(_webui_escape(id))\">$(inner)</h$(level)>")
    last = m.offset + ncodeunits(m.match)
  end
  print(io, SubString(source, last))
  return (String(take!(io)), headings)
end

"""
    render_webui_help_manual(; page = :help) -> String

An in-app help page: the user help (`/help`, `page = :help`, generated
from `docs/src/webui.md`) or the reference (`/help/reference`,
`page = :reference`, from `docs/src/webui_reference.md`), as shipped with
the application, with the search field, a table of contents over its
sections, heading ids that match the published site, and the link to the
page online. The page's own title heading is dropped, the layout carries
the title.
"""
function render_webui_help_manual(; page::Symbol = :help)::String
  reference = page === :reference
  markdown = reference ? WEBUI_HELP_REFERENCE : WEBUI_HELP_MANUAL
  anchors = reference ? WEBUI_HELP_REFERENCE_ANCHORS : WEBUI_HELP_MANUAL_ANCHORS
  html, headings = _webui_markdown_heading_ids(_webui_render_markdown(markdown), anchors)
  html = replace(html, r"<h1 id=\"[^\"]*\">.*?</h1>\s*"s => ""; count = 1)
  toc = join(("<li class=\"toc-level-$(level)\"><a href=\"#$(_webui_escape(id))\">$(_webui_escape(text))</a></li>" for (level, id, text) in headings if level in (2, 3)), "")
  online = _webui_docs_base_url() * (reference ? "webui_reference/" : "webui/")
  lead = reference ? "Operation and details: installation, directories, every form option, the run kinds, artifacts, history, configuration. The short way through the Web UI is the <a href=\"/help\">help</a>." :
         "How the Web UI is used: cases, runs, results, settings. Details are in the <a href=\"/help/reference\">reference</a>; the ? next to a control opens the help of that control."
  content = string(
    "<section class=\"panel help-page rendered-markdown\">",
    "<p class=\"help-hint\">", lead, "</p>",
    _webui_help_search_form(""),
    "<div class=\"help-search-live\" data-help-search-results hidden></div>",
    "<details class=\"help-toc\" open><summary>Contents</summary><ul>$(toc)</ul></details>",
    html,
    "<p class=\"help-links\"><a class=\"button\" href=\"$(_webui_escape(online))\" target=\"_blank\" rel=\"noopener noreferrer\">Open this page in the documentation</a></p>",
    "</section>",
  )
  return _webui_layout(reference ? "Web UI reference" : "Web UI help", content; show_back = true)
end

# --- help search --------------------------------------------------------------
# The search runs over the index that ships with the application
# (WEBUI_HELP_SEARCH_INDEX, written by tools/generate_webui_help_excerpts.jl
# from the two help pages and the help topics of the controls). The server
# answers a query with the hit list; the script of the layout asks the same
# route while the user types, so there is one search and it needs neither
# a network nor a library.

# Markdown of a section as plain text for matching and for the snippet. A
# formula becomes its plain text (`_webui_tex_plain`) and keeps its `|`; a
# code span is matched first, so a `$` inside one is not a formula.
function _webui_help_plain_text(markdown::AbstractString)::String
  text = replace(String(markdown), r"```.*?```"s => " ")
  text = replace(text, r"\[([^\]]*)\]\([^)]*\)" => s"\1")
  text = replace(text, r"^\s*\|?[-:| ]+\|?\s*$"m => " ")
  io = IOBuffer()
  last = 1
  for m in eachmatch(r"`[^`]*`|\$[^$]+\$", text)
    print(io, replace(SubString(text, last, prevind(text, m.offset)), r"[`*|#>]" => " "))
    print(io, startswith(m.match, "`") ? replace(m.match, r"[`*|#>]" => " ") : _webui_tex_plain(SubString(m.match, 2, prevind(m.match, lastindex(m.match)))))
    last = m.offset + ncodeunits(m.match)
  end
  print(io, replace(SubString(text, last), r"[`*|#>]" => " "))
  return String(strip(replace(String(take!(io)), r"\s+" => " ")))
end

# The words of a query: lowercase, at most eight, each at least two
# characters (a single letter matches every section).
_webui_help_query_terms(query::AbstractString)::Vector{String} = first(unique!([String(t) for t in split(lowercase(strip(String(query)))) if length(t) >= 2]), 8)

# Character ranges of `text` that one of the terms covers, merged and in
# order. The comparison runs on a lowercase copy character by character, so
# the ranges are positions of the text itself.
function _webui_help_term_ranges(chars::Vector{Char}, terms::Vector{String})::Vector{UnitRange{Int}}
  lowered = lowercase.(chars)
  ranges = UnitRange{Int}[]
  for term in terms
    needle = collect(term)
    n = length(needle)
    for i in 1:(length(lowered) - n + 1)
      view(lowered, i:(i + n - 1)) == needle && push!(ranges, i:(i + n - 1))
    end
  end
  sort!(ranges; by = first)
  merged = UnitRange{Int}[]
  for r in ranges
    if !isempty(merged) && first(r) <= last(merged[end]) + 1
      merged[end] = first(merged[end]):max(last(merged[end]), last(r))
    else
      push!(merged, r)
    end
  end
  return merged
end

# About 200 characters around the first term that occurs, as HTML: the text
# escaped, every occurrence of a term inside <mark>.
function _webui_help_snippet_html(text::AbstractString, terms::Vector{String})::String
  chars = collect(String(text))
  isempty(chars) && return ""
  ranges = _webui_help_term_ranges(chars, terms)
  at = isempty(ranges) ? 1 : first(ranges[1])
  lo = max(1, at - 80)
  hi = min(length(chars), at + 120)
  io = IOBuffer()
  lo > 1 && print(io, "... ")
  pos = lo
  for r in ranges
    (last(r) < lo || first(r) > hi) && continue
    a, b = max(first(r), lo), min(last(r), hi)
    a > pos && print(io, _webui_escape(String(chars[pos:(a - 1)])))
    print(io, "<mark>", _webui_escape(String(chars[a:b])), "</mark>")
    pos = b + 1
  end
  pos <= hi && print(io, _webui_escape(String(chars[pos:hi])))
  hi < length(chars) && print(io, " ...")
  return String(take!(io))
end

"""
    webui_help_search(query) -> Vector{NamedTuple}

Search the shipped help for `query`: every word must occur in the title or
the text of an entry of the index (a part of a word is enough, case does
not matter). Returns `title`, `url`, `kind` (`"help"`, `"reference"` or
`"control"`) and `snippet` (HTML), the entries whose title carries a word
first, then by the number of occurrences. A query without a word of two
characters returns nothing.
"""
function webui_help_search(query::AbstractString)
  terms = _webui_help_query_terms(query)
  hits = NamedTuple{(:title, :url, :kind, :snippet, :rank),Tuple{String,String,String,String,Int}}[]
  isempty(terms) && return hits
  for entry in WEBUI_HELP_SEARCH_INDEX
    title = lowercase(entry.title)
    text = lowercase(entry.text)
    all(t -> occursin(t, title) || occursin(t, text), terms) || continue
    in_title = count(t -> occursin(t, title), terms)
    occurrences = sum(length(findall(t, text)) for t in terms)
    push!(hits, (title = entry.title, url = entry.url, kind = entry.kind, snippet = _webui_help_snippet_html(entry.text, terms), rank = 1000 * in_title + min(occurrences, 999)))
  end
  sort!(hits; by = h -> -h.rank, alg = MergeSort)
  return hits
end

const _WEBUI_HELP_KIND_LABELS = Dict("help" => "help", "reference" => "reference", "control" => "help of a control")

# The search field: a form that works without a script (the server answers
# at /help/search); the script of the layout adds the search while typing.
function _webui_help_search_form(query::AbstractString; header::Bool = false)::String
  shown = _webui_escape(strip(String(query)))
  header && return "<form class=\"header-help-search\" method=\"get\" action=\"/help/search\" role=\"search\"><input type=\"search\" name=\"q\" value=\"\" placeholder=\"Search help ( / )\" aria-label=\"Search the help\" autocomplete=\"off\" data-help-search-input><div class=\"header-help-search-results\" data-help-search-results hidden></div></form>"
  return "<form class=\"help-search\" method=\"get\" action=\"/help/search\" role=\"search\"><label>Search the help <input type=\"search\" name=\"q\" value=\"$(shown)\" placeholder=\"for example xiidm, slack, short circuit\" autocomplete=\"off\" data-help-search-input data-help-search-target=\"page\"></label> <button type=\"submit\">Search</button></form>"
end

# The hits of a query as HTML: the summary line and the list, or the
# statement that nothing was found with the way to the published
# documentation.
function _webui_help_search_results_html(query::AbstractString)::String
  shown = strip(String(query))
  isempty(_webui_help_query_terms(shown)) && return "<p class=\"help-search-summary\">Enter a word of at least two characters.</p>"
  hits = webui_help_search(shown)
  if isempty(hits)
    return "<p class=\"help-search-summary\">No hits for \"$(_webui_escape(shown))\". The search covers the help, the reference and the help of the controls, and every word must occur. The <a href=\"$(_webui_escape(_webui_docs_base_url()))\" target=\"_blank\" rel=\"noopener noreferrer\">published documentation</a> has a search of its own.</p>"
  end
  items = join(("<li><a href=\"$(_webui_escape(h.url))\">$(_webui_escape(h.title))</a> <span class=\"help-search-kind\">$(get(_WEBUI_HELP_KIND_LABELS, h.kind, h.kind))</span><br><span class=\"help-search-snippet\">$(h.snippet)</span></li>" for h in hits), "")
  return string("<p class=\"help-search-summary\">$(length(hits)) hit(s) for \"$(_webui_escape(shown))\"</p><ul class=\"help-search-results\">", items, "</ul>")
end

"""
    render_webui_help_search(query) -> String

The page of the help search (`/help/search?q=...`): the search field with
the query and the hits.
"""
function render_webui_help_search(query::AbstractString)::String
  content = string(
    "<section class=\"panel help-page rendered-markdown\">",
    _webui_help_search_form(query),
    "<div class=\"help-search-live\" data-help-search-results>", _webui_help_search_results_html(query), "</div>",
    "<p class=\"help-links\"><a class=\"button secondary\" href=\"/help\">Help</a> <a class=\"button secondary\" href=\"/help/reference\">Reference</a></p>",
    "</section>",
  )
  return _webui_layout("Search the help", content; show_back = true)
end

# The search while typing and the two keys: "/" puts the cursor into the
# search field (the one of the page when it has one, else the one of the
# header), Enter opens the first hit. The script asks the server for the
# hit list of the text in the field; without it the form does the same
# with a page load.
const _WEBUI_HELP_SEARCH_SCRIPT = """<script>
(function () {
  const inputs = document.querySelectorAll('[data-help-search-input]');
  if (inputs.length === 0) return;
  const panelOf = function (input) {
    if (input.getAttribute('data-help-search-target') === 'page') {
      return document.querySelector('.help-search-live[data-help-search-results]');
    }
    return input.form.querySelector('[data-help-search-results]');
  };
  inputs.forEach(function (input) {
    const panel = panelOf(input);
    if (panel === null) return;
    let timer = null;
    let latest = 0;
    const ask = function () {
      const query = input.value.trim();
      if (query.length < 2) {
        if (input.getAttribute('data-help-search-target') !== 'page' || panel.hasAttribute('data-help-search-cleared')) {
          panel.hidden = true;
          panel.innerHTML = '';
        }
        return;
      }
      const ticket = ++latest;
      fetch('/help/search?fragment=1&q=' + encodeURIComponent(query)).then(function (response) {
        return response.text();
      }).then(function (html) {
        if (ticket !== latest) return;
        panel.innerHTML = html;
        panel.hidden = false;
        panel.setAttribute('data-help-search-cleared', '1');
      }).catch(function () {});
    };
    input.addEventListener('input', function () {
      window.clearTimeout(timer);
      timer = window.setTimeout(ask, 150);
    });
    input.form.addEventListener('submit', function (event) {
      const first = panel.querySelector('.help-search-results a');
      if (first !== null && !panel.hidden) {
        event.preventDefault();
        window.location.href = first.getAttribute('href');
      }
    });
    input.addEventListener('keydown', function (event) {
      if (event.key === 'Escape') {
        panel.hidden = true;
      }
    });
    // a hit of the header list that lies on the page that is open is a
    // jump within the page: the list closes, or it would cover the target
    if (input.getAttribute('data-help-search-target') !== 'page') {
      panel.addEventListener('click', function (event) {
        if (event.target.closest('a') !== null) panel.hidden = true;
      });
    }
  });
  document.addEventListener('keydown', function (event) {
    if (event.key !== '/' || event.ctrlKey || event.metaKey || event.altKey) return;
    const el = document.activeElement;
    const tag = el === null ? '' : el.tagName;
    if (tag === 'INPUT' || tag === 'TEXTAREA' || tag === 'SELECT' || (el !== null && el.isContentEditable)) return;
    const target = document.querySelector('[data-help-search-input][data-help-search-target="page"]') || inputs[0];
    event.preventDefault();
    target.focus();
    target.select();
  });
})();
</script>"""

function _webui_field_label(field::AbstractString, label::AbstractString)::String
  topic = WEBUI_FORM_HELP_TOPICS[String(field)]
  metadata = resolve_webui_help_topic(topic)
  hint = metadata === nothing ? "" : String(metadata.hint)
  title = isempty(hint) ? "" : " title=\"$(_webui_escape(hint))\""
  link = _webui_help_link(topic, label)
  return "<span class=\"field-label\"$(title)>$(_webui_escape(label))$(isempty(link) ? "" : " " * link)</span>"
end

function _webui_active_run_banner(active_run)::String
  active_run === nothing && return ""
  run_id = string(get(active_run, "run_id", ""))
  status = lowercase(string(get(active_run, "status", "running")))
  status in ("queued", "running", "aborting") || return ""
  # the banner names the calculation, not "PowerFlow" for everything
  kind = string(get(active_run, "kind_label", "PowerFlow run"))
  explanation = status == "aborting" ? "<p>Abort requested; the calculation stops at its next iteration. You can start a new run right away.</p>" : ""
  abort_form = status == "aborting" ? "" : "<form method=\"post\" action=\"/powerflow/abort/$(_webui_urlencode(run_id))\"><button type=\"submit\" class=\"danger-button\">Abort</button></form>"
  return "<section class=\"panel active-run-banner\"><strong>$(_webui_escape(kind)) is $(status):</strong> <code>$(_webui_escape(run_id))</code>$(explanation)<div class=\"actions\"><a class=\"button\" href=\"/powerflow/result/$(_webui_urlencode(run_id))\">Open status</a>$(abort_form)</div></section>"
end

function _webui_config_notice_html(notice)::String
  notice === nothing && return ""
  notice isa AbstractDict || return ""
  changed = get(notice, "changed", false)
  duplicates = get(notice, "duplicate_keys", String[])
  missing = get(notice, "missing_keys", String[])
  normalized = get(notice, "normalized_keys", String[])
  (changed || !isempty(duplicates) || !isempty(missing) || !isempty(normalized)) || return ""
  severity = !isempty(duplicates) ? "warning strong-warning" : !isempty(normalized) ? "warning" : "info"
  detail = !isempty(duplicates) ? " Duplicate YAML keys require manual review before refresh can write." : ""
  return "<div class=\"alert config-notice $(severity)\" role=\"status\"><strong>Configuration notice:</strong> your selected configuration is missing newer options or contains deprecated values.$(detail) Open <a href=\"/powerflow/settings#configuration-maintenance\">the advanced configuration tools</a> to review or refresh it.</div>"
end

function _webui_recent_error_entries(operation_log::AbstractString; limit::Integer = 5)::Vector{Dict{String,Any}}
  operation_log_path = webui_operation_log_path(operation_log)
  isfile(operation_log_path) || return Dict{String,Any}[]
  entries = Dict{String,Any}[]
  for line in eachline(operation_log_path)
    isempty(strip(line)) && continue
    event = try
      _parse_service_json(line)
    catch
      nothing
    end
    event isa AbstractDict || continue
    string(get(event, "event", "")) in ("validation_error", "powerflow_submit_rejected", "powerflow_failed", "internal_error") || continue
    push!(entries, Dict{String,Any}(String(key) => value for (key, value) in event))
  end
  length(entries) <= limit && return entries
  return entries[(end-limit+1):end]
end

function _webui_last_errors_list_html(operation_log::AbstractString)::String
  entries = _webui_recent_error_entries(operation_log)
  isempty(entries) && return "<p>No recent errors.</p>"
  items = join((begin
    timestamp = get(entry, "timestamp", "unknown time")
    route = get(entry, "route", "unknown route")
    casefile = get(entry, "requested_case", get(entry, "casefile", ""))
    run_id = get(entry, "run_id", "")
    reason = get(entry, "reason", "")
    message = get(entry, "message", get(entry, "status", "error"))
    meta = String[]
    isempty(string(casefile)) || push!(meta, "case: $(casefile)")
    isempty(string(run_id)) || push!(meta, "run: $(run_id)")
    isempty(string(reason)) || push!(meta, "reason: $(reason)")
    suffix = isempty(meta) ? "" : " <small>($(_webui_escape(join(meta, ", "))))</small>"
    result_link = isempty(string(run_id)) ? "" : " <a href=\"/powerflow/result/$(_webui_urlencode(string(run_id)))\">Open result</a>"
    "<li><time>$(_webui_escape(timestamp))</time> <code>$(_webui_escape(route))</code>: $(_webui_escape(message))$(suffix)$(result_link)</li>"
  end for entry in reverse(entries)), "")
  return "<ul class=\"last-errors-list\">$(items)</ul>"
end

function render_webui_last_errors(operation_log::AbstractString)::String
  panel = "<section class=\"panel last-errors-panel\">$(_webui_last_errors_list_html(operation_log))</section>"
  return _webui_layout("Last errors", panel; show_back = true)
end

function _webui_error_alert_html(error_message)::String
  error_message === nothing && return ""
  return "<div class=\"alert alert-error error\" role=\"alert\"><span>$(_webui_escape(error_message))</span></div>"
end

"""
    _webui_feedback_modal_html(parts) -> String

Combine one-off feedback/error messages (submission errors, case-import
results, case-settings-loaded notices) into a single dismissible `<dialog>`
popup instead of pushing them inline into the page flow. Returns `""` when
every part is empty, so no empty modal is rendered.
"""
function _webui_feedback_modal_html(parts::AbstractVector{<:AbstractString})::String
  content = join(filter(!isempty, parts), "")
  isempty(content) && return ""
  return "<dialog id=\"feedback-modal\" class=\"feedback-modal\" aria-label=\"PowerFlow notices\"><form method=\"dialog\" class=\"feedback-modal-close-form\"><button type=\"submit\" class=\"feedback-modal-close\" aria-label=\"Close\">×</button></form><div class=\"feedback-modal-body\">$(content)</div></dialog>"
end

"""
    _webui_case_context(; kwargs...) -> NamedTuple

Resolve everything the Web UI pages share about the selected case in one
place: saved-settings precedence (`webui_form_state`), the case list and
effective case directory, the combobox value split (list value vs free-typed
value), the format hint (delegating to `_detect_case_format`, see
`_webui_case_format_hint`), short-circuit button gating, and the SCF-only
scenario gate. It is extracted from `render_powerflow_form` so the
Case, Settings, and Runs pages consume one shared context instead of
re-deriving it (and drifting apart) per page.
"""
function _webui_case_context(;
  application_root::AbstractString = _webui_application_root(),
  case_directory::Union{Nothing,AbstractString} = nothing,
  selected_casefile::AbstractString = "",
  selected_config_file::AbstractString = "",
  case_profile = nothing,
  submitted_form = nothing,
  show_case_settings_notice::Bool = true,
  apply_case_levels::Bool = true,
  case_scope_from_defaults::Bool = false,
)
  profile_values = webui_form_state(; selected_casefile, selected_config_file, sidecar_profile = case_profile, submitted_form, case_directory, apply_case_levels, case_scope_from_defaults)
  profile_path = String(get(profile_values, "_profile_path", ""))
  profile_location = isempty(profile_path) ? "the case configuration file" : "<code>$(_webui_escape(profile_path))</code>"
  profile_notice = if isempty(profile_path) || !show_case_settings_notice
    ""
  else
    "<div class=\"alert info case-settings-notice\" role=\"status\"><strong>Case-specific settings loaded from $(profile_location).</strong> Saved Web UI settings prefilled the form. Manual edits on this page override the profile for this run. <form method=\"post\" action=\"/powerflow/case-settings/reset\" class=\"case-settings-notice-dismiss\"><input type=\"hidden\" name=\"casefile\" value=\"$(_webui_escape(selected_casefile))\"><button type=\"submit\" class=\"link-button\" title=\"Delete the saved settings for this case so the form falls back to the configuration defaults. The case file itself is kept.\">Reset saved settings</button></form> <form method=\"post\" action=\"/powerflow/config/dismiss-case-settings-notice\" class=\"case-settings-notice-dismiss\"><input type=\"hidden\" name=\"config_file\" value=\"$(_webui_escape(selected_config_file))\"><input type=\"hidden\" name=\"casefile\" value=\"$(_webui_escape(selected_casefile))\"><button type=\"submit\" class=\"link-button\">Don't show this again</button></form></div>"
  end
  # The case file's own settings are visible, not silent: they moved the
  # controls, and the run will therefore use them. Without the note a user
  # sees a solver or tolerance they never chose and cannot tell why.
  case_file_notice = let fields = get(profile_values, "_case_file_fields", nothing), dropped = get(profile_values, "_case_file_dropped", String[])
    dropped_html = isempty(dropped) ? "" : " <span class=\"case-file-dropped\">$(length(dropped)) setting(s) outside the case scope, written by an older Sparlectra, are ignored: <code>$(_webui_escape(join(dropped, ", ")))</code>. Re-export the case file to clear this note.</span>"
    if fields isa AbstractVector && !isempty(fields)
      labels = String[]
      for f in fields
        spec = get(_WEBUI_OPTION_BY_FIELD, String(f), nothing)
        spec === nothing && continue
        push!(labels, string(spec.config_key === nothing ? String(f) : String(spec.config_key), " = ", _webui_form_string(get(profile_values, String(f), ""))))
      end
      items = join("<li><code>$(_webui_escape(l))</code></li>" for l in labels)
      "<div class=\"alert info case-file-settings-notice\" role=\"status\"><strong>This case file brings its own settings.</strong> The form below was prefilled from it, so the run uses what the case ships with:<ul class=\"config-override-list\">$(items)</ul>Edit any control to override it for this run.$(dropped_html)</div>"
    elseif !isempty(dropped)
      "<div class=\"alert info case-file-settings-notice\" role=\"status\"><strong>This case file brings its own settings.</strong>$(dropped_html)</div>"
    else
      ""
    end
  end
  casefiles = case_directory === nothing ? _webui_casefile_options(application_root) : _webui_casefile_options_in_directory(case_directory)
  # the shipped cases (data/scf, data/PGM) are always offered; on first use
  # the run path stages them into the cache with their sidecars
  casefiles = sort!(unique!(vcat(casefiles, _webui_bundled_scf_options(application_root))); by = lowercase)
  bundled_case_directory = joinpath(application_root, "data", "mpower")
  effective_case_directory = case_directory === nothing ? bundled_case_directory : String(case_directory)
  for002_candidates = _webui_for002_reference_options_in_directory(effective_case_directory)
  selected_value = strip(selected_casefile)
  existing_value = selected_value in casefiles ? selected_value : ""
  manual_value = isempty(existing_value) ? selected_value : ""
  if submitted_form isa AbstractDict
    submitted_existing = strip(_webui_form_string(get(profile_values, "casefile", existing_value)))
    submitted_manual = strip(_webui_form_string(get(profile_values, "casefile_manual", manual_value)))
    existing_value = submitted_existing in casefiles ? submitted_existing : ""
    # The combined case input posts free-typed values under "casefile"; keep
    # them visible on re-render even though they are not in the cache list.
    manual_value = isempty(submitted_manual) && !(submitted_existing in casefiles) ? submitted_existing : submitted_manual
  end
  explicit_case_format = submitted_form isa AbstractDict && _webui_form_value(submitted_form, "case_format", nothing) !== nothing
  effective_case_value = isempty(strip(manual_value)) ? existing_value : manual_value
  format_hint = _webui_case_format_hint(effective_case_value; case_directory = effective_case_directory)
  case_format_value = if explicit_case_format
    strip(_webui_form_string(_webui_form_value(submitted_form, "case_format", "auto")))
  elseif format_hint == :dtf_for001
    "dtf_for001"
  elseif format_hint == :cgmes
    "cgmes"
  elseif format_hint == :powsybl
    "powsybl"
  else
    # richer preselection (an explicit scf or matpower badge) is 4B
    # material; in 4A the form keeps today's auto default for the rest
    "auto"
  end
  dat_case_assistance = format_hint == :dtf_for001
  # "Short circuit" button gating (selectable only when
  # the data is there): CGMES case + a delivery that actually carries
  # short-circuit source data. An unresolvable path (e.g. a cgmes: alias not
  # fetched yet) stays enabled: the service run reports missing data with an
  # explicit reason either way.
  sc_is_cgmes = case_format_value == "cgmes" || format_hint == :cgmes
  # a case file (#342) carries its own IEC 60909 sources, so it qualifies too
  sc_is_cgmes = sc_is_cgmes || endswith(lowercase(strip(effective_case_value)), ".json")
  # a PowSyBl case qualifies as well: its connected generators are the
  # sources, with the file's short-circuit extension where it carries one
  # and with flagged defaults where it does not
  sc_is_powsybl = case_format_value == "powsybl" || format_hint == :powsybl
  sc_is_cgmes = sc_is_cgmes || sc_is_powsybl
  sc_has_data = if !sc_is_cgmes
    false
  else
    sc_resolved = try
      _resolve_powerflow_casefile(effective_case_value, effective_case_directory)
    catch
      nothing
    end
    sc_resolved === nothing ? true : _webui_case_has_short_circuit_data(sc_resolved)
  end
  sc_state = !sc_is_cgmes ? "not-cgmes" : (sc_has_data ? "ready" : "missing-data")
  # the scenario gate is a NAMING convention, not format detection: only the
  # canonical <case>.scf.json name carries an editable scenarios block
  scen_is_scf = endswith(lowercase(String(selected_casefile)), ".scf.json")
  # the QSTS button runs an SCF time series only; the format hint read the
  # content (_detect_case_format), so a renamed series qualifies and a
  # CGMES zip does not
  qsts_state = format_hint === :scf_series ? "series" : "no-series"
  # A saved case_format that contradicts the case file is not applied (see
  # _webui_case_form_defaults), and the page says so where the format is
  # chosen; otherwise the user would have to open the case configuration
  # file to learn why the run reports auto.
  stored_defaults = isempty(strip(effective_case_value)) ? Dict{String,Any}() : _webui_case_form_defaults(effective_case_value, effective_case_directory)
  case_format_notice = if haskey(stored_defaults, "_case_format_conflict")
    string("<div class=\"alert warning case-format-notice\" role=\"status\"><strong>The saved case settings ask for the input format <code>",
      _webui_escape(String(stored_defaults["_case_format_stored"])), "</code>, which does not fit this file.</strong> ",
      _webui_escape(String(stored_defaults["_case_format_conflict"])),
      " Runs of this case use <em>Auto</em> instead; saving the case settings stores what the selector shows.</div>")
  else
    ""
  end
  # which format-bound options the pages render (see _WEBUI_FIELD_CASE_FORMATS)
  option_format = _webui_case_option_format(effective_case_value, case_format_value, format_hint)
  # the frequency select renders for every format; only the SCF/PGM import
  # reads the key (line c1 in farad), the other formats get it disabled.
  # An SCF/PGM file or the base case of an SCF time series locks it too
  # when it states its own meta.f_nom (the file wins on import) or has no
  # line c1 the frequency could turn into a susceptance. Decided by file
  # content, not by option_format, so the page locks exactly when the
  # save (_webui_case_save_plan) drops the key; a chosen case_format that
  # does not fit the file would otherwise split the two.
  case_frequency, frequency_usable = _webui_case_frequency_state(effective_case_value, effective_case_directory; application_root)
  frequency_applies = frequency_usable && case_frequency === nothing
  return (; profile_values, profile_path, profile_notice, case_file_notice, case_format_notice, casefiles, effective_case_directory, for002_candidates, existing_value, manual_value, effective_case_value, format_hint, case_format_value, dat_case_assistance, sc_state, scen_is_scf, qsts_state, option_format, frequency_applies, case_frequency)
end

# The case format that decides which format-bound options a page renders:
# the format chosen in the selector when it names one, else the detected
# format, else the extension of a case that resolves to no file yet.
# nothing (no case, or a name that says nothing) renders every option. An
# SCF time series (:scf_series, detected by content) is a format of its own:
# its base case reads like an SCF file, and only it reads the QSTS options.
function _webui_case_option_format(case_value::AbstractString, case_format_value, format_hint::Symbol)::Union{Nothing,Symbol}
  value = strip(String(case_value))
  isempty(value) && return nothing
  chosen = lowercase(strip(_webui_form_string(case_format_value)))
  chosen in ("matpower", "dtf_for001", "cgmes", "powsybl") && return Symbol(chosen)
  # scf and pgm name the same reader
  chosen in ("scf", "pgm") && return :scf
  format_hint in (:matpower, :dtf_for001, :cgmes, :powsybl, :scf, :scf_series) && return format_hint
  ext = lowercase(splitext(value)[2])
  ext in (".m", ".jl") && return :matpower
  ext == ".json" && return :scf
  return nothing
end

# Shared page scripts: the former run-page monolith's inline script is split into
# page-scoped building blocks so the Case, Settings, and Runs pages carry
# only what their controls need. Each block installs its own
# DOMContentLoaded listener; they are independent.
const _WEBUI_FEEDBACK_MODAL_SCRIPT = """
<script>
document.addEventListener('DOMContentLoaded', function () {
  const feedbackModal = document.getElementById('feedback-modal');
  if (feedbackModal !== null) {
    feedbackModal.showModal();
    feedbackModal.addEventListener('click', function (event) {
      if (event.target === feedbackModal) {
        feedbackModal.close();
      }
    });
  }
});
</script>"""

const _WEBUI_INFO_MENU_SCRIPT = """
<script>
document.addEventListener('DOMContentLoaded', function () {
  document.addEventListener('click', function (event) {
    document.querySelectorAll('.topbar-info-menu[open]').forEach(function (menu) {
      if (!menu.contains(event.target)) {
        menu.removeAttribute('open');
      }
    });
  });
});
</script>"""

# The case chooser script: editable combobox (open/filter/keyboard), the
# reload-on-selection with loading banner, right-click delete, Enter-resolve
# of unknown names, and the client-side format assistance (DTF hint, CGMES
# vs MATPOWER applicability, format auto-set). Moved verbatim from the run
# monolith with two deliberate changes: the reload target is
# parameterized (the chooser lives on the Case page now) and the resolve
# submit uses the input's OWN form instead of the run form.
function _webui_case_chooser_script(; reload_path::AbstractString = "/powerflow/case")::String
  return """
<script>
document.addEventListener('DOMContentLoaded', function () {
  const caseInput = document.querySelector('input[name="casefile"][data-case-settings-reload="true"]');
  const caseInputInitial = caseInput === null ? '' : caseInput.value.trim();
  const caseComboboxList = document.getElementById('case-combobox-list');
  const caseComboboxToggle = document.getElementById('case-combobox-toggle');
  const caseComboboxOptions = caseComboboxList === null ? [] : Array.prototype.slice.call(caseComboboxList.querySelectorAll('li[data-case-option]'));
  const availableCases = caseComboboxOptions.map(function (item) { return item.getAttribute('data-case-option'); });
  const caseFormat = document.querySelector('select[name="case_format"]');
  const dtfInternalSection = document.querySelector('.dtf-internal-section');
  const datFormatHint = document.getElementById('dtf-dat-format-hint');
  // MATPOWER import conventions do not steer the CGMES importer: gray them
  // out (disable, keep in place) while a CGMES case is selected. Disabled
  // controls drop out of the submitted form, so the save simply keeps the
  // stored values instead of stale Web UI values.
  const updateImportConventionApplicability = function () {
    const isCgmes = caseFormat !== null && caseFormat.value === 'cgmes';
    const isPowsybl = caseFormat !== null && caseFormat.value === 'powsybl';
    // the MATPOWER conventions steer neither the CGMES nor the PowSyBl
    // importer: both read their own conventions from the delivery
    const isForeign = isCgmes || isPowsybl;
    document.querySelectorAll('[data-matpower-import-field]').forEach(function (el) {
      el.classList.toggle('disabled', isForeign);
      el.querySelectorAll('input, select').forEach(function (control) { control.disabled = isForeign; });
    });
    const importHint = document.querySelector('[data-import-conventions-hint]');
    if (importHint !== null) importHint.hidden = !isForeign;
    // the PowSyBl fields gate like the CGMES ones: enabled exactly when the
    // selected case is PowSyBl, grayed out (kept in place) otherwise
    document.querySelectorAll('[data-powsybl-import-field]').forEach(function (el) {
      el.classList.toggle('disabled', !isPowsybl);
      el.querySelectorAll('select, input[type="checkbox"], input[type="text"], input[type="number"]').forEach(function (control) { control.disabled = !isPowsybl; });
    });
    // Inverse gating for the CGMES start-values select: it only steers CGMES
    // runs, so it is enabled exactly when the selected case is CGMES and
    // grayed out (kept in place) otherwise.
    document.querySelectorAll('[data-cgmes-start-values-field]').forEach(function (el) {
      el.classList.toggle('disabled', !isCgmes);
      // Checkboxes in this group (require_boundary) gate like the select;
      // their hidden false-fallback inputs must stay enabled so the form
      // still submits an explicit value.
      el.querySelectorAll('select, input[type="checkbox"]').forEach(function (control) { control.disabled = !isCgmes; });
    });
    // "Short circuit" button gating only exists on pages that render the
    // button; on the Case page this is a no-op.
    const scButton = document.querySelector('[data-short-circuit-button]');
    if (scButton !== null) {
      const scDataMissing = scButton.getAttribute('data-sc-state') === 'missing-data';
      // a PowSyBl case qualifies as well: its generators are the sources
      scButton.disabled = !(isCgmes || isPowsybl) || scDataMissing;
    }
  };
  const updateDatCaseAssistance = function () {
    const effectiveValue = caseInput === null ? '' : caseInput.value.trim();
    const isDatCase = new RegExp('\\\\.dat\$', 'i').test(effectiveValue);
    // client-side CGMES markers mirror the server heuristic where the browser
    // can: explicit cgmes: alias input or a .zip delivery (directory paths
    // resolve server-side only)
    // an SCF time series is a zip as well; the server read the content of
    // the case the page was rendered for (data-format-hint), so that case
    // is no CGMES delivery whatever the extension says
    const isSeriesCase = caseInput !== null && caseInput.getAttribute('data-format-hint') === 'scf_series' && effectiveValue === caseInputInitial;
    const isCgmesCase = !isSeriesCase && (new RegExp('^cgmes:', 'i').test(effectiveValue) || new RegExp('\\\\.zip\$', 'i').test(effectiveValue));
    const isPowsyblCase = new RegExp('\\\\.(powsybl|xiidm)\$', 'i').test(effectiveValue);
    if (caseFormat !== null) {
      // Auto-set formats must fall BACK to auto when the typed case stops
      // matching, otherwise a CGMES selection sticks after switching to a
      // MATPOWER case. Only formats this automation set itself are
      // reverted; a manual choice stays untouched.
      if (isDatCase) {
        caseFormat.value = 'dtf_for001';
        caseFormat.dataset.autoFormat = 'dtf_for001';
      } else if (isCgmesCase) {
        caseFormat.value = 'cgmes';
        caseFormat.dataset.autoFormat = 'cgmes';
      } else if (isPowsyblCase) {
        caseFormat.value = 'powsybl';
        caseFormat.dataset.autoFormat = 'powsybl';
      } else if (caseFormat.dataset.autoFormat && caseFormat.value === caseFormat.dataset.autoFormat) {
        caseFormat.value = 'auto';
        delete caseFormat.dataset.autoFormat;
      }
    }
    if (dtfInternalSection !== null) {
      dtfInternalSection.classList.toggle('is-dat-selected', isDatCase);
      if (isDatCase) dtfInternalSection.open = true;
    }
    if (datFormatHint !== null) {
      datFormatHint.hidden = !isDatCase;
      datFormatHint.textContent = isDatCase ? '.DAT selected: using internal DTF diagnostics.' : '';
    }
    updateImportConventionApplicability();
  };
  if (caseFormat !== null) {
    caseFormat.addEventListener('change', function () {
      // a manual format choice overrides and clears the automation marker
      delete caseFormat.dataset.autoFormat;
      updateImportConventionApplicability();
    });
  }
  updateDatCaseAssistance();
  // bfcache restores (back-navigation from a result page) skip
  // DOMContentLoaded. Re-evaluate the case-dependent gating there too.
  window.addEventListener('pageshow', updateDatCaseAssistance);
  const hideCaseLoadingBanner = function () {
    const banner = document.getElementById('case-loading-banner');
    if (banner !== null) banner.hidden = true;
  };
  // A page restored from the back/forward cache keeps the DOM as it was when
  // the user navigated away, including the loading state. Clear it, or the
  // form looks (and on a stricter style would be) stuck after Back.
  window.addEventListener('pageshow', function () {
    document.querySelectorAll('.case-loading').forEach(function (el) { el.classList.remove('case-loading'); });
    hideCaseLoadingBanner();
  });
  const reloadWithCase = function (value) {
    // Selecting a case reloads the whole page from the server (its saved
    // settings have to be applied). On a large case directory that takes a
    // moment during which the visible fields still show the OLD case's
    // values and then jump, so say plainly that a reload is running instead
    // of letting the user watch settings change under their hands.
    const form = (caseInput !== null && caseInput.form !== null ? caseInput.form : null) || document.querySelector('main');
    if (form !== null) {
      form.classList.add('case-loading');
      // Safety net: if the navigation never happens (blocked, cancelled, or
      // the same page is restored from the bfcache), drop the dimming again
      // so the form never looks stuck.
      window.setTimeout(function () { form.classList.remove('case-loading'); hideCaseLoadingBanner(); }, 15000);
      let banner = document.getElementById('case-loading-banner');
      if (banner === null) {
        banner = document.createElement('div');
        banner.id = 'case-loading-banner';
        banner.className = 'alert info case-loading-banner';
        banner.setAttribute('role', 'status');
        banner.innerHTML = '<span class="submit-spinner" aria-hidden="true"></span> Loading case settings, please wait…';
        form.parentNode.insertBefore(banner, form);
      }
      banner.hidden = false;
    }
    const target = new URL('$(reload_path)', window.location.origin);
    target.searchParams.set('casefile', value);
    const configInput = document.querySelector('input[name="config_file"]');
    if (configInput !== null && configInput.value !== '') {
      target.searchParams.set('config_file', configInput.value);
    }
    window.location.href = target.pathname + target.search;
  };
  if (caseInput !== null) {
    // Editable combobox: the arrow (or ArrowDown, or clicking the field)
    // opens the full cached-case list like the former dropdown, typing
    // filters it. Picking a cached case reloads the page so its saved
    // settings prefill the controls; committing an unknown name/path with
    // Enter resolves it (download/copy into the case cache) without
    // starting a PowerFlow run.
    const setCaseListOpen = function (open) {
      if (caseComboboxList === null) return;
      caseComboboxList.hidden = !open;
      caseInput.setAttribute('aria-expanded', open ? 'true' : 'false');
    };
    const filterCaseList = function (filterText) {
      const needle = String(filterText).trim().toLowerCase();
      caseComboboxOptions.forEach(function (item) {
        item.hidden = needle !== '' && item.getAttribute('data-case-option').toLowerCase().indexOf(needle) === -1;
        item.classList.remove('active');
      });
    };
    const visibleCaseOptions = function () {
      return caseComboboxOptions.filter(function (item) { return !item.hidden; });
    };
    const moveCaseActive = function (step) {
      const visible = visibleCaseOptions();
      if (visible.length === 0) return;
      let index = visible.findIndex(function (item) { return item.classList.contains('active'); });
      index = index === -1 ? (step > 0 ? 0 : visible.length - 1) : (index + step + visible.length) % visible.length;
      caseComboboxOptions.forEach(function (item) { item.classList.remove('active'); });
      visible[index].classList.add('active');
      visible[index].scrollIntoView({ block: 'nearest' });
    };
    const chooseCaseOption = function (item) {
      const value = item.getAttribute('data-case-option');
      caseInput.value = value;
      setCaseListOpen(false);
      updateDatCaseAssistance();
      if (value !== caseInputInitial) reloadWithCase(value);
    };
    if (caseComboboxToggle !== null) {
      caseComboboxToggle.addEventListener('mousedown', function (event) {
        event.preventDefault();
        if (caseComboboxList !== null && caseComboboxList.hidden) {
          filterCaseList('');
          setCaseListOpen(true);
          caseInput.focus();
        } else {
          setCaseListOpen(false);
        }
      });
    }
    caseInput.addEventListener('click', function () {
      filterCaseList('');
      setCaseListOpen(true);
    });
    caseComboboxOptions.forEach(function (item) {
      item.addEventListener('mousedown', function (event) {
        if (event.button !== 0) return;
        event.preventDefault();
        chooseCaseOption(item);
      });
      // Right-click deletes the case file (with confirmation) from the case
      // cache directory without starting a PowerFlow run.
      item.addEventListener('contextmenu', function (event) {
        event.preventDefault();
        const value = item.getAttribute('data-case-option');
        if (!window.confirm('Delete case file "' + value + '" from the case directory?')) return;
        const deleteForm = document.createElement('form');
        deleteForm.method = 'post';
        deleteForm.action = '/powerflow/delete-case';
        const deleteField = document.createElement('input');
        deleteField.type = 'hidden';
        deleteField.name = 'casefile';
        deleteField.value = value;
        deleteForm.appendChild(deleteField);
        document.body.appendChild(deleteForm);
        deleteForm.submit();
      });
    });
    document.addEventListener('mousedown', function (event) {
      const combobox = document.querySelector('[data-case-combobox]');
      if (combobox !== null && !combobox.contains(event.target)) setCaseListOpen(false);
    });
    caseInput.addEventListener('input', function () {
      filterCaseList(caseInput.value);
      setCaseListOpen(true);
      updateDatCaseAssistance();
    });
    caseInput.addEventListener('change', updateDatCaseAssistance);
    caseInput.addEventListener('keydown', function (event) {
      if (event.key === 'ArrowDown' || event.key === 'ArrowUp') {
        event.preventDefault();
        if (caseComboboxList !== null && caseComboboxList.hidden) {
          // Opening the closed list always shows every cached case (like a
          // select); filtering only applies while actively typing.
          filterCaseList('');
          setCaseListOpen(true);
        }
        moveCaseActive(event.key === 'ArrowDown' ? 1 : -1);
        return;
      }
      if (event.key === 'Escape') {
        setCaseListOpen(false);
        return;
      }
      if (event.key !== 'Enter') return;
      event.preventDefault();
      const active = visibleCaseOptions().find(function (item) { return item.classList.contains('active'); });
      if (active !== undefined && caseComboboxList !== null && !caseComboboxList.hidden) {
        chooseCaseOption(active);
        return;
      }
      const value = caseInput.value.trim();
      if (value === '') return;
      setCaseListOpen(false);
      if (availableCases.indexOf(value) >= 0) {
        if (value !== caseInputInitial) reloadWithCase(value);
        return;
      }
      const resolveButton = document.getElementById('resolve-case-button');
      if (resolveButton === null || caseInput.form === null) return;
      if (typeof caseInput.form.requestSubmit === 'function') {
        caseInput.form.requestSubmit(resolveButton);
      } else {
        resolveButton.click();
      }
    });
  }
});
</script>"""
end

# --- adapter option fieldsets generated from options_type -----------------
#
# The SET of rendered fields per adapter comes from the adapter's option
# struct (options_type) intersected with the :adapter-scope specs, matched
# by the config-key tail; shared model.* fields are claimed by the FIRST
# section that lists them (dedupe), so one page never renders a field
# twice. The order and the wording live in the presentation table below,
# and load-time asserts pin presentation and derivation to each other: a
# new struct field with a spec cannot ship without a presentation entry,
# and a presentation entry cannot outlive its field.
# `prefix` is the configuration scope of the adapter ("cgmes_import.",
# "powsybl_import."): two adapters may share a field name (hvdc_mode lives
# in both the CGMES and the PowSyBl struct), so a spec under the adapter's
# own scope wins over the first spec with the same tail.
function _webui_adapter_struct_fields(adapter; prefix::AbstractString = "")::Vector{String}
  fields = String[]
  for fname in fieldnames(options_type(adapter))
    tail = String(fname)
    first_match = nothing
    scoped_match = nothing
    for spec in WEBUI_OPTION_SPECS
      spec.scope == :adapter || continue
      spec.config_key === nothing && continue
      String(last(split(spec.config_key, "."))) == tail || continue
      first_match === nothing && (first_match = spec.field)
      if !isempty(prefix) && startswith(spec.config_key, prefix)
        scoped_match = spec.field
        break
      end
    end
    chosen = scoped_match === nothing ? first_match : scoped_match
    chosen === nothing || push!(fields, chosen)
  end
  return fields
end

# presentation: label, tooltip, marker attributes, input extras, and (for
# the two CGMES selects) curated option labels; the strings are the ones
# the former hand-written fieldsets carried
const _WEBUI_ADAPTER_FIELD_PRESENTATION = Dict{String,NamedTuple}(
  "cgmes_start_values" => (label = "CGMES start values", title = "auto uses the delivery's own SvVoltage state when it carries one and falls back to the flat start otherwise; sv and flat force one of the two.", attrs = " data-cgmes-start-values-field", input_attrs = "", option_labels = Dict("auto" => "Automatic (SV state when available, default)", "sv" => "Imported SV state", "flat" => "Flat start")),
  "cgmes_require_boundary" => (label = "Require boundary set", title = "Fail the CGMES import when topology references stay unresolved (boundary set missing). Uncheck to import an incomplete delivery anyway.", attrs = " data-cgmes-start-values-field", input_attrs = "", option_labels = nothing),
  "cgmes_infer_base_voltages" => (label = "Infer missing base voltages", title = "Reconstruct missing nominal voltages from SV voltages and transformer ratings when the delivery has no BaseVoltage catalog. Pair with an unchecked boundary set.", attrs = " data-cgmes-start-values-field", input_attrs = "", option_labels = nothing),
  "cgmes_equivalent_injection_as_source" => (label = "Equivalent injections as source", title = "Import an EquivalentInjection on the SV angle reference node or on a boundary node as a voltage-regulating source at the SV voltage of its node, with the short-circuit power from its r/x; the one on the SV angle reference is the slack. Off, the injection stays as mapped.", attrs = " data-cgmes-start-values-field", input_attrs = "", option_labels = nothing),
  "cgmes_read_dynamics" => (label = "Read dynamic data (DY profile)", title = "Read the DY profile and give the machines their dynamic data (inertia, damping, rating, droop). No calculation reads it; off, the DY file is skipped.", attrs = " data-cgmes-start-values-field", input_attrs = "", option_labels = nothing),
  "cgmes_hvdc_mode" => (label = "HVDC converters", title = "HVDC converter model: fixed injections reproduce the delivery snapshot; a paired controller couples both converters of a link and makes the transfer steerable.", attrs = " data-cgmes-start-values-field", input_attrs = "", option_labels = Dict("injections" => "Fixed injections (Stage 0, default)", "paired_control" => "Paired controller (steerable link)")),
  "cgmes_area_source" => (label = "Bus areas", title = "Area of each bus for the multi-area estimation: the operator model of a CGM, the sub-region or region of the substation, or none.", attrs = " data-cgmes-start-values-field", input_attrs = "", option_labels = Dict("model_authority" => "Operator model (default)", "sub_geographical_region" => "Sub-region of the substation", "geographical_region" => "Region of the substation", "none" => "None")),
  "powsybl_import_hvdc_mode" => (label = "HVDC converters", title = "HVDC converter model of a PowSyBl network: fixed injections reproduce the OpenLoadFlow snapshot (rectifier draw and inverter delivery with the loss factors); a paired controller is not implemented yet and is rejected at import.", attrs = " data-powsybl-import-field", input_attrs = "", option_labels = Dict("fixed_injection" => "Fixed injections (default)", "paired_control" => "Paired controller (not implemented)")),
  "powsybl_import_remote_regulation" => (label = "Remote voltage regulation", title = "A generator that regulates another bus: remote attaches an outer-loop machine voltage control on the regulated bus (reproduces OpenLoadFlow), hold_local keeps it PV at its own bus with the target voltage, pq makes it a fixed injection.", attrs = " data-powsybl-import-field", input_attrs = "", option_labels = Dict("hold_local" => "Hold the target at the unit's own bus", "pq" => "Fixed P and Q", "remote" => "Outer-loop control of the regulated bus (default)")),
  "powsybl_import_multi_slack" => (label = "One slack per synchronous component", title = "Every synchronous component gets its own slack generator (the regulating unit with the largest max_p). Uncheck to leave the other components without a reference; they are then reported as islands without a reference.", attrs = " data-powsybl-import-field", input_attrs = "", option_labels = nothing),
  "powsybl_import_slack_ids" => (label = "Slack generator ids", title = "Generator ids that become the slack of their component, separated by semicolons; empty lets the largest max_p decide.", attrs = " data-powsybl-import-field", input_attrs = " placeholder=\"GEN1; GEN2\"", option_labels = nothing),
  "powsybl_import_base_mva" => (label = "System base MVA", title = "Per-unit base of the built network; PowSyBl files carry no base, so 100 MVA is the default.", attrs = " data-powsybl-import-field", input_attrs = " min=\"1\" step=\"1\"", option_labels = nothing),
  "matpower_import_auto_profile" => (label = "MATPOWER auto-profile", title = "", attrs = " data-matpower-import-field", input_attrs = "", option_labels = nothing),
  "matpower_import_ratio" => (label = "Transformer ratio convention", title = "", attrs = " data-matpower-import-field", input_attrs = "", option_labels = nothing),
  "matpower_import_shift_sign" => (label = "Phase-shift sign", title = "", attrs = " data-matpower-import-field", input_attrs = " step=\"2\" min=\"-1\" max=\"1\"", option_labels = nothing),
  "matpower_import_shift_unit" => (label = "Phase-shift unit", title = "", attrs = " data-matpower-import-field", input_attrs = "", option_labels = nothing),
  "matpower_import_bus_shunt_model" => (label = "Bus-shunt model", title = "", attrs = "", input_attrs = "", option_labels = nothing),
  "matpower_import_dcline_mode" => (label = "DC-line mode", title = "Model of active mpc.dcline rows: pf_injections adds two fixed terminal injections per row; paired_control also couples each pair as a steerable HVDC link.", attrs = " data-matpower-import-field", input_attrs = "", option_labels = nothing),
  "matpower_import_pv_voltage_source" => (label = "PV voltage source", title = "", attrs = " data-matpower-import-field", input_attrs = "", option_labels = nothing),
  "matpower_import_compare_voltage_reference" => (label = "Voltage reference comparison", title = "", attrs = " data-matpower-import-field", input_attrs = "", option_labels = nothing),
  "transformer_tap_changer_model" => (label = "Tap-changer model", title = "", attrs = " data-ac-only-field data-matpower-import-field", input_attrs = "", option_labels = nothing),
  "matpower_import_apply_bus_names" => (label = "Apply bus names", title = "Use the case file's mpc.bus_name entries as bus names in results and logs instead of numeric BUS_I ids. Requires a bus_name block matching the bus count.", attrs = " data-matpower-import-field", input_attrs = "", option_labels = nothing),
  "matpower_export_write_solution" => (label = "Export Solution", title = "", attrs = "", input_attrs = "", option_labels = nothing),
)

# The case formats a format-bound option is read by; a field not listed
# applies to every format. A page does not render a field whose list misses
# the format of the selected case (_webui_case_option_format), and its saved
# value stays in the case configuration file: the save only writes fields
# the form posts. Readers: matpower_import.* and model.auto_profile only on
# the MATPOWER import (acpflow/import_context.jl, matpower/converter.jl);
# model.bus_shunt_model in the MATPOWER, DTF and CGMES constructors (an SCF
# file records the model of each shunt); model.tap_changer_model in the
# MATPOWER and DTF builds; cgmes_import.* and powsybl_import.* in their own
# adapters; the DTF outage run fields only on the DTF branch of the run
# (api/run_api.jl); the QSTS mode of the Runs page only on an SCF time
# series (api/run_qsts_service.jl). matpower_export.write_solution and the MATPOWER export
# artifact act on every format. The system frequency renders for every
# format and is disabled where the format does not read it
# (frequency_applies of _webui_case_context).
const _WEBUI_FIELD_CASE_FORMATS = Dict{String,Vector{Symbol}}(
  "cgmes_start_values" => [:cgmes],
  "cgmes_require_boundary" => [:cgmes],
  "cgmes_infer_base_voltages" => [:cgmes],
  "cgmes_read_dynamics" => [:cgmes],
  "cgmes_equivalent_injection_as_source" => [:cgmes],
  "cgmes_hvdc_mode" => [:cgmes],
  "cgmes_area_source" => [:cgmes],
  "powsybl_import_hvdc_mode" => [:powsybl],
  "powsybl_import_remote_regulation" => [:powsybl],
  "powsybl_import_multi_slack" => [:powsybl],
  "powsybl_import_slack_ids" => [:powsybl],
  "powsybl_import_base_mva" => [:powsybl],
  "matpower_import_auto_profile" => [:matpower],
  "matpower_import_ratio" => [:matpower],
  "matpower_import_shift_sign" => [:matpower],
  "matpower_import_shift_unit" => [:matpower],
  "matpower_import_dcline_mode" => [:matpower],
  "matpower_import_pv_voltage_source" => [:matpower],
  "matpower_import_compare_voltage_reference" => [:matpower],
  "matpower_import_apply_bus_names" => [:matpower],
  "matpower_import_bus_shunt_model" => [:matpower, :dtf_for001, :cgmes],
  "transformer_tap_changer_model" => [:matpower, :dtf_for001],
  "qsts_mode_choice" => [:scf_series],
)

# the DTF outage run on the Runs page (request fields, not configuration):
# one section, shown or left out as a whole
const _WEBUI_DTF_OUTAGE_FIELDS = ["for002_reference_file", "dtf_outage_selection_mode", "dtf_outage_selection", "write_outage_artifacts", "write_outage_matpower_exports"]
for _f in _WEBUI_DTF_OUTAGE_FIELDS
  _WEBUI_FIELD_CASE_FORMATS[_f] = [:dtf_for001]
end

_webui_field_applies(field::AbstractString, option_format::Union{Nothing,Symbol})::Bool =
  option_format === nothing || option_format in get(_WEBUI_FIELD_CASE_FORMATS, String(field), [option_format])

# the line under a section that lost options to the case format, so nothing
# disappears without a word; data-hidden-options carries the count
function _webui_hidden_options_note(n::Integer; what::AbstractString = "this case format")::String
  n > 0 || return ""
  return string("<p class=\"field-hint span-2 hidden-options-note\" data-hidden-options=\"", n, "\">",
    n == 1 ? "1 option does not" : string(n, " options do not"), " apply to ", what, ".</p>")
end

# per-section field order (presentation) plus the extras that widen the
# form surface beyond the conversion struct: the auto-profile
# recommendation, the run-side comparison convention, the model default
# that both the MATPOWER and DTF structs consume, and the export
# convention; each is an :adapter-scope spec without a same-named struct
# field
const _WEBUI_ADAPTER_SECTIONS = (
  (adapter = CGMESAdapter(), key = :cgmes, prefix = "cgmes_import.", order = ("cgmes_start_values", "cgmes_require_boundary", "cgmes_infer_base_voltages", "cgmes_read_dynamics", "cgmes_equivalent_injection_as_source", "cgmes_hvdc_mode", "cgmes_area_source"), extras = ()),
  (adapter = PowsyblAdapter(), key = :powsybl, prefix = "powsybl_import.", order = ("powsybl_import_hvdc_mode", "powsybl_import_remote_regulation", "powsybl_import_multi_slack", "powsybl_import_slack_ids", "powsybl_import_base_mva"), extras = ()),
  (adapter = MatpowerAdapter(), key = :matpower, prefix = "matpower_import.", order = ("matpower_import_auto_profile", "matpower_import_ratio", "matpower_import_shift_sign", "matpower_import_shift_unit", "matpower_import_bus_shunt_model", "matpower_import_dcline_mode", "matpower_import_pv_voltage_source", "matpower_import_compare_voltage_reference", "transformer_tap_changer_model", "matpower_import_apply_bus_names", "matpower_export_write_solution"), extras = ("matpower_import_auto_profile", "matpower_import_bus_shunt_model", "matpower_import_compare_voltage_reference", "matpower_export_write_solution")),
  (adapter = DTFAdapter(), key = :dtf, prefix = "", order = (), extras = ()),
  (adapter = PGMAdapter(), key = :pgm, prefix = "", order = (), extras = ()),
)

# derivation-vs-presentation asserts: the ordered presentation of a section
# must equal (struct-derived minus fields claimed earlier) plus extras
let claimed = Set{String}()
  for sec in _WEBUI_ADAPTER_SECTIONS
    derived = [f for f in _webui_adapter_struct_fields(sec.adapter; prefix = sec.prefix) if !(f in claimed)]
    expected = union(Set(derived), Set(String.(collect(sec.extras))))
    got = Set(String.(collect(sec.order)))
    @assert got == expected "adapter section $(sec.key): presentation order $(sort(collect(got))) does not match derived+extras $(sort(collect(expected)))"
    union!(claimed, got)
    for f in sec.order
      @assert haskey(_WEBUI_ADAPTER_FIELD_PRESENTATION, f) "adapter field $(f) has no presentation entry"
    end
  end
end

# one generated field: reproduces the markup the hand-written fieldsets
# used (hidden-false checkbox pattern, _webui_select markup, help links)
function _webui_adapter_option_html(field::AbstractString, profile_values)::String
  spec = _webui_option_spec(field)
  pres = _WEBUI_ADAPTER_FIELD_PRESENTATION[String(field)]
  title_attr = isempty(pres.title) ? "" : " title=\"$(_webui_escape(pres.title))\""
  label = _webui_field_label(field, pres.label)
  if spec.control == :checkbox
    checked = _webui_checked(profile_values, field, _webui_option_default(field))
    return "<label class=\"check\"$(pres.attrs)$(title_attr)><input name=\"$(field)\" type=\"hidden\" value=\"false\"><input name=\"$(field)\" type=\"checkbox\" value=\"true\"$(checked)>$(label)</label>"
  elseif spec.control == :select
    selected = _webui_selected(profile_values, field, _webui_option_default(field))
    if pres.option_labels !== nothing
      opts = join(("<option value=\"$(v)\"$(String(selected) == String(v) ? " selected" : "")>$(_webui_escape(pres.option_labels[String(v)]))</option>" for v in spec.allowed_values), "")
      return "<label$(pres.attrs)$(title_attr)>$(label)<select name=\"$(field)\">$(opts)</select></label>"
    end
    return "<label$(pres.attrs)$(title_attr)>$(label)$(_webui_select(field, spec.allowed_values, selected))</label>"
  end
  value = _webui_input_value(profile_values, field, _webui_option_default(field))
  # a free text (an id list, a path) submits as it is typed; the String
  # spec parser strips it, an empty field keeps the configuration default
  input_type = spec.control == :text ? "text" : "number"
  return "<label$(pres.attrs)$(title_attr)>$(label)<input name=\"$(field)\" type=\"$(input_type)\"$(pres.input_attrs) value=\"$(_webui_escape(string(value)))\"></label>"
end

# the five fields of the experimental convention block and the standard
# reading they default to (the reading that passes the power-balance check
# on every case of the grid-bench study); the block counts as active when
# any value in the profile differs from it
const _WEBUI_MATPOWER_CONVENTION_FIELDS = ("matpower_import_auto_profile", "matpower_import_ratio", "matpower_import_shift_sign", "matpower_import_shift_unit", "matpower_import_bus_shunt_model")
const _WEBUI_MATPOWER_CONVENTIONS_HINT = "The standard MATPOWER reading (degrees, sign +1, ratio as stored, bus shunt as admittance) passes the independent power-balance check on every case of the study; change these only for a file you know to deviate. With the scan off and every value standard, nothing about conventions is logged."

function _webui_matpower_conventions_active(profile_values; fields = _WEBUI_MATPOWER_CONVENTION_FIELDS)::Bool
  for f in fields
    spec = _webui_option_spec(f)
    default = _webui_option_default(f)
    value = spec.control == :number ? _webui_input_value(profile_values, f, default) : _webui_selected(profile_values, f, default)
    string(value) == string(default) || return true
  end
  return false
end

"""
    _webui_adapter_options_html(key, profile_values; option_format = nothing) -> String

The generated option group of one adapter section: the field
set is derived from `options_type(adapter)` and the :adapter-scope specs,
the order and wording come from the presentation table, both pinned by
load-time asserts. Fields that do not apply to `option_format` (the
selected case's format, `nothing` for all) are left out, see
`_WEBUI_FIELD_CASE_FORMATS`; `_webui_adapter_hidden_count` counts them.
Returns "" for an adapter without form options (DTF, PGM) or without a
field for the format.
"""
function _webui_adapter_options_html(key::Symbol, profile_values; option_format::Union{Nothing,Symbol} = nothing)::String
  for sec in _WEBUI_ADAPTER_SECTIONS
    sec.key == key || continue
    order = [f for f in sec.order if _webui_field_applies(f, option_format)]
    isempty(order) && return ""
    # visibility follows the spec section: :basic
    # fields render directly, :expert fields fold into a nested details
    basics = [f for f in order if _webui_option_spec(f).section == :basic]
    experts = [f for f in order if _webui_option_spec(f).section == :expert && !(f in _WEBUI_MATPOWER_CONVENTION_FIELDS)]
    conventions = [f for f in order if f in _WEBUI_MATPOWER_CONVENTION_FIELDS]
    parts = String[_webui_adapter_option_html(f, profile_values) for f in basics]
    if !isempty(experts) || !isempty(conventions)
      # the experimental convention block (0.30.0): its fields default to
      # the standard MATPOWER reading; the Advanced details open by itself
      # when a case configuration (a sidecar) carries a non-standard value
      # or the scan, so an active experimental setting is never hidden
      active = _webui_matpower_conventions_active(profile_values; fields = conventions)
      # outside a MATPOWER case only the bus-shunt model is left in the block
      legend = option_format in (nothing, :matpower) ? "MATPOWER conventions (experimental)" : "Conventions (experimental)"
      block = isempty(conventions) ? "" : string(
        "<fieldset class=\"matpower-conventions-experimental\" title=\"", _webui_escape(_WEBUI_MATPOWER_CONVENTIONS_HINT), "\">",
        "<legend>", legend, "</legend>",
        join((_webui_adapter_option_html(f, profile_values) for f in conventions), "\n"), "</fieldset>")
      push!(parts, string("<details class=\"span-2 expert-section adapter-expert\"", active ? " open" : "", "><summary>Advanced</summary>",
        join((_webui_adapter_option_html(f, profile_values) for f in experts), "\n"), block, "</details>"))
    end
    return join(parts, "\n")
  end
  return ""
end

# the number of fields of an adapter section the case format leaves out
function _webui_adapter_hidden_count(key::Symbol, option_format::Union{Nothing,Symbol})::Int
  for sec in _WEBUI_ADAPTER_SECTIONS
    sec.key == key && return count(f -> !_webui_field_applies(f, option_format), sec.order)
  end
  return 0
end

# The system frequency select of the Case page: its own section, rendered
# for every case format. `applies` leaves it enabled (an SCF/PGM case with a
# line c1 in farad and no meta.f_nom, or no case). Otherwise it is disabled
# and holds one option: the file's frequency (`file_value`, an SCF file
# stating meta.f_nom) or "not used" (no capacitance in farad: MATPOWER,
# DTF, CGMES, PowSyBl, an SCF file without line c1 or in pu). A disabled
# select is not posted, and the case save drops the key for such a case
# (_webui_case_save_plan). The value comes from the form state, which takes
# an SCF file's meta.f_nom over the configuration (webui_form_state).
function _webui_system_frequency_html(profile_values; applies::Bool = true, file_value::Union{Nothing,Float64} = nothing)::String
  field = "model_nominal_frequency_hz"
  spec = _webui_option_spec(field)
  selected = file_value === nothing ? _webui_selected(profile_values, field, spec.default) : file_value
  label(v) = isinteger(v) ? string(round(Int, v), " Hz") : string(v, " Hz")
  opts = if file_value !== nothing
    _webui_option(file_value, string(label(file_value), " from the case file"), selected)
  elseif !applies
    sel = tryparse(Float64, _webui_form_string(selected))
    _webui_option(something(sel, spec.default), "not used", something(sel, spec.default))
  else
    values = collect(Any, spec.allowed_values)
    # a configuration may hold another frequency (59.5, say); it is listed,
    # or the browser would preselect 50 and post it
    sel = tryparse(Float64, _webui_form_string(selected))
    sel === nothing || any(v -> v == sel, values) || push!(values, sel)
    join((_webui_option(v, label(v), selected) for v in values), "")
  end
  stored = applies ? "" : field in get(profile_values, "_case_file_fields", String[]) ?
    " The case settings store a value for this key; it has no effect, and the next save of the case options removes it." : ""
  hint = file_value !== nothing ? "Taken from the case file (<code>meta.f_nom</code>), which wins over the key on import; the key is not saved for this case." : applies ?
    "Turns the <code>c1</code> of SCF and PGM lines into susceptance where the file states no frequency of its own. The short circuit does not depend on it." :
    "No line of this case gives a capacitance in farad (SCF/PGM <code>c1</code>); MATPOWER, DTF, CGMES and PowSyBl give line charging as susceptance. The key changes nothing here and is not saved for this case."
  return string(
    "<fieldset class=\"model-section\" data-model-section>",
    "<legend>Network model</legend>",
    "<label", applies ? "" : " class=\"disabled\"", ">", _webui_field_label(field, "System frequency"),
    "<select id=\"", field, "\" name=\"", field, "\"", applies ? "" : " disabled", ">", opts, "</select></label>",
    "<p class=\"field-hint span-2\">", hint, stored, "</p>",
    "</fieldset>")
end

"""
    render_case_page(; kwargs...) -> String

The Case page: choose or resolve a case (editable combobox with
right-click delete), upload case files, export the selected case (SCF or
plain PGM) and download it, and edit the per-case IMPORT options (input
format, CGMES import options, MATPOWER import conventions). Saving the
options writes them into the case configuration file next to the case; runs
pick them up through the configuration precedence (`resolve_config` for the
config keys, the request builder's form-block fallback for `case_format`),
not through the run POST.
"""
function render_case_page(;
  output_root::AbstractString = "results/powerflow_service",
  case_directory::Union{Nothing,AbstractString} = nothing,
  operation_log::AbstractString = webui_operation_log_path(output_root),
  error_message = nothing,
  application_root::AbstractString = _webui_application_root(),
  selected_casefile::AbstractString = "",
  selected_config_file::AbstractString = "",
  import_message::AbstractString = "",
  download_file::AbstractString = "",
  case_profile = nothing,
  submitted_form = nothing,
)::String
  ctx = _webui_case_context(; application_root, case_directory, selected_casefile, selected_config_file, case_profile, submitted_form, show_case_settings_notice = false)
  profile_values = ctx.profile_values
  effective_case_directory = ctx.effective_case_directory
  effective_case_value = ctx.effective_case_value
  case_format_value = ctx.case_format_value
  dat_case_assistance = ctx.dat_case_assistance
  # format-bound options the selected case does not read are not rendered
  # (_WEBUI_FIELD_CASE_FORMATS); each section says how many it left out
  fmt = ctx.option_format
  show_cgmes = _webui_field_applies("cgmes_start_values", fmt)
  show_powsybl = _webui_field_applies("powsybl_import_hvdc_mode", fmt)
  input_format_note = _webui_hidden_options_note(_webui_adapter_hidden_count(:cgmes, fmt) + _webui_adapter_hidden_count(:powsybl, fmt))
  import_conventions_note = _webui_hidden_options_note(_webui_adapter_hidden_count(:matpower, fmt))
  import_conventions_legend = fmt in (nothing, :matpower) ? "MATPOWER import conventions" : "Import conventions"
  error_html = _webui_error_alert_html(error_message)
  # a freshly exported file is offered right here: it was written next to the
  # case (where a run finds it), and this is the way back out to the browser
  download_html = isempty(strip(download_file)) ? "" :
                  " <a class=\"case-download-link\" href=\"/powerflow/case/download?case=$(_webui_urlencode(String(download_file)))\">Download $(_webui_escape(String(download_file)))</a>"
  import_html = isempty(strip(import_message)) && isempty(download_html) ? "" : "<div class=\"alert info case-import-result\" role=\"status\">$(_webui_escape(import_message))$(download_html)</div>"
  dtf_details_attrs = dat_case_assistance ? " class=\"span-2 dtf-internal-section is-dat-selected\" open" : " class=\"span-2 dtf-internal-section\""
  dat_hint_html = dat_case_assistance ? "<p id=\"dtf-dat-format-hint\" class=\"field-hint dat-format-hint span-2\" role=\"status\"><strong>.DAT selected:</strong> using internal DTF diagnostics.</p>" : "<p id=\"dtf-dat-format-hint\" class=\"field-hint dat-format-hint span-2\" role=\"status\" hidden></p>"
  case_options = join((begin
    has_settings = isfile(_webui_case_settings_path(output_root, casefile; case_directory = effective_case_directory))
    label = has_settings ? "$(casefile) ★" : casefile
    "<li role=\"option\" data-case-option=\"$(_webui_escape(casefile))\" title=\"Right-click to delete this case from the case directory\">$(_webui_escape(label))</li>"
  end for casefile in ctx.casefiles), "")
  case_input = "<span class=\"case-combobox\" data-case-combobox><input id=\"casefile\" name=\"casefile\" autocomplete=\"off\" spellcheck=\"false\" role=\"combobox\" aria-expanded=\"false\" aria-controls=\"case-combobox-list\" data-case-settings-reload=\"true\" value=\"$(_webui_escape(effective_case_value))\" placeholder=\"case14.m or /path/to/FOR001.DAT\" data-format-hint=\"$(ctx.format_hint)\"><button type=\"button\" id=\"case-combobox-toggle\" class=\"case-combobox-toggle\" aria-label=\"Show available cases\" tabindex=\"-1\">&#9662;</button><ul id=\"case-combobox-list\" class=\"case-combobox-list\" role=\"listbox\" hidden>$(case_options)</ul></span>"
  config_default = isempty(selected_config_file) ? DEFAULT_SPARLECTRA_CONFIG_PATH : selected_config_file
  info_menu = _webui_powerflow_info_menu(; output_root, config_file = config_default, case_directory = effective_case_directory, operation_log)
  import_form = """
<form id=\"case-import-form\" method=\"post\" action=\"/powerflow/import-cases\" enctype=\"multipart/form-data\" class=\"panel form-grid case-import-form\">
<label class=\"span-2\">$(_webui_field_label("casefiles", "Import case files"))$(_webui_file_input("casefiles"; accept = ".m,.M,.dat,.DAT,.zip,.ZIP,.json,.yaml,.xml,.XML,.xiidm,.XIIDM", multiple = true))</label>
<div class=\"actions span-2\"><button class=\"secondary-button\" type=\"submit\">Import case files</button></div>
</form>
"""
  # chooser + export live in ONE form: Enter in the combobox resolves via the
  # hidden resolve button, the export buttons post the same casefile value
  # through their formaction targets (unchanged endpoints)
  case_form = """
<form id=\"case-select-form\" method=\"post\" action=\"/powerflow/resolve-case\" class=\"panel form-grid case-select-form\">
<input type=\"hidden\" name=\"config_file\" value=\"$(_webui_escape(config_default))\">
<label class="span-2">$(_webui_field_label("casefile", "Case file"))$(case_input)<button type="submit" id="resolve-case-button" formaction="/powerflow/resolve-case" formmethod="post" formnovalidate hidden>Resolve case</button><small class="field-hint">Cases from <code>$(_webui_escape(effective_case_directory))</code>. Pick one from the list, or type a case name/path and press Enter to download it into the list.<br>MATPOWER: a case name such as <code>case118.m</code>. CGMES: <code>cgmes:</code> plus one of $(join(("<code>" * a * "</code>" for a in sort(collect(keys(CGMESImporter.CGMES_TESTSET_ALIASES)))), ", ")). Fetches the ENTSO-E test configuration including its boundary set.</small></label>
$(dat_hint_html)
<div class=\"actions case-export-actions\">$(_webui_help_link("webui.scf_export", "Case export")) <button type=\"submit\" class=\"secondary-button\" formaction=\"/powerflow/export-scf\" formmethod=\"post\" formnovalidate title=\"Write the selected case as an SCF file (.scf.json) into the case directory: a PGM dataset plus the sparlectra block (names, taps, measurements, options, diagram layout).\">Export as SCF case file</button><button type=\"submit\" class=\"secondary-button\" formaction=\"/powerflow/export-scf\" formmethod=\"post\" formnovalidate name=\"scf_strict_pgm\" value=\"true\" title=\"Write the plain PGM dataset (.pgm.json) for a PGM-only consumer: no sparlectra block, so names, slack roles, taps, measurements and options are lost.\">Export as plain PGM</button><a class=\"button secondary-button case-download-link\" href=\"/powerflow/case/download?case=$(_webui_urlencode(selected_casefile))\" title=\"Download the selected case file from the case directory. After an export, pick the .scf.json or .pgm.json in the selector to download it.\">Download selected case</a><a class=\"button secondary-button\" href=\"/powerflow/line-diagram?casefile=$(_webui_urlencode(selected_casefile))\" target=\"_blank\" title=\"Open the line diagram of the selected case in its own window (CGMES delivery with a DL profile, or SCF file with a layout block).\">Line diagram</a></div>
<div class=\"actions case-save-as-actions\" title=\"Save the current case, its settings and any bound measurement set under a new name - a copy, nothing switched live.\"><label for=\"save_as_name\">Save case as</label> <input type=\"text\" id=\"save_as_name\" name=\"save_as_name\" placeholder=\"new case name\" pattern=\"[^/\\\\]+\"> <label class=\"inline-check\"><input type=\"checkbox\" name=\"save_as_overwrite\" value=\"true\"> overwrite</label> <label class=\"inline-check\" title=\"Solve the case once and write the solved voltages into the copy as its start state.\"><input type=\"checkbox\" name=\"save_as_start_state\" value=\"true\"> start from the solved state</label> <button type=\"submit\" class=\"secondary-button\" formaction=\"/powerflow/case/save-as\" formmethod=\"post\" formnovalidate title=\"Write &lt;name&gt;.scf.json, &lt;name&gt;.config.yaml (saved settings plus unsaved changes) and any bound measurement set as copies, then select the new case.\">Save case as</button></div>
</form>
"""
  options_form = """
<form id=\"case-options-form\" method=\"post\" action=\"/powerflow/settings/save\" class=\"panel form-grid case-options-form\">
<input type=\"hidden\" name=\"casefile\" value=\"$(_webui_escape(effective_case_value))\">
<input type=\"hidden\" name=\"settings_target\" value=\"this_case\">
<input type=\"hidden\" name=\"return_to\" value=\"case\">
<p class=\"lede span-2\">Import options for this case. Saving writes them into the case configuration file next to the case; every run of this case uses them through the configuration precedence.</p>
$(ctx.case_format_notice)<details$(dtf_details_attrs)>
<summary>Input format</summary>
<fieldset>
<label>$(_webui_field_label("case_format", "Case input format"))<select name="case_format"><option value="auto"$(_webui_form_string(case_format_value) == "auto" ? " selected" : "")>Auto</option><option value="matpower"$(_webui_form_string(case_format_value) == "matpower" ? " selected" : "")>MATPOWER</option><option value="dtf_for001"$(_webui_form_string(case_format_value) == "dtf_for001" ? " selected" : "")>DTF diagnostics (experimental/internal)</option><option value="cgmes"$(_webui_form_string(case_format_value) == "cgmes" ? " selected" : "")>CGMES (ENTSO-E, folder or ZIP)</option><option value="scf"$(_webui_form_string(case_format_value) == "scf" ? " selected" : "")>Sparlectra Case Format (.scf.json)</option><option value="pgm"$(_webui_form_string(case_format_value) == "pgm" ? " selected" : "")>power-grid-model JSON (input.json)</option><option value="powsybl"$(_webui_form_string(case_format_value) == "powsybl" ? " selected" : "")>PowSyBl (IIDM file)</option></select></label>
<p class="field-help">SCF and power-grid-model JSON are read by the same importer; the <code>sparlectra</code> block is optional, so a plain power-grid-model dataset loads as well. <em>Auto</em> already resolves every <code>.json</code> to that reader, so these two entries only matter when the extension does not say it.</p>
$(_webui_adapter_options_html(:cgmes, profile_values; option_format = fmt))
$(_webui_adapter_options_html(:powsybl, profile_values; option_format = fmt))
$(show_powsybl ? "<p class=\"field-help\" data-powsybl-import-field>PowSyBl only: a <code>.xiidm</code> file is read as it is. <a href=\"/help/reference#webui_powsybl\" target=\"_blank\" rel=\"noopener noreferrer\">Help on PowSyBl IIDM files</a>.</p>" : "")
$(show_cgmes ? "<p class=\"field-help\" data-cgmes-start-values-field>CGMES only: <em>Flat start</em> lets the solver earn the solution itself; <em>Imported SV state</em> starts Newton-Raphson from the delivery's own SvVoltage solution (competing start-value machines are forced off). The SV comparison check (<code>sv_compare.csv</code>) runs either way.</p>" : "")
$(input_format_note)
</fieldset>
</details>
$(_webui_system_frequency_html(profile_values; applies = ctx.frequency_applies, file_value = ctx.case_frequency))
<fieldset class=\"import-section\" data-import-conventions-section>
<legend>$(import_conventions_legend)</legend>
<p class=\"field-hint span-2\" data-import-conventions-hint hidden>Not applicable to the selected CGMES or PowSyBl case: these options steer MATPOWER (and DTF) parsing only. The CGMES and PowSyBl importers read the delivery's own conventions; Export Solution stays available.</p>
$(_webui_adapter_options_html(:matpower, profile_values; option_format = fmt))
$(import_conventions_note)
</fieldset>
$(isempty(strip(effective_case_value)) ? "" : _webui_tap_exclusion_fieldset(_webui_tap_exclusion_table(effective_case_value, effective_case_directory, config_default)))
<div class=\"span-2 actions\"><button class=\"secondary-button\" type=\"submit\">Save case options</button></div>
</form>
"""
  content = """
$(_webui_feedback_modal_html([error_html, import_html]))<p class=\"lede\">Choose, import, export, and configure grid cases. Runs start on the <a href=\"/powerflow$(isempty(strip(effective_case_value)) ? "" : "?casefile=" * _webui_urlencode(effective_case_value))\">Runs page</a>.</p>
$(import_form)
$(case_form)
$(options_form)
$(_WEBUI_FEEDBACK_MODAL_SCRIPT)
$(_webui_case_chooser_script())
$(_WEBUI_INFO_MENU_SCRIPT)"""
  return _webui_layout("Case", content; header_info = info_menu)
end

"""
    _webui_settings_sections_html(; kwargs...) -> String

The solver, output, and expert option sections of the Settings page:
moved VERBATIM from the former run-page monolith. Values prefill
from the shared resolution chain (`profile_values`); the page's save
handler decides where they go (case configuration file or the general
YAML), the run POST no longer carries them.
"""
function _webui_settings_sections_html(; profile_values, config_default, profile_path::AbstractString, selected_casefile::AbstractString, selected_config_file::AbstractString)
  config_maintenance = """
  
<fieldset id="configuration-maintenance" class="config-maintenance">
<legend>$(_webui_field_label("config_maintenance", "Configuration maintenance"))</legend>
<div class="actions span-2"><a class="secondary-button" href="/powerflow/config/edit?config_file=$(_webui_urlencode(config_default))">Configuration Editor</a><button class="secondary-button" type="submit" formaction="/powerflow/config/check" formmethod="post">Check configuration</button><button class="secondary-button" type="submit" formaction="/powerflow/config/refresh" formmethod="post">Refresh configuration</button></div>
</fieldset>
"""
  return """
<label data-ac-only-field title=\"Convergence bound for the largest single bus mismatch, active and reactive alike. Physically tol times the case base: 1e-8 pu equals 1 W at a 100 MVA base.\">$(_webui_field_label("power_flow_tol", "Tolerance"))<span class=\"tolerance-field\"><input name=\"power_flow_tol\" type=\"text\" autocomplete=\"off\" spellcheck=\"false\" data-tolerance-input value=\"$(_webui_input_value(profile_values, "power_flow_tol", _webui_option_default("power_flow_tol")))\"><span class=\"tolerance-spin\"><button type=\"button\" class=\"tolerance-spin-up\" data-tolerance-direction=\"up\" aria-label=\"Increase tolerance exponent\">&#9650;</button><button type=\"button\" class=\"tolerance-spin-down\" data-tolerance-direction=\"down\" aria-label=\"Decrease tolerance exponent\">&#9660;</button></span></span></label><label data-ac-only-field class=\"tolerance-unit\" title=\"Unit of the tolerance value. MW states the bound physically, converted with the case base at run time (1 MW at 100 MVA is 1e-2 pu); pu is the classic form.\">$(_webui_field_label("power_flow_tol_unit", "Unit"))<select name=\"power_flow_tol_unit\"><option value=\"pu\"$(_webui_input_value(profile_values, "power_flow_tol_unit", _webui_option_default("power_flow_tol_unit")) == "MW" ? "" : " selected")>pu</option><option value=\"MW\"$(_webui_input_value(profile_values, "power_flow_tol_unit", _webui_option_default("power_flow_tol_unit")) == "MW" ? " selected" : "")>MW</option></select></label>
<label data-nr-only-field>$(_webui_field_label("power_flow_max_iter", "Maximum iterations"))<input name=\"power_flow_max_iter\" type=\"number\" min=\"1\" value=\"$(_webui_input_value(profile_values, "power_flow_max_iter", _webui_option_default("power_flow_max_iter")))\"></label>
<fieldset class=\"contingency-screening-options\">
<legend>N-1 contingency</legend>
<label>$(_webui_field_label("contingency_max_iter", "Outage max iterations"))<input name=\"contingency_max_iter\" type=\"number\" step=\"1\" min=\"1\" value=\"$(_webui_input_value(profile_values, "contingency_max_iter", _webui_option_default("contingency_max_iter")))\"></label>
<label>$(_webui_field_label("contingency_screening_mode", "Screening"))$(_webui_select("contingency_screening_mode", _webui_option_allowed_values("contingency_screening_mode"), _webui_selected(profile_values, "contingency_screening_mode", _webui_option_default("contingency_screening_mode"))))</label>
<label>$(_webui_field_label("contingency_screening_margin_pct", "Margin to a limit (percent)"))<input name=\"contingency_screening_margin_pct\" type=\"number\" step=\"any\" min=\"0\" value=\"$(_webui_input_value(profile_values, "contingency_screening_margin_pct", _webui_option_default("contingency_screening_margin_pct")))\"></label>
<label class=\"check span-2\"><input name=\"contingency_warm_active_set\" type=\"hidden\" value=\"false\"><input name=\"contingency_warm_active_set\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_warm_active_set", _webui_option_default("contingency_warm_active_set")))>$(_webui_field_label("contingency_warm_active_set", "Warm active set (start outages from the base case's PV/PQ state)"))</label>
<label class=\"check\"><input name=\"contingency_warm_cold_check\" type=\"hidden\" value=\"false\"><input name=\"contingency_warm_cold_check\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_warm_cold_check", _webui_option_default("contingency_warm_cold_check")))>$(_webui_field_label("contingency_warm_cold_check", "Cold check of tight outages"))</label>
<label>$(_webui_field_label("contingency_warm_cold_check_margin_pu", "Cold check margin (pu)"))<input name="contingency_warm_cold_check_margin_pu" type="number" step="any" min="0" value="$(_webui_input_value(profile_values, "contingency_warm_cold_check_margin_pu", _webui_option_default("contingency_warm_cold_check_margin_pu")))"></label>
<label class=\"check span-2\"><input name=\"contingency_events_enabled\" type=\"hidden\" value=\"false\"><input name=\"contingency_events_enabled\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_events_enabled", _webui_option_default("contingency_events_enabled")))>$(_webui_field_label("contingency_events_enabled", "Correlated events (SCF cases)"))</label>
<label class=\"check\"><input name=\"contingency_events_double_circuits\" type=\"hidden\" value=\"false\"><input name=\"contingency_events_double_circuits\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_events_double_circuits", _webui_option_default("contingency_events_double_circuits")))>$(_webui_field_label("contingency_events_double_circuits", "Double circuits"))</label>
<label class=\"check\"><input name=\"contingency_events_busbars\" type=\"hidden\" value=\"false\"><input name=\"contingency_events_busbars\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_events_busbars", _webui_option_default("contingency_events_busbars")))>$(_webui_field_label("contingency_events_busbars", "Busbar sections"))</label>
<label class=\"check\"><input name=\"contingency_events_substations\" type=\"hidden\" value=\"false\"><input name=\"contingency_events_substations\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_events_substations", _webui_option_default("contingency_events_substations")))>$(_webui_field_label("contingency_events_substations", "Whole stations"))</label>
<label class=\"check\"><input name=\"contingency_events_links\" type=\"hidden\" value=\"false\"><input name=\"contingency_events_links\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_events_links", _webui_option_default("contingency_events_links")))>$(_webui_field_label("contingency_events_links", "Couplers"))</label>
<label class=\"check\"><input name=\"contingency_events_name_groups\" type=\"hidden\" value=\"false\"><input name=\"contingency_events_name_groups\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_events_name_groups", _webui_option_default("contingency_events_name_groups")))>$(_webui_field_label("contingency_events_name_groups", "Name groups"))</label>
<label>$(_webui_field_label("contingency_events_max_members", "Event size limit"))<input name=\"contingency_events_max_members\" type=\"number\" step=\"1\" min=\"1\" value=\"$(_webui_input_value(profile_values, "contingency_events_max_members", _webui_option_default("contingency_events_max_members")))\"></label>
<label class=\"check span-2\"><input name=\"contingency_pairs_enabled\" type=\"hidden\" value=\"false\"><input name=\"contingency_pairs_enabled\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "contingency_pairs_enabled", _webui_option_default("contingency_pairs_enabled")))>$(_webui_field_label("contingency_pairs_enabled", "N-2 pairs (SCF cases)"))</label>
<label>$(_webui_field_label("contingency_pairs_rule", "Pair rule"))$(_webui_select("contingency_pairs_rule", _webui_option_allowed_values("contingency_pairs_rule"), _webui_selected(profile_values, "contingency_pairs_rule", _webui_option_default("contingency_pairs_rule"))))</label>
<label>$(_webui_field_label("contingency_pairs_max_pairs", "Pair limit"))<input name=\"contingency_pairs_max_pairs\" type=\"number\" step=\"1\" min=\"1\" value=\"$(_webui_input_value(profile_values, "contingency_pairs_max_pairs", _webui_option_default("contingency_pairs_max_pairs")))\"></label>
<p class=\"field-help\">N-1 and scenario runs only. <strong>Outage max iterations</strong> limits every outage solve; the base case keeps <strong>Maximum iterations</strong> above, so a smaller value here makes a long N-1 run faster. <code>flag</code> estimates every outage with one Woodbury-corrected Newton step on the base factorisation and solves in full only the outages whose estimate comes within the margin of a limit; <code>only</code> keeps the estimates. Off by default: a one-step estimate cannot see every outage class (a generator falling to PQ), so check the screened share on your network once before relying on it.</p>
</fieldset>
<fieldset class=\"distributed-slack-options\" data-nr-only-field>
<legend>Distributed slack</legend>
<label class=\"check span-2\"><input name=\"power_flow_distributed_slack_enabled\" type=\"hidden\" value=\"false\"><input name=\"power_flow_distributed_slack_enabled\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_distributed_slack_enabled", _webui_option_default("power_flow_distributed_slack_enabled")))>$(_webui_field_label("power_flow_distributed_slack_enabled", "Distribute active-power slack over participating generators"))</label>
<label>$(_webui_field_label("power_flow_distributed_slack_p_mode", "Participation mode"))$(_webui_select("power_flow_distributed_slack_p_mode", _webui_option_allowed_values("power_flow_distributed_slack_p_mode"), _webui_selected(profile_values, "power_flow_distributed_slack_p_mode", _webui_option_default("power_flow_distributed_slack_p_mode"))))</label>
<p class=\"field-help\">The REF bus keeps the angle reference; the island's P imbalance is absorbed by participating generators via one λ<sub>P</sub> per island. <code>imported</code> reads participation factors from the case data (MATPOWER <code>APF</code>, CGMES <code>normalPF</code>). Explicit weights are YAML-only (<code>power_flow.distributed_slack.weights</code>).</p>
</fieldset>
<label>$(_webui_field_label("performance_timing", "Performance timing"))$(_webui_select("performance_timing", _webui_option_allowed_values("performance_timing"), _webui_selected(profile_values, "performance_timing", _webui_option_default("performance_timing"))))</label>
<label class=\"detailed-csv-format\">$(_webui_field_label("detailed_result_csv_format", "CSV format (every CSV file of a run)"))$(_webui_select("detailed_result_csv_format", _webui_option_allowed_values("detailed_result_csv_format"), _webui_selected(profile_values, "detailed_result_csv_format", _webui_option_default("detailed_result_csv_format"))))</label>
<p class=\"field-help\">Delimiter and decimal separator of every CSV file the run writes (result tables, short circuit, state estimation, AC islands, contingencies); <code>excel_de</code> for a German Excel, <code>excel_us</code> for an English one, <code>technical</code> for comma and dot.</p>
<label class=\"check span-2 detailed-csv-options\"><input name=\"detailed_result_csv\" type=\"hidden\" value=\"false\"><input name=\"detailed_result_csv\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "detailed_result_csv", _webui_option_default("detailed_result_csv")))>$(_webui_field_label("detailed_result_csv", "Write bus/branch CSV files (bus_voltages_complex, branch_flows, bus_powers)"))</label>
<label class=\"check span-2\"><input name=\"export_cgmes\" type=\"hidden\" value=\"false\"><input name=\"export_cgmes\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "export_cgmes", _webui_option_default("export_cgmes")))>$(_webui_field_label("export_cgmes", "Export case as CGMES delivery (EQ+TP+SSH+SV, ZIP)"))</label>
<details class=\"span-2 expert-section\">
<summary>Advanced options</summary>
$(config_maintenance)
<fieldset class=\"step-control-expert\">
<legend>Step control &amp; solver</legend>
<label class=\"check\" data-ac-only-field title=\"Pick start-value, step-control and Q-limit strategy from the network, retrying with stronger strategies on non-convergence. Explicit options below always win.\"><input name=\"power_flow_mode\" type=\"hidden\" value=\"manual\"><input name=\"power_flow_mode\" type=\"checkbox\" value=\"auto\"$(_webui_selected(profile_values, "power_flow_mode", "manual") == "auto" ? " checked" : "")>$(_webui_field_label("power_flow_mode", "Auto mode (network-driven strategy)"))</label>
<details class=\"span-2 step-control-options\" data-step-control-group=\"autodamp\" data-ac-only-field>
<summary>Autodamping &amp; merit-function line search</summary>
<label class=\"check\"><input name=\"power_flow_autodamp\" type=\"hidden\" value=\"false\"><input name=\"power_flow_autodamp\" type=\"checkbox\" value=\"true\" data-autodamp-toggle$(_webui_checked(profile_values, "power_flow_autodamp", _webui_option_default("power_flow_autodamp")))>$(_webui_field_label("power_flow_autodamp", "Autodamping enabled"))</label>
<label>$(_webui_field_label("power_flow_autodamp_min", "Autodamping minimum"))<input name=\"power_flow_autodamp_min\" type=\"number\" step=\"any\" min=\"0\" max=\"1\" data-autodamp-field value=\"$(_webui_input_value(profile_values, "power_flow_autodamp_min", _webui_option_default("power_flow_autodamp_min")))\"></label>
<details class=\"span-2 merit-linesearch-options\">
<summary>Merit-function line search</summary>
<fieldset>
<label class=\"check span-2\"><input name=\"power_flow_merit_enabled\" type=\"hidden\" value=\"false\"><input name=\"power_flow_merit_enabled\" type=\"checkbox\" value=\"true\" data-merit-toggle$(_webui_checked(profile_values, "power_flow_merit_enabled", _webui_option_default("power_flow_merit_enabled")))>$(_webui_field_label("power_flow_merit_enabled", "Enable Armijo merit-function line search (requires Automatic damping)"))</label>
<label>$(_webui_field_label("power_flow_merit_armijo_c1", "Armijo sufficient-decrease constant"))<input name=\"power_flow_merit_armijo_c1\" type=\"number\" step=\"any\" min=\"0\" max=\"0.5\" data-merit-field value=\"$(_webui_input_value(profile_values, "power_flow_merit_armijo_c1", _webui_option_default("power_flow_merit_armijo_c1")))\"></label>
<label class=\"check\"><input name=\"power_flow_merit_fallback_max_mismatch\" type=\"hidden\" value=\"false\"><input name=\"power_flow_merit_fallback_max_mismatch\" type=\"checkbox\" value=\"true\" data-merit-field$(_webui_checked(profile_values, "power_flow_merit_fallback_max_mismatch", _webui_option_default("power_flow_merit_fallback_max_mismatch")))>$(_webui_field_label("power_flow_merit_fallback_max_mismatch", "Fall back to max-mismatch criterion when Armijo is not satisfied"))</label>
<p class=\"field-help span-2\">Residual scaling (<code>scale_p</code>/<code>scale_q</code>/<code>scale_v</code>) is YAML-only and not exposed here.</p>
</fieldset>
</details>
</details>
<details class=\"span-2 step-control-options\" data-step-control-group=\"trust_region\" data-ac-only-field>
<summary>Trust-region step control</summary>
<p class=\"field-help span-2\">Alternative to autodamping (scaled-Newton step control with merit-based step acceptance). Mutually exclusive with autodamping -- enabling one disables the other.</p>
<label class=\"check span-2\"><input name=\"power_flow_trust_region_enabled\" type=\"hidden\" value=\"false\"><input name=\"power_flow_trust_region_enabled\" type=\"checkbox\" value=\"true\" data-trust-region-toggle$(_webui_checked(profile_values, "power_flow_trust_region_enabled", _webui_option_default("power_flow_trust_region_enabled")))>$(_webui_field_label("power_flow_trust_region_enabled", "Enable trust-region step control"))</label>
<label>$(_webui_field_label("power_flow_trust_region_initial_radius", "Initial trust-region radius"))<input name=\"power_flow_trust_region_initial_radius\" type=\"number\" step=\"any\" min=\"0\" max=\"10\" data-trust-region-field value=\"$(_webui_input_value(profile_values, "power_flow_trust_region_initial_radius", _webui_option_default("power_flow_trust_region_initial_radius")))\"></label>
<label>$(_webui_field_label("power_flow_trust_region_eta_accept", "Acceptance ratio (eta)"))<input name=\"power_flow_trust_region_eta_accept\" type=\"number\" step=\"any\" min=\"0\" max=\"1\" data-trust-region-field value=\"$(_webui_input_value(profile_values, "power_flow_trust_region_eta_accept", _webui_option_default("power_flow_trust_region_eta_accept")))\"></label>
<label>$(_webui_field_label("power_flow_trust_region_step_mode", "Step mode"))$(_webui_select("power_flow_trust_region_step_mode", _webui_option_allowed_values("power_flow_trust_region_step_mode"), _webui_selected(profile_values, "power_flow_trust_region_step_mode", _webui_option_default("power_flow_trust_region_step_mode")), "data-trust-region-field"))</label>
<p class=\"field-help span-2\">Radius bounds and shrink/expand factors (<code>min_radius</code>/<code>max_radius</code>/<code>shrink_factor</code>/<code>expand_factor</code>/<code>expand_threshold</code>) are YAML-only and not exposed here.</p>
</details>
<details class=\"span-2 step-control-options\" data-ac-only-field>
<summary>Q-limit handling</summary>
<label class=\"check\"><input name=\"power_flow_qlimits_enabled\" type=\"hidden\" value=\"false\"><input name=\"power_flow_qlimits_enabled\" type=\"checkbox\" value=\"true\" data-qlimit-toggle$(_webui_checked(profile_values, "power_flow_qlimits_enabled", _webui_option_default("power_flow_qlimits_enabled")))>$(_webui_field_label("power_flow_qlimits_enabled", "Q-limit handling enabled"))</label>
<label data-nr-only-field>$(_webui_field_label("power_flow_qlimits_enforcement_mode", "Q-limit enforcement mode"))$(_webui_select("power_flow_qlimits_enforcement_mode", vcat(["off"], collect(_webui_option_allowed_values("power_flow_qlimits_enforcement_mode"))), _webui_qlimit_mode_selection(profile_values), "data-qlimit-mode"))</label>
<p class=\"field-help span-2\">\"off\" switches Q-limit handling off; it is the same thing as clearing the box above, offered here because a mode picked while the handling is off does nothing and looks like it does.</p>
$(_webui_qlimit_block_html(profile_values))
</details>
<details class="span-2 solver-mode-options" open>
<summary>$(_webui_field_label("power_flow_solver", "Solver"))</summary>
<label class="check"><input type="radio" name="power_flow_solver" value="rectangular" data-solver-radio$(_webui_form_string(_webui_selected(profile_values, "power_flow_solver", _webui_option_default("power_flow_solver"))) == "rectangular" ? " checked" : "")>AC (Newton-Raphson, rectangular)</label>
<p class="field-help field-indent">Starts by default from angles produced by a fast DC pre-pass (see <strong>Start angle mode</strong> below, default <code>dc</code>) and then iterates with Newton-Raphson -- this is not a standalone DC solution.</p>
<label class="check"><input type="radio" name="power_flow_solver" value="apslf" data-solver-radio$(_webui_form_string(_webui_selected(profile_values, "power_flow_solver", _webui_option_default("power_flow_solver"))) == "apslf" ? " checked" : "")>APSLF (AnalyticLoadFlow)</label>
<label class="check"><input type="radio" name="power_flow_solver" value="dc" data-solver-radio$(_webui_form_string(_webui_selected(profile_values, "power_flow_solver", _webui_option_default("power_flow_solver"))) == "dc" ? " checked" : "")>DC (linear screening model, replaces Newton-Raphson entirely)</label>
</details>
<fieldset id="apslf-solver-options" class="span-2 apslf-solver-options" data-apslf-solver-options>
<legend>APSLF solver options</legend>
<label class=\"field-indent\">$(_webui_field_label("power_flow_apslf_order", "Highest coefficient (order)"))<input name=\"power_flow_apslf_order\" type=\"number\" min=\"1\" value=\"$(_webui_input_value(profile_values, "power_flow_apslf_order", _webui_option_default("power_flow_apslf_order")))\"></label>
<label class=\"check field-indent\"><input name=\"power_flow_apslf_nr_polish\" type=\"hidden\" value=\"false\"><input name=\"power_flow_apslf_nr_polish\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_apslf_nr_polish", _webui_option_default("power_flow_apslf_nr_polish")))>$(_webui_field_label("power_flow_apslf_nr_polish", "NR polish"))</label>
<label class=\"check field-indent\"><input name=\"power_flow_apslf_convergence_radius\" type=\"hidden\" value=\"false\"><input name=\"power_flow_apslf_convergence_radius\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_apslf_convergence_radius", _webui_option_default("power_flow_apslf_convergence_radius")))>$(_webui_field_label("power_flow_apslf_convergence_radius", "Convergence radius"))</label>
<label class=\"field-indent\">$(_webui_field_label("power_flow_apslf_precision", "Precision"))$(_webui_select("power_flow_apslf_precision", _webui_option_allowed_values("power_flow_apslf_precision"), _webui_selected(profile_values, "power_flow_apslf_precision", _webui_option_default("power_flow_apslf_precision"))))</label>
<p class=\"field-help field-indent\">The convergence radius is the distance of the nearest Padé pole to the evaluation point; it is reported next to the Jacobian condition and costs about as much as the solve.</p>
</fieldset>
<details id="apslf-start-options" class="span-2 apslf-start-options" data-apslf-start-options data-ac-only-field>
<summary>Newton-Raphson start values</summary>
<label class=\"check\"><input name=\"power_flow_flatstart\" type=\"hidden\" value=\"false\"><input name=\"power_flow_flatstart\" type=\"checkbox\" value=\"true\" data-flatstart-toggle$(_webui_checked(profile_values, "power_flow_flatstart", _webui_option_default("power_flow_flatstart")))>$(_webui_field_label("power_flow_flatstart", "Flat start"))</label>
<p class=\"field-help\">Start every bus at the slack angle, PV and slack buses at their setpoints and PQ buses at the mean setpoint of their island, and ignore the imported start voltages; only three-winding star points start at the ratio of their stiffest winding. The run switches the start projection, the DC start values, the start angle and voltage modes and the ratio profile off (greyed) while it is set; the ratio profile stays off in the rescue and auto stages as well. A CGMES run starts flat as well unless its start values are set to sv on the Case page.</p>
<label class=\"check\" data-nr-only-field><input name=\"power_flow_rotate_behind_pst\" type=\"hidden\" value=\"false\"><input name=\"power_flow_rotate_behind_pst\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_rotate_behind_pst", _webui_option_default("power_flow_rotate_behind_pst")))>$(_webui_field_label("power_flow_rotate_behind_pst", "Flat start turned behind phase shifters"))</label>
<p class=\"field-help\">On a flat start, and on a stored start without angles, a bus that the slack reaches only across phase-shifting transformers starts at the slack angle plus the shifts of a path with the fewest shifters. A bus that a path without shifter reaches keeps the slack angle, since in a mesh the parallel path fixes its angle. Off (default): every bus starts at the slack angle.</p>
<label class=\"check\" data-nr-only-field data-ratio-profile-field><input name=\"power_flow_ratio_profile\" type=\"hidden\" value=\"false\"><input name=\"power_flow_ratio_profile\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_ratio_profile", _webui_option_default("power_flow_ratio_profile")))>$(_webui_field_label("power_flow_ratio_profile", "Ratio profile as a start candidate"))</label>
<p class=\"field-help\">A start projection candidate on a flat seed: the flat profile with each voltage level scaled by the transformer ratios on its path from the slack, kept when its mismatch is at least 10 percent lower. When it acts, it scales every PQ bus, not only three-winding star points. The flat start switches it off for the whole run. Without the flat start it acts only in the rescue ladder's alternate start (not with Start angle mode dc) and in the auto mode, so it is greyed in every other case.</p>
<label class=\"check\" data-nr-only-field><input name=\"power_flow_apslf_start_enabled\" type=\"hidden\" value=\"false\"><input name=\"power_flow_apslf_start_enabled\" type=\"checkbox\" value=\"true\" data-apslf-start-toggle$(_webui_checked(profile_values, "power_flow_apslf_start_enabled", _webui_option_default("power_flow_apslf_start_enabled")))>$(_webui_field_label("power_flow_apslf_start_enabled", "Use APSLF start values"))</label>
<label class=\"field-indent\">$(_webui_field_label("power_flow_apslf_start_order", "Highest coefficient (order)"))<input name=\"power_flow_apslf_start_order\" type=\"number\" min=\"1\" data-apslf-start-order value=\"$(_webui_input_value(profile_values, "power_flow_apslf_start_order", _webui_option_default("power_flow_apslf_start_order")))\"></label>
<label class=\"check\" data-nr-only-field data-flatstart-inactive-field><input name=\"power_flow_dc_seed_unconditional\" type=\"hidden\" value=\"false\"><input name=\"power_flow_dc_seed_unconditional\" type=\"checkbox\" value=\"true\" data-dc-seed-toggle$(_webui_checked(profile_values, "power_flow_dc_seed_unconditional", _webui_option_default("power_flow_dc_seed_unconditional")))>$(_webui_field_label("power_flow_dc_seed_unconditional", "Use DC start values"))</label>
</details>
<label data-nr-only-field>$(_webui_field_label("power_flow_wrong_branch_detection", "Wrong-branch detection"))$(_webui_select("power_flow_wrong_branch_detection", _webui_option_allowed_values("power_flow_wrong_branch_detection"), _webui_selected(profile_values, "power_flow_wrong_branch_detection", _webui_option_default("power_flow_wrong_branch_detection"))))</label>
<label data-nr-only-field data-dc-seed-inactive-field data-flatstart-inactive-field>$(_webui_field_label("power_flow_start_angle_mode", "Start angle mode"))$(_webui_select("power_flow_start_angle_mode", _webui_option_allowed_values("power_flow_start_angle_mode"), _webui_selected(profile_values, "power_flow_start_angle_mode", _webui_option_default("power_flow_start_angle_mode"))))</label>
<label data-nr-only-field data-dc-seed-inactive-field data-flatstart-inactive-field>$(_webui_field_label("power_flow_start_voltage_mode", "Start voltage mode"))$(_webui_select("power_flow_start_voltage_mode", _webui_option_allowed_values("power_flow_start_voltage_mode"), _webui_selected(profile_values, "power_flow_start_voltage_mode", _webui_option_default("power_flow_start_voltage_mode"))))</label>
<label>$(_webui_field_label("output_logfile_results", "Logfile output mode"))$(_webui_select("output_logfile_results", _webui_option_allowed_values("output_logfile_results"), _webui_selected(profile_values, "output_logfile_results", _webui_option_default("output_logfile_results"))))</label>
</fieldset>
<fieldset class=\"solver-backend-options\" data-nr-only-field>
<legend>Solver backend</legend>
<label>$(_webui_field_label("power_flow_linear_solver", "Linear solver backend"))$(_webui_select("power_flow_linear_solver", _webui_option_allowed_values("power_flow_linear_solver"), _webui_selected(profile_values, "power_flow_linear_solver", _webui_option_default("power_flow_linear_solver"))))</label>
<p class=\"field-help\">Sparse linear-algebra backend for the rectangular Newton step only (independent of the <strong>Solver</strong> choice above). <code>umfpack_reuse</code> (default) reuses the symbolic analysis across iterations via <code>lu!</code>; <code>umfpack</code> analyzes every iteration anew.</p>
<label class=\"check span-2\" data-nr-only-field><input name=\"power_flow_power_mode\" type=\"hidden\" value=\"false\"><input name=\"power_flow_power_mode\" type=\"checkbox\" value=\"true\" data-power-mode-toggle$(_webui_checked(profile_values, "power_flow_power_mode", _webui_option_default("power_flow_power_mode")))>$(_webui_field_label("power_flow_power_mode", "Power mode: keep Ybus, LU analysis and work arrays for repeated solves (single run: leave it off)"))</label>
<label data-nr-only-field>$(_webui_field_label("power_flow_power_mode_lu", "Power-mode LU"))$(_webui_power_mode_lu_select(profile_values))</label>
<p class=\"field-help\">Power mode keeps the Ybus, the LU analysis and the work arrays on the network between solves and runs the final diagnostics in a light form; the solution is the same. It pays off on repeated solves (N-1, scenarios); leave it off for a single run. The power-mode LU is greyed while power mode is off: <code>auto</code> (default) chooses once per network from KLU's symbolic flop estimate (KLU for small and medium networks, UMFPACK for very large ones); <code>klu</code> and <code>umfpack</code> fix it.</p>
<label class=\"check span-2\" data-nr-only-field><input name=\"power_flow_jacobian_reuse\" type=\"hidden\" value=\"false\"><input name=\"power_flow_jacobian_reuse\" type=\"checkbox\" value=\"true\" data-jacobian-reuse-toggle$(_webui_checked(profile_values, "power_flow_jacobian_reuse", _webui_option_default("power_flow_jacobian_reuse")))>$(_webui_field_label("power_flow_jacobian_reuse", "Dishonest Newton (reuse Jacobian factorisation)"))</label>
<label data-nr-only-field>$(_webui_field_label("power_flow_jacobian_reuse_min_reduction", "Minimum mismatch reduction per step"))<input name=\"power_flow_jacobian_reuse_min_reduction\" type=\"number\" step=\"any\" min=\"1\" data-jacobian-reuse-field value=\"$(_webui_input_value(profile_values, "power_flow_jacobian_reuse_min_reduction", _webui_option_default("power_flow_jacobian_reuse_min_reduction")))\"></label>
<label data-nr-only-field>$(_webui_field_label("power_flow_jacobian_reuse_max_steps", "Maximum reused steps in a row"))<input name=\"power_flow_jacobian_reuse_max_steps\" type=\"number\" step=\"1\" min=\"1\" data-jacobian-reuse-field value=\"$(_webui_input_value(profile_values, "power_flow_jacobian_reuse_max_steps", _webui_option_default("power_flow_jacobian_reuse_max_steps")))\"></label>
<p class=\"field-help span-2\" data-jacobian-reuse-umfpack-hint hidden>Jacobian reuse ignored: linear_solver umfpack keeps no factorisation; use umfpack_reuse or KLU.</p>
<p class=\"field-help\">Dishonest Newton solves the next step with the previous factorisation while the mismatch falls by the minimum reduction per step; it changes the iteration count, not the solution. It pays off most with power mode on large transmission cases; N-1 and scenario runs get slightly slower with it.</p>
<label data-nr-only-field>$(_webui_field_label("power_flow_jacobian_fixed_pattern", "Fixed Jacobian pattern"))$(_webui_select("power_flow_jacobian_fixed_pattern", _webui_option_allowed_values("power_flow_jacobian_fixed_pattern"), _webui_selected(profile_values, "power_flow_jacobian_fixed_pattern", _webui_option_default("power_flow_jacobian_fixed_pattern"))))</label>
<label data-nr-only-field>$(_webui_field_label("power_flow_jacobian_fixed_pattern_min_buses", "Fixed pattern from buses"))<input name=\"power_flow_jacobian_fixed_pattern_min_buses\" type=\"number\" step=\"1\" min=\"1\" value=\"$(_webui_input_value(profile_values, "power_flow_jacobian_fixed_pattern_min_buses", _webui_option_default("power_flow_jacobian_fixed_pattern_min_buses")))\"></label>
<p class=\"field-help span-2\">The Jacobian keeps the entries of both bus types, so a PV/PQ switch of the Q-limit handling keeps the LU analysis. Same solution. <code>auto</code> (default) uses it on a network or island of at least the given bus count, <code>true</code> always, <code>false</code> never. No effect with <code>umfpack</code>; KLU still analyses after a switch.</p>
<label>$(_webui_field_label("power_flow_compute_backend_mode", "Compute backend"))$(_webui_select("power_flow_compute_backend_mode", _webui_option_allowed_values("power_flow_compute_backend_mode"), _webui_selected(profile_values, "power_flow_compute_backend_mode", _webui_option_default("power_flow_compute_backend_mode"))))</label>
<label>$(_webui_field_label("power_flow_compute_backend_gpu_precision", "GPU precision"))$(_webui_select("power_flow_compute_backend_gpu_precision", _webui_option_allowed_values("power_flow_compute_backend_gpu_precision"), _webui_selected(profile_values, "power_flow_compute_backend_gpu_precision", _webui_option_default("power_flow_compute_backend_gpu_precision"))))</label>
<label class=\"check\"><input name=\"power_flow_compute_backend_gpu_fallback_to_cpu\" type=\"hidden\" value=\"false\"><input name=\"power_flow_compute_backend_gpu_fallback_to_cpu\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_compute_backend_gpu_fallback_to_cpu", _webui_option_default("power_flow_compute_backend_gpu_fallback_to_cpu")))>$(_webui_field_label("power_flow_compute_backend_gpu_fallback_to_cpu", "Fall back to CPU"))</label>
<label class=\"check\"><input name=\"power_flow_compute_backend_gpu_fast_mode\" type=\"hidden\" value=\"false\"><input name=\"power_flow_compute_backend_gpu_fast_mode\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_compute_backend_gpu_fast_mode", _webui_option_default("power_flow_compute_backend_gpu_fast_mode")))>$(_webui_field_label("power_flow_compute_backend_gpu_fast_mode", "GPU fast mode"))</label>
<p class=\"field-help span-2\" data-gpu-status>$(_webui_gpu_status_line())</p>
</fieldset>
<fieldset class=\"external-grid-options\">
<legend>External grid source</legend>
<label class=\"check span-2\"><input name=\"power_flow_external_grid_enabled\" type=\"hidden\" value=\"false\"><input name=\"power_flow_external_grid_enabled\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_external_grid_enabled", _webui_option_default("power_flow_external_grid_enabled")))>$(_webui_field_label("power_flow_external_grid_enabled", "Compute the marked slack as a non-ideal external-grid source"))</label>
<label>$(_webui_field_label("power_flow_external_grid_source", "Sk''/R-X source"))$(_webui_select("power_flow_external_grid_source", _webui_option_allowed_values("power_flow_external_grid_source"), _webui_selected(profile_values, "power_flow_external_grid_source", _webui_option_default("power_flow_external_grid_source"))))</label>
<label>$(_webui_field_label("power_flow_external_grid_sk_mva", "Short-circuit power Sk'' [MVA]"))<input name=\"power_flow_external_grid_sk_mva\" type=\"number\" step=\"any\" min=\"0\" value=\"$(_webui_input_value(profile_values, "power_flow_external_grid_sk_mva", _webui_option_default("power_flow_external_grid_sk_mva")))\"></label>
<label>$(_webui_field_label("power_flow_external_grid_rx", "R/X ratio"))<input name=\"power_flow_external_grid_rx\" type=\"number\" step=\"any\" min=\"0\" value=\"$(_webui_input_value(profile_values, "power_flow_external_grid_rx", _webui_option_default("power_flow_external_grid_rx")))\"></label>
<p class=\"field-help\">The reference voltage moves to a hidden internal bus behind the feeder impedance <code>z = Un²/Sk''</code>: the former slack bus becomes an ordinary bus whose voltage droops under load. <code>auto</code> prefers the Sk''/R-X values a CGMES delivery declares on the slack bus's <code>ExternalNetworkInjection</code> and falls back to the numbers above (MATPOWER/DTF cases carry no such data); <code>config</code> always uses the numbers above. Mutually exclusive with the distributed slack: both decide who covers the imbalance, and combined the source's import would be forced to zero.</p>
</fieldset>
$(isempty(profile_path) ? "" : "<fieldset class=\"saved-case-settings\">
<legend>Saved settings for this case</legend>
<p class=\"field-help\">This case has stored Web UI settings (<code>$(_webui_escape(basename(profile_path)))</code>). A run applies them on top of the configuration file for the keys they contain, including ones you may not expect, such as a stored solver choice; the form shows them only on request (link above). Resetting deletes the stored settings only; the case file itself is kept.</p>
<div class=\"actions\"><button type=\"submit\" class=\"secondary-button\" formaction=\"/powerflow/case-settings/reset\" formmethod=\"post\" formnovalidate>Reset saved settings for this case</button></div>
</fieldset>")
<fieldset class=\"startup-options\">
<legend>Startup</legend>
<p class=\"field-help\">Hidden compile runs at startup so the first real run (and the first <strong>Short circuit</strong> click) do not pay the compilation. Costs a few seconds once. Saved in the configuration file; takes effect at the <em>next</em> Web UI start.</p>
</fieldset>
<fieldset class=\"non-convergence-options\" data-nr-only-field>
<legend>Non-convergence handling</legend>
<label class=\"check span-2\"><input name=\"power_flow_rescue\" type=\"hidden\" value=\"false\"><input name=\"power_flow_rescue\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_rescue", _webui_option_default("power_flow_rescue")))>$(_webui_field_label("power_flow_rescue", "Rescue: retry a failed AC solve (alternate start, autodamp, DC-seeded start)"))</label>
<label class=\"check span-2\"><input name=\"runtime_parallel_enabled\" type=\"hidden\" value=\"false\"><input name=\"runtime_parallel_enabled\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "runtime_parallel_enabled", _webui_option_default("runtime_parallel_enabled")))>$(_webui_field_label("runtime_parallel_enabled", "Parallel execution: use Julia threads for independent work items (islands, sweeps, batches)"))</label>
<label>$(_webui_field_label("runtime_parallel_executor", "Batch executor"))$(_webui_select("runtime_parallel_executor", _webui_option_allowed_values("runtime_parallel_executor"), _webui_selected(profile_values, "runtime_parallel_executor", _webui_option_default("runtime_parallel_executor"))))</label>
<label class=\"check span-2\"><input name=\"power_flow_auto_slack\" type=\"hidden\" value=\"false\"><input name=\"power_flow_auto_slack\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_auto_slack", _webui_option_default("power_flow_auto_slack")))>$(_webui_field_label("power_flow_auto_slack", "Auto slack: promote a reference when the case registers none (islands always pick their own)"))</label>
<label class=\"check span-2\"><input name=\"power_flow_dc_fallback\" type=\"hidden\" value=\"false\"><input name=\"power_flow_dc_fallback\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_dc_fallback", _webui_option_default("power_flow_dc_fallback")))>$(_webui_field_label("power_flow_dc_fallback", "DC fallback: keep a standalone DC result when AC (and rescue) fail"))</label>
<p class=\"field-help\">The rescue ladder restarts from the original start state and logs the winning strategy. The DC fallback leaves angles and branch P flows (vm = 1 pu); the AC status honestly stays non-converged.</p>
</fieldset>
<fieldset class=\"start-current-iteration-options advanced-start-values\" data-nr-only-field>
<legend>Advanced start values</legend>
<label class=\"check span-2\"><input name=\"power_flow_start_current_iteration_enabled\" type=\"hidden\" value=\"false\"><input name=\"power_flow_start_current_iteration_enabled\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_start_current_iteration_enabled", _webui_option_default("power_flow_start_current_iteration_enabled")))>$(_webui_field_label("power_flow_start_current_iteration_enabled", "Enable current-iteration pre-solve"))</label>
<label>$(_webui_field_label("power_flow_start_current_iteration_max_iter", "Current-iteration max iterations"))<input name=\"power_flow_start_current_iteration_max_iter\" type=\"number\" min=\"1\" value=\"$(_webui_input_value(profile_values, "power_flow_start_current_iteration_max_iter", _webui_option_default("power_flow_start_current_iteration_max_iter")))\"></label>
<label>$(_webui_field_label("power_flow_start_current_iteration_tol", "Current-iteration tolerance"))<input name=\"power_flow_start_current_iteration_tol\" type=\"number\" step=\"any\" min=\"0\" value=\"$(_webui_input_value(profile_values, "power_flow_start_current_iteration_tol", _webui_option_default("power_flow_start_current_iteration_tol")))\"></label>
<label>$(_webui_field_label("power_flow_start_current_iteration_damping", "Current-iteration damping"))<input name=\"power_flow_start_current_iteration_damping\" type=\"number\" step=\"any\" min=\"0\" max=\"1\" value=\"$(_webui_input_value(profile_values, "power_flow_start_current_iteration_damping", _webui_option_default("power_flow_start_current_iteration_damping")))\"></label>
<label class=\"check\"><input name=\"power_flow_start_current_iteration_accept_only_if_improved\" type=\"hidden\" value=\"false\"><input name=\"power_flow_start_current_iteration_accept_only_if_improved\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_start_current_iteration_accept_only_if_improved", _webui_option_default("power_flow_start_current_iteration_accept_only_if_improved")))>$(_webui_field_label("power_flow_start_current_iteration_accept_only_if_improved", "Accept only if improved"))</label>
<label>$(_webui_field_label("power_flow_start_current_iteration_min_improvement_factor", "Minimum improvement factor"))<input name=\"power_flow_start_current_iteration_min_improvement_factor\" type=\"number\" step=\"any\" min=\"0\" value=\"$(_webui_input_value(profile_values, "power_flow_start_current_iteration_min_improvement_factor", _webui_option_default("power_flow_start_current_iteration_min_improvement_factor")))\"></label>
<label>$(_webui_field_label("power_flow_start_current_iteration_vm_min_pu", "Minimum voltage guard [pu]"))<input name=\"power_flow_start_current_iteration_vm_min_pu\" type=\"number\" step=\"any\" min=\"0\" value=\"$(_webui_input_value(profile_values, "power_flow_start_current_iteration_vm_min_pu", _webui_option_default("power_flow_start_current_iteration_vm_min_pu")))\"></label>
<label>$(_webui_field_label("power_flow_start_current_iteration_vm_max_pu", "Maximum voltage guard [pu]"))<input name=\"power_flow_start_current_iteration_vm_max_pu\" type=\"number\" step=\"any\" min=\"0\" value=\"$(_webui_input_value(profile_values, "power_flow_start_current_iteration_vm_max_pu", _webui_option_default("power_flow_start_current_iteration_vm_max_pu")))\"></label>
<label>$(_webui_field_label("power_flow_start_current_iteration_max_angle_step_deg", "Maximum angle-step guard [deg]"))<input name=\"power_flow_start_current_iteration_max_angle_step_deg\" type=\"number\" step=\"any\" min=\"0\" value=\"$(_webui_input_value(profile_values, "power_flow_start_current_iteration_max_angle_step_deg", _webui_option_default("power_flow_start_current_iteration_max_angle_step_deg")))\"></label>
<label class=\"check\"><input name=\"power_flow_start_current_iteration_only_for_large_cases\" type=\"hidden\" value=\"false\"><input name=\"power_flow_start_current_iteration_only_for_large_cases\" type=\"checkbox\" value=\"true\"$(_webui_checked(profile_values, "power_flow_start_current_iteration_only_for_large_cases", _webui_option_default("power_flow_start_current_iteration_only_for_large_cases")))>$(_webui_field_label("power_flow_start_current_iteration_only_for_large_cases", "Only for large cases"))</label>
</fieldset>
<fieldset class=\"experimental-options$(_webui_experimental_enabled(profile_values) ? "" : " disabled")\" data-nr-only-field>
<legend>Experimental</legend>
<label class=\"check span-2\"><input type=\"checkbox\" data-experimental-toggle$(_webui_experimental_enabled(profile_values) ? " checked" : "")>Enable experimental settings</label>
<label>$(_webui_field_label("power_flow_newton_update", "Newton update"))$(_webui_experimental_select(profile_values))</label>
<p class=\"field-help\">How a Newton step is applied to the bus voltages. <code>polar</code> (the default since 0.30.0) applies it as magnitude and angle, MATPOWER's update, which keeps the magnitudes in range on the large rotations of a flat start; <code>rectangular</code> adds the step to the complex voltage, the update up to 0.20.5, kept here for comparisons. While the block is greyed out its control is not submitted, so the configured default applies.</p>
</fieldset>
<label class=\"check span-2\"><input name=\"ignore_webui_settings\" type=\"hidden\" value=\"false\"><input name=\"ignore_webui_settings\" type=\"checkbox\" value=\"true\">$(_webui_field_label("ignore_webui_settings", "Ignore Web UI settings and use configuration defaults"))</label>
</details>
"""
end

# the settings-page script: the CSV language default, the solver and
# step-control toggle machinery, and the tolerance spinner, moved verbatim
# from the run monolith (their controls all render here now)
function _webui_settings_script()::String
  return """
<script>
document.addEventListener('DOMContentLoaded', function () {
  const solverRadios = document.querySelectorAll('input[data-solver-radio]');
  const apslfSolverOptions = document.querySelector('[data-apslf-solver-options]');
  const apslfStartOptions = document.querySelector('[data-apslf-start-options]');
  const getSolverMode = function () {
    let value = 'rectangular';
    solverRadios.forEach(function (radio) { if (radio.checked) value = radio.value; });
    return value;
  };
  const isDcMode = function () { return getSolverMode() === 'dc'; };
  const isApslfMode = function () { return getSolverMode() === 'apslf'; };
  // Gray out (disable, but keep visible/in place) a field group that does not apply
  // to the currently selected solver, instead of hiding it: mutually exclusive
  // solver options stay where the user last saw them rather than jumping around.
  // The solver radios are never disabled, whatever container they sit in: a
  // disabled control is dropped from the POST, so a save made while DC was
  // selected kept the previously saved solver (and a case saved on DC could
  // not be switched back). The fieldset around them carried
  // data-ac-only-field until 0.32.1 and grayed the choice itself.
  const setSolverGroupInactive = function (container, inactive) {
    if (container === null) return;
    container.classList.toggle('disabled', inactive);
    const controls = container.matches('input, select') ? [container] : container.querySelectorAll('input, select');
    controls.forEach(function (control) {
      if (control.hasAttribute('data-solver-radio')) return;
      control.disabled = inactive;
    });
  };
  const updateSolverOptions = function () {
    const dc = isDcMode();
    const apslf = isApslfMode();
    setSolverGroupInactive(apslfSolverOptions, dc || !apslf);
    setSolverGroupInactive(apslfStartOptions, dc || apslf);
  };
  const apslfStartToggle = document.querySelector('input[data-apslf-start-toggle]');
  const apslfStartOrderInput = document.querySelector('input[data-apslf-start-order]');
  const dcSeedToggle = document.querySelector('input[data-dc-seed-toggle]');
  const flatstartToggle = document.querySelector('input[data-flatstart-toggle]');
  const isFlatstartOn = function () { return flatstartToggle !== null && flatstartToggle.checked; };
  // The flat start greys the two start-mode controls and the DC start values
  // in place (the run switches them off while the flat start is on, see
  // _flatstart_profile_config); their values stay as they are (a greyed
  // control is not posted, so a save keeps the stored value). The
  // current-iteration and APSLF starts follow their own keys and are not
  // greyed. The ratio-profile candidate is greyed wherever it cannot act: a
  // flat-start run switches it off for the whole run, rescue and auto stages
  // included (_flatstart_profile_config). Without the flat start only two
  // paths run the projection from a flat profile: the rescue ladder's
  // alternate start, where a DC start angle mode keeps precedence over the
  // candidate, and the auto mode. Greyed, it is not posted and a save keeps
  // the stored value.
  const rescueToggle = document.querySelector('input[name="power_flow_rescue"][type="checkbox"]');
  const autoModeToggle = document.querySelector('input[name="power_flow_mode"][type="checkbox"]');
  const angleModeSelect = document.querySelector('select[name="power_flow_start_angle_mode"]');
  const isRatioProfileInactive = function () {
    if (isFlatstartOn()) return true;
    const autoOn = autoModeToggle !== null && autoModeToggle.checked;
    const rescueOn = rescueToggle !== null && rescueToggle.checked;
    const dcAngles = angleModeSelect !== null && angleModeSelect.value === 'dc';
    return !(autoOn || (rescueOn && !dcAngles));
  };
  const updateApslfStartOrder = function () {
    if (apslfStartOrderInput !== null) apslfStartOrderInput.disabled = apslfStartToggle !== null && !apslfStartToggle.checked;
  };
  // "Use APSLF start values" and "Use DC start values" are two mutually exclusive
  // start-value sources for the same rectangular NR solve (the underlying
  // configuration rejects setting both at once) -- checking one unchecks the other,
  // mirroring the existing autodamp/trust-region exclusivity pattern below.
  const updateStartValueSource = function (changedToggle) {
    if (changedToggle === 'dc_seed' && dcSeedToggle !== null && dcSeedToggle.checked && apslfStartToggle !== null && apslfStartToggle.checked) {
      apslfStartToggle.checked = false;
    } else if (changedToggle === 'apslf_start' && apslfStartToggle !== null && apslfStartToggle.checked && dcSeedToggle !== null && dcSeedToggle.checked) {
      dcSeedToggle.checked = false;
    }
    updateApslfStartOrder();
    updateStepControlOptions();
  };
  if (apslfStartToggle !== null) {
    updateApslfStartOrder();
    apslfStartToggle.addEventListener('change', function () { updateStartValueSource('apslf_start'); });
  }
  if (dcSeedToggle !== null) {
    dcSeedToggle.addEventListener('change', function () { updateStartValueSource('dc_seed'); });
  }
  if (flatstartToggle !== null) {
    flatstartToggle.addEventListener('change', function () { updateStepControlOptions('flatstart'); });
  }
  if (rescueToggle !== null) {
    rescueToggle.addEventListener('change', function () { updateStepControlOptions(); });
  }
  if (autoModeToggle !== null) {
    autoModeToggle.addEventListener('change', function () { updateStepControlOptions(); });
  }
  if (angleModeSelect !== null) {
    angleModeSelect.addEventListener('change', function () { updateStepControlOptions(); });
  }
  const autodampToggle = document.querySelector('input[data-autodamp-toggle]');
  const trustRegionToggle = document.querySelector('input[data-trust-region-toggle]');
  const meritToggle = document.querySelector('input[data-merit-toggle]');
  const autodampFields = document.querySelectorAll('[data-autodamp-field]');
  const meritFields = document.querySelectorAll('[data-merit-field]');
  const trustRegionFields = document.querySelectorAll('[data-trust-region-field]');
  const autodampGroup = document.querySelector('[data-step-control-group="autodamp"]');
  const trustRegionGroup = document.querySelector('[data-step-control-group="trust_region"]');
  const nrOnlyFields = document.querySelectorAll('[data-nr-only-field]');
  // Experimental block: greyed out until the opt-in checkbox is ticked. A
  // disabled control is not submitted, so the configured default applies
  // while the block is greyed. The toggle itself has no name and is never
  // submitted. Runs after the NR-only pass because that pass re-enables
  // every control of the fieldset when the solver switches back to NR.
  const experimentalToggle = document.querySelector('input[data-experimental-toggle]');
  const experimentalFields = document.querySelectorAll('[data-experimental-field]');
  const experimentalGroup = document.querySelector('.experimental-options');
  const updateExperimentalOptions = function () {
    const on = experimentalToggle !== null && experimentalToggle.checked && !experimentalToggle.disabled;
    experimentalFields.forEach(function (field) { field.disabled = !on; });
    if (experimentalGroup !== null) {
      experimentalGroup.classList.toggle('disabled', !on);
    }
  };
  let updatingStepControl = false;
  const updateStepControlOptions = function (changedToggle) {
    if (updatingStepControl) return;
    updatingStepControl = true;
    if (changedToggle === 'trust_region' && trustRegionToggle !== null && trustRegionToggle.checked && autodampToggle !== null && autodampToggle.checked) {
      autodampToggle.checked = false;
    } else if (changedToggle === 'autodamp' && autodampToggle !== null && autodampToggle.checked && trustRegionToggle !== null && trustRegionToggle.checked) {
      trustRegionToggle.checked = false;
    }
    const dc = isDcMode();
    const apslf = isApslfMode();
    const hideNrOnly = apslf || dc;
    const autodampOn = !hideNrOnly && autodampToggle !== null && autodampToggle.checked;
    const trustRegionOn = !hideNrOnly && trustRegionToggle !== null && trustRegionToggle.checked;
    autodampFields.forEach(function (field) { field.disabled = !autodampOn; });
    if (meritToggle !== null) {
      meritToggle.disabled = !autodampOn;
      if (!autodampOn && meritToggle.checked) meritToggle.checked = false;
    }
    const meritOn = autodampOn && meritToggle !== null && meritToggle.checked;
    meritFields.forEach(function (field) { field.disabled = !meritOn; });
    trustRegionFields.forEach(function (field) { field.disabled = !trustRegionOn; });
    if (autodampGroup !== null) {
      autodampGroup.classList.toggle('disabled', !autodampOn);
    }
    if (trustRegionGroup !== null) {
      trustRegionGroup.classList.toggle('disabled', !trustRegionOn);
    }
    const dcSeedActive = dcSeedToggle !== null && dcSeedToggle.checked;
    const flatstartActive = isFlatstartOn();
    const ratioProfileInactive = isRatioProfileInactive();
    nrOnlyFields.forEach(function (container) {
      const dcSeedMakesInactive = dcSeedActive && container.hasAttribute('data-dc-seed-inactive-field');
      const flatstartMakesInactive = flatstartActive && container.hasAttribute('data-flatstart-inactive-field');
      const ratioProfileOff = ratioProfileInactive && container.hasAttribute('data-ratio-profile-field');
      setSolverGroupInactive(container, hideNrOnly || dcSeedMakesInactive || flatstartMakesInactive || ratioProfileOff);
    });
    updateExperimentalOptions();
    updateJacobianReuseOptions();
    updatePowerModeOptions();
    updatingStepControl = false;
  };
  if (experimentalToggle !== null) {
    updateExperimentalOptions();
    experimentalToggle.addEventListener('change', updateExperimentalOptions);
  }
  // Dishonest Newton: its two numeric fields are greyed while the checkbox
  // is off (a disabled field is not submitted, the configured value
  // applies); the hint shows when the selected linear solver keeps no
  // factorisation. Independent of power mode.
  const jacobianReuseToggle = document.querySelector('input[data-jacobian-reuse-toggle]');
  const jacobianReuseFields = document.querySelectorAll('[data-jacobian-reuse-field]');
  const jacobianReuseHint = document.querySelector('[data-jacobian-reuse-umfpack-hint]');
  const linearSolverSelect = document.querySelector('select[name="power_flow_linear_solver"]');
  const updateJacobianReuseOptions = function () {
    if (jacobianReuseToggle === null) return;
    const on = jacobianReuseToggle.checked && !jacobianReuseToggle.disabled;
    jacobianReuseFields.forEach(function (field) { field.disabled = !on; });
    if (jacobianReuseHint !== null) {
      jacobianReuseHint.hidden = !(on && linearSolverSelect !== null && linearSolverSelect.value === 'umfpack');
    }
  };
  if (jacobianReuseToggle !== null) {
    updateJacobianReuseOptions();
    jacobianReuseToggle.addEventListener('change', updateJacobianReuseOptions);
    if (linearSolverSelect !== null) linearSolverSelect.addEventListener('change', updateJacobianReuseOptions);
  }
  // Power-mode LU: greyed while power mode is off (a disabled select is not
  // submitted, the configured value applies)
  const powerModeToggle = document.querySelector('input[data-power-mode-toggle]');
  const powerModeFields = document.querySelectorAll('[data-power-mode-field]');
  const updatePowerModeOptions = function () {
    if (powerModeToggle === null) return;
    const on = powerModeToggle.checked && !powerModeToggle.disabled;
    powerModeFields.forEach(function (field) { field.disabled = !on; });
  };
  if (powerModeToggle !== null) {
    updatePowerModeOptions();
    powerModeToggle.addEventListener('change', updatePowerModeOptions);
  }
  if (autodampToggle !== null) {
    updateStepControlOptions();
    autodampToggle.addEventListener('change', function () { updateStepControlOptions('autodamp'); });
  }
  if (trustRegionToggle !== null) {
    trustRegionToggle.addEventListener('change', function () { updateStepControlOptions('trust_region'); });
  }
  if (meritToggle !== null) {
    meritToggle.addEventListener('change', function () { updateStepControlOptions('merit'); });
  }
  const acOnlyFields = document.querySelectorAll('[data-ac-only-field]');
  const updateSolverMode = function () {
    const dc = isDcMode();
    acOnlyFields.forEach(function (container) { setSolverGroupInactive(container, dc); });
    updateSolverOptions();
    updateStepControlOptions();
  };
  if (solverRadios.length > 0) {
    updateSolverMode();
    solverRadios.forEach(function (radio) { radio.addEventListener('change', updateSolverMode); });
  }
  const parseToleranceParts = function (valueText) {
    const trimmed = String(valueText).trim();
    if (trimmed === '') return null;
    const lower = trimmed.toLowerCase();
    const eIndex = lower.indexOf('e');
    const mantissaText = eIndex === -1 ? trimmed : trimmed.slice(0, eIndex);
    const exponentText = eIndex === -1 ? '0' : trimmed.slice(eIndex + 1);
    const rawMantissa = Number(mantissaText);
    const rawExponent = Number(exponentText);
    if (!Number.isFinite(rawMantissa) || rawMantissa <= 0 || !Number.isFinite(rawExponent)) return null;
    if (eIndex === -1) {
      const exponent = Math.floor(Math.log10(rawMantissa));
      return {mantissa: rawMantissa / Math.pow(10, exponent), exponent: exponent};
    }
    return {mantissa: rawMantissa, exponent: rawExponent};
  };
  const formatToleranceParts = function (mantissa, exponent) {
    const rounded = Number(mantissa.toPrecision(12));
    return String(rounded) + 'e' + String(exponent);
  };
  // every field entered in scientific notation (the tolerance, the per-unit
  // values of the Q-limit block): the arrows and the arrow keys step the
  // exponent of THEIR field
  const stepSciInput = function (input, direction) {
    if (input.disabled) return;
    const parts = parseToleranceParts(input.value) || {mantissa: 1, exponent: input.name === 'power_flow_tol' ? -8 : -4};
    input.value = formatToleranceParts(parts.mantissa, parts.exponent + direction);
    input.dispatchEvent(new Event('change', {bubbles: true}));
  };
  document.querySelectorAll('.tolerance-field').forEach(function (box) {
    const input = box.querySelector('input[data-tolerance-input]');
    if (input === null) return;
    input.addEventListener('keydown', function (event) {
      if (event.key === 'ArrowUp') {
        event.preventDefault();
        stepSciInput(input, 1);
      } else if (event.key === 'ArrowDown') {
        event.preventDefault();
        stepSciInput(input, -1);
      }
    });
    box.querySelectorAll('.tolerance-spin button[data-tolerance-direction]').forEach(function (button) {
      button.addEventListener('click', function () {
        stepSciInput(input, button.dataset.toleranceDirection === 'up' ? 1 : -1);
        input.focus();
      });
    });
  });
  // Q-limit block: everything off while the handling is off (checkbox or
  // mode "off"); in the classic modes the fields they do not read; the
  // range rules while the narrow-range guard is off. Greyed in place, the
  // values stay and return when the switch does
  const qlimitToggle = document.querySelector('input[data-qlimit-toggle]');
  const qlimitMode = document.querySelector('select[data-qlimit-mode]');
  const qlimitGuardToggle = document.querySelector('input[type="checkbox"][data-qlimit-guard-toggle]');
  const updateQlimitFields = function () {
    const mode = qlimitMode === null ? 'active_set' : qlimitMode.value;
    const on = (qlimitToggle === null || qlimitToggle.checked) && mode !== 'off';
    const classic = mode === 'classic_simultaneous' || mode === 'classic_one_at_a_time';
    const guardOn = qlimitGuardToggle === null || qlimitGuardToggle.checked;
    const dc = typeof isDcMode === 'function' && isDcMode();
    document.querySelectorAll('[data-qlimit-field]').forEach(function (field) {
      let inactive = !on || dc;
      if (!inactive && classic && field.hasAttribute('data-qlimit-active-set-field')) inactive = true;
      if (!inactive && !classic && field.hasAttribute('data-qlimit-classic-field')) inactive = true;
      if (!inactive && !guardOn && field.hasAttribute('data-qlimit-guard-field')) inactive = true;
      field.disabled = inactive;
      const label = field.closest('label');
      if (label !== null) label.classList.toggle('disabled', inactive);
      const box = field.closest('.tolerance-field');
      if (box !== null) box.querySelectorAll('button').forEach(function (button) { button.disabled = inactive; });
    });
  };
  if (qlimitToggle !== null) qlimitToggle.addEventListener('change', updateQlimitFields);
  if (qlimitMode !== null) qlimitMode.addEventListener('change', updateQlimitFields);
  if (qlimitGuardToggle !== null) qlimitGuardToggle.addEventListener('change', updateQlimitFields);
  // the solver switch re-enables the whole AC block when it leaves DC; the
  // Q-limit rules apply again right after it
  document.querySelectorAll('input[data-solver-radio]').forEach(function (radio) { radio.addEventListener('change', updateQlimitFields); });
  updateQlimitFields();
});
</script>"""
end


"""
    render_settings_page(; kwargs...) -> String

The Settings page: solver, start, output, and expert
options plus the configuration block (config file display, maintenance
actions, saved case settings, the ignore switch) on ONE page. Values
prefill from the shared resolution chain; saving writes them to the
chosen target (the selected case's configuration file, or the general
YAML), and runs pick them up through `resolve_config` instead of the run
POST.
"""
function render_settings_page(;
  output_root::AbstractString = "results/powerflow_service",
  case_directory::Union{Nothing,AbstractString} = nothing,
  operation_log::AbstractString = webui_operation_log_path(output_root),
  error_message = nothing,
  application_root::AbstractString = _webui_application_root(),
  selected_casefile::AbstractString = "",
  selected_config_file::AbstractString = "",
  save_message::AbstractString = "",
  case_profile = nothing,
  submitted_form = nothing,
  show_case_settings_notice::Bool = true,
  show_case_profile::Bool = false,
)::String
  # With a case selected the form shows what a run of that case will use:
  # its saved settings (case configuration file and form block) over the
  # configuration file over the defaults, the same as the Case and Runs
  # pages. The configuration-file view is a link (show_case_profile =
  # false), no longer the default: the old default left a user looking at
  # the file's old values right after "Saved settings for this case". A
  # save with target this case writes what the form shows.
  stored_profile_path = case_profile isa AbstractDict ? String(get(case_profile, "_profile_path", "")) : ""
  ctx = _webui_case_context(; application_root, case_directory, selected_casefile, selected_config_file, case_profile, submitted_form, show_case_settings_notice, apply_case_levels = show_case_profile, case_scope_from_defaults = show_case_profile)
  profile_values = ctx.profile_values
  profile_path = isempty(ctx.profile_path) ? stored_profile_path : ctx.profile_path
  error_html = _webui_error_alert_html(error_message)
  save_html = isempty(strip(save_message)) ? "" : "<div class=\"alert info settings-save-result\" role=\"status\">$(_webui_escape(save_message))</div>"
  config_default = isempty(selected_config_file) ? DEFAULT_SPARLECTRA_CONFIG_PATH : selected_config_file
  info_menu = _webui_powerflow_info_menu(; output_root, config_file = config_default, case_directory = ctx.effective_case_directory, operation_log)
  case_display = isempty(strip(ctx.effective_case_value)) ? "no case selected" : _webui_escape(ctx.effective_case_value)
  target_case_attrs = isempty(strip(ctx.effective_case_value)) ? " disabled" : " checked"
  target_general_attrs = isempty(strip(ctx.effective_case_value)) ? " checked" : ""
  sections = _webui_settings_sections_html(; profile_values, config_default, profile_path, selected_casefile = String(ctx.effective_case_value), selected_config_file)
  case_query = isempty(strip(ctx.effective_case_value)) ? "" : "?casefile=" * _webui_urlencode(ctx.effective_case_value)
  # the switch between the two views is a link, so a plain reload keeps the
  # chosen view and the form itself carries no extra field
  # a case file can carry its own settings inside (an SCF config block); the
  # default view says so as well, otherwise a user cannot tell whether the
  # file's settings are read at all
  case_file_keys = show_case_profile || isempty(strip(ctx.effective_case_value)) ? String[] : sort!([k for k in keys(_webui_case_config_field_values(String(ctx.effective_case_value), case_directory)) if !startswith(k, "_")])
  case_levels = String[]
  isempty(stored_profile_path) || push!(case_levels, "saved settings (<code>$(_webui_escape(basename(stored_profile_path)))</code>) that a run applies")
  isempty(case_file_keys) || push!(case_levels, "$(length(case_file_keys)) setting(s) inside the case file that a run applies")
  # machine-scope keys an old case file carries are ignored; the default
  # view says so too, the case view lists them
  dropped_keys = show_case_profile || isempty(strip(ctx.effective_case_value)) ? String[] : _webui_case_config_dropped_keys(String(ctx.effective_case_value), case_directory)
  isempty(dropped_keys) || push!(case_levels, "$(length(dropped_keys)) setting(s) outside the case scope that are ignored (written by an older Sparlectra; re-export the file to clear this note)")
  profile_switch = if show_case_profile
    isempty(stored_profile_path) && isempty(get(profile_values, "_case_file_fields", String[])) ? "" :
      "<p class=\"case-settings-switch\">Showing the saved settings of this case on top of the configuration file (what a run of this case uses). <a href=\"/powerflow/settings$(case_query)&amp;config_view=1\">Show the configuration file's values</a></p>"
  elseif isempty(case_levels)
    ""
  else
    "<p class=\"case-settings-switch\">This case has $(join(case_levels, ", and ")); the form shows the configuration file's values. <a href=\"/powerflow/settings$(case_query)&amp;case_settings=1\">Show the case settings</a></p>"
  end
  content = """
$(_webui_feedback_modal_html([error_html, save_html, ctx.profile_notice, ctx.case_file_notice]))<p class=\"lede\">Solver, output, and expert options. $(show_case_profile ? "Values show what a run of" : "Values show the configuration file for") <code>$(case_display)</code>$(show_case_profile ? " will use (case settings over the configuration file)" : "") (<a href=\"/powerflow/case$(case_query)\">change on the Case page</a>).</p>
$(profile_switch)
<form id=\"settings-form\" method=\"post\" action=\"/powerflow/settings/save\" class=\"panel form-grid settings-form-card\">
<input type=\"hidden\" name=\"casefile\" value=\"$(_webui_escape(ctx.effective_case_value))\">
<input type=\"hidden\" name=\"config_file\" value=\"$(_webui_escape(config_default))\">
<fieldset class=\"settings-target\">
<legend>Apply to</legend>
<label class=\"check\"><input type=\"radio\" name=\"settings_target\" value=\"this_case\"$(target_case_attrs)>this case (<code>$(case_display)</code>)</label>
<small class=\"settings-target-hint\">case-scope keys go into the case configuration file; machine-scope keys (output, runtime, webui) stay out</small>
<label class=\"check\"><input type=\"radio\" name=\"settings_target\" value=\"general\"$(target_general_attrs)>configuration file</label>
<small class=\"settings-target-hint\">all keys, for every case on this machine: <code>$(_webui_escape(config_default))</code></small>
</fieldset>
$(sections)
<div class=\"span-2 actions\"><button class=\"secondary-button\" type=\"submit\">Save settings</button></div>
</form>
$(_webui_settings_script())
$(_WEBUI_FEEDBACK_MODAL_SCRIPT)
$(_WEBUI_INFO_MENU_SCRIPT)"""
  return _webui_layout("Settings", content; header_info = info_menu)
end

function render_powerflow_form(;
  output_root::AbstractString = "results/powerflow_service",
  case_directory::Union{Nothing,AbstractString} = nothing,
  operation_log::AbstractString = webui_operation_log_path(output_root),
  error_message = nothing,
  application_root::AbstractString = _webui_application_root(),
  selected_casefile::AbstractString = "",
  selected_config_file::AbstractString = "",
  active_run = get_active_webui_powerflow_job(),
  config_notice = nothing,
  case_profile = nothing,
  submitted_form = nothing,
  import_message::AbstractString = "",
  download_file::AbstractString = "",
  show_case_settings_notice::Bool = true,
  se_query::AbstractDict = Dict{String,String}(),
)::String
  ctx = _webui_case_context(; application_root, case_directory, selected_casefile, selected_config_file, case_profile, submitted_form, show_case_settings_notice)
  profile_values = ctx.profile_values
  error_html = _webui_error_alert_html(error_message)
  # a freshly exported file is offered right here: it was written next to the
  # case (where a run finds it), and this is the way back out to the browser
  download_html = isempty(strip(download_file)) ? "" :
                  " <a class=\"case-download-link\" href=\"/powerflow/case/download?case=$(_webui_urlencode(String(download_file)))\">Download $(_webui_escape(String(download_file)))</a>"
  import_html = isempty(strip(import_message)) && isempty(download_html) ? "" : "<div class=\"alert info case-import-result\" role=\"status\">$(_webui_escape(import_message))$(download_html)</div>"
  effective_case_directory = ctx.effective_case_directory
  for002_candidates = ctx.for002_candidates
  effective_case_value = ctx.effective_case_value
  dat_case_assistance = ctx.dat_case_assistance
  sc_state = ctx.sc_state
  sc_disabled_attr = sc_state == "ready" ? "" : " disabled"
  sc_title = sc_state == "ready" ? "Balanced short-circuit currents (IEC 60909-0): Ik'' max/min per bus from the delivery's harvested short-circuit data, no power-flow solve involved." :
    sc_state == "missing-data" ? "This case carries no usable short-circuit source data (no machines, feeder short-circuit currents, or equivalent impedances; in a PowSyBl case no generator with the short-circuit extension or a rated power)." :
    "Short-circuit evaluation needs a CGMES delivery with harvested short-circuit data, a PowSyBl case, or a case file carrying sc_source entries."
  # the scenario
  # editor and the file_block source are SCF-only in this version; every
  # other format keeps the n1_* sources and gets the export hint instead
  scen_is_scf = ctx.scen_is_scf
  # the case file's scenarios block, read once for the Scenarios button and
  # the editor tab below; the button runs the block alone (scenario source
  # file_block), so the N-1 source list no longer offers it
  scen_loaded = scen_is_scf ? _webui_load_case_scenarios(basename(String(effective_case_value)), effective_case_directory) : nothing
  scen_button_html = _webui_scenarios_runnable(scen_loaded) ?
    "<button class=\"powerflow-submit scenarios-submit\" type=\"submit\" name=\"scenario_run\" value=\"true\" data-scenarios-button title=\"Run the scenarios of the case file (its scenarios block) and nothing else.\"><span class=\"submit-spinner\" aria-hidden=\"true\"></span><span class=\"submit-label\">Scenarios</span><span class=\"submit-progress-label\" role=\"status\" aria-live=\"polite\">Running scenarios...</span></button>" : ""
  # the QSTS button (26a): enabled for an SCF time series only. A disabled
  # button is never the submitter, so its qsts_mode never reaches the
  # server; the mode select next to it is read only when the button posts
  qsts_ready = ctx.qsts_state == "series"
  qsts_title = qsts_ready ? "QSTS: run the time series step by step (sequential: taps and banks carried from step to step; snapshots: every step on its own). The controllers come from <series>.control.yaml next to the series." :
    "QSTS needs an SCF time series (a .qsts.zip with series.json, base.scf.json and delta.csv); the selected case is none."
  # the mode select is format-bound (_WEBUI_FIELD_CASE_FORMATS): it renders
  # for a series only; elsewhere the disabled button's title names the reason
  qsts_mode_html = _webui_field_applies("qsts_mode_choice", ctx.option_format) ?
    "<label class=\"qsts-mode\" title=\"QSTS mode for this run; the configuration keeps qsts.mode.\">QSTS mode <select name=\"qsts_mode_choice\" data-qsts-mode><option value=\"sequential\">sequential</option><option value=\"snapshots\">snapshots</option></select></label>" : ""
  qsts_html = string(qsts_mode_html,
    "<button class=\"powerflow-submit qsts-submit\" type=\"submit\" name=\"qsts_mode\" value=\"sequential\" data-qsts-button data-qsts-state=\"", ctx.qsts_state, "\"", qsts_ready ? "" : " disabled",
    " title=\"", _webui_escape(qsts_title), "\"><span class=\"submit-spinner\" aria-hidden=\"true\"></span><span class=\"submit-label\">QSTS</span><span class=\"submit-progress-label\" role=\"status\" aria-live=\"polite\">Running QSTS...</span></button>")
  scen_editor_html = scen_is_scf ?
    "<a class=\"weights-link scenario-editor-link\" href=\"/powerflow/scenarios?case=$(_webui_urlencode(selected_casefile))\" title=\"Edit the case file's scenarios block (list plus form; saved into the SCF file)\">edit scenarios</a>" :
    "<span class=\"field-hint scenario-scf-hint\">Scenarios need an SCF case; export this case as SCF first (Case export above).</span>"
  # the DTF outage details open automatically for a .DAT case, mirroring the
  # Case page's format assistance (the fields inside are RUN parameters and
  # therefore stay on this page)
  dtf_details_attrs = dat_case_assistance ? " class=\"span-2 dtf-internal-section is-dat-selected\" open" : " class=\"span-2 dtf-internal-section\""
  for002_reference_value = submitted_form isa AbstractDict ? strip(_webui_form_string(_webui_form_value(submitted_form, "for002_reference_file", ""))) : ""
  for002_list_options = join(("<option value=\"$(_webui_escape(candidate))\">$(_webui_escape(candidate))</option>" for candidate in for002_candidates), "")
  for002_list_html = isempty(for002_candidates) ? "" : "<datalist id=\"for002-reference-candidates\">$(for002_list_options)</datalist>"
  for002_list_attr = isempty(for002_candidates) ? "" : " list=\"for002-reference-candidates\""
  # the DTF outage run is read on the DTF branch of the run only: other case
  # formats do not render it (_WEBUI_FIELD_CASE_FORMATS); the MATPOWER
  # export artifact below it acts on every format
  show_dtf_outage = all(f -> _webui_field_applies(f, ctx.option_format), _WEBUI_DTF_OUTAGE_FIELDS)
  dtf_outage_note = show_dtf_outage ? "" : _webui_hidden_options_note(length(_WEBUI_DTF_OUTAGE_FIELDS))
  dtf_outage_html = show_dtf_outage ? """
<details$(dtf_details_attrs)>
<summary>DTF outage run (internal diagnostics)</summary>
<fieldset>
<label>$(_webui_field_label("for002_reference_file", "Optional FOR002 reference file"))<input name="for002_reference_file" value=\"$(_webui_escape(for002_reference_value))\" placeholder="examples/FOR002.DAT"$for002_list_attr>$(for002_list_html)</label>
<label><span class="field-label">DTF outage run mode</span><select name="dtf_outage_selection_mode"><option value="none">Run base case only</option><option value="all">Run all DTF outage records</option><option value="selected">Run selected DTF outage records</option></select></label>
<label>$(_webui_field_label("dtf_outage_selection", "Selected DTF outage labels/indices"))<input name="dtf_outage_selection" placeholder="1 or L1 ALPHA S1 -> BETA1 S1"></label>
<label class="check"><input name="write_outage_artifacts" type="hidden" value="false"><input name="write_outage_artifacts" type="checkbox" value="true" checked>Write DTF outage artifacts</label>
<label class="check"><input name="write_outage_matpower_exports" type="hidden" value="false"><input name="write_outage_matpower_exports" type="checkbox" value="true">Write MATPOWER outage exports</label>
</fieldset>
</details>""" : ""
  config_default = isempty(selected_config_file) ? DEFAULT_SPARLECTRA_CONFIG_PATH : selected_config_file
  config_control = "<input type=\"hidden\" name=\"config_file\" value=\"$(_webui_escape(config_default))\">"
  info_menu = _webui_powerflow_info_menu(; output_root, config_file = config_default, case_directory = effective_case_directory, operation_log)
  notice_html = _webui_config_notice_html(config_notice)
  form = """
$(_webui_feedback_modal_html([error_html, import_html]))$(_webui_active_run_banner(active_run))$(notice_html)<p class=\"lede\">Run a local grid case: power flow, N-1, short circuit, or state estimation.</p>
<form id=\"powerflow-run-form\" data-powerflow-form method=\"post\" action=\"/powerflow/run\" class=\"panel form-grid powerflow-form-card\">
$(config_control)
<label class="span-2">$(_webui_field_label("casefile", "Case file"))<input type="hidden" name="casefile" value="$(_webui_escape(effective_case_value))"><span class="selected-case-display"><code>$(isempty(strip(effective_case_value)) ? "no case selected" : _webui_escape(effective_case_value))</code> <a class="case-page-link" href="/powerflow/case$(isempty(strip(effective_case_value)) ? "" : "?casefile=" * _webui_urlencode(effective_case_value))">change on the Case page</a></span><small class="field-hint">Choosing, importing, exporting, and configuring cases moved to the Case page; this run uses the case named here with its saved case options.</small></label>
<details class=\"span-2 expert-section runs-expert-section\"$(dat_case_assistance ? " open" : "")>
<summary>Advanced run options</summary>
$(dtf_outage_html)
<label class="check"><input name="matpower_export_requested" type="hidden" value="false"><input name="matpower_export_requested" type="checkbox" value="true">Write MATPOWER export artifact</label>
$(dtf_outage_note)
</details>
<div class=\"span-2 actions\"><button class=\"powerflow-submit\" type=\"submit\"><span class=\"submit-spinner\" aria-hidden=\"true\"></span><span class=\"submit-label\">Start PowerFlow run</span><span class=\"submit-progress-label\" role=\"status\" aria-live=\"polite\">Running PowerFlow…</span></button><button class=\"powerflow-submit diagnose-submit\" type=\"submit\" name=\"diagnose_mode\" value=\"true\" title=\"Diagnostic mode: evaluate the mismatch at the case's own stored VM/VA without a corrective Newton step and write the report to diagnose.log.\"><span class=\"submit-spinner\" aria-hidden=\"true\"></span><span class=\"submit-label\">Diagnose</span><span class=\"submit-progress-label\" role=\"status\" aria-live=\"polite\">Running diagnosis…</span></button><button class=\"powerflow-submit short-circuit-submit\" type=\"submit\" name=\"short_circuit_mode\" value=\"true\" data-short-circuit-button data-sc-state=\"$(sc_state)\"$(sc_disabled_attr) title=\"$(_webui_escape(sc_title))\"><span class=\"submit-spinner\" aria-hidden=\"true\"></span><span class=\"submit-label\">Short circuit</span><span class=\"submit-progress-label\" role=\"status\" aria-live=\"polite\">Computing short circuit…</span></button><label class=\"contingency-kind\">N-1 kind <select name=\"contingency_kind\" data-contingency-kind><option value=\"branch\">branch</option><option value=\"gen\">generator</option></select></label><label class=\"scenario-source\" title=\"Which outages the N-1 run takes: the N-1 kind, or all branches, branches or generators.\">N-1 list <select name=\"scenario_source\" data-scenario-source><option value=\"\">generated (N-1 kind)</option><option value=\"n1_all\">N-1 all</option><option value=\"n1_branches\">N-1 branches</option><option value=\"n1_generators\">N-1 generators</option></select></label><label class=\"screening-mode\" title=\"Contingency screening on the base factorization: off (default) runs every scenario fully, flag solves only flagged scenarios fully, only reports estimates.\">Screening <select name=\"screening_mode\" data-screening-mode><option value=\"\">configured</option><option value=\"off\">off</option><option value=\"flag\">flag</option><option value=\"only\">only</option></select></label><label class=\"screening-margin\" title=\"Margin in percent (empty means configured, default 10): flag when an estimated loading reaches 100 minus margin or a voltage comes within margin of a limit.\">Margin % <input name=\"screening_margin_pct\" type=\"number\" step=\"any\" min=\"0\" class=\"screening-margin-input\" placeholder=\"cfg\"></label>$(scen_editor_html)<a class=\"weights-link\" href=\"/powerflow/contingency-weights?case=$(_webui_urlencode(selected_casefile))\" title=\"Upload or edit the per-case N-1 weight list\">edit N-1 weights</a><button class=\"powerflow-submit contingency-submit\" type=\"submit\" name=\"contingency_mode\" value=\"true\" data-contingency-button title=\"N-1 analysis: take each in-service branch or generator out one at a time and report convergence, overloads, voltage violations, load shed and severity.\"><span class=\"submit-spinner\" aria-hidden=\"true\"></span><span class=\"submit-label\">Contingency (N-1)</span><span class=\"submit-progress-label\" role=\"status\" aria-live=\"polite\">Running N-1...</span></button>$(qsts_html)$(scen_button_html)</div></form>
<script>
document.addEventListener('DOMContentLoaded', function () {
  const powerflowForm = document.getElementById('powerflow-run-form');
  if (powerflowForm !== null) {
    const copySubmitterValue = function (submitter) {
      const existing = powerflowForm.querySelector('input[type="hidden"][data-submitter-value]');
      const name = submitter ? submitter.getAttribute('name') : null;
      if (!name) {
        // Plain "Start PowerFlow run" has no name/value of its own to preserve; also
        // drop any stale submitter value left over from a bfcache-restored page so a
        // normal run can never silently inherit a previous "Diagnose" submission.
        if (existing !== null) existing.remove();
        return;
      }
      const hidden = existing !== null ? existing : document.createElement('input');
      if (existing === null) {
        hidden.type = 'hidden';
        hidden.setAttribute('data-submitter-value', 'true');
        powerflowForm.appendChild(hidden);
      }
      hidden.name = name;
      hidden.value = submitter.value;
    };
    // Fallback for browsers without SubmitEvent.submitter (older Safari): capture
    // the clicked submit button before the submit event fires.
    powerflowForm.querySelectorAll('button[type=submit][name]').forEach(function (button) {
      button.addEventListener('click', function () { copySubmitterValue(button); });
    });
    powerflowForm.addEventListener('submit', function (event) {
      // Copy the submitter's name/value into a plain hidden input FIRST: disabling
      // the submit buttons below (needed for double-submit protection) would
      // otherwise drop the submitter itself from the serialized form data per the
      // HTML form-submission spec, silently turning a "Diagnose" click into a
      // normal run.
      copySubmitterValue(event.submitter);
      powerflowForm.classList.add('is-submitting');
      powerflowForm.setAttribute('aria-busy', 'true');
      powerflowForm.querySelectorAll('button[type=submit]').forEach(function (b) { b.disabled = true; });
    });
  }
});

window.addEventListener('pageshow', function () {
  const form = document.getElementById('powerflow-run-form');
  if (form === null) return;
  form.classList.remove('is-submitting');
  form.removeAttribute('aria-busy');
  // re-enable after a back navigation, except a button the server rendered
  // disabled for this case: pageshow also fires on the first load, and
  // re-enabled every button there (Short circuit on a case without
  // short-circuit data, QSTS on a case without a series)
  form.querySelectorAll('button[type=submit]').forEach(function (b) {
    b.disabled = (b.hasAttribute('data-sc-state') && b.getAttribute('data-sc-state') !== 'ready') || b.getAttribute('data-qsts-state') === 'no-series';
  });
  const staleSubmitterValue = form.querySelector('input[type="hidden"][data-submitter-value]');
  if (staleSubmitterValue !== null) staleSubmitterValue.remove();
});
</script>
$(_WEBUI_FEEDBACK_MODAL_SCRIPT)
$(_WEBUI_INFO_MENU_SCRIPT)"""
  # the Runs page carries the run editors and the SE
  # section below the run form. The scenario editor embeds server-side
  # (its row-wiring script must arrive with the page; fetched scripts stay
  # inert), while the weights editor lazy-loads its shared fragment on
  # first open, because seeding the element names builds the net, which is
  # too expensive for every page view; the fragment is script-free, so
  # injecting it is safe.
  runs_case = basename(String(effective_case_value))
  scen_tab = ""
  if scen_is_scf && !isempty(runs_case)
    scen_fragment = _webui_scenarios_editor_tab(runs_case, effective_case_directory; loaded = scen_loaded)
    isempty(scen_fragment) || (scen_tab = "<details class=\"editor-tab scenario-editor-tab\" id=\"scenario-editor\"><summary>Edit scenarios (case file)</summary>$(scen_fragment)</details>")
  end
  weights_tab = isempty(runs_case) ? "" : string(
    "<details class=\"editor-tab weights-editor-tab\" id=\"n1-weights\" data-weights-fragment=\"/powerflow/contingency-weights?case=$(_webui_urlencode(runs_case))&fragment=1\">",
    "<summary>Edit N-1 weights</summary><div class=\"weights-fragment-slot\"><p>Loading the weights editor…</p></div></details>",
    "<script>document.addEventListener('submit',function(e){var f=e.target;if(f&&f.getAttribute&&f.getAttribute('data-confirm')&&!window.confirm(f.getAttribute('data-confirm')))e.preventDefault();});document.addEventListener('DOMContentLoaded',function(){var d=document.getElementById('n1-weights');if(d===null)return;var loaded=false;d.addEventListener('toggle',function(){if(!d.open||loaded)return;loaded=true;fetch(d.getAttribute('data-weights-fragment')).then(function(r){return r.text();}).then(function(h){d.querySelector('.weights-fragment-slot').innerHTML=h;}).catch(function(){d.querySelector('.weights-fragment-slot').innerHTML='<p class=\"notice\">Could not load the weights editor; use the edit N-1 weights link above.</p>';});});});</script>",
  )
  se_state = _webui_se_form_state(se_query; output_root, application_root, case_directory, config_file = selected_config_file, selected_fallback = effective_case_value)
  se_html = render_se_form(; se_state...)
  # The page carries the power flow form, scenarios, N-1 weights AND the
  # state estimation, so its heading must not name one of them: someone who
  # clicked "State estimation" (that route redirects here) read "PowerFlow
  # run" above their own section and reported the estimation as mislabelled
  # three times. The sections carry their own headings.
  return _webui_layout("Runs", string(form, scen_tab, weights_tab, se_html); header_info = info_menu)
end

const _WEBUI_RESULT_FIELDS = String[
  "run_id",
  "status",
  "success",
  "converged",
  "numerical_converged",
  "solution_available",
  "iterations",
  "final_mismatch",
  "Jacobian condition",
  "APSLF convergence radius",
  "reason",
  "message",
  "input_format",
  "input_format_detected",
  "native_dtf_import_used",
  "dtf_bus_count",
  "dtf_branch_count",
  "dtf_outage_count",
  "dtf_slack_bus",
  "for002_reference_used",
  "outage_validation_requested",
  "matpower_export_requested",
  "matpower_export_file",
  "dcline_status",
  "unsupported_dcline_status",
  "dtf_outage_results",
  "Q-limit enforcement mode",
  "Q-limit active-set events",
  "Classical Q-limit outer-loop passes",
  "Final Q-limit check",
  "Q-V characteristic",
  "Q-limit stability",
  "Runtime casefile",
  "System frequency",
  "config_file",
  "started_at",
  "elapsed_seconds",
  "output_dir",
  "phase_started_at",
  "last_progress_at",
  "abort_requested_at",
  "service_status",
  "numerical_status",
  "solver_status",
  "artifact_status",
  "run_status",
  "last_phase",
  "last_heartbeat",
]

const _WEBUI_IMPORTANT_RESULT_FIELDS = Set(("converged", "numerical_converged", "solution_available", "iterations", "final_mismatch", "reason"))

function _webui_result_value(result::AbstractDict, field::AbstractString)
  if field == "Q-limit enforcement mode"
    return get(result, "qlimit_enforcement_mode", get(get(result, "metadata", Dict{String,Any}()), "qlimit_enforcement_mode", "n/a"))
  elseif field == "Q-limit active-set events"
    metadata = get(result, "metadata", Dict{String,Any}())
    return get(metadata, "q_limit_active_set_events", get(metadata, "pv_pq_switching_events", "n/a"))
  elseif field == "Classical Q-limit outer-loop passes"
    metadata = get(result, "metadata", Dict{String,Any}())
    return get(metadata, "q_limit_classic_outer_loop_passes", "n/a")
  elseif field == "Final Q-limit check"
    # the same line run.log carries: the size class of every PV bus beyond
    # a reactive limit at the end of the run, for every enforcement mode
    metadata = get(result, "metadata", Dict{String,Any}())
    line = get(metadata, "final_q_check_line", nothing)
    return line isa AbstractString && !isempty(line) ? line : "n/a"
  elseif field == "Q-V characteristic"
    # the identical line the classic result print and run.log carry: a
    # machine at a reactive limit with the voltage on the wrong side of its
    # setpoint means the point is non-physical, however the modes switched
    metadata = get(result, "metadata", Dict{String,Any}())
    line = get(metadata, "qv_characteristic_line", nothing)
    return line isa AbstractString && !isempty(line) ? line : "n/a"
  elseif field == "Q-limit stability"
    # the line of run.log and the result print: the stability conditions
    # (6)/(7) of Zhao et al. at every voltage-regulated bus, with the failing
    # buses when there are any
    metadata = get(result, "metadata", Dict{String,Any}())
    line = get(metadata, "qlimit_stability_line", nothing)
    return line isa AbstractString && !isempty(line) ? line : "n/a"
  elseif field == "System frequency"
    # the run.log line: the frequency with its source, or "not used" when
    # the network was given in pu
    line = get(get(result, "metadata", Dict{String,Any}()), "frequency_line", nothing)
    return line isa AbstractString && !isempty(line) ? line : "n/a"
  elseif field == "Runtime casefile"
    return get(result, "runtime_casefile", get(get(result, "metadata", Dict{String,Any}()), "runtime_casefile", "n/a"))
  elseif field == "APSLF convergence radius"
    metadata = get(result, "metadata", Dict{String,Any}())
    line = get(metadata, "apslf_convergence_line", nothing)
    return line isa AbstractString && !isempty(line) ? line : "n/a"
  elseif field == "Jacobian condition"
    # single source of formatting: the metadata carries the identical line
    # the classic result log prints; estimate plus verdict is the fallback
    # for older run records, n/a for runs without a rectangular NR thunk
    metadata = get(result, "metadata", Dict{String,Any}())
    line = get(metadata, "jacobian_condition_line", nothing)
    line isa AbstractString && !isempty(line) && return line
    kappa = get(metadata, "jacobian_condition_estimate", nothing)
    verdict = get(metadata, "jacobian_condition_verdict", nothing)
    kappa isa Real && return string("kappa1(J) = ", round(Float64(kappa), sigdigits = 3), verdict isa AbstractString && !isempty(verdict) ? ", " * verdict : "")
    return "n/a"
  end
  metadata = get(result, "metadata", Dict{String,Any}())
  value = get(result, field, get(metadata, field, nothing))
  value === nothing && return field in _WEBUI_IMPORTANT_RESULT_FIELDS ? "n/a" : ""
  value isa AbstractString && isempty(value) && return field in _WEBUI_IMPORTANT_RESULT_FIELDS ? "n/a" : ""
  return value
end

function _webui_solver_status(result::AbstractDict)::String
  converged = get(result, "converged", get(result, "numerical_converged", nothing))
  converged === true && return "converged"
  converged === false && return "not_converged"
  final_outcome = get(result, "final_outcome", nothing)
  final_outcome isa AbstractDict && haskey(final_outcome, "converged") && return final_outcome["converged"] === true ? "converged" : "not_converged"
  return "n/a"
end

function _webui_result_successful(result::AbstractDict)::Bool
  get(result, "success", false) === true && return true
  lowercase(string(get(result, "status", ""))) in ("succeeded", "success", "converged", "ok") && return true
  return _webui_solver_status(result) == "converged"
end

function _webui_case_settings_save_section(result::AbstractDict)::String
  run_id = String(get(result, "run_id", ""))
  isempty(run_id) && return ""
  metadata = get(result, "metadata", Dict{String,Any}())
  casefile = get(result, "runtime_casefile", get(metadata, "runtime_casefile", get(result, "casefile", "")))
  isempty(String(casefile)) && return ""
  successful = _webui_result_successful(result)
  message = successful ? "This run converged. You can save the current Web UI settings as the default profile for this case." : "This run did not converge. Saving these settings is possible, but they may not be a good default for this case."
  button = successful ? "Save settings for this case" : "Save these settings anyway"
  override = successful ? "" : "<input type=\"hidden\" name=\"override_non_success\" value=\"true\">"
  warning_class = successful ? "info" : "warning"
  return """
<section class=\"panel case-settings-save\"><h2>Case settings</h2>
<p class=\"alert $(warning_class)\">$(_webui_escape(message))</p>
<p><strong>Case:</strong> <code>$(_webui_escape(casefile))</code></p>
<form method=\"post\" action=\"/powerflow/result/$(_webui_urlencode(run_id))/case-settings/save\">
$(override)<button type=\"submit\">$(_webui_escape(button))</button>
</form></section>"""
end

function render_config_refresh_result(result::AbstractDict)::String
  list_html(items) = isempty(items) ? "<li>none</li>" : join(("<li><code>$(_webui_escape(String(item)))</code></li>" for item in items), "")
  status = get(result, "written", false) ? "Configuration refreshed and written." : get(result, "changed", false) ? "Configuration refresh changes are available." : "Configuration is already current."
  config_path = String(get(result, "config_file", ""))
  config_line = isempty(config_path) ? "" : "<p><strong>Configuration file:</strong> <code>$(_webui_escape(config_path))</code></p>"
  backup = isempty(String(get(result, "backup_path", ""))) ? "" : "<p><strong>Backup:</strong> <code>$(_webui_escape(String(result["backup_path"])))</code></p>"
  restart = get(result, "written", false) ? "<p class=\"alert warning\"><strong>Restart or reload the Web UI</strong> before relying on the updated configuration.</p>" : ""
  download = get(result, "downloadable", false) ? "<form method=\"post\" action=\"/powerflow/config/download\"><textarea name=\"refreshed_text\" hidden>$(_webui_escape(String(result["refreshed_text"])))</textarea><button type=\"submit\">Download refreshed YAML</button></form>" : ""
  content = """
<section class=\"panel\"><h1>Configuration refresh</h1><p>$(status)</p>$(config_line)$(backup)$(restart)
<h2>Missing keys added from the template</h2><ul>$(list_html(get(result, "missing_keys", String[])))</ul>
<h2>Deprecated aliases normalized</h2><ul>$(list_html(get(result, "normalized_keys", String[])))</ul>
<h2>Duplicate keys detected</h2><ul>$(list_html(get(result, "duplicate_keys", String[])))</ul>
<h2>Warnings</h2><ul>$(list_html(get(result, "warnings", String[])))</ul>
$(download)<details><summary>Refreshed YAML preview</summary><pre class=\"artifact-text\">$(_webui_escape(String(result["refreshed_text"])))</pre></details>
<p><a class=\"button\" href=\"/powerflow\">Back to PowerFlow</a></p></section>
"""
  return _webui_layout("Configuration refresh", content; show_back = true)
end
"""
    _webui_wrong_branch_badge(result) -> Union{Nothing,String}

Builds a `status-badge` HTML fragment for the wrong-branch detection outcome
carried in `result["metadata"]["wrong_branch_status"]`. Returns `nothing` for
`not_checked` (detection off or never reached) so the summary row is omitted
entirely rather than showing an empty/uninformative badge.
"""
function _webui_wrong_branch_badge(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  status = lowercase(String(get(metadata, "wrong_branch_status", "not_checked")))
  status == "not_checked" && return nothing
  reason = String(get(metadata, "wrong_branch_reason", "unknown"))
  css_class = status == "ok" ? "status-success" : status == "fail" ? "status-error" : "status-warning"
  label = status == "ok" ? "ok" : reason
  return "<span class=\"status-badge $(css_class)\">$(_webui_escape(label))</span>"
end

# Short-circuit runs: compact summary from the run metadata. Flagged rows
# (defaulted or substituted data) and rows whose Ik''max is a lower bound (a
# skipped source, `sc_lower_bound_rows`) render as warning badges rather
# than plain text. The card starts with the head line of the headline case
# (`sc_status_line_<case>`, the line printShortCircuitResult prints first:
# run status, flagged rows, lower-bound rows). Returns nothing for other runs.
function _webui_short_circuit_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  get(metadata, "run_mode", "") == "short_circuit" || return nothing
  worst_bus = string(get(metadata, "sc_worst_bus", ""))
  ik = get(metadata, "sc_max_ik_kA", nothing)
  fmt = x -> x isa Real && isfinite(x) ? string(round(Float64(x); sigdigits = 5)) : "n/a"
  flagged = get(metadata, "sc_flagged_rows", 0)
  rows = get(metadata, "sc_case_rows", 0)
  text = string("worst Ik''max ", fmt(ik), " kA @ ", worst_bus, " (", rows, " buses)")
  lower = get(metadata, "sc_lower_bound_rows", 0)
  badge = flagged isa Real && flagged > 0 ? " <span class=\"status-badge status-warning\">$(flagged) flagged</span>" : ""
  lower isa Real && lower > 0 && (badge *= " <span class=\"status-badge status-warning\">$(lower) lower bound</span>")
  # a table without any short-circuit data of the file says so first
  get(metadata, "sc_defaults_only", false) === true && (badge = " <span class=\"status-badge status-warning\">no short-circuit data in the case: default x''d on every source</span>" * badge)
  # a run written before the head line existed has no such key
  status_line = string(get(metadata, "sc_status_line_" * string(get(metadata, "sc_case_selected", "max")), ""))
  head = isempty(status_line) ? "" : "<code class=\"sc-status-line\">" * _webui_escape(status_line) * "</code><br>"
  return head * "<code>" * _webui_escape(text) * "</code>" * badge
end

# N-1 contingency runs: one summary row with the outcome counts and the worst
# loading. Names the slack-unit outage (a generator N-1 that removes the only
# reference) so it does not read as a tool failure. Returns nothing otherwise.
# the detail row of a result: the outaged elements when they are more than
# the case name says, the overloaded branches and the buses outside the band
function _webui_contingency_detail_row(r, ncols::Int)::String
  parts = String[]
  elements = split(String(r.elements), '|'; keepempty = false)
  (length(elements) > 1 || (length(elements) == 1 && elements[1] != r.name)) && push!(parts, "out: " * join(elements, ", "))
  isempty(r.overloads) || push!(parts, "overloaded: " * replace(String(r.overloads), "," => ", "))
  isempty(r.violations) || push!(parts, "voltage band: " * replace(String(r.violations), "," => ", "))
  isempty(parts) && return ""
  return "<tr class=\"n1-detail\"><td></td><td colspan=\"$(ncols - 1)\">$(_webui_escape(join(parts, "; ")))</td></tr>"
end

function _webui_contingency_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  get(metadata, "run_mode", "") == "contingency" || return nothing
  kind = string(get(metadata, "contingency_kind", "branch")) == "gen" ? "generator" : "branch"
  n = get(metadata, "contingency_cases", 0)
  conv = get(metadata, "contingency_converged", 0)
  isl = get(metadata, "contingency_islanded", 0)
  nonconv = get(metadata, "contingency_nonconverged", 0)
  no_slack = get(metadata, "contingency_no_slack", 0)
  shed = get(metadata, "contingency_total_shed_mw", 0.0)
  worst = get(metadata, "contingency_worst_loading_pct", NaN)
  weighted = get(metadata, "contingency_weights_applied", false) === true
  wcount = get(metadata, "contingency_weighted_cases", 0)
  fmt = x -> x isa Real && isfinite(x) ? string(round(Float64(x); digits = 1)) : "n/a"
  # state the weighting explicitly, so a severity ranking that used a weight file
  # is never read as if it were unweighted
  weight_note = weighted ? ", weighted ($(wcount) case$(wcount == 1 ? "" : "s"))" : ", unweighted"
  # screening (step 6): screened rows carry first-order estimates, not full
  # solves; the share must be visible wherever the counts are
  n_screened = get(metadata, "contingency_screened", 0)
  screen_note = n_screened isa Real && n_screened > 0 ? string(", ", n_screened, " screened (estimates)") : ""
  source = string(get(metadata, "contingency_cases_source", ""))
  source_note = (isempty(source) || source == "generated" || source == "scenario_file_block") ? "" : string(", source ", source)
  # correlated events and pairs (#355) are counted next to the single outages
  by_kind = get(metadata, "contingency_cases_by_kind", Dict{String,Any}())
  n_events = by_kind isa AbstractDict ? sum((v for (k, v) in by_kind if Symbol(k) in (CONTINGENCY_EVENT_KINDS..., :pair) && v isa Real); init = 0) : 0
  event_note = n_events > 0 ? string(", ", n_events, " correlated event", n_events == 1 ? "" : "s") : ""
  head = source == "scenario_file_block" ? "Scenarios" : string(kind, " N-1")
  text = string(head, ": ", conv, "/", n, " converged, ", isl, " islanded (", fmt(shed), " MW shed), worst loading ", fmt(worst), "%", event_note, weight_note, screen_note, source_note)
  badge = ""
  if nonconv isa Real && nonconv > 0
    label = no_slack isa Real && no_slack > 0 ? "$(nonconv) non-converged incl. $(no_slack) that removed the only slack with no unit left to take over" : "$(nonconv) non-converged"
    badge = " <span class=\"status-badge status-warning\">$(label)</span>"
  end
  taken = get(metadata, "contingency_reference_taken_over", 0)
  taken isa Real && taken > 0 && (text = string(text, ", ", taken, " on a reference another unit took over"))
  return "<code>" * _webui_escape(text) * "</code>" * badge
end

# N-1 contingency weights editor (issue #331 Phase 5 follow-up). `elements` is
# the (already capped) list of element names seeded from the case; `stored` maps
# element name to its stored weight; `raw_text` is the current file content for
# the free-text editor. `net_error` set means the seeded table could not be
# built (e.g. a non-N-1 format) so only the raw editor / upload are shown.
function render_contingency_weights_editor(; case::AbstractString, cases::AbstractVector{<:AbstractString}, elements::AbstractVector{<:AbstractString}, stored::AbstractDict, raw_text::AbstractString, message::AbstractString = "", filter::AbstractString = "", total_count::Int = 0, net_error::AbstractString = "")::String
  esc = _webui_escape
  msg_html = isempty(message) ? "" : "<p class=\"notice\">$(esc(message))</p>"
  options = join(("<option value=\"$(esc(c))\"$(c == case ? " selected" : "")>$(esc(c))</option>" for c in cases), "")
  selector = "<form method=\"get\" action=\"/powerflow/contingency-weights\" class=\"panel\"><label>Case <select name=\"case\" onchange=\"this.form.submit()\">$(options)</select></label> <noscript><button type=\"submit\">Load</button></noscript></form>"
  if isempty(case)
    return _webui_layout("N-1 weights", string(selector, msg_html, "<p>Select a case to edit its N-1 contingency weights. Weights only reorder the severity ranking; they never skip a case.</p>"); show_back = true)
  end
  return _webui_layout("N-1 weights: $(case)", string(selector, _webui_weights_editor_fragment(; case, elements, stored, raw_text, message, filter, total_count, net_error)); show_back = true)
end

"""
    _webui_weights_editor_fragment(; case, elements, stored, raw_text, message, filter, total_count, net_error) -> String

The N-1 weights editor itself (upload/download, seeded table, raw CSV),
without page selector and layout: shared by the standalone
/powerflow/contingency-weights page and the Runs page's weights tab.
The tab lazy-loads this fragment through the
standalone route with fragment=1, because seeding the element names
builds the net, which is too expensive for every Runs-page render; the
fragment stays script-free so injecting it is safe.
"""
function _webui_weights_editor_fragment(; case::AbstractString, elements::AbstractVector{<:AbstractString} = String[], stored::AbstractDict = Dict{String,Float64}(), raw_text::AbstractString = "", message::AbstractString = "", filter::AbstractString = "", total_count::Int = 0, net_error::AbstractString = "")::String
  esc = _webui_escape
  msg_html = isempty(message) ? "" : "<p class=\"notice\">$(esc(message))</p>"
  cesc = esc(case)
  cenc = _webui_urlencode(case)
  upload = "<section class=\"panel\"><h2>Upload / download</h2><form method=\"post\" action=\"/powerflow/contingency-weights/upload\" enctype=\"multipart/form-data\"><input type=\"hidden\" name=\"casefile\" value=\"$(cesc)\">$(_webui_file_input("weights_file"; accept = ".csv", required = true)) <button type=\"submit\">Upload (replaces existing)</button></form><p><a href=\"/powerflow/contingency-weights/download?case=$(cenc)\">download current file</a></p><form method=\"post\" action=\"/powerflow/contingency-weights/reset\"><input type=\"hidden\" name=\"casefile\" value=\"$(cesc)\"><button type=\"submit\">reset (delete the weight file)</button></form></section>"
  table_html = if !isempty(net_error)
    "<section class=\"panel\"><h2>Weights table</h2><p class=\"notice\">Element names could not be listed for this case ($(esc(net_error))). Edit the raw CSV below or upload a file.</p></section>"
  else
    rows = join(("<tr><td>$(esc(e))</td><td><input type=\"hidden\" name=\"element\" value=\"$(esc(e))\"><input name=\"weight\" type=\"number\" step=\"any\" min=\"0\" value=\"$(get(stored, e, 1.0))\"></td></tr>" for e in elements), "")
    cap_note = length(elements) < total_count ? "<p class=\"notice\">Showing $(length(elements)) of $(total_count) elements; use the filter or edit the raw CSV.</p>" : ""
    filter_form = "<form method=\"get\" action=\"/powerflow/contingency-weights\"><input type=\"hidden\" name=\"case\" value=\"$(cesc)\"><label>Filter by name <input name=\"filter\" value=\"$(esc(filter))\"></label> <button type=\"submit\">Filter</button></form>"
    "<section class=\"panel\"><h2>Weights table ($(total_count) elements)</h2>$(filter_form)$(cap_note)<form method=\"post\" action=\"/powerflow/contingency-weights/save\"><input type=\"hidden\" name=\"casefile\" value=\"$(cesc)\"><table><thead><tr><th>element</th><th>weight</th></tr></thead><tbody>$(rows)</tbody></table><button type=\"submit\">Save table (rows at 1.0 are omitted)</button></form></section>"
  end
  textarea = "<section class=\"panel\"><h2>Raw CSV</h2><form method=\"post\" action=\"/powerflow/contingency-weights/save\"><input type=\"hidden\" name=\"casefile\" value=\"$(cesc)\"><textarea name=\"weights_text\" rows=\"12\" cols=\"64\">$(esc(raw_text))</textarea><br><button type=\"submit\">Save raw CSV</button></form></section>"
  return string(msg_html, upload, table_html, textarea)
end

# Scenario editor page: SCF cases only; a list of the case file's scenarios (name,
# weight, op count; edit / duplicate / delete / new) and a scenario form
# with op rows (op, target, component filtered by class, then the fields
# the op needs). Validation is server side; errors arrive as `error_text`
# with scenario name and op index and render next to the form. Saving
# writes the scenarios block into the SCF through the existing writer;
# nothing is kept in the browser.
function render_scenarios_editor(;
  case::AbstractString,
  cases::AbstractVector{<:AbstractString},
  scenarios::AbstractVector = [],
  component_options::AbstractVector = [],
  form_scenario = nothing,
  original_name::AbstractString = "",
  message::AbstractString = "",
  error_text::AbstractString = "",
  file_digest::AbstractString = "",
)::String
  esc = _webui_escape
  msg_html = isempty(message) ? "" : "<p class=\"notice\">$(esc(message))</p>"
  err_html = isempty(error_text) ? "" : "<p class=\"notice error scenario-error\">$(esc(error_text))</p>"
  options = join(("<option value=\"$(esc(c))\"$(c == case ? " selected" : "")>$(esc(c))</option>" for c in cases), "")
  selector = "<form method=\"get\" action=\"/powerflow/scenarios\" class=\"panel\"><label>SCF case <select name=\"case\" onchange=\"this.form.submit()\">$(options)</select></label> <noscript><button type=\"submit\">Load</button></noscript></form>"
  if isempty(case)
    return _webui_layout("Scenarios", string(selector, msg_html, "<p>Select an SCF case (.scf.json) to edit its scenarios block. Scenarios need an SCF case; export other formats as SCF first.</p>"); show_back = true)
  end
  return _webui_layout("Scenarios: $(case)", string(selector, _webui_scenarios_editor_fragment(; case, scenarios, component_options, form_scenario, original_name, message, error_text, file_digest)); show_back = true)
end

"""
    _webui_scenarios_editor_fragment(; case, scenarios, component_options, form_scenario, original_name, message, error_text, file_digest) -> String

The scenario editor itself (list plus op form and its row-wiring script),
without page selector and layout: shared by the standalone
/powerflow/scenarios page and the Runs page's scenario tab.
Embedded server-side because the script must arrive with the
initial page (fetched scripts stay inert).
"""
function _webui_scenarios_editor_fragment(;
  case::AbstractString,
  scenarios::AbstractVector = [],
  component_options::AbstractVector = [],
  form_scenario = nothing,
  original_name::AbstractString = "",
  message::AbstractString = "",
  error_text::AbstractString = "",
  file_digest::AbstractString = "",
)::String
  esc = _webui_escape
  msg_html = isempty(message) ? "" : "<p class=\"notice\">$(esc(message))</p>"
  err_html = isempty(error_text) ? "" : "<p class=\"notice error scenario-error\">$(esc(error_text))</p>"
  cesc = esc(case)
  cenc = _webui_urlencode(case)
  list_rows = join((begin
    n = esc(String(s.name))
    ne = _webui_urlencode(String(s.name))
    string(
      "<tr><td>$(n)</td><td>$(s.weight)</td><td>$(length(s.ops))</td><td>",
      "<a href=\"/powerflow/scenarios?case=$(cenc)&scenario=$(ne)\">edit</a> ",
      "<a href=\"/powerflow/scenarios?case=$(cenc)&scenario=$(ne)&mode=duplicate\">duplicate</a> ",
      "<form class=\"inline-form\" method=\"post\" action=\"/powerflow/scenarios/delete\"><input type=\"hidden\" name=\"casefile\" value=\"$(cesc)\"><input type=\"hidden\" name=\"scenario\" value=\"$(n)\"><input type=\"hidden\" name=\"file_digest\" value=\"$(esc(file_digest))\"><button type=\"submit\">delete</button></form>",
      "</td></tr>",
    )
  end for s in scenarios), "")
  list_html = string(
    "<section class=\"panel\"><h2>Scenarios in $(cesc) ($(length(scenarios)))</h2>",
    isempty(scenarios) ? "<p>The case carries no scenarios block yet.</p>" : "<table><thead><tr><th>name</th><th>weight</th><th>ops</th><th>actions</th></tr></thead><tbody>$(list_rows)</tbody></table>",
    "<p><a href=\"/powerflow/scenarios?case=$(cenc)\">new scenario</a> | run from the main page with scenario source \"case file scenarios\"</p></section>",
  )
  comp_opts_html = join(("<option value=\"$(id)\" data-class=\"$(cls)\">$(esc(labeltext))</option>" for (cls, id, labeltext) in component_options), "")
  fs_name = form_scenario === nothing ? "" : String(form_scenario.name)
  fs_weight = form_scenario === nothing ? 1.0 : form_scenario.weight
  fs_ops = form_scenario === nothing ? [nothing] : (isempty(form_scenario.ops) ? [nothing] : form_scenario.ops)
  op_row(op) = begin
    sel(v, w) = v == w ? " selected" : ""
    o = op === nothing ? :status : op.op
    t = op === nothing ? :branch : op.target
    id = op === nothing ? nothing : op.id
    f = op === nothing ? nothing : op.field
    v = op === nothing ? nothing : op.value
    fa = op === nothing ? nothing : op.factor
    string(
      "<tr class=\"scenario-op-row\">",
      "<td><select name=\"op_op\"><option value=\"status\"$(sel(o, :status))>status</option><option value=\"set\"$(sel(o, :set))>set</option><option value=\"scale\"$(sel(o, :scale))>scale</option></select></td>",
      "<td><select name=\"op_target\" class=\"op-target\">",
      join(("<option value=\"$(cls)\"$(sel(t, cls))>$(cls)</option>" for cls in (:branch, :transformer, :generator, :load, :shunt, :link, :external_grid)), ""),
      "</select></td>",
      "<td><select name=\"op_component\" class=\"op-component\"><option value=\"\"></option>",
      join(("<option value=\"$(cid)\" data-class=\"$(cls)\"$(id == cid ? " selected" : "")>$(esc(labeltext))</option>" for (cls, cid, labeltext) in component_options), ""),
      "</select></td>",
      "<td><select name=\"op_field\"><option value=\"\"></option>",
      join(("<option value=\"$(fld)\"$(sel(f, fld))>$(fld)</option>" for fld in (:p, :q, :vm_pu, :tap_pos, :b_pu, :angle_deg)), ""),
      "</select></td>",
      "<td><input name=\"op_value\" type=\"number\" step=\"any\" value=\"$(v === nothing ? "" : v)\" placeholder=\"value\"></td>",
      "<td><input name=\"op_factor\" type=\"number\" step=\"any\" value=\"$(fa === nothing ? "" : fa)\" placeholder=\"factor\"></td>",
      "<td><button type=\"button\" class=\"op-remove\" onclick=\"scenarioRemoveRow(this)\">remove</button></td>",
      "</tr>",
    )
  end
  op_rows = join((op_row(op) for op in fs_ops), "")
  form_html = string(
    "<section class=\"panel\"><h2>",
    isempty(original_name) ? "New scenario" : "Edit scenario: $(esc(original_name))",
    "</h2>$(err_html)<form method=\"post\" action=\"/powerflow/scenarios/save\">",
    "<input type=\"hidden\" name=\"casefile\" value=\"$(cesc)\">",
    "<input type=\"hidden\" name=\"original_name\" value=\"$(esc(original_name))\">",
    "<input type=\"hidden\" name=\"file_digest\" value=\"$(esc(file_digest))\">",
    "<label>Name <input name=\"scenario_name\" value=\"$(esc(fs_name))\" required></label> ",
    "<label>Weight <input name=\"scenario_weight\" type=\"number\" step=\"any\" min=\"0\" value=\"$(fs_weight)\"></label>",
    "<table class=\"scenario-ops\"><thead><tr><th>op</th><th>target</th><th>component</th><th>field (set)</th><th>value</th><th>factor (scale)</th><th></th></tr></thead><tbody id=\"scenario-op-rows\">$(op_rows)</tbody></table>",
    "<button type=\"button\" onclick=\"scenarioAddRow()\">add row</button> ",
    "<button type=\"submit\">Save into case file</button>",
    "</form></section>",
    # the component select filters by the row's target class; without
    # JavaScript the full list stays selectable and the server validates
    "<script>function scenarioFilterRow(row){var t=row.querySelector('.op-target').value;row.querySelectorAll('.op-component option').forEach(function(o){o.hidden=o.value!==''&&o.getAttribute('data-class')!==t;});}function scenarioWireRow(row){row.querySelector('.op-target').addEventListener('change',function(){scenarioFilterRow(row);});scenarioFilterRow(row);}function scenarioAddRow(){var body=document.getElementById('scenario-op-rows');var row=body.rows[0].cloneNode(true);row.querySelectorAll('input').forEach(function(i){i.value='';});scenarioWireRow(row);body.appendChild(row);}function scenarioRemoveRow(btn){var body=document.getElementById('scenario-op-rows');if(body.rows.length>1){btn.closest('tr').remove();}}document.querySelectorAll('#scenario-op-rows tr').forEach(scenarioWireRow);</script>",
  )
  return string(msg_html, list_html, form_html)
end

# Import-analysis runs: one summary row with the verdict and the gap counts.
# Returns nothing for other runs.
function _webui_import_analysis_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  get(metadata, "run_mode", "") == "import_analysis" || return nothing
  missing_deps = get(metadata, "import_analysis_missing_dependencies", 0)
  unresolved = get(metadata, "import_analysis_unresolved_refs", 0)
  verdict = string(get(metadata, "import_analysis_verdict", ""))
  not_importable = string(get(result, "reason", "")) == "import_analysis_not_importable"
  badge = if not_importable
    "<span class=\"status-badge status-error\">not importable: $(missing_deps) missing dependency(ies) · $(unresolved) unresolved reference(s)</span>"
  elseif unresolved isa Real && unresolved > 0
    "<span class=\"status-badge status-warning\">importable · $(unresolved) non-fatal unresolved reference(s)</span>"
  else
    "<span class=\"status-badge status-success\">importable</span>"
  end
  text = isempty(verdict) ? "" : " <code>" * _webui_escape(verdict) * "</code>"
  return badge * text
end

# Optional CGMES export artifact: one summary row from the run metadata.
# Export notices (per-unit content the profiles cannot carry, e.g. a dropped
# transformer phase shift) render as a warning badge so a partial export is
# never mistaken for a full one.
# Returns nothing when the run did not request the export.
function _webui_cgmes_export_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  status = get(metadata, "cgmes_export_status", nothing)
  status === nothing && return nothing
  status = string(status)
  if status == "completed"
    text = string(get(metadata, "cgmes_export_files", ""))
    sc_lines = get(metadata, "cgmes_export_sc_lines", 0)
    sc_lines isa Real && sc_lines > 0 && (text = string(text, " · zero-sequence data on ", Int(sc_lines), " line(s)"))
    notices = string(get(metadata, "cgmes_export_notices", ""))
    badge = isempty(notices) ? "" : " <span class=\"status-badge status-warning\">$(_webui_escape(notices))</span>"
    return "<code>" * _webui_escape(text) * "</code>" * badge
  elseif status == "skipped"
    return "<span class=\"status-badge status-warning\">skipped: $(_webui_escape(string(get(metadata, "cgmes_export_skip_reason", ""))))</span>"
  else
    return "<span class=\"status-badge status-error\">failed: $(_webui_escape(string(get(metadata, "cgmes_export_error", ""))))</span>"
  end
end

# CGMES runs: compact SV-comparison summary from the run metadata (written by
# the mandatory compareWithSV check). Returns nothing for non-CGMES runs,
# the metadata keys only exist on the CGMES path.
function _webui_sv_compare_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  haskey(metadata, "cgmes_sv_compare_status") || return nothing
  status = string(get(metadata, "cgmes_sv_compare_status", "unavailable"))
  fmt = x -> x isa Real && isfinite(x) ? string(round(Float64(x); sigdigits = 3)) : "n/a"
  status == "unavailable" && return "<code>unavailable</code>"
  start_values = string(get(metadata, "cgmes_start_values", "?"))
  ref_offset = get(metadata, "cgmes_sv_compare_va_ref_offset_deg", nothing)
  offset_note = ref_offset isa Real && isfinite(ref_offset) && abs(ref_offset) > 0.01 ? string(" · ref offset ", fmt(ref_offset), "° removed") : ""
  text = string(
    "max|dvm| ", fmt(get(metadata, "cgmes_sv_compare_max_dvm", nothing)), " pu · rms ", fmt(get(metadata, "cgmes_sv_compare_rms_dvm", nothing)),
    " · max|dva| ", fmt(get(metadata, "cgmes_sv_compare_max_dva", nothing)), "° · rms ", fmt(get(metadata, "cgmes_sv_compare_rms_dva", nothing)), "°",
    offset_note,
    " (n=", get(metadata, "cgmes_sv_compare_n", 0), ", ", start_values, " start",
    status == "converged" ? "" : ", " * status,
    ")",
  )
  return "<code>" * _webui_escape(text) * "</code>"
end

## Page title of a finished run: the run KIND, not always "PowerFlow"
## (a state estimation whose result page says "PowerFlow result" reads
## as if the wrong calculation had run, and that is exactly how it was
## reported). The run modes come from the service
## metadata written by the run itself.
function _webui_result_page_title(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  mode = metadata isa AbstractDict ? lowercase(string(get(metadata, "run_mode", ""))) : ""
  mode == "se" && return "State estimation result"
  mode == "se_placement" && return "Measurement placement result"
  mode == "powerflow_se_start" && return "PowerFlow result (started from a state estimate)"
  mode == "short_circuit" && return "Short-circuit result"
  # a run of the case file's scenarios block (the Scenarios button) is no N-1
  if mode == "contingency"
    return string(get(metadata, "contingency_cases_source", "")) == "scenario_file_block" ? "Scenarios result" : "N-1 contingency result"
  end
  mode == "import_analysis" && return "Import analysis result"
  mode == "qsts" && return "QSTS result"
  mode == "diagnose" && return "Diagnostic result"
  return "PowerFlow result"
end

## Method name shown in the run history and on the detail page. Derived
## from the RUN KIND for every kind that does not run a power flow, because
## the history used to fabricate "rectangular" for all of them: a state
## estimation solves weighted least squares, a short circuit is a direct
## IEC 60909 solve, an import analysis solves nothing. Deriving at display
## time also repairs index entries written before the fix.
function _webui_run_method(entry::AbstractDict, stored::AbstractString)
  mode = String(get(entry, "run_mode", ""))
  mode == "se" && return "wls"
  mode == "short_circuit" && return "iec60909"
  mode in ("import_analysis", "se_placement") && return ""
  isempty(stored) ? "rectangular" : String(stored)
end

## Outage counter of a RUNNING N-1 / scenario job: how many outages the
## batch has finished so far. The job snapshot carries
## `progress_done` / `progress_total` once the first outage of the batch
## has finished (see `_update_webui_job_progress!`); before that, and for
## every other run kind, there is no card. The card sits inside
## `main[data-refresh-url]`, so the status poll of `_webui_layout` (fetch
## the re-rendered page every WEBUI_STATUS_AUTO_REFRESH_SECONDS, swap the
## <main>) brings each new count to the browser; no extra script and no
## operation-log line per outage. The data attributes carry the raw
## numbers for anything that wants them without parsing the text.
function _webui_batch_progress_card(result::AbstractDict)
  total = get(result, "progress_total", nothing)
  done = get(result, "progress_done", nothing)
  (total isa Integer && done isa Integer && total > 0) || return nothing
  unit = get(result, "progress_unit", "outages")
  label = unit == "steps" ? "Steps done" : unit == "scenarios" ? "Scenarios done" : "Outages done"
  text = unit == "steps" ? "QSTS: $(done) / $(total) steps" : unit == "scenarios" ? "Scenarios: $(done) / $(total) scenarios" : "N-1: $(done) / $(total) outages"
  return (label, "<strong id=\"batch-progress\" data-progress-done=\"$(done)\" data-progress-total=\"$(total)\">$(_webui_escape(text))</strong>")
end

function render_powerflow_result(result::AbstractDict)::String
  run_id = get(result, "run_id", "")
  rows = join(("<tr><th>$(_webui_escape(field))</th><td>$(_webui_escape(_webui_result_value(result, field)))</td></tr>" for field in _WEBUI_RESULT_FIELDS), "")
  status = lowercase(string(get(result, "status", "unknown")))
  active = status in _WEBUI_ACTIVE_RUN_STATUSES
  diagnose_probe = _webui_is_completed_diagnose(result)
  status_text = diagnose_probe ? "diagnosed" : status
  status_badge = _webui_status_badge(webui_status_class(result), status_text, status)
  final_outcome_value = get(result, "final_outcome", nothing)
  stored_solver = final_outcome_value isa AbstractDict ? String(get(final_outcome_value, "solver", "")) : ""
  meta_for_mode = get(result, "metadata", Dict{String,Any}())
  solver_name = _webui_run_method(meta_for_mode isa AbstractDict ? meta_for_mode : Dict{String,Any}(), stored_solver)
  # The case by name and the phase, up top where a reader looks first. The
  # `casefile`/`resolved_casefile` rows below carried the same path twice and
  # broke the layout; `final_outcome` said nothing a reader could use.
  # The path survives in the tooltip.
  # A live job snapshot carries `nothing` for what the run has not produced
  # yet, and `string(nothing)` is the word "nothing": the card said so during
  # every run and named the case only at the end.
  # First non-empty of the resolved path and the requested one; the requested
  # one is known from the first second.
  text = value -> (value === nothing || value === missing) ? "" : String(strip(string(value)))
  case_path = text(get(result, "resolved_casefile", nothing))
  isempty(case_path) && (case_path = text(get(result, "casefile", nothing)))
  case_card = ("Case", "<code title=\"$(_webui_escape(case_path))\">$(_webui_escape(isempty(case_path) ? "n/a" : basename(case_path)))</code>")
  phase = text(get(result, "current_phase", nothing))
  isempty(phase) && (phase = text(get(result, "last_phase", nothing)))
  isempty(phase) && (phase = "n/a")
  phase_card = ("Phase", "<code>$(_webui_escape(phase))</code>")
  summary_rows = if active
    live = Any[("Run status", status_badge), case_card, phase_card, ("Elapsed time", "<strong>$(_webui_escape(_format_elapsed_duration(_webui_elapsed_seconds(result, active))))</strong>")]
    progress_card = _webui_batch_progress_card(result)
    progress_card === nothing || push!(live, progress_card)
    Tuple(live)
  else
    base = [("Run status", status_badge), case_card, phase_card, ("Solver", "<code>$(_webui_escape(solver_name))</code>")]
    solver_name == "dc" && push!(base, ("Model", "<span class=\"status-badge status-info\">DC solution</span>"))
    solver_elapsed = _webui_solver_elapsed_seconds(result)
    solver_elapsed === nothing || push!(base, ("Solver time", "<strong>$(_webui_escape(_format_elapsed_duration(solver_elapsed)))</strong>"))
    push!(base, ("Total time", "<strong>$(_webui_escape(_format_elapsed_duration(_webui_total_elapsed_seconds(result))))</strong>"))
    wrong_branch_badge = _webui_wrong_branch_badge(result)
    wrong_branch_badge === nothing || push!(base, ("Wrong-branch check", wrong_branch_badge))
    control_summary = _webui_control_summary(result)
    control_summary === nothing || push!(base, ("Controllers", "<code>$(_webui_escape(control_summary))</code>"))
    sv_summary = _webui_sv_compare_summary(result)
    sv_summary === nothing || push!(base, ("SV comparison", sv_summary))
    sc_summary = _webui_short_circuit_summary(result)
    sc_summary === nothing || push!(base, ("Short circuit", sc_summary))
    ia_summary = _webui_import_analysis_summary(result)
    ia_summary === nothing || push!(base, ("Import analysis", ia_summary))
    contingency_summary = _webui_contingency_summary(result)
    contingency_summary === nothing || push!(base, ("Contingency (N-1)", contingency_summary))
    qsts_summary = _webui_qsts_summary(result)
    qsts_summary === nothing || push!(base, ("QSTS", qsts_summary))
    cgmes_export_summary = _webui_cgmes_export_summary(result)
    cgmes_export_summary === nothing || push!(base, ("CGMES export", cgmes_export_summary))
    auto_summary = _webui_auto_mode_summary(result)
    auto_summary === nothing || push!(base, ("Auto mode", auto_summary))
    rescue_summary = _webui_rescue_summary(result)
    rescue_summary === nothing || push!(base, ("Rescue", rescue_summary))
    se_summary = _webui_se_summary(result)
    se_summary === nothing || push!(base, ("State estimation", se_summary))
    se_start_summary = _webui_se_start_summary(result)
    se_start_summary === nothing || push!(base, ("SE-started PF", se_start_summary))
    Tuple(base)
  end
  result_summary = "<div class=\"result-summary\">" * join(("<div$(label in ("Elapsed time", "Solver time", "Total time") ? " class=\"runtime-card\"" : "")><span class=\"summary-label\">$(label)</span>$(value)</div>" for (label, value) in summary_rows), "") * "</div>"
  abort_form = status in ("queued", "running") ? "<form method=\"post\" action=\"/powerflow/abort/$(_webui_urlencode(run_id))\"><button type=\"submit\" class=\"danger-button\">Abort run</button></form>" : ""
  active_hint = active ? "<p class=\"status-refresh-hint\">This page refreshes automatically while the run is active.</p>" : ""
  abort_hint = status == "aborting" ? "<p>Aborting requested. Current phase: <code>$(_webui_escape(get(result, "current_phase", "unknown")))</code>.</p><p>This phase may need to finish before cancellation is observed.</p>" : ""
  hard_reset =
    status == "aborting" && get(result, "hard_reset_available", false) ?
    "<div class=\"alert warning\"><p>Abort is still pending. The calculation may be in a non-interruptible numerical call.</p><form method=\"post\" action=\"/powerflow/hard-reset/$(_webui_urlencode(run_id))\"><button type=\"submit\" class=\"danger-button\">Hard reset Web UI</button></form></div>" :
    ""
  interrupted =
    status in ("aborted_unknown", "interrupted_unknown") ?
    "<div class=\"alert warning\"><p>Run state was recovered after Web UI restart.</p><p>Last known phase: <code>$(_webui_escape(get(result, "last_phase", get(result, "current_phase", "unknown"))))</code>.</p><p>No live solver task is attached anymore. Partial artifacts may be available.</p></div>" :
    ""
  # bad data must be findable in one click: a direct download of the
  # verdict per measurement row of an SE run (residual, normalized
  # residual, eliminated, reason)
  bad_data_link = begin
    od = String(get(result, "output_dir", ""))
    !isempty(od) && isfile(joinpath(od, "measurements_verdict.csv")) ? "<a class=\"button\" href=\"/powerflow/artifact/$(_webui_urlencode(run_id))/measurements_verdict.csv\">Verdict per measurement (measurements_verdict.csv)</a>" : ""
  end
  # the line diagram with the values of this run, for the formats that can
  # carry a layout (SCF, CGMES)
  diagram_link = begin
    ext = lowercase(splitext(case_path)[2])
    !active && !isempty(case_path) && (ext in (".json", ".zip", ".xml") || isdir(case_path)) ? "<a class=\"button\" href=\"/powerflow/result/$(_webui_urlencode(run_id))/line-diagram\" target=\"_blank\">Line diagram</a>" : ""
  end
  links =
    isempty(String(run_id)) ? "" :
    "$(abort_hint)$(hard_reset)$(interrupted)<div class=\"actions\">$(abort_form)<a class=\"button\" href=\"/powerflow/artifacts/$(_webui_urlencode(run_id))\">View artifacts</a>$(diagram_link)$(bad_data_link)<a class=\"button\" href=\"/powerflow/artifact-zip/$(_webui_urlencode(run_id))\">Download all artifacts as ZIP</a><a class=\"button\" href=\"/powerflow/result/$(_webui_urlencode(run_id))\">Refresh status</a></div>"
  refresh_url = active && !isempty(String(run_id)) ? "/powerflow/result/$(_webui_urlencode(run_id))?autorefresh=1" : nothing
  save_section = active ? "" : _webui_case_settings_save_section(result)
  se_tap_section = active ? "" : _webui_se_tap_section(result)
  se_sigma_section = active ? "" : _webui_se_sigma_level_section(result)
  se_topology_section = active ? "" : _webui_se_topology_section(result)
  se_chain_section = active ? "" : _webui_se_chain_section(result)
  se_observability_section = active ? "" : _webui_se_observability_section(result)
  se_multi_area_section = active ? "" : _webui_se_multi_area_section(result)
  se_placement_section = active ? "" : _webui_se_placement_section(result)
  n1_table_section = active ? "" : _webui_contingency_table_section(result)
  qsts_section = active ? "" : _webui_qsts_section(result)
  metadata = get(result, "metadata", Dict{String,Any}())
  override_source = String(get(result, "config_override_source", get(metadata, "config_override_source", "")))
  runtime_notice = override_source == "user_yaml" ? "<div class=\"alert warning\"><strong>Web UI settings ignored.</strong> This run used YAML/default configuration values because the run was submitted with Web UI settings ignored.</div>" : ""
  # A diagnose run is a one-step residual probe. Without this line the page
  # reads like a crashed power flow, and the residual it measured (which IS
  # the answer) looks like the symptom of one.
  diagnose_probe && (runtime_notice *= "<div class=\"alert info\"><strong>This is a diagnosis, not a solve.</strong> The self-check takes exactly one step from the case's own stored voltages (<code>max_iter = 1</code>, no rescue, Q-limit handling off), so a remaining residual is the RESULT and not a failure. The numbers below therefore show one iteration and a non-zero mismatch by design; <code>diagnose.log</code> names the worst bus and what to do about it.</div>")
  return _webui_layout(_webui_result_page_title(result), "<section class=\"panel\">$(result_summary)$(runtime_notice)<table class=\"details\">$(rows)</table>$(active_hint)$(links)$(se_chain_section)</section>$(se_observability_section)$(se_multi_area_section)$(se_placement_section)$(n1_table_section)$(qsts_section)$(se_tap_section)$(se_sigma_section)$(se_topology_section)$(save_section)"; show_back = true, refresh_url)
end

# N-1 / scenario result table on the run result page: the browser must show WHICH case was
# screened, not only a count. Rows come from the run's contingency_n1.csv
# (14 classic columns, or 16 with the screening pair), ranked like
# printContingencyResults (failures first, then severity descending); the
# CSV artifact keeps input order and is linked as the complete list. A row
# with a screening estimate gets an always-visible detail line (no
# JavaScript): for a screened row the values ARE the one-step estimate,
# for a flagged row the estimate stands next to the full-run values.
# Renders for every case format; only the scenario editor is SCF-only.
const _WEBUI_CONTINGENCY_TABLE_MAX_ROWS = 100

function _webui_contingency_table_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  get(metadata, "run_mode", "") == "contingency" || return ""
  od = String(get(result, "output_dir", ""))
  csv_path = isempty(od) ? "" : joinpath(od, "contingency_n1.csv")
  isfile(csv_path) || return ""
  # The writer's delimiter/decimal/thousands separators follow
  # output.csv_format (issue #376) instead of a hardcoded semicolon;
  # _webui_compare_csv_table already sniffs and quote-splits all three
  # formats correctly (used for the detailed-CSV comparison pages), so this
  # table reuses it instead of a second, weaker hand-rolled parser.
  table = _webui_compare_csv_table(csv_path)
  table === nothing && return ""
  has_screening = !isempty(table.rows) && haskey(first(table.rows), "screened")
  esc = _webui_escape
  parsenum(s) = _webui_compare_number(s, table.decimal, table.thousands)
  rows = NamedTuple[]
  for row in table.rows
    sev = parsenum(get(row, "severity", ""))
    push!(rows, (
      name = get(row, "name", ""), kind = get(row, "kind", ""), elements = get(row, "elements", ""),
      overloads = get(row, "overloads", ""), violations = get(row, "voltage_violations", ""),
      weight = get(row, "weight", ""), converged = get(row, "converged", "") == "true",
      iterations = get(row, "iterations", ""), start_used = get(row, "start_used", ""),
      min_vm = get(row, "min_vm_pu", ""), max_vm = get(row, "max_vm_pu", ""), max_loading = get(row, "max_branch_loading_pct", ""),
      severity = sev === nothing ? NaN : sev,
      island_count = get(row, "island_count", ""), shed = get(row, "shed_load_mw", ""), error = get(row, "error", ""),
      screened = has_screening && get(row, "screened", "") == "true",
      estimate = has_screening ? get(row, "screening_estimate", "") : "",
    ))
  end
  isempty(rows) && return ""
  # failures first, then severity descending, the printContingencyResults rank
  sort!(rows; by = r -> (isnan(r.severity) ? -Inf : -r.severity))
  shown = first(rows, _WEBUI_CONTINGENCY_TABLE_MAX_ROWS)
  fmtnum(s) = begin
    v = parsenum(s)
    v === nothing ? esc(s) : (isnan(v) ? "-" : string(round(v; digits = 4)))
  end
  ncols = 12 + (has_screening ? 1 : 0)
  body = join((begin
    detail = if !isempty(r.estimate)
      est = split(r.estimate, '|')
      est_text = length(est) == 3 ? "max loading $(fmtnum(String(est[1]))) %, vmin $(fmtnum(String(est[2]))) pu, vmax $(fmtnum(String(est[3]))) pu" : esc(r.estimate)
      note = r.screened ? "screened: the row values ARE this one-step estimate (no full solve)" : "flagged: estimate before the full run was $(est_text)"
      "<tr class=\"n1-detail\"><td></td><td colspan=\"$(ncols - 1)\">$(note)</td></tr>"
    else
      ""
    end
    string(
      "<tr class=\"", r.converged ? "n1-row" : "n1-row n1-failed", "\">",
      "<td>$(esc(r.name))</td><td>$(esc(r.kind))</td><td>$(fmtnum(r.weight))</td><td>$(r.converged ? "yes" : "NO")</td><td>$(esc(r.iterations))</td><td>$(esc(r.start_used))</td>",
      "<td>$(fmtnum(r.min_vm))</td><td>$(fmtnum(r.max_vm))</td><td>$(fmtnum(r.max_loading))</td><td>$(fmtnum(string(r.severity)))</td>",
      "<td>$(esc(r.island_count))</td><td>$(fmtnum(r.shed))</td>",
      has_screening ? "<td class=\"n1-screened\">$(r.screened ? "yes" : "")</td>" : "",
      isempty(r.error) ? "" : "</tr><tr class=\"n1-detail n1-error\"><td></td><td colspan=\"$(ncols - 1)\">$(esc(r.error))</td>",
      "</tr>",
      _webui_contingency_detail_row(r, ncols),
      detail,
    )
  end for r in shown), "")
  run_id = String(get(result, "run_id", ""))
  csv_link = isempty(run_id) ? "contingency_n1.csv" : "<a href=\"/powerflow/artifact/$(_webui_urlencode(run_id))/contingency_n1.csv\">contingency_n1.csv</a>"
  cap_note = length(rows) > length(shown) ? " Showing the $(length(shown)) worst of $(length(rows)) rows;" : ""
  header_cells = string(
    "<th>case</th><th>kind</th><th>weight</th><th>converged</th><th>iter</th><th>start</th><th>Vmin [pu]</th><th>Vmax [pu]</th><th>loading [%]</th><th>severity</th><th>islands</th><th>shed [MW]</th>",
    has_screening ? "<th>screened</th>" : "",
  )
  return string(
    "<section class=\"panel n1-result-table\"><h2>", string(get(metadata, "contingency_cases_source", "")) == "scenario_file_block" ? "Scenario results" : "N-1 results", "</h2>",
    "<p>Rows ranked by severity, failures first.$(cap_note) the complete list in input order is the CSV artifact $(csv_link).</p>",
    "<div class=\"table-scroll\"><table><thead><tr>", header_cells, "</tr></thead><tbody>", body, "</tbody></table></div></section>",
  )
end

# a count or an energy of the QSTS metadata as text
_webui_qsts_num(x) = x isa Real ? (isinteger(x) ? string(Int(x)) : string(round(Float64(x); sigdigits = 4))) : "n/a"

# The summary row of a QSTS run on the result page: mode, solved and failed
# steps, switches and hunting (sequential only), steps with a violation and
# the loss energy, from the metadata the service wrote.
function _webui_qsts_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  get(metadata, "run_mode", "") == "qsts" || return nothing
  haskey(metadata, "qsts_steps") || return nothing
  mode = string(get(metadata, "qsts_mode", ""))
  parts = String[string(mode, ": ", _webui_qsts_num(get(metadata, "qsts_solved", nothing)), "/", _webui_qsts_num(get(metadata, "qsts_steps", nothing)), " steps solved, ",
                        _webui_qsts_num(get(metadata, "qsts_failed", nothing)), " failed")]
  if mode == "sequential"
    push!(parts, string(_webui_qsts_num(get(metadata, "qsts_switch_total", nothing)), " switches"))
    push!(parts, string(_webui_qsts_num(get(metadata, "qsts_hunting_total", nothing)), " hunting"))
  end
  push!(parts, string(_webui_qsts_num(get(metadata, "qsts_violation_steps", nothing)), " steps with violations"))
  loss = get(metadata, "qsts_loss_energy_mwh", nothing)
  push!(parts, loss isa Real ? string("loss energy ", _webui_qsts_num(loss), " MWh") : "loss energy n/a")
  failed = get(metadata, "qsts_failed", 0)
  badge = failed isa Real && failed > 0 ? " <span class=\"status-badge status-warning\">$(Int(failed)) failed step(s)</span>" : ""
  return "<code>" * _webui_escape(join(parts, ", ")) * "</code>" * badge
end

# The QSTS section of the result page: switch counts and hunting per
# controller, the notes, the time series chart with element and quantity
# choice, and the result files. The chart data is the element view
# qsts_view.json of the run (written by the service); the charts are drawn
# by the renderer of qstsChart, inline so the point tooltips work.
function _webui_qsts_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  get(metadata, "run_mode", "") == "qsts" || return ""
  od = String(get(result, "output_dir", ""))
  run_id = String(get(result, "run_id", ""))
  view_path = isempty(od) ? "" : joinpath(od, _QSTS_VIEW_FILE)
  isfile(view_path) || return ""
  esc = _webui_escape
  view = try
    scf_json_parse(read(view_path, String))
  catch err
    # the reader names a broken file with an ArgumentError (byte position)
    err isa ArgumentError || rethrow()
    return "<section class=\"panel qsts-result\"><h2>QSTS</h2><p class=\"alert warning\">$(esc(_QSTS_VIEW_FILE)) could not be read: $(esc(sprint(showerror, err)))</p></section>"
  end
  # controllers in the order of the run: switch counts and hunting
  switches = get(metadata, "qsts_switch_counts", Dict{String,Any}())
  hunting = get(metadata, "qsts_hunting", Dict{String,Any}())
  ctl_rows = join(("<tr><td>$(esc(string(el["name"])))</td><td><code>$(esc(string(el["id"])))</code></td><td>$(_webui_qsts_num(get(switches, string(el["id"]), nothing)))</td><td>$(_webui_qsts_num(get(hunting, string(el["id"]), nothing)))</td></tr>"
                   for el in view["elements"] if el["kind"] == "controller"), "")
  ctl_html = isempty(ctl_rows) ? "<p>No tap or bank controller in this run.</p>" :
    "<table><thead><tr><th>controller</th><th>id</th><th>switches</th><th>hunting</th></tr></thead><tbody>$(ctl_rows)</tbody></table>"
  string(get(metadata, "qsts_mode", "")) == "snapshots" && (ctl_html *= "<p>A snapshot run solves every step on its own; it counts no switching.</p>")
  control_file = string(get(metadata, "qsts_control_file", ""))
  # a run written before the key existed counts as one with controllers
  controls_used = get(metadata, "qsts_controls_used", true) !== false
  control_html = if !controls_used
    what = isempty(control_file) ? "The controllers of the case file" : "The controllers of <code>$(esc(control_file))</code>"
    "<p>$(what) are not used: a snapshot run without <code>qsts.snapshot_controls</code> runs without controllers.</p>"
  elseif isempty(control_file)
    "<p>No companion control file; the controllers of the case file only.</p>"
  else
    "<p>Controllers from <code>$(esc(control_file))</code>.</p>"
  end
  notes = get(metadata, "qsts_notes", Any[])
  notes_html = notes isa AbstractVector && !isempty(notes) ? "<h3>Notes</h3><ul>" * join(("<li>$(esc(string(n)))</li>" for n in notes), "") * "</ul>" : ""
  # the chart: element and quantity choice, the default charts inline
  defaults = get(metadata, "qsts_default_charts", Any[])
  first_chart = defaults isa AbstractVector && !isempty(defaults) ? defaults[1] : nothing
  sel_element = first_chart === nothing ? "" : string(first_chart[1])
  sel_quantity = first_chart === nothing ? "" : string(first_chart[2])
  element_label(el) = begin
    id = string(el["id"])
    isempty(id) ? "run (step quantities)" : string(el["kind"], ": ", el["name"], el["name"] == id ? "" : string(" (", id, ")"))
  end
  options = join((begin
    qs = String[string(q) for q in el["quantities"]]
    "<option value=\"$(esc(string(el["id"])))\" data-quantities=\"$(esc(join(qs, ",")))\"$(string(el["id"]) == sel_element ? " selected" : "")>$(esc(element_label(el)))</option>"
  end for el in view["elements"] if !isempty(el["quantities"])), "")
  sel_idx = findfirst(el -> string(el["id"]) == sel_element, view["elements"])
  sel_quantities = sel_idx === nothing ? String[] : String[string(q) for q in view["elements"][sel_idx]["quantities"]]
  q_options = join(("<option value=\"$(esc(q))\"$(q == sel_quantity ? " selected" : "")>$(esc(q))</option>" for q in sel_quantities), "")
  charts = String[]
  for d in (defaults isa AbstractVector ? defaults : Any[])
    svg = _qsts_view_chart_svg(view, string(d[1]), string(d[2]))
    svg === nothing || push!(charts, svg)
  end
  chart_route = "/powerflow/result/$(_webui_urlencode(run_id))/qsts-chart"
  form_html = "<form class=\"qsts-chart-form\" method=\"get\" action=\"$(esc(chart_route))\" data-qsts-chart-form><label>Element <select name=\"element\" data-qsts-element>$(options)</select></label> <label>Quantity <select name=\"quantity\" data-qsts-quantity>$(q_options)</select></label> <button type=\"submit\">Show</button></form>"
  chart_html = "<div class=\"qsts-chart\" data-qsts-chart>$(join(charts, ""))</div>"
  # the result files: the CSV files open in the CSV view
  files = String["qsts_values.csv", "qsts_steps.csv", "qsts_elements.csv", "qsts_switching.csv", "qsts_metrics.csv", "qsts_manifest.json", _QSTS_OVERVIEW_FILE, _QSTS_VIEW_FILE]
  file_links = join(("<li><a href=\"/powerflow/artifact/$(_webui_urlencode(run_id))/$(_webui_urlencode(f))\">$(esc(f))</a></li>" for f in files if isfile(joinpath(od, f))), "")
  n_plots = get(metadata, "qsts_plots", 0)
  plots_link = "<li><a href=\"/powerflow/artifacts/$(_webui_urlencode(run_id))\">$(_webui_qsts_num(n_plots)) charts in $(esc(_QSTS_PLOT_DIR))/</a> (one per element with its main quantity)</li>"
  script = """
<script>
document.addEventListener('DOMContentLoaded', function () {
  const form = document.querySelector('[data-qsts-chart-form]');
  if (form === null) return;
  const element = form.querySelector('[data-qsts-element]');
  const quantity = form.querySelector('[data-qsts-quantity]');
  const chart = document.querySelector('[data-qsts-chart]');
  // the quantity list follows the element: each option names its quantities
  element.addEventListener('change', function () {
    const option = element.options[element.selectedIndex];
    const names = (option.getAttribute('data-quantities') || '').split(',').filter(function (q) { return q !== ''; });
    quantity.innerHTML = '';
    names.forEach(function (q) {
      const o = document.createElement('option');
      o.value = q;
      o.textContent = q;
      quantity.appendChild(o);
    });
  });
  // the chart arrives as SVG text from the chart route and replaces the
  // shown charts; without script the form opens the SVG itself
  form.addEventListener('submit', function (event) {
    event.preventDefault();
    const url = form.getAttribute('action') + '?element=' + encodeURIComponent(element.value) + '&quantity=' + encodeURIComponent(quantity.value);
    fetch(url).then(function (response) { return response.text(); }).then(function (text) { chart.innerHTML = text; });
  });
});
</script>"""
  return string(
    "<section class=\"panel qsts-result\"><h2>QSTS: ", esc(string(get(metadata, "qsts_series", ""))), "</h2>",
    control_html, ctl_html, notes_html,
    "<h3>Time series</h3>", form_html, chart_html,
    "<h3>Files</h3><ul class=\"qsts-files\">", file_links, plots_link, "</ul>",
    script, "</section>",
  )
end

function render_powerflow_artifacts(run_id::AbstractString, artifacts)::String
  if artifacts isa AbstractDict
    return render_powerflow_result(artifacts)
  end
  rows = join(
    (
      begin
        name = get(artifact, "name", "")
        href = "/powerflow/artifact/$(_webui_urlencode(run_id))/$(_webui_urlencode(name))"
        # a chart opens inside a Web UI page (Back, Download), not as a bare SVG without navigation
        get(artifact, "mime_type", "") == "image/svg+xml" && (href *= "?page=1")
        "<tr><td><a href=\"$(href)\">$(_webui_escape(name))</a></td><td>$(_webui_escape(get(artifact, "kind", "")))</td><td>$(_webui_escape(get(artifact, "mime_type", "")))</td><td>$(_webui_escape(get(artifact, "size_bytes", "")))</td><td>$(_webui_escape(get(artifact, "description", "")))</td></tr>"
      end for artifact in artifacts
    ),
    "",
  )
  table = "<section class=\"panel\"><p>Run <code>$(_webui_escape(run_id))</code></p><p><a class=\"button\" href=\"/powerflow/artifact-zip/$(_webui_urlencode(run_id))\">Download all artifacts as ZIP</a></p><table><thead><tr><th>Name</th><th>Kind</th><th>MIME type</th><th>Bytes</th><th>Description</th></tr></thead><tbody>$(rows)</tbody></table></section>"
  return _webui_layout("Artifacts", table; show_back = true)
end

# Rows a CSV artifact page shows at most. The byte cap of the preview
# (`_WEBUI_ARTIFACT_PREVIEW_BYTES`) already bounds the file; this bounds the
# DOM for files with short rows, where 64 KB is several thousand rows.
const _WEBUI_ARTIFACT_TABLE_ROWS = 2000

# A cell that is a number in any of the three CSV formats (technical,
# excel_de, excel_us): digits with the format's separators, optional exponent.
# Only used to right-align the column, so a false positive costs nothing.
const _WEBUI_CSV_NUMBER_PATTERN = r"^[-+]?\d[\d.,]*([eE][-+]?\d+)?$"

# The number display of the CSV table: significant digits for every
# numeric column, and for power columns optionally a resolution in W, kW or
# MW. Display only: the file, Download and Raw text stay as written.
const _WEBUI_CSV_DEFAULT_DIGITS = 5
const _WEBUI_CSV_MAX_DIGITS = 15
# resolution => factor from the MW-based unit of the file
const _WEBUI_CSV_POWER_FACTORS = Dict("W" => 1.0e6, "kW" => 1.0e3, "MW" => 1.0)
# unit token of a power column => the unit names per resolution
const _WEBUI_CSV_POWER_UNITS = Dict(
  "mw" => Dict("W" => "W", "kW" => "kW", "MW" => "MW"),
  "mvar" => Dict("W" => "var", "kW" => "kvar", "MW" => "Mvar"),
  "mva" => Dict("W" => "VA", "kW" => "kVA", "MW" => "MVA"),
)
# A cell the display may rewrite: the number pattern of the file's own format
# with thousands separators only in groups of three. `_parse_result_csv_number`
# strips separators blindly ("1.5" in a semicolon file reads 15); a cell that
# does not fit here stays verbatim instead of showing a wrong value.
const _WEBUI_CSV_STRICT_NUMBER = Dict(
  ';' => r"^[-+]?(\d{1,3}(\.\d{3})+|\d+)(,\d+)?([eE][-+]?\d+)?$",
  ',' => r"^[-+]?(\d{1,3}(,\d{3})+|\d+)(\.\d+)?([eE][-+]?\d+)?$",
)

# The spreadsheet functions of the CSV table that need no server round trip:
# column width (drag the right edge of a header cell, double click for the
# natural width), hiding columns (button in the header or the Columns list),
# hiding rows (row checkboxes, Hide selected rows) and the row filter (rows
# that contain a text, ignoring case, in any cell). Sorting and the number
# display stay on the server, so a reload has to keep the choice:
#   - hidden columns travel as `hide=` in the query; the script writes it into
#     the address, the sort links, the Raw text link and the Apply form;
#   - hidden rows and the filter text are kept per page in sessionStorage
#     (this tab only), keyed by the row number of the file;
#   - column widths are kept in localStorage per artifact name and column
#     count, so the same file of another run opens with the same widths.
# Storage is a convenience: where the browser refuses it (storage disabled,
# quota, a corrupt entry) the table opens in its default layout.
const _WEBUI_CSV_GRID_SCRIPT = raw"""<script>
(function () {
  var table = document.querySelector('table.csv-grid');
  if (table === null) return;
  var styleEl = document.querySelector('style[data-csv-grid-style]');
  var toolbar = document.querySelector('.csv-toolbar');
  var heads = Array.prototype.slice.call(table.tHead.rows[0].cells);
  var rows = Array.prototype.slice.call(table.tBodies[0].rows);
  var ncols = heads.length - 1;
  var MIN_WIDTH = 32;
  // pixels the pointer moves on a grip before it counts as a drag
  var DRAG_PX = 4;
  var widthKey = 'sparlectra-csv-widths:' + (table.getAttribute('data-csv-name') || '') + ':' + ncols;
  var rowKey = 'sparlectra-csv-rows:' + location.pathname;
  var hidden = {};
  var widths = {};
  var hiddenRows = {};
  (new URLSearchParams(location.search).get('hide') || '').split(',').forEach(function (s) {
    var j = parseInt(s, 10);
    if (j >= 1 && j <= ncols) hidden[j] = true;
  });
  // the storage object and getItem throw where storage is disabled,
  // JSON.parse on a corrupt entry
  var load = function (store, key) {
    try { return JSON.parse(window[store].getItem(key) || 'null'); } catch (e) { return null; }
  };
  // setItem throws where storage is disabled or full
  var save = function (store, key, value) {
    try { window[store].setItem(key, JSON.stringify(value)); } catch (e) { }
  };
  widths = load('localStorage', widthKey) || {};
  var hideList = function () {
    return Object.keys(hidden).map(Number).sort(function (a, b) { return a - b; }).join(',');
  };
  // the same rule the server writes for the hidden columns of the query
  var hiddenCss = function () {
    return Object.keys(hidden).map(function (j) {
      var n = Number(j) + 1;
      return '.csv-grid th:nth-child(' + n + '),.csv-grid td:nth-child(' + n + '){display:none}';
    }).join('');
  };
  // Column widths: without a set width the table keeps its automatic layout.
  // With one, every shown column gets a fixed width (the set one, else its
  // natural width measured in the automatic layout), so a column can also
  // get narrower than its content.
  // offsetWidth rounds down; a column that just fits its widest cell then
  // cuts that cell by a fraction of a pixel, so the exact width rounded up
  var naturalWidth = function (th) {
    return Math.ceil(th.getBoundingClientRect().width);
  };
  var layout = function () {
    styleEl.textContent = hiddenCss();
    heads.forEach(function (th) { th.style.width = ''; });
    table.classList.remove('csv-fixed');
    table.style.width = '';
    if (Object.keys(widths).length === 0) return;
    var natural = {};
    heads.forEach(function (th, j) {
      if (!(j in widths) && !hidden[j]) natural[j] = naturalWidth(th);
    });
    var total = 0;
    heads.forEach(function (th, j) {
      if (hidden[j]) return;
      var w = (j in widths) ? widths[j] : natural[j];
      th.style.width = w + 'px';
      total += w;
    });
    table.style.width = total + 'px';
    table.classList.add('csv-fixed');
  };
  var setParam = function (url, list) {
    if (list) url.searchParams.set('hide', list); else url.searchParams.delete('hide');
    return url;
  };
  var syncColumns = function () {
    var list = hideList();
    toolbar.querySelectorAll('input[data-csv-col]').forEach(function (box) {
      box.checked = !hidden[box.getAttribute('data-csv-col')];
    });
    var n = Object.keys(hidden).length;
    toolbar.querySelector('[data-csv-hidden-count]').textContent = n ? ' (' + n + ' hidden)' : '';
    document.querySelectorAll('a[data-csv-keep]').forEach(function (a) {
      a.href = setParam(new URL(a.href), list).href;
    });
    var input = document.querySelector('input[data-csv-hide-input]');
    if (input !== null) {
      input.value = list;
      input.disabled = !list;
    }
    // replaceState throws on a page opened from a file (opaque origin);
    // the links above still carry the choice
    try { history.replaceState(null, '', setParam(new URL(location.href), list).href); } catch (e) { }
    layout();
  };
  heads.forEach(function (th, j) {
    if (j === 0) {
      var all = document.createElement('input');
      all.type = 'checkbox';
      all.title = 'Select all shown rows';
      all.setAttribute('data-csv-select-all', '');
      all.addEventListener('change', function () {
        rows.forEach(function (tr) {
          if (!tr.classList.contains('csv-row-hidden')) tr.cells[0].firstChild.checked = all.checked;
        });
      });
      th.appendChild(all);
    } else {
      var hide = document.createElement('button');
      hide.type = 'button';
      hide.className = 'csv-hide-col';
      hide.title = 'Hide column';
      hide.textContent = '×';
      hide.addEventListener('click', function () {
        hidden[j] = true;
        syncColumns();
      });
      th.appendChild(hide);
    }
    var grip = document.createElement('span');
    grip.className = 'csv-resize';
    grip.title = 'Drag to resize; double click for the natural width';
    grip.addEventListener('pointerdown', function (event) {
      event.preventDefault();
      event.stopPropagation();
      var startX = event.clientX;
      var startWidth = 0;
      var startTotal = 0;
      // A click without a move changes nothing and stores nothing: the fixed
      // layout and the stored width start with the first move of DRAG_PX.
      // A plain click used to fix the layout and store the width, and later
      // views of the same file cut numbers.
      var dragging = false;
      // the move and the release are followed on the whole document, so the
      // drag goes on when the pointer leaves the narrow handle; no text
      // selection while dragging
      document.body.style.userSelect = 'none';
      var move = function (e) {
        if (!dragging) {
          if (Math.abs(e.clientX - startX) < DRAG_PX) return;
          dragging = true;
          if (!table.classList.contains('csv-fixed')) {
            widths[j] = naturalWidth(th);
            layout();
          }
          startWidth = parseFloat(th.style.width);
          startTotal = parseFloat(table.style.width);
        }
        var w = Math.max(MIN_WIDTH, Math.round(startWidth + e.clientX - startX));
        widths[j] = w;
        th.style.width = w + 'px';
        table.style.width = (startTotal - startWidth + w) + 'px';
      };
      var up = function () {
        document.body.style.userSelect = '';
        document.removeEventListener('pointermove', move);
        document.removeEventListener('pointerup', up);
        document.removeEventListener('pointercancel', up);
        if (dragging) save('localStorage', widthKey, widths);
      };
      document.addEventListener('pointermove', move);
      document.addEventListener('pointerup', up);
      document.addEventListener('pointercancel', up);
    });
    grip.addEventListener('dblclick', function (event) {
      event.preventDefault();
      delete widths[j];
      save('localStorage', widthKey, widths);
      layout();
    });
    th.appendChild(grip);
  });
  // rows: a checkbox in front of the row number, the filter over all cells
  var rowNumbers = rows.map(function (tr) {
    var cell = tr.cells[0];
    var no = cell.textContent.trim();
    var box = document.createElement('input');
    box.type = 'checkbox';
    box.title = 'Select row';
    // the number in its own box, so the numbers line up behind the checkboxes
    var number = document.createElement('span');
    number.className = 'csv-rn-no';
    number.textContent = no;
    cell.textContent = '';
    cell.appendChild(box);
    cell.appendChild(number);
    return no;
  });
  var rowTexts = [];
  var rowText = function (i) {
    if (rowTexts[i] === undefined) {
      var cells = rows[i].cells;
      var parts = [];
      for (var k = 1; k < cells.length; k++) parts.push(cells[k].textContent.toLowerCase());
      rowTexts[i] = parts.join('\u0001');
    }
    return rowTexts[i];
  };
  var filterInput = toolbar.querySelector('[data-csv-filter]');
  var countEl = toolbar.querySelector('[data-csv-count]');
  var syncRows = function () {
    var q = filterInput.value.trim().toLowerCase();
    var shown = 0;
    rows.forEach(function (tr, i) {
      var off = hiddenRows[rowNumbers[i]] === true || (q !== '' && rowText(i).indexOf(q) < 0);
      tr.classList.toggle('csv-row-hidden', off);
      if (off) {
        tr.cells[0].firstChild.checked = false;
      } else {
        shown++;
      }
    });
    countEl.textContent = shown + ' of ' + rows.length + ' rows shown' + (shown < rows.length ? ', ' + (rows.length - shown) + ' hidden' : '');
    save('sessionStorage', rowKey, { rows: Object.keys(hiddenRows), filter: filterInput.value });
  };
  var stored = load('sessionStorage', rowKey);
  if (stored !== null) {
    (stored.rows || []).forEach(function (no) { hiddenRows[no] = true; });
    filterInput.value = stored.filter || '';
  }
  filterInput.addEventListener('input', syncRows);
  toolbar.addEventListener('change', function (event) {
    var col = event.target.getAttribute('data-csv-col');
    if (col === null) return;
    if (event.target.checked) delete hidden[col]; else hidden[col] = true;
    syncColumns();
  });
  toolbar.addEventListener('click', function (event) {
    var action = event.target.getAttribute('data-csv-action');
    if (action === 'show-columns') {
      hidden = {};
      syncColumns();
    } else if (action === 'reset-widths') {
      widths = {};
      save('localStorage', widthKey, widths);
      layout();
    } else if (action === 'hide-rows') {
      rows.forEach(function (tr, i) {
        if (tr.cells[0].firstChild.checked) hiddenRows[rowNumbers[i]] = true;
      });
      syncRows();
    } else if (action === 'show-rows') {
      hiddenRows = {};
      filterInput.value = '';
      syncRows();
    }
  });
  syncColumns();
  syncRows();
})();
</script>"""

"""
    _WebUICsvDisplay(digits, power, sort = "", order = "desc", hide = "")

The display choice of the CSV artifact table: `digits` significant digits
(1 to 15), `power` the resolution of power columns (`""` for none, `"W"`,
`"kW"`, `"MW"`), `sort` the header name of the column the rows are sorted
by (`""` for the file order) with `order` `"desc"` (largest first, Z to A)
or `"asc"`, and `hide` the hidden columns as sorted, comma-separated column
numbers (1 is the first column of the file, `""` for none). Built from the
query by `_webui_csv_display`.
"""
struct _WebUICsvDisplay
  digits::Int
  power::String
  sort::String
  order::String
  hide::String
end

_WebUICsvDisplay(digits::Int, power::AbstractString, sort::AbstractString, order::AbstractString) = _WebUICsvDisplay(digits, String(power), String(sort), String(order), "")
_WebUICsvDisplay(digits::Int, power::AbstractString) = _WebUICsvDisplay(digits, String(power), "", "desc")
_WebUICsvDisplay() = _WebUICsvDisplay(_WEBUI_CSV_DEFAULT_DIGITS, "")

"""
    _webui_csv_display(query) -> _WebUICsvDisplay

The display choice from the query of the artifact view: `digits` (an
integer from 1 to 15), `power` (`W`, `kW` or `MW`), `sort` (a column name),
`order` (`asc`, else largest first) and `hide` (column numbers separated by
commas). A missing or bad value falls back to the default silently (5
digits, no resolution, file order, no hidden column), as the other Web UI
form parsing does; a bad entry of `hide` is dropped, a `sort` name that is no
column of the file and a `hide` number beyond the last column are ignored
when the table is built.
"""
function _webui_csv_display(query::AbstractDict)::_WebUICsvDisplay
  digits = tryparse(Int, strip(String(get(query, "digits", ""))))
  (digits === nothing || !(1 <= digits <= _WEBUI_CSV_MAX_DIGITS)) && (digits = _WEBUI_CSV_DEFAULT_DIGITS)
  power = strip(String(get(query, "power", "")))
  haskey(_WEBUI_CSV_POWER_FACTORS, power) || (power = "")
  sort_column = strip(String(get(query, "sort", "")))
  order = strip(String(get(query, "order", ""))) == "asc" ? "asc" : "desc"
  hidden = Int[]
  for entry in split(String(get(query, "hide", "")), ',')
    number = tryparse(Int, strip(entry))
    number !== nothing && number >= 1 && push!(hidden, number)
  end
  return _WebUICsvDisplay(digits, String(power), String(sort_column), order, join(sort!(unique!(hidden)), ","))
end

# The hidden column numbers of a display choice.
_webui_csv_hidden_columns(csv_display::_WebUICsvDisplay)::Vector{Int} =
  isempty(csv_display.hide) ? Int[] : parse.(Int, split(csv_display.hide, ','))

# the query string of a display choice, empty for the default, so the links
# of an unchanged view stay plain; `same_file = false` leaves out what only
# fits the columns of this file, the sort column and the hidden columns (the
# links to the other CSV files of a run, which have other columns)
function _webui_csv_display_query(csv_display::_WebUICsvDisplay; same_file::Bool = true)::String
  parts = String[]
  csv_display.digits == _WEBUI_CSV_DEFAULT_DIGITS || push!(parts, "digits=$(csv_display.digits)")
  isempty(csv_display.power) || push!(parts, "power=$(csv_display.power)")
  if same_file
    if !isempty(csv_display.sort)
      push!(parts, "sort=$(_webui_urlencode(csv_display.sort))")
      csv_display.order == "asc" && push!(parts, "order=asc")
    end
    isempty(csv_display.hide) || push!(parts, "hide=$(_webui_urlencode(csv_display.hide))")
  end
  return join(parts, "&")
end

# The number of a CSV cell in the file's own format, or `nothing` for an
# empty or text cell. Same rule as the display: the strict pattern of the
# delimiter, then the result-CSV reader.
function _webui_csv_cell_value(cell::AbstractString, delimiter::Char)
  text = strip(cell)
  occursin(_WEBUI_CSV_STRICT_NUMBER[delimiter], text) || return nothing
  return Sparlectra._parse_result_csv_number(text, delimiter)
end

# The data rows in display order, as indices into `rows`, and the sorted
# column index (0 for the file order). Sorted by the column
# `csv_display.sort` when it is a header name. A column with at least one
# number sorts numerically: numbers by value (largest first for "desc"),
# cells without a number after them in file order. A column without any
# number sorts as text, ignoring case ("asc" A to Z), empty cells after
# them. Equal values keep the file order (stable merge sort). Every row of
# the preview is sorted before the table is cut to its row limit, so the
# largest value of the file is on top.
function _webui_csv_sorted_rows(rows::Vector{String}, header::AbstractVector{<:AbstractString}, delimiter::Char, csv_display::_WebUICsvDisplay)
  file_order = collect(eachindex(rows))
  isempty(csv_display.sort) && return file_order, 0
  j = findfirst(==(csv_display.sort), header)
  j === nothing && return file_order, 0
  cells = map(rows) do row
    split_row = _webui_compare_split_csv(row, delimiter)
    j <= length(split_row) ? strip(split_row[j]) : ""
  end
  values = [_webui_csv_cell_value(cell, delimiter) for cell in cells]
  descending = csv_display.order != "asc"
  if any(!isnothing, values)
    keyed = [i for i in file_order if values[i] !== nothing]
    ordered = sort(keyed; by = i -> values[i], rev = descending, alg = MergeSort)
  else
    keyed = [i for i in file_order if !isempty(cells[i])]
    isempty(keyed) && return file_order, 0
    ordered = sort(keyed; by = i -> lowercase(cells[i]), rev = descending, alg = MergeSort)
  end
  keyed_set = Set(keyed)
  rest = [i for i in file_order if !(i in keyed_set)]
  return vcat(ordered, rest), j
end

# The unit token of a power column, or `nothing`. Rule: the header name is
# split at every character that is not a letter or digit (`_`, space,
# brackets, slash), and a token equal to mw, mvar or mva, ignoring case,
# makes it a power column (`p_mw`, `q_mvar`, `s_mva`, `P [MW]`, `Q MVAr`).
# The first such token decides. `mwh` (energy) or `kw` are no power tokens.
function _webui_csv_power_token(name::AbstractString)
  for token in split(lowercase(name), r"[^a-z0-9]+"; keepempty = false)
    haskey(_WEBUI_CSV_POWER_UNITS, token) && return String(token)
  end
  return nothing
end

# a plain decimal string ("123.5", "1.98e-16") in the file's format: decimal
# comma and thousands dots in a semicolon file, decimal point otherwise
function _webui_csv_localize(text::AbstractString, delimiter::Char)::String
  sign = startswith(text, "-") ? "-" : ""
  body = isempty(sign) ? String(text) : text[2:end]
  marker = findfirst(c -> c in ('e', 'E'), body)
  mantissa = marker === nothing ? body : body[begin:prevind(body, marker)]
  exponent = marker === nothing ? "" : body[marker:end]
  dot = findfirst(==('.'), mantissa)
  integer_part = dot === nothing ? mantissa : mantissa[begin:prevind(mantissa, dot)]
  fraction = dot === nothing ? "" : mantissa[nextind(mantissa, dot):end]
  # the same grouping the writer uses: '.' in excel_de (the semicolon
  # format), none in technical; excel_us cannot be told from technical by
  # the delimiter, so a comma file shows no grouping
  grouped = Sparlectra._group_csv_integer(integer_part, delimiter == ';' ? "." : "")
  decimal = delimiter == ';' ? ',' : '.'
  return sign * grouped * (isempty(fraction) ? "" : string(decimal, fraction)) * exponent
end

# Fixed-point text of `x` with `decimals` places. %.*f does not exist in
# Julia's Printf, so the format is built per call.
_webui_csv_fixed(x::Float64, decimals::Int)::String = Printf.format(Printf.Format("%.$(decimals)f"), x)

# `x` with `digits` significant digits. The integer part of a value of 1 and
# more is never rounded (1234.5 with 3 digits shows 1235, not 1230); values
# below 1e-4 or from 1e15 on show with an exponent, so 1.98e-16 does not
# become a row of zeros.
function _webui_csv_significant(x::Float64, digits::Int)::String
  isfinite(x) || return string(x)
  x == 0 && return "0"
  if abs(x) < 1
    r = round(x; sigdigits = digits)
    if abs(r) < 1
      abs(r) < 1.0e-4 && return Printf.format(Printf.Format("%.$(digits - 1)e"), r)
      return _webui_csv_fixed(r, digits - 1 - floor(Int, log10(abs(r))))
    end
    x = r
  end
  abs(x) >= 1.0e15 && return Printf.format(Printf.Format("%.$(digits - 1)e"), x)
  integer_digits = floor(Int, log10(abs(x))) + 1
  return _webui_csv_fixed(x, max(0, digits - integer_digits))
end

# The shown text of one cell. A cell that is not a number of the file's own
# format, an integer cell outside a power column with a resolution, and
# every text cell stay verbatim.
function _webui_csv_display_cell(cell::AbstractString, delimiter::Char, csv_display::_WebUICsvDisplay, power_column::Bool)::String
  text = strip(cell)
  occursin(_WEBUI_CSV_STRICT_NUMBER[delimiter], text) || return String(cell)
  value = Sparlectra._parse_result_csv_number(text, delimiter)
  value === nothing && return String(cell)
  if power_column && !isempty(csv_display.power)
    # whole units of the chosen resolution: 1.98e-16 MW is 0 at any of them
    scaled = round(value * _WEBUI_CSV_POWER_FACTORS[csv_display.power])
    shown = _webui_csv_fixed(scaled, 0)
    return _webui_csv_localize(shown == "-0" ? "0" : shown, delimiter)
  end
  # an integer cell (bus number, count, index) is no measured value
  decimal = delimiter == ';' ? ',' : '.'
  (occursin(decimal, text) || occursin(r"[eE]", text)) || return String(cell)
  return _webui_csv_localize(_webui_csv_significant(value, csv_display.digits), delimiter)
end

"""
    _webui_artifact_csv_html(text; truncated = false, csv_display = _WebUICsvDisplay(), artifact_name = "") -> String

A CSV artifact as an HTML table. The delimiter comes from the header line the
same way the compare pages sniff it (`_webui_compare_csv_table`), quoted fields
are honored, and comment lines (`#`, the measurement CSV v1 header) go above
the table instead of into it. A truncated preview drops its last line, which
is cut mid-row. Rows beyond `_WEBUI_ARTIFACT_TABLE_ROWS` are counted, not shown.

`csv_display` (a `_WebUICsvDisplay`) sets how numbers show: decimal cells with
`csv_display.digits` significant digits, and in power columns (see
`_webui_csv_power_token`) with a resolution `csv_display.power` the value in
whole W, kW or MW, the unit then named in the header. The decimal separator
follows the file (comma in a semicolon file). The text is never changed.
A number cell is right-aligned, and so is the header of a column whose
non-empty cells are mostly numbers, so the name sits over its numbers.

Every column with a value gets a header link that sorts the rows by it
(`csv_display.sort`, `_webui_csv_sorted_rows`): a column with numbers
largest first, a text column A to Z; a second click turns the order.
The columns in `csv_display.hide` are hidden by a style rule and stay in
the page, so the script below the table (`_WEBUI_CSV_GRID_SCRIPT`, column
width, hiding columns and rows, row filter) can show them again;
`artifact_name` keys the column widths the browser keeps.
"""
function _webui_artifact_csv_html(text::AbstractString; truncated::Bool = false, csv_display::_WebUICsvDisplay = _WebUICsvDisplay(), artifact_name::AbstractString = "")::String
  comments = String[]
  data = String[]
  for line in split(text, '\n')
    stripped = strip(rstrip(line, '\r'))
    isempty(stripped) && continue
    startswith(stripped, '#') ? push!(comments, String(stripped)) : push!(data, String(stripped))
  end
  truncated && !isempty(data) && pop!(data)
  isempty(data) && return "<p class=\"field-help\">The file holds no table rows.</p>"
  header_line = data[1]
  delimiter = count(==(';'), header_line) > count(==(','), header_line) ? ';' : ','
  header = _webui_compare_split_csv(header_line, delimiter)
  power_tokens = [_webui_csv_power_token(name) for name in header]
  rows = data[2:end]
  order, sorted_column = _webui_csv_sorted_rows(rows, header, delimiter, csv_display)
  # per column: cells the table right-aligns (the td.num rule below), other
  # non-empty cells, and whether a cell holds a number of the file's format
  # (then the column sorts numerically, largest first)
  number_cells = zeros(Int, length(header))
  text_cells = zeros(Int, length(header))
  has_value = falses(length(header))
  for row in rows
    cells = _webui_compare_split_csv(row, delimiter)
    for j in eachindex(header)
      j <= length(cells) || break
      cell = cells[j]
      if occursin(_WEBUI_CSV_NUMBER_PATTERN, cell)
        number_cells[j] += 1
      elseif !isempty(strip(cell))
        text_cells[j] += 1
      end
      has_value[j] || (has_value[j] = _webui_csv_cell_value(cell, delimiter) !== nothing)
    end
  end
  numeric_header = number_cells .> text_cells
  sortable = (number_cells .+ text_cells) .> 0
  hidden = [j for j in _webui_csv_hidden_columns(csv_display) if j <= length(header)]
  shown = min(length(rows), _WEBUI_ARTIFACT_TABLE_ROWS)
  body = IOBuffer()
  for k in 1:shown
    cells = _webui_compare_split_csv(rows[order[k]], delimiter)
    # the first cell is the row number of the file (1 is the first data
    # row): it stays with its row through every sort, and the script keys
    # the hidden rows by it
    print(body, "<tr><td class=\"csv-rn\">", order[k], "</td>")
    for (j, cell) in enumerate(cells)
      numeric = occursin(_WEBUI_CSV_NUMBER_PATTERN, cell)
      power_column = j <= length(power_tokens) && power_tokens[j] !== nothing
      shown_cell = numeric ? _webui_csv_display_cell(cell, delimiter, csv_display, power_column) : cell
      print(body, numeric ? "<td class=\"num\">" : "<td>", _webui_escape(shown_cell), "</td>")
    end
    # a short row still fills the grid, so the columns never shift
    for _ in (length(cells) + 1):length(header)
      print(body, "<td></td>")
    end
    print(body, "</tr>")
  end
  # a sortable header is a link back onto this view: the first click sorts
  # numbers largest first and text A to Z, a click on the sorted column turns
  # the order; digits, resolution and hidden columns stay in the query
  head = join((begin
    token = power_tokens[j]
    unit = (token === nothing || isempty(csv_display.power)) ? "" : " [$(_WEBUI_CSV_POWER_UNITS[token][csv_display.power])]"
    label = _webui_escape(name * unit)
    class = numeric_header[j] ? " class=\"num\"" : ""
    if sortable[j]
      first_order = has_value[j] ? "desc" : "asc"
      next_order = j == sorted_column ? (csv_display.order == "desc" ? "asc" : "desc") : first_order
      target = _WebUICsvDisplay(csv_display.digits, csv_display.power, name, next_order, csv_display.hide)
      # the arrow in its own element: the stylesheet places it in room every
      # sortable header keeps free, so a sort does not change the width
      marker = j == sorted_column ? (csv_display.order == "desc" ? "<span class=\"csv-sort-mark\">&#9660;</span>" : "<span class=\"csv-sort-mark\">&#9650;</span>") : ""
      title = has_value[j] ? (next_order == "desc" ? "Sort largest first" : "Sort smallest first") : (next_order == "asc" ? "Sort A to Z" : "Sort Z to A")
      "<th$(class) data-col=\"$(j)\"><a href=\"?$(_webui_escape(_webui_csv_display_query(target)))\" title=\"$(title)\" data-csv-keep>$(label)$(marker)</a></th>"
    else
      "<th$(class) data-col=\"$(j)\">$(label)</th>"
    end
  end for (j, name) in enumerate(header)), "")
  parts = String[]
  isempty(comments) || push!(parts, "<pre class=\"artifact-csv-comments\">$(_webui_escape(join(comments, '\n')))</pre>")
  if sorted_column > 0
    direction = has_value[sorted_column] ? (csv_display.order == "desc" ? "largest first; cells without a number at the end" : "smallest first; cells without a number at the end") :
      (csv_display.order == "desc" ? "Z to A; empty cells at the end" : "A to Z; empty cells at the end")
    push!(parts, "<p class=\"field-help artifact-csv-sorted\">Sorted by $(_webui_escape(header[sorted_column])), $(direction).</p>")
  end
  cut = length(rows) - shown
  cut > 0 && push!(parts, "<p class=\"field-help\">Table shows the first $(shown) of $(length(rows)) rows. Use Download or Raw text for the complete file.</p>")
  push!(parts, _webui_csv_toolbar_html(header, hidden, shown))
  # the hidden columns as a style rule (column j is cell j + 1 after the row
  # number); the script rewrites this element, so it also holds the widths
  push!(parts, "<style data-csv-grid-style>$(_webui_csv_hidden_style(hidden))</style>")
  push!(parts, "<div class=\"artifact-csv\"><table class=\"csv-grid\" data-csv-name=\"$(_webui_escape(artifact_name))\"><thead><tr><th class=\"csv-rn\" data-col=\"0\"></th>$(head)</tr></thead><tbody>$(String(take!(body)))</tbody></table></div>")
  push!(parts, _WEBUI_CSV_GRID_SCRIPT)
  return join(parts, "")
end

# the style rule that hides the given CSV columns; the script writes the
# same rule (keep both in step)
function _webui_csv_hidden_style(hidden::Vector{Int})::String
  isempty(hidden) && return ""
  return join((".csv-grid th:nth-child($(j + 1)),.csv-grid td:nth-child($(j + 1)){display:none}" for j in hidden), "")
end

# The controls of the table above it: the column list with a checkbox per
# column (checked = shown), and the row controls. The buttons work through
# `_WEBUI_CSV_GRID_SCRIPT`; the column choice reaches the server only as the
# `hide` query the script writes into the address and the links.
function _webui_csv_toolbar_html(header::AbstractVector{<:AbstractString}, hidden::Vector{Int}, shown_rows::Int)::String
  columns = join(("<label><input type=\"checkbox\" data-csv-col=\"$(j)\"$(j in hidden ? "" : " checked")> $(_webui_escape(name))</label>" for (j, name) in enumerate(header)), "")
  hidden_note = isempty(hidden) ? "" : " ($(length(hidden)) hidden)"
  return "<div class=\"csv-toolbar\">" *
    "<details class=\"csv-columns\"><summary>Columns<span data-csv-hidden-count>$(hidden_note)</span></summary>" *
    "<div class=\"csv-columns-list\">$(columns)</div>" *
    "<p><button type=\"button\" data-csv-action=\"show-columns\">Show all columns</button> <button type=\"button\" data-csv-action=\"reset-widths\">Reset widths</button></p></details>" *
    "<button type=\"button\" data-csv-action=\"hide-rows\">Hide selected rows</button>" *
    "<button type=\"button\" data-csv-action=\"show-rows\">Show all rows</button>" *
    "<label>Filter rows <input type=\"search\" data-csv-filter placeholder=\"contains\"></label>" *
    "<span class=\"csv-row-count\" data-csv-count>$(shown_rows) rows</span></div>"
end

"""
    _webui_render_markdown(text) -> String

Markdown rendered with the Markdown standard library, which escapes any HTML
in the text. Formulas (`\$...\$`, ```` ```math ````) become HTML text through
`_webui_tex_html`, since the Web UI has no math renderer. The
`SPARLECTRADOCS/` placeholder of the generated help excerpts becomes the
configured documentation base URL, and every absolute link opens in a new tab.
"""
function _webui_render_markdown(text::AbstractString)::String
  io = IOBuffer()
  show(io, MIME"text/html"(), _webui_math_nodes!(Markdown.parse(String(text)), false))
  html = replace(String(take!(io)), "SPARLECTRADOCS/" => _webui_escape(_webui_docs_base_url()))
  return replace(html, "<a href=\"http" => "<a target=\"_blank\" rel=\"noopener noreferrer\" href=\"http")
end

"""A Markdown artifact as the rendered article of the viewer page."""
function _webui_artifact_markdown_html(text::AbstractString)::String
  return "<article class=\"rendered-markdown\">$(_webui_render_markdown(text))</article>"
end

# whether the header line of a CSV text names a power column
function _webui_csv_has_power_column(text::AbstractString)::Bool
  for line in split(text, '\n')
    stripped = strip(rstrip(line, '\r'))
    (isempty(stripped) || startswith(stripped, '#')) && continue
    delimiter = count(==(';'), stripped) > count(==(','), stripped) ? ';' : ','
    return any(name -> _webui_csv_power_token(name) !== nothing, _webui_compare_split_csv(stripped, delimiter))
  end
  return false
end

# The display controls above a CSV table: a GET form back onto the same
# artifact, so the choice lives in the query and needs no script. Without a
# power column the resolution travels as a hidden field, so it is still set
# on the next file of the run.
function _webui_csv_display_form(name_href::AbstractString, csv_display::_WebUICsvDisplay, has_power::Bool)::String
  digits_input = "<label>Significant digits <input type=\"number\" name=\"digits\" min=\"1\" max=\"$(_WEBUI_CSV_MAX_DIGITS)\" value=\"$(csv_display.digits)\"></label>"
  power_input = if has_power
    options = join(("<option value=\"$(value)\"$(value == csv_display.power ? " selected" : "")>$(label)</option>" for (value, label) in (("", "off (significant digits)"), ("W", "W"), ("kW", "kW"), ("MW", "MW"))), "")
    " <label>Power columns <select name=\"power\">$(options)</select></label>"
  else
    isempty(csv_display.power) ? "" : "<input type=\"hidden\" name=\"power\" value=\"$(csv_display.power)\">"
  end
  # the sort column travels along, so Apply keeps the order of the rows
  sort_input = isempty(csv_display.sort) ? "" :
    "<input type=\"hidden\" name=\"sort\" value=\"$(_webui_escape(csv_display.sort))\">" * (csv_display.order == "asc" ? "<input type=\"hidden\" name=\"order\" value=\"asc\">" : "")
  # the hidden columns as well; the script keeps this field current and
  # disables it while no column is hidden, so the address stays plain
  hide_input = "<input type=\"hidden\" name=\"hide\" value=\"$(_webui_escape(csv_display.hide))\" data-csv-hide-input$(isempty(csv_display.hide) ? " disabled" : "")>"
  return "<form method=\"get\" action=\"$(name_href)\" class=\"artifact-csv-display\">$(digits_input)$(power_input)$(sort_input)$(hide_input) <button type=\"submit\">Apply</button><span class=\"field-help\">Display only; Download and Raw text keep the file as written.</span></form>"
end

"""
    render_powerflow_artifact_page(artifact, preview; raw = false, csv_display = _WebUICsvDisplay(), csv_siblings = String[], head_line = "") -> String

The artifact viewer page. The artifact's MIME type decides the view: a CSV
opens as a table, a Markdown report as rendered HTML, everything else as
escaped text in the wide monospace panel. `raw = true` forces the text panel
for the two rendered kinds, and the page always carries the link to the
other view, so a table never hides what the file really says. `preview` is
the `(content, truncated)` tuple of `_read_webui_artifact_preview`.

A CSV table shows the number display controls (`csv_display`, see
`_webui_artifact_csv_html`) and links to the other CSV artifacts of the run
(`csv_siblings`, names); those links and the Raw text toggle carry the
display choice in their query, so it stays while moving between the files.
A non-empty `head_line` is shown above the table (the run status line of a
short-circuit table, see `handle_powerflow_artifact`).
"""
function render_powerflow_artifact_page(artifact, preview; raw::Bool = false, csv_display::_WebUICsvDisplay = _WebUICsvDisplay(), csv_siblings::Vector{String} = String[], head_line::AbstractString = "")::String
  renderable = artifact.mime_type in ("text/csv", "text/markdown")
  is_csv = artifact.mime_type == "text/csv"
  notice = preview.truncated ? "<p class=\"alert warning\">Preview truncated to $(_WEBUI_ARTIFACT_PREVIEW_BYTES) bytes. Use Download for the complete artifact.</p>" : ""
  # the same name relative to /powerflow/artifact/<run>/ is this page without a query
  name_href = _webui_urlencode(artifact.name)
  display_query = is_csv ? _webui_csv_display_query(csv_display) : ""
  with_query(href) = isempty(display_query) ? href : "$(href)?$(display_query)"
  controls = ""
  if renderable && !raw
    body = is_csv ? _webui_artifact_csv_html(preview.content; truncated = preview.truncated, csv_display, artifact_name = artifact.name) : _webui_artifact_markdown_html(preview.content)
    toggle = "<a class=\"button secondary\" href=\"$(_webui_escape(name_href * "?raw=1" * (isempty(display_query) ? "" : "&" * display_query)))\"$(is_csv ? " data-csv-keep" : "")>Raw text</a>"
    if is_csv
      controls = _webui_csv_display_form(name_href, csv_display, _webui_csv_has_power_column(preview.content))
      others = [n for n in csv_siblings if n != artifact.name]
      # the other files have other columns: their links keep digits and
      # resolution, not the sort column and the hidden columns
      sibling_query = _webui_csv_display_query(csv_display; same_file = false)
      sibling_href = n -> isempty(sibling_query) ? _webui_urlencode(n) : "$(_webui_urlencode(n))?$(sibling_query)"
      isempty(others) || (controls *= "<p class=\"artifact-csv-siblings\">Other CSV files of this run: " *
        join(("<a href=\"$(_webui_escape(sibling_href(n)))\">$(_webui_escape(n))</a>" for n in others), " · ") * "</p>")
    end
  else
    body = "<pre class=\"artifact-text\">$(_webui_escape(preview.content))</pre>"
    toggle = renderable ? "<a class=\"button secondary\" href=\"$(_webui_escape(with_query(name_href)))\">$(is_csv ? "Table" : "Rendered")</a>" : ""
  end
  head = isempty(head_line) ? "" : "<p class=\"sc-status-line\"><code>$(_webui_escape(head_line))</code></p>"
  page = "<section class=\"artifact-text-page\"><p>$(toggle)<a class=\"button\" href=\"?download=1\">Download</a></p>$(notice)$(head)$(controls)$(body)</section>"
  return _webui_layout("Artifact: $(artifact.name)", page; show_back = true, main_class = "page artifact-page")
end

"""
    render_powerflow_chart_page(run_id, artifact) -> String

Web UI page of an SVG chart artifact: Back, links to the artifact list and
the run, Download, and the chart embedded as `<object>` from the bare
artifact route, so its point tooltips keep working. Reached with `?page=1`.
"""
function render_powerflow_chart_page(run_id::AbstractString, artifact)::String
  id = _webui_urlencode(run_id)
  bare = "/powerflow/artifact/$(id)/$(_webui_urlencode(artifact.name))"
  page = "<section class=\"artifact-text-page\"><p><a class=\"button secondary\" href=\"/powerflow/artifacts/$(id)\">Artifacts</a> <a class=\"button secondary\" href=\"/powerflow/result/$(id)\">Run</a> <a class=\"button\" href=\"$(bare)?download=1\">Download</a></p><object type=\"image/svg+xml\" data=\"$(bare)\" style=\"max-width:100%\"></object></section>"
  return _webui_layout("Chart: $(artifact.name)", page; show_back = true, main_class = "page artifact-page")
end

"""
    _webui_is_completed_diagnose(run) -> Bool

A Diagnose run that did its job. The self-check takes exactly ONE step from the
case's own stored voltages (`max_iter = 1`, no rescue), so a remaining residual
is its RESULT, not its failure: that residual is the diagnosis. Reported as a
failed power flow it is unusable, because every diagnosis then looks like a
crash (as reported).

A diagnose run that could not run at all keeps the failure vocabulary; only the
"completed, did not converge" combination is a finished probe.
"""
function _webui_is_completed_diagnose(run::AbstractDict)::Bool
  # The history rows carry `run_mode` from the index; a result page does not,
  # so the self-check configuration the diagnose flow writes is the marker
  # there. Both paths have to agree, or the badge and the page contradict.
  is_diagnose = lowercase(string(get(run, "run_mode", ""))) == "diagnose"
  if !is_diagnose
    artifacts = get(run, "artifacts", nothing)
    is_diagnose = artifacts isa AbstractVector &&
                  any(a -> a isa AbstractDict && String(get(a, "name", "")) == "diagnose_self_check_config.yaml", artifacts)
  end
  is_diagnose || return false
  status = lowercase(string(get(run, "status", "")))
  run_status = lowercase(string(get(run, "run_status", "")))
  return status == "not_converged" || run_status == "completed_nonconverged"
end

"""
    _webui_status_badge(css_class, label, raw_status) -> String

A status badge. The tooltip carries the raw status ONLY where the label says
something else ("diagnosed" for a `not_converged` self-check); a badge whose
label already is the status gets no tooltip, because repeating the word on
hover tells the reader nothing.
"""
function _webui_status_badge(css_class::AbstractString, label::AbstractString, raw_status::AbstractString)::String
  title = label == raw_status ? "" : " title=\"$(_webui_escape(raw_status))\""
  return "<span class=\"status-badge $(css_class)\"$(title)>$(_webui_escape(label))</span>"
end

function webui_status_class(run::AbstractDict)::String
  status = lowercase(string(get(run, "status", "unknown")))
  success = get(run, "success", nothing)
  _webui_is_completed_diagnose(run) && return "status-info"
  status in ("running", "pending", "queued", "aborting") && return "status-running"
  status in ("aborted", "aborted_unknown", "interrupted", "cancelled", "canceled") && return "status-aborted"
  status in ("warning", "partial", "questionable") && return "status-warning"
  status in ("failed", "failure", "error", "not_converged") && return "status-error"
  get(run, "numerical_status", nothing) == "not_converged" && return "status-error"
  get(run, "converged", nothing) === false && return "status-error"
  status in ("succeeded", "success", "converged", "ok") && return success === false ? "status-error" : "status-success"
  success === true && return "status-success"
  success === false && return "status-error"
  return "status-unknown"
end

function _webui_run_timestamp(run::AbstractDict)::String
  timestamp = get(run, "timestamp", "Unknown")
  return isempty(strip(string(timestamp))) ? "Unknown" : string(timestamp)
end

"""
    _webui_comparable_kind(kind) -> Bool

Whether a run of this kind can go into the side-by-side comparison. The page
reads power-flow artifacts (effective configuration, Q-limit events, branch
flows, bus voltages), so a plain power flow, a diagnose probe and a power flow
started from a state estimate qualify; a state estimation, short circuit, N-1
or import analysis has nothing the page would read. Deliberately NOT decided
by network size: the same case modelled with an external-grid source and with
a slack is exactly the pair one wants side by side.
"""
_webui_comparable_kind(kind::AbstractString)::Bool = lowercase(strip(kind)) in ("", "powerflow", "diagnose", "powerflow_se_start")

"A history row that may be ticked for comparison: comparable kind, finished, and its result still on disk."
function _webui_run_comparable(run::AbstractDict)::Bool
  get(run, "available", false) == true || return false
  _webui_comparable_kind(string(get(run, "run_mode", ""))) || return false
  return !(lowercase(string(get(run, "status", ""))) in _WEBUI_ACTIVE_RUN_STATUSES)
end

function render_powerflow_history(runs, output_root::AbstractString; active_run = nothing)::String
  ordered_runs = sort!(collect(runs); by = run -> _webui_run_timestamp(run), rev = true)
  rows = join((begin
    run_id = string(get(run, "run_id", ""))
    available = get(run, "available", false)
    # Two runs of the same case under different settings are the normal way to
    # look at a Q-limit mode or a solver choice; the history could list them
    # but not put them side by side. The checkbox feeds /powerflow/compare and
    # is offered only where the comparison has something to read.
    pick = _webui_run_comparable(run) ? "<td><input type=\"checkbox\" name=\"run\" value=\"$(_webui_escape(run_id))\" aria-label=\"Select run $(_webui_escape(run_id)) for comparison\"></td>" : "<td></td>"
    link = available ? "<a href=\"/powerflow/result/$(_webui_urlencode(run_id))\">$(_webui_escape(run_id))</a>" : _webui_escape(run_id)
    status = _webui_is_completed_diagnose(run) ? "diagnosed" : string(get(run, "status", "unknown"))
    status_badge = _webui_status_badge(webui_status_class(run), status, string(get(run, "status", "")))
    delete_form = "<form method=\"post\" action=\"/powerflow/delete/$(_webui_urlencode(run_id))\" class=\"delete-run-form\"><button type=\"submit\" class=\"danger-button\">Delete</button></form>"
    abort_form = lowercase(status) in ("queued", "running") ? "<form method=\"post\" action=\"/powerflow/abort/$(_webui_urlencode(run_id))\"><button type=\"submit\" class=\"danger-button\">Abort</button></form>" : ""
    # run kind (SE phase 5): "" = plain power flow, also what pre-0.10 index
    # entries without the field fall back to
    kind = string(get(run, "run_mode", ""))
    kind_label = isempty(kind) ? "powerflow" : kind
    fields = (_webui_run_timestamp(run), link, status_badge, kind_label, available, _webui_run_method(run, String(get(run, "solver", ""))), get(run, "iterations", ""), get(run, "final_mismatch", ""))
    # The two paths no longer fit the row. The name says which case and
    # which configuration; the tooltip keeps the path for whoever needs it.
    path_cell = path -> "<td title=\"$(_webui_escape(string(path)))\">$(_webui_escape(basename(string(path))))</td>"
    cells = "<td>$(_webui_escape(fields[1]))</td><td>$(fields[2])</td><td>$(fields[3])</td>" * join(("<td>$(_webui_escape(field))</td>" for field in fields[4:end]), "") * path_cell(get(run, "casefile", "")) * path_cell(get(run, "config_file", ""))
    "<tr>$(pick)$(cells)<td>$(abort_form)$(delete_form)</td></tr>"
  end for run in ordered_runs), "")
  # The compare button submits the surrounding form; the handler is the place
  # that insists on exactly two runs, so the page stays usable without JS.
  compare_hint = "<p class=\"field-hint\">Tick two runs and press Compare to see them side by side: status, iterations, residual, the configuration keys that differ, the Q-limit events and, where both runs wrote bus voltages, the largest voltage deviation.</p>"
  content = "$(_webui_active_run_banner(active_run))<section class=\"panel history-actions\"><p><strong>Output root:</strong> <code>$(_webui_escape(output_root))</code></p><div class=\"actions\"><form method=\"post\" action=\"/powerflow/refresh\"><button type=\"submit\">Refresh registry</button></form><form method=\"post\" action=\"/powerflow/delete_all\"><button type=\"submit\" class=\"danger-button\">Delete all runs</button></form></div></section>\n<section class=\"panel\"><form method=\"get\" action=\"/powerflow/compare\">$(compare_hint)<div class=\"actions\"><button type=\"submit\" class=\"secondary-button\">Compare selected runs</button></div><table><thead><tr><th>Compare</th><th>Date/Time</th><th>Run ID</th><th>Status</th><th>Kind</th><th>Available</th><th>Solver</th><th>Iterations</th><th>Final mismatch</th><th>Case file</th><th>Config file</th><th>Delete</th></tr></thead><tbody>$(rows)</tbody></table></form></section>"
  return _webui_layout("Run history", content; show_back = true)
end

# A path value (the case file, the configuration file of a run) is shown
# by its file name; the full path stays in the hover text. Two full paths
# of the case directory side by side filled the table with the same
# prefix and hid the part that differs.
function _webui_compare_value_cell(value::AbstractString, other::AbstractString = "")::String
  path_of(v) = (t = strip(String(v), ['"', '\'']); (isabspath(t) || occursin(r"^[A-Za-z]:[\\/]", t)) ? replace(t, '\\' => '/') : nothing)
  text = path_of(value)
  text === nothing && return _webui_escape(value)
  name = basename(text)
  isempty(name) && return _webui_escape(value)
  # the same file name in two different places: the parent directory
  # tells them apart, the full path stays in the hover text
  other_text = path_of(other)
  if other_text !== nothing && other_text != text && basename(other_text) == name
    name = string(basename(dirname(text)), "/", name)
  end
  return "<span title=\"$(_webui_escape(strip(String(value), ['"', '\''])))\">$(_webui_escape(name))</span>"
end

"""
    _webui_compare_config_diff(a_dir, b_dir) -> Vector{Tuple{String,String,String}}

The configuration keys two runs disagree on, read from the `effective_config.yaml`
each run writes. Line based on purpose: the file is the record of what a run
actually used, and a line diff needs no schema knowledge and cannot go stale
when the configuration grows a section.
"""
function _webui_compare_config_diff(a_dir::AbstractString, b_dir::AbstractString)
  read_keys(dir) = begin
    path = joinpath(dir, "effective_config.yaml")
    out = Dict{String,String}()
    isfile(path) || return out
    # indent stack, so a nested key gets its real dotted path: a plain
    # "remember the last section" would concatenate every section it ever saw
    stack = Tuple{Int,String}[]
    for line in eachline(path)
      isempty(strip(line)) && continue
      startswith(strip(line), "#") && continue
      indent = length(line) - length(lstrip(line))
      m = match(r"^\s*([A-Za-z0-9_.]+):\s*(.*)$", line)
      m === nothing && continue
      key, value = String(m.captures[1]), strip(String(m.captures[2]))
      while !isempty(stack) && stack[end][1] >= indent
        pop!(stack)
      end
      prefix = isempty(stack) ? "" : string(join((s[2] for s in stack), "."), ".")
      if isempty(value)
        push!(stack, (indent, key))
        continue
      end
      out[string(prefix, key)] = value
    end
    return out
  end
  a = read_keys(a_dir)
  b = read_keys(b_dir)
  rows = Tuple{String,String,String}[]
  for key in sort(collect(union(keys(a), keys(b))))
    # `_config_sources` records where each value came from. It mirrors every
    # difference a second time, which reads like two findings instead of one.
    startswith(key, "_config_sources.") && continue
    va = get(a, key, "-")
    vb = get(b, key, "-")
    va == vb || push!(rows, (key, va, vb))
  end
  return rows
end

"""
    _webui_compare_qlimit_buses(dir) -> Vector{Int} or nothing

Clamped buses of a run, from the `q_limit_events.csv` it wrote. The file
follows the run's CSV format like every other artifact (its writer takes the
same `format` argument), so it is read by column name rather than by position.
"""
function _webui_compare_qlimit_buses(dir::AbstractString)
  table = _webui_compare_csv_table(joinpath(dir, "q_limit_events.csv"))
  table === nothing && return nothing
  buses = Int[]
  for row in table.rows
    bus = tryparse(Int, strip(get(row, "bus", "")))
    bus === nothing || push!(buses, bus)
  end
  return sort!(unique!(buses))
end

"""
    _webui_compare_split_csv(line, delimiter) -> Vector{String}

One CSV line into its fields, honoring quoted fields. The detailed export
quotes any cell that contains the delimiter, which the `excel_us` format
produces for every grouped number (`"1,234.5"` in a comma-delimited file).
"""
function _webui_compare_split_csv(line::AbstractString, delimiter::Char)::Vector{String}
  fields = String[]
  buffer = IOBuffer()
  in_quotes = false
  i = firstindex(line)
  while i <= lastindex(line)
    c = line[i]
    if in_quotes
      if c == '"'
        # a doubled quote inside a quoted field is one literal quote
        if i < lastindex(line) && line[nextind(line, i)] == '"'
          print(buffer, '"')
          i = nextind(line, i)
        else
          in_quotes = false
        end
      else
        print(buffer, c)
      end
    elseif c == '"'
      in_quotes = true
    elseif c == delimiter
      push!(fields, String(take!(buffer)))
    else
      print(buffer, c)
    end
    i = nextind(line, i)
  end
  push!(fields, String(take!(buffer)))
  return fields
end

"""
    _webui_compare_csv_table(path) -> NamedTuple or nothing

A detailed-export CSV as named rows, in whichever of the three formats the run
was written with. The delimiter comes from the header line and settles the
number format with it (`run_api.jl`: `technical` = `,` and `.`; `excel_de` =
`;`, `,` decimals, `.` grouping; `excel_us` = `,`, `.` decimals, `,` grouping),
so one rule reads all three. Getting this wrong is not loud: a comma-splitting
reader on a semicolon file finds no columns at all and the page then claims the
two runs have nothing in common (as reported).
"""
function _webui_compare_csv_table(path::AbstractString)
  isfile(path) || return nothing
  lines = readlines(path)
  isempty(lines) && return nothing
  head = strip(lines[1])
  delimiter = count(==(';'), head) > count(==(','), head) ? ';' : ','
  decimal = delimiter == ';' ? ',' : '.'
  thousands = delimiter == ';' ? '.' : ','
  header = _webui_compare_split_csv(head, delimiter)
  rows = Vector{Dict{String,String}}()
  for line in Iterators.drop(lines, 1)
    isempty(strip(line)) && continue
    parts = _webui_compare_split_csv(strip(line), delimiter)
    length(parts) == length(header) || continue
    push!(rows, Dict(header[k] => parts[k] for k in eachindex(header)))
  end
  return (rows = rows, decimal = decimal, thousands = thousands)
end

"A number as the detailed export wrote it, in the format that table uses."
function _webui_compare_number(text::AbstractString, decimal::Char, thousands::Char)
  cleaned = replace(strip(text), string(thousands) => "")
  decimal == '.' || (cleaned = replace(cleaned, decimal => '.'))
  return tryparse(Float64, cleaned)
end

"""
    _webui_compare_voltages(dir) -> Dict or nothing

Bus voltages of a run from `bus_voltages_complex.csv` (detailed CSV export),
keyed by the bus index, which is what two runs of the same case share. The bus
name travels along for the table, because an index alone says nothing to
someone reading the page.
"""
function _webui_compare_voltages(dir::AbstractString)
  table = _webui_compare_csv_table(joinpath(dir, "bus_voltages_complex.csv"))
  table === nothing && return nothing
  out = Dict{String,NamedTuple{(:vm, :va, :name),Tuple{Float64,Float64,String}}}()
  for row in table.rows
    bus = strip(get(row, "bus", ""))
    vm = _webui_compare_number(get(row, "vm_pu", ""), table.decimal, table.thousands)
    va = _webui_compare_number(get(row, "va_deg", ""), table.decimal, table.thousands)
    (isempty(bus) || vm === nothing || va === nothing) && continue
    # the case's own name if it has one, otherwise the index it is keyed by
    name = strip(get(row, "original_bus_name", ""))
    isempty(name) && (name = strip(get(row, "bus_name", "")))
    out[String(bus)] = (vm = vm, va = va, name = isempty(name) ? String(bus) : String(name))
  end
  return isempty(out) ? nothing : out
end

"""
    _webui_compare_losses(dir) -> NamedTuple or nothing

Total branch losses of a run, summed over the `p_loss_MW`/`q_loss_MVar` columns
the run wrote into `branch_flows.csv`. The sum is the only arithmetic this page
does; every number in it is otherwise read as written.
"""
function _webui_compare_losses(dir::AbstractString)
  table = _webui_compare_csv_table(joinpath(dir, "branch_flows.csv"))
  table === nothing && return nothing
  p = 0.0
  q = 0.0
  n = 0
  for row in table.rows
    dp = _webui_compare_number(get(row, "p_loss_MW", ""), table.decimal, table.thousands)
    dq = _webui_compare_number(get(row, "q_loss_MVar", ""), table.decimal, table.thousands)
    dp === nothing && continue
    p += dp
    q += dq === nothing ? 0.0 : dq
    n += 1
  end
  return n == 0 ? nothing : (p_MW = p, q_MVAr = q, branches = n)
end

"""
    render_powerflow_compare(a, b) -> String

Two finished runs side by side. Everything shown comes from what the runs
themselves wrote; nothing is recomputed, so the page also works for runs from
an earlier session.
"""
function render_powerflow_compare(a::AbstractDict, b::AbstractDict)::String
  id(r) = string(get(r, "run_id", ""))
  cell(r, key, default = "-") = _webui_escape(string(get(r, key, default)))
  # a path is shown by its file name, the full path sits in the tooltip: a
  # case in the state directory otherwise fills the whole column
  path_cell(r, key) = (v = string(get(r, key, "")); isempty(v) ? "-" : "<span title=\"$(_webui_escape(v))\">$(_webui_escape(basename(v)))</span>")
  head = string(
    "<section class=\"panel\"><h2>Two runs side by side</h2><table><thead><tr><th>Property</th>",
    "<th>A: $(cell(a, "run_id"))</th><th>B: $(cell(b, "run_id"))</th></tr></thead><tbody>",
  )
  for (label, key) in (("Case file", "casefile"), ("Status", "status"), ("Converged", "converged"),
    ("Iterations", "iterations"), ("Final mismatch", "final_mismatch"), ("Config file", "config_file"))
    is_path = key in ("casefile", "config_file")
    head *= "<tr><td>$(_webui_escape(label))</td><td>$(is_path ? path_cell(a, key) : cell(a, key))</td><td>$(is_path ? path_cell(b, key) : cell(b, key))</td></tr>"
  end
  head *= "</tbody></table><p class=\"actions\"><a href=\"/powerflow/result/$(_webui_urlencode(id(a)))\">Open A</a> &middot; <a href=\"/powerflow/result/$(_webui_urlencode(id(b)))\">Open B</a></p></section>"

  dir_a = String(get(a, "output_dir", ""))
  dir_b = String(get(b, "output_dir", ""))

  # the case of each run stands in the table above; its path and name as
  # configuration rows only repeated it (and filled the page with the path)
  diff = filter(row -> !(row[1] in ("runtime.casefile", "runtime.case_name")), _webui_compare_config_diff(dir_a, dir_b))
  cfg_section = if isempty(diff)
    "<section class=\"panel\"><h2>Configuration</h2><p>Both runs used the same effective configuration.</p></section>"
  else
    rows = join(("<tr><td><code>$(_webui_escape(k))</code></td><td>$(_webui_compare_value_cell(va, vb))</td><td>$(_webui_compare_value_cell(vb, va))</td></tr>" for (k, va, vb) in diff), "")
    "<section class=\"panel\"><h2>Configuration differences ($(length(diff)))</h2><table><thead><tr><th>Key</th><th>A</th><th>B</th></tr></thead><tbody>$(rows)</tbody></table></section>"
  end

  qa = _webui_compare_qlimit_buses(dir_a)
  qb = _webui_compare_qlimit_buses(dir_b)
  q_section = if qa === nothing && qb === nothing
    "<section class=\"panel\"><h2>Q-limit events</h2><p>Neither run recorded Q-limit events.</p></section>"
  else
    only_a = setdiff(something(qa, Int[]), something(qb, Int[]))
    only_b = setdiff(something(qb, Int[]), something(qa, Int[]))
    same = isempty(only_a) && isempty(only_b)
    note = same ? "<p>Both runs clamped the same buses.</p>" :
           "<p><strong>The runs clamped different buses.</strong> Only in A: $(_webui_escape(string(only_a))). Only in B: $(_webui_escape(string(only_b))).</p>"
    "<section class=\"panel\"><h2>Q-limit events</h2>$(note)<table><thead><tr><th></th><th>Clamped buses</th></tr></thead><tbody><tr><td>A</td><td>$(_webui_escape(string(something(qa, "no file"))))</td></tr><tr><td>B</td><td>$(_webui_escape(string(something(qb, "no file"))))</td></tr></tbody></table></section>"
  end

  la = _webui_compare_losses(dir_a)
  lb = _webui_compare_losses(dir_b)
  loss_section = if la === nothing || lb === nothing
    "<section class=\"panel\"><h2>Losses</h2><p>At least one run has no <code>branch_flows.csv</code>; it is written when the detailed result CSV export is on.</p></section>"
  else
    dp = la.p_MW - lb.p_MW
    dq = la.q_MVAr - lb.q_MVAr
    # a difference far below the convergence tolerance is the same operating
    # point written twice, not a finding
    verdict = abs(dp) < 1e-6 ? "<p>Both runs end on the same losses.</p>" :
              "<p><strong>The runs differ by $(round(dp; sigdigits = 4)) MW</strong> of active losses ($(round(100 * dp / max(abs(lb.p_MW), eps()); sigdigits = 3)) % of B).</p>"
    body = string(
      "<tr><td>Active losses [MW]</td><td>$(round(la.p_MW; digits = 4))</td><td>$(round(lb.p_MW; digits = 4))</td><td>$(round(dp; sigdigits = 4))</td></tr>",
      "<tr><td>Reactive losses [MVAr]</td><td>$(round(la.q_MVAr; digits = 4))</td><td>$(round(lb.q_MVAr; digits = 4))</td><td>$(round(dq; sigdigits = 4))</td></tr>",
      "<tr><td>Branches summed</td><td>$(la.branches)</td><td>$(lb.branches)</td><td>$(la.branches - lb.branches)</td></tr>",
    )
    "<section class=\"panel\"><h2>Losses</h2>$(verdict)<table><thead><tr><th>Quantity</th><th>A</th><th>B</th><th>A - B</th></tr></thead><tbody>$(body)</tbody></table></section>"
  end

  va = _webui_compare_voltages(dir_a)
  vb = _webui_compare_voltages(dir_b)
  v_section = if va === nothing || vb === nothing
    "<section class=\"panel\"><h2>Bus voltages</h2><p>At least one run has no readable <code>bus_voltages_complex.csv</code>; it is written when the detailed result CSV export is on.</p></section>"
  else
    shared = sort(collect(intersect(keys(va), keys(vb))); by = k -> something(tryparse(Int, k), typemax(Int)))
    if isempty(shared)
      "<section class=\"panel\"><h2>Bus voltages</h2><p>The two runs have no bus in common, so they are not two runs of the same network.</p></section>"
    else
      deltas = [(bus, va[bus].vm - vb[bus].vm, va[bus].va - vb[bus].va) for bus in shared]
      sort!(deltas; by = t -> -abs(t[2]))
      maxdvm = maximum(abs(t[2]) for t in deltas)
      maxdva = maximum(abs(t[3]) for t in deltas)
      if maxdvm < 1e-9 && maxdva < 1e-9
        # a table of zeros over every bus hides the one thing it says
        "<section class=\"panel\"><h2>Bus voltages</h2><p>Both runs end on the same voltages at all $(length(shared)) shared buses.</p></section>"
      else
        rows = join(("<tr><td>$(_webui_escape(bus))</td><td>$(_webui_escape(va[bus].name))</td><td>$(round(va[bus].vm; digits = 6))</td><td>$(round(vb[bus].vm; digits = 6))</td><td>$(round(dvm; sigdigits = 4))</td><td>$(round(dva; sigdigits = 4))</td></tr>" for (bus, dvm, dva) in first(deltas, 10)), "")
        summary = "<p>max |dVm| = <strong>$(round(maxdvm; sigdigits = 4)) pu</strong>, max |dVa| = $(round(maxdva; sigdigits = 4)) deg, over $(length(shared)) shared buses. The ten largest deviations:</p>"
        "<section class=\"panel\"><h2>Bus voltages</h2>$(summary)<table><thead><tr><th>Bus</th><th>Name</th><th>A Vm [pu]</th><th>B Vm [pu]</th><th>dVm</th><th>dVa [deg]</th></tr></thead><tbody>$(rows)</tbody></table></section>"
      end
    end
  end

  return _webui_layout("Compare runs", string(head, cfg_section, q_section, loss_section, v_section); show_back = true)
end

function render_webui_operation_log(content::AbstractString; entries::Integer = 0, bytes::Integer = 0)::String
  # the size is what makes this page unwieldy, so it is stated next to the
  # controls: entries first, because the retention works on entries, not bytes
  size_note = "<p class=\"field-hint\">$(entries) entries, $(round(bytes / 1024; digits = 1)) kB. Entries older than <code>webui.operation_log_retention_days</code> are dropped at every start.</p>"
  controls = string(
    "<p class=\"actions\"><a class=\"button\" href=\"/webui/operation-log/download\">Download operation log</a>",
    "<form method=\"post\" action=\"/webui/operation-log/clear\" onsubmit=\"return confirm('Delete the whole operation log? The file is emptied and a single entry records the deletion.');\">",
    "<button type=\"submit\" class=\"secondary-button\" title=\"Empty the operation log. The file stays in place and records that it was cleared, so the next entries have a starting point.\">Clear operation log</button></form></p>",
    size_note,
  )
  panel = "<section class=\"artifact-text-page\">$(controls)<pre class=\"artifact-text\">$(_webui_escape(content))</pre></section>"
  return _webui_layout("Operation Log", panel; show_back = true, main_class = "page artifact-page")
end

function render_webui_shutdown()::String
  return "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>Web UI stopped · Sparlectra</title><link rel=\"stylesheet\" href=\"/static/sparlectra.css\"></head><body><main><section class=\"panel shutdown-message\"><h1>Web UI stopped</h1><p>The local Sparlectra Web UI server is shutting down. You may close this window.</p></section></main></body></html>"
end

function render_webui_hard_reset()::String
  return "<!doctype html><html lang=\"en\"><head><meta charset=\"utf-8\"><meta name=\"viewport\" content=\"width=device-width,initial-scale=1\"><title>Hard reset requested · Sparlectra</title></head><body><main><section><h1>Hard reset requested</h1><p>The Web UI is shutting down to stop the stuck calculation.</p><p>Restart with <code>julia --project=. start_webui.jl</code>.</p></section></main></body></html>"
end

function render_webui_error(status::Integer, message::AbstractString)::String
  return _webui_layout("Request error", "<div class=\"alert error\"><strong>$(_webui_escape(status))</strong> $(_webui_escape(message))</div>"; show_back = true)
end

# ---------------------------------------------------------------------------
# State estimation page and result pieces (SE phase 5)
# ---------------------------------------------------------------------------

## result-summary card for an SE run (metadata run_mode == "se")

# rescue row of the result summary: shown only when the rescue ladder ran,
# so a rescued run never reads as solved by its configured start
function _webui_rescue_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", nothing)
  metadata isa AbstractDict || return nothing
  get(metadata, "rescue_used", false) === true || return nothing
  first = get(metadata, "rescue_first_flatstart", false) === true ? "flat start" : "start from the stored voltages"
  strategy = String(get(metadata, "rescue_strategy", "?"))
  failed = "the $(first) failed after $(get(metadata, "rescue_first_iterations", "?")) iteration(s)"
  # alternate_start toggles the start: name the start that solved
  how = strategy == "alternate_start" ? (get(metadata, "rescue_first_flatstart", false) === true ? " (start from the stored voltages)" : " (flat start)") : ""
  return _webui_escape(strategy == "none" ? "$(failed); no rescue strategy converged" : "$(failed); strategy '$(strategy)'$(how) converged")
end

# auto power-flow mode card: profile, escalation depth, final solver, the
# advisory hint list, and a loud DC-fallback label (never mistakable for AC)
function _webui_auto_mode_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", nothing)
  metadata isa AbstractDict || return nothing
  get(metadata, "auto_mode_enabled", false) === true || return nothing
  head = "profile $(get(metadata, "auto_profile", "?")), $(get(metadata, "auto_escalation_stages", 0)) escalation stage(s), final stage $(get(metadata, "auto_final_stage", "?")), solver $(get(metadata, "auto_final_solver", "?"))"
  s = _webui_escape(head)
  get(metadata, "dc_fallback_solution", false) === true && (s *= "<div class=\"alert warning\">DC fallback approximation; the AC problem did not converge.</div>")
  hints = get(metadata, "auto_hints", String[])
  if hints isa AbstractVector && !isempty(hints)
    s *= "<ul class=\"auto-hints\">" * join(("<li>$(_webui_escape(String(h)))</li>" for h in hints), "") * "</ul>"
  end
  return s
end

"""
    _webui_control_summary(result) -> String or nothing

The controllers the solved network carried, as one line for the summary cards:
tap changers, Q(U) and P(U) machines. Nothing when the run had none, so an
ordinary case keeps its summary short. The counts come from the run's own
metadata (`controllers`), written by the service.
"""
function _webui_control_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  counts = get(metadata, "controllers", nothing)
  counts isa AbstractDict || return nothing
  n(key) = something(tryparse(Int, string(get(counts, key, 0))), 0)
  tap, qu, pu = n("tap"), n("qu"), n("pu")
  tap + qu + pu > 0 || return nothing
  parts = String[]
  qu > 0 && push!(parts, "Q(U) $(qu)")
  pu > 0 && push!(parts, "P(U) $(pu)")
  tap > 0 && push!(parts, "tap $(tap)")
  return join(parts, " · ")
end

function _webui_se_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  get(metadata, "run_mode", "") == "se" || return nothing
  quality = String(get(metadata, "se_observability_quality", "?"))
  light = quality == "good" ? "🟢" : quality == "critical" ? "🟡" : "🔴"
  # a set that is not observable but was estimated per observable island or
  # closed with scheduled values is an estimate with a gap, not a stop
  gap_mode = String(get(metadata, "se_on_unobservable", "abort"))
  estimated_with_gap = quality == "not_observable" && get(result, "success", false) == true && gap_mode != "abort"
  estimated_with_gap && (light = "🟡")
  reason = String(get(metadata, "se_band_reason", "?"))
  parts = String[]
  push!(parts, "$(light) observability $(quality)$(estimated_with_gap ? ", estimated with on_unobservable = $(gap_mode) (see Observability below)" : "")")
  # chi-square plausibility at a glance: E[J] = dof for healthy noise, and
  # the Wilson-Hilferty 3-sigma band verdict with its reason. The two
  # failure directions read very differently and say so explicitly: :high
  # is the alarm (bad data or model mismatch), :low means J is far BELOW
  # the expectation (sigmas overstate the errors, the normal signature of
  # a noise-free synthetic set) and is NOT an alarm.
  within = get(metadata, "se_j_within_3sigma", nothing)
  bandtxt = if within === nothing
    "band $(reason)"
  elseif Bool(within)
    "J within 3σ band ✓"
  elseif reason == "low"
    "J far BELOW the expected value (sigmas overstate the errors; normal for a noise-free set, not an alarm)"
  else
    "J OUTSIDE 3σ band ($(reason))"
  end
  # weakly observable at the estimate: the run completed, but the result
  # must not be used (the flows of the affected branches are left out)
  if get(metadata, "se_result_usable", true) == false
    push!(parts, "🔴 RESULT UNUSABLE: weakly observable at the estimated state ($(length(get(metadata, "se_weak_branches", Any[]))) branch flow(s) above the bound and not written, $(get(metadata, "se_weak_buses", "?")) affected bus(es); see run.log)")
  end
  # J/dof leads: J alone grows with the number of measurements, so the same
  # healthy set reads as an alarm on a larger case. The ratio is the number a
  # reader can judge at a glance.
  se_j = Float64(get(metadata, "se_objective", NaN))
  se_dof = get(metadata, "se_dof", "?")
  jratio = se_dof isa Number && se_dof > 0 ? string(round(se_j / se_dof; digits = 2)) : "n/a"
  # the iteration count is the maximum over the passes of the run (a tap
  # estimation solves twice); when the final solve needed fewer, both are
  # shown so the number is not read as the iterations of the reported solve
  se_it = get(metadata, "se_iterations", "?")
  se_it_last = get(metadata, "se_iterations_last_solve", nothing)
  it_txt = (se_it_last isa Number && se_it isa Number && se_it_last != se_it) ? "$(se_it) iteration(s) (max over the passes; final solve $(se_it_last))" : "$(se_it) iteration(s)"
  push!(parts, "$(it_txt), J/dof = $(jratio) (J = $(round(se_j; digits = 3)), dof = $(se_dof)), $(bandtxt)")
  # a set that measures the same quantity twice inflates J on its own; without
  # this note the page shows an alarming J and no cause
  se_dup = get(metadata, "se_duplicate_rows", 0)
  se_dup isa Number && se_dup > 0 && push!(parts, "$(Int(se_dup)) measurement(s) repeat an already measured quantity (regenerate the set: this alone inflates J)")
  # J_active: present only when replacement suppression removed rows from
  # the state; the band verdict above stays on the honest J
  se_ja = get(metadata, "se_objective_active", nothing)
  se_ja isa Number && push!(parts, "J_active = $(round(Float64(se_ja); digits = 3)) (dof = $(get(metadata, "se_dof_active", "?")), without $(get(metadata, "se_suppressed_rows", "?")) suppressed row(s))")
  push!(parts, "$(get(metadata, "se_suspicious", 0)) suspicious, $(get(metadata, "se_eliminations", 0)) eliminated")
  se_rm = String(get(metadata, "se_robust_mode", get(metadata, "se_robust", false) ? "staged" : "off"))
  se_rm == "staged" && push!(parts, "robust R modification on (staged, k1=$(get(metadata, "se_robust_k1", 3.0)), k2=$(get(metadata, "se_robust_k2", 6.0)))")
  # the 6.0 fallback is HISTORY, not a default: runs from before the
  # metadata key existed were solved with the service literal 6.0, so that
  # is the honest value to show for them. Do not "correct" it to the
  # current 4.0, that would misreport old runs.
  se_rm == "replacement" && push!(parts, "bad-data suppression on (replacement, k_suppress=$(get(metadata, "se_k_suppress", 6.0)), sigma=$(get(metadata, "se_suppression_sigma", 2000.0)))")
  # released taps: J of the continuous estimate versus J after the
  # mandatory fixation to the mechanical step (the tap left the state there)
  # The tap fallback must be impossible to miss: its J measures the
  # transferred steps, not estimates. Marked line, not a footnote.
  if get(metadata, "se_tap_fallback_used", false) == true
    push!(parts, string("WARNING: ", _se_tap_fallback_note(metadata)))
  end
  tapc = Int(get(metadata, "se_tap_count", 0))
  if tapc > 0 && get(metadata, "se_tap_fallback_used", false) != true
    jb = get(metadata, "se_tap_j_before", nothing)
    ja = get(metadata, "se_tap_j_after", nothing)
    fixedtxt = get(metadata, "se_tap_fixed", false) == true ? "" : " (NOT fixed)"
    # the regulator count only where it says more than the transformer
    # count (a transformer with a ratio and a phase changer); runs before
    # 0.60.0 have no regulator count
    regc = get(metadata, "se_tap_regulators", nothing)
    regtxt = (regc isa Integer && regc != tapc) ? ", $(regc) regulator(s)" : ""
    push!(parts, "tap estimation: $(tapc) transformer(s)$(regtxt), J $(jb === nothing ? "?" : round(Float64(jb); sigdigits = 3)) before fixation -> $(ja === nothing ? "?" : round(Float64(ja); sigdigits = 3)) after$(fixedtxt)")
    # off-grid interpretation: a band failure that only
    # appears through the fixation must not be read as bad data
    if get(metadata, "se_tap_offgrid_residual", false) == true
      push!(parts, "off-grid tap residual: the J jump comes from rounding to the mechanical step (true position between steps, or wrong step table), NOT from bad data")
    end
  end
  return _webui_escape(join(parts, " | "))
end

## topology panel on the SE result page (all advisory): the stage-1
## precheck findings, the stage-2 suspected stations, the explicit
## hypothesis-test button (stage 3 never runs automatically), and the
## ranked recommendation table once topology_hypotheses.md exists
function _webui_se_topology_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  get(metadata, "run_mode", "") == "se" || return ""
  esc = _webui_escape
  pre = get(metadata, "se_topology_findings", nothing)
  stations = get(metadata, "se_topology_station_findings", nothing)
  run_id = String(get(result, "run_id", ""))
  outdir = String(get(result, "output_dir", ""))
  hypfile = isempty(outdir) ? "" : joinpath(outdir, "topology_hypotheses.md")
  havePre = pre isa AbstractVector && !isempty(pre)
  haveSt = stations isa AbstractVector && !isempty(stations)
  haveHyp = !isempty(hypfile) && isfile(hypfile)
  showButton = get(result, "success", false) == true && !isempty(run_id)
  (havePre || haveSt || haveHyp || showButton) || return ""
  parts = String["<section class=\"panel\"><h2>Topology validation (advisory)</h2>"]
  if havePre
    # every finding is in se_topology.csv; a run from before that file
    # existed shows the name without a link
    rows = ["<tr><td>$(esc(String(get(f, "severity", ""))))</td><td><code>$(esc(String(get(f, "kind", ""))))</code></td><td>$(esc(String(get(f, "location", ""))))</td><td>$(esc(String(get(f, "evidence", ""))))</td></tr>" for f in first(pre, _WEBUI_LONG_TABLE_MAX_ROWS)]
    push!(parts, "<h3>Pre-check findings</h3>", _webui_long_table("<tr><th>severity</th><th>kind</th><th>location</th><th>evidence</th></tr>", rows; total = length(pre), csv = _webui_run_artifact_link(run_id, outdir, "se_topology.csv")))
  elseif get(metadata, "se_topology_precheck_summary", "") != ""
    push!(parts, "<p>$(esc(String(get(metadata, "se_topology_precheck_summary", ""))))</p>")
  end
  if haveSt
    rows = join(("<tr><td>$(esc(String(get(f, "location", ""))))</td><td>$(esc(String(get(f, "evidence", ""))))</td><td>$(esc(join(get(f, "notes", String[]), ", ")))</td></tr>" for f in stations), "")
    push!(parts, "<h3>Suspected topology error</h3><p>The bad-data elimination exhausted while the band stayed high and the suspects cluster at one station: this is the fingerprint of a wrong service state, not of bad telemetry.</p><div style=\"overflow-x:auto\"><table class=\"details\"><thead><tr><th>station</th><th>clustered suspects</th><th>notes</th></tr></thead><tbody>$(rows)</tbody></table></div>")
  end
  if haveHyp
    # render the markdown table of the artifact inline (simple pipe parse)
    lines = readlines(hypfile)
    trows = String[]
    thead = ""
    for l in lines
      startswith(l, "|") || continue
      cells = [strip(c) for c in split(l, "|")[2:(end - 1)]]
      all(c -> all(x -> x in ('-', ':', ' '), c), cells) && continue
      if isempty(thead)
        thead = join(("<th>$(esc(String(c)))</th>" for c in cells), "")
      else
        push!(trows, string("<tr>", join(("<td>$(esc(String(c)))</td>" for c in cells), ""), "</tr>"))
      end
    end
    isempty(thead) || push!(parts, "<h3>Hypothesis test (ranked recommendations)</h3><div style=\"overflow-x:auto\"><table class=\"details\"><thead><tr>$(thead)</tr></thead><tbody>$(join(trows, ""))</tbody></table></div><p class=\"field-help\">Recommendations only: nothing has been switched. Full report: topology_hypotheses.md in the artifacts.</p>")
  end
  if showButton
    push!(parts, "<form method=\"post\" action=\"/stateestimation/topology-hypotheses\" data-busy=\"Testing hypotheses, this runs several estimations…\"><input type=\"hidden\" name=\"run_id\" value=\"$(esc(run_id))\"><button type=\"submit\">Test topology hypotheses</button> <span class=\"field-help\">Re-runs the estimation per candidate status toggle on working copies (up to 5 candidates); switches NOTHING.</span></form>")
  end
  push!(parts, "</section>")
  return join(parts, "")
end

## released-tap estimate table on the SE result page: one row per tap
## regulator (0.60.0) with the estimate, the transferred and estimated steps on the
## changer's own steps (never raw ratios as positions), the J change of the fixation,
## mRIDs for CGMES cases (MATPOWER/DTF rows are addressed by branch and
## name). Runs in the history from before 0.60.0 carry the old row keys
## (model_step, electrical_step, fixed_step, change) and keep the old
## column set (_webui_se_tap_rows_pre060).
function _webui_se_tap_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  get(metadata, "run_mode", "") == "se" || return ""
  rows = get(metadata, "se_tap_estimates", nothing)
  esc = _webui_escape
  # the fallback line stands above the table, whose rows then say
  # "not estimated (fallback not converged)" or "(fallback worse fit)"
  fallback_line = get(metadata, "se_tap_fallback_used", false) == true ? string("<p class=\"warning\">", esc(_se_tap_fallback_note(metadata)), "</p>") : ""
  (rows isa AbstractVector && !isempty(rows)) || return isempty(fallback_line) ? "" : string("<section class=\"panel\"><h2>Transformer tap estimates</h2>", fallback_line, "</section>")
  head, body = any(t -> haskey(t, "step_estimated"), rows) ? _webui_se_tap_rows(rows) : _webui_se_tap_rows_pre060(rows)
  jb = get(metadata, "se_tap_j_before", nothing)
  ja = get(metadata, "se_tap_j_after", nothing)
  db = get(metadata, "se_tap_dof_before", "?")
  da = get(metadata, "se_tap_dof_after", "?")
  jline = (jb === nothing || ja === nothing || !isempty(fallback_line)) ? fallback_line : "<p>J before fixation: <strong>$(round(Float64(jb); sigdigits = 4))</strong> (dof $(db)) &rarr; J after fixation: <strong>$(round(Float64(ja); sigdigits = 4))</strong> (dof $(da)). After the fixation the tap is no state variable any more; a large J after with a small J before means the estimated position sits between mechanical steps.</p>"
  return string(
    "<section class=\"panel\"><h2>Transformer tap estimates</h2>", jline,
    _webui_long_table(head, body; csv = _webui_run_artifact_link(String(get(result, "run_id", "")), String(get(result, "output_dir", "")), "se_tap_estimates.csv")),
    "</section>",
  )
end

# the note of a regulator row as a status suffix
const _WEBUI_TAP_NOTE_SUFFIX = Dict{String,String}(
  "relative_only" => "relative only",
  "conditional" => "conditional on the frozen shift",
  "sign_from_start" => "sign from the start",
  "p_from_schedule" => "P from the schedule",
)

## header and body rows of the tap table for regulator rows (0.60.0
## metadata keys, the columns of se_tap_estimates.csv): which changer, the
## transferred step, the estimated step and the raw estimate before
## rounding, Delta U, ratio and angle at the estimate, the deviation and
## the status with the notice as tooltip
function _webui_se_tap_rows(rows::AbstractVector)
  esc = _webui_escape
  anymrid = any(!isempty(String(something(get(t, "mrid", ""), ""))) for t in rows)
  num(v, f) = v isa Real ? string(f(Float64(v))) : "-"
  step(v) = v isa Integer ? string(v) : num(v, x -> round(x; digits = 2))
  head = string("<tr><th>Branch</th><th>Transformer</th>", anymrid ? "<th>mRID</th>" : "", "<th>Regulator</th><th>Transferred step</th><th>Estimated step</th><th>Estimated step (raw)</th><th>Delta U</th><th>Ratio</th><th>Angle (deg)</th><th>Deviation</th><th>Status</th></tr>")
  body = String[]
  for t in rows
    st = String(something(get(t, "status", "estimated"), "estimated"))
    calculated = st == "calculated"
    reason = String(something(get(t, "reason", "none"), "none"))
    dev = get(t, "deviation_steps", nothing)
    # machine transformers are never estimated: their tap is no state
    # variable, the position is back-calculated after the run and marked so
    status = if calculated
      "calculated (machine transformer, not estimated)"
    elseif reason == "no_changer"
      "not released (no tap changer of the released kind)"
    elseif st == "not_estimated"
      "not estimated ($(replace(reason, "_" => " ")))"
    elseif st == "out_of_range"
      # estimated too far outside the band: not taken over
      "out of range (transferred step kept)"
    elseif get(t, "out_of_range", false) == true && get(t, "fixed", false) == true
      # estimated outside the band within 2 sigma_s of its end
      "fixed to the band end step"
    elseif get(t, "fixed", false) == true
      # a nonzero deviation means the model carried a wrong step and the
      # run corrected it; "confirmed" says the transferred step was right
      (dev isa Real && abs(dev) >= 0.01) ? "fixed (corrected)" : "fixed (transferred step confirmed)"
    else
      "not fixed"
    end
    suffix = get(_WEBUI_TAP_NOTE_SUFFIX, String(something(get(t, "note", "none"), "none")), "")
    isempty(suffix) || (status = string(status, ", ", suffix))
    notice = String(something(get(t, "notice", ""), ""))
    kind = String(something(get(t, "kind", ""), ""))
    alpha = get(t, "alpha_deg", nothing)
    changer = String(something(get(t, "changer", ""), ""))
    reg = calculated ? "ratio" : string(isempty(changer) ? "-" : changer, isempty(kind) || kind == "none" ? "" : " ($(kind)$(alpha isa Real ? ", alpha $(round(Float64(alpha); digits = 2)) deg" : ""))")
    devtxt = dev isa Real ? (dev > 0 ? string("+", step(dev)) : step(dev)) : "-"
    push!(body, string(
      "<tr><td>", get(t, "branch", "?"), "</td><td>", esc(String(something(get(t, "name", ""), ""))), "</td>",
      anymrid ? string("<td>", esc(String(something(get(t, "mrid", ""), ""))), "</td>") : "",
      "<td>", esc(reg), "</td><td>", step(get(t, "step_transferred", nothing)), "</td><td>", step(get(t, "step_estimated", nothing)), "</td><td>", num(get(t, "step_estimated_raw", nothing), x -> round(x; digits = 3)), "</td><td>", num(get(t, "du_est", nothing), x -> round(x; sigdigits = 4)), "</td><td>", num(get(t, "ratio_est", nothing), x -> round(x; digits = 5)), "</td><td>", num(get(t, "angle_est_deg", nothing), x -> round(x; digits = 3)), "</td><td>", devtxt, "</td>",
      "<td", isempty(notice) ? "" : string(" title=\"", esc(notice), "\""), ">", esc(status), "</td></tr>",
    ))
  end
  return head, body
end

## header and body rows of the tap table for a run from before 0.60.0 (one
## row per transformer, old metadata keys), as that release rendered them
function _webui_se_tap_rows_pre060(rows::AbstractVector)
  esc = _webui_escape
  anymrid = any(!isempty(String(get(t, "mrid", ""))) for t in rows)
  anypst = any(String(get(t, "mode", "ratio")) != "ratio" for t in rows)
  # model step and change next to the estimate: whether a tap was wrong and
  # got corrected is the question a reader brings to this table
  head = string("<tr><th>Branch</th><th>Transformer</th>", anymrid ? "<th>mRID</th>" : "", "<th>Mode</th><th>Model step</th><th>Electrical step</th><th>Fixed step</th><th>Change</th>", anypst ? "<th>Shift step (el.)</th><th>Shift step (fixed)</th>" : "", "<th>Status</th></tr>")
  body = String[]
  for t in rows
    mode = String(get(t, "mode", "ratio"))
    fr = String(get(t, "frozen_reason", "none"))
    status = if String(get(t, "source", "estimated")) == "calculated"
      "calculated (machine transformer, not estimated)"
    elseif !(fr in ("none", ""))
      "frozen ($(replace(fr, "_" => " ")))"
    elseif get(t, "out_of_range", false) == true
      "out of range (clamped)"
    elseif get(t, "fixed", false) == true
      ch = String(string(get(t, "change", "")))
      (ch == "" || all(c -> c in ('0', ' ', '/'), ch)) ? "fixed (model step confirmed)" : "fixed (corrected)"
    else
      "not fixed"
    end
    push!(body, string(
      "<tr><td>", get(t, "branch", "?"), "</td><td>", esc(String(get(t, "name", ""))), "</td>",
      anymrid ? string("<td>", esc(String(get(t, "mrid", ""))), "</td>") : "",
      "<td>", esc(mode), "</td><td>", get(t, "model_step", "-"), "</td><td>", get(t, "electrical_step", "?"), "</td><td>", get(t, "fixed_step", "?"), "</td><td>", get(t, "change", "-"), "</td>",
      anypst ? string("<td>", mode == "ratio" ? "-" : get(t, "electrical_shift_step", "?"), "</td><td>", mode == "ratio" ? "-" : get(t, "fixed_shift_step", "?"), "</td>") : "",
      "<td>", esc(status), "</td></tr>",
    ))
  end
  return head, body
end

## result-summary card for an SE-started power flow (run_mode == "powerflow_se_start")
function _webui_se_start_summary(result::AbstractDict)::Union{Nothing,String}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return nothing
  get(metadata, "run_mode", "") == "powerflow_se_start" || return nothing
  pickup = Float64(get(metadata, "slack_pickup_mw", NaN))
  parts = ["$(get(metadata, "se_start_mode", "?")) from SE run $(get(metadata, "se_run_id", "?")); slack pickup $(round(pickup; digits = 4)) MW"]
  # deviation of the PF solution from the estimated state (how far the
  # model pulls away from the measured operating point)
  maxdvm = Float64(get(metadata, "se_pf_max_dvm_pu", NaN))
  if isfinite(maxdvm)
    push!(parts, "deviation to SE state: max |ΔVm| $(round(maxdvm; sigdigits = 3)) pu at $(get(metadata, "se_pf_max_dvm_bus", "?")), max |Δθ| $(round(Float64(get(metadata, "se_pf_max_dva_deg", NaN)); sigdigits = 3))° at $(get(metadata, "se_pf_max_dva_bus", "?")) (se_pf_deviation.csv)")
  end
  return _webui_escape(join(parts, " | "))
end

# --- observability gaps on the SE result page (1.1.0) ----------------------
#
# A state estimation on a set that is not observable (or weakly observable
# at its estimate) gets an "Observability" section: the traffic light with
# the counts, the observable islands, the unobservable branches, the bus
# table of an estimate per observable island, and three buttons. Two
# buttons repeat the run through the ordinary run route (POST /powerflow/run)
# with the run's own settings and another on_unobservable; the third opens
# the placement page.

## The SE run form of `result` as hidden fields, for a repeat from the
## result page: the case, the configuration, the measurement set and the
## settings the run was submitted with (`webui_request_settings`: the
## configuration overrides by their form field, the request-only fields as
## they are, the sigma table as its se_sigma_lvl_* rows). The caller adds
## the field that changes (se_on_unobservable, se_placement_kind). Without
## recorded settings the repeat takes the case configuration.
function _webui_se_rerun_fields(result::AbstractDict)::Vector{Pair{String,String}}
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || (metadata = Dict{String,Any}())
  fields = Pair{String,String}["se_mode" => "true"]
  casefile = String(something(get(result, "casefile", nothing), ""))
  push!(fields, "casefile" => basename(casefile))
  push!(fields, "config_file" => String(something(get(result, "config_file", nothing), "")))
  mf = String(something(get(metadata, "se_measurement_file", nothing), ""))
  isempty(mf) || push!(fields, "measurement_file" => basename(mf))
  # the estimated set of a table, so the repeat runs on the same timestamp
  # (a set without one by its request value)
  if haskey(metadata, "se_measurement_timestamp")
    mts = String(something(metadata["se_measurement_timestamp"], ""))
    push!(fields, "se_timestamp" => _measurement_set_label(mts))
  end
  settings = get(metadata, "webui_request_settings", nothing)
  settings isa AbstractDict || return fields
  text(v) = v isa Bool ? (v ? "true" : "false") : string(v)
  for key in sort!([String(k) for k in keys(settings)])
    v = settings[key]
    if key == _WEBUI_SIGMA_LEVEL_KEY
      v isa AbstractDict || continue
      levels = sort!([String(k) for k in keys(v)]; by = k -> something(tryparse(Float64, k), Inf))
      push!(fields, "se_sigma_lvl_n" => string(length(levels)))
      push!(fields, "se_sigma_lvl_stored" => "1")
      for (i, lvl) in enumerate(levels)
        push!(fields, "se_sigma_lvl_$(i)_vn_kv" => lvl)
        row = v[lvl]
        row isa AbstractDict || continue
        for col in _WEBUI_SIGMA_LEVEL_SIGMA_COLUMNS
          haskey(row, col) && push!(fields, "se_sigma_lvl_$(i)_$(col)" => text(row[col]))
        end
      end
      continue
    end
    # the field the button sets, and the fields the form posts above
    key in ("state_estimation.observability.on_unobservable", "casefile", "config_file") && continue
    spec_idx = findfirst(sp -> sp.config_key == key, WEBUI_OPTION_SPECS)
    field = spec_idx !== nothing ? WEBUI_OPTION_SPECS[spec_idx].field : (key in _WEBUI_CASE_PROFILE_EXTRA_FIELDS ? key : "")
    isempty(field) && continue
    v === nothing && continue
    push!(fields, field => text(v))
  end
  return fields
end

_webui_hidden_fields(fields) = join(("<input type=\"hidden\" name=\"$(_webui_escape(k))\" value=\"$(_webui_escape(v))\">" for (k, v) in fields), "")

## a CSV artifact of an SE run as named rows: leading comment lines (the
## version line of se_state.csv) skipped, the delimiter from the header
function _webui_se_csv_rows(path::AbstractString)::Vector{Dict{String,String}}
  isfile(path) || return Dict{String,String}[]
  lines = [l for l in readlines(path) if !startswith(l, "#") && !isempty(strip(l))]
  isempty(lines) && return Dict{String,String}[]
  head = strip(lines[1])
  delimiter = count(==(';'), head) > count(==(','), head) ? ';' : ','
  header = _webui_compare_split_csv(head, delimiter)
  rows = Dict{String,String}[]
  for line in lines[2:end]
    parts = _webui_compare_split_csv(strip(line), delimiter)
    length(parts) == length(header) && push!(rows, Dict(header[k] => parts[k] for k in eachindex(header)))
  end
  return rows
end

# --- long tables on result pages ---------------------------------------------
#
# A table that grows with the network (observable islands, unobservable
# branches, buses, placement steps, tap regulators) would flood the result
# page of a large case. The server renders at most
# `_WEBUI_LONG_TABLE_MAX_ROWS` rows, the rest is only in the CSV file of the
# table. Of the rendered rows the page shows `_WEBUI_LONG_TABLE_VISIBLE_ROWS`
# at first; a range slider shows more without a reload. Without JavaScript
# the slider stays hidden and every rendered row shows. The count above the
# table always says how many rows show of how many there are.
const _WEBUI_LONG_TABLE_MAX_ROWS = 500
const _WEBUI_LONG_TABLE_VISIBLE_ROWS = 20

# Placed right after its table: `document.currentScript.previousElementSibling`
# is the table's wrapper, so several tables on one page never share state.
# The slider label carries `hidden` in the HTML and is shown here, so a page
# without JavaScript offers no control that does nothing.
const _WEBUI_LONG_TABLE_SCRIPT = "<script>(function(){var t=document.currentScript.previousElementSibling,r=t.querySelector('.long-table-slider input'),o=t.querySelector('.long-table-shown'),rows=t.querySelectorAll('tbody > tr');function f(){var n=Math.min(parseInt(r.value,10)||0,rows.length);for(var i=0;i<rows.length;i++){rows[i].hidden=i>=n;}o.textContent=n;}r.parentNode.hidden=false;r.addEventListener('input',f);f();})();</script>"

## Link to the artifact `name` of run `run_id` when the file exists in
## `output_dir`, else the name as code.
function _webui_run_artifact_link(run_id::AbstractString, output_dir::AbstractString, name::AbstractString)::String
  (isempty(run_id) || isempty(output_dir) || !isfile(joinpath(output_dir, name))) && return "<code>$(_webui_escape(name))</code>"
  return "<a href=\"/powerflow/artifact/$(_webui_urlencode(run_id))/$(_webui_urlencode(name))\">$(_webui_escape(name))</a>"
end

## A long table: `head` is the header row (`<tr>...</tr>`), `rows` the
## rendered body rows, of which at most `_WEBUI_LONG_TABLE_MAX_ROWS` are
## used. `total` is the row count of the whole table (callers that cut the
## rows before rendering pass it), `csv` the link to the file with all rows
## (empty: no file). Above the table: the count and the CSV link, and the
## slider when more than `_WEBUI_LONG_TABLE_VISIBLE_ROWS` rows are rendered.
## Below it, when rows were cut: a line naming the cap and the file.
function _webui_long_table(head::AbstractString, rows::AbstractVector{<:AbstractString}; total::Integer = length(rows), csv::AbstractString = "", table_class::AbstractString = "details")::String
  rendered = first(rows, _WEBUI_LONG_TABLE_MAX_ROWS)
  n = length(rendered)
  total = max(total, n)
  visible = _WEBUI_LONG_TABLE_VISIBLE_ROWS
  slider = n > visible
  io = IOBuffer()
  print(io, "<div class=\"long-table\"><div class=\"long-table-bar\"><span class=\"long-table-count\"><output class=\"long-table-shown\">", n, "</output> of <span class=\"long-table-total\">", total, "</span> rows</span>")
  slider && print(io, "<label class=\"long-table-slider\" hidden>show <input type=\"range\" min=\"", visible, "\" max=\"", n, "\" step=\"1\" value=\"", visible, "\"></label>")
  isempty(csv) || print(io, "<span class=\"long-table-csv\">", csv, "</span>")
  print(io, "</div><div class=\"table-scroll\"><table class=\"", table_class, "\"><thead>", head, "</thead><tbody>")
  for r in rendered
    print(io, r)
  end
  print(io, "</tbody></table></div>")
  total > n && print(io, "<p class=\"field-help long-table-cap\">First ", n, " of ", total, " rows; all rows in ", isempty(csv) ? "the run artifacts" : csv, ".</p>")
  print(io, "</div>")
  slider && print(io, _WEBUI_LONG_TABLE_SCRIPT)
  return String(take!(io))
end

## Whether the result page of an SE run gets the Observability section: a
## set that is not observable, an estimate per observable island, restored
## rows, or a weak class at the estimate.
function _webui_se_has_gap(metadata::AbstractDict)::Bool
  get(metadata, "run_mode", "") == "se" || return false
  String(get(metadata, "se_observability_quality", "")) == "not_observable" && return true
  n = get(metadata, "se_observable_islands", 0)
  (n isa Integer && n > 0) && return true
  r = get(metadata, "se_restored_rows", 0)
  (r isa Integer && r > 0) && return true
  return get(metadata, "se_weakly_observable", false) == true || get(metadata, "se_result_usable", true) == false
end

function _webui_se_observability_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  _webui_se_has_gap(metadata) || return ""
  esc = _webui_escape
  run_id = String(get(result, "run_id", ""))
  od = String(get(result, "output_dir", ""))
  success = get(result, "success", false) == true
  art(name) = isempty(od) ? "" : joinpath(od, name)
  link(name) = _webui_run_artifact_link(run_id, od, name)
  num(k) = (v = get(metadata, k, 0); v isa Integer ? v : 0)
  mode = String(get(metadata, "se_on_unobservable", "abort"))
  parts = String["<section class=\"panel se-observability\" id=\"se-observability\"><h2>Observability</h2>"]
  # the traffic light: red stops (not observable, nothing estimated), yellow
  # is an estimate with a gap (per observable island, through restored
  # rows, weakly observable)
  deficits = "rank deficit $(num("se_rank_deficit")) (angles $(num("se_angle_rank_deficit")), magnitudes $(num("se_magnitude_rank_deficit")))"
  lights = String[]
  if !success && String(get(metadata, "se_observability_quality", "")) == "not_observable"
    push!(lights, "<p class=\"se-light se-light-red\">🔴 Not observable: $(num("se_observable_islands")) observable island(s), $(deficits), $(num("se_unobservable_branches")) unobservable branch(es). Nothing was estimated.</p>")
  elseif success
    num("se_restored_rows") > 0 && push!(lights, "<p class=\"se-light se-light-yellow\">🟡 Observable through $(num("se_restored_rows")) restored row(s) from the schedule (before: $(deficits)).</p>")
    if num("se_observable_islands") > 0
      push!(lights, "<p class=\"se-light se-light-yellow\">🟡 $(num("se_observable_islands_estimated")) of $(num("se_observable_islands")) observable island(s) estimated, $(num("se_buses_not_estimated")) bus(es) not estimated, $(num("se_unobservable_branches")) branch flow(s) left empty.</p>")
    end
    if get(metadata, "se_weakly_observable", false) == true || get(metadata, "se_result_usable", true) == false
      push!(lights, "<p class=\"se-light se-light-yellow\">🟡 Weakly observable at the estimate: $(length(get(metadata, "se_weak_branches", Any[]))) branch(es) above the flow bound, $(get(metadata, "se_weak_buses", 0)) affected bus(es).</p>")
    end
  end
  append!(parts, lights)
  # the observable islands: more than one bus one per row, single-bus
  # islands as a count, the full list in the CSV
  island_rows = _webui_se_csv_rows(art("se_observable_islands.csv"))
  if !isempty(island_rows)
    groups = Dict{String,Vector{Dict{String,String}}}()
    order = String[]
    for r in island_rows
      label = get(r, "observable_island", "")
      isempty(label) && continue
      haskey(groups, label) || push!(order, label)
      push!(get!(groups, label, Dict{String,String}[]), r)
    end
    multi = [l for l in order if length(groups[l]) > 1]
    single = [l for l in order if length(groups[l]) == 1]
    trs = [begin
      rs = groups[l]
      names = join((esc(get(r, "name", "")) for r in first(rs, 5)), ", ") * (length(rs) > 5 ? ", ..." : "")
      est = count(r -> get(r, "estimated", "") == "true", rs)
      rel = any(r -> get(r, "relative_angle", "") == "true", rs)
      "<tr><td>$(esc(l))</td><td>$(esc(get(rs[1], "network_island", "")))</td><td>$(length(rs))</td><td>$(names)</td><td>$(success ? string(est, " of ", length(rs)) : "no")</td><td>$(rel ? "relative" : "")</td></tr>"
    end for l in first(multi, _WEBUI_LONG_TABLE_MAX_ROWS)]
    push!(parts, "<h3>Observable islands</h3><p class=\"field-help\">$(length(multi)) island(s) with more than one bus, $(length(single)) single-bus island(s). Every bus with its island: $(link("se_observable_islands.csv")).</p>",
          isempty(multi) ? "" : _webui_long_table("<tr><th>island</th><th>network island</th><th>buses</th><th>first buses</th><th>estimated</th><th>angles</th></tr>", trs; total = length(multi), csv = link("se_observable_islands.csv")))
  end
  branch_rows = _webui_se_csv_rows(art("se_unobservable_branches.csv"))
  if !isempty(branch_rows)
    trs = ["<tr><td><code>$(esc(get(r, "name", "")))</code></td><td>$(esc(get(r, "from", "")))</td><td>$(esc(get(r, "to", "")))</td><td>$(esc(replace(get(r, "reason", ""), "_" => " ")))</td></tr>" for r in first(branch_rows, _WEBUI_LONG_TABLE_MAX_ROWS)]
    push!(parts, "<h3>Unobservable branches</h3><p>$(length(branch_rows)) branch(es) whose flow follows from no measurement$(success ? "; their flows are left empty" : "").</p>",
          _webui_long_table("<tr><th>branch</th><th>from</th><th>to</th><th>reason</th></tr>", trs; total = length(branch_rows), csv = link("se_unobservable_branches.csv")))
  end
  restored = _webui_se_csv_rows(art("se_restored_rows.csv"))
  restored_buses = Set(get(r, "name", "") for r in restored)
  if !isempty(restored)
    trs = ["<tr><td>$(esc(get(r, "name", "")))</td><td>$(esc(get(r, "quantity", "")))</td><td>$(esc(get(r, "value", "")))</td><td>$(esc(get(r, "sigma", "")))</td><td>$(esc(replace(get(r, "source", ""), "_" => " ")))</td></tr>" for r in first(restored, _WEBUI_LONG_TABLE_MAX_ROWS)]
    push!(parts, "<h3>Restored rows</h3><p class=\"field-help\">Replacement values from the schedule (origin pseudo_restore in measurements_verdict.csv).</p>",
          _webui_long_table("<tr><th>bus</th><th>quantity</th><th>value</th><th>sigma</th><th>source</th></tr>", trs; total = length(restored), csv = link("se_restored_rows.csv")))
  end
  # the bus table of the estimate: observable island, relative angles
  # marked, a bus not estimated grey with empty values (never zero)
  state_rows = success ? _webui_se_csv_rows(art("se_state.csv")) : Dict{String,String}[]
  if !isempty(state_rows) && (num("se_observable_islands") > 0 || !isempty(restored))
    rel = Dict(get(r, "name", "") => get(r, "relative_angle", "") == "true" for r in island_rows)
    trs = [begin
      name = get(r, "bus", "")
      est = get(r, "estimated", "true") == "true"
      vm = est ? esc(get(r, "vm_pu", "")) : ""
      va = est ? esc(get(r, "va_deg", "")) : ""
      marks = String[]
      est && get(rel, name, false) && push!(marks, "relative angle")
      name in restored_buses && push!(marks, "restored row")
      est || push!(marks, "not estimated")
      "<tr class=\"$(est ? "se-bus-estimated" : "se-bus-not-estimated")\"><td>$(esc(name))</td><td>$(esc(get(r, "observable_island", "")))</td><td>$(vm)</td><td>$(va)$(est && get(rel, name, false) ? " <span class=\"se-relative-mark\" title=\"angle relative to the reference of its observable island\">rel.</span>" : "")</td><td>$(join(marks, ", "))</td></tr>"
    end for r in first(state_rows, _WEBUI_LONG_TABLE_MAX_ROWS)]
    push!(parts, "<h3>Buses</h3>",
          _webui_long_table("<tr><th>bus</th><th>observable island</th><th>Vm (pu)</th><th>Va (deg)</th><th>note</th></tr>", trs; total = length(state_rows), csv = link("se_state.csv"), table_class = "details se-bus-table"))
  end
  # the three buttons: repeat with another on_unobservable, or open the
  # placement page; the repeat posts the run's own settings
  fields = _webui_se_rerun_fields(result)
  hidden = _webui_hidden_fields(fields)
  button(value, label, note) = "<form method=\"post\" action=\"/powerflow/run\" class=\"se-gap-action\" data-busy=\"Starting the state estimation…\">$(hidden)<input type=\"hidden\" name=\"se_on_unobservable\" value=\"$(value)\"><button type=\"submit\"$(mode == value && success ? " class=\"secondary-button\"" : "")>$(label)</button> <span class=\"field-help\">$(note)</span></form>"
  push!(parts, "<h3>Next step $(_webui_help_link("state_estimation.observability.on_unobservable", "On gaps"))</h3><div class=\"se-gap-actions\">",
        button("observable_islands", "Estimate observable islands one by one", "each observable island with its own reference; relative angles, empty flows on unobservable branches"),
        button("scheduled", "Estimate with scheduled substitute values", "replacement values from the schedule close the gaps first, the rest per observable island"),
        isempty(run_id) ? "" : "<form method=\"get\" action=\"/stateestimation/placement\" class=\"se-gap-action\"><input type=\"hidden\" name=\"run_id\" value=\"$(esc(run_id))\"><button type=\"submit\">Suggest measurement places</button> <span class=\"field-help\">injection, flow or PMU places step by step until the set is observable</span></form>",
        "</div></section>")
  return join(parts, "")
end

## The Areas section of an SE run with state_estimation.multi_area.mode =
## two_level (1.2.0): one line with passes, J and the largest difference to
## the integrated estimate, the area table (se_areas.csv), the border table
## (se_area_borders.csv) and the link to the comparison per state
## (se_area_compare.csv); a refusal of the method as one line with its
## reason. Empty for every other run.
function _webui_se_multi_area_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  haskey(metadata, "se_multi_area") || return ""
  esc = _webui_escape
  run_id = String(get(result, "run_id", ""))
  od = String(get(result, "output_dir", ""))
  art(name) = isempty(od) ? "" : joinpath(od, name)
  link(name) = _webui_run_artifact_link(run_id, od, name)
  parts = String["<section class=\"panel se-multi-area\" id=\"se-multi-area\"><h2>Areas</h2>"]
  if metadata["se_multi_area"] != true
    push!(parts, "<p>The multi-area estimation did not run: $(esc(string(get(metadata, "se_multi_area_error", ""))))</p></section>")
    return join(parts, "")
  end
  conv = get(metadata, "se_multi_area_converged", false) == true
  fmt(x; d = 3) = x isa Real ? string(round(Float64(x); sigdigits = d)) : ""
  diff = haskey(metadata, "se_multi_area_max_dvm_pu") && metadata["se_multi_area_max_dvm_pu"] !== nothing ? "; largest difference to the integrated estimate $(fmt(metadata["se_multi_area_max_dvm_pu"])) pu, $(fmt(metadata["se_multi_area_max_dva_deg"])) deg ($(link("se_area_compare.csv")))" : ""
  push!(parts, "<p>$(get(metadata, "se_multi_area_areas", 0)) area(s), $(get(metadata, "se_multi_area_tie_branches", 0)) tie branch(es), $(conv ? "converged" : "not converged") after $(get(metadata, "se_multi_area_passes", 0)) pass(es), J $(fmt(get(metadata, "se_multi_area_objective", nothing); d = 6)) (dof $(get(metadata, "se_multi_area_dof", "")))$(diff).</p>")
  # each area decides the release of its tap regulators; a difference to
  # the integrated decision is named here and in run.log
  nrel = get(metadata, "se_multi_area_tap_release_differences", nothing)
  (nrel isa Integer && nrel > 0) && push!(parts, "<p class=\"warning\">The tap release of $(nrel) regulator(s) differs from the integrated estimate, see run.log.</p>")
  areas = _webui_se_csv_rows(art("se_areas.csv"))
  if !isempty(areas)
    trs = ["<tr><td>$(esc(get(r, "area", "")))</td><td>$(esc(get(r, "name", "")))</td><td>$(esc(get(r, "buses", "")))</td><td>$(esc(get(r, "border_buses", "")))</td><td>$(esc(get(r, "rows", "")))</td><td>$(esc(get(r, "j", "")))</td><td>$(esc(get(r, "iterations", "")))</td><td>$(esc(get(r, "converged", "")))</td></tr>" for r in areas]
    push!(parts, _webui_long_table("<tr><th>area</th><th>name</th><th>buses</th><th>border buses</th><th>rows</th><th>J</th><th>iterations (last pass)</th><th>converged</th></tr>", trs; total = length(areas), csv = link("se_areas.csv")))
  end
  borders = _webui_se_csv_rows(art("se_area_borders.csv"))
  if !isempty(borders)
    trs = ["<tr><td>$(esc(get(r, "name", "")))</td><td>$(esc(get(r, "area", "")))</td><td>$(esc(get(r, "vm_pu", "")))</td><td>$(esc(get(r, "va_deg", "")))</td></tr>" for r in first(borders, _WEBUI_LONG_TABLE_MAX_ROWS)]
    push!(parts, "<h3>Border buses</h3>", _webui_long_table("<tr><th>bus</th><th>area</th><th>Vm (pu)</th><th>Va (deg)</th></tr>", trs; total = length(borders), csv = link("se_area_borders.csv")))
  end
  push!(parts, "</section>")
  return join(parts, "")
end

## The placement page (GET /stateestimation/placement?run_id=...): kind and
## target for the run's case and set, posted through the run route as an
## SE request with a placement kind. `result` is the SE or placement run the
## page was opened from.
function render_se_placement_page(result::AbstractDict; message::AbstractString = "")::String
  esc = _webui_escape
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || (metadata = Dict{String,Any}())
  fields = filter(p -> !(first(p) in ("se_placement_kind", "se_placement_target")), _webui_se_rerun_fields(result))
  kind0 = String(get(metadata, "se_placement_kind", "injection"))
  target0 = String(get(metadata, "se_placement_target", "observable"))
  opt(v, cur, label) = "<option value=\"$(v)\"$(v == cur ? " selected" : "")>$(label)</option>"
  casefile = basename(String(something(get(result, "casefile", nothing), "")))
  mf = basename(String(something(get(metadata, "se_measurement_file", nothing), "")))
  body = string(
    "<section class=\"panel se-placement\"><h2>Measurement placement</h2>",
    isempty(message) ? "" : "<p class=\"alert info\">$(esc(message))</p>",
    "<p>Case <code>$(esc(casefile))</code>, measurement set <code>$(isempty(mf) ? "carried by the case file" : esc(mf))</code>. The places are suggestions, step by step; nothing is estimated and the set is not changed.</p>",
    "<form method=\"post\" action=\"/powerflow/run\" data-busy=\"Searching measurement places…\">",
    _webui_hidden_fields(fields),
    "<label title=\"injection: a P, Q or U meter at a bus. flow: P and Q at one branch end. pmu: a voltage angle (PMU).\">$(_webui_field_label("se_placement_kind", "Kind"))<select name=\"se_placement_kind\">",
    opt("injection", kind0, "injection (P, Q, U at a bus)"), opt("flow", kind0, "flow (P and Q at a branch end)"), opt("pmu", kind0, "PMU (voltage angle)"), "</select></label> ",
    "<label title=\"observable: until the set is observable. no_critical: further until no row is critical.\">$(_webui_field_label("se_placement_target", "Target"))<select name=\"se_placement_target\">",
    opt("observable", target0, "observable"), opt("no_critical", target0, "no critical measurement"), "</select></label> ",
    "<button type=\"submit\">Suggest measurement places</button>",
    "</form>",
    "<p class=\"field-help\">One meter per step, at most state_estimation.observability.placement_max_steps steps. The step list is on the result page of the placement run and in se_placement.csv.</p>",
    "</section>",
  )
  return _webui_layout("Measurement placement", body; show_back = true)
end

## the step list of a placement run on its result page
function _webui_se_placement_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  get(metadata, "run_mode", "") == "se_placement" || return ""
  get(result, "success", false) == true || return ""
  esc = _webui_escape
  run_id = String(get(result, "run_id", ""))
  steps = get(metadata, "se_placement_steps", Any[])
  steps isa AbstractVector || (steps = Any[])
  g(d, k) = (v = get(d, k, nothing); v === nothing ? "" : string(v))
  dsteps = [s for s in steps if s isa AbstractDict]
  trs = [("<tr><td>$(g(s, "step"))</td><td>$(g(s, "network_island"))</td><td>$(esc(g(s, "phase")))</td><td>$(esc(g(s, "quantity") == "PQ" ? "P and Q flow" : g(s, "quantity")))</td><td>$(esc(g(s, "location")))</td><td>$(g(s, "angle_rank_deficit_before")) → $(g(s, "angle_rank_deficit_after"))</td><td>$(g(s, "magnitude_rank_deficit_before")) → $(g(s, "magnitude_rank_deficit_after"))</td><td>$(g(s, "unobservable_branches_before")) → $(g(s, "unobservable_branches_after"))</td><td>$(isempty(g(s, "critical_before")) ? "" : string(g(s, "critical_before"), " → ", g(s, "critical_after")))</td></tr>") for s in first(dsteps, _WEBUI_LONG_TABLE_MAX_ROWS)]
  reached = get(metadata, "se_placement_reached", false) == true
  stop = String(get(metadata, "se_placement_stop_reason", ""))
  status = reached ? "target reached" : stop == "max_steps" ? "stopped at the step limit, target not reached" : stop == "ac_rank_deficit" ? "stopped, the AC Jacobian has a rank deficit the decoupled models do not show" : "stopped, no candidate of this kind lowers the gap"
  csv_link = isempty(run_id) ? "<code>se_placement.csv</code>" : "<a href=\"/powerflow/artifact/$(_webui_urlencode(run_id))/se_placement.csv\">se_placement.csv</a>"
  return string(
    "<section class=\"panel se-placement-steps\"><h2>Measurement places</h2>",
    "<p>Kind <code>$(esc(String(get(metadata, "se_placement_kind", ""))))</code>, target <code>$(esc(String(get(metadata, "se_placement_target", ""))))</code>: $(length(steps)) step(s), $(status).</p>",
    _webui_long_table("<tr><th>step</th><th>network island</th><th>phase</th><th>quantity</th><th>place</th><th>angle deficit</th><th>magnitude deficit</th><th>unobservable branches</th><th>critical rows</th></tr>", trs; total = length(dsteps), csv = csv_link),
    "<p class=\"field-help\">Step times in performance.log. <a href=\"/stateestimation/placement?run_id=$(_webui_urlencode(run_id))\">Another kind or target</a>.</p>",
    "</section>",
  )
end

## chain action on a successful SE run's result page: dispatch a power flow
## that starts from this estimate (mode select, :se_state default). Plain
## POST to /powerflow/run; deliberately NO onsubmit button-disabling (the
## serialization trap documented in the project learnings).
function _webui_se_chain_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  get(metadata, "run_mode", "") == "se" || return ""
  get(result, "success", false) || return ""
  run_id = String(get(result, "run_id", ""))
  casefile = String(get(result, "casefile", ""))
  config_file = String(get(result, "config_file", ""))
  isempty(run_id) && return ""
  esc = _webui_escape
  # an estimate per observable island (relative angles, buses not
  # estimated) is refused by runpf_from_se!; the page says so instead of
  # offering a run that fails
  if get(metadata, "se_observable_islands_estimated", nothing) !== nothing
    return "<section class=\"panel\"><h2>Chain: power flow from this estimate</h2><p>Not available: this estimate was made per observable island (angles relative to each island, $(get(metadata, "se_buses_not_estimated", 0)) bus(es) not estimated), and a power flow cannot start from it.</p></section>"
  end
  return string(
    "<section class=\"panel\"><h2>Chain: power flow from this estimate</h2>",
    "<p>Starts a power flow from the estimated state. <code>se_state</code> keeps the model injections authoritative (differences go into the slack); <code>se_snapshot</code> also takes the nodal balances from the estimation and converges immediately.</p>",
    "<form method=\"post\" action=\"/powerflow/run\">",
    "<input type=\"hidden\" name=\"casefile\" value=\"$(esc(basename(casefile)))\">",
    "<input type=\"hidden\" name=\"config_file\" value=\"$(esc(config_file))\">",
    "<input type=\"hidden\" name=\"se_start_run_id\" value=\"$(esc(run_id))\">",
    "<label>Start mode <select name=\"se_start_mode\"><option value=\"se_state\" selected>se_state (model authoritative)</option><option value=\"se_snapshot\">se_snapshot (balance takeover)</option></select></label> ",
    "<button type=\"submit\">Run power flow from this estimate</button>",
    "</form>",
    "<p class=\"field-help\">The started run is a normal PF run: the N-1 controls (contingency button, weight editor) work on it unchanged and record this SE run's id in their metadata.</p>",
    "</section>",
  )
end

# The delete button of the selected measurement set: an inline form (a
# deletion is a POST, never a link) with a confirmation, next to the
# download link. Sets are files the user can regenerate at any time.
function _webui_measurement_delete_form_html(selected_case::AbstractString, selected_measurement::AbstractString)::String
  esc = _webui_escape
  return string(
    "<form method=\"post\" action=\"/stateestimation/measurements/delete\" class=\"inline-form\" data-confirm=\"Delete ", esc(selected_measurement), "?\">",
    "<input type=\"hidden\" name=\"casefile\" value=\"", esc(selected_case), "\">",
    "<input type=\"hidden\" name=\"measurement_file\" value=\"", esc(selected_measurement), "\">",
    "<button type=\"submit\" class=\"danger-button\">Delete measurement file</button></form>",
  )
end

"""
    render_se_form(; cases, measurements, selected_case, selected_measurement, config_file, message, active_run) -> String

State-estimation page (SE phase 5): case selector (same case sources as the
PowerFlow page), measurement-set selector (content-sniffed CSV v1 files and
measurement tables; only the sets of the selected case, each labeled with its case),
the estimator option subset, a demo action generating synthetic measurements
from a solved PF, and the run action posting to `/powerflow/run` with
`se_mode`. Composed from small string pieces like the contingency-weights
editor; no onsubmit button-disabling.
"""
function render_se_form(; cases::Vector{String} = String[], measurements::Vector{String} = String[], case_measurement_rows::Integer = 0, case_measurement_noise::Union{Nothing,Bool} = nothing, selected_case::AbstractString = "", selected_measurement::AbstractString = "", config_file::AbstractString = "", message::AbstractString = "", set_info::Vector{String} = String[], set_provenance::Vector{String} = String[], set_counts::Vector{Tuple{String,Int}} = Tuple{String,Int}[], set_v1::Bool = false, meas_case::AbstractDict = Dict{String,String}(), meas_name_matched::AbstractSet = Set{String}(), meas_model_matched::AbstractDict = Dict{String,String}(), starred::AbstractSet = Set{String}(), set_case::AbstractString = "", set_model::AbstractString = "", set_text::AbstractString = "", set_rows::Vector{NamedTuple} = NamedTuple[], gen_values::AbstractDict = Dict{String,String}(), truth_runs::Vector{NamedTuple} = NamedTuple[], active_run = nothing, sigma_levels = (rows = NamedTuple[], error = "", editable = true, stored = false), meas_timestamps::AbstractDict = Dict{String,Vector{String}}())
  esc = _webui_escape
  # sticky generator inputs: after a generate the redirect carries the
  # submitted values back; the form re-renders with them, not the defaults
  gv(key, default) = esc(String(get(gen_values, key, default)))
  gchk(key) = get(gen_values, key, "") == "true" ? " checked" : ""
  # default-aware variant for fields whose DEFAULT is checked
  gchk2(key, default) = _webui_parse_bool(get(gen_values, key, default)) ? " checked" : ""
  # `measurements` holds only the sets of the selected case; every entry
  # names its case so the binding is visible: the case from the `# case:`
  # line, or a note for a set without one that matched by its file name
  meas_label = function (name)
    name in meas_name_matched && return string(name, " (no case line, name matches ", selected_case, ")")
    haskey(meas_model_matched, name) && return string(name, " (CGMES model matches)")
    bound = String(get(meas_case, name, ""))
    isempty(bound) && return name
    return string(name, " (case ", bound, ")")
  end
  # a table with several timestamps carries them on its option, so the
  # timestamp select follows a change of the set without a reload
  # a set without a timestamp is posted and shown as MEASUREMENT_SET_NO_TIMESTAMP
  tsval(t) = _measurement_set_label(t)
  meas_ts_attr(name) = haskey(meas_timestamps, name) ? " data-timestamps=\"$(esc(join(tsval.(meas_timestamps[name]), "|")))\"" : ""
  meas_options = join(("<option value=\"$(esc(name))\"$(meas_ts_attr(name))$(name == selected_measurement ? " selected" : "")>$(esc(meas_label(name)))</option>" for name in measurements), "")
  # the timestamp select: shown and posted only for a table with more than
  # one timestamp (hidden and disabled otherwise, so the run takes the first
  # set); the first timestamp is preselected
  sel_ts = String[tsval(t) for t in get(meas_timestamps, selected_measurement, String[])]
  ts_on = length(sel_ts) > 1
  ts_options = join(("<option value=\"$(esc(t))\"$(k == 1 ? " selected" : "")>$(esc(t))</option>" for (k, t) in enumerate(sel_ts)), "")
  ts_html = isempty(meas_timestamps) ? "" : string(
    "<label id=\"se-timestamp-field\" title=\"Timestamp of the table whose set the run estimates; the earlier timestamps are the history for the last valid value\"$(ts_on ? "" : " hidden")>",
    _webui_field_label("se_timestamp", "Timestamp"),
    "<select name=\"se_timestamp\" id=\"se-timestamp\"$(ts_on ? "" : " disabled")>", ts_options, "</select></label>",
    "<script>(function(){var m=document.querySelector('select[name=measurement_file]'),f=document.getElementById('se-timestamp-field'),t=document.getElementById('se-timestamp');if(!m||!f||!t)return;",
    "m.addEventListener('change',function(){var o=m.options[m.selectedIndex],a=o?(o.getAttribute('data-timestamps')||''):'',l=a?a.split('|'):[];t.innerHTML='';",
    "l.forEach(function(v,i){var e=document.createElement('option');e.value=v;e.textContent=v;e.selected=(i===0);t.appendChild(e);});var on=l.length>1;f.hidden=!on;t.disabled=!on;});})();</script>",
  )
  # The case file's own set is the FIRST choice when it has one; an empty
  # value means "take what came with the case", which is what the service
  # does. Without one, an empty first entry makes the user pick: preselecting
  # a foreign set armed a run that could only fail the binding check.
  meas_options = if case_measurement_rows > 0
    string("<option value=\"\"$(isempty(selected_measurement) ? " selected" : "")>(from the case file: $(case_measurement_rows) rows)</option>", meas_options)
  elseif isempty(selected_measurement)
    string("<option value=\"\" selected>- pick the set that belongs to this case -</option>", meas_options)
  else
    meas_options
  end
  banner = _webui_active_run_banner(active_run)
  msg_html = isempty(message) ? "" : "<div class=\"alert info\">$(esc(message))</div>"
  # metadata comments of the selected measurement set: the structured tap
  # table (sparlectra-taps v1) renders as a real table, anything else as a
  # plain list; the per-type row counts say WHAT the set contains
  counts_html = isempty(set_counts) ? "" : string("<p><strong>Measured values in this set:</strong> ", join(("$(esc(replace(t, "Meas" => ""))) × $(n)" for (t, n) in set_counts), ", "), " ($(sum(last.(set_counts))) rows; the tap table below is metadata, the measurement rows follow it in the file)</p>")
  # the removal notice at a measurement CSV v1 (a run on it is refused with
  # the same text)
  v1_html = set_v1 ? "<p class=\"alert warning measurement-v1-notice\">$(esc(MEASUREMENT_CSV_V1_REMOVED))</p>" : ""
  counts_html = v1_html * counts_html
  info_html = ""
  # binding line + inline editor shared by both info-panel variants
  bind_html = isempty(selected_measurement) ? "" : !isempty(set_model) ? "<p><strong>Case binding:</strong> by the CGMES model <code>$(esc(set_model))</code>, which is the EQ model of this case (recorded in the file).</p>" : isempty(set_case) ? "<p><strong>Case binding:</strong> none (older set; the file carries no <code># case:</code> comment). Regenerate or add the line in the editor below.</p>" : "<p><strong>Case binding:</strong> this set belongs to <code>$(esc(set_case))</code> (recorded in the file).</p>"
  # structured value editor: every measurement kind (voltages, flows,
  # balances, currents) editable in place; value/sigma/active only, the
  # identity columns stay read-only. Large sets fall back to text/download.
  table_editor_html = ""
  if !isempty(set_rows)
    trs = String[]
    for r in set_rows
      loc = r.location
      push!(trs, string(
        "<tr><td><code>", esc(r.id), "</code></td><td>", esc(replace(r.typ, "Meas" => "")), "</td><td>", esc(loc), "</td>",
        "<td><input name=\"v_", r.line, "\" value=\"", esc(r.value), "\" size=\"14\"></td>",
        "<td><input name=\"s_", r.line, "\" value=\"", esc(r.sigma), "\" size=\"10\"></td>",
        "<td><select name=\"a_", r.line, "\"><option value=\"true\"", r.active == "true" ? " selected" : "", ">true</option><option value=\"false\"", r.active == "false" ? " selected" : "", ">false</option></select></td></tr>",
      ))
    end
    capnote = length(set_rows) >= 400 ? "<p class=\"field-help\">Only the first 400 rows are editable here; use the text editor or download for the rest.</p>" : ""
    table_editor_html = string(
      "<details class=\"measurement-editor\"><summary>Edit measurement values (table)</summary>",
      "<form method=\"post\" action=\"/stateestimation/measurements/update-values\" data-busy=\"Updating values from the case…\">",
      "<input type=\"hidden\" name=\"file\" value=\"$(esc(selected_measurement))\">",
      "<input type=\"hidden\" name=\"case\" value=\"$(esc(selected_case))\">",
      "<div style=\"overflow-x:auto;max-height:24rem;overflow-y:auto\"><table class=\"details\"><thead><tr><th>id</th><th>type</th><th>location</th><th>value</th><th>sigma</th><th>active</th></tr></thead><tbody>", join(trs, ""), "</tbody></table></div>",
      capnote,
      "<p><button type=\"submit\">Save values</button> <span class=\"field-help\">Rewrites only value/sigma/active of the changed rows, atomically; a single invalid entry rejects the whole save.</span></p>",
      "</form></details>",
    )
  end
  editor_html = ""
  if !isempty(set_text)
    editor_html = string(
      "<details class=\"measurement-editor\"><summary>Edit measurement file (inline)</summary>",
      "<form method=\"post\" action=\"/stateestimation/measurements/save\">",
      "<input type=\"hidden\" name=\"file\" value=\"$(esc(selected_measurement))\">",
      "<input type=\"hidden\" name=\"case\" value=\"$(esc(selected_case))\">",
      "<textarea name=\"content\" rows=\"18\" spellcheck=\"false\" style=\"width:100%;font-family:monospace;white-space:pre\">$(esc(set_text))</textarea>",
      "<p><button type=\"submit\">Save measurement file</button> <span class=\"field-help\">Saved atomically; the file keeps its format (a measurement table must keep its version line and header, a CSV v1 its first line <code># sparlectra-measurements v1</code>). For larger files use download and re-upload.</span></p>",
      "</form></details>",
    )
  end
  if !isempty(set_info)
    dl = isempty(selected_measurement) ? "" : string("<p><a class=\"button\" href=\"/stateestimation/measurements/download?file=$(_webui_urlencode(selected_measurement))\">Download measurement file</a> ", _webui_measurement_delete_form_html(selected_case, selected_measurement), "</p>")
    # generator v2 provenance summary (truth source, flow ends, passive
    # handling), rendered compactly above the taps table
    prov_html = isempty(set_provenance) ? "" : string("<ul class=\"set-provenance\">", join(("<li><code>$(esc(l))</code></li>" for l in set_provenance), ""), "</ul>")
    bind_html = string(bind_html, prov_html)
    if !isempty(set_info) && set_info[1] == "sparlectra-taps v1" && length(set_info) >= 2
      cols = split(set_info[2], ",")
      head = join(("<th>$(esc(String(c)))</th>" for c in cols), "")
      rows = String[]
      for l in set_info[3:end]
        cells = split(l, ","; limit = length(cols))
        push!(rows, string("<tr>", join(("<td>$(esc(String(c)))</td>" for c in cells), ""), "</tr>"))
      end
      info_html = "<section class=\"panel measurement-set-info\"><h2>Measurement set info</h2>$(bind_html)$(counts_html)<h3>Transformer taps at generation</h3><div style=\"overflow-x:auto\"><table class=\"details\"><thead><tr>$(head)</tr></thead><tbody>$(join(rows, ""))</tbody></table></div>$(dl)$(table_editor_html)$(editor_html)</section>"
    else
      info_html = string("<section class=\"panel measurement-set-info\"><h2>Measurement set info</h2>", bind_html, counts_html, "<ul>", join(("<li><code>$(esc(l))</code></li>" for l in set_info), ""), "</ul>$(dl)$(table_editor_html)$(editor_html)</section>")
    end
  elseif !isempty(selected_measurement)
    info_html = "<section class=\"panel measurement-set-info\">$(bind_html)$(counts_html)<p><a class=\"button\" href=\"/stateestimation/measurements/download?file=$(_webui_urlencode(selected_measurement))\">Download measurement file</a> $(_webui_measurement_delete_form_html(selected_case, selected_measurement))</p>$(table_editor_html)$(editor_html)</section>"
  end
  # the SE section shares the page's case selection, so
  # the old per-page case selector is gone; what remains of it is the
  # measurement-set re-upload (same import path as the Case page, returning
  # to this section afterwards)
  upload_form = string(
    "<form method=\"post\" action=\"/powerflow/import-cases\" enctype=\"multipart/form-data\">",
    "<input type=\"hidden\" name=\"return_to\" value=\"stateestimation\">",
    "<input type=\"hidden\" name=\"return_case\" value=\"$(esc(selected_case))\">",
    "<label title=\"Measurement table or CSV v1. Offered for a case when its # case: line names it, when its # cgmes_model: line names the EQ model of a CGMES case, or when its file name starts with the case name and a dot; otherwise for no case.\">Upload measurement file $(_webui_file_input("casefiles"; accept = ".csv", id = "measurements"))</label> ",
    isempty(selected_case) ? "" : "<label class=\"check\" title=\"Binds the uploaded file to the selected case: its # case: line is set to this case, whatever the file says. A measurement file of the same name is replaced. Rows the case cannot resolve are counted in the import report of the run.\"><input type=\"checkbox\" name=\"assign_to_case\" value=\"true\">assign to $(esc(selected_case))</label> ",
    "<button type=\"submit\">Upload</button>",
    "</form>",
  )
  demo_form = isempty(selected_case) ? "" : string(
    "<form method=\"post\" action=\"/stateestimation/generate-measurements\" data-busy=\"Generating, the case is being solved…\">",
    "<input type=\"hidden\" name=\"casefile\" value=\"$(esc(selected_case))\">",
    "<label class=\"check\" title=\"Add seeded Gaussian noise at the sigmas below. Default on: without noise the measurements match the model exactly and J lands near 0 instead of near dof.\"><input type=\"checkbox\" name=\"noise\" value=\"true\"$(gchk2("noise", "true"))>$(_webui_field_label("se_generator_noise", "noise"))</label> ",
    "<label title=\"Corrupt seed-randomly drawn measurements by k times their sigma. 0 is off; 10 gives clearly detectable bad data. The count field says how many rows.\">$(_webui_field_label("se_generator_gross_error", "bad data (k·σ)"))<input type=\"number\" name=\"gross_error_k\" value=\"$(gv("gross_error_k", "0"))\" min=\"0\" max=\"100\" step=\"1\"></label> ",
    "<label title=\"How many measurement rows get the gross error (the seed decides which rows). Only used when bad data k is above 0.\">$(_webui_field_label("se_generator_gross_count", "bad data rows"))<input type=\"number\" name=\"gross_error_count\" value=\"$(gv("gross_error_count", "1"))\" min=\"1\" max=\"1000\" step=\"1\"></label> ",
    "<label title=\"Generate from a state whose seed-selected transformers run this many mechanical tap steps off the model position (0 is off). Needs truth state fresh solve.\">$(_webui_field_label("se_generator_tap_error", "tap deviation (steps)"))<input type=\"number\" name=\"tap_error_steps\" id=\"gen-tap-steps\" value=\"$(gv("tap_error_steps", "0"))\" min=\"-16\" max=\"16\" step=\"1\"></label> ",
    "<label title=\"At most this many transformers get the tap deviation; the seed picks them among transformers the tap estimation can absorb. Unused when the deviation is 0.\">$(_webui_field_label("se_generator_tap_count", "tap deviation transformers (max)"))<input type=\"number\" name=\"tap_error_count\" id=\"gen-tap-count\" value=\"$(gv("tap_error_count", "1"))\" min=\"1\" max=\"100\" step=\"1\"></label> ",
    "<label title=\"Where the truth state comes from: fresh solve solves the case now; from run adopts the solved voltages of a successful run of this case, nothing is re-solved.\">$(_webui_field_label("se_generator_truth", "truth state"))<select name=\"gen_truth_source\" id=\"gen-truth-source\"><option value=\"fresh_solve\"$(gv("gen_truth_source", "fresh_solve") == "from_run" ? "" : " selected")>fresh solve</option><option value=\"from_run\"$(gv("gen_truth_source", "fresh_solve") == "from_run" ? " selected" : "")>from run</option></select></label> ",
    "<label title=\"Source run for truth state 'from run': successful power-flow and state-estimation runs of the selected case, newest first\">$(_webui_field_label("se_generator_truth_run", "run"))<select name=\"gen_truth_run_id\" id=\"gen-truth-run\">$(isempty(truth_runs) ? "<option value=\"\">(no successful run of this case)</option>" : join(["<option value=\"$(esc(r.run_id))\"$(r.run_id == String(get(gen_values, "gen_truth_run_id", "")) ? " selected" : "")>$(esc(string(first(r.run_id, 8), "… (", r.kind, ", ", r.timestamp, ")")))</option>" for r in truth_runs], ""))</select></label> ",
    "<label title=\"Flows per branch. both ends: P/Q (and I) at from and to. one end: one flow group per branch, preferring the end at a bus with injection telemetry.\">$(_webui_field_label("se_generator_flow_ends", "flows per branch"))<select name=\"gen_flow_ends\"><option value=\"both\"$(gv("gen_flow_ends", "both") == "one_balance_aware" ? "" : " selected")>both ends</option><option value=\"one_balance_aware\"$(gv("gen_flow_ends", "both") == "one_balance_aware" ? " selected" : "")>one end (balance-aware)</option></select></label> ",
    "<label title=\"Sigma (MW/MVar) of passive nodes in the generated set: balance rows Pinj = Qinj = 0 at this sigma, or zero-injection rows at this sigma, at least zero_injection_sigma_mva.\">$(_webui_field_label("se_generator_passive_sigma", "passive σ (MW/MVar)"))<input type=\"number\" name=\"gen_passive_sigma\" value=\"$(gv("gen_passive_sigma", "0.05"))\" min=\"0.000001\" step=\"any\"></label> ",
    "<label class=\"check\" title=\"How a passive node enters the generated set. Off: an ordinary balance row Pinj = Qinj = 0 at the sigma. On: a protected zero-injection row. Also sets state_estimation.zero_injection of the case.\"><input type=\"hidden\" name=\"gen_passive_as_zi\" value=\"false\"><input type=\"checkbox\" name=\"gen_passive_as_zi\" value=\"true\"$(gchk2("gen_passive_as_zi", "true"))>$(_webui_field_label("se_generator_passive_zi", "passive as zero-injection constraint"))</label> ",
    "<label title=\"Noise seed: the same seed regenerates the identical set (documented in the set comments), a different seed draws a fresh noise realization\">seed <input type=\"number\" name=\"gen_seed\" value=\"$(gv("gen_seed", "42"))\" min=\"0\" step=\"1\"></label> ",
    "<label title=\"Critical measurements (0 is off): the generator removes redundant rows until this many are critical, never past observability; named in the set comments.\">critical measurements <input type=\"number\" name=\"gen_critical_count\" value=\"$(gv("gen_critical_count", "0"))\" min=\"0\" step=\"1\"></label> ",
    "<fieldset class=\"se-options\"><legend>Measurement sigmas $(_webui_help_link("webui.se_generator_sigmas", "Measurement sigmas"))</legend>",
    "<label title=\"Voltage-magnitude accuracy in percent of the measured value (all Vm rows). 0.5 corresponds to a class 0.5 transducer.\">&sigma; U (%) <input type=\"text\" name=\"sigma_u_pct\" value=\"$(gv("sigma_u_pct", "0.5"))\" size=\"6\"></label> ",
    "<label title=\"Also generate branch current-magnitude rows at both ends (currents are auxiliary: gated in the estimator, excluded from observability)\">currents (I) <input type=\"checkbox\" name=\"include_currents\" value=\"true\"$(gchk("include_currents"))></label> ",
    "<label title=\"Current-magnitude accuracy in percent of the measured value (used when currents are enabled)\">&sigma; I (%) <input type=\"text\" name=\"sigma_i_pct\" value=\"$(gv("sigma_i_pct", "1.0"))\" size=\"6\"></label> ",
    "<label title=\"Current-phasor angle accuracy in degrees; 0 writes no current-angle rows. They share the PMU reference offset with voltage angles, gated near zero current.\">&sigma; Ia (°) <input type=\"text\" name=\"sigma_ia_deg\" value=\"$(gv("sigma_ia_deg", "0"))\" size=\"6\"></label> ",
    "<label title=\"Active-power accuracy in percent of the measured value (injections and branch flows). Percent of reading stays meaningful across voltage levels.\">&sigma; P (%) <input type=\"text\" name=\"sigma_p_pct\" value=\"$(gv("sigma_p_pct", "1.0"))\" size=\"6\"></label> ",
    "<label title=\"Reactive-power accuracy in percent of the measured value (injections and branch flows)\">&sigma; Q (%) <input type=\"text\" name=\"sigma_q_pct\" value=\"$(gv("sigma_q_pct", "1.0"))\" size=\"6\"></label>",
    # which sigma a generated row gets: the percent fields, unless the
    # sigma table has a row for the level of the measuring bus and the type
    "<p class=\"field-help\">These percent sigmas apply to every generated row, except where the measurement sigma by voltage level table has a value for the voltage level of the measuring bus and the quantity: there the table sigma is written and the noise is drawn with it.</p>",
    "</fieldset>",
    # display resolution of an online system; 0 keeps the generated value
    "<fieldset class=\"se-options\"><legend>Measurement resolution $(_webui_help_link("webui.se_generator_resolution", "Measurement resolution"))</legend>",
    "<label title=\"Round every voltage-magnitude value to this step in kV after noise, as an online system delivers it (for example 0.1). 0 is no rounding.\">U (kV) <input type=\"text\" name=\"gen_resolution_u_kv\" value=\"$(gv("gen_resolution_u_kv", "0"))\" size=\"6\"></label> ",
    "<label title=\"Round every active-power value (injections and flows) to this step in MW. 0 is no rounding.\">P (MW) <input type=\"text\" name=\"gen_resolution_p_mw\" value=\"$(gv("gen_resolution_p_mw", "0"))\" size=\"6\"></label> ",
    "<label title=\"Round every reactive-power value (injections and flows) to this step in Mvar. 0 is no rounding.\">Q (Mvar) <input type=\"text\" name=\"gen_resolution_q_mvar\" value=\"$(gv("gen_resolution_q_mvar", "0"))\" size=\"6\"></label> ",
    "<label title=\"Round every current-magnitude value to this step in A. 0 is no rounding.\">I (A) <input type=\"text\" name=\"gen_resolution_i_a\" value=\"$(gv("gen_resolution_i_a", "0"))\" size=\"6\"></label> ",
    "<label title=\"Round every voltage and current angle to this step in degrees. 0 is no rounding.\">angle (°) <input type=\"text\" name=\"gen_resolution_angle_deg\" value=\"$(gv("gen_resolution_angle_deg", "0"))\" size=\"6\"></label>",
    "<p class=\"field-help\">The written sigma stays the configured one; the rounding is part of the measurement error. A step coarser than about sigma &times; &radic;12 adds visible error.</p>",
    "</fieldset>",
    "<button type=\"submit\">Generate synthetic measurements from a solved PF</button>",
    "<p class=\"field-help\">Truth state 'fresh solve' solves the case once (MATPOWER or CGMES); 'from run' adopts a run state unchanged. The measurement table lands next to the case and documents truth source, flow-end choices and passive handling in its comments.</p><p class=\"se-recommend\">Recommended: noise on, sigma U 0.5%, P/Q 1%, currents on with sigma I 1%; bad data 10 to exercise the elimination; tap deviation 1 to 2 steps to create a model discrepancy.</p>",
    "<script>(function(){var ts=document.getElementById('gen-truth-source'),tap=document.getElementById('gen-tap-steps'),tapc=document.getElementById('gen-tap-count'),run=document.getElementById('gen-truth-run');function upd(){var fr=ts&&ts.value==='from_run';if(tap){tap.disabled=fr;if(fr){tap.value='0';}}if(tapc){tapc.disabled=fr;}if(run){run.disabled=!fr;}}ts&&ts.addEventListener('change',upd);upd();})();</script>",
    "</form>",
    # per-case settings reset: deletes the saved sidecar profile so both
    # the generator and run forms snap back to the defaults on reload
    "<form method=\"post\" action=\"/stateestimation/reset-settings\">",
    "<input type=\"hidden\" name=\"casefile\" value=\"$(esc(selected_case))\">",
    "<button type=\"submit\" title=\"Delete the saved settings of this case, generator and run options alike (the PowerFlow page shares them). All forms fall back to defaults on the next load.\">Reset saved settings for this case</button>",
    "</form>",
  )
  # a Sparlectra Case Format case carries its measurements with the model, so
  # the run is offered even when the case cache holds no CSV at all
  # a case file that carries its measurements says so where it matters: right
  # above the run action, so nobody generates a set they already have
  # the noise state decides how the resulting J may be read at all, so it is
  # stated here and not left to be inferred from a suspiciously small J
  noise_note = case_measurement_noise === nothing ? " The file does not record whether they carry noise." :
               case_measurement_noise === false ? " They are <strong>ideal (noise-free)</strong> values: an estimation on them returns J = 0 by construction, which is not a quality statement. Use <em>Add noise to this set</em> below to get a realistic run without recomputing a power flow." :
               " They carry measurement noise."
  carries_note = case_measurement_rows > 0 ? "<p class=\"alert info\">This case file carries <strong>$(case_measurement_rows) measurements</strong> with the model. The run uses them as they are; you do not have to generate a set.$(noise_note)</p>" : ""
  # perturbing an existing set needs no power flow, so the action sits with
  # the set it works on and not in the generator fieldset
  noise_form = (case_measurement_rows > 0 || !isempty(measurements)) && !isempty(selected_case) ? string(
    "<form method=\"post\" action=\"/stateestimation/add-noise\" class=\"se-noise-form\" data-busy=\"Adding noise, the case is being read…\">",
    "<input type=\"hidden\" name=\"casefile\" value=\"$(esc(selected_case))\">",
    "<input type=\"hidden\" name=\"measurement_file\" value=\"$(esc(selected_measurement))\">",
    "<label title=\"Seed of the noise draw; the same seed reproduces the same set\">$(_webui_field_label("noise_seed", "noise seed"))<input type=\"number\" name=\"noise_seed\" value=\"42\" min=\"0\"></label> ",
    "<button type=\"submit\" class=\"secondary-button\" title=\"Perturb the values of the set above with each row's own sigma and store the result as a set bound to this case. No power flow is computed.\">Add noise to this set</button>",
    "</form>",
    "<p class=\"field-help\">Turns an ideal set into a realistic one without recomputing anything: the values are perturbed, the sigmas stay. The result lands next to the case as <code>&lt;case&gt;.noisy.measurements.csv</code> and is preselected afterwards.</p>",
  ) : ""
  run_form = isempty(selected_case) ? "<p>Select a case to run a state estimation.</p>" : (isempty(measurements) && case_measurement_rows == 0) ? string(
    "<p>No measurement set in the case directory belongs to $(esc(selected_case)). Generate one with the measurement generator above, or upload a set whose <code># case:</code> line names this case (Import on the PowerFlow page).</p>",
    # the sigma table already matters before the first set: the generator
    # writes its sigmas, so it can be set and saved here on its own; the
    # save posts only the table (and the case), no estimator option
    "<form method=\"post\" action=\"/powerflow/settings/save\">",
    "<input type=\"hidden\" name=\"casefile\" value=\"$(esc(selected_case))\">",
    "<input type=\"hidden\" name=\"config_file\" value=\"$(esc(config_file))\">",
    "<input type=\"hidden\" name=\"settings_target\" value=\"this_case\">",
    "<input type=\"hidden\" name=\"return_to\" value=\"runs\">",
    _webui_sigma_level_fieldset(sigma_levels),
    "<button type=\"submit\" class=\"secondary-button\" title=\"Save the sigma table into this case's configuration file; the generator and the next run use it.\">Save settings for this case</button>",
    "</form>",
  ) : string(
    carries_note,
    noise_form,
    "<form method=\"post\" action=\"/powerflow/run\" data-busy=\"Starting the state estimation…\">",
    "<input type=\"hidden\" name=\"se_mode\" value=\"true\">",
    "<input type=\"hidden\" name=\"casefile\" value=\"$(esc(selected_case))\">",
    "<input type=\"hidden\" name=\"config_file\" value=\"$(esc(config_file))\">",
    "<p class=\"se-recommend\">The list shows only the measurement sets of the selected case (their <code># case:</code> line names it, or their <code># cgmes_model:</code> line the EQ model of a CGMES case); the matching set (&lt;case&gt;.measurements.csv) is preselected.$(isempty(measurements) ? " No set in the case directory belongs to this case; generate one with the measurement generator above." : "")</p><label title=\"Measurement CSV v1 or measurement table (content-sniffed)\">$(_webui_field_label("measurement_file", "Measurement set"))<select name=\"measurement_file\">$(meas_options)</select></label>",
    ts_html,
    "<fieldset class=\"se-options\"><legend>Estimator options</legend>",
    "<label title=\"Start from a flat voltage profile\">$(_webui_field_label("se_flatstart", "flatstart"))<input type=\"checkbox\" name=\"se_flatstart\" value=\"true\"$(gchk2("se_flatstart", true))></label> ",
    # a config key (state_estimation.start_mode.rotate_behind_pst): the hidden
    # false makes an unchecked box post false over a configured true
    "<label title=\"Flat start only: a bus the slack reaches only across phase-shifting transformers starts at their shift sum, as in the power flow flat start; a bus a path without shifter reaches keeps 0. Off (default): every angle starts at 0.\">$(_webui_field_label("se_rotate_behind_pst", "flat start behind phase shifters"))<input type=\"hidden\" name=\"se_rotate_behind_pst\" value=\"false\"><input type=\"checkbox\" name=\"se_rotate_behind_pst\" value=\"true\"$(gchk2("se_rotate_behind_pst", "false"))></label> ",
    "<label title=\"WLS convergence tolerance on the state step. The default 1e-6 is the noise floor of the finite-difference Jacobian; a tighter value is raised with a log line.\">$(_webui_field_label("se_tol", "tol"))<input type=\"text\" name=\"se_tol\" value=\"$(gv("se_tol", "1e-6"))\" size=\"8\"></label> ",
    "<label title=\"Step of the finite-difference Jacobian (state_estimation.jac_eps). It is also the floor of tol: for a tighter tol set a smaller step, for example 1e-8 for tol 1e-8.\">$(_webui_field_label("se_jac_eps", "jac_eps"))<input type=\"text\" name=\"se_jac_eps\" value=\"$(gv("se_jac_eps", "1e-6"))\" size=\"8\"></label> ",
    "<label title=\"Iteration cap, the same limit the service and the configuration use. A solve with released transformer taps can need close to 40 iterations before it settles.\">$(_webui_field_label("se_max_iter", "max_iter"))<input type=\"number\" name=\"se_max_iter\" value=\"$(gv("se_max_iter", "50"))\" min=\"1\" max=\"200\"></label> ",
    "<label title=\"Treatment of a large residual. off: plain WLS. staged: down-weighted between the knees k1 and k2. replacement: rows past the limit get a fixed large sigma.\">$(_webui_field_label("se_robust_mode", "down-weighting"))<select name=\"se_robust_mode\" id=\"se-robust-mode\"><option value=\"off\"$(gv("se_robust_mode", "off") == "off" ? " selected" : "")>off</option><option value=\"staged\"$(gv("se_robust_mode", "off") == "staged" ? " selected" : "")>staged</option><option value=\"replacement\"$(gv("se_robust_mode", "off") == "replacement" ? " selected" : "")>replacement</option></select></label> ",
    "<label title=\"From this normalized residual rn a measurement is removed from the estimate, not just down-weighted. Works with the budget, only while the band test is high.\">$(_webui_field_label("se_k_eliminate", "eliminate from rn"))<input type=\"number\" name=\"se_k_eliminate\" id=\"se-k-eliminate\" value=\"$(gv("se_k_eliminate", "3.0"))\" min=\"0.000001\" step=\"any\"></label> ",
    "<span class=\"se-limit-group\" data-se-limit-group=\"staged\">",
    "<label title=\"Staged mode: below it the weight stays untouched, above it the down-weighting starts and grows. Measured as |r|/sigma, not as the normalized residual.\">$(_webui_field_label("se_robust_k1", "down-weight from |r|/sigma"))<input type=\"number\" name=\"se_robust_k1\" value=\"$(gv("se_robust_k1", "3.0"))\" min=\"0.000001\" step=\"any\"></label> ",
    "<label title=\"Staged mode: above this knee the row contributes almost nothing to the gradient any more. Same scale as k1 (|r|/sigma).\">$(_webui_field_label("se_robust_k2", "full down-weight at |r|/sigma"))<input type=\"number\" name=\"se_robust_k2\" value=\"$(gv("se_robust_k2", "6.0"))\" min=\"0.000001\" step=\"any\"></label> ",
    "</span>",
    "<span class=\"se-limit-group\" data-se-limit-group=\"replacement\">",
    "<label title=\"Replacement mode: from this normalized residual a measurement gets the replacement sigma and loses its influence; removal is the elimination limit's job.\">$(_webui_field_label("se_k_suppress", "down-weight from rn"))<input type=\"number\" name=\"se_k_suppress\" id=\"se-k-suppress\" value=\"$(gv("se_k_suppress", "4.0"))\" min=\"0.000001\" step=\"any\"></label> ",
    "<label title=\"Not a limit: the replacement sigma, in the measurement's unit. A down-weighted row is solved with this sigma instead of its own; statistics keep the original.\">$(_webui_field_label("se_suppression_sigma", "replacement sigma (MW/Mvar)"))<input type=\"number\" name=\"se_suppression_sigma\" value=\"$(gv("se_suppression_sigma", "2000"))\" min=\"0.000001\" step=\"any\"></label> ",
    "</span>",
    "<label title=\"Sequential bad-data elimination budget\">$(_webui_field_label("se_max_eliminations", "max_eliminations"))<input type=\"number\" name=\"se_max_eliminations\" value=\"$(gv("se_max_eliminations", "5"))\" min=\"0\" max=\"20\"></label> ",
    "<span id=\"se-threshold-warning\" class=\"field-help\" style=\"display:none\">Warning: k_suppress is below k_eliminate, so suppressed rows rarely reach the elimination. The run is allowed, but this is usually unintended.</span>",
    # Which limit the selected mode actually uses. Grayed out and disabled,
    # never hidden: hiding makes the form jump and conceals that the setting
    # exists. Same machinery as the solver groups above (classList.toggle
    # plus control.disabled). Two details that would silently lose settings:
    # a disabled control is dropped from the form data per the HTML spec, so
    # the submit handler re-enables everything first (the value has to
    # survive save and reload even while its mode is off), and without
    # JavaScript every field stays usable, as everywhere else in this UI.
    "<script>(function(){var ks=document.getElementById('se-k-suppress'),ke=document.getElementById('se-k-eliminate'),w=document.getElementById('se-threshold-warning');function chk(){if(!ks||!ke||!w)return;var a=parseFloat(ks.value),b=parseFloat(ke.value);w.style.display=(isFinite(a)&&isFinite(b)&&a<b)?'':'none';}ks&&ks.addEventListener('input',chk);ke&&ke.addEventListener('input',chk);chk();" *
    "var mode=document.getElementById('se-robust-mode');var groups=document.querySelectorAll('[data-se-limit-group]');function setInactive(g,inactive){g.classList.toggle('disabled',inactive);g.querySelectorAll('input, select').forEach(function(c){c.disabled=inactive;});}" *
    "function upd(){if(!mode)return;var v=mode.value;groups.forEach(function(g){setInactive(g,g.getAttribute('data-se-limit-group')!==v);});}" *
    "mode&&mode.addEventListener('change',upd);upd();" *
    "var f=mode&&mode.closest('form');f&&f.addEventListener('submit',function(){groups.forEach(function(g){g.querySelectorAll('input, select').forEach(function(c){c.disabled=false;});});});" *
    "})();</script>",
    "<label title=\"Write estimated shunt susceptances back into the model\">$(_webui_field_label("se_update_shunts", "update_shunts"))<input type=\"checkbox\" name=\"se_update_shunts\" value=\"true\"$(gchk("se_update_shunts"))></label> ",
    # both tap switches are config keys (state_estimation.tap_estimation):
    # the hidden false makes an unchecked box post false, so it overrides
    # the configured true instead of being left out of the form
    "<label title=\"Release every in-service tap changer (ratio and phase) as an extra state, fix it to the nearest mechanical step and rerun. Off: every changer keeps its transferred step. Machine and unobservable taps are skipped.\">$(_webui_field_label("se_tap_estimation", "estimate taps"))<input type=\"hidden\" name=\"se_tap_estimation\" value=\"false\"><input type=\"checkbox\" name=\"se_tap_estimation\" value=\"true\"$(gchk2("se_tap_estimation", "true"))></label> ",
    "<label title=\"When the run with tap estimation does not converge, or its fixed steps fit worse than the transferred steps (worse_fit), run once more without it on the same measurements; that run is the result. Off: the first run is shown as it is.\">$(_webui_field_label("se_tap_fallback", "tap fallback"))<input type=\"hidden\" name=\"se_tap_fallback\" value=\"false\"><input type=\"checkbox\" name=\"se_tap_fallback\" value=\"true\"$(gchk2("se_tap_fallback", "true"))></label> ",
    "<label title=\"Impedance of a released regulator. Per-step data always follow the step. auto adds the analytic correction of typed models, off does not; an imported table takes the impedance alone.\">$(_webui_field_label("se_tap_impedance_correction", "tap impedance per step"))<select name=\"se_tap_impedance_correction\">$(join(("<option value=\"$(v)\"$(gv("se_tap_impedance_correction", "auto") == v ? " selected" : "")>$(v)</option>" for v in ("auto", "off")), ""))</select></label> ",
    "<label title=\"Residual-correlation (K matrix) report columns\">$(_webui_field_label("se_report_correlation", "report_correlation"))<input type=\"checkbox\" name=\"se_report_correlation\" value=\"true\"$(gchk("se_report_correlation"))></label> ",
    "<label title=\"Sigma of one zero-injection row in MVA (MW for P, Mvar for Q) while the rows are weighted (zero_injection on); 0.001 MVA is 1 kW. Smaller binds harder and worsens the conditioning.\">$(_webui_field_label("se_zero_injection_sigma_mva", "zero-injection sigma (MVA)"))<input type=\"number\" name=\"se_zero_injection_sigma_mva\" value=\"$(gv("se_zero_injection_sigma_mva", string(ZERO_INJECTION_SIGMA)))\" min=\"0.000000000001\" step=\"any\"></label> ",
    # a config key (state_estimation.observability.on_unobservable), offered
    # since the service implements all three values (concept M3)
    "<label title=\"What the run does with a set that is not observable. abort: stop and name the observable islands. observable_islands: estimate each one on its own. scheduled: close the gaps with scheduled values first.\">$(_webui_field_label("se_on_unobservable", "On gaps"))<select name=\"se_on_unobservable\">$(join(("<option value=\"$(v)\"$(gv("se_on_unobservable", "abort") == v ? " selected" : "")>$(v)</option>" for v in ("abort", "observable_islands", "scheduled")), ""))</select></label>",
    "</fieldset>",
    _webui_sigma_level_fieldset(sigma_levels),
    "<button type=\"submit\">Run state estimation</button> ",
    # issue #377: flatstart/robust_mode/k_eliminate/k_suppress/max_eliminations/
    # report_correlation carry a real config_key (options.jl), so submitting
    # THIS SAME form to /powerflow/settings/save writes them into the case
    # sidecar exactly like handle_settings_save already does for the
    # power-flow keys - no separate save form, no state duplicated.
    "<input type=\"hidden\" name=\"settings_target\" value=\"this_case\">",
    "<input type=\"hidden\" name=\"return_to\" value=\"runs\">",
    "<button type=\"submit\" class=\"secondary-button\" formaction=\"/powerflow/settings/save\" formmethod=\"post\" formnovalidate title=\"Save the estimator options above and the measurement-set choice into this case's configuration file; the next run uses them without touching the form.\">Save settings for this case</button>",
    "<p class=\"field-help\">Flow: observability first (traffic light), then the WLS solve, then the bad-data diagnostics and the se_view summary; artifacts land in the run history (kind se).</p>",
    "</form>",
  )
  # this renders the SE SECTION of the Runs page, not a
  # page of its own anymore (GET /stateestimation is a real redirect). The
  # run form stays visible; generator, set info and upload fold into tabs.
  generator_tab = isempty(demo_form) ? "" : "<details class=\"se-tab se-generator\"><summary>Measurement generator</summary>$(demo_form)</details>"
  info_tab = isempty(info_html) ? "" : "<details class=\"se-tab se-set-info\" open><summary>Measurement set details</summary>$(info_html)</details>"
  upload_tab = "<details class=\"se-tab se-upload\"><summary>Upload measurement file</summary>$(upload_form)</details>"
  # issue #378: "Save case as" is one form on the Case page (name, overwrite,
  # start-from-solved-state, plus the case's export path); duplicating that
  # form here would fork two copies of the same logic. This page links to
  # it instead, preselecting the case this SE section is already showing.
  return "<section class=\"panel se-section\" id=\"state-estimation\"><h2>State estimation</h2>$(banner)$(msg_html)$(run_form)$(generator_tab)$(info_tab)$(upload_tab)</section>"
end

# The sigma table of the SE run form (state_estimation.sigma_by_voltage_level):
# one row per nominal voltage of the case, plus configured levels the case
# does not have (kept, so a save does not drop them). Inside the run form,
# so a run and "Save settings for this case" post it alike; an empty cell
# means the default.
function _webui_sigma_level_fieldset(sigma_levels)::String
  esc = _webui_escape
  rows = sigma_levels.rows
  err = String(sigma_levels.error)
  # an unreadable configured table: the cells are shown disabled and the
  # form posts no table (no se_sigma_lvl_n), so a run stops with the named
  # error and a save keeps the stored value
  editable = sigma_levels.editable
  dis = editable ? "" : " disabled"
  cols = [("p_mw", "σ P (MW)"), ("q_mvar", "σ Q (MVAr)"), ("i_a", "σ I (A)"), ("u_kv", "σ U (kV)"), ("rel_pct", "rel. (%)")]
  trs = String[]
  for (i, r) in enumerate(rows)
    cells = join((string("<td><input type=\"text\" name=\"se_sigma_lvl_", i, "_", c, "\" value=\"", esc(get(r.values, c, "")), "\" size=\"7\" placeholder=\"default\"", dis, "></td>") for (c, _) in cols), "")
    # the level as the row key of the table ("380", "10.5"), the form
    # that _webui_sigma_levels_from_form reads back to the same kV
    key = _sigma_level_key(r.vn_kv)
    push!(trs, string("<tr><td>", esc(key), "<input type=\"hidden\" name=\"se_sigma_lvl_", i, "_vn_kv\" value=\"", esc(key), "\"></td>", cells, "<td>", r.in_case ? "" : "not in this case", "</td></tr>"))
  end
  head = string("<tr><th>Vn (kV)</th>", join(("<th>$(esc(l))</th>" for (_, l) in cols), ""), "<th></th></tr>")
  table = isempty(rows) ? "<p class=\"field-help\">No voltage levels: the case could not be read.</p>" : string("<div style=\"overflow-x:auto\"><table class=\"details\"><thead>", head, "</thead><tbody>", join(trs, ""), "</tbody></table></div>")
  return string(
    "<fieldset class=\"se-options se-sigma-levels\"><legend>Measurement sigma by voltage level $(_webui_help_link("state_estimation.sigma_by_voltage_level", "Measurement sigma by voltage level"))</legend>",
    editable ? string("<input type=\"hidden\" name=\"se_sigma_lvl_n\" value=\"", length(rows), "\">") : "",
    # the page showed stored rows: clearing every cell then clears them
    (editable && sigma_levels.stored) ? "<input type=\"hidden\" name=\"se_sigma_lvl_stored\" value=\"1\">" : "",
    # pre-line keeps the line breaks of the block-form example in the error
    isempty(err) ? "" : string("<p class=\"alert warning\" style=\"white-space:pre-line\">", esc(err), "</p>"),
    table,
    "<p class=\"field-help\">For measurements without their own sigma (an empty sigma cell of a measurement table), for the table generators and for the measurement generator of this section. An empty cell keeps the default; the cells show the case configuration only. The sigma is max(absolute, rel. % of the value). <em>Save settings for this case</em> writes the table into the case configuration.</p>",
    "</fieldset>",
  )
end

# The tap estimation table of the Case page (state_estimation.tap_estimation
# exclude and include_machine_transformers): one row per transformer the SE
# service releases, an "estimate" checkbox each, machine transformers
# unchecked by default. Inside the case options form, so "Save case
# options" writes it into the case configuration
# (_webui_tap_exclusions_from_form) and every SE run of the case reads it.
function _webui_tap_exclusion_fieldset(table)::String
  esc = _webui_escape
  rows = table.rows
  editable = table.editable
  dis = editable ? "" : " disabled"
  anymrid = any(r -> !isempty(r.mrid), rows)
  trs = String[]
  for (i, r) in enumerate(rows)
    # the hidden false before the checkbox: an unchecked box posts nothing,
    # the last value of a name wins
    box = string("<input type=\"hidden\" name=\"se_tap_trafo_", i, "_estimate\" value=\"false\"", dis, "><input type=\"checkbox\" name=\"se_tap_trafo_", i, "_estimate\" value=\"true\"", r.estimate ? " checked" : "", dis, ">")
    hidden = string("<input type=\"hidden\" name=\"se_tap_trafo_", i, "_key\" value=\"", esc(r.key), "\"", dis, "><input type=\"hidden\" name=\"se_tap_trafo_", i, "_machine\" value=\"", r.machine ? "true" : "false", "\"", dis, "><input type=\"hidden\" name=\"se_tap_trafo_", i, "_excluded\" value=\"", r.excluded ? "true" : "false", "\"", dis, ">")
    push!(trs, string("<tr><td>", box, hidden, "</td><td>", esc(r.name), "</td>", anymrid ? string("<td>", esc(r.mrid), "</td>") : "", "<td>", esc(r.kinds), "</td><td>", r.machine ? (r.excluded ? "machine transformer, excluded (not calculated)" : "machine transformer") : "", "</td></tr>"))
  end
  head = string("<tr><th>estimate</th><th>Transformer</th>", anymrid ? "<th>mRID</th>" : "", "<th>Tap changers</th><th></th></tr>")
  body = isempty(rows) ? "<p class=\"field-help\">No transformer with a tap changer in this case.</p>" : string("<div style=\"overflow-x:auto\"><table class=\"details se-tap-exclusions\"><thead>", head, "</thead><tbody>", join(trs, ""), "</tbody></table></div>")
  keep = join((string("<input type=\"hidden\" name=\"se_tap_keep_", j, "\" value=\"", esc(e), "\">") for (j, e) in enumerate(table.keep)), "")
  keep_note = isempty(table.keep) ? "" : string("<p class=\"field-help\">Kept in the exclude list without a transformer in this case: ", esc(join(table.keep, ", ")), ".</p>")
  return string(
    "<fieldset class=\"span-2 se-tap-exclusion-options\"><legend>State estimation: tap estimation per transformer $(_webui_help_link("state_estimation.tap_estimation.exclude", "Tap estimation per transformer"))</legend>",
    editable ? string("<input type=\"hidden\" name=\"se_tap_trafo_n\" value=\"", length(rows), "\"><input type=\"hidden\" name=\"se_tap_machine_configured\" value=\"", table.include_machine ? "true" : "false", "\">", keep) : "",
    isempty(table.error) ? "" : string("<p class=\"alert warning\">", esc(table.error), "</p>"),
    body,
    keep_note,
    "<p class=\"field-help\">Unchecked transformers keep their transferred step (reason excluded). Machine transformers are unchecked by default: their step is calculated after the estimation when Q is measured on every bus of the machine node, otherwise they keep their step. <em>Save case options</em> writes the choice into the case configuration (<code>state_estimation.tap_estimation.exclude</code>, <code>include_machine_transformers</code>).</p>",
    "</fieldset>",
  )
end

# The per-level sigma table of an SE run (metadata se_sigma_by_voltage_level):
# the number of measurements per nominal voltage and where their sigma came
# from, with the configured sigmas in pu.
function _webui_se_sigma_level_section(result::AbstractDict)::String
  metadata = get(result, "metadata", Dict{String,Any}())
  metadata isa AbstractDict || return ""
  get(metadata, "run_mode", "") == "se" || return ""
  rows = get(metadata, "se_sigma_by_voltage_level", nothing)
  (rows isa AbstractVector && !isempty(rows)) || return ""
  esc = _webui_escape
  pu(x) = x === nothing ? "default" : string(round(Float64(x); sigdigits = 4))
  body = String[]
  for r in rows
    configured = get(r, "configured", false) == true
    push!(body, string("<tr><td>", esc(string(get(r, "vn_kv", "?"))), "</td><td>", get(r, "measurements", 0), "</td><td>", get(r, "sigma_row", 0), "</td><td>", get(r, "sigma_level", 0), "</td><td>", get(r, "sigma_default", 0), "</td>",
      configured ? string("<td>", pu(get(r, "p_pu", nothing)), "</td><td>", pu(get(r, "q_pu", nothing)), "</td><td>", pu(get(r, "i_pu", nothing)), "</td><td>", pu(get(r, "u_pu", nothing)), "</td>") : "<td colspan=\"4\">no row configured</td>",
      "</tr>"))
  end
  unused = get(metadata, "se_sigma_levels_not_in_case", Any[])
  note = (unused isa AbstractVector && !isempty(unused)) ? string("<p class=\"field-help\">Configured but not in this case: ", esc(join(string.(unused), ", ")), " kV.</p>") : ""
  return string(
    "<section class=\"panel\"><h2>Measurement sigma by voltage level</h2>",
    "<div style=\"overflow-x:auto\"><table class=\"details\"><thead><tr><th>Vn (kV)</th><th>Measurements</th><th>Own sigma</th><th>Level sigma</th><th>Default</th><th>σ P (pu)</th><th>σ Q (pu)</th><th>σ I (pu)</th><th>σ U (pu)</th></tr></thead><tbody>",
    join(body, ""), "</tbody></table></div>", note,
    "<p class=\"field-help\">The same table is in run.log and se_diagnostics.md. Zero-injection rows are constraints and not counted.</p></section>",
  )
end

# --- sysimage page -----------------------------------------------------------

"Human-readable size of an existing file, empty string when it is missing."
function _webui_sysimage_size(path::AbstractString)::String
  isfile(path) || return ""
  return string(round(filesize(path) / 1024^2; digits = 1), " MB")
end

"Last `n` non-empty lines of the build log, for the failure case."
function _webui_sysimage_log_tail(path::AbstractString, n::Int = 20)::Vector{String}
  isfile(path) || return String[]
  lines = try
    readlines(path)
  catch err
    # expected failure: the builder holds the file open and may be rotating it
    return ["(build log not readable: $(sprint(showerror, err)))"]
  end
  filter!(l -> !isempty(strip(l)), lines)
  return lines[max(1, end - n + 1):end]
end

"""
    render_webui_sysimage_page(; output_root, message) -> String

The sysimage page: what the image on disk is, whether it is still valid, what
a running build is doing right now, and the button that starts a refresh.

The page auto-refreshes ONLY while a build runs, through the same
`data-refresh-url` mechanism the run status page uses; once the build ends the
rendered page carries no refresh attribute, which makes the client do a real
reload and land on the final state.
"""
function render_webui_sysimage_page(; output_root::AbstractString, message::AbstractString = "")::String
  image = webui_sysimage_path(output_root)
  progress = read_sysimage_build_progress(; output_root)
  active = sysimage_build_active(; output_root)
  build_log = webui_sysimage_build_log_path(output_root)
  problem = try
    webui_sysimage_problem(; image_path = image)
  catch err
    "the validity check failed: $(sprint(showerror, err))"
  end
  flavor = try
    webui_runtime_flavor()
  catch
    (kind = :native, built = nothing)
  end
  flavor_text = flavor.kind === :native ? "native session (no sysimage)" :
                flavor.kind === :app ? "standalone app" :
                flavor.built === nothing ? "sysimage" : "sysimage, built $(replace(first(String(flavor.built), 19), "T" => " "))"

  status_html = if problem === nothing
    "<span class=\"status-badge status-success\">up to date</span>"
  else
    "<span class=\"status-badge status-warning\">needs a rebuild</span> <span class=\"sysimage-reason\">$(_webui_escape(problem))</span>"
  end
  size_text = _webui_sysimage_size(image)

  facts = string(
    "<dl class=\"sysimage-facts\">",
    "<dt>Status</dt><dd>", status_html, "</dd>",
    "<dt>Image file</dt><dd><code>", _webui_escape(image), "</code>", isempty(size_text) ? "" : " (" * _webui_escape(size_text) * ")", "</dd>",
    "<dt>This session</dt><dd><code>", _webui_escape(flavor_text), "</code></dd>",
    "<dt>Build log</dt><dd><code>", _webui_escape(build_log), "</code></dd>",
    "</dl>",
  )

  # A finished rebuild does NOT reach the running process: it kept the image
  # it booted from (see sysimage_restart_pending). Saying that here is the
  # difference between "the refresh worked" and "why is it still slow".
  restart_notice = sysimage_restart_pending(; output_root) ?
                   "<div class=\"alert alert-info\" role=\"status\">A newer image is on disk. This Web UI still runs on the one it started with, so <strong>stop and start it again</strong> to use the new image.</div>" : ""

  # A native session (REPL start, `julia --project=app`) never picks the
  # image up by itself, not even after a successful build from this very
  # page: without the note the build looks like it did nothing.
  hint = sysimage_use_hint(image; flavor_kind = flavor.kind, problem)
  native_notice = if hint === nothing
    ""
  else
    script_html = isempty(hint.start_script) ? "" :
                  string("Start the Web UI through the start script in <code>", _webui_escape(hint.start_script), "</code> (<code>start_webui.sh</code>, <code>start_webui.bat</code>, or <code>julia --project=. start_webui.jl</code>), which starts itself again on the image. Or s")
    string(
      "<div class=\"alert alert-info sysimage-native-hint\" role=\"status\"><strong>This session runs without the image.</strong> ",
      "A usable image is on disk, but a Web UI started from the REPL or with <code>julia --project=app</code> cannot switch to it: Julia loads an image only when the process starts. ",
      isempty(script_html) ? "S" : script_html, "tart Julia ", _webui_escape(hint.julia_version), " on the image and the Web UI from that REPL:",
      "<pre class=\"sysimage-command\">", _webui_escape(hint.command), "\n", _webui_escape("julia> " * replace(hint.repl, "\n" => "\njulia> ")), "</pre>",
      "</div>",
    )
  end

  # A progress file that exists but does not parse looks EXACTLY like "no
  # build has ever run here", and that is the kind of plausible wrong answer
  # a page must never give: the reader returns nothing for a partial read
  # during a write, which is right for one poll and wrong forever.
  unreadable_progress = progress === nothing && isfile(webui_sysimage_progress_path(output_root)) ?
                        "<div class=\"alert alert-error\" role=\"alert\"><span>The build-progress file exists but cannot be read, so the state of the last build is unknown. Look at the build log, or start a fresh build.</span></div>" : ""

  message_html = isempty(message) ? "" : "<div class=\"alert alert-info\" role=\"status\">$(_webui_escape(message))</div>"

  action_html = if active
    step = get(progress, "step", 0)
    steps = get(progress, "steps", 4)
    phase = String(get(progress, "phase", "working"))
    detail = String(get(progress, "detail", ""))
    elapsed = get(progress, "elapsed_seconds", 0.0)
    minutes = Int(fld(elapsed, 60))
    seconds = Int(floor(elapsed)) % 60
    detail_html = isempty(detail) ? "" : " <span class=\"sysimage-detail\">- $(_webui_escape(detail))</span>"
    string(
      "<section class=\"panel sysimage-progress\">",
      "<h2>Build running</h2>",
      "<p class=\"sysimage-phase\"><strong>[", step, "/", steps, "]</strong> ", _webui_escape(phase), detail_html,
      " <span class=\"sysimage-clock\">", lpad(minutes, 2, '0'), ":", lpad(seconds, 2, '0'), "</span></p>",
      "<progress max=\"", steps, "\" value=\"", step, "\"></progress>",
      "<p class=\"field-help\">The build runs in its own process and survives a browser reload. It keeps working even if you close this page; the previous image stays in use until the new one is finished.</p>",
      "</section>",
    )
  else
    last_html = ""
    if progress !== nothing
      state = String(get(progress, "state", ""))
      note = String(get(progress, "message", ""))
      if state == "failed"
        tail = _webui_sysimage_log_tail(build_log)
        last_html = string(
          "<div class=\"alert alert-error\" role=\"alert\"><span>The last build FAILED: ", _webui_escape(note), "</span></div>",
          isempty(tail) ? "" : "<pre class=\"sysimage-log-tail\">" * _webui_escape(join(tail, "\n")) * "</pre>",
        )
      elseif state == "done"
        last_html = "<p class=\"field-help\">Last build: finished, $(_webui_escape(note)).</p>"
      end
    end
    string(
      "<section class=\"panel sysimage-actions\">",
      "<h2>Refresh the image</h2>",
      last_html,
      "<form method=\"post\" action=\"/webui/sysimage/rebuild\"><button type=\"submit\">Refresh sysimage</button></form>",
      "<p class=\"field-help\">Rebuild the image with the code that is on disk right now. Use this when the image is marked as needing a rebuild, or when a page still paused to compile while you were working: whatever had to be compiled at run time is part of the trace afterwards.</p>",
      "<p class=\"field-help\">It takes a few minutes and runs in the background. The image in use is only replaced at the very end, so this session keeps working while the build runs.</p>",
      "</section>",
    )
  end

  content = string(
    restart_notice,
    native_notice,
    unreadable_progress,
    message_html,
    "<section class=\"panel sysimage-status\"><h2>Current image</h2>", facts, "</section>",
    action_html,
  )
  return _webui_layout("Sysimage", content; show_back = true, refresh_url = active ? "/webui/sysimage?autorefresh=1" : nothing)
end
