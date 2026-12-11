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

# file: app/src/webui/line_diagram.jl
# purpose: the line diagram page of the Web UI: the layout of a case (CGMES
#          DL profile or the sparlectra.layout block of an SCF file) drawn as
#          SVG in its own window, with the values of a run on click.

# imported nets with a layout, by case path; the entry is renewed when the
# file changes
const _WEBUI_LAYOUT_NET_CACHE = Dict{String,Tuple{Float64,Net}}()
const _WEBUI_LAYOUT_NET_CACHE_LOCK = ReentrantLock()

# the net of a case as the power-flow run imports it
function _webui_layout_net(path::AbstractString, config_file::AbstractString)::Net
  stamp = mtime(path)
  hit = lock(() -> get(_WEBUI_LAYOUT_NET_CACHE, path, nothing), _WEBUI_LAYOUT_NET_CACHE_LOCK)
  (hit !== nothing && hit[1] == stamp) && return hit[2]
  cfg = resolve_config(isempty(strip(config_file)) ? DEFAULT_SPARLECTRA_CONFIG_PATH : String(config_file), String(path)).config
  net = import_case(String(path), cfg; run_kind = :powerflow).net
  # a few cases at a time: a large net costs memory as long as it is held
  lock(_WEBUI_LAYOUT_NET_CACHE_LOCK) do
    length(_WEBUI_LAYOUT_NET_CACHE) >= 4 && empty!(_WEBUI_LAYOUT_NET_CACHE)
    _WEBUI_LAYOUT_NET_CACHE[String(path)] = (stamp, net)
  end
  return net
end

# rows of a result CSV as dictionaries by column name; the delimiter and the
# decimal separator follow the regional setting the run wrote with
function _webui_read_result_csv(file::AbstractString)::Vector{Dict{String,String}}
  isfile(file) || return Dict{String,String}[]
  lines = readlines(file)
  isempty(lines) && return Dict{String,String}[]
  delim = occursin(';', lines[1]) ? ';' : ','
  head = split(lines[1], delim)
  rows = Dict{String,String}[]
  for ln in lines[2:end]
    isempty(ln) && continue
    cells = split(ln, delim)
    push!(rows, Dict(String(h) => String(get(cells, k, "")) for (k, h) in enumerate(head)))
  end
  return rows
end

# a number of a result CSV, NaN when empty; a semicolon file writes a decimal comma
_webui_csv_num(s::AbstractString) = (v = tryparse(Float64, replace(s, ',' => '.')); v === nothing ? NaN : v)

_webui_fmt(x::Real, d::Int) = isnan(x) ? "-" : Printf.format(Printf.Format("%.$(d)f"), x)

"""
    _webui_diagram_values(net, output_dir) -> Dict{String,String}

The text shown on click per drawn element (`"<kind>:<index>"`), from the
result CSVs of a run: voltage in kV with two decimals and the angle for a
bus, P and Q at both ends in MW and Mvar with three decimals (kW resolution)
for a branch and the legs of a three-winding transformer, the generation or
load of the bus for a unit, the state of a switch.
"""
function _webui_diagram_values(net::Net, output_dir::AbstractString)::Dict{String,String}
  vals = Dict{String,String}()
  isempty(output_dir) && return vals
  buses = Dict{Int,Dict{String,String}}()
  for r in _webui_read_result_csv(joinpath(output_dir, "bus_voltages_complex.csv"))
    b = tryparse(Int, get(r, "bus", ""))
    b === nothing || (buses[b] = r)
  end
  flows = Dict{Int,Dict{String,String}}()
  for r in _webui_read_result_csv(joinpath(output_dir, "branch_flows.csv"))
    b = tryparse(Int, get(r, "branch_index", ""))
    b === nothing || (flows[b] = r)
  end
  num(r, k) = _webui_csv_num(get(r, k, ""))
  bustext(b) = haskey(buses, b) ? string("U = ", _webui_fmt(num(buses[b], "v_kV"), 2), " kV (", _webui_fmt(num(buses[b], "vm_pu"), 4), " pu), angle ", _webui_fmt(num(buses[b], "va_deg"), 3), " deg") : "no result"
  flowtext(k) = begin
    r = get(flows, k, nothing)
    r === nothing ? "no result" : string(get(r, "from_bus_name", ""), ": P = ", _webui_fmt(num(r, "p_from_MW"), 3), " MW, Q = ", _webui_fmt(num(r, "q_from_MVar"), 3), " Mvar; ", get(r, "to_bus_name", ""), ": P = ", _webui_fmt(num(r, "p_to_MW"), 3), " MW, Q = ", _webui_fmt(num(r, "q_to_MVar"), 3), " Mvar")
  end
  for b in keys(buses)
    vals["node:$(b)"] = bustext(b)
  end
  for k in keys(flows)
    vals["branch:$(k)"] = flowtext(k)
  end
  L = net.layout
  L === nothing && return vals
  for d in L.diagrams, it in d.items
    it.index == 0 && continue
    key = string(it.kind, ":", it.index)
    haskey(vals, key) && continue
    if it.kind === :transformer3w
      vals[key] = join((flowtext(l) for l in it.legs), " | ")
    elseif it.kind === :unit
      ps = net.prosumpsVec[it.index]
      b = getPosumerBusIndex(ps)
      r = get(buses, b, nothing)
      vals[key] = r === nothing ? "no result" : (isGenerator(ps) || isSlack(ps)) ?
                  string("generation at the bus: P = ", _webui_fmt(num(r, "p_gen_MW"), 3), " MW, Q = ", _webui_fmt(num(r, "q_gen_MVar"), 3), " Mvar") :
                  string("load at the bus: P = ", _webui_fmt(num(r, "p_load_MW"), 3), " MW, Q = ", _webui_fmt(num(r, "q_load_MVar"), 3), " Mvar")
    elseif it.kind === :switch
      vals[key] = net.linkVec[it.index].status == 1 ? "closed" : "open"
    elseif it.kind === :shunt
      vals[key] = bustext(net.shuntVec[it.index].busIdx)
    end
  end
  return vals
end

# a minimal JSON object of strings for the page script
function _webui_json_strings(d::AbstractDict)::String
  esc(s) = replace(String(s), "\\" => "\\\\", "\"" => "\\\"", "<" => "\\u003c", "\n" => " ")
  return string("{", join((string("\"", esc(k), "\":\"", esc(v), "\"") for (k, v) in d), ","), "}")
end

"""
    render_line_diagram_page(net; title, diagram, values, base_query) -> String

The page of the line diagram: a chooser when the layout has more than one
diagram, the SVG of diagram `diagram`, and a value box that shows the name
of a clicked element and, after a run, its value from `values`.
"""
function render_line_diagram_page(net::Net; title::AbstractString, diagram::Int = 1, values::AbstractDict = Dict{String,String}(), base_query::AbstractString = "")::String
  L = net.layout
  esc = _webui_escape
  chooser = ""
  if length(L.diagrams) > 1
    opts = join((string("<option value=\"", k, "\"", k == diagram ? " selected" : "", ">", esc(d.name), "</option>") for (k, d) in enumerate(L.diagrams)), "")
    chooser = string("<form method=\"get\" class=\"ld-chooser\">", base_query, "<label>Diagram <select name=\"diagram\" onchange=\"this.form.submit()\">", opts, "</select></label></form>")
  end
  svg = netDiagramSVG(net; diagram = diagram)
  note = isempty(values) ? "Click an element for its name. Values appear after a run (Line diagram button on the run result page)." : "Click an element for its values."
  return string("""<!DOCTYPE html><html><head><meta charset="utf-8"><title>Line diagram: """, esc(title), """</title>
<style>
body { margin: 0; background: #0b0f14; color: #e6edf3; font-family: sans-serif; font-size: 14px; }
.ld-head { position: sticky; top: 0; display: flex; gap: 16px; align-items: center; padding: 6px 12px; background: #161b22; border-bottom: 1px solid #30363d; z-index: 2; }
.ld-box { min-height: 1.2em; font-family: monospace; }
.ld-sel { stroke: #ffd33d !important; }
.ld-chooser { margin: 0; }
#ld-svg svg { width: 100%; height: auto; display: block; }
</style></head><body>
<div class="ld-head"><strong>""", esc(title), "</strong> ", chooser, """<span class="ld-box" id="ld-box">""", esc(note), """</span></div>
<div id="ld-svg">""", svg, """</div>
<script>
const V = """, _webui_json_strings(values), """;
let sel = null;
document.getElementById('ld-svg').addEventListener('click', function (ev) {
  const el = ev.target.closest('[data-kind]');
  if (!el) { return; }
  if (sel) { sel.querySelectorAll('*').forEach(function (c) { c.classList.remove('ld-sel'); }); sel.classList.remove('ld-sel'); }
  sel = el;
  el.classList.add('ld-sel');
  el.querySelectorAll('*').forEach(function (c) { c.classList.add('ld-sel'); });
  const t = el.querySelector('title');
  const key = el.getAttribute('data-kind') + ':' + el.getAttribute('data-index');
  document.getElementById('ld-box').textContent = (t ? t.textContent : key) + (V[key] ? ': ' + V[key] : '');
});
</script></body></html>""")
end

"""
    handle_line_diagram(query; run_id, output_root, case_directory, config_file) -> SparlectraWebUIResponse

The line diagram of the case `query["casefile"]`, or with `run_id` of the
case of that run with its values. A case without a layout gets a page that
says so.
"""
function handle_line_diagram(query::AbstractDict; run_id::AbstractString = "", output_root::AbstractString = "results/powerflow_service", case_directory = nothing, config_file::AbstractString = "")::SparlectraWebUIResponse
  output_dir = ""
  base_query = ""
  if isempty(run_id)
    case_path = _webui_resolve_case_profile_source(String(get(query, "casefile", "")); case_directory = case_directory)
    base_query = string("<input type=\"hidden\" name=\"casefile\" value=\"", _webui_escape(String(get(query, "casefile", ""))), "\">")
  else
    job = get_webui_powerflow_job(run_id)
    text(v) = (v === nothing || v === missing) ? "" : String(strip(string(v)))
    case_path = text(get(job, "resolved_casefile", nothing))
    isempty(case_path) && (case_path = text(get(job, "casefile", nothing)))
    output_dir = text(get(job, "output_dir", nothing))
  end
  message(msg) = _webui_html(string("<!DOCTYPE html><html><head><meta charset=\"utf-8\"><title>Line diagram</title></head><body style=\"font-family:sans-serif\"><p>", _webui_escape(msg), "</p></body></html>"); status = 404)
  (isempty(case_path) || !(isfile(case_path) || isdir(case_path))) && return message("Case not found: $(case_path)")
  net = _webui_layout_net(case_path, config_file)
  net.layout === nothing && return message("The case $(basename(case_path)) has no diagram layout. A CGMES delivery with a DL profile or an SCF file with a sparlectra.layout block has one; an SCF file written by cim2pgm has none.")
  diagram = something(tryparse(Int, String(get(query, "diagram", "1"))), 1)
  1 <= diagram <= length(net.layout.diagrams) || (diagram = 1)
  values = _webui_diagram_values(net, output_dir)
  return _webui_html(render_line_diagram_page(net; title = basename(case_path), diagram, values, base_query))
end
