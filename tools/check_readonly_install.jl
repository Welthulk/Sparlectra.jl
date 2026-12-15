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

# file: tools/check_readonly_install.jl
# purpose: the read-only install check of the three packages. It installs
#          Sparlectra and SparlectraAdapters from the HEAD commit of this
#          checkout and SparlectraApp from the HEAD commit of its checkout
#          (SPARLECTRA_APP_PATH, default the folder SparlectraApp.jl next to
#          this checkout; own repository since 2.0.0) into a temporary depot
#          and a temporary user project (Pkg.add by URL and subdir, as a user
#          without the registry entries would), makes the three package folders
#          read-only, and runs in a fresh process: a power flow on a shipped
#          SCF case, a CGMES import through the adapters with a power flow,
#          the user configuration folder of the active project and a Web UI
#          start on a free port with one page request. Afterwards every file
#          of the three package folders must be unchanged (path, size,
#          modification time) and none may have been added.
#          Dependencies already in the default depot are reused (it is
#          stacked behind the temporary one), so the check needs no network;
#          the three packages, their compile caches and scratch spaces live
#          in the temporary depot only.
#          Then the first start of a new user, twice: an empty scratch space
#          in the temporary depot, empty HOME and XDG folders, no
#          SPARLECTRA_* variable, the default locations (no output_root, no
#          config_file). A child process starts the Web UI as start_webui.jl
#          does and waits; this process drives it through its routes: the
#          start page, the default case, the line diagram lookup (with a stub
#          renderer, as the drawing package registers one), a power flow,
#          a save on the Settings page (where the file lands), Stop Web UI and
#          the end of the process without a stack trace. The second run
#          starts with the configuration template of 1.4.1 in the Web UI
#          configuration folder. Where strace is available the child runs
#          under it and no file call may touch the scratch spaces of the
#          default depot. Every step prints one result line.
# usage:   julia --startup-file=no tools/check_readonly_install.jl [--port=N] [--keep]
#          Exit 0 when every step passed, 1 otherwise. The gate is
#          `sh tools/run_gates.sh readonly`.

const REPO = normpath(joinpath(@__DIR__, ".."))

# the SparlectraApp checkout; a missing one is an error with the clone
# command, the check never runs without the application
function app_checkout()::String
  default = joinpath(dirname(rstrip(REPO, ['/', '\\'])), "SparlectraApp.jl")
  dir = abspath(expanduser(get(ENV, "SPARLECTRA_APP_PATH", default)))
  project = joinpath(dir, "Project.toml")
  if !(isfile(project) && occursin("name = \"SparlectraApp\"", read(project, String)))
    error("no SparlectraApp checkout at $(dir) (SPARLECTRA_APP_PATH, default SparlectraApp.jl next to this checkout). Clone it with\n  git clone git@github.com:Welthulk/SparlectraApp.jl.git $(dir)")
  end
  return dir
end
# ports a running Web UI or other local test runs use; the check never takes them
const RESERVED_PORTS = (2404, 2434, 2435, 8095, 8197, 8234, 8235)
const PACKAGES = ("Sparlectra", "SparlectraAdapters", "SparlectraApp")

using Sockets

function free_port(start::Int = 8310)::Int
  port = start
  while true
    if !(port in RESERVED_PORTS)
      found = try
        server = listen(Sockets.localhost, port)
        close(server)
        true
      catch err
        # the expected failure: the port is taken
        err isa Base.IOError || rethrow()
        false
      end
      found && return port
    end
    port += 1
    port > start + 200 && error("no free port in $(start):$(start + 200)")
  end
end

# every file below `dir`: relative path => (size, mtime, mode)
function snapshot(dir::AbstractString)::Dict{String,Tuple{Int,Float64,UInt}}
  out = Dict{String,Tuple{Int,Float64,UInt}}()
  for (root, _, files) in walkdir(dir), f in files
    p = joinpath(root, f)
    st = lstat(p)
    out[relpath(p, dir)] = (st.size, st.mtime, st.mode)
  end
  return out
end

function make_writable!(dir::AbstractString)
  isdir(dir) || return
  for (root, dirs, files) in walkdir(dir), x in vcat(dirs, files)
    p = joinpath(root, x)
    islink(p) || chmod(p, filemode(p) | 0o200)
  end
  chmod(dir, filemode(dir) | 0o200)
end

function run_child(code::String, env::Dict{String,String}, args::AbstractVector{<:AbstractString} = String[])::Bool
  script = tempname() * ".jl"
  write(script, code)
  cmd = setenv(`$(Base.julia_cmd()) --startup-file=no $script $args`, env)
  return success(pipeline(cmd; stdout = stdout, stderr = stderr))
end

const INSTALL_CODE = raw"""
using Pkg
repo, commit, app_repo, app_commit = ARGS
Pkg.add([
  PackageSpec(url = repo, rev = commit),
  PackageSpec(url = repo, subdir = "lib/SparlectraAdapters", rev = commit),
  PackageSpec(url = app_repo, rev = app_commit),
]; io = devnull)
Pkg.precompile()
for name in ("Sparlectra", "SparlectraAdapters", "SparlectraApp")
  id = Base.identify_package(name)
  println("readonly: installed ", name, " at ", dirname(dirname(Base.locate_package(id))))
end
"""

const RUN_CODE = raw"""
using Sparlectra, SparlectraAdapters, SparlectraApp
import Downloads
port = parse(Int, ARGS[1])
ok = true
check(label, cond, detail = "") = (println("readonly: ", label, cond ? ": ok" : ": FAILED", isempty(detail) ? "" : " ($(detail))"); global ok &= cond)

# a power flow on a shipped SCF case of the core
net = importSCF(joinpath(pkgdir(Sparlectra), "data", "scf", "sp_case14.scf.json"))
ite, erg = runpf!(net, 30, 1e-8, 0)
check("power flow on sp_case14.scf.json", erg == 0, "$(ite) iterations")

# a CGMES import through the adapters, with a power flow
imported = importCGMES(path = joinpath(pkgdir(SparlectraAdapters), "data", "cgmes_demo", "sp_case14"))
ite, erg = runpf!(imported.net, 30, 1e-8, 0)
check("CGMES import of sp_case14 and power flow", erg == 0, "$(length(imported.net.nodeVec)) buses, $(ite) iterations")

# the user configuration is the config folder of the active project
folder = Sparlectra.user_config_folder(writable = true)
check("user configuration folder", startswith(folder, dirname(Base.active_project())), folder)

# the Web UI on a free port, one page, then shut down
server = start_sparlectra_webui(port = port, open_browser = false)
status = try
  io = IOBuffer()
  Downloads.request("http://127.0.0.1:$(port)/powerflow"; output = io, throw = false).status
finally
  close(server)
end
check("Web UI on port $(port), GET /powerflow", status == 200, "status $(status)")
exit(ok ? 0 : 1)
"""

# --- first start of a new user ---------------------------------------------

# The child of a first start: the Web UI as start_webui.jl runs it (default
# locations, waits until it is stopped, Ctrl+C stops it like Stop Web UI).
# A stub renderer stands in for the drawing package, so the line diagram
# route looks the case up as it does for a user who has that package.
const FIRST_START_CODE = raw"""
using Sparlectra, SparlectraAdapters, SparlectraApp
port = parse(Int, ARGS[1])
println("firststart-child: large_cases_dir=", SparlectraAdapters.large_cases_dir())
# the parent reads these lines from the log file while the server runs
flush(stdout)
Sparlectra.register_layout_renderer!((net; diagram = 1, width = 1600) -> "<svg xmlns='http://www.w3.org/2000/svg'></svg>")
server = start_sparlectra_webui(port = port, open_browser = false)
server === nothing && (println("firststart-child: another Web UI answers on port ", port); exit(2))
Base.exit_on_sigint(false)
try
  SparlectraApp._wait_sparlectra_webui(server)
catch err
  err isa InterruptException || rethrow()
  SparlectraApp._webui_request_shutdown!(server.runtime; reason = :ctrl_c)
end
try
  wait(server.task)
catch err
  # a second Ctrl+C while running jobs are aborted ends the wait
  err isa InterruptException || rethrow()
end
println("firststart-child: ended")
flush(stdout)
"""

# a minimal HTTP/1.1 client that does not follow redirects: (status, headers, body)
function http_raw(port::Int, method::String, path::String; body::String = "", timeout::Real = 300)
  sock = connect(ip"127.0.0.1", port)
  head = isempty(body) && method == "GET" ? "" : string("Content-Type: application/x-www-form-urlencoded\r\nContent-Length: ", sizeof(body), "\r\n")
  write(sock, string(method, " ", path, " HTTP/1.1\r\nHost: 127.0.0.1:", port, "\r\nConnection: close\r\n", head, "\r\n", body))
  t = @async read(sock)
  deadline = time() + timeout
  while !istaskdone(t) && time() < deadline
    sleep(0.05)
  end
  istaskdone(t) || (close(sock); error("no answer to $(method) $(path) within $(timeout) s"))
  raw = String(fetch(t))
  close(sock)
  r = findfirst("\r\n\r\n", raw)
  r === nothing && error("no HTTP header in the answer to $(method) $(path)")
  lines = split(raw[1:prevind(raw, first(r))], "\r\n")
  headers = Dict{String,String}()
  for l in lines[2:end]
    k, v = split(l, ":"; limit = 2)
    headers[lowercase(strip(k))] = String(strip(v))
  end
  return parse(Int, split(lines[1])[2]), headers, raw[nextind(raw, last(r)):end]
end

urlencode(s::AbstractString) = join(c in ('-', '_', '.', '~') || isletter(c) && isascii(c) || isdigit(c) ? string(c) : join(string("%", uppercase(string(b; base = 16, pad = 2))) for b in codeunits(string(c))) for c in s)
urldecode(s::AbstractString) = replace(replace(s, "+" => " "), r"%([0-9A-Fa-f]{2})" => m -> string(Char(parse(UInt8, m[2:3]; base = 16))))
unescape_html(s::AbstractString) = replace(s, "&quot;" => "\"", "&#39;" => "'", "&lt;" => "<", "&gt;" => ">", "&amp;" => "&")
form_value(page::AbstractString, name::AbstractString) = (m = match(Regex("name=\"$(name)\"[^>]*value=\"([^\"]*)\""), page); m === nothing ? nothing : unescape_html(m.captures[1]))

# the port answers, or the process ended, or the time is up
function wait_port(port::Int, proc; timeout::Real = 900)::Bool
  deadline = time() + timeout
  while time() < deadline
    process_exited(proc) && return false
    up = try
      close(connect(ip"127.0.0.1", port))
      true
    catch err
      # the expected failure: nobody listens yet
      err isa Base.IOError || rethrow()
      false
    end
    up && return true
    sleep(0.5)
  end
  return false
end

# the files below `dir`, relative, sorted
files_below(dir::AbstractString) = isdir(dir) ? sort!([relpath(joinpath(r, f), dir) for (r, _, fs) in walkdir(dir) for f in fs]) : String[]

# the value of `key` in the top-level block `block` of a YAML text, as text
function yaml_block_value(text::AbstractString, block::AbstractString, key::AbstractString)
  inside = false
  for line in split(text, '\n')
    if !isempty(line) && !isspace(line[1]) && !startswith(line, "#")
      inside = startswith(line, block * ":")
      continue
    end
    inside || continue
    m = match(Regex("^  $(key):\\s*([^#]*?)\\s*(#.*)?\$"), line)
    m === nothing || return String(m.captures[1])
  end
  return nothing
end

# One first start of a new user; `config_141` is a configuration file put
# into the Web UI configuration folder before the start. Returns true when
# every step passed.
function first_start(label::String, tmp::String, base_env::Dict{String,String}, depots::Vector{String}, port::Int; config_141::Union{Nothing,String} = nothing)::Bool
  ok = true
  check(step, cond, detail = "") = (println("firststart $(label): ", step, cond ? ": ok" : ": FAILED", isempty(detail) ? "" : " ($(detail))"); ok &= cond; cond)
  root = joinpath(tmp, "firststart_" * label)
  home, state, xdg_config, xdg_data, xdg_cache = (joinpath(root, x) for x in ("home", "state", "xdg_config", "xdg_data", "xdg_cache"))
  mkpath.((home, state, xdg_config, xdg_data, xdg_cache))
  # a new user: no scratch content in the depot of the packages
  scratch = joinpath(depots[1], "scratchspaces")
  rm(scratch; recursive = true, force = true)
  env = copy(base_env)
  foreach(k -> startswith(k, "SPARLECTRA_") && delete!(env, k), collect(keys(env)))
  env["HOME"] = home
  env["XDG_STATE_HOME"] = state
  env["XDG_CONFIG_HOME"] = xdg_config
  env["XDG_DATA_HOME"] = xdg_data
  env["XDG_CACHE_HOME"] = xdg_cache
  env["LOCALAPPDATA"] = state
  # the temporary depot first, the default depots behind it named
  # explicitly (an empty HOME would otherwise move them)
  env["JULIA_DEPOT_PATH"] = join(depots, Sys.iswindows() ? ";" : ":")
  webui_dir = Sys.iswindows() ? joinpath(state, "Sparlectra", "WebUI") : joinpath(state, "sparlectra", "webui")
  config_path = joinpath(webui_dir, "config", "configuration.yaml")
  if config_141 !== nothing
    mkpath(dirname(config_path))
    cp(config_141, config_path)
    println("firststart $(label): configuration of 1.4.1 in ", config_path)
  end
  script = joinpath(root, "firststart_child.jl")
  write(script, FIRST_START_CODE)
  log = joinpath(root, "child.log")
  trace = joinpath(root, "child.strace")
  strace = Sys.islinux() ? Sys.which("strace") : nothing
  jcmd = `$(Base.julia_cmd()) --startup-file=no $script $(string(port))`
  cmd = strace === nothing ? jcmd : `$strace -f -qq -e trace=%file -o $trace $jcmd`
  logio = open(log, "w")
  t0 = time()
  proc = run(pipeline(setenv(cmd, env); stdout = logio, stderr = logio); wait = false)
  try
    up = wait_port(port, proc)
    check("Web UI started at the default locations", up, up ? "port $(port), $(round(Int, time() - t0)) s" : "see $(log)")
    up || return false
    childlog = read(log, String)
    lcd = match(r"firststart-child: large_cases_dir=(.*)", childlog)
    check("scratch space in the temporary depot", lcd !== nothing && startswith(strip(lcd.captures[1]), scratch), lcd === nothing ? "not reported" : strip(lcd.captures[1]))
    st, _, page = http_raw(port, "GET", "/powerflow")
    cfg_error = occursin("Configuration error", page)
    value_notice = occursin("config-value-notice", page)
    check("GET /powerflow", st == 200 && !cfg_error && !value_notice, "status $(st)" * (cfg_error ? ", configuration error shown" : "") * (value_notice ? ", configuration values not taken" : ""))
    form_config = something(form_value(page, "config_file"), "")
    check("configuration file of the form", form_config == config_path && isfile(config_path), form_config)
    st, _, casepage = http_raw(port, "GET", "/powerflow/case")
    # a new user has no case selected yet (the page recalls the last
    # selection): the shipped demo case sp_case14.scf.json is taken from the
    # selector, as a user would click it
    preselected = something(form_value(casepage, "casefile"), "")
    offered = [unescape_html(m.captures[1]) for m in eachmatch(r"data-case-option=\"([^\"]*)\"", casepage)]
    case = isempty(preselected) ? "sp_case14.scf.json" : preselected
    check("case on the Case page", st == 200 && case in offered, "status $(st), $(isempty(preselected) ? "none preselected, $(case) chosen" : "$(case) preselected") from $(length(offered)) offered cases")
    for name in unique([case, "sp_case118.scf.json"])
      isempty(name) && continue
      st, _, body = http_raw(port, "GET", "/powerflow/line-diagram?casefile=" * urlencode(name))
      found = st == 200 || occursin("has no diagram layout", body)
      check("line diagram lookup of $(name)", found, found ? "status $(st)" : strip(replace(body, r"<[^>]+>" => " ")))
    end
    st, hd, _ = http_raw(port, "POST", "/powerflow/run"; body = "casefile=$(urlencode(case))&case_format=auto&config_file=$(urlencode(form_config))")
    loc = get(hd, "location", "")
    run_status = ""
    if st == 303 && startswith(loc, "/powerflow/result/")
      deadline = time() + 600
      while time() < deadline
        _, _, result = http_raw(port, "GET", loc * "?autorefresh=1")
        m = match(r"class=\"status-badge [^\"]*\">([^<]*)</span>", result)
        run_status = m === nothing ? "" : strip(m.captures[1])
        run_status in ("", "queued", "running", "aborting") || break
        sleep(0.5)
      end
    end
    check("power flow run of $(case) through /powerflow/run", run_status == "success", "status $(st), run $(isempty(run_status) ? "not found" : run_status)")
    st, _, settings = http_raw(port, "GET", "/powerflow/settings")
    settings_config = something(form_value(settings, "config_file"), "")
    before = isfile(config_path) ? yaml_block_value(read(config_path, String), "power_flow", "max_iter") : nothing
    st, hd, _ = http_raw(port, "POST", "/powerflow/settings/save"; body = "settings_target=general&config_file=$(urlencode(settings_config))&power_flow_max_iter=77")
    saved = isfile(config_path) ? yaml_block_value(read(config_path, String), "power_flow", "max_iter") : nothing
    note = match(r"save_message=([^&#]*)", get(hd, "location", ""))
    check("Settings page save of power_flow.max_iter = 77", st == 303 && saved == "77", "status $(st), file $(config_path), value $(something(before, "missing")) -> $(something(saved, "missing")); $(note === nothing ? "no message" : urldecode(note.captures[1]))")
    st, _, _ = http_raw(port, "POST", "/webui/shutdown")
    deadline = time() + 120
    while !process_exited(proc) && time() < deadline
      sleep(0.25)
    end
    check("Stop Web UI (POST /webui/shutdown)", st == 200, "status $(st)")
  finally
    process_exited(proc) || kill(proc)
    wait(proc)
    close(logio)
  end
  childlog = read(log, String)
  stack = occursin("Stacktrace", childlog) || occursin(r"^ERROR"m, childlog)
  check("process ended", proc.exitcode == 0 && occursin("firststart-child: ended", childlog) && !stack, "exit code $(proc.exitcode)" * (stack ? ", stack trace in $(log)" : ""))
  for line in split(childlog, '\n')
    startswith(line, "Configuration notice: ") && println("firststart $(label): start output: ", line)
  end
  # nothing in HOME or the XDG folders other than the state folder
  stray = [joinpath(d, f) for d in (home, xdg_config, xdg_data, xdg_cache) for f in files_below(d)]
  check("nothing written into HOME, XDG_CONFIG_HOME, XDG_DATA_HOME, XDG_CACHE_HOME", isempty(stray), isempty(stray) ? "" : join(first(stray, 5), ", "))
  if strace === nothing
    println("firststart $(label): default scratch spaces: not traced (no strace); the scratch space of the run is in the temporary depot (line above)")
  else
    default_scratch = [joinpath(d, "scratchspaces") for d in depots[2:end]]
    calls = filter(l -> any(p -> occursin(p, l), default_scratch), readlines(trace))
    check("no file call into the scratch spaces of the default depot (strace)", isempty(calls), isempty(calls) ? "$(countlines(trace)) file calls traced" : first(calls))
    rm(trace; force = true)
  end
  return ok
end

function main(args::Vector{String})::Int
  keep = "--keep" in args
  portarg = findfirst(a -> startswith(a, "--port="), args)
  port = portarg === nothing ? free_port() : parse(Int, split(args[portarg], "=")[2])
  port in RESERVED_PORTS && error("port $(port) is reserved: $(RESERVED_PORTS)")
  commit = String(readchomp(`git -C $REPO rev-parse HEAD`))
  isempty(readchomp(`git -C $REPO status --porcelain --untracked-files=no`)) ||
    println("readonly: note: the checkout has uncommitted changes; the check installs the commit $(commit[1:8])")
  app_repo = app_checkout()
  app_commit = String(readchomp(`git -C $app_repo rev-parse HEAD`))
  isempty(readchomp(`git -C $app_repo status --porcelain --untracked-files=no`)) ||
    println("readonly: note: the SparlectraApp checkout has uncommitted changes; the check installs its commit $(app_commit[1:8])")
  tmp = mktempdir(; cleanup = false)
  depot = joinpath(tmp, "depot")
  project = joinpath(tmp, "project")
  state = joinpath(tmp, "state")
  mkpath.((depot, project, state))
  env = Dict{String,String}(ENV)
  # the temporary depot first; the trailing separator stacks the default
  # depots behind it (registries and dependency sources, read only)
  env["JULIA_DEPOT_PATH"] = depot * (Sys.iswindows() ? ";" : ":")
  env["JULIA_PROJECT"] = project
  env["JULIA_LOAD_PATH"] = Sys.iswindows() ? "@;@stdlib" : "@:@stdlib"
  env["XDG_STATE_HOME"] = state
  env["LOCALAPPDATA"] = state
  delete!(env, "SPARLECTRA_LARGE_CASES_DIR")
  dirs = String[]
  status = 1
  try
    println("readonly: installing the commit $(commit[1:8]) and SparlectraApp $(app_commit[1:8]) from $(app_repo) into $(depot)")
    run_child(INSTALL_CODE, env, [REPO, commit, app_repo, app_commit]) || (println("readonly: FAILED: install"); return 1)
    for name in PACKAGES
      d = only(filter(isdir, readdir(joinpath(depot, "packages", name); join = true)))
      push!(dirs, d)
    end
    # read-only package folders, as an installation in a shared or system depot
    for d in dirs
      for (root, ds, fs) in walkdir(d), x in vcat(ds, fs)
        p = joinpath(root, x)
        islink(p) || chmod(p, filemode(p) & ~UInt(0o222))
      end
      chmod(d, filemode(d) & ~UInt(0o222))
    end
    before = Dict(d => snapshot(d) for d in dirs)
    writable = [joinpath(d, p) for d in dirs for (p, (_, _, m)) in before[d] if m & 0o222 != 0]
    isempty(writable) || (println("readonly: FAILED: still writable: ", first(writable, 5)); return 1)
    # the first start of a new user, then again with the configuration of
    # 1.4.1; both before the library run below, whose CGMES import fills
    # the scratch space
    depots = vcat([depot], [d for d in DEPOT_PATH if isdir(d)])
    fixture = joinpath(REPO, "test", "fixtures", "configuration_1_4_1.yaml")
    first_ok = first_start("new_user", tmp, env, depots, port)
    first_ok &= first_start("config_1_4_1", tmp, env, depots, port; config_141 = fixture)
    run_ok = run_child(RUN_CODE, env, [string(port)]) && first_ok
    after = Dict(d => snapshot(d) for d in dirs)
    changed = String[]
    for d in dirs
      for (p, v) in after[d]
        get(before[d], p, nothing) == v || push!(changed, joinpath(d, p))
      end
      for p in keys(before[d])
        haskey(after[d], p) || push!(changed, joinpath(d, p) * " (removed)")
      end
    end
    nfiles = sum(length, values(before))
    if isempty(changed)
      println("readonly: package folders unchanged: $(nfiles) files in $(length(dirs)) folders")
    else
      println("readonly: FAILED: written in the package folders:")
      foreach(p -> println("  ", p), changed)
    end
    status = run_ok && isempty(changed) ? 0 : 1
    println("readonly: ", status == 0 ? "PASSED" : "FAILED")
  finally
    if keep
      println("readonly: kept $(tmp)")
    else
      make_writable!(tmp)
      rm(tmp; recursive = true, force = true)
    end
  end
  return status
end

exit(main(ARGS))
