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

# file: src/webui/webui.jl
# purpose: local Web UI server (start_sparlectra_webui): TCP request loop,
#          output-root defaults, browser launch, and lifecycle and
#          shutdown handling
using Sockets

"""
    _WebUIConnection

How a running Web UI server is reached. `mode` is `:local` (a start on the
user's own machine), `:ssh` (remote mode through an SSH tunnel, the server
stays on a loopback address) or `:direct` (remote mode on a network
address). `bind_address` and `port` are what the server listens on,
`hostname` is the host the connection lines name, and `access_token` is the
token every request must carry (`""` = no check; only `:direct` sets one).
"""
Base.@kwdef struct _WebUIConnection
  mode::Symbol = :local
  bind_address::String = "127.0.0.1"
  port::Int = 8080
  hostname::String = ""
  access_token::String = ""
end

mutable struct _SparlectraWebUIRuntime
  listener::Union{Sockets.TCPServer,Nothing}
  case_directory::String
  config_file::String
  operation_log::String
  startup_config_error::Union{String,Nothing}
  runner
  shutdown_on_browser_close::Bool
  heartbeat_received::Bool
  last_heartbeat::Float64
  active_requests::Int
  shutdown_reason::Union{Symbol,Nothing}
  lifecycle_io::IO
  lock::ReentrantLock
  connection::_WebUIConnection
end

"""
    default_webui_output_root() -> String

Return the operating-system-specific, user-writable directory used for Web UI
runs, downloaded MATPOWER cases, and the operation log.
"""
function default_webui_output_root()::String
  if Sys.iswindows()
    root = get(ENV, "LOCALAPPDATA", "")
    return isempty(root) ? joinpath(pwd(), "sparlectra_webui_runs") : joinpath(root, "Sparlectra", "WebUI", "runs")
  elseif Sys.isapple()
    home = homedir()
    return isempty(home) ? joinpath(pwd(), "sparlectra_webui_runs") : joinpath(home, "Library", "Application Support", "Sparlectra", "WebUI", "runs")
  elseif Sys.islinux()
    root = get(ENV, "XDG_STATE_HOME", "")
    isempty(root) && (root = joinpath(homedir(), ".local", "state"))
    return joinpath(root, "sparlectra", "webui", "runs")
  end
  return joinpath(pwd(), "sparlectra_webui_runs")
end

"""Return the user-writable default Web UI configuration path."""
default_webui_config_path(output_root::AbstractString = default_webui_output_root())::String =
  joinpath(dirname(abspath(output_root)), "config", "configuration.yaml")

"""Return the user-writable MATPOWER case cache used by the Web UI."""
default_webui_case_cache_dir(output_root::AbstractString = default_webui_output_root())::String =
  joinpath(dirname(abspath(output_root)), "data", "mpower")

"""Return the Web UI operation-log path beneath the user application root."""
default_webui_operation_log_path(output_root::AbstractString = default_webui_output_root())::String =
  joinpath(dirname(abspath(output_root)), "logs", WEBUI_OPERATION_LOG_FILENAME)

function _sparlectra_package_path()::String
  pkg_path = pathof(@__MODULE__)
  return pkg_path === nothing ? "" : String(pkg_path)
end

function _sparlectra_git_commit_sha()::Union{String,Nothing}
  # the checkout that holds both packages; the application package
  # directory itself carries no .git
  return _git_head_commit_sha(SPARLECTRA_ROOT)
end

"""
    _git_head_commit_sha(root) -> Union{String,Nothing}

Resolve the HEAD commit SHA of the git checkout at `root` by reading git's
on-disk files (no `git` executable required). Handles plain checkouts
(`.git` directory), `git worktree` checkouts (`.git` is a `gitdir: <path>`
pointer file whose shared refs live in the `commondir`), detached HEADs, and
refs packed into `packed-refs`. Returns `nothing` when `root` is not a git
checkout or the SHA cannot be determined.
"""
function _git_head_commit_sha(root::AbstractString)::Union{String,Nothing}
  dotgit = joinpath(root, ".git")
  gitdir = ""
  if isdir(dotgit)
    gitdir = dotgit
  elseif isfile(dotgit)
    pointer = strip(read(dotgit, String))
    startswith(pointer, "gitdir:") || return nothing
    target = strip(pointer[(sizeof("gitdir:") + 1):end])
    isempty(target) && return nothing
    gitdir = isabspath(target) ? target : abspath(joinpath(root, target))
  else
    return nothing
  end

  head_path = joinpath(gitdir, "HEAD")
  isfile(head_path) || return nothing
  head = strip(read(head_path, String))
  isempty(head) && return nothing
  startswith(head, "ref:") || return head

  ref = strip(chop(head; head = 4, tail = 0))
  isempty(ref) && return nothing

  common = gitdir
  commondir_file = joinpath(gitdir, "commondir")
  if isfile(commondir_file)
    target = strip(read(commondir_file, String))
    isempty(target) || (common = isabspath(target) ? target : abspath(joinpath(gitdir, target)))
  end

  ref_path = joinpath(common, split(ref, '/')...)
  if isfile(ref_path)
    sha = strip(read(ref_path, String))
    return isempty(sha) ? nothing : sha
  end

  packed = joinpath(common, "packed-refs")
  isfile(packed) || return nothing
  # open(...) do closes the handle on every exit path. eachline(path) would
  # keep the file open until GC after the early return below: on Windows the
  # still-open packed-refs then blocks directory removal (EBUSY, issue #290
  # test cleanup) and every banner-SHA resolution leaks one descriptor.
  return open(packed) do io
    for line in eachline(io)
      entry = strip(line)
      (isempty(entry) || startswith(entry, '#') || startswith(entry, '^')) && continue
      parts = split(entry; limit = 2)
      length(parts) == 2 || continue
      if strip(parts[2]) == ref
        sha = strip(parts[1])
        return isempty(sha) ? nothing : sha
      end
    end
    return nothing
  end
end

include("sysimage.jl")
include("options.jl")
include("forms.jl")
include("docs.jl")
include("help_excerpts.jl")  # generated from docs/src by tools/generate_webui_help_excerpts.jl
include("help_math.jl")  # formulas of the help texts as HTML text
include("operations.jl")
include("views.jl")
include("handlers.jl")
include("line_diagram.jl")
include("update.jl")
include("routes.jl")

mutable struct SparlectraWebUIServer
  listener::Sockets.TCPServer
  task::Task
  url::String
  runtime::_SparlectraWebUIRuntime
  browser_monitor_task::Union{Task,Nothing}
end

include("remote.jl")

function _webui_status_text(status::Int)
  return get(Dict(200 => "OK", 204 => "No Content", 303 => "See Other", 400 => "Bad Request", 401 => "Unauthorized", 404 => "Not Found", 500 => "Internal Server Error"), status, "OK")
end

# The request line and the headers. The body is read separately
# (_webui_read_request_body), after the access check: a request without the
# token of the direct mode is refused before its body is read.
function _webui_read_request_head(socket::Sockets.TCPSocket)
  request_line = chomp(readline(socket))
  parts = split(request_line)
  length(parts) >= 2 || throw(ArgumentError("Invalid HTTP request line."))
  method, target = parts[1], parts[2]
  headers = Dict{String,String}()
  while !eof(socket)
    line = strip(readline(socket), ['\r', '\n'])
    isempty(line) && break
    header = split(line, ':'; limit = 2)
    length(header) == 2 && (headers[lowercase(strip(header[1]))] = strip(header[2]))
  end
  return method, target, headers
end

function _webui_read_request_body(socket::Sockets.TCPSocket, headers::AbstractDict)
  length_bytes = parse(Int, get(headers, "content-length", "0"))
  content_type_raw = get(headers, "content-type", "")
  if length_bytes > WEBUI_CASE_IMPORT_MAX_REQUEST_BYTES && occursin("multipart/form-data", lowercase(content_type_raw))
    return Dict{String,Any}("casefiles" => WebUICaseUpload[], "case_import_request_oversized" => "true")
  end
  body_bytes = length_bytes > 0 ? read(socket, length_bytes) : UInt8[]
  content_type = lowercase(content_type_raw)
  form = if startswith(content_type, "application/x-www-form-urlencoded")
    _webui_parse_pairs(String(body_bytes))
  elseif startswith(content_type, "multipart/form-data")
    _webui_parse_multipart_form(body_bytes, content_type_raw)
  else
    Dict{String,String}()
  end
  return form
end

function _webui_parse_multipart_form(body::Vector{UInt8}, content_type::AbstractString)
  boundary_match = match(r"boundary=([^;]+)", content_type)
  boundary_match === nothing && return Dict{String,Any}()
  boundary = "--" * strip(boundary_match.captures[1], ['"'])
  text = String(body)
  form = Dict{String,Any}()
  uploads = WebUICaseUpload[]
  for part in split(text, boundary)
    occursin("\r\n\r\n", part) || continue
    header_text, content = split(part, "\r\n\r\n"; limit = 2)
    content = replace(content, r"\r\n--$" => "")
    content = replace(content, r"\r\n$" => "")
    name_match = match(r"name=\"([^\"]+)\"", header_text)
    name_match === nothing && continue
    filename_match = match(r"filename=\"([^\"]*)\"", header_text)
    field = name_match.captures[1]
    if filename_match !== nothing
      push!(uploads, WebUICaseUpload(filename_match.captures[1], Vector{UInt8}(codeunits(content))))
    else
      form[field] = content
    end
  end
  form["casefiles"] = uploads
  return form
end

function _webui_write_response(socket::Sockets.TCPSocket, response::SparlectraWebUIResponse)
  headers = copy(response.headers)
  push!(headers, "Content-Length" => string(length(response.body)))
  push!(headers, "Connection" => "close")
  write(socket, "HTTP/1.1 $(response.status) $(_webui_status_text(response.status))\r\n")
  for (name, value) in headers
    write(socket, name, ": ", value, "\r\n")
  end
  write(socket, "\r\n")
  write(socket, response.body)
  flush(socket)
  return nothing
end

function _webui_serve_client(socket::Sockets.TCPSocket, output_root::String, runtime::_SparlectraWebUIRuntime)
  _webui_begin_request!(runtime)
  try
    method, target, headers = _webui_read_request_head(socket)
    refused = _webui_access_check(runtime.connection, method, target, headers)
    if refused !== nothing
      refused.status == 401 && record_webui_operation!(runtime.operation_log, "webui_access_denied"; method = String(method), route = String(first(split(target, '?'; limit = 2))), status = 401, user_action = false, peer = _webui_peer_text(socket))
      _webui_write_response(socket, refused)
      return nothing
    end
    form = _webui_read_request_body(socket, headers)
    response = route_sparlectra_webui(method, target, form; output_root, runtime)
    _webui_write_response(socket, response)
  catch err
    record_webui_operation!(output_root, "internal_error"; method = "UNKNOWN", route = "request", status = 500, message = sprint(showerror, err), user_action = false)
    try
      # outside route_sparlectra_webui: bind the connection for the header
      page = Base.ScopedValues.with(() -> render_webui_error(500, sprint(showerror, err)), _WEBUI_REQUEST_CONNECTION => runtime.connection)
      _webui_write_response(socket, _webui_html(page; status = 500))
    catch
    end
  finally
    _webui_finish_request!(runtime)
    close(socket)
  end
  return nothing
end

function _webui_platform()::Symbol
  return Sys.iswindows() ? :windows : Sys.isapple() ? :macos : :linux
end

function _webui_first_executable(candidates; executable_lookup = Sys.which, path_exists = isfile)
  for candidate in candidates
    if isabspath(candidate)
      path_exists(candidate) && return candidate
    else
      executable = executable_lookup(candidate)
      executable === nothing || return String(executable)
    end
  end
  return nothing
end

function _webui_windows_browser_candidates(environment)::Vector{String}
  candidates = String[]
  locations = (
    ("PROGRAMFILES", joinpath("Microsoft", "Edge", "Application", "msedge.exe")),
    ("PROGRAMFILES(X86)", joinpath("Microsoft", "Edge", "Application", "msedge.exe")),
    ("LOCALAPPDATA", joinpath("Microsoft", "Edge", "Application", "msedge.exe")),
    ("PROGRAMFILES", joinpath("Google", "Chrome", "Application", "chrome.exe")),
    ("PROGRAMFILES(X86)", joinpath("Google", "Chrome", "Application", "chrome.exe")),
    ("LOCALAPPDATA", joinpath("Google", "Chrome", "Application", "chrome.exe")),
    ("PROGRAMFILES", joinpath("BraveSoftware", "Brave-Browser", "Application", "brave.exe")),
    ("LOCALAPPDATA", joinpath("BraveSoftware", "Brave-Browser", "Application", "brave.exe")),
  )
  for (variable, suffix) in locations
    root = get(environment, variable, "")
    isempty(root) || push!(candidates, joinpath(root, suffix))
  end
  append!(candidates, ("msedge.exe", "chrome.exe", "brave.exe"))
  return candidates
end

# Geometry of the --app window: the configured size (webui.window_width,
# webui.window_height) and the position Stop Web UI saved at the last stop
# (nothing = the browser places the window). Set from the runtime's
# configuration file when the server starts; the default serves headless
# renders and start_webui.jl's open after the warm-up.
const _WEBUI_DEFAULT_WINDOW_GEOMETRY = (width = 1500, height = 950, x = nothing, y = nothing)
const _WEBUI_WINDOW_GEOMETRY = Ref{NamedTuple{(:width, :height, :x, :y),Tuple{Int,Int,Union{Nothing,Int},Union{Nothing,Int}}}}(_WEBUI_DEFAULT_WINDOW_GEOMETRY)

# The window geometry a configuration file holds; a file that cannot be
# loaded yields the default (the configuration pages report the error).
function _webui_window_geometry(config_file::AbstractString)
  isfile(config_file) || return _WEBUI_DEFAULT_WINDOW_GEOMETRY
  try
    webui = load_sparlectra_config(config_file; reload = true).webui
    return (width = webui.window_width, height = webui.window_height, x = webui.window_x, y = webui.window_y)
  catch err
    @debug "webui.window_* not read" config_file exception = err
    return _WEBUI_DEFAULT_WINDOW_GEOMETRY
  end
end

# Monitors of the desktop as (x, y, width, height) rectangles, for the check
# that a saved window position is still on a screen. Windows asks
# System.Windows.Forms.Screen through PowerShell, Linux xrandr (X11 and
# XWayland). nothing when the platform has no probe or the probe fails: the
# position is then used as saved, as before.
function _webui_monitor_rects(platform::Symbol = _webui_platform(); executable_lookup = Sys.which)::Union{Nothing,Vector{NTuple{4,Int}}}
  if platform == :windows
    exe = executable_lookup("powershell")
    exe === nothing && return nothing
    script = "Add-Type -AssemblyName System.Windows.Forms; [System.Windows.Forms.Screen]::AllScreens | ForEach-Object { \$b = \$_.Bounds; '{0} {1} {2} {3}' -f \$b.X, \$b.Y, \$b.Width, \$b.Height }"
    cmd, parse = `$(exe) -NoProfile -NonInteractive -Command $(script)`, _webui_parse_powershell_screens
  elseif platform == :linux
    exe = executable_lookup("xrandr")
    exe === nothing && return nothing
    cmd, parse = `$(exe) --listactivemonitors`, _webui_parse_xrandr_monitors
  else
    return nothing
  end
  out = try
    read(pipeline(cmd; stderr = devnull), String)
  catch err
    # the probe exits non-zero (no display, PowerShell policy) or cannot start
    (err isa ProcessFailedException || err isa Base.IOError) || rethrow()
    @debug "monitor probe failed, the saved window position is used as is" exception = err
    return nothing
  end
  rects = parse(out)
  return isempty(rects) ? nothing : rects
end

# "x y width height" per line, as the PowerShell probe prints the bounds
function _webui_parse_powershell_screens(out::AbstractString)::Vector{NTuple{4,Int}}
  rects = NTuple{4,Int}[]
  for line in eachline(IOBuffer(out))
    v = tryparse.(Int, split(strip(line)))
    (length(v) == 4 && all(!isnothing, v)) && push!(rects, (v[1], v[2], v[3], v[4]))
  end
  return rects
end

# xrandr --listactivemonitors: " 0: +*DP-1 2560/597x1440/336+0+0  DP-1"
function _webui_parse_xrandr_monitors(out::AbstractString)::Vector{NTuple{4,Int}}
  rects = NTuple{4,Int}[]
  for m in eachmatch(r"(\d+)/\d+x(\d+)/\d+\+(-?\d+)\+(-?\d+)", out)
    w, h, x, y = parse.(Int, m.captures)
    push!(rects, (x, y, w, h))
  end
  return rects
end

# The saved geometry without its position when the position is on no
# monitor (a monitor of the last session is gone): the browser then opens
# the window on the main monitor. The test point is a spot of the title bar
# (60 px right, 20 px down from the corner), so a window that hangs over a
# screen edge but can still be grabbed keeps its place. rects = nothing
# (unknown layout) keeps the position.
function _webui_visible_geometry(geometry, rects)
  (geometry.x === nothing || geometry.y === nothing || rects === nothing) && return geometry
  px, py = geometry.x + 60, geometry.y + 20
  any(r -> r[1] <= px < r[1] + r[3] && r[2] <= py < r[2] + r[4], rects) && return geometry
  @info "Web UI: the saved window position ($(geometry.x), $(geometry.y)) is on no connected monitor; the window opens on the main monitor"
  return (width = geometry.width, height = geometry.height, x = nothing, y = nothing)
end

# Browser profile of the app window, beside the runs (<state>/webui/browser).
# Set when the server starts; empty = no own profile (headless renders).
const _WEBUI_BROWSER_PROFILE_DIR = Ref{String}("")

# Chromium flags for the app window (Chromium 153, KDE, Wayland):
# - --window-size/--window-position act only in a NEW browser process; with
#   the user's Chromium already running the call is handed to it and both
#   flags are ignored. An own --user-data-dir makes the app window its own
#   process.
# - Under Wayland a window can neither read (screenX/Y always 0) nor set its
#   position; through XWayland (--ozone-platform=x11) both work.
# The position only when both coordinates are set (the browser places the
# window otherwise).
function _webui_window_arguments(geometry; profile_dir::AbstractString = _WEBUI_BROWSER_PROFILE_DIR[], platform::Symbol = _webui_platform(), environment = ENV)::Vector{String}
  arguments = ["--window-size=$(geometry.width),$(geometry.height)"]
  if geometry.x !== nothing && geometry.y !== nothing
    push!(arguments, "--window-position=$(geometry.x),$(geometry.y)")
  end
  if !isempty(profile_dir)
    append!(arguments, ["--user-data-dir=$(profile_dir)", "--no-first-run", "--no-default-browser-check"])
  end
  platform == :linux && !isempty(get(environment, "WAYLAND_DISPLAY", "")) && push!(arguments, "--ozone-platform=x11")
  return arguments
end

function _webui_app_window_command(url::String; geometry = _WEBUI_WINDOW_GEOMETRY[], profile_dir::AbstractString = _WEBUI_BROWSER_PROFILE_DIR[], platform::Symbol = _webui_platform(), executable_lookup = Sys.which, path_exists = ispath, environment = ENV)::Union{Cmd,Nothing}
  window = _webui_window_arguments(geometry; profile_dir, platform, environment)
  if platform == :macos
    applications = (
      "/Applications/Microsoft Edge.app",
      "/Applications/Google Chrome.app",
      "/Applications/Chromium.app",
      "/Applications/Brave Browser.app",
    )
    application = findfirst(path_exists, applications)
    application === nothing && return nothing
    return `open -na $(applications[application]) --args --app=$url $window`
  end

  candidates = platform == :windows ? _webui_windows_browser_candidates(environment) : String[
    "microsoft-edge",
    "microsoft-edge-stable",
    "google-chrome",
    "google-chrome-stable",
    "chromium",
    "chromium-browser",
    "brave-browser",
  ]
  executable = _webui_first_executable(candidates; executable_lookup, path_exists)
  executable === nothing && return nothing
  return `$executable --app=$url $window`
end

## Open the URL with whatever the SYSTEM has registered as the default
## browser. This is the fallback after the app-window attempt above, which
## only knows the Chromium family (Edge, Chrome, Chromium, Brave) because
## only those support the chromeless `--app=` window.
##
## Windows and macOS had NO fallback here at first: the function
## returned early unless the platform was Linux. A Windows 11 machine with
## Edge uninstalled and only Firefox therefore reached "manual_only", and
## the user had to type 127.0.0.1:8080 by hand. Every
## desktop platform has a system-wide "open this URL" mechanism; using it
## costs the app window but always finds the user's own browser.
function _webui_generic_open_command(url::String; platform::Symbol = _webui_platform(), executable_lookup = Sys.which)::Union{Tuple{Cmd,Symbol},Nothing}
  if platform == :windows
    # `start` is a cmd builtin, hence `cmd /c`. The empty "" is the window
    # TITLE argument: without it cmd takes the first quoted token as the
    # title and opens a console window instead of the URL.
    return (`cmd /c start "" $url`, :windows_start)
  end

  if platform == :macos
    open_cmd = executable_lookup("open")
    open_cmd === nothing || return (`$(String(open_cmd)) $url`, :macos_open)
    return nothing
  end

  platform == :linux || return nothing

  xdg_open = executable_lookup("xdg-open")
  xdg_open === nothing || return (`$(String(xdg_open)) $url`, :xdg_open)

  gio = executable_lookup("gio")
  gio === nothing || return (`$(String(gio)) open $url`, :gio_open)

  sensible_browser = executable_lookup("sensible-browser")
  sensible_browser === nothing || return (`$(String(sensible_browser)) $url`, :sensible_browser)

  return nothing
end

function _webui_browser_open_command(url::String; geometry = _WEBUI_WINDOW_GEOMETRY[], platform::Symbol = _webui_platform(), executable_lookup = Sys.which, path_exists = ispath, environment = ENV)::Union{Tuple{Cmd,Symbol},Nothing}
  app_command = _webui_app_window_command(url; geometry, platform, executable_lookup, path_exists, environment)
  app_command === nothing || return (app_command, :app_window)
  return _webui_generic_open_command(url; platform, executable_lookup)
end

function _webui_app_command(url::String; geometry = _WEBUI_WINDOW_GEOMETRY[], platform::Symbol = _webui_platform(), executable_lookup = Sys.which, path_exists = ispath, environment = ENV)::Union{Cmd,Nothing}
  selected = _webui_browser_open_command(url; geometry, platform, executable_lookup, path_exists, environment)
  selected === nothing && return nothing
  return selected[1]
end

# Probe whether the process holding host:port is a Sparlectra Web UI: fetch
# /powerflow and look for the page marker. Bounded by a timeout so a silent
# non-HTTP listener cannot hang the startup path; any failure means "not ours".
function _webui_port_holds_sparlectra(host_string::AbstractString, port::Integer; timeout_seconds::Real = 3.0)::Bool
  address = host_string == "localhost" ? "127.0.0.1" : String(host_string)
  sock = try
    Sockets.connect(address, UInt16(port))
  catch
    return false
  end
  try
    write(sock, "GET /powerflow HTTP/1.1\r\nHost: $(address):$(port)\r\nConnection: close\r\n\r\n")
    reader = @async try
      read(sock)
    catch
      UInt8[]
    end
    if timedwait(() -> istaskdone(reader), Float64(timeout_seconds)) === :ok
      return occursin("Sparlectra", String(fetch(reader)))
    end
    return false
  catch
    return false
  finally
    try
      close(sock)
    catch
    end
  end
end

function _webui_open_browser(url::String; geometry = _WEBUI_WINDOW_GEOMETRY[])
  selected = _webui_browser_open_command(url; geometry)
  if selected === nothing
    @info "Selected Web UI browser-opening strategy" strategy = "manual_only" url
    @warn "Could not find an app-capable browser; open the Web UI URL manually" url
    return nothing
  end
  command, strategy = selected
  @info "Selected Web UI browser-opening strategy" strategy = String(strategy) url
  try
    return run(command; wait = false)
  catch err
    @warn "Could not open the Web UI app window" url exception = (err, catch_backtrace())
  end
  return nothing
end

function _webui_record_heartbeat!(runtime::_SparlectraWebUIRuntime)
  lock(runtime.lock) do
    runtime.heartbeat_received = true
    runtime.last_heartbeat = time()
  end
  return nothing
end

function _webui_begin_request!(runtime::_SparlectraWebUIRuntime)
  lock(runtime.lock) do
    runtime.active_requests += 1
  end
  return nothing
end

function _webui_finish_request!(runtime::_SparlectraWebUIRuntime)
  lock(runtime.lock) do
    runtime.active_requests -= 1
    runtime.heartbeat_received && (runtime.last_heartbeat = time())
  end
  return nothing
end

function _webui_shutdown_reason_text(reason::Union{Symbol,Nothing})::String
  reason === :explicit_shutdown && return " by explicit shutdown"
  reason === :browser_window_close && return " by browser window close"
  reason === :ctrl_c && return " by Ctrl+C"
  reason === :server_closed && return " by server close"
  reason === :process_exit && return " by process exit"
  reason === :hard_reset && return " after hard reset"
  reason === :update_install && return " to install an update"
  return ""
end

function _webui_lifecycle_println(runtime::_SparlectraWebUIRuntime, parts...)
  println(runtime.lifecycle_io, parts...)
  flush(runtime.lifecycle_io)
  return nothing
end

function _webui_startup_log(io::IO, event::AbstractString; operation_log::Union{Nothing,AbstractString} = nothing, fields...)
  _ = io
  operation_log === nothing || record_webui_operation!(operation_log, event; route = "/powerflow", method = "START", user_action = false, fields...)
  return nothing
end

function _webui_startup_failure!(io::IO, err, bt; operation_log::Union{Nothing,AbstractString} = nothing, phase::AbstractString = "startup")
  message = sprint(showerror, err)
  _webui_startup_log(io, "webui_start_failed"; operation_log, status = "failed", phase, message)
  showerror(io, err, bt)
  println(io)
  flush(io)
  return nothing
end

function _webui_request_shutdown!(runtime::_SparlectraWebUIRuntime; reason::Union{Symbol,Nothing} = nothing)
  listener = lock(runtime.lock) do
    if runtime.shutdown_reason === nothing && reason !== nothing
      runtime.shutdown_reason = reason
    end
    runtime.listener
  end
  listener === nothing || (isopen(listener) && close(listener))
  return nothing
end

# Window geometry a Stop Web UI click sends: the outer size and the screen
# position of the app window, plus the hidden flag of the page. A minimized
# window is not saved (document.hidden; Chromium on Windows also parks a
# minimized window at -32000,-32000), nor are values no screen can show.
# The size must be sane too: 200 px up to 16000 px (an 8K wall), a position
# within +-16000 px (negative is a monitor left of or above the primary one).
const _WEBUI_WINDOW_SIZE_RANGE = 200:16000
const _WEBUI_WINDOW_POSITION_RANGE = -16000:16000

function _webui_window_geometry_from_form(form::AbstractDict)
  field(name) = strip(String(get(form, name, "")))
  any(isempty(field(name)) for name in ("window_width", "window_height", "window_x", "window_y")) && return (status = "skipped", reason = "no_geometry")
  field("window_hidden") == "1" && return (status = "skipped", reason = "window_minimized")
  parsed = Dict{String,Int}()
  for name in ("window_width", "window_height", "window_x", "window_y")
    value = tryparse(Int, field(name))
    value === nothing && return (status = "skipped", reason = "not_a_number", field = name, value = field(name))
    parsed[name] = value
  end
  for name in ("window_width", "window_height")
    parsed[name] in _WEBUI_WINDOW_SIZE_RANGE || return (status = "skipped", reason = "size_out_of_range", field = name, value = parsed[name])
  end
  for name in ("window_x", "window_y")
    parsed[name] in _WEBUI_WINDOW_POSITION_RANGE || return (status = "skipped", reason = "position_out_of_range", field = name, value = parsed[name])
  end
  return (status = "ok", reason = "", width = parsed["window_width"], height = parsed["window_height"], x = parsed["window_x"], y = parsed["window_y"])
end

"""
    _webui_save_window_geometry!(config_file, form) -> NamedTuple

Write the app window geometry a Stop Web UI click sends (`window_width`,
`window_height`, `window_x`, `window_y`, `window_hidden`) into
`webui.window_*` of `config_file`, so the next start opens the window
where it was. Returns `status` (`saved`, `skipped`, `failed`) and a
`reason`; the four keys count as user keys afterwards. Nothing is written
for a minimized window, for values outside the plausible ranges, for a
missing file or for the packaged template.
"""
function _webui_save_window_geometry!(config_file::AbstractString, form::AbstractDict)
  geometry = _webui_window_geometry_from_form(form)
  geometry.status == "ok" || return geometry
  isfile(config_file) || return (status = "skipped", reason = "config_file_missing")
  _webui_is_packaged_template(config_file) && return (status = "skipped", reason = "packaged_template")
  updates = Dict{String,Any}("webui" => Dict{String,Any}("window_width" => geometry.width, "window_height" => geometry.height, "window_x" => geometry.x, "window_y" => geometry.y))
  try
    _write_yaml_file(config_file, _merge_config_overrides(load_yaml_dict(config_file), updates))
    _webui_record_user_keys!(config_file, ("webui.window_width", "webui.window_height", "webui.window_x", "webui.window_y"))
  catch err
    return (status = "failed", reason = sprint(showerror, err))
  end
  return (status = "saved", reason = "", width = geometry.width, height = geometry.height, x = geometry.x, y = geometry.y)
end


# Default values that changed between releases: a provisioned file that
# still carries the old default never had that key touched by the user and
# follows the new one. Read only when no template copy exists yet (a file
# provisioned before the copy was introduced); afterwards the copy decides.
const _WEBUI_DEFAULT_MIGRATIONS = [("power_flow.linear_solver", "umfpack", "umfpack_reuse"), ("state_estimation.report_residual_correlation", false, true), ("state_estimation.update_shunts", false, true)]

# One-time resets (release, key, value): unlike a migration, a reset sets the
# key whatever it holds, a value the user saved included, so every
# installation starts the release from the same state (0.32.0: the CSV
# format is `auto` everywhere, a user who wants another format sets it
# again). Each reset applies once per configuration file and is recorded
# in `<file>.resets.txt`; a value the user sets afterwards stays.
const _WEBUI_ONE_TIME_RESETS = [("0.32.0", "output.csv_format", "auto")]

# Keys this version no longer reads: removed from the provisioned file
# whatever they hold, a value the user saved included, because the loader
# warns about an unknown key on every run (power_flow.qlimits.guard.
# violation_threshold_pu gave way to violation_threshold_pct). Template
# follow-up and default migrations never remove a key, so a key the
# template dropped stays in an old copy until it is listed here.
const _WEBUI_REMOVED_KEYS = ["power_flow.qlimits.guard.violation_threshold_pu"]

"""
    _webui_follow_template_defaults!(configuration) -> Vector{String}

The Web UI's provisioned configuration file started as a copy of the
package template, and a later release may change a template default. This
keeps the copy honest: next to the file lies `configuration.template.yaml`,
the template the copy was last aligned with; every key whose value still
equals that old template value and whose new template value differs takes
the new value, every other key is the user's and stays. Two things mark a
key as the user's: a value that differs from the old template (the user
changed it), and an entry in `<file>.user-keys.txt`, where every save the
Web UI makes to this file records its keys (settings save, notice
dismiss, configuration editor), so a value the user deliberately set to
the old default is kept as well. A value typed into the file by hand
outside the Web UI and equal to the old default cannot be told apart and
follows. Keys the template gained are added. The template copy is then
replaced by the current template. Without a copy (a file provisioned
before this existed) only the known default migrations apply, under the
same user-key rule. Every one-time reset of `_WEBUI_ONE_TIME_RESETS`
not yet recorded in `<file>.resets.txt` sets its key regardless of the
value or the user-key record, and is recorded, so it never applies twice.
Last, every key of `_WEBUI_REMOVED_KEYS` the file still holds is removed
(entry with `new = nothing`). Returns one `(key, old, new)` entry per
changed key;
a change writes a backup `<file>.template-follow.bak` first, and the
caller reports the entries at start.
"""
function _webui_follow_template_defaults!(configuration::AbstractString)::Vector{NamedTuple{(:key, :old, :new),Tuple{String,Any,Any}}}
  template_copy = joinpath(dirname(configuration), "configuration.template.yaml")
  changed = NamedTuple{(:key, :old, :new),Tuple{String,Any,Any}}[]
  user = try
    load_yaml_dict(configuration)
  catch
    return changed   # an unreadable file is the configuration check's business, not this one
  end
  user_keys = _webui_user_keys(configuration)
  current = load_yaml_dict(DEFAULT_SPARLECTRA_CONFIG_PATH)
  user_flat = _flatten_config_values!(Dict{String,Any}(), user, "")
  new_flat = _flatten_config_values!(Dict{String,Any}(), current, "")
  if isfile(template_copy)
    old_flat = try
      _flatten_config_values!(Dict{String,Any}(), load_yaml_dict(template_copy), "")
    catch
      Dict{String,Any}()
    end
    for (key, new_value) in new_flat
      old_value = get(old_flat, key, nothing)
      old_value === nothing && continue
      haskey(user_flat, key) || continue
      key in user_keys && continue
      (user_flat[key] == old_value && new_value != old_value) || continue
      _dotted_config_set!(user, key, new_value)
      push!(changed, (key = key, old = old_value, new = new_value))
    end
  else
    for (key, old_default, new_default) in _WEBUI_DEFAULT_MIGRATIONS
      key in user_keys && continue
      get(user_flat, key, nothing) == old_default || continue
      _dotted_config_set!(user, key, new_default)
      push!(changed, (key = key, old = old_default, new = new_default))
    end
  end
  for (key, new_value) in new_flat
    haskey(user_flat, key) && continue
    _dotted_config_set!(user, key, new_value)
    push!(changed, (key = key, old = nothing, new = new_value))
  end
  applied_resets = _webui_applied_resets(configuration)
  new_resets = String[]
  for (release, key, value) in _WEBUI_ONE_TIME_RESETS
    reset_id = string(release, " ", key)
    reset_id in applied_resets && continue
    push!(new_resets, reset_id)
    # read from `user`, not `user_flat`: the template follow above may have
    # moved the key already, and the report must not name it twice
    old_value = _dotted_config_value(user, key)
    old_value == value && continue
    _dotted_config_set!(user, key, value)
    filter!(c -> c.key != key, changed)
    push!(changed, (key = key, old = old_value, new = value))
  end
  for key in _WEBUI_REMOVED_KEYS
    old_value = _dotted_config_value(user, key)
    old_value === nothing && continue
    _dotted_config_delete!(user, key)
    push!(changed, (key = key, old = old_value, new = nothing))
  end
  if !isempty(changed)
    cp(configuration, string(configuration, ".template-follow.bak"); force = true)
    _write_yaml_file(configuration, user)
    sort!(changed; by = c -> c.key)
  end
  # recorded after the file is written: a crash before leaves the reset due
  isempty(new_resets) || _webui_record_resets!(configuration, new_resets)
  isfile(template_copy) && read(template_copy, String) == read(DEFAULT_SPARLECTRA_CONFIG_PATH, String) || cp(DEFAULT_SPARLECTRA_CONFIG_PATH, template_copy; force = true)
  return changed
end

"""
    _webui_user_keys_path(config_file) -> String

The record of the dotted keys the Web UI itself wrote into a configuration
file: `<file>.user-keys.txt`, one key per line. The template follow-up at
start never touches a recorded key (see `_webui_follow_template_defaults!`).
"""
_webui_user_keys_path(config_file::AbstractString) = string(config_file, ".user-keys.txt")

function _webui_user_keys(config_file::AbstractString)::Set{String}
  path = _webui_user_keys_path(config_file)
  isfile(path) || return Set{String}()
  return Set{String}(strip(l) for l in readlines(path) if !isempty(strip(l)))
end

"""
    _webui_record_user_keys!(config_file, keys)

Add dotted keys to the user-key record of `config_file`. Called by every
Web UI path that writes the file; a recorded key is the user's from then
on, whatever value it holds.
"""
function _webui_record_user_keys!(config_file::AbstractString, keys)
  merged = union(_webui_user_keys(config_file), Set{String}(String(k) for k in keys))
  isempty(merged) && return nothing
  write(_webui_user_keys_path(config_file), join(sort!(collect(merged)), "\n") * "\n")
  return nothing
end

# The one-time resets already applied to a configuration file:
# `<file>.resets.txt`, one "<release> <key>" per line (see
# `_WEBUI_ONE_TIME_RESETS`). A missing file means none applied yet.
_webui_resets_path(config_file::AbstractString) = string(config_file, ".resets.txt")

function _webui_applied_resets(config_file::AbstractString)::Set{String}
  path = _webui_resets_path(config_file)
  isfile(path) || return Set{String}()
  return Set{String}(strip(l) for l in readlines(path) if !isempty(strip(l)))
end

function _webui_record_resets!(config_file::AbstractString, reset_ids)
  merged = union(_webui_applied_resets(config_file), Set{String}(String(r) for r in reset_ids))
  write(_webui_resets_path(config_file), join(sort!(collect(merged)), "\n") * "\n")
  return nothing
end

function _provision_webui_runtime!(root::AbstractString, config_file::Union{Nothing,AbstractString})
  configuration = config_file === nothing ? default_webui_config_path(root) : abspath(config_file)
  case_directory = default_webui_case_cache_dir(root)
  operation_log = default_webui_operation_log_path(root)
  mkpath.(unique((abspath(root), dirname(configuration), case_directory, dirname(operation_log))))
  config_file === nothing && !isfile(configuration) && cp(DEFAULT_SPARLECTRA_CONFIG_PATH, configuration)
  isfile(configuration) || throw(ArgumentError("Web UI configuration file not found: $(configuration)"))
  # the provisioned copy follows the template where the user never changed
  # a value; a user setting stays (see _webui_follow_template_defaults!)
  template_followed = config_file === nothing ? _webui_follow_template_defaults!(configuration) : NamedTuple{(:key, :old, :new),Tuple{String,Any,Any}}[]
  for warmup_name in ("warmup_case3.jl", "warmup_case14.jl", "warmup_case118.jl")
    source = joinpath(_WEBUI_PACKAGE_ROOT, "data", "webui", warmup_name)
    isfile(source) || continue
    destination = joinpath(case_directory, basename(source))
    _webui_stage_shipped_file!(dst -> cp(source, dst), () -> "", destination)
  end
  return (config_file = configuration, case_directory, operation_log, template_followed)
end

function _webui_validate_startup_config(configuration::AbstractString)
  try
    load_sparlectra_config(configuration; reload = true)
    return nothing
  catch err
    return "Configuration error in $(configuration): $(sprint(showerror, err))"
  end
end

"""
    start_sparlectra_webui(; host=nothing, port=nothing,
                            remote=false,
                            output_root=nothing,
                            config_file=DEFAULT_SPARLECTRA_CONFIG_PATH,
                            open_browser=false,
                            shutdown_on_browser_close=false) -> Union{Nothing,SparlectraWebUIServer}

Start the PowerFlow interface and load its persistent run registry before
accepting requests. The returned handle can be stopped with
`close(server)` or the browser's **Stop Web UI** button.

Without `remote` the server listens on a loopback host (`host`, default
`127.0.0.1`) and `port` (default 8080). `remote = true` starts the remote
mode for use from another machine: no browser opens on the host
(`open_browser` is ignored), the browser-close shutdown stays off, and the
configuration file decides how the server is reached. `webui.remote_mode =
ssh` (default) keeps it on `127.0.0.1` for an SSH tunnel; `direct` binds
`webui.remote_bind_address` and accepts a request only with the access token
(`webui.remote_access_token`, generated at start when empty, printed on the
console). With `webui.remote_ssh_require_token` the SSH mode asks for the
token too. Both remote modes listen on `webui.remote_port`; explicit `host` and
`port` keywords win. The connection lines are printed at start and shown in
the Info menu, see `webui_connection_info`.

When the requested port is already held by another **Sparlectra** Web UI
(probed via its `/powerflow` page), no error is raised: the running
instance is opened in the browser (with `open_browser = true`) and `nothing`
is returned: stop that instance first to actually restart. A foreign process
on the port still raises the explicit `ArgumentError`, as do a host that is
not loopback outside the direct mode and an invalid port. Browser-process
lifetime is not used for automatic shutdown by default because common browsers
may return a short-lived launcher process instead of a reliably owned window.
"""
function start_sparlectra_webui(; host::Union{Nothing,AbstractString} = nothing, port::Union{Nothing,Integer} = nothing, remote::Bool = false, output_root::Union{Nothing,AbstractString} = nothing, config_file::Union{Nothing,AbstractString} = nothing, open_browser::Bool = false, shutdown_on_browser_close::Bool = false, auto_shutdown_on_browser_close::Union{Nothing,Bool} = nothing, browser_heartbeat_timeout_seconds::Real = 15.0, _test_runner = start_powerflow_run, _lifecycle_io::IO = stdout, _browser_opener = _webui_open_browser, _refresh_shipped_cases::Bool = true)::Union{Nothing,SparlectraWebUIServer}
  # a local start is checked before anything is provisioned; the remote
  # modes need the configuration file and are checked after provisioning
  if !remote
    try
      _webui_resolve_connection(nothing; remote = false, host, port = nothing, hostname = "")
    catch err
      err isa ArgumentError || rethrow()
      _webui_startup_failure!(_lifecycle_io, err, catch_backtrace(); phase = "validate_arguments")
      rethrow()
    end
  end
  port === nothing || 1 <= port <= 65535 || (err = ArgumentError("Web UI port must be between 1 and 65535."); _webui_startup_failure!(_lifecycle_io, err, catch_backtrace(); phase = "validate_arguments"); throw(err))
  # the remote mode is used from another machine: no window on the host, and
  # the server runs until it is stopped, never on a browser close
  open_browser = open_browser && !remote
  timeout = Float64(browser_heartbeat_timeout_seconds)
  isfinite(timeout) && timeout > 0 || (err = ArgumentError("Browser heartbeat timeout must be a positive finite number."); _webui_startup_failure!(_lifecycle_io, err, catch_backtrace(); phase = "validate_arguments"); throw(err))
  root = abspath(output_root === nothing ? default_webui_output_root() : String(output_root))
  paths = nothing
  try
    paths = _provision_webui_runtime!(root, config_file)
  catch err
    wrapped = ArgumentError("Could not create Web UI output directory $(root): $(sprint(showerror, err))")
    _webui_startup_failure!(_lifecycle_io, wrapped, catch_backtrace(); phase = "provision_runtime")
    throw(wrapped)
  end
  # the app window opens with the size and position of the last stop, in its
  # own browser profile (see _webui_window_arguments)
  # a position on a monitor that is gone is dropped (_webui_visible_geometry);
  # the monitors are probed only when a position was saved
  saved = _webui_window_geometry(paths.config_file)
  _WEBUI_WINDOW_GEOMETRY[] = saved.x === nothing ? saved : _webui_visible_geometry(saved, _webui_monitor_rects())
  _WEBUI_BROWSER_PROFILE_DIR[] = joinpath(dirname(root), "browser")
  # Prune once at startup so normal requests keep append-only operation logging
  # unless a size safety cap is reached later. The retention comes from the
  # configuration (webui.operation_log_retention_days, default 10 days); the
  # environment variable still wins for headless runs that read no file.
  #
  # EVERY known operation log is pruned, not only the runtime's: a caller that
  # passes an output root directly (a service or API call without a Web UI
  # runtime) writes a second log next to the runs, and that one used to age
  # without limit - the oldest entry found in the wild was two months old.
  try
    configured_days = try
      load_sparlectra_config(paths.config_file; reload = true).webui.operation_log_retention_days
    catch
      nothing   # a broken configuration must not stop the pruning
    end
    options = _webui_operation_log_options(; retention_days = configured_days)
    for log_path in unique((paths.operation_log, webui_operation_log_path(root)))
      isfile(log_path) && _prune_webui_operation_log!(log_path; options...)
    end
  catch err
    @warn "Could not prune Web UI operation log during startup" exception = (err, catch_backtrace())
  end
  config_error = _webui_validate_startup_config(paths.config_file)
  # a broken configuration file starts a remote mode as ssh: the safe mode,
  # nothing is exposed to the network (the error is shown on every page)
  remote && config_error !== nothing && @warn "Remote mode: the configuration file cannot be loaded, so the SSH tunnel mode is used" config_error
  connection = try
    _webui_resolve_connection(remote && config_error === nothing ? load_sparlectra_config(paths.config_file; reload = true).webui : WebUIConfig(); remote, host, port)
  catch err
    err isa ArgumentError || rethrow()
    _webui_startup_failure!(_lifecycle_io, err, catch_backtrace(); operation_log = paths.operation_log, phase = "validate_arguments")
    rethrow()
  end
  host_string = connection.bind_address
  port = connection.port
  _webui_startup_log(_lifecycle_io, "webui_start_requested"; operation_log = paths.operation_log, host = host_string, port = Int(port), mode = string(connection.mode))
  _webui_startup_log(_lifecycle_io, "webui_config_loaded"; operation_log = paths.operation_log, status = config_error === nothing ? "loaded" : "error_visible", config_file = paths.config_file, message = config_error)
  recovery = refresh_powerflow_run_registry!(root)
  _webui_startup_log(_lifecycle_io, "webui_routes_registered"; operation_log = paths.operation_log, status = "registered")
  record_webui_operation!(paths.operation_log, "webui_start"; route = "/powerflow", method = "START", status = "started", user_action = false, output_root = root, config_file = paths.config_file, case_cache_dir = paths.case_directory, operation_log = paths.operation_log)
  for result in get(recovery, "stale_recovered_runs", SparlectraApiResult[])
    record_webui_operation!(paths.operation_log, "webui_stale_active_run_recovered"; route = "/powerflow", method = "START", status = "interrupted_unknown", user_action = false, run_id = result.run_id, last_known_phase = get(result.metadata, "last_phase", nothing))
  end
  address = host_string == "localhost" ? ip"127.0.0.1" : parse(Sockets.IPAddr, host_string)
  # a wildcard bind is probed through the loopback address of its family
  probe_host = host_string == "0.0.0.0" ? "127.0.0.1" : host_string == "::" ? "::1" : host_string
  listener = try
    Sockets.listen(address, UInt16(port))
  catch err
    if err isa Base.IOError && err.code == Base.UV_EADDRINUSE
      # The raw libuv IOError ("listen: address already in use (EADDRINUSE)")
      # gives no hint about *why*. The most common cause is a Sparlectra Web
      # UI already running (an earlier start in this session, or another
      # Julia process), probe for it and, instead of aborting, hand the
      # user the running instance.
      if _webui_port_holds_sparlectra(probe_host, port)
        url = "http://$(probe_host == "localhost" ? "127.0.0.1" : _webui_url_host(probe_host)):$(Int(port))/powerflow"
        @info "Sparlectra Web UI is already running at $(url), opening it instead of starting a second instance. To restart it, stop the running server first (close(server), the Stop Web UI button, or end its Julia process)."
        _webui_startup_log(_lifecycle_io, "webui_existing_instance_opened"; operation_log = paths.operation_log, status = "reused", host = host_string, port = Int(port))
        open_browser && _browser_opener(url)
        return nothing
      end
      wrapped = ArgumentError("Cannot start Sparlectra Web UI: $(host_string):$(port) is already in use by a non-Sparlectra process. Stop that process, or pass a different port=... to start_sparlectra_webui.")
      _webui_startup_failure!(_lifecycle_io, wrapped, catch_backtrace(); operation_log = paths.operation_log, phase = "bind")
      throw(wrapped)
    end
    _webui_startup_failure!(_lifecycle_io, err, catch_backtrace(); operation_log = paths.operation_log, phase = "bind")
    rethrow()
  end
  _webui_startup_log(_lifecycle_io, "webui_server_bound"; operation_log = paths.operation_log, status = "bound", host = host_string, port = Int(port))
  # Copies of shipped case files that still hold an earlier version follow
  # the package (a rebuilt demo case reaches an existing case directory);
  # copies the user changed stay. Only the instance that holds the port does
  # this; it runs after the bind because a second start that only opens the
  # running instance is recognized by the failing bind. The expected
  # failures are a case directory that cannot be read or written
  # (IOError, SystemError), a second instance working on the same files
  # (ArgumentError from mv or cp) and a damaged hash list: none of them may
  # stop the start, each is named in the log. Any other error closes the
  # port again and is reported as a failed start.
  refreshed = NamedTuple{(:file, :kept_as),Tuple{String,String}}[]
  if _refresh_shipped_cases
    try
      refreshed = _webui_refresh_shipped_copies!(_webui_application_root(), paths.case_directory, paths.operation_log)
    catch err
      if _webui_expected_copy_failure(err) || err isa _WebUIShippedHashesDamaged
        @warn "Could not refresh the shipped case files in $(paths.case_directory)" exception = err
        record_webui_operation!(paths.operation_log, "shipped_case_refresh_failed"; route = "/powerflow", method = "START", status = "failed", user_action = false, message = sprint(showerror, err))
      else
        close(listener)
        _webui_startup_failure!(_lifecycle_io, err, catch_backtrace(); operation_log = paths.operation_log, phase = "refresh_shipped_cases")
        rethrow()
      end
    end
  end
  effective_shutdown_on_browser_close = !remote && (auto_shutdown_on_browser_close === nothing ? shutdown_on_browser_close : Bool(auto_shutdown_on_browser_close))
  runtime = _SparlectraWebUIRuntime(listener, paths.case_directory, paths.config_file, paths.operation_log, config_error, _test_runner, effective_shutdown_on_browser_close, false, 0.0, 0, nothing, _lifecycle_io, ReentrantLock(), connection)
  task = @async begin
    try
      while isopen(listener)
        try
          socket = accept(listener)
          @async _webui_serve_client(socket, root, runtime)
        catch err
          isopen(listener) && @error "Sparlectra Web UI accept loop failed" exception = (err, catch_backtrace())
        end
      end
    finally
      reason = lock(runtime.lock) do
        runtime.shutdown_reason
      end
      # running jobs are aborted and awaited before the process can exit
      # (native factorizations in use by worker threads, see
      # _webui_abort_active_jobs_and_wait!)
      stopped_jobs = _webui_abort_active_jobs_and_wait!()
      if stopped_jobs.active > 0
        record_webui_operation!(runtime.operation_log, "webui_stop_aborted_runs"; route = "/powerflow", method = "STOP", status = stopped_jobs.still_running == 0 ? "aborted" : "timeout", user_action = false, active_runs = stopped_jobs.active, still_running = stopped_jobs.still_running)
        _webui_lifecycle_println(runtime, "Sparlectra Web UI: $(stopped_jobs.active) running run(s) aborted before stopping$(stopped_jobs.still_running > 0 ? ", $(stopped_jobs.still_running) still running at the 30 s limit" : "").")
      end
      record_webui_operation!(runtime.operation_log, "webui_stopped"; route = "/powerflow", method = "STOP", status = "stopped", user_action = false, reason = string(something(reason, :process_exit)))
      _webui_lifecycle_println(runtime, "Sparlectra Web UI stopped$(_webui_shutdown_reason_text(reason)).")
    end
  end
  # the direct mode names the address another machine opens (the host name
  # for a wildcard bind); local and SSH mode the loopback address
  url = connection.mode === :direct ? _webui_connection_info(connection).url : "http://$(_webui_url_host(host_string)):$(port)/powerflow"
  # Pre-warm the case-selector scan in the background: the first form render
  # otherwise pays the content classification of the whole case directory
  # (large CGMES ZIPs make that seconds). The memo cache in forms.jl keeps
  # every later render fast; failures stay silent, startup must not depend
  # on the cache directory being readable.
  @async try
    # short delay so the cooperative scheduler returns control to the
    # startup path first: the server banner and the browser open within a
    # couple of seconds, and the one-time scan then runs in the background
    # (or inside the first form request, whichever comes first; the memo
    # lock shares the per-file results between the two)
    sleep(1.0)
    _webui_casefile_options_in_directory(paths.case_directory)
    _webui_for002_reference_options_in_directory(paths.case_directory)
  catch
  end
  browser_monitor_task = nothing
  if open_browser
    browser_process = _browser_opener(url)
    if browser_process !== nothing && effective_shutdown_on_browser_close
      record_webui_operation!(paths.operation_log, "browser_close_monitor_skipped"; route = "/powerflow", method = "START", status = "skipped", user_action = false, reason = "not_reliable_on_this_platform")
    end
  end
  server = SparlectraWebUIServer(listener, task, url, runtime, browser_monitor_task)
  record_webui_operation!(paths.operation_log, "webui_started"; route = "/powerflow", method = "START", status = "started", user_action = false, output_root = root, config_file = paths.config_file, case_cache_dir = paths.case_directory, operation_log = paths.operation_log, mode = string(connection.mode), host = host_string, port = Int(port))
  _webui_lifecycle_println(runtime, "Sparlectra Web UI is available at ", url)
  for line in _webui_connection_lines(connection)
    _webui_lifecycle_println(runtime, line)
  end
  connection.mode === :direct && @warn "Sparlectra Web UI direct mode: the server listens on $(host_string):$(port) and the traffic is not encrypted (plain HTTP). Runs, case files and Stop Web UI are reachable for everyone who has the access token; use this mode only in a network you trust, or use the SSH tunnel mode (webui.remote_mode: ssh)."
  _webui_lifecycle_println(runtime, "Stop: use Stop Web UI in the browser, close(server), or Ctrl+C here.")
  _webui_lifecycle_println(runtime, "Operation log: ", paths.operation_log)
  for r in refreshed
    _webui_lifecycle_println(runtime, "Shipped case file updated: ", r.file, " (earlier copy kept as ", r.kept_as, ")")
  end
  # every key the template follow-up changed is named here, the backup alone
  # tells nobody that something moved
  if !isempty(paths.template_followed)
    for c in paths.template_followed
      if c.new === nothing
        _webui_lifecycle_println(runtime, "Configuration key removed (no longer read): ", c.key, ": ", string(c.old))
      else
        _webui_lifecycle_println(runtime, "Configuration follows the template: ", c.key, ": ", c.old === nothing ? "unset" : string(c.old), " -> ", string(c.new))
      end
    end
    _webui_lifecycle_println(runtime, "Configuration backup: ", string(paths.config_file, ".template-follow.bak"))
    record_webui_operation!(paths.operation_log, "configuration_template_followed"; route = "/powerflow", method = "START", status = "changed", user_action = false, config_file = paths.config_file, keys = join((c.key for c in paths.template_followed), ","))
  end
  @info "Sparlectra Web UI started" url output_root = abspath(root)
  return server
end

function _wait_sparlectra_webui(server::SparlectraWebUIServer; wait_for_task = wait)::Bool
  interrupted = false
  try
    wait_for_task(server.task)
  catch err
    err isa InterruptException || rethrow()
    interrupted = true
  finally
    _webui_request_shutdown!(server.runtime; reason = interrupted ? :ctrl_c : :server_closed)
  end
  return interrupted
end

function Base.close(server::SparlectraWebUIServer)
  _webui_request_shutdown!(server.runtime; reason = :server_closed)
  return nothing
end
