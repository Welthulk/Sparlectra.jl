# Copyright 2023–2026 Udo Schmitz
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

# file: test/test_repository_hygiene.jl
# purpose: scans tracked source, docs and test files for forbidden
#          terminology tokens and fails with a bounded hit report; also
#          asserts that every src/ Julia file is listed on exactly one
#          reference page or on the explicit exclusion list below
using Test
using Unicode
import SHA

const _HYGIENE_ROOTS = ("docs/src", "src", "test")
const _HYGIENE_EXCLUDED_PARTS = Set(["docs/build", "results", "coverage", ".git", ".julia", "node_modules"])
const _HYGIENE_EXTENSIONS = Set([".jl", ".md", ".toml", ".yaml", ".yml", ".json"])

function _repository_root()
    return normpath(joinpath(@__DIR__, ".."))
end

function _is_hygiene_excluded(rel::AbstractString)::Bool
    rel_norm = replace(rel, '\\' => '/')
    for part in _HYGIENE_EXCLUDED_PARTS
        rel_norm == part && return true
        startswith(rel_norm, part * "/") && return true
    end
    occursin(r"(^|/)(tmp|temp|\.tmp)(/|$)"i, rel_norm) && return true
    return false
end

function _tracked_hygiene_files(repo::AbstractString)::Vector{String}
    files = String[]
    git_dir = joinpath(repo, ".git")
    if isdir(git_dir)
        out = read(`git -C $repo ls-files`, String)
        append!(files, split(chomp(out), '\n'))
    else
        for root in _HYGIENE_ROOTS
            absroot = joinpath(repo, root)
            isdir(absroot) || continue
            for (dir, _, names) in walkdir(absroot)
                for name in names
                    push!(files, relpath(joinpath(dir, name), repo))
                end
            end
        end
    end
    return sort!(unique(filter(files) do rel
        rel = replace(rel, '\\' => '/')
        any(root -> rel == root || startswith(rel, root * "/"), _HYGIENE_ROOTS) || return false
        _is_hygiene_excluded(rel) && return false
        lowercase(splitext(rel)[2]) in _HYGIENE_EXTENSIONS
    end))
end

function _hygiene_normalize(value::AbstractString)::String
    return lowercase(Unicode.normalize(String(value), :NFC))
end

# A name that must not appear in the repository, stored only as SHA-256 of
# its normalized spellings so this file does not carry it either. Every
# window of 7 or 8 characters that starts with "sch" is hashed and compared.
const _HYGIENE_FORBIDDEN_SHA256 = Set([
    "f894e2aef608cf5635b2559c69844e9ee620a270e0df1ae9a25f6017416b7d9a",
    "2c43dcd8d59a7558af96a78da634bfb2dbd93fef82124b7109a7a48d73f8fa5c",
    "9bf59152a9eaa11a7b5fe14456b279a33fdf0b1277e8b190de15622242d09f20",
])

function _hygiene_forbidden_hit(text::AbstractString)::Bool
    chars = collect(text)
    n = length(chars)
    for i in 1:(n - 6)
        (chars[i] == 's' && chars[i + 1] == 'c' && chars[i + 2] == 'h') || continue
        for len in (7, 8)
            i + len - 1 <= n || continue
            bytes2hex(SHA.sha256(String(chars[i:(i + len - 1)]))) in _HYGIENE_FORBIDDEN_SHA256 && return true
        end
    end
    return false
end

function _bounded_hygiene_failure(hits::Vector{String}; limit::Int=20)::String
    shown = first(hits, min(limit, length(hits)))
    lines = ["repository hygiene found $(length(hits)) forbidden terminology hit(s):"]
    append!(lines, shown)
    extra = length(hits) - length(shown)
    extra > 0 && push!(lines, "... $(extra) additional hits omitted")
    msg = join(lines, '\n')
    return sizeof(msg) > 16 * 1024 ? String(take!(IOBuffer(codeunits(msg)[1:(16*1024)]))) : msg
end

# Source files that deliberately appear on no reference page. The files of
# SparlectraApp (own repository since 2.0.0) are checked by its own suite
# against the same pages.
const _REFERENCE_PAGE_EXCLUDED_SRC = Set([
    "src/build/precompile.jl",
    "src/moved_names.jl",  # the table of names that left in 2.0.0, behind the UndefVarError hint
    "lib/SparlectraAdapters/src/precompile.jl",
])

# Collect every src/ file named in a reference page Pages list, mapped to the
# pages naming it. A page lists each file twice (Public API and Internals
# blocks share one Pages list), so pages are deduplicated per file. The
# @autodocs blocks of SparlectraApp (Modules = [SparlectraApp]) name files of
# that repository and are left to its suite.
function _reference_page_src_entries(repo::AbstractString)::Dict{String,Vector{String}}
    docsdir = joinpath(repo, "docs", "src")
    out = Dict{String,Vector{String}}()
    for name in sort!(filter(n -> startswith(n, "reference_") && endswith(n, ".md"), readdir(docsdir)))
        # CRLF-normalized: on a Windows checkout with autocrlf the page ends its
        # lines with "\r\n", and `$` in multiline mode does not match before the
        # "\r"; every Pages entry then went unseen and every tracked file was
        # reported as "on no reference page"
        text = replace(read(joinpath(docsdir, name), String), "\r\n" => "\n")
        text = replace(text, r"```@autodocs\nModules\s*=\s*\[SparlectraApp\].*?```"s => "")
        for m in eachmatch(r"^\s*\"((?:lib/SparlectraAdapters/)?src/[^\"]+\.jl)\",$"m, text)
            pages = get!(out, String(m.captures[1]), String[])
            name in pages || push!(pages, name)
        end
    end
    return out
end

# Every tracked src/ Julia file must be on exactly one reference page or on
# the exclusion list; stale Pages entries and stale exclusions fail too, so
# a moved or deleted file cannot silently keep a dead reference.
function _reference_page_coverage_violations(repo::AbstractString)::Vector{String}
    entries = _reference_page_src_entries(repo)
    tracked = filter(f -> endswith(f, ".jl"), split(chomp(read(`git -C $repo ls-files src lib/SparlectraAdapters/src`, String)), "\n"))
    violations = String[]
    for rel in tracked
        listed = get(entries, rel, String[])
        excluded = rel in _REFERENCE_PAGE_EXCLUDED_SRC
        if excluded && !isempty(listed)
            push!(violations, "$(rel): excluded from reference pages but listed on $(join(listed, ", "))")
        elseif !excluded && isempty(listed)
            push!(violations, "$(rel): on no reference page and not on the exclusion list")
        elseif length(listed) > 1
            push!(violations, "$(rel): listed on more than one reference page ($(join(listed, ", ")))")
        end
    end
    for rel in sort!(collect(keys(entries)))
        rel in tracked || push!(violations, "$(rel): reference page entry has no tracked source file")
    end
    for rel in sort!(collect(_REFERENCE_PAGE_EXCLUDED_SRC))
        rel in tracked || push!(violations, "$(rel): exclusion list entry has no tracked source file")
    end
    return violations
end

# The detached-docstring check moved to test/test_docstrings.jl (fast
# profile, parser based, all of src/, lib/SparlectraAdapters/src/, ext/,
# test/).

function run_repository_hygiene_tests()
    @testset "repository hygiene" begin (function ()
        repo = _repository_root()
        hits = String[]
        for rel in _tracked_hygiene_files(repo)
            rel == "test/test_repository_hygiene.jl" && continue
            normalized_rel = _hygiene_normalize(replace(rel, '\\' => '/'))
            # a tracked path can be absent from the worktree (staged rename or
            # delete); an absent file has no content to scan, its path is checked
            text = isfile(joinpath(repo, rel)) ? _hygiene_normalize(read(joinpath(repo, rel), String)) : ""
            _hygiene_forbidden_hit(normalized_rel) && push!(hits, "$(rel): path contains forbidden token")
            _hygiene_forbidden_hit(text) && push!(hits, "$(rel): content contains forbidden token")
        end
        if !isempty(hits)
            error(_bounded_hygiene_failure(hits))
        end
        # the library must not depend on the application or the adapters: no
        # `using`/`import` of them and no qualified access below src/, the
        # dependency points one way only. Since 2.0.0 the core names both
        # packages as text (the hints of moved names, the owner of a
        # configuration section), which is no dependency.
        boundary = String[]
        dependency = r"(?<!`)(?:using|import)\s+(?:SparlectraApp|SparlectraAdapters)\b|\b(?:SparlectraApp|SparlectraAdapters)\.[A-Za-z_]"
        for f in filter(f -> endswith(f, ".jl"), split(chomp(read(`git -C $repo ls-files src`, String)), "\n"))
            occursin(dependency, read(joinpath(repo, f), String)) && push!(boundary, f)
        end
        isempty(boundary) || error(join(["library files that load SparlectraApp or SparlectraAdapters:"; boundary], "\n"))
        coverage = _reference_page_coverage_violations(repo)
        if !isempty(coverage)
            error(join(["reference page coverage violated:"; coverage], "\n"))
        end
        # (the check that every Web UI static file is tracked moved with the
        # application to the SparlectraApp suite, 2.0.0)
        # additional check files next to this one (name pattern private_*.jl)
        # are included when present and named in the group report
        extra = sort(filter(f -> startswith(f, "private_") && endswith(f, ".jl"), readdir(@__DIR__)))
        if !isempty(extra)
            println("      additional check file(s) ran: ", join(extra, ", "))
            for f in extra
                include(joinpath(@__DIR__, f))
            end
            # the include above defines the function in a NEWER world than this
            # frame: both the binding lookup and the call go through
            # invokelatest (the same pattern as run_entry in runtests.jl), or
            # Julia 1.12+ warns about the binding access and a future version
            # errors
            checker = Base.invokelatest(getfield, @__MODULE__, :run_private_boundary_check)
            @test Base.invokelatest(checker, repo) == true
        end
        @test true
    end)() end
    # the hint of a renamed name: every new spelling exists, and a call of an
    # old internal name (as a dependent project used them before 2.0.0) names
    # the new one
    @testset "renamed names hint" begin (function ()
        @test all(new -> isdefined(Sparlectra, new), values(Sparlectra.RENAMED_NAMES))
        for (old, new) in (:_branch_terminal_state => :branch_terminal_state, :_effective_tap_changers => :effective_tap_changers,
                           :_measurement_key => :measurement_key, :_tap_s_from_branch => :tap_s_from_branch,
                           :_tap_set_ratio_shift => :tap_set_ratio_shift)
            text = sprint(showerror, UndefVarError(old, Sparlectra))
            @test occursin("was renamed to `$(new)`", text)
        end
        # a name that moved to SparlectraAdapters or to Sparlectra.Batch,
        # called after `using Sparlectra` as in 1.x, names its new place
        @test occursin("it is provided by SparlectraAdapters", sprint(showerror, UndefVarError(:importCGMES, Main)))
        @test occursin("is in the submodule Sparlectra.Batch", sprint(showerror, UndefVarError(:runContingencies!, Main)))
    end)() end
    # an own testset, so an error in the checks above does not skip these
    # the Web UI layering check moved with the application to the
    # SparlectraApp suite (2.0.0)
    @testset "demo case files" begin (function ()
        repo = _repository_root()
        # the shipped demo cases: provenance in the file, a case config that
        # pins the tolerance (machine-neutral), the bad-data twin, and the
        # size budget (560 kB per bundle since the tie cables of sp_case188 in
        # 2.4.0, 520 kB since the line diagram layout of 2.0.0; 950 kB total
        # since 1.2.0, for the multi-area case sp_case10_areas)
        scf_dir = joinpath(repo, "data", "scf")
        for name in ("sp_case5", "sp_case14", "sp_case60", "sp_case188")
          scf_path = joinpath(scf_dir, "$(name).scf.json")
          @test isfile(scf_path)
          @test occursin("Self-built Sparlectra demo network", read(scf_path, String))
          @test occursin("scope: case", read(Sparlectra.case_config_path(scf_path), String))
          @test Sparlectra.load_case_config(scf_path)["power_flow.tol"] == 1.0e-8
          bundle = filter(f -> startswith(f, name), readdir(scf_dir))
          @test sum(filesize(joinpath(scf_dir, f)) for f in bundle) < 560_000
          baddata = joinpath(scf_dir, "$(name).measurements.baddata.csv")
          @test isfile(baddata) && occursin("baddata", read(baddata, String))
        end
        # 2.0.0: the SCF test cases sp_case9 and sp_case118 of the core tests
        # (converted from MATPOWER, 267 kB together) raised the cap from 950 kB,
        # the line diagram layout of the standard cases to 1.45 MB, the one
        # of every case (2.1.0) to 1.5 MB, the tie cables to 1.55 MB
        @test sum(filesize(joinpath(scf_dir, f)) for f in filter(f -> startswith(f, "sp_case"), readdir(scf_dir))) < 1_550_000
    end)() end

    @testset "citing names the newest version and its year" begin (function ()
        root = Sparlectra.SPARLECTRA_ROOT
        # the newest heading with a date, an unreleased version above it does not count
        heading = match(r"^# Version (\S+) - (\d{4})-\d{2}-\d{2}$"m, read(joinpath(root, "docs", "src", "changelog.md"), String))
        @test heading !== nothing
        version, year = heading.captures
        for file in ("README.md", joinpath("docs", "src", "index.md"))
            text = read(joinpath(root, file), String)
            @test occursin("Schmitz, U. ($year).", text)
            @test occursin("(Version $version)", text)
            @test occursin(Regex("year\\s*= \\{$year\\}"), text)
            @test occursin("version = {$version}", text)
        end
    end)() end

    @testset "readme and feature matrix have links that work on GitHub" begin (function ()
        # GitHub does not resolve the cross references of the page sources
        root = Sparlectra.SPARLECTRA_ROOT
        @test !occursin(r"\]\(docs/src/[^)]*\.md", read(joinpath(root, "README.md"), String))
        matrix = read(joinpath(root, "docs", "src", "feature_matrix.md"), String)
        @test !occursin("(@ref", matrix)
        for m in eachmatch(r"\]\(([A-Za-z0-9_]+\.md)#([^)]+)\)", matrix)
            page = joinpath(root, "docs", "src", m[1])
            @test isfile(page) && occursin("(@id $(m[2]))", read(page, String))
        end
    end)() end

    @testset "Gate script refuses a foreign repository" begin (function ()
        # run_gates.sh builds a work tree of the HEAD of the repository its
        # working directory belongs to; started from another checkout it would
        # test a foreign tree. The gate name `none` is unknown, so a run that
        # passes the check stops at the usage message before any lock, work
        # tree or Julia process. Needs sh, git and a git checkout.
        script = joinpath(Sparlectra.SPARLECTRA_ROOT, "tools", "run_gates.sh")
        if Sys.which("sh") === nothing || Sys.which("git") === nothing || !ispath(joinpath(Sparlectra.SPARLECTRA_ROOT, ".git"))
            @test_skip "sh, git or a git checkout of Sparlectra missing"
            return
        end
        function gate_output(dir)
            err = IOBuffer()
            proc = run(pipeline(Cmd(`sh $script none`; dir = dir, ignorestatus = true); stdout = devnull, stderr = err))
            return proc.exitcode, String(take!(err))
        end
        mktempdir() do foreign
            write(joinpath(foreign, "Project.toml"), "name = \"OtherProject\"\n")
            run(pipeline(Cmd(`git init -q`; dir = foreign); stdout = devnull, stderr = devnull))
            code, msg = gate_output(foreign)
            @test code == 2
            @test occursin("not started inside a Sparlectra worktree", msg)
            @test isempty(filter(n -> startswith(n, "sparlectra_gate"), readdir(joinpath(foreign, ".git"))))
        end
        code, msg = gate_output(Sparlectra.SPARLECTRA_ROOT)
        @test code == 2
        @test !occursin("not started inside a Sparlectra worktree", msg)
        @test occursin("usage:", msg)
    end)() end

    @testset "SBOM script dry run parses" begin (function ()
        # same mechanism as the sysimage smoke: the dry-run flag keeps the
        # script side-effect free (no build environment, no PkgToSoftwareBOM,
        # no network); the full generation runs only in the release workflow
        script = joinpath(Sparlectra.SPARLECTRA_ROOT, "tools", "generate_sbom.jl")
        @test isfile(script)
        ENV["SPARLECTRA_SBOM_DRY_RUN"] = "1"
        # the script reads the process-global ARGS for its output path; when
        # the test runner itself was invoked with a CLI profile argument
        # (`runtests.jl all`), that argument would leak in as the outfile
        # ("would write: .../all") and break the filename assertion below
        prev_args = copy(ARGS)
        empty!(ARGS)
        try
            sandbox = Module()
            text = mktemp() do path, io
                redirect_stdout(io) do
                    Base.include(sandbox, script)
                end
                flush(io)
                read(path, String)
            end
            @test occursin("dry run", text)
            @test occursin("Sparlectra.spdx.json", text)
            @test occursin("dry run finished", text)
        finally
            append!(ARGS, prev_args)
            delete!(ENV, "SPARLECTRA_SBOM_DRY_RUN")
        end
    end)() end
end
