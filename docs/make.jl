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

# file: docs/make.jl
# purpose: Documenter build script for the Sparlectra documentation site,
#          including doctests; the acceptance gate for docs-touching changes
# Self-contained environment setup: activate the docs project regardless of
# how this script is started (julia docs/make.jl, --project=., REPL include),
# and resolve so dependency changes in the main package are picked up.
using Pkg
Pkg.activate(@__DIR__)
# resolve keeps every manifest version as an explicit requirement, so a docs
# manifest that predates a compat bump of the package fails as unsatisfiable
# instead of moving; the fallback updates this untracked docs environment and
# resolves again
try
    Pkg.resolve()
catch err
    println("Pkg.resolve failed (", first(sprint(showerror, err), 120), "); updating the docs environment.")
    Pkg.update()
    Pkg.resolve()
end
Pkg.instantiate()

# SparlectraApp has its own repository, SparlectraApp.jl, and is not part of
# docs/Project.toml. Its pages (webui.md, webui_reference.md) are in this
# folder; its docstrings come from a checkout of it. An environment on the
# load path that already has it is used as it is (`sh tools/run_gates.sh
# docs` stacks one). Otherwise the checkout named by SPARLECTRA_APP_PATH,
# default the folder SparlectraApp.jl next to this checkout, is written into
# docs/app_env/ (ignored by Git) by its tools/dev_env.jl --target, with
# Sparlectra and SparlectraAdapters from this checkout, and that environment
# is stacked right behind the docs environment. The docs workflow checks the
# public repository out next to this checkout.
function ensure_sparlectra_app()
  Base.find_package("SparlectraApp") === nothing || return nothing
  repo_root = normpath(joinpath(@__DIR__, ".."))
  default = joinpath(dirname(rstrip(repo_root, ['/', '\\'])), "SparlectraApp.jl")
  app = abspath(expanduser(get(ENV, "SPARLECTRA_APP_PATH", default)))
  dev_env = joinpath(app, "tools", "dev_env.jl")
  isfile(dev_env) || error("no SparlectraApp checkout with tools/dev_env.jl at $(app) (SPARLECTRA_APP_PATH, default SparlectraApp.jl next to this checkout). Clone it with\n  git clone https://github.com/Welthulk/SparlectraApp.jl.git $(app)")
  env = joinpath(@__DIR__, "app_env")
  run(addenv(`$(Base.julia_cmd()) --startup-file=no $(dev_env) --target $(env)`, "SPARLECTRA_PATH" => repo_root))
  # behind "@" (the docs environment), ahead of the user's default environment
  insert!(LOAD_PATH, 2, env)
  Base.find_package("SparlectraApp") === nothing && error("SparlectraApp is not loadable from $(env)")
  return nothing
end

ensure_sparlectra_app()

# The workshops and the example programs have their own repository,
# SparlectraWorkshops.jl, and their pages are part of this documentation: the
# overview pages and the workshop pages, which run their code during the
# build. Like the application, SparlectraWorkshops comes from a checkout. An
# environment on the load path that already has it is used as it is.
# Otherwise the checkout named by SPARLECTRA_WORKSHOPS_PATH, default the
# folder SparlectraWorkshops.jl next to this checkout, is written into
# docs/workshops_env/ (ignored by Git) by its tools/dev_env.jl --target, with
# Sparlectra and SparlectraAdapters from this checkout and SparlectraApp from
# the checkout found above, and stacked like the application environment.
# The docs workflow checks the public repository out next to this checkout.
# Returns the root of the checkout.
function ensure_sparlectra_workshops()::String
  found = Base.find_package("SparlectraWorkshops")
  # src/SparlectraWorkshops.jl -> the checkout
  found === nothing || return dirname(dirname(found))
  repo_root = normpath(joinpath(@__DIR__, ".."))
  default = joinpath(dirname(rstrip(repo_root, ['/', '\\'])), "SparlectraWorkshops.jl")
  workshops = abspath(expanduser(get(ENV, "SPARLECTRA_WORKSHOPS_PATH", default)))
  dev_env = joinpath(workshops, "tools", "dev_env.jl")
  isfile(dev_env) || error("no SparlectraWorkshops checkout with tools/dev_env.jl at $(workshops) (SPARLECTRA_WORKSHOPS_PATH, default SparlectraWorkshops.jl next to this checkout). Clone it with\n  git clone https://github.com/Welthulk/SparlectraWorkshops.jl.git $(workshops)")
  app = dirname(dirname(Base.find_package("SparlectraApp")))
  env = joinpath(@__DIR__, "workshops_env")
  run(addenv(`$(Base.julia_cmd()) --startup-file=no $(dev_env) --target $(env)`, "SPARLECTRA_PATH" => repo_root, "SPARLECTRA_APP_PATH" => app))
  insert!(LOAD_PATH, 2, env)
  Base.find_package("SparlectraWorkshops") === nothing && error("SparlectraWorkshops is not loadable from $(env)")
  return workshops
end

const WORKSHOPS_ROOT = ensure_sparlectra_workshops()

using Documenter
using Sparlectra
using SparlectraAdapters
# the provisional Batch area: its names are not exported by Sparlectra, the
# pages refer to them unqualified
using Sparlectra.Batch
using SparlectraApp
using TOML

project_toml = TOML.parsefile(joinpath(@__DIR__, "..", "Project.toml"))
sparlectra_version = project_toml["version"]

"""
    generate_index_page()

Write `docs/src/index.md` from `README.md` plus `docs/index_footer.md`.

The Home page used to embed the README through an `@eval` block calling
`Markdown.parse`. That is Julia's BASE Markdown parser, and it has no notion
of inline HTML: the logo, which the README places as
`<a href="..."><img align="left" ...></a>` so the intro text wraps around it,
came out on the built site as its own literal source text (as
reported). Generating a real Markdown page instead hands the content to
Documenter's own parser, which passes raw HTML through, so the page renders
the way the README does on GitHub.

The README addresses the pages by their address on the site, because GitHub
does not resolve the `@ref` links of the page sources; such an address becomes
a page-relative link here. Images and files are addressed relative to the
repository ROOT. A `docs/src/...` target becomes a page-relative link;
everything else (`LICENSE`, `CONTRIBUTING.md`, `SECURITY.md`) is a repository
file that the site does not contain at all, so it becomes an absolute GitHub
URL. Those seven links used to render as dead
relative links, which nothing noticed because `Markdown.parse` output never
reached Documenter's cross-reference check. Raw HTML `img`/`a` attributes are
rewritten as well: the Markdown-link pattern does not see an `<img>` tag.
"""
function generate_index_page()
  repo_root = normpath(joinpath(@__DIR__, ".."))
  readme = read(joinpath(repo_root, "README.md"), String)
  # the workshop pages are copied in at build time, their links stay absolute
  readme = replace(readme, r"\]\(https://welthulk\.github\.io/Sparlectra\.jl/([A-Za-z0-9_]+)/\)" => function (whole)
    page = split(whole, '/')[end-1] * ".md"
    copied = page in ("workshops.md", "examples_overview.md", "changelog_workshops.md")
    return !copied && isfile(joinpath(@__DIR__, "src", page)) ? "](" * page * ")" : whole
  end)
  readme = replace(readme, r"\(docs/src/([^)]+)\)" => s"(\1)")
  readme = replace(readme, r"src=\"docs/src/([^\"]+)\"" => s"src=\"\1\"")
  readme = replace(readme, r"href=\"docs/src/([^\"]+)\"" => s"href=\"\1\"")

  # A relative target that names an existing repository path, and only such a
  # target: an unknown one is left alone so a typo still fails the build
  # instead of turning into a plausible-looking 404 on github.com.
  function repository_url(target::AbstractString)
    (occursin("://", target) || startswith(target, '#') || startswith(target, "mailto:")) && return nothing
    path = joinpath(repo_root, target)
    isdir(path) && return "https://github.com/Welthulk/Sparlectra.jl/tree/main/" * target
    isfile(path) && return "https://github.com/Welthulk/Sparlectra.jl/blob/main/" * target
    return nothing
  end
  readme = replace(readme, r"\]\(([^)\s]+)\)" => function (whole)
    target = whole[3:(end-1)]
    url = repository_url(target)
    return url === nothing ? whole : "](" * url * ")"
  end)


  # Documenter escapes inline HTML; a raw tag only survives inside a
  # ```@raw html fence. The README carries such tags as whole lines of their
  # own (the logo, which floats left so the intro text wraps around it), so
  # each standalone HTML line becomes a raw block. `<https://...>` is a
  # Markdown autolink, not a tag, and must not be wrapped.
  lines = split(readme, '\n'; keepempty = true)
  wrapped = String[]
  for line in lines
    if occursin(r"^\s*<[a-zA-Z][a-zA-Z0-9]*(\s[^>]*)?>", line) && !occursin(r"^\s*<https?://", line)
      push!(wrapped, "```@raw html", String(line), "```")
    else
      push!(wrapped, String(line))
    end
  end
  readme = join(wrapped, "\n")

  footer = read(joinpath(@__DIR__, "index_footer.md"), String)
  target = joinpath(@__DIR__, "src", "index.md")
  open(target, "w") do io
    # the banner is for whoever opens the file and wonders why their edit
    # disappeared; EditURL sends the "Edit on GitHub" link to the source
    println(io, "```@meta")
    println(io, "EditURL = \"../../README.md\"")
    println(io, "```")
    println(io)
    # The banner goes through @raw html, not into the Markdown body: a bare
    # `<!-- ... -->` is not a comment to Documenter's parser, it renders as
    # visible page text (verified on the built page).
    println(io, "```@raw html")
    println(io, "<!-- GENERATED by docs/make.jl from README.md and docs/index_footer.md. Do not edit; edit those two instead. -->")
    println(io, "```")
    println(io)
    print(io, readme)
    print(io, footer)
  end
  return target
end

generate_index_page()

"""
    copy_workshops_pages(workshops) -> Vector{String}

Copy the pages of the SparlectraWorkshops checkout `workshops` into
`docs/src` (all of them ignored by Git): its overview pages `workshops.md`
and `examples_overview.md` and its changelog as `changelog_workshops.md`,
and the workshop pages of `workshops/pages/` into `docs/src/generated/`, the
layout the links of the overview pages expect. The edit links point to the
sources in that repository. Returns the workshop pages in the order of the
table in `workshops.md`, as paths relative to `docs/src`.
"""
function copy_workshops_pages(workshops::AbstractString)::Vector{String}
  blob = "https://github.com/Welthulk/SparlectraWorkshops.jl/blob/main/"
  src = joinpath(@__DIR__, "src")
  for (from, to) in (("workshops.md", "workshops.md"), ("examples_overview.md", "examples_overview.md"), ("changelog.md", "changelog_workshops.md"))
    text = read(joinpath(workshops, "docs", "src", from), String)
    write(joinpath(src, to), "```@meta\nEditURL = \"" * blob * "docs/src/" * from * "\"\n```\n\n" * text)
  end

  # a leftover page of an earlier build would be built outside the navigation
  generated = joinpath(src, "generated")
  rm(generated; recursive = true, force = true)
  mkpath(generated)
  pages = joinpath(workshops, "workshops", "pages")
  names = sort(filter(f -> startswith(f, "workshop_") && endswith(f, ".md"), readdir(pages)))
  isempty(names) && error("no workshop_*.md in $(pages)")
  for name in names
    text = read(joinpath(pages, name), String)
    # the Literate pages name their source relative to workshops/pages/
    text = replace(text, r"EditURL = \"\.\./lit/([^\"]+)\"" => SubstitutionString("EditURL = \"" * blob * "workshops/lit/\\1\""))
    write(joinpath(generated, name), text)
  end

  # the navigation follows the table of workshops.md; a page missing there or
  # a link without a page fails the build instead of hiding a page
  overview = read(joinpath(src, "workshops.md"), String)
  order = unique([m.captures[1] for m in eachmatch(r"\(generated/(workshop_\w+\.md)\)", overview)])
  missing_link = setdiff(names, order)
  isempty(missing_link) || error("workshop pages without a link in workshops.md of SparlectraWorkshops: $(join(missing_link, ", "))")
  missing_page = setdiff(order, names)
  isempty(missing_page) || error("workshops.md of SparlectraWorkshops links pages that workshops/pages does not have: $(join(missing_page, ", "))")
  println("docs: ", length(names), " workshop pages and the overview pages from ", workshops)
  return ["generated/" * name for name in order]
end

const WORKSHOP_PAGES = copy_workshops_pages(WORKSHOPS_ROOT)

# warn=false: repeated include("docs/make.jl") in one REPL session re-sets an
# identical DocTestSetup; the "already set, overwriting" warning is noise.
DocMeta.setdocmeta!(Sparlectra, :DocTestSetup, :(using Sparlectra); recursive = true, warn = false)
DocMeta.setdocmeta!(SparlectraAdapters, :DocTestSetup, :(using Sparlectra, SparlectraAdapters); recursive = true, warn = false)
DocMeta.setdocmeta!(SparlectraApp, :DocTestSetup, :(using Sparlectra, SparlectraAdapters, SparlectraApp); recursive = true, warn = false)

"""
    check_leading_math(dir; skip = String[])

Stop the build when a paragraph or a list item of a page in `dir` begins with
inline math. The Markdown parser of Julia turns the formula into a line of its
own there and the sentence goes on without its first word.
"""
function check_leading_math(dir::AbstractString; skip::Vector{String} = String[])
  found = String[]
  for name in readdir(dir)
    (endswith(name, ".md") && !(name in skip)) || continue
    in_fence = false
    previous = ""
    for (i, line) in enumerate(eachline(joinpath(dir, name)))
      if startswith(lstrip(line), "```")
        in_fence = !in_fence
      elseif !in_fence
        starts_block = isempty(strip(previous)) || occursin(r"^\s*([-*+]|\d+\.)\s", line)
        starts_block && occursin(r"^\s*(([-*+]|\d+\.)\s+)?\$[^$]", line) && push!(found, "$(name):$(i)")
      end
      previous = line
    end
  end
  isempty(found) || error("paragraphs that begin with inline math, put a word in front of the formula: $(join(found, ", "))")
  return nothing
end

# the workshop pages are checked by the test suite of SparlectraWorkshops
check_leading_math(joinpath(@__DIR__, "src"); skip = ["workshops.md", "examples_overview.md", "changelog_workshops.md"])

makedocs(
  # Discoverability: the sitename doubles as the <title> suffix on every
  # page. The longer "Julia AC Power Flow and State Estimation" variant
  # exceeded 70 characters together with subpage-name prefixes, so the
  # short disambiguation form is used (task 2.1 fallback).
  sitename = "Sparlectra.jl v$(sparlectra_version), Julia power flow",
  repo = "https://github.com/Welthulk/Sparlectra.jl/blob/{commit}{path}#L{line}",
  modules = [Sparlectra, Sparlectra.Batch, SparlectraAdapters, SparlectraApp],
  clean = true,
  doctest = true,
  # every exported docstring must be rendered somewhere, or the build fails;
  # :none let six dead Pages entries drop their docstrings silently
  checkdocs = :exports,
  format = Documenter.HTML(
    assets = ["assets/tablestyle.css"],
    # Site-wide meta description (also emitted as og:description and
    # twitter:description by Documenter). 153 characters: the 160-char
    # budget forced dropping the vessel-disambiguation sentence AND the
    # word "open-source" (task 2.2). Documenter also emits og:image tags
    # automatically from assets/preview.png plus the canonical URL.
    description = "Sparlectra.jl: Julia package for AC power flow (Newton-Raphson), DC power flow, WLS state estimation, IEC 60909 short circuit, CGMES and MATPOWER import.",
    prettyurls = get(ENV, "CI", "false") == "true",
    collapselevel = 1,
    canonical = "https://welthulk.github.io/Sparlectra.jl",
    repolink = "https://github.com/Welthulk/Sparlectra.jl",
    # Raised size limits: the single-page changelog and the autodocs network
    # reference legitimately exceed Documenter's 100 KiB default. 300 KiB
    # became too small in 0.60.0 (reference_core at 304 KiB).
    size_threshold_warn = 150 * 1024,
    size_threshold = 400 * 1024,
    # The search index is above this limit as well (reference pages,
    # tests.md and the workshop pages); Documenter only warns about it.
    search_size_threshold_warn = 800 * 1024,
  ),
  pages = [
    "Home" => "index.md",
    "Feature Matrix" => "feature_matrix.md",
    "Changelog" => "changelog.md",
    "Moving from 1.x to 2.0" => "migration_2_0.md",
    "Notation" => "notation.md",
    # The groups are navigation only: a page's URL follows its file name,
    # so links and the Web UI help anchors do not change when a page moves.
    "Using Sparlectra" => [
      "Integration Guide" => "integration.md",
      "Programmatic API" => "programmatic_api.md",
      "Local PowerFlow Service" => "powerflow_service.md",
      "Local PowerFlow Web UI" => "webui.md",
      "Web UI Screenshots" => "webui_screenshots.md",
      "Web UI Reference" => "webui_reference.md",
      "Line Diagram Drawing" => "line_diagram_drawing.md",
      "Sysimage" => "sysimage.md",
      "Shipped Demo Cases" => "demo_cases.md",
    ],
    "Configuration" => [
      "Configuration" => "configuration.md",
      "Power-Flow Configuration" => "powerflow_configuration.md",
      "State-Estimation Configuration" => "state_estimation_configuration.md",
    ],
    "Import and Export" => [
      "Sparlectra Case Format" => "scf.md",
      "MATPOWER Cases" => "matpower.md",
      "DTF Format" => "dtf_format.md",
      "UCTE Format" => "ucte_format.md",
      "CGMES Import" => "cgmes_import.md",
      "CGMES Export" => "cgmes_export.md",
      "PowSyBl Import" => "powsybl_import.md",
    ],
    "Power Flow" => [
      "Solver" => "solver.md",
      "Newton Update" => "newton_update.md",
      "Start Strategies by Case" => "start_strategies.md",
      "Q-limit Switching Strategy" => "q_limit_switching_strategy.md",
      "Power Limits" => "powerlimits.md",
      "Slack and External Grid Sources" => "slack_vs_source.md",
      "External Solvers" => "external_solvers.md",
      "Performance and Profiling" => "performance_profiling.md",
      "Parallel Execution" => "parallel_execution.md",
    ],
    "Network Model" => [
      "Branch Model" => "branchmodel.md",
      "Component Types" => "component_types.md",
      "Dynamic Unit Data" => "dynamic_data.md",
      "Component Removal" => "remove_functions.md",
      "Links" => "links.md",
      "Network Reports" => "netreports.md",
      "Synthetic Tiled Grids" => "synthetic_grids.md",
    ],
    "Control" => [
      "Control Framework" => "control_framework.md",
      "Voltage Dependent Control" => "voltage_dependent_control.md",
      "Remote Voltage Control" => "remote_voltage_control.md",
      "FACTS Devices" => "facts.md",
      "Series Compensation (TCSC)" => "series_compensation.md",
      "HVDC Back-to-Back" => "hvdc_back_to_back.md",
    ],
    "State Estimation" => [
      "State Estimation" => "state_estimation.md",
      "State Estimation Measurements" => "state_estimation_measurements.md",
      "State Estimation Measurement Table" => "state_estimation_measurement_table.md",
      "State Estimation Extensions" => "state_estimation_extensions.md",
      "Observability" => "observability.md",
    ],
    "Studies" => [
      "N-1 Contingency Analysis" => "contingency.md",
      "How N-1 Is Solved" => "contingency_details.md",
      "Injection Batch" => "injection_batch.md",
      "QSTS: Snapshot Series" => "qsts.md",
      "Short-Circuit Compendium" => "short_circuit.md",
      "Published Studies" => "published_studies.md",
    ],
    "Tests" => "tests.md",
    # pages of SparlectraWorkshops.jl, copied by copy_workshops_pages; a
    # workshop page is listed under its own title
    "Workshops and Examples" => [
      "Workshops" => "workshops.md",
      WORKSHOP_PAGES...,
      "Examples Overview" => "examples_overview.md",
      "Changelog of the Workshops" => "changelog_workshops.md",
    ],
    "Reference" => [
      # one page per source directory; surviving pages keep their position
      "Overview" => "reference.md",
      "API and Services" => "reference_api.md",
      "ACPFlow Runner" => "reference_acpflow.md",
      "Core Model" => "reference_core.md",
      "Results and Output" => "reference_results.md",
      "Rectangular Power Flow" => "reference_powerflow_rectangular.md",
      "DC Power Flow" => "reference_powerflow_dc.md",
      "Short Circuit" => "reference_shortcircuit.md",
      "Format Adapters" => "reference_adapters.md",
      "CGMES Adapter" => "reference_cgmes.md",
      "State Estimation and Measurements" => "reference_stateestimation.md",
      "Configuration Internals" => "reference_config.md",
      "Controllers" => "reference_controller.md",
      "APSLF Bridge" => "reference_apslf.md",
      "Shared Numerics" => "reference_numerics.md",
      "Contingency" => "reference_contingency.md",
      "QSTS" => "reference_qsts.md",
      "Synthetic Grids" => "reference_synthetic.md",
    ],
  ],
)

const SITE_CANONICAL = "https://welthulk.github.io/Sparlectra.jl"

"""
    write_sitemap(build_dir, canonical)

Post-build sitemap generator (discoverability task 1.3): walk the built
site, collect every rendered page (`index.html` per directory in
prettyurls mode, every non-asset `*.html` otherwise), and write
`sitemap.xml` at the build root with `<loc>` entries under the canonical
URL and `<lastmod>` set to the build date. `search/` and `assets/` never
carry content pages and are skipped. No package dependency: the file is plain string
assembly, well-formedness is asserted by the acceptance check.
"""
function write_sitemap(build_dir::AbstractString, canonical::AbstractString)
  base = rstrip(canonical, '/')
  lastmod = Libc.strftime("%Y-%m-%d", time())
  locs = String[]
  for (root, _dirs, files) in walkdir(build_dir)
    rel = relpath(root, build_dir)
    parts = rel == "." ? String[] : splitpath(rel)
    if !isempty(parts) && first(parts) in ("assets", "search")
      continue
    end
    for file in files
      endswith(file, ".html") || continue
      if file == "index.html"
        push!(locs, rel == "." ? "$(base)/" : "$(base)/" * join(parts, "/") * "/")
      else
        push!(locs, "$(base)/" * (rel == "." ? file : join(parts, "/") * "/" * file))
      end
    end
  end
  sort!(unique!(locs))
  open(joinpath(build_dir, "sitemap.xml"), "w") do io
    println(io, "<?xml version=\"1.0\" encoding=\"UTF-8\"?>")
    println(io, "<urlset xmlns=\"http://www.sitemaps.org/schemas/sitemap/0.9\">")
    for loc in locs
      println(io, "  <url><loc>", loc, "</loc><lastmod>", lastmod, "</lastmod></url>")
    end
    println(io, "</urlset>")
  end
  return joinpath(build_dir, "sitemap.xml")
end

# Root placement (task 1.4): Documenter copies docs/src/assets/* to
# build/assets/; robots.txt and llms.txt must live at the SITE ROOT to be
# honored by crawlers. sitemap.xml is generated directly at the root.
let build_dir = joinpath(@__DIR__, "build")
  for rootfile in ("robots.txt", "llms.txt")
    src = joinpath(build_dir, "assets", rootfile)
    isfile(src) || error("expected $(src) from docs/src/assets/ in the build")
    mv(src, joinpath(build_dir, rootfile); force = true)
  end
  sitemap = write_sitemap(build_dir, SITE_CANONICAL)
  @info "discoverability artifacts in place" robots = joinpath(build_dir, "robots.txt") llms = joinpath(build_dir, "llms.txt") sitemap
end
