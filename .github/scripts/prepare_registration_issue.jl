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

# Author: Udo Schmitz (https://github.com/Welthulk)
# Purpose: prepare the title/body of the "JuliaRegistrator register" issue
#          for the "Request Julia Registration" workflow (.github/workflows/request_registration.yml)
# Usage:   julia .github/scripts/prepare_registration_issue.jl [package]
#          package: Sparlectra (default, the repository root)
#          or one of the registered packages under lib/ (SparlectraAdapters,
#          SparlectraBatch, SparlectraDiagram). They share the changelog
#          docs/src/changelog.md; a package in a subdirectory takes its
#          version from its own Project.toml, is registered with `subdir=`,
#          and TagBot tags it as `<package>-vX.Y.Z`.

using TOML
using Downloads
using Dates

const REPO_ROOT = normpath(joinpath(@__DIR__, "..", ".."))
# the packages of this repository and their folders
const PACKAGE_SUBDIRS = Dict("Sparlectra" => "", "SparlectraAdapters" => "lib/SparlectraAdapters", "SparlectraBatch" => "lib/SparlectraBatch", "SparlectraDiagram" => "lib/SparlectraDiagram")
const CHANGELOG_FILE = joinpath(REPO_ROOT, "docs", "src", "changelog.md")
const TITLE_FILE = joinpath(REPO_ROOT, "release_issue_title.txt")
const BODY_FILE = joinpath(REPO_ROOT, "release_issue_body.txt")
const BREAKING_FILE = joinpath(REPO_ROOT, "release_issue_breaking.txt")

struct ChangelogEntry
  version::VersionNumber
  date::AbstractString
  body::AbstractString
end

# Splits docs/src/changelog.md into per-version entries, newest first, matching
# both "# Version x.y.z — date" and "## Version x.y.z – date" heading styles.
# With `name` = a package that counts its own versions it returns the entries
# "# SparlectraDiagram x.y.z - date" instead, possibly none. The text of an
# entry ends at the next heading of either kind.
function parseChangelog(path::AbstractString, name::AbstractString = "Version")::Vector{ChangelogEntry}
  text = read(path, String)
  headingRe = r"(?m)^#{1,2}[ \t]+(Version|Sparlectra[A-Za-z]+)[ \t]+([0-9]+\.[0-9]+\.[0-9]+)[ \t]*[—–-][ \t]*(\S+)[ \t]*$"
  matches = collect(eachmatch(headingRe, text))
  any(m -> m.captures[1] == "Version", matches) || error("No 'Version x.y.z' heading found in $path")

  entries = ChangelogEntry[]
  for (i, m) in enumerate(matches)
    m.captures[1] == name || continue
    version = VersionNumber(m.captures[2])
    date = m.captures[3]
    bodyStart = m.offset + ncodeunits(m.match)
    # up to the character BEFORE the next heading: including its offset drags
    # that heading's leading '#' into the notes, and those notes are what
    # JuliaRegistrator copies into the registry pull request (seen while
    # preparing 0.11.0, as a stray empty heading above "Breaking changes")
    bodyStop = i < length(matches) ? prevind(text, matches[i+1].offset) : ncodeunits(text)
    body = strip(text[bodyStart:bodyStop])
    push!(entries, ChangelogEntry(version, date, body))
  end
  return entries
end

# Git tags follow the "vX.Y.Z" convention (created by TagBot after a
# registration is merged), so an entry without a matching tag is unreleased.
function registeredTags()::Set{String}
  return Set(readlines(Cmd(`git -C $REPO_ROOT tag`)))
end

# Latest version registered in the General registry, or nothing if the
# lookup fails (network hiccup must not block a registration request).
# `missing` when the registry answers 404: the package is not registered yet
# and this is its first version.
function latestRegisteredVersion(package::AbstractString)::Union{VersionNumber,Nothing,Missing}
  url = "https://raw.githubusercontent.com/JuliaRegistries/General/master/$(first(package))/$(package)/Versions.toml"
  try
    buf = IOBuffer()
    Downloads.download(url, buf)
    versions = keys(TOML.parse(String(take!(buf))))
    return maximum(VersionNumber.(collect(versions)))
  catch err
    if err isa Downloads.RequestError && err.response.status == 404
      println("::notice::$(package) is not in the General registry yet; this is its first registration (AutoMerge waits three days for a new package).")
      return missing
    end
    println("::warning::Could not query the General registry ($err); skipping sequential-version check.")
    return nothing
  end
end

# RegistryCI's sequential version number guideline: the next version must be
# exactly latest+1 in patch, minor, or major position.
function isSequentialSuccessor(latest::VersionNumber, next::VersionNumber)::Bool
  return next == VersionNumber(latest.major, latest.minor, latest.patch + 1) || next == VersionNumber(latest.major, latest.minor + 1, 0) || next == VersionNumber(latest.major + 1, 0, 0)
end

# Julia's pre-1.0 convention, which RegistryCI shares: below 1.0 the MINOR
# bump is the breaking one (0.9.19 -> 0.10.0), from 1.0 on it is the major
# bump. AutoMerge labels such a registration BREAKING and refuses to merge it
# unless the release notes mention "breaking" or "changelog":
# https://juliaregistries.github.io/RegistryCI.jl/stable/guidelines/
# 0.10.0 was blocked by exactly this and had to be re-triggered
# by hand.
function isBreakingBump(previous::VersionNumber, next::VersionNumber)::Bool
  next.major > previous.major && return true
  return previous.major == 0 && next.major == 0 && next.minor > previous.minor
end

mentionsBreakingOrChangelog(text::AbstractString)::Bool = occursin(r"breaking|changelog"i, text)

# Offline stand-in for the registry lookup: TagBot creates a vX.Y.Z tag after
# every merged registration, so the highest tag tracks the registry closely
# enough to decide whether this bump is breaking.
function highestTaggedVersion(tags, prefix::AbstractString = "")::Union{VersionNumber,Nothing}
  versions = VersionNumber[]
  tagRe = Regex("^" * prefix * raw"v([0-9]+\.[0-9]+\.[0-9]+)$")
  for tag in tags
    m = match(tagRe, tag)
    isnothing(m) || push!(versions, VersionNumber(m.captures[1]))
  end
  return isempty(versions) ? nothing : maximum(versions)
end

# The notes AutoMerge sees. A breaking registration whose changelog section
# happens to use neither word gets an explicit section appended; one that
# already says "breaking" or points at the changelog is left alone, so the
# wording of the entry always wins.
function releaseNotesFor(entry, previous::Union{VersionNumber,Nothing})::AbstractString
  notes = entry.body
  isnothing(previous) && return notes
  isBreakingBump(previous, entry.version) || return notes
  mentionsBreakingOrChangelog(notes) && return notes
  return notes * """


  ## Breaking changes

  Version $(entry.version) follows $(previous), and below 1.0 the minor bump is the breaking one, so this release is breaking. What changed is listed above and in the changelog (`docs/src/changelog.md`).
  """
end

function checkSequentialVersion(next::VersionNumber, latest::Union{VersionNumber,Nothing})
  isnothing(latest) && return
  if next <= latest
    error("Version $next is not newer than the latest registered version $latest.")
  elseif !isSequentialSuccessor(latest, next)
    println("::warning::Version $next skips ahead of the latest registered version $latest. " * "AutoMerge will block the registry PR - comment `[merge approved]` on the PR in JuliaRegistries/General to proceed.")
  else
    println("Sequential-version check OK: $latest -> $next.")
  end
end

function main(args::Vector{String})
  package = isempty(args) ? "Sparlectra" : args[1]
  haskey(PACKAGE_SUBDIRS, package) || error("Unknown package $(package); this repository registers $(join(sort(collect(keys(PACKAGE_SUBDIRS))), " and ")).")
  subdir = PACKAGE_SUBDIRS[package]
  projectFile = joinpath(REPO_ROOT, subdir, "Project.toml")
  project = TOML.parsefile(projectFile)
  project["name"] == package || error("$(projectFile) names $(project["name"]), not $(package).")
  # TagBot tags the root package as vX.Y.Z and a package in a subdirectory
  # as <package>-vX.Y.Z
  prefix = isempty(subdir) ? "" : "$(package)-"

  entries = parseChangelog(CHANGELOG_FILE)
  tags = registeredTags()
  projectVersion = VersionNumber(project["version"])

  # One registry lookup per run, used for both the sequential-version check
  # and the breaking decision; the local tags stand in when it fails. A
  # package not yet in the registry has neither; its first version is not
  # a breaking bump.
  previous = latestRegisteredVersion(package)
  firstRegistration = ismissing(previous)
  firstRegistration && (previous = nothing)

  if isempty(subdir)
    # the root package: the newest changelog version without a tag
    idx = findfirst(e -> "$(prefix)v$(e.version)" ∉ tags, entries)
    isnothing(idx) && error("Every changelog version already has a matching git tag; nothing to register.")
    entry = entries[idx]
    if entry.version != projectVersion
      error("Unreleased changelog version ($(entry.version)) does not match $(projectFile) ($projectVersion). " * "Align docs/src/changelog.md and the project before requesting registration.")
    end
  else
    # a package in a subdirectory shares the changelog with the root but
    # not its version: the version is the one of its own Project.toml. Its
    # first registration carries the package description as notes, a later
    # one the changelog entry of that version (the newest entry may belong
    # to a core release while the package keeps its version)
    "$(prefix)v$(projectVersion)" ∉ tags || error("$(package) v$(projectVersion) is already tagged; raise the version in $(projectFile).")
    own = filter(e -> e.version == projectVersion, parseChangelog(CHANGELOG_FILE, package))
    idx = findfirst(e -> e.version == projectVersion, entries)
    if firstRegistration
      entry = ChangelogEntry(projectVersion, string(Dates.today()), "First registered version of $(package): $(project["description"]).")
    elseif !isempty(own)
      # its own entry, "# SparlectraDiagram 0.1.2 - date"
      entry = first(own)
    else
      # a package with a version count of its own (SparlectraBatch 0.1.1) has
      # no entry under its version: it takes the notes of the newest release,
      # the one it comes with
      if isnothing(idx)
        isempty(entries) && error("docs/src/changelog.md has no entry to take the notes of $(package) $(projectVersion) from.")
        release = first(entries)
        entry = ChangelogEntry(projectVersion, release.date, "Released with Sparlectra $(release.version).\n\n" * release.body)
      else
        entry = entries[idx]
      end
    end
  end
  isnothing(previous) && !firstRegistration && (previous = highestTaggedVersion(tags, prefix))
  checkSequentialVersion(entry.version, previous)

  breaking = !isnothing(previous) && isBreakingBump(previous, entry.version)
  if isnothing(previous) && !firstRegistration
    println("::warning::Neither the registry nor a vX.Y.Z tag gave a previous version; the release notes carry no breaking notice. If this bump IS breaking, AutoMerge will block the registry PR until you re-trigger with notes that mention \"breaking\".")
  elseif breaking
    println("::notice::Breaking bump $previous -> $(entry.version): the release notes state it, which is what AutoMerge requires.")
  end

  title = isempty(subdir) ? "JuliaRegistrator register v$(entry.version)" : "JuliaRegistrator register $(package) v$(entry.version)"
  trigger = isempty(subdir) ? "@JuliaRegistrator register" : "@JuliaRegistrator register subdir=$(subdir)"
  body = """
  $(trigger)

  Release notes:

  ## Version $(entry.version)
  Released $(entry.date)

  $(releaseNotesFor(entry, previous))
  """

  write(TITLE_FILE, title)
  write(BODY_FILE, body)
  write(BREAKING_FILE, breaking ? "true" : "false")

  println("Prepared registration issue for $(package) v$(entry.version): \"$title\"")
end

# Base.invokelatest: Julia 1.12 warns when a script entry point is called from
# a world older than its definition. The guard also lets a test include this
# file to exercise the helpers without creating an issue.
if abspath(PROGRAM_FILE) == @__FILE__
  Base.invokelatest(main, ARGS)
end