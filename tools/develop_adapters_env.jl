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

# file: tools/develop_adapters_env.jl
# purpose: makes the environment of lib/SparlectraAdapters take Sparlectra
#          from this checkout. The Project.toml of the adapters carries no
#          [sources] entry: in an installed package a relative path names
#          no package, and Pkg.test of SparlectraAdapters failed for every
#          user. The checkout records the path in the (untracked) manifest
#          instead, once per clone or work tree; the script does nothing
#          when the manifest already tracks this checkout.
# usage:   julia --startup-file=no tools/develop_adapters_env.jl [checkout]
import Pkg
import TOML

# the folder the manifest of `project` tracks Sparlectra from, nothing when
# there is no manifest yet or it takes Sparlectra from a registry (read as
# TOML: Pkg.dependencies throws on a project without a manifest)
function _tracked_sparlectra_path(project::AbstractString)
  manifest = joinpath(project, "Manifest.toml")
  isfile(manifest) || return nothing
  entries = get(get(TOML.parsefile(manifest), "deps", Dict{String,Any}()), "Sparlectra", Any[])
  isempty(entries) && return nothing
  path = get(first(entries), "path", nothing)
  path === nothing && return nothing
  full = isabspath(path) ? path : joinpath(project, path)
  return isdir(full) ? realpath(full) : nothing
end

function develop_adapters_env(root::AbstractString)
  root = realpath(root)
  project = joinpath(root, "lib", "SparlectraAdapters")
  isfile(joinpath(project, "Project.toml")) || error("develop_adapters_env: no lib/SparlectraAdapters/Project.toml under $(root)")
  if _tracked_sparlectra_path(project) == root
    println("develop_adapters_env: Sparlectra already from ", root)
    return nothing
  end
  Pkg.activate(project; io = devnull)
  # relative to the project, so a work tree with a copied manifest takes
  # its own checkout
  cd(project) do
    Pkg.develop(Pkg.PackageSpec(path = joinpath("..", "..")); io = devnull)
  end
  println("develop_adapters_env: Sparlectra from ", root, " recorded in lib/SparlectraAdapters/Manifest.toml")
  return nothing
end

develop_adapters_env(isempty(ARGS) ? joinpath(@__DIR__, "..") : ARGS[1])
