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

# file: src/block_lu.jl
# purpose: sparse LU with one 2x2 block per bus and a fixed elimination order
#          for the outage solver (batch/scenario/outage_solver.jl). The power
#          flow Jacobian has the block pattern of the admittance matrix, which an outage or
#          a PV/PQ switch does not change, so order and fill are determined
#          once per network and every later factorization is numbers only. A
#          change confined to a few buses refactorizes only the rows that
#          depend on them.

# a 2x2 block by rows: (a11, a12, a21, a22)
const _Block = NTuple{4,Float64}
const _ZERO_BLOCK = (0.0, 0.0, 0.0, 0.0)
const _UNIT_BLOCK = (1.0, 0.0, 0.0, 1.0)

@inline _block_mul(a::_Block, b::_Block)::_Block = (a[1] * b[1] + a[2] * b[3], a[1] * b[2] + a[2] * b[4], a[3] * b[1] + a[4] * b[3], a[3] * b[2] + a[4] * b[4])
@inline _block_sub_mul(c::_Block, a::_Block, b::_Block)::_Block = (c[1] - (a[1] * b[1] + a[2] * b[3]), c[2] - (a[1] * b[2] + a[2] * b[4]), c[3] - (a[3] * b[1] + a[4] * b[3]), c[4] - (a[3] * b[2] + a[4] * b[4]))

# a pivot block counts as singular when its determinant is this small
# against the product of its row maxima; the caller then leaves the case to
# the solver with numerical pivoting
const _BLOCK_PIVOT_TOL = 1.0e-13

"""
    BlockPattern

The sparsity of a block matrix by rows: the columns of row `i` are
`col[ptr[i]:ptr[i+1]-1]`, ascending. The pattern is structurally symmetric
and holds every diagonal block; `diag[i]` is its position.
"""
struct BlockPattern
  n::Int
  ptr::Vector{Int}
  col::Vector{Int}
  diag::Vector{Int}
end

"""
    BlockLuSymbolic

Elimination tree and fill of a [`BlockPattern`](@ref) that is already in
elimination order: `parent[i]` is the next row that depends on row `i` (0 at
a root), the rows of L are `lcol[lptr[i]:lptr[i+1]-1]`, those of U right of
the diagonal `ucol[uptr[i]:uptr[i+1]-1]`, both ascending.
"""
struct BlockLuSymbolic
  n::Int
  parent::Vector{Int}
  lptr::Vector{Int}
  lcol::Vector{Int}
  uptr::Vector{Int}
  ucol::Vector{Int}
end

"""
    BlockLuFactor

The numbers of one factorization on a [`BlockLuSymbolic`](@ref): the blocks
of L (unit diagonal) and U, and the inverses of the diagonal blocks of U.
"""
struct BlockLuFactor
  l::Vector{_Block}
  u::Vector{_Block}
  dinv::Vector{_Block}
end

BlockLuFactor(sym::BlockLuSymbolic) = BlockLuFactor(Vector{_Block}(undef, length(sym.lcol)), Vector{_Block}(undef, length(sym.ucol)), Vector{_Block}(undef, sym.n))
Base.copy(f::BlockLuFactor) = BlockLuFactor(copy(f.l), copy(f.u), copy(f.dinv))

# the factorization of the unit matrix: the start when only some rows are
# computed and the others are held, so that these do not enter
function _block_unit!(f::BlockLuFactor)
  fill!(f.l, _ZERO_BLOCK)
  fill!(f.u, _ZERO_BLOCK)
  fill!(f.dinv, _UNIT_BLOCK)
  return f
end

# The fill-reducing order of a symmetric pattern given as adjacency lists
# without the diagonal: the order CHOLMOD picks for the matrix with that
# pattern (a diagonally dominant one, so its factorization always exists).
function _block_elimination_order(adj::Vector{Vector{Int}})::Vector{Int}
  n = length(adj)
  rows = Int[]
  cols = Int[]
  vals = Float64[]
  for i in 1:n
    push!(rows, i)
    push!(cols, i)
    push!(vals, length(adj[i]) + 1.0)
    for j in adj[i]
      push!(rows, i)
      push!(cols, j)
      push!(vals, -1.0)
    end
  end
  return n == 0 ? Int[] : cholesky(Symmetric(sparse(rows, cols, vals, n, n))).p
end

# Elimination tree and fill of a pattern in elimination order. Row i of L
# holds every k < i that lies on a tree path from a nonzero column of row i
# towards i; U is its transpose, since the pattern is symmetric.
function BlockLuSymbolic(p::BlockPattern)
  n = p.n
  parent = zeros(Int, n)
  mark = zeros(Int, n)
  ancestor = zeros(Int, n)
  for i in 1:n, q in p.ptr[i]:(p.ptr[i+1]-1)
    k = p.col[q]
    # path compression: `ancestor` jumps to the highest known node
    while k != 0 && k < i
      next = ancestor[k]
      ancestor[k] = i
      next == 0 && (parent[k] = i)
      k = next
    end
  end
  lptr = Vector{Int}(undef, n + 1)
  lcol = Int[]
  ucount = zeros(Int, n)
  lptr[1] = 1
  for i in 1:n
    first_new = length(lcol) + 1
    mark[i] = i
    for q in p.ptr[i]:(p.ptr[i+1]-1)
      k = p.col[q]
      while k < i && mark[k] != i
        mark[k] = i
        push!(lcol, k)
        ucount[k] += 1
        k = parent[k]
      end
    end
    sort!(view(lcol, first_new:length(lcol)))
    lptr[i+1] = length(lcol) + 1
  end
  uptr = Vector{Int}(undef, n + 1)
  uptr[1] = 1
  for i in 1:n
    uptr[i+1] = uptr[i] + ucount[i]
  end
  ucol = Vector{Int}(undef, length(lcol))
  next = copy(uptr)
  for i in 1:n, q in lptr[i]:(lptr[i+1]-1)
    k = lcol[q]
    ucol[next[k]] = i
    next[k] += 1
  end
  return BlockLuSymbolic(n, parent, lptr, lcol, uptr, ucol)
end

# Factorize row i from the matrix values `a` on pattern `p`; `w` is a work
# row of n blocks. Returns false on a singular pivot block.
function _block_factor_row!(f::BlockLuFactor, sym::BlockLuSymbolic, p::BlockPattern, a::Vector{_Block}, w::Vector{_Block}, i::Int)::Bool
  l, u, dinv = f.l, f.u, f.dinv
  lptr, lcol, uptr, ucol = sym.lptr, sym.lcol, sym.uptr, sym.ucol
  @inbounds begin
    lr = lptr[i]:(lptr[i+1]-1)
    ur = uptr[i]:(uptr[i+1]-1)
    for q in lr
      w[lcol[q]] = _ZERO_BLOCK
    end
    for q in ur
      w[ucol[q]] = _ZERO_BLOCK
    end
    w[i] = _ZERO_BLOCK
    for q in p.ptr[i]:(p.ptr[i+1]-1)
      w[p.col[q]] = a[q]
    end
    for q in lr
      k = lcol[q]
      m = _block_mul(w[k], dinv[k])
      l[q] = m
      for r in uptr[k]:(uptr[k+1]-1)
        j = ucol[r]
        w[j] = _block_sub_mul(w[j], m, u[r])
      end
    end
    for q in ur
      u[q] = w[ucol[q]]
    end
    d = w[i]
    det = d[1] * d[4] - d[2] * d[3]
    scale = max(abs(d[1]), abs(d[2])) * max(abs(d[3]), abs(d[4]))
    # also false for a NaN
    abs(det) > _BLOCK_PIVOT_TOL * scale || return false
    dinv[i] = (d[4] / det, -d[2] / det, -d[3] / det, d[1] / det)
  end
  return true
end

# the given rows, ascending (1:n for the whole matrix); false on a singular
# pivot block
function _block_factor_rows!(f::BlockLuFactor, sym::BlockLuSymbolic, p::BlockPattern, a::Vector{_Block}, w::Vector{_Block}, rows::AbstractVector{Int})::Bool
  for i in rows
    _block_factor_row!(f, sym, p, a, w, i) || return false
  end
  return true
end

# The rows that depend on the rows and columns `changed`: these rows and
# everything above them in the elimination tree, ascending, into `rows`.
# `mark` is a work vector of n falses and is left that way.
function _block_dependent_rows!(rows::Vector{Int}, sym::BlockLuSymbolic, changed::Vector{Int}, mark::Vector{Bool})
  empty!(rows)
  for c in changed
    i = c
    while i != 0 && !mark[i]
      mark[i] = true
      push!(rows, i)
      i = sym.parent[i]
    end
  end
  sort!(rows)
  for i in rows
    mark[i] = false
  end
  return rows
end

# copy the rows `rows` of `src` to `dst`, the undo of a partial factorization
function _block_copy_rows!(dst::BlockLuFactor, src::BlockLuFactor, sym::BlockLuSymbolic, rows::Vector{Int})
  @inbounds for i in rows
    for q in sym.lptr[i]:(sym.lptr[i+1]-1)
      dst.l[q] = src.l[q]
    end
    for q in sym.uptr[i]:(sym.uptr[i+1]-1)
      dst.u[q] = src.u[q]
    end
    dst.dinv[i] = src.dinv[i]
  end
  return dst
end

# solve in place: `x` holds the right-hand side per bus and becomes the solution
function _block_solve!(x::Vector{NTuple{2,Float64}}, f::BlockLuFactor, sym::BlockLuSymbolic)
  l, u, dinv = f.l, f.u, f.dinv
  @inbounds for i in 1:sym.n
    s1, s2 = x[i]
    for q in sym.lptr[i]:(sym.lptr[i+1]-1)
      m = l[q]
      y1, y2 = x[sym.lcol[q]]
      s1 -= m[1] * y1 + m[2] * y2
      s2 -= m[3] * y1 + m[4] * y2
    end
    x[i] = (s1, s2)
  end
  @inbounds for i in sym.n:-1:1
    s1, s2 = x[i]
    for q in sym.uptr[i]:(sym.uptr[i+1]-1)
      m = u[q]
      y1, y2 = x[sym.ucol[q]]
      s1 -= m[1] * y1 + m[2] * y2
      s2 -= m[3] * y1 + m[4] * y2
    end
    d = dinv[i]
    x[i] = (d[1] * s1 + d[2] * s2, d[3] * s1 + d[4] * s2)
  end
  return x
end
