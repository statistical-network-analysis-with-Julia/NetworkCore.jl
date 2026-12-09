# Bipartite (two-mode) projection.
#
# The projection of a two-mode network onto one of its modes joins two vertices
# of that mode when they share a neighbour in the other mode. It is the sparse
# product B·D·Bᵀ with the diagonal removed (D = I for the shared-neighbour
# count, D = diag(1/(d_k − 1)) for Newman's collaboration weight; the ratio,
# Jaccard and min-overlap weights are the count rescaled once per edge).
#
# The method set is that of Python networkx's `bipartite.projection` module,
# and the values are pinned to networkx by `test/fixtures/bipartite_projection.toml`.
#
# ONE kernel serves every weight and both verbs: a row-wise Gustavson product
# read straight off the sorted adjacency lists of the backing graph, in two
# passes. The symbolic pass counts each row, so the output is allocated once at
# its exact size (no growing buffers, and an output too large for memory fails
# at one allocation, before any work); the numeric pass fills disjoint slices,
# which is what lets rows be computed on separate tasks with no stitching.
# Measured against `B * B'` from SparseArrays it is level on balanced sparse
# networks and about twice as fast, at a third of the memory, when a few
# vertices of the other mode have high degree (the affiliation-network case).
#
# Nothing here mutates `net.graph`; the lists are read, never written.

# --- weight kinds -------------------------------------------------------------
# Private singletons behind a function barrier: the `weight` keyword is a
# Symbol (or a function), `_projection_kind` turns it into one of these once,
# and the kernel specialises on it.

struct _ProjNone end
struct _ProjCount end
struct _ProjRatio
    n_other::Int
end
struct _ProjNewman end
struct _ProjJaccard end
struct _ProjMinOverlap end
struct _ProjGeneric{F, N}
    f::F
    net::N
    fname::String
end

const _PROJECTION_WEIGHTS = (:none, :count, :ratio, :newman, :jaccard, :min_overlap)

function _projection_kind(weight::Symbol, net, n_other::Int, fname)
    weight === :count && return _ProjCount()
    weight === :none && return _ProjNone()
    weight === :ratio && return _ProjRatio(n_other)
    weight === :newman && return _ProjNewman()
    weight === :jaccard && return _ProjJaccard()
    weight === :min_overlap && return _ProjMinOverlap()
    hint = weight === :overlap ?
        " (networkx's `overlap_weighted_projected_graph` is `:jaccard` by default " *
        "and `:min_overlap` with `jaccard=False`)" :
        weight === :collaboration ? " (Newman's collaboration weight is `:newman`)" : ""
    _unknown_projection_weight(weight, hint, fname)
end
# Anything else must be callable as `f(net, u, v)`; checked here so that a
# wrong value fails the same way whether or not the network has ties.
function _projection_kind(f, net, n_other::Int, fname)
    applicable(f, net, 1, 1) || _unknown_projection_weight(f, "", fname)
    return _ProjGeneric(f, net, String(fname))
end

@noinline _unknown_projection_weight(weight, hint, fname) = throw(ArgumentError(
    "$fname: unknown weight $(repr(weight))$hint; expected one of " *
    join(map(repr, _PROJECTION_WEIGHTS), ", ") *
    ", or a function `f(net, u, v)` returning the weight of the pair"))

# What one shared neighbour `k` adds to the accumulator of a pair; `dk` is the
# number of ties `k` sends (its degree on an undirected network).
_acc_type(::Any) = Int
_acc_type(::_ProjNewman) = Float64
@inline _contrib(::Any, dk::Int) = 1
# A neighbour with a single tie joins no pair on an undirected network. On a
# directed one it can (u → k → v with v its only successor) and networkx then
# records the pair with weight 0.0; so does this.
@inline _contrib(::_ProjNewman, dk::Int) = dk > 1 ? 1.0 / (dk - 1) : 0.0

# The weight of the pair u → v (original vertex ids), from its accumulator.
# `Aout[u]` are the ties `u` sends and `Ain[v]` those `v` receives (the same
# lists on an undirected network).
@inline _emit(::_ProjNone, acc, u, v, Aout, Ain) = true
@inline _emit(::_ProjCount, acc, u, v, Aout, Ain) = acc
@inline _emit(kd::_ProjRatio, acc, u, v, Aout, Ain) = acc / kd.n_other
@inline _emit(::_ProjNewman, acc, u, v, Aout, Ain) = acc
@inline function _emit(::_ProjJaccard, acc, u, v, Aout, Ain)
    @inbounds du, dv = length(Aout[u]), length(Ain[v])
    return acc / (du + dv - acc)
end
@inline function _emit(::_ProjMinOverlap, acc, u, v, Aout, Ain)
    @inbounds du, dv = length(Aout[u]), length(Ain[v])
    return acc / min(du, dv)
end
@inline function _emit(kd::_ProjGeneric, acc, u, v, Aout, Ain)
    val = kd.f(kd.net, u, v)
    (val isa Real && isfinite(val)) || _bad_projection_weight(kd.fname, u, v, val)
    return Float64(val)
end

@noinline _bad_projection_weight(fname, u, v, val) = throw(ArgumentError(
    "$fname: the weight function returned $(repr(val)) for the " *
    "pair ($u, $v); it must return a finite real number"))

# --- the kernel ---------------------------------------------------------------

# Run `body(state, rows)` over `1:n` in row chunks, with `state = init()` made
# once per task. Serial unless `threaded`; threaded chunks are claimed
# dynamically (row costs are heavy-tailed, and triangular on the half kernel,
# so one static chunk per task leaves most tasks idle). Each row is computed by
# exactly one task, so the result does not depend on the thread count.
function _projection_chunks(init::I, body::B, n::Int, threaded::Bool) where {I, B}
    nt = threaded ? Threads.nthreads() : 1
    if nt == 1 || n < 512
        body(init(), 1:n)
        return nothing
    end
    chunk = max(1, min(256, n ÷ (8 * nt)))
    next = Threads.Atomic{Int}(1)
    spawn_all(nt) do _
        state = init()
        while true
            lo = Threads.atomic_add!(next, chunk)
            lo > n && break
            body(state, lo:min(lo + chunk - 1, n))
        end
    end
    return nothing
end

# Number of distinct y reached from kept vertex x through A1 then A2 (y > x
# only when `half`, y ≠ x otherwise). `mark` is stamped with the local row.
@inline function _projection_count_row(mark::Vector{Int}, A1, A2, x::Int, off::Int, half::Bool)
    c = 0
    xl = x - off
    @inbounds for k in A1[x]
        Nk = A2[k]
        j = length(Nk)
        while j >= 1
            y = Int(Nk[j])
            j -= 1
            if half
                y <= x && break      # sorted list: only its tail has y > x
            elseif y == x
                continue
            end
            yl = y - off
            if mark[yl] != xl
                mark[yl] = xl
                c += 1
            end
        end
    end
    return c
end

# Fill row x of the output into `colv[lo:hi]` (sorted local indices) and
# `nzv[lo:hi]`. The accumulator `w` needs no reset: `mark` says which of its
# entries belong to this row. Per pair the contributions are added in
# ascending k (A1[x] is sorted), so floating-point sums have one fixed order.
function _projection_fill_row!(colv::Vector{Ti}, nzv::Vector{V}, w::Vector, mark::Vector{Int},
                               scratch::Vector{Ti}, kind::K, A1, A2, Aout, Ain,
                               x::Int, off::Int, nk::Int, half::Bool, transposed::Bool,
                               lo::Int, hi::Int) where {Ti, V, K}
    hi < lo && return nothing
    xl = x - off
    p = lo - 1
    @inbounds for k in A1[x]
        Nk = A2[k]
        c = _contrib(kind, length(Aout[k]))
        j = length(Nk)
        while j >= 1
            y = Int(Nk[j])
            j -= 1
            if half
                y <= x && break
            elseif y == x
                continue
            end
            yl = y - off
            if mark[yl] != xl
                mark[yl] = xl
                w[yl] = c
                p += 1
                colv[p] = yl % Ti
            else
                w[yl] += c
            end
        end
    end
    first_l = half ? xl + 1 : 1
    @inbounds if 2 * (hi - lo + 1) > nk - first_l + 1
        # A row dense relative to its span: read it off in order, no sort.
        p = lo
        for yl in first_l:nk
            mark[yl] == xl || continue
            y = yl + off
            colv[p] = yl % Ti
            nzv[p] = transposed ? _emit(kind, w[yl], y, x, Aout, Ain) :
                                  _emit(kind, w[yl], x, y, Aout, Ain)
            p += 1
        end
    else
        sort!(view(colv, lo:hi); scratch=scratch)
        for q in lo:hi
            yl = Int(colv[q])
            y = yl + off
            nzv[q] = transposed ? _emit(kind, w[yl], y, x, Aout, Ain) :
                                  _emit(kind, w[yl], x, y, Aout, Ain)
        end
    end
    return nothing
end

# Compressed sparse rows of the projection onto the kept vertices
# `off+1 : off+nk`, indexed locally `1:nk`. Row x lists the y reached through
# `A1[x]` then `A2[k]`:
#   * undirected:            A1 = A2 = fadj, `half` — the strict upper triangle;
#   * directed, rows u → v:  A1 = A2 = fadj;
#   * directed, columns:     A1 = A2 = badj, `transposed` — row v lists its
#     predecessors u, i.e. the CSC form of the same matrix.
# `Aout`/`Ain` (always fadj/badj) give the degrees the weights are defined on.
function _projection_csr(kind::K, A1, A2, Aout, Ain, off::Int, nk::Int, half::Bool,
                         transposed::Bool, ::Type{Ti}, ::Type{V}, threaded::Bool) where {K, Ti, V}
    rowptr = Vector{Int}(undef, nk + 1)
    rowptr[1] = 1
    _projection_chunks(() -> zeros(Int, nk),
                       (mark, rows) -> begin
                           for xl in rows
                               @inbounds rowptr[xl + 1] =
                                   _projection_count_row(mark, A1, A2, xl + off, off, half)
                           end
                       end, nk, threaded)
    @inbounds for xl in 1:nk
        rowptr[xl + 1] += rowptr[xl]
    end
    nnz = rowptr[nk + 1] - 1
    colv = Vector{Ti}(undef, nnz)
    nzv = Vector{V}(undef, nnz)
    W = _acc_type(kind)
    _projection_chunks(() -> (zeros(W, nk), zeros(Int, nk), Ti[]),
                       (state, rows) -> begin
                           w, mark, scratch = state
                           for xl in rows
                               @inbounds _projection_fill_row!(
                                   colv, nzv, w, mark, scratch, kind, A1, A2, Aout, Ain,
                                   xl + off, off, nk, half, transposed,
                                   rowptr[xl], rowptr[xl + 1] - 1)
                           end
                       end, nk, threaded)
    return rowptr, colv, nzv
end

# Strict upper triangle (CSR, sorted) → the full symmetric matrix in compressed
# form with sorted indices, in one sweep: when row u is reached, column u has
# already received every entry above the diagonal's row u (from rows < u, in
# ascending order), so its own row is appended after them.
function _projection_symmetrize(rowptr::Vector{Int}, colv::Vector{Ti}, nzv::Vector{V},
                                n::Int) where {Ti, V}
    ptr = zeros(Int, n + 1)
    @inbounds for u in 1:n
        ptr[u + 1] = rowptr[u + 1] - rowptr[u]
    end
    @inbounds for v in colv
        ptr[v + 1] += 1
    end
    ptr[1] = 1
    @inbounds for u in 1:n
        ptr[u + 1] += ptr[u]
    end
    next = ptr[1:n]
    idx = Vector{Ti}(undef, 2 * length(colv))
    val = Vector{V}(undef, 2 * length(colv))
    @inbounds for u in 1:n
        lo, hi = rowptr[u], rowptr[u + 1] - 1
        len = hi - lo + 1
        if len > 0
            copyto!(idx, next[u], colv, lo, len)
            copyto!(val, next[u], nzv, lo, len)
        end
        for q in lo:hi
            v = Int(colv[q])
            pv = next[v]
            idx[pv] = u % Ti
            val[pv] = nzv[q]
            next[v] = pv + 1
        end
    end
    return ptr, idx, val
end

# --- validation ---------------------------------------------------------------

# Returns (off, nk, n_other): the kept vertices are off+1 : off+nk.
function _projection_modes(net::Network, mode, fname)
    is_two_mode(net) || throw(ArgumentError(
        "$fname: the network is not two-mode, so it has no modes to project onto; " *
        "build a two-mode network with `network(n; bipartite=n₁)` or " *
        "`BipartiteNetwork(n₁, n₂)`"))
    (mode == 1 || mode == 2) || throw(ArgumentError(
        "$fname: mode must be 1 (project onto vertices 1:$(net.bipartite)) or 2 " *
        "(onto $(net.bipartite + 1):$(nv(net))) (got $(repr(mode)))"))
    k = net.bipartite::Int
    n = Int(nv(net))
    return mode == 1 ? (0, k, n - k) : (k, n - k, k)
end

# The kernel indexes its work vectors by neighbour id without bounds checks, so
# the two-mode invariant (every tie crosses the modes) is verified first: with
# sorted lists, one comparison per vertex and direction.
function _check_projection_adjacency(net::Network, fname)
    k = net.bipartite::Int
    g = net.graph
    ok = true
    @inbounds for lists in (g.fadjlist, g.badjlist)
        for x in 1:length(lists)
            l = lists[x]
            isempty(l) && continue
            ok &= x <= k ? first(l) > k : last(l) <= k
        end
    end
    ok || throw(ArgumentError(
        "$fname: the network has a tie within a mode, which a two-mode network " *
        "cannot hold (`net.graph` must never be mutated directly)"))
    return nothing
end

# networkx's directed projection follows two-paths u → k → v. A network coded
# in one direction only (actor → event, the usual coding) has none.
function _warn_one_way(net::Network, off::Int, nk::Int, fname)
    ne(net) == 0 && return nothing
    g = net.graph
    kept = (off + 1):(off + nk)
    sends = any(x -> !isempty(g.fadjlist[x]), kept)
    receives = any(x -> !isempty(g.badjlist[x]), kept)
    (sends && receives) && return nothing
    @warn "$fname: on a directed two-mode network the projection follows directed " *
          "two-paths u → k → v (as networkx does), and this network's ties all " *
          "run $(sends ? "from" : "to") the projected mode, so the projection is empty. " *
          "For the co-membership projection, build the network with `directed=false`."
    return nothing
end

# --- the two verbs ------------------------------------------------------------

"""
    bipartite_projection(net; mode=1, weight=:count, missing=:error, threaded=false) -> Network

Project a two-mode network onto one of its modes: the one-mode network on the
vertices of `mode` (1 = vertices `1:n₁`, 2 = the rest, renumbered from 1) in
which two vertices are tied when they share at least one neighbour in the
other mode. Isolates are kept. `net` is a two-mode [`Network`](@ref)
(`network(n; bipartite=n₁)`) or a [`BipartiteNetwork`](@ref).

`weight` chooses what the edge attribute `:weight` of the result holds. With
`c` the number of shared neighbours of `u` and `v`, and `d` a degree:

| `weight`       | value on the tie `u — v`                         | networkx                                              |
|:---------------|:-------------------------------------------------|:------------------------------------------------------|
| `:none`        | no attribute                                     | `projected_graph`                                     |
| `:count`       | `c` (an `Int`)                                   | `weighted_projected_graph`                            |
| `:ratio`       | `c / n_other`, `n_other` the other mode's size   | `weighted_projected_graph(ratio=True)`                |
| `:newman`      | `Σ 1/(d_k − 1)` over the shared neighbours `k`   | `collaboration_weighted_projected_graph`              |
| `:jaccard`     | `c / (d_u + d_v − c)`                            | `overlap_weighted_projected_graph`                    |
| `:min_overlap` | `c / min(d_u, d_v)`                              | `overlap_weighted_projected_graph(jaccard=False)`     |
| `f`            | `f(net, u, v)`, a finite real                    | `generic_weighted_projected_graph`                    |

A function `f` is called once per tied pair with the vertex ids of the
*original* network (on an undirected network once, with `u < v`); it may read
anything from `net`, including edge attributes. The built-in weights ignore
edge attributes, as networkx does. `:count` is also the multiplicity of
networkx's `multigraph=True` (this package has no parallel edges).

The result carries the vertex attributes of the projected mode and the
network attributes. Edge attributes of the two-mode ties and the missing-dyad
mask are not carried: a masked dyad makes the call an `ArgumentError` unless
`missing=:face` asks for the stored face values to be projected
(see [`require_observed`](@ref)).

**Directed** two-mode networks follow networkx: the result is directed, with
`u → v` when there is a two-path `u → k → v`; `c` counts those paths, `d_u` is
the out-degree of `u`, `d_v` the in-degree of `v` and `d_k` the out-degree of
`k`. A network whose ties all run one way (actor → event) therefore has an
empty projection, and a warning says so; use an undirected network for the
co-membership projection.

**Cost.** The work is `Σ d_k²` over the other mode, and one vertex of degree
`d` there creates `d(d−1)/2` ties. The structure is assembled directly from
sorted adjacency, but the weights go into the generic edge-attribute store,
which takes longer than computing them: pass `weight=:none` when only the
ties are needed, and use [`bipartite_projection_matrix`](@ref) for weights at
scale. `threaded=true` computes rows on `Threads.nthreads()` tasks; the result
is identical for any thread count (a weight function must then be safe to
call concurrently).

# Example
```julia
net = network(5; bipartite=3, directed=false)        # 3 actors, 2 events
add_edges!(net, [(1, 4), (2, 4), (3, 4), (1, 5), (2, 5)])

p = bipartite_projection(net)                        # actors, tied by shared events
nv(p), ne(p)                                         # (3, 3)
get_edge_attribute(p, :weight, 1, 2)                 # 2 — actors 1 and 2 share both events
get_edge_attribute(bipartite_projection(net; weight=:jaccard), :weight, 1, 3)   # 0.5

q = bipartite_projection(net; mode=2, weight=:newman)   # events 4, 5 become vertices 1, 2
get_edge_attribute(q, :weight, 1, 2)                 # 2.0

# any weight: here, the product of the two degrees
f = (net, u, v) -> degree(net, u) * degree(net, v)
get_edge_attribute(bipartite_projection(net; weight=f), :weight, 1, 3)          # 2.0
```
"""
function bipartite_projection(net::Network; mode::Integer=1, weight=:count,
                              missing::Symbol=:error, threaded::Bool=false)
    off, nk, n_other = _projection_modes(net, mode, "bipartite_projection")
    require_observed(net, missing; context="bipartite_projection")
    _check_projection_adjacency(net, "bipartite_projection")
    kind = _projection_kind(weight, net, n_other, "bipartite_projection")
    return _project_network(kind, net, off, nk, threaded)
end

function bipartite_projection(bnet::BipartiteNetwork; mode::Integer=1, weight=:count,
                              missing::Symbol=:error, threaded::Bool=false)
    return bipartite_projection(bnet.network; mode=mode, weight=weight,
                                missing=missing, threaded=threaded)
end

missing_policies(::typeof(bipartite_projection)) = (:error, :face)

_network_weight_type(::Any) = Float64
_network_weight_type(::_ProjNone) = Bool
_network_weight_type(::_ProjCount) = Int

function _project_network(kind::K, net::Network{T, D}, off::Int, nk::Int,
                          threaded::Bool) where {K, T, D}
    g = net.graph
    fadj, badj = g.fadjlist, g.badjlist
    V = _network_weight_type(kind)
    out = Network{T, D}(; n=nk)
    if D
        _warn_one_way(net, off, nk, "bipartite_projection")
        rowptr, colv, nzv = _projection_csr(kind, fadj, fadj, fadj, badj, off, nk,
                                            false, false, T, V, threaded)
        m = length(colv)
        new_f = Vector{Vector{T}}(undef, nk)
        indeg = zeros(Int, nk)
        @inbounds for u in 1:nk
            new_f[u] = colv[rowptr[u]:(rowptr[u + 1] - 1)]
        end
        @inbounds for v in colv
            indeg[v] += 1
        end
        new_b = Vector{Vector{T}}(undef, nk)
        @inbounds for v in 1:nk
            new_b[v] = sizehint!(T[], indeg[v])
        end
        @inbounds for u in 1:nk, q in rowptr[u]:(rowptr[u + 1] - 1)
            push!(new_b[colv[q]], u % T)      # u ascending: sorted for free
        end
        out.graph = SimpleDiGraph{T}(m, new_f, new_b)
    else
        # Undirected. The built-in weights are symmetric to the last bit (one
        # summation order, commutative degree terms), so the full rows are
        # computed and ARE the adjacency lists: twice the arithmetic of the
        # upper triangle, but no scatter to mirror it and independent rows. A
        # weight function is called once per pair (u < v), so there the upper
        # triangle is computed and mirrored.
        half = kind isa _ProjGeneric
        rowptr, colv, nzv = _projection_csr(kind, fadj, fadj, fadj, badj, off, nk,
                                            half, false, T, V, threaded)
        ptr, idx = rowptr, colv
        if half
            ptr, idx, _ = _projection_symmetrize(rowptr, colv,
                                                 Vector{Nothing}(undef, length(colv)), nk)
        end
        m = length(idx) ÷ 2
        new_f = Vector{Vector{T}}(undef, nk)
        new_b = Vector{Vector{T}}(undef, nk)
        @inbounds for u in 1:nk
            new_f[u] = idx[ptr[u]:(ptr[u + 1] - 1)]
            new_b[u] = copy(new_f[u])         # never an alias: add_edge! mutates both
        end
        out.graph = SimpleDiGraph{T}(2 * m, new_f, new_b)
    end

    if !(kind isa _ProjNone)
        # Keys are canonical by construction (u < v when undirected) and every
        # key is an edge, so the store is filled directly, once, at its size.
        wd = sizehint!(Dict{Tuple{T, T}, Any}(), m)
        @inbounds for u in 1:nk, q in rowptr[u]:(rowptr[u + 1] - 1)
            v = colv[q]
            (D || u < v) && (wd[(u % T, v)] = nzv[q])
        end
        out.edge_attrs[:weight] = wd
    end

    for (attr, vals) in net.vertex_attrs
        kept = Dict{T, Any}()
        for (v, val) in vals
            off < v <= off + nk && (kept[T(v - off)] = val)
        end
        isempty(kept) || (out.vertex_attrs[attr] = kept)
    end
    for (attr, val) in net.network_attrs
        out.network_attrs[attr] = val
    end
    return out
end

"""
    bipartite_projection_matrix(net; mode=1, weight=:count, missing=:error, threaded=false)
        -> SparseMatrixCSC{Float64, Int}

The weighted adjacency matrix of the projection of a two-mode network onto
`mode`, built directly in compressed sparse form: entry `[u, v]` is the weight
of the tie `u — v` (`u → v` on a directed network) under `weight`, exactly as
[`bipartite_projection`](@ref) defines it, with vertices of mode 2 renumbered
from 1. `weight=:none` gives the 0/1 adjacency matrix. The matrix is symmetric
for an undirected network and has no stored diagonal.

This is the fast path for weights: it skips the generic edge-attribute store
that dominates the cost of the `Network`-returning verb, and it is what
matrix-based measures should consume. Every tie is a stored entry, including
one whose weight is zero (a weight function may return 0; `:newman` can on a
directed network), so `nnz` counts ties — calling `dropzeros!` loses that.

For `weight=:count` on an undirected network this is `B * B'` with the
diagonal removed, `B = as_matrix(net)` the `n₁ × n₂` incidence matrix (R's
`B %*% t(B)` with `diag<-0`).

# Example
```julia
net = network(5; bipartite=3, directed=false)        # 3 actors, 2 events
add_edges!(net, [(1, 4), (2, 4), (3, 4), (1, 5), (2, 5)])

W = bipartite_projection_matrix(net)
Matrix(W)                    # [0 2 1; 2 0 1; 1 1 0]

B = as_matrix(net)           # 3 × 2 incidence matrix
C = B * B'
Matrix(W) == C .* (1 .- (1:3 .== (1:3)'))            # true — B·Bᵀ off the diagonal

bipartite_projection_matrix(net; mode=2, weight=:jaccard)[1, 2]   # 2/3
```
"""
function bipartite_projection_matrix(net::Network; mode::Integer=1, weight=:count,
                                     missing::Symbol=:error, threaded::Bool=false)
    off, nk, n_other = _projection_modes(net, mode, "bipartite_projection_matrix")
    require_observed(net, missing; context="bipartite_projection_matrix")
    _check_projection_adjacency(net, "bipartite_projection_matrix")
    kind = _projection_kind(weight, net, n_other, "bipartite_projection_matrix")
    return _project_matrix(kind, net, off, nk, threaded)
end

function bipartite_projection_matrix(bnet::BipartiteNetwork; mode::Integer=1, weight=:count,
                                     missing::Symbol=:error, threaded::Bool=false)
    return bipartite_projection_matrix(bnet.network; mode=mode, weight=weight,
                                       missing=missing, threaded=threaded)
end

missing_policies(::typeof(bipartite_projection_matrix)) = (:error, :face)

function _project_matrix(kind::K, net::Network{T, D}, off::Int, nk::Int,
                         threaded::Bool) where {K, T, D}
    g = net.graph
    fadj, badj = g.fadjlist, g.badjlist
    if D
        _warn_one_way(net, off, nk, "bipartite_projection_matrix")
        # Walking predecessors yields the columns directly: column v lists the
        # u with u → k → v, sorted — the CSC form, no transpose.
        colptr, rowval, nzval = _projection_csr(kind, badj, badj, fadj, badj, off, nk,
                                                false, true, Int, Float64, threaded)
    else
        # Full rows for the built-in weights (symmetric to the last bit, so
        # rows are columns); upper triangle mirrored for a weight function,
        # which is called once per pair. See `_project_network`.
        half = kind isa _ProjGeneric
        colptr, rowval, nzval = _projection_csr(kind, fadj, fadj, fadj, badj, off, nk,
                                                half, false, Int, Float64, threaded)
        if half
            colptr, rowval, nzval = _projection_symmetrize(colptr, rowval, nzval, nk)
        end
    end
    return SparseMatrixCSC{Float64, Int}(nk, nk, colptr, rowval, nzval)
end
