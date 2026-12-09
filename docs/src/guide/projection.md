# Two-Mode Projection

A two-mode (bipartite) network records ties between two kinds of vertices:
people and projects, actors and events, authors and papers, directors and
boards. Its **projection** onto one mode is the one-mode network of that
mode's vertices, in which two vertices are tied when they share at least one
neighbour in the other mode — people who worked on a common project, projects
with a common member.

NetworkCore.jl provides two functions:

| Function | Returns | Use it when |
|:---------|:--------|:------------|
| [`bipartite_projection`](@ref) | a one-mode [`Network`](@ref) | you want a network to analyse, plot or pass to another package |
| [`bipartite_projection_matrix`](@ref) | a sparse weight matrix | you want the weights, especially on a large network |

Both take the same keywords: `mode` (which mode to keep), `weight` (how to
weight a tie), `missing` (what to do about unobserved ties) and `threaded`.

## A first projection

Five people and four projects. In a two-mode network the first mode comes
first: people are vertices `1:5` and projects are vertices `6:9`.

```julia
using NetworkCore

net = network(9; bipartite=5, directed=false)
add_edges!(net, [(1, 6), (2, 6), (3, 6),      # Atlas: Ana, Ben, Cai
                 (1, 7), (2, 7),              # Birch: Ana, Ben
                 (3, 8), (4, 8),              # Comet: Cai, Dee
                 (4, 9)])                     # Delta: Dee alone
set_vertex_attribute!(net, :name, ["Ana", "Ben", "Cai", "Dee", "Eli",
                                   "Atlas", "Birch", "Comet", "Delta"])

people = bipartite_projection(net)
# Network{Int64}: undirected network
#   Vertices: 5
#   Edges: 4
#   Directed: false
#   Loops: false
#   Vertex attributes: name
#   Edge attributes: weight

[(src(e), dst(e)) for e in edges(people)]     # [(1, 2), (1, 3), (2, 3), (3, 4)]
get_edge_attribute(people, :weight, 1, 2)     # 2 — Ana and Ben share Atlas and Birch
degree(people)                                # [2, 2, 3, 1, 0]
```

Three things to notice:

- **Every vertex of the projected mode is kept.** Eli is on no project and is
  an isolate of the projection, not dropped from it.
- **A neighbour with a single tie creates nothing.** Delta has one member, so
  it ties nobody to anybody.
- **The weight is an edge attribute**, `:weight`, by default the number of
  shared neighbours.

!!! warning "Use `directed=false` for co-membership"
    `network(n; bipartite=n₁)` and `BipartiteNetwork(n₁, n₂)` are directed by
    default, and the projection of a directed network follows directed paths
    (see [Directed two-mode networks](@ref)). A network of memberships,
    attendance or authorship should be built with `directed=false`.

### The other mode

`mode=2` projects onto the second mode. Its vertices are renumbered from 1, in
order, and take their attributes with them:

```julia
projects = bipartite_projection(net; mode=2)
nv(projects), ne(projects)                               # (4, 3)
[get_vertex_attribute(projects, :name, v) for v in 1:4]  # ["Atlas", "Birch", "Comet", "Delta"]
get_edge_attribute(projects, :weight)
# Dict((1, 2) => 2, (1, 3) => 1, (3, 4) => 1)
#   Atlas–Birch share Ana and Ben, Atlas–Comet share Cai, Comet–Delta share Dee
```

| Original vertex | 6 (Atlas) | 7 (Birch) | 8 (Comet) | 9 (Delta) |
|:----------------|:---------:|:---------:|:---------:|:---------:|
| Vertex in `bipartite_projection(net; mode=2)` | 1 | 2 | 3 | 4 |

### What the result holds

| Of the two-mode network | In the projection |
|:------------------------|:------------------|
| Vertices of the projected mode | all kept, renumbered from 1 for `mode=2` |
| Their vertex attributes | carried over |
| Network attributes | carried over |
| Vertices of the other mode | consumed: they become the ties |
| Edge attributes of the two-mode ties | not carried; a [weight function](@ref "Your own weight") can use them |
| Directedness | kept: an undirected network projects to an undirected one |
| The missing-dyad mask | none; see [Missing data](@ref projection-missing) |

The projection is an independent, ordinary one-mode network. It never has
self-loops, and editing it does not touch the two-mode network.

## Choosing a weight

Two people who share one large project are tied by the count as strongly as
two who share one small one, and a person on many projects collects many
ties. The alternative weights correct for that in different ways. They are
those of Python networkx's `bipartite.projection` module, and the values are
tested against networkx 3.7 number for number.

In the formulas, `c` is the number of neighbours `u` and `v` share, `d_u` and
`d_v` are their degrees in the two-mode network, and `d_k` is the degree of a
shared neighbour `k`.

| `weight` | Weight of the tie `u — v` | Reads as |
|:---------|:--------------------------|:---------|
| `:none` | no `:weight` attribute | are they tied at all? |
| `:count` (default) | `c` | how many neighbours they share |
| `:ratio` | `c / n_other` | what share of the other mode they share |
| `:newman` | `Σ 1/(d_k − 1)` over shared `k` | shared neighbours, small ones counting more |
| `:jaccard` | `c / (d_u + d_v − c)` | shared neighbours out of all either has |
| `:min_overlap` | `c / min(d_u, d_v)` | shared neighbours out of the smaller set |
| a function | `f(net, u, v)` | anything you define |

On the example, for the four ties of the people projection:

| Tie | Shared projects | `:count` | `:ratio` | `:newman` | `:jaccard` | `:min_overlap` |
|:----|:----------------|---------:|---------:|----------:|-----------:|---------------:|
| Ana — Ben | Atlas, Birch | 2 | 0.5  | 1.5 | 1.0   | 1.0 |
| Ana — Cai | Atlas        | 1 | 0.25 | 0.5 | 0.333 | 0.5 |
| Ben — Cai | Atlas        | 1 | 0.25 | 0.5 | 0.333 | 0.5 |
| Cai — Dee | Comet        | 1 | 0.25 | 1.0 | 0.333 | 0.5 |

```julia
p = bipartite_projection(net; weight=:newman)
get_edge_attribute(p, :weight, 1, 2)      # 1.5
get_edge_attribute(p, :weight, 3, 4)      # 1.0
```

### `:count`

The number of shared neighbours. It is the off-diagonal of `B * B'` for the
incidence matrix `B`, igraph's `multiplicity`, and the number of parallel
edges networkx's `multigraph=True` would create. It is stored as an `Int`.

Use it when the raw amount of joint activity is what matters, and remember
that it grows with the activity of both vertices.

### `:ratio`

The count divided by the number of vertices in the other mode — here 4
projects, so Ana and Ben, who share 2, have weight 0.5. Vertices of the other
mode with no ties still count in the denominator. It puts projections of
networks with different numbers of events on one scale; within one network it
is the count rescaled by a constant.

### `:newman`

Newman's (2001) collaboration weight. A shared neighbour with `d_k` ties
contributes `1/(d_k − 1)`: each member of a project divides its attention
among the other `d_k − 1` members. Cai and Dee share only Comet, but Comet has
two members, so it contributes `1/(2 − 1) = 1`; Ana and Cai share Atlas, which
has three, so it contributes `1/(3 − 1) = 0.5`. A person's weights sum to the
number of projects they share with at least one other person.

Use it when a small joint activity is stronger evidence of a relationship
than a large one — co-authorship is the original case.

### `:jaccard` and `:min_overlap`

Both rescale the count by how many neighbours the two vertices have, and both
lie in `(0, 1]`.

- **`:jaccard`** divides by the size of the union. Ana and Ben are on exactly
  the same projects, so their weight is 1. Ana and Cai share 1 of the 3
  projects either is on.
- **`:min_overlap`** divides by the smaller of the two degrees, so it is 1
  whenever one vertex's neighbours are a subset of the other's. Cai (2
  projects) and Dee (2 projects) share 1: weight 0.5.

Use them to compare the *similarity* of two vertices' memberships rather than
the volume of their joint activity.

### `:none`

The ties only, with no edge attribute. It is the cheapest form of
`bipartite_projection`, because no weights are stored (see
[Performance](@ref projection-performance)).

```julia
plain = bipartite_projection(net; weight=:none)
list_edge_attributes(plain)               # Symbol[]
```

### Your own weight

Any function `f(net, u, v)` returning a finite real number can be the weight.
It is called **once for each tied pair**, with the vertex ids of the
*original* two-mode network (`u < v` on an undirected network), and may read
anything from it. Pairs that share no neighbour are never passed to it and
are never tied.

The built-in weights ignore edge attributes; a function is how to use them.
Here each membership records hours worked, and a pair is weighted by the
hours they overlapped:

```julia
set_edge_attribute!(net, :hours,
    Dict((1, 6) => 10.0, (2, 6) => 4.0, (3, 6) => 6.0, (1, 7) => 8.0,
         (2, 7) => 8.0, (3, 8) => 5.0, (4, 8) => 9.0, (4, 9) => 3.0))

shared_hours = (net, u, v) ->
    sum(min(get_edge_attribute(net, :hours, u, k), get_edge_attribute(net, :hours, v, k))
        for k in intersect(neighbors(net, u), neighbors(net, v)))

ph = bipartite_projection(net; weight=shared_hours)
get_edge_attribute(ph, :weight, 1, 2)     # 12.0 = min(10, 4) on Atlas + min(8, 8) on Birch
get_edge_attribute(ph, :weight, 3, 4)     # 5.0  = min(5, 9) on Comet
```

Weights that are not built in are one line each:

```julia
# cosine similarity of the two membership vectors
cosine = (net, u, v) ->
    length(intersect(neighbors(net, u), neighbors(net, v))) /
    sqrt(degree(net, u) * degree(net, v))
bipartite_projection_matrix(net; weight=cosine)[1, 3]     # 0.5

# resource allocation: a shared neighbour with d ties contributes 1/d
resource = (net, u, v) ->
    sum(1 / degree(net, k) for k in intersect(neighbors(net, u), neighbors(net, v)))
bipartite_projection_matrix(net; weight=resource)[1, 2]   # 0.8333 = 1/3 + 1/2
```

!!! note "What a weight function must respect"
    - It must return a finite real number; anything else is an
      `ArgumentError` naming the pair.
    - On an undirected network it is called once per pair, so the value is
      the weight of the tie in both directions.
    - Returning `0` does not remove the tie: the pair shares a neighbour, so
      it is tied, with weight zero.
    - It is slower than a built-in weight, which is computed from running
      counts. With `threaded=true` it is called from several tasks at once.

## The weight matrix

`bipartite_projection_matrix` returns the weights as a
`SparseMatrixCSC{Float64, Int}` without building a network. Entry `[u, v]` is
the weight of the tie between `u` and `v`.

```julia
using SparseArrays

W = bipartite_projection_matrix(net)
Matrix(W)
# 5×5 Matrix{Float64}:
#  0.0  2.0  1.0  0.0  0.0
#  2.0  0.0  1.0  0.0  0.0
#  1.0  1.0  0.0  1.0  0.0
#  0.0  0.0  1.0  0.0  0.0
#  0.0  0.0  0.0  0.0  0.0

nnz(W)                      # 8 — each of the 4 ties, in both triangles
vec(sum(W; dims=2))         # [3.0, 3.0, 3.0, 1.0, 0.0] — weighted degree (strength)
```

- It is **symmetric** for an undirected network.
- It has **no diagonal**. The matrix product `B * B'` puts each vertex's degree
  on the diagonal; the projection does not, because a vertex is not tied to
  itself.
- **Every tie is a stored entry**, including one whose weight is zero, so
  `nnz(W)` is the number of ties (twice that, for an undirected network). Do
  not call `dropzeros!` if you rely on that.
- `weight=:none` gives the 0/1 adjacency matrix of the projection.

The same matrix is what `as_matrix` returns for the projected network, so the
two functions can be mixed freely:

```julia
as_matrix(people; attr=:weight) == Matrix(W)            # true
```

and a weight matrix can be turned back into a network:

```julia
J = bipartite_projection_matrix(net; weight=:jaccard)
q = network_from_matrix(Matrix(J); directed=false)
get_edge_attribute(q, :weight, 1, 2)                    # 1.0
```

## Working with a projection

The result is a `Network`, so everything in the package and in Graphs.jl
applies to it.

```julia
using Graphs

connected_components(people)              # [[1, 2, 3, 4], [5]]
degree(people)                            # [2, 2, 3, 1, 0]
```

### Keeping the strong ties

A projection is often thresholded: keep the ties whose weight reaches some
level. From the network:

```julia
strong = network(nv(people); directed=false)
for ((u, v), w) in get_edge_attribute(people, :weight)
    w >= 2 && add_edge!(strong, u, v)
end
ne(strong)                                # 1 — only Ana — Ben
```

or from the matrix, which is the better route on a large network:

```julia
J = bipartite_projection_matrix(net; weight=:jaccard)
I, K, V = findnz(J)
[(i, k) for (i, k, v) in zip(I, K, V) if i < k && v >= 0.5]    # [(1, 2)]
```

### Part of a mode

To project some vertices of a mode only, project the mode and take the
induced subgraph (weights are edge attributes, so they come along):

```julia
sub = get_induced_subgraph(people, [1, 2, 3])
ne(sub)                                   # 3
```

## Directed two-mode networks

On a directed two-mode network the projection is directed and follows
networkx: `u → v` when there is a directed two-path `u → k → v`.

```julia
d = network(5; bipartite=3, directed=true)       # vertices 1:3 and 4:5
add_edges!(d, [(1, 4), (4, 2), (4, 3), (2, 5), (5, 1)])

pd = bipartite_projection(d)
[(src(e), dst(e)) for e in edges(pd)]            # [(1, 2), (1, 3), (2, 1)]
```

`1 → 4 → 2` and `1 → 4 → 3` give `1 → 2` and `1 → 3`; `2 → 5 → 1` gives
`2 → 1`. There is no `3 → 1`, because 3 sends nothing.

The quantities in the weight formulas become directional:

| Symbol | On an undirected network | On a directed network |
|:-------|:-------------------------|:----------------------|
| `c` | neighbours `u` and `v` share | two-paths `u → k → v`: successors of `u` that are predecessors of `v` |
| `d_u` | degree of `u` | out-degree of `u` |
| `d_v` | degree of `v` | in-degree of `v` |
| `d_k` | degree of `k` | out-degree of `k` |

Two consequences follow from these definitions, both as in networkx:

- `u → v` and `v → u` are separate ties and can carry different weights, so
  the weight matrix is not symmetric.
- With `:newman`, a two-path through a vertex whose only outgoing tie is the
  one to `v` contributes `0`, so a tie can exist with weight exactly zero.

!!! warning "A network coded in one direction has an empty projection"
    If every tie runs from the first mode to the second — the usual way to
    type in a membership list — there is no two-path from one first-mode
    vertex to another, and the projection has no ties. The call warns when
    that is why the result is empty:

    ```julia
    oneway = network(5; bipartite=3)                 # directed by default
    add_edges!(oneway, [(1, 4), (2, 4), (3, 5)])
    ne(bipartite_projection(oneway))                 # 0, with a warning
    ```

    To project co-membership, rebuild the network without directions:

    ```julia
    und = network(nv(oneway); bipartite=oneway.bipartite, directed=false)
    add_edges!(und, unique([minmax(src(e), dst(e)) for e in edges(oneway)]))
    ne(bipartite_projection(und))                    # 1 — vertices 1 and 2 share 4
    ```

## [Missing data](@id projection-missing)

A two-mode tie whose status is unobserved (see [Missing Data](missing_data.md))
is not a tie that is absent. Projecting its stored face value would decide,
silently, every projected tie that runs through it, so both functions refuse a
network with masked dyads:

```julia
m = copy(net)
set_missing_dyad!(m, 5, 6)                # was Eli on Atlas? not recorded
bipartite_projection(m)
# ERROR: ArgumentError: bipartite_projection does not support missing (unobserved)
# dyads, but the network has 1 masked dyad. ...
```

`missing=:face` projects the stored values on request. The projection carries
no mask: which projected ties an unobserved membership would have changed is a
modelling question, not something to encode as a flag.

```julia
ne(bipartite_projection(m; missing=:face))        # 4
```

## Common mistakes

| What happens | Why | What to do |
|:-------------|:----|:-----------|
| The projection has no ties, with a warning | the two-mode network is directed and its ties all run one way | build it with `directed=false` |
| `the network is not two-mode` | the network was created without `bipartite=` | `network(n; bipartite=n₁)` or `BipartiteNetwork(n₁, n₂)` |
| `unknown weight :overlap` | networkx's "overlap" family has two members | `:jaccard` or `:min_overlap` |
| Vertex 7 of the original is vertex 2 of the result | `mode=2` renumbers from 1 | subtract `n₁`; names travel as vertex attributes |
| Adding weights to `:none` later | no `:weight` attribute was stored | project again with a weight, or use the matrix |
| The projection is far larger than the two-mode network | one vertex of the other mode with `d` ties creates `d(d − 1)/2` ties | [estimate the size first](@ref projection-performance) |

## [Performance](@id projection-performance)

The projection is the sparse product `B·D·Bᵀ` without its diagonal. It is
computed row by row from the network's sorted adjacency lists in two passes:
the first counts each row, so the result is allocated once at its exact size;
the second fills it.

### How large will it be?

Cost and size are governed by the degrees of the *other* mode: a vertex there
with `d` ties joins `d(d − 1)/2` pairs. Their sum is an upper bound on the
number of projected ties (pairs joined by several neighbours are counted
once in the projection), and it is cheap to compute before projecting:

```julia
k = net.bipartite
sum(d -> d * (d - 1) ÷ 2, degree(net, v) for v in k+1:nv(net))   # 5 ≥ 4 ties onto mode 1
sum(d -> d * (d - 1) ÷ 2, degree(net, v) for v in 1:k)           # 4 ≥ 3 ties onto mode 2
```

A single event with 10,000 participants creates 50 million ties on its own.
When the bound is far beyond what you can store, the projection is the wrong
tool: analyse the two-mode network directly, or remove the largest events
first and say so.

### Which function, which weight

- **`bipartite_projection_matrix` is the fast path for weights.** A network
  stores edge attributes in a general-purpose dictionary; filling it takes
  longer than computing the weights. The matrix is built directly in
  compressed form.
- **`weight=:none` is the fast path for a network.** It stores no weights.
- **`threaded=true`** computes rows on `Threads.nthreads()` tasks (start Julia
  with `-t 4` or `-t auto`). The result is identical, bit for bit, for any
  number of threads. It is off by default so that the function does not start
  tasks underneath code that is already threaded.

Indicative timings on one machine (Julia 1.13; your numbers will differ, and
run-to-run variation is about 15%):

| Two-mode network | Projected ties | Matrix | Matrix, 4 threads | SparseArrays `B * B'` | Network, `:none` | Network, `:count` |
|:-----------------|---------------:|-------:|------------------:|----------------------:|-----------------:|------------------:|
| 10⁴ × 10⁴, degree 5 | 0.12 M | 4.7 ms | 1.7 ms | 3.5 ms | 5 ms | 7.5 ms |
| 10⁵ × 10⁵, degree 10 | 5.0 M | 260–300 ms | 72–78 ms | 225 ms | 310–350 ms | 590–600 ms |
| 2·10⁴ × 5·10³ plus 20 events of 1,000 | 10.2 M | 150–185 ms | 41–58 ms | 382 ms | 175–210 ms | 685–720 ms |

On balanced sparse networks one thread is level with, or a little behind, the
general sparse matrix product. When a few vertices of the other mode have
high degree — the usual shape of affiliation data — it is about twice as fast
and allocates a third as much.

## Coming from another package

| | NetworkCore.jl |
|:--|:--|
| **networkx** `projected_graph(B, nodes)` | `bipartite_projection(net; weight=:none)` |
| `weighted_projected_graph(B, nodes)` | `bipartite_projection(net)` |
| `weighted_projected_graph(B, nodes, ratio=True)` | `bipartite_projection(net; weight=:ratio)` |
| `collaboration_weighted_projected_graph(B, nodes)` | `bipartite_projection(net; weight=:newman)` |
| `overlap_weighted_projected_graph(B, nodes)` | `bipartite_projection(net; weight=:jaccard)` |
| `overlap_weighted_projected_graph(B, nodes, jaccard=False)` | `bipartite_projection(net; weight=:min_overlap)` |
| `generic_weighted_projected_graph(B, nodes, f)` | `bipartite_projection(net; weight=(net, u, v) -> ...)` |
| `projected_graph(B, nodes, multigraph=True)` | `weight=:count` is the multiplicity; there are no parallel edges |
| **igraph** `bipartite_projection(g, multiplicity=TRUE)` | `bipartite_projection(net)` and `bipartite_projection(net; mode=2)` |
| **R** `B %*% t(B)` with `diag(.) <- 0` | `bipartite_projection_matrix(net)` |
| **R** `t(B) %*% B` with `diag(.) <- 0` | `bipartite_projection_matrix(net; mode=2)` |

Differences worth knowing when translating:

- networkx's `nodes` argument is replaced by `mode=1` or `mode=2`: a whole
  mode is projected. networkx with a partial `nodes` list also changes the
  `ratio` denominator; here it is always the size of the other mode.
- A weight function receives `(net, u, v)` with `u < v` once per undirected
  pair. networkx calls it for both orders and keeps the last value, so an
  asymmetric function gives an order-dependent result there.
- On a directed two-mode network NetworkCore.jl follows networkx and uses the
  directions; the R matrix idiom on `as_matrix(net)` does not (the incidence
  matrix holds only the ties from the first mode to the second).

## How it is tested

- **Against networkx.** `test/fixtures/bipartite_projection.toml` holds the
  output of networkx 3.7 for every method, on both modes of seven networks
  (hand-built and seeded random, undirected and directed), generated by the
  checked-in `test/fixtures/py/bipartite_projection.py`. Both functions are
  compared with it.
- **Against the definition.** On 120 random networks, including empty modes
  and `Int32` vertex ids, every weight is compared with a brute-force
  computation from neighbour sets, the assembled network with one built edge
  by edge, and the threaded result with the serial one.
- **Against the matrix product.** Undirected counts equal `B * B'` off the
  diagonal on networks of several thousand vertices.

## A caution on interpretation

A projection discards which neighbour tied which pair. Every event with `d`
participants becomes a clique of `d` vertices, so projections are dense in
patches and have high clustering by construction — in the example Ana and Ben
have a local clustering coefficient of 1 only because of Atlas. Clustering,
degree and centrality in a projection therefore describe the two-mode
structure as much as any tendency of people to form ties, and conclusions
about the latter need a comparison that accounts for it (Latapy, Magnien &
Del Vecchio 2008; Opsahl 2013). The weights above reduce the distortion from
large events; they do not remove it.

## References

- Borgatti, S. P. & Halgin, D. S. (2011). Analyzing affiliation networks. In
  J. Scott & P. J. Carrington (eds.), *The SAGE Handbook of Social Network
  Analysis*, 417–433.
- Hagberg, A., Schult, D. & Swart, P. (2008). Exploring network structure,
  dynamics, and function using NetworkX. *Proceedings of the 7th Python in
  Science Conference*, 11–15.
- Latapy, M., Magnien, C. & Del Vecchio, N. (2008). Basic notions for the
  analysis of large two-mode networks. *Social Networks* 30(1), 31–48.
- Newman, M. E. J. (2001). Scientific collaboration networks. II. Shortest
  paths, weighted networks, and centrality. *Physical Review E* 64, 016132.
- Opsahl, T. (2013). Triadic closure in two-mode networks: Redefining the
  global and local clustering coefficients. *Social Networks* 35(2), 159–167.
