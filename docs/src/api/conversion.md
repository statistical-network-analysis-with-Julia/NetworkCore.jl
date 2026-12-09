# Conversion & I/O API Reference

This page documents all conversion and I/O functions in NetworkCore.jl.

## Network to Matrix

### as\_matrix

```@docs
as_matrix
```

### as\_adjacency\_matrix

```@docs
as_adjacency_matrix
```

## Network to Edge List

### as\_edgelist

```@docs
as_edgelist
```

## Network to DataFrame

### as\_dataframe

```@docs
as_dataframe
```

## Matrix to Network

### network\_from\_matrix

```@docs
network_from_matrix
```

## Edge List to Network

### network\_from\_edgelist

```@docs
network_from_edgelist
```

## DataFrame to Network

### network\_from\_dataframe

```@docs
network_from_dataframe
```

## Two-Mode Projection

The one-mode network, or its sparse weight matrix, of the vertices of one mode
of a two-mode network, tied by the neighbours they share in the other. The
[Two-Mode Projection](../guide/projection.md) guide explains the weights with
worked values, directed networks, and performance.

| Keyword | Default | Meaning |
|:--------|:--------|:--------|
| `mode` | `1` | the mode to keep: `1` (vertices `1:n₁`) or `2` (the rest, renumbered from 1) |
| `weight` | `:count` | `:none`, `:count`, `:ratio`, `:newman`, `:jaccard`, `:min_overlap`, or a function `f(net, u, v)` |
| `missing` | `:error` | `:error` refuses a network with masked dyads; `:face` projects the stored values |
| `threaded` | `false` | compute rows on `Threads.nthreads()` tasks; the result does not depend on the thread count |

Both functions accept a two-mode [`Network`](@ref) or a
[`BipartiteNetwork`](@ref), and both throw an `ArgumentError` on a one-mode
network, a `mode` other than 1 or 2, an unknown `weight`, or a weight function
that does not return a finite real number.

### bipartite\_projection

```@docs
bipartite_projection
```

### bipartite\_projection\_matrix

```@docs
bipartite_projection_matrix
```

## Pajek I/O

### read\_pajek

```@docs
read_pajek
```

### write\_pajek

```@docs
write_pajek
```

## GraphML

### write\_graphml

```@docs
write_graphml
```

## CSV Edge List

### write\_edgelist\_csv

```@docs
write_edgelist_csv
```
