# Golden fixture: networkx's `bipartite.projection` module on small two-mode
# networks, so that NetworkCore.jl's `bipartite_projection` and
# `bipartite_projection_matrix` are pinned to the reference implementation they
# take their method set from, number for number.
#
# Covers every method networkx offers, on both modes, undirected and directed:
#   count        weighted_projected_graph
#   ratio        weighted_projected_graph(ratio=True)
#   newman       collaboration_weighted_projected_graph
#   jaccard      overlap_weighted_projected_graph
#   min_overlap  overlap_weighted_projected_graph(jaccard=False)
#   generic      generic_weighted_projected_graph with the weight function
#                out_degree(u) * out_degree(v) / 2  (Julia: the same, through
#                `weight = (net, u, v) -> ...`)
# `projected_graph` (Julia `weight=:none`) is checked to have the same ties as
# every weighted method, and `projected_graph(multigraph=True)` to have exactly
# `count` parallel edges per tie (Julia has no multigraph; `:count` is that
# multiplicity); both are asserted here rather than recorded twice.
#
# Networks (vertices 1..n, mode 1 = 1..k):
#   U1, U2  hand-built undirected, with isolates in both modes (U1)
#   D1      directed, every arc mode 1 -> mode 2: networkx follows directed
#           two-paths, so every projection is EMPTY
#   D2      directed with arcs both ways; has a Newman weight of exactly 0
#           (a two-path through a vertex of out-degree 1) and asymmetric ties
#   D3      D1 with every arc reciprocated
#   R1, R2  seeded random undirected / directed networks
#
# Needs networkx only. Regenerate from the package root:
#
#   uv run --with networkx==3.7 python test/fixtures/py/bipartite_projection.py \
#       > test/fixtures/bipartite_projection.toml

import datetime
import platform
import random

import networkx as nx
from networkx.algorithms import bipartite

SEED = 20261209


def build(n, k, directed, edges):
    B = nx.DiGraph() if directed else nx.Graph()
    B.add_nodes_from(range(1, n + 1))
    B.add_edges_from(edges)
    return B


def random_case(rng, n, k, directed, p):
    edges = []
    for u in range(1, k + 1):
        for v in range(k + 1, n + 1):
            if rng.random() < p:
                edges.append((u, v))
            if directed and rng.random() < p:
                edges.append((v, u))
    return edges


def half_degree_product(B, u, v):
    out = B.out_degree if B.is_directed() else B.degree
    return out(u) * out(v) / 2


rng = random.Random(SEED)
cases = [
    ("U1", 8, 4, False, [(1, 5), (2, 5), (3, 5), (1, 6), (2, 6), (3, 7)]),
    ("U2", 7, 3, False, [(1, 4), (1, 5), (1, 6), (2, 4), (2, 5), (3, 5), (3, 6), (3, 7)]),
    ("D1", 6, 3, True, [(1, 4), (2, 4), (2, 5), (3, 5)]),
    ("D2", 7, 4, True, [(1, 5), (5, 2), (5, 3), (2, 5), (2, 6), (6, 1), (3, 6), (6, 3),
                        (1, 7), (7, 4), (4, 7)]),
    ("D3", 6, 3, True, [(1, 4), (4, 1), (2, 4), (4, 2), (2, 5), (5, 2), (3, 5), (5, 3)]),
    ("R1", 21, 12, False, random_case(rng, 21, 12, False, 0.3)),
    ("R2", 18, 10, True, random_case(rng, 18, 10, True, 0.25)),
]

METHODS = [
    ("count", lambda B, nodes: bipartite.weighted_projected_graph(B, nodes)),
    ("ratio", lambda B, nodes: bipartite.weighted_projected_graph(B, nodes, ratio=True)),
    ("newman", lambda B, nodes: bipartite.collaboration_weighted_projected_graph(B, nodes)),
    ("jaccard", lambda B, nodes: bipartite.overlap_weighted_projected_graph(B, nodes)),
    ("min_overlap",
     lambda B, nodes: bipartite.overlap_weighted_projected_graph(B, nodes, jaccard=False)),
    ("generic",
     lambda B, nodes: bipartite.generic_weighted_projected_graph(
         B, nodes, weight_function=half_degree_product)),
]


def pairs_of(G):
    if G.is_directed():
        return sorted(G.edges())
    return sorted(tuple(sorted(e)) for e in G.edges())


def flat(pairs):
    return "[" + ", ".join(str(x) for p in pairs for x in p) + "]"


def floats(xs):
    return "[" + ", ".join(repr(float(x)) for x in xs) + "]"


print('name = "bipartite_projection"')
print()
print("[provenance]")
print(f'python_version = "{platform.python_version()}"')
print(f'networkx_version = "{nx.__version__}"')
print(f"seed = {SEED}")
print('script = "test/fixtures/py/bipartite_projection.py"')
print(f'date = "{datetime.date.today().isoformat()}"')
print('dataset = "hand-built and seeded random two-mode networks (see script)"')
print()
print("[tolerance]")
print("# Counts are integers and ratio / jaccard / min_overlap one division of two")
print("# integers; newman is a sum of reciprocals that networkx adds in set order.")
print("default = 1e-12")
print()
print("[values]")
print("# <case>_edges and <case>_m<mode>_pairs are flat lists of (u, v) pairs in the")
print("# ORIGINAL vertex ids; the weights follow the order of the pairs.")
print(f"cases = [{', '.join(repr(c[0]) for c in cases).replace(chr(39), chr(34))}]")
for name, n, k, directed, edges in cases:
    B = build(n, k, directed, edges)
    print()
    print(f"{name}_n = {n}")
    print(f"{name}_k = {k}")
    print(f"{name}_directed = {'true' if directed else 'false'}")
    print(f"{name}_edges = {flat(edges)}")
    for mode, nodes in ((1, list(range(1, k + 1))), (2, list(range(k + 1, n + 1)))):
        plain = bipartite.projected_graph(B, nodes)
        pairs = pairs_of(plain)
        assert sorted(plain.nodes()) == nodes
        print(f"{name}_m{mode}_pairs = {flat(pairs)}")
        multi = bipartite.projected_graph(B, nodes, multigraph=True)
        for key, method in METHODS:
            G = method(B, nodes)
            assert pairs_of(G) == pairs, (name, mode, key)
            w = [G[u][v]["weight"] for u, v in pairs]
            if key == "count":
                assert w == [multi.number_of_edges(u, v) for u, v in pairs]
            print(f"{name}_m{mode}_{key} = {floats(w)}")
