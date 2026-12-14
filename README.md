[![a](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![a](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/stfu-onad/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/rank.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![a](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/stfu-onad/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/reward.svg)](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

# Minimum Vertex Cover: Fast Exact Graph Kernel

Exact minimum vertex cover sizes for batches of undirected graphs with up to
40 vertices, in pure Python (standard library only).

A minimum vertex cover is the complement of a maximum independent set, and a
maximum independent set is a maximum clique of the complement graph. `main.py`
runs a bitmask branch-and-bound clique search on the complement: candidates
are coloured greedily (each colour class is a clique of the original graph,
so the colour count bounds any independent set), branches that cannot beat
the incumbent are pruned, and a least-degree greedy independent set seeds the
incumbent.

Entry for the make.fun bounty
[u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/competitions/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd).
