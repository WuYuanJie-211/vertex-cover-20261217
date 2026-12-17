# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun competition](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/WuYuanJie-211/vertex-cover-20261217/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/WuYuanJie-211/vertex-cover-20261217/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Exact minimum vertex cover sizes for batches of up to 64 undirected
graphs of up to 40 vertices, in pure Python (standard library only).
The program reads `/input/<id>.in` and writes one integer per graph to
`/output/<id>.out`.

## Algorithm

Adjacency is kept as integer bitmasks, so duplicate edge lines fold
into the same bits and isolated vertices drop out at once. Each graph
then goes through kernel reductions (degree-0 vertices are free, and
the neighbour of a leaf can always be taken into some minimum cover),
splits into connected components, and settles each component by the
cheapest exact route: Koenig's theorem (maximum matching) for
bipartite components, a closed form for cycles, and otherwise a
maximum-clique branch and bound on the complement graph, since a
minimum vertex cover is the complement of a maximum independent set.
The clique search colours its candidate set greedily at every node
and prunes branches whose colour bound cannot beat the incumbent,
which is seeded by greedy cliques grown from several high-degree
vertices. Solved components are memoised across the batch under
their relabelled adjacency, so the repeated components of disjoint
unions and repeated graphs cost one solve each.
