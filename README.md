# Vertex Cover Blitz — fastest exact minimum vertex cover solver

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Szk1309987995-web/vertex-cover-blitz-20261214/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/Szk1309987995-web/vertex-cover-blitz-20261214/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

Entry for the make.fun bounty
`u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd`
(Minimum Vertex Cover: Fast Exact Graph Kernel).

`main.py` (Python 3.13, standard library only) reads a batch of up to
64 graphs (`T`, then per graph `N M` with `1 <= N <= 40` and `M` edge
lines `u v`; edges are undirected and may repeat) from the only file
in the input directory and writes one line per graph: the size of a
minimum vertex cover.

## Approach

- Adjacency as Python-int bitmasks, so duplicate edges collapse and
  neighbourhood operations are single big-int ops.
- Connected components are split with bitmask BFS layers, which also
  2-colour each component; isolated vertices cost nothing.
- Bipartite components are solved exactly in polynomial time by
  Koenig's theorem (minimum vertex cover = maximum matching: greedy
  maximal matching, then Kuhn augmentations).
- Non-bipartite components use tau = |V| - alpha, with the
  independence number alpha found as a maximum clique in the
  complement graph by Tomita-style branch-and-bound (greedy-colouring
  bound). Sparse graphs are relabelled by ascending degree first so
  the colouring bound is tighter; dense graphs skip the relabel.
- Identical graphs in a batch are memoised.

This beat a direct vertex-cover branch-and-bound with kernel
reductions and an independent-set branch with a clique-cover bound on
every synthetic family tried (random G(40, p), regular, bipartite,
planted independent sets, disjoint copies, complete multipartite,
circulants, grids/tori, Mycielski). Worst 64-graph batch measured:
~0.18 s (random 6-regular); the 38-graph practice batch solves in
~55 ms including parsing.

## Run

```sh
MAKEFUN_INPUT_DIR=/input MAKEFUN_OUTPUT_DIR=/output python3 -P -s main.py
```

The input directory must contain exactly one `<id>.in` file; the
answers are written to `<id>.out` in the output directory. Without
the environment variables, `/input` and `/output` are used.

## License

MIT — see `LICENSE`.
