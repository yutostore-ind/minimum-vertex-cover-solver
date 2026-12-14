# Minimum Vertex Cover: Fast Exact Graph Kernel

[![make.fun · u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![rank](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/yutostore-ind/minimum-vertex-cover-solver/rank.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)
[![reward](https://make.fun/badge/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd/yutostore-ind/minimum-vertex-cover-solver/reward.svg)](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd)

An entry for [make.fun's bounty](https://make.fun/bounty/u-bryanphan-minimum-vertex-cover-fast-exact-graph-b785c0fd): for every graph in a batch (up to 64 graphs, up to 40 vertices each), output the size of a minimum vertex cover, exactly and as fast as possible.

## Approach

A minimum vertex cover is the complement of a maximum independent set, so the program computes `alpha(G)` and answers `N - alpha(G)`. Adjacency is held in Python-int bitmasks throughout, and each connected component is solved separately (isolated vertices are counted directly):

- **Bipartite components** of modest average degree: `alpha = |V| - maximum matching` by Koenig's theorem, the matching found by a greedy pre-match plus Kuhn augmenting paths. This dispatches trees, grids, cubes, and random bipartite graphs in near-linear time.
- **Everything else**: Tomita-style branch and bound for a maximum clique in the complement graph, with greedy colouring of the candidate set as the bound and a degree-ordered greedy independent set as the initial lower bound. Splitting components first is what keeps disjoint unions (e.g. eight 5-cycles) trivial instead of explosive.
- **Degree relabelling**, gated to larger irregular sparse components: renumbering vertices by ascending degree strengthens the colouring order and measured about 40% faster on random graphs of average degree ~8, while regular or dense components skip the rebuild cost.

The program reads the single `.in` file in `$MAKEFUN_INPUT_DIR` (default `/input`) and writes the matching `.out` file in `$MAKEFUN_OUTPUT_DIR` (default `/output`), one integer per graph. Standard library only, single file `main.py`.

## Entry

- Repository: `yutostore-ind/minimum-vertex-cover-solver`
- Entrypoint: `main.py` (Python 3.13, `python3 -P -s main.py`)

## License

MIT. See [LICENSE](LICENSE).
