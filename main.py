"""Minimum vertex cover, exact and fast, for batches of graphs (N <= 40).

A minimum vertex cover is the complement of a maximum independent set, so
this computes alpha(G) per graph and answers N - alpha(G).

Method, per connected component (isolated vertices are in every maximum
independent set and are counted directly):
  * bipartite component of modest average degree: alpha = |V| - size of a
    maximum matching (Koenig's theorem), matching by greedy pre-match plus
    Kuhn augmenting paths;
  * otherwise: branch and bound for a maximum clique in the complement
    graph (Tomita-style), with greedy colouring of the candidate set as
    the bound and a degree-ordered greedy independent set as the initial
    lower bound.  Adjacency is held in Python-int bitmasks throughout.

Reads the single .in file in $MAKEFUN_INPUT_DIR (default /input) and
writes the matching .out file in $MAKEFUN_OUTPUT_DIR (default /output),
one integer per graph.
"""

import os
import sys

sys.setrecursionlimit(10000)

BIT = [1 << i for i in range(40)]


def _matching(adj, color_a, color_b, n):
    """Size of a maximum matching in a bipartite graph given by partitions."""
    if color_a.bit_count() > color_b.bit_count():
        color_a, color_b = color_b, color_a
    lefts = []
    adj_lists = [None] * n
    m = color_a
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        nbrs = []
        mm = adj[v]
        while mm:
            bb = mm & -mm
            nbrs.append(bb.bit_length() - 1)
            mm ^= bb
        adj_lists[v] = nbrs
        lefts.append(v)
    lefts.sort(key=lambda v: len(adj_lists[v]))
    match_r = [-1] * n  # right vertex -> left vertex
    matched_l = [False] * n
    matching = 0
    for v in lefts:  # greedy pre-match
        for w in adj_lists[v]:
            if match_r[w] < 0:
                match_r[w] = v
                matched_l[v] = True
                matching += 1
                break
    if matching == len(lefts):
        return matching
    visited = [0] * n
    stamp = 0

    def try_k(u, stamp):
        for w in adj_lists[u]:
            if visited[w] == stamp:
                continue
            visited[w] = stamp
            mu = match_r[w]
            if mu < 0 or try_k(mu, stamp):
                match_r[w] = u
                return True
        return False

    for v in lefts:
        if not matched_l[v]:
            stamp += 1
            if try_k(v, stamp):
                matching += 1
                if matching == len(lefts):
                    break
    return matching


def _mcq_component(adj, comp, size):
    """Alpha of one connected, non-(sparse-)bipartite component.

    Maximum clique in the complement graph, branch and bound with a
    greedy-colouring bound over bitmask candidate sets.
    """
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b

    # For larger irregular sparse components, relabelling vertices by
    # ascending degree makes the colouring order much stronger (measured
    # ~40% faster on random graphs of average degree ~8); on regular or
    # dense components the rebuild costs more than it saves, so it is
    # gated on degree spread and average degree.
    do_relabel = False
    if size >= 28:
        degs = [adj[v].bit_count() for v in verts]
        if sum(degs) <= 9 * size and min(degs) >= 3 and max(degs) - min(degs) >= 6:
            do_relabel = True

    if do_relabel:
        verts.sort(key=lambda v: adj[v].bit_count())
        pos = [0] * 40
        for i, v in enumerate(verts):
            pos[v] = i
        full = (1 << size) - 1
        ca = [0] * size       # complement adjacency, new labels
        adj2 = [0] * size
        for i, v in enumerate(verts):
            mm = adj[v]
            nm = 0
            while mm:
                b = mm & -mm
                nm |= BIT[pos[b.bit_length() - 1]]
                mm ^= b
            adj2[i] = nm
            ca[i] = full & ~nm & ~BIT[i]
        best = 0
        blocked = 0
        for i in range(size):
            if not (blocked >> i) & 1:
                best += 1
                blocked |= adj2[i] | BIT[i]
        p0 = full
    else:
        ca = [0] * 40
        for v in verts:
            ca[v] = comp & ~adj[v] & ~BIT[v]
        best = 0
        blocked = 0
        for v in sorted(verts, key=lambda v: adj[v].bit_count()):
            if not (blocked >> v) & 1:
                best += 1
                blocked |= adj[v] | BIT[v]
        p0 = comp

    ca_local = ca
    bit_local = BIT

    def expand(sz, p_set):
        nonlocal best
        order = []
        colors = []
        oa = order.append
        cap = colors.append
        p = p_set
        color = 0
        while p:
            color += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                oa(v)
                cap(color)
                p &= ~lsb
                avail &= ~lsb
                avail &= ~ca_local[v]
        for i in range(len(order) - 1, -1, -1):
            if sz + colors[i] <= best:
                return
            v = order[i]
            new_p = p_set & ca_local[v]
            if new_p:
                expand(sz + 1, new_p)
            elif sz + 1 > best:
                best = sz + 1
            p_set &= ~bit_local[v]

    expand(0, p0)
    return best


def alpha(adj, n):
    """Size of a maximum independent set of the graph (adj: bitmask list)."""
    remaining = 0
    for i in range(n):
        if adj[i]:
            remaining |= BIT[i]
    total = n - remaining.bit_count()  # isolated vertices
    while remaining:
        lsb = remaining & -remaining
        color_a = lsb
        color_b = 0
        frontier = lsb
        seen = lsb
        bipartite = True
        turn_a = True
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            if bipartite:
                if turn_a:
                    if nb & color_a:
                        bipartite = False
                    color_b |= nb & ~seen
                else:
                    if nb & color_b:
                        bipartite = False
                    color_a |= nb & ~seen
            frontier = nb & ~seen
            seen |= frontier
            turn_a = not turn_a
        comp = seen
        remaining &= ~comp
        size = comp.bit_count()
        if bipartite:
            deg_sum = 0
            m = comp
            while m:
                b = m & -m
                deg_sum += adj[b.bit_length() - 1].bit_count()
                m ^= b
            if deg_sum <= 14 * size:  # average degree <= 7: matching wins
                total += size - _matching(adj, color_a, color_b, n)
                continue
        total += _mcq_component(adj, comp, size)
    return total


def solve_bytes(data):
    nums = list(map(int, data.split()))
    if not nums:
        return []
    t = nums[0]
    i = 1
    answers = []
    bit = BIT
    alpha_local = alpha
    for _ in range(t):
        n = nums[i]
        m = nums[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = nums[i]
            v = nums[i + 1]
            i += 2
            adj[u] |= bit[v]
            adj[v] |= bit[u]
        answers.append(n - alpha_local(adj, n))
    return answers


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in sorted(os.listdir(in_dir)):
        if entry.endswith(".in"):
            name = entry
            break
    if name is None:
        return
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    answers = solve_bytes(data)
    os.makedirs(out_dir, exist_ok=True)
    out_name = name[:-3] + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(map(str, answers)))
        if answers:
            fh.write("\n")


if __name__ == "__main__":
    main()
