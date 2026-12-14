"""Exact minimum vertex cover for batches of small undirected graphs.

Minimum vertex cover = N - (maximum independent set size), and a maximum
independent set of G is a maximum clique of the complement of G.  The solver
therefore works on the independence number alpha(G):

  * Kernel reductions first: isolated vertices are in some maximum
    independent set, a leaf can always be taken (removing it and its
    neighbour), a degree-2 vertex in a triangle can always be taken
    (removing the triangle), and a universal vertex is never needed.
  * The remaining graph is split into connected components, solved apart.
  * A bipartite component is solved exactly by Koenig's theorem
    (alpha = |V| - maximum matching, Kuhn's algorithm).
  * Any other component is solved by a bitset branch-and-bound maximum
    clique search (Tomita-style MCQ / BBMC) on the complement graph:
    vertices are relabelled by degree, a greedy clique seeds the incumbent,
    and each node greedily colours the candidate set (colour classes are
    independent sets of the complement, i.e. cliques of G) so that
    size + colour is an upper bound used for pruning.

All sets are Python ints used as bitmasks (N <= 40), standard library only.
Reads /input/<id>.in, writes one integer per graph to /output/<id>.out.
Falls back to stdin/stdout when /input is absent (the public sample check).
"""

import os
import sys

sys.setrecursionlimit(10000)


def alpha_clique(adj, comp, n_global):
    """Independence number of G[comp] via max clique of the complement."""
    verts = []
    m = comp
    while m:
        lsb = m & -m
        verts.append(lsb.bit_length() - 1)
        m ^= lsb
    deg = [0] * n_global
    dmin = n_global
    dmax = 0
    for v in verts:
        d = (adj[v] & comp).bit_count()
        deg[v] = d
        if d < dmin:
            dmin = d
        if d > dmax:
            dmax = d
    if dmax - dmin <= 1 and len(verts) >= 20 and dmax <= 10:
        # (Near-)regular component: plain degree order says nothing, so use
        # a degeneracy order of the complement -- repeatedly peel a vertex
        # of maximum degree in G (minimum degree in the complement) with a
        # bucket queue, then colour in reverse peel order.  This cuts the
        # search tree substantially on regular graphs.
        buckets = [[] for _ in range(dmax + 1)]
        for v in verts:
            buckets[deg[v]].append(v)
        alive = comp
        order = []
        cur = dmax
        while alive:
            while cur >= 0 and not buckets[cur]:
                cur -= 1
            v = buckets[cur].pop()
            bit = 1 << v
            if not alive & bit or deg[v] != cur:
                continue
            alive &= ~bit
            order.append(v)
            nb = adj[v] & alive
            while nb:
                lsb = nb & -nb
                u = lsb.bit_length() - 1
                nb ^= lsb
                deg[u] -= 1
                buckets[deg[u]].append(u)
            if cur < dmax:
                cur += 1
        verts = order[::-1]
    else:
        # Ascending degree in G = descending degree in the complement;
        # colouring then meets the most constrained vertices first.
        verts.sort(key=lambda v: deg[v])
    pos = [0] * n_global
    for i, v in enumerate(verts):
        pos[v] = i
    n = len(verts)
    C = [0] * n  # complement adjacency, relabelled
    for i, v in enumerate(verts):
        cm = comp & ~adj[v] & ~(1 << v)
        nm = 0
        while cm:
            lsb = cm & -cm
            nm |= 1 << pos[lsb.bit_length() - 1]
            cm ^= lsb
        C[i] = nm

    full = (1 << n) - 1
    # Greedy clique incumbent: repeatedly take the candidate of most
    # neighbours inside the candidate set.
    cand = full
    best = 0
    while cand:
        mm = cand
        bv = -1
        bd = -1
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            d = (C[v] & cand).bit_count()
            if d > bd:
                bd = d
                bv = v
        best += 1
        cand &= C[bv]

    def expand(size, P):
        nonlocal best
        # Greedy colouring of P in the complement graph.
        vs = []
        cs = []
        p = P
        color = 0
        while p:
            color += 1
            avail = p
            while avail:
                lsb = avail & -avail
                v = lsb.bit_length() - 1
                vs.append(v)
                cs.append(color)
                p &= ~lsb
                avail &= ~(C[v] | lsb)
        # Branch in reverse colour order; size + colour bounds the branch.
        for i in range(len(vs) - 1, -1, -1):
            if size + cs[i] <= best:
                return
            v = vs[i]
            new_p = P & C[v]
            if new_p:
                expand(size + 1, new_p)
            elif size + 1 > best:
                best = size + 1
            P &= ~(1 << v)

    expand(0, full)
    return best


def alpha_bipartite(adj, comp, n):
    """alpha of G[comp] if it is bipartite, else None (Koenig + Kuhn)."""
    color = [-1] * n
    start = (comp & -comp).bit_length() - 1
    color[start] = 0
    stack = [start]
    left = []
    while stack:
        v = stack.pop()
        cv = color[v]
        if cv == 0:
            left.append(v)
        nb = adj[v] & comp
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            cu = color[u]
            if cu == -1:
                color[u] = cv ^ 1
                stack.append(u)
            elif cu == cv:
                return None
    match_r = {}

    def augment(v, seen):
        nb = adj[v] & comp
        while nb:
            lsb = nb & -nb
            u = lsb.bit_length() - 1
            nb ^= lsb
            if u in seen:
                continue
            seen.add(u)
            w = match_r.get(u, -1)
            if w == -1 or augment(w, seen):
                match_r[u] = v
                return True
        return False

    matching = 0
    for v in left:
        if augment(v, set()):
            matching += 1
    return comp.bit_count() - matching


def min_vertex_cover(n, adj):
    alive = (1 << n) - 1
    alpha = 0
    # Kernel reductions, repeated until none applies.
    while alive:
        acted = False
        size = alive.bit_count()
        m = alive
        while m:
            lsb = m & -m
            v = lsb.bit_length() - 1
            m ^= lsb
            if not alive & lsb:
                continue
            nb = adj[v] & alive
            d = nb.bit_count()
            if d == 0:
                alpha += 1
                alive &= ~lsb
                acted = True
            elif d == 1:
                alpha += 1
                alive &= ~lsb & ~nb
                acted = True
            elif d == size - 1:
                # Universal vertex: some maximum independent set avoids it
                # (any nonempty remainder has alpha >= 1; if the remainder
                # were empty this vertex would have degree 0, handled above
                # in a later pass).
                alive &= ~lsb
                acted = True
            elif d == 2:
                a = (nb & -nb).bit_length() - 1
                b = (nb & (nb - 1)).bit_length() - 1
                if (adj[a] >> b) & 1:
                    alpha += 1
                    alive &= ~lsb & ~nb
                    acted = True
        if not acted:
            break

    # Connected components of the kernel, solved independently.
    rest = alive
    while rest:
        lsb = rest & -rest
        comp = lsb
        frontier = lsb
        while frontier:
            nb = 0
            f = frontier
            while f:
                b = f & -f
                nb |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nb & rest & ~comp
            comp |= frontier
        rest &= ~comp
        cn = comp.bit_count()
        if cn == 1:
            alpha += 1
            continue
        # Bipartite shortcut only where it can pay: sparse components.
        deg_sum = 0
        mm = comp
        while mm:
            b = mm & -mm
            deg_sum += (adj[b.bit_length() - 1] & comp).bit_count()
            mm ^= b
        got = None
        if deg_sum <= 12 * cn:
            got = alpha_bipartite(adj, comp, n)
        if got is None:
            got = alpha_clique(adj, comp, n)
        alpha += got
    return n - alpha


def solve_bytes(raw):
    data = list(map(int, raw.split()))
    if not data:
        return ""
    t = data[0]
    i = 1
    out = []
    for _ in range(t):
        if i + 1 >= len(data):
            break
        n = data[i]
        m = data[i + 1]
        i += 2
        adj = [0] * n
        for _ in range(m):
            u = data[i]
            v = data[i + 1]
            i += 2
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(min_vertex_cover(n, adj)))
    return "\n".join(out) + ("\n" if out else "")


def main():
    in_name = None
    try:
        for name in os.listdir("/input"):
            if name.endswith(".in"):
                in_name = name
                break
    except OSError:
        in_name = None
    if in_name is None:
        sys.stdout.write(solve_bytes(sys.stdin.buffer.read()))
        return
    with open("/input/" + in_name, "rb") as fh:
        raw = fh.read()
    result = solve_bytes(raw)
    try:
        os.makedirs("/output", exist_ok=True)
    except OSError:
        pass
    with open("/output/" + in_name[:-3] + ".out", "w") as fh:
        fh.write(result)


if __name__ == "__main__":
    main()
