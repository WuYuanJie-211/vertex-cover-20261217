"""Exact minimum vertex cover solver.

Reads a batch of undirected graphs from /input/<id>.in and writes the
minimum vertex cover size of each graph, one integer per line, to
/output/<id>.out.

Method, per graph:
  * adjacency stored as Python int bitmasks (duplicate edge lines fold
    into the same bits, isolated vertices drop out immediately);
  * kernel reductions: a vertex of degree 0 is free to drop, and for a
    leaf u with neighbour v some minimum cover contains v, so v is
    taken and both u and v leave the graph;
  * the remaining graph is split into connected components, which are
    solved independently and summed;
  * a bipartite component is settled by Koenig's theorem: its minimum
    vertex cover equals a maximum matching, found with augmenting
    paths;
  * a component of maximum degree at most 2 is a cycle;
  * any other component is solved through its complement: a minimum
    vertex cover is the complement of a maximum independent set, and a
    maximum independent set of G is a maximum clique of the complement
    graph.  The clique is found by a branch-and-bound search that
    colours the candidate set greedily at every node and prunes any
    branch whose colour bound cannot beat the best clique so far;
  * solved components are memoised for the whole batch under their
    relabelled adjacency, so repeated components in disjoint unions
    and repeated graphs are answered from the cache.
"""

import os
import sys


def split_components(adj, mask):
    """Connected components of the subgraph induced by mask."""
    comps = []
    rest = mask
    while rest:
        seed = rest & -rest
        comp = seed
        frontier = seed
        while frontier:
            nxt = 0
            f = frontier
            while f:
                b = f & -f
                nxt |= adj[b.bit_length() - 1]
                f ^= b
            frontier = nxt & rest & ~comp
            comp |= frontier
        comps.append(comp)
        rest &= ~comp
    return comps


def bipartite_cover(adj, comp, n):
    """Maximum matching size if the component is bipartite, else -1."""
    color = [-1] * n
    m = comp
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        if color[v] != -1:
            continue
        color[v] = 0
        stack = [v]
        while stack:
            x = stack.pop()
            nb = adj[x] & comp
            while nb:
                bb = nb & -nb
                y = bb.bit_length() - 1
                nb ^= bb
                if color[y] == -1:
                    color[y] = color[x] ^ 1
                    stack.append(y)
                elif color[y] == color[x]:
                    return -1
    match_r = [-1] * n

    def augment(u, seen):
        nb = adj[u] & comp
        while nb:
            bb = nb & -nb
            y = bb.bit_length() - 1
            nb ^= bb
            if seen[y]:
                continue
            seen[y] = True
            if match_r[y] == -1 or augment(match_r[y], seen):
                match_r[y] = u
                return True
        return False

    size = 0
    m = comp
    while m:
        b = m & -m
        v = b.bit_length() - 1
        m ^= b
        if color[v] == 0 and augment(v, [False] * n):
            size += 1
    return size


def max_independent(adj, comp):
    """Size of a maximum independent set of the component.

    Solved as a maximum clique problem on the complement graph with a
    greedy-colouring branch and bound (Tomita-style MCQ over bitmasks).
    """
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    k = len(verts)
    pos = {v: i for i, v in enumerate(verts)}
    full = (1 << k) - 1
    cadj = [0] * k
    for i, v in enumerate(verts):
        g = 0
        nb = adj[v] & comp
        while nb:
            b = nb & -nb
            g |= 1 << pos[b.bit_length() - 1]
            nb ^= b
        cadj[i] = full ^ (1 << i) ^ g
    # Relabel so complement degrees run from high to low; greedy
    # colouring then produces tighter bounds early.
    order = sorted(range(k), key=lambda i: -cadj[i].bit_count())
    remap = [0] * k
    for new, old in enumerate(order):
        remap[old] = new
    c = [0] * k
    for new, old in enumerate(order):
        mm = 0
        src = cadj[old]
        while src:
            b = src & -src
            mm |= 1 << remap[b.bit_length() - 1]
            src ^= b
        c[new] = mm

    def colour_sort(p):
        # bounds[i] is the colour number of vs[i]: an upper bound on
        # any clique drawn from vs[0..i].
        vs = []
        bounds = []
        colour = 0
        pp = p
        while pp:
            colour += 1
            avail = pp
            while avail:
                b = avail & -avail
                v = b.bit_length() - 1
                vs.append(v)
                bounds.append(colour)
                pp ^= b
                avail ^= b
                avail &= ~c[v]
        return vs, bounds

    root_vs, root_bounds = colour_sort(full)
    upper = root_bounds[-1]

    # Greedy cliques as the opening lower bound.  Vertices are already
    # ordered by decreasing complement degree, so one pass that takes
    # every still-available vertex grows a clique; a few runs seeded
    # with different first vertices are spent only while a gap to the
    # colouring bound remains, since a stronger incumbent prunes the
    # search below much earlier.
    best = 0
    for seed in range(min(k, 6)):
        cand = full & c[seed]
        size = 1
        bit = 1
        for v in range(k):
            if cand & bit:
                size += 1
                cand &= c[v]
            bit <<= 1
        if size > best:
            best = size
            if best >= upper:
                return best

    def expand(r, p, vs, bounds):
        nonlocal best
        for i in range(len(vs) - 1, -1, -1):
            if r + bounds[i] <= best:
                return
            v = vs[i]
            newp = p & c[v]
            if newp:
                nvs, nbounds = colour_sort(newp)
                expand(r + 1, newp, nvs, nbounds)
            elif r + 1 > best:
                best = r + 1
            p &= ~(1 << v)

    expand(0, full, root_vs, root_bounds)
    return best


# Solved components, shared across the whole batch: disjoint unions
# and repeated graphs revisit the same component many times.  The key
# is the component's full adjacency after relabelling its vertices by
# decreasing internal degree, so two components with the same key are
# isomorphic and share a cover size; components that merely miss the
# cache are solved from scratch.
_COMPONENT_CACHE = {}


def component_key(adj, comp):
    verts = []
    m = comp
    while m:
        b = m & -m
        verts.append(b.bit_length() - 1)
        m ^= b
    verts.sort(key=lambda v: (-(adj[v] & comp).bit_count(), v))
    pos = {v: i for i, v in enumerate(verts)}
    key = []
    for v in verts:
        mm = 0
        nb = adj[v] & comp
        while nb:
            b = nb & -nb
            mm |= 1 << pos[b.bit_length() - 1]
            nb ^= b
        key.append(mm)
    return tuple(key)


def cover_mask(adj, mask, n):
    """Minimum vertex cover size of the subgraph induced by mask."""
    acc = 0
    # Kernel reductions until every remaining vertex has degree >= 2.
    while True:
        iso = 0
        leaf_u = -1
        leaf_v = -1
        m = mask
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            nb = adj[v] & mask
            d = nb.bit_count()
            if d == 0:
                iso |= b
            elif d == 1 and leaf_u < 0:
                leaf_u = v
                leaf_v = nb.bit_length() - 1
        if iso:
            mask &= ~iso
            continue
        if leaf_u >= 0:
            acc += 1
            mask &= ~((1 << leaf_u) | (1 << leaf_v))
            continue
        break
    if not mask:
        return acc
    comps = split_components(adj, mask)
    if len(comps) > 1:
        return acc + sum(cover_mask(adj, comp, n) for comp in comps)
    comp = comps[0]
    k = comp.bit_count()
    key = component_key(adj, comp)
    cached = _COMPONENT_CACHE.get(key)
    if cached is not None:
        return acc + cached
    bc = bipartite_cover(adj, comp, n)
    if bc >= 0:
        value = bc
    else:
        maxd = 0
        m = comp
        while m:
            b = m & -m
            v = b.bit_length() - 1
            m ^= b
            d = (adj[v] & comp).bit_count()
            if d > maxd:
                maxd = d
        if maxd <= 2:
            # Connected, minimum degree >= 2, maximum degree <= 2: a cycle.
            value = k // 2 + (k & 1)
        else:
            value = k - max_independent(adj, comp)
    _COMPONENT_CACHE[key] = value
    return acc + value


def min_cover(adj, n):
    mask = 0
    for v in range(n):
        if adj[v]:
            mask |= 1 << v
    return cover_mask(adj, mask, n)


def solve_bytes(data):
    it = map(int, data.split())
    try:
        t = next(it)
    except StopIteration:
        return b""
    out = []
    for _ in range(t):
        n = next(it)
        m = next(it)
        adj = [0] * n
        for _ in range(m):
            u = next(it)
            v = next(it)
            if u != v:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
        out.append(str(min_cover(adj, n)))
    return ("\n".join(out) + "\n").encode()


def run_file(in_path, out_path):
    with open(in_path, "rb") as fh:
        data = fh.read()
    result = solve_bytes(data)
    with open(out_path, "wb") as fh:
        fh.write(result)
    try:
        os.chmod(out_path, 0o644)
    except OSError:
        pass


def main():
    if len(sys.argv) > 2:
        run_file(sys.argv[1], sys.argv[2])
        return
    try:
        names = sorted(f for f in os.listdir("/input") if f.endswith(".in"))
    except OSError:
        names = []
    if names:
        os.makedirs("/output", exist_ok=True)
        for name in names:
            run_file(os.path.join("/input", name),
                     os.path.join("/output", name[:-3] + ".out"))
    else:
        data = sys.stdin.buffer.read()
        if data:
            sys.stdout.buffer.write(solve_bytes(data))


if __name__ == "__main__":
    main()
