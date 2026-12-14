# Minimum vertex cover, exact, for batches of graphs with up to 40 vertices.
#
# A minimum vertex cover is the complement of a maximum independent set, and a
# maximum independent set of a graph is a maximum clique of its complement.
# The solver therefore works component by component:
#   * a bipartite component is answered by Koenig's theorem -- the size of a
#     maximum matching, found with augmenting paths (this also settles every
#     tree and forest immediately);
#   * any other component goes to a bitmask branch-and-bound maximum-clique
#     search on the complement graph.  Candidates are coloured greedily, each
#     colour class being a clique of the original graph, so the number of
#     colours bounds how many more vertices an independent set can take;
#     branches whose colour bound cannot beat the incumbent are pruned.
# A greedy independent set seeds the incumbent.  Sparse graphs are relabelled
# by increasing degree first, which makes the greedy colouring (it takes the
# lowest-numbered candidate first) markedly tighter there; dense graphs keep
# their input numbering, where relabelling only costs time.
import os
import sys

sys.setrecursionlimit(10000)


def components(n, adj):
    """Connected components of the graph, as vertex bitmasks."""
    remaining = (1 << n) - 1
    comps = []
    while remaining:
        comp = 0
        frontier = remaining & -remaining
        while frontier:
            comp |= frontier
            neigh = 0
            f = frontier
            while f:
                lsb = f & -f
                neigh |= adj[lsb.bit_length() - 1]
                f ^= lsb
            frontier = neigh & remaining & ~comp
        comps.append(comp)
        remaining &= ~comp
    return comps


def bipartite_cover(comp, adj):
    """Cover size if the component is bipartite, else None.

    Two-colours the component level by level with bitmasks; an edge joining
    two vertices of one level (or of levels two apart on the same side)
    means an odd cycle.  For a bipartite component Koenig's theorem gives
    the cover size as the size of a maximum matching.
    """
    seed = comp & -comp
    level_masks = [seed]
    seen = seed
    left = seed
    frontier = seed
    parity = 0
    while frontier:
        neigh = 0
        f = frontier
        while f:
            lsb = f & -f
            neigh |= adj[lsb.bit_length() - 1]
            f ^= lsb
        neigh &= comp
        for i in range(parity, len(level_masks), 2):
            if neigh & level_masks[i]:
                return None
        nxt = neigh & ~seen
        if not nxt:
            break
        parity ^= 1
        if parity == 0:
            left |= nxt
        level_masks.append(nxt)
        seen |= nxt
        frontier = nxt

    match_r = {}

    def augment(u, seen_r):
        mm = adj[u] & comp
        while mm:
            lsb = mm & -mm
            v = lsb.bit_length() - 1
            mm ^= lsb
            if v in seen_r:
                continue
            seen_r.add(v)
            if v not in match_r or augment(match_r[v], seen_r):
                match_r[v] = u
                return True
        return False

    matching = 0
    mm = left
    while mm:
        lsb = mm & -mm
        u = lsb.bit_length() - 1
        mm ^= lsb
        if adj[u] & comp and augment(u, set()):
            matching += 1
    return matching


def clique_cover(comp, adj, cadj, dynamic_incumbent):
    """Cover size of one non-bipartite component, via maximum clique search
    on the complement graph restricted to the component."""
    size = comp.bit_count()
    if dynamic_incumbent:
        # Greedy independent set, always taking a least-degree vertex.
        best = 0
        mask = comp
        while mask:
            mm = mask
            bv = -1
            bd = 99
            while mm:
                lsb = mm & -mm
                v = lsb.bit_length() - 1
                mm ^= lsb
                d = (adj[v] & mask).bit_count()
                if d < bd:
                    bd = d
                    bv = v
                    if bd == 0:
                        break
            best += 1
            mask &= ~((1 << bv) | adj[bv])
    else:
        # Greedy independent set in increasing-degree order.
        verts = []
        mm = comp
        while mm:
            lsb = mm & -mm
            verts.append(lsb.bit_length() - 1)
            mm ^= lsb
        verts.sort(key=lambda v: (adj[v] & comp).bit_count())
        taken = 0
        best = 0
        for v in verts:
            if not adj[v] & taken:
                taken |= 1 << v
                best += 1

    def expand(rsize, p):
        nonlocal best
        # Greedy colouring of the complement graph restricted to p: each
        # colour class is a clique of the original graph.
        order = []
        colors = []
        oa = order.append
        ca = colors.append
        pp = p
        color = 0
        while pp:
            color += 1
            q = pp
            while q:
                lsb = q & -q
                v = lsb.bit_length() - 1
                oa(v)
                ca(color)
                pp ^= lsb
                q ^= lsb
                q &= ~cadj[v]
        for i in range(len(order) - 1, -1, -1):
            if rsize + colors[i] <= best:
                return
            v = order[i]
            newp = p & cadj[v]
            if newp:
                expand(rsize + 1, newp)
            elif rsize + 1 > best:
                best = rsize + 1
            p ^= 1 << v

    expand(0, comp)
    return size - best


def cover_size(n, adj):
    """Exact minimum vertex cover size of the graph with adjacency bitmasks."""
    if n == 0:
        return 0
    avg_degree = sum(a.bit_count() for a in adj) / n
    sparse = avg_degree <= 11
    if sparse:
        # Relabel by increasing degree: the colouring takes the
        # lowest-numbered candidate first.
        order_v = sorted(range(n), key=lambda v: adj[v].bit_count())
        pos = [0] * n
        for i, v in enumerate(order_v):
            pos[v] = i
        relabelled = [0] * n
        for i, v in enumerate(order_v):
            m = adj[v]
            nm = 0
            while m:
                lsb = m & -m
                nm |= 1 << pos[lsb.bit_length() - 1]
                m ^= lsb
            relabelled[i] = nm
        adj = relabelled
    full = (1 << n) - 1
    cadj = [full ^ adj[v] ^ (1 << v) for v in range(n)]
    total = 0
    for comp in components(n, adj):
        if comp.bit_count() == 1:
            continue
        cover = bipartite_cover(comp, adj)
        if cover is None:
            cover = clique_cover(comp, adj, cadj, sparse)
        total += cover
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    name = None
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    ints = list(map(int, data.split()))
    pos = 0
    t = ints[pos]
    pos += 1
    answers = []
    for _ in range(t):
        n = ints[pos]
        m = ints[pos + 1]
        pos += 2
        adj = [0] * n
        for _ in range(m):
            u = ints[pos]
            v = ints[pos + 1]
            pos += 2
            adj[u] |= 1 << v
            adj[v] |= 1 << u
        answers.append(str(cover_size(n, adj)))
    out_name = name[:-3] + ".out" if name.endswith(".in") else name + ".out"
    with open(os.path.join(out_dir, out_name), "w") as fh:
        fh.write("\n".join(answers) + "\n")


if __name__ == "__main__":
    main()
