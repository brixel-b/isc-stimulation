"""paths_graph (2 Jan 2027; audit_c1_v1 finding A2): widest (maximin) paths on the OPEN segment graph.

The one definition used by every new path, bottleneck or flow-path diagnostic:
- a segment is open if it is a borehole segment or if T > t_connect. This matches the solver, which removes T <= t_connect
  (dfnhm.steady, t_connect=1e-14). Closed segments never enter a tree, so two wells joined only through closed segments are
  DISCONNECTED (path None), never joined through a fictitious bottleneck.
- weight w = log10 T for fracture segments, max(log10 T) + 5 for borehole segments (boreholes act as always-wide conduits and are
  never chosen as the bottleneck), as in pathmaps_v1.
- maximum spanning forest by Kruskal; order by w rounded to 9 decimals (descending), then segment id (ascending): deterministic
  across machines (CLAUDE.md standing rule 2). Among open segments this is the same order as pathmaps_v1, so the tree restricted to
  open segments, and every path between connected wells, is unchanged by the fix.
- bottleneck of a path: its non-borehole segment with the smallest (round(w, 9), segment id).

Not for the K9o2 bridge search (scen_v30), which deliberately looks through sealed segments to find bridges to open.
"""
import numpy as np

T_CONNECT = 1e-14


class Forest:
    def __init__(self, si, sj, logT, bh, t_connect=T_CONNECT):
        si, sj = np.asarray(si, np.int64), np.asarray(sj, np.int64); logT = np.asarray(logT, float); bh = np.asarray(bh, bool)
        assert si.shape == sj.shape == logT.shape == bh.shape
        self.si, self.sj, self.bh, self.t_connect = si, sj, bh, float(t_connect)
        self.open = bh | (logT > np.log10(t_connect))
        self.w = np.where(bh, np.nanmax(logT[np.isfinite(logT)]) + 5.0, logT)
        n = int(max(si.max(), sj.max())) + 1; self.n = n
        cand = np.flatnonzero(self.open)
        order = cand[np.lexsort((cand, -np.round(self.w[cand], 9)))]
        par = np.arange(n); self.adj = [[] for _ in range(n)]

        def find(x):
            while par[x] != x:
                par[x] = par[par[x]]; x = par[x]
            return x
        for e in order:
            u, v = find(si[e]), find(sj[e])
            if u == v: continue
            par[u] = v; self.adj[si[e]].append((int(sj[e]), int(e))); self.adj[sj[e]].append((int(si[e]), int(e)))
        self.comp = np.array([find(x) for x in range(n)])

    def connected(self, a, b):
        return bool(self.comp[a] == self.comp[b])

    def path(self, a, b):
        """segments of the tree path from node a to node b (boreholes included), or None if disconnected"""
        if not self.connected(a, b): return None
        if a == b: return []
        prev = {a: (-1, -1)}; st = [a]
        while st:
            x = st.pop()
            if x == b: break
            for y, e in self.adj[x]:
                if y not in prev: prev[y] = (x, e); st.append(y)
        es, x = [], b
        while x != a:
            x, e = prev[x]; es.append(e)
        return es

    def bottleneck(self, path):
        """non-borehole segment of the path with the smallest (round(w, 9), id); None if the path has none"""
        nb = [e for e in path if not self.bh[e]]
        return min(nb, key=lambda e: (round(float(self.w[e]), 9), e)) if nb else None
