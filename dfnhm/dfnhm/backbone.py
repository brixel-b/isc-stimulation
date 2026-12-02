"""
Flowing backbone and channeling, for a given aperture state (pre / post).

steady_field()        steady flow for a configuration:
                        'radial' : well at p0+dp, outer boundary at p0 (cross-hole-like)
                        'linear' : left p0+dp, right p0 (network scale)
topological_backbone() dead-end pruning: segments on loops/paths between the
                       terminals (no flow can ever reach a dead end at steady state)
flow_backbone()       segments carrying >= eps of the total flow
channeling()          Maillot et al. (2016) indicator
                        d_Q = (sum l|q|)^2 / (sum l q^2) / sum l
                      = fraction of network length that effectively carries flow
"""
import numpy as np
from .flow import solve, components


def steady_field(model, b, mode='radial', well='INJ', dp=1e4):
    net, p0 = model.net, model.p0
    T = b**3 / (12 * model.fluid.mu)
    if mode == 'radial':
        outer = net.outer_nodes
        dn = np.append(outer, net.wells[well])
        dv = np.append(np.full(len(outer), p0), p0 + dp)
        terminals = dn
    else:
        Lft, R = net.side['left'], net.side['right']
        dn = np.r_[Lft, R]
        dv = np.r_[np.full(len(Lft), p0 + dp), np.full(len(R), p0)]
        terminals = dn
    p, out = solve(net, T, dn, dv)
    pp = np.where(np.isnan(p), p0, p)
    q = T / net.seg_len * (pp[net.seg_i] - pp[net.seg_j])
    q[np.isnan(p[net.seg_i]) | np.isnan(p[net.seg_j])] = 0.0
    Q = out[net.wells[well]] if mode == 'radial' else out[net.side['left']].sum()
    return dict(p=p, q=q, Q=Q, terminals=terminals, mode=mode,
                live=~(np.isnan(p[net.seg_i]) | np.isnan(p[net.seg_j])))


def topological_backbone(net, seg_mask, terminals, source_nodes=None):
    """
    Iteratively remove segments ending in a non-terminal node of degree 1,
    then keep only the clusters that contain a source node (e.g. the well,
    or the inflow side). Returns a boolean segment mask.
    """
    n = len(net.nodes)
    act = seg_mask.copy()
    term = np.zeros(n, bool); term[terminals] = True
    while True:
        deg = np.bincount(net.seg_i[act], minlength=n) + np.bincount(net.seg_j[act], minlength=n)
        leaf = (deg == 1) & ~term
        kill = act & (leaf[net.seg_i] | leaf[net.seg_j])
        if not kill.any():
            break
        act &= ~kill
    if source_nodes is not None:
        lab = components(net, act)
        keep = np.unique(lab[np.asarray(source_nodes)])
        act &= np.isin(lab[net.seg_i], keep)
    return act


def flow_backbone(q, Q, eps=0.01):
    return np.abs(q) >= eps * abs(Q)


def channeling(net, q, live):
    l, a = net.seg_len[live], np.abs(q[live])
    if a.sum() == 0:
        return np.nan
    return (np.sum(l * a))**2 / np.sum(l * a**2) / l.sum()


def analyse(model, b, mode='radial', well='INJ', eps=0.01, core=None):
    """All backbone metrics for one aperture state. core: fracture id of the fault core."""
    net = model.net
    f = steady_field(model, b, mode, well)
    src = [net.wells[well]] if mode == 'radial' else net.side['left']
    topo = topological_backbone(net, f['live'], f['terminals'], src)
    fb = flow_backbone(f['q'], f['Q'], eps) & topo
    out = dict(field=f, topo=topo, flow=fb, Q=f['Q'],
               L_live=net.seg_len[f['live']].sum(), L_topo=net.seg_len[topo].sum(),
               L_flow=net.seg_len[fb].sum(), n_frac_flow=len(np.unique(net.seg_fid[fb])),
               d_Q=channeling(net, f['q'], f['live']))
    if core is not None:
        # share of the flow leaving through the outer boundary (radial) or
        # entering on the inflow side (linear) that is carried by the core
        tn = np.zeros(len(net.nodes), bool)
        tn[net.outer_nodes if mode == 'radial' else net.side['left']] = True
        at_t = tn[net.seg_i] | tn[net.seg_j]
        a = np.abs(f['q'][at_t])
        out['core_share'] = a[net.seg_fid[at_t] == core].sum() / max(a.sum(), 1e-300)
    return out
