"""(1) Le Goc / Maillot flow-channeling indicator d_Q pre/post (linear and radial flow); (2) outer-boundary sensitivity
(Dirichlet p0 vs no-flow) of the pre-stimulation field-link Theis parameters; (3) source overpressure during field-rate tests."""
import os, sys, pickle, numpy as np
os.environ.update(ALPHA='1e4', SS_M='1e-7', RATE_FAC='1', OPEN_MODE=os.environ.get('OPEN_MODE', 'events'))
import sitesec as Z, proto_domain as PD
from dfnhm.backbone import steady_field
import dfnhm.geometry as GEO
def dQ(net, q):
    l = net.seg_len; a = np.abs(np.nan_to_num(q)); return (np.sum(a * l)) ** 2 / (l.sum() * np.sum(a ** 2 * l))
def job(sd):
    S = Z.setup(sd); m = S['model']; net = m.net; bz = S['bz']
    for h in Z.ORDER: bz, _ = Z.stimulate(S, bz, h)
    out = {}
    for tag, z in (('pre', S['bz']), ('post', bz)):
        b, s = Z.insitu(S, z)
        out[tag + '_lin'] = dQ(net, steady_field(m, b, 'linear', None)['q'])
        out[tag + '_rad'] = float(np.mean([dQ(net, steady_field(m, b, 'radial', w)['q']) for w in Z.INJ.values()]))
    PD.FAC = 1.0; b0, s0 = Z.insitu(S, S['bz']); x = {}; dpw = {}
    for src, prot in Z.SRC.items():
        xs, dp = PD.tests(m, b0, s0, Z.IVS, {src: prot}, False); x.update(xs); dpw.update(dp)
    cls = type(net); orig = cls.outer_nodes
    cls.outer_nodes = property(lambda self: np.array([], int))
    try:
        xn = {}
        for src, prot in Z.SRC.items(): xs, _ = PD.tests(m, b0, s0, Z.IVS, {src: prot}, False); xn.update(xs)
    finally:
        cls.outer_nodes = orig
    keys = list(zip(Z.LINKS.source, Z.LINKS.obs)); dD, dS = [], []
    for k in keys:
        a, c = x.get(k), xn.get(k)
        if a and c and a['resp'] and c['resp']: dD.append(np.log10(c['D_theis'] / a['D_theis'])); dS.append(np.log10(c['S'] / a['S']))
    out.update(bc_dlogD=np.median(dD) if dD else np.nan, bc_dlogS=np.median(dS) if dS else np.nan, bc_n=len(dD), dpw=dpw)
    return sd, out
if __name__ == '__main__':
    from multiprocessing import Pool
    s0, ns = int(sys.argv[1]), int(sys.argv[2])
    with Pool(2) as p: res = dict(p.map(job, range(s0, s0 + ns)))
    pickle.dump(res, open(f'out/concept_campaign/checks_{os.environ["OPEN_MODE"]}_s{s0}.pkl', 'wb'))
    for sd, o in sorted(res.items()): print(sd, {k: (round(v, 3) if isinstance(v, float) else v) for k, v in o.items() if k != 'dpw'}, 'max src dP (MPa)', round(max(o['dpw'].values()) / 1e6, 3))
