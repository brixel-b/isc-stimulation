"""preprime_v2.py (1 Jan 2027, amendment 2 of p2npp, audit code_audit3 F2): preprime.py unchanged, plus the minimum storage of the
sub-cells and segments and the number of sub-cells with negative storage (MA4 can give negative storage at negative shifts). preprime.py stays
frozen. Original docstring follows.
preprime.py (1 Jan 2027, plan "Recalibrate the global scaling on the pre' baseline of v16u9"): the pre' pre-stimulation state of
scen_v28.py / scen_v29.py (audit 29 Dec, MA2 and MA4) as one reusable function, so that it can be built for any global shift.
The code is the pre' part of scen_v29.job, unchanged; scen_v28.py and scen_v29.py stay frozen.

  pre'  generator-sealed sub-cells outside the borehole closed to T = 1e-15; then each interval's conditioned T0 x 10^shift shared over the
        OPEN crossing fractures (T0 x 10^shift / n_open per conditioning-zone cell); if all crossing fractures are sealed, their zone cells
        keep the G1 value. Storage (MA4): G1 storage + change of Barton-Bandis compliance and fluid volume on field-equivalent apertures
        (model aperture / 10^(shift/3)).

build(fw, shift) -> dict(b=segment hydraulic aperture, s=segment storage, cond=per-interval check, n_sealed_sub=..., closed_length_share=...)
fw is p2n_core's Model(...).fw built with the same shift (setup_env), so that fw.b0 and fw.st0 are the G1 cell state of that shift."""
import numpy as np


def build(fw, shift):
    from dfnhm.mechanics import barton_bandis, bb_invert
    net = fw.m.net; S = fw.S; G = S['sub']; mech = fw.m.mech; fl = fw.m.fluid
    SH = float(shift); FAC = 10.0 ** (SH / 3); nb = ~np.asarray(G['bh'], bool); sn = np.asarray(G['sn'])
    Lsub = np.asarray(G['l']); sid = np.asarray(G['sid']); nseg = len(net.seg_len); ls = np.asarray(net.seg_len)
    # ---- pre': sealed sub-cells closed to T = 1e-15, then conditioning renormalised over the open fractures (MA2)
    sealed_fr = np.asarray(net.fr.sealed, bool); seal_sub = sealed_fr[np.asarray(G['fid'])] & nb
    b0_orig = np.array(fw.b0, float, copy=True); st0_orig = np.array(fw.st0, float, copy=True)
    bs = (12 * fl.mu * 1e-15 / fl.rho_g) ** (1 / 3)
    b0n = b0_orig.copy(); b0n[seal_sub] = bs
    cond = {}
    for k, zone in S['ivzone'].items():
        if k not in S['T0_IV'] or not zone: continue
        fo = [f for f in zone if not sealed_fr[f]]; T0s = S['T0_IV'][k] * 10 ** SH
        if fo:
            bt = (12 * fl.mu * (T0s / len(fo)) / fl.rho_g) ** (1 / 3)
            for f in fo: b0n[zone[f]] = bt
            cond[k] = dict(n_frac=len(zone), n_open=len(fo), all_sealed=False)
        else:
            for f in zone: b0n[zone[f]] = b0_orig[zone[f]]
            cond[k] = dict(n_frac=len(zone), n_open=0, all_sealed=True)
    def Tcell(b): return fl.rho_g * b ** 3 / (12 * fl.mu)
    def ivT(bc):
        T = Tcell(bc); return {k: float(np.sum([np.median(T[c]) for c in cf.values() if len(c)])) for k, cf in S['ivcell'].items() if cf}
    ivpre = ivT(b0n)
    for k in cond:
        if k in ivpre: cond[k].update(logT_target=float(np.log10(S['T0_IV'][k] * 10 ** SH)), logT_pre_prime=float(np.log10(ivpre[k])),
                                       dev=float(np.log10(ivpre[k]) - np.log10(S['T0_IV'][k] * 10 ** SH)))
    # ---- storage rule (MA4): G1 storage + field-equivalent change of compliance and fluid volume
    def comp_f(b_model):
        bf = b_model / FAC; return barton_bandis(bb_invert(bf, sn, mech), sn, mech)[1]
    comp0 = comp_f(b0_orig)
    b = b0n.copy()
    st = np.where(nb, st0_orig + (comp_f(b) - comp0) + (b - b0_orig) / FAC * fl.c_w, st0_orig)
    bseg = (np.bincount(sid, Lsub * b ** -3.0, nseg) / ls) ** (-1 / 3); sseg = np.bincount(sid, Lsub * st, nseg) / ls + S['s_m']
    return dict(b=bseg, s=sseg, cond=cond, n_sealed_sub=int(seal_sub.sum()),
                closed_length_share=float(Lsub[seal_sub].sum() / Lsub.sum()),
                max_abs_dev=float(max((abs(c['dev']) for c in cond.values() if 'dev' in c), default=0.0)),
                min_cell_storage=float(st.min()), min_seg_storage=float(sseg.min()), n_neg_cells=int((st < 0).sum()),
                n_neg_sealed_cells=int((st[seal_sub] < 0).sum()))
