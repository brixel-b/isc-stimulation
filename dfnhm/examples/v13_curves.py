"""Simulated pre-stimulation cross-hole curves of the v13 calibrated model (M14_SHIFT 3.5, H 5, point source; v13 numerics), realisations 3-8,
for the calibration figures (descriptive). Same environment as calib_v13.run. -> out/v13_curves/curves_r{seed}.pkl (refuses to overwrite)"""
import os, sys, json, pickle
from multiprocessing import Pool
HERE = os.path.dirname(os.path.abspath(__file__)); os.chdir(HERE); sys.path.insert(0, HERE)
CAL = json.load(open('out/concept_campaign/v13_calibration.json'))
def one(sd):
    fn = f'out/v13_curves/curves_r{sd}.pkl'; assert not os.path.exists(fn)
    H = CAL['H']; os.environ.update(dict(SITE_DX='0.25', M14_EPS_LAMBDA='0.5', TIME_SCHEME='trbdf2', FEAT_GRID='fixed', PROTO_DOMAIN='proto_domain_v13',
        SUB='1', BC='tunnel', TUN_BUF='1.5', SITE_L='80', R_INT='0.5', SS_M='1e-7', RATE_FAC=str(20 / H), OPEN_MODE='patch', FIT_WINDOWS='1',
        LINE=str(CAL['LINE']), OMP_NUM_THREADS='1', FIT_PROTO='v13', TAPER_R='0', SEG_RULES='1', MATCH_SRC_DP='0', TSTRUCT='m14',
        M14_SHIFT=str(CAL['M14_SHIFT']), SAVE_CURVES='1'))
    import sitesec_v13 as Z
    _, o, _ = Z.job(sd, full=False)
    pickle.dump(dict(curves=o['curves'], links0=o['links0'], dpw=o['dpw'], cal=CAL), open(fn, 'wb')); return sd
if __name__ == '__main__':
    with Pool(2) as p: print(p.map(one, range(3, 9)))
