import os, sys, time
os.environ.update(SITE_L='80', SITE_DX='0.5', SUB='1', R_INT='0.5', SS_M='1e-7', RATE_FAC='2', FIT_WINDOWS='1', TAPER_R='0', DELTA='80e-6', EV_DIST='1.0', F_CLOSE='0.35', OMP_NUM_THREADS='1', ALPHA='1e5', BG='1e3', LINE='1', SEG_RULES='1', BC='noflow', MATCH_SRC_DP='0', OPEN_MODE='events', TAG='_qc')
sys.path.insert(0, '.'); sys.path.insert(0, '..'); import sitesec as Z, proto_domain as PD
t=time.time(); PD.FAC = Z.FAC; S = Z.setup(10); q = Z.qc(S, S['bz']); print({k: ('%.1e' % v['mb'], '%.1e' % v['res'], '%.1e' % v['berr']) for k, v in q.items()}, '%.0fs' % (time.time()-t))
