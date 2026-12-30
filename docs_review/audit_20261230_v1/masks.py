import os, sys, json, time, numpy as np
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2", P2N_TMP="/tmp/audit_1230/p2ntmp").items(): os.environ[k] = v
WD="/home/claude/isc-stimulation/dfnhm/examples/field_analysis/windows"; EX=os.path.abspath(os.path.join(WD,"..","..")); sys.path[:0]=[WD,EX,os.path.dirname(EX)]
import p2n_core as C
CAL=json.load(open(os.path.join(EX,"out","p2n","v16u8_L160_noflow","2a_choice.json"),encoding="utf-8")); I=C.setup_env("v16u8",CAL,160)
import concept_model_v15 as CM
CAP={}; _bd=CM.build
def _wb(*a,**k): m,info=_bd(*a,**k); CAP["pop"]=np.asarray(info["pop"]); CAP["seg_logT"]=np.asarray(info["seg_logT"]); return m,info
CM.build=_wb
seeds=[int(s) for s in sys.argv[1:]]
for sd in seeds:
    t0=time.time(); CAP.clear(); M=C.Model(I,sd); fw=M.fw; net=fw.m.net; si,sj=np.asarray(net.seg_i),np.asarray(net.seg_j)
    Z=np.load(os.path.join(EX,"out","scen_gk9_v28","v16u8",f"seg_{sd}.npz"))
    assert np.array_equal(Z["seg_i"],si) and np.array_equal(Z["seg_j"],sj)
    pop=CAP["pop"]; fid=np.asarray(net.seg_fid); zone=np.asarray(net.fr.zone)
    famf=np.array([fw.Z.FNAMES[z][:2] if z>=0 else "" for z in zone]); coref=pop=="core"; seal=np.asarray(net.seg_sealed,bool)
    s1c=coref[fid]&(famf[fid]=="S1"); s3c=coref[fid]&(famf[fid]=="S3")
    T0=float(Z["rho_g"])*Z["b_pre"]**3/(12*float(Z["mu"])); lt=np.log10(T0)
    np.savez(f"/tmp/audit_1230/mask_{sd}.npz", s1c=s1c, s3c=s3c, seal=seal, lt=lt, gen_logT=CAP["seg_logT"], bh=np.asarray(Z["bh"]), pop_seg=pop[fid].astype(str), fid=fid)
    q=lambda x: np.round(np.percentile(x,[0,5,50,95,100]),2) if len(x) else []
    print(sd, "%.0fs"%(time.time()-t0), "n S1c",s1c.sum(),"sealed",(s1c&seal).sum(),"S3c sealed",(s3c&seal).sum(), "any sealed non-core",(seal&~coref[fid]).sum(),flush=True)
    print("  BASE logT S1 sealed", q(lt[s1c&seal]), " gen logT S1 sealed", q(CAP["seg_logT"][s1c&seal]))
    print("  BASE logT S1 open", q(lt[s1c&~seal]), " S3c", q(lt[s3c]))
    print("  segs in [-13,-12]:", int(((lt>=-13)&(lt<=-12)).sum()), " <-14:", int((lt<-14).sum()), " global min/max", lt.min().round(2), lt.max().round(2))
