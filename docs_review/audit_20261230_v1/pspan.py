import os, sys, json, numpy as np
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2", P2N_TMP="/tmp/audit_1230/p2ntmp").items(): os.environ[k] = v
WD="/home/claude/isc-stimulation/dfnhm/examples/field_analysis/windows"; EX=os.path.abspath(os.path.join(WD,"..","..")); sys.path[:0]=[WD,EX,os.path.dirname(EX)]
import p2n_core as C
CAL=json.load(open(os.path.join(EX,"out","p2n","v16u8_L160_noflow","2a_choice.json"),encoding="utf-8")); I=C.setup_env("v16u8",CAL,160)
import concept_model_v15 as CM
CAP={}; _bn,_bd=CM.build_network,CM.build
def _wn(fr,*a,**k): CAP["fr_gen"]=fr; return _bn(fr,*a,**k)
def _wb(*a,**k): m,info=_bd(*a,**k); CAP["pop"]=np.asarray(info["pop"]); return m,info
CM.build_network,CM.build=_wn,_wb
import importlib.util
sd=27; M=C.Model(I,sd); fw=M.fw; net=fw.m.net
nodes=np.asarray(net.nodes,float); wells=dict(net.wells); WXY=nodes[list(wells.values())]; lo,hi=WXY.min(0)-5,WXY.max(0)+5
fr=CAP["fr_gen"]; xy=np.asarray(fr.xy,float); zone=np.asarray(fr.zone); core=np.asarray(fr.is_fault,bool)
fam=np.array([fw.Z.FNAMES[z][:2] if z>=0 else "" for z in zone])
phi=np.radians(-57.700734174124655); d={"iw":np.array([np.cos(phi),np.sin(phi)]),"perp":np.array([-np.sin(phi),np.cos(phi)])}
corners=np.array([[lo[0],lo[1]],[lo[0],hi[1]],[hi[0],lo[1]],[hi[0],hi[1]]])
# clip like percband
def clip(p,q):
    dd=q-p; t0,t1=0.,1.
    for k in range(2):
        for pk,qk in ((-dd[k],p[k]-lo[k]),(dd[k],hi[k]-p[k])):
            if pk==0:
                if qk<0: return None
            else:
                r=qk/pk
                if pk<0: t0=max(t0,r)
                else: t1=min(t1,r)
    return None if t0>t1 else np.r_[p+t0*dd,p+t1*dd]
for F in ("S1","S3"):
    S=[c for i in np.flatnonzero((zone>=0)&~core&(fam==F)) if (c:=clip(xy[i,:2],xy[i,2:])) is not None]; S=np.array(S)
    for nm,v in d.items():
        pc=corners@v; pmin,pmax=pc.min(),pc.max(); proj=np.c_[S[:,:2]@v,S[:,2:]@v]
        print(F,nm,"n",len(S),"extent %.1f m"%(pmax-pmin),"touch min",int((proj.min(1)<=pmin+.5).sum()),"touch max",int((proj.max(1)>=pmax-.5).sum()),
              "| frac. projection extent median %.1f m"%np.median(proj.max(1)-proj.min(1)))
    # where do damage fractures lie: corner region area share
print("box",lo,hi, "corner-triangle area share within 0.5 m of extreme projection: tiny")
