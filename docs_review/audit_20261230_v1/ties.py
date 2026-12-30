import os, sys, json, time, numpy as np, pandas as pd, networkx as nx
for k, v in dict(P2N_BC="noflow", OVR_SITESEC="sitesec_v16", IV_T0="refit_v2", P2N_TMP="/tmp/audit_1230/p2ntmp").items(): os.environ[k] = v
WD="/home/claude/isc-stimulation/dfnhm/examples/field_analysis/windows"; EX=os.path.abspath(os.path.join(WD,"..","..")); sys.path[:0]=[WD,EX,os.path.dirname(EX)]
import p2n_core as C
CAL=json.load(open(os.path.join(EX,"out","p2n","v16u8_L160_noflow","2a_choice.json"),encoding="utf-8")); I=C.setup_env("v16u8",CAL,160)
import concept_model_v15 as CM
CAP={}; _bd=CM.build
def _wb(*a,**k): m,info=_bd(*a,**k); CAP["pop"]=np.asarray(info["pop"]); return m,info
CM.build=_wb
ON=pd.read_csv(os.path.join(EX,"out","onset_distance_v1.csv")); ONP=ON[(ON.campaign=="before")&np.isfinite(ON.t_field)&(ON.t_field>0)][["source","obs"]].drop_duplicates()
CB=pd.read_csv(os.path.join(EX,"out","coregap","c_bonds.csv"))
def build(T,si,sj,order):
    G=nx.Graph()
    for e in order:
        if T[e]<1e-14: continue
        a,b=int(si[e]),int(sj[e])
        if a!=b and (not G.has_edge(a,b) or T[e]>G[a][b]["T"]): G.add_edge(a,b,T=float(T[e]),seg=int(e))
    return G
def crit(G,T,net,pop,fid,flen):
    Tm=nx.maximum_spanning_tree(G,weight="T"); comp={v:k for k,cs in enumerate(nx.connected_components(Tm)) for v in cs}; out=[]
    for s_name,o_name in zip(ONP.source,ONP.obs):
        if s_name not in net.wells or o_name not in net.wells: continue
        s,t=int(net.wells[s_name]),int(net.wells[o_name])
        if s not in comp or t not in comp or comp[s]!=comp[t]: out.append("not connected"); continue
        p=nx.shortest_path(Tm,s,t); es=[Tm[a][b]["seg"] for a,b in zip(p[:-1],p[1:])]
        k=min(es,key=lambda e:(round(float(np.log10(T[e])),9),e)); pp=str(pop[fid[k]]); L=float(flen[fid[k]])
        out.append(("background-long" if L>=8 else "background-short") if pp=="background" else pp)
    return out
summ={}
for sd in [int(x) for x in sys.argv[1:]]:
    CAP.clear(); M=C.Model(I,sd); fw=M.fw; net=fw.m.net; si,sj=np.asarray(net.seg_i),np.asarray(net.seg_j)
    Z=np.load(os.path.join(EX,"out","scen_gk9_v28","v16u8",f"seg_{sd}.npz")); assert np.array_equal(Z["seg_i"],si) and np.array_equal(Z["seg_j"],sj)
    pop=CAP["pop"]; fid=np.asarray(net.seg_fid); zone=np.asarray(net.fr.zone); flen=np.asarray(net.fr.length,float)
    famf=np.array([fw.Z.FNAMES[z][:2] if z>=0 else "" for z in zone]); coref=pop=="core"; seal=np.asarray(net.seg_sealed,bool)
    s1c=coref[fid]&(famf[fid]=="S1"); m=s1c&seal
    T0=float(Z["rho_g"])*Z["b_pre"]**3/(12*float(Z["mu"])); lt=np.log10(T0)
    keep=T0>=1e-14
    other=keep&~m
    # ties in BASE among graph edges
    vals,cnt=np.unique(T0[keep],return_counts=True); nt=int(cnt[cnt>1].sum())
    tiebh=int(np.isin(T0[keep&Z["bh"]],vals[cnt>1]).sum())
    print(sd,"sealedS1 n",m.sum(),"logT med %.2f min %.2f"%(np.median(lt[m]),lt[m].min()),"frac sealedS1 >-13: %.3f"%(lt[m]>-13).mean(),
          "| min logT of other graph edges %.3f"%lt[other].min(), "n other in [-13,-12]",int(((lt>=-13)&(lt<=-12)&other).sum()),
          "| BASE graph edges in exact-T ties",nt,"of",int(keep.sum()),"(borehole",tiebh,")",flush=True)
    res={}
    for scn,val in (("BASE",None),("S1gap-13",-13.0),("S1gap-12",-12.0)):
        T=T0.copy()
        if val is not None: T[m]=10**val
        fwd=crit(build(T,si,sj,np.arange(len(T))),T,net,pop,fid,flen)
        rev=crit(build(T,si,sj,np.arange(len(T))[::-1]),T,net,pop,fid,flen)
        ref=CB[(CB.seed==sd)&(CB.scenario==scn)].type.tolist()
        res[scn]=dict(match_csv=fwd==ref, n_diff_reversed_order=sum(a!=b for a,b in zip(fwd,rev)), core_fwd=sum(x=="core" for x in fwd), core_rev=sum(x=="core" for x in rev), n=len(fwd))
    print("  ",res,flush=True); summ[sd]=res
json.dump(summ,open(f"/tmp/audit_1230/ties_{'_'.join(sys.argv[1:])}.json","w"),indent=1)
