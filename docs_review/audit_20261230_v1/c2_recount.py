import pandas as pd, json, collections
D=pd.read_csv("out/onsetscale/c_critbond.csv"); A=D[D.set=="a"]
seg=collections.Counter(); perpath=collections.Counter(); glob=set(); pathfrac=collections.Counter()
for r in A.itertuples():
    if not isinstance(r.bridges_on_path,str) or not r.bridges_on_path: continue
    xs=[x for x in r.bridges_on_path.split(";") if x]
    for x in xs: seg[x.split(":")[0]]+=1
    u=set(xs)
    for x in u: perpath[x.split(":")[0]]+=1; glob.add((r.seed,x))
    # path-level: class with most fractures on that path
for nm,c in (("segments",seg),("distinct (class,len) per path",perpath),("distinct (seed,class,len) overall",collections.Counter(k[1].split(":")[0] for k in glob))):
    n=sum(c.values()); sh={k:round(v/n,3) for k,v in c.most_common()}
    small=sh.get("damage",0)+sh.get("background-short",0)
    rd="LONG" if c.most_common(1)[0][0]=="background-long" else ("SMALL" if small>0.5 else "MIXED")
    print(nm,n,sh,"small=%.3f"%small,rd)
print("paths with bridges",sum(isinstance(s,str) and len(s)>0 for s in A.bridges_on_path), "of", len(A))
# top repeated
cc=collections.Counter()
for r in A.itertuples():
    if isinstance(r.bridges_on_path,str):
        for x,n in collections.Counter(r.bridges_on_path.split(";")).items(): cc[(r.seed,r.hs,x)]=n
print(cc.most_common(8))
