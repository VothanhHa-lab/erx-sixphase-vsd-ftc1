from common import *
R=load_res(); t0=time.time(); g1=R["gamma1"]
def vecs(c,z,u,n0,w="sync"):
    Ns=windows_for(c,w); return c_vec(z,n0,Ns), v_vec(z,u,n0,Ns)
def resid(vec):
    r=np.full(len(vec),np.nan); ok=np.isfinite(vec); r[ok]=np.degrees(classify(vec[ok],ANALYTIC)[1]); return r
# --- plausibility thresholds from TRAIN single-switch faults only
c,z,u,m=run(TRAIN,1.0,11); n0=detect(jz(z),g1); f=(c["fault"]>0)&(n0>=0)
C,V=vecs(c,z,u,n0); rV=resid(V)[f]; mV=np.abs(V[f]); rC=resid(C)[f]
PL=dict(rV_max_train=float(np.nanmax(rV)),mV_min_train=float(np.nanmin(mV)),rC_max_train=float(np.nanmax(rC)))
PL["r_thr"]=float(2*PL["rV_max_train"]); PL["m_thr"]=float(0.5*PL["mV_min_train"])
print(PL)
def plaus(V):
    r=resid(V); return (np.abs(V)>=PL["m_thr"])&(r<=PL["r_thr"])
# test single-switch false rejection
c,z,u,m=run(TEST,1.0,12); n0=detect(jz(z),g1); f=(c["fault"]>0)&(n0>=0)
C,V=vecs(c,z,u,n0); PL["test_single_accept"]=float(plaus(V)[f].mean()*100)
for nz,s in [(5,21),(20,22)]:
    c,z,u,m=run(TEST,nz,s+100); n0=detect(jz(z),R["gamma%d"%nz]); f=(c["fault"]>0)&(n0>=0)
    C,V=vecs(c,z,u,n0); PL["test_single_accept_%dA"%nz]=float(plaus(V)[f].mean()*100)
print(PL,flush=True)
# --- double faults
sw=list(range(1,13)); pairs=[(a,b) for i,a in enumerate(sw) for b in sw[i+1:] if (a-1)//2!=(b-1)//2]
assert len(pairs)==60
rpm=[];ld=[];f1=[];f2=[]
for (a,b) in pairs:
    for (s,l) in TEST:
        for _ in range(8): rpm.append(s); ld.append(l); f1.append(a); f2.append(b)
cd=dict(rpm=np.array(rpm,float),load=np.array(ld),fault=np.array(f1),noise=np.ones(len(rpm)))
f2=np.array(f2)
m,u=simulate(cd,seed=301,return_u=True,fault2=f2); z=zcur(m); n0=detect(jz(z),g1)
C,V=vecs(cd,z,u,n0)
set_=lambda k:(k-1)//6; pol=lambda k:(k-1)%2
cat=np.array(["same set, same pol." if set_(a)==set_(b) and pol(a)==pol(b) else "same set, opp. pol." if set_(a)==set_(b) else "diff. sets, same pol." if pol(a)==pol(b) else "diff. sets, opp. pol." for a,b in zip(f1,f2)])
predC=np.zeros(len(n0),int); okc=np.isfinite(C); predC[okc]=classify(C[okc],ANALYTIC)[0]
predV=np.zeros(len(n0),int); okv=np.isfinite(V); predV[okv]=classify(V[okv],ANALYTIC)[0]
DF={}
for k in list(dict.fromkeys(cat))+["all"]:
    sel=np.ones(len(cat),bool) if k=="all" else cat==k
    al=n0[sel]>=0; d=(n0[sel][al]+9-200)/FS*1e3
    DF[k]=dict(cases=int(sel.sum()),alarm=float(100*al.mean()),dmean=float(d.mean()),dmax=float(d.max()),
      residC_med=float(np.nanmedian(resid(C)[sel])),residV_med=float(np.nanmedian(resid(V)[sel])),
      hitC=float(100*np.mean((predC[sel]==np.array(f1)[sel])|(predC[sel]==f2[sel]))),
      hitV=float(100*np.mean((predV[sel]==np.array(f1)[sel])|(predV[sel]==f2[sel]))),
      flagged=float(100*np.mean(~plaus(V)[sel][al])))
    print(k,{a:round(b,1) for a,b in DF[k].items()},flush=True)
# --- sensor faults
SF={}
for name,mk in [("offset +20 A",lambda B,r,i: dict(onset=True,offset=np.eye(6)[i]*20.0)),
                ("gain x0.5",lambda B,r,i: dict(onset=True,gain=1-0.5*np.eye(6)[i])),
                ("stuck at zero",lambda B,r,i: dict(onset=True,stuck=i))]:
    cs=make_cases(TEST,noise=1.0,per=48,classes=[0]); B=len(cs["rpm"]); r=np.random.default_rng(401)
    i=r.integers(0,6,B)
    m,u=simulate(cs,seed=402,return_u=True,sensor=mk(B,r,i)); z=zcur(m); n0=detect(jz(z),g1)
    al=n0>=0; C,V=vecs(cs,z,u,n0)
    SF[name]=dict(cases=B,alarm=float(100*al.mean()),dmean=float(((n0[al]+9-200)/FS*1e3).mean()) if al.any() else None,
        cmag_med=float(np.nanmedian(abs(C[al]))) if al.any() else None,vmag_med=float(np.nanmedian(abs(V[al]))) if al.any() else None,
        flagged=float(100*np.mean(~plaus(V)[al])) if al.any() else None)
    print(name,SF[name],flush=True)
R["plaus"]=PL; R["double"]=DF; R["sensorfault"]=SF; save_res(R); print("t",time.time()-t0)
