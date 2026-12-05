# base sets, thresholds, detection, signatures, rules, phase-mean baseline, noise sets
from common import *
R=load_res(); t0=time.time()
D={}
for name,pts,seed in [("train",TRAIN,11),("val",VAL,14),("test",TEST,12),("offgrid",OFFGRID,13)]:
    D[name]=run(pts,1.0,seed)
c,z,u,m=D["train"]; h=c["fault"]==0
g,mu,sd=threshold(jz(z[h])); R["gamma1"]=g; R["muJ1"]=mu; R["sdJ1"]=sd
n0=detect(jz(z),g)
refs={}
for k in range(1,13):
    sel=(c["fault"]==k)&(n0>=0)
    cc=c_vec(z[sel],n0[sel],np.full(sel.sum(),200))
    refs[NAMES[k]]=float(np.degrees(np.angle(np.mean(np.exp(1j*np.angle(cc))))))
R["refs_trained"]=refs
R["refs_dev_max"]=float(max(abs(np.degrees(np.angle(np.exp(1j*np.radians(refs[k]-np.degrees(ANALYTIC[k])))))) for k in refs))
for name in D:
    c,z,u,m=D[name]; o,n0=full_eval(c,z,u,g); R["set_"+name]=o
    # phase mean baseline on test-like sets
    for w in ["10","5","2.5"]:
        Ns=windows_for(c,w); pm=phase_mean_rule(m,n0,Ns); o["accPM_"+w]=float(100*score(c,n0,pm).mean())
    Nw=np.array([max(1,int(0.010*r*4/60))*ns_period(r) for r in c["rpm"]])
    pm=phase_mean_rule(m,n0,Nw); o["accPM_whole"]=float(100*score(c,n0,pm).mean())
    print(name,{k:round(v,2) if isinstance(v,float) else v for k,v in o.items()},flush=True)
# signature table on test
c,z,u,m=D["test"]; n0=detect(jz(z),g); sig={}
for k in range(13):
    sel=c["fault"]==k
    Ns=np.full(sel.sum(),200); a=n0[sel]
    if k==0:
        cc=np.array([z[b,200:400].mean() for b in np.where(sel)[0]]); rms=np.sqrt((abs(z[sel,200:400])**2).mean(1))
        sig["H"]=dict(cmag=float(abs(cc).mean()),rms=float(rms.mean()))
        continue
    zz=z[sel]; cc=c_vec(zz,a,Ns); vv=v_vec(zz,u[sel],a,Ns)
    rms=np.array([np.sqrt((abs(zz[i,a[i]:a[i]+200])**2).mean()) for i in range(len(a))])
    sig[NAMES[k]]=dict(cmag=float(np.nanmean(abs(cc))),rms=float(rms.mean()),rms_sd=float(rms.std()),
        vmag=float(np.nanmean(abs(vv))),delay=float(((a+9-200)/FS*1e3).mean()),
        angC=float(np.degrees(np.angle(np.nanmean(np.exp(1j*np.angle(cc)))))),angV=float(np.degrees(np.angle(np.nanmean(np.exp(1j*np.angle(vv)))))))
R["signature"]=sig
fz=c["fault"]>0; ccall=c_vec(z,n0,np.full(len(n0),200)); R["test_cmag_range"]=[float(np.nanmin(abs(ccall[fz]))),float(np.nanmax(abs(ccall[fz])))]
vall=v_vec(z,u,n0,np.full(len(n0),200)); R["test_vmag_range"]=[float(np.nanmin(abs(vall[fz]))),float(np.nanmax(abs(vall[fz])))]
np.savez_compressed("test_vectors.npz",c=ccall,v=vall,fault=c["fault"],v25=v_vec(z,u,n0,np.full(len(n0),50)),c25=c_vec(z,n0,np.full(len(n0),50)))
# noise 5 / 20
for nz,s in [(5,21),(20,22)]:
    ch,zh,uh,mh=run(TRAIN,nz,s,classes=[0]); gg,mu_,sd_=threshold(jz(zh)); R["gamma%d"%nz]=gg; R["muJ%d"%nz]=mu_
    for nm,pts,ss in [("test",TEST,s+100),("offgrid",OFFGRID,s+200)]:
        c,z,u,m=run(pts,nz,ss); o,n0=full_eval(c,z,u,gg); R["%s_%dA"%(nm,nz)]=o
        o["FA_with_gamma1"]=int((detect(jz(z[c["fault"]==0]),g)>=0).sum())
        print(nm,nz,{k:round(v,2) if isinstance(v,float) else v for k,v in o.items()},flush=True)
save_res(R); pickle.dump(refs,open("refs.pkl","wb"))
print("t",time.time()-t0)
