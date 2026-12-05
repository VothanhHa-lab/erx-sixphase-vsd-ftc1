from common import *
R=load_res(); t0=time.time(); g1=R["gamma1"]
HARM={5:.117,7:.118,11:.133,13:.094}
def fem(plant=True,ctrl=True):
    d={}
    if plant: d.update(psi_p=0.1169,Ld_p=0.45e-3,Lq_p=0.65e-3)      # provisional (pre-JMAG) machine parameters
    if ctrl: d.update(psi_c=0.1169,Ld_c=0.45e-3,Lq_c=0.65e-3)
    return d
def cond_run(name,seed,extra_cases=None,**kw):
    out={}
    def mk(pts,classes,s):
        c=make_cases(pts,noise=1.0,classes=classes)
        if extra_cases:
            for k,v in extra_cases.items(): c[k]=np.full(len(c["rpm"]),v)
        sens=kw.pop("sensor_fn",None)
        return c
    # calibration
    kk=dict(kw); sf=kk.pop("sensor_fn",None)
    ch=mk(TRAIN,[0],seed)
    if sf: kk["sensor"]=sf(len(ch["rpm"]),np.random.default_rng(seed))
    mh,uh=simulate(ch,seed=seed,return_u=True,**kk); gcal,mu,_=threshold(jz(zcur(mh)))
    for nm,pts,s in [("test",TEST,seed+1),("offgrid",OFFGRID,seed+2)]:
        c=mk(pts,range(13),s); kk=dict(kw); kk.pop("sensor_fn",None)
        if sf: kk["sensor"]=sf(len(c["rpm"]),np.random.default_rng(s))
        m,u=simulate(c,seed=s,return_u=True,**kk); z=zcur(m)
        o,_=full_eval(c,z,u,gcal,windows=("10","2.5","sync")); o["gamma_cal"]=gcal; o["muJ"]=mu
        J=jz(z); n0=detect(J,g1); f=c["fault"]>0; h=~f
        o["orig_FA"]=int((n0[h]>=0).sum()); o["orig_missearly"]=int(((n0[f]<0)|(n0[f]+9<200)).sum())
        cc=c_vec(z,n0,np.full(len(n0),200)); pred,sc,err,res=decide(cc,c,n0); o["orig_accC_10"]=float(100*sc.mean())
        if nm=="test":
            cc=c_vec(z,detect(J,gcal),np.full(len(n0),200)); o["cmag_mean"]=float(np.nanmean(abs(cc[f])))
        out[nm]=o
    print(name,round(time.time()-t0,1),{k:(round(v,2) if isinstance(v,float) else v) for k,v in out["test"].items() if k.startswith(("acc","orig","gamma","dmean","maxerr","FA","miss"))},flush=True)
    return out
ROB={}
ROB["fem_plant_ctrl"]=cond_run("fem pc",101,extra_cases=fem(True,True))
ROB["fem_plant_only"]=cond_run("fem p",111,extra_cases=fem(True,False))
ROB["harmonic"]=cond_run("harm",121,harm=HARM)
ROB["conv_pi"]=cond_run("conv",131,gains="CONV")
for x in [0.02,0.05]:
    ROB["gain_%g"%x]=cond_run("gain%g"%x,141+int(x*100),sensor_fn=lambda B,r,x=x: dict(gain=1+r.uniform(-x,x,(B,6))))
for a in [1.6,3.2,6.4]:
    def one(B,r,a=a):
        o=np.zeros((B,6)); o[np.arange(B),r.integers(0,6,B)]=a*r.choice([-1,1],B); return dict(offset=o)
    ROB["off1_%g"%a]=cond_run("off1 %g"%a,151+int(a*10),sensor_fn=one)
    ROB["off6_%g"%a]=cond_run("off6 %g"%a,161+int(a*10),sensor_fn=lambda B,r,a=a: dict(offset=a*r.standard_normal((B,6))))
for td in [3e-6,4e-6,6e-6]:
    ROB["dt_%g"%(td*1e6)]=cond_run("deadtime %g"%td,171+int(td*1e6),td_xyz=td)
R["robust"]=ROB; save_res(R); print("t",time.time()-t0)
