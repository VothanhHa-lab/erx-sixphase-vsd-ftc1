from common import *
R=load_res(); t0=time.time()
FA={}; TR={}
Tsim=1.5
for nz in [1,5,20]:
    g=R["gamma1"] if nz==1 else R["gamma%d"%nz]
    rng=np.random.default_rng(500+nz); B=128
    # knots every 0.25 s: speed target (incl. over-speed and reversal), ramp or step; load piecewise constant
    K=7; kt=np.arange(K)*0.25
    sp=rng.uniform(300,3000,(B,K)); 
    sp[rng.random((B,K))<0.08]*= -1           # reversal targets
    ov=rng.random((B,K))<0.08; sp[ov]=rng.uniform(3000,3300,ov.sum())
    step=rng.random((B,K))<0.3
    ld=rng.uniform(0,1.0,(B,K)); ld[rng.random((B,K))<0.15]=0
    ramp=0.15   # s, ramp duration
    def profile(t,Bn,sp=sp,ld=ld,step=step):
        tt=max(t-0.01,0); k=min(int(tt//0.25),K-1); tk=tt-k*0.25
        prev=sp[:,k-1] if k>0 else sp[:,0]
        a=np.where(step[:,k],1.0,min(tk/ramp,1.0))
        r=prev+(sp[:,k]-prev)*a
        return r, np.minimum(ld[:,k], tcap(r))*np.sign(np.where(r==0,1,r))   # load within the 360 V capability
    c=dict(rpm=sp[:,0].copy(),load=ld[:,0].copy(),fault=np.zeros(B,int),noise=np.full(B,float(nz)))
    m,ex=simulate(c,seed=600+nz,t_run=Tsim,profile=profile,rec_extra=True)
    z=zcur(m); J=jz(z); J[:,:400]=np.nan      # discard first 20 ms
    n0=detect(J,g)
    ratio=np.nanmax(J,1)/g
    # also alarms at 0.8 gamma
    n08=detect(J,0.8*g)
    FA[str(nz)]=dict(gamma=float(g),runs=B,time=float(B*(Tsim-0.02)),alarms=int((n0>=0).sum()),
        max_ratio=float(ratio.max()),alarms_08=int((n08>=0).sum()),
        ub_per_h=float(3/(B*(Tsim-0.02))*3600),
        speed_min=float(ex["wm"].min()*60/2/np.pi),speed_max=float(ex["wm"].max()*60/2/np.pi),
        ipk=float(np.abs(m).max()))
    if nz==1:
        i_rep=0; i_max=int(np.argmax(ratio))
        TR=dict(t=(np.arange(J.shape[1])/FS).tolist()[::10],J=[J[i_rep,::10].tolist(),J[i_max,::10].tolist()],
                w=[(ex["wm"][i_rep,::10]*30/np.pi).tolist(),(ex["wm"][i_max,::10]*30/np.pi).tolist()],
                Te=[ex["Te"][i_rep,::10].tolist(),ex["Te"][i_max,::10].tolist()],g=float(g),idx=[i_rep,i_max])
    print(nz,FA[str(nz)],round(time.time()-t0,1),flush=True)
R["falsealarm"]=FA; save_res(R); json.dump(TR,open("fa_traces.json","w"))
