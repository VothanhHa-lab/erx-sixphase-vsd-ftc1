from common import *
import sim6
R=load_res(); t0=time.time()
# rated point steady state (noise-free)
c=dict(rpm=np.array([3000.]),load=np.array([1.0]),fault=np.zeros(1,int),noise=np.zeros(1))
m,ex=simulate(c,seed=1,t_pre=0.05,t_run=0.03,rec_extra=True)
iph=ex["iph"].transpose(1,2,0)[0]; v=iph@T.T
th=None
R["rated"]=dict(Te_mean=float(ex["Te"][0].mean()),ipk=float(np.abs(iph).max()),
                idq_amp=float(np.hypot(v[:,0],v[:,1]).mean()))
# step halving AU 3000/0.6 noise-free
out={}
for dt in [5e-6,2.5e-6]:
    sim6.P["dt"]=dt
    c=dict(rpm=np.array([3000.]),load=np.array([.6]),fault=np.array([1]),noise=np.zeros(1))
    m,ex=simulate(c,seed=7,t_pre=0.03,t_fault=0.04,t_run=0.08,rec_extra=True)
    z=zcur(m)[0]; Te=ex["Te"][0]; iph=ex["iph"].transpose(1,2,0)[0]
    out[str(dt)]=dict(Te_post=float(Te[900:1600].mean()),zrms_post=float(np.sqrt((abs(z[900:1600])**2).mean())),
        ipk_post=float(np.abs(iph[900:1600]).max()),zrms_pre=float(np.sqrt((abs(z[200:800])**2).mean())))
sim6.P["dt"]=5e-6
a,b=out["5e-06"],out["2.5e-06"]
R["step_check"]=dict(dTe=100*abs(a["Te_post"]-b["Te_post"])/abs(b["Te_post"]),dz=100*abs(a["zrms_post"]-b["zrms_post"])/b["zrms_post"],
    dpk=100*abs(a["ipk_post"]-b["ipk_post"])/b["ipk_post"],dzpre=abs(a["zrms_pre"]-b["zrms_pre"]),raw=out)
print(R["rated"],R["step_check"])
# demo AU fault both controllers, noise 1 A
demo={}
for gname in ["CONV","GA"]:
    c=dict(rpm=np.array([3000.]),load=np.array([.6]),fault=np.array([1]),noise=np.ones(1))
    m,ex=simulate(c,seed=9,t_pre=0.03,t_fault=0.04,t_run=0.08,gains=gname,rec_extra=True)
    z=zcur(m)[0]; J=jz(zcur(m))[0]; Te=ex["Te"][0]; iph=ex["iph"].transpose(1,2,0)[0]; w=ex["wm"][0]*30/np.pi
    n0=detect(J[None],R["gamma1"])[0]
    pre=slice(200,800); post=slice(900,1600)
    demo[gname]=dict(t=(np.arange(len(J))/FS).tolist(),iabc=iph[:,:3].T.tolist(),z1=z.real.tolist(),z2=z.imag.tolist(),J=np.nan_to_num(J).tolist(),Te=Te.tolist(),
        idx=dict(Tm_pre=float(Te[:800].mean()),Tm_post=float(Te[900:1600].mean()),rip_pre=float(np.ptp(Te[pre])),rip_post=float(np.ptp(Te[post])),
                 z_pre=float(np.sqrt((abs(z[pre])**2).mean())),z_post=float(np.sqrt((abs(z[post])**2).mean())),
                 wmin=float(w[900:].min()),ipk=float(np.abs(iph[900:]).max()),alarm_ms=float((n0+9-800)/FS*1e3)))
    print(gname,demo[gname]["idx"])
json.dump(demo,open("demo.json","w"))
R["demo"]={k:v["idx"] for k,v in demo.items()}
# healthy-set share of centroid magnitude in AU demo (contribution of XYZ phase means)
# timing: C and V rules, 416 windows
c,z,u,m=run(TEST,1.0,12); n0=detect(jz(z),R["gamma1"]); TM={}
import timeit
for w in ["2.5","10"]:
    N=int(float(w)*20); a=np.maximum(n0,0)
    idx=a[:,None]+np.arange(N)[None,:]
    Z=np.take_along_axis(z,idx,1); U=np.take_along_axis(u,idx,1)
    refs=np.array([ANALYTIC[k] for k in NAMES[1:]])
    def fC():
        cc=Z.mean(1); d=np.angle(np.exp(1j*(np.angle(cc)[:,None]-refs))); return np.argmin(abs(d),1)
    def fV():
        e=P["Rs"]*Z.mean(1)+P["Lz"]*(Z[:,-1]-Z[:,0])/(N/FS)-U.mean(1); d=np.angle(np.exp(1j*(np.angle(e)[:,None]-refs))); return np.argmin(abs(d),1)
    for nm,fn in [("C",fC),("V",fV)]:
        ts=[timeit.timeit(fn,number=20)/20 for _ in range(7)]
        TM[nm+"_"+w]=float(np.median(ts)/len(n0)*1e3)
R["timing_ms_per_window"]=TM; print(TM)
save_res(R); print("t",time.time()-t0)
