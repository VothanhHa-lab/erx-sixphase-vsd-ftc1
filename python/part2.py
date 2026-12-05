from common import *
R=load_res(); t0=time.time()
def Bk(k):
    r=k-np.floor(k); return np.sqrt(np.minimum(r,1-r))/k
# delay model calibration on TRAIN set (out-of-sample for sweep)
c,z,u,m=run(TRAIN,1.0,11); n0=detect(jz(z),R["gamma1"]); f=c["fault"]>0
Te=60/(4*c["rpm"][f])*1e3; d=(n0[f]+9-200)/FS*1e3
R["delay_cal"]=dict(t0_mean=float((d-Te/8).mean()),dev_max=float((d-Te/2).max()),dev_min=float((d-Te/2).min()))
print(R["delay_cal"])
SW={}; GUAR=dict(n_guar=0,ok_guar=0,n_not=0,ok_not=0)
etas=[]
for rpm in [300,500,750,1000,1500,2000,2500,3000]:
    Ns=ns_period(rpm); Te_ms=60/(4*rpm)*1e3
    trun=max(0.035,0.010+(Te_ms*1.5+2*Te_ms+4)/1e3)
    ch,zh,uh,mh=run([(rpm,.6)],1.0,1000+rpm,t_run=trun,classes=[0],per=16); g,_,_=threshold(jz(zh))
    c,z,u,m=run([(rpm,.6)],1.0,2000+rpm,t_run=trun,per=16)
    o,n0=full_eval(c,z,u,g); f=c["fault"]>0
    dd=(n0[f]+9-200)/FS*1e3
    o["delays"]=dd.tolist(); o["pred_mean"]=Te_ms/8+R["delay_cal"]["t0_mean"]; o["pred_max_bound"]=Te_ms/2+R["delay_cal"]["dev_max"]
    o["frac_above_bound"]=float((dd>o["pred_max_bound"]).mean())
    # window bound check with measured eta (settled period: second period after crossing)
    for w in ["10","5","2.5"]:
        N=int(float(w)*20); kap=N/Ns
        cc=c_vec(z,n0,np.full(len(n0),N)); pred,sc,err,resid=decide(cc,c,n0)
        for b in np.where(f)[0]:
            a=n0[b]+Ns
            if a+Ns>z.shape[1]: continue
            seg=z[b,a:a+Ns]; cs=seg.mean(); sac=np.sqrt((abs(seg-cs)**2).mean())
            ds=np.degrees(abs(np.angle(np.exp(1j*(np.angle(cs)-true_ref(c)[b])))))
            eta=sac/abs(cs); etas.append(eta)
            guar= ds<15 and sac*Bk(kap) < abs(cs)*np.sin(np.radians(15-ds))
            if guar: GUAR["n_guar"]+=1; GUAR["ok_guar"]+=int(sc[b])
            else: GUAR["n_not"]+=1; GUAR["ok_not"]+=int(sc[b])
    SW[str(rpm)]=o
    print(rpm,round(time.time()-t0,1),{k:round(v,2) for k,v in o.items() if isinstance(v,float) and k.startswith(("acc","dmean","dmax","gamma","pred","frac","ready_mean"))},flush=True)
R["sweep"]=SW; GUAR["eta_median"]=float(np.median(etas)); GUAR["eta_p90"]=float(np.percentile(etas,90)); R["bound_check"]=GUAR
print(GUAR)
LL={}
for rpm in [1500,3000]:
  for ld in [0.05,0.1,0.2]:
    for gains in ["GA","CONV"]:
        ch,zh,uh,mh=run([(rpm,ld)],1.0,3000+rpm+int(ld*100),classes=[0],per=16,gains=gains); g,_,_=threshold(jz(zh))
        c,z,u,m=run([(rpm,ld)],1.0,4000+rpm+int(ld*100),per=16,gains=gains)
        o,n0=full_eval(c,z,u,g,windows=("10","2.5","sync")); f=c["fault"]>0
        o["cmag"]=float(np.nanmean(abs(c_vec(z,n0,np.full(len(n0),200))[f]))); o["vmag"]=float(np.nanmean(abs(v_vec(z,u,n0,np.full(len(n0),200))[f])))
        o["ipk"]=float(np.abs(m[c["fault"]==0][:,:200]).max())
        LL["%d_%.2f_%s"%(rpm,ld,gains)]=o
        print(rpm,ld,gains,{k:round(v,2) for k,v in o.items() if isinstance(v,float) and k.startswith(("acc","cmag","vmag","ipk"))},flush=True)
R["lightload"]=LL
save_res(R); print("t",time.time()-t0)
