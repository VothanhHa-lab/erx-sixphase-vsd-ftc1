from common import *
def Bk(k):
    r=k-np.floor(k); return np.sqrt(np.minimum(r,1-r))/k
R=load_res(); rows=[]
for rpm in [300,500,750,1000,1500,2000,2500,3000]:
    Ns=ns_period(rpm); Te_ms=60/(4*rpm)*1e3; trun=max(0.035,0.010+(Te_ms*1.5+2*Te_ms+4)/1e3)
    g=R["sweep"][str(rpm)]["gamma"]
    c,z,u,m=run([(rpm,.6)],1.0,2000+rpm,t_run=trun,per=16); n0=detect(jz(z),g); f=c["fault"]>0
    for w in ["10","5","2.5"]:
        N=int(float(w)*20); kap=N/Ns
        cc=c_vec(z,n0,np.full(len(n0),N)); pred,sc,err,res=decide(cc,c,n0)
        for b in np.where(f)[0]:
            a=n0[b]+Ns
            if a+Ns>z.shape[1]: continue
            seg=z[b,a:a+Ns]; cs=seg.mean(); sac=np.sqrt((abs(seg-cs)**2).mean())
            ds=np.degrees(abs(np.angle(np.exp(1j*(np.angle(cs)-true_ref(c)[b])))))
            margin=sac*Bk(kap)/(abs(cs)*np.sin(np.radians(max(15-ds,1e-3))))
            rows.append((rpm,kap,float(margin),int(sc[b]),float(err[b])))
np.save("bound_cases.npy",np.array(rows))
a=np.array(rows); print(len(a),"guaranteed",(a[:,2]<1).sum(),"ok",a[a[:,2]<1,3].mean(), "not ok among m>1",1-a[a[:,2]>=1,3].mean())
