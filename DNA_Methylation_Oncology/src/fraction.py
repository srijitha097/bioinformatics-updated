"""Independent locus count model and bounded fraction inference."""
import numpy as np
from scipy.special import digamma

def sample(rng, normal, tumor, f, depth, rho, error, missing=0):
    p=normal+(tumor-normal)*f
    p=np.clip(error+(1-2*error)*p,1e-7,1-1e-7)
    n=rng.poisson(depth*rng.gamma(10,.1,p.shape))
    n[rng.random(p.shape)<missing]=0
    if rho:
        s=1/rho-1
        p=rng.beta(p*s,(1-p)*s)
    k=rng.binomial(n,p)
    return k,n-k

def estimate(k,u,a,b,rho):
    """Rows are mixtures. Return point and nominal conditional Wald limits."""
    n=k+u
    d=b-a
    valid=n>0
    if np.any((valid*d**2).sum(1)==0):
        raise ValueError('No informative markers')
    ls=np.clip(((k/np.maximum(n,1)-a)*valid*d).sum(1)/(valid*d**2).sum(1),0,1)
    for name,r in [('LS',0),('Bin',0),('BB',rho)]:
        if name=='LS':
            x=ls
        else:
            lo=np.zeros(len(k))
            hi=np.ones(len(k))
            for _ in range(22):
                x=(lo+hi)/2
                p=a+x[:,None]*d
                if r:
                    s=1/r-1
                    score=digamma(k+s*p)-digamma(s*p)-digamma(u+s*(1-p))+digamma(s*(1-p))
                else:
                    score=(k-n*p)/(p*(1-p))
                up=(score*d).sum(1)>0
                lo=np.where(up,x,lo)
                hi=np.where(up,hi,x)
            x=np.where(lo==0,0,np.where(hi==1,1,(hi+lo)/2))
        p=a+x[:,None]*d
        v=p*(1-p)*(1+(n-1)*r)/np.maximum(n,1)
        w=valid*d/(v if name!='LS' else 1)
        se=np.sqrt((w*w*v).sum(1))/(w*d).sum(1)
        yield name,x,np.maximum(0,x-1.96*se),np.minimum(1,x+1.96*se)

def experiment(cfg,train,test,ids,records,pilot=False):
    rng=np.random.default_rng(cfg['seed'])
    normal,tumor=train
    hold,cases=test
    e=cfg['error']
    a,b=[e+(1-2*e)*z.mean(0) for z in train]
    reps=12 if pilot else cfg['replicates']
    for scenario,r,err,miss in [('binomial',0,e,0),('dispersed',cfg['rho'],e,0),
                                ('dropout',cfg['rho'],e,.5),('noise',.04,.02,0)]:
        for depth in cfg['depths']:
            fractions=np.repeat(cfg['fractions'],reps)
            i=rng.integers(len(hold),size=len(fractions))
            j=rng.integers(len(cases),size=len(i))
            k,u=sample(rng,hold[i],cases[j],fractions[:,None],depth,r,err,miss)
            # Null calibration with each development normal omitted from its reference.
            h=np.arange(120 if pilot else 600)%len(normal)
            ref=e+(1-2*e)*(normal.sum(0)-normal[h])/(len(normal)-1)
            null=sample(rng,normal[h],normal[h],0,depth,r,err,miss)
            for (method,x,l,v),(_,cal,_,_) in zip(estimate(k,u,a,b,cfg['rho']),estimate(*null,ref,b,cfg['rho'])):
                for idx,f0 in enumerate(fractions):
                    records.append((scenario,depth,method,f0,ids[0][i[idx]],ids[1][j[idx]],x[idx],l[idx],v[idx],k[idx].sum(),u[idx].sum()))
                for target in cfg['specificity']:
                    cut=np.quantile(cal,target,method='higher')
                    for f in cfg['fractions']:
                        mask=fractions==f
                        diff=x[mask]-f
                        pos=x[mask]>cut
                        yield [scenario,depth,method,target,f,cut,np.mean(pos),
                               np.mean((~pos)&(v[mask]>cut)),np.mean(abs(diff)),
                               np.sqrt(np.mean(diff**2)),np.mean(diff),
                               np.mean((l[mask]<=f)&(v[mask]>=f)),np.mean(v[mask]-l[mask]),
                               np.std([pos[i[mask]==q].mean() for q in np.unique(i[mask])])]
