"""Cheapest convex/concave switch, E + |det D2f - 1|_1/eta. Did not converge under grid refinement; no conclusion is drawn (end of Section 11).
usage: python type_change.py LEVELS   (3 -> 129 grid, 4 -> 257 grid)"""
import numpy as np
from scipy.optimize import minimize
from scipy.ndimage import zoom, gaussian_filter
def setup(n):
    h=2/(n-1); x=np.linspace(-1,1,n); X,Y=np.meshgrid(x,x,indexing='ij')
    Xi,Yi=X[1:-1,1:-1],Y[1:-1,1:-1]
    p=((Xi-.65)**2+Yi**2<.15**2).astype(float); m=((Xi+.65)**2+Yi**2<.15**2).astype(float)
    return h,X,Y,p,m

def fun(v,n,h,p,m,eta,mu,K,full=False):
    f=v.reshape(n,n); c=f[1:-1,1:-1]
    a=(f[2:,1:-1]-2*c+f[:-2,1:-1])/h**2; b=(f[1:-1,2:]-2*c+f[1:-1,:-2])/h**2
    d=(f[2:,2:]-f[2:,:-2]-f[:-2,2:]+f[:-2,:-2])/(4*h*h)
    e=a*b-d*d-1; r=np.sqrt(e*e+mu*mu); w=h*h
    E=w*np.sum(a*a+b*b+2*d*d); D=w*np.sum(r-mu)
    q=p-m; s=p+m
    P=K*w*np.sum(s*((a-q)**2+(b-q)**2+2*d*d))
    if full: return E,w*np.sum(np.abs(e)),P,(a,b,d,e)
    t=e/r/eta
    ga=w*(2*a+t*b+2*K*s*(a-q)); gb=w*(2*b+t*a+2*K*s*(b-q)); gd=w*(4*d-2*t*d+4*K*s*d)
    g=np.zeros((n,n))
    g[2:,1:-1]+=ga/h**2; g[:-2,1:-1]+=ga/h**2; g[1:-1,1:-1]-=2*(ga+gb)/h**2
    g[1:-1,2:]+=gb/h**2; g[1:-1,:-2]+=gb/h**2
    G=gd/(4*h*h); g[2:,2:]+=G; g[2:,:-2]-=G; g[:-2,2:]-=G; g[:-2,:-2]+=G
    return E+D/eta+P,g.ravel()

def solve(eta,seed,n0=33,levels=2,it=4000):
    rng=np.random.default_rng(seed); n=n0; h,X,Y,p,m=setup(n)
    ww=.2+.3*rng.random(); s=np.tanh(X/ww)
    f=.5*s*(X**2+Y**2)+ .3*rng.random()*gaussian_filter(rng.normal(size=(n,n)),4)*4
    for L in range(levels):
        h,X,Y,p,m=setup(n)
        for mu in ([.3,.05] if L==0 else [.05]):
            for et in ([4*eta,2*eta,eta] if (L==0 and mu==.3) else [eta]):
                r=minimize(fun,f.ravel(),args=(n,h,p,m,et,mu,50.),jac=True,method='L-BFGS-B',options=dict(maxiter=it,maxfun=2*it,maxcor=30))
                f=r.x.reshape(n,n)
        if L<levels-1:
            n=2*n-1; f=zoom(f,n/f.shape[0],order=3)
            f=gaussian_filter(f,.7,mode='nearest')
    E,D,P,_=fun(f.ravel(),n,h,p,m,eta,.05,50.,True)
    return r.fun,E,D,P,f

def job(a):
    eta,s,lev=a
    return a,solve(eta,s,n0=33,levels=lev,it=4000)

if __name__=="__main__":
    import sys
    from concurrent.futures import ProcessPoolExecutor
    lev=int(sys.argv[1]) if len(sys.argv)>1 else 3
    etas=[.4,.2,.1,.05,.025,.0125,.00625] if lev==3 else [.1,.05,.025,.0125]
    seeds=range(8) if lev==3 else (0,6)
    with ProcessPoolExecutor() as ex:
        for a,r in ex.map(job,[(e,s,lev) for e in etas for s in seeds]):
            print(a,"total %.4f E %.4f L1err %.4f anchor %.4f"%r[:4],flush=True)
