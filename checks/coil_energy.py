"""Direct 3D energy of the coils of Section 2 of the paper.
Written from the formulas in a separate review session, not from coil_check.py. Needs numpy.
E = (1/h) int dist^2(grad u G^{-1/2}, SO(3)); (P) includes the core r<h with the cutoff of the paper."""
import numpy as np
from numpy.polynomial.chebyshev import chebvander as cv
def cheb(N,a,b):
    k=np.arange(N+1);t=np.cos(np.pi*k/N);c=np.r_[2,np.ones(N-1),2]*(-1.)**k
    D=np.outer(c,1/c)/(t[:,None]-t[None,:]+np.eye(N+1));D-=np.diag(D.sum(1))
    J=D.copy();J[-1]=0;J[-1,-1]=1;I=np.linalg.inv(J);I[:,-1]=0        # antiderivative vanishing at a
    return D*2/(b-a),a+(b-a)*(t+1)/2,I*(b-a)/2
def interp(N,a,b,x): return cv(2*(x-a)/(b-a)-1,N)@np.linalg.inv(cv(np.cos(np.pi*np.arange(N+1)/N),N))
def gl(n,a,b): g,w=np.polynomial.legendre.leggauss(n);return a+(b-a)*(g+1)/2,w*(b-a)/2
dot=lambda a,b:(a*b).sum(-1,keepdims=True)
def dist2(F):
    s=np.linalg.svd(F,compute_uv=False);sg=np.where(np.linalg.det(F)<0,-1,1)
    return (s**2).sum(-1)+3-2*(s[...,0]+s[...,1]+sg*s[...,2])
def dens(U,Ux,Uy,Uxx,Uxy,Uyy,g,h,eta=None,deta=None):
    """x: arclength direction, y: other coordinate with |d_y|=g; optional cutoff eta(x)"""
    c=np.cross(Ux,Uy);J=np.sqrt(dot(c,c));nu=c/J;pr=lambda v:(v-nu*dot(nu,v))/J
    nx=pr(np.cross(Uxx,Uy)+np.cross(Ux,Uxy));ny=pr(np.cross(Uxy,Uy)+np.cross(Ux,Uyy));out=0
    if eta is None: eta,deta=1.,0.
    z,wz=gl(4,-h/2,h/2)
    for q,wq in zip(z,wz/h):
        out=out+wq*dist2(np.stack([deta*(U+q*nu)+eta*(Ux+q*nx),eta*(Uy+q*ny)/g,eta*nu],-1))
    return out
# ---------- (F)
def caseF(K,it,hs):
    gam=lambda x,y:1+0.4*np.sin(2*x-3*y)+0.15*x*x*y; gx=lambda x,y:0.8*np.cos(2*x-3*y)+0.3*x*y
    a,Nx,Nc,Ny=1.,24,20,56
    Dx,x,Ix=cheb(Nx,0,a);Dc,yc,_=cheb(Nc,-.5,.5);Dy,y,Iy=cheb(Ny,-.5,.5);X=x[:,None]
    G,Gx=gam(X,yc[None]),gx(X,yc[None]);d=lambda A:A@Dc.T
    zx=np.ones_like(G);z=Ix@zx;p=0*G
    def pq():
        zy=d(z);L=np.sqrt(G*G-zy**2);P=-zx*zy/L
        return L,P,(-zx*d(zy)/L+zx*zy*d(L)/L**2-G*Gx/L)/(K+d(p))      # z_xy cancelled by hand
    for _ in range(it):
        L,P,Q=pq();R=(d(Q)+P*(K+d(p)))/L;zx=np.sqrt(1-P*P-Q*Q);z=Ix@zx;p=Ix@R
    L,P,Q=pq();T=interp(Nc,-.5,.5,y).T;L,P,Q,pp,zz=[A@T for A in (L,P,Q,p,z)]
    e=np.exp(1j*(K*y+pp));w=Ix@((P+1j*Q)*e)+((L*e)[-1:]@Iy.T)          # x[-1]=0
    U=np.stack([w.real,w.imag,zz],-1)
    xq,wx=gl(20,0,a);yq,wy=gl(48,-.5,.5);A=interp(Nx,0,a,xq);B=interp(Ny,-.5,.5,yq)
    ev=lambda V:np.einsum('ix,jy,xyk->ijk',A,B,V,optimize=True);dx=lambda V:np.einsum('ij,jyk->iyk',Dx,V);dy=lambda V:np.einsum('ij,xjk->xik',Dy,V)
    Ux,Uy=dx(U),dy(U);D=[ev(V) for V in (U,Ux,Uy,dx(Ux),dy(Ux),dy(Uy))];g=gam(xq[:,None],yq[None])[...,None]
    err=max(abs(dot(D[1],D[1])-1).max(),abs(dot(D[1],D[2])/g).max(),abs(dot(D[2],D[2])/g**2-1).max())
    return err,[np.einsum('i,j,ij',wx,wy,dens(*D,g,h)*g[...,0]) for h in hs]
# ---------- (P)
def S(u): u=np.clip(u,0,1);return u**3*(10-15*u+6*u*u)
def dS(u): u=np.clip(u,0,1);return 30*u*u*(1-u)**2
def caseP(K,it,hs,rot=False,R=1.):
    Nr,M=20,128;Dr,r,Ir=cheb(Nr,0,R);th=2*np.pi*np.arange(M)/M;fr=np.fft.fftfreq(M,1/M);r_=r[:,None]
    def d(A,cut=9,ax=1):
        f=fr*(abs(fr)<=cut);sh=[1]*A.ndim;sh[ax]=M;B=np.fft.ifft(1j*f.reshape(sh)*np.fft.fft(A,axis=ax),axis=ax);return B.real
    def aa(r,t):                                   # F = r a ; a = 1 + r^2 q(x,y)
        X,Y=r*np.cos(t),r*np.sin(t);return 1+0*X+r*r*(0.5 if rot else (-0.3+0.25*X-0.2*X*Y+0.1*Y))
    a=aa(r_,th[None]);div=lambda A:np.concatenate([A[:-1]/r_[:-1],(Dr@A)[-1:]])
    zr=np.ones_like(a);z=Ir@zr;p=0*a
    def pq():
        s=div(d(z));l=np.sqrt(a*a-s*s);P=-zr*s/l;return l,P,(d(P)-(l+r_*(Dr@l)))/(K+d(p))
    for _ in range(it):
        l,P,Q=pq();q=div(d(Q)+P*(K+d(p)))/l;zr=np.sqrt(1-P*P-Q*Q);z=Ir@zr;p=Ir@q
    l,P,Q=pq();w=Ir@((P+1j*Q)*np.exp(1j*(K*th+p)));U=np.stack([w.real,w.imag,z],-1)
    # smooth quotient V=U/r avoids cancellation at small r
    V=np.concatenate([U[:-1]/r_[:-1,:,None],np.einsum('j,jyk->yk',Dr[-1],U)[None]])
    dr=lambda W:np.einsum('ij,jyk->iyk',Dr,W);dt=lambda W:d(W,60);V1=dr(V);V2=dr(V1);out=[];err=0
    for h in hs:
        ed=np.r_[np.linspace(.25*h,h,5),np.geomspace(h,R,int(6*np.log10(R/h))+2)[1:]];tot=np.pi*(.25*h)**2*3   # u=0: dist^2=3
        for r0,r1 in zip(ed[:-1],ed[1:]):
            rq,wq=gl(6,r0,r1);A=interp(Nr,0,R,rq);W,W1,W2=[np.einsum('ij,jyk->iyk',A,q) for q in (V,V1,V2)];rr=rq[:,None,None]
            g=(rq[:,None]*aa(rq[:,None],th[None]))[...,None]
            u,ur,urr=rr*W,W+rr*W1,2*W1+rr*W2;ut=dt(u);eta=S((rr/h-.25)/.75);de=dS((rr/h-.25)/.75)/.75/h
            err=max(err,abs(dot(ur,ur)-1).max(),abs(dot(ur,ut)/g).max(),abs(dot(ut,ut)/g**2-1).max())
            tot+=np.einsum('i,ij->',wq,dens(u,ur,ut,urr,dt(ur),dt(ut),g,h,eta,de)*g[...,0])*2*np.pi/M
        out.append(tot)
    return err,out
if __name__=='__main__':
    hs=[1e-3,1e-4,1e-5,1e-6]
    print('(F) gamma=1+0.4 sin(2x-3y)+0.15x^2y; E/(h^2 K^2) for h=',hs)
    for K in (8,16,24):
        for it in (1,3,5,7):
            e,E=caseF(K,it,hs);print('K%3d it%d metric err %.1e'%(K,it,e),' '.join('%9.4f'%(v/h**2/K**2) for v,h in zip(E,hs)),flush=True)
    print('(P) E/(h^2 K^2), and slope d(E/h^2K^2)/d ln(1/h)')
    for rot,K,it in ((True,3,1),(True,4,1),(False,8,1),(False,8,2),(False,8,4),(False,12,2),(False,12,4),(False,16,4)):
        e,E=caseP(K,it,hs,rot);q=np.array(E)/np.array(hs)**2/K**2
        print('rot' if rot else 'gen','K%3d it%d metric err %.1e'%(K,it,e),q.round(4),'slopes',(np.diff(q)/np.log(10)).round(4),flush=True)
