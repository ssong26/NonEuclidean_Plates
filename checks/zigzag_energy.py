"""Direct 3D energy of the folded coil with rounded creases (Section 3 of the paper).
Written from the formulas in a separate review session, not from zigzag_check.py. Needs numpy only.
Energy = (1/h) int dist^2(grad u A^{-1}, SO(3)) with u = U + zeta*nu, all creases, all of S."""
import numpy as np, sys
def cheb(N):
    k=np.arange(N+1);t=np.cos(np.pi*k/N);c=np.r_[2,np.ones(N-1),2]*(-1.)**k
    dX=t[:,None]-t[None,:]
    D=np.outer(c,1/c)/(dX+np.eye(N+1));D-=np.diag(D.sum(1))
    w=np.zeros(N+1)                                   # Clenshaw-Curtis
    for i in range(N+1):
        w[i]=2/N*(1-sum((2 if 2*j<N else 1)*np.cos(2*j*np.pi*i/N)/(4*j*j-1) for j in range(1,N//2+1)))
    w[0]/=2;w[-1]/=2
    return D,t,w
def f(x,y):  return 0.3*np.sin(2*x+y)+0.2*x*y-0.25*(x*x+y*y)       # curvature not of one sign needed
def fx(x,y): return 0.6*np.cos(2*x+y)+0.2*y-0.5*x
def f2(x,y): return 0.4*np.cos(3*x-2*y)+0.3*y
def f2x(x,y):return -1.2*np.sin(3*x-2*y)
N=36;M=9
Dy,ty,wy=cheb(N);Dy=Dy*2;Y=ty/2;wy=wy/2
gx,gw=np.polynomial.legendre.leggauss(M);gx=(gx+1)/2;gw=gw/2
Vi=np.linalg.inv(np.vander(gx,M,increasing=True))
def basis(xi,d=0):
    if d==0: V=np.array([xi**k for k in range(M)])
    if d==1: V=np.array([k*xi**max(k-1,0) if k else 0*xi for k in range(M)])
    if d==2: V=np.array([k*(k-1)*xi**max(k-2,0) if k>1 else 0*xi for k in range(M)])
    return V.T@Vi
IQ=np.array([[g**(k+1)/(k+1) for k in range(M)] for g in gx])@Vi
i0=N//2
# integration in y from y=0
A=Dy.copy();A[i0]=0;A[i0,i0]=1;IY=np.linalg.inv(A);IY[:,i0]=0
dy=lambda a:a@Dy.T
NC=20                                              # coarse y grid for the smooth unknowns (tames repeated d/dy)
Dc,tc,_=cheb(NC);Dc=Dc*2;Yc=tc/2
cv=np.polynomial.chebyshev.chebvander;UP=cv(ty,NC)@np.linalg.inv(cv(tc,NC))
def surface(K,it,f,fx):
    Y,dy=Yc,(lambda a:a@Dc.T)
    n=K*K;lam=1/n;sg=(-1.)**np.arange(n)[:,None,None]
    X=(np.arange(n)[:,None]+gx)*lam;XX=X[:,:,None];YY=Y[None,None]
    L=np.exp(f(XX,YY));Lx=L*fx(XX,YY)
    def ix(a):
        inc=lam*np.einsum('q,sqy->sy',gw,a);b=np.concatenate([0*inc[:1],np.cumsum(inc,0)[:-1]])
        return b[:,None]+lam*np.einsum('pq,sqy->spy',IQ,a)
    zx=sg*L;z=ix(zx);ph=0*z
    def pq(z,zx,ph):
        zy=dy(z);Lt=np.sqrt(L*L-zy**2);P=-zx*zy/Lt;Lty=dy(Lt)
        Q=(-zx*dy(zy)/Lt+zx*zy*Lty/Lt**2-L*Lx/Lt)/(K+dy(ph));return Lt,P,Q   # z_xy cancelled
    for _ in range(it):
        Lt,P,Q=pq(z,zx,ph);zn=sg*np.sqrt(L*L-P*P-Q*Q);pn=(dy(Q)+P*(K+dy(ph)))/Lt
        zx=zn;z=ix(zx);ph=ix(pn)
    Lt,P,Q,ph,z=[a@UP.T for a in pq(z,zx,ph)+(ph,z)];e=np.exp(1j*(K*ty/2+ph))
    a=((P+1j*Q)*e)[...,i0:i0+1]
    w=ix(a*np.ones(N+1))+(Lt*e)@IY.T
    return np.stack([w.real,w.imag,z],-1)       # [strip,node,y,3]
def S(u): u=np.clip(u,0,1);return u**4*(35-84*u+70*u*u-20*u**3)
def dS(u): v=np.clip(u,0,1);return 140*v**3*(1-v)**3
NT=24
def tgrid():                                       # Gauss panels in t in [-1,1]
    g,w=np.polynomial.legendre.leggauss(10);ed=np.linspace(-1,1,NT+1);H=ed[1]-ed[0]
    return (ed[:-1,None]+H*(g+1)/2).ravel(),(np.ones(NT)[:,None]*w*H/2).ravel(),g,H
T,WT,gg,HT=tgrid()
Vg=np.linalg.inv(np.vander((gg+1)/2,10,increasing=True))
IG=np.array([[x**(k+1)/(k+1) for k in range(10)] for x in (gg+1)/2])@Vg*HT
def cumt(a):                                       # integral from -1 along axis 0
    b=a.reshape((NT,10)+a.shape[1:]);inc=np.einsum('q,pq...->p...',WT[:10],b)
    base=np.concatenate([0*inc[:1],np.cumsum(inc,0)[:-1]])
    return (base[:,None]+np.einsum('rq,pq...->pr...',IG,b)).reshape(a.shape)
B=lambda c:S((T-c+.4)/.4)*S((c+.4-T)/.4); dB=lambda c:(dS((T-c+.4)/.4)*S((c+.4-T)/.4)-S((T-c+.4)/.4)*dS((c+.4-T)/.4))/.4
B1,B2,dB1,dB2=B(-.5),B(.5),dB(-.5),dB(.5);R=S((T+.5));dR=dS(T+.5)
def loop(a,b):
    """a,b arrays over y; returns theta(t,y), theta_t"""
    q=np.array([.6*np.ones_like(a),.6*np.ones_like(a)])
    th=lambda q:-np.pi/2+a+(np.pi+b-a)*R[:,None]-q[0]*B1[:,None]+q[1]*B2[:,None]
    for _ in range(40):
        t=th(q);c,s=np.cos(t),np.sin(t)
        r=np.array([WT@c-np.cos(-np.pi/2+a)-np.cos(np.pi/2+b),WT@s-np.sin(-np.pi/2+a)-np.sin(np.pi/2+b)])
        J=np.array([[WT@(s*B1[:,None]),-WT@(s*B2[:,None])],[-WT@(c*B1[:,None]),WT@(c*B2[:,None])]])
        det=J[0,0]*J[1,1]-J[0,1]*J[1,0]
        q=q-np.array([J[1,1]*r[0]-J[0,1]*r[1],-J[1,0]*r[0]+J[0,0]*r[1]])/det
    assert abs(r).max()<1e-12
    return th(q),(np.pi+b-a)*dR[:,None]-q[0]*dB1[:,None]+q[1]*dB2[:,None],det
dot=lambda a,b:(a*b).sum(-1,keepdims=True)
dyv=lambda a:np.einsum('ij,...jk->...ik',Dy,a)
def dens(Ux,Uy,Uxx,Uxy,Uyy,L,h):
    """thickness-averaged dist^2, plus midplane strain part"""
    c=np.cross(Ux,Uy);J=np.sqrt(dot(c,c));nu=c/J
    pr=lambda v:(v-nu*dot(nu,v))/J
    nx=pr(np.cross(Uxx,Uy)+np.cross(Ux,Uxy));ny=pr(np.cross(Uxy,Uy)+np.cross(Ux,Uyy))
    out=0
    for zt,w in ((-np.sqrt(.6),5/18),(0,8/18),(np.sqrt(.6),5/18)):
        F=np.stack([(Ux+zt*h/2*nx)/L,(Uy+zt*h/2*ny)/L,nu],-1)
        s=np.linalg.svd(F,compute_uv=False);assert np.linalg.det(F).min()>0
        out=out+w*((s-1)**2).sum(-1)
    return out
def energy(K,u,h,beta,f,layers=True):
    n=K*K;lam=1/n;s=beta*np.sqrt(h/K);assert s<lam/4,(s,lam/4)
    at=lambda j,xi,d:np.einsum('pq,qyk->pyk',basis(xi,d),u[j])/lam**d
    EL=ES=0;strain=0;dets=[]
    for j in range(n):                             # strip interiors (minus layers)
        lo=0 if j==0 else s/lam;hi=1 if j==n-1 else 1-s/lam
        g,w=np.polynomial.legendre.leggauss(6);xi=lo+(hi-lo)*(g+1)/2;w=w/2*(hi-lo)*lam
        U0,Ux,Uxx=at(j,xi,0),at(j,xi,1),at(j,xi,2);Uy=dyv(U0)
        L=np.exp(f((j+xi)[:,None]*lam,Y[None]))[...,None]
        ES+=np.einsum('p,y,py->',w,wy,dens(Ux,Uy,Uxx,dyv(Ux),dyv(Uy),L,h))
    for j in range(1,n):                           # crease between strip j-1 and j
        x0=j*lam;sg=(-1.)**j;e0=np.array([0.]);e1=np.array([1.])
        tau=dyv(at(j,e0,0))[0];pp=at(j,e0,1)[0];pm=at(j-1,e1,1)[0];L0=np.exp(f(x0,Y))[:,None]
        th=tau/np.sqrt(dot(tau,tau));e3=np.zeros_like(tau);e3[:,2]=sg
        n2=e3-th*dot(e3,th);n2/=np.sqrt(dot(n2,n2));n1=np.cross(n2,th)
        nrm=lambda p:(lambda v:v/np.sqrt(dot(v,v)))(p-th*dot(p,th))
        qp,qm=nrm(pp),nrm(pm);ang=lambda q:np.arctan2(dot(q,n2),dot(q,n1))[:,0]
        a=ang(qm)+np.pi/2;b=ang(qp)-np.pi/2
        t,tt,det=loop(a,b);dets.append(det.min())
        ct=L0*(np.cos(t)[...,None]*n1+np.sin(t)[...,None]*n2);ctt=L0*tt[...,None]*(-np.sin(t)[...,None]*n1+np.cos(t)[...,None]*n2)
        c=cumt(ct)-L0*qm
        # return to the actual one-sided derivatives
        ch=S((abs(T)-.2)/.6)[:,None,None];dch=(dS((abs(T)-.2)/.6)/.6*np.sign(T))[:,None,None];Tt=T[:,None,None]
        dl=np.where(Tt>0,pp-L0*qp,pm-L0*qm)
        c=c+Tt*ch*dl;ctt=ctt+(2*dch)*dl;ct=ct+(ch+Tt*dch)*dl     # chi'' term is O(K^-n) and omitted in c_tt
        hat=np.where(Tt>0,pp,pm)
        br=c-Tt*hat;brt=ct-hat
        assert abs(br[0]).max()<1e-9 and abs(br[-1]).max()<1e-9,(abs(br[0]).max(),abs(br[-1]).max())
        r=T>0;V=[np.zeros((len(T),N+1,3)) for _ in range(3)]
        for d in range(3):
            V[d][r]=at(j,s*T[r]/lam,d);V[d][~r]=at(j-1,1+s*T[~r]/lam,d)
        U=V[0]+s*br;Ux=V[1]+brt;Uxx=V[2]+ctt/s;Uy=dyv(U);L=np.exp(f(x0+s*T[:,None],Y[None]))[...,None]
        EL+=s*np.einsum('p,y,py->',WT,wy,dens(Ux,Uy,Uxx,dyv(Ux),dyv(Uy),L,h))
        E2=max(abs(dot(Ux,Ux)-L*L).max(),abs(dot(Ux,Uy)).max(),abs(dot(Uy,Uy)-L*L).max());strain=max(strain,E2)
    return ES,EL,s,strain,min(np.abs(dets))
def case(name,F,Fx,K,it,hs):
    u=surface(K,it,F,Fx);out=[]
    for h in hs:
        if np.sqrt(h/K)>=1/(4*K*K): continue
        ES,EL,s,st,d=energy(K,u,h,1.,F);E=ES+EL
        out.append('%s K%2d it%d h=%.0e s=%.1e strips %.3e layers %.3e E/h^1.5=%9.2f E/(K^2.5 h^1.5)=%7.3f layer metric err/(K s)=%.2f mindet %.3f'%(name,K,it,h,s,ES,EL,E/h**1.5,E/h**1.5/K**2.5,st/K/s,d))
    return '\n'.join(out)
if __name__=='__main__':                           # usage: zigzag_energy.py metric K iterations
    F=dict(L1=(f,fx),L2=(f2,f2x))[sys.argv[1]]
    print(case(sys.argv[1],*F,int(sys.argv[2]),int(sys.argv[3]),(1e-5,1e-6,1e-7,1e-8)))
