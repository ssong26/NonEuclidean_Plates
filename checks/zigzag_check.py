"""Folded coil of Section 3 of the paper: rebuild the creased surface and measure its metric directly;
solve the closing conditions of the crease-rounding loop. Needs numpy, sympy."""
import numpy as np, sympy as sp
def cheb(N):
    t=np.cos(np.pi*np.arange(N+1)/N);c=np.r_[2,np.ones(N-1),2]*(-1.)**np.arange(N+1)
    X=np.tile(t[:,None],(1,N+1));dX=X-X.T;D=np.outer(c,1/c)/(dX+np.eye(N+1));return D-np.diag(D.sum(1)),t
f=lambda X,Y: sp.Rational(3,10)*sp.sin(2*X+Y)+sp.Rational(1,5)*X*Y-sp.Rational(1,4)*(X**2+Y**2)
def full(K,f,iters,m=8,N=22,ny=200):
    D,yy=cheb(N);D=D/0.5;yy=yy*0.5;n=K*K;lam=1/n
    gx,gw=np.polynomial.legendre.leggauss(m);gx=(gx+1)/2;gw=gw/2
    Vi=np.linalg.inv(np.vander(gx,m,increasing=True))
    IV=np.array([[g**(k+1)/(k+1) for k in range(m)] for g in gx])@Vi
    DX=np.array([[k*g**(k-1) if k else 0 for k in range(m)] for g in gx])@Vi/lam
    X=(np.arange(n)[:,None]+gx)*lam;s=(-1.0)**np.arange(n)[:,None,None]
    xs=sp.symbols('X Y');F=sp.exp(f(*xs));Lf=sp.lambdify(xs,F,'numpy');Lxf=sp.lambdify(xs,F.diff(xs[0]),'numpy')
    XX=X[:,:,None];YY=yy[None,None,:];Lv=Lf(XX,YY)*np.ones((n,m,N+1));Lx=Lxf(XX,YY)*np.ones_like(Lv)
    dy=lambda A:A@D.T
    def integ(A):
        inc=lam*np.einsum('q,sqy->sy',gw,A);base=np.vstack([0*inc[:1],np.cumsum(inc,0)[:-1]])
        return base[:,None,:]+lam*np.einsum('pq,sqy->spy',IV,A)
    zx=s*Lv;ph=np.zeros_like(Lv)          # start of Lemma 3.1: z_x=sigma*lambda, phi=0
    z=integ(zx)
    def aux(z,zx,ph):
        zy=dy(z);Lt=np.sqrt(Lv**2-zy**2);P=-zx*zy/Lt;Ltx=(Lv*Lx-zy*dy(zx))/Lt
        return Lt,P,(dy(P)-Ltx)/(K+dy(ph))
    for _ in range(iters):
        Lt,P,Q=aux(z,zx,ph);R=(dy(Q)+P*(K+dy(ph)))/Lt
        zx=s*np.sqrt(Lv**2-P**2-Q**2);z=integ(zx);ph=integ(R)
    Lt,P,Q=aux(z,zx,ph)
    D2,y2=cheb(ny);D2=D2/0.5;y2=y2*0.5;mid=ny//2;cv=np.polynomial.chebyshev.chebvander
    T=cv(y2*2,N)@np.linalg.inv(cv(yy*2,N));up=lambda A:A@T.T
    e=np.exp(1j*(K*y2+up(ph)));g=up(Lt)*e
    Dm=D2.copy();Dm[mid]=0;Dm[mid,mid]=1;rhs=g.copy();rhs[...,mid]=0
    W=np.linalg.solve(Dm,rhs.reshape(-1,ny+1).T).T.reshape(g.shape)
    h=((up(P)+1j*up(Q))*e)[...,mid]
    inc=lam*np.einsum('q,sq->s',gw,h);b=np.r_[0,np.cumsum(inc)[:-1]]
    W=W+(b[:,None]+lam*np.einsum('pq,sq->sp',IV,h))[:,:,None];Z=up(z)
    wx=np.einsum('pq,sqy->spy',DX,W);wy=W@D2.T;Zx=np.einsum('pq,sqy->spy',DX,Z);Zy=Z@D2.T
    L2=(Lf(XX,y2[None,None,:]))**2
    return [abs(abs(wx)**2+Zx**2-L2).max(),abs((wx*wy.conj()).real+Zx*Zy).max(),abs(abs(wy)**2+Zy**2-L2).max()]
for K in (8,16,24):
    print('K',K,'(E,F,G errors) for 1,2,3,4 iterations:',[['%.1e'%v for v in full(K,f,it)] for it in (1,2,3,4)])
t=np.linspace(-1,1,40001);trap=lambda v:np.sum((v[1:]+v[:-1])/2)*(t[1]-t[0])
S=lambda u:np.where(u<=0,0,np.where(u>=1,1,u**3*(10-15*u+6*u*u)))
bump=lambda c,r:np.where(abs(t-c)<r,(1-((t-c)/r)**2)**3,0)
for a,b in ((0,0),(.1,.05),(-.1,.1),(.1,-.1),(-.1,-.1)):
    th=lambda q:-np.pi/2+a+(np.pi+b-a)*S(t+.5)-q[0]*bump(-.5,.4)+q[1]*bump(.5,.4)
    G=lambda q:np.array([trap(np.cos(th(q)))-np.cos(-np.pi/2+a)-np.cos(np.pi/2+b),trap(np.sin(th(q)))-np.sin(-np.pi/2+a)-np.sin(np.pi/2+b)])
    q=np.array([1.5,1.5])
    for _ in range(30):
        J=np.array([(G(q+d)-G(q-d))/2e-5 for d in np.eye(2)*1e-5]).T;q=q-np.linalg.solve(J,G(q))
    print('loop',a,b,q.round(3),'res %.0e'%abs(G(q)).max(),'det %.3f'%np.linalg.det(J))
