"""Coils of Section 2 of the paper. (F) rebuild surface, measure metric; (P) residuals. Needs numpy."""
import numpy as np
def cheb(N):
    t=np.cos(np.pi*np.arange(N+1)/N);c=np.r_[2,np.ones(N-1),2]*(-1.)**np.arange(N+1)
    X=np.tile(t[:,None],(1,N+1));dX=X-X.T;D=np.outer(c,1/c)/(dX+np.eye(N+1));return D-np.diag(D.sum(1)),t
def antider(D,A,k):
    M=D.copy();M[k]=0;M[k,k]=1;B=A.copy();B[k]=0;return np.linalg.solve(M,B)
def fermi(K,iters,Nx=30,ny=160,N=26):
    Dx,tx=cheb(Nx);Dx=Dx*2;x=(tx+1)/2;Dy,ty=cheb(ny);Dy=Dy*2;y=ty/2;k0=Nx;m=ny//2
    X,Y=x[:,None],y[None,:];G=1+0.3*np.sin(3*X+2*Y)+0.2*X*Y;Kg=2.7*np.sin(3*X+2*Y)/G
    D,t=cheb(N);D=D*2;yc=t/2;Yc=yc[None,:]
    g=1+0.3*np.sin(3*X+2*Yc)+0.2*X*Yc;gx=0.9*np.cos(3*X+2*Yc)+0.2*Yc;d=lambda A:A@D.T
    zx=np.ones_like(g);z=antider(Dx,zx,k0);p=0*g
    def aux():
        zy=d(z);L=np.sqrt(g*g-zy**2);P=-zx*zy/L;return L,P,(d(P)-(g*gx-zy*d(zx))/L)/(K+d(p))
    for _ in range(iters):
        L,P,Q=aux();R=(d(Q)+P*(K+d(p)))/L;zx=np.sqrt(1-P*P-Q*Q);z=antider(Dx,zx,k0);p=antider(Dx,R,k0)
    L,P,Q=aux();cv=np.polynomial.chebyshev.chebvander
    T=cv(y*2,N)@np.linalg.inv(cv(yc*2,N));up=lambda A:A@T.T
    e=np.exp(1j*(K*y+up(p)));W=antider(Dx,(up(P)+1j*up(Q))*e,k0)          # the map w of Section 2
    W=W+antider(Dy,(up(L)*e)[k0:k0+1].T,m).T;U=np.stack([W.real,W.imag,up(z)])
    dx=lambda A:np.einsum('ij,ajk->aik',Dx,A);Ux=dx(U);Uy=U@Dy.T
    err=max(abs((Ux*Ux).sum(0)-1).max(),abs((Ux*Uy).sum(0)).max(),abs((Uy*Uy).sum(0)-G*G).max())
    H=max(np.sqrt((B**2).sum(0)).max() for B in (dx(Ux),Uy@Dy.T,Ux@Dy.T))
    return err,H,Kg.min(),Kg.max()
def polar(K,iters,Nr=30,M=32):
    Dr,t=cheb(Nr);Dr=Dr*2;r=(t+1)/2;k0=Nr;th=2*np.pi*np.arange(M)/M;fr=np.fft.fftfreq(M,1/M)
    d=lambda A:np.fft.ifft(1j*fr*(abs(fr)<M/2)*np.fft.fft(A,axis=1),axis=1).real
    r_=r[:,None];x,y=r_*np.cos(th),r_*np.sin(th);a=1+r_**2*(-0.35+0.2*x-0.15*x*y)
    def dv(A):
        B=np.empty_like(A);B[:Nr]=A[:Nr]/r_[:Nr];B[Nr]=(Dr@A)[Nr];return B
    zx=np.ones_like(a);z=antider(Dr,zx,k0);p=0*a
    def aux():
        s=dv(d(z));l=np.sqrt(a*a-s*s);P=-zx*s/l;return l,P,(d(P)-(l+r_*(Dr@l)))/(K+d(p))
    for _ in range(iters):
        l,P,Q=aux();S=dv(d(Q)+P*(K+d(p)))/l;zx=np.sqrt(1-P*P-Q*Q);z=antider(Dr,zx,k0);p=antider(Dr,S,k0)
    l,P,Q=aux();S=dv(d(Q)+P*(K+d(p)))/l            # right side of (2.3), smooth at r=0
    return max(abs(zx-np.sqrt(1-P*P-Q*Q)).max(),abs(Dr@p-S).max())
if __name__=='__main__':
    for K in (8,16,32):
        v=fermi(K,4);print('F K',K,['%.1e'%fermi(K,i)[0] for i in (1,2,3,4)],'max|D2u|/K %.2f'%(v[1]/K),'curv %.1f %.1f'%v[2:])
        print('P K',K,['%.1e'%polar(K,i) for i in (1,2,3,4)])
