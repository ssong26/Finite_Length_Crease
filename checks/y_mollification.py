"""Numerical illustration for Section 4, Step 2 (smoothing in y only). Not part of the proof. (a) J converges uniformly incl. y=0, (b) J_y stays bounded, control: W_yy=O(k),
(c) after the axis replacement with 0<beta<1 J has no jump at y-knots."""
import sys,numpy as np
from scipy.interpolate import BSpline
z=np.load(sys.argv[1]);c=z['c'].reshape(3,42,16,16).copy();c[1:,0]=c[1:,0,:1];K=(z['sk'],z['tk'],z['yk']);kn=[np.r_[[k[0]]*4,np.repeat(k[1:-1],2),[k[-1]]*4] for k in K];R1=np.exp(-3.5);dl=.1
B=[BSpline(k,np.eye(len(k)-4),3) for k in kn]; gx,gw=np.polynomial.legendre.leggauss(12); par=np.array([1.,-1.,1.])  # parity U,V,W
def ext(y,n): # derivative n of the extended basis, for each component: (3,npts,16)
    a=np.abs(y);sg=np.sign(y)+(y==0);b=np.where((a<75)[:,None],B[2](np.minimum(a,75.),nu=n),0.);return np.array([b*((p*1.)**(y<0)*sg**n if True else 1)[:,None] for p in par])
def Yb(y,n,k): # n-th derivative of mollified basis; kernel ~ (1-(kt)^2)^4; n=2 via derivative of kernel acting on first derivative (captures the jump at y=0)
    if k is None: return ext(np.array([y]),n)[:,0]
    br=np.unique(np.r_[y-1/k,y+1/k,[q for q in np.r_[-K[2][::-1],K[2]] if y-1/k<q<y+1/k]]);h=np.diff(br);p=(br[:-1,None]+h[:,None]*(gx+1)/2).ravel();w=(h[:,None]*gw/2).ravel();t=k*(y-p);C=315/256*k
    ker=C*(1-t*t)**4 if n<2 else -8*C*k*t*(1-t*t)**3; return np.einsum('ipj,p->ij',ext(p,min(n,1)),w*ker)
def chi(t): x=np.clip((t-.3)/.9,0,1); return x**3*(10-15*x+6*x*x)
def dchi(t): x=np.clip((t-.3)/.9,0,1); return 30*x*x*(1-x)**2/.9
def Jac(s,t,y,k):
    Y=[Yb(y,n,k) for n in (0,1)];S,C=np.sin(t),np.cos(t);R=np.exp(s);f=lambda a,b,d:np.einsum('mijk,i,j,mk->m',c,B[0](s,nu=a),B[1](t,nu=b),Y[d])
    u,us,ut,uy=f(0,0,0),f(1,0,0),f(0,1,0),f(0,0,1);e,de=dl*chi(t),dl*dchi(t)
    A=np.array([[S+u[0]+e+us[0],C+ut[0]+de,R*uy[0]],[us[1]/R,ut[1]/R,1+uy[1]],[-C+us[2]/R,S+ut[2]/R,uy[2]]]);return -np.linalg.det(A)
rng=np.random.default_rng(1);P=[(rng.uniform(-3.4,3),rng.uniform(.05,1.57)) for _ in range(12)]
for k in (1,2,4,8,16,32):
    ys=np.r_[np.linspace(0,2/k,9),6,12];d=max(abs(Jac(s,t,y,k)-Jac(s,t,y,None)) for s,t in P for y in ys);h=1e-3/k
    jy=max(abs(Jac(s,t,y+h,k)-Jac(s,t,y-h,k))/(2*h) for s,t in P for y in np.linspace(0,1/k,9));wy=max(abs(np.einsum('ijk,i,j,k',c[2],B[0](s),B[1](t),Yb(0.,2,k)[2])) for s,t in P)
    print('k=%-3d max|J_k-J|=%.2e  max|J_y| in layer=%.3e  control |W_yy(0)|=%.2e'%(k,d,jy,wy))
def psi(R,t,y,k,b):
    Y0,Y1=Yb(y,0,k),Yb(y,1,k);T=B[1](t);s=lambda n,xi:np.einsum('mijk,i,j,mk->m',c,B[0](-4.5+xi,nu=n),T,Y0);a0=s(0,0.);d=s(1,0.)/R1;full=s(0,R/R1);v1=c[1,0,0]@Y1[1];w1=c[2,0,0]@Y1[2]
    Q=np.array([np.sin(t)+a0[0]+dl*chi(t),d[1],-np.cos(t)+d[2]]);rat=w1/(1+v1);ex=R*np.array([full[0]-a0[0],0,0])+np.array([0,full[1]-a0[1]-R*d[1],full[2]-a0[2]-R*d[2]]);q2=Q[2]-rat*Q[1];rt=np.hypot(Q[0],q2);ph=np.arctan2(Q[0],-q2);p=(1-b)*t+b*ph;rh=(1-b)*(1+v1)**-.5+b*rt
    return np.array([0,y+a0[1],a0[2]])+R*np.array([rh*np.sin(p),b*Q[1],-rh*np.cos(p)+rat*b*Q[1]])+b*ex
def J2(R,t,y,k,sg):
    bet=lambda r:.5+.05*np.log(r/R);h=1e-5;hy=1e-4;f=lambda r,t,y:psi(r,t,y,k,bet(r));D=np.array([(f(R*(1+h),t,y)-f(R*(1-h),t,y))/(2*h*R),(f(R,t+h,y)-f(R,t-h,y))/(2*h*R),sg*(-3*f(R,t,y)+4*f(R,t,y+sg*hy)-f(R,t,y+2*sg*hy))/(2*hy)]).T;return -np.linalg.det(D)
for k in (None,2,8):
    print('axis map, beta=.5, y-knot 12, R=.008, Th=1.4, k=%s: J(y+)-J(y-)=%+.1e'%(k,J2(.008,1.4,12.,k,1)-J2(.008,1.4,12.,k,-1)))
