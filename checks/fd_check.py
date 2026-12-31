"""Pointwise check, independent of energy.cpp's formulas: build psi*=psi o N o M^{-1} as a function (scipy BSpline + quadrature),
differentiate by finite differences, test det=1 and compare the energy density with the formula used in energy.cpp."""
import sys, numpy as np
from scipy.interpolate import BSpline
from scipy.optimize import brentq
z=np.load(sys.argv[1]); c=z['c'].reshape(3,42,16,16).copy(); c[1:,0]=c[1:,0,:1]
sk,tk,yk=z['sk'].copy(),z['tk'],z['yk']; kn=[np.r_[[k[0]]*4,np.repeat(k[1:-1],2),[k[-1]]*4] for k in (sk,tk,yk)]
R1=np.exp(-3.5); Ro=np.exp(4.7)
B=[[BSpline(k,np.eye(len(k)-4),3).derivative(n) if n else BSpline(k,np.eye(len(k)-4),3) for n in (0,1)] for k in kn]
from functools import lru_cache
@lru_cache(None)
def cy(y,d): return np.moveaxis(c@B[2][d](y),0,1).reshape(42,-1)      # contract y first: (42, 3*16)
def spl(s,t,y,d=(0,0,0)):
    a,b=B[0][d[0]](np.atleast_1d(s)),B[1][d[1]](np.atleast_1d(t)); return np.einsum('qmj,qj->mq',(a@cy(float(y),d[2])).reshape(len(a),3,16),b)
def par(R): R=np.asarray(R,float); return np.where(R<R1,-4.5+R/R1,np.log(np.maximum(R,1e-300))), np.where(R<R1,1/R1,1/R)
def psi(R,t,y):
    if R>=Ro: return np.array([R*np.sin(t),y,-R*np.cos(t)])
    u=spl(par(R)[0],t,y)[:,0]; return np.array([R*(np.sin(t)+u[0]),y+u[1],-R*np.cos(t)+u[2]])
def A(R,t,y):                    # columns d_R, d_t/R, d_y; R,t arrays
    R,t=np.broadcast_arrays(np.atleast_1d(R).astype(float),np.atleast_1d(t).astype(float)); s,ds=par(R); u=spl(s,t,y); us=spl(s,t,y,(1,0,0))*ds; ut=spl(s,t,y,(0,1,0)); uy=spl(s,t,y,(0,0,1)); S,C=np.sin(t),np.cos(t)
    return np.array([[S+u[0]+R*us[0],C+ut[0],R*uy[0]],[us[1],ut[1]/R,1+uy[1]],[-C+us[2],S+ut[2]/R,uy[2]]])
def det(M): return M[0,0]*(M[1,1]*M[2,2]-M[1,2]*M[2,1])-M[0,1]*(M[1,0]*M[2,2]-M[1,2]*M[2,0])+M[0,2]*(M[1,0]*M[2,1]-M[1,1]*M[2,0])
J=lambda R,t,y: -det(A(R,t,y))
x,w=np.polynomial.legendre.leggauss(10); x=(x+1)/2; w=w/2
def panels(k,b=None): 
    k=np.array(k); 
    if b is not None: k=np.r_[k[k<b],b]
    h=np.diff(k); return (k[:-1,None]+h[:,None]*x).ravel(),(h[:,None]*w).ravel()
rk=np.r_[0,np.exp(sk[1:])]
def Dint(R,y):                   # (4/pi) int_0^R int (J-1) rho drho dt
    tq,tw=panels(tk); R=min(R,Ro); 
    if R<=R1: r,rw=panels([0,R])
    else:
        q,qw=panels(sk[1:],np.log(R)) if R>R1*(1+1e-14) else (np.zeros(0),np.zeros(0)); r0,w0=panels([0,R1]); r=np.r_[r0,np.exp(q)]; rw=np.r_[w0,qw*np.exp(q)]
    RR,TT=np.meshgrid(r,tq,indexing='ij'); return 4/np.pi*((J(RR.ravel(),TT.ravel(),y)-1).reshape(RR.shape)*tw*(r*rw)[:,None]).sum()
@lru_cache(None)
def D_end(y): return Dint(Ro,y) if abs(y)<75 else 0.
zq,zw=panels([0,.5,1]); wf=lambda ze: 16*ze**2*(1-ze)**2 if 0<ze<1 else 0.
W=(wf_:=16*zq**2*(1-zq)**2*Ro**2*np.exp(2*zq)*zw).sum()
@lru_cache(None)
def qf(y): a,b=panels(yk,y); return -.5*sum(D_end(p)*v for p,v in zip(a,b))/W
def Mmap(R,t,y):
    Jp=lambda tt: J(np.full(len(tt),R),tt,y) if R<Ro else np.full(len(tt),1-wf(np.log(R/Ro))*.5*D_end(y)/W)
    a,b=panels(tk); tot=(Jp(a)*b).sum(); p,q=panels(tk,t); th=np.pi/2*(Jp(p)*q).sum()/tot
    D=Dint(R,y)
    if R>Ro: zz=np.log(R/Ro); u,v=panels([0,zz]); D+=2*(16*u**2*(1-u)**2*Ro**2*np.exp(2*u)*v).sum()*(-.5*D_end(y)/W)
    return np.sqrt(R*R+D),th
def psis(k,th,y):                # psi o N o M^{-1}
    R=brentq(lambda r: Mmap(r,.7,y)[0]-k,k*.5,k*1.6,xtol=1e-13*k,rtol=1e-14); t=brentq(lambda q: Mmap(R,q,y)[1]-th,1e-9,np.pi/2,xtol=1e-13)
    yy=y+wf(np.log(R/Ro))*qf(y) if R>Ro else y; return psi(R,t,yy)
PTS=[(.012,.6,7.),(.3,1.2,3.),(.9,1.5,15.),(1.4,.3,21.),(3.,1.1,40.),(12.,.8,9.),(170.,.9,16.)]
for (R,t,y) in PTS[int(sys.argv[2])::4]:
    k,th=Mmap(R,t,y); h=2e-4; X0=np.array([k*np.sin(th),y,-k*np.cos(th)]); hs=h*np.array([k,1,k]); F=np.zeros((3,3))
    for i in range(3):
        def f(e): X=X0.copy(); X[i]+=e*hs[i]; return psis(np.hypot(X[0],X[2]),np.arctan2(X[0],-X[2]),X[1])
        F[:,i]=(8*(f(1)-f(-1))-(f(2)-f(-2)))/(12*hs[i])
    dens=.18*(F[0]@F[0]+F[1]@F[1])+F[2]@F[2]-1.36
    # formula used in energy.cpp with y,R derivatives of kappa and Thetahat from the analytic expressions
    e=1e-4; g=lambda R,t,y: np.array(Mmap(R,t,y)); dR=(g(R*(1+e),t,y)-g(R*(1-e),t,y))/(2*e*R); dt=(g(R,t+e,y)-g(R,t-e,y))/(2*e); dy=(g(R,t,y+e)-g(R,t,y-e))/(2*e)
    Jp=J(R,t,y)[0] if R<Ro else 1-wf(np.log(R/Ro))*.5*D_end(y)/W
    DM=np.array([[dR[0],dt[0]/R,dy[0]],[k*dR[1],k*dt[1]/R,k*dy[1]],[0,0,1]])
    print('R=%-6g Th=%.1f y=%-4g |J-1|=%.3f  det Dpsi* -1 = %+.1e   det DM - J1 = %+.1e  density(FD) %.8f'%(R,t,y,abs(Jp-1),np.linalg.det(F)-1,np.linalg.det(DM)-Jp,dens),end='')
    if R<Ro:
        G=A(R,t,y)[:,:,0]@np.linalg.inv(DM); fo=.18*(G[0]@G[0]+G[1]@G[1])+G[2]@G[2]-1.36; print('  formula %.8f'%fo)
    else:
        ze=np.log(R/Ro);ws=32*ze*(1-ze)**2-32*ze**2*(1-ze);S,C=np.sin(t),np.cos(t);G=np.array([[S,C,0],[ws*qf(y)/R,0,Jp],[-C,S,0]])@np.linalg.inv(DM);fo=.18*(G[0]@G[0]+G[1]@G[1])+G[2]@G[2]-1.36; print('  formula %.8f'%fo)
    if not (abs(np.linalg.det(F)-1)<1e-9 and abs(np.linalg.det(DM)-Jp)<1e-8 and abs(dens-fo)<1e-7): sys.exit('FAIL')
