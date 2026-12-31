"""Shows why y-smoothing must precede the change of the axis (Section 4): without it J jumps at y-knots when 0<beta<1. Not part of the proof."""
import sys,numpy as np
from scipy.interpolate import BSpline
z=np.load(sys.argv[1]);c=z['c'].reshape(3,42,16,16).copy();c[1:,0]=c[1:,0,:1];kn=[np.r_[[k[0]]*4,np.repeat(k[1:-1],2),[k[-1]]*4] for k in (z['sk'],z['tk'],z['yk'])];R1=np.exp(-3.5);dl=.1
def bas(i,x,n=0):
    b=BSpline(kn[i],np.eye(len(kn[i])-4),3); return b(x,nu=n)
def side(y,sgn): # evaluate y-polynomial piece on the given side of a knot: use derivatives slightly inside, exact Taylor expansion about the knot
    y0=y+sgn*1e-3; return [sum(bas(2,y0,n+k)*(y-y0)**k/[1,1,2,6][k] for k in range(4-n)) for n in range(3)]
def chi(t): x=np.clip((t-.3)/(1.2-.3),0,1); return x**3*(10-15*x+6*x*x)
def psi(R,t,Y,y,beta):   # Y: (basis value, basis 1st derivative) at y for this side
    C=np.tensordot(c,Y[0],(3,0));C1=np.tensordot(c,Y[1],(3,0));T=bas(1,t);s=lambda A,xi:np.einsum('mij,i,j->m',A,bas(0,-4.5+xi),T)
    a0=s(C,0.);d=np.einsum('mij,i,j->m',C,bas(0,-4.5,1),T)/R1;v0,w0=C[1,0,0],C[2,0,0];v1,w1=C1[1,0,0],C1[2,0,0]
    Q=np.array([np.sin(t)+a0[0]+dl*chi(t),d[1],-np.cos(t)+d[2]]);rat=w1/(1+v1);full=s(C,R/R1);ex=np.array([R*(np.sin(t)+full[0]+dl*chi(t)),y+full[1],-R*np.cos(t)+full[2]])-np.array([0,y+v0,w0])-R*Q
    q2=Q[2]-rat*Q[1];rt=np.hypot(Q[0],q2);ph=np.arctan2(Q[0],-q2);r0=(1+v1)**-.5;b=beta(R);rh=(1-b)*r0+b*rt;p=(1-b)*t+b*ph
    return np.array([0,y+v0,w0])+R*np.array([rh*np.sin(p),b*Q[1],-rh*np.cos(p)+rat*b*Q[1]])+b*ex,ph,rt
def J(R,t,y,sgn,beta):
    Y=side(y,sgn);h=1e-5;f=lambda R,t,e:psi(R,t,(Y[0]+e*Y[1]+e*e/2*Y[2],Y[1]+e*Y[2]),y+e,beta)[0]
    D=np.array([(f(R*(1+h),t,0)-f(R*(1-h),t,0))/(2*h*R),(f(R,t+h,0)-f(R,t-h,0))/(2*h*R),(f(R,t,h)-f(R,t,-h))/(2*h)]).T;return -np.linalg.det(D)
tau=.05
for y in (12.,18.,25.):
    for b0 in (1.,.5,0.):
        out=[]
        for R in (.008,.004,.002):
            beta=lambda r,R=R:b0+(tau*np.log(r/R) if b0==.5 else 0);out.append([J(R,t,y,1,beta)-J(R,t,y,-1,beta) for t in (.8,1.4)])
        print('y-knot %g beta=%.1f  J(y+)-J(y-) at R=.008,.004,.002:'%(y,b0),' '.join('(%+.1e,%+.1e)'%tuple(o) for o in out))
# structure of the axis map: 1+V0'>0, phi increasing, phi(pi/2)<pi
mn=9;mp=0;mv=9
for y in np.linspace(0,74.9,60):
    Y=(bas(2,y),bas(2,y,1));tt=np.linspace(1e-6,np.pi/2,120);r=[psi(1e-6,t,Y,y,lambda r:1.) for t in tt];ph=np.unwrap([x[1] for x in r]);mn=min(mn,(np.diff(ph)/np.diff(tt)).min());mp=max(mp,ph[-1]);mv=min(mv,1+c[1,0,0]@Y[1])
print('delta=%.2g: min(1+V0\')=%.3f  min phi_Theta=%.3f  max phi(pi/2)=%.4f (pi=3.1416)'%(dl,mv,mn,mp))
print('jumps of V0\'\' at interior y-knots:',[round(float((side(k,1)[2]-side(k,-1)[2])@c[1,0,0]),5) for k in z['yk'][1:-1]])
print('max |U_y|,|W_y| coefficient at y=0:',[float(abs(c[i][:,:,1]-c[i][:,:,0]).max()/2) for i in (0,2)])
