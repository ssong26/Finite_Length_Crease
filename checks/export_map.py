"""Step 1. Exact rational processing of the spline coefficients:
 (a) constraint checks, (b) surface checks U>=-1, J2>=0, (c) total volume defect and slope,
 (d) Chebyshev data of the entries of D psi for energy.cpp.
usage: export_map.py coefficients.npz out.bin N subS subT subY"""
import sys, struct, numpy as np, mpmath as mp
from fractions import Fraction as Fr
from math import comb
mp.mp.dps=60
z=np.load(sys.argv[1]); out=sys.argv[2]; N=int(sys.argv[3]); subS,subT,subY=map(int,sys.argv[4:7])
sk=[Fr(float(x)) for x in z['sk']]; yk=[Fr(float(x)) for x in z['yk']]
tk=[Fr(round(float(x)/(np.pi/2)*100),100) for x in z['tk']]       # knots of tau=Theta/(pi/2), exact
assert max(abs(float(t)*np.pi/2-float(x)) for t,x in zip(tk,z['tk']))<1e-15 and tk[-1]==1
ns,nt,ny=len(sk),len(tk),len(yk)
c=np.array([Fr(float(x)) for x in z['c']],dtype=object).reshape(3,2*ns,2*nt,2*ny); U,V,W=c
# storage convention: at xi=0 the V,W coefficients of all Theta indices are tied to index 0
print('stored V,W at xi=0 already tied:',all((A[0]==A[0][:1]).all() for A in (V,W)))
for A in (V,W): A[0]=A[0][:1]
zero=lambda a: all(x==0 for x in a.ravel())
fail=[]
def need(name,ok):
    if not ok: fail.append(name)
need('U=0 at Theta=0',zero(U[:,0])); need('V=0 at y=0',zero(V[:,:,0]))
need('zero at outer R',zero(c[:,-2:])); need('zero at y=L',zero(c[:,:,:,-2:])); need('U>=-1 on the surface',all(x>=-1 for x in U[:,-1].ravel()))
print('U=0 at Theta=0',zero(U[:,0]),'| V=0 at y=0',zero(V[:,:,0]))
print('outer R: value+slope zero',zero(c[:,-2:]),'| y=L value+slope zero',zero(c[:,:,:,-2:]))
print('V,W Theta-independent at xi=0',all(zero(A[0]-A[0][:1]) for A in (V,W)))
print('min U coeff on surface +1 =',float(min(U[:,-1].ravel())+1), 'count of -1:',sum(x==-1 for x in U[:,-1].ravel()))
def bez(k,e):                       # 4x4: spline coeffs c[2e..2e+3] -> Bezier points on element e
    h=k[e+1]-k[e]; M=[[Fr(0)]*4 for _ in range(4)]; M[1][1]=M[2][2]=Fr(1)
    if e==0: M[0][0]=Fr(1)
    else: p=k[e]-k[e-1]; M[0][0]=h/(h+p); M[0][1]=p/(h+p)
    if e==len(k)-2: M[3][3]=Fr(1)
    else: n=k[e+2]-k[e+1]; M[3][2]=n/(h+n); M[3][3]=h/(h+n)
    return np.array(M,dtype=object)
B2P=np.array([[Fr((-1)**(i-j)*comb(3,i)*comb(i,j)) if j<=i else Fr(0) for j in range(4)] for i in range(4)],dtype=object)
def pw(k,e): return B2P.dot(bez(k,e))          # -> power coeffs in t in [0,1]
# polynomials in power basis (2D) helpers
def pm(a,b):
    r=np.full((a.shape[0]+b.shape[0]-1,a.shape[1]+b.shape[1]-1),Fr(0),dtype=object)
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            if a[i,j]!=0: r[i:i+b.shape[0],j:j+b.shape[1]]+=a[i,j]*b
    return r
def pa(*L):
    r=np.full((max(a.shape[0] for a in L),max(a.shape[1] for a in L)),Fr(0),dtype=object)
    for a in L: r[:a.shape[0],:a.shape[1]]+=a
    return r
d0=lambda a: a[1:]*np.array([Fr(i) for i in range(1,a.shape[0])],dtype=object)[:,None]
d1=lambda a: a[:,1:]*np.array([Fr(i) for i in range(1,a.shape[1])],dtype=object)[None]
x_=np.array([[Fr(0)],[Fr(1)]],dtype=object); one=np.array([[Fr(1)]],dtype=object)
def bern(a):
    n,m=a.shape[0]-1,a.shape[1]-1
    P=lambda n: np.array([[Fr(comb(i,j),comb(n,j)) if j<=i else Fr(0) for j in range(n+1)] for i in range(n+1)],dtype=object)
    return P(n).dot(a).dot(P(m).T)
bad=[];mn=None; defect=mp.mpf(0); slopes={}
Ps=[pw(sk,e) for e in range(ns-1)]; Py=[pw(yk,e) for e in range(ny-1)]; Pt=[pw(tk,e) for e in range(nt-1)]
for e in range(ns-1):
    h=sk[e+1]-sk[e]
    # moments of dx = e^s ds (core: R1 dxi)
    if e==0: mom=[mp.exp(mp.mpf(-7)/2)/(k+1) for k in range(16)]
    else:
        hh=mp.mpf(h.numerator)/h.denominator; s0=mp.mpf(sk[e].numerator)/sk[e].denominator
        mom=[hh*mp.exp(s0)*mp.fsum(hh**j/mp.factorial(j)/(k+j+1) for j in range(60)) for k in range(16)]
    for f in range(ny-1):
        l=yk[f+1]-yk[f]; g=lambda A: Ps[e].dot(A[2*e:2*e+4,-1,2*f:2*f+4]).dot(Py[f].T)
        u,v,w=g(U),g(V),g(W); 
        sd=(lambda a: pm(x_,d0(a))) if e==0 else (lambda a: d0(a)/h)
        J2=pa(pm(pa(one,u,sd(u)),pa(one,d1(v)/l)),-pm(d1(u)/l,sd(v)))
        b=bern(J2); m=min(b.ravel()); mn=m if mn is None else min(mn,m)
        if m<0: bad.append((e,f,float(m)))
        I=pm(w,J2); 
        if e==0: I=I  # dx=R1 dxi
        yi=[sum(I[i,j]/(j+1) for j in range(I.shape[1]))*l for i in range(I.shape[0])]
        defect+=mp.fsum(mp.mpf(q.numerator)/q.denominator*mom[i] for i,q in enumerate(yi))
        # slope for each W coefficient on the surface
        for a in range(4):
            for bb in range(4):
                T=np.outer(Ps[e][:,a],Py[f][:,bb]); I=pm(T,J2)
                yi=[sum(I[i,j]/(j+1) for j in range(I.shape[1]))*l for i in range(I.shape[0])]
                kk=(2*e+a,2*f+bb); slopes[kk]=slopes.get(kk,0)+float(sum(float(q)*float(mom[i]) for i,q in enumerate(yi)))
print('J2 Bernstein min',float(mn),'bad elements',bad)
free=[(v,k) for k,v in slopes.items() if 2<=k[0]<2*ns-2 and k[1]<2*ny-2]; best=max(free)
print('volume defect',mp.nstr(defect,8),'best slope',best,'|eps|',mp.nstr(abs(defect)/best[0],4))
# is the slope of the coefficient (38,15,12) used in the paper?
print('coefficients with slope ~171.12:',[(k,round(v,4)) for v,k in free if abs(v-171.12)<.01])
need('J2>=0',mn>=0 and not bad); s0=slopes[(38,12)]; print('|eps| for the coefficient (38,15,12)',mp.nstr(abs(defect)/abs(s0),4))
need('slope',abs(s0-171.12)<.01); need('|eps|<=1e-18',abs(defect)<=mp.mpf('.99e-18')*abs(s0))
if fail: sys.exit('FAIL: '+'; '.join(fail))
# ---- Chebyshev export
def refine(k,m): 
    L=[]
    for e in range(len(k)-1):
        mm=1 if (k is sk and e==0) else m
        for q in range(mm): L.append((e,Fr(q,mm),Fr(q+1,mm)))
    return L
P2C=None
def p2c(n):   # power in x in[-1,1] -> Chebyshev, exact
    M=np.full((n,n),Fr(0),dtype=object)
    for k in range(n):
        for j in range(k//2+1):
            i=k-2*j; M[i,k]=Fr(comb(k,j),2**(k-1)) if i>0 else (Fr(comb(k,j),2**k))
    return M
def shift(n,a,b):   # p(t), t=(a+b)/2+(b-a)/2 x -> power coeffs in x
    m,h=(a+b)/2,(b-a)/2; M=np.full((n,n),Fr(0),dtype=object)
    for k in range(n):
        for i in range(k+1): M[i,k]=comb(k,i)*m**(k-i)*h**i
    return M
C4=p2c(4); D4=np.array([[Fr(j) if j==i+1 else Fr(0) for j in range(4)] for i in range(4)],dtype=object)
X4=np.array([[Fr(1) if i==j+1 else Fr(0) for j in range(4)] for i in range(4)],dtype=object)
Dn4=np.array([[Fr(1) if j==i+1 else Fr(0) for j in range(4)] for i in range(4)],dtype=object)  # p -> (p-p(0))/xi
SE,TE,YE=refine(sk,subS),refine(tk,subT),refine(yk,subY)
def sops(e,a,b):
    h=sk[e+1]-sk[e]; P=Ps[e]; Q=C4.dot(shift(4,a,b)); d=D4/h; d2=d.dot(d)
    if e==0: L=[P+X4.dot(D4).dot(P),2*D4.dot(P)+X4.dot(D4).dot(D4).dot(P),P,D4.dot(P),D4.dot(P),D4.dot(D4).dot(P),Dn4.dot(P),D4.dot(Dn4).dot(P)]
    else: L=[P+d.dot(P),d.dot(P)+d2.dot(P),P,d.dot(P),d.dot(P),d2.dot(P),P,d.dot(P)]
    return [Q.dot(x) for x in L]      # a,a_s, v,v_s, d,d_s, t,t_s
def ops(k,Pk,e,a,b,n):
    h=k[e+1]-k[e]; Q=C4.dot(shift(4,a,b)); r=[Pk[e]]
    for _ in range(n): r.append((D4/h).dot(r[-1]))
    return [Q.dot(x) for x in r]
SO=[sops(*x) for x in SE]; TO=[ops(tk,Pt,*x,1) for x in TE]; YO=[ops(yk,Py,*x,2) for x in YE]
mpf=lambda q: mp.mpf(q.numerator)/q.denominator
def cheb1(coef,tail):               # list of mp -> doubles + rigorous remainder
    # 1e-40: allowance for the 60-digit evaluation of exp, sin, cos, Bessel (values < 1e6) and for the Chebyshev terms k>=60 (< 1e-80)
    d=[float(x) for x in coef]; return d+[0.]*(N-len(d))+[float((tail+mp.fsum(abs(mp.mpf(a)-b) for a,b in zip(d,coef))+mp.mpf('1e-40'))*(1+mp.mpf('1e-9')))]
def ex(q,s):                        # e^{q s} on [s0,s1]
    m,h=(s[0]+s[1])/2*q,(s[1]-s[0])/2*q; f=lambda k: mp.exp(m)*(1 if k==0 else 2)*mp.besseli(k,h)
    return cheb1([f(k) for k in range(N)],mp.fsum(abs(f(k)) for k in range(N,60)))
def sc(t):
    m,h=(t[0]+t[1])/2,(t[1]-t[0])/2; j=lambda k: (1 if k==0 else 2)*mp.besselj(k,h)
    cc=lambda k: j(k)*(-1)**(k//2) if k%2==0 else mp.mpf(0); ss=lambda k: j(k)*(-1)**((k-1)//2) if k%2 else mp.mpf(0)
    S=lambda k: mp.sin(m)*cc(k)+mp.cos(m)*ss(k); C=lambda k: mp.cos(m)*cc(k)-mp.sin(m)*ss(k)
    return [cheb1([F(k) for k in range(N)],mp.fsum(abs(F(k)) for k in range(N,60))) for F in (S,C)]
buf=[N,len(SE)+2,len(TE),len(YE)]
R1=mp.exp(mp.mpf(-7)/2)
ann=[(sk[-1]+Fr(q,2),sk[-1]+Fr(q+1,2)) for q in range(2)]
def w1d(i):                         # w and w_s on annulus piece i, exact polynomial in zeta
    ze=[Fr(0),Fr(0),Fr(16),Fr(-32),Fr(16)]; dz=[k*ze[k] for k in range(1,5)]+[Fr(0)]
    Q=p2c(5).dot(shift(5,Fr(i,2),Fr(i+1,2))); return [cheb1([mpf(x) for x in Q.dot(np.array(v,dtype=object))],0) for v in (ze,dz)]
Z=[0.]*(N+1)
for i,(e,a,b) in enumerate(SE):
    if e==0:
        l=lambda q: cheb1([q/2,q/2],0); buf+=[.5]+l(R1)+cheb1([1/R1],0)+l(R1**2)+Z+l(mp.mpf(1))+Z+Z
    else:
        h=sk[e+1]-sk[e]; s=(mpf(sk[e]+a*h),mpf(sk[e]+b*h)); assert float((b-a)*h/2)>0
        buf+=[float((b-a)*h/2)]+ex(1,s)+ex(-1,s)+ex(2,s)+ex(-2,s)+cheb1([mp.mpf(1)],0)+Z+Z
for i,s in enumerate(ann):
    s=tuple(map(mpf,s)); w,ws=w1d(i); buf+=[.25]+ex(1,s)+ex(-1,s)+ex(2,s)+ex(-2,s)+cheb1([mp.mpf(1)],0)+w+ws
for e,a,b in TE:
    h=tk[e+1]-tk[e]; t=[(tk[e]+q*h) for q in (a,b)]; tt=[mpf(q)*mp.pi/2 for q in t]
    buf+=[float((tt[1]-tt[0])/2)]+sum(sc(tt),[])+cheb1([(tt[0]+tt[1])/2,(tt[1]-tt[0])/2],0)
for e,a,b in YE: buf+=[float((b-a)*(yk[e+1]-yk[e])/2)]
# core operator p(xi)-> 2 int_0^1 t p(t xi) dt in Chebyshev coefficients on [0,1]
toP=shift(N,Fr(-1),Fr(1)); C2P=np.full((N,N),Fr(0),dtype=object)   # Chebyshev(x)->power(x)
T=[[Fr(1)],[Fr(0),Fr(1)]]
for k in range(2,N): 
    r=[Fr(0)]+[2*x for x in T[-1]]
    for i,x in enumerate(T[-2]): r[i]-=x
    T.append(r)
for k in range(N):
    for i,x in enumerate(T[k]): C2P[i,k]=x
x2t=shift(N,Fr(-1),Fr(1)+0) # x=-1+2 xi  : m=0? build directly
for k in range(N):
    for i in range(N): x2t[i,k]=Fr(comb(k,i)*(-1)**(k-i)*2**i) if i<=k else Fr(0)
t2x=shift(N,Fr(0),Fr(1)); Dg=np.diag([Fr(2,k+2) for k in range(N)]).astype(object); Dg=np.array([[Fr(x) for x in r] for r in Dg],dtype=object)
op=p2c(N).dot(t2x).dot(Dg).dot(x2t).dot(C2P); buf+=[float(x) for x in op.ravel()]
f=open(out,'wb'); f.write(np.array(buf,dtype=float).tobytes())
# 27 entry polynomials per element
def con(A,so,to,yo): return np.tensordot(np.tensordot(np.tensordot(so,A,(1,0)),to,(1,1)).transpose(0,2,1),yo,(2,1))
comp=[('U',U),('V',V),('W',W)]; 
r0=lambda A: None
for (es,_,_),so in zip(SE,SO):
    if es==0:   # exactness of division by xi: d/dtau of V,W vanishes at xi=0
        for A in (V,W): assert zero(np.diff(A[0],axis=0))
    dat=[]
    for (et,_,_),to in zip(TE,TO):
        for (ey,_,_),yo in zip(YE,YO):
            for i,A in enumerate((U,V,W)):
                L=A[2*es:2*es+4,2*et:2*et+4,2*ey:2*ey+4]
                if zero(L): dat.append(np.zeros((9,64))); continue
                if i==0: t=[(0,0,0),(2,1,0),(2,0,1)]
                else: t=[(4,0,0),(6,1,0),(2,0,1)]
                q=[]
                for (p,a,b) in t:
                    for (p2,b2) in ((p,b),(p+1,b),(p,b+1)): q.append(con(L,so[p2],to[a],yo[b2]).ravel().astype(float))
                dat.append(np.array(q))
    f.write(np.array(dat).tobytes())
f.close(); print('elements',len(SE)+2,len(TE),len(YE))
print('PASS')
