"""Exact (rational) data on the free surface T=pi/2:  int(J-1)dV = int W J2 dx dy,  J2=d(psi_x,psi_y)/d(x,y);  J2>=0 by Bernstein coefficients."""
import numpy as np, sys
if not __debug__: raise SystemExit('run without -O: the checks use assert')
from fractions import Fraction as Fr
from math import comb
from flint import arb, ctx, fmpq
ctx.prec=200
Q=lambda x: Fr(float(x)); A=lambda f: arb(fmpq(f.numerator,f.denominator))
def ext(H):
    n=len(H); T=[]
    for i in range(n):
        t=[[Fr(0)]*4 for _ in range(4)]; t[1][1]=t[2][2]=Fr(1)
        if i==0: t[0][0]=Fr(1)
        else: t[0][0]=H[i]/(H[i-1]+H[i]); t[0][1]=H[i-1]/(H[i-1]+H[i])
        if i==n-1: t[3][3]=Fr(1)
        else: t[3][2]=H[i+1]/(H[i]+H[i+1]); t[3][3]=H[i]/(H[i]+H[i+1])
        T.append(np.array(t,object))
    return T
B2P=np.array([[Fr(comb(3,j)*comb(3-j,k-j)*(-1)**(k-j)) if k>=j else Fr(0) for j in range(4)] for k in range(4)],object)   # Bernstein -> powers
def pm(a,b):
    r=np.full((a.shape[0]+b.shape[0]-1,a.shape[1]+b.shape[1]-1),Fr(0),object)
    for i in range(a.shape[0]):
        for j in range(a.shape[1]):
            if a[i,j]: r[i:i+b.shape[0],j:j+b.shape[1]]+=a[i,j]*b
    return r
def pa(a,b): r=np.full(tuple(max(p,q) for p,q in zip(a.shape,b.shape)),Fr(0),object); r[:a.shape[0],:a.shape[1]]+=a; r[:b.shape[0],:b.shape[1]]+=b; return r
def dx(a): return np.array([[a[i,j]*i for j in range(a.shape[1])] for i in range(1,a.shape[0])],object)
def dy(a): return np.array([[a[i,j]*j for j in range(1,a.shape[1])] for i in range(a.shape[0])],object)
def bernmin(p):       # Bernstein coefficients on [0,1]^2
    def M(n): return np.array([[Fr(comb(i,k),comb(n,k)) if k<=i else Fr(0) for k in range(n+1)] for i in range(n+1)],object)
    return M(p.shape[0]-1).dot(p).dot(M(p.shape[1]-1).T)
def halves(p,ax):
    n=p.shape[ax]-1; L=np.array([Fr(1,2**k) for k in range(n+1)],object); S=np.array([[Fr(comb(j,i)) if j>=i else Fr(0) for j in range(n+1)] for i in range(n+1)],object); q=p if ax==0 else p.T; a=(L[:,None]*q); b=S.dot(a); return (a,b) if ax==0 else (a.T,b.T)
def strip(p):         # remove common factors x, 1-x, y, 1-y (all >=0)
    for ax in (0,1):
        q=p if ax==0 else p.T
        while q.shape[0]>1 and all(v==0 for v in q[0]): q=q[1:]
        while q.shape[0]>1 and all(v==0 for v in q.sum(0)): r=np.cumsum(q,0)[:-1]; q=r
        p=q if ax==0 else q.T
    return p
def nonneg(p,depth=0):
    if all(v==0 for v in p.ravel()): return True,depth
    p=strip(p); b=bernmin(p)
    if b.min()>=0: return True,depth
    if depth>14 or p[0,0]<0 or p.sum()<0: return False,depth
    ax=depth%2; r=[nonneg(h,depth+1) for h in halves(p,ax)]; return all(x[0] for x in r),max(x[1] for x in r)
def surface(d,bump=None):
    sk,yk=[[Q(v) for v in d[k]] for k in ('sk','yk')]; H=[b-a for a,b in zip(sk,sk[1:])]; H[0]=Fr(1); K=[b-a for a,b in zip(yk,yk[1:])]; TT,TY=ext(H),ext(K); c=d['c'].reshape(3,2*len(sk),2*len(d['tk']),2*len(yk)); C=[c[0][:,-1],c[1][:,-1].copy(),c[2][:,-1].copy()]; C[1][0]=c[1][0,0]; C[2][0]=c[2][0,0]; C=[np.vectorize(Q,otypes=[object])(x) for x in C]
    if bump is not None: b=bump.reshape(c.shape)[2][:,-1]; C.append(np.vectorize(Q,otypes=[object])(b))
    tot=[arb(0),arb(0)]; bad=[]; md=0
    for i in range(len(H)):
        ex=arb(0); m=[]      # moments int_0^1 x^k R ds : core R ds = r1 dx, else exp(s_i+h x) h dx
        h=A(H[i])
        if i==0: m=[A(sk[1]).exp()/(k+1) for k in range(14)]
        else:
            e0=A(sk[i]).exp(); 
            for k in range(14):
                t=arb(1); s=arb(0)       # series sum h^n/(n!(n+k+1)), h<=1.2
                for n in range(70): s+=t/(n+k+1); t=t*h/(n+1)
                m.append(e0*h*(s+arb(0,t*4)))
        for k in range(len(K)):
            P=[B2P.dot(TT[i]).dot(x[2*i:2*i+4,2*k:2*k+4]).dot(TY[k].T).dot(B2P.T) for x in C]; U,V,W=P[:3]
            ds=lambda p:(np.vstack([np.full((1,p.shape[1]),Fr(0),object),dx(p)]) if i==0 else dx(p)/H[i]); one=np.array([[Fr(1)]],object); g=pa(one,U); J2=pa(pm(pa(g,ds(U)),pa(one,dy(V)/K[k])),-pm(dy(U)/K[k],ds(V))); ok,dp=nonneg(J2); md=max(md,dp)
            if not ok: bad.append((i,k))
            for q,w in enumerate([W]+P[3:]):
                I=pm(w,J2); 
                for a in range(I.shape[0]): f=sum((I[a,b]/(b+1) for b in range(I.shape[1])),Fr(0)); tot[q]+=A(f)*K[k].numerator/K[k].denominator*m[a]
    act=C[0]; print('all U coefficients on the surface >= -1:',all(v>=-1 for v in act.ravel()),' elements where J2>=0 is not shown:',bad,'depth',md); assert all(v>=-1 for v in act.ravel()),'U<-1 on the surface'; return tot,bad
if __name__=='__main__':
    d=dict(np.load(sys.argv[1])); b=np.zeros((3,2*len(d['sk']),2*len(d['tk']),2*len(d['yk']))); b[2][38,15,12]=1; t,bad=surface(d,b.ravel()); print('volume defect',t[0].str(15),'slope',t[1].str(15))
    c=d['c'].reshape(3,2*len(d['sk']),2*len(d['tk']),2*len(d['yk']))
    assert not c[0][:,0].any() and not c[1][:,:,0].any(),'U=0 at Theta=0 or V=0 at y=0 fails'
    assert not c[:,-2:].any() and not c[:,:,:,-2:].any(),'zero value and slope at the outer boundary fails'
    assert not bad; assert abs(t[0])<abs(t[1])*arb('1e-18'),'|eps|<=1e-18 fails'; print('PASS')
