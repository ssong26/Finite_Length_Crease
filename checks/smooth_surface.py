"""Exact checks for the smooth approximation: on T=pi/2,  1+V_y >= c1 everywhere;  J2 >= c2 on elements with s>=2.3 or y>=50;  1+U>=c3 there."""
import sys, numpy as np
from surface import *
def lower(p,c,depth=0):
    q=p.copy(); q[0,0]-=c
    if bernmin(q).min()>=0: return True
    return depth<12 and all(lower(h,c,depth+1) for h in halves(p,depth%2))
d=np.load(sys.argv[1]); sk,yk=[[Q(v) for v in d[k]] for k in ('sk','yk')]; H=[b-a for a,b in zip(sk,sk[1:])]; H[0]=Fr(1); K=[b-a for a,b in zip(yk,yk[1:])]; TT,TY=ext(H),ext(K); c=d['c'].reshape(3,2*len(sk),2*len(d['tk']),2*len(yk)); C=[c[0][:,-1],c[1][:,-1].copy()]; C[1][0]=c[1][0,0]; C=[np.vectorize(Q,otypes=[object])(x) for x in C]; one=np.array([[Fr(1)]],object); r=[True]*3; n=0
for i in range(len(H)):
    for k in range(len(K)):
        U,V=[B2P.dot(TT[i]).dot(x[2*i:2*i+4,2*k:2*k+4]).dot(TY[k].T).dot(B2P.T) for x in C]; ds=lambda p:(np.vstack([np.full((1,p.shape[1]),Fr(0),object),dx(p)]) if i==0 else dx(p)/H[i]); g=pa(one,U); vy=pa(one,dy(V)/K[k]); r[0]&=lower(vy,Fr(7,10))
        if float(sk[i])>=2.29 or float(yk[k])>=50:
            n+=1; J2=pa(pm(pa(g,ds(U)),vy),-pm(dy(U)/K[k],ds(V))); r[1]&=lower(J2,Fr(1,2)); r[2]&=lower(g,Fr(1,2))
print('1+V_y>=0.7:',r[0],' J2>=0.5 outside:',r[1],' 1+U>=0.5 outside:',r[2],' outer elements',n)

if not __debug__: raise SystemExit('run without -O: the checks use assert')
assert all(r)
print('PASS')
