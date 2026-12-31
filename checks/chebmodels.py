"""Validated tensor Chebyshev models on [-1,1]^3: f = sum C_ijk T_i T_j T_k + r,  |r|<=e  (one model per element, elements on leading axis)."""
import numpy as np
D=11; UU=2.0**-52
def setD(d):
    global D,_T,_B,NN; D=d; NN=2*d-1; j=np.arange(NN); th=(j+.5)*np.pi/NN
    _T=np.cos(np.outer(th,np.arange(NN))); _B=2/NN*_T.T.copy(); _B[0]/=2
setD(D)
CR=None
def rcon():      # rounding constant of one product, relative to l1(P)*l1(Q): 3 forward transforms twice, 3 backward ones, l1 over NN^3 coefficients
    n=NN+4; return (6*n+3*n*1.1)*UU*8*NN**3
class M:
    __slots__=('C','e')
    def __init__(s,C,e=None): s.C=C; s.e=np.zeros(C.shape[0]) if e is None else e
    def l1(s): return np.abs(s.C).sum((1,2,3))
    def sup(s): return (s.l1()+s.e)*(1+1e-12)
    def __add__(s,o):
        if isinstance(o,M):
            C=s.C+o.C; return M(C,(s.e+o.e+2*UU*(s.l1()+o.l1()))*(1+1e-12))
        C=s.C.copy(); C[:,0,0,0]+=o; return M(C,(s.e+2*UU*(np.abs(o)+s.l1()))*(1+1e-12))
    __radd__=__add__
    def __neg__(s): return M(-s.C,s.e)
    def __sub__(s,o): return s+(-o)
    def __rsub__(s,o): return (-s)+o
    def sc(s,k): k=np.broadcast_to(np.asarray(k,float),s.e.shape); return M(s.C*k[:,None,None,None],(s.e*np.abs(k)+2*UU*np.abs(k)*s.l1())*(1+1e-12))
    def val(s):
        V=s.C
        for ax in (3,2,1): V=np.moveaxis(np.tensordot(V,_T[:,:V.shape[ax]],(ax,1)),-1,ax)
        return V
    def __mul__(s,o):
        if not isinstance(o,M): return s.sc(o)
        V=s.val(); W=V if o is s else o.val(); lp,lq=s.l1(),o.l1(); return back(V*W,lp*lq*rfac(),s.e*lq+o.e*lp+s.e*o.e)
    __rmul__=__mul__
def rfac(): return RF
RF=7e-10   # >= 25*2*g+8*3*25*u*21^3, g=3*23*u, u=2^-53 (Lebesgue constant of 21 nodes <2.93)
def back(V,round_,e):
    C=V
    for ax in (3,2,1): C=np.moveaxis(np.tensordot(C,_B,(ax,1)),-1,ax)
    K=C[:,:D,:D,:D].copy(); drop=np.abs(C).sum((1,2,3))-np.abs(K).sum((1,2,3)); return M(K,(e+np.maximum(drop,0)+round_)*(1+1e-10))
def inv(p):
    V=p.val(); q=back(1/V,0,np.zeros(len(p.e))); q.e[:]=0; d=(p*q-1.).sup(); assert d.max()<.5,d.max(); q.e=q.l1()*d/(1-d)*(1+1e-10); return q
def sqrtinv(p):   # p>0 near 1: q~p^{-1/2}; p q^2=1+d => p^{-1/2}=q(1+d)^{-1/2}
    q=back(1/np.sqrt(p.val()),0,np.zeros(len(p.e))); q.e[:]=0; d=(p*(q*q)-1.).sup(); assert d.max()<.5; q.e=q.l1()*d*(1+1e-10)/(1-d); return q
# 1-D operators on Chebyshev coefficients
def anti():      # antiderivative from -1, degree D-1 -> D (last column dropped is returned)
    A=np.zeros((D+1,D))
    for k in range(D):
        c=np.zeros(D); c[k]=1; i=np.polynomial.chebyshev.chebint(c,lbnd=-1); A[:len(i),k]=i
    return A
def app(p,A,ax,e,drop=True):   # apply matrix on axis ax(1..3); e: new remainder
    C=np.moveaxis(np.tensordot(p.C,A,(ax,1)),-1,ax); 
    if C.shape[ax]>D:
        K=np.take(C,np.arange(D),ax); e=e+np.abs(C).sum((1,2,3))-np.abs(K).sum((1,2,3)); C=K
    return M(C,(e+RF*p.l1())*(1+1e-10))
def ival():      # integral over [-1,1] of T_k
    k=np.arange(D); v=np.zeros(D); v[::2]=2/(1-k[::2]**2.); return v
def fit1(f,d,err):         # 1-D interpolation coefs of f on [-1,1] at D nodes, error bound err supplied
    j=np.arange(d); th=(j+.5)*np.pi/d; T=np.cos(np.outer(th,np.arange(d))); B=2/d*T.T; B[0]/=2; return B@f(np.cos(th)),err
