"""Response of the linearized half-space to the two loads in the remark at the end of Section 5: formula against a direct solution.
Not part of a proof. The step from this response to the energy constant in the remark is not checked here."""
import numpy as np
def mL(r): return (r**3+r**2+3*r-1)/(1+r)
def S2(r): return (1-r)*(r*r+2*r-1)/(r*r*(r**3+r*r+3*r-1))
def S_formula(r,kx,ky): return ((2*kx**2+ky**2)**2/mL(r)+kx**2*ky**2/r**2)/np.hypot(kx,ky)**3
def SK(a,b,kx,ky):
    K=np.hypot(kx,ky); qp=np.sqrt(kx**2/a+ky**2/b); w=np.array([a,b,1.0])
    m=[(K,np.array([-ky,kx,0],complex)),(K,np.array([1j*kx/K,1j*ky/K,1.0])),(qp,np.array([1j*kx/a,1j*ky/b,qp])/qp)]
    G=lambda q,c: np.array([[1j*kx*c[n],1j*ky*c[n],q*c[n]] for n in range(3)])
    M=np.array([[(sum(w[n]*np.vdot(G(p,c)[n],G(q,d)[n]) for n in range(3))+np.sum(np.conj(G(p,c))*G(q,d).T))/(p+q) for q,d in m] for p,c in m])
    l=np.array([-1j*(2*kx*c[0]+ky*c[1]) for q,c in m])
    return (np.conj(l)@np.linalg.solve(M.conj(),l)).real
if __name__=='__main__':
    ok=True
    for r in (.6474**2,.5):
        for k in [(1,0),(1,.5),(2,1.3)]:
            p,q=SK(r*r,r*r,*k),S_formula(r,*k); ok&=abs(p-q)<1e-9*abs(q); print('r=%.4f'%r,k,p,q)
        q=lambda h:(SK(r*r,r*r,1,h)-SK(r*r,r*r,1,1e-7))/h**2; e=(4*q(1e-2)-q(2e-2))/3; ok&=abs(e-S2(r))<1e-5*abs(S2(r)); print('S2 by differences',e,'formula',S2(r))
    if not ok: raise SystemExit('FAIL')
    print('PASS')
