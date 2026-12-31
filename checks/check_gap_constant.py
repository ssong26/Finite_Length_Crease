"""Section 5: symbolic check of the dipole D, the pressure, W, the pairing with S and the constant c_0; numerical integration as a second check."""
import sympy as sp, numpy as np
if not __debug__: raise SystemExit('run without -O: the checks use assert')
r=sp.symbols('r',positive=True); x,z=sp.symbols('x z',real=True); a=r**2; K=r**3+r**2+3*r-1
R2=x**2+z**2; N=a*x**2+z**2; g=(1+a-2*a*R2/N)/(sp.pi*(1-r)*K)
Dx,Dz=g*x/R2,g*z/R2; PI=-2*a*(1+r)/(sp.pi*K)*(a*x**2-z**2)/N**2; W=-sp.log(N/R2)/(sp.pi*(1-r)*K)
d=sp.diff; lap=lambda f:d(f,x,2)+d(f,z,2); zero=lambda e:sp.simplify(sp.together(e))==0
T={'div D=0':d(Dx,x)+d(Dz,z),'Euler x':a*lap(Dx)-d(PI,x),'Euler z':lap(Dz)-d(PI,z),'a Lap W=pi':a*lap(W)-PI,
   'traction x':(a*d(Dx,z)+d(Dz,x)).subs(z,0),'traction z':(d(Dz,z)-d(Dx,x)-PI).subs(z,0),'W_z':d(W,z).subs(z,0),'surface':Dx.subs(z,0)+(1+r)/(sp.pi*K*x)}
for n,e in T.items(): ok=zero(e); print(n,ok); assert ok
# reciprocity on the unit half circle: oint (sigma_S n).D - (sigma_D n).S  = -1, sigma_v = w Dv - cof Dv - pi I, sigma_S = diag(a+3,0) after pressure -2
t=sp.symbols('t',real=True); pol={x:sp.cos(t),z:sp.sin(t)}
sxx=a*d(Dx,x)-d(Dz,z)-PI; sxz=a*d(Dx,z)+d(Dz,x); szx=d(Dz,x)+d(Dx,z); szz=d(Dz,z)-d(Dx,x)-PI
flux=((a+3)*x*Dx-((sxx*x+sxz*z)*x+(szx*x+szz*z)*(-z))).subs(pol)
dens=(a*Dx**2+Dz**2-a*(d(W,z)*x-d(W,x)*z)**2).subs(pol)
c0=-(1-a)*(a+2*r-1)/(2*sp.pi*K**2); S2=1/a-2*(1+r)/K
assert zero(c0+S2/(4*sp.pi)-(1-r)**2*(a+2*r-1)**2/(4*sp.pi*a*K**2))
X,w=np.polynomial.legendre.leggauss(80); th=(X-1)*np.pi/2; w=w*np.pi/2
F,G=(sp.lambdify((r,t),e,'numpy') for e in (flux,dens))
for rv in (.4191,.45,.5,.578):
    f=(w*F(rv,th)).sum(); c=(w*G(rv,th)).sum(); e=float(c0.subs(r,rv)); print(f'r={rv}: pairing(D,S)={f:.12f}  c0 numeric {c:.12f} formula {e:.12f}')
    assert abs(f+1)<1e-9 and abs(c-e)<1e-10 and e<0
s=sp.symbols('s',positive=True); I=sp.factor(sp.simplify(dens.subs({sp.sin(t):-s/sp.sqrt(1+s**2),sp.cos(t):1/sp.sqrt(1+s**2)})/(1+s**2)))
v=sp.factor(sp.simplify(2*sp.integrate(sp.apart(I,s),(s,0,sp.oo)))); print('c0 =',v); assert zero(v-c0)
If=sp.factor(sp.simplify(flux.subs({sp.sin(t):-s/sp.sqrt(1+s**2),sp.cos(t):1/sp.sqrt(1+s**2)})/(1+s**2)))
n=sp.simplify(2*sp.integrate(sp.apart(If,s),(s,0,sp.oo))); print('pairing (D,S) =',n); assert zero(n+1)
print('PASS')
