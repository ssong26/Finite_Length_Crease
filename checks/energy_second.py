"""Upper bound of E*(a)=int a(|grad psi*_x|^2-1)+a(|grad psi*_y|^2-1)+(|grad psi*_z|^2-1) over the quarter body, psi*=psi o N o M^{-1}."""
from chebmodels import *; import chebmodels as cm, sys, time
from fractions import Fraction
def extr(H):                     # local spline coefs c[2i..2i+3] -> Bezier
    n=len(H); T=np.zeros((n,4,4))
    for i in range(n):
        T[i,1,1]=T[i,2,2]=1
        if i==0: T[i,0,0]=1
        else: T[i,0,0]=H[i]/(H[i-1]+H[i]); T[i,0,1]=H[i-1]/(H[i-1]+H[i])
        if i==n-1: T[i,3,3]=1
        else: T[i,3,2]=H[i+1]/(H[i]+H[i+1]); T[i,3,3]=H[i]/(H[i]+H[i+1])
    return T
from math import comb, factorial
P2=np.pi/2
def b2c():     # Bernstein (deg 3 on [0,1]) -> Chebyshev on [-1,1]
    x=np.cos((np.arange(4)+.5)*np.pi/4); X=(x+1)/2; V=np.array([comb(3,k)*X**k*(1-X)**(3-k) for k in range(4)]).T; B=2/4*np.cos(np.outer(np.arange(4),(np.arange(4)+.5)*np.pi/4)); B[0]/=2; return B@V
BC=b2c()
def split(b,m):  # Bezier coefs (...,4) on m equal subintervals -> (...,m,4)
    X=np.array([[ (i+j/3)/m for j in range(4)] for i in range(m)]); V=np.stack([comb(3,k)*X**k*(1-X)**(3-k) for k in range(4)],-1); Vi=np.linalg.inv(np.array([[comb(3,k)*(j/3)**k*(1-j/3)**(3-k) for k in range(4)] for j in range(4)])); return np.einsum('...k,ijk,lj->...il',b,V,Vi)
class Cert:
    def __init__(S,d,ms=1,mt=1,my=1,shell=(1.,2),bump=None,er=0.):
        S.my=my; c=d['c']; S.er=er; S.bump=Cert(dict(c=bump,sk=d['sk'],tk=d['tk'],yk=d['yk']),ms,mt,my,shell) if bump is not None else None; sk,tk,yk=d['sk'],d['tk'],d['yk']; nn=len(c)//3; sh=(2*len(sk),2*len(tk),2*len(yk)); H=[np.diff(sk),np.diff(tk),np.diff(yk)]; H[0]=H[0].copy(); H[0][0]=1.; T=[extr(h) for h in H]
        A=c.reshape(3,*sh).copy(); A[1:,0,:,:]=A[1:,0,:1,:]; ns,nt,ny=[len(h) for h in H]; ix=lambda n:2*np.arange(n)[:,None]+np.arange(4)
        L=A[:,ix(ns)][:,:,:,ix(nt)][:,:,:,:,:,ix(ny)]              # comp, es,4, et,4, ey,4
        L=np.einsum('asp,btq,cyr,Aapbqcr->Aabcsty',T[0],T[1],T[2],L,optimize=True)
        S.core=L[:,0]; ml=lambda q,m:np.concatenate([q[i]+(q[i+1]-q[i])*np.arange(m)/m for i in range(len(q)-1)]+[q[-1:]])
        # subdivide (core is not subdivided in s)
        L=split(np.moveaxis(L,5,-1),mt); L=np.moveaxis(L,(-2,-1),(3,6)); L=L.reshape(3,ns,nt*mt,ny,4,4,4); L=split(L,my); L=np.moveaxis(L,-2,4).reshape(3,ns,nt*mt,ny*my,4,4,4)
        K=split(np.moveaxis(L[:,1:],4,-1),ms); K=np.moveaxis(K,(-2,-1),(2,5)).reshape(3,(ns-1)*ms,nt*mt,ny*my,4,4,4); S.L=np.concatenate([L[:,:1],K],1)
        S.tb,S.yb=ml(tk,mt),ml(yk,my); S.sb=np.r_[-np.inf,ml(sk[1:],ms)]; S.ns=S.L.shape[1]; S.nsh=shell[1]; so=sk[-1]; S.so=so; S.sall=np.r_[S.sb,so+shell[0]*np.arange(1,shell[1]+1)/shell[1]]; S.N=S.ns+S.nsh; S.nt,S.ny=len(S.tb)-1,len(S.yb)-1; S.shw=shell[0]
        S.h=np.array([np.inf]+list(np.diff(S.sall[1:]))); S.ht,S.hy=np.diff(S.tb),np.diff(S.yb); S.setup()
    def setup(S):
        N,nt=S.N,S.nt; E=N*nt; S.E=E; D=cm.D; S.es=np.repeat(np.arange(N),nt); S.et=np.tile(np.arange(nt),N); j=S.es
        S.S1=np.zeros((E,D,D,D)); S.C1=S.S1.copy(); S.Q=S.S1.copy(); S.R=S.S1.copy(); er=np.zeros(E); eq=np.zeros(E); eR=np.zeros(E)
        for t in range(nt):
            m,h=(S.tb[t]+S.tb[t+1])/2,S.ht[t]/2; s_=fit1(lambda x:np.sin(m+h*x),D,0)[0]; c_=fit1(lambda x:np.cos(m+h*x),D,0)[0]; S.S1[S.et==t,0,:,0]=s_; S.C1[S.et==t,0,:,0]=c_; er[S.et==t]=h**D/(2.**(D-1)*factorial(D))*1.01+1e-13
        for i in range(N):
            if i==0: r1=np.exp(S.sall[1]); q=np.zeros(D); q[0]=q[1]=r1/2; S.R[j==0,:,0,0]=q; eR[j==0]=1e-13; continue   # core: R=r1 xi; Q is not used
            m,h=(S.sall[i]+S.sall[i+1])/2,S.h[i]/2; b=h**D/(2.**(D-1)*factorial(D))*1.01+1e-13
            S.Q[j==i,:,0,0]=fit1(lambda x:np.exp(-m-h*x),D,0)[0]; eq[j==i]=np.exp(-m+h)*b; S.R[j==i,:,0,0]=fit1(lambda x:np.exp(m+h*x),D,0)[0]; eR[j==i]=np.exp(m+h)*b
        S.S1,S.C1,S.Q,S.R=M(S.S1,er),M(S.C1,er),M(S.Q,eq),M(S.R,eR); S.co=(j==0)
    def up(S,A):          # Bezier block (ns,nt,4,4,4) -> model on all elements (zero in the shell); float error bounded by 1e-13*l1
        C=np.zeros((S.E,cm.D,cm.D,cm.D)); K=np.einsum('ap,bq,cr,stpqr->stabc',BC,BC,BC,A,optimize=True); C[:S.ns*S.nt,:4,:4,:4]=K.reshape(-1,4,4,4); m=M(C); m.e=1e-13*m.l1(); return m
    def base(S,k):
        L=S.L[:,:,:,k]; hs=np.where(np.isinf(S.h[:S.ns]),1.,S.h[:S.ns])[:,None,None,None,None]; ht=S.ht[None,:,None,None,None]; hy=S.hy[k]; r1=np.exp(S.sall[1])
        def el(A,ax):     # raise a quadratic Bezier axis to degree 3
            A=np.moveaxis(A,ax,-1); w=np.arange(4)/3; z=np.zeros_like(A[...,:1]); A=np.concatenate([A,z],-1)*(1-w)+np.concatenate([z,A],-1)*w; return np.moveaxis(A,-1,ax)
        dd=lambda A,ax,h: el(3*np.diff(A,axis=ax)/h,ax); Dt=lambda A:dd(A,3,ht); Dy=lambda A:dd(A,4,hy)
        def Ds(A):        # d/ds;  xi d/dxi in the core (element 0)
            r=3*np.diff(A,axis=2)/hs; o=el(r,2); z=np.zeros_like(o[:1]); z[:,:,1:]=r[:1]*np.array([1,2,3])[None,None,:,None,None]/3; o[:1]=z; return o
        def q_(A):        # A/R  (in the core A vanishes at xi=0 and the quotient is a polynomial)
            m=S.up(A)*S.Q; B=A[:1]; assert np.abs(B[:,:,0]).max()<1e-12*(1+np.abs(B).max()); Z=np.zeros_like(A); Z[:1]=el(B[:,:,1:]*3/np.array([1,2,3])[None,None,:,None,None],2)/r1; g=S.up(Z); m.C[S.co]=g.C[S.co]; m.e[S.co]=g.e[S.co]; return m
        U,V,W=L; o={}; up=S.up; Us,Ut,Uy=Ds(U),Dt(U),Dy(U); Usy=Ds(Uy)
        o['F']=[[S.S1+up(U+Us),S.C1+up(Ut),S.R*up(Uy)]]; o['Fs']=[[up(Us+Ds(Us)),up(Dt(Us)),S.R*up(Uy+Usy)]]; o['Fy']=[[up(Uy+Usy),up(Dt(Uy)),S.R*up(Dy(Uy))]]
        for P,c0,c1,c2 in ((V,None,None,1.),(W,-S.C1,S.S1,0.)):
            Ps,Pt,Py=Ds(P),Dt(P),Dy(P); f=[q_(Ps),q_(Pt),up(Py)+c2]
            if c0 is not None: f[0]=f[0]+c0; f[1]=f[1]+c1
            o['F'].append(f); o['Fs'].append([q_(Ds(Ps)-Ps),q_(Dt(Ps)-Pt),up(Ds(Py))]); o['Fy'].append([q_(Ds(Py)),q_(Dt(Py)),up(Dy(Py))])
        if S.bump is not None and S.er>0:   # W is known up to eps*bump, |eps|<=er
            P=S.bump.L[2][:,:,k]; Ps,Pt,Py=Ds(P),Dt(P),Dy(P)
            for key,row in (('F',[q_(Ps),q_(Pt),up(Py)]),('Fs',[q_(Ds(Ps)-Ps),q_(Dt(Ps)-Pt),up(Ds(Py))]),('Fy',[q_(Ds(Py)),q_(Dt(Py)),up(Dy(Py))])):
                for m,n in zip(o[key][2],row): m.e=m.e+S.er*n.sup()*(1+1e-10)
        return o
    def det(S,o):
        F,Fs,Fy=o['F'],o['Fs'],o['Fy']; C=[[F[(a+1)%3][(b+1)%3]*F[(a+2)%3][(b+2)%3]-F[(a+1)%3][(b+2)%3]*F[(a+2)%3][(b+1)%3] for b in range(3)] for a in range(3)]
        def sm(G,rng=range(3)):
            t=None
            for a in rng:
                for b in range(3): u=G[a][b]*C[a][b]; t=u if t is None else t+u
            return t
        return -sm(F,range(1))-1.,-sm(Fs),-sm(Fy)   # J-1, J_s, J_y (the frame (R,T,y) is left-handed)
    # --- integration operators; element array has shape (N,nt)
    def shp(S,m): return m.C.reshape(S.N,S.nt,*m.C.shape[1:]),m.e.reshape(S.N,S.nt)
    def intT(S,m):        # integral over T in (0,pi/2): (N,D,D) in (s,y), error (N)
        C,e=S.shp(m); I=(np.tensordot(C,ival(),(3,0))*(S.ht/2)[None,:,None,None]).sum(1); return I,((e+1e-13*m.l1().reshape(S.N,S.nt))*S.ht).sum(1)
    def cumT(S,m):        # integral from 0 to T
        a=app(m,anti(),2,2*m.e); C,e=S.shp(a); C=C*(S.ht/2)[None,:,None,None,None]; e=e*S.ht/2; I=np.tensordot(m.C.reshape(S.N,S.nt,*m.C.shape[1:]),ival(),(3,0))*(S.ht/2)[None,:,None,None]; ei=(m.e+1e-13*m.l1()).reshape(S.N,S.nt)*S.ht
        C[:,:,:,0,:]+=np.cumsum(I,1)-I; e=e+np.cumsum(ei,1)-ei; return M(C.reshape(m.C.shape),e.ravel())
    def lift(S,I,e):      # function of (s,y) -> model
        C=np.zeros((S.N,S.nt,cm.D,cm.D,cm.D)); C[:,:,:,0,:]=I[:,None]; return M(C.reshape(S.E,cm.D,cm.D,cm.D),np.repeat(e,S.nt))
    def sy(S,m): C,e=S.shp(m); return C[:,0,:,0,:],e[:,0]
    def beta(S,al):       # al(s,y) as (I,e): beta=2/R^2 int_0^R al rho drho;  T_i=2 int_0^{R_i} al rho drho as y-polynomials
        D=cm.D; w=S.lift(*al)*S.R*S.R; Cw,ew=S.sy(w); C,e=al; A=anti(); T=np.zeros((S.N+1,D)); eT=np.zeros(S.N+1); O=np.zeros((S.N,D,D)); eo=np.zeros(S.N); r1=np.exp(S.sall[1])
        P=np.polynomial; Z=np.zeros((D,D))        # core: xi^k -> 2/(k+2) xi^k, an average, so the sup norm does not grow
        for k in range(D): v=P.chebyshev.poly2cheb(P.polynomial.polypow([.5,.5],k) if k else [1.]); Z[:len(v),k]=v
        O[0]=(Z@np.diag(2/(np.arange(D)+2.))@np.linalg.inv(Z))@C[0]; eo[0]=e[0]+1e-9*np.abs(C[0]).sum(); T[1]=r1**2*O[0].sum(0); eT[1]=r1**2*eo[0]*(1+1e-10)
        for i in range(1,S.N):
            h=S.h[i]; cum=h*(A@Cw[i]); O[i]=cum[:D]; O[i][0]+=T[i]; eo[i]=eT[i]+np.abs(cum[D:]).sum()+2*h*ew[i]+1e-13*np.abs(O[i]).sum(); T[i+1]=T[i]+h*ival()@Cw[i]; eT[i+1]=eT[i]+2*h*ew[i]+1e-14*(np.abs(T[i+1]).sum()+h*np.abs(Cw[i]).sum())
        l=S.lift(O,eo); b=l*(S.Q*S.Q); b.C[S.co]=l.C[S.co]; b.e[S.co]=l.e[S.co]; return b,T,eT
KEEP=None
def volume(d,Dg=9,ms=1,mt=1,my=1):      # enclosure of int (J-1) over the quarter body: (value, error)
    cm.setD(Dg); S=Cert(d,ms,mt,my); v=e=0.; sh=S.es>=S.ns
    for k in range(S.ny):
        j,_,_=S.det(S.base(k)); j.C[sh]=0; j.e[sh]=0; I,ee=S.intT(j); _,T,eT=S.beta((I*2/np.pi,ee*2/np.pi)); v+=S.hy[k]/2*np.pi/4*(ival()@T[S.N]); e+=S.hy[k]*np.pi/4*eT[S.N]
    return v,e*(1+1e-9)+1e-9
def run(d,a0,Dg=11,ms=1,mt=1,my=1,verb=True,bump=None,er=0.):
    t0=time.time(); cm.setD(Dg); S=Cert(d,ms,mt,my,bump=bump,er=er); D=Dg; n=S.ny; pi4=np.pi/4; tp=2/np.pi; info=[]; g0=0.; eg0=0.; A=anti(); iv=ival()
    x,w=np.polynomial.legendre.leggauss(40); z=(x+1)/2; Wi=np.pi/2*(16*z*z*(1-z)**2*np.exp(2*(S.so+S.shw*z))*w/2).sum()*S.shw
    sh=S.es>=S.ns; Wm,Wsm=[np.zeros((S.E,D,D,D)) for _ in range(2)]
    for i in range(S.ns,S.N):
        l,r=(S.sall[i]-S.so)/S.shw,(S.sall[i+1]-S.so)/S.shw; zz=lambda x:l+(r-l)*(x+1)/2; f=lambda x:16*zz(x)**2*(1-zz(x))**2; fs=lambda x:16*(2*zz(x)*(1-zz(x))**2-2*zz(x)**2*(1-zz(x)))/S.shw; Wm[S.es==i,:,0,0]=fit1(f,D,0)[0]; Wsm[S.es==i,:,0,0]=fit1(fs,D,0)[0]
    Wm,Wsm=M(Wm,1e-12*sh),M(Wsm,1e-12*sh); Etot=0.; Eerr=0.; r1=np.exp(S.sall[1]); wv=np.array([r1**2*(z*np.cos(m*np.arccos(x))*w/2).sum() for m in range(D)])
    for k in range(n):
        o=S.base(k); j,js,jy=S.det(o); hy=S.hy[k]
        for m in (j,js,jy): m.C[sh]=0; m.e[sh]=0
        aI=lambda m:(lambda q:(q[0]*tp,q[1]*tp))(S.intT(m)); _,T,eT=S.beta(aI(j)); _,Ty,eTy=S.beta(aI(jy))
        G,eG,Gy,eGy=pi4*T[S.N],pi4*eT[S.N],pi4*Ty[S.N],pi4*eTy[S.N]
        gc=hy/2*(A@G); eg=eg0+np.abs(gc[D:]).sum()+hy*eG; gc=gc[:D].copy(); gc[0]+=g0; g0=g0+hy/2*iv@G; eg0=eg0+hy*eG
        def yf(c,e): C=np.zeros((S.E,D,D,D)); C[:,0,0,:]=c; return M(C,np.full(S.E,e))
        q,qp,qpp=[yf(-c/Wi,e/Wi*(1+1e-10)+1e-12*np.abs(c).sum()/Wi) for c,e in ((gc,eg),(G,eG),(Gy,eGy))]
        F=o['F']; add=Wm*qp; F[1][2]=F[1][2]+add; F[1][0]=F[1][0]+Wsm*q*S.Q; j=j+add; js=js+Wsm*qp; jy=jy+Wm*qpp
        al=aI(j); aly=aI(jy); b,T,eT=S.beta(al); by,_,_=S.beta(aly); a=S.lift(*al)+1.; ias=S.lift(*aI(js)); iay=S.lift(*aly)
        il=sqrtinv(b+1.); lam=il*(b+1.); ly=(by*il)*.5; ai=inv(a); J=j+1.; Ji=inv(J)
        Th=S.cumT(J)*ai; Ths=(S.cumT(js)-Th*ias)*ai; Thy=(S.cumT(jy)-Th*iay)*ai; Rly=S.R*ly; RlT=(S.R*lam)*Thy; lTs=lam*Ths; la=lam*ai; ail=a*il; tot=None
        for c_,w_ in ((0,a0),(1,a0),(2,1.)):
            g2=F[c_][1]*ail; f2=g2*Ji; f1=(F[c_][0]-f2*lTs)*la; f3=F[c_][2]-f1*Rly-f2*RlT; t=(g2*f2+J*(f1*f1+f3*f3))*w_; tot=t if tot is None else tot+t
        tot=tot-J*(2*a0+1.); KEEP is None or KEEP.append((S,tot)); e=tot*S.R*S.R; ar=S.ht[S.et]*hy; I=lambda C,v:np.einsum('eijk,i,j,k->e',C,v,iv,iv)*ar/4; hh=np.where(S.co,1.,S.h[S.es])
        val=np.where(S.co,I(tot.C,wv),I(e.C,iv)*hh/2); er=np.where(S.co,(tot.e+1e-12*tot.l1())*r1**2/2,(e.e+1e-12*e.l1())*hh)*ar; Etot+=val.sum(); Eerr+=er.sum(); info.append((val.sum(),er.sum()))
        if verb: i=np.argsort(-er)[:4]; print('y%d E %.5f err %.2e |J-1|<%.3f rem: j %.1e lam %.1e Ths %.1e Thy %.1e tot %.1e worst'%(k,val.sum(),er.sum(),j.sup().max(),j.e.max(),lam.e.max(),Ths.e.max(),Thy.e.max(),tot.e.max()),[(int(S.es[q]),int(S.et[q]),float('%.1e'%er[q])) for q in i],'g %.2e T %.0f'%(g0,time.time()-t0),flush=True)
    print('D %d sub %d %d %d  E*(%.4f) = %.6f +- %.2e  volume defect %.3e  T %.0f'%(Dg,ms,mt,my,a0,Etot,Eerr,g0,time.time()-t0)); return Etot,Eerr,g0
if __name__=='__main__':
    # energy_second.py coefficients.npz a D ms mt my  : the volume parameter eps multiplies the W coefficient (38,15,12)
    from surface import surface
    assert int(sys.argv[3])<=11   # the rounding constant RF in chebmodels.py is valid for at most 11 terms
    d=dict(np.load(sys.argv[1])); a0=float(sys.argv[2]); sub=[int(v) for v in sys.argv[3:7]]; b=np.zeros((3,2*len(d['sk']),2*len(d['tk']),2*len(d['yk']))); b[2][38,15,12]=1.; b=b.ravel()
    t,bad=surface(d,b); assert not bad; er=float((abs(t[0])/abs(t[1])).upper())*1.01+1e-300; print('volume defect',t[0].str(6),'slope',t[1].str(6),'|eps|<=%.2e'%er)
    E,e,_=run(d,a0,*sub,bump=b,er=er); assert E+e<0; print('RESULT E* <= %.4f :'%(E+e),'A_3 > %g'%a0 if E+e<0 else 'not proved')
