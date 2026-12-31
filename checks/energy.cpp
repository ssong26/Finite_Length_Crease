// Step 2: rigorous enclosure of E*(a)/4 (a on the command line) for psi* = psi o N o M^{-1}.
// Every function is a tensor Chebyshev polynomial (double coefficients) + sup-norm remainder r.
// Rounding: standard bound |fl(sum of K products)-exact| <= gamma_K * sum|..|, gamma_K=1.01 K u (u=2^-53).
// Bounds are sums of nonnegative doubles; each such sum has <16000 terms, so the factor UP=1+1e-11 covers its rounding.
// Sums of box values: add() puts the rounding error of every single addition into the bound.
// g++ -O3 -march=native -fopenmp  (no -ffast-math)
#include <cstdio>
#include <cstdlib>
#include <cmath>
#include <vector>
#include <cstring>
#include <omp.h>
using namespace std; typedef double D; const int NM=16; int N; const D u=1.1102230246251566e-16, UP=1+1e-11;
struct M{int n[3]; vector<D> c; D r;
 M(int a=1,int b=1,int d=1):n{a,b,d},c(a*b*d,0.),r(0){}
 D&at(int i,int j,int k){return c[(i*n[1]+j)*n[2]+k];} D at(int i,int j,int k)const{return c[(i*n[1]+j)*n[2]+k];}
 D L1()const{D s=0;for(D x:c)s+=fabs(x);return s*UP;} D sup()const{return (L1()+r)*UP;}};
M trim(const M&p,D tol){ // drop tiny coefficients into r, shrink support to <=N
 int m[3]={1,1,1};D dr=0;
 for(int i=0;i<p.n[0];i++)for(int j=0;j<p.n[1];j++)for(int k=0;k<p.n[2];k++){D x=fabs(p.at(i,j,k)); if(i<N&&j<N&&k<N&&x>tol){if(i>=m[0])m[0]=i+1;if(j>=m[1])m[1]=j+1;if(k>=m[2])m[2]=k+1;}}
 M q(m[0],m[1],m[2]);
 for(int i=0;i<p.n[0];i++)for(int j=0;j<p.n[1];j++)for(int k=0;k<p.n[2];k++){D x=p.at(i,j,k); if(i<m[0]&&j<m[1]&&k<m[2]&&fabs(x)>tol)q.at(i,j,k)=x; else dr+=fabs(x);}
 q.r=(p.r+dr*UP)*UP; return q;}
M operator*(const M&p,const M&q){
 if(p.c.size()>q.c.size()) return q*p;
 int a[3],o=q.n[2],P=p.n[2];for(int d=0;d<3;d++)a[d]=p.n[d]+q.n[d]-1; int W=2*(P+o)+2,off=P; 
 static thread_local vector<D> t; t.assign((size_t)a[0]*a[1]*W,0.); D qr[NM];
 // third index: result index i3+j3 and |i3-j3| kept as signed index i3-j3+offset, folded afterwards
 for(int i=0;i<p.n[0];i++)for(int j=0;j<p.n[1];j++)for(int k=0;k<P;k++){D x=p.at(i,j,k); if(x==0)continue;
  for(int l=0;l<q.n[0];l++)for(int m=0;m<q.n[1];m++){const D*y=&q.c[(l*q.n[1]+m)*o]; 
   int I[2]={i+l,abs(i-l)},J[2]={j+m,abs(j-m)};
   for(int A=0;A<2;A++)for(int B=0;B<2;B++){D*T=&t[(I[A]*a[1]+J[B])*W+off]; D*T1=T+k,*T2=T-k; for(int s=0;s<o;s++)T1[s]+=x*y[s]; for(int s=0;s<o;s++)T2[s]+=x*y[s];}}}
 M r(a[0],a[1],a[2]);
 for(int i=0;i<a[0];i++)for(int j=0;j<a[1];j++){D*T=&t[(i*a[1]+j)*W+off];for(int s=0;s<a[2];s++)r.at(i,j,s)=T[s]/8; for(int s=1;s<P;s++)r.at(i,j,s)+=T[-s]/8;}
 D lp=p.L1(),lq=q.L1(); // in one variable T_n receives at most 2m+1 terms (i+l=n, i-l=n, l-i=n), m = smaller number of terms; 8 for the remaining roundings
 D K=8;{D k=1;for(int d=0;d<3;d++)k*=2*min(p.n[d],q.n[d])+1;K+=k;}
 r.r=(lp*q.r+lq*p.r+p.r*q.r+1.01*K*u*lp*lq+1e-290)*UP; return trim(r,1e-18);}
M lin(const M&p,D a,const M&q,D b){M r(max(p.n[0],q.n[0]),max(p.n[1],q.n[1]),max(p.n[2],q.n[2]));
 for(int i=0;i<p.n[0];i++)for(int j=0;j<p.n[1];j++)for(int k=0;k<p.n[2];k++)r.at(i,j,k)+=a*p.at(i,j,k);
 for(int i=0;i<q.n[0];i++)for(int j=0;j<q.n[1];j++)for(int k=0;k<q.n[2];k++)r.at(i,j,k)+=b*q.at(i,j,k);
 r.r=(fabs(a)*p.r+fabs(b)*q.r+4*u*(fabs(a)*p.L1()+fabs(b)*q.L1())+1e-300)*UP;return r;}
M operator+(const M&p,const M&q){return lin(p,1,q,1);} M operator-(const M&p,const M&q){return lin(p,1,q,-1);}
M sc(const M&p,D v,D e){M r=p;for(D&x:r.c)x*=v;r.r=(p.r*(fabs(v)+e)+(e+2*u*fabs(v))*p.L1()+1e-300)*UP;return r;}
M cst(D v){M r;r.c[0]=v;return r;}
M cum(const M&p,int d,D h){ // int_{-1}^{x} along direction d, half length h
 int m[3]={p.n[0],p.n[1],p.n[2]};int n=m[d];m[d]=n+1;M r(m[0],m[1],m[2]);
 for(int i=0;i<p.n[0];i++)for(int j=0;j<p.n[1];j++)for(int k=0;k<p.n[2];k++){int z[3]={i,j,k};int q=z[d];D x=p.at(i,j,k)*h;
  auto add=[&](int t,D v){int y[3]={i,j,k};y[d]=t;r.at(y[0],y[1],y[2])+=v;};
  if(q==0){add(1,x);add(0,x);} else if(q==1){add(2,x/4);add(0,-x/4);} else {add(q+1,x/(2*(q+1)));add(q-1,-x/(2*(q-1))); D s=(q%2?-1.:1.)*(-1.)*(1./(2*(q+1))-1./(2*(q-1)))*(-1.); add(0,x*s);} }
 // constant: T_{q+1}(-1)=T_{q-1}(-1)=(-1)^{q+1}; antiderivative at -1 is (-1)^{q+1}(1/(2(q+1))-1/(2(q-1)))
 r.r=(2*h*p.r+(4.*n+20)*u*2*h*p.L1()*1.01+1e-300)*UP;return trim(r,1e-19);}
M endv(const M&p,int d){int m[3]={p.n[0],p.n[1],p.n[2]};m[d]=1;M r(m[0],m[1],m[2]);
 for(int i=0;i<p.n[0];i++)for(int j=0;j<p.n[1];j++)for(int k=0;k<p.n[2];k++){int y[3]={i,j,k};y[d]=0;r.at(y[0],y[1],y[2])+=p.at(i,j,k);} r.r=(p.r+1.01*(NM+4)*u*p.L1())*UP;return r;}
void integ(const M&p,D vol,D&v,D&e){ // vol = product of half lengths
 D s=0;for(int i=0;i<p.n[0];i+=2)for(int j=0;j<p.n[1];j+=2)for(int k=0;k<p.n[2];k+=2)s+=p.at(i,j,k)*(2./(1-i*i))*(2./(1-j*j))*(2./(1-k*k));
 v=s*vol; e=(8*vol*p.r+8*vol*1.01*(p.c.size()+12.)*u*p.L1())*UP;}
// float approximation of f(p) by interpolation (no rigor needed), result degree N-1 in the directions where p varies
template<class F> M approx(const M&p,F f){ static D C[NM+1][NM][NM];static bool ok=false;
 #pragma omp critical(tab)
 if(!ok){for(int n=1;n<=NM;n++)for(int i=0;i<n;i++)for(int k=0;k<n;k++)C[n-1+1][i][k]=cos(M_PI*(i+.5)*k/n);ok=true;}
 int m[3];for(int d=0;d<3;d++)m[d]=p.n[d]>1?N:1; const M*s=&p;M a;
 M cur=p; for(int d=0;d<3;d++){int z[3]={cur.n[0],cur.n[1],cur.n[2]};int o=z[d];z[d]=m[d];M t(z[0],z[1],z[2]);
  for(int i=0;i<z[0];i++)for(int j=0;j<z[1];j++)for(int k=0;k<z[2];k++){int y[3]={i,j,k};int g=y[d];D v=0;for(int q=0;q<o;q++){y[d]=q;v+=C[m[d]][g][q]*cur.at(y[0],y[1],y[2]);}t.at(i,j,k)=v;} cur=t;}
 for(D&x:cur.c)x=f(x);
 for(int d=0;d<3;d++){M t(m[0],m[1],m[2]);for(int i=0;i<m[0];i++)for(int j=0;j<m[1];j++)for(int k=0;k<m[2];k++){int y[3]={i,j,k};int g=y[d];D v=0;for(int q=0;q<m[d];q++){y[d]=q;v+=C[m[d]][q][g]*cur.at(y[0],y[1],y[2]);}t.at(i,j,k)=v*(g?2.:1.)/m[d];}cur=t;}
 cur.r=0;M q=trim(cur,1e-18);q.r=0;return q;}
void die(const char*s){printf("FAIL %s\n",s);exit(1);}
M recip(const M&p,D*w=0){M y=approx(p,[](D x){return 1/x;});D e=(cst(1)-p*y).sup(); if(!(e<.9))die("recip"); y.r=y.L1()*e/(1-e)*UP; if(w)*w=max(*w,y.r);return y;}
M isqrt(const M&p){M y=approx(p,[](D x){return 1/sqrt(x);});D e=(cst(1)-p*(y*y)).sup(); if(!(e<.5))die("isqrt"); D s=0;/* value at x=0 */
 for(int i=0;i<y.n[0];i+=2)for(int j=0;j<y.n[1];j+=2)for(int k=0;k<y.n[2];k+=2)s+=y.at(i,j,k)*(((i+j+k)/2)%2?-1:1); if(!(s>.1+1e-11*y.L1()))die("sign"); // <2200 terms, rounding of s below 1e-12*L1
 y.r=y.L1()*e*UP/(1-e);return y;} // |1/sqrt(1-e)-1|<=e/(1-e)
struct E1{D h;M f[7];}; struct Out{D v=0,e=0; void add(D x,D b){v+=x;e=(e+b+2*u*fabs(v))*UP;}};
vector<E1> S,T;vector<D> hy;vector<D> op;int nS,nT,nY; vector<D> ent; D aa=0.18161; 
const D PI2=1.5707963267948966,PI2e=6.2e-17,I2=0.6366197723675814,I2e=5e-17; // pi/2, 2/pi
D epsr=1e-13; // allowance for the W-coefficient shift |eps|<=1e-18 (derivatives of the basis < 5e4)
M ld(const D*p,int d,D scale=1){int m[3]={1,1,1};m[d]=N;M r(m[0],m[1],m[2]);for(int i=0;i<N;i++)r.c[i]=p[i];r.r=p[N];return trim(r,0);}
struct St{M A[3][3],J,Js,Jy;};
M core(const M&p){M r(N,1,p.n[2]);D b=0;for(int i=0;i<N;i++)for(int k=0;k<p.n[2];k++){D s=0;for(int q=0;q<p.n[0];q++){D t=op[i*N+q]*p.at(q,0,k);s+=t;b+=fabs(t);}r.at(i,0,k)=s;} r.r=(p.r+(N+4)*u*1.01*b)*UP;return trim(r,1e-19);}
// one (s,y) column: given all Theta elements, advance D,Dy and integrate energy
Out column(int is,int iy,vector<St>&Q,M&Dc,M&Dyc,D*diag){ E1&s=S[is];const M&R=s.f[0],&R2=s.f[2],&iR2=s.f[3],&F=s.f[4]; bool co=is==0; Out o;
 vector<M> C(nT),Cs(nT),Cy(nT);M a0,as,ay;
 for(int t=0;t<nT;t++){D h=T[t].h; auto g=[&](const M&j,M&acc){M c=cum(j,1,h);c.r=(c.r+4*u*2*h*j.sup())*UP;M x=acc+c;acc=endv(x,1);return x;}; C[t]=g(Q[t].J-cst(1),a0);Cs[t]=g(Q[t].Js,as);Cy[t]=g(Q[t].Jy,ay);}
 a0=trim(sc(a0,I2,I2e),1e-19);as=trim(sc(as,I2,I2e),1e-19);ay=trim(sc(ay,I2,I2e),1e-19); M a=a0+cst(1),m,my;
 if(co){m=core(a0);my=core(ay);Dc=endv(m*cst(1),0);Dyc=endv(my,0); // D(R1)=R1^2 m(1): R1^2 stored as F-slot of element 1 start -> use R2 at xi=1
  M r1=endv(R2,0);Dc=Dc*r1;Dyc=Dyc*r1;}
 else {M d=Dc+cum(sc(a0,2,0)*R2,0,s.h),dy=Dyc+cum(sc(ay,2,0)*R2,0,s.h);m=d*iR2;my=dy*iR2;Dc=endv(d,0);Dyc=endv(dy,0);}
 M x=cst(1)+m,z=isqrt(x),l=x*z,p=a*z,ia=recip(a),r=sc(R*(my*z),.5,0),lF=l*F,lR=l*R,lia=l*ia,p2=p;
 for(int t=0;t<nT;t++){St&q=Q[t];const M&Th=T[t].f[2];M P=(C[t]-a0*Th)*ia;M hs=(Cs[t]-as*Th-P*as)*ia,hy_=(Cy[t]-ay*Th-P*ay)*ia;
  M b=lF*hs,e=lR*hy_,d=lia*q.J,iJ=recip(q.J,&diag[1]);diag[0]=max(diag[0],(q.J-cst(1)).sup());M den=sc(q.J,-(2*aa+1),4e-16);
  for(int i=0;i<3;i++){M g1=q.A[i][0]*d-q.A[i][1]*b,g2=q.A[i][1]*p,f1=g1*iJ,f2=g2*iJ,f3=q.A[i][2]-r*f1-e*f2; M w=g1*f1+g2*f2+q.J*(f3*f3); den=den+sc(w,i<2?aa:1.,0);}
  diag[2]=max(diag[2],den.r); M I=den*R2;D v,er;integ(I,s.h*T[t].h*hy[iy],v,er);er+=8*u*fabs(v);o.add(v,er);}
 return o;}
int main(int c,char**v){ if(c>2)aa=atof(v[2]); // run with a slightly larger than the claimed bound: E is increasing in a
 FILE*f=fopen(v[1],"rb");vector<D> b;{fseek(f,0,SEEK_END);size_t n=ftell(f)/8;rewind(f);b.resize(n);if(fread(b.data(),8,n,f)!=n)die("read");}
 size_t q=0;N=b[q++];nS=b[q++];nT=b[q++];nY=b[q++];if(N>NM-1)die("N");
 for(int i=0;i<nS;i++){E1 e;e.h=b[q++];for(int k=0;k<7;k++,q+=N+1)e.f[k]=ld(&b[q],0);S.push_back(e);}
 for(int i=0;i<nT;i++){E1 e;e.h=b[q++];for(int k=0;k<3;k++,q+=N+1)e.f[k]=ld(&b[q],1);T.push_back(e);}
 for(int i=0;i<nY;i++)hy.push_back(b[q++]); op.assign(&b[q],&b[q]+N*N);q+=N*N; const D*en=&b[q]; if(b.size()-q!=(size_t)(nS-2)*nT*nY*3*9*64)die("size");
 vector<Out> O(nY);vector<M> Dv(nY),Dy(nY);vector<vector<D>> dg(nY,vector<D>(3,0.));
 #pragma omp parallel for schedule(dynamic,1)
 for(int y=0;y<nY;y++){M Dc,Dyc;for(int s=0;s<nS-2;s++){vector<St> Q(nT);
   for(int t=0;t<nT;t++){const D*p=en+(((size_t)s*nT+t)*nY+y)*3*9*64;M E[3][3][3];
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)for(int k=0;k<3;k++){M m(4,4,4);memcpy(m.c.data(),p+((i*3+j)*3+k)*64,512);m.r=1.2*u*m.L1();m=trim(m,0);if(i==2)m.r+=epsr;if(j==1)m=sc(m,I2,I2e);E[i][j][k]=m;}
    const M&R=S[s].f[0],&iR=S[s].f[1],&sn=T[t].f[0],&cs=T[t].f[1];M A[3][3][3];M Rs=s?R:M();if(!s){Rs=endv(R,0);} // dR/dsigma = R (outer) or R1 (core)
    A[0][0][0]=sn+E[0][0][0];A[0][0][1]=E[0][0][1];A[0][0][2]=E[0][0][2];
    A[0][1][0]=cs+E[0][1][0];A[0][1][1]=E[0][1][1];A[0][1][2]=E[0][1][2];
    A[0][2][0]=R*E[0][2][0];A[0][2][1]=Rs*E[0][2][0]+R*E[0][2][1];A[0][2][2]=R*E[0][2][2];
    for(int i=1;i<3;i++){for(int j=0;j<2;j++){A[i][j][0]=iR*E[i][j][0];A[i][j][1]=s?iR*(E[i][j][1]-E[i][j][0]):iR*E[i][j][1];A[i][j][2]=iR*E[i][j][2];}for(int k=0;k<3;k++)A[i][2][k]=E[i][2][k];}
    A[1][2][0]=A[1][2][0]+cst(1);A[2][0][0]=A[2][0][0]-cs;A[2][1][0]=A[2][1][0]+sn;
    auto mn=[&](int i,int j,int k,int l,M*o){auto&a=A[i][j],&d=A[k][l];o[0]=a[0]*d[0];o[1]=a[1]*d[0]+a[0]*d[1];o[2]=a[2]*d[0]+a[0]*d[2];};
    M X[3][3];auto df=[&](int j,int l,M*o){M g[3],h[3];mn(1,j,2,l,g);mn(1,l,2,j,h);for(int k=0;k<3;k++)o[k]=g[k]-h[k];};
    df(1,2,X[0]);df(0,2,X[1]);df(0,1,X[2]); M J[3];
    for(int k=0;k<3;k++){J[k]=X[1][0]*A[0][1][k]-X[0][0]*A[0][0][k]-X[2][0]*A[0][2][k]; if(k)J[k]=J[k]+X[1][k]*A[0][1][0]-X[0][k]*A[0][0][0]-X[2][k]*A[0][2][0];}
    for(int i=0;i<3;i++)for(int j=0;j<3;j++)Q[t].A[i][j]=A[i][j][0];Q[t].J=J[0];Q[t].Js=J[1];Q[t].Jy=J[2];}
   Out o=column(s,y,Q,Dc,Dyc,dg[y].data());O[y].add(o.v,o.e);}
  Dv[y]=Dc;Dy[y]=Dyc;}
 // annulus: q=-(1/2) int_0^y D(R_o)/Winf
 Out Wo;for(int i=nS-2;i<nS;i++){M w=S[i].f[5]*S[i].f[2];D x,e;integ(w,S[i].h/4,x,e);Wo.add(x,e+4*u*fabs(x));} M g; const D W=Wo.v,We=Wo.e;
 if(!(W>0&&We<.01*W))die("integral of w"); // then |.5/exact-.5/W|<=.51*We/W^2
 D iw=.5/W,iwe=.51*We/(W*W)+4*u*iw; Out tot;
 for(int y=0;y<nY;y++){M G=g+cum(Dv[y],2,hy[y]);g=endv(G,2);M qq=sc(G,-iw,iwe),qy=sc(Dv[y],-iw,iwe),qyy=sc(Dy[y],-iw,iwe);M Dc=Dv[y],Dyc=Dy[y];Out A;
  for(int s=nS-2;s<nS;s++){const M&w=S[s].f[5],&ws=S[s].f[6];vector<St> Q(nT);M wq=w*qy;if(!(wq.sup()<1))die("J' in the annulus");M J=cst(1)+wq,Js=ws*qy,Jy=w*qyy,B=S[s].f[1]*(ws*qq);
   for(int t=0;t<nT;t++){St&k=Q[t];k.J=J;k.Js=Js;k.Jy=Jy;const M&sn=T[t].f[0],&cs=T[t].f[1];k.A[0][0]=sn;k.A[0][1]=cs;k.A[1][0]=B;k.A[1][2]=J;k.A[2][0]=sc(cs,-1,0);k.A[2][1]=sn;}
   Out o=column(s,y,Q,Dc,Dyc,dg[y].data());A.add(o.v,o.e);}
  printf("y%-2d E %.8f +- %.2e | annulus %.3e +- %.1e | |J-1|<=%.3f rem(1/J) %.1e rem(density) %.1e | D(R_out end) sup %.1e\n",y,O[y].v,O[y].e,A.v,A.e,dg[y][0],dg[y][1],dg[y][2],Dc.sup());
  if(!(dg[y][0]<=.72))die("|J-1|<=0.72");
  tot.add(A.v,A.e); }
 for(auto&o:O)tot.add(o.v,o.e); const D v0=tot.v,e0=tot.e*UP,up=(v0+e0)+2*u*(fabs(v0)+e0); // up >= exact upper bound
 printf("g(L) enclosure: center %.2e radius %.2e (should contain 0)\n",g.c[0],g.r);
 printf("RESULT a=%.17g  E*/4 = %.8f +- %.3e  => upper bound %.6f\n",aa,v0,e0,up);if(!(up<0)){printf("NOT PROVED\n");return 1;} if(fabs(g.c[0])>g.r*1.0000001)die("g(L)"); printf("PASS\n");return 0;}
