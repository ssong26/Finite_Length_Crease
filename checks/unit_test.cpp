// containment test of the ball-polynomial operations in energy.cpp against __float128 point values
#define main main_
#include "energy.cpp"
#undef main
#include <quadmath.h>
#include <random>
typedef __float128 Q; mt19937_64 g(5); uniform_real_distribution<D> U(-1,1);
Q ev(const M&p,const Q*x){Q s=0,T[3][NM+2];for(int d=0;d<3;d++){T[d][0]=1;T[d][1]=x[d];for(int k=2;k<NM+2;k++)T[d][k]=2*x[d]*T[d][k-1]-T[d][k-2];}
 for(int i=0;i<p.n[0];i++)for(int j=0;j<p.n[1];j++)for(int k=0;k<p.n[2];k++)s+=(Q)p.at(i,j,k)*T[0][i]*T[1][j]*T[2][k];return s;}
M rnd(int a,int b,int c,D dec){M p(a,b,c);for(int i=0;i<a;i++)for(int j=0;j<b;j++)for(int k=0;k<c;k++)p.at(i,j,k)=U(g)*pow(dec,i+j+k);return p;}
int main(){N=12;int bad=0,n=0;D worst=0;auto chk=[&](Q v,const M&r,const Q*x,const char*s){D e=fabsq(v-ev(r,x));n++;worst=max(worst,e/r.r);if(e>r.r){bad++;printf("VIOLATION %s %g %g\n",s,e,r.r);}};
 for(int t=0;t<150;t++){D dc=t%3==0?.15:t%3==1?.4:.8;auto dim=[&]{return 1+(int)(g()%12);};M p=rnd(dim(),dim(),dim(),dc),q=rnd(dim(),dim(),dim(),dc);M m=p*q,s=p-q;int d=t%3;M c=cum(p,d,.7),e=endv(c,d);
  M a=cst(1)+sc(p,.25/p.L1(),0),ia=recip(a),z=isqrt(a);
  for(int k=0;k<8;k++){Q x[3]={U(g),U(g),U(g)};if(k<3)x[k]=k%2?1:-1;chk(ev(p,x)*ev(q,x),m,x,"mul");chk(ev(p,x)-ev(q,x),s,x,"sub");Q av=ev(a,x);
   chk(1/av,ia,x,"recip");chk(1/sqrtq(av),z,x,"isqrt");
   // cumulative integral by exact Gauss-Legendre-free formula: 24-point Chebyshev-Clenshaw via Simpson-free composite Gauss(5) on 8 panels
   static const Q gx[5]={-0.906179845938663992797626878299392965Q,-0.538469310105683091036314420700208805Q,0,0.538469310105683091036314420700208805Q,0.906179845938663992797626878299392965Q},gw[5]={0.236926885056189087514264040719917363Q,0.478628670499366468041291514835638193Q,0.568888888888888888888888888888888889Q,0.478628670499366468041291514835638193Q,0.236926885056189087514264040719917363Q};
   Q y[3]={x[0],x[1],x[2]},I=0,w=(x[d]+1)/64;for(int P=0;P<64;P++)for(int i=0;i<5;i++){y[d]=-1+w*(P+(1+gx[i])/2);I+=gw[i]*w/2*ev(p,y);}chk(I*(Q).7,c,x,"cum");
   y[d]=1;Q o[3]={x[0],x[1],x[2]};chk(ev(c,y),e,o,"endv");}}
 // products again, now on the coefficients: sum of |computed-exact| over all coefficients; includes a case with many equal terms
 auto pc=[&](const M&p,const M&q){M m=p*q;int A=p.n[0]+q.n[0],B=p.n[1]+q.n[1],C=p.n[2]+q.n[2];vector<Q> x(A*B*C,0);
  for(int i=0;i<p.n[0];i++)for(int j=0;j<p.n[1];j++)for(int k=0;k<p.n[2];k++)for(int l=0;l<q.n[0];l++)for(int s=0;s<q.n[1];s++)for(int t=0;t<q.n[2];t++){Q w=(Q)p.at(i,j,k)*q.at(l,s,t)/8;
   for(int f=0;f<8;f++)x[((f&1?i+l:abs(i-l))*B+(f&2?j+s:abs(j-s)))*C+(f&4?k+t:abs(k-t))]+=w;}
  Q e=0;for(int i=0;i<A;i++)for(int j=0;j<B;j++)for(int k=0;k<C;k++){Q w=x[(i*B+j)*C+k];if(i<m.n[0]&&j<m.n[1]&&k<m.n[2])w-=m.at(i,j,k);e+=fabsq(w);}
  n++;worst=max(worst,(D)(e/m.r));if(e>m.r){bad++;printf("VIOLATION mul, coefficients %g %g\n",(D)e,m.r);}};
 for(int d=2;d<=5;d++){M p(d,d,d),q(d+1,d+1,d+1);for(D&x:p.c)x=ldexp(1,-25);for(D&x:q.c)x=ldexp(1,-25);p.c[0]=1;q.at(1,1,1)=1;pc(p,q);}
 for(int t=0;t<40;t++){auto dim=[&]{return 1+(int)(g()%8);};M p=rnd(dim(),dim(),dim(),.8),q=rnd(dim(),dim(),dim(),.8);pc(p,q);}
 // operands with nonzero remainder: every p+dp, q+dq with constants |dp|<=p.r, |dq|<=q.r must be enclosed; integral over the cube
 for(int t=0;t<60;t++){auto dim=[&]{return 1+(int)(g()%8);};M p=rnd(dim(),dim(),dim(),.4),q=rnd(dim(),dim(),dim(),.4);p.r=1e-3*fabs(U(g));q.r=1e-3*fabs(U(g));D v=U(g);int d=t%3;
  M m=p*q,s=lin(p,.7,q,-1.3),w=sc(p,v,0),c=cum(p,d,.7),e=endv(p,d);D iv,ie;integ(p,.3,iv,ie);Q I=0;
  for(int i=0;i<p.n[0];i+=2)for(int j=0;j<p.n[1];j+=2)for(int k=0;k<p.n[2];k+=2)I+=(Q)p.at(i,j,k)*8/((Q)(1-i*i)*(1-j*j)*(1-k*k));
  for(int sg=-1;sg<2;sg+=2){D a=.999*sg;Q dp=(Q)p.r*a,dq=(Q)q.r*(t%2?a:-a);
   for(int k=0;k<6;k++){Q x[3]={U(g),U(g),U(g)};if(k<2)for(Q&y:x)y=k?1:-1;Q P=ev(p,x)+dp,R=ev(q,x)+dq;
    chk(P*R,m,x,"mul,r");chk((Q).7*P-(Q)1.3*R,s,x,"lin,r");chk(P*v,w,x,"sc,r");Q y[3]={x[0],x[1],x[2]};y[d]=1;chk(ev(p,y)+dp,e,x,"endv,r");
    M p0=p;p0.r=0;M c0=cum(p0,d,.7);D df=fabsq(ev(c,x)-(ev(c0,x)+(Q).7*(x[d]+1)*dp));n++;if(df>c.r+c0.r){bad++;printf("VIOLATION cum,r %g %g\n",df,c.r);}}
   D er=fabsq((I+8*dp)*(Q).3-iv);n++;worst=max(worst,er/ie);if(er>ie){bad++;printf("VIOLATION integ %g %g\n",er,ie);}}}
 printf("checks %d violations %d, largest error/bound %.3g\n",n,bad,worst);return bad?1:0;}
