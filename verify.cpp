// SPDX-License-Identifier: Apache-2.0
// Adapted from Zongzheng Zhang's study/moments.cpp, #737
// https://github.com/ZZongzheng0918/physics-commons-pc-90029/tree/c16c5064b58d8292465571b99ffcbdc8b682cccd
// Changes by Denis Titov: add the signed quadratic enclosure and support
// test, change threshold, search logic, error guards, usage and output.
// Modified for this cover: interpolate support centers and change trial angles.
// Use binary64 nearest arithmetic, no reassociation, no FMA contraction.
// The floating choices for direction and moment multipliers are heuristic.
// All tests of those choices use inclusions. See UpperProof.md.
#include <stdio.h>
#include <initializer_list>
#include <cfenv>
#include <stdlib.h>
#include <math.h>
#include <float.h>
#include <stdint.h>
#include <assert.h>
static_assert(DBL_MANT_DIG==53 && FLT_RADIX==2,"binary64 required");
#ifdef __FAST_MATH__
#error fast math is incompatible with this verifier
#endif
static inline double mx(double a,double b){return a>b?a:b;}
static inline double mn(double a,double b){return a<b?a:b;}
static inline double lo(double x){if(!isfinite(x))abort();return x-(fabs(x)*0x1p-50+1e-280);}
static inline double hi(double x){if(!isfinite(x))abort();return x+(fabs(x)*0x1p-50+1e-280);}
struct I{
 double l,u;
 I(){}
 I(double a):l(a),u(a){}
 I(double a,double b):l(a),u(b){}
 double mid()const{return .5*(l+u);}
 double mag()const{return mx(fabs(l),fabs(u));}
};
static inline I operator+(I a,I b){return I(lo(a.l+b.l),hi(a.u+b.u));}
static inline I operator-(I a,I b){return I(lo(a.l-b.u),hi(a.u-b.l));}
static inline I operator-(I a){return I(-a.u,-a.l);}
static inline I operator*(I a,I b){
 double p=a.l*b.l,q=a.l*b.u,r=a.u*b.l,s=a.u*b.u;
 return I(lo(mn(mn(p,q),mn(r,s))),hi(mx(mx(p,q),mx(r,s))));
}
static inline I operator*(double b,I a){return b>=0?I(lo(b*a.l),hi(b*a.u)):I(lo(b*a.u),hi(b*a.l));}
static inline I sq(I a){
 double x=a.l*a.l,y=a.u*a.u;
 return I(a.l<=0&&a.u>=0?0:lo(mn(x,y)),hi(mx(x,y)));
}
static inline I recip(I a){
 if(!(a.l>0))abort();
 return I(lo(1/a.u),hi(1/a.l));
}
static inline I operator/(I a,double b){return a*recip(I(b));}
static inline I operator/(I a,I b){return a*recip(b);}
static inline I swell(I a,double d){return a+I(-d,d);}
static inline double upper_sqrt(double v){return hi(sqrt(v));}
struct Z{
 I r,i;
 Z(){}
 Z(I a,I b=0):r(a),i(b){}
 Z mid()const{return Z(r.mid(),i.mid());}
 double norm()const{return upper_sqrt((sq(r)+sq(i)).u);}
};
static inline Z operator+(Z x,Z y){return Z(x.r+y.r,x.i+y.i);}
static inline Z operator-(Z x,Z y){return Z(x.r-y.r,x.i-y.i);}
static inline Z operator-(Z x){return Z(-x.r,-x.i);}
static inline Z operator*(Z x,Z y){return Z(x.r*y.r-x.i*y.i,x.r*y.i+x.i*y.r);}
static inline Z operator*(I a,Z y){return Z(a*y.r,a*y.i);}
static inline Z operator*(double a,Z y){return Z(a*y.r,a*y.i);}
static inline Z cj(Z x){return Z(x.r,-x.i);}
static inline Z inv(Z x){return recip(sq(x.r)+sq(x.i))*cj(x);}
static inline Z cis_exp(Z x){
 // |x|<=1/2. Through degree 11, tail <= 2/(2^12 12!) < 1.1e-12.
 Z y(1);
 for(int i=11;i>=1;i--)y=Z(1)+(I(1)/i)*(x*y);
 return Z(swell(y.r,1.1e-12),swell(y.i,1.1e-12));
}
static I em(double x){
 // e^-x; x/128 in [0,1/2]
 I t(-x/128),r(1);
 for(int i=16;i>=1;i--)r=I(1)+r*t/i;
 r=swell(r,5e-20);
 for(int i=0;i<7;i++)r=sq(r);
 return r;
}
static I th(double x){I z=em(2*x);return (I(1)-z)/(I(1)+z);}
static const int MAXS=4096;
struct Cell{
 double z,h,N,S,C,xx;
 I u,v,n,c,cd,cdd,nd,ndd,u1,u2;
};
static Cell grid[MAXS];static int ncell,cutcells;
static void mesh(int level){
 ncell=0;
 cutcells=32*(1<<level);
 for(double z=8;z>-1./4;){
   double h=(z>3?1./16:z>1?1./64:1./128)/(1<<level);
   if(ncell>=MAXS)abort();
   Cell& g=grid[ncell++];
   g.z=z;g.h=h;g.xx=(z-h/2)*(z-h/2);
   I u=th(fabs(z)),v=th(4*fabs(z));if(z<0){u=-u;v=-v;}
   I S=I(1)-sq(u);
   g.u=u;g.v=v;g.S=(I(1)-sq(th(mn(fabs(z),fabs(z-h))))).u;
   g.n=.5*(I(1)-sq(v));g.N=(.5*(I(1)-sq(th(4*mn(fabs(z),fabs(z-h)))))).u;
   g.c=-2*(u*S);g.C=hi(2*th(mx(fabs(z),fabs(z-h))).u*g.S);
   g.u1=-S;g.u2=-u*S;
   g.cd=2*(S*(I(1)-3*sq(u)));
   g.cdd=4*(u*S*(I(2)-3*sq(u)));
   g.nd=8*(v*g.n);g.ndd=16*((3*sq(v)-I(1))*g.n);
   z-=h;
 }
 ncell-=cutcells;
}
struct Record{Z flow,weight;double P,W,curvature,init,forcing,err,growth,jump,oldY;};
struct Half{Record step[MAXS];Z last,wlast;double total,rem;};
static Half halfs[2];
static I target;

static unsigned long long attempts=0,steps=0;
static bool shoot(Half &out,double a,double k,double da,double dk,int stop){
 I b=target/k;
 // On z in [8,12], the free logarithmic derivative is k*coth(k(12-z)).
 // At z=8 it is 1-Lipschitz in k. The tail perturbation is at most 1e-5.
 I ek=em(8*k),r0=k*(I(1)+ek)/(I(1)-ek);
 Z r(r0.mid());double Y=(I(dk)+I(1e-5)+(r0-r.r).mag()).u;
 double E=Y;
 double dc=upper_sqrt((sq(I(da))+sq(b*I(dk)/(I(k)-I(dk)))).u);
 for(int j=0;j<stop;j++){
   const Cell &m=grid[j];
   double h=m.h;
   steps++;
   I ur(j+1<ncell+cutcells?grid[j+1].u.l:-th(1./4).u,m.u.u);
   Z D(m.u-a,-b),t=inv(D),t2=t*t;
   I s(m.S),N(m.N),C(m.C);
   double d=lo(sqrt((sq(ur-I(a))+sq(b)).l));
   if(!(d>dc))return false;
   I T=recip(I(d)),T2=sq(T);
   // Normalized Taylor coefficients in INWARD distance.
   Z t1=(-m.u1)*t2, t22=(-m.u2)*t2+sq(m.u1)*(t2*t);
   Z v0=Z(sq(I(k)))+m.c*t-m.n*t2;
   Z v1=m.cd*t+m.c*t1-m.nd*t2-(2*m.n)*(t*t1);
   Z v2=m.cdd*t+m.cd*t1+m.c*t22-m.ndd*t2-(2*m.nd)*(t*t1)-m.n*(2*(t*t22)+t1*t1);
   // V'''/6 on the whole step.
   I T1=s*T2,T22=T1*(I(1)+s*T),T3=T*(s*(T+T1+T22));
   I V3=3*s*T+8*s*T1+4*s*T22+C*T3+
          N*(128*T2+64*T*T1+8*(2*T*T22+sq(T1))+2*(T*T3+T1*T22));
   Z a1=h*(v0-r*r),p1=a1.mid();
   Z a2=(h/2)*(h*v1-2*(r*p1)),p2=a2.mid();
   Z a3=(I(h)/3)*(h*h*v2-2*(r*p2)-p1*p1),p3=a3.mid();
   // p=r+p1*x+p2*x^2+p3*x^3 (0<=x<=1), residual in x.
   I rmag(r.norm()),b1(p1.norm()),b2(p2.norm()),b3(p3.norm());
   I high=2*(rmag*b3+b1*b2+b1*b3+b2*b3)+sq(b2)+sq(b3);
   I defect=I((a1-p1).norm())+2*I((a2-p2).norm())+3*I((a3-p3).norm())+
             h*(h*h*h*V3+high);
   // Parameter perturbation apart from the common linear profile term.
   I J=recip(I(d)-I(dc)),dj=I(dc)*T*J;
   I pars=I(dk)*(I(2*k)+I(dk))+dj*(C+1.5*N*(T+J));
   I err=defect+h*pars,full=err+(h/2)*N*T2;
   Z power=(-2*h)*(r+.5*p1+(I(1)/3)*p2+.25*p3);
   if(!(power.norm()<.5))return false;
   Z flow=cis_exp(power);
   I P=rmag+b1+b2+b3,P1=(b1+2*b2+3*b3)/h;
   I maxgrow=2*h*(I(-r.r.l)+I(p1.r.mag())+I(p2.r.mag())+I(p3.r.mag()));
   I G(mx(0,maxgrow.u)),A=I(Y)+full,den=I(1)-G-2*h*A;
   if(!(den.l>.5))return false;
   I B=A/den,expmax=recip(I(1)-G);
   Z end=r+p1+p2+p3;
   r=end.mid();
   I jump((end-r).norm()),fn(flow.norm());
   I nonlinear=h*sq(B);
   E=(fn*I(E)+expmax*(err+nonlinear)+jump).u;
   Y=(fn*I(Y)+expmax*(full+nonlinear)+jump).u;
   if(!(Y<100 && E>=0))return false;
   I curv=expmax*T2*(2*P1+4*sq(P)+8*P*s*T+4*s*T+6*sq(s*T));
   out.step[j]={flow,-t2,P.u,T2.u,curv.u,(I(dk)+I(1e-5)+(r0-I(r0.mid())).mag()).u,full.u,err.u,G.u,jump.u,Y};
 }
 I exit_u=stop==ncell+cutcells?-th(1./4):grid[stop].u;
 Z q=inv(Z(exit_u-a,-b));
 out.wlast=-(q*q);
 out.total=Y;out.rem=E;out.last=r;
 return true;
}

struct Row{Z g; double x,w,err;};
static Row rows[MAXS+1];
static void backward(int cut){
 for(int j=0;j<=ncell;j++){
    rows[j].x=(j==ncell?0:grid[j].z*grid[j].z);
    rows[j].g=Z(0);rows[j].err=0;
    if(j<ncell)rows[j].w=hi(grid[j].h*grid[j].N*.5);
 }
 for(int side=0;side<2;side++){
   Z d(1);int n=ncell+(side?cut:-cut);
   // At the cut both limiting coefficients agree. Store just one copy.
   if(!side)rows[n].g=halfs[0].wlast;
   for(int j=n-1;j>=0;j--){
     const Record &p=halfs[side].step[j];
     int idx=j>=ncell?2*ncell-1-j:j;
     I c=I(p.curvature)*I(d.norm());
     rows[idx].err=(I(rows[idx].err)+grid[j].h*grid[j].h/8*c).u;
     d=d*p.flow;
     Z term=d*p.weight;
     int knot=j>ncell?2*ncell-j:j;
     if (side && j==ncell && cut>0){
        // At z=0 positive and reflected arguments use the same limiting value.
        rows[knot].g=2*cj(term);
     }else{
        rows[knot].g=rows[knot].g+(side?cj(term):term);
     }
   }
 }
 if(!cut)rows[ncell].g=halfs[0].wlast+cj(halfs[1].wlast);
}
static double proof(double x,double y,double a,double b,Z v,double rem){
 I d=I(x)*v.r+I(y)*v.i;
 double norm=Z(x,y).norm();
 I penalty=I(norm)*I(rem)+1e-26*(I(fabs(a))+144*I(fabs(b)));
 I previous;
 for(int j=0;j<=ncell;j++){
   const Row&t=rows[j];
   I u=x*t.g.r+y*t.g.i-I(a)-b*I(t.x);
   if(j){
     const Cell&m=grid[j-1];const Row&z=rows[j-1];
     I r=(I(u.mag())+I(previous.mag()))*.5+norm*I(z.err)+m.h*m.h*.25*I(fabs(b));
     penalty=penalty+z.w*r;
   }
   previous=u;
 }
 return (d-penalty).l;
}
// Weighted least absolute deviations heuristic. Only proof() validates.
static double choose(Z v,double rem,int rounds){
 double vx=v.r.mid(),vy=v.i.mid(),dir=atan2(vy,vx);
 double best=-1.e20,dx=0,dy=0,da=0,db=0;
 for(int p=-rounds;p<=rounds;p++){
   double angle=dir+p*.135, x=cos(angle),y=sin(angle);
   double a=0,b=0;
   for(int iter=0;iter<7;iter++){
     double s=0,s1=0,s2=0,r=0,r1=0;
     for(int j=ncell-1;j>=0 && rows[j].x<4;j-=3){
       const Row&t=rows[j];double z=t.x;
       double u=x*t.g.r.mid()+y*t.g.i.mid();
       double w=t.w/mx(.04,fabs(u-a-b*z));
       s+=w;s1+=z*w;s2+=z*z*w;r+=w*u;r1+=w*z*u;
     }
     double det=s*s2-s1*s1;
     a=(s2*r-s1*r1)/det;b=(s*r1-s1*r)/det;
   }
   double score=x*vx+y*vy;
   for(int j=0;j<ncell;j++){
     const Row&t=rows[j];
     score-=t.w*fabs(x*t.g.r.mid()+y*t.g.i.mid()-a-b*t.x);
   }
   if(score>best){best=score;dx=x;dy=y;da=a;db=b;}
 }
 if(!(best>-1.e19&&isfinite(da)&&isfinite(db)))return -1e20;
 return proof(dx,dy,da,db,v,rem);
}

// Optional polynomial certificate. Integral projection onto six basis functions.
// Only interval arithmetic and the final bound in polynomial() affect acceptance.
static I outer[MAXS][6],inner[MAXS][6];
static I ratio[6],quad[MAXS+1][6];
static const int NPTS=81;
static I basis[NPTS][6];
static double rowsA[NPTS+6][6];
static void polynomials(){
 // M_{2j} = H_{2j}/(64*2j*(2j+1)) up to a finite-domain correction.
 I harm(0),m2;
 for(int n=1;n<=14;n++){
   harm=harm+I(1)/n;
   if(n%2==0){
     I m=swell(harm/(64*n*(n+1)),1e-28);
     if(n==2)m2=m; else ratio[n/2-2]=m/m2;
   }
 }
 for(int a=0;a<NPTS;a++){
   I x(mn(1,mx(0,cos(1.5707963267948966*a/(NPTS-1)))));
   I p(1),q=x,h;
   for(int n=2;n<=14;n++){
     I r=((2*n-1)*x*q-(n-1)*p)/n;
     if(n==2)h=r;
     if(n>=4&&n%2==0){
       int j=n/2-2;
       basis[a][j]=r-ratio[j]*h;
       rowsA[a][j]=basis[a][j].mid();
     }
     p=q;q=r;
   }
 }
 for(int j=0;j<6;j++)rowsA[NPTS+j][j]=1./6;
 for(int j=0;j<=ncell;j++)for(int i=0;i<6;i++)quad[j][i]=I(0);
 I T(lo(1),1);
 for(int j=0;j<ncell;j++){
    // t=0 at z_j (outer), t=1 at z_{j+1}; s=alpha+beta*t.
    I alpha=grid[j].v/T,beta=((j+1<ncell?grid[j+1].v:I(0))-grid[j].v)/T;
    I mass=(-beta)*T/8;
    I p[15][15];
    for(int n=0;n<=14;n++)for(int m=0;m<=14;m++)p[n][m]=I(0);
    p[0][0]=I(1);p[1][0]=alpha;p[1][1]=beta;
    for(int n=2;n<=14;n++){
      for(int m=0;m<=n;m++)p[n][m]=((2*n-1)*(alpha*p[n-1][m]+(m?beta*p[n-1][m-1]:I(0)))-(n-1)*p[n-2][m])/n;
      if(n>=4&&n%2==0){
        int a=n/2-2;I x(0),y(0);
        for(int m=0;m<=n;m++){
          I term=p[n][m]-p[2][m]*ratio[a];
          x=x+term/((m+1)*(m+2));y=y+term/(m+2);
        }
        outer[j][a]=mass*x;inner[j][a]=mass*y;
        quad[j][a]=quad[j][a]+mass*x;
        quad[j+1][a]=quad[j+1][a]+mass*y;
      }
    }
 }
}
// Solve min sum |lambda| with 6 equality constraints approximately.
// Pivoting, rounding and the number of iterations have no role in soundness.
struct Dual{int idx[6];double val[6];double sum;};
static Dual simplex(const double*b){
 double invM[6][6]={},rhs[6],cost[6],h[6],sgn[6];
 Dual out;
 for(int i=0;i<6;i++){
   sgn[i]=(b[i]<0?-1.:1.);
   out.idx[i]=NPTS+i;
   invM[i][i]=6*sgn[i];
   rhs[i]=6*fabs(b[i]);
 }
 for(int step=0;step<80;step++){
   for(int i=0;i<6;i++){
     cost[i]=0;
     for(int j=0;j<6;j++)cost[i]+=invM[j][i];
   }
   int col=-1;double score=1.000000001,sign=1;
   for(int j=0;j<NPTS+6;j++){
     double w=0;
     for(int k=0;k<6;k++)w+=cost[k]*rowsA[j][k];
     if(fabs(w)>score){score=fabs(w);sign=w>0?1:-1;col=j;}
   }
   if(col<0)break;
   int row=-1;score=1.e30;
   for(int i=0;i<6;i++){
     double w=0;
     for(int j=0;j<6;j++)w+=invM[i][j]*rowsA[col][j];
     h[i]=w*sign;
     if(h[i]>1.e-10 && rhs[i]/h[i]<score){score=rhs[i]/h[i];row=i;}
   }
   if(row<0)break;
   for(int j=0;j<6;j++)invM[row][j]/=h[row];
   rhs[row]/=h[row];
   for(int i=0;i<6;i++)if(i!=row){
     for(int j=0;j<6;j++)invM[i][j]-=h[i]*invM[row][j];
     rhs[i]-=h[i]*rhs[row];
   }
   out.idx[row]=col;sgn[row]=sign;
 }
 out.sum=0;
 for(int i=0;i<6;i++){out.val[i]=rhs[i]*sgn[i];out.sum+=fabs(rhs[i]);}
 return out;
}
static double polynomial(Z v,double rem){
 I err(rem);Z b[6];
 for(int i=0;i<6;i++)b[i]=Z(0);
 for(int j=0;j<=ncell;j++){
   const Row &r=rows[j];
   for(int i=0;i<6;i++)b[i]=b[i]+quad[j][i]*r.g;
   if(j<ncell){
     double h=grid[j].h;
     I drift=I(h)/(I(1)-I(8*h));
     err=err+r.w*(I(r.err)+drift*I((r.g-rows[j+1].g).norm()));
   }
 }
 // Find a separating line in the complex plane.
 double vx=v.r.mid(),vy=v.i.mid(),dir=atan2(vy,vx);
 double best=-1.e20,dx=0,dy=0;
 Dual chosen={};
 for(int t=-14;t<=14;t++){
    double x=cos(dir+t*.059),y=sin(dir+t*.059),rhs[6];
    for(int i=0;i<6;i++)rhs[i]=x*b[i].r.mid()+y*b[i].i.mid();
    Dual lp=simplex(rhs);
    double val=x*vx+y*vy-lp.sum*.5;
    if(val>best){best=val;chosen=lp;dx=x;dy=y;}
 }
 if(!(best>0&&isfinite(dx)&&isfinite(dy)))return -1e20;
 I bound=Z(dx,dy).norm()*(err+I(1e-26));
 for(int i=0;i<6;i++){
   double value=chosen.val[i];
   if(!isfinite(value)||fabs(value)>1000)return -1e20;
   if(chosen.idx[i]<NPTS)bound=bound+I(.5*fabs(value));
 }
 for(int j=0;j<6;j++){
   I e=dx*b[j].r+dy*b[j].i;
   for(int i=0;i<6;i++)if(chosen.idx[i]<NPTS)e=e-chosen.val[i]*basis[chosen.idx[i]][j];
   bound=bound+3*I(e.mag());
 }
 return (dx*v.r+dy*v.i-bound).l;
}


// Bound the magnitude of the linear perturbation by eight transported
// support functions. Uses only reality and |q-1|<=1/2 at this stage.
static Z coeff[MAXS+1];static double curve[MAXS],lowd[MAXS+1];
// Upper bound on a complex projected prefix for real f, from its L2 norm.
// Coefficients in the six moment-adapted basis functions are the input.
static double prefix_disk(Z *b){
 Z x(0);I den(5);
 for(int i=0;i<6;i++){
   I a=(4*i+9)*ratio[i];
   x=x+a*b[i];den=den+a*ratio[i];
 }
 Z z=recip(den)*x;
 I tr=5*(sq(z.r)+sq(z.i));
 Z diff=5*(z*z);
 for(int i=0;i<6;i++){
   Z v=b[i]-ratio[i]*z;
   tr=tr+(4*i+9)*(sq(v.r)+sq(v.i));
   diff=diff+(4*i+9)*(v*v);
 }
 return .5*upper_sqrt((.5*(tr+I(diff.norm()))).u);
}

// Re-anchor a running bound on |D(t) ell(t)| at some knots by a projection LP.
static double lpDisk(Z *b){
 const double xs[8]={1,.92388,.707107,.382683,0,-.382683,-.707107,-.92388};
 const double ys[8]={0,.382683,.707107,.92388,1,.92388,.707107,.382683};
 double top=0;
 for(int t=0;t<8;t++){
    double x=xs[t],y=ys[t],rhs[6];
    for(int i=0;i<6;i++)rhs[i]=x*b[i].r.mid()+y*b[i].i.mid();
    Dual w=simplex(rhs);
    I val(0);
    for(int i=0;i<6;i++){
       if(!(fabs(w.val[i])<1000))return 1.e20;
       if(w.idx[i]<NPTS)val=val+I(.5*fabs(w.val[i]));
    }
    for(int j=0;j<6;j++){
       I e=x*b[j].r+y*b[j].i;
       for(int i=0;i<6;i++)if(w.idx[i]<NPTS)e=e-w.val[i]*basis[w.idx[i]][j];
       val=val+3*I(e.mag());
    }
    if(!(val.u>=0 && isfinite(val.u)))return 1.e20;
    top=mx(top,val.u);
 }
 return (I(top)/I(.98)).u;
}

static double tighten(const Half& s,int n,bool uselp){
 const double xs[8]={1,.92388,.707107,.382683,0,-.382683,-.707107,-.92388};
 const double ys[8]={0,.382683,.707107,.92388,1,.92388,.707107,.382683};
 Z D(1);lowd[n]=1;coeff[n]=s.wlast;
 for(int j=n-1;j>=0;j--){
    auto &p=s.step[j];double h=grid[j].h;
    curve[j]=(h*h/8*I(p.curvature)*I(D.norm())).u;
    D=D*p.flow;coeff[j]=D*p.weight;
    double len2=(sq(D.r)+sq(D.i)).l;
    lowd[j]=len2>0 ? lo(sqrt(len2)) : 0;
 }
 double Y=s.step[0].init,E=Y;
 Z prefix[6];for(int l=0;l<6;l++)prefix[l]=Z(0);I retry(0);
 double bridge=-1;
 double acum[8]={},proj[8];
 for(int t=0;t<8;t++)proj[t]=(xs[t]*coeff[0].r+ys[t]*coeff[0].i).mag();
 for(int j=0;j<n;j++){
   const Record&p=s.step[j];double h=grid[j].h;
   I G(p.growth),A=I(Y)+I(p.forcing),den=I(1)-G-2*h*A;
   if(!(den.l>.5))return s.rem;
   I B=A/den;
   E=(p.flow.norm()*I(E)+(I(p.err)+h*sq(B))/(I(1)-G)+I(p.jump)).u;
   double maxP=0;
   for(int t=0;t<8;t++){
     double val=(xs[t]*coeff[j+1].r+ys[t]*coeff[j+1].i).mag();
     I sup=.5*(I(val)+I(proj[t]))+1.001*I(curve[j]);
     acum[t]=(I(acum[t])+h*.5*I(grid[j].N)*sup).u;
     maxP=mx(maxP,acum[t]);proj[t]=val;
   }
   int idx=j>=ncell?2*ncell-1-j:j;
   for(int l=0;l<6;l++){
      I w1=j>=ncell?inner[idx][l]:outer[idx][l];
      I w2=j>=ncell?outer[idx][l]:inner[idx][l];
      prefix[l]=prefix[l]+w1*coeff[j]+w2*coeff[j+1];
   }
   I drift=I(h)/(I(1)-I(8*h));
   retry=retry+h*.5*I(grid[j].N)*(I(curve[j])+drift*I((coeff[j]-coeff[j+1]).norm()));
   double mxlinear=(I(maxP)/I(.98)).u;
   if(grid[j].z<.9){
      double ell=(I(prefix_disk(prefix))+retry).u;
      double bump=(h*.5*I(grid[j].N)*(.5*(I(coeff[j].norm())+I(coeff[j+1].norm()))+I(curve[j]))).u;
      bridge=bridge<0 ? ell : mn((I(bridge)+I(bump)).u,ell);
      if(uselp && grid[j].z<.63 && (j+1)%(int)(1./(128*h))==0){
         double latest=(I(lpDisk(prefix))+retry).u;
         if(latest>=0 && latest<bridge)bridge=latest;
      }
      ell=bridge;
      if(ell>0&&ell<mxlinear)mxlinear=ell;
   }
   Y=p.oldY;
   if(lowd[j+1]>0 && isfinite(maxP)){
      double upper=(I(E)+I(mxlinear)/I(lowd[j+1])).u;
      if(upper>0&&upper<Y)Y=upper;
   }
 }
 return E>=0 && E<s.rem ? E : s.rem;
}

// SPDX-License-Identifier: Apache-2.0
// Signed quadratic extension to Zhang's PC-90029 verifier.
// Denis Titov, 2026. See proof.md for the bounds and credit.
// Second variation and one common quadratic support certificate.
// All parameter and rounding errors are charged independently of the choice
// of a separating direction, center, and matrix multipliers.
struct Jet { Z lin[6],quad[6][6]; double error; };
static bool jet(Half &s,int n,Jet &z,int stride) {
  Z D[MAXS+1];D[n]=Z(1);coeff[n]=s.wlast;
  for(int j=n-1;j>=0;j--){
    const Record &p=s.step[j];double h=grid[j].h;
    curve[j]=(h*h/8*I(p.curvature)*I(D[j+1].norm())).u;
    D[j]=D[j+1]*p.flow;coeff[j]=D[j]*p.weight;
  }
  Z u[6];for(int l=0;l<6;l++){
    u[l]=Z(0); for(int m=0;m<=l;m++)z.quad[l][m]=Z(0);
  }
  I defect(s.step[0].init),Y=defect,E=Y,bridge(0),retry(0),qerr=(grid[0].h/2)*I(D[0].norm())*sq(Y);
  for(int j=0;j<n;j++){
    const Record&p=s.step[j];double h=grid[j].h;
    I G(p.growth),A=Y+I(p.forcing),den=I(1)-G-2*h*A;
    if(!(den.l>.5))return false;
    I B=A/den,amp=recip(I(1)-G);
    I dmax=amp*I(D[j+1].norm());
    // F=D e^2.  Trapezoid error on a cell <= h^2/4 sup |F'|.
    I delta=h*.5*dmax*B*(I(p.err)+h*.5*I(grid[j].N)*I(p.W)+h*B*(B+I(p.P)));
    qerr=qerr+delta;
    E=p.flow.norm()*E+amp*(I(p.err)+h*sq(B))+I(p.jump); E=I(E.u);
    defect=p.flow.norm()*defect+amp*I(p.err)+I(p.jump); defect=I(defect.u);
    int idx=j>=ncell?2*ncell-1-j:j;
    for(int l=0;l<6;l++){
      I w1=j>=ncell?inner[idx][l]:outer[idx][l];
      I w2=j>=ncell?outer[idx][l]:inner[idx][l];
      u[l]=u[l]+w1*coeff[j]+w2*coeff[j+1];
    }
    I drift=I(h)/(I(1)-I(8*h));
    retry=retry+h*.5*I(grid[j].N)*(I(curve[j])+drift*I((coeff[j]-coeff[j+1]).norm()));
    I d2=sq(D[j+1].r)+sq(D[j+1].i); if(!(d2.l>0))return false;
    I dmin(lo(sqrt(d2.l)));
    I bump=h*.5*I(grid[j].N)*(.5*(I(coeff[j].norm())+I(coeff[j+1].norm()))+I(curve[j]));
    bridge=bridge+bump;
    if(grid[j].z<1.0){
       bridge=I(mn(bridge.u,(I(prefix_disk(u))+retry).u));
       if(stride && grid[j].z<.64 && (j+1)%stride==0){
         bridge=I(mn(bridge.u,(I(lpDisk(u))+retry).u));
       }
    }
    Y=I(mn(p.oldY,(E+bridge/dmin).u));
    // charge any jump in the value at the END of this cell, then treat
    // this knot as the start of the next cell.
    qerr=qerr+(h/2)*I(D[j+1].norm())*I(p.jump)*(B+Y);
    I weight((j+1==n?h:h+grid[j+1].h)/2);
    I diff=E+retry/dmin;
    qerr=qerr+weight*I(D[j+1].norm())*diff*(2*Y+diff);
    if(grid[j].z>=2){
       // Easier direct bound for the omitted proxy-square contribution.
       qerr=qerr+weight*I(D[j+1].norm())*sq(Y+diff);
    }else{
       Z r=weight*inv(D[j+1]);
       for(int l=0;l<6;l++){
         Z b=r*u[l];
         for(int m=0;m<=l;m++)z.quad[l][m]=z.quad[l][m]+b*u[m];
       }
    }
  }
  for(int l=0;l<6;l++)z.lin[l]=u[l];
  z.error=(defect+retry+qerr).u;
  return true;
}
static bool positive(I a[6][6]){
  for(int j=0;j<6;j++){
    if(!(a[j][j].l>0))return false;
    for(int i=j+1;i<6;i++){
     I b=a[i][j]/a[j][j];
     for(int l=j+1;l<=i;l++)a[i][l]=a[i][l]-b*a[l][j];
    }
  }
  return true;
}
static I dot2(double x,double y,Z v){return x*v.r+y*v.i;}
static double support(I f[6]){
 double rhs[6];for(int i=0;i<6;i++)rhs[i]=f[i].mid();
 Dual w=simplex(rhs);
 I val(0);
 for(int i=0;i<6;i++){
    if(!(fabs(w.val[i])<1000))return 1.e20;
    if(w.idx[i]<NPTS)val=val+.5*I(fabs(w.val[i]));
 }
 for(int i=0;i<6;i++){
    I a=f[i];
    for(int l=0;l<6;l++)if(w.idx[l]<NPTS)a=a-w.val[l]*basis[w.idx[l]][i];
    val=val+3*I(a.mag());
 }
 return val.u;
}
static double ref[6];
static double separate(Z v, Jet &s,Jet &t,double x,double y){
  I L[6],R[6][6];double grad[6];
  for(int i=0;i<6;i++){
    L[i]=dot2(x,y,s.lin[i]+cj(t.lin[i]));
    grad[i]=L[i].mid();
    for(int j=0;j<6;j++){
      R[i][j]=j<=i?dot2(x,y,s.quad[i][j]+cj(t.quad[i][j])):dot2(x,y,s.quad[j][i]+cj(t.quad[j][i]));
      grad[i]-=2*R[i][j].mid()*ref[j];
    }
  }
  Dual w=simplex(grad);
  I S[6][6],penalty(0);
  for(int i=0;i<6;i++)for(int j=0;j<6;j++)S[i][j]=-R[i][j];
  for(int i=0;i<6;i++)if(w.idx[i]<NPTS){
    double lam=.82*fabs(w.val[i]);
    if(!(lam<1000))return -1e20;
    penalty=penalty+I(lam);
    for(int l=0;l<6;l++)for(int m=0;m<6;m++)
      S[l][m]=S[l][m]+lam*(basis[w.idx[i]][l]*basis[w.idx[i]][m]);
  }
  for(double tau:{0.,.001,.003,.007,.015,.03,.06,.12,.24}){
    I T[6][6];
    for(int i=0;i<6;i++)for(int j=0;j<=i;j++)T[i][j]=i==j?S[i][i]+I(tau)/(9+4*i):S[i][j];
    if(!positive(T))continue;
    I f[6],cost=.25*(penalty+I(tau));
    for(int i=0;i<6;i++){
     I z=I(ref[i])*I(tau)/(9+4*i);
     for(int j=0;j<6;j++)z=z+ref[j]*S[i][j];
     cost=cost+ref[i]*z;f[i]=L[i]+2*z;
    }
    return (dot2(x,y,v)-cost-I(support(f))-Z(x,y).norm()*(I(s.error)+I(t.error))).l;
  }
  return -1e20;
}
static double signed_test(double a,double k,double da,double dk,int stride,int cut){
 attempts++;
 if(!shoot(halfs[0],a,k,da,dk,ncell-cut)||!shoot(halfs[1],-a,k,da,dk,ncell+cut))return -1e20;
 Jet s,t;
 if(!jet(halfs[0],ncell-cut,s,stride)||!jet(halfs[1],ncell+cut,t,stride))return -1e20;
 Z v=halfs[0].last+cj(halfs[1].last);
 const double first[6]={-.05582,.89993,.14666,-.30006,.36485,-.38891};
 const double second[6]={-.77610,.83246,.35012,.09650,-.00212,-.07144};
 double fraction=mn(1,mx(0,(a-.331-.15*(k-.610))/.0176));
 for(int index=0;index<6;index++)ref[index]=first[index]+fraction*(second[index]-first[index]);
 double start=0;
 double best=-1e20;
 for(int n=0;n<25;n++){
  double delta=.019*((n%2)?(n+1)/2:-n/2);
  double val=separate(v,s,t,cos(start+delta),sin(start+delta));
  if(val>best){best=val;}
  if(val>0)break;
 }
 return best;
}


static int used;
static double testAt(double a,double k,double da,double dk,int shift){
 attempts++;
 int cut=(a>.17 && a<.65)?shift*(cutcells/32):0;
 if(!shoot(halfs[0],a,k,da,dk,ncell-cut)||!shoot(halfs[1],-a,k,da,dk,ncell+cut))return -1e20;
 Z v=halfs[0].last+cj(halfs[1].last);
 double len2=(sq(v.r)+sq(v.i)).l;
 double t=len2>0 ? lo(sqrt(len2)) : 0;
 used=0;
 double cheap=(I(t)-I(halfs[0].total)-I(halfs[1].total)).l;
 if(cheap>0)return cheap;
 double rem=hi(halfs[0].rem+halfs[1].rem);
 if(shift==18 && !(rem<t+1.e-8))return -1e20;
 backward(cut);
 used=1;
 double cert=choose(v,rem,0);if(cert>0)return cert;
 used=2;
 if(a>.21 && a<.47 && k>.39){
    used=3;
    if(shift!=18 && da<=.002 && a>.25 && a<.41){
      rem=hi(tighten(halfs[0],ncell-cut,false)+tighten(halfs[1],ncell+cut,false));
      double first=polynomial(v,rem);
      if(first>0 || da>.00055 || first<-.09)return first;
      rem=hi(tighten(halfs[0],ncell-cut,true)+tighten(halfs[1],ncell+cut,true));
    }
    return polynomial(v,rem);
 }
 return choose(v,rem,6);
}
static double test(double a,double k,double da,double dk){
 if(da<=.00055 && a>.275 && a<.385 && k>.47 && k<.76) return testAt(a,k,da,dk,32);
 double margin=testAt(a,k,da,dk,18);
 if(margin>0 || da>.002 || a<=.25 || a>=.41 || k<=.39)return margin;
 return testAt(a,k,da,dk,32);
}
static long long count[5]={0,0,0,0};
static int deepest=0;static double least=1.e20;static uint64_t cover=0;
static bool visit(double a,double k,double da,double dk,int level,int limit){
 double score;
 if(level>=5 && a>.275 && a<.385 && k>.47 && k<.76){
    score=signed_test(a,k,da,dk,0,cutcells);
    if(!(score>0) && level>=7 && score>-.022) score=signed_test(a,k,da,dk,cutcells/16,cutcells);
    if(!(score>0) && level>=9) score=signed_test(a,k,da,dk,cutcells/32,cutcells);
    if(!(score>0) && (level>=7 || a>.35 || k>.70)) score=testAt(a,k,da,dk,32);
    else used=4;
 }else score=test(a,k,da,dk);
 if(score>0 && isfinite(score)){
   count[used]++;if(score<least)least=score;
   if(level>deepest)deepest=level;
   cover+=((uint64_t)1<<(2*(limit-level)));return true;
 }
 if(level==limit){
  printf("unresolved a=%.12g k=%.12g da=%.5g dk=%.5g margin=%.6g\n",a,k,da,dk,score);return false;
 }
 for(int i=-1;i<=1;i+=2)for(int j=-1;j<=1;j+=2)
   if(!visit(a+i*da/2,k+j*dk/2,da/2,dk/2,level+1,limit))return false;
 return true;
}
int main(int argc,char**argv){

 if(fegetround()!=FE_TONEAREST || DBL_MAX_EXP!=1024 || DBL_MIN_EXP!=-1021)abort();
 if(argc!=4)return 2;
 const int s=atoi(argv[1]),lev=atoi(argv[2]),start=atoi(argv[3]),stop=start+1,limit=10;
 if(lev<1 || lev>3 || s<7400 || s>7600 || start<1 || start>12)return 2;
 target=I(s)/100000;mesh(lev);polynomials();
 printf("sigma=%d/100000 h_level=%d steps=%d blocks=[%d,%d) limit=%d\n",s,lev,ncell,start,stop,limit);
 for(int b=start;b<stop;b++){
   for(int i=0;i<32;i++){
     if(!visit((2*i+1)/64.,(2*b+1)/32.,1./64,1./32,0,limit))return 1;
   }
   printf("block %d passed, cumulative leaves %lld, depth %d, minimum %.8g\n",b,count[0]+count[1]+count[2]+count[3]+count[4],deepest,least);fflush(stdout);
 }
 if(cover!=((uint64_t)(stop-start)*32<<(2*limit)))return 1;
 printf("VERIFIED blocks=[%d,%d) leaves=%lld direct=%lld dual=%lld rotated=%lld polynomial=%lld quadratic=%lld attempts=%llu steps=%llu minimum=%.12g\n",
 start,stop,count[0]+count[1]+count[2]+count[3]+count[4],count[0],count[1],count[2],count[3],count[4],attempts,steps,least);
 return 0;
}
