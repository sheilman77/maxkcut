#include <cstdio>
#include <cstdlib>
#include <cassert>
#include <cmath>
#include <algorithm>
#include <array>
#include <vector>
#include <ctime>
using namespace std;
constexpr double eps=1e-10;
double gg[800][400],wm[800],rm[400],F[963][121];
struct Tab{double b,ph,cf;};
Tab t[28001];
struct Gate{double y,R,s,sum=0,a=0,b=0;};
struct Angle{double z0,z1,zc,zm,g0,g1,weight;};
struct Pair{double c,w;};
inline double sq(double x){return x*x;}
template<typename T>void read(FILE*f,T&r){
 assert(fread(&r,sizeof(T),1,f)==1);
}
inline Tab val(double x){
 if(x>=7.) return {0,0,1};
 int j=int(x*4000);
 assert(j>=0&&j<=28000);
 double z=x-.00025*j;
 double d=t[j].ph*z*(1.-.5*.00025*j*z);
 return {0,t[j].ph*(1-.00025*j*z+.5*sq(z)*(sq(.00025*j)-1)),t[j].cf+d};
}
inline Pair block(double C, double L,double s,int j){
 double a=abs(C);
 if(C>=0&&L+eps<=.00025*j*a)return {0,0};
 auto &v=t[j];
 double e=v.ph*max(0.,-2*C);
 if(L<1e-9)return {e+.5*L,0};
 if(L+eps<a*(v.b-2e-8)){
   double y=L/a;
   Tab u=val(y);
   double x=(u.cf-v.cf)*L-(v.ph-u.ph)*a;
   return {e,max(0.,x)/(L*L)};
 }
 double x=max(s,a*(v.b+2e-8));
 assert(x>.2*L&&x<80);
 double y=x/max(1e-30,a);
 Tab u=val(y);
 double w=.5*(u.cf-v.cf);
 return {e+max(0.,x*w-(v.ph-u.ph)*a),max(0.,w)/x};
}
inline int im(double x){return max(0,min(961,481+int(floor((x-eps)*40))));}
int main(int argc,char**argv){
 FILE *a=fopen("normal.bin","rb");read(a,t);fclose(a);
 a=fopen("scores.bin","rb");read(a,F);fclose(a);
 int Ny,Ns,Na,mode,base,step;
 assert(argc==2);
 int labels=atoi(argv[1]);
 assert(labels>=6&&labels<=9);
 double K=labels,m=K-2,n=K-1,ta=sqrt((m-1)/(2*n)),tw=sqrt((m-2)/m);
 double high[]={.2871,.2117,.1705,.1446};
 double retained=1-high[labels-6];
 for(int j=0;j<=120;j++){
    double v=sq(j*.05)/(6*K*m);
    F[0][j]=v-.90*v*v+(9./14)*v*v*v+eps;
    for(int l=1;l<963;l++)F[l][j]=F[l][j]*sq(4/n)+eps;
 }
 double shape,N,lam,beta,tau,l,h,z,rate;
 while(scanf("%d%d%d%d%d%d%lf%lf%lf%lf%lf%lf%lf%lf%lf",&Ny,&Ns,&Na,&mode,&base,&step,&shape,&N,&lam,&beta,&tau,&l,&h,&z,&rate)==15){
 assert(getchar()=='\n');
 assert(step>=1);assert(Ny>=16&&Ns>=6&&Na>=4&&Ny<=100&&Ns<=60&&Na<=100);
 assert(base>=24&&base<=72&&mode>=0&&mode<=1);
 assert(.5<=shape&&shape<=.85&&N>=.02&&N<=.40&&lam>=0&&lam<=.55&&beta>=0&&beta<=.2);
 assert(tau>=0&&tau<=1.4&&l>=.3&&l<=2.5&&h>=.3&&h<=2.5&&z>=-.16&&z<=.5&&rate>=.2&&rate<=.5);
 read(stdin,gg);read(stdin,wm);read(stdin,rm);
 vector<Gate>d;
 for(int i=0;i<=Ny;i++)for(int j=0;j<=Ns;j++){
   Gate r;read(stdin,r.y);read(stdin,r.R);read(stdin,r.s);
   d.push_back(r);
 }
 vector<Angle>ang(Na);for(auto &x:ang)read(stdin,x);
 double aux=sqrt(1-shape*shape),tp=-l/sqrt(2.),td=sqrt(2*K/m);
 size_t c=0;double psum=0;
 int bound[6]={base,base+5,base+10,base+16,base+32,120};
 for(int i=0;i<680;i+=step){
  double w=(i-300)*.01,t1=w+.01;
  double wc=w+.00510,w1=w,w2=t1;
  double dp=sq(td*max(abs(l*w1-tau),abs(l*w2-tau)))+eps;
  double A0=h-(lam+4*beta/m)*w2,A1=h-(lam+4*beta/m)*w1;
  double a0=ta*(h+(2*beta+2*lam/m)*w1),a1=ta*(h+(2*beta+2*lam/m)*w2);
  double B0=sqrt(2.)*(shape*a0-aux*tp),B1=sqrt(2.)*(shape*a1-aux*tp);
  double proj=sqrt(2.)*max(abs(aux*a0+shape*tp),abs(aux*a1+shape*tp))+eps;
  for(int j=0;j<380;j+=step){
   double b=j*.02,s=b+.02,bc=b+.00970;
   double b0=b,b1=s;
   double G=gg[i][j];
   assert(G>0&&G<1);
   double res=sqrt(proj*proj+sq(lam*b1*tw)/2.)+eps;
   double cap=min(1.,.5*(1+(proj+2*eps)/res)+eps);
   for(auto [z0,z1,zc,zm,g0,g1,weight]:ang){
    double X=b0*z0-w2*K/m,Y=b0*zm+w1*K/m;
    double T0=max(0.,sqrt(2.)*X-eps),T1=max(0.,sqrt(2.)*(b1*z1-w1*K/m)+eps);
    if(T0>=6)continue;
    double Tbar=max(0.,sqrt(2.)*(bc*zc-wc*K/m)-eps);
    int j0=int(T0*4000),j1=int(T1*4000)+1;
    assert(j1<28001);
    double v=clamp((.00025*j1-Tbar)/(.00025*(j1-j0))+eps,0.,1.);
    double eT=.100*sq(.00025*(j1-j0));
    double gf;
    double tail[5],pr[5];
    if(!mode){
      gf=retained*G*(1-F[0][base]);
      for(int k=0;k<5;k++)tail[k]=max(0.,gf-retained*G*(1-F[0][bound[k+1]]))+eps;
    }else{
      double q=0;
      const double* xx=F[1+im(2.6201618703718204*X)], *yy=F[1+im(2.6201618703718204*Y)];
      for(int k=0;k<=base;k++)q=max(q,xx[k]+yy[k]+G*F[0][k]);
      gf=G-q-.00006;
      for(int j=0;j<5;j++){
        double u=q;
        for(int k=bound[j];k<=bound[j+1];k++)u=max(u,xx[k]+yy[k]+G*F[0][k]);
        tail[j]=u-q+eps;
      }
    }
    for(int k=0;k<5;k++)pr[k]=max(0.,t[max(j0,200*bound[k])].ph-t[200*bound[k+1]].ph+eps)*tail[k];
    gf+=z*sqrt(2.)-eps;
    double C=max({A0*g0,A1*g0,A0*g1,A1*g1});
    double pv=max(sq(A0),sq(A1))*b1*b1+2*beta*max(C*b1*b1*b1,C*b0*b0*b0)+sq(beta*b1*b1)*(m-2)/m+eps;
    assert(pv>=0);
    double L=N*sqrt(pv+dp)+eps,S=N*sqrt((pv/(m-1)+dp)*rate);
    double P=wm[i]*rm[j]*weight*(step*step);
    c++;psum+=P;
    double maxtail=max({tail[0],tail[1],tail[2],tail[3],tail[4]});
    for(auto &r:d){
     double U=max(r.y*B0,r.y*B1),C1=gf-N*(U+r.R*res)-eps,C2=gf-N*(U-r.R*res)-eps;
     double V=L*r.s+eps;
     if(C1>=maxtail&&V+eps<=(C1-maxtail)*T0)continue;
     double add=0;
     if(V+eps>(C1-maxtail)*.05*base)for(int k=0;k<5;k++){
        if(V+eps>(C1-tail[k])*.05*bound[k])add+=pr[k]*(C1>tail[k]?1.:2.);
     }
     if(V+eps<=C1*T0){r.sum+=P*add;continue;}
     auto pairat=[&](int j){
       auto v1=block(C1,V,max(S*r.s*1.15,.25*V),j),v2=block(C2,V,max(S*r.s*.7,.25*V),j);
       return Pair{v2.c+cap*max(0.,v1.c-v2.c),max(v1.w,v2.w)};
     };
     auto p0=pairat(j0),p1=pairat(j1);
     double cc=(1-v)*p1.c+v*p0.c;
     double ww=(1-v)*p1.w+v*p0.w;
     r.sum+=P*(add+cc+eT*max(0.,-C1));
     r.a+=P*ww*pv*2/(m-1);
     r.b+=P*ww*dp*2;
    }
   }
  }
 }
 for(auto &r:d)printf("%.13g %.13g %.13g %.13g %.13g %.13g\n",r.y,r.R,r.s,r.sum*2/(N*N),r.a,r.b);
 printf("END\n");fflush(stdout);
 fprintf(stderr,"Count %zu Prob %.9f\n",c,psum);
 }
}
