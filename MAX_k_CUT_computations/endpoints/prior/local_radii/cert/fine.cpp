// Each argument denotes the rational decimal shown in the accompanying proof.
#include <cstdio>
#include <cmath>
#include <cassert>
#include <algorithm>
using namespace std;
constexpr int H=400;
constexpr double eps=1e-10,F=.398943,H5=.000001487;
struct Coef{
 double s[3]={};
 double val(double z) const{
  return max(0.,(s[0]-2*z*s[1])+z*(z*s[2]))+1e-9;
 }
 void add(double a,double x){s[0]+=a;s[1]+=a*x;s[2]+=a*(x*x);}
};
struct Cell{
 double l,u,h,L; double A=0,B=0,C=0;
};
static Cell r[1000];
static double Z[800][400],R[400],W[800],P[400];
double sq(double x){return x*x;}
double psi(double y,double q){return y>2*q?y*y/(4*q):max(0.,y-q);}
double third(int m,double z){
 if(m==3) return 3*sq(z)*z-1.5*z;
 return z-1./(m*z);
}
int main(){
 int k,I;
 double N,c,lambda,beta,tau,l,h,q;
 assert(scanf("%d%d%lf%lf%lf%lf%lf%lf%lf%lf",&k,&I,&N,&c,&lambda,&beta,&tau,&l,&h,&q)==10);
 assert(k>=5&&k<=15&&I>=16&&I<=400&&N>=.005&&N<=.15&&c>=.01&&c<=.55&&lambda>=0&&lambda<=.4&&beta>=0&&beta<=.16&&tau>=0&&tau<=1.2&&l>=.5&&l<=1.5&&h>=.5&&h<=1.5&&q>=.03&&q<=.30);
 assert(getchar()=='\n');
 assert(fread(W,sizeof(double),800,stdin)==800);
 assert(fread(R,sizeof(double),400,stdin)==400);
 assert(fread(P,sizeof(double),400,stdin)==400);
 assert(fread(Z,sizeof(double),320000,stdin)==320000);
 double n=k-1,m=k-2,ta=sqrt((m-1)/(2*n)),tw=sqrt((m-2)/m);
 double tp=-l/sqrt(2.),td=sqrt(2*k/m)*l;
 double k0=k==5?.70:k==6?.78:k==7?.83:.86;
 double mu=sqrt(2.)-q*sqrt(2*(n-1)/n)-eps;
 double beA=0,beB=0;
 for(int i=0;i<2*I;i++){
  auto &v=r[i];v.l=double(i-I)/I;v.u=double(i-I+1)/I;
  v.h=max(0.,max(v.l,-v.u));v.L=sqrt(max(0.,1-v.h*v.h))+eps;
 }
 for(int i=0;i<800;i++){
  double w=(i-300)/100.,t=w+.01;
  double A0=h-(lambda+4*beta/m)*t,A1=h-(lambda+4*beta/m)*w;
  double A2=sq(max(abs(A0),abs(A1)));
  double a0=ta*(h+(2*beta+2*lambda/m)*w),a1=ta*(h+(2*beta+2*lambda/m)*t);
  double dp=sq(td*max(abs(w-tau),abs(t-tau)))+eps;
  double dd=2*k/m*max(w*w,t*t)+eps;
  for(int j=0;j<400;j++){
   double M=W[i]*R[j],b=(1-c)*Z[i][j]-eps;
   assert(b>.002&&b<1);
   double y=j/50.,s=y+.02;
   double hw=sqrt(max(sq(a0+tp),sq(a1+tp))+2*sq(tw*lambda*s/2));
   double e=sq(beta*s*s)*(m-2)/m;
   double xu=sqrt(s*s*A2+2*beta*sqrt(A2)*s*s*s+e+dp)+eps;
   double x0=sqrt(s*s+dd)+eps;
   Coef Pa[401]={},Pb[401]={};double v[401]={};
   double Ainit=0;
   for(int z=0;z<H;z++){
    Pa[z+1]=Pa[z];Pb[z+1]=Pb[z];
    double T=max(0.,sqrt(2.)*(y*(z/400.)-k*t/m)-eps);
    double a=min(T,1.6),aa=a*a;
    v[z+1]=max(0.,a*(1-aa*(1./6-aa*(1./40-aa/336.)))-eps);
    assert(v[z+1]>=v[z]);
    if(P[z]==0) continue;
    double g=third(int(m),(z+1)/400.);
    double zz=A0<0?max(-A0,A1*g):max(A0*g,A1*g);
    double pv=s*s*A2+2*beta*max(zz*y*y*y,zz*s*s*s)+e+eps;
    assert(pv>=0);
    Pa[z+1].add(P[z]*pv/(m-1),v[z+1]);
    Pb[z+1].add(P[z]*dp,v[z+1]);
    Ainit+=P[z]*sq(max(0.,1-mu*T/(q*x0)+eps));
   }
   beA+=M*F/mu*(Ainit+eps)*s*s/(m-1);
   beB+=M*F/mu*(Ainit+eps)*dd;
   for(int z=0;z<2*I;z++){
    auto &g=r[z];
    double U=max(0.,max(max((a0-tp)*g.l,(a0-tp)*g.u),max((a1-tp)*g.l,(a1-tp)*g.u))+hw*g.L+eps);
    double Y=N*U/b+eps,chi=1-min(Y,k0);
    double D=b*chi-eps;
    double fac=F/D;
    double L=max(0.,D/(N*xu*g.L)*(1-eps)-eps);
    int h=H;
    if(L*v[H]>=1){
     int low=0;
     while(low+1<h){
      int o=(low+h)/2;
      if(L*v[o]<1)low=o;else h=o;
     }
     h=low;
    }
    g.A+=M*fac*Pa[h].val(L);
    g.B+=M*fac*Pb[h].val(L);
    // h_a(2.5)>=.92. phi(2.5)<.01753. H_a(5)>=3.
    double m0=F*psi(Y,k0)+F*psi(Y,.92)+.01753*psi(Y,k0);
    double tail=.25*(Y*Y+Y*Y/k0)*5.2*H5/3;
    g.C+=M*(2*(b+2*eps)/(N*N))*(m0+tail+1e-12);
   }
  }
 }
 printf("%.12f %.12f\n",beA+1e-8,beB+1e-8);
 for(int z=0;z<2*I;z++){
   auto &g=r[z];
   printf("%.12f %.12f %.12f\n",g.A+1e-8,g.B+1e-8,g.C+1e-8);
 }
}
