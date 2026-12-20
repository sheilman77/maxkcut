#include <cstdio>
#include <cassert>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <algorithm>
using namespace std;
constexpr double p=10./9, U=6.13, M=5.62, eps=1.e-8;
const double s=sqrt(p);
double avg(double a,double b,double c,double d,double u,double v,double rad){
  double qu=(u*u+u*v+v*v)/3,cu=(u+v)*(u*u+v*v)/4;
  auto der=[&](double y,double z){return b*.5+c*(2*y+z)/3+d*(3*y*y+2*y*z+z*z)/4;};
  return a+b*(u+v)/2+c*qu+d*cu+rad*(abs(der(u,v))+abs(der(v,u)));
}
double B(double y){return (1+y*(.14+y*.02))/s;}
double gcap(double r,double b,double x){
  double y=max(0.,r*s-x),z=max(0.,b*s-x);
  if(y==0||z>0||r-b<1.e-4)return 1.926117*s*(y+z);
  return 1.926117*y*y/(r-b);
}
int main(int argc,char**argv){
  assert(argc==5);
  int J=atoi(argv[1]),Q=atoi(argv[2]);
  double x=atof(argv[3]),L=atof(argv[4]);
  assert(J>=20&&J<=300&&Q>=4&&Q<=50);
  FILE *f=fopen("excess.bin","wb");
  double total=0;
  for(int i=0;i*100<562*J;i++){
    double l=double(i)/J,r=double(i+1)/J,u=(l+r)/2;
    double best[3000]={};
    for(int j=-J*6-1-(13*J/100);j<=i;j++){
      double a=double(j)/J,b=double(j+1)/J,v=(a+b)/2;
      if(a+l>8.24+eps||b< -9*r-eps)continue;
      double h0=avg(.04654,.024371,-.234022,.003437,u,v,.5/J);
      double h1=avg(2.23712,-.248323,-.225908,.003667,u,v,.5/J);
      double e1=B((r+b/9)/s);
      double e2=max(B((a+l/9)/s),B((b+r/9)/s));
      double v2=max(a*a,b*b),q0=r*r+v2+max((l+a)*(l+a),(r+b)*(r+b))/8;
      double cap=gcap(r,b,x);
      // q'=Remainder radius independent of X_w.
      for(int t=0;t<59*Q;t++){
        double ql=l*l*p+double(t)/Q, qr=r*r*p+double(t+1)/Q;
        if(ql>59+eps)break;
        if(qr+eps<l*l+min(a*a,b*b)-1./(J*J))continue;
        double m=max(max(a,-r/9),sqrt(max(0.,(ql-q0-eps)/56))-(r+b)/8);
        if(m>r+eps)continue;
        double V=max(0.,r-m)*B((m+r/9)/s);
        auto price=[&](double q){
          double z=h0+(h1-h0)*q/59+cap+e1*(.715+.012*(14-q+p*v2))-L;
          double aw=.715+.012*(14-q+p*r*r);
          double hi=r-a,lo=max(0.,l-b);
          auto gap=[&](double w){return w>=0?hi*w:lo*w;};
          return min(gap(z+e2*aw),gap(z)+V*aw);
        };
        double z=max(price(ql),price(min(59.+eps,qr)))+eps;
        best[t]=max(best[t],z);
      }
    }
    for(int t=0;t<59*Q;t++){
      double z=t/double(Q);
      total+=10*exp(-u*u*p/2)*s/sqrt(2*M_PI)/J*exp(-z/2)*pow(z,3)/96/Q*best[t];
      int64_t v=ceil(best[t]*1e10);
      assert(v>=0&&v<10000LL*10000000000LL);
      assert(fwrite(&v,8,1,f)==1);
    }
  }
  fclose(f);
  printf("%d %d %.5f %.5f %.9f\n",J,Q,x,L,total);
}
