#include <cstdio>
#include <cassert>
#include <cstdlib>
#include <cstdint>
#include <cmath>
#include <algorithm>
#include <limits>
#ifdef NDEBUG
#error "The verifier needs assertions enabled."
#endif
using namespace std;
static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits == 53);
static_assert(K==8 || K==9);
constexpr int k=K,n=k-1,N=n-1,R=2*k+39; constexpr double p=double(k)/n, U=6.13, M=5.62, eps=1.e-8;
const double s=sqrt(p);
struct Cub {double val,du,dv,hi;};
Cub avg(double a,double b,double c,double d,double u,double v,double rad){
  double qu=(u*u+u*v+v*v)/3,cu=(u+v)*(u*u+v*v)/4;
  auto der=[&](double y,double z){return b*.5+c*(2*y+z)/3+d*(3*y*y+2*y*z+z*z)/4;};
  double val=a+b*(u+v)/2+c*qu+d*cu;
  return {val,der(u,v),der(v,u),val+rad*(abs(der(u,v))+abs(der(v,u)))};
}
double B(double y){return (1+y*(.14+y*.02))/s;}
double gcap(double r,double b,double x){
  double y=max(0.,r*s-x),z=max(0.,b*s-x);
  if(y==0||z>0||r-b<1.e-4)return (k==9?1.785849:1.632791)*s*(y+z);
  return (k==9?1.785849:1.632791)*y*y/(r-b);
}
template<size_t rows>
void read_rows(const char *path,double (&data)[rows][11]){
  FILE *file=fopen(path,"r");
  assert(file);
  for(auto &row:data)for(double &v:row)assert(fscanf(file,"%lf",&v)==1 && isfinite(v));
  fclose(file);
}
int main(int argc,char**argv){
  assert(argc==6);
  double fit[10][11], rad[8][11], winner[14][11];
  read_rows(k==9?"fit9.txt":"fit8.txt",fit);
  read_rows(k==9?"radius9.txt":"radius8.txt",rad);
  read_rows(k==9?"winner9.txt":"winner8.txt",winner);
  int J=atoi(argv[1]),Q=atoi(argv[2]);
  double x=atof(argv[3]),L=atof(argv[4]),ell=atof(argv[5]);
  assert(20<=J && J<=300 && 4<=Q && Q<=50 && R*Q<=3000);
  FILE *f=fopen(k==9?"e9.bin":"e8.bin","wb"); assert(f);
  double total=0, m0[100];
  FILE* mass=fopen(k==9?"p9.txt":"p8.txt","r"); assert(mass);
  for(double &v:m0)assert(fscanf(mass,"%lf",&v)==1 && 0<=v && v<=1);
  fclose(mass);
  static double tb[3000][100], tk[3000][100], tu[3000][100];
  for(int i=0;i*100<562*J;i++){
    double l=double(i)/J,r=double(i+1)/J,u=(l+r)/2;
    double best[3000]={};
    int slots[3000];
    for(int t=0;t<R*Q;t++){
       slots[t]=-1;
       for(int j=7;j>=0;j--)if(r/n+sqrt((t+1.)/Q*N/n)<rad[j][1]-eps)slots[t]=j;
    }
    for(int t=0;t<R*Q;t++)for(int g=0;g<100;g++){
       double w=sqrt(double(t)/Q)*g/100-r/n;
       tb[t][g]=0.; tu[t][g]=sqrt(double(t+1)/Q)*(g+1)/100-l/n;
       tk[t][g]=w>r+eps?-1.:max(0.,r-w)*B((w+r/n)/s);
    }
    for(int j=-J*6-1-(13*J/100);j<=i;j++){
      double a=double(j)/J,b=double(j+1)/J,v=(a+b)/2;
      if(a+l>8.24+eps||b< -n*r-eps)continue;
      auto row=fit[0];
      for(auto &T:fit)if(l>=T[1]+eps&&(T[2]==0||a>=T[2]+eps))row=T;
      Cub H0=avg(row[3],row[4],row[5],row[6],u,v,.5/J);
      Cub H1=avg(row[7],row[8],row[9],row[10],u,v,.5/J);
      Cub h[8][2];
      for (int b0=0;b0<8;b0++)for(int j0=0;j0<2;j0++){
         auto co=rad[b0]+3+4*j0;
         h[b0][j0]=avg(co[0],co[1],co[2],co[3],u,v,.5/J);
      }
      const double *win=nullptr;
      for(auto &C:winner)if(l>C[1]+eps)win=C;
      Cub W0{},W1{};double qqw=0.;
      if(win){
         W0=avg(win[3],win[4],win[5],win[6],u,v,.5/J);
         W1=avg(win[7],win[8],win[9],win[10],u,v,.5/J);
         qqw=win[1]*win[1];
      }
      double base=row[1]*row[1]+row[2]*row[2];
      double e1=B((r+b/n)/s);
      double e2=max(B((a+l/n)/s),B((b+r/n)/s));
      double v2=max(a*a,b*b),q0=r*r+v2+max((l+a)*(l+a),(r+b)*(r+b))/N;
      double cap=gcap(r,b,x);
      double cr=(u+v/n)/s, cw=(v+u/n)/s, er=B(cr),ew=B(cw),
         dr=(.14+.04*cr)/p,dw=(.14+.04*cw)/p;
      double pe=.5/J,pi=pe*pe, C=(k==9?1.785849:1.632791);
      double pu=max(0.,s*u-x),pv=max(0.,s*v-x);
      double Dmin=(1-.14*s*r-(.14-.02*s*r)*(.14-.02*s*r)/.06)/s;
      // q'=Remainder radius independent of X_w.
      for(int t=0;t<R*Q;t++){
        double ql=l*l*p+double(t)/Q, qr=r*r*p+double(t+1)/Q;
        if(ql>R+eps)break;
        if(qr<base-eps||qr+eps<l*l+min(a*a,b*b)-1./(J*J))continue;
        double m=max(max(a,-r/n),sqrt(max(0.,(ql-q0-eps)/(N*(N-1))))-(r+b)/N);
        if(m>r+eps)continue;
        Cub h0=H0,h1=H1;double qq=base,mid=(ql+qr)*.5;
        auto improve=[&](Cub a0,Cub a1,double b){
           if(a0.hi+(a1.hi-a0.hi)*(mid-b)/(R-b)<h0.hi+(h1.hi-h0.hi)*(mid-qq)/(R-qq)){
              h0=a0;h1=a1;qq=b;
           }
        };
        int hslot=slots[t];
        if(hslot>=0){
           improve(h[hslot][0],h[hslot][1],0);
           if(win && hslot<=5)improve(W0,W1,qqw);
        }
        double V=max(0.,r-m)*B((m+r/n)/s);
        auto price=[&](double q){
          double z=h0.hi+(h1.hi-h0.hi)*(q-qq)/(R-qq)+cap+e1*(ell+.012*((k+4)-q+p*v2))-L;
          double aw=ell+.012*((k+4)-q+p*r*r);
          double hi=r-a,lo=max(0.,l-b);
          auto gap=[&](double w){return w>=0?hi*w:lo*w;};
          double z0=gap(z),z1=min(gap(z+e2*aw),z0+V*aw)+eps;
          if(z1<=0)return;
          double mix=(q-qq)/(R-qq);
          double A=ell+.012*((k+4)-q+p*v*v),F=ell+.012*((k+4)-q+p*u*u);
          double zz=h0.val+(h1.val-h0.val)*mix+A*er+F*ew-L;
          double du=h0.du+(h1.du-h0.du)*mix+A*dr+F*dw/n+.024*p*u*ew;
          double dv=h0.dv+(h1.dv-h0.dv)*mix+A*dr/n+F*dw+.024*p*v*er;
          double center=zz*(u-v)+C*(pu*pu-pv*pv);
          double slope=abs(zz+(u-v)*du+2*C*s*pu)+abs(-zz+(u-v)*dv-2*C*s*pv);
          double rem=2*(abs(du)+abs(dv))+.6*hi+C*p;
          double tight=center+pe*slope+pi*rem+eps;
          double drop=Dmin*(ell+.012*((k+4)-q+p*l*l));
          z1=min(z1,tight-max(0.,m-b)*drop);
          if(z1<=0)return;
          double mag=sqrt(double(t)/Q)/100;
          for(int g=0;g<100&&tk[t][g]>=0;g++){
            double vx=min(z1,z0+tk[t][g]*aw+eps);
            vx=min(vx,tight-max(0.,mag*g-r/n-b)*drop);
            if(vx<=0)break;
            if(a<=tu[t][g]+eps)tb[t][g]=max(tb[t][g],vx);
          }
        };
        price(max(ql,qq));price(min(double(R),qr));
        
      }
    }
    for(int t=0;t<R*Q;t++){
      double z=t/double(Q); for(int g=0;g<100;g++)best[t]+=tb[t][g]*m0[g];
      total+=k*exp(-u*u*p/2)*s/sqrt(2*M_PI)/J*exp(-z/2)*pow(z,N*.5-1)/(k==9?37.599424:16.)/Q*best[t];
      int64_t v=ceil((1+1e-10)*best[t]*1e10);
      assert(v>=0&&v<10000LL*10000000000LL);
      assert(fwrite(&v,8,1,f)==1);
    }
  }
  assert(fclose(f)==0);
  printf("%d %d %.5f %.5f %.9f\n",J,Q,x,L,total);
}
