#include <cstdio>
#include <cassert>
#include <cmath>
#include <algorithm>
#include <vector>
#include <array>
using namespace std;
const int N=13,F=1700;
struct Row{double V[N],u[N],K,L,phi,W;};
struct Sample{double dot,rest,offset,B;};
int main(int argc,char**argv){
  int J=atoi(argv[1]),H=atoi(argv[2]);
  assert(J==160&&H==20);
  assert(J>=80&&J<=800&&H>=10&&H<=80);
  vector<Row> tab(48*J+1);
  FILE* fp=fopen("htab.bin","rb"); assert(fp);
  assert(fread(tab.data(),sizeof(Row),tab.size(),fp)==tab.size());
  Row* R=tab.data()+20*J;
  double c[81],s[81],gn;
  for(int h=0;h<=H;h++){assert(fread(c+h,8,1,fp)==1);assert(fread(s+h,8,1,fp)==1);}
  assert(fread(&gn,8,1,fp)==1);
  vector<double> ef(8*J); assert(fread(ef.data(),8,8*J,fp)==8*J);fclose(fp);
  double M[F]; M[0]=.0625;for(int i=1;i<F;i++)M[i]=M[i-1]*1.125;
  double step=1./J, all=0;
  vector<Sample> S(40*J);
  for(int t=0;t<8*J;t++){
    auto u=R[t].u;
    for(int i=0;i<40*J;i++){
      int q=i/2,dir=i%2 ? 1:-1;
      auto &r=R[t+(dir==1?q+1:-q)];
      double d=0;
      for(int p=0;p<N;p++)d+=r.V[p]*u[p];
      double rest=sqrt(max(0.,(1+1e-10)*r.K-d*d));
      S[i]={-dir*d*r.phi,rest*r.phi,r.L+1e-9*r.phi*sqrt(r.K),r.W};
    }
    double best=0; int bh=0,bm=0;
    for(int h=0;h<=H;h++){
      double A[F]={},B[F]={},an[2],bn[2];
      for(int i=0;i<40*J;i++){
        int l=i/2;
        auto z=S[i];
        double a=(z.offset+c[h]*z.dot+s[h]*z.rest)*(1+1e-8),b=z.B*(1-1e-8);
        if(l==0){an[i]=max(0.,a);bn[i]=b;continue;}
        if(a<=0.)continue;
        double b0=b*(l*step);
        auto hi=upper_bound(M,M+F,a/b0*(1+1e-10))-M;
        if(hi<=0)continue;
        assert(hi<F);
        A[hi-1]+=a;B[hi-1]+=b0;
        b0=b*((l+1)*step);
        auto lo=hi;
        while(lo>0&&M[lo-1]>a/b0*(1+1e-10))--lo;
        if(lo>0){A[lo-1]+=a;B[lo-1]+=b0;}
      }
      double pos=0,neg=0;
      for(int j=F-1;j>=0;j--){
        pos+=A[j];neg+=B[j];
        double m=M[j];
        double v=2*step*m*max(0.,pos*(1+1e-9)-m*neg*(1-1e-9));
        for(int i=0;i<2;i++){
          double x=min(step,an[i]/(m*bn[i]));
          v+=4*m*x*(an[i]-.5*m*bn[i]*x);
        }
        if(j==F-1)for(int i=0;i<2;i++)assert(an[i]<m*bn[i]*step*.9999);
        if(v>best){best=v;bh=h;bm=j;}
      }
    }
    double x=t*step;
    double f=min(4.95,max(2.4,1.70+1.045*x));
    double result=best*ef[t]*(1.000001)*289./288./gn+1e-8;
    all=max(all,result/f);
    printf("%.6f %.8f %.8f %.8f %d %d\n",x,result,f,result/f,bh,bm);
  }
  assert(all<.9992);
  printf("worst %.10f\n",all);
}
