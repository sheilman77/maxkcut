// Directed upper computation for a two-dimensional minimization.
#pragma STDC FENV_ACCESS ON
#include <algorithm>
#include <cassert>
#include <cfenv>
#include <cmath>
#include <iostream>
#include <iomanip>
#include <limits>
#include <vector>
#ifdef NDEBUG
#error assertions required
#endif
using namespace std;
static_assert(numeric_limits<double>::is_iec559);
struct Point { double norm,da,db,m,a,b,c,d; };
struct Row {double D,E; vector<double>K;};
constexpr double dg=0x1p-48,dr=0x1p-52;
double read(double scale) {
    long long v=0;cin>>v;
    assert(cin&&v>-(1LL<<52)&&v<(1LL<<52));
    return double(v)*scale;
}
double mx(double t,double v){
    return t*(t>=0?v+dg:v);
}
int main(){
    assert(fesetround(FE_UPWARD)==0);
    volatile double a=1.,b=0x1p-54;
    assert(a+b>1.&&-a+b>-1.);
    int s,J,H;cin>>s>>J>>H;
    assert(cin&&s>0&&H>0&&s%H==0&&s<=256&&J>=2&&J<=15);
    vector<vector<Point>> g(J);
    for(auto& row:g) {
        row.resize((s+1)*(2*s+1));
        for(auto& p:row) p={read(dg),read(dg),read(dg),read(dg),read(dg),read(dg),read(dg),read(dg)};
    }
    double s0=0.817/(1<<J);
    int n,nw;cin>>n>>nw;
    assert(n>0&&nw>1&&cin);
    vector<Row> rows(n);
    for(auto& p:rows){
        p.D=read(dr);p.E=read(dr);
        assert(p.D>0);
        for(int j=0;j<2*(H*J+1);j++) {
            double v=read(dr);
            assert(v>=0);
            p.K.push_back(v);
        }
    }
    double worst=-1.e20;
    for(int m=0;m<nw;++m){
        double w=read(0x1p-16);
        int tail;cin>>tail;
        double goal=read(dg);
        assert(w>0&&tail==(m+1==nw));
        double total=0,total2=0;
        bool split=w>=.5&&w<=3.2&&!tail;
        for(const auto& h:rows) {
            double D=h.D,K=min(h.K[0],h.K[H*J+1]*.25),E=h.E;
            double q=read(dr),r=read(dr),mq=max(-q,q+dr),mr=max(-r,r+dr);
            double B0=max(E+dr-q,q+dr-E);
            double B1=2.222*mq+1.814*max(0.,r+dr);
            double A0=-D-K;
            double M;
            if(tail){
                double T=B0+B1*s0;
                M=T*T/(-A0);
            }else{
                double A=A0+2*B1/w,U=s0*w;
                if(A>=0||(-A)*U-B0<=0) M=U*(2*B0+A*U);
                else M=B0*B0/(-A);
            }
            double M2=M;
            double eps=7./(96*s*s);
            for(int j=0;j<J;j++){
                auto& row=g[j];
                double be=eps*(2.566*mq+1.814*mr);
                for(int i=0;i<H;i++) {
                  int col=1+(J-1-j)*H+i;
                  double Ka=h.K[col],Kb=h.K[col+H*J+1];
                  double ae=eps*((D+dr)+(Ka+dr)+(Kb+dr)/3);
                  int start=i*(s/H)*(2*s+1);
                  int end=start+(s/H+1)*(2*s+1);
                  for(int l=start;l<end;l++){
                    auto p=row[l];
                    double A=(-D)*p.norm+(-Ka)*p.da+(-Kb)*p.db+ae;
                    double up=mx(E+dr,p.a)+mx(-2*q,p.c);
                    double um=mx(-E,p.a)+mx(2*(q+dr),p.c);
                    double vp=mx(E+dr,p.b)+mx(-2*q,p.d);
                    double vm=mx(-E,p.b)+mx(2*(q+dr),p.d);
                    double u=max(up,um),v=max(vp,vm);
                    double norm=sqrt(u*u+v*v);
                    double B=norm+2*mx(r+dr,p.m)+be;
                    double value=w*(2*B+w*A);
                    if(tail){assert(A<0);if(B+w*A>0)value=B*B/(-A);}
                    if(split){
                        bool t=-min(up,um)>1.73206*v;
                        bool z=-min(vp,vm)>.57736*u;
                        double edge=max(v,(1.73206*u+v)*.5);
                        double edgeB=edge+2*mx(r+dr,p.m)+be;
                        double edgeVal=w*(2*edgeB+w*A);
                        M=max(M,((up<0&&t)||(um<0&&z))?edgeVal:value);
                        M2=max(M2,((um<0&&t)||(up<0&&z))?edgeVal:value);
                    }else M=max(M,value);
                }
                }
                eps*=.25;
            }
            assert(isfinite(M)&&isfinite(M2));
            total+=M;
            total2+=M2;
        }
        if(split)total=max(total,total2);
        assert(isfinite(total));
        worst=max(worst,total-goal);
        cout<<fixed<<setprecision(8)<<"w "<<w<<" upper "<<total<<" target "<<goal<<" diff "<<total-goal<<" tail "<<tail<<endl;
    }
    string extra;assert(!(cin>>extra)&&cin.eof());
    return worst>=0;
}
