#include <algorithm>
#include <array>
#include <cassert>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <limits>
#include <map>
#include <vector>
#ifdef NDEBUG
#error enable_assertions
#endif
using namespace std;
struct I{
 double l,h;
 I(double v=0):l(v),h(v){}
 I(double x,double y):l(x),h(y){}
 bool out() const {return h<0||l>0;}
 double rad()const{return h-l;}
};
inline I rnd(double x,double y){
 assert(isfinite(x)&&isfinite(y)&&x<=y);
 return {x-0x1p-50*abs(x)-1.e-100,y+0x1p-50*abs(y)+1.e-100};
}
inline I operator+(I x,I y){return rnd(x.l+y.l,x.h+y.h);}
inline I operator-(I x,I y){return rnd(x.l-y.h,x.h-y.l);}
inline I operator*(I x,I y){
 double a=x.l*y.l,b=x.l*y.h,c=x.h*y.l,d=x.h*y.h;
 return rnd(min(min(a,b),min(c,d)),max(max(a,b),max(c,d)));
}
inline I recip(int t){return rnd(1./t,1./t);}
inline I hull(I a,I b){return {min(a.l,b.l),max(a.h,b.h)};}
using V=array<I,4>;using M=array<V,4>;
I dot(const V&a,const V&b){
 return a[0]*b[0]+a[1]*b[1]+a[2]*b[2]+a[3]*b[3];
}
V mv(const M&A,const V&b){
 return {dot(A[0],b),dot(A[1],b),dot(A[2],b),dot(A[3],b)};
}
I ir2=rnd(.7071067811865475,.7071067811865476);
I ir6=rnd(.40824829046386296,.4082482904638631);
I ph[1153][2], tb[512][4][4][3];
struct Line{
 I x;V p,dp,u;
};
Line value(double x){
 assert(-9<=x&&x<=9);
 int m=round(x*64);
 double t=m/64.;I z=x-t;
 assert(abs(z.l)<=1./128.);
 I q[13];q[0]=1;q[1]=-t;
 for(int i=2;i<=12;i++)q[i]=(I(-t)*q[i-1]-q[i-2])*recip(i);
 I a,b;
 for(int i=12;i>=0;i--){a=q[i]+z*a;b=q[i]*recip(i+1)+z*b;}
 I err(-1e-19,1e-19);
 I f=ph[m+576][1],p=f*(a+err),tail=ph[m+576][0]-f*z*(b+err);
 I v=x,w=v*v-1;
 return {v,{1,v,w*ir2,v*(w-2)*ir6},{0,1,2*v*ir2,3*w*ir6},{tail,p,v*p*ir2,w*p*ir6}};
}
Line span(const Line&a,const Line&b){
 I x(a.x.l,b.x.h),w=x*x-1;
 I tail(b.u[0].l,a.u[0].h),f=hull(a.u[1],b.u[1]);
 if(!x.out())f.h=ph[576][1].h;
 return {x,{1,x,w*ir2,x*(w-2)*ir6},{0,1,2*x*ir2,3*w*ir6},{tail,f,x*f*ir2,w*f*ir6}};
}
struct Node{
 I x;Line a,b,v;int left=-1,right=-1;
 M B,D;
 Node(I u):x(u),a(value(u.l)),b(value(u.h)),v(span(a,b)){}
};
static vector<Node> root,cs;
int Cnode(I t){
 auto a=t*87*recip(10240);I x(max(0.,a.l),a.h);
 int i=cs.size();cs.emplace_back(x);
 if(t.rad()>1){
    double mid=(t.l+t.h)/2;
    int l=Cnode({t.l,mid}),r=Cnode({mid,t.h});
    cs[i].left=l;cs[i].right=r;
    for(int j=0;j<4;j++)for(int k=0;k<4;k++){
      cs[i].B[j][k]=hull(cs[l].B[j][k],cs[r].B[j][k]);
      cs[i].D[j][k]=hull(cs[l].D[j][k],cs[r].D[j][k]);
    }
 }else{
    int m=int(floor((t.l+t.h)/2));
    assert(0<=m&&m<512&&m<=t.l&&t.h<=m+1);
    I z=(t-(m+.5))*87*recip(10240);
    for(int j=0;j<4;j++)for(int k=0;k<4;k++){
        I *p=tb[m][j][k];
        cs[i].B[j][k]=p[0]+z*(p[1]+.5*z*p[2]);
        cs[i].D[j][k]=p[1]+z*p[2];
    }
 }
 return i;
}
int splitroot(int p,bool right){
 if(root[p].left<0){
   I x=root[p].x;double m=(x.l+x.h)/2;
   assert(m>x.l&&m<x.h);
   int id=root.size();
   root[p].left=id;root[p].right=id+1;
   root.emplace_back(I(x.l,m));root.emplace_back(I(m,x.h));
 }
 return right?root[p].right:root[p].left;
}
int splitc(int p,I t,bool right){
 if(cs[p].left<0){
   double m=(t.l+t.h)/2;
   assert(m>t.l&&m<t.h);
   int l=Cnode({t.l,m}),r=Cnode({m,t.h});
   cs[p].left=l;cs[p].right=r;
 }
 return right?cs[p].right:cs[p].left;
}
Line loL,hiL;
I A=I(737)*1305*recip(1000000),B0=I(-737)*993*recip(10000000),C=I(-737)*recip(30000);
I P(I x){return A+x*(B0+x*C);}
I L1(I x,I c){return P(x)+(x-c)*(B0+2*C*x);}
long long count_nodes;
int n,sg;
void run(int ci,I t,array<int,3> r,int depth=0){
 count_nodes++;
 if(depth>170||count_nodes%10000000==0){
    fprintf(stderr,"%d %d %lld depth=%d c=[%.15g,%.15g] ",n,sg,count_nodes,depth,cs[ci].x.l,cs[ci].x.h);
    for(int i=0;i<n;i++)fprintf(stderr,"[%.13g,%.13g] ",root[r[i]].x.l,root[r[i]].x.h);
    fprintf(stderr,"\n");assert(depth<=170);
 }
 const auto&c=cs[ci].v;
 for(int j=1;j<n;j++)if(root[r[j-1]].x.l>=root[r[j]].x.h)return;
 if(n==1&&sg==1){
    I d=c.x-root[r[0]].x;
    if(d.l> -1./1024&&d.h<1./1024)return;
 }
 V w;
 for(int i=0;i<4;i++){
    w[i]=(sg<0?loL.u[i]:I(0))-c.u[i]+(((sg<0)==(n%2==1))?hiL.u[i]:I(0));
    for(int j=0;j<n;j++){
       I h=root[r[j]].v.u[i];
       w[i]=((j%2==0)==(sg>0))?w[i]+h:w[i]-h;
    }
 }
 const M&B=cs[ci].B;
 if(n==1&&sg==1&&c.x.rad()<.005){
    const auto &v=root[r[0]].v;
    I x=hull(c.x,v.x);
    if(x.rad()<.06){
       V d;
       I f=hull(c.u[1],v.u[1]);
       if(!x.out()) f.h=ph[576][1].h;
       d[0]=f; d[1]=f*x;
       d[2]=f*(x*x-1)*ir2;
       d[3]=f*(x*x-3)*x*ir6;
       if((2*dot(d,mv(B,d))-P(x)*f).h<0)return;
    }
 }

 V f=mv(B,w);
 V dc={A+C,B0,2*ir2*C,I(0)};
 V b0={c.x*(A+C)-B0,c.x*B0-A-3*C,2*ir2*(c.x*C-B0),-6*ir6*C};
 if((dot(f,w)-dot(w,b0)).h<0)return;
 if(t.l>0&&t.h<512&&(2*c.u[1]*dot(c.p,f)-dot(dc,w)+dot(w,mv(cs[ci].D,w))).out())return;
 for(int i=0;i<n;i++){
    const auto&v=root[r[i]].v;
    if((2*dot(v.p,f)+(v.x-c.x)*P(v.x)).out())return;
    int dir=(i%2==0?sg:-sg);
    if((dir*(L1(v.x,c.x)+2*dot(v.dp,f))-2*v.u[1]*dot(mv(B,v.p),v.p)).h<0)return;
 }
 I a=2*f[3]*ir6+C,b=2*f[2]*ir2+B0-C*c.x,d=A-B0*c.x+2*f[1]-6*f[3]*ir6,h=2*f[0]-2*f[2]*ir2-A*c.x;
 for(int i=1;i<n;i++){
    I x=root[r[i-1]].x,y=root[r[i]].x;
    if((d+(x+y)*b+(x*x+x*y+y*y)*a).out())return;
    if((h-x*y*(b+(x+y)*a)).out())return;
 }
 if(n==3){
    I x=root[r[0]].x,y=root[r[1]].x,z=root[r[2]].x;
    if((sg*a).h<0||(b+a*(x+y+z)).out()||(d-a*(x*y+y*z+x*z)).out()||(h+a*x*y*z).out())return;
 }
 int k=-1; double score=1.5*c.x.rad();
 for(int i=0;i<n;i++){
    I v=root[r[i]].x;double u=max(v.l,-v.h);
    double cost=v.rad()/(u>5?64:u>4?15:u>3?3:1);
    if(cost>score){score=cost;k=i;}
 }
 if(k<0){
   double mid=(t.l+t.h)/2;
   run(splitc(ci,t,false),{t.l,mid},r,depth+1);
   run(splitc(ci,t,true),{mid,t.h},r,depth+1);
 }else{
   int q=r[k];
   for(int j=0;j<2;j++){
     r[k]=splitroot(q,j);
     run(ci,t,r,depth+1);
   }
 }
}
int main(int argc,char **argv){
 static_assert(sizeof(I)==16&&numeric_limits<double>::is_iec559);
 auto fp=fopen("tables.bin","rb");assert(fp);
 assert(fread(ph,1,sizeof(ph),fp)==sizeof(ph));
 assert(fread(tb,1,sizeof(tb),fp)==sizeof(tb));fclose(fp);
 loL=value(-6);hiL=value(4.75);root.emplace_back(I(-6,4.75));
 Cnode({0,512});
 for(n=0;n<=3;n++)for(sg=-1;sg<=1;sg+=2){
    if(n!=atoi(argv[1]) || sg!=atoi(argv[2])) continue;count_nodes=0;
    run(0,{0,512},{0,0,0});
    printf("%d %d %lld nodes, %zu + %zu stored intervals\n",n,sg,count_nodes,root.size(),cs.size());
    fflush(stdout);
 }
}
