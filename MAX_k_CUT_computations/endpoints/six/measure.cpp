#include <fstream>
#include <iostream>
#include <vector>
#include <cstdint>
#include <cassert>
#include <algorithm>
using namespace std;
using I=int64_t;
using B=__int128;
constexpr I P=10000000,S=10000000000000LL;
vector<I> load(string file,I n,I lim) {
 vector<I> a(n);ifstream f(file,ios::binary);f.read((char*)a.data(),n*sizeof(I));assert(f.good());
 for(I v:a)assert(-lim<=v&&v<=lim);
 return a;
}
void out(B x){if(x<0){cout<<'-';out(-x);return;}if(x>=10)out(x/10);cout<<int(x%10);}
I upper(B x,B p){B y=(x>0?x+p-1:x)/p;assert(-100000*S<=y&&y<=100000*S);return (I)y;}
int main(){
 auto shape=load("shape",2,5000);
 I R=shape[0],Z=shape[1];assert(R>0&&Z>0);
 auto r=load("radial",5*R,S),Y=load("1",R*Z,S),Q=load("2",R*Z,S),H=load("high",R*Z,S),w=load("angular",Z,100*S),mr=load("mr",R,14*P),mz=load("mz",Z,P);
 I sw=0;for(I t:w){assert(t>=0);sw+=t;}assert(sw<200*S);
 I a,b,c,x,n;
 while(cin>>a>>b>>c>>x>>n){
   assert(a>0&&a<P&&b>0&&b<P&&c>=0&&c<P&&x>0&&x<10*P);
   I nd[701],nc[701];for (int j=0;j<=700;j++) {cin>>nd[j]>>nc[j];assert(cin && 0<=nd[j] && nd[j]<40*P && abs(nc[j])<500*P);}
   auto alpha=[&](I y,I q,I h)->B{return B(a)*y-B(b)*q-B(P)*h;};
   auto err=[&](I y,I q)->I{return 6*P+2*abs(y)+2*abs(q)+8;};
   B J=0;vector<I> G(R*Z);
   for(I i=0;i<R;i++){
      auto l=&r[i*5];
      B T=alpha(l[2],l[3],l[4]); I e=err(l[2],l[3]);
      J+=upper(T+e,P);
      for(I j=0;j<Z;j++){
         I z=i*Z+j;
         I d=max<I>(0,(mr[i]*mz[j]/P*50+P/2)/P);assert(d<=700);
         B clip=B(c)*P*(B(nd[d])*Y[z]+B(nc[d])*l[0]-2*abs(nc[d]));
         B h=alpha(Y[z],Q[z],H[z])+err(Y[z],Q[z])-T+e;
         G[z]=upper(h*P*P-clip,B(P)*P*P);
      }
   }
   out(J);cout<<'\n';
   while(n--){
      I g,u,v;cin>>g>>u>>v;assert(cin.good());
      for(I t:{g,u,v})assert(-3*P<=t&&t<=3*P);
      B val=0;
      for(I i=0;i<R;i++){
         auto l=&r[i*5]; B m=-B(u)*l[0]-B(v)*l[1]+2*(abs(g)+abs(u)+abs(v));
         for(I j=0;j<Z;j++){
            I z=i*Z+j; B y=B(P)*G[z]+B(g)*Y[z]+m;
            if(y>0)val+=B(w[j])*upper(y,P);
         }
      }
      out(val);cout<<'\n';
   }
 }
}
