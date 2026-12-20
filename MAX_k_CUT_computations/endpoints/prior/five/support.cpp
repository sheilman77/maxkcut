// Grid contraction in exact fixed point arithmetic.
#include <cassert>
#include <cstdint>
#include <fstream>
#include <vector>
#include <algorithm>
#include <string>
#include <iostream>
#include <cstdlib>
using I=int64_t;
using B=__int128;
using namespace std;
vector<I> load(string n,I s) {
 vector<I> a(s); ifstream f("scratch/"+n,ios::binary);
 f.read((char*)a.data(),s*sizeof(I)); assert(f.good());return a;
}
void out(B n) {
 if(n<0){cout<<'-';out(-n);return;}if(n>=10)out(n/10);
 cout<<int(n%10);
}
I up(B x,I d) {B y=(x>0?(x+d-1)/d:x/d);assert(y>=-1000000000000000000LL&&y<=1000000000000000000LL);return I(y);}
int main(){
 auto m=load("shape",6);
 I R=m[1], Z=m[2], da=m[3], p=m[4], dw=m[5];
 assert(0<R&&R<5000&&0<Z&&Z<5000&&da==10000000000000LL&&p==1000000&&dw==1000000000000000LL);
 auto t=load("score",R*Z),y=load("linear",R*Z),rad=load("radial",8*R), w=load("angular",Z);
 for(auto a:{&t,&y,&rad})for(I x:*a)assert(x>=-da&&x<=da);
 I sw=0;for(I a:w){assert(a>=0&&a<=dw);sw+=a;}assert(sw<dw*2);
 I A,C,L,N;
 while(cin>>A>>C>>L>>N){
   assert(A>=0&&A<=p&&C>=0&&C<=p&&L>=0&&L<=p);
   if(A>0||L>0) {
     vector<B> H(Z);
     for(I i=0;i<R;i++){
       B peak=-B(10)*da*p;
       for(I j=0;j<Z;j++){
          I z=i*Z+j;
          peak=max(peak,B(p)*t[z]-B(A)*y[z]);H[j]+=peak;
       }
     }
     for(B h:H){out(h);cout<<' ';}cout<<'\n';
   }
   vector<I> g(R*Z); B J=0;
   for(I i=0;i<R;i++){
      auto a=&rad[8*i];
      B lo=B(p)*a[4]-B(C)*a[7],hi=B(p)*a[5]-B(C)*a[6];
      J+=up(B(p-L)*hi,p);
      for(I j=0;j<Z;j++){
        I z=i*Z+j;
        g[z]=up(B(p-L)*(B(p)*t[z]-B(C)*y[z]-lo),p*p);
      }
   }
   out(J);cout<<'\n';
   while(N--){
      I b,u,v; cin>>b>>u>>v;assert(cin.good());
      for(auto a:{b,u,v})assert(-3*p<=a&&a<=3*p);
      B total=0;
      for(I i=0;i<R;i++){
         auto a=&rad[8*i];
         B k=-B(u)*a[u<0]-B(v)*a[2+(v<0)]+max<I>(b,0);
         for(I j=0;j<Z;j++){
            I z=i*Z+j;
            B r=B(p)*g[z]+B(b)*y[z]+k;
            if(r>0)total+=B(w[j])*up(r,p);
         }
      }
      out(total);cout<<'\n';
   }
 }
}
