// Rational cubature of upper Fenchel penalties for the tetrahedral score.
// Requires signed 128-bit arithmetic. Compile with -std=c++17 -O3 -ftrapv.
#include <cassert>
#include <iostream>
#include <string>
#include <algorithm>
#include <vector>
#include <cstdlib>
using namespace std;
using Z=__int128;
Z readZ(){
    string s;cin>>s;Z a=0;
    for(char c:s) if(c!='-'){assert(c>='0'&&c<='9');a=10*a+c-'0';}
    return s[0]=='-'?-a:a;
}
string str(Z x){
    bool neg=x<0;
    string s;
    if(neg)x=-x;
    do{s+=char(x%10+'0');x/=10;}while(x);
    if(neg)s+='-';
    reverse(s.begin(),s.end());return s;
}
Z input[40][40][40],C[40][40],B[40];
int main(){
    int n,r,g;cin>>n>>r>>g;
    assert(n==35&&r==7&&g>=16&&g<=256&&(g&(g-1))==0);
    long long k,err,tail;cin>>k>>err>>tail;
    assert(k>0&&err>0&&tail>0);
    const int R=r*g,H=8*g;
    const int scale=__builtin_ctz(H);
    vector<Z> W(R+1);
    for(auto& x:W){x=readZ();assert(x>0&&x<=(Z(1)<<43)/g);}
    int m;cin>>m;
    for(int j=0;j<m;j++){
        int a,b,c;cin>>a>>b>>c;assert(a%2&&!(c%2)&&a+b+c<=n);
        input[a][b][c]=readZ();
    }
    Z slopes[81]={},costs[81]={};
    long long activated=0,total=0;
    for(int z=0;z<=R;z++){
        for(int a=1;a<=n;a+=2)for(int b=0;b<=n-a;b++){
            Z t=0;
            for(int c=n-a-b-(n-a-b)%2;c>=0;c-=2)t=input[a][b][c]+((t*(z*z))>>(2*scale));
            C[a][b]=t;
        }
        for(int w=-R;w<=R;w++){
            if(w*w+z*z>R*R)continue;
            int ws=w+1;
            // Necessary vertex condition sqrt(2)(w+1)+u-z+2 >= 0.
            int first=max(0,z-2-((ws>0?14143:14142)*ws/10000+1));
            if(first*first+w*w+z*z>R*R) continue;
            for(int a=1;a<=n;a+=2){
                Z t=0;
                for(int b=n-a;b>=0;b--)t=C[a][b]+((t*w)>>scale);
                B[a]=t;
            }
            const Z W2=W[abs(w)]*W[z];
            for(int u=first;u*u+w*w+z*z<=R*R;u++){
                ++total;
                Z t=0;
                for(int a=n;a>=1;a-=2)t=B[a]+((t*(u*u))>>(2*scale));
                Z y=((t*u)>>scale)-err;
                Z cost=y*g*100, slope=Z(k)*u;
                if(cost>=80*slope)continue;
                int j=cost<0?0:int(cost/slope)+1;
                ++activated;
                Z wt=((W2*W[u]+((Z(1)<<72)-1))>>72)*((u?2:1)*(z?2:1));
                Z v=0;
                assert(!__builtin_add_overflow(slopes[j],wt*slope,&v));slopes[j]=v;
                assert(!__builtin_add_overflow(costs[j],wt*cost,&v));costs[j]=v;
            }
        }
    }
    cerr<<"activated "<<activated<<" of "<<total<<endl;
    Z a=0,b=0;
    for(int j=0;j<=80;j++){
        a+=slopes[j];b+=costs[j];
        Z den=(Z(1)<<112)*100*g;
        Z num=(Z(tail)<<60)*100*g+j*a-b;
        assert(num>0);
        cout<<j<<" "<<str(num)<<" "<<str(den)<<endl;
    }
}
