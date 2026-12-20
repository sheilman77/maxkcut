#include <algorithm>
#include <cmath>
#include <cassert>
using namespace std;
template<int D>
double tensor(const double *a,const double *X,int n){
 constexpr int B=128;
 assert(n%B==0 && n<=16384);
 double b[3][D][D],c[3][D],res=0;
 for(int x=0;x<n;x++){
  for(int r=0;r<3;r++) for(int j=0;j<D;j++) for(int k=0;k<D;k++){
   double q=0;
   for(int i=0;i+j+k<D;i++)q+=a[((r*D+i)*D+j)*D+k]*X[i*n+x];
   b[r][j][k]=q;
  }
  double s=0;
  for(int y=0;y<n;y++){
   for(int r=0;r<3;r++) for(int k=0;k<D;k++){
    double q=0;
    for(int j=0;j+k<D;j++)q+=b[r][j][k]*X[j*n+y];
    c[r][k]=q;
   }
   double e=0;
   for(int z=0;z<n;z+=B){
    alignas(64) double A[B]={},U[B]={},V[B]={};
    for(int k=0;k<D;k++){
     double u=c[0][k],v=c[1][k],w=c[2][k];
     auto row=X+k*n+z;
     #pragma omp simd
     for(int j=0;j<B;j++){A[j]+=u*row[j];U[j]+=v*row[j];V[j]+=w*row[j];}
    }
    double f=0;
    #pragma omp simd reduction(+:f)
    for(int j=0;j<B;j++) f+=max(A[j]+abs(U[j]+V[j]),abs(U[j]-V[j])-A[j]);
    e+=f;
   }
   s+=e;
  }
  res+=s;
 }
 return res/2;
}
extern "C" double integrate(const double *a,const double *X,int n,int d){
 switch(d){
  case 1:return tensor<2>(a,X,n);
  case 2:return tensor<3>(a,X,n);
  case 4:return tensor<5>(a,X,n);
  case 5:return tensor<6>(a,X,n);
  case 6:return tensor<7>(a,X,n);
  case 7:return tensor<8>(a,X,n);
  case 9:return tensor<10>(a,X,n);
  case 12:return tensor<13>(a,X,n);
  case 13:return tensor<14>(a,X,n);
  case 8:return tensor<9>(a,X,n);
  case 10:return tensor<11>(a,X,n);
  case 11:return tensor<12>(a,X,n);
  case 14:return tensor<15>(a,X,n);
  default:assert(false);
 }
}
