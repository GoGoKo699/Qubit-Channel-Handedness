// Verified bounds for a noisy filter.
#include <array>
#include <limits>
#include <algorithm>
#include <cmath>
#include <complex>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <unordered_map>
#include <omp.h>
using namespace std;
using C=complex<double>;
using V=array<double,3>;
using A=array<double,6>;
constexpr double pi=3.14159265358979323846;
constexpr double L=.87069856778125;
constexpr int N=1<<18;
constexpr double step=pi*2/N;
using I=array<int,6>;
using M=array<array<C,8>,8>;
double sq(double x){return x*x;}
double ab(double x){return fabs(x);}
// The reduction only proposes a basis U. Recheck it against the input.
double certify(const M &a,const M &U) {
 M t{};
 for(int i=0;i<8;i++)for(int j=0;j<8;j++){
   if(!(norm(U[i][j])<=4 && norm(a[i][j])<=1600))abort();
   for(int k=0;k<8;k++)t[i][j]+=a[i][k]*U[k][j];
 }
 double total=0,defect=0;
 for(int i=0;i<8;i++)for(int j=0;j<8;j++){
   C b=0.,z=-(i==j);
   for(int k=0;k<8;k++){
     b+=conj(U[k][i])*t[k][j];
     z+=conj(U[k][i])*U[k][j];
   }
   total+=sqrt(norm(b));defect+=norm(z);
 }
 if(!(defect<1e-20))abort();
 return total/8;
}
double bound(const M &input) {
 M a=input,U{};
 for(int i=0;i<8;i++)U[i][i]=1;
 // Complex Givens elimination.

 for(int i=0;i<6;i++)for(int j=i+2;j<8;j++){
   int p=i+1;
   C x=a[p][i],y=a[j][i];
   double r=sqrt(norm(x)+norm(y));
   if(r<1e-18)continue;
   C u=x/r,v=y/r;
   for(int k=i;k<8;k++){
     C b=a[p][k],c=a[j][k];
     a[p][k]=conj(u)*b+conj(v)*c;
     a[j][k]=u*c-v*b;
   }
   for(int k=i;k<8;k++){
     C b=a[k][p],c=a[k][j];
     a[k][p]=u*b+v*c;
     a[k][j]=conj(u)*c-conj(v)*b;
   }
   for(int k=0;k<8;k++){
     C b=U[k][p],c=U[k][j];
     U[k][p]=u*b+v*c;
     U[k][j]=conj(u)*c-conj(v)*b;
   }
 }
 // Remove the phases on the superdiagonal.
 double d[8],e[8]={};
 C phase=1.;
 for(int i=0;i<8;i++){
   for(int k=0;k<8;k++)U[k][i]*=phase;
   d[i]=real(a[i][i]);
   if(i<7){
     e[i]=sqrt(norm(a[i][i+1]));
     if(e[i]>1e-18)phase*=conj(a[i][i+1])/e[i];
   }
 }
 // Real QR sweeps, with Wilkinson shifts.
 int end=7;

 for(int it=0;it<60 && end>0;it++){
   if(ab(e[end-1])<1e-13){e[--end]=0;continue;}
   int lo=end-1;
   while(lo>0&&ab(e[lo-1])>1e-13)lo--;
   if(lo>0){e[lo-1]=0;}
   double h=(d[end-1]-d[end])*.5;
   double shift=d[end]-copysign(sq(e[end-1])/(ab(h)+sqrt(h*h+sq(e[end-1]))),h);
   double x=d[lo]-shift,y=e[lo];
   for(int i=lo;i<end;i++){
     double r=sqrt(x*x+y*y);
     double c=1,s=0;
     if(r>1e-18){c=x/r;s=y/r;}
     for(int k=0;k<8;k++){
       C u=U[k][i],v=U[k][i+1];
       U[k][i]=c*u+s*v;U[k][i+1]=c*v-s*u;
     }
     if(i>lo)e[i-1]=r;
     double l=d[i],m=e[i],n=d[i+1];
     double k=s*(2*c*m+s*(n-l));
     d[i]=l+k;d[i+1]=n-k;
     e[i]=(c*c-s*s)*m+c*s*(n-l);
     x=e[i];y=s*e[i+1];e[i+1]*=c;
   }
 }
 return certify(input,U);
}
// Taylor polynomials after reduction to [-pi/4,pi/4].
array<double,2> trig(int i){
 int j=(i+N/8)/(N/4);double x=(i-j*(N/4))*step;
 double c=1,s=1;
 for(int k=18;k>=2;k-=2){c=1-x*x*c/(k*(k-1));s=1-x*x*s/(k*(k+1));}
 s*=x;
 switch(j%4){case 0:return {s,c};case 1:return {c,-s};case 2:return {-s,-c};default:return {-c,s};}
}
// Assemble Y directly in the computational basis.
double eval(const I& p) {
 auto [sa,ca]=trig(p[0]);auto [sb,cb]=trig(p[1]);auto [sc,cc]=trig(p[2]);
 auto [sd,cd]=trig(p[3]);auto [se,ce]=trig(p[4]);auto [q,g]=trig(p[5]);
 V x={sb,sc*cb,cc*cb},y={sa,0,ca},z={-sa,0,ca},n={cd,sd*se,sd*ce};
 double T[3][3][3]={};
 for(int r=0;r<3;r++){
  for(int i=0;i<3;i++)for(int l=0;l<3;l++){
   double v=2*(z[i]*y[l]-y[i]*z[l])+(2./3)*x[i]*(z[l]-y[l]);
   int j=(l+1)%3,k=(l+2)%3;
   if(r==0){T[i][j][k]+=v;T[i][k][j]-=v;}
   if(r==1){T[k][i][j]+=v;T[j][i][k]-=v;}
   if(r==2){T[j][k][i]+=v;T[k][j][i]-=v;}
  }
  V old=x;x=y;y=z;z=old;
 }
 M mat{};
 for(int j=0;j<3;j++)for(int k=0;k<3;k++){
  double t[3],u=0;
  for(int i=0;i<3;i++){t[i]=T[i][j][k];u+=n[i]*t[i];}
  for(int i=0;i<3;i++)t[i]=L*(g*t[i]+(1-g)*u*n[i]);
  int mask=(j!=2)*2+(k!=2);
  C v[]={1.,C(0,1),-1.};
  for(int a=0;a<4;a++){
    int b=a^mask;
    C w=v[(j==1)+(k==1)]*((((a/2)*(j!=0)+(a%2)*(k!=0))%2)?-1.:1.);
    mat[b][a]+=w*(q*u+t[2]);mat[b+4][a+4]+=w*(q*u-t[2]);
    mat[b+4][a]+=w*C(t[0],t[1]);mat[b][a+4]+=w*C(t[0],-t[1]);
  }
 }
 return bound(mat);
}

struct hashI{
 size_t operator()(const I&p)const{
   uint64_t v=1;
   for(int i:p)v=(v^(i+13))*0x9e3779b97f4a7c15ULL;
   return v^(v>>31);
 }
};
struct Search{
 unordered_map<I,double,hashI> memo;
 long long cells=0,points=0,special=0;
 double value(I p){
   if(p[5]==0)p[3]=p[4]=0;
   if(p[3]==0||p[4]==N)p[4]=0;
   auto [it,fresh]=memo.try_emplace(p);
   if(fresh){it->second=eval(p);points++;}
   return it->second;
 }
 void box(I p,I h){
   cells++;
   double a=p[0]*step,c=p[2]*step,f=p[5]*step;
   double a1=(p[0]+h[0])*step,b1=(p[1]+h[1])*step,c1=(p[2]+h[2])*step,d1=(p[3]+h[3])*step,f1=(p[5]+h[5])*step;
   // Omit only boxes covered entirely by the two analytic estimates.
   if((f1<.025 && a>.669 && a1<.688 && b1<.0099 && c>1.285 && c1<1.304) ||
      (f>1.08 && a>.582 && a1<.736 && b1<.078 && c>1.172 && c1<1.327 && d1<.078)){special++;return;}
   auto [q,g]=trig(p[5]+h[5]);double r=1-g,s=trig(p[3]+h[3])[0];
   // Directional stationarity and one-dimensional interpolation.
   A loss={4,1,1,sq(q)+4*L*r,sq(s)*(sq(q)+4*L*r),1};
   double total=0;int k=0;
   for(int j=0;j<6;j++){
     loss[j]*=sq(h[j]*step/2)/2;
     total+=loss[j];if(loss[j]>loss[k])k=j;
   }
   bool good=total<1;
   for(int i=0;good&&i<64;i++){
     I v=p;for(int j=0;j<6;j++)if(i>>j&1)v[j]+=h[j];
     if(!(value(v)+1e-7<4.5*(1-total)))good=false;
   }
   if(good)return;
   if(h[k]<2){fprintf(stderr,"Failed %.9g %.9g %.9g %.9g %.9g %.9g val %.10g\n",a,p[1]*step,c,p[3]*step,p[4]*step,f,value(p));abort();}
   h[k]/=2;
   box(p,h);p[k]+=h[k];box(p,h);
 }
};
int main(){
 long long total=0,pts=0,spec=0;
 double t=omp_get_wtime();
 static_assert(numeric_limits<double>::is_iec559 && numeric_limits<double>::digits==53);

 #pragma omp parallel for schedule(dynamic,1) reduction(+:total,pts,spec)
 for(int j=0;j<256;j++){
   Search s;
   I h={N/16,N/8,N/8,N/4,N,N/32};
   I p={j%4*h[0],(j/4)%2*h[1],(j/8)%4*h[2],0,0,(j/32)*h[5]};
   s.box(p,h);total+=s.cells;pts+=s.points;spec+=s.special;
 }
 printf("cells %lld points %lld local %lld time %.2fs\n",total,pts,spec,omp_get_wtime()-t);
}
