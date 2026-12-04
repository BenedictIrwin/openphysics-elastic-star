#include <algorithm>
#include <array>
#include <cmath>
using V=std::array<double,6>;
struct Mat {
 const double* c;
 void state(double d,double eta,double* out,bool acoustic,double& u,double& v) const {
  v=cbrt(eta);v*=v;u=(d/v)*(d/v);
  double a[7]={1},b[7]={1};for(int i=1;i<7;i++){a[i]=a[i-1]*u;b[i]=b[i-1]*v;}
  const int n=acoustic?14:7;
  for(int k=0;k<n;k++)out[k]=0;
  int z=0;
  for(int i=0;i<=6;i++)for(int j=0;i+j<=6;j++,z++){
    double w=a[i]*b[j];
    for(int k=0;k<n;k++)out[k]+=c[14*z+k]*w;
  }
 }
 V rhs(double r,V y)const {
  double f[14],u,v;
  state(y[0],y[1],f,false,u,v);
  double g=1-2*y[2]/r,S=sqrt(g),H=f[0]+f[1],q=f[2]-f[1],D=f[3],E=f[4],l=(y[2]+r*r*r*f[1])/(r*r*g);
  double dh=-3*(y[1]-y[0]/S)/r, dp=2*q/r-H*l;
  double h=(f[5]-q)/r, W=4*h*h+D*((2*q-6*f[6])/(r*r)-4*dp/r+(6*q/r-dp)*l-2*H*f[1]/g);
  double red=exp(3*y[3])/S;
  return {y[0]/D*(dp-E*dh/y[1]),dh,r*r*f[0],l,(-3*(1+E/D)*y[4]+y[5]/(red*D))/r,3*E*y[5]/(r*D)-red*r*W*y[4]/D};
 }
 V step(double r,V y,double h)const{
  auto plus=[&](V k,double a){V z;for(int j=0;j<6;j++)z[j]=y[j]+a*k[j];return z;};
  V k1=rhs(r,y),k2=rhs(r+h/2,plus(k1,h/2)),k3=rhs(r+h/2,plus(k2,h/2)),k4=rhs(r+h,plus(k3,h));
  for(int j=0;j<6;j++)y[j]+=h/6*(k1[j]+2*k2[j]+2*k3[j]+k4[j]);
  return y;
 }
};
const int nf=14;
void features(const double* f,double u,double v,V y,double* s){
 double f1=f[7],f2=f[8],rr=1+2*u*f[9]/f1,tt=1+2*v*f[11]/f2,rt=1+v*f[13]/f1,tr=1+u*f[13]/f2,sh=1+v*(f[11]-f[12])/f2;
 double mix=u*v*pow(2*f[10]+f[13],2)/(f1*f2);
 // Minimum determinant for a polarization in the radial-tangential plane.
 auto determinant=[&](double a,double b,double c,double d){
    double r=c-a,t=d-b,qa=r*t+mix,qb=a*t+b*r-mix,qc=a*b;
    double m=std::min(qc,c*d);
    if(qa>0 && -qb>0 && -qb<2*qa)m=std::min(m,qc-qb*qb/(4*qa));
    return m;
 };
 s[0]=rr;s[1]=tt;s[2]=rt;s[3]=tr;s[4]=sh;
 s[5]=1-rr;s[6]=1-tt;s[7]=1-rt;s[8]=1-tr;s[9]=1-sh;
 s[10]=determinant(rt,tt,rr,tr);s[11]=determinant(1-rt,1-tt,1-rr,1-tr);
 s[12]=f[0]-f[2];s[13]=f[2];
}
extern "C" int model(const double* c,int n,int M,double*out){
 Mat mat{c};double u,v,f[14];mat.state(1,1,f,true,u,v);
 double R=f[0],P=f[1],D=f[3],E=f[4],chi=3*(D+E);
 if(std::min({R,P,D,chi})<=0)return 1;
 double d2=-((R+P)*(R/3+P)+R*E)/(2*D),h2=(3*d2+R)/5,phi2=(R/3+P)/2;
 double h=1./n,r0=h*.25,r=r0;
 V y={1+d2*r*r,1+h2*r*r,r*r*r*R/3,phi2*r*r,1.,chi};
 V hist[4000];hist[0]=y;
 for(int i=1;i<4000 && i<n*10;i++){
  V z=mat.step(r,y,h);
  if(!std::isfinite(z[0]+z[5]) || z[0]<=0 || z[1]<=0 || z[4]<-0.15)return 2;
  mat.state(z[0],z[1],f,false,u,v);
  if(f[1]<=0){
   double lo=0,hi=h;
   for(int it=0;it<46;it++){double m=(hi+lo)/2;V q=mat.step(r,y,m);mat.state(q[0],q[1],f,false,u,v);if(f[1]>0)lo=m;else hi=m;}
   double last=(lo+hi)/2;z=mat.step(r,y,last); double surf=r+last;
   out[0]=z[2]/surf;out[1]=z[5]/(chi*z[4]);out[2]=surf;out[3]=chi;
   for(int j=0;j<M;j++){
    double x=surf*j/(M-1);
    V q;
    if(j==0)q={1,1,0,0,1,chi};else if(j==M-1)q=z;else{
      int b=std::clamp((int)((x-r0)/h),0,i-1);
      q=mat.step(r0+b*h,hist[b],x-r0-b*h);
    }
    mat.state(q[0],q[1],f,true,u,v);features(f,u,v,q,out+4+j*nf);
   }
   return 0;
  }
  y=z;r+=h;hist[i]=y;
 }
 return 3;
}
