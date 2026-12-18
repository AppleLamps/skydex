// Box search on weighted points. gcc -O3 -march=native -ffast-math -shared -fPIC bls.c -o bls.so -lm
#include <stdlib.h>
#include <math.h>
#include <string.h>
// freqs f[nf], box durations dur[nf] (d, central circular transit). out snr, t0, dur
void bls(const double*t,const double*r,const double*w,int n,const double*f,const double*tc,int nf,double*snr,double*t0o,double*duro){
  static const double fr[4]={0.4,0.7,1.0,1.35}; 
  double*wr=malloc(n*sizeof(double)); for(int i=0;i<n;i++)wr[i]=w[i]*r[i];
  double*A=malloc(8192*sizeof(double)),*B=malloc(8192*sizeof(double));
  for(int j=0;j<nf;j++){
    double P=1/f[j],bw=tc[j]/5; if(bw<10./1440)bw=10./1440; int nb=(int)(P/bw); if(nb<10)nb=10; if(nb>4000)nb=4000; bw=P/nb;
    memset(A,0,2*nb*sizeof(double));memset(B,0,2*nb*sizeof(double));
    for(int i=0;i<n;i++){double x=t[i]*f[j];x-=(long)x;int b=(int)(x*nb);A[b]+=wr[i];B[b]+=w[i];}
    memcpy(A+nb,A,nb*sizeof(double));memcpy(B+nb,B,nb*sizeof(double));
    double best=-1e9;int bi=0,bd=1;int last=0;
    for(int q=0;q<4;q++){int d=(int)(fr[q]*tc[j]/bw+0.5);if(d<1)d=1;if(d*bw<0.02)d=(int)ceil(0.02/bw);if(d==last)continue;last=d;if(d>nb/3)break;
      double a=0,b=0;for(int i=0;i<d;i++){a+=A[i];b+=B[i];}
      for(int i=0;i<nb;i++){if(b>0&&a<0){double s=a*a/b;if(s>best){best=s;bi=i;bd=d;}}a+=A[i+d]-A[i];b+=B[i+d]-B[i];}}
    snr[j]=best>0?sqrt(best):0;t0o[j]=(bi+bd*0.5)*bw;duro[j]=bd*bw;}
  free(wr);free(A);free(B);}
