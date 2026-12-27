/* mgf version: Phi_p(theta)=log[(1/p)sum_r e^{theta c_r}]/((e^theta-1) m/p), 1 for Poisson class counts, theta/(e^theta-1) for exactly equal counts.
   Rows: band means of Phi at theta=0.5,1,2 and the band maximum of Phi(1), averaged over samples.
   For the interval sieve at level z=H (interval {0..H-1}, random class removed mod each prime p<=H,
   primes in increasing order), measure before each prime p how evenly the current survivors A
   (m=|A|) spread over the classes mod p:
     D   = (1/p) sum_r (c_r - m/p)^2 / (m/p)        dispersion index (1 for a random subset)
     R   = max_r |c_r - m/p| / (m/p)               largest relative deviation
     Rn  = R / sqrt(2 log p /(m/p))                 R in units of the random-subset scale
   averaged per band of log p/log H: [0,.25] (.25,.5] (.5,.75] (.75,1], over all samples (beta=0),
   and over the rare samples S<=lambda/2 (importance-weighted, beta>0).
   Usage: disp H beta N seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s; static inline double U(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  int H=atoi(argv[1]); double beta=atof(argv[2]); long N=atol(argv[3]); s=strtoull(argv[4],0,10)|1;
  int*pr=malloc(sizeof(int)*H),np=0; char*c=calloc(H+1,1);
  for(int i=2;i<=H;i++){if(!c[i]){pr[np++]=i;for(long j=(long)i*i;j<=H;j+=i)c[j]=1;}}
  double lam=H; for(int i=0;i<np;i++) lam*=1-1.0/pr[i]; int thr=(int)floor(0.5*lam);
  int*sv=malloc(sizeof(int)*H),*sv2=malloc(sizeof(int)*H),*cnt=calloc(H+1,sizeof(int)),*seen=malloc(sizeof(int)*H);
  double acc[3][4]={{0}}, nb[4]={0};            /* sample-mean of band means */
  double *rec=malloc(sizeof(double)*N*16), *lw=malloc(sizeof(double)*N); char*hit=calloc(N,1); double mx=-1e300;
  for(long it=0;it<N;it++){
    int m=H; for(int k=0;k<H;k++) sv[k]=k; double logw=0; double bs[3][4]={{0}}; int bc[4]={0}; double bmax[4]={0,0,0,0};
    for(int i=0;i<np;i++){ int p=pr[i]; int ns=0;
      for(int j=0;j<m;j++){int r=sv[j]%p; if(!cnt[r]++) seen[ns++]=r;}
      if(m>0){ double mu=(double)m/p; int bb=(int)(4*log((double)p)/log((double)H)); if(bb>3)bb=3;
        double th[3]={0.5,1.0,2.0}; double ph[3];
        for(int q=0;q<3;q++){ double t=th[q]; double cmx=0; for(int j=0;j<ns;j++) if(cnt[seen[j]]>cmx) cmx=cnt[seen[j]];
          double sh=t*cmx, z=(p-ns)*exp(-sh); for(int j=0;j<ns;j++) z+=exp(t*cnt[seen[j]]-sh);
          ph[q]=(sh+log(z/p))/((exp(t)-1)*mu); }
        bs[0][bb]+=ph[0]; bs[1][bb]+=ph[1]; bs[2][bb]+=ph[2]; if(ph[1]>bmax[bb]) bmax[bb]=ph[1]; bc[bb]++; }
      int cm=0; for(int j=0;j<ns;j++) if(cnt[seen[j]]>cm) cm=cnt[seen[j]]; double sh=beta*cm;
      double Z=(p-ns)*exp(-sh); for(int j=0;j<ns;j++) Z+=exp(beta*cnt[seen[j]]-sh);
      double u=U()*Z; int pick=-1; double a=(p-ns)*exp(-sh);
      if(u>=a){ for(int j=0;j<ns;j++){a+=exp(beta*cnt[seen[j]]-sh); if(u<a){pick=seen[j];break;}} if(pick<0)pick=seen[ns-1]; }
      double lq= pick<0 ? (-sh-log(Z)) : (beta*cnt[pick]-sh-log(Z)); logw+= -log((double)p) - lq;
      for(int j=0;j<ns;j++) cnt[seen[j]]=0;
      if(pick>=0){int m2=0; for(int j=0;j<m;j++) if(sv[j]%p!=pick) sv2[m2++]=sv[j]; int*t=sv;sv=sv2;sv2=t; m=m2;}
    }
    for(int q=0;q<3;q++) for(int b=0;b<4;b++) rec[it*16+q*4+b]= bc[b]? bs[q][b]/bc[b] : 0; for(int b=0;b<4;b++) rec[it*16+12+b]=bmax[b];
    lw[it]=logw; if(m<=thr){hit[it]=1; if(logw>mx)mx=logw;}
  }
  const char*nm[4]={"Phi(0.5)","Phi(1)  ","Phi(2)  ","maxPhi(1)"};
  if(beta==0){ for(int q=0;q<4;q++){ printf("TYPICAL H=%d %s",H,nm[q]); for(int b=0;b<4;b++){double t=0; for(long i=0;i<N;i++) t+=rec[i*16+q*4+b]; printf(" %.3f",t/N);} printf("\n"); } }
  else { double W=0,W2=0,B[16]={0}; for(long i=0;i<N;i++) if(hit[i]){double e=exp(lw[i]-mx); W+=e; W2+=e*e; for(int j=0;j<16;j++) B[j]+=e*rec[i*16+j];}
    for(int q=0;q<4;q++){ printf("RARE    H=%d ESS=%.0f %s",H,W*W/W2,nm[q]); for(int b=0;b<4;b++) printf(" %.3f",B[q*4+b]/W); printf("\n"); } }
  return 0;}
/* Build: gcc -O3 -march=native -o e681_class_mgf e681_class_mgf.c -lm
   Run: ./e681_class_mgf 1024 0 4000 1025; ./e681_class_mgf 4096 0 4000 4097; ./e681_class_mgf 1024 1.0 60000 77
   last run (25 Dec 2026, output verbatim; bands of log p/log H: [0,.25] (.25,.5] (.5,.75] (.75,1]):
TYPICAL H=1024 Phi(0.5) 0.771 0.795 0.879 0.952
TYPICAL H=1024 Phi(1)   0.582 0.617 0.748 0.886
TYPICAL H=1024 Phi(2)   0.313 0.346 0.489 0.702
TYPICAL H=1024 maxPhi(1) 0.583 0.665 0.821 0.936
TYPICAL H=4096 Phi(0.5) 0.771 0.797 0.885 0.957
TYPICAL H=4096 Phi(1)   0.582 0.620 0.759 0.898
TYPICAL H=4096 Phi(2)   0.313 0.347 0.503 0.727
TYPICAL H=4096 maxPhi(1) 0.583 0.669 0.836 0.946
RARE    H=1024 ESS=166 Phi(0.5) 0.771 0.797 0.891 0.968
RARE    H=1024 ESS=166 Phi(1)   0.582 0.620 0.769 0.921
RARE    H=1024 ESS=166 Phi(2)   0.313 0.349 0.516 0.779
RARE    H=1024 ESS=166 maxPhi(1) 0.583 0.670 0.857 0.969
   Equal counts give theta/(e^theta-1) = 0.771, 0.582, 0.313; Poisson counts give 1. */
