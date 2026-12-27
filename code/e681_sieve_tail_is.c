/* Lower tail of the interval sieve at level z = H (step (b) of the d_K bound).
   Interval {0,...,H-1}; for each prime p <= H a uniform class c mod p is removed.
   S = number of survivors, lambda = H prod_{p<=H}(1-1/p). Estimate P(S <= t*lambda)
   by sequential importance sampling: class c chosen with prob ∝ exp(beta*removed(c)),
   likelihood-ratio weights carried in logs. beta = 0 is plain Monte Carlo.
   Usage: is_tail H t beta N seed   ->  prints log10 of the estimate, rel. error, hit rate */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s; static inline double U(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  int H=atoi(argv[1]); double t=atof(argv[2]), beta=atof(argv[3]); long N=atol(argv[4]); s=strtoull(argv[5],0,10)|1;
  int*pr=malloc(sizeof(int)*H),np=0; char*c=calloc(H+1,1);
  for(int i=2;i<=H;i++){if(!c[i]){pr[np++]=i;for(long j=(long)i*i;j<=H;j+=i)c[j]=1;}}
  double lam=H; for(int i=0;i<np;i++) lam*=1-1.0/pr[i]; int thr=(int)floor(t*lam);
  int*sv=malloc(sizeof(int)*H),*sv2=malloc(sizeof(int)*H),*cnt=calloc(H+1,sizeof(int)),*seen=malloc(sizeof(int)*H);
  double *lw=malloc(sizeof(double)*N); long hits=0; double mx=-1e300;
  for(long it=0;it<N;it++){
    int m=H; for(int k=0;k<H;k++) sv[k]=k; double logw=0;
    for(int i=0;i<np && m>thr;i++){ int p=pr[i]; int ns=0;
      for(int j=0;j<m;j++){int r=sv[j]%p; if(!cnt[r]++) seen[ns++]=r;}
      int cm=0; for(int j=0;j<ns;j++) if(cnt[seen[j]]>cm) cm=cnt[seen[j]]; double sh=beta*cm;
      double Z=(p-ns)*exp(-sh); for(int j=0;j<ns;j++) Z+=exp(beta*cnt[seen[j]]-sh);
      double u=U()*Z; int pick=-1; double acc=(p-ns)*exp(-sh);
      if(u>=acc){ for(int j=0;j<ns;j++){acc+=exp(beta*cnt[seen[j]]-sh); if(u<acc){pick=seen[j];break;}} if(pick<0)pick=seen[ns-1]; }
      double lq= pick<0 ? (-sh-log(Z)) : (beta*cnt[pick]-sh-log(Z)); logw+= -log((double)p) - lq;
      for(int j=0;j<ns;j++) cnt[seen[j]]=0;
      if(pick>=0){int m2=0; for(int j=0;j<m;j++) if(sv[j]%p!=pick) sv2[m2++]=sv[j]; int*tmp=sv;sv=sv2;sv2=tmp; m=m2;}
    }
    /* remaining primes (if loop stopped early) do not matter: S only decreases */
    if(m<=thr){ lw[hits++]=logw; if(logw>mx) mx=logw; }
  }
  double sum=0,sum2=0; for(long i=0;i<hits;i++){double e=exp(lw[i]-mx); sum+=e; sum2+=e*e;}
  double mean=sum/N, var=sum2/N-mean*mean; if(var<0)var=0;
  double rel= hits? sqrt(var/N)/mean : 1e9;
  printf("H=%d t=%.2f lambda=%.2f thr=%d beta=%.2f N=%ld hits=%ld log10P=%.4f rel=%.3f\n",H,t,lam,thr,beta,N,hits, hits?(log(mean)+mx)/log(10):-999.0, rel);
  return 0;}
/* Build: gcc -O3 -march=native -o e681_sieve_tail_is e681_sieve_tail_is.c -lm
   Check against plain Monte Carlo (beta=0), H=128, t=0.5:
H=128 t=0.50 lambda=14.57 thr=7 beta=0.00 N=2000000 hits=725 log10P=-3.4407 rel=0.037
H=128 t=0.50 lambda=14.57 thr=7 beta=1.20 N=200000 hits=97286 log10P=-3.4457 rel=0.006
   last run (25 Dec 2026, output verbatim, best beta per H):
H=256 t=0.50 lambda=25.69 thr=12 beta=1.10 N=100000 hits=30520 log10P=-5.8085 rel=0.013
H=512 t=0.50 lambda=45.70 thr=22 beta=1.10 N=100000 hits=37161 log10P=-9.1241 rel=0.024
H=1024 t=0.50 lambda=82.58 thr=41 beta=1.10 N=100000 hits=47734 log10P=-14.8188 rel=0.045
H=2048 t=0.50 lambda=150.43 thr=75 beta=1.10 N=100000 hits=57868 log10P=-25.5185 rel=0.201
H=4096 t=0.50 lambda=275.89 thr=137 beta=0.90 N=100000 hits=1291 log10P=-45.9713 rel=0.224
   other beta values at each H agree to within 0.2 in log10P.
   -lnP / lambda = 0.545 0.521 0.460 0.413 0.391 0.384 ;  -lnP / sqrt(H) = 0.701 0.836 0.928 1.066 1.298 1.654
   for H = 128 ... 4096. */
