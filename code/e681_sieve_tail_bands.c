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
  double *lw=malloc(sizeof(double)*N); double*bd=malloc(sizeof(double)*N*4); int*fin=malloc(sizeof(int)*N); long*idx=malloc(sizeof(long)*N); long hits=0; double mx=-1e300;
  for(long it=0;it<N;it++){
    int m=H; for(int k=0;k<H;k++) sv[k]=k; double logw=0;
    double band[4]={0,0,0,0};
    for(int i=0;i<np;i++){ int p=pr[i]; int ns=0; int mb=m;
      for(int j=0;j<m;j++){int r=sv[j]%p; if(!cnt[r]++) seen[ns++]=r;}
      int cm=0; for(int j=0;j<ns;j++) if(cnt[seen[j]]>cm) cm=cnt[seen[j]]; double sh=beta*cm;
      double Z=(p-ns)*exp(-sh); for(int j=0;j<ns;j++) Z+=exp(beta*cnt[seen[j]]-sh);
      double u=U()*Z; int pick=-1; double acc=(p-ns)*exp(-sh);
      if(u>=acc){ for(int j=0;j<ns;j++){acc+=exp(beta*cnt[seen[j]]-sh); if(u<acc){pick=seen[j];break;}} if(pick<0)pick=seen[ns-1]; }
      double lq= pick<0 ? (-sh-log(Z)) : (beta*cnt[pick]-sh-log(Z)); logw+= -log((double)p) - lq;
      for(int j=0;j<ns;j++) cnt[seen[j]]=0;
      if(pick>=0){int m2=0; for(int j=0;j<m;j++) if(sv[j]%p!=pick) sv2[m2++]=sv[j]; int*tmp=sv;sv=sv2;sv2=tmp; m=m2;}
      if(mb>0&&m>0){int bb=(int)(4*log((double)p)/log((double)H)); if(bb>3)bb=3; band[bb]+=log((double)m/mb)-log(1-1.0/p);}
    }
    /* remaining primes (if loop stopped early) do not matter: S only decreases */
    for(int q=0;q<4;q++) bd[it*4+q]=band[q]; fin[it]=m;
    if(m<=thr){ lw[hits]=logw; idx[hits]=it; hits++; if(logw>mx) mx=logw; }
  }
  double sum=0,sum2=0; for(long i=0;i<hits;i++){double e=exp(lw[i]-mx); sum+=e; sum2+=e*e;}
  double mean=sum/N, var=sum2/N-mean*mean; if(var<0)var=0;
  double rel= hits? sqrt(var/N)/mean : 1e9;
  printf("H=%d t=%.2f lambda=%.2f thr=%d beta=%.2f N=%ld hits=%ld log10P=%.4f rel=%.3f\n",H,t,lam,thr,beta,N,hits, hits?(log(mean)+mx)/log(10):-999.0, rel);
  double W=0,W2=0,B[4]={0,0,0,0}; for(long i=0;i<hits;i++){double e=exp(lw[i]-mx); W+=e; W2+=e*e; for(int q=0;q<4;q++) B[q]+=e*bd[idx[i]*4+q];}
  double U4[4]={0,0,0,0}; for(long i=0;i<N;i++) for(int q=0;q<4;q++) U4[q]+=bd[i*4+q]/N;
  if(hits) printf("BANDS H=%d ESS=%.0f  rare-event mean excess log-removal by log p/log H band [0,.25] (.25,.5] (.5,.75] (.75,1]: %.2f %.2f %.2f %.2f\n",H,W*W/W2,B[0]/W,B[1]/W,B[2]/W,B[3]/W);
  if(beta==0) printf("BANDS H=%d all samples (beta=0) mean: %.3f %.3f %.3f %.3f\n",H,U4[0],U4[1],U4[2],U4[3]);
  return 0;}
/* Build: gcc -O3 -march=native -o e681_sieve_tail_bands e681_sieve_tail_bands.c -lm
   Run: ./e681_sieve_tail_bands H 0.5 beta N seed  (beta=0 also prints the all-sample means)
   last run (25 Dec 2026, output verbatim):
BANDS H=512 all samples (beta=0) mean: -0.000 -0.000 -0.001 -0.003
H=512 t=0.50 lambda=45.70 thr=22 beta=1.00 N=100000 hits=19852 log10P=-9.1043 rel=0.039
BANDS H=512 ESS=669  rare-event mean excess log-removal by log p/log H band [0,.25] (.25,.5] (.5,.75] (.75,1]: -0.00 -0.03 -0.20 -0.51
BANDS H=1024 all samples (beta=0) mean: -0.000 -0.000 -0.001 -0.001
H=1024 t=0.50 lambda=82.58 thr=41 beta=1.00 N=100000 hits=22123 log10P=-14.7862 rel=0.051
BANDS H=1024 ESS=386  rare-event mean excess log-removal by log p/log H band [0,.25] (.25,.5] (.5,.75] (.75,1]: -0.00 -0.03 -0.19 -0.48
BANDS H=2048 all samples (beta=0) mean: 0.000 -0.000 -0.000 -0.001
H=2048 t=0.50 lambda=150.43 thr=75 beta=1.00 N=100000 hits=21527 log10P=-24.9562 rel=0.721
BANDS H=2048 ESS=2  rare-event mean excess log-removal by log p/log H band [0,.25] (.25,.5] (.5,.75] (.75,1]: 0.00 -0.04 -0.14 -0.52
   (H=2048: effective sample size 2, not reliable.) */
