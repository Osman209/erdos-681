/* Decoupling test. Interval {0..H-1}, random class mod every prime (uniform), primes in increasing order.
   Target APs: AP_i = {k : p_i | k}, for the N primes p_1<...<p_N just above sqrt(H) (pairwise products > H,
   so two APs share at most one element). c_i = survivors of AP_i just before p_i is applied (sifted by all
   primes q < p_i); mu_i = |AP_i| prod_{q<p_i}(1-1/q). Event E_i: c_i >= ceil((1+c) mu_i).
   Estimates P(E_1 and ... and E_N) by importance sampling (class at q chosen with prob ∝ exp(-beta*#live target
   elements in the class)), and P(E_i) by plain sampling; prints log10 of joint / product.
   Usage: joint H N c beta Nsamp seed  (beta=0: plain sampling) */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s; static inline double U(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  int H=atoi(argv[1]),NA=atoi(argv[2]); double c=atof(argv[3]),beta=atof(argv[4]); long NS=atol(argv[5]); s=strtoull(argv[6],0,10)|1;
  int*pr=malloc(sizeof(int)*H),np=0; char*cp=calloc(H+1,1);
  for(int i=2;i<=H;i++){if(!cp[i]){pr[np++]=i;for(long j=(long)i*i;j<=H;j+=i)cp[j]=1;}}
  int sq=(int)ceil(sqrt((double)H)); int ap[64],na=0,i0=0; while(pr[i0]<=sq) i0++;
  for(int j=0;j<NA;j++) ap[na++]=pr[i0+j];
  int pmax=ap[na-1];
  /* positions: union of APs, with owner list (a position can lie in at most... we store per position a bitmask) */
  int*pos=malloc(sizeof(int)*H); unsigned long long*own=malloc(sizeof(unsigned long long)*H); int npos=0;
  for(int k=0;k<H;k++){unsigned long long m=0; for(int j=0;j<na;j++) if(k%ap[j]==0) m|=1ULL<<j; if(m){pos[npos]=k; own[npos]=m; npos++;}}
  double mu[64]; int thr[64]; for(int j=0;j<na;j++){int L=0; for(int k=0;k<H;k++) if(k%ap[j]==0) L++; double v=L; for(int t=0;pr[t]<ap[j];t++) v*=1-1.0/pr[t]; mu[j]=v; thr[j]=(int)ceil((1+c)*v);}
  char*live=malloc(npos); int*cnt=calloc(pmax+1,sizeof(int)); int*seen=malloc(sizeof(int)*(pmax+1));
  double sw=0,sw2=0; long hits=0; long single[64]={0};
  for(long it=0;it<NS;it++){
    for(int i=0;i<npos;i++) live[i]=1; unsigned long long done=0, ok=0; double logw=0;
    for(int t=0;t<np && pr[t]<=pmax;t++){ int q=pr[t];
      for(int j=0;j<na;j++) if(ap[j]==q){ int cc=0; for(int i=0;i<npos;i++) if(live[i]&&(own[i]>>j&1)) cc++; done|=1ULL<<j; if(cc>=thr[j]) ok|=1ULL<<j; }
      int ns=0; for(int i=0;i<npos;i++) if(live[i] && (own[i]&~done)){int r=pos[i]%q; if(!cnt[r]++) seen[ns++]=r;}
      double Z=(q-ns); for(int j=0;j<ns;j++) Z+=exp(-beta*cnt[seen[j]]);
      double u=U()*Z; int pick; double a=0;
      if(u<q-ns){ /* uniform among empty classes: pick any class with cnt 0 */ do{pick=(int)(U()*q);}while(cnt[pick]); }
      else { a=q-ns; pick=seen[ns-1]; for(int j=0;j<ns;j++){a+=exp(-beta*cnt[seen[j]]); if(u<a){pick=seen[j];break;}} }
      double pq=exp(-beta*cnt[pick])/Z; logw+= -log((double)q)-log(pq);
      for(int j=0;j<ns;j++) cnt[seen[j]]=0;
      for(int i=0;i<npos;i++) if(live[i] && pos[i]%q==pick) live[i]=0;
    }
    if(beta==0) for(int j=0;j<na;j++) if(ok>>j&1) single[j]++;
    if(ok==(1ULL<<na)-1){ double w=exp(logw); sw+=w; sw2+=w*w; hits++; }
  }
  double P=sw/NS, rel= hits? sqrt(sw2/NS-P*P)/sqrt((double)NS)/P : 1e9;
  printf("JOINT H=%d N=%d c=%.2f beta=%.2f samples=%ld hits=%ld P=%.4e rel=%.3f  primes:",H,na,c,beta,NS,hits,P,rel);
  for(int j=0;j<na;j++) printf(" %d(mu=%.2f,thr=%d)",ap[j],mu[j],thr[j]);
  if(beta==0){ printf("\nSINGLE"); for(int j=0;j<na;j++) printf(" %.5e",(double)single[j]/NS); }
  printf("\n"); return 0;}
/* Build: gcc -O3 -march=native -o e681_ap_joint_tail e681_ap_joint_tail.c -lm
   last runs (25 Dec 2026, output verbatim, prime lists cut):
JOINT H=4096 N=8 c=0.50 beta=0.00 samples=2000000 hits=0 P=0.0000e+00
SINGLE 1.61800e-03 3.28600e-03 1.54300e-02 2.14385e-02 1.11095e-02 2.82160e-02 5.06340e-02 2.96060e-02
JOINT H=4096 N=1 c=0.50 beta=0.00 samples=2000000 hits=3311 P=1.6555e-03 rel=0.017
JOINT H=4096 N=2 c=0.50 beta=0.00 samples=2000000 hits=8 P=4.0000e-06 rel=0.354
JOINT H=4096 N=2 c=0.50 beta=0.30 samples=400000 hits=44 P=4.4998e-06 rel=0.159
JOINT H=4096 N=2 c=0.50 beta=0.60 samples=400000 hits=590 P=5.6087e-06 rel=0.049
JOINT H=4096 N=2 c=0.50 beta=1.00 samples=400000 hits=6355 P=5.4809e-06 rel=0.020
JOINT H=4096 N=4 c=0.50 beta=0.60 samples=400000 hits=8 P=1.0140e-08 rel=0.564
JOINT H=4096 N=4 c=0.50 beta=1.00 samples=400000 hits=179 P=9.4277e-09 rel=0.235
JOINT H=4096 N=4 c=0.50 beta=1.50 samples=400000 hits=2175 P=9.7234e-09 rel=0.255
JOINT H=4096 N=4 c=0.50 beta=2.00 samples=400000 hits=11843 P=2.4733e-09 rel=0.247
JOINT H=4096 N=6 c=0.50 beta=1.50 samples=400000 hits=159 P=9.0371e-14 rel=0.622
JOINT H=4096 N=6 c=0.50 beta=2.00 samples=400000 hits=808 P=3.3575e-14 rel=0.134
JOINT H=4096 N=6 c=0.50 beta=2.50 samples=400000 hits=2009 P=3.1006e-14 rel=0.165
JOINT H=4096 N=8: no hits for beta = 0.3 ... 3.0
   Products of singles: N=2 5.32e-6, N=4 1.76e-9, N=6 5.51e-13. For N >= 6 (and N=4 at beta=2) the estimates
   disagree with each other and are not reliable. */
