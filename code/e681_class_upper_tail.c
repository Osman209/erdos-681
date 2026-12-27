/* Interval sieve at level z=H with uniform random classes (plain sampling). Before each prime p with
   mu=m/p>=5, count the classes mod p holding at least (1+c)mu survivors, c=0.2,...,1.0, and the number
   that a Poisson(mu) count per class would give (p*P(Pois(mu)>=ceil((1+c)mu))). Report, per bin of mu,
   observed / Poisson-expected totals.  Usage: ctail H N seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s; static inline double U(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*(1.0/9007199254740992.0);}
static double ptail(double mu,int k){ /* P(Pois(mu)>=k) */ double lp=-mu+k*log(mu)-lgamma(k+1.0), t=0; for(int j=k;j<k+2000;j++){double v=exp(lp); t+=v; if(v<1e-18*t && j>k+5)break; lp+=log(mu)-log(j+1.0);} return t;}
int main(int argc,char**argv){
  int H=atoi(argv[1]); long N=atol(argv[2]); s=strtoull(argv[3],0,10)|1;
  int*pr=malloc(sizeof(int)*H),np=0; char*c=calloc(H+1,1);
  for(int i=2;i<=H;i++){if(!c[i]){pr[np++]=i;for(long j=(long)i*i;j<=H;j+=i)c[j]=1;}}
  int*sv=malloc(sizeof(int)*H),*sv2=malloc(sizeof(int)*H),*cnt=calloc(H+1,sizeof(int));
  double cs[5]={0.2,0.4,0.6,0.8,1.0}; double edges[5]={0.5,0.8,1.0,1.5,1e18};
  double obs[4][5]={{0}}, exq[4][5]={{0}}; long np_bin[4]={0}; double musum[4]={0};
  for(long it=0;it<N;it++){
    int m=H; for(int k=0;k<H;k++) sv[k]=k;
    for(int i=0;i<np;i++){ int p=pr[i]; double mu=(double)m/p;
      int pick=(int)(U()*p);
      if(mu>=5){ for(int r=0;r<p;r++) cnt[r]=0; for(int j=0;j<m;j++) cnt[sv[j]%p]++;
        double uu=log((double)H/p)/log((double)p); if(uu<edges[0]) goto skip; int b=0; while(b<3 && uu>=edges[b+1]) b++; np_bin[b]++; musum[b]+=mu;
        for(int q=0;q<5;q++){ int k=(int)ceil((1+cs[q])*mu); int o=0; for(int r=0;r<p;r++) if(cnt[r]>=k) o++; obs[b][q]+=o; exq[b][q]+=p*ptail(mu,k);} skip:; }
      int m2=0; for(int j=0;j<m;j++) if(sv[j]%p!=pick) sv2[m2++]=sv[j]; int*t=sv;sv=sv2;sv2=t; m=m2;
    }
  }
  const char*bn[4]={"u .5-.8 ","u .8-1  ","u 1-1.5 ","u 1.5+  "};
  for(int b=0;b<4;b++){ if(!np_bin[b]) continue; printf("UTAIL H=%d %s mean mu=%.1f primes=%ld  obs/Poisson (Poisson count) for c=0.2..1.0:",H,bn[b],musum[b]/np_bin[b],np_bin[b]);
    for(int q=0;q<5;q++) printf("  %.3g (%.3g)", exq[b][q]>0? obs[b][q]/exq[b][q]:0, exq[b][q]); printf("\n"); }
  return 0;}
/* Bins of u = log(H/p)/log p (the sieve parameter of the class: an AP of length H/p sifted by the primes below p).
   Build: gcc -O3 -march=native -o e681_class_upper_tail e681_class_upper_tail.c -lm
   Run: ./e681_class_upper_tail 4096 1000 11; ./e681_class_upper_tail 16384 200 12; ./e681_class_upper_tail 65536 30 13
   last run (25 Dec 2026, output verbatim):
UTAIL H=4096 u .8-1   mean mu=6.6 primes=7006  obs/Poisson (Poisson count) for c=0.2..1.0:  0.69 (1.66e+05)  0.267 (8.34e+04)  0.0626 (4.08e+04)  0.00793 (1.67e+04)  0.000503 (5.97e+03)
UTAIL H=4096 u 1-1.5  mean mu=14.6 primes=9000  obs/Poisson (Poisson count) for c=0.2..1.0:  0.321 (9.57e+04)  0.0327 (3.27e+04)  0.000731 (9.57e+03)  0 (2.44e+03)  0 (633)
UTAIL H=4096 u 1.5+   mean mu=380.7 primes=9000  obs/Poisson (Poisson count) for c=0.2..1.0:  0.000249 (8.03e+03)  0 (698)  0 (33.4)  0 (0.886)  0 (0.0137)
UTAIL H=16384 u .5-.8  mean mu=6.2 primes=3675  obs/Poisson (Poisson count) for c=0.2..1.0:  0.778 (2.81e+05)  0.43 (1.5e+05)  0.172 (7.15e+04)  0.0522 (3.22e+04)  0.0103 (1.27e+04)
UTAIL H=16384 u .8-1   mean mu=10.7 primes=3200  obs/Poisson (Poisson count) for c=0.2..1.0:  0.59 (1.39e+05)  0.172 (5.66e+04)  0.0363 (1.99e+04)  0.00182 (5.51e+03)  0 (1.29e+03)
UTAIL H=16384 u 1-1.5  mean mu=25.4 primes=3200  obs/Poisson (Poisson count) for c=0.2..1.0:  0.193 (4.74e+04)  0.0104 (1.06e+04)  0 (1.7e+03)  0 (198)  0 (18.8)
UTAIL H=16384 u 1.5+   mean mu=940.8 primes=3000  obs/Poisson (Poisson count) for c=0.2..1.0:  0 (2.73e+03)  0 (75.8)  0 (0.711)  0 (0.00248)  0 (3.3e-06)
UTAIL H=65536 u .5-.8  mean mu=7.7 primes=2571  obs/Poisson (Poisson count) for c=0.2..1.0:  0.797 (5.45e+05)  0.495 (2.8e+05)  0.255 (1.27e+05)  0.11 (5.24e+04)  0.0372 (1.96e+04)
UTAIL H=65536 u .8-1   mean mu=17.7 primes=1110  obs/Poisson (Poisson count) for c=0.2..1.0:  0.473 (8.24e+04)  0.101 (2.36e+04)  0.0101 (5.13e+03)  0 (824)  0 (113)
UTAIL H=65536 u 1-1.5  mean mu=47.8 primes=930  obs/Poisson (Poisson count) for c=0.2..1.0:  0.107 (1.66e+04)  0.00237 (1.69e+03)  0 (99.4)  0 (3.37)  0 (0.0752)
UTAIL H=65536 u 1.5+   mean mu=2499.0 primes=690  obs/Poisson (Poisson count) for c=0.2..1.0:  0 (276)  0 (0.472)  0 (7.5e-05)  0 (1.47e-09)  0 (3.65e-15)
   Only primes with mu = m/p >= 5 are counted; in the bin u .5-.8 this cut keeps only the smallest primes of the bin. */
