/* Interval sieve at level z=H, uniform random class mod each prime p<=H, S = survivors in {0..H-1}.
   Plain sampling. Prints, for j=1..10: R_j = E(S-mean)^{2j} / ((2j-1)!! var^j)  (1 for a Gaussian),
   L_j = E[(mean-S)_+^{2j}] / ((2j-1)!! var^j / 2)  (lower side only, 1 for a Gaussian),
   and the Markov bound B_j = E[(mean-S)_+^{2j}] / (mean/2)^{2j} for P(S <= mean/2).
   Usage: moments H N seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s; static inline uint64_t R(){s^=s<<13;s^=s>>7;s^=s<<17;return s;}
int main(int argc,char**argv){
  int H=atoi(argv[1]); long N=atol(argv[2]); s=strtoull(argv[3],0,10)|1;
  int*pr=malloc(sizeof(int)*H),np=0; char*c=calloc(H+1,1);
  for(int i=2;i<=H;i++){if(!c[i]){pr[np++]=i;for(long j=(long)i*i;j<=H;j+=i)c[j]=1;}}
  char*al=malloc(H); int*Sv=malloc(sizeof(int)*N); long low=0;
  for(long it=0;it<N;it++){ for(int k=0;k<H;k++) al[k]=1;
    for(int i=0;i<np;i++){int p=pr[i]; int r=R()%p; for(int k=r;k<H;k+=p) al[k]=0;}
    int S=0; for(int k=0;k<H;k++) S+=al[k]; Sv[it]=S; }
  double m=0; for(long i=0;i<N;i++) m+=Sv[i]; m/=N; double v=0; for(long i=0;i<N;i++) v+=(Sv[i]-m)*(Sv[i]-m); v/=N;
  for(long i=0;i<N;i++) if(Sv[i]<=m/2) low++;
  printf("MOM H=%d N=%ld mean=%.3f var=%.3f var/mean=%.3f  P(S<=mean/2)=%.3e\n",H,N,m,v,v/m,(double)low/N);
  double df=1; for(int j=1;j<=10;j++){ df*= (2*j-1); double a=0,b=0; for(long i=0;i<N;i++){double d=Sv[i]-m; double e=pow(d*d,j); a+=e; if(d<0) b+=e;} a/=N; b/=N;
    printf("MOM H=%d j=%d R_j=%.3f L_j=%.3f Markov_bound=%.3e\n",H,j,a/(df*pow(v,j)),b/(df*pow(v,j)/2),b/pow(m/2,2*j)); }
  return 0;}
/* Build: gcc -O3 -march=native -o e681_sieve_moments e681_sieve_moments.c -lm
   Run: ./e681_sieve_moments 256 2000000 1; ./e681_sieve_moments 1024 400000 2; ./e681_sieve_moments 4096 100000 3
   last run (25 Dec 2026, output verbatim, j=1,5,10 only):
MOM H=256 N=2000000 mean=25.689 var=8.194 var/mean=0.319  P(S<=mean/2)=3.000e-06
MOM H=256 j=1 R_j=1.000 L_j=1.004 Markov_bound=2.493e-02
MOM H=256 j=5 R_j=0.945 L_j=0.992 Markov_bound=1.417e-04
MOM H=256 j=10 R_j=1.059 L_j=1.043 Markov_bound=3.120e-05
MOM H=1024 N=400000 mean=82.574 var=27.907 var/mean=0.338  P(S<=mean/2)=0.000e+00
MOM H=1024 j=1 R_j=1.000 L_j=1.002 Markov_bound=8.204e-03
MOM H=1024 j=5 R_j=0.953 L_j=0.913 Markov_bound=5.071e-07
MOM H=1024 j=10 R_j=0.492 L_j=0.345 Markov_bound=1.560e-10
MOM H=4096 N=100000 mean=275.920 var=96.777 var/mean=0.351  P(S<=mean/2)=0.000e+00
MOM H=4096 j=1 R_j=1.000 L_j=1.002 Markov_bound=2.548e-03
MOM H=4096 j=5 R_j=0.951 L_j=0.982 Markov_bound=1.577e-09
MOM H=4096 j=10 R_j=0.369 L_j=0.306 Markov_bound=1.156e-15
   For j above about 6 at H=1024 and 4096 the sample is too small and the moments are underestimated. */
