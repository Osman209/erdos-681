
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
static uint64_t s=88172645463325252ULL; static inline uint64_t rnd(){s^=s<<13;s^=s>>7;s^=s<<17;return s;}
int main(){int K=51,Z=K*K; char*c=calloc(Z+1,1); int pr[1000],np=0;
for(int i=2;i<=Z;i++){if(!c[i]){if(i>2)pr[np++]=i;for(int j=i*i;j<=Z;j+=i)c[j]=1;}}
long N=20000000,bad=0;
for(long t=0;t<N;t++){unsigned char blocked[64]={0}; int left=(K-1)/2;
 for(int i=0;i<np;i++){int p=pr[i]; int a=1+rnd()%(p-1); /* a mod p nonzero */
  /* p | a-1+k  <=>  k = (1-a) mod p (+ multiples of p) */
  for(int k=((1-a)%p+p)%p; k<=K; k+=p){ if(k>=3 && (k&1) && !blocked[k>>1] && (long)k*k>=p){blocked[k>>1]=1; left--;} }
  if(!left)break;}
 if(!left)bad++;}
printf("%.6e %.1e\n",(double)bad/N, (double)bad/N*0 + sqrt((double)bad)/N); return 0;}
/* Monte Carlo check of c_2(51): 2e7 samples of a random nonzero class of a mod every prime p <= 51^2.
   Build: gcc -O3 -march=native -o e681_cK_mc51 e681_cK_mc51.c -lm
   last run (26 Dec 2026, output verbatim: estimate and standard error):
1.367500e-03 8.3e-06
   exact value from e681_cK_dfs.c: c_2(51) = 1.3728464113e-03 */
