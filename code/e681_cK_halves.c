/* Exact c_d(K) (d=2 by default) for Erdos 681 by inclusion-exclusion over
   sets T of odd offsets 3<=k<=K required open, pruned: a set whose classes fill
   all p-1 nonzero classes of some prime contributes 0, and so does every superset.
   c(K) = sum_T (-1)^|T| prod_{3<=p<=K^d} (1 - nu_p(T)/(p-1)). */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
static int K, D, np, *pr, *cnt; static unsigned char **used; static int offs[200], no;
static double total; static long long nodes;
static void dfs(int idx, double prod, int sgn){
  total += sgn*prod; nodes++;
  for(int j=idx;j<no;j++){
    int k=offs[j]; long long lim=1; for(int e=0;e<D;e++) lim*=k;
    int changed[4000], nc=0, zero=0; double np2=prod;
    for(int i=0;i<np && pr[i]<=lim;i++){
      int p=pr[i]; int c=((1-k)%p+p)%p; if(!c||used[i][c]) continue;
      double f0=1.0-(double)cnt[i]/(p-1); cnt[i]++; used[i][c]=1; changed[nc++]=i;
      if(cnt[i]==p-1){zero=1;break;}
      np2*= (1.0-(double)cnt[i]/(p-1))/f0;
    }
    if(!zero) dfs(j+1,np2,-sgn);
    for(int t=0;t<nc;t++){int i=changed[t]; int p=pr[i]; int c=((1-k)%p+p)%p; used[i][c]=0; cnt[i]--;}
  }
}
int main(int argc,char**argv){
  K=atoi(argv[1]); D=argc>2?atoi(argv[2]):2; long long Z=1; for(int e=0;e<D;e++) Z*=K;
  char*s=calloc(Z+1,1); pr=malloc(sizeof(int)*Z); np=0;
  for(long long i=2;i<=Z;i++){ if(!s[i]){ if(i>2) pr[np++]=i; for(long long j=i*i;j<=Z;j+=i) s[j]=1; } }
  cnt=calloc(np,sizeof(int)); used=malloc(sizeof(void*)*np);
  for(int i=0;i<np;i++) used[i]=calloc(pr[i],1);
  int lo=argc>3?atoi(argv[3]):3; no=0; for(int k=(lo|1);k<=K;k+=2) if(k>=3) offs[no++]=k;
  dfs(0,1.0,1);
  printf("RESULT d=%d K=%d c=%.10e nodes=%lld\n",D,K,total,nodes);
  return 0;
}
/* Same as e681_cK_dfs.c with a third argument lo: only odd offsets lo <= k <= K.
   b_R(K) = ./e681_cK_halves K 2 (m+2), b_L = c_2(m), m the largest odd number <= K/2.
   last run (25 Dec 2026, output verbatim):
RESULT K=25 c=1.9745e-02 bL=c(11)=1.4674e-01 bR=1.7933e-01  c/(bL*bR)=0.750  log(1/c)=3.92 log(1/bL)+log(1/bR)=3.64
RESULT K=35 c=7.0273e-03 bL=c(17)=6.5017e-02 bR=1.4550e-01  c/(bL*bR)=0.743  log(1/c)=4.96 log(1/bL)+log(1/bR)=4.66
RESULT K=45 c=2.4045e-03 bL=c(21)=3.8132e-02 bR=9.1416e-02  c/(bL*bR)=0.690  log(1/c)=6.03 log(1/bL)+log(1/bR)=5.66
RESULT K=55 c=8.5490e-04 bL=c(27)=1.7243e-02 bR=7.0522e-02  c/(bL*bR)=0.703  log(1/c)=7.06 log(1/bL)+log(1/bR)=6.71
RESULT K=65 c=3.5657e-04 bL=c(31)=8.9141e-03 bR=5.4507e-02  c/(bL*bR)=0.734  log(1/c)=7.94 log(1/bL)+log(1/bR)=7.63
RESULT K=75 c=1.4376e-04 bL=c(37)=5.1715e-03 bR=3.9428e-02  c/(bL*bR)=0.705  log(1/c)=8.85 log(1/bL)+log(1/bR)=8.50
*/
