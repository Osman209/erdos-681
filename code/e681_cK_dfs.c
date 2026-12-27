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
  no=0; for(int k=3;k<=K;k+=2) offs[no++]=k;
  dfs(0,1.0,1);
  printf("RESULT d=%d K=%d c=%.10e nodes=%lld\n",D,K,total,nodes);
  return 0;
}
/* Build: gcc -O3 -march=native -o e681_cK_dfs e681_cK_dfs.c -lm ; run: ./e681_cK_dfs K [d]
   Agrees with e681_cK.py at K=5 (0.4696044922) and K=25 (0.0197446615).
   last run (25 Dec 2026, output verbatim):
RESULT d=2 K=31 c=8.9140783024e-03 nodes=1343
RESULT d=2 K=35 c=7.0272627775e-03 nodes=2482
RESULT d=2 K=39 c=4.5492026576e-03 nodes=5849
RESULT d=2 K=43 c=2.6692413605e-03 nodes=14064
RESULT d=2 K=47 c=2.0749555976e-03 nodes=23981
RESULT d=2 K=51 c=1.3728464113e-03 nodes=57310
RESULT d=2 K=55 c=8.5490464318e-04 nodes=117849
RESULT d=2 K=59 c=6.0819139527e-04 nodes=192270
RESULT d=2 K=63 c=4.2018985856e-04 nodes=500875
RESULT d=2 K=67 c=2.6795718055e-04 nodes=993402
RESULT d=2 K=71 c=1.8775426361e-04 nodes=1773332
RESULT d=2 K=75 c=1.4376218829e-04 nodes=3668864
RESULT d=2 K=79 c=9.2002731006e-05 nodes=7286421
*/
