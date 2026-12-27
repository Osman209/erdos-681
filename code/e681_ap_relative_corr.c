/* Same setting as joint.c (plain sampling). For the N APs AP_i = {k: p_i | k}, p_i the first N primes above sqrt(H),
   record at the time of p_i both c_i (survivors in AP_i) and m_i (survivors in the whole interval), and the
   relative excess x_i = c_i - m_i/p_i (removal by p_i above its mean if p_i took class 0).
   Prints pairwise correlations of c_i, of m_i, and of x_i, and var(x_i)/(m_i/p_i).  Usage: relcorr H N Nsamp seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s; static inline double U(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*(1.0/9007199254740992.0);}
int main(int argc,char**argv){
  int H=atoi(argv[1]),na=atoi(argv[2]); long NS=atol(argv[3]); s=strtoull(argv[4],0,10)|1;
  int*pr=malloc(sizeof(int)*H),np=0; char*cp=calloc(H+1,1);
  for(int i=2;i<=H;i++){if(!cp[i]){pr[np++]=i;for(long j=(long)i*i;j<=H;j+=i)cp[j]=1;}}
  int sq=(int)ceil(sqrt((double)H)),i0=0; while(pr[i0]<=sq) i0++; int ap[64]; for(int j=0;j<na;j++) ap[j]=pr[i0+j]; int pmax=ap[na-1];
  char*alive=malloc(H); double A[3][64]={{0}},B[3][64][64]={{{0}}}; double mus[64]={0};
  for(long it=0;it<NS;it++){
    for(int k=0;k<H;k++) alive[k]=1; int m=H; double v[3][64];
    for(int t=0;t<np && pr[t]<=pmax;t++){ int q=pr[t];
      for(int j=0;j<na;j++) if(ap[j]==q){ int cc=0; for(int k=0;k<H;k+=q) cc+=alive[k]; v[0][j]=cc; v[1][j]=m; v[2][j]=cc-(double)m/q; mus[j]+=(double)m/q; }
      int r=(int)(U()*q); for(int k=r;k<H;k+=q) if(alive[k]){alive[k]=0;m--;}   /* removes class r: k ≡ r mod q (shift is immaterial) */
    }
    for(int g=0;g<3;g++) for(int a=0;a<na;a++){A[g][a]+=v[g][a]; for(int b=0;b<na;b++) B[g][a][b]+=v[g][a]*v[g][b];}
  }
  const char*nm[3]={"c_i ","m_i ","x_i "};
  for(int g=0;g<3;g++){ double rs=0; int n=0; for(int a=0;a<na;a++) for(int b=a+1;b<na;b++){double ma=A[g][a]/NS,mb=A[g][b]/NS; double va=B[g][a][a]/NS-ma*ma,vb=B[g][b][b]/NS-mb*mb; rs+=(B[g][a][b]/NS-ma*mb)/sqrt(va*vb); n++;}
    printf("RESULT H=%d N=%d samples=%ld mean pairwise corr of %s = %.4f\n",H,na,NS,nm[g],rs/n); }
  printf("RESULT var(x_i)/mean(m_i/p_i):"); for(int a=0;a<na;a++){double ma=A[2][a]/NS; printf(" %.3f",(B[2][a][a]/NS-ma*ma)/(mus[a]/NS));} printf("\n");
  return 0;}
/* Build: gcc -O3 -march=native -o e681_ap_relative_corr e681_ap_relative_corr.c -lm
   last run (25 Dec 2026, output verbatim):
RESULT H=4096 N=8 samples=300000 mean pairwise corr of c_i  = 0.0110
RESULT H=4096 N=8 samples=300000 mean pairwise corr of m_i  = 0.8956
RESULT H=4096 N=8 samples=300000 mean pairwise corr of x_i  = 0.0090
RESULT var(x_i)/mean(m_i/p_i): 0.298 0.313 0.329 0.344 0.360 0.376 0.388 0.395
RESULT H=16384 N=8 samples=60000 mean pairwise corr of c_i  = 0.0036
RESULT H=16384 N=8 samples=60000 mean pairwise corr of m_i  = 0.9415
RESULT H=16384 N=8 samples=60000 mean pairwise corr of x_i  = 0.0026
RESULT var(x_i)/mean(m_i/p_i): 0.305 0.313 0.325 0.337 0.341 0.353 0.357 0.364 */
