/* Interval sieve at level z=H, as in is_tail.c. For each sample record, for every prime p,
   the excess removal D_p = K_p - m/p of the class that p took, and z_p = D_p/sqrt(m/p).
   Per sample: Pos = sum of positive D_p; maxD/Pos; n50 = fewest primes whose D_p add to half of Pos;
   number of primes with D_p>=1 and >=3; share of Pos from picks with z>2 and z>3;
   share of Pos from primes above sqrt(H).
   beta=0: plain averages over all samples. beta>0: importance-weighted averages over S<=lambda/2.
   Usage: spread H beta N seed */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <stdint.h>
static uint64_t s; static inline double U(){s^=s<<13;s^=s>>7;s^=s<<17;return (s>>11)*(1.0/9007199254740992.0);}
static int cmpd(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return x<y?1:x>y?-1:0;}
#define NM 9
int main(int argc,char**argv){
  int H=atoi(argv[1]); double beta=atof(argv[2]); long N=atol(argv[3]); s=strtoull(argv[4],0,10)|1;
  int*pr=malloc(sizeof(int)*H),np=0; char*c=calloc(H+1,1);
  for(int i=2;i<=H;i++){if(!c[i]){pr[np++]=i;for(long j=(long)i*i;j<=H;j+=i)c[j]=1;}}
  double lam=H; for(int i=0;i<np;i++) lam*=1-1.0/pr[i]; int thr=(int)floor(0.5*lam); double sq=sqrt((double)H);
  int*sv=malloc(sizeof(int)*H),*sv2=malloc(sizeof(int)*H),*cnt=calloc(H+1,sizeof(int)),*seen=malloc(sizeof(int)*H);
  double*Dp=malloc(sizeof(double)*np),*srt=malloc(sizeof(double)*np);
  double*rec=malloc(sizeof(double)*N*NM),*lw=malloc(sizeof(double)*N); char*hit=calloc(N,1); double mx=-1e300;
  for(long it=0;it<N;it++){
    int m=H; for(int k=0;k<H;k++) sv[k]=k; double logw=0, pos=0,z2=0,z3=0,big=0,m2s=0; int n1=0,n3=0;
    for(int i=0;i<np;i++){ int p=pr[i]; int ns=0;
      for(int j=0;j<m;j++){int r=sv[j]%p; if(!cnt[r]++) seen[ns++]=r;}
      int cm=0; for(int j=0;j<ns;j++) if(cnt[seen[j]]>cm) cm=cnt[seen[j]]; double sh=beta*cm;
      double Z=(p-ns)*exp(-sh); for(int j=0;j<ns;j++) Z+=exp(beta*cnt[seen[j]]-sh);
      double u=U()*Z; int pick=-1; double a=(p-ns)*exp(-sh);
      if(u>=a){ for(int j=0;j<ns;j++){a+=exp(beta*cnt[seen[j]]-sh); if(u<a){pick=seen[j];break;}} if(pick<0)pick=seen[ns-1]; }
      double lq= pick<0 ? (-sh-log(Z)) : (beta*cnt[pick]-sh-log(Z)); logw+= -log((double)p) - lq;
      double mu=(double)m/p, K= pick<0?0:cnt[pick], D=K-mu; Dp[i]=D;
      if(D>0){ pos+=D; double z= mu>0? D/sqrt(mu):0; if(mu>=2 && z>2) z2+=D; if(mu>=2 && z>3) z3+=D; if(mu>=2) m2s+=D; if(p>sq) big+=D; }
      if(D>=1) n1++; if(D>=3) n3++;
      for(int j=0;j<ns;j++) cnt[seen[j]]=0;
      if(pick>=0){int m2=0; for(int j=0;j<m;j++) if(sv[j]%p!=pick) sv2[m2++]=sv[j]; int*t=sv;sv=sv2;sv2=t; m=m2;}
    }
    int k=0; for(int i=0;i<np;i++) if(Dp[i]>0) srt[k++]=Dp[i]; qsort(srt,k,sizeof(double),cmpd);
    double acc=0; int n50=0; while(n50<k && acc<pos/2){acc+=srt[n50++];}
    double v[NM]={pos, k?srt[0]/pos:0, n50, n1, n3, pos>0?z2/pos:0, pos>0?z3/pos:0, pos>0?big/pos:0, pos>0?m2s/pos:0};
    for(int q=0;q<NM;q++) rec[it*NM+q]=v[q];
    lw[it]=logw; if(m<=thr){hit[it]=1; if(logw>mx)mx=logw;}
  }
  const char*nm="Pos maxD/Pos n50 #D>=1 #D>=3 share(mu>=2,z>2) share(mu>=2,z>3) share(p>sqrtH) share(mu>=2)";
  double B[NM]={0},W=0,W2=0;
  for(long i=0;i<N;i++){ double e = beta==0 ? 1.0 : (hit[i]?exp(lw[i]-mx):0); if(e==0) continue; W+=e; W2+=e*e; for(int q=0;q<NM;q++) B[q]+=e*rec[i*NM+q]; }
  printf("%s H=%d lambda=%.1f ESS=%.0f  [%s]:", beta==0?"TYPICAL":"RARE   ",H,lam,W*W/W2,nm);
  for(int q=0;q<NM;q++) printf(" %.3f",B[q]/W); printf("\n"); return 0;}
/* Build: gcc -O3 -march=native -o e681_deficit_spread e681_deficit_spread.c -lm
   Run: ./e681_deficit_spread 512 0 20000 5; ... 512 1.0 60000 6; ... 1024 0 10000 7; ... 1024 1.0 60000 8
   last run (25 Dec 2026, output verbatim):
TYPICAL H=512 lambda=45.7 ESS=20000  [Pos maxD/Pos n50 #D>=1 #D>=3 share(mu>=2,z>2) share(mu>=2,z>3) share(p>sqrtH) share(mu>=2)]: 18.980 0.090 9.174 3.858 0.004 0.000 0.000 0.890 0.190
RARE    H=512 lambda=45.7 ESS=795  [Pos maxD/Pos n50 #D>=1 #D>=3 share(mu>=2,z>2) share(mu>=2,z>3) share(p>sqrtH) share(mu>=2)]: 39.787 0.056 15.333 10.086 0.047 0.001 0.000 0.906 0.176
TYPICAL H=1024 lambda=82.6 ESS=10000  [Pos maxD/Pos n50 #D>=1 #D>=3 share(mu>=2,z>2) share(mu>=2,z>3) share(p>sqrtH) share(mu>=2)]: 33.705 0.061 15.110 6.434 0.035 0.000 0.000 0.891 0.207
RARE    H=1024 lambda=82.6 ESS=96  [Pos maxD/Pos n50 #D>=1 #D>=3 share(mu>=2,z>2) share(mu>=2,z>3) share(p>sqrtH) share(mu>=2)]: 70.053 0.040 24.673 17.144 0.391 0.002 0.000 0.899 0.203
   (H=1024 rare: effective sample size 96, rough.) */
