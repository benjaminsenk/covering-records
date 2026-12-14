// Search for [n,k,>=d]_q codes whose projective point multiset is invariant under a
// cyclic subgroup of order g of a Singer cycle of PG(k-1,q)  (g | N=(q^k-1)/(q-1), g | n).
// Points split into N/g orbits of size g; choose t=n/g orbits (with multiplicity) so that
// every hyperplane holds at most m=n-d points. Simulated annealing over orbit multiplicities.
// usage: orbit_sa q k n d g [seed] [iters] [T0] [maxmult]
// Output: generator matrix (same format/field representation as proj_sa).
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
static int q,k,n,d,m,g;
static int add[16][16], mul[16][16], inv[16];
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static void field(void){
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){
    if(q==2||q==3||q==5||q==7){ add[a][b]=(a+b)%q; mul[a][b]=(a*b)%q; }
    else if(q==4||q==8){ add[a][b]=a^b; int deg=(q==4)?2:3, mod=(q==4)?0x7:0xB; int r=0,x=a,y=b;
      while(y){ if(y&1) r^=x; y>>=1; x<<=1; if(x&(1<<deg)) x^=mod; } mul[a][b]=r; }
    else { int a0=a%3,a1=a/3,b0=b%3,b1=b/3; add[a][b]=(a0+b0)%3+3*((a1+b1)%3);
      int c0=((a0*b0 - a1*b1)%3+3)%3; int c1=(a0*b1+a1*b0)%3; mul[a][b]=c0+3*c1; } }
  for(int a=1;a<q;a++) for(int b=1;b<q;b++) if(mul[a][b]==1) inv[a]=b;
}
static long tot; static int N;
static long vidx(const unsigned char*v){ long r=0; for(int i=k-1;i>=0;i--) r=r*q+v[i]; return r; }
static void norm(unsigned char*v){ int f=0; while(f<k&&v[f]==0) f++; int c=inv[v[f]]; for(int i=0;i<k;i++) v[i]=mul[c][v[i]]; }
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: q k n d g [seed] [iters] [T0] [maxmult]\n");return 1;}
  q=atoi(argv[1]);k=atoi(argv[2]);n=atoi(argv[3]);d=atoi(argv[4]);g=atoi(argv[5]); m=n-d;
  rs=(argc>6?strtoull(argv[6],0,10):1)*0x9E3779B97F4A7C15ULL+11;
  long iters=argc>7?atol(argv[7]):100000000L; double T0=argc>8?atof(argv[8]):0.5; int maxmult=argc>9?atoi(argv[9]):1;
  field(); tot=1; for(int i=0;i<k;i++) tot*=q; N=(tot-1)/(q-1);
  if(N%g || n%g){fprintf(stderr,"g must divide N=%d and n\n",N);return 1;}
  // find primitive polynomial: companion matrix acting on vectors; need order of x mod f = q^k-1
  unsigned char f[16]; int found=0; unsigned char *v=malloc(k);
  for(long c=0;c<tot && !found;c++){ long y=c; for(int i=0;i<k;i++){f[i]=y%q;y/=q;} if(f[0]==0) continue;
    // x * vector: v represents poly sum v_i x^i ; multiply by x mod (x^k - sum f_i x^i)
    memset(v,0,k); v[0]=1; long ord=0;
    do{ unsigned char top=v[k-1]; for(int i=k-1;i>0;i--) v[i]=v[i-1]; v[0]=0; for(int i=0;i<k;i++) v[i]=add[v[i]][mul[top][f[i]]]; ord++;
        int one=(v[0]==1); for(int i=1;i<k&&one;i++) if(v[i]) one=0; if(one) break; } while(ord<tot);
    if(ord==tot-1) found=1; }
  if(!found){fprintf(stderr,"no primitive poly\n");return 3;}
  // enumerate points; index map
  int *pid=malloc(tot*sizeof(int)); unsigned char *pts=malloc((size_t)N*k); int c=0;
  for(long x=0;x<tot;x++) pid[x]=-1;
  for(long x=1;x<tot;x++){ long y=x; for(int i=0;i<k;i++){v[i]=y%q;y/=q;} int fz=0; while(v[fz]==0)fz++; if(v[fz]!=1) continue; memcpy(pts+(size_t)c*k,v,k); pid[x]=c++; }
  // sigma: multiplication by x (Singer), as permutation on points
  int *sig=malloc(N*sizeof(int)); unsigned char w[16];
  for(int p=0;p<N;p++){ memcpy(w,pts+(size_t)p*k,k); unsigned char top=w[k-1]; for(int i=k-1;i>0;i--) w[i]=w[i-1]; w[0]=0; for(int i=0;i<k;i++) w[i]=add[w[i]][mul[top][f[i]]]; norm(w); sig[p]=pid[vidx(w)]; }
  // tau = sigma^(N/g): orbits of size g
  int step=N/g; int *orb=malloc(N*sizeof(int)); for(int p=0;p<N;p++) orb[p]=-1; int no=0; int *rep=malloc(N*sizeof(int));
  int *tau=malloc(N*sizeof(int)); for(int p=0;p<N;p++){ int r=p; for(int s=0;s<step;s++) r=sig[r]; tau[p]=r; }
  for(int p=0;p<N;p++) if(orb[p]<0){ int r=p,cnt=0; do{ orb[r]=no; r=tau[r]; cnt++; }while(r!=p); if(cnt!=g){fprintf(stderr,"orbit size %d != g\n",cnt);return 4;} rep[no++]=p; }
  int NO=no;
  // hyperplanes: use every point vector as dual vector; hyperplane orbits: choose reps by
  // computing, for each hyperplane h, its count vector; hyperplanes in the same orbit have equal
  // count vectors (group-invariant point set), so it suffices to check all hyperplanes but dedupe rows.
  int *row=malloc((size_t)N*NO*sizeof(int)); // count of points of orbit o in hyperplane h
  memset(row,0,(size_t)N*NO*sizeof(int));
  for(int h=0;h<N;h++) for(int p=0;p<N;p++){ int s=0; for(int i=0;i<k;i++) s=add[s][mul[pts[(size_t)h*k+i]][pts[(size_t)p*k+i]]]; if(!s) row[(size_t)h*NO+orb[p]]++; }
  // dedupe rows
  int *M=malloc((size_t)N*NO*sizeof(int)); int NH=0;
  for(int h=0;h<N;h++){ int dup=0; for(int j=0;j<NH&&!dup;j++) if(!memcmp(M+(size_t)j*NO,row+(size_t)h*NO,NO*sizeof(int))) dup=1; if(!dup){ memcpy(M+(size_t)NH*NO,row+(size_t)h*NO,NO*sizeof(int)); NH++; } }
  // transpose for column access
  int *MT=malloc((size_t)NO*NH*sizeof(int)); for(int j=0;j<NH;j++) for(int o=0;o<NO;o++) MT[(size_t)o*NH+j]=M[(size_t)j*NO+o];
  int t=n/g; int *x=calloc(NO,sizeof(int)); int *hc=calloc(NH,sizeof(int));
  for(int i=0;i<t;i++){ int o; do{o=rnd()%NO;}while(x[o]>=maxmult); x[o]++; for(int j=0;j<NH;j++) hc[j]+=MT[(size_t)o*NH+j]; }
  long E=0; for(int j=0;j<NH;j++) if(hc[j]>m) E+=hc[j]-m;
  double T=T0; long best=E;
  for(long it=0; it<iters && E>0; it++){
    int a; do{a=rnd()%NO;}while(x[a]==0); int b; do{b=rnd()%NO;}while(b==a||x[b]>=maxmult);
    long dE=0; const int*ca=MT+(size_t)a*NH,*cb=MT+(size_t)b*NH;
    for(int j=0;j<NH;j++){ int o=hc[j], nw=o-ca[j]+cb[j]; dE += (nw>m?nw-m:0)-(o>m?o-m:0); }
    if(dE<=0 || urand()<exp(-dE/T)){ for(int j=0;j<NH;j++) hc[j]+=cb[j]-ca[j]; x[a]--; x[b]++; E+=dE; if(E<best) best=E; }
    T*=0.999999; if(T<0.05) T=T0; // reheats
  }
  if(E>0){fprintf(stderr,"FAILED best %ld (NO=%d NH=%d)\n",best,NO,NH);return 2;}
  printf("q=%d n=%d k=%d d>=%d  (invariant under Singer subgroup of order %d)\n",q,n,k,d,g);
  // output columns: orbit points
  int col=0; unsigned char *G=malloc((size_t)k*n);
  for(int o=0;o<NO;o++) for(int r=0;r<x[o];r++){ int p=rep[o]; for(int s=0;s<g;s++){ for(int i=0;i<k;i++) G[(size_t)i*n+col]=pts[(size_t)p*k+i]; col++; p=tau[p]; } }
  for(int i=0;i<k;i++){ for(int j=0;j<n;j++) printf(j?" %d":"%d",G[(size_t)i*n+j]); printf("\n"); }
  return 0;
}
