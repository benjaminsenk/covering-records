// Covering design search C(v,k,t) <= b by simulated annealing
// (Nurmela–Östergård style neighbourhood). Writes blocks (1-based points) to stdout on success.
// usage: cover_sa v k t b [seed] [iters] [T0] [cool]
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <math.h>
#include <string.h>

typedef uint64_t u64;
static int v,k,t,b;
static u64 binom[70][70];
static u64 rng_s;
static inline u64 rnd(void){ rng_s^=rng_s<<13; rng_s^=rng_s>>7; rng_s^=rng_s<<17; return rng_s; }
static inline double urand(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static u64 rank_set(u64 m){ // colex rank of a t-subset bitmask
  u64 r=0; int i=1;
  while(m){ int p=__builtin_ctzll(m); r+=binom[p][i]; i++; m&=m-1; }
  return r;
}
static u64 unrank(u64 r,int s){ u64 m=0; for(int i=s;i>=1;i--){ int p=i-1; while(binom[p+1][i]<=r) p++; r-=binom[p][i]; m|=1ULL<<p; } return m; }

static unsigned short *cov; static u64 NT; static u64 *blk;
static u64 *unc; static int64_t *pos; static u64 nunc;
static void unc_add(u64 r){ pos[r]=nunc; unc[nunc++]=r; }
static void unc_del(u64 r){ u64 p=pos[r]; u64 last=unc[--nunc]; unc[p]=last; pos[last]=p; pos[r]=-1; }

// enumerate t-subsets of mask m that contain point x; apply delta
static int sub_pts[64];
static void for_subsets(u64 m,int x,int d,int apply,long *cnt){
  // t-1 subsets of (m without x), plus x
  u64 rest=m&~(1ULL<<x); int n=0; while(rest){int p=__builtin_ctzll(rest);sub_pts[n++]=p;rest&=rest-1;}
  int idx[64]; int s=t-1;
  for(int i=0;i<s;i++) idx[i]=i;
  while(1){
    u64 S=1ULL<<x; for(int i=0;i<s;i++) S|=1ULL<<sub_pts[idx[i]];
    u64 r=rank_set(S);
    if(apply){ if(d>0){ if(cov[r]==0) unc_del(r); cov[r]++; } else { cov[r]--; if(cov[r]==0) unc_add(r);} }
    else { if(d>0 && cov[r]==0) (*cnt)--; if(d<0 && cov[r]==1) (*cnt)++; }
    int i=s-1; while(i>=0 && idx[i]==n-s+i) i--; if(i<0) break; idx[i]++; for(int j=i+1;j<s;j++) idx[j]=idx[j-1]+1;
  }
}
int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"usage\n");return 1;}
  v=atoi(argv[1]);k=atoi(argv[2]);t=atoi(argv[3]);b=atoi(argv[4]);
  rng_s = argc>5? strtoull(argv[5],0,10)*2654435761ULL+12345 : 88172645463325252ULL;
  long iters = argc>6? atol(argv[6]) : 100000000L;
  double T = argc>7? atof(argv[7]) : 1.0;
  double cool = argc>8? atof(argv[8]) : 0.99999;
  for(int n=0;n<70;n++){binom[n][0]=1;for(int r=1;r<=n;r++)binom[n][r]=binom[n-1][r-1]+(r<=n-1?binom[n-1][r]:0);}
  NT=binom[v][t]; cov=calloc(NT,2); unc=malloc(NT*8); pos=malloc(NT*8); nunc=0;
  for(u64 r=0;r<NT;r++){pos[r]=-1;}
  for(u64 r=0;r<NT;r++) unc_add(r);
  blk=malloc(b*8);
  for(int i=0;i<b;i++){ u64 m=0; int c=0; while(c<k){int p=rnd()%v; if(!(m>>p&1)){m|=1ULL<<p;c++;}} blk[i]=m;
    // add all t-subsets
    int pts[64],n=0; u64 mm=m; while(mm){pts[n++]=__builtin_ctzll(mm);mm&=mm-1;}
    int idx[64]; for(int j=0;j<t;j++) idx[j]=j;
    while(1){ u64 S=0; for(int j=0;j<t;j++) S|=1ULL<<pts[idx[j]]; u64 r=rank_set(S); if(cov[r]==0) unc_del(r); cov[r]++;
      int j=t-1; while(j>=0&&idx[j]==k-t+j) j--; if(j<0)break; idx[j]++; for(int q=j+1;q<t;q++) idx[q]=idx[q-1]+1; }
  }
  long best=nunc;
  for(long it=0; it<iters && nunc>0; it++){
    u64 r=unc[rnd()%nunc]; u64 S=unrank(r,t);
    // pick a block meeting S in t-1 points (random among a few tries), else random block
    int bi=-1;
    for(int tries=0;tries<4*b;tries++){ int c=rnd()%b; if(__builtin_popcountll(blk[c]&S)==t-1){bi=c;break;} }
    if(bi<0) bi=rnd()%b;
    u64 B=blk[bi];
    u64 miss=S&~B; int y=__builtin_ctzll(miss); // point to add (first missing)
    // choose x in B\S to remove
    u64 cand=B&~S; int nc=__builtin_popcountll(cand); int pick=rnd()%nc; u64 cc=cand; for(int q=0;q<pick;q++) cc&=cc-1; int x=__builtin_ctzll(cc);
    long delta=0;
    u64 B2=(B&~(1ULL<<x));
    // removing x: subsets containing x in B
    for_subsets(B,x,-1,0,&delta);
    // adding y: subsets containing y in B2|y  (evaluate after removal — approximate by checking cov counts minus removal overlap: none overlap since removed sets contain x, added contain y)
    for_subsets(B2|(1ULL<<y),y,+1,0,&delta);
    if(delta<=0 || urand()<exp(-delta/T)){
      for_subsets(B,x,-1,1,NULL); blk[bi]=B2|(1ULL<<y); for_subsets(blk[bi],y,+1,1,NULL);
      if((long)nunc<best){best=nunc;}
    }
    T*=cool; if(T<0.02) T=0.02;
    if((it&((1L<<24)-1))==0) fprintf(stderr,"it %ld unc %lu best %ld T %.4f\n",it,(unsigned long)nunc,best,T);
  }
  if(nunc==0){ for(int i=0;i<b;i++){ u64 m=blk[i]; int f=1; while(m){ printf(f?"%d":" %d",__builtin_ctzll(m)+1); f=0; m&=m-1;} printf("\n"); } return 0; }
  fprintf(stderr,"FAILED, uncovered %lu\n",(unsigned long)nunc); return 2;
}
