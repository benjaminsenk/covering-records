// Search for a linear [n,k,>=d]_q code as a multiset of n points in PG(k-1,q)
// such that every hyperplane contains at most m = n-d points.
// Local search (simulated annealing on total excess) with swap moves.
// usage: proj_sa q k n d [seed] [maxiters] [T0]
// On success prints the k x n generator matrix (columns = points), entries as integers
// in the field representation below, and exits 0.
// Field representation: q prime -> integers mod q. q=4,8: polynomial basis over GF(2),
// modulus x^2+x+1 / x^3+x+1, element = bit pattern. q=9: a+b*i, i^2=-1 ... we use
// GF(9)=GF(3)[x]/(x^2+1)... x^2+1 is irreducible over GF(3); element = a + 3*b.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>

static int q,k,n,d,m;
static int add[16][16], mul[16][16];
static uint64_t rs;
static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double urand(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }

static void field(void){
  for(int a=0;a<q;a++)for(int b=0;b<q;b++){
    if(q==2||q==3||q==5||q==7){ add[a][b]=(a+b)%q; mul[a][b]=(a*b)%q; }
    else if(q==4||q==8){ add[a][b]=a^b; int deg=(q==4)?2:3, mod=(q==4)?0x7:0xB; int r=0,x=a,y=b;
      while(y){ if(y&1) r^=x; y>>=1; x<<=1; if(x&(1<<deg)) x^=mod; } mul[a][b]=r; }
    else if(q==9){ int a0=a%3,a1=a/3,b0=b%3,b1=b/3; add[a][b]=(a0+b0)%3+3*((a1+b1)%3);
      // (a0+a1 x)(b0+b1 x), x^2=-1
      int c0=(a0*b0 - a1*b1)%3; if(c0<0)c0+=3; int c1=(a0*b1+a1*b0)%3; mul[a][b]=c0+3*c1; }
  }
}
static int NP; static unsigned char *pts; // NP x k
static int npH; static int *inc; // NP x npH : hyperplanes through point
int main(int argc,char**argv){
  if(argc<5){fprintf(stderr,"usage: q k n d [seed] [iters] [T0]\n");return 1;}
  q=atoi(argv[1]);k=atoi(argv[2]);n=atoi(argv[3]);d=atoi(argv[4]); m=n-d;
  rs=(argc>5?strtoull(argv[5],0,10):1)*0x9E3779B97F4A7C15ULL+7;
  long iters=argc>6?atol(argv[6]):200000000L; double T=argc>7?atof(argv[7]):0.6;
  field();
  // enumerate normalized vectors (first nonzero coordinate = 1)
  long tot=1; for(int i=0;i<k;i++) tot*=q;
  NP=(tot-1)/(q-1); pts=malloc((size_t)NP*k);
  int c=0; unsigned char v[16];
  for(long x=1;x<tot;x++){ long y=x; for(int i=0;i<k;i++){v[i]=y%q;y/=q;} int f=0; while(v[f]==0)f++; if(v[f]!=1) continue; memcpy(pts+(size_t)c*k,v,k); c++; }
  long tk1=tot/q; npH=(tk1-1)/(q-1);
  inc=malloc((size_t)NP*npH*sizeof(int)); int *cnt=calloc(NP,sizeof(int));
  for(int h=0;h<NP;h++) for(int p=0;p<NP;p++){ int s=0; for(int i=0;i<k;i++) s=add[s][mul[pts[(size_t)h*k+i]][pts[(size_t)p*k+i]]]; if(s==0){ inc[(size_t)p*npH+cnt[p]++]=h; } }
  for(int p=0;p<NP;p++) if(cnt[p]!=npH){fprintf(stderr,"incidence error\n");return 3;}
  int *hc=calloc(NP,sizeof(int)); int *sel=malloc(n*sizeof(int)); int *mult=calloc(NP,sizeof(int));
  for(int i=0;i<n;i++){ sel[i]=rnd()%NP; mult[sel[i]]++; for(int j=0;j<npH;j++) hc[inc[(size_t)sel[i]*npH+j]]++; }
  long E=0; for(int h=0;h<NP;h++) if(hc[h]>m) E+=hc[h]-m;
  long best=E;
  int SAMPLE = NP<400?NP:400;
  for(long it=0; it<iters && E>0; it++){
    int i=rnd()%n; int p=sel[i];
    long gain=0; for(int j=0;j<npH;j++){ int h=inc[(size_t)p*npH+j]; if(hc[h]>m) gain++; hc[h]--; }
    int bestr=-1; long bestinc=1L<<40; int ties=0;
    for(int s=0;s<SAMPLE;s++){ int r = (SAMPLE==NP)? s : (int)(rnd()%NP); if(r==p) continue;
      long a=0; const int *ir=inc+(size_t)r*npH; for(int j=0;j<npH;j++) if(hc[ir[j]]>=m) a++;
      if(a<bestinc){bestinc=a;bestr=r;ties=1;} else if(a==bestinc){ ties++; if(rnd()%ties==0) bestr=r; } }
    long dE = bestinc - gain;
    if(dE<=0 || urand()<exp(-dE/T)){
      for(int j=0;j<npH;j++) hc[inc[(size_t)bestr*npH+j]]++; sel[i]=bestr; mult[p]--; mult[bestr]++; E+=dE;
      if(E<best){best=E;}
    } else { for(int j=0;j<npH;j++) hc[inc[(size_t)p*npH+j]]++; }
    if((it&0xFFFFF)==0) fprintf(stderr,"it %ld E %ld best %ld\n",it,E,best);
  }
  if(E>0){ fprintf(stderr,"FAILED best excess %ld\n",best); return 2; }
  // sanity recompute
  memset(hc,0,NP*sizeof(int)); for(int i=0;i<n;i++) for(int j=0;j<npH;j++) hc[inc[(size_t)sel[i]*npH+j]]++;
  for(int h=0;h<NP;h++) if(hc[h]>m){fprintf(stderr,"internal error\n");return 4;}
  printf("q=%d n=%d k=%d d>=%d\n",q,n,k,d);
  for(int r=0;r<k;r++){ for(int i=0;i<n;i++) printf(i?" %d":"%d",pts[(size_t)sel[i]*k+r]); printf("\n"); }
  return 0;
}
