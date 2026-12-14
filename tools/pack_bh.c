// Equal-circle packing optimizer (maximize common radius r of N circles in a container).
// Containers: Q = circular quadrant {x>=0,y>=0,x^2+y^2<=1}; T = isosceles right triangle
// with vertices (0,0),(1,0),(0,1); R<w> = rectangle [0,1]x[0,w].
// Method: monotonic basin hopping. Each local step minimizes a smooth penalty
//   F(x;R) = sum_{i<j} max(0,4R^2-d_ij^2)^2 + sum_i sum_c max(0,-g_c(x_i;R))^2
// with L-BFGS at a target radius R slightly above the current best certified radius.
// Certified radius of a set of centres: min( min d_ij/2 , min boundary distance ).
// usage: pack_bh C N init_file|- seconds seed [outfile]
//   init_file: lines "i x y" (Packomania format) or '-' for random start.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>

static char C; static double W=1.0; static int N;
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static const double S2=1.41421356237309504880;

static double bdist(double x,double y){ // distance from centre to container boundary (>=0 inside)
  double a=fmin(x,y);
  if(C=='Q') return fmin(a, 1.0-sqrt(x*x+y*y));
  if(C=='T') return fmin(a, (1.0-x-y)/S2);
  return fmin(fmin(a,1.0-x),W-y);
}
static double cert(const double*p){
  double m=1e9; for(int i=0;i<N;i++){ double b=bdist(p[2*i],p[2*i+1]); if(b<m) m=b; }
  double md=1e9; for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){ double dx=p[2*i]-p[2*j],dy=p[2*i+1]-p[2*j+1]; double d=dx*dx+dy*dy; if(d<md) md=d; }
  md=sqrt(md)/2; return md<m?md:m;
}
// cell grid for pairs
static int *head,*nxt,G; static double cs;
static double F(const double*p,double R,double*g){
  double f=0; memset(g,0,2*N*sizeof(double)); double R4=4*R*R;
  cs=2*R; G=(int)(1.0/cs)+2; if(C=='R'&&W>1) G=(int)(W/cs)+2; if(G>400) G=400; double inv=1.0/cs;
  for(int c=0;c<G*G;c++) head[c]=-1;
  for(int i=0;i<N;i++){ int cx=(int)(p[2*i]*inv), cy=(int)(p[2*i+1]*inv); if(cx<0)cx=0; if(cy<0)cy=0; if(cx>=G)cx=G-1; if(cy>=G)cy=G-1; int c=cx*G+cy; nxt[i]=head[c]; head[c]=i; }
  for(int cx=0;cx<G;cx++) for(int cy=0;cy<G;cy++) for(int i=head[cx*G+cy];i>=0;i=nxt[i]){
    for(int ax=cx-1;ax<=cx+1;ax++) for(int ay=cy-1;ay<=cy+1;ay++){ if(ax<0||ay<0||ax>=G||ay>=G) continue;
      for(int j=head[ax*G+ay];j>=0;j=nxt[j]){ if(j<=i) continue; double dx=p[2*i]-p[2*j],dy=p[2*i+1]-p[2*j+1]; double d=dx*dx+dy*dy; double o=R4-d;
        if(o>0){ f+=o*o; double c4=-4*o; g[2*i]+=c4*dx; g[2*i+1]+=c4*dy; g[2*j]-=c4*dx; g[2*j+1]-=c4*dy; } } } }
  for(int i=0;i<N;i++){ double x=p[2*i],y=p[2*i+1]; double v;
    v=x-R; if(v<0){ f+=v*v; g[2*i]+=2*v; }
    v=y-R; if(v<0){ f+=v*v; g[2*i+1]+=2*v; }
    if(C=='Q'){ double rr=x*x+y*y, L=(1-R)*(1-R); v=L-rr; if(v<0){ f+=v*v; g[2*i]+=2*v*(-2*x); g[2*i+1]+=2*v*(-2*y);} }
    else if(C=='T'){ v=(1-x-y)/S2-R; if(v<0){ f+=v*v; g[2*i]+=2*v*(-1/S2); g[2*i+1]+=2*v*(-1/S2);} }
    else { v=1-x-R; if(v<0){f+=v*v; g[2*i]-=2*v;} v=W-y-R; if(v<0){f+=v*v; g[2*i+1]-=2*v;} }
  }
  return f;
}
#define MM 8
static double lbfgs(double*x,double R,int maxit){
  int n=2*N; static double *s=0,*y,*g,*gn,*d,*xn,*rho,*al; if(!s){ s=malloc(MM*n*8); y=malloc(MM*n*8); g=malloc(n*8); gn=malloc(n*8); d=malloc(n*8); xn=malloc(n*8); rho=malloc(MM*8); al=malloc(MM*8);}
  double f=F(x,R,g); int k=0,cnt=0;
  for(int it=0;it<maxit && f>1e-30;it++){
    memcpy(d,g,n*8); int m=cnt<MM?cnt:MM;
    for(int i=0;i<m;i++){ int j=(k-1-i+MM)%MM; double a=0; for(int t=0;t<n;t++) a+=s[j*n+t]*d[t]; a*=rho[j]; al[j]=a; for(int t=0;t<n;t++) d[t]-=a*y[j*n+t]; }
    if(m>0){ int j=(k-1+MM)%MM; double sy=0,yy=0; for(int t=0;t<n;t++){sy+=s[j*n+t]*y[j*n+t]; yy+=y[j*n+t]*y[j*n+t];} double gam=sy/yy; for(int t=0;t<n;t++) d[t]*=gam; }
    else { double gn2=0; for(int t=0;t<n;t++) gn2+=d[t]*d[t]; double sc=1e-3/sqrt(gn2+1e-300); for(int t=0;t<n;t++) d[t]*=sc; }
    for(int i=m-1;i>=0;i--){ int j=(k-1-i+MM)%MM; double b=0; for(int t=0;t<n;t++) b+=y[j*n+t]*d[t]; b*=rho[j]; for(int t=0;t<n;t++) d[t]+=s[j*n+t]*(al[j]-b); }
    double gd=0; for(int t=0;t<n;t++) gd+=g[t]*d[t]; if(gd<=0){ cnt=0; continue; }
    double step=1, fn; int ok=0;
    for(int ls=0;ls<40;ls++){ for(int t=0;t<n;t++) xn[t]=x[t]-step*d[t]; fn=F(xn,R,gn); if(fn<=f-1e-4*step*gd){ok=1;break;} step*=0.5; }
    if(!ok){ if(cnt==0) break; cnt=0; continue; }
    int j=k%MM; double sy=0; for(int t=0;t<n;t++){ s[j*n+t]=xn[t]-x[t]; y[j*n+t]=gn[t]-g[t]; sy+=s[j*n+t]*y[j*n+t]; }
    if(sy>1e-300){ rho[j]=1/sy; k++; cnt++; }
    memcpy(x,xn,n*8); memcpy(g,gn,n*8); f=fn;
  }
  return f;
}
static void rand_inside(double*x,double*y){ do{ *x=ur(); *y=ur()*(C=='R'?W:1); }while(bdist(*x,*y)<0); }
int main(int argc,char**argv){
  if(argc<6){fprintf(stderr,"usage: C N init secs seed [out]\n");return 1;}
  C=argv[1][0]; if(C=='R') W=atof(argv[1]+1); N=atoi(argv[2]); double secs=atof(argv[4]); rs=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+3;
  const char*out=(argc>6&&strcmp(argv[6],"-"))?argv[6]:NULL;
  head=malloc(400*400*sizeof(int)); nxt=malloc(N*sizeof(int));
  double *best=malloc(2*N*8),*cur=malloc(2*N*8);
  if(strcmp(argv[3],"-")){ FILE*fp=fopen(argv[3],"r"); int i; double a,b; int c=0; while(fscanf(fp,"%d %lf %lf",&i,&a,&b)==3 && c<N){best[2*c]=a;best[2*c+1]=b;c++;} fclose(fp); if(c!=N){fprintf(stderr,"read %d\n",c);return 2;} }
  else { for(int i=0;i<N;i++) rand_inside(&best[2*i],&best[2*i+1]); double R=0.3/sqrt(N); for(int r=0;r<60;r++){ lbfgs(best,R,3000); double c=cert(best); R=(c>0?c:R*0.9)*1.02; } }
  double rb=cert(best); double r0=rb; fprintf(stderr,"start cert r = %.15f\n",rb);
  clock_t t0=clock(); long tries=0, acc=0;
  double delta = argc>7? atof(argv[7]) : 2e-5;   // relative radius increase aimed at
  int maxit = N<100? 3000 : 5000;
  double R=rb*(1+delta); double *xs=malloc(2*N*8); memcpy(xs,best,2*N*8);
  double Es=lbfgs(xs,R,maxit);
  while((double)(clock()-t0)/CLOCKS_PER_SEC < secs){
    memcpy(cur,xs,2*N*8); tries++;
    int mode=rnd()%4;
    if(mode==0){ for(int i=0;i<2*N;i++) cur[i]+= rb*0.1*(2*ur()-1); }
    else if(mode==1){ int c0=rnd()%N; double cx=cur[2*c0],cy=cur[2*c0+1]; for(int i=0;i<N;i++){ double dx=cur[2*i]-cx,dy=cur[2*i+1]-cy; if(dx*dx+dy*dy<36*rb*rb){ cur[2*i]+=rb*0.5*(2*ur()-1); cur[2*i+1]+=rb*0.5*(2*ur()-1);} } }
    else if(mode==2){ int i=rnd()%N; rand_inside(&cur[2*i],&cur[2*i+1]); }
    else { int i=rnd()%N,j=rnd()%N; rand_inside(&cur[2*i],&cur[2*i+1]); rand_inside(&cur[2*j],&cur[2*j+1]); }
    double E=lbfgs(cur,R,maxit);
    if(E<Es){ memcpy(xs,cur,2*N*8); Es=E; acc++; }
    double c=cert(xs);
    if(c>rb*(1+1e-14)){
      memcpy(best,xs,2*N*8); rb=c;
      fprintf(stderr,"[%.1fs] try %ld: r = %.15f (gain %.3e rel) E=%.2e\n",(double)(clock()-t0)/CLOCKS_PER_SEC,tries,rb,(rb-r0)/r0,Es);
      if(out){ FILE*fo=fopen(out,"w"); for(int i=0;i<N;i++) fprintf(fo,"%4d %.17f %.17f\n",i+1,best[2*i],best[2*i+1]); fclose(fo);}
      if(Es<1e-26){ R=rb*(1+delta); Es=lbfgs(xs,R,maxit); }
    }
  }
  // final polish: local maximisation of the certified radius around the best configuration
  for(double d=1e-5; d>1e-14; d*=0.5){ for(int rep=0;rep<3;rep++){ memcpy(cur,best,2*N*8); lbfgs(cur,rb*(1+d),20000); double c=cert(cur); if(c>rb){ rb=c; memcpy(best,cur,2*N*8); } else break; } }
  if(out){ FILE*fo=fopen(out,"w"); for(int i=0;i<N;i++) fprintf(fo,"%4d %.17f %.17f\n",i+1,best[2*i],best[2*i+1]); fclose(fo);}
  printf("N=%d C=%c start=%.15f final=%.15f rel_gain=%.3e tries=%ld acc=%ld\n",N,C,r0,rb,(rb-r0)/r0,tries,acc);
  return 0;
}
