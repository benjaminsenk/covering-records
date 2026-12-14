// Basin-hopping global optimisation for clusters with the Dzugutov pair potential
// (original 'o' or modified 'm' parameters, as on the Cambridge Cluster Database).
// usage: dz_bh o|m N init(-|file) seconds seed out [T] [step]
//   init file: N lines "x y z" (CCD points format); if it has N-1 lines an atom is added at a
//   random surface position; if N+1 lines, the highest-energy atom is removed.
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <time.h>
#include <stdint.h>
static double A,B,a,b,c,d; static int m; static int N; static int ZT=0; static double za,zal,zk,zb,zs,zn,zrc,zV0;
static uint64_t rs; static inline uint64_t rnd(void){ rs^=rs<<13; rs^=rs>>7; rs^=rs<<17; return rs; }
static inline double ur(void){ return (rnd()>>11)*(1.0/9007199254740992.0); }
static inline void pot(double r,double*v,double*dv){ // V and dV/dr
  *v=0; *dv=0;
  if(ZT){ if(r>=zrc) return; double e=za*exp(zal*r), r3=1.0/(r*r*r), co=cos(2*zk*r), si=sin(2*zk*r), rep=zb*pow(zs/r,zn);
    *v=e*r3*co+rep+zV0; *dv=e*((zal*r3-3*r3/r)*co-2*zk*r3*si) - zn*rep/r; return; }
  if(r<a){ double e=exp(c/(r-a)); double rm=pow(r,-m); double f=A*(rm-B); *v+=f*e; *dv+= A*(-m*rm/r)*e + f*e*(-c/((r-a)*(r-a))); }
  if(r<b){ double e=B*exp(d/(r-b)); *v+=e; *dv+= e*(-d/((r-b)*(r-b))); }
}
static double energy(const double*x,double*g){
  double E=0; if(g) memset(g,0,3*N*8);
  for(int i=0;i<N;i++) for(int j=i+1;j<N;j++){
    double dx=x[3*i]-x[3*j],dy=x[3*i+1]-x[3*j+1],dz=x[3*i+2]-x[3*j+2]; double r2=dx*dx+dy*dy+dz*dz; if(r2>=b*b) continue;
    double r=sqrt(r2),v,dv; pot(r,&v,&dv); E+=v; if(g){ double f=dv/r; g[3*i]+=f*dx; g[3*i+1]+=f*dy; g[3*i+2]+=f*dz; g[3*j]-=f*dx; g[3*j+1]-=f*dy; g[3*j+2]-=f*dz; } }
  return E;
}
#define MM 10
static double lbfgs(double*x,int maxit){
  int n=3*N; static double *s=0,*y,*g,*gn,*dd,*xn,*rho,*al; if(!s){ s=malloc(MM*n*8);y=malloc(MM*n*8);g=malloc(n*8);gn=malloc(n*8);dd=malloc(n*8);xn=malloc(n*8);rho=malloc(MM*8);al=malloc(MM*8);}
  double f=energy(x,g); int k=0,cnt=0;
  for(int it=0;it<maxit;it++){
    double gg=0; for(int t=0;t<n;t++) gg+=g[t]*g[t]; if(gg<1e-11) break;
    memcpy(dd,g,n*8); int mm=cnt<MM?cnt:MM;
    for(int i=0;i<mm;i++){ int j=(k-1-i+MM)%MM; double q=0; for(int t=0;t<n;t++) q+=s[j*n+t]*dd[t]; q*=rho[j]; al[j]=q; for(int t=0;t<n;t++) dd[t]-=q*y[j*n+t]; }
    if(mm>0){ int j=(k-1+MM)%MM; double sy=0,yy=0; for(int t=0;t<n;t++){sy+=s[j*n+t]*y[j*n+t];yy+=y[j*n+t]*y[j*n+t];} for(int t=0;t<n;t++) dd[t]*=sy/yy; }
    else { double sc=0.01/sqrt(gg); for(int t=0;t<n;t++) dd[t]*=sc; }
    for(int i=mm-1;i>=0;i--){ int j=(k-1-i+MM)%MM; double q=0; for(int t=0;t<n;t++) q+=y[j*n+t]*dd[t]; q*=rho[j]; for(int t=0;t<n;t++) dd[t]+=s[j*n+t]*(al[j]-q); }
    double gd=0; for(int t=0;t<n;t++) gd+=g[t]*dd[t]; if(gd<=0){cnt=0;continue;}
    double mx=0; for(int t=0;t<n;t++) if(fabs(dd[t])>mx) mx=fabs(dd[t]); double step= mx>0.2? 0.2/mx:1.0; double fn; int ok=0;
    for(int ls=0;ls<30;ls++){ for(int t=0;t<n;t++) xn[t]=x[t]-step*dd[t]; fn=energy(xn,gn); if(fn<=f-1e-4*step*gd){ok=1;break;} step*=0.5; }
    if(!ok){ if(cnt==0) break; cnt=0; continue; }
    if(cnt>=3 && f-fn<1e-12*fabs(f)) { memcpy(x,xn,n*8); f=fn; break; }
    int j=k%MM; double sy=0; for(int t=0;t<n;t++){ s[j*n+t]=xn[t]-x[t]; y[j*n+t]=gn[t]-g[t]; sy+=s[j*n+t]*y[j*n+t]; } if(sy>1e-300){rho[j]=1/sy;k++;cnt++;}
    memcpy(x,xn,n*8); memcpy(g,gn,n*8); f=fn;
  }
  return f;
}
static void center(double*x){ double c3[3]={0,0,0}; for(int i=0;i<N;i++) for(int k=0;k<3;k++) c3[k]+=x[3*i+k]/N; for(int i=0;i<N;i++) for(int k=0;k<3;k++) x[3*i+k]-=c3[k]; }
int main(int argc,char**argv){
  if(argc<7){fprintf(stderr,"usage\n");return 1;}
  if(argv[1][0]=='o'){A=5.82;B=1.280;a=1.87;b=1.94;c=1.10;d=0.27;m=16;} else if(argv[1][0]=='m'){A=3.00;B=2.109;a=1.65;b=1.94;c=0.52;d=0.55;m=4;} else { ZT=1; za=1.58;zal=-0.22;zk=4.120;zb=4.2e8;zs=0.331;zn=18.0;zrc=2.64909;zV0=0.04682632; b=zrc; }
  N=atoi(argv[2]); double secs=atof(argv[4]); rs=strtoull(argv[5],0,10)*0x9E3779B97F4A7C15ULL+1; const char*out=argv[6];
  double T=argc>7?atof(argv[7]):0.8, stp=argc>8?atof(argv[8]):0.36;
  double *x=malloc(3*(N+1)*8),*xb=malloc(3*N*8),*xc=malloc(3*N*8);
  if(strcmp(argv[3],"-")){ FILE*fp=fopen(argv[3],"r"); int cnt=0; double p,q,r; while(fscanf(fp,"%lf %lf %lf",&p,&q,&r)==3 && cnt<=N){ x[3*cnt]=p;x[3*cnt+1]=q;x[3*cnt+2]=r;cnt++; } fclose(fp);
    if(cnt==N-1){ // add atom near a random atom, outward
      double cx=0,cy=0,cz=0; for(int i=0;i<cnt;i++){cx+=x[3*i];cy+=x[3*i+1];cz+=x[3*i+2];} cx/=cnt;cy/=cnt;cz/=cnt; int i=rnd()%cnt; double vx=x[3*i]-cx,vy=x[3*i+1]-cy,vz=x[3*i+2]-cz; double L=sqrt(vx*vx+vy*vy+vz*vz)+1e-9;
      x[3*cnt]=x[3*i]+vx/L*1.0+0.3*(ur()-.5); x[3*cnt+1]=x[3*i+1]+vy/L*1.0+0.3*(ur()-.5); x[3*cnt+2]=x[3*i+2]+vz/L*1.0+0.3*(ur()-.5); }
    else if(cnt==N+1){ int sv=N; N=N+1; double best=-1e9; int wi=0; for(int i=0;i<N;i++){ double e=0; for(int j=0;j<N;j++) if(j!=i){ double dx=x[3*i]-x[3*j],dy=x[3*i+1]-x[3*j+1],dz=x[3*i+2]-x[3*j+2]; double r=sqrt(dx*dx+dy*dy+dz*dz); if(r<b){double v,dv; pot(r,&v,&dv); e+=v;} } if(e>best){best=e;wi=i;} }
      if(rnd()%2) wi=rnd()%N; memmove(x+3*wi,x+3*wi+3,3*(N-1-wi)*8); N=sv; }
    else if(cnt!=N){ fprintf(stderr,"init has %d atoms\n",cnt); return 2; }
  } else { double L=pow(N,1.0/3)*0.9; for(int i=0;i<3*N;i++) x[i]=L*(ur()-0.5); }
  double E=lbfgs(x,20000); center(x); memcpy(xb,x,3*N*8); double Eb=E;
  clock_t t0=clock(); long steps=0;
  while((double)(clock()-t0)/CLOCKS_PER_SEC<secs){
    memcpy(xc,x,3*N*8); steps++;
    if(rnd()%10==0){ // move the least-bound atom to a random surface spot
      int wi=rnd()%N; double cx=0,cy=0,cz=0,R=0; for(int i=0;i<N;i++){cx+=xc[3*i];cy+=xc[3*i+1];cz+=xc[3*i+2];} cx/=N;cy/=N;cz/=N; for(int i=0;i<N;i++){ double dx=xc[3*i]-cx,dy=xc[3*i+1]-cy,dz=xc[3*i+2]-cz; double r=sqrt(dx*dx+dy*dy+dz*dz); if(r>R)R=r;}
      double u=2*ur()-1,ph=2*M_PI*ur(),s=sqrt(1-u*u); xc[3*wi]=cx+R*s*cos(ph); xc[3*wi+1]=cy+R*s*sin(ph); xc[3*wi+2]=cz+R*u; }
    else for(int i=0;i<3*N;i++) xc[i]+=stp*(2*ur()-1);
    double En=lbfgs(xc,20000);
    // reject dissociated
    if(En< E || ur()<exp(-(En-E)/T)){ memcpy(x,xc,3*N*8); E=En; center(x); }
    if(En<Eb-1e-7){ Eb=En; memcpy(xb,xc,3*N*8); center(xb); FILE*fo=fopen(out,"w"); for(int i=0;i<N;i++) fprintf(fo,"%.12f %.12f %.12f\n",xb[3*i],xb[3*i+1],xb[3*i+2]); fclose(fo); }
  }
  printf("N=%d best=%.6f steps=%ld\n",N,Eb,steps);
  return 0;
}
