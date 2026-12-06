/* certified version of bb.c, for the weighted three-row problem on V_3(R^4), in quaternion coordinates:
   proves that F = sum_k n_k sum_i log D_ik(p,q)^2 <= fstar everywhere, with equality only at the given orbit points.
   p is restricted to the Voronoi cell of 1 for the binary octahedral group (chart v0 = 1), q runs over the 4 cube
   charts. A box is discarded when (1) the interval/mean value bound gives F <= fstar - 1e-9 on it, or (2) for an
   orbit point P (an exact critical point, with F(P) = fstar), the interval Hessian of F is negative definite on the
   bounding box of the box and P, so that F <= F(P) + grad F(P).(x-P) = fstar there.
   weights may be 0 (a 3-column problem, D running over the 3x3 contractions, whose maximum is on O_3).
   this version runs the jobs listed in amanda_jobs.txt (n1 n2 n3 n4 fstar key chart, key = N for the balanced
   composition of N, using the orbit points of T_N from amanda_points.txt, and 0 otherwise), 8 at a time,
   launching no new job after 6 hours. compile and run: cc -O3 -o amanda amanda.c -lm && ./amanda */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "coef.h"
#define NAME "amanda"
typedef struct { double lo[6], hi[6]; int cw; } Box;
static double n[4], fstar, eps=-1e-9; static int Ntot;
static int npts=0, pcw[4096]; static double px[4096][6];
static long long hesscalls=0, hessprunes=0;
static long long processed=0;
static void imul(double al,double ah,double bl,double bh,double*l,double*h){
  double c1=al*bl,c2=al*bh,c3=ah*bl,c4=ah*bh;
  *l=fmin(fmin(c1,c2),fmin(c3,c4)); *h=fmax(fmax(c1,c2),fmax(c3,c4)); }
static void isq(double l,double h,double*a,double*b){
  if(l<=0&&h>=0){*a=0;} else *a=fmin(l*l,h*h); *b=fmax(l*l,h*h); }
static void expand(const Box*bx,double vl[4],double vh[4],double wl[4],double wh[4]){
  vl[0]=vh[0]=1; for(int a=1;a<4;a++){vl[a]=bx->lo[a-1];vh[a]=bx->hi[a-1];}
  int t=3; for(int b=0;b<4;b++){ if(b==bx->cw){wl[b]=wh[b]=1;} else {wl[b]=bx->lo[t];wh[b]=bx->hi[t];t++;} } }
static double Fpoint(const double v[4],const double w[4]){
  double s=0,v2=0,w2=0;
  for(int i=0;i<3;i++)for(int k=0;k<4;k++){if(n[k]==0)continue; double B=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)B+=A[i][k][a][b]*v[a]*w[b]; s+=n[k]*log(B*B);}
  for(int a=0;a<4;a++){v2+=v[a]*v[a];w2+=w[a]*w[a];}
  return s-3*Ntot*(log(v2)+log(w2)); }
static double upper(const Box*bx){
  double vl[4],vh[4],wl[4],wh[4]; expand(bx,vl,vh,wl,wh);
  double Bl[3][4],Bh[3][4],Awl[3][4][4],Awh[3][4][4],vAl[3][4][4],vAh[3][4][4];
  for(int i=0;i<3;i++)for(int k=0;k<4;k++){
    for(int a=0;a<4;a++){double l=0,h=0;for(int b=0;b<4;b++){double c=A[i][k][a][b]; if(c>=0){l+=c*wl[b];h+=c*wh[b];}else{l+=c*wh[b];h+=c*wl[b];}} Awl[i][k][a]=l;Awh[i][k][a]=h;}
    for(int b=0;b<4;b++){double l=0,h=0;for(int a=0;a<4;a++){double c=A[i][k][a][b]; if(c>=0){l+=c*vl[a];h+=c*vh[a];}else{l+=c*vh[a];h+=c*vl[a];}} vAl[i][k][b]=l;vAh[i][k][b]=h;}
    double l=0,h=0; for(int a=0;a<4;a++){double pl,ph; imul(vl[a],vh[a],Awl[i][k][a],Awh[i][k][a],&pl,&ph); l+=pl;h+=ph;}
    Bl[i][k]=l;Bh[i][k]=h; }
  double v2l=0,v2h=0,w2l=0,w2h=0; for(int a=0;a<4;a++){double x,y; isq(vl[a],vh[a],&x,&y);v2l+=x;v2h+=y; isq(wl[a],wh[a],&x,&y);w2l+=x;w2h+=y;}
  double plain=0; int ok=1;
  for(int i=0;i<3;i++)for(int k=0;k<4;k++){if(n[k]==0)continue; double m=fmax(Bl[i][k]*Bl[i][k],Bh[i][k]*Bh[i][k]); plain+=n[k]*log(fmax(m,1e-300)); if(!(Bl[i][k]>0||Bh[i][k]<0))ok=0;}
  plain-=3*Ntot*(log(v2l)+log(w2l));
  if(!ok) return plain;
  /* interval gradient in the 6 free coordinates */
  double G_l[6],G_h[6]; int t=0;
  for(int a=1;a<4;a++){ double gl=0,gh=0;
    for(int i=0;i<3;i++)for(int k=0;k<4;k++){if(n[k]==0)continue; double rl=1/Bh[i][k],rh=1/Bl[i][k],x,y; imul(Awl[i][k][a],Awh[i][k][a],rl,rh,&x,&y); gl+=2*n[k]*x; gh+=2*n[k]*y;}
    double x,y; imul(vl[a],vh[a],1/v2h,1/v2l,&x,&y); gl-=6*Ntot*y; gh-=6*Ntot*x; G_l[t]=gl;G_h[t]=gh;t++; }
  for(int b=0;b<4;b++){ if(b==bx->cw)continue; double gl=0,gh=0;
    for(int i=0;i<3;i++)for(int k=0;k<4;k++){if(n[k]==0)continue; double rl=1/Bh[i][k],rh=1/Bl[i][k],x,y; imul(vAl[i][k][b],vAh[i][k][b],rl,rh,&x,&y); gl+=2*n[k]*x; gh+=2*n[k]*y;}
    double x,y; imul(wl[b],wh[b],1/w2h,1/w2l,&x,&y); gl-=6*Ntot*y; gh-=6*Ntot*x; G_l[t]=gl;G_h[t]=gh;t++; }
  double vc[4],wc[4],inc=0; Box c=*bx; for(int d=0;d<6;d++){c.lo[d]=c.hi[d]=(bx->lo[d]+bx->hi[d])/2;}
  double a1[4],a2[4]; expand(&c,vc,a1,wc,a2);
  for(int d=0;d<6;d++){double hh=(bx->hi[d]-bx->lo[d])/2; inc+=fmax(G_h[d]*hh,-G_l[d]*hh);}
  double mv=Fpoint(vc,wc)+inc;
  return fmin(plain,mv); }
/* interval Hessian of F on a box (6 free coordinates), then negative definiteness of all matrices in it:
   Cholesky of -Hc - s.1 with s >= Frobenius norm of the radius matrix */
static int concave(const Box*bx){
  hesscalls++;
  double vl[4],vh[4],wl[4],wh[4]; expand(bx,vl,vh,wl,wh);
  int vi[3]={1,2,3}, wi[3], t=0; for(int b=0;b<4;b++) if(b!=bx->cw) wi[t++]=b;
  double Hl[6][6],Hh[6][6]; for(int r=0;r<6;r++)for(int c=0;c<6;c++){Hl[r][c]=0;Hh[r][c]=0;}
  for(int i=0;i<3;i++)for(int k=0;k<4;k++){ if(n[k]==0)continue;
    double Bvl[4],Bvh[4],Bwl[4],Bwh[4];
    for(int a=0;a<4;a++){double l=0,h=0;for(int b=0;b<4;b++){double c=A[i][k][a][b]; if(c>=0){l+=c*wl[b];h+=c*wh[b];}else{l+=c*wh[b];h+=c*wl[b];}} Bvl[a]=l;Bvh[a]=h;}
    for(int b=0;b<4;b++){double l=0,h=0;for(int a=0;a<4;a++){double c=A[i][k][a][b]; if(c>=0){l+=c*vl[a];h+=c*vh[a];}else{l+=c*vh[a];h+=c*vl[a];}} Bwl[b]=l;Bwh[b]=h;}
    double Bl=0,Bh=0; for(int a=0;a<4;a++){double x,y; imul(vl[a],vh[a],Bvl[a],Bvh[a],&x,&y); Bl+=x;Bh+=y;}
    if(!(Bl>0||Bh<0)) return 0;
    double il=1/Bh, ih=1/Bl, gl[6],gh[6];
    for(int r=0;r<3;r++) imul(Bvl[vi[r]],Bvh[vi[r]],il,ih,&gl[r],&gh[r]);
    for(int r=0;r<3;r++) imul(Bwl[wi[r]],Bwh[wi[r]],il,ih,&gl[3+r],&gh[3+r]);
    for(int r=0;r<6;r++)for(int c=0;c<6;c++){
      double x,y; if(r==c) isq(gl[r],gh[r],&x,&y); else imul(gl[r],gh[r],gl[c],gh[c],&x,&y);
      double cr=0; if(r<3&&c>=3) cr=A[i][k][vi[r]][wi[c-3]]; if(r>=3&&c<3) cr=A[i][k][vi[c]][wi[r-3]];
      double xl=cr>=0?cr*il:cr*ih, xh=cr>=0?cr*ih:cr*il;
      Hl[r][c]+=2*n[k]*(xl-y); Hh[r][c]+=2*n[k]*(xh-x); } }
  for(int blk=0;blk<2;blk++){
    double *ul=blk?wl:vl,*uh=blk?wh:vh; int*idx=blk?wi:vi;
    double sl=0,sh=0; for(int a=0;a<4;a++){double x,y; isq(ul[a],uh[a],&x,&y); sl+=x;sh+=y;}
    double il=1/sh, ih=1/sl, i2l=il*il, i2h=ih*ih;
    for(int r=0;r<3;r++)for(int c=0;c<3;c++){
      double x,y; if(r==c) isq(ul[idx[r]],uh[idx[r]],&x,&y); else imul(ul[idx[r]],uh[idx[r]],ul[idx[c]],uh[idx[c]],&x,&y);
      double ql,qh; imul(x,y,i2l,i2h,&ql,&qh);
      double tl=-4*qh, th=-4*ql; if(r==c){tl+=2*il; th+=2*ih;}
      Hl[3*blk+r][3*blk+c]-=3*Ntot*th; Hh[3*blk+r][3*blk+c]-=3*Ntot*tl; } }
  double M[6][6], s=0;
  for(int r=0;r<6;r++)for(int c=0;c<6;c++){double m=(Hl[r][c]+Hh[r][c])/2, d=(Hh[r][c]-Hl[r][c])/2; M[r][c]=-m; s+=d*d;}
  for(int r=0;r<6;r++)for(int c=0;c<r;c++){double m=(M[r][c]+M[c][r])/2; M[r][c]=M[c][r]=m;}
  s=sqrt(s)*(1+1e-9)+1e-9; for(int r=0;r<6;r++) M[r][r]-=s;
  for(int j=0;j<6;j++){ double d=M[j][j]; for(int q=0;q<j;q++) d-=M[j][q]*M[j][q]; if(!(d>1e-9)) return 0; d=sqrt(d); M[j][j]=d;
    for(int r=j+1;r<6;r++){ double e=M[r][j]; for(int q=0;q<j;q++) e-=M[r][q]*M[j][q]; M[r][j]=e/d; } }
  return 1; }
static int near_point(const Box*b){
  double w=0; for(int d=0;d<6;d++) w=fmax(w,b->hi[d]-b->lo[d]);
  if(w>0.02) return 0;
  for(int m=0;m<npts;m++){ if(pcw[m]!=b->cw) continue;
    double dist=0; for(int d=0;d<6;d++){double x=px[m][d]; dist=fmax(dist,fmax(b->lo[d]-x,x-b->hi[d]));}
    if(dist>w) continue;
    Box h=*b; for(int d=0;d<6;d++){h.lo[d]=fmin(h.lo[d],px[m][d])-1e-12; h.hi[d]=fmax(h.hi[d],px[m][d])+1e-12;}
    if(concave(&h)){hessprunes++; return 1;} }
  return 0; }
static int certify(int argc,char**argv){
  if(argc<8){printf("bad job line\n");return 1;}
  for(int k=0;k<4;k++){n[k]=atof(argv[1+k]);} Ntot=(int)(n[0]+n[1]+n[2]+n[3]+0.5);
  fstar=atof(argv[5]); int only=atoi(argv[7]);
  int key=atoi(argv[6]); /* 0: no orbit points; N: the orbit points of T_N listed in NAME_points.txt */
  if(key){ FILE*f=fopen(NAME "_points.txt","r"); if(!f){printf("cannot open " NAME "_points.txt\n");return 1;}
    int NN,cw; double x[6];
    while(npts<4096&&fscanf(f,"%d %d %lf %lf %lf %lf %lf %lf",&NN,&cw,&x[0],&x[1],&x[2],&x[3],&x[4],&x[5])==8) if(NN==key){pcw[npts]=cw; for(int d=0;d<6;d++)px[npts][d]=x[d]; npts++;}
    fclose(f); }
  double c=sqrt(2.0)-1; size_t cap=1<<20; Box*st=malloc(cap*sizeof(Box)); size_t sp=0;
  for(int cw=0;cw<4;cw++){ if(only>=0&&cw!=only)continue; Box b; for(int d=0;d<3;d++){b.lo[d]=-c;b.hi[d]=c;} for(int d=3;d<6;d++){b.lo[d]=-1;b.hi[d]=1;} b.cw=cw; st[sp++]=b; }
  time_t t0=time(NULL),last=t0; double worst=-1e300; Box wb;
  while(sp){
    Box b=st[--sp]; processed++;
    /* discard boxes outside the Voronoi cell: need |v1|+|v2|+|v3| <= 1 somewhere in the box */
    double s=0; for(int d=0;d<3;d++){double m=(b.lo[d]<=0&&b.hi[d]>=0)?0:fmin(fabs(b.lo[d]),fabs(b.hi[d])); s+=m;} if(s>1)continue;
    double ub=upper(&b);
    if(ub<=fstar+eps)continue;
    if(near_point(&b))continue;
    double wmax=0;int j=0; for(int d=0;d<6;d++){double w=b.hi[d]-b.lo[d]; if(w>wmax){wmax=w;j=d;}}
    if(wmax<1e-7){ if(ub>worst){worst=ub;wb=b;} continue; }
    double mid=(b.lo[j]+b.hi[j])/2; Box L=b,R=b; L.hi[j]=mid; R.lo[j]=mid;
    if(sp+2>=cap){cap*=2; st=realloc(st,cap*sizeof(Box));}
    st[sp++]=L; st[sp++]=R;
    if(time(NULL)-last>=20){last=time(NULL); printf("processed %lld boxes, stack %zu, %lds\n",processed,sp,(long)(last-t0)); fflush(stdout);}
  }
  printf("done: weights %g %g %g %g, chart %d, %d orbit points: processed %lld boxes in %lds, %lld concavity tests, %lld boxes closed by concavity; unresolved tiny boxes: %s\n",n[0],n[1],n[2],n[3],only,npts,processed,(long)(time(NULL)-t0),hesscalls,hessprunes,worst>-1e300?"YES":"none");
  if(worst>-1e300) printf("worst ub %.12f at v=(%g,%g,%g) w-chart %d\n",worst,wb.lo[0],wb.lo[1],wb.lo[2],wb.cw);
  return 0; }

/* job runner: reads NAME_jobs.txt (lines: n1 n2 n3 n4 fstar pointsfile chart), runs W jobs at a time in child
   processes, each writing NAME_output/job_XXX.log, and collects the final lines in NAME_output/summary.txt */
#include <unistd.h>
#include <sys/wait.h>
#include <sys/stat.h>
#include <string.h>
#define W 8
#define MAXJOBS 40000
#define LIMIT (6*3600)
static char jl[MAXJOBS][7][32]; static int njobs=0; static pid_t pid[MAXJOBS];
static void lastline(const char*fn,char*out,int sz){ FILE*f=fopen(fn,"r"); out[0]=0; if(!f)return; char line[1024];
  while(fgets(line,sizeof line,f)) if(!strncmp(line,"done",4)||!strncmp(line,"worst",5)){ if(!strncmp(line,"done",4)) {strncpy(out,line,sz-1); out[sz-1]=0;} else strncat(out,line,sz-strlen(out)-1);} fclose(f); }
int main(void){
  FILE*f=fopen(NAME "_jobs.txt","r"); if(!f){printf("cannot open " NAME "_jobs.txt\n");return 1;}
  while(njobs<MAXJOBS&&fscanf(f,"%31s %31s %31s %31s %31s %31s %31s",jl[njobs][0],jl[njobs][1],jl[njobs][2],jl[njobs][3],jl[njobs][4],jl[njobs][5],jl[njobs][6])==7) njobs++;
  fclose(f); mkdir(NAME "_output",0755);
  int started=0,done=0,running=0,stopped=0; time_t t0=time(NULL),last=t0;
  printf(NAME ": %d jobs, %d at a time\n",njobs,W); fflush(stdout);
  while(done<started||(!stopped&&started<njobs)){
    if(!stopped&&time(NULL)-t0>=LIMIT){stopped=1; printf(NAME ": time limit reached, no new jobs after %d of %d\n",started,njobs); fflush(stdout);}
    while(!stopped&&running<W&&started<njobs){
      int j=started++; char fn[256]; snprintf(fn,sizeof fn,NAME "_output/job_%03d.log",j);
      pid_t p=fork();
      if(p==0){ if(!freopen(fn,"w",stdout)) _exit(1);
        char*av[8]; av[0]=NAME; for(int t=0;t<7;t++) av[1+t]=jl[j][t];
        int r=certify(8,av); fflush(stdout); _exit(r); }
      pid[j]=p; running++; }
    int st; pid_t p=waitpid(-1,&st,WNOHANG);
    if(p>0){ running--; done++; int j=0; while(pid[j]!=p) j++;
      char fn[256],ll[2048]; snprintf(fn,sizeof fn,NAME "_output/job_%03d.log",j); lastline(fn,ll,sizeof ll);
      FILE*s=fopen(NAME "_output/summary.txt","a"); fprintf(s,"job %03d: %s",j,ll[0]?ll:"no final line\n"); fclose(s);
      if(!strstr(ll,"unresolved tiny boxes: none")){ printf("job %d (weights %s %s %s %s, chart %s): %s",j+1,jl[j][0],jl[j][1],jl[j][2],jl[j][3],jl[j][6],ll[0]?ll:"no final line\n"); fflush(stdout);} continue; }
    sleep(1);
    if(time(NULL)-last>=60){ last=time(NULL); printf(NAME ": %d/%d jobs done, %d running, now at N = %d, %lds\n",done,njobs,running,started>0?atoi(jl[started-1][0])+atoi(jl[started-1][1])+atoi(jl[started-1][2])+atoi(jl[started-1][3]):0,(long)(last-t0)); fflush(stdout); }
  }
  printf(NAME ": %d of %d jobs finished in %lds\n",done,njobs,(long)(time(NULL)-t0));
  return 0; }
