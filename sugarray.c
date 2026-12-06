/* proves sum_k |D_1k D_2k D_3k| <= 1/2 - ETA for all D in V_3(R^4) outside the cubes of radius RK around the orbit
   points of the Hadamard point (localization step for large N), and before that, for comparison:
   sum_k |D_1k D_2k D_3k| <= 1/2 for all D in V_3(R^4), D = rows 2,3,4 of h -> p h q*, in the coordinates of
   bbcert.c: v = (1,v1,v2,v3) in the Voronoi cell of 1 for the binary octahedral group, y in the cube chart y_cw = 1,
   D_ik = B_ik(v,y)/(|v||y|). With F = sum_k |B_1k B_2k B_3k| |v|^-3 |y|^-3, a box is discarded when an interval or
   mean value bound gives F <= 1/2 - 1e-9, or when F is concave on the bounding box of the box and of an orbit point
   P of the Hadamard point (where F = 1/2 and grad F = 0), the interval Hessian being computed exactly.
   this version runs the boxes listed in sugarray_jobs.txt, 8 at a time, with the orbit points in sugarray_points.txt
   compile and run: cc -O3 -o sugarray sugarray.c -lm && ./sugarray                                                          */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "coef.h"
#define NAME "sugarray"
typedef struct {double lo[6],hi[6]; int cw;} Box;
static int npts=0,pcw[256]; static double px[256][6];
static long long processed=0,hcalls=0,hclosed=0; static const double ETA=5e-6, RK=0.02; static long long kdisc=0; static double vol0,voldone;
static double vol(const Box*b){double v=1; for(int d=0;d<6;d++) v*=b->hi[d]-b->lo[d]; return v;}
/* interval numbers with gradient and Hessian in the 6 free coordinates */
typedef struct {double l,h; double gl[6],gh[6]; double Hl[6][6],Hh[6][6];} J;
static int HESS=0;
static void imul(double a,double b,double c,double d,double*l,double*h){double p1=a*c,p2=a*d,p3=b*c,p4=b*d;*l=fmin(fmin(p1,p2),fmin(p3,p4));*h=fmax(fmax(p1,p2),fmax(p3,p4));}
static J jconst(double l,double h){J r; r.l=l;r.h=h; for(int i=0;i<6;i++){r.gl[i]=r.gh[i]=0; if(HESS) for(int j=0;j<6;j++) r.Hl[i][j]=r.Hh[i][j]=0;} return r;}
static J jvar(double l,double h,int i){J r=jconst(l,h); r.gl[i]=r.gh[i]=1; return r;}
static J jadd(J a,J b){J r; r.l=a.l+b.l;r.h=a.h+b.h; for(int i=0;i<6;i++){r.gl[i]=a.gl[i]+b.gl[i];r.gh[i]=a.gh[i]+b.gh[i]; if(HESS) for(int j=0;j<6;j++){r.Hl[i][j]=a.Hl[i][j]+b.Hl[i][j];r.Hh[i][j]=a.Hh[i][j]+b.Hh[i][j];}} return r;}
static J jscale(J a,double c){J r=a; if(c>=0){r.l=c*a.l;r.h=c*a.h;}else{r.l=c*a.h;r.h=c*a.l;}
  for(int i=0;i<6;i++){ if(c>=0){r.gl[i]=c*a.gl[i];r.gh[i]=c*a.gh[i];}else{r.gl[i]=c*a.gh[i];r.gh[i]=c*a.gl[i];}
    if(HESS) for(int j=0;j<6;j++){ if(c>=0){r.Hl[i][j]=c*a.Hl[i][j];r.Hh[i][j]=c*a.Hh[i][j];}else{r.Hl[i][j]=c*a.Hh[i][j];r.Hh[i][j]=c*a.Hl[i][j];}}} return r;}
static J jmul(J a,J b){J r; imul(a.l,a.h,b.l,b.h,&r.l,&r.h);
  for(int i=0;i<6;i++){double x,y,u,w; imul(a.gl[i],a.gh[i],b.l,b.h,&x,&y); imul(a.l,a.h,b.gl[i],b.gh[i],&u,&w); r.gl[i]=x+u; r.gh[i]=y+w;}
  if(HESS) for(int i=0;i<6;i++)for(int j=0;j<6;j++){double s=0,t=0,x,y;
    imul(a.Hl[i][j],a.Hh[i][j],b.l,b.h,&x,&y); s+=x;t+=y; imul(a.l,a.h,b.Hl[i][j],b.Hh[i][j],&x,&y); s+=x;t+=y;
    imul(a.gl[i],a.gh[i],b.gl[j],b.gh[j],&x,&y); s+=x;t+=y; imul(a.gl[j],a.gh[j],b.gl[i],b.gh[i],&x,&y); s+=x;t+=y;
    r.Hl[i][j]=s;r.Hh[i][j]=t;} return r;}
static J jpow(J a,double e){ /* a>0, x^e */ J r; double l=pow(a.l,e),h=pow(a.h,e); r.l=fmin(l,h); r.h=fmax(l,h);
  double d1l,d1h,d2l,d2h; { double x=e*pow(a.l,e-1),y=e*pow(a.h,e-1); d1l=fmin(x,y); d1h=fmax(x,y); x=e*(e-1)*pow(a.l,e-2); y=e*(e-1)*pow(a.h,e-2); d2l=fmin(x,y); d2h=fmax(x,y); }
  for(int i=0;i<6;i++) imul(d1l,d1h,a.gl[i],a.gh[i],&r.gl[i],&r.gh[i]);
  if(HESS) for(int i=0;i<6;i++)for(int j=0;j<6;j++){double x,y,u,w,p,q; imul(d1l,d1h,a.Hl[i][j],a.Hh[i][j],&x,&y); imul(a.gl[i],a.gh[i],a.gl[j],a.gh[j],&p,&q); imul(d2l,d2h,p,q,&u,&w); r.Hl[i][j]=x+u; r.Hh[i][j]=y+w;}
  return r; }
static void coords(const Box*b,J v[4],J y[4]){ v[0]=jconst(1,1); for(int a=1;a<4;a++) v[a]=jvar(b->lo[a-1],b->hi[a-1],a-1);
  int t=3; for(int k=0;k<4;k++){ if(k==b->cw) y[k]=jconst(1,1); else {y[k]=jvar(b->lo[t],b->hi[t],t); t++;} } }
/* F with gradient and Hessian over the box; returns 0 if some product changes sign on the box */
static int evalF(const Box*b,J*F,int full){
  J v[4],y[4]; coords(b,v,y);
  J v2=jconst(0,0),y2=jconst(0,0); for(int a=0;a<4;a++){v2=jadd(v2,jmul(v[a],v[a])); y2=jadd(y2,jmul(y[a],y[a]));}
  J Q=jconst(0,0); int ok=1;
  for(int k=0;k<4;k++){ J P=jconst(1,1);
    for(int i=0;i<3;i++){ J B=jconst(0,0); for(int a=0;a<4;a++)for(int c=0;c<4;c++){ double co=A[i][k][a][c]; if(co!=0) B=jadd(B,jscale(jmul(v[a],y[c]),co)); }
      P=jmul(P,B); }
    if(P.l>=0) Q=jadd(Q,P); else if(P.h<=0) Q=jadd(Q,jscale(P,-1)); else { ok=0; double m=fmax(-P.l,P.h); Q=jadd(Q,jconst(0,m)); } }
  *F=jmul(Q,jmul(jpow(v2,-1.5),jpow(y2,-1.5)));
  (void)full; return ok; }
static double Fpoint(const double z[6],int cw){
  double v[4]={1,z[0],z[1],z[2]},y[4]; int t=3; for(int k=0;k<4;k++){ if(k==cw) y[k]=1; else y[k]=z[t++]; }
  double s=0,v2=0,y2=0;
  for(int k=0;k<4;k++){ double P=1; for(int i=0;i<3;i++){ double B=0; for(int a=0;a<4;a++)for(int c=0;c<4;c++) B+=A[i][k][a][c]*v[a]*y[c]; P*=B; } s+=fabs(P); }
  for(int a=0;a<4;a++){v2+=v[a]*v[a];y2+=y[a]*y[a];}
  return s*pow(v2,-1.5)*pow(y2,-1.5); }

/* fast value and gradient intervals, without the Hessian */
static double upper(const Box*b){
  double vl[4],vh[4],yl[4],yh[4]; vl[0]=vh[0]=1; for(int a=1;a<4;a++){vl[a]=b->lo[a-1];vh[a]=b->hi[a-1];}
  int t=3; for(int k=0;k<4;k++){ if(k==b->cw){yl[k]=yh[k]=1;} else {yl[k]=b->lo[t];yh[k]=b->hi[t];t++;} }
  double Bl[3][4],Bh[3][4],Bvl[3][4][4],Bvh[3][4][4],Byl[3][4][4],Byh[3][4][4];
  for(int i=0;i<3;i++)for(int k=0;k<4;k++){
    for(int a=0;a<4;a++){double l=0,h=0;for(int c=0;c<4;c++){double co=A[i][k][a][c]; if(co>=0){l+=co*yl[c];h+=co*yh[c];}else{l+=co*yh[c];h+=co*yl[c];}} Bvl[i][k][a]=l;Bvh[i][k][a]=h;}
    for(int c=0;c<4;c++){double l=0,h=0;for(int a=0;a<4;a++){double co=A[i][k][a][c]; if(co>=0){l+=co*vl[a];h+=co*vh[a];}else{l+=co*vh[a];h+=co*vl[a];}} Byl[i][k][c]=l;Byh[i][k][c]=h;}
    double l=0,h=0; for(int a=0;a<4;a++){double pl,ph; imul(vl[a],vh[a],Bvl[i][k][a],Bvh[i][k][a],&pl,&ph); l+=pl;h+=ph;} Bl[i][k]=l;Bh[i][k]=h; }
  double v2l=0,v2h=0,y2l=0,y2h=0; for(int a=0;a<4;a++){ double x=fmin(fabs(vl[a]),fabs(vh[a])); if(vl[a]<=0&&vh[a]>=0)x=0; v2l+=x*x; v2h+=fmax(vl[a]*vl[a],vh[a]*vh[a]);
    x=fmin(fabs(yl[a]),fabs(yh[a])); if(yl[a]<=0&&yh[a]>=0)x=0; y2l+=x*x; y2h+=fmax(yl[a]*yl[a],yh[a]*yh[a]); }
  double nl=pow(v2h,-1.5)*pow(y2h,-1.5), nh=pow(v2l,-1.5)*pow(y2l,-1.5);
  double Qh=0,Ql=0; int ok=1; double sg[4];
  for(int k=0;k<4;k++){ double pl=1,ph=1; for(int i=0;i<3;i++){double x,y; imul(pl,ph,Bl[i][k],Bh[i][k],&x,&y); pl=x;ph=y;}
    if(pl>=0){sg[k]=1;Ql+=pl;Qh+=ph;} else if(ph<=0){sg[k]=-1;Ql+=-ph;Qh+=-pl;} else {ok=0;Qh+=fmax(-pl,ph);} }
  double plain=Qh*nh; if(!ok) return plain;
  /* gradient of Q*Nrm in the 6 coordinates */
  double Gl[6],Gh[6];
  for(int d=0;d<6;d++){ int isv=d<3; int idx; if(isv) idx=d+1; else { int c=0; idx=-1; for(int k=0;k<4;k++){ if(k==b->cw) continue; if(c==d-3){idx=k;break;} c++; } }
    double dQl=0,dQh=0;
    for(int k=0;k<4;k++){ for(int i=0;i<3;i++){ double pl=isv?Bvl[i][k][idx]:Byl[i][k][idx], ph=isv?Bvh[i][k][idx]:Byh[i][k][idx];
        for(int j=0;j<3;j++){ if(j==i) continue; double x,y; imul(pl,ph,Bl[j][k],Bh[j][k],&x,&y); pl=x;ph=y; }
        if(sg[k]>0){dQl+=pl;dQh+=ph;} else {dQl-=ph;dQh-=pl;} } }
    /* d Nrm = -3 u_idx/|u|^2 Nrm, u = v or y */
    double ul=isv?vl[idx]:yl[idx], uh=isv?vh[idx]:yh[idx], s2l=isv?v2l:y2l, s2h=isv?v2h:y2h, x,y,p,q;
    imul(ul,uh,1/s2h,1/s2l,&x,&y); imul(x,y,nl,nh,&p,&q); double dNl=-3*q, dNh=-3*p;
    double a1,a2,c1,c2; imul(dQl,dQh,nl,nh,&a1,&a2); imul(Ql,Qh,dNl,dNh,&c1,&c2); Gl[d]=a1+c1; Gh[d]=a2+c2; }
  double zc[6],inc=0; for(int d=0;d<6;d++){ zc[d]=(b->lo[d]+b->hi[d])/2; double h=(b->hi[d]-b->lo[d])/2; inc+=fmax(Gh[d]*h,-Gl[d]*h); }
  return fmin(plain,Fpoint(zc,b->cw)+inc); }
static int concave(const Box*b){
  hcalls++; J F; HESS=1; int okF=evalF(b,&F,1); HESS=0; if(!okF) return 0;
  double M[6][6],s=0,sc[6];
  for(int r=0;r<6;r++){ double m=-(F.Hl[r][r]+F.Hh[r][r])/2; if(!(m>0)) return 0; sc[r]=1/sqrt(m); }
  for(int r=0;r<6;r++)for(int c=0;c<6;c++){ double f=sc[r]*sc[c]; M[r][c]=-f*(F.Hl[r][c]+F.Hh[r][c])/2; double d=f*(F.Hh[r][c]-F.Hl[r][c])/2; s+=d*d; }
  for(int r=0;r<6;r++)for(int c=0;c<r;c++){double m=(M[r][c]+M[c][r])/2; M[r][c]=M[c][r]=m;}
  s=sqrt(s)*(1+1e-9)+1e-9; for(int r=0;r<6;r++) M[r][r]-=s;
  for(int j=0;j<6;j++){ double d=M[j][j]; for(int q=0;q<j;q++) d-=M[j][q]*M[j][q]; if(!(d>1e-9)) return 0; d=sqrt(d); M[j][j]=d;
    for(int r=j+1;r<6;r++){ double e=M[r][j]; for(int q=0;q<j;q++) e-=M[r][q]*M[j][q]; M[r][j]=e/d; } }
  return 1; }
static int near_point(const Box*b){
  double w=0; for(int d=0;d<6;d++) w=fmax(w,b->hi[d]-b->lo[d]); if(w>0.05) return 0;
  for(int m=0;m<npts;m++){ if(pcw[m]!=b->cw) continue; double dist=0;
    for(int d=0;d<6;d++) dist=fmax(dist,fmax(b->lo[d]-px[m][d],px[m][d]-b->hi[d])); if(dist>w) continue;
    Box h=*b; for(int d=0;d<6;d++){h.lo[d]=fmin(h.lo[d],px[m][d])-1e-12; h.hi[d]=fmax(h.hi[d],px[m][d])+1e-12;}
    if(concave(&h)){hclosed++; return 1;} }
  return 0; }
static int run_box(Box b0){ int cw=b0.cw;
  vol0=vol(&b0); voldone=0; size_t cap=1<<16, sp=0; Box*st=malloc(cap*sizeof(Box)); st[sp++]=b0; time_t t0=time(NULL),last=t0; int bad=0;
  while(sp){ Box b=st[--sp]; processed++;
    double s=0; for(int d=0;d<3;d++){double m=fmin(fabs(b.lo[d]),fabs(b.hi[d])); if(b.lo[d]<=0&&b.hi[d]>=0)m=0; s+=m;} if(s>1){voldone+=vol(&b); continue;}
    { int inK=0; for(int m=0;m<npts&&!inK;m++){ if(pcw[m]!=b.cw) continue; int in=1; for(int d=0;d<6;d++) if(b.lo[d]<px[m][d]-RK||b.hi[d]>px[m][d]+RK){in=0;break;} inK=in; }
      if(inK){kdisc++; voldone+=vol(&b); continue;} }
    if(upper(&b)<=0.5-ETA){voldone+=vol(&b); continue;}
    int dm=0; double wd=0; for(int d=0;d<6;d++){double x=b.hi[d]-b.lo[d]; if(x>wd){wd=x;dm=d;}}
    if(wd<1e-7){ if(!bad) printf("unresolved box at chart %d\n",cw); bad=1; continue; }
    double mid=(b.lo[dm]+b.hi[dm])/2; Box l=b,r=b; l.hi[dm]=mid; r.lo[dm]=mid;
    if(sp+2>=cap){cap*=2; st=realloc(st,cap*sizeof(Box));} st[sp++]=l; st[sp++]=r;
    if(time(NULL)-last>=20){last=time(NULL); printf("chart %d: processed %lld boxes, stack %zu, %.4f%% of the volume done, %lds\n",cw,processed,sp,100*voldone/vol0,(long)(last-t0)); fflush(stdout);} }
  free(st); return bad; }

/* job runner: NAME_jobs.txt has lines "chart lo1..lo6 hi1..hi6", the initial boxes; W jobs at a time in child
   processes, each writing NAME_output/job_XXXX.log, the final lines being collected in NAME_output/summary.txt */
#include <unistd.h>
#include <sys/wait.h>
#include <sys/stat.h>
#include <string.h>
#define W 8
#define MAXJOBS 4096
static Box jb[MAXJOBS]; static int njobs=0; static pid_t pid[MAXJOBS];
int main(void){
  FILE*f=fopen(NAME "_points.txt","r"); if(!f){printf("cannot open " NAME "_points.txt\n");return 1;}
  while(npts<256&&fscanf(f,"%d %lf %lf %lf %lf %lf %lf",&pcw[npts],&px[npts][0],&px[npts][1],&px[npts][2],&px[npts][3],&px[npts][4],&px[npts][5])==7) npts++; fclose(f);
  f=fopen(NAME "_jobs.txt","r"); if(!f){printf("cannot open " NAME "_jobs.txt\n");return 1;}
  while(njobs<MAXJOBS){ Box b; if(fscanf(f,"%d",&b.cw)!=1) break; for(int d=0;d<6;d++) if(fscanf(f,"%lf",&b.lo[d])!=1) break; for(int d=0;d<6;d++) if(fscanf(f,"%lf",&b.hi[d])!=1) break; jb[njobs++]=b; }
  fclose(f); mkdir(NAME "_output",0755);
  int started=0,done=0,running=0; time_t t0=time(NULL),last=t0;
  printf(NAME ": %d jobs, %d at a time\n",njobs,W); fflush(stdout);
  while(done<njobs){
    while(running<W&&started<njobs){
      int j=started++; char fn[256]; snprintf(fn,sizeof fn,NAME "_output/job_%04d.log",j);
      pid_t p=fork();
      if(p==0){ if(!freopen(fn,"w",stdout)) _exit(1); time_t s0=time(NULL); int bad=run_box(jb[j]);
        printf("done: job %d, chart %d: processed %lld boxes in %lds, %lld boxes inside the cubes; unresolved boxes: %s\n",j,jb[j].cw,processed,(long)(time(NULL)-s0),kdisc,bad?"YES":"none");
        fflush(stdout); _exit(0); }
      pid[j]=p; running++; }
    int st; pid_t p=waitpid(-1,&st,WNOHANG);
    if(p>0){ running--; done++; int j=0; while(pid[j]!=p) j++;
      char fn[256],line[1024],ll[1024]; ll[0]=0; snprintf(fn,sizeof fn,NAME "_output/job_%04d.log",j);
      FILE*g=fopen(fn,"r"); if(g){ while(fgets(line,sizeof line,g)) if(!strncmp(line,"done",4)) strcpy(ll,line); fclose(g); }
      FILE*s=fopen(NAME "_output/summary.txt","a"); fprintf(s,"%s",ll[0]?ll:"no final line\n"); fclose(s);
      if(!strstr(ll,"unresolved boxes: none")){ printf("job %d: %s",j,ll[0]?ll:"no final line\n"); fflush(stdout);} continue; }
    sleep(1);
    if(time(NULL)-last>=60){ last=time(NULL); printf(NAME ": %d/%d jobs done, %d running, %lds\n",done,njobs,running,(long)(last-t0)); fflush(stdout); }
  }
  printf(NAME ": %d jobs finished in %lds\n",njobs,(long)(time(NULL)-t0));
  return 0; }
