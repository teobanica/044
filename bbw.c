/* weighted three-row problem, all weights at once. Variables z = (a,b,c, v1,v2,v3, y-chart): weights
   w = (1/4+(a+b+c)/2, 1/4+(a-b-c)/2, 1/4+(-a+b-c)/2, 1/4+(-a-b+c)/2), so that |w-w0|^2 = a^2+b^2+c^2, sorted weights
   w1>=w2>=w3>=w4 being a>=b>=|c|; D = rows 2,3,4 of h -> p h q*, in homogeneous coordinates v, y as in bbcert.c.
   Psi(w,D) = sum_k w_k sum_i log(D_ik^2/w_k).
   mode 1: proves Psi(w,D) + C (a^2+b^2+c^2) <= 0 for all sorted w in the simplex and all D, the equality points being
           w = w0 and D in the orbit of the Hadamard point (closed by concavity, as in bbcert.c).
   mode 2: for |a|,|b|,|c| <= R (sorted), proves that every D is either in a cube of radius RK around an orbit point,
           where the Hessian of Psi(w,.) is negative definite, or satisfies Psi(w,D) <= -ETA.
   mode 3: proves that Psi(w,.) is strictly concave in D on the cubes of radius RK around the orbit points, for
           |a|,|b|,|c| <= R, by covering them with boxes on which the interval Hessian is negative definite.
   usage: ./bbw 1 C pointsfile chart  |  ./bbw 2 R RK ETA pointsfile chart  |  ./bbw 3 R RK pointsfile                                  */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include "coef.h"
#define DIM 9
typedef struct {double lo[DIM],hi[DIM]; int cw;} Box;
static int mode; static double CC=0,RR=0,RK=0,ETA=0;
static int npts=0,pcw[256]; static double px[256][6];
static const double MW[4][3]={{.5,.5,.5},{.5,-.5,-.5},{-.5,.5,-.5},{-.5,-.5,.5}};
static long long processed=0,hcalls=0,hclosed=0,kclosed=0; static double vol0,voldone;
static double vol(const Box*b){double v=1; for(int d=0;d<DIM;d++) v*=b->hi[d]-b->lo[d]; return v;}
static void imul(double a,double b,double c,double d,double*l,double*h){double p1=a*c,p2=a*d,p3=b*c,p4=b*d;*l=fmin(fmin(p1,p2),fmin(p3,p4));*h=fmax(fmax(p1,p2),fmax(p3,p4));}
static void isq(double a,double b,double*l,double*h){ if(a>=0){*l=a*a;*h=b*b;} else if(b<=0){*l=b*b;*h=a*a;} else {*l=0;*h=fmax(a*a,b*b);} }
static void weights(const Box*bx,double wl[4],double wh[4]){
  for(int k=0;k<4;k++){double l=.25,h=.25; for(int j=0;j<3;j++){double m=MW[k][j]; if(m>0){l+=m*bx->lo[j];h+=m*bx->hi[j];}else{l+=m*bx->hi[j];h+=m*bx->lo[j];}} wl[k]=l;wh[k]=h;} }
static void expand(const Box*bx,double vl[4],double vh[4],double yl[4],double yh[4]){
  vl[0]=vh[0]=1; for(int a=1;a<4;a++){vl[a]=bx->lo[2+a];vh[a]=bx->hi[2+a];}
  int t=6; for(int b=0;b<4;b++){ if(b==bx->cw){yl[b]=yh[b]=1;} else {yl[b]=bx->lo[t];yh[b]=bx->hi[t];t++;} } }
/* B_ik and its partial derivatives, as intervals */
typedef struct {double Bl[3][4],Bh[3][4],Bvl[3][4][4],Bvh[3][4][4],Byl[3][4][4],Byh[3][4][4],v2l,v2h,y2l,y2h;} Bdata;
static void bdata(const double vl[4],const double vh[4],const double yl[4],const double yh[4],Bdata*B){
  for(int i=0;i<3;i++)for(int k=0;k<4;k++){
    for(int a=0;a<4;a++){double l=0,h=0;for(int b=0;b<4;b++){double c=A[i][k][a][b]; if(c>=0){l+=c*yl[b];h+=c*yh[b];}else{l+=c*yh[b];h+=c*yl[b];}} B->Bvl[i][k][a]=l;B->Bvh[i][k][a]=h;}
    for(int b=0;b<4;b++){double l=0,h=0;for(int a=0;a<4;a++){double c=A[i][k][a][b]; if(c>=0){l+=c*vl[a];h+=c*vh[a];}else{l+=c*vh[a];h+=c*vl[a];}} B->Byl[i][k][b]=l;B->Byh[i][k][b]=h;}
    double l=0,h=0; for(int a=0;a<4;a++){double pl,ph; imul(vl[a],vh[a],B->Bvl[i][k][a],B->Bvh[i][k][a],&pl,&ph); l+=pl;h+=ph;}
    B->Bl[i][k]=l;B->Bh[i][k]=h; }
  B->v2l=B->v2h=B->y2l=B->y2h=0; for(int a=0;a<4;a++){double x,y; isq(vl[a],vh[a],&x,&y);B->v2l+=x;B->v2h+=y; isq(yl[a],yh[a],&x,&y);B->y2l+=x;B->y2h+=y;} }
static double negwlogw_max(double l,double h){ if(h<=0) return 0; if(l<0)l=0; double x=fmin(fmax(1/M_E,l),h); return x>0?-x*log(x):0; }
static double Hpoint(const double z[DIM],int cw){
  double w[4],v[4]={1,z[3],z[4],z[5]},y[4]; int t=6; for(int b=0;b<4;b++){ if(b==cw) y[b]=1; else y[b]=z[t++]; }
  for(int k=0;k<4;k++){w[k]=.25; for(int j=0;j<3;j++) w[k]+=MW[k][j]*z[j];}
  double s=0,v2=0,y2=0;
  for(int i=0;i<3;i++)for(int k=0;k<4;k++){double B=0;for(int a=0;a<4;a++)for(int b=0;b<4;b++)B+=A[i][k][a][b]*v[a]*y[b]; s+=w[k]*log(B*B);}
  for(int k=0;k<4;k++) if(w[k]>0) s-=3*w[k]*log(w[k]);
  for(int a=0;a<4;a++){v2+=v[a]*v[a];y2+=y[a]*y[a];}
  s-=3*(log(v2)+log(y2));
  if(mode==1) s+=CC*(z[0]*z[0]+z[1]*z[1]+z[2]*z[2]);
  return s; }
static double upper(const Box*bx){
  double wl[4],wh[4],vl[4],vh[4],yl[4],yh[4]; weights(bx,wl,wh); expand(bx,vl,vh,yl,yh);
  for(int k=0;k<4;k++){ if(wl[k]<0) wl[k]=0; }
  Bdata B; bdata(vl,vh,yl,yh,&B);
  double plain=0; int ok=1;
  for(int k=0;k<4;k++){ double Sh=0; for(int i=0;i<3;i++){ double m=fmax(B.Bl[i][k]*B.Bl[i][k],B.Bh[i][k]*B.Bh[i][k]); Sh+=log(fmax(m,1e-300)); if(!(B.Bl[i][k]>0||B.Bh[i][k]<0)) ok=0; }
    plain+= (Sh>=0? wh[k]*Sh : wl[k]*Sh) + 3*negwlogw_max(wl[k],wh[k]); if(!(wl[k]>0)) ok=0; }
  plain-=3*(log(B.v2l)+log(B.y2l));
  if(mode==1){ double q=0; for(int j=0;j<3;j++) q+=fmax(bx->lo[j]*bx->lo[j],bx->hi[j]*bx->hi[j]); plain+=CC*q; }
  if(!ok) return plain;
  /* gradient intervals */
  double Gl[DIM],Gh[DIM];
  double lwl[4],lwh[4],Sl[4],Sh[4];
  for(int k=0;k<4;k++){ lwl[k]=log(wl[k]); lwh[k]=log(wh[k]); Sl[k]=Sh[k]=0;
    for(int i=0;i<3;i++){ double x,y; isq(B.Bl[i][k],B.Bh[i][k],&x,&y); Sl[k]+=log(x); Sh[k]+=log(y);} }
  for(int j=0;j<3;j++){ double gl=0,gh=0;
    for(int k=0;k<4;k++){ double m=MW[k][j]; double tl=Sl[k]-3*lwh[k], th=Sh[k]-3*lwl[k]; if(m>0){gl+=m*tl;gh+=m*th;}else{gl+=m*th;gh+=m*tl;} }
    if(mode==1){gl+=2*CC*bx->lo[j]; gh+=2*CC*bx->hi[j];}
    Gl[j]=gl;Gh[j]=gh; }
  int t=3;
  for(int a=1;a<4;a++){ double gl=0,gh=0;
    for(int i=0;i<3;i++)for(int k=0;k<4;k++){ double x,y,p,q; imul(B.Bvl[i][k][a],B.Bvh[i][k][a],1/B.Bh[i][k],1/B.Bl[i][k],&x,&y); imul(wl[k],wh[k],x,y,&p,&q); gl+=2*p; gh+=2*q; }
    double x,y; imul(vl[a],vh[a],1/B.v2h,1/B.v2l,&x,&y); gl-=6*y; gh-=6*x; Gl[t]=gl;Gh[t]=gh;t++; }
  for(int b=0;b<4;b++){ if(b==bx->cw)continue; double gl=0,gh=0;
    for(int i=0;i<3;i++)for(int k=0;k<4;k++){ double x,y,p,q; imul(B.Byl[i][k][b],B.Byh[i][k][b],1/B.Bh[i][k],1/B.Bl[i][k],&x,&y); imul(wl[k],wh[k],x,y,&p,&q); gl+=2*p; gh+=2*q; }
    double x,y; imul(yl[b],yh[b],1/B.y2h,1/B.y2l,&x,&y); gl-=6*y; gh-=6*x; Gl[t]=gl;Gh[t]=gh;t++; }
  double zc[DIM],inc=0; for(int d=0;d<DIM;d++){ zc[d]=(bx->lo[d]+bx->hi[d])/2; double hh=(bx->hi[d]-bx->lo[d])/2; inc+=fmax(Gh[d]*hh,-Gl[d]*hh); }
  double mv=Hpoint(zc,bx->cw)+inc;
  return fmin(plain,mv); }
/* interval Hessian: full 9x9 (mode 1) or the 6x6 D-block (mode 2), negative definiteness by Cholesky */
static int concave(const Box*bx,int full){
  hcalls++;
  double wl[4],wh[4],vl[4],vh[4],yl[4],yh[4]; weights(bx,wl,wh); expand(bx,vl,vh,yl,yh);
  for(int k=0;k<4;k++) if(!(wl[k]>0)) return 0;
  Bdata B; bdata(vl,vh,yl,yh,&B);
  int vi[3]={1,2,3}, yi[3], t=0; for(int b=0;b<4;b++) if(b!=bx->cw) yi[t++]=b;
  double Hl[DIM][DIM],Hh[DIM][DIM]; for(int r=0;r<DIM;r++)for(int c=0;c<DIM;c++){Hl[r][c]=0;Hh[r][c]=0;}
  for(int i=0;i<3;i++)for(int k=0;k<4;k++){
    if(!(B.Bl[i][k]>0||B.Bh[i][k]<0)) return 0;
    double il=1/B.Bh[i][k], ih=1/B.Bl[i][k], gl[6],gh[6];
    for(int r=0;r<3;r++) imul(B.Bvl[i][k][vi[r]],B.Bvh[i][k][vi[r]],il,ih,&gl[r],&gh[r]);
    for(int r=0;r<3;r++) imul(B.Byl[i][k][yi[r]],B.Byh[i][k][yi[r]],il,ih,&gl[3+r],&gh[3+r]);
    for(int r=0;r<6;r++)for(int c=0;c<6;c++){
      double x,y; if(r==c) isq(gl[r],gh[r],&x,&y); else imul(gl[r],gh[r],gl[c],gh[c],&x,&y);
      double cr=0; if(r<3&&c>=3) cr=A[i][k][vi[r]][yi[c-3]]; if(r>=3&&c<3) cr=A[i][k][vi[c]][yi[r-3]];
      double xl=cr>=0?cr*il:cr*ih, xh=cr>=0?cr*ih:cr*il;
      double p,q; imul(wl[k],wh[k],2*(xl-y),2*(xh-x),&p,&q);
      Hl[3+r][3+c]+=p; Hh[3+r][3+c]+=q; }
    if(full) for(int j=0;j<3;j++){ double m=MW[k][j]; for(int r=0;r<6;r++){ double p=2*m*gl[r], q=2*m*gh[r]; if(m<0){double s=p;p=q;q=s;}
        Hl[j][3+r]+=p; Hh[j][3+r]+=q; Hl[3+r][j]+=p; Hh[3+r][j]+=q; } } }
  for(int blk=0;blk<2;blk++){
    double *ul=blk?yl:vl,*uh=blk?yh:vh; int*idx=blk?yi:vi;
    double sl=blk?B.y2l:B.v2l, sh=blk?B.y2h:B.v2h; double il=1/sh, ih=1/sl, i2l=il*il, i2h=ih*ih;
    for(int r=0;r<3;r++)for(int c=0;c<3;c++){
      double x,y; if(r==c) isq(ul[idx[r]],uh[idx[r]],&x,&y); else imul(ul[idx[r]],uh[idx[r]],ul[idx[c]],uh[idx[c]],&x,&y);
      double ql,qh; imul(x,y,i2l,i2h,&ql,&qh);
      double tl=-4*qh, th=-4*ql; if(r==c){tl+=2*il; th+=2*ih;}
      Hl[3+3*blk+r][3+3*blk+c]-=3*th; Hh[3+3*blk+r][3+3*blk+c]-=3*tl; } }
  if(full) for(int j=0;j<3;j++)for(int l=0;l<3;l++){ double sl=0,sh=0;
      for(int k=0;k<4;k++){ double m=MW[k][j]*MW[k][l]; double x=-3/wl[k], y=-3/wh[k]; /* -3/w in [x,y] */ if(m>0){sl+=m*x;sh+=m*y;}else{sl+=m*y;sh+=m*x;} }
      if(j==l){sl+=2*CC;sh+=2*CC;} Hl[j][l]+=sl; Hh[j][l]+=sh; }
  int o=full?0:3, n=DIM-o; double M[DIM][DIM], s=0, sc[DIM];
  for(int r=0;r<n;r++){ double m=-(Hl[o+r][o+r]+Hh[o+r][o+r])/2; if(!(m>0)) return 0; sc[r]=1/sqrt(m); }
  for(int r=0;r<n;r++)for(int c=0;c<n;c++){double f=sc[r]*sc[c], m=f*(Hl[o+r][o+c]+Hh[o+r][o+c])/2, d=f*(Hh[o+r][o+c]-Hl[o+r][o+c])/2; M[r][c]=-m; s+=d*d;}
  for(int r=0;r<n;r++)for(int c=0;c<r;c++){double m=(M[r][c]+M[c][r])/2; M[r][c]=M[c][r]=m;}
  s=sqrt(s)*(1+1e-9)+1e-9; for(int r=0;r<n;r++) M[r][r]-=s;
  for(int j=0;j<n;j++){ double d=M[j][j]; for(int q=0;q<j;q++) d-=M[j][q]*M[j][q]; if(!(d>1e-9)) return 0; d=sqrt(d); M[j][j]=d;
    for(int r=j+1;r<n;r++){ double e=M[r][j]; for(int q=0;q<j;q++) e-=M[r][q]*M[j][q]; M[r][j]=e/d; } }
  return 1; }
static int near_point(const Box*b){
  double w=0; for(int d=0;d<DIM;d++) w=fmax(w,b->hi[d]-b->lo[d]); if(w>0.02) return 0;
  for(int m=0;m<npts;m++){ if(pcw[m]!=b->cw) continue;
    double P[DIM]={0,0,0,px[m][0],px[m][1],px[m][2],px[m][3],px[m][4],px[m][5]}, dist=0;
    for(int d=0;d<DIM;d++) dist=fmax(dist,fmax(b->lo[d]-P[d],P[d]-b->hi[d])); if(dist>w) continue;
    Box h=*b; for(int d=0;d<DIM;d++){h.lo[d]=fmin(h.lo[d],P[d])-1e-12; h.hi[d]=fmax(h.hi[d],P[d])+1e-12;}
    if(concave(&h,1)){hclosed++; return 1;} }
  return 0; }
static int in_K(const Box*b){ /* D-part inside a cube of radius RK around an orbit point */
  for(int m=0;m<npts;m++){ if(pcw[m]!=b->cw) continue; int in=1;
    for(int d=0;d<6;d++) if(b->lo[3+d]<px[m][d]-RK||b->hi[3+d]>px[m][d]+RK){in=0;break;}
    if(in) return 1; }
  return 0; }
static int run_chart(int cw){
  const double c=sqrt(2)-1; Box b0; b0.cw=cw;
  if(mode==1){ b0.lo[0]=0;b0.hi[0]=.5; b0.lo[1]=0;b0.hi[1]=.5; b0.lo[2]=-.5;b0.hi[2]=.5; }
  else { b0.lo[0]=0;b0.hi[0]=RR; b0.lo[1]=0;b0.hi[1]=RR; b0.lo[2]=-RR;b0.hi[2]=RR; }
  for(int d=3;d<6;d++){b0.lo[d]=-c;b0.hi[d]=c;} for(int d=6;d<9;d++){b0.lo[d]=-1;b0.hi[d]=1;}
  if(mode==1&&RR>0){ int m=0; while(pcw[m]!=cw) m++; for(int j=0;j<3;j++){b0.lo[j]=(j==2?-RR:0);b0.hi[j]=RR;}
    for(int d=0;d<6;d++){b0.lo[3+d]=px[m][d]-RR;b0.hi[3+d]=px[m][d]+RR;} printf("local test around point %d, radius %g\n",m,RR); }
  vol0=vol(&b0); voldone=0; size_t cap=1<<20, sp=0; Box*st=malloc(cap*sizeof(Box)); st[sp++]=b0; time_t t0=time(NULL),last=t0; int bad=0;
  while(sp){ Box b=st[--sp]; processed++;
    if(b.hi[0]<b.lo[1]||b.hi[1]<b.lo[2]||b.hi[1]<-b.hi[2]) {voldone+=vol(&b); continue;}            /* sorted weights: a>=b>=|c| */
    double wl[4],wh[4]; weights(&b,wl,wh); int out=0; for(int k=0;k<4;k++) if(wh[k]<=0) out=1; if(out) {voldone+=vol(&b); continue;}
    double s=0; for(int d=3;d<6;d++){double m=fmin(fabs(b.lo[d]),fabs(b.hi[d])); if(b.lo[d]<=0&&b.hi[d]>=0)m=0; s+=m;} if(s>1) {voldone+=vol(&b); continue;}
    double ub=upper(&b);
    if(mode==1){ if(ub<=-1e-9) {voldone+=vol(&b); continue;} if(near_point(&b)) {voldone+=vol(&b); continue;} }
    else { if(ub<=-ETA) {voldone+=vol(&b); continue;} if(in_K(&b)&&concave(&b,0)){kclosed++; voldone+=vol(&b); continue;} }
    int dm=0; double wd=0; for(int d=0;d<DIM;d++){double x=b.hi[d]-b.lo[d]; if(x>wd){wd=x;dm=d;}}
    if(wd<1e-7){ if(!bad) printf("unresolved box at chart %d, a=%g b=%g c=%g, bound %g\n",cw,b.lo[0],b.lo[1],b.lo[2],ub); bad=1; continue; }
    double mid=(b.lo[dm]+b.hi[dm])/2; Box l=b,r=b; l.hi[dm]=mid; r.lo[dm]=mid;
    if(sp+2>=cap){cap*=2; st=realloc(st,cap*sizeof(Box));} st[sp++]=l; st[sp++]=r;
    if(time(NULL)-last>=20){last=time(NULL); printf("chart %d: processed %lld boxes, stack %zu, %.6f%% of the volume done, %lds; current box z=(%.4f,%.4f,%.4f | %.4f %.4f %.4f | %.4f %.4f %.4f) width %.2e bound %.3e\n",cw,processed,sp,100*voldone/vol0,(long)(last-t0),b.lo[0],b.lo[1],b.lo[2],b.lo[3],b.lo[4],b.lo[5],b.lo[6],b.lo[7],b.lo[8],wd,ub); fflush(stdout);} }
  free(st); return bad; }
int main(int argc,char**argv){
  if(argc<2){printf("usage: ./bbw 1 C pointsfile chart | ./bbw 2 R RK ETA pointsfile chart\n");return 1;}
  mode=atoi(argv[1]); const char*pf; int only;
  if(mode<=1){CC=atof(argv[2]); pf=argv[3]; only=atoi(argv[4]); if(argc>5) RR=atof(argv[5]);} else if(mode==3){RR=atof(argv[2]); RK=atof(argv[3]); pf=argv[4]; only=-1;} else {RR=atof(argv[2]); RK=atof(argv[3]); ETA=atof(argv[4]); pf=argv[5]; only=atoi(argv[6]);}
  FILE*f=fopen(pf,"r"); while(npts<256&&fscanf(f,"%d %lf %lf %lf %lf %lf %lf",&pcw[npts],&px[npts][0],&px[npts][1],&px[npts][2],&px[npts][3],&px[npts][4],&px[npts][5])==7) npts++; fclose(f);
  if(mode==0){ for(double r=0.0001;r<0.1;r*=2){ Box h; h.cw=pcw[0]; double P[DIM]={0,0,0,px[0][0],px[0][1],px[0][2],px[0][3],px[0][4],px[0][5]};
      for(int d=0;d<DIM;d++){h.lo[d]=P[d]-r;h.hi[d]=P[d]+r;} printf("radius %g: joint %d, D-block %d, upper %g, H(P)=%g\n",r,concave(&h,1),concave(&h,0),upper(&h),Hpoint(P,h.cw)); } return 0; }
  time_t t0=time(NULL); int bad=0;
  if(mode==3){ /* covering: concavity of Psi(w,.) in D on [P-RK,P+RK]^6, for |a|,|b|,|c| <= RR, at every orbit point P */
    for(int m=0;m<npts;m++){ Box b0; b0.cw=pcw[m]; for(int j=0;j<3;j++){b0.lo[j]=-RR;b0.hi[j]=RR;} for(int d=0;d<6;d++){b0.lo[3+d]=px[m][d]-RK;b0.hi[3+d]=px[m][d]+RK;}
      size_t cap=1<<16, sp=0; Box*st=malloc(cap*sizeof(Box)); st[sp++]=b0; long long nb=0;
      while(sp){ Box b=st[--sp]; nb++; processed++; if(concave(&b,0)){kclosed++; continue;}
        int dm=0; double wd=0; for(int d=0;d<DIM;d++){double x=b.hi[d]-b.lo[d]; if(x>wd){wd=x;dm=d;}}
        if(wd<1e-6){ bad=1; printf("concavity fails near point %d\n",m); break; }
        double mid=(b.lo[dm]+b.hi[dm])/2; Box l=b,r=b; l.hi[dm]=mid; r.lo[dm]=mid; if(sp+2>=cap){cap*=2; st=realloc(st,cap*sizeof(Box));} st[sp++]=l; st[sp++]=r; }
      free(st); printf("point %d (chart %d): %lld boxes, all concave%s\n",m,pcw[m],nb,bad?" NO":""); fflush(stdout); }
    printf("done: mode 3, %d points, %lld boxes, %lld concave; failures: %s\n",npts,processed,kclosed,bad?"YES":"none"); return 0; }
  for(int cw=0;cw<4;cw++){ if(only>=0&&cw!=only) continue; bad|=run_chart(cw); }
  printf("done: mode %d, chart %d: processed %lld boxes in %lds, %lld concavity tests, %lld closed near the orbit, %lld closed in K; unresolved boxes: %s\n",
    mode,only,processed,(long)(time(NULL)-t0),hcalls,hclosed,kclosed,bad?"YES":"none");
  return 0; }
