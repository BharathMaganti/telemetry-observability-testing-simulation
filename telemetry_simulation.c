// Telemetry-pipeline simulation. gcc -O3 sim.c -lm
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>
#include <stdint.h>
#define MD 8
#define MN 5000
static uint64_t s=20261221; static inline uint64_t nx(){s+=0x9E3779B97F4A7C15ull;uint64_t z=s;z=(z^(z>>30))*0xBF58476D1CE4E5B9ull;z=(z^(z>>27))*0x94D049BB133111EBull;return z^(z>>31);}
static inline double U(){return (nx()>>11)*(1.0/9007199254740992.0);}
static double G(){return sqrt(-2*log(1-U()))*cos(6.283185307179586*U());}
typedef struct{int k;/*fail tier or -1*/int slow;/*slow tier or -1*/int reached;double inc[MD];int err[MD];}Req;
typedef struct{int n;double dur;int err;int linked;int named;double w;}Rec; // n copies retained
static Req R[2][MN]; static Rec T[2][MN][MD];
static double med[MD];
static void gen(int w,int N,int D,double pf,double ps,double m,int bt,double f){
 for(int i=0;i<N;i++){Req*r=&R[w][i];r->k=U()<pf?(int)(U()*D):-1;r->slow=(r->k<0&&U()<ps)?(int)(U()*D):-1;
  r->reached=r->k>=0?r->k+1:D;double a=0;int e=0;
  for(int t=r->reached-1;t>=0;t--){double x=med[t]*exp(.5*G());if(t==bt)x*=f;if(t==r->slow)x*=10;a+=x;r->inc[t]=a;
   if(t==r->k)e=1;else if(e&&U()<m)e=0;r->err[t]=e;}}}
static int cmp(const void*a,const void*b){double x=*(double*)a,y=*(double*)b;return (x>y)-(x<y);}
static double thr(int N){static double v[MN];for(int i=0;i<N;i++)v[i]=R[0][i].inc[0];qsort(v,N,8,cmp);return v[(int)(N*.99)];}
// pol 0 full,1 independent status-aware,2 trace-consistent,3 outcome-aware whole trace
static double samp(int w,int N,int D,int pol,double p,double th){double kept=0,tot=0;
 for(int i=0;i<N;i++){Req*r=&R[w][i];double h=U();int any=r->inc[0]>th;for(int t=0;t<r->reached;t++)any|=r->err[t];
  for(int t=0;t<D;t++){Rec*c=&T[w][i][t];memset(c,0,sizeof*c);if(t>=r->reached)continue;tot++;
   int k=pol==0?1:r->err[t]?1:pol==1?U()<p:pol==2?h<p:(any||h<p);
   c->n=k;c->dur=r->inc[t];c->err=r->err[t];c->linked=1;c->named=1;
   c->w=(pol==3&&!any)?1/p:1; if(pol==1||pol==2)c->w=r->err[t]?1:1/p; kept+=k;}}
 return kept/tot;}
// localise: mode 0 linked unweighted,1 linked weighted,2 unlinked difference of weighted means
static int loc(int N,int D,int mode){double S[2][MD]={{0}},W[2][MD]={{0}};
 for(int w=0;w<2;w++)for(int i=0;i<N;i++){for(int t=0;t<D;t++){Rec*c=&T[w][i][t];if(!c->n||c->err||!c->named||c->dur<=0)continue;
   if(mode<2){double d=c->dur;if(t<D-1){Rec*q=&T[w][i][t+1];if(!q->n||!c->linked||!q->linked||!q->named||q->dur<=0||q->err)continue;d-=q->dur;}
     double g=mode?c->w:1;S[w][t]+=g*d;W[w][t]+=g;}
   else {S[w][t]+=c->w*c->dur;W[w][t]+=c->w;}}}
 double M[2][MD];int b=-1;double bv=-1e300;
 for(int w=0;w<2;w++)for(int t=0;t<D;t++)M[w][t]=W[w][t]>0?S[w][t]/W[w][t]:NAN;
 for(int t=0;t<D;t++){double x,y;if(mode==2&&t<D-1){x=M[0][t]-M[0][t+1];y=M[1][t]-M[1][t+1];}else{x=M[0][t];y=M[1][t];}
  if(isnan(x)||isnan(y)||x<=0)continue;if(y/x>bv){bv=y/x;b=t;}}
 return b;}
static void meds(int D){for(int t=0;t<D;t++)med[t]=5+15*U();}
static int chain(int w,int i,int upto){for(int t=0;t<=upto;t++){Rec*c=&T[w][i][t];if(!c->n||!c->linked||!c->named)return 0;}return 1;}
int main(){
 const char*pn[]={"full","indep","consistent","outcome"};
 printf("A volume & chain completeness, N=5000, 400 trials, 1%% fail 1%% slow p=.5\nD,m,policy,volume,failed_complete,slow_complete,se_fail\n");
 int Ds[]={3,5,8};double ms[]={0,.5,1};
 for(int a=0;a<3;a++)for(int b=0;b<3;b++)for(int pol=0;pol<4;pol++){double v=0,f=0,nf=0,sl=0,ns=0;for(int q=0;q<400;q++){int D=Ds[a];meds(D);gen(0,5000,D,.01,.01,ms[b],-1,1);double th=thr(5000);v+=samp(0,5000,D,pol,.5,th);
   for(int i=0;i<5000;i++){Req*r=&R[0][i];if(r->k>=0){nf++;f+=chain(0,i,r->k);}if(r->slow>=0){ns++;sl+=chain(0,i,D-1);}}}
   f/=nf;printf("%d,%.1f,%s,%.3f,%.3f,%.3f,%.4f\n",Ds[a],ms[b],pn[pol],v/400,f,sl/ns,sqrt(f*(1-f)/nf));}
 printf("B bottleneck localisation D=5, 2000 trials\nN,f,policy,linked,linked_weighted,unlinked,volume_test\n");
 int Ns[]={200,1000,5000};double fs[]={1.05,1.1,1.25,1.5};
 for(int a=0;a<3;a++)for(int b=0;b<4;b++)for(int pol=0;pol<4;pol++){int ok[3]={0};double v=0;for(int q=0;q<2000;q++){meds(5);int bt=U()*5;gen(0,Ns[a],5,.01,.01,.5,-1,1);gen(1,Ns[a],5,.01,.01,.5,bt,fs[b]);double th=thr(Ns[a]);samp(0,Ns[a],5,pol,.5,th);v+=samp(1,Ns[a],5,pol,.5,th);for(int z=0;z<3;z++)ok[z]+=loc(Ns[a],5,z)==bt;}
  printf("%d,%.2f,%s,%.3f,%.3f,%.3f,%.3f\n",Ns[a],fs[b],pn[pol],ok[0]/2000.,ok[1]/2000.,ok[2]/2000.,v/2000);}
 s=777000111; printf("C seeded defects, outcome-aware pipeline, D=5 N=5000 f=1.5 m=.5, 1000 trials; defect in test window at one random tier\ndefect,telemetry_test,obs_chain,obs_bottleneck,obs_slow,obs_any,either,loc_accuracy\n");
 const char*dn[]={"none","empty duration 20%","lost trace id 30%","seconds not ms","failures logged as 2xx","silent loss 30%","independent sampling","duplicates 10%","wrong service name"};
 for(int d=0;d<9;d++){int tt=0,o1=0,o2=0,o3=0,oa=0,ei=0;for(int q=0;q<1000;q++){int N=5000;meds(5);int bt=U()*5,j=U()*5;gen(0,N,5,.01,.01,.5,-1,1);gen(1,N,5,.01,.01,.5,bt,1.5);double th=thr(N);samp(0,N,5,3,.5,th);samp(1,N,5,d==6?1:3,.5,th);
   for(int i=0;i<N;i++){Rec*c=&T[1][i][j];if(!c->n)continue;if(d==1&&U()<.2)c->dur=0;if(d==2&&U()<.3)c->linked=0;if(d==3)c->dur/=1000;if(d==4)c->err=0;if(d==5&&U()<.3)c->n=0;if(d==7&&U()<.1)c->n=2;if(d==8)c->named=0;}
   // telemetry tests: per service, >1% of records violating any contract clause
   int tf=0;for(int t=0;t<5;t++){double n=0,b1=0,b2=0,b3=0,b4=0;for(int i=0;i<N;i++){Rec*c=&T[1][i][t];if(!c->n)continue;n+=1;b1+=c->dur==0;b2+=c->dur!=0&&(c->dur<.1||c->dur>60000);b3+=c->n>1;b4+=!c->named;}if(n&&(b1/n>.01||b2/n>.01||b3/n>.01||b4/n>.01))tf=1;}
   // observability tests: known injected failures/slow requests/bottleneck answered from telemetry alone
   double nf=0,cf=0,ns=0,cs=0;for(int i=0;i<N;i++){Req*r=&R[1][i];if(r->k>=0){nf++;cf+=chain(1,i,r->k)&&T[1][i][r->k].err;}if(r->slow>=0){ns++;cs+=chain(1,i,4);}}
   int a=cf/nf<.95,c=cs/ns<.70,l=loc(N,5,1)!=bt;tt+=tf;o1+=a;o2+=l;o3+=c;oa+=a|l|c;ei+=tf|a|l|c;}
  printf("%s,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f,%.3f\n",dn[d],tt/1e3,o1/1e3,o2/1e3,o3/1e3,oa/1e3,ei/1e3,1-o2/1e3);}
}
