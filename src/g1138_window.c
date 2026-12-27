// Erdos 1138 census. mode "gaps K": pi(10^k), max prime gap d below 10^k (first occurrence), k=3..K.
// mode "ratio X D": for x=X, d=D, C in {3/2,2,3,4}: exact min/max over integer y, x/2<y<x of (pi(y+C d)-pi(y))/(C d/ln y).
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <omp.h>
typedef uint64_t u64;

#define SEG (1u<<22)
static uint32_t *sp; static int nsp;
static void sieve(u64 lo,u64 hi,unsigned char*f){ // f[i]=1 if lo+i prime, i in [0,hi-lo)
  u64 n=hi-lo; memset(f,1,n);
  for(int i=0;i<nsp;i++){ u64 p=sp[i]; if(p*p>=hi)break; u64 m=(lo+p-1)/p*p; if(m<p*p)m=p*p; for(;m<hi;m+=p)f[m-lo]=0; }
  for(u64 v=lo;v<2&&v<hi;v++) f[v-lo]=0;
}
typedef struct{u64 a,b,cnt,fp,lp,mg,mgs;}S1;
int main(int argc,char**argv){
  if(argc<3){return 1;}
  u64 top = strcmp(argv[1],"gaps")==0 ? 1: 0; (void)top;
  u64 X;
  if(!strcmp(argv[1],"gaps")){ int K=atoi(argv[2]); X=1; for(int i=0;i<K;i++)X*=10; } else X=strtoull(argv[2],0,10);
  u64 lim=(u64)sqrt((double)(X+100000))+10; char*s=calloc(lim+1,1); sp=malloc(4*lim); nsp=0;
  for(u64 i=2;i<=lim;i++) if(!s[i]){sp[nsp++]=i; for(u64 j=i*i;j<=lim;j+=i)s[j]=1;}
  if(!strcmp(argv[1],"gaps")){
    int K=atoi(argv[2]); u64 cuts[20]; int nc=0; u64 p10=1000; for(int k=3;k<=K;k++){cuts[nc++]=p10;p10*=10;}
    u64 cap=X/SEG+64; S1*b=malloc(cap*sizeof(S1)); u64 nb=0,cur=0; int ci=0;
    while(cur<X){ u64 e=cur+SEG; if(e>X)e=X; if(ci<nc&&cuts[ci]<=cur)ci++; if(ci<nc&&cuts[ci]<e)e=cuts[ci]; b[nb].a=cur;b[nb].b=e;nb++;cur=e; }
    #pragma omp parallel
    { unsigned char*f=malloc(SEG);
      #pragma omp for schedule(dynamic,8)
      for(u64 k=0;k<nb;k++){ S1*g=&b[k]; sieve(g->a,g->b,f); u64 n=g->b-g->a; u64 prev=0,cnt=0,mg=0,mgs=0,fp=0;
        for(u64 i=0;i<n;i++) if(f[i]){ u64 p=g->a+i; cnt++; if(!prev)fp=p; else if(p-prev>mg){mg=p-prev;mgs=prev;} prev=p; }
        g->cnt=cnt;g->fp=fp;g->lp=prev;g->mg=mg;g->mgs=mgs; }
      free(f); }
    u64 tc=0,rmg=0,rmgs=0,lp=0; ci=0;
    for(u64 k=0;k<nb;k++){ S1*g=&b[k]; if(!g->cnt) continue;
      if(lp){ u64 cg=g->fp-lp; // straddling gap start lp
        // if a cut lies between: boundary handling below
        (void)cg; }
      // check if previous segment ended at a cut x: report before adding the cross gap
      if(k>0 && ci<nc && b[k].a==cuts[ci]){ u64 x=cuts[ci]; u64 dm=rmg,fs=rmgs; u64 cg=g->fp-lp; if(cg>dm){dm=cg;fs=lp;}
        printf("x=%llu pi=%llu d_excl_straddle=%llu first_excl=%llu d_incl_straddle=%llu first_incl=%llu\n",(unsigned long long)x,(unsigned long long)tc,(unsigned long long)rmg,(unsigned long long)rmgs,(unsigned long long)dm,(unsigned long long)fs); ci++; }
      if(lp){ u64 cg=g->fp-lp; if(cg>rmg){rmg=cg;rmgs=lp;} }
      if(g->mg>rmg){rmg=g->mg;rmgs=g->mgs;}
      tc+=g->cnt; lp=g->lp; }
    printf("x=%llu pi=%llu d=%llu first=%llu (last cut; no straddle info)\n",(unsigned long long)X,(unsigned long long)tc,(unsigned long long)rmg,(unsigned long long)rmgs);
    return 0; }
  // ratio mode
  u64 D=strtoull(argv[3],0,10); double Cs[4]={1.5,2,3,4}; u64 L[4]; for(int i=0;i<4;i++){ double v=Cs[i]*D; L[i]=(u64)llround(v); if(fabs(v-L[i])>1e-9){fprintf(stderr,"C*d not integer\n");return 2;} }
  u64 ya=X/2+1, yb=X; if(argc>5){ya=strtoull(argv[4],0,10);yb=strtoull(argv[5],0,10);}
  const u64 YS=1u<<22; u64 ns=(yb-ya+YS-1)/YS; int nt=omp_get_max_threads();
  #define MC 1024
  u64 (*first)[4][MC]=calloc(nt,sizeof(*first)); u64 (*last)[4][MC]=calloc(nt,sizeof(*last));
  #pragma omp parallel
  { int t=omp_get_thread_num(); u64 Lm=L[3]; unsigned char*f=malloc(YS+Lm+8);
    #pragma omp for schedule(dynamic,4)
    for(u64 g=0;g<ns;g++){ u64 a=ya+g*YS,b=a+YS; if(b>yb)b=yb; sieve(a,b+Lm+1,f);
      // f index i <-> number a+i. window for y: (y, y+L] : primes q with y<q<=y+L
      u64 cnt[4]; for(int c=0;c<4;c++){ u64 k=0; for(u64 q=1;q<=L[c];q++) k+=f[q]; cnt[c]=k; // y=a -> q in a+1..a+L -> indices 1..L
        if(!first[t][c][k]||a<first[t][c][k]) first[t][c][k]=a; }
      for(u64 y=a+1;y<b;y++){ u64 i=y-a; for(int c=0;c<4;c++){ u64 nk=cnt[c]-f[i]+f[i+L[c]]; if(nk!=cnt[c]){ // y: window (y,y+L]; moving from y-1 to y drops prime y, adds y+L
              if(!last[t][c][cnt[c]]||y-1>last[t][c][cnt[c]]) last[t][c][cnt[c]]=y-1; cnt[c]=nk; if(!first[t][c][nk]||y<first[t][c][nk]) first[t][c][nk]=y; } } }
      for(int c=0;c<4;c++){ if(!last[t][c][cnt[c]]||b-1>last[t][c][cnt[c]]) last[t][c][cnt[c]]=b-1; }
    }
    free(f); }
  printf("x=%llu d=%llu\n",(unsigned long long)X,(unsigned long long)D);
  for(int c=0;c<4;c++){ double mn=1e9,mx=0; u64 ymn=0,ymx=0,cmn=0,cmx=0;
    for(int k=0;k<MC;k++){ u64 fy=0,ly=0; for(int t=0;t<nt;t++){ if(first[t][c][k]&&(!fy||first[t][c][k]<fy))fy=first[t][c][k]; if(last[t][c][k]>ly)ly=last[t][c][k]; }
      if(!fy)continue; double vmin=k*log((double)fy)/L[c], vmax=k*log((double)ly)/L[c];
      if(vmin<mn){mn=vmin;ymn=fy;cmn=k;} if(vmax>mx){mx=vmax;ymx=ly;cmx=k;} }
    printf("  C=%.1f min %.9f at y=%llu count=%llu  max %.9f at y=%llu count=%llu\n",Cs[c],mn,(unsigned long long)ymn,(unsigned long long)cmn,mx,(unsigned long long)ymx,(unsigned long long)cmx); }
  return 0;}
