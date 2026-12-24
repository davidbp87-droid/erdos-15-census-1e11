// Erdős #15 finite census: F(x)=sum_{n<=x} (-1)^pi(n), extrema, and
// S_N=sum_{n<=N} (-1)^n n/p_n at N=pi(10^k). Segmented odd-only sieve.
// Usage: census15 X   (X = 10^11 for the published run)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
static uint64_t Xglob;
static uint64_t pi_; static int64_t F,Fmin,Fmax; static uint64_t xmin,xmax;
static long double S,comp, Sprev;
static uint64_t next_check; static int check_exp;
static void checkpoint(uint64_t x){
  printf("CHECK x=%llu pi=%llu F=%lld Fmin=%lld xmin=%llu Fmax=%lld xmax=%llu S=%.18Lf Sprev=%.18Lf mid=%.18Lf\n",
    (unsigned long long)x,(unsigned long long)pi_,(long long)F,(long long)Fmin,(unsigned long long)xmin,
    (long long)Fmax,(unsigned long long)xmax,S,Sprev,(S+Sprev)/2);
  fflush(stdout);
}
int main(int argc,char**argv){
  uint64_t X=strtoull(argv[1],NULL,10); Xglob=X;
  uint64_t seg=1<<(argc>2?atoi(argv[2]):20);
  uint64_t lim=(uint64_t)sqrt((double)X)+1;
  char *small=malloc(lim+1); memset(small,1,lim+1);
  uint64_t *primes=malloc(sizeof(uint64_t)*1000000); int np=0;
  for(uint64_t i=2;i<=lim;i++) if(small[i]){primes[np++]=i; if(i*i<=lim) for(uint64_t j=i*i;j<=lim;j+=i) small[j]=0;}
  char *buf=malloc(seg);
  pi_=0; F=1; Fmin=0; Fmax=1; xmin=0; xmax=1; S=0; comp=0; Sprev=0;
  uint64_t cur=1; int sign=1;
  next_check=10; check_exp=1;
  // checkpoints are at x=10^k; state must be as of x exactly. We process
  // prime blocks; before crossing a checkpoint inside a gap block or at a
  // prime > checkpoint, emit checkpoint with F extended linearly and
  // pi_/S as of last prime <= checkpoint.
  for(uint64_t low=3; low<=X; low+=2*seg){
    uint64_t high=low+2*seg-2; if(high>X) high=X;
    uint64_t cnt=(high-low)/2+1;
    memset(buf,1,cnt);
    for(int i=1;i<np;i++){uint64_t p=primes[i]; if(p*p>high) break;
      uint64_t start=p*p; if(start<low){uint64_t r=low%p; start=low+((p-r)%p); if((start&1)==0)start+=p;}
      for(uint64_t j=start;j<=high;j+=2*p) buf[(j-low)/2]=0;
    }
    if(low==3){
      pi_=1; sign=-1; F+=sign; cur=2; Sprev=S;
      long double term=-0.5L; long double y=term-comp,t=S+y; comp=(t-S)-y; S=t;
      if(F<Fmin){Fmin=F;xmin=2;}
    }
    for(uint64_t i=0;i<cnt;i++) if(buf[i]){
      uint64_t p=low+2*i;
      while(next_check<p && next_check<=X){
        // integers cur+1..next_check have current sign
        int64_t Fx=F+sign*(int64_t)(next_check-cur);
        int64_t mn=Fmin,mx=Fmax; uint64_t xmn=xmin,xmx=xmax;
        if(Fx<mn){mn=Fx;xmn=next_check;} if(Fx>mx){mx=Fx;xmx=next_check;}
        int64_t saveF=F,saveMn=Fmin,saveMx=Fmax; uint64_t saveXmn=xmin,saveXmx=xmax;
        F=Fx;Fmin=mn;Fmax=mx;xmin=xmn;xmax=xmx; checkpoint(next_check);
        F=saveF;Fmin=saveMn;Fmax=saveMx;xmin=saveXmn;xmax=saveXmx;
        if(next_check>X/10) next_check=X+1; else next_check*=10;
      }
      uint64_t gap=p-cur-1;
      if(gap){F+=sign*(int64_t)gap;
        if(F<Fmin){Fmin=F;xmin=p-1;} if(F>Fmax){Fmax=F;xmax=p-1;}}
      pi_++; sign=-sign; F+=sign; cur=p;
      Sprev=S;
      long double term=(long double)pi_/(long double)p; if(pi_&1)term=-term;
      long double y=term-comp,t=S+y; comp=(t-S)-y; S=t;
      if(F<Fmin){Fmin=F;xmin=p;} if(F>Fmax){Fmax=F;xmax=p;}
      while(next_check==p && next_check<=X){checkpoint(next_check);
        if(next_check>X/10) next_check=X+1; else next_check*=10;}
    }
  }
  while(next_check<=X){
    int64_t Fx=F+sign*(int64_t)(next_check-cur);
    if(Fx<Fmin){Fmin=Fx;xmin=next_check;} if(Fx>Fmax){Fmax=Fx;xmax=next_check;}
    F=Fx; cur=next_check; checkpoint(next_check);
    if(next_check>X/10) break; next_check*=10;
  }
  printf("DONE X=%llu pi=%llu F=%lld Fmin=%lld xmin=%llu Fmax=%lld xmax=%llu S=%.18Lf\n",
    (unsigned long long)X,(unsigned long long)pi_,(long long)F,(long long)Fmin,(unsigned long long)xmin,
    (long long)Fmax,(unsigned long long)xmax,S);
  return 0;
}
