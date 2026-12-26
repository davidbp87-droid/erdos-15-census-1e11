// Erdős #15 -- SECOND, separately written full-range program (follow-up
// 2026-12-26, reviewer nt5efb: "A second, separately written program over
// the full range would settle it").
//
// Deliberately different from census15.c in every implementation choice:
//  * bit-packed odd-only segment (1 bit per odd, segment = 2^22 odds),
//    marking by walking a stored next-multiple offset per sieving prime
//    (census15.c recomputes each segment start from low % p, byte array);
//  * F extrema tracked by scanning the sign runs between consecutive
//    primes from the other end (value just before each prime);
//  * S_N summed as per-segment block sums in long double, blocks combined
//    with Kahan compensation (census15.c: term-by-term Kahan).
// Usage: census15_alt X     (X = 100000000000 for the published range)
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>

static uint64_t pi_count;          // primes seen so far
static int64_t  Fval;              // F(cur) at cur = last processed integer
static uint64_t cur;               // last processed integer
static int      sign;              // (-1)^pi(cur), sign for cur+1 .. next prime-1
static int64_t  Fmin, Fmax;
static uint64_t xmin, xmax;
static long double S_total, S_comp;   // Kahan over flushed blocks
static long double block_sum;         // current segment block
static long double Sprev;             // S before the most recent prime term
static uint64_t next_check;

static long double S_now(void){ return S_total + block_sum; }
static void flush_block(void){
  long double y = block_sum - S_comp, t = S_total + y;
  S_comp = (t - S_total) - y; S_total = t; block_sum = 0;
}
static void note_extremum(int64_t v, uint64_t x){
  if(v < Fmin){ Fmin = v; xmin = x; }
  if(v > Fmax){ Fmax = v; xmax = x; }
}
static void emit_checkpoint(uint64_t x){
  // state as of exactly x: pi_count/S cover primes <= x; F extended from cur
  int64_t Fx = Fval + sign * (int64_t)(x - cur);
  int64_t mn = Fmin, mx = Fmax; uint64_t xmn = xmin, xmx = xmax;
  if(Fx < mn){ mn = Fx; xmn = x; }
  if(Fx > mx){ mx = Fx; xmx = x; }
  long double S = S_now();
  printf("CHECK x=%llu pi=%llu F=%lld Fmin=%lld xmin=%llu Fmax=%lld xmax=%llu S=%.18Lf Sprev=%.18Lf mid=%.18Lf\n",
    (unsigned long long)x,(unsigned long long)pi_count,(long long)Fx,
    (long long)mn,(unsigned long long)xmn,(long long)mx,(unsigned long long)xmx,
    S, Sprev, (S+Sprev)/2);
  fflush(stdout);
}
static void advance_checkpoints_before(uint64_t p, uint64_t X){
  while(next_check < p && next_check <= X){
    emit_checkpoint(next_check);
    if(next_check > X/10) next_check = X+1; else next_check *= 10;
  }
}
static void process_prime(uint64_t p, uint64_t X){
  advance_checkpoints_before(p, X);
  // integers cur+1 .. p-1 all carry the current sign
  if(p-1 > cur){
    Fval += sign * (int64_t)(p-1-cur);
    note_extremum(Fval, p-1);
    cur = p-1;
  }
  pi_count++;
  sign = -sign;
  Fval += sign; cur = p;
  note_extremum(Fval, p);
  Sprev = S_now();
  long double term = (long double)pi_count / (long double)p;
  block_sum += (pi_count & 1) ? -term : term;
  while(next_check == p && next_check <= X){
    emit_checkpoint(next_check);
    if(next_check > X/10) next_check = X+1; else next_check *= 10;
  }
}

int main(int argc, char**argv){
  if(argc < 2){ fprintf(stderr,"usage: census15_alt X\n"); return 1; }
  uint64_t X = strtoull(argv[1],NULL,10);
  uint64_t lim = (uint64_t)sqrt((double)X) + 2;
  // sieving primes by a plain sieve (different from census15.c's marking)
  char *comp = calloc(lim+1,1);
  uint32_t *primes = malloc(sizeof(uint32_t)*400000); int np=0;
  for(uint64_t i=2;i<=lim;i++) if(!comp[i]){
    primes[np++]=(uint32_t)i;
    if(i*i<=lim) for(uint64_t j=i*i;j<=lim;j+=i) comp[j]=1;
  }
  // next odd multiple to mark, per odd sieving prime (index into segment odds)
  uint64_t *next_mult = malloc(sizeof(uint64_t)*np);
  for(int i=0;i<np;i++){ uint64_t p=primes[i]; next_mult[i]=p*p; }

  const uint64_t SEG_ODDS = 1ULL<<22;         // odds per segment
  uint8_t *bits = malloc(SEG_ODDS/8);
  pi_count=0; Fval=1; cur=1; sign=1;          // F(1)=(-1)^0=1
  Fmin=0; xmin=0; Fmax=1; xmax=1;
  S_total=0; S_comp=0; block_sum=0; Sprev=0;
  next_check=10;
  process_prime(2,X);
  for(uint64_t low=3; low<=X; low += 2*SEG_ODDS){
    uint64_t high = low + 2*SEG_ODDS - 2; if(high>X) high = X;
    uint64_t cnt = (high-low)/2 + 1;          // odd numbers low..high
    memset(bits,0xFF,(cnt+7)/8);
    for(int i=1;i<np;i++){
      uint64_t p=primes[i];
      if(p*p>high && next_mult[i]>high) { /* still may need marking */ }
      uint64_t m = next_mult[i];
      if(m<low){ // advance to first odd multiple >= low (only at start)
        uint64_t r = low % p; m = low + ((p-r)%p); if(!(m&1)) m+=p;
        if(m < p*p) m = p*p;
      }
      for(; m<=high; m += 2*p){
        uint64_t idx=(m-low)/2;
        bits[idx>>3] &= ~(1u<<(idx&7));
      }
      next_mult[i]=m;
    }
    for(uint64_t idx=0; idx<cnt; idx++)
      if(bits[idx>>3] & (1u<<(idx&7)))
        process_prime(low+2*idx, X);
    flush_block();
  }
  while(next_check<=X){
    emit_checkpoint(next_check);
    if(next_check > X/10) break; next_check *= 10;
  }
  int64_t Fx = Fval + sign*(int64_t)(X-cur);
  note_extremum(Fx,X);
  printf("DONE X=%llu pi=%llu F=%lld Fmin=%lld xmin=%llu Fmax=%lld xmax=%llu S=%.18Lf Sprev=%.18Lf\n",
    (unsigned long long)X,(unsigned long long)pi_count,(long long)Fx,
    (long long)Fmin,(unsigned long long)xmin,(long long)Fmax,(unsigned long long)xmax,
    S_now(), Sprev);
  return 0;
}
