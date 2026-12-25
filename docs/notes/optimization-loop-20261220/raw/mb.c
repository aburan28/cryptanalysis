#include "linalg.h"
#include "ca_internal.h"
#include "cryptanalysis/ca_modarith.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
static double now(void){struct timespec t;clock_gettime(CLOCK_MONOTONIC,&t);return t.tv_sec+t.tv_nsec*1e-9;}
static uint64_t fnv(uint64_t h,const uint64_t*p,size_t n){for(size_t i=0;i<n;i++){h^=p[i];h*=1099511628211ULL;}return h;}
int main(int argc,char**argv){
  const char*which=argc>1?argv[1]:"all";
  uint64_t hash=1469598103934665603ULL;
  if(!strcmp(which,"all")||!strcmp(which,"dense")){
    uint64_t qs[]={4294967311ULL,2305843009213693951ULL,9223372036854775837ULL};
    uint32_t ns[]={192,384};
    for(int a=0;a<3;a++)for(int b=0;b<2;b++){
      uint64_t q=qs[a];uint32_t n=ns[b];
      ca_rng r;ca_rng_seed(&r,0xabc0000ULL+a*10+b);
      uint64_t*M0=malloc((size_t)n*n*8),*M=malloc((size_t)n*n*8),*rhs0=malloc(n*8),*rhs=malloc(n*8),*x=malloc(n*8);
      for(size_t i=0;i<(size_t)n*n;i++)M0[i]=ca_rng_below(&r,q);
      for(uint32_t i=0;i<n;i++)rhs0[i]=ca_rng_below(&r,q);
      double t0=now();int reps=4;
      for(int k=0;k<reps;k++){memcpy(M,M0,(size_t)n*n*8);memcpy(rhs,rhs0,n*8);
        int rc=ca_dense_solve_mod_prime(M,n,rhs,q,x);if(rc){printf("rc %d\n",rc);return 1;}}
      double t=(now()-t0)/reps;
      hash=fnv(hash,x,n);
      printf("dense q=%llu n=%u %.6f s\n",(unsigned long long)q,n,t);
    }
  }
  if(!strcmp(which,"all")||!strcmp(which,"inv")){
    uint64_t ms[]={1000003ULL,4294967311ULL,2305843009213693951ULL,18446744073709551557ULL};
    for(int a=0;a<4;a++){
      uint64_t m=ms[a];ca_rng r;ca_rng_seed(&r,77+a);
      enum{N=1<<20};uint64_t*v=malloc(N*8);for(int i=0;i<N;i++)v[i]=1+ca_rng_below(&r,m-1);
      double t0=now();uint64_t acc=0;
      for(int i=0;i<N;i++)acc+=ca_invmod(v[i],m);
      double t=now()-t0;hash=fnv(hash,&acc,1);
      printf("invmod m=%llu %.2f ns/op\n",(unsigned long long)m,t/N*1e9);
    }
  }
  printf("HASH %016llx\n",(unsigned long long)hash);
  return 0;}
