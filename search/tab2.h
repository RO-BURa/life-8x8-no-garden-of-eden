#pragma once
#include "core2.h"
#include <chrono>
#include <cmath>
#include <map>
static uint8_t L18[1<<18];
static inline int T3(int x,int y,int z){return L18[(x&63)|(y&63)<<6|(z&63)<<12]|L18[(x>>4)|(y>>4)<<6|(z>>4)<<12]<<4;}
static __m256i *D1; // [row1<<10|row2]... index row2*1024+row1 -> set of r1
static const int BW=1,NBETA=128/BW; // D2 layout [beta][row3][row2][BW]
static Z *D2; // [row3*1024+row2] -> 65536-bit set (r2 major,r1 minor), 128 Z
static double now(){return chrono::duration<double>(chrono::steady_clock::now().time_since_epoch()).count();}
static void initTab(){
  for(int x=0;x<64;x++)for(int y=0;y<64;y++)for(int z=0;z<64;z++){int r=0;for(int c=1;c<=4;c++){int n=__builtin_popcount(x>>(c-1)&7)+__builtin_popcount(z>>(c-1)&7)+__builtin_popcount(y>>(c-1)&5);r|=life(y>>c&1,n)<<(c-1);}L18[x|y<<6|z<<12]=r;}
  D1=(__m256i*)aligned_alloc(64,32ull<<20);D2=(Z*)aligned_alloc(1<<21,8192ull<<20);
  memset(D1,0,32ull<<20);
  #pragma omp parallel for schedule(dynamic,8)
  for(int r2=0;r2<1024;r2++)for(int r1=0;r1<1024;r1++){uint64_t m[4]={0,0,0,0};for(int r0=0;r0<1024;r0++){int t=T3(r0,r1,r2);m[t>>6]|=1ull<<(t&63);}_mm256_store_si256(D1+(r2<<10|r1),_mm256_loadu_si256((__m256i*)m));}
  #pragma omp parallel for schedule(dynamic,8)
  for(int r3=0;r3<1024;r3++){alignas(64) Z buf[128];__m256i*q=(__m256i*)buf;for(int r2=0;r2<1024;r2++){memset(q,0,8192);
    for(int r1=0;r1<1024;r1++){int t=T3(r1,r2,r3);q[t]=_mm256_or_si256(q[t],D1[r2<<10|r1]);}
    for(int b=0;b<NBETA;b++)for(int w=0;w<BW;w++)_mm512_stream_si512(D2+((((size_t)b<<20)|(r3<<10)|r2)*BW+w),buf[b*BW+w]);}}
}
// position index x (24 bits) <-> pattern code a=r1|r2<<8|r3<<16, for BW=1:  x = [r2>>1 :7][r3 :8][r2&1 :1][r1 :8]
static_assert(BW==1);
static inline int x2a(int x){return (x&511)|((x>>17)<<9)|((x>>9&255)<<16);}
static inline int a2x(int a){return (a&511)|((a>>9&127)<<17)|((a>>16)<<9);}
static uint16_t rord[1024];static int roi=[]{int n=0;for(int k=0;k<=10;k++)for(int x=0;x<1024;x++)if(__builtin_popcount(x)==k)rord[n++]=x;return 0;}();
static int row3list(int u,int v,int r4,int*out){int n=0;for(int i=0;i<1024;i++)if(T3(i,u,v)==r4)out[n++]=i;return n;}
struct Job{Z*A;int u,v,r;};
static void buildBatch(vector<Job>&jobs){
  if(jobs.empty())return;
  vector<vector<int>> by(1024);vector<vector<const uint8_t*>> tp(1024);map<int,vector<uint8_t>> tabs;
  for(size_t j=0;j<jobs.size();j++){memset(jobs[j].A,0,2<<20);int l[1024],n=row3list(jobs[j].u,jobs[j].v,jobs[j].r,l);for(int i=0;i<n;i++){int key=l[i]<<10|jobs[j].u;auto&t=tabs[key];if(t.empty()){t.resize(1024);for(int r2=0;r2<1024;r2++)t[r2]=T3(r2,l[i],jobs[j].u);}by[l[i]].push_back(j);tp[l[i]].push_back(t.data());}}
  for(int b=0;b<NBETA;b++)for(int r3=0;r3<1024;r3++)for(size_t k=0;k<by[r3].size();k++){
    const Z*s=D2+(((size_t)b<<20)|(r3<<10))*BW;Z*d=jobs[by[r3][k]].A+(size_t)b*256*BW;const uint8_t*t=tp[r3][k];
    for(int r2=0;r2<1024;r2++,s+=BW){Z*q=d+t[r2]*BW;for(int w=0;w<BW;w++)q[w]=_mm512_or_si512(q[w],s[w]);}}
}
