// Bitset transfer DP for predecessors of Life patterns of width W=8 (pred width 10).
#pragma once
#include <immintrin.h>
#include <cstdint>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <vector>
#include <algorithm>
#include <random>
#include <array>
using namespace std;
typedef __m512i Z;
static const int NB=22, NBLK=1<<(NB-9); // 8192 zmm
struct alignas(64) St{ Z b[NBLK]; };
struct Step{ int slot; uint8_t idx[NBLK]; Z ok[2][128][2][2]; }; // ok[target][hi][x][y]
static Step *steps[8][8]; // row, col(0..7 for cell 1..8)
static int layU[9][10], layE[9][2]; // layU[r]: slots of u at start of row r ; layV
static int layV[9][10];
static int projA[8][2];
static inline bool life(int c,int n){return n==3||(n==2&&c);}
static void initCore(){
  for(int i=0;i<10;i++){layU[0][i]=0;}
  // initial layout: put u0.. in high slots
  // initial layout chosen so that after 4 rows: u_j=slot j, v_j=slot 10+j, free slots 20,21
  {int U[10],V[10],E[2];for(int i=0;i<10;i++)U[i]=i,V[i]=10+i;E[0]=20;E[1]=21;
   for(int k=0;k<4;k++){int U0[10],V0[10],E0[2];for(int j=0;j<10;j++)V0[j]=U[j];E0[0]=V[0];E0[1]=V[1];for(int j=0;j<8;j++)U0[j]=V[j+2];U0[8]=E[0];U0[9]=E[1];
    memcpy(U,U0,sizeof U);memcpy(V,V0,sizeof V);memcpy(E,E0,sizeof E);}
   for(int i=0;i<10;i++)layU[0][i]=U[i],layV[0][i]=V[i];layE[0][0]=E[0];layE[0][1]=E[1];}
  for(int r=0;r<8;r++){
    int *U=layU[r],*V=layV[r]; int Wl[10];
    Wl[0]=layE[r][0];Wl[1]=layE[r][1];
    for(int j=2;j<10;j++)Wl[j]=U[j-2];
    for(int c=1;c<=8;c++){
      Step*s=(Step*)aligned_alloc(64,(sizeof(Step)+63)/64*64); steps[r][c-1]=s;
      s->slot=U[c-1];
      int pos[7]={U[c],U[c+1],V[c-1],V[c],V[c+1],Wl[c-1],Wl[c]};
      int hi[7],nh=0;
      for(int i=0;i<7;i++) if(pos[i]>=9) hi[i]=nh++; else hi[i]=-1;
      for(int b=0;b<NBLK;b++){int x=0;for(int i=0;i<7;i++)if(hi[i]>=0&&(b>>(pos[i]-9)&1))x|=1<<hi[i]; s->idx[b]=x;}
      for(int h=0;h<(1<<nh);h++)for(int x=0;x<2;x++)for(int y=0;y<2;y++){
        uint64_t m[2][8];memset(m,0,sizeof m);
        for(int p=0;p<512;p++){
          int v[7];for(int i=0;i<7;i++)v[i]=hi[i]>=0?(h>>hi[i]&1):(p>>pos[i]&1);
          int n=x+v[0]+v[1]+v[2]+v[4]+v[5]+v[6]+y;
          m[life(v[3],n)][p>>6]|=1ull<<(p&63);
        }
        for(int t=0;t<2;t++)s->ok[t][h][x][y]=_mm512_loadu_si512(m[t]);
      }
    }
    projA[r][0]=U[8];projA[r][1]=U[9];
    layE[r+1][0]=U[8];layE[r+1][1]=U[9];
    for(int j=0;j<10;j++){layU[r+1][j]=V[j];layV[r+1][j]=Wl[j];}
  }
}
static inline Z sw(Z x,int s){ // swap bit-halves for in-word slot s
  switch(s){
   case 0:case 1:case 2:case 3:case 4:case 5:{
     static const uint64_t M[6]={0x5555555555555555ull,0x3333333333333333ull,0x0f0f0f0f0f0f0f0full,0x00ff00ff00ff00ffull,0x0000ffff0000ffffull,0xffffffffull};
     Z m=_mm512_set1_epi64(M[s]);int k=1<<s;
     return _mm512_or_si512(_mm512_and_si512(_mm512_srl_epi64(x,_mm_cvtsi32_si128(k)),m),_mm512_sll_epi64(_mm512_and_si512(x,m),_mm_cvtsi32_si128(k)));}
   case 6:return _mm512_permutex_epi64(x,0xB1);
   case 7:return _mm512_permutex_epi64(x,0x4E);
   default:return _mm512_shuffle_i64x2(x,x,0x4E);
  }
}
static inline Z lowmask(int s){uint64_t m[8];for(int i=0;i<8;i++)m[i]=0;for(int p=0;p<512;p++)if(!(p>>s&1))m[p>>6]|=1ull<<(p&63);return _mm512_loadu_si512(m);}
static Z LM[9]; static int lminit=[]{for(int s=0;s<9;s++)LM[s]=lowmask(s);return 0;}();
// one cell
static void cell(const St&__restrict A,St&__restrict B,int r,int c,int t){
  Step*s=steps[r][c];int sl=s->slot;auto ok=s->ok[t];
  if(sl>=9){int d=1<<(sl-9);
    for(int g=0;g<NBLK;g+=2*d)for(int b=g;b<g+d;b++){
      Z x0=A.b[b],x1=A.b[b+d];auto&o=ok[s->idx[b]];
      _mm512_store_si512(&B.b[b],_mm512_or_si512(_mm512_and_si512(x0,o[0][0]),_mm512_and_si512(x1,o[1][0])));
      _mm512_store_si512(&B.b[b+d],_mm512_or_si512(_mm512_and_si512(x0,o[0][1]),_mm512_and_si512(x1,o[1][1])));
    }
  }else{Z L=LM[sl];
    for(int b=0;b<NBLK;b++){Z x=A.b[b],y=sw(x,sl);auto&o=ok[s->idx[b]];
      // x0 in low pos: from x at low, from y at high
      Z x0=_mm512_mask_blend_epi64(0,x,x);x0=_mm512_ternarylogic_epi64(L,x,y,0xCA);
      Z x1=_mm512_ternarylogic_epi64(L,y,x,0xCA);
      Z lo=_mm512_or_si512(_mm512_and_si512(x0,o[0][0]),_mm512_and_si512(x1,o[1][0]));
      Z hi=_mm512_or_si512(_mm512_and_si512(x0,o[0][1]),_mm512_and_si512(x1,o[1][1]));
      _mm512_store_si512(&B.b[b],_mm512_ternarylogic_epi64(L,lo,hi,0xCA));
    }
  }
}
static void orslot(St&B,int sl){
  if(sl>=9){int d=1<<(sl-9);for(int g=0;g<NBLK;g+=2*d)for(int b=g;b<g+d;b++)B.b[b]=B.b[b+d]=_mm512_or_si512(B.b[b],B.b[b+d]);}
  else for(int b=0;b<NBLK;b++)B.b[b]=_mm512_or_si512(B.b[b],sw(B.b[b],sl));
}
static void endrow(St&B,int r){orslot(B,projA[r][0]);orslot(B,projA[r][1]);}
static uint64_t pop(const St&A){Z s=_mm512_setzero_si512();for(int b=0;b<NBLK;b++)s=_mm512_add_epi64(s,_mm512_popcnt_epi64(A.b[b]));return _mm512_reduce_add_epi64(s);}
static void row(const St&A,St&B,St&T,int r,int pat){ // pat bit c = cell c
  const St*cur=&A;St*n1=&T,*n2=&B; // 8 steps: ends in B
  for(int c=0;c<8;c++){St*o=(c&1)?&B:&T;cell(*cur,*o,r,c,pat>>c&1);cur=o;}
  endrow(B,r);
}
// extract canonical 2^20 bit set (u=row r+... index = u | v<<10, bit j = col j)
static bool get(const St&A,int r,int u,int v){ // layout at start of row r
  uint32_t p=0;for(int j=0;j<10;j++){if(u>>j&1)p|=1u<<layU[r][j];if(v>>j&1)p|=1u<<layV[r][j];}
  return ((const uint64_t*)A.b)[p>>6]>>(p&63)&1;
}
