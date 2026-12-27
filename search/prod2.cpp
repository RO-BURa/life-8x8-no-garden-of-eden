// For each middle pair (r4,r5): find witness set K of interface states (row4,row5) hitting every (a,b) pair.
#include "tab2.h"
#include <omp.h>
#include <map>
#include <mutex>
static const int N=1<<20;
static vector<uint32_t> pos0; // state idx -> bit position after 4 rows (u=row4 low 10, v=row5 high)
static inline int flip(int s){return s>>10|(s&1023)<<10;}
static int rev8(int x){int y=0;for(int j=0;j<8;j++)if(x>>j&1)y|=128>>j;return y;}
static int rev24(int a){return rev8(a&255)|rev8(a>>8&255)<<8|rev8(a>>16&255)<<16;}
static vector<int> H[256]; static mutex mu;
static int R0=0;static int WT=250, MAXS=400, CAP3=1024; static double PLIM=3e9,ETA=0.12,BON=1.0;
typedef vector<uint64_t> BS;
struct Th{
  St*P; mt19937_64 g; vector<uint8_t> C[2]; vector<Z*> freeA;
  Z* getA(){if(freeA.size()){Z*a=freeA.back();freeA.pop_back();return a;}return (Z*)aligned_alloc(1<<21,2<<20);}
  Th(int s):g(s){P=(St*)aligned_alloc(64,sizeof(St)*6);C[0].resize(1<<24);C[1].resize(1<<24);}
  void F(int a,int r,BS&B){ // unflipped
    memset(P,0xff,sizeof(St));int rr[4]={a&255,a>>8&255,a>>16,r};for(int k=0;k<4;k++)row(P[k],P[k+1],P[5],k,rr[k]);
    const uint64_t*q=(uint64_t*)P[4].b;B.assign(q,q+N/64);}
};
struct Res{vector<pair<int,int>> K;double pairs=0;int iters=0;long unc=0;int added=0;bool orphan=false;int oa=0,ob=0;double t[5]={0,0,0,0,0};double tb=0;int nb=0;};
static Res solve(Th&T,int r4,int r5,map<int,Z*>&cA,vector<int>&s4,vector<BS>&f4){
  Res R;int rr[2]={r4,r5};
  vector<int> smp[2];vector<BS> F[2];
  double t0=now();
  {lock_guard<mutex> l(mu);smp[0]=H[r4];smp[1]=H[r5];}
  if(s4.size()){smp[0]=s4;F[0].swap(f4);}
  for(int sd=0;sd<2;sd++){while(smp[sd].size()<150)smp[sd].push_back(T.g()&0xffffff);for(size_t i=F[sd].size();i<smp[sd].size();i++){BS b;T.F(smp[sd][i],rr[sd],b);F[sd].push_back(b);}}
  R.t[0]+=now()-t0;
  map<int,Z*> cB;auto get=[&](int sd,int s){auto&c=sd?cB:cA;auto it=c.find(s);if(it!=c.end())return it->second;Z*A=T.getA();vector<Job> jb;if(sd)jb.push_back({A,s>>10,s&1023,r5});else jb.push_back({A,s&1023,s>>10,r4});buildBatch(jb);return c[s]=A;};
  for(R.iters=1;;R.iters++){
    t0=now();
    int n0=smp[0].size(),n1=smp[1].size(),n=n0+n1;
    vector<uint16_t> cnt[2];
    for(int sd=0;sd<2;sd++){cnt[sd].assign(N,0);for(auto&f:F[sd]){__mmask32*m=(__mmask32*)f.data();for(int x=0;x<N/32;x++){__m512i*q=(__m512i*)&cnt[sd][x*32];_mm512_storeu_si512(q,_mm512_mask_add_epi16(_mm512_loadu_si512(q),m[x],_mm512_loadu_si512(q),_mm512_set1_epi16(1)));}}}
    vector<float> pp(N);for(int i=0;i<N;i++)pp[i]=cnt[0][i]/(float)n0+cnt[1][flip(i)]/(float)n1;
    vector<int> c(N);for(int i=0;i<N;i++)c[i]=i;int NC=4096;nth_element(c.begin(),c.begin()+NC,c.end(),[&](int a,int b){return pp[a]>pp[b];});c.resize(NC);
    vector<__mmask16> M((size_t)n*NC/16,0);for(int i=0;i<n;i++){auto&f=i<n0?F[0][i]:F[1][i-n0];for(int j=0;j<NC;j++){int s=i<n0?c[j]:flip(c[j]);M[(size_t)i*NC/16+j/16]|=(f[s>>6]>>(s&63)&1)<<(j&15);}}
    vector<float> w(n);for(int i=0;i<n;i++)w[i]=1.f/(i<n0?n0:n1);
    map<int,int> K;vector<float> sc(NC);float eta=exp(-ETA);vector<float> bon(NC,1.f);for(int j=0;j<NC;j++)if(cA.count(c[j]))bon[j]=BON;
    for(int k=0;k<WT;k++){double sA=0,sB=0;for(int i=0;i<n0;i++)sA+=w[i];for(int i=n0;i<n;i++)sB+=w[i];for(int i=0;i<n;i++)w[i]/=i<n0?sA:sB;
      fill(sc.begin(),sc.end(),0);for(int i=0;i<n;i++){__m512 x=_mm512_set1_ps(w[i]);const __mmask16*m=&M[(size_t)i*NC/16];for(int j=0;j<NC/16;j++){__m512 q=_mm512_loadu_ps(&sc[j*16]);_mm512_storeu_ps(&sc[j*16],_mm512_mask_add_ps(q,m[j],q,x));}}
      for(int j=0;j<NC;j++)sc[j]*=bon[j];int b=max_element(sc.begin(),sc.end())-sc.begin();K[c[b]]++;bon[b]=BON;for(int i=0;i<n;i++)if(M[(size_t)i*NC/16+b/16]>>(b&15)&1)w[i]*=eta;}
    vector<pair<int,int>> kv(K.begin(),K.end());sort(kv.begin(),kv.end(),[](auto a,auto b){return a.second>b.second;});
    R.t[1]+=now()-t0;t0=now();
    {auto trim=[&](map<int,Z*>&c,size_t lim){if(c.size()+K.size()<=lim)return;for(auto it=c.begin();it!=c.end();)if(!K.count(it->first)){T.freeA.push_back(it->second);it=c.erase(it);}else ++it;};trim(cA,170);trim(cB,0);while(T.freeA.size()>60){free(T.freeA.back());T.freeA.pop_back();}}
    {vector<Job> jb;for(auto&k:K){int s=k.first;if(!cA.count(s)){Z*a=cA[s]=T.getA();jb.push_back({a,s&1023,s>>10,r4});}if(!cB.count(s)){Z*a=cB[s]=T.getA();jb.push_back({a,s>>10,s&1023,r5});}}double tb=now();buildBatch(jb);R.tb+=now()-tb;R.nb+=jb.size();}
    vector<Z*> A[2];long h[2][256];int mn[2];
    for(int sd=0;sd<2;sd++){memset(T.C[sd].data(),0,1<<24);for(auto&p:kv){Z*a=get(sd,p.first);A[sd].push_back(a);const __mmask64*m=(__mmask64*)a;Z W=_mm512_set1_epi8(p.second);Z*q=(Z*)T.C[sd].data();for(int x=0;x<1<<18;x++){Z y=_mm512_loadu_si512(q+x);_mm512_storeu_si512(q+x,_mm512_mask_add_epi8(y,m[x],y,W));}}
      memset(h[sd],0,sizeof h[sd]);for(uint8_t x:T.C[sd])h[sd][x]++;for(mn[sd]=0;!h[sd][mn[sd]];mn[sd]++);}
    double pairs=0,cum=0;{int j=0;for(int i=WT;i>=0;i--){while(j<=WT-i&&j<=WT){cum+=h[1][j];j++;}pairs+=h[0][i]*cum;}}
    R.pairs=pairs;R.t[2]+=now()-t0;t0=now();
    // enrich samples with lowest
    auto enrich=[&](int want){for(int sd=0;sd<2;sd++){int th=mn[sd];long q=0;for(int i=0;;i++){q+=h[sd][i];if(q>=2000||i>=WT){th=i;break;}}vector<int> lo;for(int x=0;x<1<<24;x++)if(T.C[sd][x]<=th)lo.push_back(x2a(x));shuffle(lo.begin(),lo.end(),T.g);vector<int> ad;for(int x:lo){bool ok=true;for(int y:ad)if(__builtin_popcount(x^y)<3){ok=false;break;}if(ok)ad.push_back(x);if((int)ad.size()>=want)break;}
        for(int x:ad){if((int)smp[sd].size()>=MAXS){int k=T.g()%smp[sd].size();smp[sd][k]=x;T.F(x,rr[sd],F[sd][k]);}else{smp[sd].push_back(x);BS b;T.F(x,rr[sd],b);F[sd].push_back(b);}}}};
    if(pairs>PLIM&&R.iters<12){enrich(100);R.t[0]+=now()-t0;continue;}
    // pair check
    int nk=kv.size(),nw=(nk+63)/64;
    vector<int> id[2];vector<uint64_t> V[2];vector<int> st[2];
    for(int sd=0;sd<2;sd++){int lim=WT-mn[1-sd];long tot=0;vector<long> off(257,0);for(int i=0;i<=lim;i++){off[i]=tot;tot+=h[sd][i];}st[sd].assign(WT+2,tot);for(int i=0;i<=lim;i++)st[sd][i]=off[i];
      id[sd].resize(tot);vector<int> ord;ord.reserve(tot);vector<int> plc;plc.reserve(tot);const uint8_t*C=T.C[sd].data();Z L=_mm512_set1_epi8(lim);
      for(int x=0;x<1<<24;x+=64){uint64_t m=_mm512_cmple_epu8_mask(_mm512_loadu_si512(C+x),L);while(m){int y=x+__builtin_ctzll(m);m&=m-1;int p=off[C[y]]++;id[sd][p]=y;ord.push_back(y);plc.push_back(p);}}
      V[sd].assign((size_t)tot*nw,0);for(int k=0;k<nk;k++){const uint64_t*a=(uint64_t*)A[sd][k];uint64_t*v=V[sd].data()+(size_t)(k>>6)*tot;int s=k&63;for(size_t i=0;i<ord.size();i++)v[plc[i]]|=(a[ord[i]>>6]>>(ord[i]&63)&1)<<s;}}
    vector<pair<int,int>> unc;size_t nA=id[0].size(),nB=id[1].size();
    for(int i=mn[0];i<=WT-mn[1];i++){size_t e=st[1][min(WT+1,WT-i+1)];if(!e)continue;size_t a1=i+1<=WT+1?st[0][i+1]:nA;
      for(size_t a=st[0][i];a<a1;a++){Z x=_mm512_set1_epi64(V[0][a]);const uint64_t*v=V[1].data();
        for(size_t b=0;b<e;b+=8){__mmask8 m=_mm512_testn_epi64_mask(x,_mm512_loadu_si512(v+b));if(__builtin_expect(m,0)){if(b+8>e)m&=(1<<(e-b))-1;while(m){size_t j=b+__builtin_ctz(m);m&=m-1;bool ok=false;for(int q=1;q<nw;q++)if(V[0][q*nA+a]&V[1][q*nB+j]){ok=true;break;}if(!ok)unc.push_back({x2a(id[0][a]),x2a(id[1][j])});}}}
        if(unc.size()>3000000)break;}
      if(unc.size()>3000000)break;}
    R.unc=unc.size();R.t[3]+=now()-t0;t0=now();
    if(unc.size()>3000000){enrich(40);for(int z=0;z<60;z++){auto&q=unc[(((uint64_t)T.g())%unc.size())];for(int sd=0;sd<2;sd++){int x=sd?q.second:q.first;if(find(smp[sd].begin(),smp[sd].end(),x)!=smp[sd].end())continue;if((int)smp[sd].size()>=MAXS){int k=T.g()%smp[sd].size();smp[sd][k]=x;T.F(x,rr[sd],F[sd][k]);}else{smp[sd].push_back(x);BS b;T.F(x,rr[sd],b);F[sd].push_back(b);}}}if(R.iters>60){fprintf(stderr,"giveup %02x %02x mn %d %d pairs %g smp %zu %zu K %zu\n",r4,r5,mn[0],mn[1],pairs,smp[0].size(),smp[1].size(),kv.size());R.K.clear();break;}continue;}
    // greedy repair
    while(unc.size()){
      vector<pair<int,int>> s;for(int i=0;i<60&&i<(int)unc.size();i++)s.push_back(unc.size()<=60?unc[i]:unc[T.g()%unc.size()]);
      vector<uint16_t> ct(N,0);map<int,BS> ca,cb;
      for(auto&p:s){if(!ca.count(p.first))T.F(p.first,r4,ca[p.first]);if(!cb.count(p.second)){BS b;T.F(p.second,r5,b);BS f(N/64,0);for(int x=0;x<N/64;x++){uint64_t m=b[x];while(m){int y=flip(x*64+__builtin_ctzll(m));m&=m-1;f[y>>6]|=1ull<<(y&63);}}cb[p.second]=f;}
        auto&a=ca[p.first];auto&b=cb[p.second];bool any=false;for(int x=0;x<N/64;x++){uint64_t m=a[x]&b[x];if(m)any=true;while(m){ct[x*64+__builtin_ctzll(m)]++;m&=m-1;}}
        if(!any){R.orphan=true;R.oa=p.first;R.ob=p.second;R.K=kv;for(auto&q:cB)T.freeA.push_back(q.second);return R;}}
      int b=max_element(ct.begin(),ct.end())-ct.begin();kv.push_back({b,0});R.added++;
      const uint64_t*a=(uint64_t*)get(0,b),*bb=(uint64_t*)get(1,b);size_t o=0;for(auto&p:unc){int xa=a2x(p.first),xb=a2x(p.second);if(!((a[xa>>6]>>(xa&63)&1)&&(bb[xb>>6]>>(xb&63)&1)))unc[o++]=p;}
      unc.resize(o);
      // sampled pairs truly hit by some state of kv (full predecessor sets) are done
      {map<pair<int,int>,bool> okp;for(auto&p:s){auto&a=ca[p.first];auto&f=cb[p.second];for(auto&k:kv)if((a[k.first>>6]>>(k.first&63)&1)&&(f[k.first>>6]>>(k.first&63)&1)){okp[p]=true;break;}}o=0;for(auto&p:unc)if(!okp.count(p))unc[o++]=p;unc.resize(o);}
    }
    enrich(15);
    R.K=kv;R.t[4]+=now()-t0;break;
  }
  {lock_guard<mutex> l(mu);H[r4]=smp[0];H[r5]=smp[1];vector<int> m0,m1;if(rev8(r4)!=r4&&H[rev8(r4)].size()<smp[0].size()){for(int x:smp[0])m0.push_back(rev24(x));H[rev8(r4)]=m0;}if(rev8(r5)!=r5&&H[rev8(r5)].size()<smp[1].size()){for(int x:smp[1])m1.push_back(rev24(x));H[rev8(r5)]=m1;}}
  s4=smp[0];f4.swap(F[0]);
  for(auto&q:cB)T.freeA.push_back(q.second);
  return R;
}
static void saveH(){lock_guard<mutex> l(mu);FILE*f=fopen("hard.tmp","wb");for(int r=0;r<256;r++){int n=H[r].size();fwrite(&n,4,1,f);fwrite(H[r].data(),4,n,f);}fclose(f);rename("hard.tmp","hard.bin");}
int main(int ac,char**av){ // prod outfile seedfile maxsec nthreads limit order
  const char*of=av[1];double maxs=atof(av[2]);int nt=atoi(av[3]);long lim=atol(av[4]);int rnd=atoi(av[5]);if(ac>6)CAP3=atoi(av[6]);if(ac>7)PLIM=atof(av[7]);if(ac>8)MAXS=atoi(av[8]);if(ac>9)WT=atoi(av[9]);if(ac>10)ETA=atof(av[10]);if(ac>11)BON=atof(av[11]);if(ac>12)R0=strtol(av[12],0,16);
  double T0=now();initCore();initTab();pos0.resize(N);for(int j=0;j<10;j++)if(layU[4][j]!=j||layV[4][j]!=10+j){puts("layout");return 1;}
  vector<char> done(65536,0);if(FILE*f=fopen(of,"r")){static char buf[1<<16];while(fgets(buf,sizeof buf,f)){int a,b;if(sscanf(buf,"%x %x",&a,&b)==2&&strchr(buf,'\n'))done[a<<8|b]=1;}fclose(f);}
  if(FILE*f=fopen("hard.bin","rb")){int n;for(int r=0;r<256;r++){if(fread(&n,4,1,f)!=1)break;H[r].resize(n);if(fread(H[r].data(),4,n,f)!=(size_t)n)break;}fclose(f);}
  vector<vector<int>> tasks;long left=0,tot=0;for(int a=0;a<256;a++){vector<int> t;for(int b=0;b<256;b++){int m=a<<8|b,c=min({m,b<<8|a,rev8(a)<<8|rev8(b),rev8(b)<<8|rev8(a)});if(c==m){tot++;if(!done[m])t.push_back(m),left++;}}if(t.size())tasks.push_back(t);}
  printf("init %.1f total %ld left %ld\n",now()-T0,tot,left);fflush(stdout);
  if(R0){vector<vector<int>> t2;for(auto&t:tasks)if((t[0]>>8)>=R0)t2.push_back(t);tasks=t2;}if(rnd){mt19937 g(rnd);vector<int> all;for(auto&t:tasks)for(int m:t)all.push_back(m);shuffle(all.begin(),all.end(),g);tasks.clear();for(int m:all)tasks.push_back({m});}
  FILE*fo=fopen(of,"a");FILE*fl=fopen("prod.log","a");long cnt=0;double sp=0;double mx=0;
  #pragma omp parallel num_threads(nt)
  {Th T(omp_get_thread_num()*77+(int)time(0));
   #pragma omp for schedule(dynamic,1)
   for(size_t i=0;i<tasks.size();i++){map<int,Z*> cA;vector<int> s4;vector<BS> f4;
     for(int m:tasks[i]){if(now()-T0>maxs||cnt>=lim)break;double t=now();if(cA.size()>200){for(auto&q:cA)T.freeA.push_back(q.second);cA.clear();}
      Res R=solve(T,m>>8,m&255,cA,s4,f4);
      #pragma omp critical
      {cnt++;if(cnt%100==0)saveH();sp+=R.pairs;mx=max(mx,R.pairs);if(R.orphan){FILE*g=fopen("ORPHAN.txt","a");fprintf(g,"%06x %02x %02x %06x\n",R.oa,m>>8,m&255,R.ob);fclose(g);printf("ORPHAN %06x %02x %02x %06x\n",R.oa,m>>8,m&255,R.ob);}
       else if(R.K.empty()){} else{fprintf(fo,"%02x %02x %zu",m>>8,m&255,R.K.size());for(auto&p:R.K)fprintf(fo," %05x:%d",p.first,p.second);fprintf(fo,"\n");fflush(fo);}
       fprintf(fl,"%02x %02x K %zu it %d pairs %.3g unc %ld added %d t %.2f [F %.2f sel %.2f scan %.2f pair %.2f fix %.2f] build %.2f n %d\n",m>>8,m&255,R.K.size(),R.iters,R.pairs,R.unc,R.added,now()-t,R.t[0],R.t[1],R.t[2],R.t[3],R.t[4],R.tb,R.nb);fflush(fl);}
     }
     for(auto&q:cA)T.freeA.push_back(q.second);}
  }
  saveH();
#if 0
  FILE*f=fopen("hard.tmp","wb");for(int r=0;r<256;r++){int n=H[r].size();fwrite(&n,4,1,f);fwrite(H[r].data(),4,n,f);}fclose(f);
#endif
  printf("done %ld in %.1f s, avg pairs %.3g max %.3g\n",cnt,now()-T0,sp/cnt,mx);
}
