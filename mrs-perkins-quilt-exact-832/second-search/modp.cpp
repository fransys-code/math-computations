// modp.cpp - second calcul de S(k), entierement en arithmetique modulaire (aucun nombre a virgule).
// Pour chaque graphe G 3-connexe et chaque affectation de formes aux aretes, M = B^T L^-1 B (mod p) donne d'un coup
// toutes les aretes unite p comme poles possibles : le reste du reseau vaut rho <=> M[p][p] = rho/(1+rho).
// Une egalite entre rationnels reste vraie mod p : une solution ne peut pas etre perdue. Si un denominateur s'annule mod p,
// la branche est refaite avec un autre nombre premier. Toute solution retenue est verifiee en entiers.
#include <bits/stdc++.h>
#include <immintrin.h>
#include <omp.h>
using namespace std; typedef uint32_t u32; typedef uint64_t u64; typedef uint8_t u8; typedef long long ll; typedef __m512i V;
#define AI static inline __attribute__((always_inline))
static int B=832,TH=8; static string D,GD;
static const int NQ=4,MJ=26,ME=26; static u32 PR[NQ]={1073741827u,1073741831u,1073741833u,1073741839u};
struct F{ u32 p,ni,one,r2; void init(u32 q){ p=q; u32 x=1; for(int i=0;i<6;i++) x*=2-q*x; ni=-x; one=(u32)((1ull<<32)%q); r2=(u32)((u64)one*one%q); }
  u32 mul(u32 a,u32 b)const{ u64 t=(u64)a*b; u32 m=(u32)t*ni; u32 r=(t+(u64)m*p)>>32; return r>=p?r-p:r; }
  u32 add(u32 a,u32 b)const{ u32 r=a+b; return r>=p?r-p:r; } u32 sub(u32 a,u32 b)const{ return a>=b?a-b:a+p-b; }
  u32 in(ll x)const{ x%=(ll)p; if(x<0)x+=p; return mul((u32)x,r2); }
  u32 inv(u32 a)const{ u32 r=one,e=p-2; for(;e;e>>=1){ if(e&1) r=mul(r,a); a=mul(a,a);} return r; } };
static F fp[NQ];
struct VF{ V p,ni,one; u32 e; VF(const F&f):p(_mm512_set1_epi32(f.p)),ni(_mm512_set1_epi32(f.ni)),one(_mm512_set1_epi32(f.one)),e(f.p-2){}
  AI V red(V r,V p){ return _mm512_min_epu32(r,_mm512_sub_epi32(r,p)); }
  inline __attribute__((always_inline)) V mul(V a,V b)const{ V e0=_mm512_mul_epu32(a,b),o0=_mm512_mul_epu32(_mm512_srli_epi64(a,32),_mm512_srli_epi64(b,32));
    V e1=_mm512_add_epi64(e0,_mm512_mul_epu32(_mm512_mul_epu32(e0,ni),p)),o1=_mm512_add_epi64(o0,_mm512_mul_epu32(_mm512_mul_epu32(o0,ni),p));
    return red(_mm512_mask_blend_epi32(0xAAAA,_mm512_srli_epi64(e1,32),o1),p); }
  inline __attribute__((always_inline)) V add(V a,V b)const{ return red(_mm512_add_epi32(a,b),p); }
  inline __attribute__((always_inline)) V sub(V a,V b)const{ V r=_mm512_sub_epi32(a,b); return _mm512_min_epu32(r,_mm512_add_epi32(r,p)); }
  V inv(V a)const{ V r=one; for(u32 x=e;x;x>>=1){ if(x&1) r=mul(r,a); a=mul(a,a);} return r; } };
// ---- formes ----
struct Sh{ short w,h; }; static vector<Sh> P[MJ]; static vector<u8> pres[MJ]; static set<pair<int,int>> compl_[MJ]; static bool full_[MJ];
struct AV{ u32*p=nullptr; size_t n=0; void alloc(size_t m){ free(p); n=m; p=(u32*)aligned_alloc(64,(m*4/64+2)*64); memset(p,0,(m*4/64+2)*64);} };
static AV dl[NQ][MJ];                                   // c-1 = w/h - 1
static vector<u32> ivn[NQ];                             // inverses de 1..2B
// table residu -> (a,b), sans perte : filtre par bits puis adresse ouverte
struct RT{ vector<u32> bits; u32 bm=0,hm=0; vector<u32> k; vector<Sh> v; size_t cnt=0;
  void init(size_t n){ size_t b=1024; while(b<n*24&&b<(1u<<23)) b*=2; bits.assign(b/32+1,0); bm=b-1; size_t h=16; while(h<n*3) h*=2; hm=h-1; k.assign(h,~0u); v.resize(h); }
  void put(u32 r,int a,int b){ bits[(r&bm)>>5]|=1u<<(r&31); u32 i=(r*2654435761u>>7)&hm; while(k[i]!=~0u){ if(k[i]==r){ if(v[i].w!=a||v[i].h!=b){ fprintf(stderr,"collision de residus\n"); exit(9);} return; } i=(i+1)&hm; } k[i]=r; v[i]={(short)a,(short)b}; cnt++; }
  const Sh* get(u32 r)const{ if(!(bits[(r&bm)>>5]>>(r&31)&1)) return nullptr; u32 i=(r*2654435761u>>7)&hm; while(k[i]!=~0u){ if(k[i]==r) return &v[i]; i=(i+1)&hm; } return nullptr; }
  AI __mmask16 test(const RT&t,V r,__mmask16 m){ V ix=_mm512_srli_epi32(_mm512_and_si512(r,_mm512_set1_epi32(t.bm)),5); V g=_mm512_mask_i32gather_epi32(_mm512_setzero_si512(),m,ix,t.bits.data(),4);
    return _mm512_mask_test_epi32_mask(m,g,_mm512_sllv_epi32(_mm512_set1_epi32(1),_mm512_and_si512(r,_mm512_set1_epi32(31)))); } };
static RT frac[NQ];                                     // a/b, 1<=a<=b<=B
static RT rat[NQ];                                      // h/(w+h) -> (w,h) reduits, w,h<=B
static RT rs[NQ][MJ];                                   // w/h -> (w,h) reduits, pour P[j]
static vector<u32> cl[NQ][MJ];                          // petites listes de (c-1) pour j<=3
static int red2(int&a,int&b){ int g=__gcd(a,b); a/=g; b/=g; return g; }
static void fields(){ for(int q=0;q<NQ;q++){ F&f=fp[q]; f.init(PR[q]); ivn[q].assign(2*B+1,0); for(int i=1;i<=2*B;i++) ivn[q][i]=f.inv(f.in(i));
    frac[q].init(B*(size_t)B/3); rat[q].init(B*(size_t)B*2/3);
    for(int b=1;b<=B;b++) for(int a=1;a<=B;a++) if(__gcd(a,b)==1){ if(a<=b) frac[q].put(f.mul(f.in(a),ivn[q][b]),a,b); rat[q].put(f.mul(f.in(b),ivn[q][a+b]),a,b); } } }
static void setP(int j,const vector<Sh>&v,bool full,const set<pair<int,int>>&c){ P[j]=v; full_[j]=full; compl_[j]=c; sort(P[j].begin(),P[j].end(),[](Sh a,Sh b){ return a.w!=b.w?a.w<b.w:a.h<b.h; });
  pres[j].assign((B+1)*(B+1),0); for(auto s:P[j]) pres[j][s.w*(B+1)+s.h]=1;
  #pragma omp parallel for num_threads(NQ)
  for(int q=0;q<NQ;q++){ F&f=fp[q]; dl[q][j].alloc(P[j].size()); rs[q][j].init(P[j].size()); size_t i=0; cl[q][j].clear();
    for(auto s:P[j]){ u32 c=f.mul(f.in(s.w),ivn[q][s.h]); dl[q][j].p[i++]=f.sub(c,f.one); int a=s.w,b=s.h; red2(a,b); rs[q][j].put(c,a,b); }
    if(j<=3) for(auto s:P[j]) cl[q][j].push_back(f.sub(f.mul(f.in(s.w),ivn[q][s.h]),f.one)); } }
// ---- reseau ----
struct As{ int m; u8 a[ME],b[ME]; u8 j[ME]; short w[ME],h[ME]; u32 unit; int n; };  // unit : aretes unite
template<int N> struct alignas(64) St{ u32 M[ME][16*N]; u32 d[16*N]; };
struct Cnt{ ll nodes=0,leaves=0,hits=0,ver=0,refait=0,nul=0; };
static thread_local Cnt ct;
static vector<atomic<u8>> seen; // cotes (mode carre) ou formes w*(B+1)+h
static mutex mx; static vector<string> prov;
static bool GEN=false; static int KK; static vector<pair<int,int>> TA; // rapports cibles w/h
static vector<u32> tau[NQ];
template<int N> static bool build(int q,const As&A,St<N>&s){ const F&f=fp[q]; int n=A.n-1; u32 L[16][32]={{0}};
  for(int e=0;e<A.m;e++){ u32 c=f.mul(f.in(A.w[e]),ivn[q][A.h[e]]); int a=A.a[e],b=A.b[e]; if(a<n) L[a][a]=f.add(L[a][a],c); if(b<n) L[b][b]=f.add(L[b][b],c); if(a<n&&b<n){ L[a][b]=f.sub(L[a][b],c); L[b][a]=f.sub(L[b][a],c);} }
  for(int i=0;i<n;i++) L[i][16+i]=f.one; VF vf(f);
  for(int c=0;c<n;c++){ if(!L[c][c]) return false; V iv=_mm512_set1_epi32(f.inv(L[c][c])); V r0=vf.mul(_mm512_loadu_si512(L[c]),iv),r1=vf.mul(_mm512_loadu_si512(L[c]+16),iv); _mm512_storeu_si512(L[c],r0); _mm512_storeu_si512(L[c]+16,r1);
    for(int r=0;r<n;r++) if(r!=c&&L[r][c]){ V g=_mm512_set1_epi32(L[r][c]); _mm512_storeu_si512(L[r],vf.sub(_mm512_loadu_si512(L[r]),vf.mul(g,r0))); _mm512_storeu_si512(L[r]+16,vf.sub(_mm512_loadu_si512(L[r]+16),vf.mul(g,r1))); } }
  memset(&s,0,sizeof s); auto X=[&](int i,int k){ return i<n&&k<n?L[i][16+k]:0u; };
  for(int e=0;e<A.m;e++) for(int g=0;g<A.m;g++) s.M[e][g]=f.sub(f.add(X(A.a[e],A.a[g]),X(A.b[e],A.b[g])),f.add(X(A.a[e],A.b[g]),X(A.b[e],A.a[g])));
  for(int e=0;e<A.m;e++) s.d[e]=s.M[e][e]; return true; }
template<int N> AI void upd(const VF&vf,const St<N>&s,St<N>&t,int e,u32 fa,u32 rows){ V re[N],g[N],ff=_mm512_set1_epi32(fa); alignas(64) u32 ga[16*N];
  for(int v=0;v<N;v++){ re[v]=_mm512_load_si512(s.M[e]+16*v); g[v]=vf.mul(re[v],ff); _mm512_store_si512(ga+16*v,g[v]); _mm512_store_si512(t.d+16*v,vf.sub(_mm512_load_si512(s.d+16*v),vf.mul(g[v],re[v]))); }
  for(u32 r=rows;r;r&=r-1){ int i=__builtin_ctz(r); V x=_mm512_set1_epi32(ga[i]); for(int v=0;v<N;v++) _mm512_store_si512(t.M[i]+16*v,vf.sub(_mm512_load_si512(s.M[i]+16*v),vf.mul(x,re[v]))); } }
// inversion en bloc de n residus (16 suites en parallele) ; les zeros donnent 0
static void binv(const VF&vf,u32*x,int n){ int k=(n+15)/16; static thread_local vector<V> pre; if((int)pre.size()<k+1) pre.resize(k+1); 
  for(int i=n;i<16*k;i++) x[i]=1; V a=vf.one; for(int i=0;i<k;i++){ V y=_mm512_load_si512(x+16*i); __mmask16 z=_mm512_testn_epi32_mask(y,y); y=_mm512_mask_mov_epi32(y,z,vf.one); pre[i]=a; a=vf.mul(a,y); }
  a=vf.inv(a); for(int i=k-1;i>=0;i--){ V y=_mm512_load_si512(x+16*i); __mmask16 z=_mm512_testn_epi32_mask(y,y); V y1=_mm512_mask_mov_epi32(y,z,vf.one); _mm512_store_si512(x+16*i,_mm512_maskz_mov_epi32(~z,vf.mul(a,pre[i]))); a=vf.mul(a,y1); } }
// ---- solution trouvee : formes completes A, pole p, tensions vv[f] = M[p][f] ; rapport w/h = (rw,rh) reduit
static void finish(int q,const As&A,int p,const u32*vv,int rw,int rh){ ct.hits++; const F&f=fp[q]; u32 sc=f.mul(f.in(rw+rh),ivn[q][rw]); int lam=1; int na[ME],de[ME];
  for(int e=0;e<A.m;e++) if(e!=p){ u32 y=f.mul(f.mul(vv[e],sc),ivn[q][A.h[e]]); if(!y) return; int sg=1; const Sh*r=frac[q].get(y); if(!r){ r=frac[q].get(f.p-y); sg=-1; } if(!r) return;
    na[e]=sg*r->w; de[e]=r->h; lam=lam/__gcd(lam,(int)r->h)*r->h; if(lam>B) return; }
  if((ll)lam*rh%rw) return; int H=(ll)lam*rh/rw; if(H>B) return; int key=GEN?lam*(B+1)+H:0; if(!GEN) key=lam*(B+1)+H;
  if(seen[key].load(memory_order_relaxed)) return;
  // controle entier : potentiels, loi des noeuds, pgcd
  ct.ver++; ll t[ME],pot[16],bal[16]={0}; bool kn[16]={0}; int g=0; for(int e=0;e<A.m;e++) if(e!=p){ t[e]=(ll)na[e]*(lam/de[e]); g=__gcd(g,(int)llabs(t[e])); }
  if(g!=1) return; pot[A.b[p]]=0; kn[A.b[p]]=true; for(bool c=true;c;){ c=false; for(int e=0;e<A.m;e++) if(e!=p){ int a=A.a[e],b=A.b[e]; ll d=t[e]*A.h[e]; if(kn[a]&&!kn[b]){pot[b]=pot[a]-d;kn[b]=c=true;} else if(kn[b]&&!kn[a]){pot[a]=pot[b]+d;kn[a]=c=true;} } }
  for(int e=0;e<A.m;e++) if(e!=p){ int a=A.a[e],b=A.b[e]; if(!kn[a]||!kn[b]||pot[a]-pot[b]!=t[e]*A.h[e]) return; bal[a]+=t[e]*A.w[e]; bal[b]-=t[e]*A.w[e]; }
  for(int v=0;v<A.n;v++) if(bal[v]!=(v==A.a[p]?lam:v==A.b[p]?-lam:0)) return; if(pot[A.a[p]]!=H) return;
  if(seen[key].exchange(1)) return; if(GEN) seen[H*(B+1)+lam]=1;
  else { string s=to_string(lam)+" "+to_string(H)+" R "+to_string(A.n)+" "+to_string(A.a[p])+" "+to_string(A.b[p])+" |"; for(int e=0;e<A.m;e++) if(e!=p) s+=" "+to_string(A.a[e])+","+to_string(A.b[e])+","+to_string(A.j[e])+","+to_string(A.w[e])+","+to_string(A.h[e]); lock_guard<mutex> l(mx); prov.push_back(s); } }
AI void put(As&A,int e,int j,Sh s){ A.j[e]=j; A.w[e]=s.w; A.h[e]=s.h; if(j==1) A.unit|=1u<<e; else A.unit&=~(1u<<e); }
// e recoit la forme s (c-1 = de) dans l'etat st ; pole p
template<int N> static void close(int q,As&A,const St<N>&st,int e,int j,Sh s,int p,int rw,int rh){ const F&f=fp[q]; u32 c1=f.sub(f.mul(f.in(s.w),ivn[q][s.h]),f.one); u32 den=f.add(f.one,f.mul(c1,st.M[e][e])); put(A,e,j,s);
  if(den){ u32 g=f.mul(f.mul(c1,f.inv(den)),st.M[e][p]),vv[ME]; for(int i=0;i<A.m;i++) vv[i]=f.sub(st.M[p][i],f.mul(g,st.M[e][i])); finish(q,A,p,vv,rw,rh); }
  else { ct.refait++; int k=q+1; St<N> t; while(k<NQ&&!build<N>(k,A,t)) k++; if(k==NQ){ fprintf(stderr,"tous les premiers echouent\n"); exit(8);} finish(k,A,p,t.M[p],rw,rh); }
  put(A,e,1,{1,1}); }
// cas ambigu A=D=0 : on refait avec les autres premiers
template<int N> static void ambig(int q,As&A,int e,int js,int p,int ti){ ct.nul++; int bad=0; for(int k=0;k<NQ;k++) if(k!=q){ St<N> t; if(!build<N>(k,A,t)){bad++;continue;} const F&f=fp[k]; u32 a=f.sub(t.d[p],tau[k][ti]),T=t.M[p][e],d=f.sub(f.mul(T,T),f.mul(a,t.d[e]));
    if(!d){ if(a) return; continue; } const Sh*r=rs[k][js].get(f.add(f.one,f.mul(a,f.inv(d)))); if(!r) return;
    for(int z=1;z*max(r->w,r->h)<=B;z++) if(pres[js][z*r->w*(B+1)+z*r->h]) close<N>(k,A,t,e,js,{(short)(z*r->w),(short)(z*r->h)},p,TA[ti].first,TA[ti].second); return; }
  if(bad){ fprintf(stderr,"ambigu non resolu\n"); exit(8);} } // nul modulo trois autres premiers : vrai zero, aucun courant dans e
template<int N> static void sqNode(int q,As&A,const St<N>&st,int left,u32 emask){ ct.nodes++; const F&f=fp[q]; const VF vf(f); int js=1+left;
  if(js==1){ for(size_t ti=0;ti<TA.size();ti++){ V ta=_mm512_set1_epi32(tau[q][ti]); u32 h=0; for(int v=0;v<N;v++) h|=(u32)_mm512_cmpeq_epi32_mask(ta,_mm512_load_si512(st.d+16*v))<<(16*v); h&=A.unit; for(;h;h&=h-1){ int p=__builtin_ctz(h); finish(q,A,p,st.M[p],TA[ti].first,TA[ti].second); } } return; }
  emask&=A.unit; if(!emask) return; const RT&R=rs[q][js]; const V one=vf.one;
  for(size_t ti=0;ti<TA.size();ti++){ V a[N]; for(int v=0;v<N;v++) a[v]=vf.sub(_mm512_load_si512(st.d+16*v),_mm512_set1_epi32(tau[q][ti]));
    V Dn[ME*N],pr[ME*N]; V acc=one; int k=0; u32 hit[ME]; int es[ME],ne=0;
    for(u32 x=emask;x;x&=x-1){ int e=__builtin_ctz(x); u32 um=A.unit&~(1u<<e),am=0,h=0; V re=_mm512_set1_epi32(st.d[e]); es[ne]=e;
      for(int v=0;v<N;v++){ V T=_mm512_load_si512(st.M[e]+16*v); V d=vf.sub(vf.mul(T,T),vf.mul(a[v],re)); __mmask16 mk=um>>(16*v),z=_mm512_mask_testn_epi32_mask(mk,d,d); am|=(u32)_mm512_mask_testn_epi32_mask(z,a[v],a[v])<<(16*v);
        if(js<=3){ __mmask16 y=0; for(u32 c:cl[q][js]) y|=_mm512_mask_cmpeq_epi32_mask(mk&~z,vf.mul(_mm512_set1_epi32(c),d),a[v]); h|=(u32)y<<(16*v); }
        else { d=_mm512_mask_mov_epi32(one,mk&~z,d); Dn[k]=d; pr[k++]=acc; acc=vf.mul(acc,d); h|=(u32)(__mmask16)(mk&~z)<<(16*v); } }
      hit[ne++]=h; for(;am;am&=am-1) ambig<N>(q,A,e,js,__builtin_ctz(am),ti); }
    if(js>3){ acc=vf.inv(acc); for(int i=ne-1;i>=0;i--){ u32 h=0; for(int v=N-1;v>=0;v--){ --k; V iv=vf.mul(acc,pr[k]); acc=vf.mul(acc,Dn[k]); __mmask16 mk=hit[i]>>(16*v); if(mk) h|=(u32)RT::test(R,vf.add(one,vf.mul(a[v],iv)),mk)<<(16*v); } hit[i]=h; } }
    for(int i=0;i<ne;i++) for(u32 h=hit[i];h;h&=h-1){ int p=__builtin_ctz(h),e=es[i]; u32 aa=f.sub(st.d[p],tau[q][ti]),T=st.M[e][p],d=f.sub(f.mul(T,T),f.mul(aa,st.d[e])); const Sh*r=R.get(f.add(f.one,f.mul(aa,f.inv(d)))); if(!r) continue;
      for(int z=1;z*max(r->w,r->h)<=B;z++) if(pres[js][z*r->w*(B+1)+z*r->h]) close<N>(q,A,st,e,js,{(short)(z*r->w),(short)(z*r->h)},p,TA[ti].first,TA[ti].second); } } }
// feuille de la generation : e parcourt P[j], tous les poles unite a la fois
template<int N> static void genHits(int q,As&A,const u32*d,const St<N>*full,const St<N>*st,int e,int j,Sh s,u32 h){ for(;h;h&=h-1){ int p=__builtin_ctz(h); const Sh*r=rat[q].get(d[p]); if(!r) continue;
    bool all=true; for(int z=1;z*max(r->w,r->h)<=B&&all;z++) all=seen[z*r->w*(B+1)+z*r->h].load(memory_order_relaxed); if(all) continue;
    if(full) finish(q,A,p,full->M[p],r->w,r->h); else close<N>(q,A,*st,e,j,s,p,r->w,r->h); } }
template<int N> static void leafs(int q,As&A,const St<N>&st,int e,int j,size_t a,size_t b,const u32*fs){ const VF vf(fp[q]); u32 um=A.unit&~(1u<<e); V d[N],t2[N]; for(int v=0;v<N;v++){ V T=_mm512_load_si512(st.M[e]+16*v); t2[v]=vf.mul(T,T); d[v]=_mm512_load_si512(st.d+16*v); }
  ct.leaves+=b-a; for(size_t i=a;i<b;i++){ u32 fv=fs[i-a]; if(!fv&&dl[q][j].p[i]){ put(A,e,j,P[j][i]); ct.refait++; int k=q+1; St<N> t; while(k<NQ&&!build<N>(k,A,t)) k++; if(k==NQ) exit(8); genHits<N>(k,A,t.d,&t,nullptr,0,0,{0,0},A.unit); put(A,e,1,{1,1}); continue; }
    V ff=_mm512_set1_epi32(fv); u32 h=0; V r[N]; for(int v=0;v<N;v++){ r[v]=vf.sub(d[v],vf.mul(ff,t2[v])); __mmask16 mk=um>>(16*v); if(mk) h|=(u32)RT::test(rat[q],r[v],mk)<<(16*v); }
    if(h){ alignas(64) u32 dd[16*N]; for(int v=0;v<N;v++) _mm512_store_si512(dd+16*v,r[v]); genHits<N>(q,A,dd,nullptr,&st,e,j,P[j][i],h); } } }
// f = (c-1)/(1+(c-1)R) pour les formes a..b de P[j] ; 0 si le denominateur est nul mod p
static void coef(int q,u32 R,int j,size_t a,size_t b,u32*out){ const VF vf(fp[q]); V r=_mm512_set1_epi32(R); int n=b-a; const u32*x=dl[q][j].p+a; for(int i=0;i<n;i+=16) _mm512_store_si512(out+i,vf.add(vf.one,vf.mul(r,_mm512_loadu_si512(x+i)))); binv(vf,out,n); for(int i=0;i<n;i+=16) _mm512_store_si512(out+i,vf.mul(_mm512_load_si512(out+i),_mm512_loadu_si512(x+i))); }
static const int CH=512;
template<int N> static void walk(int q,As&A,const St<N>&st,int from,int left,int mj,int im,bool self);
template<int N> static void branch(int q,As&A,const St<N>&st,int i,int je,size_t a,size_t b,int left,int mj,int im,const u32*pf=nullptr){ // left : reste apres affectation de i
  int nm=max(mj,je),ni=je>mj?i:im; alignas(64) u32 fs[CH+16]; if(GEN&&left>0&&i==A.m-1) return; const VF vf(fp[q]);
  for(size_t s=a;s<b;s+=CH){ size_t t=min(b,s+CH); const u32*fz=pf; if(!pf){ coef(q,st.d[i],je,s,t,fs); fz=fs; } if(GEN&&left==0){ leafs<N>(q,A,st,i,je,s,t,fz); continue; }
    for(size_t k=s;k<t;k++){ St<N> n; u32 fv=fz[k-s]; put(A,i,je,P[je][k]);
      if(!fv&&dl[q][je].p[k]){ ct.refait++; int z=q+1; while(z<NQ&&!build<N>(z,A,n)) z++; if(z==NQ){ fprintf(stderr,"tous les premiers echouent\n"); exit(8);} walk<N>(z,A,n,i+1,left,nm,ni,true); }
      else { upd<N>(vf,st,n,i,fv,A.unit); walk<N>(q,A,n,i+1,left,nm,ni,true); } }
    put(A,i,1,{1,1}); } }
template<int N> static void walk(int q,As&A,const St<N>&st,int from,int left,int mj,int im,bool self){
  if(!GEN&&self){ int js=1+left; u32 em=js>mj?~0u:js==mj?(1u<<im)-1:0; if(js>1||mj==1) sqNode<N>(q,A,st,left,em); }
  if(__builtin_popcount(A.unit)<2) return;
  // petites listes : une seule inversion pour toutes les branches
  int top=min(1+left,5); struct It{ short i,j; int o; }; It it[ME*4]; int c=0,o=0; alignas(64) u32 buf[ME*80]; const VF vf(fp[q]);
  auto lim=[&](int je){ return GEN||max(mj,je)<=1+left-(je-1); };
  for(int i=from;i<A.m;i++) for(int je=2;je<=top;je++) if(lim(je)&&!P[je].empty()&&!(GEN&&left-(je-1)>0&&i==A.m-1)){ int n=P[je].size(); V r=_mm512_set1_epi32(st.d[i]); for(int x=0;x<n;x+=16) _mm512_store_si512(buf+o+x,vf.add(vf.one,vf.mul(r,_mm512_load_si512(dl[q][je].p+x)))); it[c++]={(short)i,(short)je,o}; o+=(n+15)/16*16; }
  if(c){ binv(vf,buf,o); for(int x=0;x<c;x++){ int n=P[it[x].j].size(); for(int y=0;y<n;y+=16) _mm512_store_si512(buf+it[x].o+y,vf.mul(_mm512_load_si512(buf+it[x].o+y),_mm512_load_si512(dl[q][it[x].j].p+y))); }
    for(int x=0;x<c;x++) branch<N>(q,A,st,it[x].i,it[x].j,0,P[it[x].j].size(),left-(it[x].j-1),mj,im,buf+it[x].o); }
  for(int i=from;i<A.m;i++) for(int je=6;je<=1+left;je++) if(lim(je)) branch<N>(q,A,st,i,je,0,P[je].size(),left-(je-1),mj,im); }
struct Item{ int g,i,je; size_t a,b; };
template<int N> static void run(const u8*g,int m,int n,int k,const Item*it){ As A; A.m=m; A.n=n; A.unit=(m==32?0:(1u<<m))-1; for(int e=0;e<m;e++){ A.a[e]=g[2*e]; A.b[e]=g[2*e+1]; A.j[e]=1; A.w[e]=A.h[e]=1; }
  St<N> s; int q=0; while(q<NQ&&!build<N>(q,A,s)) q++; if(q==NQ) exit(8); if(q) ct.refait++; int left=k-(m-1);
  if(GEN&&left==0){ if(!it||it->i<0){ ct.leaves++; u32 h=0; for(int e=0;e<m;e++) if(rat[q].get(s.d[e])) h|=1u<<e; genHits<N>(q,A,s.d,&s,nullptr,0,0,{0,0},h); } return; }
  if(!it){ walk<N>(q,A,s,0,left,1,0,true); return; }
  if(it->i<0){ if(!GEN){ sqNode<N>(q,A,s,left,~0u); } return; }
  branch<N>(q,A,s,it->i,it->je,it->a,it->b,left-(it->je-1),1,0); }
static void graphs(int k,const string&tag){ for(int m=6;m<=k+1;m++) for(int n=4;2*n<=m+2;n++){ string fn=GD+"/g"+to_string(m)+"_"+to_string(n)+".bin"; FILE*fi=fopen(fn.c_str(),"rb"); if(!fi) continue; fseek(fi,0,SEEK_END); size_t ng=ftell(fi)/(2*m); rewind(fi);
    string pf=D+"/part/"+tag+"_"+to_string(m)+"_"+to_string(n)+".txt"; if(!GEN&&!access(pf.c_str(),F_OK)){ ifstream is(pf); string l; while(getline(is,l)){ int w,h; if(sscanf(l.c_str(),"%d %d",&w,&h)==2&&!seen[w*(B+1)+h].exchange(1)) prov.push_back(l); } fclose(fi); continue; }
    auto t0=chrono::steady_clock::now(); Cnt T; int left=k-(m-1); const size_t BL=1<<21; vector<u8> bf; size_t pv0=prov.size();
    for(size_t o=0;o<ng;o+=BL){ size_t c=min(BL,ng-o); bf.resize(c*2*m); if(fread(bf.data(),2*m,c,fi)!=c) exit(7); vector<Item> its; bool fin=ng<3000&&left>1;
      if(fin) for(size_t g=0;g<c;g++){ its.push_back({(int)g,-1,0,0,0}); for(int i=0;i<m;i++) for(int je=2;je<=1+left;je++){ int l2=left-(je-1); if(!GEN&&je>1+l2) break; size_t S=P[je].size(),st=l2==0?20000:je>=7?32:je>=5?64:512; for(size_t a=0;a<S;a+=st) its.push_back({(int)g,i,je,a,min(S,a+st)}); } }
      #pragma omp parallel num_threads(TH)
      { ct=Cnt(); 
        if(fin){
          #pragma omp for schedule(dynamic,4)
          for(size_t x=0;x<its.size();x++){ const u8*g=&bf[(size_t)its[x].g*2*m]; m<=16?run<1>(g,m,n,k,&its[x]):run<2>(g,m,n,k,&its[x]); }
        } else {
          #pragma omp for schedule(dynamic,16)
          for(size_t x=0;x<c;x++){ const u8*g=&bf[x*2*m]; m<=16?run<1>(g,m,n,k,nullptr):run<2>(g,m,n,k,nullptr); } }
        #pragma omp critical
        { T.nodes+=ct.nodes;T.leaves+=ct.leaves;T.hits+=ct.hits;T.ver+=ct.ver;T.refait+=ct.refait;T.nul+=ct.nul; } } }
    fclose(fi); double dt=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
    if(!GEN){ // solutions de cette classe, meme si deja vues avant : on n'enregistre que les nouvelles
      FILE*o=fopen((pf+".tmp").c_str(),"w"); for(size_t i=pv0;i<prov.size();i++) fprintf(o,"%s\n",prov[i].c_str()); fclose(o); rename((pf+".tmp").c_str(),pf.c_str()); }
    if(dt>0.5||m==k+1) fprintf(stderr,"%s m%d n%d : %zu graphes, noeuds=%lld feuilles=%lld solutions=%lld verifiees=%lld refaits=%lld nuls=%lld, %.1fs\n",tag.c_str(),m,n,ng,T.nodes,T.leaves,T.hits,T.ver,T.refait,T.nul,dt); } }
static int lcm_(int a,int b){ return a/__gcd(a,b)*b; }
static void saveP(int j){ string fn=D+"/P"+to_string(j)+".txt"; FILE*o=fopen((fn+".tmp").c_str(),"w"); fprintf(o,"%d",(int)full_[j]); for(auto&c:compl_[j]) fprintf(o," %d/%d",c.first,c.second); fprintf(o,"\n"); for(auto s:P[j]) fprintf(o,"%d %d\n",s.w,s.h); fclose(o); rename((fn+".tmp").c_str(),fn.c_str()); }
static bool loadP(int j){ ifstream is(D+"/P"+to_string(j)+".txt"); if(!is) return false; string l; getline(is,l); stringstream ss(l); int fu; ss>>fu; set<pair<int,int>> c; string t; while(ss>>t){ int a,b; sscanf(t.c_str(),"%d/%d",&a,&b); c.insert({a,b}); } vector<Sh> v; int a,b; while(is>>a>>b) v.push_back({(short)a,(short)b}); setP(j,v,fu,c); return true; }
static void clearSeen(){ vector<atomic<u8>> z((B+1)*(B+1)); for(auto&x:z) x=0; seen.swap(z); prov.clear(); }
static void gen(int j){ if(loadP(j)) return; auto t0=chrono::steady_clock::now(); GEN=true; KK=j; clearSeen(); if(j==1) seen[B+2]=1;
  for(int a=1;2*a<=j;a++){ int b=j-a;
    #pragma omp parallel for num_threads(TH) schedule(dynamic,64)
    for(size_t x=0;x<P[a].size();x++){ Sh s=P[a][x]; for(Sh t:P[b]){ int L=lcm_(s.w,t.w); if(L<=B){ int H=L/s.w*s.h+L/t.w*t.h; if(H<=B){ seen[L*(B+1)+H].store(1,memory_order_relaxed); seen[H*(B+1)+L].store(1,memory_order_relaxed); } } } } } // P est clos par transposition : le cas parallele est le transpose
  graphs(j,"P"+to_string(j)); vector<Sh> v; for(int w=1;w<=B;w++) for(int h=1;h<=B;h++) if(seen[w*(B+1)+h]) v.push_back({(short)w,(short)h}); setP(j,v,true,{}); saveP(j);
  int sq=0; for(auto s:v) sq+=s.w==s.h; fprintf(stderr,"P%d : %zu formes, %d carres, %.1fs\n",j,v.size(),sq,chrono::duration<double>(chrono::steady_clock::now()-t0).count()); }
// toutes les formes a k pieces de rapport w/h dans R (R clos par inverse) ; g : graphes a n<=f sommets + transposes
static vector<Sh> cible(int k,vector<pair<int,int>> R,const string&tag){ GEN=false; KK=k; clearSeen(); for(auto r:R) if(!count(R.begin(),R.end(),make_pair(r.second,r.first))) exit(6); TA=R; for(int q=0;q<NQ;q++){ tau[q].clear(); for(auto r:R) tau[q].push_back(fp[q].mul(fp[q].in(r.second),ivn[q][r.first+r.second])); }
  for(int a=1;2*a<=k;a++){ int b=k-a; for(Sh s:P[a]) for(auto r:R){ int h=r.second*s.w-r.first*s.h,w=r.first*s.w; if(h<=0) continue; red2(w,h); if(w>B||h>B) continue; // serie : h/w = r.h/r.w - s.h/s.w
      if(!full_[b]&&!compl_[b].count({w,h})){ fprintf(stderr,"P%d incomplet pour %d/%d (k=%d)\n",b,w,h,k); exit(5); }
      for(int z=1;z*max(w,h)<=B;z++) if(pres[b][z*w*(B+1)+z*h]){ int L=lcm_(s.w,z*w); ll H=(ll)L/s.w*s.h+(ll)L/(z*w)*z*h; if(L<=B&&H<=B&&!seen[L*(B+1)+H].exchange(1)){ prov.push_back(to_string(L)+" "+to_string(H)+" S "+to_string(a)+" "+to_string(s.w)+" "+to_string(s.h)+" "+to_string(b)+" "+to_string(z*w)+" "+to_string(z*h)); } } } }
  size_t sp=prov.size(); graphs(k,tag); fprintf(stderr,"%s : %zu formes dont %zu en serie\n",tag.c_str(),prov.size(),sp); set<pair<int,int>> z; for(auto&l:prov){ int w,h; sscanf(l.c_str(),"%d %d",&w,&h); z.insert({w,h}); z.insert({h,w}); } vector<Sh> v; for(auto&x:z) v.push_back({(short)x.first,(short)x.second}); return v; }
int main(int c,char**v){ int K=atoi(v[1]); TH=atoi(v[2]); B=atoi(v[3]); GD=v[4]; D=v[5]; if(c>6) for(int i=0;i<NQ;i++) PR[i]=atol(v[6+i]); if(system(("mkdir -p "+D+"/part").c_str())) return 1; fields(); int Fu=K-4;
  for(int j=1;j<=Fu;j++) gen(j); typedef vector<pair<int,int>> R;
  if(!loadP(K-3)){ R r={{1,1},{1,2},{2,1},{1,3},{3,1},{2,3},{3,2}}; auto w=cible(K-3,r,"T"+to_string(K-3)); setP(K-3,w,false,set<pair<int,int>>(r.begin(),r.end())); saveP(K-3); }
  if(!loadP(K-2)){ R r={{1,2},{2,1}}; auto w=cible(K-2,r,"T"+to_string(K-2)); setP(K-2,w,false,set<pair<int,int>>(r.begin(),r.end())); saveP(K-2); }
  for(int k=1;k<=K;k++){ string fn=D+"/S"+to_string(k)+".txt"; if(!access(fn.c_str(),F_OK)) continue; vector<Sh> w; if(k<=K-3) w=P[k]; else w=cible(k,{{1,1}},"S"+to_string(k)); FILE*o=fopen((fn+".tmp").c_str(),"w"); int n=0; for(auto s:w) if(s.w==s.h){ fprintf(o,"%d\n",s.w); n++; } fclose(o); rename((fn+".tmp").c_str(),fn.c_str());
    if(k>K-3){ ofstream q(D+"/preuves_S"+to_string(k)+".txt"); for(auto&l:prov) q<<l<<"\n"; } fprintf(stderr,"S(%d) : %d cotes\n",k,n); } }
