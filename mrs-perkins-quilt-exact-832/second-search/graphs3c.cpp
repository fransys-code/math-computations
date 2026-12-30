// graphs3c.cpp - graphes planaires 3-connexes simples a m aretes, SANS plantri.
// Theoreme de Tutte : tout graphe 3-connexe qui n'est pas une roue s'obtient d'un graphe 3-connexe a une arete de moins
// en ajoutant une arete, ou par l'operation duale (eclater un sommet). Plan : ajout = corde d'une face.
// On ne garde que n <= f (sommets <= faces) ; les autres sont les duaux.  Doublons : forme canonique complete (pas de hachage a perte).
#include <bits/stdc++.h>
#include <omp.h>
using namespace std; typedef uint8_t u8; typedef uint64_t u64;
static const int MD=56;
struct G{ int n,d; u8 org[MD], nx[MD]; };          // brins 2k et 2k+1 opposes ; nx = brin suivant autour de l'origine
static inline int fnx(const G&g,int a){ return g.nx[a^1]; } // brin suivant sur la face
typedef array<u64,5> Key;                             // 14 degres + 52 voisins sur 4 bits, soit 264 bits
struct KH{ size_t operator()(const Key&k)const{ u64 h=1469598103934665603ull; for(u64 x:k){ h^=x; h*=0x9E3779B97F4A7C15ull; h^=h>>29; } return h; } };
static void dual(const G&g,G&r){ r.d=g.d; r.n=0; u8 fc[MD]; memset(fc,255,sizeof fc);
  for(int a=0;a<g.d;a++) if(fc[a]==255){ int b=a; do{ fc[b]=r.n; b=fnx(g,b);}while(b!=a); r.n++; }
  for(int a=0;a<g.d;a++){ r.org[a]=fc[a]; r.nx[a]=fnx(g,a); } }
static Key canon(const G&g){
  u8 pv[MD],deg[32]={0}; for(int a=0;a<g.d;a++){ pv[g.nx[a]]=a; deg[g.org[a]]++; }
  int fl[MD]; { bool s[MD]={0}; for(int a=0;a<g.d;a++) if(!s[a]){ int b=a,c=0; do{c++;b=fnx(g,b);}while(b!=a); do{s[b]=1;fl[b]=c;b=fnx(g,b);}while(b!=a);} }
  // brins de depart : classe invariante la moins peuplee
  auto cls=[&](int a,int o){ int f1=fl[a],f2=fl[a^1]; if(o) swap(f1,f2); return ((deg[g.org[a]]*32+deg[g.org[a^1]])*32+f1)*32+f2; };
  int c[2*MD],q[2*MD]; int t=0; for(int o=0;o<2;o++) for(int a=0;a<g.d;a++) q[t]=c[t]=cls(a,o),t++;
  sort(q,q+t); int best=0,bc=1<<30; for(int i=0;i<t;){ int j=i; while(j<t&&q[j]==q[i]) j++; if(j-i<bc){bc=j-i;best=q[i];} i=j; }
  u8 cur[80],bst[80]; int L=g.d+g.n; bool have=false;
  for(int o=0;o<2;o++) for(int a0=0;a0<g.d;a0++) if(c[o*g.d+a0]==best){
    u8 lab[32]; memset(lab,255,sizeof lab); int st[32],k=0,p=0; lab[g.org[a0]]=0; st[k++]=a0; int cmp=have?0:-1; bool bad=false;
    for(int v=0;v<g.n&&!bad;v++){ int a=st[v],b=a; 
      auto put=[&](u8 x){ if(cmp==0){ if(x<bst[p]) cmp=-1; else if(x>bst[p]){ bad=true; return; } } cur[p++]=x; };
      put(deg[g.org[a]]); if(bad) break;
      do{ int w=g.org[b^1]; if(lab[w]==255){ lab[w]=k; st[k++]=b^1; } put(lab[w]); if(bad) break; b=o?pv[b]:g.nx[b]; }while(b!=a); }
    if(!bad&&cmp<0){ memcpy(bst,cur,L); have=true; } }
  Key K{}; for(int i=0;i<L;i++) K[i/16]|=(u64)bst[i]<<(4*(i%16)); return K; }
static void decode(const Key&K,int n,int m,G&g){ int p=0; auto get=[&]{ int x=(K[p/16]>>(4*(p%16)))&15; p++; return x; };
  g.n=n; g.d=2*m; vector<vector<int>> ad(n); for(int v=0;v<n;v++){ int d=get(); for(int i=0;i<d;i++) ad[v].push_back(get()); }
  int id[16][16],e=0; for(int v=0;v<n;v++) for(int w:ad[v]) if(v<w){ id[v][w]=e; id[w][v]=e+1; e+=2; }
  for(int v=0;v<n;v++) for(size_t i=0;i<ad[v].size();i++){ int a=id[v][ad[v][i]]; g.org[a]=v; g.nx[a]=id[v][ad[v][(i+1)%ad[v].size()]]; } }
static const int SH=1024; struct Set{ vector<unordered_set<Key,KH>> s; vector<omp_lock_t> l; Set():s(SH),l(SH){ for(auto&x:l) omp_init_lock(&x); }
  void add(const Key&k){ size_t h=(KH()(k)>>40)%SH; omp_set_lock(&l[h]); s[h].insert(k); omp_unset_lock(&l[h]); } size_t size(){ size_t t=0; for(auto&x:s) t+=x.size(); return t; } };
template<class F> static void ajouts(const G&g,F f){ bool s[MD]={0};
  for(int a=0;a<g.d;a++) if(!s[a]){ int fc[MD],k=0,b=a; do{ s[b]=1; fc[k++]=b; b=fnx(g,b);}while(b!=a);
    u8 pv[MD]; for(int x=0;x<g.d;x++) pv[g.nx[x]]=x;
    for(int i=0;i<k;i++) for(int j=i+2;j<k;j++){ if(i==0&&j==k-1) continue; G h=g; int x=g.d,y=x+1; h.d+=2;
      // corde entre les origines de fc[i] et fc[j], placee dans le coin de la face (juste avant fc[.])
      int A=fc[i],Bb=fc[j]; h.org[x]=g.org[A]; h.org[y]=g.org[Bb];
      h.nx[pv[A]]=x; h.nx[x]=A; h.nx[pv[Bb]]=y; h.nx[y]=Bb; f(h); } } }
int main(int c,char**v){ int M=atoi(v[1]); string D=v[2]; omp_set_num_threads(atoi(v[3]));
  static const long A[]={1,0,1,2,2,4,12,22,58,158,448,1342,4199,13384,43708,144810,485704,1645576,5623571,19358410,67078828};
  map<int,vector<Key>> cur; // n -> graphes a m aretes, f = m+2-n >= n
  for(int m=6;m<=M;m++){ map<int,Set> nw; for(int n=4;2*n<=m+2;n++) nw[n];
    if(m%2==0){ int k=m/2; G w; w.n=k+1; w.d=2*m; // roue : rayons 2i (centre->i), jante 2(k+i) (i->i+1)
      for(int i=0;i<k;i++){ int r=2*i,t=2*(k+i),u=2*(k+(i+k-1)%k)+1; w.org[r]=k; w.org[r+1]=i; w.org[t]=i; w.org[t+1]=(i+1)%k; w.nx[r]=2*((i+1)%k); w.nx[t]=r+1; w.nx[r+1]=u; w.nx[u]=t; }
      G x; dual(w,x); if(x.n!=k+1){ fprintf(stderr,"roue non plane\n"); return 2; } nw[k+1].add(canon(w)); nw[k+1].add(canon(x)); }
    for(auto&[n,V]:cur){ int f=m+1-n; bool toA=nw.count(n)&&f+1>=n, toS=nw.count(n+1)&&f>=n+1;
      Set*sa=toA?&nw[n]:nullptr,*ss=toS?&nw[n+1]:nullptr;
      #pragma omp parallel for schedule(dynamic,256)
      for(size_t i=0;i<V.size();i++){ G g; decode(V[i],n,m-1,g);
        if(sa) ajouts(g,[&](const G&h){ sa->add(canon(h)); if(f+1==n){ G y; dual(h,y); sa->add(canon(y)); } });
        if(ss){ G dg; dual(g,dg); ajouts(dg,[&](const G&h){ G y; dual(h,y); ss->add(canon(y)); if(f==n+1) ss->add(canon(h)); }); } } }
    cur.clear(); long tot=0; for(auto&[n,S]:nw){ auto&V=cur[n]; V.reserve(S.size()); for(auto&s:S.s){ for(auto&k:s) V.push_back(k); unordered_set<Key,KH>().swap(s); }
      int f=m+2-n; tot+=(n==f?1:2)*(long)V.size(); if(V.empty()) continue;
      string fn=D+"/g"+to_string(m)+"_"+to_string(n)+".bin"; FILE*o=fopen((fn+".tmp").c_str(),"wb");
      vector<u8> buf(V.size()*2*m); 
      #pragma omp parallel for
      for(size_t i=0;i<V.size();i++){ G g; decode(V[i],n,m,g); for(int e=0;e<m;e++){ buf[i*2*m+2*e]=g.org[2*e]; buf[i*2*m+2*e+1]=g.org[2*e+1]; } }
      if(fwrite(buf.data(),1,buf.size(),o)!=buf.size()||fclose(o)){ fprintf(stderr,"ecriture\n"); return 3; } rename((fn+".tmp").c_str(),fn.c_str()); }
    bool ok=tot==A[m-6]; printf("m=%d total=%ld attendu=%ld %s\n",m,tot,A[m-6],ok?"ok":"ECART"); fflush(stdout); if(!ok) return 1; } }
