// perk.cpp — contre-vérification indépendante de S(k) (Mrs Perkins's quilt)
// Méthode : décomposition en réseaux 2-pôles (série / parallèle / noeud 3-connexe),
// graphes 3-connexes fournis par plantri, résolution de Kirchhoff en long double,
// reconstruction rationnelle bornée (dénominateurs <= B), puis VÉRIFICATION ENTIÈRE EXACTE
// (lois de Kirchhoff en entiers) de chaque solution retenue.
#include <bits/stdc++.h>
#include <omp.h>
using namespace std;
#ifdef USE_LD
typedef long double LD;
#else
typedef double LD;
#endif
typedef long long ll;

static int B=488;
static string D="./data";
static const int MAXJ=25;
#ifdef USE_LD
static const LD TOL=1e-8L;
#else
static const LD TOL=1e-9;
#endif
static bool HALF=true; // n'énumère que les graphes à n<=f sommets ; les transposés (dualité) sont ajoutés

struct Shape{int W,H;};
vector<Shape> P[MAXJ+1];
vector<uint8_t> pres[MAXJ+1];
static inline bool has(int j,int W,int H){ return j>=1&&j<=MAXJ&&W>=1&&H>=1&&W<=B&&H<=B&&!pres[j].empty()&&pres[j][W*(B+1)+H]; }

bool loadP(int j){
  string fn=D+"/P/P"+to_string(j)+".txt"; FILE*f=fopen(fn.c_str(),"r"); if(!f) return false;
  pres[j].assign((B+1)*(B+1),0); P[j].clear();
  static char line[1<<16];
  while(fgets(line,sizeof line,f)){int W,H; if(sscanf(line,"%d %d",&W,&H)==2){ if(W<=B&&H<=B&&!pres[j][W*(B+1)+H]){pres[j][W*(B+1)+H]=1;P[j].push_back({W,H});}}}
  fclose(f); return true;
}

// plus petit q<=B avec |y-p/q|<TOL (réduites de la fraction continue), 0 sinon
static int denomOf(LD y){
  LD x=y; ll h0=0,h1=1,k0=1,k1=0;
  for(int it=0;it<80;it++){
    LD fl=std::floor(x); if(fl>4e18L) return 0; ll a=(ll)fl;
    ll h2=a*h1+h0, k2=a*k1+k0;
    if(k2>B) return 0;
    if(std::fabs(y-(LD)h2/(LD)k2)<TOL) return (int)k2;
    LD fr=x-fl; if(fr<1e-30L) return 0;
    x=1/fr; h0=h1;h1=h2;k0=k1;k1=k2;
  }
  return 0;
}
// r ~ p/q avec p,q<=B
static bool ratioOf(LD r,int&p,int&q){
  LD x=r; ll h0=0,h1=1,k0=1,k1=0;
  for(int it=0;it<80;it++){
    LD fl=std::floor(x); if(fl>4e18L) return false; ll a=(ll)fl;
    ll h2=a*h1+h0, k2=a*k1+k0;
    if(k2>B||h2>B) return false;
    if(std::fabs(r-(LD)h2/(LD)k2)<TOL*(1+r)){p=(int)h2;q=(int)k2;return h2>0;}
    LD fr=x-fl; if(fr<1e-30L) return false;
    x=1/fr; h0=h1;h1=h2;k0=k1;k1=k2;
  }
  return false;
}

struct Graph{int n; vector<pair<int,int>> e; vector<vector<int>> adj; vector<int> poles;};
// automorphismes d'un graphe planaire 3-connexe : induits par le plongement (Whitney) ;
// on essaie toutes les images du brin (0 -> adj[0][0]) et les deux orientations.
static void computePoles(Graph& g){
  int n=g.n, m=g.e.size();
  vector<int> par(m); iota(par.begin(),par.end(),0);
  function<int(int)> fd=[&](int x){ while(par[x]!=x){par[x]=par[par[x]];x=par[x];} return x; };
  map<pair<int,int>,int> eid; for(int k=0;k<m;k++){ eid[{g.e[k].first,g.e[k].second}]=k; eid[{g.e[k].second,g.e[k].first}]=k; }
  vector<int> f(n), done(n);
  for(int u2=0;u2<n;u2++) for(int i2=0;i2<(int)g.adj[u2].size();i2++) for(int o=-1;o<=1;o+=2){
    if(g.adj[u2].size()!=g.adj[0].size()) continue;
    fill(f.begin(),f.end(),-1); fill(done.begin(),done.end(),0);
    // file : (v, idx dans adj[v]) aligné avec (v', idx')
    vector<array<int,4>> q; q.push_back({0,0,u2,i2}); f[0]=u2; bool ok=true;
    for(size_t h=0;h<q.size()&&ok;h++){
      auto [v,iv,v2,iv2]=q[h]; if(done[v]) continue; done[v]=1;
      int d=g.adj[v].size(); if((int)g.adj[v2].size()!=d){ok=false;break;}
      for(int k=0;k<d;k++){
        int w=g.adj[v][(iv+k)%d]; int w2=g.adj[v2][((iv2+o*k)%d+d)%d];
        if(f[w]==-1) f[w]=w2; else if(f[w]!=w2){ok=false;break;}
        if(!done[w]){ int pw=find(g.adj[w].begin(),g.adj[w].end(),v)-g.adj[w].begin(); int pw2=find(g.adj[w2].begin(),g.adj[w2].end(),v2)-g.adj[w2].begin(); q.push_back({w,pw,w2,pw2}); }
      }
    }
    if(!ok) continue;
    vector<int> img(n,0); for(int v=0;v<n;v++){ if(f[v]<0){ok=false;break;} if(img[f[v]]++){ok=false;break;} }
    if(!ok) continue;
    for(int k=0;k<m;k++){ auto it=eid.find({f[g.e[k].first],f[g.e[k].second]}); if(it==eid.end()){ok=false;break;} }
    if(!ok) continue;
    for(int k=0;k<m;k++){ int k2=eid[{f[g.e[k].first],f[g.e[k].second]}]; par[fd(k)]=fd(k2); }
  }
  g.poles.clear(); for(int k=0;k<m;k++) if(fd(k)==k) g.poles.push_back(k);
}
static bool USE_ORBITS=true;
static int TP=1,TQ=1; // rapport cible H/W = TP/TQ (carré : 1/1)
struct PCReader{ FILE*f=nullptr; bool open(const string& fn){ f=fopen(fn.c_str(),"rb"); if(!f) return false; char h[15]; if(fread(h,1,15,f)!=15){} return true; }
  // lit au plus cap graphes
  size_t read(vector<Graph>& gs,size_t cap){ gs.clear(); while(gs.size()<cap){ int n=fgetc(f); if(n==EOF) break; Graph g; g.n=n; g.adj.assign(n,{});
    for(int v=1;v<=n;v++){ while(true){int w=fgetc(f); if(w==EOF){ fprintf(stderr,"fichier tronqué\n"); exit(3);} if(w==0)break; g.adj[v-1].push_back(w-1); if(v<w) g.e.push_back({v-1,w-1});}}
    gs.push_back(move(g)); } return gs.size(); }
  ~PCReader(){ if(f) fclose(f);} };
bool readAllPC(const string& fn, vector<Graph>& gs){
  FILE*f=fopen(fn.c_str(),"rb"); if(!f) return false;
  char h[15]; if(fread(h,1,15,f)!=15){fclose(f);return true;}
  while(true){ int n=fgetc(f); if(n==EOF) break; Graph g; g.n=n; g.adj.assign(n,{});
    for(int v=1;v<=n;v++){ while(true){int w=fgetc(f); if(w==EOF){fclose(f);return false;} if(w==0)break; g.adj[v-1].push_back(w-1); if(v<w) g.e.push_back({v-1,w-1});}}
    gs.push_back(move(g)); }
  fclose(f); return true;
}

static const int NM=16, EM=25;
struct Net{
  int n,N,s,t,E; int ea[EM],eb[EM]; int oa[EM],ob[EM];
  // état des arêtes
  LD cond[EM]; int W[EM],H[EM],jj[EM];
};
struct St{ LD X[NM][NM]; LD phi[NM]; LD R; };

static inline int red(int v,int t){ return v==t?-1:(v<t?v:v-1); }

static bool invert(int N, LD A[NM][NM], LD X[NM][NM]){
  LD M[NM][2*NM];
  for(int i=0;i<N;i++){for(int j=0;j<N;j++){M[i][j]=A[i][j];M[i][N+j]=(i==j);}}
  for(int c=0;c<N;c++){
    int p=c; for(int r=c+1;r<N;r++) if(std::fabs(M[r][c])>std::fabs(M[p][c])) p=r;
    if(std::fabs(M[p][c])<1e-14L) return false;
    if(p!=c) for(int j=0;j<2*N;j++) swap(M[p][j],M[c][j]);
    LD iv=1/M[c][c]; for(int j=0;j<2*N;j++) M[c][j]*=iv;
    for(int r=0;r<N;r++) if(r!=c && M[r][c]!=0){ LD f=M[r][c]; for(int j=0;j<2*N;j++) M[r][j]-=f*M[c][j]; }
  }
  for(int i=0;i<N;i++)for(int j=0;j<N;j++) X[i][j]=M[i][N+j];
  return true;
}

// Initialise le réseau G \ pôle, conductances unité
static bool initNet(const Graph& g,int pole,Net& net,St& st){
  net.n=g.n; net.N=g.n-1; int s=g.e[pole].first,t=g.e[pole].second; net.s=s; net.t=t; net.E=0;
  LD L[NM][NM]; for(int i=0;i<NM;i++)for(int j=0;j<NM;j++)L[i][j]=0;
  for(int k=0;k<(int)g.e.size();k++){ if(k==pole) continue; int a=g.e[k].first,b=g.e[k].second; int e=net.E++;
    net.oa[e]=a; net.ob[e]=b; net.ea[e]=red(a,t); net.eb[e]=red(b,t); net.cond[e]=1; net.W[e]=1; net.H[e]=1; net.jj[e]=1;
    int ra=net.ea[e], rb=net.eb[e];
    if(ra>=0) L[ra][ra]+=1; if(rb>=0) L[rb][rb]+=1; if(ra>=0&&rb>=0){L[ra][rb]-=1;L[rb][ra]-=1;} }
  if(!invert(net.N,L,st.X)) return false;
  int rs=red(s,t); for(int i=0;i<net.N;i++) st.phi[i]=st.X[i][rs]; st.R=st.phi[rs];
  return true;
}
static inline void colDiff(const Net& net,const St& st,int e,LD* xb){
  int a=net.ea[e],b=net.eb[e];
  for(int i=0;i<net.N;i++){ LD v=0; if(a>=0) v+=st.X[i][a]; if(b>=0) v-=st.X[i][b]; xb[i]=v; }
}
static inline LD pdiff(const Net& net,const LD* v,int e){ int a=net.ea[e],b=net.eb[e]; return (a>=0?v[a]:0)-(b>=0?v[b]:0); }

static inline ll gcdll(ll a,ll b){ while(b){ll t=a%b;a=b;b=t;} return a<0?-a:a; }

// Évalue la solution courante (phi,R, conductances/formes dans net). Renvoie largeur/hauteur entières si valide et <= B.
static bool evaluate(const Net& net,const LD* phi,LD R,int& oW,int& oH,ll* T,const uint8_t* seen=nullptr){
  ll lam=1; LD y[EM]; LD I[EM];
  for(int e=0;e<net.E;e++){
    LD d=pdiff(net,phi,e); I[e]=net.cond[e]*d; LD yy=std::fabs(I[e])/net.W[e]; y[e]=yy;
    if(yy<0.5L/B) return false;
    LD x=lam*yy; if(std::fabs(x-std::round(x))<TOL*lam) continue;
    int q=denomOf(yy); if(!q) return false;
    lam=lam/gcdll(lam,q)*q; if(lam>B) return false;
  }
  LD Hh=lam*R; if(Hh>B+0.5L||Hh<0.5L) return false; ll Hi=std::llround(Hh); if(std::fabs(Hh-Hi)>1e-6L) return false;
  if(seen && seen[lam*(B+1)+Hi]){ oW=(int)lam; oH=(int)Hi; return true; } // déjà vérifiée exactement
  // vérification exacte en entiers
  ll g=0; for(int e=0;e<net.E;e++){ T[e]=std::llround(lam*y[e]); if(T[e]<=0) return false; g=gcdll(g,T[e]); }
  if(g!=1) return false;
  ll Phi[NM+1]; bool kn[NM+1]; for(int v=0;v<net.n;v++){kn[v]=false;Phi[v]=0;} kn[net.t]=true;
  bool ch=true; while(ch){ ch=false; for(int e=0;e<net.E;e++){ int u=net.oa[e],v=net.ob[e]; ll V=T[e]*net.H[e]; if(I[e]<0){swap(u,v);} // u->v
      if(kn[u]&&!kn[v]){Phi[v]=Phi[u]-V;kn[v]=true;ch=true;} else if(kn[v]&&!kn[u]){Phi[u]=Phi[v]+V;kn[u]=true;ch=true;} } }
  for(int v=0;v<net.n;v++) if(!kn[v]) return false;
  ll net_[NM+1]; for(int v=0;v<net.n;v++) net_[v]=0;
  for(int e=0;e<net.E;e++){ int u=net.oa[e],v=net.ob[e]; if(I[e]<0) swap(u,v); ll V=T[e]*net.H[e]; if(Phi[u]-Phi[v]!=V) return false; ll C=T[e]*net.W[e]; net_[u]+=C; net_[v]-=C; }
  for(int v=0;v<net.n;v++){ ll want = v==net.s? lam : (v==net.t? -lam:0); if(net_[v]!=want) return false; }
  if(Phi[net.s]!=Hi) return false;
  oW=(int)lam; oH=(int)Hi; return true;
}

static string provR(const Net& net){
  string s="R "+to_string(net.n)+" "+to_string(net.s)+" "+to_string(net.t)+" |";
  for(int e=0;e<net.E;e++){ s+=" "+to_string(net.oa[e])+","+to_string(net.ob[e])+","+to_string(net.jj[e])+","+to_string(net.W[e])+","+to_string(net.H[e]); }
  return s;
}

struct Out{ vector<uint8_t> seen; vector<pair<int,int>> sh; vector<string> pv; ll leaves=0, succ=0;
  void init(){ seen.assign((B+1)*(B+1),0);} 
  void add(int W,int H,const Net& net){ succ++; if(!seen[W*(B+1)+H]){ seen[W*(B+1)+H]=1; sh.push_back({W,H}); pv.push_back(provR(net)); } } };

static void setShape(Net& net,int e,int j,int W,int H){ net.jj[e]=j; net.W[e]=W; net.H[e]=H; net.cond[e]=(LD)W/(LD)H; }
static void unsetShape(Net& net,int e){ setShape(net,e,1,1,1); }

static void update(const Net& net,const St& st,int e,LD delta,St& st2,const LD* xb){
  LD beta=pdiff(net,xb,e); LD alpha=pdiff(net,st.phi,e);
  LD f=delta/(1+delta*beta);
  for(int i=0;i<net.N;i++) for(int k=0;k<net.N;k++) st2.X[i][k]=st.X[i][k]-f*xb[i]*xb[k];
  for(int i=0;i<net.N;i++) st2.phi[i]=st.phi[i]-f*alpha*xb[i];
  st2.R=st.R-f*alpha*alpha;
}

// ---------- génération de P(j) : noeuds R ----------
static void leafLoop(Net& net,const St& st,int e,int je,Out& out){
  LD xb[NM]; colDiff(net,st,e,xb); LD beta=pdiff(net,xb,e), alpha=pdiff(net,st.phi,e);
  LD ph[NM]; ll T[EM];
  for(const Shape& sh: P[je]){
    LD c=(LD)sh.W/sh.H, delta=c-1, f=delta/(1+delta*beta);
    for(int i=0;i<net.N;i++) ph[i]=st.phi[i]-f*alpha*xb[i];
    LD R=st.R-f*alpha*alpha;
    setShape(net,e,je,sh.W,sh.H);
    out.leaves++;
    int oW,oH; if(evaluate(net,ph,R,oW,oH,T,out.seen.data())) out.add(oW,oH,net);
  }
  unsetShape(net,e);
}
static void dfsGen(Net& net,const St& st,int start,int extra,Out& out){
  for(int i=start;i<net.E;i++){
    for(int je=2;je<=1+extra;je++){
      int left=extra-(je-1);
      if(left==0) leafLoop(net,st,i,je,out);
      else if(i<net.E-1){
        LD xb[NM]; colDiff(net,st,i,xb);
        St st2;
        for(const Shape& sh: P[je]){
          LD c=(LD)sh.W/sh.H; update(net,st,i,c-1,st2,xb);
          setShape(net,i,je,sh.W,sh.H);
          dfsGen(net,st2,i+1,left,out);
        }
        unsetShape(net,i);
      }
    }
  }
}
// unité de travail fine (petits fichiers) : (graphe, pôle, première arête non triviale i, je, tranche de formes)
struct Item{ int gi,p,i,je,a,b; };
static void runItem(Graph& g,const Item& it,int j,Out& out){
  int m=g.e.size(); int extra=j-(m-1);
  Net net; St st; if(!initNet(g,it.p,net,st)) return;
  if(it.i<0){ out.leaves++; int oW,oH; ll T[EM]; if(evaluate(net,st.phi,st.R,oW,oH,T,out.seen.data())) out.add(oW,oH,net); return; }
  int i=it.i, je=it.je, left=extra-(je-1);
  LD xb[NM]; colDiff(net,st,i,xb); LD beta=pdiff(net,xb,i), alpha=pdiff(net,st.phi,i);
  St st2; LD ph[NM]; ll T[EM];
  for(int sidx=it.a; sidx<it.b; sidx++){
    const Shape& sh=P[je][sidx]; LD c=(LD)sh.W/sh.H;
    setShape(net,i,je,sh.W,sh.H);
    if(left==0){
      LD delta=c-1, f=delta/(1+delta*beta);
      for(int q=0;q<net.N;q++) ph[q]=st.phi[q]-f*alpha*xb[q];
      LD R=st.R-f*alpha*alpha; out.leaves++;
      int oW,oH; if(evaluate(net,ph,R,oW,oH,T,out.seen.data())) out.add(oW,oH,net);
    } else {
      update(net,st,i,c-1,st2,xb);
      dfsGen(net,st2,i+1,left,out);
    }
  }
  unsetShape(net,i);
}
static void makeItems(Graph& g,int gi,int j,vector<Item>& items){
  int m=g.e.size(); int extra=j-(m-1); if(extra<0) return;
  if(USE_ORBITS) computePoles(g); else { g.poles.resize(m); iota(g.poles.begin(),g.poles.end(),0); }
  for(int p: g.poles){
    if(extra==0){ items.push_back({gi,p,-1,0,0,0}); continue; }
    for(int i=0;i<m-1;i++) for(int je=2;je<=1+extra;je++){
      int left=extra-(je-1); if(left>0 && i>=m-2) continue;
      int S=P[je].size(); int CH = left==0? 20000 : (je>=8? 50 : 2000);
      for(int a=0;a<S;a+=CH) items.push_back({gi,p,i,je,a,min(S,a+CH)});
    }
  }
}
static void genGraph(Graph& g,int j,Out& out){
  int m=g.e.size(); int extra=j-(m-1); if(extra<0) return;
  if(USE_ORBITS) computePoles(g); else { g.poles.resize(m); iota(g.poles.begin(),g.poles.end(),0); }
  for(int p: g.poles){
    Net net; St st; if(!initNet(g,p,net,st)) { fprintf(stderr,"singulier!\n"); continue; }
    if(extra==0){ out.leaves++; int oW,oH; ll T[EM]; if(evaluate(net,st.phi,st.R,oW,oH,T,out.seen.data())) out.add(oW,oH,net); }
    else dfsGen(net,st,0,extra,out);
  }
}

// ---------- carrés à k pièces, noeud R au sommet : résolution de la dernière arête ----------
struct SqOut{ vector<uint8_t> seen; vector<int> Ns; vector<string> pv; ll nodes=0,cand=0,succ=0,susp=0; void init(){seen.assign(B+1,0);} 
  void add(int N,const Net& net){ succ++; if(!seen[N]){seen[N]=1;Ns.push_back(N);pv.push_back(provR(net));} } };

static void sqNode(Net& net,const St& st,int extra,int maxA,int minIdxMax,SqOut& out){
  out.nodes++;
  int jstar=1+extra; ll T[EM];
  if(jstar==1){ // tout est affecté, aucune arête libre ne grandit
    if(maxA>1) return;
    int oW,oH; if(evaluate(net,st.phi,st.R,oW,oH,T) && (ll)oH*TQ==(ll)oW*TP) out.add(oW,net);
    return;
  }
  for(int e=0;e<net.E;e++){
    if(net.jj[e]!=1) continue;
    if(maxA>jstar) return;
    if(maxA==jstar && e>=minIdxMax) continue;
    LD xb[NM]; colDiff(net,st,e,xb); LD beta=pdiff(net,xb,e), alpha=pdiff(net,st.phi,e);
    if(std::fabs(alpha)<1e-12L) continue;
    LD rho=(LD)TP/TQ; LD num=st.R-rho, den=alpha*alpha-num*beta; if(std::fabs(den)<1e-30L) continue;
    LD delta=num/den, c=1+delta; if(!(c>1e-9L)) continue;
    LD r=1/c; int p,q; if(!ratioOf(r,p,q)) { continue; }
    out.cand++;
    // (W,H) = d*(q,p)
    for(int d=1; d*max(p,q)<=B; d++){
      int W=d*q,H=d*p; if(!has(jstar,W,H)) continue;
      LD ce=(LD)W/H, dl=ce-1, f=dl/(1+dl*beta);
      LD ph[NM]; for(int i=0;i<net.N;i++) ph[i]=st.phi[i]-f*alpha*xb[i];
      LD R=st.R-f*alpha*alpha;
      setShape(net,e,jstar,W,H);
      int oW,oH; if(evaluate(net,ph,R,oW,oH,T) && (ll)oH*TQ==(ll)oW*TP) out.add(oW,net);
      unsetShape(net,e);
    }
  }
}
static void dfsSq(Net& net,const St& st,int start,int extra,int maxA,int minIdxMax,SqOut& out){
  sqNode(net,st,extra,maxA,minIdxMax,out);
  for(int i=start;i<net.E;i++){
    for(int je=2;je<=1+extra;je++){
      int left=extra-(je-1);
      int nmax=max(maxA,je); if(nmax>1+left) break;
      int nmin = (je>maxA)? i : (je==maxA? minIdxMax : minIdxMax);
      LD xb[NM]; colDiff(net,st,i,xb); St st2;
      for(const Shape& sh: P[je]){
        LD c=(LD)sh.W/sh.H; update(net,st,i,c-1,st2,xb);
        setShape(net,i,je,sh.W,sh.H);
        dfsSq(net,st2,i+1,left,nmax,nmin,out);
      }
      unsetShape(net,i);
    }
  }
}
static void makeItemsSq(Graph& g,int gi,int k,vector<Item>& items){
  int m=g.e.size(); int extra=k-(m-1); if(extra<0) return;
  if(USE_ORBITS) computePoles(g); else { g.poles.resize(m); iota(g.poles.begin(),g.poles.end(),0); }
  for(int p: g.poles){
    items.push_back({gi,p,-1,0,0,0}); // noeud racine (aucune arête non triviale hors e*)
    for(int i=0;i<m-1;i++) for(int je=2;je<=1+extra;je++){
      int left=extra-(je-1); if(je>1+left) break;
      int S=P[je].size(); int CH = je>=7? 20 : 500;
      for(int a=0;a<S;a+=CH) items.push_back({gi,p,i,je,a,min(S,a+CH)});
    }
  }
}
static void runItemSq(Graph& g,const Item& it,int k,SqOut& out){
  int m=g.e.size(); int extra=k-(m-1);
  Net net; St st; if(!initNet(g,it.p,net,st)) return;
  if(it.i<0){ sqNode(net,st,extra,1,1<<30,out); return; }
  int i=it.i, je=it.je, left=extra-(je-1);
  LD xb[NM]; colDiff(net,st,i,xb); St st2;
  for(int sidx=it.a; sidx<it.b; sidx++){
    const Shape& sh=P[je][sidx]; LD c=(LD)sh.W/sh.H; update(net,st,i,c-1,st2,xb);
    setShape(net,i,je,sh.W,sh.H);
    dfsSq(net,st2,i+1,left,je,i,out);
  }
  unsetShape(net,i);
}
static void sqGraph(Graph& g,int k,SqOut& out){
  int m=g.e.size(); int extra=k-(m-1); if(extra<0) return;
  if(USE_ORBITS) computePoles(g); else { g.poles.resize(m); iota(g.poles.begin(),g.poles.end(),0); }
  for(int p: g.poles){ Net net; St st; if(!initNet(g,p,net,st)) continue; dfsSq(net,st,0,extra,1,1<<30,out); }
}

static vector<string> graphFiles(int m){
  vector<string> v; for(int n=4;n<=16;n++){ for(string suf: vector<string>{"","d"}){ if(HALF && suf=="d") continue; string fn=D+"/g/m"+to_string(m)+"_n"+to_string(n)+suf+".pc"; FILE*f=fopen(fn.c_str(),"rb"); if(f){fclose(f); v.push_back(fn);} } } return v; }
static string base(const string& p){ size_t k=p.rfind('/'); string b=p.substr(k+1); return b.substr(0,b.size()-3); }

int main(int argc,char**argv){
  if(argc<3){fprintf(stderr,"usage: perk gen j | sq k | rpart j|sqr k  [threads] [B]\n");return 1;}
  string mode=argv[1]; int j=atoi(argv[2]); int TH=argc>3?atoi(argv[3]):8; if(argc>4) B=atoi(argv[4]);
  if(argc>5) D=argv[5]; if(argc>6) HALF=atoi(argv[6])!=0; if(argc>7) USE_ORBITS=atoi(argv[7])!=0;
  omp_set_num_threads(TH);
  system(("mkdir -p "+D+"/P "+D+"/part").c_str());
  for(int i=1;i<j && i<=MAXJ;i++) if(!loadP(i)){
    // en mode sq/tg (carré), seuls P(2..k-2) servent, et P(k-2) seulement pour A dans P(2) ; P(k-1) jamais
    if(mode=="gen" || (mode=="sq" && i<j-2) || mode=="tg"){ fprintf(stderr,"P%d manquant\n",i); return 1; }
    fprintf(stderr,"AVERTISSEMENT : P%d absent (non requis pour ce mode)\n",i); }
  if(mode=="gen"){
    // 1) S/P
    vector<uint8_t> seen((B+1)*(B+1),0); vector<pair<int,int>> sh; vector<string> pv;
    auto addsp=[&](int W,int H,const string& s){ if(W<=B&&H<=B&&!seen[W*(B+1)+H]){seen[W*(B+1)+H]=1;sh.push_back({W,H});pv.push_back(s);} };
    if(j==1) addsp(1,1,"Q");
    for(int j1=1;j1<=j-1;j1++){ int j2=j-j1; if(j1>j2) break;
      vector<vector<int>> byW(B+1), byH(B+1);
      for(int i=0;i<(int)P[j2].size();i++){ byW[P[j2][i].W].push_back(i); byH[P[j2][i].H].push_back(i); }
      for(auto& A: P[j1]){
        for(int Wb=1;Wb<=B;Wb++){ ll L=(ll)A.W/gcdll(A.W,Wb)*Wb; if(L>B) continue;
          for(int i: byW[Wb]){ auto& Bb=P[j2][i]; ll H=L/A.W*A.H+L/Wb*Bb.H; if(H<=B) addsp((int)L,(int)H,"S "+to_string(j1)+" "+to_string(A.W)+" "+to_string(A.H)+" "+to_string(j2)+" "+to_string(Bb.W)+" "+to_string(Bb.H)); } }
        for(int Hb=1;Hb<=B;Hb++){ ll L=(ll)A.H/gcdll(A.H,Hb)*Hb; if(L>B) continue;
          for(int i: byH[Hb]){ auto& Bb=P[j2][i]; ll W=L/A.H*A.W+L/Hb*Bb.W; if(W<=B) addsp((int)W,(int)L,"P "+to_string(j1)+" "+to_string(A.W)+" "+to_string(A.H)+" "+to_string(j2)+" "+to_string(Bb.W)+" "+to_string(Bb.H)); } }
      }
    }
    fprintf(stderr,"j=%d S/P: %zu formes\n",j,sh.size());
    // 2) R : par fichier de graphes, avec reprise
    for(int m=6;m<=j+1;m++){
      for(auto& fn: graphFiles(m)){
        string pf=D+"/part/R_j"+to_string(j)+"_"+base(fn)+".txt";
        FILE* tst=fopen(pf.c_str(),"r");
        if(!tst){
          vector<Graph> gs; readAllPC(fn,gs);
          int T=omp_get_max_threads(); vector<Out> outs(T); for(auto&o:outs)o.init();
          auto t0=chrono::steady_clock::now();
          if(gs.size()<2000){
            vector<Item> items; for(int gi=0;gi<(int)gs.size();gi++) makeItems(gs[gi],gi,j,items);
            #pragma omp parallel for schedule(dynamic,1)
            for(long it=0;it<(long)items.size();it++) runItem(gs[items[it].gi],items[it],j,outs[omp_get_thread_num()]);
          } else {
          #pragma omp parallel for schedule(dynamic,16)
          for(long gi=0;gi<(long)gs.size();gi++) genGraph(gs[gi],j,outs[omp_get_thread_num()]);
          }
          double dt=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
          ll lv=0,sc=0; vector<uint8_t> s2((B+1)*(B+1),0);
          string tmp=pf+".tmp"; FILE*o=fopen(tmp.c_str(),"w");
          for(auto& ou: outs){ lv+=ou.leaves; sc+=ou.succ; for(size_t i=0;i<ou.sh.size();i++){ auto [W,H]=ou.sh[i]; if(!s2[W*(B+1)+H]){s2[W*(B+1)+H]=1; fprintf(o,"%d %d %s\n",W,H,ou.pv[i].c_str());} } }
          fclose(o); rename(tmp.c_str(),pf.c_str());
          fprintf(stderr,"j=%d %s: %zu graphes, feuilles=%lld succes=%lld, %.1fs\n",j,base(fn).c_str(),gs.size(),lv,sc,dt);
        } else fclose(tst);
        FILE* in=fopen(pf.c_str(),"r"); static char line[1<<16];
        while(fgets(line,sizeof line,in)){ int W,H,nc=0; if(sscanf(line,"%d %d %n",&W,&H,&nc)>=2){ string s(line+nc); if(!s.empty()&&s.back()=='\n') s.pop_back(); addsp(W,H,s); if(HALF) addsp(H,W,"T "+to_string(W)+" "+to_string(H)); } }
        fclose(in);
      }
    }
    string fo=D+"/P/P"+to_string(j)+".txt", tmp=fo+".tmp"; FILE*o=fopen(tmp.c_str(),"w");
    for(size_t i=0;i<sh.size();i++) fprintf(o,"%d %d %s\n",sh[i].first,sh[i].second,pv[i].c_str());
    fclose(o); rename(tmp.c_str(),fo.c_str());
    int nsq=0; for(auto&x:sh) if(x.first==x.second) nsq++;
    fprintf(stderr,"j=%d TOTAL %zu formes, %d carrés\n",j,sh.size(),nsq);
    return 0;
  }
  if(mode=="sq"||mode=="tg"){
    int k=j; // formes de rapport H/W = TP/TQ à k pièces sans calculer P(k) entier
    if(mode=="tg"){ TP=atoi(argv[8]); TQ=atoi(argv[9]); }
    string tag = mode=="sq" ? "SQ_k"+to_string(k) : "TG_k"+to_string(k)+"_"+to_string(TP)+"_"+to_string(TQ);
    vector<uint8_t> seen(B+1,0); vector<pair<int,string>> res;
    auto addN=[&](int N,const string& s){ if(N<=B&&!seen[N]){seen[N]=1;res.push_back({N,s});} };
    // sommet S : A au-dessus de B, H_A+H_B = largeur ; sommet P : transposé
    for(int j1=1;j1<=k-1;j1++){ int j2=k-j1;
      for(auto& A: P[j1]){
        // série (A au-dessus de B, même largeur) : Hb/Wb = TP/TQ - Ha/Wa
        { ll nh=(ll)TP*A.W-(ll)TQ*A.H, nw=(ll)TQ*A.W; if(nh>0){ ll g=gcdll(nh,nw); ll h0=nh/g,w0=nw/g;
          for(ll d=1;d*max(w0,h0)<=B;d++){ int Wb=d*w0,Hb=d*h0; if(!has(j2,Wb,Hb)) continue; ll L=(ll)A.W/gcdll(A.W,Wb)*Wb; ll Ht=L/A.W*A.H+L/Wb*Hb; if(L<=B && Ht<=B && Ht*TQ==L*TP) addN((int)L,"S "+to_string(j1)+" "+to_string(A.W)+" "+to_string(A.H)+" "+to_string(j2)+" "+to_string(Wb)+" "+to_string(Hb)); } } }
        // parallèle (A à gauche de B, même hauteur) : Wb/Hb = TQ/TP - Wa/Ha
        { ll nw=(ll)TQ*A.H-(ll)TP*A.W, nh=(ll)TP*A.H; if(nw>0){ ll g=gcdll(nh,nw); ll h0=nh/g,w0=nw/g;
          for(ll d=1;d*max(w0,h0)<=B;d++){ int Wb=d*w0,Hb=d*h0; if(!has(j2,Wb,Hb)) continue; ll L=(ll)A.H/gcdll(A.H,Hb)*Hb; ll Wt=L/A.H*A.W+L/Hb*Wb; if(L<=B && Wt<=B && L*TQ==Wt*TP) addN((int)Wt,"P "+to_string(j1)+" "+to_string(A.W)+" "+to_string(A.H)+" "+to_string(j2)+" "+to_string(Wb)+" "+to_string(Hb)); } } }
      }
    }
    fprintf(stderr,"k=%d sommet S/P: %zu côtés\n",k,res.size());
    for(int m=6;m<=k+1;m++){
      for(auto& fn: graphFiles(m)){
        string pf=D+"/part/"+tag+"_"+base(fn)+".txt";
        FILE* tst=fopen(pf.c_str(),"r");
        if(!tst){
          vector<Graph> gs; PCReader rd; rd.open(fn); size_t ng=0;
          int T=omp_get_max_threads(); vector<SqOut> outs(T); for(auto&o:outs)o.init();
          auto t0=chrono::steady_clock::now();
          while(rd.read(gs,200000)>0){ ng+=gs.size();
          if(gs.size()<5000){
            vector<Item> items; for(int gi=0;gi<(int)gs.size();gi++) makeItemsSq(gs[gi],gi,k,items);
            #pragma omp parallel for schedule(dynamic,1)
            for(long it=0;it<(long)items.size();it++) runItemSq(gs[items[it].gi],items[it],k,outs[omp_get_thread_num()]);
          } else {
          #pragma omp parallel for schedule(dynamic,16)
          for(long gi=0;gi<(long)gs.size();gi++) sqGraph(gs[gi],k,outs[omp_get_thread_num()]);
          }
          }
          double dt=chrono::duration<double>(chrono::steady_clock::now()-t0).count();
          ll nd=0,cd=0,sc=0; vector<uint8_t> s2(B+1,0);
          string tmp=pf+".tmp"; FILE*o=fopen(tmp.c_str(),"w");
          for(auto& ou: outs){ nd+=ou.nodes; cd+=ou.cand; sc+=ou.succ; for(size_t i=0;i<ou.Ns.size();i++){ int N=ou.Ns[i]; if(!s2[N]){s2[N]=1; fprintf(o,"%d %d %s\n",N,(int)((ll)N*TP/TQ),ou.pv[i].c_str());} } }
          fclose(o); rename(tmp.c_str(),pf.c_str());
          fprintf(stderr,"k=%d %s: %zu graphes, noeuds=%lld cand=%lld succes=%lld, %.1fs\n",k,base(fn).c_str(),ng,nd,cd,sc,dt);
        } else fclose(tst);
        FILE* in=fopen(pf.c_str(),"r"); static char line[1<<16];
        while(fgets(line,sizeof line,in)){ int N,N2,nc=0; if(sscanf(line,"%d %d %n",&N,&N2,&nc)>=2){ string s(line+nc); if(!s.empty()&&s.back()=='\n') s.pop_back(); addN(N,s);} }
        fclose(in);
      }
    }
    sort(res.begin(),res.end());
    string fo=D+"/"+(mode=="sq"? "S"+to_string(k): tag)+".txt"; FILE*o=fopen(fo.c_str(),"w");
    for(auto&[N,s]:res) fprintf(o,"%d %d %s\n",N,(int)((ll)N*TP/TQ),s.c_str()); fclose(o);
    fprintf(stderr,"k=%d TOTAL %zu côtés\n",k,res.size());
    return 0;
  }
  return 1;
}
