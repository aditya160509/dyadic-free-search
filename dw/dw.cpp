// DW checker: for each connected cubic graph (graph6 on stdin) and each edge uv not in a triangle,
// the 4-pole G-u-v must have a port pair whose simple-path length set has gaps <= 2 on [s,L] with L >= 2s+C.
// Prints failing (graph,edge). Fast: bitmask adjacency, DFS with length bitset, early exit.
#include <cstdio>
#include <cstring>
#include <cstdint>
#include <string>
#include <iostream>
typedef uint64_t u64;
static int n; static u64 adj[64]; static int C=4; static int FULL=0;
static u64 lens; static int tgt;
static void dfs(int x, u64 vis, int len){
  if(x==tgt){ lens|=(1ULL<<len); return; }
  u64 nb=adj[x]&~vis;
  while(nb){ int y=__builtin_ctzll(nb); nb&=nb-1; dfs(y, vis|(1ULL<<y), len+1); }
}
static int slack(u64 L){ // max over start a in L of (b - 2a), b = end of the gaps<=2 run starting at a
  int best=-999; for(int a=0;a<64;a++) if(L>>a&1){ int last=a; for(int k=a+1;k<64;k++){ if(L>>k&1){ if(k-last>2) break; last=k; } if(k-last>2) break; }
    if(last-2*a>best) best=last-2*a; }
  return best; }
static int minslack=999; static long hist[64];
static int ecount; static int EU[96],EV[96];
static int comps_without(int a,int b,int c,int &small){ // remove edges a,b,c (index or -1); return #components, small=min side
  u64 A[64]; for(int i=0;i<n;i++) A[i]=adj[i];
  int ids[3]={a,b,c}; for(int t=0;t<3;t++) if(ids[t]>=0){A[EU[ids[t]]]&=~(1ULL<<EV[ids[t]]);A[EV[ids[t]]]&=~(1ULL<<EU[ids[t]]);}
  u64 seen=1ULL, fr=1ULL; while(fr){ u64 nf=0; for(u64 f=fr;f;f&=f-1) nf|=A[__builtin_ctzll(f)]; fr=nf&~seen; seen|=nf; }
  int k=__builtin_popcountll(seen); small = k<n-k?k:n-k; return k==n?1:2; }
static bool c4ec(){
  ecount=0; for(int i=0;i<n;i++) for(u64 nb=adj[i]&~((2ULL<<i)-1);nb;nb&=nb-1){EU[ecount]=i;EV[ecount]=__builtin_ctzll(nb);ecount++;}
  int sm;
  for(int a=0;a<ecount;a++){ if(comps_without(a,-1,-1,sm)>1) return false;
    for(int b=a+1;b<ecount;b++){ if(comps_without(a,b,-1,sm)>1) return false;
      for(int c=b+1;c<ecount;c++) if(comps_without(a,b,c,sm)>1 && sm>=2) return false; } }
  return true; }
static void parse(const std::string& g){
  n=g[0]-63; memset(adj,0,sizeof adj); int k=0;
  for(int j=1;j<n;j++) for(int i=0;i<j;i++){ int c=g[1+k/6]-63; if(c>>(5-k%6)&1){adj[i]|=1ULL<<j;adj[j]|=1ULL<<i;} k++; }
}
int main(int argc,char**argv){
  if(argc>1) C=atoi(argv[1]); if(argc>2) FULL=atoi(argv[2]);
  std::string line; long graphs=0, edges=0, fails=0;
  while(std::getline(std::cin,line)){
    if(line.empty()||line[0]=='>') continue; parse(line); if(!c4ec()) continue; graphs++;
    for(int u=0;u<n;u++) for(u64 nb=adj[u]&~((2ULL<<u)-1); nb; nb&=nb-1){
      int v=__builtin_ctzll(nb);
      if(adj[u]&adj[v]) continue;                       // edge in a triangle: skip (not c4ec)
      int P[4],m=0; for(u64 a=adj[u]&~(1ULL<<v);a;a&=a-1) P[m++]=__builtin_ctzll(a);
      for(u64 a=adj[v]&~(1ULL<<u);a;a&=a-1) P[m++]=__builtin_ctzll(a);
      u64 save_u=adj[u], save_v=adj[v]; u64 rm=(1ULL<<u)|(1ULL<<v);
      for(int i=0;i<n;i++) adj[i]&=~rm; adj[u]=adj[v]=0;
      bool ok=false; int ps=-999;
      for(int i=0;i<4&&(FULL||!ok);i++) for(int j=i+1;j<4&&(FULL||!ok);j++){
        lens=0; tgt=P[j]; dfs(P[i], (1ULL<<P[i])|rm, 0); {int sl=slack(lens); if(sl>ps) ps=sl; ok=ok||(sl>=C);}
      }
      parse(line); edges++;                               // restore adjacency
      if(ps<minslack) minslack=ps; if(!ok){ fails++; printf("FAIL %s edge %d-%d\n", line.c_str(), u, v); }
      (void)save_u; (void)save_v;
    }
  }
  fprintf(stderr,"graphs %ld edges %ld fails %ld (C=%d) minslack-over-poles(first-pair-hit) %d\n",graphs,edges,fails,C,minslack);
}
