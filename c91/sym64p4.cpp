// Independent search: enumerate vertex neighborhoods modulo permutations of later
// internal vertices having identical past neighborhoods. Port labels are fixed.
#include <algorithm>
#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <vector>
using namespace std;
int n,p,deg[64]; uint64_t adj[64]; unsigned long long leaves=0;
// Half-path intersection oracle: a new edge closes a cycle iff two disjoint
// arms of lengths floor((L-1)/2), ceil((L-1)/2) have the same endpoint.
struct Arm{int v; uint64_t seen;};
void arms(int u,int k,uint64_t seen,vector<Arm>&out){if(!k){out.push_back({u,seen});return;} uint64_t m=adj[u]&~seen;while(m){int v=__builtin_ctzll(m);m&=m-1;arms(v,k-1,seen|(1ull<<v),out);}}
int LIM=1<<30;
bool valid(int u,int v){for(int L=4;L<=n&&L-1<LIM;L*=2){vector<Arm>a,b;arms(u,(L-1)/2,1ull<<u,a);arms(v,L/2,1ull<<v,b);for(auto x:a)for(auto y:b)if(x.v==y.v&&(x.seen&y.seen)==(1ull<<x.v))return false;}return true;}
void rec(int u){if(u==n){leaves++;for(int i=0;i<n;i++)printf("%llu%c",(unsigned long long)adj[i],i+1==n?'\n':' ');return;}int need=(u<p?2:3)-deg[u];if(need<0)return;vector<int> cand;for(int v=u+1;v<n;v++)if(deg[v]<(v<p?2:3))cand.push_back(v);if((int)cand.size()<need)return; for(int v=u+1;v<n;v++)if((v<p?2:3)-deg[v]>(int)cand.size())return;
int z=cand.size();if(need==0){rec(u+1);return;} auto nxt=[](unsigned long long m){unsigned long long c0=m&-m, r0=m+c0; return (((r0^m)>>2)/c0)|r0;}; for(unsigned long long mask=(1ull<<need)-1;mask<(1ull<<z);mask=nxt(mask)){bool canonical=true;for(int j=0;j<z&&canonical;j++)if(mask>>j&1)for(int i=0;i<j;i++)if(!(mask>>i&1)&&cand[i]>=p&&adj[cand[i]]==adj[cand[j]]){canonical=false;break;}if(!canonical)continue;vector<int> added;for(int i=0;i<z;i++)if(mask>>i&1){int v=cand[i];if(!valid(u,v)){canonical=false;break;}adj[u]|=1ull<<v;adj[v]|=1ull<<u;deg[u]++;deg[v]++;added.push_back(v);}if(canonical)rec(u+1);for(int v:added){adj[u]^=1ull<<v;adj[v]^=1ull<<u;deg[u]--;deg[v]--;}}
}
int main(int argc,char**argv){if(argc!=3)return 2;n=atoi(argv[1]);p=atoi(argv[2]); if(getenv("LIM"))LIM=atoi(getenv("LIM"));if(n>62||n<p||p<0||p>4)return 2;rec(0);fprintf(stderr,"n=%d p=%d symmetry-reduced leaves=%llu\n",n,p,leaves);}
