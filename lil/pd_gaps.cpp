// PD test: for edge (x,y) given as first two args, read graph as edge list on stdin ("n" then "u v" lines).
// Enumerate simple x-y paths in G - xy of length <= LMAX, print which lengths occur and max gap.
#include <cstdio>
#include <cstdlib>
#include <vector>
using namespace std;
int n, LMAX, X, Y; vector<int> adj[2000]; vector<char> on; vector<long long> cnt;
void dfs(int v, int d){
  if(v==Y){ cnt[d]++; return; }
  if(d==LMAX) return;
  for(int w: adj[v]){ if(on[w]) continue; if(v==X && w==Y && d==0) continue; on[w]=1; dfs(w,d+1); on[w]=0; }
}
int main(int argc,char**argv){ LMAX=atoi(argv[1]); int m; scanf("%d %d",&n,&m);
  for(int i=0;i<m;i++){int u,v;scanf("%d %d",&u,&v);adj[u].push_back(v);adj[v].push_back(u);}
  int ne; scanf("%d",&ne);
  for(int e=0;e<ne;e++){ scanf("%d %d",&X,&Y); on.assign(n,0); cnt.assign(LMAX+1,0); on[X]=1; dfs(X,0);
    int first=-1,maxgap=0,last=-1; for(int l=1;l<=LMAX;l++) if(cnt[l]){ if(first<0)first=l; else maxgap=max(maxgap,l-last); last=l; }
    printf("edge %d-%d: lengths ", X,Y); for(int l=1;l<=LMAX;l++) if(cnt[l]) printf("%d ",l); printf("| min %d maxgap %d\n", first, maxgap); }
}
