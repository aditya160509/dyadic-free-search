// Read graph6 H (from geng48: C4/C8-free, deg 2..3). If H has no 16-cycle (n<=32: no other dyadic),
// and deg-2 pattern matches  V: exactly 3 deg-2 (H = G - v)   or   E: exactly 2 deg-2, nonadjacent (H = G - e),
// print it.  Cycle of length 32 impossible for |H|<=31; for |H|=32 (E case) check 32 too.
#include <cstdio>
#include <iostream>
#include <string>
#include <vector>
using namespace std;
int n; vector<int> adj[40]; int s0; bool found;
void dfs(int v, unsigned long long used, int d){
  if(found) return;
  for(int w:adj[v]){ if(w==s0){ if(d+1==16||d+1==32){found=true;return;} continue;}
    if(w<s0||(used>>w&1)||d+1>=32) continue; dfs(w,used|1ULL<<w,d+1); if(found) return; } }
int main(){ string line; long tot=0,hit=0;
  while(getline(cin,line)){ if(line.empty()) continue; n=line[0]-63; for(int i=0;i<n;i++) adj[i].clear();
    int j=1,i=0; for(size_t p=1;p<line.size()&&j<n;p++){int x=line[p]-63; for(int b=5;b>=0&&j<n;b--){ if(x>>b&1){adj[i].push_back(j);adj[j].push_back(i);} i++; if(i==j){j++;i=0;} }}
    tot++; vector<int> d2; for(int v=0;v<n;v++) if(adj[v].size()==2) d2.push_back(v);
    char kind=0;
    if(d2.size()==3) kind='V';
    else if(d2.size()==2){ bool adjn=false; for(int w:adj[d2[0]]) if(w==d2[1]) adjn=true; if(!adjn) kind='E'; }
    if(!kind) continue;
    found=false; for(s0=0;s0<n&&!found;s0++) dfs(s0,1ULL<<s0,0);
    if(!found){ hit++; printf("%c %s\n",kind,line.c_str()); } }
  fprintf(stderr,"read=%ld dyadic-free-candidates=%ld\n",tot,hit); }
