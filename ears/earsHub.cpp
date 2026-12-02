// Ear-dense cycle test (EDC). For a cycle Z, greedily pick pairwise disjoint ears P_i, each joining the two ends of an edge of Z
// (spanned edges non-adjacent; the ear leaves through each end's off-Z edge). Flipping any subset gives |Z| + sum (|P_i|-1).
// Per graph: best ratio R = sum(|P_i|-1)/|Z| over cycles Z, and whether the flip set contains a power of 2 (certified).
#include <cstdio>
#include <cstring>
#include <vector>
#include <string>
#include <bitset>
#include <iostream>
#include <algorithm>
using namespace std;
int n; vector<int> adj[80]; vector<int> cyc; bool onZ[80], vis[80]; int start; double bestR, bestD; bool cert; long ncyc;
bool isPow2(int x){return x>0&&(x&(x-1))==0;}
int off(int v){ for(int u:adj[v]) if(!onZ[u]) return u; return -1; }
int bfs(int a,int b,vector<bool>&blk,vector<int>&path){ vector<int> par(n,-2); vector<int> q{a}; par[a]=-1; for(size_t h=0;h<q.size();h++){int v=q[h]; if(v==b)break; for(int u:adj[v]) if(par[u]==-2&&!blk[u]){par[u]=v;q.push_back(u);} } if(par[b]==-2) return -1; path.clear(); for(int v=b;v!=-1;v=par[v]) path.push_back(v); return path.size()-1; }
void evalZ(){ int L=cyc.size(); for(int i=0;i<n;i++) onZ[i]=0; for(int v:cyc) onZ[v]=1;
  for(int rot=0;rot<2;rot++){ // two parities of starting edge
  vector<bool> blk(n,false); for(int v:cyc) blk[v]=true; vector<int> d; vector<bool> usedZ(L,false);
  for(int i=rot;i<L;i++){ int j=(i+1)%L; if(usedZ[i]||usedZ[j]) continue; int x=cyc[i],y=cyc[j];
    // hub-aware: try every off-cycle neighbour pair (a of x, b of y) and keep the shortest ear
    int best=-1; vector<int> bp;
    for(int a:adj[x]) if(!onZ[a]&&!blk[a]) for(int b:adj[y]) if(!onZ[b]&&!blk[b]&&a!=b){
      vector<int> p; blk[a]=blk[b]=false; int len=bfs(a,b,blk,p); if(len>=0&&(best<0||len<best)){best=len;bp=p;} }
    if(best<0) continue; for(int v:bp) blk[v]=true; d.push_back(best+1); usedZ[i]=usedZ[j]=true; }
  int S=0; bitset<1024> ss; ss[0]=1; for(int x:d){S+=x;ss|=ss<<x;} double R=(double)S/L; bestR=max(bestR,R); if(L>=10 && R>=1) bestD=max(bestD,(double)d.size()/L);
  if(!cert) for(int t=0;t<1024;t++) if(ss[t]&&isPow2(L+t)&&t>0){cert=true;break;} }
}
void dfs(int v){ if(ncyc>20000) return; for(int u:adj[v]){ if(u==start&&cyc.size()>=3&&cyc[1]<cyc.back()){ncyc++;evalZ();} else if(!vis[u]&&u>start){vis[u]=1;cyc.push_back(u);dfs(u);cyc.pop_back();vis[u]=0;} } }
bool conn3(){ for(int a=0;a<n;a++)for(int b=a+1;b<n;b++){ vector<int> seen(n,0); seen[a]=seen[b]=1; int st=0; while(seen[st])st++; vector<int> q{st}; seen[st]=1; int c=1; while(!q.empty()){int v=q.back();q.pop_back(); for(int u:adj[v]) if(!seen[u]){seen[u]=1;q.push_back(u);c++;}} if(c<n-2) return false;} return true; }
int main(){ string s; long tot=0,cer=0,r1=0; double minR=1e9, minD=1e9; string worst, worstD; long hd[11]={0};
  while(getline(cin,s)){ if(s.empty())continue; n=s[0]-63; for(int i=0;i<n;i++)adj[i].clear(); int k=0;
    for(int j=1;j<n;j++)for(int i=0;i<j;i++){int b=(s[1+k/6]-63)>>(5-k%6)&1;k++; if(b){adj[i].push_back(j);adj[j].push_back(i);}}
    if(!conn3()) continue; tot++; bestR=0; bestD=0; cert=false; ncyc=0;
    for(start=0;start<n;start++){memset(vis,0,sizeof vis);vis[start]=1;cyc.assign(1,start);dfs(start);}
    if(cert)cer++; else fprintf(stderr,"UNCERT %s\n",s.c_str()); if(bestR>=1)r1++; if(bestR<minR){minR=bestR;worst=s;} if(bestD<minD){minD=bestD;worstD=s;} hd[(int)(bestD*10)]++; }
  printf("density hist (x10): "); for(int i=0;i<11;i++) printf("%d:%ld ",i,hd[i]); printf("\nmin over graphs of max ear density (|Z|>=10, ratio>=1): %.3f (%s)\n",minD,worstD.c_str());
  printf("3-conn %ld | best ratio>=1: %ld | flip set hits 2^j (nontrivial flip): %ld | min best ratio %.3f (%s)\n",tot,r1,cer,minR,worst.c_str()); }
