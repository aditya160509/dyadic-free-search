// Width-6 block catalogue (Attack 1, A1 case A). A block: biconnected, all degrees 3 except exactly 6 ports of degree 2,
// with no 4- or 8-cycle. For every choice of 2 "left" ports {a,c} and 2 "right" ports {b,d} with pairing a-b, c-d,
// collect the total lengths |P|+|Q| over vertex-disjoint path pairs P:a-b, Q:c-d. A type is FLEXIBLE if its length
// differences have gcd 1 or 2. A block is RIGID if no type is flexible: the obstruction we are hunting for.
#include <cstdio>
#include <cstring>
#include <vector>
#include <string>
#include <iostream>
#include <set>
#include <numeric>
using namespace std;
int n; vector<int> adj[32]; bool vis[32]; int st; bool bad;
void cdfs(int v,int d){ if(bad)return; for(int u:adj[v]){ if(u==st&&d>=3){ if(d==4||d==8||d==16){bad=true;return;} } else if(!vis[u]&&u>st&&d<16){vis[u]=1;cdfs(u,d+1);vis[u]=0;} } }
int T2; set<int>* out; int len1;
void p2(int v,int d){ if(v==T2){ out->insert(len1+d); return;} for(int u:adj[v]) if(!vis[u]){vis[u]=1;p2(u,d+1);vis[u]=0;} }
int A,B,C,D;
void p1(int v,int d){ if(v==B){ if(!vis[C]&&!vis[D]){ len1=d; T2=D; vis[C]=1; p2(C,0); vis[C]=0; } return; }
  for(int u:adj[v]) if(!vis[u]&&u!=C&&u!=D){vis[u]=1;p1(u,d+1);vis[u]=0;} }
int main(){ string s; long tot=0, rigid=0, blocks=0;
  while(getline(cin,s)){ if(s.empty())continue; n=s[0]-63; for(int i=0;i<n;i++)adj[i].clear(); int k=0;
    for(int j=1;j<n;j++)for(int i=0;i<j;i++){int b=(s[1+k/6]-63)>>(5-k%6)&1;k++; if(b){adj[i].push_back(j);adj[j].push_back(i);}}
    vector<int> P; for(int i=0;i<n;i++) if(adj[i].size()==2) P.push_back(i); if(P.size()!=6) continue; tot++;
    bad=false; for(st=0;st<n&&!bad;st++){memset(vis,0,sizeof vis);vis[st]=1;cdfs(st,1);} if(bad) continue; blocks++;
    bool flex=false; int types=0;
    for(int a=0;a<6&&!flex;a++)for(int b=0;b<6&&!flex;b++)for(int c=a+1;c<6&&!flex;c++)for(int d=0;d<6&&!flex;d++){
      if(b==a||b==c||d==a||d==c||d==b) continue;
      A=P[a];B=P[b];C=P[c];D=P[d]; set<int> L; out=&L; memset(vis,0,sizeof vis); vis[A]=1; p1(A,0);
      if(L.empty()) continue; types++; int g=0,f=*L.begin(); for(int x:L) g=gcd(g,x-f); if(g==1||g==2) flex=true; }
    if(!flex){ rigid++; printf("RIGID n=%d types=%d %s\n",n,types,s.c_str()); } }
  fprintf(stderr,"6-port graphs %ld | C4/C8/C16-free blocks %ld | rigid %ld\n",tot,blocks,rigid); }
