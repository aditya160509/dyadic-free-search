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
#include <map>
#include <numeric>
using namespace std;
int n; vector<int> adj[32]; bool vis[32]; int st; bool bad;
void cdfs(int v,int d){ if(bad)return; for(int u:adj[v]){ if(u==st&&d>=3){ if(d==4||d==8||d==16){bad=true;return;} } else if(!vis[u]&&u>st&&d<16){vis[u]=1;cdfs(u,d+1);vis[u]=0;} } }
int T2; set<int>* out; int len1;
void p2(int v,int d){ if(v==T2){ out->insert(len1+d); return;} for(int u:adj[v]) if(!vis[u]){vis[u]=1;p2(u,d+1);vis[u]=0;} }
int A,B,C,D;
void p1(int v,int d){ if(v==B){ if(!vis[C]&&!vis[D]){ len1=d; T2=D; vis[C]=1; p2(C,0); vis[C]=0; } return; }
  for(int u:adj[v]) if(!vis[u]&&u!=C&&u!=D){vis[u]=1;p1(u,d+1);vis[u]=0;} }
int main(){ string s; long tot=0, rigid=0, blocks=0, linked=0,rigidT=0,both=0,oneOnly=0,none=0,single=0,singleRigid=0; map<int,long> gh,fg; long fullBoth=0,fullRig=0;
  while(getline(cin,s)){ if(s.empty())continue; n=s[0]-63; for(int i=0;i<n;i++)adj[i].clear(); int k=0;
    for(int j=1;j<n;j++)for(int i=0;i<j;i++){int b=(s[1+k/6]-63)>>(5-k%6)&1;k++; if(b){adj[i].push_back(j);adj[j].push_back(i);}}
    vector<int> P; for(int i=0;i<n;i++) if(adj[i].size()==2) P.push_back(i); if(P.size()!=6) continue; tot++;
    bad=false; for(st=0;st<n&&!bad;st++){memset(vis,0,sizeof vis);vis[st]=1;cdfs(st,1);} if(bad) continue; blocks++;
    // Ring use fixes a 3|3 split of the ports (left triple, right triple). W_6 needs, for EVERY split,
    // a flexible type with {a,c} in the left triple and {b,d} in the right triple (9 pair choices x 2 pairings).
    auto flexType=[&](int a,int c,int b,int d){ A=P[a];B=P[b];C=P[c];D=P[d]; set<int> L; out=&L; memset(vis,0,sizeof vis); vis[A]=1; p1(A,0);
      if(L.empty()) return false; int g=0,f=*L.begin(); for(int x:L) g=gcd(g,x-f); return g==1||g==2; };
    auto gof=[&](int a,int c,int b,int d){ A=P[a];B=P[b];C=P[c];D=P[d]; set<int> L; out=&L; memset(vis,0,sizeof vis); vis[A]=1; p1(A,0);
      if(L.empty()) return -1; int g=0,f=*L.begin(); for(int x:L) g=gcd(g,x-f); return g; };
    for(int m=0;m<64;m++){ if(__builtin_popcount(m)!=3||!(m&1)) continue;
      vector<int> Lt,Rt; for(int i=0;i<6;i++) (m>>i&1?Lt:Rt).push_back(i);
      for(int x=0;x<3;x++)for(int y=x+1;y<3;y++)for(int u=0;u<3;u++)for(int v=u+1;v<3;v++){
        int g1=gof(Lt[x],Lt[y],Rt[u],Rt[v]), g2=gof(Lt[x],Lt[y],Rt[v],Rt[u]);
        { set<int> U; for(int sw=0;sw<2;sw++){ A=P[Lt[x]];C=P[Lt[y]];B=P[sw?Rt[v]:Rt[u]];D=P[sw?Rt[u]:Rt[v]]; set<int> L; out=&L; memset(vis,0,sizeof vis); vis[A]=1; p1(A,0); U.insert(L.begin(),L.end()); }
          if(g1>=0&&g2>=0){ int g=0,f=*U.begin(); for(int z:U) g=gcd(g,z-f); int o=g; while(o&&o%2==0) o/=2; fullBoth++; if(g==0||o>1){ fullRig++; fg[g]++; } } }
        auto F=[](int g){return g==1||g==2;};
        for(int g:{g1,g2}) if(g>=0){ linked++; if(!F(g)){ rigidT++; gh[g]++; } }
        if(g1>=0&&g2>=0){ both++; if(F(g1)!=F(g2)) oneOnly++; if(!F(g1)&&!F(g2)) none++; }
        else if((g1>=0)!=(g2>=0)){ single++; int g=g1>=0?g1:g2; if(!F(g)) singleRigid++; } } } }
  fprintf(stderr,"blocks %ld | linked types %ld rigid %ld | pair-choices both-linked %ld: one-flexible-only %ld none %ld | one-linked %ld rigid %ld | rigid g:",blocks,linked,rigidT,both,oneOnly,none,single,singleRigid);
  for(auto&[g,c]:gh) fprintf(stderr," %d:%ld",g,c); fprintf(stderr," | FULL both-pairings sets %ld, odd-rigid %ld:",fullBoth,fullRig); for(auto&[g,c]:fg) fprintf(stderr," %d:%ld",g,c); fprintf(stderr,"\n"); }
