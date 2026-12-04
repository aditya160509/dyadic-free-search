static inline int quadall(int i,int j,int k,int l){ int r[4]={i,j,k,l};
  int tp[2]={1,3}; int idx[4]={0,1,2,3}; sort(idx,idx+4,[&](int x,int y){return pi[r[x]]<pi[r[y]];});
  auto partner0=[&](int a,int b,int c,int d){return a==0?b:b==0?a:c==0?d:c;};
  int bp[2]={partner0(idx[0],idx[1],idx[2],idx[3]),partner0(idx[1],idx[2],idx[3],idx[0])};
  int c=0; for(int s=0;s<2;s++)for(int q=0;q<2;q++) if(tp[s]!=bp[q])c++; return c;}
