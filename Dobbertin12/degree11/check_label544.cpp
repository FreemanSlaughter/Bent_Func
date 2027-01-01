#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
int L[16],A[64],Q[64],G[64],cost[128],Min;
vector<int> op[2];
int parity(int x,int f){return dot(x,f)^(f>>6);}
int form(int x,int p){int z=0,k=0;for(int i=0;i<6;i++)for(int j=0;j<i;j++,k++)z^=(x>>i)&(x>>j)&(p>>k);return z&1;}
int cand=0,mn=1000000,done[2]={};
int slope[16],word[16];
int delta(int b){Vec U{};for(int e:op[b])for(int y=0;y<64;y++)U[e*64+y]=(1-Q[y])*(1-2*(G[y]^parity(y,word[e])));return 64*36*op[b].size()-4*fw(U.data());}
void even(int at,int cap){
 if(at==10){done[0]++;
 cap-=delta(0); if(cap<0)return;done[1]++;
 return;}
 int e=op[0][at];for(int d=0;d<128;d+=64){word[e]=slope[e]+d;int c=cap-224*(cost[word[e]]-Min);if(c>=0)even(at+1,c);}
}
int main(){
 for(int e=0;e<16;e++){int k=__builtin_popcount(e);L[e]=(k==0||k>=3);op[L[e]].push_back(e);}
 for(int y=0;y<64;y++){int k=__builtin_popcount(y);A[y]=(k==0||k>=5);Q[y]=(k+1)/2%2;}
 for(int p=0;p<32768;p++){
 for(int y=0;y<64;y++)G[y]=A[y]^form(y,p);
 for(int u=0;u<128;u++){cost[u]=0;for(int y=0;y<64;y++)cost[u]+=Q[y]*(G[y]^parity(y,u));}
 int im=min_element(cost,cost+128)-cost;Min=cost[im];assert(Min>=3);if(Min>5)continue;
 assert(Min==3||Min==5);int nxt=Min==3?9:7;for(int u=0;u<128;u++)if(u!=im)assert(cost[u]>=nxt);
 if(Min==3){fill(word,word+16,im);for(int e:op[1])for(int u=0;u<128;u++)if(cost[u]<=9){word[e]=u;mn=min(mn,delta(1));cand++;word[e]=im;}}
 for(int k=0;k<=2;k++)for(int z=0;z<(k?64:1);z++){
 if(k&&z==0)continue;
 for(int e=0;e<16;e++)slope[e]=(im%64)^((k&&((k==2)^(e%2)))?z:0);
 even(0,21120-16*224*Min);
 }
 }
 cout<<cand<<' '<<mn<<' ';for(auto v:done)cout<<v<<' ';cout<<endl;assert(cand==4032&&mn==5248&&done[0]==115472&&!done[1]);
}
