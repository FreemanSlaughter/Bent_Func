// Enumerate K at m=512 and d=0, then pipe into check_b572dual.py.
#include "b572.hpp"
long long cnt[2][16],np[2][16],late[2][16],tries[2][16];
int main(){
 init();auto reps=graphs();assert(reps.size()==15808); int largest[2]={};
 for(int z:reps){
  align(z);
  for(int h:{0,1})for(int m=0;m<16;m++)if(wt(m)%2==0){
   int u=480+16*wt(m),cap=(152*528+63232-112*572-16*512-96*u-192*(h?23:7))/224;
   int c=0;
   auto get=[&](int i)->WList&{return V[h?0:(i>>1)][(m>>i)&1];};
   for(int i=0;i<4;i++)c+=get(i)[0].first;
   if(c>cap)continue;
   np[h][m]++;
   int mask[4];vector<int> pts[256];int n[256][16]={};int budget[256][16]={};
   for(int v=1;v<(h?4:256);v++){
    for(int i=0;i<256;i++)if(i<(i^v))pts[v].push_back(i);
    for(int eps=0;eps<16;eps++)if(wt(eps)%2){
      int t=0;
      for(int i=0;i<4;i++)t+=(Q^aff[v+(((m^eps)>>i&1)<<8)]).count();
      assert(t==496||t==528);
      n[v][eps]=t;
      budget[v][eps]=152*t+63232-112*572-16*512-96*u-192*(h?23:7);
    }
   }
   auto go=[&](auto&& self,int a,int i)->void{
    if(i<4){
     auto&r=get(i);
     for(auto [s,mm]:r){
      int k=a+s-r[0].first;if(k>cap)break;
      mask[i]=mm;self(self,k,i+1);
     }
     return;
    }
    cnt[h][m]++;
    for(int v=1;v<(h?4:256);v++)for(int eps=0;eps<16;eps++)if(wt(eps)%2){
      int room=budget[v][eps]-224*a;
      if(room<0)continue;
      tries[h][m]++;
      int delta=32*(n[v][eps]+u-512);
      for(int x:pts[v]){
       int s[4];for(int l=0;l<4;l++){
        auto&t=W[h?0:(l>>1)][m>>l&1];int y=x^(mask[l]&255);
        s[l]=(t[y]+(1-2*(eps>>l&1))*t[y^v])/2;
       }
       for(int w=0;w<8;w++){
        int b=s[0];for(int j=1;j<4;j++)b+=s[j]*(1-2*(w>>(j-1)&1));
        delta-=4*max(0,abs(b)-16);
       }
      }
      assert(delta>=0);
      if(delta<=room){
       largest[h]=max(largest[h],room-delta);
       cout<<z<<" "<<h<<" "<<m<<" "<<a<<" "<<n[v][eps]<<" "<<v<<" "<<eps<<" "<<room-delta;
       for(int mm:mask)cout<<" "<<mm;cout<<"\n";late[h][m]++;
      }
    }
   };
   go(go,c,0);
  }
 }
 assert(largest[0]==2880 && largest[1]==5376);
}
