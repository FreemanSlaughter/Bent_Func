// m=256, 768 and small W at m=512. See b580.md.
#include "b580.hpp"
int pat(int e){return mode?0:e%2;}
void test(int g){

 for(int j:{0,1})for(int l=0;l<4;l++){
   int t[4],n=0,u=0;
   for(int i=0;i<4;i++){
    t[i]=j^(i==l);
    n+=120+16*t[i];u+=120+16*(t[i]^(i==3));
   }
   int d768=64*(120+16*t[3]);
   for(int w:W[pat(3)][t[3]])d768-=16*max(0,abs(w)-16);
   int h768=0;
   for(int i:{0,1,2})h768+=V[pat(i)][1-t[i]][0].first;
   int cap768=152*n+63232-112*580-16*768-96*(1024-u);
   for(auto [s,a]:V[pat(3)][t[3]]){
    if(224*(s+h768)+d768>cap768-192*5)continue;
    cerr<<mode<<" 768 "<<g<<" "<<n<<" "<<l<<" "<<s<<" "<<h768<<" "<<a<<" "<<(cap768-224*(s+h768)-d768)<<endl;
   }
   int p=(n+u-256)/2;
   int budget=152*n+63232-112*580-16*256-96*u-192*5;
   int m=0,I[3];
   for(int i:{0,1,2})m+=V[pat(i)][t[i]][0].first;
   if(224*(m+10)>budget)continue;
   auto go=[&](auto&& self,int h,int k)->void{
    if(h<3){
     auto& vv=V[pat(h)][t[h]];
     for(auto [c,s]:vv){
       int k1=k+c-vv[0].first;
       if(224*(k1+10)>budget)continue;
       I[h]=s;self(self,h+1,k1);
     }return;
    }
    int delta=64*p;
    for(int x=0;x<256;x++){
     int a=W[0][t[0]][x^(I[0]&255)],b=W[pat(1)][t[1]][x^(I[1]&255)],c=W[0][t[2]][x^(I[2]&255)];
     for(int z:{a+b+c,a+b-c,a-b+c,a-b-c})delta-=4*max(0,abs(z)-16);
    }
    int room=budget-224*(k+10)-delta;
    assert(room<0);if(room>=0){
     int last=V[pat(3)][1-t[3]][0].first;
     cerr<<mode<<" 256 "<<g<<" "<<n<<" "<<l<<" "<<k<<" "<<last<<" "<<room<<" "<<I[0]<<" "<<I[1]<<" "<<I[2]<<endl;
    }
   };
   go(go,0,m);
 }
}

long long cnt[2][16],np[2][16],late[2][16],tries[2][16];
int main(int argc,char**argv){mode=atoi(argv[1]);
 init();auto reps=graphs(); int largest[2]={};cerr<<"Class "<<mode<<" orbit count "<<reps.size()<<endl;
 for(int z:reps){
  align(z);test(z);
  for(int k:{0,1}){
   auto &r=V[0][k];
   int v=r[0].first;
   assert(v>=(mode?(k?14:16):(k?20:10)));
   if(!k && v<24){
    assert(mode?(v==16||v==18):v==10);
    for(int i=1;i<512;i++)assert(r[i].first>=50);
    cerr<<"low "<<mode<<" "<<z<<" "<<v<<" "<<r[0].second<<endl;
   }
   int D=64*(120+16*k);for(int w:W[0][k])D-=16*max(0,abs(w)-16);
   assert(D>=(mode?2752:2496));
  }
  for(int h:{0})for(int m=0;m<16;m++)if(wt(m)%2==0){
   int u=480+16*wt(m),cap=(152*528-1024+63232-112*580-16*512-96*u-192*5)/224;
   int c=0;
   auto get=[&](int i)->WList&{return V[mode?0:(i%2)][(m>>i)&1];};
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
      budget[v][eps]=152*t+63232-112*580-16*512-96*u-192*5;
    }
   }
   auto go=[&](auto&& self,int a,int i)->void{
    if(i<4){
     auto&r=get(i);
     for(auto [s,mm]:r){
      int k=a+s-r[0].first;if(k>cap)continue;
      mask[i]=mm;self(self,k,i+1);
     }
     return;
    }
    cnt[h][m]++;
    for(int v=1;v<(h?4:256);v++)for(int eps=0;eps<16;eps++)if(wt(eps)%2){
      int room=budget[v][eps]-224*a;
      if(room<1024)continue;
      tries[h][m]++;
      int delta=0;
      for(int x:pts[v]){ if(delta>16*room)break;
       int s[4];for(int l=0;l<4;l++){
        auto&t=W[mode?0:(l%2)][m>>l&1];int y=x^(mask[l]&255);
        s[l]=(t[y]+(1-2*(eps>>l&1))*t[y^v])/2;
       }
       for(int w=0;w<8;w++){
        int b=s[0];for(int j=1;j<4;j++)b+=s[j]*(1-2*(w>>(j-1)&1));
        int t=min(abs(b),abs(abs(b)-32)); delta+=t*t;
       }
      }
      if(delta>16*room)continue;assert(delta%16==0);delta/=16;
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
for(int m=0;m<16;m+=1)if(wt(m)%2==0)cerr<<mode<<" "<<m<<" "<<np[0][m]<<" "<<cnt[0][m]<<" "<<tries[0][m]<<" "<<late[0][m]<<endl;
}