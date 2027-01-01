#include "b580.hpp"
long long ntest;int best=1000000;
void run(Bits a,Bits b,vector<int> U,int cost){
 Bits words[2]={a,b};
 vector<pair<int,int>>V[2];int W[2][256];int mn[2]={256,256};
 for(int h:{0,1})for(int x=0;x<256;x++){
  int d=((words[h]^aff[x])&~Q).count();d=min(d,136-d);mn[h]=min(d,mn[h]);
  V[h].emplace_back(d,x);W[h][x]=Q[x]*(1-2*words[h][x]);
 }
 if(224*2*(mn[0]+mn[1])+cost*192+1024>24256)return;
 for(int h:{0,1})transform(W[h]);
 int k[4];
 auto go=[&](auto&&self,int j,int c)->void{
  if(j<4){
   for(auto [q,h]:V[j/2]){
    int s=c+q-mn[j/2];if(224*s+cost*192+1024>24256)continue;
    k[j]=h;self(self,j+1,s);
   }return;
  }
  for(int v:U)for(int e=0;e<16;e++)if(wt(e)%2){
   int n=0;for(int i=0;i<4;i++)n+=(Q^aff[v+((e>>i&1)<<8)]).count();
   if(n!=528)continue;
   int delta=0;ntest++;
   for(int x=0;x<256;x++)if(x<(x^v)){
    int s[4];
    for(int i=0;i<4;i++)s[i]=(W[i/2][x^k[i]]+(1-2*(e>>i&1))*W[i/2][x^k[i]^v])/2;
    for(int w=0;w<8;w++){
     int t=s[0];for(int i=1;i<4;i++)t+=(1-2*(w>>(i-1)&1))*s[i];
     int r=abs(t);r=min(r,abs(r-32));delta+=r*r;
    }
   }
   int excess=delta/16+224*c+192*cost-24256;
   best=min(excess,best);
   if(excess<=0)cout<<"FAIL "<<mode<<" "<<c<<" "<<v<<" "<<e<<" "<<excess<<endl;
  }
 };
 go(go,0,2*(mn[0]+mn[1]));
}
int main(){
for(mode=0;mode<=1;mode++){
 init();best=1000000;ntest=0;
 for(int i=1;i<256;i++)for(int j=i+1;j<256;j++)if((i^j)>j){
   Bits f=aff[i]&aff[j];int cost=64;
   for(int k=0;k<4;k++)cost=min(cost,(int)((f^(k&1?aff[i]:aff[0])^(k&2?aff[j]:aff[0])^(k==3?aff[256]:aff[0]))&~(A^P)).count());
   if(cost>46)continue;
   for(int g:mode?vector<int>{63,16384,16447}:vector<int>{63}){
    Bits a=A^quad(g);
    run(a,a^P^f,{i,j,i^j},max(36,cost));
   }
 }
 cout<<mode<<" "<<ntest<<" "<<best<<endl;
}
}
