// Check the M weights 256 and 768, see b572labels.md.
#include "b572.hpp"
long long tries[2][4],late[2][4];int best[2][4],bd[2][4];
constexpr int qpolar=262042401;
bool simple(int g){return g==0||g==qpolar;}
long long n768=0;
void test(int g){
 align(g);
 for(int b:{0,1}){
  auto& r=V[b][0];
  if(!simple(g^b^1))assert(r[0].first>=24);
  else assert(r[0].first==10 && r[1].first>=54 && r[0].second==((1-b)*259^(g>1?511:0)));
 }
 for(int j:{0,1})for(int l=0;l<4;l++){
   int t[4],n=0,u=0;
   for(int i=0;i<4;i++){
    t[i]=j^(i==l);
    n+=120+16*t[i];u+=120+16*(t[i]^(i==2));
   }
   // m=768. Delta is independent of the special affine slope.
   int d768=64*(120+16*t[2]);
   for(int w:W[1][t[2]])d768-=16*max(0,abs(w)-16);
   assert(d768>=2496);
   int h768=0;
   for(int i:{0,1,3})h768+=V[i>>1][1-t[i]][0].first;
   int cap768=152*n+63232-112*572-16*768-96*(1024-u);
   for(auto [s,a]:V[1][t[2]]){
    if(224*(s+h768)+d768>cap768)break;
    n768++;
    assert(n==528 && l==2 && (simple(g)||simple(g^1)));
    assert(s+h768==68 && a==((!simple(g))*259^(g>1?511:0)));
   }
   // m=256. Visit affine corrections on three ordinary labels.
   int p=(n+u-256)/2;
   int budget=152*n+63232-112*572-16*256-96*u;
   int m=0,I[3],labs[3]={0,1,3};
   for(int i:labs)m+=V[i>>1][t[i]][0].first;
   if(224*(m+10)>budget)continue;
   auto go=[&](auto&& self,int h,int k)->void{
    if(h<3){
     int i=labs[h];
     auto& vv=V[i>>1][t[i]];
     for(auto [c,s]:vv){
       int k1=k+c-vv[0].first;
       if(224*(k1+10)>budget)break;
       I[h]=s;self(self,h+1,k1);
     }return;
    }
    tries[j][l]++;
    int delta=64*p;
    for(int x=0;x<256;x++){
     int a=W[0][t[0]][x^(I[0]&255)],b=W[0][t[1]][x^(I[1]&255)],c=W[1][t[3]][x^(I[2]&255)];
     for(int z:{a+b+c,a+b-c,a-b+c,a-b-c})delta-=4*max(0,abs(z)-16);
    }
    assert(delta>=0);
    int room=budget-224*(k+10)-delta;
    if(room>=0){
     best[j][l]=max(best[j][l],room);late[j][l]++;
     if(room>=192*max(0,64-k))bd[j][l]++;
     assert(room<=1744 && (simple(g)||simple(g^1)));
     int last=V[1][1-t[2]][0].first;
     if(224*(last-10)<=room){
      assert(j==1 && l==3 && simple(g)&&k==54);
      assert(I[0]==(g?255:0) && I[1]==I[0] && I[2]==(g?511:0));
      assert(room==1696);
     }else assert(j==0 && l==2 && k==44 && room==1744 && last==24);
    }
   };
   go(go,0,m);
 }
}
int main(){
 init();
 auto reps=graphs();
 assert(reps.size()==15808);
 for(int g:reps)test(g);
 for(int j:{0,1})for(int l=0;l<4;l++){
  cout<<496+32*j<<" "<<l<<" "<<tries[j][l]<<" "<<late[j][l]<<" "<<best[j][l]<<endl;
  assert(bd[j][l]==0 && late[j][l]==(l==2+j?2:0));
 }
 assert(n768==4);
 cout<<"Weight 768, H vanishes off L, remaining records "<<n768<<endl;
}
