#define main prior_main
#include "check_r10moment464.cpp"
#undef main
int main(){
 auto polys=graph::enumerate();setup();
 int cnt=0;
 assert(polys.size()==194369);
 set<pair<U,int>> expected={{0,0},{0,1024},{17592186044415ull,255},{17592186044415ull,1279}};
 for(U p:polys){
  bits s=word(p);U R[56],W[56];
  int k=inv(s,R,W);
  if(k>=28){
   cout<<p<<" rank "<<56-k<<endl;cnt++;
   for(int n=0;n<2048;n++){
    bits a=s;for(int z=n;z;z&=z-1)a^=L[first(z)];
    int r=rk(a,0,28,56);
    if(r<=28)assert(expected.erase({p,n})==1);
    if(r<=28)cout<<"tiny "<<p<<" "<<n<<" "<<r<<endl;
   }
  }
 }
 assert(cnt==11 && expected.empty());
 cout<<"count "<<cnt<<endl;
}
