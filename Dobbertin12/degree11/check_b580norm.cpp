#include "b580.hpp"
int main(){
 for(mode=0;mode<2;mode++){
 init();
 map<int,int> groups;
 for(int a=1;a<256;a++)for(int b=a+1;b<256;b++)if((a^b)>b)for(int c=b+1;c<256;c++)if(min({a^c,b^c,a^b^c})>c){
  int x=64,y=64;
  for(int i=0;i<8;i++){
   Bits f=aff[a+((i&1)<<8)]&aff[b+((i&2)<<7)]&aff[c+((i&4)<<6)];
   x=min(x,(int)(f&~A).count());
   y=min(y,(int)(f&~(A^P)).count());
  }
  int cost=2*x+y;
  groups[cost]++;
  if(cost<=49)cout<<mode<<" "<<cost<<" "<<a<<" "<<b<<" "<<c<<" "<<x<<" "<<y<<"\n";
 }
 cerr<<mode<<" ";for(auto [i,j]:groups)cerr<<i<<":"<<j<<" ";cerr<<endl;
 }
}
