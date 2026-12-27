#ifdef NDEBUG
#error "The certificate requires enabled assertions."
#endif
#include "plane.hpp"
#include "distance.h"
using E=Engine<12>;
using Q=E::Q;
int main(){
 init();
 int t=0,b=0;for(int i=0;i<16;i++){
  if((i^qu[i])==1)t=i;
  if(i>1&&qu[i]==i)b=i;
 }
 assert(t*b);
 static E eng;
 ofstream out("profiles.bin",ios::binary); unsigned char vals[262144];
 Q h[18];for(int x=0;x<4096;x++){
  Vec v=tovec(x);
  for(int i=0;i<3;i++){
   int y=p[v[i]][qu[v[(i+1)%3]]];
   for(int j=0;j<4;j++)if(tr[p[y][1<<j]])h[4*i+j].set(x);
   int z=p[t][p[v[i]][qu[v[i]]]];
   if(tr[z])h[12+2*i].set(x);if(tr[p[b][z]])h[13+2*i].set(x);
  }
 }
 U code,points,stab,size,mass,id;
 int peak=0;
 unsigned __int128 count=0;
 while(cin>>code>>points>>stab>>size>>mass>>id){
  C f(code);
  Q a;
  for(int x=0;x<4096;x++)if(tr[f(tovec(x))])a.set(x);
  E::Array A;int maxv=0,w=0,freq=0,n=0;
  for(int j=0;j<262144;j++){
   if(j)a=a^h[bit(j)];
   int val=eng.transform(a,A);
   assert(val%16==0); vals[j^(j>>1)]=val/16;
   if(val>=maxv){
    if(val>maxv){
     maxv=val;w=j^(j>>1);n=0;
     freq=0;while(A.x[freq]!=val)freq++;
    }
    for(int m=0;m<4096;m++)n+=A.x[m]==val;
   }
  }
  out.write((char*)vals,262144); out.flush();
  if(maxv>peak){count=0;peak=maxv;}
  if(maxv==peak)count+=(unsigned __int128)n*size*4096;
  cout<<id<<" "<<code<<" peak "<<maxv<<" h "<<w<<" freq "<<freq<<" cnt "<<n<<" global "<<peak<<" d "<<(4096-peak)/2<<" cpu "<<clock()/1e6<<endl;
 }
 string s;do{s+=char('0'+count%10);count/=10;}while(count);reverse(s.begin(),s.end());
 cerr<<"peak "<<peak<<" distance "<<(4096-peak)/2<<" nearest "<<s<<endl;
}
