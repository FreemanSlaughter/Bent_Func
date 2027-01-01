// See zeroj548.md. Mask convention agrees with switchzero548.md.
#include<bits/stdc++.h>
using namespace std;
#include "channel532.hpp"
using B=unsigned long long;
int wt(B a){return __builtin_popcountll(a);}
int main(){
 B L=0,dd=0,c[128]{};
 for(int e=0;e<64;e++){
   B b=1ULL<<e;int w=wt(e);
   if(!(w&2))L|=b;
   if(w==1||w==4||w==6)dd|=b;
   for(int i=0;i<128;i++)if(dot(e+64,i))c[i]|=b;
 }
 int np=0,tables=0,best=INT_MAX;
 for(int a=1;a<=63;a++)for(int j=1;j<=63;j++)if(a!=j){
    B inner=0,outer=dd&~L;
    int hits=0;
    for(B x:c){
       B z=(dd^(c[a]&c[j])^x)&L;
       if(wt(z)==3)inner=z,hits++;
       else assert(wt(z)>3);
    }
    if(!hits)continue;
    assert(hits==1);np++;
    for(int v:{1,3})for(int b:{0,1})for(int a0:{0,64})for(int h:{0,1}){
       B D[16],R[16],M[16];
       int n=0,I=0,Q[16],s[16],ell[16],pair[16];vector<int> at;
       for(int y=0;y<16;y++){
          s[y]=b^dot(v,y);ell[y]=s[y]^h;
          Q[y]=(wt(y)+1)/2%2;
          R[y]=Q[y]?~c[a+a0]:c[a+a0];
          M[y]=s[y]?~L:L;D[y]=s[y]?inner:outer;
          n+=wt(R[y]^M[y]);I+=wt(D[y]&~R[y]);
       }
       if(n!=528)continue;
       for(int r:{0,1}){
          at.clear();
          for(int y=0;y<16;y++){
             pair[y]=ell[y]&(Q[y]^r);
             if(pair[y])at.push_back(y);
          }
          if(at.size()!=2)continue;
          for(int w:at){
             tables++;
             int J=0;
             for(int y=0;y<16;y++){
                B k=(pair[y]?c[j]:0)^(w==y?~0ULL:0);
                J+=wt(D[y]&k&~R[y]);
             }
             best=min(best,416+I-8*J);
          }
       }
    }
 }
 cout<<"Rank-two descriptions "<<np<<", tables "<<tables<<", least E "<<best<<endl;
 assert(np==336&&tables==2688&&best==426);
 int count=0,ntest=0,mincost=INT_MAX;
 vector<int> inner;
 for(int i=0;i<128;i++)if(wt((dd^c[i])&L)==7)inner.push_back(i);
 assert(inner.size()==8);
 for(int a:inner)for(int b:inner)if(a!=b)for(int v:{1,3})for(int k:{0,16})
 for(int h=1;h<16;h++)if(h!=v)for(int j:{0,64}){
    int n=0,I=0;
    Vec u{};
    for(int y=0;y<16;y++){
       int s=dot(y+16,v+k),r=dot(y,h),g=s&r;
       B R=c[((a^b)&63)^j^(64*((wt(y)+1)/2%2))];
       B M=s?~L:L;
       B D=(s?dd^c[r?b:a]:dd)&~M;
       n+=wt(M^R);I+=wt(D&~R);
       for(int e=0;e<64;e++)if(((~M&R)>>e)&1)
         u[64*y+e]=1-2*(g^int((D>>e)&1));
    }
    if(n!=528)continue;
    count++;
    if(384+I>424)continue;
    ntest++;
    int delta=64*264-4*fw(u.data());
    mincost=min(mincost,32*(384+I+276-780)+delta);
 }
 cout<<count<<" "<<ntest<<" "<<mincost<<endl;
 assert(mincost>0);
}
