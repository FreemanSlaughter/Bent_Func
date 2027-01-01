// Cover the sparse parity supports up to affine equivalence.
#include<bits/stdc++.h>
using namespace std;
int wt(int a){return __builtin_popcount(a);}
using A=array<int,11>;
A rows;int d;
long long counts[11],tests[11];
int key(int a){return (wt(a)<<11)+a;}
int lo(int a){return a&-a;}
int canonical(int m,const A &cells){
 int z=0,offset=0;
 for(int c:cells){if(!c)break;z|=((1<<wt(c&m))-1)<<offset;offset+=wt(c);}
 return z;
}
A refine(int p,const A& cells){
 int j=0;A z{};
 for(int c:cells){if(!c)break;
   if(c&p)z[j++]=c&p;
   if(c&~p)z[j++]=c&~p;
 }
 return z;
}
bool improve(A &w,int at,int k,const A &cells){
 if(at==k)return false;
 int target=key(rows[at]),tie=0;
 for(int j=at;j<k;j++){
  if(wt(w[j])>wt(rows[at]))continue;
  int y=canonical(w[j],cells);
  if(key(y)<target)return true;
  if(key(y)==target)tie|=1<<j;
 }
 if(at+1==k)return false;
 for(;tie;tie&=tie-1){
   int j=__builtin_ctz(tie);
   swap(w[at],w[j]);
   if(improve(w,at+1,k,refine(w[at],cells)))return true;
   swap(w[at],w[j]);
 }
 return false;
}
bool better(int k,const A& cells){
 A w=rows;
 if(improve(w,0,k,A{2047}))return true;
 for(int i=0;i<k;i++)for(int p:cells){
   if(!p)break;
   if(!(p&rows[i]))continue;
   w=rows;
   for(int j=0;j<k;j++)if(j!=i&&(w[j]&p))w[j]^=rows[i]^lo(p);
   if(improve(w,0,k,A{2047}))return true;
 }
 return false;
}
bool pass(){
 int piv[10]={},r=0;
 for(int i=0;i<d;i++){
  int z=1<<i;
  for(int j=0;j<d;j++) z^=__builtin_parity(rows[i]&rows[j])<<j;
  while(z){
   int j=__builtin_ctz(z);if(!piv[j]){piv[j]=z;r++;break;}
   z^=piv[j];
  }
 }
 return r==d-1;
}
void rec(int k,A cells,int accum);
void addrow(int k,A cells,int accum,int m){
 if(wt(m)<3||wt(m)%2==0)return;
 if(k&&(key(m)<=key(rows[k-1])))return;
 tests[k]++;
 rows[k]=m;
 A next=refine(m,cells);
 if(k==d-1&&!pass())return;
 if(better(k+1,next))return;
 counts[k]++;
 rec(k+1,next,accum^m);
}
void rec(int k,A cells,int accum){
 if(k==d){
   for(int i=0;i<d;i++)cout<<rows[i]<<(i+1==d?'\n':' ');
   return;
 }
 if(k==d-1){if(canonical(accum,cells)==accum)addrow(k,cells,accum,accum);return;}
 for(int v=0;v<2048;){
    addrow(k,cells,accum,v);
    int p=0;for(int c:cells){
     if((v&c)==c){p|=c;continue;}
     v=(v&~p)+lo(c&~v);
     break;
    }
    if(p==2047)break;
 }
}
int main(int argc,char**argv){
 assert(argc==2);d=atoi(argv[1])-11;assert(d==1||d==3||d==5||d==7);rec(0,A{2047},2047);
 assert(counts[d-1]==(d==1?1:d==3?3:d==5?44:7111));
}
