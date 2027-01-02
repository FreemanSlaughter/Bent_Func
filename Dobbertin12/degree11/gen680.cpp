// Enumerate phase masks for T = delta(x)+delta(y)+u(z0*z1+z2*z3+M_k(x,y)).
// g has bit i*(i-1)/2+j for each product of bits i>j. Print one g per line.
// g++ -std=c++17 -O3 gen680.cpp -o gen680 && ./gen680 1 > masks.txt
#include <algorithm>
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <map>
#include <set>
#include <utility>
#include <vector>
using namespace std;
using Word = uint64_t;
using Mat = array<int,11>;  // images of linear forms in the coordinate basis
using Rows = array<int,3>;  // rows of a three by four matrix

const Mat id = {1,2,4,8,16,32,64,128,256,512,1024};
vector<Mat> gl, sp, projected;
int k;
Word crossMask;
map<int,Rows> classes;
int normal[4096];
vector<Word> res;
Word edge(int i,int j){
 if(i<j)swap(i,j);
 return i==j?0:Word(1)<<(i*(i-1)/2+j);
}
Word product(int a,int b){
 Word r=0;
 for(int x=a;x;x&=x-1)for(int y=b;y;y&=y-1)
   r^=edge(__builtin_ctz(x),__builtin_ctz(y));
 return r;
}
int applyMat(const Mat& m,int v){
 int r=0;
 for(;v;v&=v-1)r^=m[__builtin_ctz(v)];
 return r;
}
Mat compose(const Mat& m,Mat n){
 for(int &v:n)v=applyMat(m,v);
 return n;
}
Word moveMask(const Mat& m,Word w){
 Word r=0;
 for(int i=1;i<11;i++)for(int j=0;j<i;j++)
   if(w&edge(i,j))r^=product(m[i],m[j]);
 return r;
}
const Word q=edge(6,7)^edge(8,9);
int compress(Word w){
 // A contraction by u contains the extra cross terms.
 if(w&edge(6,7))w^=q^crossMask;
 int r=0;
 for(int i=0;i<20;i++)if(w&res[i])r|=1<<i;
 return r;
}
Word expand(int v){
 Word w=0;
 for(;v;v&=v-1)w^=res[__builtin_ctz(v)];
 return w;
}
int span(Rows a){
 int s=1;
 for(int r:a)for(int i=0;i<16;i++)if(s>>i&1)s|=1<<(i^r);
 return s;
}
int pack(Rows a){ return a[0]+16*a[1]+256*a[2]; }
int canon(Rows a){ return normal[pack(a)]; }
Rows change(const Mat& m,Rows a){
 for(int &v:a)v=applyMat(m,v<<6)>>6;
 return a;
}
Rows combine(const Mat& m,Rows a){
 Rows b={};
 for(int i=0;i<3;i++)for(int j=0;j<3;j++)if(m[i]>>j&1)b[j]^=a[i];
 return b;
}
Word coupling(Rows x,Rows y){
 Word n=0;
 for(int i=0;i<3;i++)n^=product(1<<i,x[i]<<6)^product(8<<i,y[i]<<6);
 return n;
}
pair<Rows,Rows> action(const Mat& m,Rows a,Rows b){
 Rows c={},d={};
 for(int i=0;i<3;i++){
  for(int v=m[i];v;v&=v-1){
   int j=__builtin_ctz(v);
   (j<3?c[j]:d[j-3])^=a[i];
  }
  for(int v=m[i+3];v;v&=v-1){
   int j=__builtin_ctz(v);
   (j<3?c[j]:d[j-3])^=b[i];
  }
 }
 return {c,d};
}
Mat lift(Mat m,Rows a,Rows b){
 auto [c,d]=action(m,change(m,a),change(m,b));
 Mat h=id;
 for(int i=0;i<2;i++){
  Rows from=i?d:c, to=i?b:a;
  auto it=find_if(gl.begin(),gl.end(),[&](const Mat& g){return combine(g,from)==to;});
  assert(it!=gl.end());
  for(int j=0;j<3;j++)h[3*i+j]=(*it)[j]<<(3*i);
 }
 return compose(h,m);
}
// Replace a finite matrix group by a generating subset. Applied separately
// to each kernel and to the stabilizer in the projected action.
vector<Mat> generators(const vector<Mat>& group){
 set<Mat> seen={id};
 vector<Mat> gens, el={id};
 for(auto &g:group)if(!seen.count(g)){
  gens.push_back(g);
  for(size_t i=0;i<el.size();i++)for(auto &a:gens){
   Mat f=compose(a,el[i]);
   if(seen.insert(f).second)el.push_back(f);
  }
 }
 assert(el.size()==group.size());
 return gens;
}
void init(){
 crossMask=0;
 for(int j=0;j<k;j++)crossMask^=edge(j,j+3);
 vector<Mat> block;
 for(int i=0;i<3;i++)for(int j=3;j<6;j++)res.push_back(edge(i,j));
 for(int i=0;i<6;i++)res.push_back(edge(i,10));
 for(int i=6;i<10;i++)for(int j=6;j<i;j++)if(edge(i,j)!=edge(6,7))res.push_back(edge(i,j));
 assert(res.size()==20);
 for(int a=0;a<16;a++)for(int b=0;b<16;b++)for(int c=0;c<16;c++){
  int s=span({a,b,c});

  if(s==255){
   Mat m=id;m[0]=a;m[1]=b;m[2]=c;
   bool kernel=true, upper=true;
   for(int j=0;j<k;j++)kernel&=m[j]==id[j],upper&=m[j]<(1<<k);
   for(int j=k;j<3;j++)upper&=m[j]==id[j];
   if(kernel)gl.push_back(m);
   if(upper)block.push_back(m);
  }
 }
 for(int a=1;a<16;a++)for(int b=1;b<16;b++)for(int c=1;c<16;c++)for(int d=1;d<16;d++){
  Mat m=id;m[6]=a<<6;m[7]=b<<6;m[8]=c<<6;m[9]=d<<6;
  if(moveMask(m,q)==q)sp.push_back(m);
 }
 assert(sp.size()==720);
 for(auto base:block)for(auto n:block){
  Mat m=base;
  for(int i=0;i<3;i++)m[3+i]=n[i]<<3;
  if(moveMask(m,crossMask)==crossMask){
   projected.push_back(m);
   for(int i=0;i<3;i++)swap(m[i],m[3+i]);
   projected.push_back(m);
  }
 }
 int orders[]={1,1,6,168},ker[]={168,24,4,1};
 assert(int(projected.size())==2*orders[k] && int(gl.size())==ker[k]);
 for(int a=0;a<16;a++)for(int b=0;b<16;b++)for(int c=0;c<16;c++){
  Rows v={a,b,c};int w=pack(v);
  for(auto &g:gl)w=min(w,pack(combine(g,v)));
  normal[pack(v)]=w;
  if(w==pack(v))classes[w]=v;
 }
 cerr<<"rank "<<k<<" kernel "<<gl.size()<<" projected "<<projected.size()<<" row classes "<<classes.size()<<'\n';
 for(auto m:gl)assert(moveMask(m,crossMask)==crossMask);
 for(auto m:projected)assert(moveMask(m,crossMask)==crossMask);
 for(auto m:sp)assert(moveMask(m,q)==q);
}
struct Action{
 int l[1024],r[1024];
 Action(const Mat& m,int shift){
  l[0]=shift;r[0]=0;
  for(int i=1;i<1024;i++){
   int j=__builtin_ctz(i);
   l[i]=l[i&(i-1)]^compress(moveMask(m,res[j]));
   r[i]=r[i&(i-1)]^compress(moveMask(m,res[j+10]));
  }
 }
 int operator()(int x)const{return l[x&1023]^r[x>>10];}
};
long long total=0,covered=0;
vector<char> done(1<<24);
long long seenPairs=0;
void run(Rows a,Rows b){
 int x=canon(a),y=canon(b);
 Word n=coupling(a,b);
 vector<Mat> stabilizer;
 long long start=seenPairs;
 for(auto z:sp){
  Rows ca=change(z,a),cb=change(z,b);
  for(auto &m:projected){
   auto [r,s]=action(m,ca,cb);
   int u=canon(r),v=canon(s);
   if(!done[(u<<12)|v])done[(u<<12)|v]=1,seenPairs++;
   if(u==x&&v==y)stabilizer.push_back(compose(z,m));
  }
 }
 assert(stabilizer.size()*(seenPairs-start)==sp.size()*projected.size());
 vector<Mat> gens;
 long long ways=1;
 for(int i=0;i<2;i++){
  Rows u=i?b:a;
  vector<Mat> kernel;
  for(auto g:gl)if(combine(g,u)==u)kernel.push_back(g);
  ways*=gl.size()/kernel.size();
  for(auto g:generators(kernel)){
   Mat m=id;
   for(int j=0;j<3;j++)m[3*i+j]=g[j]<<(3*i);
   gens.push_back(m);
  }
 }
 for(auto g:generators(stabilizer))gens.push_back(lift(g,a,b));
 vector<Action> actions;
 for(auto g:gens){
  assert(moveMask(g,n)==n && moveMask(g,q^crossMask)==(q^crossMask));
  actions.emplace_back(g,0);
 }
 // z -> z+c(u+1) acts by translations on the x*u, y*u entries.
 // The z*u terms produced by the z quadratic disappear modulo contractions.
 for(int i=6;i<10;i++){
  Mat m=id;m[i]^=1<<10;
  int shift=compress(moveMask(m,n));
  if(shift)actions.emplace_back(id,shift);
 }
 long long ct=0;
 vector<char> seen(1<<20);
 vector<int> orbit;
 for(int root=0;root<1<<20;root++)if(!seen[root]){
  cout<<(n^expand(root))<<'\n';
  ct++;
  orbit.clear();orbit.push_back(root);seen[root]=1;
  for(size_t i=0;i<orbit.size();i++){
   int t=orbit[i];
   for(auto &f:actions){
    int s=f(t);
    if(!seen[s])seen[s]=1,orbit.push_back(s);
   }
  }
 }
 total+=ct;covered+=ways*(seenPairs-start);
 cerr<<x<<" "<<y<<" class pairs "<<seenPairs-start<<" couplings "<<ways*(seenPairs-start)
     <<" residual generators "<<actions.size()<<" masks "<<ct<<'\n';
}
int main(int argc,char **argv){
 assert(argc==2 && argv[1][0]>='0' && argv[1][0]<='3' && !argv[1][1]);
 k=argv[1][0]-'0';
 ios::sync_with_stdio(false);cin.tie(nullptr);
 init();

 for(auto [x,a]:classes)for(auto [y,b]:classes)
   if(!done[(x<<12)|y])run(a,b);
 assert(seenPairs==int(classes.size()*classes.size()) && covered==(1<<24));
 cerr<<"Couplings "<<covered<<" masks "<<total<<'\n';
}
