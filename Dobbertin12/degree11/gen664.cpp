// Enumerate phase masks for T = delta(x)+delta(y)+u(z0*z1+z2*z3).
// g has bit i*(i-1)/2+j for each product of bits i>j. Print one g per line.
// g++ -std=c++17 -O3 gen664.cpp -o gen664 && ./gen664 > masks.txt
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
using Pair = pair<int,int>; // two 16-bit sets of vectors
const Mat id = {1,2,4,8,16,32,64,128,256,512,1024};
vector<Mat> gl, sp;
map<int,Rows> subspaces;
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
 if(w&edge(6,7))w^=q;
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
Rows reduced(int s){
 Rows a={};
 int i=0;
 for(int x=1;x<16;x++)if((s>>x&1)&&!(span(a)>>x&1))a[i++]=x;
 assert(span(a)==s);
 return a;
}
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
Mat lift(Mat m,Rows a,Rows b,bool flip){
 for(int i=0;i<2;i++){
  Rows from=change(m,i?b:a), to=(i^flip)?b:a;
  auto it=find_if(gl.begin(),gl.end(),[&](const Mat& g){return combine(g,from)==to;});
  assert(it!=gl.end());
  for(int j=0;j<3;j++)m[3*i+j]=(*it)[j]<<(3*(i^flip));
 }
 return m;
}
// Replace a finite matrix group by a generating subset. Applied separately
// to each kernel and to the projected stabilizer on the z-space and swap.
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
 for(int i=0;i<3;i++)for(int j=3;j<6;j++)res.push_back(edge(i,j));
 for(int i=0;i<6;i++)res.push_back(edge(i,10));
 for(int i=6;i<10;i++)for(int j=6;j<i;j++)if(edge(i,j)!=edge(6,7))res.push_back(edge(i,j));
 assert(res.size()==20);
 for(int a=0;a<16;a++)for(int b=0;b<16;b++)for(int c=0;c<16;c++){
  int s=span({a,b,c});
  if(!subspaces.count(s))subspaces[s]=reduced(s);
  if(s==255){
   Mat m=id;m[0]=a;m[1]=b;m[2]=c;gl.push_back(m);
  }
 }
 for(int a=1;a<16;a++)for(int b=1;b<16;b++)for(int c=1;c<16;c++)for(int d=1;d<16;d++){
  Mat m=id;m[6]=a<<6;m[7]=b<<6;m[8]=c<<6;m[9]=d<<6;
  if(moveMask(m,q)==q)sp.push_back(m);
 }
 assert(subspaces.size()==66 && gl.size()==168 && sp.size()==720);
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
void run(Rows a,Rows b,set<Pair>& done){
 int x=span(a),y=span(b);
 Word n=coupling(a,b);
 vector<Mat> stabilizer;
 size_t start=done.size();
 for(auto m:sp){
  int u=span(change(m,a)),v=span(change(m,b));
  done.emplace(u,v);done.emplace(v,u);
  if(u==x&&v==y)stabilizer.push_back(m);
  if(u==y&&v==x){
   for(int i=0;i<3;i++)swap(m[i],m[i+3]);
   stabilizer.push_back(m);
  }
 }
 assert(stabilizer.size()*(done.size()-start)==1440);
 vector<Mat> gens;
 long long ways=1;
 for(int i=0;i<2;i++){
  Rows u=i?b:a;
  vector<Mat> kernel;
  for(auto g:gl)if(combine(g,u)==u)kernel.push_back(g);
  ways*=168/kernel.size();
  for(auto g:generators(kernel)){
   Mat m=id;
   for(int j=0;j<3;j++)m[3*i+j]=g[j]<<(3*i);
   gens.push_back(m);
  }
 }
 for(auto g:generators(stabilizer))gens.push_back(lift(g,a,b,g[0]==8));
 vector<Action> actions;
 for(auto g:gens){
  assert(moveMask(g,n)==n && moveMask(g,q)==q);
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
 total+=ct;covered+=ways*(done.size()-start);
 cerr<<x<<" "<<y<<" subspace pairs "<<done.size()-start<<" couplings "<<ways*(done.size()-start)
     <<" residual generators "<<actions.size()<<" masks "<<ct<<'\n';
}
int main(){
 ios::sync_with_stdio(false);cin.tie(nullptr);
 init();
 set<Pair> done;
 for(auto [x,a]:subspaces)for(auto [y,b]:subspaces)
   if(!done.count({x,y}))run(a,b,done);
 assert(done.size()==66*66 && covered==(1<<24));
 cerr<<"Couplings "<<covered<<" masks "<<total<<'\n';
}
