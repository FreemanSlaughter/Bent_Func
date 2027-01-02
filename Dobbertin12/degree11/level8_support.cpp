#include<bits/stdc++.h>
using namespace std;
using ll=unsigned long long;
int t[16],r,N,m;
unordered_set<ll> seen;
ll pack(int t[]){ll k=0;for(int i=0;i<N;i++)k=(k<<4)|t[i];return k;}
vector<vector<int>> gens;
int dot(int x,int y){return __builtin_parity(x&y);}
void trial(){
 ll key=pack(t);
 if(seen.count(key))return;
 int a[4]={};
 for(int i=0;i<N;i++)if(t[i]&1)for(int j=0;j<r;j++)if(i>>j&1)a[j]^=i;
 for(int y=1;y<N;y++){
  int h=0;
  for(int j=0;j<r;j++)h|=dot(a[j],y)<<j;
  if(h==0)return;
 }
 vector<ll>ls={key};seen.insert(key);
 for(int i=0;i<ls.size();i++){
  for(auto &p:gens){
   ll k=0;
   for(int j:p)k=(k<<4)|((ls[i]>>(4*(N-1-j)))&15);
   if(seen.insert(k).second)ls.push_back(k);
  }
 }
 vector<int> bits(r,0);
 int n=0;
 for(int i=0;i<N;i++)for(int j=0;j<t[i];j++,n++){
  for(int h=0;h<r;h++)bits[h]|=((i>>h)&1)<<n;
 }
 vector<int> b;
 for(int v=0;v<(1<<(m-1));v++){
  if(__builtin_parity(v))continue;
  bool ok=true;
  for(int u:bits)if(dot(u,v))ok=false;
  if(ok)b.push_back(v);
 }
 vector<int> p;
 while(b.size()>1){
  int v=b[1],w=0;
  for(int y:b)if(dot(y,v)){w=y;break;}
  assert(w);p.push_back(v);p.push_back(w);
  vector<int> c;
  for(int y:b)if(!dot(y,v)&&!dot(y,w))c.push_back(y);
  b=c;
 }
 assert(p.size()==8);
 vector<int>x;
 for(int i=0;i<m;i++){
  int y=0;for(int j=0;j<8;j++)if(p[j]>>i&1)y|=1<<j;
  x.push_back(y);
 }
 if(set<int>(x.begin(),x.end()).size()!=m)return;
 for(int i=0;i<256;i++){
  auto y=x;bool ok=true;
  for(auto &v:y){v^=i;if(dot(v,(v>>1)&85)!=dot(i,(i>>1)&85))ok=false;}
  if(ok){
   cout<<m<<" "<<dot(i,(i>>1)&85);
   for(int v:y)cout<<" "<<v;
   cout<<endl;return;
  }
 }
}
void rec(int i,int s,int n){
 if(n==0){if(!s)trial();return;}
 if(n==1){if(s>=i)t[s]++,trial(),t[s]--;return;}
 for(int j=i;j<N;j++)t[j]++,rec(j,s^j,n-1),t[j]--;
}
int main(){for(r=0;r<=4;r+=2){
 m=10+r;N=1<<r;
 seen.clear();gens.clear();
 for(int i=0;i<r;i++)for(int j=0;j<=r;j++)if(i!=j){
  vector<int> p;
  for(int v=0;v<N;v++)p.push_back(v^((j==r||(v>>j&1))<<i));
  gens.push_back(p);
 }
 memset(t,0,sizeof t);t[0]++;
 for(int i=0;i<r;i++)t[1<<i]++;
 rec(0,N-1,9);
 cerr<<m<<" column multisets in orbits "<<seen.size()<<endl;
}}
