// Exact residual slope and affine-target comparison for full1088.md.
#include <bits/stdc++.h>
using namespace std;
using U=unsigned;
int wt(U x){return __builtin_popcount(x);}
U Aff[64],word[1024],T[8];
int W[1024][32],m[1024],offp[1024],r,q;
int rank2(int a){return m[a]==0?0:m[a]==8?1:2;}
int qt(int p){return 10*rank2(p)+rank2(p^q);}
const int Z=9999999;
struct Tbl{short low,prices[64];};
Tbl mul[8][1024][32][2];
void init(){
 for(int x=0;x<32;x++) {
 for(int i=0;i<64;i++)if(__builtin_parity(x&i)^(i>>5))Aff[i]|=1u<<x;
 for(int p=0;p<1024;p++){
 int k=0;for(int i=0;i<5;i++)for(int j=i+1;j<5;j++,k++) if((p>>k&1)&&(x>>i&1)&&(x>>j&1))word[p]^=1u<<x;
 }}
 for(int p=0;p<1024;p++){
 m[p]=32;
 for(int i=0;i<32;i++){
 int a=wt(word[p]^Aff[i]); W[p][i]=min(a,32-a); if(m[p]>W[p][i]){m[p]=W[p][i];offp[p]=i;}
 }}
}
void tab(int a,int p){
 int hi[64];
 for(int l=0;l<64;l++){
 U z=word[p]^Aff[l]; hi[l]=7*(wt(z&~T[0])-wt(z&T[0]))+21*m[p];
 }
 for(int k=0;k<32;k++)for(int s=0;s<2;s++){
 int minc=Z;
 auto& tbl=mul[a][p][k][s];
 int val[32];
 for(int l=0;l<32;l++){
 val[l]=Z;
 for(int b:{0,32}){
 U x=word[p]^Aff[l^b],active=T[a],K=Aff[k^s*32];
 val[l]=min(val[l],14*wt(~active&x)+10*wt(active&~x)+12*wt(active&(K^x)));
 }
 minc=min(minc,val[l]);
 }
 tbl.low=30000;
 for(int l=0;l<32;l++){
 int v=minc+7*(16-m[p]);
 for(int b=0;b<32;b++)if(W[p][l^b^offp[p]]<16)v=min(v,val[b]);
 for(int z:{l,l+32})tbl.low=min<int>(tbl.low,tbl.prices[z]=hi[z]+v);
 }
 }
}
map<tuple<int,string,int>,int> res;
void solve(array<int,8>P,string name){
 for(int k=0;k<32;k++)for(int t=0;t<16;t++){
 int base=2*(1568+7*(88+wt(T[0]))+14*wt(T[0]))+12*wt(T[0]&~Aff[k^32*(t>>3)]);
 Tbl* arr[8];int low=0;
 for(int i=1;i<8;i++){
 auto* l=arr[i]=&mul[i][P[i]][k][__builtin_parity(t&i)^(t>>3)];low+=l->low;
 }
 if(base+low>6528)continue;
 auto idx=make_tuple(wt(T[0]),name,k?2:t==8?0:1);
 int& best=res[idx];if(!best)best=6529;
 if(base+low>=best)continue;
 int n2=base+low-arr[1]->low-arr[2]->low-arr[3]->low;
 int n3=base-n2;
 for(int x=0;x<64;x++){
 int v=n2+arr[1]->prices[x];
 if(v+arr[2]->low+arr[3]->low>=best)continue;
 for(int y=0;y<64;y++){
 int u=v+arr[2]->prices[y]+arr[3]->prices[x^y];
 if(u>=best)continue;
 for(int z=0;z<64;z++)best=min(best,u+n3+arr[4]->prices[z]+arr[5]->prices[x^z]+arr[6]->prices[y^z]+arr[7]->prices[x^y^z]);
 }
 }
 }
}

using Row=array<int,8>;
map<Row,string> setup(){
 vector<int> D;
 for(int p=0;p<1024;p++)if(qt(p)==r||qt(p)==11||qt(p)==10*r)D.push_back(p);
 set<Row> sub;
 for(int x:D)for(int y:D)for(int z:D){
 Row P={0,x,y,x^y,z,x^z,y^z,x^y^z};sort(P.begin(),P.end());sub.insert(P);
 }
 map<Row,string> data;
 for(auto W:sub){
 string name;vector<int> h;
 for(int i=1;i<8;i++)h.push_back(qt(W[i]));
 sort(h.begin(),h.end());
 for(int x:h){if(x<10)name+="0";name+=to_string(x);}
 if(r==1&&!(set<string>{"01010111111111","01101011111111","01111111111111","01111111111212","01111111112121","10111111111111","11111111111111","11111111111121"}.count(name)))continue;
 if(r==2&&name!="02111111112020")continue;
 set<int>A(W.begin(),W.end());
 for(int x:A)for(int y:A)for(int z:A){
 Row P={0,x,y,x^y,z,x^z,y^z,x^y^z};auto S=P;sort(S.begin(),S.end());if(S==W)data[P]=name;
 }
 }
 return data;
}
void affine_check(){
 // Independent F comparison in residual rank two and polar span zero.
 int best=Z,zero=Z;
 for(int i=0;i<64;i++)for(int j=0;j<64;j++)for(int z=0;z<64;z++)
   zero=min(zero,14*wt((Aff[i]|Aff[j]|Aff[z])^T[0]));
 for(int k=0;k<32;k++)for(int t=0;t<16;t++){
 int e=1568+7*(88+wt(T[0]))+zero+6*wt(T[0]&~Aff[k^32*(t>>3)]);
 for(int a=1;a<8;a++){
 U K=Aff[k^32*(__builtin_parity(a&t)^(t>>3))]; int lo=Z;
 for(U l:Aff)lo=min(lo,7*wt(l&~T[a])+5*wt(T[a]&~l)+6*wt(T[a]&(l^K)));
 e+=lo;
 }
 best=min(best,e);
 }
 assert(best+448>3264);
 cout<<"Affine residual, active "<<wt(T[0])<<", price before J extras "<<best<<"\n";
}
void test(int c,map<Row,string>&data){
 set<int>D;
 for(auto &[P,name]:data)for(int i:P)D.insert(i);
 for(int a=0;a<8;a++){
 if(r==1)T[a]=word[1]^Aff[(a^c)*4+32];
 else T[a]=word[129]^Aff[16*((a^c)&1)+32*(((a^c)&6)!=6)];
 }
 if(r==1)affine_check();
 for(int a=1;a<8;a++)for(int p:D)tab(a,p);
 for(auto &[P,name]:data)solve(P,name);
}
int main(){
 init();for(r=1;r<=2;r++){
 q=r==1?1:129;
 auto data=setup();map<string,int>count;
 for(auto&[P,name]:data)count[name]++;
 for(auto&[n,v]:count)cout<<n<<" "<<v<<endl;
 for(int c=0;c<8;c++)test(c,data);
 }
 for(auto&[i,v]:res)assert(v>6528);
 cout<<"All mixed and higher-span profiles excluded.\n";
}
