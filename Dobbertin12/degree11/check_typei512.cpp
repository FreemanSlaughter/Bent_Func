// Write records to standard output for check_typei512.py. Bit order z,u,a,b,c,d,e, then four free bits.
#include <bits/stdc++.h>
using namespace std;
int B[128][128],H[21][128],base[2048],r[2048],ct;
int mono(int a,int b){int j=0,t=0;for(int i=0;i<7;i++)for(int k=0;k<i;k++,j++)t|=(((a>>i&b>>k)^(a>>k&b>>i))&1)<<j;return t;}
void form(int k,int l,vector<int> v,int g){
 int A[128];
 for(int x=0;x<128;x++){
 int val=base[x];for(int m=g;m;m&=m-1)val^=H[__builtin_ctz(m)][x];
 A[x]=val;
 }
 for(int x=0;x<2048;x++){
 int y=x>>7,w=A[x&127];for(int i=0;i<k;i++,y>>=2)w^=(y&3)==3;
 for(int i=0;i<l;i++)w^=(y>>i)&B[v[i]][x&127];
 r[x]=1-2*w;
 }
 for(int i=1;i<2048;i*=2)for(int a=0;a<2048;a+=2*i)for(int j=0;j<i;j++){
 int x=r[a+j],y=r[a+j+i];r[a+j]=x+y;r[a+j+i]=x-y;
 }
 int c[65]={},a=0;for(int x:r){assert(x%32==0);c[abs(x)/32]++;}
 int left=1137;for(int i=64;i;i--){a+=min(c[i],left)*i;left-=min(c[i],left);}
 ct++; if(a<4*(226+36+32))return;
 cout<<k<<' '<<l<<' '<<g;for(int x:v)cout<<' '<<x;
 cout<<" :";for(int i=1;i<=64;i++)if(c[i])cout<<" "<<i<<"."<<c[i];cout<<" : ";
 // Four times the transforms on four parallel nine-flats. First nonzero recovers rank.
 auto pair=[&](int a,int b){
  int done=0,u[4]={};
  for(int x=0;x<2048&&done<4;x++){
   int t=r[x],s=r[x^a],p=r[x^b],q=r[x^a^b],f[4]={t+s+p+q,t-s+p-q,t+s-p-q,t-s-p+q};
   for(int j=0;j<4;j++)if(!u[j]&&f[j]){u[j]=12-__builtin_ctz(abs(f[j]));done++;}
  }
   assert(done==4); for(int val:u)cout<<val-1;
 };
 pair(1,2);
 for(int i:{1,2})for(int j=1;j<=3;j++)for(int b=0;b<2;b++)pair(i,(j<<(i==1?4:2))|(b*(3-i)));
 cout<<'\n';
}
void visit(int k,int l,vector<int>&v,vector<int>&U){
 if(v.size()<l){
  for(int i=(v.empty()?1:v.back()+1);i<128;i++){
   bool ok=true;for(int x:U)if((x^i)<i){ok=false;break;}
   if(!ok)continue;
   int n=U.size();for(int j=0;j<n;j++)U.push_back(U[j]^i);v.push_back(i);visit(k,l,v,U);v.pop_back();U.resize(n);
  }return;
 }
 // Remove quadratic changes from shears in the coupled bits and translations of q.
 int piv[21]={};auto add=[&](int f){while(f){int j=__builtin_ctz(f);if(!piv[j]){piv[j]=f;return;}f^=piv[j];}};
 for(int x:v)for(int i=1;i<128;i*=2)add(mono(x,i));
 for(int i=1;i<128;i*=2){
  int f=0;for(int m:{13,50,67})if(m&i){int a=(m^i)&-(m^i);f^=mono(a,m^i^a);}add(f);
 }
 int all=0;for(int j=0;j<21;j++)if(!piv[j])all|=1<<j;
 for(int m=all;;m=(m-1)&all){form(k,l,v,m);if(!m)break;}
}
int main(){
 for(int x=0;x<128;x++){
 for(int i=0;i<128;i++)B[i][x]=__builtin_parity(i&x);
 for(int m:{13,50,67})base[x]^=(m&x)==m;
 int j=0;for(int i=0;i<7;i++)for(int k=0;k<i;k++)H[j++][x]=x>>i&x>>k&1;
 }
 for(int k=0;k<=2;k++)for(int l=max(0,2-2*k);l<=4-2*k;l++){
 vector<int>v,w={0};ct=0;visit(k,l,v,w);cout<<"# "<<k<<" "<<l<<" "<<ct<<"\n";
 }
}
