#pragma once
#include <bits/stdc++.h>
using namespace std;
using U=uint64_t;
int p[16][16],sq[16],qu[16],cu[16],inv[16],tr[16];
void init(){
 for(int i=0;i<16;i++)for(int j=0;j<16;j++){
  int a=i,b=j,r=0;
  while(b){if(b&1)r^=a;b>>=1;a<<=1;if(a&16)a^=19;}
  p[i][j]=r;
  if(r==1)inv[i]=j;
 }
 for(int i=0;i<16;i++)sq[i]=p[i][i],cu[i]=p[sq[i]][i];
 for(int i=0;i<16;i++)qu[i]=sq[sq[i]],tr[i]=i^sq[i]^qu[i]^sq[qu[i]];
 assert(inv[2]==9&&find(cu,cu+16,2)==cu+16);
}
using Vec=array<int,3>;
int dot(Vec a,Vec b){return p[a[0]][b[0]]^p[a[1]][b[1]]^p[a[2]][b[2]];}
Vec cross(Vec a,Vec b){Vec r;for(int i=0;i<3;i++){int j=(i+1)%3,k=(i+2)%3;r[i]=p[a[j]][b[k]]^p[a[k]][b[j]];}return r;}
Vec tovec(int x){return {x&15,(x>>4)&15,x>>8};}
Vec sc(Vec a,int s){for(auto &x:a)x=p[x][s];return a;}
struct C{
 int m[3][3];
 C(U code){
  for(int k=0;k<9;k++)m[k%3][(k%3+1+k/3)%3]=(code>>(k*4))&15;
 }
 // C = xyz + sum m_ij x_i^2 x_j
 Vec grad(Vec a){
  Vec r;
  for(int i=0;i<3;i++)r[i]=p[a[(i+1)%3]][a[(i+2)%3]]^p[m[0][i]][sq[a[0]]]^p[m[1][i]][sq[a[1]]]^p[m[2][i]][sq[a[2]]];
  return r;
 }
 int operator()(Vec a){return dot(grad(a),a);}
};
