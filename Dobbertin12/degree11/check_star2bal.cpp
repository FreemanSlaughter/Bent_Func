// Exact comparison for balanced rank six and the linear two-dimensional star.
#include<bits/stdc++.h>
using namespace std;
int x[6],p[1024],a[64];
const int L=7;
int qvals[L]={2,3,4,5,6,7,8};
struct Data{int j=32,f0=32,c0[L]={},c1[L]={};};
Data Bdat[4][1024];auto &dat=Bdat[0];
int wt(int a){return __builtin_popcount(a);}
int main(){
 x[5]=-1;for(int i=0;i<5;i++) for(int j=0;j<32;j++) if(j>>i&1)x[i]|=1u<<j;
 for(int i=0;i<6;i++)for(int j=0;j<(1<<i);j++)a[(1<<i)|j]=a[j]^x[i];
 int b=1;for(int i=1;i<5;i++)for(int j=i+1;j<=5;j++){int h=x[i-1]&x[j-1];for(int k=0;k<b;k++) p[b|k]=p[k]^h;b*=2;}
 for(int Q:{129,1}){
 for(int g=0;g<4;g++){auto &dat=Bdat[g];int t=x[4]^p[Q]^(Q==1?((g&1?x[2]:0)^(g&2?x[3]:0)):0);
 // Store all scalar estimates over the 64 possible affine corrections.
 for(int i=0;i<1024;i++){
    auto &D=dat[i];D=Data();
    for(int u:a){
        int y=p[i]^u;
        int r=wt(y&~t),s=wt(y&t);
        D.j=min(D.j,r+s);D.f0=min(D.f0,r);
        for(int z=0;z<L;z++){
          D.c0[z]=max(D.c0[z],(17-qvals[z])*s-14*r);
          D.c1[z]=max(D.c1[z],(32-4*qvals[z])*s-28*r);
        }
    }
 }
 }
 int count=0;
 // The three polars at the rank-two cells sum to zero.
 for(int i=0;i<1024;i++)for(int j=0;j<1024;j++){
    int m=i^j;
    int j1=(dat[i].j+dat[j].j+dat[m].j)*28;
    // The J zero cell also charges half of j1 from these three components.
    if(j1*3/2>1200)continue;
    for(int k=0;k<1024;k++)if(k<=(k^i)&&k<=(k^j)&&k<=(k^m)){
       array<int,7> B={i,j,m,k,k^i,k^j,k^m};
       int j0=0,f0=0;for(int u:B){j0+=dat[u].j*14;f0+=dat[u].f0*14;}
       int jcharge=max(896,j1+j0);
       int base=1200-jcharge-f0-28*(Bdat[1][i].f0+Bdat[2][j].f0+Bdat[3][m].f0);
       if(base<0)continue;
       int best=100000;
       for(int z=0;z<L;z++){
        int l=qvals[z];
        int loss=0;
        for(int u:B)loss+=dat[u].c0[z];
        loss+=Bdat[1][i].c1[z]+Bdat[2][j].c1[z]+Bdat[3][m].c1[z];
        int slack=1200-jcharge-16*4*(17-l)-48*4*(8-l)+1024/l+loss;
        best=min(best,slack);
       }
       if(best<0)continue;
       count++;
       // Only rank-two residual form and a narrow list of common polars.
       assert(Q==1&&i<=1&&j<=1);
       if(i==0&&j==0) assert(k==1);
       else assert(k==0||k==8||k==64||k==72);
       assert(k==0||k==1||jcharge>=1120);
       cout<<"residual row "<<Q<<" "<<i<<" "<<j<<" "<<k<<" J surcharge "<<jcharge<<endl;
    }
 }
 assert(count==(Q==1 ? 13 : 0));
 cout<<"residual form "<<Q<<" survivors "<<count<<endl;
 }
}
