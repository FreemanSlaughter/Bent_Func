// Derivative spectrum bounds on the nine-bit core and each hyperplane.
// Standard input uses the census704.py model format with a leading tag.
#include <bits/stdc++.h>
using namespace std;
int pc(int i){return __builtin_popcount(i);}
int par(int i){return pc(i)&1;}
int rank2(vector<int> v){
    int D[10]={},r=0;
    for(int u:v)while(u){
       int i=__builtin_ctz(u);
       if(D[i]) u^=D[i];
       else { D[i]=u;r++;break; }
    }
    return r;
}
int main(int argc,char**argv){
 string line;
 while(getline(cin,line)){
    istringstream in(line);
    string tag;int d;
    in>>tag>>d;assert(d==9);
    int T[512]={};
    for(int m;in>>m;)for(int x=0;x<512;x++) T[x]^=(x&m)==m;
    int full=0,half[512]={},polar[512][9]={};
    for(int h=0;h<512;h++){
        auto f=[&](int x){return T[x]^T[x^h];};
        for(int i=0;i<9;i++)for(int j=0;j<9;j++)polar[h][i]|=(f(0)^f(1<<i)^f(1<<j)^f((1<<i)^(1<<j)))<<j;
        int image[512]={};
        for(int i=0;i<9;i++)for(int j=0;j<(1<<i);j++)image[j+(1<<i)]=image[j]^polar[h][i];
        bool used[512]={};for(int j:image)used[j]=true;
        int r=__builtin_ctz(count(used,used+512,true));assert(!(r%2));
        full+=512>>(r/2);
        for(int a=1;a<512;a++)if(!par(a&h))half[a]+=256>>(r/2-used[a]);
    }
    auto floorwt=[](int bound,int size){
        int w=size/2;
        while(w>=4&&(size-2*w+8)*(size-2*w+8)<=bound)w-=4;
        return w;
    };
    // For nine bits use the common residue of sign sums modulo 16.
    int mu=floorwt(full,512),k=128;
    auto wh=[&](){
        int w[512];
        for(int i=0;i<512;i++)w[i]=1-2*T[i];
        for(int s=1;s<512;s*=2)for(int i=0;i<512;i++)if(!(s&i)){
           int a=w[i],b=w[i^s]; w[i]=a+b;w[i^s]=a-b;
        }
        return vector<int>(w,w+512);
    };
    auto w=wh();int rem=(512-w[0])/2%8;
    mu+=(8+rem-mu%8)%8;
    int nil=0,pi[512]={},rho=10000;
    for(int a=1;a<512;a++){
       pi[a]=floorwt(half[a],256); k=min(k,pi[a]);
       // A quadratic 7-space would give a linear factor on some 8-space.
       int first=__builtin_ctz(a),b[8],j=0;
       for(int i=0;i<9;i++)if(i!=first)b[j++]=(1<<i)^((a>>i&1)<<first);
       auto contract=[&](int u,int v){
           int t=0;for(int i=u;i;i&=i-1)t^=polar[v][__builtin_ctz(i)];
           return t;
       };
       vector<int> M;
       int A[8][8]={};
       for(int i=0;i<8;i++)for(int j=0;j<8;j++)
         for(int l=0;l<8;l++)A[i][j]|=par(contract(b[i],b[j])&b[l])<<l;
       for(int i=0;i<8;i++)for(int j=0;j<i;j++)for(int l=0;l<j;l++)
         for(int m=0;m<l;m++){
           int v=((A[i][j]>>l&1)<<m)|((A[i][j]>>m&1)<<l)|
                 ((A[i][l]>>m&1)<<j)|((A[j][l]>>m&1)<<i);
           if(v)M.push_back(v);
         }
       if(rank2(M)<8)nil++;
    }
    for(int a=1;a<512;a++)for(int b=a+1;b<512;b++)
      rho=min(rho,pi[a]+pi[b]+pi[a^b]);
    if(argc>1){
       assert(string(argv[1])=="--levels");
       if(!nil)continue;
       assert(rho>=128 && mu>=144);
       for(int a=1;a<512;a++)for(int b=a+1;b<512;b++)if((a^b)>b){
          int r=pi[a]+pi[b]+pi[a^b];
          for(int i=0;i<4;i++){
             int s=1-2*(i&1),t=1-2*(i>>1);
             int z=(512+w[0]+s*w[a]+t*w[b]+s*t*w[a^b])/8;
             int cap=1920-8*((1236+3*z+7)/8);
             if(cap>=max(3*r,480))
                cout<<tag<<" "<<a<<" "<<b<<" "<<i<<" "<<z<<" "<<r<<" "<<cap<<"\n";
          }
       }
       continue;
    }
    cout<<tag<<" "<<mu<<" "<<k<<" "<<nil<<" "<<rho<<" "<<full<<"\n";
 }
}
