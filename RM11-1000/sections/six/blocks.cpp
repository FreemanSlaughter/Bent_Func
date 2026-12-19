// Enumerate marked six-bit blocks compatible with the projected defects.
// Build with g++ -O3 -std=c++20 -march=native blocks.cpp -o blocks
#include <bit>
#include <cassert>
#include <iostream>
#include <map>
#include <array>
#include <vector>
#include <algorithm>
#include <cstdlib>
using namespace std;
using U=unsigned long long;
#ifdef NDEBUG
#error Enable assertions
#endif
int q(int x){return popcount(unsigned(x&(x>>1)&21))%2;}
int mate(int x){return ((x&21)<<1)|((x&42)>>1);}
int chi(int x){return 1-2*q(x);}
int character(int x){return 1-2*int(popcount(unsigned(x))%2);}
U mon(int a){
    U v=0;
    for(int i=0;i<64;i++) if((i&a)==a) v|=1ULL<<i;
    return v;
}
vector<int> O,N;
int H[64][64];
void fw(int *W){
    for(int d=1;d<64;d*=2) for(int i=0;i<64;i++) if(!(i&d)){
        int u=W[i],v=W[i+d];
        W[i]=u+v; W[i+d]=u-v;
    }
}
vector<U> cubics(int two){
    // Eliminate the coefficients of a cubic p given its restriction to O.
    U pivot[64]={},back[64]={},mask=0;
    vector<U> kernel;
    for(int i:O) mask|=1ULL<<i;
    for(int a=0;a<64;a++) if(popcount(unsigned(a))<=3){
        U v=mask&mon(a),s=1ULL<<a;
        while(v){
            int j=countr_zero(v);
            if(!pivot[j]){pivot[j]=v;back[j]=s;break;}
            v^=pivot[j];s^=back[j];
        }
        if(!v) kernel.push_back(s);
    }
    U t=two?3:0,base=0;
    while(t){
        int j=countr_zero(t);
        assert(pivot[j]);
        t^=pivot[j];base^=back[j];
    }
    assert(kernel.size()==7);
    vector<U> choices={base},out;
    for(U n:kernel){
        int k=int(choices.size());
        for(int i=0;i<k;i++)choices.push_back(choices[i]^n);
    }
    for(U n:choices){
        U bits=0;
        while(n){
            int a=countr_zero(n);
            if(popcount(unsigned(a))==3) bits^=mon(63^mate(a));
            n&=n-1;
        }
        out.push_back(bits);
    }
    sort(out.begin(),out.end());
    out.erase(unique(out.begin(),out.end()),out.end());
    assert(out.size()==64);
    return out;
}
int s[64],W[64],S[64],B[64],pool[64],count_pool;
map<array<int,3>,long long> totals;
void extend(int k,int size,int start,int a,int b){
    if(size==k){
        for(int i:O) if(S[i]+4*B[i]!=(i==0?a:i==1?b:0))return;
        int n3=0;
        for(int i:N){
            int z=S[i]+4*B[i];
            if(z%16||abs(6*(z/16)-2*B[i])>16)return;
            if(abs(z)==48){
                n3++;
                if(k==2&&a==32) assert(abs(6*(z/16)-2*B[i])==14);
            }
            if(k==4&&a==0&&b==0){
                assert(B[i]%4==0 && z==8*B[i]);
            }
        }
        if(k==4&&a==0&&b==0) for(int i:O) assert(B[i]%4==0);
        if(k==2&&a==32) assert(n3==1&&B[0]==2);
        totals[{k,a,b}]++;
        return;
    }
    for(int i=start;i<=count_pool-(k-size);i++){
        int x=pool[i];
        for(int j=0;j<64;j++)B[j]+=s[x]*H[x][j];
        extend(k,size+1,i+1,a,b);
        for(int j=0;j<64;j++)B[j]-=s[x]*H[x][j];
    }
}
int main(){
    vector<U> quads={0};
    for(int i=0;i<64;i++){
        (q(i)?N:O).push_back(i);
        for(int j=0;j<64;j++)H[i][j]=character(i&mate(j));
        if(popcount(unsigned(i))==2){
            int n=int(quads.size());
            for(int j=0;j<n;j++)quads.push_back(quads[j]^mon(i));
        }
    }
    for(int two=0;two<2;two++) for(U c:cubics(two)) for(U g:quads){
        int raw[64],twisted[64],base[64];
        for(int x=0;x<64;x++){
            raw[x]=base[x]=1-2*int(((c^g)>>x)&1);
            twisted[x]=raw[x]*chi(x);
        }
        fw(raw);fw(twisted);
        for(int l=0;l<64;l++){
            if(twisted[l]>-16) continue;
            for(int i=0;i<64;i++){
                s[i]=base[i]*character(l&i);
                S[i]=raw[mate(i)^l];
                W[i]=twisted[mate(i)^l];
                B[i]=1;
            }
            for(int a=two?-16:-32;a<=32;a+=32)
            for(int b=two?-16:0;b<=16;b+=32)
            for(int k=1;k<=6;k++){
                if((W[0]-4*k)%8 || abs(a+b-4*W[0]-176)>16*(k-1))continue;
                count_pool=0;
                for(int x=1;x<64;x++){
                    int v=s[x]*(a+b*H[x][1]-4*chi(x)*W[x])-176;
                    if(abs(v)<=16*(k-1))pool[count_pool++]=x;
                }
                if(count_pool>=k-1)extend(k,1,0,a,b);
            }
        }
    }
    for(auto [key,n]:totals)cout<<key[0]<<" "<<key[1]<<" "<<key[2]<<" "<<n<<'\n';
}
