#include <cassert>
// Polujan-Pott 5.2. Symmetric graph enumeration, C++17.
// Coordinate j is bit j. Symplectic pairs are (j,13-j).
#include <iostream>
#include <string>
#include <algorithm>
#include <cstdint>
#include <array>
using namespace std;
constexpr int m=7, n=2*m;
int T[1<<n][n]; // contracted by a vector, then a unit vector
int idx(int v){return __builtin_ctz(v);}
int row(int a,int b){
    int z=0;
    for(;b;b&=b-1) z^=T[a][idx(b)];
    return z;
}
int bit(int w,int i){return (w>>i)&1;}
int rankform(int a){
    int piv[n]={},r=0;
    for(int x:T[a]){
        while(x){
            int &p=piv[idx(x)];
            if(!p){p=x;r++;break;}
            x^=p;
        }
    }
    return r;
}
int proj[m], duals[m], basis[m], pairmask[m][m];
uint64_t spaces,accounted,bad;
bool extend(int pos,int v){
    for(int j=0;j<pos;j++) for(int k=0;k<j;k++)
        if(__builtin_parity(v&pairmask[j][k]))return false;
    for(int j=0;j<pos;j++) pairmask[pos][j]=row(basis[j],v);
    basis[pos]=v;
    return true;
}
// Kernel basis first, then a lift of each row of the projection.
// Entries of the symmetric matrix below the diagonal are already known.
void graph(int j,int d){
    assert(j>=0 && j<=d && d<=m);
    if(j==d){bad++;accounted++;return;}
    int v=proj[j];
    for(int i=0;i<j;i++)
        if(basis[m-d+i]&duals[j])v^=duals[i];
    for(int b=0;b<(1<<(d-j));b++){
        int w=v;
        for(int c=b;c;c&=c-1) w^=duals[j+idx(c)];
        if(extend(m-d+j,w))graph(j+1,d);
        else accounted+=1ULL<<((d-j-1)*(d-j)/2);
    }
}
int dual(int i){return 1<<(n-1-i);}
// Enumerate all projection spaces in reduced row echelon form.
void projections(int piv,int j,int d){
    if(j<d){
        int p=dual(idx(duals[j]));
        int avail=((1<<m)-p) & ~piv;
        for(int c=avail;;c=(c-1)&avail){
            proj[j]=p|c;
            projections(piv,j+1,d);
            if(!c)break;
        }
        return;
    }
    spaces++;
    int pos=0;
    for(int k=0;k<m;k++)if(!bit(piv,k)){
        int w=dual(k);
        for(int i=0;i<d;i++) if(bit(proj[i],k))w^=duals[i];
        if(!extend(pos++,w)){accounted+=1ULL<<(d*(d+1)/2);return;}
    }
    graph(0,d);
}
bool verify(uint64_t seed,array<int,3> expected,string coeffs=""){
    cout<<(coeffs.empty()?"114 variables, seed ":"58 variables, block ")<<seed<<"\n";
    for(auto& v:T)fill(v,v+n,0);
    int nr=0;
    string hex(91,'0');
    for(int i=0;i<n;i++)for(int j=i+1;j<n;j++)for(int k=j+1;k<n;k++){
        seed^=seed<<13; seed^=seed>>7; seed^=seed<<17;
        int coeff=seed&1;
        if(!coeffs.empty()){
            char c=coeffs.at(90-nr/4);
            coeff=bit(c<='9'?c-'0':c-'a'+10,nr%4);
        }
        if(coeff){
            hex[90-nr/4]+=1<<(nr%4);
            T[1<<i][j]|=1<<k;T[1<<j][i]|=1<<k;
            T[1<<i][k]|=1<<j;T[1<<k][i]|=1<<j;
            T[1<<k][j]|=1<<i;T[1<<j][k]|=1<<i;
        }
        ++nr;
    }
    for(char& c:hex)c="0123456789abcdef"[c-'0'];
    cout<<"lex triple coefficients, first = low bit\n"<<hex<<"\n";
    int count[n+1]={};
    for(int a=1;a<(1<<n);a++){
        if(a&(a-1))for(int j=0;j<n;j++)
            T[a][j]=T[a&(a-1)][j]^T[a&-a][j];
        count[rankform(a)]++;
    }
    cout<<"contraction ranks";
    for(int r=0;r<=n;r++) if(count[r]) cout<<" "<<r<<"="<<count[r];
    cout<<endl;
    spaces=accounted=bad=0;
    for(int piv=0;piv<(1<<m);piv++){
        int d=0;
        for(int i=0;i<m;i++)if(bit(piv,i))duals[d++]=dual(i);
        projections(piv,0,d);
    }
    uint64_t target=1;
    for(int i=1;i<=m;i++)target*=1+(1<<i);
    cout<<"projection spaces "<<spaces<<", Lagrangians accounted for "<<accounted
        <<", vanishing "<<bad<<endl;
    if(!coeffs.empty()) return accounted==target && !bad && hex==coeffs &&
        count[6]==127 && count[12]==16256;
    return accounted==target && bad==0 && count[8]+count[10]+count[12]==(1<<n)-1
        && array<int,3>{count[8],count[10],count[12]}==expected;
}
int main(){
    if(!verify(1,{23,2706,13654})||!verify(2,{9,2440,13934}))return 1;
    if(!verify(1,{},"f4c1fea4fc4c32948acebf60137c69a5827cfece52d7559b40ca5196344637e4fb0ec7a185af78f49e8c6f5fb87")||
       !verify(2,{},"6286330590f8302f7330b0c10a5a7d8258aff6e412a5194d2921dc7043522c2ad7ca8b1772c6e97d21bad7ca618"))return 1;
    cout<<"PASS\n";
}
