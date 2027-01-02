// Affine completions at weight 704. Input from check_boundary704.py.
#include <bits/stdc++.h>
using namespace std;
using V = vector<int>;
static int fid(int x) {return __builtin_ctz(x);}
void transform(V &x) {
    for(int s=1;s<(int)x.size();s*=2)
    for(int j=0;j<(int)x.size();j+=2*s)
    for(int i=j;i<j+s;i++){
        int a=x[i],b=x[i+s]; x[i]=a+b;x[i+s]=a-b;
    }
}
struct Basis {
    int pivot[11]={},mask=0;
    bool add(int x){
        while(x){
            int j=fid(x);
            if(!pivot[j]){pivot[j]=x;mask|=1<<j;return true;}
            x^=pivot[j];
        }
        return false;
    }
};
struct Opt{int mask,sign;};
// Take Walsh shifts modulo translations along the six ordinary y directions.
vector<Opt> shifts(const V &f, const V &W,int sum,bool extra){
    int n=f.size();assert(sum*n%512==0);
    if(extra&&!sum)return {{n/2,1}};
    V B={0};
    for(int j=8;j<n;j*=2){
        int t=0;
        for(int i=1;i<n;i*=2)
            if(f[0]*f[j]*f[i]*f[i^j]<0)t^=i;
        for(int i=B.size();i>0;i--)B.push_back(B[i-1]^t);
    }
    vector<Opt> result;
    vector<int> seen(n);
    for(int i=0;i<n;i++)if(!seen[i]&&abs(W[i])==sum*n/512){
        result.push_back({i,W[i]>=0?1:-1});
        if(!sum)result.push_back({i,-1});
        for(int x:B)seen[x^i]=1;
    }
    return result;
}
static int raw=0,pass=0;
static set<V> seen;
// The Walsh support spans the annihilator of the periods. Its pivot columns
// give a complementary coordinate flat on which to restrict the word.
void emit(const V &f){
    int n=f.size();
    V w=f;transform(w);assert(w[0]*2048==640*n);
    int peak=0;
    Basis B;
    for(int i=1;i<n;i++)if(w[i]){
        peak=max(peak,abs(w[i]));
        B.add(i);
    }
    assert(peak*2048<=384*n&&peak*2048>=320*n);
    V t={0};
    for(int k=B.mask;k;k&=k-1){
        int m=k&-k;
        for(int i=0,s=t.size();i<s;i++)t.push_back(t[i]+m);
    }
    V u;
    for(int i:t)u.push_back((1-f[i])/2);
    for(int i=1;i<(int)u.size();i*=2)
        for(int j=i;j<(int)u.size();j++)if(i&j)u[j]^=u[j^i];
    V a={fid(u.size())};
    for(int i=0;i<(int)u.size();i++)if(u[i]){
        assert(__builtin_popcount(i)<=3);
        a.push_back(i);
    }
    if(seen.insert(a).second){
        for(int i=0;i<(int)a.size();i++)cout<<(i?" ":"")<<a[i];
        cout<<"\n";
    }
}
// Representatives with an additional independent linear mask on the zero-sum
// section have extra=true. The last coordinate is then used only in that mask.
void generate(int n,int m,int p,int q,const V &u,const V &v,const V &s,bool extra){
    int N=8<<n;
    vector<V> F(4,V(N));vector<V> W;
    vector<vector<Opt>> L(4);
    for(int x=0;x<N;x++){
        int a=0,b=0;
        for(int i=0,j=0;i<6;i++){
            for(int h=0;h<i;h++,j++)if((x>>(i+3)&1)&&(x>>(h+3)&1)){
                a^=p>>j&1;b^=q>>j&1;
            }
            if(i<m&&(x>>(i+3)&1)){
                a^=__builtin_parity(x&u[i]);
                b^=__builtin_parity(x&v[i]);
            }
        }
        int z=(x%8==0);
        for(int i=0;i<4;i++)F[i][x]=1-2*(z^(a&i)^(b&(i>>1)));
    }
    W=F;
    for(int i=0;i<4;i++){
        transform(W[i]);
        if(i)L[i]=shifts(F[i],W[i],s[i],extra);
    }
    for(auto x:L[1])for(auto y:L[2])for(auto z:L[3]){
        raw++;
        bool good=true;
        for(int j=1;j<N;j++){
            int a=x.sign*W[1][x.mask^j],b=y.sign*W[2][y.mask^j],c=z.sign*W[3][z.mask^j];
            if(max(abs(a+b)+abs(W[0][j]+c),abs(a-b)+abs(W[0][j]-c))>384*N/512){good=false;break;}
        }
        if(!good)continue;
        pass++;
        V t=F[0];int i=0;
        for(Opt o:{x,y,z}){
            i++;
            for(int j=0;j<N;j++)t.push_back(o.sign*F[i][j]*(1-2*__builtin_parity(o.mask&j)));
        }
        emit(t);
    }
}
int main(){
    int count=0,m,p,q;string tag,old;
    while(cin>>tag){
        if(tag!=old){
            if(!old.empty())cerr<<old<<" "<<count<<" "<<raw<<" "<<pass<<" "<<seen.size()<<endl;
            old=tag;count=raw=pass=0;
        }
        count++;
        cin>>m>>p>>q;
        V a(m),b(m),s(4);
        for(int &i:a)cin>>i;
        for(int &i:b)cin>>i;
        for(int i=1;i<=3;i++)cin>>s[i];
        generate(m,m,p,q,a,b,s,false);
        if(m<6&&count_if(s.begin()+1,s.end(),[](int x){return !x;}))generate(m+1,m,p,q,a,b,s,true);
    }
    cerr<<old<<" "<<count<<" "<<raw<<" "<<pass<<" "<<seen.size()<<endl;
}
