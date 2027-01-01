#include<bits/stdc++.h>
using namespace std;
using V=vector<int>;
using U=uint64_t;
U mix(U x){
 x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
 x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);
}
int lb(int x){return __builtin_ctz(x);}
int binaryRank(int *v,int d){
    int z[11]={},r=0;
    for(int k=0;k<d;k++){
        int x=v[k];
        while(x){
            int i=lb(x);
            if(!z[i]){z[i]=x;r++;break;}
            x^=z[i];
        }
    }
    return r;
}
void fw(vector<U>&v){
    for(int i=1;i<(int)v.size();i*=2)for(int j=0;j<(int)v.size();j+=2*i)
    for(int k=j;k<j+i;k++){U a=v[k],b=v[k+i];v[k]=a+b;v[k+i]=a-b;}
}
struct Cubic{
 int id,d,n,B[11][11]={};
 vector<U> color;
 U key;
 vector<int> seq={0},order;
 vector<V> rad;
 int pair(int x,int y)const{
    int z=0;
    for(int i=x;i;i&=i-1)for(int j=y;j;j&=j-1)z^=B[lb(i)][lb(j)];
    return z;
 }
 Cubic(int id,const string&line):id(id){
    istringstream in(line);in>>d;n=1<<d;
    for(int m;in>>m;)if(__builtin_popcount(m)==3){
        for(int x=m;x;x&=x-1)for(int y=m;y;y&=y-1)if(lb(x)!=lb(y))
            B[lb(x)][lb(y)]^=m^(x&-x)^(y&-y);
    }
    color.resize(n);rad.resize(n);
    for(int x=0;x<n;x++){
        int v[11];for(int i=0;i<d;i++)v[i]=pair(x,1<<i);
        int r=binaryRank(v,d);assert((r!=0)==(x!=0));
        color[x]=mix(r);
        int a[11]={},b[11]={};
        rad[x].push_back(0);
        for(int i=0;i<d;i++){
            int t=1<<i,w=v[i];
            while(w){
                int j=lb(w);
                if(!a[j]){a[j]=w;b[j]=t;break;}
                t^=b[j];w^=a[j];
            }
            if(!w)for(int j=rad[x].size()-1;j>=0;j--)rad[x].push_back(t^rad[x][j]);
        }
        assert(rad[x].size()==(1u<<(d-r)));
    }
    for(int t=0;t<3;t++){
        auto a=color;
        for(int x=0;x<n;x++){
            U h=0;
            for(int y:rad[x])h+=mix(a[y]+mix(a[x^y]));
            color[x]=mix(color[x]+mix(h));
        }
        a=color;
        fw(a);for(U&u:a)u=mix(u);fw(a);
        for(int x=0;x<n;x++)color[x]=mix(color[x]+mix(a[x]));
    }
    key=accumulate(color.begin(),color.end(),U(n));
 }
 void setup(){
    V used(n);used[0]=1;
    while((int)seq.size()<n){
        map<U,V> sizes;
        for(int x=1;x<n;x++)if(!used[x]){
            U h=color[x];for(int w:seq)h=mix(h+color[x^w]);
            for(int a:order)h=mix(h+!pair(x,a));for(int a:order)for(int b:order)h=mix(h+__builtin_parity(pair(a,b)&x));
            sizes[h].push_back(x);
        }
        auto s=min_element(sizes.begin(),sizes.end(),[](auto&a,auto&b){return a.second.size()<b.second.size();});
        int x=s->second.front();order.push_back(x);
        for(int i=0,z=seq.size();i<z;i++){seq.push_back(x^seq[i]);used[seq.back()]=1;}
    }
 }
 bool match(Cubic const&t,V &img,int l=1,int req=0)const{
    if(l==n)return true;
    int x=seq[l];
    for(int y=1;y<n;y++)if((!req||y==req)&&t.color[y]==color[x]){
        bool ok=true;
        for(int i=0;i<l;i++){
            int v=y^img[seq[i]];
            if(!v||color[seq[l+i]]!=t.color[v]){ok=false;break;}
            img[seq[l+i]]=v;
        }
        if(!ok)continue;
        for(int i=1;i<l;i*=2)for(int j=1;j<i;j*=2)
            if(__builtin_parity(pair(seq[i],seq[j])&x)!=__builtin_parity(t.pair(img[seq[i]],img[seq[j]])&y))ok=false;
        if(!ok)continue;
        int a[11]={},b[11]={};
        for(int i=1;i<=l&&ok;i*=2)for(int j=1;j<i&&ok;j*=2){
            int z=pair(seq[i],seq[j]),w=t.pair(img[seq[i]],img[seq[j]]);
            while(z){
                int h=lb(z);
                if(!a[h]){a[h]=z;b[h]=w;break;}
                z^=a[h];w^=b[h];
            }
            if((z==0)!=(w==0))ok=false;
        }
        if(ok&&match(t,img,l*2))return true;
    }
    return false;
 }
};

// One transversal at each level of the pointwise stabilizer chain.
// Emit substitution rows for the affine action on phase masks.
#ifdef GENERATORS
int main(){
 string line;while(getline(cin,line)){
   Cubic t(0,line);t.setup();
   int d=t.d,n=t.n;
   V img(n);iota(img.begin(),img.end(),0);
   vector<V>maps;
   for(int k=0;k<d;k++){
      for(int v=1;v<n;v++){
         if(v==t.seq[1<<k])continue;
         iota(img.begin(),img.end(),0);
         if(!t.match(t,img,1<<k,v))continue;
         V p(d);
         for(int i=0;i<d;i++)for(int j=0;j<d;j++)if(img[1<<i]>>j&1)p[j]|=1<<i;
         maps.push_back(p);
      }
   }
   istringstream in(line);int dim;in>>dim;V A;
   for(int a;(in>>a);)if(__builtin_popcount(a)==3)A.push_back(a);
   cout<<d<<" "<<A.size();for(int a:A)cout<<" "<<a;
   cout<<" "<<maps.size();for(auto p:maps)for(int a:p)cout<<" "<<a;
   cout<<" 0"<<endl;
 }
}
#else
int main(){
 map<pair<int,U>,vector<Cubic>>seen;int i=0,c=0;
 for(string line;getline(cin,line);i++){
    Cubic t(i,line);
    V img(t.n,0);bool found=false;
    auto &a=seen[{t.d,t.key}];
    for(auto &v:a)if(v.match(t,img)){
        cout<<i<<" "<<v.id;
        for(int j=0;j<t.d;j++)cout<<" "<<img[1<<j];
        cout<<endl;found=true;break;
    }
    if(!found){cout<<i<<" "<<i<<endl;t.setup();a.push_back(t);c++;}
 }
 cerr<<i<<" classes "<<c<<endl;
}
#endif
