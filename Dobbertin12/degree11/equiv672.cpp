// Exact affine equivalence by mapping a frequency basis in the signed support.
// The colors are invariants used only to split the search. Collisions are harmless.
#include<bits/stdc++.h>
using namespace std;
using U=unsigned long long;
U mix(U x){
 x+=0x9e3779b97f4a7c15ULL;x=(x^(x>>30))*0xbf58476d1ce4e5b9ULL;
 x=(x^(x>>27))*0x94d049bb133111ebULL;return x^(x>>31);
}
template<class T> void walsh(vector<T>&x){
 for(int i=1;i<x.size();i*=2)for(int j=0;j<x.size();j+=2*i)for(int t=j;t<j+i;t++){
   T a=x[t],b=x[t+i];x[t]=a+b;x[t+i]=a-b;
 }
}
struct Form{
 vector<int> W,seq,images,signs;
 vector<U> col;
 U key;
 Form(int d,const vector<int>&monos){
   int N=1<<d;
   W=vector<int>(N,1);
   for(int a:monos) for(int i=0;i<N;i++)if((i&a)==a)W[i]=-W[i];
   walsh(W);
   assert(W[0]*2048==704*N);
   col.resize(N);
   for(int i=0;i<N;i++)col[i]=mix(abs(W[i]));
   for(int j=0;j<3;j++){
     auto r=col;walsh(r);
     for(U &s:r)s=mix(s);
     walsh(r);
     for(int i=0;i<N;i++)col[i]=mix(col[i]+mix(r[i]));
   }
   key=accumulate(col.begin(),col.end(),U(N));
 }
 void setup(){
    int n=W.size();
    seq={0};
    vector<bool> used(n);used[0]=true;
    while(seq.size()<n){
        int t=seq.size(),pick=-1,score=n+1;
        map<U,pair<int,int>> counts;
        for(int i=1;i<n;i++)if(!used[i]&&W[i]){
            U a=0;for(int x:seq)a=mix(a+col[i^x]);
            counts[a].first++;counts[a].second=i;
        }
        for(auto [key,p]:counts)if(p.first<score)score=p.first,pick=p.second;
        assert(pick>0);
        for(int j=0;j<t;j++){int k=pick^seq[j];used[k]=true;seq.push_back(k);}
    }
    images.resize(n);signs.resize(n);images[0]=0;signs[0]=1;
 }
 bool match(Form const&t,int l=1){
    if(l==W.size())return true;
    for(int i=1;i<W.size();i++)if(col[seq[l]]==t.col[i]&&abs(W[seq[l]])==abs(t.W[i])){
        int s=W[seq[l]]==t.W[i]?1:-1;
        bool ok=true;
        for(int j=0;j<l;j++){
            int v=images[j]^i;
            if(!v||col[seq[l+j]]!=t.col[v]||W[seq[l+j]]!=s*signs[j]*t.W[v]){ok=false;break;}
            images[l+j]=v;signs[l+j]=s*signs[j];
        }
        if(ok&&match(t,2*l))return true;
    }
    return false;
 }
};
int main(){
 string s;map<pair<int,U>,vector<Form>> seen;
 int c=0,r=0;
 while(getline(cin,s)){
    istringstream in(s);int d,m;in>>d;vector<int> terms;
    while(in>>m)terms.push_back(m);
    assert(d>=5&&d<=11);
    Form t(d,terms);
    bool found=false;
    auto &a=seen[{d,t.key}];
    for(auto &v:a)if(v.match(t)){found=true;break;}
    if(!found){
        t.setup();a.push_back(t);
        cout<<s<<endl;r++;
    }
    if(++c%10000==0)cerr<<c<<" "<<r<<endl;
 }
 cerr<<"inputs "<<c<<" classes "<<r<<endl;
}
