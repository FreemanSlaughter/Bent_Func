// Exhaust all quadratic classes modulo translations of the given cubic.
// Only the three generators supplied with each form are used.
#include "correction.hpp"
#include "energy.hpp"

void check(int id,istream &fi,ostream &pending){
 Mod M;M.init(A[id]);Data d(id);
 int k=pc(M.mask);
 assert(k==27||k==28);
 vector<Act> T;
 for(int i=0;i<3;i++){
    Mat v;for(auto &y:v.a)fi>>y;
    assert(fi);
    T.emplace_back(M,v);
 }
 int emin=99999;
 map<int,vector<U>> rep,all;
 map<int,U> cnt;
 int num=0;
 {
    vector<U> seen((1u<<k)/64);
    vector<V> q;
    for(V i=0;i<seen.size();i++)while(~seen[i]){
        V start=(i<<6)+low(~seen[i]);
        seen[i]|=one<<(start&63);
        q.clear();q.push_back(start);
        for(V j=0;j<q.size();j++)for(const auto &g:T){
            V y=g(q[j]);
            U &b=seen[y>>6],c=one<<(y&63);
            if(!(b&c)){b|=c;q.push_back(y);}
        }
        U v=M.expand(start);
        Cost c=d.get(v);
        emin=min(emin,c.e);num++;
        rep[c.w].push_back(v);cnt[c.w]+=q.size();
    }
 }
 U total=0;for(auto [i,c]:cnt)total+=c;
 assert(total==(one<<k)&&cnt.begin()->first==wmin);
 // Materialize only the two smaller pools of each weight triple.
 auto pool=[&](int m,int ref)->vector<U>&{
    if(ref)return rep[m];
    auto&t=all[m];if(!t.empty())return t;
    assert(cnt[m]<1000000);
    for(U q:rep[m]){
        unordered_set<V> seen;
        vector<V> orbit{M.q(q)};seen.insert(orbit[0]);
        for(int j=0;j<(int)orbit.size();j++)for(auto& h:T){
            V x=h(orbit[j]);if(seen.insert(x).second)orbit.push_back(x);
        }
        for(V x:orbit)t.push_back(M.expand(x));
    }
    assert(t.size()==cnt[m]);return t;
 };
 int good=0,ns=0,mx=-9999999;
 for(auto [i,ci]:cnt)for(auto [j,cj]:cnt)if(i<=j)for(auto [k,ck]:cnt){
    int b=106240-112*(2*(i+j)+k);
    if(3*emin>b)continue;
    U x=rep[i].size()*cj*ck,y=rep[j].size()*ci*ck,z=rep[k].size()*ci*cj;
    int h= x<=y&&x<=z?0:y<=z?1:2;
    for(U p:pool(i,h==0))for(U r:pool(j,h==1))for(U t:pool(k,h==2)){
        ns++;
        U v=p^r^t;
        auto c=d.get(v);
        int gap=b-3*c.e;
        mx=max(mx,gap);
        if(gap>=0){
            good++;
            pending<<id<<" "<<i<<" "<<j<<" "<<k<<" "<<v<<" "<<c.w<<" "<<c.p<<" "<<c.e<<" "<<gap<<" "<<p<<" "<<r<<" "<<t<<"\n";
        }
    }
 }
 cout<<id<<"  "<<num<<"  "<<wmin<<"  "<<emin<<"  "<<ns<<"  "<<good<<endl;
}
int main(){
 load();
 ifstream fi("stabilizers.txt");ofstream pending("pending");
 assert(fi&&pending);
 cout<<"ID  orbits  m  minE  triples  pending"<<endl;
 for(int expected:{8,10,19,62,6,7,13,15,16,44}){
     int id;fi>>id;assert(fi&&id==expected);
     check(id,fi,pending);
 }
 assert(pending);
}
