#include <bits/stdc++.h>
using namespace std;
int n,m,k,a,d[50][9],u[50][8],e[50][8],w[50];
using S=array<int,4>;
bool ok(int b,int c,int f,int g){
    for(int i=0;i<m;i++){
        int x=d[b][i],y=d[c][i],z=d[f][i],v=d[g][i];
        if(max(max(x,y),max(z,v))*2>x+y+z+v)return false;
    }
    return true;
}
bool good(S j,S f){
    for(int x=1;x<4;x++){
      int y=x%3+1,z=x^y;
      if(!ok(j[0],j[x],f[0],f[x])||!ok(j[y],j[z],f[0],f[x])||
         !ok(j[0],j[x],f[y],f[z])||!ok(j[y],j[z],f[y],f[z]))return false;
    }
    return true;
}
int main(){
 cin>>n>>m>>k;
 for(int j=0;j<n;j++){
    cin>>w[j];
    for(int i=0;i<m;i++)cin>>d[j][i];
    for(int i=0;i<k;i++)cin>>u[j][i]>>e[j][i];
 }
 assert(cin);
 for(a=0;a<k;a++){
    vector<pair<int,S>> J,F;
    for(int b=0;b<n;b++)for(int c=0;c<n;c++)for(int f=0;f<n;f++)for(int g=0;g<n;g++){
        int h=u[b][a]+e[c][a]+e[f][a]+e[g][a];
        if(h>106240-512*112&&!(b<=c&&c<=f&&f<=g))continue;
        if(!ok(b,c,f,g))continue;
        if(b<=c&&c<=f&&f<=g)J.push_back({max(512*112,u[b][a]+u[c][a]+u[f][a]+u[g][a]),{b,c,f,g}});
        if(h<=106240-512*112)F.push_back({h,{b,c,f,g}});
    }
    sort(F.begin(),F.end());
    int hits=0,mx=0;
    for(auto &[j,x]:J)for(auto &[f,y]:F){
        if(j+f>106240)break;
        if(!good(x,y))continue;
        hits++;mx=max(mx,(106240-f)/112);
        cout<<a<<" "<<(106240-f)/112<<" "<<106240-f-j;
        for(int v:x)cout<<" "<<v;
        for(int v:y)cout<<" "<<v;
        cout<<"\n";
    }
    cerr<<a<<" "<<J.size()<<" "<<F.size()<<" "<<hits<<" "<<mx<<endl;
 }
}
