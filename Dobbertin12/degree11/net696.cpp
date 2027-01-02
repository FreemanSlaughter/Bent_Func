// Group the allowances by the polar on the zero label. See net696.md.
#define SCREEN_LIBRARY
#include "screen_t672.cpp"
int main(){
  ios::sync_with_stdio(false);cin.tie(nullptr);weight=696;
  initialize("hn");
  U g; Step s[360];
  int cnt=0,cs=0,cp=0,num=0,tot=0;
  // For each polar and e cap, retain a witness and the largest b cap.
  map<int,vector<pair<U,int>>> t;
  while(cin>>g){
   cnt++;
   int m=spec(g,s); if(!m)continue;cs++;
   int h=all[0].load(g);int pol=all[0].p[0];
   if(!t.count(pol)){t[pol].resize(1001);for(auto&v:t[pol])v.second=-1;}
   auto&v=t[pol];int mx=0;
   for(int i=0;i<m;i++) {
     int b=s[i].b,e=s[i].e;
     int a=tfloor[h][e];
     if(b>=a+10){
       mx=max(mx,e);
       if(b>v[e].second)v[e]={g,b};
     }
   }
   cp+=bool(mx);
  }
  for(auto &[pol,v]:t){
   int p[8];for(int i=0;i<8;i++)p[i]=pol^all[0].pr[i]^all[0].pr[0];
   for(int i=0;i<8;i++)assert(p[i]==(pol^((i&1)?1:0)^((i&2)?32:0)^((i&4)?16384:0)^(__builtin_parity(i)?134217728:0)));
   int lo=evalcut(p);
   // Scan e downwards and emit only nondominated pairs.
   int best=-1;
   for(int i=1000;i>=lo;i--)if(v[i].second>best){
     if(best==-1)num++;
     tot++;
     best=v[i].second;
     cout<<pol<<" "<<v[i].first<<" "<<best<<" "<<i<<" "<<lo<<" ";for(int j=0;j<8;j++)cout<<half(p[j]);cout<<"\n";
   }
  }
  cerr<<cnt<<" "<<cs<<" "<<cp<<" "<<t.size()<<" polars "<<num<<" "<<tot<<"\n";
  assert(cin.eof() && cnt==4472472 && cs==4472344 && cp==4471118);
  assert(t.size()==1954 && num==73 && tot==161);
}
