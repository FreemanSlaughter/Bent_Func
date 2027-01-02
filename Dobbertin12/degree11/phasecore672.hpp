namespace pairs {
#include "high640pairs.cpp"
}
int histlim[5][45], costs[495][1001], indexof[59049],mcount,wall;
struct Cut { int p[8],mat[7][256];};
vector<Cut> data0;
void tables(string path) {
 ifstream f(path);int num;f>>mcount>>wall>>num;
 assert(f && mcount>0 && num<=45);
 vector<int> ws(num);for(int &a:ws)f>>a;
 for(auto &row:histlim)for(int i=0;i<num;i++)f>>row[i];
 int n=0;
 for(int key=0;key<59049;key++){
   int r=key,k=0,v[5];
   for(int i=0;i<5;i++){v[i]=r%9;r/=9;k+=v[i];}
   if(k!=8)continue;
   indexof[key]=n;
   fill_n(costs[n],1001,999);
   for(int j=0;j<num;j++){
    int m=0;for(int i=0;i<5;i++)m+=v[i]*histlim[i][j];
    if(m<=1000)costs[n][m]=min(costs[n][m],ws[j]);
   }
   for(int i=1;i<=1000;i++)costs[n][i]=min(costs[n][i],costs[n][i-1]);
   n++;
 }
 assert(n==495);
 for(int j=0;j<mcount;j++){
   Cut c={};for(int &p:c.p)f>>p;int m[56]={};
   for(int i=0;i<55;i++)f>>m[i];
   assert(f);
   for(int i=0;i<7;i++)for(int r=1;r<256;r++)
      c.mat[i][r]=c.mat[i][r&(r-1)]^m[8*i+first(r)];
   data0.push_back(c);
 }
 pairs::setup();
}
long long pre=0,post=0;
void selectPhase(int k,const vector<int>&v,U g,int*freq){
 int hs=0,ptr=128,avail=freq[ptr];
 for(int i=0;i<1172;i++){
    while(!avail && ptr)avail=freq[--ptr];
    hs+=ptr;avail--;
 }
 int e=hs/2-128-4*296;
 if(e<144)return;
 pre++;
 vector<pair<int,int>> budget;
 for(int d=296;d<=1000 && e>=144;d+=2){
   assert(e<=1000 && d<1000);
   budget.emplace_back((4*d-1180)/3,e);
   while(!avail&&ptr)avail=freq[--ptr];
   hs+=ptr;avail--;e=hs/2-128-4*(d+2);
 }
 U mask=g;
 for(int i=0;i<k;i++){int j=dim+2*i+1;mask|=1ull<<(j*(j+1)/2-1);}
 for(int i=0;i<v.size();i++){int j=dim+2*k+i;mask|=U(v[i])<<(j*(j-1)/2);}
 vector<array<int,8>>pol(mcount);
 int count[495]={},keys[495],n=0;
 for(int j=0;j<mcount;j++){
   auto &c=data0[j];int a=0,h=0;
   for(int t=0;t<7;t++)a^=c.mat[t][(mask>>(t*8))&255];
   for(int i=0;i<8;i++){pol[j][i]=c.p[i]^a;h+=pairs::rpow[pairs::half(pol[j][i])];}
   int m=indexof[h];if(!count[m]++)keys[n++]=m;
 }
 int hi=0;
 for(auto [b,E]:budget){
   int need=0;
   for(int i=0;i<n;i++){
    int z=costs[keys[i]][E];
    if(z>b){need=INT_MAX;break;}
    need+=z*count[keys[i]];
   }
   if(need<=b*wall){hi=E;break;}
 }
 if(!hi)return;
 post++;
 int lo=0;
 for(auto &q:pol){lo=max(lo,pairs::evalcut(q.data()));if(lo>hi)return;}
 cout<<mask<<" "<<hi<<" "<<lo<<" "<<(2*k+int(v.size())<11-dim)<<":";
 for(int i=128;i;i--)if(freq[i])cout<<" "<<i<<"."<<freq[i];
 cout<<"\n";
}
