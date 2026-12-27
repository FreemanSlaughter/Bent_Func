#ifdef NDEBUG
#error "The certificate requires enabled assertions."
#endif
#include "plane.hpp"
const U sl=U(4096-1)*(4096-16)*(4096-256)/15;
bool covered[1<<24];
U mass=0, total=0;
void report(U code,int points,int stab){
 assert(stab>0&&sl%stab==0);
 mass+=sl/stab;
 total++;
 cout<<code<<" "<<points<<" "<<stab<<" "<<sl/stab<<" "<<mass<<" "<<total<<endl;
}
int main(){
 init();
 vector<Vec> P;
 for(int t=1;t<4096;t++){
  auto a=tovec(t);int j=0;while(a[j]==0)j++;
  if(a[j]==1)P.push_back(a);
 }
 assert(P.size()==273);
 for(int m=0;m<1<<24;m++)if(!covered[m]){
  C f(m);
  vector<Vec> z;int stab=0;
  for(auto a:P)if(!f(a))z.push_back(a);
  int n=z.size();vector<vector<int>> G(n,vector<int>(n));
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)G[i][j]=dot(f.grad(z[i]),z[j]);
  for(int i=0;i<n;i++)for(int j=0;j<n;j++)if(i!=j){
   Vec w=cross(z[i],z[j]);
   for(int k=0;k<n;k++){
    int d=dot(w,z[k]);if(!d)continue;
    int gi=G[i][j],gj=G[j][k],gk=G[k][i],hi=G[i][k],hj=G[j][i],hk=G[k][j];
    for(int a=1;a<16;a++)for(int b=1;b<16;b++){
     int c=inv[p[d][p[a][b]]];
     int h=p[p[sq[a]][b]][gi]|(p[p[sq[b]][c]][gj]<<4)|(p[p[sq[c]][a]][gk]<<8)
        |(p[p[sq[a]][c]][hi]<<12)|(p[p[sq[b]][a]][hj]<<16)|(p[p[sq[c]][b]][hk]<<20);
     covered[h]=1;stab+=h==m;
    }
   }
  }
  report(m,n,stab);
 }
 U norm=U(0x219)<<24;
 C f(norm);for(auto x:P)assert(f(x)!=0);
 report(norm,0,819);
 cerr<<"mass "<<mass<<" expected "<<(1ULL<<36)<<" forms "<<total<<" cpu "<<double(clock())/1e6<<endl;
 assert(mass==(1ULL<<36));
}
