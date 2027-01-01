// Evaluate costs on the zero nine-flat, adapting nine640high_filter.cpp.
#include "phase576bounds.cpp"
int main(int argc,char**argv){
 ios_base::sync_with_stdio(false);cin.tie(nullptr);
 int dim,n;ifstream base(argv[1]);base>>dim>>n;
 int x[45];
 for(int &i:x)base>>i;
 int ct=0,good=0;
 int X[65]={};int vs[9];string line;
 while(getline(cin,line)){
  ++ct;int k;L g;
  istringstream in(line);in>>k>>g;fill(vs,vs+9,0);
  int l=0;char c;while(in.peek()!=':'){assert(in.good()&&l<5);in>>vs[l++];}
  in>>c;int f[2048],i=0;
  int cv[129]={};
  while(in.peek()!=':'){int t,m;in>>t>>c>>m;assert(in&&c=='.'&&1<=t&&t<=128&&m>0&&i+m<=2048);fill(f+i,f+i+m,t);i+=m;cv[t]=m;}
  fill(f+i,f+2048,0);
  int cnt[4];in>>c;for(int j=0;j<4;j++){in>>c;cnt[j]=c-'0';}
  forms(1,k,dim,g,x,vs,cnt,X);
  int minA=999,maxB=0,maxC=0;
  bool pair=dim+l+2*k<11 && cv[4]==1024;
  int s=0;for(int b=0;b<1172;b++)s+=f[b];
  int j=0;
  for(int d=296;d<700;d+=2){
    int e=s/2-128-4*d;s+=f[1024+d/2];
    if(e<144)break;
    while(j<=62&&X[j]>e)j++;
    if(j>62)break;
    int b=(d-295)*4/3;
    if(b<2*j)continue;
    if(pair && 30*(2*j)+9*X[j]>5608){
      bool ok=false;
      for(int t=j+1;t<=62&&2*t<=b;t++)if(X[t]<=e&&30*(2*t)+9*X[t]<=5608){ok=true;break;}
      if(!ok)continue;
    }
    minA=min(minA,2*j);maxB=max(maxB,b);maxC=max(maxC,e);
  }
  if(minA>128)continue;
  good++;
  cout<<line<<" "<<minA<<" "<<maxB<<" "<<maxC<<'\n';
 }
 cerr<<ct<<" "<<good<<endl;
}
