#define main cells_main
#include "check_cells532.cpp"
#undef main
map<int,vector<array<int,3>>> records;
int decode(b a){
 for(int d=3;d>=0;d--)for(int i=0;i<256;i++)if(wt(i)==d){
  b z=a;
  for(int m=i;m;m&=m-1){
   int k=m&-m;
   z^=((z>>k)&~X[k])^((z<<k)&X[k]);
  }
  if(z.count()>128)a^=X[i];
 }
 return min(17,int(a.count()));
}
int value(int g){
 if(records.count(g))return records[g][0][0];
 auto [a,h]=eval(g);
 vector<array<int,3>> opts;
 for(int i=0;i<512;i++){
  b p=a^Y[i&255];if(i&256)p.flip();
  b t=unit^((A^Q)&p)^h;
  int l=floor12(t);
  if(l<=15)l=max(l,floor22(t));
  if(l<=15)l=max(l,decode(t));
  opts.push_back({l,i,int((A^p).count())});
 }
 sort(opts.begin(),opts.end());
 records[g]=opts;
 return opts[0][0];
}
int checked=0,survive=0;
void walk(int t[],int j,int p,int h){
 if(p>20)return;
 if(j==4){
   checked++;
   if(22*p-h>0)return;
   assert(p==8 && h==240);
   assert(t[0]==t[2]&&t[1]==t[3]&&((t[0]==0)^(t[1]==0)));
   survive++;
   return;
 }
 for(auto [w,i,v]:records[t[j]]){
   if(w+p>20 || (!j&&w>5))break;
   walk(t,j+1,p+w,h+v);
 }
}
int main(){
 init();setup();
 int q=(1<<28)-1;
 set<int> minG;
 for(auto& v:orbs){
   int g=v[0];
   if(value(g)<=5)minG.insert(g);
   auto [a,h]=eval(g);
   for(int i=0;i<512;i++){
      b p=a^Y[i&255]; if(i&256)p.flip();
      b z=unit^((A^Q)&p)^h;
      int r=floor12(z),s=floor22(z);
      for(int m=6;m<=24;m++)assert(max({r,s-m,m-s+2})>3);
   }
 }
 assert((minG==set<int>{0,236470272,262042400}));
 set<int> rs;
 for(int i=0;i<10;i++)for(int j=0;j<i;j++)for(int k=0;k<j;k++){
   int r=0;
   for(int a=0;a<8;a++)for(int d=0;d<a;d++){
     int x=(1<<a)|256,y=(1<<d)|256,m=(1<<i)|(1<<j)|(1<<k);
     if((__builtin_parity(x&m)&__builtin_parity(y&m))^__builtin_parity(x&y&m))r|=1<<id(a,d);
   }
   rs.insert(r);
 }
 assert(rs.size()==120);
 for(int g:minG)for(int r:rs)for(int h:{r,r^q,-1}){
   int a=g,b=g^r,c=g^q,d=g^r^q;
   if(h!=-1)b=g^h,c=a,d=b;
   int n=value(a)+value(b)+value(c)+value(d);
   if(n>20)continue;
   int t[4]={a,b,c,d};
   int before=survive;
   walk(t,0,0,0);
   if(survive>before)assert(h==(r^q));
 }
 assert(checked==7235 && survive==121);
 cout<<"Moment comparison: "<<checked<<" records, "<<survive<<" of one polar pattern"<<endl;
 // Revert to the original triple, with alternating mask 7.
 for(int g:{0,q^7}){
   value(g);
   int w=g?3:1,s=g?255:0;
   assert(records[g][0][0]==w && records[g][0][1]==s);
   assert(records[g][1][0]>w);
   auto [a,h]=eval(g);
   b p=a^Y[s];
   b expected=g?(X[3]|X[5]|X[6]):unit;
   if(g){expected.reset();for(int i:{3,5,6})expected.set(i);}
   b residual=moment(unit^((A^Q)&p)^h^expected);
   for(int mask=0;mask<256;mask++)if(wt(mask)<=4)assert(!residual[mask]);
 }
 cout<<"Original two section patterns verified"<<endl;
}
