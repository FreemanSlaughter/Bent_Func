#include "nine544bounds.cpp"
struct Data{ int a[4];U G[4];int cost[4][4];};
struct Lookup{
 unordered_map<L,vector<int>> hash;
 int cost[5][65][129];
 int zero[5][180];
 bool possible(int i,int a,int d){
  if(i==4){
   int x=min(a,d),y=max(a,d);
   return x==0?(y==92||y==108||y>=112):(x+y>=124||(x==32&&(y==80||y==88))||(x==56&&y==64));
  }
  int r[]={0,0,32,64};
  return 256*(a+d)-a*d>=256*r[i];
 }
 bool ok(int t){return t==0||t==32||t==48||t==56||t==60||t>=64;}
 Lookup(){
  setup();
  for(int i=0;i<5;i++)for(int a=0;a<=128;a+=2){
   int l=-1;
   for(int j=128;j>=0;j--){
    if(ok(j)&&j%2==0&&possible(i,a,j))l=j;
    cost[i][a/2][j]=l;
   }
   zero[i][a]=i==4?(a==0?20:a==32?8:a==48?6:a==56?3:0):i==3&&!a?8:0;
  }
 }
 inline int bill(int i,int a){return 3*a+4*zero[i][a];}
 inline int req(int x,int a){
  return x<=a?0:((x-a)*256+255-a)/(256-a);
 }
 int minc(Data &v,int a){
  auto&r=v.a;int x[4];int l=1800;
  for(int i=0;i<4;i++)x[i]=cost[r[i]][a/2][0];
  auto&t=v.cost;
  for(int p=x[0];p<=128;p=p==128?129:cost[r[0]][a/2][p+1]){
   int ap=bill(r[0],p);
   if(ap+bill(r[1],x[1])+bill(r[2],x[2])+bill(r[3],x[3])>=l)break;
   for(int q=cost[r[1]][a/2][req(t[1][0],p)];q<=128;q=q==128?129:cost[r[1]][a/2][q+1]){
    int aq=ap+bill(r[1],q);
    int ll=cost[r[3]][a/2][max(req(t[3][0],p),req(t[3][1],q))];
    if(aq+bill(r[2],x[2])+bill(r[3],x[3])>=l)break;
    for(int b=cost[r[2]][a/2][max(req(t[2][0],p),req(t[2][1],q))];b<=128;b=b==128?129:cost[r[2]][a/2][b+1]){
     int ab=aq+bill(r[2],b);
     if(ab+bill(r[3],ll)>=l)break;
     int w=cost[r[3]][a/2][max(ll,req(t[3][2],b))];l=min(l,ab+bill(r[3],w));
    }
   }
  }
  return l;
 }
 L code(Data&v){
  L z=0;
  for(int i=0;i<4;i++){
   z=z*5+v.a[i];
   for(int j=0;j<i;j++)z=z*128+(v.cost[i][j]=low(v.G[i]^v.G[j]));
  }
  return z;
 }
 void build(Data&v,int*out){
  L z=code(v);auto it=hash.find(z);
  if(it==hash.end()){
   vector<int>K(65,9999);
   for(int i=0;i<=124;i+=2)if(ok(i))K[i/2]=minc(v,i);
   it=hash.emplace(z,K).first;
  }
  copy(it->second.begin(),it->second.end(),out);
 }
};
Lookup book;
U gamma1(int m[9]){
 U g=0;
 for(int i=0;i<9;i++)for(int j=i+1;j<9;j++)if(m[i]>>j&1){
  for(int a=i+1;a<9;a++)if(a!=j)for(int b=a+1;b<9;b++)if(b!=j&&m[a]>>b&1)g^=H((1<<i)|(1<<j)|(1<<a)|(1<<b));
 }
 return g;
}
int hr(int a[9]){
 int p[9]={},r=0;
 for(int i=0;i<9;i++)for(int x=a[i];x;){
  int j=__builtin_ctz(x);if(!p[j]){p[j]=x;r++;break;}x^=p[j];
 }
 assert(!(r&1));return r/2;
}
extern "C" void forms(int n,int k,int dim,L g,int* xs,int*v,int*t,int*out){
 int m[11]={};
 for(int i=0;i<dim;i++)for(int j=0;j<i;j++,g>>=1)if(g&1)m[i]^=1<<j,m[j]^=1<<i;
 for(int i=0;i<k;i++)m[dim+2*i]=1<<(dim+2*i+1),m[dim+2*i+1]=1<<(dim+2*i);
 for(int i=dim+2*k;i<11;i++,v++){
  m[i]=*v;for(int j=0;j<dim;j++)if(*v>>j&1)m[j]^=1<<i;
 }
 for(int s=0;s<n;s++){
  int a[9]={},b[9]={};
  for(int i=0;i<9;i++,xs++){
    a[i]=*xs;for(int x=a[i];x;x&=x-1)b[i]^=m[__builtin_ctz(x)];
  }
  Data R;
  for(int z=0;z<4;z++){
    int c[9];
    for(int i=0;i<9;i++,xs++){
     c[i]=*xs;
     for(int j=0;j<9;j++)c[i]^=__builtin_parity(a[j]&b[i])<<j;
    }
    R.a[z]=hr(c);assert(*t++==R.a[z]);
    R.G[z]=gamma1(c);
  }
  book.build(R,out);out+=65;
 }
}
