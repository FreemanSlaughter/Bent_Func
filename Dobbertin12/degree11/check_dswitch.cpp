#define main oldmain
#include "check_cells532.cpp"
#undef main
#include "channel532.hpp"
int cases=0,cuts=0,both=0,second=0,special=0;
void scan(int g,int h,int c,int* I){
  cases++;
  if(224*c+192*64-224*40>29632-3072*h && 224*c+192*128-224*96>29632-3072*h)return;
  b K[4],R[4];
  for(int e=0;e<4;e++){
   K[e]=A^eval(g).first^Y[I[e]&255]; if(I[e]&256)K[e].flip();
   R[e]=Q^Y[255]; if(h==2||(h==1&&e>=2))R[e].flip();
   if(c==40)assert(h==0&&K[e]==(g?A^R[e]:A));
  }
  assert(c==40||c>=80);
  int labels[8];
  for(int y=0;y<8;y++){
   labels[y]=y;
   for(int w=0;w<y;w++){
    bool ok=true;
    for(int e=0;e<4;e++)for(int x=0;x<256;x++)if(dot(x,(1<<y)^(1<<w))&&K[e][x]!=K[e][x^(1<<y)^(1<<w)])ok=false;
    if(ok){labels[y]=labels[w];break;}
   }
  }
  for(int v=1;v<256;v++){
   bool skip=false;
   for(int y=0;y<8;y++)for(int w=0;w<y;w++)if(labels[y]==labels[w]&&(v>>y&1)&&!(v>>w&1))skip=true;
   if(skip)continue;
   for(int j=0;j<8;j++){
    b M[4];int n=0,p=0,tot=0;
    for(int e=0;e<4;e++){
      M[e]=Y[v]; if(dot(j,e)^(j>>2)^(e==3))M[e].flip();
      n+=(R[e]^M[e]).count();p+=(R[e]&~M[e]).count();tot+=(K[e]&~M[e]&~R[e]).count();
    }
    int budget=152*n+63232-112*532-8192-96*(480+h*32);

    assert(n==496||n==528);
    // d=128. For the weight-40 tuple, a non-affine restriction needs the
    // common direction of four parallel five-flats.
    if(c!=40)assert(224*c+192*128-224*tot>budget);
    else{
      assert(224*c+192*128-224*14>budget);
      for(int i=1;i<256;i++)if(i<(i^v))
        for(int a=i+1;a<256;a++)if(a<(a^v)&&a<min(a^i,a^i^v)){
          int val=0;
          for(int e=0;e<4;e++){
            int best=-999;
            for(int u=0;u<4;u++){
              b Z=~M[e]&~R[e]&(u&1?Y[i]:~Y[i])&(u&2?Y[a]:~Y[a]);
              best=max(best,8*int((Z&K[e]).count())-int(Z.count()));
            }
            val+=best;
          }
          assert(224*c+192*128-32*val>budget);special++;
        }
    }
    // d=64. Any surviving item must pay for both Fourier channels.
    for(int e=0;e<4;e++){
     b Z=~M[e]&~R[e],T=K[e]&Z;
     if(224*c+192*64-224*min(int(T.count()),40)>budget)continue;
     for(int i=1;i<256;i++)if(i!=v)for(int a=0;a<2;a++){
       if(c==40){
         bool no=false;
         for(int x=0;x<8;x++)for(int y=0;y<x;y++)
           if(((v>>x^v>>y)&1)==0&&(i>>x&1)&&!(i>>y&1))no=true;
         if(no)continue;
         for(int a0=0;a0<e;a0++)if(M[a0]==M[e])no=true;
         if(no)continue;
       }
       b W=Y[i];if(a)W.flip();
       int ii=(Z&W).count(),jj=(T&W).count();
       int rem=budget-224*c-192*64-32*ii+256*jj;
       if(rem<0)continue;
       cuts++;
       int U[1024];
       for(int l=0;l<4;l++){
        b S=K[l];if(l==3)S.flip();
        if(l==e)S^=W;
        for(int x=0;x<256;x++)U[256*l+x]=R[l][x]&&!M[l][x]?1-2*S[x]:0;
       }
       int delta=64*p-4*fw(U);
       if(delta>rem)continue;
       both++;
       Vec E{},O{},Q1{},Q2{};
       for(int r=0;r<1024;r++){
        int u=r&255,m=r>>8;
        int D=(e==m&&W[u]),G=K[m][u];
        if(M[m][u]&&!R[m][u])O[r]=1-2*(G^D);
        if(!M[m][u]&&R[m][u])E[r]=1-2*(G^D^(m==3));
        Q1[r]=36-8*D;Q2[r]=36-8*G;
       }
       int odd=dual(O,Q2,0,rem-delta);
       if(odd+delta>rem)continue;
       second++;
       int even=dual(E,Q1,16,rem-odd);
       assert(even+odd>rem);
     }
    }
   }
  }
}
int main(){
 init();
 for(auto g:graphs()) {
  auto [a,z]=eval(g);
  b Q1=Q^Y[255];
  int mi[2]={999,999},wt[2][512]={};
  for(int j=0;j<2;j++)for(int i=0;i<512;i++) {
    b F=A^a^Y[i&255]; if(i&256)F.flip();
    int k=(F&(j?Q1:~Q1)).count();
    mi[j]=min(mi[j],k);wt[j][i]=k;
  }
  for(int h=0;h<3;h++){
    int bound=vector<int>{154,138,122}[h],lo=(4-2*h)*mi[0]+2*h*mi[1];
    if(lo>bound)continue;
    int J[4]={int(h==2),int(h==2),int(h>0),int(h>0)};
    int I[4]={};
    auto search=[&](auto&&self,int t,int x,int lb)->void{
      if(t==4){
       if(x&255)return;
       scan(g,h,lb,I);
       return;
      }
      for(int i=t?((J[t]==J[t-1])?I[t-1]:0):0;i<512;i++) {
       int c=lb+wt[J[t]][i]-mi[J[t]];
       if(c>bound)continue;
       I[t]=i;
       self(self,t+1,x^i,c);
      }
    };
    search(search,0,0,lo);
  }
 }
 cout<<"K tuples "<<cases<<", common directions "<<special<<", full even test "<<cuts
     <<", odd masks "<<both<<", extra even masks "<<second<<endl;
 assert(cases==1712);
}
