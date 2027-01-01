#define main skip
#include "check_cells532.cpp"
#undef main
void delta(){

 int m=999999;
 for(int v:{1,7}){
 int w[2][128]={};
 for(int y=0;y<256;y++){
  if(!(Q^Y[255])[y])continue;
  for(int z=0;z<128;z++)w[Y[v][y]][z]+=1-2*(A^Y[z*2])[y];
 }
 int tab[19][19][19][19]={};
 for(int a=0;a<19;a++)for(int b=0;b<19;b++)for(int c=0;c<19;c++)for(int d=0;d<19;d++)
  for(int s=0;s<8;s++){
   int h=abs(a+((s&1)?b:-b)+((s&2)?c:-c)+((s&4)?d:-d));
   tab[a][b][c][d]+=min(h*h,(h-8)*(h-8));
  }
 for(auto&A:w)for(auto&j:A){assert(j%4==0&&abs(j)<=72);j=abs(j)/4;}
 for(int u:{1,3}){
  m=999999;
  for(int i=0;i<128;i++)for(int j=0;j<128;j++)for(int k=j;k<128;k++){
    int h=0;
    for(int z=0;z<128;z++)h+=tab[w[0][z]][w[1][z^i]][w[u==3][z^j]][w[u==3][z^k]];
    m=min(m,h);
  }
  int n=0;for(int e=0;e<4;e++)for(int y=0;y<256;y++)n+=((Q^Y[255]^Y[v])[y]^(e<u));
  if(n==528){assert(m>=3520);cout<<"Delta "<<v<<" "<<u<<" "<<m<<endl;}
 }
 }
}
// Triple normals span Lambda in the y space. The eight parallel flats are
// indexed by the three values in binary order.
int wedge(int a,int c){
 int h=0;
 for(int i=1;i<8;i++)for(int j=0;j<i;j++)
   h|=(((a>>i & c>>j)^(c>>i & a>>j))&1)<<id(i,j);
 return h;
}
struct Word { b w; int g,n,h; };
int main(){
 init();setup();delta();
 b q=Q^Y[255]; const int all=(1<<28)-1;
 for(int x=0;x<256;x++)for(int i=0;i<9;i++){
   int a=push(x,i,9)^255^((1<<i)&255);
   assert(q[x]==q[a]);assert((A[a]^A[x])==((1^((x|(__builtin_parity(x)<<8))>>i&1))&q[x]));
 }
 for(int i=1;i<256;i++) for(int j=0;j<2;j++){
   b flat=Y[i];if(j)flat.flip();
   assert((flat&A).count()<=30);
   for(int k=i+1;k<256;k++) {
     assert((flat&A&Y[k]).count()<=22);
     assert((flat&A&~Y[k]).count()<=22);
   }
 }
 vector<Word> words;
 for(auto &G:orbs){
   int g=G[0];b a=A^eval(g).first;
   for(int i=0;i<256;i++){
     int x=(a^Y[i]).count();assert(x>=46&&x<=210);
   }
   for(int h=0;h<2;h++)for(int i=0;i<512;i++){
     b N=a^Y[i&255];if(i>>8)N.flip(); N&=h?q:~q;int n=N.count();
     if(g==0||g==all) {
       if(h) assert(n>=36);
       else assert(n>=58||(n==10&&N==(A&~q)));
     } else assert(n>=(h?20:24));
     if(n<=49)words.push_back({N,g,n,h});
   }
 }
 sort(words.begin(),words.end(),[](const Word&p,const Word&r){return p.n<r.n;});
 map<int,int> minima;long long candidates=0;int planes=0,top=0;
 for(int i=1;i<256;i++)for(int j=i+1;j<256;j++)if((j^i)>j)
 for(int k=j+1;k<256;k++)if(min({i^k,j^k,i^j^k})>k){
    planes++; b f[8];int wt[8],o=99,wm=0;
    for(int t=0;t<8;t++){
      f[t]=((t&1)?Y[i]:~Y[i])&((t&2)?Y[j]:~Y[j])&((t&4)?Y[k]:~Y[k]);
      wt[t]=(f[t]&q).count();wm=max({wm,wt[t],32-wt[t]});
      o=min(o,int((f[t]&~A).count()));
    }
    assert(o>=16 && wm<=24);
    // Check minimum distance from A+Q to affine restrictions if o=16.
    if(o==16){
      for(auto& F:f)for(int z=0;z<256;z++){
        int t=(F&(A^q^Y[z])).count(); assert(t>=2&&t<=30);
      }
    }
    int wmin=3*o+(o==16?2:0);
    int lim=(29632-192*64-192*(wmin-1))/128;
    for(const Word& w:words){
      if(w.n>lim/7+wm+16)break;
      int x[8],hi=0;
      for(int j0=0;j0<8;j0++){x[j0]=(w.w&f[j0]).count();hi=max(hi,x[j0]);}
      if(w.n>lim/7+hi+16)continue;
      for(int t=0;t<8;t++){
       int nh=w.h?wt[t]:32-wt[t],z=w.n+nh-2*x[t];
       if(z>lim/7+16)continue;
       for(int u=0;u<8;u++){
         if(z-min(16,u==t?nh-x[t]:x[u])>lim/7)continue;
         int lo=10000;
         b K=(w.w^f[t])&(w.h?q:~q);
         for(int a=1;a<256;a++){
            b T=Y[a]&f[u];if(T.count()!=16)continue;
            for(int side=0;side<2;side++){
              int jj=(T&K).count(),II=(T&(w.h?q:~q)).count();
              lo=min(lo,7*(z-jj)+II-jj);
              T^=f[u];
            }
         }
         if(lo>lim)continue;
         candidates++;
         int diff=t^u,pol=w.g;
         if(diff&1)pol^=wedge(j,k);
         if(diff&2)pol^=wedge(i,k);
         if(diff&4)pol^=wedge(i,j);
         assert(!w.h && (pol==0 || pol==all));
         assert(lo>=36);
         if(!minima.count(o))minima[o]=lo;
         minima[o]=min(minima[o],lo);
         int used=128*lo+192*64+192*(wmin-1);
         assert(used>24768);
         assert(32*(2*lo+2*max(lo,lim+1))+192*64+192*(wmin-1)>26560);
         assert(used+3520>29632);
         top=max(top,29632-used);
       }
      }
    }
 }
 assert(planes==97155);
 cout<<"Planes "<<planes<<" rows "<<words.size()<<" anchors "<<candidates<<" maximum remaining "<<top<<endl;
 for(auto [o,low]:minima)cout<<"o "<<o<<" minimum "<<low<<endl;
}
