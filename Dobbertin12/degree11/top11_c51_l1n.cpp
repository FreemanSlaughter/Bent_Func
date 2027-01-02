// For every record of class 232 (n'=496, h=66) of the level-gap enumeration of fixedrad_end.md (files valid and
// g<j><b> made by level8_support, level8_lift.py, level8_scan and level8_glue), and for every isotropic plane U of
// the polar P of T' and every coset E of U^perp, compute
//   nE  = #(E and T'=1),   a = #(E and T'=0 and K=1),
//   L1E = sum_b |transform of 1_E T' (-1)^K|,   L1N = sum_b |transform of (1-1_E) T' (-1)^K|.
// Prints the distribution of (nE, a, L1E, L1N) summed over the records, and the largest L1N for each nE.
// Built like top11_gap_l1.cpp.  The decoding of a record is that of level8_test.cpp.
#define main ignore
#include "level8_scan.cpp"
#undef main
int Vt(int x,int y,int pol,int A,int z){
   int sgn=s[pol&63][x]*s[pol>>6&63][y];
   sgn*=1-2*dot(x*0x1111,(pol>>12)&(((y&1)?15:0)|((y&2)?240:0)|((y&4)?3840:0)|((y&8)?61440:0)));
   return (((sgn<0)^dot(A,x+16*y+256))^z);
}
// polar of T'(t,k)=q(t)+eps_k on x=t+256k: pairs of bits (0,1),(2,3),(4,5),(6,7),(8,9)
static inline int sw(int v){return ((v&0x155)<<1)|((v>>1)&0x155);}
static inline int pol(int v,int w){return __builtin_parity(v&sw(w));}
int main(){
 for(int i=0;i<16;i++){
  int k=0;
  for(int m=1;m<16;m++)if(__builtin_popcount(m)==2){P[i]|=((i&m)==m)<<k;k++;}
  for(int a=0;a<64;a++)s[a][i]=1-2*dot(P[i],a);
 }
 // the polar is alternating and nondegenerate
 for(int v=0;v<1024;v++){assert(pol(v,v)==0);for(int w=0;w<1024;w++)assert(pol(v,w)==pol(w,v));}
 for(int v=1;v<1024;v++){bool nz=false;for(int b=0;b<10;b++)nz|=pol(v,1<<b);assert(nz);}
 // isotropic planes {a1<a2<a1^a2}
 vector<pair<int,int>> planes;
 for(int a1=1;a1<1024;a1++)for(int a2=a1+1;a2<1024;a2++)if(a2<(a1^a2)&&!pol(a1,a2))planes.push_back({a1,a2});
 assert(planes.size()==86955);   // (1023*510/2)/3 isotropic 2-spaces of a symplectic 10-space
 map<tuple<int,int,long,long>,long> dist; map<int,long> maxN; long nrec=0,nall=0;
 int j=0,h,e,n;while(cin>>h>>e>>n){
  j++;for(int i=0;i<256;i++)V[i]=C(i);
  for(int k=0;k<n;k++){int v;cin>>v;for(int i=0;i<256;i++)V[i]^=(i&v)==v;}
  for(int b=0;b<=1;b++){
   ifstream src("g"+to_string(j)+to_string(b));int y[4]={e},pl[4]={},r[4]={},w;
   assert(src);
   while(src>>w>>y[1]>>pl[1]>>r[1]>>y[2]>>pl[2]>>r[2]>>y[3]>>pl[3]>>r[3]){
    nall++;
    int T[1024],K[1024],W[1024],HT[1024],TT[1024],size=0,wt=0;
    for(int i=0;i<1024;i++){
     int k=i/256,t=i%256,u=Q(t)^y[k];
     int v=V[t]^Vt(t%16,t/16,pl[k],r[k],(k==3)*u);
     T[i]=u;K[i]=v;wt+=v*(1-u);size+=u;
    }
    assert(wt==w && size==496+32*b);
    if(!(size==496&&w==66))continue;
    nrec++;
    // T' is the quadric with the polar above: T'(x)+T'(x+v)+T'(v)+T'(0) = pol(x,v)
    for(int x=0;x<1024;x+=37)for(int v=0;v<1024;v+=11)assert((T[x]^T[x^v]^T[v]^T[0])==pol(x,v));
    for(int i=0;i<1024;i++){W[i]=T[i]*(1-2*K[i]);HT[i]=(1-T[i])*K[i];TT[i]=T[i];}
    fwt(W,1024);fwt(HT,1024);fwt(TT,1024);
    long L1=0;int peak=0;for(int i:W){L1+=abs(i);peak=max(peak,abs(i));}
    assert(L1==11296&&peak==164);
    for(auto [a1,a2]:planes){
     int p1=sw(a1),p2=sw(a2);      // l_i(x)=pol(a_i,x)=p_i.x
     // coset representatives of span(p1,p2): clear the leading bits
     int c1=p1,c2=p2; if(__builtin_clz(c1)>__builtin_clz(c2))swap(c1,c2);
     int h1=31-__builtin_clz(c1); if(c2>>h1&1)c2^=c1; int h2=31-__builtin_clz(c2); if(c1>>h2&1)c1^=c2;
     assert(h1!=h2 && !(c1>>h2&1) && !(c2>>h1&1) && (c1>>h1&1) && (c2>>h2&1));
     long LE[4]={},LN[4]={};int nE[4],aE[4];
     int ps[4]={0,p1,p2,p1^p2};
     for(int ee=0;ee<4;ee++){
      int tt=0,hh=0;
      for(int sv=0;sv<4;sv++){int sg=__builtin_parity(sv&ee)?-1:1;tt+=sg*TT[ps[sv]];hh+=sg*HT[ps[sv]];}
      assert(tt%4==0&&hh%4==0);nE[ee]=tt/4;aE[ee]=hh/4;
     }
     assert(nE[0]+nE[1]+nE[2]+nE[3]==496);
     int reps=0;
     for(int om=0;om<1024;om++){
      if((om>>h1&1)||(om>>h2&1))continue;
      reps++;
      int wv[4]={W[om],W[om^p1],W[om^p2],W[om^p1^p2]};
      for(int ee=0;ee<4;ee++){
       int hw=0;for(int sv=0;sv<4;sv++)hw+=(__builtin_parity(sv&ee)?-1:1)*wv[sv];
       assert(hw%4==0);
       LE[ee]+=abs(hw);
       for(int l=0;l<4;l++)LN[ee]+=abs(wv[l]-(__builtin_parity(l&ee)?-1:1)*hw/4);
      }
     }
     assert(reps==256);
     for(int ee=0;ee<4;ee++){
      dist[{nE[ee],aE[ee],LE[ee],LN[ee]}]++;
      if(!maxN.count(nE[ee])||LN[ee]>maxN[nE[ee]])maxN[nE[ee]]=LN[ee];
     }
    }
   }
  }
 }
 assert(j==4);
 cout<<"records of class 232: "<<nrec<<" of "<<nall<<endl;
 for(auto&[key,c]:dist){auto[a,b,l,m]=key;cout<<"nE "<<a<<" a "<<b<<" L1E "<<l<<" L1N "<<m<<" count "<<c<<endl;}
 for(auto&[k,v]:maxN)cout<<"largest L1N nE "<<k<<" "<<v<<endl;
}
