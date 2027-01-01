// Four-section comparison in common linear coordinates, for both classes at weight 580.
// See balanced580.md. Usage: check_sections580 A|B [limit]
//
// On each label e the section words B_e, q0, E_e are read in coordinates y on eight bits with a
// common linear part. For D_e=B_e+K, K quadratic or lower, the section identity is
//     pi_e = W_e(K) + V_e  modulo cubics,    W_e(K) = E_e + (B_e+q0) K + Gamma(pol K).
// A word is determined modulo cubics by its 163 moments against monomials of degree at most four.
// Part 1 lists every K for which W_e(K) is congruent to a set of one, three or five points,
// by running over the point sets. The moments of degree two determine pol K, those of degree
// three its linear part, and those of degree four are then tested.
// Part 2 joins two such sections with polars p+[e=t]Omega and bounds the other two sections by
// the moment and majority floors of check_cells532.cpp and check_moments572.cpp.
// Part 3 treats a nonzero fourth part of V by the moment bound (3) of cells532.md. It also recounts
// the words of one and three points by majority decoding over the polars of affine rank at most three.
#define main cells_main
#include "check_cells532.cpp"
#undef main
static int pp(int x){return (__builtin_popcount(x)+1)/2;}
static int Bt[1024],q0[1024],Et[1024],lab[1024];
static b Bs[4],Bq[4],Es[4];
static int Omega,xmap[4][256];
static void build(char cls){
  for(int x=0;x<1024;x++){
    int m= cls=='A' ? pp(x)-1 : pp(x&63)+pp(x>>6&3)+pp(x>>8&3)-2;
    int mm=((m%4)+4)%4;
    Bt[x]=(mm==0||mm==3);
    int r=(m&1)?-1:1,d=2*m-3;
    int num=r*(1-4*Bt[x])-d;
    assert(((num%8)+8)%8==0);
    Et[x]=(((num/8)%2)+2)%2;
    q0[x]=m&1;
    if(cls=='A')lab[x]=(x&1)|((1^__builtin_parity(x&62))<<1);        // (x1, 1+x2+...+x6)
    else lab[x]=((1^x^(x>>1))&1)|(((1^x^(x>>2))&1)<<1);              // (1+x1+x2, 1+x1+x3)
  }
  int c[4]={-1,-1,-1,-1};
  for(int x=1023;x>=0;x--)c[lab[x]]=x;
  vector<int> basis;set<int> span={0};
  for(int x=0;x<1024;x++)if(lab[x]==3){
    int v=x^c[3];
    if(!span.count(v)){basis.push_back(v);set<int> s2=span;for(int s:span)s2.insert(s^v);span=s2;}
  }
  assert(basis.size()==8);
  int Vm[256];
  for(int y=0;y<256;y++){int v=0;for(int k=0;k<8;k++)if(y>>k&1)v^=basis[k];Vm[y]=v;}
  int wB=0,wE=0;
  for(int e=0;e<4;e++){
    for(int y=0;y<256;y++){
      int x=c[e]^Vm[y];assert(lab[x]==e);
      xmap[e][y]=x;
      Bs[e][y]=Bt[x];Bq[e][y]=Bt[x]^q0[x];Es[e][y]=Et[x];
    }
    wB+=Bs[e].count();wE+=Es[e].count();
    cout<<"section "<<e<<": wt B "<<Bs[e].count()<<", wt E "<<Es[e].count()<<endl;
    assert(Es[e].count()%2==1);
  }
  assert((cls=='A'&&wB==232&&wE==12)||(cls=='B'&&wB==260&&wE==28));
  Omega=0;
  for(int a=1;a<8;a++)for(int d=0;d<a;d++)
    if(q0[0]^q0[Vm[1<<a]]^q0[Vm[1<<d]]^q0[Vm[(1<<a)|(1<<d)]])Omega|=1<<id(a,d);
}
// Moments of degree at most four: constant and linear (9 bits), pairs (28), triples (56), fours (70).
struct Syn{uint32_t lo,pair;uint64_t cub;uint64_t q[2];
  Syn& operator^=(const Syn&o){lo^=o.lo;pair^=o.pair;cub^=o.cub;q[0]^=o.q[0];q[1]^=o.q[1];return *this;}
  bool zero()const{return !lo&&!pair&&!cub&&!q[0]&&!q[1];}
};
static vector<int> m3,m4;
static int four[70][4];
static Syn syn(const b& w){
  b c=moment(w);
  Syn s={0,0,0,{0,0}};
  if(c[0])s.lo|=1;
  for(int i=0;i<8;i++)if(c[1<<i])s.lo|=2<<i;
  for(int a=1;a<8;a++)for(int d=0;d<a;d++)if(c[(1<<a)|(1<<d)])s.pair|=1u<<id(a,d);
  for(size_t k=0;k<m3.size();k++)if(c[m3[k]])s.cub|=1ull<<k;
  for(size_t k=0;k<m4.size();k++)if(c[m4[k]])s.q[k>>6]|=1ull<<(k&63);
  return s;
}
static Syn pfaff(int g){      // moments of Gamma(g): the Pfaffian on the complementary four-set
  Syn s={0,0,0,{0,0}};
  for(int k=0;k<70;k++){
    const int*f=four[k];
    int v=(edge(g,f[0],f[1])&edge(g,f[2],f[3]))^(edge(g,f[0],f[2])&edge(g,f[1],f[3]))^(edge(g,f[0],f[3])&edge(g,f[1],f[2]));
    if(v)s.q[k>>6]|=1ull<<(k&63);
  }
  return s;
}
struct Cand{int pol,aff,k,w;};       // polar, affine index, number of points, weight of D_e
static vector<Cand> cands[4];
static Syn SE[4],SP[4][28],SL[4][256],SC[4],PT[256];
static int inv[4][4][128];
static uint64_t cubP[4][4][128];
static unordered_map<uint64_t,int> lin[4];
static b word(int e,int g,int aff,b*Kout=nullptr){
  auto [a,h]=eval(g);
  b p=a^Y[aff&255];if(aff&256)p.flip();
  if(Kout)*Kout=p;
  return Es[e]^(Bq[e]&p)^h;
}
static void tables(int e){
  SE[e]=syn(Es[e]);
  SC[e]=syn(Bq[e]);
  assert(SC[e].lo==0&&SC[e].pair==0&&SC[e].cub==0);
  for(int l=0;l<256;l++){
    SL[e][l]=syn(Bq[e]&Y[l]);
    assert(SL[e][l].lo==0&&SL[e][l].pair==0);
    assert(!lin[e].count(SL[e][l].cub));              // the linear part is determined
    lin[e][SL[e][l].cub]=l;
  }
  for(int a=1;a<8;a++)for(int d=0;d<a;d++){
    SP[e][id(a,d)]=syn(Bq[e]&X[(1<<a)|(1<<d)]);
    assert(SP[e][id(a,d)].lo==0);
  }
  // Invert the map from polars to pair moments.
  uint64_t rows[28];
  for(int k=0;k<28;k++)rows[k]=(uint64_t)SP[e][k].pair|(1ull<<(28+k));
  int piv[28];
  for(int c=0,r=0;c<28;c++){
    int f=-1;
    for(int i=r;i<28;i++)if(rows[i]>>c&1){f=i;break;}
    assert(f>=0);
    swap(rows[r],rows[f]);
    for(int i=0;i<28;i++)if(i!=r&&(rows[i]>>c&1))rows[i]^=rows[r];
    piv[c]=r++;
  }
  // rows[piv[c]] has pair part e_c and records the combination of polar bits giving it.
  for(int blk=0;blk<4;blk++)for(int v=0;v<128;v++){
    int g=0;uint64_t cu=0;
    for(int j=0;j<7;j++)if(v>>j&1)g^=int(rows[piv[7*blk+j]]>>28);
    for(int k=0;k<28;k++)if(g>>k&1)cu^=SP[e][k].cub;
    inv[e][blk][v]=g;cubP[e][blk][v]=cu;
  }
}
static Syn full(int e,int g,int aff){
  Syn s=SE[e];
  for(int k=0;k<28;k++)if(g>>k&1)s^=SP[e][k];
  s^=SL[e][aff&255];
  if(aff&256)s^=SC[e];
  s^=pfaff(g);
  return s;
}
static long long sets=0;
static void test(int e,const int*pt,int k){
  sets++;
  Syn t=SE[e];
  for(int i=0;i<k;i++)t^=PT[pt[i]];
  if(t.lo)return;                                   // cannot happen: the sum and parity are prescribed
  uint32_t u=t.pair;
  int g=inv[e][0][u&127]^inv[e][1][u>>7&127]^inv[e][2][u>>14&127]^inv[e][3][u>>21&127];
  uint64_t cu=t.cub^cubP[e][0][u&127]^cubP[e][1][u>>7&127]^cubP[e][2][u>>14&127]^cubP[e][3][u>>21&127];
  auto it=lin[e].find(cu);
  if(it==lin[e].end())return;
  for(int c=0;c<2;c++){
    int aff=it->second|c<<8;
    Syn s=full(e,g,aff);
    for(int i=0;i<k;i++)s^=PT[pt[i]];
    if(!s.zero())continue;
    // Direct confirmation on the 256 points.
    b K;b w=word(e,g,aff,&K);
    for(int i=0;i<k;i++)w.flip(pt[i]);
    b c2=moment(w);
    for(int mask=0;mask<256;mask++)if(wt(mask)<=4)assert(!c2[mask]);
    cands[e].push_back({g,aff,k,int((Bs[e]^K).count())});
  }
}
static void part1(int e){
  tables(e);
  int g=0;
  for(int i=0;i<8;i++)if(SE[e].lo>>(i+1)&1)g|=1<<i;   // the vector sum of the points
  assert(SE[e].lo&1);
  int pt[5];
  pt[0]=g;test(e,pt,1);
  for(int a=0;a<256;a++)for(int c=a+1;c<256;c++){
    int d=g^a^c;
    if(d<=c)continue;
    pt[0]=a;pt[1]=c;pt[2]=d;test(e,pt,3);
  }
  for(int a=0;a<256;a++)for(int c=a+1;c<256;c++)for(int d=c+1;d<256;d++){
    int s=g^a^c^d;
    pt[0]=a;pt[1]=c;pt[2]=d;
    for(int f=d+1;f<256;f++){
      int h=s^f;
      if(h<=f)continue;
      pt[3]=f;pt[4]=h;test(e,pt,5);
    }
  }
}
// Floors as in check_moments572.cpp.
static int decode(b a){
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
static map<pair<int,int>,vector<array<int,3>>> records;
static const vector<array<int,3>>& value(int e,int g){
  auto key=make_pair(e,g);
  auto it=records.find(key);
  if(it!=records.end())return it->second;
  vector<array<int,3>> opts;
  for(int i=0;i<512;i++){
    b K;b t=word(e,g,i,&K);
    int l=floor12(t);
    if(l<=15)l=max(l,floor22(t));
    if(l<=15)l=max(l,decode(t));
    opts.push_back({l,i,int((Bs[e]^K).count())});
  }
  sort(opts.begin(),opts.end());
  return records[key]=opts;
}
int main(int argc,char**argv){
  char cls=argc>1?argv[1][0]:'A';
  int LIM=argc>2?atoi(argv[2]):20;
  assert(cls=='A'||cls=='B');
  init();
  for(int m=0;m<256;m++){if(wt(m)==3)m3.push_back(m);if(wt(m)==4)m4.push_back(m);}
  assert(m3.size()==56&&m4.size()==70);
  for(int k=0;k<70;k++){int j=0;for(int i=0;i<8;i++)if(!(m4[k]>>i&1))four[k][j++]=i;}
  for(int a=0;a<256;a++){b w;w.set(a);PT[a]=syn(w);}
  build(cls);
  // Control of the moment formula on random words.
  mt19937 rng(580);
  for(int e=0;e<4;e++)tables(e),lin[e].clear();
  for(int trial=0;trial<2000;trial++){
    int e=rng()&3,g=rng()&((1<<28)-1),aff=rng()&511;
    for(int l=0;l<256;l++)lin[e][SL[e][l].cub]=l;
    Syn s=full(e,g,aff),s2=syn(word(e,g,aff));
    s^=s2;assert(s.zero());
    lin[e].clear();
  }
  // Part 1.
  for(int e=0;e<4;e++){
    part1(e);
    int n[6]={0,0,0,0,0,0};
    for(auto&c:cands[e])n[c.k]++;
    cout<<"section "<<e<<": words K with W congruent to 1, 3, 5 points: "<<n[1]<<", "<<n[3]<<", "<<n[5]<<endl;
    // The floors never exceed the exact weights.
    for(auto&c:cands[e]){
      b t=word(e,c.pol,c.aff);
      assert(floor12(t)<=c.k&&floor22(t)<=c.k&&decode(t)==c.k);
    }
  }
  // Part 2. Four odd weights with sum at most LIM<=20: the two smallest are at most five.
  assert(LIM<=20);
  map<pair<int,int>,long long> hist;
  map<array<int,9>,array<int,8>> light;          // (t, polars, affine indices) -> floors and weights
  long long joined=0;
  for(int t=0;t<4;t++)for(int e=0;e<4;e++)for(int f=e+1;f<4;f++){
    int diff=((e==t)!=(f==t))?Omega:0;
    unordered_multimap<int,int> index;
    for(size_t j=0;j<cands[f].size();j++)index.insert({cands[f][j].pol,int(j)});
    int rest[2],k=0;
    for(int x=0;x<4;x++)if(x!=e&&x!=f)rest[k++]=x;
    for(auto&c:cands[e]){
      auto range=index.equal_range(c.pol^diff);
      for(auto it=range.first;it!=range.second;++it){
        const Cand&c2=cands[f][it->second];
        joined++;
        int p=c.pol^(e==t?Omega:0);
        const auto&r0=value(rest[0],p^(rest[0]==t?Omega:0));
        const auto&r1=value(rest[1],p^(rest[1]==t?Omega:0));
        for(auto&x:r0){
          if(c.k+c2.k+x[0]+1>LIM)break;
          for(auto&y:r1){
            if(c.k+c2.k+x[0]+y[0]>LIM)break;
            hist[{c.k+c2.k+x[0]+y[0],c.w+c2.w+x[2]+y[2]}]++;
            if(c.k+c2.k+x[0]+y[0]<=12){
              int kk[4],ww[4],pl[4],af[4];
              kk[e]=c.k;ww[e]=c.w;pl[e]=c.pol;af[e]=c.aff;
              kk[f]=c2.k;ww[f]=c2.w;pl[f]=c2.pol;af[f]=c2.aff;
              for(int z=0;z<2;z++){
                const auto&u=z?y:x;
                kk[rest[z]]=u[0];ww[rest[z]]=u[2];pl[rest[z]]=p^(rest[z]==t?Omega:0);af[rest[z]]=u[1];
              }
              light[{t,pl[0],pl[1],pl[2],pl[3],af[0],af[1],af[2],af[3]}]={kk[0],kk[1],kk[2],kk[3],ww[0],ww[1],ww[2],ww[3]};
            }
          }
        }
      }
    }
  }
  cout<<"pairs of light sections with compatible polars: "<<joined<<endl;
  int least=INT_MAX,low=INT_MAX;
  for(auto&[key,n]:hist){
    cout<<"floor sum "<<key.first<<" weight of D "<<key.second<<" records "<<n<<endl;
    least=min(least,22*key.first-key.second);
    low=min(low,key.first);
  }
  cout<<"least floor sum "<<low<<", least 22 wt pi - wt D "<<least<<endl;
  // Configurations with floor sum at most twelve, written out on the ten-bit core for the
  // integer comparison: label of M, the word D, and the points of pi.
  for(auto&[key,val]:light){
    vector<int> Dx(1024,0),pts;
    for(int e=0;e<4;e++){
      b K;b w=word(e,key[1+e],key[5+e],&K);
      // remove the cubic by majority and keep the light word
      for(int d=3;d>=0;d--)for(int i=0;i<256;i++)if(wt(i)==d){
        b z=w;
        for(int m=i;m;m&=m-1){int k=m&-m;z^=((z>>k)&~X[k])^((z<<k)&X[k]);}
        if(z.count()>128)w^=X[i];
      }
      assert(int(w.count())==val[e]);
      for(int y=0;y<256;y++){
        Dx[xmap[e][y]]=Bs[e][y]^K[y];
        if(w[y])pts.push_back(xmap[e][y]);
      }
    }
    sort(pts.begin(),pts.end());
    printf("config M %d floors %d %d %d %d weights %d %d %d %d D ",key[0],val[0],val[1],val[2],val[3],val[4],val[5],val[6],val[7]);
    for(int x=0;x<1024;x+=4)printf("%x",Dx[x]|Dx[x+1]<<1|Dx[x+2]<<2|Dx[x+3]<<3);
    printf(" pi");
    for(int x:pts)printf(" %d",x);
    printf("\n");
  }
  // Part 3. Rank of the affine moment matrix at most three means one or three points in degree two.
  long long tested=0;
  set<int> three[4];
  for(int e=0;e<4;e++){
    int g=0;
    for(int i=0;i<8;i++)if(SE[e].lo>>(i+1)&1)g|=1<<i;
    set<int> polars;
    auto add=[&](Syn t){
      t^=SE[e];
      uint32_t u=t.pair;
      polars.insert(inv[e][0][u&127]^inv[e][1][u>>7&127]^inv[e][2][u>>14&127]^inv[e][3][u>>21&127]);
    };
    add(PT[g]);
    for(int a=0;a<256;a++)for(int c=a+1;c<256;c++){
      int d=g^a^c;
      if(d<=c)continue;
      Syn t=PT[a];t^=PT[c];t^=PT[d];add(t);
    }
    assert(polars.size()==10796);
    int again[4]={0,0,0,0};
    for(int gg:polars)for(int i=0;i<512;i++){
      b z=word(e,gg,i);
      int r=floor12(z);
      if(r>3)continue;
      int s=floor22(z);
      tested++;
      int w=decode(z);
      if(w<=3)again[w]++;
      for(int m=6;m<=24;m+=2){                       // j is even, the matrix of V is alternating
        int v=max({r,s-m,m-s+2});
        assert(v>=3);
        if(v==3)three[e].insert(m);
      }
    }
    // Second route to the words of one and three points of Part 1, through majority decoding.
    int n1=0,n3=0;
    for(auto&c:cands[e]){n1+=c.k==1;n3+=c.k==3;}
    assert(again[1]==n1&&again[3]==n3&&again[0]==0&&again[2]==0);
  }
  // For each even j the sum over the sections of the least odd bound.
  int least3=INT_MAX;
  for(int m=6;m<=24;m+=2){
    int sum=0;
    for(int e=0;e<4;e++)sum+=three[e].count(m)?3:5;
    least3=min(least3,sum);
  }
  for(int e=0;e<4;e++){
    cout<<"section "<<e<<": bound (3) equals three for j in {";
    for(int m:three[e])cout<<" "<<m;
    cout<<" }"<<endl;
  }
  cout<<"nonzero fourth part of V: "<<tested<<" words with first floor at most three, wt pi at least "<<least3<<" for every even 6<=j<=24"<<endl;
  assert(least3==(cls=='A'?20:12));
  if(cls=='A'){
    assert(hist.size()==3&&hist.count({12,232})&&hist.count({20,280})&&hist.count({20,344}));
    assert(low==12&&least==32);
    cout<<"Class A: same three pairs as the orbit enumeration of check_moments580.cpp"<<endl;
  }else{
    set<pair<int,int>> want={{4,248},{12,232},{12,360},{20,216},{20,312},{20,328},{20,344}};
    assert(hist.size()==want.size());
    for(auto&[key,n]:hist)assert(want.count(key));
    // Every configuration with floor sum at most twelve has M on label 3.
    assert(light.size()==13);
    int n4=0,n58=0,n90=0;
    for(auto&[key,val]:light){
      assert(key[0]==3);
      int fl=val[0]+val[1]+val[2]+val[3],wd=val[4]+val[5]+val[6]+val[7];
      if(fl==4){assert(wd==248);n4++;}
      else{assert(fl==12&&(wd==232||wd==360));(wd==232?n58:n90)++;}
    }
    assert(n4==1&&n58==2&&n90==10);
    cout<<"Class B: 13 configurations with floor sum at most twelve, all with M on label 3: one with pair (4,248), two with (12,232), ten with (12,360)"<<endl;
  }
}
