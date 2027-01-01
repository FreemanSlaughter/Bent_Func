"""Full variation, residual rank two, P=S=0 and R of type 10,11 or 12."""
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
src = (root / "check_detthree1024.cpp").read_text()
# Run the existing coarse filters, continuing through every surviving
# mixed coefficient instead of stopping at the first one.
def replace_once(a, b):
    global src
    assert src.count(a) == 1
    src = src.replace(a, b)

replace_once("if(j+16*504+last+cost<=cutoff)return true;",
             "if(j+16*504+last+cost<=cutoff)projected(z,l,H,0,j,last);")
replace_once("if(max(j,jj)+16*504+x+cost<=cutoff)return true;",
             "if(max(j,jj)+16*504+x+cost<=cutoff)projected(z,l,H,lin,max(j,jj),x);")
extra = r'''// y=(d,e,x,y,z), q=de+b x+c y+t z.  Q=de; X=4, Y=8, Z=16.
int ht[N][8]; // minimum given radical slopes mod <d,e>
int validJ[512];
int lowJ(int RV,int A,int B,int D){ // costs on all affine λ and t1
 int raw=100000;
 if(RV==q){
  int bnd=A==0?75:100;
  for(int i=0;i<8;i++)for(int h=0;h<8;h++)for(int r=0;r<8;r++){
    int p=A^i;
    int zero=(ht[0][i]+ht[q][h]+ht[q][i^h])/4;
    int cost=zero+4*(!!p+!!r);
    if(!p&&!r)cost=max(cost,zero>=10?12:8);
    int extra=2*(!!(B^h)+!!(A^B^D^i^h)+!!(r^D));
    bnd=min(bnd,64+cost+extra);
  }
  if(A && !D)bnd=max(bnd,76);
  return bnd*504;
 }
 int x=RV;
 for(int i=0;i<8;i++)for(int j=0;j<8;j++){
    int zero=126*(ht[0][i]+ht[x][j]+ht[x][i^j]);
    int af=ht[0][i^A]+ht[x][j^B]+ht[x][i^j^A^B^D];
    raw=min(raw,zero+af*126);
 }
 int t1=100000;
 for(int i=0;i<8;i++)for(int j=0;j<8;j++)for(int k=0;k<8;k++)t1=min(t1,ht[0][i]+ht[0][j]+ht[x][k]+ht[x][i^j^k^D]);
 return 56*504+raw+126*t1;
}
int wedge(int x,int y){
 int p=0;
 for(int a=x;a;a&=a-1)for(int b=y;b;b&=b-1)if(low(a)!=low(b))p^=1<<idx[low(a)|low(b)];
 return p;
}
int calls=0, yes=0;
void projected(TS z,int l,int H,int lin,int j,int paired){
 calls++;
 int R=z[2],J0[4][64];
 // if l nonzero, H only known modulo l; D_l high terms vary per class from H + l*Y, and q times U1.
 if(l)lin=-1;
 int g=0;
 for(int a=0;a<4;a++){
   int ia=(a&2)?q:0,ib=R^((a&1)?q:0);
   int L=0;for(int b=4;b<8;b++)L+=32*((1<<h[z[b]])+(a?(1<<h[z[b]^q]):0));
   int B=128*((1<<h[z[4]])+(a?(1<<h[z[4]^q]):0));
   // Prepare all D. If l !=0, D=H+qk+L∧X, cubic QL; on U1=i mismatch with inactive.
   int best0=100000;
   fill(J0[a],J0[a]+64,50000);
   auto b=__builtin_parity(lin&(a|4));
   for(int m=0;m<64;m++)for(int n=0;n<64;n++){
    unsigned V=qua[ia]^aff[m],U=qua[ib]^aff[n],sel=~(U|V);
    int s=pc(sel);
    int &f=J0[a][(m>>2&7)|(n<<1&56)];
    if(126*(32-s)>=f)continue;
    int M=max((a?18:16)*s-L,18*s-B-(a?0:64));
    int e=0;
    if(s==32&&(C^wg[q][z[4]]))e=2;
    unsigned pr=(V^((a&2)?~0u:0u))&(U^((a&1)?~0u:0u));
    auto attempt=[&](int p,int d){
     int x=max(e,(M-2*p)/36);
     for(int t:{x,x+1}) f=min(f,126*(32-s)+252*t+max(126*p,108*p+9*(M-36*t))+108*max(0,d-t));
    };
    if(!l){
     auto g=pr^qua[H^(b?q:0)]^aff[b?32:0];
     for(auto A:aff)attempt(pc(g^A),pc(sel&(g^pr^A^aff[b?32:0])));
    }else{
     unsigned l0=aff[l];
     for(int inv:{0,1}){
      int best[2][33];memset(best,0x3f,sizeof best);
      for(int i=0;i<2;i++){
       unsigned sel0=(i^inv)?l0:~l0;
       for(auto A:aff){
        auto D=qua[H^(i?q:0)]^A;
        int p=pc(sel0&(pr^D^aff[i?32:0])),d=pc(sel0&D&sel);
        best[i][p]=min(best[i][p],d);
       }
      }
      for(int x=0;x<=16;x++)if(best[0][x]<100)for(int y=0;y<=16;y++)if(best[1][y]<100)attempt(x+y,best[0][x]+best[1][y]);
     }
    }
    best0=min(f,best0);
   }
   g+=best0;
 }
 if(j+g+paired+16*504>cutoff)return;
 int low[8];
 for(int D=0;D<8;D++){
    low[D]=max(paired,126*16*int(R!=q || D!=1 || l!=0 || (lin&3)!=1));
 }
 // The xor 17 encodes the two quotient vectors X=1,Y=2 in 3-bit blocks.
 for(int m=0;m<64;m++)for(int n=0;n<64;n++)for(int k=0;k<64;k++){
   int t=m^n^k^17;
   int A=(m^n)&7,B=(m^k)>>3;
   int D=A^B^((m^t)&7)^((m^t)>>3);
   int x=J0[0][m]+J0[1][n]+J0[2][k]+J0[3][t];
   int val=max(j,validJ[A*64+B*8+D])+low[D]+16*504+x;
   if(val<=cutoff)yes++;
 }
}
'''
replace_once("bool further(TS", extra + "bool further(TS")
src = src.split(" for(auto [P,Y]:pairs)for(int S=0;")[0] + r'''
 set<int> Rvec={1};
 for(int a=4;a<=28;a+=4){
  Rvec.insert(wedge(1,a));
  for(int b=4;b<=28;b+=4)if(b!=a)Rvec.insert(wedge(a,b));
 }
 assert(Rvec.size()==15);
 for(int H=0;H<N;H++){
  fill(ht[H],ht[H]+8,100);
  for(int A=0;A<64;A++){
    int &p=ht[H][A>>2&7];p=min(p,pc(qua[H]^aff[A]));
  }
 }
 cout<<"type R mixed_choices survivors"<<endl;
 for(auto rv:Rvec){
  for(int A=0;A<8;A++)for(int B=0;B<8;B++)for(int D=0;D<8;D++)
    validJ[A*64+B*8+D]=lowJ(rv,A,B,D);
  TS z={0,0,rv,rv,0,0,rv,rv};
  yes=calls=0;
  auto g=old.at(code(z));g.j=max(g.j,74*504);
  viable(z,g);
  cout<<h[rv]<<h[rv^q]<<" "<<rv<<" "<<calls<<" "<<yes<<endl;
  assert(!yes);
 }
}
}
int main(){d=3;n=32;r=1;plane3::run();}
'''
with TemporaryDirectory() as tmp:
    exe = Path(tmp) / "fullaff"
    subprocess.run(["g++", "-O3", "-march=native", "-std=c++17", "-I", str(root),
                    "-x", "c++", "-", "-o", str(exe)], input=src, text=True, check=True)
    subprocess.run([str(exe)], check=True)
