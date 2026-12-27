#ifdef NDEBUG
#error "The certificate requires enabled assertions."
#endif
// Independent orbit audit. Consumes reps.txt on stdin. No shared headers.
#include <array>
#include <cassert>
#include <cstdint>
#include <iostream>
#include <vector>

using Triple=std::array<int,3>;
using U=std::uint64_t;
int gf[16][16];
int pair_coef[720][720];
int point_count[1<<24];

void field(){
    // Discrete powers of a modulo a^4+a+1.
    int alpha[15]={1,2,4,8,3,6,12,11,5,10,7,14,15,13,9};
    for(int i=0;i<15;i++)
        for(int j=0;j<15;j++)
            gf[alpha[i]][alpha[j]]=alpha[(i+j)%15];
    assert(gf[2][9]==1);
    for(int i=0;i<16;i++) assert(gf[i][gf[i][i]]!=2);
}

int cubic(const int* t, Triple a){
    int x=a[0], y=a[1], z=a[2];
    int r0=gf[t[0]][y]^gf[t[3]][z]^gf[t[6]][x];
    int r1=gf[t[1]][z]^gf[t[4]][x]^gf[t[7]][y];
    int r2=gf[t[2]][x]^gf[t[5]][y]^gf[t[8]][z];
    return gf[x][gf[y][z]] ^ gf[gf[x][x]][r0] ^ gf[gf[y][y]][r1] ^ gf[gf[z][z]][r2];
}

int main(){
    field();
    U code,npoints,claimed,size,cumulative,index;
    U order=4277145600ULL, running=0, n=0;
    while(std::cin>>code>>npoints>>claimed>>size>>cumulative>>index){
        ++n;
        assert(n==index && code<(1ULL<<36));
        int t[9];for(int i=0;i<9;i++)t[i]=(code>>(4*i))&15;
        std::vector<Triple> zeros;
        for(int x=0;x<16;x++)for(int y=0;y<16;y++)for(int z=0;z<16;z++)
            if((x|y|z)&&!cubic(t,{x,y,z}))zeros.push_back({x,y,z});
        int m=zeros.size();
        assert(m<=720 && m==15*int(npoints));
        U found=0;
        if(m==0){
            assert(index==122 && code==0x219000000ULL);
            // Norm stabilizer by the factorization argument in README.md.
            found=3*(4095/15);
        }else{
            assert(code<(1ULL<<24));
            point_count[code]=m;
            // For two zeros A,B, C(A+sB)=r*s+t*s^2. Interpolate at 1 and 2.
            for(int i=0;i<m;i++)for(int j=0;j<i;j++){
                Triple p,q;
                for(int l=0;l<3;l++){
                    p[l]=zeros[i][l]^zeros[j][l];
                    q[l]=zeros[i][l]^gf[2][zeros[j][l]];
                }
                int u=cubic(t,p),v=cubic(t,q),b=0;
                while(b<16 && gf[6][b]!=(v^gf[2][u]))++b;
                assert(b<16);
                pair_coef[j][i]=b;pair_coef[i][j]=u^b;
            }
            for(int i=0;i<m;i++)for(int j=0;j<m;j++)if(i!=j){
                auto a=zeros[i],b=zeros[j];
                int x=gf[a[1]][b[2]]^gf[a[2]][b[1]];
                int y=gf[a[2]][b[0]]^gf[a[0]][b[2]];
                int z=gf[a[0]][b[1]]^gf[a[1]][b[0]];
                int fixed=pair_coef[i][j]+65536*pair_coef[j][i];
                for(int k=0;k<m;k++){
                    auto c=zeros[k];
                    if((gf[x][c[0]]^gf[y][c[1]]^gf[z][c[2]])!=1)continue;
                    int h=fixed+16*pair_coef[j][k]+256*pair_coef[k][i]+4096*pair_coef[i][k]+1048576*pair_coef[k][j];
                    assert(!point_count[h] || code==U(h)); // no earlier equivalent representative
                    found+=code==U(h);
                }
            }
        }
        assert(found==claimed && size*found==order);
        running+=size;
        assert(cumulative==running);
        std::cout<<index<<" "<<code<<" "<<found<<" "<<running<<"\n";
    }
    assert(n==122 && running==(1ULL<<36));
    std::cout<<"orbit count "<<n<<" mass "<<running<<"\n";
}
