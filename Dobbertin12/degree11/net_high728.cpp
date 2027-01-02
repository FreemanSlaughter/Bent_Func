// Common fourth parts of weight-16 words on the zero section.
// See net_high728.md. Reuse the wedge and radical routines checked at 712.
#define main old_n1_main
#pragma GCC diagnostic push
#pragma GCC diagnostic ignored "-Wreturn-type"
#include "n1_high712.cpp"
#undef main
#pragma GCC diagnostic pop
#include <sstream>
#include <string>

// For the two weakest rows, test all fourth parts of weight-24 words.
int weight24(){
    auto forms=rank_four(6);long long seen=0,eligible=0;
    subspaces(2,[&](int* v,int pivots){
     int free[6]={},l=0;
     for(int j=0;j<8;j++)if(!(pivots>>j&1))free[l++]=1<<j;
     V coeff[15];int k=0;
     for(int i=0;i<6;i++)for(int j=i+1;j<6;j++)coeff[k++]=volume(v[0],v[1],free[i],free[j]);
     U tab[3][32][8]={};
     for(int i=0;i<3;i++)for(int a=1;a<32;a++)for(int j:{1,2,4})
        tab[i][a][j]=tab[i][a&(a-1)][j]^product(j,coeff[5*i+first(U(a))]);
     for(int x:forms){
        bool good=true;
        for(int j:{1,2,4})if(tab[0][x&31][j]^tab[1][(x>>5)&31][j]^tab[2][x>>10][j]){good=false;break;}
        if(!good)continue;
        seen++;V g=0;
        for(int y=x;y;y&=y-1)g^=coeff[first(U(y))];
        for(int j=1;j<=5;j++)if(derivative_bound(j,g)){good=false;break;}
        eligible+=good;
     }
    });
    assert(seen==324 && !eligible);
    return seen;
}

int main(){
    int n=0;
    for(int i=0;i<256;i++)if(size_of(i)==4){
        masks[n]=i;
        ids[i]=n++;
    }
    assert(n==70);
    string line;
    int index=0;
    while(getline(cin,line)){
        istringstream row(line);
        int v;
        row>>v;
        assert(v==11);
        fill(polar,polar+8,0);
        fill(cube,cube+8,0);
        for(int z=0;z<8;z++){
            fill(wedge[z],wedge[z]+70,0);
            rad[z].clear();
        }
        int f[2048]={},weights[8]={};
        while(row>>v){
            for(int t=0;t<2048;t++)if((t&v)==v)f[t]^=1;
            if(size_of(v&255)!=2 || size_of(v>>8)!=1)continue;
            for(int z=1;z<=7;z++)if(z&(v>>8))polar[z]^=pair_mask(v&255);
        }
        for(int t=0;t<2048;t++)weights[t>>8]+=f[t];
        U total=0;
        for(int z=0;z<8;z++){
            vector<int> p;
            for(int i=0;i<256;i++)
                if(size_of(i)==2 && (polar[z]&pair_mask(i)))p.push_back(i);
            for(int a:p)for(int b:p)if(a<b && !(a&b))
                for(int c:p)if(c>b && !((a|b)&c))cube[z]^=pair_mask(255^(a|b|c));
            total^=cube[z];
            for(int i=0;i<70;i++)for(int x:p)
                if(!(masks[i]&x))wedge[z][i]^=pair_mask(255^(masks[i]|x));
            for(int u=1;u<256;u++){
                int y=0;
                for(int t=u;t;t&=t-1)y^=255&(polar[z]>>(8*first(U(t))));
                if(!y)rad[z].push_back(u);
            }
        }
        int best=999,before=999,seen=0;
        subspaces(4,[&](int* v,int){
            seen++;
            V x=volume(v[0],v[1],v[2],v[3]);
            int b=0;
            for(int z=1;z<=7;z++){
                int r=rk(cube[z]^product(z,x));
                if(r)b+=r+2;
            }
            before=min(before,b);
            if(b>=best)return;
            for(int z=1;z<=7;z++)
                if(weights[z]==96 && rk(polar[z])==4 && cube[z]==product(z,x))
                    b+=derivative_bound(z,x);
            best=min(best,b);
        });
        assert(seen==200787);
        int extra=0;
        if(index==9 || index==10){
            for(int z=0;z<8;z++){
                assert(rk(cube[z])==(z==6?8:0));
                if(z>=1 && z<=5)assert(rk(polar[z])==4 && weights[z]==96);
            }
            extra=weight24();
        }
        cout<<rk(total)<<' '<<before<<' '<<best<<' '<<extra<<'\n';
        index++;
    }
}
