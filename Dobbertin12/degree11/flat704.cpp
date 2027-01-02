// Six-flat occupancies for the two-period comparison in flat704.md.
#include <bits/stdc++.h>
using namespace std;
int rank3(const vector<int>&terms){
    bitset<512> p[512];
    int r=0;
    for(int i=1;i<512;i*=2){
        bitset<512> v;
        for(int a:terms)if(a&i)v.flip(a^i);
        for(int j=0;j<512;j++)if(v[j]){
            if(p[j].none()){p[j]=v;r++;break;}
            v^=p[j];
        }
    }
    return r;
}
int main(){
    int total=0,special=0;
    for(string name:{"boundary704_models.txt","high704_models.txt"}){
        ifstream input(name);
        assert(input);
        int row=-1;
        for(string line;getline(input,line);){
            row++;
            istringstream f(line);
            int d;f>>d;if(d!=9)continue;
            vector<int> W(512,1),terms;
            for(int m;f>>m;){
                assert(m>=0&&m<512&&__builtin_popcount(m)<=3);
                if(__builtin_popcount(m)==3)terms.push_back(m);
                for(int i=0;i<512;i++)if((i&m)==m)W[i]*=-1;
            }
            assert(rank3(terms)==9);
            for(int h=1;h<512;h++){
                bitset<512> wedge;
                for(int a:terms)for(int j=h&~a;j;j&=j-1)wedge.flip(a|(j&-j));
                assert(wedge.any());
            }
            int xi=0;
            for(int x:terms)for(int y:terms)if(x<y)
            for(int z:terms)if(y<z&&(x|y|z)==511)xi^=1;
            assert(!xi);
            for(int t=1;t<512;t*=2)for(int i=0;i<512;i++)if(!(i&t)){
                int x=W[i],y=W[i+t];W[i]=x+y;W[i+t]=x-y;
            }
            assert(W[0]==160);
            for(int i=1;i<512;i++)assert(abs(W[i])<=96);
            int top=0,second=0,above50=0,dirs=0;
            for(int a=1;a<512;a++)
            for(int b=a+1;b<512;b++)if((a^b)>b)
            for(int c=b+1;c<512;c++)if(min({a^c,b^c,a^b^c})>c){
                dirs++;
                for(int i:{-1,1})for(int j:{-1,1}){
                    int lo=i*W[a]+j*W[b]+i*j*W[a^b];
                    int hi=W[c]+i*W[c^a]+j*W[c^b]+i*j*W[c^a^b];
                    for(int k:{-1,1}){
                        assert((lo+k*hi)%16==0);
                        int wt=22-(lo+k*hi)/16;
                        above50+=(wt>50);
                        if(wt>top){second=top;top=wt;}
                        else second=max(second,wt);
                    }
                }
            }
            assert(dirs==511*510*508/(7*6*4));
            assert(above50<=2);
            if(top>52){
                assert(name[0]=='b'&&row==70&&top==56&&second<=48);
                special++;
                cout<<"b70 top two "<<top<<" "<<second<<endl;
            }
            total++;
        }
    }
    assert(total==221&&special==1);
    cout<<total<<" models checked"<<endl;
}
