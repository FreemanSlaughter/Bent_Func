// Seven-flats in a ten-bit core meeting T=0 in at most 62 points.
#include <cassert>
#include <cstdlib>
#include <iostream>
#include <algorithm>
using namespace std;

int main(){
    int h[1024]={},d,n;
    cin>>d>>n;
    assert(d==10);
    while(n--){
        int t;
        cin>>t;
        for(int i=0;i<1024;i++)h[i]^=((i&t)==t);
    }
    for(int a=1;a<1024;a*=2)for(int j=0;j<1024;j++)if(!(a&j)){
        int x=h[j],y=h[j+a];
        h[j]=x+y;
        h[j+a]=x-y;
    }
    assert(h[0]==344);
    for(int a=1;a<1024;a++)for(int b=a+1;b<1024;b++)if((a^b)>b)
    for(int c=b+1;c<1024;c++)if(min({a^c,b^c,a^b^c})>c){
        int t[8]={h[0],h[a],h[b],h[a^b],h[c],h[c^a],h[c^b],h[c^a^b]};
        int s=0;
        for(int i=1;i<8;i++)s+=abs(t[i]);
        if(h[0]+s<8*(128-62))continue;
        for(int j=1;j<8;j*=2)for(int i=0;i<8;i++)if(!(i&j)){
            int x=t[i],y=t[i+j];
            t[i]=x+y;
            t[i+j]=x-y;
        }
        for(int i=0;i<8;i++){
            assert(t[i]%8==0);
            int w=128-t[i]/8;
            if(w<=62)cout<<a<<' '<<b<<' '<<c<<' '<<i<<' '<<w<<'\n';
        }
    }
}
