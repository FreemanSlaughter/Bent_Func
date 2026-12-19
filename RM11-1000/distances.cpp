#include <array>
#include <iostream>
#include <fstream>
#include <string>
#include <stdexcept>
using namespace std;

constexpr int length=2048;
int main(int argc, char**argv){
    if (argc>2) throw runtime_error("usage: distances [word.hex]");
    ifstream file(argc==2?argv[1]:"word1000.hex");
    string text,extra;
    if (!(file>>text) || text.size()!=512 || (file>>extra))
        throw runtime_error("expected 512 hexadecimal digits");
    array<int,length> word{};
    const string digits="0123456789abcdef";
    for (int i=0;i<length/4;i++) {
        auto n=digits.find(text[511-i]);
        if(n==string::npos) throw runtime_error("use lowercase hexadecimal");
        for(int j=0;j<4;j++) word[4*i+j]=(n>>j)&1;
    }
    array<int,length+1> count{};
    for(int slope=0;slope<length;slope++) {
        for(int constant=0;constant<2;constant++) {
            int distance=0;
            for(int x=0;x<length;x++) {
                int linear=0;
                for(int i=0;i<11;i++) linear^=((x>>i)&1)&((slope>>i)&1);
                distance+=word[x]^linear^constant;
            }
            count[distance]++;
        }
    }
    cout<<"Hamming distance  number of affine functions\n";
    for(int i=0;i<=length;i++) if(count[i]) cout<<i<<" "<<count[i]<<"\n";
    int minimum=0;
    while(!count[minimum]) minimum++;
    cout<<"Nonlinearity "<<minimum<<"\n";
    return minimum==1000?0:1;
}
