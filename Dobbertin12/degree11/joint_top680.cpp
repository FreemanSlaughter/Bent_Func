// Check all common fourth parts for the odd sections, independently of B.
#include "joint656hi.cpp"

int main(int argc,char **argv){
    assert(argc==2 && setup()==200787);
    string name=argv[1];
    int cap,count=0,p[8],s[1000];
    // Unique signatures at the three exceptions for the four-pair cubic.
    // The first entry is a floor on a hypothetical word with fourth part K.
    // Only the eight odd weights and the lower cost are used here.
    map<int,array<int,11>> special;
    if(name=="n"){
        special[134217728]={431,0,0,0,0,32,0,32,32,32,384};
        special[134217730]={491,0,16,0,0,32,16,32,32,32,480};
        special[134217740]={536,16,24,0,0,24,24,40,40,24,528};
    }
    while(cin>>cap){
        for(int &u:p)cin>>u;
        assert(cin && cap>=240 && cap<=624);
        ++count;
        int n=joint(p,cap,s,100);
        if(!special.count(p[0])){
            assert(n==0);
            continue;
        }
        auto row=special.at(p[0]);
        assert(n==1 && cap==row[0] && equal(s,s+10,row.begin()+1));
        for(int i=0;i<8;i++)
            assert(p[i]==(p[0]^((i&1)?1:0)^((i&2)?32:0)^((i&4)?16384:0)
                                 ^(__builtin_parity(i)?134217728:0)));
        cout<<name<<" "<<p[0]<<" cap "<<cap<<" cost "<<s[9]<<'\n';
        special.erase(p[0]);
    }
    assert(cin.eof() && special.empty());
    cout<<name<<" comparisons "<<count<<'\n';
}
