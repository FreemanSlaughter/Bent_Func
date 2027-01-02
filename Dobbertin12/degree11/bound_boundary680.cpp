// For the boundary family, pass from D>=318 to D>=332 before listing tuples.
#include "high640pairs.cpp"

int main(){
    setup();
    array<int,8> p;
    int cap,emitted=0,margin=0;
    map<array<int,8>,int> table;
    while(cin>>cap){
        for(auto &x:p)cin>>x;
        assert(cin);
        table[p]=max(table[p],cap);
    }
    assert(cin.eof() && table.size()==6834);
    for(auto &[v,e]:table){
        p=v;
        int lo=evalcut(p.data());
        margin=max(margin,e-lo);
        if(e-42<lo) continue;
        emitted++;
        cout<<e-42;
        for(int x:p)cout<<" "<<x;
        cout<<"\n";
    }
    assert(margin==63 && emitted==250);
    cerr<<table.size()<<" grouped comparisons, maximum margin "<<margin
        <<", remaining "<<emitted<<"\n";
}
