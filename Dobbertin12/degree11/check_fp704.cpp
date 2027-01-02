// Independent finite differences check the substitutions produced by prepare().
// Read one row from cubictop704.cpp compiled with -DGENERATORS.
#define main generator_main
#include "gen_fp704.cpp"
#undef main
int main(){
 string line;getline(cin,line);
 istringstream input(line),readline(line);auto p=cin.rdbuf(input.rdbuf());prepare();cin.rdbuf(p);
 int n,d;readline>>d>>n;vector<int>A(n);for(int&i:A)readline>>i;
 U ax[11]={};for(int a=0;a<11;a++){
    for(int i:A)if(i&(1<<a))ax[a]^=bit(find(terms.begin(),terms.end(),i^(1<<a))-terms.begin());
 }
 vector<U> S={0};
 for(U a:ax)for(int j=int(S.size())-1;j>=0;j--)S.push_back(S[j]^a);
 sort(S.begin(),S.end());assert(unique(S.begin(),S.end())==S.end());
 readline>>n;assert(n==(int)transforms.size());
 int t=0;
 for(M f:transforms){
   int rows[11];for(int&i:rows)readline>>i;assert(readline);
   auto val=[&](int x,U mask){
      int y=0;for(int i=0;i<11;i++)y|=__builtin_parity(x&rows[i])<<i;
      int q=0;for(int a:A)q^=(y&a)==a;
      while(mask){int a=terms[low(mask)];q^=(y&a)==a;mask&=mask-1;}
      return q;
   };
   for(int j=-1;j<44;j++){
      U u=j<0?0:canonical[j],v=act(canonical,f[44]^(j<0?0:f[j]));
      for(int i=0;i<55;i++){
        int a=terms[i],k=a&-a;
        if(val(a,u)^val(a^k,u)^val(k,u)^val(0,u))v^=bit(i);
      }
      assert(binary_search(S.begin(),S.end(),v));t++;
   }
 }
 cout<<t<<endl;
}
