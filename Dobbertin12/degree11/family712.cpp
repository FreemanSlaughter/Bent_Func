// Simultaneous rank test from family712.md. Input is one cubic row,
// followed by the tail and representatives from gen_family712.cpp.
// Plain mode leaves the last variable untested until screen_full704.
// Symmetric mode also uses the rank of the fixed principal block.
#define main screen_main
#include "screen_full704.cpp"
#undef main
template<class T>struct Space{
    T piv[8*sizeof(T)]={};int dim=0;
    int add(T x){
       while(x){int j=lowbit(x);if(!piv[j]){piv[j]=x;dim++;return j;}x^=piv[j];}
       return -1;
    }
    T reduce(T x)const{
       while(x){int j=lowbit(x);if(piv[j])x^=piv[j];else return x;}
       return 0;
    }
};
int parity(R x){return __builtin_parityll(W(x)^W(x>>64));}
int h,cap;bool sym;
struct Part{
    W mask;int ready;
    R val[144];
    W sml[66];
} a[45];
Space<W> loc[45]; W tmp[66];
R E[128],base[144],mat[144],piv[128];
Tab<R> fixedM;
W tested[46],leftN,total,allnum;
void arrange(vector<int> &A,vector<W> vars){
    // Any independent lifts modulo contractions are permissible.
    Space<W> B;
    for(int i=0;i<11;i++){
      W x=0;
      for(int z:A)if(z>>i&1){
        int p=find(moments688::masks[2].begin(),moments688::masks[2].end(),z^(1<<i))-moments688::masks[2].begin();
        assert(p<55);x^=W(1)<<p;
      }
      assert(B.add(x)>=0);
    }
    Space<W> X=B;for(W g:vars)assert(X.add(g)>=0);
    vector<W> cand;
    for(int i=54;i>=0;i--)if(!X.reduce(W(1)<<i))cand.push_back(W(1)<<i);
    cand.insert(cand.end(),vars.begin(),vars.end());
    Space<R> span;
    small.get(0,tmp,ns);
    large.get(0,base,nk);
    assert(nk<=128&&ns<=64);
    if(sym){
        Space<W> lines;for(int i=0;i<11;i++)assert(lines.add(tmp[i])>=0);
        for(int j=0;j<55;j++){W z[66];small.get(W(1)<<j,z,ns);for(int i=0;i<11;i++)assert(z[i]==tmp[i]);}
    }
    a[0].ready=sym?nk:0;
    int k=nk,where[128];
    // Build a nested sequence of variation spaces. The greedy choice
    // affects speed only. Record the pivots in order of appearance.
    for(int r=1;r<=h;r++){
       int best=10000;W mask=0; Space<R> win; Space<W> w2;
       for(W g:cand)if(B.reduce(g)){
          Space<R> out=span;Space<W> sm=loc[r-1];
          R val[144];large.get(g,val,nk);
          for(int i=0;i<nk;i++)out.add(val[i]^base[i]);
          W v[66];small.get(g,v,ns);
          for(int i=0;i<ns;i++)sm.add(v[i]^tmp[i]);
          int cost=out.dim*5+sm.dim;
          if(cost<best){best=cost;mask=g;win=out;w2=sm;}
       }
       assert(mask&&B.add(mask)>=0);
       loc[r]=w2;a[r].mask=mask;a[r].ready=nk-win.dim;
       for(int j=0;j<nk;j++)if(win.piv[j]&&!span.piv[j])where[--k]=j;
       span=win;assert(a[r].ready==k);
       cerr<<k<<"/"<<loc[r].dim<<" ";
    }
    cerr<<endl;
    for(int i=0;i<nk;i++)if(!span.piv[i])where[--k]=i;
    assert(k==0);
    // Dual rows to the ordered basis of the difference spaces.
    for(int i=0;i<nk;i++){
       R x=R(1)<<where[i];
       for(int j=where[i]-1;j>=0;j--)if(parity(x&span.piv[j]))x^=R(1)<<j;
       E[i]=x;
    }
    Space<R> test;
    for(int i=0;i<nk;i++)assert(test.add(E[i])>=0);
    for(int t=0;t<=55;t++){
       R val[144];large.get(t?W(1)<<(t-1):0,val,nk);
       for(int i=0;i<nk;i++){
          R y=0;
          for(R x=E[i];x;x&=x-1)y^=val[lowbit(x)]^(t?base[lowbit(x)]:0);
          R z=0;for(int j=0;j<nk;j++)if(parity(y&E[j]))z|=R(1)<<j;
          fixedM.load(i,t,z);
       }
    }
    fixedM.finish(nk);
    fixedM.get(0,base,nk);
    for(int j=1;j<=h;j++){
       fixedM.get(a[j].mask,a[j].val,nk);
       for(int i=0;i<nk;i++){a[j].val[i]^=base[i];if(i<a[j].ready)assert(!a[j].val[i]);}
       small.get(a[j].mask,a[j].sml,ns);for(int i=0;i<ns;i++)a[j].sml[i]^=tmp[i];
    }
}
int smallbound(int t){
   Space<W> test=loc[t];for(int i=0;i<ns;i++)test.add(tmp[i]);return max(sym?11:0,test.dim-loc[t].dim);
}
void walk(int t,W g,int r,int u){
    tested[t]++;int used[128],n=0;
    if(t!=h&&loc[t].dim!=loc[t+1].dim&&u<ns)u=smallbound(t);
    int stop=cap-2*(1+cross+u);
    int first=t==h?0:a[t+1].ready;
    for(int i=first;i<a[t].ready&&r<=stop;i++){
       R x=mat[i];while(x){int b=lowbit(x);
       if(!piv[b]){piv[b]=x;used[n++]=b;r++;break;}x^=piv[b];}
    }
    // Lowest-column pivots inside the fixed block give its rank.
    int s=0;if(sym&&r<=stop&&2*r>stop)for(int i=0;i<a[t].ready;i++)s+=bool(piv[i]);
    if(r>stop||(sym&&2*r-s>stop)){
#ifdef AUDIT_RANK
        // Check a completion of each sampled pruned space against the full
        // uncompressed matrices, including a nontrivial tail where possible.
        W y=g;
        for(int j=1;j<=t;j++)if((tested[t]+j)%2)y^=a[j].mask;
        assert(moments688::moment_floor(y)>cap);
#endif
        total+=W(1)<<t;
    }
    else if(t==0){leftN++;total++;cout<<g<<'\n';}
    else{
       walk(t-1,g,r,u);
       for(int i=a[t].ready;i<nk;i++)mat[i]^=a[t].val[i];
       for(int i=0;i<ns;i++)tmp[i]^=a[t].sml[i];
       walk(t-1,g^a[t].mask,r,u);
       for(int i=a[t].ready;i<nk;i++)mat[i]^=a[t].val[i];
       for(int i=0;i<ns;i++)tmp[i]^=a[t].sml[i];
    }
    while(n)piv[used[--n]]=0;
}
int main(int argc,char**argv){
   ios::sync_with_stdio(false);cin.tie(nullptr);
   assert(argc==3);sym=string(argv[2])=="symmetric";
   assert(sym||string(argv[2])=="plain");
   cap=atoi(argv[1]);int d,n;cin>>d>>n;assert(cin&&d==11&&n>=1&&n<=165);
   vector<int> A(n);for(int&x:A){cin>>x;assert(cin&&x>0&&x<2048&&__builtin_popcount(x)==3);}prepare_ranks(A);
   cin>>h;assert(h>0&&h<44);vector<W>vars(h);for(W&x:vars){cin>>x;assert(cin&&x<(W(1)<<55));}
   arrange(A,vars);
   W g;while(cin>>g){
      assert(g<(W(1)<<55));
      fixedM.get(g,mat,nk);small.get(g,tmp,ns);int u=smallbound(h);
      walk(h,g,0,u);allnum++;
   }
   assert(cin.eof()&&allnum&&total==(allnum<<h));
   cerr<<allnum<<" rows "<<total<<" masks "<<leftN<<" left"<<endl;
   for(int i=h;i>=0;i--)cerr<<tested[i]<<' ';cerr<<endl;
}
