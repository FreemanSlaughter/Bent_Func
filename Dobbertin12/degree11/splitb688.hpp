// Only for the split eleven-bit rows b24 and b25. In the fibre at flag 7
// all 24 mixed coefficients are present. Mod out by GL(3,2) on the triple.
assert(flag==7 && dim==11 && n[1]==24);
for(int i=0;i<8;i++)for(int j=0;j<3;j++)
    assert(cols[1][3*i+j]==(i+3)*(i+2)/2+j);
static vector<int> can(1<<24,-1),reps;
if(reps.empty()){
  int im[3][256]={};
  for(int i=0;i<3;i++)for(int m=1;m<256;m++)
      im[i][m]=im[i][m&(m-1)]^(1<<(3*first(m)+i));
  for(int m=0;m<1<<24;m++)if(can[m]<0){
     int id=reps.size(),u[8]={};reps.push_back(m);
     for(int i=0;i<8;i++)for(int v=1;v<8;v++)
         u[v]|=par(v&(m>>(3*i)))<<i;
     for(int a=1;a<8;a++)for(int b=1;b<8;b++)if(b!=a)
         for(int c=1;c<8;c++)if(c!=a&&c!=b&&c!=(a^b)){
             int p=im[0][u[a]]^im[1][u[b]]^im[2][u[c]];
             assert(can[p]<0 || can[p]==id);
             can[p]=id;
         }
     assert(can[m]==id);
  }
  assert(reps.size()==1+255+10795+97155);
}
vector<char> seen(reps.size());
vector<int> queue;
for(int m=0;m<int(seen.size());m++)if(!seen[m]){
   test(k,v,y^terms(reps[m],1));
   queue.clear();queue.push_back(m);seen[m]=true;
   for(unsigned t=0;t<queue.size();t++)for(auto &f:fixed){
       int a=can[f.apply(reps[queue[t]])];
       if(!seen[a]){seen[a]=true;queue.push_back(a);}
   }
}
