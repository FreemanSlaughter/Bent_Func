// Extra quotient by shears fixing the flag and the quotient.
unsigned N1=(1u<<n[1])-1, bottom=0;
for(int i=0;i<n[1];i++){
  int c=cols[1][i];
  if((flag>>e[c]&1)&&(flag>>h[c]&1))bottom|=1u<<i;
}
vector<lookup> shear;
for(auto p:G){
  bool ok=true;
  for(int i=0;i<dim;i++)if((p[i]^(1<<i))&~((flag>>i&1)?0:flag))ok=false;
  if(!ok)continue;
  if(pack(image(p,y),0)!=m0)continue;
  for(int a:order[1])if(pack(image(p,1ull<<a),0)!=0)ok=false;
  if(!ok)continue;
  auto f=make(p,1,y);
  int t=f.apply(0);
  for(int i=0;i<n[1];i++)
      if((f.apply(1<<i)^t^(1<<i))&~int(bottom))ok=false;
  if(ok)shear.push_back(f);
}
vector<int> used;
int pivot[27]={};
unsigned mask=0;
for(int i=0;i<shear.size();i++){
    int a=shear[i].apply(0)&~bottom;
    while(a&&pivot[first(a)])a^=pivot[first(a)];
    if(a){
        int b=first(a);
        pivot[b]=a;mask|=1u<<b;used.push_back(i);
    }
}
int keep=N1^mask;
int d1=n[1]-int(used.size());
if(!m0)cerr<<"translation reduction "<<n[1]<<" -> "<<d1<<endl;
int code[27]={};
for(int i=0;i<used.size();i++){
   int a=shear[used[i]].apply(0)&mask,t=1<<i;
   while(a&&code[first(a)]){
      t^=code[first(a)];
      a^=pivot[first(a)];
   }
   assert(a);pivot[first(a)]=a;code[first(a)]=t;
}
vector<int> translate(1<<used.size());
for(int i=1;i<translate.size();i++){
   int a=_pdep_u32(i,mask),t=0;
   while(a){
       t^=code[first(a)];a^=pivot[first(a)];
   }
   translate[i]=t;
}
auto norm=[&](int a){
  int w=translate[_pext_u32(a,mask)];
  for(int j=w;j;j&=j-1)a=shear[used[first(j)]].apply(a);
  assert(!(a&mask));return int(_pext_u32(a,keep));
};
vector<char> seen(1<<d1);
vector<int> orbit;
for(int m=0;m<seen.size();m++)if(!seen[m]){
  int u=_pdep_u32(m,keep);
  test(k,v,y^terms(u,1));
  orbit.clear();orbit.push_back(u);seen[m]=true;
  for(unsigned t=0;t<orbit.size();t++)for(auto &f:fixed){
     int a=norm(f.apply(orbit[t]));
     if(!seen[a]){seen[a]=true;orbit.push_back(_pdep_u32(a,keep));}
  }
}
