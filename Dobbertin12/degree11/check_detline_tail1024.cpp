// Rank eight, weight 1024, F missing zero on the matrix line.
// Input is the complete text output of check_bal_line.cpp.
// See detline_tail1024.md for the four final rows.
#define main earlier_detline_main
#include "check_detline1024.cpp"
#undef main

int weightQ(int v){
 if(v==30 || v==3)return 0;
 if(v==12 || v==21)return 12;
 return 8;
}
int mv(int i){return 128-(128>>i);}
int activeR(int r,int b,int u,int h,int v){
 int t=4;
 if(b==3)t=max(t,8);
 if(u==3)t=max(t,4*val[b][h][v][5]);
 if(u==3)t=max(t,weightQ(b));
 if(b==3)t=max(t,2*weightQ(u));
 if(i(r)==0)t=max(t,20);
 return t;
}
// Simultaneous X differences in v and triangles in J.
int parR(int f,int r,int b,int h,int v,int rp,int p,int q,int e,int j,int active){
 int val0=999999;
 int mE=(p+q-rp)/2+e*2;
 int nu0=i(r)==4?30:i(r)==3?16:0;
 int y0=(r==31&&rp==64)?4:0;
 for(int y:types)for(int A:types)if(ok(b,y,A))
 for(int B:types)if(ok(h,y,B)&&ok(v,A,B))
 for(int D:types)if(ok(b,B,D)&&ok(h,A,D)&&ok(v,y,D)){
   int nu=max(nu0,2*val[b][y][A][1]);
   int om=max(0,(mv(i(D))+mv(k(B))-rp)/2);
   om=max(om,(2*m[i(D)]+2*m[k(B)]-rp)/2);
   if(k(r)==1&&rp==64&&D!=3&&B!=30)om=max(om,32);
   int X=max({0,active,2*nu-mE,2*(om+y0)-mE,(2*(nu+om+y0)-mE+1)/2});
   int Z=0;
   if(f==3){
     int d=2*(j-64);
     int t1=val[b][y][A][1]+val[b][B][D][2];
     int t2=val[h][y][B][2]+val[h][A][D][1];
     int t3=val[v][y][D][1]+val[v][B][A][2];
     int d1=max(m[i(b)]/2,val[b][h][v][0]),d0=min(d/2,d-d1); d1=d-d0;
     Z=(max(0,t1-d0)+max(0,t2-d0)+max(0,t3-d0)+max(0,t1-d1)+max(0,t2-d1)+max(0,t3-d1)+1)/2;
   }
   val0=min(val0,X+Z);
 }
 return val0;
}
int floor7(int u){return u==31?30:u==22||u==23?26:zeroJ(u,3,u);}
int floor8(int a){
 int p[]={46,56,58,60,66};int r=p[i(a)];
 if(a==14)r=60;
 if(a==23||a==24||a==32||a==33||a==34)r=62;
 if(a==40)r=70;
 return r;
}
int both(int f,int u,int b,int h,int v,int r,int rp,int p,int a,int q,int c){
 // u residual P, b residual R, r nine-bit type of R. v polar h+(u or b).
 int w=max(u,b),z=zeroJ(w,h,v);
 auto tab=val[w][h][v];
 int d=tab[0],j=0;
 if(f==3){ // U=0; J v,z paired, both classes
  assert(u==3);
  j=max(72,64+(d+max(d,m[i(b)]/2))/2);
  if(h==3||v==3)j=max(j,64+(16+floor7(b))/2);

  if(b==30)j=max(j,64+(d+30)/2);
  if(b==21&&r==31&&h==32&&v==32)j=max(j,80);
 }else if(b==3){ // J line with radical S having zero residual polar
  j=z+32+d/2;
  if(min({u,h,v})==3)j=max(j,min(55+best8[max({u,h,v})]/2,59+z/2));
  if(i(r)>0){
   j=max(j,min(z+48,64+(m[max(0,i(u)-1)]+m[max(0,i(h)-1)]+m[max(0,i(v)-1)])/8+d/2));
   j=max(j,min(z+48,68+d/2));
   if(u==3||(u==30&&min(h,v)==3))j=max(j,min(z+48+(r==13?4:2),max(36,32+(m[max(0,i(u)-1)]+m[max(0,i(h)-1)]+m[max(0,i(v)-1)])/8)+32+d/2));
  }
 }else{ // J line with nonzero S polar
  int A=32+floor7(b)/2;
  j=z+A;
  int add=(m[max(0,i(b)-1)]+m[max(0,i(h)-1)]+m[max(0,i(v)-1)])/8;
  int one=32+max(4,add)+A;
  j=max(j,min(one,32+(floor8(r)+floor7(b))/2));
  if(i(r)>i(b))j=max(j,min(max({z,32,(64+m[i(h)]+m[i(v)])/4})+A,z+48));
 }
 if(r==4&&rp==128)return 99999;
 int best=99999;
 int p0=(p+a-128)/2,p1=p-p0,q1=(q+c-128)/2,q0=q-q1;
 for(int r0:{m[k(b)],64,128-m[k(b)]}){
  int r1=rp-r0;
  if(r1!=64&&abs(r1-64)!=(64>>k(b)))continue;
  auto tri=[](int x,int y,int z){return x+y+z>=2*max({x,y,z})&&x+y+z<=256;};
  if(!tri(r0,p0,q0)||!tri(r1,p1,q1))continue;
  int s=128-(r0+p0+q0)/2,l=128-(r1+p1+q1)/2;
  int n=256-(256-rp+a+c)/2;
  int e0=0,e1=0;
  if(p0==0)e0=r0?tab[5]:tab[3];
  if(q1==0)e1=r1?tab[5]:tab[3];
  if(!r0)e0=p0?(u==3?0:tab[4]):tab[3];
  if(!r1)e1=p1?(u==3?2:tab[5]):tab[3];
  // k(b) top q+R both halves when p0/q1 vanish.
  int ic=1<<i(h),ia=1<<i(v),ib=1<<k(h),if1=1<<k(v);
  int W=64*(ic+ia+ib+if1),ww=min(W,128*min(ic+ib,ia+if1));
  int F=14*(256-s-l)+max(max(28*e0,7*(18*s-ww)/9)+max(28*e1,7*(18*l-ww)/9),
                           max(28*e0,7*(18*s-W)/9)+max(28*e1,7*(18*l-W)/9)+chord(n));
  int act=activeR(r,b,u,h,v);
  if(u==3&&b==3&&h==3){
    if(r==14)act=max(act,20);
    if(p0==64&&q1==0)act=max(act,((r0==64)!=(q0==64))?32:28);
  }
  int cost=56*j+F+12*act;
  if(r==4&&p+q==rp)cost=max(cost,56*j+14*rp+280+chord(n)+12*act);
  if(u==3&&cost<=6256){
   cost=99999;
   int ee=0;
   if(r==4&&p+q==rp)ee=10;
   for(int x=e0;x<=s;x++)for(int y=e1;y<=l;y++)if(x+y>=ee){
    int F0=14*(256-s-l)+28*(x+y)+max(
       max(0,18*s-ww-36*x)+max(0,18*l-ww-36*y),
       max(0,18*s-W-36*x)+max(0,18*l-W-36*y)+chord(n));
    if(F0+56*j+12*act>6256)continue;
    int par=parR(f,r,b,h,v,rp,p,q,x+y,j,act);
    cost=min(cost,F0+56*j+12*par);
   }
  }
  if(cost<best) best=cost;
 }
 return best;
}
int main(){
 vector<tuple<string,int,int,int>> ends;
 init();hyper();eq();
 string s;int n=0,nt=0,opens=0,near=999999;
 while(getline(cin,s)){
  if(s.rfind("1 ",0)&&s.rfind("3 ",0))continue;
  istringstream in(s);
  int f,g,u,w; string x,y,z;
  in>>f>>g>>u>>w>>x>>y>>z;
  if(g!=3&&u!=3)continue;
  assert(w==max(g,u));
  int r=stoi(x.substr(0,2)),rp=stoi(x.substr(3)),p=stoi(y.substr(3)),a=stoi(y.substr(y.rfind('.')+1)),q=stoi(z.substr(3)),b=stoi(z.substr(z.rfind('.')+1));
  n++;nt+=f==3;int cc=999999,rows=0;string stat="";
  for(int h:types)for(int v:types)if(h<=v && ok(w,h,v)){
    int cost=max(both(f,u,g,h,v,r,rp,p,a,q,b),both(f,u,g,v,h,r,rp,p,a,q,b));
    if(cost<=6256){stat+=to_string(h)+","+to_string(v)+":"+to_string(6256-cost)+" ";rows++;ends.emplace_back(s,h,v,6256-cost);}
    cc=min(cc,cost);
  }
  if(cc<=6256)cout<<s<<" | "<<rows<<" "<<stat<<endl,opens++;
  near=min(near,cc);
 }
 cout<<"Rows "<<n<<" (f=3 "<<nt<<") open "<<opens<<" floor "<<near<<endl;

 const vector<tuple<string,int,int,int>> expected={
   {"1 3 3 3 13.112.144 14.56.72 14.56.72",3,3,112},
   {"1 3 30 30 04.120.136 41.64.192 41.56.184",3,30,136},
   {"1 30 3 30 31.64.192 14.64.64 41.128.128",3,30,48},
   {"1 30 3 30 31.64.192 14.56.72 41.120.120",3,30,104}};
 assert(n==128&&nt==28&&opens==4&&ends==expected);
}
