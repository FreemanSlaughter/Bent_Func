// c++ -std=c++17 -O3 check_space1088.cpp -o screen && ./screen
#include<bits/stdc++.h>
using namespace std;
int T,S;
// Half-ranks before and after adding T, inactive and active weights.
struct R{
 int i,k,u,n;
 int tr()const{return i+k==4?i%2:min(i,k)==1?0:-1;}
 int m()const{return 128-(128>>i);}
 int bias(bool a=false)const{return a?n-u+128-T:128-u-n;}
 string str()const{return to_string(i)+to_string(k)+"."+to_string(u)+"."+to_string(n);}
};
bool tri(int a,int b,int c,int t=999){return a+b+c>=2*max({a,b,c})&&a+b+c<=2*t;}
bool ok(R a,R b,R c){
 if(!tri(a.i,b.i,c.i)||!tri(a.u,b.u,c.u,S)||!tri(a.n,b.n,c.n,T)||!tri(a.i,b.k,c.k)||!tri(b.i,c.k,a.k)||!tri(c.i,a.k,b.k))return 0;
 if(min({a.tr(),b.tr(),c.tr()})>=0&&((a.tr()+b.tr()+c.tr())%2))return 0;
 for(int i:{0,3,5,6}){
   int v[]={i&1?a.k:a.i,i&2?b.k:b.i,i&4?c.k:c.i};
   int b0[]={a.bias(i&1),b.bias(i&2),c.bias(i&4)};
   for(int j=0;j<3;j++){
     int x=(j+1)%3,y=(j+2)%3;
     if(v[x]+v[y]==v[j]&&b0[x]&&b0[y]&&b0[x]*b0[y]!=128*b0[j])return false;
   }
 }
 for(int i:{1,2,4,7})
 if(((i&1)?a.k:a.i)+((i&2)?b.k:b.i)+((i&4)?c.k:c.i)==4&&a.bias(i&1)*b.bias(i&2)*c.bias(i&4)*(128-T)<0)return 0;
 return 1;
}
int cost(R a){return a.m()+a.u-a.n;}
int c(R a){return 10*a.i+a.k;}
vector<R> A;int N;
bool C[100][100][100];int x[8];
int G[8],H[8];int B=3264;

// Two-dimensional j bounds on the selected projections.
int J(int a,int b,int d){
 int p[3]={x[a],x[b],x[d]};sort(p,p+3,[&](int i,int j){return c(A[i])<c(A[j]);});
 int r=0,s=0;for(int i:p){r=r*100+c(A[i]);s+=A[i].m();}
 int m=s/4;
 if(r/10000/10==1&&r/100%100/10==1)m=r%100/10==1?64:65;
 if(r==133140||r==133141||r==144141)m+=3;
 if(r==144041)m+=4;
 if(r==143131||r==142223)m+=2;
 return m;
}
// Parallel planes. Cache feasible profiles by the ordered triple of projections.
struct Candidate{int p,d,wtbase;array<int,4>w,pp;};
struct Plane{
  int l[4],s[4],h[4],ww[4],maxp=-1;
  vector<Candidate> a;

  void rec(int t,int sum){
    if(t<4){
      for(int z=0;z<N;z++){
        auto w=A[z]; int b=t?w.n:136-w.n;
        if(abs(s[t]-b)>maxp||b+sum-136>2*maxp)continue;
        bool can=true;for(int j=0;j<t;j++)if(!C[l[t^j]][z][ww[j]]){can=false;break;}
        if(!can)continue;
        ww[t]=z;
        rec(t+1,b+sum);
      }
      return;
    }
    if(sum%2||sum<136)return;
    int p=(sum-136)/2;
    int d=0,mm=0;
    Candidate c;
    for(int i=0;i<4;i++){
     auto b=A[ww[i]];
     int e=s[i]+p-(i==0?136-b.n:b.n);if(e%2||e<0||e>2*min(s[i],p))return;
     d+=b.u-(i?A[l[i]].u:0);
     mm+=b.m(); c.w[i]=ww[i];c.pp[i]=e/2;
    }
    if(d%4||d<0)return;
    for(int i=0;i<4;i++){
     int a=d/4;
     if(i)for(int j=0;j<4;j++)if(j&&i!=j)a-=(A[ww[j]].u-A[l[j]].u)/2;
     if(a<0||a>h[i])return;
    }
    c.p=p;c.d=d/4;c.wtbase=mm;
    a.push_back(c);
  }
  void setup(int i,int j,int k,int q){
    l[1]=i;l[2]=j;l[3]=k;maxp=q;
    int su=0,sv=0;
    for(int r=1;r<4;r++)su+=A[l[r]].u,sv+=A[l[r]].n;
    s[0]=136-sv/2;h[0]=120-su/2;
    for(int r=1;r<4;r++)s[r]=sv/2-A[l[r]].n,h[r]=su/2-A[l[r]].u;
    a.clear();
    rec(0,0);
    sort(a.begin(),a.end(),[](const Candidate& a,const Candidate& b){return a.p<b.p;});
  }
};
map<array<int,3>,Plane>planes;
long long stats[8];
int screen(int su,int sv,int j,int margin){
 int expense=0;
 int ah=0;
 for(int a=1;a<=7;a++)for(int b=a+1;b<=7;b++)if(!A[x[a]].i&&!A[x[b]].i){
   if(A[x[a]].n==72&&A[x[b]].n==72&&A[x[a^b]].n==72&&su==336)ah=1;
 }
 for(int i=1;i<=7;i++)if(!A[x[i]].i&&A[x[i]].n<136){
   expense=48;  // affine projection forces active linear parity
   if(A[x[i]].n==72&&su==224)ah=4;
 }
 if(28*ah+expense>margin)return 28*ah+expense;

 margin-=28*ah;
 for(int i=1;i<=7;i++)for(int k=i+1;k<=7;k++)if((i^k)>k){
   int err=margin+1;
   int z=i^k;
   array<int,3>b{x[i],x[k],x[z]};
   Plane &v=planes[b];
   if(v.maxp<margin/12)v.setup(b[0],b[1],b[2],margin/12);
   int uextra=v.h[0]+su/4-120;
   int w=1;while(w==i||w==k||w==z)w++;
   int aa[]={0,i,k,z};
   int extra[4]={1,1,1,1};
   for(int u=0;u<=7;u++)if(u?H[u]>50:sv<544){
     int a=__builtin_parity(u&i),d=__builtin_parity(u&k);extra[d+2*a]=0;
   }
   for(auto &c:v.a){
     if(12*c.p>=err)break;
     int price=12*(c.p+max(0,c.d-uextra-ah));
     for(int a=0;a<=3;a++)price+=2*extra[a]*c.pp[a];
     if(price>=err)continue;
     // Add lower bounds for the second four ranks in the Y coset.
     int wt=c.wtbase;
     for(int a=0;a<=3;a++){
        int rk=0;
        for(int z=0;z<=3;z++){
          auto u=A[c.w[z]],v=A[x[w^aa[a^z]]];
          rk=max({rk,abs(u.i-v.i),abs(u.k-v.k)});
        }
        wt+=128-(128>>rk);
     }
     price+=12*max(0,wt/8-j);
     err=min(err,price);
   }
   expense=max(expense,err);
   if(expense>margin)return expense+28*ah;

 }
 return expense+28*ah;
}

void test(int su,int sv,int sm,int nr,int j){
 int r=3-__builtin_ctz(nr+1);
 for(int b=1;b<=7;b++){
  int gu=0,gv=0;for(int i=1;i<=7;i++){
   if(__builtin_parity(i&b))gu+=A[x[i]].u,gv+=A[x[i]].n;
  }
  G[b]=(gu*2-su)/4;H[b]=(gv*2-sv)/4;
  if(G[b]<0||H[b]<0)return;
 }
 if(sv>544||su>480)return;
 int ml[]={46,56,58,60,66};
 for(int i=1;i<=7;i++){
    auto a=A[x[i]];j=max(j,ml[a.i]+(a.i==3&&a.k!=1?2:a.i==4&&a.k==0?4:0));
 }
 j=max(j,sm/8);
 int score=7*(max(sm,8*j)+su-sv)/2+68*28;
 for(int i=1;i<=7;i++)if(H[i]>50){
   int z=0;while(z*z<16384*H[i])++z;
   score+=max(0,18*H[i]-z);
 }
 if(score>B)return;
 stats[r]++;
 int e=screen(su,sv,j,B-score);
 score+=e;
 if(score>B)return;
 stats[r+4]++;
 cout<<r<<" "<<score-e<<" "<<j<<" "<<e<<" ";for(int i=1;i<=7;i++)cout<<A[x[i]].str()<<" ";cout<<"\n";
}
// Keep a lexicographically minimal word under a change of basis.
bool canon(){
 for(int a=1;a<=7;a++)if(x[a]==x[1])for(int b=1;b<=7;b++)if(a!=b&&x[b]==x[2]){
 if(x[a^b]<x[3])return false;
 if(x[a^b]==x[3])for(int d=1;d<=7;d++)if(d!=a&&d!=b&&d!=(a^b)){
 if(tie(x[d],x[d^a],x[d^b],x[d^a^b])<tie(x[4],x[5],x[6],x[7]))return false;
 }
 }
 return true;
}
void rec(int at,int su,int sv,int sm,int nr,int j){

 if(at==8){if(canon())test(su,sv,sm,nr,j);return;}
 int start=at==1?0:x[at==2?1:at<=4?2:4];
 for(int z=start;z<N;z++){
  auto a=A[z];int least=cost(A[at==1||at==2||at==4?z:start]);
  if(7*(su-sv+sm+cost(a)+(7-at)*least)>2*(B-68*28))break;
  if(!a.n&&!a.u)continue;
  bool can=true;
  int t=j;
  x[at]=z;
  for(int i=1;i<at;i++)if((i^at)<i){
   if(!C[z][x[i]][x[i^at]]){can=false;break;}
   t=max(t,J(at,i,i^at));
  }
  if(!can)continue;
  rec(at+1,su+a.u,sv+a.n,sm+a.m(),nr+(!a.i),t);
 }
}
int main(){
 T=136;S=120;
 for(int i=0;i<=4;i++)for(int k=4-i;k<=4;k++)for(int a=-1;a<=1;a++)for(int b=-1;b<=1;b++){
 if(i+k==4&&a*b>0)continue;
 if((i==4&&!a)||(k==4&&!b))continue;
 int w=128+a*(128>>i),u=(w-8+b*(128>>k))/2,v=w-u;
 if(u>=0&&v>=0&&u<=120&&v<=136)A.push_back({i,k,u,v});
 }
 sort(A.begin(),A.end(),[](R a,R b){return make_tuple(cost(a),a.i,a.k,a.u)<make_tuple(cost(b),b.i,b.k,b.u);});
 N=A.size();assert(N==96);
 for(int i=0;i<N;i++)for(int j=0;j<N;j++)for(int k=0;k<N;k++)C[i][j][k]=ok(A[i],A[j],A[k]);
 rec(1,0,0,0,0,46);
 int expected[8]={12,2050,4436,1422,9,5,1,4};
 for(int i=0;i<8;i++)assert(stats[i]==expected[i]);
 for(int i=0;i<4;i++)cout<<"Polar dimension "<<i<<" before "<<stats[i]<<" after "<<stats[4+i]<<"\n";
}
