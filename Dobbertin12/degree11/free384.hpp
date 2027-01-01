struct P {
 double x,y;
 P operator+(P a) const{return {x+a.x,y+a.y};}
 P operator-(P a) const{return {x-a.x,y-a.y};}
 P operator*(double c) const{return {x*c,y*c};}
 double operator*(P a) const{return x*a.x+y*a.y;}
 double cross(P a) const{return x*a.y-y*a.x;}
 double sq()const{return *this**this;}
 double energy(P a)const{return sq()-*this*a;}
};
struct B {
 vector<P> v,centers;
 void init(){
   vector<P> a;
   for(P p:v){
     for(P q:v)for(P r:v){
       P u=q-p,w=r-p;
       double d=u.cross(w);if(!d)continue;
       P s{q.sq()-p.sq(),r.sq()-p.sq()};
       P c{(s.x*w.y-s.y*u.y)/d,(u.x*s.y-w.x*s.x)/d};
       bool ok=true;for(P x:v)if(x.energy(c)>p.energy(c)+1e-7)ok=false;
       if(!ok)continue;
       bool seen=false;for(P x:centers)if((x-c).sq()<1e-6)seen=true;
       if(!seen)centers.push_back(c);
       if(a.empty()||(a.back()-p).sq()>0.5)a.push_back(p);
     }
   }
   if(a.size())v=a;
 }
 double top(P a)const{
   double z=-1e9;
   for(P x:v)z=max(z,x.energy(a));
   return z;
 }
 P prox(P a,double tau)const{
    for(P x:v){P b=a+x*tau;if(x.energy(b)>=top(b)-1e-8)return b;}
    for(int i=0;i<(int)v.size();i++)for(int j=0;j<i;j++){
       P x=v[i],d=v[j]-x,b=a+x*tau;
       double t=d*(x+v[j]-b)/d.sq();
       if(t<0||t>tau)continue;
       b=b+d*t;if(x.energy(b)>=top(b)-1e-8)return b;
    }
    double z=1e30;P ans{};
    for(P b:centers){
        double c=(b-a).sq()+2*tau*top(b);
        if(c<z)ans=b,z=c;
    }
    assert(z<1e25);
    return ans;
 }
};
B boxes[2][8][8][2];

void init(){
 for(int j:{0,1})for(int k=0;k<8;k++)for(int l=0;l<8;l++)for(int h:{0,1}){
   if(k%2!=j||l%2!=j)continue;
   auto &v=boxes[j][k][l][h];
   for(int x=k-24;x<=18-j;x+=8)for(int y=l-24;y<=18-j;y+=8)
    if(x>=j-18&&y>=j-18&&(((x-k+y-l)/8)&1)==h)v.v.push_back(P{(x+y)*.5,(x-y)*.5});
   }
 for(int j:{0,1})for(int k=0;k<8;k++)for(int l=0;l<8;l++){
   auto &v=boxes[j][k][l][0];auto &w=boxes[j][k][l][1];
   v.v.insert(v.v.end(),w.v.begin(),w.v.end());
   v.init();w=v;
 }
}
using V=array<P,1024>;
void had(V &v){
 for(int b=1;b<1024;b*=2)for(int a=0;a<1024;a+=b*2)for(int k=a;k<a+b;k++){
    P x=v[k],y=v[k+b];v[k]=x+y;v[k+b]=x-y;
 }
 for(auto &p:v)p=p*(1./32);
}
void shrink(double&x,double&y,double h){
 double a=abs(x),b=abs(y);
 double d=max((a+b-h)*.5,max(a,b)-h);
 if(d<=0)x=y=0;
 else x=copysign(min(a,d),x),y=copysign(min(b,d),y);
}
// A numerical search proposes test coefficients. Only the following
// integer comparison can remove a record. Recheck the entire pair box.
using Block=array<array<int,1024>,2>;
long long least=LLONG_MAX;
int penalty=13;bool validate(const V* weights, int res[2][1024][2]){
 constexpr int scale=16384;
 long long budget=(2LL*524416+penalty*192)*scale;
 Block p[2];
 for(int j:{0,1}){
   for(int i=0;i<1024;i++){
     int a=p[j][0][i]=lround(scale*weights[j][i].x);
     int b=p[j][1][i]=lround(scale*weights[j][i].y);
     assert(abs(a)<2000000&&abs(b)<2000000);
     long long best=LLONG_MIN;
     for(int x=(res[j][i][0]&7)-24;x<=18-j;x+=8)for(int y=(res[j][i][1]&7)-24;y<=18-j;y+=8){
        int u=x-res[j][i][0],v=y-res[j][i][1];
        if(x<j-18||y<j-18||u%8||v%8)continue;
        best=max(best,1LL*(x*x+y*y)*scale-a*(x+y)-b*(x-y));
     }
     assert(best!=LLONG_MIN);
     budget-=best;
   }
   for(int k:{0,1})fw(p[j][k].data());
 }
 for(int i=0;i<1024;i++)for(int k:{0,1})
   budget-=max(abs(p[0][k][i]),abs(p[1][k][i]));
 if(budget>0)least=min(least,budget);
 return budget>0;
}
bool price(int A,int t,int marked,int steps){
 int res[2][1024][2];
 B* bd[2][1024];
 V a[2]{},v[2],z[2],trial[2];
 for(int i=0;i<1024;i++){
   int y=i/64,e=i%64;
   int l=ell[y],m=L[e]^l,q=m^Q[y],f=g[e]^dot(e,sl[y])^((t>>y)&1);
   int b=(y==A)^(L[e]&Q[y])^S[e];
   int D=S[e]^f^m; f^=(marked>>y)&1;
   int r=2*q+4*(b^f);
   int d=1+2*Q[y]*(2*(y==A)-1);
   int R=L[e]-2*S[e]+4*(e==63);
   int p=(1-2*l)*(d-2*R),w=(1-2*l)*(d+2*R);
   auto box=[&](int j,int x,int y){
     res[j][i][0]=x;res[j][i][1]=y;bd[j][i]=&boxes[j][x&7][y&7][((x>>3)^(y>>3))&1];
   };
   box(0,r,r+4*m+8*D);box(1,p,w);
 }
 double tau=.25,best=1e30;
 for(int it=1;it<=steps;it++){
   double r=-524288.;
   for(int j:{0,1}){
     for(int i=0;i<1024;i++){
       P p=bd[j][i]->prox(a[j][i],tau);
       r+=bd[j][i]->top(p);
       v[j][i]=p*2-a[j][i];z[j][i]=trial[j][i]=p;
     }
     had(v[j]);had(z[j]);
   }
   for(int i=0;i<1024;i++){
     r+=16*(max(abs(z[0][i].x),abs(z[1][i].x))+max(abs(z[0][i].y),abs(z[1][i].y)));
     shrink(v[0][i].x,v[1][i].x,16*tau);
     shrink(v[0][i].y,v[1][i].y,16*tau);
   }
   best=min(best,r);

   if(r<127+96*penalty&&validate(trial,res))return true;
   for(int j:{0,1}){
      had(v[j]);had(z[j]);
      for(int i=0;i<1024;i++)a[j][i]=a[j][i]+(v[j][i]-z[j][i])*1.6;
   }
 }
 return false;
}
