#define main detplane_first_stage
#include "check_detplane1088.cpp"
#undef main
struct C {int p,c,k,m,z,h;bool operator<(const C&o)const{return tie(p,c,k,m,z,h)<tie(o.p,o.c,o.k,o.m,o.z,o.h);}};
map<C,int> best;
void calc(int p,int c,int mode){
 int ct=zeroD(Q,p)?0:56;
 A L=zeroPrice(0,Q,p,0,true,mode<2?2:3),M=zeroPrice(0,Q,p,T[c],false);
 A N=combine(M,L);
 bool pair=mode==0||p==0||p==2;
 int base=7*(248+wt(T[c]));
 for(int l=0;l<8;l++){
 int k=l==4?0:1;U K[4];
 for(int i=0;i<4;i++)K[i]=Aff[((l>>2)^__builtin_parity(i&l))*64];
 int b=base+6*wt(T[c]&~K[0]);
 int J1=mode==1?224:ct;
 int J2=7*m[Q];
 int G[4][64][4];
 for(int i=1;i<=3;i++)for(int h=0;h<64;h++){
 fill(G[i][h],G[i][h]+4,9999);
 for(int s=0;s<64;s++){
 U R=word[i==1?0:Q]^Aff[s],A=T[c^i];
 auto fp=[&](U z){return 7*wt(z&~A)+5*wt(A&~z)+6*wt(A&(z^K[i]));};
 U w=R^Aff[h];int j=7*min(wt(w),64-wt(w));
 if(i==1&&mode==0&&w)continue;
 if(i==1&&mode==1&&!w)j=448;
 if(i==1&&!mode)j=ct;
 if(i==1&&mode==2)j=max(ct,j);
 for(U z:{R,~R}){
 int ix=i==1?(s?2:z?1:0):((z!=A)+2*((s^h)>=16));
 G[i][h][ix]=min(G[i][h][ix],fp(z)+j);
 }}}
 for(int h=0;h<4096;h++){
 int q=h>>6,r=h&63;
 if(b+N[h]>3264)continue;
 for(int d=0;d<3;d++)for(int e=0;e<4;e++)for(int f=0;f<4;f++){
 int v=b+N[h]+G[1][q][d]+G[2][r][e]+G[3][q^r][f];
 if(pair)v=max(v,b+N[h]+G[1][q][d]+336+56*(e/2+f/2)+112);
 if(v>3264)continue;
 assert(mode==0&&q==0&&(p==0||p==1||p==8));
 C x={p,c,l,mode,100*d+10*e+f,(q?1:0)+(r>=16?2:0)};
 auto&t=best[x];if(t==0||t>v)t=v;
 }}
 }
}
int zeroM(int p,int c,int m){
 int lo=10000;for(int s=0;s<128;s++)if((s>>4)%4==m)for(U x:{U(0),~U(0)})for(U z:Aff)lo=min(lo,14*wt((x|(word[Q]^Aff[s])|(word[p]^z))^T[c]));
 return lo;
}
int zeroL(int p,int l){
 int lo=10000;for(int s=0;s<128;s++)if((s>>4)%4==l)for(U z:Aff)lo=min(lo,14*wt((word[Q]^Aff[s])|(word[p]^z)));
 return lo;
}
int cost(int c,int r,bool plus,bool quad){
 int lo=9999;
 for(int s=0;s<128;s++)if((s>>4)%4==r){
 U A=T[c],R=(quad?word[Q]:0)^Aff[s];
 lo=min(lo,7*wt(R&~A)+5*wt(A&~R)+6*wt(A&(R^Aff[plus*64])));
 }return lo;
}
void last(int p,int c){
 if(p!=0&&p!=1&&p!=8)return;
 int n=0;
 for(int m=0;m<4;m++)for(int l=0;l<4;l++)for(int k=0;k<8;k++){
 int K[4];for(int i=0;i<4;i++)K[i]=(k>>2)^__builtin_parity(k&i);
 int z=7*(248+wt(T[c]))+zeroM(p,c,m)+zeroL(p,l)+6*wt(T[c])*(1-K[0])+cost(c^1,0,K[1],false)+(p==1?0:56);
 for(int u=0;u<4;u++)for(int v=0;v<4;v++){
 int j=u^l^m,h=v^l^m;
 int g=z+336+56*((j!=0)+(h!=0))+max(112,cost(c^2,u,K[2],true)+cost(c^3,v,K[3],true));
 if(g>3264)continue;
 cout<<p<<" "<<c<<" "<<k<<" "<<0<<" "<<m<<" "<<l<<" "<<u<<" "<<v<<" "<<j<<" "<<h<<" "<<g<<" "<<3264-g<<endl;n++;
 }
 }
}
int main(){init();for(int i=0;i<4;i++)T[i]=word[Q]^Aff[64+16*i];
 set<array<int,2>> in;int p,c;string line;
 while(getline(cin,line)){
 istringstream r(line);int mode,off,a,b;string key,s;
 r>>mode>>off>>key>>s>>a>>b>>p>>c;
 if(!off){assert(key=="022020"&&a==0&&b==Q);in.insert({p,c});}
 }
 assert(in.size()>10);
 for(auto [p,c]:in)for(int h=0;h<3;h++)calc(p,c,h);
 for(auto [p,c]:in)last(p,c);
}
