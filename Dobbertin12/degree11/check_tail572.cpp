#include "b572.hpp"
void two_flats(){
 init();
 int margin=INT_MAX;int count=0;
 for(int v=4;v<256;v++)for(int off=0;off<16;off++)if(wt(off)%2)
 for(int x=0;x<4;x++)for(int y=0;y<4;y++){
    int w[1024],n=0,p=0,I=0,j=0;
    for(int t=0;t<1024;t++){
      int a=t&255,e=t>>8;
      int M=par(a&v)^(off>>e&1),q=M^Q[a];
      int K=A[a]^P[a],D=(e==2&&(a&3)==x)||(e==3&&(a&3)==y);
      n+=q;p+=q*(1-M);I+=D*(1-q)*(1-M);j+=D*K*(1-q)*(1-M);
      w[t]=q*(1-M)*(1-2*(K^D^(e==2)));
    }
    if(n!=528)continue;
    count++;
    for(int h=1;h<1024;h*=2)for(int i=0;i<1024;i++)if(!(i&h)){
      int a=w[i],b=w[i+h];w[i]=a+b;w[i+h]=a-b;
    }
    int delta=64*p;for(int t:w)delta-=4*max(0,abs(t)-16);
    int excess=224*(40-j)+192*64+32*(I-j)+192*23+delta-25152;
    margin=min(margin,excess);
 }
  assert(count==16128 && margin==5120); cout<<"Two five-flats "<<count<<" minimum "<<margin<<endl;
}
void polar_pair(int t0){
 int u=480+32*t0,cap=25152-3072*t0;
 init();int minimum=INT_MAX,cnt=0;int attempts=0;
 for(int a=1;a<256;a++)for(int b=a+1;b<256;b++){if((a^b)<b)continue;
   Bits r=aff[a]&aff[b];int w=128;
   for(int x:{a,256+a})for(int y:{b,256+b})w=min(w,int((aff[x]&aff[y]&~(A^P)).count()));
   if(w>46||(a==1&&b==2))continue;
   w=max(38,w);cnt++;
   vector<pair<int,int>> ok;
   for(int i=0;i<512;i++){
    int h=((A^r^aff[i])&(t0?Q:~Q)).count();if(h<=(t0?20:30))ok.emplace_back(i,h);
   }
   for(int v:{a,b,a^b})for(int m=1;m<16;m++)if(wt(m)%2){
    int n=0;for(int j=0;j<4;j++)n+=(Q^aff[v+(((m>>j&1)^(t0*(j>=2)))<<8)]).count();
    if(n!=528)continue;
    for(auto [i,s]:ok)for(auto[j,t]:ok){
     int cost=224*(20+s+t)+192*w;if(cost+1024>cap)continue;
     attempts++;int W[1024];for(int x=0;x<1024;x++){
       int h=x&255,e=x>>8,K=A[h]^(e<2?P[h]:(r[h]^aff[e==2?i:j][h]));
       W[x]=(Q[h]^(t0*(e>=2)))*(1^par(v&h)^(m>>e&1))*(1-2*(K^(e==2)));
     }
     for(int h=1;h<1024;h*=2)for(int x=0;x<1024;x++)if(!(x&h)){
      int a=W[x],b=W[x+h];W[x]=a+b;W[x+h]=a-b;
     }
     int delta=32*(528+u-512);for(int t:W)delta-=4*max(0,abs(t)-16);
     int excess=cost+delta-cap;
     minimum=min(minimum,excess);assert(excess>0);
    }
   }
 }
  if(!t0)assert(cnt==10794 && attempts==504 && minimum==3456);cout<<"Polar pair "<<cnt<<" "<<attempts<<" "<<minimum<<endl;
}
int main(){two_flats();polar_pair(0);polar_pair(1);}
