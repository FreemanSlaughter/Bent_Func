// Enumerate normalized nonempty four-bit blocks of deficit at most twelve.
#include <bit>
#include <cassert>
#include <iostream>
#include <map>
#include <array>
using namespace std;
#ifdef NDEBUG
#error Compile with assertions enabled
#endif
int H[16][16],B[65536][16];
int Q(int i){return int(((i&3)==3)!=((i&12)==12));}
int main(){
 for(int i=0;i<16;i++)for(int j=0;j<16;j++)H[i][j]=1-2*(popcount(unsigned(i&j))%2);
 for(unsigned i=1;i<65536;i++)for(int j=0;j<16;j++)
     B[i][j]=B[i&(i-1)][j]+H[j][countr_zero(i)];
 map<array<int,3>,int> counts;
 // s marks negatives, t marks small coefficients. At the origin s=0,t=1.
 for(int s=0;s<65536;s+=2){
     if(popcount(unsigned(s))%2)continue;
     for(int t=1;t<65536;t+=2){
         int k=popcount(unsigned(t));
         if(k>9) continue;
         int deficit=2*k,alpha=0;
         for(int j=0;j<16;j++)if(!Q(j)){
             int h=B[t][j]-2*B[s&t][j];
             int w=(j==0?4:0)-B[s][j]/2+h; // Z/4
             deficit+=3*w*h-2*h*h;
             alpha+=abs(w)%2;
         }
         if(deficit>12)continue;
         counts[{deficit,k,alpha}]++;
         assert(deficit==0 || deficit>=6);
         if(deficit>0 && alpha) continue;
         int high=0,odd=0,off=0;
         for(int j=0;j<16;j++){
             int h=B[t][j]-2*B[s&t][j];
             int z=(j==0?16:0)-2*B[s][j]+4*h;
             int v=3*z-16*h;
             if(h%4!=0)off++;
             if(!Q(j))continue;
             int a=abs(z)/4%2;
             odd+=a;
             if(deficit==0 && k==1){
                 assert(abs(z)==8+4*a && abs(v)==8+12*a);
             }
             if(deficit==0 && k==4){
                 assert((z==0 && v==0) || (abs(z)==24 && abs(v)==8));
                 high+=(h!=0);
             }
         }
         if(deficit==0) assert((k==1 && alpha==6 && odd==2) ||
                               (k==4 && alpha==0 && odd==0 && high==3 && off==0));
         if(deficit>0 && !alpha)assert((k==1 && deficit>=6) ||
             (k==2 && deficit==8) || (k==4 && deficit==12 && off>0) ||
             (k==6 && deficit==12));
     }
 }
 cout<<"deficit k O-odd normalized-blocks\n";
 for(auto [key,n]:counts)cout<<key[0]<<" "<<key[1]<<" "<<key[2]<<" "<<n<<"\n";
}
