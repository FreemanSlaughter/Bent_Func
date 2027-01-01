// Mixed-rank floors for a=16,24,28,30. See mixed_b672.md.
#include "finish_t672.cpp"
static int slopeMin(int *w,int mu){
    if(!mu)return 3*accumulate(w,w+8,0);
    int best=1000;
    for(int I=1;I<256;I++){
        int x=0,y=0;
        for(int j=0;j<8;j++)if((I>>j)&1)x+=max(32,w[j]);else y+=w[j];
        best=min(best,3*(y+max(mu,x)));
    }
    return best;
}
// From the eight labels, keep only rank six.  Identify radicals using a
// reduced basis, and bound the size of a simultaneous set of light labels.
static void radicalBounds(int *p,int *r,int &g,int &m,int &h){
    int P[8][8]={},D[8][2]={};g=0;m=0;h=0;
    for(int i=0;i<8;i++)if(r[i]==3){
        int *a=P[g],b[8]={},c[8]={};
        for(int j=0,z=0;j<8;j++)for(int k=0;k<j;k++,z++)
            if(p[i]>>z&1)a[j]|=1<<k,a[k]|=1<<j;
        int n=0;
        for(int j=0;j<8;j++){
            int x=a[j],q=1<<j;
            while(x){
                int t=__builtin_ctz(x);
                if(!b[t]){b[t]=x;c[t]=q;break;}
                x^=b[t];q^=c[t];
            }
            if(!x)D[g][n++]=q;
        }
        assert(n==2);
        int t=1;
        for(int j=0;j<g;j++)t+=(D[j][0]==D[g][0]&&D[j][1]==D[g][1]);
        m=max(m,t);g++;
    }
    for(int mask=(1<<g)-1;mask>0;mask--){
        int count=__builtin_popcount(mask);if(count<=h)continue;
        int a[8]={},B[8]={},l=0;
        for(int i=0;i<g;i++)if(mask>>i&1)for(int v:D[i]){
            while(v){
                int t=__builtin_ctz(v);
                if(!a[t]){a[t]=v;B[l++]=v;break;}
                v^=a[t];
            }
        }
        if(l>4)continue;
        bool good=true;
        if(l==4)for(int i=0;i<g;i++)if(mask>>i&1){
           int b=0;
           for(int j=0;j<l;j++){
              int w=0;for(int z=B[j];z;z&=z-1)w^=P[i][__builtin_ctz(z)];
              for(int k=0;k<j;k++)b|=__builtin_parity(w&B[k]);
           }
           if(!b)good=false;
        }
        if(good)h=count;
    }
}
extern "C" void improve(int n,int *p,int *mus,int *out){
 for(int t=0;t<n;t++,p+=8,out+=3){
    int mu=mus[t],g,m,h,r[8]; L G[8];
    for(int j=0;j<8;j++){
       r[j]=half(p[j]);G[j]=divsq(p[j]);assert(!mu||r[j]<4);
    }
    radicalBounds(p,r,g,m,h);
    // For a=16 try every zero odd word. Its polar must have rank four.
    int zero=9999;
    for(int j=0;j<8;j++)if(r[j]==2){
        int e=0,w[8];
        for(int k=0;k<8;k++){
            int v=wt(G[k]^G[j]);
            if(r[k]==3)v=max(v,24);
            if(r[k]<2)v=max(v,16);
            w[k]=v;
            e+=max(costw[r[k]][v],r[k]==4?120:0);
        }
        zero=min(zero,max(e,slopeMin(w,mu)));
    }
    for(int i=0;i<3;i++){
        int w[8],H[8],v=0;
        for(int j=0;j<8;j++){
            if(r[j]==4)w[j]=H[j]=(i==0?40:i==1?38:32);
            else if(r[j]==3){
                ++v;
                w[j]=(i==0?(v<=h?24:32):i==1?(v<=m?16:28):24);
                H[j]=i==0?32:i==1?28:24;
            }
            else if(r[j]==2)w[j]=H[j]=16;
            else w[j]=H[j]=(i==0?16:i==1?24:28);
        }
        int v0=slopeMin(w,mu);
        if(mu)v0=min(v0,3*accumulate(H,H+8,0));
        if(i==0)v0=min(v0,zero);
        out[i]=v0;
    }
 }
}
