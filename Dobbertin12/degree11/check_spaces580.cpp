// Independent enumeration for the signed comparison at weight 580. See vary580.md.
// For each ten-bit model B of weight b<=276 and each rank d in {4,6,8} this program lists every
// linear d-space R of frequencies directly from reduced echelon bases, keeps those with
//     sum over nonzero a in R of |F(a)| >= N,   N=b+2^(d/2)(b+m-W),  m=512-2^(9-d/2),
// where F is the unnormalized transform of the indicator B, and on each retained space finds every
// quadratic sign S with S(0)=1 and sum F S = -N over the nonzero points. A sign is bent when its
// transform along R has constant magnitude 2^(d/2). Only a bent sign comes from a quadratic L.
// At ranks four and six a second exhaustive pass tries every quadratic part and all linear terms.
// It also tests rank two directly. For every plane of normals, every offset and every slope k the
// sum of (-1)^(B+L) for L=1_flat+k.x is (h(k)-a h(k+i)-c h(k+j)-ac h(k+i+j))/2 with h the transform
// of (-1)^B. Slopes outside the plane give the balanced rank-two words, slope zero gives the flats.
// Usage: check_spaces580 [W]   with the nine model tables on standard input (from check_vary580.py).
// W defaults to 580. With W=544,548,560 the model of weight 232 has bent solutions (positive control).
#include <bits/stdc++.h>
using namespace std;
static int W=580;
static int F[1024];
static long long nall,nspaces,nmatch,nbent,nmatch2,nbent2;
static int d,N;
static int pts[256];
static int vals[256],sg[256];

static int p(int x){return (__builtin_popcount(x)+1)/2;}
static int model(int id,int x){
    int m,c=0;
    switch(id){
    case 0:m=p(x)-1;break;                                            // 232
    case 1:m=p(x&63)+p(x&192)+p(x&768)-2;break;                       // 260, blocks 6,2,2
    case 2:m=p(x&15)+p(x&240)-p(x&768);break;                         // 264, blocks 4,4,2
    case 3:m=p(x&15)+p(x&240)+p(x&768)-2;break;                       // 268, blocks 4,4,2
    case 4:m=p(x&63)-p(x&192)+p(x&768);break;                         // 272 model 1
    case 5:m=p(x)-1;c=__builtin_parity(x&63)&(x>>7)&(1^(x>>6)^(x>>8))&1;break; // 272 model 2
    case 6:m=p(x&15)-p(x&48)-p(x&192)+p(x&768)+1;break;               // 272 model 3
    case 7:m=p(x&48)+p(x&192)+p(x&768)-p(x&15);c=((x&48)==0)&&(((x>>6)^(x>>9))&1);break; // 276 model 1
    default:m=p(x&15)+p(x&48)+p(x&192)+p(x&768)-2;                    // 276 model 2
    }
    int r=((m%4)+4)%4;
    return (r==0||r==3)^c;
}
static const int weights[9]={232,260,264,268,272,272,272,276,276};

static void wht(int*t,int n){
    for(int h=1;h<n;h<<=1)for(int i=0;i<n;i+=2*h)for(int j=i;j<i+h;j++){int a=t[j],b=t[j+h];t[j]=a+b;t[j+h]=a-b;}
}
static bool bent(const int*s){
    int t[256],n=1<<d;
    for(int i=0;i<n;i++)t[i]=s[i];
    wht(t,n);
    for(int i=0;i<n;i++)if(abs(t[i])!=(1<<(d/2)))return false;
    return true;
}
// Depth-first search over affine extensions. Level k fixes the signs on points 2^k..2^(k+1)-1.
// Relative to the most negative sum, a choice with signed sum s on the new coset loses A+s.
static void dfs(int k,int budget){
    if(k==d){
        if(budget==0){nmatch++;if(bent(sg))nbent++;}
        return;
    }
    int n=1<<k,t[128],A=0;
    for(int i=0;i<n;i++){t[i]=sg[i]*vals[n+i];A+=abs(vals[n+i]);}
    wht(t,n);
    for(int l=0;l<n;l++)for(int e=0;e<2;e++){
        int loss=A+(e?-t[l]:t[l]);
        if(loss>budget)continue;
        for(int i=0;i<n;i++)sg[n+i]=sg[i]*((__builtin_parity(i&l)^e)?-1:1);
        dfs(k+1,budget-loss);
    }
}
// Exhaustive second pass: every homogeneous quadratic on d coordinates in Gray code order,
// with one transform for all linear terms. No pruning is used here.
static void exhaustive(){
    int n=1<<d,np=d*(d-1)/2;
    vector<int> pm;
    for(int i=0;i<d;i++)for(int j=i+1;j<d;j++)pm.push_back((1<<i)|(1<<j));
    int cur[64],t[64],s[64];
    for(int x=0;x<n;x++)cur[x]=1;
    long long gray=0;
    for(long long step=0;step<(1LL<<np);step++){
        if(step){
            int e=__builtin_ctzll(step);
            gray^=1LL<<e;
            for(int x=0;x<n;x++)if((x&pm[e])==pm[e])cur[x]=-cur[x];
        }
        for(int x=0;x<n;x++)t[x]=cur[x]*vals[x];
        wht(t,n);
        for(int l=0;l<n;l++)if(t[l]==-N){
            nmatch2++;
            for(int x=0;x<n;x++)s[x]=cur[x]*(__builtin_parity(x&l)?-1:1);
            if(bent(s))nbent2++;
        }
    }
}
static void space(){
    // pts[0..2^d) is the whole space. Reorder a basis greedily by the largest |F| for the search.
    int n=1<<d,A=0;
    nall++;
    for(int i=1;i<n;i++)A+=abs(F[pts[i]]);
    if(A<N)return;
    nspaces++;
    vector<int> order(pts+1,pts+n);
    stable_sort(order.begin(),order.end(),[](int a,int b){return abs(F[a])>abs(F[b]);});
    int q[256];q[0]=0;int size=1;
    set<int> in={0};
    for(int v:order){
        if(in.count(v))continue;
        for(int i=0;i<size;i++){q[size+i]=q[i]^v;in.insert(q[size+i]);}
        size*=2;
        if(size==n)break;
    }
    assert(size==n&&(int)in.size()==n);
    for(int i=0;i<n;i++)vals[i]=F[q[i]];
    vals[0]=0;sg[0]=1;
    dfs(0,A-N);
    if(d<=6)exhaustive();
}
// Reduced echelon bases from the lowest pivot upward. A new vector has a one at its pivot c,
// zeros at all smaller pivots and arbitrary bits at the other positions below c. Earlier vectors
// lie below c, so every space arises exactly once.
static void up(int k,int size,int lastpiv,int pivmask){
    if(k==d){space();return;}
    for(int c=lastpiv+1;c<=10-(d-k);c++){
        int freepos[10],nf=0;
        for(int i=0;i<c;i++)if(!(pivmask>>i&1))freepos[nf++]=i;
        for(int f=0;f<(1<<nf);f++){
            int v=1<<c;
            for(int i=0;i<nf;i++)if(f>>i&1)v|=1<<freepos[i];
            for(int i=0;i<size;i++)pts[size+i]=pts[i]^v;
            up(k+1,2*size,c,pivmask|(1<<c));
        }
    }
}
int main(int argc,char**argv){
    if(argc>1)W=atoi(argv[1]);
    for(int id=0;id<9;id++){
        int b=0;
        static int B[1024];
        for(int x=0;x<1024;x++){
            int bit;
            if(scanf("%1d",&bit)!=1){fprintf(stderr,"missing model table\n");return 1;}
            B[x]=model(id,x);
            assert(B[x]==bit);      // same table as the Python checker
            b+=B[x];
        }
        assert(b==weights[id]);
        for(int x=0;x<1024;x++)F[x]=1-2*B[x];
        wht(F,1024);
        long long flats=0,balanced=0,planes=0;
        const int need=2*(1024-2*(W-b));     // twice the sum of (-1)^(B+L) when wt(B+L)=W-b
        // Control of the four-term formula on actual words L=(i.x+al)(j.x+be)+k.x, counted directly.
        for(int trial=0;trial<64;trial++){
            int i=1+(trial*37)%1023,j=1+(trial*101+5)%1023,k=(trial*211+7)%1024;
            if(i==j)continue;
            for(int al=0;al<2;al++)for(int be=0;be<2;be++){
                int sum=0;
                for(int x=0;x<1024;x++){
                    int l=((__builtin_parity(x&i)^al)&(__builtin_parity(x&j)^be))^__builtin_parity(x&k);
                    sum+=1-2*(B[x]^l);
                }
                int a=al?1:-1,c=be?1:-1;
                assert(F[k]-a*F[k^i]-c*F[k^j]-a*c*F[k^i^j]==2*sum);
            }
        }
        for(int i=1;i<1024;i++)for(int j=i+1;j<1024;j++){
            if((i^j)<j)continue;
            planes++;
            for(int a=-1;a<=1;a+=2)for(int c=-1;c<=1;c+=2)for(int k=0;k<1024;k++){
                int v=F[k]-a*F[k^i]-c*F[k^j]-a*c*F[k^i^j];
                if(abs(v)!=abs(need))continue;
                if(k==0){if(v==need)flats++;}
                else if(k!=i&&k!=j&&k!=(i^j))balanced++;
            }
        }
        assert(planes==174251);
        printf("model %d weight %d rank 2 flats %lld balanced words %lld\n",id+1,b,flats,balanced);
        for(int x=0;x<1024;x++)F[x]=B[x];
        wht(F,1024);
        assert(F[0]==b);
        for(d=4;d<=8;d+=2){
            int m=512-(512>>(d/2));
            N=b+(1<<(d/2))*(b+m-W);
            nall=nspaces=nmatch=nbent=nmatch2=nbent2=0;
            pts[0]=0;
            up(0,1,-1,0);
            assert(nall==(d==8?174251LL:53743987LL));   // Gaussian binomial coefficients
            if(d<=6)assert(nmatch==nmatch2&&nbent==nbent2);
            printf("model %d weight %d rank %d N %d spaces %lld sign matches %lld bent %lld\n",
                   id+1,b,d,N,nspaces,nmatch,nbent);
            fflush(stdout);
        }
    }
    return 0;
}
