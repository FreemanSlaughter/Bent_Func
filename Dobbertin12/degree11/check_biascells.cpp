// Graph enumeration and transform adapted from check_sym1024.cpp.
#include <bits/stdc++.h>
using namespace std;

int wt(int x){return __builtin_popcount(x);}
int id(int i,int j){return i*(i-1)/2+j;} // i>j
int edge(int g,int i,int j){return g>>id(max(i,j),min(i,j))&1;}

// Smallest adjacency mask among orders with nondecreasing degree.
int canon(int a,int n){
  int d[8]={};
  for(int i=0;i<n;i++)for(int j=0;j<i;j++)if(edge(a,i,j)){d[i]++;d[j]++;}
  int s[8];
  copy(d,d+n,s);
  sort(s,s+n);
  int v[8],best=INT_MAX;
  auto visit=[&](auto&& visit,int i,int used,int g)->void{
    if(g>=best)return;
    if(i==n){best=g;return;}
    for(int b=0;b<n;b++)if(!(used>>b&1)&&s[i]==d[b]){
      int h=g;
      for(int j=0;j<i;j++)h|=edge(a,b,v[j])<<id(i,j);
      v[i]=b;
      visit(visit,i+1,used|(1<<b),h);
    }
  };
  visit(visit,0,0,0);
  return best;
}

set<int> graphs(){
  set<int> reps={0};
  for(int n=2;n<=8;n++){
    set<int> next;
    for(int b:reps)for(int c=0;c<1<<(n-1);c++)
      next.insert(canon(b|(c<<id(n-1,0)),n));
    swap(reps,next);
  }
  assert(reps.size()==12346);
  return reps;
}

void transform(int *v){
  for(int i=1;i<256;i*=2)for(int j=0;j<256;j+=2*i)for(int k=0;k<i;k++){
    int x=v[j+k],y=v[j+k+i];
    v[j+k]=x+y;
    v[j+k+i]=x-y;
  }
}

using bits=bitset<256>;
using spectrum=array<int,256>;
bits A,Q,aff[512];
int tested0,passed0,sparse0,passed1,sparse1,df;
int dual[10];
void finaltest(const spectrum&W,int budget){
    // W on the only M=0 section. Multiplicity four.
    int margin=-100000000;
    for(int l=0;l<=20;l++){
        int cost=64*120+1332*l+192;
        for(int u=0;u<256;u++){
            int k=8-wt(u),v=abs(W[u]);
            int a=k<=1||k==8?30:k==4||k==5?-2:-6;
            int b=k<=1||k==8?-26:k==4||k==5?6:2;
            cost-=max({0,4*v-64+l*a,2*l*a-128});
            cost-=3*max({0,4*v-64+l*b,2*l*b-128});
        }
        margin=max(margin,cost-budget);
    }
    assert(margin>0);
}
void graph(int g){
    bits f=A;
    for(int x=0;x<256;x++)
        for(int i=1;i<8;i++)if(x>>i&1)
            f[x]=bool(f[x])^__builtin_parity((g>>id(i,0))&((1<<i)-1)&x);
    vector<pair<int,int>> V[2];
    spectrum W[2];
    for(int j=0;j<2;j++){
        bits active=j?~Q:Q;
        for(int i=0;i<512;i++)
            V[j].push_back({int(((f^aff[i])&~active).count()),i});
        sort(V[j].begin(),V[j].end());
        for(int x=0;x<256;x++)W[j][x]=active[x]*(1-2*f[x]);
        transform(W[j].data());
    }
    assert(V[1][0].first>=20);
    if(g==0||g==(1<<28)-1){
        assert(V[0][0].first==10&&V[0][0].second==0);
        assert(V[0][1].first>=58);
        assert(V[1][0].first==36);
    } else assert(V[0][0].first>=24);

    for(int m=0;m<=1;m++)for(int n:{496,528})for(int s:{0,1}){
        int j[4],minsum=0,p=0,v=0,I[4];
        for(int i=0;i<4;i++){
            int t=i==3?s:i<(n-480)/16-s,h=m^(i==3);
            j[i]=t^h;
            if(h)v+=136-16*t;else p+=120+16*t;
            minsum+=V[j[i]][0].first;
        }
        int b=136*n+63488-112*532-256-112*v-80*p;
        if(!m){
            int last=V[j[3]][0].first;
            auto visit=[&](auto&& self,int i,int k,int start)->void{
                if(i<3){
                    auto&r=V[j[i]];
                    for(int a=start;a<512;a++){
                        int k1=k+r[a].first-r[0].first;
                        if(224*(k1+10)>b)break;
                        I[i]=r[a].second;
                        self(self,i+1,k1,(i<2&&j[i]==j[i+1])?a:0);
                    }
                    return;
                }
                tested0++;
                int delta=64*p;
                for(int x=0;x<256;x++){
                    int a=W[j[0]][x^(I[0]&255)],d=W[j[1]][x^(I[1]&255)],c=W[j[2]][x^(I[2]&255)];
                    for(int y:{a+d+c,a+d-c,a-d+c,a-d-c})delta-=4*max(0,abs(y)-16);
                }
                int left=b-224*(k+10)-delta;
                if(left<0)return;
                passed0++;
                assert(left<192*(32+max(0,64-k)));
                if(left<224*(last-10))return;
                sparse0++;
                assert(n==496&&s==1&&k==30&&left==9664);
                assert((g==0||g==(1<<28)-1)&&I[0]==0&&I[1]==0&&I[2]==0);
            };
            visit(visit,0,minsum-last,0);
        } else {
            int delta=64*p;
            for(int w:W[s])delta-=16*max(0,abs(w)-16);
            auto visit=[&](auto&& self,int i,int k,int start)->void{
                if(i<4){
                    auto&r=V[j[i]];
                    for(int a=start;a<512;a++){
                        int k1=k+r[a].first-r[0].first;
                        if(224*k1+delta>b)break;
                        I[i]=r[a].second;
                        self(self,i+1,k1,(i<2&&j[i]==j[i+1])?a:0);
                    }
                    return;
                }
                passed1++;
                assert(n==528&&s==0);
                if(k==40){
                    sparse1++;
                    assert((g==0||g==(1<<28)-1)&&I[0]==0&&I[1]==0&&I[2]==0&&I[3]==0);
                    return;
                }
                int room=b-224*k;
                assert(room-delta<=3264&&k>=88);
                spectrum V;
                for(int u=0;u<256;u++)V[u]=W[0][u^(I[3]&255)];
                finaltest(V,room);
            };
            visit(visit,0,minsum,0);
        }
    }
}
void sixflats(){
    for(int i=1;i<256;i++)for(int j=i+1;j<256;j++)if((i^j)>j)for(int k=0;k<4;k++){
        bits D=aff[i+256*(k&1)]&aff[j+256*(k>>1)];
        spectrum W;
        for(int x=0;x<256;x++)W[x]=Q[x]?(1-2*(D^A)[x]):0;
        transform(W.data());
        int delta=64*120;
        for(int a:W)delta-=16*max(0,abs(a)-16);
        for(int m=0;m<512;m++){
            bits f=(A^D^aff[m]);
            int z=(f&~Q).count(),g=(D&~f).count()+(D&Q&f).count();
            int room=25536-224*30-224*z-192*g;
            if(room<delta)continue;
            df++;
            assert(room-delta<=3264);
            spectrum V;
            for(int u=0;u<256;u++)V[u]=W[u^(m&255)];
            finaltest(V,room);
        }
    }
}
int main(){
    for(int x=0;x<256;x++){
        A[x]=wt(x)<=2||wt(x)>=7;
        Q[x]=wt(x)/2%2;
        for(int j=0;j<512;j++)aff[j][x]=__builtin_parity(x&j)^(j>>8);
    }
    assert(Q.count()==120);
    for(int g:graphs())graph(g);
    sixflats();
    cout<<"M weight 256: "<<tested0<<" tests, "<<passed0<<" after even bound, "<<sparse0<<" sparse\n";
    cout<<"M weight 768: "<<passed1<<" after even bound, "<<sparse1<<" sparse. Six-flat records "<<df<<"\n";
}
