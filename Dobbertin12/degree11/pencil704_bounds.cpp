// Finite half-rank and budget comparison for a zero nine-flat. See pencil704.md.
#include "phase576bounds.cpp"

int bounds[5][5][5];

void read_bounds(){
    // A missing entry represents an impossible triple of ranks.
    for(auto &a:bounds)for(auto &b:a)for(int &v:b)v=999;
    int i,j,r,l;
    while(cin>>i>>j>>r>>l){
        int& z=bounds[i][j][r]; z=min(z,l);
    }
    bounds[4][4][0]=0;
    bounds[4][4][1]=32;
    for(int k=2;k<=4;k++)bounds[4][4][k]=60;
    for(int i=0;i<5;i++)for(int j=i;j<5;j++)for(int k=0;k<5;k++)
        assert((bounds[i][j][k]<=128)==(j-i<=k&&k<=i+j));
}

void check_local(int *h,int p){
    for(int a=0;a<81;a++){
        int t=a,n=0,l=0,x[4]={};
        for(int i=0;i<4;i++,t/=3){
            int v=(t%3-1)*(16>>h[i]);
            n+=v!=0;l+=4*abs(v);
            for(int j=0;j<4;j++)x[j]+=__builtin_parity(j&i)?-v:v;
        }
        int s=0,e=0;
        for(int v:x){s+=abs(v);e+=max(0,abs(v)-1);}
        assert(s<=l);
        if(p==1)assert(e<=l-4*n);
        if(p>=2)assert(s+2*e<=3*l-8*n);
    }
}

int main(){
    read_bounds();
    for(int a=0;a<5;a++)for(int b=max(1,a);b<5;b++)for(int c=max(b,2);c<=min(4,a+b);c++){
        int z[]={0,a,b,c};
        int n=0,other=0;
        for(int q=0;q<625;q++){
            Data v={};
            int u=q,L=0,p=0,m=0;
            for(int &h:v.a){
                h=u%5;u/=5;
                L+=64<<h;m+=1<<(2*h);p+=h==4;
            }
            check_local(v.a,p);
            bool ok=true;
            for(int i=1;i<4;i++)for(int j=0;j<i;j++){
                int x=v.a[i],y=v.a[j];
                if((v.cost[i][j]=bounds[min(x,y)][max(x,y)][z[i^j]])>128)ok=false;
            }
            if(!ok)continue;
            for(int i=0;i<=62;i++)if(book.ok(2*i)){
                int D=2*((1236+6*i+7)/8);
                int k=1024+D/2;
                int M=p==0?L:p==1?L+k-4*m:(3*L+2*k-8*m)/3;
                int cap=min(M,2048)-128-4*D;
                if(cap<144)continue;
                int single=0;
                for(int h:v.a)single+=book.bill(h,book.cost[h][i][0]);
                if(single>cap||book.minc(v,2*i)>cap)continue;
                if(count(v.a,v.a+4,3)==4){n++;continue;}
                assert(a==2&&b==2&&c==2);
                assert(count(v.a,v.a+4,2)==3&&p==1);
                assert(book.cost[2][i][0]==0&&single+96>cap);
                other++;
            }
        }
        assert(n>0);
        cout<<a<<b<<c<<" "<<n<<" "<<other<<"\n";
    }
}
