#pragma once
// The two models at weight 276, blocks of sizes 4,2,2,2.
inline int p276(int x){return (__builtin_popcount(x)+1)/2;}
inline int m276(int c,int x){
 int a=p276(x&15),b=p276((x>>4)&3),d=p276((x>>6)&3),e=p276((x>>8)&3);
 return (c==1?-a:a-2)+b+d+e;
}
inline int q276(int c,int x){return m276(c,x)&1;}
inline int P276(int c,int x){return c==1&&!(x&48)&&__builtin_parity(x&576);}
inline int B276(int c,int x){int r=m276(c,x)&3;return (r==0||r==3)^P276(c,x);}
