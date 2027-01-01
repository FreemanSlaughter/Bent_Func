#pragma once
int m272(int model,int x){
 switch(model){
 case 1:return (wt(x&63)+1)/2-int(bool(x&192))+int(bool(x&768));
 case 2:return (wt(x)+1)/2;
 case 3:return (wt(x&15)+1)/2-int(bool(x&48))-int(bool(x&192))+int(bool(x&768))+1;
 }
 abort();
}
int q272(int model,int x){return (m272(model,x)+4)%2;}
int B272(int model,int x){
 if(model==2){
   int k=wt(x);
   return 1^(k%4==3)^((k>>2)&1)^(__builtin_parity(x&63)&(x>>7)&(1^(x>>6)^(x>>8)));
 }
 return (m272(model,x)+5)%4<2;
}
