#include <cmath>
#include <algorithm>
// Flooding sum-product for the handoff parity check matrix, up to 25 iterations.
extern "C" void decode(int words,const double* llr,int* output){
 int v[256][5]={},deg[256]={};
 for(int i=0;i<256;i++){
  for(int j:{i,(13*i+1)%256,(37*i+2)%256})v[j][deg[j]++]=i;
 }
 for(int j=0;j<256;j++){
  v[j][deg[j]++]=256+j;
  if(j)v[j][deg[j]++]=255+j;
 }
 for(int b=0;b<words;b++,llr+=512,output+=256){
  double post[512],r[256][5]={},next[512];
  std::copy(llr,llr+512,post);
  for(int it=0;it<25;it++){
   std::copy(llr,llr+512,next);
   for(int j=0;j<256;j++){
    double t[5],pre[6]={1},suffix=1;
    for(int k=0;k<deg[j];k++){
     t[k]=std::tanh((post[v[j][k]]-r[j][k])/2);
     pre[k+1]=pre[k]*t[k];
    }
    for(int k=deg[j]-1;k>=0;k--){
     r[j][k]=2*std::atanh(std::clamp(pre[k]*suffix,-1+1e-14,1-1e-14));
     next[v[j][k]]+=r[j][k]; suffix*=t[k];
    }
   }
   std::copy(next,next+512,post);
   bool ok=true;
   for(int j=0;j<256 && ok;j++){
    bool parity=false;
    for(int k=0;k<deg[j];k++)parity^=post[v[j][k]]<0;
    ok=!parity;
   }
   if(ok)break;
  }
  for(int i=0;i<256;i++) output[i]=post[i]<0;
 }
}
