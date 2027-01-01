// Call after W assigned; B[1],B[2],B[3] sorted as in idx.cpp.
// m==2 only. Cite pencil8.md. Returns safe lower bound for C+AB+qQ.
int pencilbound(){
 static const set<pair<vector<int>,vector<int>>> zeroPattern={
  {{22,22,22},{13,13,13,31}},
  {{22,22,22},{13,31,31,31}},
  {{22,33,33},{13,13,24,42}},
  {{22,33,33},{13,24,24,31}},
  {{22,33,33},{13,31,42,42}},
  {{22,33,33},{24,31,31,42}},
  {{22,44,44},{24,24,24,42}},
  {{22,44,44},{24,42,42,42}},
  {{34,34,34},{13,43,43,43}},
  {{34,34,34},{31,34,34,34}},
  {{34,43,43},{13,34,34,43}},
  {{34,43,43},{31,34,43,43}},
  {{44,44,44},{44,44,44,44}},
 };
 static const set<vector<int>> lines={
  {22,22,22},
  {22,22,32},
  {22,31,31},
  {22,31,32},
  {22,32,32},
  {22,33,33},
  {22,42,42},
  {22,42,43},
  {22,43,43},
  {31,31,32},
  {31,32,32},
  {31,33,42},
  {31,33,43},
  {32,32,32},
  {32,33,33},
  {32,33,42},
  {32,33,43},
  {32,42,42},
  {32,42,43},
  {32,43,43},
  {34,34,34},
  {34,43,43},
 };
 vector<int> b,w;
 for(int i=0;i<4;i++){
  if(i)b.push_back(10*B[i].i+B[i].k);
  w.push_back(10*W[i].i+W[i].k);
 }
 sort(b.begin(),b.end());sort(w.begin(),w.end());
 if(zeroPattern.count({b,w}))return 0;
 for(int i=0;i<4;i++)if(min(W[i].i,W[i].k)==0){
  // Q=R_i or R_i+q. Shift by q the two forms other than R_i unless i=0.
  vector<int> v;
  for(int j=1;j<4;j++)v.push_back(i&&i!=j?10*B[j].k+B[j].i:10*B[j].i+B[j].k);
  sort(v.begin(),v.end());
  if(!lines.count(v))return 30;
 }
 return 16;
}
