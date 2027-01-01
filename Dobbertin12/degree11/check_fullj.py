"""Retest the rank data with the J-only lower bounds of fullj.md."""
import csv
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parent
src = (root / "check_detthree1024.cpp").read_text()
assert src.count('void run(){') == 1
src = src.split('void run(){')[0] + r'''
void run(){
 V.clear();R[0]={0,r};w=(r==2?2:0);
 for(int i=0;i<=2;i++)for(int k=0;k<=2;k++)if(tri(i,k,r))V.push_back({i,k});
 old.clear();known.clear();ranks(1);auto pairs=orbits();projections();further_setup();init_aff();
 for(int a=1;a<N;a++)gamma5[a]=gamma5[a&(a-1)]^wg[low(a)][a&(a-1)];
 int id,rank,types,bound;
 vector<array<int,3>> cases;
 map<int,int> tests;
 while(cin>>id>>rank>>types>>bound && id){
   assert(rank==2*r);
   cases.push_back({id,types,bound});
   for(int k:orbit(types))tests[k]=bound;
 }
 for(auto [P,Y]:pairs)for(int S=0;S<N;S++){
  TS z={0,P,Y,P^Y,S,P^S,Y^S,P^Y^S};
  int t=code(z);
  if(!tests.count(t)||known.count(t))continue;
  Row g=old.at(t);g.j=max(g.j,tests.at(t)*504);
  if(viable(z,g))known[t]=g;
 }
 for(auto [id,k,b]:cases){
   bool good=true;for(int t:orbit(k))if(!known.count(t))good=false;
   cout<<id<<" "<<2*r<<" "<<b<<" "<<good<<endl;
 }
}
}
int main(){d=3;n=32;for(r=2;r>=1;r--)plane3::run();}
'''

with (root / "open1024.csv").open() as f:
    cases = list(csv.reader(f))[1:]
jobs = []
for rank in [4, 2]:
    for i, row in enumerate(cases, 1):
        if int(row[0]) != rank:
            continue
        h = int(row[1])
        if rank == 4:
            assert h == 1
            bound = 74
        elif h == 0:
            bound = 76
        elif h == 1:
            bound = {"10": 74, "11": 74, "12": 75, "21": 76, "22": 76}[max(row[2:])]
        else:
            continue
        key = int(''.join(str(int(x, 3)) for x in row[2:]), 9)
        jobs.append(f'{i} {rank} {key} {bound}')
    jobs.append('0 0 0 0')
with TemporaryDirectory() as tmp:
    exe = Path(tmp) / 'fullj'
    subprocess.run(['g++', '-O3', '-march=native', '-std=c++17', '-I', str(root), '-x', 'c++', '-', '-o', str(exe)], input=src, text=True, check=True)
    checked = subprocess.run([str(exe)], input='\n'.join(jobs), text=True, capture_output=True, check=True).stdout
print('profile residual_rank J_floor survives')
print(checked, end='')
gone = [int(line.split()[0]) for line in checked.splitlines() if line.endswith(' 0')]
assert sorted(gone) == [1, 4, 5, 6, 9, 18, 19, 20, 21]
