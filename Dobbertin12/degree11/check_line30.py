"""Expand W=Q, J attaining zero, h<=2. Read check_detproducts output."""
from collections import Counter
from pathlib import Path
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parent
src = (root / 'check_detline1088.cpp').read_text()
def replace_once(a, b):
    global src
    assert src.count(a) == 1
    src = src.replace(a,b)

replace_once('if(!canon())return;', 'if(a[1].code()!=30 || off || !canon())return;')
replace_once('if(f+J+cost<=3264)best=min(best,f+max(J+cost,single(i,k,u,f,J)));',
'''if(f+J+cost<=3264){
 int value=f+max(J+cost,single(i,k,u,f,J));
 best=min(best,value);
 if(value<=3264 && h<=2){
  // Three labels projecting to the quotient by the w direction.
  int l=2;
  for(int b:{2,4,6})if(a[b].p+a[b].n==0)l=b;
  assert(a[l].p+a[l].n==0);
  int m=(l==2)?4:2;
  assert(a[m].str()==a[l^m].str() && a[m^1].str()==a[l^m^1].str());
  assert(a[1].str()==a[l^1].str() && !u.p && u.n==n1);
  cout<<"row "<<n0<<" "<<a[1].str()<<" "<<a[m].str()<<" "<<a[m^1].str()<<" "<<i<<k<<" "<<f<<" "<<gain(u)<<" "<<J<<endl;
 }
}''')
with tempfile.TemporaryDirectory() as d:
    exe = Path(d)/'line'
    subprocess.run(['g++','-O3','-std=c++17','-march=native','-x','c++','-','-o',str(exe)],
                   input=src, text=True, check=True)
    got = subprocess.run([str(exe)], stdin=sys.stdin, text=True, capture_output=True, check=True)
rows = Counter(k for k in got.stdout.splitlines() if k.startswith('row '))
print('count, n0, W, U, U+W, global W type, f, gain, J')
for line, n in sorted(rows.items()):
    print(n, *line.split()[1:])
assert rows == Counter({
    'row 64 30.0.64 03.0.0 30.0.64 40 722 330 2296': 1,
    'row 64 30.0.64 03.28.36 30.28.28 40 815 31 2296': 3,
    'row 64 30.0.64 12.16.16 21.16.48 40 768 152 2352': 1,
    'row 64 30.0.64 12.24.40 21.24.24 40 798 70 2352': 1,
    'row 64 30.0.64 13.12.20 31.12.44 40 670 110 2380': 1,
    'row 64 30.0.64 22.16.32 22.16.32 40 616 0 2436': 1,
    'row 64 30.28.28 03.28.36 30.0.64 31 784 0 2156': 3,
    'row 72 30.0.72 12.12.20 21.12.52 40 788 172 2352': 1,
    'row 72 30.0.72 13.8.24 31.8.48 40 690 130 2380': 1,
    'row 72 30.0.72 22.12.36 22.12.36 40 628 12 2436': 1,
    'row 72 30.24.32 03.24.40 30.0.72 41 784 0 2156': 3,
})
