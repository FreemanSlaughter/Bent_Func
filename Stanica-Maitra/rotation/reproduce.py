"""Check the fourteen-variable result in a temporary directory.

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The default mode checks projections, spectra and published final candidates.
Use --full for a fresh search, or --replay work48 work12 to audit and
replay existing solver inputs and outputs for the two new searches.
"""
from argparse import ArgumentParser
from concurrent.futures import ThreadPoolExecutor
from os import environ
from pathlib import Path
from shutil import copy2
from subprocess import run, PIPE
from sys import executable
from tempfile import TemporaryDirectory

src=Path(__file__).resolve().parent

def match(path,text):
    reference=(src/path).read_text()
    if text.split()!=reference.split():
        raise ValueError(f'Output differs from {path}')
    print(f'Matched {path}',flush=True)

def run_text(*argv,data=None):
    return run(argv,cwd=work,check=True,text=True,input=data, stdout=PIPE).stdout

def python(script,*args):
    return run_text(executable,script,*args)

def compile_program(name):
    run(['g++','-O3','-std=c++20','-march=native',name+'.cpp','-o',name],cwd=work,check=True)

def brief():
    match('cases.txt',python('cases.py'))
    match('spectra14.txt',python('spectra14.py'))
    match('remaining.tsv',(work/'remaining.tsv').read_text())
    match('audit_projections.txt',python('audit_projections.py'))
    match('final_six.txt',python('final_six.py'))
    match('quadratics.txt',python('quadratics.py'))
    for group in ['48','12']:
        match('finalists'+group+'-checks.txt',python('finalists.py',group))

def earlier():
    print('Searching lower-degree diagonals',flush=True)
    match('diagonal14.txt',python('diagonal14.py'))
    for name,options in [('extreme',[]),('seventy',['--72'])]:
        print('Searching',name,flush=True)
        compile_program(name)
        match(name+'.txt',python('extreme.py',*options))

def searches(args):
    compile_program('audit_weights')
    compile_program('audit_kernels')
    match('audit_kernels.txt',run_text('./audit_kernels'))
    compile_program('audit_filters')
    weights='magnitude Q C D points rank\n'
    for j,(group,mag,driver,audit) in enumerate([
            ('48','16','families.py','audit_tables'),
            ('12','40','last12.py','audit_tables40')]):
        n=int(group)
        folder=work/('work'+group)
        print('Generating',n,'inputs',flush=True)
        python(driver,'--mode','inputs')
        match(audit+'.txt',python(audit+'.py',folder))
        for i in range(n):
            inp=folder/f'{i}.in'
            if args.replay:
                assert inp.read_bytes()==(args.replay[j]/inp.name).read_bytes(),inp.name
            weights+=run_text('./audit_weights',mag,data=inp.read_text())
        if group=='12':
            match('audit_filters.txt',''.join(run_text('./audit_filters',data=(folder/f'{i}.in').read_text())
                                              for i in range(n)))
        if not args.replay:
            compile_program('family'+group)
        def case(i):
            path=folder/f'{i}.out'
            if args.replay:
                copy2(args.replay[j]/path.name,path)
            else:
                with (folder/f'{i}.in').open() as fi,path.open('w') as fo:
                    run(['./family'+group],cwd=work,stdin=fi,stdout=fo,check=True)
            print(f'Completed group {group} index {i}',flush=True)
        with ThreadPoolExecutor(args.jobs) as pool:
            list(pool.map(case,range(n)))
        match('families'+group+'.txt',python(driver,'--mode','replay'))
        match('finalists'+group+'-checks.txt',python('finalists.py',group,'--pack',folder))
        match('finalists'+group+'.txt',(work/('finalists'+group+'.txt')).read_text())
    match('audit_weights.txt',weights)

if __name__=='__main__':
    if not __debug__ or environ.get('PYTHONOPTIMIZE'):
        raise SystemExit('Use Python with assertions enabled.')
    parser=ArgumentParser(description=__doc__)
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument('--full',action='store_true')
    mode.add_argument('--replay',nargs=2,type=Path,metavar=('WORK48','WORK12'))
    parser.add_argument('--jobs',type=int,default=4,help='Number of parallel cases or OpenMP threads')
    args=parser.parse_args()
    assert args.jobs>=1
    environ['OMP_NUM_THREADS']=str(args.jobs)
    with TemporaryDirectory() as tmp:
        work=Path(tmp)
        for item in src.iterdir():
            if item.suffix in ('.py','.cpp','.hpp','.txt','.tsv'):
                copy2(item,work/item.name)
        brief()
        if args.full:earlier()
        if args.full or args.replay:
            searches(args)
        else:
            print('Short checks complete. Use --full for exhaustive replication.')
