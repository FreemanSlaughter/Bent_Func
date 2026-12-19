from pathlib import Path
files=['overview.md','balanced/degree.md','flat/nine.md','balanced/quadratic-slices.md','b1/hyperplanes.md','b2/slices.md','rotation/rotation.md']
sections=[]
for index,file in enumerate(files):
    s=Path(file).read_text().strip()
    if index==0:
        s=s.replace('## Guide to the proofs','## Guide to the proofs {.unnumbered}')
        first,rest=s.split('\n',1)
        s=first+' {.unnumbered}\n'+rest
    if index==5:
        s=s.replace('[16-point inequality](../b1/hyperplanes.md)','16-point inequality in the preceding note').replace('[profile check](profiles.py) and [output](profiles.txt)','profile check and output')
    breaks={2:['## The energy bounds','For even weight,','Take the half'],3:['## Excluding $r'],5:['## Counting the small'],6:['It remains to suppose', '## An obstruction','**Completing the corollary']}
    for prefix in breaks.get(index,[]):
        before,after=s.split(prefix,1)
        s=before.rstrip()+'\n\n'+r'\clearpage'+'\n\n'+prefix+after
    sections.append(s)
Path('build/notes.md').write_text('\n\n\\clearpage\n\n'.join(sections)+'\n')
