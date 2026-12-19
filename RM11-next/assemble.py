from pathlib import Path
parts={
 'overview':[],
 'map':[],
 'rankfour/rank4':['## Residue zero','## Residue two and normalization','## The finite certificate','For some four-bit vector'],
 'oddsets/thirteen':['## Testing the 29','## A cubic tensor','## A plane test'],
 'branches/project':[],
 'branches/rows':['## The endpoint','## Correlations'],
 'allodd/cubic':['## The complementary','## Four-bit projections','## Excluding both','## The lower ranks'],
 'search/search':['## Search scope'],
 'family/family':['## Counting linear changes'],
 'layers/layers':['## Peak at most 54','## Peak at most 50','## A second neighborhood'],
 'symmetry/symmetry':['## Order eleven','## Four independent','## Construction searches']
}
sections=[]
for name,prefixes in parts.items():
    s=Path(name+'.md').read_text().strip()
    if name=='overview':
        s='\n'.join(line+' {.unnumbered}' if line.startswith('#') else line for line in s.splitlines())
        s+='\n\n'+r'\clearpage'+'\n\n'+r'\setcounter{tocdepth}{1}'+'\n'+r'\tableofcontents'
    for prefix in prefixes:
        first,last=s.split(prefix,1)
        s=first.rstrip()+'\n\n'+r'\clearpage'+'\n\n'+prefix+last
    sections.append(s)
Path('build/notes.md').write_text('\n\n\\clearpage\n\n'.join(sections)+'\n')
