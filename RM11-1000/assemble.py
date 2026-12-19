from pathlib import Path
import re

parts={
 'overview': [],
 'search': ['## Reproducing the search'],
 'catalog': ['## Two matching tables'],
 'equivalence': [],
 'stabilizer': [],
 'sections/pencil/pencil': ['## A local cost','## Bounding the marks','## The pencil test'],
 'sections/odd/odd': ['## Rank eight','## Exact enumeration','## Incidence and energy','## The final incidence pattern'],
 'sections/four/four': ['## Enumerating four-bit blocks','## Excluding','## Residue two'],
 'sections/six/six': ['## The pure quartic','## Vanishing pure quartic','## Excluding zero','## The last parity'],
 'sections/joint/joint': ['## A common weight bound','## Incidences and collisions','## A graph on','## The four odd sections']}
sections=[]
for name,prefixes in parts.items():
    s=Path(name+'.md').read_text().strip()
    s=re.sub(r'\[([^\]]+)\]\((?:\.\./[a-z]+/)?[a-z]+\.md\)',r'**\1**',s)
    if name=='overview':
        s='\n'.join(line+' {.unnumbered}' if line.startswith('#') else line for line in s.splitlines())
        s+='\n\n'+r'\setcounter{tocdepth}{1}'+'\n'+r'\tableofcontents'
    for prefix in prefixes:
        first,last=s.split(prefix,1)
        s=first.rstrip()+'\n\n'+r'\clearpage'+'\n\n'+prefix+last
    sections.append(s)
Path('build/notes.md').write_text('\n\n\\clearpage\n\n'.join(sections)+'\n')
