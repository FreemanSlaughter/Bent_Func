from pathlib import Path
parts={'overview': [],
'bound': ['## The finite problem'],
'fourteen/fibers': ['## Projection to the five-set', '## Completing the mixed moments'],
'config/cut': ['## Gram constraints', '## Completed sections'],
'config/six': [],
'config/seven': [],
'config/model9': ['## Supports and binary sums','## Three-shift sums'],
'config/eleven': ['## Mixed cubic'],
'implications': [],
'allodd/pencil': ['## The equality obstruction','## The quadratic sections'],
'local/local25': ['For an even total, all pairs'],
'search/mixed': ['## Search record'],
'orbits/subgroups': ['## Ruling out', '## Orders nine','## Search families'],
'config/algebra': ['For each two-set $I$', '## Coefficient calculation'],
'config/quartic-check': []}
sections=[]
for name,prefixes in parts.items():
    s=Path(name+'.md').read_text().strip()
    if name=="config/eleven":
        s+="\n\n"+Path("config/mixed.md").read_text().strip()
    if name=="orbits/subgroups":
        s+="\n\n## Search families"+Path("orbits/README.md").read_text().split("## Search families",1)[1]
    if name=='overview':
        s='\n'.join(line+' {.unnumbered}' if line.startswith('#') else line for line in s.splitlines())
        s+='\n\n'+r'\clearpage'+'\n\n'+r'\setcounter{tocdepth}{1}'+'\n'+r'\tableofcontents'
    for prefix in prefixes:
        first,last=s.split(prefix,1)
        s=first.rstrip()+'\n\n'+r'\clearpage'+'\n\n'+prefix+last
    sections.append(s)
Path('build/notes.md').write_text('\n\n\\clearpage\n\n'.join(sections)+'\n')
