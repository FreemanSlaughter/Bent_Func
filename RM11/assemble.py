from pathlib import Path
files = [
    'overview', 'base/reduction', 'base/threshold', 'hyperplane/odd',
    'hyperplane/nine', 'b1codes/moments', 'b1codes/fourteen', 'b1codes/sixteen',
    'hyperplane/even', 'b2joint/rank6', 'base/branches', 'witness/bounds',
    'witness/p5', 'odd_peak/odd', 'odd_peak/distance', 'b1quartic/cosets',
    'b1quartic/two', 'b1quartic/complement', 'b1codes/affine',
    'b1codes/holes', 'b1codes/residue',
]
sections = []
for name in files:
    s = Path(name+'.md').read_text().strip()
    if name == 'overview':
        s = '\n'.join(line+' {.unnumbered}' if line.startswith('#') else line
                      for line in s.splitlines())
        s += '\n\n'+r'\clearpage'+'\n\n'+r'\setcounter{tocdepth}{1}'+'\n'+r'\tableofcontents'
    page_starts = {
        'base/reduction': ['**Four parallel slices.**'],
        'base/threshold': ['## A four-variable inequality'],
        'hyperplane/odd': ['## An indicator carried', '## Additional restrictions', 'Write $s_b,h_b$'],
        'hyperplane/nine': ['## Excluding the remaining'],
        'b1codes/moments': ['## Coordinates for the twelve', '## Forcing a pair'],
        'b1codes/sixteen': ['## A weighted sum test'],
        'b1codes/fourteen': ['## Short enumeration'],
        'b2joint/rank6': ['At $k=0$ we have', 'Every nonempty block has size four'],
        'witness/bounds': ['Take $h=23$', 'Scaling the input only', '## Derivative obstruction'],
        'witness/p5': ['## The residue zero'],
        'odd_peak/odd': ['## Flipping', '## The hyperplane estimate'],
        'odd_peak/distance': ['Choose any integer vector', '## Ruling out 17'],
        'b1quartic/cosets': ['## The phase'],
        'b1quartic/complement': ['**Rank zero.**'],
        'b1codes/affine': ['**Excluding zeros.**'],
        'b1codes/holes': ['## Identifying the frequency'],
        'b1codes/residue': ['## Finite test'],
    }
    for prefix in page_starts.get(name, []):
        before, after = s.split(prefix, 1)
        s = before.rstrip()+'\n\n'+r'\clearpage'+'\n\n'+prefix+after
    sections.append(s)
Path('build/notes.md').write_text('\n\n\\clearpage\n\n'.join(sections)+'\n')
