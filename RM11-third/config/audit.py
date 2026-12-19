"""Tie the generated list to every checker. Verify coverage without the quartic test."""
import ast
from pathlib import Path
from collections import Counter
from base import configs
from cut_models import DEFAULT
import quartic

index = {i:(a,E) for i,a,E in configs()}
assert sorted(index)==list(range(19))
special={6:'six_check',7:'seven_check',9:'model9',11:'mixed_check'}
assert sorted(DEFAULT+list(special)) == list(index)
for i,file in special.items():
    code = ast.parse(Path(file+'.py').read_text())
    points = [ast.literal_eval(x.value) for x in code.body
              if isinstance(x,ast.Assign) and any(isinstance(y,ast.Name) and
                                                  y.id=='E' for y in x.targets)]
    assert len(points)==1 and list(points[0])==index[i][1]
print('Affine cuts', *DEFAULT)
print('Projections', *special)
print('All 19 models covered exactly once.')
print('Supplementary quartic tests')
for i in (3,4,9,10,15,18):
    quartic.check(i,index[i][1])
