"""Compare unchanged upward code and representative arrays to TBR-M4b-2c."""
import ast
import csv
import subprocess
import sys
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from tbr.atmosphere import Extinction
from tbr.backward_table import BackwardTable
from tbr.model import make_model
from tbr.paths import ABS_FILE

prior=subprocess.check_output(['git','show','TBR-M4b-2c:Test_Backward_Ray/tbr/backward_table.py'],cwd=ROOT,text=True)
current=(ROOT/'tbr/backward_table.py').read_text()
def klass(source):
    return next(n for n in ast.parse(source).body if isinstance(n,ast.ClassDef) and n.name=='BackwardTable')
same_code=ast.dump(klass(prior),include_attributes=False)==ast.dump(klass(current),include_attributes=False)
namespace={'__name__':'tbr._m4b2c_reference','__package__':'tbr'}
exec(compile(prior,'<TBR-M4b-2c>','exec'),namespace)
ex=Extinction.from_file(ABS_FILE);model=make_model('primary',ex,400.)
a=namespace['BackwardTable'](model,ex,n_p=16,heights=[3500.,20000.,119900.])
b=BackwardTable(model,ex,n_p=16,heights=[3500.,20000.,119900.])
row=dict(reference='TBR-M4b-2c',n_per_piece=16,heights=3,
         upward_class_ast_identical=same_code,direct_bit_identical=np.array_equal(a.direct,b.direct),
         grazing_bit_identical=np.array_equal(a.grazing,b.grazing))
out=ROOT/'results/M4b2d_upward_invariance.csv'
with out.open('w',newline='') as f:
 w=csv.DictWriter(f,row.keys(),lineterminator='\n');w.writeheader();w.writerow(row)
with out.open() as f: assert len(list(csv.DictReader(f)))==1
print(out.read_text())
assert same_code and row['direct_bit_identical'] and row['grazing_bit_identical']
