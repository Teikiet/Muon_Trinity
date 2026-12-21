#!/usr/bin/env python3
"""Compare per-model DOPRI landing vectors at two refinement levels."""
import argparse,csv
from pathlib import Path
import numpy as np
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('coarse',type=Path);p.add_argument('fine',type=Path);p.add_argument('output',type=Path)
a=p.parse_args()
def read(path):
    with path.open() as f:return {int(r['record_row']):r for r in csv.DictReader(f)}
c,f=read(a.coarse),read(a.fine)
if c.keys()!=f.keys():raise SystemExit('record rows differ')
with a.output.open('w',newline='') as out:
    w=csv.writer(out);w.writerow(['record_row','model','coarse_status','fine_status','landing_change_m','converged_under_0p1mm'])
    valid=True
    for i in c:
        for model in ('smooth','grid'):
            cs,fs=c[i][model+'_status'],f[i][model+'_status']
            if cs!='hit' or fs!='hit':
                w.writerow([i,model,cs,fs,'',False]);valid=False;continue
            delta=np.linalg.norm([float(c[i][model+'_'+ax+'_m'])-float(f[i][model+'_'+ax+'_m']) for ax in 'xyz'])
            ok=delta<1e-4;valid &= ok;w.writerow([i,model,cs,fs,delta,ok]);print(i,model,delta,ok)
    print('all_converged',valid)
