"""Check ground-blocked production rays with the MP tracer's own invariant."""
import csv
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from tbr.atmosphere import Extinction
from tbr.model import make_model
from tbr.mp_production_rk import trace
from tbr.paths import ABS_FILE
from scripts.gen_control import heights
from scripts.m4b2k_checks import write


def main():
    with (ROOT/'results/M4b2s_sweep.csv').open() as f:rows=list(csv.DictReader(f))
    angles=sorted({float(r['theta_deg']) for r in rows if r['branch']=='refused'})
    ex=Extinction.from_file(ABS_FILE);model=make_model('production',ex,400.);out=[]
    for theta in angles:
        got=trace(model,theta,heights());out.append(dict(theta_deg=theta,mp_rk_status=got['status'],original_table_status='ground-blocked',cells=10,agrees=got['status']=='ground'))
    write('M4b2s_mp_refusals.csv',out);print(out)

if __name__=='__main__':main()
