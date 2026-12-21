"""Gate-A accounting distinguishes transport, refusal and reference failure."""
import numpy as np
from scripts import m7a_gate_batch as gate

class Vacuum:
    def N_and_dNdh(self, height):
        return 0.0, 0.0

def setup(monkeypatch, tmp_path):
    monkeypatch.setattr(gate, 'MODEL', Vacuum(), raising=False)
    monkeypatch.setattr(gate, 'STOP', tmp_path / 'STOP', raising=False)

def task(status='hit', target=90.):
    radius=gate.R
    c8=dict(status=status,x_m=radius+95,y_m=0,z_m=0,dx=-1,dy=0,dz=0,optical_path_m=5)
    return (7,np.array([radius+100.,0.,0.]),np.array([-1.,0.,0.]),
            np.array([radius+target,0.,0.]),np.array([1.,0.,0.]),0.,120000.,c8,95.)

def test_answer_and_refusal_are_distinct(monkeypatch,tmp_path):
    setup(monkeypatch,tmp_path)
    answer=gate.reference(task())
    assert answer['outcome']=='pass'
    assert abs(answer['optical_error_m']) < 1e-8
    bad=list(task()); bad[7]=dict(bad[7], optical_path_m=5.1)
    assert gate.reference(tuple(bad))['outcome']=='fail'
    refused=gate.reference(task('grazing'))
    assert refused['outcome']=='refused'
    assert refused['reference_status']=='hit'

def test_ground_before_plane_is_reference_failure(monkeypatch,tmp_path):
    setup(monkeypatch,tmp_path)
    result=gate.reference(task(target=-1.))
    assert result['outcome']=='ref-fail'
    assert result['reference_status']=='ref-fail'
