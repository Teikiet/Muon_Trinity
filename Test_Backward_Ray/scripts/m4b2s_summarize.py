"""Summarize sweep gates, worst cases and new/reused-zenith timings."""
import csv
import statistics
import sys
from pathlib import Path
ROOT=Path(__file__).resolve().parent.parent
sys.path.insert(0,str(ROOT))
from scripts.m4b2k_checks import write


def main():
    with (ROOT/'results/M4b2s_sweep.csv').open() as f:rows=list(csv.DictReader(f))
    with (ROOT/'results/M4b2s_tau_scores.csv').open() as f:tau={(float(r['theta_deg']),float(r['h_asl_m'])):r for r in csv.DictReader(f)}
    summary=[]
    for branch in ('direct','grazing'):
        sub=[r for r in rows if r['branch']==branch and r['position_m']]
        for source,metric,value,fail in (('independent','position_m','independent_position_m','independent_position_fail'),
                 ('independent','raw_time_ns','independent_raw_time_ns','independent_time_fail'),
                 ('independent','direction_urad','independent_direction_urad','independent_direction_fail'),
                 ('official','position_m','position_m','official_position_fail'),
                 ('official','raw_time_ns','raw_time_ns','official_time_fail'),
                 ('official','direction_urad','direction_urad','official_direction_fail')):
            worst=max(sub,key=lambda r:float(r[value]));summary.append(dict(branch=branch,source=source,metric=metric,cells=len(sub),
              failures=sum(r[fail]=='True' for r in sub),worst_value=worst[value],worst_theta_deg=worst['theta_deg'],worst_h_asl_m=worst['h_asl_m']))
        for source,key,fail in (('independent','independent_tau_ratio','independent_tau_fail'),('official','official_tau_ratio','official_tau_fail')):
            sub_tau=[tau[float(r['theta_deg']),float(r['h_asl_m'])] for r in sub]
            worst=max(sub_tau,key=lambda r:abs(float(r[key])-1));summary.append(dict(branch=branch,source=source,metric='tau_ratio_abs_deviation',cells=len(sub_tau),
              failures=sum(str(r[fail])=='True' for r in sub_tau),worst_value=abs(float(worst[key])-1),worst_theta_deg=worst['theta_deg'],worst_h_asl_m=worst['h_asl_m']))
    write('M4b2s_summary.csv',summary)
    timing=[];g=[r for r in rows if r['branch']=='grazing']
    for label,subset in [('new_zenith',[r for r in g if r['new_zenith']=='True']),('reused_zenith',[r for r in g if r['new_zenith']=='False'])]:
        timing.append(dict(case=label,count=len(subset),original_median_us=statistics.median(float(r['original_us']) for r in subset),
             split_median_us=statistics.median(float(r['split_us']) for r in subset),
             split_min_us=min(float(r['split_us']) for r in subset),split_max_us=max(float(r['split_us']) for r in subset)))
    write('M4b2s_timing.csv',timing);print('timing',timing,flush=True)

if __name__=='__main__':main()
