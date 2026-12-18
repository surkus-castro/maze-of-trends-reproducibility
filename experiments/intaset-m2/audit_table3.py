"""Recover the exact terminal forecast used in both rows of manuscript Table 3."""
import argparse
import csv
from math import isclose
from pathlib import Path
from statistics import NormalDist

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('archived_separated_csv',type=Path)
p.add_argument('output',type=Path)
a=p.parse_args()
with a.archived_separated_csv.open() as f:
    rows=[r for r in csv.DictReader(f) if
          (r['terminal_pulses'],r['replicate'],r['method'])==('64','1','Confidence enclosure')]
assert {r['evidence_version'] for r in rows}=={'Mislabeled','Corrected'} and len(rows)==2
fields=['evidence_version','terminal_pulses','replicate','estimated_h1','estimated_h2','estimated_h3',
        'terminal_only_trend_forecast','recomputed_probability','terminal_forecast_percent']
out=[]
for row in rows:
    cdf=NormalDist().cdf
    prob=cdf(float(row['estimated_h1']))*cdf(float(row['estimated_h2']))
    assert isclose(prob,float(row['terminal_only_trend_forecast']),abs_tol=1e-11)
    out.append({**{k:row[k] for k in fields[:7]},'recomputed_probability':f'{prob:.12f}',
                'terminal_forecast_percent':f'{100*prob:.3f}'})
assert out[0]['recomputed_probability']==out[1]['recomputed_probability']
with a.output.open('w',newline='') as f:
    w=csv.DictWriter(f,fieldnames=fields)
    w.writeheader();w.writerows(out)
