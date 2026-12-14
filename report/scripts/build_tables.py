"""Build LaTeX table rows directly from the verified MATLAB JSON/CSV files."""
import csv
import json
from pathlib import Path

REPORT = Path(__file__).resolve().parents[1]
ROOT = REPORT.parent
A = json.loads((ROOT/'Lab2/verification/lab1/lab1_verification.json').read_text())
B = json.loads((ROOT/'Lab2/results/lab2_statistics.json').read_text())
OLD = json.loads((ROOT/'Lab1/results/metrics.json').read_text())
D = json.loads((ROOT/'Lab2/results/additional_diagnostics.json').read_text())
T = REPORT/'tables'

def write(name, rows):
    (T/(name+'.tex')).write_text('% Generated from measured MATLAB outputs; do not edit.\n' + '\n'.join(rows)+'\n'+r'\bottomrule'+'\n')

def num(v, digits=5):
    if v and (abs(v)<0.001 or abs(v)>=10000):
        mant, exp = f'{v:.{digits-1}e}'.split('e')
        return rf'${mant}\times10^{{{int(exp)}}}$'
    return f'{v:.{digits}g}'

names=('DataOne','DataTwo')
rows=[]
for i,name in enumerate(names,1):
    v=OLD[name]
    rows.append(f'Data{i} & {v["dcGain"]:.3f} & {v["halfAmplitudeFrequency"]:.4f} & '
                f'{num(v["minH"])} & {num(v["maxInverseGain"])} \\\\')
write('psf',rows)
rows=[]
for i,name in enumerate(names,1):
    a=A[name]
    rows.append(f'Data{i}, observed & '+ ' & '.join(num(v) for v in a['observedDistances'])+r' & -- & -- \\')
    rows.append(f'Data{i}, inverse & '+ ' & '.join(num(v) for v in a['inverseDistances'])+' & '
                +' & '.join(num(v) for v in a['inverseRange'])+r' \\')
write('inverse',rows)
rows=[]
for i,name in enumerate(names,1):
    for j,label in enumerate((r'$\Delta_2$',r'$\Delta_1$',r'$\Delta_\infty$')):
        rows.append(f'Data{i} & {label} & {num(A[name]["bestMu"][j],7)} & {num(A[name]["minima"][j],7)} & '
                    f'{num(OLD[name]["empiricalDistances"][j],7)} \\\\')
write('oracle',rows)
rows=[]
for kind,label in [('gradient','First differences'),('laplacian','Four-neighbour Laplacian'),('laplacian8','Eight-neighbour Laplacian'),('separable','Separable second differences')]:
    vals=[]
    for name in names:
        v=A[name]['penalties'][kind]; vals.extend([num(v['mu'],6),num(v['delta2'],6)])
    rows.append(label+' & '+' & '.join(vals)+r' \\')
write('penalties',rows)
rows=[]
quality=[]
for i,name in enumerate(names,1):
    for kind,label in [('gradient','Gradient'),('laplacian','Laplacian')]:
        s=B[name][kind]
        lo,hi=s['muCI95']
        rows.append(f'Data{i} & {label} & {s["gammaE"]:.3f} & {s["gammaX"]:.5f} & '
                    f'{s["mu"]:.6f} & {s["sigmaE"]:.5f} & [{lo:.6f}, {hi:.6f}] \\\\')
        quality.append(f'Data{i} & {label} & '+' & '.join(f'{v:.5f}' for v in s['distances'])
                       +f' & {s["posteriorStdMean"]:.4f} & {s["coverage2StdPercent"]:.2f}\\% \\\\')
write('hyperparameters',rows); write('quality',quality)
with (ROOT/'Lab2/results/sensitivity.csv').open(encoding='utf-8-sig',newline='') as f:
    sensitivity=list(csv.DictReader(f))
rows=[]
for label,title in [('different_seed','Different seed'),('truth_start','Reference-image start'),('noise_start','Strong-noise start'),('exact_gamma','Exact Gamma sampling'),('long_chain','3000 steps, burn-in 1000'),('intrinsic_rank','Intrinsic rank correction')]:
    vals=[]
    for name in names:
        row=next(r for r in sensitivity if r['Dataset']==name and r['Variant']==label)
        vals.extend([f'{float(row["Mu"]):.7f}',f'{float(row["MuDifferenceFromPrimaryPercent"]):+.3f}\\%'])
    rows.append(title+' & '+' & '.join(vals)+r' \\')
write('sensitivity',rows)
rows=[]
for i,name in enumerate(names,1):
    s=D[name]
    rows.append(f'Data{i} & '+' & '.join(f'{v:.3f}' for v in s['splitRhat'])
                +f' & {s["effectiveSamplesApprox"][2]:.1f} & {num(s["monteCarloSEParameters"][2],3)} \\\\')
write('diagnostics',rows)
print('Generated eight LaTeX tables from verified MATLAB outputs.')
