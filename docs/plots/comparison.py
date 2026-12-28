# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
import csv
import math
import re
from style import docs
from quantities import measured

# Read rankings and trials from one edition.
from os import environ
from pathlib import Path
results = Path(environ['BENCHMARKS'])/'comparisons/results'
report = (results/'ranking.md').read_text()
tables = []
for block in re.findall(r'(?m)(?:^\|.*\|\n?)+', report):
    lines = [[s.strip(' `') for s in row.strip('|').split('|')] for row in block.splitlines()]
    tables.append((lines[0],lines[2:]))
def table(column):
    return next(t for t in tables if column in t[0])

headers, candidates = table('Candidate')
target_text = headers[3].split()[-1]
target = 10.**int(target_text[2:].translate(str.maketrans('⁻⁰¹²³⁴⁵⁶⁷⁸⁹','-0123456789')))
budget = re.search(r'([\d,]+) (?:calls|for each other ranked wave)',report)[1]
margin = re.search(r'below (?:about )?(.+?) (?:are|as) inconclusive',report)[1]
codes = {r[0]:r[1] for r in candidates}
# The pair of Ding and Kang cannot be the default, and the ranking lists it among the specialists.
codes['DK'] = 'DingKang43()'
_, omissions = table('Omitted wave')
leaders = [s.split()[0] for s in omissions[0][1:]]
lead = codes[leaders[1]]
names, costs = table('Lowest')
calls = {r[0]:dict(zip(names[2:],r[2:])) for r in costs}
assert len(calls) == len(omissions)-1 and {'carried_bore','viscous_bore','falling_film'} <= calls.keys()
columns, specialists = table('soliton')
specialist = {r[0]:dict(zip(columns[1:],r[1:])) for r in specialists}
for wave, row in calls.items():
    row['DK'] = specialist[codes['DK']][wave]

selected = ['ETD','K','DK','DP','G1','G2']
assert leaders[1] in selected
def short(method):
    return re.sub(r'Lawson\(LawsonDP54\(\), (\d)\)',r' (\1)',method).removesuffix('()')
labels = {k:short(codes[k]) for k in selected}
metrics = {k: row for k, name, *row in candidates}
metrics['DK'], = (r[2:6] for r in table('Restriction')[1] if r[0]==codes['DK'])
def score_row(code):
    means = [cell.split()[0] for cell in metrics[code]]
    means = [measured(x) if x!='–' else x for x in means]
    ratio = float(metrics[code][1].split('/')[1].split()[0])
    worst = f'{ratio:.2f}' if ratio<100 else f'{ratio:.0f}'
    return [labels[code], *means[:2], worst, *means[2:]]

scores = dict(header=['Method',headers[2].split()[-1],target_text,'Worst',headers[4].split()[-1],'Time'],
              digits=[0]*6, rows=[score_row(code) for code in labels])

def cost(wave, method):
    return float(calls[wave][method])

film_ratio = cost('falling_film','DP') / cost('falling_film','G2')
_, refinement = table('Fine / coarse')
fine_cost = {method: fine for method, coarse, fine, factor in refinement}
for method in ('DP','G2'):
    assert fine_cost[codes[method]] != '–'

worst = metrics[leaders[1]][1]
krogstad_ratio = metrics['K'][1].split('/')[1].split()[0]
worst_ratio, worst_wave = worst.split('/')[1].split(' on ')
worst_ratio = worst_ratio.strip()
worst_wave = worst_wave.strip(' `')
etd_ratio = metrics['ETD'][1].split('/')[1].split()[0]
assert worst_wave in calls and float(worst_ratio) <= min(float(etd_ratio),float(krogstad_ratio))

def runs(wave, n=None):
    key = wave if n is None else f"{wave}_{n}"
    with (results / f'time_steppers_{key}.csv').open() as file:
        data = list(csv.DictReader(file))
    if {r['wave'] for r in data}!={wave} or len({(r['points'],r['reference']) for r in data})!=1:
        raise ValueError(f'Use one grid and one wave for {wave}.')
    if n is not None:
        assert int(data[0]["points"])==n
    return data

def series(data, code):
    return method_series(data,codes[code])

def method_series(data, method):
    group = [r for r in data if r['method']==method and 'budget' not in r['failure'].lower()]
    assert all(r['automatic']=='true' for r in group)
    return [(int(r['evaluations']),float(r['error']) if not r['failure'] else math.inf) for r in group]

def estimate(points, goal=target):
    # The qualifying run follows the last miss. Ignore budget stops only.
    j = len(points)
    while j and points[j-1][1] <= goal:
        j -= 1
    if len(points)-j<2:
        return None
    k = next((i for i in range(j,len(points)) if points[i][0]>0),None)
    if k is None:
        return None
    x,y = points[k]
    if j and 0<y<goal:
        a,b = points[j-1]
        if 0<a<x and math.isfinite(b) and math.log(y)<math.log(goal)<math.log(b):
            s = math.log(goal/y) / math.log(b/y)
            x = math.exp((1-s)*math.log(x)+s*math.log(a))
    return x

def verify(points,cell):
    x = estimate(points)
    if x is None:
        assert cell=='–',cell
    else:
        assert float(cell)==float(f'{x:.4g}'), (cell,x)

# Use the individual trials because the guide shows only six methods.
film = runs('falling_film')
tight = {m: round(estimate(series(film,m),1e-9)) for m in ('DP','G2')}
tight_ratio = tight['DP']/tight['G2']

# The train on three grids is a separate experiment against its exact profile.
grids = (65,129,257)
train = {m:[round(estimate(series(runs('cnoidal',n),m))) for n in grids] for m in ('DP','ETD')}
assert len(set(train['ETD']))==1
