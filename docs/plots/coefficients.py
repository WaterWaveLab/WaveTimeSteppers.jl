# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""The formulas of the methods as tables for the book and the pages, from docs/data/tableaux.csv and methods.csv."""
from decimal import Decimal
from style import rows
from quantities import measured

LOW = str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉')
SHORT = dict(LawsonRK43='tableauRK43', LawsonBS32='tableauBS32', LawsonCashKarp54='tableauCashKarp', LawsonDP54='tableauDormandPrince')
LONG = {'LawsonTsit54': 'stagesTsitouras', **{f'LawsonVerner({p})': f'stagesVerner{p}' for p in (6, 7, 8, 9)}}

def entry(text):
    """A coefficient as it is printed: a fraction, a number with √6, or a decimal without needless zeros."""
    if 'e' in text:
        text = format(Decimal(text), 'f')
        text = text.rstrip('0').rstrip('.') if '.' in text else text
    return text.replace('-', '−')

def mark(letter, *index):
    return letter + (',' if max(index) > 9 else '').join(str(i).translate(LOW) for i in index)

def parts(method):
    table = {}
    for name, part, i, j, value in rows('tableaux'):
        if name == method:
            table.setdefault(part, {})[int(i), int(j)] = value
    return table

def butcher(method):
    """The nodes on the left, one row for each stage, and the weights of both results below."""
    table = parts(method)
    n = len(table['c'])
    line = lambda first, part, i: [first] + [entry(table[part].get((i, j), '')) for j in range(1, n+1)]
    return dict(header=['Node', *(f'Force {j}' for j in range(1, n+1))], digits=[0]*(n+1),
                rows=[line(entry(table['c'][i, 1]), 'a', i) for i in range(1, n+1)] + [line(p.replace('*', '⋆'), p, 1) for p in ('b', 'b*')])

def stages(method):
    """One row for each stage, with its node and the coefficients that differ from zero."""
    table = parts(method)
    def terms(part, i):
        name = (lambda j: mark('a', i, j)) if part == 'a' else (lambda j: mark(part.replace('*', '⋆'), j))
        return '; '.join(f'{name(j)} = {entry(v)}' for (row, j), v in sorted(table[part].items()) if row == i)
    return dict(header=['Stage', 'Node', 'Coefficients'], digits=[0]*3,
                rows=[[i, entry(table['c'][i, 1]), terms('a', i) or '–'] for i in range(1, len(table['c'])+1)]
                    + [[p.replace('*', '⋆'), '–', terms(p, 1)] for p in ('b', 'b*')])

def overview():
    table = dict(header=['Method', 'Order', 'Companion', 'Calls, tolerance', 'Calls, equal steps',
                         'Limit, frequency', 'Limit, damping', 'Error constant'], digits=[0]*8, rows=[])
    limit = lambda s: '0' if float(s) == 0 else f'{float(s):.3f}'
    for name, order, companion, _, adaptive, equal, imaginary, negative, error, _ in rows('methods'):
        table['rows'].append([name if ')' in name else name+'()', int(order), companion or '–', adaptive or '–', int(equal),
                              limit(imaginary), limit(negative), measured(float(error), 3) if error else '–'])
    return table

numbers = dict(methods=overview(), **{key: butcher(m) for m, key in SHORT.items()}, **{key: stages(m) for m, key in LONG.items()})
