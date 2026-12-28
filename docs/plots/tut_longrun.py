# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
from style import docs, hs, np, plt, save, curve, legend, rows


def build():
    grid_n, etd43, etd54, dp54 = [], [], [], []
    times, plain, relaxed = [], [], []
    for sec, x, v1, v2, v3 in rows('tut_longrun'):
        if sec == 'grid':
            grid_n.append(float(x))
            etd43.append(float(v1))
            etd54.append(float(v2))
            dp54.append(float(v3))
        elif sec == 'energy':
            times.append(float(x))
            plain.append(float(v1))
            relaxed.append(float(v2))

    n = np.array(grid_n)
    etd43 = np.array(etd43)
    etd54 = np.array(etd54)
    dp54 = np.array(dp54)
    t = np.array(times)
    plain = np.array(plain)
    relaxed = np.maximum(np.array(relaxed), 1e-16)

    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.75), layout='constrained')

    curve(a, 0, n, etd43, 'ETDRK43')
    curve(a, 2, n, etd54, 'ETDRK54')
    curve(a, 1, n, dp54, 'LawsonDP54')
    ref = 1.40 * dp54[0] * (n / n[0]) ** 2
    a.plot(n, ref, color=hs.SLATE, ls=':', lw=1.0, label=r'$\propto n^2$')
    a.set(xscale='log', yscale='log', xlim=(54, 310), ylim=(8e2, 5.2e4),
          xlabel='Grid points  $n$', ylabel='Evaluations of $N$')
    a.set_xticks([65, 129, 257], labels=['65', '129', '257'])
    a.set_yticks([1e3, 1e4])
    a.minorticks_off()
    legend(a, cols=2)

    marks = list(range(1, len(t), 2))
    curve(b, 0, t, plain, 'ETDRK43', every=marks)
    curve(b, 1, t, relaxed, 'Relaxation', every=marks)
    b.axhline(np.finfo(float).eps, color=hs.SLATE, ls=':', lw=1.0,
              label=r'Machine $\varepsilon$')
    b.set(yscale='log', xlim=(0, 10.4), ylim=(4e-17, 1e-5),
          xticks=[0, 2, 4, 6, 8, 10],
          yticks=[1e-16, 1e-13, 1e-10, 1e-7],
          xlabel='Time  $t$', ylabel=r'Relative drift  $|E(t)-E_0|/E_0$')
    b.minorticks_off()
    legend(b, cols=2)

    problems = hs.check_overlaps(fig)
    assert not problems, 'Figure overlaps detected: ' + '; '.join(problems)

    save(fig, 'tut_longrun',
         'Left panel, evaluations of the nonlinear force against odd grid size 65, 129 and 257 on the dealiased periodic Korteweg-de Vries wave at tolerance 1e-7: ETDRK43 stays flat at 2981 calls and ETDRK54 at 4123 calls, while LawsonDP54 climbs roughly as n squared from 1580 to 25670 calls. Right panel, relative L2 energy drift over ten time units at tolerance 1e-4: plain ETDRK43 drifts linearly to 1.1e-6 while Relaxation(ETDRK43) stays at double-precision roundoff near 1e-16.')


build()
