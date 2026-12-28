# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Turn the bore, train and comparison measurements into the chapter's tables."""
import math
import comparison as bench
from style import rows
from quantities import measured, time_text, tolerance


def cost(wave, method):
    trials = bench.series(bench.runs(wave), method)
    bench.verify(trials, bench.calls[wave][method])
    return round(bench.estimate(trials))


def chapter_numbers(number):
    calls = {}
    for method, location, count, tol, error in rows('current'):
        assert float(error) < bench.target
        calls.setdefault(method, {})[location] = int(count)
    table = dict(header=['Method','No current','Current in N','Current in L'],
                 digits=[0]*4, rows=[[name,r['none'],r['N'],r['L']] for name,r in calls.items()])
    dp = calls['LawsonDP54']
    gain = round(dp['N']/dp['L'])
    words = 'zero one two three four five six seven eight nine ten'.split()

    predicted = {int(n):int(p) for n,p in rows('growth_cost')}
    gaps = [100*(predicted[n]/actual-1) for n,actual in zip(bench.grids,bench.train['DP'])]
    rates = rows('etd_growth')
    dp_peaks = []
    for n in ('33','65'):
        grid = [r for r in rates if r[0]==n]
        assert [float(r[1]) for r in grid] == [j/20 for j in range(1,2001)]
        dp_peaks.append(max(float(r[5]) for r in grid))
        assert dp_peaks[-1] > 100
    # The text gives a strict upper bound to one decimal place on this sample.
    peak = max(float(r[2]) for r in rates)
    bound = (math.floor(10*peak)+1)/10
    frames = dict(header=['Train','Method','Laboratory','Moving frame'],digits=[0]*4,rows=[])
    prices = {(float(a),int(v),m):int(n) for a,v,m,n in rows('frames')}
    for a, label in [(0.,'Exact'),(1e-3,'Slightly disturbed')]:
        for method in ('ETDRK43()','LawsonDP54()'):
            frames['rows'].append([label,method,prices[a,0,method],prices[a,1,method]])
    # The disturbed train on two grids, with all harmonics, with the first fourteen, and with a weak damping.
    runs = {(case,int(n),m):(int(c),float(change)) for case,n,m,c,change in rows('cut')}
    grids = sorted({n for _,n,_ in runs})
    cut = dict(header=['Harmonics',*(f'{m}, {n} points' for m in ('ETDRK43()','LawsonDP54()') for n in grids)],
               digits=[0]*5,rows=[])
    for case,label in [('all','All'),('fourteen','First fourteen'),('damped','All, weakly damped')]:
        cut['rows'].append([label,*(runs[case,n,m][0] for m in ('ETDRK43()','LawsonDP54()') for n in grids)])
    change = max(c for (case,_,_),(_,c) in runs.items() if case=='fourteen')
    return dict(frames=frames,cut=cut,cutChange=number(measured(change)),current=table, currentGain=number(words[gain] if gain<len(words) else gain),
                seaETD=number(cost('turbulence','ETD')), seaDP=number(cost('turbulence','DP')),
                breatherDP=number(cost('breather','DP')), etdGrowth=number(bound,1),
                dpGrowth=number(' and '.join(str(round(x)) for x in dp_peaks)),
                trainGap=number(f'{gaps[0]:.1f}, {gaps[1]:.1f} and {gaps[2]:.1f}'))


def weeks_numbers(number):
    def table(*labels):
        return dict(header=list(labels), digits=[0]*len(labels), rows=[])

    weeks = table('Tolerance','Error','After shift','Short harmonics','Calls (millions)')
    weeks['digits'][-1] = 1
    slow = table('Method','Tolerance','Step','Rate from the matrix','Rate from two runs','Time of 1 %')
    # The step that an adaptive run takes most of the time, with the rate of its matrix.
    # Beside it the time during which it kept this step, the mean step afterwards and the rate of the matrix for this mean.
    usual = {float(r[1]):tuple(map(float,r[2:])) for r in rows('usual') if r[0]=='ETDRK43()'}
    sea = table('Method','Action','Energy','Calls')
    out = dict(weeks=weeks,slow=slow,sea=sea)
    train = rows('weeks')
    for rtol,key in [(1e-6,'weeksFine'),(1e-4,'weeksLoose')]:
        track = [r for r in train if float(r[0])==rtol]
        assert [float(r[1]) for r in track] == list(range(256,16385,256))
        _,t,error,shift,residual,_,calls = track[-1]
        peak = max(track,key=lambda r:float(r[5]))
        weeks['rows'].append([tolerance(rtol),measured(error),measured(residual),measured(peak[5]),round(int(calls)/1e6,1)])
        out[key+'Error'] = number(measured(error))
        out[key+'Shift'] = number(measured(shift))
        out[key+'Shifted'] = number(measured(residual))
        out[key+'Upper'] = number(measured(peak[5]))
        out[key+'UpperTime'] = number(round(float(peak[1])))
        out[key+'Calls'] = number(int(calls))
    out['weeksTime'] = number(round(float(t)))
    out['weeksSamples'] = number(len(track))
    for name,setting,rate,observed,t,gap,stop in rows('slow'):
        fit = measured(observed)
        if rate:
            matrix, crossing = measured(rate), time_text(stop)
            slow['rows'].append([name,'–',setting,matrix,fit,crossing])
            key = 'weeksStep' + str(round(1000*float(setting)))
            out[key+'Matrix'] = number(matrix)
            out[key+'Crossing'] = number(crossing)
        else:
            step, share, matrix, kept, mean, mean_rate = usual[float(setting)]
            if share > .99:
                slow['rows'].append([name,tolerance(setting),measured(step),measured(matrix),fit,'–'])
            else:
                first, start, end = early_growth(float(setting))
                slow['rows'].append([name,f'{tolerance(setting)}, to time {end:.0f}',measured(step),measured(matrix),measured(first),'–'])
                slow['rows'].append([name,f'{tolerance(setting)}, later','varies','–',fit,'–'])
                out.update(slowFrom=number(round(start)),slowEarly=number(round(end)),slowKept=number(round(kept)),slowMean=number(measured(mean,3)),slowMeanRate=number(measured(mean_rate)))
                # Afterwards the eighth harmonic sets more than half of the steps.
                after = [(int(r[3]),r[6]=='8',float(r[7])) for r in rows('control')
                         if r[0]=='ETDRK43()' and r[1]==setting and float(r[2])>kept+64]
                assert sum(n*share for n,eighth,share in after if eighth) > .5*sum(n for n,_,_ in after)
            key = 'weeksTol' + str(round(-math.log10(float(setting))))
            out['weeksAdaptiveTime'] = number(round(float(t)))
        out[key+'Rate'] = number(fit)
        out[key+'Gap'] = number(measured(gap))
    runs = rows('sea')
    for name, key in [('ETDRK43','weeksETD'),('LawsonDP54','weeksDP'),('LawsonRK4','weeksRK')]:
        track = [r for r in runs if r[0]==name+'()']
        assert [float(r[1]) for r in track] == [2**i for i in range(11)]
        _,t,action,energy,calls = track[-1]
        sea['rows'].append([name,measured(action),measured(energy),int(calls)])
        out[key+'Action'] = number(measured(action))
        out[key+'Energy'] = number(measured(energy))
        out[key+'Calls'] = number(int(calls))
    out['weeksSeaTime'] = number(round(float(t)))
    return out


def forced_numbers(number):
    """Two means of the steady state under a random force, for five methods at the same number of calls."""
    data = {}
    for wave,method,budget,step,*values in rows('forced'):
        data.setdefault((method,float(budget)),{})[wave] = (float(step),*map(float,values))
    budgets = {w:min(b for (_,b),r in data.items() if w in r and b>12) for w in ('sea','wave')}
    finest = {w:max(b for (_,b),r in data.items() if w in r) for w in budgets}
    def pair(row,digits):
        _,loss,loss_error,flux,flux_error,_ = row
        if not math.isfinite(loss):
            return ['–','–']
        return [f'{loss:.3f} ± {loss_error:.3f}',f'{flux:.{digits}f} ± {flux_error:.{digits}f}']
    out = dict(header=['Method','Calls per step','Sea, all','Sea, outside','Wave, all','Wave, outside'],digits=[0]*6,rows=[])
    for method in ('ETDRK4()','Krogstad4()','LawsonRK4()','HochbruckOstermann4()','LawsonDP54()'):
        sea, wave = (data[method,budgets[w]][w] for w in ('sea','wave'))
        assert round(sea[0]*budgets['sea']) == round(wave[0]*budgets['wave'])
        out['rows'].append([method,round(sea[0]*budgets['sea']),*pair(sea,3),*pair(wave,4)])
    sea, wave = (data['ETDRK4()',finest[w]][w] for w in ('sea','wave'))
    assert finest['sea'] == 8*budgets['sea'] and finest['wave'] == 8*budgets['wave']
    out['rows'].append(['ETDRK4(), short steps',4,*pair(sea,3),*pair(wave,4)])
    # The step 3/8 of the text breaks down.
    assert not math.isfinite(next(r['sea'][1] for r in data.values() if 'sea' in r and r['sea'][0]==.375))
    return dict(forced=out,forcedSea=number(round(budgets['sea'])),forcedWave=number(round(budgets['wave'])),
                forcedSeaSpan=number(2000),forcedWaveSpan=number(1000),
                forcedSeaRatio=number(measured(sea[-1],1)),forcedWaveRatio=number(measured(wave[-1])))


def early_growth(rtol):
    """The rate at which two runs of the default part while its step stays the same, and the two times between which it is measured."""
    track = [(float(r[2]),float(r[5]),float(r[9])) for r in rows('control') if r[0]=='ETDRK43()' and float(r[1])==rtol]
    first = track[1][1]
    steady = [(t,gap) for t,longest,gap in track if longest==first]
    # The step is constant in the windows whose shortest and longest length agree.
    same = {float(r[2]) for r in rows('control') if r[0]=='ETDRK43()' and float(r[1])==rtol and r[4]==r[5]}
    steady = [(t,gap) for t,gap in steady if t in same]
    (a,p),(b,q) = steady[1],steady[-1]
    return math.log(q/p)/(b-a), a, b


def train_numbers(number):
    """The harmonic that sets the step, the cost of repeated runs and the disturbed train."""
    import control, disturbed
    out = {}
    who = {key:{r[4] for r in run} for key,run in control.runs.items()}
    assert who['ETDRK43',1e-4] == who['ETDRK43',1e-6] == {4}
    high = sorted((who['Krogstad43',1e-4] | who['Krogstad43',1e-6]) - {4})
    assert high == list(range(high[0],high[-1]+1))
    fall = [control.fall['Krogstad43',tol] for tol in (1e-6,1e-4)]
    calls = {}
    for method,tol,_,count in rows('starts'):
        calls.setdefault((method,float(tol)),[]).append(int(count))
    assert all(len(set(calls['ETDRK43()',tol]))==1 for tol in (1e-4,1e-6))
    million = lambda tol: f"{min(calls['Krogstad43()',tol])/1e6:.1f} and {max(calls['Krogstad43()',tol])/1e6:.1f}"
    most = max(max(calls['Krogstad43()',tol])/calls['ETDRK43()',tol][0] for tol in (1e-4,1e-6))
    late, last = disturbed.late, max(disturbed.runs[65,'ETDRK43',1e-8])
    lawson, fine, etd = (disturbed.runs[65,m,tol] for m,tol in (('LawsonDP54',1e-8),('LawsonDP54',1e-10),('ETDRK43',1e-8)))
    # The harmonics whose errors grow in the later run, with their rates from the run and from the theorem.
    rise = {int(r[0]):tuple(map(float,r[1:4])) for r in rows('rise')}
    pair = [' and '.join(measured(rise[j][i]) for j in (20,21)) for i in (0,1)]
    assert max(rise[j][2] for j in (20,21)) < .002
    growth = [run[late][1]/late/tol for (n,m,tol),run in disturbed.runs.items() if (n,m)==(65,'ETDRK43') and tol<=1e-6]
    prices = [run[late][0] for (n,m,tol),run in disturbed.runs.items() if (n,m)==(65,'LawsonDP54') and tol>=1e-8]
    assert max(prices) < 1.03*min(prices) and 3 < min(growth) and max(growth) < 4
    # The largest error of the Lawson method on either grid, in units of its tolerance.
    near = [e/tol for (_,m,tol),run in disturbed.runs.items() if m=='LawsonDP54' for t,(_,e) in run.items() if t<=late]
    out.update(controlLow=number(4),controlHigh=number(f'{high[0]} to {high[-1]}'),
               controlFall=number(' and '.join(str(round(f)) for f in fall)),
               startCount=number(len(calls['Krogstad43()',1e-6])),startLoose=number(million(1e-4)),startTight=number(million(1e-6)),
               pairMost=number(measured(most)),
               lateTime=number(late),lateNear=number(math.ceil(max(near))),latePeriods=number(round(late/control_period())),lastTime=number(last),
               lastPeriods=number(round(last/control_period())),
               lastDP=number(measured(lawson[last][1])),lastFine=number(measured(fine[last][1],1)),lastETD=number(measured(etd[last][1])),
               lastDPCalls=number(round(lawson[last][0]/1e6,1),1),lastFineCalls=number(round(fine[last][0]/1e6,1),1),
               lastETDCalls=number(round(etd[last][0]/1e6,1),1),
               riseMeasured=number(pair[0]),riseTheorem=number(pair[1]),
               lateDPCalls=number(round(lawson[late][0]/1e6,1),1),
               evenCoarse=number(measured(disturbed.even[65])),evenFine=number(measured(disturbed.even[129])))
    return out


def control_period():
    return float(rows('long')[0][1])


def pair_numbers(number,period):
    # Each row counts work in one 512-unit slice, not from the start.
    import csv
    path = bench.results / 'long_train.csv'
    with path.open() as file:
        trials = list(csv.DictReader(line for line in file if not line.startswith('#')))
    pairs = dict(header=['Tolerance','ETDRK43 calls (millions)','Final error',
                         'Krogstad43 calls (millions)','Final error',
                         'DingKang43 calls (millions)','Final error'],digits=[0,1,0,1,0,1,0],rows=[])
    end = max(int(r['time']) for r in trials)
    out = dict(pairs=pairs,pairTime=number(end),pairPeriods=number(round(end/period)))
    ratios = []
    for exponent in (4,5,6):
        tol = 10.**-exponent
        totals = []
        row = [tolerance(tol)]
        for code in ('ETD','K','DK','DP'):
            run = [r for r in trials if r['method']==bench.codes[code] and float(r['rtol'])==tol]
            if not run and code=='DP':
                continue
            assert [int(r['time']) for r in run] == [512,1024,1536,2048]
            total = sum(int(r['calls']) for r in run)
            totals.append(total)
            key = f'weeksPair{code}{exponent}'
            out[key+'Total'] = number(total)
            out[key+'Calls'] = number(int(run[-1]['calls']))
            for field in ('error','shape','disturbance','harmonic','smallest','largest'):
                out[key+field.title()] = number(measured(run[-1][field]))
            if code != 'DP':
                row.extend([round(total/1e6,1),measured(run[-1]['error'])])
        a,b = totals[:2]
        pairs['rows'].append(row)
        ratios.append(b/a)
        out[f'weeksPairRatio{exponent}'] = number(measured(b/a))
    out['pairRange'] = number(f'{min(ratios):.2f} to {max(ratios):.2f}')
    # The default with the middle tolerance against the other pair with the largest one.
    last = {(r['method'],float(r['rtol'])):float(r['error']) for r in trials if int(r['time'])==end}
    out['pairGain'] = number(measured(last[bench.codes['K'],1e-4]/last[bench.codes['ETD'],1e-5]))
    assert out['weeksPairETD5Total']['value'] < out['weeksPairK4Total']['value']/2
    return out
