# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
import json
import math
import sys
import breather, orders, damped as damped_plot, work, balance, gain, estimate, energy, noise, phases, growth, long, pays, ratio, weeks
import regions, laws, trees, weights, coefficients
import tut_phase, tut_hidden, tut_longrun, tut_stochastic_precision
import tut_imex_ssp, tut_geometric, tut_lie_highorder
import comparison as bench
from style import docs, values, rows
from quantities import measured, tolerance
sys.path.insert(0, str(docs / "measure"))
from chapter import chapter_numbers, weeks_numbers, pair_numbers, train_numbers, forced_numbers

def number(value, digits=0):
    return dict(value=value,digits=digits)

stats = [max(abs(float(v)) for name,t,v in rows('energy') if name==m)
         for m in ('LawsonRK4()', 'Relaxation(LawsonRK4())')]
generalized, default, plain, rtol, kappa, amplitude = (docs / "data" / "default.txt").read_text().splitlines()[1:]
short_default = 'GeneralizedLawson()' if default == generalized else default
defect, slope = values("rules")
memory = dict(header=['Method','Bytes per mode','Arrays of state size'],digits=[0,0,0],rows=[])
sizes = {}
for method,mode,n,size,calls in rows('memory'):
    sizes.setdefault(method,{}).setdefault(mode,{})[int(n)] = int(size)
for method,modes in sizes.items():
    # The difference between two sizes removes the fixed storage, which depends on the way of choosing the steps.
    # An endpoint-reusing exponential pair caches one extra rate array in the restart during adaptive steps only.
    per_modes = {}
    for mode, size in modes.items():
        lo, hi = sorted(size)
        per_mode, rem = divmod(size[hi] - size[lo], hi - lo)
        assert rem == 0 and per_mode % 16 == 0
        per_modes[mode] = per_mode
    adaptive = per_modes['adaptive']
    assert per_modes['equal'] in (adaptive, adaptive - 16)
    memory['rows'].append([method, adaptive, adaptive // 16])
numbers = dict(memory=memory, response=number(measured(estimate.four)), defect=number(measured(defect[0])), slope=number(measured(slope[0],3)),
               gainSteps=number(gain.steps), gainWith=number(measured(1e6*gain.peak)),
               gainWithout=number(measured(1e6*gain.untested.max())),
               gainMillion=number(measured(gain.million)), gainHalf=number(measured(1e6*gain.half)),
               gainHalfMillion=number(measured(gain.half_million)), gainLoss=number(measured(gain.loss(.5)[0])),
               gainLossHalf=number(round(gain.loss(.5)[1])), gainLossQuarter=number(round(gain.loss(.25)[1])),
               gainChange=number(measured(1e6*gain.difference[gain.largest])),
               gainOmega=number(abs(gain.x[gain.largest]),2), gainNu=number(abs(gain.y[gain.largest]),2),
               stiff=work.stiff, webStiff=work.web_stiff, scores=bench.scores, target=number(bench.target_text),
               budget=number(bench.budget), margin=number(bench.margin),
               lead=number(bench.lead), risk=number(measured(bench.worst_ratio,3)), krogstadRisk=number(measured(bench.krogstad_ratio,3)),
               etdRisk=number(measured(bench.etd_ratio,3)), riskWave=number(work.titles[bench.worst_wave]),
               filmRatio=number(bench.film_ratio,1),
               tight=number(bench.headers[4].split()[-1]), tightRatio=number(bench.tight_ratio,1),
               tightDP=number(bench.tight['DP']), tightG=number(bench.tight['G2']),
               steadyDP=number(round(float(bench.calls['steady_train']['DP']))),
               steadyK=number(round(float(bench.calls['steady_train']['K']))),
               trainETD=number(bench.train['ETD'][0]),
               trainDP=number(bench.train['DP'][0]), trainMid=number(bench.train['DP'][1]),
               trainFine=number(bench.train['DP'][2]),
               boreDP=number(round(float(bench.calls['carried_bore']['DP']))),
               boreG=number(round(float(bench.calls['carried_bore']['G2']))),
               fineDP=number(round(float(bench.fine_cost[bench.codes['DP']]))),
               fineG=number(round(float(bench.fine_cost[bench.codes['G2']]))),
               peak=number(measured(breather.modulus.max(),9)),
               default=number(default), plainDefault=number(plain), shortDefault=number(short_default),
               generalized=number(generalized), drift=number(measured(stats[0])),
               relaxed=number(measured(stats[1])),
               discrepancy=number(measured(max(abs((noise.v[1:]-noise.exact[1:])/noise.se[1:])))))
laps, error, shift, shifted = long.final['ETDRK43']
dp_laps, dp_error, _, _ = long.final['LawsonDP54']
weak = dict(header=['Step','After (%)','Split (%)'],digits=[0]*3,
            rows=[[f'{h:g}',measured(100*a),measured(100*b)]
                  for h,a,b in zip(noise.h,noise.after,noise.split)])
numbers.update(trainKappa=number(float(kappa),4), trainAmplitude=number(float(amplitude),5),
               pays=pays.pays, faith=work.faith, faithGrids=work.faith_grids,
               faithMost=number(work.faith_most), faithTrain=number(work.faith_train),
               weak=weak, weakExact=number(measured(noise.moment[0],5)), noiseMean=number(measured(noise.v[-1])),
               doomed=long.doomed, period=number(measured(long.period,4)), longPeriods=number(laps),
               longError=number(measured(error)), longShift=number(measured(shift)),
               longShifted=number(measured(shifted)),
               longRelaxed=number(measured(long.final['Relaxation(ETDRK43)'][1])),
               longDPPeriods=number(dp_laps), longDP=number(measured(dp_error)))
numbers.update(chapter_numbers(number))
numbers.update(weeks_numbers(number))
numbers.update(pair_numbers(number, long.period))
numbers.update(train_numbers(number))
numbers.update(forced_numbers(number))
numbers.update(coefficients.numbers)
# The slopes over the last halving of the step between two ends held at zero.
walls = {}
for case, method, _, error in rows('damped'):
    if case == 'walls':
        walls.setdefault(method, []).append(float(error))
numbers.update({key: number(f'{math.log2(walls[m][-2]/walls[m][-1]):.1f}')
                for key, m in [('wallCM','ETDRK4()'),('wallKrogstad','Krogstad4()'),('wallLawson','LawsonRK4()')]})

# Quantities quoted in the text use the same rows as the tables and plots.
arrays = {m:n for m,_,n in memory['rows']}
small, large = sorted(sizes[default]['equal'])
times = sorted(set(breather.t))
classical = [last/etd for _,_,etd,_,_,last in work.bill['rows'] if last!='–' and last>etd]
growth_grids = sorted({int(r[0]) for r in rows('etd_growth')})
angles = sorted({float(r[1]) for r in rows('etd_growth')})
step, _, _, error5, stop = rows('doomed')[0]
grids = ', '.join(map(str,bench.grids[:-1]))+' and '+str(bench.grids[-1])
numbers.update(oneDigitFourth=number(10**(1/4),1),
               threeDigitsFourth=number(10**(3/4),1), threeDigitsFifth=number(10**(3/5),1),
               faithLoose=number(tolerance(work.faith_limits[1])), faithTight=number(tolerance(work.faith_limits[0])),
               faithFactor=number(round(work.spread('DP'))), faithVary=number(math.ceil(work.spread('ETD'))),
               energyStep=number(float(rows('energy')[1][1]),1),
               seaStep=number(0.05,2), breatherFine=number(513),
               classicalMin=number(min(classical),1), largeBudget=number(5_000_000),
               growthGrids=number(' and '.join(map(str,growth_grids))),
               growthAngles=number(len(angles)), growthLimit=number(max(angles)),
               seaPoints=number(255), boreTime=number(int(work.durations['carried_bore'][1])),
               pairLoose=number(numbers['pairs']['rows'][0][0]), pairMiddle=number(numbers['pairs']['rows'][1][0]),
               localTolerance=number(tolerance(rtol)), responseOne=number(100*estimate.one,1),
               gainSpacing=number(gain.turns[1]-gain.turns[0],2),
               etdArrays=number(arrays[default]), dpArrays=number(arrays[plain]),
               memorySmall=number(small), memoryLarge=number(large),
               memorySteps=number(int(next(r[-1] for r in rows('memory') if r[:2]==['ETDRK43()','equal']))//4),
               trainPoints=number(bench.grids[0]), trainGrids=number(grids), trainLast=number(bench.grids[0]//2),
               trainTime=number(int(work.durations['cnoidal'][1])),
               borePoints=number(work.durations['carried_bore'][0]),
               boreFine=number(int(bench.runs('carried_bore',1153)[0]['points'])),
               steadyETD=number(round(bench.cost('steady_train','ETD'))),
               weeksPeriods=number(round(numbers['weeksTime']['value']/long.period)),
               failureStep=number(step), failureError=number(measured(error5)),
               failureTime=number(long.doomed['rows'][0][-1]), failurePeriods=number(round(float(stop)/long.period)),
               failureLimit=number(round(long.time.max())),
               energyTime=number(round(max(float(r[1]) for r in rows('energy')))),
               ensemble=number(round((noise.exact[1]/noise.se[1])**2)),
               crestHeight=number(f'{1+2**.5:.6f}'), crestTimes=number(len(times)),
               crestStart=number(str(int(times[0])).replace('-','−')), crestEnd=number(int(times[-1])),
               crestInterval=number(times[1]-times[0],2))

# The classical method on the first two grids. It breaks up just below its limit of stability and not just above it.
early = {(int(n),int(steps)):(float(frequency),int(calls),float(error)) for n,steps,frequency,calls,error in rows('classical')}
(few, enough), (_, many) = (sorted(steps for m,steps in early if m==n) for n in (64,128))
frequency, spent, error = early[64,enough]
assert few < 10*frequency/8**.5 < enough and early[64,few][2] > 1 > 1e-6 > error
assert early[128,many][0] == 4*frequency and 3.99*spent < early[128,many][1] < 4.01*spent
numbers.update(classicalPoints=number(64), classicalFrequency=number(round(frequency)),
               classicalLeast=number(math.ceil(10*frequency/8**.5)), classicalFew=number(few), classicalEnough=number(enough),
               classicalCalls=number(spent), classicalError=number(measured(error)))

# The growth of the short harmonics in the two longest runs, for the smaller tolerance first.
grouped = lambda v, digits=0: f'{v:,.{digits}f}' if abs(v) >= 10**4 else f'{v:.{digits}f}'
both = lambda values, digits=0: number(' and '.join(grouped(v, digits) for v in values))
numbers.update(weeksKept=both([weeks.kept[1e-6],weeks.kept[1e-4]]), weeksMore=both([weeks.more[1e-6],weeks.more[1e-4]]),
               weeksGrowth=both([weeks.growth[1e-6],weeks.growth[1e-4]],5), weeksMatrix=both([weeks.rate[1e-6],weeks.rate[1e-4]],5),
               weeksWindow=number(int(weeks.width)), weeksAfter=both([weeks.after[1e-6],weeks.after[1e-4]]),
               weeksWould=both([round(weeks.would[1e-6],-2),round(weeks.would[1e-4],-2)]))

# The rule on the phase ratio, and the waves on which it rests.
numbers.update(sixteen=ratio.waves, webSixteen=ratio.web_waves, others=ratio.others, plainWithin=number(math.ceil(ratio.plain_within)), waveCount=number(ratio.wave_count),
               ratioSea=number(measured(ratio.phase['turbulence'])), ratioTrain=number(measured(ratio.phase['cnoidal'])),
               ratioRest=number(round(ratio.rest,-2)), ratioLowLeast=number(measured(ratio.low_gain[0])),
               ratioLowMost=number(measured(ratio.low_gain[1])),
               ratioKdvCoarse=number(ratio.of(ratio.kdv,1,1)), ratioKdvFine=number(ratio.of(ratio.kdv,2,1)),
               faithTrainMost=number(measured(max(work.ratios(work.data['disturbed_train'],'ETD')))),
               faithRange=number(work.span([v for d in work.data.values() for code in ('ETD','DP') for v in work.ratios(d,code)])),
               tightLeast=number(measured(min(work.tight))), tightMost=number(measured(max(work.tight))),
               tightWithin=number(math.ceil(100/(min(work.tight)-1))), cnPeriod=number(f'{long.period:.6f}'))
# The ratio of the defocusing sea at the first and at the last of the ten moments.
crossing = [float(r) for w,_,r in rows('ratio') if w=='defocusing_sea']
assert crossing[0] > 1 > crossing[-1]
numbers.update(ratioFirst=number(measured(crossing[0])), ratioLast=number(measured(crossing[-1])))
# A damping left in N, and the share of a hidden damping that the estimate sees.
damped = {m:float(e) for m,e,_ in rows('blind')}
driven = {(m,float(tol)):(float(e),int(steps),int(rejected)) for m,tol,e,steps,rejected in rows('driven')}
assert driven['DingKang43()',1e-9][2] == 0
numbers.update(drivenEnd=number(round(100*driven['DingKang43()',1e-9][0])), drivenSteps=number(driven['DingKang43()',1e-9][1]),
               drivenInside=number(measured(driven['ETDRK43()',1e-9][0])), blindEnd=number(measured(100*damped['DingKang43()'])), blindInside=number(measured(100*damped['ETDRK43()'])),
               shareNear=number(measured(estimate.new[abs(estimate.turns-2.1)<1e-9].item(),3)),
               sinkFocusing=number(measured(2.1e-47*1024.**16,3)), sinkDefocusing=number(measured(5.39e-48*1024.**16,3)))
for wave, (points, time) in work.durations.items():
    numbers[wave+'Points'], numbers[wave+'Time'] = number(points), number(f'{time:.3g}')

# The time of a run of the default that meets the middle error for the first time, in milliseconds.
seconds = {w: min(float(r['seconds']) for r in d if r['method']==default and r['seconds'] and float(r['error'])<=bench.target)
           for w,d in work.data.items() if w!='steady_train'}
numbers.update(timeLeast=number(measured(1e3*min(seconds.values()))), timeMost=number(measured(1e3*max(seconds.values()))))
# The shares that the short texts quote, in per cent of the calls of the default for the middle error.
def shares(select, code):
    _, _, low, high, _ = ratio.share(select, 1, 1, code)
    return number(f'{100*low:.0f} to {100*high:.0f} %')
numbers.update(lowShare=shares(ratio.low,'DP'), otherShare=shares(ratio.other,'G1'))
saved = [1 - bench.estimate(bench.series(d,'DK'))/bench.estimate(bench.series(d,'ETD')) for d in work.data.values()]
numbers.update(savedLeast=number(round(100*min(saved))), savedMost=number(round(100*max(saved))),
               savedShare=number(f'{100*min(saved):.0f} to {100*max(saved):.0f} %'))
(docs / 'numbers.json').write_text(json.dumps(numbers,ensure_ascii=False,indent=2)+'\n')
from guide import write_pages
write_pages(numbers)
