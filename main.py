import bisect
import json
import math
import os
from pathlib import Path
from statistics import median


def classify(times, values, check_tail=True):
    z = [math.log(v) for v in values]
    n = len(z)
    # A separated low mode is an inactive sensor floor, not a low baseline.
    ordered = sorted(z)
    floor = -1e100
    gaps = sorted(((ordered[i] - ordered[i-1], i) for i in range(1, n)), reverse=True)
    for gap, k in gaps[:8]:
        if gap < .40 or k < 2 or n-k < 4:
            continue
        low, high = median(ordered[:k]), median(ordered[k:])
        cutoff = (ordered[k-1]+ordered[k])/2
        flags = [v > cutoff for v in z]
        switches = sum(a != b for a, b in zip(flags, flags[1:]))
        # A handful of isolated high glitches cannot define the active mode.
        if n-k < .1*n and not any(a and b for a,b in zip(flags,flags[1:])):
            continue
        if high-low > math.log(2.7) and (switches >= 3 or (math.exp(ordered[k-1]) < .2 and high-low > 1.2)):
            floor = cutoff
            break
    active = [i for i in range(n) if z[i] > floor]
    if len(active) < 15 or times[active[-1]]-times[active[0]] < 14:
        return 'insufficient_data', None
    at = [times[i] for i in active]
    az = [z[i] for i in active]
    dif = [az[i]-az[i-1] for i in range(1, len(az))]
    center = median(dif)
    noise = max(.012, median(abs(v-center) for v in dif)*1.048)
    # Remove isolated wild readings, retaining their times for eligibility rules.
    good = []
    for j, i in enumerate(active):
        neighbours = az[max(0,j-2):j] + az[j+1:j+3]
        ref = median(neighbours)
        if abs(az[j]-ref) > max(1.0, 6*noise) and (j == 0 or j == len(active)-1 or abs(az[j-1]-az[j+1]) < max(.5, 3*noise)):
            continue
        good.append(i)
    if len(good) < 8:
        return 'no_change', None
    t = [times[i] for i in good]
    y = [z[i] for i in good]
    cadence = median(b-a for a,b in zip(at,at[1:]))
    threshold = max(.15, 2.5*noise)
    # An unconfirmed end departure must not distort an earlier confirmed shape.
    # Use the complete active time axis for C, even after removing glitches.
    if check_tail:
        for count in range(2,6):
            if len(y) < count+6:
                continue
            k = len(y)-count
            base = median(y[max(0,k-20):k])
            elevated = median(y[k:])
            if elevated-base < threshold or min(y[k:]) < base+threshold*.65:
                continue
            if max(y[:k]) > elevated-threshold*.5:
                continue
            # C is a new departure, not the last few samples of an ongoing rise.
            if median(y[k-3:k]) > base+threshold*.5:
                continue
            cut = bisect.bisect_left(at,t[k])
            onset = (at[cut-1]+at[cut])/2
            restart = any(z[i] <= floor for i in range(good[k-1]+1,good[k])) or t[k]-t[k-1] > max(5,4*cadence)
            if not restart and at[-1]-onset < 7:
                earlier = classify(times[:good[k]], values[:good[k]], False)
                if earlier[0] in ('sustained_rise','step_stable','spike_recovery'):
                    return earlier
                return 'insufficient_data', None
    # Time bins prevent dense bursts from outweighing weeks of ordinary data.
    width = (t[-1]-t[0])/350
    bt, by = [], []
    j = 0
    while j < len(t):
        end = bisect.bisect_right(t, t[j]+width)
        bt.append(median(t[j:end]))
        by.append(median(y[j:end]))
        j = end
    m = len(bt)
    origin = bt[0]
    x = [v-origin for v in bt]
    cap = max(width, min(4., 3*cadence))
    weights = [min(cap, max(width*.25, ((bt[i]-bt[i-1] if i else cadence)+(bt[i+1]-bt[i] if i+1<m else cadence))/2)) for i in range(m)]
    # Clip residual extremes without clipping genuine sustained levels.
    yy = []
    clip = max(.4,3*noise)
    for i, v in enumerate(by):
        ref = median(by[max(0,i-2):min(m,i+3)])
        yy.append(min(ref+clip, max(ref-clip,v)))
    by = yy
    W, X, XX, Y, XY = ([0.] for _ in range(5))
    sum_yy = 0.
    for a,b,w in zip(x,by,weights):
        for arr,v in ((W,w),(X,w*a),(XX,w*a*a),(Y,w*b),(XY,w*a*b)):
            arr.append(arr[-1]+v)
        sum_yy += w*b*b
    total, sy = W[-1], Y[-1]
    null = sum_yy-sy*sy/total
    best = None
    best_gain = 0.
    # A continuous finite ramp includes abrupt steps and unfinished rises.
    for a in range(1,m-2):
        if bt[a]-bt[0] < 9:
            continue
        start = (x[a-1]+x[a])/2
        for b in range(a,m):
            end = (x[b]+x[b+1])/2 if b+1<m else x[b]
            length = end-start
            if length <= 0:
                continue
            sw = W[b+1]-W[a]
            sx = X[b+1]-X[a]-start*sw
            sh = sx/length + total-W[b+1]
            shh = (XX[b+1]-XX[a]-2*start*(X[b+1]-X[a])+start*start*sw)/(length*length) + total-W[b+1]
            shy = (XY[b+1]-XY[a]-start*(Y[b+1]-Y[a]))/length+sy-Y[b+1]
            denom = shh-sh*sh/total
            if denom <= 1e-9:
                continue
            delta = (shy-sh*sy/total)/denom
            if delta < threshold:
                continue
            base = (sy-delta*sh)/total
            gain = delta*delta*denom
            # A short ramp should not beat a step just by fitting noise.
            gain -= noise*noise*cap*(2 if b>a else 0)
            if gain > best_gain:
                best_gain = gain
                best = ('ramp', base, delta, start+origin, end+origin)
    # Prefer an abrupt step when a finite ramp adds little explanatory power.
    step = None
    step_gain = 0.
    for a in range(1,m-2):
        if bt[a]-bt[0] < 9:
            continue
        base = Y[a]/W[a]
        delta = (sy-Y[a])/(total-W[a])-base
        gain = delta*delta*W[a]*(total-W[a])/total
        if delta >= threshold and gain > step_gain:
            onset = (bt[a-1]+bt[a])/2
            step_gain, step = gain, ('ramp',base,delta,onset,onset)
    if step is not None and step_gain >= .97*best_gain:
        best_gain, best = step_gain, step
    # A pulse may recover to a slightly different baseline.
    for a in range(1,m-4):
        if bt[a]-bt[0] < 9 or W[a] <= 0:
            continue
        base = Y[a]/W[a]
        for b in range(a+2,m-2):
            if bt[b-1]-bt[a] < 1.5:
                continue
            mid = (Y[b]-Y[a])/(W[b]-W[a])
            tail = (sy-Y[b])/(total-W[b])
            delta = mid-base
            if delta < threshold or mid-tail < max(threshold, .45*delta):
                continue
            gain = Y[a]**2/W[a]+(Y[b]-Y[a])**2/(W[b]-W[a])+(sy-Y[b])**2/(total-W[b])-sy*sy/total
            gain -= 3*noise*noise*cap
            if gain > best_gain:
                best_gain = gain
                best = ('spike',base,delta,(bt[a-1]+bt[a])/2,bt[b])
    if best is None or best_gain < max(null*.30, 5*noise*noise*cap):
        best = None
    if best:
        kind,base,delta,onset,end = best
        # Refine abrupt departures against the unsmoothed readings.
        if kind == 'spike' or end-onset < max(4, .08*(t[-1]-t[0])):
            near = bisect.bisect_left(t,onset)
            lo,hi = max(1,near-5),min(len(t)-2,near+6)
            for k in range(lo,hi):
                if y[k] > base+max(.10,delta*.25) and median(y[k:min(len(y),k+3)]) > base+delta*.35:
                    onset = (t[k-1]+t[k])/2
                    break
        plateau = t[-1]-end >= max(7, .18*(t[-1]-onset))
        if kind == 'ramp':
            # A slowdown is not a plateau if the final baseline still rises.
            tail_start = max(onset, t[-1]-.35*(t[-1]-onset))
            late = [i for i in range(m) if bt[i] >= tail_start]
            if len(late) >= 4:
                sw = sum(weights[i] for i in late)
                tx = sum(weights[i]*bt[i] for i in late)/sw
                ty = sum(weights[i]*by[i] for i in late)/sw
                denom = sum(weights[i]*(bt[i]-tx)**2 for i in late)
                slope = sum(weights[i]*(bt[i]-tx)*(by[i]-ty) for i in late)/max(denom,1e-12)
                if slope*(t[-1]-tail_start) > max(.12,2*noise,.10*delta):
                    plateau = False
            if not plateau and end-onset > 4:
                # Log and amplitude fits bracket curvature-dependent onset bias.
                raw = [math.exp(v-base) for v in by]
                ry, rxy = [0.], [0.]
                for xx,v,w in zip(x,raw,weights):
                    ry.append(ry[-1]+w*v)
                    rxy.append(rxy[-1]+w*xx*v)
                gain_best, raw_onset = 0., onset
                for i in range(1,m-2):
                    start = (x[i-1]+x[i])/2
                    if bt[i]-bt[0] < 9:
                        continue
                    sw = total-W[i]
                    sh = X[-1]-X[i]-start*sw
                    shh = XX[-1]-XX[i]-2*start*(X[-1]-X[i])+start*start*sw
                    shy = rxy[-1]-rxy[i]-start*(ry[-1]-ry[i])
                    den = shh-sh*sh/total
                    cov = shy-sh*ry[-1]/total
                    gain = cov*cov/max(den,1e-12)
                    if cov > 0 and gain > gain_best:
                        gain_best, raw_onset = gain, start+origin
                if abs(raw_onset-onset) < .3*(t[-1]-onset):
                    onset = (onset+raw_onset)/2
        if kind == 'ramp' and not plateau:
            # Exact accelerating/slowing rises need a curved, rather than log-linear,
            # extrapolation. Use it only when residuals agree with measured noise.
            raw = [math.exp(v-base) for v in by]
            ww = [w/(v*v) for w,v in zip(weights,raw)]
            sw = sum(ww)
            sy0 = sum(w*v for w,v in zip(ww,raw))
            syy = sum(w*v*v for w,v in zip(ww,raw))
            best_error, curved_onset = float('inf'), onset
            for power in (.5,1.,2.):
                for i in range(1,m-2):
                    start = (bt[i-1]+bt[i])/2
                    if start-bt[0] < 10:
                        continue
                    sh = shh = shy = 0.
                    for tt,v,w in zip(bt,raw,ww):
                        h = max(0.,tt-start)**power
                        sh += w*h
                        shh += w*h*h
                        shy += w*h*v
                    den = shh-sh*sh/sw
                    cov = shy-sh*sy0/sw
                    if den <= 1e-12 or cov <= 0:
                        continue
                    error = syy-sy0*sy0/sw-cov*cov/den
                    if error < best_error:
                        best_error, curved_onset = error, start
            if best_error < total*max(.0025,2*noise*noise):
                onset = curved_onset
        cut = bisect.bisect_left(at,onset)
        # Returns to previously established operating levels are not changes.
        prior = [(tt,v) for tt,v in zip(t,y) if tt < onset-2]
        high = [tt for tt,v in prior if v > base+.65*delta]
        recurrent = len(high) >= 4 and high[-1]-high[0] >= 7 and len(high) > .18*len(prior)
        if kind == 'spike':
            later_high = [tt for tt,v in zip(t,y) if tt > end+2 and v > base+.65*delta]
            if len(later_high) >= 4 and later_high[-1]-later_high[0] >= 7:
                recurrent = True
        k = bisect.bisect_left(t,onset)
        restart = k > 0 and (t[k]-t[k-1] > max(5,4*cadence) or good[k]-good[k-1] > 1)
        confirmed = cut >= 6 and at[cut-1]-at[0] >= 10 and len(at)-cut >= 7 and at[-1]-at[cut] >= 14
        if confirmed and not recurrent and not (kind == 'spike' and restart):
            if kind == 'spike':
                return 'spike_recovery', onset
            return ('step_stable' if plateau else 'sustained_rise'), onset
    return 'no_change', None


def main():
    source = next(Path(os.environ.get('MAKEFUN_INPUT_DIR','/input')).glob('*.in'))
    data = json.loads(source.read_text(encoding='utf-8'))
    label, onset = classify(data['timestamps'], data['values'])
    output = Path(os.environ.get('MAKEFUN_OUTPUT_DIR','/output'))
    output.mkdir(parents=True, exist_ok=True)
    (output/(source.stem+'.out')).write_text(json.dumps({'label':label,'onset_time':onset},separators=(',',':'))+'\n',encoding='utf-8')


if __name__ == '__main__':
    main()
