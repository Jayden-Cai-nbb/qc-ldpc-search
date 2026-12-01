"""Finite-sample, anytime-valid upper/lower paired FER-ratio confidence bounds.

For D=I_C-m I_B, H0: FER_C>=m FER_B gives E[1-lambda D]<=1.
The product over independent frames and a fixed positive mixture over lambdas
is a nonnegative supermartingale. Ville's bound controls all planned/extra looks.
Only joint failure counts are required; no decoder or noise-model approximations.
"""
import math

LAMBDAS=(.025,.05,.1,.2,.3,.5,.75,.95)


def log_e_ratio(both,base_only,candidate_only,margin):
    terms=[candidate_only*math.log1p(-t)+base_only*math.log1p(margin*t)+both*math.log1p((margin-1)*t)
           for t in LAMBDAS]
    maximum=max(terms)
    return maximum+math.log(sum(math.exp(x-maximum) for x in terms))-math.log(len(terms))


def upper_ratio(both,base_only,candidate_only,alpha):
    if both+base_only==0:return None
    threshold=math.log(1/alpha);lo=0.;hi=2.
    while log_e_ratio(both,base_only,candidate_only,hi)<threshold:
        hi*=2
        if hi>1e6:return None
    for _ in range(60):
        middle=(lo+hi)/2
        if log_e_ratio(both,base_only,candidate_only,middle)>=threshold:hi=middle
        else:lo=middle
    return hi


def paired_tail_bounds(records,alpha,margin=1.2):
    if not records or any('paired_counts' not in r for r in records):return None
    both=sum(r['paired_counts']['both_fe'] for r in records)
    bonly=sum(r['paired_counts']['base_only_fe'] for r in records)
    conly=sum(r['paired_counts']['candidate_only_fe'] for r in records)
    upper=upper_ratio(both,bonly,conly,alpha/2)
    inverse=upper_ratio(both,conly,bonly,alpha/2)
    lower=0. if inverse is None else 1/inverse
    return dict(FER_ratio_upper=upper,FER_ratio_lower=lower,both_fe=both,base_only_fe=bonly,candidate_only_fe=conly,
                log_e_at_margin=log_e_ratio(both,bonly,conly,margin),alpha_anytime_two_sided=alpha,
                lambda_grid=list(LAMBDAS),method='fixed-mixture paired-frame e-process, two-sided anytime ratio confidence sequence',
                prefix_order='batch-major, then seed-family; fixed before outcomes',
                assumption='Independent frames under the fixed AWGN simulation law; PRNG is treated as the Monte Carlo random source')
