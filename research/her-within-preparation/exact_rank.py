"""Exact assignment distributions. A preparation, not a pair, is a score unit."""
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations
from math import fsum, sqrt
from statistics import fmean

from paired import TARGETS


def signed_score(h, y):
    """Three times average sign concordance. Ties get zero credit."""
    def sign(a):
        return (a > 0)-(a < 0)
    pairs = list(combinations(range(len(h)), 2))
    assert len(pairs) in (1,3)
    return (3//len(pairs))*sum(sign(h[i]-h[j])*sign(y[i]-y[j]) for i,j in pairs)


def exact(groups, name, synchronized):
    """Condition on the observed ranks and sizes. Keep all permutation multiplicities."""
    blocks = defaultdict(list)
    for g in groups:
        if synchronized:
            assert g.n == 3
        blocks[g.batch if synchronized else g.key].append(g)
    dist = Counter({0:1})
    observed = 0
    count = 1
    for block in blocks.values():
        perms = list(permutations(range(block[0].n)))
        scores = [sum(signed_score([g.her[i] for i in order],g.ys[name])
                      for g in block) for order in perms]
        observed += scores[0]
        count *= len(perms)
        step = Counter(scores)
        result = Counter()
        for i, ni in dist.items():
            for j, nj in step.items():
                result[i+j] += ni*nj
        dist = result
    assert sum(dist.values()) == count and sum(x*p for x,p in dist.items()) == 0
    tail = sum(p for x,p in dist.items() if abs(x) >= abs(observed))
    return F(observed,3*len(groups)), F(tail,count), len(blocks)


def corr(x, y):
    mx, my = fmean(x), fmean(y)
    num = fsum((a-mx)*(b-my) for a,b in zip(x,y,strict=True))
    den = sqrt(fsum((a-mx)**2 for a in x)*fsum((b-my)**2 for b in y))
    return num/den


def correlations(groups, name):
    """Same electrodes in both columns. Center within preparation without rescaling."""
    x, y, dx, dy = [], [], [], []
    for g in groups:
        h, z = g.her, g.ys[name]
        x.extend(h)
        y.extend(z)
        dx.extend(a-fmean(h) for a in h)
        dy.extend(a-fmean(z) for a in z)
    return corr(x,y), corr(dx,dy)


def double_centered(groups, name):
    """Balanced triples. Remove both preparation and batch-specific replicate means."""
    blocks = defaultdict(list)
    for g in groups:
        if g.n == 3:
            blocks[g.batch].append(g)
    xs, ys, used = [], [], 0
    for block in blocks.values():
        if len(block) < 2:
            continue
        used += len(block)
        for out, mat in ((xs,[g.her for g in block]), (ys,[g.ys[name] for g in block])):
            cols = list(map(fmean, zip(*mat,strict=True)))
            grand = fmean(cols)
            for row in mat:
                out.extend(v-fmean(row)-c+grand for v,c in zip(row,cols,strict=True))
    return corr(xs,ys), used


def rank_tables(groups):
    """Report all 30 tests. Multiplicity correction covers only this stated family."""
    tests = []
    for mode in ("preparation","synchronized_batch"):
        sub = [g for g in groups if mode == "preparation" or g.n == 3]
        for name in TARGETS:
            tau, p, blocks = exact(sub, name, mode != "preparation")
            tests.append(dict(scheme=mode,outcome=name,preparations=len(sub),
                              blocks=blocks,tau=float(tau),exact_p=str(p),
                              p=float(p),p_bonferroni_30=min(1,float(p)*30)))
    assert len(tests) == 30
    rows = []
    for name in TARGETS:
        pooled, centered = correlations(groups, name)
        dc, used = double_centered(groups,name)
        row = dict(outcome=name,pooled_r=pooled,within_r=centered,
                   double_centered_r=dc,double_centered_preparations=used)
        for label, sub in [("all",groups),("uoft",[g for g in groups if g.source == "uoft"]),
                           ("vsp",[g for g in groups if g.source == "vsp"]),
                           ("development",[g for g in groups if g.partition == "development"]),
                           ("old_holdout",[g for g in groups if g.partition == "holdout"]),
                           ("original_clean",[g for g in groups if g.clean]),
                           ("no_flags",[g for g in groups if not g.flagged]),
                           ("without_uoft4",[g for g in groups if g.batch != "uoft_4"]),
                           ("matched_dates",[g for g in groups if not g.date_conflict])]:
            row[label+"_groups"] = len(sub)
            row[label+"_tau"] = fmean(signed_score(g.her,g.ys[name]) for g in sub)/3
        rows.append(row)
    return rows, tests
