"""Independent replay of the rank and projection tables from the published panel.

No production helpers imported. Rebuild null counts by integer polynomial
multiplication with a digit base larger than the number of assignments.
"""
import csv
from collections import defaultdict
from fractions import Fraction
from itertools import combinations, permutations
from math import isclose, factorial, prod
from pathlib import Path
from statistics import correlation, mean

HERE = Path(__file__).resolve().parent
DATA = HERE.parents[1]/"02_data"


def rows(path):
    with path.open(encoding="utf-8-sig",newline="") as f:
        return list(csv.DictReader(f))


def approx(a, b):
    assert isclose(float(a),float(b),abs_tol=1e-10,rel_tol=2e-10), (a,b)


def score(pairs):
    concordances = 0
    for (x,y),(u,v) in combinations(pairs,2):
        if x != u and y != v:
            concordances += 1 if (x < u) == (y < v) else -1
    return concordances * (3 if len(pairs) == 2 else 1)


def distribution(blocks):
    sizes = [len(b[0]) for b in blocks]
    count = prod(factorial(n) for n in sizes)
    width = count.bit_length()
    mask = (1 << width)-1
    packed = 1
    observed = sum(score(z) for b in blocks for z in b)
    offset = 0
    for b,n in zip(blocks,sizes,strict=True):
        polynomial = 0
        offset += 3*len(b)
        for p in permutations(range(n)):
            # Shuffle outcomes, the inverse assignment to shuffling HER.
            s = sum(score([(a[i][0],a[p[i]][1]) for i in range(n)]) for a in b)
            polynomial += 1 << (width*(s+3*len(b)))
        packed *= polynomial
    total = extreme = 0
    for k in range(-offset,offset+1):
        n = packed & mask
        packed >>= width
        total += n
        if abs(k) >= abs(observed):
            extreme += n
    assert packed == 0 and total == count
    return observed/offset, Fraction(extreme,count)


def covariance(pairs):
    return mean(x*y for x,y in pairs)-mean(x for x,y in pairs)*mean(y for x,y in pairs)


def main():
    info = rows(DATA/"features.csv")
    keyed = defaultdict(list)
    for f in info:
        keyed[f["prep_group"]].append(f)
    groups = {k:sorted(v,key=lambda r:int(r["replicate"])) for k,v in keyed.items() if len(v)>1}
    currents = rows(DATA/"development_currents.csv")+rows(DATA/"holdout_currents.csv")
    lookup = {(o["electrode_id"],int(float(o["current density"]))):o for o in currents}
    assert len(info)==441 and len(groups)==116 and len(lookup)==len(currents)==2205
    results = HERE/"results"
    tests = rows(results/"permutations.csv")
    parts = rows(results/"covariance.csv")
    corr = rows(results/"correlations.csv")
    assert len(tests)==30 and len(parts)==60 and len(corr)==15
    for out in corr:
        name = out["outcome"]
        col, j = name.rsplit("_",1)
        panel = {k:[(float(f["her_voltage_V"]),float(lookup[f["electrode_id"],int(j)][col]))
                    for f in v] for k,v in groups.items()}
        sync = defaultdict(list)
        for k,g in panel.items():
            if len(g)==3:
                sync[groups[k][0]["batch_id"]].append(g)
        for rec in (v for v in tests if v["outcome"]==name):
            blocks = list(sync.values()) if rec["scheme"]=="synchronized_batch" else [[g] for g in panel.values()]
            stat, probability = distribution(blocks)
            approx(stat,rec["tau"])
            assert probability == Fraction(rec["exact_p"])
            approx(min(1,30*probability),rec["p_bonferroni_30"])
        obs = [r for g in panel.values() for r in g]
        approx(correlation(*zip(*obs)),out["pooled_r"])
        def centered(g):
            return [(x-mean(u for u,v in g),y-mean(v for u,v in g)) for x,y in g]
        centered_rows = [z for g in panel.values() for z in centered(g)]
        approx(correlation(*zip(*centered_rows)),out["within_r"])
        doubles = []
        for block in sync.values():
            if len(block)>1:
                for rep in zip(*[centered(g) for g in block]):
                    doubles.extend(centered(rep))
        approx(correlation(*zip(*doubles)),out["double_centered_r"])
        # Within-cell cross products differencing instead of projecting means.
        previously = covariance(obs)
        comp = [v for v in parts if v["outcome"] == name]
        for field, r in zip(["source","batch_id","prep_group","electrode_id"],comp,strict=True):
            cells = defaultdict(list)
            for k,g in panel.items():
                for f,pair in zip(groups[k],g,strict=True):
                    cells[f[field]].append(pair)
            residual = sum(len(z)*covariance(z) for z in cells.values())/len(obs)
            approx(previously-residual,r["covariance"])
            previously = residual
    print("Verified 30 exact assignment probabilities, 45 correlations and 60 covariance components.")


if __name__ == "__main__":
    main()
