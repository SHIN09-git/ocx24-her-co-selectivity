"""Exact finite-sample voltage shocks to test inputs, holding training records fixed."""
import argparse
from decimal import Decimal
from fractions import Fraction as F
from itertools import combinations, product
from math import comb

from association import save
from paired import CURRENTS, RAW, build, data
from transfer import slices

SCALE = 10**18
UV = SCALE//10**6


def integer(raw):
    scaled = Decimal(raw)*SCALE
    assert scaled == int(scaled)
    return int(scaled)


class Voltage:
    def __init__(self,g,raw):
        self.g = g
        self.x = [abs(raw[i,"HER",50]) for i in g.ids]
        self.y = [[raw[i,"CO2R",j] for j in CURRENTS] for i in g.ids]
        assert len(set(self.x)) == g.n
        self.idx = list(combinations(range(g.n),2))
        self.dx = [self.x[i]-self.x[j] for i,j in self.idx]
        self.dy = [[a-b for a,b in zip(self.y[i],self.y[j],strict=True)] for i,j in self.idx]
        # One group contributes equal total weight even when there are three pairs.
        mult = 3//comb(g.n,2)
        self.num = mult*sum(d*sum(e) for d,e in zip(self.dx,self.dy,strict=True))
        self.den = mult*len(CURRENTS)*sum(d*d for d in self.dx)
        self.baseline = F(sum(abs(x) for e in self.dy for x in e),len(self.dy)*len(CURRENTS)*SCALE)
        self.delta = {tuple(sign[i]-sign[j] for i,j in self.idx)
                      for sign in product((-1,1),repeat=g.n)}

    def freeze(self,train):
        self.n = sum(v.num for v in train)
        self.d = sum(v.den for v in train)
        assert self.d > 0
        self.res = [[z*self.d-x*self.n for z in y] for y,x in zip(self.dy,self.dx,strict=True)]

    def error(self,uv):
        # An absolute-error sum is convex in all test HER readings.
        scale = uv*UV*self.n
        def loss(change):
            return sum(abs(r-d*scale) for rs,d in zip(self.res,change,strict=True) for r in rs)
        worst = max(loss(c) for c in self.delta)
        return F(worst,self.d*len(self.idx)*len(CURRENTS)*SCALE)

    def selection_advantage(self,uv):
        at200 = [r[3] for r in self.y]
        worst = max(y for h,y in zip(self.x,at200,strict=True) if h <= min(self.x)+2*uv*UV)
        return F(sum(at200)-len(at200)*worst,len(at200)*SCALE)


def threshold(gain):
    """First integer number of microvolts without strictly positive average gain."""
    if gain(0) <= 0:
        return 0
    lo, hi = 0, 1000000
    assert gain(hi) <= 0
    while hi-lo > 1:
        x = (lo+hi)//2
        if gain(x) > 0:
            lo = x
        else:
            hi = x
    assert gain(hi-1) > 0 >= gain(hi)
    return hi


def evaluate(groups, write=True):
    raw = {(r["sample id"],r["reaction"],int(float(r["current density"]))):integer(r["voltage"])
           for r in data(RAW) if r["rep"].isdigit() and r["voltage"]}
    panel = {g.key:Voltage(g,raw) for g in groups}
    for v in panel.values():
        v.freeze([u for u in panel.values() if u.g.partition == "development"
                  and u.g.batch != v.g.batch and u.g.elements != v.g.elements])
    for name, sub in slices(groups).items():
        if name not in ("all","uoft","vsp","development","old_holdout"):
            continue
        cols = [panel[g.key] for g in sub]

        def average(uv, target):
            if target == "five_current_mae":
                return sum(v.baseline-v.error(uv) for v in cols)/len(cols)
            return sum(v.selection_advantage(uv) for v in cols)/len(cols)

        for target in ("five_current_mae","voltage200_choice"):
            gain = lambda u: average(u,target)
            loss_at = threshold(gain)
            levels = sorted({0,1000,2500,5000,10000,15000,20000,30000,40000,50000,
                             75000,100000,max(0,loss_at-1),loss_at})
            gains = [gain(u) for u in levels]
            assert all(p >= q for p,q in zip(gains,gains[1:]))
            if write:
                print(name,target,"first nonpositive gain (microvolts)",loss_at,
                      "gain at 0/5/10mV (mV)",*(round(float(gain(u)*1000),3) for u in (0,5000,10000)))
            for u,z in zip(levels,gains,strict=True):
                yield dict(subset=name,target=target,preps=len(sub),budget_uv=u,
                           worst_gain_mv=float(z*1000),positive=z>0,first_nonpositive_uv=loss_at)


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check",action="store_true")
    groups = [g for g in build() if g.n > 1]
    save("test_input_stress.csv",list(evaluate(groups)),parser.parse_args().check)
