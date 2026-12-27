"""Cross-fit pair differences without any label from the test batch or element set."""
import argparse
from itertools import combinations
from math import fsum, sqrt
from statistics import fmean

from association import save
from paired import CURRENTS, FIELDS, TARGETS, build


def contrasts(g):
    """Column 0 is HER. Columns 1: are voltages, CO and H2 efficiencies."""
    values = [g.her] + [g.ys[name] for name in TARGETS]
    pairs = [tuple(v[i]-v[j] for v in values) for i,j in combinations(range(g.n),2)]
    assert len(pairs) in (1,3)
    return pairs


def terms(pairs):
    """Accumulate one contribution per preparation, not per pair."""
    return tuple(fmean(row[0]*row[j] for row in pairs) for j in range(len(TARGETS)+1))


def fit(groups, moment):
    xx, *xy = (fsum(nums) for nums in zip(*(moment[g.key] for g in groups),strict=True))
    assert xx > 0
    return tuple(z/xx for z in xy)


def modes(slopes):
    """Response-specific slopes, a shared voltage shift and two shape restrictions."""
    jbar = fmean(CURRENTS)
    jj = [(j-jbar)/100 for j in CURRENTS]
    v = slopes[:5]
    center = fmean(v)
    tilt = fsum(x*y for x,y in zip(jj,v,strict=True))/fsum(x*x for x in jj)
    prop = fsum(j*y for j,y in zip(CURRENTS,v,strict=True))/sum(j*j for j in CURRENTS)
    return {"separate":slopes, "shift":(center,)*5, "current_only":tuple(prop*j for j in CURRENTS),
            "shift_and_tilt":tuple(center+tilt*x for x in jj)}


def fit_all(groups, moment, cross_source=False):
    # Fits depend only on the source/batch key and element set, not the row.
    cache = {}
    stats = {}
    for g in groups:
        key = g.batch, g.elements
        if key not in cache:
            train = [s for s in groups if s.partition=="development" and s.batch != g.batch
                     and s.elements != g.elements and (not cross_source or s.source != g.source)]
            assert train and all(s.key != g.key for s in train)
            cache[key] = (len(train), fit(train, moment))
        stats[g.key] = cache[key]
    return stats


def slices(groups):
    return {"all":groups, "development":[g for g in groups if g.partition == "development"],
            "old_holdout":[g for g in groups if g.partition == "holdout"],
            "uoft":[g for g in groups if g.source == "uoft"],
            "vsp":[g for g in groups if g.source == "vsp"],
            "without_uoft4":[g for g in groups if g.batch != "uoft_4"],
            "all_clean":[g for g in groups if g.clean],
            "no_flags":[g for g in groups if not g.flagged]}


def losses(group_pairs, coeffs, positions):
    """Aggregate within a group first. Positions refer to TARGETS."""
    errs = [row[j+1]-row[0]*coeffs[j] for row in group_pairs for j in positions]
    return fmean(map(abs,errs)), fmean(e*e for e in errs)


def summary(groups, inputs, response, model, fit_table):
    if response in FIELDS:
        positions = range(5*FIELDS.index(response),5*FIELDS.index(response)+5)
    else:
        positions = [TARGETS.index(response)]
    base, actual, gain = [], [], []
    for g in groups:
        pairs = inputs[g.key]
        pred = modes(fit_table[g.key][1])[model]
        r0 = losses(pairs, [0.]*len(TARGETS), positions)
        r1 = losses(pairs, pred, positions)
        base.append(r0)
        actual.append(r1)
        gain.append(r0[0]-r1[0])
    bmae, bmse = map(fmean,zip(*base))
    mae, mse = map(fmean,zip(*actual))
    return dict(outcome=response,model=model,preps=len(groups),pairs=sum(len(inputs[g.key]) for g in groups),
                mae_zero=bmae,mae_model=mae,gain=bmae-mae,rms_zero=sqrt(bmse),rms_model=sqrt(mse),
                r2_vs_zero=1-mse/bmse,mae_improved=sum(x>0 for x in gain),
                mae_worse=sum(x<0 for x in gain),mae_equal=sum(x==0 for x in gain))


def selection(groups):
    """Compare minimum-HER member to uniform choice and an outcome oracle."""
    for name in ("voltage_200","fe_co_200","fe_h2_200"):
        chosen, uniform, oracle = [], [], []
        for g in groups:
            y = g.ys[name]
            selected = [k for k,v in enumerate(g.her) if v == min(g.her)]
            chosen.append(fmean(y[i] for i in selected))
            uniform.append(fmean(y))
            oracle.append((min if name=="voltage_200" else max)(y))
        yield dict(outcome=name,preps=len(groups),uniform=fmean(uniform),minimum_her=fmean(chosen),
                   difference=fmean(chosen)-fmean(uniform),outcome_oracle=fmean(oracle),
                   chosen_smaller=sum(a<b for a,b in zip(chosen,uniform,strict=True)))


def deletion(groups, inputs, moment):
    for field in ("batch","elements"):
        for key in sorted({getattr(g,field) for g in groups}):
            sub = [g for g in groups if getattr(g,field) != key]
            fits = fit_all(sub, moment)
            for target, method in [("voltage","shift"),("voltage_200","separate"),
                                   ("fe_co_200","separate"),("fe_h2_200","separate")]:
                row = summary(sub, inputs, target, method, fits)
                yield dict(delete_by=field,removed=key, **row)


def run(check):
    groups = [g for g in build() if g.n > 1]
    inputs = {g.key:contrasts(g) for g in groups}
    moment = {k:terms(v) for k,v in inputs.items()}
    summaries, training, choices = [], [], []
    for rule in ("batch_and_elements","other_source_and_elements"):
        fits = fit_all(groups,moment,rule.startswith("other"))
        for g in groups:
            count, slopes = fits[g.key]
            training.append(dict(rule=rule,prep_group=g.key,partition=g.partition,batch=g.batch,
                                 element_set=g.elements,ntrain=count,**dict(zip(TARGETS,slopes,strict=True))))
        for label,sub in slices(groups).items():
            for name in TARGETS+FIELDS:
                for model in (["separate","shift","current_only","shift_and_tilt"]
                              if name.startswith("voltage") else ["separate"]):
                    row = summary(sub,inputs,name,model,fits)
                    summaries.append(dict(rule=rule,subset=label,**row))
    for label,sub in slices(groups).items():
        choices.extend(dict(subset=label,**r) for r in selection(sub))
    leave = list(deletion(groups, inputs, moment))
    save("difference_models.csv",summaries,check)
    save("training_slopes.csv",training,check)
    save("refit_deletions.csv",leave,check)
    save("member_selection.csv",choices,check)
    print("Strict folds: range of development training counts",
          min(r["ntrain"] for r in training if r["rule"]=="batch_and_elements"),
          max(r["ntrain"] for r in training if r["rule"]=="batch_and_elements"))
    for r in summaries:
        if r["subset"] == "all" and (r["outcome"] in ("voltage","fe_co_200","fe_h2_200")
                                     or r["outcome"]=="voltage_200" and r["model"]=="separate"):
            print(r["rule"],r["outcome"],r["model"],
                  *(f"{r[k]:.6g}" for k in ("mae_zero","mae_model","gain","r2_vs_zero")))
    for name in ("voltage","voltage_200","fe_co_200","fe_h2_200"):
        z = [r["gain"] for r in leave if r["outcome"] == name]
        print(name,"refit gain range",min(z),max(z))
    print("Matched four saved outputs." if check else "Wrote four output tables.")


if __name__ == "__main__":
    p = argparse.ArgumentParser()
    p.add_argument("--check", action="store_true")
    run(p.parse_args().check)
