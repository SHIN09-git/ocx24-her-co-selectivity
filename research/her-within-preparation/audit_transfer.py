"""Independent numerical reconstruction from saved currents, using centered products."""
import csv
from itertools import product
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[2]
R = Path(__file__).resolve().parent / "results"
JS = [50,100,150,200,300]
OUT = [f"{s}_{j}" for s in ("voltage","fe_co","fe_h2") for j in JS]


def read(path):
    with path.open(encoding="utf8",newline="") as f:
        return list(csv.DictReader(f))


def close(x,y):
    assert np.allclose(np.asarray(x,dtype=float), np.asarray(y,dtype=float),
                       rtol=1.e-9,atol=1.e-10),(x,y)


def panel():
    data = ROOT/"02_data"
    records = read(data/"features.csv")
    by_id = {}
    for r in records:
        by_id.setdefault(r["prep_group"],[]).append(r)
    groups = [sorted(g,key=lambda row: int(row["replicate"])) for _,g in sorted(by_id.items()) if len(g)>1]
    current = {(r["electrode_id"],int(float(r["current density"]))):r
               for part in ("development","holdout") for r in read(data/(part+"_currents.csv"))}
    mats, terms, diffs, pair_ids = [], [], [], []
    for k,g in enumerate(groups):
        a = np.array([[float(f["her_voltage_V"])] +
                      [float(current[f["electrode_id"],j][field])
                       for field in ("voltage","fe_co","fe_h2") for j in JS] for f in g])
        mats.append(a)
        # mean over unordered pairs = twice the unbiased sample covariance
        terms.append(2*np.cov(a,rowvar=False,ddof=1)[0])
        # Evaluate a different set of rows from the production code: both orders.
        for i,u in enumerate(a):
            for j,v in enumerate(a):
                if i != j:
                    diffs.append(u-v)
                    pair_ids.append(k)
    keys = {field:np.array([g[0][field] for g in groups]) for field in
            ["prep_group","partition","element_group","batch_id","source"]}
    keys["all_clean"] = np.array([all(o["in_official_clean"]=="True" for o in g) for g in groups])
    bad = {r["sample id"] for r in read(data/"quality_flags_all_currents.csv") if "True" in r.values()}
    keys["no_flags"] = np.array([not any(f["electrode_id"] in bad for f in g) for g in groups])
    return mats,keys,np.array(terms),np.array(diffs),np.array(pair_ids)


def check_stress(mats, subsets, slope):
    """Rebuild each extreme via residual ranges instead of pairwise sums."""
    rows = read(R/"test_input_stress.csv")
    assert len(rows) == 140
    budgets = sorted({int(r["budget_uv"]) for r in rows})
    delta = np.asarray(budgets)[:,None,None] / 1.e6
    score = {}
    for size in (2,3):
        loc = np.array([i for i,a in enumerate(mats) if len(a)==size])
        cube = np.stack([mats[i] for i in loc])
        h, y = cube[:,:,0], cube[:,:,1:6]
        scale = 1 if size==2 else 2/3
        baseline = scale*np.ptp(y,axis=1).mean(axis=-1)
        worst = np.zeros((len(budgets),len(loc)))
        for pattern in product((-1,1),repeat=size):
            x = h + delta*np.asarray(pattern)
            residual = y - (x*slope[loc,None])[...,None]
            worst = np.maximum(worst,scale*np.ptp(residual,axis=2).mean(axis=-1))
        eligible = (h-h.min(axis=1,keepdims=True) <= 2*delta+1.e-13)
        chosen = np.where(eligible,y[:,:,3],-np.inf).max(axis=2)
        for name,a in [("five_current_mae",baseline-worst),
                       ("voltage200_choice",y[:,:,3].mean(axis=1)-chosen)]:
            if name not in score:
                score[name] = np.full((len(budgets),len(mats)),np.nan)
            score[name][:,loc] = a*1000
    for r in rows:
        g = score[r["target"]][:,subsets[r["subset"]]].mean(axis=1)
        idx = budgets.index(int(r["budget_uv"]))
        close(g[idx],r["worst_gain_mv"])
        assert (g[idx]>0) == (r["positive"]=="True")
        gap = int(r["first_nonpositive_uv"])
        assert g[budgets.index(gap-1)]>0 >= g[budgets.index(gap)]
    print("Verified all 140 stress rows and both sides of ten grid thresholds.")


def main():
    mats,k,terms,pairs,group = panel()
    n = len(mats)
    assert n == 116 and pairs.shape == (612,16)
    all_rows = np.ones(n,dtype=bool)
    subsets = dict(all=all_rows, development=k["partition"]=="development",
                   old_holdout=k["partition"]=="holdout", uoft=k["source"]=="uoft",
                   vsp=k["source"]=="vsp",without_uoft4=k["batch_id"]!="uoft_4",
                   all_clean=k["all_clean"], no_flags=k["no_flags"])
    def refit(rows, other):
        mask = np.tile(subsets["development"] & rows,(n,1))
        for col in ["batch_id","element_group"]+(["source"] if other else []):
            mask &= k[col][:,None] != k[col][None,:]
        assert not mask.diagonal().any()
        weighted = mask@terms
        return mask.sum(axis=1), weighted[:,1:]/weighted[:,:1]

    def check_loss(r, rows, slopes):
        target, model = r["outcome"], r["model"]
        if target in OUT:
            cols = [OUT.index(target)]
        else:
            cols = [idx for idx,name in enumerate(OUT) if name.startswith(target+"_")]
        if model == "separate":
            coef = slopes[:,cols]
        else:
            vec = np.array(JS,dtype=float)
            X = {"shift":np.ones((5,1)), "current_only":vec[:,None],
                 "shift_and_tilt":np.column_stack([np.ones(5),vec])}[model]
            fit = np.linalg.lstsq(X,slopes[:,:5].T,rcond=None)[0]
            coef = (X@fit).T[:,cols]
        true = pairs[:,1:][:,cols]
        pred = pairs[:,:1]*coef[group]
        def losses(err):
            count = np.bincount(group)
            return [np.bincount(group,weights=y.mean(axis=1))[rows]/count[rows]
                    for y in (np.abs(err),err**2)]
        mae0,mse0 = losses(true)
        mae1,mse1 = losses(true-pred)
        expect = [mae0.mean(),mae1.mean(),(mae0-mae1).mean(),mse0.mean()**.5,mse1.mean()**.5,
                  1-mse1.mean()/mse0.mean()]
        close(expect,[r[key] for key in ("mae_zero","mae_model","gain","rms_zero","rms_model","r2_vs_zero")])
        assert int(r["preps"]) == rows.sum() and int(r["pairs"])*2 == rows[group].sum()
        assert int(r["mae_improved"]) == (mae0>mae1).sum()
        assert int(r["mae_worse"]) == (mae0<mae1).sum()

    fits = {rule:refit(all_rows,rule.startswith("other"))
            for rule in ("batch_and_elements","other_source_and_elements")}
    saved = read(R/"training_slopes.csv")
    assert len(saved) == 2*n
    for r in saved:
        idx = list(k["prep_group"]).index(r["prep_group"])
        counts, slope = fits[r["rule"]]
        assert int(r["ntrain"]) == counts[idx]
        close(slope[idx],[r[key] for key in OUT])
    results = read(R/"difference_models.csv")
    for r in results:
        check_loss(r,subsets[r["subset"]],fits[r["rule"]][1])
    deletes = read(R/"refit_deletions.csv")
    for r in deletes:
        col = "batch_id" if r["delete_by"] == "batch" else "element_group"
        rows = k[col] != r["removed"]
        assert rows.sum() < n
        check_loss(r,rows,refit(rows,False)[1])
    choices = read(R/"member_selection.csv")
    for r in choices:
        js = OUT.index(r["outcome"])+1
        groups = [mats[i] for i in np.where(subsets[r["subset"]])[0]]
        uniform = np.mean([a[:,js].mean() for a in groups])
        chosen = np.mean([a[a[:,0]==a[:,0].min(),js].mean() for a in groups])
        oracle = np.mean([(np.min if js==4 else np.max)(a[:,js]) for a in groups])
        close([uniform,chosen,chosen-uniform,oracle],
              [r[s] for s in ("uniform","minimum_her","difference","outcome_oracle")])
    assert (len(results),len(deletes),len(choices)) == (576,240,24)
    check_stress(mats,subsets,fits["batch_and_elements"][1][:,:5].mean(axis=1))
    print("Verified 232 fold rows, 576 error summaries, 240 delete-and-refit comparisons and 24 choices.")


if __name__ == "__main__":
    main()
