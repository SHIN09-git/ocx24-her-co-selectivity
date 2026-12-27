"""Report preparation-level ranks and the exact nested covariance decomposition."""
import argparse
from collections import defaultdict
import csv
from io import StringIO
from math import fsum, isclose
from pathlib import Path
from statistics import fmean

from paired import build, TARGETS
from exact_rank import rank_tables

OUT = Path(__file__).resolve().parent / "results"


def save(name, rows, check):
    assert rows
    buf = StringIO(newline="")
    writer = csv.DictWriter(buf, fieldnames=list(rows[0]), lineterminator="\n")
    writer.writeheader()
    for row in rows:
        writer.writerow({k:format(v,".12g") if isinstance(v, float) else v
                         for k,v in row.items()})
    dest = OUT / name
    if check:
        assert dest.read_text(encoding="utf8") == buf.getvalue(), name
    else:
        OUT.mkdir(exist_ok=True)
        dest.write_text(buf.getvalue(), encoding="utf8", newline="\n")


def decompose(groups, name):
    """Empirical covariance (divide by N), successive projections onto nested cells."""
    obs = [(g.source,g.batch,g.key,s,x,y) for g in groups
           for s,x,y in zip(g.ids,g.her,g.ys[name],strict=True)]
    n = len(obs)
    prev = [(fmean(row[4] for row in obs), fmean(row[5] for row in obs))]*n
    overall = fsum((x-prev[0][0])*(y-prev[0][1]) for *_,x,y in obs)/n
    result = []
    for j,label in enumerate(("source","batch_within_source","prep_within_batch","electrode_within_prep")):
        by_id = defaultdict(list)
        for row in obs:
            by_id[row[j]].append(row)
        cells = {k:(fmean(r[4] for r in v),fmean(r[5] for r in v)) for k,v in by_id.items()}
        now = [cells[row[j]] for row in obs]
        delta = [(x-a,y-b) for (x,y),(a,b) in zip(now,prev,strict=True)]
        cov = fsum(dx*dy for dx,dy in delta)/n
        vx = fsum(dx*dx for dx,dy in delta)/n
        vy = fsum(dy*dy for dx,dy in delta)/n
        result.append(dict(outcome=name,level=label,number_of_cells=len(cells),electrodes=n,
                           her_variance=vx,response_variance=vy,covariance=cov,
                           component_slope=cov/vx,total_covariance=overall))
        prev = now
    assert isclose(fsum(row["covariance"] for row in result),overall,abs_tol=1e-12)
    return result


def run(check):
    groups = [g for g in build() if g.n >= 2]
    rows, perms = rank_tables(groups)
    parts = [row for name in TARGETS for row in decompose(groups,name)]
    save("correlations.csv", rows, check)
    save("permutations.csv", perms, check)
    save("covariance.csv", parts, check)
    print("Repeated preparations:", len(groups), "electrodes:", sum(g.n for g in groups))
    print("Outcome pooled_r within_r adjusted_r rank score 30-test-adjusted P (individual, synchronized)")
    for row, first, second in zip(rows,perms[:15],perms[15:],strict=True):
        print(row["outcome"],*(f"{row[x]:.4f}" for x in
              ["pooled_r","within_r","double_centered_r","all_tau"]),
              *(f"{p['p_bonferroni_30']:.6g}" for p in (first,second)))
    print("Voltage 200 | covariance (V^2), scaled by 1000")
    for row in parts:
        if row["outcome"] == "voltage_200":
            print(row["level"],f"{1000*row['covariance']:.6f}")
    print("All three tables matched." if check else "Wrote three result tables.")


if __name__ == "__main__":
    parser = argparse.ArgumentParser()
    parser.add_argument("--check", action="store_true", help="compare instead of writing tables")
    run(parser.parse_args().check)
