"""Rebuild the fixed paired OCx24 panel and verify every analysis row."""
from collections import Counter, defaultdict
import csv
from dataclasses import dataclass
from hashlib import sha256
import json
import math
from pathlib import Path
import re

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "01_sources/ocx/data/experimental_data/ExpDataDump_241113.csv"
DATA = ROOT / "02_data"
RAW_HASH = "be928b87325d7c3efdd3bebb2e05c026a4762bc610e3715a0380e81399b672f2"
CURRENTS = (50, 100, 150, 200, 300)
FIELDS = ("voltage", "fe_co", "fe_h2")
TARGETS = tuple(f"{name}_{j}" for name in FIELDS for j in CURRENTS)
if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def data(path):
    with path.open("r", encoding="utf-8-sig", newline="") as f:
        yield from csv.DictReader(f)


def unique(path, key):
    out = {}
    for r in data(path):
        k = key(r)
        assert k not in out, (path, k)
        out[k] = r
    return out


def numeric(a, b):
    return abs(float(a)-float(b)) < 1e-10


@dataclass(frozen=True)
class Prep:
    key: str
    partition: str
    source: str
    batch: str
    elements: str
    ids: tuple
    her: tuple
    ys: dict
    clean: bool
    flagged: bool
    date_conflict: bool
    xrf_count: int

    @property
    def n(self):
        return len(self.ids)


def build():
    """Load all 441 electrodes. Keep the 114 singletons for audit, not contrasts."""
    assert sha256(RAW.read_bytes()).hexdigest() == RAW_HASH
    split = json.loads((ROOT/"00_admin/split_manifest.json").read_text(encoding="utf8"))
    for file, digest in split["hashes"].items():
        assert sha256((DATA/file).read_bytes()).hexdigest() == digest
    feats = unique(DATA/"features.csv", lambda r: r["electrode_id"])
    excluded = unique(DATA/"exclusions.csv", lambda r: r["sample id"])
    flags = unique(DATA/"quality_flags_all_currents.csv",
                   lambda r: (r["sample id"], int(float(r["current density"]))))
    saved, outcomes = {}, {}
    for part in ("development", "holdout"):
        full = unique(DATA/f"{part}_currents.csv",
                      lambda r: (r["electrode_id"], int(float(r["current density"]))))
        target = unique(DATA/f"{part}_targets.csv", lambda r: r["electrode_id"])
        assert set(target) == {k for k,v in feats.items() if v["partition"] == part}
        assert set(full) == {(k,j) for k in target for j in CURRENTS}
        assert not (set(saved) & set(full))
        saved.update(full)
        outcomes.update(target)
    # The quality ledger covers the five CO2R rows of the missing-HER electrode too.
    assert set(flags) == set(saved) | {(i, j) for i in excluded for j in CURRENTS}

    raw = defaultdict(dict)
    counts = Counter()
    for line, r in enumerate(data(RAW), 2):
        if r["rep"] in ("avg", "std"):
            counts["summary"] += 1
            continue
        assert r["rep"].isdigit() and r["sample id"].endswith("_rep"+r["rep"])
        ident = r["sample id"]
        j = float(r["current density"])
        assert j.is_integer()
        k = r["reaction"], int(j)
        counts[k[0]] += 1
        assert k not in raw[ident]
        raw[ident][k] = (line, r)
    assert counts == {"summary":2760, "HER":442, "CO2R":2210}
    assert set(raw) == (set(feats) | set(excluded)) and not set(feats) & set(excluded)
    assert len(excluded) == 1 and len(feats) == 441
    groups = defaultdict(list)
    for ident, by_key in raw.items():
        assert set(by_key) == {("HER",50)} | {("CO2R",j) for j in CURRENTS}
        hline, her = by_key["HER",50]
        if ident in excluded:
            assert not her["voltage"] and hline == int(excluded[ident]["raw_csv_line_her"])
            continue
        f = feats[ident]
        assert int(f["her_csv_line"]) == hline and numeric(f["her_voltage_raw_V"], her["voltage"])
        h = abs(float(her["voltage"]))
        assert h > 0 and numeric(f["her_voltage_V"], h)
        prep = re.sub(r"_rep[0-9]+$", "", ident)
        assert prep == f["prep_group"] and int(f["replicate"]) == int(her["rep"])
        assert f["batch_id"] == her["source"]+"_"+str(int(her["batch number"]))
        assert f["source"] == her["source"] and f["nominal_composition"] == her["composition"]
        chem = her["composition"].split("-")
        elements = "-".join(sorted(set(e for e,v in zip(chem[::2], chem[1::2], strict=True)
                                        if float(v) > 0)))
        assert f["element_group"] == elements
        assert (f["partition"] == "holdout") == (elements in split["holdout_element_groups"])
        ys, bad = {}, False
        for j in CURRENTS:
            line, r = by_key["CO2R",j]
            assert all(r[col] == her[col] for col in ("source","batch number","batch date",
                                                       "composition","post processing id","rep"))
            prev = saved[ident,j]
            fl = flags[ident,j]
            assert int(prev["raw_csv_line"]) == int(fl["raw_csv_line"]) == line
            for name in FIELDS:
                y = float(r[name])
                assert math.isfinite(y) and numeric(y, prev[name])
                ys[f"{name}_{j}"] = y
            if j == 200:
                assert int(f["co2_csv_line"]) == line
                for field, label in zip(FIELDS, ("co2_voltage_V","co_fe_pct","h2_fe_pct"), strict=True):
                    assert numeric(outcomes[ident][label], r[field])
            for var in ("fe_h2","fe_co","fe_ch4","fe_c2h4"):
                assert (not 0 <= float(r[var]) <= 100) == (fl[var+"_outside_0_100"] == "True")
            assert (float(r["fe_gas_total"]) > 100) == (fl["gas_total_above_100"] == "True")
            assert (float(r["fe_liquid"]) < 0) == (fl["liquid_residual_below_0"] == "True")
            bad |= "True" in fl.values()
        groups[prep].append((int(her["rep"]),ident,h,ys,bad))

    result = []
    for key, entries in sorted(groups.items()):
        ordered = sorted(entries)
        rep, ids, hs, ys, flags = zip(*ordered)
        assert len(set(rep)) == len(rep) and len(ids) in (1,2,3)
        if len(ids) > 1:
            assert rep == tuple(range(1,len(rep)+1))
        props = [feats[k] for k in ids]
        f = props[0]
        for name in ("partition","source","batch_id","element_group","nominal_composition"):
            assert all(p[name] == f[name] for p in props)
        result.append(Prep(key, f["partition"], f["source"], f["batch_id"], f["element_group"],
                           ids, hs, {name:tuple(y[name] for y in ys) for name in TARGETS},
                           all(p["in_official_clean"] == "True" for p in props), any(flags),
                           any(p["batch_date_conflict"] == "True" for p in props),
                           len({p["xrf_composition"] for p in props if p["xrf_composition"]})))
    assert Counter(g.n for g in result) == {1:114,2:21,3:95}
    return result


if __name__ == "__main__":
    groups = build()
    repeated = [g for g in groups if g.n > 1]
    print("raw SHA256:", RAW_HASH)
    print("checked 441 HER values, 2205 CO2R rows, 6615 current-specific outcomes")
    print("preparation sizes:", dict(sorted(Counter(g.n for g in groups).items())))
    for part in ("all","development","holdout","uoft","vsp"):
        sub = [g for g in repeated if part == "all" or part in (g.partition,g.source)]
        print(part, "preps",len(sub),"electrodes",sum(g.n for g in sub),
              "batches",len({g.batch for g in sub}),"element sets",len({g.elements for g in sub}),
              "all-clean preps",sum(g.clean for g in sub),"any-FE-flag preps",sum(g.flagged for g in sub),
              "varying-XRF preps",sum(g.xrf_count > 1 for g in sub))
