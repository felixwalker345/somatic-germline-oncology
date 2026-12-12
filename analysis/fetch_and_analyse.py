#!/usr/bin/env python3
"""
Somatic and germline genetic evidence in oncology drug success.

Pulls target-disease genetic evidence and drug clinical stages from the Open Targets
Platform GraphQL API, tags each target-indication pair by the kind of genetic evidence
behind it, and compares how far drugs against those pairs got.

Usage:
    python analysis/fetch_and_analyse.py --out results/

Intermediate pulls are cached under --cache so an interrupted run can be resumed.
"""
from __future__ import annotations

import argparse
import json
import os
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy import stats

API = "https://api.platform.opentargets.org/api/v4/graphql"
MIN_INTERVAL = 0.5          # seconds between requests, to stay polite
CANCER_AREA = "MONDO_0045024"   # 'cancer or benign tumor' therapeutic area
UMBRELLA = {"MONDO_0005070", "MONDO_0004992", "MONDO_0045024"}  # neoplasm, cancer, the area
MIN_DRUG_ROWS = 10
SCORE_THRESHOLD = 0.10

SOMATIC = ["cancer_gene_census", "intogen", "eva_somatic", "cancer_biomarkers"]
GERMLINE = ["gwas_credible_sets", "eva", "gene_burden", "genomics_england",
            "clingen", "orphanet", "gene2phenotype", "uniprot_variants"]
DATASOURCES = SOMATIC + GERMLINE

STAGE = {"PRECLINICAL": 0, "EARLY_PHASE_1": 1, "PHASE_1": 2, "PHASE_1_2": 3,
         "PHASE_2": 4, "PHASE_2_3": 5, "PHASE_3": 6, "APPROVAL": 7}
STAGE_NAME = {v: k for k, v in STAGE.items()}
ENTERED_CLINIC = STAGE["PHASE_1"]

_last_call = 0.0


def gql(query: str, variables: dict | None = None, retries: int = 3) -> dict:
    """One rate-limited GraphQL request, retried on transient failure."""
    global _last_call
    for attempt in range(retries):
        wait = MIN_INTERVAL - (time.time() - _last_call)
        if wait > 0:
            time.sleep(wait)
        _last_call = time.time()
        try:
            r = requests.post(API, json={"query": query, "variables": variables or {}},
                              timeout=60)
            if r.status_code in (429, 500, 502, 503, 504):
                time.sleep(2 ** attempt)
                continue
            r.raise_for_status()
            return r.json()
        except (requests.RequestException, ValueError):
            if attempt == retries - 1:
                raise
            time.sleep(2 ** attempt)
    raise RuntimeError("request failed after retries")


def alias(s: str) -> str:
    """GraphQL aliases must be valid names; identifiers contain colons and underscores."""
    return "x" + re.sub(r"[^0-9A-Za-z]", "_", s)


def load(path: Path, default):
    return json.loads(path.read_text()) if path.exists() else default


# --------------------------------------------------------------------------- fetch

def fetch_indications(cache: Path) -> dict:
    """Cancer indications with at least MIN_DRUG_ROWS drug records."""
    p = cache / "indications.json"
    if p.exists():
        return json.loads(p.read_text())
    desc = gql("query($id:String!){ disease(efoId:$id){ descendants } }",
               {"id": CANCER_AREA})["data"]["disease"]["descendants"]
    ids = sorted(set(desc))
    counts, names = {}, {}
    for i in range(0, len(ids), 25):
        chunk = ids[i:i + 25]
        q = "query{\n" + "\n".join(
            '%s: disease(efoId:"%s"){ id name drugAndClinicalCandidates{ count } }'
            % (alias(d), d) for d in chunk) + "\n}"
        data = gql(q).get("data") or {}
        for d in chunk:
            rec = data.get(alias(d))
            if rec:
                names[d] = rec["name"]
                counts[d] = (rec.get("drugAndClinicalCandidates") or {}).get("count") or 0
        print(f"  indication counts {min(i + 25, len(ids))}/{len(ids)}", end="\r")
    out = {"counts": counts, "names": names}
    p.write_text(json.dumps(out))
    print(f"\n  {sum(1 for c in counts.values() if c >= MIN_DRUG_ROWS)} indications in scope")
    return out


def _assoc_block(ds: str, index: int, size: int = 500) -> str:
    return ('associatedTargets(page:{index:%d,size:%d}, enableIndirect:false, '
            'datasources:[{id:"%s",weight:1.0,propagate:true,required:true}])'
            '{ count rows{ target{id approvedSymbol} datasourceScores{ id score } } }'
            % (index, size, ds))


def _rows(block: dict, ds: str) -> list:
    return [[x["target"]["id"], x["target"]["approvedSymbol"],
             round(next((s["score"] for s in x["datasourceScores"] if s["id"] == ds), 0.0), 6)]
            for x in (block.get("rows") or [])]


def fetch_evidence(scope: list[str], cache: Path) -> dict:
    """Per indication, the targets carrying each genetic datasource, direct evidence only."""
    p = cache / "evidence.json"
    ev = load(p, {})
    todo = [d for d in scope if d not in ev]
    for n, disease in enumerate(todo):
        rec = {}
        for group in (DATASOURCES[:6], DATASOURCES[6:]):
            q = 'query{ disease(efoId:"%s"){ %s } }' % (
                disease, " ".join("a%d: %s" % (k, _assoc_block(ds, 0))
                                  for k, ds in enumerate(group)))
            d = (gql(q).get("data") or {}).get("disease") or {}
            for k, ds in enumerate(group):
                block = d.get("a%d" % k) or {}
                count, rows = block.get("count") or 0, _rows(block, ds)
                page = 1
                while count > len(rows) and page < 20:   # paginate large datasources
                    more = gql('query{ disease(efoId:"%s"){ a0: %s } }'
                               % (disease, _assoc_block(ds, page)))
                    block2 = ((more.get("data") or {}).get("disease") or {}).get("a0") or {}
                    got = _rows(block2, ds)
                    if not got:
                        break
                    rows += got
                    page += 1
                rec[ds] = {"count": count, "rows": rows}
        ev[disease] = rec
        if (n + 1) % 25 == 0 or n + 1 == len(todo):
            p.write_text(json.dumps(ev))
            print(f"  evidence {n + 1}/{len(todo)}", end="\r")
    p.write_text(json.dumps(ev))
    print()
    return ev


def fetch_drugs(scope: list[str], cache: Path) -> tuple[dict, dict]:
    """Drug records per indication, and curated mechanism targets per drug."""
    p_ind, p_tgt = cache / "drugs_by_indication.json", cache / "drug_targets.json"
    by_ind = load(p_ind, {})
    todo = [d for d in scope if d not in by_ind]
    for i in range(0, len(todo), 5):
        chunk = todo[i:i + 5]
        q = "query{\n" + "\n".join(
            '%s: disease(efoId:"%s"){ drugAndClinicalCandidates{ count '
            'rows{ maxClinicalStage drug{ id } } } }' % (alias(d), d) for d in chunk) + "\n}"
        data = gql(q).get("data") or {}
        for d in chunk:
            block = (data.get(alias(d)) or {}).get("drugAndClinicalCandidates") or {}
            by_ind[d] = {"count": block.get("count") or 0,
                         "rows": [[x["drug"]["id"], x["maxClinicalStage"]]
                                  for x in (block.get("rows") or []) if x.get("drug")]}
        print(f"  drug records {min(i + 5, len(todo))}/{len(todo)}", end="\r")
    p_ind.write_text(json.dumps(by_ind))

    targets = load(p_tgt, {})
    drugs = sorted({c for v in by_ind.values() for c, _ in v["rows"]})
    todo = [c for c in drugs if c not in targets]
    for i in range(0, len(todo), 20):
        chunk = todo[i:i + 20]
        q = "query{\n" + "\n".join(
            '%s: drug(chemblId:"%s"){ id mechanismsOfAction{ rows{ targets{ id } } } }'
            % (alias(c), c) for c in chunk) + "\n}"
        data = gql(q).get("data") or {}
        for c in chunk:
            rec = data.get(alias(c))
            targets[c] = {"targets": sorted(
                {t["id"] for row in ((rec.get("mechanismsOfAction") or {}).get("rows") or [])
                 for t in (row.get("targets") or [])})} if rec else {"targets": []}
        print(f"  drug targets {min(i + 20, len(todo))}/{len(todo)}", end="\r")
    p_tgt.write_text(json.dumps(targets))
    print()
    return by_ind, targets


# ------------------------------------------------------------------------ analysis

def build_outcome(by_ind: dict, targets: dict, scope: set[str]) -> pd.DataFrame:
    """Highest clinical stage reached per (indication, target) pair."""
    best: dict[tuple[str, str], int] = {}
    for disease, v in by_ind.items():
        if disease not in scope:
            continue
        for chembl, stage_name in v["rows"]:
            stage = STAGE.get(stage_name)
            if stage is None:          # 'UNKNOWN' carries no position in the ladder
                continue
            for tid in targets.get(chembl, {}).get("targets", []):
                key = (disease, tid)
                if stage > best.get(key, -1):
                    best[key] = stage
    return pd.DataFrame([(d, t, s) for (d, t), s in best.items()],
                        columns=["disease_id", "target_id", "max_stage"])


def evidence_frame(ev: dict, scope: set[str]) -> pd.DataFrame:
    rows = [(d, tid, sym, ds, score)
            for d, per in ev.items() if d in scope
            for ds, block in per.items() for tid, sym, score in block["rows"]]
    return pd.DataFrame(rows, columns=["disease_id", "target_id", "symbol",
                                       "datasource", "score"])


def tag_pairs(ev_long: pd.DataFrame, outcome: pd.DataFrame, names: dict,
              threshold: float, drop_umbrella: bool = False) -> pd.DataFrame:
    d = ev_long[ev_long.score >= threshold]
    if drop_umbrella:
        d = d[~d.disease_id.isin(UMBRELLA)]
    d = d.copy()
    d["cls"] = np.where(d.datasource.isin(SOMATIC), "somatic",
                        np.where(d.datasource.isin(GERMLINE), "germline", "other"))
    g = (d[d.cls != "other"]
         .groupby(["disease_id", "target_id", "symbol"])
         .agg(cls=("cls", lambda s: set(s)),
              n_sources=("datasource", "nunique"),
              top_score=("score", "max"),
              datasources=("datasource", lambda s: ";".join(sorted(set(s)))))
         .reset_index())
    g["evidence_class"] = g["cls"].map(
        lambda s: "both" if {"somatic", "germline"} <= s
        else ("somatic" if "somatic" in s else "germline"))
    g = g.drop(columns="cls").merge(outcome, on=["disease_id", "target_id"], how="left")
    g["disease_name"] = g.disease_id.map(names)
    g["entered_clinic"] = g.max_stage >= ENTERED_CLINIC
    g["approved"] = g.max_stage == STAGE["APPROVAL"]
    g["reached_ph3"] = g.max_stage >= STAGE["PHASE_3"]
    g["max_stage_name"] = g.max_stage.map(STAGE_NAME)
    return g


def wilson(k: int, n: int, z: float = 1.96) -> tuple[float, float]:
    """Wilson score interval, which behaves at small n where the normal interval does not."""
    if n == 0:
        return (np.nan, np.nan)
    p = k / n
    denom = 1 + z ** 2 / n
    centre = (p + z ** 2 / (2 * n)) / denom
    half = z * np.sqrt(p * (1 - p) / n + z ** 2 / (4 * n ** 2)) / denom
    return (max(0.0, centre - half), min(1.0, centre + half))


def summarise(pairs: pd.DataFrame, label: str, threshold: float) -> tuple[pd.DataFrame, dict]:
    clinic = pairs[pairs.entered_clinic]
    recs = []
    for cls in ("somatic", "germline", "both"):
        every, sub = pairs[pairs.evidence_class == cls], clinic[clinic.evidence_class == cls]
        n, k, k3 = len(sub), int(sub.approved.sum()), int(sub.reached_ph3.sum())
        lo, hi = wilson(k, n)
        lo3, hi3 = wilson(k3, n)
        recs.append(dict(analysis=label, threshold=threshold, evidence_class=cls,
                         n_pairs=len(every), n_entered_clinic=n,
                         attempt_rate=(every.entered_clinic.mean() if len(every) else np.nan),
                         n_approved=k, approval_rate=(k / n if n else np.nan),
                         appr_lo=lo, appr_hi=hi, n_ph3=k3,
                         ph3_rate=(k3 / n if n else np.nan), ph3_lo=lo3, ph3_hi=hi3))
    table = np.array([[r["n_approved"], r["n_entered_clinic"] - r["n_approved"]] for r in recs])
    chi2, p, dof, _ = stats.chi2_contingency(table)
    som, germ, both = recs

    def fisher(a, b):
        return stats.fisher_exact([[a["n_approved"], a["n_entered_clinic"] - a["n_approved"]],
                                   [b["n_approved"], b["n_entered_clinic"] - b["n_approved"]]])[1]

    tests = dict(chi2=chi2, p=p, dof=dof, p_somatic_vs_germline=fisher(som, germ),
                 p_both_vs_somatic=fisher(both, som), p_both_vs_germline=fisher(both, germ))
    return pd.DataFrame(recs), tests


def figure(res: pd.DataFrame, path: Path) -> None:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    # Colours set explicitly here, so shades may differ slightly from the published PNG.
    colour = {"somatic": "#5F7D95", "germline": "#A87449", "both": "#1F6FB2"}
    marker = {"somatic": "o", "germline": "s", "both": "D"}
    classes = ["somatic", "germline", "both"]
    res = res.copy()
    res["label"] = res.analysis.str.split(":").str[0]

    plt.rcParams.update({"font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9,
                         "xtick.labelsize": 7, "ytick.labelsize": 7,
                         "axes.spines.top": False, "axes.spines.right": False,
                         "savefig.dpi": 400, "savefig.bbox": "tight"})
    fig, (axa, axb) = plt.subplots(1, 2, figsize=(6.7, 3.1), width_ratios=[1, 1.2])

    primary = res[res.label == "PRIMARY"].set_index("evidence_class").loc[classes]
    for i, cls in enumerate(classes):
        r = primary.loc[cls]
        axa.errorbar(i, r.approval_rate * 100,
                     yerr=[[(r.approval_rate - r.appr_lo) * 100],
                           [(r.appr_hi - r.approval_rate) * 100]],
                     fmt=marker[cls], ms=6.5, color=colour[cls], capsize=3, lw=1.4, zorder=3)
        axa.annotate(f"{r.approval_rate * 100:.0f}%", (i, r.appr_hi * 100),
                     textcoords="offset points", xytext=(0, 5), ha="center",
                     fontsize=8, color=colour[cls])
        axa.annotate(f"{int(r.n_approved)}/{int(r.n_entered_clinic)}", (i, r.appr_lo * 100),
                     textcoords="offset points", xytext=(0, -13), ha="center",
                     fontsize=7, color="#6B6B6B")
    axa.set_xticks(range(3))
    axa.set_xticklabels(["Somatic\nonly", "Germline\nonly", "Both"])
    axa.set_ylabel("Pairs reaching approval (%)")
    axa.set_title("Both kinds beat either alone", loc="left")
    axa.set_ylim(0, 52)
    axa.margins(x=0.22)

    order = ["PRIMARY", "SENSITIVITY A", "SENSITIVITY B"]
    pretty = {"PRIMARY": "Score ≥ 0.10\n(primary)", "SENSITIVITY A": "No score\nthreshold",
              "SENSITIVITY B": "Score ≥ 0.10,\nno umbrella"}
    xs = np.arange(3)
    offset = {"somatic": -0.17, "germline": 0.0, "both": 0.17}
    label_dy = {"somatic": -11, "germline": 8, "both": 1}
    for cls in classes:
        sub = res[res.evidence_class == cls].set_index("label").loc[order]
        axb.errorbar(xs + offset[cls], sub.approval_rate * 100,
                     yerr=[(sub.approval_rate - sub.appr_lo) * 100,
                           (sub.appr_hi - sub.approval_rate) * 100],
                     fmt=marker[cls], ms=5.5, color=colour[cls], capsize=3, lw=1.3, zorder=3)
        axb.annotate(cls.capitalize(), (xs[-1] + offset[cls], sub.approval_rate.iloc[-1] * 100),
                     textcoords="offset points", xytext=(8, label_dy[cls]), ha="left",
                     fontsize=8, color=colour[cls])
    axb.set_xticks(xs)
    axb.set_xticklabels([pretty[o] for o in order])
    axb.set_ylabel("Pairs reaching approval (%)")
    axb.set_title("Somatic against germline flips with the cutoff", loc="left")
    axb.set_ylim(0, 52)
    axb.set_xlim(-0.45, 2.78)
    for ax, letter in ((axa, "a"), (axb, "b")):
        ax.annotate(letter, xy=(-0.18, 1.02), xycoords="axes fraction",
                    fontweight="bold", fontsize=10)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def main() -> None:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--out", default="results", type=Path)
    ap.add_argument("--cache", default=".cache", type=Path)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    args.cache.mkdir(parents=True, exist_ok=True)

    meta = gql("query{ meta{ dataVersion{ year month } } }")["data"]["meta"]["dataVersion"]
    print(f"Open Targets data version {meta['year']}.{meta['month']}")

    print("fetching indications")
    ind = fetch_indications(args.cache)
    counts, names = ind["counts"], ind["names"]
    scope = sorted(d for d, c in counts.items() if c >= MIN_DRUG_ROWS)

    print(f"fetching evidence for {len(scope)} indications")
    ev = fetch_evidence(scope, args.cache)
    print("fetching drug records")
    by_ind, targets = fetch_drugs(scope, args.cache)

    scope_set = set(scope)
    outcome = build_outcome(by_ind, targets, scope_set)
    ev_long = evidence_frame(ev, scope_set)
    print(f"{len(ev_long):,} evidence records; {len(outcome):,} pairs with a staged drug")

    runs = [("PRIMARY: datasource score >= %.2f, all indications" % SCORE_THRESHOLD,
             SCORE_THRESHOLD, False),
            ("SENSITIVITY A: no score threshold", 0.0, False),
            ("SENSITIVITY B: score >= %.2f, umbrella terms excluded" % SCORE_THRESHOLD,
             SCORE_THRESHOLD, True)]
    frames, all_tests = [], {}
    for label, threshold, drop in runs:
        pairs = tag_pairs(ev_long, outcome, names, threshold, drop)
        res, tests = summarise(pairs, label, threshold)
        frames.append(res)
        all_tests[label.split(":")[0]] = tests
        print(f"\n{label}")
        print(res[["evidence_class", "n_entered_clinic", "n_approved",
                   "approval_rate"]].to_string(index=False))
        print(f"  chi2={tests['chi2']:.1f} p={tests['p']:.2e}; "
              f"both vs somatic p={tests['p_both_vs_somatic']:.2e}")
        if threshold == SCORE_THRESHOLD and not drop:
            pairs.to_csv(args.out / "pairs_tagged.csv", index=False)

    combined = pd.concat(frames)
    combined.to_csv(args.out / "success_by_class.csv", index=False)
    (args.out / "tests.json").write_text(json.dumps(all_tests, indent=1))
    figure(combined, args.out / "success_by_class.png")
    print(f"\nwrote {args.out}/pairs_tagged.csv, success_by_class.csv, "
          f"success_by_class.png, tests.json")


if __name__ == "__main__":
    main()
