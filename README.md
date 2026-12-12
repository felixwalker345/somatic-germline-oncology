# Somatic and germline genetic evidence in oncology drug success

An independent analysis of whether somatic and germline genetic evidence are redundant or
additive as predictors of oncology drug success, using the Open Targets Platform.

**Status: preliminary. Confound controls are pending and the headline should not be cited yet.**

## The question

The Open Targets Platform rests on the finding that genetically supported drug targets succeed
more often in the clinic. The work that established this restricted its analysis to germline
evidence. Oncology, where somatic evidence is arguably the dominant form of genetic support,
was therefore never compared on the same footing.

This asks a narrow version of that question: among target-indication pairs that entered the
clinic, does the kind of genetic evidence behind the pair relate to how far the drug got, and
are the two kinds redundant or additive?

## Method in brief

- **Indications**: descendants of the `cancer or benign tumor` therapeutic area
  (`MONDO_0045024`), keeping terms with at least ten drug records. Rooting at `cancer`
  (`MONDO_0004992`) instead omits melanoma and most haematological malignancies, since they are
  not descendants of that term.
- **Evidence**: target-disease associations pulled per genetic datasource, direct evidence only.
  Each target-indication pair is tagged `somatic`, `germline`, or `both`.
- **Outcome**: each drug's per-indication highest clinical stage, joined to its curated
  mechanism targets, reduced to one highest stage per target-indication pair.
- **Measure**: approvals among pairs that reached phase 1 or beyond, which separates "did it
  work" from "was it ever tried".

Datasources counted as somatic: `cancer_gene_census`, `intogen`, `eva_somatic`,
`cancer_biomarkers`. As germline: `gwas_credible_sets`, `eva`, `gene_burden`,
`genomics_england`, `clingen`, `orphanet`, `gene2phenotype`, `uniprot_variants`.
`clinical_precedence` is excluded from tagging because it is drug evidence, and including it
would let the outcome predict itself.

`REPORT.md` holds the full method, the three analyses, the positive controls, and the
limitations.

## What is and is not established

Pairs carrying both somatic and germline support reach approval more often than pairs carrying
either alone, and this holds across every sensitivity analysis run so far.

Which single class predicts better is **not** established. It depends entirely on a score
cutoff applied to ClinVar, which supplies most of the germline evidence and most of whose
records carry a datasource score of effectively zero. The two cutoffs give opposite orderings.

The confound most likely to explain the headline is research attention: targets with both kinds
of evidence are roughly three times more likely to be drugged at all. Publication-count and
target-age controls and a temporal split are the next step, and until they are run this is an
association rather than a claim about the value of evidence.

## Reproducing

```
pip install -r requirements.txt
python analysis/fetch_and_analyse.py --out results/
```

The fetch is roughly 1,500 requests against the public Open Targets GraphQL API, rate limited,
and takes about fifteen minutes. Intermediate pulls are cached so the run can be resumed.

## Files

| Path | What it is |
|---|---|
| `REPORT.md` | Full write-up: method, results, controls, limitations |
| `analysis/fetch_and_analyse.py` | Standalone pipeline, fetch through to figure |
| `results/pairs_tagged.csv` | Every target-indication pair with datasources, class, and highest stage |
| `results/success_by_class.csv` | Counts, rates, and Wilson intervals for the three analyses |
| `results/success_by_class.png` | Approval rate by evidence class |

## Provenance and licence

Data from the Open Targets Platform, release 26.09, queried 12 December 2026. Open Targets
releases its data under CC0. Code here is MIT. The analysis grew out of a remote research
placement at Open Targets in July 2026 but is independent of it and was carried out in
December 2026.
