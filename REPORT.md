# Somatic versus germline genetic evidence and oncology drug success

Open Targets Platform release 26.09, queried 12 December 2026. Data released under CC0.

## Question

Open Targets rests on the finding that genetically supported targets succeed more often in the
clinic. The paper that established it restricted its analysis to germline evidence. Oncology,
where somatic evidence is arguably the dominant form of genetic support, was therefore never
compared on the same footing. This asks whether somatic and germline evidence are redundant or
additive for oncology drug success.

## What was done

Indications were taken as the descendants of the `cancer or benign tumor` therapeutic area
(`MONDO_0045024`), keeping the 400 terms with at least ten drug records.
Rooting instead at `cancer` (`MONDO_0004992`) omits melanoma and most haematological
malignancies, because they are not descendants of that term; this was caught by a positive
control and corrected.

For each indication, target associations were pulled per genetic datasource, direct evidence
only, giving 184,133 evidence records. Each target-indication pair was
tagged from its datasources:

- **Somatic**: `cancer_gene_census`, `intogen`, `eva_somatic`, `cancer_biomarkers`
- **Germline**: `gwas_credible_sets`, `eva`, `gene_burden`, `genomics_england`, `clingen`,
  `orphanet`, `gene2phenotype`, `uniprot_variants`
- **Excluded from tagging**: `europepmc`, `clinical_precedence`, `crispr`, `impc`, `reactome`,
  `uniprot_literature`, as non-genetic. Excluding `clinical_precedence` matters: it is drug
  evidence, so including it would make the outcome predict itself.

Clinical outcome came from the 4,295 drugs recorded against these indications, of
which 1,920 (45%) carry at
least one curated mechanism target. Each drug's per-indication highest stage was joined to its
mechanism targets and reduced to one highest stage per target-indication pair.

Relative success is approvals among pairs that reached phase 1 or beyond, which separates
"did it work" from "was it ever tried".

## Result

![Approval rate by evidence class](success_by_class.png)

Approval rate by evidence class among target-indication pairs that entered the clinic, with
Wilson 95% intervals. Panel a is the primary analysis; panel b repeats it without the ClinVar
score cutoff and without the `neoplasm` and `cancer` umbrella terms.

### Primary: datasource score at or above 0.10, 400 indications

| Evidence class | Pairs with evidence | Entered clinic | Attempt rate | Approved | Approval rate | 95% CI | Reached phase 3+ |
|---|---|---|---|---|---|---|---|
| Somatic | 50,375 | 2,643 | 5.2% | 203 | **7.7%** | 6.7 to 8.8 | 22.1% |
| Germline | 12,270 | 206 | 1.7% | 42 | **20.4%** | 15.5 to 26.4 | 39.8% |
| Both | 1,003 | 154 | 15.4% | 55 | **35.7%** | 28.6 to 43.5 | 48.1% |

Chi-square across the three classes, approval as outcome: chi2 = 153.8,
dof = 2, p = 4.05e-34.
Fisher exact: somatic against germline p = 3.53e-08;
both against somatic p = 5.26e-21; both against germline p = 1.72e-03.

**The two kinds of evidence are additive, not redundant.** Pairs carrying both reach approval at
35.7%, against 7.7% for somatic
alone and 20.4% for germline alone. The gap over each single
class is significant, and it holds in every sensitivity analysis below.

Targets with both kinds of evidence are also far more likely to be drugged at all: an attempt
rate of 15.4% against 5.2%
(somatic) and 1.7% (germline).

### Sensitivity A: no score threshold

| Evidence class | Pairs with evidence | Entered clinic | Attempt rate | Approved | Approval rate | 95% CI | Reached phase 3+ |
|---|---|---|---|---|---|---|---|
| Somatic | 47,011 | 2,376 | 5.1% | 186 | **7.8%** | 6.8 to 9.0 | 21.5% |
| Germline | 107,438 | 1,876 | 1.7% | 107 | **5.7%** | 4.7 to 6.8 | 24.4% |
| Both | 4,378 | 422 | 9.6% | 72 | **17.1%** | 13.8 to 20.9 | 35.1% |

Chi-square chi2 = 61.7, p = 3.93e-14; both against somatic
p = 2.46e-08.

### Sensitivity B: score at or above 0.10, umbrella terms removed

| Evidence class | Pairs with evidence | Entered clinic | Attempt rate | Approved | Approval rate | 95% CI | Reached phase 3+ |
|---|---|---|---|---|---|---|---|
| Somatic | 50,087 | 2,595 | 5.2% | 177 | **6.8%** | 5.9 to 7.9 | 21.3% |
| Germline | 11,868 | 175 | 1.5% | 20 | **11.4%** | 7.5 to 17.0 | 33.7% |
| Both | 913 | 126 | 13.8% | 35 | **27.8%** | 20.7 to 36.2 | 41.3% |

Chi-square chi2 = 74.6, p = 6.42e-17; both against somatic
p = 3.86e-12.

## What is robust and what is not

**Robust.** Pairs with both somatic and germline support outperform either class alone, in all
three analyses, at p = 5e-21, 2e-08, and
4e-12 against somatic. If this holds under the confound controls, the
practical reading is that Open Targets should weight somatic and germline evidence separately
rather than pooling them into one genetic-evidence bucket, because their combination carries
information neither carries alone.

**Not robust.** Whether somatic or germline evidence is the better single predictor depends
entirely on the ClinVar score cutoff. 99.1% of `eva` (ClinVar) records carry a datasource
score that rounds to zero, and ClinVar is by far the largest germline source. With the cutoff,
germline leads somatic (20.4% against
7.7%); without it, somatic leads
(7.8% against 5.7%). No
claim about which single class predicts better survives this, and the report makes none.

## Positive controls

| Target | Indication | Class assigned | Highest stage | Verdict |
|---|---|---|---|---|
| BRAF | melanoma | both | APPROVAL | pass |
| ERBB2 | breast carcinoma | somatic | APPROVAL | pass |
| EGFR | non-small cell lung carcinoma | both | APPROVAL | pass |
| ABL1 | acute lymphoblastic leukemia | somatic | APPROVAL | pass |
| JAK2 | acquired polycythemia vera | both | APPROVAL | pass |

All five land in the expected class at approval. BRAF in melanoma was the control that caught
the ontology error described above: before the fix it returned phase 3, because vemurafenib's
approvals sit on `melanoma` and `metastatic melanoma`, neither of which is a descendant of
`cancer`.

PARP1 in ovarian cancer returns no pair, correctly: PARP1 is a drug target but not a
genetically associated cancer gene, and BRCA1 and BRCA2 are the genetic evidence, not the
target. That was a mis-specified control on my part, not a data failure.

## Limitations

1. **The ClinVar cutoff decides the somatic against germline ordering**, as above. This is the
   single most important open choice in the analysis.
2. **Only 45% of cancer drugs have a curated
   mechanism target.** Cytotoxic chemotherapy, radiopharmaceuticals, and many biologics drop out
   of a target-indication framing entirely. The analysis describes targeted therapy.
3. **Approval here is Open Targets' flag**, which counts any country's approval and retains
   withdrawn drugs. It is softer than FDA approval, and no temporal information attaches to it.
4. **Attempt rates differ sharply by class**, so the classes are not comparable populations.
   Targets with both kinds of evidence are three times more likely to be drugged at all, which
   is consistent with research attention driving both evidence breadth and drug attempts.
   This is the confound most likely to explain the headline, and it is not controlled here.
5. **No confound controls or temporal validation.** Publication count, target age, and a
   pre-2016 against post-2016 split were deliberately deferred.
6. `cancer_biomarkers` is partly derived from clinical observation, so the somatic class is not
   wholly independent of clinical outcome. Removing it is a cheap robustness check not yet run.

## Next

The confound controls are the thing that decides whether this is publishable. In order: a
publication-count control from Europe PMC evidence counts, a target-age control, then temporal
validation using evidence available before 2016 against approvals after it. Until those are
run, the additivity result is an association, not a claim about evidence value.

## Files

- `pairs_tagged.csv`: 63,648 target-indication pairs with datasource list, evidence
  class, and highest clinical stage.
- `success_by_class.csv`: the three analyses, with counts, rates, and Wilson intervals.
- `success_by_class.png`: the figure above.
