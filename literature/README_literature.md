# Literature records behind Appendix A.1 and Table A.1

`ratio_title_records_78.csv` lists every record returned by the PubMed search
below on 8 December 2026, with bibliographic details from PubMed, the screening
decision and keyword coding of the title and abstract.

```
(MIMIC[tiab] OR eICU[tiab]) AND (stroke[tiab] OR "intracerebral hemorrhage"[tiab]
OR "subarachnoid hemorrhage"[tiab]) AND (mortality[tiab] OR prognos*[tiab]) AND ratio[ti]
```

78 records were retrieved. Two correction notices and five records outside scope
were removed, leaving 71 stroke ratio studies (`stroke_ratio_prognostic_study = yes`),
which are the studies counted in Table A.1.

## Columns

| Column | Content |
|---|---|
| `record_no` | Order of the record in the search result |
| `pmid`, `doi`, `pmcid` | Identifiers from PubMed (`pmcid` empty if not in PubMed Central) |
| `year`, `epub_date` | Publication year; electronic publication date |
| `first_author`, `n_authors` | First author (surname and initials); number of authors |
| `journal`, `volume`, `pages` | NLM journal abbreviation and citation details |
| `title` | Article title as indexed in PubMed |
| `record_type` | `research article` or `correction notice` |
| `stroke_ratio_prognostic_study` | `yes` if the record is a prognostic study of a laboratory ratio in patients with stroke using MIMIC or eICU-CRD |
| `exclusion_reason` | Why a record was removed (empty when included) |
| `article_type` | PubMed publication type |
| `ratio_family_title_rule` | Ratio families assigned by regular expressions on the title (a record can have several; empty when no rule matched) |
| `family_note` | Ratio named in titles that matched no family rule |
| `databases_named` | Databases named in title or abstract: MIMIC-III, MIMIC-IV, MIMIC (version not stated), eICU-CRD |
| `mimic_and_eicu_both` | `yes` if both MIMIC and eICU-CRD are named |
| `both_databases_in_abstract` | Original text match for "MIMIC" and "eICU" used in the first draft (kept for traceability; one record names a local emergency ICU "EICU") |
| `non_public_cohort_mentioned` | `yes` if the abstract mentions a hospital-based or local cohort in addition to the public databases |
| `stroke_type` | Stroke type named in the title, or in the abstract when the title names none |
| `severity_scores_named_in_abstract` | SOFA, APACHE, SAPS, OASIS or GCS named in the abstract |
| `mortality_horizons_in_abstract` | Mortality horizons named in the abstract |
| `validation_or_replication_wording` | `yes` if the abstract uses "validat*", "replicat*" or "external" |
| `abstract_available` | Whether PubMed holds an abstract |
| `pubmed_url`, `doi_url` | Links to the record |

All coding columns from `databases_named` onward are keyword matches on the
title and abstract, not full-text extraction; screening decisions
(`stroke_ratio_prognostic_study`, `exclusion_reason`) were checked by reading
the title and abstract.
