/*
===============================================================================
HRR V23 — MIMIC-IV laboratory panel for the multi-biomarker replication audit
PostgreSQL 12+ | Navicat | export the LAST result grid as CSV (UTF-8)

One row per ICU stay (superset: adult ICU stays whose admission carries a
stroke code). Link to the V22.1 export with: icu_stay_id = stay_id.

For each analyte two values are exported:
  <lab>_6h      value closest to ICU admission within -6 h to +6 h (primary,
                same window as the HRR baseline pair)
  <lab>_24h     value closest to ICU admission within -24 h to +24 h
                (coverage sensitivity)
  <lab>_6h_off  offset of the primary value from ICU admission, minutes
Triglycerides are rarely measured near ICU admission, so the first value of the
hospital admission is exported instead (tg_first, tg_first_off).

Only admission-matched labs are used (hadm_id = the stay's hadm_id), as in V22.1.
Plausibility limits are applied per analyte; values outside are dropped.
Do not open the export in Excel before analysis.
===============================================================================
*/

SET work_mem = '256MB';
SET statement_timeout = 0;

DROP TABLE IF EXISTS pg_temp.v23m_cohort;
DROP TABLE IF EXISTS pg_temp.v23m_items;
DROP TABLE IF EXISTS pg_temp.v23m_rows;
DROP TABLE IF EXISTS pg_temp.v23m_tg;

/* 1. Superset cohort, as in MIMIC_S1. */
CREATE TEMP TABLE v23m_cohort ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT i.subject_id, i.hadm_id, i.stay_id, i.intime
FROM mimiciv_icu.icustays i
JOIN mimiciv_hosp.diagnoses_icd d ON d.hadm_id = i.hadm_id
WHERE (d.icd_version = 9  AND upper(replace(btrim(d.icd_code),'.','')) ~ '^(430|431|432|433|434)')
   OR (d.icd_version = 10 AND upper(replace(btrim(d.icd_code),'.','')) ~ '^I6[0-3]');
CREATE UNIQUE INDEX ON v23m_cohort(stay_id);
CREATE INDEX ON v23m_cohort(hadm_id);
ANALYZE v23m_cohort;

/* 2. Analyte map: itemid -> analyte name and plausible range. */
CREATE TEMP TABLE v23m_items (itemid int PRIMARY KEY, lab text, lo double precision, hi double precision) ON COMMIT PRESERVE ROWS;
INSERT INTO v23m_items VALUES
 (51301,'wbc',0.1,500),(51300,'wbc',0.1,500),
 (51256,'neut_pct',0,100),(51244,'lymph_pct',0,100),(51254,'mono_pct',0,100),
 (52075,'neut_abs',0,200),(51133,'lymph_abs',0,200),
 (51265,'platelet',1,2000),
 (51222,'hgb',1,25),(51277,'rdw',5,40),
 (50931,'glucose',10,2000),(50809,'glucose',10,2000),
 (50862,'albumin',0.5,7),
 (51006,'bun',1,300),(50912,'creatinine',0.1,30),
 (50983,'sodium',90,200),(50824,'sodium',90,200),
 (50971,'potassium',1,12),(50822,'potassium',1,12),
 (50902,'chloride',50,160),(50806,'chloride',50,160),
 (50882,'bicarbonate',2,60),(50868,'anion_gap',-10,60),
 (50893,'calcium',2,20),(50960,'magnesium',0.2,10),(50970,'phosphate',0.2,20),
 (50813,'lactate',0.1,30),
 (51237,'inr',0.5,20),(50885,'bilirubin',0.05,80);

/* 3. Admission-matched lab rows within -24 h to +24 h of ICU admission. */
CREATE TEMP TABLE v23m_rows ON COMMIT PRESERVE ROWS AS
SELECT c.stay_id, it.lab, le.valuenum::double precision AS v,
       round(extract(epoch FROM (le.charttime - c.intime))/60.0)::int AS off_min,
       le.labevent_id
FROM v23m_cohort c
JOIN mimiciv_hosp.labevents le
  ON le.subject_id = c.subject_id AND le.hadm_id = c.hadm_id
 AND le.charttime BETWEEN c.intime - interval '24 hours' AND c.intime + interval '24 hours'
JOIN v23m_items it ON it.itemid = le.itemid
WHERE le.valuenum IS NOT NULL AND le.valuenum BETWEEN it.lo AND it.hi;
CREATE INDEX ON v23m_rows(stay_id, lab);
ANALYZE v23m_rows;

/* 4. First triglyceride of the hospital admission. */
CREATE TEMP TABLE v23m_tg ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (c.stay_id) c.stay_id, le.valuenum::double precision AS tg_first,
       round(extract(epoch FROM (le.charttime - c.intime))/60.0)::int AS tg_first_off
FROM v23m_cohort c
JOIN mimiciv_hosp.labevents le ON le.subject_id = c.subject_id AND le.hadm_id = c.hadm_id
WHERE le.itemid = 51000 AND le.valuenum BETWEEN 5 AND 10000
ORDER BY c.stay_id, le.charttime, le.labevent_id;

/* 5. Closest value per stay and analyte in each window, then pivot. */
WITH r6 AS (
  SELECT DISTINCT ON (stay_id, lab) stay_id, lab, v, off_min
  FROM v23m_rows WHERE off_min BETWEEN -360 AND 360
  ORDER BY stay_id, lab, abs(off_min), CASE WHEN off_min >= 0 THEN 0 ELSE 1 END, labevent_id
), r24 AS (
  SELECT DISTINCT ON (stay_id, lab) stay_id, lab, v, off_min
  FROM v23m_rows
  ORDER BY stay_id, lab, abs(off_min), CASE WHEN off_min >= 0 THEN 0 ELSE 1 END, labevent_id
), w6 AS (
  SELECT stay_id,
    max(v) FILTER (WHERE lab='wbc') AS wbc_6h,             max(off_min) FILTER (WHERE lab='wbc') AS wbc_6h_off,
    max(v) FILTER (WHERE lab='neut_pct') AS neut_pct_6h,   max(off_min) FILTER (WHERE lab='neut_pct') AS neut_pct_6h_off,
    max(v) FILTER (WHERE lab='lymph_pct') AS lymph_pct_6h, max(off_min) FILTER (WHERE lab='lymph_pct') AS lymph_pct_6h_off,
    max(v) FILTER (WHERE lab='mono_pct') AS mono_pct_6h,
    max(v) FILTER (WHERE lab='neut_abs') AS neut_abs_6h,   max(v) FILTER (WHERE lab='lymph_abs') AS lymph_abs_6h,
    max(v) FILTER (WHERE lab='platelet') AS platelet_6h,   max(off_min) FILTER (WHERE lab='platelet') AS platelet_6h_off,
    max(v) FILTER (WHERE lab='hgb') AS hgb_6h,             max(v) FILTER (WHERE lab='rdw') AS rdw_6h,
    max(v) FILTER (WHERE lab='glucose') AS glucose_6h,     max(off_min) FILTER (WHERE lab='glucose') AS glucose_6h_off,
    max(v) FILTER (WHERE lab='albumin') AS albumin_6h,     max(off_min) FILTER (WHERE lab='albumin') AS albumin_6h_off,
    max(v) FILTER (WHERE lab='bun') AS bun_6h,             max(v) FILTER (WHERE lab='creatinine') AS creatinine_6h,
    max(off_min) FILTER (WHERE lab='bun') AS bun_6h_off,
    max(v) FILTER (WHERE lab='sodium') AS sodium_6h,       max(v) FILTER (WHERE lab='potassium') AS potassium_6h,
    max(v) FILTER (WHERE lab='chloride') AS chloride_6h,   max(v) FILTER (WHERE lab='bicarbonate') AS bicarbonate_6h,
    max(v) FILTER (WHERE lab='anion_gap') AS anion_gap_6h, max(off_min) FILTER (WHERE lab='anion_gap') AS anion_gap_6h_off,
    max(v) FILTER (WHERE lab='calcium') AS calcium_6h,     max(v) FILTER (WHERE lab='magnesium') AS magnesium_6h,
    max(v) FILTER (WHERE lab='phosphate') AS phosphate_6h,
    max(v) FILTER (WHERE lab='lactate') AS lactate_6h,     max(off_min) FILTER (WHERE lab='lactate') AS lactate_6h_off,
    max(v) FILTER (WHERE lab='inr') AS inr_6h,             max(v) FILTER (WHERE lab='bilirubin') AS bilirubin_6h
  FROM r6 GROUP BY stay_id
), w24 AS (
  SELECT stay_id,
    max(v) FILTER (WHERE lab='wbc') AS wbc_24h, max(v) FILTER (WHERE lab='neut_pct') AS neut_pct_24h,
    max(v) FILTER (WHERE lab='lymph_pct') AS lymph_pct_24h, max(v) FILTER (WHERE lab='platelet') AS platelet_24h,
    max(v) FILTER (WHERE lab='glucose') AS glucose_24h, max(v) FILTER (WHERE lab='albumin') AS albumin_24h,
    max(v) FILTER (WHERE lab='bun') AS bun_24h, max(v) FILTER (WHERE lab='creatinine') AS creatinine_24h,
    max(v) FILTER (WHERE lab='sodium') AS sodium_24h, max(v) FILTER (WHERE lab='chloride') AS chloride_24h,
    max(v) FILTER (WHERE lab='bicarbonate') AS bicarbonate_24h, max(v) FILTER (WHERE lab='anion_gap') AS anion_gap_24h,
    max(v) FILTER (WHERE lab='calcium') AS calcium_24h, max(v) FILTER (WHERE lab='lactate') AS lactate_24h
  FROM r24 GROUP BY stay_id
)
SELECT c.stay_id AS icu_stay_id, c.hadm_id AS hospital_admission_id,
       w6.*, w24.*, t.tg_first, t.tg_first_off
FROM v23m_cohort c
LEFT JOIN w6  ON w6.stay_id  = c.stay_id
LEFT JOIN w24 ON w24.stay_id = c.stay_id
LEFT JOIN v23m_tg t ON t.stay_id = c.stay_id
ORDER BY c.stay_id;
