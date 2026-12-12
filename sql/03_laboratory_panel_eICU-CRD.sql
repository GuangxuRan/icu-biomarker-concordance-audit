/*
===============================================================================
HRR V23 — eICU-CRD laboratory panel for the multi-biomarker replication audit
PostgreSQL 12+ | Navicat | export the LAST result grid as CSV (UTF-8)

One row per ICU stay (superset: adult stays with a stroke/hemorrhage code or
string, as in eICU_S1). Link to the V22.1 export with:
icu_stay_id = patientunitstayid.

Same structure as MIMIC_V23_lab_panel.sql:
  <lab>_6h, <lab>_6h_off   closest value to unit admission within -360..+360 min
  <lab>_24h                closest value within -1440..+1440 min
  tg_first, tg_first_off   first triglyceride recorded for the stay
Neutrophil and lymphocyte percentages come from '-polys' and '-lymphs'
(eICU does not release absolute counts consistently); NLR = polys / lymphs.
Glucose is the laboratory value ('glucose'); bedside glucose is exported
separately and is not used in the primary analysis.
Do not open the export in Excel before analysis.
===============================================================================
*/

SET work_mem = '256MB';
SET statement_timeout = 0;

DO $preflight$
DECLARE s text;
BEGIN
  SELECT n.nspname INTO s
  FROM pg_namespace n
  WHERE EXISTS (SELECT 1 FROM pg_class c WHERE c.relnamespace=n.oid AND c.relname='patient')
    AND EXISTS (SELECT 1 FROM pg_class c WHERE c.relnamespace=n.oid AND c.relname='lab')
  ORDER BY CASE WHEN n.nspname='eicu_crd' THEN 0 WHEN n.nspname='public' THEN 1 ELSE 2 END, n.nspname
  LIMIT 1;
  IF s IS NULL THEN RAISE EXCEPTION 'eICU patient/lab tables not found'; END IF;
  PERFORM set_config('search_path', format('%I, pg_temp, public', s), false);
END
$preflight$;

DROP TABLE IF EXISTS pg_temp.v23e_cohort;
DROP TABLE IF EXISTS pg_temp.v23e_map;
DROP TABLE IF EXISTS pg_temp.v23e_rows;
DROP TABLE IF EXISTS pg_temp.v23e_tg;

/* 1. Superset cohort, as in eICU_S1. */
CREATE TEMP TABLE v23e_cohort ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT p.patientunitstayid
FROM patient p
JOIN diagnosis d ON d.patientunitstayid = p.patientunitstayid
WHERE (CASE WHEN btrim(coalesce(p.age,'')) LIKE '>%' THEN 90
            ELSE NULLIF(regexp_replace(coalesce(p.age,''),'[^0-9]','','g'),'')::int END) >= 18
  AND (coalesce(d.icd9code,'') ~* '(43[0-4]|I6[0-3])'
       OR lower(coalesce(d.diagnosisstring,'')) ~ '(stroke|hemorrhag|haemorrhag|hematoma|subarachnoid|intracerebral|cerebral infarct)');
CREATE UNIQUE INDEX ON v23e_cohort(patientunitstayid);
ANALYZE v23e_cohort;

/* 2. Lab name map with plausible ranges (eICU units: g/dL, mg/dL, mEq/L, K/mcL, %). */
CREATE TEMP TABLE v23e_map (labname text PRIMARY KEY, lab text, lo double precision, hi double precision) ON COMMIT PRESERVE ROWS;
INSERT INTO v23e_map VALUES
 ('wbc x 1000','wbc',0.1,500),('-polys','neut_pct',0,100),('-lymphs','lymph_pct',0,100),('-monos','mono_pct',0,100),
 ('platelets x 1000','platelet',1,2000),('hgb','hgb',1,25),('rdw','rdw',5,40),
 ('glucose','glucose',10,2000),('bedside glucose','glucose_bedside',10,2000),
 ('albumin','albumin',0.5,7),('bun','bun',1,300),('creatinine','creatinine',0.1,30),
 ('sodium','sodium',90,200),('potassium','potassium',1,12),('chloride','chloride',50,160),
 ('bicarbonate','bicarbonate',2,60),('anion gap','anion_gap',-10,60),
 ('calcium','calcium',2,20),('magnesium','magnesium',0.2,10),('phosphate','phosphate',0.2,20),
 ('lactate','lactate',0.1,30),('pt - inr','inr',0.5,20),('total bilirubin','bilirubin',0.05,80);

/* 3. Lab rows within -1440..+1440 min of unit admission. */
CREATE TEMP TABLE v23e_rows ON COMMIT PRESERVE ROWS AS
SELECT l.patientunitstayid, m.lab, l.labresult::double precision AS v,
       l.labresultoffset::int AS off_min, l.labid
FROM lab l
JOIN v23e_cohort c ON c.patientunitstayid = l.patientunitstayid
JOIN v23e_map m ON m.labname = lower(btrim(l.labname))
WHERE l.labresult IS NOT NULL
  AND l.labresultoffset BETWEEN -1440 AND 1440
  AND l.labresult BETWEEN m.lo AND m.hi;
CREATE INDEX ON v23e_rows(patientunitstayid, lab);
ANALYZE v23e_rows;

/* 4. First triglyceride of the stay. */
CREATE TEMP TABLE v23e_tg ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (l.patientunitstayid) l.patientunitstayid,
       l.labresult::double precision AS tg_first, l.labresultoffset::int AS tg_first_off
FROM lab l JOIN v23e_cohort c ON c.patientunitstayid = l.patientunitstayid
WHERE lower(btrim(l.labname)) = 'triglycerides' AND l.labresult BETWEEN 5 AND 10000
ORDER BY l.patientunitstayid, l.labresultoffset, l.labid;

/* 5. Closest value per stay and analyte in each window, then pivot. */
WITH r6 AS (
  SELECT DISTINCT ON (patientunitstayid, lab) patientunitstayid, lab, v, off_min
  FROM v23e_rows WHERE off_min BETWEEN -360 AND 360
  ORDER BY patientunitstayid, lab, abs(off_min), CASE WHEN off_min >= 0 THEN 0 ELSE 1 END, labid
), r24 AS (
  SELECT DISTINCT ON (patientunitstayid, lab) patientunitstayid, lab, v, off_min
  FROM v23e_rows
  ORDER BY patientunitstayid, lab, abs(off_min), CASE WHEN off_min >= 0 THEN 0 ELSE 1 END, labid
), w6 AS (
  SELECT patientunitstayid,
    max(v) FILTER (WHERE lab='wbc') AS wbc_6h,             max(off_min) FILTER (WHERE lab='wbc') AS wbc_6h_off,
    max(v) FILTER (WHERE lab='neut_pct') AS neut_pct_6h,   max(off_min) FILTER (WHERE lab='neut_pct') AS neut_pct_6h_off,
    max(v) FILTER (WHERE lab='lymph_pct') AS lymph_pct_6h, max(off_min) FILTER (WHERE lab='lymph_pct') AS lymph_pct_6h_off,
    max(v) FILTER (WHERE lab='mono_pct') AS mono_pct_6h,
    max(v) FILTER (WHERE lab='platelet') AS platelet_6h,   max(off_min) FILTER (WHERE lab='platelet') AS platelet_6h_off,
    max(v) FILTER (WHERE lab='hgb') AS hgb_6h,             max(v) FILTER (WHERE lab='rdw') AS rdw_6h,
    max(v) FILTER (WHERE lab='glucose') AS glucose_6h,     max(off_min) FILTER (WHERE lab='glucose') AS glucose_6h_off,
    max(v) FILTER (WHERE lab='glucose_bedside') AS glucose_bedside_6h,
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
  FROM r6 GROUP BY patientunitstayid
), w24 AS (
  SELECT patientunitstayid,
    max(v) FILTER (WHERE lab='wbc') AS wbc_24h, max(v) FILTER (WHERE lab='neut_pct') AS neut_pct_24h,
    max(v) FILTER (WHERE lab='lymph_pct') AS lymph_pct_24h, max(v) FILTER (WHERE lab='platelet') AS platelet_24h,
    max(v) FILTER (WHERE lab='glucose') AS glucose_24h, max(v) FILTER (WHERE lab='albumin') AS albumin_24h,
    max(v) FILTER (WHERE lab='bun') AS bun_24h, max(v) FILTER (WHERE lab='creatinine') AS creatinine_24h,
    max(v) FILTER (WHERE lab='sodium') AS sodium_24h, max(v) FILTER (WHERE lab='chloride') AS chloride_24h,
    max(v) FILTER (WHERE lab='bicarbonate') AS bicarbonate_24h, max(v) FILTER (WHERE lab='anion_gap') AS anion_gap_24h,
    max(v) FILTER (WHERE lab='calcium') AS calcium_24h, max(v) FILTER (WHERE lab='lactate') AS lactate_24h
  FROM r24 GROUP BY patientunitstayid
)
SELECT c.patientunitstayid AS icu_stay_id,
       w6.*, w24.*, t.tg_first, t.tg_first_off
FROM v23e_cohort c
LEFT JOIN w6  ON w6.patientunitstayid  = c.patientunitstayid
LEFT JOIN w24 ON w24.patientunitstayid = c.patientunitstayid
LEFT JOIN v23e_tg t ON t.patientunitstayid = c.patientunitstayid
ORDER BY c.patientunitstayid;
