/*
===============================================================================
HRR V25 — eICU-CRD: laboratory-free severity (non-laboratory APACHE IVa inputs)
PostgreSQL 12+ | Navicat | export the LAST result grid as CSV (UTF-8)

Purpose: answer the over-adjustment critique. APACHE IVa's acute physiology
score contains glucose, albumin, BUN, creatinine, sodium, WBC, haematocrit,
bilirubin and blood gases, which overlap with the audited markers. This query
exports ONLY the non-laboratory APACHE day-1 inputs (apacheApsVar), plus the
items needed to rebuild OASIS (Johnson 2013) in eICU, so the same lab-free
score can be used in MIMIC-IV (mimiciv_derived.oasis) and eICU-CRD.

One row per ICU stay (same superset cohort as eICU_S1). Link to the V22.1
export with: icu_stay_id = patientunitstayid.

apacheApsVar holds APACHE's single "worst" day-1 value per variable; -1 means
missing and is returned as NULL here. Laboratory columns of apacheApsVar
(wbc, sodium, ph, hematocrit, creatinine, albumin, pao2, pco2, bun, glucose,
bilirubin, fio2) are deliberately NOT exported.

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
    AND EXISTS (SELECT 1 FROM pg_class c WHERE c.relnamespace=n.oid AND c.relname='apacheapsvar')
  ORDER BY CASE WHEN n.nspname='eicu_crd' THEN 0 WHEN n.nspname='public' THEN 1 ELSE 2 END, n.nspname
  LIMIT 1;
  IF s IS NULL THEN RAISE EXCEPTION 'eICU patient/apacheapsvar tables not found'; END IF;
  PERFORM set_config('search_path', format('%I, pg_temp, public', s), false);
  RAISE NOTICE 'eICU schema: %', s;
END
$preflight$;

DROP TABLE IF EXISTS pg_temp.v25_cohort;

/* 1. Superset cohort: adult stays with a stroke/hemorrhage code or string (as eICU_S1). */
CREATE TEMP TABLE v25_cohort ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT p.patientunitstayid
FROM patient p
JOIN diagnosis d ON d.patientunitstayid = p.patientunitstayid
WHERE (CASE WHEN btrim(coalesce(p.age,'')) LIKE '>%' THEN 90
            ELSE NULLIF(regexp_replace(coalesce(p.age,''),'[^0-9]','','g'),'')::int END) >= 18
  AND (
        coalesce(d.icd9code,'') ~* '(43[0-4]|I6[0-3])'
     OR lower(coalesce(d.diagnosisstring,'')) ~ '(stroke|hemorrhag|haemorrhag|hematoma|subarachnoid|intracerebral|cerebral infarct)'
  );
CREATE UNIQUE INDEX ON v25_cohort(patientunitstayid);
ANALYZE v25_cohort;

/* 2. Non-laboratory APACHE day-1 inputs, APACHE admission items, pre-ICU stay. */
WITH aps AS (
  SELECT DISTINCT ON (a.patientunitstayid)
    a.patientunitstayid,
    NULLIF(NULLIF(to_jsonb(a)->>'intubated',''),'-1')::numeric       AS aps_intubated,
    NULLIF(NULLIF(to_jsonb(a)->>'vent',''),'-1')::numeric            AS aps_vent,
    NULLIF(NULLIF(to_jsonb(a)->>'dialysis',''),'-1')::numeric        AS aps_dialysis,
    NULLIF(NULLIF(to_jsonb(a)->>'eyes',''),'-1')::numeric            AS aps_gcs_eyes,
    NULLIF(NULLIF(to_jsonb(a)->>'motor',''),'-1')::numeric           AS aps_gcs_motor,
    NULLIF(NULLIF(to_jsonb(a)->>'verbal',''),'-1')::numeric          AS aps_gcs_verbal,
    NULLIF(NULLIF(to_jsonb(a)->>'meds',''),'-1')::numeric            AS aps_gcs_unable_meds,
    NULLIF(NULLIF(to_jsonb(a)->>'urine',''),'-1')::numeric           AS aps_urine_ml_24h,
    NULLIF(NULLIF(to_jsonb(a)->>'temperature',''),'-1')::numeric     AS aps_temperature_c,
    NULLIF(NULLIF(to_jsonb(a)->>'respiratoryrate',''),'-1')::numeric AS aps_resp_rate,
    NULLIF(NULLIF(to_jsonb(a)->>'heartrate',''),'-1')::numeric       AS aps_heart_rate,
    NULLIF(NULLIF(to_jsonb(a)->>'meanbp',''),'-1')::numeric          AS aps_mean_bp
  FROM apacheapsvar a
  JOIN v25_cohort c ON c.patientunitstayid = a.patientunitstayid
  ORDER BY a.patientunitstayid, a.apacheapsvarid
),
pred AS (
  SELECT DISTINCT ON (v.patientunitstayid)
    v.patientunitstayid,
    NULLIF(NULLIF(to_jsonb(v)->>'electivesurgery',''),'-1')::numeric AS apv_elective_surgery,
    NULLIF(NULLIF(to_jsonb(v)->>'oobventday1',''),'-1')::numeric     AS apv_vent_day1,
    NULLIF(NULLIF(to_jsonb(v)->>'oobintubday1',''),'-1')::numeric    AS apv_intub_day1,
    to_jsonb(v)->>'admitdiagnosis'                                  AS apv_admit_diagnosis
  FROM apachepredvar v
  JOIN v25_cohort c ON c.patientunitstayid = v.patientunitstayid
  ORDER BY v.patientunitstayid, v.apachepredvarid
)
SELECT
  c.patientunitstayid                         AS icu_stay_id,
  -p.hospitaladmitoffset                      AS preicu_los_minutes,   /* minutes from hospital to unit admission */
  p.unitadmitsource,
  aps.aps_intubated, aps.aps_vent, aps.aps_dialysis,
  aps.aps_gcs_eyes, aps.aps_gcs_motor, aps.aps_gcs_verbal, aps.aps_gcs_unable_meds,
  aps.aps_urine_ml_24h, aps.aps_temperature_c, aps.aps_resp_rate, aps.aps_heart_rate, aps.aps_mean_bp,
  pred.apv_elective_surgery, pred.apv_vent_day1, pred.apv_intub_day1, pred.apv_admit_diagnosis,
  (aps.patientunitstayid IS NOT NULL)::int    AS apacheapsvar_available_flag
FROM v25_cohort c
JOIN patient p   ON p.patientunitstayid = c.patientunitstayid
LEFT JOIN aps    ON aps.patientunitstayid = c.patientunitstayid
LEFT JOIN pred   ON pred.patientunitstayid = c.patientunitstayid
ORDER BY c.patientunitstayid;
