/*
===============================================================================
HRR V22.2 supplement S1 — MIMIC-IV: severity scores, ICU level and procedures
PostgreSQL 12+ | Navicat | export the LAST result grid as CSV (UTF-8)

Purpose (Clinical Epidemiology revision):
  1. Established ICU severity scores from mimiciv_derived (SAPS-II, OASIS,
     APS-III) for severity adjustment and benchmarking (initial-review
     comment 2). Your V22.1 export shows mimiciv_derived.first_day_gcs and
     first_day_sofa exist, so these concept tables should exist too; any that
     are missing are returned as NULL with a source label.
  2. ICU level of the first care unit. In V22.1, 999 of 3,460 A1 patients
     (28.9%) started in Neuro Intermediate / Neuro Stepdown, with 3.2%
     in-hospital mortality. eICU-CRD contains ICU units only, so an ICU-level
     flag is needed for a comparable "critically ill" cohort.
  3. Neurosurgical, aneurysm and reperfusion procedures (procedures_icd).
     The code lists below are a starting point and need clinical review.

Link to the V22.1 export with: icu_stay_id = stay_id.
===============================================================================
*/

SET work_mem = '256MB';
SET statement_timeout = 0;

DROP TABLE IF EXISTS pg_temp.ms1_cohort;
DROP TABLE IF EXISTS pg_temp.ms1_scores;
DROP TABLE IF EXISTS pg_temp.ms1_proc;

/* 1. Superset cohort: adult ICU stays whose admission carries a stroke code. */
CREATE TEMP TABLE ms1_cohort ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT i.subject_id, i.hadm_id, i.stay_id, i.intime, i.first_careunit, i.last_careunit,
       a.admission_type, a.admission_location, a.admittime
FROM mimiciv_icu.icustays i
JOIN mimiciv_hosp.admissions a ON a.hadm_id = i.hadm_id
JOIN mimiciv_hosp.diagnoses_icd d ON d.hadm_id = i.hadm_id
WHERE (d.icd_version = 9  AND upper(replace(btrim(d.icd_code),'.','')) ~ '^(430|431|432|433|434)')
   OR (d.icd_version = 10 AND upper(replace(btrim(d.icd_code),'.','')) ~ '^I6[0-3]');
CREATE UNIQUE INDEX ON ms1_cohort(stay_id);
ANALYZE ms1_cohort;

/* 2. Severity scores from mimiciv_derived when present. */
CREATE TEMP TABLE ms1_scores (
  stay_id bigint PRIMARY KEY,
  sapsii numeric, sapsii_prob numeric,
  oasis numeric, oasis_prob numeric,
  apsiii numeric, apsiii_prob numeric,
  score_source text
) ON COMMIT PRESERVE ROWS;
INSERT INTO ms1_scores(stay_id) SELECT stay_id FROM ms1_cohort;

DO $scores$
BEGIN
  IF to_regclass('mimiciv_derived.sapsii') IS NOT NULL THEN
    EXECUTE $q$
      UPDATE ms1_scores s SET
        sapsii      = NULLIF(to_jsonb(x)->>'sapsii','')::numeric,
        sapsii_prob = NULLIF(to_jsonb(x)->>'sapsii_prob','')::numeric,
        score_source = concat_ws(';', s.score_source, 'sapsii')
      FROM mimiciv_derived.sapsii x WHERE (to_jsonb(x)->>'stay_id')::bigint = s.stay_id
    $q$;
  END IF;
  IF to_regclass('mimiciv_derived.oasis') IS NOT NULL THEN
    EXECUTE $q$
      UPDATE ms1_scores s SET
        oasis      = NULLIF(to_jsonb(x)->>'oasis','')::numeric,
        oasis_prob = NULLIF(to_jsonb(x)->>'oasis_prob','')::numeric,
        score_source = concat_ws(';', s.score_source, 'oasis')
      FROM mimiciv_derived.oasis x WHERE (to_jsonb(x)->>'stay_id')::bigint = s.stay_id
    $q$;
  END IF;
  IF to_regclass('mimiciv_derived.apsiii') IS NOT NULL THEN
    EXECUTE $q$
      UPDATE ms1_scores s SET
        apsiii      = NULLIF(to_jsonb(x)->>'apsiii','')::numeric,
        apsiii_prob = NULLIF(to_jsonb(x)->>'apsiii_prob','')::numeric,
        score_source = concat_ws(';', s.score_source, 'apsiii')
      FROM mimiciv_derived.apsiii x WHERE (to_jsonb(x)->>'stay_id')::bigint = s.stay_id
    $q$;
  END IF;
END
$scores$;
UPDATE ms1_scores SET score_source = coalesce(score_source, 'derived_tables_missing_or_no_row');

/* 3. Procedures during the index hospital admission (chartdate is a date). */
CREATE TEMP TABLE ms1_proc ON COMMIT PRESERVE ROWS AS
WITH p AS (
  SELECT c.stay_id, c.intime, pr.chartdate, pr.icd_version,
         upper(replace(btrim(pr.icd_code),'.','')) AS code
  FROM ms1_cohort c
  JOIN mimiciv_hosp.procedures_icd pr ON pr.hadm_id = c.hadm_id
)
SELECT
  stay_id,
  max(CASE WHEN (icd_version=9  AND code IN ('0124','0125','0131','0139'))
             OR (icd_version=10 AND code ~ '^00C') THEN 1 ELSE 0 END)::int AS proc_craniotomy_evacuation,
  max(CASE WHEN (icd_version=9  AND code IN ('022','0221'))
             OR (icd_version=10 AND code ~ '^0096') THEN 1 ELSE 0 END)::int AS proc_evd,
  max(CASE WHEN (icd_version=9  AND code = '0110')
             OR (icd_version=10 AND code ~ '^00H[06]') THEN 1 ELSE 0 END)::int AS proc_icp_monitor,
  max(CASE WHEN (icd_version=9  AND code IN ('3951','3952','3972','3979'))
             OR (icd_version=10 AND code ~ '^03[LV]') THEN 1 ELSE 0 END)::int AS proc_aneurysm,
  max(CASE WHEN (icd_version=9  AND code IN ('3974','9910'))
             OR (icd_version=10 AND (code ~ '^03C' OR code = '3E03317')) THEN 1 ELSE 0 END)::int AS proc_reperfusion,
  max(CASE WHEN ((icd_version=9  AND code IN ('0124','0125','0131','0139','022','0221'))
             OR  (icd_version=10 AND (code ~ '^00C' OR code ~ '^0096')))
            AND chartdate <= (intime + interval '1 day')::date THEN 1 ELSE 0 END)::int AS proc_neurosurg_by_icu_day1
FROM p
GROUP BY stay_id;
CREATE UNIQUE INDEX ON ms1_proc(stay_id);

/* 4. Final export. */
SELECT
  c.stay_id AS icu_stay_id,
  c.hadm_id AS hospital_admission_id,
  c.first_careunit,
  CASE WHEN c.first_careunit ~* '(intermediate|stepdown|step down|neurology|pacu)' THEN 0 ELSE 1 END::int AS icu_level_first_unit_flag,
  CASE WHEN c.first_careunit ~* 'neuro' AND c.first_careunit !~* '(intermediate|stepdown|step down)' THEN 1 ELSE 0 END::int AS neuro_icu_first_unit_flag,
  c.last_careunit,
  c.admission_type,
  c.admission_location,
  s.sapsii, s.sapsii_prob, s.oasis, s.oasis_prob, s.apsiii, s.apsiii_prob, s.score_source,
  coalesce(p.proc_craniotomy_evacuation,0) AS proc_craniotomy_evacuation,
  coalesce(p.proc_evd,0)                   AS proc_evd,
  coalesce(p.proc_icp_monitor,0)           AS proc_icp_monitor,
  coalesce(p.proc_aneurysm,0)              AS proc_aneurysm,
  coalesce(p.proc_reperfusion,0)           AS proc_reperfusion,
  coalesce(p.proc_neurosurg_by_icu_day1,0) AS proc_neurosurg_by_icu_day1
FROM ms1_cohort c
LEFT JOIN ms1_scores s ON s.stay_id = c.stay_id
LEFT JOIN ms1_proc   p ON p.stay_id = c.stay_id
ORDER BY c.subject_id, c.stay_id;
