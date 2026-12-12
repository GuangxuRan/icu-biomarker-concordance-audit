/*
===============================================================================
HRR V22.1 — MIMIC-IV extraction for the prognostic + phenotype-transportability study
PostgreSQL 12+ | Navicat-compatible | patient-level final export

This is the final V22.1 extraction. It is a new extraction and is not a patch of the previous patient-level export.
Primary design:
  * first qualifying adult stroke ICU stay per subject, selected before labs;
  * paired Hb/RDW in ICU -6 h to +24 h; HRR = Hb(g/dL) / RDW(%);
  * two lab definitions are exported:
      - baseline pair: closest paired CBC to ICU admission within -6 to +6 h;
      - first-24-h pair: earliest post-admission pair; if none, latest pre-admission pair;
  * bicarbonate is descriptive only and never an eligibility gate;
  * hospital death is the primary prognosis endpoint;
  * strict pre-ICU, admission-window, and post-24-h pairs are all exported;
  * all phenotype flags and raw diagnosis codes are retained for definition scanning.

Important performance choices:
  * diagnosis flags are calculated before touching labevents;
  * labevents are restricted to the selected cohort, matching hadm_id only;
  * the old `(le.hadm_id = c.hadm_id OR le.hadm_id IS NULL)` condition is removed;
  * bicarbonate is extracted in one cohort-restricted pass, not repeated LATERAL scans;
  * no full-table UPDATE and no JSON scan over labevents are used.

Required source tables:
  mimiciv_icu.icustays
  mimiciv_hosp.admissions
  mimiciv_hosp.patients
  mimiciv_hosp.diagnoses_icd
  mimiciv_hosp.labevents
  mimiciv_hosp.d_labitems

Optional derived tables (the script still runs without them):
  mimiciv_derived.first_day_sofa
  mimiciv_derived.first_day_gcs

Primary ICD definitions:
  IS: ICD-9 433.x1/434.x1; ICD-10 I63.x except I63.6x (cerebral venous infarction)
  ICH: ICD-9 431; ICD-10 I61.x
  SAH: ICD-9 430; ICD-10 I60.x
  OTHER NICH: ICD-9 432.x; ICD-10 I62.x
  trauma: ICD-9 851–854; ICD-10 S06.x
  TIA: ICD-9 435.x; ICD-10 G45.x
  history/sequela: ICD-9 438.x/V12.54; ICD-10 I69.x/Z86.73

Run the script in the MIMIC database and export the LAST result grid.
===============================================================================
*/

SET work_mem = '256MB';
SET statement_timeout = 0;

DO $preflight$
DECLARE missing_tables text;
BEGIN
  SELECT string_agg(x.table_name, ', ' ORDER BY x.table_name)
    INTO missing_tables
  FROM (VALUES
    ('mimiciv_icu.icustays'),
    ('mimiciv_hosp.admissions'),
    ('mimiciv_hosp.patients'),
    ('mimiciv_hosp.diagnoses_icd'),
    ('mimiciv_hosp.labevents'),
    ('mimiciv_hosp.d_labitems')
  ) AS x(table_name)
  WHERE to_regclass(x.table_name) IS NULL;
  IF missing_tables IS NOT NULL THEN
    RAISE EXCEPTION 'Missing required MIMIC-IV tables: %', missing_tables;
  END IF;
END
$preflight$;

DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_final;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_cohort;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_dx_flags;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_dx;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_lab_rows;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_cbc_preicu;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_cbc_first24_post;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_cbc_pairs;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_cbc_first24;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_cbc_baseline;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_bicarb;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_severity;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_mimic_support;

/* -------------------------------------------------------------------------
1. Relevant diagnoses only. Normalization is performed once. The code list is
   deliberately broad enough for definition scans and comorbidity models.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_mimic_dx
ON COMMIT PRESERVE ROWS AS
WITH z AS (
  SELECT
    d.subject_id,
    d.hadm_id,
    d.seq_num,
    d.icd_version,
    d.icd_code,
    upper(regexp_replace(trim(d.icd_code), '[^A-Z0-9]', '', 'g')) AS code_norm
  FROM mimiciv_hosp.diagnoses_icd AS d
  WHERE d.hadm_id IS NOT NULL
    AND d.icd_version IN (9,10)
)
SELECT *
FROM z
WHERE
  (icd_version = 9 AND (
       code_norm ~ '^(433|434)[0-9]1$'
    OR code_norm IN ('430','431')
    OR code_norm ~ '^432'
    OR code_norm ~ '^435'
    OR code_norm ~ '^438'
    OR code_norm = 'V1254'
    OR code_norm ~ '^(851|852|853|854)'
    OR code_norm ~ '^80[0-4]'
    OR code_norm ~ '^85[0-4]'
    OR code_norm = '99702'
    OR code_norm = '325'
    OR code_norm ~ '^585'
    OR code_norm = '586'
    OR code_norm IN ('42731','42732')
    OR code_norm ~ '^250'
    OR code_norm ~ '^410'
    OR code_norm = '412'
    OR code_norm ~ '^40[1-5]'
    OR code_norm ~ '^272'
    OR code_norm ~ '^(490|491|492|496)'
    OR code_norm ~ '^428'
    OR code_norm ~ '^(14[0-9]|15[0-9]|16[0-9]|17[0-9]|18[0-9]|19[0-9]|20[0-8])'
  ))
  OR
  (icd_version = 10 AND (
       (code_norm ~ '^I63' AND code_norm !~ '^I636')
    OR code_norm ~ '^I60'
    OR code_norm ~ '^I61'
    OR code_norm ~ '^I62'
    OR code_norm ~ '^S06'
    OR code_norm ~ '^S0[0-9]'
    OR code_norm ~ '^G45'
    OR code_norm ~ '^I69'
    OR code_norm = 'Z8673'
    OR code_norm ~ '^I97'
    OR code_norm = 'G08'
    OR code_norm ~ '^N18'
    OR code_norm = 'N19'
    OR code_norm ~ '^I48'
    OR code_norm ~ '^E0[89]'
    OR code_norm ~ '^E1[0-3]'
    OR code_norm ~ '^I2[12]'
    OR code_norm = 'I252'
    OR code_norm ~ '^I1[0-6]'
    OR code_norm ~ '^E78'
    OR code_norm ~ '^J4[0-4]'
    OR code_norm ~ '^I50'
    OR code_norm ~ '^C[0-9]'
  ));

CREATE INDEX hrr_v22_1_mimic_dx_hadm_idx ON hrr_v22_1_mimic_dx(hadm_id);
CREATE INDEX hrr_v22_1_mimic_dx_code_idx ON hrr_v22_1_mimic_dx(code_norm);
ANALYZE hrr_v22_1_mimic_dx;

/* -------------------------------------------------------------------------
2. Admission-level phenotype, coding-composition, trauma and comorbidity flags.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_mimic_dx_flags
ON COMMIT PRESERVE ROWS AS
SELECT
  subject_id,
  hadm_id,
  max(CASE WHEN
        (icd_version=9 AND code_norm ~ '^(433|434)[0-9]1$')
        OR (icd_version=10 AND code_norm ~ '^I63' AND code_norm !~ '^I636')
      THEN 1 ELSE 0 END)::int AS is_flag,
  max(CASE WHEN (icd_version=9 AND code_norm='431')
             OR (icd_version=10 AND code_norm ~ '^I61')
      THEN 1 ELSE 0 END)::int AS ich_flag,
  max(CASE WHEN (icd_version=9 AND code_norm='430')
             OR (icd_version=10 AND code_norm ~ '^I60')
      THEN 1 ELSE 0 END)::int AS sah_flag,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^432')
             OR (icd_version=10 AND code_norm ~ '^I62')
      THEN 1 ELSE 0 END)::int AS other_nich_flag,
  max(CASE WHEN (icd_version=9 AND code_norm='4329')
             OR (icd_version=10 AND code_norm='I629')
      THEN 1 ELSE 0 END)::int AS other_unspecified_flag,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^432' AND code_norm<>'4329')
             OR (icd_version=10 AND code_norm ~ '^I62' AND code_norm<>'I629')
      THEN 1 ELSE 0 END)::int AS other_specified_flag,
  max(CASE WHEN icd_version=9 AND code_norm ~ '^(433|434)[0-9]1$' THEN 1 ELSE 0 END)::int AS icd9_is_flag,
  max(CASE WHEN icd_version=10 AND code_norm ~ '^I63' AND code_norm !~ '^I636' THEN 1 ELSE 0 END)::int AS icd10_is_flag,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^428') OR (icd_version=10 AND code_norm ~ '^I50') THEN 1 ELSE 0 END)::int AS heart_failure,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^(14[0-9]|15[0-9]|16[0-9]|17[0-9]|18[0-9]|19[0-9]|20[0-8])') OR (icd_version=10 AND code_norm ~ '^C[0-9]') THEN 1 ELSE 0 END)::int AS malignancy,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^(851|852|853|854)')
             OR (icd_version=10 AND code_norm ~ '^S06')
      THEN 1 ELSE 0 END)::int AS traumatic_hemorrhage_flag,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^(800|801|802|803|804|850|851|852|853|854)')
             OR (icd_version=10 AND code_norm ~ '^S0[0-9]')
      THEN 1 ELSE 0 END)::int AS any_head_trauma_flag,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^435')
             OR (icd_version=10 AND code_norm ~ '^G45')
      THEN 1 ELSE 0 END)::int AS tia_flag,
  max(CASE WHEN (icd_version=9 AND (code_norm ~ '^438' OR code_norm='V1254'))
             OR (icd_version=10 AND (code_norm ~ '^I69' OR code_norm='Z8673'))
      THEN 1 ELSE 0 END)::int AS history_sequela_flag,
  max(CASE WHEN (icd_version=9 AND code_norm='99702')
             OR (icd_version=10 AND code_norm ~ '^I97')
      THEN 1 ELSE 0 END)::int AS postprocedural_flag,
  max(CASE WHEN (icd_version=9 AND code_norm='325')
             OR (icd_version=10 AND code_norm='G08')
      THEN 1 ELSE 0 END)::int AS cerebral_venous_flag,
  max(CASE WHEN (icd_version=9 AND (code_norm ~ '^585' OR code_norm='586'))
             OR (icd_version=10 AND (code_norm ~ '^N18' OR code_norm='N19'))
      THEN 1 ELSE 0 END)::int AS ckd,
  max(CASE WHEN (icd_version=9 AND code_norm IN ('42731','42732'))
             OR (icd_version=10 AND code_norm ~ '^I48')
      THEN 1 ELSE 0 END)::int AS atrial_fibrillation,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^250')
             OR (icd_version=10 AND (code_norm ~ '^E0[89]' OR code_norm ~ '^E1[0-3]'))
      THEN 1 ELSE 0 END)::int AS diabetes,
  max(CASE WHEN (icd_version=9 AND (code_norm ~ '^410' OR code_norm='412'))
             OR (icd_version=10 AND code_norm ~ '^I2[12]')
             OR (icd_version=10 AND code_norm='I252')
      THEN 1 ELSE 0 END)::int AS myocardial_infarction,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^40[1-5]')
             OR (icd_version=10 AND code_norm ~ '^I1[0-6]')
      THEN 1 ELSE 0 END)::int AS hypertension,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^272')
             OR (icd_version=10 AND code_norm ~ '^E78')
      THEN 1 ELSE 0 END)::int AS hyperlipidemia,
  max(CASE WHEN (icd_version=9 AND code_norm ~ '^(490|491|492|496)')
             OR (icd_version=10 AND code_norm ~ '^J4[0-4]')
      THEN 1 ELSE 0 END)::int AS copd,
  count(*) FILTER (WHERE
       (icd_version=9 AND (code_norm ~ '^(433|434)[0-9]1$' OR code_norm IN ('430','431') OR code_norm ~ '^432'))
    OR (icd_version=10 AND ((code_norm ~ '^I63' AND code_norm !~ '^I636') OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62'))
  )::int AS stroke_code_rows,
  string_agg(DISTINCT icd_version::text||':'||icd_code, ';' ORDER BY icd_version::text||':'||icd_code)
    FILTER (WHERE
       (icd_version=9 AND (code_norm ~ '^(433|434)[0-9]1$' OR code_norm IN ('430','431') OR code_norm ~ '^432' OR code_norm ~ '^435' OR code_norm ~ '^438' OR code_norm='V1254' OR code_norm ~ '^(851|852|853|854)'))
    OR (icd_version=10 AND ((code_norm ~ '^I63' AND code_norm !~ '^I636') OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62' OR code_norm ~ '^S06' OR code_norm ~ '^G45' OR code_norm ~ '^I69' OR code_norm='Z8673'))
  ) AS stroke_code_list,
  min(seq_num) FILTER (WHERE
       (icd_version=9 AND (code_norm ~ '^(433|434)[0-9]1$' OR code_norm IN ('430','431') OR code_norm ~ '^432'))
    OR (icd_version=10 AND ((code_norm ~ '^I63' AND code_norm !~ '^I636') OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62'))
  )::int AS first_stroke_seq_num,
  max(CASE WHEN icd_version=9 AND code_norm ~ '^430' THEN 1 ELSE 0 END)::int AS icd9_sah_flag,
  max(CASE WHEN icd_version=9 AND code_norm ~ '^431' THEN 1 ELSE 0 END)::int AS icd9_ich_flag,
  max(CASE WHEN icd_version=9 AND code_norm ~ '^432' THEN 1 ELSE 0 END)::int AS icd9_other_nich_flag,
  max(CASE WHEN icd_version=10 AND code_norm ~ '^I60' THEN 1 ELSE 0 END)::int AS icd10_sah_flag,
  max(CASE WHEN icd_version=10 AND code_norm ~ '^I61' THEN 1 ELSE 0 END)::int AS icd10_ich_flag,
  max(CASE WHEN icd_version=10 AND code_norm ~ '^I62' THEN 1 ELSE 0 END)::int AS icd10_other_nich_flag
FROM hrr_v22_1_mimic_dx
GROUP BY subject_id, hadm_id;

CREATE UNIQUE INDEX hrr_v22_1_mimic_dx_flags_hadm_idx ON hrr_v22_1_mimic_dx_flags(hadm_id);
ANALYZE hrr_v22_1_mimic_dx_flags;

CREATE TEMP TABLE hrr_v22_1_mimic_index_dx
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (hadm_id)
  hadm_id,
  subject_id,
  icd_version AS index_diagnosis_icd_version,
  icd_code AS index_diagnosis_code,
  code_norm AS index_diagnosis_code_norm,
  seq_num AS index_diagnosis_seq_num
FROM hrr_v22_1_mimic_dx
WHERE
     (icd_version=9 AND (code_norm ~ '^(433|434)[0-9]1$' OR code_norm IN ('430','431') OR code_norm ~ '^432'))
  OR (icd_version=10 AND ((code_norm ~ '^I63' AND code_norm !~ '^I636') OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62'))
ORDER BY hadm_id, seq_num NULLS LAST, icd_version, code_norm;
CREATE UNIQUE INDEX hrr_v22_1_mimic_index_dx_hadm_idx ON hrr_v22_1_mimic_index_dx(hadm_id);

/* -------------------------------------------------------------------------
3. First qualifying adult ICU stay per subject, selected before laboratory data.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_mimic_cohort
ON COMMIT PRESERVE ROWS AS
WITH candidate AS (
  SELECT
    i.subject_id,
    i.hadm_id,
    i.stay_id,
    i.first_careunit,
    i.last_careunit,
    i.intime,
    i.outtime,
    i.los AS icu_los_days,
    a.admittime,
    a.dischtime,
    a.deathtime,
    a.hospital_expire_flag::int AS hospital_expire_flag,
    a.race AS race_raw,
    p.gender,
    CASE WHEN p.anchor_age >= 91 THEN 91::numeric
         ELSE (p.anchor_age + extract(year FROM i.intime)::int - p.anchor_year)::numeric END AS age,
    CASE WHEN p.anchor_age >= 91 THEN 1 ELSE 0 END::int AS age_topcoded_flag,
    f.is_flag,
    f.ich_flag,
    f.sah_flag,
    f.other_nich_flag,
    f.other_unspecified_flag,
    f.other_specified_flag,
    f.icd9_is_flag,
    f.icd10_is_flag,
    f.heart_failure,
    f.malignancy,
    f.traumatic_hemorrhage_flag,
    f.any_head_trauma_flag,
    f.tia_flag,
    f.history_sequela_flag,
    f.postprocedural_flag,
    f.cerebral_venous_flag,
    f.ckd,
    f.atrial_fibrillation,
    f.diabetes,
    f.myocardial_infarction,
    f.hypertension,
    f.hyperlipidemia,
    f.copd,
    f.stroke_code_rows,
    f.stroke_code_list,
    f.first_stroke_seq_num,
    f.icd9_sah_flag,
    f.icd9_ich_flag,
    f.icd9_other_nich_flag,
    f.icd10_sah_flag,
    f.icd10_ich_flag,
    f.icd10_other_nich_flag,
    x.index_diagnosis_icd_version,
    x.index_diagnosis_code,
    x.index_diagnosis_code_norm,
    x.index_diagnosis_seq_num,
    row_number() OVER (PARTITION BY i.subject_id ORDER BY i.intime, i.stay_id)::int AS patient_stay_rank,
    count(*) OVER (PARTITION BY i.subject_id)::int AS candidate_stays_per_subject
  FROM mimiciv_icu.icustays AS i
  JOIN mimiciv_hosp.admissions AS a
    ON a.subject_id=i.subject_id AND a.hadm_id=i.hadm_id
  JOIN mimiciv_hosp.patients AS p
    ON p.subject_id=i.subject_id
  JOIN hrr_v22_1_mimic_dx_flags AS f
    ON f.subject_id=i.subject_id AND f.hadm_id=i.hadm_id
  LEFT JOIN hrr_v22_1_mimic_index_dx AS x
    ON x.hadm_id=i.hadm_id
  WHERE (f.is_flag=1 OR f.ich_flag=1 OR f.sah_flag=1 OR f.other_nich_flag=1)
    AND (CASE WHEN p.anchor_age >= 91 THEN 91::numeric
              ELSE (p.anchor_age + extract(year FROM i.intime)::int - p.anchor_year)::numeric END) >= 18
), selected AS (
  SELECT * FROM candidate WHERE patient_stay_rank=1
)
SELECT
  s.*,
  CASE WHEN is_flag=1 AND (ich_flag=1 OR sah_flag=1 OR other_nich_flag=1) THEN 2
       WHEN is_flag=1 THEN 1
       WHEN ich_flag=1 OR sah_flag=1 OR other_nich_flag=1 THEN 0
       ELSE NULL END::int AS stroke_type,
  CASE WHEN is_flag=1 AND (ich_flag=1 OR sah_flag=1 OR other_nich_flag=1) THEN 'mixed_IS_NICH'
       WHEN is_flag=1 THEN 'IS'
       WHEN other_nich_flag=1 OR (ich_flag=1 AND sah_flag=1) THEN 'OTHER_OR_MIXED_NICH'
       WHEN ich_flag=1 THEN 'ICH'
       WHEN sah_flag=1 THEN 'SAH'
       ELSE 'UNCLASSIFIED' END::text AS stroke_subtype,
  CASE WHEN is_flag=1 AND (ich_flag=1 OR sah_flag=1 OR other_nich_flag=1) THEN 1 ELSE 0 END::int AS mixed_flag,
  CASE WHEN ich_flag=1 AND sah_flag=0 AND other_nich_flag=0 THEN 1 ELSE 0 END::int AS ich_only_flag,
  CASE WHEN sah_flag=1 AND ich_flag=0 AND other_nich_flag=0 THEN 1 ELSE 0 END::int AS sah_only_flag,
  CASE WHEN (ich_flag+sah_flag)=1 AND other_nich_flag=0 AND is_flag=0 THEN 1 ELSE 0 END::int AS strict_ich_sah_nich_flag,
  CASE WHEN gender='M' THEN 1 WHEN gender='F' THEN 0 ELSE NULL END::int AS male_sex,
  CASE WHEN upper(coalesce(race_raw,'')) LIKE 'WHITE%' THEN 1 ELSE 0 END::int AS white_race,
  CASE WHEN race_raw IS NULL OR upper(race_raw) LIKE '%UNKNOWN%' OR upper(race_raw) LIKE '%UNABLE%' OR upper(race_raw) LIKE '%DECLINED%' OR upper(race_raw)='OTHER' THEN 1 ELSE 0 END::int AS race_unknown,
  CASE WHEN is_flag=1 OR ich_flag=1 OR sah_flag=1 OR other_nich_flag=1 THEN 1 ELSE 0 END::int AS stroke_coded_flag,
  CASE WHEN (is_flag=1 OR ich_flag=1 OR sah_flag=1 OR other_nich_flag=1)
         AND traumatic_hemorrhage_flag=0
         AND NOT (is_flag=1 AND (ich_flag=1 OR sah_flag=1 OR other_nich_flag=1))
         AND tia_flag=0 AND history_sequela_flag=0
       THEN 1 ELSE 0 END::int AS primary_phenotype_eligible_flag
FROM selected AS s;

CREATE UNIQUE INDEX hrr_v22_1_mimic_cohort_stay_idx ON hrr_v22_1_mimic_cohort(stay_id);
CREATE INDEX hrr_v22_1_mimic_cohort_hadm_idx ON hrr_v22_1_mimic_cohort(hadm_id);
CREATE INDEX hrr_v22_1_mimic_cohort_subject_idx ON hrr_v22_1_mimic_cohort(subject_id);
ANALYZE hrr_v22_1_mimic_cohort;

/* -------------------------------------------------------------------------
4. One targeted labevents pass. Null-hadm_id rows are intentionally not joined:
   they are not reliably attributable to the selected hospital admission and
   the old OR condition caused a full-table/poor-index plan. A sensitivity flag
   is retained in the README; the primary extraction uses admission-matched labs.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_mimic_lab_rows
ON COMMIT PRESERVE ROWS AS
SELECT
  c.stay_id,
  c.subject_id,
  c.hadm_id,
  c.intime,
  le.labevent_id,
  le.specimen_id,
  le.itemid,
  le.charttime,
  le.storetime,
  le.valuenum::double precision AS lab_value,
  le.valueuom,
  dl.label,
  dl.fluid,
  dl.category,
  coalesce('S:'||le.specimen_id::text, 'T:'||le.charttime::text) AS pair_key
FROM hrr_v22_1_mimic_cohort AS c
JOIN mimiciv_hosp.labevents AS le
  ON le.subject_id=c.subject_id
 AND le.hadm_id=c.hadm_id
 AND le.itemid IN (51222,51277,50882,50803,50804)
 AND le.charttime BETWEEN c.intime - interval '6 hours' AND c.intime + interval '24 hours'
JOIN mimiciv_hosp.d_labitems AS dl ON dl.itemid=le.itemid
WHERE le.valuenum IS NOT NULL AND le.valuenum > 0;

CREATE INDEX hrr_v22_1_mimic_lab_rows_stay_idx ON hrr_v22_1_mimic_lab_rows(stay_id,itemid,charttime);
CREATE INDEX hrr_v22_1_mimic_lab_rows_pair_idx ON hrr_v22_1_mimic_lab_rows(stay_id,pair_key,itemid);
ANALYZE hrr_v22_1_mimic_lab_rows;

/* Keep one observation per stay/pair/analyte, then pivot to paired CBCs. */
CREATE TEMP TABLE hrr_v22_1_mimic_cbc_pairs
ON COMMIT PRESERVE ROWS AS
WITH ranked AS (
  SELECT
    l.*,
    row_number() OVER (
      PARTITION BY stay_id,pair_key,itemid
      ORDER BY charttime, storetime NULLS LAST, labevent_id
    ) AS rn
  FROM hrr_v22_1_mimic_lab_rows AS l
  WHERE itemid IN (51222,51277)
), p AS (
  SELECT
    stay_id, subject_id, hadm_id, intime, pair_key,
    max(specimen_id) AS specimen_id,
    max(lab_value) FILTER (WHERE itemid=51222) AS hb_g_dl,
    max(lab_value) FILTER (WHERE itemid=51277) AS rdw_pct,
    max(charttime) FILTER (WHERE itemid=51222) AS hb_charttime,
    max(charttime) FILTER (WHERE itemid=51277) AS rdw_charttime,
    max(labevent_id) FILTER (WHERE itemid=51222) AS hb_labevent_id,
    max(labevent_id) FILTER (WHERE itemid=51277) AS rdw_labevent_id,
    max(valueuom) FILTER (WHERE itemid=51222) AS hb_valueuom,
    max(valueuom) FILTER (WHERE itemid=51277) AS rdw_valueuom
  FROM ranked
  WHERE rn=1
  GROUP BY stay_id,subject_id,hadm_id,intime,pair_key
)
SELECT
  p.*,
  greatest(hb_charttime,rdw_charttime) AS cbc_charttime,
  round(extract(epoch FROM (hb_charttime-rdw_charttime))/60.0)::int AS hb_rdw_time_difference_minutes,
  CASE WHEN specimen_id IS NOT NULL THEN 'same_specimen_id' ELSE 'same_charttime_fallback' END::text AS cbc_pairing_method,
  CASE WHEN specimen_id IS NOT NULL THEN 1 ELSE 0 END::int AS same_specimen_verified_flag,
  (hb_g_dl/NULLIF(rdw_pct,0))::double precision AS hrr_raw,
  CASE WHEN hb_g_dl BETWEEN 3 AND 22 AND rdw_pct BETWEEN 10 AND 40
       THEN (hb_g_dl/NULLIF(rdw_pct,0))::double precision ELSE NULL END AS hrr,
  CASE WHEN hb_g_dl BETWEEN 3 AND 22 AND rdw_pct BETWEEN 10 AND 40 THEN 1 ELSE 0 END::int AS hrr_valid_flag
FROM p
WHERE hb_g_dl BETWEEN 1 AND 40 AND rdw_pct BETWEEN 5 AND 80;

CREATE INDEX hrr_v22_1_mimic_cbc_pairs_stay_idx ON hrr_v22_1_mimic_cbc_pairs(stay_id,cbc_charttime);
ANALYZE hrr_v22_1_mimic_cbc_pairs;

CREATE TEMP TABLE hrr_v22_1_mimic_cbc_first24
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (stay_id) *
FROM hrr_v22_1_mimic_cbc_pairs
ORDER BY stay_id,
  CASE WHEN cbc_charttime >= intime THEN 0 ELSE 1 END,
  CASE WHEN cbc_charttime >= intime THEN cbc_charttime END ASC NULLS LAST,
  CASE WHEN cbc_charttime < intime THEN cbc_charttime END DESC NULLS LAST,
  pair_key;
CREATE UNIQUE INDEX hrr_v22_1_mimic_cbc_first24_stay_idx ON hrr_v22_1_mimic_cbc_first24(stay_id);

CREATE TEMP TABLE hrr_v22_1_mimic_cbc_baseline
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (stay_id) *
FROM hrr_v22_1_mimic_cbc_pairs
WHERE cbc_charttime BETWEEN intime - interval '6 hours' AND intime + interval '6 hours'
ORDER BY stay_id,
  abs(extract(epoch FROM (cbc_charttime-intime))),
  CASE WHEN cbc_charttime >= intime THEN 0 ELSE 1 END,
  cbc_charttime,
  pair_key;
CREATE UNIQUE INDEX hrr_v22_1_mimic_cbc_baseline_stay_idx ON hrr_v22_1_mimic_cbc_baseline(stay_id);

CREATE TEMP TABLE hrr_v22_1_mimic_cbc_preicu
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (stay_id) *
FROM hrr_v22_1_mimic_cbc_pairs
WHERE cbc_charttime BETWEEN intime - interval '6 hours' AND intime
ORDER BY stay_id, abs(extract(epoch FROM (cbc_charttime-intime))), cbc_charttime DESC, pair_key;
CREATE UNIQUE INDEX hrr_v22_1_mimic_cbc_preicu_stay_idx ON hrr_v22_1_mimic_cbc_preicu(stay_id);

CREATE TEMP TABLE hrr_v22_1_mimic_cbc_first24_post
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (stay_id) *
FROM hrr_v22_1_mimic_cbc_pairs
WHERE cbc_charttime > intime AND cbc_charttime <= intime + interval '24 hours'
ORDER BY stay_id, cbc_charttime, pair_key;
CREATE UNIQUE INDEX hrr_v22_1_mimic_cbc_first24_post_stay_idx ON hrr_v22_1_mimic_cbc_first24_post(stay_id);

/* -------------------------------------------------------------------------
5. Bicarbonate and blood-gas proxies. Descriptive only; no eligibility gate.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_mimic_bicarb
ON COMMIT PRESERVE ROWS AS
WITH ranked AS (
  SELECT l.*,
    row_number() OVER (
      PARTITION BY stay_id,itemid
      ORDER BY abs(extract(epoch FROM (charttime-intime))),
               CASE WHEN charttime >= intime THEN 0 ELSE 1 END,
               charttime,labevent_id
    ) AS rn
  FROM hrr_v22_1_mimic_lab_rows AS l
  WHERE itemid IN (50882,50803,50804)
)
SELECT
  stay_id,
  max(lab_value) FILTER (WHERE itemid=50882 AND rn=1) AS serum_bicarbonate,
  max(charttime) FILTER (WHERE itemid=50882 AND rn=1) AS serum_bicarbonate_charttime,
  max(labevent_id) FILTER (WHERE itemid=50882 AND rn=1) AS serum_bicarbonate_labevent_id,
  max(lab_value) FILTER (WHERE itemid=50803 AND rn=1) AS bloodgas_hco3_proxy,
  max(charttime) FILTER (WHERE itemid=50803 AND rn=1) AS bloodgas_hco3_charttime,
  max(lab_value) FILTER (WHERE itemid=50804 AND rn=1) AS bloodgas_totalco2_proxy,
  max(charttime) FILTER (WHERE itemid=50804 AND rn=1) AS bloodgas_totalco2_charttime,
  max(CASE WHEN itemid IN (50882,50803,50804) AND rn=1 THEN 1 ELSE 0 END)::int AS any_bicarbonate_proxy_flag
FROM ranked
GROUP BY stay_id;
CREATE UNIQUE INDEX hrr_v22_1_mimic_bicarb_stay_idx ON hrr_v22_1_mimic_bicarb(stay_id);

/* -------------------------------------------------------------------------
6. Optional support-treatment flags. These are secondary covariates only.
   If the optional derived ventilation table or inputevents table is absent,
   the row remains available with an explicit source label.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_mimic_support (
  stay_id bigint PRIMARY KEY,
  mechanical_ventilation_flag integer NOT NULL DEFAULT 0,
  vasopressor_flag integer NOT NULL DEFAULT 0,
  support_source text
) ON COMMIT PRESERVE ROWS;
INSERT INTO hrr_v22_1_mimic_support(stay_id)
SELECT stay_id FROM hrr_v22_1_mimic_cohort;

DO $support$
BEGIN
  IF to_regclass('mimiciv_derived.ventilation') IS NOT NULL THEN
    BEGIN
      EXECUTE $q$
        UPDATE hrr_v22_1_mimic_support s
        SET mechanical_ventilation_flag=1,
            support_source=concat_ws(';',s.support_source,'mimiciv_derived.ventilation')
        FROM (
          SELECT c.stay_id
          FROM hrr_v22_1_mimic_cohort c
          JOIN mimiciv_derived.ventilation v ON v.stay_id=c.stay_id
          WHERE v.starttime < c.intime + interval '24 hours'
            AND coalesce(v.endtime,v.starttime) >= c.intime
            AND lower(coalesce(v.ventilation_status,'')) ~ '(invasive|mechanical|vent)'
          GROUP BY c.stay_id
        ) x
        WHERE x.stay_id=s.stay_id
      $q$;
    EXCEPTION WHEN undefined_column OR undefined_table THEN
      RAISE NOTICE 'Optional MIMIC ventilation table has no expected columns; leaving ventilation flag at 0';
    END;
  END IF;

  IF to_regclass('mimiciv_icu.inputevents') IS NOT NULL
     AND to_regclass('mimiciv_icu.d_items') IS NOT NULL THEN
    BEGIN
      EXECUTE $q$
        UPDATE hrr_v22_1_mimic_support s
        SET vasopressor_flag=1,
            support_source=concat_ws(';',s.support_source,'mimiciv_icu.inputevents')
        FROM (
          SELECT c.stay_id
          FROM hrr_v22_1_mimic_cohort c
          JOIN mimiciv_icu.inputevents ie ON ie.stay_id=c.stay_id
          JOIN mimiciv_icu.d_items di ON di.itemid=ie.itemid
          WHERE ie.starttime < c.intime + interval '24 hours'
            AND coalesce(ie.endtime,ie.starttime) >= c.intime
            AND lower(coalesce(di.label,'')) ~ '(norepinephrine|noradrenaline|epinephrine|adrenaline|dopamine|dobutamine|vasopressin|phenylephrine)'
          GROUP BY c.stay_id
        ) x
        WHERE x.stay_id=s.stay_id
      $q$;
    EXCEPTION WHEN undefined_column OR undefined_table THEN
      RAISE NOTICE 'Optional MIMIC inputevents/d_items has no expected columns; leaving vasopressor flag at 0';
    END;
  END IF;
END
$support$;
UPDATE hrr_v22_1_mimic_support
SET support_source=coalesce(support_source,'not_available_or_no_record');

/* -------------------------------------------------------------------------
7. Optional first-day severity tables. The JSON access allows different derived
   table column names without making the core extraction fail.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_mimic_severity (
  stay_id bigint PRIMARY KEY,
  sofa_score numeric,
  gcs_total numeric,
  sofa_source text,
  gcs_source text
) ON COMMIT PRESERVE ROWS;

DO $severity$
BEGIN
  IF to_regclass('mimiciv_derived.first_day_sofa') IS NOT NULL THEN
    EXECUTE $q$
      INSERT INTO hrr_v22_1_mimic_severity(stay_id,sofa_score,sofa_source)
      SELECT c.stay_id,
             coalesce(nullif(to_jsonb(s)->>'sofa','')::numeric,
                      nullif(to_jsonb(s)->>'sofa_score','')::numeric,
                      nullif(to_jsonb(s)->>'sofa_24hours','')::numeric),
             'mimiciv_derived.first_day_sofa'
      FROM hrr_v22_1_mimic_cohort c
      JOIN mimiciv_derived.first_day_sofa s ON s.stay_id=c.stay_id
    $q$;
  END IF;
  IF to_regclass('mimiciv_derived.first_day_gcs') IS NOT NULL THEN
    EXECUTE $q$
      INSERT INTO hrr_v22_1_mimic_severity(stay_id,gcs_total,gcs_source)
      SELECT c.stay_id,
             coalesce(nullif(to_jsonb(g)->>'gcs_min','')::numeric,
                      nullif(to_jsonb(g)->>'gcs','')::numeric,
                      nullif(to_jsonb(g)->>'gcs_total','')::numeric),
             'mimiciv_derived.first_day_gcs'
      FROM hrr_v22_1_mimic_cohort c
      JOIN mimiciv_derived.first_day_gcs g ON g.stay_id=c.stay_id
      ON CONFLICT (stay_id) DO UPDATE SET gcs_total=EXCLUDED.gcs_total,gcs_source=EXCLUDED.gcs_source
    $q$;
  END IF;
END
$severity$;

/* -------------------------------------------------------------------------
7. Final patient-level data set. All outcome clocks are measured from ICU intime.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_mimic_final
ON COMMIT PRESERVE ROWS AS
WITH base AS (
  SELECT
    'MIMIC-IV'::text AS database,
    'mimiciv_hosp/mimiciv_icu'::text AS source_schema,
    c.subject_id AS patient_id,
    c.hadm_id AS hospital_admission_id,
    c.stay_id AS icu_stay_id,
    'MIMIC-IV_single_center'::text AS hospital_id,
    c.candidate_stays_per_subject,
    c.patient_stay_rank,
    c.intime AS icu_intime,
    c.outtime AS icu_outtime,
    c.admittime,
    c.dischtime,
    c.deathtime,
    c.icu_los_days,
    round(extract(epoch FROM (c.dischtime-c.admittime))/86400.0,3) AS hospital_los_days,
    extract(epoch FROM (c.outtime-c.intime))/3600.0 AS icu_los_hours,
    c.first_careunit,
    c.last_careunit,
    extract(isodow FROM c.intime)::int AS icu_admit_isodow,
    CASE WHEN extract(isodow FROM c.intime) IN (6,7) THEN 1 ELSE 0 END::int AS weekend_admission_flag,
    extract(year FROM c.intime)::int AS icu_admit_year,
    c.age,
    c.age_topcoded_flag,
    c.gender AS recorded_gender,
    c.male_sex,
    c.race_raw,
    c.white_race,
    c.race_unknown,

    c.stroke_type,
    c.stroke_subtype,
    c.is_flag AS acute_is_flag,
    c.ich_flag,
    c.sah_flag,
    c.other_nich_flag,
    c.other_unspecified_flag,
    c.other_specified_flag,
    CASE WHEN c.other_nich_flag=1 AND c.is_flag=0 AND c.ich_flag=0 AND c.sah_flag=0 AND c.other_unspecified_flag=1 AND c.other_specified_flag=0 THEN 1 ELSE 0 END::int AS other_unspecified_only_flag,
    CASE WHEN c.other_nich_flag=1 AND c.is_flag=0 AND c.ich_flag=0 AND c.sah_flag=0 AND c.other_specified_flag=1 THEN 1 ELSE 0 END::int AS other_specified_only_flag,
    CASE WHEN c.is_flag=1 AND c.ich_flag=0 AND c.sah_flag=0 AND c.other_nich_flag=0 THEN 'IS'
         WHEN c.is_flag=0 AND c.ich_flag=1 AND c.sah_flag=0 AND c.other_nich_flag=0 THEN 'ICH'
         WHEN c.is_flag=0 AND c.ich_flag=0 AND c.sah_flag=1 AND c.other_nich_flag=0 THEN 'SAH'
         WHEN c.is_flag=0 AND c.ich_flag=0 AND c.sah_flag=0 AND c.other_nich_flag=1 THEN 'OTHER_H'
         WHEN c.is_flag=0 AND (c.ich_flag+c.sah_flag+c.other_nich_flag)>1 THEN 'MIXED_NICH'
         WHEN c.is_flag=1 AND (c.ich_flag+c.sah_flag+c.other_nich_flag)>0 THEN 'MIXED_IS_NICH'
         ELSE 'UNCLASSIFIED' END::text AS stroke_subtype_detailed,
    CASE WHEN c.is_flag=1 AND c.ich_flag=0 AND c.sah_flag=0 AND c.other_nich_flag=0 THEN 1 ELSE 0 END::int AS c4_is_only_flag,
    CASE WHEN c.is_flag=0 AND (c.ich_flag+c.sah_flag+c.other_nich_flag)>0 THEN 1 ELSE 0 END::int AS c3_broad_nich_flag,
    CASE WHEN c.is_flag=1 OR (c.is_flag=0 AND (c.ich_flag+c.sah_flag+c.other_nich_flag)>0) THEN 1 ELSE 0 END::int AS c5_is_broad_nich_flag,
    CASE WHEN (c.is_flag=1 OR (c.is_flag=0 AND (c.ich_flag+c.sah_flag)>0)) AND c.other_nich_flag=0 THEN 1 ELSE 0 END::int AS c6_is_ich_sah_flag,
    CASE WHEN c.is_flag=0 AND (c.ich_flag+c.sah_flag+c.other_nich_flag)>0 AND NOT (c.other_unspecified_flag=1 AND c.other_specified_flag=0) THEN 1 ELSE 0 END::int AS c7_specific_nich_flag,
    c.ich_only_flag,
    c.sah_only_flag,
    c.strict_ich_sah_nich_flag,
    c.mixed_flag,
    c.traumatic_hemorrhage_flag,
    c.any_head_trauma_flag,
    c.tia_flag,
    c.history_sequela_flag,
    c.postprocedural_flag,
    c.cerebral_venous_flag,
    c.stroke_code_rows,
    c.stroke_code_list,
    c.index_diagnosis_icd_version,
    c.index_diagnosis_code,
    c.index_diagnosis_code_norm,
    c.index_diagnosis_seq_num,
    c.icd9_sah_flag,
    c.icd9_ich_flag,
    c.icd9_other_nich_flag,
    c.icd10_sah_flag,
    c.icd10_ich_flag,
    c.icd10_other_nich_flag,

    c.ckd,
    c.atrial_fibrillation,
    c.diabetes,
    c.myocardial_infarction,
    c.hypertension,
    c.hyperlipidemia,
    c.copd,
    c.heart_failure,
    c.malignancy,
    c.icd9_is_flag,
    c.icd10_is_flag,
    CASE WHEN c.icd9_is_flag=1 OR c.icd9_ich_flag=1 OR c.icd9_sah_flag=1 OR c.icd9_other_nich_flag=1 THEN 1 ELSE 0 END::int AS icd9_stroke_flag,
    CASE WHEN c.icd10_is_flag=1 OR c.icd10_ich_flag=1 OR c.icd10_sah_flag=1 OR c.icd10_other_nich_flag=1 THEN 1 ELSE 0 END::int AS icd10_stroke_flag,

    'Hb(g/dL)/RDW(%)'::text AS hrr_definition,
    b.hb_g_dl AS baseline_hemoglobin_g_dl,
    b.rdw_pct AS baseline_rdw_pct,
    b.hrr_raw AS baseline_hrr_raw,
    b.hrr AS baseline_hrr,
    b.hrr_valid_flag AS baseline_hrr_valid_flag,
    b.cbc_charttime AS baseline_cbc_charttime,
    round(extract(epoch FROM (b.cbc_charttime-c.intime))/60.0)::int AS baseline_cbc_offset_minutes,
    b.hb_rdw_time_difference_minutes AS baseline_hb_rdw_time_difference_minutes,
    b.cbc_pairing_method AS baseline_cbc_pairing_method,
    b.same_specimen_verified_flag AS baseline_same_specimen_verified_flag,
    b.hb_labevent_id AS baseline_hb_labevent_id,
    b.rdw_labevent_id AS baseline_rdw_labevent_id,
    pi.hb_g_dl AS preicu_hemoglobin_g_dl,
    pi.rdw_pct AS preicu_rdw_pct,
    pi.hrr_raw AS preicu_hrr_raw,
    pi.hrr AS preicu_hrr,
    pi.hrr_valid_flag AS preicu_hrr_valid_flag,
    round(extract(epoch FROM (pi.cbc_charttime-c.intime))/60.0)::int AS preicu_cbc_offset_minutes,
    p24.hb_g_dl AS first24_post_hemoglobin_g_dl,
    p24.rdw_pct AS first24_post_rdw_pct,
    p24.hrr_raw AS first24_post_hrr_raw,
    p24.hrr AS first24_post_hrr,
    p24.hrr_valid_flag AS first24_post_hrr_valid_flag,
    round(extract(epoch FROM (p24.cbc_charttime-c.intime))/60.0)::int AS first24_post_cbc_offset_minutes,

    f.hb_g_dl AS first24_hemoglobin_g_dl,
    f.rdw_pct AS first24_rdw_pct,
    f.hrr_raw AS first24_hrr_raw,
    f.hrr AS first24_hrr,
    f.hrr_valid_flag AS first24_hrr_valid_flag,
    f.cbc_charttime AS first24_cbc_charttime,
    round(extract(epoch FROM (f.cbc_charttime-c.intime))/60.0)::int AS first24_cbc_offset_minutes,
    f.hb_rdw_time_difference_minutes AS first24_hb_rdw_time_difference_minutes,
    f.cbc_pairing_method AS first24_cbc_pairing_method,
    f.same_specimen_verified_flag AS first24_same_specimen_verified_flag,
    f.hb_labevent_id AS first24_hb_labevent_id,
    f.rdw_labevent_id AS first24_rdw_labevent_id,
    (f.hb_g_dl*10.0)::double precision AS first24_hemoglobin_g_l,
    (b.hb_g_dl*10.0)::double precision AS baseline_hemoglobin_g_l,

    bc.serum_bicarbonate,
    bc.serum_bicarbonate_charttime,
    bc.serum_bicarbonate_labevent_id,
    bc.bloodgas_hco3_proxy,
    bc.bloodgas_hco3_charttime,
    bc.bloodgas_totalco2_proxy,
    bc.bloodgas_totalco2_charttime,
    coalesce(bc.any_bicarbonate_proxy_flag,0) AS any_bicarbonate_proxy_flag,

    round(extract(epoch FROM (c.intime-c.admittime))/3600.0,3) AS hospital_to_icu_hours,
    CASE WHEN c.intime>=c.admittime AND c.intime<=c.admittime+interval '24 hours' THEN 1 ELSE 0 END::int AS acute_entry_24h_flag,
    CASE WHEN c.intime>=c.admittime AND c.intime<=c.admittime+interval '48 hours' THEN 1 ELSE 0 END::int AS acute_entry_48h_flag,
    CASE WHEN c.intime>=c.admittime AND c.intime<=c.admittime+interval '72 hours' THEN 1 ELSE 0 END::int AS acute_entry_72h_flag,
    c.hospital_expire_flag AS hospital_mortality,
    CASE WHEN c.hospital_expire_flag IS NOT NULL THEN 1 ELSE 0 END::int AS hospital_outcome_known_flag,
    CASE WHEN c.deathtime IS NOT NULL AND c.deathtime>=c.intime AND c.deathtime<=c.outtime THEN 1 ELSE 0 END::int AS icu_mortality,
    CASE WHEN c.deathtime IS NOT NULL THEN extract(epoch FROM (c.deathtime-c.intime))/3600.0 ELSE NULL END AS death_time_hours_from_icu,
    CASE WHEN c.deathtime IS NOT NULL AND c.deathtime<=c.intime+interval '24 hours' THEN 1 ELSE 0 END::int AS death_24h_flag,
    CASE WHEN c.deathtime IS NOT NULL AND c.deathtime<=c.intime+interval '48 hours' THEN 1 ELSE 0 END::int AS death_48h_flag,
    CASE WHEN c.deathtime IS NOT NULL AND c.deathtime<=c.intime+interval '72 hours' THEN 1 ELSE 0 END::int AS death_72h_flag,
    CASE WHEN c.deathtime IS NOT NULL AND c.deathtime<=c.intime+interval '168 hours' THEN 1 ELSE 0 END::int AS death_7d_flag,

    s.sofa_score,
    s.gcs_total,
    s.sofa_source,
    s.gcs_source,
    CASE WHEN s.sofa_score IS NOT NULL AND s.gcs_total IS NOT NULL THEN 1 ELSE 0 END::int AS severity_complete_flag,
    coalesce(sup.mechanical_ventilation_flag,0)::int AS mechanical_ventilation_flag,
    coalesce(sup.vasopressor_flag,0)::int AS vasopressor_flag,
    sup.support_source,

    /* Full ICH score cannot be reconstructed without imaging volume, IVH and
       infratentorial location. These partial fields are exported explicitly. */
    CASE WHEN c.age>=80 THEN 1 ELSE 0 END::int AS ich_score_age_component,
    CASE WHEN s.gcs_total IS NULL THEN NULL
         WHEN s.gcs_total BETWEEN 3 AND 4 THEN 2
         WHEN s.gcs_total BETWEEN 5 AND 12 THEN 1
         WHEN s.gcs_total BETWEEN 13 AND 15 THEN 0
         ELSE NULL END::int AS ich_score_gcs_component,
    0::int AS ich_score_imaging_components_available_flag,
    0::int AS ich_score_complete_flag,
    'imaging volume, intraventricular hemorrhage and infratentorial location are not structured in these source tables'::text AS ich_score_unavailable_reason,

    CASE WHEN c.primary_phenotype_eligible_flag=1 AND c.intime>=c.admittime AND c.intime<=c.admittime+interval '48 hours'
           AND b.hrr IS NOT NULL THEN 1 ELSE 0 END::int AS primary_c5_48h_admission_eligible_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1 AND c.intime>=c.admittime AND c.intime<=c.admittime+interval '48 hours'
           AND pi.hrr IS NOT NULL THEN 1 ELSE 0 END::int AS primary_c5_48h_preicu_sensitivity_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1 AND c.intime>=c.admittime AND c.intime<=c.admittime+interval '48 hours'
           AND p24.hrr IS NOT NULL AND c.outtime>=c.intime+interval '24 hours'
           AND (c.deathtime IS NULL OR c.deathtime>c.intime+interval '24 hours')
           THEN 1 ELSE 0 END::int AS primary_c5_48h_landmark_eligible_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1
           AND b.hrr IS NOT NULL THEN 1 ELSE 0 END::int AS baseline_prognostic_eligible_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1
           AND f.hrr IS NOT NULL
           AND c.outtime >= c.intime+interval '24 hours'
           AND (c.deathtime IS NULL OR c.deathtime>c.intime+interval '24 hours')
         THEN 1 ELSE 0 END::int AS landmark24_prognostic_eligible_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1
           AND f.hrr IS NOT NULL THEN 1 ELSE 0 END::int AS first24_prognostic_eligible_flag,
    c.primary_phenotype_eligible_flag
  FROM hrr_v22_1_mimic_cohort c
  LEFT JOIN hrr_v22_1_mimic_cbc_baseline b ON b.stay_id=c.stay_id
  LEFT JOIN hrr_v22_1_mimic_cbc_preicu pi ON pi.stay_id=c.stay_id
  LEFT JOIN hrr_v22_1_mimic_cbc_first24_post p24 ON p24.stay_id=c.stay_id
  LEFT JOIN hrr_v22_1_mimic_cbc_first24 f ON f.stay_id=c.stay_id
  LEFT JOIN hrr_v22_1_mimic_bicarb bc ON bc.stay_id=c.stay_id
  LEFT JOIN hrr_v22_1_mimic_severity s ON s.stay_id=c.stay_id
  LEFT JOIN hrr_v22_1_mimic_support sup ON sup.stay_id=c.stay_id
), flow AS (
  SELECT
    count(*)::int AS selected_stays_n,
    count(*) FILTER (WHERE primary_phenotype_eligible_flag=1)::int AS primary_phenotype_n,
    count(*) FILTER (WHERE acute_is_flag=1)::int AS is_n,
    count(*) FILTER (WHERE stroke_type=0)::int AS nich_n,
    count(*) FILTER (WHERE stroke_type=2)::int AS mixed_n,
    count(*) FILTER (WHERE traumatic_hemorrhage_flag=1)::int AS traumatic_n,
    count(*) FILTER (WHERE baseline_hrr IS NOT NULL)::int AS baseline_hrr_n,
    count(*) FILTER (WHERE preicu_hrr IS NOT NULL)::int AS preicu_hrr_n,
    count(*) FILTER (WHERE first24_post_hrr IS NOT NULL)::int AS first24_post_hrr_n,
    count(*) FILTER (WHERE first24_hrr IS NOT NULL)::int AS first24_hrr_n,
    count(*) FILTER (WHERE acute_entry_48h_flag=1)::int AS acute_entry_48h_n,
    count(*) FILTER (WHERE primary_c5_48h_admission_eligible_flag=1)::int AS primary_c5_48h_admission_n,
    count(*) FILTER (WHERE primary_c5_48h_preicu_sensitivity_flag=1)::int AS primary_c5_48h_preicu_n,
    count(*) FILTER (WHERE c5_is_broad_nich_flag=1)::int AS c5_n,
    count(*) FILTER (WHERE c3_broad_nich_flag=1)::int AS c3_n,
    count(*) FILTER (WHERE other_unspecified_only_flag=1)::int AS other_unspecified_only_n,
    count(*) FILTER (WHERE baseline_prognostic_eligible_flag=1)::int AS baseline_prognostic_n,
    count(*) FILTER (WHERE landmark24_prognostic_eligible_flag=1)::int AS landmark24_prognostic_n,
    count(*) FILTER (WHERE hospital_mortality=1)::int AS hospital_deaths_n,
    count(*) FILTER (WHERE severity_complete_flag=1)::int AS severity_complete_n
  FROM base
)
SELECT base.*, flow.*
FROM base CROSS JOIN flow;

CREATE UNIQUE INDEX hrr_v22_1_mimic_final_stay_idx ON hrr_v22_1_mimic_final(icu_stay_id);
ANALYZE hrr_v22_1_mimic_final;

/* HRR V22.1 uses Hb(g/dL)/RDW(%). Q6 imaging adjudication is intentionally outside this SQL. */
/* LAST result set = patient-level export. */
SELECT *
FROM hrr_v22_1_mimic_final
ORDER BY patient_id, icu_stay_id;
