/*
===============================================================================
HRR V26 — MIMIC-IV sepsis cohort for the background replication rate
PostgreSQL 12+ | Navicat | export the LAST result grid as CSV (UTF-8)

Purpose: test whether the stroke finding (80% of 105 arbitrary laboratory
measures "replicate" across MIMIC-IV and eICU-CRD under the published-style
model, ~30% after severity adjustment) holds in a second clinical area.
Pairs with eICU_V26_sepsis_panel.sql. Do not open the export in Excel.

Cohort (one row per patient):
  - adults (>= 18 y), first ICU stay of the first qualifying admission
  - Sepsis-3 present at ICU admission: mimiciv_derived.sepsis3 row for the stay
    with suspected infection no later than 24 h after ICU admission
  - ICU admission within 48 h of hospital admission (as in the stroke cohort)
  - stroke/intracranial hemorrhage admissions excluded (ICD 430-434, I60-I63)
Covariates copy the V22.1 stroke extraction exactly (ICD regexes for the seven
comorbidities; first-day lowest GCS; ventilation and vasopressor in the first
24 h), so the published-style and adjusted models are identical in both
clinical areas. Laboratory values: closest to ICU admission within +/-6 h,
admission-matched, same item map and plausibility limits as MIMIC_V23.

Requires mimic-code concepts in mimiciv_derived: sepsis3, first_day_gcs,
ventilation, sapsii, oasis (all present in your database).
===============================================================================
*/

SET work_mem = '256MB';
SET statement_timeout = 0;

DROP TABLE IF EXISTS pg_temp.v26m_cohort;
DROP TABLE IF EXISTS pg_temp.v26m_items;
DROP TABLE IF EXISTS pg_temp.v26m_lab;

/* 1. Cohort. */
CREATE TEMP TABLE v26m_cohort ON COMMIT PRESERVE ROWS AS
WITH stroke_adm AS (
  SELECT DISTINCT hadm_id
  FROM mimiciv_hosp.diagnoses_icd
  WHERE (icd_version = 9  AND upper(replace(btrim(icd_code),'.','')) ~ '^(430|431|432|433|434)')
     OR (icd_version = 10 AND upper(replace(btrim(icd_code),'.','')) ~ '^I6[0-3]')
), s3 AS (
  SELECT stay_id, min(suspected_infection_time) AS suspected_infection_time
  FROM mimiciv_derived.sepsis3
  WHERE sepsis3 IS TRUE
  GROUP BY stay_id
), cand AS (
  SELECT i.subject_id, i.hadm_id, i.stay_id, i.intime, i.outtime, i.first_careunit,
         a.admittime, a.dischtime, a.deathtime, a.hospital_expire_flag, a.race AS race_raw,
         p.gender, p.anchor_age + (extract(year FROM a.admittime)::int - p.anchor_year) AS age,
         s3.suspected_infection_time,
         row_number() OVER (PARTITION BY i.subject_id ORDER BY i.intime, i.stay_id) AS rn
  FROM mimiciv_icu.icustays i
  JOIN s3 ON s3.stay_id = i.stay_id
  JOIN mimiciv_hosp.admissions a ON a.hadm_id = i.hadm_id
  JOIN mimiciv_hosp.patients p   ON p.subject_id = i.subject_id
  LEFT JOIN stroke_adm sa ON sa.hadm_id = i.hadm_id
  WHERE sa.hadm_id IS NULL
    AND s3.suspected_infection_time <= i.intime + interval '24 hours'
    AND i.intime BETWEEN a.admittime AND a.admittime + interval '48 hours'
)
SELECT * FROM cand WHERE rn = 1 AND age >= 18;
CREATE UNIQUE INDEX ON v26m_cohort(stay_id);
CREATE INDEX ON v26m_cohort(hadm_id);
ANALYZE v26m_cohort;

/* 2. Laboratory item map (identical to MIMIC_V23). */
CREATE TEMP TABLE v26m_items (itemid int PRIMARY KEY, lab text, lo double precision, hi double precision) ON COMMIT PRESERVE ROWS;
INSERT INTO v26m_items VALUES
 (51301,'wbc',0.1,500),(51300,'wbc',0.1,500),
 (51256,'neut_pct',0,100),(51244,'lymph_pct',0,100),
 (51265,'platelet',1,2000),(51222,'hgb',1,25),(51277,'rdw',5,40),
 (50931,'glucose',10,2000),(50809,'glucose',10,2000),
 (50862,'albumin',0.5,7),(51006,'bun',1,300),(50912,'creatinine',0.1,30),
 (50983,'sodium',90,200),(50824,'sodium',90,200),
 (50971,'potassium',1,12),(50822,'potassium',1,12),
 (50902,'chloride',50,160),(50806,'chloride',50,160),
 (50882,'bicarbonate',2,60),(50868,'anion_gap',-10,60),
 (50893,'calcium',2,20),(50813,'lactate',0.1,30),(51237,'inr',0.5,20);

/* 3. Closest admission-matched value within +/-6 h of ICU admission. */
CREATE TEMP TABLE v26m_lab ON COMMIT PRESERVE ROWS AS
WITH r AS (
  SELECT c.stay_id, it.lab, le.valuenum::double precision AS v,
         round(extract(epoch FROM (le.charttime - c.intime))/60.0)::int AS off_min, le.labevent_id
  FROM v26m_cohort c
  JOIN mimiciv_hosp.labevents le
    ON le.subject_id = c.subject_id AND le.hadm_id = c.hadm_id
   AND le.charttime BETWEEN c.intime - interval '6 hours' AND c.intime + interval '6 hours'
  JOIN v26m_items it ON it.itemid = le.itemid
  WHERE le.valuenum BETWEEN it.lo AND it.hi
), b AS (
  SELECT DISTINCT ON (stay_id, lab) stay_id, lab, v
  FROM r ORDER BY stay_id, lab, abs(off_min), CASE WHEN off_min >= 0 THEN 0 ELSE 1 END, labevent_id
)
SELECT stay_id,
  max(v) FILTER (WHERE lab='wbc') AS wbc_6h,           max(v) FILTER (WHERE lab='neut_pct') AS neut_pct_6h,
  max(v) FILTER (WHERE lab='lymph_pct') AS lymph_pct_6h, max(v) FILTER (WHERE lab='platelet') AS platelet_6h,
  max(v) FILTER (WHERE lab='hgb') AS hgb_6h,           max(v) FILTER (WHERE lab='rdw') AS rdw_6h,
  max(v) FILTER (WHERE lab='glucose') AS glucose_6h,   max(v) FILTER (WHERE lab='albumin') AS albumin_6h,
  max(v) FILTER (WHERE lab='bun') AS bun_6h,           max(v) FILTER (WHERE lab='creatinine') AS creatinine_6h,
  max(v) FILTER (WHERE lab='sodium') AS sodium_6h,     max(v) FILTER (WHERE lab='potassium') AS potassium_6h,
  max(v) FILTER (WHERE lab='chloride') AS chloride_6h, max(v) FILTER (WHERE lab='bicarbonate') AS bicarbonate_6h,
  max(v) FILTER (WHERE lab='anion_gap') AS anion_gap_6h, max(v) FILTER (WHERE lab='calcium') AS calcium_6h,
  max(v) FILTER (WHERE lab='lactate') AS lactate_6h,   max(v) FILTER (WHERE lab='inr') AS inr_6h
FROM b GROUP BY stay_id;
CREATE UNIQUE INDEX ON v26m_lab(stay_id);

/* 4. Final row: covariates copied from the V22.1 stroke extraction. */
WITH dx AS (
  SELECT c.stay_id, d.icd_version, upper(replace(btrim(d.icd_code),'.','')) AS code_norm
  FROM v26m_cohort c JOIN mimiciv_hosp.diagnoses_icd d ON d.hadm_id = c.hadm_id
), com AS (
  SELECT stay_id,
    max(CASE WHEN (icd_version=9 AND code_norm ~ '^40[1-5]') OR (icd_version=10 AND code_norm ~ '^I1[0-6]') THEN 1 ELSE 0 END)::int AS hypertension,
    max(CASE WHEN (icd_version=9 AND code_norm ~ '^250') OR (icd_version=10 AND (code_norm ~ '^E0[89]' OR code_norm ~ '^E1[0-3]')) THEN 1 ELSE 0 END)::int AS diabetes,
    max(CASE WHEN (icd_version=9 AND code_norm IN ('42731','42732')) OR (icd_version=10 AND code_norm ~ '^I48') THEN 1 ELSE 0 END)::int AS atrial_fibrillation,
    max(CASE WHEN (icd_version=9 AND code_norm ~ '^428') OR (icd_version=10 AND code_norm ~ '^I50') THEN 1 ELSE 0 END)::int AS heart_failure,
    max(CASE WHEN (icd_version=9 AND (code_norm ~ '^585' OR code_norm='586')) OR (icd_version=10 AND (code_norm ~ '^N18' OR code_norm='N19')) THEN 1 ELSE 0 END)::int AS ckd,
    max(CASE WHEN (icd_version=9 AND code_norm ~ '^(490|491|492|496)') OR (icd_version=10 AND code_norm ~ '^J4[0-4]') THEN 1 ELSE 0 END)::int AS copd,
    max(CASE WHEN (icd_version=9 AND code_norm ~ '^(14[0-9]|15[0-9]|16[0-9]|17[0-9]|18[0-9]|19[0-9]|20[0-8])') OR (icd_version=10 AND code_norm ~ '^C[0-9]') THEN 1 ELSE 0 END)::int AS malignancy
  FROM dx GROUP BY stay_id
), vent AS (
  SELECT DISTINCT c.stay_id
  FROM v26m_cohort c JOIN mimiciv_derived.ventilation v ON v.stay_id = c.stay_id
  WHERE v.starttime < c.intime + interval '24 hours' AND coalesce(v.endtime, v.starttime) >= c.intime
    AND lower(coalesce(v.ventilation_status,'')) ~ '(invasive|mechanical|vent)'
), pressor AS (
  SELECT DISTINCT c.stay_id
  FROM v26m_cohort c
  JOIN mimiciv_icu.inputevents ie ON ie.stay_id = c.stay_id
  JOIN mimiciv_icu.d_items di ON di.itemid = ie.itemid
  WHERE ie.starttime < c.intime + interval '24 hours' AND coalesce(ie.endtime, ie.starttime) >= c.intime
    AND lower(coalesce(di.label,'')) ~ '(norepinephrine|noradrenaline|epinephrine|adrenaline|dopamine|dobutamine|vasopressin|phenylephrine)'
)
SELECT
  c.stay_id AS icu_stay_id, c.subject_id AS patient_id, c.hadm_id AS hospital_admission_id,
  'MIMIC-IV_single_center'::text AS hospital_id,
  c.first_careunit,
  CASE WHEN c.first_careunit ~* '(intermediate|stepdown|step down|neurology|pacu)' THEN 0 ELSE 1 END::int AS icu_level_first_unit_flag,
  c.age, CASE WHEN c.gender = 'M' THEN 1 ELSE 0 END::int AS male_sex,
  CASE WHEN upper(coalesce(c.race_raw,'')) LIKE 'WHITE%' THEN 1 ELSE 0 END::int AS white_race,
  CASE WHEN c.race_raw IS NULL OR upper(c.race_raw) LIKE '%UNKNOWN%' OR upper(c.race_raw) LIKE '%UNABLE%'
            OR upper(c.race_raw) LIKE '%DECLINED%' OR upper(c.race_raw) = 'OTHER' THEN 1 ELSE 0 END::int AS race_unknown,
  coalesce(com.hypertension,0) AS hypertension, coalesce(com.diabetes,0) AS diabetes,
  coalesce(com.atrial_fibrillation,0) AS atrial_fibrillation, coalesce(com.heart_failure,0) AS heart_failure,
  coalesce(com.ckd,0) AS ckd, coalesce(com.copd,0) AS copd, coalesce(com.malignancy,0) AS malignancy,
  nullif(to_jsonb(g)->>'gcs_min','')::numeric AS gcs_total,
  (vent.stay_id IS NOT NULL)::int AS mechanical_ventilation_flag,
  (pressor.stay_id IS NOT NULL)::int AS vasopressor_flag,
  nullif(to_jsonb(sp)->>'sapsii','')::numeric AS sapsii,
  nullif(to_jsonb(sp)->>'sapsii_prob','')::numeric AS sapsii_prob,
  nullif(to_jsonb(o)->>'oasis','')::numeric AS oasis,
  nullif(to_jsonb(o)->>'preiculos','')::numeric AS o_preiculos,
  nullif(to_jsonb(o)->>'gcs','')::numeric AS o_gcs,
  nullif(to_jsonb(o)->>'heartrate','')::numeric AS o_heartrate,
  nullif(to_jsonb(o)->>'meanbp','')::numeric AS o_meanbp,
  nullif(to_jsonb(o)->>'resprate','')::numeric AS o_resprate,
  nullif(to_jsonb(o)->>'temp','')::numeric AS o_temp,
  nullif(to_jsonb(o)->>'urineoutput','')::numeric AS o_urineoutput,
  nullif(to_jsonb(o)->>'mechvent','')::numeric AS o_mechvent,
  nullif(to_jsonb(o)->>'electivesurgery','')::numeric AS o_electivesurgery,
  c.hospital_expire_flag AS hospital_mortality,
  l.wbc_6h, l.neut_pct_6h, l.lymph_pct_6h, l.platelet_6h, l.hgb_6h, l.rdw_6h, l.glucose_6h, l.albumin_6h,
  l.bun_6h, l.creatinine_6h, l.sodium_6h, l.potassium_6h, l.chloride_6h, l.bicarbonate_6h,
  l.anion_gap_6h, l.calcium_6h, l.lactate_6h, l.inr_6h
FROM v26m_cohort c
LEFT JOIN com     ON com.stay_id = c.stay_id
LEFT JOIN vent    ON vent.stay_id = c.stay_id
LEFT JOIN pressor ON pressor.stay_id = c.stay_id
LEFT JOIN mimiciv_derived.first_day_gcs g ON g.stay_id = c.stay_id
LEFT JOIN mimiciv_derived.sapsii sp       ON sp.stay_id = c.stay_id
LEFT JOIN mimiciv_derived.oasis o         ON o.stay_id = c.stay_id
LEFT JOIN v26m_lab l ON l.stay_id = c.stay_id
WHERE c.hospital_expire_flag IS NOT NULL
ORDER BY c.stay_id;
