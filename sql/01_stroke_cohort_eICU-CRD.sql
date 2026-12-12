/*
===============================================================================
HRR V22.1 — eICU-CRD extraction for the prognostic + phenotype-transportability study
PostgreSQL 12+ | Navicat-compatible | patient-level final export

This is the final V22.1 extraction. It fixes the central defect in the previous
extraction: eICU diagnosis.icd9code commonly contains several comma-separated
codes (for example `432.9, I62.9`). Removing punctuation before matching turns
that into `4329I629` and loses the hemorrhage flags. The present script splits
codes into tokens first, then normalizes each token.

Primary design:
  * adult stroke-coded ICU stays;
  * one deterministic first qualifying ICU stay per uniquepid, chosen before labs;
  * paired Hb/RDW within 60 minutes in -6 h to +24 h; HRR = Hb(g/dL) / RDW(%);
  * baseline pair closest to admission within -6 to +6 h and first-24-h pair;
  * bicarbonate is descriptive only;
  * hospital mortality is the primary prognosis endpoint;
  * 24-h landmark eligibility is exported;
  * hospital ID and hospital-level phenotype composition are retained.

Diagnosis definitions after tokenization:
  IS: ICD-9 433.x1/434.x1; ICD-10 I63.x except I63.6x
  ICH: ICD-9 431; ICD-10 I61.x
  SAH: ICD-9 430; ICD-10 I60.x
  OTHER NICH: ICD-9 432.x; ICD-10 I62.x
  trauma: ICD-9 851–854; ICD-10 S06.x
  TIA: ICD-9 435.x; ICD-10 G45.x
  history/sequela: ICD-9 438.x/V12.54; ICD-10 I69.x/Z86.73

Required tables:
  patient, diagnosis, lab
Optional enrichment tables:
  apacheapsvar, nursecharting, vitalperiodic, vitalaperiodic, infusiondrug

Run in the eICU database and export the LAST result grid.
===============================================================================
*/

SET work_mem = '256MB';
SET statement_timeout = 0;

/* -------------------------------------------------------------------------
0. Resolve the source schema containing patient, diagnosis and lab.
--------------------------------------------------------------------------- */
DO $preflight$
DECLARE source_schema_name text;
BEGIN
  SELECT n.nspname INTO source_schema_name
  FROM pg_namespace n
  WHERE n.nspname NOT IN ('pg_catalog','information_schema')
    AND n.nspname NOT LIKE 'pg_toast%'
    AND EXISTS (SELECT 1 FROM pg_class c WHERE c.relnamespace=n.oid AND c.relname='patient' AND c.relkind IN ('r','p','v','m','f'))
    AND EXISTS (SELECT 1 FROM pg_class c WHERE c.relnamespace=n.oid AND c.relname='diagnosis' AND c.relkind IN ('r','p','v','m','f'))
    AND EXISTS (SELECT 1 FROM pg_class c WHERE c.relnamespace=n.oid AND c.relname='lab' AND c.relkind IN ('r','p','v','m','f'))
  ORDER BY CASE WHEN n.nspname='eicu_crd' THEN 0 WHEN n.nspname='public' THEN 1 ELSE 2 END, n.nspname
  LIMIT 1;
  IF source_schema_name IS NULL THEN
    RAISE EXCEPTION 'Could not find patient, diagnosis and lab in one schema';
  END IF;
  PERFORM set_config('search_path', format('%I, pg_temp, public', source_schema_name), false);
  PERFORM set_config('hrr_v22_1.source_schema', source_schema_name, false);
  RAISE NOTICE 'HRR V22.1 eICU source schema: %, database: %', source_schema_name, current_database();
END
$preflight$;

DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_final;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_cohort;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_dx_tokens;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_dx_flags;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_lab_rows;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_adult;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_hrr_pairs;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_hrr_first24;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_hrr_baseline;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_hrr_preicu;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_hrr_first24_post;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_bicarb;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_severity;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_apache;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_gcs;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_map;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_pressor;
DROP TABLE IF EXISTS pg_temp.hrr_v22_1_eicu_hospital_meta;

/* -------------------------------------------------------------------------
1. Adult base table. Age >89 is represented as 90 and retained as top-coded.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_eicu_adult
ON COMMIT PRESERVE ROWS AS
SELECT
  p.patientunitstayid,
  p.patienthealthsystemstayid,
  p.hospitalid,
  p.uniquepid,
  p.unitvisitnumber,
  p.age AS age_raw,
  CASE WHEN btrim(coalesce(p.age,'')) LIKE '>%' THEN 90::numeric
       ELSE NULLIF(regexp_replace(coalesce(p.age,''),'[^0-9]','','g'),'')::numeric END AS age,
  CASE WHEN btrim(coalesce(p.age,'')) LIKE '>%' THEN 1 ELSE 0 END::int AS age_topcoded_flag,
  p.gender,
  p.ethnicity,
  p.apacheadmissiondx,
  p.admissionweight,
  p.hospitaladmitoffset,
  p.unitdischargeoffset,
  p.hospitaldischargeoffset,
  p.unitdischargestatus,
  p.hospitaldischargestatus,
  p.unitdischargelocation,
  p.hospitaldischargelocation,
  CASE WHEN lower(coalesce(p.gender,''))='male' THEN 1 WHEN lower(coalesce(p.gender,''))='female' THEN 0 ELSE NULL END::int AS male_sex,
  CASE WHEN lower(coalesce(p.ethnicity,'')) ~ '^caucasian' THEN 1 ELSE 0 END::int AS white_race,
  CASE WHEN p.ethnicity IS NULL OR lower(p.ethnicity) ~ '(unknown|unable|declined|other)' THEN 1 ELSE 0 END::int AS race_unknown
FROM patient p
WHERE (CASE WHEN btrim(coalesce(p.age,'')) LIKE '>%' THEN 90::numeric
           ELSE NULLIF(regexp_replace(coalesce(p.age,''),'[^0-9]','','g'),'')::numeric END) >= 18;
CREATE UNIQUE INDEX hrr_v22_1_eicu_adult_stay_idx ON hrr_v22_1_eicu_adult(patientunitstayid);
CREATE INDEX hrr_v22_1_eicu_adult_person_idx ON hrr_v22_1_eicu_adult(uniquepid);
ANALYZE hrr_v22_1_eicu_adult;

CREATE TEMP TABLE hrr_v22_1_eicu_hospital_meta (
  hospitalid integer PRIMARY KEY,
  hospital_region text,
  hospital_teachingstatus text,
  hospital_numbedscategory text
) ON COMMIT PRESERVE ROWS;
INSERT INTO hrr_v22_1_eicu_hospital_meta(hospitalid)
SELECT DISTINCT hospitalid FROM hrr_v22_1_eicu_adult WHERE hospitalid IS NOT NULL;
DO $hospital_meta$
BEGIN
  IF to_regclass('hospital') IS NOT NULL THEN
    EXECUTE $q$
      UPDATE hrr_v22_1_eicu_hospital_meta m
      SET hospital_region=to_jsonb(h)->>'region',
          hospital_teachingstatus=to_jsonb(h)->>'teachingstatus',
          hospital_numbedscategory=coalesce(to_jsonb(h)->>'numbedscategory',to_jsonb(h)->>'numbedcategory')
      FROM hospital h
      WHERE m.hospitalid=(to_jsonb(h)->>'hospitalid')::int
    $q$;
  END IF;
END
$hospital_meta$;

/* -------------------------------------------------------------------------
2. Tokenize each eICU ICD field before matching. This is the key correction.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_eicu_dx_tokens
ON COMMIT PRESERVE ROWS AS
SELECT
  d.patientunitstayid,
  d.diagnosisid,
  d.diagnosisoffset,
  d.diagnosispriority,
  d.icd9code AS raw_icd9code,
  d.diagnosisstring,
  NULLIF(btrim(t.raw_token),'') AS raw_token,
  CASE WHEN NULLIF(btrim(t.raw_token),'') IS NULL THEN NULL
       ELSE regexp_replace(upper(btrim(t.raw_token)),'[^A-Z0-9]','','g') END AS code_norm,
  lower(coalesce(d.diagnosisstring,'')) AS diagnosis_text
FROM diagnosis d
LEFT JOIN LATERAL regexp_split_to_table(
  NULLIF(d.icd9code,''), '[,;|/]+'
) AS t(raw_token) ON TRUE
JOIN hrr_v22_1_eicu_adult a ON a.patientunitstayid=d.patientunitstayid;
CREATE INDEX hrr_v22_1_eicu_dx_tokens_stay_idx ON hrr_v22_1_eicu_dx_tokens(patientunitstayid);
CREATE INDEX hrr_v22_1_eicu_dx_tokens_code_idx ON hrr_v22_1_eicu_dx_tokens(code_norm);
ANALYZE hrr_v22_1_eicu_dx_tokens;

/* -------------------------------------------------------------------------
3. Phenotype and comorbidity flags. Code flags and text fallback flags are kept
   separately so that text-derived cases can be audited rather than silently
   mixed into the primary ICD definition.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_eicu_dx_flags
ON COMMIT PRESERVE ROWS AS
SELECT
  patientunitstayid,
  max(CASE WHEN code_norm ~ '^(433[0-9]1|434[0-9]1)$' OR (code_norm ~ '^I63' AND code_norm !~ '^I636') THEN 1 ELSE 0 END)::int AS is_flag,
  max(CASE WHEN code_norm='431' OR code_norm ~ '^I61' THEN 1 ELSE 0 END)::int AS ich_flag,
  max(CASE WHEN code_norm='430' OR code_norm ~ '^I60' THEN 1 ELSE 0 END)::int AS sah_flag,
  max(CASE WHEN code_norm ~ '^432' OR code_norm ~ '^I62' THEN 1 ELSE 0 END)::int AS other_nich_flag,
  max(CASE WHEN code_norm='4329' OR code_norm='I629' THEN 1 ELSE 0 END)::int AS other_unspecified_flag,
  max(CASE WHEN (code_norm ~ '^432' AND code_norm<>'4329') OR (code_norm ~ '^I62' AND code_norm<>'I629') THEN 1 ELSE 0 END)::int AS other_specified_flag,
  max(CASE WHEN code_norm ~ '^(433|434)[0-9]1$' THEN 1 ELSE 0 END)::int AS icd9_is_flag,
  max(CASE WHEN code_norm ~ '^I63' AND code_norm !~ '^I636' THEN 1 ELSE 0 END)::int AS icd10_is_flag,
  max(CASE WHEN code_norm ~ '^428' OR code_norm ~ '^I50' OR diagnosis_text ~ '(heart failure|cardiac failure)' THEN 1 ELSE 0 END)::int AS heart_failure_flag,
  max(CASE WHEN code_norm ~ '^(14[0-9]|15[0-9]|16[0-9]|17[0-9]|18[0-9]|20[0-8])' OR code_norm ~ '^C[0-9]' OR diagnosis_text ~ '(malignant neoplasm|metastatic cancer|cancer)' THEN 1 ELSE 0 END)::int AS malignancy_flag,
  max(CASE WHEN diagnosis_text ~ '(ischemic stroke|cerebral infarction)' THEN 1 ELSE 0 END)::int AS is_text_flag,
  max(CASE WHEN diagnosis_text ~ '(intracerebral hemorrhage|subarachnoid hemorrhage|intracranial hemorrhage|hemorrhagic stroke|subdural hematoma)' THEN 1 ELSE 0 END)::int AS nich_text_flag,
  max(CASE WHEN code_norm ~ '^(851|852|853|854)' OR code_norm ~ '^S06' OR diagnosis_text ~ 'traumatic (intracranial|subarachnoid|intracerebral|subdural|epidural)' THEN 1 ELSE 0 END)::int AS traumatic_hemorrhage_flag,
  max(CASE WHEN code_norm ~ '^(800|801|802|803|804|850|851|852|853|854)' OR code_norm ~ '^S0' OR diagnosis_text ~ '(head trauma|head injury|traumatic brain injury|skull fracture)' THEN 1 ELSE 0 END)::int AS any_head_trauma_flag,
  max(CASE WHEN code_norm ~ '^435' OR code_norm ~ '^G45' OR diagnosis_text ~ '(transient ischemic attack|transient cerebral ischemia)' THEN 1 ELSE 0 END)::int AS tia_flag,
  max(CASE WHEN code_norm ~ '^438' OR code_norm='V1254' OR code_norm ~ '^I69' OR code_norm='Z8673' OR diagnosis_text ~ '(history of stroke|history of cerebrovascular|sequelae of stroke|late effect of cerebrovascular)' THEN 1 ELSE 0 END)::int AS history_sequela_flag,
  max(CASE WHEN code_norm='99702' OR code_norm ~ '^I97' OR diagnosis_text ~ '(post.?procedural.*(stroke|infarct)|cerebral infarction following surgery)' THEN 1 ELSE 0 END)::int AS postprocedural_flag,
  max(CASE WHEN code_norm='325' OR code_norm='G08' OR code_norm ~ '^I636' OR diagnosis_text ~ '(cerebral venous thrombosis|venous infarction)' THEN 1 ELSE 0 END)::int AS cerebral_venous_flag,
  max(CASE WHEN code_norm ~ '^585' OR code_norm='586' OR code_norm ~ '^N18' OR code_norm='N19' THEN 1 ELSE 0 END)::int AS ckd_icd_flag,
  max(CASE WHEN code_norm ~ '^4273' OR code_norm ~ '^I48' THEN 1 ELSE 0 END)::int AS atrial_fibrillation_icd_flag,
  max(CASE WHEN code_norm ~ '^250' OR code_norm ~ '^E0[89]' OR code_norm ~ '^E1[0-3]' THEN 1 ELSE 0 END)::int AS diabetes_icd_flag,
  max(CASE WHEN code_norm ~ '^410' OR code_norm='412' OR code_norm ~ '^I2[12]' OR code_norm='I252' THEN 1 ELSE 0 END)::int AS myocardial_infarction_icd_flag,
  max(CASE WHEN code_norm ~ '^40[1-5]' OR code_norm ~ '^I1[0-6]' THEN 1 ELSE 0 END)::int AS hypertension_icd_flag,
  max(CASE WHEN code_norm ~ '^272' OR code_norm ~ '^E78' THEN 1 ELSE 0 END)::int AS hyperlipidemia_icd_flag,
  max(CASE WHEN code_norm ~ '^(490|491|492|496)' OR code_norm ~ '^J4[0-4]' THEN 1 ELSE 0 END)::int AS copd_icd_flag,
  max(CASE WHEN diagnosis_text ~ '(chronic kidney disease|chronic renal disease|chronic renal failure|ckd)' THEN 1 ELSE 0 END)::int AS ckd_text_flag,
  max(CASE WHEN diagnosis_text ~ '(atrial fibrillation|atrial flutter)' THEN 1 ELSE 0 END)::int AS atrial_fibrillation_text_flag,
  max(CASE WHEN diagnosis_text ~ '(diabetes mellitus|diabetic)' THEN 1 ELSE 0 END)::int AS diabetes_text_flag,
  max(CASE WHEN diagnosis_text ~ '(myocardial infarction|acute mi|old mi)' THEN 1 ELSE 0 END)::int AS myocardial_infarction_text_flag,
  max(CASE WHEN diagnosis_text ~ '(hypertension|hypertensive)' THEN 1 ELSE 0 END)::int AS hypertension_text_flag,
  max(CASE WHEN diagnosis_text ~ '(hyperlipidemia|hypercholesterolemia|dyslipidemia)' THEN 1 ELSE 0 END)::int AS hyperlipidemia_text_flag,
  max(CASE WHEN diagnosis_text ~ '(chronic obstructive pulmonary disease|copd|emphysema|chronic bronchitis)' THEN 1 ELSE 0 END)::int AS copd_text_flag,
  min(diagnosisoffset) FILTER (WHERE code_norm ~ '^(433[0-9]1|434[0-9]1)$' OR (code_norm ~ '^I63' AND code_norm !~ '^I636') OR code_norm='430' OR code_norm='431' OR code_norm ~ '^432' OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62')::int AS first_stroke_diagnosis_offset,
  min(diagnosisoffset) FILTER (WHERE code_norm ~ '^(433[0-9]1|434[0-9]1)$' OR (code_norm ~ '^I63' AND code_norm !~ '^I636'))::int AS first_is_diagnosis_offset,
  min(diagnosisoffset) FILTER (WHERE code_norm='430' OR code_norm='431' OR code_norm ~ '^432' OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62')::int AS first_nich_diagnosis_offset,
  count(*) FILTER (WHERE code_norm ~ '^(433[0-9]1|434[0-9]1)$' OR (code_norm ~ '^I63' AND code_norm !~ '^I636') OR code_norm='430' OR code_norm='431' OR code_norm ~ '^432' OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62')::int AS stroke_code_rows,
  string_agg(DISTINCT raw_token,';' ORDER BY raw_token) FILTER (WHERE code_norm ~ '^(433[0-9]1|434[0-9]1)$' OR (code_norm ~ '^I63' AND code_norm !~ '^I636') OR code_norm IN ('430','431') OR code_norm ~ '^432' OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62' OR code_norm ~ '^435' OR code_norm ~ '^438' OR code_norm='V1254' OR code_norm ~ '^(851|852|853|854)' OR code_norm ~ '^S06') AS stroke_code_list,
  string_agg(DISTINCT diagnosisstring,' || ' ORDER BY diagnosisstring) FILTER (WHERE diagnosis_text ~ '(stroke|hemorrhage|subarachnoid|intracerebral|subdural)' OR code_norm ~ '^(433|434|430|431|432|I60|I61|I62|I63)') AS stroke_diagnosis_string_list
FROM hrr_v22_1_eicu_dx_tokens
GROUP BY patientunitstayid;
CREATE UNIQUE INDEX hrr_v22_1_eicu_dx_flags_stay_idx ON hrr_v22_1_eicu_dx_flags(patientunitstayid);
ANALYZE hrr_v22_1_eicu_dx_flags;

CREATE TEMP TABLE hrr_v22_1_eicu_index_dx
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (patientunitstayid)
  patientunitstayid,
  raw_token AS index_diagnosis_code,
  code_norm AS index_diagnosis_code_norm,
  diagnosispriority AS index_diagnosis_priority,
  diagnosisoffset AS index_diagnosis_offset,
  diagnosis_text AS index_diagnosis_text
FROM hrr_v22_1_eicu_dx_tokens
WHERE code_norm ~ '^(433[0-9]1|434[0-9]1)$'
   OR (code_norm ~ '^I63' AND code_norm !~ '^I636')
   OR code_norm='430' OR code_norm='431' OR code_norm ~ '^432'
   OR code_norm ~ '^I60' OR code_norm ~ '^I61' OR code_norm ~ '^I62'
ORDER BY patientunitstayid,
  CASE lower(coalesce(diagnosispriority,'')) WHEN 'primary' THEN 0 WHEN 'major' THEN 1 WHEN 'other' THEN 2 ELSE 3 END,
  diagnosisoffset NULLS LAST, diagnosisid, code_norm;
CREATE UNIQUE INDEX hrr_v22_1_eicu_index_dx_stay_idx ON hrr_v22_1_eicu_index_dx(patientunitstayid);

/* -------------------------------------------------------------------------
4. First qualifying stay per unique patient, before lab availability.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_eicu_cohort
ON COMMIT PRESERVE ROWS AS
WITH cand AS (
  SELECT
    a.*,
    f.is_flag,
    f.ich_flag,
    f.sah_flag,
    f.other_nich_flag,
    f.other_unspecified_flag,
    f.other_specified_flag,
    f.icd9_is_flag,
    f.icd10_is_flag,
    f.heart_failure_flag,
    f.malignancy_flag,
    f.is_text_flag,
    f.nich_text_flag,
    f.traumatic_hemorrhage_flag,
    f.any_head_trauma_flag,
    f.tia_flag,
    f.history_sequela_flag,
    f.postprocedural_flag,
    f.cerebral_venous_flag,
    f.ckd_icd_flag,
    f.atrial_fibrillation_icd_flag,
    f.diabetes_icd_flag,
    f.myocardial_infarction_icd_flag,
    f.hypertension_icd_flag,
    f.hyperlipidemia_icd_flag,
    f.copd_icd_flag,
    f.ckd_text_flag,
    f.atrial_fibrillation_text_flag,
    f.diabetes_text_flag,
    f.myocardial_infarction_text_flag,
    f.hypertension_text_flag,
    f.hyperlipidemia_text_flag,
    f.copd_text_flag,
    f.first_stroke_diagnosis_offset,
    f.first_is_diagnosis_offset,
    f.first_nich_diagnosis_offset,
    f.stroke_code_rows,
    f.stroke_code_list,
    f.stroke_diagnosis_string_list,
    x.index_diagnosis_code,
    x.index_diagnosis_code_norm,
    x.index_diagnosis_priority,
    x.index_diagnosis_offset,
    x.index_diagnosis_text,
    row_number() OVER (PARTITION BY a.uniquepid ORDER BY coalesce(a.unitvisitnumber,999999),a.patienthealthsystemstayid,a.patientunitstayid)::int AS patient_stay_rank,
    count(*) OVER (PARTITION BY a.uniquepid)::int AS candidate_stays_per_unique_patient
  FROM hrr_v22_1_eicu_adult a
  JOIN hrr_v22_1_eicu_dx_flags f ON f.patientunitstayid=a.patientunitstayid
  LEFT JOIN hrr_v22_1_eicu_index_dx x ON x.patientunitstayid=a.patientunitstayid
  WHERE f.is_flag=1 OR f.ich_flag=1 OR f.sah_flag=1 OR f.other_nich_flag=1
), selected AS (
  SELECT * FROM cand WHERE patient_stay_rank=1
)
SELECT
  s.*,
  CASE WHEN is_flag=1 AND (ich_flag=1 OR sah_flag=1 OR other_nich_flag=1) THEN 2
       WHEN is_flag=1 THEN 1
       WHEN ich_flag=1 OR sah_flag=1 OR other_nich_flag=1 THEN 0 ELSE NULL END::int AS stroke_type,
  CASE WHEN is_flag=1 AND (ich_flag=1 OR sah_flag=1 OR other_nich_flag=1) THEN 'mixed_IS_NICH'
       WHEN is_flag=1 THEN 'IS'
       WHEN other_nich_flag=1 OR (ich_flag=1 AND sah_flag=1) THEN 'OTHER_OR_MIXED_NICH'
       WHEN ich_flag=1 THEN 'ICH'
       WHEN sah_flag=1 THEN 'SAH'
       ELSE 'UNCLASSIFIED' END::text AS stroke_subtype,
  CASE WHEN is_flag=1 AND (ich_flag=1 OR sah_flag=1 OR other_nich_flag=1) THEN 1 ELSE 0 END::int AS mixed_flag,
  CASE WHEN ich_flag=1 AND sah_flag=0 AND other_nich_flag=0 THEN 1 ELSE 0 END::int AS ich_only_flag,
  CASE WHEN sah_flag=1 AND ich_flag=0 AND other_nich_flag=0 THEN 1 ELSE 0 END::int AS sah_only_flag,
  CASE WHEN is_flag=0 AND (ich_flag+sah_flag)=1 AND other_nich_flag=0 THEN 1 ELSE 0 END::int AS strict_ich_sah_nich_flag,
  greatest(coalesce(ckd_icd_flag,0),coalesce(ckd_text_flag,0))::int AS ckd,
  greatest(coalesce(atrial_fibrillation_icd_flag,0),coalesce(atrial_fibrillation_text_flag,0))::int AS atrial_fibrillation,
  greatest(coalesce(diabetes_icd_flag,0),coalesce(diabetes_text_flag,0))::int AS diabetes,
  greatest(coalesce(myocardial_infarction_icd_flag,0),coalesce(myocardial_infarction_text_flag,0))::int AS myocardial_infarction,
  greatest(coalesce(hypertension_icd_flag,0),coalesce(hypertension_text_flag,0))::int AS hypertension,
  greatest(coalesce(hyperlipidemia_icd_flag,0),coalesce(hyperlipidemia_text_flag,0))::int AS hyperlipidemia,
  greatest(coalesce(copd_icd_flag,0),coalesce(copd_text_flag,0))::int AS copd,
  CASE WHEN (is_flag=1 OR ich_flag=1 OR sah_flag=1 OR other_nich_flag=1)
          AND traumatic_hemorrhage_flag=0 THEN 1 ELSE 0 END::int AS stroke_coded_flag
FROM selected s;

/* Correct precedence of the primary phenotype flag in a separate update. */
ALTER TABLE hrr_v22_1_eicu_cohort ADD COLUMN primary_phenotype_eligible_flag integer;
UPDATE hrr_v22_1_eicu_cohort
SET primary_phenotype_eligible_flag = CASE
  WHEN stroke_type IN (0,1)
   AND traumatic_hemorrhage_flag=0
   AND mixed_flag=0
   AND tia_flag=0
   AND history_sequela_flag=0
  THEN 1 ELSE 0 END;
CREATE UNIQUE INDEX hrr_v22_1_eicu_cohort_stay_idx ON hrr_v22_1_eicu_cohort(patientunitstayid);
CREATE INDEX hrr_v22_1_eicu_cohort_hospital_idx ON hrr_v22_1_eicu_cohort(hospitalid);
ANALYZE hrr_v22_1_eicu_cohort;

/* -------------------------------------------------------------------------
5. Cohort-restricted lab extraction. No scan of unrelated ICU patients.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_eicu_lab_rows
ON COMMIT PRESERVE ROWS AS
SELECT
  l.patientunitstayid,
  l.labid,
  l.labresultoffset::int AS lab_offset_minutes,
  l.labtypeid,
  l.labname,
  lower(coalesce(l.labname,'')) AS labname_lower,
  l.labresult::double precision AS lab_value,
  l.labresulttext,
  l.labmeasurenameinterface,
  l.labmeasurenamesystem
FROM lab l
JOIN hrr_v22_1_eicu_cohort c ON c.patientunitstayid=l.patientunitstayid
WHERE l.labresult IS NOT NULL
  AND l.labresultoffset BETWEEN -360 AND 1440
  AND (
       lower(coalesce(l.labname,'')) ~ '(hemoglobin|haemoglobin|(^|[^a-z])hgb([^a-z]|$)|(^|[^a-z])hb([^a-z]|$))'
    OR lower(coalesce(l.labname,'')) ~ '(red cell distribution width|red blood cell distribution width|(^|[^a-z])rdw([^a-z]|$))'
    OR lower(coalesce(l.labname,'')) ~ '(bicarbonate|bicarb|hco3|total co2|tco2)'
    OR lower(coalesce(l.labname,'')) ~ '(platelet|(^|[^a-z])plt([^a-z]|$)|bilirubin|creatinine|pao2|(^|[^a-z])po2([^a-z]|$)|fio2|oxygen fraction)'
  );
CREATE INDEX hrr_v22_1_eicu_lab_rows_stay_idx ON hrr_v22_1_eicu_lab_rows(patientunitstayid,lab_offset_minutes);
ANALYZE hrr_v22_1_eicu_lab_rows;

/* Hb/RDW analyte tables with explicit unit harmonization and RDW-SD exclusion. */
CREATE TEMP TABLE hrr_v22_1_eicu_hb
ON COMMIT PRESERVE ROWS AS
SELECT l.*,
  CASE
    WHEN lower(coalesce(l.labmeasurenamesystem,'')||' '||coalesce(l.labmeasurenameinterface,'')) ~ '(g/l|gm/l|gram.?per.?liter)' THEN l.lab_value/10.0
    WHEN lower(coalesce(l.labmeasurenamesystem,'')||' '||coalesce(l.labmeasurenameinterface,'')) ~ '(g/dl|gm/dl|gram.?per.?deciliter)' THEN l.lab_value
    WHEN l.lab_value>25 AND l.lab_value<=250 THEN l.lab_value/10.0
    ELSE l.lab_value END::double precision AS hb_g_dl,
  CASE
    WHEN lower(coalesce(l.labmeasurenamesystem,'')||' '||coalesce(l.labmeasurenameinterface,'')) ~ '(g/l|gm/l|gram.?per.?liter)' THEN 'unit_text_g_per_L_divided_by_10'
    WHEN lower(coalesce(l.labmeasurenamesystem,'')||' '||coalesce(l.labmeasurenameinterface,'')) ~ '(g/dl|gm/dl|gram.?per.?deciliter)' THEN 'unit_text_g_per_dL'
    WHEN l.lab_value>25 AND l.lab_value<=250 THEN 'range_fallback_assumed_g_per_L'
    ELSE 'range_fallback_assumed_g_per_dL' END::text AS hb_unit_rule
FROM hrr_v22_1_eicu_lab_rows l
WHERE l.labname_lower ~ '(hemoglobin|haemoglobin|(^|[^a-z])hgb([^a-z]|$)|(^|[^a-z])hb([^a-z]|$))'
  AND l.labname_lower !~ '(a1c|hba1c|glycated|glycosylated)'
  AND l.lab_value IS NOT NULL;
CREATE TEMP TABLE hrr_v22_1_eicu_rdw
ON COMMIT PRESERVE ROWS AS
SELECT l.*
FROM hrr_v22_1_eicu_lab_rows l
WHERE l.labname_lower ~ '(red cell distribution width|red blood cell distribution width|(^|[^a-z])rdw([^a-z]|$))'
  AND l.labname_lower !~ '(rdw.?sd|distribution width.*sd|standard deviation)'
  AND l.lab_value BETWEEN 5 AND 80;

/* Pair eICU analytes by same/near offset because no specimen ID is released. */
CREATE TEMP TABLE hrr_v22_1_eicu_hrr_pairs
ON COMMIT PRESERVE ROWS AS
SELECT
  h.patientunitstayid,
  h.labid AS hb_lab_id,
  h.labname AS hb_labname,
  h.labtypeid AS hb_labtypeid,
  h.lab_value AS hb_raw_value,
  h.hb_g_dl,
  h.hb_unit_rule,
  h.lab_offset_minutes AS hb_offset_minutes,
  h.labmeasurenamesystem AS hb_measure_system,
  h.labmeasurenameinterface AS hb_measure_interface,
  r.labid AS rdw_lab_id,
  r.labname AS rdw_labname,
  r.labtypeid AS rdw_labtypeid,
  r.lab_value AS rdw_raw_value,
  r.lab_offset_minutes AS rdw_offset_minutes,
  r.labmeasurenamesystem AS rdw_measure_system,
  r.labmeasurenameinterface AS rdw_measure_interface,
  greatest(h.lab_offset_minutes,r.lab_offset_minutes)::int AS pair_offset_minutes,
  abs(h.lab_offset_minutes-r.lab_offset_minutes)::int AS hb_rdw_time_difference_minutes,
  CASE WHEN h.lab_offset_minutes=r.lab_offset_minutes THEN 1 ELSE 0 END::int AS same_offset_flag,
  CASE WHEN h.lab_offset_minutes=r.lab_offset_minutes THEN 'same_offset' ELSE 'nearest_offsets_within_60m' END::text AS cbc_pairing_method,
  (h.hb_g_dl/NULLIF(r.lab_value,0))::double precision AS hrr_raw,
  CASE WHEN h.hb_g_dl BETWEEN 3 AND 22 AND r.lab_value BETWEEN 10 AND 40
       THEN (h.hb_g_dl/NULLIF(r.lab_value,0))::double precision ELSE NULL END AS hrr,
  CASE WHEN h.hb_g_dl BETWEEN 3 AND 22 AND r.lab_value BETWEEN 10 AND 40 THEN 1 ELSE 0 END::int AS hrr_valid_flag
FROM hrr_v22_1_eicu_hb h
JOIN hrr_v22_1_eicu_rdw r ON r.patientunitstayid=h.patientunitstayid
WHERE h.hb_g_dl BETWEEN 1 AND 40
  AND abs(h.lab_offset_minutes-r.lab_offset_minutes)<=60;
CREATE INDEX hrr_v22_1_eicu_hrr_pairs_stay_idx ON hrr_v22_1_eicu_hrr_pairs(patientunitstayid,pair_offset_minutes);
ANALYZE hrr_v22_1_eicu_hrr_pairs;

CREATE TEMP TABLE hrr_v22_1_eicu_hrr_first24
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (patientunitstayid) *
FROM hrr_v22_1_eicu_hrr_pairs
ORDER BY patientunitstayid,
  CASE WHEN pair_offset_minutes>=0 THEN 0 ELSE 1 END,
  CASE WHEN pair_offset_minutes>=0 THEN pair_offset_minutes END ASC NULLS LAST,
  CASE WHEN pair_offset_minutes<0 THEN pair_offset_minutes END DESC NULLS LAST,
  hb_rdw_time_difference_minutes, hb_lab_id, rdw_lab_id;
CREATE UNIQUE INDEX hrr_v22_1_eicu_hrr_first24_stay_idx ON hrr_v22_1_eicu_hrr_first24(patientunitstayid);

CREATE TEMP TABLE hrr_v22_1_eicu_hrr_baseline
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (patientunitstayid) *
FROM hrr_v22_1_eicu_hrr_pairs
WHERE pair_offset_minutes BETWEEN -360 AND 360
ORDER BY patientunitstayid,
  abs(pair_offset_minutes),
  CASE WHEN pair_offset_minutes>=0 THEN 0 ELSE 1 END,
  hb_rdw_time_difference_minutes, hb_lab_id, rdw_lab_id;
CREATE UNIQUE INDEX hrr_v22_1_eicu_hrr_baseline_stay_idx ON hrr_v22_1_eicu_hrr_baseline(patientunitstayid);

CREATE TEMP TABLE hrr_v22_1_eicu_hrr_preicu
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (patientunitstayid) *
FROM hrr_v22_1_eicu_hrr_pairs
WHERE pair_offset_minutes BETWEEN -360 AND 0
ORDER BY patientunitstayid, abs(pair_offset_minutes), CASE WHEN pair_offset_minutes=0 THEN 0 ELSE 1 END, pair_offset_minutes DESC, hb_rdw_time_difference_minutes, hb_lab_id, rdw_lab_id;
CREATE UNIQUE INDEX hrr_v22_1_eicu_hrr_preicu_stay_idx ON hrr_v22_1_eicu_hrr_preicu(patientunitstayid);

CREATE TEMP TABLE hrr_v22_1_eicu_hrr_first24_post
ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (patientunitstayid) *
FROM hrr_v22_1_eicu_hrr_pairs
WHERE pair_offset_minutes > 0 AND pair_offset_minutes <= 1440
ORDER BY patientunitstayid, pair_offset_minutes, hb_rdw_time_difference_minutes, hb_lab_id, rdw_lab_id;
CREATE UNIQUE INDEX hrr_v22_1_eicu_hrr_first24_post_stay_idx ON hrr_v22_1_eicu_hrr_first24_post(patientunitstayid);

/* -------------------------------------------------------------------------
6. Bicarbonate and first-day laboratory severity inputs.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_eicu_bicarb
ON COMMIT PRESERVE ROWS AS
WITH x AS (
  SELECT l.*,
    CASE
      WHEN l.labname_lower ~ '(bicarbonate|bicarb|hco3)' AND l.labtypeid=1 THEN 'chemistry_hco3'
      WHEN l.labname_lower ~ '(total co2|tco2)' AND l.labtypeid=1 THEN 'chemistry_total_co2'
      WHEN l.labname_lower ~ '(bicarbonate|bicarb|hco3)' AND l.labtypeid=7 THEN 'abg_hco3'
      WHEN l.labname_lower ~ '(total co2|tco2)' AND l.labtypeid=7 THEN 'abg_total_co2'
      WHEN l.labname_lower ~ '(bicarbonate|bicarb|hco3|total co2|tco2)' THEN 'other_bicarbonate_proxy'
      ELSE NULL END AS bicarb_type
  FROM hrr_v22_1_eicu_lab_rows l
), r AS (
  SELECT x.*, row_number() OVER (PARTITION BY patientunitstayid,bicarb_type ORDER BY abs(lab_offset_minutes),CASE WHEN lab_offset_minutes>=0 THEN 0 ELSE 1 END,lab_offset_minutes,labid) rn
  FROM x WHERE bicarb_type IS NOT NULL
)
SELECT
  patientunitstayid,
  max(lab_value) FILTER (WHERE bicarb_type='chemistry_hco3' AND rn=1) AS serum_bicarbonate,
  max(lab_offset_minutes) FILTER (WHERE bicarb_type='chemistry_hco3' AND rn=1) AS serum_bicarbonate_offset,
  max(lab_value) FILTER (WHERE bicarb_type='chemistry_total_co2' AND rn=1) AS chemistry_total_co2,
  max(lab_offset_minutes) FILTER (WHERE bicarb_type='chemistry_total_co2' AND rn=1) AS chemistry_total_co2_offset,
  max(lab_value) FILTER (WHERE bicarb_type='abg_hco3' AND rn=1) AS bloodgas_hco3_proxy,
  max(lab_offset_minutes) FILTER (WHERE bicarb_type='abg_hco3' AND rn=1) AS bloodgas_hco3_offset,
  max(lab_value) FILTER (WHERE bicarb_type='abg_total_co2' AND rn=1) AS bloodgas_totalco2_proxy,
  max(lab_offset_minutes) FILTER (WHERE bicarb_type='abg_total_co2' AND rn=1) AS bloodgas_totalco2_offset,
  max(CASE WHEN rn=1 THEN 1 ELSE 0 END)::int AS any_bicarbonate_proxy_flag
FROM r GROUP BY patientunitstayid;
CREATE UNIQUE INDEX hrr_v22_1_eicu_bicarb_stay_idx ON hrr_v22_1_eicu_bicarb(patientunitstayid);

CREATE TEMP TABLE hrr_v22_1_eicu_lab_severity
ON COMMIT PRESERVE ROWS AS
SELECT
  patientunitstayid,
  min(lab_value) FILTER (WHERE labname_lower ~ '(platelet|(^|[^a-z])plt([^a-z]|$))' AND labname_lower !~ '(mpv|plateletcrit|distribution)' AND lab_value BETWEEN 0 AND 2000) AS platelet_min,
  max(lab_value) FILTER (WHERE labname_lower ~ 'bilirubin' AND labname_lower !~ '(direct|indirect)' AND lab_value BETWEEN 0 AND 80) AS bilirubin_max,
  max(lab_value) FILTER (WHERE labname_lower ~ 'creatinine' AND lab_value BETWEEN 0 AND 40) AS creatinine_max,
  max(lab_value) FILTER (WHERE labname_lower ~ '(pao2|(^|[^a-z])po2([^a-z]|$))' AND lab_value BETWEEN 20 AND 700) AS pao2_max,
  count(*) FILTER (WHERE labname_lower ~ '(platelet|(^|[^a-z])plt([^a-z]|$))' AND labname_lower !~ '(mpv|plateletcrit|distribution)')::int AS platelet_n,
  count(*) FILTER (WHERE labname_lower ~ 'bilirubin' AND labname_lower !~ '(direct|indirect)')::int AS bilirubin_n,
  count(*) FILTER (WHERE labname_lower ~ 'creatinine')::int AS creatinine_n
FROM hrr_v22_1_eicu_lab_rows
WHERE lab_offset_minutes BETWEEN 0 AND 1440
GROUP BY patientunitstayid;
CREATE UNIQUE INDEX hrr_v22_1_eicu_lab_severity_stay_idx ON hrr_v22_1_eicu_lab_severity(patientunitstayid);

/* -------------------------------------------------------------------------
7. Optional APACHE, direct GCS, MAP and pressor extraction.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_eicu_apache (
  patientunitstayid integer PRIMARY KEY,
  apache_eyes numeric, apache_motor numeric, apache_verbal numeric, apache_meds numeric,
  apache_meanbp numeric, apache_creatinine numeric, apache_pao2 numeric, apache_fio2 numeric,
  apache_bilirubin numeric, apache_vent numeric, apache_urine numeric
) ON COMMIT PRESERVE ROWS;
DO $apache$
BEGIN
  IF to_regclass('apacheapsvar') IS NOT NULL THEN
    EXECUTE $q$
      INSERT INTO hrr_v22_1_eicu_apache
      SELECT a.patientunitstayid,
        NULLIF(to_jsonb(a)->>'eyes','')::numeric,
        NULLIF(to_jsonb(a)->>'motor','')::numeric,
        NULLIF(to_jsonb(a)->>'verbal','')::numeric,
        NULLIF(to_jsonb(a)->>'meds','')::numeric,
        NULLIF(to_jsonb(a)->>'meanbp','')::numeric,
        NULLIF(to_jsonb(a)->>'creatinine','')::numeric,
        NULLIF(to_jsonb(a)->>'pao2','')::numeric,
        NULLIF(to_jsonb(a)->>'fio2','')::numeric,
        NULLIF(to_jsonb(a)->>'bilirubin','')::numeric,
        NULLIF(to_jsonb(a)->>'vent','')::numeric,
        NULLIF(to_jsonb(a)->>'urine','')::numeric
      FROM apacheapsvar a JOIN hrr_v22_1_eicu_cohort c ON c.patientunitstayid=a.patientunitstayid
    $q$;
  END IF;
END
$apache$;

CREATE TEMP TABLE hrr_v22_1_eicu_gcs (
  patientunitstayid integer PRIMARY KEY,
  gcs_first numeric, gcs_min numeric, gcs_first_offset integer, gcs_n integer, gcs_invalid_n integer
) ON COMMIT PRESERVE ROWS;
DO $gcs$
BEGIN
  IF to_regclass('nursecharting') IS NOT NULL THEN
    EXECUTE $q$
      INSERT INTO hrr_v22_1_eicu_gcs
      SELECT patientunitstayid,
        (array_agg(gcs_value ORDER BY nursingchartoffset,nursingchartid) FILTER (WHERE gcs_value BETWEEN 3 AND 15))[1],
        min(gcs_value) FILTER (WHERE gcs_value BETWEEN 3 AND 15),
        min(nursingchartoffset) FILTER (WHERE gcs_value BETWEEN 3 AND 15),
        count(*) FILTER (WHERE gcs_value BETWEEN 3 AND 15)::int,
        count(*) FILTER (WHERE gcs_value IS NULL OR gcs_value<3 OR gcs_value>15)::int
      FROM (
        SELECT n.patientunitstayid,n.nursingchartid,n.nursingchartoffset,
          CASE WHEN NULLIF(regexp_replace(coalesce(n.nursingchartvalue,''),'[^0-9.]','','g'),'') ~ '^[0-9]+([.][0-9]+)?$'
               THEN NULLIF(regexp_replace(coalesce(n.nursingchartvalue,''),'[^0-9.]','','g'),'')::numeric ELSE NULL END AS gcs_value
        FROM nursecharting n JOIN hrr_v22_1_eicu_cohort c ON c.patientunitstayid=n.patientunitstayid
        WHERE n.nursingchartoffset BETWEEN 0 AND 1440
          AND lower(coalesce(n.nursingchartcelltypevallabel,'')) ~ '(glasgow coma score|gcs)'
          AND lower(coalesce(n.nursingchartcelltypevalname,'')) !~ '(eyes|motor|verbal)'
      ) q
      GROUP BY patientunitstayid
    $q$;
  END IF;
END
$gcs$;

CREATE TEMP TABLE hrr_v22_1_eicu_map (
  patientunitstayid integer PRIMARY KEY,
  map_min numeric, map_mean numeric, map_n integer
) ON COMMIT PRESERVE ROWS;
DO $map$
BEGIN
  IF to_regclass('vitalperiodic') IS NOT NULL THEN
    EXECUTE $q$
      INSERT INTO hrr_v22_1_eicu_map
      SELECT patientunitstayid,min(systemicmean),avg(systemicmean),count(*)::int
      FROM vitalperiodic v JOIN hrr_v22_1_eicu_cohort c USING(patientunitstayid)
      WHERE observationoffset BETWEEN 0 AND 1440 AND systemicmean BETWEEN 20 AND 200
      GROUP BY patientunitstayid
    $q$;
  END IF;
  IF to_regclass('vitalaperiodic') IS NOT NULL THEN
    EXECUTE $q$
      INSERT INTO hrr_v22_1_eicu_map
      SELECT patientunitstayid,min(noninvasivemean),avg(noninvasivemean),count(*)::int
      FROM vitalaperiodic v JOIN hrr_v22_1_eicu_cohort c USING(patientunitstayid)
      WHERE observationoffset BETWEEN 0 AND 1440 AND noninvasivemean BETWEEN 20 AND 200
      GROUP BY patientunitstayid
      ON CONFLICT (patientunitstayid) DO UPDATE SET
        map_min=least(hrr_v22_1_eicu_map.map_min,EXCLUDED.map_min),
        map_mean=(hrr_v22_1_eicu_map.map_mean+EXCLUDED.map_mean)/2,
        map_n=hrr_v22_1_eicu_map.map_n+EXCLUDED.map_n
    $q$;
  END IF;
END
$map$;

CREATE TEMP TABLE hrr_v22_1_eicu_pressor (
  patientunitstayid integer PRIMARY KEY,
  pressor_available_flag integer,
  any_norepinephrine_flag integer,
  any_epinephrine_flag integer,
  any_dopamine_flag integer,
  any_dobutamine_flag integer,
  any_vasopressin_flag integer,
  any_phenylephrine_flag integer,
  any_catecholamine_flag integer,
  pressor_record_n integer,
  pressor_names text
) ON COMMIT PRESERVE ROWS;
DO $pressor$
BEGIN
  IF to_regclass('infusiondrug') IS NOT NULL THEN
    EXECUTE $q$
      INSERT INTO hrr_v22_1_eicu_pressor
      SELECT c.patientunitstayid,1::int,
        coalesce(max(CASE WHEN lower(i.drugname)~'(norepinephrine|noradrenaline)' THEN 1 ELSE 0 END),0),
        coalesce(max(CASE WHEN lower(i.drugname)~'(epinephrine|adrenaline)' THEN 1 ELSE 0 END),0),
        coalesce(max(CASE WHEN lower(i.drugname)~'dopamine' THEN 1 ELSE 0 END),0),
        coalesce(max(CASE WHEN lower(i.drugname)~'dobutamine' THEN 1 ELSE 0 END),0),
        coalesce(max(CASE WHEN lower(i.drugname)~'vasopressin' THEN 1 ELSE 0 END),0),
        coalesce(max(CASE WHEN lower(i.drugname)~'phenylephrine' THEN 1 ELSE 0 END),0),
        coalesce(max(CASE WHEN lower(i.drugname)~'(norepinephrine|noradrenaline|epinephrine|adrenaline|dopamine|dobutamine)' THEN 1 ELSE 0 END),0),
        count(i.infusiondrugid)::int,
        string_agg(DISTINCT i.drugname,';')
      FROM hrr_v22_1_eicu_cohort c
      LEFT JOIN infusiondrug i ON i.patientunitstayid=c.patientunitstayid
        AND i.infusionoffset BETWEEN 0 AND 1440
        AND lower(i.drugname)~'(norepinephrine|noradrenaline|epinephrine|adrenaline|dopamine|dobutamine|vasopressin|phenylephrine)'
      GROUP BY c.patientunitstayid
    $q$;
  END IF;
END
$pressor$;

CREATE TEMP TABLE hrr_v22_1_eicu_severity
ON COMMIT PRESERVE ROWS AS
WITH raw AS (
  SELECT c.patientunitstayid,
    a.apache_eyes,a.apache_motor,a.apache_verbal,a.apache_meds,a.apache_meanbp,a.apache_creatinine,a.apache_pao2,a.apache_fio2,a.apache_bilirubin,a.apache_vent,a.apache_urine,
    g.gcs_first,g.gcs_min,g.gcs_first_offset,g.gcs_n,g.gcs_invalid_n,
    CASE WHEN g.gcs_first BETWEEN 3 AND 15 THEN g.gcs_first
         WHEN a.apache_meds=0 AND a.apache_eyes BETWEEN 1 AND 4 AND a.apache_motor BETWEEN 1 AND 6 AND a.apache_verbal BETWEEN 1 AND 5 THEN a.apache_eyes+a.apache_motor+a.apache_verbal ELSE NULL END::numeric AS gcs_total,
    CASE WHEN g.gcs_min BETWEEN 3 AND 15 THEN g.gcs_min
         WHEN a.apache_meds=0 AND a.apache_eyes BETWEEN 1 AND 4 AND a.apache_motor BETWEEN 1 AND 6 AND a.apache_verbal BETWEEN 1 AND 5 THEN a.apache_eyes+a.apache_motor+a.apache_verbal ELSE NULL END::numeric AS gcs_worst_first24,
    CASE WHEN g.gcs_first BETWEEN 3 AND 15 THEN 'nursecharting_direct_total' WHEN a.apache_meds=0 THEN 'apache_component_sum' ELSE 'missing' END::text AS gcs_source,
    CASE WHEN a.apache_fio2>1 THEN a.apache_fio2/100.0 WHEN a.apache_fio2 BETWEEN .1 AND 1 THEN a.apache_fio2 ELSE NULL END::numeric AS fio2_fraction,
    l.platelet_min,l.bilirubin_max,l.creatinine_max,l.pao2_max,
    coalesce(m.map_min,a.apache_meanbp) AS map_worst_proxy,m.map_mean,m.map_n,
    coalesce(p.pressor_available_flag,0) AS pressor_available_flag,
    coalesce(p.any_norepinephrine_flag,0) AS any_norepinephrine_flag,
    coalesce(p.any_epinephrine_flag,0) AS any_epinephrine_flag,
    coalesce(p.any_dopamine_flag,0) AS any_dopamine_flag,
    coalesce(p.any_dobutamine_flag,0) AS any_dobutamine_flag,
    coalesce(p.any_vasopressin_flag,0) AS any_vasopressin_flag,
    coalesce(p.any_phenylephrine_flag,0) AS any_phenylephrine_flag,
    coalesce(p.any_catecholamine_flag,0) AS any_catecholamine_flag,
    coalesce(p.pressor_record_n,0) AS pressor_record_n,p.pressor_names
  FROM hrr_v22_1_eicu_cohort c
  LEFT JOIN hrr_v22_1_eicu_apache a USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_gcs g USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_lab_severity l USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_map m USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_pressor p USING(patientunitstayid)
), comp AS (
  SELECT r.*,
    CASE WHEN platelet_min IS NULL THEN NULL WHEN platelet_min<20 THEN 4 WHEN platelet_min<50 THEN 3 WHEN platelet_min<100 THEN 2 WHEN platelet_min<150 THEN 1 ELSE 0 END::int AS sofa_coagulation,
    CASE WHEN bilirubin_max IS NULL THEN NULL WHEN bilirubin_max>=12 THEN 4 WHEN bilirubin_max>=6 THEN 3 WHEN bilirubin_max>=2 THEN 2 WHEN bilirubin_max>=1.2 THEN 1 ELSE 0 END::int AS sofa_liver,
    CASE WHEN creatinine_max IS NULL THEN NULL WHEN creatinine_max>=5 THEN 4 WHEN creatinine_max>=3.5 THEN 3 WHEN creatinine_max>=2 THEN 2 WHEN creatinine_max>=1.2 THEN 1 ELSE 0 END::int AS sofa_renal,
    CASE WHEN gcs_worst_first24 IS NULL THEN NULL WHEN gcs_worst_first24<6 THEN 4 WHEN gcs_worst_first24<10 THEN 3 WHEN gcs_worst_first24<13 THEN 2 WHEN gcs_worst_first24<15 THEN 1 ELSE 0 END::int AS sofa_cns,
    CASE WHEN pao2_max IS NULL OR fio2_fraction IS NULL THEN NULL WHEN pao2_max/fio2_fraction<100 AND apache_vent=1 THEN 4 WHEN pao2_max/fio2_fraction<200 AND apache_vent=1 THEN 3 WHEN pao2_max/fio2_fraction<300 THEN 2 WHEN pao2_max/fio2_fraction<400 THEN 1 ELSE 0 END::int AS sofa_respiratory,
    CASE WHEN pressor_available_flag=0 THEN NULL WHEN any_catecholamine_flag=1 THEN 3 WHEN map_worst_proxy<70 THEN 1 WHEN map_worst_proxy IS NOT NULL THEN 0 ELSE NULL END::int AS sofa_cardiovascular
  FROM raw r
)
SELECT comp.*,
  CASE WHEN sofa_respiratory IS NOT NULL AND sofa_coagulation IS NOT NULL AND sofa_liver IS NOT NULL AND sofa_cardiovascular IS NOT NULL AND sofa_cns IS NOT NULL AND sofa_renal IS NOT NULL THEN sofa_respiratory+sofa_coagulation+sofa_liver+sofa_cardiovascular+sofa_cns+sofa_renal ELSE NULL END::int AS sofa_score_estimated,
  CASE WHEN sofa_respiratory IS NOT NULL AND sofa_coagulation IS NOT NULL AND sofa_liver IS NOT NULL AND sofa_cardiovascular IS NOT NULL AND sofa_cns IS NOT NULL AND sofa_renal IS NOT NULL THEN 1 ELSE 0 END::int AS sofa_complete_flag,
  'eICU first-day component approximation; pressor dose equivalence is unavailable'::text AS sofa_source
FROM comp;
CREATE UNIQUE INDEX hrr_v22_1_eicu_severity_stay_idx ON hrr_v22_1_eicu_severity(patientunitstayid);
ANALYZE hrr_v22_1_eicu_severity;

/* -------------------------------------------------------------------------
8. Final row. Hospital composition fields are repeated per patient so they can
   be used directly for eICU hospital-level meta-regression in Python/R.
--------------------------------------------------------------------------- */
CREATE TEMP TABLE hrr_v22_1_eicu_final
ON COMMIT PRESERVE ROWS AS
WITH j AS (
  SELECT
    'eICU-CRD'::text AS database,
    current_setting('hrr_v22_1.source_schema',true)::text AS source_schema,
    c.patientunitstayid AS icu_stay_id,
    c.patienthealthsystemstayid AS hospital_admission_id,
    c.uniquepid AS patient_id,
    c.hospitalid AS hospital_id,
    hm.hospital_region,hm.hospital_teachingstatus,hm.hospital_numbedscategory,
    c.candidate_stays_per_unique_patient,
    c.patient_stay_rank,
    c.age_raw,c.age,c.age_topcoded_flag,c.gender AS recorded_gender,c.ethnicity,c.male_sex,c.white_race,c.race_unknown,
    c.hospitaladmitoffset,c.unitdischargeoffset,c.hospitaldischargeoffset,c.unitdischargestatus,c.unitdischargelocation,c.hospitaldischargestatus,c.hospitaldischargelocation,
    c.apacheadmissiondx,c.admissionweight,
    c.stroke_type,c.stroke_subtype,c.is_flag AS acute_is_flag,c.ich_flag,c.sah_flag,c.other_nich_flag,
    c.other_unspecified_flag,c.other_specified_flag,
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
    c.ich_only_flag,c.sah_only_flag,c.strict_ich_sah_nich_flag,c.mixed_flag,
    c.is_text_flag,c.nich_text_flag,c.traumatic_hemorrhage_flag,c.any_head_trauma_flag,c.tia_flag,c.history_sequela_flag,c.postprocedural_flag,c.cerebral_venous_flag,
    c.stroke_code_rows,c.stroke_code_list,c.stroke_diagnosis_string_list,c.index_diagnosis_code,c.index_diagnosis_code_norm,c.index_diagnosis_priority,c.index_diagnosis_offset,c.index_diagnosis_text,
    c.ckd,c.atrial_fibrillation,c.diabetes,c.myocardial_infarction,c.hypertension,c.hyperlipidemia,c.copd,
    c.heart_failure_flag AS heart_failure, c.malignancy_flag AS malignancy,
    c.icd9_is_flag,c.icd10_is_flag,

    'Hb(g/dL)/RDW(%)'::text AS hrr_definition,
    b.hb_g_dl AS baseline_hemoglobin_g_dl,b.rdw_raw_value AS baseline_rdw_pct,b.hrr_raw AS baseline_hrr_raw,b.hrr AS baseline_hrr,b.hrr_valid_flag AS baseline_hrr_valid_flag,
    b.hb_offset_minutes AS baseline_hb_offset_minutes,b.rdw_offset_minutes AS baseline_rdw_offset_minutes,b.pair_offset_minutes AS baseline_cbc_offset_minutes,b.hb_rdw_time_difference_minutes AS baseline_hb_rdw_time_difference_minutes,b.same_offset_flag AS baseline_same_offset_flag,b.cbc_pairing_method AS baseline_cbc_pairing_method,b.hb_lab_id AS baseline_hb_lab_id,b.rdw_lab_id AS baseline_rdw_lab_id,b.hb_unit_rule AS baseline_hb_unit_rule,
    pi.hb_g_dl AS preicu_hemoglobin_g_dl,pi.rdw_raw_value AS preicu_rdw_pct,pi.hrr_raw AS preicu_hrr_raw,pi.hrr AS preicu_hrr,pi.hrr_valid_flag AS preicu_hrr_valid_flag,pi.pair_offset_minutes AS preicu_cbc_offset_minutes,
    p24.hb_g_dl AS first24_post_hemoglobin_g_dl,p24.rdw_raw_value AS first24_post_rdw_pct,p24.hrr_raw AS first24_post_hrr_raw,p24.hrr AS first24_post_hrr,p24.hrr_valid_flag AS first24_post_hrr_valid_flag,p24.pair_offset_minutes AS first24_post_cbc_offset_minutes,
    f.hb_g_dl AS first24_hemoglobin_g_dl,f.rdw_raw_value AS first24_rdw_pct,f.hrr_raw AS first24_hrr_raw,f.hrr AS first24_hrr,f.hrr_valid_flag AS first24_hrr_valid_flag,
    f.hb_offset_minutes AS first24_hb_offset_minutes,f.rdw_offset_minutes AS first24_rdw_offset_minutes,f.pair_offset_minutes AS first24_cbc_offset_minutes,f.hb_rdw_time_difference_minutes AS first24_hb_rdw_time_difference_minutes,f.same_offset_flag AS first24_same_offset_flag,f.cbc_pairing_method AS first24_cbc_pairing_method,f.hb_lab_id AS first24_hb_lab_id,f.rdw_lab_id AS first24_rdw_lab_id,f.hb_unit_rule AS first24_hb_unit_rule,
    (b.hb_g_dl*10.0)::double precision AS baseline_hemoglobin_g_l,(f.hb_g_dl*10.0)::double precision AS first24_hemoglobin_g_l,

    bc.serum_bicarbonate,bc.serum_bicarbonate_offset,bc.chemistry_total_co2,bc.chemistry_total_co2_offset,bc.bloodgas_hco3_proxy,bc.bloodgas_hco3_offset,bc.bloodgas_totalco2_proxy,bc.bloodgas_totalco2_offset,coalesce(bc.any_bicarbonate_proxy_flag,0) AS any_bicarbonate_proxy_flag,

    CASE WHEN c.hospitaladmitoffset BETWEEN -2880 AND 0 THEN (-c.hospitaladmitoffset/60.0)::numeric ELSE NULL END AS hospital_to_icu_hours,
    CASE WHEN c.hospitaladmitoffset BETWEEN -1440 AND 0 THEN 1 ELSE 0 END::int AS acute_entry_24h_flag,
    CASE WHEN c.hospitaladmitoffset BETWEEN -2880 AND 0 THEN 1 ELSE 0 END::int AS acute_entry_48h_flag,
    CASE WHEN c.hospitaladmitoffset BETWEEN -4320 AND 0 THEN 1 ELSE 0 END::int AS acute_entry_72h_flag,
    CASE WHEN lower(coalesce(c.unitdischargestatus,''))~'(expired|death|dead)' THEN 1 ELSE 0 END::int AS icu_mortality,
    CASE WHEN lower(coalesce(c.hospitaldischargestatus,''))~'(expired|death|dead)' THEN 1 ELSE 0 END::int AS hospital_mortality,
    CASE WHEN nullif(btrim(coalesce(c.hospitaldischargestatus,'')),'') IS NOT NULL THEN 1 ELSE 0 END::int AS hospital_outcome_known_flag,
    CASE WHEN lower(coalesce(c.unitdischargestatus,''))~'(expired|death|dead)' THEN c.unitdischargeoffset/60.0 ELSE NULL END::numeric AS icu_death_time_hours_from_icu,
    CASE WHEN lower(coalesce(c.hospitaldischargestatus,''))~'(expired|death|dead)' THEN c.hospitaldischargeoffset/60.0 ELSE NULL END::numeric AS hospital_death_time_hours_from_icu,
    CASE WHEN lower(coalesce(c.hospitaldischargestatus,''))~'(expired|death|dead)' AND c.hospitaldischargeoffset<=1440 THEN 1 ELSE 0 END::int AS death_24h_flag,
    CASE WHEN lower(coalesce(c.hospitaldischargestatus,''))~'(expired|death|dead)' AND c.hospitaldischargeoffset<=2880 THEN 1 ELSE 0 END::int AS death_48h_flag,
    CASE WHEN lower(coalesce(c.hospitaldischargestatus,''))~'(expired|death|dead)' AND c.hospitaldischargeoffset<=4320 THEN 1 ELSE 0 END::int AS death_72h_flag,
    CASE WHEN lower(coalesce(c.hospitaldischargestatus,''))~'(expired|death|dead)' AND c.hospitaldischargeoffset<=10080 THEN 1 ELSE 0 END::int AS death_7d_flag,

    s.gcs_total,s.gcs_worst_first24,s.gcs_source,s.sofa_score_estimated,s.sofa_complete_flag,s.sofa_source,s.apache_eyes,s.apache_motor,s.apache_verbal,s.apache_meds,s.apache_meanbp,s.apache_creatinine,s.apache_pao2,s.apache_fio2,s.apache_bilirubin,s.apache_vent,s.apache_urine,s.platelet_min,s.bilirubin_max,s.creatinine_max,s.map_worst_proxy,s.map_mean,s.map_n,s.any_norepinephrine_flag,s.any_epinephrine_flag,s.any_dopamine_flag,s.any_dobutamine_flag,s.any_vasopressin_flag,s.any_phenylephrine_flag,s.any_catecholamine_flag,s.pressor_available_flag,s.pressor_record_n,s.pressor_names,s.sofa_respiratory,s.sofa_coagulation,s.sofa_liver,s.sofa_cardiovascular,s.sofa_cns,s.sofa_renal,
    CASE WHEN s.sofa_score_estimated IS NOT NULL AND s.gcs_total IS NOT NULL THEN 1 ELSE 0 END::int AS severity_complete_flag,
    CASE WHEN s.apache_vent=1 THEN 1 ELSE 0 END::int AS mechanical_ventilation_flag,
    CASE WHEN s.any_catecholamine_flag=1 OR s.any_vasopressin_flag=1 THEN 1 ELSE 0 END::int AS vasopressor_flag,

    CASE WHEN c.age>=80 THEN 1 ELSE 0 END::int AS ich_score_age_component,
    CASE WHEN s.gcs_total IS NULL THEN NULL WHEN s.gcs_total BETWEEN 3 AND 4 THEN 2 WHEN s.gcs_total BETWEEN 5 AND 12 THEN 1 WHEN s.gcs_total BETWEEN 13 AND 15 THEN 0 ELSE NULL END::int AS ich_score_gcs_component,
    0::int AS ich_score_imaging_components_available_flag,0::int AS ich_score_complete_flag,
    'imaging volume, intraventricular hemorrhage and infratentorial location are not structured in eICU-CRD'::text AS ich_score_unavailable_reason,

    CASE WHEN c.primary_phenotype_eligible_flag=1 AND c.hospitaladmitoffset BETWEEN -2880 AND 0 AND b.hrr IS NOT NULL THEN 1 ELSE 0 END::int AS primary_c5_48h_admission_eligible_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1 AND c.hospitaladmitoffset BETWEEN -2880 AND 0
           AND pi.hrr IS NOT NULL THEN 1 ELSE 0 END::int AS primary_c5_48h_preicu_sensitivity_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1 AND c.hospitaladmitoffset BETWEEN -2880 AND 0 AND p24.hrr IS NOT NULL AND c.unitdischargeoffset>=1440 AND NOT (lower(coalesce(c.unitdischargestatus,''))~'(expired|death|dead)' AND c.unitdischargeoffset<=1440) THEN 1 ELSE 0 END::int AS primary_c5_48h_landmark_eligible_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1 AND b.hrr IS NOT NULL THEN 1 ELSE 0 END::int AS baseline_prognostic_eligible_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1 AND f.hrr IS NOT NULL AND c.unitdischargeoffset>=1440 AND NOT (lower(coalesce(c.unitdischargestatus,''))~'(expired|death|dead)' AND c.unitdischargeoffset<=1440) THEN 1 ELSE 0 END::int AS landmark24_prognostic_eligible_flag,
    CASE WHEN c.primary_phenotype_eligible_flag=1 AND f.hrr IS NOT NULL THEN 1 ELSE 0 END::int AS first24_prognostic_eligible_flag,
    c.primary_phenotype_eligible_flag
  FROM hrr_v22_1_eicu_cohort c
  LEFT JOIN hrr_v22_1_eicu_hospital_meta hm ON hm.hospitalid=c.hospitalid
  LEFT JOIN hrr_v22_1_eicu_hrr_baseline b USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_hrr_preicu pi USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_hrr_first24_post p24 USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_hrr_first24 f USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_bicarb bc USING(patientunitstayid)
  LEFT JOIN hrr_v22_1_eicu_severity s USING(patientunitstayid)
), h AS (
  SELECT j.*,
    count(*) OVER (PARTITION BY hospital_id)::int AS hospital_selected_n,
    count(*) FILTER (WHERE stroke_type=0) OVER (PARTITION BY hospital_id)::int AS hospital_nich_n,
    count(*) FILTER (WHERE stroke_type=0 AND other_nich_flag=1) OVER (PARTITION BY hospital_id)::int AS hospital_other_nich_n,
    count(*) FILTER (WHERE stroke_type=0 AND other_unspecified_only_flag=1) OVER (PARTITION BY hospital_id)::int AS hospital_other_unspecified_only_n,
    count(*) FILTER (WHERE stroke_type=0 AND hospital_mortality=1) OVER (PARTITION BY hospital_id)::int AS hospital_nich_deaths_n,
    count(*) FILTER (WHERE baseline_hrr IS NOT NULL) OVER (PARTITION BY hospital_id)::int AS hospital_baseline_hrr_n,
    count(*) FILTER (WHERE hospital_mortality=1) OVER (PARTITION BY hospital_id)::int AS hospital_hospital_deaths_n
  FROM j
), flow AS (
  SELECT count(*)::int AS selected_stays_n,
    count(DISTINCT patient_id)::int AS unique_patient_n,
    count(DISTINCT hospital_id)::int AS hospital_n,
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
  FROM h
)
SELECT h.*, flow.*,
  CASE WHEN hospital_nich_n>0 THEN hospital_other_nich_n::numeric/hospital_nich_n ELSE NULL END AS hospital_other_nich_share,
  CASE WHEN hospital_nich_n>0 THEN hospital_other_unspecified_only_n::numeric/hospital_nich_n ELSE NULL END AS hospital_p_unspec,
  CASE WHEN hospital_nich_n>=15 AND hospital_nich_deaths_n>=5 THEN 1 ELSE 0 END::int AS q3_hospital_eligible_flag
FROM h CROSS JOIN flow;

CREATE UNIQUE INDEX hrr_v22_1_eicu_final_stay_idx ON hrr_v22_1_eicu_final(icu_stay_id);
CREATE INDEX hrr_v22_1_eicu_final_hospital_idx ON hrr_v22_1_eicu_final(hospital_id);
ANALYZE hrr_v22_1_eicu_final;

/* HRR V22.1 uses Hb(g/dL)/RDW(%). Q6 imaging adjudication is intentionally outside this SQL. */
/* LAST result set = patient-level export. */
SELECT * FROM hrr_v22_1_eicu_final ORDER BY hospital_id, icu_stay_id;
