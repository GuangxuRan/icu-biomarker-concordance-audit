/*
===============================================================================
HRR V26 — eICU-CRD sepsis cohort for the background replication rate
PostgreSQL 12+ | Navicat | export the LAST result grid as CSV (UTF-8)

Pairs with MIMIC_V26_sepsis_panel.sql. Do not open the export in Excel.

Cohort (one row per patient):
  - adults (>= 18 y; "> 89" coded as 90), first unit stay of the patient
    (ordered by hospital discharge year, health-system stay, unit visit number)
  - sepsis as the APACHE admission diagnosis (patient.apacheadmissiondx
    beginning with "Sepsis"), i.e. sepsis present at ICU admission
  - ICU admission within 48 h of hospital admission
  - stays with any stroke/intracranial hemorrhage code or string excluded
  - hospital discharge status known
Covariates copy the V22.1 stroke extraction: comorbidities from ICD tokens of
the diagnosis table plus the same text fallback; GCS = first nurse-charted
total in 0-24 h, else the APACHE component sum when not sedated; ventilation =
APACHE vent; vasopressor = any catecholamine or vasopressin infusion in 0-24 h.
Full severity: APACHE IVa acute physiology score. Laboratory-free severity:
non-laboratory APACHE day-1 inputs (as eICU_V25) to rebuild OASIS.
Laboratory values: closest to unit admission within -360..+360 min, same lab
names and plausibility limits as eICU_V23.

Running time: the nurse-charting GCS step reads nursecharting for the cohort
only; expect several minutes on a full eICU install.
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

DROP TABLE IF EXISTS pg_temp.v26e_cohort;
DROP TABLE IF EXISTS pg_temp.v26e_map;
DROP TABLE IF EXISTS pg_temp.v26e_lab;
DROP TABLE IF EXISTS pg_temp.v26e_dx;
DROP TABLE IF EXISTS pg_temp.v26e_gcs;

/* 1. Cohort. */
CREATE TEMP TABLE v26e_cohort ON COMMIT PRESERVE ROWS AS
WITH stroke AS (
  SELECT DISTINCT patientunitstayid
  FROM diagnosis
  WHERE coalesce(icd9code,'') ~* '(43[0-4]|I6[0-3])'
     OR lower(coalesce(diagnosisstring,'')) ~ '(stroke|hemorrhag|haemorrhag|hematoma|subarachnoid|intracerebral|cerebral infarct)'
), cand AS (
  SELECT p.*,
    CASE WHEN btrim(coalesce(p.age,'')) LIKE '>%' THEN 90
         ELSE NULLIF(regexp_replace(coalesce(p.age,''),'[^0-9]','','g'),'')::int END AS age_num,
    row_number() OVER (PARTITION BY p.uniquepid
                       ORDER BY p.hospitaldischargeyear, p.patienthealthsystemstayid, p.unitvisitnumber, p.patientunitstayid) AS rn
  FROM patient p
  WHERE lower(btrim(coalesce(p.apacheadmissiondx,''))) LIKE 'sepsis%'
)
SELECT c.patientunitstayid, c.uniquepid, c.hospitalid, c.unittype, c.gender, c.ethnicity, c.age_num,
       c.hospitaladmitoffset, c.hospitaldischargestatus, c.apacheadmissiondx
FROM cand c
LEFT JOIN stroke s ON s.patientunitstayid = c.patientunitstayid
WHERE c.rn = 1 AND c.age_num >= 18 AND s.patientunitstayid IS NULL
  AND -c.hospitaladmitoffset BETWEEN 0 AND 2880
  AND c.hospitaldischargestatus IN ('Alive','Expired');
CREATE UNIQUE INDEX ON v26e_cohort(patientunitstayid);
ANALYZE v26e_cohort;

/* 2. Laboratory map (identical to eICU_V23) and closest value within +/-6 h. */
CREATE TEMP TABLE v26e_map (labname text PRIMARY KEY, lab text, lo double precision, hi double precision) ON COMMIT PRESERVE ROWS;
INSERT INTO v26e_map VALUES
 ('wbc x 1000','wbc',0.1,500),('-polys','neut_pct',0,100),('-lymphs','lymph_pct',0,100),
 ('platelets x 1000','platelet',1,2000),('hgb','hgb',1,25),('rdw','rdw',5,40),
 ('glucose','glucose',10,2000),('albumin','albumin',0.5,7),('bun','bun',1,300),('creatinine','creatinine',0.1,30),
 ('sodium','sodium',90,200),('potassium','potassium',1,12),('chloride','chloride',50,160),
 ('bicarbonate','bicarbonate',2,60),('anion gap','anion_gap',-10,60),
 ('calcium','calcium',2,20),('lactate','lactate',0.1,30),('pt - inr','inr',0.5,20);

CREATE TEMP TABLE v26e_lab ON COMMIT PRESERVE ROWS AS
WITH r AS (
  SELECT l.patientunitstayid, m.lab, l.labresult::double precision AS v, l.labresultoffset::int AS off_min, l.labid
  FROM lab l
  JOIN v26e_cohort c ON c.patientunitstayid = l.patientunitstayid
  JOIN v26e_map m ON m.labname = lower(btrim(l.labname))
  WHERE l.labresult IS NOT NULL AND l.labresultoffset BETWEEN -360 AND 360
    AND l.labresult BETWEEN m.lo AND m.hi
), b AS (
  SELECT DISTINCT ON (patientunitstayid, lab) patientunitstayid, lab, v
  FROM r ORDER BY patientunitstayid, lab, abs(off_min), CASE WHEN off_min >= 0 THEN 0 ELSE 1 END, labid
)
SELECT patientunitstayid,
  max(v) FILTER (WHERE lab='wbc') AS wbc_6h,           max(v) FILTER (WHERE lab='neut_pct') AS neut_pct_6h,
  max(v) FILTER (WHERE lab='lymph_pct') AS lymph_pct_6h, max(v) FILTER (WHERE lab='platelet') AS platelet_6h,
  max(v) FILTER (WHERE lab='hgb') AS hgb_6h,           max(v) FILTER (WHERE lab='rdw') AS rdw_6h,
  max(v) FILTER (WHERE lab='glucose') AS glucose_6h,   max(v) FILTER (WHERE lab='albumin') AS albumin_6h,
  max(v) FILTER (WHERE lab='bun') AS bun_6h,           max(v) FILTER (WHERE lab='creatinine') AS creatinine_6h,
  max(v) FILTER (WHERE lab='sodium') AS sodium_6h,     max(v) FILTER (WHERE lab='potassium') AS potassium_6h,
  max(v) FILTER (WHERE lab='chloride') AS chloride_6h, max(v) FILTER (WHERE lab='bicarbonate') AS bicarbonate_6h,
  max(v) FILTER (WHERE lab='anion_gap') AS anion_gap_6h, max(v) FILTER (WHERE lab='calcium') AS calcium_6h,
  max(v) FILTER (WHERE lab='lactate') AS lactate_6h,   max(v) FILTER (WHERE lab='inr') AS inr_6h
FROM b GROUP BY patientunitstayid;
CREATE UNIQUE INDEX ON v26e_lab(patientunitstayid);

/* 3. Comorbidities: ICD tokens + text fallback, as in the V22.1 stroke extraction. */
CREATE TEMP TABLE v26e_dx ON COMMIT PRESERVE ROWS AS
WITH tok AS (
  SELECT d.patientunitstayid,
         CASE WHEN NULLIF(btrim(t.raw_token),'') IS NULL THEN NULL
              ELSE regexp_replace(upper(btrim(t.raw_token)),'[^A-Z0-9]','','g') END AS code_norm,
         lower(coalesce(d.diagnosisstring,'')) AS diagnosis_text
  FROM diagnosis d
  JOIN v26e_cohort c ON c.patientunitstayid = d.patientunitstayid
  LEFT JOIN LATERAL regexp_split_to_table(NULLIF(d.icd9code,''), '[,;|/]+') AS t(raw_token) ON TRUE
)
SELECT patientunitstayid,
  greatest(max(CASE WHEN code_norm ~ '^40[1-5]' OR code_norm ~ '^I1[0-6]' THEN 1 ELSE 0 END),
           max(CASE WHEN diagnosis_text ~ '(hypertension|hypertensive)' THEN 1 ELSE 0 END))::int AS hypertension,
  greatest(max(CASE WHEN code_norm ~ '^250' OR code_norm ~ '^E0[89]' OR code_norm ~ '^E1[0-3]' THEN 1 ELSE 0 END),
           max(CASE WHEN diagnosis_text ~ '(diabetes mellitus|diabetic)' THEN 1 ELSE 0 END))::int AS diabetes,
  greatest(max(CASE WHEN code_norm ~ '^4273' OR code_norm ~ '^I48' THEN 1 ELSE 0 END),
           max(CASE WHEN diagnosis_text ~ '(atrial fibrillation|atrial flutter)' THEN 1 ELSE 0 END))::int AS atrial_fibrillation,
  max(CASE WHEN code_norm ~ '^428' OR code_norm ~ '^I50' OR diagnosis_text ~ '(heart failure|cardiac failure)' THEN 1 ELSE 0 END)::int AS heart_failure,
  greatest(max(CASE WHEN code_norm ~ '^585' OR code_norm='586' OR code_norm ~ '^N18' OR code_norm='N19' THEN 1 ELSE 0 END),
           max(CASE WHEN diagnosis_text ~ '(chronic kidney disease|chronic renal disease|chronic renal failure|ckd)' THEN 1 ELSE 0 END))::int AS ckd,
  greatest(max(CASE WHEN code_norm ~ '^(490|491|492|496)' OR code_norm ~ '^J4[0-4]' THEN 1 ELSE 0 END),
           max(CASE WHEN diagnosis_text ~ '(chronic obstructive pulmonary disease|copd|emphysema|chronic bronchitis)' THEN 1 ELSE 0 END))::int AS copd,
  max(CASE WHEN code_norm ~ '^(14[0-9]|15[0-9]|16[0-9]|17[0-9]|18[0-9]|20[0-8])' OR code_norm ~ '^C[0-9]'
            OR diagnosis_text ~ '(malignant neoplasm|metastatic cancer|cancer)' THEN 1 ELSE 0 END)::int AS malignancy
FROM tok GROUP BY patientunitstayid;
CREATE UNIQUE INDEX ON v26e_dx(patientunitstayid);

/* 4. First nurse-charted GCS total in 0-24 h (as in V22.1). */
CREATE TEMP TABLE v26e_gcs ON COMMIT PRESERVE ROWS AS
SELECT patientunitstayid,
       (array_agg(gcs_value ORDER BY nursingchartoffset, nursingchartid) FILTER (WHERE gcs_value BETWEEN 3 AND 15))[1] AS gcs_first
FROM (
  SELECT n.patientunitstayid, n.nursingchartid, n.nursingchartoffset,
    CASE WHEN NULLIF(regexp_replace(coalesce(n.nursingchartvalue,''),'[^0-9.]','','g'),'') ~ '^[0-9]+([.][0-9]+)?$'
         THEN NULLIF(regexp_replace(coalesce(n.nursingchartvalue,''),'[^0-9.]','','g'),'')::numeric END AS gcs_value
  FROM nursecharting n JOIN v26e_cohort c ON c.patientunitstayid = n.patientunitstayid
  WHERE n.nursingchartoffset BETWEEN 0 AND 1440
    AND lower(coalesce(n.nursingchartcelltypevallabel,'')) ~ '(glasgow coma score|gcs)'
    AND lower(coalesce(n.nursingchartcelltypevalname,'')) !~ '(eyes|motor|verbal)'
) q
GROUP BY patientunitstayid;
CREATE UNIQUE INDEX ON v26e_gcs(patientunitstayid);

/* 5. Final row. */
WITH aps AS (
  SELECT DISTINCT ON (a.patientunitstayid) a.patientunitstayid,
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
  FROM apacheapsvar a JOIN v26e_cohort c ON c.patientunitstayid = a.patientunitstayid
  ORDER BY a.patientunitstayid, a.apacheapsvarid
), pred AS (
  SELECT DISTINCT ON (v.patientunitstayid) v.patientunitstayid,
    NULLIF(NULLIF(to_jsonb(v)->>'electivesurgery',''),'-1')::numeric AS apv_elective_surgery,
    NULLIF(NULLIF(to_jsonb(v)->>'oobventday1',''),'-1')::numeric     AS apv_vent_day1
  FROM apachepredvar v JOIN v26e_cohort c ON c.patientunitstayid = v.patientunitstayid
  ORDER BY v.patientunitstayid, v.apachepredvarid
), res AS (
  SELECT DISTINCT ON (r.patientunitstayid) r.patientunitstayid,
    NULLIF(NULLIF(to_jsonb(r)->>'acutephysiologyscore',''),'-1')::numeric       AS apache_iva_aps,
    NULLIF(NULLIF(to_jsonb(r)->>'apachescore',''),'-1')::numeric                AS apache_iva_score,
    NULLIF(NULLIF(to_jsonb(r)->>'predictedhospitalmortality',''),'-1')::numeric AS apache_iva_pred_hosp_mort
  FROM apachepatientresult r JOIN v26e_cohort c ON c.patientunitstayid = r.patientunitstayid
  WHERE r.apacheversion = 'IVa'
  ORDER BY r.patientunitstayid, r.apachepatientresultsid
), pressor AS (
  SELECT DISTINCT i.patientunitstayid
  FROM infusiondrug i JOIN v26e_cohort c ON c.patientunitstayid = i.patientunitstayid
  WHERE i.infusionoffset BETWEEN 0 AND 1440
    AND lower(i.drugname) ~ '(norepinephrine|noradrenaline|epinephrine|adrenaline|dopamine|dobutamine|vasopressin)'
)
SELECT
  c.patientunitstayid AS icu_stay_id, c.uniquepid AS patient_id, c.hospitalid AS hospital_id, c.unittype,
  c.apacheadmissiondx, c.age_num AS age,
  CASE WHEN lower(coalesce(c.gender,'')) = 'male' THEN 1 ELSE 0 END::int AS male_sex,
  CASE WHEN lower(coalesce(c.ethnicity,'')) ~ '^caucasian' THEN 1 ELSE 0 END::int AS white_race,
  CASE WHEN c.ethnicity IS NULL OR lower(c.ethnicity) ~ '(unknown|unable|declined|other)' THEN 1 ELSE 0 END::int AS race_unknown,
  coalesce(dx.hypertension,0) AS hypertension, coalesce(dx.diabetes,0) AS diabetes,
  coalesce(dx.atrial_fibrillation,0) AS atrial_fibrillation, coalesce(dx.heart_failure,0) AS heart_failure,
  coalesce(dx.ckd,0) AS ckd, coalesce(dx.copd,0) AS copd, coalesce(dx.malignancy,0) AS malignancy,
  CASE WHEN g.gcs_first BETWEEN 3 AND 15 THEN g.gcs_first
       WHEN aps.aps_gcs_unable_meds = 0 AND aps.aps_gcs_eyes BETWEEN 1 AND 4 AND aps.aps_gcs_motor BETWEEN 1 AND 6
            AND aps.aps_gcs_verbal BETWEEN 1 AND 5 THEN aps.aps_gcs_eyes + aps.aps_gcs_motor + aps.aps_gcs_verbal END::numeric AS gcs_total,
  CASE WHEN aps.aps_vent = 1 THEN 1 ELSE 0 END::int AS mechanical_ventilation_flag,
  (pressor.patientunitstayid IS NOT NULL)::int AS vasopressor_flag,
  res.apache_iva_aps, res.apache_iva_score, res.apache_iva_pred_hosp_mort,
  -c.hospitaladmitoffset AS preicu_los_minutes,
  aps.aps_intubated, aps.aps_vent, aps.aps_dialysis, aps.aps_gcs_eyes, aps.aps_gcs_motor, aps.aps_gcs_verbal,
  aps.aps_gcs_unable_meds, aps.aps_urine_ml_24h, aps.aps_temperature_c, aps.aps_resp_rate, aps.aps_heart_rate, aps.aps_mean_bp,
  pred.apv_elective_surgery, pred.apv_vent_day1,
  CASE WHEN c.hospitaldischargestatus = 'Expired' THEN 1 ELSE 0 END::int AS hospital_mortality,
  l.wbc_6h, l.neut_pct_6h, l.lymph_pct_6h, l.platelet_6h, l.hgb_6h, l.rdw_6h, l.glucose_6h, l.albumin_6h,
  l.bun_6h, l.creatinine_6h, l.sodium_6h, l.potassium_6h, l.chloride_6h, l.bicarbonate_6h,
  l.anion_gap_6h, l.calcium_6h, l.lactate_6h, l.inr_6h
FROM v26e_cohort c
LEFT JOIN v26e_dx dx ON dx.patientunitstayid = c.patientunitstayid
LEFT JOIN v26e_gcs g ON g.patientunitstayid = c.patientunitstayid
LEFT JOIN aps        ON aps.patientunitstayid = c.patientunitstayid
LEFT JOIN pred       ON pred.patientunitstayid = c.patientunitstayid
LEFT JOIN res        ON res.patientunitstayid = c.patientunitstayid
LEFT JOIN pressor    ON pressor.patientunitstayid = c.patientunitstayid
LEFT JOIN v26e_lab l ON l.patientunitstayid = c.patientunitstayid
ORDER BY c.patientunitstayid;
