/*
===============================================================================
HRR V22.2 supplement S1 — eICU-CRD: ICU type, APACHE IVa and neurosurgical care
PostgreSQL 12+ | Navicat | export the LAST result grid as CSV (UTF-8)

Purpose (Clinical Epidemiology revision):
  1. ICU type (patient.unittype) for the hospital coding-specificity models
     (neuro ICU vs other ICU is the main untested confounder).
  2. APACHE IVa score, acute physiology score and APACHE-predicted hospital
     mortality, for (a) fuller severity adjustment and (b) benchmarking against
     an established ICU mortality model (initial-review comment 2).
  3. Neurosurgical / neurocritical procedures recorded in the treatment table
     and post-neurosurgery diagnosis strings (care-intensity proxy).

Link to the V22.1 export with: icu_stay_id = patientunitstayid.
The cohort here is a superset (all adult stays with any stroke/hemorrhage code
or string), so every V22.1 row finds a match.

Do NOT open the exported CSV in Excel before analysis (Excel rewrites dates
and code lists). Read it directly in Python/R.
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
    AND EXISTS (SELECT 1 FROM pg_class c WHERE c.relnamespace=n.oid AND c.relname='diagnosis')
  ORDER BY CASE WHEN n.nspname='eicu_crd' THEN 0 WHEN n.nspname='public' THEN 1 ELSE 2 END, n.nspname
  LIMIT 1;
  IF s IS NULL THEN RAISE EXCEPTION 'eICU patient/diagnosis tables not found'; END IF;
  PERFORM set_config('search_path', format('%I, pg_temp, public', s), false);
  RAISE NOTICE 'eICU schema: %', s;
END
$preflight$;

DROP TABLE IF EXISTS pg_temp.s1_cohort;
DROP TABLE IF EXISTS pg_temp.s1_apache;
DROP TABLE IF EXISTS pg_temp.s1_neurosurg;

/* 1. Superset cohort: adult stays with a stroke/hemorrhage code or string. */
CREATE TEMP TABLE s1_cohort ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT p.patientunitstayid
FROM patient p
JOIN diagnosis d ON d.patientunitstayid = p.patientunitstayid
WHERE (CASE WHEN btrim(coalesce(p.age,'')) LIKE '>%' THEN 90
            ELSE NULLIF(regexp_replace(coalesce(p.age,''),'[^0-9]','','g'),'')::int END) >= 18
  AND (
        coalesce(d.icd9code,'') ~* '(43[0-4]|I6[0-3])'
     OR lower(coalesce(d.diagnosisstring,'')) ~ '(stroke|hemorrhag|haemorrhag|hematoma|subarachnoid|intracerebral|cerebral infarct)'
  );
CREATE UNIQUE INDEX ON s1_cohort(patientunitstayid);
ANALYZE s1_cohort;

/* 2. APACHE IVa (one row per stay; -1 is eICU's missing code). */
CREATE TEMP TABLE s1_apache ON COMMIT PRESERVE ROWS AS
SELECT DISTINCT ON (a.patientunitstayid)
  a.patientunitstayid,
  a.apacheversion,
  NULLIF(NULLIF(to_jsonb(a)->>'apachescore',''),'-1')::numeric               AS apache_iva_score,
  NULLIF(NULLIF(to_jsonb(a)->>'acutephysiologyscore',''),'-1')::numeric      AS apache_iva_aps,
  CASE WHEN NULLIF(to_jsonb(a)->>'predictedhospitalmortality','')::numeric >= 0
       THEN NULLIF(to_jsonb(a)->>'predictedhospitalmortality','')::numeric END AS apache_iva_pred_hosp_mort,
  CASE WHEN NULLIF(to_jsonb(a)->>'predictedicumortality','')::numeric >= 0
       THEN NULLIF(to_jsonb(a)->>'predictedicumortality','')::numeric END     AS apache_iva_pred_icu_mort,
  to_jsonb(a)->>'actualhospitalmortality'                                     AS apache_actual_hosp_mort_text
FROM apachepatientresult a
JOIN s1_cohort c ON c.patientunitstayid = a.patientunitstayid
ORDER BY a.patientunitstayid,
         CASE WHEN a.apacheversion = 'IVa' THEN 0 WHEN a.apacheversion = 'IV' THEN 1 ELSE 2 END;
CREATE UNIQUE INDEX ON s1_apache(patientunitstayid);

/* 3. Neurosurgical / neurocritical procedures (treatment table) and
      post-neurosurgery diagnosis strings. Offsets are minutes from unit admission. */
CREATE TEMP TABLE s1_neurosurg ON COMMIT PRESERVE ROWS AS
WITH t AS (
  SELECT tr.patientunitstayid,
    max(CASE WHEN lower(coalesce(tr.treatmentstring,'')) ~ '(craniotomy|craniectomy|burr hole|evacuation of hematoma|hematoma evacuation)' THEN 1 ELSE 0 END)::int AS tx_craniotomy_any,
    max(CASE WHEN lower(coalesce(tr.treatmentstring,'')) ~ '(craniotomy|craniectomy|burr hole|evacuation of hematoma|hematoma evacuation)' AND tr.treatmentoffset <= 1440 THEN 1 ELSE 0 END)::int AS tx_craniotomy_24h,
    max(CASE WHEN lower(coalesce(tr.treatmentstring,'')) ~ '(ventriculostomy|external ventricular drain|ventricular drain|(^|[^a-z])evd([^a-z]|$))' THEN 1 ELSE 0 END)::int AS tx_evd_any,
    max(CASE WHEN lower(coalesce(tr.treatmentstring,'')) ~ '(icp monitor|intracranial pressure monitor)' THEN 1 ELSE 0 END)::int AS tx_icp_monitor_any,
    max(CASE WHEN lower(coalesce(tr.treatmentstring,'')) ~ '(coil|clip|aneurysm)' THEN 1 ELSE 0 END)::int AS tx_aneurysm_any,
    max(CASE WHEN lower(coalesce(tr.treatmentstring,'')) ~ '(thrombolytic|alteplase|tpa|thrombectomy)' THEN 1 ELSE 0 END)::int AS tx_reperfusion_any,
    count(*)::int AS treatment_rows_n
  FROM treatment tr
  JOIN s1_cohort c ON c.patientunitstayid = tr.patientunitstayid
  GROUP BY tr.patientunitstayid
), dx AS (
  SELECT d.patientunitstayid,
    max(CASE WHEN lower(coalesce(d.diagnosisstring,'')) ~ '(post-neurosurgery|post craniotomy|post-craniotomy)' THEN 1 ELSE 0 END)::int AS dx_post_neurosurgery_any
  FROM diagnosis d
  JOIN s1_cohort c ON c.patientunitstayid = d.patientunitstayid
  GROUP BY d.patientunitstayid
)
SELECT
  c.patientunitstayid,
  coalesce(t.tx_craniotomy_any,0)  AS tx_craniotomy_any,
  coalesce(t.tx_craniotomy_24h,0)  AS tx_craniotomy_24h,
  coalesce(t.tx_evd_any,0)         AS tx_evd_any,
  coalesce(t.tx_icp_monitor_any,0) AS tx_icp_monitor_any,
  coalesce(t.tx_aneurysm_any,0)    AS tx_aneurysm_any,
  coalesce(t.tx_reperfusion_any,0) AS tx_reperfusion_any,
  coalesce(t.treatment_rows_n,0)   AS treatment_rows_n,
  coalesce(dx.dx_post_neurosurgery_any,0) AS dx_post_neurosurgery_any
FROM s1_cohort c
LEFT JOIN t  ON t.patientunitstayid  = c.patientunitstayid
LEFT JOIN dx ON dx.patientunitstayid = c.patientunitstayid;
CREATE UNIQUE INDEX ON s1_neurosurg(patientunitstayid);

/* 4. Final export. */
SELECT
  p.patientunitstayid                         AS icu_stay_id,
  p.hospitalid                                AS hospital_id,
  p.unittype,
  CASE WHEN lower(coalesce(p.unittype,'')) LIKE '%neuro%' THEN 1 ELSE 0 END::int AS neuro_icu_flag,
  p.unitadmitsource,
  p.unitstaytype,
  p.hospitaladmitsource,
  p.unitvisitnumber,
  a.apacheversion,
  a.apache_iva_score,
  a.apache_iva_aps,
  a.apache_iva_pred_hosp_mort,
  a.apache_iva_pred_icu_mort,
  a.apache_actual_hosp_mort_text,
  CASE WHEN a.apache_iva_pred_hosp_mort IS NOT NULL THEN 1 ELSE 0 END::int AS apache_pred_available_flag,
  n.tx_craniotomy_any, n.tx_craniotomy_24h, n.tx_evd_any, n.tx_icp_monitor_any,
  n.tx_aneurysm_any, n.tx_reperfusion_any, n.treatment_rows_n, n.dx_post_neurosurgery_any,
  CASE WHEN n.treatment_rows_n > 0 THEN 1 ELSE 0 END::int AS treatment_table_used_flag
FROM s1_cohort c
JOIN patient p        ON p.patientunitstayid = c.patientunitstayid
LEFT JOIN s1_apache a ON a.patientunitstayid = c.patientunitstayid
LEFT JOIN s1_neurosurg n ON n.patientunitstayid = c.patientunitstayid
ORDER BY p.hospitalid, p.patientunitstayid;
