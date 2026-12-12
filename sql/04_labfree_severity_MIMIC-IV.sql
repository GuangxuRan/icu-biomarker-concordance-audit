/*
===============================================================================
HRR V25 — MIMIC-IV: OASIS components (laboratory-free severity)
PostgreSQL 12+ | Navicat | export the result grid as CSV (UTF-8)

OASIS (Johnson 2013) uses no laboratory value. The total is already in the
V22.2 S1 export; this query adds its components and raw inputs (age, pre-ICU
stay, GCS, heart rate, mean BP, respiratory rate, temperature, urine output,
ventilation, elective surgery) so that the same cross-fitted lab-free
physiology model can be built in MIMIC-IV and eICU-CRD.

Requires the mimic-code concept mimiciv_derived.oasis (present in your DB).
One row per ICU stay of an admission that carries a stroke/hemorrhage code.
Link to the V22.1 export with: icu_stay_id = stay_id.
===============================================================================
*/

SET statement_timeout = 0;

WITH stroke_adm AS (
  SELECT DISTINCT d.hadm_id
  FROM mimiciv_hosp.diagnoses_icd d
  WHERE (d.icd_version = 9  AND btrim(d.icd_code) ~ '^43[0-4]')
     OR (d.icd_version = 10 AND btrim(d.icd_code) ~ '^I6[0-3]')
)
SELECT o.stay_id AS icu_stay_id, o.*
FROM mimiciv_derived.oasis o
JOIN mimiciv_icu.icustays i ON i.stay_id = o.stay_id
JOIN stroke_adm s           ON s.hadm_id = i.hadm_id
ORDER BY o.stay_id;
