/*==============================================================================
 * CreateCohort.sql
 * Build the IPG study cohort from OMOP CDM tables
 *
 * Steps:
 *   0. Device model map
 *   1. (reserved)
 *   2. Match device exposure records
 *   3. QC checks
 *   4. Deduplicate same-day implant events
 *   5. Apply cohort restrictions
 *   6. Baseline conditions & drugs
 *   7. Attrition summary
 *============================================================================*/


/*--- 0. Device model map (edit this block) ---*/
IF OBJECT_ID('tempdb..#ipg_model', 'U') IS NOT NULL DROP TABLE #ipg_model;

SELECT CAST(concept_id AS INT)           AS concept_id,
       CAST(model_name AS VARCHAR(50))   AS model_name,
       CAST(channel_type AS VARCHAR(10)) AS channel_type
INTO #ipg_model
FROM (
              SELECT 42087050 AS concept_id, 'Activa PC'  AS model_name, 'dual'   AS channel_type
    UNION ALL SELECT 42087056,               'Activa SC',               'single'
    UNION ALL SELECT 42102989,               'Vercise PC',              'dual'
    UNION ALL SELECT 42094394,               'Infinity',                'dual'
    UNION ALL SELECT 42100618,               'Soletra',                 'single'
) m;


IF OBJECT_ID('tempdb..#ipg_source_pattern', 'U') IS NOT NULL DROP TABLE #ipg_source_pattern;

SELECT CAST(pattern AS VARCHAR(50))    AS pattern,
       CAST(model_name AS VARCHAR(50)) AS model_name
INTO #ipg_source_pattern
FROM (
              SELECT '%H3301106%' AS pattern, 'Activa PC'  AS model_name
    UNION ALL SELECT '%H3305006%',            'Activa PC'
    UNION ALL SELECT '%H3301206%',            'Activa SC'
    UNION ALL SELECT '%H3301027%',            'Vercise PC'
    UNION ALL SELECT '%H3301109%',            'Infinity'
    UNION ALL SELECT '%H3301006%',            'Soletra'
    UNION ALL SELECT '%H3302006%',            'Soletra'
    UNION ALL SELECT '%H3303006%',            'Soletra'    
) s;

SELECT m.model_name,
        m.channel_type,
        m.concept_id,
        c.concept_name,
        c.domain_id,
        c.vocabulary_id,
        c.concept_class_id,
        c.standard_concept,
        c.concept_code,
        c.invalid_reason
FROM #ipg_model m
LEFT JOIN @cdm_database_schema.concept c
      ON c.concept_id = m.concept_id
ORDER BY m.model_name;

/*--- 2. Match device exposure records ---*/
-- Concept-based match is primary; source-value match is a labelled fallback.
IF OBJECT_ID('tempdb..#device_raw', 'U') IS NOT NULL DROP TABLE #device_raw;

SELECT person_id,
		device_exposure_id,
		implant_date,
		model_name,
		match_type,
		match_priority,
		device_source_value
INTO #device_raw
FROM (
	SELECT de.person_id,
			de.device_exposure_id,
			de.device_exposure_start_date AS implant_date,
			m.model_name,
			CAST('concept' AS VARCHAR(20)) AS match_type,
			1 AS match_priority,
			de.device_source_value
	FROM @cdm_database_schema.DEVICE_EXPOSURE de
	INNER JOIN #ipg_model m
			ON m.concept_id = de.device_concept_id
			OR m.concept_id = de.device_source_concept_id

	UNION ALL 
	
	SELECT de.person_id,
			de.device_exposure_id,
			de.device_exposure_start_date AS implant_date,
			sp.model_name,
			CAST('source_value' AS VARCHAR(20)) AS match_type,
			2 AS match_priority,
			de.device_source_value
	FROM @cdm_database_schema.DEVICE_EXPOSURE de
	INNER JOIN #ipg_source_pattern sp
			ON de.device_source_value LIKE sp.pattern
) u
WHERE u.implant_date IS NOT NULL;



IF OBJECT_ID('tempdb..#device_all', 'U') IS NOT NULL DROP TABLE #device_all;

--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT person_id,
       device_exposure_id,
       implant_date,
       model_name,
       match_type
INTO #device_all
FROM (
    -- Keep best match per device_exposure_id
    SELECT r.*,
           ROW_NUMBER() OVER (PARTITION BY r.device_exposure_id
                              ORDER BY r.match_priority, r.model_name) AS rn
    FROM #device_raw r
) x
WHERE x.rn = 1;


/*--- 3. QC checks ---*/

SELECT match_type,
		COUNT(*) AS n_records,
		COUNT(DISTINCT person_id) AS n_persons
FROM #device_all
GROUP BY match_type;



SELECT r.device_exposure_id,
		COUNT(DISTINCT r.model_name) AS n_distinct_models,
		MIN(r.model_name) AS model_a,
		MAX(r.model_name) AS model_b,
		MIN(r.device_source_value) AS source_value_sample
FROM #device_raw r
GROUP BY r.device_exposure_id
HAVING COUNT (DISTINCT r.model_name) > 1;


SELECT r.model_name,
		r.device_source_value,
		COUNT(*) AS n_records
FROM #device_raw r
WHERE r.match_type = 'source_value'
GROUP BY r.model_name, r.device_source_value
ORDER BY r.model_name, n_records DESC;


SELECT de.DEVICE_SOURCE_VALUE,
		COUNT(*) AS n_records,
		COUNT(DISTINCT de.PERSON_ID) AS n_persons
FROM @cdm_database_schema.DEVICE_EXPOSURE de
WHERE de.device_source_value LIKE '%H33%'
	AND NOT EXISTS (SELECT 1 FROM #device_all d
					WHERE d.device_exposure_id = de.device_exposure_id)
GROUP BY de.device_source_value
ORDER BY n_persons DESC;


/*--- 4. Deduplicate same-day implant events & assign sequence ---*/

IF OBJECT_ID('tempdb..#implant_event', 'U') IS NOT NULL DROP TABLE #implant_event;

--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT person_id,
		implant_date,
		model_name,
		match_type,
		device_count
INTO #implant_event
FROM (
    SELECT d.person_id,
    		d.implant_date,
    		d.model_name,
    		d.match_type,
           ROW_NUMBER() OVER (PARTITION BY d.person_id, d.implant_date
                              ORDER BY CASE WHEN d.match_type = 'concept' THEN 1 ELSE 2 END,
                              			d.model_name) AS rn,
           -- Single-channel devices (Activa SC, Soletra): bilateral DBS requires
           -- 2 devices on the same day. Count same-model records to capture this.
           -- Multi-channel devices: same-day duplicates are data artifacts -> always 1.
           CASE WHEN d.model_name IN ('Activa SC', 'Soletra')
                THEN COUNT(*) OVER (PARTITION BY d.person_id, d.implant_date, d.model_name)
                ELSE 1
           END AS device_count
    FROM #device_all d
) x
WHERE x.rn = 1;


IF OBJECT_ID('tempdb..#implant_seq', 'U') IS NOT NULL DROP TABLE #implant_seq;

--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT person_id,
		implant_date,
		model_name,
		match_type,
		device_count,
		ROW_NUMBER() OVER (PARTITION BY person_id ORDER BY implant_date) AS implant_seq,
		DATEDIFF(DAY,
				 LAG(implant_date) OVER (PARTITION BY person_id ORDER BY implant_date),
				 implant_date) AS days_since_prev
INTO #implant_seq
FROM #implant_event;


SELECT implant_seq,
		COUNT(*) AS n_events,
		MIN(days_since_prev) AS min_gap,
		AVG(1.0 * days_since_prev) AS mean_gap,
		MAX(days_since_prev) AS max_gap
FROM #implant_seq
WHERE implant_seq >= 2
GROUP BY implant_seq
ORDER BY implant_seq;



/*--- 4b. Stable within-site pseudonymous key ---*/
-- study key so the two patient-level exports can be linked without person_id
IF OBJECT_ID('tempdb..#person_key', 'U') IS NOT NULL DROP TABLE #person_key;

--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT person_id,
		DENSE_RANK() OVER (ORDER BY person_id) AS person_key
INTO #person_key
FROM (SELECT DISTINCT person_id FROM #implant_seq) d;


/*--- 5. Apply cohort restrictions (staged, so attrition can be attributed) ---*/
-- 5a observation period, 5b study window, 5c prior observation (staged for attrition).
-- prior_obs_days is kept so the sensitivity cut can be applied in R.

/* 5a */
IF OBJECT_ID('tempdb..#qual_obs', 'U') IS NOT NULL DROP TABLE #qual_obs;

--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT s.person_id,
		s.implant_date AS index_date,
		s.model_name,
		s.match_type,
		op.observation_period_start_date,
		op.observation_period_end_date,
		DATEDIFF(DAY, op.observation_period_start_date, s.implant_date) AS prior_obs_days
INTO #qual_obs
FROM #implant_seq s
JOIN @cdm_database_schema.OBSERVATION_PERIOD op
	ON op.person_id = s.person_id
	AND s.implant_date >= op.observation_period_start_date
	AND s.implant_date <= op.observation_period_end_date
WHERE s.implant_seq = 1
;

/* 5b */
IF OBJECT_ID('tempdb..#qual_window', 'U') IS NOT NULL DROP TABLE #qual_window;

--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT *
INTO #qual_window
FROM #qual_obs
WHERE index_date >= CAST('@study_start_date' AS DATE)
	AND index_date <= CAST('@study_end_date' AS DATE)
;

/* 5c */
IF OBJECT_ID('tempdb..#qualified', 'U') IS NOT NULL DROP TABLE #qualified;

--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT *
INTO #qualified
FROM #qual_window
WHERE prior_obs_days >= @prior_observation_days
;


IF OBJECT_ID('tempdb..#qualified_person', 'U') IS NOT NULL DROP TABLE #qualified_person;

SELECT  q.*,
		k.person_key,
		dth.death_date,
		CASE p.gender_concept_id
			WHEN 8507 THEN 'Male'
			WHEN 8532 THEN 'Female'
			ELSE 'Unknown'
		END AS gender,
		YEAR(q.index_date) - p.year_of_birth AS age_at_index,
		CASE WHEN YEAR(q.index_date) - p.year_of_birth <20 THEN '0-19'
			 WHEN YEAR(q.index_date) - p.year_of_birth <30 THEN '20-29'
			 WHEN YEAR(q.index_date) - p.year_of_birth <40 THEN '30-39'
			 WHEN YEAR(q.index_date) - p.year_of_birth <50 THEN '40-49'
			 WHEN YEAR(q.index_date) - p.year_of_birth <60 THEN '50-59'
			 WHEN YEAR(q.index_date) - p.year_of_birth <70 THEN '60-69'
			 WHEN YEAR(q.index_date) - p.year_of_birth <80 THEN '70-79'
			 ELSE '80+'
		END AS age_group
INTO #qualified_person
FROM #qualified q
JOIN @cdm_database_schema.PERSON p
	ON p.person_id = q.person_id
JOIN #person_key k
	ON k.person_id = q.person_id
-- earliest death date per person, in case DEATH has duplicate rows
LEFT JOIN (SELECT person_id, MIN(death_date) AS death_date
           FROM @cdm_database_schema.DEATH
           GROUP BY person_id) dth
	ON dth.person_id = q.person_id;

/*--- Censoring ---*/
IF OBJECT_ID('tempdb..#followup', 'U') IS NOT NULL DROP TABLE #followup;

SELECT person_id,
       index_date,
       model_name,
       fu_end_date,
       DATEDIFF(DAY, index_date, fu_end_date) AS fu_days
INTO #followup
FROM (
    SELECT q.person_id,
           q.index_date,
           q.model_name,
           CASE
             WHEN d.death_date IS NOT NULL
                  AND d.death_date < q.observation_period_end_date
                  AND d.death_date < DATEADD(DAY, 365, q.index_date)
                  THEN d.death_date
             WHEN q.observation_period_end_date < DATEADD(DAY, 365, q.index_date)
                  THEN q.observation_period_end_date
             ELSE DATEADD(DAY, 365, q.index_date)
           END AS fu_end_date
    FROM #qualified q
    LEFT JOIN @cdm_database_schema.DEATH d
           ON d.person_id = q.person_id
) f
WHERE DATEDIFF(DAY, index_date, fu_end_date) > 0;   -- 추적 0일자는 제외
 
 
-- 추적 기간 분포 확인 (1년 미만 절단 비율 점검용)
SELECT model_name,
       COUNT(*)                   AS n,
       MIN(fu_days)               AS min_fu_days,
       AVG(1.0 * fu_days)         AS mean_fu_days,
       MAX(fu_days)               AS max_fu_days,
       SUM(CASE WHEN fu_days < 365 THEN 1 ELSE 0 END) AS n_censored_before_max_fu
FROM #followup
GROUP BY model_name
ORDER BY model_name;


/*---  Washout set ---*/
IF OBJECT_ID('tempdb..#cond_hist', 'U') IS NOT NULL DROP TABLE #cond_hist;
 
--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT DISTINCT
       q.person_id,
       q.model_name,
       co.condition_concept_id
INTO #cond_hist
FROM #qualified q
JOIN @cdm_database_schema.CONDITION_OCCURRENCE co
     ON co.person_id = q.person_id
    AND co.condition_start_date >= DATEADD(DAY, -365, q.index_date)
    AND co.condition_start_date <= q.index_date
WHERE co.condition_concept_id <> 0;

/*---  incidence ---*/
IF OBJECT_ID('tempdb..#cond_incident', 'U') IS NOT NULL DROP TABLE #cond_incident;
 
--HINT DISTRIBUTE_ON_KEY(person_id)
SELECT person_id,
       model_name,
       index_date,
       condition_concept_id,
       concept_name,
       first_event_date,
       time_to_event
INTO #cond_incident
FROM (
    SELECT f.person_id,
           f.model_name,
           f.index_date,
           co.condition_concept_id,
           c.concept_name,
           co.condition_start_date AS first_event_date,
           DATEDIFF(DAY, f.index_date, co.condition_start_date) AS time_to_event,
           ROW_NUMBER() OVER (PARTITION BY f.person_id, co.condition_concept_id
                              ORDER BY co.condition_start_date) AS rn
    FROM #followup f
    JOIN @cdm_database_schema.CONDITION_OCCURRENCE co
         ON co.person_id = f.person_id
        AND co.condition_start_date >  f.index_date
        AND co.condition_start_date <= f.fu_end_date
    JOIN @cdm_database_schema.CONCEPT c
         ON c.concept_id = co.condition_concept_id
    WHERE co.condition_concept_id <> 0
      AND NOT EXISTS (SELECT 1
                      FROM #cond_hist h
                      WHERE h.person_id           = f.person_id
                        AND h.condition_concept_id = co.condition_concept_id)
) x
WHERE x.rn = 1;
 
/*--- Incidence Rates ---*/

/* 5-1. 모델별 전체 분모 */
IF OBJECT_ID('tempdb..#fu_total', 'U') IS NOT NULL DROP TABLE #fu_total;
 
SELECT model_name,
       COUNT(*)           AS n_total,
       SUM(1.0 * fu_days) AS pd_total
INTO #fu_total
FROM #followup
GROUP BY model_name;
 
 
/* 5-2. 진단별 기왕력자 (분모에서 제외할 대상) */
IF OBJECT_ID('tempdb..#prior_by_model', 'U') IS NOT NULL DROP TABLE #prior_by_model;
 
SELECT h.model_name,
       h.condition_concept_id,
       COUNT(*)               AS n_prior,
       SUM(1.0 * f.fu_days)   AS pd_prior
INTO #prior_by_model
FROM #cond_hist h
JOIN #followup f
     ON f.person_id = h.person_id
GROUP BY h.model_name, h.condition_concept_id;
 
 
/* 5-3. 진단별 발생 건수 + 발생 이후 제거되는 person-day */
IF OBJECT_ID('tempdb..#inc_by_model', 'U') IS NOT NULL DROP TABLE #inc_by_model;
 
SELECT i.model_name,
       i.condition_concept_id,
       MIN(i.concept_name)                          AS concept_name,
       COUNT(*)                                     AS n_cases,
       SUM(1.0 * (f.fu_days - i.time_to_event))     AS pd_after_event,
       AVG(1.0 * i.time_to_event)                   AS mean_days_to_event
INTO #inc_by_model
FROM #cond_incident i
JOIN #followup f
     ON f.person_id = i.person_id
GROUP BY i.model_name, i.condition_concept_id;
 
 
/* 5-4. 모델별 발생률 */
IF OBJECT_ID('tempdb..#incidence_by_model', 'U') IS NOT NULL DROP TABLE #incidence_by_model;

SELECT t.model_name,
       i.condition_concept_id,
       i.concept_name,
       i.n_cases,
       t.n_total - COALESCE(p.n_prior, 0)                      AS n_at_risk,
       1.0 * i.n_cases
           / NULLIF(t.n_total - COALESCE(p.n_prior, 0), 0)     AS cumulative_incidence,
       (t.pd_total - COALESCE(p.pd_prior, 0) - i.pd_after_event) / 365.25
                                                               AS person_years,
       1000.0 * i.n_cases
           / NULLIF((t.pd_total - COALESCE(p.pd_prior, 0) - i.pd_after_event) / 365.25, 0)
                                                               AS rate_per_1000_py,
       i.mean_days_to_event
INTO #incidence_by_model
FROM #inc_by_model i
JOIN #fu_total t
     ON t.model_name = i.model_name
LEFT JOIN #prior_by_model p
     ON p.model_name          = i.model_name
    AND p.condition_concept_id = i.condition_concept_id
WHERE i.n_cases >= 0;


/* 5-5. 전체(모델 통합) 발생률 */
IF OBJECT_ID('tempdb..#incidence_overall', 'U') IS NOT NULL DROP TABLE #incidence_overall;

SELECT i.condition_concept_id,
       i.concept_name,
       i.n_cases,
       i.n_at_risk,
       1.0 * i.n_cases / NULLIF(i.n_at_risk, 0)                AS cumulative_incidence,
       i.person_years,
       1000.0 * i.n_cases / NULLIF(i.person_years, 0)          AS rate_per_1000_py
INTO #incidence_overall
FROM (
    SELECT ci.condition_concept_id,
           MIN(ci.concept_name)                             AS concept_name,
           COUNT(*)                                         AS n_cases,
           (SELECT COUNT(*) FROM #followup)
             - COALESCE((SELECT COUNT(*) FROM #cond_hist h
                         JOIN #followup f3 ON f3.person_id = h.person_id
                         WHERE h.condition_concept_id = ci.condition_concept_id), 0)
                                                            AS n_at_risk,
           ((SELECT SUM(1.0 * fu_days) FROM #followup)
             - COALESCE((SELECT SUM(1.0 * f2.fu_days)
                         FROM #cond_hist h2
                         JOIN #followup f2 ON f2.person_id = h2.person_id
                         WHERE h2.condition_concept_id = ci.condition_concept_id), 0)
             - SUM(1.0 * (f.fu_days - ci.time_to_event))) / 365.25
                                                            AS person_years
    FROM #cond_incident ci
    JOIN #followup f ON f.person_id = ci.person_id
    GROUP BY ci.condition_concept_id
) i
WHERE i.n_cases >= 0;


/*--- Attrition summary ---*/

SELECT 1 AS step_id, 'IPG records matched (deduplicated)' AS step_name,
       COUNT(DISTINCT person_id) AS person_cnt FROM #device_all
UNION ALL
SELECT 2, 'Same-day merged implant events',
       COUNT(DISTINCT person_id) FROM #implant_event
UNION ALL
SELECT 3, 'First implant only',
       COUNT(*) FROM #implant_seq WHERE implant_seq = 1
UNION ALL
SELECT 4, 'Qualified (obs period + 365d prior obs + study dates)',
       COUNT(*) FROM #qualified
UNION ALL
SELECT 5, 'With follow-up > 0 day (after censoring)',
       COUNT(*) FROM #followup
ORDER BY step_id;


SELECT  q.model_name,
		YEAR(q.index_date) AS index_year,
		COUNT(*) AS n_events
FROM #qualified q
GROUP BY q.model_name, YEAR(q.index_date)
ORDER BY q.model_name, index_year;


/*--- 6. Baseline characterization ---*/

SELECT q.model_name,
		COUNT(*) AS n,
		SUM(CASE WHEN p.gender_concept_id = 8532 THEN 1 ELSE 0 END) AS n_female,
		AVG(1.0 * (YEAR(q.index_date) - p.year_of_birth)) AS mean_age_at_index
FROM #qualified q
JOIN @cdm_database_schema.person p ON p.person_id = q.person_id
GROUP BY q.model_name
ORDER BY q.model_name;



-- 1-day pre-implant conditions by model

IF OBJECT_ID('tempdb..#baseline1', 'U') IS NOT NULL DROP TABLE #baseline1;

SELECT q.model_name,
		co.condition_concept_id,
		c.concept_name,
		COUNT(DISTINCT co.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT co.person_id)
			/ NULLIF((SELECT COUNT(*) FROM #qualified q2 WHERE q2.model_name = q.model_name), 0) AS proportion
INTO #baseline1
FROM #qualified q
JOIN @cdm_database_schema.condition_occurrence co
	ON co.person_id = q.person_id
	AND co.condition_start_date >= DATEADD(DAY, -1, q.index_date)
	AND co.condition_start_date < q.index_date
JOIN @cdm_database_schema.concept c ON c.concept_id = co.condition_concept_id
WHERE co.condition_concept_id <> 0
GROUP BY q.model_name, co.condition_concept_id, c.concept_name
ORDER BY q.model_name, n_persons DESC;


-- 7-day pre-implant conditions by model
IF OBJECT_ID('tempdb..#baseline7', 'U') IS NOT NULL DROP TABLE #baseline7;

SELECT q.model_name,
		co.condition_concept_id,
		c.concept_name,
		COUNT(DISTINCT co.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT co.person_id)
			/ NULLIF((SELECT COUNT(*) FROM #qualified q2 WHERE q2.model_name = q.model_name), 0) AS proportion
INTO #baseline7
FROM #qualified q
JOIN @cdm_database_schema.condition_occurrence co
	ON co.person_id = q.person_id
	AND co.condition_start_date >= DATEADD(DAY, -7, q.index_date)
	AND co.condition_start_date < q.index_date
JOIN @cdm_database_schema.concept c ON c.concept_id = co.condition_concept_id
WHERE co.condition_concept_id <> 0
GROUP BY q.model_name, co.condition_concept_id, c.concept_name
ORDER BY q.model_name, n_persons DESC;

-- 30-day pre-implant conditions by model
IF OBJECT_ID('tempdb..#baseline30', 'U') IS NOT NULL DROP TABLE #baseline30;

SELECT q.model_name,
		co.condition_concept_id,
		c.concept_name,
		COUNT(DISTINCT co.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT co.person_id)
			/ NULLIF((SELECT COUNT(*) FROM #qualified q2 WHERE q2.model_name = q.model_name), 0) AS proportion
INTO #baseline30
FROM #qualified q
JOIN @cdm_database_schema.condition_occurrence co
	ON co.person_id = q.person_id
	AND co.condition_start_date >= DATEADD(DAY, -30, q.index_date)
	AND co.condition_start_date < q.index_date
JOIN @cdm_database_schema.concept c ON c.concept_id = co.condition_concept_id
WHERE co.condition_concept_id <> 0
GROUP BY q.model_name, co.condition_concept_id, c.concept_name

ORDER BY q.model_name, n_persons DESC;



-- Pre-implant drugs (1/7/30-day windows)
IF OBJECT_ID('tempdb..#basedrug1', 'U') IS NOT NULL DROP TABLE #basedrug1;

SELECT de.drug_concept_id,
		c.concept_name,
		COUNT(DISTINCT de.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT de.person_id) / (SELECT COUNT(*) FROM #qualified) AS proportion
INTO #basedrug1
FROM #qualified q
JOIN @cdm_database_schema.drug_exposure de
	ON de.person_id = q.person_id
	AND de.drug_exposure_start_date >= DATEADD(DAY, -1, q.index_date)
	AND de.drug_exposure_start_date < q.index_date
JOIN @cdm_database_schema.concept c ON c.concept_id = de.drug_concept_id
GROUP BY de.drug_concept_id, c.concept_name

ORDER BY n_persons DESC;


IF OBJECT_ID('tempdb..#basedrug7', 'U') IS NOT NULL DROP TABLE #basedrug7;

SELECT de.drug_concept_id,
		c.concept_name,
		COUNT(DISTINCT de.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT de.person_id) / (SELECT COUNT(*) FROM #qualified) AS proportion
INTO #basedrug7
FROM #qualified q
JOIN @cdm_database_schema.drug_exposure de
	ON de.person_id = q.person_id
	AND de.drug_exposure_start_date >= DATEADD(DAY, -7, q.index_date)
	AND de.drug_exposure_start_date < q.index_date
JOIN @cdm_database_schema.concept c ON c.concept_id = de.drug_concept_id
GROUP BY de.drug_concept_id, c.concept_name

ORDER BY n_persons DESC;



IF OBJECT_ID('tempdb..#basedrug30', 'U') IS NOT NULL DROP TABLE #basedrug30;

SELECT de.drug_concept_id,
		c.concept_name,
		COUNT(DISTINCT de.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT de.person_id) / (SELECT COUNT(*) FROM #qualified) AS proportion
INTO #basedrug30
FROM #qualified q
JOIN @cdm_database_schema.drug_exposure de
	ON de.person_id = q.person_id
	AND de.drug_exposure_start_date >= DATEADD(DAY, -30, q.index_date)
	AND de.drug_exposure_start_date < q.index_date
JOIN @cdm_database_schema.concept c ON c.concept_id = de.drug_concept_id
GROUP BY de.drug_concept_id, c.concept_name

ORDER BY n_persons DESC;


-- Post-implant drugs (1/7/30-day windows)
IF OBJECT_ID('tempdb..#afterdrug1', 'U') IS NOT NULL DROP TABLE #afterdrug1;

SELECT de.drug_concept_id,
		c.concept_name,
		COUNT(DISTINCT de.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT de.person_id) / (SELECT COUNT(*) FROM #qualified) AS proportion
INTO #afterdrug1
FROM #qualified q
JOIN @cdm_database_schema.drug_exposure de
	ON de.person_id = q.person_id
	AND de.drug_exposure_start_date > q.index_date 
	AND de.drug_exposure_start_date <= DATEADD(DAY, 1, q.index_date)
JOIN @cdm_database_schema.concept c ON c.concept_id = de.drug_concept_id
GROUP BY de.drug_concept_id, c.concept_name

ORDER BY n_persons DESC;


IF OBJECT_ID('tempdb..#afterdrug7', 'U') IS NOT NULL DROP TABLE #afterdrug7;

SELECT de.drug_concept_id,
		c.concept_name,
		COUNT(DISTINCT de.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT de.person_id) / (SELECT COUNT(*) FROM #qualified) AS proportion
INTO #afterdrug7
FROM #qualified q
JOIN @cdm_database_schema.drug_exposure de
	ON de.person_id = q.person_id
	AND de.drug_exposure_start_date > q.index_date 
	AND de.drug_exposure_start_date <= DATEADD(DAY, 7, q.index_date)
JOIN @cdm_database_schema.concept c ON c.concept_id = de.drug_concept_id
GROUP BY de.drug_concept_id, c.concept_name

ORDER BY n_persons DESC;

IF OBJECT_ID('tempdb..#afterdrug30', 'U') IS NOT NULL DROP TABLE #afterdrug30;

SELECT de.drug_concept_id,
		c.concept_name,
		COUNT(DISTINCT de.person_id) AS n_persons,
		1.0 * COUNT(DISTINCT de.person_id) / (SELECT COUNT(*) FROM #qualified) AS proportion
INTO #afterdrug30
FROM #qualified q
JOIN @cdm_database_schema.drug_exposure de
	ON de.person_id = q.person_id
	AND de.drug_exposure_start_date > q.index_date 
	AND de.drug_exposure_start_date <= DATEADD(DAY, 30, q.index_date)
JOIN @cdm_database_schema.concept c ON c.concept_id = de.drug_concept_id
GROUP BY de.drug_concept_id, c.concept_name

ORDER BY n_persons DESC;
