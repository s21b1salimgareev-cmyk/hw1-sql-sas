-- =====================================================================
-- GTEx v8 PostgreSQL Analytical SQL Queries (Homework 1 - Step 1.5)
-- Database: gtex_db | Schema: public
-- =====================================================================

-- ---------------------------------------------------------------------
-- Query 1: Top 20 Most Highly Expressed Genes Overall
-- Calculates average and maximum TPM for each gene across all samples.
-- ---------------------------------------------------------------------
SELECT 
    g.gene_id,
    g.gene_name,
    g.gene_type,
    ROUND(AVG(e.tpm)::numeric, 3) AS avg_tpm,
    ROUND(MAX(e.tpm)::numeric, 3) AS max_tpm,
    COUNT(DISTINCT e.sample_id) AS sample_count
FROM expression e
JOIN genes g ON e.gene_id = g.gene_id
GROUP BY g.gene_id, g.gene_name, g.gene_type
ORDER BY avg_tpm DESC
LIMIT 20;


-- ---------------------------------------------------------------------
-- Query 2: Gene Expression Variability within Tissue
-- Calculates Standard Deviation (STD) and Coefficient of Variation (CV)
-- to identify highly variable genes in Muscle_Skeletal.
-- ---------------------------------------------------------------------
SELECT 
    t.tissue_name,
    g.gene_name,
    ROUND(AVG(e.tpm)::numeric, 3) AS mean_tpm,
    ROUND(STDDEV(e.tpm)::numeric, 3) AS std_tpm,
    ROUND((STDDEV(e.tpm) / NULLIF(AVG(e.tpm), 0))::numeric, 4) AS cv_expression
FROM expression e
JOIN samples s ON e.sample_id = s.sample_id
JOIN tissues t ON s.tissue_id = t.tissue_id
JOIN genes g ON e.gene_id = g.gene_id
WHERE t.tissue_id = 'Muscle_Skeletal'
GROUP BY t.tissue_name, g.gene_id, g.gene_name
HAVING AVG(e.tpm) > 1.0  -- Filter out noise / low expression
ORDER BY cv_expression DESC
LIMIT 20;


-- ---------------------------------------------------------------------
-- Query 3: Median Expression per Tissue (PERCENTILE_CONT Window Aggregation)
-- Computes the exact median TPM value for genes grouped by tissue.
-- ---------------------------------------------------------------------
SELECT 
    t.tissue_id,
    t.tissue_name,
    g.gene_name,
    PERCENTILE_CONT(0.5) WITHIN GROUP (ORDER BY e.tpm) AS median_tpm,
    ROUND(AVG(e.tpm)::numeric, 3) AS mean_tpm,
    COUNT(e.sample_id) AS total_samples
FROM expression e
JOIN samples s ON e.sample_id = s.sample_id
JOIN tissues t ON s.tissue_id = t.tissue_id
JOIN genes g ON e.gene_id = g.gene_id
GROUP BY t.tissue_id, t.tissue_name, g.gene_id, g.gene_name
ORDER BY t.tissue_id, median_tpm DESC;


-- ---------------------------------------------------------------------
-- Query 4: Sex Differential Expression Analysis for a Specific Gene
-- Compares expression levels between Male (1) and Female (2) donors.
-- ---------------------------------------------------------------------
SELECT 
    g.gene_name,
    CASE d.sex 
        WHEN 1 THEN 'Male'
        WHEN 2 THEN 'Female'
        ELSE 'Unknown'
    END AS donor_sex,
    COUNT(DISTINCT d.donor_id) AS donor_count,
    ROUND(AVG(e.tpm)::numeric, 3) AS avg_tpm,
    ROUND(STDDEV(e.tpm)::numeric, 3) AS std_tpm,
    ROUND(MEDIAN(e.tpm)::numeric, 3) AS median_tpm
FROM expression e
JOIN samples s ON e.sample_id = s.sample_id
JOIN donors d ON s.donor_id = d.donor_id
JOIN genes g ON e.gene_id = g.gene_id
WHERE g.gene_name = 'GENE_1' OR g.gene_name LIKE 'ENSG%'
GROUP BY g.gene_name, d.sex
ORDER BY g.gene_name, donor_sex;


-- ---------------------------------------------------------------------
-- Query 5: Sample Ranking within Tissue using Window Functions (DENSE_RANK)
-- Ranks samples by gene expression level inside each tissue.
-- ---------------------------------------------------------------------
WITH RankedExpression AS (
    SELECT 
        t.tissue_name,
        g.gene_name,
        s.sample_id,
        s.donor_id,
        e.tpm,
        DENSE_RANK() OVER (
            PARTITION BY t.tissue_id, g.gene_id 
            ORDER BY e.tpm DESC
        ) AS expression_rank
    FROM expression e
    JOIN samples s ON e.sample_id = s.sample_id
    JOIN tissues t ON s.tissue_id = t.tissue_id
    JOIN genes g ON e.gene_id = g.gene_id
)
SELECT *
FROM RankedExpression
WHERE expression_rank <= 5
ORDER BY tissue_name, gene_name, expression_rank;


-- ---------------------------------------------------------------------
-- Query 6: Tissue-Specific Gene Identification
-- Finds genes where expression in one tissue is significantly higher 
-- than the average across all other tissues (Tissue Specificity Score).
-- ---------------------------------------------------------------------
WITH TissueAvg AS (
    SELECT 
        g.gene_id,
        g.gene_name,
        s.tissue_id,
        AVG(e.tpm) AS tissue_avg_tpm
    FROM expression e
    JOIN samples s ON e.sample_id = s.sample_id
    JOIN genes g ON e.gene_id = g.gene_id
    GROUP BY g.gene_id, g.gene_name, s.tissue_id
),
GlobalAvg AS (
    SELECT 
        gene_id,
        AVG(tissue_avg_tpm) AS global_avg_tpm
    FROM TissueAvg
    GROUP BY gene_id
)
SELECT 
    ta.tissue_id,
    ta.gene_name,
    ROUND(ta.tissue_avg_tpm::numeric, 3) AS tissue_avg_tpm,
    ROUND(ga.global_avg_tpm::numeric, 3) AS global_avg_tpm,
    ROUND((ta.tissue_avg_tpm / NULLIF(ga.global_avg_tpm, 0))::numeric, 2) AS specificity_fold_change
FROM TissueAvg ta
JOIN GlobalAvg ga ON ta.gene_id = ga.gene_id
WHERE ta.tissue_avg_tpm > 5.0 AND (ta.tissue_avg_tpm / NULLIF(ga.global_avg_tpm, 0)) > 2.0
ORDER BY specificity_fold_change DESC
LIMIT 20;


-- ---------------------------------------------------------------------
-- Query 7: Cross-Analysis: Age Bracket, Platform, and Read Counts
-- Evaluates expression and read count metrics across donor age groups.
-- ---------------------------------------------------------------------
SELECT 
    d.age_bracket,
    p.platform_id,
    COUNT(DISTINCT s.sample_id) AS total_samples,
    ROUND(AVG(e.tpm)::numeric, 3) AS mean_tpm,
    ROUND(AVG(e.read_counts)::numeric, 0) AS mean_read_counts,
    ROUND(CORR(e.tpm, e.read_counts)::numeric, 4) AS tpm_count_correlation
FROM expression e
JOIN samples s ON e.sample_id = s.sample_id
JOIN donors d ON s.donor_id = d.donor_id
LEFT JOIN platforms p ON s.platform_id = p.platform_id
GROUP BY d.age_bracket, p.platform_id
ORDER BY d.age_bracket;
