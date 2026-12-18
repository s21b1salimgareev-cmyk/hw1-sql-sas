-- Schema definition for GTEx v8 Relational Database (PostgreSQL)
-- Homework 1: Bioinformatics Database Design & Analysis

DROP TABLE IF EXISTS expression CASCADE;
DROP TABLE IF EXISTS samples CASCADE;
DROP TABLE IF EXISTS genes CASCADE;
DROP TABLE IF EXISTS tissues CASCADE;
DROP TABLE IF EXISTS donors CASCADE;
DROP TABLE IF EXISTS platforms CASCADE;

-- 1. Donors Table
CREATE TABLE donors (
    donor_id VARCHAR(32) PRIMARY KEY,
    sex SMALLINT CHECK (sex IN (1, 2)), -- 1: Male, 2: Female
    age_bracket VARCHAR(16) NOT NULL,    -- e.g. '20-29', '60-69'
    death_classification SMALLINT CHECK (death_classification BETWEEN 0 AND 4) -- Hardy Scale
);

-- 2. Tissues Table
CREATE TABLE tissues (
    tissue_id VARCHAR(64) PRIMARY KEY,       -- e.g. 'Whole_Blood', 'Muscle_Skeletal'
    tissue_name VARCHAR(128) NOT NULL,
    tissue_site_detail VARCHAR(128)
);

-- 3. Sequencing Platforms Table
CREATE TABLE platforms (
    platform_id VARCHAR(64) PRIMARY KEY,
    platform_type VARCHAR(64) NOT NULL DEFAULT 'RNA-seq'
);

-- 4. Samples Table
CREATE TABLE samples (
    sample_id VARCHAR(64) PRIMARY KEY,
    donor_id VARCHAR(32) NOT NULL REFERENCES donors(donor_id) ON DELETE CASCADE,
    tissue_id VARCHAR(64) NOT NULL REFERENCES tissues(tissue_id) ON DELETE CASCADE,
    platform_id VARCHAR(64) REFERENCES platforms(platform_id) ON DELETE SET NULL
);

-- 5. Genes Table
CREATE TABLE genes (
    gene_id VARCHAR(32) PRIMARY KEY,    -- Ensembl ID, e.g., 'ENSG00000223972.5'
    gene_name VARCHAR(64) NOT NULL,     -- Symbol, e.g., 'DDX11L1'
    gene_type VARCHAR(64)               -- e.g., 'protein_coding', 'lincRNA'
);

-- 6. Expression Table (Facts Matrix)
CREATE TABLE expression (
    sample_id VARCHAR(64) REFERENCES samples(sample_id) ON DELETE CASCADE,
    gene_id VARCHAR(32) REFERENCES genes(gene_id) ON DELETE CASCADE,
    tpm REAL CHECK (tpm >= 0),
    read_counts INTEGER CHECK (read_counts >= 0),
    PRIMARY KEY (sample_id, gene_id)
);

-- Indexes for performance optimization on analytical queries
CREATE INDEX idx_samples_donor ON samples(donor_id);
CREATE INDEX idx_samples_tissue ON samples(tissue_id);
CREATE INDEX idx_expression_gene ON expression(gene_id);
CREATE INDEX idx_expression_sample ON expression(sample_id);
CREATE INDEX idx_expression_tpm ON expression(tpm DESC);
