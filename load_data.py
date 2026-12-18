#!/usr/bin/env python3
"""
ETL script for loading GTEx v8 data into PostgreSQL database.

Features:
  - Memory-optimized streaming chunk processing (prevents OOM / zsh killed).
  - Robust sanitization of integers and strings (converts NaN to NULL to avoid smallint out of range).
  - Support for custom files or synthetic --demo data.

Usage:
  python load_data.py --sample-meta GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt \
                      --donor-meta GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt \
                      --tpm GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz \
                      --counts GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz \
                      --gene-chunk 500

  # Test run on first 1000 genes:
  python load_data.py --sample-meta GTEx_Analysis_v8_Annotations_SampleAttributesDS.txt \
                      --donor-meta GTEx_Analysis_v8_Annotations_SubjectPhenotypesDS.txt \
                      --tpm GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_tpm.gct.gz \
                      --counts GTEx_Analysis_2017-06-05_v8_RNASeQCv1.1.9_gene_reads.gct.gz \
                      --limit-genes 1000

  # Synthetic Demo mode:
  python load_data.py --demo
"""

import sys
import os
import argparse
import gzip
import logging
import gc
import pandas as pd
import numpy as np
import psycopg2
from psycopg2.extras import execute_values

logging.basicConfig(
    level=logging.INFO,
    format='%(asctime)s [%(levelname)s] %(message)s',
    handlers=[logging.StreamHandler(sys.stdout)]
)

def clean_int(val):
    if pd.isna(val) or val is None or str(val).strip() in ('', 'nan', 'NaN', 'None', 'NA'):
        return None
    try:
        return int(float(val))
    except (ValueError, TypeError):
        return None

def clean_str(val):
    if pd.isna(val) or val is None:
        return None
    s = str(val).strip()
    return s if s and s.lower() not in ('nan', 'none', 'na') else None

def get_db_connection(args):
    """Establishes connection to PostgreSQL database."""
    try:
        conn = psycopg2.connect(
            host=args.db_host,
            port=args.db_port,
            dbname=args.db_name,
            user=args.db_user,
            password=args.db_password
        )
        conn.autocommit = False
        logging.info("Successfully connected to PostgreSQL database.")
        return conn
    except Exception as e:
        logging.error(f"Database connection failed: {e}")
        sys.exit(1)

def generate_demo_data(num_donors=10, num_tissues=5, num_genes=50):
    """Generates a small realistic synthetic GTEx dataset for testing."""
    logging.info("Generating synthetic GTEx v8 demo dataset...")
    
    tissues = [
        ("Whole_Blood", "Whole Blood", "Blood"),
        ("Muscle_Skeletal", "Muscle - Skeletal", "Muscle"),
        ("Brain_Cortex", "Brain - Cortex", "Brain"),
        ("Liver", "Liver", "Liver"),
        ("Lung", "Lung", "Lung")
    ][:num_tissues]
    
    tissue_df = pd.DataFrame(tissues, columns=['tissue_id', 'tissue_name', 'tissue_site_detail'])
    
    donors = []
    for i in range(1, num_donors + 1):
        donor_id = f"GTEX-{1000 + i:04d}"
        sex = np.random.choice([1, 2])
        age = np.random.choice(['20-29', '30-39', '40-49', '50-59', '60-69'])
        hardy = np.random.choice([0, 1, 2, 3, 4])
        donors.append((donor_id, sex, age, hardy))
    donor_df = pd.DataFrame(donors, columns=['donor_id', 'sex', 'age_bracket', 'death_classification'])
    
    platforms = pd.DataFrame([
        ("Illumina_HiSeq_2000", "RNA-seq"),
        ("Illumina_HiSeq_4000", "RNA-seq")
    ], columns=['platform_id', 'platform_type'])
    
    samples = []
    for d_id in donor_df['donor_id']:
        for t_id in tissue_df['tissue_id']:
            s_id = f"{d_id}-{t_id[:4]}-SM-DEMO"
            plat_id = np.random.choice(platforms['platform_id'])
            samples.append((s_id, d_id, t_id, plat_id))
    sample_df = pd.DataFrame(samples, columns=['sample_id', 'donor_id', 'tissue_id', 'platform_id'])
    
    gene_types = ['protein_coding', 'lincRNA', 'miRNA', 'pseudogene']
    genes = []
    for i in range(1, num_genes + 1):
        g_id = f"ENSG{i:011d}.1"
        g_name = f"GENE_{i}"
        g_type = np.random.choice(gene_types)
        genes.append((g_id, g_name, g_type))
    gene_df = pd.DataFrame(genes, columns=['gene_id', 'gene_name', 'gene_type'])
    
    sample_ids = sample_df['sample_id'].tolist()
    gene_ids = gene_df['gene_id'].tolist()
    
    tpm_data = np.random.exponential(scale=15.0, size=(len(gene_ids), len(sample_ids)))
    tpm_df = pd.DataFrame(tpm_data, columns=sample_ids)
    tpm_df.insert(0, 'Description', gene_df['gene_name'].values)
    tpm_df.insert(0, 'Name', gene_ids)
    
    count_data = (tpm_data * np.random.uniform(50, 200, size=(len(gene_ids), len(sample_ids)))).astype(int)
    count_df = pd.DataFrame(count_data, columns=sample_ids)
    count_df.insert(0, 'Description', gene_df['gene_name'].values)
    count_df.insert(0, 'Name', gene_ids)
    
    return donor_df, tissue_df, platforms, sample_df, gene_df, tpm_df, count_df

def load_metadata(conn, donor_df, tissue_df, platform_df, sample_df, gene_df):
    """Loads metadata tables into PostgreSQL with batch transactions and data sanitization."""
    logging.info("Loading metadata tables into PostgreSQL...")
    cursor = conn.cursor()
    
    try:
        # 1. Tissues
        tissue_records = tissue_df.to_dict('records')
        sql_tissues = """
            INSERT INTO tissues (tissue_id, tissue_name, tissue_site_detail)
            VALUES %s
            ON CONFLICT (tissue_id) DO UPDATE 
            SET tissue_name = EXCLUDED.tissue_name, tissue_site_detail = EXCLUDED.tissue_site_detail;
        """
        execute_values(cursor, sql_tissues, [
            (clean_str(r['tissue_id']), clean_str(r['tissue_name']), clean_str(r['tissue_site_detail']))
            for r in tissue_records
        ])
        logging.info(f"Loaded {len(tissue_records)} tissues.")
        
        # 2. Donors
        donor_records = donor_df.to_dict('records')
        sql_donors = """
            INSERT INTO donors (donor_id, sex, age_bracket, death_classification)
            VALUES %s
            ON CONFLICT (donor_id) DO UPDATE 
            SET sex = EXCLUDED.sex, age_bracket = EXCLUDED.age_bracket, death_classification = EXCLUDED.death_classification;
        """
        execute_values(cursor, sql_donors, [
            (clean_str(r['donor_id']), clean_int(r['sex']), clean_str(r['age_bracket']), clean_int(r['death_classification']))
            for r in donor_records
        ])
        logging.info(f"Loaded {len(donor_records)} donors.")
        
        # 3. Platforms
        plat_records = platform_df.to_dict('records')
        sql_platforms = """
            INSERT INTO platforms (platform_id, platform_type)
            VALUES %s
            ON CONFLICT (platform_id) DO UPDATE SET platform_type = EXCLUDED.platform_type;
        """
        execute_values(cursor, sql_platforms, [
            (clean_str(r['platform_id']), clean_str(r['platform_type']))
            for r in plat_records
        ])
        logging.info(f"Loaded {len(plat_records)} platforms.")

        # 4. Samples
        sample_records = sample_df.to_dict('records')
        sql_samples = """
            INSERT INTO samples (sample_id, donor_id, tissue_id, platform_id)
            VALUES %s
            ON CONFLICT (sample_id) DO NOTHING;
        """
        execute_values(cursor, sql_samples, [
            (clean_str(r['sample_id']), clean_str(r['donor_id']), clean_str(r['tissue_id']), clean_str(r['platform_id']))
            for r in sample_records
        ])
        logging.info(f"Loaded {len(sample_records)} samples.")
        
        # 5. Genes
        if gene_df is not None and not gene_df.empty:
            gene_records = gene_df.to_dict('records')
            sql_genes = """
                INSERT INTO genes (gene_id, gene_name, gene_type)
                VALUES %s
                ON CONFLICT (gene_id) DO UPDATE SET gene_name = EXCLUDED.gene_name, gene_type = EXCLUDED.gene_type;
            """
            execute_values(cursor, sql_genes, [
                (clean_str(r['gene_id']), clean_str(r['gene_name']), clean_str(r['gene_type']))
                for r in gene_records
            ])
            logging.info(f"Loaded {len(gene_records)} genes.")
        
        conn.commit()
        logging.info("Metadata tables successfully committed.")
        
    except Exception as e:
        conn.rollback()
        logging.error(f"Error loading metadata: {e}")
        raise e
    finally:
        cursor.close()

def parse_metadata_files(sample_meta_path, donor_meta_path):
    """Parses real GTEx v8 metadata files and extracts dataframes."""
    logging.info("Parsing GTEx metadata files...")
    
    # Donors
    if donor_meta_path and os.path.exists(donor_meta_path):
        d_raw = pd.read_csv(donor_meta_path, sep='\t')
        donor_df = pd.DataFrame({
            'donor_id': d_raw['SUBJID'],
            'sex': d_raw['SEX'],
            'age_bracket': d_raw['AGE'],
            'death_classification': d_raw['DTHHRDY'] if 'DTHHRDY' in d_raw.columns else None
        })
    else:
        donor_df = pd.DataFrame(columns=['donor_id', 'sex', 'age_bracket', 'death_classification'])

    # Samples & Tissues
    s_raw = pd.read_csv(sample_meta_path, sep='\t')
    
    # Tissues
    tissues_raw = s_raw[['SMTSD', 'SMTS']].drop_duplicates().dropna(subset=['SMTSD'])
    tissue_df = pd.DataFrame({
        'tissue_id': tissues_raw['SMTSD'].str.replace(' ', '_').str.replace('-', '_'),
        'tissue_name': tissues_raw['SMTSD'],
        'tissue_site_detail': tissues_raw['SMTS']
    }).drop_duplicates(subset=['tissue_id'])
    
    # Platforms
    plat_raw = s_raw['SMAFRZE'].dropna().unique() if 'SMAFRZE' in s_raw.columns else ['RNA-seq']
    platform_df = pd.DataFrame({
        'platform_id': [clean_str(p) for p in plat_raw],
        'platform_type': ['RNA-seq'] * len(plat_raw)
    }).drop_duplicates(subset=['platform_id'])

    # Samples
    s_raw['tissue_id'] = s_raw['SMTSD'].str.replace(' ', '_').str.replace('-', '_')
    s_raw['donor_id'] = s_raw['SAMPID'].apply(lambda x: '-'.join(str(x).split('-')[:2]) if pd.notna(x) else None)
    s_raw['platform_id'] = s_raw['SMAFRZE'] if 'SMAFRZE' in s_raw.columns else 'RNA-seq'
    
    sample_df = pd.DataFrame({
        'sample_id': s_raw['SAMPID'],
        'donor_id': s_raw['donor_id'],
        'tissue_id': s_raw['tissue_id'],
        'platform_id': s_raw['platform_id']
    }).dropna(subset=['sample_id', 'tissue_id'])
    
    return donor_df, tissue_df, platform_df, sample_df

def process_gct_streaming(conn, tpm_path, counts_path, gene_chunk_size=500, limit_genes=None, batch_size=10000):
    """
    Streams large GTEx GCT files in chunks of genes to prevent Out-Of-Memory errors.
    """
    logging.info(f"Processing expression matrix in streaming chunks (chunk size: {gene_chunk_size} genes)...")
    
    def get_file_handle(path):
        return gzip.open(path, 'rt') if path.endswith('.gz') else open(path, 'rt')

    # Detect header offset
    with get_file_handle(tpm_path) as f:
        line1 = f.readline()
        skip_rows = 2 if line1.startswith('#') else 0

    tpm_reader = pd.read_csv(tpm_path, sep='\t', skiprows=skip_rows, chunksize=gene_chunk_size, nrows=limit_genes)
    counts_reader = pd.read_csv(counts_path, sep='\t', skiprows=skip_rows, chunksize=gene_chunk_size, nrows=limit_genes) if counts_path else None

    cursor = conn.cursor()
    sql_gene = """
        INSERT INTO genes (gene_id, gene_name, gene_type)
        VALUES %s
        ON CONFLICT (gene_id) DO UPDATE SET gene_name = EXCLUDED.gene_name;
    """
    sql_expr = """
        INSERT INTO expression (sample_id, gene_id, tpm, read_counts)
        VALUES %s
        ON CONFLICT (sample_id, gene_id) DO UPDATE 
        SET tpm = EXCLUDED.tpm, read_counts = EXCLUDED.read_counts;
    """

    total_genes_processed = 0
    total_expr_inserted = 0

    try:
        while True:
            try:
                tpm_chunk = next(tpm_reader)
            except StopIteration:
                break
                
            count_chunk = next(counts_reader) if counts_reader else None

            # 1. Extract & Insert Genes for this chunk
            gene_records = [
                (clean_str(r['Name']), clean_str(r['Description']), 'protein_coding')
                for r in tpm_chunk[['Name', 'Description']].to_dict('records')
            ]
            execute_values(cursor, sql_gene, gene_records)

            # 2. Melt TPM chunk
            tpm_long = tpm_chunk.melt(id_vars=['Name', 'Description'], var_name='sample_id', value_name='tpm')
            tpm_long.rename(columns={'Name': 'gene_id'}, inplace=True)

            if count_chunk is not None:
                count_long = count_chunk.melt(id_vars=['Name', 'Description'], var_name='sample_id', value_name='read_counts')
                count_long.rename(columns={'Name': 'gene_id'}, inplace=True)
                merged = pd.merge(tpm_long, count_long[['gene_id', 'sample_id', 'read_counts']], on=['gene_id', 'sample_id'], how='left')
            else:
                merged = tpm_long
                merged['read_counts'] = None

            # 3. Insert Expression records
            merged['tpm'] = merged['tpm'].round(4)
            expr_records = [
                (clean_str(r['sample_id']), clean_str(r['gene_id']), float(r['tpm']) if not pd.isna(r['tpm']) else 0.0, clean_int(r['read_counts']))
                for r in merged[['sample_id', 'gene_id', 'tpm', 'read_counts']].to_dict('records')
            ]

            for i in range(0, len(expr_records), batch_size):
                sub_batch = expr_records[i:i + batch_size]
                execute_values(cursor, sql_expr, sub_batch, page_size=batch_size)

            conn.commit()

            total_genes_processed += len(tpm_chunk)
            total_expr_inserted += len(expr_records)
            logging.info(f"Processed {total_genes_processed} genes ({total_expr_inserted} expression measurements inserted)...")

            # Clean memory
            del tpm_chunk, tpm_long, merged, expr_records
            if count_chunk is not None:
                del count_chunk, count_long
            gc.collect()

        logging.info(f"Streaming ETL complete! Total genes: {total_genes_processed}, Total expression rows: {total_expr_inserted}.")

    except Exception as e:
        conn.rollback()
        logging.error(f"Error during streaming expression processing: {e}")
        raise e
    finally:
        cursor.close()

def main():
    parser = argparse.ArgumentParser(description="Load GTEx v8 dataset into PostgreSQL database.")
    parser.add_argument("--db-host", default=os.getenv("DB_HOST", "localhost"), help="PostgreSQL Host")
    parser.add_argument("--db-port", default=int(os.getenv("DB_PORT", 5432)), type=int, help="PostgreSQL Port")
    parser.add_argument("--db-name", default=os.getenv("DB_NAME", "gtex_db"), help="Database Name")
    parser.add_argument("--db-user", default=os.getenv("DB_USER", "gtex_user"), help="Database User")
    parser.add_argument("--db-password", default=os.getenv("DB_PASSWORD", "gtex_password"), help="Database Password")
    
    parser.add_argument("--sample-meta", help="Path to GTEx SampleAttributesDS file")
    parser.add_argument("--donor-meta", help="Path to GTEx SubjectPhenotypesDS file")
    parser.add_argument("--tpm", help="Path to GTEx gene TPM matrix (.gct / .gct.gz)")
    parser.add_argument("--counts", help="Path to GTEx gene read counts matrix (.gct / .gct.gz)")
    parser.add_argument("--batch-size", default=10000, type=int, help="Batch insertion size")
    parser.add_argument("--gene-chunk", default=500, type=int, help="Number of genes per streaming chunk")
    parser.add_argument("--limit-genes", type=int, help="Limit number of genes to process (for testing)")
    parser.add_argument("--demo", action="store_true", help="Generate and load synthetic GTEx v8 demo data")
    
    args = parser.parse_args()
    
    if args.demo or not (args.tpm and args.sample_meta):
        logging.info("Demo mode active or no input files provided. Running with synthetic GTEx dataset...")
        donor_df, tissue_df, platform_df, sample_df, gene_df, tpm_df, count_df = generate_demo_data()
        conn = get_db_connection(args)
        try:
            load_metadata(conn, donor_df, tissue_df, platform_df, sample_df, gene_df)
            # Load synthetic expression batch
            cursor = conn.cursor()
            tpm_long = tpm_df.melt(id_vars=['Name', 'Description'], var_name='sample_id', value_name='tpm')
            count_long = count_df.melt(id_vars=['Name', 'Description'], var_name='sample_id', value_name='read_counts')
            merged = pd.merge(tpm_long, count_long[['Name', 'sample_id', 'read_counts']], on=['Name', 'sample_id'])
            merged.rename(columns={'Name': 'gene_id'}, inplace=True)
            records = [
                (clean_str(r['sample_id']), clean_str(r['gene_id']), float(r['tpm']), clean_int(r['read_counts']))
                for r in merged.to_dict('records')
            ]
            sql_expr = "INSERT INTO expression (sample_id, gene_id, tpm, read_counts) VALUES %s ON CONFLICT DO NOTHING;"
            execute_values(cursor, sql_expr, records)
            conn.commit()
            cursor.close()
            logging.info("Demo ETL completed successfully!")
        finally:
            conn.close()
    else:
        donor_df, tissue_df, platform_df, sample_df = parse_metadata_files(args.sample_meta, args.donor_meta)
        conn = get_db_connection(args)
        try:
            load_metadata(conn, donor_df, tissue_df, platform_df, sample_df, gene_df=None)
            process_gct_streaming(conn, args.tpm, args.counts, gene_chunk_size=args.gene_chunk, limit_genes=args.limit_genes, batch_size=args.batch_size)
            logging.info("Full GTEx v8 ETL Pipeline completed successfully!")
        finally:
            conn.close()

if __name__ == "__main__":
    main()
