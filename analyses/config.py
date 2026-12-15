"""
Shared configuration for the GBA1 rs3115534 NULISA pQTL analyses.

Every notebook in this folder imports this file. Edit the paths below (or set the
matching environment variables) to point at your own copies of the data.
No individual-level data and no cloud bucket paths are stored in this repository.

GP2 data can be requested through AMP PD (https://amp-pd.org).
"""

import os
from pathlib import Path

import pandas as pd

# ------------------------------------------------------------------------------
# 1. Paths (edit these or set the environment variables)
# ------------------------------------------------------------------------------
# Working directory where all intermediate and output files are written
BASE_DIR = Path(os.environ.get("NULISA_BASE_DIR", "/path/to/NULISA_RERUN"))

# Folder with the raw NULISA NPQ exports from Alamar (one CSV per plate run)
NPQ_DIR = Path(os.environ.get("NULISA_NPQ_DIR", BASE_DIR / "raw_npq"))

# GP2 release files: the GP2 sample master key and the GP2 carrier report
GP2_FILES_DIR = Path(os.environ.get("GP2_FILES_DIR", "/path/to/GP2_FILES"))
GP2_MASTER_KEY = GP2_FILES_DIR / os.environ.get("GP2_MASTER_KEY_FILE", "GP2_master_key_R13.csv")
GP2_CARRIER_REPORT = GP2_FILES_DIR / os.environ.get("GP2_CARRIER_REPORT_FILE", "GP2_carrier_report_R13.csv")

# Local mount points for the GP2 release 13 AFR genotype data
# (imputed NeuroBooster Array genotypes and WGS PLINK2 files)
GP2_IMPUTED_AFR_DIR = Path(os.environ.get("GP2_IMPUTED_AFR_DIR", "/path/to/gp2_release13/imputed_genotypes/AFR"))
GP2_WGS_AFR_DIR = Path(os.environ.get("GP2_WGS_AFR_DIR", "/path/to/gp2_release13/wgs/plink/AFR"))

# PLINK 2 executable
PLINK2 = os.environ.get("PLINK2", "plink2")

# Local-only QC exclusion list (GP2IDs). This file is individual-level and is
# NOT part of the repository; see local_config/qc_exclusions_TEMPLATE.csv
QC_EXCLUSIONS_FILE = Path(os.environ.get(
    "QC_EXCLUSIONS_FILE",
    Path(__file__).resolve().parent.parent / "local_config" / "qc_exclusions.csv",
))

# Sub-folders created inside BASE_DIR
GENO_DIR = BASE_DIR / "genotypes"      # APOE and rs3115534 extractions
COHORT_DIR = BASE_DIR / "cohorts"      # merged per-cohort tables
RESULTS_DIR = BASE_DIR / "results"     # summary statistics (aggregate only)
FIG_DIR = BASE_DIR / "figures"         # individual and combined figure panels

for _d in (GENO_DIR, COHORT_DIR, RESULTS_DIR, FIG_DIR):
    _d.mkdir(parents=True, exist_ok=True)

# ------------------------------------------------------------------------------
# 2. Variants
# ------------------------------------------------------------------------------
RS3115534_ID = "chr1:155235878:G:T"            # GBA1 rs3115534 (hg38), G = risk allele
APOE_SNPS = ["chr19:44908684:T:C",             # rs429358
             "chr19:44908822:C:T"]             # rs7412

# ------------------------------------------------------------------------------
# 3. Cohorts
# ------------------------------------------------------------------------------
# name           : label used in figures and the manuscript
# run            : NULISA plate run ID
# npq_file       : raw NPQ export inside NPQ_DIR
# prefix         : prefix for every file written for this cohort
# key_col        : master-key column matched to the ID parsed from SampleName
# id_rule        : how the GP2 ID is parsed from the NULISA SampleName
COHORTS = {
    "TraPCAf": dict(run="P136", npq_file="NULISA_TRAPCAF_P136_NPQ.csv",
                    prefix="NULISA_P136_TRAPCAF", key_col="sample_id",
                    id_rule="strip_p", panel="A"),
    "IPDGCAF-NG": dict(run="P061", npq_file="NULISA_IPDGCAF_P061_NPQ.csv",
                       prefix="NULISA_P061_IPDGCAF", key_col="clinical_id",
                       id_rule="extract_pdlag", panel="B"),
    "Nigeria-PD": dict(run="P143", npq_file="NULISA_NIGERIAPD_P143_NPQ.csv",
                       prefix="NULISA_P143_NIGERIAPD", key_col="clinical_id",
                       id_rule="strip_pl", panel="C"),
}
COHORT_ORDER = list(COHORTS)


def cohort_file(cohort, stage):
    """Path of a per-cohort table.

    stage:
      'merged'       NPQ + GP2 master key                        (00)
      'annotated'    + rs3115534 and APOE genotypes             (02)
      'analysis'     + APOE4 discordant samples removed          (04)
    """
    return COHORT_DIR / f"{COHORTS[cohort]['prefix']}_{stage}.csv"


# ------------------------------------------------------------------------------
# 4. Shared helpers
# ------------------------------------------------------------------------------
PROTEIN_COLS = ["Target", "UniProtID", "ProteinName", "SampleQC", "targetLOD_NPQ", "NPQ"]
SEX_MAP = {"F": "Female", "Xx": "Female", "M": "Male", "Xy": "Male"}


def load_cohort(cohort, stage="analysis"):
    return pd.read_csv(cohort_file(cohort, stage), low_memory=False)


def sample_level(df):
    """One row per sample, protein columns dropped (the 'sample tracking sheet')."""
    cols = [c for c in PROTEIN_COLS if c in df.columns]
    return df.drop(columns=cols).drop_duplicates(subset=["SampleName"]).sort_values("SampleName")


def gba_rows(df):
    """GCase (GBA1) rows with a valid rs3115534 genotype (0, 1, 2 risk alleles)."""
    out = df[df["Target"].astype(str).str.upper().str.contains("GBA")].copy()
    out["rs3115534_genotype"] = pd.to_numeric(out["rs3115534_genotype"], errors="coerce")
    out = out[out["rs3115534_genotype"].isin([0, 1, 2])].copy()
    out["rs3115534_genotype"] = out["rs3115534_genotype"].astype(float)
    out["age"] = pd.to_numeric(out["age"], errors="coerce")
    return out


def clean_sex(series):
    return series.astype(str).str.strip().str.capitalize().replace(SEX_MAP)


def load_qc_exclusions():
    """Return {cohort: [GP2IDs]} from the local-only exclusion file (empty if absent)."""
    excl = {c: [] for c in COHORTS}
    if QC_EXCLUSIONS_FILE.exists():
        tab = pd.read_csv(QC_EXCLUSIONS_FILE)
        for c, ids in tab.groupby("cohort")["GP2ID"]:
            excl.setdefault(c, []).extend(ids.astype(str).tolist())
    else:
        print(f"NOTE: no QC exclusion file found at {QC_EXCLUSIONS_FILE}; no samples will be removed.")
    return excl


def print_versions():
    """Print software versions (for the README software table)."""
    import platform
    import importlib
    print(f"python      {platform.python_version()}")
    for mod in ["pandas", "numpy", "scipy", "statsmodels", "seaborn", "matplotlib", "PIL"]:
        try:
            m = importlib.import_module(mod)
            print(f"{mod:<11} {getattr(m, '__version__', '?')}")
        except ImportError:
            pass
