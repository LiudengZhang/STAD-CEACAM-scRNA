"""Central path configuration for this project.
All scripts should import paths from this module.
"""

import os
from pathlib import Path

PROJECT_ROOT = Path(__file__).parent.parent
RAW_INPUTS = Path(os.environ.get(
    "STAD_RAW_INPUTS", PROJECT_ROOT / "01_Raw_Inputs"))
PREPARATION = Path(os.environ.get(
    "STAD_PREPARED_INPUTS", PROJECT_ROOT / "02_Preparation_for_Panels"))
FINAL_PANELS = PROJECT_ROOT / "03_Final_Panels"

H5AD_DIR = RAW_INPUTS / "01_H5AD"

B_CELLS_H5AD = H5AD_DIR / "B_cells.h5ad"
DC_CELLS_H5AD = H5AD_DIR / "DC_cells.h5ad"
ENDOTHELIAL_H5AD = H5AD_DIR / "Endothelial.h5ad"
EPITHELIAL_H5AD = H5AD_DIR / "Epithelial.h5ad"
FIBROBLAST_H5AD = H5AD_DIR / "Fibroblast.h5ad"
MOMAC_H5AD = H5AD_DIR / "MoMac.h5ad"
NEUTROPHILS_H5AD = H5AD_DIR / "Neutrophils.h5ad"
NK_CELLS_H5AD = H5AD_DIR / "NK_cells.h5ad"
PERICYTE_H5AD = H5AD_DIR / "Pericyte.h5ad"
TCD4_H5AD = H5AD_DIR / "TCD4.h5ad"
TCD8_H5AD = H5AD_DIR / "TCD8.h5ad"

FULL_DATASET_H5AD = H5AD_DIR / "full_dataset.h5ad"


EXTERNAL_DIR = RAW_INPUTS / "02_External"

BULK_DIR = EXTERNAL_DIR / "Bulk"
TIGER_DIR = BULK_DIR / "PRJEB25780_Tiger"
TIGER_EXPR = TIGER_DIR / "expression_matrix.txt"
TIGER_META = TIGER_DIR / "metadata_with_purity.tsv"

TCGA_DIR = BULK_DIR / "TCGA_STAD"
TCGA_CLINICAL = TCGA_DIR / "02_Raw_Data" / "Clinical" / "TCGA_STAD_clinical_data.tsv"
TCGA_RAW_DIR = TCGA_DIR / "02_Raw_Data" / "Gene_Expression" / "FPKM" / "raw_files"

SINGLE_CELL_DIR = EXTERNAL_DIR / "Single_Cell"
KUMAR_DIR = SINGLE_CELL_DIR / "GSE183904_Kumar"
LINGHUA_DIR = SINGLE_CELL_DIR / "GSE239676_Linghua"

SPATIAL_EXT_DIR = EXTERNAL_DIR / "Spatial"
KOREAN_GUT_DIR = SPATIAL_EXT_DIR / "GSE251950_Korean_Gut"
GSE246011_DIR = SPATIAL_EXT_DIR / "GSE246011"

IHC_DIR = RAW_INPUTS / "02_IHC_Raw"
IHC_THUMBNAILS = IHC_DIR / "Thumbnails"


DEG_DIR = PREPARATION / "DEG"
DEG_PRE_DIR = DEG_DIR / "pre"
DEG_POST_DIR = DEG_DIR / "post"

GSEA_DIR = PREPARATION / "GSEA"
GSEA_PRE_DIR = GSEA_DIR / "pre"
GSEA_POST_DIR = GSEA_DIR / "post"
NFKB_RANKINGS_CSV = GSEA_DIR / "nfkb_rankings_13types_ttest_reproduce.csv"

SCENIC_DIR = PREPARATION / "SCENIC"
SCENIC_AUCELL = SCENIC_DIR / "aucell_matrix.h5ad"
SCENIC_REGULONS = SCENIC_DIR / "regulons.csv"

NICHENET_DIR = PREPARATION / "NicheNet"
LIGAND_ACTIVITIES_RAW = NICHENET_DIR / "c3mac_ligand_activities_raw.csv"
LIGAND_ACTIVITIES_AGG = NICHENET_DIR / "c3mac_ligand_activities_aggregated.csv"

SPATIAL_DIR = PREPARATION / "Spatial"
SPATIAL_CEACAM_DIR = SPATIAL_DIR / "CEACAM_Deconvolution"
SPATIAL_SPOT_DATA = SPATIAL_CEACAM_DIR / "spot_data.csv"
SPATIAL_MIXED_MODEL = SPATIAL_CEACAM_DIR / "mixed_model_results.csv"
SPATIAL_REGION_COMPARISON = SPATIAL_CEACAM_DIR / "region_comparison.csv"
SPATIAL_DECONV_MATRICES = SPATIAL_CEACAM_DIR / "deconvolution_matrices"
SPATIAL_DISTRIBUTION_RESULTS = SPATIAL_DIR / "spatial_distribution_results.csv"

NMF_DIR = PREPARATION / "NMF"
NMF_PER_SAMPLE = NMF_DIR / "per_sample_nmf"
NMF_INTERMEDIATE = NMF_DIR / "intermediate"

TIGER_BAYESPRISM_DIR = PREPARATION / "BayesPrism"
TIGER_BAYESPRISM_EPI = TIGER_BAYESPRISM_DIR / "bayesprism_epithelial_expression.tsv"
TIGER_BAYESPRISM_FRAC = TIGER_BAYESPRISM_DIR / "bayesprism_fractions.tsv"

TCGA_BAYESPRISM_DIR = PREPARATION / "BayesPrism_TCGA"
TCGA_BAYESPRISM_EPI = TCGA_BAYESPRISM_DIR / "tcga_bayesprism_epithelial_expression.tsv"
TCGA_BULK_TUMOR_ONLY = TCGA_BAYESPRISM_DIR / "tcga_bulk_counts_tumor_only.tsv"

PREP_OUTPUTS = PREPARATION / "outputs"

FIG4_PREP = PREP_OUTPUTS / "Figure_04"
FIG4_MODULE_PROPORTIONS = FIG4_PREP / "module_proportions.csv"
FIG4_CLINICAL_METADATA = FIG4_PREP / "clinical_metadata.csv"
FIG4_MOMAC_FOLDCHANGE = FIG4_PREP / "momac_foldchange_bootstrap_ci.csv"
FIG4_EXTERNAL_LINGHUA = FIG4_PREP / "external_validation" / "linghua_mac3_proportions.csv"
FIG4_EXTERNAL_KUMAR = FIG4_PREP / "external_validation" / "kumar_mac3_proportions.csv"

SHARED_CODE = PROJECT_ROOT / "00_Config" / "shared"

CELL_TYPE_H5AD = {
    "B_cells": B_CELLS_H5AD,
    "DC_cells": DC_CELLS_H5AD,
    "Endothelial": ENDOTHELIAL_H5AD,
    "Epithelial": EPITHELIAL_H5AD,
    "Fibroblast": FIBROBLAST_H5AD,
    "MoMac": MOMAC_H5AD,
    "Neutrophils": NEUTROPHILS_H5AD,
    "NK_cells": NK_CELLS_H5AD,
    "Pericyte": PERICYTE_H5AD,
    "TCD4": TCD4_H5AD,
    "TCD8": TCD8_H5AD,
}

def get_h5ad(cell_type: str) -> Path:
    """Get h5ad path for a cell type."""
    if cell_type not in CELL_TYPE_H5AD:
        raise ValueError(f"Unknown cell type: {cell_type}. Available: {list(CELL_TYPE_H5AD.keys())}")
    return CELL_TYPE_H5AD[cell_type]


DEG_CELL_TYPES = [
    "B_cells", "DC_cells", "Endothelial_cells", "Epithelial", "Fibroblast",
    "Mast_cells", "MoMac", "Neutrophils", "NK_cells", "Pericyte",
    "Plasma_cells", "TCD4_cells", "TCD8_cells",
]

def get_deg(cell_type: str, comparison: str = "post") -> Path:
    """Get MAST DEG CSV path for a cell type and comparison."""
    d = DEG_PRE_DIR if comparison == "pre" else DEG_POST_DIR
    return d / f"{cell_type}_mast_deg.csv"

HALLMARK_GMT = PROJECT_ROOT / "00_Reference" / "MSigDB_Hallmark_2020.gmt"

NEW_ANALYSES = PROJECT_ROOT / "04_Revision_Analyses"

REVISED_PANELS = FINAL_PANELS

MAIN_FIGURES = REVISED_PANELS

ANALYSIS_PANELS = REVISED_PANELS / "Supplementary_New" / "_analysis_panels"

MANUSCRIPT = PROJECT_ROOT / "05_Manuscript"

CLEAN_MANUSCRIPT_DOCX = MANUSCRIPT / "Manuscript_R1_clean.docx"
RESPONSE_DIR = MANUSCRIPT / "05_Response_to_Reviewers"

REVIEWER_MATERIALS = RAW_INPUTS

TABLES_SUBMITTED = MANUSCRIPT / "04_Tables" / "as_submitted"

SCENIC_RESULTS_DIR = SCENIC_DIR / "Results"
SCENIC_DB_DIR = SCENIC_DIR / "databases"
IHC_COLOR_DECONV_CSV = PREPARATION / "IHC" / "ceacam_ihc_color_deconv_results.csv"

CPDB_DB_ZIP = RAW_INPUTS / "02_External" / "CellPhoneDB" / "cellphonedb.zip"

MP_PERMUTATION_DIR = PREPARATION / "Metaprogram_Permutation"

NICHENET_DB_DIR = NICHENET_DIR / "00_Databases"
NICHENET_LIGAND_TARGET_MATRIX = NICHENET_DB_DIR / "ligand_target_matrix.rds"
NICHENET_LR_NETWORK = NICHENET_DB_DIR / "lr_network.rds"
NICHENET_WEIGHTED_NETWORKS = NICHENET_DB_DIR / "weighted_networks.rds"

BAYESPRISM_TCGA_DIR = PREPARATION / "BayesPrism_TCGA"

NMF_DIR = PREPARATION / "NMF"

NEUTROPHILS_SOUND_H5AD = H5AD_DIR / "Neutrophils_sound.h5ad"

EPITHELIAL_DEPOSIT_H5AD = EPITHELIAL_H5AD

FULL_DATASET_DEPOSIT_H5AD = FULL_DATASET_H5AD

SOUND_DEG_RECOMPUTE = PREPARATION / "DEG_Sound_Recompute"
SOUND_DEG_DIR = SOUND_DEG_RECOMPUTE / "deg"
SOUND_GSEA_DIR = SOUND_DEG_RECOMPUTE / "gsea"

DEG_LIVE_RECOMPUTE = NEW_ANALYSES / "12_R1.8_DEG_Recompute" / "outputs"
DEG_LIVE_GSEA_DIR = DEG_LIVE_RECOMPUTE / "gsea"

BAYESPRISM_OUTPUTS = NEW_ANALYSES / "18_BayesPrism_Deconvolution" / "outputs"
TIGER_BAYESPRISM_EPI = BAYESPRISM_OUTPUTS / "prjeb25780" / "bayesprism_epithelial_expression.tsv"
TIGER_BAYESPRISM_FRAC = BAYESPRISM_OUTPUTS / "prjeb25780" / "bayesprism_fractions.tsv"
TCGA_BAYESPRISM_EPI = BAYESPRISM_OUTPUTS / "tcga" / "epithelial_cpm.tsv"
TCGA_BAYESPRISM_FRAC = BAYESPRISM_OUTPUTS / "tcga" / "fractions.tsv"
TCGA_TUMOUR_CD8_COUNTS = BAYESPRISM_OUTPUTS / "tcga" / "tumour_cd8_counts.tsv"
TCGA_ABSOLUTE_PURITY = REVIEWER_MATERIALS / "public_data" / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"

SOUND13_DIR = (NEW_ANALYSES / "13_R1.8_Neutrophil_Rebuilt_Recompute"
               / "outputs")
SOUND13_GSEA_DIR = SOUND13_DIR / "gsea_13types"
SOUND13_NFKB_CSV = SOUND13_DIR / "nfkb_per_celltype_sound13.csv"

SOUND_SOURCE = {
    "Neutrophils.h5ad": NEUTROPHILS_SOUND_H5AD,
    "full_dataset.h5ad": FULL_DATASET_DEPOSIT_H5AD,
}
