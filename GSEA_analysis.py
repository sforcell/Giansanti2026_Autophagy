import os
import shutil
import pandas as pd
import gseapy as gp
import matplotlib

libs = gp.get_library_name()
print(libs)

matplotlib.use('Agg')

# === PARAMETERS ===
input_file = "Diff_ATG7vsCTR.xlsx"
sheet_name = 0
output_dir = "gsea_output"
gene_sets = [
    "GO_Biological_Process_2025",
    "GO_Molecular_Function_2025",
    "GO_Cellular_Component_2025",
    "Reactome_Pathways_2024",
    "KEGG_2021_Human",
    "MSigDB_Hallmark_2020",
    "Human_Phenotype_Ontology",
    "DisGeNET",
    "RNA-Seq_Disease_Gene_and_Drug_Signatures_from_GEO",
    "Disease_Perturbations_from_GEO_up"
]
n_permutations = 100

# === READING EXCEL FILE ===
df = pd.read_excel(input_file, sheet_name=sheet_name)

# === GENE LIST ===
df["log2FoldChange"] = (
    df["log2FoldChange"]
    .astype(str)
    .str.replace(",", ".", regex=False)
    .astype(float)
)
df = df.dropna(subset=["GeneID", "log2FoldChange"])
gene_list = df.set_index("GeneID")["log2FoldChange"].sort_values(ascending=False)

def run_gsea(gene_list, gene_set_name, out_dir, n_perm):
    print(f"\n🔍 Running GSEA on gene set: {gene_set_name}")

    gs_outdir = os.path.join(out_dir, gene_set_name)
    if os.path.exists(gs_outdir):
        shutil.rmtree(gs_outdir)
    os.makedirs(gs_outdir)

    pre_res = gp.prerank(
        rnk=gene_list,
        gene_sets=gene_set_name,
        threads=4,
        outdir=gs_outdir,
        permutation_num=n_perm,
        no_plot=False
    )

    results = pre_res.res2d
    print(results)
    fdr_col = [col for col in results.columns if 'fdr' in col.lower()][0]
    significant = results[results[fdr_col] < 0.05]

    significant_path = os.path.join(gs_outdir, "gsea_results_significant.csv")
    significant.to_csv(significant_path)

    print(f"   GSEA completed for {gene_set_name}.")
    print(f"   {len(significant)} pathway significativi salvati in: {significant_path}")
    print(f"   Plots saved in: {os.path.join(gs_outdir, 'gseaplot')}")
    return len(significant)

if __name__ == "__main__":
    if os.path.exists(output_dir):
        shutil.rmtree(output_dir)
    os.makedirs(output_dir)

    total_significant = 0
    for gs in gene_sets:
        n_sig = run_gsea(gene_list, gs, output_dir, n_permutations)
        total_significant += n_sig

    print(f"\n All GSEA analyses were completed. Total number of significant pathways: {total_significant}")