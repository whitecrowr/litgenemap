from litgenemap.pipeline import run_pipeline

run_pipeline(
    literature_file="my_literature.xlsx",
    gene_file="hgnc_complete_set.txt",
    output_dir="results",
    gene_input="hgnc",
)
