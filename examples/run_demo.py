from litgenemap.pipeline import run_pipeline

run_pipeline(
    literature_file="my_literature.xlsx",
    gene_file="species_dictionary.csv",
    output_dir="results_demo",
    gene_input="dictionary",
    text_columns=["title", "abstract", "keyword"],
    analysis_level="frequency",
)
