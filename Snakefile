configfile: "config/config.yaml"

SAMPLES = config["samples"]

rule all:
    input:
        "results/report/final_report.html"

rule deseq2:
    input:
        counts   = "data/counts/counts_matrix.csv",
        metadata = "data/raw/metadata.csv"
    output:
        degs        = "results/deseq2/DEGs_table.csv",
        norm_counts = "results/deseq2/normalized_counts.csv",
        volcano     = "results/deseq2/volcano_plot.pdf",
        pca         = "results/deseq2/PCA_plot.pdf",
        heatmap     = "results/deseq2/top50_heatmap.pdf"
    log:   "logs/deseq2/deseq2.log"
    conda: "envs/r_deseq2.yaml"
    threads: config["threads"]["deseq2"]
    params:
        padj = config["deseq2"]["padj_cutoff"],
        lfc  = config["deseq2"]["lfc_cutoff"],
        ref  = config["deseq2"]["reference_condition"]
    script: "scripts/01_deseq2.R"

rule wgcna:
    input:
        norm_counts = "results/deseq2/normalized_counts.csv",
        metadata    = "data/raw/metadata.csv"
    output:
        modules     = "results/wgcna/module_assignments.csv",
        hub_genes   = "results/wgcna/hub_genes.csv",
        heatmap     = "results/wgcna/module_trait_heatmap.pdf",
        dendro      = "results/wgcna/module_dendrogram.pdf",
        network_pdf = "results/wgcna/top_module_network.pdf"
    log:   "logs/wgcna/wgcna.log"
    conda: "envs/r_wgcna.yaml"
    threads: config["threads"]["wgcna"]
    params:
        min_mod    = config["wgcna"]["min_module_size"],
        soft_power = config["wgcna"]["soft_power"],
        merge_h    = config["wgcna"]["merge_cut_height"],
        top_n      = config["wgcna"]["top_n_variable_genes"]
    script: "scripts/02_wgcna.R"

rule fetch_cds:
    input:
        hub_genes    = "results/wgcna/hub_genes.csv",
        genome_fasta = config["genome_fasta"],
        gff          = config["annotation_gff"],
        outgroup     = config["outgroup_cds"]
    output:
        mtb_cds    = "results/dnds/hub_genes_Mtb_cds.fasta",
        mbovis_cds = "results/dnds/hub_genes_Mbovis_cds.fasta"
    log:   "logs/dnds/fetch_cds.log"
    conda: "envs/dnds.yaml"
    script: "scripts/03_fetch_cds.py"

rule dnds:
    input:
        mtb_cds    = "results/dnds/hub_genes_Mtb_cds.fasta",
        mbovis_cds = "results/dnds/hub_genes_Mbovis_cds.fasta"
    output:
        kaks_table     = "results/dnds/kaks_results.csv",
        selection_plot = "results/dnds/selection_distribution.pdf",
        candidates     = "results/dnds/positive_selection_candidates.csv"
    log:   "logs/dnds/dnds.log"
    conda: "envs/dnds.yaml"
    threads: config["threads"]["dnds"]
    params:
        method = config["dnds"]["method"],
        cutoff = config["dnds"]["positive_selection_cutoff"]
    script: "scripts/04_dnds_calc.R"

rule enrichment:
    input:
        candidates = "results/dnds/positive_selection_candidates.csv",
        hub_genes  = "results/wgcna/hub_genes.csv",
        degs       = "results/deseq2/DEGs_table.csv"
    output:
        go_results   = "results/enrichment/GO_results.csv",
        kegg_results = "results/enrichment/KEGG_results.csv",
        go_plot      = "results/enrichment/GO_dotplot.pdf",
        kegg_plot    = "results/enrichment/KEGG_barplot.pdf"
    log:   "logs/enrichment/enrichment.log"
    conda: "envs/r_deseq2.yaml"
    script: "scripts/05_enrichment.R"

rule report:
    input:
        degs           = "results/deseq2/DEGs_table.csv",
        volcano        = "results/deseq2/volcano_plot.pdf",
        pca            = "results/deseq2/PCA_plot.pdf",
        hub_genes      = "results/wgcna/hub_genes.csv",
        trait_heatmap  = "results/wgcna/module_trait_heatmap.pdf",
        kaks_table     = "results/dnds/kaks_results.csv",
        candidates     = "results/dnds/positive_selection_candidates.csv",
        selection_plot = "results/dnds/selection_distribution.pdf",
        go_results     = "results/enrichment/GO_results.csv",
        kegg_results   = "results/enrichment/KEGG_results.csv"
    output:
        "results/report/final_report.html"
    log:   "logs/report/report.log"
    conda: "envs/report.yaml"
    script: "scripts/06_report.Rmd"
