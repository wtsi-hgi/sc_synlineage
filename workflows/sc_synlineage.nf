/* ---- single cell data analysis pipeline ---- */

/* -- load modules -- */
include { NOTE_CMD }                from "../modules/local/init_workflow/main"
include { CREATE_OUTPUTS }          from "../modules/local/create_outputs/main"

/* -- load subworkflows -- */
include { check_input_files }       from "../subworkflows/check_input_files.nf"
include { qc_sc_multiome }          from "../subworkflows/qc_sc_multiome.nf"
include { qc_tf_barcodes }          from "../subworkflows/qc_tf_barcodes.nf"
include { generate_summary_report } from "../subworkflows/generate_summary_report.nf"

/* -- define functions -- */
def helpMessage() {
    log.info """
Usage:
    nextflow run sc_synlineage/main.nf --sample_sheet "/path/of/sample/sheet"

    Mandatory arguments:
        --sample_sheet                path of the sample sheet
        --outdir                      the directory path of output results, default: the current directory

    Optional arguments:
    SC data QC:
        --mad                         minimum number of median absolute deviations (MADs), default: 4
        --n_rna_count                 minimum number of RNA counts, default: 1000
        --n_gene_feature              minimum number of gene features, default: 500
        --pct_mito                    maximum percentage of mitochondrial genes, default: 20
        --n_atac_count                minimum number of ATAC counts, default: 1000
        --tss_enrichment              minimum TSS enrichment score, default: 2
        --del_ambient                 whether to remove ambient RNA, default: false
        --mark_doublet                whether to mark doublets, default: false
    
    TF barcode QC:
        --skip_tf_qc                  whether to run TF barcode QC, default: false
        --has_umi                     whether the TF barcode has UMI, default: false
        --tf_barcode_len              length of TF barcode, default: 24
        --marker_seq                  marker sequence for TF barcode, default: "GAAAGGACGA"
        --marker_start                start position of marker sequence, default: 25
        --marker_end                  end position of marker sequence, default: 50
        --max_mismatch                maximum mismatch allowed for match sequence, default: 1
        --top_n                       keep top N TFs if 0 keep all, default: 10
        --tf_cutoff                   minimum cutoff for TF barcode filtering, default: 0
                                      if set to 0, kmeans clustering will be performed to determine the cutoff
    """
}

/* -- workflow -- */
workflow sc_init {
    main:
    /* -- initialising parameters -- */
    params.pipeline_name    = workflow.manifest.name
    params.pipeline_version = workflow.manifest.version

    /* -- pipeline info -- */
    log.info """
=====================================
${workflow.manifest.name}
Version: ${workflow.manifest.version}
=====================================
    """

    /* -- check parameters -- */
    if (params.help) {
        helpMessage()
        exit 0
    }

    if (params.version) {
        println "${workflow.manifest.version}"
        exit 0
    }

    if (params.sample_sheet) {
        def sep = params.sample_sheet.endsWith('.tsv') ? '\t' : ','
        ch_input = channel.fromPath(file(params.sample_sheet), checkIfExists: true)
                          .splitCsv(header: true, sep: sep)
    
        def required_cols = ['sample_id', 'rep_id', 'dir_cellranger_arc', 'r1_tf_barcodes', 'r2_tf_barcodes', 'tf_barcodes']
        def header_line = new File(params.sample_sheet).readLines().head()
        def header = header_line.split(sep)
        def missing = required_cols.findAll { !(it in header) }

        if (missing) {
            log.error "Sample sheet is missing required columns: ${missing.join(', ')}"
            exit 1
        }
    } else {
        helpMessage()
        log.info("Error: Please specify the full path of the sample sheet!\n")
        exit 1
    }

    if (!file(params.outdir).isDirectory()) {
        log.error("Invalid output directory: ${params.outdir}. Please specify a valid directory.")
        exit 1
    }

    /* -- note down the command line -- */
    NOTE_CMD(workflow.commandLine)

    emit:
    ch_input = ch_input
}

workflow sc_synlineage {
    main:
    /* -- initialise pipeline -- */
    sc_init()
    ch_input = sc_init.out.ch_input

    /* -- check input files exist -- */
    check_input_files(ch_input)
    ch_cr_files = check_input_files.out.ch_cr_files
    ch_tf_files = check_input_files.out.ch_tf_files

    /* -- step 1: QC single cell multiome data -- */
    qc_sc_multiome(ch_cr_files)
    ch_qced_object = qc_sc_multiome.out.ch_qced_object
    ch_qced_cells = qc_sc_multiome.out.ch_qced_cells
    ch_qced_summary = qc_sc_multiome.out.ch_qced_summary

    /* -- step 2: QC TF barcodes -- */
    ch_input = ch_tf_files.join(ch_qced_cells, by: [0,1])
    qc_tf_barcodes(ch_input)
    ch_qced_stats = qc_tf_barcodes.out.ch_qced_stats
    ch_tf_cutoff_plots = qc_tf_barcodes.out.ch_tf_cutoff_plots
    ch_qced_tf = params.top_n == 0 ? qc_tf_barcodes.out.ch_filtered_tf : qc_tf_barcodes.out.ch_filtered_tf_top
    ch_tf_filter_scatter = qc_tf_barcodes.out.ch_tf_filter_scatter
    ch_tf_filter_boxplot = qc_tf_barcodes.out.ch_tf_filter_boxplot

    /* -- step 3: create output files for python packages -- */
    ch_input = ch_qced_object.join(ch_qced_tf, by: [0,1])
    CREATE_OUTPUTS(ch_input)

    /* -- step 4: create html report -- */
    ch_input = ch_qced_summary.join(ch_qced_stats, by: [0,1])
                              .join(ch_tf_cutoff_plots, by: [0,1])
                              .join(ch_tf_filter_scatter, by: [0,1])
                              .join(ch_tf_filter_boxplot, by: [0,1])
    generate_summary_report(ch_input)
}
