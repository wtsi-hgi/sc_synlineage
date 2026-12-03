workflow check_input_files {
    take:
    ch_input

    main:
    CHECK_FILES(ch_input)
    ch_cr_files = CHECK_FILES.out.ch_cr_files
    ch_tf_files = CHECK_FILES.out.ch_tf_files

    emit:
    ch_cr_files
    ch_tf_files
}

process CHECK_FILES {
    label 'process_single'

    input:
    tuple val(sample_id), val(rep_id), val(dir_cellranger_arc), val(r1_tf_barcodes), val(r2_tf_barcodes), val(tf_barcodes)

    output:
    tuple val(sample_id), val(rep_id), path("${sample_id}.cr_raw.h5"), path("${sample_id}.cr_gex.h5"), path("${sample_id}.cr_atac.tsv.gz"), path("${sample_id}.cr_atac.tsv.gz.tbi"), emit: ch_cr_files
    tuple val(sample_id), val(rep_id), path("${sample_id}.tf_barcodes.r1.fastq.gz"), path("${sample_id}.tf_barcodes.r2.fastq.gz"), path("${sample_id}.tf_barcodes.{tsv,csv}"), emit: ch_tf_files

    script:
    def file_cr_raw = file("${dir_cellranger_arc}/raw_feature_bc_matrix.h5")
    def file_cr_gex = file("${dir_cellranger_arc}/filtered_feature_bc_matrix.h5")
    def file_cr_atac = file("${dir_cellranger_arc}/atac_fragments.tsv.gz")
    def file_tf_read1 = file("${r1_tf_barcodes}")
    def file_tf_read2 = file("${r2_tf_barcodes}")
    def file_tf_barcodes = file("${tf_barcodes}")

    def valid_read_ext = [".fq", ".fastq", ".fq.gz", ".fastq.gz"]

    if (!file_cr_raw.exists()) {
        log.error("Error: ${file_cr_raw} is not found in ${dir_cellranger_arc}.")
        exit 1
    }

    if (!file_cr_gex.exists()) {
        log.error("Error: ${file_cr_gex} is not found in ${dir_cellranger_arc}.")
        exit 1
    }

    if (!file_cr_atac.exists()) {
        log.error("Error: ${file_cr_atac} is not found in ${dir_cellranger_arc}.")
        exit 1
    }

    if (file_tf_read1.exists()) {
        if (!valid_read_ext.any { ext -> file_tf_read1.toString().endsWith(ext) }) {
            log.error("Error: File format for ${file_tf_read1} is incorrect. Expected one of: ${valid_read_ext.join(', ')}")
            exit 1
        }
    } else {
        log.error("Error: ${file_tf_read1} is not found.")
        exit 1
    }

    if (file_tf_read2.exists()) {
        if (!valid_read_ext.any { ext -> file_tf_read2.toString().endsWith(ext) }) {
            log.error("Error: File format for ${file_tf_read2} is incorrect. Expected one of: ${valid_read_ext.join(', ')}")
            exit 1
        }
    } else {
        log.error("Error: ${file_tf_read2} is not found.")
        exit 1
    }

    def delimiter = null
    def file_ext = null
    if (file_tf_barcodes.exists()) {
        def firstLine
        if (file_tf_barcodes.toString().endsWith(".gz")) {
            firstLine = new java.io.BufferedReader(
                            new java.io.InputStreamReader(
                                new java.util.zip.GZIPInputStream(file_tf_barcodes.newInputStream())
                            )
                        ).readLine()
        } else {
            firstLine = file_tf_barcodes.withReader { reader -> reader.readLine() }
        }

        if (firstLine.contains(",")) {
            delimiter = ","
            file_ext = "csv"
        } else if (firstLine.contains("\t")) {
            delimiter = "\t"
            file_ext = "tsv"
        } else {
            log.error("Error: ${file_tf_barcodes} file format is incorrect. Expected a CSV or TSV file with header.")
            exit 1
        }

        def header = firstLine.split(delimiter).collect { col -> col.trim().toLowerCase() }
        if (header.size() < 2 || header[0] != "barcode" || header[1] != "tf_name") {
            log.error("Error: ${file_tf_barcodes} file format is incorrect. Expected header: barcode${delimiter}tf_name")
            exit 1
        }
    } else {
        log.error("Error: ${file_tf_barcodes} is not found.")
        exit 1
    }

    """
    echo "Checking: ${sample_id}"

    ln -s ${file_cr_raw} ${sample_id}.cr_raw.h5
    ln -s ${file_cr_gex} ${sample_id}.cr_gex.h5
    ln -s ${file_cr_atac} ${sample_id}.cr_atac.tsv.gz
    ln -s ${file_cr_atac}.tbi ${sample_id}.cr_atac.tsv.gz.tbi
    ln -s ${file_tf_read1} ${sample_id}.tf_barcodes.r1.fastq.gz
    ln -s ${file_tf_read2} ${sample_id}.tf_barcodes.r2.fastq.gz
    ln -s ${file_tf_barcodes} ${sample_id}.tf_barcodes.${file_ext}
    """
}
