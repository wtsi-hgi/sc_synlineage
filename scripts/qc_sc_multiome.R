#!/usr/bin/env Rscript
quiet_library <- function(pkg) { suppressMessages(suppressWarnings(library(pkg, character.only = TRUE))) }
package_1 <- c("optparse", "tidyverse", "data.table", "ggplot2", "ggrepel", "EnsDb.Hsapiens.v86", "clusterProfiler", "GenomicRanges", "GenomeInfoDb", "AnnotationHub")
package_2 <- c("Seurat", "Signac", "SeuratWrappers", "SoupX", "DoubletFinder", "scDblFinder")
packages <- c(package_1, package_2)
invisible(lapply(packages, quiet_library))

# -- functions -- #
calc_mad <- function(x, n_mad = 4, log = TRUE, constant = 1.4826)
{
    v <- if (log) log1p(x) else x
    v_median <- median(v)
    v_mad <- mad(v, center = v_median, constant = constant)

    out <- c(lower = v_median - n_mad * v_mad, upper = v_median + n_mad * v_mad)
    out <- if (log) expm1(out) else out

    return(out)
}

# -- options -- #
option_list <- list(make_option(c("-s", "--sample_id"),      type = "character",     help = "sample ID",                                 default = NULL),
                    make_option(c("-r", "--raw_file"),       type = "character",     help = "raw expression h5 file",                    default = NULL),
                    make_option(c("-g", "--gex_file"),       type = "character",     help = "gene expression h5 file",                   default = NULL),
                    make_option(c("-a", "--atac_file"),      type = "character",     help = "ATAC tsv file",                             default = NULL),
                    make_option(c("-d", "--mad"),            type = "integer",       help = "number of median absolute deviations",      default = 4),
                    make_option(c("-c", "--n_rna_count"),    type = "integer",       help = "minimum number of rna counts",              default = 1000),
                    make_option(c("-f", "--n_gene_feature"), type = "integer",       help = "minimum number of gene features",           default = 500),
                    make_option(c("-m", "--pct_mito"),       type = "double",        help = "minimum percentage of mitochondrial genes", default = 20),
                    make_option(c("-t", "--n_atac_count"),   type = "integer",       help = "minimum number of atac counts",             default = 1000),
                    make_option(c("-e", "--tss_enrichment"), type = "double",        help = "minimum score of tss enrichment ",          default = 2),
                    make_option(c("-o", "--output_dir"),     type = "character",     help = "output directory",                          default = getwd()),
                    make_option(c("-p", "--prefix"),         type = "character",     help = "output prefix",                             default = NULL),
                    make_option("--del_ambient",             action  = "store_true", help = "remove ambient RNAs",                       default = FALSE),
                    make_option("--mark_doublet",            action  = "store_true", help = "mark doublets",                             default = FALSE),
                    make_option("--doublet_rate",            type = "double",        help = "the rate of doublets",                      default = 0.008),
                    make_option("--doublet_cells",           type = "character",     help = "doublet cell barcodes file",                default = NULL))

opt_parser <- OptionParser(option_list = option_list)
opt <- parse_args(opt_parser)

if(length(commandArgs(trailingOnly = TRUE)) == 0)
{
    print_help(opt_parser)
    quit(status = 1)
}

if(is.null(opt$sample_id)) stop("-s, sample ID is required!", call. = FALSE)
if(is.null(opt$raw_file))  stop("-r, raw expression h5 file is required!", call. = FALSE)
if(is.null(opt$gex_file))  stop("-g, gene expression h5 file is required!", call. = FALSE)
if(is.null(opt$atac_file)) stop("-a, ATAC tsv file is required!", call. = FALSE)

# -- inputs -- #
annotations <- GetGRangesFromEnsDb(ensdb = EnsDb.Hsapiens.v86)
seqlevelsStyle(annotations) <- "UCSC"

# -- outputs -- #
if(!dir.exists(opt$output_dir)) dir.create(opt$output_dir, recursive = TRUE)
setwd(opt$output_dir)

sample_prefix <- ifelse(is.null(opt$prefix), opt$sample_id, opt$prefix)

#-- processing --#
if(opt$del_ambient)
{
    message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), "Sample QC: ", opt$sample_id, " --> removing ambient RNAs ...")

    data_raw <- Read10X_h5(opt$raw_file)
    data_gex <- Read10X_h5(opt$gex_file)

    obj <- CreateSeuratObject(counts = data_gex[["Gene Expression"]], assay = "RNA")
    obj <- NormalizeData(obj)
    obj <- FindVariableFeatures(obj)
    obj <- ScaleData(obj)
    obj <- RunPCA(obj)
    obj <- FindNeighbors(obj)
    obj <- FindClusters(obj, resolution = 0.5)

    soup <- SoupChannel(tod = data_raw[["Gene Expression"]], toc = data_gex[["Gene Expression"]])
    soup <- setClusters(soup, setNames(obj$seurat_clusters, colnames(obj)))
    soup <- autoEstCont(soup, tfidfMin = 0.5, soupQuantile = 0.2)
    adj_counts <- adjustCounts(soup)

    rm(data_raw)
    rm(obj)
    rm(soup)
    invisible(gc(verbose = FALSE))
}

message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), "Sample QC: ", opt$sample_id, " --> creating the seurat object ...")
data_gex <- Read10X_h5(opt$gex_file)
if(opt$del_ambient)
{
    obj <- CreateSeuratObject(counts = adj_counts, assay = "RNA")
    rm(adj_counts)
} else {    
    obj <- CreateSeuratObject(counts = data_gex[["Gene Expression"]], assay = "RNA")
}
obj[["ATAC"]] <- CreateChromatinAssay(counts = data_gex$Peaks, fragments = opt$atac_file, annotation = annotations, sep = c(":", "-"))

rm(data_gex)
invisible(gc(verbose = FALSE))

message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), "Sample QC: ", opt$sample_id, " --> QC RNA ...")
DefaultAssay(obj) <- "RNA"
obj$qc_rna_status <- "failed"
obj$qc_atac_status <- "failed"
obj[["percent.mt"]] <- PercentageFeatureSet(obj, pattern = "^MT-")

nFeature_low  <- opt$n_gene_feature
nFeature_high <- calc_mad(obj$nFeature_RNA, n_mad = opt$mad, log = TRUE)["upper"]

nCount_low  <- opt$n_rna_count
nCount_high <- calc_mad(obj$nCount_RNA, n_mad = opt$mad, log = TRUE)["upper"]

qc_rna_obj <- subset(obj, subset = nFeature_RNA > nFeature_low & 
                                   nFeature_RNA < nFeature_high &
                                   nCount_RNA > nCount_low &
                                   nCount_RNA < nCount_high &
                                   percent.mt < opt$pct_mito)
qc_rna_obj$qc_rna_status <- "passed"
obj$qc_rna_status[colnames(qc_rna_obj)] <- "passed"

plot_file <- paste0(sample_prefix, ".qc_rna_violin.png")
p <- VlnPlot(obj, 
             features = c("nFeature_RNA", "nCount_RNA", "percent.mt"), 
             group.by = "qc_rna_status", 
             cols = c("royalblue","yellowgreen"),
             pt.size = 0, 
             ncol = 3)
ggsave(plot_file, p, width = 10, height = 8)

message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), "Sample QC: ", opt$sample_id, " --> QC ATAC ...")
DefaultAssay(qc_rna_obj) <- "ATAC"
obj$qc_atac_status <- "failed"

qc_rna_obj <- NucleosomeSignal(qc_rna_obj)
qc_rna_obj <- TSSEnrichment(qc_rna_obj)

nCount_ATAC_low  <- opt$n_atac_count
nCount_ATAC_high <- calc_mad(qc_rna_obj$nCount_ATAC, n_mad = opt$mad, log = TRUE)["upper"]

tss_enrichment_low  <- opt$tss_enrichment

qc_atac_obj <- subset(qc_rna_obj, subset = nCount_ATAC > nCount_ATAC_low & 
                                           nCount_ATAC < nCount_ATAC_high & 
                                           TSS.enrichment > tss_enrichment_low)

qc_atac_obj$qc_atac_status <- "passed"
qc_rna_obj$qc_atac_status[colnames(qc_atac_obj)] <- "passed"

plot_file <- paste0(sample_prefix, ".qc_atac_violin.png")
p <- VlnPlot(qc_rna_obj, 
             features = c("nCount_ATAC", "TSS.enrichment", "nucleosome_signal"),
             group.by = "qc_atac_status", 
             cols = c("royalblue","yellowgreen"),
             pt.size = 0, 
             ncol = 3)
ggsave(plot_file, p, width = 10, height = 8)

dt_summary <- data.table(qc_type                  = c("raw",                            "after_qc_rna",                               "after_qc_atac"),
                         n_reads_rna              = c(sum(obj@meta.data$nCount_RNA),    sum(qc_rna_obj@meta.data$nCount_RNA),         sum(qc_atac_obj@meta.data$nCount_RNA)),
                         n_reads_atac             = c(sum(obj@meta.data$nCount_ATAC),   sum(qc_rna_obj@meta.data$nCount_ATAC),        sum(qc_atac_obj@meta.data$nCount_ATAC)),
                         n_cells                  = c(nrow(obj@meta.data),              nrow(qc_rna_obj@meta.data),                   nrow(qc_atac_obj@meta.data)),
                         n_features_per_cell_mean = c(mean(obj@meta.data$nFeature_RNA), mean(qc_rna_obj@meta.data$nFeature_RNA),      mean(qc_atac_obj@meta.data$nFeature_RNA)),
                         n_reads_per_cell_mean    = c(mean(obj@meta.data$nCount_RNA),   mean(qc_rna_obj@meta.data$nCount_RNA),        mean(qc_atac_obj@meta.data$nCount_RNA)),
                         pct_mito_per_cell_mean   = c(mean(obj@meta.data$percent.mt),   mean(qc_rna_obj@meta.data$percent.mt),        mean(qc_atac_obj@meta.data$percent.mt)),
                         tss_enrichment_mean      = c(NA,                               mean(qc_rna_obj@meta.data$TSS.enrichment),    mean(qc_atac_obj@meta.data$TSS.enrichment)),
                         nucleosome_signal_mean   = c(NA,                               mean(qc_rna_obj@meta.data$nucleosome_signal), mean(qc_atac_obj@meta.data$nucleosome_signal)))

dt_summary[, 2:6 := lapply(.SD, as.integer), .SDcols = 2:6]
dt_summary[, 7:9 := lapply(.SD, round, 2), .SDcols = 7:9]

dt_summary_t <- transpose(dt_summary[, -1])
setnames(dt_summary_t, dt_summary$qc_type)
dt_summary_t[, (opt$sample_id) := names(dt_summary)[-1]]
setcolorder(dt_summary_t, c(opt$sample_id, dt_summary$qc_type))

rm(obj)
rm(qc_rna_obj)
invisible(gc(verbose = FALSE))

message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), "Sample QC: ", opt$sample_id, " --> normailizing counts ...")
qc_atac_obj <- RunTFIDF(qc_atac_obj)
qc_atac_obj <- FindTopFeatures(qc_atac_obj, min.cutoff = "q0")

DefaultAssay(qc_atac_obj) <- "RNA"
qc_atac_obj <- SCTransform(qc_atac_obj, verbose = FALSE)

if(opt$mark_doublet)
{
    message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), "Sample QC: ", opt$sample_id, " --> marking doutblets using scRNA data ...")

    qc_atac_obj <- RunPCA(qc_atac_obj, verbose = FALSE)
    qc_atac_obj <- FindNeighbors(qc_atac_obj, dims = 1:30)
    qc_atac_obj <- FindClusters(qc_atac_obj, resolution = 0.5)

    n_expected_doublets <- round(opt$doublet_rate * ncol(qc_atac_obj))

    sweep_res <- paramSweep(qc_atac_obj, PCs = 1:30, sct = TRUE)
    sweep_stats <- summarizeSweep(sweep_res, GT = FALSE)
    dt_pk <- find.pK(sweep_stats)

    best_pk <- dt_pk$pK[which.max(dt_pk$BCmetric)]
    best_pk <- as.numeric(as.character(best_pk))

    qc_atac_obj <- doubletFinder(qc_atac_obj, PCs = 1:30, pN = 0.25, pK = best_pk, nExp = n_expected_doublets, reuse.pANN = NULL, sct = TRUE)
    df_col <- grep("^DF.classifications", colnames(qc_atac_obj@meta.data), value = TRUE)
    qc_atac_obj$qc_doublet_status <- qc_atac_obj@meta.data[[df_col]]

    qc_atac_obj@meta.data <- qc_atac_obj@meta.data[, !grepl("^DF.classifications|^pANN", colnames(qc_atac_obj@meta.data))]

    if(!is.null(opt$doublet_cells))
    {
        message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), "Sample QC: ", opt$sample_id, " --> marking doutblets using scATAC data ...")

        doublet_cells <- fread(opt$doublet_cells, header = FALSE)[[1]]
        qc_atac_obj$qc_doublet_status[colnames(qc_atac_obj) %in% doublet_cells] <- "Doublet"
    }
}

message(format(Sys.time(), "[%Y-%m-%d %H:%M:%S] "), "Sample QC: ", opt$sample_id, " --> creating output files ...")
fwrite(dt_summary_t, file = paste0(sample_prefix, ".qc_summary.tsv"), sep = "\t")

cell_barcodes <- data.table(barcode = colnames(qc_atac_obj))
cell_barcodes[, barcode := sub("-1$", "", barcode)]
fwrite(cell_barcodes, file = paste0(sample_prefix, ".qc_cell_barcodes.tsv"), sep = "\t", col.names = FALSE)

cell_barcodes[, barcode := paste0(barcode, "-", opt$sample_id)]
qc_atac_obj <- RenameCells(qc_atac_obj, new.names = cell_barcodes$barcode)
saveRDS(qc_atac_obj, file = paste0(sample_prefix, ".qc_obj.rds"))
