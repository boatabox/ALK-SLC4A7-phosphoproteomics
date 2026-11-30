# Recreate the Figure 4L inputs from E-MTAB-3247 and GPL10787.
# Downloads from ArrayExpress can be unreliable. Alternatively, download all files
# as a ZIP from https://www.ebi.ac.uk/biostudies/arrayexpress/studies/E-MTAB-3247,
# extract it, and pass the directory containing the SDRF and array files as the
# first argument to this script.
library(limma)
library(tidyverse)

# Optional argument: directory containing previously downloaded ArrayExpress files.
args <- commandArgs(trailingOnly = TRUE)
source_dir <- if (length(args)) args[1] else "data/E-MTAB-3247"
dir.create(source_dir, recursive = TRUE, showWarnings = FALSE)
base_url <- "https://ftp.ebi.ac.uk/biostudies/fire/E-MTAB-/247/E-MTAB-3247/Files"
fetch <- function(name) {
  dest <- file.path(source_dir, name)
  min_size <- if (name == "E-MTAB-3247.sdrf.txt") 1000 else 1000000
  if (!file.exists(dest) || file.info(dest)$size < min_size) {
    tmp <- tempfile(tmpdir = source_dir)
    on.exit(unlink(tmp), add = TRUE)
    download.file(paste0(base_url, "/", name), tmp, mode = "wb")
    if (file.info(tmp)$size < min_size) stop("Incomplete download: ", name)
    if (!file.rename(tmp, dest)) stop("Cannot save: ", dest)
  }
}
fetch("E-MTAB-3247.sdrf.txt")
pheno <- read.delim(file.path(source_dir, "E-MTAB-3247.sdrf.txt"), check.names = TRUE)
invisible(lapply(unique(pheno$Array.Data.File), fetch))
platform_file <- file.path(source_dir, "platform.rds")
platform <- if (file.exists(platform_file)) readRDS(platform_file) else
  GEOquery::getGEO("GPL10787", destdir = source_dir)
platform <- GEOquery::Table(platform)

meta <- pheno %>%
  select(genotype = Factor.Value.genotype., age = Factor.Value.age., sample = Assay.Name) %>%
  magrittr::set_rownames(NULL) %>% column_to_rownames("sample")
saveRDS(meta, "data/th_mycn_pheno.rds")

paths <- file.path(source_dir, pheno$Array.Data.File)
expression_raw <- read.maimages(paths, source = "agilent", green.only = TRUE)
expression_bgcorr <- backgroundCorrect(expression_raw, method = "minimum")
expression_normalized <- normalizeBetweenArrays(expression_bgcorr, method = "quantile")
exp_by_probe <- expression_normalized %>%
  update_list(values = ~magrittr::set_rownames(E, genes$ProbeName)) %>%
  pluck("values") %>% magrittr::set_colnames(colnames(.) %>% basename)
exp_by_gene <- exp_by_probe %>% as_tibble(rownames = "ID") %>%
  left_join(select(platform, ID, gene = GENE_SYMBOL), by = "ID") %>%
  filter(gene != "") %>% select(-ID) %>% select(gene, everything())
saveRDS(list(exp_by_probe = exp_by_probe, exp_by_gene = exp_by_gene,
             platform = platform), "data/th_mycn.rds")
