# =============================================================================
# Figure 4L: expression of the ALK/SLC4A7 pyrimidine axis in Th-MYCN ganglia
# Data source: E-MTAB-3247 (micorarray data)
# =============================================================================

library(tidyverse)
library(limma)
library(patchwork)

TIMEPOINTS_WEEKS <- c(1, 2, 6)
FIG_FONT <- "Arial" # same font for other plots
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 2 || args[1] != "--out") {
  stop("Usage: Rscript scripts/th_mycn_timecourse.R --out <output.pdf>")
}
OUT_PDF <- args[2]

# Selected a priori from the pathway characterised in this study
# - What is listed in KEGG module M00051 (De novo pyrimidine biosynthesis) of pathway ko00240 (Pyrimidine metabolism)
# => Cad, Dhodh, Umps
# - Our hypothesis
# => Alk -> Slc4a7, Slc4a7
# - We also include Rrm2 as it is downstream of this module and on chromosome 2p
AXIS_GENES <- c("Alk", "Slc4a7", "Cad", "Dhodh", "Umps", "Rrm2")


# Data processing
# ----------------

exp_data_raw <- readRDS("data/th_mycn.rds")$exp_by_gene
pheno        <- readRDS("data/th_mycn_pheno.rds")
pheno_tbl    <- tibble::rownames_to_column(as.data.frame(pheno), "sample_id")

# Keep the highest-mean probe per symbol.
exp_data <- exp_data_raw %>%
  mutate(.probe_mean = rowMeans(across(-gene), na.rm = TRUE)) %>%
  slice_max(.probe_mean, n = 1, by = gene, with_ties = FALSE) %>%
  select(-.probe_mean)

exp_matrix <- exp_data %>%
  column_to_rownames("gene") %>%
  as.matrix()

stopifnot(
  !anyDuplicated(exp_data$gene),
  all(AXIS_GENES %in% rownames(exp_matrix)),
  setequal(colnames(exp_matrix), pheno_tbl$sample_id)
)

timecourse_data <- exp_data %>%
  filter(gene %in% AXIS_GENES) %>%
  pivot_longer(-gene, names_to = "sample_id", values_to = "expression") %>%
  left_join(pheno_tbl, by = "sample_id") %>%
  rename(time = age) %>%
  mutate(
    gene      = factor(gene, levels = AXIS_GENES),
    condition = forcats::fct_recode(genotype, "WT" = "TH-MYCN -/-")
  )


# Analysis
# ----------------

# Six group means with one contrast per age.
# H0 is that the genotypes are equal at week 1, 2 and 6, i.e. the two curves coincide.
#
# Fitted on all genes so empirical Bayes can borrow variance information
# trend = TRUE lets the prior variance follow expression level
# robust = TRUE stops outlier genes distorting the prior.
sample_group <- factor(
  paste0(ifelse(pheno_tbl$genotype[match(colnames(exp_matrix), pheno_tbl$sample_id)] ==
                  "TH-MYCN +/+", "M", "W"),
         pheno_tbl$age[match(colnames(exp_matrix), pheno_tbl$sample_id)]),
  levels = c("W1", "W2", "W6", "M1", "M2", "M6")
)
design <- model.matrix(~ 0 + sample_group)
colnames(design) <- levels(sample_group)

# contrasts: compare Th-MYCN +/+ with WT per age
contrasts_age <- makeContrasts(wk1 = M1 - W1, wk2 = M2 - W2, wk6 = M6 - W6,
                               levels = design)

fit <- eBayes(
  contrasts.fit(lmFit(exp_matrix, design), contrasts_age),
  trend = TRUE, robust = TRUE
)

# Perform moderated F test on these contrasts
# the 6 genes were determined a priori => fdr = p.adjust
# (Result is strongy significant either way, so no impact on conclusions.)
gene_stats <- topTable(fit, number = Inf, sort.by = "none")[AXIS_GENES, ] %>%
  as_tibble(rownames = "gene") %>%
  transmute(gene, lfc_wk1 = wk1, lfc_wk2 = wk2, lfc_wk6 = wk6,
            F, p_joint = P.Value, fdr_genomewide = adj.P.Val) %>%
  mutate(fdr = p.adjust(p_joint, "BH"), .after = p_joint)


# Format labels
# ----------------

fmt_p_arial <- function(p, digits = 2) {
  e <- floor(log10(p))
  m <- signif(p / 10^e, digits)
  bump <- m >= 10 # e.g. 9.99e-3 rounds to 10.0e-3 = 1.0e-2
  m[bump] <- m[bump] / 10
  e[bump] <- e[bump] + 1
  sprintf('paste(italic(P)[adj], " = %s · ", 10^paste("-", %d))',
          formatC(m, format = "f", digits = digits - 1), abs(e))
}

gene_annot <- gene_stats %>%
  mutate(gene = factor(gene, levels = AXIS_GENES), label = fmt_p_arial(fdr))


# Plot
# ----------------

summary_layers <- list(
  stat_summary(fun = mean, geom = "line"),
  stat_summary(fun = mean, geom = "point"),
  stat_summary(fun.data = mean_se, geom = "errorbar", width = 0.1)
)

# Reserves a band for the P label on top of the plot.
y_headroom <- function(mult = 0.30, lower = 0.05) {
  scale_y_continuous(
    breaks = function(lim) {
      s  <- diff(lim) / (1 + lower + mult)
      d1 <- lim[1] + lower * s
      d2 <- lim[2] - mult * s
      b  <- scales::pretty_breaks(n = 3)(c(d1, d2))
      b[b >= d1 - 0.02 * s & b <= d2 + 0.06 * s]
    },
    expand = expansion(mult = c(lower, mult))
  )
}

panel_plot <- function(g, show_y) {
  ggplot(filter(timecourse_data, gene == g),
         aes(x = time, y = expression, colour = condition, group = condition)) +
    summary_layers +
    geom_text(
      data = filter(gene_annot, gene == g), parse = TRUE, inherit.aes = FALSE,
      aes(x = -Inf, y = Inf, label = label),
      hjust = -0.08, vjust = 1.35, size = 1.85, colour = "grey35",
      family = FIG_FONT
    ) +
    facet_wrap(~gene) +          # single panel, purely for the strip styling
    scale_x_continuous(breaks = TIMEPOINTS_WEEKS,
                       expand = expansion(mult = 0.13)) +
    y_headroom() +
    labs(
      x = "time (weeks)",
      # paste(), not `~`: see the font note above
      y = if (show_y) expression(paste(log[2], " expression")) else NULL
    ) +
    ggpubr::theme_pubclean(base_size = 8) +
    theme(
      text         = element_text(family = FIG_FONT),
      strip.text   = element_text(size = 7, face = "italic", family = FIG_FONT,
                                  margin = margin(1.5, 0, 1.5, 0)),
      axis.text    = element_text(size = 6, family = FIG_FONT),
      axis.title.x = element_text(size = 7, family = FIG_FONT, margin = margin(t = 1)),
      axis.title.y = element_text(size = 7, family = FIG_FONT, margin = margin(r = 1)),
      axis.ticks.length = unit(1, "pt"),
      plot.margin  = margin(1, 2, 0.5, 1)
    )
}

# Plot the final figure
# guides = "collect" inside wrap_plots: for single shared legend
fig4L <- wrap_plots(
  map(seq_along(AXIS_GENES), \(i) panel_plot(AXIS_GENES[i], show_y = i %in% c(1, 4))),
  nrow = 2, guides = "collect"
) &
  theme(
    legend.position   = "bottom",
    legend.direction  = "horizontal",
    legend.title      = element_blank(),
    legend.text       = element_text(size = 6.5, family = FIG_FONT),
    legend.key.size   = unit(3, "mm"),
    legend.key        = element_blank(),
    legend.background = element_blank(),
    legend.margin     = margin(0, 0, 0, 0),
    legend.box.margin = margin(-2, 0, 0, 0),   # pull it up against the panels
    legend.box.spacing = unit(1, "pt"),
    # Transparent throughout
    plot.background  = element_rect(fill = "transparent", colour = NA),
    panel.background = element_rect(fill = "transparent", colour = NA),
    # Remove white grid lines from theme_pubclean
    # Only the grey dotted horizontal lines (panel.grid.major.y) are wanted.
    panel.grid.major.x = element_blank(),
    panel.grid.minor   = element_blank()
  )


# Save figure
# ----------------

dir.create(dirname(OUT_PDF), recursive = TRUE, showWarnings = FALSE)
ggsave(OUT_PDF, fig4L, width = 100, height = 60, unit = "mm",
       device = cairo_pdf, bg = "transparent")

# Values quoted in the results text and the figure legend.
print(gene_stats)
