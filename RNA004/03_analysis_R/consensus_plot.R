# RNA004 consensus modification-fraction scatter plots.
# DSS input only has chr,pos,N,X (no prob_modified like RNA002), so the consensus axis is X/N. Per condition we average the 3 replicate fractions at sites covered in all 3 reps, then scatter group1 vs group2.

library(data.table)
library(ggplot2)

dir_in  <- "/path/to/output/dss_input"
dir_out <- "/path/to/output/data_analysis_R/consensus"

patterns <- c("{sample}_dss_{modtype}.txt",   # on disk
              "{sample}_{modtype}_dss.txt")   # template fallback

min_cov <- 5      # site counts as covered if N >= this (DSS already filters >=5)
delta   <- 0.1    # highlight points off the diagonal by more than this

samples <- list(
  S01         = c("S01_R4", "S01_R5", "S01_R7"),
  S04 = c("S04_R5", "S04_R6", "S04_R7"),
  S05 = c("S05_R4", "S05_R5", "S05_R7"),
  S02  = c("S02_R5",  "S02_R6",  "S02_R7"),
  S03  = c("S03_R5",  "S03_R6",  "S03_R7"),
  T1       = c("T1_R7",   "T1_R4",   "T1_R5"),
  T2       = c("T2_R4",    "T2_R5",    "T2_R7"),
  T3    = c("T3_R5","T3_R4","T3_R7"))

contrasts <- list(
  list(name = "S04_vs_WT", g1 = "S04", g2 = "S01"),
  list(name = "S05_vs_WT", g1 = "S05", g2 = "S01"),
  list(name = "S02_vs_WT",  g1 = "S02",  g2 = "S01"),
  list(name = "S03_vs_WT",  g1 = "S03",  g2 = "S01"),
  list(name = "T2_vs_T1",      g1 = "T2",       g2 = "T1"),
  list(name = "T3_vs_T1",  g1 = "T3",    g2 = "T1"))

mod_types <- c(a="m6A", m="5mC", `19229`="2OmeG", `17802`="pseU",
               `17596`="inosine", `19228`="2OmeC", `69426`="2OmeA", `19227`="2OmeU")

group_labels <- c(S01="S01", S04="S04", S05="S05",
                  S02="S02", S03="S03",
                  T1="T1", T2="T2", T3="T3")

group_short <- c(S01="S01", S04="S04", S05="S05",
                 S02="S02", S03="S03",
                 T1="T1", T2="T2", T3="T3")


fname <- function(sample, modtype, pattern)
  sub("\\{modtype\\}", modtype, sub("\\{sample\\}", sample, pattern))

# pick whichever filename pattern actually has files on disk
detect_pattern <- function() {
  for (pat in patterns)
    for (mt in names(mod_types))
      if (file.exists(file.path(dir_in, fname(samples[["S01"]][1], mt, pat))))
        return(pat)
  patterns[1]
}

# keep modtypes whose S01 reps all exist
detect_mods <- function(pattern) {
  names(mod_types)[sapply(names(mod_types), function(mt)
    all(file.exists(file.path(dir_in, sapply(samples[["S01"]], fname, mt, pattern)))))]
}

# read one DSS file -> chr, pos, frac (X/N) for covered sites
read_frac <- function(sample, modtype, pattern) {
  f <- file.path(dir_in, fname(sample, modtype, pattern))
  if (!file.exists(f)) return(NULL)
  dt <- fread(f, header = FALSE)
  setnames(dt, 1:4, c("chr", "pos", "N", "X"))
  dt[N >= min_cov & N > 0, .(chr, pos, frac = X / N)]
}

# mean fraction across reps, keeping only sites covered in all 3
consensus <- function(group, modtype, pattern) {
  reps <- lapply(samples[[group]], read_frac, modtype, pattern)
  if (any(sapply(reps, is.null))) return(NULL)
  m <- Reduce(function(a, b) merge(a, b, by = c("chr", "pos")), reps)
  if (!nrow(m)) return(NULL)
  m[, consensus := rowMeans(as.matrix(.SD)),
    .SDcols = setdiff(names(m), c("chr", "pos"))][, .(chr, pos, consensus)]
}


plot_consensus <- function(cons, g1, g2, modlabel) {
  l1 <- group_labels[g1]; l2 <- group_labels[g2]
  ggplot(cons, aes(x, y, color = abs(x - y) > delta)) +
    geom_point(alpha = 0.6, size = 1) +
    geom_abline(slope = 1, intercept = 0, linetype = "dashed", linewidth = 1.2) +
    scale_color_manual(values = c(`FALSE` = "darkgrey", `TRUE` = "red")) +
    coord_fixed(xlim = c(0, 1), ylim = c(0, 1)) +
    labs(title = sprintf("Consensus %s fraction\n%s vs %s", modlabel, l1, l2),
         x = l1, y = l2) +
    theme_bw(base_size = 24) +
    theme(legend.position = "none",
          plot.title  = element_text(face = "bold", hjust = 0.5, size = 28),
          axis.title  = element_text(size = 30, margin = margin(t = 20)),
          axis.text   = element_text(size = 20),
          plot.margin = margin(15, 25, 15, 25))
}


#one mod x contrast 
do_one <- function(modtype, ct, pattern) {
  modlabel <- mod_types[modtype]
  tag <- sprintf("[%s | %s]", modlabel, ct$name)
  c1 <- consensus(ct$g1, modtype, pattern)
  c2 <- consensus(ct$g2, modtype, pattern)
  if (is.null(c1) || is.null(c2)) {
    cat(sprintf("  %s SKIP: missing files for %s or %s\n", tag, ct$g1, ct$g2))
    return(FALSE)
  }
  setnames(c1, "consensus", "x"); setnames(c2, "consensus", "y")
  cons <- merge(c1, c2, by = c("chr", "pos"))
  if (nrow(cons) < 3) {
    cat(sprintf("  %s SKIP: only %d shared sites\n", tag, nrow(cons)))
    return(FALSE)
  }
  cat(sprintf("  %s %d sites | %d off-diagonal (|d|>%.2f)\n",
              tag, nrow(cons), sum(abs(cons$x - cons$y) > delta), delta))
  p <- plot_consensus(cons, ct$g1, ct$g2, modlabel)
  out_dir <- file.path(dir_out, modlabel)
  dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)
  out <- file.path(out_dir, sprintf("Consensus_%s_%s_vs_%s.png",
             modlabel, group_short[ct$g1], group_short[ct$g2]))
  ggsave(out, p, width = 9, height = 8, dpi = 300, limitsize = FALSE)
  cat(sprintf("        -> %s\n", basename(out)))
  TRUE
}



pattern <- detect_pattern()
mods <- detect_mods(pattern)
if (!length(mods)) stop("No modification files found in ", dir_in)
cat(sprintf("pattern: %s | mods(%d): %s\n\n", pattern, length(mods),
            paste(mods, collapse = ", ")))
