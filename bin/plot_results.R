#!/usr/bin/env Rscript
# Results plots for one condition (DL-117, DL-123, DL-124).
#   1 feature classes (capped / noncapped by class)          <prefix>.feature_classes.pdf + <prefix>.feature_classes_mqc.tsv
#   2 cap fraction histogram (uG / 5P, cutoff marked)         <prefix>.cap_fraction.pdf
#   with cleavage tables (<sample>.<class>.<table>.tsv in --cleavage_dir):
#   3 significant sites per sRNA, one bar per replicate       <prefix>.significant_sites.pdf + <prefix>.significant_sites_mqc.tsv
#   4 fold change vs adjusted p, per sample and class         <sample>.<class>.volcano.pdf
#   5 nanoPARE's ECDF pages (EndCut_step2.v03.git.R l.207-223), one page per sRNA
#                                                             <sample>.<class>.w<window>.ecdf.pdf
suppressPackageStartupMessages({
    library(optparse)
    library(ggplot2)
})

opt <- parse_args(OptionParser(option_list = list(
    make_option("--capped", type = "character"),
    make_option("--noncapped", type = "character"),
    make_option("--cleavage_dir", type = "character", default = ""),
    make_option("--prefix", type = "character"),
    make_option("--min_uug", type = "double", default = 0.1),
    make_option("--fc_min", type = "double", default = 1.0),
    make_option("--padj_max", type = "double", default = 0.05)
)))
for (o in c("capped", "noncapped", "prefix")) if (is.null(opt[[o]])) stop("--", o, " is required")

CLASSES <- c("S", "P", "D", "U", "I", "A", "IA", "N")
CLASS_LABELS <- c(S = "S single-exon gene", P = "P 5'-terminal exon", D = "D other exon", U = "U upstream",
                  I = "I intron", A = "A antisense exon", IA = "IA antisense intron", N = "N no gene")
theme_set(theme_bw(base_size = 11))

read_bed <- function(path, kind) {
    cols <- c("chrom", "start", "end", "name", "peak", "strand", "gene", "distance", "class", "ug_fraction")
    if (file.info(path)$size == 0) {
        return(data.frame(class = character(), ug_fraction = numeric(), kind = character()))
    }
    d <- read.delim(path, header = FALSE, col.names = cols, colClasses = "character", quote = "")
    data.frame(class = d$class, ug_fraction = as.numeric(d$ug_fraction), kind = kind)
}
read_tsv <- function(path) read.delim(path, check.names = FALSE, stringsAsFactors = FALSE, quote = "")
empty_plot <- function(title, msg) {
    ggplot() + annotate("text", x = 0, y = 0, label = msg) + theme_void() + ggtitle(title)
}

features <- rbind(read_bed(opt$capped, "capped"), read_bed(opt$noncapped, "noncapped"))
features$class <- factor(features$class, levels = CLASSES)

# 1. feature classes
counts <- as.data.frame(table(kind = factor(features$kind, levels = c("capped", "noncapped")), class = features$class))
p1 <- if (nrow(features) == 0) empty_plot(opt$prefix, "no features") else
    ggplot(counts, aes(x = kind, y = Freq, fill = class)) +
        geom_col(width = 0.6) +
        scale_fill_brewer(palette = "Paired", labels = CLASS_LABELS, drop = FALSE) +
        labs(title = paste0(opt$prefix, ": 5' end features by class"), x = NULL, y = "Features", fill = "Class")
ggsave(paste0(opt$prefix, ".feature_classes.pdf"), p1, width = 6, height = 5)
wide <- reshape(counts, idvar = "kind", timevar = "class", direction = "wide")
names(wide) <- sub("^Freq\\.", "", names(wide))
wide$Sample <- paste(opt$prefix, wide$kind)
write.table(wide[, c("Sample", CLASSES)], paste0(opt$prefix, ".feature_classes_mqc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# 2. cap fraction
p2 <- if (nrow(features) == 0) empty_plot(opt$prefix, "no features") else
    ggplot(features, aes(x = ug_fraction, fill = kind)) +
        geom_histogram(binwidth = 0.02, boundary = 0, position = "stack") +
        geom_vline(xintercept = opt$min_uug, linetype = "dashed") +
        scale_fill_manual(values = c(capped = "#1B6A86", noncapped = "#B9C1CA")) +
        labs(title = paste0(opt$prefix, ": cap fraction of 5' end features"),
             subtitle = paste0("dashed line: --min_uug ", opt$min_uug, " (capped at or above)"),
             x = "uG / 5P reads in the feature", y = "Features", fill = NULL)
ggsave(paste0(opt$prefix, ".cap_fraction.pdf"), p2, width = 7, height = 4.5)

# cleavage tables: <sample>.<class>.<table>.tsv
files <- if (nzchar(opt$cleavage_dir) && dir.exists(opt$cleavage_dir)) list.files(opt$cleavage_dir, pattern = "\\.tsv(\\.gz)?$", full.names = TRUE) else character()
pat <- "^(.+)\\.([^.]+)\\.(detected_sites|significant_sites|window_tests|shuffled_values)\\.tsv(\\.gz)?$"
files <- files[grepl(pat, basename(files))]
if (length(files) == 0) quit(save = "no", status = 0)
meta <- data.frame(path = files, sample = sub(pat, "\\1", basename(files)), class = sub(pat, "\\2", basename(files)),
                   table = sub(pat, "\\3", basename(files)), stringsAsFactors = FALSE)
get_table <- function(s, cl, t) {
    p <- meta$path[meta$sample == s & meta$class == cl & meta$table == t]
    if (length(p) == 1) read_tsv(p) else NULL
}
samples <- sort(unique(meta$sample))
srna_classes <- sort(unique(meta$class))

# 3. significant sites per sRNA, replicate bars
sig <- do.call(rbind, lapply(seq_len(nrow(meta)), function(i) {
    if (meta$table[i] != "significant_sites") return(NULL)
    d <- read_tsv(meta$path[i])
    if (nrow(d) == 0) return(NULL)
    data.frame(sample = meta$sample[i], class = meta$class[i], sRNA = d$sRNA)
}))
p3 <- if (is.null(sig)) empty_plot(opt$prefix, "no significant sites") else {
    n <- aggregate(list(sites = rep(1, nrow(sig))), sig[, c("sample", "class", "sRNA")], sum)
    ggplot(n, aes(x = sRNA, y = sites, fill = sample)) +
        geom_col(position = position_dodge(preserve = "single"), width = 0.8) +
        facet_grid(. ~ class, scales = "free_x", space = "free_x") +
        scale_y_continuous(breaks = function(l) unique(floor(pretty(seq(0, max(l[2], 1)))))) +
        labs(title = paste0(opt$prefix, ": significant cleavage sites per small RNA"), x = NULL, y = "Sites", fill = "Replicate") +
        theme(axis.text.x = element_text(angle = 45, hjust = 1))
}
ggsave(paste0(opt$prefix, ".significant_sites.pdf"), p3, width = max(6, 1 + 0.5 * length(unique(sig$sRNA)) * max(1, length(samples)) / 2), height = 5, limitsize = FALSE)
mqc3 <- data.frame(Sample = samples)
for (cl in srna_classes) mqc3[[cl]] <- vapply(samples, function(s) if (is.null(sig)) 0L else sum(sig$sample == s & sig$class == cl), integer(1))
write.table(mqc3, paste0(opt$prefix, ".significant_sites_mqc.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

for (s in samples) for (cl in srna_classes) {
    # 4. fold change vs adjusted p
    det <- get_table(s, cl, "detected_sites")
    if (!is.null(det)) {
        title <- paste0(s, ", ", cl, ": detected cleavage sites")
        p4 <- if (nrow(det) == 0) empty_plot(title, "no detected sites") else {
            det$padj <- pmax(as.numeric(det$adj.p.val), 1e-16)
            det$significant <- as.numeric(det$fold.change) > opt$fc_min & as.numeric(det$adj.p.val) < opt$padj_max
            sg <- get_table(s, cl, "significant_sites")
            if (!is.null(sg)) det$significant <- paste(det$target.transcript, det$sRNA, det$slice.site) %in% paste(sg$target.transcript, sg$sRNA, sg$slice.site)
            det$x <- log2(as.numeric(det$fold.change))
            det$y <- -log10(det$padj)
            # sites on the same point (often padj 0) get one stacked label, not overprinted ones
            lab <- det[det$significant, c("x", "y", "interaction")]
            if (nrow(lab) > 0) lab <- aggregate(interaction ~ x + y, data = lab, FUN = function(v) paste(unique(v), collapse = "\n"))
            ggplot(det, aes(x = x, y = y, colour = significant)) +
                geom_hline(yintercept = -log10(opt$padj_max), linetype = "dashed", colour = "grey50") +
                geom_vline(xintercept = log2(opt$fc_min), linetype = "dashed", colour = "grey50") +
                geom_point(size = 2, alpha = 0.8) +
                geom_text(data = lab, aes(x = x, y = y, label = interaction), inherit.aes = FALSE, colour = "#A84E16",
                          size = 2.5, hjust = 1.08, vjust = 1, lineheight = 0.9) +
                scale_y_continuous(expand = expansion(mult = c(0.05, 0.08))) +
                scale_colour_manual(values = c(`TRUE` = "#A84E16", `FALSE` = "grey60"), labels = c(`TRUE` = "significant", `FALSE` = "not significant")) +
                labs(title = title, subtitle = "adjusted p of 0 drawn at 1e-16", x = "log2 fold change (site vs flanks)", y = "-log10 adjusted p", colour = NULL)
        }
        ggsave(paste0(s, ".", cl, ".volcano.pdf"), p4, width = 7, height = 5.5)
    }
    # 5. ECDF pages, one per sRNA (as the original's <sRNA>.<sample>.fc.ecdf.pdf)
    tests <- get_table(s, cl, "window_tests")
    shuf <- get_table(s, cl, "shuffled_values")
    if (is.null(tests) || is.null(shuf)) next
    names_map <- if (!is.null(det) && nrow(det) > 0) setNames(det$common.name, paste(det$target.transcript, det$sRNA)) else character()
    for (w in sort(unique(tests$window))) {
        pdf(paste0(s, ".", cl, ".w", w, ".ecdf.pdf"), width = 5, height = 8, useDingbats = FALSE)
        tw <- tests[tests$window == w, ]
        if (nrow(tw) == 0) print(empty_plot(paste0(s, ", ", cl, ", window ", w), "no tested sites"))
        for (r in sort(unique(tw$sRNA))) {
            t <- tw[tw$sRNA == r, ]
            sh <- shuf[shuf$window == w & shuf$sRNA == r, ]
            if (nrow(sh) == 0) {
                print(empty_plot(paste0("Detected ", r, " sites in ", s), paste0("window ", w, " nt; test n = ", nrow(t), "\nno shuffled sites to compare with: p = 1")))
                next
            }
            lab <- names_map[paste(t$Transcript, r)]
            t$label <- ifelse(is.na(lab) | lab == "" | lab == "NA", t$Transcript, paste0(t$Transcript, "/", lab))
            long_t <- rbind(
                data.frame(metric = "Fold change", x = as.numeric(t$fold.change), label = t$label),
                data.frame(metric = "Allen score", x = as.numeric(t$AllenScore), label = t$label))
            long_s <- rbind(
                data.frame(metric = rep("Fold change", nrow(sh)), x = as.numeric(sh$fold.change)),
                data.frame(metric = rep("Allen score", nrow(sh)), x = as.numeric(sh$AllenScore)))
            long_t$y <- NA_real_
            for (m in c("Fold change", "Allen score")) {
                v <- long_s$x[long_s$metric == m]
                if (length(v) > 0) long_t$y[long_t$metric == m] <- ecdf(v)(long_t$x[long_t$metric == m])
            }
            lvl <- c("Fold change", "Allen score")
            long_t$metric <- factor(long_t$metric, lvl); long_s$metric <- factor(long_s$metric, lvl)
            g <- ggplot() +
                { if (nrow(long_s) > 0) stat_ecdf(data = long_s, aes(x = x), geom = "step", colour = "black") } +
                geom_point(data = long_t[!is.na(long_t$y), ], aes(x = x, y = y, colour = metric), size = 2.5, show.legend = FALSE) +
                geom_text(data = long_t[!is.na(long_t$y), ], aes(x = x, y = y, label = label, colour = metric), size = 2.2, vjust = 1.6, show.legend = FALSE) +
                scale_colour_manual(values = c(`Fold change` = "coral", `Allen score` = "slateblue")) +
                facet_wrap(~metric, ncol = 1, scales = "free_x", drop = FALSE) +
                coord_cartesian(ylim = c(0, 1)) +
                labs(title = paste0("Detected ", r, " sites in ", s),
                     subtitle = paste0("window ", w, " nt; test n = ", nrow(t), ", shuffled n = ", nrow(sh)),
                     x = NULL, y = "Proportion of shuffled sites")
            print(g)
        }
        invisible(dev.off())
    }
}
