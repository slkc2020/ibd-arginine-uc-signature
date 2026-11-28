# 单基因纵向分解: golimumab responder (n=24) 主口径 + 全应答者 (n=32) 敏感性
suppressMessages({})
hub_up <- c("ASS1", "NOS2", "SMOX"); hub_dn <- c("OTC", "PADI2"); hub_all <- c(hub_up, hub_dn)
read_series <- function(path) {
  raw <- readLines(gzfile(path))
  tb <- which(raw == "!series_matrix_table_begin"); te <- which(raw == "!series_matrix_table_end")
  ex <- read.table(text = raw[(tb+1):(te-1)], header = TRUE, row.names = 1, check.names = FALSE, sep = "\t", comment.char = "")
  list(ex = ex, raw = raw)
}
parse_clin <- function(raw, n_samples) {
  char_rows <- raw[grepl("^!Sample_characteristics_ch1", raw)]
  clin <- vector("list", n_samples)
  for (row in char_rows) {
    vals <- strsplit(row, "\t")[[1]][-1]
    for (j in seq_len(min(length(vals), n_samples))) {
      v <- trimws(gsub('"', '', vals[j]))
      if (v != "" && grepl(":", v)) {
        kv <- strsplit(v, ":", fixed = TRUE)[[1]]
        clin[[j]][[trimws(kv[1])]] <- trimws(paste(kv[-1], collapse = ":"))
      }
    }
  }
  clin
}
safe_get <- function(cl, key) vapply(cl, function(x) { v <- x[[key]]; if (is.null(v)) NA_character_ else v }, character(1))
load_gpl_map <- function(gpl_path) {
  gpl <- readLines(gpl_path)
  gtb <- which(gpl == "!platform_table_begin"); gte <- which(gpl == "!platform_table_end")
  annot <- read.table(text = gpl[(gtb+1):(gte-1)], header = TRUE, sep = "\t", fill = TRUE, quote = "", comment.char = "", check.names = FALSE)
  sym <- gsub("\\s*///.*$", "", trimws(as.character(annot[["Gene Symbol"]])))
  data.frame(probe = as.character(annot$ID), symbol = sym, stringsAsFactors = FALSE)
}
gene_expr <- function(ex, map, genes) {
  out <- lapply(genes, function(g) {
    probs <- map$probe[grepl(paste0("(^|///)", g, "($|///)"), map$symbol)]
    if (length(probs) == 0) return(rep(NA_real_, ncol(ex)))
    sub <- ex[rownames(ex) %in% probs, , drop = FALSE]
    colMeans(sub, na.rm = TRUE)
  })
  X <- do.call(rbind, out); rownames(X) <- genes; X
}
s2 <- read_series("D:/IBDSJ/audit/data/raw/GSE92415_series_matrix.txt.gz")
n2 <- ncol(s2$ex)
c2 <- parse_clin(s2$raw, n2)
dis2 <- safe_get(c2, "disease"); vis2 <- safe_get(c2, "visit")
treat2 <- safe_get(c2, "treatment"); resp2 <- safe_get(c2, "wk6response")
sub2 <- safe_get(c2, "subject")
m2 <- load_gpl_map("D:/IBDSJ/audit/data/raw/GPL13158_full.txt")
X2 <- gene_expr(s2$ex, m2, hub_all)
Z2 <- t(scale(t(X2)))
pd <- read.csv("output/gse92415_paired_delta.csv")
run_decomp <- function(subs, label) {
  dz <- sapply(hub_all, function(g) {
    d <- numeric(length(subs))
    for (k in seq_along(subs)) {
      i0 <- which(sub2 == subs[k] & vis2 == "Week 0")
      i6 <- which(sub2 == subs[k] & vis2 == "Week 6")
      d[k] <- Z2[g, i6] - Z2[g, i0]
    }
    d
  })
  cat(sprintf("--- %s (n=%d) ---\n", label, length(subs)))
  for (g in hub_all) {
    wt <- wilcox.test(dz[, g])
    cat(sprintf("  %-5s 中位Δ=%+.3f p=%.4f\n", g, median(dz[, g]), wt$p.value))
  }
}
run_decomp(pd$subject[pd$treat == "golimumab" & pd$resp == "Yes"], "golimumab responder")
run_decomp(pd$subject[pd$resp == "Yes"], "all responders (both arms)")
cat("完成\n")
