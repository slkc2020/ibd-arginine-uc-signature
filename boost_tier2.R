# Tier 2 补强: (1) GSE16879 CD 方向一致性 + CD 配对分层
#             (2) GSE92415 诊断 AUC 1000 置换检验
#             (3) GSE92415 单基因纵向贡献分解
suppressMessages({ library(pROC) })
hub_up <- c("ASS1", "NOS2", "SMOX"); hub_dn <- c("OTC", "PADI2"); hub_all <- c(hub_up, hub_dn)
set.seed(20261127)

read_series <- function(path) {
  raw <- readLines(gzfile(path))
  tb <- which(raw == "!series_matrix_table_begin"); te <- which(raw == "!series_matrix_table_end")
  ex <- read.table(text = raw[(tb+1):(te-1)], header = TRUE, row.names = 1,
                   check.names = FALSE, sep = "\t", comment.char = "")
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
safe_get <- function(cl, key) vapply(cl, function(x) {
  v <- x[[key]]; if (is.null(v)) NA_character_ else v
}, character(1))
load_gpl_map <- function(gpl_path) {
  gpl <- readLines(gpl_path)
  gtb <- which(gpl == "!platform_table_begin"); gte <- which(gpl == "!platform_table_end")
  annot <- read.table(text = gpl[(gtb+1):(gte-1)], header = TRUE, sep = "\t",
                      fill = TRUE, quote = "", comment.char = "", check.names = FALSE)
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
fixed_score <- function(X) {
  z <- t(scale(t(X)))
  colMeans(z[hub_up, , drop = FALSE]) - colMeans(z[hub_dn, , drop = FALSE])
}
gpl570 <- load_gpl_map("D:/IBDSJ/audit/data/raw/GPL570_full.txt")

# ============ (1) GSE16879 CD 方向一致性 + CD 配对分层 ============
cat("================ (1) GSE16879 CD ================\n")
s1 <- read_series("D:/IBDSJ/audit/data/raw/GSE16879_series_matrix.txt.gz")
n1 <- ncol(s1$ex)
c1 <- parse_clin(s1$raw, n1)
dis1 <- safe_get(c1, "disease"); resp1 <- safe_get(c1, "response to infliximab")
time1 <- safe_get(c1, "before or after first infliximab treatment")
titles1 <- trimws(gsub('"', '', strsplit(s1$raw[grepl("^!Sample_title", s1$raw)][1], "\t")[[1]][-1]))
pair_id <- sub("_(beforeT|afterT)$", "", titles1)
X1 <- gene_expr(s1$ex, gpl570, hub_all)
train_dir <- c(OTC=-1, ASS1=1, NOS2=1, PADI2=-1, SMOX=1)
cd_b <- dis1 == "CD" & time1 == "Before first infliximab treatment"
ctl <- dis1 == "Control"
cat("CD before vs Control 方向 (与 UC 训练方向对比):\n")
for (g in hub_all) {
  d <- mean(X1[g, cd_b]) - mean(X1[g, ctl])
  cat(sprintf("  %s: %+.3f (训练方向 %+d) %s\n", g, d, train_dir[g],
              ifelse(sign(d) == train_dir[g], "一致✓", "相反✗")))
}
# CD 配对分层
cd_rows <- data.frame()
for (pid in unique(pair_id[dis1 == "CD"])) {
  idx <- dis1 == "CD" & pair_id == pid
  if (sum(idx & time1 == "Before first infliximab treatment") == 1 &&
      sum(idx & time1 == "After first infliximab treatment") == 1) {
    i_b <- which(idx & time1 == "Before first infliximab treatment")
    i_a <- which(idx & time1 == "After first infliximab treatment")
    cd_rows <- rbind(cd_rows, data.frame(pair = pid, resp = resp1[i_b],
      before = fixed_score(X1)[i_b], after = fixed_score(X1)[i_a],
      delta = fixed_score(X1)[i_a] - fixed_score(X1)[i_b], stringsAsFactors = FALSE))
  }
}
cat(sprintf("CD 配对: %d (R=%d, NR=%d)\n", nrow(cd_rows), sum(cd_rows$resp=="Yes"), sum(cd_rows$resp=="No")))
for (g in c("all", "Yes", "No")) {
  idx <- if (g == "all") rep(TRUE, nrow(cd_rows)) else cd_rows$resp == g
  wt <- wilcox.test(cd_rows$after[idx], cd_rows$before[idx], paired = TRUE)
  cat(sprintf("  resp=%-3s n=%-2d 中位 Δ=%+.3f p=%.3g\n", g, sum(idx),
              median(cd_rows$delta[idx]), wt$p.value))
}
if (sum(cd_rows$resp=="Yes") > 0 && sum(cd_rows$resp=="No") > 0) {
  wr <- wilcox.test(cd_rows$delta[cd_rows$resp=="Yes"], cd_rows$delta[cd_rows$resp=="No"])
  cat(sprintf("  CD 组间 rank-sum p=%.3g\n", wr$p.value))
}

# ============ (2) GSE92415 诊断 AUC 置换检验 ============
cat("\n================ (2) GSE92415 置换检验 ================\n")
s2 <- read_series("D:/IBDSJ/audit/data/raw/GSE92415_series_matrix.txt.gz")
n2 <- ncol(s2$ex)
c2 <- parse_clin(s2$raw, n2)
dis2 <- safe_get(c2, "disease"); vis2 <- safe_get(c2, "visit")
m2 <- load_gpl_map("D:/IBDSJ/audit/data/raw/GPL13158_full.txt")
X2 <- gene_expr(s2$ex, m2, hub_all)
ss2 <- fixed_score(X2)
is_hc <- dis2 != "Ulcerative Colitis (UC)"
w0 <- dis2 == "Ulcerative Colitis (UC)" & vis2 == "Week 0"
y <- factor(c(rep("UC", sum(w0)), rep("H", sum(is_hc))), levels = c("H", "UC"))
s <- c(ss2[w0], ss2[is_hc])
r_obs <- roc(y, s, quiet = TRUE)
cat(sprintf("观测 AUC = %.3f\n", r_obs$auc))
# 随机 5 基因集 (3up/2down) 1000 次
gpl_syms <- unique(m2$symbol[m2$symbol != ""])
random_auc <- numeric(1000)
for (i in 1:1000) {
  gs <- sample(gpl_syms, 5)
  Xr <- gene_expr(s2$ex, m2, gs)
  if (any(is.na(Xr))) { random_auc[i] <- NA; next }
  # 随机方向 3up/2down：固定分数用随机基因替换
  zr <- t(scale(t(Xr)))
  sr <- colMeans(zr[1:3, , drop = FALSE]) - colMeans(zr[4:5, , drop = FALSE])
  ro <- roc(y, c(sr[w0], sr[is_hc]), quiet = TRUE)
  random_auc[i] <- ro$auc
}
random_auc <- random_auc[!is.na(random_auc)]
cat(sprintf("置换 n=%d: 均值 AUC=%.3f SD=%.3f, 5-95%%: %.3f-%.3f\n",
            length(random_auc), mean(random_auc), sd(random_auc),
            quantile(random_auc, 0.05), quantile(random_auc, 0.95)))
cat(sprintf("超过观测值个数: %d / %d, 经验 p = %.4f\n",
            sum(random_auc >= r_obs$auc), length(random_auc),
            (1 + sum(random_auc >= r_obs$auc)) / (1 + length(random_auc))))

# ============ (3) GSE92415 单基因纵向贡献 ============
cat("\n================ (3) 单基因纵向 (GSE92415 responder, z 尺度) ================\n")
pd <- read.csv("output/gse92415_paired_delta.csv")
resp_subs <- pd$subject[pd$resp == "Yes"]
sub2 <- safe_get(c2, "subject")
# 用全队列 z 的基因矩阵
Z2 <- t(scale(t(X2)))
per_gene <- data.frame()
for (g in hub_all) {
  dz <- numeric(length(resp_subs))
  for (k in seq_along(resp_subs)) {
    i0 <- which(sub2 == resp_subs[k] & vis2 == "Week 0")
    i6 <- which(sub2 == resp_subs[k] & vis2 == "Week 6")
    dz[k] <- Z2[g, i6] - Z2[g, i0]
  }
  wt <- wilcox.test(dz, paired = FALSE)
  per_gene <- rbind(per_gene, data.frame(gene = g, median_delta = median(dz), p = wt$p.value))
}
per_gene$expected <- ifelse(per_gene$gene %in% hub_up, "down (up-gene 回落)", "up (down-gene 回升)")
print(per_gene, row.names = FALSE)
cat("================ Tier 2 完成 ================\n")
