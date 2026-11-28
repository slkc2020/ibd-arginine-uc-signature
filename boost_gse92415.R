# GSE92415 (PURSUIT-SC golimumab 诱导试验) 固定签名分析
# 口径 = 手稿 4.4：multi-probe mean 聚合 + 队列内 gene-wise z-scaling +
#        score = mean z(ASS1,NOS2,SMOX) - mean z(OTC,PADI2)，零 refitting
# 含 GSE75214 阳性对照（复现手稿 2.4 三态数字，验证口径一致性）
suppressMessages({ library(pROC) })
hub_up  <- c("ASS1", "NOS2", "SMOX")
hub_dn  <- c("OTC", "PADI2")
hub_all <- c(hub_up, hub_dn)

# ---------- 通用函数 ----------
read_series <- function(path) {
  raw <- readLines(gzfile(path))
  tb <- which(raw == "!series_matrix_table_begin"); te <- which(raw == "!series_matrix_table_end")
  ex <- read.table(text = raw[(tb+1):(te-1)], header = TRUE, row.names = 1,
                   check.names = FALSE, sep = "\t", comment.char = "")
  list(ex = ex, raw = raw)
}
# 逐列解析 ch1 多行字段（处理字段错位）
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
# 平台注释 -> 探针-基因映射（第一符号）
load_gpl_map <- function(gpl_path, col_sym, use_gene_assignment = FALSE) {
  gpl <- readLines(gpl_path)
  gtb <- which(gpl == "!platform_table_begin"); gte <- which(gpl == "!platform_table_end")
  annot <- read.table(text = gpl[(gtb+1):(gte-1)], header = TRUE, sep = "\t",
                      fill = TRUE, quote = "", comment.char = "", check.names = FALSE)
  if (use_gene_assignment) {
    esym <- function(x) sapply(strsplit(as.character(x), "///"),
                               function(p) trimws(strsplit(p, "//")[[1]][2]))
    sym <- sapply(annot$gene_assignment, function(x) paste(unique(esym(x)), collapse = "///"))
  } else {
    sym <- gsub("\\s*///.*$", "", trimws(as.character(annot[[col_sym]])))
  }
  data.frame(probe = as.character(annot$ID), symbol = sym, stringsAsFactors = FALSE)
}
# 多探针均值聚合
gene_expr <- function(ex, map, genes) {
  out <- lapply(genes, function(g) {
    probs <- map$probe[grepl(paste0("(^|///)", g, "($|///)"), map$symbol)]
    if (length(probs) == 0) return(rep(NA_real_, ncol(ex)))
    sub <- ex[rownames(ex) %in% probs, , drop = FALSE]
    colMeans(sub, na.rm = TRUE)
  })
  X <- do.call(rbind, out); rownames(X) <- genes; X
}
# 固定方向加权分数（队列内 z-scaling）
fixed_score <- function(X) {
  z <- t(scale(t(X)))
  colMeans(z[hub_up, , drop = FALSE]) - colMeans(z[hub_dn, , drop = FALSE])
}

cat("================ GSE75214 阳性对照（复现手稿 2.4 三态） ================\n")
s1 <- read_series("D:/IBDSJ/audit/data/raw/GSE75214_series_matrix.txt.gz")
n1 <- ncol(s1$ex)
c1 <- parse_clin(s1$raw, n1)
dv1 <- sapply(c1, function(x) x[["disease"]])
tv1 <- sapply(c1, function(x) x[["tissue"]])
av1 <- sapply(c1, function(x) x[["disease activity"]])
stopifnot(length(dv1) == n1)
m1 <- load_gpl_map("D:/IBDSJ/audit/data/raw/GPL6244_full.txt", col_sym = "gene_assignment", use_gene_assignment = TRUE)
X1 <- gene_expr(s1$ex, m1, hub_all)
ss1 <- fixed_score(X1)
sel1 <- tv1 == "colon" & (dv1 == "ulcerative colitis" | av1 == "normal")
grp1 <- ifelse(dv1 == "ulcerative colitis" & av1 == "active", "UC_active",
        ifelse(dv1 == "ulcerative colitis" & av1 == "inactive", "UC_inactive", "Normal"))
y1 <- factor(grp1[sel1], levels = c("Normal", "UC_inactive", "UC_active"))
ss1s <- ss1[sel1]
cat(sprintf("n: %s\n", paste(paste0(names(table(y1)), "=", as.integer(table(y1))), collapse=", ")))
cat("分数均值(全队列z):", paste(levels(y1), round(tapply(ss1s, y1, mean), 3), sep="=", collapse=", "), "\n")
# 子集内 z-scaling 变体（对比手稿 -2.61/-1.65/+0.90 的口径）
zsub <- t(scale(t(X1[, sel1])))
ss1_sub <- colMeans(zsub[hub_up, , drop = FALSE]) - colMeans(zsub[hub_dn, , drop = FALSE])
cat("分数均值(子集内z):", paste(levels(y1), round(tapply(ss1_sub, y1, mean), 3), sep="=", collapse=", "), "\n")
sp1 <- cor.test(ss1s, as.numeric(y1), method = "spearman")
cat(sprintf("Spearman rho=%.3f p=%.3g (手稿 0.788)\n", sp1$estimate, sp1$p.value))
y_ai <- droplevels(y1[y1 %in% c("UC_active","UC_inactive")])
r_ai <- roc(y_ai, ss1s[y1 %in% c("UC_active","UC_inactive")], quiet=TRUE)
cat(sprintf("active vs inactive AUC=%.3f (期望 0.980)\n", r_ai$auc))
y_ac <- droplevels(y1[y1 %in% c("UC_active","Normal")])
r_ac <- roc(y_ac, ss1s[y1 %in% c("UC_active","Normal")], quiet=TRUE)
y_ic <- droplevels(y1[y1 %in% c("UC_inactive","Normal")])
r_ic <- roc(y_ic, ss1s[y1 %in% c("UC_inactive","Normal")], quiet=TRUE)
cat(sprintf("active vs control AUC=%.3f (期望 0.996) | inactive vs control AUC=%.3f (期望 0.895)\n", r_ac$auc, r_ic$auc))

cat("\n================ GSE92415 固定签名全套 ================\n")
s2 <- read_series("D:/IBDSJ/audit/data/raw/GSE92415_series_matrix.txt.gz")
n2 <- ncol(s2$ex)
c2 <- parse_clin(s2$raw, n2)
titles2 <- trimws(gsub('"', '', strsplit(s2$raw[grepl("^!Sample_title", s2$raw)][1], "\t")[[1]][-1]))
dis2  <- sapply(c2, function(x) x[["disease"]])
vis2  <- sapply(c2, function(x) x[["visit"]])
resp2 <- sapply(c2, function(x) x[["wk6response"]])
treat2<- sapply(c2, function(x) x[["treatment"]])
subj2 <- sapply(c2, function(x) x[["subject"]])
mayo2 <- suppressWarnings(as.numeric(sapply(c2, function(x) x[["mayo score"]])))
is_uc <- dis2 == "Ulcerative Colitis (UC)"
is_hc <- !is_uc
cat(sprintf("n=%d (UC=%d, Healthy=%d)\n", n2, sum(is_uc), sum(is_hc)))
cat(sprintf("UC: Week0=%d Week6=%d | golimumab=%d placebo=%d | wk6R Yes=%d No=%d\n",
            sum(is_uc & vis2=="Week 0"), sum(is_uc & vis2=="Week 6"),
            sum(is_uc & treat2=="golimumab"), sum(is_uc & treat2=="Placebo"),
            sum(is_uc & resp2=="Yes"), sum(is_uc & resp2=="No")))

# 表达 + 固定分数（GPL13158 与训练集 GSE87466 同平台）
m2 <- load_gpl_map("D:/IBDSJ/audit/data/raw/GPL13158_full.txt", col_sym = "Gene Symbol")
X2 <- gene_expr(s2$ex, m2, hub_all)
probe_count <- sapply(hub_all, function(g) {
  sum(grepl(paste0("(^|///)", g, "($|///)"), m2$symbol))
})
cat("探针数 per gene:", paste(paste0(hub_all, "=", probe_count), collapse=", "), "\n")
ss2 <- fixed_score(X2)

# ---- 方向一致性（UC W0 vs Healthy）----
cat("\n--- 5/5 方向一致性 (UC Week0 - Healthy) ---\n")
w0 <- is_uc & vis2 == "Week 0"
train_dir <- c(OTC=-1, ASS1=1, NOS2=1, PADI2=-1, SMOX=1)
for (g in hub_all) {
  d <- mean(X2[g, w0]) - mean(X2[g, is_hc])
  cat(sprintf("  %s: %+.3f (期望 %+d) %s\n", g, d, train_dir[g],
              ifelse(sign(d) == train_dir[g], "✓", "✗")))
}

# ---- 分析 A: 连续 Mayo 相关 ----
cat("\n--- 分析 A: 固定签名 vs 连续 Mayo (0-12) ---\n")
for (sub_name in c("pooled_all_UC", "Week 0", "Week 6")) {
  idx <- is_uc & (sub_name != "pooled_all_UC" & vis2 == sub_name | sub_name == "pooled_all_UC")
  sp <- cor.test(ss2[idx], mayo2[idx], method = "spearman")
  pe <- cor.test(ss2[idx], mayo2[idx], method = "pearson")
  cat(sprintf("  %-14s n=%-4d Spearman rho=%+.3f p=%.3g | Pearson r=%+.3f p=%.3g | mayo范围 %d-%d\n",
              sub_name, sum(idx), sp$estimate, sp$p.value, pe$estimate, pe$p.value,
              min(mayo2[idx], na.rm=TRUE), max(mayo2[idx], na.rm=TRUE)))
}
# Week6 按响应分层相关
idx_r <- is_uc & vis2 == "Week 6" & resp2 == "Yes"
idx_nr <- is_uc & vis2 == "Week 6" & resp2 == "No"
for (nm in c("W6_responder", "W6_nonresponder")) {
  idx <- if (nm == "W6_responder") idx_r else idx_nr
  sp <- cor.test(ss2[idx], mayo2[idx], method = "spearman")
  cat(sprintf("  %-14s n=%-4d rho=%+.3f p=%.3g\n", nm, sum(idx), sp$estimate, sp$p.value))
}

# ---- 分析 B: Week0 -> Week6 纵向配对 ----
cat("\n--- 分析 B: 纵向配对 (65 对) ---\n")
pairs_w0w6 <- subj2[is_uc & vis2 == "Week 0"] %in% subj2[is_uc & vis2 == "Week 6"]
subs_paired <- intersect(subj2[is_uc & vis2 == "Week 0"], subj2[is_uc & vis2 == "Week 6"])
cat(sprintf("配对 subject: %d\n", length(subs_paired)))
delta_list <- data.frame(subject=character(), w0=numeric(), w6=numeric(),
                         delta=numeric(), resp=character(), treat=character(),
                         mayo_w0=numeric(), mayo_w6=numeric(), stringsAsFactors=FALSE)
for (s in subs_paired) {
  i0 <- which(is_uc & vis2 == "Week 0" & subj2 == s)
  i6 <- which(is_uc & vis2 == "Week 6" & subj2 == s)
  if (length(i0) == 1 && length(i6) == 1) {
    delta_list <- rbind(delta_list, data.frame(
      subject=s, w0=ss2[i0], w6=ss2[i6], delta=ss2[i6]-ss2[i0],
      resp=resp2[i6], treat=treat2[i6],
      mayo_w0=mayo2[i0], mayo_w6=mayo2[i6], stringsAsFactors=FALSE))
  }
}
cat(sprintf("有效配对: %d\n", nrow(delta_list)))
res_y <- delta_list$resp == "Yes"
cat(sprintf("responder 对: %d, non-responder 对: %d\n", sum(res_y), sum(!res_y)))
cat("\n组内检验 (Wilcoxon signed-rank, W6 vs W0):\n")
for (g in c("all", "Yes", "No")) {
  idx <- if (g == "all") rep(TRUE, nrow(delta_list)) else delta_list$resp == g
  wt <- wilcox.test(delta_list$w6[idx], delta_list$w0[idx], paired = TRUE)
  cat(sprintf("  wk6resp=%-3s n=%-2d 中位 Δ=%+.3f 均值Δ=%+.3f p=%.3g\n",
              g, sum(idx), median(delta_list$delta[idx]), mean(delta_list$delta[idx]), wt$p.value))
}
cat("\n组间检验 (responder vs non-responder 的 Δ):\n")
wr <- wilcox.test(delta_list$delta[res_y], delta_list$delta[!res_y])
cat(sprintf("  rank-sum p=%.3g (R 中位 Δ=%+.3f, NR 中位 Δ=%+.3f)\n",
            wr$p.value, median(delta_list$delta[res_y]), median(delta_list$delta[!res_y])))
cat("\n按治疗组分层 (golimumab vs placebo):\n")
for (t in c("golimumab", "Placebo")) {
  idx <- delta_list$treat == t
  if (sum(idx) > 0) {
    wt <- wilcox.test(delta_list$w6[idx], delta_list$w0[idx], paired = TRUE)
    cat(sprintf("  %-10s n=%-2d 中位 Δ=%+.3f p=%.3g\n", t, sum(idx),
                median(delta_list$delta[idx]), wt$p.value))
  }
}
# Δscore vs Δmayo 相关（纵向变化一致性）
delta_mayo <- delta_list$mayo_w6 - delta_list$mayo_w0
sp_dm <- cor.test(delta_list$delta, delta_mayo, method = "spearman")
cat(sprintf("\nΔscore vs Δmayo 相关: rho=%+.3f p=%.3g (n=%d)\n",
            sp_dm$estimate, sp_dm$p.value, sum(!is.na(delta_mayo))))

# ---- 分析 C: 诊断 AUC（固定分数，无 refitting）----
cat("\n--- 分析 C: 诊断 AUC (Healthy vs UC, 固定分数) ---\n")
r_w0 <- roc(factor(c(rep("UC", sum(w0)), rep("H", sum(is_hc))), levels=c("H","UC")),
            c(ss2[w0], ss2[is_hc]), quiet=TRUE)
cat(sprintf("Healthy(21) vs UC-Week0(%d): AUC=%.3f (95%%CI %.3f-%.3f)\n",
            sum(w0), r_w0$auc, ci.auc(r_w0)[1], ci.auc(r_w0)[3]))
r_w6 <- roc(factor(c(rep("UC", sum(is_uc & vis2=="Week 6")), rep("H", sum(is_hc))), levels=c("H","UC")),
            c(ss2[is_uc & vis2=="Week 6"], ss2[is_hc]), quiet=TRUE)
cat(sprintf("Healthy(21) vs UC-Week6(%d): AUC=%.3f (95%%CI %.3f-%.3f)\n",
            sum(is_uc & vis2=="Week 6"), r_w6$auc, ci.auc(r_w6)[1], ci.auc(r_w6)[3]))

# ---- 落盘 ----
safe_get <- function(cl, key) vapply(cl, function(x) {
  v <- x[[key]]; if (is.null(v)) NA_character_ else v
}, character(1))
out_dir <- "D:/Hermes/IBD-2/ibd_sl_diag/output"
score_tab <- data.frame(sample = titles2, group = ifelse(is_uc, "UC", "Healthy"),
                        visit = safe_get(c2, "visit"), treatment = safe_get(c2, "treatment"),
                        wk6response = safe_get(c2, "wk6response"),
                        mayo = safe_get(c2, "mayo score"), subject = safe_get(c2, "subject"),
                        score = ss2, stringsAsFactors = FALSE,
                        ASS1 = X2["ASS1", ], NOS2 = X2["NOS2", ], SMOX = X2["SMOX", ],
                        OTC = X2["OTC", ], PADI2 = X2["PADI2", ])
write.csv(score_tab, file.path(out_dir, "gse92415_scores.csv"), row.names = FALSE)
write.csv(delta_list, file.path(out_dir, "gse92415_paired_delta.csv"), row.names = FALSE)
cat("\n已落盘: output/gse92415_scores.csv, output/gse92415_paired_delta.csv\n")
cat("================ GSE92415 完成 ================\n")
