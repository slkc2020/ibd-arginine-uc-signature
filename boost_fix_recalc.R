# 修复轮重算: (1) GSE92415 治疗臂×应答四格 (2) GSE75214 三态 SD/rho 口径 (3) GSE16879 基线 AUC 统一口径
suppressMessages({ library(pROC) })
hub_up <- c("ASS1", "NOS2", "SMOX"); hub_dn <- c("OTC", "PADI2"); hub_all <- c(hub_up, hub_dn)

# ---------- (1) GSE92415 四格 ----------
cat("========== (1) GSE92415 治疗臂 x 应答 四格 ==========\n")
pd <- read.csv("output/gse92415_paired_delta.csv")
for (trt in c("golimumab", "Placebo")) {
  idx <- pd$treat == trt
  cat(sprintf("\n--- %s 臂 (n=%d 对) ---\n", trt, sum(idx)))
  for (resp in c("Yes", "No")) {
    r <- pd$treat == trt & pd$resp == resp
    if (sum(r) >= 2) {
      wt <- wilcox.test(pd$w6[r], pd$w0[r], paired = TRUE)
      cat(sprintf("  resp=%s n=%-2d 中位Δ=%+.3f 均值Δ=%+.3f 配对p=%.4f\n",
                  resp, sum(r), median(pd$delta[r]), mean(pd$delta[r]), wt$p.value))
    }
  }
  rY <- pd$treat == trt & pd$resp == "Yes"
  rN <- pd$treat == trt & pd$resp == "No"
  if (sum(rY) >= 2 && sum(rN) >= 2) {
    wr <- wilcox.test(pd$delta[rY], pd$delta[rN])
    cat(sprintf("  组间 rank-sum p=%.4f (R 中位Δ=%+.3f vs NR 中位Δ=%+.3f)\n",
                wr$p.value, median(pd$delta[rY]), median(pd$delta[rN])))
  }
}
# 全部 65 对（含 placebo）按临床应答
cat("\n--- 全部 65 对按 wk6 临床应答（敏感性） ---\n")
rY <- pd$resp == "Yes"; rN <- pd$resp == "No"
wt <- wilcox.test(pd$w6[rY], pd$w0[rY], paired = TRUE)
cat(sprintf("  R n=%d 配对p=%.4f 中位Δ=%+.3f\n", sum(rY), wt$p.value, median(pd$delta[rY])))
wt2 <- wilcox.test(pd$w6[rN], pd$w0[rN], paired = TRUE)
cat(sprintf("  NR n=%d 配对p=%.4f 中位Δ=%+.3f\n", sum(rN), wt2$p.value, median(pd$delta[rN])))
wr <- wilcox.test(pd$delta[rY], pd$delta[rN])
cat(sprintf("  组间 p=%.4f\n", wr$p.value))

# ---------- (2) GSE75214 三态 SD/rho (子集内 z 口径) ----------
cat("\n========== (2) GSE75214 三态 (子集内 z) ==========\n")
raw <- readLines(gzfile("D:/IBDSJ/audit/data/raw/GSE75214_series_matrix.txt.gz"))
tb <- which(raw == "!series_matrix_table_begin"); te <- which(raw == "!series_matrix_table_end")
ex <- read.table(text = raw[(tb+1):(te-1)], header = TRUE, row.names = 1, check.names = FALSE, sep = "\t")
char_rows <- raw[grepl("^!Sample_characteristics_ch1", raw)]
getc <- function(pat) {
  ln <- char_rows[grepl(pat, char_rows)][1]
  trimws(sub("^[^:]+:", "", gsub('"', '', strsplit(ln, "\t")[[1]][-1])))
}
dv <- getc("disease:"); tv <- getc("tissue:"); av <- getc("disease activity:")
gpl <- readLines("D:/IBDSJ/audit/data/raw/GPL6244_full.txt")
gtb <- which(gpl == "!platform_table_begin"); gte <- which(gpl == "!platform_table_end")
an <- read.table(text = gpl[(gtb+1):(gte-1)], header = TRUE, sep = "\t", fill = TRUE, quote = "", comment.char = "", check.names = FALSE)
esym <- function(x) sapply(strsplit(as.character(x), "///"), function(p) trimws(strsplit(p, "//")[[1]][2]))
an$sym <- sapply(an$gene_assignment, function(x) paste(unique(esym(x)), collapse = "///"))
sel <- tv == "colon" & (dv == "ulcerative colitis" | av == "normal")
grp <- ifelse(dv == "ulcerative colitis" & av == "active", "UC_active",
       ifelse(dv == "ulcerative colitis" & av == "inactive", "UC_inactive", "Normal"))
X <- sapply(hub_all, function(g) {
  probs <- an$ID[grepl(paste0("(^|///)", g, "($|///)"), an$sym)]
  colMeans(ex[rownames(ex) %in% probs, sel, drop = FALSE])
})
z <- scale(X)
ss <- rowMeans(z[, hub_up]) - rowMeans(z[, hub_dn])
y3 <- factor(grp[sel], levels = c("Normal", "UC_inactive", "UC_active"))
for (g in levels(y3)) {
  cat(sprintf("  %-12s mean=%+.3f SD=%.3f n=%d\n", g, mean(ss[y3==g]), sd(ss[y3==g]), sum(y3==g)))
}
sp <- cor.test(ss, as.numeric(y3), method = "spearman")
cat(sprintf("  Spearman rho=%.3f p=%.3g\n", sp$estimate, sp$p.value))
y_ic <- droplevels(y3[y3 %in% c("UC_inactive","Normal")])
r_ic <- roc(y_ic, ss[y3 %in% c("UC_inactive","Normal")], quiet=TRUE)
cat(sprintf("  inactive vs control AUC=%.3f (CI %.3f-%.3f)\n", r_ic$auc, ci.auc(r_ic)[1], ci.auc(r_ic)[3]))
y_ai <- droplevels(y3[y3 %in% c("UC_active","UC_inactive")])
r_ai <- roc(y_ai, ss[y3 %in% c("UC_active","UC_inactive")], quiet=TRUE)
cat(sprintf("  active vs inactive AUC=%.3f (CI %.3f-%.3f)\n", r_ai$auc, ci.auc(r_ai)[1], ci.auc(r_ai)[3]))

# ---------- (3) GSE16879 基线 AUC (全队列 z, 多探针均值口径) ----------
cat("\n========== (3) GSE16879 基线 AUC ==========\n")
raw2 <- readLines(gzfile("D:/IBDSJ/audit/data/raw/GSE16879_series_matrix.txt.gz"))
tb2 <- which(raw2 == "!series_matrix_table_begin"); te2 <- which(raw2 == "!series_matrix_table_end")
ex2 <- read.table(text = raw2[(tb2+1):(te2-1)], header = TRUE, row.names = 1, check.names = FALSE, sep = "\t")
cr2 <- raw2[grepl("^!Sample_characteristics_ch1", raw2)]
dis2 <- trimws(sub("^[^:]+:", "", gsub('"', '', strsplit(cr2[grepl("disease:", cr2)][1], "\t")[[1]][-1])))
resp2 <- trimws(sub("^[^:]+:", "", gsub('"', '', strsplit(cr2[grepl("response to infliximab:", cr2)][1], "\t")[[1]][-1])))
time2 <- trimws(sub("^[^:]+:", "", gsub('"', '', strsplit(cr2[grepl("before or after", cr2)][1], "\t")[[1]][-1])))
gpl570 <- readLines("D:/IBDSJ/audit/data/raw/GPL570_full.txt")
gtb2 <- which(gpl570 == "!platform_table_begin"); gte2 <- which(gpl570 == "!platform_table_end")
an570 <- read.table(text = gpl570[(gtb2+1):(gte2-1)], header = TRUE, sep = "\t", fill = TRUE, quote = "", comment.char = "", check.names = FALSE)
sym570 <- gsub("\\s*///.*$", "", trimws(as.character(an570[["Gene Symbol"]])))
X2 <- sapply(hub_all, function(g) {
  probs <- an570$ID[sym570 == g & !is.na(sym570)]
  colMeans(ex2[rownames(ex2) %in% probs, , drop = FALSE])
})
z2 <- scale(X2)
ss2 <- rowMeans(z2[, hub_up]) - rowMeans(z2[, hub_dn])
sel_b <- dis2 == "UC" & time2 == "Before first infliximab treatment"
yy <- factor(ifelse(resp2 == "No", "NR", "R"), levels = c("R", "NR"))
r_bl <- roc(yy[sel_b], ss2[sel_b], quiet=TRUE)
cat(sprintf("  基线 AUC (R vs NR, 全队列133样本z): %.3f (CI %.3f-%.3f)\n", r_bl$auc, ci.auc(r_bl)[1], ci.auc(r_bl)[3]))
cat(sprintf("  NR before 中位=%.3f, R before 中位=%.3f\n", median(ss2[sel_b & yy=="NR"]), median(ss2[sel_b & yy=="R"])))
cat("========== 重算完成 ==========\n")
