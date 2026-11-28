# GSE16879 (IFX before/after) + GSE23597 (IFX W0/W8/W30) 纵向追踪
# 口径 = 手稿 4.4：multi-probe mean + 队列内 z-scaling + 固定方向加权
suppressMessages({ library(pROC) })
hub_up  <- c("ASS1", "NOS2", "SMOX")
hub_dn  <- c("OTC", "PADI2")
hub_all <- c(hub_up, hub_dn)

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
cat("GPL570 映射行数:", nrow(gpl570), "\n")

# ================= GSE16879 =================
cat("\n================ GSE16879 (IFX, UC/CD before-after) ================\n")
s1 <- read_series("D:/IBDSJ/audit/data/raw/GSE16879_series_matrix.txt.gz")
n1 <- ncol(s1$ex)
c1 <- parse_clin(s1$raw, n1)
dis1  <- safe_get(c1, "disease")
resp1 <- safe_get(c1, "response to infliximab")
time1 <- safe_get(c1, "before or after first infliximab treatment")
sub1  <- safe_get(c1, "subject")
X1 <- gene_expr(s1$ex, gpl570, hub_all)
cat("GSE16879 探针数:", paste(paste0(hub_all, "=", sapply(hub_all, function(g) {
  sum(grepl(paste0("(^|///)", g, "($|///)"), gpl570$symbol))})), collapse=", "), "\n")
ss1 <- fixed_score(X1)
cat(sprintf("n=%d 构成: %s\n", n1, paste(paste0(names(table(dis1)),"=",as.integer(table(dis1))), collapse=", ")))
cat(sprintf("time 分布: %s\n", paste(paste0(names(table(time1)),"=",as.integer(table(time1))), collapse=", ")))

# UC 配对
uc_b <- dis1 == "UC" & time1 == "Before first infliximab treatment"
uc_a <- dis1 == "UC" & time1 == "After first infliximab treatment"
cat(sprintf("UC before=%d after=%d\n", sum(uc_b), sum(uc_a)))
# 找配对（同 subject 或标题模式 UCR1_beforeT/UCR1_afterT）
titles1 <- trimws(gsub('"', '', strsplit(s1$raw[grepl("^!Sample_title", s1$raw)][1], "\t")[[1]][-1]))
# 标题模式: UCR1_beforeT / UCR1_afterT / UCNR2_beforeT ...
pair_id <- sub("_(beforeT|afterT)$", "", titles1)
cat("\n--- UC 配对纵向 (配对 Wilcoxon) ---\n")
delta_rows <- data.frame()
for (pid in unique(pair_id[dis1 == "UC"])) {
  idx <- dis1 == "UC" & pair_id == pid
  if (sum(idx & time1 == "Before first infliximab treatment") == 1 &&
      sum(idx & time1 == "After first infliximab treatment") == 1) {
    i_b <- which(idx & time1 == "Before first infliximab treatment")
    i_a <- which(idx & time1 == "After first infliximab treatment")
    delta_rows <- rbind(delta_rows, data.frame(
      pair = pid, resp = resp1[i_b], before = ss1[i_b], after = ss1[i_a],
      delta = ss1[i_a] - ss1[i_b], stringsAsFactors = FALSE))
  }
}
cat(sprintf("有效 UC 配对: %d (responder=%d, non-responder=%d)\n",
            nrow(delta_rows), sum(delta_rows$resp == "Yes"), sum(delta_rows$resp == "No")))
for (g in c("all", "Yes", "No")) {
  idx <- if (g == "all") rep(TRUE, nrow(delta_rows)) else delta_rows$resp == g
  wt <- wilcox.test(delta_rows$after[idx], delta_rows$before[idx], paired = TRUE)
  cat(sprintf("  resp=%-3s n=%-2d 中位 Δ=%+.3f 均值Δ=%+.3f p=%.3g\n", g, sum(idx),
              median(delta_rows$delta[idx]), mean(delta_rows$delta[idx]), wt$p.value))
}
rY <- delta_rows$resp == "Yes"
wr <- wilcox.test(delta_rows$delta[rY], delta_rows$delta[!rY])
cat(sprintf("  组间 rank-sum p=%.3g (R 中位Δ=%+.3f vs NR 中位Δ=%+.3f)\n",
            wr$p.value, median(delta_rows$delta[rY]), median(delta_rows$delta[!rY])))
# 方向一致性 (UC before vs Control)
ctl <- dis1 == "Control"
train_dir <- c(OTC=-1, ASS1=1, NOS2=1, PADI2=-1, SMOX=1)
cat("\n方向一致性 (UC before - Control):\n")
for (g in hub_all) {
  d <- mean(X1[g, uc_b]) - mean(X1[g, ctl])
  cat(sprintf("  %s: %+.3f (期望 %+d) %s\n", g, d, train_dir[g], ifelse(sign(d)==train_dir[g], "✓", "✗")))
}
# CD 配对（IBD 共有性）
cat("\n--- CD 配对纵向 (扩展) ---\n")
cd_rows <- data.frame()
for (pid in unique(pair_id[dis1 == "CD"])) {
  idx <- dis1 == "CD" & pair_id == pid
  if (sum(idx & time1 == "Before first infliximab treatment") == 1 &&
      sum(idx & time1 == "After first infliximab treatment") == 1) {
    i_b <- which(idx & time1 == "Before first infliximab treatment")
    i_a <- which(idx & time1 == "After first infliximab treatment")
    cd_rows <- rbind(cd_rows, data.frame(pair = pid, resp = resp1[i_b],
      before = ss1[i_b], after = ss1[i_a], delta = ss1[i_a] - ss1[i_b], stringsAsFactors = FALSE))
  }
}
cat(sprintf("有效 CD 配对: %d (responder=%d, non-responder=%d)\n",
            nrow(cd_rows), sum(cd_rows$resp=="Yes"), sum(cd_rows$resp=="No")))
if (nrow(cd_rows) > 0) {
  wt <- wilcox.test(cd_rows$after, cd_rows$before, paired = TRUE)
  cat(sprintf("  all 中位 Δ=%+.3f p=%.3g\n", median(cd_rows$delta), wt$p.value))
}
write.csv(delta_rows, "D:/Hermes/IBD-2/ibd_sl_diag/output/gse16879_paired_delta.csv", row.names = FALSE)

# ================= GSE23597 =================
cat("\n================ GSE23597 (IFX W0/W8/W30 三时间点) ================\n")
s2 <- read_series("D:/迅雷下载/GSE23597_series_matrix.txt.gz")
n2 <- ncol(s2$ex)
c2 <- parse_clin(s2$raw, n2)
t2  <- safe_get(c2, "time")
sub2 <- safe_get(c2, "subject")
dose2 <- safe_get(c2, "dose")
resp8  <- safe_get(c2, "wk8 response")
resp30 <- safe_get(c2, "wk30 response")
X2 <- gene_expr(s2$ex, gpl570, hub_all)
ss2 <- fixed_score(X2)
cat(sprintf("n=%d | time: %s | dose: %s\n", n2,
            paste(paste0(names(table(t2)),"=",as.integer(table(t2))), collapse=", "),
            paste(paste0(names(table(dose2)),"=",as.integer(table(dose2))), collapse=", ")))
# 配对轨迹：subject x time
cat("\n--- 时间轨迹 (W0 -> W8 -> W30, 治疗组) ---\n")
traj <- data.frame()
for (s in unique(sub2)) {
  idx <- sub2 == s
  times <- t2[idx]; scores <- ss2[idx]
  if (all(c("W0","W8","W30") %in% times)) {
    traj <- rbind(traj, data.frame(subject = s,
      w0 = mean(scores[times=="W0"]), w8 = mean(scores[times=="W8"]),
      w30 = mean(scores[times=="W30"]),
      resp30 = unique(resp30[idx])[1], dose = unique(dose2[idx])[1], stringsAsFactors = FALSE))
  }
}
cat(sprintf("完整三时间点 subject: %d\n", nrow(traj)))
if (nrow(traj) > 0) {
  cat("全部三时间点均值:", round(colMeans(traj[, c("w0","w8","w30")]), 3), "\n")
  fr <- friedman.test(as.matrix(traj[, c("w0","w8","w30")]))
  cat(sprintf("Friedman 检验: chi2=%.2f p=%.3g\n", fr$statistic, fr$p.value))
  # 分层 wk30 response
  cat("\nwk30 应答分层轨迹:\n")
  for (g in c("Yes", "No")) {
    idx <- traj$resp30 == g
    if (sum(idx) > 0) {
      cat(sprintf("  resp30=%s n=%d: W0=%+.3f W8=%+.3f W30=%+.3f\n", g, sum(idx),
                  mean(traj$w0[idx]), mean(traj$w8[idx]), mean(traj$w30[idx])))
      wt <- wilcox.test(traj$w30[idx], traj$w0[idx], paired = TRUE)
      cat(sprintf("    W0->W30 paired p=%.3g (中位Δ=%+.3f)\n", wt$p.value, median(traj$w30[idx]-traj$w0[idx])))
    }
  }
  if (sum(traj$resp30 == "Yes") > 0 && sum(traj$resp30 == "No") > 0) {
    wr <- wilcox.test(traj$w30[traj$resp30=="Yes"] - traj$w0[traj$resp30=="Yes"],
                      traj$w30[traj$resp30=="No"] - traj$w0[traj$resp30=="No"])
    cat(sprintf("  组间 Δ rank-sum p=%.3g\n", wr$p.value))
  }
  # placebo 对照
  pidx <- traj$dose == "placebo"
  if (sum(pidx) > 0) {
    cat(sprintf("\nplacebo n=%d: W0=%+.3f W8=%+.3f W30=%+.3f\n", sum(pidx),
                mean(traj$w0[pidx]), mean(traj$w8[pidx]), mean(traj$w30[pidx])))
  }
}
# 方向一致性：该队列无健康对照，用 W0 治疗组 vs 队列内对照（placebo W0）? 无意义，跳过
write.csv(traj, "D:/Hermes/IBD-2/ibd_sl_diag/output/gse23597_trajectory.csv", row.names = FALSE)
cat("\n已落盘: output/gse16879_paired_delta.csv, output/gse23597_trajectory.csv\n")
cat("================ 完成 ================\n")
