# Figure 1 v4: 修斜箭头->L折线 / 副线包虚线大框(删长虚线) / 统一框高 / 收紧间距
setwd("D:/Hermes/IBD-2/ibd_sl_diag")
png("output/figures/Figure1_design.png", width = 3600, height = 2400, res = 300)
par(mar = c(0.8, 0.8, 0.8, 0.8), family = "sans")

MAIN_BG <- "#EAF2F8"; MAIN_BD <- "#2C3E50"
CORE_BG <- "#FDEDEC"; CORE_BD <- "#C0392B"
EXP_BG  <- "#F4F6F7"; EXP_BD  <- "#85929E"

nodes <- list(
  # ---- 主链 y=85 ----
  list(id="n1", lab=c("44 AMRGs", "(Reactome / KEGG / GeneCards)"), x=13, y=85),
  list(id="n2", lab=c("Directional remodeling", "(GSE87466, n = 108)", "Supply \u2191  ASS1, SLC7A1/2/7", "Catabolism \u2193  ARG1/2, OTC", "Citrullination \u2193  PADI1/2/3", "iNOS \u2191  Polyamines \u2191 (7/9)"), x=43, y=85),
  list(id="n3", lab=c("Five-gene fixed signature", "ASS1  NOS2  SMOX  \u2191", "OTC  PADI2  \u2193", "parameter-free, no refitting"), x=76, y=85),
  # ---- 核心框 y=64 ----
  list(id="n4", lab=c("Disease-activity tracking"), x=50, y=64),
  # ---- 三格 y=39 (统一 4 行) ----
  list(id="a", lab=c("Cross-sectional", "three-state rho = 0.788", "Mayo rho = 0.471", "(GSE75214 / GSE92415)"), x=18, y=39),
  list(id="b", lab=c("Longitudinal treatment", "3 cohorts \u00b7 2 drugs", "responder \u0394 = -0.94 / -2.00", "non-responder & placebo flat"), x=50, y=39),
  list(id="c", lab=c("Single-cell inflamed", "ASS1 47\u219286%  NOS2 0.9\u219232%", "PADI2 38\u21927%", "(GSE116222)"), x=82, y=39),
  # ---- 副线 y=15 (统一 3 行) ----
  list(id="v1", lab=c("External validation", "AUC 0.963 / 0.932", "0.834 / 0.615"), x=9,  y=15),
  list(id="v2", lab=c("UC vs CD", "AUC 0.695", "shared directionality"), x=25.5, y=15),
  list(id="v3", lab=c("Immune coupling", "PADI2\u2013Treg r = -0.86", "(bulk CIBERSORT)"), x=40.5, y=15),
  list(id="v4", lab=c("Drug prediction", "mesalazine #1", "+ docking"), x=57, y=15),
  list(id="v5", lab=c("MR (trend only)", "PADI2 OR 1.04\u20131.19", "not significant"), x=73.5, y=15),
  list(id="v6", lab=c("iHMP microbiome", "null (reported)", "host\u2013microbe gap"), x=90.5, y=15)
)

plot(NA, xlim=c(0,100), ylim=c(0,100), axes=FALSE, xlab="", ylab="")
text(50, 97, "Directional arginine reprogramming defines a five-gene mucosal signature tracking UC disease activity",
     cex=1.15, font=2, col="#C0392B")

# 副线虚线大框
rect(1.5, 3.5, 98.5, 24.5, lty=2, border="#85929E", lwd=1.6)
text(50, 22, "Exploratory / supporting layers", cex=0.85, font=3, col="#5D6D7E")

meta <- list(); cex <- 0.95
for (nd in nodes) {
  maxw <- max(strwidth(nd$lab, units="user", cex=cex))
  line_h <- strheight("Ag", units="user", cex=cex) * 1.38
  box_h <- line_h * length(nd$lab) + 3.2
  box_w <- maxw + 5
  if (nd$id == "n4") { col <- CORE_BG; border <- CORE_BD }
  else if (grepl("^v", nd$id)) { col <- EXP_BG; border <- EXP_BD }
  else { col <- MAIN_BG; border <- MAIN_BD }
  rect(nd$x - box_w/2, nd$y - box_h/2, nd$x + box_w/2, nd$y + box_h/2,
       col=col, border=border, lwd=1.8)
  total_h <- line_h * length(nd$lab)
  for (i in seq_along(nd$lab)) {
    ty <- nd$y + total_h/2 - line_h * (i - 0.5)
    text(nd$x, ty, nd$lab[i], cex=cex, font=if(i==1) 2 else 1)
  }
  meta[[nd$id]] <- c(x=nd$x, y=nd$y, w=box_w, h=box_h)
}
ah <- function(f, t, lty=1, col="#5D6D7E", lwd=2) {
  arrows(f[1], f[2], t[1], t[2], lwd=lwd, length=0.07, lty=lty, col=col)
}
seg <- function(f, t, col="#5D6D7E", lwd=2, lty=1) {
  segments(f[1], f[2], t[1], t[2], lwd=lwd, lty=lty, col=col)
}
# 主链横向
ah(c(meta[["n1"]][1]+meta[["n1"]][3]/2, meta[["n1"]][2]),
   c(meta[["n2"]][1]-meta[["n2"]][3]/2, meta[["n2"]][2]))
ah(c(meta[["n2"]][1]+meta[["n2"]][3]/2, meta[["n2"]][2]),
   c(meta[["n3"]][1]-meta[["n3"]][3]/2, meta[["n3"]][2]))
# n3 -> n4: L 形折线（先垂直下, 再水平入 n4 右缘）
n3_bottom <- meta[["n3"]][2] - meta[["n3"]][4]/2
n4_right <- meta[["n4"]][1] + meta[["n4"]][3]/2
seg(c(meta[["n3"]][1], n3_bottom), c(meta[["n3"]][1], meta[["n4"]][2]), lwd=2.4)
arrows(meta[["n3"]][1], meta[["n4"]][2], n4_right, meta[["n4"]][2],
       lwd=2.4, length=0.07, col="#5D6D7E")
# n4 -> 三格
for (id in c("a","b","c")) {
  ah(c(meta[["n4"]][1], meta[["n4"]][2]-meta[["n4"]][4]/2),
     c(meta[[id]][1], meta[[id]][2]+meta[[id]][4]/2))
}
# 副线 6 框无需水平连线（虚线大框已表达并列支持层）
dev.off()
cat("Figure 1 v4 完成\n")
