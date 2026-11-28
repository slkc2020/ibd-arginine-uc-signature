# Figure 9 v3: B 面板改为治疗臂 x 应答 四格 (gol R/NR, placebo R/NR)
suppressMessages({ library(ggplot2); library(patchwork) })

COL_GR <- "#DC0000"; COL_GN <- "#3C5488"; COL_PR <- "#E8A0A0"; COL_PN <- "#A8B4CC"
theme_pub <- theme_classic(base_size = 10, base_family = "sans") +
  theme(axis.text = element_text(color = "black"),
        axis.line = element_line(color = "black", linewidth = 0.5),
        legend.position = "top",
        legend.title = element_blank(),
        legend.text = element_text(size = 8.5),
        plot.title = element_text(face = "bold", size = 10.5),
        plot.margin = margin(4, 4, 4, 4))

# ---------- A: GSE92415 连续 Mayo ----------
sc <- read.csv("output/gse92415_scores.csv", check.names = FALSE)
uc92 <- sc[sc$group == "UC" & sc$mayo != ".", ]
uc92$mayo_n <- as.numeric(uc92$mayo)
uc92$visit_f <- factor(ifelse(uc92$visit == "Week 6", "Week 6 (n = 75)", "Week 0 (n = 87)"),
                       levels = c("Week 0 (n = 87)", "Week 6 (n = 75)"))
pA <- ggplot(uc92, aes(mayo_n, score, color = visit_f)) +
  geom_point(size = 1.0, alpha = 0.5) +
  geom_smooth(method = "lm", se = FALSE, linewidth = 0.7) +
  scale_color_manual(values = c("Week 0 (n = 87)" = "grey55", "Week 6 (n = 75)" = "grey10")) +
  scale_x_continuous(breaks = 0:12, limits = c(-0.4, 12.4)) +
  annotate("label", x = 0.1, y = max(uc92$score) * 0.99, hjust = 0, vjust = 1,
           size = 2.7, label.size = 0.15, fill = "white", alpha = 0.92,
           label = "W6 rho = 0.471\npooled rho = 0.387 (exploratory)") +
  labs(x = "Mayo score", y = "Fixed signature score", title = "A  Continuous Mayo tracking (GSE92415)") +
  theme_pub

# ---------- B: GSE92415 治疗臂 x 应答 四格 ----------
pd92 <- read.csv("output/gse92415_paired_delta.csv")
pd92$grp <- factor(ifelse(pd92$treat == "golimumab" & pd92$resp == "Yes", "Golimumab responder (n = 24)",
                   ifelse(pd92$treat == "golimumab" & pd92$resp == "No", "Golimumab non-responder (n = 18)",
                   ifelse(pd92$treat == "Placebo" & pd92$resp == "Yes", "Placebo responder (n = 8)",
                          "Placebo non-responder (n = 15)"))),
                   levels = c("Golimumab responder (n = 24)", "Golimumab non-responder (n = 18)",
                              "Placebo responder (n = 8)", "Placebo non-responder (n = 15)"))
b_long <- rbind(
  data.frame(pair = pd92$subject, grp = pd92$grp, time = "W0", score = pd92$w0),
  data.frame(pair = pd92$subject, grp = pd92$grp, time = "W6", score = pd92$w6)
)
b_long$time <- factor(b_long$time, levels = c("W0", "W6"))
b_max <- max(b_long$score)
delta_lab <- data.frame(
  grp = levels(pd92$grp),
  x = rep(0.72, 4), y = rep(b_max * 0.93, 4),
  lab = c("\u0394 = \u22120.94", "\u0394 = \u22120.12", "\u0394 = \u22120.96", "\u0394 = \u22120.24"))
pB <- ggplot(b_long, aes(time, score, color = grp)) +
  geom_line(aes(group = pair), alpha = 0.4, linewidth = 0.35) +
  geom_point(size = 0.9, alpha = 0.65) +
  geom_label(data = delta_lab, aes(x = x, y = y, label = lab), inherit.aes = FALSE,
             size = 2.7, hjust = 0, label.size = 0.15, fill = "white", alpha = 0.92) +
  scale_color_manual(values = c("Golimumab responder (n = 24)" = COL_GR,
                                 "Golimumab non-responder (n = 18)" = COL_GN,
                                 "Placebo responder (n = 8)" = COL_PR,
                                 "Placebo non-responder (n = 15)" = COL_PN)) +
  facet_wrap(~ grp, nrow = 2) +
  labs(x = "", y = "Fixed signature score",
       title = "B  Golimumab induction, paired W0\u2192W6 by arm and response (GSE92415)") +
  guides(color = guide_legend(nrow = 2, byrow = TRUE)) +
  theme_pub +
  theme(strip.background = element_blank(), strip.text = element_text(size = 8.5),
        legend.text = element_text(size = 7.8))

# ---------- C: GSE16879 配对 ----------
pd79 <- read.csv("output/gse16879_paired_delta.csv")
pd79$grp <- factor(ifelse(pd79$resp == "Yes", "Responder (n = 8)", "Non-responder (n = 16)"),
                   levels = c("Responder (n = 8)", "Non-responder (n = 16)"))
c_long <- rbind(
  data.frame(pair = pd79$pair, grp = pd79$grp, time = "Before", score = pd79$before),
  data.frame(pair = pd79$pair, grp = pd79$grp, time = "After", score = pd79$after)
)
c_long$time <- factor(c_long$time, levels = c("Before", "After"))
c_max <- max(c_long$score)
delta_lab79 <- data.frame(
  grp = levels(pd79$grp),
  x = rep(0.72, 2), y = rep(c_max * 0.93, 2),
  lab = c("\u0394 = \u22122.00", "\u0394 = \u22120.43"))
pC <- ggplot(c_long, aes(time, score, color = grp)) +
  geom_line(aes(group = pair), alpha = 0.4, linewidth = 0.35) +
  geom_point(size = 0.9, alpha = 0.65) +
  geom_label(data = delta_lab79, aes(x = x, y = y, label = lab), inherit.aes = FALSE,
             size = 2.7, hjust = 0, label.size = 0.15, fill = "white", alpha = 0.92) +
  scale_color_manual(values = c("Responder (n = 8)" = "#DC0000", "Non-responder (n = 16)" = "#3C5488")) +
  facet_wrap(~ grp, nrow = 1) +
  labs(x = "", y = "Fixed signature score", title = "C  Infliximab, paired before\u2192after (GSE16879)") +
  theme_pub +
  theme(strip.background = element_blank(), strip.text = element_text(size = 8.5))

# ---------- D: GSE23597 三时间点 (infliximab-treated 主分析 + placebo 描述) ----------
tr <- read.csv("output/gse23597_trajectory.csv")
tr$grp <- factor(ifelse(tr$dose == "placebo", "Placebo (n = 6)",
                 ifelse(tr$resp30 == "Yes", "IFX responder (n = 11)", "IFX non-responder (n = 5)")),
                 levels = c("IFX responder (n = 11)", "IFX non-responder (n = 5)", "Placebo (n = 6)"))
d_long <- rbind(
  data.frame(subject = tr$subject, grp = tr$grp, time = "W0", score = tr$w0),
  data.frame(subject = tr$subject, grp = tr$grp, time = "W8", score = tr$w8),
  data.frame(subject = tr$subject, grp = tr$grp, time = "W30", score = tr$w30)
)
d_long$time <- factor(d_long$time, levels = c("W0", "W8", "W30"))
d_sum <- aggregate(score ~ grp + time, d_long, mean)
d_sum$se <- aggregate(score ~ grp + time, d_long,
                      function(x) sd(x)/sqrt(length(x)))$score
d_sum$time_n <- as.numeric(d_sum$time)
pD <- ggplot(d_sum, aes(time_n, score, color = grp)) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = score - se, ymax = score + se), width = 0.12, linewidth = 0.5) +
  scale_color_manual(values = c("IFX responder (n = 11)" = "#DC0000",
                                 "IFX non-responder (n = 5)" = "#3C5488",
                                 "Placebo (n = 6)" = "#7E6148")) +
  scale_x_continuous(breaks = 1:3, labels = c("W0", "W8", "W30"), limits = c(0.8, 3.2)) +
  labs(x = "", y = "Fixed signature score",
       title = "D  Infliximab, W0\u2192W8\u2192W30 trajectory (GSE23597)") +
  theme_pub

# ---------- 拼版 ----------
p_all <- (pA | pB) / (pC | pD)
ggsave("output/figures/Figure_longitudinal_tracking.png", p_all,
       width = 11, height = 8, dpi = 300)
ggsave("output/figures/Figure_longitudinal_tracking.pdf", p_all,
       width = 11, height = 8, device = cairo_pdf)
cat("完成 v3\n")
