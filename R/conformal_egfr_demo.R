## =====================================================================
##  Distribution-free conformal prediction for eGFR trajectories
##  -------------------------------------------------------------------
##  SYNTHETIC-DATA DEMO (base R + 'splines' only; no external packages)
##
##  This script reproduces, on simulated data, the behaviours I studied
##  on national health-insurance kidney-screening records in a secure
##  analysis environment. No real patient data are used or needed here.
##
##  It implements, from scratch:
##    REGRESSION  (predict future eGFR)
##      (A) split conformal                 -> marginal coverage
##      (B) locally-adaptive conformal      -> interval width adapts to risk
##      (C) Mondrian / class-conditional    -> coverage within each CKD stage
##      (D) Adaptive Conformal Inference    -> coverage under calendar drift
##    CLASSIFICATION  (predict rapid eGFR decline, a rare event)
##      (E) split conformal prediction SETS -> marginal coverage
##      (F) class-conditional (Mondrian)    -> restores rare-class coverage
##      (G) calibrated-risk reliability     -> predicted vs observed risk
##
##  Headline point reproduced here: a marginal guarantee can hold on
##  average yet under-cover a rare, decision-relevant subgroup; calibrating
##  within a few known groups fixes that, but per-covariate (individual)
##  coverage cannot be guaranteed distribution-free in finite samples
##  without sets too large to be informative.
##
##  Run:  Rscript R/conformal_egfr_demo.R
##  Output: tables to stdout + four PNGs in figures/
## =====================================================================

suppressWarnings(library(splines))
set.seed(1)

OUTDIR <- "figures"
if (!dir.exists(OUTDIR)) dir.create(OUTDIR, recursive = TRUE)

alpha <- 0.10                                            # target 90% coverage
qlev  <- function(n) min(1, ceiling((n + 1) * (1 - alpha)) / n)   # finite-sample level

## ---------------------------------------------------------------------
## 0.  SYNTHETIC longitudinal eGFR data
##     Each person has several screening visits over calendar years.
##     Two realistic features are baked in:
##       (i)  heteroscedasticity: more scatter at low eGFR  -> exercises (B),(C)
##       (ii) calendar drift: larger noise from 2019 on     -> exercises (D)
## ---------------------------------------------------------------------
n_person <- 6000
base_egfr <- pmax(12, rnorm(n_person, 70, 22))           # person baseline eGFR
pslope    <- rnorm(n_person, -1.6, 2.4)                  # person annual slope
p_age0    <- round(rnorm(n_person, 60, 11))
p_sex     <- rbinom(n_person, 1, 0.45)

rows <- vector("list", n_person)
for (i in seq_len(n_person)) {
  nv  <- sample(2:6, 1)                                  # 2-6 visits
  yrs <- sort(sample(2009:2024, nv))                     # calendar years of visits
  het    <- 0.09 * pmax(0, 60 - base_egfr[i])            # (i) more noise when eGFR low
  drift  <- ifelse(yrs >= 2019, 7, 4)                    # (ii) more noise after 2019
  eg  <- base_egfr[i] + pslope[i] * (yrs - yrs[1]) + rnorm(nv, 0, drift + het)
  eg  <- pmax(4, eg)
  rows[[i]] <- data.frame(id = i, year = yrs,
                          egfr = eg, age = p_age0[i] + (yrs - yrs[1]),
                          sex = p_sex[i])
}
d <- do.call(rbind, rows)
d <- d[order(d$id, d$year), ]
n <- nrow(d)

## ---- build ANCHORS: interior visits with a prior and a future visit ----
id <- d$id; t <- d$year; eg <- d$egfr
prev_same <- c(FALSE, id[-1] == id[-n])
next_same <- c(id[-1] == id[-n], FALSE)
lagv  <- function(x){ y <- c(NA, x[-length(x)]); y[!prev_same] <- NA; y }
leadv <- function(x){ y <- c(x[-1], NA);        y[!next_same] <- NA; y }

egfr0 <- eg
slope0   <- (egfr0 - lagv(eg)) / (t - lagv(t))           # prior annualised slope
egfr_fut <- leadv(eg)
horizon  <- leadv(t) - t

anc <- data.frame(id = id, anchor_year = t,
                  egfr0 = egfr0, slope0 = slope0, horizon = horizon,
                  age = d$age, sex = d$sex, egfr_fut = egfr_fut)
ok <- is.finite(anc$slope0) & is.finite(anc$egfr_fut) &
      anc$horizon > 0 & anc$horizon <= 6
anc <- anc[ok, ]
anc$ckd_stage <- cut(anc$egfr0, c(-Inf, 30, 45, 60, Inf),
                     labels = c("4-5", "3b", "3a", "1-2"))
## rapid decline: future annualised change <= -5 mL/min/1.73m^2 / yr (KDIGO)
RAPID_SLOPE <- -5
anc$rapid_fut <- as.integer((anc$egfr_fut - anc$egfr0) / anc$horizon <= RAPID_SLOPE)

cat(sprintf("\nsynthetic anchors: %d  from %d persons | rapid-decline prevalence %.1f%%\n",
            nrow(anc), length(unique(anc$id)), 100 * mean(anc$rapid_fut)))

## ---- PERSON-level split (never leak a person's visits across sets) ----
persons <- unique(anc$id); np <- length(persons)
pp <- sample(np)
g_tr <- persons[pp[1:floor(.60 * np)]]
g_ca <- persons[pp[(floor(.60 * np) + 1):floor(.80 * np)]]
g_te <- persons[pp[(floor(.80 * np) + 1):np]]
train <- anc[anc$id %in% g_tr, ]
calib <- anc[anc$id %in% g_ca, ]
test  <- anc[anc$id %in% g_te, ]

## =====================================================================
## PART 1  --  REGRESSION conformal (predict future eGFR)
## =====================================================================
fit  <- lm(egfr_fut ~ ns(egfr0, 4) + ns(slope0, 3) + ns(age, 3) + sex, data = train)
pred <- function(nd) as.numeric(predict(fit, newdata = nd))

cat("\n== point accuracy (test) ==\n")
cat(sprintf("MAE = %.2f  |  cor = %.3f\n",
            mean(abs(test$egfr_fut - pred(test))), cor(test$egfr_fut, pred(test))))

## ---- (A) split conformal, marginal ----
rc   <- abs(calib$egfr_fut - pred(calib))
qhat <- as.numeric(quantile(rc, qlev(length(rc)), type = 1))
loA  <- pred(test) - qhat; hiA <- pred(test) + qhat
cat("\n== (A) split conformal, marginal (target 0.90) ==\n")
cat(sprintf("coverage = %.3f   width = %.1f\n",
            mean(test$egfr_fut >= loA & test$egfr_fut <= hiA), 2 * qhat))

## ---- (B) locally-adaptive: interval width scales with predicted spread ----
sig_mod <- lm(log(pmax(abs(residuals(fit)), 1e-3)) ~ ns(egfr0, 4) + ns(age, 3), data = train)
sig <- function(nd) exp(as.numeric(predict(sig_mod, newdata = nd)))
rc2 <- abs(calib$egfr_fut - pred(calib)) / sig(calib)
q2  <- as.numeric(quantile(rc2, qlev(length(rc2)), type = 1))
wB  <- q2 * sig(test)
loB <- pred(test) - wB; hiB <- pred(test) + wB
cat("\n== (B) locally-adaptive conformal ==\n")
cat(sprintf("coverage = %.3f   mean width = %.1f\n",
            mean(test$egfr_fut >= loB & test$egfr_fut <= hiB), mean(2 * wB)))
wid_tab <- rbind(width_A = tapply(rep(2 * qhat, nrow(test)), test$ckd_stage, mean),
                 width_B = tapply(2 * wB,                    test$ckd_stage, mean))

## ---- (C) Mondrian / class-conditional: coverage within each CKD stage ----
qg  <- tapply(abs(calib$egfr_fut - pred(calib)), calib$ckd_stage,
              function(r) as.numeric(quantile(r, qlev(length(r)), type = 1)))
qt  <- qg[as.character(test$ckd_stage)]
loC <- pred(test) - qt; hiC <- pred(test) + qt
cov_cond <- tapply(seq_len(nrow(test)), test$ckd_stage,
                   function(i) mean(test$egfr_fut[i] >= loC[i] & test$egfr_fut[i] <= hiC[i]))
cov_marg <- tapply(seq_len(nrow(test)), test$ckd_stage,
                   function(i) mean(test$egfr_fut[i] >= loA[i] & test$egfr_fut[i] <= hiA[i]))
cat("\n== (C) coverage WITHIN each CKD stage (target 0.90) ==\n")
print(round(rbind(marginal = cov_marg, mondrian = cov_cond), 3))

## ---- (D) ACI under calendar drift (temporal split: old -> recent) ----
cut_yr <- 2019
work  <- anc[anc$anchor_year <  cut_yr, ]
testD <- anc[anc$anchor_year >= cut_yr, ]
aci_rows <- NULL
if (nrow(work) > 200 && length(unique(testD$anchor_year)) > 1) {
  ciD  <- sample(nrow(work), floor(nrow(work) * .5))
  trD  <- work[-ciD, ]; caD <- work[ciD, ]
  fitD <- lm(egfr_fut ~ ns(egfr0, 4) + ns(slope0, 3) + ns(age, 3) + sex, data = trD)
  pD   <- function(nd) as.numeric(predict(fitD, newdata = nd))
  qfix <- as.numeric(quantile(abs(caD$egfr_fut - pD(caD)), qlev(nrow(caD)), type = 1))
  pool <- abs(caD$egfr_fut - pD(caD)); a_t <- alpha; gamma <- 0.05
  for (w in sort(unique(testD$anchor_year))) {
    nP  <- length(pool)
    lev <- min(1, max(1 / nP, ceiling((nP + 1) * (1 - a_t)) / nP))
    qw  <- as.numeric(quantile(pool, lev, type = 1))
    tw  <- testD[testD$anchor_year == w, ]
    caci <- mean(tw$egfr_fut >= pD(tw) - qw   & tw$egfr_fut <= pD(tw) + qw)
    cfix <- mean(tw$egfr_fut >= pD(tw) - qfix & tw$egfr_fut <= pD(tw) + qfix)
    aci_rows <- rbind(aci_rows, data.frame(year = w, cov_fixed = cfix, cov_ACI = caci,
                                           width_ACI = 2 * qw))
    a_t  <- min(0.5, max(0.001, a_t + gamma * (alpha - (1 - caci))))
    pool <- c(pool, abs(tw$egfr_fut - pD(tw)))
  }
  cat("\n== (D) ACI vs fixed conformal under drift (target 0.90) ==\n")
  print(round(aci_rows, 3), row.names = FALSE)
}

## =====================================================================
## PART 2  --  CLASSIFICATION conformal (predict rapid decline, rare event)
## =====================================================================
yb_tr <- anc$rapid_fut[anc$id %in% g_tr]
yb_ca <- anc$rapid_fut[anc$id %in% g_ca]
yb_te <- anc$rapid_fut[anc$id %in% g_te]
train$ybin <- yb_tr
gfit <- suppressWarnings(glm(ybin ~ ns(egfr0, 3) + slope0 + age + horizon + sex,
                             data = train, family = binomial, control = glm.control(maxit = 100)))
p_ca <- as.numeric(predict(gfit, calib, type = "response"))
p_te <- as.numeric(predict(gfit, test,  type = "response"))
n1 <- as.numeric(sum(yb_te == 1)); n0 <- as.numeric(sum(yb_te == 0))
auc <- (sum(rank(p_te)[yb_te == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0)
cat(sprintf("\n== classification target: rapid decline (prevalence %.1f%%, test AUC %.3f) ==\n",
            100 * mean(anc$rapid_fut), auc))

## ---- (E) split conformal prediction SETS (marginal) ----
sc_ca <- ifelse(yb_ca == 1, 1 - p_ca, p_ca)             # nonconformity = 1 - p(true label)
qcl   <- as.numeric(quantile(sc_ca, qlev(length(sc_ca)), type = 1))
inc1  <- (1 - p_te) <= qcl                              # set includes "event"
inc0  <- p_te       <= qcl                              # set includes "no event"
ss    <- inc1 + inc0
cat("\n== (E) split conformal prediction sets ==\n")
cat(sprintf("coverage = %.3f   mean set size = %.2f\n",
            mean(ifelse(yb_te == 1, inc1, inc0)), mean(ss)))
cat(sprintf("confident singleton = %.1f%% | uncertain {both} = %.1f%% | empty = %.1f%%\n",
            100 * mean(ss == 1), 100 * mean(ss == 2), 100 * mean(ss == 0)))

## ---- (F) class-conditional (Mondrian) sets: coverage WITHIN each class ----
q1 <- as.numeric(quantile((1 - p_ca)[yb_ca == 1], qlev(sum(yb_ca == 1)), type = 1))
q0 <- as.numeric(quantile(   p_ca [yb_ca == 0], qlev(sum(yb_ca == 0)), type = 1))
cov_event_marg <- mean(inc1[yb_te == 1])
cov_event_mond <- mean(((1 - p_te) <= q1)[yb_te == 1])
cov_none_mond  <- mean((p_te <= q0)[yb_te == 0])
cat("\n== (F) class-conditional coverage (target 0.90) ==\n")
cat(sprintf("within EVENT(rapid)  marginal = %.3f  ->  Mondrian = %.3f\n",
            cov_event_marg, cov_event_mond))
cat(sprintf("within NON-EVENT     Mondrian = %.3f\n", cov_none_mond))

## ---- (G) calibrated-risk reliability (predicted vs observed, deciles) ----
br  <- cut(p_te, seq(0, 1, .1), include.lowest = TRUE)
rel <- data.frame(bin = levels(br),
                  n   = as.integer(table(br)),
                  pred = round(tapply(p_te, br, mean), 3),
                  obs  = round(tapply(yb_te, br, mean), 3))
cat("\n== (G) risk calibration (reliability) ==\n")
print(rel, row.names = FALSE)

## =====================================================================
## FIGURES  (base graphics -> PNG; no Plots window needed)
## =====================================================================
## Fig 1: class-conditional coverage (the headline result)
png(file.path(OUTDIR, "fig1_class_coverage.png"), width = 1000, height = 650, res = 120)
m <- matrix(c(cov_event_marg, cov_none_mond,
              cov_event_mond, cov_none_mond),
            nrow = 2, byrow = TRUE,
            dimnames = list(c("marginal", "Mondrian"), c("rapid decline", "no decline")))
barplot(m, beside = TRUE, ylim = c(0, 1), legend.text = TRUE,
        ylab = "coverage within class", main = "Conditional coverage by class (target 0.90)")
abline(h = 0.90, lty = 2)
invisible(dev.off())

## Fig 2: risk calibration
png(file.path(OUTDIR, "fig2_calibration.png"), width = 720, height = 720, res = 120)
plot(rel$pred, rel$obs, xlim = c(0, 1), ylim = c(0, 1), pch = 19,
     xlab = "predicted risk", ylab = "observed frequency", main = "Risk calibration")
abline(0, 1, lty = 2)
invisible(dev.off())

## Fig 3: ACI vs fixed under drift (if computed)
if (!is.null(aci_rows)) {
  png(file.path(OUTDIR, "fig3_aci_drift.png"), width = 1000, height = 620, res = 120)
  yl <- range(c(aci_rows$cov_fixed, aci_rows$cov_ACI, 0.9))
  plot(aci_rows$year, aci_rows$cov_ACI, type = "b", pch = 19, ylim = yl,
       xlab = "year", ylab = "coverage", main = "ACI vs fixed conformal under drift")
  lines(aci_rows$year, aci_rows$cov_fixed, type = "b", pch = 1, lty = 2)
  abline(h = 0.90, lty = 3)
  legend("bottomleft", c("ACI", "fixed", "target 0.90"), pch = c(19, 1, NA), lty = c(1, 2, 3))
  invisible(dev.off())
}

## Fig 4: interval width by CKD stage (flat A vs adaptive B)
png(file.path(OUTDIR, "fig4_interval_width.png"), width = 1000, height = 650, res = 120)
barplot(wid_tab, beside = TRUE, legend.text = TRUE,
        ylab = "interval width", main = "Interval width by CKD stage (flat A vs adaptive B)")
invisible(dev.off())

cat("\nFigures written to", normalizePath(OUTDIR), "\n")
cat("Done.\n")
