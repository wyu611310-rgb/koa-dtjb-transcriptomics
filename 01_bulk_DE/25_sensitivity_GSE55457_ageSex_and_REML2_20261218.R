## Revision sensitivity analyses (2026-12-18): GSE55457 age and sex adjustment (Table S29)
## and REML pooling of the two synovial check cohorts GSE206848 and GSE82107 (Table S30).
## Run from the repository root: Rscript 01_bulk_DE/25_sensitivity_GSE55457_ageSex_and_REML2_20261218.R
suppressPackageStartupMessages({library(limma); library(data.table); library(metafor)})
source("config/config.R")
OUT <- DIR_RES_S
x <- readRDS(file.path(ROOT, "04_processed", "GSE55457_gene_expr.rds"))
expr <- x$expr; ph <- as.data.frame(x$pheno)
au <- fread(file.path(ROOT, "03_metadata", "GSE55457_sample_audit.csv"))
# The audit table may use Chinese or English column names for age and sex.
cn <- intersect(c("年龄","性别"), names(au))
if (length(cn)) setnames(au, cn, c("age","sex")[match(cn, c("年龄","性别"))])
if (!("GSM" %in% names(ph))) ph$GSM <- colnames(expr)
ph <- ph[, setdiff(names(ph), c("age","sex")), drop = FALSE]
ph <- merge(ph, as.data.frame(au[, .(GSM, age = as.numeric(age), sex)]), by = "GSM", sort = FALSE)
ph <- ph[match(colnames(expr), ph$GSM), ]
stopifnot(all(ph$GSM == colnames(expr)))
ph$group <- factor(ph$group, levels = c("Control", "OA")); ph$sex <- factor(ph$sex)
cat("age by group:\n"); print(tapply(ph$age, ph$group, summary)); print(table(ph$group, ph$sex))
cat("age t-test P =", t.test(age ~ group, data = ph)$p.value, " sex Fisher P =", fisher.test(table(ph$group, ph$sex))$p.value, "\n")
fitm <- function(f) { d <- model.matrix(f, data = ph); fit <- eBayes(lmFit(expr, d))
  tt <- topTable(fit, coef = "groupOA", number = Inf, sort.by = "none")
  tt$SE <- fit$stdev.unscaled[, "groupOA"] * sqrt(fit$s2.post); tt$gene <- rownames(tt); as.data.table(tt) }
main <- fitm(~ group); adj <- fitm(~ group + age + sex)
cand <- fread(file.path(OUT, "synovium_frozen_candidates_20261215.csv"))
cat("n candidates", nrow(cand), "\n")
cand <- cand[, .(gene, direction)]
res <- merge(cand, main[, .(gene, logFC_main = logFC, P_main = P.Value, FDR_main = adj.P.Val)], by = "gene", all.x = TRUE)
res <- merge(res, adj[, .(gene, logFC_adj = logFC, SE_adj = SE, P_adj = P.Value, FDR_adj = adj.P.Val)], by = "gene", all.x = TRUE)
res$CI.L_adj <- res$logFC_adj - qnorm(0.975) * res$SE_adj
res$CI.R_adj <- res$logFC_adj + qnorm(0.975) * res$SE_adj
res$same_direction <- sign(res$logFC_adj) == ifelse(res$direction == "up", 1, -1)
setorder(res, P_adj)
fwrite(res, file.path(OUT, "GSE55457_age_sex_sensitivity_synovial55_20261218.csv"))
cat("same direction", sum(res$same_direction, na.rm=TRUE), "/", sum(!is.na(res$same_direction)),
    "; same dir & FDR<0.05", sum(res$same_direction & res$FDR_adj < 0.05, na.rm=TRUE),
    "; same dir & P<0.05", sum(res$same_direction & res$P_adj < 0.05, na.rm=TRUE),
    "; genome-wide DEGs adj (FDR<0.05,|lfc|>=1)", sum(adj$adj.P.Val < 0.05 & abs(adj$logFC) >= 1),
    "; main", sum(main$adj.P.Val < 0.05 & abs(main$logFC) >= 1), "\n")
s206 <- fread(file.path(OUT, "GSE206848_main_DEG_full.csv")); s821 <- fread(file.path(OUT, "GSE82107_main_DEG_full.csv"))
long <- rbind(s206[gene %in% cand$gene, .(gene, yi = logFC, sei = SE, cohort = "GSE206848")],
              s821[gene %in% cand$gene, .(gene, yi = logFC, sei = SE, cohort = "GSE82107")])
long <- long[is.finite(yi) & is.finite(sei) & sei > 0]
mr <- rbindlist(lapply(unique(long$gene), function(g) { d <- long[gene == g]
  if (nrow(d) < 2) return(data.table(gene = g, k = nrow(d), note = "fewer than 2 cohorts"))
  f <- tryCatch(rma(yi = yi, sei = sei, data = d, method = "REML"), error = function(e) e)
  if (inherits(f, "error")) return(data.table(gene = g, k = nrow(d), note = conditionMessage(f)))
  data.table(gene = g, k = f$k, beta = as.numeric(f$b), se = f$se, CI.L = f$ci.lb, CI.R = f$ci.ub, pval = f$pval, Q = f$QE, Qp = f$QEp, I2 = f$I2, tau2 = f$tau2, note = NA_character_) }), fill = TRUE)
mr$adj.P.Val <- p.adjust(mr$pval, method = "BH")
mr <- merge(cand, mr, by = "gene", all.x = TRUE)
mr$same_direction <- sign(mr$beta) == ifelse(mr$direction == "up", 1, -1)
setorder(mr, pval)
fwrite(mr, file.path(OUT, "synovium_metafor_REML_checkOnly_GSE206848_GSE82107_20261218.csv"))
cat("REML2: k=2 genes", sum(mr$k == 2, na.rm=TRUE), "; same dir", sum(mr$same_direction, na.rm=TRUE),
    "; same dir & P<0.05", sum(mr$same_direction & mr$pval < 0.05, na.rm=TRUE),
    "; same dir & BH<0.05", sum(mr$same_direction & mr$adj.P.Val < 0.05, na.rm=TRUE),
    "; I2>50", sum(mr$I2 > 50, na.rm=TRUE), "\n")
m4 <- fread(file.path(OUT, "synovium_metafor_REML_frozenCandidates_20261215.csv"))
m4 <- merge(cand, m4, by = "gene")
sd4 <- sign(m4$beta) == ifelse(m4$direction=="up",1,-1)
cat("REML4: n", nrow(m4), "same dir", sum(sd4), "BH<0.05 same dir", sum(sd4 & m4$adj.P.Val < 0.05), "P<0.05 same dir", sum(sd4 & m4$pval < 0.05), "\n")
