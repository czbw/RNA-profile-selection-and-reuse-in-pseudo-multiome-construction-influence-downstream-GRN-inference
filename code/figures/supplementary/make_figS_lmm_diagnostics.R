#!/usr/bin/env Rscript
suppressPackageStartupMessages({
  library(ggplot2); library(grid); library(patchwork); library(scales); library(jsonlite)
})
source("figures/shared/theme_paper.R")
source("figures/shared/manifest.R")
source("figures/shared/pairing_styles.R")
source("figures/shared/number_labels.R")   # lab_nolead(): the set's no-leading-zero convention

OUT <- "figures/supplementary/figS_lmm_diagnostics"
message("\n=== Supplementary Figure S4: LMM overlap and calibration ===")
INK <- "#111111"
STAGES <- c("Diagnosis", "Relapse")

ARMS4 <- data.frame(
  slot  = c("link", "repair", "pm"),
  label = c("published link", "randomized", "metacell k = 5"),
  fam   = c("inference", "randomized", "metacell"),
  col   = c("#D11F1F", "#4292C6", "#5C3696"),   # Fig2 inf_free / rnd_1to1 / met_k5
  key   = c("link", "repair", "pseudomultiome"),  # the token the manifest keys use
  stringsAsFactors = FALSE)
ARM_ORDER <- ARMS4$slot
PAL4  <- setNames(ARMS4$col,   ARMS4$slot)
LAB4  <- setNames(ARMS4$label, ARMS4$slot)
KEY4  <- setNames(ARMS4$key,   ARMS4$slot)

assert_arm_order <- function(d, panel, col = "slot") {
  got <- levels(d[[col]])
  want <- ARM_ORDER[ARM_ORDER %in% got]
  if (!identical(got, want))
    stop(sprintf("panel (%s): arm order is %s, want %s", panel,
                 paste(got, collapse = " > "), paste(want, collapse = " > ")))
  message(sprintf("  [order] panel (%s): PASS -- %s", panel, paste(got, collapse = " > ")))
}

theme_tight <- function() theme_paper() +
  theme(axis.title.x = element_text(size = 6.0, margin = margin(t = 1.5)),
        axis.title.y = element_text(size = 6.0, margin = margin(r = 1.5)),
        axis.text = element_text(size = 5.2),
        strip.text = element_text(size = 5.8, margin = margin(1.5, 1.5, 1.5, 1.5)),
        legend.box.spacing = unit(1.5, "pt"), legend.margin = margin(0, 0, 0, 0),
        legend.background = element_blank(), legend.key.size = unit(5.5, "pt"),
        legend.text = element_text(size = 5.2),
        plot.margin = margin(10, 4, 5, 3))

D_SETS <- data.frame(
  set = c("randomized arm module", "LMM-significant"),
  n_reg = c(mf_num("fig4.set55.n_regulons"), mf_num("fig5.lmm26.n_regulons")),
  stringsAsFactors = FALSE)
D_SETS$set <- factor(D_SETS$set, levels = c("randomized arm module", "LMM-significant"))
# Both candidate sets use the reuse-minimized, randomized arm; distinguish them with two blue tones.
LMM_COL <- "#0B3B5C"
D_INT <- mf_num("fig4.set55.intersection.n_regulons")
D_JAC <- mf_num("fig4.set55.intersection.jaccard_regulon")
## the set relationship as three disjoint counts, so the intersection is a drawn quantity
DV <- data.frame(
  part = factor(c("module only", "in both", "LMM only"),
                levels = c("module only", "in both", "LMM only")),
  n = c(D_SETS$n_reg[1] - D_INT, D_INT, D_SETS$n_reg[2] - D_INT))
DV$fam <- factor(c("randomized arm module", "in both", "LMM-significant"),
                 levels = c("randomized arm module", "in both", "LMM-significant"))

p_d <- ggplot(DV, aes(part, n, fill = fam)) +
  geom_col(width = 0.62, colour = NA) +
  geom_text(aes(label = n), vjust = -0.45, size = 1.75, colour = INK) +
  scale_fill_manual(values = c(`randomized arm module` = unname(PAL4[["repair"]]),
                               `in both` = "#8C8C8C",
                               `LMM-significant` = LMM_COL),
                    breaks = c("randomized arm module", "in both", "LMM-significant"), name = NULL) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.22))) +
  labs(x = NULL, y = "eRegulons") +
  theme_tight() +
  theme(legend.position = "top", legend.direction = "horizontal",
        legend.justification = "left", legend.box.margin = margin(0, 0, -3, -4),
        plot.margin = margin(10, 4, 2, 3))

CAL <- do.call(rbind, lapply(STAGES, function(s) data.frame(
  stage = s, slot = c("link", "repair"),
  v = c(mf_num(sprintf("s3.calib.E1.%s.frac_p_below_05", s)),
        mf_num(sprintf("s3r.calib.E1.%s.frac_p_below_05", s))),
  ks = c(mf_num(sprintf("s3.calib.E1.%s.ks_uniform_p", s)),
         mf_num(sprintf("s3r.calib.E1.%s.ks_uniform_p", s))),
  stringsAsFactors = FALSE)))
CAL$stage <- factor(CAL$stage, levels = STAGES)
CAL$slot  <- factor(CAL$slot, levels = ARM_ORDER)
ALPHA <- mf_num("s3.calib.nominal_alpha")
CAL$fails_ks <- CAL$ks < 0.05
message(sprintf("  [supplementary panel b] calibration: %s",
                paste(sprintf("%s %s %.4f (KS %.3g%s)", CAL$stage, CAL$slot, CAL$v, CAL$ks,
                              ifelse(CAL$fails_ks, ", FAILS uniformity", "")),
                      collapse = " | ")))

## THE ABSENCE IS ASSERTED FROM THE MANIFEST, not inferred from a missing key.
if (!identical(mf("s3.e1.results_block_is_read_false", quiet = TRUE), TRUE))
  stop("supplementary panel (b): s3.e1.results_block_is_read_false is not TRUE; the link arm's absence must be re-derived")
if (!identical(mf("s3.e1.fits_file_present", quiet = TRUE), FALSE))
  stop("supplementary panel (b): s3.e1.fits_file_present is not FALSE; the link arm may in fact have fits")
if (!identical(mf_entry("s3.e1.confirmed_regulons.n")$status, "NA"))
  stop("supplementary panel (b): s3.e1.confirmed_regulons.n is not marked NOT APPLICABLE")
message("  [supplementary panel b] absence gate: PASS -- link E1 block is {read:false}, no fits file, count marked NOT APPLICABLE")

p_e <- ggplot(CAL, aes(stage, v, fill = slot)) +
  geom_hline(aes(yintercept = ALPHA, linetype = "nominal 0.05"), colour = INK,
             linewidth = 0.4, key_glyph = "path") +
  geom_col(width = 0.62, position = position_dodge(width = 0.70), colour = NA) +
  geom_text(aes(label = sub("^0", "", sprintf("%.4f", v))),
            position = position_dodge(width = 0.70), vjust = -1.15, size = 1.6, colour = INK) +
  scale_fill_manual(values = PAL4, breaks = c("link", "repair"),
                    labels = LAB4[c("link", "repair")], name = NULL,
                    guide = guide_legend(order = 1)) +
  scale_linetype_manual(values = c("nominal 0.05" = "22"), name = NULL,
                        guide = guide_legend(order = 2)) +
  scale_x_discrete(labels = c(Diagnosis = "Diagnosis",
                              Relapse = "Relapse")) +
  scale_y_continuous(labels = lab_nolead, expand = expansion(mult = c(0, 0.30))) +
  labs(x = NULL, y = "false positives at p < 0.05,\nscrambled labels") +
  theme_tight() +
  theme(legend.position = "top", legend.direction = "horizontal", legend.box = "vertical",
        legend.justification = "left", legend.box.just = "left",
        legend.box.margin = margin(0, 0, -3, -4),
        legend.spacing.y = unit(0.5, "pt"), legend.spacing.x = unit(4, "pt"))

FIG <- (p_d | p_e) + plot_annotation(tag_levels = list(c("a", "b"))) &
  theme(plot.tag = element_text(size = 9, face = "bold", family = "sans",
                                colour = PAL[["truth"]], hjust = 0, vjust = 1),
        plot.tag.position = c(0, 1.03))

save_paper(FIG, OUT, w = COL2, h = 62 * MM)
mf_write_keys(OUT)
message("=== Supplementary Figure S4 done ===\n")
