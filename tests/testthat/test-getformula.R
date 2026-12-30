context("getformula")

test_that("getformula finds H2O for water mass", {
    # Use wider window since decomposeMass needs sufficient tolerance
    result <- getformula(18.010565, window = 0.01,
                         elements = list(H = c(0, 10), O = c(0, 5),
                                         C = c(0, 5), N = c(0, 5)))
    expect_true(is.list(result))
    expect_true(length(result) >= 1)
    expect_true(length(result[[1]]) > 0)
    # H2O should be among the valid formulae
    expect_true("H2O" %in% result[[1]])
})

test_that("getformula returns list with one entry per mass", {
    result <- getformula(c(18.010565, 28.031300), window = 0.01)
    expect_true(is.list(result))
    expect_equal(length(result), 2)
})

test_that("getformula returns character vector entries", {
    result <- getformula(18.010565, window = 0.01,
                         elements = list(H = c(0, 10), O = c(0, 5),
                                         C = c(0, 5), N = c(0, 5)))
    expect_true(is.character(result[[1]]))
})

test_that("getformula supports pure ppm tolerance and combined window", {
    # Pure 5 ppm window at m/z 180.0634 is 0.0009 Da, narrower than the
    # default combined window (0.001 + 2 ppm = 0.00136 Da), so it must
    # return a subset of the default candidates.
    strict <- getformula(180.0634, window = 0, ppm = 5)
    default <- getformula(180.0634)
    expect_true(all(strict[[1]] %in% default[[1]]))
    expect_true("C6H12O6" %in% strict[[1]])

    # Wider pure ppm window widens the search
    loose <- getformula(180.0634, window = 0, ppm = 10)
    expect_gte(length(loose[[1]]), length(strict[[1]]))
})

test_that("getformula default elements include halogens", {
    # TBBPA C15H12Br4O2 is a real flame retardant absent from HMDB; the
    # default CHNOPSClFBr space must find it by first-principles search
    m <- enviGCMS:::.getMolecule("C15H12Br4O2")$exactmass
    r <- getformula(m, window = 0, ppm = 2)
    expect_true("C15H12Br4O2" %in% r[[1]])

    # PCB-52 C12H6Cl4
    m2 <- enviGCMS:::.getMolecule("C12H6Cl4")$exactmass
    r2 <- getformula(m2, window = 0, ppm = 2)
    expect_true("C12H6Cl4" %in% r2[[1]])
})

test_that("getformula top ranking with isotope pattern and confidence", {
    set.seed(42)
    tp <- enviGCMS:::.getMolecule("C8H10N4O2", maxisotopes = 12)$isotopes[[1]]
    iso <- list(mz = tp[1, ], intensity = tp[2, ] * (1 + rnorm(ncol(tp), 0, 0.02)))
    r <- getformula(195.08765, adduct = "[M+H]+", window = 0, ppm = 5,
                    isotope = iso, top = 3, confidence = TRUE)
    expect_true(is.data.frame(r))
    expect_equal(r$formula[1], "C8H10N4O2")
    expect_true(all(c("isotope_cosine", "confidence") %in% names(r)))
    expect_true(r$isotope_cosine[1] >= r$isotope_cosine[2])
    expect_true(r$confidence[1] > 0.5 && r$confidence[1] <= 1)

    # without isotope: mass-error ranking, ncand-based confidence
    r2 <- getformula(195.08765, adduct = "[M+H]+", window = 0, ppm = 5,
                     top = 1, confidence = TRUE)
    expect_equal(nrow(r2), 1)
    expect_true(is.na(r2$isotope_cosine))
    expect_true(r2$confidence[1] > 0.5)

    # per-mass isotope lists
    r3 <- getformula(c(195.08765, 196.09051), adduct = "[M+H]+", window = 0,
                     ppm = 5, isotope = list(iso, iso), top = 1, confidence = TRUE)
    expect_length(r3, 2)
    expect_equal(r3[[1]]$formula[1], "C8H10N4O2")

    # invalid isotope input errors
    expect_error(getformula(195.08765, isotope = list(foo = 1), top = 1))
})

test_that(".top1_confidence lookup is monotone in ncand and margin", {
    p <- enviGCMS:::.top1_confidence(c(1, 3, 10, 50), 0)
    expect_true(all(diff(p) <= 0))
    p2 <- enviGCMS:::.top1_confidence(c(1, 3, 10, 50), 0.01)
    expect_true(all(p2 >= p))
    expect_equivalent(enviGCMS:::.top1_confidence(2, Inf), 1)
})

test_that("getformula adduct conversion recovers neutral formulas", {
    # caffeine [M+H]+ m/z 195.08765
    r <- getformula(195.08765, adduct = "[M+H]+", window = 0, ppm = 3)
    expect_true("C8H10N4O2" %in% r[[1]])
    d <- getformula(195.08765, adduct = "[M+H]+", window = 0, ppm = 3,
                    detailed = TRUE)
    expect_equal(round(d[[1]]$exactmass[d[[1]]$formula == "C8H10N4O2"], 4),
                 194.0804)

    # negative mode: deprotonated glucose C6H12O6 -> m/z 179.05611
    r2 <- getformula(179.05611, adduct = "[M-H]-", window = 0, ppm = 3)
    expect_true("C6H12O6" %in% r2[[1]])

    # legacy charge path unchanged: radical cation m/z of glucose. Note the
    # Rdisop-compatible nitrogen-rule flip flags the even-mass/even-N neutral
    # formula Invalid at z = +/-1, so check the unfiltered detailed output.
    d3 <- getformula(180.06284, charge = 1, window = 0, ppm = 3,
                     detailed = TRUE)
    expect_true("C6H12O6" %in% d3[[1]]$formula)

    # custom named adduct delta
    r4 <- getformula(195.08765 + 32.026215,
                     adduct = c("[M+MeOH]+" = 33.033491),
                     window = 0, ppm = 5)
    expect_true("C8H10N4O2" %in% r4[[1]])
})

test_that("getformula accepts full MS1 scan at ion m/z and computes composite score", {
    # Full MS1 scan data.frame with unrelated background peaks + [M+H]+ caffeine isotope cluster
    ms1_scan <- data.frame(
        mz = c(100.0500, 150.1000, 195.0877, 196.0910, 197.0943, 350.2000),
        intensity = c(500, 1200, 100.0, 10.4, 0.9, 800)
    )
    res_top <- getformula(195.0877, adduct = "[M+H]+", window = 0, ppm = 5,
                          isotope = ms1_scan, top = 3, confidence = TRUE)
    expect_equal(res_top$formula[1], "C8H10N4O2")
    expect_gt(res_top$isotope_cosine[1], 0.99)
    expect_true("score" %in% names(res_top))
    expect_gt(res_top$score[1], 0.90)

    # Also ranks top = 0 output by isotope similarity when MS1 scan is supplied
    res_vec <- getformula(195.0877, adduct = "[M+H]+", window = 0, ppm = 5,
                          isotope = ms1_scan)
    expect_equal(res_vec[[1]][1], "C8H10N4O2")
})

test_that("cleanmzrt filters artifacts, groups co-eluting isotopes, and annotates formulas", {
    # Synthetic xcms/mzrt feature table:
    # Feature 1 & 2: Caffeine [M+H]+ M0 (195.0877) and M+1 (196.0910) co-eluting at rt = 120s
    # Feature 3: Impossible mass-defect artifact at mz = 50.5000, rt = 200s
    mzrt_obj <- list(
        mz = c(195.0877, 196.0910, 50.5000),
        rt = c(120.1, 120.3, 200.0),
        data = matrix(c(
            1000, 2000, 1500, 3000,
             105,  212,  158,  315,
             500,  400,  600,  300
        ), nrow = 3, byrow = TRUE),
        group = data.frame(sample_name = paste0("S", 1:4), sample_group = c("A", "A", "B", "B"))
    )
    class(mzrt_obj) <- "mzrt"

    # Keep all peaks to inspect classification
    annotated <- cleanmzrt(mzrt_obj, adduct = "[M+H]+", ppm = 5, deltart = 2,
                           remove_artifacts = FALSE, remove_isotopes = FALSE)
    expect_equal(annotated$anno$peak_type, c("monoisotopic", "isotope", "artifact"))
    expect_equal(annotated$anno$parent_id[2], 1L)
    expect_equal(annotated$anno$formula[1], "C8H10N4O2")
    expect_gt(annotated$anno$isotope_cosine[1], 0.99)

    # Remove artifacts and redundant isotopes
    cleaned <- cleanmzrt(mzrt_obj, adduct = "[M+H]+", ppm = 5, deltart = 2,
                         remove_artifacts = TRUE, remove_isotopes = TRUE)
    expect_length(cleaned$mz, 1)
    expect_equal(cleaned$anno$formula[1], "C8H10N4O2")
})

test_that("cleanmzrt detects in-source fragments (EISA) and cross-validates formulas", {
    # Feature 1: Caffeine [M+H]+ (195.0877, rt = 120s)
    # Feature 2: Caffeine M+1 (196.0910, rt = 120.2s)
    # Feature 3: Caffeine in-source fragment C6H7N3O (138.0662, rt = 120.1s, loss of C2H3NO = 57.0215)
    # Feature 4: Artifact (270.3185, rt = 120.0s)
    mzrt_obj <- list(
        mz = c(195.0877, 196.0910, 138.0662, 270.3185),
        rt = c(120.0, 120.2, 120.1, 120.0),
        data = matrix(c(
            500000, 520000, 490000,
             60000,  62000,  59000,
            120000, 125000, 118000,
            150000, 160000, 140000
        ), nrow = 4, byrow = TRUE)
    )
    class(mzrt_obj) <- "mzrt"

    # Annotate with EISA enabled
    res <- cleanmzrt(mzrt_obj, adduct = "[M+H]+", ppm = 10, deltart = 2,
                     eisa = TRUE, remove_eisa = FALSE, remove_artifacts = FALSE)
    expect_equal(res$anno$peak_type, c("monoisotopic", "isotope", "eisa", "artifact"))
    expect_equal(res$anno$parent_id[3], 1L)
    expect_equal(res$anno$n_eisa[1], 1L)
    expect_equal(res$anno$formula[1], "C8H10N4O2")

    # Purge EISA
    res_pruned <- cleanmzrt(mzrt_obj, adduct = "[M+H]+", ppm = 10, deltart = 2,
                            eisa = TRUE, remove_eisa = TRUE, remove_artifacts = TRUE, remove_isotopes = TRUE)
    expect_length(res_pruned$mz, 1)
    expect_equal(res_pruned$anno$formula[1], "C8H10N4O2")
})

test_that("checkGoldenRules and check_formula_exist support odd-electron radical ions", {
    r_ee <- checkGoldenRules("C6H6", z = 1, radical = FALSE)
    r_oe <- checkGoldenRules("C6H6", z = 1, radical = TRUE)
    expect_false(r_ee$valid)
    expect_true(r_oe$valid)
    expect_true(r_oe$senior_rules)
    expect_true(r_oe$nitrogen_rule)

    ex_ee <- check_formula_exist(78.04640, charge = 1, ppm = 5, radical = FALSE,
                                 elements = list(C = c(1, 10), H = c(0, 20)))
    ex_oe <- check_formula_exist(78.04640, charge = 1, ppm = 5, radical = TRUE,
                                 elements = list(C = c(1, 10), H = c(0, 20)))
    expect_false(ex_ee)
    expect_true(ex_oe)
})

test_that("cleanmzrt remaps parent_id after row filtering and scales EISA loss tolerance", {
    base_sig <- c(100, 200, 500, 800, 1200, 1500)
    mzrt_obj <- list(
        mz = c(150.5000, 329.17473 - 18.01056 + 0.0008, 309.67473, 329.17473, 330.17809),
        rt = rep(120.0, 5),
        data = rbind(base_sig * 0.5, base_sig * 0.4, base_sig * 0.3, base_sig * 1.0, base_sig * 0.22)
    )
    class(mzrt_obj) <- "mzrt"

    res <- cleanmzrt(mzrt_obj, adduct = "[M+H]+", ppm = 5, deltart = 5, eisa = TRUE,
                     remove_artifacts = TRUE, remove_isotopes = FALSE, remove_eisa = FALSE)
    expect_equal(res$anno$peak_type, c("eisa", "monoisotopic", "isotope"))
    expect_equal(res$anno$parent_id, c(2L, NA_integer_, 2L))
    expect_equal(res$anno$mz[res$anno$parent_id[1]], 329.17473)
    expect_equal(res$anno$mz[res$anno$parent_id[3]], 329.17473)
})

test_that("cleanmzrt orients negative-mode [M+HCOO]- and [M+HCOONa-H]- adducts toward [M-H]-", {
    base_sig <- c(1000, 1500, 2200, 1800, 2600, 3100)
    # Palmitic acid C16H32O2 [M-H]- = 255.232954; [M+HCOO]- = 301.238433; [M+HCOONa-H]- = 323.220378
    mz_mh <- 255.232954
    mz_fa <- mz_mh + 46.005479
    mz_fna <- mz_mh + 67.987424
    mzrt_obj <- list(
        mz = c(mz_mh, mz_fa, mz_fna),
        rt = c(785.95, 786.02, 786.05),
        data = rbind(base_sig * 1.0, base_sig * 0.05, base_sig * 0.03)
    )
    class(mzrt_obj) <- "mzrt"

    res <- cleanmzrt(mzrt_obj, adduct = "[M-H]-", ppm = 5, deltart = 5,
                     eisa = TRUE, detect_adducts = TRUE, remove_adducts = FALSE,
                     remove_artifacts = FALSE)
    expect_equal(res$anno$peak_type, c("monoisotopic", "adduct", "adduct"))
    expect_equal(res$anno$parent_id, c(NA_integer_, 1L, 1L))
    expect_equal(res$anno$n_adducts, c(2L, 0L, 0L))
    expect_equal(res$anno$kinship_note, c("", "[M+HCOO]-", "[M+HCOONa-H]-"))

    res_rm <- cleanmzrt(mzrt_obj, adduct = "[M-H]-", ppm = 5, deltart = 5,
                        eisa = TRUE, detect_adducts = TRUE, remove_adducts = TRUE)
    expect_length(res_rm$mz, 1L)
    expect_equal(res_rm$anno$peak_type, "monoisotopic")
})

test_that("cleanmzrt orients positive-mode [M+Na]+ adduct and guards against heavy unanchored black-holes", {
    # Caffeine [M+H]+ = 195.087652, [M+Na]+ = 217.069597, [M+H-H2O]+ = 177.077087
    sig_caf <- c(5000, 6200, 4800, 7100, 5500, 6800)
    # Independent palmitic acid-like peak with its own M+1 isotope, co-eluting with heavy unanchored peak
    sig_indep <- c(2000, 1200, 4100, 1500, 3200, 1900)
    # Heavy unanchored peak (~900 Da) with noisy correlation (~0.87) and larger RT jitter (2.8s)
    sig_heavy <- c(1900, 1400, 3800, 1800, 3500, 1600)

    mzrt_obj <- list(
        mz = c(195.087652, 217.069597, 177.077087, 301.1410, 302.1444, 895.3210),
        rt = c(120.0, 120.1, 120.05, 400.0, 400.1, 402.8),
        data = rbind(
            sig_caf * 1.0,
            sig_caf * 0.4,
            sig_caf * 0.25,
            sig_indep,
            sig_indep * 0.18,
            sig_heavy
        )
    )
    class(mzrt_obj) <- "mzrt"

    res <- cleanmzrt(mzrt_obj, adduct = "[M+H]+", ppm = 10, deltart = 5,
                     eisa = TRUE, remove_artifacts = FALSE)
    expect_equal(res$anno$peak_type[1:3], c("monoisotopic", "adduct", "eisa"))
    expect_equal(res$anno$parent_id[2:3], c(1L, 1L))
    expect_equal(res$anno$kinship_note[2], "[M+Na]+")
    expect_gt(res$anno$p_eisa[3], 0.80)
    expect_equal(res$anno$peak_type[4:6], c("monoisotopic", "isotope", "monoisotopic"))
})

test_that("cleanmzrt de novo Stage 4A discovers synthetic polymers, PFAS CF2, and salt ladders while sparing CH2 and CH2O series", {
    # 1. 8-member PEG chain with decreasing RT (harmonic_series_dm=44.026, max_len=8, 2x harm_len=4)
    peg8_mz <- 195.122700 + (0:7) * 44.026215
    peg8_rt <- 300.0 - (0:7) * 10.0 # 300 .. 230
    # 2. 5-member endogenous +CH2 (14.01565 Da) lipid series -> MUST stay monoisotopic
    ch2_mz <- 145.122305 + (0:4) * 14.015650
    ch2_rt <- 400.0 + (0:4) * 10.0  # 400 .. 440
    # 3. 5-member endogenous +CH2O (30.010565 Da) oxidation/methoxylation series -> MUST stay monoisotopic
    ch2o_mz <- 123.044055 + (0:4) * 30.010565
    ch2o_rt <- 520.0 + (0:4) * 10.0 # 520 .. 560

    mzrt_pos <- list(
        mz = c(peg8_mz, ch2_mz, ch2o_mz),
        rt = c(peg8_rt, ch2_rt, ch2o_rt),
        data = matrix(1e6, nrow = 18, ncol = 4)
    )
    class(mzrt_pos) <- "mzrt"

    res_pos <- cleanmzrt(mzrt_pos, adduct = "[M+H]+", ppm = 10, deltart = 5,
                         eisa = FALSE, remove_artifacts = FALSE, flag_background = TRUE,
                         min_chain_len = 4L)
    expect_equal(res_pos$anno$peak_type[1:8], rep("background", 8))
    expect_true(all(grepl("^harmonic_series_dm=44\\.026", res_pos$anno$kinship_note[1:8])))
    expect_equal(res_pos$anno$peak_type[9:13], rep("monoisotopic", 5))
    expect_equal(res_pos$anno$peak_type[14:18], rep("monoisotopic", 5))

    # Negative mode zero-library discovery: PFAS CF2 (49.9968 Da) + co-eluting HCOONa (67.9874 Da)
    pfas_mz <- 312.972811 + (0:3) * 49.996806 # C6HF11O2 .. C9HF17O2 [M-H]-
    pfas_rt <- c(200.0, 225.0, 250.0, 275.0)
    salt_mz <- 249.1860 + (0:3) * 67.987424   # co-eluting HCOONa clusters
    salt_rt <- c(80.0, 80.2, 80.4, 80.6)

    mzrt_neg <- list(
        mz = c(pfas_mz, salt_mz),
        rt = c(pfas_rt, salt_rt),
        data = matrix(1e6, nrow = 8, ncol = 4)
    )
    class(mzrt_neg) <- "mzrt"

    res_neg <- cleanmzrt(mzrt_neg, adduct = "[M-H]-", ppm = 10, deltart = 5,
                         elements = list(C = c(1, 30), H = c(0, 60), N = c(0, 10),
                                         O = c(0, 10), P = c(0, 4), S = c(0, 4), F = c(0, 30)),
                         eisa = FALSE, remove_artifacts = FALSE, flag_background = TRUE,
                         min_chain_len = 4L)
    expect_equal(res_neg$anno$peak_type[1:4], rep("background", 4))
    expect_true(all(grepl("abiological_series_dm=49\\.997", res_neg$anno$kinship_note[1:4])))
    expect_equal(res_neg$anno$peak_type[5:8], rep("background", 4))
    expect_true(all(grepl("abiological_salt_dm=67\\.987", res_neg$anno$kinship_note[5:8])))
})

test_that("cleanmzrt tags dominant-protected bleed, blank subtraction, and remaps parent_id on background removal", {
    # 1 strong peak + 4 baseline bleed streaks at m/z 255.2324 (palmitic-like mass) across 300s
    # + 4 flat-intensity column bleed peaks at m/z 301.1410 across 300s
    # + 1 caffeine ion (parent) with M+1 isotope and blank-enriched feature
    sig_strong <- c(1e3, 5e7, 5e7, 5e7)
    sig_low <- c(1e3, 5e5, 5e5, 5e5)
    sig_flat <- c(1e3, 1e6, 1e6, 1e6)
    # Blank col 1 has high background for index 12 (223.0965), samples cols 2:4 are low
    mat_caf <- c(1e5, 1e6, 1e6, 1e6)
    mat_blank_bg <- c(5e6, 1e5, 1e5, 1e5)

    mzrt_obj <- list(
        mz = c(255.2324, rep(255.2324, 4), rep(301.1410, 4), 195.087652, 196.091007, 223.0965),
        rt = c(400.0, 100.0, 200.0, 300.0, 500.0, 120.0, 240.0, 360.0, 480.0, 50.0, 50.05, 70.0),
        data = rbind(
            sig_strong,
            sig_low, sig_low, sig_low, sig_low,
            sig_flat, sig_flat, sig_flat, sig_flat,
            mat_caf,
            mat_caf * 0.09,
            mat_blank_bg
        )
    )
    class(mzrt_obj) <- "mzrt"

    res <- cleanmzrt(mzrt_obj, adduct = "[M+H]+", ppm = 10, deltart = 2, cor_cutoff = 0.0,
                     eisa = FALSE, remove_artifacts = FALSE, flag_background = TRUE,
                     blank_idx = 1L, blank_fold = 3.0)
    expect_equal(res$anno$peak_type[1], "monoisotopic")
    expect_equal(res$anno$peak_type[2:5], rep("background", 4))
    expect_equal(res$anno$kinship_note[2:5], rep("bleed_streak", 4))
    expect_equal(res$anno$peak_type[6:9], rep("background", 4))
    expect_equal(res$anno$kinship_note[6:9], rep("bleed_streak", 4))
    expect_equal(res$anno$peak_type[10:12], c("monoisotopic", "isotope", "background"))
    expect_equal(res$anno$kinship_note[12], "blank_bg")

    res_rm <- cleanmzrt(mzrt_obj, adduct = "[M+H]+", ppm = 10, deltart = 2, cor_cutoff = 0.0,
                        eisa = FALSE, remove_artifacts = TRUE, flag_background = TRUE,
                        remove_background = TRUE, blank_idx = 1L, blank_fold = 3.0)
    # Retained rows: original 1 (255.2324 strong), 10 (195.0877 mono), 11 (196.0910 iso)
    expect_equal(nrow(res_rm$anno), 3L)
    expect_equal(res_rm$anno$peak_type, c("monoisotopic", "monoisotopic", "isotope"))
    expect_equal(res_rm$anno$parent_id[3], 2L)
})

test_that("cleanmzrt discovers [M+K-2H]-, [M+NO3]-, and post-background de novo non-biological adducts", {
    base_sig <- c(1000, 1500, 2200, 1800, 2600, 3100)
    mz_mh <- 255.232954
    mzrt_neg <- list(
        mz = c(mz_mh, mz_mh + 37.955882, mz_mh + 62.995643),
        rt = c(785.95, 786.00, 786.02),
        data = rbind(base_sig * 1.0, base_sig * 0.12, base_sig * 0.08)
    )
    class(mzrt_neg) <- "mzrt"
    res_neg <- cleanmzrt(mzrt_neg, adduct = "[M-H]-", ppm = 5, deltart = 5,
                         eisa = FALSE, detect_adducts = TRUE, remove_artifacts = FALSE)
    expect_equal(res_neg$anno$peak_type, c("monoisotopic", "adduct", "adduct"))
    expect_equal(res_neg$anno$kinship_note, c("", "[M+K-2H]-", "[M+NO3]-"))

    # Stage 5A zero-library de novo non-biological adduct (+99.92476 Da Fe+HCOO-2H)
    # alongside biological +43.989829 Da (+CO2) pairs across RT = 40..340 s
    sigs <- rbind(
        c(10, 25, 18, 30, 12, 22),
        c(30, 10, 24, 14, 28, 16),
        c(15, 28, 12, 20, 35, 18),
        c(22, 14, 34, 11, 20, 30),
        c(26, 32, 14, 18, 11, 29),
        c(12, 18, 29, 34, 19, 14)
    ) * 1000
    base_mzs <- c(145.014247, 167.021066, 191.019726, 255.232954, 283.264254, 341.108935)
    base_rts <- c(40, 100, 160, 220, 280, 340)
    bio_mzs <- c(133.014247, 115.003682, 137.024417, 151.040067, 179.034982)
    bio_rts <- c(70, 130, 190, 250, 310)

    mz_all <- c(base_mzs, base_mzs + 99.924760, bio_mzs, bio_mzs + 43.989829)
    rt_all <- c(base_rts, base_rts + 0.05, bio_rts, bio_rts + 0.04)
    mat_all <- rbind(sigs, sigs * 0.25, sigs[1:5, ], sigs[1:5, ] * 0.30)
    mzrt_dn <- list(mz = mz_all, rt = rt_all, data = mat_all)
    class(mzrt_dn) <- "mzrt"

    res_dn <- cleanmzrt(mzrt_dn, adduct = "[M-H]-", ppm = 5, deltart = 5,
                        eisa = FALSE, detect_adducts = TRUE, remove_artifacts = FALSE,
                        flag_background = TRUE)
    expect_equal(res_dn$anno$peak_type[1:6], rep("monoisotopic", 6))
    expect_equal(res_dn$anno$peak_type[7:12], rep("adduct", 6))
    expect_equal(res_dn$anno$parent_id[7:12], 1:6)
    expect_true(all(res_dn$anno$kinship_note[7:12] == "denovo_adduct_dm=99.925"))
    # Biological +CO2 pairs must NOT be turned into de novo adducts
    expect_equal(res_dn$anno$peak_type[13:22], rep("monoisotopic", 10))
})

test_that("cleanmzrt propagates background ancestry to derivatives and produces dark-matter summary", {
    # 8-member PEG ladder + M+1 isotope of PEG[1] + [M+Na]+ of PEG[3] + authentic Tryptophan cluster
    peg8_mz <- 195.122700 + (0:7) * 44.026215
    peg8_rt <- 300.0 - (0:7) * 10.0
    peg_sig1 <- c(2e6, 4e6, 3e6, 5e6)
    peg_sig3 <- c(3e6, 1e6, 4e6, 2e6)
    peg_mat <- matrix(1e6, nrow = 8, ncol = 4)
    peg_mat[1, ] <- peg_sig1
    peg_mat[3, ] <- peg_sig3

    trp_sig <- c(1e6, 2.5e6, 1.8e6, 3.2e6)
    trp_mzs <- c(205.097154, 206.100509, 227.079099) # [M+H]+, M+1, [M+Na]+
    trp_rts <- c(50.0, 50.02, 50.04)

    mzrt_bg <- list(
        mz = c(peg8_mz, peg8_mz[1] + 1.003355, peg8_mz[3] + 21.981945, trp_mzs),
        rt = c(peg8_rt, peg8_rt[1] + 0.02, peg8_rt[3] + 0.03, trp_rts),
        data = rbind(peg_mat, peg_sig1 * 0.12, peg_sig3 * 0.25,
                     trp_sig, trp_sig * 0.12, trp_sig * 0.30)
    )
    class(mzrt_bg) <- "mzrt"

    res <- cleanmzrt(mzrt_bg, adduct = "[M+H]+", ppm = 10, deltart = 5,
                     cor_cutoff = 0.80, eisa = TRUE, detect_adducts = TRUE,
                     flag_background = TRUE, remove_background = FALSE,
                     remove_artifacts = FALSE)
    expect_equal(res$anno$feature_role[1:8], rep("background", 8))
    expect_equal(res$anno$feature_role[9:10], c("background_derivative", "background_derivative"))
    expect_true(all(is.na(res$anno$compound_id[1:10])))
    expect_true(all(grepl("bg_ancestor", res$anno$kinship_note[9:10])))
    expect_equal(res$anno$feature_role[11:13], c("substance", "substance_derivative", "substance_derivative"))
    expect_equal(res$anno$compound_id[11:13], rep(11L, 3))

    expect_false(is.null(res$dark_matter))
    expect_equal(unname(res$dark_matter$counts["substance"]), 1L)
    expect_equal(unname(res$dark_matter$counts["substance_derivative"]), 2L)
    expect_equal(unname(res$dark_matter$counts["background"]), 8L)
    expect_equal(unname(res$dark_matter$counts["background_derivative"]), 2L)

    ann_vec <- c(rep(FALSE, 10), TRUE, FALSE, FALSE)
    dm_out <- summary(res, annotated = ann_vec)
    expect_equal(dm_out$apparent_dark_matter_n, 12L)
    expect_equal(dm_out$true_dark_matter_n, 0L)

    # Removing background removes BOTH canonical background and background_derivative rows
    res_rm <- cleanmzrt(mzrt_bg, adduct = "[M+H]+", ppm = 10, deltart = 5,
                        cor_cutoff = 0.80, eisa = TRUE, detect_adducts = TRUE,
                        flag_background = TRUE, remove_background = TRUE,
                        remove_artifacts = TRUE)
    expect_equal(nrow(res_rm$anno), 3L)
    expect_equal(res_rm$anno$feature_role, c("substance", "substance_derivative", "substance_derivative"))
    expect_equal(res_rm$anno$compound_id, c(1L, 1L, 1L))
    expect_equal(res_rm$anno$parent_id, c(NA_integer_, 1L, 1L))
})

test_that("cleanmzrt rescues doubly-charged z=2 ions and lone fallback adducts while rejecting artifacts", {
    sig_z2 <- c(1e6, 2e6, 1.5e6, 3e6)
    sig_na <- c(3e6, 1e6, 2.5e6, 1.2e6)
    sig_art <- c(1e5, 2e5, 1.5e5, 2.2e5)
    mzrt_obj <- list(
        mz = c(109.0809, 109.582578, 222.1575, 50.5000, 270.3185),
        rt = c(66.15, 66.16, 25.59, 150.0, 200.0),
        data = rbind(sig_z2, sig_z2 * 0.14, sig_na, sig_art, sig_art * 1.1)
    )
    class(mzrt_obj) <- "mzrt"

    res <- cleanmzrt(mzrt_obj,
                     adduct = c("[M+H]+", "[M+Na]+", "[M+NH4]+"),
                     ppm = 5, window = 0, min_mz_tol = 0.001,
                     deltart = 5, cor_cutoff = 0.80,
                     eisa = FALSE, detect_adducts = FALSE,
                     flag_background = FALSE, remove_artifacts = FALSE)
    expect_equal(res$anno$peak_type, c("monoisotopic", "isotope", "monoisotopic", "artifact", "artifact"))
    expect_equal(res$anno$adduct[1], "[M+2H]2+")
    expect_equal(res$anno$parent_id[2], 1L)
    expect_true(grepl("z2_parent", res$anno$kinship_note[1]))
    expect_true(grepl("z2_isotope", res$anno$kinship_note[2]))
    expect_equal(res$anno$adduct[3], "[M+Na]+")
})
