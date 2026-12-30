context("cleanMGF")

mgf_path <- local({
    tmp <- tempfile(fileext = ".mgf")
    writeLines(c(
        "BEGIN IONS",
        "TITLE=caffeine_test",
        "PEPMASS=195.087652",
        "CHARGE=1+",
        "195.087652 100.0",
        "140.081838 60.0",
        "124.086924 35.0",
        "97.063449 20.0",
        "301.234567 10.0",
        "END IONS",
        "",
        "BEGIN IONS",
        "TITLE=no_pepmass",
        "100.0 50.0",
        "200.0 25.0",
        "END IONS",
        "",
        "BEGIN IONS",
        "TITLE=impossible_precursor",
        "PEPMASS=0.5",
        "CHARGE=1+",
        "150.0 100.0",
        "250.0 40.0",
        "END IONS"
    ), tmp)
    tmp
})

test_that(".parse_mgf parses blocks, headers and peaks", {
    sp <- enviGCMS:::.parse_mgf(mgf_path)
    expect_length(sp, 3)
    expect_true(any(grepl("^PEPMASS=", sp[[1]]$headers)))
    expect_equal(sp[[1]]$peaks$mz,
                 c(195.087652, 140.081838, 124.086924, 97.063449, 301.234567))
    expect_equal(sp[[2]]$peaks$intensity, c(50, 25))
})

test_that(".mgf_charge parses common formats", {
    expect_equal(enviGCMS:::.mgf_charge("1+"), 1L)
    expect_equal(enviGCMS:::.mgf_charge("2+"), 2L)
    expect_equal(enviGCMS:::.mgf_charge("+2"), 2L)
    expect_equal(enviGCMS:::.mgf_charge("2-"), -2L)
    expect_equal(enviGCMS:::.mgf_charge(NA_character_), 1L)
})

test_that(".explain_peaks flags only sub-formula peaks", {
    mz <- c(195.087652, 140.081838, 97.063449, 301.234567)
    mask <- enviGCMS:::.explain_peaks(mz, "C8H10N4O2", 1.007276, 1, 5)
    expect_equal(mask, c(TRUE, TRUE, TRUE, FALSE))
})

test_that(".formula_chem_prior down-weights halogen / high-hetero parents", {
    cho <- enviGCMS:::.formula_chem_prior("C35H42O16")
    halo <- enviGCMS:::.formula_chem_prior("C33H43F4N2O7PS")
    expect_gt(cho, halo)
    expect_gt(cho, 0.9)
    expect_lt(halo, 0.3)
    # Equal explained-frac: CHO still wins on score
    expect_gt(0.77 * cho, 0.77 * halo)
})

test_that("cleanMGF keeps explainable peaks and writes output", {
    out <- tempfile(fileext = ".mgf")
    res <- cleanMGF(mgf_path, out_file = out, adduct = "[M+H]+",
                    min_peaks = 2)
    expect_s3_class(res, "data.frame")
    expect_equal(nrow(res), 3)

    # Caffeine spectrum: 4 real sub-formula peaks kept, noise removed
    expect_equal(res$n_kept[1], 4)
    expect_equal(res$n_before[1], 5)
    expect_equal(res$status[1], "cleaned")
    expect_false(is.na(res$formula[1]))

    # Spectrum without PEPMASS passes through unchanged
    expect_equal(res$status[2], "kept (no pepmass)")
    expect_equal(res$n_kept[2], 2)

    # Spectrum with impossible precursor mass has no candidates
    expect_equal(res$status[3], "kept (no formula candidates)")

    # Output file contains FORMULA header and dropped noise peak is gone
    txt <- readLines(out)
    expect_true(any(grepl("^FORMULA=", txt)))
    expect_false(any(grepl("301\\.234567", txt)))
    expect_true(any(grepl("^140\\.081838", txt)))
    # PEPMASS-less spectrum kept in output
    expect_true(any(grepl("100\\.0 50\\.0", txt)))
    # Impossible-precursor spectrum kept in output
    expect_true(any(grepl("^150\\.0 100\\.0", txt)))
})

test_that("cleanMGF drops spectra below min_peaks", {
    out <- tempfile(fileext = ".mgf")
    tmp <- tempfile(fileext = ".mgf")
    writeLines(c(
        "BEGIN IONS",
        "TITLE=only_noise",
        "PEPMASS=195.087652",
        "CHARGE=1+",
        "301.234567 100.0",
        "402.345678 50.0",
        "END IONS"
    ), tmp)
    res <- cleanMGF(tmp, out_file = out, adduct = "[M+H]+", min_peaks = 2)
    expect_equal(res$status[1], "dropped")
    txt <- readLines(out)
    expect_false(any(grepl("only_noise", txt)))
})

test_that("cleanMGF rejects multiple adducts", {
    expect_error(cleanMGF(mgf_path, adduct = c("[M+H]+", "[M+Na]+")),
                 "single adduct")
})

test_that(".explain_peaks honors min_mzabs floor and radical/zero-H fragments", {
    # Low-m/z caffeine fragment C4H7N2+ (exact ion m/z 83.06037) shifted by +1.5 mDa (~18 ppm)
    mz_shifted <- 83.06037 + 0.0015
    expect_false(enviGCMS:::.explain_peaks(mz_shifted, "C8H10N4O2", 1.007276, 1,
                                           mass_accuracy = 10, min_mzabs = 0))
    expect_true(enviGCMS:::.explain_peaks(mz_shifted, "C8H10N4O2", 1.007276, 1,
                                          mass_accuracy = 10, min_mzabs = 0.002))

    # Zero-hydrogen perfluoroalkyl fragment CF3+ (m/z 68.99466) from C8HF15O2
    expect_true(enviGCMS:::.explain_peaks(68.99466, "C8HF15O2", 1.007276, 1,
                                          mass_accuracy = 10, min_mzabs = 0.002))
})

test_that("EI [M]+ and TMS [M-CH3]+ modes work in getformula and cleanMGF", {
    # Caffeine M+. radical cation (neutral 194.080376 - me = 194.079827)
    f_ei <- getformula(194.079827, adduct = "[M]+", window = 0, ppm = 5)[[1]]
    expect_true("C8H10N4O2" %in% f_ei)

    # EI spectrum of caffeine with M+. (194.07983), EE+ fragment C4H7N2+ (83.06037),
    # OE+. fragment C7H7N3O+. (149.05836), and chimeric noise (301.23457)
    tmp_ei <- tempfile(fileext = ".mgf")
    out_ei <- tempfile(fileext = ".mgf")
    writeLines(c(
        "BEGIN IONS",
        "TITLE=caffeine_EI",
        "PEPMASS=194.079827",
        "CHARGE=1+",
        "194.079827 100.0",
        "149.058364 45.0",
        "83.060374 30.0",
        "301.234567 15.0",
        "END IONS"
    ), tmp_ei)
    res_ei <- cleanMGF(tmp_ei, out_file = out_ei, adduct = "[M]+",
                       mass_accuracy = 10)
    expect_equal(res_ei$formula[1], "C8H10N4O2")
    expect_equal(res_ei$n_kept[1], 3)
    expect_equal(res_ei$n_before[1], 4)

    # TMS-derivatized [M-CH3]+ quasi-molecular ion:
    # Trimethylsilyl-ethanol C5H14OSi (neutral 118.081391), [M-CH3]+ = C4H11OSi+ (103.057367)
    f_tms <- getformula(103.057367, adduct = "[M-CH3]+", window = 0, ppm = 5,
                        elements = list(C = c(1, 20), H = c(0, 50), O = c(0, 10), Si = c(0, 3)))[[1]]
    expect_true("C5H14OSi" %in% f_tms)
})
