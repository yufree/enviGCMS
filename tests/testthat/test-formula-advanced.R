test_that("checkGoldenRules validates formulas correctly", {
    # Valid natural molecules
    g_glc <- checkGoldenRules("C6H12O6")
    expect_true(g_glc$valid)
    expect_true(g_glc$senior_rules)
    expect_true(g_glc$hc_pass)
    expect_equal(g_glc$hc_ratio, 2)
    expect_equal(g_glc$dbe, 1)

    g_caf <- checkGoldenRules("C8H10N4O2")
    expect_true(g_caf$valid)

    # Chemically impossible formula with extreme H/C and negative DBE
    g_bad <- checkGoldenRules("C3H32N12O3")
    expect_false(g_bad$valid)
    expect_false(g_bad$hc_pass)
    expect_false(g_bad$dbe_pass)

    # Formula violating Senior rules
    g_rad <- checkGoldenRules("CH3", z = 0) # radical (odd valence sum = 7)
    expect_false(g_rad$senior_rules)
    expect_false(g_rad$valid)
})

test_that("scoreIsotopes calculates cosine and log-likelihood", {
    obs_m <- c(180.0634, 181.0668, 182.0712)
    obs_i <- c(100.0, 6.7, 1.2)
    theo_m <- c(180.06339, 181.06674, 182.0718)
    theo_i <- c(1.0, 0.066, 0.012)

    sc <- scoreIsotopes(obs_m, obs_i, theo_m, theo_i, tolerance = 0.005)
    expect_gt(sc$cosine, 0.99)
    expect_gt(sc$weighted_cosine, 0.99)
    expect_equal(sc$matched_peaks, 3)
    expect_true(is.numeric(sc$log_likelihood))
})

test_that("getformula supports vectorization and golden rules", {
    mzs <- c(180.0634, 194.0804)
    res <- getformula(mzs, golden_rules = TRUE, nthreads = 1)
    expect_length(res, 2)
    expect_true("C6H12O6" %in% res[[1]])
    expect_true("C8H10N4O2" %in% res[[2]])
})

test_that("checkGoldenRules uses full element table valences and Senior Rule 3", {
    # Divalent metals (Mg, Ca, Zn) have valence 2 in the element table
    expect_true(checkGoldenRules("MgCl2")$senior_rules)
    expect_true(checkGoldenRules("CaO")$senior_rules)
    expect_true(checkGoldenRules("ZnCl2")$senior_rules)
    # Small unsaturated molecules with multiple bonds (sum_valence >= 2*(N-1))
    expect_true(checkGoldenRules("CO2")$senior_rules)
    expect_true(checkGoldenRules("C2H2")$senior_rules)
    expect_true(checkGoldenRules("SO3")$senior_rules)
})

test_that("HORIZON scales tolerance for multi-charged ions and solves wide leaf windows", {
    # Doubly charged ion z = 2 shifted by 4 ppm on m/z scale (within 5 ppm tolerance)
    mz_z2 <- enviGCMS:::.getMolecule("C6H12O6", z = 2)$exactmass
    mz_query <- mz_z2 * (1 + 4e-6)
    res_single <- enviGCMS:::.decomposeMass(mz_query, ppm = 5, mzabs = 0, z = 2, maxisotopes = 0)
    expect_true("C6H12O6" %in% res_single$formula)
    res_batch <- enviGCMS:::.decomposeMass(c(mz_query, mz_query), ppm = 5, mzabs = 0, z = 2, maxisotopes = 0)
    expect_true("C6H12O6" %in% res_batch[[1]]$formula)

    # Wide leaf window (tol = 1.2 Da > 0.5 * m_H) should enumerate both C2H4 and C2H6
    m_c2h5 <- 0.5 * (enviGCMS:::.getMolecule("C2H4")$exactmass + enviGCMS:::.getMolecule("C2H6")$exactmass)
    res_wide <- getformula(m_c2h5, window = 1.2, ppm = 0,
                           elements = list(C = c(2, 2), H = c(0, 10)))
    expect_true(all(c("C2H4", "C2H6") %in% res_wide[[1]]))
})

test_that("check_formula_exist rapidly identifies adduct ions and rejects artifacts without adduct list", {
    # Real chemical ions:
    # 1. Protonated caffeine: m/z 195.0877 (charge = 1)
    # 2. Lithium adduct of glucose [M+Li]+: m/z 187.0788 (charge = 1)
    # 3. Sodium adduct of glucose [M+Na]+: m/z 203.0526 (charge = 1)
    # 4. Potassium adduct of glucose [M+K]+: m/z 219.0265 (charge = 1)
    # 5. Chloride adduct of glucose [M+Cl]-: m/z 215.0328 (charge = -1)
    # 6. Natural artifacts from spmeinvivo: m/z 270.3185, 100.5107, 50.5000

    mz_pos <- c(195.0877, 187.0788, 203.0526, 219.0265, 270.3185, 100.5107, 50.5000)
    res_pos <- check_formula_exist(mz_pos, charge = 1, ppm = 10)
    expect_equal(res_pos, c(TRUE, TRUE, TRUE, TRUE, FALSE, FALSE, FALSE))

    mz_neg <- c(215.0328, 270.3185, 100.5107)
    res_neg <- check_formula_exist(mz_neg, charge = -1, ppm = 10)
    expect_equal(res_neg, c(TRUE, FALSE, FALSE))

    # Multi-charge candidate checking: e.g. charge = c(1, 2)
    mz_multi <- c(195.0877, 648.8460, 270.3185)
    res_multi <- check_formula_exist(mz_multi, charge = c(1, 2), ppm = 10)
    expect_equal(res_multi, c(TRUE, TRUE, FALSE))

    # Empty vector edge case
    expect_length(check_formula_exist(numeric(0)), 0)
})

test_that("getformula chem_prior = FALSE disables heteroatom penalties completely", {
    # Compare two valid formulas near 300 Da: one with P/F, one pure CHNO
    f_pf <- "C10H14F3N2O3P"
    f_no <- "C15H18N4O3"
    m_pf <- enviGCMS:::.getMolecule(f_pf, z = 0, maxisotopes = 0)$exactmass
    m_no <- enviGCMS:::.getMolecule(f_no, z = 0, maxisotopes = 0)$exactmass
    # Query at exact mass of each molecule
    res_np_pf <- getformula(m_pf, charge = 0, window = 0, ppm = 5, top = 50, chem_prior = FALSE)
    res_np_no <- getformula(m_no, charge = 0, window = 0, ppm = 5, top = 50, chem_prior = FALSE)
    s_np_pf <- res_np_pf$score[res_np_pf$formula == f_pf][1]
    s_np_no <- res_np_no$score[res_np_no$formula == f_no][1]
    # Exact-mass match gets score 1.0 under pure Gaussian mass error regardless of P/F
    expect_equal(s_np_pf, 1.0, tolerance = 1e-4)
    expect_equal(s_np_no, 1.0, tolerance = 1e-4)

    # Under chem_prior = TRUE, the P/F formula at exact mass is strictly penalized below 1.0
    res_pr_pf <- getformula(m_pf, charge = 0, window = 0, ppm = 5, top = 50, chem_prior = TRUE,
                            isotope = list(mz = c(m_pf, m_pf + 1.003355), intensity = c(100, 11.5)))
    res_np_iso <- getformula(m_pf, charge = 0, window = 0, ppm = 5, top = 50, chem_prior = FALSE,
                             isotope = list(mz = c(m_pf, m_pf + 1.003355), intensity = c(100, 11.5)))
    s_pr_iso <- res_pr_pf$score[res_pr_pf$formula == f_pf][1]
    s_np_iso <- res_np_iso$score[res_np_iso$formula == f_pf][1]
    expect_lt(s_pr_iso, s_np_iso)
})

test_that("unknown element raises a clean R error without ABI crash", {
    expect_error(enviGCMS:::.getMolecule("C18H31GdN4O9", z = 0, maxisotopes = 0), "Gd")
    expect_error(checkGoldenRules("C18H31GdN4O9", z = 0), "Gd")
})
