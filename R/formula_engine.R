#' @useDynLib enviGCMS, .registration = TRUE
#' @importFrom Rcpp evalCpp
NULL

#' Internal wrapper for mass decomposition using the HORIZON algorithm
#'
#' Powered by the HORIZON (Heavy-first Ordered Recursive Inference with
#' Zero-loop Optimal Navigation) engine. Supports both single mass decomposition
#' and vectorized multi-threaded batch decomposition with Fiehn Seven Golden Rules
#' filtering and high-resolution instrument peak merging.
#'
#' @param mass Numeric mass or vector of masses to decompose.
#' @param ppm Allowed deviation in ppm (default: 2.0).
#' @param mzabs Absolute deviation in Da (default: 0.0001).
#' @param elements Allowed chemical elements (character string or list).
#' @param minElements Lower bounds formula string.
#' @param maxElements Upper bounds formula string.
#' @param z Charge state (default: 0).
#' @param maxisotopes Maximum number of isotopes (default: 10).
#' @param golden_rules Logical, whether to apply Fiehn Seven Golden Rules (default: TRUE).
#' @param resolution Instrument resolving power (m / FWHM) for merging fine isotope peaks (default: 0).
#' @param fwhm Peak width at half maximum in Da for merging isotope peaks (default: 0).
#' @param nthreads Number of parallel threads for multi-mass decomposition (default: 1).
#' @param limit Maximum number of candidate formulas kept per mass, best mass
#'   match first; 0 keeps all candidates (default: 0).
#' @return List of decomposition results compatible with Rdisop.
#' @noRd
.decomposeMass <- function(mass, ppm = 2.0, mzabs = 0.0001, elements = NULL,
                           minElements = "", maxElements = "", z = 0,
                           maxisotopes = 10, golden_rules = TRUE,
                           resolution = 0.0, fwhm = 0.0, nthreads = 1,
                           limit = 0) {
    if (is.null(minElements)) minElements <- ""
    if (is.null(maxElements)) maxElements <- ""

    if (length(mass) == 0) {
        return(list(formula = character(0), score = numeric(0),
                    exactmass = numeric(0), charge = integer(0),
                    parity = character(0), valid = character(0),
                    DBE = numeric(0), isotopes = list(),
                    hc_ratio = numeric(0), senior_rules = logical(0)))
    }

    if (length(mass) == 1) {
        rcpp_decompose_mass(
            mass = as.numeric(mass),
            ppm = as.numeric(ppm),
            mzabs = as.numeric(mzabs),
            elements = elements,
            minElements = as.character(minElements),
            maxElements = as.character(maxElements),
            z = as.integer(z),
            maxisotopes = as.integer(maxisotopes),
            golden_rules = as.logical(golden_rules),
            resolution = as.numeric(resolution),
            fwhm = as.numeric(fwhm),
            limit = as.integer(limit)
        )
    } else {
        rcpp_decompose_masses(
            masses = as.numeric(mass),
            ppm = as.numeric(ppm),
            mzabs = as.numeric(mzabs),
            elements = elements,
            minElements = as.character(minElements),
            maxElements = as.character(maxElements),
            z = as.integer(z),
            maxisotopes = as.integer(maxisotopes),
            golden_rules = as.logical(golden_rules),
            resolution = as.numeric(resolution),
            fwhm = as.numeric(fwhm),
            nthreads = as.integer(nthreads),
            limit = as.integer(limit)
        )
    }
}

#' Internal empirical top-1 confidence lookup
#'
#' Calibrated on ~30k simulated features (m/z 300-600, 5 ppm window,
#' Orbitrap-like 2-5% intensity noise, CHNOPS and halogen spaces) as the
#' observed P(top-1 formula correct) given the number of valid candidates
#' and the isotope-score margin between the best and second-best candidate.
#' Heuristic outside the calibration domain.
#'
#' @param ncand integer vector, number of valid candidates in the window.
#' @param margin numeric vector, top1 minus top2 isotope cosine (0 when no
#'   isotope pattern was supplied; Inf for a unique candidate).
#' @param has_isotope logical, whether an MS1 isotope pattern was supplied
#'   (default TRUE).
#' @return numeric vector of calibrated P(top-1 correct).
#' @noRd
.top1_confidence <- function(ncand, margin, has_isotope = TRUE) {
        nb <- cut(pmax(as.integer(ncand), 1L),
                  c(0, 2, 5, 20, Inf), labels = FALSE)
        if (!isTRUE(has_isotope)) {
                mass_tab <- c(0.90, 0.58, 0.25, 0.08)
                return(unname(mass_tab[nb]))
        }
        tab <- matrix(c(
                0.98, 0.95, 0.89, 0.74,
                1.00, 1.00, 1.00, 0.98,
                1.00, 1.00, 1.00, 1.00
        ), nrow = 4, ncol = 3, byrow = FALSE)
        mb <- ifelse(!is.finite(margin) | margin >= 0.005, 3L,
                     ifelse(margin >= 0.001, 2L, 1L))
        unname(tab[cbind(nb, mb)])
}

#' Parse a single MS1 spectrum / isotope pattern into list(mz, intensity)
#' @noRd
.parse_single_spec <- function(x) {
        if (is.matrix(x) && is.numeric(x)) {
                if (ncol(x) == 2 && nrow(x) != 2) {
                        return(list(mz = as.numeric(x[, 1]),
                                    intensity = as.numeric(x[, 2])))
                } else if (nrow(x) == 2) {
                        return(list(mz = as.numeric(x[1, ]),
                                    intensity = as.numeric(x[2, ])))
                }
        }
        if (is.list(x)) {
                int_col <- if (!is.null(x$intensity)) x$intensity else x$ins
                if (!is.null(x$mz) && !is.null(int_col) &&
                    is.numeric(x$mz) && is.numeric(int_col)) {
                        return(list(mz = as.numeric(x$mz),
                                    intensity = as.numeric(int_col)))
                }
        }
        NULL
}

#' Normalize MS1 scan / isotope input into a list of length nm
#' @noRd
.normalize_isotope_input <- function(isotope, nm) {
        if (is.null(isotope)) return(NULL)
        single <- .parse_single_spec(isotope)
        if (!is.null(single)) {
                out <- vector("list", nm)
                out[] <- list(single)
                return(out)
        }
        if (is.list(isotope) && !is.data.frame(isotope)) {
                if (length(isotope) != nm) {
                        stop("isotope must be a single spectrum (list/data.frame/matrix ",
                             "with mz and intensity) or one per mass", call. = FALSE)
                }
                return(lapply(isotope, function(x) {
                        if (is.null(x)) return(NULL)
                        sp <- .parse_single_spec(x)
                        if (is.null(sp)) {
                                stop("each isotope entry needs $mz and $intensity",
                                     call. = FALSE)
                        }
                        sp
                }))
        }
        stop("isotope must be list/data.frame(mz =, intensity =), a 2-col/2-row ",
             "matrix, or a list of such spectra", call. = FALSE)
}

#' Internal wrapper for molecule mass and isotope calculation using the HORIZON engine
#'
#' @param formula Character formula string.
#' @param elements Allowed chemical elements (optional).
#' @param z Charge state (default: 0).
#' @param maxisotopes Maximum number of isotopes (default: 10).
#' @param resolution Instrument resolving power (default: 0).
#' @param fwhm Peak width at half maximum in Da (default: 0).
#' @return List of molecule properties compatible with Rdisop.
#' @noRd
.getMolecule <- function(formula, elements = NULL, z = 0, maxisotopes = 10,
                         resolution = 0.0, fwhm = 0.0) {
    rcpp_get_molecule(
        formula = as.character(formula),
        z = as.integer(z),
        maxisotopes = as.integer(maxisotopes),
        resolution = as.numeric(resolution),
        fwhm = as.numeric(fwhm)
    )
}

#' Check Chemical Formula against Fiehn Seven Golden Rules
#'
#' Evaluates whether a candidate chemical formula satisfies heuristic chemical
#' rules based on Senior's valence rules (Senior 1951), Hydrogen-to-Carbon (H/C) ratios,
#' heteroatom ratios (N/C, O/C, P/C, S/C, Halogen/C), and Double Bond Equivalents (DBE)
#' as described by Kind & Fiehn (2007).
#'
#' @param formula Character string representing molecular formula (e.g. \code{"C6H12O6"}).
#' @param z Integer charge state (default: 0).
#' @param min_hc Numeric minimum H/C ratio (default: 0.1).
#' @param max_hc Numeric maximum H/C ratio (default: 6.0).
#' @param max_dbe Numeric maximum DBE (default: 40.0).
#' @param radical Logical, whether the ion is an odd-electron radical ion (e.g., EI \eqn{M^{+\bullet}}; default: FALSE).
#' @return A list containing booleans indicating whether the formula passed Senior rules,
#'   H/C ratio, heteroatom ratios, DBE, nitrogen rule, and overall validity.
#' @references
#' Kind, T., Fiehn, O. Seven Golden Rules for heuristic filtering of molecular formulas
#' obtained by accurate mass spectrometry. BMC Bioinformatics 8, 105 (2007).
#' \doi{10.1186/1471-2105-8-105}
#'
#' Senior, J. K. Partitions and their representative graphs.
#' Am. J. Math. 73, 663-689 (1951).
#' @examples
#' checkGoldenRules("C6H12O6")
#' checkGoldenRules("C3H32N12O3") # chemically impossible formula
#' @export
checkGoldenRules <- function(formula, z = 0, min_hc = 0.1, max_hc = 6.0, max_dbe = 40.0, radical = FALSE) {
    rcpp_check_golden_rules(
        formula = as.character(formula),
        z = as.integer(z),
        min_hc = as.numeric(min_hc),
        max_hc = as.numeric(max_hc),
        max_dbe = as.numeric(max_dbe),
        radical = as.logical(radical)
    )
}

#' Calculate Isotopic Pattern Similarity Scores
#'
#' Computes modern spectral similarity metrics including Cosine similarity,
#' intensity-weighted dot product, and log-likelihood between observed mass
#' spectral peaks and theoretical isotopic distributions.
#'
#' @param obs_mz Numeric vector of observed m/z values.
#' @param obs_int Numeric vector of observed intensities.
#' @param theo_mz Numeric vector of theoretical isotopic m/z values.
#' @param theo_int Numeric vector of theoretical isotopic abundances.
#' @param tolerance Numeric mass tolerance for peak alignment (default: 0.005).
#' @param ppm Logical indicating whether \code{tolerance} is in ppm (default: FALSE).
#' @return A list containing:
#'   \item{cosine}{Cosine similarity (unweighted dot product of normalized spectra).}
#'   \item{weighted_cosine}{Mass- and intensity-weighted dot product (MassBank/NIST style).}
#'   \item{log_likelihood}{Multinomial log-likelihood of observed peak distribution.}
#'   \item{matched_peaks}{Integer count of successfully matched peaks.}
#' @examples
#' obs_m <- c(180.0634, 181.0668)
#' obs_i <- c(100, 6.5)
#' theo_m <- c(180.0634, 181.0668)
#' theo_i <- c(1.0, 0.066)
#' scoreIsotopes(obs_m, obs_i, theo_m, theo_i)
#' @export
scoreIsotopes <- function(obs_mz, obs_int, theo_mz, theo_int, tolerance = 0.005, ppm = FALSE) {
    rcpp_score_isotopes(
        obs_mz = as.numeric(obs_mz),
        obs_int = as.numeric(obs_int),
        theo_mz = as.numeric(theo_mz),
        theo_int = as.numeric(theo_int),
        tolerance = as.numeric(tolerance),
        ppm = as.logical(ppm)
    )
}

#' Fast Check if Masses Have Valid Chemical Formulas using HORIZON
#'
#' Rapidly checks whether given mass-to-charge ratios (\eqn{m/z}) can correspond
#' to at least one chemically plausible formula under Fiehn Seven Golden Rules.
#' Uses early-termination depth-first search in the HORIZON decomposition engine,
#' achieving microsecond per-peak throughput without generating candidate lists.
#'
#' Default element bounds are tailored for non-targeted adduct and artifact screening
#' by including alkali metals (\code{Li}, \code{Na}, \code{K}) and halogens (\code{Cl}) in addition
#' to standard organic elements (\code{CHNOPS}), enabling direct screening of
#' intact adduct ions (\eqn{[M+H]^+, [M+Li]^+, [M+Na]^+, [M+K]^+, [M-H]^-, [M+Cl]^-})
#' without needing an explicit adduct list.
#'
#' @param mz Numeric vector of mass-to-charge ratios (\eqn{m/z}) or exact masses.
#' @param charge Integer charge state of the ion (default: 1 for positive ions;
#'   use -1 for negative ions, 0 for neutral masses).
#' @param window Numeric absolute mass tolerance in Da added to \code{ppm} (default: 0).
#' @param ppm Numeric relative mass tolerance in ppm (default: 10).
#' @param elements Named list of element bounds. Defaults to a comprehensive space
#'   covering organic metabolites, alkali adducts, and halogens:
#'   \code{list(C = c(1, 100), H = c(0, 200), N = c(0, 30), O = c(0, 40), P = c(0, 8), S = c(0, 8), Li = c(0, 2), Na = c(0, 2), K = c(0, 2), Cl = c(0, 4))}.
#' @param golden_rules Logical, whether to enforce Fiehn Seven Golden Rules (default: TRUE).
#' @param radical Logical, whether to test as an odd-electron radical ion \eqn{M^{\pm\bullet}} (default: FALSE).
#' @param nthreads Integer number of OpenMP threads (default: 1).
#' @return Logical vector of length \code{length(mz)}, where \code{TRUE} indicates at least
#'   one valid formula exists within tolerance, and \code{FALSE} indicates an impossible
#'   mass defect / artifact.
#' @examples
#' # True chemical ion vs artifact
#' check_formula_exist(c(195.0877, 270.3185), charge = 1, ppm = 10)
#' # [1]  TRUE FALSE
#' @export
check_formula_exist <- function(mz,
                                charge = 1,
                                window = 0,
                                ppm = 10,
                                elements = list(
                                    C  = c(1, 100),
                                    H  = c(0, 200),
                                    N  = c(0, 30),
                                    O  = c(0, 40),
                                    P  = c(0, 8),
                                    S  = c(0, 8),
                                    Li = c(0, 2),
                                    Na = c(0, 2),
                                    K  = c(0, 2),
                                    Cl = c(0, 4)
                                ),
                                golden_rules = TRUE,
                                radical = FALSE,
                                nthreads = 1) {
    if (length(mz) == 0) return(logical(0))
    minelement <- vapply(elements, function(x) x[1], 1)
    maxelement <- vapply(elements, function(x) x[2], 1)
    el_keep <- names(maxelement)[maxelement > 0 | minelement > 0]
    el_str <- paste(el_keep, sep = "", collapse = "")
    min_str <- paste(paste0(el_keep, minelement[el_keep]), sep = "", collapse = "")
    max_str <- paste(paste0(el_keep, maxelement[el_keep]), sep = "", collapse = "")

    if (isTRUE(radical)) {
        me <- 0.000548579909069
        ch <- as.integer(charge[1])
        m_neutral <- if (ch != 0L) as.numeric(mz) * abs(ch) + ch * me else as.numeric(mz)
        return(rcpp_check_formula_exist(
            masses = m_neutral,
            ppm = as.numeric(ppm),
            mzabs = as.numeric(window),
            elements = el_str,
            minElements = min_str,
            maxElements = max_str,
            z = 0L,
            golden_rules = as.logical(golden_rules),
            nthreads = as.integer(nthreads)
        ))
    }

    if (length(charge) > 1) {
        res <- rep(FALSE, length(mz))
        for (ch in charge) {
            unresolved <- which(!res)
            if (length(unresolved) == 0) break
            res[unresolved] <- rcpp_check_formula_exist(
                masses = as.numeric(mz[unresolved]),
                ppm = as.numeric(ppm),
                mzabs = as.numeric(window),
                elements = el_str,
                minElements = min_str,
                maxElements = max_str,
                z = as.integer(ch),
                golden_rules = as.logical(golden_rules),
                nthreads = as.integer(nthreads)
            )
        }
        return(res)
    }

    rcpp_check_formula_exist(
        masses = as.numeric(mz),
        ppm = as.numeric(ppm),
        mzabs = as.numeric(window),
        elements = el_str,
        minElements = min_str,
        maxElements = max_str,
        z = as.integer(charge),
        golden_rules = as.logical(golden_rules),
        nthreads = as.integer(nthreads)
    )
}
