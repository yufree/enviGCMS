#' Covert the peaks list csv file into list
#' @param path the path to your csv file
#' @return list with rtmz profile and group information as the first row
#' @seealso \code{\link{getMSP}}
#' @export
getmzrtcsv <- function(path) {
        dataraw <- utils::read.csv(path, skip = 1)
        sample_name <-
                names(utils::read.csv(path, nrows = 1)[-(1:3)])
        mz <- dataraw[, 2]
        rt <- dataraw[, 3]
        data <- dataraw[, -c(1:3)]
        colnames(data) <- sample_name
        sample_group <-
                c(t(utils::read.csv(path, nrows = 1)[-(1:3)]))
        group <-
                cbind.data.frame(sample_name, sample_group, stringsAsFactors = FALSE)
        rownames(data) <- dataraw[, 1]
        re <- list(
                data = data,
                mz = mz,
                group = group,
                rt = rt
        )
        class(re) <- "mzrt"
        return(re)
}
#' Write MSP file for NIST search
#' @param list a list with spectra information
#' @param name name of the compounds
#' @param sep numeric or logical the numbers of spectra in each file and FALSE to include all of the spectra in one msp file
#' @return none a MSP file will be created.
#' @examples
#' \dontrun{
#' intensity <- c(10000,20000,10000,30000,5000)
#' mz <- c(101,143,189,221,234)
#' writeMSP(list(list(spectra = cbind.data.frame(mz,intensity))), name = 'test')
#' }
#' @export
writeMSP <- function(list, name = 'unknown', sep = FALSE) {
        writemsp <- function(list) {
                mz <- paste(list$spectra$mz, list$spectra$intensity)
                nPeaks <- length(mz)
                cat(
                        "BEGIN IONS",
                        paste("Name:", list$name),
                        paste("RetentionIndex:", list$rti),
                        paste("Formula:", list$formula),
                        paste("IonMode:", list$ionmode),
                        paste("CHARGE:", list$charge),
                        paste("PrecursorMz:", list$prec),
                        paste("Collision_energy:", list$ce),
                        paste("Num Peaks:", nPeaks),
                        paste("Instrument_type:", list$instr),
                        paste("Spectrum_type:", list$msm),
                        paste(mz),
                        "END IONS",
                        file = zz,
                        sep = "\n"
                )
        }
        if (sep) {
                for (i in 1:floor(length(list) / sep)) {
                        zz <-
                                file(file.path(paste(
                                        name, i, ".msp",                                            sep = ""
                                )), "w")
                        idx <- c(1:sep) + sep * (i - 1)
                        sapply(list[idx], writemsp)
                        close(zz)
                }
                zz <-
                        file(file.path(paste(
                                name, ceiling(length(list) / sep), ".msp",                                            sep = ""
                        )), "w")
                idx <- sep * floor(length(list) / sep) + 1:length(list)
                sapply(list[idx], writemsp)
                close(zz)
                message(paste0("MSP files have been generated."))
        } else{
                zz <-
                        file(file.path(paste(name, ".msp",                                            sep = "")), "w")
                sapply(list, writemsp)
                close(zz)
                message(paste0("A data file ",
                               name,
                               ".MSP has been generated."))
        }
}

#' read in MSP file as list for ms/ms or ms(EI) annotation
#' @param file the path to your MSP file
#' @return list a list with MSP information for annotation
#' @export
getMSP <- function(file) {
  msp <- readLines(file, warn = FALSE)
  msp <- msp[msp != ""]

  ncomp <- grep('^BEGIN IONS', msp, ignore.case = TRUE)
  if (length(ncomp) == 0) {
    ncomp <- grep("^Name", msp, ignore.case = TRUE)
  }
  splitFactorTmp <- rep(seq_along(ncomp), diff(c(ncomp, length(msp) + 1)))
  li <- split(msp, f = splitFactorTmp)

  # Precompile regex patterns for speed
  patterns <- list(
    name = '^NAME: |^TITLE=',
    charge = '^CHARGE=',
    ionmode = '^ION MODE:|^MODE:|^IONMODE:|^Ion_mode:',
    prec = '^PRECURSORMZ: |^PRECURSOR M/Z: |^PRECURSOR MZ: |^PEPMASS: |^PrecursorMZ: |^PEPMASS=',
    formula = '^FORMULA: |^Formula: ',
    exactmass = '^ExactMass: ',
    inchikey = '^InChIKey: ',
    np = '^Num Peaks: ',
    ce = 'COLLISIONENERGY: |Collision_energy: ',
    rt = 'RETENTIONINDEX: |RTINSECONDS: |RTINSECONDS=|retention time\\s*=\\s*[^\\\"]+',
    column = 'column\\s*=\\s*[^\\\"]+',
    instr = 'Instrument_type: ',
    msm = 'Spectrum_type: '
  )
  process_single_entry <- function(entry_lines, patterns) {
    extracted_values <- character(length(patterns))
    names(extracted_values) <- names(patterns)
    for (nm in names(patterns)) {
      pattern_to_search <- patterns[[nm]]
      idx_matches <- grep(pattern_to_search,
                          entry_lines,
                          ignore.case = TRUE,
                          perl = TRUE)

      if (!length(idx_matches)) {
        next
      }

      line_content <- entry_lines[idx_matches[1]]
      val <- NA_character_

      if (nm == "rt") {
        rt_match_comment <- regexpr(
          'retention time\\s*=\\s*[^\\\"]+',
          line_content,
          ignore.case = TRUE,
          perl = TRUE
        )
        if (grepl(
          "^(RETENTIONINDEX:|RTINSECONDS:|RTINSECONDS=)",
          line_content,
          ignore.case = TRUE
        )) {
          temp_val <- gsub(
            "^(RETENTIONINDEX:|RTINSECONDS:|RTINSECONDS=)\\s*",
            "",
            line_content,
            ignore.case = TRUE
          )
          val <- temp_val
        } else if (rt_match_comment != -1) {
          matched_text_list <- regmatches(line_content, rt_match_comment)
          actual_match <- matched_text_list[[1]]
          temp_val <- gsub("^retention time\\s*=",
                           "",
                           actual_match,
                           ignore.case = TRUE)
          x <- sapply(strsplit(temp_val, '\\ '), function (x)
            x[2])
          v <- sapply(strsplit(temp_val, '\\ '), function (x)
            as.numeric(x[1]))
          if (!is.na(x)&(x == 'min' | x == 'minute')) {
            val <- v * 60
          } else if (!is.na(x)&(x == 's' | x == 'sec')) {
            val <- v
          } else{
            val <- NA
          }
        }
      } else if (nm == "column") {
        col_match_obj <- regexpr(pattern_to_search,
                                 line_content,
                                 ignore.case = TRUE,
                                 perl = TRUE)
        if (col_match_obj != -1) {
          matched_text_list <- regmatches(line_content, col_match_obj)
          if (length(matched_text_list) > 0 &&
              length(matched_text_list[[1]]) > 0) {
            actual_match <- matched_text_list[[1]]
            val <- sub('^column\\s*=\\s*',
                       '',
                       actual_match,
                       ignore.case = TRUE)
          }
        }
      } else {
        temp_val <- gsub(pattern_to_search, '', line_content, ignore.case = TRUE)
        if (nm == "prec" && !is.na(temp_val)) {
          val <- strsplit(trimws(temp_val), "[ \t]+")[[1]][1]
        } else {
          val <- temp_val
        }
      }
      if (!is.null(val) && length(val) > 0 && !is.na(val)) {
        extracted_values[nm] <- trimws(val)
      }
    }
    final_fields <- as.list(extracted_values)

    # Parse specific fields to numeric after initial character extraction
    final_fields$prec       <- suppressWarnings(as.numeric(final_fields$prec))
    final_fields$exactmass  <- suppressWarnings(as.numeric(final_fields$exactmass))
    final_fields$rt  <- suppressWarnings(as.numeric(final_fields$rt))
    np_val                  <- suppressWarnings(as.numeric(final_fields$np))

    # Get masses and intensities
    massIntIndx <- which(grepl('^[0-9]', entry_lines) &
                           !grepl(': ', entry_lines))

    process_peaks_flag <- (length(massIntIndx) > 0) &&
      ((!is.na(np_val) &&
          np_val > 0) ||
         is.na(np_val)) # Process if NumPeaks > 0 or if NumPeaks is unknown

    if (process_peaks_flag) {
      peak_lines <- entry_lines[massIntIndx]
      # Robustly split by space, tab, or semicolon, and handle potential annotations
      massesInts_str <- unlist(strsplit(peak_lines, '[ \t;]+'))
      massesInts <- suppressWarnings(as.numeric(massesInts_str))
      massesInts <- massesInts[!is.na(massesInts)] # Remove NAs from non-numeric parts

      if (length(massesInts) > 0 &&
          (length(massesInts) %% 2 == 0)) {
        # Ensure pairs and non-empty
        mz <- massesInts[seq(1, length(massesInts), by = 2)]
        intensity <- massesInts[seq(2, length(massesInts), by = 2)]

        if (length(intensity) > 0 &&
            any(intensity > 0, na.rm = TRUE) &&
            (max(intensity, na.rm = TRUE) > 0)) {
          intensity <- intensity / max(intensity, na.rm = TRUE) * 100
        } else if (length(intensity) > 0) {
          intensity <- rep(0, length(intensity))
        } else {
          mz <- numeric(0)
        }
        final_fields$spectra <- data.frame(mz = mz, intensity = intensity)
      } else {
        final_fields$spectra <- data.frame(mz = numeric(0), intensity = numeric(0))
      }
    } else {
      final_fields$spectra <- data.frame(mz = numeric(0), intensity = numeric(0))
    }
    return(final_fields)
  }
  li_processed <- BiocParallel::bplapply(
    li,
    FUN = process_single_entry,
    patterns = patterns,
    BPPARAM = BiocParallel::bpparam()
  )
  return(li_processed)
}

#' Get chemical formula for mass to charge ratio using the HORIZON algorithm
#'
#' Rapidly decomposes accurate mass-to-charge ratios into candidate chemical formulas
#' using the native HORIZON (Heavy-first Ordered Recursive Inference with Zero-loop
#' Optimal Navigation) engine. Supports chemical plausibility filtering via Double
#' Bond Equivalents (DBE), Nitrogen rule, and Kind & Fiehn Seven Golden Rules.
#'
#' The mass tolerance is combined, following the same convention as
#' \pkg{Rdisop}: \code{tolerance = window + ppm * 1e-6 * mz}. For a pure ppm
#' window (e.g. 5 ppm on a high-resolution instrument), set \code{window = 0}
#' and \code{ppm = 5}.
#'
#' The default element space is CHNOPSClFBr with generous element-count bounds,
#' covering both metabolites and environmental pollutants (halogenated
#' compounds, PFAS precursors). When \code{adduct} is supplied, the m/z values
#' are first converted to neutral monoisotopic masses
#' (\code{neutral = mz * |z| - adduct_delta * z}) and the returned
#' \code{exactmass} refers to the neutral molecule.
#'
#' @param mz a vector with mass to charge ratio
#' @param charge The charge value of the formula, default 0 for autodetect.
#'   Ignored when \code{adduct} is supplied.
#' @param adduct character, single ESI adduct name (e.g. \code{"[M+H]+"},
#'   \code{"[M-H]-"}, \code{"[M+Na]+"}, \code{"[M+HCOO]-"}) or a named numeric
#'   delta in Da with a name ending in "+" or "-"
#'   (e.g. \code{c("[M+MeOH]+" = 33.033491)}). Default NULL keeps the legacy
#'   radical-ion/neutral behaviour governed by \code{charge}. Built-in adducts:
#'   "[M]+", "[M]-", "[M-CH3]+", "[M+H]+", "[M+Na]+", "[M+NH4]+", "[M+K]+",
#'   "[M+H-H2O]+", "[M-H]-", "[M+Cl]-", "[M+HCOO]-", "[M+CH3COO]-".
#' @param window The absolute mass window in Dalton added on top of the ppm
#'   tolerance (default 0.001). Set 0 for a pure ppm window.
#' @param ppm The relative mass tolerance in ppm (default 2). Combined with
#'   \code{window} as \code{window + ppm * 1e-6 * mz}, matching Rdisop's
#'   \code{decomposeMass(ppm, mzabs)} convention.
#' @param elements Elements list to take into account. Default
#'   \code{list(C = c(1, 80), H = c(0, 160), N = c(0, 30), O = c(0, 40),
#'   P = c(0, 6), S = c(0, 6), F = c(0, 20), Cl = c(0, 12), Br = c(0, 8))}.
#' @param golden_rules logical, whether to filter by Fiehn Seven Golden Rules (default: TRUE)
#' @param detailed logical, if TRUE return a list of data.frames with formula, exact mass, error, DBE, H/C ratio, Senior rules, and validation details; if FALSE (default), return a list of character vectors of valid formulas
#' @param resolution numeric, mass spectrometer resolving power for isotope peak merging (default: 0)
#' @param nthreads integer, number of OpenMP parallel threads for batch processing (default: 1)
#' @param max_candidates integer, maximum number of candidate formulas kept per
#'   mass (closest mass match first); 0 keeps all candidates. Default 1000,
#'   matching Rdisop's historical \code{limit}; raise it (or set 0) for
#'   exhaustive searches, lower it for very large feature tables. The limit is
#'   applied separately to Valid and Invalid candidates so chemically
#'   plausible formulas are never crowded out by the Invalid majority.
#' @param isotope optional MS1 isotope pattern used to rank candidates:
#'   a list with elements \code{mz} and \code{intensity}, or a list of such
#'   lists (one per mass in \code{mz}). When supplied, candidates are scored
#'   by isotopic pattern cosine similarity (\code{\link{scoreIsotopes}})
#'   instead of mass error alone, which typically raises top-1 accuracy from
#'   ~20\% to ~80-90\% at 5 ppm.
#' @param top integer, number of best candidates to report per mass when
#'   ranking by isotope score; 0 (default) keeps the legacy output.
#' @param confidence logical, add an empirical confidence column when
#'   \code{top > 0}: the calibrated probability that the top-1 formula is
#'   correct, looked up from candidate count and isotope-score margin
#'   (calibrated on simulated Orbitrap-like data, 5 ppm, m/z 300-600; treat
#'   as a heuristic outside that domain). Default FALSE.
#' @param chem_prior logical, when \code{isotope} is supplied, apply a generic
#'   biological-metabolite heteroatom prior (C++ base \code{calc_candidate_score()}
#'   weights, R additive penalty
#'   \eqn{0.05 \min(n_{\mathrm{P}}, 4) + 0.04 \min(n_{\mathrm{F}}, 6) + 0.03 \max(0, n_{\mathrm{N}} - 6)},
#'   and >150-candidate pre-rank / missed-peak checks) to break monoisotopic and
#'   poly-nitrogen ties. Default \code{TRUE}; set \code{FALSE} to disable all
#'   heteroatom penalties and score using pure exact-mass Gaussian plus isotope
#'   similarity.
#' @return list of chemical formulas (or data.frames if detailed = TRUE);
#'   when \code{top > 0}, a data.frame with ranked candidates and optional
#'   confidence column instead.
#' @examples
#' # neutral exact mass, default CHNOPSClFBr space
#' getformula(180.0634, window = 0, ppm = 5)
#'
#' # ESI positive mode: caffeine [M+H]+ at m/z 195.0877
#' getformula(195.0877, adduct = "[M+H]+", window = 0, ppm = 5)
#'
#' # top-1 with isotope-pattern ranking and confidence
#' \dontrun{
#' iso <- list(mz = c(195.0877, 196.0910, 197.0943),
#'             intensity = c(100, 10.8, 1.2))
#' getformula(195.0877, adduct = "[M+H]+", window = 0, ppm = 5,
#'            isotope = iso, top = 1, confidence = TRUE)
#' }
#' @export
getformula <-
        function(mz,
                 charge = 0,
                 adduct = NULL,
                 window = 0.001,
                 ppm = 2,
                 elements = list(
                         C = c(1, 80),
                         H = c(0, 160),
                         N = c(0, 30),
                         O = c(0, 40),
                         P = c(0, 6),
                         S = c(0, 6),
                         F = c(0, 20),
                         Cl = c(0, 12),
                         Br = c(0, 8)
                 ),
                 golden_rules = TRUE,
                 detailed = FALSE,
                 resolution = 0,
                 nthreads = 1,
                 max_candidates = 1000,
                 isotope = NULL,
                 top = 0,
                 confidence = FALSE,
                 chem_prior = TRUE) {
                if (length(mz) == 0) return(list())
                z <- as.integer(charge)
                qmz <- as.numeric(mz)
                if (!is.null(adduct)) {
                        ad <- .resolve_adducts(adduct)
                        if (nrow(ad) > 1) {
                                stop("getformula supports a single adduct; ",
                                     "got: ", paste(ad$label, collapse = ", "),
                                     call. = FALSE)
                        }
                        zc <- as.integer(ad$charge)
                        # .ADDUCTS deltas follow "ion m/z = neutral + delta"
                        # (signed, singly charged): neutral = mz*|z| - delta
                        qmz <- mz * abs(zc) - ad$delta
                        z <- 0L
                }
                nm <- length(qmz)
                iso_list <- .normalize_isotope_input(isotope, nm)

                minelement <-
                        vapply(elements, function(x)
                                x[1], 1)
                maxelement <-
                        vapply(elements, function(x)
                                x[2], 1)

                el_count <- function(cf, sym) {
                        if (length(cf) == 0) return(integer(0))
                        pat <- paste0(sym, "([0-9]+)?(?=[A-Z]|$)")
                        r <- regexpr(pat, cf, perl = TRUE)
                        out <- integer(length(cf))
                        hit <- r > 0
                        if (any(hit)) {
                                m <- regmatches(cf, r)
                                sub_m <- sub(paste0("^", sym), "", m)
                                out[hit] <- ifelse(sub_m == "", 1L, as.integer(sub_m))
                        }
                        out
                }

                adjust_chem_prior <- function(cf, sc) {
                        if (length(cf) == 0) return(sc)
                        pc <- el_count(cf, "P")
                        fc <- el_count(cf, "F")
                        nc <- el_count(cf, "N")
                        sc - 0.05 * pmin(pc, 4L) - 0.04 * pmin(fc, 6L) - 0.03 * pmax(0L, nc - 6L)
                }

                pure_mass_score <- function(em, target) {
                        if (length(em) == 0) return(numeric(0))
                        tol_mz <- window + ppm * 1e-6 * abs(target)
                        sig <- max(tol_mz * 0.5, 1e-6)
                        exp(-0.5 * ((em - target) / sig)^2)
                }

                run_decomp <- function(qmz_sub, min_el, max_el, lim = max_candidates) {
                        el_keep <- names(max_el)[max_el > 0 | min_el > 0]
                        el_str <- paste(el_keep, sep = "", collapse = "")
                        min_str <- paste(paste0(el_keep, min_el[el_keep]),
                                         sep = "", collapse = "")
                        max_str <- paste(paste0(el_keep, max_el[el_keep]),
                                         sep = "", collapse = "")
                        .decomposeMass(
                                qmz_sub,
                                mzabs = window,
                                ppm = ppm,
                                z = z,
                                elements = el_str,
                                minElements = min_str,
                                maxElements = max_str,
                                maxisotopes = 0,
                                golden_rules = golden_rules,
                                resolution = resolution,
                                nthreads = nthreads,
                                limit = lim
                        )
                }

                # When MS1 isotope patterns are supplied, bound carbon count from
                # M+1 / M0 and max Cl/Br per feature from M+2 / M0 before DFS.
                if (!is.null(iso_list) && any(c("C", "Cl", "Br") %in% names(maxelement))) {
                        has_c <- "C" %in% names(maxelement) && maxelement[["C"]] > 0
                        has_cl <- "Cl" %in% names(maxelement)
                        has_br <- "Br" %in% names(maxelement)
                        c_min_def <- if ("C" %in% names(minelement)) minelement[["C"]] else 0
                        c_max_def <- if ("C" %in% names(maxelement)) maxelement[["C"]] else 0
                        cl_def <- if (has_cl) maxelement[["Cl"]] else 0
                        br_def <- if (has_br) maxelement[["Br"]] else 0
                        c_min <- rep(c_min_def, nm)
                        c_max <- rep(c_max_def, nm)
                        cl_cap <- rep(cl_def, nm)
                        br_cap <- rep(br_def, nm)
                        for (i in seq_len(nm)) {
                                ii <- iso_list[[i]]
                                if (is.null(ii) || length(ii$mz) == 0) next
                                shift_i <- mz[i] - qmz[i]
                                m0 <- if (abs(shift_i) > 1e-4 &&
                                          min(abs(ii$mz - mz[i])) < min(abs(ii$mz - qmz[i]))) {
                                        mz[i]
                                } else {
                                        qmz[i]
                                }
                                idx0 <- which(abs(ii$mz - m0) <= 0.05)
                                if (length(idx0) > 0 && max(ii$intensity[idx0]) > 0) {
                                        i0 <- max(ii$intensity[idx0])
                                        if (has_c) {
                                                idx1 <- which(ii$mz >= m0 + 0.98 & ii$mz <= m0 + 1.02)
                                                r_m1 <- if (length(idx1) > 0) max(ii$intensity[idx1]) / i0 else 0
                                                if (r_m1 > 0.01 && r_m1 <= (qmz[i] / 12.0) * 0.016) {
                                                        est_c <- r_m1 / 0.010816
                                                        c_lo <- max(c_min_def, floor(est_c * 0.65 - 4))
                                                        c_hi <- min(c_max_def, ceiling(est_c * 1.35 + 5))
                                                        if (c_lo <= c_hi) {
                                                                c_min[i] <- c_lo
                                                                c_max[i] <- c_hi
                                                        }
                                                }
                                        }
                                        idx2 <- which(ii$mz >= m0 + 1.98 & ii$mz <= m0 + 2.02)
                                        r_m2 <- if (length(idx2) > 0) max(ii$intensity[idx2]) / i0 else 0
                                        if (has_cl) {
                                                cl_cap[i] <- max(minelement[["Cl"]],
                                                                 min(cl_def, floor(r_m2 / 0.20)))
                                        }
                                        if (has_br) {
                                                br_cap[i] <- max(minelement[["Br"]],
                                                                 min(br_def, floor(r_m2 / 0.65)))
                                        }
                                }
                        }
                        decomp_lim <- if (max_candidates > 0 && max_candidates < 5000L) 5000L else max_candidates
                        grp_key <- paste(c_min, c_max, cl_cap, br_cap, sep = "_")
                        ustate <- unique(grp_key)
                        if (length(ustate) == 1) {
                                min_el <- minelement
                                max_el <- maxelement
                                if ("C" %in% names(max_el)) {
                                        min_el[["C"]] <- c_min[1]
                                        max_el[["C"]] <- c_max[1]
                                }
                                if (has_cl) max_el[["Cl"]] <- cl_cap[1]
                                if (has_br) max_el[["Br"]] <- br_cap[1]
                                decomp_res <- run_decomp(qmz, min_el, max_el, lim = decomp_lim)
                        } else {
                                decomp_res <- vector("list", nm)
                                for (g in ustate) {
                                        idx_g <- which(grp_key == g)
                                        min_el <- minelement
                                        max_el <- maxelement
                                        if ("C" %in% names(max_el)) {
                                                min_el[["C"]] <- c_min[idx_g[1]]
                                                max_el[["C"]] <- c_max[idx_g[1]]
                                        }
                                        if (has_cl) max_el[["Cl"]] <- cl_cap[idx_g[1]]
                                        if (has_br) max_el[["Br"]] <- br_cap[idx_g[1]]
                                        sub_res <- run_decomp(qmz[idx_g], min_el, max_el, lim = decomp_lim)
                                        if (length(idx_g) == 1) {
                                                decomp_res[[idx_g]] <- sub_res
                                        } else {
                                                decomp_res[idx_g] <- sub_res
                                        }
                                }
                        }
                } else {
                        decomp_res <- run_decomp(qmz, minelement, maxelement, lim = max_candidates)
                }

                score_iso_candidates <- function(cf, ii, orig_mz, neut_mz, pre_scores = NULL, use_chem_prior = TRUE) {
                        if (length(cf) == 0 || is.null(ii) || length(ii$mz) == 0) {
                                return(rep(NA_real_, length(cf)))
                        }
                        out_sim <- rep(0.0, length(cf))
                        ion_shift <- orig_mz - neut_mz
                        use_ion_scale <- abs(ion_shift) > 1e-4 &&
                                min(abs(ii$mz - orig_mz)) < min(abs(ii$mz - neut_mz))
                        m0 <- if (use_ion_scale) orig_mz else neut_mz
                        idx0_obs <- which(abs(ii$mz - m0) <= 0.05)
                        idx1_obs <- which(ii$mz >= m0 + 0.98 & ii$mz <= m0 + 1.02)
                        r_m1_obs <- if (length(idx0_obs) > 0 && length(idx1_obs) > 0 &&
                                        max(ii$intensity[idx0_obs]) > 0) {
                                max(ii$intensity[idx1_obs]) / max(ii$intensity[idx0_obs])
                        } else {
                                NA_real_
                        }

                        c_vec <- el_count(cf, "C")
                        c_vec[c_vec <= 0L] <- 1L
                        has_f_vec <- grepl("F", cf)
                        has_p_vec <- grepl("P", cf)
                        s_cnt_vec <- el_count(cf, "S")

                        if (length(cf) > 150) {
                                c_sim <- if (!is.na(r_m1_obs) && r_m1_obs > 0) {
                                        exp(-0.5 * ((c_vec * 0.010816 - r_m1_obs) / max(0.03, 0.15 * r_m1_obs))^2)
                                } else {
                                        rep(1.0, length(cf))
                                }
                                f_pen <- if (isTRUE(use_chem_prior)) {
                                        ifelse(has_f_vec, 0.65, 1.0) * ifelse(has_p_vec, 0.75, 1.0)
                                } else {
                                        1.0
                                }
                                base_pre <- if (!is.null(pre_scores)) pre_scores else rep(1.0, length(cf))
                                rank_sc <- base_pre * (0.4 + 0.6 * c_sim) * f_pen
                                eval_idx <- order(-rank_sc)[seq_len(150)]
                        } else {
                                eval_idx <- seq_along(cf)
                        }

                        max_obs_mz <- max(ii$mz)
                        scored_sub <- vapply(eval_idx, function(j) {
                                f <- cf[j]
                                nc_j <- c_vec[j]
                                s_cnt <- s_cnt_vec[j]
                                has_fp <- isTRUE(use_chem_prior) && (has_f_vec[j] || has_p_vec[j])
                                p <- .getMolecule(f, z = z, maxisotopes = 12,
                                                  resolution = resolution)$isotopes[[1]]
                                theo_mz <- if (use_ion_scale) p[1, ] + ion_shift else p[1, ]
                                cos_raw <- scoreIsotopes(ii$mz, ii$intensity,
                                                         theo_mz, p[2, ],
                                                         tolerance = 0.02)$cosine
                                # M0 dominates raw cosine (~0.995 even for 50% M+1 error);
                                # blend with M+k/M0 relative ratio accuracy when M0 is matched
                                idx0 <- which(abs(ii$mz - theo_mz[1]) <= 0.02)
                                if (length(idx0) > 0 && max(ii$intensity[idx0]) > 0 &&
                                    ncol(p) >= 2 && p[2, 1] > 0) {
                                        o0 <- max(ii$intensity[idx0])
                                        t0 <- p[2, 1]
                                        k_max <- min(ncol(p), 5L)
                                        z_sq <- 0
                                        n_k <- 0L
                                        for (k in 2:k_max) {
                                                tk <- p[2, k] / t0
                                                idxk <- which(abs(ii$mz - theo_mz[k]) <= 0.02)
                                                if (length(idxk) > 0) {
                                                        ok <- max(ii$intensity[idxk]) / o0
                                                        if (k == 3L && s_cnt == 1L && !has_fp) {
                                                                dmk <- ii$mz[idxk[which.max(ii$intensity[idxk])]] - theo_mz[1]
                                                                tk_c2 <- (nc_j * (nc_j - 1) / 2) * (0.010816^2)
                                                                if (dmk > 2.0020 && abs(ok - tk_c2) < abs(ok - tk)) {
                                                                        tk <- tk_c2
                                                                }
                                                        }
                                                        sig <- max(0.05 * tk, 0.015)
                                                        z_sq <- z_sq + ((ok - tk) / sig)^2
                                                        n_k <- n_k + 1L
                                                } else if (tk >= 0.05 && (has_fp || s_cnt >= 2L || max_obs_mz >= theo_mz[k] - 0.5)) {
                                                        # Missing a major predicted peak (e.g. Cl/Br M+2)
                                                        sig <- max(0.05 * tk, 0.015)
                                                        z_sq <- z_sq + (tk / sig)^2
                                                        n_k <- n_k + 1L
                                                }
                                        }
                                        if (n_k > 0L) {
                                                ratio_sim <- exp(-0.5 * z_sq / n_k)
                                                return(0.85 * cos_raw + 0.15 * ratio_sim)
                                        }
                                }
                                cos_raw
                        }, numeric(1))
                        out_sim[eval_idx] <- scored_sub
                        out_sim
                }

                format_df <- function(res, target, orig_mz, ii = NULL) {
                        if (length(res$formula) == 0) {
                                return(data.frame(
                                        formula = character(0),
                                        exactmass = numeric(0),
                                        error_ppm = numeric(0),
                                        score = numeric(0),
                                        dbe = numeric(0),
                                        hc_ratio = numeric(0),
                                        senior_rules = logical(0),
                                        valid = character(0),
                                        stringsAsFactors = FALSE
                                ))
                        }
                        err_ppm <- round((res$exactmass - target) / target * 1e6, 2)
                        sc <- round(res$score, 4)
                        df <- data.frame(
                                formula = res$formula,
                                exactmass = res$exactmass,
                                error_ppm = err_ppm,
                                score = sc,
                                dbe = res$DBE,
                                hc_ratio = round(res$hc_ratio, 3),
                                senior_rules = res$senior_rules,
                                valid = res$valid,
                                stringsAsFactors = FALSE
                        )
                        if (!is.null(ii) && length(ii$mz) > 0) {
                                df$isotope_cosine <- NA_real_
                                vf <- df$valid == "Valid"
                                if (any(vf)) {
                                        sc_adj <- if (isTRUE(chem_prior)) {
                                                adjust_chem_prior(df$formula[vf], res$score[vf])
                                        } else {
                                                pure_mass_score(df$exactmass[vf], target)
                                        }
                                        iso_c <- score_iso_candidates(df$formula[vf], ii, orig_mz, target,
                                                                      pre_scores = sc_adj,
                                                                      use_chem_prior = isTRUE(chem_prior))
                                        df$isotope_cosine[vf] <- round(iso_c, 4)
                                        df$score[vf] <- round(0.75 * iso_c + 0.25 * sc_adj, 4)
                                }
                                df <- df[order(df$valid != "Valid",
                                               -df$score,
                                               -round(ifelse(is.na(df$isotope_cosine), -1, df$isotope_cosine), 4)), , drop = FALSE]
                                rownames(df) <- NULL
                        } else if (!isTRUE(chem_prior)) {
                                df$score <- round(pure_mass_score(df$exactmass, target), 4)
                        }
                        df
                }

                if (top > 0) {
                        out <- vector("list", nm)
                        for (i in seq_len(nm)) {
                                res <- if (nm == 1) decomp_res else decomp_res[[i]]
                                vf <- res$valid == "Valid"
                                cf <- res$formula[vf]
                                em <- res$exactmass[vf]
                                sc <- res$score[vf]
                                row <- data.frame(
                                        index = rep(i, length(cf)), formula = cf,
                                        exactmass = em,
                                        error_ppm = round((em - qmz[i]) / qmz[i] * 1e6, 2),
                                        isotope_cosine = rep(NA_real_, length(cf)),
                                        score = round(sc, 4),
                                        stringsAsFactors = FALSE
                                )
                                marg1 <- 0
                                ii_cur <- if (!is.null(iso_list)) iso_list[[i]] else NULL
                                if (!is.null(ii_cur) && length(ii_cur$mz) > 0 && nrow(row) > 0) {
                                        sc_adj <- if (isTRUE(chem_prior)) {
                                                adjust_chem_prior(cf, sc)
                                        } else {
                                                pure_mass_score(em, qmz[i])
                                        }
                                        row$isotope_cosine <- score_iso_candidates(cf, ii_cur, mz[i], qmz[i],
                                                                                   pre_scores = sc_adj,
                                                                                   use_chem_prior = isTRUE(chem_prior))
                                        row$score <- round(0.75 * row$isotope_cosine + 0.25 * sc_adj, 4)
                                        row <- row[order(-row$score, -round(row$isotope_cosine, 4)), , drop = FALSE]
                                        if (nrow(row) > 1) {
                                                marg1 <- row$isotope_cosine[1] - row$isotope_cosine[2]
                                        } else if (nrow(row) == 1) {
                                                marg1 <- Inf
                                        }
                                } else {
                                        if (!isTRUE(chem_prior) && nrow(row) > 0) {
                                                row$score <- round(pure_mass_score(em, qmz[i]), 4)
                                        }
                                        if (nrow(row) > 1) {
                                                row <- row[order(-row$score), , drop = FALSE]
                                        }
                                }
                                nc <- length(cf)
                                if (nrow(row) > top) row <- row[seq_len(top), , drop = FALSE]
                                if (confidence) {
                                        row$confidence <- rep(NA_real_, nrow(row))
                                        if (nc >= 1) {
                                                row$confidence[1] <- .top1_confidence(
                                                        nc, marg1,
                                                        has_isotope = !is.null(ii_cur) && length(ii_cur$mz) > 0
                                                )
                                        }
                                }
                                rownames(row) <- NULL
                                out[[i]] <- row
                        }
                        return(if (nm == 1) out[[1]] else out)
                }

                if (detailed) {
                        if (nm == 1) {
                                list(format_df(decomp_res, qmz[1], mz[1],
                                               if (!is.null(iso_list)) iso_list[[1]] else NULL))
                        } else {
                                lapply(seq_len(nm), function(i) {
                                        format_df(decomp_res[[i]], qmz[[i]], mz[[i]],
                                                  if (!is.null(iso_list)) iso_list[[i]] else NULL)
                                })
                        }
                } else {
                        rank_valid <- function(mfSet, i) {
                                vf <- mfSet$valid == "Valid"
                                cf <- mfSet$formula[vf]
                                if (length(cf) <= 1 || is.null(iso_list) || length(iso_list[[i]]$mz) == 0) return(cf)
                                sc_adj <- if (isTRUE(chem_prior)) {
                                        adjust_chem_prior(cf, mfSet$score[vf])
                                } else {
                                        pure_mass_score(mfSet$exactmass[vf], qmz[i])
                                }
                                iso_c <- score_iso_candidates(cf, iso_list[[i]], mz[i], qmz[i],
                                                              pre_scores = sc_adj,
                                                              use_chem_prior = isTRUE(chem_prior))
                                sc <- round(0.75 * iso_c + 0.25 * sc_adj, 4)
                                cf[order(-sc, -round(iso_c, 4))]
                        }
                        if (nm == 1) {
                                list(rank_valid(decomp_res, 1L))
                        } else {
                                lapply(seq_len(nm), function(i) {
                                        rank_valid(decomp_res[[i]], i)
                                })
                        }
                }
        }

#' Parse a chemical formula string into a named integer vector of element counts
#' @noRd
.formula_to_count_vec <- function(formula) {
        if (is.na(formula) || !nzchar(formula)) return(integer(0))
        df <- .parse_formula(formula)
        if (nrow(df) == 0L) return(integer(0))
        if (anyDuplicated(df$element)) {
                v <- tapply(df$count, df$element, sum)
                out <- as.integer(v)
                names(out) <- names(v)
                return(out)
        }
        v <- as.integer(df$count)
        names(v) <- df$element
        v
}

#' Compute sample SD of log(x_c / x_p) over co-detected positive entries
#' @noRd
.calc_log_ratio_sd <- function(xp, xc) {
        both <- is.finite(xp) & is.finite(xc) & (xp > 0) & (xc > 0)
        if (sum(both) < 3L) return(list(ok = FALSE, sd = 2.0))
        list(ok = TRUE, sd = stats::sd(log(xc[both] / xp[both])))
}

#' Precompute unit-normalized sample rows for fast Pearson correlation
#' @noRd
.prep_unit_rows <- function(mat) {
        n <- nrow(mat)
        nc <- ncol(mat)
        row_finite <- apply(mat, 1L, function(r) all(is.finite(r)))
        row_zero_var <- rep(TRUE, n)
        mat_u <- matrix(0, nrow = n, ncol = nc)
        fin_idx <- which(row_finite)
        if (length(fin_idx) > 0L) {
                sub <- mat[fin_idx, , drop = FALSE]
                mc <- sub - rowMeans(sub)
                ss <- rowSums(mc * mc)
                nz <- ss > 1e-18
                row_zero_var[fin_idx[nz]] <- FALSE
                if (any(nz)) {
                        mat_u[fin_idx[nz], ] <- mc[nz, , drop = FALSE] / sqrt(ss[nz])
                }
        }
        list(mat_u = mat_u, row_finite = row_finite, row_zero_var = row_zero_var)
}

#' Stage 3A: Co-eluting adduct, salt-cluster, and dimer orientation for cleanmzrt
#' @noRd
.cleanmzrt_adducts <- function(mz, rt, mat, prep, mean_int, total_ncand,
                               parent_id, is_neg, ppm, window, deltart,
                               cor_cutoff, cor_eisa, sigma_rt,
                               mu_lsd_true, sd_lsd_true, has_iso_cal = FALSE) {
        n <- length(mz)
        adduct_parent_id <- rep(NA_integer_, n)
        n_adducts_vec <- integer(n)
        kinship_note <- rep("", n)

        ad_act <- which(is.na(parent_id))
        n_ad <- length(ad_act)
        if (n_ad < 2L) {
                return(list(adduct_parent_id = adduct_parent_id,
                            n_adducts = n_adducts_vec,
                            kinship_note = kinship_note))
        }

        ord_rt <- order(rt[ad_act])
        ao <- ad_act[ord_rt]
        r_o <- rt[ao]
        m_o <- mz[ao]
        n_samp <- ncol(mat)

        ad_rt_max <- if (has_iso_cal) {
                min(deltart, max(1.0, min(2.5, 4.0 * sigma_rt)))
        } else {
                min(deltart, 2.0)
        }
        ad_cor_min <- if (n_samp <= 5L) {
                max(cor_cutoff, cor_eisa)
        } else if (cor_cutoff > 0) {
                min(cor_cutoff, cor_eisa)
        } else {
                cor_eisa
        }
        lsd_max_small <- max(0.50, mu_lsd_true + 2.5 * sd_lsd_true)

        chunks <- list()
        p_hi <- 1L
        for (a in seq_len(n_ad)) {
                ra <- r_o[a]
                while (p_hi <= n_ad && r_o[p_hi] <= ra + ad_rt_max) p_hi <- p_hi + 1L
                if (a + 1L >= p_hi) next
                jb <- (a + 1L):(p_hi - 1L)
                dm_ab <- abs(m_o[jb] - m_o[a])
                keep_dm <- dm_ab > 15.0
                if (!any(keep_dm)) next
                jb <- jb[keep_dm]

                ia <- ao[a]
                ib <- ao[jb]
                cors <- numeric(length(ib))
                if (prep$row_finite[ia]) {
                        fin_b <- prep$row_finite[ib]
                        if (any(fin_b)) {
                                if (prep$row_zero_var[ia]) {
                                        cors[fin_b] <- 0
                                } else {
                                        nz_b <- fin_b & !prep$row_zero_var[ib]
                                        if (any(nz_b)) {
                                                cors[nz_b] <- as.numeric(
                                                        prep$mat_u[ib[nz_b], , drop = FALSE] %*% prep$mat_u[ia, ]
                                                )
                                        }
                                }
                        }
                        if (any(!fin_b)) {
                                for (idx_f in which(!fin_b)) {
                                        r_v <- suppressWarnings(stats::cor(mat[ia, ], mat[ib[idx_f], ],
                                                                           use = "pairwise.complete.obs"))
                                        cors[idx_f] <- if (is.na(r_v)) 0 else r_v
                                }
                        }
                } else {
                        for (idx_f in seq_along(ib)) {
                                r_v <- suppressWarnings(stats::cor(mat[ia, ], mat[ib[idx_f], ],
                                                                   use = "pairwise.complete.obs"))
                                cors[idx_f] <- if (is.na(r_v)) 0 else r_v
                        }
                }

                ok_r <- which(is.finite(cors) & cors >= ad_cor_min)
                if (length(ok_r) == 0L) next
                ib <- ib[ok_r]
                cors <- cors[ok_r]

                heavier_a <- mz[ia] > mz[ib]
                light <- ifelse(heavier_a, ib, ia)
                heavy <- ifelse(heavier_a, ia, ib)
                valid_base <- total_ncand[light] > 0L
                if (!any(valid_base)) next
                light <- light[valid_base]
                heavy <- heavy[valid_base]
                cors <- cors[valid_base]
                ml <- mz[light]
                mh <- mz[heavy]
                dm <- mh - ml
                tol_ad <- window + pmax(sqrt(2.0) * ppm * 1e-6 * mh, 0.003)

                lbls <- character(length(dm))
                if (!is_neg) {
                        lbls[abs(dm - 21.981945) <= tol_ad] <- "[M+Na]+"
                        m_k <- lbls == "" & abs(dm - 37.955882) <= tol_ad
                        lbls[m_k] <- "[M+K]+"
                        m_acn <- lbls == "" & abs(dm - 41.026549) <= tol_ad &
                                (mean_int[light] > mean_int[heavy])
                        lbls[m_acn] <- "[M+ACN+H]+"
                        m_nh4 <- lbls == "" & abs(dm - 17.026549) <= tol_ad &
                                (mean_int[light] > 1.5 * mean_int[heavy])
                        lbls[m_nh4] <- "[M+NH4]+"
                        m_d1 <- lbls == "" & abs(mh - (2.0 * ml - 1.007276)) <= 2.0 * tol_ad
                        lbls[m_d1] <- "[2M+H]+"
                        m_d2 <- lbls == "" & abs(mh - (2.0 * ml + 20.974669)) <= 2.0 * tol_ad
                        lbls[m_d2] <- "[2M+Na]+"
                } else {
                        lbls[abs(dm - 21.981945) <= tol_ad] <- "[M+Na-2H]-"
                        m_cl <- lbls == "" & abs(dm - 35.976678) <= tol_ad
                        lbls[m_cl] <- "[M+Cl]-"
                        m_k <- lbls == "" & abs(dm - 37.955882) <= tol_ad
                        lbls[m_k] <- "[M+K-2H]-"
                        m_fa <- lbls == "" & abs(dm - 46.005479) <= tol_ad
                        lbls[m_fa] <- "[M+HCOO]-"
                        m_ac <- lbls == "" & abs(dm - 60.021129) <= tol_ad
                        lbls[m_ac] <- "[M+CH3COO]-"
                        m_no3 <- lbls == "" & abs(dm - 62.995643) <= tol_ad
                        lbls[m_no3] <- "[M+NO3]-"
                        m_fna <- lbls == "" & abs(dm - 67.987424) <= tol_ad
                        lbls[m_fna] <- "[M+HCOONa-H]-"
                        m_d1 <- lbls == "" & abs(mh - (2.0 * ml + 1.007276)) <= 2.0 * tol_ad
                        lbls[m_d1] <- "[2M-H]-"
                        m_d2 <- lbls == "" & abs(mh - (2.0 * ml + 47.012755)) <= 2.0 * tol_ad
                        lbls[m_d2] <- "[2M+HCOO]-"
                }

                hit <- which(nzchar(lbls))
                if (length(hit) == 0L) next

                if (n_samp <= 5L) {
                        keep_lsd <- vapply(hit, function(kk) {
                                res_lsd <- .calc_log_ratio_sd(mat[light[kk], ], mat[heavy[kk], ])
                                res_lsd$ok && res_lsd$sd <= lsd_max_small
                        }, logical(1))
                        hit <- hit[keep_lsd]
                        if (length(hit) == 0L) next
                }

                drt_h <- abs(rt[heavy[hit]] - rt[light[hit]])
                sc_h <- cors[hit] - drt_h / max(sigma_rt, 0.5)
                chunks[[length(chunks) + 1L]] <- data.frame(
                        light = light[hit],
                        heavy = heavy[hit],
                        score = sc_h,
                        label = lbls[hit],
                        stringsAsFactors = FALSE
                )
        }

        if (length(chunks) > 0L) {
                ad_df <- do.call(rbind, chunks)
                ord_h <- order(mz[ad_df$heavy], ad_df$heavy, -ad_df$score)
                ad_df <- ad_df[ord_h, , drop = FALSE]
                for (h_idx in unique(ad_df$heavy)) {
                        sub_h <- ad_df[ad_df$heavy == h_idx, , drop = FALSE]
                        valid_l <- is.na(adduct_parent_id[sub_h$light])
                        if (!any(valid_l)) next
                        pick <- sub_h[which(valid_l)[1L], ]
                        adduct_parent_id[h_idx] <- pick$light
                        kinship_note[h_idx] <- pick$label
                        n_adducts_vec[pick$light] <- n_adducts_vec[pick$light] + 1L
                }
        }

        list(adduct_parent_id = adduct_parent_id,
             n_adducts = n_adducts_vec,
             kinship_note = kinship_note)
}

#' Stage 3B: Probabilistic DAG-EM EISA with local null-density probe & Target-Decoy FDR
#' @noRd
.cleanmzrt_eisa_em <- function(mz, rt, mat, prep, best_formula, total_ncand,
                               n_iso_vec, parent_id, adduct_parent_id,
                               ppm, window, deltart, cor_eisa, eisa_fdr,
                               golden_rules, sigma_rt, nthreads) {
        n <- length(mz)
        eisa_parent_id <- rep(NA_integer_, n)
        n_eisa_vec <- integer(n)
        p_eisa_vec <- rep(NA_real_, n)
        eisa_qvalue_vec <- rep(NA_real_, n)
        kinship_note <- rep("", n)

        eisa_act <- which(is.na(parent_id) & is.na(adduct_parent_id) &
                                  !is.na(best_formula) & nzchar(best_formula))
        n_act <- length(eisa_act)
        if (n_act < 2L) {
                if (n_act == 1L) p_eisa_vec[eisa_act] <- 0.0
                return(list(eisa_parent_id = eisa_parent_id, n_eisa = n_eisa_vec,
                            p_eisa = p_eisa_vec, eisa_qvalue = eisa_qvalue_vec,
                            kinship_note = kinship_note))
        }

        ord_rt <- order(rt[eisa_act])
        ao <- eisa_act[ord_rt]
        r_o <- rt[ao]
        m_o <- mz[ao]
        rt_span <- r_o[n_act] - r_o[1L]
        n_samp <- ncol(mat)

        valid_shifts <- numeric(0)
        if (n_act >= 50L && rt_span >= 150.0) {
                cand_shifts <- c(60.0, 90.0, 120.0)
                valid_shifts <- cand_shifts[(cand_shifts + deltart) < 0.7 * rt_span]
        }
        n_wins <- length(valid_shifts)

        collect_window_edges <- function(shift, win_id) {
                rt_lo <- shift
                rt_hi <- shift + deltart
                p_lo <- 1L
                p_hi <- 1L
                chunks <- list()
                for (a in seq_len(n_act)) {
                        ra <- r_o[a]
                        while (p_lo <= n_act && r_o[p_lo] < ra + rt_lo) p_lo <- p_lo + 1L
                        while (p_hi <= n_act && r_o[p_hi] <= ra + rt_hi) p_hi <- p_hi + 1L
                        if (p_lo >= p_hi) next
                        start_b <- max(p_lo, a + 1L)
                        if (start_b >= p_hi) next
                        jb <- start_b:(p_hi - 1L)
                        dm_ab <- abs(m_o[jb] - m_o[a])
                        keep_dm <- dm_ab > 14.0
                        if (!any(keep_dm)) next
                        jb <- jb[keep_dm]

                        ia <- ao[a]
                        ib <- ao[jb]
                        cors <- numeric(length(ib))
                        if (prep$row_finite[ia]) {
                                fin_b <- prep$row_finite[ib]
                                if (any(fin_b)) {
                                        if (prep$row_zero_var[ia]) {
                                                cors[fin_b] <- 0
                                        } else {
                                                nz_b <- fin_b & !prep$row_zero_var[ib]
                                                if (any(nz_b)) {
                                                        cors[nz_b] <- as.numeric(
                                                                prep$mat_u[ib[nz_b], , drop = FALSE] %*% prep$mat_u[ia, ]
                                                        )
                                                }
                                        }
                                }
                                if (any(!fin_b)) {
                                        for (idx_f in which(!fin_b)) {
                                                r_v <- suppressWarnings(stats::cor(mat[ia, ], mat[ib[idx_f], ],
                                                                                   use = "pairwise.complete.obs"))
                                                cors[idx_f] <- if (is.na(r_v)) 0 else r_v
                                        }
                                }
                        } else {
                                for (idx_f in seq_along(ib)) {
                                        r_v <- suppressWarnings(stats::cor(mat[ia, ], mat[ib[idx_f], ],
                                                                           use = "pairwise.complete.obs"))
                                        cors[idx_f] <- if (is.na(r_v)) 0 else r_v
                                }
                        }

                        ok_r <- which(is.finite(cors) & cors >= cor_eisa)
                        if (length(ok_r) == 0L) next
                        ib <- ib[ok_r]
                        cors <- cors[ok_r]
                        heavier_a <- mz[ia] > mz[ib]
                        par_idx <- ifelse(heavier_a, ia, ib)
                        chd_idx <- ifelse(heavier_a, ib, ia)
                        d_eff <- pmax(0.0, pmin(deltart, abs(rt[par_idx] - rt[chd_idx]) - shift))
                        chunks[[length(chunks) + 1L]] <- data.frame(
                                p = par_idx,
                                c = chd_idx,
                                win_id = rep(as.integer(win_id), length(par_idx)),
                                r = cors,
                                drt_eff = d_eff,
                                dm = mz[par_idx] - mz[chd_idx],
                                stringsAsFactors = FALSE
                        )
                }
                if (length(chunks) == 0L) return(NULL)
                do.call(rbind, chunks)
        }

        edge_list <- list(collect_window_edges(0.0, 0L))
        if (n_wins > 0L) {
                for (w in seq_len(n_wins)) {
                        edge_list[[length(edge_list) + 1L]] <- collect_window_edges(valid_shifts[w], w)
                }
        }
        edge_list <- edge_list[!vapply(edge_list, is.null, logical(1))]
        if (length(edge_list) == 0L) {
                p_eisa_vec[eisa_act] <- 0.0
                return(list(eisa_parent_id = eisa_parent_id, n_eisa = n_eisa_vec,
                            p_eisa = p_eisa_vec, eisa_qvalue = eisa_qvalue_vec,
                            kinship_note = kinship_note))
        }

        edges <- do.call(rbind, edge_list)
        ne_tot <- nrow(edges)
        fwd_pass <- logical(ne_tot)
        null_dens <- rep(1.0, ne_tot)
        bidir_pen <- rep(0.0, ne_tot)
        log_sd <- rep(2.0, ne_tot)

        parsed_f <- vector("list", n)
        for (idx_a in eisa_act) {
                parsed_f[[idx_a]] <- .formula_to_count_vec(best_formula[idx_a])
        }

        probe_shifts <- c(-0.23, -0.11, 0.11, 0.23)
        by_p <- split(seq_len(ne_tot), edges$p)
        for (p_key in names(by_p)) {
                p_idx <- as.integer(p_key)
                idxs <- by_p[[p_key]]
                p_counts <- parsed_f[[p_idx]]
                if (length(p_counts) == 0L) next
                p_syms <- names(p_counts)[p_counts > 0L]
                if (length(p_syms) == 0L) next

                el_str <- paste(p_syms, collapse = "")
                min_str <- paste0(p_syms, "0", collapse = "")
                max_str <- paste0(p_syms, p_counts[p_syms], collapse = "")
                tol_da <- window + max(sqrt(2.0) * ppm * 1e-6 * mz[p_idx], 0.002)
                dms <- edges$dm[idxs]

                nth_use <- if (length(dms) >= 64L) as.integer(nthreads) else 1L
                ok_fwd <- tryCatch(
                        rcpp_check_formula_exist(
                                masses = as.numeric(dms),
                                ppm = 0.0,
                                mzabs = as.numeric(tol_da),
                                elements = el_str,
                                minElements = min_str,
                                maxElements = max_str,
                                z = 0L,
                                golden_rules = golden_rules,
                                nthreads = nth_use
                        ),
                        error = function(e) rep(FALSE, length(dms))
                )
                fwd_pass[idxs] <- ok_fwd

                pass_loc <- which(ok_fwd)
                if (length(pass_loc) == 0L) next

                dm_pass <- dms[pass_loc]
                probe_m <- as.numeric(outer(dm_pass, probe_shifts, "+"))
                pos_pm <- probe_m > 0
                probe_ok <- logical(length(probe_m))
                if (any(pos_pm)) {
                        nth_p <- if (sum(pos_pm) >= 64L) as.integer(nthreads) else 1L
                        probe_ok[pos_pm] <- tryCatch(
                                rcpp_check_formula_exist(
                                        masses = probe_m[pos_pm],
                                        ppm = 0.0,
                                        mzabs = as.numeric(tol_da),
                                        elements = el_str,
                                        minElements = min_str,
                                        maxElements = max_str,
                                        z = 0L,
                                        golden_rules = golden_rules,
                                        nthreads = nth_p
                                ),
                                error = function(e) rep(TRUE, sum(pos_pm))
                        )
                }
                pmat <- matrix(probe_ok, nrow = length(dm_pass), ncol = 4L)
                null_dens[idxs[pass_loc]] <- (rowSums(pmat) + 0.5) / 5.0

                for (kk in pass_loc) {
                        k_edge <- idxs[kk]
                        c_idx <- edges$c[k_edge]
                        if (n_iso_vec[c_idx] >= 1L && length(parsed_f[[c_idx]]) > 0L) {
                                cc <- parsed_f[[c_idx]]
                                p_vals <- p_counts[names(cc)]
                                p_vals[is.na(p_vals)] <- 0L
                                if (any(cc > p_vals)) {
                                        bidir_pen[k_edge] <- -4.0
                                }
                        }
                        res_lsd <- .calc_log_ratio_sd(mat[p_idx, ], mat[c_idx, ])
                        log_sd[k_edge] <- res_lsd$sd
                }
        }

        pass_idx <- which(fwd_pass)
        p_eisa_vec[eisa_act] <- 0.0
        if (length(pass_idx) == 0L) {
                return(list(eisa_parent_id = eisa_parent_id, n_eisa = n_eisa_vec,
                            p_eisa = p_eisa_vec, eisa_qvalue = eisa_qvalue_vec,
                            kinship_note = kinship_note))
        }

        dec_pass <- pass_idx[edges$win_id[pass_idx] > 0L]
        if (length(dec_pass) >= 20L) {
                sd0 <- stats::median(log_sd[dec_pass])
                z0 <- stats::median(atanh(pmin(0.9999, edges$r[dec_pass])))
        } else {
                sd0 <- 0.8
                z0 <- atanh(min(0.9999, cor_eisa))
        }

        rt_const <- log(sqrt(2.0 / pi) * deltart / sigma_rt)
        sd_denom <- max(0.25, 0.5 * sd0)

        p_p <- edges$p[pass_idx]
        c_p <- edges$c[pass_idx]
        w_p <- edges$win_id[pass_idx]
        r_p <- edges$r[pass_idx]
        d_p <- edges$drt_eff[pass_idx]
        dm_p <- edges$dm[pass_idx]
        nd_p <- null_dens[pass_idx]
        bp_p <- bidir_pen[pass_idx]
        lsd_p <- log_sd[pass_idx]

        s_rt <- pmax(-8.0, pmin(5.0, -0.5 * (d_p / sigma_rt)^2 + rt_const))
        s_lsd <- pmax(-4.0, pmin(4.0, -(lsd_p - sd0) / sd_denom))
        s_r <- if (n_samp >= 6L) pmax(-2.0, pmin(3.0, atanh(pmin(0.9999, r_p)) - z0)) else rep(0.0, length(pass_idx))
        ambig_pen <- ifelse(n_iso_vec[p_p] == 0L & total_ncand[p_p] > 20L,
                            -0.5 * log(total_ncand[p_p] / 20.0), 0.0)
        llr_p <- s_rt + s_lsd + s_r - log(nd_p) - dm_p / 150.0 + bp_p + ambig_pen

        is_tgt <- w_p == 0L
        tgt_loc <- which(is_tgt)
        dec_loc <- which(!is_tgt)

        dec_by_wc <- if (length(dec_loc) > 0L) {
                split(dec_loc, paste(w_p[dec_loc], c_p[dec_loc], sep = "_"))
        } else {
                list()
        }

        use_fdr_gate <- (eisa_fdr > 0 && eisa_fdr <= 1.0 && n_wins > 0L && length(dec_by_wc) >= 20L)
        if (use_fdr_gate) {
                eisa_qvalue_vec[eisa_act] <- 1.0
        }

        if (length(tgt_loc) > 0L) {
                tgt_by_c <- split(tgt_loc, c_p[tgt_loc])
                lp <- -1.5
                if (n_act >= 20L) {
                        for (it in seq_len(6L)) {
                                sum_eisa <- 0.0
                                for (locs in tgt_by_c) {
                                        ws <- exp(pmax(-30.0, pmin(30.0, llr_p[locs] + lp)))
                                        w_sum <- sum(ws)
                                        sum_eisa <- sum_eisa + w_sum / (1.0 + w_sum)
                                }
                                pi_hat <- max(0.005, min(0.80, sum_eisa / n_act))
                                lp <- log(pi_hat / (1.0 - pi_hat))
                        }
                }

                c_ids <- as.integer(names(tgt_by_c))
                nc <- length(c_ids)
                pe_c <- numeric(nc)
                bp_c <- integer(nc)
                sc_c <- numeric(nc)
                for (k in seq_len(nc)) {
                        locs <- tgt_by_c[[k]]
                        llrs <- llr_p[locs]
                        ws <- exp(pmax(-30.0, pmin(30.0, llrs + lp)))
                        w_sum <- sum(ws)
                        pe_c[k] <- w_sum / (1.0 + w_sum)
                        m_i <- which.max(llrs)
                        bp_c[k] <- p_p[locs[m_i]]
                        max_l <- llrs[m_i]
                        sc_c[k] <- max_l + log(sum(exp(llrs - max_l)))
                }
                p_eisa_vec[c_ids] <- pe_c

                if (use_fdr_gate) {
                        dec_scores <- vapply(dec_by_wc, function(locs) {
                                llrs <- llr_p[locs]
                                ml <- max(llrs)
                                ml + log(sum(exp(llrs - ml)))
                        }, numeric(1))
                        sd_s <- sort(dec_scores)
                        n_d <- length(sd_s)

                        ord_c <- order(-sc_c, -pe_c, c_ids)
                        sc_ord <- sc_c[ord_c]
                        n_ge <- n_d - findInterval(sc_ord - 1e-12, sd_s)
                        fdr_raw <- (n_ge / n_wins) / seq_len(nc)
                        qvals <- pmin(1.0, rev(cummin(rev(fdr_raw))))

                        c_ord <- c_ids[ord_c]
                        bp_ord <- bp_c[ord_c]
                        pe_ord <- pe_c[ord_c]
                        eisa_qvalue_vec[c_ord] <- qvals

                        called <- which(qvals <= eisa_fdr & pe_ord >= 0.50)
                        for (idx_k in called) {
                                ci <- c_ord[idx_k]
                                pi_win <- bp_ord[idx_k]
                                eisa_parent_id[ci] <- pi_win
                                n_eisa_vec[pi_win] <- n_eisa_vec[pi_win] + 1L
                                kinship_note[ci] <- sprintf("dm=%.3f Da", mz[pi_win] - mz[ci])
                        }
                } else {
                        called <- which(pe_c >= 0.50)
                        for (idx_k in called) {
                                ci <- c_ids[idx_k]
                                pi_win <- bp_c[idx_k]
                                eisa_parent_id[ci] <- pi_win
                                n_eisa_vec[pi_win] <- n_eisa_vec[pi_win] + 1L
                                kinship_note[ci] <- sprintf("dm=%.3f Da", mz[pi_win] - mz[ci])
                        }
                }
        }

        list(eisa_parent_id = eisa_parent_id, n_eisa = n_eisa_vec,
             p_eisa = p_eisa_vec, eisa_qvalue = eisa_qvalue_vec,
             kinship_note = kinship_note)
}

.cleanmzrt_background <- function(mz, rt, mat, mean_int, peak_type, kinship_note,
                                  ppm = 10, deltart = 5, min_chain_len = 4L,
                                  blank_idx = NULL, blank_fold = 3.0,
                                  bg_cv_cutoff = NA_real_, bg_steps = NULL) {
        mono <- which(peak_type == "monoisotopic")
        nm <- length(mono)
        if (nm == 0L) {
                return(list(peak_type = peak_type, kinship_note = kinship_note))
        }

        ord_m <- mono[order(mz[mono])]
        ms <- mz[ord_m]
        rs <- rt[ord_m]
        ints <- mean_int[ord_m]

        eff_min_chain <- max(3L, as.integer(min_chain_len))
        sdt <- max(deltart, 5.0)

        flag_chain <- function(step, drt_min, drt_max) {
                if (nm < eff_min_chain) {
                        return(list(hit = logical(nm), max_len = 0L, n_hit = 0L))
                }
                tgts <- ms + step
                tols <- pmax(ppm * 1e-6 * tgts, 0.0015)
                los <- findInterval(tgts - tols, ms, left.open = TRUE) + 1L
                his <- findInterval(tgts + tols, ms, left.open = FALSE)
                los <- pmax(los, seq_len(nm) + 1L)
                active <- which(los <= his & his <= nm & is.finite(rs))
                if (length(active) == 0L) {
                        return(list(hit = logical(nm), max_len = 1L, n_hit = 0L))
                }
                nxt <- vector("list", nm)
                for (u in active) {
                        cand <- los[u]:his[u]
                        drt <- rs[cand] - rs[u]
                        ok <- cand[!is.na(drt) & drt >= drt_min & drt <= drt_max]
                        if (length(ok) > 0L) nxt[[u]] <- ok
                }
                dp_in <- integer(nm)
                dp_out <- integer(nm)
                for (u in active) {
                        vs <- nxt[[u]]
                        if (!is.null(vs)) {
                                nv <- dp_in[u] + 1L
                                upd <- nv > dp_in[vs]
                                if (any(upd)) dp_in[vs[upd]] <- nv
                        }
                }
                for (u in rev(active)) {
                        vs <- nxt[[u]]
                        if (!is.null(vs)) {
                                mv <- max(dp_out[vs]) + 1L
                                if (mv > dp_out[u]) dp_out[u] <- mv
                        }
                }
                lens <- dp_in + dp_out + 1L
                hit <- lens >= eff_min_chain
                list(hit = hit, max_len = max(lens), n_hit = sum(hit))
        }

        eval_mono_chain <- function(step) {
                up <- flag_chain(step, -5.0, 60.0)
                dn <- flag_chain(step, -60.0, 5.0)
                h <- up$hit | dn$hit
                list(hit = h, max_len = max(up$max_len, dn$max_len), n_hit = sum(h))
        }

        decoy_mean <- function(step, co_only = FALSE) {
                mean(vapply(c(-0.23, -0.11, 0.11, 0.23), function(sh) {
                        if (co_only) {
                                flag_chain(step + sh, -sdt, sdt)$n_hit
                        } else {
                                eval_mono_chain(step + sh)$n_hit
                        }
                }, numeric(1)))
        }

        cho_grid <- expand.grid(C = -2:2, H = -4:6, O = -2:2)
        cho_grid <- cho_grid[abs(cho_grid$C) + abs(cho_grid$O) <= 3L, ]
        cho_masses <- unique(c(
                cho_grid$C * 12.0 + cho_grid$H * 1.007825032 + cho_grid$O * 15.99491462,
                48.000000, # C4 carbon differential
                55.989829  # C2O2 (2*CO) carbonyl differential
        ))
        cho_masses <- cho_masses[cho_masses >= 13.5 & cho_masses <= 205.0]

        is_chno_monomer <- function(mass_val) {
                if (any(abs(mass_val - cho_masses) <= 0.0018)) return(TRUE)
                tol_ppm <- max(10.0, 0.0015 / mass_val * 1e6)
                ok <- tryCatch(
                        rcpp_check_formula_exist(
                                masses = mass_val,
                                ppm = tol_ppm,
                                mzabs = 0.0,
                                elements = "CHNO",
                                minElements = "C0H0N0O0",
                                maxElements = "C16H34N2O6",
                                z = 0L,
                                golden_rules = TRUE
                        ),
                        error = function(e) FALSE
                )
                isTRUE(ok[1])
        }

        extract_dm_modes <- function(vals, min_cnt, max_modes) {
                if (length(vals) < min_cnt) return(numeric(0))
                bins <- round(vals / 0.002)
                tb <- sort(table(bins), decreasing = TRUE)
                tb <- tb[tb >= min_cnt]
                if (length(tb) == 0L) return(numeric(0))
                top_b <- as.numeric(names(tb)[seq_len(min(length(tb), max_modes * 3L))]) * 0.002
                svals <- sort(vals)
                modes <- numeric(0)
                for (b in top_b) {
                        if (length(modes) == 0L || all(abs(b - modes) > 0.008)) {
                                lo <- findInterval(b - 0.003, svals, left.open = TRUE) + 1L
                                hi <- findInterval(b + 0.003, svals, left.open = FALSE)
                                if (lo <= hi && (hi - lo + 1L) >= min_cnt) {
                                        modes <- c(modes, stats::median(svals[lo:hi]))
                                }
                        }
                        if (length(modes) >= max_modes) break
                }
                modes
        }

        # Stage 4A: Pure first-principles, zero-library de novo repeat-unit discovery
        series_hits <- list()
        if (nm >= eff_min_chain) {
                his_200 <- findInterval(ms + 200.0, ms, left.open = FALSE)
                dms_60 <- vector("list", nm)
                dms_co <- vector("list", nm)
                fin_rs <- is.finite(rs)
                for (u in seq_len(nm - 1L)) {
                        if (!fin_rs[u]) next
                        lo <- u + 1L
                        hi <- his_200[u]
                        if (hi >= lo) {
                                cand <- lo:hi
                                dm <- ms[cand] - ms[u]
                                drt <- abs(rs[cand] - rs[u])
                                ok60 <- !is.na(drt) & dm >= 14.0 & drt <= 60.0
                                if (any(ok60)) {
                                        dms_60[[u]] <- dm[ok60]
                                        okco <- ok60 & (drt <= sdt)
                                        if (any(okco)) dms_co[[u]] <- dm[okco]
                                }
                        }
                }
                all_60 <- unlist(dms_60, use.names = FALSE)
                all_co <- unlist(dms_co, use.names = FALSE)

                min_bin <- max(3L, eff_min_chain - 1L)
                modes_co <- extract_dm_modes(all_co, min_cnt = min_bin, max_modes = 40L)
                modes_60 <- extract_dm_modes(all_60, min_cnt = min_bin, max_modes = 100L)
                modes <- numeric(0)
                for (m in c(modes_co, modes_60)) {
                        if (length(modes) == 0L || all(abs(m - modes) > 0.006)) modes <- c(modes, m)
                }

                accepted_dms <- numeric(0)
                for (dm_m in sort(modes)) {
                        if (any(abs(dm_m - (1:14) * 14.015650) <= 0.0035)) next
                        if (length(accepted_dms) > 0L && any(vapply(accepted_dms, function(pdm) {
                                any(abs(dm_m - (2:5) * pdm) <= 0.015)
                        }, logical(1)))) next

                        ev_m <- eval_mono_chain(dm_m)
                        ev_co <- flag_chain(dm_m, -sdt, sdt)
                        if (ev_m$n_hit < eff_min_chain && ev_co$n_hit < eff_min_chain) next

                        if (!is_chno_monomer(dm_m)) {
                                if (ev_co$n_hit >= eff_min_chain && ev_co$n_hit >= 0.5 * ev_m$n_hit) {
                                        fdr <- decoy_mean(dm_m, co_only = TRUE) / max(1.0, ev_co$n_hit)
                                        if (fdr <= 0.05) {
                                                series_hits[[length(series_hits) + 1L]] <- list(
                                                        tag = sprintf("abiological_salt_dm=%.3f", dm_m),
                                                        mask = ev_co$hit
                                                )
                                                accepted_dms <- c(accepted_dms, dm_m)
                                        }
                                } else if (dm_m >= 40.0 && ev_m$n_hit >= eff_min_chain) {
                                        fdr <- decoy_mean(dm_m, co_only = FALSE) / max(1.0, ev_m$n_hit)
                                        if (fdr <= 0.05) {
                                                series_hits[[length(series_hits) + 1L]] <- list(
                                                        tag = sprintf("abiological_series_dm=%.3f", dm_m),
                                                        mask = ev_m$hit
                                                )
                                                accepted_dms <- c(accepted_dms, dm_m)
                                        }
                                }
                        } else if (dm_m >= 40.0 && ev_m$max_len >= 6L) {
                                ev2 <- eval_mono_chain(2.0 * dm_m)
                                is_poly <- (ev_m$max_len >= 8L && ev2$max_len >= 4L) ||
                                           (ev_m$max_len >= 6L && ev2$max_len >= 5L)
                                if (is_poly) {
                                        fdr1 <- decoy_mean(dm_m, co_only = FALSE) / max(1.0, ev_m$n_hit)
                                        fdr2 <- decoy_mean(2.0 * dm_m, co_only = FALSE) / max(1.0, ev2$n_hit)
                                        if (fdr1 <= 0.05 && fdr2 <= 0.05) {
                                                series_hits[[length(series_hits) + 1L]] <- list(
                                                        tag = sprintf("harmonic_series_dm=%.3f", dm_m),
                                                        mask = ev_m$hit
                                                )
                                                accepted_dms <- c(accepted_dms, dm_m)
                                        }
                                }
                        }
                }
        }

        custom_hits <- list()
        if (!is.null(bg_steps) && length(bg_steps) > 0L) {
                for (cs in as.numeric(bg_steps)) {
                        if (is.finite(cs) && cs > 1.0) {
                                ev_c <- eval_mono_chain(cs)
                                if (ev_c$n_hit >= eff_min_chain) {
                                        custom_hits[[length(custom_hits) + 1L]] <- list(
                                                tag = sprintf("custom_series_dm=%.3f", cs),
                                                mask = ev_c$hit
                                        )
                                }
                        }
                }
        }

        # Stage 4B: Dominant-peak-protected bleed / carryover streaks
        fin_rt <- rt[is.finite(rt)]
        rt_range <- if (length(fin_rt) > 1L) max(fin_rt) - min(fin_rt) else 0.0
        min_span <- max(120.0, 0.15 * rt_range)
        is_bleed <- logical(nm)
        for (k in seq_len(nm)) {
                mk <- ms[k]
                tol <- max(ppm * 1e-6 * mk, 0.002)
                lo <- findInterval(mk - tol, ms, left.open = TRUE) + 1L
                hi <- findInterval(mk + tol, ms, left.open = FALSE)
                if (lo <= hi && (hi - lo + 1L) >= 4L) {
                        idx_h <- lo:hi
                        rts <- sort(rs[idx_h][is.finite(rs[idx_h])])
                        if (length(rts) >= 4L) {
                                n_cl <- 1L + sum(diff(rts) > 15.0)
                                span <- rts[length(rts)] - rts[1L]
                                if (n_cl >= 4L && span >= min_span) {
                                        ints_h <- ints[idx_h]
                                        med_i <- stats::median(ints_h)
                                        max_i <- max(ints_h)
                                        if (max_i < 5.0 * med_i || ints[k] < 0.25 * max_i) {
                                                is_bleed[k] <- TRUE
                                        }
                                }
                        }
                }
        }

        # Stage 4C: Optional blank subtraction
        is_blank_bg <- logical(nm)
        if (!is.null(blank_idx) && length(blank_idx) > 0L && !is.null(mat) && ncol(mat) >= 2L) {
                b_cols <- if (is.character(blank_idx)) {
                        cnames <- colnames(mat)
                        if (!is.null(cnames)) which(cnames %in% blank_idx) else integer(0)
                } else {
                        b_raw <- as.integer(blank_idx)
                        unique(b_raw[is.finite(b_raw) & b_raw >= 1L & b_raw <= ncol(mat)])
                }
                s_cols <- setdiff(seq_len(ncol(mat)), b_cols)
                if (length(b_cols) > 0L && length(s_cols) > 0L) {
                        m_sub <- mat[ord_m, , drop = FALSE]
                        m_sub[!is.finite(m_sub) | m_sub < 0.0] <- 0.0
                        mean_b <- rowMeans(m_sub[, b_cols, drop = FALSE])
                        mean_s <- rowMeans(m_sub[, s_cols, drop = FALSE])
                        is_blank_bg <- (mean_b > 0.0) & (mean_s < blank_fold * mean_b)
                }
        }

        # Stage 4D: Optional cohort constant low-CV background
        is_const_bg <- logical(nm)
        if (!is.null(bg_cv_cutoff) && length(bg_cv_cutoff) == 1L && is.finite(bg_cv_cutoff) &&
            bg_cv_cutoff > 0.0 && !is.null(mat) && ncol(mat) >= 15L) {
                m_sub <- mat[ord_m, , drop = FALSE]
                det_frac <- rowMeans(is.finite(m_sub) & m_sub > 0.0)
                for (k in which(det_frac >= 0.85)) {
                        vals <- m_sub[k, ]
                        xp <- vals[is.finite(vals) & vals > 0.0]
                        if (length(xp) >= 3L && mean(xp) > 0.0) {
                                cv <- stats::sd(xp) / mean(xp)
                                if (is.finite(cv) && cv < bg_cv_cutoff) is_const_bg[k] <- TRUE
                        }
                }
        }

        any_series <- Reduce(`|`, c(
                lapply(series_hits, function(s) s$mask),
                lapply(custom_hits, function(s) s$mask)
        ), init = logical(nm))
        any_bg <- is_blank_bg | any_series | is_bleed | is_const_bg
        for (k in which(any_bg)) {
                tags <- c(
                        if (is_blank_bg[k]) "blank_bg",
                        vapply(series_hits, function(s) if (s$mask[k]) s$tag else "", character(1)),
                        vapply(custom_hits, function(s) if (s$mask[k]) s$tag else "", character(1)),
                        if (is_bleed[k]) "bleed_streak",
                        if (is_const_bg[k]) "constant_bg"
                )
                tags <- tags[nzchar(tags)]
                idx_orig <- ord_m[k]
                peak_type[idx_orig] <- "background"
                kinship_note[idx_orig] <- paste(tags, collapse = ";")
        }

        list(peak_type = peak_type, kinship_note = kinship_note)
}

#' First-principles check whether a mass offset can explain an organic biological loss
#' @noRd
.is_bio_neutral_loss_dm <- function(dm_vals) {
        if (length(dm_vals) == 0L) return(logical(0))
        cho_grid <- expand.grid(C = -2:2, H = -4:6, O = -2:2)
        cho_grid <- cho_grid[abs(cho_grid$C) + abs(cho_grid$O) <= 3L, ]
        cho_m <- cho_grid$C * 12.0 + cho_grid$H * 1.007825032 + cho_grid$O * 15.99491462
        extra_m <- c(
                48.000000, # C4
                55.989829, # C2O2
                16.018724, # NH2
                17.026549, # NH3
                27.010899, # HCN
                33.987721, # H2S
                42.010565, # C2H2O
                43.005814, # HNCO
                45.021464, # HCONH2
                63.961900, # SO2
                79.956815, # SO3
                79.966331, # HPO3
                97.967379, # H2SO4
                97.976895  # H3PO4
        )
        small_bio <- unique(c(cho_m[cho_m >= 13.5 & cho_m <= 205.0], extra_m))

        vapply(dm_vals, function(v) {
                if (!is.finite(v) || v <= 0.0) return(TRUE)
                if (any(abs(v - small_bio) <= 0.0020)) return(TRUE)
                tol_ppm <- max(10.0, 0.0018 / v * 1e6)
                ok1 <- tryCatch(
                        rcpp_check_formula_exist(
                                masses = v, ppm = tol_ppm, mzabs = 0.0,
                                elements = "CHNO", minElements = "C0H0N0O0",
                                maxElements = "C16H34N2O6", z = 0L, golden_rules = TRUE
                        ),
                        error = function(e) FALSE
                )
                if (isTRUE(ok1[1])) return(TRUE)
                ok2 <- tryCatch(
                        rcpp_check_formula_exist(
                                masses = v, ppm = tol_ppm, mzabs = 0.0,
                                elements = "CHNOS", minElements = "C1H2N0O0S1",
                                maxElements = "C10H24N2O5S1", z = 0L, golden_rules = TRUE
                        ),
                        error = function(e) FALSE
                )
                if (isTRUE(ok2[1])) return(TRUE)
                ok3 <- tryCatch(
                        rcpp_check_formula_exist(
                                masses = v, ppm = tol_ppm, mzabs = 0.0,
                                elements = "CHNOP", minElements = "C1H2N0O0P1",
                                maxElements = "C10H24N2O5P1", z = 0L, golden_rules = TRUE
                        ),
                        error = function(e) FALSE
                )
                isTRUE(ok3[1])
        }, logical(1))
}

#' Stage 5A: Post-Stage 4 zero-library de novo non-biological adduct discovery
#' @noRd
.cleanmzrt_denovo_adducts <- function(mz, rt, mat, prep, peak_type, parent_id,
                                      n_adducts, kinship_note, total_ncand,
                                      ppm, window, deltart, cor_cutoff, cor_eisa,
                                      sigma_rt, mu_lsd_true, sd_lsd_true,
                                      has_iso_cal = FALSE) {
        n <- length(mz)
        pool <- which(peak_type == "monoisotopic" & is.finite(rt))
        if (length(pool) < 10L) {
                return(list(peak_type = peak_type, parent_id = parent_id,
                            n_adducts = n_adducts, kinship_note = kinship_note))
        }

        n_samp <- ncol(mat)
        ad_rt_max <- if (has_iso_cal) {
                min(deltart, max(1.0, min(2.5, 4.0 * sigma_rt)))
        } else {
                min(deltart, 2.0)
        }
        ad_cor_min <- if (n_samp <= 5L) {
                max(cor_cutoff, cor_eisa)
        } else if (cor_cutoff > 0) {
                min(cor_cutoff, cor_eisa)
        } else {
                cor_eisa
        }
        lsd_max_small <- max(0.50, mu_lsd_true + 2.5 * sd_lsd_true)

        ord <- pool[order(rt[pool])]
        r_o <- rt[ord]
        np <- length(ord)
        rt_span <- r_o[np] - r_o[1L]
        cand_shifts <- c(60.0, 90.0, 120.0)
        valid_shifts <- cand_shifts[(cand_shifts + ad_rt_max) < 0.7 * rt_span]
        if (length(valid_shifts) == 0L) {
                return(list(peak_type = peak_type, parent_id = parent_id,
                            n_adducts = n_adducts, kinship_note = kinship_note))
        }

        pair_cors <- function(ia, ib) {
                cors <- numeric(length(ib))
                if (prep$row_finite[ia]) {
                        fin_b <- prep$row_finite[ib]
                        if (any(fin_b) && !prep$row_zero_var[ia]) {
                                nz_b <- fin_b & !prep$row_zero_var[ib]
                                if (any(nz_b)) {
                                        cors[nz_b] <- as.numeric(
                                                prep$mat_u[ib[nz_b], , drop = FALSE] %*% prep$mat_u[ia, ]
                                        )
                                }
                        }
                        if (any(!fin_b)) {
                                for (idx_f in which(!fin_b)) {
                                        r_v <- suppressWarnings(stats::cor(mat[ia, ], mat[ib[idx_f], ],
                                                                           use = "pairwise.complete.obs"))
                                        cors[idx_f] <- if (is.na(r_v)) 0 else r_v
                                }
                        }
                } else {
                        for (idx_f in seq_along(ib)) {
                                r_v <- suppressWarnings(stats::cor(mat[ia, ], mat[ib[idx_f], ],
                                                                   use = "pairwise.complete.obs"))
                                cors[idx_f] <- if (is.na(r_v)) 0 else r_v
                        }
                }
                cors
        }

        collect_dn_pairs <- function(shift) {
                p_lo <- 1L
                p_hi <- 1L
                chunks <- list()
                for (a in seq_len(np)) {
                        ra <- r_o[a]
                        while (p_lo <= np && r_o[p_lo] < ra + shift) p_lo <- p_lo + 1L
                        while (p_hi <= np && r_o[p_hi] <= ra + shift + ad_rt_max) p_hi <- p_hi + 1L
                        if (p_lo >= p_hi) next
                        start_b <- max(p_lo, a + 1L)
                        if (start_b >= p_hi) next
                        jb <- start_b:(p_hi - 1L)
                        ia <- ord[a]
                        ib <- ord[jb]
                        dm_ab <- abs(mz[ib] - mz[ia])
                        keep_dm <- (dm_ab >= 15.0) & (dm_ab <= 200.0)
                        if (!any(keep_dm)) next
                        ib <- ib[keep_dm]

                        cors <- pair_cors(ia, ib)
                        ok_r <- which(is.finite(cors) & cors >= ad_cor_min)
                        if (length(ok_r) == 0L) next
                        ib <- ib[ok_r]
                        cors <- cors[ok_r]

                        ha <- mz[ia] > mz[ib]
                        light <- ifelse(ha, ib, ia)
                        heavy <- ifelse(ha, ia, ib)
                        vb <- total_ncand[light] > 0L
                        if (!any(vb)) next
                        light <- light[vb]
                        heavy <- heavy[vb]
                        cors <- cors[vb]

                        if (n_samp <= 5L) {
                                keep_lsd <- vapply(seq_along(light), function(k) {
                                        rl <- .calc_log_ratio_sd(mat[light[k], ], mat[heavy[k], ])
                                        rl$ok && rl$sd <= lsd_max_small
                                }, logical(1))
                                light <- light[keep_lsd]
                                heavy <- heavy[keep_lsd]
                                cors <- cors[keep_lsd]
                        }
                        if (length(light) > 0L) {
                                chunks[[length(chunks) + 1L]] <- data.frame(
                                        light = light,
                                        heavy = heavy,
                                        dm = mz[heavy] - mz[light],
                                        r_ab = cors,
                                        drt_ab = abs(rt[heavy] - rt[light]),
                                        stringsAsFactors = FALSE
                                )
                        }
                }
                if (length(chunks) == 0L) {
                        return(data.frame(light = integer(0), heavy = integer(0),
                                          dm = numeric(0), r_ab = numeric(0), drt_ab = numeric(0)))
                }
                do.call(rbind, chunks)
        }

        tgt <- collect_dn_pairs(0.0)
        if (nrow(tgt) < 5L) {
                return(list(peak_type = peak_type, parent_id = parent_id,
                            n_adducts = n_adducts, kinship_note = kinship_note))
        }

        bins <- round(tgt$dm / 0.002)
        tb <- sort(table(bins), decreasing = TRUE)
        tb <- tb[tb >= 3L]
        if (length(tb) == 0L) {
                return(list(peak_type = peak_type, parent_id = parent_id,
                            n_adducts = n_adducts, kinship_note = kinship_note))
        }
        top_b <- as.numeric(names(tb)[seq_len(min(length(tb), 60L))]) * 0.002
        svals <- sort(tgt$dm)
        modes <- numeric(0)
        for (b in top_b) {
                if (length(modes) == 0L || all(abs(b - modes) > 0.008)) {
                        lo <- findInterval(b - 0.003, svals, left.open = TRUE) + 1L
                        hi <- findInterval(b + 0.003, svals, left.open = FALSE)
                        if (lo <= hi && (hi - lo + 1L) >= 5L) {
                                modes <- c(modes, stats::median(svals[lo:hi]))
                        }
                }
                if (length(modes) >= 20L) break
        }
        if (length(modes) == 0L) {
                return(list(peak_type = peak_type, parent_id = parent_id,
                            n_adducts = n_adducts, kinship_note = kinship_note))
        }

        is_bio <- .is_bio_neutral_loss_dm(modes)
        modes <- modes[!is_bio]
        if (length(modes) == 0L) {
                return(list(peak_type = peak_type, parent_id = parent_id,
                            n_adducts = n_adducts, kinship_note = kinship_note))
        }

        dec_sets <- lapply(valid_shifts, collect_dn_pairs)
        tol_tgt_vec <- window + pmax(sqrt(2.0) * ppm * 1e-6 * mz[tgt$heavy], 0.003)

        edge_chunks <- list()
        for (dm_m in modes) {
                hit <- which(abs(tgt$dm - dm_m) <= tol_tgt_vec)
                if (length(hit) == 0L || length(unique(tgt$heavy[hit])) < 5L) next

                dec_cnts <- vapply(dec_sets, function(ds) {
                        if (nrow(ds) == 0L) return(0.0)
                        tol_d <- window + pmax(0.005, sqrt(2.0) * ppm * 1e-6 * mz[ds$heavy])
                        as.numeric(sum(abs(ds$dm - dm_m) <= tol_d))
                }, numeric(1))
                fdr <- mean(dec_cnts) / max(1.0, length(hit))
                if (fdr > 0.05) next

                lbl <- sprintf("denovo_adduct_dm=%.3f", dm_m)
                sc_h <- tgt$r_ab[hit] - tgt$drt_ab[hit] / max(sigma_rt, 0.5)
                edge_chunks[[length(edge_chunks) + 1L]] <- data.frame(
                        light = tgt$light[hit],
                        heavy = tgt$heavy[hit],
                        score = sc_h,
                        label = lbl,
                        stringsAsFactors = FALSE
                )
        }

        if (length(edge_chunks) > 0L) {
                dn_df <- do.call(rbind, edge_chunks)
                dn_df <- dn_df[order(mz[dn_df$heavy], dn_df$heavy, -dn_df$score), , drop = FALSE]
                dn_assigned <- logical(n)
                for (h_idx in unique(dn_df$heavy)) {
                        sub_h <- dn_df[dn_df$heavy == h_idx, , drop = FALSE]
                        valid_l <- !dn_assigned[sub_h$light]
                        if (!any(valid_l)) next
                        pick <- sub_h[which(valid_l)[1L], ]
                        dn_assigned[h_idx] <- TRUE
                        peak_type[h_idx] <- "adduct"
                        parent_id[h_idx] <- pick$light
                        kinship_note[h_idx] <- pick$label
                        n_adducts[pick$light] <- n_adducts[pick$light] + 1L
                }
        }

        list(peak_type = peak_type, parent_id = parent_id,
             n_adducts = n_adducts, kinship_note = kinship_note)
}

#' Stage 5B: Propagate root ancestry to derive user-facing feature roles and compound IDs
#' @noRd
.propagate_feature_roles <- function(peak_type, parent_id, kinship_note) {
        n <- length(peak_type)
        root <- seq_len(n)
        for (hop in 1:10) {
                p <- parent_id[root]
                mv <- !is.na(p) & p > 0L & p <= n & p != root
                if (!any(mv)) break
                root[mv] <- p[mv]
        }
        root_type <- peak_type[root]
        feature_role <- ifelse(
                peak_type == "artifact", "artifact",
                ifelse(
                        peak_type == "background", "background",
                        ifelse(
                                peak_type == "monoisotopic", "substance",
                                ifelse(
                                        root_type == "background", "background_derivative",
                                        ifelse(root_type == "monoisotopic", "substance_derivative", "artifact")
                                )
                        )
                )
        )
        compound_id <- ifelse(feature_role %in% c("substance", "substance_derivative"), root, NA_integer_)
        bg_d <- which(feature_role == "background_derivative")
        if (length(bg_d) > 0L) {
                has_n <- nzchar(kinship_note[bg_d])
                kinship_note[bg_d] <- ifelse(
                        has_n,
                        paste0(kinship_note[bg_d], ";bg_ancestor"),
                        "bg_ancestor"
                )
        }
        list(feature_role = feature_role, compound_id = compound_id, kinship_note = kinship_note)
}

#' Summarize substance-vs-background hierarchy and dark-matter resolution
#' @noRd
.summarize_dark_matter <- function(anno, annotated = NULL) {
        n <- nrow(anno)
        if (!"feature_role" %in% names(anno)) {
                roles <- .propagate_feature_roles(anno$peak_type, anno$parent_id, anno$kinship_note)
                feature_role <- roles$feature_role
        } else {
                feature_role <- anno$feature_role
        }
        pt <- anno$peak_type

        cnt_role <- vapply(
                c("substance", "substance_derivative", "background", "background_derivative", "artifact"),
                function(r) sum(feature_role == r),
                integer(1)
        )
        sub_deriv <- c(
                isotope = sum(feature_role == "substance_derivative" & pt == "isotope"),
                adduct = sum(feature_role == "substance_derivative" & pt == "adduct"),
                eisa = sum(feature_role == "substance_derivative" & pt == "eisa")
        )
        bg_deriv <- c(
                isotope = sum(feature_role == "background_derivative" & pt == "isotope"),
                adduct = sum(feature_role == "background_derivative" & pt == "adduct"),
                eisa = sum(feature_role == "background_derivative" & pt == "eisa")
        )
        sub_tot <- unname(cnt_role["substance"] + cnt_role["substance_derivative"])
        bg_art_tot <- unname(cnt_role["background"] + cnt_role["background_derivative"] + cnt_role["artifact"])
        denom <- max(1L, n)

        summary_table <- data.frame(
                Category = c(
                        "Unique substance (monoisotopic)",
                        "Substance derivative (iso/add/eisa)",
                        "Background (canonical)",
                        "Background derivative (iso/add/eisa)",
                        "Artifact (chemically infeasible)"
                ),
                Count = as.integer(cnt_role),
                Percent = round(100.0 * as.numeric(cnt_role) / denom, 1),
                stringsAsFactors = FALSE
        )

        out <- list(
                n_total = n,
                counts = cnt_role,
                substance_derivative_breakdown = sub_deriv,
                background_derivative_breakdown = bg_deriv,
                substance_total = sub_tot,
                substance_pct = round(100.0 * sub_tot / denom, 1),
                background_and_artifact_total = bg_art_tot,
                background_and_artifact_pct = round(100.0 * bg_art_tot / denom, 1),
                dark_matter_upper_bound_n = unname(cnt_role["substance"]),
                dark_matter_upper_bound_pct = round(100.0 * unname(cnt_role["substance"]) / denom, 1),
                table = summary_table
        )

        if (!is.null(annotated)) {
                if (is.logical(annotated)) {
                        if (length(annotated) != n) {
                                stop(sprintf("'annotated' logical vector must have length %d (matching nrow(object$anno)).", n),
                                     call. = FALSE)
                        }
                        ann_flag <- !is.na(annotated) & annotated
                } else if (is.numeric(annotated)) {
                        idx <- as.integer(annotated)
                        idx <- idx[is.finite(idx) & idx >= 1L & idx <= n]
                        ann_flag <- rep(FALSE, n)
                        ann_flag[idx] <- TRUE
                } else {
                        stop("'annotated' must be a logical vector or integer feature indices.", call. = FALSE)
                }

                unann <- !ann_flag
                n_unann <- sum(unann)
                u_true <- sum(unann & feature_role == "substance")
                u_sderiv <- sum(unann & feature_role == "substance_derivative")
                u_bg <- sum(unann & feature_role %in% c("background", "background_derivative"))
                u_art <- sum(unann & feature_role == "artifact")
                u_non_sub <- u_bg + u_art
                ann_in_bg <- sum(ann_flag & feature_role %in% c("background", "background_derivative"))
                u_denom <- max(1L, n_unann)

                out$n_annotated <- sum(ann_flag)
                out$annotated_pct <- round(100.0 * sum(ann_flag) / denom, 1)
                out$apparent_dark_matter_n <- n_unann
                out$apparent_dark_matter_pct <- round(100.0 * n_unann / denom, 1)
                out$true_dark_matter_n <- u_true
                out$true_dark_matter_pct <- round(100.0 * u_true / denom, 1)
                out$true_dark_matter_pct_of_unannotated <- round(100.0 * u_true / u_denom, 1)
                out$annotated_in_background_n <- ann_in_bg
                out$unannotated_breakdown <- data.frame(
                        Component = c(
                                "True unknown chemical dark matter (substance)",
                                "Substance ionization derivatives (iso/add/eisa)",
                                "Non-substance background (incl. bg derivatives)",
                                "Chemically infeasible artifacts"
                        ),
                        Count = as.integer(c(u_true, u_sderiv, u_bg, u_art)),
                        Pct_of_Total = round(100.0 * c(u_true, u_sderiv, u_bg, u_art) / denom, 1),
                        Pct_of_Unannotated = round(100.0 * c(u_true, u_sderiv, u_bg, u_art) / u_denom, 1),
                        stringsAsFactors = FALSE
                )
        }
        out
}

#' Filter Artifacts and Annotate Formulas in an xcms/mzrt Peak Table using HORIZON
#'
#' Processes an \code{mzrt} peak list (from \pkg{xcms} or \code{\link{getmzrtcsv}})
#' using the HORIZON engine across four curation layers (three single-run ionization
#' layers plus run-level chromatographic time-series background tagging):
#' \enumerate{
#'   \item \strong{Co-eluting isotope cluster reconstruction}: Groups peaks that
#'     co-elute within \code{deltart} seconds at isotopologue mass offsets
#'     (\eqn{M+1, M+2, M+3, M+4}) and correlate across samples (\code{cor_cutoff}),
#'     building a pseudo-MS1 isotope pattern for each monoisotopic feature and
#'     self-calibrating retention-time synchronization and ratio constancy.
#'   \item \strong{Artifact filtering and formula annotation}: Enumerates candidate
#'     chemical formulas via \code{\link{getformula}} under the specified
#'     \code{adduct}(s) and Fiehn Seven Golden Rules. Peaks with no chemically
#'     valid formula (and not attributable as isotopologues of a valid peak) are
#'     flagged as \code{"artifact"} and optionally removed.
#'   \item \strong{Adduct/dimer orientation and probabilistic DAG-EM EISA}:
#'     When \code{detect_adducts = TRUE}, co-eluting adducts, salt clusters, and
#'     dimers are oriented toward their canonical \eqn{[M\pm H]} base ion as
#'     \code{peak_type = "adduct"}. When \code{eisa = TRUE}, co-eluting lighter
#'     features are scored against competing heavier parents via a sparse
#'     null-density-normalized DAG-EM model calibrated with multi-shift off-RT
#'     decoys and filtered at \code{eisa_fdr}.
#'   \item \strong{Run-level chromatographic / time-series background tagging}:
#'     When \code{flag_background = TRUE}, performs zero-library first-principles
#'     \emph{de novo} repeat-unit discovery across remaining \code{"monoisotopic"}
#'     features: (a) abiological non-\code{CHNO} homologous series and
#'     co-eluting salt/multicharge clusters (\code{abiological_salt_dm=...},
#'     \code{abiological_series_dm=...}); (b) synthetic \code{CHNO} harmonic
#'     polymer ladders (\code{harmonic_series_dm=...}) verified against 2x
#'     harmonic progression and shifted-step decoys while sparing endogenous
#'     \code{CH2} and biochemical PMD reactions; plus (c) dominant-peak-protected
#'     column bleed streaks (\code{bleed_streak}), optional blank background
#'     (\code{blank_bg}), optional custom \code{bg_steps}, and optional constant
#'     low-CV cohort background (\code{constant_bg}). Unlike single-scan formula
#'     gating, this step requires run-level chromatographic time-series context.
#'   \item \strong{Post-background \emph{de novo} adducts and ancestry propagation}:
#'     When \code{detect_adducts = TRUE}, remaining monoisotopic features undergo
#'     zero-library \emph{de novo} discovery of non-biological co-eluting adducts
#'     (\code{denovo_adduct_dm=...}, guarded against biological \code{CHNOPS}
#'     neutral losses and controlled at off-RT decoy FDR \eqn{\le 5\%}).
#'     Finally, root ancestry propagation assigns each feature its
#'     \code{feature_role} (\code{"substance"}, \code{"substance_derivative"},
#'     \code{"background"}, \code{"background_derivative"}, or
#'     \code{"artifact"}), root \code{compound_id}, and dark-matter accounting in
#'     \code{dark_matter} (viewable via \code{\link{summary.mzrt}}).
#' }
#'
#' @param list An \code{mzrt} list object containing at least \code{mz} and
#'   \code{rt} numeric vectors and an optional intensity matrix/data.frame
#'   \code{data}.
#' @param adduct Character vector of ESI adduct names (e.g. \code{"[M+H]+"},
#'   \code{"[M-H]-"}, \code{c("[M-H]-", "[M+HCOO]-")}) or \code{NULL} for
#'   neutral/radical ions governed by \code{charge}. Default \code{"[M+H]+"}.
#' @param charge Integer charge state when \code{adduct = NULL} (default: 0).
#' @param window Numeric absolute mass tolerance in Da added to \code{ppm}
#'   (default: 0 for pure ppm window).
#' @param ppm Numeric relative mass tolerance in ppm (default: 5).
#' @param deltart Numeric retention time window in seconds for grouping
#'   co-eluting isotopologue peaks (default: 2).
#' @param cor_cutoff Numeric minimum Pearson correlation across samples (when
#'   \code{ncol(list$data) >= 3}) required to link co-eluting isotopologues
#'   (default: 0.8; set 0 to disable correlation check).
#' @param elements Named list of element bounds passed to \code{\link{getformula}}.
#' @param golden_rules Logical, whether to enforce Fiehn Seven Golden Rules
#'   (default: TRUE).
#' @param remove_artifacts Logical, if TRUE (default), subset the returned
#'   \code{mzrt} object to remove peaks flagged as \code{"artifact"}.
#' @param remove_isotopes Logical, if TRUE, also remove redundant \eqn{M+1/M+2}
#'   isotopologue peaks from the feature table after using them for formula
#'   scoring (default: FALSE).
#' @param eisa Logical. If \code{TRUE}, performs probabilistic DAG-EM Enhanced
#'   In-Source Fragmentation/Annotation (EISA) directly from MS1 multi-sample
#'   data. Default is \code{FALSE}.
#' @param remove_eisa Logical. If \code{TRUE}, removes detected in-source fragment
#'   peaks from the returned feature table. If \code{FALSE} (default), in-source
#'   fragments are retained in the table with \code{peak_type = "eisa"} and
#'   \code{parent_id} referencing their precursor ion index.
#' @param cor_eisa Numeric. Minimum cross-sample Pearson correlation coefficient
#'   for in-source fragment pairing (default 0.85).
#' @param eisa_fdr Numeric. Target empirical off-RT decoy FDR threshold in (0, 1]
#'   for calling \code{"eisa"} peaks when sufficient decoy pairs exist (default
#'   0.05). Set to \code{0} or \code{NULL} to disable empirical FDR gating and
#'   call purely by \code{p_eisa >= 0.50}.
#' @param detect_adducts Logical. If \code{TRUE}, detects co-eluting core and
#'   \emph{de novo} non-biological adducts, salt clusters, and dimers and
#'   orients them toward canonical base ions (\code{peak_type = "adduct"}).
#'   Defaults to \code{eisa}.
#' @param remove_adducts Logical. If \code{TRUE}, removes peaks flagged as
#'   \code{"adduct"} from the returned feature table (default: FALSE).
#' @param nthreads Integer number of OpenMP threads (default: 1).
#' @param flag_background Logical. If \code{TRUE} (default), tags run-level
#'   polymer/salt ladders, dominant-peak-protected bleed streaks, and optional
#'   blank or constant low-CV background among remaining monoisotopic features
#'   as \code{peak_type = "background"} (with descendant derivatives tagged
#'   \code{feature_role = "background_derivative"}).
#' @param remove_background Logical. If \code{TRUE}, removes peaks flagged as
#'   \code{"background"} or \code{"background_derivative"} from the returned
#'   feature table (default: FALSE).
#' @param blank_idx Optional integer column indices (1-based) or character
#'   column names identifying procedural blank columns in \code{list$data} for
#'   blank subtraction (\code{blank_bg}). Default \code{NULL}.
#' @param blank_fold Numeric fold-change threshold: a monoisotopic feature with
#'   positive mean blank intensity and sample mean below
#'   \code{blank_fold * mean_blank} is flagged as \code{blank_bg} (default: 3.0).
#' @param bg_cv_cutoff Optional positive numeric CV threshold (when
#'   \code{ncol(list$data) >= 15} and detection rate \eqn{\ge 85\%}) to flag
#'   persistent constant background (\code{constant_bg}). Disabled by default
#'   (\code{NA_real_}).
#' @param min_chain_len Integer minimum length (at least 3) for directed
#'   homologous repeat-unit chains (default: 4L).
#' @param bg_steps Optional numeric vector of extra user-specified repeat-unit
#'   mass steps (Da) to flag in addition to zero-library \emph{de novo}
#'   discovery (default \code{NULL}).
#' @param min_mz_tol Numeric minimum absolute m/z calibration floor (Da) applied
#'   as a fallback only for unresolved low-mass features (\eqn{m/z < 200}) when
#'   \code{window = 0} (default: 0.001). Set to \code{0} to disable.
#' @return The input \code{mzrt} object (filtered if \code{remove_artifacts},
#'   \code{remove_isotopes}, \code{remove_adducts}, \code{remove_eisa}, or
#'   \code{remove_background} is TRUE)
#'   with an added \code{anno} data.frame containing columns \code{mz}, \code{rt},
#'   \code{peak_type} (\code{"monoisotopic"}, \code{"isotope"}, \code{"adduct"},
#'   \code{"eisa"}, \code{"background"}, or \code{"artifact"}), \code{parent_id},
#'   \code{n_isotopes}, \code{n_adducts}, \code{n_eisa}, \code{adduct},
#'   \code{formula}, \code{exactmass}, \code{error_ppm}, \code{isotope_cosine},
#'   \code{score}, \code{confidence}, \code{p_eisa}, \code{eisa_qvalue},
#'   \code{kinship_note}, \code{n_candidates}, \code{feature_role}, and
#'   \code{compound_id}, plus a \code{dark_matter} summary list computed prior to
#'   row removal.
#' @examples
#' data(list)
#' res <- cleanmzrt(list, adduct = "[M+H]+", ppm = 10, remove_artifacts = FALSE)
#' summary(res)
#' @seealso \code{\link{summary.mzrt}}, \code{\link{getformula}}, \code{\link{getfilter}}
#' @export
cleanmzrt <- function(list,
                      adduct = "[M+H]+",
                      charge = 0,
                      window = 0,
                      ppm = 5,
                      deltart = 2,
                      cor_cutoff = 0.8,
                      elements = list(
                              C = c(1, 80),
                              H = c(0, 160),
                              N = c(0, 30),
                              O = c(0, 40),
                              P = c(0, 6),
                              S = c(0, 6)
                      ),
                      golden_rules = TRUE,
                      remove_artifacts = TRUE,
                      remove_isotopes = FALSE,
                      eisa = FALSE,
                      remove_eisa = FALSE,
                      cor_eisa = 0.85,
                      eisa_fdr = 0.05,
                      detect_adducts = eisa,
                      remove_adducts = FALSE,
                      nthreads = 1,
                      flag_background = TRUE,
                      remove_background = FALSE,
                      blank_idx = NULL,
                      blank_fold = 3.0,
                      bg_cv_cutoff = NA_real_,
                      min_chain_len = 4L,
                      bg_steps = NULL,
                      min_mz_tol = 0.001) {
        if (is.null(list$mz) || is.null(list$rt)) {
                stop("Input 'list' must contain '$mz' and '$rt' vectors.", call. = FALSE)
        }
        mz <- as.numeric(list$mz)
        rt <- as.numeric(list$rt)
        n <- length(mz)
        if (n == 0) return(list)

        # Extract representative intensity and optional sample matrix for correlation
        mat <- NULL
        if (!is.null(list$data)) {
                if (is.matrix(list$data) || is.data.frame(list$data)) {
                        mat <- as.matrix(list$data)
                        storage.mode(mat) <- "double"
                        mean_int <- rowMeans(mat, na.rm = TRUE)
                } else if (is.numeric(list$data) && length(list$data) == n) {
                        mean_int <- as.numeric(list$data)
                } else {
                        mean_int <- rep(100, n)
                }
        } else {
                mean_int <- rep(100, n)
        }
        mean_int[!is.finite(mean_int) | mean_int <= 0] <- 1
        use_cor <- !is.null(mat) && ncol(mat) >= 3 && cor_cutoff > 0

        # Step 1: Co-eluting isotope cluster detection (M+1, M+2, M+3, M+4)
        ord <- order(mz)
        mz_s <- mz[ord]
        lo_z1 <- pmax(findInterval(mz_s + 0.985, mz_s, left.open = TRUE) + 1L, seq_len(n) + 1L)
        hi_z1 <- findInterval(mz_s + 4.025, mz_s, left.open = FALSE)
        parent_id <- rep(NA_integer_, n)
        iso_clusters <- vector("list", n)
        n_iso_vec <- integer(n)

        for (pos_i in seq_len(n)) {
                i <- ord[pos_i]
                if (!is.na(parent_id[i])) next
                l1 <- lo_z1[pos_i]
                h1 <- hi_z1[pos_i]
                if (l1 > h1 || h1 > n) next
                m0 <- mz[i]
                rt0 <- rt[i]
                i0 <- mean_int[i]

                cand_s <- ord[l1:h1]
                cand_idx <- cand_s[abs(rt[cand_s] - rt0) <= deltart]
                if (length(cand_idx) == 0L) next

                cluster_mz <- m0
                cluster_int <- i0
                has_m1 <- FALSE
                has_m2 <- FALSE

                for (k in 1:4) {
                        # Isotopologue mass defect range for +k Da (covers 13C, 15N, 34S, 37Cl, 81Br, 18O)
                        dm_min <- k * 1.003355 - 0.012 * k
                        dm_max <- k * 1.003355 + 0.006 * k
                        dm <- mz[cand_idx] - m0
                        k_hits <- cand_idx[dm >= dm_min & dm <= dm_max]
                        if (length(k_hits) == 0) next

                        # Filter by cross-sample intensity correlation if available
                        if (use_cor) {
                                cors <- vapply(k_hits, function(j) {
                                        r <- suppressWarnings(stats::cor(mat[i, ], mat[j, ],
                                                                         use = "pairwise.complete.obs"))
                                        if (is.na(r)) 0 else r
                                }, numeric(1))
                                k_hits <- k_hits[cors >= cor_cutoff]
                        }
                        if (length(k_hits) == 0) next

                        # Pick closest to k * 1.003355 Da (or halogen +1.9975*k/2)
                        best_j <- k_hits[which.min(abs((mz[k_hits] - m0) - k * 1.003355))]
                        if (k == 1) {
                                if (mean_int[best_j] <= i0 * 1.5) {
                                        has_m1 <- TRUE
                                        if (is.na(parent_id[best_j])) parent_id[best_j] <- i
                                        cluster_mz <- c(cluster_mz, mz[best_j])
                                        cluster_int <- c(cluster_int, mean_int[best_j])
                                }
                        } else if (k == 2 && (has_m1 || abs((mz[best_j] - m0) - 1.9975) <= 0.006)) {
                                has_m2 <- TRUE
                                if (is.na(parent_id[best_j])) parent_id[best_j] <- i
                                cluster_mz <- c(cluster_mz, mz[best_j])
                                cluster_int <- c(cluster_int, mean_int[best_j])
                        } else if (has_m1 || has_m2) {
                                if (is.na(parent_id[best_j])) parent_id[best_j] <- i
                                cluster_mz <- c(cluster_mz, mz[best_j])
                                cluster_int <- c(cluster_int, mean_int[best_j])
                        }
                }

                if (length(cluster_mz) > 1) {
                        iso_clusters[[i]] <- list(mz = cluster_mz, intensity = cluster_int)
                        n_iso_vec[i] <- length(cluster_mz) - 1L
                }
        }

        # Step 1B: Doubly-charged (z = 2) isotopologue detection (+0.501678 Da, optional +1.003355 Da)
        is_z2 <- rep(FALSE, n)
        z2_iso_flag <- rep(FALSE, n)
        lo_z2  <- pmax(findInterval(mz_s + 0.497, mz_s, left.open = TRUE) + 1L, seq_len(n) + 1L)
        hi_z2  <- findInterval(mz_s + 0.506, mz_s, left.open = FALSE)
        lo_z2b <- pmax(findInterval(mz_s + 0.996, mz_s, left.open = TRUE) + 1L, seq_len(n) + 1L)
        hi_z2b <- findInterval(mz_s + 1.010, mz_s, left.open = FALSE)
        for (pos_i in seq_len(n)) {
                i <- ord[pos_i]
                if (!is.na(parent_id[i]) || n_iso_vec[i] > 0L) next
                l2 <- lo_z2[pos_i]
                h2 <- hi_z2[pos_i]
                if (l2 > h2 || h2 > n) next
                m0 <- mz[i]
                rt0 <- rt[i]
                i0 <- mean_int[i]

                span_j <- ord[l2:h2]
                cand_idx <- span_j[is.na(parent_id[span_j]) &
                                   abs(rt[span_j] - rt0) <= deltart &
                                   mean_int[span_j] <= i0 * 2.0]
                if (length(cand_idx) == 0L) next
                if (use_cor) {
                        cors <- vapply(cand_idx, function(j) {
                                r <- suppressWarnings(stats::cor(mat[i, ], mat[j, ],
                                                                 use = "pairwise.complete.obs"))
                                if (is.na(r)) 0 else r
                        }, numeric(1))
                        cand_idx <- cand_idx[cors >= cor_cutoff]
                        if (length(cand_idx) == 0L) next
                }

                best_j <- cand_idx[which.min(abs((mz[cand_idx] - m0) - 0.501678))]
                is_z2[i] <- TRUE
                parent_id[best_j] <- i
                z2_iso_flag[best_j] <- TRUE
                n_iso_vec[i] <- 1L

                l2b <- lo_z2b[pos_i]
                h2b <- hi_z2b[pos_i]
                if (l2b <= h2b && h2b <= n) {
                        span_j2 <- ord[l2b:h2b]
                        cand_idx2 <- span_j2[is.na(parent_id[span_j2]) &
                                             abs(rt[span_j2] - rt0) <= deltart &
                                             mean_int[span_j2] <= i0 * 2.0]
                        if (length(cand_idx2) > 0L && use_cor) {
                                cors2 <- vapply(cand_idx2, function(j) {
                                        r <- suppressWarnings(stats::cor(mat[i, ], mat[j, ],
                                                                         use = "pairwise.complete.obs"))
                                        if (is.na(r)) 0 else r
                                }, numeric(1))
                                cand_idx2 <- cand_idx2[cors2 >= cor_cutoff]
                        }
                        if (length(cand_idx2) > 0L) {
                                best_j2 <- cand_idx2[which.min(abs((mz[cand_idx2] - m0) - 1.003355))]
                                parent_id[best_j2] <- i
                                z2_iso_flag[best_j2] <- TRUE
                                n_iso_vec[i] <- 2L
                        }
                }
        }

        # Step 2: Formula decomposition across adduct modes (primary + unresolved fallbacks)
        adduct_list <- if (is.null(adduct)) list(NULL) else as.list(adduct)
        best_formula <- rep(NA_character_, n)
        best_adduct <- rep(if (is.null(adduct)) NA_character_ else as.character(adduct[1]), n)
        best_exact <- rep(NA_real_, n)
        best_ppm <- rep(NA_real_, n)
        best_cos <- rep(NA_real_, n)
        best_score <- rep(-10, n)
        best_conf <- rep(NA_real_, n)
        total_ncand <- integer(n)

        iso_arg <- if (any(n_iso_vec > 0L & !is_z2)) iso_clusters else NULL

        assign_step2 <- function(idx_vec, qmz_vec, ad_m, ppm_val, win_val,
                                 chg_val = charge, el_val = elements,
                                 iso_sub = NULL, max_cand = 1000L, ad_lbl = NULL) {
                if (length(idx_vec) == 0L) return(invisible(NULL))
                det_list <- getformula(
                        mz = qmz_vec,
                        charge = chg_val,
                        adduct = ad_m,
                        window = win_val,
                        ppm = ppm_val,
                        elements = el_val,
                        golden_rules = golden_rules,
                        detailed = TRUE,
                        isotope = iso_sub,
                        max_candidates = max_cand,
                        nthreads = nthreads
                )
                lbl <- if (!is.null(ad_lbl)) ad_lbl else if (is.null(ad_m)) NA_character_ else as.character(ad_m)
                for (k in seq_along(idx_vec)) {
                        i <- idx_vec[k]
                        df <- det_list[[k]]
                        vf <- df[df$valid == "Valid", , drop = FALSE]
                        nc <- nrow(vf)
                        total_ncand[i] <<- total_ncand[i] + nc
                        if (nc == 0L) next
                        top_row <- vf[1L, ]
                        sc_i <- top_row$score
                        if (sc_i > best_score[i]) {
                                best_score[i] <<- sc_i
                                best_formula[i] <<- top_row$formula
                                best_adduct[i] <<- lbl
                                best_exact[i] <<- top_row$exactmass
                                best_ppm[i] <<- top_row$error_ppm
                                has_iso_i <- !is.null(iso_sub) && !is.null(iso_sub[[k]])
                                best_cos[i] <<- if (has_iso_i && "isotope_cosine" %in% names(top_row)) {
                                        top_row$isotope_cosine
                                } else {
                                        NA_real_
                                }
                                marg_i <- if (has_iso_i && nc > 1L && "isotope_cosine" %in% names(vf)) {
                                        vf$isotope_cosine[1L] - vf$isotope_cosine[2L]
                                } else if (has_iso_i && nc == 1L) {
                                        Inf
                                } else {
                                        0
                                }
                                best_conf[i] <<- .top1_confidence(nc, marg_i, has_isotope = has_iso_i)
                        }
                }
                invisible(NULL)
        }

        # Primary adduct on all n features
        idx_all <- seq_len(n)
        assign_step2(idx_all, mz, adduct_list[[1L]], ppm, window, iso_sub = iso_arg)

        # Fallback adducts evaluated ONLY on unresolved features (total_ncand == 0L)
        if (length(adduct_list) > 1L) {
                for (ad_m in adduct_list[-1L]) {
                        rem <- which(total_ncand == 0L & !is_z2)
                        if (length(rem) == 0L) break
                        iso_rem <- if (!is.null(iso_arg)) iso_arg[rem] else NULL
                        assign_step2(rem, mz[rem], ad_m, ppm, window, iso_sub = iso_rem)
                }
        }

        # Low-mass (< 200 Da) instrument floor fallback (min_mz_tol Da when window == 0)
        if (window == 0 && !is.null(min_mz_tol) && is.finite(min_mz_tol) && min_mz_tol > 0) {
                for (ad_m in adduct_list) {
                        rem_lo <- which(total_ncand == 0L & mz < 200.0 & !is_z2)
                        if (length(rem_lo) == 0L) break
                        iso_lo <- if (!is.null(iso_arg)) iso_arg[rem_lo] else NULL
                        assign_step2(rem_lo, mz[rem_lo], ad_m, 0.0, min_mz_tol, iso_sub = iso_lo)
                }
        }

        # Doubly-charged (z = 2) parent neutral-mass fallback for unresolved is_z2 parents
        rem_z2 <- which(is_z2 & total_ncand == 0L)
        if (length(rem_z2) > 0L) {
                is_neg_z2 <- if (!is.null(adduct)) {
                        .resolve_adducts(adduct[1L])$charge[1L] < 0L
                } else {
                        charge < 0L
                }
                neut_z2 <- if (is_neg_z2) {
                        2.0 * mz[rem_z2] + 2.0 * 1.007276
                } else {
                        2.0 * mz[rem_z2] - 2.0 * 1.007276
                }
                el_z2 <- lapply(names(elements), function(sym) {
                        r <- elements[[sym]]
                        cap <- if (sym == "C") 160L else if (sym == "H") 320L else if (sym == "N") 40L else if (sym == "O") 60L else r[2L]
                        c(r[1L], min(as.integer(r[2L]) * 2L, as.integer(cap)))
                })
                names(el_z2) <- names(elements)
                z2_lbl <- if (is_neg_z2) "[M-2H]2-" else "[M+2H]2+"
                assign_step2(rem_z2, neut_z2, NULL, ppm, window, chg_val = 0L,
                             el_val = el_z2, iso_sub = NULL, max_cand = 50L, ad_lbl = z2_lbl)
        }

        # Clear orphan isotopes whose putative parent turned out to be an artifact
        orphan_iso <- which(!is.na(parent_id) & total_ncand[parent_id] == 0L)
        if (length(orphan_iso) > 0L) {
                bad_p <- unique(parent_id[orphan_iso])
                n_iso_vec[bad_p] <- 0L
                is_z2[bad_p] <- FALSE
                parent_id[orphan_iso] <- NA_integer_
                z2_iso_flag[orphan_iso] <- FALSE
        }

        # Step 3: Co-origin self-calibration, Stage 3A (Adducts/Dimers), Stage 3B (DAG-EM EISA)
        has_mat <- !is.null(mat) && ncol(mat) >= 3L
        adduct_parent_id <- rep(NA_integer_, n)
        n_adducts_vec <- integer(n)
        eisa_parent_id <- rep(NA_integer_, n)
        n_eisa_vec <- integer(n)
        p_eisa_vec <- rep(NA_real_, n)
        eisa_qvalue_vec <- rep(NA_real_, n)
        kinship_note <- rep("", n)

        run_adducts <- isTRUE(detect_adducts)
        run_eisa <- isTRUE(eisa)
        has_iso_cal <- FALSE
        sigma_rt <- max(0.15, min(0.75, 0.25 * deltart))
        mu_lsd_true <- 0.35
        sd_lsd_true <- 0.35

        if ((run_adducts || run_eisa) && !has_mat) {
                if (run_eisa) {
                        warning("EISA detection requires a multi-sample intensity matrix ('list$data') with at least 3 samples for cross-sample correlation. Skipping EISA.", call. = FALSE)
                }
        } else if (run_adducts || run_eisa) {
                prep <- .prep_unit_rows(mat)

                iso_rows <- which(!is.na(parent_id))
                has_iso_cal <- length(iso_rows) >= 20L
                if (has_iso_cal) {
                        p_iso <- parent_id[iso_rows]
                        iso_drt <- abs(rt[p_iso] - rt[iso_rows])
                        sigma_rt <- max(0.15, stats::median(iso_drt, na.rm = TRUE) / 0.6745)
                        iso_lsd <- unlist(lapply(seq_along(iso_rows), function(k) {
                                r_l <- .calc_log_ratio_sd(mat[p_iso[k], ], mat[iso_rows[k], ])
                                if (r_l$ok) r_l$sd else NULL
                        }))
                        if (length(iso_lsd) >= 5L) {
                                mu_lsd_true <- stats::median(iso_lsd)
                                sd_lsd_true <- max(0.10, stats::mad(iso_lsd))
                        }
                }

                has_polarity <- !is.null(adduct) || (charge != 0)
                if (run_adducts && has_polarity) {
                        is_neg <- if (!is.null(adduct)) {
                                .resolve_adducts(adduct[1])$charge[1] < 0L
                        } else {
                                charge < 0L
                        }
                        ad_res <- .cleanmzrt_adducts(
                                mz = mz, rt = rt, mat = mat, prep = prep,
                                mean_int = mean_int,
                                total_ncand = ifelse(is_z2, 0L, total_ncand),
                                parent_id = parent_id, is_neg = is_neg,
                                ppm = ppm, window = window, deltart = deltart,
                                cor_cutoff = cor_cutoff, cor_eisa = cor_eisa,
                                sigma_rt = sigma_rt, mu_lsd_true = mu_lsd_true,
                                sd_lsd_true = sd_lsd_true, has_iso_cal = has_iso_cal
                        )
                        adduct_parent_id <- ad_res$adduct_parent_id
                        n_adducts_vec <- ad_res$n_adducts
                        kinship_note <- ad_res$kinship_note
                }

                if (run_eisa) {
                        eff_fdr <- if (is.null(eisa_fdr) || is.na(eisa_fdr)) 0.0 else as.numeric(eisa_fdr)
                        eisa_res <- .cleanmzrt_eisa_em(
                                mz = mz, rt = rt, mat = mat, prep = prep,
                                best_formula = ifelse(is_z2, NA_character_, best_formula),
                                total_ncand = ifelse(is_z2, 0L, total_ncand),
                                n_iso_vec = n_iso_vec, parent_id = parent_id,
                                adduct_parent_id = adduct_parent_id,
                                ppm = ppm, window = window, deltart = deltart,
                                cor_eisa = cor_eisa, eisa_fdr = eff_fdr,
                                golden_rules = golden_rules, sigma_rt = sigma_rt,
                                nthreads = nthreads
                        )
                        eisa_parent_id <- eisa_res$eisa_parent_id
                        n_eisa_vec <- eisa_res$n_eisa
                        p_eisa_vec <- eisa_res$p_eisa
                        eisa_qvalue_vec <- eisa_res$eisa_qvalue
                        e_idx <- which(!is.na(eisa_parent_id))
                        if (length(e_idx) > 0L) {
                                kinship_note[e_idx] <- eisa_res$kinship_note[e_idx]
                        }

                        has_eisa_p <- which(n_eisa_vec > 0L)
                        if (length(has_eisa_p) > 0L) {
                                upd_c <- has_eisa_p[!is.na(best_conf[has_eisa_p])]
                                if (length(upd_c) > 0L) {
                                        best_conf[upd_c] <- pmin(1.0, best_conf[upd_c] + 0.10 * pmin(n_eisa_vec[upd_c], 3L))
                                }
                                upd_s <- has_eisa_p[best_score[has_eisa_p] >= 0]
                                if (length(upd_s) > 0L) {
                                        best_score[upd_s] <- best_score[upd_s] * (1.0 + 0.08 * pmin(n_eisa_vec[upd_s], 3L))
                                }
                        }
                }
        }

        # Determine peak type: isotope > adduct > eisa > monoisotopic > artifact
        combined_parent <- ifelse(!is.na(parent_id), parent_id,
                                  ifelse(!is.na(adduct_parent_id), adduct_parent_id, eisa_parent_id))
        peak_type <- ifelse(!is.na(parent_id), "isotope",
                            ifelse(!is.na(adduct_parent_id), "adduct",
                                   ifelse(!is.na(eisa_parent_id), "eisa",
                                          ifelse(total_ncand > 0L, "monoisotopic", "artifact"))))

        # Stage 4: Run-level chromatographic / time-series background tagging
        if (isTRUE(flag_background)) {
                bg_res <- .cleanmzrt_background(
                        mz = mz, rt = rt, mat = mat, mean_int = mean_int,
                        peak_type = peak_type, kinship_note = kinship_note,
                        ppm = ppm, deltart = deltart, min_chain_len = min_chain_len,
                        blank_idx = blank_idx, blank_fold = blank_fold,
                        bg_cv_cutoff = bg_cv_cutoff, bg_steps = bg_steps
                )
                peak_type <- bg_res$peak_type
                kinship_note <- bg_res$kinship_note
        }

        # Stage 5A: Post-Stage 4 zero-library de novo non-biological adduct discovery
        if (run_adducts && has_mat) {
                dn_res <- .cleanmzrt_denovo_adducts(
                        mz = mz, rt = rt, mat = mat, prep = prep,
                        peak_type = peak_type, parent_id = combined_parent,
                        n_adducts = n_adducts_vec, kinship_note = kinship_note,
                        total_ncand = total_ncand, ppm = ppm, window = window,
                        deltart = deltart, cor_cutoff = cor_cutoff, cor_eisa = cor_eisa,
                        sigma_rt = sigma_rt, mu_lsd_true = mu_lsd_true,
                        sd_lsd_true = sd_lsd_true, has_iso_cal = has_iso_cal
                )
                peak_type <- dn_res$peak_type
                combined_parent <- dn_res$parent_id
                n_adducts_vec <- dn_res$n_adducts
                kinship_note <- dn_res$kinship_note
        }

        # Tag doubly-charged (z = 2) parents and isotopes in kinship_note prior to ancestry propagation
        z2_iso_ok <- which(z2_iso_flag & peak_type == "isotope")
        if (length(z2_iso_ok) > 0L) {
                kinship_note[z2_iso_ok] <- ifelse(
                        nzchar(kinship_note[z2_iso_ok]),
                        paste0(kinship_note[z2_iso_ok], ";z2_isotope"),
                        "z2_isotope"
                )
        }
        z2_par_ok <- which(is_z2 & peak_type != "artifact")
        if (length(z2_par_ok) > 0L) {
                kinship_note[z2_par_ok] <- ifelse(
                        nzchar(kinship_note[z2_par_ok]),
                        paste0(kinship_note[z2_par_ok], ";z2_parent"),
                        "z2_parent"
                )
        }

        # Stage 5B: Ancestry propagation & user-facing feature roles
        role_res <- .propagate_feature_roles(peak_type, combined_parent, kinship_note)
        feature_role <- role_res$feature_role
        compound_id <- role_res$compound_id
        kinship_note <- role_res$kinship_note

        anno <- data.frame(
                mz = mz,
                rt = rt,
                peak_type = peak_type,
                parent_id = combined_parent,
                n_isotopes = n_iso_vec,
                n_adducts = n_adducts_vec,
                n_eisa = n_eisa_vec,
                adduct = ifelse(peak_type == "artifact", NA_character_, best_adduct),
                formula = ifelse(peak_type == "artifact", NA_character_, best_formula),
                exactmass = ifelse(peak_type == "artifact", NA_real_, best_exact),
                error_ppm = ifelse(peak_type == "artifact", NA_real_, best_ppm),
                isotope_cosine = best_cos,
                score = ifelse(best_score >= 0 & peak_type != "artifact", best_score, NA_real_),
                confidence = ifelse(peak_type == "artifact", NA_real_, best_conf),
                p_eisa = p_eisa_vec,
                eisa_qvalue = eisa_qvalue_vec,
                kinship_note = kinship_note,
                n_candidates = total_ncand,
                feature_role = feature_role,
                compound_id = compound_id,
                stringsAsFactors = FALSE
        )

        dark_matter_summary <- .summarize_dark_matter(anno)

        keep <- rep(TRUE, n)
        if (remove_artifacts) keep <- keep & (anno$peak_type != "artifact")
        if (remove_isotopes) keep <- keep & (anno$peak_type != "isotope")
        if (remove_adducts) keep <- keep & (anno$peak_type != "adduct")
        if (remove_eisa) keep <- keep & (anno$peak_type != "eisa")
        if (remove_background) {
                keep <- keep & !(anno$feature_role %in% c("background", "background_derivative"))
        }

        out <- list
        if (!all(keep)) {
                if (!is.null(out$data)) {
                        if (is.matrix(out$data) || is.data.frame(out$data)) {
                                out$data <- out$data[keep, , drop = FALSE]
                        } else if (length(out$data) == n) {
                                out$data <- out$data[keep]
                        }
                }
                out$mz <- out$mz[keep]
                out$rt <- out$rt[keep]
                if (!is.null(out$mzrange)) out$mzrange <- out$mzrange[keep, , drop = FALSE]
                if (!is.null(out$rtrange)) out$rtrange <- out$rtrange[keep, , drop = FALSE]
                if (!is.null(out$groupmean) && (is.matrix(out$groupmean) || is.data.frame(out$groupmean))) {
                        out$groupmean <- out$groupmean[keep, , drop = FALSE]
                }
                if (!is.null(out$groupsd) && (is.matrix(out$groupsd) || is.data.frame(out$groupsd))) {
                        out$groupsd <- out$groupsd[keep, , drop = FALSE]
                }
                if (!is.null(out$grouprsd) && (is.matrix(out$grouprsd) || is.data.frame(out$grouprsd))) {
                        out$grouprsd <- out$grouprsd[keep, , drop = FALSE]
                }
                idx_map <- rep(NA_integer_, n)
                idx_map[keep] <- seq_len(sum(keep))
                anno$parent_id <- ifelse(is.na(anno$parent_id), NA_integer_, idx_map[anno$parent_id])
                anno$compound_id <- ifelse(is.na(anno$compound_id), NA_integer_, idx_map[anno$compound_id])
                anno <- anno[keep, , drop = FALSE]
                rownames(anno) <- NULL
        }
        out$anno <- anno
        out$dark_matter <- dark_matter_summary
        class(out) <- "mzrt"
        out
}

#' Summarize Curated mzrt Substance, Background, and Dark-Matter Accounting
#'
#' Summarizes an \code{mzrt} object produced by \code{\link{cleanmzrt}}, breaking
#' down features into authentic substance precursors and derivatives versus
#' run-level background (including background-derived isotopes, adducts, and
#' in-source fragments) and chemically infeasible artifacts. When optional
#' annotation flags are provided via \code{annotated}, also resolves apparent
#' unannotated dark matter into true unknown chemical dark matter versus
#' technical/background components.
#'
#' @param object An \code{mzrt} object, typically returned by \code{\link{cleanmzrt}}.
#' @param annotated Optional logical vector (same length as surviving features in
#'   \code{object$anno}) or integer vector of feature row indices indicating which
#'   features have structural/spectral annotations. Default \code{NULL}.
#' @param ... Further arguments ignored (for S3 method compatibility).
#' @return Invisibly returns a structured list containing component counts,
#'   percentages, and summary data.frame(s).
#' @examples
#' data(list)
#' res <- cleanmzrt(list, adduct = "[M+H]+", ppm = 10, remove_artifacts = FALSE)
#' summary(res)
#' @seealso \code{\link{cleanmzrt}}
#' @export
summary.mzrt <- function(object, annotated = NULL, ...) {
        if (is.null(object$anno)) {
                n_feat <- length(object$mz)
                n_samp <- if (!is.null(object$data) && (is.matrix(object$data) || is.data.frame(object$data))) ncol(object$data) else NA_integer_
                cat(sprintf("mzrt object: %d features%s (run cleanmzrt() for substance/background & dark-matter accounting)\n",
                            n_feat,
                            if (is.na(n_samp)) "" else sprintf(" x %d samples", n_samp)))
                return(invisible(list(n_total = n_feat, n_samples = n_samp)))
        }

        dm <- if (!is.null(annotated)) {
                .summarize_dark_matter(object$anno, annotated = annotated)
        } else if (!is.null(object$dark_matter)) {
                object$dark_matter
        } else {
                .summarize_dark_matter(object$anno)
        }

        cat(sprintf("HORIZON MS1 Curation Summary (N = %d features)\n", dm$n_total))
        cat("-------------------------------------------------------------\n")
        print(dm$table, row.names = FALSE)
        cat("-------------------------------------------------------------\n")
        sd_b <- dm$substance_derivative_breakdown
        bd_b <- dm$background_derivative_breakdown
        cat(sprintf("Substance-associated total : %d (%.1f%%) [%d unique + %d deriv (iso=%d, add=%d, eisa=%d)]\n",
                    dm$substance_total, dm$substance_pct,
                    dm$counts["substance"], dm$counts["substance_derivative"],
                    sd_b["isotope"], sd_b["adduct"], sd_b["eisa"]))
        cat(sprintf("Background & artifact total: %d (%.1f%%) [%d bg + %d bg_deriv (iso=%d, add=%d, eisa=%d) + %d artifact]\n",
                    dm$background_and_artifact_total, dm$background_and_artifact_pct,
                    dm$counts["background"], dm$counts["background_derivative"],
                    bd_b["isotope"], bd_b["adduct"], bd_b["eisa"], dm$counts["artifact"]))
        cat(sprintf("Pre-library dark-matter ceiling: %d unique substances (<= %.1f%%)\n",
                    dm$dark_matter_upper_bound_n, dm$dark_matter_upper_bound_pct))

        if (!is.null(dm$unannotated_breakdown)) {
                cat("\nDark-Matter Deconstruction (with external annotations):\n")
                cat(sprintf("  Annotated features           : %d (%.1f%%)%s\n",
                            dm$n_annotated, dm$annotated_pct,
                            if (dm$annotated_in_background_n > 0L) sprintf(" [incl. %d flagged as background]", dm$annotated_in_background_n) else ""))
                cat(sprintf("  Apparent unannotated (raw)   : %d (%.1f%%)\n",
                            dm$apparent_dark_matter_n, dm$apparent_dark_matter_pct))
                cat(sprintf("  True chemical dark matter    : %d (%.1f%% of total | %.1f%% of apparent dark matter)\n",
                            dm$true_dark_matter_n, dm$true_dark_matter_pct, dm$true_dark_matter_pct_of_unannotated))
                print(dm$unannotated_breakdown, row.names = FALSE)
        }
        invisible(dm)
}
