/**
 * HORIZON: Heavy-first Ordered Recursive Inference with Zero-loop Optimal Navigation
 * Rcpp Bindings to the Standalone Header-Only C++17 Engine (inst/include/horizon_core.hpp)
 */

#include <Rcpp.h>
#include <cstdio>
#include "../inst/include/horizon_core.hpp"

using namespace Rcpp;

namespace envi_iso {

// Convert native C++ decomposition results to Rcpp::List
// When `precomputed` is given (size == results.size()), the isotope
// distributions are reused instead of being recomputed; this lets the
// expensive isotope convolutions run inside the OpenMP region.
List format_decomp_result_list(
    const std::vector<DecompResult>& results,
    int z,
    int maxisotopes,
    double resolution = 0.0,
    double fwhm = 0.0,
    const std::vector<Distribution>* precomputed = nullptr
) {
    size_t nr = results.size();
    CharacterVector formulas(nr);
    NumericVector scores(nr);
    NumericVector exactmasses(nr);
    IntegerVector charges(nr, z);
    CharacterVector parities(nr);
    CharacterVector valids(nr);
    NumericVector dbes(nr);
    NumericVector hc_ratios(nr);
    LogicalVector senior_flags(nr);
    List isotopes(nr);

    for (size_t i = 0; i < nr; ++i) {
        formulas[i] = results[i].formula;
        scores[i] = results[i].score;
        exactmasses[i] = results[i].exactmass;
        parities[i] = results[i].parity;
        valids[i] = results[i].valid;
        dbes[i] = results[i].dbe;
        hc_ratios[i] = results[i].hc_ratio;
        senior_flags[i] = results[i].senior_rules;

        Distribution dist;
        if (precomputed != nullptr && precomputed->size() == nr) {
            dist = (*precomputed)[i];
        } else if (maxisotopes > 0) {
            dist = calc_isotope_distribution(results[i].counts, z, maxisotopes, resolution, fwhm);
        }
        size_t k = std::min((size_t)(maxisotopes > 0 ? maxisotopes : 0), dist.masses.size());
        NumericMatrix iso_mat(2, k);
        for (size_t j = 0; j < k; ++j) {
            iso_mat(0, j) = dist.masses[j];
            iso_mat(1, j) = dist.abundances[j];
        }
        isotopes[i] = iso_mat;
    }

    return List::create(
        Named("formula") = formulas,
        Named("score") = scores,
        Named("exactmass") = exactmasses,
        Named("charge") = charges,
        Named("parity") = parities,
        Named("valid") = valids,
        Named("DBE") = dbes,
        Named("isotopes") = isotopes,
        Named("hc_ratio") = hc_ratios,
        Named("senior_rules") = senior_flags
    );
}

} // namespace envi_iso

// ----------------------------------------------------------------------------
// Rcpp Exported Functions
// ----------------------------------------------------------------------------

//' @title Calculate Exact Mass and Isotope Distribution using the HORIZON Engine
//' @description Computes exact monoisotopic mass, DBE, and theoretical isotopic pattern using the HORIZON engine.
//' @param formula Character string of the molecular formula (e.g. "C6H12O6", "H2O").
//' @param z Integer charge state (default: 0).
//' @param maxisotopes Maximum number of isotopic peaks to return (default: 10).
//' @param resolution Mass resolution (m / FWHM) for merging fine isotope peaks (default: 0).
//' @param fwhm Full width at half maximum in Da for isotope peak merging (default: 0).
//' @return A list compatible with Rdisop::getMolecule.
//' @keywords internal
// [[Rcpp::export]]
List rcpp_get_molecule(
    std::string formula,
    int z = 0,
    int maxisotopes = 10,
    double resolution = 0.0,
    double fwhm = 0.0
) {
    char err_buf[512];
    bool has_err = false;
    {
        try {
            int parsed_z = 0;
            auto counts = envi_iso::parse_formula(formula, parsed_z);
            envi_iso::validate_element_names(counts, "formula '" + formula + "'");
            int final_z = (z != 0) ? z : parsed_z;

            double exact = envi_iso::calc_exact_mass(counts, final_z);
            double dbe = envi_iso::calc_dbe(counts);

            double nominal_mass = 0.0;
            int n_count = counts.count("N") ? counts["N"] : 0;
            const auto& table = envi_iso::get_element_table();
            for (const auto& pair : counts) {
                auto it = table.find(pair.first);
                if (it != table.end()) nominal_mass += it->second.nominal_mass * pair.second;
            }

            char par = envi_iso::calc_parity(nominal_mass, n_count, final_z);
            bool valid_n = envi_iso::is_valid_nitrogen_rule(nominal_mass, n_count, final_z);
            bool golden_valid = valid_n && envi_iso::check_seven_golden_rules(counts, dbe, final_z);

            auto dist = envi_iso::calc_isotope_distribution(counts, final_z, maxisotopes, resolution, fwhm);
            size_t k = std::min((size_t)maxisotopes, dist.masses.size());
            NumericMatrix iso_mat(2, k);
            for (size_t i = 0; i < k; ++i) {
                iso_mat(0, i) = dist.masses[i];
                iso_mat(1, i) = dist.abundances[i];
            }

            return List::create(
                Named("formula") = envi_iso::format_formula(counts),
                Named("score") = 1.0,
                Named("exactmass") = exact,
                Named("charge") = final_z,
                Named("parity") = std::string(1, par),
                Named("valid") = golden_valid ? "Valid" : "Invalid",
                Named("DBE") = dbe,
                Named("isotopes") = List::create(iso_mat)
            );
        } catch (const std::exception& e) {
            std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
            has_err = true;
        }
    }
    if (has_err) Rf_error("%s", err_buf);
    return List();
}

//' @title Check Formula against Fiehn Seven Golden Rules
//' @description Tests molecular formula against Senior's valences, H/C ratio, heteroatom ratios, and DBE.
//' @param formula Character molecular formula string.
//' @param z Charge state (default: 0).
//' @param min_hc Minimum H/C ratio (default: 0.1).
//' @param max_hc Maximum H/C ratio (default: 6.0).
//' @param max_dbe Maximum DBE (default: 40.0).
//' @param radical Logical, whether the species is an odd-electron radical ion (default: FALSE).
//' @return A list with rule pass/fail booleans and summary details.
//' @keywords internal
// [[Rcpp::export]]
List rcpp_check_golden_rules(
    std::string formula,
    int z = 0,
    double min_hc = 0.1,
    double max_hc = 6.0,
    double max_dbe = 40.0,
    bool radical = false
) {
    char err_buf[512];
    bool has_err = false;
    {
        try {
            int parsed_z = 0;
            auto counts = envi_iso::parse_formula(formula, parsed_z);
            envi_iso::validate_element_names(counts, "formula '" + formula + "'");
            int final_z = (z != 0) ? z : parsed_z;

            double dbe = envi_iso::calc_dbe(counts);
            int h = counts.count("H") ? counts.at("H") : 0;
            int c = counts.count("C") ? counts.at("C") : 0;
            double hc = (c > 0) ? (static_cast<double>(h) / c) : 0.0;

            bool senior_pass = envi_iso::check_senior_rules(counts, final_z, radical);
            bool hc_pass = (c <= 0) || (hc >= min_hc && hc <= max_hc);
            bool hetero_pass = envi_iso::check_heteroatom_ratios(counts);
            bool dbe_pass = (dbe >= -0.5 && dbe <= max_dbe);

            double nominal_mass = 0.0;
            int n_count = counts.count("N") ? counts.at("N") : 0;
            const auto& table = envi_iso::get_element_table();
            for (const auto& pair : counts) {
                auto it = table.find(pair.first);
                if (it != table.end()) nominal_mass += it->second.nominal_mass * pair.second;
            }
            bool nitrogen_pass = envi_iso::is_valid_nitrogen_rule(nominal_mass, n_count, final_z, radical);

            bool overall = senior_pass && hc_pass && hetero_pass && dbe_pass && nitrogen_pass;

            return List::create(
                Named("valid") = overall,
                Named("senior_rules") = senior_pass,
                Named("hc_ratio") = hc,
                Named("hc_pass") = hc_pass,
                Named("heteroatom_pass") = hetero_pass,
                Named("dbe") = dbe,
                Named("dbe_pass") = dbe_pass,
                Named("nitrogen_rule") = nitrogen_pass
            );
        } catch (const std::exception& e) {
            std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
            has_err = true;
        }
    }
    if (has_err) Rf_error("%s", err_buf);
    return List();
}

//' @title Calculate Isotopic Pattern Similarity Scores
//' @description Computes cosine similarity, weighted dot product, and log-likelihood
//'   between experimental peaks and theoretical isotopic distribution.
//' @param obs_mz Numeric vector of observed m/z values.
//' @param obs_int Numeric vector of observed peak intensities.
//' @param theo_mz Numeric vector of theoretical isotopic m/z values.
//' @param theo_int Numeric vector of theoretical isotopic abundances.
//' @param tolerance Mass matching tolerance (default: 0.005 Da or 10 ppm).
//' @param ppm Logical indicating if tolerance is in ppm (default: FALSE).
//' @return A list containing cosine score, weighted cosine score, log-likelihood,
//'   and matching details.
//' @keywords internal
// [[Rcpp::export]]
List rcpp_score_isotopes(
    NumericVector obs_mz,
    NumericVector obs_int,
    NumericVector theo_mz,
    NumericVector theo_int,
    double tolerance = 0.005,
    bool ppm = false
) {
    char err_buf[512];
    bool has_err = false;
    {
        try {
            std::vector<double> om(obs_mz.begin(), obs_mz.end());
            std::vector<double> oi(obs_int.begin(), obs_int.end());
            std::vector<double> tm(theo_mz.begin(), theo_mz.end());
            std::vector<double> ti(theo_int.begin(), theo_int.end());

            auto res = envi_iso::score_isotopes_cpp(om, oi, tm, ti, tolerance, ppm);
            return List::create(
                Named("cosine") = res.cosine,
                Named("weighted_cosine") = res.weighted_cosine,
                Named("log_likelihood") = res.log_likelihood,
                Named("matched_peaks") = res.matched_peaks
            );
        } catch (const std::exception& e) {
            std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
            has_err = true;
        }
    }
    if (has_err) Rf_error("%s", err_buf);
    return List();
}

// Internal helper to set up elements and search boundaries from R SEXP
static std::vector<envi_iso::DecompElement> setup_decomp_elements(
    SEXP elements,
    const std::string& minElements,
    const std::string& maxElements
) {
    std::vector<std::string> elem_symbols;
    if (Rf_isString(elements) && Rf_length(elements) > 0) {
        CharacterVector cv(elements);
        for (int i = 0; i < cv.size(); ++i) {
            std::string s = as<std::string>(cv[i]);
            int dummy_z = 0;
            auto parsed = envi_iso::parse_formula(s, dummy_z);
            envi_iso::validate_element_names(parsed, "elements '" + s + "'");
            for (const auto& p : parsed) {
                if (std::find(elem_symbols.begin(), elem_symbols.end(), p.first) == elem_symbols.end()) {
                    elem_symbols.push_back(p.first);
                }
            }
        }
    } else if (Rf_isNewList(elements) && Rf_length(elements) > 0) {
        List lst(elements);
        CharacterVector nms = lst.names();
        if (nms.size() > 0) {
            for (int i = 0; i < nms.size(); ++i) {
                std::string s = as<std::string>(nms[i]);
                if (!s.empty()) {
                    std::map<std::string, int> single;
                    single[s] = 1;
                    envi_iso::validate_element_names(single, "elements");
                    elem_symbols.push_back(s);
                }
            }
        } else {
            for (int i = 0; i < lst.size(); ++i) {
                SEXP item = lst[i];
                if (Rf_isNewList(item)) {
                    List sub(item);
                    if (sub.containsElementNamed("name")) {
                        elem_symbols.push_back(as<std::string>(sub["name"]));
                    }
                }
            }
        }
    }
    return envi_iso::build_decomp_elements(elem_symbols, minElements, maxElements);
}

//' @title Decompose Mass into Candidate Chemical Formulas using the HORIZON Algorithm
//' @description Finds all combinations of elements matching a mass within given error bounds using the HORIZON (Heavy-first Ordered Recursive Inference with Zero-loop Optimal Navigation) algorithm.
//' @param mass Target mass or m/z value.
//' @param ppm Tolerance in ppm (default: 2.0).
//' @param mzabs Absolute mass deviation in Da (default: 0.0001).
//' @param elements Allowed chemical elements (string or vector).
//' @param minElements Lower bounds on elements (e.g. "C0H0", "C1").
//' @param maxElements Upper bounds on elements (e.g. "C50H50").
//' @param z Charge state (default: 0).
//' @param maxisotopes Maximum number of isotopes to compute (default: 10).
//' @param golden_rules Whether to apply Fiehn Seven Golden Rules (default: TRUE).
//' @param resolution Mass resolution for isotope merging (default: 0).
//' @param fwhm Full width at half maximum in Da for isotope peak merging (default: 0).
//' @param limit Maximum number of candidates kept per mass, best mass match
//'   first; 0 keeps everything (default: 0).
//' @return A list compatible with Rdisop::decomposeMass.
//' @keywords internal
// [[Rcpp::export]]
List rcpp_decompose_mass(
    double mass,
    double ppm = 2.0,
    double mzabs = 0.0001,
    SEXP elements = R_NilValue,
    std::string minElements = "",
    std::string maxElements = "",
    int z = 0,
    int maxisotopes = 10,
    bool golden_rules = true,
    double resolution = 0.0,
    double fwhm = 0.0,
    int limit = 0
) {
    char err_buf[512];
    bool has_err = false;
    {
        try {
            auto decomp_elems = setup_decomp_elements(elements, minElements, maxElements);
            if (decomp_elems.empty()) {
                return List::create(
                    Named("formula") = CharacterVector(),
                    Named("score") = NumericVector(),
                    Named("exactmass") = NumericVector(),
                    Named("charge") = IntegerVector(),
                    Named("parity") = CharacterVector(),
                    Named("valid") = CharacterVector(),
                    Named("DBE") = NumericVector(),
                    Named("isotopes") = List(),
                    Named("hc_ratio") = NumericVector(),
                    Named("senior_rules") = LogicalVector()
                );
            }

            auto results = envi_iso::decompose_mass_cpp(mass, ppm, mzabs, decomp_elems, z, golden_rules, limit);
            return envi_iso::format_decomp_result_list(results, z, maxisotopes, resolution, fwhm);
        } catch (const std::exception& e) {
            std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
            has_err = true;
        }
    }
    if (has_err) Rf_error("%s", err_buf);
    return List();
}

//' @title Decompose a Vector of Masses in Parallel using the HORIZON Algorithm
//' @description Vectorized, multi-threaded chemical formula decomposition across thousands of masses using the HORIZON (Heavy-first Ordered Recursive Inference with Zero-loop Optimal Navigation) algorithm.
//' @param masses Numeric vector of target masses.
//' @param ppm Tolerance in ppm (default: 2.0).
//' @param mzabs Absolute mass deviation in Da (default: 0.0001).
//' @param elements Allowed chemical elements.
//' @param minElements Lower bounds on elements.
//' @param maxElements Upper bounds on elements.
//' @param z Charge state (default: 0).
//' @param maxisotopes Maximum number of isotopes to compute (default: 10).
//' @param golden_rules Whether to apply Fiehn Seven Golden Rules (default: TRUE).
//' @param resolution Mass resolution for isotope merging (default: 0).
//' @param fwhm Full width at half maximum in Da for isotope peak merging (default: 0).
//' @param nthreads Number of OpenMP threads to use (default: 1).
//' @param limit Maximum number of candidates kept per mass, best mass match
//'   first; 0 keeps everything (default: 0).
//' @return A list of decomposition results corresponding to each input mass.
//' @keywords internal
// [[Rcpp::export]]
List rcpp_decompose_masses(
    NumericVector masses,
    double ppm = 2.0,
    double mzabs = 0.0001,
    SEXP elements = R_NilValue,
    std::string minElements = "",
    std::string maxElements = "",
    int z = 0,
    int maxisotopes = 10,
    bool golden_rules = true,
    double resolution = 0.0,
    double fwhm = 0.0,
    int nthreads = 1,
    int limit = 0
) {
    size_t n_masses = masses.size();
    if (n_masses == 0) return List();

    char err_buf[512];
    bool has_err = false;
    {
        try {
            auto decomp_elems = setup_decomp_elements(elements, minElements, maxElements);
            size_t num_elems = decomp_elems.size();
            if (num_elems == 0) {
                List empty_out(n_masses);
                for (size_t i = 0; i < n_masses; ++i) {
                    empty_out[i] = List::create(
                        Named("formula") = CharacterVector(),
                        Named("score") = NumericVector(),
                        Named("exactmass") = NumericVector(),
                        Named("charge") = IntegerVector(),
                        Named("parity") = CharacterVector(),
                        Named("valid") = CharacterVector(),
                        Named("DBE") = NumericVector(),
                        Named("isotopes") = List(),
                        Named("hc_ratio") = NumericVector(),
                        Named("senior_rules") = LogicalVector()
                    );
                }
                return empty_out;
            }

            std::vector<std::vector<envi_iso::DecompResult>> all_results(n_masses);
            std::vector<std::vector<envi_iso::Distribution>> all_dists(n_masses);

#ifdef _OPENMP
            int max_threads = omp_get_num_procs();
            int actual_threads = (nthreads > 0) ? std::min(nthreads, max_threads) : 1;
#else
            int actual_threads = 1;
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(actual_threads) if(actual_threads > 1)
#endif
            for (size_t i = 0; i < n_masses; ++i) {
                double m = masses[i];
                auto local_res = envi_iso::decompose_mass_cpp(m, ppm, mzabs, decomp_elems, z, golden_rules, limit);

                std::vector<envi_iso::Distribution> local_dists;
                if (maxisotopes > 0) {
                    local_dists.reserve(local_res.size());
                    for (const auto& r : local_res) {
                        local_dists.push_back(envi_iso::calc_isotope_distribution(
                            r.counts, z, maxisotopes, resolution, fwhm));
                    }
                }

                all_results[i] = std::move(local_res);
                all_dists[i] = std::move(local_dists);
            }

            List final_out(n_masses);
            for (size_t i = 0; i < n_masses; ++i) {
                final_out[i] = envi_iso::format_decomp_result_list(
                    all_results[i], z, maxisotopes, resolution, fwhm, &all_dists[i]);
            }

            return final_out;
        } catch (const std::exception& e) {
            std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
            has_err = true;
        }
    }
    if (has_err) Rf_error("%s", err_buf);
    return List();
}

//' @title Fast Check if Masses Have Valid Chemical Formulas using HORIZON
//' @description High-throughput boolean existence check determining whether each target m/z
//'   can correspond to at least one chemically valid formula under Seven Golden Rules.
//'   Uses early termination in DFS tree traversal for maximum speed.
//' @param masses Numeric vector of target m/z values.
//' @param ppm Relative tolerance in ppm (default: 10).
//' @param mzabs Absolute tolerance in Da (default: 0).
//' @param elements Allowed chemical elements.
//' @param minElements Minimum counts string.
//' @param maxElements Maximum counts string.
//' @param z Charge state (default: 1).
//' @param golden_rules Enforce Seven Golden Rules (default: TRUE).
//' @param nthreads OpenMP threads (default: 1).
//' @return Logical vector of length masses.
//' @keywords internal
// [[Rcpp::export]]
LogicalVector rcpp_check_formula_exist(
    NumericVector masses,
    double ppm = 10.0,
    double mzabs = 0.0,
    SEXP elements = R_NilValue,
    std::string minElements = "",
    std::string maxElements = "",
    int z = 1,
    bool golden_rules = true,
    int nthreads = 1
) {
    size_t n_masses = masses.size();
    if (n_masses == 0) return LogicalVector();

    char err_buf[512];
    bool has_err = false;
    {
        try {
            auto decomp_elems = setup_decomp_elements(elements, minElements, maxElements);
            size_t num_elems = decomp_elems.size();
            if (num_elems == 0) return LogicalVector(n_masses, false);

            std::vector<double> min_remain(num_elems, 0.0);
            std::vector<double> max_remain(num_elems, 0.0);
            for (int i = (int)num_elems - 1; i >= 0; --i) {
                double mn = decomp_elems[i].min_count * decomp_elems[i].mass;
                double mx = decomp_elems[i].max_count * decomp_elems[i].mass;
                if (i == (int)num_elems - 1) {
                    min_remain[i] = mn;
                    max_remain[i] = mx;
                } else {
                    min_remain[i] = min_remain[i + 1] + mn;
                    max_remain[i] = max_remain[i + 1] + mx;
                }
            }

            LogicalVector out(n_masses);

#ifdef _OPENMP
            int max_threads = omp_get_num_procs();
            int actual_threads = (nthreads > 0) ? std::min(nthreads, max_threads) : 1;
#else
            int actual_threads = 1;
#endif

#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(actual_threads) if(actual_threads > 1)
#endif
            for (size_t i = 0; i < n_masses; ++i) {
                double m = masses[i];
                double tol = mzabs + (ppm * 1e-6 * m);
                double target_neutral_mass = m;
                if (z != 0) {
                    target_neutral_mass = m * std::abs(z) + z * envi_iso::ELECTRON_MASS;
                    tol *= std::abs(z);
                }

                std::vector<int> cur_counts(num_elems, 0);
                bool found = envi_iso::dfs_has_valid_formula(
                    0, target_neutral_mass, decomp_elems, cur_counts, tol,
                    min_remain, max_remain, z, golden_rules
                );
                out[i] = found;
            }

            return out;
        } catch (const std::exception& e) {
            std::snprintf(err_buf, sizeof(err_buf), "%s", e.what());
            has_err = true;
        }
    }
    if (has_err) Rf_error("%s", err_buf);
    return LogicalVector();
}
