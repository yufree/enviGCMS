/**
 * HORIZON: Heavy-first Ordered Recursive Inference with Zero-loop Optimal Navigation
 * Standalone Header-Only C++17 Core Library for First-Principles Mass Spectrometry Curation
 *
 * Zero external dependencies (Standard C++17 STL + optional OpenMP).
 * Can be embedded directly in C/C++ applications, compiled into the standalone
 * `horizon` CLI and `libhorizon` shared library (for Python/Rust/Nextflow),
 * or linked via Rcpp inside the `enviGCMS` R package.
 */

#ifndef HORIZON_CORE_HPP
#define HORIZON_CORE_HPP

#include <string>
#include <vector>
#include <map>
#include <cmath>
#include <algorithm>
#include <sstream>
#include <cctype>
#include <stdexcept>
#include <fstream>
#include <iomanip>
#include <numeric>
#include <limits>
#include <unordered_map>

#ifdef _OPENMP
#include <omp.h>
#endif

namespace envi_iso {

// Electron rest mass in Da
const double ELECTRON_MASS = 0.000548579909;

struct Isotope {
    int offset;       // nominal mass offset from monoisotopic peak (0, 1, 2, ...)
    double mass;      // exact mass of this isotope
    double abundance; // fractional abundance (sums to 1 across isotopes of element)
};

struct ElementInfo {
    std::string symbol;
    int nominal_mass;
    double exact_mass;
    int valence;
    std::vector<Isotope> isotopes;
};

struct AdductMode {
    std::string label;
    double delta;
    int charge;
};

// Built-in singly-charged adduct and radical ionization modes
inline const std::map<std::string, AdductMode>& get_adduct_table() {
    static std::map<std::string, AdductMode> adducts;
    if (adducts.empty()) {
        adducts["[M]+"]        = {"[M]+",        -0.00054858,  1};
        adducts["[M]-"]        = {"[M]-",         0.00054858, -1};
        adducts["[M-CH3]+"]    = {"[M-CH3]+",   -15.02402400,  1};
        adducts["[M+H]+"]      = {"[M+H]+",       1.00727600,  1};
        adducts["[M+Na]+"]     = {"[M+Na]+",     22.98922100,  1};
        adducts["[M+NH4]+"]    = {"[M+NH4]+",    18.03382600,  1};
        adducts["[M+K]+"]      = {"[M+K]+",      38.96315800,  1};
        adducts["[M+H-H2O]+"]  = {"[M+H-H2O]+", -17.00328800,  1};
        adducts["[M-H]-"]      = {"[M-H]-",      -1.00727600, -1};
        adducts["[M+Cl]-"]     = {"[M+Cl]-",     34.96940100, -1};
        adducts["[M+HCOO]-"]   = {"[M+HCOO]-",   44.99820300, -1};
        adducts["[M+CH3COO]-"] = {"[M+CH3COO]-", 59.01385300, -1};
    }
    return adducts;
}

inline AdductMode resolve_adduct(const std::string& adduct_str) {
    const auto& table = get_adduct_table();
    auto it = table.find(adduct_str);
    if (it != table.end()) return it->second;
    throw std::invalid_argument("Unknown adduct '" + adduct_str + "'");
}

// Periodic table with IUPAC atomic masses, isotopic abundances, and valences
inline const std::map<std::string, ElementInfo>& get_element_table() {
    static std::map<std::string, ElementInfo> table;
    if (table.empty()) {
        table["H"]  = {"H",  1,   1.007825032, 1, {{0, 1.007825032, 0.999885}, {1, 2.014101778, 0.000115}}};
        table["D"]  = {"D",  2,   2.014101778, 1, {{0, 2.014101778, 1.0}}};
        table["He"] = {"He", 4,   4.002603254, 0, {{0, 4.002603254, 1.0}}};
        table["Li"] = {"Li", 7,   7.016004550, 1, {{-1, 6.015122795, 0.0759}, {0, 7.016004550, 0.9241}}};
        table["Be"] = {"Be", 9,   9.012182200, 2, {{0, 9.012182200, 1.0}}};
        table["B"]  = {"B",  11, 11.009305400, 3, {{-1, 10.0129370, 0.199}, {0, 11.009305400, 0.801}}};
        table["C"]  = {"C",  12, 12.000000000, 4, {{0, 12.000000000, 0.9893}, {1, 13.003354838, 0.0107}}};
        table["N"]  = {"N",  14, 14.003074004, 3, {{0, 14.003074004, 0.99632}, {1, 15.000108898, 0.00368}}};
        table["O"]  = {"O",  16, 15.994914620, 2, {{0, 15.994914620, 0.99757}, {1, 16.999131756, 0.00038}, {2, 17.9991610, 0.00205}}};
        table["F"]  = {"F",  19, 18.998403200, 1, {{0, 18.998403200, 1.0}}};
        table["Ne"] = {"Ne", 20, 19.992440175, 0, {{0, 19.992440175, 0.9048}, {1, 20.99384668, 0.0027}, {2, 21.99138511, 0.0925}}};
        table["Na"] = {"Na", 23, 22.989769282, 1, {{0, 22.989769282, 1.0}}};
        table["Mg"] = {"Mg", 24, 23.985041700, 2, {{0, 23.985041700, 0.7899}, {1, 24.98583692, 0.1000}, {2, 25.98259293, 0.1101}}};
        table["Al"] = {"Al", 27, 26.981538630, 3, {{0, 26.981538630, 1.0}}};
        table["Si"] = {"Si", 28, 27.976926533, 4, {{0, 27.976926533, 0.92223}, {1, 28.97649470, 0.04685}, {2, 29.9737702, 0.03092}}};
        table["P"]  = {"P",  31, 30.973761998, 5, {{0, 30.973761998, 1.0}}};
        table["S"]  = {"S",  32, 31.972071000, 6, {{0, 31.972071000, 0.9499}, {1, 32.97145876, 0.0075}, {2, 33.96786690, 0.0425}, {4, 35.96708076, 0.0001}}};
        table["Cl"] = {"Cl", 35, 34.968852680, 1, {{0, 34.968852680, 0.7578}, {2, 36.96590260, 0.2422}}};
        table["Ar"] = {"Ar", 40, 39.962383122, 0, {{-4, 35.9675451, 0.003365}, {-2, 37.9627324, 0.000632}, {0, 39.962383122, 0.996003}}};
        table["K"]  = {"K",  39, 38.963706680, 1, {{0, 38.963706680, 0.932581}, {1, 39.9639984, 0.000117}, {2, 40.96182576, 0.067302}}};
        table["Ca"] = {"Ca", 40, 39.962590980, 2, {{0, 39.962590980, 0.96941}, {2, 41.9586180, 0.00647}, {3, 42.9587666, 0.00135}, {4, 43.9554818, 0.02086}}};
        table["Sc"] = {"Sc", 45, 44.955911900, 3, {{0, 44.955911900, 1.0}}};
        table["Ti"] = {"Ti", 48, 47.947946300, 4, {{-2, 45.9526316, 0.0825}, {-1, 46.9517631, 0.0744}, {0, 47.9479463, 0.7372}, {1, 48.9478700, 0.0541}, {2, 49.9447912, 0.0518}}};
        table["V"]  = {"V",  51, 50.943959500, 5, {{-1, 49.9471585, 0.0025}, {0, 50.9439595, 0.9975}}};
        table["Cr"] = {"Cr", 52, 51.940507500, 3, {{-2, 49.9460442, 0.04345}, {0, 51.9405075, 0.83789}, {1, 52.9406494, 0.09501}, {2, 53.9388804, 0.02365}}};
        table["Mn"] = {"Mn", 55, 54.938045100, 2, {{0, 54.938045100, 1.0}}};
        table["Fe"] = {"Fe", 56, 55.934937500, 3, {{-2, 53.9396105, 0.05845}, {0, 55.9349375, 0.91754}, {1, 56.9353940, 0.02119}, {2, 57.9332762, 0.00282}}};
        table["Co"] = {"Co", 59, 58.933195000, 2, {{0, 58.933195000, 1.0}}};
        table["Ni"] = {"Ni", 58, 57.935342900, 2, {{0, 57.9353429, 0.68077}, {2, 59.9307864, 0.26223}, {3, 60.9310560, 0.01140}, {4, 61.9283451, 0.03634}, {6, 63.9279660, 0.00926}}};
        table["Cu"] = {"Cu", 63, 62.929601100, 2, {{0, 62.9296011, 0.6917}, {2, 64.9277895, 0.3083}}};
        table["Zn"] = {"Zn", 64, 63.929142200, 2, {{0, 63.9291422, 0.4917}, {2, 65.9260334, 0.2773}, {3, 66.9271273, 0.0404}, {4, 67.9248442, 0.1845}, {6, 69.9253193, 0.0061}}};
        table["Ga"] = {"Ga", 69, 68.925573600, 3, {{0, 68.9255736, 0.60108}, {2, 70.9247013, 0.39892}}};
        table["Ge"] = {"Ge", 74, 73.921177800, 4, {{-4, 69.9242474, 0.2084}, {-2, 71.9220758, 0.2754}, {-1, 72.9234589, 0.0773}, {0, 73.9211778, 0.3628}, {2, 75.9214026, 0.0761}}};
        table["As"] = {"As", 75, 74.921596500, 3, {{0, 74.921596500, 1.0}}};
        table["Se"] = {"Se", 80, 79.916521300, 2, {{-6, 73.9224764, 0.0089}, {-4, 75.9192136, 0.0937}, {-3, 76.9199140, 0.0763}, {-2, 77.9173091, 0.2377}, {0, 79.9165213, 0.4961}, {2, 81.9166994, 0.0873}}};
        table["Br"] = {"Br", 79, 78.918337100, 1, {{0, 78.9183371, 0.5069}, {2, 80.9162906, 0.4931}}};
        table["Kr"] = {"Kr", 84, 83.911507000, 0, {{-6, 77.9203648, 0.0035}, {-4, 79.9163790, 0.0228}, {-2, 81.9134836, 0.1158}, {-1, 82.9141360, 0.1149}, {0, 83.911507, 0.5700}, {2, 85.9106107, 0.1730}}};
        table["Rb"] = {"Rb", 85, 84.911789738, 1, {{0, 84.911789738, 0.7217}, {2, 86.909180527, 0.2783}}};
        table["Sr"] = {"Sr", 88, 87.905612100, 2, {{-4, 83.913425, 0.0056}, {-2, 85.9092602, 0.0986}, {-1, 86.9088771, 0.0700}, {0, 87.9056121, 0.8258}}};
        table["Mo"] = {"Mo", 98, 97.905408200, 6, {{-6, 91.906811, 0.1484}, {-4, 93.9050883, 0.0925}, {-3, 94.9058421, 0.1592}, {-2, 95.9046795, 0.1668}, {-1, 96.9060216, 0.0955}, {0, 97.9054082, 0.2413}, {2, 99.907477, 0.0963}}};
        table["Ag"] = {"Ag", 107, 106.905097, 1, {{0, 106.905097, 0.51839}, {2, 108.904752, 0.48161}}};
        table["Cd"] = {"Cd", 114, 113.9033585, 2, {{-8, 105.906459, 0.0125}, {-6, 107.904184, 0.0089}, {-4, 109.903002, 0.1249}, {-3, 110.904178, 0.1280}, {-2, 111.9027578, 0.2413}, {-1, 112.9044017, 0.1222}, {0, 113.9033585, 0.2873}, {2, 115.904756, 0.0749}}};
        table["In"] = {"In", 115, 114.903878, 3, {{-2, 112.904058, 0.0429}, {0, 114.903878, 0.9571}}};
        table["Sn"] = {"Sn", 120, 119.9021947, 4, {{-8, 111.904818, 0.0097}, {-6, 113.902779, 0.0066}, {-5, 114.903342, 0.0034}, {-4, 115.901741, 0.1454}, {-3, 116.902952, 0.0768}, {-2, 117.901603, 0.2422}, {-1, 118.903308, 0.0859}, {0, 119.9021947, 0.3258}, {2, 121.904699, 0.0463}, {4, 123.9052739, 0.0579}}};
        table["Sb"] = {"Sb", 121, 120.9038157, 3, {{0, 120.9038157, 0.5721}, {2, 122.904214, 0.4279}}};
        table["Te"] = {"Te", 130, 129.9062244, 2, {{-10, 119.90402, 0.0009}, {-8, 121.9030439, 0.0255}, {-7, 122.9042700, 0.0089}, {-6, 123.9028179, 0.0474}, {-5, 124.9044307, 0.0707}, {-4, 125.9033117, 0.1884}, {-2, 127.9044631, 0.3174}, {0, 129.9062244, 0.3408}}};
        table["I"]  = {"I",  127, 126.904473, 1, {{0, 126.904473, 1.0}}};
        table["Cs"] = {"Cs", 133, 132.905451933, 1, {{0, 132.905451933, 1.0}}};
        table["Ba"] = {"Ba", 138, 137.9052472, 2, {{-8, 129.9063208, 0.00106}, {-6, 131.9050613, 0.00101}, {-4, 133.9045084, 0.02417}, {-3, 134.9056886, 0.06592}, {-2, 135.9045759, 0.07854}, {-1, 136.9058274, 0.1123}, {0, 137.9052472, 0.71698}}};
        table["Pt"] = {"Pt", 195, 194.9647911, 4, {{-5, 189.959932, 0.00012}, {-3, 191.9610380, 0.00782}, {-1, 193.9626803, 0.32967}, {0, 194.9647911, 0.33832}, {1, 195.9649514, 0.25242}, {3, 197.967893, 0.07163}}};
        table["Au"] = {"Au", 197, 196.9665687, 1, {{0, 196.9665687, 1.0}}};
        table["Hg"] = {"Hg", 202, 201.9706430, 2, {{-6, 195.965833, 0.0015}, {-4, 197.9667690, 0.0997}, {-3, 198.9682799, 0.1687}, {-2, 199.9683260, 0.2310}, {-1, 200.9703023, 0.1318}, {0, 201.9706430, 0.2986}, {2, 203.9734939, 0.0687}}};
        table["Pb"] = {"Pb", 208, 207.9766521, 2, {{-4, 203.9730436, 0.014}, {-2, 205.9744653, 0.241}, {-1, 206.9758969, 0.221}, {0, 207.9766521, 0.524}}};
        table["Bi"] = {"Bi", 209, 208.9803987, 3, {{0, 208.9803987, 1.0}}};
    }
    return table;
}

inline void validate_element_names(const std::map<std::string, int>& counts, const std::string& context) {
    const auto& table = get_element_table();
    for (const auto& p : counts) {
        if (table.find(p.first) == table.end()) {
            throw std::invalid_argument("Unknown element '" + p.first + "' in " + context +
                                        "; it is not in the built-in element table");
        }
    }
}

inline std::map<std::string, int> parse_formula(const std::string& formula, int& out_charge) {
    std::map<std::string, int> counts;
    out_charge = 0;
    size_t n = formula.size();
    if (n == 0) return counts;

    size_t end_idx = n;
    if (formula.back() == '+' || formula.back() == '-') {
        char sgn = formula.back();
        end_idx--;
        int mult = 1;
        out_charge = (sgn == '+') ? mult : -mult;
    } else {
        size_t p = n - 1;
        while (p > 0 && std::isdigit(static_cast<unsigned char>(formula[p]))) p--;
        if (p < n - 1 && (formula[p] == '+' || formula[p] == '-')) {
            int val = std::stoi(formula.substr(p + 1));
            out_charge = (formula[p] == '+') ? val : -val;
            end_idx = p;
        }
    }

    for (size_t k = 0; k < end_idx; ++k) {
        unsigned char ch = static_cast<unsigned char>(formula[k]);
        if (!(std::isalnum(ch) || formula[k] == ' ')) {
            throw std::invalid_argument("Invalid character '" + std::string(1, formula[k]) +
                                        "' at position " + std::to_string(k + 1) +
                                        " of formula '" + formula + "'");
        }
    }

    size_t i = 0;
    while (i < end_idx) {
        if (formula[i] == ' ') {
            i++;
            continue;
        }
        if (!std::isupper(static_cast<unsigned char>(formula[i]))) {
            throw std::invalid_argument("Unexpected character '" + std::string(1, formula[i]) +
                                        "' at position " + std::to_string(i + 1) +
                                        " of formula '" + formula +
                                        "'; element symbols must start with an uppercase letter");
        }
        std::string elem(1, formula[i]);
        i++;
        if (i < end_idx && std::islower(static_cast<unsigned char>(formula[i]))) {
            elem += formula[i];
            i++;
        }
        int count = 0;
        bool has_digits = false;
        while (i < end_idx && std::isdigit(static_cast<unsigned char>(formula[i]))) {
            has_digits = true;
            count = count * 10 + (formula[i] - '0');
            i++;
        }
        if (!has_digits) {
            count = 1;
        }
        counts[elem] += count;
    }
    return counts;
}

inline std::string format_formula(const std::map<std::string, int>& counts) {
    std::stringstream ss;
    bool has_c = (counts.count("C") && counts.at("C") > 0);

    if (has_c) {
        ss << "C";
        if (counts.at("C") > 1) ss << counts.at("C");
        if (counts.count("H") && counts.at("H") > 0) {
            ss << "H";
            if (counts.at("H") > 1) ss << counts.at("H");
        }
        for (const auto& pair : counts) {
            if (pair.first == "C" || pair.first == "H") continue;
            if (pair.second > 0) {
                ss << pair.first;
                if (pair.second > 1) ss << pair.second;
            }
        }
    } else {
        for (const auto& pair : counts) {
            if (pair.second > 0) {
                ss << pair.first;
                if (pair.second > 1) ss << pair.second;
            }
        }
    }
    return ss.str();
}

inline double calc_exact_mass(const std::map<std::string, int>& counts, int z = 0) {
    double total = 0.0;
    const auto& table = get_element_table();
    for (const auto& pair : counts) {
        auto it = table.find(pair.first);
        if (it != table.end()) {
            total += it->second.exact_mass * pair.second;
        }
    }
    if (z != 0) {
        total = (total - z * ELECTRON_MASS) / std::abs(z);
    }
    return total;
}

inline double calc_dbe(const std::map<std::string, int>& counts) {
    int c = counts.count("C") ? counts.at("C") : 0;
    int si = counts.count("Si") ? counts.at("Si") : 0;
    int h = counts.count("H") ? counts.at("H") : 0;
    int f = counts.count("F") ? counts.at("F") : 0;
    int cl = counts.count("Cl") ? counts.at("Cl") : 0;
    int br = counts.count("Br") ? counts.at("Br") : 0;
    int i_cnt = counts.count("I") ? counts.at("I") : 0;
    int na = counts.count("Na") ? counts.at("Na") : 0;
    int k = counts.count("K") ? counts.at("K") : 0;
    int li = counts.count("Li") ? counts.at("Li") : 0;
    int n = counts.count("N") ? counts.at("N") : 0;
    int p = counts.count("P") ? counts.at("P") : 0;
    return 1.0 + c + si - 0.5 * (h + f + cl + br + i_cnt + na + k + li) + 0.5 * (n + p);
}

inline char calc_parity(double nominal_mass, int n_count, int charge) {
    bool masseven = (static_cast<long long>(std::round(nominal_mass)) % 2 == 0);
    bool nitrogeneven = (n_count % 2 == 0);
    bool chargeeven = (std::abs(charge) % 2 == 0);
    return (masseven ^ nitrogeneven ^ chargeeven) ? 'e' : 'o';
}

inline bool is_valid_nitrogen_rule(double nominal_mass, int n_count, int charge, bool radical = false) {
    bool massodd = (static_cast<long long>(std::round(nominal_mass)) % 2 != 0);
    bool masseven = !massodd;
    bool nitrogenodd = (n_count % 2 != 0);
    bool nitrogeneven = !nitrogenodd;
    int eff_z = radical ? 0 : std::abs(charge);
    bool zodd = (eff_z % 2 != 0);
    bool zeven = !zodd;

    return (zeven && masseven && nitrogeneven) ||
           (zeven && massodd && nitrogenodd)   ||
           (zodd && masseven && nitrogenodd)   ||
           (zodd && massodd && nitrogeneven);
}

inline bool check_senior_rules(const std::map<std::string, int>& counts, int charge, bool radical = false) {
    if (counts.empty()) return false;
    int sum_valence = 0;
    int max_valence = 0;
    int total_atoms = 0;

    const auto& table = get_element_table();

    for (const auto& pair : counts) {
        if (pair.second <= 0) continue;
        int v = 1;
        auto it = table.find(pair.first);
        if (it != table.end()) {
            v = it->second.valence;
        }
        sum_valence += v * pair.second;
        if (v > max_valence) max_valence = v;
        total_atoms += pair.second;
    }

    if (total_atoms <= 1) return true;

    if (sum_valence < 2 * max_valence) return false;

    int eff_z = radical ? 0 : std::abs(charge);
    int effective_val = sum_valence - eff_z;
    if (effective_val % 2 != 0) return false;

    if (sum_valence + eff_z < 2 * (total_atoms - 1)) return false;

    return true;
}

inline bool check_hc_ratio(int h_count, int c_count, double min_hc = 0.1, double max_hc = 6.0) {
    if (c_count <= 0) return true;
    double hc = static_cast<double>(h_count) / c_count;
    return (hc >= min_hc && hc <= max_hc);
}

inline bool check_heteroatom_ratios(const std::map<std::string, int>& counts,
                                    double max_nc = 4.0, double max_oc = 3.0,
                                    double max_pc = 2.0, double max_sc = 3.0,
                                    double max_haloc = 4.0) {
    int c = counts.count("C") ? counts.at("C") : 0;
    if (c <= 0) return true;

    int n = counts.count("N") ? counts.at("N") : 0;
    int o = counts.count("O") ? counts.at("O") : 0;
    int p = counts.count("P") ? counts.at("P") : 0;
    int s = counts.count("S") ? counts.at("S") : 0;
    int halo = (counts.count("F") ? counts.at("F") : 0) +
               (counts.count("Cl") ? counts.at("Cl") : 0) +
               (counts.count("Br") ? counts.at("Br") : 0) +
               (counts.count("I") ? counts.at("I") : 0);
    int alkali = (counts.count("Na") ? counts.at("Na") : 0) +
                 (counts.count("K") ? counts.at("K") : 0) +
                 (counts.count("Li") ? counts.at("Li") : 0);

    if (static_cast<double>(n) / c > max_nc) return false;
    if (static_cast<double>(o) / c > max_oc) return false;
    if (static_cast<double>(p) / c > max_pc) return false;
    if (static_cast<double>(s) / c > max_sc) return false;
    if (static_cast<double>(halo) / c > max_haloc) return false;
    if (static_cast<double>(alkali) / c > 1.0) return false;
    if (alkali > 2) return false;
    if ((p + s) > 0 && static_cast<double>(p + s + halo + alkali) / c > 2.0) return false;
    if ((p + s) >= 4 && (p + s + halo + alkali) > c) return false;

    return true;
}

inline bool check_seven_golden_rules(
    const std::map<std::string, int>& counts,
    double dbe,
    int charge,
    bool radical = false,
    bool senior_check = true,
    bool hc_check = true,
    bool hetero_check = true,
    double min_hc = 0.1,
    double max_hc = 6.0,
    double max_dbe = 40.0
) {
    int halo = (counts.count("F") ? counts.at("F") : 0) +
               (counts.count("Cl") ? counts.at("Cl") : 0) +
               (counts.count("Br") ? counts.at("Br") : 0) +
               (counts.count("I") ? counts.at("I") : 0);
    int alkali = (counts.count("Na") ? counts.at("Na") : 0) +
                 (counts.count("K") ? counts.at("K") : 0) +
                 (counts.count("Li") ? counts.at("Li") : 0);
    if (charge < 0 && alkali > 0) return false;
    if (charge > 0 && alkali > charge) return false;

    double min_dbe = -0.5;
    if (radical) {
        min_dbe = 0.0;
    } else if (charge > 0) {
        min_dbe = -0.5 * charge;
    } else if (charge < 0) {
        min_dbe = (halo > 0) ? (-0.5 * std::abs(charge)) : 0.0;
    }
    if (dbe < min_dbe || dbe > max_dbe) return false;
    if (senior_check && !check_senior_rules(counts, charge, radical)) return false;
    if (hc_check) {
        int h = counts.count("H") ? counts.at("H") : 0;
        int c = counts.count("C") ? counts.at("C") : 0;
        if (!check_hc_ratio(h, c, min_hc, max_hc)) return false;
    }
    if (hetero_check && !check_heteroatom_ratios(counts)) return false;
    return true;
}

// ----------------------------------------------------------------------------
// Isotopic distribution and Instrument Resolution peak merging
// ----------------------------------------------------------------------------

struct Distribution {
    std::vector<double> masses;
    std::vector<double> abundances;
};

inline Distribution convolve_distributions(const Distribution& d1, const Distribution& d2, size_t max_size = 25) {
    if (d1.abundances.empty()) return d2;
    if (d2.abundances.empty()) return d1;

    size_t sz1 = d1.abundances.size();
    size_t sz2 = d2.abundances.size();
    size_t out_sz = std::min(sz1 + sz2 - 1, max_size);

    Distribution out;
    out.masses.assign(out_sz, 0.0);
    out.abundances.assign(out_sz, 0.0);

    for (size_t i = 0; i < sz1; ++i) {
        if (d1.abundances[i] <= 0.0) continue;
        for (size_t j = 0; j < sz2; ++j) {
            size_t k = i + j;
            if (k >= out_sz) continue;
            double prob = d1.abundances[i] * d2.abundances[j];
            if (prob <= 0.0) continue;
            double m = d1.masses[i] + d2.masses[j];
            out.masses[k] += prob * m;
            out.abundances[k] += prob;
        }
    }

    for (size_t k = 0; k < out_sz; ++k) {
        if (out.abundances[k] > 0.0) {
            out.masses[k] /= out.abundances[k];
        }
    }
    return out;
}

inline Distribution apply_resolution_filter(const Distribution& raw, double resolution = 0.0, double fwhm = 0.0) {
    if (raw.masses.size() <= 1) return raw;

    double effective_fwhm = fwhm;
    if (effective_fwhm <= 0.0 && resolution > 0.0 && !raw.masses.empty()) {
        effective_fwhm = raw.masses[0] / resolution;
    }
    if (effective_fwhm <= 0.0) return raw;

    Distribution merged;
    size_t n = raw.masses.size();
    size_t i = 0;
    while (i < n) {
        double w_mass = raw.masses[i] * raw.abundances[i];
        double sum_ab = raw.abundances[i];
        size_t j = i + 1;
        while (j < n && (raw.masses[j] - raw.masses[j - 1]) <= effective_fwhm) {
            w_mass += raw.masses[j] * raw.abundances[j];
            sum_ab += raw.abundances[j];
            j++;
        }
        double centroid = (sum_ab > 0.0) ? (w_mass / sum_ab) : raw.masses[i];
        merged.masses.push_back(centroid);
        merged.abundances.push_back(sum_ab);
        i = j;
    }
    return merged;
}

inline Distribution calc_isotope_distribution(
    const std::map<std::string, int>& counts,
    int z = 0,
    size_t max_isotopes = 20,
    double resolution = 0.0,
    double fwhm = 0.0
) {
    if (max_isotopes == 0 || max_isotopes > 1000000u) {
        return Distribution();
    }

    const auto& table = get_element_table();
    Distribution current;
    current.masses = {0.0};
    current.abundances = {1.0};

    bool has_neg_offset = false;
    for (const auto& pair : counts) {
        if (pair.second <= 0) continue;
        auto it = table.find(pair.first);
        if (it == table.end()) continue;
        for (const auto& iso : it->second.isotopes) {
            if (iso.offset < 0) {
                has_neg_offset = true;
                break;
            }
        }
        if (has_neg_offset) break;
    }
    size_t conv_cap = has_neg_offset
        ? std::max(2 * static_cast<size_t>(max_isotopes), static_cast<size_t>(48))
        : std::max(static_cast<size_t>(max_isotopes), static_cast<size_t>(4));

    for (const auto& pair : counts) {
        const std::string& elem = pair.first;
        int count = pair.second;
        if (count <= 0) continue;

        auto it = table.find(elem);
        if (it == table.end()) continue;

        const auto& iso_list = it->second.isotopes;
        int min_off = 0, max_off = 0;
        for (const auto& iso : iso_list) {
            if (iso.offset < min_off) min_off = iso.offset;
            if (iso.offset > max_off) max_off = iso.offset;
        }
        int shift = -min_off;
        size_t elem_sz = max_off + shift + 1;

        Distribution elem_dist;
        elem_dist.masses.assign(elem_sz, 0.0);
        elem_dist.abundances.assign(elem_sz, 0.0);
        for (const auto& iso : iso_list) {
            size_t pos = iso.offset + shift;
            if (pos < elem_sz) {
                elem_dist.masses[pos] = iso.mass;
                elem_dist.abundances[pos] = iso.abundance;
            }
        }

        Distribution power_dist = elem_dist;
        int p = count;
        while (p > 0) {
            if (p & 1) {
                current = convolve_distributions(current, power_dist, conv_cap);
            }
            p >>= 1;
            if (p > 0) {
                power_dist = convolve_distributions(power_dist, power_dist, conv_cap);
            }
        }
    }

    if (z != 0) {
        for (size_t i = 0; i < current.masses.size(); ++i) {
            current.masses[i] = (current.masses[i] - z * ELECTRON_MASS) / std::abs(z);
        }
    }

    if (resolution > 0.0 || fwhm > 0.0) {
        current = apply_resolution_filter(current, resolution, fwhm);
    }

    std::vector<size_t> keep;
    keep.reserve(current.abundances.size());
    for (size_t i = 0; i < current.abundances.size(); ++i) {
        if (current.abundances[i] > 0.0) keep.push_back(i);
    }
    if (keep.size() > max_isotopes) {
        std::partial_sort(keep.begin(), keep.begin() + max_isotopes, keep.end(),
                          [&current](size_t a, size_t b) {
                              return current.abundances[a] > current.abundances[b];
                          });
        keep.resize(max_isotopes);
    }
    std::sort(keep.begin(), keep.end(),
              [&current](size_t a, size_t b) {
                  return current.masses[a] < current.masses[b];
              });

    Distribution out;
    out.masses.reserve(keep.size());
    out.abundances.reserve(keep.size());
    double sum = 0.0;
    for (size_t i : keep) {
        out.masses.push_back(current.masses[i]);
        out.abundances.push_back(current.abundances[i]);
        sum += current.abundances[i];
    }
    if (sum > 0.0) {
        for (double& a : out.abundances) a /= sum;
    }

    return out;
}

struct IsotopeScoreResult {
    double cosine;
    double weighted_cosine;
    double log_likelihood;
    int matched_peaks;
};

inline IsotopeScoreResult score_isotopes_cpp(
    const std::vector<double>& obs_mz,
    const std::vector<double>& obs_int,
    const std::vector<double>& theo_mz,
    const std::vector<double>& theo_int,
    double tolerance = 0.005,
    bool ppm = false
) {
    size_t n_obs = obs_mz.size();
    size_t n_theo = theo_mz.size();
    if (n_obs == 0 || n_theo == 0) {
        return {0.0, 0.0, -1e6, 0};
    }

    std::vector<double> norm_theo(n_theo, 0.0);
    double sum_t = 0.0;
    for (size_t i = 0; i < n_theo; ++i) sum_t += theo_int[i];
    if (sum_t > 0) {
        for (size_t i = 0; i < n_theo; ++i) norm_theo[i] = theo_int[i] / sum_t;
    }

    std::vector<double> aligned_obs(n_theo, 0.0);
    int matched_count = 0;
    double sum_aligned = 0.0;

    for (size_t j = 0; j < n_theo; ++j) {
        double tm = theo_mz[j];
        double tol = ppm ? (tm * tolerance * 1e-6) : tolerance;
        double best_diff = tol + 1.0;
        int best_idx = -1;

        for (size_t i = 0; i < n_obs; ++i) {
            double diff = std::abs(obs_mz[i] - tm);
            if (diff <= tol && diff < best_diff) {
                best_diff = diff;
                best_idx = static_cast<int>(i);
            }
        }

        if (best_idx >= 0) {
            double raw_i = std::max(0.0, obs_int[best_idx]);
            aligned_obs[j] = raw_i;
            sum_aligned += raw_i;
            matched_count++;
        }
    }

    if (sum_aligned > 0.0) {
        for (size_t j = 0; j < n_theo; ++j) {
            aligned_obs[j] /= sum_aligned;
        }
    }

    double dot_prod = 0.0, norm_o_sq = 0.0, norm_t_sq = 0.0;
    double w_dot_prod = 0.0, w_norm_o_sq = 0.0, w_norm_t_sq = 0.0;
    double log_lik = 0.0;

    for (size_t j = 0; j < n_theo; ++j) {
        double o = aligned_obs[j];
        double t = norm_theo[j];
        double m = theo_mz[j];

        dot_prod += o * t;
        norm_o_sq += o * o;
        norm_t_sq += t * t;

        double wo = std::sqrt(std::max(0.0, o)) * std::sqrt(m);
        double wt = std::sqrt(std::max(0.0, t)) * std::sqrt(m);
        w_dot_prod += wo * wt;
        w_norm_o_sq += wo * wo;
        w_norm_t_sq += wt * wt;

        if (o > 0) {
            log_lik += o * std::log(std::max(1e-10, t));
        }
    }

    double cosine = (norm_o_sq > 0 && norm_t_sq > 0) ? (dot_prod / (std::sqrt(norm_o_sq) * std::sqrt(norm_t_sq))) : 0.0;
    double w_cosine = (w_norm_o_sq > 0 && w_norm_t_sq > 0) ? (w_dot_prod / (std::sqrt(w_norm_o_sq) * std::sqrt(w_norm_t_sq))) : 0.0;

    return {cosine, w_cosine, log_lik, matched_count};
}

// ----------------------------------------------------------------------------
// Decomposition engine
// ----------------------------------------------------------------------------

struct DecompElement {
    std::string symbol;
    double mass;
    int min_count;
    int max_count;
};

struct DecompResult {
    std::string formula;
    double exactmass;
    double score;
    std::string valid;
    std::string parity;
    double dbe;
    double hc_ratio;
    bool senior_rules;
    std::map<std::string, int> counts;
};

inline std::vector<DecompElement> build_decomp_elements(
    const std::vector<std::string>& elem_symbols_in,
    const std::string& minElements,
    const std::string& maxElements
) {
    std::map<std::string, int> min_bounds = {{"C", 0}, {"H", 0}, {"N", 0}, {"O", 0}, {"P", 0}, {"S", 0}};
    std::map<std::string, int> max_bounds = {{"C", 100}, {"H", 200}, {"N", 50}, {"O", 50}, {"P", 10}, {"S", 10}};

    if (!minElements.empty()) {
        int dummy_z = 0;
        auto parsed_min = parse_formula(minElements, dummy_z);
        validate_element_names(parsed_min, "minElements '" + minElements + "'");
        for (const auto& p : parsed_min) min_bounds[p.first] = p.second;
    }
    if (!maxElements.empty()) {
        int dummy_z = 0;
        auto parsed_max = parse_formula(maxElements, dummy_z);
        validate_element_names(parsed_max, "maxElements '" + maxElements + "'");
        for (const auto& p : parsed_max) max_bounds[p.first] = p.second;
    }

    std::vector<std::string> elem_symbols = elem_symbols_in;
    if (elem_symbols.empty()) {
        elem_symbols = {"C", "H", "N", "O", "P", "S"};
    }

    const auto& table = get_element_table();
    std::vector<DecompElement> decomp_elems;
    for (const auto& sym : elem_symbols) {
        auto it = table.find(sym);
        if (it != table.end()) {
            int mn = min_bounds.count(sym) ? min_bounds[sym] : 0;
            int mx = max_bounds.count(sym) ? max_bounds[sym] : 50;
            decomp_elems.push_back({sym, it->second.exact_mass, mn, mx});
        }
    }

    std::sort(decomp_elems.begin(), decomp_elems.end(), [](const DecompElement& a, const DecompElement& b) {
        if (a.symbol == "H") return false;
        if (b.symbol == "H") return true;
        return a.mass > b.mass;
    });

    return decomp_elems;
}

inline std::vector<DecompElement> build_decomp_elements_from_string(
    const std::string& elements_str,
    const std::string& minElements,
    const std::string& maxElements
) {
    std::vector<std::string> syms;
    if (!elements_str.empty()) {
        int dummy_z = 0;
        auto parsed = parse_formula(elements_str, dummy_z);
        validate_element_names(parsed, "elements '" + elements_str + "'");
        for (const auto& p : parsed) {
            if (std::find(syms.begin(), syms.end(), p.first) == syms.end()) {
                syms.push_back(p.first);
            }
        }
    }
    return build_decomp_elements(syms, minElements, maxElements);
}

inline void dfs_decompose(
    size_t idx,
    double rem_mass,
    const std::vector<DecompElement>& elems,
    std::vector<int>& cur_counts,
    double tol,
    std::vector<DecompResult>& results,
    const std::vector<double>& min_remain,
    const std::vector<double>& max_remain,
    int z,
    bool golden_rules = true,
    bool radical = false
) {
    if (idx == elems.size() - 1) {
        const auto& el = elems[idx];
        int c_min = std::max(el.min_count, static_cast<int>(std::ceil((rem_mass - tol - 1e-12) / el.mass)));
        int c_max = std::min(el.max_count, static_cast<int>(std::floor((rem_mass + tol + 1e-12) / el.mass)));
        for (int count = c_max; count >= c_min; --count) {
            double final_rem = rem_mass - count * el.mass;
            if (std::abs(final_rem) <= tol) {
                cur_counts[idx] = count;
                std::map<std::string, int> f_map;
                double nominal_mass = 0.0;
                int n_count = 0;
                const auto& table = get_element_table();
                for (size_t i = 0; i < elems.size(); ++i) {
                    if (cur_counts[i] > 0) {
                        f_map[elems[i].symbol] = cur_counts[i];
                    }
                    auto it = table.find(elems[i].symbol);
                    if (it != table.end()) {
                        nominal_mass += it->second.nominal_mass * cur_counts[i];
                    }
                    if (elems[i].symbol == "N") n_count = cur_counts[i];
                }

                double exact = calc_exact_mass(f_map, z);
                double dbe = calc_dbe(f_map);
                bool valid_n = is_valid_nitrogen_rule(nominal_mass, n_count, z, radical);
                char par = calc_parity(nominal_mass, n_count, radical ? 0 : z);

                int h_cnt = f_map.count("H") ? f_map["H"] : 0;
                int c_cnt = f_map.count("C") ? f_map["C"] : 0;
                double hc = (c_cnt > 0) ? (static_cast<double>(h_cnt) / c_cnt) : 0.0;
                bool senior_pass = check_senior_rules(f_map, z, radical);

                bool is_valid = false;
                if (golden_rules) {
                    is_valid = valid_n && check_seven_golden_rules(f_map, dbe, z, radical);
                } else {
                    is_valid = valid_n && (dbe >= (radical ? 0.0 : -0.5));
                }

                DecompResult res;
                res.formula = format_formula(f_map);
                res.exactmass = exact;
                res.score = 1.0;
                res.dbe = dbe;
                res.hc_ratio = hc;
                res.senior_rules = senior_pass;
                res.parity = std::string(1, par);
                res.valid = is_valid ? "Valid" : "Invalid";
                res.counts = f_map;
                results.push_back(res);
            }
        }
        return;
    }

    const auto& el = elems[idx];
    int start = el.max_count;
    int end = el.min_count;

    for (int c = start; c >= end; --c) {
        double new_rem = rem_mass - c * el.mass;
        if (new_rem < min_remain[idx + 1] - tol) continue;
        if (new_rem > max_remain[idx + 1] + tol) break;

        cur_counts[idx] = c;
        dfs_decompose(idx + 1, new_rem, elems, cur_counts, tol, results, min_remain, max_remain, z, golden_rules, radical);
    }
}

inline bool dfs_has_valid_formula(
    size_t idx,
    double rem_mass,
    const std::vector<DecompElement>& elems,
    std::vector<int>& cur_counts,
    double tol,
    const std::vector<double>& min_remain,
    const std::vector<double>& max_remain,
    int z,
    bool golden_rules = true,
    bool radical = false
) {
    if (idx == elems.size() - 1) {
        const auto& el = elems[idx];
        int c_min = std::max(el.min_count, static_cast<int>(std::ceil((rem_mass - tol - 1e-12) / el.mass)));
        int c_max = std::min(el.max_count, static_cast<int>(std::floor((rem_mass + tol + 1e-12) / el.mass)));
        for (int count = c_max; count >= c_min; --count) {
            double final_rem = rem_mass - count * el.mass;
            if (std::abs(final_rem) <= tol) {
                cur_counts[idx] = count;
                std::map<std::string, int> f_map;
                double nominal_mass = 0.0;
                int n_count = 0;
                const auto& table = get_element_table();
                for (size_t i = 0; i < elems.size(); ++i) {
                    if (cur_counts[i] > 0) {
                        f_map[elems[i].symbol] = cur_counts[i];
                    }
                    auto it = table.find(elems[i].symbol);
                    if (it != table.end()) {
                        nominal_mass += it->second.nominal_mass * cur_counts[i];
                    }
                    if (elems[i].symbol == "N") n_count = cur_counts[i];
                }

                double dbe = calc_dbe(f_map);
                bool valid_n = is_valid_nitrogen_rule(nominal_mass, n_count, z, radical);
                bool is_valid = false;
                if (golden_rules) {
                    is_valid = valid_n && check_seven_golden_rules(f_map, dbe, z, radical);
                } else {
                    is_valid = valid_n && (dbe >= (radical ? 0.0 : -0.5));
                }
                if (is_valid) return true;
            }
        }
        return false;
    }

    const auto& el = elems[idx];
    int start = el.max_count;
    int end = el.min_count;

    for (int c = start; c >= end; --c) {
        double new_rem = rem_mass - c * el.mass;
        if (new_rem < min_remain[idx + 1] - tol) continue;
        if (new_rem > max_remain[idx + 1] + tol) break;

        cur_counts[idx] = c;
        if (dfs_has_valid_formula(idx + 1, new_rem, elems, cur_counts, tol,
                                  min_remain, max_remain, z, golden_rules, radical)) {
            return true;
        }
    }
    return false;
}

inline std::vector<DecompResult> apply_limit(std::vector<DecompResult> results, int limit) {
    std::vector<DecompResult> valid_res, invalid_res;
    valid_res.reserve(results.size());
    invalid_res.reserve(results.size());
    for (auto& r : results) {
        if (r.valid == "Valid") valid_res.push_back(std::move(r));
        else invalid_res.push_back(std::move(r));
    }
    if (valid_res.size() > static_cast<size_t>(limit)) valid_res.resize(limit);
    if (invalid_res.size() > static_cast<size_t>(limit)) invalid_res.resize(limit);
    results.clear();
    results.reserve(valid_res.size() + invalid_res.size());
    for (auto& r : valid_res) results.push_back(std::move(r));
    for (auto& r : invalid_res) results.push_back(std::move(r));
    return results;
}

inline double calc_candidate_score(const DecompResult& r, double target_mz, double tol_mz) {
    double sigma = std::max(tol_mz * 0.5, 1e-6);
    double diff = std::abs(r.exactmass - target_mz);
    double s_mass = std::exp(-0.5 * (diff / sigma) * (diff / sigma));

    double s_chem = 1.0;
    int c = r.counts.count("C") ? r.counts.at("C") : 0;
    if (c > 0) {
        if (r.hc_ratio < 0.4 || r.hc_ratio > 3.1) s_chem *= 0.75;
        else if (r.hc_ratio < 0.7 || r.hc_ratio > 2.5) s_chem *= 0.92;

        int n = r.counts.count("N") ? r.counts.at("N") : 0;
        int o = r.counts.count("O") ? r.counts.at("O") : 0;
        int p = r.counts.count("P") ? r.counts.at("P") : 0;
        int s = r.counts.count("S") ? r.counts.at("S") : 0;
        int f = r.counts.count("F") ? r.counts.at("F") : 0;
        if (static_cast<double>(n) / c > 1.3) s_chem *= 0.85;
        if (static_cast<double>(o) / c > 1.2) s_chem *= 0.85;
        if (static_cast<double>(p) / c > 0.3) s_chem *= 0.85;
        if (static_cast<double>(s) / c > 0.8) s_chem *= 0.85;

        if (n > 4) s_chem *= std::pow(0.88, n - 4);
        if (p > 2) s_chem *= std::pow(0.85, p - 2);
        if (s > 2) s_chem *= std::pow(0.85, s - 2);
        if (f > 0 && static_cast<double>(f) / c < 0.8) {
            s_chem *= std::pow(0.85, std::min(f, 6));
        }
    }
    if (r.dbe > 20.0) s_chem *= 0.90;
    if (r.valid != "Valid") s_chem *= 0.20;

    return 0.85 * s_mass + 0.15 * s_chem;
}

inline std::vector<DecompResult> decompose_mass_cpp(
    double mass,
    double ppm,
    double mzabs,
    const std::vector<DecompElement>& decomp_elems,
    int z = 0,
    bool golden_rules = true,
    int limit = 0,
    bool radical = false
) {
    size_t num_elems = decomp_elems.size();
    if (num_elems == 0) return {};

    double tol = mzabs + (ppm * 1e-6 * mass);
    double target_neutral_mass = mass;
    if (z != 0) {
        target_neutral_mass = mass * std::abs(z) + z * ELECTRON_MASS;
        tol *= std::abs(z);
    }

    std::vector<double> min_remain(num_elems, 0.0);
    std::vector<double> max_remain(num_elems, 0.0);
    for (int i = static_cast<int>(num_elems) - 1; i >= 0; --i) {
        double mn = decomp_elems[i].min_count * decomp_elems[i].mass;
        double mx = decomp_elems[i].max_count * decomp_elems[i].mass;
        if (i == static_cast<int>(num_elems) - 1) {
            min_remain[i] = mn;
            max_remain[i] = mx;
        } else {
            min_remain[i] = min_remain[i + 1] + mn;
            max_remain[i] = max_remain[i + 1] + mx;
        }
    }

    std::vector<int> cur_counts(num_elems, 0);
    std::vector<DecompResult> results;
    dfs_decompose(
        0, target_neutral_mass, decomp_elems, cur_counts, tol, results,
        min_remain, max_remain, z, golden_rules, radical
    );

    double tol_mz = mzabs + (ppm * 1e-6 * mass);
    for (auto& r : results) {
        r.score = calc_candidate_score(r, mass, tol_mz);
    }

    std::sort(results.begin(), results.end(), [mass](const DecompResult& a, const DecompResult& b) {
        double da = std::abs(a.exactmass - mass);
        double db = std::abs(b.exactmass - mass);
        if (std::abs(da - db) > 1e-7) return da < db;
        return a.score > b.score;
    });

    if (limit > 0 && results.size() > static_cast<size_t>(limit)) {
        results = apply_limit(std::move(results), limit);
    }
    return results;
}

// ----------------------------------------------------------------------------
// Standalone Track 2: Sub-formula peak explanation & MGF spectral curation
// ----------------------------------------------------------------------------

inline double calc_formula_chem_prior(const std::string& formula) {
    int parsed_z = 0;
    auto counts = parse_formula(formula, parsed_z);
    double dbe = calc_dbe(counts);
    double nominal_mass = 0.0;
    int n_count = counts.count("N") ? counts.at("N") : 0;
    const auto& table = get_element_table();
    for (const auto& pair : counts) {
        auto it = table.find(pair.first);
        if (it != table.end()) nominal_mass += it->second.nominal_mass * pair.second;
    }
    bool valid_n = is_valid_nitrogen_rule(nominal_mass, n_count, 0);
    bool golden = valid_n && check_seven_golden_rules(counts, dbe, 0);
    double base = golden ? 1.0 : 0.2;

    int c_n = counts.count("C") ? counts.at("C") : 0;
    if (c_n <= 0) return base * 0.5;

    double s = base;
    int n = counts.count("N") ? counts.at("N") : 0;
    int p = counts.count("P") ? counts.at("P") : 0;
    int s_n = counts.count("S") ? counts.at("S") : 0;
    int hal = (counts.count("F") ? counts.at("F") : 0) +
              (counts.count("Cl") ? counts.at("Cl") : 0) +
              (counts.count("Br") ? counts.at("Br") : 0) +
              (counts.count("I") ? counts.at("I") : 0);
    if (n > 4) s *= std::pow(0.88, n - 4);
    if (p > 0) s *= std::pow(0.75, std::min(p, 4));
    if (s_n > 2) s *= std::pow(0.85, s_n - 2);
    if (hal > 0) s *= std::pow(0.70, std::min(hal, 6));
    return s;
}

inline std::vector<bool> explain_peaks_cpp(
    const std::vector<double>& mz,
    const std::string& parent_formula,
    double delta,
    int charge,
    double mass_accuracy_ppm,
    double min_mzabs = 0.002
) {
    int dummy_z = 0;
    auto parent_counts = parse_formula(parent_formula, dummy_z);
    bool parent_has_C = (parent_counts.count("C") && parent_counts.at("C") > 0);
    double parent_dbe = calc_dbe(parent_counts);

    std::string elem_str, min_str, max_str;
    std::vector<std::string> syms;
    for (const auto& kv : parent_counts) {
        if (kv.second > 0) {
            syms.push_back(kv.first);
            elem_str += kv.first;
            min_str += kv.first + "0";
            max_str += kv.first + std::to_string(kv.second);
        }
    }
    auto decomp_elems = build_decomp_elements(syms, min_str, max_str);

    double me = (charge > 0) ? ELECTRON_MASS : -ELECTRON_MASS;
    double offset = delta + me;

    auto check_cand = [&](double q_mass, double tol_da) -> bool {
        if (!std::isfinite(q_mass) || q_mass <= 0.0) return false;
        auto cands = decompose_mass_cpp(q_mass, 0.0, tol_da, decomp_elems, charge, false, 5);
        for (const auto& c : cands) {
            if (std::isnan(c.dbe) || c.dbe < -0.5 || c.dbe > parent_dbe + 3.0) continue;
            bool has_c = (c.counts.count("C") && c.counts.at("C") > 0);
            if (parent_has_C && std::abs(q_mass) > 30.0 && !has_c) continue;
            int cc = has_c ? c.counts.at("C") : 0;
            int hh = c.counts.count("H") ? c.counts.at("H") : 0;
            if (cc > 0) {
                double hc = static_cast<double>(hh) / cc;
                if (hc > 6.0 || hc < 0.0) continue;
            }
            return true;
        }
        return false;
    };

    std::vector<bool> mask(mz.size(), false);
    for (size_t i = 0; i < mz.size(); ++i) {
        double mz_obs = mz[i];
        double tol_da = std::max(mass_accuracy_ppm * 1e-6 * std::max(std::abs(mz_obs), 1.0), min_mzabs);
        if (check_cand(mz_obs - offset, tol_da)) {
            mask[i] = true;
        } else {
            mask[i] = check_cand(mz_obs, tol_da);
        }
    }
    return mask;
}

struct MgfPeak {
    double mz;
    double intensity;
    std::string raw_line;
};

struct MgfSpectrum {
    std::vector<std::string> headers;
    std::vector<MgfPeak> peaks;
};

struct MgfCleanSummary {
    std::string title;
    double pepmass;
    int charge;
    std::string formula;
    int n_before;
    int n_kept;
    double kept_fraction;
    std::string status;
};

inline std::string trim_str(const std::string& s) {
    size_t b = s.find_first_not_of(" \t\r\n");
    if (b == std::string::npos) return "";
    size_t e = s.find_last_not_of(" \t\r\n");
    return s.substr(b, e - b + 1);
}

inline std::string get_mgf_header(const std::vector<std::string>& headers, const std::string& key) {
    std::string prefix = key + "=";
    for (const auto& h : headers) {
        if (h.size() >= prefix.size()) {
            bool match = true;
            for (size_t i = 0; i < prefix.size(); ++i) {
                if (std::toupper(static_cast<unsigned char>(h[i])) !=
                    std::toupper(static_cast<unsigned char>(prefix[i]))) {
                    match = false;
                    break;
                }
            }
            if (match) return h.substr(prefix.size());
        }
    }
    return "";
}

inline int parse_mgf_charge(const std::string& s, int def_val = 1) {
    if (s.empty()) return def_val;
    bool neg = (s.find('-') != std::string::npos);
    std::string digits;
    for (char c : s) {
        if (std::isdigit(static_cast<unsigned char>(c))) digits += c;
    }
    if (digits.empty()) return def_val;
    int v = std::stoi(digits);
    if (v == 0) return def_val;
    return neg ? -v : v;
}

inline std::vector<MgfSpectrum> parse_mgf_file(const std::string& filepath) {
    std::ifstream in(filepath);
    if (!in.is_open()) {
        throw std::runtime_error("Cannot open MGF file: " + filepath);
    }
    std::vector<MgfSpectrum> spectra;
    std::string line;
    bool in_block = false;
    MgfSpectrum cur;

    while (std::getline(in, line)) {
        std::string t = trim_str(line);
        if (t.empty() || t[0] == '#') continue;
        std::string upper_t = t;
        for (char& c : upper_t) c = static_cast<char>(std::toupper(static_cast<unsigned char>(c)));

        if (upper_t.rfind("BEGIN IONS", 0) == 0) {
            in_block = true;
            cur = MgfSpectrum();
            continue;
        }
        if (upper_t.rfind("END IONS", 0) == 0) {
            if (in_block) {
                spectra.push_back(std::move(cur));
                in_block = false;
            }
            continue;
        }
        if (!in_block) continue;

        if (t.find('=') != std::string::npos) {
            cur.headers.push_back(t);
        } else {
            std::istringstream iss(t);
            double m = 0.0, inten = 0.0;
            if (iss >> m >> inten) {
                cur.peaks.push_back({m, inten, t});
            }
        }
    }
    return spectra;
}

inline std::vector<MgfCleanSummary> clean_mgf_file_cpp(
    const std::string& in_file,
    const std::string& out_file,
    const std::string& adduct = "[M+H]+",
    int default_charge = 0,
    double mass_accuracy = 10.0,
    const std::string& elements = "CHNOPS",
    int max_candidates = 3,
    double intensity_cutoff = 0.0,
    int min_peaks = 2,
    double min_mzabs = 0.002,
    int nthreads = 1
) {
    AdductMode mode = resolve_adduct(adduct);
    int fallback_z = (default_charge != 0) ? default_charge : mode.charge;
    auto decomp_elems = build_decomp_elements_from_string(elements, "", "");

    auto spectra = parse_mgf_file(in_file);
    size_t n_spec = spectra.size();
    std::vector<MgfCleanSummary> summaries(n_spec);
    std::vector<std::vector<std::string>> cleaned_blocks(n_spec);

#ifdef _OPENMP
    int max_t = omp_get_num_procs();
    int actual_t = (nthreads > 0) ? std::min(nthreads, max_t) : 1;
#pragma omp parallel for schedule(dynamic) num_threads(actual_t) if(actual_t > 1)
#else
    (void)nthreads;
#endif
    for (size_t i = 0; i < n_spec; ++i) {
        const auto& sp = spectra[i];
        std::string title = get_mgf_header(sp.headers, "TITLE");
        if (title.empty()) title = "spectrum_" + std::to_string(i + 1);

        std::string pep_str = get_mgf_header(sp.headers, "PEPMASS");
        double prec = std::numeric_limits<double>::quiet_NaN();
        if (!pep_str.empty()) {
            std::istringstream iss(pep_str);
            iss >> prec;
        }

        MgfCleanSummary rep;
        rep.title = title;
        rep.pepmass = prec;
        rep.charge = 0;
        rep.formula = "";
        rep.n_before = static_cast<int>(sp.peaks.size());
        rep.n_kept = static_cast<int>(sp.peaks.size());
        rep.kept_fraction = 1.0;
        rep.status = "kept";

        if (std::isnan(prec) || sp.peaks.empty()) {
            std::vector<std::string> blk;
            blk.push_back("BEGIN IONS");
            for (const auto& h : sp.headers) blk.push_back(h);
            for (const auto& p : sp.peaks) blk.push_back(p.raw_line);
            blk.push_back("END IONS");
            cleaned_blocks[i] = std::move(blk);
            rep.status = std::isnan(prec) ? "kept (no pepmass)" : "kept";
            summaries[i] = std::move(rep);
            continue;
        }

        int z = parse_mgf_charge(get_mgf_header(sp.headers, "CHARGE"), fallback_z);
        rep.charge = z;

        std::vector<MgfPeak> peaks;
        peaks.reserve(sp.peaks.size());
        for (const auto& p : sp.peaks) {
            if (p.intensity >= intensity_cutoff) peaks.push_back(p);
        }

        // Check if FORMULA= header is already supplied in reference library
        std::string known_formula = get_mgf_header(sp.headers, "FORMULA");
        std::vector<std::string> cand_formulas;
        if (!known_formula.empty()) {
            try {
                int dz = 0;
                auto kc = parse_formula(known_formula, dz);
                if (!kc.empty()) cand_formulas.push_back(format_formula(kc));
            } catch (...) {}
        }

        if (cand_formulas.empty()) {
            double neutral = prec * std::abs(z) - mode.delta * std::abs(z);
            double tol_da = mass_accuracy * 1e-6 * neutral;
            auto cands = decompose_mass_cpp(neutral, 0.0, tol_da, decomp_elems, 0, true, 0);
            if (cands.empty()) {
                std::vector<std::string> blk;
                blk.push_back("BEGIN IONS");
                for (const auto& h : sp.headers) blk.push_back(h);
                for (const auto& p : sp.peaks) blk.push_back(p.raw_line);
                blk.push_back("END IONS");
                cleaned_blocks[i] = std::move(blk);
                rep.status = "kept (no formula candidates)";
                summaries[i] = std::move(rep);
                continue;
            }
            for (const auto& c : cands) {
                if (c.valid == "Valid" && c.dbe >= -0.5) {
                    cand_formulas.push_back(c.formula);
                }
            }
            if (cand_formulas.empty()) {
                for (const auto& c : cands) {
                    if (c.dbe >= -0.5) cand_formulas.push_back(c.formula);
                }
            }
            if (cand_formulas.empty()) {
                for (const auto& c : cands) cand_formulas.push_back(c.formula);
            }
        }

        std::vector<double> pk_mz(peaks.size());
        for (size_t k = 0; k < peaks.size(); ++k) pk_mz[k] = peaks[k].mz;

        std::vector<bool> best_mask(peaks.size(), false);
        std::string best_formula = "";
        double best_score = -1.0;
        int n_eval = std::min(max_candidates, static_cast<int>(cand_formulas.size()));

        for (int ci = 0; ci < n_eval; ++ci) {
            auto mask = explain_peaks_cpp(pk_mz, cand_formulas[ci], mode.delta, mode.charge, mass_accuracy, min_mzabs);
            int n_ok = 0;
            for (bool b : mask) if (b) n_ok++;
            double frac = peaks.empty() ? 0.0 : (static_cast<double>(n_ok) / peaks.size());
            double sc = frac * calc_formula_chem_prior(cand_formulas[ci]);
            if (sc > best_score) {
                best_score = sc;
                best_mask = std::move(mask);
                best_formula = cand_formulas[ci];
            }
        }

        std::vector<MgfPeak> kept_peaks;
        for (size_t k = 0; k < peaks.size(); ++k) {
            if (best_mask[k]) kept_peaks.push_back(peaks[k]);
        }

        rep.formula = best_formula;
        rep.n_before = static_cast<int>(sp.peaks.size());
        rep.n_kept = static_cast<int>(kept_peaks.size());
        rep.kept_fraction = (rep.n_before > 0) ? (std::round(1000.0 * rep.n_kept / rep.n_before) / 1000.0) : 1.0;

        if (static_cast<int>(kept_peaks.size()) < min_peaks) {
            rep.status = "dropped";
            summaries[i] = std::move(rep);
            continue;
        }

        std::vector<std::string> blk;
        blk.push_back("BEGIN IONS");
        bool has_form_hdr = false;
        for (const auto& h : sp.headers) {
            blk.push_back(h);
            if (h.rfind("FORMULA=", 0) == 0 || h.rfind("formula=", 0) == 0) has_form_hdr = true;
        }
        if (!has_form_hdr && !best_formula.empty()) {
            blk.push_back("FORMULA=" + best_formula);
        }
        for (const auto& p : kept_peaks) blk.push_back(p.raw_line);
        blk.push_back("END IONS");
        cleaned_blocks[i] = std::move(blk);
        rep.status = "cleaned";
        summaries[i] = std::move(rep);
    }

    if (!out_file.empty()) {
        std::ofstream out(out_file);
        if (!out.is_open()) {
            throw std::runtime_error("Cannot open output MGF file: " + out_file);
        }
        for (size_t i = 0; i < n_spec; ++i) {
            if (cleaned_blocks[i].empty()) continue;
            for (const auto& line : cleaned_blocks[i]) {
                out << line << "\n";
            }
            out << "\n";
        }
    }

    return summaries;
}

// ----------------------------------------------------------------------------
// Standalone Track 1: MS1 Kinship Curation (Isotopologues + EISA + Formulas)
// ----------------------------------------------------------------------------

struct MzrtFeatureAnnotation {
    double mz;
    double rt;
    std::string peak_type; // "monoisotopic", "isotope", "adduct", "eisa", "background", "artifact"
    int parent_id;         // 1-based index of parent feature (0 if none)
    int n_isotopes;
    int n_eisa;
    std::string adduct;
    std::string formula;
    double exactmass;
    double error_ppm;
    double isotope_cosine;
    double score;
    int n_candidates;
    int n_adducts;
    double p_eisa;
    double eisa_qvalue;
    std::string kinship_note;
    std::string feature_role; // "substance", "substance_derivative", "background", "background_derivative", "artifact"
    int compound_id;          // 1-based root "substance" feature index (0 for background/artifact)
};

inline double calc_pearson_cor(const std::vector<double>& x, const std::vector<double>& y) {
    size_t n = std::min(x.size(), y.size());
    if (n < 3) return 1.0;
    double sx = 0.0, sy = 0.0;
    size_t cnt = 0;
    for (size_t i = 0; i < n; ++i) {
        if (std::isfinite(x[i]) && std::isfinite(y[i])) {
            sx += x[i];
            sy += y[i];
            cnt++;
        }
    }
    if (cnt < 3) return 0.0;
    double mx = sx / cnt;
    double my = sy / cnt;
    double num = 0.0, dx2 = 0.0, dy2 = 0.0;
    for (size_t i = 0; i < n; ++i) {
        if (std::isfinite(x[i]) && std::isfinite(y[i])) {
            double dx = x[i] - mx;
            double dy = y[i] - my;
            num += dx * dy;
            dx2 += dx * dx;
            dy2 += dy * dy;
        }
    }
    if (dx2 <= 1e-18 || dy2 <= 1e-18) return 0.0;
    return num / std::sqrt(dx2 * dy2);
}

inline double calc_median_vec(std::vector<double> vals) {
    if (vals.empty()) return 0.0;
    std::sort(vals.begin(), vals.end());
    size_t m = vals.size();
    if (m % 2 == 1) return vals[m / 2];
    return 0.5 * (vals[m / 2 - 1] + vals[m / 2]);
}

inline double calc_mad_vec(const std::vector<double>& vals) {
    if (vals.empty()) return 0.0;
    double med = calc_median_vec(vals);
    std::vector<double> devs;
    devs.reserve(vals.size());
    for (double v : vals) devs.push_back(std::abs(v - med));
    return 1.4826 * calc_median_vec(std::move(devs));
}

inline bool calc_log_ratio_sd(const std::vector<double>& xp, const std::vector<double>& xc, double& out_sd) {
    size_t n = std::min(xp.size(), xc.size());
    std::vector<double> lr;
    lr.reserve(n);
    double sum = 0.0;
    for (size_t s = 0; s < n; ++s) {
        if (std::isfinite(xp[s]) && std::isfinite(xc[s]) && xp[s] > 0.0 && xc[s] > 0.0) {
            double v = std::log(xc[s] / xp[s]);
            lr.push_back(v);
            sum += v;
        }
    }
    if (lr.size() < 3) {
        out_sd = 2.0;
        return false;
    }
    double mu = sum / static_cast<double>(lr.size());
    double ss = 0.0;
    for (double v : lr) {
        double d = v - mu;
        ss += d * d;
    }
    out_sd = std::sqrt(ss / static_cast<double>(lr.size() - 1));
    return true;
}

inline std::string detect_adduct_label_cpp(
    double m_light,
    double m_heavy,
    double int_light,
    double int_heavy,
    bool is_neg,
    double ppm,
    double window
) {
    double dm = m_heavy - m_light;
    double tol_ad = window + std::max(std::sqrt(2.0) * ppm * 1e-6 * m_heavy, 0.003);
    if (!is_neg) {
        if (std::abs(dm - 21.981945) <= tol_ad) return "[M+Na]+";
        if (std::abs(dm - 37.955882) <= tol_ad) return "[M+K]+";
        if (std::abs(dm - 41.026549) <= tol_ad && int_light > int_heavy) return "[M+ACN+H]+";
        if (std::abs(dm - 17.026549) <= tol_ad && int_light > 1.5 * int_heavy) return "[M+NH4]+";
        if (std::abs(m_heavy - (2.0 * m_light - 1.007276)) <= 2.0 * tol_ad) return "[2M+H]+";
        if (std::abs(m_heavy - (2.0 * m_light + 20.974669)) <= 2.0 * tol_ad) return "[2M+Na]+";
    } else {
        if (std::abs(dm - 21.981945) <= tol_ad) return "[M+Na-2H]-";
        if (std::abs(dm - 35.976678) <= tol_ad) return "[M+Cl]-";
        if (std::abs(dm - 37.955882) <= tol_ad) return "[M+K-2H]-";
        if (std::abs(dm - 46.005479) <= tol_ad) return "[M+HCOO]-";
        if (std::abs(dm - 60.021129) <= tol_ad) return "[M+CH3COO]-";
        if (std::abs(dm - 62.995643) <= tol_ad) return "[M+NO3]-";
        if (std::abs(dm - 67.987424) <= tol_ad) return "[M+HCOONa-H]-";
        if (std::abs(m_heavy - (2.0 * m_light + 1.007276)) <= 2.0 * tol_ad) return "[2M-H]-";
        if (std::abs(m_heavy - (2.0 * m_light + 47.012755)) <= 2.0 * tol_ad) return "[2M+HCOO]-";
    }
    return "";
}

struct ChainResult {
    std::vector<bool> hit;
    int max_len;
    size_t n_hit;
};

inline ChainResult flag_chain_cpp(
    const std::vector<double>& m_sorted,
    const std::vector<double>& r_sorted,
    double step,
    double drt_min,
    double drt_max,
    double ppm,
    int min_chain_len
) {
    size_t nm = m_sorted.size();
    ChainResult res{std::vector<bool>(nm, false), 0, 0};
    int eff_min = std::max(3, min_chain_len);
    if (nm < static_cast<size_t>(eff_min)) return res;

    std::vector<std::vector<size_t>> nxt(nm);
    for (size_t u = 0; u < nm; ++u) {
        double tgt = m_sorted[u] + step;
        double tol = std::max(ppm * 1e-6 * tgt, 0.0015);
        auto it_lo = std::lower_bound(m_sorted.begin() + u + 1, m_sorted.end(), tgt - tol);
        auto it_hi = std::upper_bound(it_lo, m_sorted.end(), tgt + tol);
        for (auto it = it_lo; it != it_hi; ++it) {
            size_t v = static_cast<size_t>(it - m_sorted.begin());
            double drt = r_sorted[v] - r_sorted[u];
            if (std::isfinite(drt) && drt >= drt_min && drt <= drt_max) {
                nxt[u].push_back(v);
            }
        }
    }

    // m_sorted strictly increases across step >= 14 Da, so u = 0..nm-1 is topological order
    std::vector<int> dp_in(nm, 0), dp_out(nm, 0);
    for (size_t u = 0; u < nm; ++u) {
        for (size_t v : nxt[u]) {
            if (dp_in[u] + 1 > dp_in[v]) dp_in[v] = dp_in[u] + 1;
        }
    }
    for (size_t u = nm; u-- > 0;) {
        for (size_t v : nxt[u]) {
            if (dp_out[v] + 1 > dp_out[u]) dp_out[u] = dp_out[v] + 1;
        }
    }
    for (size_t u = 0; u < nm; ++u) {
        int l = dp_in[u] + dp_out[u] + 1;
        if (l > res.max_len) res.max_len = l;
        if (l >= eff_min) {
            res.hit[u] = true;
            res.n_hit++;
        }
    }
    return res;
}

inline std::vector<double> extract_dm_modes_cpp(
    const std::vector<double>& vals,
    size_t min_cnt,
    size_t max_modes
) {
    std::vector<double> modes;
    if (vals.size() < min_cnt) return modes;

    std::unordered_map<long long, size_t> bin_counts;
    bin_counts.reserve(vals.size() / 2 + 16);
    for (double v : vals) {
        bin_counts[std::llround(v / 0.002)]++;
    }
    std::vector<std::pair<size_t, double>> bins;
    bins.reserve(bin_counts.size());
    for (const auto& kv : bin_counts) {
        if (kv.second >= min_cnt) {
            bins.emplace_back(kv.second, static_cast<double>(kv.first) * 0.002);
        }
    }
    if (bins.empty()) return modes;
    std::sort(bins.begin(), bins.end(), [](const auto& a, const auto& b) {
        if (a.first != b.first) return a.first > b.first;
        return a.second < b.second;
    });

    std::vector<double> sorted_vals = vals;
    std::sort(sorted_vals.begin(), sorted_vals.end());
    size_t lim = std::min(bins.size(), max_modes * 3);
    for (size_t i = 0; i < lim; ++i) {
        double b = bins[i].second;
        bool dup = false;
        for (double m : modes) {
            if (std::abs(b - m) <= 0.008) { dup = true; break; }
        }
        if (dup) continue;
        auto it_lo = std::lower_bound(sorted_vals.begin(), sorted_vals.end(), b - 0.003);
        auto it_hi = std::upper_bound(it_lo, sorted_vals.end(), b + 0.003);
        if (static_cast<size_t>(it_hi - it_lo) >= min_cnt) {
            std::vector<double> in_w(it_lo, it_hi);
            modes.push_back(calc_median_vec(std::move(in_w)));
        }
        if (modes.size() >= max_modes) break;
    }
    return modes;
}

inline bool is_chno_monomer_cpp(double dm) {
    static const std::vector<double> cho_exch = []() {
        std::vector<double> out;
        for (int c = -2; c <= 2; ++c) {
            for (int o = -2; o <= 2; ++o) {
                if (std::abs(c) + std::abs(o) > 3) continue;
                for (int h = -4; h <= 6; ++h) {
                    double m = c * 12.0 + h * 1.007825032 + o * 15.99491462;
                    if (m >= 13.5 && m <= 205.0) out.push_back(m);
                }
            }
        }
        out.push_back(48.000000); // C4 carbon differential
        out.push_back(55.989829); // C2O2 (2*CO) carbonyl differential
        std::sort(out.begin(), out.end());
        return out;
    }();
    for (double cm : cho_exch) {
        if (std::abs(dm - cm) <= 0.0018) return true;
    }
    static const std::vector<DecompElement> decomp_chno =
        build_decomp_elements_from_string("CHNO", "C0H0N0O0", "C16H34N2O6");
    double tol_ppm = std::max(10.0, 0.0015 / dm * 1e6);
    auto cands = decompose_mass_cpp(dm, tol_ppm, 0.0, decomp_chno, 0, true, 1);
    return !cands.empty();
}

inline bool check_formula_exist_scalar_cpp(
    double dm,
    double tol_ppm,
    const std::vector<DecompElement>& decomp_elems,
    int z = 0,
    bool golden_rules = true
) {
    size_t num_elems = decomp_elems.size();
    if (num_elems == 0 || dm <= 0.0) return false;
    double tol = tol_ppm * 1e-6 * dm;
    std::vector<double> min_remain(num_elems, 0.0);
    std::vector<double> max_remain(num_elems, 0.0);
    for (int i = static_cast<int>(num_elems) - 1; i >= 0; --i) {
        double mn = decomp_elems[i].min_count * decomp_elems[i].mass;
        double mx = decomp_elems[i].max_count * decomp_elems[i].mass;
        if (i == static_cast<int>(num_elems) - 1) {
            min_remain[i] = mn;
            max_remain[i] = mx;
        } else {
            min_remain[i] = min_remain[i + 1] + mn;
            max_remain[i] = max_remain[i + 1] + mx;
        }
    }
    std::vector<int> cur_counts(num_elems, 0);
    return dfs_has_valid_formula(0, dm, decomp_elems, cur_counts, tol, min_remain, max_remain, z, golden_rules, false);
}

inline bool is_bio_neutral_loss_dm_cpp(double dm) {
    static const std::vector<double> small_bio = []() {
        std::vector<double> out;
        for (int c = -2; c <= 2; ++c) {
            for (int o = -2; o <= 2; ++o) {
                if (std::abs(c) + std::abs(o) > 3) continue;
                for (int h = -4; h <= 6; ++h) {
                    double m = c * 12.0 + h * 1.007825032 + o * 15.99491462;
                    if (m >= 13.5 && m <= 205.0) out.push_back(m);
                }
            }
        }
        const double extra[] = {
            48.000000, // C4
            55.989829, // C2O2
            16.018724, // NH2
            17.026549, // NH3
            27.010899, // HCN
            33.987721, // H2S
            42.010565, // C2H2O
            43.005814, // HNCO
            45.021464, // HCONH2
            63.961900, // SO2
            79.956815, // SO3
            79.966331, // HPO3
            97.967379, // H2SO4
            97.976895  // H3PO4
        };
        for (double v : extra) out.push_back(v);
        std::sort(out.begin(), out.end());
        return out;
    }();

    for (double v : small_bio) {
        if (std::abs(dm - v) <= 0.0020) return true;
    }
    double tol_ppm = std::max(10.0, 0.0018 / dm * 1e6);
    static const std::vector<DecompElement> elems_chno =
        build_decomp_elements_from_string("CHNO", "C0H0N0O0", "C16H34N2O6");
    if (check_formula_exist_scalar_cpp(dm, tol_ppm, elems_chno, 0, true)) return true;

    static const std::vector<DecompElement> elems_chnos =
        build_decomp_elements_from_string("CHNOS", "C1H2N0O0S1", "C10H24N2O5S1");
    if (check_formula_exist_scalar_cpp(dm, tol_ppm, elems_chnos, 0, true)) return true;

    static const std::vector<DecompElement> elems_chnop =
        build_decomp_elements_from_string("CHNOP", "C1H2N0O0P1", "C10H24N2O5P1");
    return check_formula_exist_scalar_cpp(dm, tol_ppm, elems_chnop, 0, true);
}

inline std::vector<MzrtFeatureAnnotation> clean_mzrt_cpp(
    const std::vector<double>& mz,
    const std::vector<double>& rt,
    const std::vector<std::vector<double>>& sample_mat = {},
    const std::string& adduct = "[M+H]+",
    double ppm = 5.0,
    double window = 0.0,
    double deltart = 2.0,
    double cor_cutoff = 0.80,
    bool eisa = true,
    double cor_eisa = 0.85,
    const std::string& elements = "CHNOPS",
    const std::string& minElements = "C1H0N0O0P0S0",
    const std::string& maxElements = "C80H160N30O40P6S6",
    bool golden_rules = true,
    int nthreads = 1,
    bool detect_adducts = true,
    double eisa_fdr = 0.05,
    bool flag_background = true,
    int min_chain_len = 4,
    const std::vector<int>& blank_cols = {},
    double blank_fold = 3.0,
    double bg_cv_cutoff = 0.0,
    const std::vector<double>& bg_steps = {},
    double min_mz_tol = 0.001
) {
    size_t n = mz.size();
    if (n == 0 || rt.size() != n) return {};

    AdductMode mode = resolve_adduct(adduct);
    bool has_mat = (sample_mat.size() == n && !sample_mat.empty() && sample_mat[0].size() >= 3);
    bool use_cor = has_mat && (cor_cutoff > 0.0);

    std::vector<double> mean_int(n, 100.0);
    if (sample_mat.size() == n && !sample_mat.empty()) {
        for (size_t i = 0; i < n; ++i) {
            double s = 0.0;
            size_t c = 0;
            for (double v : sample_mat[i]) {
                if (std::isfinite(v) && v > 0.0) {
                    s += v;
                    c++;
                }
            }
            mean_int[i] = (c > 0) ? (s / c) : 1.0;
        }
    }

    // Step 1: Co-eluting isotope cluster detection (M+1 .. M+4)
    std::vector<size_t> ord(n);
    std::iota(ord.begin(), ord.end(), 0);
    std::sort(ord.begin(), ord.end(), [&](size_t a, size_t b) { return mz[a] < mz[b]; });

    std::vector<int> iso_parent_id(n, 0); // 1-based index
    std::vector<Distribution> iso_clusters(n);
    std::vector<int> n_iso_vec(n, 0);

    for (size_t pos_i = 0; pos_i < n; ++pos_i) {
        size_t i = ord[pos_i];
        if (iso_parent_id[i] != 0) continue;
        double m0 = mz[i];
        double rt0 = rt[i];
        double i0 = mean_int[i];

        std::vector<size_t> cand_idx;
        for (size_t j = 0; j < n; ++j) {
            if (std::abs(rt[j] - rt0) <= deltart && mz[j] >= m0 + 0.985 && mz[j] <= m0 + 4.025) {
                cand_idx.push_back(j);
            }
        }
        if (cand_idx.empty()) continue;

        std::vector<double> cl_mz = {m0};
        std::vector<double> cl_int = {i0};
        bool has_m1 = false, has_m2 = false;

        for (int k = 1; k <= 4; ++k) {
            double dm_min = k * 1.003355 - 0.012 * k;
            double dm_max = k * 1.003355 + 0.006 * k;
            std::vector<size_t> k_hits;
            for (size_t j : cand_idx) {
                double dm = mz[j] - m0;
                if (dm >= dm_min && dm <= dm_max) {
                    if (!use_cor || calc_pearson_cor(sample_mat[i], sample_mat[j]) >= cor_cutoff) {
                        k_hits.push_back(j);
                    }
                }
            }
            if (k_hits.empty()) continue;

            size_t best_j = k_hits[0];
            double best_err = std::abs((mz[best_j] - m0) - k * 1.003355);
            for (size_t j : k_hits) {
                double err = std::abs((mz[j] - m0) - k * 1.003355);
                if (err < best_err) {
                    best_err = err;
                    best_j = j;
                }
            }

            if (k == 1) {
                if (mean_int[best_j] <= i0 * 1.5) {
                    has_m1 = true;
                    if (iso_parent_id[best_j] == 0) iso_parent_id[best_j] = static_cast<int>(i + 1);
                    cl_mz.push_back(mz[best_j]);
                    cl_int.push_back(mean_int[best_j]);
                }
            } else if (k == 2 && (has_m1 || std::abs((mz[best_j] - m0) - 1.9975) <= 0.006)) {
                has_m2 = true;
                if (iso_parent_id[best_j] == 0) iso_parent_id[best_j] = static_cast<int>(i + 1);
                cl_mz.push_back(mz[best_j]);
                cl_int.push_back(mean_int[best_j]);
            } else if (has_m1 || has_m2) {
                if (iso_parent_id[best_j] == 0) iso_parent_id[best_j] = static_cast<int>(i + 1);
                cl_mz.push_back(mz[best_j]);
                cl_int.push_back(mean_int[best_j]);
            }
        }

        if (cl_mz.size() > 1) {
            iso_clusters[i] = {cl_mz, cl_int};
            n_iso_vec[i] = static_cast<int>(cl_mz.size()) - 1;
        }
    }

    // Step 1B: Doubly-charged (z = 2) isotopologue detection (+0.501678 Da, optional +1.003355 Da)
    std::vector<bool> is_z2(n, false);
    std::vector<bool> z2_iso_flag(n, false);
    std::vector<double> mz_sorted_all(n);
    for (size_t k = 0; k < n; ++k) mz_sorted_all[k] = mz[ord[k]];
    for (size_t pos_i = 0; pos_i < n; ++pos_i) {
        size_t i = ord[pos_i];
        if (iso_parent_id[i] != 0 || n_iso_vec[i] > 0) continue;
        double m0 = mz[i];
        double rt0 = rt[i];
        double i0 = mean_int[i];
        auto it_lo = std::upper_bound(mz_sorted_all.begin() + pos_i + 1, mz_sorted_all.end(), m0 + 0.497);
        auto it_hi = std::upper_bound(it_lo, mz_sorted_all.end(), m0 + 0.506);
        int best_j = -1;
        double best_err = 1e9;
        for (auto it = it_lo; it != it_hi; ++it) {
            size_t j = ord[static_cast<size_t>(it - mz_sorted_all.begin())];
            if (iso_parent_id[j] != 0) continue;
            if (std::abs(rt[j] - rt0) > deltart || mean_int[j] > i0 * 2.0) continue;
            if (use_cor && calc_pearson_cor(sample_mat[i], sample_mat[j]) < cor_cutoff) continue;
            double err = std::abs((mz[j] - m0) - 0.501678);
            if (err < best_err) {
                best_err = err;
                best_j = static_cast<int>(j);
            }
        }
        if (best_j < 0) continue;
        is_z2[i] = true;
        iso_parent_id[static_cast<size_t>(best_j)] = static_cast<int>(i + 1);
        z2_iso_flag[static_cast<size_t>(best_j)] = true;
        n_iso_vec[i] = 1;

        auto it_lo2 = std::upper_bound(mz_sorted_all.begin() + pos_i + 1, mz_sorted_all.end(), m0 + 0.996);
        auto it_hi2 = std::upper_bound(it_lo2, mz_sorted_all.end(), m0 + 1.010);
        int best_j2 = -1;
        double best_err2 = 1e9;
        for (auto it = it_lo2; it != it_hi2; ++it) {
            size_t j = ord[static_cast<size_t>(it - mz_sorted_all.begin())];
            if (iso_parent_id[j] != 0) continue;
            if (std::abs(rt[j] - rt0) > deltart || mean_int[j] > i0 * 2.0) continue;
            if (use_cor && calc_pearson_cor(sample_mat[i], sample_mat[j]) < cor_cutoff) continue;
            double err = std::abs((mz[j] - m0) - 1.003355);
            if (err < best_err2) {
                best_err2 = err;
                best_j2 = static_cast<int>(j);
            }
        }
        if (best_j2 >= 0) {
            iso_parent_id[static_cast<size_t>(best_j2)] = static_cast<int>(i + 1);
            z2_iso_flag[static_cast<size_t>(best_j2)] = true;
            n_iso_vec[i] = 2;
        }
    }

    // Build doubled element bounds for z = 2 neutral-mass rescue
    std::vector<DecompElement> decomp_elems_z2;
    {
        auto base_z2 = build_decomp_elements_from_string(elements, minElements, maxElements);
        for (auto e : base_z2) {
            int cap = e.max_count * 2;
            if (e.symbol == "C") cap = std::min(cap, 160);
            else if (e.symbol == "H") cap = std::min(cap, 320);
            else if (e.symbol == "N") cap = std::min(cap, 40);
            else if (e.symbol == "O") cap = std::min(cap, 60);
            else cap = e.max_count;
            e.max_count = std::max(e.min_count, cap);
            decomp_elems_z2.push_back(e);
        }
    }

    // Step 2: Formula decomposition & isotope fine-structure scoring
    auto decomp_elems = build_decomp_elements_from_string(elements, minElements, maxElements);
    std::vector<MzrtFeatureAnnotation> out(n);

#ifdef _OPENMP
    int max_t = omp_get_num_procs();
    int actual_t = (nthreads > 0) ? std::min(nthreads, max_t) : 1;
#pragma omp parallel for schedule(dynamic) num_threads(actual_t) if(actual_t > 1)
#else
    int actual_t = 1;
    (void)nthreads;
    (void)actual_t;
#endif
    for (size_t i = 0; i < n; ++i) {
        MzrtFeatureAnnotation row;
        row.mz = mz[i];
        row.rt = rt[i];
        row.peak_type = "artifact";
        row.parent_id = iso_parent_id[i];
        row.n_isotopes = n_iso_vec[i];
        row.n_eisa = 0;
        row.adduct = adduct;
        row.formula = "";
        row.exactmass = 0.0;
        row.error_ppm = 0.0;
        row.isotope_cosine = 0.0;
        row.score = 0.0;
        row.n_candidates = 0;
        row.n_adducts = 0;
        row.p_eisa = std::numeric_limits<double>::quiet_NaN();
        row.eisa_qvalue = std::numeric_limits<double>::quiet_NaN();
        row.kinship_note = "";
        row.feature_role = "artifact";
        row.compound_id = 0;

        double neutral = mz[i] * std::abs(mode.charge) - mode.delta * std::abs(mode.charge);
        double tol_da = window + (ppm * 1e-6 * mz[i]) * std::abs(mode.charge);
        std::vector<DecompResult> valid_cands;
        bool used_z2_rescue = false;

        if (!is_z2[i]) {
            auto cands = decompose_mass_cpp(neutral, 0.0, tol_da, decomp_elems, 0, golden_rules, 0);
            for (const auto& c : cands) {
                if (c.valid == "Valid") valid_cands.push_back(c);
            }
            if (valid_cands.empty() && window == 0.0 && min_mz_tol > 0.0 && mz[i] < 200.0) {
                auto cands_lo = decompose_mass_cpp(neutral, 0.0, min_mz_tol * std::abs(mode.charge), decomp_elems, 0, golden_rules, 0);
                for (const auto& c : cands_lo) {
                    if (c.valid == "Valid") valid_cands.push_back(c);
                }
            }
        } else {
            double neut_z2 = (mode.charge < 0)
                ? (2.0 * mz[i] + 2.0 * 1.007276)
                : (2.0 * mz[i] - 2.0 * 1.007276);
            double tol_z2 = window + (ppm * 1e-6 * neut_z2);
            auto cands_z2 = decompose_mass_cpp(neut_z2, 0.0, tol_z2, decomp_elems_z2, 0, golden_rules, 50);
            for (const auto& c : cands_z2) {
                if (c.valid == "Valid") valid_cands.push_back(c);
            }
            if (!valid_cands.empty()) {
                used_z2_rescue = true;
                row.adduct = (mode.charge < 0) ? "[M-2H]2-" : "[M+2H]2+";
            }
        }
        row.n_candidates = static_cast<int>(valid_cands.size());

        if (!valid_cands.empty()) {
            size_t best_idx = 0;
            double best_sc = -1.0;
            double best_iso_cos = 0.0;

            bool has_iso = (!used_z2_rescue && iso_clusters[i].masses.size() > 1);
            for (size_t c_idx = 0; c_idx < valid_cands.size(); ++c_idx) {
                const auto& cand = valid_cands[c_idx];
                double sc = cand.score;
                double iso_cos = 0.0;
                if (has_iso) {
                    auto theo_dist = calc_isotope_distribution(cand.counts, 0, 6);
                    for (double& tm : theo_dist.masses) {
                        tm = (tm + mode.delta * std::abs(mode.charge)) / std::abs(mode.charge);
                    }
                    auto iso_res = score_isotopes_cpp(
                        iso_clusters[i].masses, iso_clusters[i].abundances,
                        theo_dist.masses, theo_dist.abundances, 0.008, false
                    );
                    iso_cos = iso_res.cosine;
                    sc = 0.35 * cand.score + 0.65 * iso_cos;
                }
                if (sc > best_sc) {
                    best_sc = sc;
                    best_idx = c_idx;
                    best_iso_cos = iso_cos;
                }
            }

            const auto& winner = valid_cands[best_idx];
            row.formula = winner.formula;
            if (used_z2_rescue) {
                double shift_z2 = (mode.charge < 0) ? -1.007276 : 1.007276;
                row.exactmass = (winner.exactmass + 2.0 * shift_z2) / 2.0;
            } else {
                row.exactmass = (winner.exactmass + mode.delta * std::abs(mode.charge)) / std::abs(mode.charge);
            }
            row.error_ppm = (mz[i] - row.exactmass) / row.exactmass * 1e6;
            row.isotope_cosine = best_iso_cos;
            row.score = best_sc;
        }
        out[i] = std::move(row);
    }

    // Clear orphan isotopes whose putative parent turned out to be an artifact
    for (size_t i = 0; i < n; ++i) {
        if (iso_parent_id[i] != 0) {
            int p_idx = iso_parent_id[i] - 1;
            if (p_idx >= 0 && static_cast<size_t>(p_idx) < n && out[p_idx].n_candidates == 0 && iso_parent_id[p_idx] == 0) {
                iso_parent_id[i] = 0;
                z2_iso_flag[i] = false;
                is_z2[static_cast<size_t>(p_idx)] = false;
                out[p_idx].n_isotopes = 0;
            }
        }
    }
    for (size_t i = 0; i < n; ++i) {
        if (is_z2[i] && out[i].n_candidates > 0 && out[i].kinship_note.empty()) {
            out[i].kinship_note = "z2_parent";
        } else if (z2_iso_flag[i] && iso_parent_id[i] != 0 && out[i].kinship_note.empty()) {
            out[i].kinship_note = "z2_isotope";
        }
    }

    // Precompute unit-normalized sample vectors for fast correlation & kinetic self-calibration
    size_t n_samples = has_mat ? sample_mat[0].size() : 0;
    std::vector<bool> row_finite(n, false);
    std::vector<bool> row_zero_var(n, true);
    std::vector<std::vector<double>> mat_u;
    if (has_mat) {
        mat_u.assign(n, std::vector<double>(n_samples, 0.0));
        for (size_t i = 0; i < n; ++i) {
            if (sample_mat[i].size() != n_samples) continue;
            bool all_fin = true;
            double sx = 0.0;
            for (size_t s = 0; s < n_samples; ++s) {
                double v = sample_mat[i][s];
                if (!std::isfinite(v)) { all_fin = false; break; }
                sx += v;
            }
            if (!all_fin) continue;
            row_finite[i] = true;
            double mx = sx / static_cast<double>(n_samples);
            double ss = 0.0;
            for (size_t s = 0; s < n_samples; ++s) {
                double d = sample_mat[i][s] - mx;
                mat_u[i][s] = d;
                ss += d * d;
            }
            if (ss > 1e-18) {
                row_zero_var[i] = false;
                double inv_n = 1.0 / std::sqrt(ss);
                for (size_t s = 0; s < n_samples; ++s) mat_u[i][s] *= inv_n;
            }
        }
    }

    auto fast_cor = [&](size_t a, size_t b) -> double {
        if (row_finite[a] && row_finite[b]) {
            if (row_zero_var[a] || row_zero_var[b]) return 0.0;
            double d = 0.0;
            for (size_t s = 0; s < n_samples; ++s) d += mat_u[a][s] * mat_u[b][s];
            return d;
        }
        return calc_pearson_cor(sample_mat[a], sample_mat[b]);
    };

    // Self-calibrate co-origin kinetics from dataset isotope pairs (M0 <-> M+k)
    std::vector<double> iso_drt, iso_lsd;
    for (size_t i = 0; i < n; ++i) {
        if (iso_parent_id[i] > 0) {
            size_t p_idx = static_cast<size_t>(iso_parent_id[i] - 1);
            iso_drt.push_back(std::abs(rt[p_idx] - rt[i]));
            if (has_mat) {
                double lsd = 0.0;
                if (calc_log_ratio_sd(sample_mat[p_idx], sample_mat[i], lsd)) {
                    iso_lsd.push_back(lsd);
                }
            }
        }
    }

    bool has_iso_cal = (iso_drt.size() >= 20);
    double sigma_rt = std::max(0.15, std::min(0.75, 0.25 * deltart));
    double mu_lsd_true = 0.35;
    double sd_lsd_true = 0.35;
    if (has_iso_cal) {
        sigma_rt = std::max(0.15, calc_median_vec(iso_drt) / 0.6745);
        if (iso_lsd.size() >= 5) {
            mu_lsd_true = calc_median_vec(iso_lsd);
            sd_lsd_true = std::max(0.10, calc_mad_vec(iso_lsd));
        }
    }

    // Step 3A: Co-eluting Adduct, Salt Cluster & Dimer Orientation
    double ad_rt_max = has_iso_cal
        ? std::min(deltart, std::max(1.0, std::min(2.5, 4.0 * sigma_rt)))
        : std::min(deltart, 2.0);
    double ad_cor_min = has_mat
        ? ((n_samples <= 5) ? std::max(cor_cutoff, cor_eisa)
                            : ((cor_cutoff > 0.0) ? std::min(cor_cutoff, cor_eisa) : cor_eisa))
        : 0.85;
    double lsd_max_small = std::max(0.50, mu_lsd_true + 2.5 * sd_lsd_true);

    std::vector<int> adduct_parent_id(n, 0);
    if (detect_adducts && has_mat) {
        bool is_neg = (mode.charge < 0);
        std::vector<size_t> ad_act;
        ad_act.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            if (iso_parent_id[i] == 0 && !is_z2[i]) {
                ad_act.push_back(i);
            }
        }
        std::sort(ad_act.begin(), ad_act.end(), [&](size_t a, size_t b) { return rt[a] < rt[b]; });

        struct AdductCand {
            size_t light;
            size_t heavy;
            double score;
            std::string label;
        };
        std::vector<AdductCand> ad_cands;

        size_t n_ad = ad_act.size();
        size_t p_hi = 0;
        for (size_t a = 0; a < n_ad; ++a) {
            size_t ia = ad_act[a];
            double ra = rt[ia];
            while (p_hi < n_ad && rt[ad_act[p_hi]] <= ra + ad_rt_max) p_hi++;
            for (size_t b = a + 1; b < p_hi; ++b) {
                size_t ib = ad_act[b];
                double dm_ab = std::abs(mz[ia] - mz[ib]);
                if (dm_ab <= 15.0) continue;
                size_t light = (mz[ia] < mz[ib]) ? ia : ib;
                size_t heavy = (mz[ia] < mz[ib]) ? ib : ia;
                if (out[light].n_candidates == 0) continue;
                double r_ab = fast_cor(ia, ib);
                if (r_ab < ad_cor_min) continue;
                std::string lbl = detect_adduct_label_cpp(
                    mz[light], mz[heavy], mean_int[light], mean_int[heavy],
                    is_neg, ppm, window
                );
                if (lbl.empty()) continue;

                if (n_samples <= 5) {
                    double lsd = 0.0;
                    if (!calc_log_ratio_sd(sample_mat[light], sample_mat[heavy], lsd) || lsd > lsd_max_small) {
                        continue;
                    }
                }
                double drt_ab = std::abs(rt[heavy] - rt[light]);
                double sc = r_ab - drt_ab / std::max(sigma_rt, 0.5);
                ad_cands.push_back({light, heavy, sc, lbl});
            }
        }

        std::sort(ad_cands.begin(), ad_cands.end(), [&](const AdductCand& x, const AdductCand& y) {
            if (mz[x.heavy] != mz[y.heavy]) return mz[x.heavy] < mz[y.heavy];
            if (x.heavy != y.heavy) return x.heavy < y.heavy;
            return x.score > y.score;
        });

        size_t pos = 0;
        while (pos < ad_cands.size()) {
            size_t h_idx = ad_cands[pos].heavy;
            int best_k = -1;
            size_t end_pos = pos;
            while (end_pos < ad_cands.size() && ad_cands[end_pos].heavy == h_idx) {
                size_t l_idx = ad_cands[end_pos].light;
                if (adduct_parent_id[l_idx] == 0) {
                    if (best_k < 0 || ad_cands[end_pos].score > ad_cands[best_k].score) {
                        best_k = static_cast<int>(end_pos);
                    }
                }
                end_pos++;
            }
            if (best_k >= 0) {
                size_t l_idx = ad_cands[best_k].light;
                adduct_parent_id[h_idx] = static_cast<int>(l_idx + 1);
                out[h_idx].kinship_note = ad_cands[best_k].label;
                out[l_idx].n_adducts++;
            }
            pos = end_pos;
        }
    }

    // Step 3B: Probabilistic DAG-EM EISA with Local Null Probe & Multi-Shift Target-Decoy FDR
    std::vector<int> eisa_parent_id(n, 0);
    if (eisa && has_mat) {
        std::vector<size_t> eisa_act;
        eisa_act.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            if (iso_parent_id[i] == 0 && adduct_parent_id[i] == 0 && !is_z2[i] && !out[i].formula.empty()) {
                eisa_act.push_back(i);
            }
        }
        size_t n_act = eisa_act.size();
        if (n_act >= 2) {
            std::sort(eisa_act.begin(), eisa_act.end(), [&](size_t a, size_t b) { return rt[a] < rt[b]; });
            double rt_span = rt[eisa_act.back()] - rt[eisa_act.front()];

            std::vector<double> valid_shifts;
            if (n_act >= 50 && rt_span >= 150.0) {
                const double cand_shifts[3] = {60.0, 90.0, 120.0};
                for (double sh : cand_shifts) {
                    if (sh + deltart < 0.7 * rt_span) valid_shifts.push_back(sh);
                }
            }
            int n_wins = static_cast<int>(valid_shifts.size());

            struct EisaEdge {
                size_t p;
                size_t c;
                int win_id; // 0 = target, 1..n_wins = decoy window
                double r;
                double drt_eff;
                double dm;
                bool fwd_pass;
                double null_dens;
                double bidir_pen;
                double log_sd;
                double llr;
            };
            std::vector<EisaEdge> all_edges;

            auto collect_window_edges = [&](double shift, int win_id) {
                double rt_lo = shift;
                double rt_hi = shift + deltart;
                size_t p_lo = 0, p_hi = 0;
                for (size_t a = 0; a < n_act; ++a) {
                    size_t ia = eisa_act[a];
                    double ra = rt[ia];
                    while (p_lo < n_act && rt[eisa_act[p_lo]] < ra + rt_lo) p_lo++;
                    while (p_hi < n_act && rt[eisa_act[p_hi]] <= ra + rt_hi) p_hi++;
                    if (p_lo >= p_hi) continue;
                    size_t start_b = std::max(p_lo, a + 1);
                    for (size_t b = start_b; b < p_hi; ++b) {
                        size_t ib = eisa_act[b];
                        double dm_ab = std::abs(mz[ia] - mz[ib]);
                        if (dm_ab <= 14.0) continue;
                        double r_ab = fast_cor(ia, ib);
                        if (r_ab < cor_eisa) continue;
                        size_t par = (mz[ia] > mz[ib]) ? ia : ib;
                        size_t chd = (mz[ia] > mz[ib]) ? ib : ia;
                        double d_eff = std::max(0.0, std::min(deltart, std::abs(rt[par] - rt[chd]) - shift));
                        all_edges.push_back({par, chd, win_id, r_ab, d_eff, dm_ab, false, 1.0, 0.0, 2.0, -1e9});
                    }
                }
            };

            collect_window_edges(0.0, 0);
            for (int w = 0; w < n_wins; ++w) {
                collect_window_edges(valid_shifts[w], w + 1);
            }

            if (!all_edges.empty()) {
                // Group edges by unique parent for OpenMP-parallel stoichiometric evaluation
                std::vector<size_t> edge_ord(all_edges.size());
                std::iota(edge_ord.begin(), edge_ord.end(), 0);
                std::sort(edge_ord.begin(), edge_ord.end(), [&](size_t a, size_t b) {
                    return all_edges[a].p < all_edges[b].p;
                });
                std::vector<std::pair<size_t, size_t>> p_ranges;
                size_t cur_pos = 0;
                while (cur_pos < edge_ord.size()) {
                    size_t nxt = cur_pos + 1;
                    while (nxt < edge_ord.size() && all_edges[edge_ord[nxt]].p == all_edges[edge_ord[cur_pos]].p) nxt++;
                    p_ranges.push_back({cur_pos, nxt});
                    cur_pos = nxt;
                }

                // Pre-parse child formulas for isotope-gated bidirectional check
                std::vector<std::map<std::string, int>> parsed_formulas(n);
                for (size_t idx_a : eisa_act) {
                    int dz = 0;
                    parsed_formulas[idx_a] = parse_formula(out[idx_a].formula, dz);
                }

                const double probe_shifts[4] = {-0.23, -0.11, 0.11, 0.23};
#ifdef _OPENMP
#pragma omp parallel for schedule(dynamic) num_threads(actual_t) if(actual_t > 1)
#endif
                for (size_t g = 0; g < p_ranges.size(); ++g) {
                    size_t r_beg = p_ranges[g].first;
                    size_t r_end = p_ranges[g].second;
                    size_t p_idx = all_edges[edge_ord[r_beg]].p;
                    const auto& p_counts = parsed_formulas[p_idx];

                    std::vector<std::string> p_syms;
                    std::string min_s, max_s;
                    for (const auto& kv : p_counts) {
                        if (kv.second > 0) {
                            p_syms.push_back(kv.first);
                            min_s += kv.first + "0";
                            max_s += kv.first + std::to_string(kv.second);
                        }
                    }
                    auto loss_elems = build_decomp_elements(p_syms, min_s, max_s);
                    size_t ne = loss_elems.size();
                    if (ne == 0) continue;

                    std::vector<double> min_rem(ne, 0.0), max_rem(ne, 0.0);
                    for (int k = static_cast<int>(ne) - 1; k >= 0; --k) {
                        double mn = loss_elems[k].min_count * loss_elems[k].mass;
                        double mx = loss_elems[k].max_count * loss_elems[k].mass;
                        min_rem[k] = (k == static_cast<int>(ne) - 1) ? mn : (min_rem[k + 1] + mn);
                        max_rem[k] = (k == static_cast<int>(ne) - 1) ? mx : (max_rem[k + 1] + mx);
                    }

                    double tol_da = window + std::max(std::sqrt(2.0) * ppm * 1e-6 * mz[p_idx], 0.002);
                    std::vector<int> cur_c(ne, 0);

                    for (size_t pos_k = r_beg; pos_k < r_end; ++pos_k) {
                        EisaEdge& e = all_edges[edge_ord[pos_k]];
                        std::fill(cur_c.begin(), cur_c.end(), 0);
                        if (!dfs_has_valid_formula(0, e.dm, loss_elems, cur_c, tol_da, min_rem, max_rem, 0, golden_rules)) {
                            continue;
                        }
                        e.fwd_pass = true;

                        int probe_hits = 0;
                        for (double sh : probe_shifts) {
                            double pm = e.dm + sh;
                            if (pm > 0.0) {
                                std::fill(cur_c.begin(), cur_c.end(), 0);
                                if (dfs_has_valid_formula(0, pm, loss_elems, cur_c, tol_da, min_rem, max_rem, 0, golden_rules)) {
                                    probe_hits++;
                                }
                            }
                        }
                        e.null_dens = (static_cast<double>(probe_hits) + 0.5) / 5.0;

                        if (out[e.c].n_isotopes >= 1 && !parsed_formulas[e.c].empty()) {
                            bool sub_ok = true;
                            for (const auto& kv : parsed_formulas[e.c]) {
                                auto it_p = p_counts.find(kv.first);
                                int p_cnt = (it_p == p_counts.end()) ? 0 : it_p->second;
                                if (kv.second > p_cnt) {
                                    sub_ok = false;
                                    break;
                                }
                            }
                            if (!sub_ok) e.bidir_pen = -4.0;
                        }

                        double lsd = 2.0;
                        calc_log_ratio_sd(sample_mat[e.p], sample_mat[e.c], lsd);
                        e.log_sd = lsd;
                    }
                }

                // Calibrate decoy kinetic background (sd0, z0)
                std::vector<double> dec_lsds, dec_zs;
                for (const auto& e : all_edges) {
                    if (e.win_id > 0 && e.fwd_pass) {
                        dec_lsds.push_back(e.log_sd);
                        dec_zs.push_back(std::atanh(std::min(0.9999, e.r)));
                    }
                }
                double sd0 = 0.8;
                double z0 = std::atanh(std::min(0.9999, cor_eisa));
                if (dec_lsds.size() >= 20) {
                    sd0 = calc_median_vec(std::move(dec_lsds));
                    z0 = calc_median_vec(std::move(dec_zs));
                }

                const double hor_pi = 3.14159265358979323846;
                double rt_const = std::log(std::sqrt(2.0 / hor_pi) * deltart / sigma_rt);
                double sd_denom = std::max(0.25, 0.5 * sd0);

                for (auto& e : all_edges) {
                    if (!e.fwd_pass) continue;
                    double s_rt = -0.5 * (e.drt_eff / sigma_rt) * (e.drt_eff / sigma_rt) + rt_const;
                    s_rt = std::max(-8.0, std::min(5.0, s_rt));

                    double s_lsd = -(e.log_sd - sd0) / sd_denom;
                    s_lsd = std::max(-4.0, std::min(4.0, s_lsd));

                    double s_r = 0.0;
                    if (n_samples >= 6) {
                        s_r = std::atanh(std::min(0.9999, e.r)) - z0;
                        s_r = std::max(-2.0, std::min(3.0, s_r));
                    }

                    double ambig_pen = 0.0;
                    if (out[e.p].n_isotopes == 0 && out[e.p].n_candidates > 20) {
                        ambig_pen = -0.5 * std::log(static_cast<double>(out[e.p].n_candidates) / 20.0);
                    }
                    double s_chem = -std::log(e.null_dens) - e.dm / 150.0 + e.bidir_pen + ambig_pen;
                    e.llr = s_rt + s_lsd + s_r + s_chem;
                }

                // Group passing target edges by child c
                std::map<size_t, std::vector<size_t>> tgt_by_c;
                std::map<std::pair<int, size_t>, std::vector<size_t>> dec_by_wc;
                for (size_t k = 0; k < all_edges.size(); ++k) {
                    if (!all_edges[k].fwd_pass) continue;
                    if (all_edges[k].win_id == 0) {
                        tgt_by_c[all_edges[k].c].push_back(k);
                    } else {
                        dec_by_wc[{all_edges[k].win_id, all_edges[k].c}].push_back(k);
                    }
                }

                // Set defaults for evaluated active pool
                for (size_t idx_a : eisa_act) {
                    out[idx_a].p_eisa = 0.0;
                    if (eisa_fdr > 0.0 && eisa_fdr <= 1.0 && n_wins > 0 && dec_by_wc.size() >= 20) {
                        out[idx_a].eisa_qvalue = 1.0;
                    }
                }

                if (!tgt_by_c.empty()) {
                    // DAG-EM (6 iterations)
                    double lp = -1.5;
                    if (n_act >= 20) {
                        for (int it = 0; it < 6; ++it) {
                            double sum_eisa = 0.0;
                            for (const auto& kv : tgt_by_c) {
                                double w_sum = 0.0;
                                for (size_t ek : kv.second) {
                                    double x = std::max(-30.0, std::min(30.0, all_edges[ek].llr + lp));
                                    w_sum += std::exp(x);
                                }
                                sum_eisa += w_sum / (1.0 + w_sum);
                            }
                            double pi_hat = std::max(0.005, std::min(0.80, sum_eisa / static_cast<double>(n_act)));
                            lp = std::log(pi_hat / (1.0 - pi_hat));
                        }
                    }

                    struct ChildEval {
                        size_t c;
                        size_t best_p;
                        double p_eisa;
                        double score;
                    };
                    std::vector<ChildEval> c_evals;
                    c_evals.reserve(tgt_by_c.size());

                    for (const auto& kv : tgt_by_c) {
                        double w_sum = 0.0;
                        double max_llr = -1e18;
                        size_t bp = all_edges[kv.second[0]].p;
                        for (size_t ek : kv.second) {
                            double l = all_edges[ek].llr;
                            double x = std::max(-30.0, std::min(30.0, l + lp));
                            w_sum += std::exp(x);
                            if (l > max_llr) {
                                max_llr = l;
                                bp = all_edges[ek].p;
                            }
                        }
                        double pe = w_sum / (1.0 + w_sum);
                        double sum_exp_shift = 0.0;
                        for (size_t ek : kv.second) {
                            sum_exp_shift += std::exp(all_edges[ek].llr - max_llr);
                        }
                        double lse_score = max_llr + std::log(sum_exp_shift);
                        out[kv.first].p_eisa = pe;
                        c_evals.push_back({kv.first, bp, pe, lse_score});
                    }

                    // Multi-shift Target-Decoy empirical q-value
                    std::vector<double> dec_scores;
                    dec_scores.reserve(dec_by_wc.size());
                    for (const auto& kv : dec_by_wc) {
                        double max_llr = -1e18;
                        for (size_t ek : kv.second) {
                            if (all_edges[ek].llr > max_llr) max_llr = all_edges[ek].llr;
                        }
                        double se = 0.0;
                        for (size_t ek : kv.second) se += std::exp(all_edges[ek].llr - max_llr);
                        dec_scores.push_back(max_llr + std::log(se));
                    }

                    bool use_fdr_gate = (eisa_fdr > 0.0 && eisa_fdr <= 1.0 && n_wins > 0 && dec_scores.size() >= 20);
                    if (use_fdr_gate) {
                        std::sort(dec_scores.begin(), dec_scores.end());
                        std::sort(c_evals.begin(), c_evals.end(), [](const ChildEval& a, const ChildEval& b) {
                            if (a.score != b.score) return a.score > b.score;
                            if (a.p_eisa != b.p_eisa) return a.p_eisa > b.p_eisa;
                            return a.c < b.c;
                        });
                        size_t m_tgt = c_evals.size();
                        std::vector<double> qvals(m_tgt, 1.0);
                        for (size_t rank_i = 0; rank_i < m_tgt; ++rank_i) {
                            auto it_d = std::lower_bound(dec_scores.begin(), dec_scores.end(), c_evals[rank_i].score - 1e-12);
                            size_t n_ge = static_cast<size_t>(dec_scores.end() - it_d);
                            double fdr_raw = (static_cast<double>(n_ge) / static_cast<double>(n_wins)) / static_cast<double>(rank_i + 1);
                            qvals[rank_i] = std::min(1.0, fdr_raw);
                        }
                        for (int ri = static_cast<int>(m_tgt) - 2; ri >= 0; --ri) {
                            if (qvals[ri + 1] < qvals[ri]) qvals[ri] = qvals[ri + 1];
                        }
                        for (size_t rank_i = 0; rank_i < m_tgt; ++rank_i) {
                            size_t c_idx = c_evals[rank_i].c;
                            out[c_idx].eisa_qvalue = qvals[rank_i];
                            if (qvals[rank_i] <= eisa_fdr && c_evals[rank_i].p_eisa >= 0.50) {
                                size_t p_idx = c_evals[rank_i].best_p;
                                eisa_parent_id[c_idx] = static_cast<int>(p_idx + 1);
                                out[p_idx].n_eisa++;
                                std::ostringstream oss;
                                oss << "dm=" << std::fixed << std::setprecision(3) << (mz[p_idx] - mz[c_idx]) << " Da";
                                out[c_idx].kinship_note = oss.str();
                            }
                        }
                    } else {
                        for (const auto& ce : c_evals) {
                            if (ce.p_eisa >= 0.50) {
                                eisa_parent_id[ce.c] = static_cast<int>(ce.best_p + 1);
                                out[ce.best_p].n_eisa++;
                                std::ostringstream oss;
                                oss << "dm=" << std::fixed << std::setprecision(3) << (mz[ce.best_p] - mz[ce.c]) << " Da";
                                out[ce.c].kinship_note = oss.str();
                            }
                        }
                    }
                }
            }
        }
    }

    for (size_t i = 0; i < n; ++i) {
        if (iso_parent_id[i] != 0) {
            out[i].peak_type = "isotope";
            out[i].parent_id = iso_parent_id[i];
        } else if (adduct_parent_id[i] != 0) {
            out[i].peak_type = "adduct";
            out[i].parent_id = adduct_parent_id[i];
        } else if (eisa_parent_id[i] != 0) {
            out[i].peak_type = "eisa";
            out[i].parent_id = eisa_parent_id[i];
        } else if (out[i].n_candidates > 0) {
            out[i].peak_type = "monoisotopic";
            out[i].parent_id = 0;
        } else {
            out[i].peak_type = "artifact";
            out[i].parent_id = 0;
        }
    }

    // Step 4: Run-level chromatographic / time-series background tagging
    // (exogenous homologous polymer & salt ladders, dominant-protected bleed streaks,
    //  optional blank subtraction, optional cohort constant low-CV background)
    if (flag_background) {
        std::vector<size_t> mono_ord;
        mono_ord.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            if (out[i].peak_type == "monoisotopic") mono_ord.push_back(i);
        }
        size_t nm = mono_ord.size();
        if (nm > 0) {
            std::sort(mono_ord.begin(), mono_ord.end(), [&](size_t a, size_t b) {
                return mz[a] < mz[b];
            });
            std::vector<double> m_sorted(nm), r_sorted(nm), int_sorted(nm);
            for (size_t k = 0; k < nm; ++k) {
                size_t i = mono_ord[k];
                m_sorted[k] = mz[i];
                r_sorted[k] = rt[i];
                int_sorted[k] = mean_int[i];
            }

            // Stage 4A: Pure first-principles, zero-library de novo repeat-unit discovery
            int eff_min_chain = std::max(3, min_chain_len);
            double sdt = std::max(deltart, 5.0);
            struct SeriesHit {
                std::string tag;
                double dm;
                std::vector<bool> mask;
            };
            std::vector<SeriesHit> series_hits;

            auto eval_mono_chain = [&](double step) {
                ChainResult up = flag_chain_cpp(m_sorted, r_sorted, step, -5.0, 60.0, ppm, eff_min_chain);
                ChainResult dn = flag_chain_cpp(m_sorted, r_sorted, step, -60.0, 5.0, ppm, eff_min_chain);
                ChainResult u;
                u.hit.assign(nm, false);
                u.max_len = std::max(up.max_len, dn.max_len);
                u.n_hit = 0;
                for (size_t k = 0; k < nm; ++k) {
                    if (up.hit[k] || dn.hit[k]) {
                        u.hit[k] = true;
                        u.n_hit++;
                    }
                }
                return u;
            };

            auto decoy_mean = [&](double step, bool co_only) {
                static const double shifts[4] = {-0.23, -0.11, 0.11, 0.23};
                double tot = 0.0;
                for (double sh : shifts) {
                    if (co_only) {
                        tot += static_cast<double>(
                            flag_chain_cpp(m_sorted, r_sorted, step + sh, -sdt, sdt, ppm, eff_min_chain).n_hit
                        );
                    } else {
                        tot += static_cast<double>(eval_mono_chain(step + sh).n_hit);
                    }
                }
                return 0.25 * tot;
            };

            if (nm >= static_cast<size_t>(eff_min_chain)) {
                std::vector<double> all_60, all_co;
                all_60.reserve(nm * 4);
                all_co.reserve(nm * 2);
                for (size_t u = 0; u + 1 < nm; ++u) {
                    if (!std::isfinite(r_sorted[u])) continue;
                    auto it_hi = std::upper_bound(m_sorted.begin() + u + 1, m_sorted.end(), m_sorted[u] + 200.0);
                    size_t hi = static_cast<size_t>(it_hi - m_sorted.begin());
                    for (size_t v = u + 1; v < hi; ++v) {
                        double dm = m_sorted[v] - m_sorted[u];
                        if (dm < 14.0) continue;
                        double drt = std::abs(r_sorted[v] - r_sorted[u]);
                        if (std::isfinite(drt) && drt <= 60.0) {
                            all_60.push_back(dm);
                            if (drt <= sdt) all_co.push_back(dm);
                        }
                    }
                }

                size_t min_bin = static_cast<size_t>(std::max(3, eff_min_chain - 1));
                auto modes_co = extract_dm_modes_cpp(all_co, min_bin, 40);
                auto modes_60 = extract_dm_modes_cpp(all_60, min_bin, 100);
                std::vector<double> modes;
                for (double m : modes_co) {
                    bool dup = false;
                    for (double k : modes) if (std::abs(m - k) <= 0.006) { dup = true; break; }
                    if (!dup) modes.push_back(m);
                }
                for (double m : modes_60) {
                    bool dup = false;
                    for (double k : modes) if (std::abs(m - k) <= 0.006) { dup = true; break; }
                    if (!dup) modes.push_back(m);
                }
                std::sort(modes.begin(), modes.end());

                std::vector<double> accepted_dms;
                for (double dm_m : modes) {
                    bool is_hc = false;
                    for (int mult = 1; mult <= 14; ++mult) {
                        if (std::abs(dm_m - mult * 14.015650) <= 0.0035) { is_hc = true; break; }
                    }
                    if (is_hc) continue;

                    bool is_harm_prev = false;
                    for (double pdm : accepted_dms) {
                        for (int mult = 2; mult <= 5; ++mult) {
                            if (std::abs(dm_m - mult * pdm) <= 0.015) { is_harm_prev = true; break; }
                        }
                        if (is_harm_prev) break;
                    }
                    if (is_harm_prev) continue;

                    ChainResult ev_m = eval_mono_chain(dm_m);
                    ChainResult ev_co = flag_chain_cpp(m_sorted, r_sorted, dm_m, -sdt, sdt, ppm, eff_min_chain);
                    if (ev_m.n_hit < static_cast<size_t>(eff_min_chain) &&
                        ev_co.n_hit < static_cast<size_t>(eff_min_chain)) {
                        continue;
                    }

                    bool chno_ok = is_chno_monomer_cpp(dm_m);
                    if (!chno_ok) {
                        if (ev_co.n_hit >= static_cast<size_t>(eff_min_chain) &&
                            static_cast<double>(ev_co.n_hit) >= 0.5 * static_cast<double>(ev_m.n_hit)) {
                            double dec = decoy_mean(dm_m, true);
                            double fdr = dec / static_cast<double>(std::max<size_t>(1, ev_co.n_hit));
                            if (fdr <= 0.05) {
                                std::ostringstream oss;
                                oss << "abiological_salt_dm=" << std::fixed << std::setprecision(3) << dm_m;
                                series_hits.push_back({oss.str(), dm_m, std::move(ev_co.hit)});
                                accepted_dms.push_back(dm_m);
                            }
                        } else if (dm_m >= 40.0 && ev_m.n_hit >= static_cast<size_t>(eff_min_chain)) {
                            double dec = decoy_mean(dm_m, false);
                            double fdr = dec / static_cast<double>(std::max<size_t>(1, ev_m.n_hit));
                            if (fdr <= 0.05) {
                                std::ostringstream oss;
                                oss << "abiological_series_dm=" << std::fixed << std::setprecision(3) << dm_m;
                                series_hits.push_back({oss.str(), dm_m, std::move(ev_m.hit)});
                                accepted_dms.push_back(dm_m);
                            }
                        }
                    } else if (dm_m >= 40.0 && ev_m.max_len >= 6) {
                        ChainResult ev2 = eval_mono_chain(2.0 * dm_m);
                        bool is_poly = (ev_m.max_len >= 8 && ev2.max_len >= 4) ||
                                       (ev_m.max_len >= 6 && ev2.max_len >= 5);
                        if (is_poly) {
                            double fdr1 = decoy_mean(dm_m, false) / static_cast<double>(std::max<size_t>(1, ev_m.n_hit));
                            double fdr2 = decoy_mean(2.0 * dm_m, false) / static_cast<double>(std::max<size_t>(1, ev2.n_hit));
                            if (fdr1 <= 0.05 && fdr2 <= 0.05) {
                                std::ostringstream oss;
                                oss << "harmonic_series_dm=" << std::fixed << std::setprecision(3) << dm_m;
                                series_hits.push_back({oss.str(), dm_m, std::move(ev_m.hit)});
                                accepted_dms.push_back(dm_m);
                            }
                        }
                    }
                }
            }

            std::vector<SeriesHit> custom_hits;
            for (double cs : bg_steps) {
                if (std::isfinite(cs) && cs > 1.0) {
                    ChainResult ev_c = eval_mono_chain(cs);
                    if (ev_c.n_hit >= static_cast<size_t>(eff_min_chain)) {
                        std::ostringstream oss;
                        oss << "custom_series_dm=" << std::fixed << std::setprecision(3) << cs;
                        custom_hits.push_back({oss.str(), cs, std::move(ev_c.hit)});
                    }
                }
            }

            // Stage 4B: Dominant-peak-protected bleed / carryover streaks
            double rt_min = rt[0], rt_max = rt[0];
            bool first_rt = true;
            for (size_t i = 0; i < n; ++i) {
                if (std::isfinite(rt[i])) {
                    if (first_rt) {
                        rt_min = rt[i];
                        rt_max = rt[i];
                        first_rt = false;
                    } else {
                        if (rt[i] < rt_min) rt_min = rt[i];
                        if (rt[i] > rt_max) rt_max = rt[i];
                    }
                }
            }
            double rt_range = first_rt ? 0.0 : (rt_max - rt_min);
            double min_span = std::max(120.0, 0.15 * rt_range);
            std::vector<bool> bleed_hit(nm, false);
            for (size_t k = 0; k < nm; ++k) {
                double mk = m_sorted[k];
                double tol = std::max(ppm * 1e-6 * mk, 0.002);
                auto it_lo = std::lower_bound(m_sorted.begin(), m_sorted.end(), mk - tol);
                auto it_hi = std::upper_bound(it_lo, m_sorted.end(), mk + tol);
                size_t lo = static_cast<size_t>(it_lo - m_sorted.begin());
                size_t hi = static_cast<size_t>(it_hi - m_sorted.begin());
                if (hi - lo >= 4) {
                    std::vector<double> rts;
                    std::vector<double> ints;
                    rts.reserve(hi - lo);
                    ints.reserve(hi - lo);
                    for (size_t j = lo; j < hi; ++j) {
                        if (std::isfinite(r_sorted[j])) rts.push_back(r_sorted[j]);
                        ints.push_back(int_sorted[j]);
                    }
                    if (rts.size() >= 4) {
                        std::sort(rts.begin(), rts.end());
                        size_t n_cl = 1;
                        for (size_t t = 1; t < rts.size(); ++t) {
                            if (rts[t] - rts[t - 1] > 15.0) n_cl++;
                        }
                        double span = rts.back() - rts.front();
                        if (n_cl >= 4 && span >= min_span) {
                            double med_i = calc_median_vec(ints);
                            double max_i = *std::max_element(ints.begin(), ints.end());
                            if (max_i < 5.0 * med_i || int_sorted[k] < 0.25 * max_i) {
                                bleed_hit[k] = true;
                            }
                        }
                    }
                }
            }

            // Stage 4C: Optional blank subtraction
            std::vector<bool> blank_hit(nm, false);
            if (!blank_cols.empty() && sample_mat.size() == n && !sample_mat.empty()) {
                size_t n_samp_cols = sample_mat[0].size();
                std::vector<bool> is_blank(n_samp_cols, false);
                for (int bc : blank_cols) {
                    if (bc >= 0 && static_cast<size_t>(bc) < n_samp_cols) is_blank[bc] = true;
                }
                std::vector<size_t> b_cols, s_cols;
                for (size_t c = 0; c < n_samp_cols; ++c) {
                    if (is_blank[c]) b_cols.push_back(c);
                    else s_cols.push_back(c);
                }
                if (!b_cols.empty() && !s_cols.empty()) {
                    for (size_t k = 0; k < nm; ++k) {
                        size_t i = mono_ord[k];
                        const auto& row_vals = sample_mat[i];
                        double sb = 0.0, ss = 0.0;
                        for (size_t c : b_cols) {
                            double v = (c < row_vals.size() && std::isfinite(row_vals[c]) && row_vals[c] > 0.0) ? row_vals[c] : 0.0;
                            sb += v;
                        }
                        for (size_t c : s_cols) {
                            double v = (c < row_vals.size() && std::isfinite(row_vals[c]) && row_vals[c] > 0.0) ? row_vals[c] : 0.0;
                            ss += v;
                        }
                        double mean_b = sb / static_cast<double>(b_cols.size());
                        double mean_s = ss / static_cast<double>(s_cols.size());
                        if (mean_b > 0.0 && mean_s < blank_fold * mean_b) {
                            blank_hit[k] = true;
                        }
                    }
                }
            }

            // Stage 4D: Optional cohort constant low-CV background
            std::vector<bool> const_hit(nm, false);
            if (bg_cv_cutoff > 0.0 && has_mat && sample_mat[0].size() >= 15) {
                size_t n_samp = sample_mat[0].size();
                for (size_t k = 0; k < nm; ++k) {
                    size_t i = mono_ord[k];
                    const auto& row_vals = sample_mat[i];
                    size_t m_cols = std::min(n_samp, row_vals.size());
                    size_t n_pos = 0;
                    double sum_v = 0.0;
                    for (size_t c = 0; c < m_cols; ++c) {
                        if (std::isfinite(row_vals[c]) && row_vals[c] > 0.0) {
                            sum_v += row_vals[c];
                            n_pos++;
                        }
                    }
                    double det_frac = static_cast<double>(n_pos) / static_cast<double>(n_samp);
                    if (det_frac >= 0.85 && n_pos >= 3 && sum_v > 0.0) {
                        double mean_pos = sum_v / static_cast<double>(n_pos);
                        double ss = 0.0;
                        for (size_t c = 0; c < m_cols; ++c) {
                            if (std::isfinite(row_vals[c]) && row_vals[c] > 0.0) {
                                double d = row_vals[c] - mean_pos;
                                ss += d * d;
                            }
                        }
                        double sd = std::sqrt(ss / static_cast<double>(n_pos - 1));
                        double cv = sd / mean_pos;
                        if (cv < bg_cv_cutoff) const_hit[k] = true;
                    }
                }
            }

            for (size_t k = 0; k < nm; ++k) {
                std::string note;
                auto add_tag = [&](const std::string& t) {
                    if (!note.empty()) note += ";";
                    note += t;
                };
                if (blank_hit[k]) add_tag("blank_bg");
                for (const auto& sh : series_hits) {
                    if (sh.mask[k]) add_tag(sh.tag);
                }
                for (const auto& ch : custom_hits) {
                    if (ch.mask[k]) add_tag(ch.tag);
                }
                if (bleed_hit[k]) add_tag("bleed_streak");
                if (const_hit[k]) add_tag("constant_bg");
                if (!note.empty()) {
                    size_t i = mono_ord[k];
                    out[i].peak_type = "background";
                    out[i].kinship_note = note;
                }
            }
        }
    }

    // Stage 5A: Post-Stage 4 Zero-Library De Novo Non-Biological Adduct Discovery
    if (detect_adducts && has_mat) {
        std::vector<size_t> pool;
        pool.reserve(n);
        for (size_t i = 0; i < n; ++i) {
            if (out[i].peak_type == "monoisotopic" && std::isfinite(rt[i])) {
                pool.push_back(i);
            }
        }
        if (pool.size() >= 10) {
            std::sort(pool.begin(), pool.end(), [&](size_t a, size_t b) { return rt[a] < rt[b]; });
            double rt_span = rt[pool.back()] - rt[pool.front()];
            std::vector<double> valid_shifts;
            for (double sh : {60.0, 90.0, 120.0}) {
                if (sh + ad_rt_max < 0.7 * rt_span) valid_shifts.push_back(sh);
            }
            if (!valid_shifts.empty()) {
                struct DnPair {
                    size_t light;
                    size_t heavy;
                    double dm;
                    double r_ab;
                    double drt_ab;
                };
                auto collect_dn_pairs = [&](double shift) {
                    std::vector<DnPair> pairs;
                    size_t np = pool.size();
                    size_t p_lo = 0, p_hi = 0;
                    for (size_t a = 0; a < np; ++a) {
                        size_t ia = pool[a];
                        double ra = rt[ia];
                        while (p_lo < np && rt[pool[p_lo]] < ra + shift) p_lo++;
                        while (p_hi < np && rt[pool[p_hi]] <= ra + shift + ad_rt_max) p_hi++;
                        size_t start_b = std::max(p_lo, a + 1);
                        for (size_t b = start_b; b < p_hi; ++b) {
                            size_t ib = pool[b];
                            double dm_ab = std::abs(mz[ia] - mz[ib]);
                            if (dm_ab < 15.0 || dm_ab > 200.0) continue;
                            size_t light = (mz[ia] < mz[ib]) ? ia : ib;
                            size_t heavy = (mz[ia] < mz[ib]) ? ib : ia;
                            if (out[light].n_candidates == 0) continue;
                            double r_ab = fast_cor(ia, ib);
                            if (r_ab < ad_cor_min) continue;
                            if (n_samples <= 5) {
                                double lsd = 0.0;
                                if (!calc_log_ratio_sd(sample_mat[light], sample_mat[heavy], lsd) || lsd > lsd_max_small) {
                                    continue;
                                }
                            }
                            pairs.push_back({light, heavy, mz[heavy] - mz[light], r_ab, std::abs(rt[heavy] - rt[light])});
                        }
                    }
                    return pairs;
                };

                auto tgt_pairs = collect_dn_pairs(0.0);
                if (tgt_pairs.size() >= 5) {
                    std::vector<double> tgt_dms;
                    tgt_dms.reserve(tgt_pairs.size());
                    for (const auto& p : tgt_pairs) tgt_dms.push_back(p.dm);

                    auto modes = extract_dm_modes_cpp(tgt_dms, 3, 20);
                    if (!modes.empty()) {
                        std::vector<std::vector<DnPair>> dec_sets;
                        dec_sets.reserve(valid_shifts.size());
                        for (double sh : valid_shifts) {
                            dec_sets.push_back(collect_dn_pairs(sh));
                        }

                        struct DnEdge {
                            size_t light;
                            size_t heavy;
                            double score;
                            std::string label;
                        };
                        std::vector<DnEdge> dn_edges;

                        for (double dm_m : modes) {
                            if (is_bio_neutral_loss_dm_cpp(dm_m)) continue;

                            std::vector<size_t> hit_idx;
                            std::vector<size_t> uniq_h_vec;
                            for (size_t k = 0; k < tgt_pairs.size(); ++k) {
                                double tol_m = window + std::max(std::sqrt(2.0) * ppm * 1e-6 * mz[tgt_pairs[k].heavy], 0.003);
                                if (std::abs(tgt_pairs[k].dm - dm_m) <= tol_m) {
                                    hit_idx.push_back(k);
                                    uniq_h_vec.push_back(tgt_pairs[k].heavy);
                                }
                            }
                            std::sort(uniq_h_vec.begin(), uniq_h_vec.end());
                            uniq_h_vec.erase(std::unique(uniq_h_vec.begin(), uniq_h_vec.end()), uniq_h_vec.end());
                            if (uniq_h_vec.size() < 5) continue;

                            double dec_sum = 0.0;
                            for (const auto& ds : dec_sets) {
                                size_t dc = 0;
                                for (const auto& dp : ds) {
                                    double tol_d = window + std::max(0.005, std::sqrt(2.0) * ppm * 1e-6 * mz[dp.heavy]);
                                    if (std::abs(dp.dm - dm_m) <= tol_d) dc++;
                                }
                                dec_sum += static_cast<double>(dc);
                            }
                            double dec_mean = dec_sum / static_cast<double>(dec_sets.size());
                            double fdr = dec_mean / static_cast<double>(std::max<size_t>(1, hit_idx.size()));
                            if (fdr > 0.05) continue;

                            std::ostringstream oss;
                            oss << "denovo_adduct_dm=" << std::fixed << std::setprecision(3) << dm_m;
                            std::string lbl = oss.str();
                            for (size_t k : hit_idx) {
                                const auto& p = tgt_pairs[k];
                                double sc = p.r_ab - p.drt_ab / std::max(sigma_rt, 0.5);
                                dn_edges.push_back({p.light, p.heavy, sc, lbl});
                            }
                        }

                        if (!dn_edges.empty()) {
                            std::sort(dn_edges.begin(), dn_edges.end(), [&](const DnEdge& x, const DnEdge& y) {
                                if (mz[x.heavy] != mz[y.heavy]) return mz[x.heavy] < mz[y.heavy];
                                if (x.heavy != y.heavy) return x.heavy < y.heavy;
                                return x.score > y.score;
                            });
                            std::vector<bool> dn_assigned(n, false);
                            size_t pos = 0;
                            while (pos < dn_edges.size()) {
                                size_t h_idx = dn_edges[pos].heavy;
                                int best_k = -1;
                                size_t end_pos = pos;
                                while (end_pos < dn_edges.size() && dn_edges[end_pos].heavy == h_idx) {
                                    size_t l_idx = dn_edges[end_pos].light;
                                    if (!dn_assigned[l_idx]) {
                                        if (best_k < 0 || dn_edges[end_pos].score > dn_edges[best_k].score) {
                                            best_k = static_cast<int>(end_pos);
                                        }
                                    }
                                    end_pos++;
                                }
                                if (best_k >= 0) {
                                    size_t l_idx = dn_edges[best_k].light;
                                    dn_assigned[h_idx] = true;
                                    out[h_idx].peak_type = "adduct";
                                    out[h_idx].parent_id = static_cast<int>(l_idx + 1);
                                    out[h_idx].kinship_note = dn_edges[best_k].label;
                                    out[l_idx].n_adducts++;
                                }
                                pos = end_pos;
                            }
                        }
                    }
                }
            }
        }
    }

    // Stage 5B: Ancestry Propagation & User-Facing Role Assignment
    for (size_t i = 0; i < n; ++i) {
        size_t root = i;
        for (int hop = 0; hop < 10; ++hop) {
            int p_id = out[root].parent_id;
            if (p_id <= 0 || static_cast<size_t>(p_id) > n) break;
            size_t nxt = static_cast<size_t>(p_id - 1);
            if (nxt == root) break;
            root = nxt;
        }
        if (out[i].peak_type == "artifact") {
            out[i].feature_role = "artifact";
            out[i].compound_id = 0;
        } else if (out[i].peak_type == "background") {
            out[i].feature_role = "background";
            out[i].compound_id = 0;
        } else if (out[i].peak_type == "monoisotopic") {
            out[i].feature_role = "substance";
            out[i].compound_id = static_cast<int>(i + 1);
        } else if (out[root].peak_type == "background") {
            out[i].feature_role = "background_derivative";
            out[i].compound_id = 0;
            if (!out[i].kinship_note.empty()) out[i].kinship_note += ";";
            out[i].kinship_note += "bg_ancestor";
        } else if (out[root].peak_type == "monoisotopic") {
            out[i].feature_role = "substance_derivative";
            out[i].compound_id = static_cast<int>(root + 1);
        } else {
            out[i].feature_role = "artifact";
            out[i].compound_id = 0;
        }
    }

    return out;
}

} // namespace envi_iso

#endif // HORIZON_CORE_HPP
