\name{cleanmzrt}
\alias{cleanmzrt}
\title{Filter Artifacts and Annotate Formulas in an xcms/mzrt Peak Table using HORIZON}
\usage{
cleanmzrt(
  list,
  adduct = "[M+H]+",
  charge = 0,
  window = 0,
  ppm = 5,
  deltart = 2,
  cor_cutoff = 0.8,
  elements = list(C = c(1, 80), H = c(0, 160), N = c(0, 30), O = c(0, 40), P = c(0, 6), S
    = c(0, 6)),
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
  blank_fold = 3,
  bg_cv_cutoff = NA_real_,
  min_chain_len = 4L,
  bg_steps = NULL,
  min_mz_tol = 0.001
)
}
\arguments{
\item{list}{An \code{mzrt} list object containing at least \code{mz} and
\code{rt} numeric vectors and an optional intensity matrix/data.frame
\code{data}.}

\item{adduct}{Character vector of ESI adduct names (e.g. \code{"[M+H]+"},
\code{"[M-H]-"}, \code{c("[M-H]-", "[M+HCOO]-")}) or \code{NULL} for
neutral/radical ions governed by \code{charge}. Default \code{"[M+H]+"}.}

\item{charge}{Integer charge state when \code{adduct = NULL} (default: 0).}

\item{window}{Numeric absolute mass tolerance in Da added to \code{ppm}
(default: 0 for pure ppm window).}

\item{ppm}{Numeric relative mass tolerance in ppm (default: 5).}

\item{deltart}{Numeric retention time window in seconds for grouping
co-eluting isotopologue peaks (default: 2).}

\item{cor_cutoff}{Numeric minimum Pearson correlation across samples (when
\code{ncol(list$data) >= 3}) required to link co-eluting isotopologues
(default: 0.8; set 0 to disable correlation check).}

\item{elements}{Named list of element bounds passed to \code{\link{getformula}}.}

\item{golden_rules}{Logical, whether to enforce Fiehn Seven Golden Rules
(default: TRUE).}

\item{remove_artifacts}{Logical, if TRUE (default), subset the returned
\code{mzrt} object to remove peaks flagged as \code{"artifact"}.}

\item{remove_isotopes}{Logical, if TRUE, also remove redundant \eqn{M+1/M+2}
isotopologue peaks from the feature table after using them for formula
scoring (default: FALSE).}

\item{eisa}{Logical. If \code{TRUE}, performs probabilistic DAG-EM Enhanced
In-Source Fragmentation/Annotation (EISA) directly from MS1 multi-sample
data. Default is \code{FALSE}.}

\item{remove_eisa}{Logical. If \code{TRUE}, removes detected in-source fragment
peaks from the returned feature table. If \code{FALSE} (default), in-source
fragments are retained in the table with \code{peak_type = "eisa"} and
\code{parent_id} referencing their precursor ion index.}

\item{cor_eisa}{Numeric. Minimum cross-sample Pearson correlation coefficient
for in-source fragment pairing (default 0.85).}

\item{eisa_fdr}{Numeric. Target empirical off-RT decoy FDR threshold in (0, 1]
for calling \code{"eisa"} peaks when sufficient decoy pairs exist (default
0.05). Set to \code{0} or \code{NULL} to disable empirical FDR gating and
call purely by \code{p_eisa >= 0.50}.}

\item{detect_adducts}{Logical. If \code{TRUE}, detects co-eluting core and
\emph{de novo} non-biological adducts, salt clusters, and dimers and orients
them to canonical base ions (\code{peak_type = "adduct"}). Defaults to
\code{eisa}.}

\item{remove_adducts}{Logical. If \code{TRUE}, removes peaks flagged as
\code{"adduct"} from the returned feature table (default: FALSE).}

\item{nthreads}{Integer number of OpenMP threads (default: 1).}

\item{flag_background}{Logical. If \code{TRUE} (default), performs zero-library
first-principles \emph{de novo} repeat-unit discovery (non-\code{CHNO}
abiological salt/fluoro/siloxane ladders and synthetic \code{CHNO} harmonic
polymer ladders), dominant-peak-protected column bleed streaks, and optional
blank or constant low-CV background among remaining monoisotopic features as
\code{peak_type = "background"} (with descendant derivatives tagged
\code{feature_role = "background_derivative"}).}

\item{remove_background}{Logical. If \code{TRUE}, removes peaks flagged as
\code{"background"} or \code{"background_derivative"} from the returned
feature table (default: FALSE).}

\item{blank_idx}{Optional integer column indices (1-based) or character column
names identifying procedural blank columns in \code{list$data} for blank
subtraction (\code{blank_bg}). Default \code{NULL}.}

\item{blank_fold}{Numeric fold-change threshold: a monoisotopic feature with
positive mean blank intensity and sample mean below
\code{blank_fold * mean_blank} is flagged as \code{blank_bg} (default: 3.0).}

\item{bg_cv_cutoff}{Optional positive numeric CV threshold (when
\code{ncol(list$data) >= 15} and detection rate \eqn{\ge 85\%}) to flag
persistent constant background (\code{constant_bg}). Disabled by default
(\code{NA_real_}).}

\item{min_chain_len}{Integer minimum length (at least 3) for directed
homologous repeat-unit chains (default: 4L).}

\item{bg_steps}{Optional numeric vector of extra user-specified repeat-unit
mass steps (Da) to flag in addition to zero-library \emph{de novo} discovery
(default \code{NULL}).}

\item{min_mz_tol}{Numeric minimum absolute m/z calibration floor (Da) applied
as a fallback only for unresolved low-mass features (\eqn{m/z < 200}) when
\code{window = 0} (default: 0.001). Set to \code{0} to disable.}
}
\value{
The input \code{mzrt} object (filtered if \code{remove_artifacts},
  \code{remove_isotopes}, \code{remove_adducts}, \code{remove_eisa}, or
  \code{remove_background} is TRUE)
  with an added \code{anno} data.frame containing columns \code{mz}, \code{rt},
  \code{peak_type} (\code{"monoisotopic"}, \code{"isotope"}, \code{"adduct"},
  \code{"eisa"}, \code{"background"}, or \code{"artifact"}), \code{parent_id},
  \code{n_isotopes}, \code{n_adducts}, \code{n_eisa}, \code{adduct},
  \code{formula}, \code{exactmass}, \code{error_ppm}, \code{isotope_cosine},
  \code{score}, \code{confidence}, \code{p_eisa}, \code{eisa_qvalue},
  \code{kinship_note}, \code{n_candidates}, \code{feature_role}, and
  \code{compound_id}, plus a \code{dark_matter} summary list computed prior to
  row removal.
}
\description{
Processes an \code{mzrt} peak list (from \pkg{xcms} or \code{\link{getmzrtcsv}})
using the HORIZON engine across four curation layers (three single-run ionization
layers plus run-level chromatographic time-series background tagging):
\enumerate{
  \item \strong{Co-eluting isotope cluster reconstruction}: Groups peaks that
    co-elute within \code{deltart} seconds at isotopologue mass offsets
    (\eqn{M+1, M+2, M+3, M+4}) and correlate across samples (\code{cor_cutoff}),
    building a pseudo-MS1 isotope pattern for each monoisotopic feature and
    self-calibrating retention-time synchronization and ratio constancy.
  \item \strong{Artifact filtering and formula annotation}: Enumerates candidate
    chemical formulas via \code{\link{getformula}} under the specified
    \code{adduct}(s) and Fiehn Seven Golden Rules. Peaks with no chemically
    valid formula (and not attributable as isotopologues of a valid peak) are
    flagged as \code{"artifact"} and optionally removed.
  \item \strong{Adduct/dimer orientation and probabilistic DAG-EM EISA}:
    When \code{detect_adducts = TRUE}, co-eluting adducts, salt clusters, and
    dimers are oriented toward their canonical \eqn{[M\pm H]} base ion as
    \code{peak_type = "adduct"}. When \code{eisa = TRUE}, co-eluting lighter
    features are scored against competing heavier parents via a sparse
    null-density-normalized DAG-EM model calibrated with multi-shift off-RT
    decoys and filtered at \code{eisa_fdr}.
  \item \strong{Run-level chromatographic / time-series background tagging}:
    When \code{flag_background = TRUE}, performs zero-library first-principles
    \emph{de novo} repeat-unit discovery across remaining \code{"monoisotopic"}
    features: (a) abiological non-\code{CHNO} homologous series and
    co-eluting salt/multicharge clusters (\code{abiological_salt_dm=...},
    \code{abiological_series_dm=...}); (b) synthetic \code{CHNO} harmonic
    polymer ladders (\code{harmonic_series_dm=...}) verified against 2x
    harmonic progression and shifted-step decoys while sparing endogenous
    \code{CH2} and biochemical PMD reactions; plus (c) dominant-peak-protected
    column bleed streaks (\code{bleed_streak}), optional blank background
    (\code{blank_bg}), optional custom \code{bg_steps}, and optional constant
    low-CV cohort background (\code{constant_bg}). Unlike single-scan formula
    gating, this step requires run-level chromatographic time-series context.
  \item \strong{Post-background \emph{de novo} adducts and ancestry propagation}:
    When \code{detect_adducts = TRUE}, remaining monoisotopic features undergo
    zero-library \emph{de novo} discovery of non-biological co-eluting adducts
    (\code{denovo_adduct_dm=...}, guarded against biological \code{CHNOPS}
    neutral losses and controlled at off-RT decoy FDR \eqn{\le 5\%}).
    Finally, root ancestry propagation assigns each feature its
    \code{feature_role} (\code{"substance"}, \code{"substance_derivative"},
    \code{"background"}, \code{"background_derivative"}, or
    \code{"artifact"}), root \code{compound_id}, and dark-matter accounting in
    \code{dark_matter} (viewable via \code{\link{summary.mzrt}}).
}
}
\examples{
data(list)
res <- cleanmzrt(list, adduct = "[M+H]+", ppm = 10, remove_artifacts = FALSE)
summary(res)
}
\seealso{
\code{\link{summary.mzrt}}, \code{\link{getformula}}, \code{\link{getfilter}}
}
