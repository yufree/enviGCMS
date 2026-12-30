# HORIZON Shiny Application: First-Principles Formula Deconvolution & Spectral Curation
suppressPackageStartupMessages({
  library(shiny)
  library(enviGCMS)
  has_dt <- requireNamespace("DT", quietly = TRUE)
  if (has_dt) library(DT)
})

# Built-in Demo Data for MS1 Curation
demo_ms1_data <- function() {
  data.frame(
    mz = c(195.0877, 196.0910, 197.0940, 138.0662, 203.0526, 204.0558, 270.3185, 100.5107, 309.2060, 310.2093),
    rt = c(120.2, 120.3, 120.4, 120.2, 85.1, 85.2, 120.1, 85.0, 210.0, 210.1),
    sample1 = c(500000, 60000, 4500, 120000, 320000, 22000, 150000, 8000, 180000, 25000),
    sample2 = c(520000, 62000, 4600, 125000, 310000, 21000, 160000, 9000, 190000, 26000),
    sample3 = c(490000, 59000, 4400, 118000, 330000, 23000, 140000, 7500, 175000, 24000)
  )
}

# Built-in Demo MGF Text with Multiple Authentic MS/MS Spectra
demo_mgf_text <- paste(
  "BEGIN IONS",
  "TITLE=Caffeine_Chimeric_Demo",
  "PEPMASS=195.0877",
  "CHARGE=1+",
  "195.0877 100.0",
  "149.0233 45.0",   # Chimeric plasticizer contaminant
  "138.0662 65.4",   # True fragment: C6H8N3O+
  "110.0713 38.2",   # True fragment: C5H8N3+
  "279.1591 30.0",   # Chimeric dibutyl phthalate
  "83.0604 18.5",    # True fragment: C4H7N2+
  "301.2345 25.0",   # Chimeric lipid isobar
  "69.0448 12.0",    # True fragment: C3H5N2+
  "56.0495 8.5",     # True fragment: C3H6N+
  "END IONS",
  "",
  "BEGIN IONS",
  "TITLE=Acetaminophen_Demo",
  "PEPMASS=152.0706",
  "CHARGE=1+",
  "152.0706 85.0",
  "112.9850 40.0",   # Chimeric solvent cluster
  "110.0600 100.0",  # True fragment: C6H8NO+
  "93.0573 24.0",    # True fragment: C6H7N+
  "226.1798 18.0",   # Chimeric alkyl impurity
  "65.0386 15.0",    # True fragment: C5H5+
  "END IONS",
  "",
  "BEGIN IONS",
  "TITLE=L-Phenylalanine_Demo",
  "PEPMASS=166.0863",
  "CHARGE=1+",
  "166.0863 30.0",
  "149.0233 35.0",   # Chimeric phthalate background
  "131.0491 15.0",   # True fragment: C9H7O+
  "120.0808 100.0",  # True fragment: C8H10N+
  "103.0542 22.0",   # True fragment: C8H7+
  "281.0511 25.0",   # Chimeric column bleed siloxane
  "91.0542 18.0",    # True fragment: C7H7+
  "77.0386 12.0",    # True fragment: C6H5+
  "END IONS",
  sep = "\n"
)

# UI Definition
ui <- navbarPage(
  title = div(
    span(style = "font-weight: bold; color: #1e88e5;", "HORIZON"),
    span(style = "font-size: 13px; color: #666; margin-left: 8px;", "First-Principles MS Curation")
  ),
  id = "nav",

  # TAB 1: Single Ion Explorer
  tabPanel(
    "Single Ion Explorer",
    fluidPage(
      fluidRow(
        column(
          width = 4,
          wellPanel(
            h4("Target Ion Parameters"),
            numericInput("target_mz", "Precursor / Ion m/z:", value = 195.0877, step = 0.0001),
            selectInput("adduct_mode", "Adduct / Ion Form:",
                        choices = c("[M+H]+" = "[M+H]+",
                                    "[M+Na]+" = "[M+Na]+",
                                    "[M+K]+" = "[M+K]+",
                                    "[M+NH4]+" = "[M+NH4]+",
                                    "[M-H]-" = "[M-H]-",
                                    "[M+HCOO]-" = "[M+HCOO]-",
                                    "[M+Cl]-" = "[M+Cl]-",
                                    "Neutral [M]" = "neutral"),
                        selected = "[M+H]+"),
            fluidRow(
              column(6, numericInput("charge_state", "Charge (z):", value = 1, min = -3, max = 3, step = 1)),
              column(6, numericInput("ppm_tol", "Tolerance (ppm):", value = 5, min = 1, max = 50, step = 1))
            ),
            h5("Element Space:"),
            checkboxGroupInput("elements", NULL,
                               choices = c("C", "H", "N", "O", "P", "S", "Cl", "Br", "F", "Na", "K"),
                               selected = c("C", "H", "N", "O", "P", "S"),
                               inline = TRUE),
            checkboxInput("golden_rules", "Apply Senior & Golden Rules", value = TRUE),
            actionButton("btn_decompose", "Decompose & Validate", class = "btn-primary", style = "width: 100%;")
          )
        ),
        column(
          width = 8,
          uiOutput("feasibility_alert"),
          tabsetPanel(
            tabPanel("Candidate Formulas",
                     br(),
                     if (has_dt) DT::DTOutput("tbl_candidates") else tableOutput("tbl_candidates")),
            tabPanel("Isotopic Fine-Structure",
                     br(),
                     plotOutput("plot_isotope", height = "360px"),
                     p(style = "font-size: 12px; color: #777;",
                       "Simulated theoretical isotopic distribution (M, M+1, M+2...) of the Top-1 candidate formula."))
          )
        )
      )
    )
  ),

  # TAB 2: MS1 Peak Table Curation
  tabPanel(
    "MS1 Peak Table Curation",
    fluidPage(
      fluidRow(
        column(
          width = 4,
          wellPanel(
            h4("Input Peak Table"),
            radioButtons("ms1_source", "Data Source:",
                         choices = c("Use Built-in Demo Data" = "demo", "Upload CSV" = "upload")),
            conditionalPanel(
              condition = "input.ms1_source == 'upload'",
              fileInput("ms1_file", "Choose CSV File (columns: mz, rt, sample intensities)", accept = ".csv")
            ),
            hr(),
            h4("Curation Parameters"),
            selectInput("ms1_adducts", "Adduct Models:",
                        choices = c("[M+H]+ and [M+Na]+" = "pos",
                                    "[M-H]- and [M+HCOO]-" = "neg"),
                        selected = "pos"),
            fluidRow(
              column(6, numericInput("ms1_ppm", "ppm Tol:", value = 5, min = 1, max = 20)),
              column(6, numericInput("ms1_deltart", "delta RT (s):", value = 3, min = 0.5, max = 30))
            ),
            numericInput("ms1_cor", "Correlation Cutoff (r):", value = 0.7, min = 0.1, max = 1.0, step = 0.05),
            checkboxInput("ms1_rm_artifacts", "Purge Non-Chemical Artifacts", value = TRUE),
            checkboxInput("ms1_rm_isotopes", "Collapse Co-Eluting Isotopologues", value = TRUE),
            checkboxInput("ms1_eisa", "Enhanced In-Source Fragmentation/Annotation (EISA)", value = TRUE),
            conditionalPanel(
              condition = "input.ms1_eisa == true",
              checkboxInput("ms1_rm_eisa", "Purge In-Source Fragments (Deflate Dark Matter)", value = FALSE)
            ),
            checkboxInput("ms1_flag_bg", "Tag Run-Level Background (Polymers/Salts/Bleed)", value = TRUE),
            conditionalPanel(
              condition = "input.ms1_flag_bg == true",
              checkboxInput("ms1_rm_bg", "Purge Chromatographic Background", value = FALSE)
            ),
            actionButton("btn_clean_ms1", "Run cleanmzrt()", class = "btn-success", style = "width: 100%;")
          )
        ),
        column(
          width = 8,
          uiOutput("ms1_stats_cards"),
          br(),
          h4("Curated Peak Matrix (Interactive Table)"),
          if (has_dt) DT::DTOutput("tbl_cleaned_ms1") else tableOutput("tbl_cleaned_ms1"),
          br(),
          uiOutput("ms1_download_ui")
        )
      )
    )
  ),

  # TAB 3: MS2 Spectral Cleaning
  tabPanel(
    "MS2 Spectral Cleaning",
    fluidPage(
      fluidRow(
        column(
          width = 4,
          wellPanel(
            h4("Tandem MS Input (.mgf)"),
            radioButtons("ms2_source", "Data Source:",
                         choices = c("Use Built-in Multi-MS2 Demo" = "demo", "Upload MGF File" = "upload")),
            conditionalPanel(
              condition = "input.ms2_source == 'upload'",
              fileInput("ms2_file", "Choose .mgf File", accept = c(".mgf", ".txt"))
            ),
            hr(),
            h4("Cleaning Settings"),
            selectInput("ms2_adduct", "Precursor Adduct:",
                        choices = c("[M+H]+" = "[M+H]+",
                                    "[M+Na]+" = "[M+Na]+",
                                    "[M-H]-" = "[M-H]-",
                                    "[M+HCOO]-" = "[M+HCOO]-"),
                        selected = "[M+H]+"),
            numericInput("ms2_acc", "Fragment Accuracy (ppm):", value = 10, min = 1, max = 50),
            numericInput("ms2_min_peaks", "Min Peaks to Retain Spectrum:", value = 2, min = 1, max = 10),
            actionButton("btn_clean_ms2", "Run cleanMGF()", class = "btn-success", style = "width: 100%;"),
            hr(),
            uiOutput("ms2_selector_ui")
          )
        ),
        column(
          width = 8,
          uiOutput("ms2_stats_cards"),
          br(),
          tabsetPanel(
            id = "ms2_tabset",
            tabPanel("Spectral Mirror Plot",
                     br(),
                     plotOutput("plot_ms2_mirror", height = "450px"),
                     p(style = "font-size: 12px; color: #777;",
                       "Mirror Plot: Upper displays raw spectrum (red = chimeric noise, green = valid sub-formula). Lower displays curated spectrum.")),
            tabPanel("All Spectra Summary",
                     br(),
                     if (has_dt) DT::DTOutput("tbl_ms2_summary") else tableOutput("tbl_ms2_summary"),
                     p(style = "font-size: 12px; color: #777;",
                       "Click any row to display its mirror comparison plot above."))
          ),
          br(),
          uiOutput("ms2_download_ui")
        )
      )
    )
  ),

  # TAB 4: About
  tabPanel(
    "About HORIZON",
    fluidPage(
      fluidRow(
        column(
          width = 10, offset = 1,
          h3("HORIZON: First-Principles Mass Spectrometry Curation"),
          p("HORIZON is a C++20 chemical formula deconvolution and spectral curation engine embedded directly in the R package ",
            code("enviGCMS"), ". It addresses the metabolomic dark matter problem by enforcing physical mass and valence conservation."),
          hr(),
          h4("Theoretical Highlights:"),
          tags$ul(
            tags$li(strong("Senior's 3rd Theorem Coordinate Extension: "),
                    "Accounts for coordinate-covalent adduction in electrospray ionization (sum(valence) + |charge| >= 2*(N-1)), preventing false-negative rejection of small biological ions."),
            tags$li(strong("DFS Boolean Early-Exit: "),
                    "Screening whether an ion can physically exist completes in microseconds (check_formula_exist()), avoiding combinatorial memory allocation."),
            tags$li(strong("Sub-formula Tandem MS Cleaning: "),
                    "Enforces Formula(frag) subset-of Formula(prec), purging chimeric background ions and elevating spectral library cosine match scores.")
          ),
          hr(),
          h4("Reference:"),
          p("Yu, M. et al. HORIZON: First-Principles Chemical Formula Deconvolution and Spectral Curation for High-Resolution Mass Spectrometry. (2026)."),
          p("Package repository: ", a("https://github.com/yufree/enviGCMS", href = "https://github.com/yufree/enviGCMS", target = "_blank"))
        )
      )
    )
  )
)

# Server Definition
server <- function(input, output, session) {

  # =========================================================================
  # TAB 1: Single Ion Explorer
  # =========================================================================
  decomp_results <- reactive({
    mz <- input$target_mz
    if (is.null(mz) || is.na(mz) || length(mz) == 0) mz <- 195.0877

    ppm <- input$ppm_tol
    if (is.null(ppm) || is.na(ppm) || length(ppm) == 0) ppm <- 5

    z <- input$charge_state
    if (is.null(z) || is.na(z) || length(z) == 0) z <- 1

    adduct <- input$adduct_mode
    if (is.null(adduct) || length(adduct) == 0) adduct <- "[M+H]+"
    if (identical(adduct, "neutral")) adduct <- NULL

    gr <- input$golden_rules
    if (is.null(gr)) gr <- TRUE

    # 1. Fast Boolean Check
    is_valid <- tryCatch({
      check_formula_exist(mz, ppm = ppm, charge = z)
    }, error = function(e) FALSE)

    # 2. Candidate Decomposition
    elem_list <- list(C = c(1, 80), H = c(0, 160), N = c(0, 30), O = c(0, 40),
                      P = c(0, 6), S = c(0, 6), F = c(0, 10), Cl = c(0, 8),
                      Br = c(0, 4), Na = c(0, 2), K = c(0, 2))
    user_elems <- input$elements
    if (is.null(user_elems) || length(user_elems) == 0) user_elems <- c("C", "H", "N", "O", "P", "S")
    chosen_elems <- elem_list[names(elem_list) %in% user_elems]

    df_cand <- tryCatch({
      res <- getformula(mz, charge = z, adduct = adduct, ppm = ppm,
                        elements = chosen_elems, golden_rules = gr,
                        detailed = TRUE)
      if (length(res) > 0 && is.data.frame(res[[1]])) res[[1]] else NULL
    }, error = function(e) NULL)

    list(is_valid = is_valid, candidates = df_cand, mz = mz)
  })

  output$feasibility_alert <- renderUI({
    res <- decomp_results()
    if (is.null(res)) return(NULL)

    if (isTRUE(res$is_valid)) {
      div(class = "alert alert-success", style = "margin-top: 10px;",
          strong("Physically Valid Chemical Formula Exists! "),
          sprintf("The ion at m/z %.4f satisfies Senior's valence theorems and element bounds.", res$mz))
    } else {
      div(class = "alert alert-danger", style = "margin-top: 10px;",
          strong("Impossible Physical Artifact! "),
          sprintf("The ion at m/z %.4f violates chemical valence rules or Lewis octet bounds under the specified element space.", res$mz))
    }
  })

  candidates_table_data <- reactive({
    res <- decomp_results()
    if (is.null(res) || is.null(res$candidates) || nrow(res$candidates) == 0) {
      return(data.frame(Status = "No valid chemical formula found within tolerance."))
    }
    df <- res$candidates
    cols <- intersect(c("formula", "exactmass", "error_ppm", "score", "dbe", "hc_ratio", "valid"), names(df))
    df[, cols]
  })

  if (has_dt) {
    output$tbl_candidates <- DT::renderDT({
      df <- candidates_table_data()
      DT::datatable(df, options = list(pageLength = 10, autoWidth = TRUE),
                    rownames = FALSE, selection = "none")
    })
  } else {
    output$tbl_candidates <- renderTable({
      head(candidates_table_data(), 20)
    })
  }

  output$plot_isotope <- renderPlot({
    res <- decomp_results()
    if (is.null(res) || is.null(res$candidates) || nrow(res$candidates) == 0) {
      plot.new()
      text(0.5, 0.5, "No candidate formula to simulate isotopic distribution.", cex = 1.2, col = "gray50")
      return()
    }
    top_f <- res$candidates$formula[1]

    c_count <- as.numeric(gsub(".*C([0-9]+).*", "\\1", top_f))
    if (is.na(c_count)) c_count <- 10

    m0 <- res$candidates$exactmass[1]
    p_m1 <- c_count * 1.07
    p_m2 <- (c_count * (c_count - 1) / 2) * (0.0107^2) * 100

    masses <- c(m0, m0 + 1.00335, m0 + 2.00671)
    abund <- c(100, p_m1, max(p_m2, 0.5))
    abund <- abund / max(abund) * 100

    par(mar = c(4.5, 4.5, 3, 1))
    plot(masses, abund, type = "h", lwd = 5, col = "#1e88e5",
         xlab = "m/z", ylab = "Relative Abundance (%)",
         main = paste("Theoretical Isotopic Fine-Structure:", top_f),
         ylim = c(0, 115), xlim = c(m0 - 0.5, m0 + 3.0))
    points(masses, abund, pch = 19, col = "#0d47a1", cex = 1.5)
    text(masses, abund + 6, sprintf("%.4f\n(%.1f%%)", masses, abund), cex = 0.85)
    grid()
  })

  # =========================================================================
  # TAB 2: MS1 Peak Table Curation
  # =========================================================================
  ms1_data_input <- reactive({
    if (input$ms1_source == "demo") {
      demo_ms1_data()
    } else {
      req(input$ms1_file)
      read.csv(input$ms1_file$datapath, stringsAsFactors = FALSE)
    }
  })

  cleaned_ms1_res <- eventReactive(input$btn_clean_ms1, {
    raw_df <- ms1_data_input()
    req(raw_df)

    mz_col <- which(tolower(names(raw_df)) == "mz")[1]
    rt_col <- which(tolower(names(raw_df)) == "rt")[1]
    if (is.na(mz_col) || is.na(rt_col)) {
      mz_col <- 1
      rt_col <- 2
    }
    int_cols <- setdiff(seq_len(ncol(raw_df)), c(mz_col, rt_col))

    plist <- list(
      mz = as.numeric(raw_df[[mz_col]]),
      rt = as.numeric(raw_df[[rt_col]]),
      data = as.matrix(raw_df[, int_cols, drop = FALSE])
    )

    adduct_vec <- if (input$ms1_adducts == "pos") c("[M+H]+", "[M+Na]+") else c("[M-H]-", "[M+HCOO]-")

    res <- cleanmzrt(
      list = plist,
      adduct = adduct_vec,
      ppm = input$ms1_ppm,
      deltart = input$ms1_deltart,
      cor_cutoff = input$ms1_cor,
      remove_artifacts = input$ms1_rm_artifacts,
      remove_isotopes = input$ms1_rm_isotopes,
      eisa = isTRUE(input$ms1_eisa),
      remove_eisa = isTRUE(input$ms1_rm_eisa),
      cor_eisa = input$ms1_cor,
      flag_background = isTRUE(input$ms1_flag_bg),
      remove_background = isTRUE(input$ms1_rm_bg)
    )

    out_df <- data.frame(
      mz = round(res$mz, 4),
      rt = round(res$rt, 1)
    )
    if (!is.null(res$anno)) {
      out_df$peak_type <- res$anno$peak_type
      out_df$feature_role <- res$anno$feature_role
      out_df$compound_id <- res$anno$compound_id
      out_df$formula <- res$anno$formula
      out_df$error_ppm <- round(res$anno$error_ppm, 2)
      out_df$confidence <- round(res$anno$confidence, 3)
      if (isTRUE(input$ms1_eisa) || isTRUE(input$ms1_flag_bg)) {
        out_df$n_adducts <- res$anno$n_adducts
        out_df$n_eisa <- res$anno$n_eisa
        out_df$p_eisa <- round(res$anno$p_eisa, 3)
        out_df$eisa_qvalue <- round(res$anno$eisa_qvalue, 4)
        out_df$kinship_note <- res$anno$kinship_note
      }
    }

    if (!is.null(res$data)) {
      out_df <- cbind(out_df, round(res$data, 0))
    }

    dm <- res$dark_matter
    n_sub <- if (!is.null(dm)) unname(dm$counts["substance"]) else sum(res$anno$peak_type == "monoisotopic")
    n_sub_deriv <- if (!is.null(dm)) unname(dm$counts["substance_derivative"]) else 0L
    n_bg_tot <- if (!is.null(dm)) unname(dm$counts["background"] + dm$counts["background_derivative"]) else sum(res$anno$peak_type == "background")
    n_art_tot <- if (!is.null(dm)) unname(dm$counts["artifact"]) else sum(!check_formula_exist(plist$mz, ppm = input$ms1_ppm,
                                                                                              charge = if (input$ms1_adducts == "pos") 1 else -1))

    list(
      raw_count = length(plist$mz),
      clean_count = length(res$mz),
      substance_count = n_sub,
      substance_pct = if (length(plist$mz) > 0) round(100 * n_sub / length(plist$mz), 1) else 0,
      substance_deriv_count = n_sub_deriv,
      substance_deriv_pct = if (length(plist$mz) > 0) round(100 * n_sub_deriv / length(plist$mz), 1) else 0,
      bg_total_count = n_bg_tot,
      artifacts_purged = n_art_tot,
      cleaned_table = out_df
    )
  })

  output$ms1_stats_cards <- renderUI({
    res <- tryCatch(cleaned_ms1_res(), error = function(e) NULL)
    if (is.null(res)) {
      return(div(class = "alert alert-info",
                 "Ready. Click 'Run cleanmzrt()' to curate the peak table."))
    }
    div(
      class = "row",
      div(class = "col-sm-3",
          div(style = "background: #f8f9fa; border-left: 4px solid #1e88e5; padding: 12px; border-radius: 4px; margin-bottom: 10px;",
              h5(style = "margin: 0; color: #666; font-size: 13px;", "Raw / Retained"),
              h3(style = "margin: 5px 0 0 0; color: #333; font-weight: bold;",
                 paste0(res$raw_count, " / ", res$clean_count)))),
      div(class = "col-sm-3",
          div(style = "background: #f8f9fa; border-left: 4px solid #43a047; padding: 12px; border-radius: 4px; margin-bottom: 10px;",
              h5(style = "margin: 0; color: #666; font-size: 13px;", "Unique Substances (DM Ceiling)"),
              h3(style = "margin: 5px 0 0 0; color: #2e7d32; font-weight: bold;",
                 sprintf("%d (%.1f%%)", res$substance_count, res$substance_pct)))),
      div(class = "col-sm-3",
          div(style = "background: #f8f9fa; border-left: 4px solid #8e24aa; padding: 12px; border-radius: 4px; margin-bottom: 10px;",
              h5(style = "margin: 0; color: #666; font-size: 13px;", "Substance Derivatives (Iso/Add/EISA)"),
              h3(style = "margin: 5px 0 0 0; color: #6a1b9a; font-weight: bold;",
                 sprintf("%d (%.1f%%)", res$substance_deriv_count, res$substance_deriv_pct)))),
      div(class = "col-sm-3",
          div(style = "background: #f8f9fa; border-left: 4px solid #ef6c00; padding: 12px; border-radius: 4px; margin-bottom: 10px;",
              h5(style = "margin: 0; color: #666; font-size: 13px;", "Background (incl. Derived) / Artifacts"),
              h3(style = "margin: 5px 0 0 0; color: #d84315; font-weight: bold;",
                 paste0(res$bg_total_count, " / ", res$artifacts_purged))))
    )
  })

  if (has_dt) {
    output$tbl_cleaned_ms1 <- DT::renderDT({
      res <- tryCatch(cleaned_ms1_res(), error = function(e) NULL)
      df <- if (is.null(res)) ms1_data_input() else res$cleaned_table
      DT::datatable(df, options = list(pageLength = 10, scrollX = TRUE),
                    rownames = FALSE)
    })
  } else {
    output$tbl_cleaned_ms1 <- renderTable({
      res <- tryCatch(cleaned_ms1_res(), error = function(e) NULL)
      if (is.null(res)) head(ms1_data_input(), 10) else head(res$cleaned_table, 25)
    })
  }

  output$ms1_download_ui <- renderUI({
    res <- tryCatch(cleaned_ms1_res(), error = function(e) NULL)
    if (is.null(res)) return(NULL)
    downloadButton("download_ms1", "Download Curated CSV", class = "btn-default")
  })

  output$download_ms1 <- downloadHandler(
    filename = function() { paste0("curated_ms1_peak_table_", Sys.Date(), ".csv") },
    content = function(file) {
      res <- cleaned_ms1_res()
      write.csv(res$cleaned_table, file, row.names = FALSE)
    }
  )

  # =========================================================================
  # TAB 3: MS2 Spectral Cleaning (Multi-Spectra Support)
  # =========================================================================
  ms2_cleaned_res <- eventReactive(input$btn_clean_ms2, {
    tmp_in <- tempfile(fileext = ".mgf")
    tmp_out <- tempfile(fileext = ".mgf")

    if (input$ms2_source == "demo") {
      writeLines(demo_mgf_text, tmp_in)
    } else {
      req(input$ms2_file)
      file.copy(input$ms2_file$datapath, tmp_in, overwrite = TRUE)
    }

    report <- cleanMGF(
      file = tmp_in,
      out_file = tmp_out,
      adduct = input$ms2_adduct,
      mass_accuracy = input$ms2_acc,
      min_peaks = input$ms2_min_peaks
    )

    raw_spectra <- enviGCMS:::.parse_mgf(tmp_in)
    clean_spectra <- enviGCMS:::.parse_mgf(tmp_out)

    list(
      raw_spectra = raw_spectra,
      clean_spectra = clean_spectra,
      report = report,
      out_file = tmp_out
    )
  })

  # Dynamic Selector for Multiple MS2 Spectra
  output$ms2_selector_ui <- renderUI({
    res <- tryCatch(ms2_cleaned_res(), error = function(e) NULL)
    if (is.null(res)) return(NULL)

    n_sp <- length(res$raw_spectra)
    choices_vec <- seq_len(n_sp)
    titles <- vapply(seq_len(n_sp), function(i) {
      sp <- res$raw_spectra[[i]]
      t <- enviGCMS:::.mgf_header(sp$headers, "TITLE")
      pm <- enviGCMS:::.mgf_header(sp$headers, "PEPMASS")
      if (is.na(t)) t <- paste0("Scan_", i)
      sprintf("%d: %s (m/z %s)", i, t, ifelse(is.na(pm), "NA", pm))
    }, character(1))
    names(choices_vec) <- titles

    selectInput("selected_ms2_idx", "Select Spectrum to Inspect:",
                choices = choices_vec, selected = 1)
  })

  # When user clicks a row in the summary table, update the selector
  observeEvent(input$tbl_ms2_summary_rows_selected, {
    req(input$tbl_ms2_summary_rows_selected)
    updateSelectInput(session, "selected_ms2_idx",
                      selected = input$tbl_ms2_summary_rows_selected)
    updateTabsetPanel(session, "ms2_tabset", selected = "Spectral Mirror Plot")
  })

  output$ms2_stats_cards <- renderUI({
    res <- tryCatch(ms2_cleaned_res(), error = function(e) NULL)
    if (is.null(res)) {
      return(div(class = "alert alert-info",
                 "Ready. Click 'Run cleanMGF()' to purify tandem MS spectra."))
    }
    rep <- res$report
    total_sp <- nrow(rep)
    total_raw_peaks <- sum(rep$n_before)
    total_clean_peaks <- sum(rep$n_kept)
    total_purged <- total_raw_peaks - total_clean_peaks
    pct_purged <- (total_purged / max(total_raw_peaks, 1)) * 100

    div(
      class = "row",
      div(class = "col-sm-3",
          div(style = "background: #f8f9fa; border-left: 4px solid #0288d1; padding: 12px; border-radius: 4px;",
              h5(style = "margin: 0; color: #666;", "Total Spectra"),
              h3(style = "margin: 5px 0 0 0; color: #01579b;", total_sp))),
      div(class = "col-sm-3",
          div(style = "background: #f8f9fa; border-left: 4px solid #1e88e5; padding: 12px; border-radius: 4px;",
              h5(style = "margin: 0; color: #666;", "Raw Fragment Peaks"),
              h3(style = "margin: 5px 0 0 0; color: #333;", total_raw_peaks))),
      div(class = "col-sm-3",
          div(style = "background: #f8f9fa; border-left: 4px solid #43a047; padding: 12px; border-radius: 4px;",
              h5(style = "margin: 0; color: #666;", "Valid Sub-formula Peaks"),
              h3(style = "margin: 5px 0 0 0; color: #2e7d32;", total_clean_peaks))),
      div(class = "col-sm-3",
          div(style = "background: #f8f9fa; border-left: 4px solid #e53935; padding: 12px; border-radius: 4px;",
              h5(style = "margin: 0; color: #666;", "Chimeric Noise Purged"),
              h3(style = "margin: 5px 0 0 0; color: #c62828;", sprintf("%d (%.1f%%)", total_purged, pct_purged))))
    )
  })

  # MS2 Spectra Summary Table
  ms2_summary_df <- reactive({
    res <- tryCatch(ms2_cleaned_res(), error = function(e) NULL)
    if (is.null(res)) return(data.frame())
    rep <- res$report
    rep$noise_purged <- rep$n_before - rep$n_kept
    rep$pct_purged <- round((rep$noise_purged / pmax(rep$n_before, 1)) * 100, 1)
    rep[, c("title", "pepmass", "charge", "formula", "n_before", "n_kept", "noise_purged", "pct_purged", "status")]
  })

  if (has_dt) {
    output$tbl_ms2_summary <- DT::renderDT({
      df <- ms2_summary_df()
      req(nrow(df) > 0)
      DT::datatable(df, options = list(pageLength = 10, autoWidth = TRUE),
                    selection = "single", rownames = TRUE)
    })
  } else {
    output$tbl_ms2_summary <- renderTable({
      df <- ms2_summary_df()
      head(df, 20)
    })
  }

  output$plot_ms2_mirror <- renderPlot({
    res <- tryCatch(ms2_cleaned_res(), error = function(e) NULL)
    if (is.null(res)) {
      plot.new()
      text(0.5, 0.5, "Click 'Run cleanMGF()' to generate mirror spectrum comparison.", cex = 1.2, col = "gray50")
      return()
    }

    # Extract chosen spectrum
    idx <- as.integer(input$selected_ms2_idx)
    if (is.null(idx) || is.na(idx) || idx < 1 || idx > length(res$raw_spectra)) idx <- 1

    raw_sp <- res$raw_spectra[[idx]]$peaks
    title_text <- enviGCMS:::.mgf_header(res$raw_spectra[[idx]]$headers, "TITLE")
    if (is.na(title_text)) title_text <- paste0("Spectrum #", idx)

    clean_sp <- if (idx <= length(res$clean_spectra)) res$clean_spectra[[idx]]$peaks else data.frame()

    if (nrow(raw_sp) == 0) {
      plot.new()
      text(0.5, 0.5, paste("Spectrum #", idx, "contains 0 peaks."), cex = 1.2, col = "gray50")
      return()
    }

    is_kept <- vapply(raw_sp$mz, function(m) {
      if (nrow(clean_sp) == 0) return(FALSE)
      any(abs(clean_sp$mz - m) < 0.005)
    }, logical(1))

    par(mfrow = c(2, 1), mar = c(3, 4.5, 2.5, 1))

    # Upper Plot: Raw Spectrum
    colors_raw <- ifelse(is_kept, "#2e7d32", "#e53935")
    max_y_raw <- max(raw_sp$intensity, 1)
    plot(raw_sp$mz, raw_sp$intensity, type = "h", lwd = 3, col = colors_raw,
         xlab = "", ylab = "Intensity",
         main = paste0("Raw MS2: ", title_text, " (Green = Sub-formula, Red = Chimeric Noise)"),
         ylim = c(0, max_y_raw * 1.2))
    points(raw_sp$mz, raw_sp$intensity, pch = 19, col = colors_raw, cex = 1.1)
    text(raw_sp$mz, raw_sp$intensity + max_y_raw * 0.08,
         sprintf("%.2f", raw_sp$mz), cex = 0.8, col = colors_raw)
    grid()

    # Lower Plot: Cleaned Spectrum
    par(mar = c(4.5, 4.5, 2, 1))
    if (nrow(clean_sp) > 0) {
      max_y_clean <- max(clean_sp$intensity, 1)
      plot(clean_sp$mz, clean_sp$intensity, type = "h", lwd = 3, col = "#1e88e5",
           xlab = "Fragment m/z", ylab = "Intensity",
           main = "Curated MS2 Spectrum (Chimeric Noise Excised)",
           ylim = c(0, max_y_clean * 1.2), xlim = range(raw_sp$mz))
      points(clean_sp$mz, clean_sp$intensity, pch = 19, col = "#0d47a1", cex = 1.1)
      text(clean_sp$mz, clean_sp$intensity + max_y_clean * 0.08,
           sprintf("%.2f", clean_sp$mz), cex = 0.8, col = "#0d47a1")
      grid()
    } else {
      plot.new()
      text(0.5, 0.5, "Spectrum dropped: no sub-formula fragments met threshold.", cex = 1.1, col = "#c62828")
    }
  })

  output$ms2_download_ui <- renderUI({
    res <- tryCatch(ms2_cleaned_res(), error = function(e) NULL)
    if (is.null(res)) return(NULL)
    downloadButton("download_ms2", "Download Cleaned MGF", class = "btn-default")
  })

  output$download_ms2 <- downloadHandler(
    filename = function() { paste0("curated_ms2_", Sys.Date(), ".mgf") },
    content = function(file) {
      res <- ms2_cleaned_res()
      file.copy(res$out_file, file)
    }
  )
}

# Run the app
shinyApp(ui = ui, server = server)
