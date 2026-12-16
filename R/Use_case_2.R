# Shiny app for Use case 2: Elimination support
# PfPR < 5% is a hard filter (not scored)
# ITN use and abundance each scored 1-3; sum 2-3=Tier1, 4-5=Tier2, 6=Tier3
# High ITN use = Score 1

library(shiny)
library(ggplot2)
library(terra)
library(sf)

# Data folder must be in the same directory as this script
data_dir <- "data"

# ── Helper functions ──────────────────────────────────────────
safe_div <- function(num, den, eps = 1e-9) num / (den + eps)
fast_align <- function(r, template, method = "bilinear") {
  if (!same.crs(r, template)) project(r, template, method = method)
  else resample(r, template, method = method)
}
to01 <- function(r) {
  mx <- suppressWarnings(as.numeric(global(r, "max", na.rm = TRUE)))
  r1 <- if (is.finite(mx) && mx > 1) r / 100 else r
  clamp(r1, 0, 1, values = TRUE)
}

cat("Loading pre-processed data...\n")

# ── Load lightweight pre-processed files ─────────────────────
bounds          <- readRDS(file.path(data_dir, "boundaries.rds"))
ADMIN0_A        <- vect(bounds$ADMIN0_sf)
ADMIN1_A        <- vect(bounds$ADMIN1_sf)
AFRICA0_A       <- vect(bounds$AFRICA0_sf)
AFRICA1_A       <- vect(bounds$AFRICA1_sf)
COUNTRY_CHOICES <- bounds$COUNTRY_CHOICES
afro_sf         <- bounds$afro_sf

PFPR_ALIGNED  <- rast(file.path(data_dir, "pfpr_aligned.tif"))
ITN_ALIGNED   <- rast(file.path(data_dir, "itn_aligned.tif"))
BURDEN_GLOBAL <- rast(file.path(data_dir, "burden_aligned.tif"))
CELL_AREA_KM2 <- rast(file.path(data_dir, "cell_area_km2.tif"))
TEMPLATE      <- PFPR_ALIGNED

# Ensure all boundary vectors share the raster CRS
if (!same.crs(ADMIN0_A,  TEMPLATE)) ADMIN0_A  <- project(ADMIN0_A,  crs(TEMPLATE))
if (!same.crs(ADMIN1_A,  TEMPLATE)) ADMIN1_A  <- project(ADMIN1_A,  crs(TEMPLATE))
if (!same.crs(AFRICA0_A, TEMPLATE)) AFRICA0_A <- project(AFRICA0_A, crs(TEMPLATE))
if (!same.crs(AFRICA1_A, TEMPLATE)) AFRICA1_A <- project(AFRICA1_A, crs(TEMPLATE))

ELIM_AREA <- readRDS(file.path(data_dir, "elim_area.rds"))
pfpr_cap  <- 0.05

sp_names   <- c("arabiensis","coluzzii","gambiae")

DEFAULT_TIERS <- lapply(setNames(sp_names, sp_names), function(sp) {
  rast(file.path(data_dir, paste0("tier_uc2_", sp, ".tif")))
})

sp_path <- list(
  arabiensis = file.path(data_dir, "arabiensis_aligned.tif"),
  coluzzii   = file.path(data_dir, "coluzzii_aligned.tif"),
  gambiae    = file.path(data_dir, "gambiae_aligned.tif")
)
species_rasters <- sp_path

cat("Data loaded.\n")

ui <- fluidPage(
  
  tags$head(tags$style(HTML("
    body { font-family: 'Georgia', serif; background: #fafaf8; color: #2c2c2c; }
    .well { background: #f0ede8; border: none; border-radius: 8px; }
    h3 { color: #2c5f2e; font-weight: bold; border-bottom: 2px solid #2c5f2e; padding-bottom: 6px; }
    h4 { color: #4a4a4a; margin-top: 18px; }
    .method-box { background: #e8f4e8; border-left: 4px solid #2c5f2e;
                  padding: 10px 14px; border-radius: 4px; font-size: 0.88em;
                  margin-bottom: 12px; }
    .tier-legend { display: flex; gap: 12px; margin: 8px 0; }
    .tier-chip { padding: 4px 10px; border-radius: 12px; font-size: 0.82em;
                 font-weight: bold; color: white; }
    .tier-summary { font-size: 0.82em; color: #444; margin-top: 4px; margin-bottom: 10px; }
  "))),
  
  titlePanel(
    div(
      h3("Use case 2 — Elimination support"),
      p(style = "color:#666; font-size:0.9em; margin-top:-8px;",
        "Spatial eligibility for Wolbachia elimination support | ",
        em("An. arabiensis, An. coluzzii, An. gambiae s.s."))
    )
  ),
  
  sidebarLayout(
    sidebarPanel(width = 3,
                 
                 div(class = "method-box",
                     strong("How this works:"), br(),
                     "Each parameter is scored 1 (optimal) to 3 (suboptimal). ",
                     "Scores are summed to assign each pixel a tier: ",
                     "Two parameters scored (abundance, ITN use), each 1–3. Sum 2–3 = Tier 1, 4–5 = Tier 2, 6 = Tier 3. PfPR < 5% is a hard eligibility filter, not scored."
                 ),
                 
                 h4("Species"),
                 selectInput("species", NULL,
                             choices  = c("An. arabiensis" = "arabiensis",
                                          "An. coluzzii"   = "coluzzii",
                                          "An. gambiae s.s." = "gambiae"),
                             selected = "arabiensis"),
                 
                 hr(),
                 
                 h4("Vector dominance ratio"),
                 helpText("Higher dominance = better for elimination. Tier 1 requires the most dominant species."),
                 sliderInput("abun_t1", "Score 1/2 boundary (%)",
                             min = 10, max = 90, value = 50, step = 5),
                 sliderInput("abun_t2", "Score 2/3 boundary (%)",
                             min = 5,  max = 70, value = 25, step = 5),
                 div(class = "tier-summary",
                     tags$span(style="font-weight:bold;", "Score 1: "),
                     textOutput("abun_tier1_label", inline = TRUE), " | ",
                     tags$span(style="font-weight:bold;", "Score 2: "),
                     textOutput("abun_tier2_label", inline = TRUE), " | ",
                     tags$span(style="font-weight:bold;", "Score 3: "),
                     textOutput("abun_tier3_label", inline = TRUE)
                 ),
                 
                 hr(),
                 
                 # ITN use
                 h4("ITN use"),
                 helpText("Higher ITN use = better for elimination. Tier 1 requires the highest ITN use."),
                 selectInput("itn_preset", "Threshold preset:",
                             choices  = c("Strict (default)" = "strict",
                                          "Moderate"         = "moderate",
                                          "Relaxed"          = "relaxed",
                                          "Custom"           = "custom"),
                             selected = "strict"),
                 sliderInput("itn_t1", "Tier 1 minimum ITN use (%)",
                             min = 10, max = 60, value = 30, step = 1),
                 sliderInput("itn_t2", "Tier 2 minimum ITN use (%)",
                             min = 5, max = 50, value = 15, step = 1),
                 div(class = "tier-summary",
                     tags$span(style="font-weight:bold;", "Score 1: "),
                     textOutput("itn_tier1_label", inline = TRUE), " | ",
                     tags$span(style="font-weight:bold;", "Score 2: "),
                     textOutput("itn_tier2_label", inline = TRUE), " | ",
                     tags$span(style="font-weight:bold;", "Score 3: "),
                     textOutput("itn_tier3_label", inline = TRUE)
                 ),
                 
                 hr(),
                 
                 # PfPR
                 h4("Malaria transmission (PfPR)"),
                 div(style = "background:#e8f4e8; border-left:3px solid #1a9641; padding:8px 10px; border-radius:4px; font-size:0.9em;",
                     HTML("<b>Hard eligibility filter: PfPR &lt; 5%</b><br>Only low-transmission areas qualify for elimination trials. This threshold is fixed and not adjustable — tiers reflect vector abundance and ITN use within this zone.")
                 ),
                 
                 hr(),
                 h4("Display"),
                 checkboxInput("auto_zoom", "Auto-zoom to eligible area", TRUE),
                 selectInput("zoom_country", "Zoom to country",
                             choices  = COUNTRY_CHOICES,
                             selected = "",
                             width    = "100%"),
                 
                 div(class = "tier-legend",
                     div(class = "tier-chip", style = "background:#1a9641;", "Tier 1"),
                     div(class = "tier-chip", style = "background:#f4d03f; color:#333;", "Tier 2"),
                     div(class = "tier-chip", style = "background:#d7191c;", "Tier 3"),
                     div(class = "tier-chip", style = "background:#b0c4d8; color:#333;", "Malaria present, not eligible")
                 )
    ),
    
    mainPanel(width = 9,
              tabsetPanel(
                tabPanel("Map",
                         plotOutput("map_uc2", height = 650)
                ),
                tabPanel("Impact & Coverage",
                         br(),
                         h4("Coverage"),
                         tableOutput("cov_table"),
                         hr(),
                         h4("Elimination-eligible area"),
                         tableOutput("burden_table")
                ),
                tabPanel("Sensitivity",
                         br(),
                         div(style = "max-width: 300px;",
                             selectInput("sens_param", "Vary which parameter?",
                                         choices = c(
                                           "ITN use (Score 1 boundary)"            = "itn",
                                           "Vector dominance ratio (Score 1 boundary)"  = "abun",
                                           "Dominance \u00d7 ITN use (bivariate)"       = "biv"
                                         ),
                                         selected = "itn"
                             )
                         ),
                         helpText("For single-parameter views, other parameters are fixed at their current values and the dashed line marks the baseline. In the bivariate view, both Score 1 thresholds vary together around the current values. PfPR < 5% hard filter always applied."),
                         uiOutput("sens_plot_ui"),
                         uiOutput("sens_note")
                )
              )
    )
  )
)

server <- function(input, output, session) {
  
  # Preset values for each parameter
  itn_presets  <- list(strict=c(30,15), moderate=c(25,12), relaxed=c(20,10))
  # Update ITN use sliders when preset changes
  observeEvent(input$itn_preset, {
    if (input$itn_preset != "custom") {
      vals <- itn_presets[[input$itn_preset]]
      updateSliderInput(session, "itn_t1", value = vals[1])
      updateSliderInput(session, "itn_t2", value = vals[2])
    }
  })
  
  # Tier summary labels — Dominance ratio (high = Tier 1 for UC2)
  output$abun_tier1_label <- renderText({ paste0("\u2265", input$abun_t1, "%") })
  output$abun_tier2_label <- renderText({ paste0(input$abun_t2, "\u2013", input$abun_t1, "%") })
  output$abun_tier3_label <- renderText({ paste0("<", input$abun_t2, "%") })
  
  # Tier summary labels — ITN use
  output$itn_tier1_label <- renderText({ paste0("\u2265", input$itn_t1, "%") })
  output$itn_tier2_label <- renderText({ paste0(input$itn_t2, "\u2013", input$itn_t1, "%") })
  output$itn_tier3_label <- renderText({ paste0("<", input$itn_t2, "%") })
  
  # Lazy-load species raster for abundance scoring (UC2: pfpr_cap hard filter)
  abun_layer <- reactive({
    sp        <- input$species
    base_p    <- rast(sp_path[[sp]])
    data_mask <- ifel(!is.na(PFPR_ALIGNED) & PFPR_ALIGNED > 0 & PFPR_ALIGNED < pfpr_cap &
                        !is.na(ITN_ALIGNED) &
                        !is.na(base_p) & base_p > 0, 1, NA)
    list(base_p = base_p, data_mask = data_mask)
  }) |> bindCache(input$species)
  
  tier_weighted <- reactive({
    sp <- input$species
    
    # Use pre-computed raster if at defaults (including dominance ratio)
    if (input$itn_t1 == 30 & input$itn_t2 == 15 &
        input$abun_t1 == 50 & input$abun_t2 == 25 &
        !is.null(DEFAULT_TIERS[[sp]])) {
      return(list(tier = DEFAULT_TIERS[[sp]]))
    }
    
    al <- abun_layer()
    base_p <- al$base_p; data_mask <- al$data_mask
    
    itn_k1  <- input$itn_t1 / 100
    itn_k2  <- input$itn_t2 / 100
    
    ab_t1 <- input$abun_t1 / 100   # slider is %, dominance ratio is 0–1
    ab_t2 <- input$abun_t2 / 100
    valid <- !is.na(data_mask)
    abun_v  <- values(base_p); valid_v <- values(data_mask)
    tv_t    <- rep(NA_real_, length(abun_v))
    # UC2: high dominance = Score 1 (species is the main biter — worth targeting for elimination)
    tv_t[!is.na(valid_v) & !is.na(abun_v) & abun_v >= ab_t1] <- 1
    tv_t[!is.na(valid_v) & !is.na(abun_v) & abun_v >= ab_t2 & abun_v < ab_t1] <- 2
    tv_t[!is.na(valid_v) & !is.na(abun_v) & abun_v <  ab_t2] <- 3
    tv <- rast(TEMPLATE); values(tv) <- tv_t
    
    # T1: < itn_k1 | T2: itn_k1 to itn_k2 | T3: >= itn_k2
    ti <- rast(TEMPLATE); values(ti) <- NA
    
    
    # T1: < pfpr_k1 | T2: pfpr_k1 to pfpr_k2 | T3: >= pfpr_k2
    # UC2: ITN use scored 1-3 (high = Score 1), abundance scored 1-3
    # PfPR < 5% is a hard filter applied via data_mask
    pfpr_ok <- PFPR_ALIGNED < pfpr_cap
    ti[!is.na(data_mask) & pfpr_ok & ITN_ALIGNED >= itn_k1] <- 1
    ti[!is.na(data_mask) & pfpr_ok & ITN_ALIGNED >= itn_k2 & ITN_ALIGNED < itn_k1] <- 2
    ti[!is.na(data_mask) & pfpr_ok & ITN_ALIGNED <  itn_k2] <- 3
    
    score <- tv + ti  # abundance + ITN use: range 2-6
    
    out <- rast(TEMPLATE); values(out) <- NA
    out[valid & pfpr_ok & score <= 3] <- 1
    out[valid & pfpr_ok & score >= 4 & score <= 5] <- 2
    out[valid & pfpr_ok & score == 6] <- 3
    out <- mask(out, ADMIN0_A)
    score_m <- mask(score, ADMIN0_A)
    list(tier = out, score = score_m)
  })
  
  # score_r: continuous score 3-9 | tier_r: discrete 1/2/3 for tables/legend
  plot_tier <- function(tier_r, title_txt) {
    vals <- sort(unique(na.omit(as.vector(values(tier_r)))))
    vals <- vals[vals %in% 1:3]
    if (length(vals) == 0) { plot.new(); title("No eligible cells"); return(invisible()) }
    
    tier_cols   <- c("1" = "#1a9641", "2" = "#f4d03f", "3" = "#d7191c")
    tier_breaks <- c(0.5, 1.5, 2.5, 3.5)
    
    af   <- ext(AFRICA0_A)
    xlim <- c(xmin(af), xmax(af)); ylim <- c(ymin(af), ymax(af))
    
    # Country zoom takes priority over auto-zoom
    zoom_iso <- input$zoom_country
    if (nchar(zoom_iso) > 0) {
      ctry_v <- vect(afro_sf[afro_sf$GID_0 == zoom_iso, ])
      ctry_v <- if (!same.crs(ctry_v, TEMPLATE)) project(ctry_v, crs(TEMPLATE)) else ctry_v
      ce    <- ext(ctry_v)
      dx    <- diff(c(xmin(ce), xmax(ce))); dy <- diff(c(ymin(ce), ymax(ce)))
      pad   <- max(dx, dy) * 0.25
      xlim  <- c(xmin(ce) - pad, xmax(ce) + pad)
      ylim  <- c(ymin(ce) - pad, ymax(ce) + pad)
    } else if (isTRUE(input$auto_zoom)) {
      idx <- which(!is.na(values(tier_r)))
      if (length(idx) > 0) {
        xy <- xyFromCell(tier_r, idx)
        xr <- range(xy[,1]); yr <- range(xy[,2])
        dx <- diff(xr); dy <- diff(yr)
        if (!is.finite(dx)||dx==0) dx <- res(tier_r)[1]*2
        if (!is.finite(dy)||dy==0) dy <- res(tier_r)[2]*2
        xlim <- c(max(xr[1]-dx*0.1, xmin(af)), min(xr[2]+dx*0.1, xmax(af)))
        ylim <- c(max(yr[1]-dy*0.1, ymin(af)), min(yr[2]+dy*0.1, ymax(af)))
      }
    }
    e_view   <- ext(xlim[1],xlim[2],ylim[1],ylim[2])
    af0_view <- crop(AFRICA0_A, e_view)
    v0_view  <- crop(ADMIN0_A, e_view)
    v1_view  <- crop(ADMIN1_A, e_view)
    tier_view <- crop(tier_r, e_view)
    
    # 4th colour: malaria present (PfPR > 0) but not in any tier
    malaria_bg      <- ifel(!is.na(PFPR_ALIGNED) & PFPR_ALIGNED > 0 &
                              is.na(tier_r), 0, NA)
    malaria_bg      <- mask(malaria_bg, ADMIN0_A)
    malaria_bg_view <- crop(malaria_bg, e_view)
    
    par(mar = c(1,1,2.5,1))
    plot(af0_view, col="#e4e4e4", border=NA, axes=FALSE, xlim=xlim, ylim=ylim,
         main=title_txt, cex.main=1.0)
    plot(v0_view, add=TRUE, col="#f0f0f0", border=NA)
    
    # Draw malaria-present background first (behind tier colours)
    plot(malaria_bg_view, add=TRUE,
         col    = "#b0c4d8",
         breaks = c(-0.5, 0.5),
         legend = FALSE, axes = FALSE)
    
    if (length(vals) > 0) {
      # Use fixed 3-colour palette with full breaks so colours always match tiers
      plot(tier_view, add=TRUE,
           col    = c("#1a9641", "#f4d03f", "#d7191c"),
           breaks = c(0.5, 1.5, 2.5, 3.5),
           legend = FALSE, axes = FALSE)
    }
    
    plot(v1_view, add=TRUE, lwd=0.3, col=NA, border="#cccccc")
    plot(v0_view, add=TRUE, lwd=0.6, col=NA, border="#888888")
    plot(af0_view, add=TRUE, lwd=0.4, col=NA, border="#aaaaaa")
    
    legend("bottomleft",
           legend = c("Tier 1", "Tier 2", "Tier 3", "Malaria present, not eligible"),
           fill   = c("#1a9641", "#f4d03f", "#d7191c", "#b0c4d8"),
           border = "grey40",
           bty    = "o", bg = "white", box.col = "grey80",
           cex    = 0.85, xpd = TRUE, title.font = 2)
  }
  
  output$map_uc2 <- renderPlot({ res <- tier_weighted(); tr <- if (is.list(res)) res$tier else res; plot_tier(tr, "") })
  
  output$cov_table <- renderTable({
    res  <- tier_weighted(); tr <- if (is.list(res)) res$tier else res
    n_afro <- nrow(ADMIN0_A)   # total SSA countries = denominator
    
    # Raw km² for a mask raster
    area_km2_raw <- function(m) {
      a <- as.numeric(global(mask(CELL_AREA_KM2, m), "sum", na.rm = TRUE)[1, 1])
      if (is.finite(a)) a else 0
    }
    
    # Species range in SSA — denominator varies by selected species
    sp      <- input$species
    base_p  <- rast(file.path(data_dir, paste0(sp, "_aligned.tif")))
    sp_mask <- ifel(!is.na(base_p) & base_p > 0, 1, NA)
    sp_mask <- mask(sp_mask, ADMIN0_A)
    sp_range_ssa <- area_km2_raw(sp_mask)
    
    # km² formatted with % of species range in SSA in brackets
    area_fmt <- function(m) {
      a <- area_km2_raw(m)
      s <- format(round(a), big.mark = ",")
      if (is.finite(sp_range_ssa) && sp_range_ssa > 0)
        s <- paste0(s, " (", formatC(100 * a / sp_range_ssa, format = "f", digits = 1),
                    "% of species range in SSA)")
      s
    }
    
    # Country count using cell centres only (no touches)
    cnt <- function(m) {
      cid <- rasterize(ADMIN0_A, m, field = seq_len(nrow(ADMIN0_A)), touches = FALSE)
      hit <- !is.na(cid) & !is.na(m)
      length(unique(na.omit(values(ifel(hit, cid, NA)))))
    }
    cnt_fmt <- function(m) {
      n <- cnt(m)
      paste0(n, " / ", n_afro, " (", round(100 * n / n_afro, 1), "%)")
    }
    
    m1   <- ifel(tr == 1, 1, NA)
    m12  <- ifel(tr <= 2 & !is.na(tr), 1, NA)
    m123 <- ifel(!is.na(tr), 1, NA)
    
    data.frame(
      Tier         = c("Tier 1",
                       "Tier 1 + 2 (cumulative)",
                       "Tier 1 + 2 + 3 (cumulative)"),
      Countries    = c(cnt_fmt(m1), cnt_fmt(m12), cnt_fmt(m123)),
      "Area (km²)" = c(area_fmt(m1), area_fmt(m12), area_fmt(m123)),
      check.names = FALSE
    )
  })
  
  output$burden_table <- renderTable({
    res <- tier_weighted(); tr <- if (is.list(res)) res$tier else res
    # UC2: report area (km²) as % of total elimination-eligible area (PfPR < 5%)
    area_km2 <- function(m) {
      v <- as.numeric(global(mask(CELL_AREA_KM2, m), "sum", na.rm = TRUE)[1,1])
      if (!is.finite(v)) v <- 0
      paste0(format(round(v), big.mark = ","),
             " (", formatC(100 * v / ELIM_AREA, format = "f", digits = 1), "% elim. zone)")
    }
    m1   <- ifel(tr == 1, 1, NA)
    m12  <- ifel(tr <= 2 & !is.na(tr), 1, NA)
    m123 <- ifel(!is.na(tr), 1, NA)
    data.frame(
      Tier = c("Tier 1",
               "Tier 1 + 2 (cumulative)",
               "Tier 1 + 2 + 3 (cumulative)"),
      `Area km² (% of elimination-eligible zone)` = c(area_km2(m1), area_km2(m12), area_km2(m123)),
      check.names = FALSE
    )
  })
  
  # Bivariate sensitivity — a 5 x 5 grid of dominance and ITN use Score 1 thresholds centred on the
  # current slider values (10-point steps). Works on eligible-cell vectors, so it is fast.
  sens_biv_data <- reactive({
    sp_names   <- c("arabiensis","coluzzii","gambiae")
    sp_labels  <- c("An. arabiensis","An. coluzzii","An. gambiae s.s.")
    gap_itn    <- (input$itn_t1  - input$itn_t2)  / 100   # Score 2 band width kept as set on the map
    gap_dom    <- (input$abun_t1 - input$abun_t2) / 100
    clip     <- function(x) sort(unique(pmin(pmax(x, 5), 100)))
    dom_grid <- clip(input$abun_t1 + c(-2, -1, 0, 1, 2) * 10) / 100
    itn_grid <- clip(input$itn_t1  + c(-2, -1, 0, 1, 2) * 10) / 100
    
    area_all <- values(CELL_AREA_KM2)[, 1]
    ssa_ok   <- !is.na(values(mask(CELL_AREA_KM2, ADMIN0_A))[, 1])
    itn_all  <- values(ITN_ALIGNED)[, 1]
    
    rows <- list()
    withProgress(message = "Computing bivariate sensitivity...", value = 0, {
      for (s in seq_along(sp_names)) {
        base_sp  <- rast(file.path(data_dir, paste0(sp_names[s], "_aligned.tif")))
        abun_all <- values(base_sp)[, 1]
        valid    <- values(ifel(!is.na(PFPR_ALIGNED) & PFPR_ALIGNED > 0 & PFPR_ALIGNED < pfpr_cap &
                                  !is.na(ITN_ALIGNED) & !is.na(base_sp) & base_sp > 0, 1, NA))[, 1]
        idx <- which(!is.na(valid) & ssa_ok & !is.na(abun_all) & !is.na(itn_all))
        ab  <- abun_all[idx]; it <- itn_all[idx]; ar <- area_all[idx]
        
        # ITN use score for each ITN use threshold (Score 2 boundary as in the single-parameter view)
        isc <- lapply(itn_grid, function(ti) 1 + (it < ti) + (it < (ti - gap_itn)))
        
        for (td in dom_grid) {
          dsc <- 1 + (ab < td) + (ab < (td - gap_dom))
          for (j in seq_along(itn_grid)) {
            rows[[length(rows) + 1]] <- data.frame(
              species = sp_labels[s], dom = round(td * 100), itn = round(itn_grid[j] * 100),
              area = sum(ar[(dsc + isc[[j]]) <= 3]))
          }
        }
        setProgress(s / length(sp_names))
      }
    })
    do.call(rbind, rows)
  })
  
  output$sens_plot_ui <- renderUI({
    if (identical(input$sens_param, "biv")) plotOutput("sens_biv_plot", height = 700)
    else plotly::plotlyOutput("sens_plot", height = 600)
  })
  
  output$sens_biv_plot <- renderPlot({
    db  <- sens_biv_data()
    b_d <- input$abun_t1; b_i <- input$itn_t1
    db <- do.call(rbind, lapply(split(db, db$species), function(d) {
      base <- d$area[d$dom == b_d & d$itn == b_i]
      ok <- length(base) == 1 && is.finite(base) && base > 0
      d$chg  <- if (ok) 100 * (d$area - base) / base else NA_real_
      d$dchg <- if (ok) d$area - base else NA_real_
      d
    }))
    db$species <- factor(db$species, levels = c("An. arabiensis", "An. coluzzii", "An. gambiae s.s."))
    xl <- sort(unique(db$itn)); yl <- sort(unique(db$dom))
    xlab <- ifelse(xl == b_i, paste0("\u2265 ", xl, "%\n(baseline)"), paste0("\u2265 ", xl, "%"))
    ylab <- ifelse(yl == b_d, paste0("\u2265 ", yl, "%\n(baseline)"), paste0("\u2265 ", yl, "%"))
    db$itn_f <- factor(db$itn, levels = xl)
    db$dom_f <- factor(db$dom, levels = yl)
    db$lab   <- ifelse(is.na(db$chg), "n/a", paste0(ifelse(db$chg > 0, "+", ""), round(db$chg, 1), "%"))
    db$lab2  <- ifelse(is.na(db$dchg), "",
                       paste0(ifelse(db$dchg > 0, "+", ""), format(round(db$dchg / 1e3), big.mark = ","), "k km\u00b2"))
    # Full-range colour scale: signed-log transform so every value is shown (nothing capped)
    # while small changes keep the same green-red look.
    slog <- scales::trans_new("slog",
                              transform = function(x) sign(x) * log10(1 + abs(x) / 10),
                              inverse   = function(y) sign(y) * 10 * (10^abs(y) - 1))
    lim  <- max(abs(db$chg), 10, na.rm = TRUE)
    brk  <- c(-100, -50, 0, 100, 500, 1000, 2000, 4000)
    brk  <- brk[abs(brk) <= lim]
    dark <- !is.na(db$chg) & abs(slog$transform(db$chg)) > 0.6 * slog$transform(lim)
    db$dark <- dark
    base_rows <- db[db$dom == b_d & db$itn == b_i, ]
    
    ggplot(db, aes(itn_f, dom_f, fill = chg)) +
      geom_tile(colour = "white", linewidth = 0.8) +
      geom_text(aes(label = lab, colour = dark),
                size = 3.2, fontface = "bold", vjust = -0.35, show.legend = FALSE) +
      geom_text(aes(label = lab2, colour = dark),
                size = 2.5, vjust = 1.35, show.legend = FALSE) +
      scale_colour_manual(values = c("TRUE" = "white", "FALSE" = "grey15")) +
      geom_tile(data = base_rows, aes(itn_f, dom_f), inherit.aes = FALSE,
                fill = NA, colour = "black", linewidth = 1.6) +
      facet_wrap(~ species, ncol = 2) +
      scale_fill_gradient2(low = "#d7191c", mid = "#f7f7f7", high = "#1a9641", midpoint = 0,
                           limits = c(-lim, lim), trans = slog, breaks = brk,
                           labels = function(x) paste0(ifelse(x > 0, "+", ""), x, "%"),
                           na.value = "grey85",
                           name = "% change in\nTier 1 area",
                           guide = guide_colourbar(barheight = grid::unit(9, "cm"),
                                                   barwidth  = grid::unit(0.6, "cm"),
                                                   ticks.colour = "grey30")) +
      scale_x_discrete(labels = xlab) +
      scale_y_discrete(labels = ylab) +
      labs(x = "ITN use threshold", y = "Dominance threshold") +
      theme_minimal(base_size = 12) +
      theme(panel.grid      = element_blank(),
            strip.text      = element_text(face = "italic"),
            strip.background = element_rect(fill = "white", colour = "grey80"),
            axis.text       = element_text(size = 9, colour = "grey30"),
            legend.text     = element_text(size = 10),
            legend.title    = element_text(size = 10))
  })
  
  # Univariate sensitivity — ITN use or dominance ratio threshold
  sens_data <- reactive({
    param     <- input$sens_param
    sp_names  <- c("arabiensis","coluzzii","gambiae")
    sp_labels <- c("An. arabiensis","An. coluzzii","An. gambiae s.s.")
    
    def_itn_t1  <- 0.30; def_itn_t2  <- 0.15
    thresholds  <- switch(param,
                          itn  = seq(0.10, 0.90, by = 0.05),
                          abun = seq(0.10, 0.90, by = 0.05)
    )
    cell_area   <- CELL_AREA_KM2
    
    area_t1_fn <- function(tv_v, ti_v) {
      sc     <- tv_v + ti_v
      out    <- rep(NA_real_, length(sc))
      out[!is.na(sc) & sc <= 3] <- 1
      tier_r <- rast(TEMPLATE); values(tier_r) <- out
      tier_r <- mask(tier_r, ADMIN0_A)
      tier_r[tier_r != 1] <- NA
      a <- as.numeric(global(mask(cell_area, tier_r), "sum", na.rm = TRUE)[1,1])
      if (!is.finite(a)) 0 else a
    }
    
    itn_v <- values(ITN_ALIGNED)
    
    rows <- list()
    withProgress(message = "Computing sensitivity curves...", value = 0, {
      total <- length(sp_names) * length(thresholds)
      done  <- 0
      for (s in seq_along(sp_names)) {
        sp      <- sp_names[s]
        base_sp <- rast(file.path(data_dir, paste0(sp, "_aligned.tif")))
        abun_sp <- values(base_sp)
        valid_sp <- values(ifel(!is.na(PFPR_ALIGNED) & PFPR_ALIGNED > 0 & PFPR_ALIGNED < pfpr_cap &
                                  !is.na(ITN_ALIGNED) & !is.na(base_sp) &
                                  base_sp > 0, 1, NA))
        
        # For abun sweep, cap thresholds at species' actual max dominance ratio
        sp_thresholds <- if (param == "abun") {
          sp_max <- max(abun_sp, na.rm = TRUE)
          thresholds[thresholds <= sp_max]
        } else thresholds
        
        # Dominance ratio score uses current slider values
        ab_t1_s <- input$abun_t1 / 100
        ab_t2_s <- input$abun_t2 / 100
        tv_def <- ifelse(!is.na(valid_sp) & !is.na(abun_sp) & abun_sp >= ab_t1_s, 1,
                         ifelse(!is.na(valid_sp) & !is.na(abun_sp) & abun_sp >= ab_t2_s, 2,
                                ifelse(!is.na(valid_sp) & !is.na(abun_sp), 3, NA)))
        
        for (th in sp_thresholds) {
          if (param == "abun") {
            t2_eff_a <- max(th - 0.10, 0.05)
            tv_v2 <- ifelse(!is.na(valid_sp) & !is.na(abun_sp) & abun_sp >= th,       1,
                            ifelse(!is.na(valid_sp) & !is.na(abun_sp) & abun_sp >= t2_eff_a, 2,
                                   ifelse(!is.na(valid_sp) & !is.na(abun_sp), 3, NA)))
            ti_def <- ifelse(!is.na(valid_sp) & !is.na(itn_v) & itn_v >= def_itn_t1, 1,
                             ifelse(!is.na(valid_sp) & !is.na(itn_v) & itn_v >= def_itn_t2, 2,
                                    ifelse(!is.na(valid_sp) & !is.na(itn_v), 3, NA)))
            area <- area_t1_fn(tv_v2, ti_def)
          } else {
            itn_t2_eff <- min(th - 0.10, def_itn_t2)
            ti_v2 <- ifelse(!is.na(valid_sp) & !is.na(itn_v) & itn_v >= th,          1,
                            ifelse(!is.na(valid_sp) & !is.na(itn_v) & itn_v >= itn_t2_eff,  2,
                                   ifelse(!is.na(valid_sp) & !is.na(itn_v), 3, NA)))
            area <- area_t1_fn(tv_def, ti_v2)
          }
          rows[[length(rows)+1]] <- data.frame(
            species = sp_labels[s], threshold = round(th * 100),
            area = area
          )
          done <- done + 1
          setProgress(done / total)
        }
      }
    })
    do.call(rbind, rows)
  })
  
  output$sens_plot <- plotly::renderPlotly({
    param <- input$sens_param
    
    df    <- sens_data()
    sp_cols <- c(
      "An. arabiensis"   = "#e41a1c",
      "An. coluzzii"     = "#377eb8",
      "An. gambiae s.s." = "#984ea3"
    )
    baseline_th <- switch(param,
                          itn  = input$itn_t1,
                          abun = input$abun_t1
    )
    x_label <- switch(param,
                      itn  = "Minimum ITN use for Score 1 (%)",
                      abun = "Minimum dominance ratio for Score 1 (%)"
    )
    hover_label <- switch(param,
                          itn  = "ITN use Score 1 threshold",
                          abun = "Dominance Score 1 threshold"
    )
    
    df_plot <- do.call(rbind, lapply(unique(df$species), function(sp) {
      d        <- df[df$species == sp, ]
      baseline <- d$area[which.min(abs(d$threshold - baseline_th))]
      if (!is.finite(baseline)) baseline <- 0  # guard for restricted-range species with no Tier 1
      d$additional_km2 <- round(d$area - baseline)
      d
    }))
    
    fig <- plotly::plot_ly()
    for (sp in unique(df_plot$species)) {
      d <- df_plot[df_plot$species == sp, ]
      fig <- plotly::add_trace(fig,
                               data = d, x = ~threshold, y = ~additional_km2,
                               type = "scatter", mode = "lines+markers",
                               name = sp,
                               line   = list(color = sp_cols[sp], width = 2),
                               marker = list(color = sp_cols[sp], size = 7),
                               text   = ~paste0(ifelse(additional_km2 >= 0, "+", ""),
                                                format(round(additional_km2/1e3), big.mark=","), "k km\u00b2"),
                               hovertemplate = paste0(
                                 "<b>", sp, "</b><br>",
                                 hover_label, ": %{x}%<br>",
                                 "Change vs baseline: %{text}<extra></extra>"
                               )
      )
    }
    fig <- plotly::layout(fig,
                          xaxis = list(title = x_label, ticksuffix = "%"),
                          yaxis = list(title = "Change in Tier 1 area vs baseline (km\u00b2)"),
                          hovermode = "x unified",
                          shapes = list(list(type="line", x0=baseline_th, x1=baseline_th,
                                             y0=0, y1=1, yref="paper",
                                             line=list(dash="dash", color="grey50", width=1)))
    )
    fig
  })
  
  output$sens_note <- renderUI({
    if (input$sens_param == "biv") {
      div(style = "font-size:0.83em; color:#666; margin-top:6px;",
          "\u2139 Each tile shows the % change in Tier 1 area when the dominance and ITN use Score 1 thresholds are set to ",
          "that pair of values, relative to the current baseline (black box), with the change in km\u00b2 below. ",
          "Green = more Tier 1 area, red = less. The colour scale spans the full range (log-type, so large gains do not wash out small changes)."
      )
    } else if (input$sens_param == "abun") {
      div(style = "font-size:0.83em; color:#666; margin-top:6px;",
          "ℹ Each species' curve is capped at its maximum observed dominance ratio — ",
          "the x-axis range therefore differs by species."
      )
    }
  })
  
}

shinyApp(ui, server)