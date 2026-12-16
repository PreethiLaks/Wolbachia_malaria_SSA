# Shiny app for the Demonstration trial: Entomological feasibility
# Additive scoring: each parameter scored 1-3, sum determines tier (T1=3-4, T2=5-7, T3=8-9)

library(shiny)
library(terra)
library(sf)
library(plotly)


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
CELL_AREA_KM2 <- rast(file.path(data_dir, "cell_area_km2.tif"))
TEMPLATE      <- PFPR_ALIGNED

# Ensure all boundary vectors share the raster CRS
if (!same.crs(ADMIN0_A,  TEMPLATE)) ADMIN0_A  <- project(ADMIN0_A,  crs(TEMPLATE))
if (!same.crs(ADMIN1_A,  TEMPLATE)) ADMIN1_A  <- project(ADMIN1_A,  crs(TEMPLATE))
if (!same.crs(AFRICA0_A, TEMPLATE)) AFRICA0_A <- project(AFRICA0_A, crs(TEMPLATE))
if (!same.crs(AFRICA1_A, TEMPLATE)) AFRICA1_A <- project(AFRICA1_A, crs(TEMPLATE))

sp_names   <- c("arabiensis","coluzzii","gambiae")

# Pre-computed default tier rasters — load instantly
DEFAULT_TIERS <- lapply(setNames(sp_names, sp_names), function(sp) {
  rast(file.path(data_dir, paste0("tier_demo_", sp, ".tif")))
})

# Species aligned rasters — loaded on demand when thresholds change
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
      h3("Demonstration trial — Entomological feasibility"),
      p(style = "color:#666; font-size:0.9em; margin-top:-8px;",
        "Spatial eligibility for Wolbachia entomological demonstration across SSA | ",
        em("An. arabiensis, An. coluzzii, An. gambiae s.s."))
    )
  ),
  
  sidebarLayout(
    sidebarPanel(width = 3,
                 
                 div(class = "method-box",
                     strong("How this works:"), br(),
                     "Each parameter is scored 1 (optimal) to 3 (suboptimal). ",
                     "Scores are summed to assign each pixel a tier: ",
                     "Tier 1 (score 3–4) = highest priority, Tier 2 (score 5–7), Tier 3 (score 8–9)."
                 ),
                 
                 h4("Species"),
                 selectInput("species", NULL,
                             choices  = c("An. arabiensis" = "arabiensis",
                                          "An. coluzzii"   = "coluzzii",
                                          "An. gambiae s.s." = "gambiae"),
                             selected = "arabiensis"),
                 
                 hr(),
                 
                 # Dominance ratio sliders
                 h4("Vector dominance ratio"),
                 helpText("Higher dominance = better for trial. Tier 1 sites have the most dominant species."),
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
                 helpText("Lower ITN use = better for trial. Tier 1 requires the lowest ITN use."),
                 selectInput("itn_preset", "Threshold preset:",
                             choices  = c("Strict (default)" = "strict",
                                          "Moderate"         = "moderate",
                                          "Relaxed"          = "relaxed",
                                          "Custom"           = "custom"),
                             selected = "strict"),
                 sliderInput("itn_t1", "Tier 1 maximum ITN use (%)",
                             min = 5, max = 50, value = 15, step = 1),
                 sliderInput("itn_t2", "Tier 2 maximum ITN use (%)",
                             min = 10, max = 60, value = 30, step = 1),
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
                 helpText("Lower PfPR = better for trial. Tier 1 requires the lowest transmission."),
                 selectInput("pfpr_preset", "Threshold preset:",
                             choices  = c("Strict (default)" = "strict",
                                          "Moderate"         = "moderate",
                                          "Relaxed"          = "relaxed",
                                          "Custom"           = "custom"),
                             selected = "strict"),
                 sliderInput("pfpr_t1", "Tier 1 maximum PfPR (%)",
                             min = 5, max = 40, value = 15, step = 1),
                 sliderInput("pfpr_t2", "Tier 2 maximum PfPR (%)",
                             min = 10, max = 60, value = 40, step = 1),
                 div(class = "tier-summary",
                     tags$span(style="font-weight:bold;", "Score 1: "),
                     textOutput("pfpr_tier1_label", inline = TRUE), " | ",
                     tags$span(style="font-weight:bold;", "Score 2: "),
                     textOutput("pfpr_tier2_label", inline = TRUE), " | ",
                     tags$span(style="font-weight:bold;", "Score 3: "),
                     textOutput("pfpr_tier3_label", inline = TRUE)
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
                         plotOutput("map_uc1a", height = 650)
                ),
                tabPanel("Impact & Coverage",
                         br(),
                         h4("Coverage"),
                         tableOutput("cov_table"),
                ),
                tabPanel("Sensitivity",
                         br(),
                         div(style = "max-width: 300px;",
                             selectInput("sens_param", "Vary which parameter?",
                                         choices = c(
                                           "ITN use (Score 1 boundary)"            = "itn",
                                           "PfPR (Score 1 boundary)"                    = "pfpr",
                                           "Vector dominance ratio (Score 1 boundary)"  = "abun"
                                         ),
                                         selected = "itn"
                             )
                         ),
                         helpText("Other parameters are fixed at their current values from the Map tab.
                    The dashed line marks the current baseline."),
                         plotly::plotlyOutput("sens_plot", height = 500),
                         uiOutput("sens_note")
                )
              )
    )
  )
)

server <- function(input, output, session) {
  
  # Preset values for each parameter
  itn_presets  <- list(strict=c(15,30), moderate=c(20,35), relaxed=c(25,40))
  pfpr_presets <- list(strict=c(15,40), moderate=c(25,50), relaxed=c(40,60))
  
  # Update ITN use sliders when preset changes
  observeEvent(input$itn_preset, {
    if (input$itn_preset != "custom") {
      vals <- itn_presets[[input$itn_preset]]
      updateSliderInput(session, "itn_t1", value = vals[1])
      updateSliderInput(session, "itn_t2", value = vals[2])
    }
  })
  
  # Update PfPR sliders when preset changes
  observeEvent(input$pfpr_preset, {
    if (input$pfpr_preset != "custom") {
      vals <- pfpr_presets[[input$pfpr_preset]]
      updateSliderInput(session, "pfpr_t1", value = vals[1])
      updateSliderInput(session, "pfpr_t2", value = vals[2])
    }
  })
  
  
  # Score summary labels — Dominance ratio (high = Score 1 for demo trial)
  output$abun_tier1_label <- renderText({ paste0("≥", input$abun_t1, "%") })
  output$abun_tier2_label <- renderText({ paste0(input$abun_t2, "–", input$abun_t1, "%") })
  output$abun_tier3_label <- renderText({ paste0("<", input$abun_t2, "%") })
  
  # Tier summary labels — ITN use
  output$itn_tier1_label <- renderText({ paste0("<", input$itn_t1, "%") })
  output$itn_tier2_label <- renderText({ paste0(input$itn_t1, "\u2013", input$itn_t2, "%") })
  output$itn_tier3_label <- renderText({ paste0("\u2265", input$itn_t2, "%") })
  
  # Tier summary labels — PfPR
  output$pfpr_tier1_label <- renderText({ paste0("<", input$pfpr_t1, "%") })
  output$pfpr_tier2_label <- renderText({ paste0(input$pfpr_t1, "\u2013", input$pfpr_t2, "%") })
  output$pfpr_tier3_label <- renderText({ paste0("\u2265", input$pfpr_t2, "%") })
  
  # Default thresholds for demo trial
  def_itn_t1  <- 15;  def_itn_t2  <- 30
  def_pfpr_t1 <- 15;  def_pfpr_t2 <- 40
  def_abun_t1 <- 50;  def_abun_t2 <- 25   # dominance ratio % defaults (high = Score 1)
  
  # Check if user has changed any threshold from default (including dominance ratio)
  at_defaults <- reactive({
    input$itn_t1  == def_itn_t1  & input$itn_t2  == def_itn_t2  &
      input$pfpr_t1 == def_pfpr_t1 & input$pfpr_t2 == def_pfpr_t2 &
      input$abun_t1 == def_abun_t1 & input$abun_t2 == def_abun_t2  # 50% and 25%
  })
  
  # Lazy-load species raster for abundance scoring
  abun_layer <- reactive({
    sp        <- input$species
    base_p    <- rast(sp_path[[sp]])
    data_mask <- ifel(!is.na(PFPR_ALIGNED) & PFPR_ALIGNED > 0 & !is.na(ITN_ALIGNED) &
                        !is.na(base_p) & base_p > 0, 1, NA)
    list(base_p = base_p, data_mask = data_mask)
  }) |> bindCache(input$species)
  
  tier_weighted <- reactive({
    sp <- input$species
    
    # Use pre-computed raster if at defaults — fast path
    if (at_defaults() && !is.null(DEFAULT_TIERS[[sp]])) {
      return(list(tier = DEFAULT_TIERS[[sp]]))
    }
    
    # Otherwise recompute with current thresholds — slow path
    al <- abun_layer()
    base_p <- al$base_p; data_mask <- al$data_mask
    
    itn_k1  <- input$itn_t1  / 100
    itn_k2  <- input$itn_t2  / 100
    pfpr_k1 <- input$pfpr_t1 / 100
    pfpr_k2 <- input$pfpr_t2 / 100
    
    ab_t1  <- input$abun_t1 / 100   # slider is %, dominance ratio is 0–1
    ab_t2  <- input$abun_t2 / 100
    valid  <- !is.na(data_mask)
    abun_v <- values(base_p); valid_v <- values(data_mask)
    
    # Vector score: dominance ratio — high dominance = Score 1 (species dominates biting)
    tv_t <- rep(NA_real_, length(abun_v))
    tv_t[!is.na(valid_v) & !is.na(abun_v) & abun_v >= ab_t1] <- 1
    tv_t[!is.na(valid_v) & !is.na(abun_v) & abun_v >= ab_t2 & abun_v < ab_t1] <- 2
    tv_t[!is.na(valid_v) & !is.na(abun_v) & abun_v <  ab_t2] <- 3
    tv <- rast(TEMPLATE); values(tv) <- tv_t
    
    ti <- rast(TEMPLATE); values(ti) <- NA
    ti[!is.na(data_mask) & ITN_ALIGNED <  itn_k1] <- 1
    ti[!is.na(data_mask) & ITN_ALIGNED >= itn_k1 & ITN_ALIGNED < itn_k2] <- 2
    ti[!is.na(data_mask) & ITN_ALIGNED >= itn_k2] <- 3
    
    tp <- rast(TEMPLATE); values(tp) <- NA
    tp[!is.na(data_mask) & PFPR_ALIGNED <  pfpr_k1] <- 1
    tp[!is.na(data_mask) & PFPR_ALIGNED >= pfpr_k1 & PFPR_ALIGNED < pfpr_k2] <- 2
    tp[!is.na(data_mask) & PFPR_ALIGNED >= pfpr_k2] <- 3
    
    score <- tv + ti + tp
    out <- rast(TEMPLATE); values(out) <- NA
    out[valid & score >= 3 & score <= 4] <- 1
    out[valid & score >= 5 & score <= 7] <- 2
    out[valid & score >= 8 & score <= 9] <- 3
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
  
  output$map_uc1a <- renderPlot({ res <- tier_weighted(); tr <- if (is.list(res)) res$tier else res; plot_tier(tr, "") })
  
  output$cov_table <- renderTable({
    res  <- tier_weighted(); tr <- if (is.list(res)) res$tier else res
    n_afro <- nrow(ADMIN0_A)   # total SSA countries = denominator
    
    # Raw km² for a mask raster
    area_km2_raw <- function(m) {
      a <- as.numeric(global(mask(CELL_AREA_KM2, m), "sum", na.rm = TRUE)[1, 1])
      if (is.finite(a)) a else 0
    }
    
    # Species range in SSA — denominator fixed per species at startup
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
  
  
  # Sensitivity — compute on demand when tab is opened
  sens_data <- reactive({
    param     <- input$sens_param
    sp_names  <- c("arabiensis","coluzzii","gambiae")
    sp_labels <- c("An. arabiensis","An. coluzzii","An. gambiae s.s.")
    
    def_itn_t1  <- 0.15; def_itn_t2  <- 0.30
    def_pfpr_t1 <- 0.15; def_pfpr_t2 <- 0.40
    
    thresholds <- switch(param,
                         itn  = seq(0.05, 0.90, by = 0.05),
                         pfpr = seq(0.05, 0.90, by = 0.05),
                         abun = seq(0.10, 0.90, by = 0.05)
    )
    
    cell_area <- CELL_AREA_KM2
    
    compute_t1_area_vec <- function(tv_v, ti_v, tp_v) {
      sc     <- tv_v + ti_v + tp_v
      out    <- rep(NA_real_, length(sc))
      out[!is.na(sc) & sc >= 3 & sc <= 4] <- 1
      tier_r <- rast(TEMPLATE); values(tier_r) <- out
      tier_r <- mask(tier_r, ADMIN0_A)
      tier_r[tier_r != 1] <- NA
      as.numeric(global(mask(cell_area, tier_r), "sum", na.rm = TRUE)[1,1])
    }
    
    itn_v  <- values(ITN_ALIGNED)
    pfpr_v <- values(PFPR_ALIGNED)
    
    rows <- list()
    withProgress(message = "Computing sensitivity curves...", value = 0, {
      total <- length(sp_names) * length(thresholds)
      done  <- 0
      for (s in seq_along(sp_names)) {
        sp      <- sp_names[s]
        base_sp <- rast(file.path(data_dir, paste0(sp, "_aligned.tif")))
        abun_sp <- values(base_sp)
        valid_sp <- values(ifel(!is.na(PFPR_ALIGNED) & PFPR_ALIGNED > 0 & !is.na(ITN_ALIGNED) &
                                  !is.na(base_sp) & base_sp > 0, 1, NA))
        
        # For abun sweep, cap thresholds at species' actual max dominance ratio
        sp_thresholds <- if (param == "abun") {
          sp_max <- max(abun_sp, na.rm = TRUE)
          thresholds[thresholds <= sp_max]
        } else thresholds
        
        # Dominance ratio score — high dominance = Score 1
        ab_t1_s <- input$abun_t1 / 100
        ab_t2_s <- input$abun_t2 / 100
        tv_def <- ifelse(!is.na(valid_sp) & !is.na(abun_sp) & abun_sp >= ab_t1_s, 1,
                         ifelse(!is.na(valid_sp) & !is.na(abun_sp) & abun_sp >= ab_t2_s & abun_sp < ab_t1_s, 2,
                                ifelse(!is.na(valid_sp) & !is.na(abun_sp), 3, NA)))
        ti_def <- ifelse(!is.na(valid_sp) & !is.na(itn_v) & itn_v <  def_itn_t1, 1,
                         ifelse(!is.na(valid_sp) & !is.na(itn_v) & itn_v <  def_itn_t2, 2,
                                ifelse(!is.na(valid_sp) & !is.na(itn_v), 3, NA)))
        tp_def <- ifelse(!is.na(valid_sp) & !is.na(pfpr_v) & pfpr_v < def_pfpr_t1, 1,
                         ifelse(!is.na(valid_sp) & !is.na(pfpr_v) & pfpr_v < def_pfpr_t2, 2,
                                ifelse(!is.na(valid_sp) & !is.na(pfpr_v), 3, NA)))
        
        for (th in sp_thresholds) {
          if (param == "itn") {
            t2_eff <- max(th + 0.10, def_itn_t2)
            ti_v2  <- ifelse(!is.na(valid_sp) & !is.na(itn_v) & itn_v <  th,     1,
                             ifelse(!is.na(valid_sp) & !is.na(itn_v) & itn_v <  t2_eff, 2,
                                    ifelse(!is.na(valid_sp) & !is.na(itn_v), 3, NA)))
            area <- compute_t1_area_vec(tv_def, ti_v2, tp_def)
          } else if (param == "abun") {
            t2_eff_a <- max(th - 0.10, 0.05)   # Score 2/3 boundary kept 10pp below Score 1/2
            tv_v2 <- ifelse(!is.na(valid_sp) & !is.na(abun_sp) & abun_sp >= th,       1,
                            ifelse(!is.na(valid_sp) & !is.na(abun_sp) & abun_sp >= t2_eff_a, 2,
                                   ifelse(!is.na(valid_sp) & !is.na(abun_sp), 3, NA)))
            area <- compute_t1_area_vec(tv_v2, ti_def, tp_def)
          } else {
            tp_v2 <- ifelse(!is.na(valid_sp) & !is.na(pfpr_v) & pfpr_v < th,          1,
                            ifelse(!is.na(valid_sp) & !is.na(pfpr_v) & pfpr_v < def_pfpr_t2, 2,
                                   ifelse(!is.na(valid_sp) & !is.na(pfpr_v), 3, NA)))
            area <- compute_t1_area_vec(tv_def, ti_def, tp_v2)
          }
          rows[[length(rows)+1]] <- data.frame(
            species = sp_labels[s], threshold = round(th * 100), area_km2 = area
          )
          done <- done + 1
          setProgress(done / total)
        }
      }
    })
    do.call(rbind, rows)
  })
  
  output$sens_plot <- plotly::renderPlotly({
    df    <- sens_data()
    param <- input$sens_param
    
    baseline_th <- switch(param,
                          itn  = input$itn_t1,
                          pfpr = input$pfpr_t1,
                          abun = input$abun_t1
    )
    
    x_label <- switch(param,
                      itn  = "Maximum ITN use for Score 1 (%)",
                      pfpr = "Maximum PfPR for Score 1 (%)",
                      abun = "Minimum dominance ratio for Score 1 (%)"
    )
    
    sp_cols <- c(
      "An. arabiensis"   = "#e41a1c",
      "An. coluzzii"     = "#377eb8",
      "An. gambiae s.s." = "#984ea3"
    )
    
    # Compute % change from baseline for each species
    df_plot <- do.call(rbind, lapply(unique(df$species), function(sp) {
      d        <- df[df$species == sp, ]
      baseline <- d$area_km2[which.min(abs(d$threshold - baseline_th))]
      if (!is.finite(baseline) || baseline <= 0) baseline <- 1  # avoid /0 for restricted-range species
      d$pct_change <- round(100 * (d$area_km2 - baseline) / baseline, 1)
      d$y_log      <- pmax(d$pct_change + 100, 1)  # floor at 1 so log scale never sees 0 or negative
      d
    }))
    
    # Y axis ticks: show as % change
    log_breaks <- c(10, 25, 50, 75, 100, 150, 200, 300, 500, 1000, 3300)
    log_labels <- c("-90%","-75%","-50%","-25%","0%","+50%","+100%","+200%","+400%","+900%","+3200%")
    
    fig <- plotly::plot_ly()
    for (sp in unique(df_plot$species)) {
      d <- df_plot[df_plot$species == sp, ]
      fig <- plotly::add_trace(fig,
                               data = d, x = ~threshold, y = ~y_log,
                               type = "scatter", mode = "lines+markers",
                               name = sp,
                               line   = list(color = sp_cols[sp], width = 2),
                               marker = list(color = sp_cols[sp], size = 7),
                               text   = ~paste0(ifelse(pct_change >= 0, "+", ""), pct_change, "%"),
                               hovertemplate = paste0(
                                 "<b>", sp, "</b><br>",
                                 x_label, ": %{x}%<br>",
                                 "Change from baseline: %{text}<extra></extra>"
                               )
      )
    }
    
    fig <- plotly::layout(fig,
                          xaxis = list(title = x_label),
                          yaxis = list(
                            title    = "% change in Tier 1 eligible area from baseline",
                            type     = "log",
                            tickvals = log_breaks,
                            ticktext = log_labels,
                            range    = c(log10(max(10, min(df_plot$y_log, na.rm=TRUE) * 0.7)),
                                         log10(max(df_plot$y_log, na.rm=TRUE) * 1.3))
                          ),
                          shapes = list(
                            list(type = "line", x0 = baseline_th, x1 = baseline_th,
                                 y0 = 0, y1 = 1, yref = "paper",
                                 line = list(color = "grey50", dash = "dash", width = 1.5)),
                            list(type = "line", x0 = min(df$threshold), x1 = max(df$threshold),
                                 y0 = 100, y1 = 100,
                                 line = list(color = "black", width = 1.2))
                          ),
                          annotations = list(list(
                            x = baseline_th, y = 1, yref = "paper",
                            text = "current", showarrow = FALSE,
                            font = list(color = "grey50", size = 11),
                            xanchor = "left", yanchor = "bottom"
                          )),
                          legend        = list(orientation = "h", y = -0.2),
                          hovermode     = "x unified",
                          plot_bgcolor  = "white",
                          paper_bgcolor = "white"
    )
    fig
  })
  
  output$sens_note <- renderUI({
    if (input$sens_param == "abun") {
      div(style = "font-size:0.83em; color:#666; margin-top:6px;",
          "ℹ Each species' curve is capped at its maximum observed dominance ratio — ",
          "the x-axis range therefore differs by species."
      )
    }
  })
  
}

shinyApp(ui, server)