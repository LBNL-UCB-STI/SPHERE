# =============================================================================
# app/R/mod_results.R — "Results map" tab
#
# Maps hia_person.R outputs, one comparison x source x run x pollutant:
#   Attributable burden   counterfactual -> scenario: cases attributable to
#                         the scenario's concentrations (white -> dark red)
#   Scenario difference   reference -> test: change in attributable cases,
#                         test - reference (blue = fewer, red = more)
# Values are Monte Carlo medians; rates are per 100,000 analysed residents of
# each unit. Study-area totals come from totals.csv (exact 95% UIs).
# Colours follow map_burden_person.R and map_impact_person.R: signed square-
# root scale, capped at a percentile of |value|, grey for units with no (or
# too few) analysed residents.
# =============================================================================

results_ui <- function(id) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      width = 340,
      shiny::selectInput(ns("project"), "Project", choices = NULL),
      shiny::selectInput(ns("hia"), "HIA run", choices = NULL),
      shiny::radioButtons(ns("analysis"), NULL,
                          choices = c("Attributable burden" = "burden",
                                      "Difference between scenarios" = "impact")),
      shiny::selectInput(ns("comparison"), "Scenario", choices = NULL),
      shiny::selectInput(ns("source"), "Exposure source", choices = NULL),
      shiny::selectInput(ns("run"), "Health outcome run", choices = NULL),
      shiny::selectInput(ns("pollutant"), "Pollutant", choices = NULL),
      shiny::selectInput(ns("geo"), "Geography", choices = NULL),
      shiny::radioButtons(ns("metric"), "Show", choices = c("Rate per 100,000" = "rate_per_100k")),
      bslib::accordion(
        open = FALSE,
        bslib::accordion_panel(
          "Colour scale",
          shiny::radioButtons(ns("trans"), NULL, inline = TRUE,
                              choices = c("Square root" = "sqrt", "Linear" = "linear")),
          shiny::sliderInput(ns("cap_q"), "Scale ends at percentile of |value|",
                             min = 0.90, max = 1, value = 0.99, step = 0.005),
          shiny::numericInput(ns("min_pop"), "Grey out units with fewer analysed residents than",
                              value = 0, min = 0, step = 5)
        )
      ),
      shiny::hr(),
      shiny::uiOutput(ns("summary")),
      shiny::div(
        class = "d-flex gap-2",
        shiny::downloadButton(ns("download"), "Download (CSV)", class = "btn-sm"),
        shiny::actionButton(ns("rescan"), "Rescan results", class = "btn-sm btn-outline-secondary")
      )
    ),
    bslib::navset_card_tab(
      bslib::nav_panel("Map",   leaflet::leafletOutput(ns("map"), height = "72vh")),
      bslib::nav_panel("Table", DT::DTOutput(ns("table")))
    )
  )
}

results_server <- function(id, root, geo) {
  shiny::moduleServer(id, function(input, output, session) {

    update_keep <- function(inputId, choices, prefer = NULL) {
      cur <- shiny::isolate(input[[inputId]])
      vals <- unname(choices)
      sel <- if (!is.null(cur) && cur %in% vals) cur
             else if (!is.null(prefer) && any(prefer %in% vals)) prefer[prefer %in% vals][1]
             else vals[1]
      shiny::updateSelectInput(session, inputId, choices = choices, selected = sel)
    }

    # ---- HIA runs, comparisons, sources -------------------------------------
    runs <- shiny::reactive({
      input$rescan
      find_hia_runs(root)
    })
    # Projects: folders under <results>/ with HIA runs; the newest run's
    # project first. Runs are listed for the chosen project only.
    shiny::observe({
      r <- runs()
      update_keep("project", unique(r$project))
    })
    shiny::observe({
      shiny::req(input$project)
      r <- runs()
      r <- r[r$project == input$project, ]
      update_keep("hia", stats::setNames(r$path, hia_run_label(r, project = FALSE)))
    })
    hia_row <- shiny::reactive({
      r <- runs()
      shiny::validate(shiny::need(nrow(r) > 0, paste0(
        "No hia_person.R outputs found in ", results_root(root),
        "/<project>/hia_<geo>_<timestamp>/. Run scripts/04_hia/hia_person.R first.")))
      shiny::req(input$hia %in% r$path)
      r[r$path == input$hia, ]
    })

    # Wording for this run's project (config/projects/<project>.R, config.R)
    labs <- shiny::reactive({
      input$rescan
      project_labels(root, hia_row()$project)
    })

    comps <- shiny::reactive({
      input$rescan
      list_comparisons(hia_row()$path)
    })
    shiny::observe({
      cm <- comps()
      cm <- cm[cm$analysis == input$analysis, ]
      labs <- if (input$analysis == "burden")
        lbl(cm$test, labs()$scenario)
      else
        sprintf("%s vs %s", lbl(cm$test, labs()$scenario), lbl(cm$reference, labs()$scenario))
      update_keep("comparison", stats::setNames(cm$path, labs))
    })
    cmp_row <- shiny::reactive({
      cm <- comps()
      shiny::validate(shiny::need(any(cm$analysis == input$analysis), if (input$analysis == "burden")
        "This HIA run has no burden comparisons (reference \"counterfactual\")."
        else "This HIA run has no comparisons between two scenarios."))
      shiny::req(input$comparison %in% cm$path)
      cm[cm$path == input$comparison, ]
    })

    shiny::observe({
      s <- list_sources(cmp_row()$path)
      update_keep("source", stats::setNames(s, lbl(s, labs()$source)))
    })
    src_path <- shiny::reactive({
      shiny::req(input$source)
      p <- file.path(cmp_row()$path, input$source)
      shiny::req(dir.exists(p))
      p
    })

    shiny::observe({
      g <- result_geos(src_path(), hia_row()$geo)
      update_keep("geo", stats::setNames(names(g), unname(geo_word[g])))
    })
    level <- shiny::reactive({
      g <- result_geos(src_path(), hia_row()$geo)
      shiny::req(input$geo %in% names(g))
      unname(g[[input$geo]])
    })

    # ---- Data ---------------------------------------------------------------
    dat <- shiny::reactive({
      f <- file.path(src_path(), paste0(input$geo, ".csv"))
      shiny::req(file.exists(f))
      shiny::withProgress(message = paste("Reading", basename(f)), value = 0.5, {
        std_geoid(read_result_csv(f), level())
      })
    })
    totals <- shiny::reactive({
      f <- file.path(src_path(), "totals.csv")
      if (file.exists(f)) read_result_csv(f) else NULL
    })

    shiny::observe({
      d <- dat()
      r <- d |>
        dplyr::distinct(dplyr::across(dplyr::any_of(c("run_id", "otcm_nm", "label")))) |>
        dplyr::distinct(run_id, .keep_all = TRUE) |>
        dplyr::arrange(run_id)
      labs <- if ("otcm_nm" %in% names(r))
        sprintf("%s \u00b7 %s", r$run_id, lbl(r$otcm_nm, labs()$outcome)) else r$run_id
      update_keep("run", stats::setNames(r$run_id, labs))
      p <- sort(unique(d$pollutant))
      update_keep("pollutant", stats::setNames(p, lbl(p, labs()$pollutant)), prefer = "PM25")
    })

    sel <- shiny::reactive({
      shiny::req(input$run, input$pollutant)
      d <- dplyr::filter(dat(), run_id == input$run, pollutant == input$pollutant)
      shiny::req(nrow(d) > 0)
      d
    })
    # ---- Analysed residents by age, per mapped unit --------------------------
    # From cells_long.csv (hia_person.R; not written for block runs): P by
    # analysis unit x age group (x any strata) for each run and pollutant,
    # summed to the mapped level by GEOID prefix. NULL when not available.
    age_pop <- shiny::reactive({
      f <- file.path(src_path(), "cells_long.csv")
      if (!file.exists(f)) return(NULL)
      cl <- read_result_csv(f)
      id <- intersect(c("geoid", "analysis_geoid"), names(cl))[1]
      if (is.na(id) || !all(c("age_grp", "P") %in% names(cl))) return(NULL)
      if ("run_id" %in% names(cl))    cl <- cl[cl$run_id == input$run, ]
      if ("pollutant" %in% names(cl)) cl <- cl[cl$pollutant == input$pollutant, ]
      w <- c(state = 2, county = 5, tract = 11, block_group = 12, block = 15)[[level()]]
      g <- as.character(cl[[id]])
      if (nrow(cl) == 0 || any(nchar(g) < w, na.rm = TRUE)) return(NULL)
      a <- data.frame(geoid = substr(g, 1, w), age_grp = cl$age_grp, P = cl$P) |>
        dplyr::filter(!is.na(age_grp)) |>
        dplyr::group_by(geoid, age_grp) |>
        dplyr::summarise(P = sum(P, na.rm = TRUE), .groups = "drop")
      ord <- sort_ages(a$age_grp)
      a |>
        dplyr::arrange(geoid, match(age_grp, ord)) |>
        dplyr::group_by(geoid) |>
        dplyr::summarise(age_tbl = paste0(
          "<table style='font-size:11px;margin-top:2px'>",
          paste0("<tr><td style='padding-right:10px'>", age_grp,
                 "</td><td style='text-align:right'>", fmt_num(P, 4), "</td></tr>", collapse = ""),
          "</table>"), .groups = "drop")
    })

    otcm <- shiny::reactive({
      d <- sel()
      if ("otcm_nm" %in% names(d)) d$otcm_nm[1] else input$run
    })

    # ---- Metric choices -----------------------------------------------------
    shiny::observe({
      d <- sel(); noun <- case_noun(otcm()); is_b <- input$analysis == "burden"
      ch <- if (is_b) c(
        "rate_per_100k" = sprintf("Attributable %s %s", noun, per_100k(otcm())),
        "y_central"     = sprintf("Attributable %s", noun),
        "pct_of_cases"  = sprintf("%% of all %s (attributable fraction)", noun)
      ) else c(
        "rate_per_100k"     = sprintf("Change in attributable %s %s", noun, per_100k(otcm())),
        "y_central"         = sprintf("Change in attributable %s", noun),
        "pct_change_attrib" = sprintf("%% change in attributable %s", noun),
        "prob_decrease"     = "Probability of a decrease"
      )
      ch <- ch[names(ch) %in% names(d)]
      cur <- shiny::isolate(input$metric)
      shiny::updateRadioButtons(session, "metric", choices = stats::setNames(names(ch), ch),
                                selected = if (!is.null(cur) && cur %in% names(ch)) cur else names(ch)[1])
    })

    # ---- Map data -----------------------------------------------------------
    map_data <- shiny::reactive({
      d <- sel(); lvl <- level(); is_b <- input$analysis == "burden"
      shiny::req(input$metric %in% names(d))
      shp <- geo$get(lvl)
      min_pop <- if (is.na(input$min_pop)) 0 else input$min_pop
      noun <- case_noun(otcm())
      cols <- intersect(c("geoid", "P", "y_central_pt", "y_central", "y_lower", "y_upper",
                          "rate_per_100k", "rate_per_100k_low", "rate_per_100k_high",
                          "pct_of_cases", "pct_change_attrib", "prob_decrease", "prob_increase",
                          input$metric), names(d))
      d <- d[, unique(cols)]
      for (v in setdiff(c("P", "y_lower", "y_upper", "rate_per_100k_low", "rate_per_100k_high",
                          "prob_decrease"), names(d))) d[[v]] <- NA_real_

      # Blocks: only units with analysed residents are drawn (basemap elsewhere)
      m <- if (lvl == "block") dplyr::inner_join(shp, d, by = "geoid")
           else dplyr::left_join(shp, d, by = "geoid")
      ap <- age_pop()
      m$age_tbl <- if (is.null(ap)) "" else
        dplyr::coalesce(ap$age_tbl[match(m$geoid, ap$geoid)], "")
      fs <- if (is_b) fmt_num else fmt_signed
      m <- m |>
        dplyr::mutate(
          value = .data[[input$metric]],
          value = dplyr::if_else(!is.na(P) & P >= min_pop & is.finite(value), value, NA_real_),
          name  = dplyr::coalesce(place, "\u2014"),
          label = sprintf("<b>%s</b> %s<br>%s", name, geoid,
                          ifelse(is.na(value), "No analysed population",
                                 if (input$metric == "prob_decrease") sprintf("P(decrease) = %.2f", value)
                                 else fs(value))),
          popup = sprintf(paste0(
            "<b>%s</b> (%s)<br>Analysed residents: <b>%s</b>%s<br>",
            "<b>%s %s</b> (95%% UI %s to %s)<br>",
            "%s %s (95%% UI %s to %s)%s"),
            name, geoid, fmt_num(P, 4), age_tbl,
            fs(y_central), if (is_b) paste("attributable", noun) else paste("change in", noun),
            fs(y_lower), fs(y_upper),
            fs(rate_per_100k), per_100k(otcm()), fs(rate_per_100k_low), fs(rate_per_100k_high),
            if (is_b) "" else sprintf("<br>Probability of a decrease: %s",
                                      ifelse(is.na(prob_decrease), "\u2014", sprintf("%.2f", prob_decrease))))
        )
      list(sf = m, lvl = lvl, min_pop = min_pop)
    })

    scale <- shiny::reactive({
      md <- map_data(); is_b <- input$analysis == "burden"
      type <- if (input$metric == "prob_decrease") "probability"
              else if (is_b) "sequential" else "diverging"
      result_scale(md$sf$value, type = type, trans = input$trans, cap_q = input$cap_q,
                   label_fn = if (type == "diverging") fmt_signed else fmt_num)
    })

    metric_title <- shiny::reactive({
      noun <- case_noun(otcm()); is_b <- input$analysis == "burden"
      unit <- if (grepl("prevalence", otcm(), ignore.case = TRUE)) "per 100k" else "per 100k<br>person-years"
      switch(input$metric,
             rate_per_100k     = sprintf("%s<br>%s %s", if (is_b) "Attributable" else "Change in<br>attributable", noun, unit),
             y_central         = sprintf("%s<br>%s", if (is_b) "Attributable" else "Change in<br>attributable", noun),
             pct_of_cases      = sprintf("%% of all<br>%s", noun),
             pct_change_attrib = sprintf("%% change in<br>attributable<br>%s", noun),
             prob_decrease     = "Probability<br>of a decrease",
             input$metric)
    })

    output$map <- leaflet::renderLeaflet(base_map())

    last_lvl <- shiny::reactiveVal("")
    shiny::observe({
      md <- map_data(); sc <- scale()
      na_lab <- if (md$min_pop > 0) sprintf("Fewer than %s analysed residents", fmt_num(md$min_pop))
                else "No analysed population"
      fit <- shiny::isolate(last_lvl()) != md$lvl
      draw_choropleth(leaflet::leafletProxy("map", session), md$sf, sc, metric_title(),
                      level = md$lvl, fit = fit, na_label = na_lab)
      last_lvl(md$lvl)
    })

    # ---- Summary: study-area total (exact UIs from totals.csv) --------------
    output$summary <- shiny::renderUI({
      cm <- cmp_row(); is_b <- cm$analysis == "burden"; noun <- case_noun(otcm())
      t <- totals()
      if (!is.null(t)) t <- dplyr::filter(t, run_id == input$run, pollutant == input$pollutant)
      fs <- if (is_b) fmt_num else fmt_signed
      title <- sprintf("%s: %s %s from %s",
                       lbl(otcm(), labs()$outcome),
                       if (is_b) "attributable to" else "change attributable to",
                       lbl(input$pollutant, labs()$pollutant),
                       tolower(lbl(input$source, labs()$source)))
      sub <- if (is_b) sprintf("Scenario: %s (vs counterfactual)", lbl(cm$test, labs()$scenario))
             else sprintf("%s vs %s (test \u2212 reference)", lbl(cm$test, labs()$scenario),
                          lbl(cm$reference, labs()$scenario))
      tot_line <- if (!is.null(t) && nrow(t) > 0) {
        t <- t[1, ]
        c(sprintf("%s: %s %s (95%% UI %s to %s)", if (is_b) "Total" else "Change",
                  fs(t$y_central), noun, fs(t$y_lower), fs(t$y_upper)),
          if (!is_b && "pct_change_attrib" %in% names(t) && is.finite(t$pct_change_attrib))
            sprintf("%s%% of the %s attributable burden (95%% UI %s%% to %s%%)",
                    fmt_signed(t$pct_change_attrib), lbl(cm$reference, labs()$scenario),
                    fmt_signed(t$pct_change_attrib_lower), fmt_signed(t$pct_change_attrib_upper)),
          if (is_b && "pct_of_cases" %in% names(t))
            sprintf("%s%% of all %s", fmt_num(t$pct_of_cases), noun))
      } else "No totals.csv for this selection"
      sc <- scale()
      cap_line <- if (input$metric != "prob_decrease" && sc$n_capped > 0)
        sprintf("%d unit%s beyond the %s percentile of |value| (%s) drawn at the scale end",
                sc$n_capped, if (sc$n_capped == 1) "" else "s", ordinal(100 * sc$cap_q),
                (if (is_b) fmt_num else fmt_signed)(sc$cap[2]))
      dir_line <- if (!is_b) sprintf("Blue: fewer %s under %s; red: more", noun, lbl(cm$test, labs()$scenario))
      shiny::tags$small(
        shiny::tags$b(title), shiny::br(), sub, shiny::br(), shiny::br(),
        lapply(c(tot_line, dir_line, cap_line), function(x) shiny::tagList(x, shiny::br()))
      )
    })

    # ---- Table and download -------------------------------------------------
    output$table <- DT::renderDT({
      d <- sel()
      keep <- intersect(c("geoid", "P", "y_central_pt", "y_central", "y_lower", "y_upper",
                          "rate_per_100k", "rate_per_100k_low", "rate_per_100k_high",
                          "pct_of_cases", "pct_change_attrib", "prob_decrease"), names(d))
      d <- d[, keep]
      num <- vapply(d, is.numeric, logical(1))
      d[num] <- lapply(d[num], signif, 4)
      DT::datatable(dplyr::arrange(d, geoid), rownames = FALSE, filter = "top",
                    options = list(pageLength = 25, scrollX = TRUE))
    })

    output$download <- shiny::downloadHandler(
      filename = function() {
        cm <- cmp_row()
        paste0(gsub("[^A-Za-z0-9_-]+", "_",
                    paste(cm$folder, input$source, input$run, input$pollutant, level(), sep = "_")),
               ".csv")
      },
      content = function(file) readr::write_csv(sel(), file)
    )
  })
}
