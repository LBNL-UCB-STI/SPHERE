# =============================================================================
# app/R/mod_baseline.R — "Health outcomes at baseline" tab
#
# Maps one stratum (outcome x source/geography/year x age x sex x race) of the
# combined baseline outcomes file, with its CI and quality flag in the popup.
# =============================================================================

baseline_ui <- function(id, outcomes) {
  ns <- shiny::NS(id)
  bslib::layout_sidebar(
    sidebar = bslib::sidebar(
      width = 320,
      shiny::selectInput(ns("outcome"), "Health outcome", choices = outcomes),
      shiny::selectInput(ns("dataset"), "Source \u00b7 geography \u00b7 year", choices = NULL),
      shiny::selectInput(ns("age"),  "Age group",      choices = NULL),
      shiny::selectInput(ns("sex"),  "Sex",            choices = NULL),
      shiny::selectInput(ns("race"), "Race/ethnicity", choices = NULL),
      shiny::radioButtons(ns("metric"), "Show",
                          choices = c("Rate" = "mx", "Lower 95% CI" = "mx_lower",
                                      "Upper 95% CI" = "mx_upper",
                                      "Relative CI width" = "ci_rel"),
                          selected = "mx"),
      shiny::radioButtons(ns("scale"), "Colour scale",
                          choices = c("Quintiles" = "quantile", "Continuous" = "continuous"),
                          inline = TRUE),
      shiny::hr(),
      shiny::uiOutput(ns("summary")),
      shiny::downloadButton(ns("download"), "Download selection (CSV)", class = "btn-sm")
    ),
    bslib::navset_card_tab(
      bslib::nav_panel("Map",   leaflet::leafletOutput(ns("map"), height = "72vh")),
      bslib::nav_panel("Table", DT::DTOutput(ns("table")))
    )
  )
}

baseline_server <- function(id, outcomes_df, geo) {
  shiny::moduleServer(id, function(input, output, session) {

    # Keep the current choice when it is still available
    update_keep <- function(inputId, choices, prefer = NULL) {
      cur <- shiny::isolate(input[[inputId]])
      sel <- if (!is.null(cur) && cur %in% choices) cur
             else if (!is.null(prefer) && any(prefer %in% choices)) prefer[prefer %in% choices][1]
             else choices[1]
      shiny::updateSelectInput(session, inputId, choices = choices, selected = sel)
    }

    by_outcome <- shiny::reactive({
      shiny::req(input$outcome)
      dplyr::filter(outcomes_df, otcm_nm == input$outcome)
    })
    shiny::observe({
      ds <- by_outcome() |>
        dplyr::distinct(dataset, geolevl) |>
        dplyr::mutate(o = match(geolevl, c("tract", "county", "state"))) |>
        dplyr::arrange(o, dataset)
      update_keep("dataset", ds$dataset)
    })

    # Age bands the HIA uses: bands lying entirely below the outcome's minimum
    # age (outcome_min_age in config.R, e.g. 15+ for adult-RR mortality) are
    # dropped. A band that straddles it (e.g. "10 to 19") is kept: the HIA
    # applies its rate to ages at or above the minimum only.
    min_age <- shiny::reactive(min_age_for(input$outcome))

    by_dataset <- shiny::reactive({
      shiny::req(input$dataset)
      d <- dplyr::filter(by_outcome(), dataset == input$dataset)
      hi <- age_band_hi(d$age_grp)
      d <- d[is.na(hi) | hi >= min_age(), ]
      shiny::req(nrow(d) > 0)
      d
    })
    shiny::observe({
      d <- by_dataset()
      update_keep("age",  sort_ages(d$age_grp))
      update_keep("sex",  intersect(sex_codes, unique(d$sex_grp)), prefer = "Both")
      update_keep("race", intersect(race_grps, unique(d$race_grp)), prefer = "Total")
    })

    sel <- shiny::reactive({
      shiny::req(input$age, input$sex, input$race)
      d <- dplyr::filter(by_dataset(), age_grp == input$age, sex_grp == input$sex,
                         race_grp == input$race)
      shiny::req(nrow(d) > 0)
      k <- unit_scale(d$mx_name[1])
      d |> dplyr::mutate(
        mx_disp = mx * k, lower_disp = mx_lower * k, upper_disp = mx_upper * k,
        ci_rel  = (mx_upper - mx_lower) / mx
      )
    })

    # Join to polygons; areas with no row are shown as "No estimate"
    map_data <- shiny::reactive({
      d   <- sel()
      lvl <- d$geolevl[1]
      unit <- d$unit[1]
      shp <- geo$get(lvl)
      shiny::validate(shiny::need(!is.null(shp), paste("No map layer for geolevl", lvl)))

      metric <- input$metric
      m <- dplyr::left_join(shp, d, by = "geoid") |>
        dplyr::mutate(
          value = switch(metric, mx = mx_disp, mx_lower = lower_disp,
                         mx_upper = upper_disp, ci_rel = ci_rel),
          name  = dplyr::coalesce(lctn_nm, place),
          label = sprintf("<b>%s</b><br>%s: %s", name,
                          if (metric == "ci_rel") "Relative CI width" else unit,
                          fmt_num(value)),
          popup = sprintf(
            "<b>%s</b> (%s)<br>%s<br><br><b>%s</b> %s<br>95%% CI: %s \u2013 %s<br>Quality: %s%s<br>Source: %s, %s",
            name, geoid, input$outcome, fmt_num(mx_disp), unit,
            fmt_num(lower_disp), fmt_num(upper_disp), q_flag_label(q_flag),
            if ("imputed_from" %in% names(d))
              ifelse(is.na(imputed_from) | imputed_from == "", "",
                     paste0(" (from ", imputed_from, ")")) else "",
            dplyr::coalesce(source, "\u2014"), dplyr::coalesce(year, "\u2014"))
        )
      list(sf = m, lvl = lvl, unit = unit)
    })

    output$map <- leaflet::renderLeaflet(base_map())

    last_lvl <- shiny::reactiveVal("")
    shiny::observe({
      md <- map_data()
      pal <- make_palette(md$sf$value,
                          scale = if (md$lvl == "state") "continuous" else input$scale)
      title <- if (input$metric == "ci_rel") "Relative CI width<br>(upper \u2212 lower) / rate"
               else gsub(" per ", "<br>per ", md$unit)
      fit <- shiny::isolate(last_lvl()) != md$lvl
      draw_choropleth(leaflet::leafletProxy("map", session), md$sf, pal, title,
                      level = md$lvl, fit = fit)
      last_lvl(md$lvl)
    })

    output$summary <- shiny::renderUI({
      d <- sel()
      v <- d$mx_disp
      n_area <- nrow(geo$get(d$geolevl[1]))
      shiny::tags$small(
        shiny::tags$b(d$unit[1]), shiny::br(),
        if (min_age() > 0) shiny::tagList(
          sprintf("Ages %d+ only, as in the HIA (outcome_min_age)", as.integer(min_age())),
          shiny::br()),
        sprintf("%d of %d areas have a rate", sum(!is.na(v)), n_area), shiny::br(),
        sprintf("Median %s (range %s \u2013 %s)", fmt_num(stats::median(v, na.rm = TRUE)),
                fmt_num(min(v, na.rm = TRUE)), fmt_num(max(v, na.rm = TRUE))), shiny::br(),
        sprintf("Imputed %d \u00b7 unstable %d \u00b7 no CI %d",
                sum(d$q_flag == 1L, na.rm = TRUE), sum(d$q_flag == 2L, na.rm = TRUE),
                sum(is.na(d$mx_lower) | is.na(d$mx_upper)))
      )
    })

    output$table <- DT::renderDT({
      d <- sel() |>
        dplyr::transmute(geoid, location = lctn_nm, rate = signif(mx_disp, 4),
                         lower = signif(lower_disp, 4), upper = signif(upper_disp, 4),
                         unit, quality = q_flag_label(q_flag), source, year) |>
        dplyr::arrange(geoid)
      DT::datatable(d, rownames = FALSE, filter = "top",
                    options = list(pageLength = 25, scrollX = TRUE))
    })

    output$download <- shiny::downloadHandler(
      filename = function() {
        paste0("baseline_", gsub("[^A-Za-z0-9]+", "_",
               paste(input$outcome, input$dataset, input$age, input$sex, input$race)), ".csv")
      },
      content = function(file) {
        readr::write_csv(dplyr::select(sel(), -dataset, -mx_disp, -lower_disp, -upper_disp), file)
      }
    )
  })
}
