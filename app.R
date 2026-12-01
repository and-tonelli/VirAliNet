library(shiny)
library(leaflet)
library(dplyr)        # instead of the whole tidyverse (faster startup)
library(ggplot2)
library(DT)
library(shinyWidgets)

# =============================================================================
# DATA: prepared ONCE per R process and shared by every user session.
# The first run builds a cache file; later starts just read it (much faster).
# Delete the cache file whenever DataForShinyVirAliNet.RData changes.
# =============================================================================
prep_file <- "data/VirAliNet_prepped.rds"

prep_link <- function(ld) {
  ld %>%
    mutate(
      label_html = paste0(
        "<b>Species:</b> <i>", Alien, "</i><br>",
        "<b>Pathway:</b> ", Pathway, "<br>",
        "<b>Number of new sharing events:</b> ", n
      ),
      label_list = lapply(label_html, htmltools::HTML)
    )
}

# One marker per distinct native centroid (the original drew one per alien row,
# i.e. many identical markers stacked on top of each other)
prep_native <- function(ld) {
  ld %>%
    distinct(Alien, LonN, LatN) %>%
    mutate(
      label_html = paste0("<b>Centroid of native range</b><br>",
                          "<b>Species:</b> <i>", Alien, "</i>"),
      label_list = lapply(label_html, htmltools::HTML)
    )
}

# Split big tables by species so lookups are instant instead of filtering
# millions of rows on every click
prep_explo <- function(le) {
  le <- le %>% select(Alien, Species1, LonA, LatA, mean_prob, vir_bin)
  split(le, le$Alien)
}

prep_shap <- function(ds) {
  ds <- ds %>% select(Species1, Species2, Var, Shap)
  split(ds, ds$Species2)
}

if (file.exists(prep_file)) {
  prepped <- readRDS(prep_file)
} else {
  load("data/DataForShinyVirAliNet.RData")
  prepped <- list(
    geo = nested_tab %>% distinct(Continent, Landmass),
    standard = list(
      link   = prep_link(link_data),
      native = prep_native(link_data),
      explo  = prep_explo(link_explo),
      shap   = prep_shap(data_and_S)
    ),
    even = list(
      link   = prep_link(link_data2),
      native = prep_native(link_data2),
      explo  = prep_explo(link_explo2),
      shap   = prep_shap(data_and_S2)
    )
  )
  saveRDS(prepped, prep_file, compress = FALSE)  # uncompressed = fast to read
  rm(list = setdiff(ls(), c("prepped", "prep_file", "prep_link",
                            "prep_native", "prep_explo", "prep_shap")))
  gc()
}

all_continents <- sort(unique(prepped$geo$Continent))
all_landmasses <- sort(unique(prepped$geo$Landmass))
all_species    <- sort(unique(prepped$standard$link$Alien))

var_labels <- c(
  "trait_sim_gow"         = "Trait similarity",
  "foraging_sim"          = "Foraging similarity",
  "phylo_sim"             = "Phylogenetic similarity",
  "Overlapping_Cells_log" = "Geographical overlap",
  "log_sum_cit"           = "Log(sum of citations)"
)

help_html <- "<div id='map-help-container'>
  <div id='help-collapsed' style='display: none; cursor: pointer; background: white; padding: 6px 10px; border-radius: 4px; box-shadow: 0 1px 4px rgba(0,0,0,0.2); font-weight: bold; font-size: 13px; color: #2a3a82;' onclick=\"document.getElementById('help-expanded').style.display='block'; this.style.display='none';\" title='Show help'>&#8505;</div>
  <div id='help-expanded' style='position: relative; font-size: 12px; color: #333; background: white; padding: 6px 20px 6px 10px; border-radius: 4px; box-shadow: 0 1px 4px rgba(0,0,0,0.2); line-height: 1.4;'>
    <span style='position: absolute; top: 2px; right: 5px; cursor: pointer; font-size: 16px; font-weight: bold; color: #888; line-height: 1;' onclick=\"document.getElementById('help-collapsed').style.display='block'; this.parentElement.style.display='none';\" title='Close'>&times;</span>
    Click the centroid of an established alien range (<strong style='color:#ab3232;'>red</strong> marker) to view sharing statistics.<br>
    Click the centroid of a native range (<strong style='color:#389667;'>green</strong> marker) to view details.
  </div>
</div>"

# =============================================================================
# UI
# =============================================================================
newui <- bslib::page_sidebar(
  theme = bslib::bs_theme(
    version = 5,
    bootswatch = "flatly",
    primary = "#2a3a82",
    success = "#7B8A8B",
    base_font = "Verdana"
  ),
  
  title = "VirAliNet: Alien-driven Viral Sharing",
  
  tags$head(
    tags$style(HTML("
      table.dataTable tbody tr.selected td,
      table.dataTable tbody tr.selected {
        background-color: #2a3a82 !important;
        color: white !important;
        box-shadow: inset 0 0 0 9999px #2a3a82 !important;
      }
      table.dataTable.hover tbody tr:hover td,
      table.dataTable.display tbody tr:hover td {
        background-color: #596aa8 !important;
        cursor: pointer !important;
      }
      :root {
        --dt-row-selected: 42, 61, 130 !important;
        --dt-row-selected-text: 255, 255, 255 !important;
      }
      .card-header {
        background-color: #7B8A8B !important;
        color: white !important;
      }
      .selectize-dropdown .active {
        background-color: #2a3a82 !important;
        color: white !important;
      }
      .bslib-sidebar-layout {
        --_sidebar-width: 500px;
      }
    "))
  ),
  
  sidebar = bslib::sidebar(
    collapsible = FALSE,
    width = "40%",
    open = "always",
    
    # Choices are filled directly here: no extra server round-trips at startup
    selectInput("continent_select", "Continent (Macroregion)",
                choices = c("All", all_continents), selected = "All"),
    selectInput("reg_select", "Region (Landmass)",
                choices = c("All", all_landmasses), selected = "All"),
    selectInput("sp_select", "Species",
                choices = c("All", all_species), selected = "All"),
    
    prettySwitch(
      inputId = "use_alt",
      label = "Use even research effort",
      value = FALSE,
      status = "success",
      fill = TRUE
    ),
    tags$small("Assumes even research effort (median) across species",
               style = "color: #6c757d;"),
    
    hr(),
    uiOutput("species_details_ui")
  ),
  
  bslib::card(
    bslib::card_header("Established alien ranges"),
    leafletOutput("map", height = "600px")
  ),
  
  bslib::card(
    bslib::card_header("Drivers of viral sharing"),
    plotOutput("shap_plot")
  )
)

# =============================================================================
# SERVER
# =============================================================================
server <- function(input, output, session) {
  
  # Active dataset (standard vs. even research effort)
  dat <- reactive({
    if (isTRUE(input$use_alt)) prepped$even else prepped$standard
  })
  
  selected_species  <- reactiveVal(NULL)
  selected_point_id <- reactiveVal(NULL)
  
  # --- CASCADING MENUS -------------------------------------------------------
  observeEvent(input$continent_select, {
    geo <- prepped$geo
    if (input$continent_select != "All") {
      geo <- geo[geo$Continent == input$continent_select, ]
    }
    updateSelectInput(session, "reg_select",
                      choices = c("All", sort(unique(geo$Landmass))),
                      selected = "All")
  }, ignoreInit = TRUE)
  
  observeEvent(list(input$continent_select, input$reg_select, input$use_alt), {
    df <- dat()$link
    if (input$continent_select != "All") df <- df[df$Continent == input$continent_select, ]
    if (input$reg_select != "All")       df <- df[df$Landmass  == input$reg_select, ]
    
    sps <- sort(unique(df$Alien))
    curr_sp <- isolate(input$sp_select)
    sel <- if (!is.null(curr_sp) && curr_sp %in% sps) curr_sp else "All"
    
    updateSelectInput(session, "sp_select", choices = c("All", sps), selected = sel)
  }, ignoreInit = TRUE)
  
  # --- FILTERED MAP DATA -----------------------------------------------------
  # Debounced so the cascade of menu updates triggers ONE redraw, not three
  filtered_data <- reactive({
    df <- dat()$link
    if (!is.null(input$continent_select) && input$continent_select != "All")
      df <- df[df$Continent == input$continent_select, ]
    if (!is.null(input$reg_select) && input$reg_select != "All")
      df <- df[df$Landmass == input$reg_select, ]
    if (!is.null(input$sp_select) && input$sp_select != "All")
      df <- df[df$Alien == input$sp_select, ]
    df
  }) %>% debounce(250)
  
  # --- MAP: base map is drawn ONCE, markers are updated via proxy ------------
  output$map <- renderLeaflet({
    leaflet(options = leafletOptions(preferCanvas = TRUE)) %>%  # canvas = fast with many markers
      addProviderTiles(providers$Esri.WorldGrayCanvas, group = "Light grey",
                       options = providerTileOptions(updateWhenIdle = TRUE)) %>%
      addProviderTiles(providers$OpenStreetMap, group = "OpenStreetMap",
                       options = providerTileOptions(updateWhenIdle = TRUE)) %>%
      addLayersControl(baseGroups = c("Light grey", "OpenStreetMap"),
                       position = "topright",
                       options = layersControlOptions(collapsed = TRUE)) %>%
      setView(lng = 0, lat = 20, zoom = 2) %>%
      addControl(html = help_html, position = "bottomleft")
  })
  
  observe({
    df <- filtered_data()
    proxy <- leafletProxy("map") %>% clearMarkers()
    if (nrow(df) == 0) return(invisible())
    
    nat <- semi_join(dat()$native, df, by = c("Alien", "LonN", "LatN"))
    
    proxy %>%
      # Native first, so the clickable alien markers sit on top
      addCircleMarkers(
        data = nat,
        lng = ~LonN, lat = ~LatN,
        color = "#389667", radius = 8, stroke = FALSE, fillOpacity = 0.6,
        group = "Native Range",
        label = ~label_list
      ) %>%
      addCircleMarkers(
        data = df,
        lng = ~LonA, lat = ~LatA,
        color = "#ab3232", radius = 8, stroke = FALSE, fillOpacity = 0.7,
        group = "Alien Range",
        layerId = ~row_id,
        label = ~label_list
      )
  })
  
  # --- INTERACTION -----------------------------------------------------------
  observeEvent(input$map_marker_click, {
    click <- input$map_marker_click
    req(click$id)
    
    link <- dat()$link
    species_name <- link$Alien[link$row_id == click$id]
    
    selected_point_id(click$id)
    if (length(species_name) > 0) {
      selected_species(species_name[1])
      updateSelectInput(session, "sp_select", selected = species_name[1])
    }
  })
  
  observeEvent(input$sp_select, {
    req(input$sp_select)
    if (input$sp_select != "All") {
      curr_pt <- isolate(selected_point_id())
      if (!is.null(curr_pt)) {
        link <- dat()$link
        if (!(curr_pt %in% link$row_id[link$Alien == input$sp_select])) {
          selected_point_id(NULL)
        }
      }
      selected_species(input$sp_select)
    } else {
      selected_species(NULL)
      selected_point_id(NULL)
    }
  })
  
  # Single shared source for the table AND the SHAP plot (computed once)
  current_view <- reactive({
    sp <- selected_species()
    req(sp)
    df_base <- dat()$explo[[sp]]
    req(!is.null(df_base))
    
    pt_id <- selected_point_id()
    out <- if (!is.null(pt_id)) {
      link <- dat()$link
      target <- link[link$row_id == pt_id, ]
      if (nrow(target) > 0) {
        df_base %>%
          filter(abs(LonA - target$LonA[1]) < 1e-4,
                 abs(LatA - target$LatA[1]) < 1e-4)
      } else {
        df_base
      }
    } else {
      df_base %>%
        group_by(Species1) %>%
        summarise(mean_prob = max(mean_prob, na.rm = TRUE),
                  vir_bin   = max(vir_bin,   na.rm = TRUE),
                  .groups = "drop")
    }
    
    out %>%
      select(Species1, mean_prob, vir_bin) %>%
      arrange(desc(mean_prob))
  })
  
  # --- SIDEBAR DETAILS -------------------------------------------------------
  output$species_details_ui <- renderUI({
    req(selected_species())
    tagList(
      h4("Predicted viral sharing for: ", em(selected_species()),
         style = "font-size: 16px; margin-bottom: 5px;"),
      p(strong("New viral sharing events in bold"),
        style = "font-size: 14px; margin-bottom: 2px;"),
      p("Select native species:", style = "font-size: 14px;"),
      DTOutput("sharing_table")
    )
  })
  
  output$sharing_table <- renderDT({
    df_display <- current_view() %>%
      mutate(showing   = ifelse(vir_bin == 0 & mean_prob >= 0.5, 1, 0),
             mean_prob = round(mean_prob, 2)) %>%
      select(Species1, mean_prob, showing)
    
    datatable(
      df_display,
      selection = "single",
      options = list(
        pageLength = 10,
        dom = "ftp",
        columnDefs = list(list(visible = FALSE, targets = 3))
      ),
      colnames = c("Native Species", "Sharing Prob", "showing")
    ) %>%
      formatStyle("showing", target = "row",
                  fontWeight = styleEqual(1, "bold"),
                  fontSize = "13px")
  })
  
  # --- SHAP PLOT -------------------------------------------------------------
  output$shap_plot <- renderPlot({
    sp <- selected_species()
    req(sp)
    s <- input$sharing_table_rows_selected
    req(s)
    
    partner_name <- current_view()$Species1[s]
    req(length(partner_name) == 1, !is.na(partner_name))
    
    shap_sp <- dat()$shap[[sp]]
    req(!is.null(shap_sp))
    plot_data <- shap_sp[shap_sp$Species1 == partner_name, ]
    req(nrow(plot_data) > 0)
    
    plot_data$Var_Pretty <- ifelse(plot_data$Var %in% names(var_labels),
                                   var_labels[plot_data$Var], plot_data$Var)
    
    ggplot(plot_data, aes(x = reorder(Var_Pretty, Shap), y = Shap, fill = Shap > 0)) +
      geom_col(width = 0.7) +
      coord_flip() +
      scale_fill_manual(values = c("TRUE" = "#ab3232", "FALSE" = "#3632ab"), guide = "none") +
      theme_minimal(base_size = 14) +
      labs(
        title = paste0("<b>Alien:</b> <i>", sp, "</i> &nbsp;&nbsp; <b>Native:</b> <i>",
                       partner_name, "</i>"),
        x = NULL,
        y = "Contribution to viral sharing"
      ) +
      theme(
        plot.title = ggtext::element_markdown(size = 16),
        axis.text.y = element_text(size = 12, face = "italic"),
        panel.grid.minor = element_blank()
      )
  }, res = 96)
}

shinyApp(newui, server)
