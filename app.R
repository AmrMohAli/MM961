library(shiny)
library(ggplot2)
library(dplyr)
library(nortest)

source("functions.R", local = TRUE)

# Note for WCAG 2.2 AA contrast with Nursery Teal (#2F7F7B) text:
# - Blush sidebar lightened from #E8A0B4 to #F9E6EC
# - Sunshine buttons lightened from #F2B705 to #F7CA44
# - Background lightened from #FFF2E0 to #FFF8EE

ui <- fluidPage(
  title = "Residue Explorer - ThinTin Toy Traders",
  
  tags$head(
    tags$link(
      rel = "stylesheet",
      href = "https://fonts.googleapis.com/css2?family=Nunito:wght@400;600;700&display=swap"
    ),
    tags$style(HTML("
      body {
        background-color: #FFF8EE;
        color: #2F7F7B;
        font-family: 'Nunito', sans-serif;
      }
      h1, h2, h3, h4, label {
        color: #2F7F7B;
        font-weight: 700;
      }
      .header-bar {
        background-color: #2F7F7B;
        color: #FFFFFF;
        padding: 16px 22px;
        margin-bottom: 18px;
        border-radius: 6px;
      }
      .header-bar h1 {
        color: #FFFFFF;
        margin: 0;
        font-size: 28px;
      }
      .sidebar-box {
        background-color: #F9E6EC;
        border: 2px solid #E8A0B4;
        border-radius: 6px;
        padding: 15px;
        color: #2F7F7B;
      }
      .panel-box {
        background-color: #FFF8EE;
        border: 1.5px solid #2F7F7B;
        border-radius: 6px;
        padding: 15px;
        margin-bottom: 16px;
      }
      .btn-sunshine, .btn-sunshine:hover, .btn-sunshine:focus {
        background-color: #F7CA44;
        color: #2F7F7B;
        border: 1.5px solid #2F7F7B;
        font-weight: 700;
      }
    "))
  ),
  
  div(class = "header-bar", h1("Residue Explorer")),
  
  sidebarLayout(
    sidebarPanel(
      class = "sidebar-box",
      fileInput("file", "Upload Residue CSV", accept = ".csv"),
      uiOutput("product_ui"),
      uiOutput("date_ui"),
      hr(),
      h4("Specification Limits"),
      numericInput("run_thresh", "Run Threshold (ug/part)", value = 70, min = 0, step = 1),
      numericInput("run_len", "Consecutive Run Length", value = 3, min = 1, step = 1),
      numericInput("single_thresh", "Single Result Threshold (ug/part)", value = 140, min = 0, step = 1),
      hr(),
      uiOutput("flagged_ui"),
      actionButton("remove_btn", "Remove Selected Points", class = "btn-sunshine"),
      br(), br(),
      actionButton("reset_btn", "Restore Removed Points", class = "btn-sunshine")
    ),
    
    mainPanel(
      div(
        class = "panel-box",
        h3("Summary Metrics"),
        fluidRow(
          column(6, strong("Zero-Residue Results (= 0): "), textOutput("zero_count", inline = TRUE)),
          column(6, strong("Anderson-Darling p-value (> 0): "), textOutput("ad_pval", inline = TRUE))
        ),
        br(),
        strong("Removed File Rows: "), textOutput("removed_text", inline = TRUE)
      ),
      
      div(
        class = "panel-box",
        h3("Residue Over Time (Production Days)"),
        plotOutput("ts_plot", click = "plot_click"),
        br(),
        downloadButton("dl_ts", "Download Time-Series (PNG)", class = "btn-sunshine"),
        hr(),
        h4("Clicked Point Details"),
        tableOutput("click_table")
      ),
      
      div(
        class = "panel-box",
        h3("Positive Residue Density (> 0 ug/part)"),
        plotOutput("dens_plot"),
        br(),
        downloadButton("dl_dens", "Download Density Plot (PNG)", class = "btn-sunshine")
      )
    )
  )
)

server <- function(input, output, session) {
  removed_rows <- reactiveVal(integer(0))
  
  # Read uploaded CSV and record original row numbers before filtering
  raw_data <- reactive({
    req(input$file)
    df <- read.csv(input$file$datapath, na.strings = c("", "NA"), check.names = FALSE)
    validate(need(ncol(df) >= 2, "Please upload a CSV with a date column and at least one product."))
    
    names(df)[1] <- "date"
    df$date <- as.Date(df$date)
    validate(need(!all(is.na(df$date)), "First column could not be read as dates."))
    
    df$file_row <- seq_len(nrow(df))
    df
  })
  
  # Product selector from remaining columns
  output$product_ui <- renderUI({
    df <- raw_data()
    products <- setdiff(names(df), c("date", "file_row"))
    selectInput("product", "Select Product", choices = products, selected = products[1])
  })
  
  # Date range selector based on uploaded file
  output$date_ui <- renderUI({
    df <- raw_data()
    valid_dates <- df$date[!is.na(df$date)]
    req(length(valid_dates) > 0)
    dateRangeInput(
      "date_range", "Select Date Range",
      start = min(valid_dates), end = max(valid_dates),
      min = min(valid_dates), max = max(valid_dates)
    )
  })
  
  # Reset removed points when file or product changes
  observeEvent(list(input$file, input$product), {
    removed_rows(integer(0))
  }, ignoreInit = TRUE)
  
  # Filter to production days for the chosen product and date range
  prod_data <- reactive({
    df <- raw_data()
    req(input$product, input$date_range)
    
    sub_df <- df %>%
      select(date, file_row, residue = all_of(input$product)) %>%
      mutate(residue = as.numeric(residue)) %>%
      filter(
        !is.na(date),
        date >= input$date_range[1],
        date <= input$date_range[2],
        !is.na(residue)
      ) %>%
      arrange(date, file_row)
    
    validate(need(nrow(sub_df) > 0, "No production data in this date range."))
    
    sub_df$flagged <- flag_points(
      values = sub_df$residue,
      run_threshold = input$run_thresh,
      run_length = input$run_len,
      single_threshold = input$single_thresh
    )
    sub_df$status <- ifelse(sub_df$flagged, "Flagged", "Within Spec")
    sub_df
  })
  
  # Checkboxes to remove flagged points
  output$flagged_ui <- renderUI({
    flagged_df <- prod_data() %>% filter(flagged)
    if (nrow(flagged_df) == 0) {
      return(helpText("No flagged points under current limits."))
    }
    choices <- setNames(
      flagged_df$file_row,
      paste0("Row ", flagged_df$file_row, " (", flagged_df$date, ": ", flagged_df$residue, " ug)")
    )
    checkboxGroupInput("selected_flags", "Flagged Points (Select to Remove)", choices = choices)
  })
  
  observeEvent(input$remove_btn, {
    req(input$selected_flags)
    removed_rows(unique(c(removed_rows(), as.integer(input$selected_flags))))
  })
  
  observeEvent(input$reset_btn, {
    removed_rows(integer(0))
  })
  
  # Active dataset after excluding user-removed rows
  active_data <- reactive({
    prod_data() %>% filter(!(file_row %in% removed_rows()))
  })
  
  output$removed_text <- renderText({
    active_removed <- intersect(removed_rows(), prod_data()$file_row)
    if (length(active_removed) == 0) "None" else paste(sort(active_removed), collapse = ", ")
  })
  
  output$zero_count <- renderText({
    sum(active_data()$residue == 0)
  })
  
  output$ad_pval <- renderText({
    pos_vals <- active_data()$residue[active_data()$residue > 0]
    if (length(pos_vals) < 8) {
      return("Need at least 8 positive values")
    }
    format.pval(ad_pvalue(pos_vals), digits = 4)
  })
  
  # Time-series plot (colour-blind safe palette + distinct shapes)
  ts_plot_obj <- reactive({
    df <- active_data()
    ggplot(df, aes(x = date, y = residue)) +
      geom_line(color = "#2F7F7B", linewidth = 0.8) +
      geom_point(aes(color = status, shape = status), size = 3.2) +
      scale_color_manual(values = c("Within Spec" = "#0072B2", "Flagged" = "#D55E00")) +
      scale_shape_manual(values = c("Within Spec" = 16, "Flagged" = 17)) +
      labs(
        title = paste("Product:", input$product, "|", input$date_range[1], "to", input$date_range[2]),
        x = "Production Date",
        y = "Residue (ug/part)",
        color = "Status",
        shape = "Status"
      ) +
      theme_minimal(base_family = "Nunito") +
      theme(
        plot.background = element_rect(fill = "#FFF8EE", color = NA),
        panel.background = element_rect(fill = "#FFF8EE", color = "#2F7F7B"),
        text = element_text(color = "#2F7F7B")
      )
  })
  
  output$ts_plot <- renderPlot({
    ts_plot_obj()
  })
  
  # Inspect clicked point
  output$click_table <- renderTable({
    req(input$plot_click)
    near_pt <- nearPoints(active_data(), input$plot_click, xvar = "date", yvar = "residue", maxpoints = 1)
    validate(need(nrow(near_pt) > 0, "Click directly on a point to view its date and row number."))
    
    data.frame(
      Date = as.character(near_pt$date),
      File_Row = near_pt$file_row,
      Residue_ug = near_pt$residue,
      Status = near_pt$status
    )
  })
  
  # Density plot of positive residue (> 0)
  dens_plot_obj <- reactive({
    pos_df <- active_data() %>% filter(residue > 0)
    validate(need(nrow(pos_df) >= 2, "Need at least 2 positive values (> 0) for a density plot."))
    
    ggplot(pos_df, aes(x = residue)) +
      geom_density(fill = "#2F7F7B", color = "#2F7F7B", alpha = 0.45, linewidth = 0.9) +
      labs(
        title = paste("Positive Residue Density -", input$product),
        x = "Positive Residue (ug/part)",
        y = "Density"
      ) +
      theme_minimal(base_family = "Nunito") +
      theme(
        plot.background = element_rect(fill = "#FFF8EE", color = NA),
        panel.background = element_rect(fill = "#FFF8EE", color = "#2F7F7B"),
        text = element_text(color = "#2F7F7B")
      )
  })
  
  output$dens_plot <- renderPlot({
    dens_plot_obj()
  })
  
  # PNG downloads
  output$dl_ts <- downloadHandler(
    filename = function() paste0("timeseries_", input$product, "_", Sys.Date(), ".png"),
    content = function(file) {
      ggsave(file, plot = ts_plot_obj(), width = 8, height = 4.5, dpi = 150, bg = "#FFF8EE")
    }
  )
  
  output$dl_dens <- downloadHandler(
    filename = function() paste0("density_", input$product, "_", Sys.Date(), ".png"),
    content = function(file) {
      ggsave(file, plot = dens_plot_obj(), width = 8, height = 4.5, dpi = 150, bg = "#FFF8EE")
    }
  )
}

shinyApp(ui = ui, server = server)