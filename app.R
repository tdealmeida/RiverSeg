# Packages
library(shiny)
library(shinyBS)
library(changepoint)
library(hubr) # devtools::install_github("lvaudor/hubr")
library(dplyr)
library(RPostgres)
library(ecp)
library(cpm)
library(reticulate)
library(zoo)
library(Rbeast)
library(readr)
library(sf)
library(leaflet)
library(ggplot2)
library(EnvCpt)
library(kcpRS)
library(cumSeg)
library(trend)
library(bfast)


# ============================================================
# FUNCTION LOADING
# ============================================================
source("Function.R") # Load custom functions defined in a separate R script.


# ============================================================
# DATABASE CONNECTION
# ============================================================
con <- DBI::dbConnect(RPostgres::Postgres(), # Establish a connection to the PostgreSQL database.
                      host = Sys.getenv("DBMAPDO_HOST"),
                      port = Sys.getenv("DBMAPDO_PORT"),
                      dbname = Sys.getenv("DBMAPDO_NAME"),
                      user      = Sys.getenv("DBMAPDO_USER"),
                      password  = Sys.getenv("DBMAPDO_PASS"))


# Define the SQL query used to retrieve network metrics
query <- "SELECT * FROM network_metrics WHERE gid_region = 11" 

# Execute the SQL query and import the results as an sf object
Data <- sf::st_read(dsn = con, query = query) 

dbDisconnect(con) # Close the database connection once the data has been imported.


# ============================================================
# DATA PREPARATION
# ============================================================
Data <- arrange(Data,measure) # Sort the dataset according to the 'measure' variable.

varnum <- colnames(Data) # Retrieve all column names from the dataset.
# varnum=colnames(Data)[which(purrr::map_df(Data, class)=="numeric")]


# ============================================================
# USER INTERFACE (UI)
# ============================================================
# Define the overall structure and layout of the Shiny application.
ui <- fluidPage(
  titlePanel("Segmentation & Breakpoint Detection"),   # Display the application title
  
  sidebarLayout(   # Organize the interface into a sidebar and a main content area
    sidebarPanel(
      bsCollapse(     # Multiple panels can be expanded simultaneously.
        id = "collapseExample",
        multiple = TRUE,
        
        # Panel 1 : DATA IMPORT
        # Allow users to select the type of data to analyze:
        # - Example: use an existing dataset
        # - Simulations: generate synthetic data
        # - Data Import: upload a custom CSV file
        bsCollapsePanel(
          title = "Data",
          radioButtons("Data", "Data Type",
                       choices = c("Example" = "Exemple",
                                   "Simulations" = "Simulations",
                                   "Data Import" = "Import de données")),
          
          # Allow users to apply a logarithmic transformation
          checkboxInput("log", "Logarithmic transformation", FALSE), 
          
          # OPTION 1: EXAMPLE DATA
          conditionalPanel(
            condition = "input.Data == 'Exemple'",
            selectInput("riviere", "Select a river", # Allow users to select a river from the available
                        choices = sort(unique(Data$toponyme)), 
                        selected = "le Drac"),
            selectInput("metrique", "Select a variable", # Allow users to select the variable to analyze.
                        choices = varnum,
                        selected = "active_channel_width")
          ),
          
          # OPTION 2: SIMULATED DATA
          conditionalPanel(           
            condition = "input.Data == 'Simulations'", # selects the simulation option.
            numericInput("N", "N (series length)", value = 1000), # Define the length of the simulated series.
            numericInput("K", "K (number of segments)", value = 5), # Define the number of segments in the simulation.
            sliderInput("Ratio", "R ratio ('segmentability')", min = 0, max = 2, value = 0.5, step = 0.1), # Set the R ratio controlling the degree of segmentability in the simulated time series.
            radioButtons("heterosced", "Select a variance structure:", # Allow users to choose between homoscedastic and heteroscedastic simulated data
                         choices = c("Homoscedasticity" = 0,
                                     "Heteroscedasticity" = 1),
                         selected = 0),
            sliderInput("Delta", "Delta (inter-segment distance)", # Define Delta, representing the distance between consecutive segments.
                        min = 0, max = 0.05, value = 0, step = 0.01)
          ),
          
          # OPTION 3: CUSTOM DATA IMPORT
          conditionalPanel(
            condition = "input.Data == 'Import de données'",
            fileInput("file1", "Choose a CSV file",# chooses to upload their own dataset
                      accept = c("text/csv", "text/comma-separated-values,text/plain", ".csv")), # Allow users to upload a CSV file.
            checkboxInput("header", "Header", TRUE), # Specify whether the uploaded file contains column names in its first row.
            textInput("na.strings", "Missing value representation", value = NA), # Define the character used to identify missing values in the imported dataset.
            selectInput("sep", "Column separator", # Allow users to select the column separator.
                        choices = c(";", ",", ".", "\t"), selected = ","),
            selectInput("dec", "Decimal separator", # Allow users to select the decimal separator.
                        choices = c(".", ","), selected = "."),
            # selectInput("selectedCol", "Choisir une variable", choices = NULL),
            uiOutput("colonneUI")
          )
        ),
        
        # PANEL 2: SEGMENTATION PARAMETERS
        bsCollapsePanel(
          title = "Segmentation Parameters",
          selectInput("methode_segmentation", "Segmentation method",       # Select the segmentation algorithm to be used.
                      choices = c("Changepoint", "Hubert", "E.divisive", "E.agglo", 
                                  "CPM", "EnvCpt", "Rbeast", "Cumseg", "KcpRS", 
                                  "Pettitt", "Buishands U test", "Buishands Range test",
                                  "Bfast", "SNHT"),
                      selected = "Changepoint"),
          
          # OPTION : CHANGEPOINT PACKAGE
          conditionalPanel(
            condition = "input.methode_segmentation == 'Changepoint'",
            selectInput("methode", "Algorithm",# Select the algorithms
                        choices = c("PELT", "BinSeg", "AMOC", "CTM", "SegNeigh"), 
                        selected = "PELT"),
            radioButtons("type_changement", "Type of change", # Define the type of change to detect:
                         choices = c("mean", "var", "meanvar"), selected = "mean"),
            selectInput("penalty", "Penalty criterion",  # Select the penalty criterion used to determine the number of change points
                        choices = c("None", "SIC", "BIC", "MBIC", "AIC", 
                                    "Hannan-Quinn", "Asymptotic", "Manual", "CROPS"),
                        selected = "Manual")
          ),
          
          # CHANGEPOINT: SEGMENT NEIGHBOURHOOD PARAMETERS
          conditionalPanel(
            condition = "input.methode == 'SegNeigh'",
            numericInput("Q", "Q parameter", value = 1) # Specify the maximum number of segments considered by the Segment Neighbourhood algorithm.
          ),
          
          # CHANGEPOINT: MANUAL PENALTY PARAMETERS
          conditionalPanel(
            condition = "input.penalty == 'Manual'",
            # Allow users to choose between:
            # - Default penalty
            # - A penalty proportional to log(n)
            # - A custom numerical penalty
            selectInput("penalty_manual", "Select manual penalty:", 
                        choices = list(
                          "Default penalty" = "default",
                          "log(n) penalty" = "log (n)",
                          "Custom penalty" = "other"
                        )
            )
          ),
          
          # Display this slider when the log(n) penalty is selected.
          conditionalPanel(
            condition = "input.penalty_manual == 'log (n)'",  # Define the multiplicative coefficient applied to log(n).
            sliderInput("custom_penalty_log", "Custom log(n) penalty multiplier:", 
                        min = 1, max = 50, value = 5, step = 1)
          ),
          
          # Display this input when a custom numerical penalty is selected.
          conditionalPanel(
            condition = "input.penalty_manual == 'other'",  # Allow users to specify their own penalty value.
            numericInput("custom_penalty_other", "Custom penalty:", 
                         min = 0, value = 5, step = 1)
          ),
          
          # CHANGEPOINT: CROPS PENALTY PARAMETERS
          conditionalPanel(
            condition = "input.penalty == 'CROPS'",
            sliderInput("penalty_crops", "Valeur de pénalité (pen.value)", # Define the range of penalty values explored by CROPS.
                        min = 0, max = 10000, value = c(1, 1000)),
            numericInput("ncpts", "Optimal number of segments", value = NULL) # Optionally specify the optimal number of segments.
          ),
          
          # CHANGEPOINT: ASYMPTOTIC PENALTY PARAMETERS
          conditionalPanel(
            condition = "input.penalty == 'Asymptotic'",    # Define the asymptotic penalty value.
            sliderInput("penalty_asymptotic", "Penalty value (pen.value)", 
                        min = 0.01, max = 1, value = 0.05)
          ),
          
          # OPTION : HUBERT METHOD
          conditionalPanel(
            condition = "input.methode_segmentation == 'Hubert'",
            numericInput("alpha", "Alpha", value = 0.05)     # Define the significance threshold used by the method.
          ),
          
          # OPTION : E.DIVISIVE METHOD
          conditionalPanel(
            condition = "input.methode_segmentation == 'E.divisive'",
            numericInput("sig.lvl", "Significance level (sig.lvl)", value = 0.05),     # Define the significance level for detecting change points.
            numericInput("R", "Number of permutations (R)", value = 199),    # Specify the number of permutations used for statistical testing.
            numericInput("k", "Number of change points (k)", value = NULL),      # Optionally specify the expected number of change points.
            numericInput("min.size", "Minimum segment size (min.size)", value = 30), #Define the minimum number of observations allowed within each segment.
            numericInput("alpha", "Alpha", value = 1)     # Define the alpha parameter used by the method.
          ),
          
          # OPTION : E.AGGLO METHOD
          conditionalPanel(
            condition = "input.methode_segmentation == 'E.agglo'",
            numericInput("alpha_agglo", "Alpha", value = 1)     # Define the alpha parameter controlling the procedure.
          ),
          
          # OPTION : CPM METHOD
          conditionalPanel(
            condition = "input.methode_segmentation == 'CPM'",
            selectInput("cpmType", "Type de CPM (cpmType)",     # Select the statistical test used by the Change Point Model.
                        choices = c("Student", "Barlett", "GLR", "Exponential", 
                                    "GLRAdjusted", "FET", "Mann-Whitney", 
                                    "Mood", "Lepage", "Kolmogorov-Smirnov", 
                                    "Cramer-Von-Mises"), selected = "Student"),
            sliderInput("ARL0", "ARL0", min = 400, max = 50000, value = 3000, step = 100),     # Define the in-control Average Run Length (ARL0), which controls the false alarm rate of the procedure.
            sliderInput("startup", "Startup", min = 20, max = 1000, value = 20)     # Define the initial number of observations used before the monitoring procedure starts.
          ),
          
          # OPTION : KcpRS METHOD
          conditionalPanel(
            condition = "input.methode_segmentation == 'KcpRS'",
            numericInput("wsize", "Window size (wsize", value = 5),     # Define the size of the moving window.
            numericInput("nperm", "Number of permutations (nperm)", value = 199),     # Specify the number of permutations used for testing.
            numericInput("kmax_kcp", "Kmax", value = 30),     # Define the maximum number of change points considered.
            numericInput("alpha_kcp", "Alpha", value = 0.05)     # Define the significance level.
          ),
          
          # OPTION : PETTITT TEST
          conditionalPanel(
            condition = "input.methode_segmentation == 'Pettitt'",
            numericInput("alpha_pettitt", "Alpha", value = 0.05),     # Define the significance threshold.
            numericInput("min_seg_pettitt", "Minimum segment length", value = 5)     # Define the minimum segment length.
          ),
          
          # OPTION : BUISHAND U TEST
          conditionalPanel(
            condition = "input.methode_segmentation == 'Buishands U test'",
            numericInput("alpha_buishand_U", "Alpha", value = 0.05),     # Define the significance threshold.
            numericInput("min_seg_buishand_U", "Minimum segment length", value = 5)     # Define the minimum segment length.
          ),
          
          # OPTION : BUISHAND RANGE TEST
          conditionalPanel(
            condition = "input.methode_segmentation == 'Buishands Range test'",
            numericInput("alpha_buishand_range", "Alpha", value = 0.05), # Define the significance threshold.
            numericInput("min_seg_buishand_range", "Minimum segment length", value = 5)# Define the minimum segment length.
          ),
          
          # OPTION : STANDARD NORMAL HOMOGENEITY TEST (SNHT)
          conditionalPanel(
            condition = "input.methode_segmentation == 'SNHT'",
            numericInput("alpha_snht", "Alpha", value = 0.05), # Define the significance threshold.
            numericInput("min_seg_snht", "Minimum segment length", value = 5)# Define the minimum segment length.
          ),
          
          # OPTION : BFAST METHOD
          conditionalPanel(
            condition = "input.methode_segmentation == 'Bfast'",
            numericInput("h_bfast", "Valeur de h", value = 0.05)     # Define the h parameter controlling the minimum segment size relative to the time series length.
          )
        )
      ),
      
      # # ADDITIONAL DISPLAY OPTIONS
      # conditionalPanel(
      #   condition = "input.Data == 'Exemple'", 
      #   checkboxInput("show_geology", "Display geological map", FALSE),   # Allow users to display the geological map.
      #   checkboxInput("show_satellite", "Display aerial photograph", FALSE)   # Allow users to display the aerial photograph.
      # ),
      
      # Basemap selection
      radioButtons(
        inputId = "base_map",
        label = "Basemap",
        choices = c(
          # "CartoDB Positron" = "positron",
          "OpenStreetMap" = "osm",
          "Satellite imagery" = "satellite"
        ),
        selected = "osm",
        inline = FALSE
      ),
      
      # Additional map layers
      checkboxInput(
        inputId = "show_geology",
        label = "Display geological map (BRGM)",
        value = FALSE
      ),
      
      # SEGMENTATION ACTIVATION
      hr(),# Add a horizontal separator to distinguish the display
      checkboxInput("segment_button", HTML("<b>Enable segmentation</b>"), FALSE
                    ) # Allow users to activate or deactivate the segmentation process.
      
    ), # End of sidebarPanel
    
    # ============================================================
    # MAIN PANEL: RESULTS AND INFORMATION
    # ============================================================    
    mainPanel(
      tabsetPanel(    # Organize the main content into separate tabs.
        
        # TAB 1: SEGMENTATION RESULTS
        tabPanel("Segmentation", 
                 plotOutput("plot"),
                 
                 # SIMULATION RESULTS
                 conditionalPanel(
                   condition = "input.Data == 'Simulations'",
                   uiOutput("tableaux")         # Dynamically generate tables containing simulation results.
                 ),
                 
                 # IMPORTED DATA PREVIEW
                 conditionalPanel(
                   condition = "input.Data == 'Import de données'",
                   tableOutput("dataPreview")         # Display the uploaded dataset in a table format.
                 ),
                 
                 # GEOGRAPHICAL VISUALIZATION
                 conditionalPanel(
                   condition = "input.Data == 'Exemple'",
                   leafletOutput("map")         # Render the interactive Leaflet map.
                 )),
        
        # TAB 2: INFORMATION AND USER GUIDE
        tabPanel("Information",
                 h1("Information / User Guide"
                    ), # Display the information and help section title.
                 p(
                   "You will find a user guide and additional information at the following link:"  #Provide a short description of the available documentation.
                   ),
                 a("https://tdealmeida.github.io/RiverSeg/", # Provide an external link to the RiverSeg documentation.
                   href = "https://tdealmeida.github.io/RiverSeg/",
                   target = "_blank"
                   )
        )
      )
    )
    
  ) # End of sidebarLayout
) # End of fluidPage



# ============================================================
# SHINY SERVER
# ============================================================
server <- function(input, output,session) { # The server manages user inputs, reactive data processing,
  
  # 1. REAL DATA: DATA SELECTION AND PREPROCESSING
  real_data = reactive({    # Retrieve and preprocess the selected river dataset. The selected river changes.
    
    data <- Data[Data$toponyme == input$riviere, ]     # Filter the dataset according to the selected river.
    while (anyNA(data[1,])) {          # Remove leading rows containing missing values.
      data <- data[-1,]
    }
    
    while (anyNA(data[nrow(data),])) {     # Remove trailing rows containing missing values.
      data <- data[-nrow(data),]
    }
    
    data <- data[rowSums(!is.na(data)) >= 2, ]          # Remove rows containing fewer than two non-missing values.
    data <- data %>% mutate_if(is.numeric, na.approx)          # Apply linear interpolation to numeric variables
  })
  
  # 2. SIMULATED DATA: GENERATION OF SYNTHETIC SERIES
  simulate_data = reactive({    # Generate synthetic series based on user-defined parameters.
    
    # Define the simulation function
    # Generate a piecewise series with K segments.
    #
    # Parameters:
    # N          : Total length of the series.
    # K          : Number of segments.
    # ratio      : Controls the variability within segments.
    # theta      : Controls the distribution of segment means.
    # delta      : Minimum relative distance between segments.
    # heterosced : Selects homoscedastic or heteroscedastic data.
    simulate <- function(N, K, ratio,theta=3,delta,heterosced) { 
      
      margin = ceiling(N * delta)       # Calculate the minimum gap between consecutive segments.
      if (K - 1 > (N - margin - 1)) {       # Check whether the requested number of segments is compatible with the minimum spacing constraint.
        k = seq_len(N - margin - 1)         # If the requested configuration is not feasible, generate a breakpoint at each possible observation.
      } else { 
        k = numeric(K - 1)  # Initialize the vector containing the breakpoints.
        while (TRUE) {         # Randomly generate breakpoints while ensuring  that the minimum distance between them is respected.
          k <- sort(sample(setdiff(seq_len(N - margin), (N - margin):N), K - 1, replace = FALSE))           # Randomly sample breakpoint positions and sort them.
          if (all(diff(k) >= margin+1)) break           # Accept the configuration only if all consecutive breakpoints satisfy the minimum spacing constraint.
        }
      }
      
      # Define segment characteristics
      tib_seg <- tibble::tibble(       # Create a table describing the statistical properties of each segment.
        segment = 1:K,         # Assign a unique identifier to each segment.

        mu = rnorm(K, 0, theta),          # Generate the mean of each segment from a normal distribution with standard deviation theta.
        sigma = ratio * theta * (1 - heterosced) + ratio * abs(mu) / sqrt(2/pi) * heterosced) # Define the standard deviation of each segment.
      
      
      # Assign observations to segments
      series <- rep(0, N)       # Initialize a vector of zeros representing the series.
      series[k] <- 1             # Mark the breakpoint positions.
      series <- cumsum(series) + 1       # Compute the segment number associated with each observation.
      
      
      # Generate the complete synthetic series
      tib <- tibble::tibble(       # Create a dataset containing all observations and their corresponding segment characteristics.
        segment = series,         # Assign each observation to its corresponding segment.
        l = 1:N         # Assign a sequential index to each observation.
      ) %>% 
        left_join(tib_seg, by = "segment") %>%          # Merge segment characteristics with the observations.
        mutate(
          x = mu + rnorm(N, 0, sd = sigma),           # Generate observations by adding Gaussian noise to the mean of the corresponding segment.
          template = mu + rnorm(N,0,0) # Generate the theoretical template without noise.
        )
      
      # Introduce gaps between consecutive segments
      if (delta > 0) {       # If delta is greater than zero, introduce missing values between segments to simulate discontinuities.
        
        last_segment <- tib$segment[1]         # Initialize the identifier of the previous segment.
        for (i in 2:nrow(tib)) { # Iterate through the observations to identify transitions between consecutive segments.
          if (!is.na(tib$segment[i]) && tib$segment[i] != last_segment  
              && tib$segment[i] != 1 && !is.na(last_segment)) {  # Check whether the current observation belongsto a different segment from the previous one.
            if (delta > 0) { # Calculate the last observation of the gap.
              end_row <- min(i + delta * N - 1, nrow(tib))  # Calculate the last observation of the gap.
              tib[i:end_row, ] <- NA  # Replace observations within the gap with missing values.
            }
          }
          last_segment <- tib$segment[i] # Update the identifier of the previous segment.
        }
        na_indices <- which(is.na(tib$x)) # Identify the positions of missing observations in the simulated series.
        tib$x <- na.approx(tib$x)         # Apply linear interpolation to fill in the missing values.
        tib$x[na_indices] <- tib$x[na_indices] +  # Add random noise to the interpolated observations to maintain variability within the simulated gaps.
          rnorm(length(na_indices), 0, mean(tib_seg$sigma))
        k <- k + (delta * N / 2)         # Adjust breakpoint positions to account for the gaps introduced between consecutive segments.
      }
      
      return(list(data=tib,breakpoints=k))       # Return both the simulated dataset and the referencebreakpoint positions.
    }
    
    # Run the simulation using Shiny input parameters
    result <- simulate(N = input$N, K = input$K, ratio = input$Ratio,
                       delta = input$Delta, heterosced =  as.numeric(input$heterosced))     # Execute the simulation function using the values
  })
  
  # 3. PERSONAL DATA: USER-DEFINED DATA IMPORT
  personal_data = reactive({    # Import a dataset uploaded by the user through the interface.

    req(input$file1)     # Wait until a file has been uploaded.
    read.csv(input$file1$datapath,     # Read the uploaded CSV file using the import parameters
             header = input$header,
             sep = input$sep,
             dec = input$dec,
             na.strings = input$na.strings)
  })
  
  # 4. DYNAMIC USER INTERFACE: VARIABLE SELECTION
  output$colonneUI <- renderUI({
    req(personal_data())      # Wait until the dataset has been successfully imported.
    colnames_data <- colnames(personal_data())      # Retrieve the names of all available columns.
    selectInput("selectedCol", "Choose a variable", choices = colnames_data)     # Generate a selection menu allowing users to choose
  })
  
  # 5. DATA PREVIEW: DISPLAY IMPORTED DATA
  output$dataPreview <- renderTable({
    req(personal_data())      # Wait until the dataset has been imported.
    head(personal_data())     # Display the first six rows of the imported dataset.
  })
  
  # 6. DATA EXTRACTION: PREPARE VARIABLES FOR SEGMENTATION
  # The output is stored as a list containing:
  # - values      : Observations to be segmented.
  # - breakpoints : Reference breakpoint positions, if available.
  # - measure     : Measurement positions along the x-axis.
  # - geom        : Spatial geometry used for geographical mapping.
  get_values = reactive({    # Retrieve the series, measurement index, reference
    
    # CASE 1: PREDEFINED REAL DATA
    if (input$Data == "Exemple") {  
      data <- real_data()       # Retrieve the preprocessed dataset for the selected river.
      values <- data[[input$metrique]]        # Extract the selected metric from the dataset.
      measure <- data$measure/1000       # Retrieve measurement positions along the x-axis. Distances are converted from metres to kilometres.
      geom <- data$geom       # Retrieve the spatial geometry associated with the river.
      breakpoints <- NULL       # No reference breakpoints are available for real data.
    }
    
    # CASE 2: SIMULATED DATA
    else if (input$Data == "Simulations"){
      result <- simulate_data()       # Retrieve the simulated dataset and reference breakpoints.
      serie_simulee <- result$data       # Extract the simulated series.
      values <- serie_simulee$x       # Retrieve the simulated observations.
      breakpoints <- result$breakpoints       # Retrieve the known reference breakpoints.
      measure <- seq(1, input$N)       # Generate the observation index for the x-axis.
      geom <- Data[Data$toponyme == "l'Isère", ]        # Retrieve a reference geometry from the original dataset. This geometry is required by the existing application code.
      geom <- geom$geom        # Extract the spatial geometry. This geometry is required by the existing application code.
    }
    
    # CASE 3: USER-IMPORTED DATA
    else if (input$Data == "Import de données"){
      # observe({
      #   req(personal_data())
      #   updateSelectInput(session, "selectedCol", 
      #                     choices = colnames(personal_data()))
      # })
      # 
      # selected_col <- reactiveVal(NULL)      # Valeur réactive pour stocker la colonne sélectionnée
      # 
      # observe({
      #   selected_col(input$selectedCol)
      # })
      # 
      # req(selected_col())
      # data <- personal_data()
      # values <- data[[input$selectedCol]]
      req(input$selectedCol)        # Wait until the user has selected a variable
      data <- personal_data()        # Retrieve the imported dataset.
      values <- data[[input$selectedCol]]        # Extract the selected column for analysis.
      values <- na.omit(values)        # Remove missing observations from the selected variable.
      measure <- 1:length(values)       # Generate a sequential observation index for the x-axis.
      breakpoints <- NULL       # No reference breakpoints are available for user-imported data.
      geom <- Data[Data$toponyme == "l'Isère", ]       # Retrieve a reference geometry from the original dataset. This geometry is required by the existing application code.
      geom <- geom$geom       # Extract the spatial geometry. This geometry is required by the existing application code.
    }
    
    # OPTIONAL LOGARITHMIC TRANSFORMATION
    if (input$log) {
      values <- log(values+1)        # Apply a logarithmic transformation if requested by the user.
    }
    
    # Return all information required by the segmentation
    return(list(values = values, 
                breakpoints = breakpoints, 
                measure = measure, 
                geom = geom))
    
  })
  
  
  # 7. PENALTY SELECTION
  get_penalty = reactive({ # Determine the penalty value used by the segmentation algorithms.
    
    values <- get_values()$values   # Retrieve the time series to be analyzed.
    
    pen <- NULL   # Initialize the penalty value.
    
    # MANUAL PENALTY
    if (input$penalty == "Manual") {    # Calculate the penalty according to the selected manual option.
      if (input$penalty_manual == "default") {     # Default penalty: variance multiplied by log(n).
        pen <- var(values) * log(length(values))
      }
      else if (input$penalty_manual == "log (n)") {     # Logarithmic penalty with a user-defined multiplier.
        pen <- log(length(values)) * input$custom_penalty_log
      }
      else if (input$penalty_manual == "other") {     # Use a custom numerical penalty specified by the user.
        pen <- input$custom_penalty_other
      }

      # ASYMPTOTIC PENALTY
    } else if (input$penalty == "Asymptotic") {    # Retrieve the asymptotic penalty value selected by the user.
      pen <- input$penalty_asymptotic
      
      # CROPS PENALTY
    } else if (input$penalty == "CROPS") {    # Retrieve the penalty range specified by the user.
      pen <- c(input$penalty_crops)
    }
    
    # VALIDATE PENALTY
    if (is.null(pen)) {   # Stop execution if no valid penalty has been defined.
      stop("The penalty has not been correctly defined.")
    }
    
    return(pen)   # Return the selected penalty value.
    
  })
  
  # SEGMENTATION METHODS
  # The reactive expression returns:
  # - seg        : Complete segmentation model or result.
  # - cpt_points : Estimated change-point locations.
  get_segments=reactive({   # Perform change-point detection using the selected statistical method and its corresponding parameters.
    
    values <- get_values()$values   # Retrieve the time series to be analyzed.
    
    # CHANGEPOINT PACKAGE
    if (input$methode_segmentation == "Changepoint"){   # Apply the Changepoint package according to the selected
      if (input$type_changement == "mean") {     # Detect changes in the mean.
        seg <- cpt.mean(values, method = input$methode, 
                        penalty = input$penalty,
                        Q=150, 
                        pen.value = get_penalty())
      }
      else if (input$type_changement == "var") {     # Detect changes in the variance.
        seg <- cpt.var(values, 
                       method = input$methode, 
                       penalty = input$penalty,
                       Q=150, 
                       pen.value = get_penalty(),
                       minseglen = 4)
      }
      else if (input$type_changement == "meanvar") {     # Detect simultaneous changes in the mean and variance.
        seg <- cpt.meanvar(values,
                           method = input$methode, 
                           penalty = input$penalty, 
                           Q=150, 
                           pen.value = get_penalty(),
                           minseglen = 4)
      }
      
      seg <- seg     # Extract the estimated change-point locations.
      cpt_points <- seg@cpts
      cpt_points <- cpt_points[-length(cpt_points)]
    }
    
    # HUBERT SEGMENTATION
    else if (input$methode_segmentation == "Hubert"){     # Apply the Hubert segmentation method.
      seg = Hubert_segmentation(values,
                                alpha = input$alpha)     # Perform segmentation using the selected significance level.
      cpt_points <- seg$locations     # Extract the estimated segment boundaries.
      cpt_points <- cpt_points[-length(cpt_points)]
      cpt_points <- cpt_points[-1]
    }
    
    # E.DIVISIVE METHOD
    else if (input$methode_segmentation == "E.divisive"){   # Apply the E.divisive method for detecting changes
      seg = e.divisive(matrix(values), sig.lvl = 0.05 , 
                       R = input$R, 
                       k = NULL, 
                       min.size = input$min.size, 
                       alpha = input$alpha)
      cpt_points <- seg$estimates     # Extract the estimated change-point locations.
      cpt_points <- cpt_points[-length(cpt_points)]
      cpt_points <- cpt_points[-1]
    }
    
    # CPM: CHANGE POINT MODEL
    else if (input$methode_segmentation == "CPM"){  
      seg = processStream(values,
                          cpmType = input$cpmType,
                          ARL0 = input$ARL0, 
                          startup = input$startup)
      cpt_points <- seg$changePoints
    } 
    
    # RBEAST METHOD
    else if (input$methode_segmentation == "Rbeast"){
      seg = beast(values,
                  season = "none",
                  tcp.minmax = c(0, 150))
      ncp_mode <- seg$trend$ncp_mode
      cp <- seg$trend$cp
      cpt_points <- cp[1:ncp_mode]
      cpt_points <- sort(cpt_points)
    }
    
    # CUMSEG METHOD
    else if (input$methode_segmentation == "Cumseg"){
      seg <- jumpoints(values, output = "2")
      cpt_points <- seg$psi
    }
    
    # E.AGGLO METHOD
    else if (input$methode_segmentation == "E.agglo"){
      seg <- e.agglo(matrix(values),
                     alpha = input$alpha_agglo, 
                     penalty = function(cps){0} )
      cpt_points <- seg$estimates
      cpt_points <- cpt_points[-length(cpt_points)]
      cpt_points <- cpt_points[-1]
    }
    
    # ENVCPT METHOD
    else if (input$methode_segmentation == "EnvCpt"){
      seg <- envcpt(values,
                    minseglen = 4)
      cpt_points <- seg[["trendcpt"]]@cpts
      cpt_points <- cpt_points[-length(cpt_points)]
    }
    
    # KcpRS METHOD
    else if (input$methode_segmentation == "KcpRS"){
      seg <- kcpRS(values, 
                   RS_fun = runMean, 
                   RS_name = "mean", 
                   wsize = input$wsize, 
                   nperm = input$nperm, 
                   Kmax = 30, 
                   alpha = 0.05 )
      cpt_points <- seg$changePoints
    }
    
    # PETTITT TEST
    else if (input$methode_segmentation == "Pettitt"){
      seg <- pettitt_test(values,index_offset = 0, 
                          input$alpha_pettitt, 
                          input$min_seg_pettitt)
      cpt_points <- sort(unique(seg$change_points))
    }
    
    # BUISHAND U TEST
    else if (input$methode_segmentation == "Buishands U test"){
      seg <- buishand_U_test(values,index_offset = 0, 
                             input$alpha_buishand_U, 
                             input$min_seg_buishand_U )
      cpt_points <- sort(unique(seg$change_points))
    }
    
    # BUISHAND RANGE TEST
    else if (input$methode_segmentation == "Buishands Range test"){
      seg <- buishand_range_test(values,index_offset = 0, 
                                 input$alpha_buishand_range, 
                                 input$min_seg_buishand_range )
      cpt_points <- sort(unique(seg$change_points))
    }
    
    # STANDARD NORMAL HOMOGENEITY TEST (SNHT)
    else if (input$methode_segmentation == "SNHT"){
      seg <- snht_test(values,index_offset = 0, input$alpha_snht, input$min_seg_snht )
      cpt_points <- sort(unique(seg$change_points))
    }
    
    # BFAST METHOD
    else if (input$methode_segmentation == "Bfast"){
      ts_values <- ts(values)
      seg <- bfast(ts_values, input$h_bfast , season = "none")
      cpt_points <- seg$output[[1]]$bp.Vt$breakpoints
    }

    
    return(list(seg = seg, cpt_points = cpt_points))   # Return the complete segmentation result and the estimated
  })
  
  
  # DYNAMIC GENERATION OF THE SEGMENTATION CODE
  code <- reactive({ # Generate the R code corresponding to the selected segmentation ethod and its parameters.
    
    # Retrieve selected parameters
    methode <- input$methode
    pen <- input$penalty
    penalty_value <- get_penalty()
    alpha_hubert <- input$alpha
    alpha_agglo <- input$alpha_agglo
    alpha_pettitt <- input$alpha_pettitt
    R_value <- input$R
    min_size <- input$min.size
    wsize <- input$wsize
    nperm <- input$nperm
    cpmType <- input$cpmType
    ARL0 <- input$ARL0
    startup <- input$startup
    h_bfast <- input$h_bfast
    
    # Generate code for the selected segmentation method
    if (input$methode_segmentation == "Changepoint"){  
      if (input$type_changement == "mean") {
        paste0( 
          "    cpt.mean(values,\n",
          "      method = \"", input$methode, "\",\n",  # Utilisation de guillemets doubles
          "      penalty = \"", input$penalty, "\",\n",     # Utilisation de guillemets doubles
          "      Q = 50,\n",
          "      pen.value = ", get_penalty(), ",\n",
          "      minseglen = 4)\n")
        
      } else if (input$type_changement == "var") {
        paste0( 
          "    cpt.var(values,\n",
          "      method = \"", input$methode, "\",\n",  # Utilisation de guillemets doubles
          "      penalty = \"", input$penalty, "\",\n",     # Utilisation de guillemets doubles
          "      Q = 50,\n",
          "      pen.value = ", get_penalty(), ",\n",
          "      minseglen = 4)\n")
        
      } else if (input$type_changement == "meanvar") {
        paste0( 
          "    cpt.meanvar(values,\n",
          "      method = \"", input$methode, "\",\n",  # Utilisation de guillemets doubles
          "      penalty = \"", input$penalty, "\",\n",     # Utilisation de guillemets doubles
          "      Q = 50,\n",
          "      pen.value = ", get_penalty(), ",\n",
          "      minseglen = 4)\n")
      }
      
    } else if (input$methode_segmentation == "Hubert"){  
      paste0(
        "    Hubert_segmentation(values,\n",
        "    alpha = ", input$alpha, ")\n")
      
    } else if (methode == "E.divisive") {  
      paste0(
        "    e.divisive(matrix(values),\n",
        "      sig.lvl = 0.05,\n",
        "      R = ", input$R, ",\n",
        "      k = NULL,\n",
        "      min.size = ", input$min.size, ",\n",
        "      alpha = ", input$alpha, ")\n")
      
    } else if (methode == "CPM") {  
      paste0(
        "    processStream(values,\n",
        "      cpmType = \"",input$cpmType, "\",\n",
        "      ARL0 = ", input$ARL0, ",\n",
        "      startup = \"", input$startup, "\")\n")
      
    } else if (methode == "Rbeast") {  
      paste0(
        "    beast(values,\n",
        "      season = \"none\")\n")
      
    } else if (methode == "Cumseg") {  
      paste0(
        "    jumpoints(values,\n",
        "      output = \"2\")\n")
      
    } else if (methode == "E.agglo") {  
      paste0(
        "    e.agglo(matrix(values),\n",
        "      alpha = ", input$alpha_agglo, ",\n",
        "      penalty = function(cps) {0})\n")
      
    } else if (methode == "EnvCpt") {  
      paste0(
        "    envcpt(values,\n",
        "      minseglen = 4)\n")
      
    } else if (methode == "KcpRS") {  
      paste0(
        "    kcpRS(values,\n",
        "      RS_fun = runMean,\n",
        "      RS_name = \"mean\",\n",
        "      wsize = ", wsize, ",\n",
        "      nperm = ", nperm, ",\n",
        "      Kmax = 30,\n",
        "      alpha = 0.05)\n")
      
    } else if (methode == "Pettitt") {  
      paste0(
        "    pettitt_test(values,\n",
        "      index_offset = 0,\n",
        "      alpha = ", input$alpha_pettitt, ",\n",
        "      min_seg_pettitt = ", input$min_seg_pettitt, ")\n")
      
    } else if (methode == "Buishands U test") {  
      paste0(
        "    buishand_U_test(values,\n",
        "      index_offset = 0,\n",
        "      alpha = ", input$alpha_buishand_U, ",\n",
        "      min_seg_buishand_U = ", input$min_seg_buishand_U, ")\n")
      
    } else if (methode == "Buishands Range test") {  
      paste0(
        "    buishand_range_test(values,\n",
        "      index_offset = 0,\n",
        "      alpha = ", input$alpha_buishand_range, ",\n",
        "      min_seg_buishand_range = ", input$min_seg_buishand_range, ")\n")
      
    } else if (methode == "SNHT") {  
      paste0(
        "    snht_test(values,\n",
        "      index_offset = 0,\n",
        "      alpha = ", input$alpha_snht, ",\n",
        "      min_seg_snht = ", input$min_seg_snht, ")\n")
      
    } else if (methode == "Bfast") {  
      paste0(
        "    bfast(ts(values),\n",
        "      h = ", input$h_bfast, ",\n",
        "      season = \"none\")\n")
    }
  })
  
  
  
  # DISPLAY AND COPY THE GENERATED CODE
  output$code_display <- renderText({ # Render the generated code dynamically in the user interface.
    code()   # Retrieve the code corresponding to the current selections.
  }) 
  
  # Copy the generated code
  observeEvent(input$copy_button, { # Listen for clicks on the copy button.
    showNotification("Code copied to clipboard!", type = "message")   # Display a notification confirming the copy action.
    session$sendCustomMessage("copyText", code())
  })
  
  
  
  # SEGMENTATION OBJECTIVE FUNCTION ANALYSIS
  get_objectives=reactive({  # Evaluate the relationship between the penalty value and the number of detected change points.
    
    values <- get_values()$values   # Retrieve the series to be analyzed.
    
    # Evaluate different penalty values
    if (input$methode_segmentation == "Changepoint"){
      Objective <- seq(0, 30, by = 0.5)     # Generate a sequence of penalty values to investigate.
      Number_of_Breakpoints <- numeric(length(Objective))     # Initialize a vector to store the number of detected change points for each penalty value.
      for (i in seq_along(Objective)) {     # Apply the Changepoint algorithm for each penalty value.
        cpt <- cpt.mean(values,      # Apply the Changepoint algorithm for each penalty value.
                        method = input$methode, 
                        penalty = input$penalty, 
                        pen.value=Objective[i])
        Number_of_Breakpoints[i] <- length(cpt@cpts)       # Store the number of detected breakpoints.
      }
      objective = data.frame(Number_of_Breakpoints,Objective)     # Combine penalty values and corresponding breakpoint  counts into a data frame for subsequent visualization.
    }
    
    return(objective)
  })
  
  
  # GEOGRAPHICAL COORDINATES AND BREAKPOINT EXTRACTION
  get_data_axis <- reactive({  # Extract geographical coordinates from the spatial geometry
    
    geom <- get_values()$geom   # Retrieve the spatial geometry associated with the selected data.
    # geom <- structure(geom,class = "WKB")
    # geom <- st_as_sfc(geom,EWKB = TRUE)
    geom <- st_coordinates(geom)   # Convert the spatial geometry into a matrix of coordinates.
    df <- as.data.frame(geom)
    colnames(df) <- c("x", "y","id")
    
    x <- tapply(df$x, df$id, mean)
    y <- tapply(df$y, df$id, mean)
    mean_coord <- data.frame(x,y)
    
    filtered_df <- df %>%
      filter(id %in% get_segments()$cpt_points)
    
    breakpoint <- filtered_df %>%
      group_by(id) %>%
      slice(1)
    return(list(df = df, breakpoint = breakpoint,mean_coord = mean_coord))
    
  })
  
  
  output$plot <- renderPlot({  #plot de la segmentation homogenize 
    
    values <- get_values()$values
    breakpoints = get_values()$breakpoints
    breakpoints_signal <- c(1,breakpoints,length(values)+1)
    measure <- get_values()$measure
    cpt <- get_segments()$cpt_points
    cpt_points <- c(1,get_segments()$cpt_points,length(values)+1)
    seg <- get_segments()$seg
    
    data <- data.frame(measure,values)
    
    p <- ggplot(data, aes(x = measure, y = values)) +
      geom_line() +
      theme(
        panel.background = element_blank(),
        panel.grid.major = element_blank(),
        panel.grid.minor = element_blank(),
        axis.line = element_line(size = 0.5, color = "black")
      ) +
      xlab("Distance") +
      ylab("Value") 
    
    
    if (input$segment_button) {
      
      if (input$Data == "Exemple") {
        p <- ggplot(data, aes(x = measure, y = values)) +
          geom_line() +
          geom_line(aes(y = model_signal(values, cpt_points)), color = "red", size = 1) +
          theme(
            panel.background = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            axis.line = element_line(size = 0.5, color = "black")
          ) +
          xlab("Distance from the river outlet (km)") +
          ylab(input$metrique) +
          scale_x_continuous(breaks = seq(min(measure), 
                                          max(measure), 
                                          by = 20), 
                             labels = function(x) round(x, 1))
        
        
        
        
      } else if (input$Data == "Simulations") {
        p <- ggplot(data, aes(x = measure, y = values)) +
          geom_line() +
          geom_line(aes(y = model_signal(values, cpt_points)), color = "red", size = 1) +
          geom_line(aes(y = model_signal(values, breakpoints_signal)), col = "blue", size = 1) +
          theme(
            panel.background = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            axis.line = element_line(size = 0.5, color = "black")
          ) +
          xlab("Distance") +
          ylab("Value")+
          scale_x_continuous(breaks = seq(min(measure), 
                                          max(measure), 
                                          by = 20), 
                             labels = function(x) round(x, 1))
        
        
        
      } else if (input$Data == "Import de données") {
        p <- ggplot(data, aes(x = measure, y = values)) +
          geom_line() +
          geom_line(aes(y = model_signal(values, cpt_points)), color = "red", size = 1) +
          theme(
            panel.background = element_blank(),
            panel.grid.major = element_blank(),
            panel.grid.minor = element_blank(),
            axis.line = element_line(size = 0.5, color = "black")
          ) +
          xlab("Distance") +
          ylab("Value") +
          scale_x_continuous(breaks = seq(min(measure), 
                                          max(measure), by = 20), 
                             labels = function(x) round(x, 1))
      }
      
      
      else if (input$methode_segmentation == "EnvCpt") {
        p <-       plot(seg,
                        type='fit')
      }
      
      if (input$penalty == "CROPS") {
        p <- plot(seg, 
                  ncpts = input$ncpts, 
                  type = "l", 
                  main = paste("Change-point detection for river:", 
                               input$riviere), 
                  xlab = "Distance from the river outlet (km)", 
                  ylab = input$metrique_reelle)
      }
      
      
      
      p <- p + annotate("text", x = min(measure), y = max(values),
                        label = paste("Nb de ruptures:", length(cpt)), # permet d'afficher sur le graph le nombre de rupture de la segmentation
                        hjust = 0, vjust = 1, size = 4, color = "black")
      
    }
    print(p)
    
  })
  
  
  # plot 
  # output$plot2 <- renderPlot({
  #   
  #   seg <- get_segments()$seg
  #   values <- get_segments()$values
  #   
  #   if (input$penalty == "CROPS"){
  #     plot(seg,diagnostic=TRUE)
  #   }
  #   
  # })
  
  # output$map <- renderLeaflet({
  #   leaflet() %>%
  #     addProviderTiles(providers$CartoDB.Positron) %>%
  #     setView(lng = 2.2137, lat = 46.2276, zoom = 6)
  # })
  
  
  
  
  
  
  
  # output$map <- renderLeaflet({
  #   leaflet() %>%
  #     addTiles(
  #       urlTemplate = paste0(
  #         "https://basemaps.cartocdn.com/rastertiles/light_all/{z}/{x}/{y}.png?key=",
  #         Sys.getenv("CARTO_API_KEY")
  #       ),
  #       attribution = '© CARTO',
  #       options = tileOptions(
  #         subdomains = "abcd",
  #         maxZoom = 20
  #       )
  #     ) %>%
  #     setView(lng = 2.2137, lat = 46.2276, zoom = 6)
  # })
  # 
  # observe({
  #   leafletProxy("map") %>%
  #     clearShapes() %>%
  #     clearMarkers()
  #   
  #   if (input$show_geology) {
  #     leafletProxy("map") %>%
  #       clearShapes() %>%
  #       clearMarkers() %>%
  #       addWMSTiles(
  #         baseUrl = "https://geoservices.brgm.fr/geologie",
  #         layers = "SCAN_F_GEOL1M",
  #         options = WMSTileOptions(format = "image/png", transparent = TRUE, opacity = 0.2),
  #         attribution = "&copy; BRGM"
  #       ) %>%
  #       addPolylines(data = get_data_axis()$df, lng = ~x, lat = ~y)
  #     
  #     if (input$segment_button) {
  #       leafletProxy("map") %>%
  #         addCircleMarkers(data = get_data_axis()$breakpoint, lng = ~x, lat = ~y, radius = 5, color = "red")
  #     }
  #     
  #   } else if (input$show_satellite) {  # Nouvelle condition pour la photographie aérienne
  #     leafletProxy("map") %>%
  #       clearShapes() %>%
  #       clearMarkers() %>%
  #       addProviderTiles(providers$Esri.WorldImagery) %>%
  #       addPolylines(data = get_data_axis()$df, lng = ~x, lat = ~y)
  #     
  #     if (input$segment_button) {
  #       leafletProxy("map") %>%
  #         addCircleMarkers(data = get_data_axis()$breakpoint, lng = ~x, lat = ~y, radius = 5, color = "red")
  #     }
  #     
  #     
  # #   } else {
  # #     leafletProxy("map") %>%
  # #       clearShapes() %>%
  # #       clearMarkers() %>%
  # #       addProviderTiles(providers$CartoDB.Positron) %>%
  # #       addPolylines(data = get_data_axis()$df, lng = ~x, lat = ~y)
  # #     
  # #     if (input$segment_button) {
  # #       leafletProxy("map") %>%
  # #         addCircleMarkers(data = get_data_axis()$breakpoint, lng = ~x, lat = ~y, radius = 5, color = "red")
  # #     }
  # #   }
  # # })
  #     
  #   } else {
  #     leafletProxy("map") %>%
  #       clearShapes() %>%
  #       clearMarkers() %>%
  #       addPolylines(data = get_data_axis()$df, lng = ~x, lat = ~y)
  #     
  #     if (input$segment_button) {
  #       leafletProxy("map") %>%
  #         addCircleMarkers(
  #           data = get_data_axis()$breakpoint,
  #           lng = ~x,
  #           lat = ~y,
  #           radius = 5,
  #           color = "red"
  #         )
  #           }
  #         }
  #       })
  # 
  
  # ============================================================
  # MAP INITIALIZATION
  # ============================================================
  
  output$map <- renderLeaflet({
    
    leaflet() %>%
      addProviderTiles(
        providers$CartoDB.Positron,
        group = "Basemap"
      ) %>%
      setView(
        lng = 2.2137,
        lat = 46.2276,
        zoom = 6
      )
    
  })
  
  
  # ============================================================
  # MAP LAYERS AND BASEMAP MANAGEMENT
  # ============================================================
  
  observe({
    
    proxy <- leafletProxy("map")
    
    # ----------------------------------------------------------
    # 1. BASEMAP SELECTION
    # ----------------------------------------------------------
    
    proxy %>%
      clearGroup("Basemap")
    
    # if (input$base_map == "positron") {
    #   
    #   proxy %>%
    #     addProviderTiles(
    #       providers$CartoDB.Positron,
    #       group = "Basemap"
    #     )
    # }
      
     if (input$base_map == "osm") {
      
      proxy %>%
        addProviderTiles(
          providers$OpenStreetMap,
          group = "Basemap"
        )
      
    } else if (input$base_map == "satellite") {
      
      proxy %>%
        addProviderTiles(
          providers$Esri.WorldImagery,
          group = "Basemap"
        )
    }
    
    
    # ----------------------------------------------------------
    # 2. GEOLOGICAL MAP (BRGM)
    # ----------------------------------------------------------
    
    proxy %>%
      clearGroup("Geology")
    
    if (isTRUE(input$show_geology)) {
      
      proxy %>%
        addWMSTiles(
          baseUrl = "https://geoservices.brgm.fr/geologie",
          layers = "SCAN_F_GEOL1M",
          group = "Geology",
          options = WMSTileOptions(
            format = "image/png",
            transparent = TRUE,
            opacity = 0.5
          ),
          attribution = "&copy; BRGM"
        )
    }
    
    
    # ----------------------------------------------------------
    # 3. RIVER COURSE
    # ----------------------------------------------------------
    
    proxy %>%
      clearGroup("River course") %>%
      addPolylines(
        data = get_data_axis()$df,
        lng = ~x,
        lat = ~y,
        group = "River course",
        color = "blue",
        weight = 3,
        opacity = 0.9
      )
    
    
    # ----------------------------------------------------------
    # 4. CHANGE POINTS
    # ----------------------------------------------------------
    
    proxy %>%
      clearGroup("Change points")
    
    if (isTRUE(input$segment_button)) {
      
      proxy %>%
        addCircleMarkers(
          data = get_data_axis()$breakpoint,
          lng = ~x,
          lat = ~y,
          group = "Change points",
          radius = 5,
          color = "#D7191C",
          fillColor = "#D7191C",
          fillOpacity = 1,
          weight = 1
        )
    }
    
  })
  
  
  
  
  
  
  
  
  tableau_df1 <- reactive({
    df <- get_values()$breakpoints
    df <- as.data.frame(df)
    colnames(df)[1] <- "Reference segmentation (blue line)"
    return(df) 
  })
  
  tableau_df2 <- reactive({
    df <- get_segments()$cpt_points
    df <- as.data.frame(df)
    colnames(df)[1] <- "Algorithm segmentation (red line)"
    return(df)
  })
  
  output$tableaux <- renderUI({
    # Vérification si la checkbox "segment_button" est cochée
    if (input$segment_button) {
      fluidRow(
        column(6, tableOutput("tableau1")),  
        column(6, tableOutput("tableau2"))   
      )
    } else {
      # Retourner un UI vide si la checkbox n'est pas cochée
      return(NULL)
    }
  })
  
  output$tableau1 <- renderTable({
    tableau_df1()
  })
  
  output$tableau2 <- renderTable({
    tableau_df2()
  })
  
}


# Lancer l'application Shiny
shinyApp(ui = ui, server = server)

