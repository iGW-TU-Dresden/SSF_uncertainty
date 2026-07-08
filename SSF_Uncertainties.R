#------------------------------------------------------------------------------
# Simulating Subsurface Stormflow Across Catchments: 
# Insights from Parameter Estimation by Flow Duration Curve Percentiles and 
# Uncertainty Decomposition

# Author: Tamara Leins
# Email: tamara.leins@tu-dresden.de
# Description:
#   This script samples HBV parameters in a latin-hypercube sampling from a 
#   uniform distribution, runs the HBV model in a large sample (storing the 
#   simulated variables efficiently in chunks in an hdf file), calibrates the
#   model using the Kling-Gupta-Efficiency, computes simulated uncertainty 
#   bands and decomposes simulated uncertainty into occurrence and volume
#   uncertainty shares.
# ------------------------------------------------------------------------------

#-------------------------------------------------------------------------------
# Load Required Libraries
#-------------------------------------------------------------------------------
# If necessary, they need to be installed first
  library(readr)
  library(hydroGOF)
  library(tidyverse)
  library(lubridate)
  library(ggplot2)
  library(rhdf5)      
  library(rhdf5filters)
  library(parallel)   
  library(doParallel) 
  library(foreach)
  library(calibrater)
  library(SAFER)
  library(matrixStats)

#-------------------------------------------------------------------------------
# Define functions
#-------------------------------------------------------------------------------
# The functions used here are adapted from the R version of the SAFE toolbox
# (Pianosi et al., 2015), available on GitHub: 
# https://github.com/SAFEtoolbox/SAFE-R

  hbv_simandsnow_hourly <- function(temp, prec, ept, param, Case){
    
    stopifnot(Case %in% 1:2)
    
    # References: 
    #
    # Seibert,J.(1997)."Estimation of Parameter Uncertainty in the HBV Model".
    # Nordic Hydrology.28(4/5).247-262.
    #
    # Comments:
    # * The Capillary flux (from upper tank to soil moisture accounting module)
    # is not considered
    # * The recharge from the soil to the upper zone is considered to be a
    # faster process than evapotranspiration.
    # * The preferential path from the upper zone can be modified 
    #           - Case 1: interflow is dominant
    #           - Case 2: percolation is dominant
    
    ###########################
    # Recover model parameters:
    ###########################
    
    Ts    <- param[1] # threshold temperature [C]
    CFMAX <- param[2]/24 # degree day factor [mm/C]
    CFR   <- param[3] # refreezing factor [-]
    CWH   <- param[4] # Water holding capacity of snow [-]
    
    BETA <- param[5] # Exponential parameter in soil routine [-]
    LP <- param[6] # evapotranspiration limit [-]
    FC <- max(.Machine$double.eps, param[7]) # field capacity [mm] cannot be zero
    
    PERC <- param[8]/24 # maximum flux from Upper to Lower Zone [mm/Dt]
    K0 <- param[9]/24 # Near surface flow coefficient (ratio) [1/Dt]  
    K1 <- param[10]/24 # Upper Zone outflow coefficient (ratio) [1/Dt]  
    K2 <- param[11]/24 # Lower Zone outflow coefficient (ratio) [1/Dt]  
    UZL <- param[12] # Near surface flow threshold [mm]
    
    MAXBAS <- max(1, round(param[13]))*24 # Flow routing coefficient [Dt]
    
    
    N <- length(ept) # number of time samples
    
    # ---------------------
    # SNOWPACK ROUTINE
    # ---------------------
    
    P <- numeric(N) # snowmelt leaving the snowpack/recharge to the soil [mm/Dt]
    
    rain <- prec
    rain[temp < Ts] <- 0  # [mm/Dt]
    snow <- prec
    snow[temp >= Ts] <- 0 # [mm/Dt]
    Ta <- temp - Ts
    Ta[temp < Ts] <- 0 # Active Temperature for snowmelt
    Tn <- Ts-temp
    Tn[temp >= Ts] <- 0 # Active Temperature for refreezing
    m  <- numeric(N) # snowmelt [mm/Dt]
    rfz <- numeric(N) # refreezing [mm/Dt]
    v  <- matrix(0, N + 1, 1) # snowpack depth [mm]: solid component
    vl <- matrix(0, N + 1, 1) # snowpack depth [mm]: liquid component   
    
    for(t in 1:N){
      
      m[t]  <- min(CFMAX * Ta[t], v[t])                        
      rfz[t] <- min(CFR * CFMAX * Tn[t], vl[t])                   
      #   snowpack dynamics: solid component
      v[t + 1] <- v[t] - m[t] + snow[t] + rfz[t] 
      #   snowpack dynamics: liquid component
      vl[t + 1] <- vl[t] + m[t] + rain[t] - rfz[t] 
      if (vl[t + 1] > CWH * v[t + 1]){ # if the liquid component exceed the snow pack
        # holding capacity
        P[t] <- vl[t + 1] - CWH * v[t + 1]
        vl[t+1] <- CWH * v[t + 1]
      }
    }
    
    # ---------------------
    # SOIL MOISTURE ROUTINE
    # ---------------------
    
    EA <- numeric(N) # Actual Evapotranspiration [mm/Dt]
    SM <- numeric(N + 1) #  Soil Moisture [mm]
    R  <- numeric(N) # Recharge (water flow from Soil to Upper Zone) [mm/Dt]
    UZ <- numeric(N + 1) #  Upper Zone moisture [mm]
    LZ <- numeric(N + 1) #  Lower Zone moisture [mm]
    RL <- numeric(N) #  Recharge to the lower zone [mm]
    Q0 <- numeric(N) # Outflow from Upper Zone [mm/Dt]   # Q0+Q1 in HBV light
    Q1 <- numeric(N) #  Outflow from Lower Zone [mm/Dt]  # Q2 in HBV light
    
    Q0_0 <- numeric(N) # Q0 in HBV ligt [mm/Dt]
    Q0_1 <- numeric(N) # Q1 in HBV light [mm/Dt]
    
    for(t in 1:N){
      
      # --------------------------
      #    Soil Moisture Dynamics:
      # --------------------------
      
      R[t] <- P[t] * (SM[t] / FC)^BETA # Compute the value of the recharge to the 
      #upper zone (we assumed that this process is faster than evaporation)
      SM_dummy <- max(min(SM[t] + P[t] - R[t], FC), 0) # Compute the water balance 
      # with the value of the recharge  
      R[t] <- R[t] + max(SM[t] + P[t] - R[t] - FC, 0) + min(SM[t] + P[t] - R[t], 0) #adjust R 
      # by an amount equal to the possible negative SM amount or to the 
      # possible SM amount above FC
      
      EA[t] <- ept[t] * min(SM_dummy / (FC * LP), 1) # Compute the evaporation
      SM[t+1] <- max(min(SM_dummy - EA[t], FC), 0) # Compute the water balance 
      
      EA[t] <- EA[t] + max(SM_dummy - EA[t] - FC, 0) + min(SM_dummy - EA[t], 0) # adjust EA
      # by an amount equal to the possible negative SM amount or to the 
      # possible SM amount above FC
      
      # --------------------
      # Upper Zone dynamics:
      # --------------------
      
      if (Case == 1){
        # Case 1: Preferred path = runoff from the upper zone 
        Q0[t] <- max(min(K1 * UZ[t] + K0 * max(UZ[t] - UZL, 0), UZ[t]), 0)
        if ((UZ[t])>(K1 * UZ[t] + K0 * max(UZ[t] - UZL, 0))){
          Q0_0[t] <- K0 * max(UZ[t] - UZL, 0)
          Q0_1[t] <- K1 * UZ[t]
        } else {
          Q0_0[t] <- 0
          Q0_1[t] <- UZ[t]
        }
        RL[t] <- max(min(UZ[t] - Q0[t], PERC), 0)
      } else { #if Case==2
        # Case 2: Preferred path = percolation
        RL[t] <- max(min(PERC, UZ[t]), 0)
        Q0[t] <- max(min(K1 * UZ[t] + K0 * max(UZ[t] - UZL, 0), UZ[t] - RL[t]),0)
        if ((UZ[t] - RL[t])>(K1 * UZ[t] + K0 * max(UZ[t] - UZL, 0))){
          Q0_0[t] <- K0 * max(UZ[t] - UZL, 0)
          Q0_1[t] <- K1 * UZ[t]
        } else {
          Q0_0[t] <- 0
          Q0_1[t] <- UZ[t] - RL[t]
        }
      }
      
      UZ[t+1] <- UZ[t] + R[t] - Q0[t] - RL[t]
      
      # --------------------
      # Lower Zone dynamics: 
      # --------------------
      
      Q1[t] <- max(min(K2 * LZ[t], LZ[t]), 0)
      LZ[t + 1] <- LZ[t] + RL[t] - Q1[t]
      
    }
    
    Q <-  Q0 + Q1 # total outflow (mm/Dt)
    
    # --------------------
    # FLOW ROUTING ROUTINE
    # --------------------
    
    c <- trimf(1:MAXBAS, 0, (MAXBAS + 1)/2, MAXBAS + 1) #(Seibert,1997)
    c <- c / sum(c) # vector of normalized coefficients - (1,MAXBAS)
    Q_sim <- numeric(N)
    for(t in MAXBAS:N){
      Q_sim[t] <- sum(c * Q[(t - MAXBAS + 1):t])  #(Seibert,1997)
    }
    
    
    STATES <- cbind(v, vl, SM, UZ, LZ)
    FLUXES <- cbind(P, EA, R, RL, Q0, Q1, Q0_0, Q0_1)
    
    robj <- list(Q_sim = Q_sim, STATES = STATES, FLUXES = FLUXES)
    #robj <- Q_sim
    
    return(robj)
    
  }

  trimf <- function(x, a, b, c){
    stopifnot(c > a, c > b, b > a)
    pmax(pmin((x - a)/ (b - a), (c - x) / (c - b)), 0)
  }
  
#-------------------------------------------------------------------------------
# Set Input and Output Paths
#-------------------------------------------------------------------------------
# The import data for the HBV model should be saved in two csv files: 
# ptq file: containing 4 columns: datetime in the format "%Y-%m-%d %H:%M:%S",  
#           precipitation [mm], temperature [°C] and observed discharge [mm] 
#           in hourly resolution
# EVAP file: containing potential evapotranspiration data [mm], for the same 
#            timesteps as the ptq file, in hourly resolution
  
  ptq_path <- ""
  EVAP_path <- ""
  output_path <- ""
  
#-------------------------------------------------------------------------------
# Latin Hypercube parameter sampling HBV
#-------------------------------------------------------------------------------
# Parameter sampling from uniform distributions with predefined ranges using
# Latin-Hypercube sampling as implemented in the SAFE toolbox 
# (Pianosi et al., 2015)
  
# To reduce parameter interactions, the snow parameters CWH and CFR  were fixed 
# to the values derived in a global HBV parameter regionalization by 
# Beck et al. (2020)
  CFR_fixed <- 0.0113 #change according to the value determined by 
                      #Beck et al. (2020) for the respective catchment location
  CWH_fixed <- 0.0044 #change according to the value determined by 
                      #Beck et al. (2020) for the respective catchment location
  
  # Define inputs
  DistrFun  <- "unif" # Parameter distribution
  x_labels <- c("TT", "CFMAX", 
                "CFR", "CWH", 
                "BETA", "LP", "FC", 
                "PERC", "K0", "K1", "K2", 
                "UZL","MAXBAS")
  DistrPar  <- list( c(-2, 2), c(0.5, 4), 
                     c(CFR_fixed, CFR_fixed), c(CWH_fixed, CWH_fixed), 
                     c(1, 6), c(0.3, 1), c(50, 550),
                     c(0, 4), c(0.05, 0.5), c(0.01, 0.3), c(0.0001, 0.1), 
                     c(0, 70), c(1, 2.5)) #Parameter ranges 
  
  
  #Sample inputs space
  SampStrategy <- "lhs" # Latin Hypercube
  N <- 1000000 # Number of samples
  M <- length(DistrPar) # Number of inputs
  HBV_MCLH_parsets <- AAT_sampling(SampStrategy, M, DistrFun, DistrPar, N)
  colnames(HBV_MCLH_parsets) <- x_labels
  
#-------------------------------------------------------------------------------
# Run HBV model as a large sample
#-------------------------------------------------------------------------------
# All model-internal states and fluxes can be saved and processed by adapting
# the following code. It is demonstrated here for total simulated discharge Qsim.
  
  #Import data
  ptq_hourly <- read_csv(ptq_path)
  colnames(ptq_hourly) <- c("date","Prec.","Temp","Qobs")
  EVAP_hourly <- read_csv(EVAP_path)
  colnames(EVAP_hourly) <- "evap"
  
  # Set up parallel processing
  n_cores <- detectCores() - 1  # Leave one core free for system processes
  cl <- makeCluster(n_cores)
  registerDoParallel(cl)
  
  # Define constants
  N_SIMULATIONS <- 1000000
  TIME_STEPS <- nrow(ptq_hourly)
  CHUNK_SIZE <- 1000  # Adjust based on available memory
  N_CHUNKS <- ceiling(N_SIMULATIONS / CHUNK_SIZE)
  
  #Define model input
  param <- HBV_MCLH_parsets
  temp <- ptq_hourly$Temp
  prec <- ptq_hourly$Prec.
  evap <- EVAP_hourly$evap
  Case <- 1
  
  # Create HDF5 file and define structure - 1 file per output variable
  #exemplary for Qsim
  h5_Qsim_filename <- "output_path/hbv_results_Qsim.h5"
  
  h5createFile(h5_Qsim_filename)
  
  # Create groups for different output types
  h5createGroup(h5_Qsim_filename, "Qsim")
  
  # Create datasets with chunking
  h5createDataset(h5_Qsim_filename, "Qsim/data", 
                  dims = c(TIME_STEPS, N_SIMULATIONS),
                  chunk = c(TIME_STEPS, CHUNK_SIZE),
                  H5type="H5T_IEEE_F32LE")
  
  # Process data in chunks
  for(chunk in 1:N_CHUNKS) {
    # Calculate chunk indices
    start_idx <- (chunk - 1) * CHUNK_SIZE + 1
    end_idx <- min(chunk * CHUNK_SIZE, N_SIMULATIONS)
    chunk_size <- end_idx - start_idx + 1
    
    # Get parameter sets for this chunk
    chunk_params <- param[start_idx:end_idx, ]
    
    # Parallel processing for current chunk
    chunk_results <- foreach(i = 1:chunk_size) %dopar% {
      # Get parameter set for current simulation
      current_params <- unlist(chunk_params[i, ])
      
      # Run HBV model
      result <- hbv_simandsnow_hourly(temp = temp,
                                      prec = prec,
                                      ept = evap,
                                      param = current_params,
                                      Case = Case)
      
      return(result)
    }
    
    # Prepare data for HDF5 writing
    Qsim_chunk <- matrix(0, nrow = TIME_STEPS, ncol = chunk_size)
    
    # Extract results from list
    for(i in 1:chunk_size) {
      Qsim_chunk[, i] <- chunk_results[[i]]$Q_sim
    }
    # Note: for the model-internal states and fluxes, the results need to be
    #       extracted slightly different: 
    #       (examples for uzm and Q0)
    #
    #       #States
    #       uzm_chunk[,i] <- chunk_results[[i]]$STATES[,4]
    #
    #       #Fluxes
    #       Q0_chunk[,i] <- chunk_results[[i]]$FLUXES[,5]
    
    # Write chunk to HDF5 file
    h5write(Qsim_chunk, 
            h5_Qsim_filename, 
            "Qsim/data",
            start = c(1, start_idx),
            count = c(TIME_STEPS, chunk_size))
    
    # Clean up to free memory
    rm(chunk_results, Qsim_chunk)
    gc()
    
    # Progress update
    cat(sprintf("Processed chunk %d of %d\n", chunk, N_CHUNKS))
  }
  
  # Close parallel cluster
  stopCluster(cl)
  
  # Close HDF5 file
  h5closeAll()
  
#-------------------------------------------------------------------------------
# Calculate KGEs
#-------------------------------------------------------------------------------
# Shown here exemplary for the global KGE calculation and for the two high-flow
# percentiles
  #Vector that excludes NAs in observed Q data from efficiency calculation
  #Also Warm-up period can be excluded in this vector if applicable
  WU_NAs <- which(is.na(ptq_hourly$Qobs))
  Qobs_noWUNA <- ptq_hourly$Qobs[-WU_NAs]
  
  # Create KGE vector
  KGE_all <- numeric(N_SIMULATIONS)
  KGE_90 <- numeric(N_SIMULATIONS)
  KGE_100 <- numeric(N_SIMULATIONS)
  
  #Create percentile indices
  Index_90 <- which(Qobs_noWUNA>=sort(Qobs_noWUNA)[round(length(Qobs_noWUNA)*0.8)] & 
                      Qobs_noWUNA<=sort(Qobs_noWUNA)[round(length(Qobs_noWUNA)*0.9)])
  Index_100 <- which(Qobs_noWUNA>=sort(Qobs_noWUNA)[round(length(Qobs_noWUNA)*0.9)])
  
  
  # Run KGE calculation in chunks
  for(chunk_index in 1:N_CHUNKS) {
    #Calculate the column indices for chunk 
    chunk_start <- (chunk_index - 1) * CHUNK_SIZE + 1
    chunk_end   <- chunk_start + CHUNK_SIZE - 1
    
    #Read the chunk: all rows, columns for chunk
    data_chunk <- h5read(
      file = h5_Qsim_filename,
      name = "Qsim/data",
      index = list(NULL, chunk_start:chunk_end)
    )
    data_chunk <- data_chunk[-WU_NAs, ]
    
    for (i in 1:ncol(data_chunk)) {
      Sim <- data_chunk[,i]
      KGE_all[(chunk_start-1)+i] <- KGE(Sim,Qobs_noWUNA)
      KGE_90[(chunk_start-1)+i] <- KGE(Sim[Index_90], Qobs_noWUNA[Index_90])
      KGE_100[(chunk_start-1)+i] <- KGE(Sim[Index_100], Qobs_noWUNA[Index_100])
    }
    
    # Clean up to free memory
    rm(data_chunk)
    gc()
    
    # Progress update
    cat(sprintf("Processed chunk %d of %d\n", chunk_index, N_CHUNKS))
  }
  
  write.csv(KGE_all,"output_path/KGE_all.txt",row.names = F)
  write.csv(KGE_90,"output_path/KGE_90.txt",row.names = F)
  write.csv(KGE_100,"output_path/KGE_100.txt",row.names = F)
  
#-------------------------------------------------------------------------------
# Extract behavioural timeseries
#-------------------------------------------------------------------------------
# Shown here exemplary for Qsim in the global parameter estimation 
  Threshold_all <- sort(KGE_all)[950000]
  batch_size <- 2000  # Adjust based on available memory
  target_indices <- which(KGE_all >= Threshold_all)
  n_batches <- ceiling(length(target_indices) / batch_size)
  
  Qsim_beh_list <- list()
  for(i in 1:n_batches) {
    start_idx <- (i-1) * batch_size + 1
    end_idx <- min(i * batch_size, length(target_indices))
    batch_indices <- target_indices[start_idx:end_idx]
    
    Qsim_beh_list[[i]] <- h5read(
      file = h5_Qsim_filename,
      name = "Qsim/data",
      index = list(NULL, batch_indices)
    )
  }
  Qsim_beh <- do.call(cbind, Qsim_beh_list)
  
#-------------------------------------------------------------------------------
# Calculate uncertainty bands
#-------------------------------------------------------------------------------
# Shown here exemplary for Qsim in the global parameter estimation 
  #Allocate outputs
  Qsim_beh_min <- numeric(nrow(Qsim_beh)) #Minimum and Maximum
  Qsim_beh_max <- numeric(nrow(Qsim_beh))
  Qsim_beh_97_5 <- numeric(nrow(Qsim_beh)) #95% uncertainty band
  Qsim_beh_2_5 <- numeric(nrow(Qsim_beh))
  
  #Calculate uncertainty bands
  for (i in 1:nrow(Qsim_beh)) {
    Qsim_beh_min[i] <- min(Qsim_beh[i,])
    Qsim_beh_max[i] <- max(Qsim_beh[i,])
    Qsim_beh_97_5[i] <- sort(Qsim_beh[i,])[48750]
    Qsim_beh_2_5[i] <- sort(Qsim_beh[i,])[1250]
    if(i %in% c(5,5000,10000,50000,100000)){
      print(i)
    }
  }
  
  #Save results
  write.csv(Qsim_beh_min,"output_path//Qsim_beh_min_all.txt",row.names = F)
  write.csv(Qsim_beh_max,"output_path//Qsim_beh_max_all.txt",row.names = F)
  write.csv(Qsim_beh_97_5,"output_path//Qsim_beh_97_5_all.txt",row.names = F)
  write.csv(Qsim_beh_2_5,"output_path//Qsim_beh_2_5_all.txt",row.names = F)
  
#-------------------------------------------------------------------------------
# Uncertainty shares: occurrence vs. volume
#-------------------------------------------------------------------------------
# Shown here exemplary for the global parameter estimation
  
# The behavioural runs need to be extracted before for all model-internal 
# flows (Q0_0_beh, Q0_1_beh, Q1_beh) by adapting the script provided above
# ("Extract behavioural timeseries")
  
  # Calculate SSF fraction to total discharge
  Q_contr_sum <- Q0_0_beh + Q0_1_beh + Q1_beh 
  Q0_0_contr <- Q0_0_beh/Q_contr_sum
  # Q0_0_contr: matrix [n_time x n_runs] of SSF fractions 
  
  #Check for NAs and NaNs
  is.matrix(Q0_0_contr) # if not: stop
  sum(is.na(Q0_0_contr))
  sum(is.nan(Q0_0_contr))
  
  chunk_size <- 5000
  n_time <- nrow(Q0_0_contr)
  n_runs <- ncol(Q0_0_contr)
  
  # Allocate outputs
  p_vec      <- numeric(n_time)          # occurrence probability
  mu_pos_vec <- numeric(n_time)          # conditional mean (given f > 0)
  var_pos_vec<- numeric(n_time)          # conditional variance (given f > 0)
  var_all_vec<- numeric(n_time)          # unconditional variance across all runs
  
  # Process in chunks
  idx_starts <- seq.int(1, n_time, by = chunk_size)
  for (start in idx_starts) {
    end <- min(start + chunk_size - 1, n_time)
    X0 <- Q0_0_contr[start:end, , drop = FALSE]        
    r <- nrow(X0)
 
    # Unconditional sums and variance across all runs
    sum_all   <- rowSums(X0)
    sumsq_all <- rowSums(X0 * X0)
    m_all     <- sum_all / n_runs
    v_all     <- sumsq_all / n_runs - m_all^2        
    
    # If too few effective runs, set NA
    v_all[n_runs <= 1] <- NA_real_
    # Clamp small negatives due to floating point
    v_all <- pmax(v_all, 0)
    
    # Positive/occurrence mask (treat NA as FALSE)
    pos_mask <- X0 > 0
    if (anyNA(pos_mask)) pos_mask[is.na(pos_mask)] <- FALSE
    
    # Counts, sums, and second moments among positives
    counts_pos <- rowSums(pos_mask)
    # For sums among positives, we can use X0 (NAs already 0) and mask
    sum_pos    <- rowSums(X0 * pos_mask)
    sumsq_pos  <- rowSums((X0 * X0) * pos_mask)
    
    # Conditional mean/variance among positives
    mu_pos <- numeric(r)
    var_pos <- numeric(r)
    has_pos <- counts_pos > 0
    mu_pos[has_pos]  <- sum_pos[has_pos]   / counts_pos[has_pos]
    var_pos[has_pos] <- sumsq_pos[has_pos] / counts_pos[has_pos] - mu_pos[has_pos]^2
    var_pos <- pmax(var_pos, 0)
    
    # Occurrence probability p = (# positives) / (# effective runs)
    p_block <- counts_pos / n_runs
    p_block[n_runs == 0] <- NA_real_
    
    # Store
    idx <- start:end
    p_vec[idx]       <- p_block
    mu_pos_vec[idx]  <- mu_pos
    var_pos_vec[idx] <- var_pos
    var_all_vec[idx] <- v_all
  }
  
  # Shares: guard against zero/NA variance
  S_mag <- S_occ <- rep(NA_real_, n_time)
  ok <- !is.na(var_all_vec) & (var_all_vec > 0)
  S_mag[ok] <- (p_vec[ok] * var_pos_vec[ok]) / var_all_vec[ok]
  S_occ[ok] <- (p_vec[ok] * (1 - p_vec[ok]) * mu_pos_vec[ok]^2) / var_all_vec[ok]
  
  # Numerically clamp to [0, 1]
  S_mag[ok] <- pmin(pmax(S_mag[ok], 0), 1)
  S_occ[ok] <- pmin(pmax(S_occ[ok], 0), 1)
  
  #Save calculations
  write.csv(S_mag,"output_path/Uncert_share_volume_all.txt",row.names = F)
  write.csv(S_occ,"output_path/Ucert_share_occurrence_all.txt",row.names = F)
  write.csv(p_vec,"output_path/Occ_Probability_all.txt",row.names = F)
  write.csv(var_all_vec,"output_path/UnconditionalVariance_all.txt",row.names = F)
  
#------------------------------------------------------------------------------
# References
#------------------------------------------------------------------------------
# Beck, H. E., Pan, M., Lin, P., Seibert, J., van Dijk, A. I. J. M., 
# and Wood, E. F.: Global Fully Distributed Parameter Regionalization Based on 
# Observed Streamflow From 4,229 Headwater Catchments, JGR Atmospheres, 125, 
# e2019JD031485, doi:10.1029/2019JD031485, 2020

# Pianosi, F., Sarrazin, F., and Wagener, T.: A Matlab toolbox for Global 
# Sensitivity Analysis, Environmental Modelling & Software, 70, 80–85, 
# doi:10.1016/j.envsoft.2015.04.009, 2015