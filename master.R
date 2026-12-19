# Libraries
library(scales)
library(patchwork)
library(cowplot)
library(tigris)
library(tidycensus)
library(osmdata)
library(spdep)
library(ggnewscale)
library(parallel)
suppressPackageStartupMessages(library(spatstat))
library(sf)
library(tidyverse)
library(nimble)
library(lme4)
library(FNN)
library(gstat)

# --- Initialization: Load Configuration and Set Seed ---
source('R/config.R') # Source all required global settings first
set.seed(51225)


# Sourcing helper functions
source('00_utils.R')
source('01_data.R')
source('02_model.R')
