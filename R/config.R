# R/config.R
# ==============================================
# Project Configuration Parameters
# Defines constants and global settings used across the analysis scripts.
# This module MUST be sourced before running any major data processing script (like master.R).
# ==============================================

# --- Coordinate System & General Settings ---
crs_use <- "+proj=utm +zone=15 +datum=WGS84" # UTM 15N projection used for all spatial transformations.

d_jitt <- 0.5 # Jitter distance for duplicate points (used in data cleaning)

# --- Time Period Definitions ---
periods <- paste0(rep(2020:2022, each = 4), "Q", 1:4) # e.g., "2020Q1", "2020Q2", ..., "2022Q4"
periods_fac <- factor(periods, levels = periods)

# --- Categorical Definitions ---
# Core list of expected call types observed in the data.
call_types <- c("no_info", "weapon", "unknown_trouble",
                "unknown_phone", "welfare", "emo_dist")

# Phrases that are highly indicative of domestic situations (used for feature engineering).
domestic_terms <- c(
  "domestic",
  "Person with a Weapon",
  "Unknown Trouble",
  "Unknown Wireless/Cell Phone",
  "Check the Welfare",
  "Emotionally Disturb Person"
)

# Fixed filter criteria for the core analysis. Should be updated based on dataset schema changes.
CRIME_OFFENSE_FILTER <- "Aggravated Assault" # Filtered Offense Category example.