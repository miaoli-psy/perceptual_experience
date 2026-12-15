# ------------library-----------------
library(dplyr)
library(readr)


# ------------set working path---------
setwd("D:/OneDrive/projects/perceptual_experience/src/preprocess")

to_csv <- TRUE
RAW_PATH <- "../../data/data_v6_introspection_2tasks"
SAVE_PATH <- "../../data_preprocessed"


# ------------read raw data------------
if (!dir.exists(RAW_PATH)) {
  stop("Raw data folder does not exist: ", RAW_PATH)
}

csv_files <- list.files(
  RAW_PATH,
  pattern = "\\.csv$",
  full.names = TRUE
)

if (length(csv_files) == 0) {
  stop("No raw CSV files found in ", RAW_PATH)
}

# keep participant IDs as text (preserves leading zeros) and treat PsychoPy's None as NA
dataframe_list <- lapply(
  csv_files,
  read_csv,
  na = c("", "NA", "None"),
  col_types = cols(
    participant = col_character(),
    stimulus = col_character(),
    displayedStimulus = col_character(),
    block2Stimulus = col_character()
  ),
  show_col_types = FALSE,
  name_repair = "unique_quiet"
)

totalData <- bind_rows(dataframe_list)


# ------------keep main trials only----
# Part 1 main trials have non-NA trials.thisN
# Part 2 main trials have non-NA trials_intro.thisN
# This drops practice (trials_p), instructions, breaks, and end screens.
totalData <- totalData %>%
  filter(!is.na(trials.thisN) | !is.na(trials_intro.thisN))


# ------------combine Part 1 & Part 2 columns----
totalData <- totalData %>%
  mutate(
    # task / part identifier
    part = if_else(!is.na(trials.thisN), 1L, 2L),
    task = if_else(part == 1L, "identification", "introspection"),
    
    # block (1-3) and trial indices (1-112 within block, 1-336 within part)
    block = if_else(
      part == 1L,
      as.integer(block1.thisN) + 1L,
      as.integer(block2.thisN) + 1L
    ),
    trialInBlock = if_else(
      part == 1L,
      as.integer(trials.thisN) + 1L,
      as.integer(trials_intro.thisN) + 1L
    ),
    trialInPart = (block - 1L) * 112L + trialInBlock,
    
    # use the stimulus & conditions recorded for each part
    displayedStimulus = if_else(part == 1L, displayedStimulus, block2Stimulus),
    trialType = tolower(if_else(part == 1L, trialType, block2TrialType)),
    noiseLevel = round(if_else(part == 1L, noiseLevel, block2NoiseLevel), 2),
    stimSide = if_else(part == 1L, stimSide, block2StimSide),
    itiDuration = if_else(part == 1L, itiDuration, itiDuration2),
    
    # Part 1 identification responses
    idKey = key_resp_2.keys,
    idCorr = as.integer(key_resp_2.corr),
    idRT = key_resp_2.rt,
    
    # Part 2 introspective responses (fixing raw PsychoPy typo: resposne2Key)
    introKey = resposne2Key.keys,
    introYes = if_else(
      part == 2L & introKey %in% c("y", "n"),
      as.integer(introKey == "y"),
      NA_integer_
    ),
    introRT = resposne2Key.rt,
    
    # unified response RT across parts
    responseRT = coalesce(idRT, introRT)
  )


# ------------check session completeness----
# Raw files have no dataComplete column. A complete session has all 336 trials
# in each part, with no extra or duplicate trials; missing responses stay as NA.
totalData <- totalData %>%
  group_by(participant, date) %>%
  mutate(
    dataComplete = n() == 672L &
      all(1:336 %in% trialInPart[part == 1L]) &
      all(1:336 %in% trialInPart[part == 2L])
  ) %>%
  ungroup()


# ------------select columns to keep---
columns_to_keep <- c(
  # participant & session info
  "participant",
  "age",
  "sex",
  "language",
  "noiseType",
  "frameRate",
  "date",
  "dataComplete",
  
  # part, block & trial info
  "part",
  "task",
  "block",
  "trialInBlock",
  "trialInPart",
  
  # stimulus & condition info
  "displayedStimulus",
  "trialType",
  "noiseLevel",
  "stimSide",
  "itiDuration",
  
  # Part 1 mapping & identification response
  "mappingGroup",
  "letterKey",
  "digitKey",
  "correctKey",
  "idKey",
  "idCorr",
  "idRT",
  
  # Part 2 introspection response
  "introKey",
  "introYes",
  "introRT",
  
  # unified RT
  "responseRT"
)

totalData <- totalData %>%
  select(all_of(columns_to_keep))


# ------------save preprocessed data---
if (to_csv) {
  dir.create(SAVE_PATH, showWarnings = FALSE, recursive = TRUE)
  write_csv(
    totalData,
    file.path(SAVE_PATH, "data_introspection_2task.csv")
  )
}
