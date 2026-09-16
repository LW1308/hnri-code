###############################################
# 0403_user_summary.R
#
# Dig into the drawn sampling data
# finding out how many user IDs are there
# each year
# Create a bar chart based on it
###############################################

# 0) Loading packages ----------------------------------------
library(readr)
library(dplyr)
library(purrr)
library(stringr)
library(tidyr)
library(ggplot2)

# 1) Loading Config -------------------------------------------------
INPUT_DIR <- "data/processed/sampling-events-selected"
OUTPUT_DIR <- "data/processed/sampling-events-selected/user-stats"


dir.create(OUTPUT_DIR, showWarnings = FALSE, recursive = TRUE)

YEAR_MIN <- 2019L
YEAR_MAX <- 2025L

# Leave these as NULL to identify the columns automatically.
# If automatic identification fails, we can enter the exact column names, likely:
# DATE_COLUMN <- "OBSERVATION_DATE"
# ID_COLUMN   <- "OBSERVER_ID"
DATE_COLUMN <- NULL
ID_COLUMN <- NULL



# Search subfolders too? FALSE normally searches only INPUT_DIR itself.
SEARCH_RECURSIVELY <- FALSE

# 2) Loading functions --------------------------------------------------


normalise_name <- function(x) {
  x |>
    str_to_lower() |>
    str_replace_all("[^a-z0-9]", "")
}


# Find one column from a list of likely names, or use the manually supplied
# name. The function stops with an informative error rather than guessing
# when a suitable column cannot be found.
resolve_column <- function(actual_names,
                           manual_name = NULL,
                           candidate_names,
                           column_role,
                           file_path) {
  normalised_actual <- normalise_name(actual_names)
  
  if (!is.null(manual_name)) {
    matched_position <- match(normalise_name(manual_name), normalised_actual)
    
    if (is.na(matched_position)) {
      stop(
        "The manually specified ", column_role, " column ('", manual_name,
        "') was not found in:\n", file_path,
        "\nAvailable columns: ", paste(actual_names, collapse = ", "),
        call. = FALSE
      )
    }
    
    return(actual_names[[matched_position]])
  }
  
  candidate_positions <- match(
    normalise_name(candidate_names),
    normalised_actual,
    nomatch = 0L
  )
  candidate_positions <- candidate_positions[candidate_positions > 0L]
  
  if (length(candidate_positions) == 0L) {
    stop(
      "Could not identify the ", column_role, " column in:\n", file_path,
      "\nAvailable columns: ", paste(actual_names, collapse = ", "),
      "\nSet the corresponding column name manually near the top of the script.",
      call. = FALSE
    )
  }
  
  actual_names[[candidate_positions[[1]]]]
}

# Extract a four-digit year from common date/time formats.
# This works for values such as 2019-05-01, 2019/05/01, or timestamps.
extract_year <- function(date_value) {
  date_value |>
    as.character() |>
    str_extract("(?<![0-9])(?:19|20)[0-9]{2}(?![0-9])") |>
    as.integer()
}


# Read only the date/year and ID columns from one TSV file.
read_one_tsv <- function(file_path) {
  # Read the header first, so large files do not have to be loaded merely to
  # discover their column names.
  header <- read_tsv(
    file_path,
    n_max = 0,
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "unique"
  )
  
  actual_names <- names(header)
  
  date_name <- resolve_column(
    actual_names = actual_names,
    manual_name = DATE_COLUMN,
    candidate_names = c(
      "OBSERVATION_DATE", "observation_date", "obs_date", "date",
      "report_date", "event_date", "submitted_date", "timestamp", "year"
    ),
    column_role = "date/year",
    file_path = file_path
  )
  
  id_name <- resolve_column(
    actual_names = actual_names,
    manual_name = ID_COLUMN,
    candidate_names = c(
      "OBSERVER_ID", "observer_id", "user_id", "reporter_id",
      "submitter_id", "uploader_id", "participant_id", "person_id"
    ),
    column_role = "reporter ID",
    file_path = file_path
  )
  
  message(
    "Reading ", basename(file_path),
    " [date/year: ", date_name, "; ID: ", id_name, "]"
  )
  
  read_tsv(
    file_path,
    col_select = all_of(c(date_name, id_name)),
    col_types = cols(.default = col_character()),
    show_col_types = FALSE,
    progress = FALSE,
    name_repair = "unique"
  ) |>
    transmute(
      year = extract_year(.data[[date_name]]),
      reporter_id = str_trim(.data[[id_name]]),
      source_file = basename(file_path)
    )
}

# 3) Find and read the TSV files ------------------------------------------
tsv_files <- list.files(
  path = INPUT_DIR,
  pattern = "\\.tsv$",
  full.names = TRUE,
  recursive = SEARCH_RECURSIVELY,
  ignore.case = TRUE
)

if (length(tsv_files) == 0L) {
  stop(
    "No TSV files were found in: ", normalizePath(INPUT_DIR, mustWork = FALSE),
    call. = FALSE
  )
}

all_reports <- map_dfr(tsv_files, read_one_tsv)

# 4) Count unique reporter IDs by year --------------------------

reporter_counts <- all_reports |>
  filter(
    between(year, YEAR_MIN, YEAR_MAX),
    !is.na(reporter_id),
    reporter_id != ""
  ) |>
  distinct(year, reporter_id) |>
  count(year, name = "n_unique_reporter_ids") |>
  complete(
    year = seq.int(YEAR_MIN, YEAR_MAX),
    fill = list(n_unique_reporter_ids = 0L)
  ) |>
  arrange(year)


# 5) Save the CSV table and bar chart -------------------------------------
dir.create(OUTPUT_DIR, recursive = TRUE, showWarnings = FALSE)

csv_path <- file.path(
  OUTPUT_DIR,
  paste0("unique_reporter_ids_", YEAR_MIN, "_", YEAR_MAX, ".csv")
)

plot_path <- file.path(
  OUTPUT_DIR,
  paste0("unique_reporter_ids_", YEAR_MIN, "_", YEAR_MAX, ".png")
)

write_csv(reporter_counts, csv_path)

reporter_plot <- ggplot(
  reporter_counts,
  aes(x = factor(year), y = n_unique_reporter_ids)
) +
  geom_col(width = 0.72, fill = "#2C7FB8") +
  geom_text(
    aes(label = scales::comma(n_unique_reporter_ids)),
    vjust = -0.35,
    size = 3.8
  ) +
  scale_y_continuous(
    labels = scales::label_comma(),
    expand = expansion(mult = c(0, 0.10))
  ) +
  labs(
    title = "Unique reporter IDs by year",
    subtitle = paste0(YEAR_MIN, "–", YEAR_MAX),
    x = "Year",
    y = "Number of unique reporter IDs"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    panel.grid.major.x = element_blank(),
    panel.grid.minor = element_blank(),
    plot.title.position = "plot"
  )

ggsave(
  filename = plot_path,
  plot = reporter_plot,
  width = 8,
  height = 5,
  dpi = 300
)

print(reporter_counts)
message("CSV saved to: ", csv_path)
message("Bar chart saved to: ", plot_path)






