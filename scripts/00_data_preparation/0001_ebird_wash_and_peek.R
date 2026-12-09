############################################################################
# 0001_ebird_wash_and_peek.R
# To wash the country out of raw eBird txt, It is the sampling event raw data
# Take a look at the scope and range of eBird
# Sweden is taken as an example
##############################################################################


library(duckdb)
library(DBI)

samp_file <- "data/raw/ebd_sampling_relJan-2026.txt"
## Searching for the provided time+country range ---------------------------------
# Sweden is the range selected
con <- dbConnect(duckdb(), dbdir = "data/interim/ebird_sampling.duckdb")
dbExecute(con, sprintf("
                       CREATE OR REPLACE VIEW samp AS 
                       SELECT * FROM read_csv_auto('%s',
                       delim = '\t',
                       header = true,
                       sample_size = 200000,
                       ignore_errors = true
                       );
                       ", samp_file))
countries <- dbGetQuery(con, "
               SELECT \"COUNTRY CODE\" AS country_code,
                      COUNTRY AS country,
                      COUNT(*) AS n
               FROM samp
               GROUP BY 1,2
               ORDER BY n DESC
               LIMIT 300;
")

#head(countries, 50)

#years <- dbGetQuery(con, "
#  SELECT EXTRACT(YEAR FROM CAST(\"OBSERVATION DATE\" AS DATE)) AS year,
#          COUNT(*) AS n
#  FROM samp
#  GROUP BY year
#  ORDER BY year
#")
#years


## Extract and completeness check ---------------------------------------------
# monthly completeness check

#countries <- c(SE = "Sweden", DK = "Denmark", NO = "Norway", FI = "Finland", DE = "Germany", PL = "Poland")
countries <- c(SE = "Sweden")
out_dir <- "data/processed/sampling-events-selected"
dir.create(out_dir, showWarnings = FALSE)

for(code in names(countries)){
  
  out_file <- file.path(out_dir, paste0("sampling_", code, "_relJan2026.tsv"))
  message("Exporting: ", code, " -> ", out_file)
  
  dbExecute(con, sprintf("
      COPY (
        SELECT *
        FROM samp
        WHERE \"COUNTRY CODE\" = '%s'
      )
      TO '%s' (DELIMITER '\\t', HEADER true);
                         ", code, out_file))
}

# Extraction get
# COVERAGE + COMPLETENESS 
coverage <- dbGetQuery(con,"
  SELECT
    \"COUNTRY CODE\" AS code,
    MIN(try_cast(\"OBSERVATION DATE\" AS DATE)) AS min_date,
    MAX(try_cast(\"OBSERVATION DATE\" AS DATE)) AS max_date,
    COUNT(*) AS n_rows
  FROM samp                     
  WHERE \"COUNTRY CODE\" IN ('SE')
    AND try_cast(\"OBSERVATION DATE\" AS DATE) IS NOT NULL
  GROUP BY code
  ORDER BY code;
")
coverage

by_year <- dbGetQuery(con, "
  SELECT
    \"COUNTRY CODE\" AS code,
    EXTRACT(YEAR FROM try_cast(\"OBSERVATION DATE\" AS DATE)) AS year,
    COUNT(*) AS n
  FROM samp
  WHERE \"COUNTRY CODE\" IN ('SE')
    AND try_cast(\"OBSERVATION DATE\" AS DATE) IS NOT NULL
  GROUP BY code, year
  ORDER BY code, year;
")
by_year

year_month <- dbGetQuery(con, "
  SELECT
    \"COUNTRY CODE\" AS code,
    EXTRACT(YEAR FROM d) AS year,
    COUNT(*) AS n_rows,
    COUNT(DISTINCT EXTRACT(MONTH FROM d)) AS n_months,
    MIN(d) AS first_date_in_year,
    MAX(d) AS last_date_in_year
  FROM (
    SELECT
      \"COUNTRY CODE\",
      try_cast(\"OBSERVATION DATE\" AS DATE) AS d
    FROM samp
    WHERE \"COUNTRY CODE\" IN ('SE')
  ) x
  WHERE d IS NOT NULL
  GROUP BY code, year
  ORDER BY code, year;
")
year_month$monthly_complete <- year_month$n_months == 12
year_month


dbDisconnect(con, shutdown = TRUE)
