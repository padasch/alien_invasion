# Format the performance metrics from table_s1.R for Table S1.
# Only the HTML display uses rounded values.

# Format a table for display ----

escape <- function(value) {
  value <- as.character(value)
  value[is.na(value)] <- ""

  value <- gsub("&", "&amp;", value, fixed = TRUE)
  value <- gsub("<", "&lt;", value, fixed = TRUE)
  value <- gsub(">", "&gt;", value, fixed = TRUE)
  gsub('"', "&quot;", value, fixed = TRUE)
}

# Round only the printed values. Counts are passed as text to keep whole numbers.
format_column <- function(x) {
  if (!is.numeric(x)) return(escape(x))

  value <- formatC(x, digits = 2, format = "f")
  value[is.na(x)] <- ""
  value
}

html_table <- function(x, headers = names(x)) {
  columns <- lapply(x, format_column)
  heading <- paste0('<th scope="col">', escape(headers), "</th>", collapse = "")

  rows <- vapply(seq_len(nrow(x)), function(i) {
    values <- vapply(columns, `[`, character(1), i)
    cells <- paste0("<td>", values, "</td>", collapse = "")
    paste0("<tr>", cells, "</tr>")
  }, character(1))

  paste0(
    '<div class="table-wrap"><table><thead><tr>', heading, "</tr></thead><tbody>",
    paste(rows, collapse = "\n"), "</tbody></table></div>"
  )
}


# Model performance in the plotted response units (S1) ----

# For vitality a change of three score units spans 100%. The size-adjusted
# root model uses log grams, so its prediction errors are shown on that scale.
overview <- metrics |>
  mutate(
    units = case_when(
      response == "size_adjusted_root_mass" ~ "log(g)",
      response == "condition" ~ "% scale",
      TRUE ~ original_units
    ),
    rmse_fixed = coalesce(RMSE_marginal_original_units, RMSE_marginal_model_scale),
    rmse_all = coalesce(RMSE_conditional_original_units, RMSE_conditional_model_scale),
    rmse_fixed = if_else(response == "condition", rmse_fixed * 100 / 3, rmse_fixed),
    rmse_all = if_else(response == "condition", rmse_all * 100 / 3, rmse_all)
  )

model_groups <- c(
  "Soil water content",
  "Plant models with date-specific treatment effects",
  "Overall effects on biomass at harvest, leaf-out and chlorophyll during senescence",
  "Size-adjusted root mass",
  "Temporal height and diameter"
)

# Give each family of models its own heading in the readable table.
overview_html <- vapply(model_groups, function(group) {
  group_summary <- filter(overview, model_group == group) |>
    transmute(
      Species = species,
      Response = response_label,
      Measurements = formatC(n, format = "d"),
      `R² marginal` = R2_marginal,
      `R² conditional` = R2_conditional,
      `RMSE fixed` = rmse_fixed,
      `RMSE conditional` = rmse_all,
      `RMSE units` = units
    )
  paste0("<h2>", escape(group), "</h2>", html_table(group_summary))
}, character(1))


# Assemble the standalone page ----

# Booktabs layout: outer rules frame each table and a finer rule separates
# the column headings from the data. Numeric columns share a right edge.
styles <- "
body { font-family: Arial, sans-serif; color: #222; background: white;
       max-width: 1180px; margin: 32px auto; padding: 0 22px; line-height: 1.5; }
h1 { font-size: 25px; }
h2 { font-size: 17px; margin: 1.6em 0 .4em; }
.table-wrap { overflow-x: auto; }
table { border-collapse: collapse; table-layout: fixed; width: 100%; min-width: 800px;
        border-top: 1.5pt solid #222; border-bottom: 1.5pt solid #222; font-size: 13px; }
thead { border-bottom: .65pt solid #222; }
th, td { padding: .38em .6em; text-align: left; vertical-align: top; }
th { padding-top: .55em; padding-bottom: .55em; vertical-align: bottom; }
th:first-child { width: 11%; }
th:nth-child(2) { width: 25%; }
th:nth-child(n+3):nth-child(-n+7), td:nth-child(n+3):nth-child(-n+7) {
  text-align: right; font-variant-numeric: tabular-nums;
}
tbody tr:first-child td { padding-top: .65em; }
tbody tr:last-child td { padding-bottom: .65em; }
"

html <- paste0(
  '<!doctype html><html lang="en"><head><meta charset="utf-8">',
  '<meta name="viewport" content="width=device-width,initial-scale=1">',
  '<title>Table S1. Mixed-model performance</title><style>', styles, '</style></head><body>',
  '<h1>Table S1. Mixed-model performance</h1>',
  '<p>Each of the ', nrow(metrics), ' fitted models appears once. Marginal R² gives the ',
  'proportion of variation explained by the fixed effects. Conditional R² also includes ',
  'the random effects. RMSE measures in-sample prediction error in the units shown. ',
  'The fixed-effects RMSE uses population-level predictions. The conditional RMSE ',
  'includes the fitted group intercepts.</p>',
  paste(overview_html, collapse = "\n"),
  '</body></html>'
)

writeLines(html, file.path(supplement_dir, "table_s1.html"), useBytes = TRUE)
