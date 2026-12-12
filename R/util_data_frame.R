#' Add or update a column in a data frame
#'
#' If \code{col_name} already exists in \code{df}, its values are overwritten.
#' If it does not exist, a new column is appended. Handles empty data frames
#' (zero rows) by returning the new column as a single-column data frame.
#'
#' @param df A \code{data.frame}.
#' @param col_name Character scalar: name of the column to add or update.
#' @param value Vector of values to assign to the column.  Must be compatible
#'   with the number of rows in \code{df} (or any length when \code{df} is
#'   empty).
#'
#' @return The modified \code{data.frame} with the column added or updated.
#'
#' @examples
#' df <- data.frame(a = 1:3)
#' SEMseeker:::util_data_frame_column_add(df, "b", c(4, 5, 6))
#'
util_data_frame_column_add <- function(df,col_name, value)
{
  if(any(col_name %in% colnames(df)))
    df[,col_name] <- value
  else
  {
    tmp <- stats::setNames(data.frame(value, stringsAsFactors = FALSE), col_name)
    if (nrow(df)==0)
      df <- tmp
    else
      df <- cbind(df,tmp)
  }
  return(df)
}

#' Describe a data frame with summary statistics per column
#'
#' Pure helper: no I/O, no side effects. Returns a data frame with one row per
#' column of \code{df} and the following fields: Variable, Class, Missing_Values,
#' Missing_Values_Percent, Unique_Values, Mean, Median, Min, Max.
#'
#' @param df A data frame to describe.
#' @return A data frame with summary statistics.
#'
util_data_frame_describe <- function(df) {
  data.frame(
    Variable              = names(df),
    Class                 = vapply(df, function(x) class(x)[1], character(1)),
    Missing_Values        = vapply(df, function(x) sum(is.na(x)), numeric(1)),
    Missing_Values_Percent = round(vapply(df, function(x) sum(is.na(x)) / length(x) * 100, numeric(1)), 2),
    Unique_Values         = vapply(df, function(x) length(unique(x)), numeric(1)),
    Mean   = round(vapply(df, function(x) if (is.numeric(x)) as.numeric(mean(x,   na.rm = TRUE)) else NA_real_, numeric(1)), 2),
    Median = round(vapply(df, function(x) if (is.numeric(x)) as.numeric(stats::median(x, na.rm = TRUE)) else NA_real_, numeric(1)), 2),
    Min    = round(vapply(df, function(x) if (is.numeric(x)) as.numeric(min(x,    na.rm = TRUE)) else NA_real_, numeric(1)), 2),
    Max    = round(vapply(df, function(x) if (is.numeric(x)) as.numeric(max(x,    na.rm = TRUE)) else NA_real_, numeric(1)), 2)
  )
}
