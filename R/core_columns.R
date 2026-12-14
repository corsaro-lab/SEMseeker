#--- core_service_columns_get ---------------------------------------------------------
# The one list of columns that are not data.
#
# A pivot or a sample table carries, next to its values, columns that locate or
# identify a row: genomic coordinates, probe and area names, array membership,
# sample identity. They are never a sample, an area or a burden, and they can
# sit first or last depending on how the table was built (group_by puts AREA
# first, with_columns puts it last). Reading the data by position therefore
# picks the wrong columns as soon as the layout changes; reading it as "every
# column but these" does not.
#
# Every place that separates data from service columns reads this list, so a
# new service column (an Is_Reference flag replacing Sample_Group, for
# instance) is declared once.
#
# @return character vector of service column names.
# @keywords internal
core_service_columns_get <- function() {
  c(
    # genomic coordinates
    "CHR", "START", "END",
    # probe and area identifiers
    "PROBE", "PROBE_WHOLE", "AREA",
    # array membership flags, in both spellings the manifests use
    anno_probe_id_flag_column_list(),
    # sample identity
    "Sample_ID", "Sample_Group"
  )
}

# The data columns of a table: every column that is not a service column.
#
# @param x a data.frame, a lazy table of the data engine or a character vector of column names.
# @param also further names to exclude (the independent variable and the
#   covariates of a model, for instance).
# @return character vector of column names, in the table's order.
# @keywords internal
core_data_columns_get <- function(x, also = character(0)) {
  # colnames(), not names(): names() of a lazy table lists the fields of the
  # query object, not the columns of the table.
  nm <- if (is.character(x)) x else colnames(x)
  setdiff(nm, c(core_service_columns_get(), also))
}
