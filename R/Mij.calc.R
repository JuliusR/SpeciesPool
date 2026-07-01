#' Pairwise likelihood of species co-occurrence
#'
#' Intermediate step to calculate Beals' smoothing
#' @author Francesco Maria Sabatini
#' @author Helge Bruelheide
#' @param dt A data.frame with three columns: releve ID, species ID, and abundance
#' @param verbose logical; prints conversion and progress messages
#' @return Returns a square matrix of the likelihood of pairwise species co-occurrence
#' @details `Mij.calc()` is the legacy interface. It is deprecated because it
#' chooses binary or weighted handling from the input values: it binarizes with
#' `> 0` only when none of the values is exactly `0` or `1`; otherwise it uses
#' the numeric values as weights.
#' `Mij.calc_binary_input()` requires the third input column to contain only
#' `0` and `1`, with no missing values and no duplicate releve/species rows.
#' `Mij.calc_weighted_input()` requires finite non-negative numeric weights,
#' with no missing values and no duplicate releve/species rows. It does not
#' binarize internally.
#' @export

Mij.calc <- function(dt, verbose=F) {
  warning(
    "Mij.calc() is deprecated because it chooses binary or weighted handling ",
    "from the input values. Use Mij.calc_binary_input() for 0/1 input, or ",
    "Mij.calc_weighted_input() for finite non-negative numeric weight input. ",
    "Mij.calc_weighted_input() does not binarize internally.",
    call. = FALSE
  )
  dt <- prepare_mij_input(dt, verbose)
  if(!any(dt$presabs %in% c(0,1))) {
    if(verbose) print("converting abundances to presence\absence")
    dt$presabs <- as.numeric(dt$presabs>0*1)}
  calculate_mij(dt, verbose)
}

#' @describeIn Mij.calc Calculate Mij from binary 0/1 input.
#' @export

Mij.calc_binary_input <- function(dt, verbose=F) {
  dt <- prepare_mij_input(dt, verbose)
  if(any(is.na(dt$presabs)) || any(!dt$presabs %in% c(0,1))) {
    stop("The third input column should contain only 0 and 1")
  }
  check_unique_mij_rows(dt)
  calculate_mij(dt, verbose)
}

#' @describeIn Mij.calc Calculate Mij from numeric weights without binarizing.
#' @export

Mij.calc_weighted_input <- function(dt, verbose=F) {
  dt <- prepare_mij_input(dt, verbose)
  if(any(!is.finite(dt$presabs)) || any(dt$presabs < 0)) {
    stop("The third input column should contain finite non-negative numeric weights")
  }
  check_unique_mij_rows(dt)
  calculate_mij(dt, verbose)
}

prepare_mij_input <- function(dt, verbose=F) {
  if(ncol(dt) !=3) stop("dt should have three columns:  releve, species,abundance")
  colnames(dt) <- c( "RELEVE", "SPECIES","presabs")
  if(!is.factor(dt$SPECIES)) {
    if(verbose) print("converting species column to factor")
    dt$SPECIES <- factor(dt$SPECIES)
  }
  if(!is.factor(dt$RELEVE)) {
    if(verbose) print("converting releve column to factor")
    dt$RELEVE <- factor(dt$RELEVE)}
  if(!is.numeric(dt$presabs)) {stop("The column abundance should be numeric")}
  dt
}

check_unique_mij_rows <- function(dt) {
  if(any(duplicated(dt[c("RELEVE", "SPECIES")]))) {
    stop("dt should not contain duplicate releve/species rows")
  }
}

calculate_mij <- function(dt, verbose=F) {
  if(verbose) print("Calculating matrix Mij")
  DT.matrix.pa <- Matrix::sparseMatrix(as.integer(dt$RELEVE),
                               as.integer(dt$SPECIES),
                               x = dt$presabs,
                               dimnames=list(levels(dt), levels(dt$SPECIES)))
  Mij <- Matrix::crossprod(DT.matrix.pa, DT.matrix.pa)
  #Mij <- sweep(Mij, 2, diag(Mij), FUN="/")
  Mij <- sweep(Mij, 2, Mij[seq(1, length(Mij), by=ncol(Mij)+1)], FUN="/") #alternative to above, to subset long integers
  return(Mij)
}
