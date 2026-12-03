#' tn5bias: Tn5 sequence bias for ATAC-seq
#'
#' The Tn5 transposase, which is used in ATAC-seq and other tagmentation-based
#' assays, has a sequence preference that affects the observed cleavage
#' profiles beyond chromatin accessibility. The `tn5bias` package computes the
#' expected Tn5 bias at each position of a DNA sequence (based on the 10-mer
#' bias estimated by SELMA on naked DNA; Hu et al., 2022), estimates how
#' strongly a given sample is affected by it, and uses it to correct cleavage
#' profiles or to score regions and fragments.
#'
#' @section Main functions:
#' \itemize{
#'  \item \code{\link{getSequenceTn5Bias}}: bias at each position of 
#'    sequence(s).
#'  \item \code{\link{estimateBiasScale}}: estimates the strength of the bias in
#'    a sample.
#'  \item \code{\link{insertionProfiles}}: bias-corrected cleavage profiles 
#'    around regions (e.g. motif matches).
#'  \item \code{\link{getRegionTn5Bias}}, \code{\link{getFragmentEndBias}}: 
#'    bias of regions or of fragment ends.
#'  \item \code{\link{getTn5Bias}}, \code{\link{tn5biasKmers}}: the 10-mer bias 
#'    table.
#' }
#' See the vignette (`vignette("tn5bias")`) for an introduction.
#'
#' @references 
#' Hu, S.S., Liu, L., Li, Q. et al. Intrinsic bias estimation for improved 
#' analysis of bulk and single-cell chromatin accessibility profiles using 
#' SELMA. Nat Commun 13, 5533 (2022). https://doi.org/10.1038/s41467-022-33194-z
#'
#' @keywords internal
"_PACKAGE"
