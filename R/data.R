#' @title Tn5 bias per 10-mer
#' @description
#' Raw Tn5 bias per 10-mer, estimated with the SELMA model (Hu et al. 2022) from
#' ATAC-style (Tn5-tagmented) naked human DNA. For a low memory footprint, this
#' is stored as integers, without the k-mers. Use \code{\link{getTn5Bias}} to
#' obtain an interpretable k-mer-bias table.
#'
#' @format An integer vector of length 4^10 (all 10-mers), containing the 
#' rounded 100*log2(observed/expected odds ratio) of each 10-mer. The 10-mers 
#' are in the order in which the first nucleotide varies fastest (A, C, G, T), 
#' i.e. the order of \code{expand.grid(nts, nts, ..., nts)}; see 
#' \code{\link{getTn5Bias}}.
#' @source Estimated from the sequencing run SRR072108 (SRA; ENA study 
#' PRJNA274948): human genomic DNA (Coriell sample NA18507) tagmented by 
#' transposase-catalyzed adaptor insertion (Adey et al. 2010), which is also 
#' the human naked ATAC dataset used by SELMA. The reads were aligned to GRCh38
#' and the 10-mer scores were obtained by applying the SELMA regression on the
#' simplex-encoded 10-mers (function `simplex_encoding()` of 
#' \url{https://github.com/zang-lab/SELMA}, AGPL-3.0) to the observed/expected
#' cut counts. The table is highly similar to the one distributed in the SELMA 
#' github repository (correlation of 0.997 between log2 scores), and was 
#' recomputed primarily because the license of that repository is ambiguous.
#' @references 
#' Hu, S.S., Liu, L., Li, Q. et al. Intrinsic bias estimation for improved 
#' analysis of bulk and single-cell chromatin accessibility profiles using 
#' SELMA. Nat Commun 13, 5533 (2022). https://doi.org/10.1038/s41467-022-33194-z
#'
#' Adey, A., Morrison, H.G., Asan et al. Rapid, low-input, low-bias 
#' construction of shotgun fragment libraries by high-density in vitro 
#' transposition. Genome Biol 11, R119 (2010). 
#' https://doi.org/10.1186/gb-2010-11-12-r119
#' 
#' @examples
#' data(tn5biasKmers)
#' length(tn5biasKmers)
"tn5biasKmers"

#' @title Tn5 bias motif
#' @description
#' A motif summary of the Tn5 bias, summarized from the k-mer-level bias of
#' \code{\link{tn5biasKmers}}, which was obtained using SELMA (Hu et al. 2022).
#'
#' @format A numeric matrix with one row per nucleotide (A, C, G, T) and one
#' column per position of the 10-mer. Each value is the average log2 odds
#' ratio of the 10-mers having that nucleotide at that position. It can be 
#' used, for instance, to draw a sequence logo of the bias. It was generated
#' using `system.file('scripts', 'biasMotif.R', package='tn5bias')`.
#' @source Derived from \code{\link{tn5biasKmers}}, see its documentation.
#' @references 
#' Hu, S.S., Liu, L., Li, Q. et al. Intrinsic bias estimation for improved 
#' analysis of bulk and single-cell chromatin accessibility profiles using 
#' SELMA. Nat Commun 13, 5533 (2022). https://doi.org/10.1038/s41467-022-33194-z
#' @examples
#' data(tn5biasMotif)
#' round(tn5biasMotif, 2)
"tn5biasMotif"
