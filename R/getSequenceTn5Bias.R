#' getSequenceTn5Bias
#'
#' Computes the Tn5 bias at each position of the input sequence(s), following 
#' the SELMA method: the bias of a cut is the geometric mean of the bias of the 
#' two 10-mers around the two cleavage sites of the Tn5 dimer (9 bp apart).
#'
#' @param x A (set of) DNA sequence(s), either as a \link[Rsamtools]{FaFile} 
#'   object, a character vector, or a DNAString or DNAStringSet.
#' @param bias An optional 10-mer bias table, with the columns 'kmer' and 
#'   'bias'. By default, an (internal) table derived from SELMA will be used 
#'   (see \link{getTn5Bias}). When calling the function many times, it is 
#'   faster to call \code{\link{getTn5Bias}} once and pass the result here.
#' @param nthreads The number of (RcppParallel) threads to use to compute the 
#'   bias along a sequence (default 1). This is independent of `BPPARAM`: with
#'   a multi-worker `BPPARAM`, each worker uses `nthreads` threads, so keep
#'   `nthreads` low to avoid oversubscribing the cores.
#' @param BPPARAM A \code{\link[BiocParallel]{BiocParallelParam}} object 
#'   specifying whether and how to parallelize across sequences (default 
#'   \code{SerialParam()}, i.e. no parallelization). Using several sequences 
#'   with a multi-worker `BPPARAM` is the most efficient strategy when the 
#'   input contains many short sequences; for few long sequences, use 
#'   `nthreads` instead (and not both).
#' @param complement Logical; whether to compute the bias of cuts on the 
#'  negative strand (i.e. the 5' end of negative-strand reads, reported at 
#'  their genomic position). Only relevant when `shift=FALSE`.
#' @param asInteger Logical; whether to convert the (observed/expected) odds 
#'  ratio to rounded 100*log2(OR) to ease the memory footprint. Recommended when
#'  computing genome-wide bias.
#' @param shift Logical; whether to shift the bias, so that it represents not the 5'
#'  ends of (positive-strand) reads, but the insertion site (midpoint between the
#'  cleavage sites on each strand, i.e. 4 bp after the 5' end of a 
#'  positive-strand read). The shifted bias is consistent with the 
#'  shifting often performed on ATAC-seq data, and is thus enabled by default.
#'  Note, however, that this is different from the original SELMA methods.
#'  With `shift=FALSE`, the result is the same as SELMA's.
#' @param scale A numeric factor by which to amplify the (log-scale) bias, i.e.
#'  the bias used is `bias^scale` (default 1). This can be estimated for a given
#'  sample using \code{\link{estimateBiasScale}}.
#' @param verbose Logical; whether to output progress messages.
#'
#' @return An AtomicList of bias per position.
#' @export
#'
#' @importFrom methods is as
#' @importFrom stats setNames
#' @importFrom Biostrings reverseComplement DNAStringSet DNAString width
#' @importFrom Rsamtools scanFa
#' @importFrom BiocParallel bplapply SerialParam bpnworkers
#' @import IRanges
#' @importFrom GenomeInfoDb seqlengths
#' @importFrom GenomicRanges GRanges
#' @importFrom RcppParallel setThreadOptions RcppParallelLibs
#' @importFrom Rcpp sourceCpp
#' @useDynLib tn5bias, .registration = TRUE
#' @examples
#' fakeSequence <- "NNNNNACGTACGTGCGGGCTATGTCACGTNNNNNNN"
#' getSequenceTn5Bias(fakeSequence)
getSequenceTn5Bias <- function(x, bias=NULL, complement=FALSE, asInteger=FALSE,
                               shift=TRUE, scale=1, verbose=TRUE,
                               nthreads=1L, BPPARAM=SerialParam()){
  stopifnot(is.numeric(scale), length(scale)==1, is.finite(scale))
  stopifnot(is.numeric(nthreads), length(nthreads)==1, nthreads>=1,
            inherits(BPPARAM, "BiocParallelParam"))
  fa <- NULL
  if(is(x, "DNAString")) x <- DNAStringSet(x)
  if(is(x, "FaFile")){
    fa <- x
    sl <- seqlengths(fa)
    x <- as.list(sl)
  }else if(!is(x, "DNAStringSet") && !is.character(x)){
    stop("Unrecognized input format!")
  }
  if(is.null(names(x))) names(x) <- paste0("seq", seq_along(x))
  
  if(is.null(bias)){
    bias <- getTn5Bias(convert=TRUE)
  }else{
    stopifnot(c("kmer","bias") %in% colnames(bias))
  }
  # the C++ code indexes kmers alphabetically
  bias <- bias[order(bias$kmer, method="radix"), ]
  bias_vec <- bias$bias^scale
  stopifnot(length(bias_vec) == 4^10)
  
  # the (cached) reverse-complement map, valid for the alphabetical kmers
  if(!identical(bias$kmer, .sortedKmers()))
    stop("`bias$kmer` should contain each of the 4^10 10-mers exactly once.")
  rc_map <- .rcMap()
  
  if(complement && shift){
    if(verbose) message("The use of shift=TRUE and complement=TRUE together ",
                        "does not make sense, as the two strands are identical",
                        " after shifting. `complement` is set to FALSE.")
    complement <- FALSE
  }
  
  nthreads <- as.integer(nthreads)

  # iterate by index, as sequence names are not necessarily unique
  results <- bplapply(seq_along(x), BPPARAM=BPPARAM, function(i){
    setThreadOptions(nthreads)
    if(is.null(fa)){
      s_char <- as.character(x[[i]])
    }else{
      name <- names(x)[i]
      s_char <- as.character(scanFa(fa, GRanges(name, IRanges(1L, sl[[name]]))))
    }
    len <- nchar(s_char)
    
    # padding to handle edges (the widest flank needed is 13 bp)
    padded_s <- paste0(strrep("N", 13), s_char, strrep("N", 13))
    seqbias <- get_seq_tn5_bias_par(padded_s, bias_vec, rc_map, shift, 
                                    complement)
    seqbias <- seqbias[14:(13 + len)]
    
    if(asInteger) seqbias <- as.integer(round(100 * log2(seqbias)))
    seqbias
  })
  names(results) <- names(x)
  
  as(results, ifelse(asInteger, "IntegerList", "NumericList"))
}

# package-level cache of objects that only depend on the kmer ordering
.cache <- new.env(parent=emptyenv())

# all 10-mers in alphabetical order
.sortedKmers <- function(){
  if(is.null(.cache$kmers)){
    nts <- c("A", "C", "G", "T")
    kmers <- nts
    for(i in 2:10) kmers <- paste0(rep(kmers, each=4), rep(nts, length(kmers)))
    .cache$kmers <- kmers
  }
  .cache$kmers
}

# for each 10-mer (alphabetical order), the 0-based index of its reverse 
# complement; the index is the base-4 number with A,C,G,T = 0,1,2,3, so that 
# the reverse complement reverses the digits and complements them (d -> 3-d)
.rcMap <- function(){
  if(is.null(.cache$rc_map)){
    i <- seq_len(4^10) - 1L
    rc <- integer(length(i))
    for(j in 1:10){
      rc <- rc*4L + (3L - (i %% 4L))
      i <- i %/% 4L
    }
    .cache$rc_map <- rc
  }
  .cache$rc_map
}
