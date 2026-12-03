#' getRegionTn5Bias
#'
#' Computes an aggregate Tn5 bias score for each region, based on the 
#' per-nucleotide (shifted, i.e. insertion-site) bias of 
#' \code{\link{getSequenceTn5Bias}}. With default settings (see the `method` 
#' argument), the region's overall bias is the mean bias over its positions.
#' Note that this is not normally more useful than using the regions' GC 
#' content.
#'
#' @param regions A \code{\link[GenomicRanges]{GRanges}} of regions.
#' @param genome A \link[Rsamtools]{FaFile} or \code{BSgenome} from which to 
#'   fetch the sequences. Sequence names must match those of `regions`.
#' @param scale The bias scale (see \code{\link{estimateBiasScale}}).
#' @param method Either "mean" (default; arithmetic mean of the odds ratios), 
#'   "geometric", "max" (the highest per-position bias in the region) or 
#'   "quantile" (a trimmed maximum: the `q` quantile of the per-position bias).
#' @param q The quantile(s) used when `method="quantile"` (default 0.98).
#' @param log2 Logical; whether to return the score as log2 rather than as 
#'   (observed/expected) odds ratio.
#' @param maxNFraction The maximum fraction of unknown bases (N, or lying 
#'   outside of the sequence) in a region for it to be scored (default 0.1); 
#'   the score of other regions is `NA`. Within scored regions, positions with 
#'   an unknown base within 9bp (i.e. in either of the two 10-mers on which 
#'   their bias is based) are ignored, since their bias is not informative.
#' @param borderWidth If given, only the first and last `borderWidth` positions
#'   of each region are considered (separately), instead of the whole region. 
#'   This is relevant when insertions mostly occur at the borders of the regions 
#'   (e.g. for the ends of larger fragments around peaks). The summary 
#'   (`method`) is applied to each of the two border windows, and the two are
#'   then combined according to `borderCombine`. Regions shorter than twice
#'   `borderWidth` are not scored.
#' @param borderCombine How the scores of the two borders are combined: "sum" 
#'   (default; arithmetic mean of the odds ratios of the two borders, 
#'   appropriate when an insertion at either border contributes to the count) or 
#'   "product" (geometric mean, appropriate when both insertions are needed, e.g. for
#'   fragments spanning the region).
#' @param bias An optional 10-mer bias table (see \code{\link{getTn5Bias}}).
#' @param BPPARAM A \code{\link[BiocParallel]{BiocParallelParam}} object
#'   specifying whether and how to parallelize across regions (default
#'   \code{SerialParam()}, i.e. no parallelization). A multi-worker `BPPARAM`
#'   is the most efficient strategy for many short regions; for few long
#'   regions, use `nthreads` instead (and not both).
#' @param nthreads The number of (RcppParallel) threads to use to compute the
#'   bias along each region (default 1). This is independent of `BPPARAM`: with
#'   a multi-worker `BPPARAM`, each worker uses `nthreads` threads, so keep
#'   `nthreads=1` to avoid oversubscribing the cores.
#' @param verbose Logical; whether to print progress messages.
#'
#' @return The input `regions` (a \code{\link[GenomicRanges]{GRanges}}) with
#'   the scores added as metadata columns named `tn5bias_<score>`, e.g.
#'   `tn5bias_mean`, `tn5bias_max` or `tn5bias_quantile_0.98` (one column per
#'   method and, for `method="quantile"`, per `q`), as well as the column
#'   `tn5bias_nFrac`, the fraction of unknown bases of the region (`NA` for
#'   regions not on a known sequence). The scores are `NA` for regions with
#'   too many unknown bases (see `maxNFraction`), including those entirely
#'   outside the sequences or on unknown sequences.
#' @export
#' @import GenomicRanges
#' @importFrom GenomeInfoDb seqlengths seqnames
#' @importFrom BiocGenerics start end width
#' @importFrom Rsamtools scanFa
#' @importFrom BiocParallel SerialParam
#' @importFrom S4Vectors mcols mcols<-
#' @examples
#' library(GenomicRanges)
#' set.seed(1)
#' s <- paste(sample(c("A","C","G","T"), 2000, replace=TRUE), collapse="")
#' f <- tempfile(fileext=".fa")
#' Biostrings::writeXStringSet(Biostrings::DNAStringSet(c(chr1=s)), f)
#' Rsamtools::indexFa(f)
#' regions <- GRanges("chr1", IRanges(c(100,500,1000), width=200))
#' res <- getRegionTn5Bias(regions, Rsamtools::FaFile(f))
#' res
#' res$tn5bias_mean
getRegionTn5Bias <- function(regions, genome, scale=1, log2=FALSE, 
                             method=c("mean","geometric","max","quantile"), 
                             q=0.98, maxNFraction=0.1, borderWidth=NULL, 
                             borderCombine=c("sum","product"), bias=NULL, 
                             verbose=TRUE, BPPARAM=SerialParam(), nthreads=1L){
  if(missing(method)) method <- "mean"
  method <- match.arg(method, several.ok=TRUE)
  borderCombine <- match.arg(borderCombine)
  stopifnot(is.null(borderWidth) || (is.numeric(borderWidth) && 
                                      length(borderWidth)==1 && borderWidth>=1))
  stopifnot(is.numeric(q), length(q)>=1, q>=0, q<=1, 
            is.numeric(maxNFraction), length(maxNFraction)==1)
  # one score per column
  cols <- unlist(lapply(unique(method), function(m){
    if(m=="quantile") paste0("quantile_", q) else m
  }))
  stopifnot(is(regions, "GRanges"))
  pad <- 20L # flank needed for the bias to be exact at the edges
  sl <- seqlengths(genome)
  sn <- as.character(seqnames(regions))
  rs <- start(regions); re <- end(regions)
  # part of the region within the sequence
  L <- unname(sl[sn])
  ok <- !is.na(L) & re >= 1L & rs <= L & width(regions) > 0
  if(verbose && !all(ok)) message(sum(!ok), " regions are outside the genome.")
  out <- matrix(NA_real_, nrow=length(regions), ncol=length(cols), 
                dimnames=list(NULL, cols))
  nFrac <- rep(NA_real_, length(regions))
  fin <- function(out){
    if(!log2) out <- 2^out
    colnames(out) <- paste0("tn5bias_", colnames(out))
    mcols(regions)[colnames(out)] <- out
    regions$tn5bias_nFrac <- nFrac
    regions
  }
  if(!any(ok)) return(fin(out))
  rs2 <- pmax(rs[ok], 1L); re2 <- pmin(re[ok], L[ok])
  xs <- pmax(rs2-pad, 1L); xe <- pmin(re2+pad, L[ok])
  ext <- GRanges(sn[ok], IRanges(xs, xe))
  sq <- if(is(genome, "FaFile")) scanFa(genome, ext) else 
    Biostrings::getSeq(genome, ext)
  b <- getSequenceTn5Bias(sq, bias=bias, scale=scale, shift=TRUE, 
                          verbose=FALSE, BPPARAM=BPPARAM, 
                          nthreads=nthreads)
  off <- rs2 - xs + 1L
  len <- re2 - rs2 + 1L
  # The bias of a position is only informative if the sequence is known around
  # it: a position is valid if there is no unknown base (N, or beyond the 
  # sequence's end) within 9 bp of it, i.e. in either of the two 10-mers.
  # Regions with more than `maxNFraction` of unknown bases are not scored.
  res <- vapply(seq_along(b), function(i){
    known <- charToRaw(as.character(sq[[i]])) %in% charToRaw("ACGTacgt")
    n <- length(known)
    # padded so that missing flanks count as unknown
    cu <- c(0L, cumsum(!c(rep(FALSE, 9L), known, rep(FALSE, 9L))))
    nunk <- cu[seq_len(n)+19L] - cu[seq_len(n)]  # unknown within +/-9 bp
    idx <- seq(off[i], length.out=len[i])
    nf <- (sum(!known[idx]) + (width(regions)[ok][i] - len[i])) /
      width(regions)[ok][i]
    na <- c(rep(NA_real_, length(cols)), nf)
    bi <- b[[i]][idx]
    valid <- nunk[idx]==0L
    v <- bi[valid]
    if(nf > maxNFraction || length(v)==0L) return(na)
    summ <- function(v) unlist(lapply(unique(method), function(m){
      switch(m, mean=log2(mean(v)), geometric=mean(log2(v)), max=log2(max(v)),
             quantile=log2(quantile(v, q, names=FALSE)))
    }))
    if(is.null(borderWidth)) return(c(summ(v), nf))
    # only the first and last `borderWidth` positions of the region are used
    w <- as.integer(borderWidth)
    if(length(idx) < 2L*w) return(na)
    vl <- bi[seq_len(w)][valid[seq_len(w)]]
    vr <- bi[length(idx)-w+seq_len(w)][valid[length(idx)-w+seq_len(w)]]
    if(length(vl)==0L || length(vr)==0L) return(na)
    sl <- summ(vl); sr <- summ(vr)
    # sum: expected counts add up across borders; product: both insertions are needed
    c(if(borderCombine=="sum") log2((2^sl + 2^sr)/2) else (sl + sr)/2, nf)
  }, numeric(length(cols)+1L))
  res <- matrix(res, ncol=length(b))
  out[ok,] <- t(res[seq_along(cols),,drop=FALSE])
  nFrac[ok] <- res[length(cols)+1L,]
  if(verbose && any(is.na(out[ok,1]))) 
    message(sum(is.na(out[ok,1])),
            " regions were not scored (too many unknown bases).")
  fin(out)
}
