#' getDummyCuts
#'
#' Simulates a small dataset to illustrate (and test) the functions of the
#' package: a random genome in which a motif has been inserted at many
#' locations, accessible chromatin around the motif (with a footprint on the
#' motif itself), and the Tn5 cleavages (5' ends of the reads) that would be
#' observed, which follow the Tn5 bias on top of that accessibility.
#'
#' The cleavages are drawn from a Poisson distribution, with a rate that is
#' the product of the accessibility and of the bias of each strand (see
#' \code{\link{getSequenceTn5Bias}} with `shift=FALSE`) raised to the power
#' `scale`. The random number generator is used, so call \code{set.seed}
#' beforehand for reproducibility.
#'
#' @param genomeSize The size of the (single-sequence) genome, in bp.
#' @param nMotifs The number of motif matches to insert (they are placed on a
#'   grid, so that they do not overlap).
#' @param motif The motif sequence to insert.
#' @param scale The strength of the bias, i.e. the bias used to simulate the
#'   cleavages is `bias^scale` (see \code{\link{estimateBiasScale}}).
#' @param nFragments The number of dummy fragments to generate.
#' @param bias An optional 10-mer bias table (see \code{\link{getTn5Bias}}).
#'
#' @return A list with the following elements:
#' \describe{
#'  \item{`genome`}{ A \code{\link[Rsamtools]{FaFile}} (stored in a temporary
#'   file) of the simulated genome, which has a single sequence, "chrT".}
#'  \item{`regions`}{ A \code{GRanges} with the center of each motif match.}
#'  \item{`cuts`}{ A \code{GRanges} of width-1 cleavage sites (5' ends of reads
#'   on each strand, i.e. unshifted), as accepted by
#'   \code{\link{insertionProfiles}} and \code{\link{estimateBiasScale}}.}
#'  \item{`fragments`}{ A \code{GRanges} of dummy fragments, whose start and
#'   end are the (1-based) positions of the two insertion sites, as accepted by
#'   \code{\link{getFragmentEndBias}}.}
#'  \item{`scale`}{ The scale used for the simulation.}
#' }
#' @export
#' @importFrom stats rpois
#' @importFrom GenomeInfoDb Seqinfo
#' @importFrom Biostrings writeXStringSet DNAStringSet
#' @importFrom Rsamtools indexFa FaFile
#' @examples
#' set.seed(1)
#' d <- getDummyCuts(genomeSize=20000L, nMotifs=100L)
#' names(d)
#' d$cuts
getDummyCuts <- function(genomeSize=100000L, nMotifs=1500L,
                               motif="TGACTCA", scale=1.5, nFragments=500L,
                               bias=NULL){
  genomeSize <- as.integer(genomeSize)
  nMotifs <- as.integer(nMotifs)
  stopifnot(is.character(motif), length(motif)==1, nchar(motif)>=1,
            grepl("^[ACGT]+$", motif), is.numeric(scale), length(scale)==1,
            genomeSize >= 1000L)
  flank <- 60L # half-width of the accessible region around each motif
  margin <- 200L # no motif within this distance of the sequence ends
  ml <- nchar(motif)
  slots <- (genomeSize - 2L*margin) %/% (2L*ml)
  if(nMotifs > slots) 
    stop("Too many motifs for this genome size (at most ", slots, ").")
  if(is.null(bias)) bias <- getTn5Bias()

  # random genome, with the motif inserted
  chr <- paste(sample(c("A","C","G","T"), genomeSize, replace=TRUE),
               collapse="")
  # random positions, without overlap between the motifs
  starts <- integer(0)
  while(length(starts) < nMotifs){
    starts <- sort(unique(c(starts, sample(margin:(genomeSize-margin-ml), 
                                           nMotifs - length(starts)))))
    starts <- starts[c(TRUE, diff(starts) > ml)]
  }
  for(p in starts) substr(chr, p, p+nchar(motif)-1L) <- motif
  centers <- starts + nchar(motif) %/% 2L
  fa <- tempfile(fileext=".fa")
  writeXStringSet(DNAStringSet(c(chrT=chr)), fa)
  indexFa(fa)
  si <- Seqinfo("chrT", genomeSize)

  # accessibility around the motifs, with a footprint on the motif itself
  access <- rep(0.1, genomeSize)
  for(p in centers){
    r <- (p-flank):(p+flank)
    access[r] <- access[r] + 0.3*ifelse(abs(r-p) <= nchar(motif) %/% 2L,
                                        0.3, 1)
  }

  # cleavages: bias of the 5' end of the reads on each strand (unshifted)
  sim <- function(complement, strand){
    b <- as.numeric(getSequenceTn5Bias(chr, bias=bias, shift=FALSE,
                                       complement=complement,
                                       verbose=FALSE)[[1]])^scale
    n <- rpois(genomeSize, access * b / mean(b))
    GRanges("chrT", IRanges(rep(seq_len(genomeSize), n), width=1),
            strand=strand, seqinfo=si)
  }
  cuts <- c(sim(FALSE, "+"), sim(TRUE, "-"))

  # fragments (start and end are insertion sites)
  fst <- sample.int(genomeSize - 400L, nFragments)
  fragments <- GRanges("chrT", IRanges(fst, fst + sample(40:300, nFragments,
                                                         replace=TRUE)),
                       seqinfo=si)
  list(genome=FaFile(fa),
       regions=GRanges("chrT", IRanges(centers, width=1), strand="+",
                       seqinfo=si),
       cuts=cuts, fragments=fragments, scale=scale)
}
