bias <- getTn5Bias()

test_that("kmer table construction works", {
  expect_false(any(is.na(bias$bias)))
})

test_that("bias estimation works", {
  seq <- "ACGTCGCGACGTTTGCATATACGGCGCA"
  seqbias <- getSequenceTn5Bias(seq, bias=bias, verbose=FALSE)
  expect_true(is(seqbias, "NumericList"))
  expect_false(any(is.na(seqbias[[1]])))
  expect_equal(length(seqbias[[1]]), nchar(seq))
})

test_that("some extra params works", {
  seq <- Biostrings::DNAString("ACGTCGCGACGTTTGCATATACGGCGCA")
  seqbias <- getSequenceTn5Bias(seq, bias=bias, shift=FALSE,
                                complement=TRUE, asInteger=TRUE)
  expect_true(is(seqbias, "IntegerList"))
  expect_false(any(is.na(seqbias[[1]])))
  expect_equal(length(seqbias[[1]]), length(seq))
})

test_that("bias matches a direct implementation of SELMA", {
  set.seed(1)
  s <- paste(sample(c("A","C","G","T"), 200, replace=TRUE), collapse="")
  lb <- setNames(log2(bias$bias), bias$kmer)
  rc <- function(x) as.character(Biostrings::reverseComplement(Biostrings::DNAString(x)))
  sb <- function(a, l=10) substr(s, a, a+l-1)
  # cuts at 1-based position p (g=p-1 0-based)
  plus <- function(p) sqrt(2^lb[sb(p-5)] * 2^lb[rc(sb(p+4))])
  minus <- function(p) sqrt(2^lb[rc(sb(p-4))] * 2^lb[sb(p-13)])
  pos <- 30:150
  f <- function(...) as.numeric(getSequenceTn5Bias(s, bias=bias, verbose=FALSE, ...)[[1]])
  expect_equal(f(shift=FALSE)[pos], unname(sapply(pos, plus)))
  expect_equal(f(shift=FALSE, complement=TRUE)[pos], unname(sapply(pos, minus)))
  expect_equal(f()[pos], unname(sapply(pos, function(p) plus(p-4))))
  # both strands are the same once shifted
  expect_equal(f()[pos], unname(sapply(pos, function(p) minus(p+4))))
})

test_that("FaFile input works", {
  set.seed(2)
  seqs <- Biostrings::DNAStringSet(c(a=paste(sample(c("A","C","G","T"), 100, TRUE), collapse=""),
                                     b=paste(sample(c("A","C","G","T"), 60, TRUE), collapse="")))
  f <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(seqs, f)
  Rsamtools::indexFa(f)
  expect_equal(getSequenceTn5Bias(Rsamtools::FaFile(f), bias=bias, verbose=FALSE),
               getSequenceTn5Bias(seqs, bias=bias, verbose=FALSE))
})

test_that("scale amplifies the bias and can be estimated", {
  set.seed(3)
  s <- paste(sample(c("A","C","G","T"), 30000, replace=TRUE), collapse="")
  b1 <- getSequenceTn5Bias(s, bias=bias, verbose=FALSE)
  b2 <- getSequenceTn5Bias(s, bias=bias, verbose=FALSE, scale=1.7)
  expect_equal(log2(as.numeric(b2[[1]])), 1.7*log2(as.numeric(b1[[1]])))
  p <- log2(as.numeric(b2[[1]]))
  y <- rpois(length(p), 0.5 * 2^p / mean(2^p))
  est <- estimateBiasScale(list(seq1=y), b1, minCount=10)
  expect_lt(abs(est$scale - 1.7), 0.15)
  # integer-encoded bias gives the same result
  b1i <- getSequenceTn5Bias(s, bias=bias, verbose=FALSE, asInteger=TRUE)
  expect_lt(abs(estimateBiasScale(list(seq1=y), b1i, minCount=10)$scale - est$scale), 0.05)
  expect_error(estimateBiasScale(list(seq1=y[1:100]), b1i[1], minCount=10))
})

test_that("insertionProfiles works across strands, samples and input types", {
  library(GenomicRanges)
  set.seed(4)
  chr <- paste(sample(c("A","C","G","T"), 5000, replace=TRUE), collapse="")
  f <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(c(chrT=chr)), f)
  Rsamtools::indexFa(f); fa <- Rsamtools::FaFile(f)
  mkcuts <- function(n){
    GRanges("chrT", IRanges(sample(1000:4000, n, replace=TRUE), width=1),
            strand=sample(c("+","-"), n, replace=TRUE))
  }
  s1 <- mkcuts(20000); s2 <- mkcuts(5000)
  regs <- GRanges("chrT", IRanges(c(1500, 2500, 3500), width=1), strand="+")
  r <- insertionProfiles(regs, list(a=s1, b=s2), fa, flank=50, 
                         scale=c(a=1, b=1.5), bias=bias, melt=FALSE, verbose=FALSE)
  expect_equal(dim(r$raw), c(101, 2, 2))
  expect_equal(dimnames(r$raw)$sample, c("a","b"))
  expect_equal(r$nRegions, 3)
  # raw counts are consistent with the cuts
  tot <- sum(r$raw[,,"a"])
  expect_equal(tot, sum(overlapsAny(s1, resize(regs, 101, fix="center"), ignore.strand=TRUE)))
  # corrected = raw/bias for a single region
  r1 <- insertionProfiles(regs[1], list(a=s1), fa, flank=50, bias=bias, melt=FALSE, verbose=FALSE)
  bp <- as.numeric(getSequenceTn5Bias(chr, bias=bias, shift=FALSE, verbose=FALSE)[[1]])
  rawp <- r1$raw[,"+","a"]
  expect_equal(unname(r1$corrected[,"+","a"]), unname(rawp/bp[1450:1550]))
  # every region has its own bias (sequence names are duplicated)
  r3 <- insertionProfiles(regs[3], list(a=s1), fa, flank=50, bias=bias, melt=FALSE, verbose=FALSE)
  expect_equal(unname(r3$corrected[,"+","a"]), 
               unname(r3$raw[,"+","a"]/bp[3450:3550]))
  expect_equal(unname(r$bias[,"+"]), 
               unname(rowMeans(sapply(c(1500,2500,3500), function(p) bp[(p-50):(p+50)]))))
  # negative-strand region: reversed and strand-swapped
  rneg <- insertionProfiles(regs[1], list(a=s1), fa, flank=50, bias=bias, melt=FALSE, verbose=FALSE)
  regn <- regs[1]; strand(regn) <- "-"
  rn <- insertionProfiles(regn, list(a=s1), fa, flank=50, bias=bias, melt=FALSE, verbose=FALSE)
  expect_equal(unname(rn$raw[,"+","a"]), rev(unname(rneg$raw[,"-","a"])))
  expect_equal(unname(rn$corrected[,"-","a"]), rev(unname(rneg$corrected[,"+","a"])))
  # fragment file input is equivalent
  fr <- tempfile(fileext=".bed")
  set.seed(5)
  st <- sample(1000:3900, 3000, replace=TRUE); en <- st + sample(40:200, 3000, replace=TRUE)
  d <- data.frame("chrT", st-1L, en, "bc", 1L)
  d <- d[order(d[,2]),]
  write.table(d, fr, sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
  gz <- Rsamtools::bgzip(fr, overwrite=TRUE); Rsamtools::indexTabix(gz, format="bed")
  cuts <- c(GRanges("chrT", IRanges(st, width=1), strand="+"),
            GRanges("chrT", IRanges(en, width=1), strand="-"))
  ra <- insertionProfiles(regs, list(a=gz), fa, flank=50, bias=bias, melt=FALSE, verbose=FALSE)
  rb <- insertionProfiles(regs, list(a=cuts), fa, flank=50, bias=bias, melt=FALSE, verbose=FALSE)
  expect_equal(ra$raw, rb$raw)
  # out-of-bounds regions are dropped
  expect_equal(insertionProfiles(c(regs, GRanges("chrT", IRanges(10, width=1))), 
                                 list(a=cuts), fa, flank=50, bias=bias,
                                 melt=FALSE, verbose=FALSE)$nRegions, 3)
  # long-format output
  m <- insertionProfiles(regs, list(a=s1, b=s2), fa, flank=50, 
                         scale=c(a=1, b=1.5), bias=bias, verbose=FALSE)
  expect_equal(names(m), c("position","sample","track","strand","value"))
  expect_equal(levels(m$track), c("raw","bias","corrected"))
  expect_equal(nrow(m), 101*2*2*2 + 101*2)
  expect_equal(attr(m, "nRegions"), 3)
  expect_equal(m$value[m$track=="raw" & m$sample=="a" & m$strand=="+"], 
               unname(r$raw[,"+","a"]))
  expect_true(all(is.na(m$sample[m$track=="bias"])))
})

# the score(s) of getRegionTn5Bias
rb <- function(..., col="tn5bias_mean"){
  r <- getRegionTn5Bias(...)
  stopifnot(is(r, "GRanges"))
  unname(S4Vectors::mcols(r)[[col]])
}

test_that("getRegionTn5Bias works", {
  library(GenomicRanges)
  set.seed(6)
  chr <- paste(sample(c("A","C","G","T"), 3000, replace=TRUE), collapse="")
  f <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(c(chrT=chr)), f)
  Rsamtools::indexFa(f); fa <- Rsamtools::FaFile(f)
  regs <- GRanges(c("chrT","chrT","chrT","chrX"), 
                  IRanges(c(500, 1000, 2950, 10), width=c(100, 300, 200, 50)))
  b <- as.numeric(getSequenceTn5Bias(chr, bias=bias, verbose=FALSE)[[1]])
  full <- getRegionTn5Bias(regs, fa, bias=bias, verbose=FALSE)
  expect_equal(granges(full), granges(regs))
  expect_equal(colnames(mcols(full)), c("tn5bias_mean","tn5bias_nFrac"))
  expect_equal(full$tn5bias_nFrac[1:2], c(0,0))
  expect_true(is.na(full$tn5bias_nFrac[4]))
  r <- full$tn5bias_mean
  expect_equal(r[1], mean(b[500:599]))
  expect_equal(r[2], mean(b[1000:1299]))
  # edge: positions without a full flank are ignored (no padding bias of 1)
  r3 <- rb(regs[3], fa, bias=bias, maxNFraction=1, verbose=FALSE)
  expect_equal(r3, mean(b[2950:2991]))
  expect_true(is.na(r[3]))  # 75% of the region is outside the sequence
  expect_true(is.na(r[4]))
  expect_equal(rb(regs[1:2], fa, bias=bias, method="geometric", 
                                log2=TRUE, verbose=FALSE, col="tn5bias_geometric"),
               c(mean(log2(b[500:599])), mean(log2(b[1000:1299]))))
  expect_equal(rb(regs[1], fa, bias=bias, scale=2, 
                                method="geometric", log2=TRUE, verbose=FALSE, col="tn5bias_geometric"),
               2*mean(log2(b[500:599])))
})

test_that("getRegionTn5Bias supports several scores", {
  set.seed(7)
  chr <- paste(sample(c("A","C","G","T"), 2000, replace=TRUE), collapse="")
  f <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(c(chrT=chr)), f)
  Rsamtools::indexFa(f); fa <- Rsamtools::FaFile(f)
  regs <- GenomicRanges::GRanges("chrT", IRanges::IRanges(c(300, 900), width=300))
  b <- as.numeric(getSequenceTn5Bias(chr, bias=bias, verbose=FALSE)[[1]])
  r <- getRegionTn5Bias(regs, fa, bias=bias, method=c("mean","max","quantile"), 
                        q=c(0.9,0.98), verbose=FALSE)
  expect_equal(colnames(mcols(r)), paste0("tn5bias_", c("mean","max","quantile_0.9",
                                                   "quantile_0.98","nFrac")))
  expect_equal(r$tn5bias_max[1], max(b[300:599]))
  expect_equal(r$tn5bias_quantile_0.98[2], unname(quantile(b[900:1199], 0.98)))
  expect_equal(r$tn5bias_mean, rb(regs, fa, bias=bias, verbose=FALSE))
})

test_that("unknown bases are handled", {
  set.seed(8)
  chr <- paste(sample(c("A","C","G","T"), 2000, replace=TRUE), collapse="")
  substr(chr, 1000, 1049) <- strrep("N", 50)
  f <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(c(chrT=chr)), f)
  Rsamtools::indexFa(f); fa <- Rsamtools::FaFile(f)
  regs <- GenomicRanges::GRanges("chrT", IRanges::IRanges(c(900, 1000, 1500, 1020), 
                                                          width=c(300, 100, 200, 20)))
  b <- as.numeric(getSequenceTn5Bias(chr, bias=bias, verbose=FALSE)[[1]])
  r <- rb(regs, fa, bias=bias, verbose=FALSE)
  expect_true(all(is.na(r[c(2,4)])))            # (almost) all N
  expect_false(is.na(r[3]))
  # 900-1199: N at 1000-1049 (n=50, 17%): not scored with the default, 
  expect_true(is.na(r[1]))
  # ... but scored if allowed, excluding positions within 9bp of an N
  r2 <- rb(regs[1], fa, bias=bias, maxNFraction=0.5, verbose=FALSE)
  valid <- setdiff(900:1199, 991:1058)
  expect_equal(r2, mean(b[valid]))
  expect_equal(r[3], mean(b[1500:1699]))
})

test_that("scaleBias is equivalent to scaling at computation", {
  s <- "ACGTACGTAGCTAGCTAGCTAGCTAGCATCGATCGATCGATTTGACCGATAGCG"
  b <- getSequenceTn5Bias(s, bias=bias, verbose=FALSE)
  expect_equal(scaleBias(b, 1.5), 
               getSequenceTn5Bias(s, bias=bias, scale=1.5, verbose=FALSE))
  bi <- getSequenceTn5Bias(s, bias=bias, verbose=FALSE, asInteger=TRUE)
  expect_true(is(scaleBias(bi, 1.5), "IntegerList"))
  expect_equal(as.numeric(scaleBias(bi, 1.5)[[1]]), 
               as.numeric(getSequenceTn5Bias(s, bias=bias, scale=1.5, verbose=FALSE,
                                             asInteger=TRUE)[[1]]), tolerance=1/100*2)
  expect_equal(scaleBias(c(1,2,4), 2), c(1,4,16))
  expect_equal(scaleBias(c(100L,-50L), 1.5), c(150L,-75L))
})

test_that("border windows work", {
  set.seed(9)
  chr <- paste(sample(c("A","C","G","T"), 3000, replace=TRUE), collapse="")
  f <- tempfile(fileext=".fa")
  Biostrings::writeXStringSet(Biostrings::DNAStringSet(c(chrT=chr)), f)
  Rsamtools::indexFa(f); fa <- Rsamtools::FaFile(f)
  regs <- GenomicRanges::GRanges("chrT", IRanges::IRanges(1000, width=300))
  b <- as.numeric(getSequenceTn5Bias(chr, bias=bias, verbose=FALSE)[[1]])
  L <- b[1000:1004]; R <- b[1295:1299]
  g <- function(..., col="tn5bias_mean") rb(regs, fa, col=col, bias=bias, borderWidth=5, verbose=FALSE, ...)
  expect_equal(g(method="max", col="tn5bias_max"), (max(L)+max(R))/2)
  expect_equal(g(method="max", borderCombine="product", col="tn5bias_max"), sqrt(max(L)*max(R)))
  expect_equal(g(method="mean"), (mean(L)+mean(R))/2)
  expect_equal(g(method="max", log2=TRUE, col="tn5bias_max"), log2((max(L)+max(R))/2))
  expect_true(is.na(rb(regs, fa, bias=bias, borderWidth=200, verbose=FALSE)))
  # scale applies to the bias before summarizing
  expect_equal(rb(regs, fa, bias=bias, borderWidth=5, method="mean", 
                                scale=2, verbose=FALSE), (mean(L^2)+mean(R^2))/2)
})

test_that("duplicated sequence names are handled", {
  x <- Biostrings::DNAStringSet(c(a="ACGTACGTAGCTAGCTAGCTAGCTAGCATCGATCGAT", 
                                  a="TTGACCGATAGCGCGCTATATCGGCGATATCGCGATA"))
  b <- getSequenceTn5Bias(x, bias=bias, verbose=FALSE)
  b2 <- getSequenceTn5Bias(x[2], bias=bias, verbose=FALSE)
  expect_equal(as.numeric(b[[2]]), as.numeric(b2[[1]]))
})

test_that("estimateBiasScale works from a BAM file", {
  set.seed(7)
  chr <- paste(sample(c("A","C","G","T"), 30000, replace=TRUE), collapse="")
  fa <- tempfile(fileext=".fa"); writeLines(c(">chrT", chr), fa); Rsamtools::indexFa(fa)
  fa <- Rsamtools::FaFile(fa)
  b <- getSequenceTn5Bias(chr, verbose=FALSE)[[1]]
  # insertions drawn from a bias of strength 1.5; reads placed so that the 
  # shifted insertion is at position i (+ reads start at i-4, - reads end at i+4)
  w <- as.numeric(b)^1.5
  ins <- sample(seq_along(w), 60000, replace=TRUE, prob=w)
  ins <- ins[ins > 40 & ins < 29960]
  isp <- runif(length(ins)) < 0.5
  rl <- 30L
  st <- ifelse(isp, ins-4L, ins+4L-rl+1L)
  sam <- c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chrT\tLN:30000",
           paste(paste0("r", seq_along(st)), ifelse(isp, 0L, 16L), "chrT", st, 60, 
                 paste0(rl, "M"), "*", 0, 0, strrep("A", rl), strrep("I", rl), 
                 sep="\t")[order(st)])
  sf <- tempfile(fileext=".sam"); writeLines(sam, sf)
  bam <- Rsamtools::asBam(sf, tempfile(), overwrite=TRUE)
  e <- estimateBiasScale(bam, genome=fa, minCount=10, windowSize=300)
  expect_lt(abs(e$scale - 1.5), 0.15)
  # equivalent to list input
  x <- list(chrT=tabulate(ins, nbins=30000))
  e2 <- estimateBiasScale(x, list(chrT=b), minCount=10, windowSize=300)
  expect_equal(e$scale, e2$scale, tolerance=0.05)
  expect_error(estimateBiasScale(bam, minCount=10), "genome")
  expect_error(estimateBiasScale(bam, genome=fa, seqs="chrX"), "without reads")
})

test_that("insertionProfiles estimates the scale when scale=NULL", {
  set.seed(3)
  chr <- paste(sample(c("A","C","G","T"), 30000, replace=TRUE), collapse="")
  fa <- tempfile(fileext=".fa"); writeLines(c(">chrT", chr), fa); Rsamtools::indexFa(fa)
  fa <- Rsamtools::FaFile(fa)
  b <- getSequenceTn5Bias(chr, verbose=FALSE)[[1]]
  ins <- sample(30000, 60000, replace=TRUE, prob=as.numeric(b)^1.5)
  ins <- ins[ins > 40 & ins < 29960]
  isp <- runif(length(ins)) < 0.5
  cuts <- GRanges("chrT", IRanges(ifelse(isp, ins-4L, ins+4L), width=1), 
                  strand=ifelse(isp, "+", "-"))
  regs <- GRanges("chrT", IRanges(c(5000, 15000), width=1), strand="+")
  r <- insertionProfiles(regs, list(a=cuts), fa, flank=50, scale=NULL, melt=FALSE,
                         scaleArgs=list(minCount=10, windowSize=300), verbose=FALSE)
  expect_lt(abs(r$scale[["a"]] - 1.5), 0.15)
  e <- estimateBiasScale(cuts, genome=fa, minCount=10, windowSize=300)
  expect_equal(r$scale[["a"]], e$scale)
})

test_that("getFragmentEndBias returns the shifted bias at fragment ends", {
  set.seed(11)
  chr <- paste(sample(c("A","C","G","T"), 5000, replace=TRUE), collapse="")
  fa <- tempfile(fileext=".fa"); writeLines(c(">chr1", chr), fa); Rsamtools::indexFa(fa)
  fa <- Rsamtools::FaFile(fa)
  b <- as.numeric(getSequenceTn5Bias(chr, shift=TRUE, verbose=FALSE)[[1]])
  st <- sort(sample(100:4500, 200)); en <- st + sample(40:300, 200, replace=TRUE)
  # fragment file (named "1", genome "chr1"; 0-based starts)
  d <- data.frame("1", st-1L, en, paste0("bc", seq_along(st)), 1L)
  fr <- tempfile(fileext=".bed")
  write.table(d, fr, sep="\t", quote=FALSE, row.names=FALSE, col.names=FALSE)
  gz <- Rsamtools::bgzip(fr, overwrite=TRUE); Rsamtools::indexTabix(gz, format="bed")
  r <- getFragmentEndBias(gz, fa, verbose=FALSE)
  expect_s4_class(r, "GRanges")
  expect_equal(length(r), 200)
  expect_equal(start(r), st)
  expect_equal(end(r), en)
  expect_equal(colnames(mcols(r)), c("barcode","bias_start","bias_end"))
  expect_equal(r$bias_start, b[st], tolerance=0.01)
  expect_equal(r$bias_end, b[en], tolerance=0.01)
  # log2 and scale
  r2 <- getFragmentEndBias(gz, fa, scale=1.5, log2=TRUE, verbose=FALSE)
  expect_equal(r2$bias_start, 1.5*log2(b[st]), tolerance=0.02)
  # GRanges input keeps order and adds columns; out-of-range ends give NA
  g <- GRanges("chr1", IRanges(c(st[1], 10, st[2]), c(en[1], 6000, en[2])))
  rg <- getFragmentEndBias(g, fa, verbose=FALSE)
  expect_s4_class(rg, "GRanges")
  expect_equal(rg$bias_start, b[c(st[1], 10, st[2])], tolerance=0.01)
  expect_true(is.na(rg$bias_end[2]))
  expect_equal(rg$bias_end[3], b[en[2]], tolerance=0.01)
  expect_error(getFragmentEndBias(GRanges("chrX", IRanges(1, 10)), fa, verbose=FALSE))
  # data.frame output
  df <- getFragmentEndBias(gz, fa, asGRanges=FALSE, verbose=FALSE)
  expect_s3_class(df, "data.frame")
  expect_equal(colnames(df), c("seqnames","start","end","barcode","bias_start","bias_end"))
  expect_equal(df$start, start(r)); expect_equal(df$end, end(r))
  expect_equal(df$bias_start, r$bias_start)
  dg <- getFragmentEndBias(g, fa, asGRanges=FALSE, verbose=FALSE)
  expect_s3_class(dg, "data.frame")
  expect_equal(dg$bias_end, rg$bias_end)
  expect_equal(dg$start, start(g))
})

test_that("the cached reverse-complement map is correct", {
  km <- tn5bias:::.sortedKmers()
  expect_equal(km, sort(km, method="radix"))
  expect_equal(length(km), 4^10)
  rc <- as.character(Biostrings::reverseComplement(Biostrings::DNAStringSet(km)))
  expect_equal(tn5bias:::.rcMap(), match(rc, km) - 1L)
  expect_identical(tn5bias:::.rcMap(), tn5bias:::.rcMap())
})

test_that("BPPARAM and nthreads give the same results", {
  set.seed(12)
  x <- Biostrings::DNAStringSet(vapply(1:30, function(i) 
    paste(sample(c("A","C","G","T"), 100, replace=TRUE), collapse=""), 
    character(1)))
  names(x) <- paste0("s", 1:30)
  r0 <- getSequenceTn5Bias(x, bias=bias, verbose=FALSE)
  r1 <- getSequenceTn5Bias(x, bias=bias, verbose=FALSE, nthreads=2L)
  r2 <- getSequenceTn5Bias(x, bias=bias, verbose=FALSE, 
                           BPPARAM=BiocParallel::SnowParam(2))
  expect_equal(r0, r1)
  expect_equal(r0, r2)
  # propagated by the region-level functions
  d <- getDummyCuts(genomeSize=20000L, nMotifs=50L)
  g0 <- getRegionTn5Bias(d$regions, d$genome, bias=bias, verbose=FALSE)
  g1 <- getRegionTn5Bias(d$regions, d$genome, bias=bias, verbose=FALSE, nthreads=2L)
  g2 <- getRegionTn5Bias(d$regions, d$genome, bias=bias, verbose=FALSE,
                         BPPARAM=BiocParallel::SnowParam(2))
  expect_equal(g0, g1); expect_equal(g0, g2)
  i0 <- insertionProfiles(d$regions, list(a=d$cuts), d$genome, flank=20, bias=bias,
                          verbose=FALSE)
  i1 <- insertionProfiles(d$regions, list(a=d$cuts), d$genome, flank=20, bias=bias,
                          verbose=FALSE, nthreads=2L)
  expect_equal(i0, i1)
  expect_error(getSequenceTn5Bias(x, bias=bias, BPPARAM=2))
  expect_error(getSequenceTn5Bias(x, bias=bias, nthreads=BiocParallel::SerialParam()))
})

test_that("getDummyCuts simulates a usable dataset", {
  set.seed(13)
  d <- getDummyCuts(genomeSize=100000L, nMotifs=500L, scale=1.5)
  expect_equal(names(d), c("genome","regions","cuts","fragments","scale"))
  expect_s4_class(d$genome, "FaFile")
  expect_equal(length(d$regions), 500)
  expect_equal(sum(GenomeInfoDb::seqlengths(d$cuts)), 100000)
  expect_true(all(as.character(strand(d$cuts)) %in% c("+","-")))
  expect_true(all(width(d$cuts)==1))
  expect_true(all(width(d$fragments) >= 41))
  # the motif is at the regions
  sq <- as.character(Rsamtools::scanFa(d$genome, resize(d$regions, 7, fix="center")))
  expect_true(all(sq=="TGACTCA"))
  # the scale of the bias can be recovered
  est <- estimateBiasScale(d$cuts, genome=d$genome, kmerBias=bias, minCount=10)
  expect_lt(abs(est$scale - 1.5), 0.15)
  # and other functions can use it
  p <- insertionProfiles(d$regions, c(a=d$cuts), d$genome, flank=20, scale=1.5, 
                         bias=bias, verbose=FALSE)
  expect_equal(attr(p, "nRegions"), 500)
  fb <- getFragmentEndBias(d$fragments, d$genome, bias=bias, verbose=FALSE)
  expect_s4_class(fb, "GRanges")
  expect_false(anyNA(fb$bias_start))
  expect_error(getDummyCuts(nMotifs=1e6))
})
