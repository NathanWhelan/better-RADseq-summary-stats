###############################################################################
#
#  inst/sims/allele_turnover_founder.R -- what does allele_turnover() measure,
#  and is the haplotype VCF or the SNP VCF better for it?
#
#  allele_turnover() reports Baselga's (2010) beta_sim (turnover) and
#  beta_sne (nestedness-resultant dissimilarity), and Diniz-Filho et al.'s
#  (2012) T = 100 beta_sim / beta_sor, the share of the difference that is
#  turnover. T is 100 when two populations have the same rarefied richness
#  and 0 when one's alleles are a subset of the other's. There is no
#  standard error, as in those papers.
#
#  THE QUESTIONS.
#    1. Behavior: which histories give a low T? A founder population and
#       its source should; two samples of one population and two equal
#       sister populations should not. Other histories that give one
#       population fewer alleles (small size, gene flow into it from a small
#       population, pooled demes) may look the same, and gene flow from the
#       source may hide a founder event.
#    2. Haplotypes vs SNPs: on the SAME simulated loci, how do the values of
#       the two views differ? Also with genotyping errors, which create
#       false rare haplotypes.
#    3. Spread and bias: how close is the mean estimate to the true value,
#       and how much do estimates vary from repeat to repeat, with new loci
#       AND new individuals in every repeat? Also with inbred individuals and
#       with full-sib families in the sample.
#    4. True values only: how do the values change with g, with the amount
#       of gene flow from the source, and when the richer "population" is two
#       demes pooled? Gene flow from outside into one of two sisters: from a
#       small population, from a large one, or from one carrying alleles the
#       sisters lack. Which sister ends up richer, and what is T?
#    2c. Errors and the other statistics: the package recommends the
#       haplotype VCF for rarefied allelic richness and private alleles. Do
#       errors move T more than they move those? With b and c the rarefied
#       alleles only in population 1 and only in population 2, b - c is the
#       difference in rarefied allelic richness (and in pairwise private
#       alleles), so the comparison is T against b - c on the same records.
#    2b. Errors that differ between populations: genotyping errors, or
#       heterozygotes called homozygous (allele dropout at low depth), in
#       some populations only, as when they were sequenced in a different
#       batch or at lower depth. Can they lower T for a pair with no
#       difference, or hide a founder event? Which VCF is hit harder?
#    5. Groups of sites (group1, group2): does combine = "equal_sites" keep
#       T near 100 for two groups with no real difference when they have
#       different numbers of sites, and does combine = "pool" not? How much
#       does the answer change with the number of sites per group, and with
#       how different a group's own sites are? How close are the estimates to
#       the true values with unequal samples per site and sites missing at
#       many loci, with require_all_sites TRUE and FALSE? How much does the
#       true value depend on which sites were sampled?
#
#  HOW IT IS ANSWERED. Forward Wright-Fisher simulation, base R only.
#    RAD loci. Each locus has 1-5 linked SNPs and no recombination inside the
#      tag. Its haplotypes are built SNP by SNP: each new SNP arises on an
#      existing haplotype (chosen by frequency) and splits it, so haplotypes
#      are nested as on a gene tree and many are rare. This gives the
#      ancestral pool. There is no mutation after that.
#    Populations, all started from the ancestral pool t = 50 generations ago:
#      A     large source, N = 1,000
#      A2    a second, independent sample of A (a pair with no difference)
#      B5, B10, B25
#            founded from A by 5, 10 or 25 individuals, then N = 200
#      B10m  as B10, but receiving 1% migrants from A every generation
#      C     sister of A, N = 1,000, no founder event
#      D     small since the split, N = 100, no founder event
#      E     sister of A, N = 1,000, no founder event, receiving 2% migrants
#            every generation from X, a third population kept at N = 100
#            since the split (X is not sampled). X has lost rare alleles, so
#            the migrants make E POORER than its sister C
#    Drift acts on whole haplotypes. Two views of the same data are built:
#      haplotype view  one record per RAD locus, alleles = haplotypes
#      SNP view        one record per SNP, counted from the haplotypes
#    The "genome" is every locus (and SNP) still variable over the sampled
#    populations at the end. Each repeat samples l_sample of those loci and
#    n_ind diploid individuals per population (A and A2 are separate samples
#    of A), and runs allele_turnover().
#    True values come from the populations' own allele frequencies over the
#    whole genome, with P(allele in g copies) = 1 - (1 - p)^g. That is the
#    value for random-mating, unrelated individuals; with inbred or related
#    individuals the estimate need not match it.
#    Genotyping errors: each sampled gene copy has each of its locus's SNP
#    alleles switched with probability `error`. In the haplotype view this
#    often makes a haplotype that does not exist in any population.
#    Allele dropout: each heterozygous genotype (two different haplotypes)
#    is called homozygous for one of its two haplotypes, chosen at random,
#    with probability `dropout`, as when too few reads cover a locus. The SNP
#    view reads the same calls, so all SNPs of the locus drop together.
#    `error_pops` names the populations that get errors and dropout ("all":
#    every population).
#
#  PARTS (name them on the command line, or run all):
#    main      15 individuals, 2,000 loci, g = 20: questions 1 to 3
#    robust    questions 1 to 3 under other conditions: 8 individuals
#              (g = 16), 500 loci, 20% of individuals missing at each locus,
#              fewer rare haplotypes, genotyping errors (0.2% and 1% per SNP
#              per gene copy), inbred individuals (F about 0.1, varying among
#              individuals), and 5 full-sib families of 3
#    uneven    question 2b: errors or dropout in A2 and B10 only (the other
#              populations are error-free), as when they were sequenced in
#              another batch: 0.2% or 1% of SNP alleles miscalled, or 10% of
#              heterozygotes called homozygous. A-A2 has no real difference;
#              A-B10 is a founder pair
#    errors    question 2c: do genotyping errors move T more than they move
#              the difference in rarefied allelic richness (and in private
#              alleles)? Runs main, errors_low, errors, uneven_errors_low and
#              uneven_errors and, for the founder pair A-B10 and the
#              no-difference pair A-A2, compares T with the richness
#              difference, each as a share of the error-free founder signal
#    truth     question 4 (no sampling). The gene-flow block: C and E are
#              sisters (N = 1,000); E receives a share m (0.5%, 2% or 10%) of
#              its genes each generation from X. X is small (N = 100), large
#              (N = 1,000), or large and carrying alleles the others lack: X
#              split from their ancestor long ago, so at each RAD locus it has
#              one haplotype of its own, made the way ancestral_pool() makes
#              haplotypes
#    groups    question 5: four regions of 3 sites each (N = 200 per site),
#              started from the ancestral pool 50 generations ago, with
#              migration m among the sites of a region (m = 0, and m = 0.02)
#              and none between regions. Regions A and A' and C are alike;
#              region B was founded by 10 individuals, then split into its 3
#              sites; D is one population of N = 200 sampled at 3 sites.
#              Sampled: A1-A3, A4-A6 (A'), C1, B1, B2 and D1-D3; 2,000 loci,
#              g = 16, haplotype view only. Two samplings: 10 individuals per
#              site ("even"), and 20, 12 and 8 individuals at a region's
#              first, second and third site with A1 and B1 untyped at 40% of
#              loci ("uneven", run with require_all_sites TRUE and FALSE).
#              The true value for equal sites is Kalinowski's (2004) formula
#              on the sites' own frequencies, for each number of sites per
#              group; for pooled sites, the sites' frequencies averaged with
#              the sample sizes as weights. Also true values only: two
#              regions with sites of N = 50, 100, 200 and 1,000, sampled 2
#              sites per region in each of the 36 possible ways.
#
#  Run from the package source:
#    Rscript inst/sims/allele_turnover_founder.R [histories] [repeats] [part ...]
#  Default 8 independent histories x 40 sampling repeats per condition, on
#  up to 4 cores (unix): main, robust and truth take about 25 minutes, groups
#  about 30, uneven about 10, errors about 15. With no part named, main, robust and truth
#  run. Needs the package installed.
#
###############################################################################

if (!requireNamespace("RADdiversity", quietly = TRUE)) stop("Install RADdiversity first.")
suppressMessages(library(RADdiversity))
args <- commandArgs(trailingOnly = TRUE)
numbers <- suppressWarnings(as.integer(args))
n_histories <- if (length(args) >= 1 && !is.na(numbers[1])) numbers[1] else 8L
n_repeats <- if (length(args) >= 2 && !is.na(numbers[2])) numbers[2] else 40L
parts <- args[is.na(numbers)]
if (!length(parts)) parts <- c("main", "robust", "truth")
cores <- if (.Platform$OS.type == "unix") min(4L, parallel::detectCores()) else 1L
options(width = 200)

L_GENOME <- 20000L       # RAD loci simulated per history
T_GEN <- 50L             # generations since the split / founding
MAX_SNPS <- 5L
M_FROM_A <- 0.01         # B10m: share of migrants from A per generation
M_FROM_X <- 0.02         # E: share of migrants from X per generation
N_X <- 100L              # size of X, the outside population

## The sampling conditions. share_power: a new haplotype takes
## runif()^share_power of its parent's frequency, so 2 gives many rare
## haplotypes and 1 fewer. error: chance that a gene copy's allele at a SNP
## is switched. sdF: SD of individual inbreeding (mean 0.1; NA = none).
## families: the sample is this many full-sib families (0 = unrelated).
## dropout: chance that a heterozygous genotype is called homozygous.
## error_pops: the populations that get errors and dropout ("all" = every one).
DEFAULT <- list(n_ind = 15L, g = 20L, l_sample = 2000L, missing = 0, share_power = 2,
                error = 0, sdF = NA_real_, families = 0L, dropout = 0, error_pops = "all")
condition <- function(...) utils::modifyList(DEFAULT, list(...))
CONDITIONS <- list(
  main       = condition(),
  small_n    = condition(n_ind = 8L, g = 16L),
  few_loci   = condition(l_sample = 500L),
  missing    = condition(missing = 0.2),
  flat_haps  = condition(share_power = 1),
  errors_low = condition(error = 0.002),
  errors     = condition(error = 0.01),
  inbred     = condition(sdF = 0.1),
  families   = condition(families = 5L))
## Part "uneven": errors or dropout in A2 and B10 only (another sequencing
## batch, or lower depth). Kept out of "robust", whose numbers the help
## pages quote for errors in every population.
UNEVEN_POPS <- c("A2", "B10")
UNEVEN_CONDITIONS <- list(
  uneven_errors_low = condition(error = 0.002, error_pops = UNEVEN_POPS),
  uneven_errors     = condition(error = 0.01, error_pops = UNEVEN_POPS),
  uneven_dropout    = condition(dropout = 0.1, error_pops = UNEVEN_POPS))

## ---------------------------------------------------------------------------
## The ancestral pool: haplotype frequencies and which SNPs each carries
## ---------------------------------------------------------------------------
## freq     L x (MAX_SNPS + 1) haplotype frequencies (unused columns are 0)
## derived  L x (MAX_SNPS + 1) x MAX_SNPS: does haplotype h carry SNP s's
##          derived allele?
## n_snps   SNPs per locus
ancestral_pool <- function(L, share_power) {
  K <- MAX_SNPS + 1L
  n_snps <- sample.int(MAX_SNPS, L, replace = TRUE, prob = c(0.35, 0.25, 0.2, 0.12, 0.08))
  freq <- matrix(0, L, K)
  freq[, 1] <- 1
  derived <- array(FALSE, c(L, K, MAX_SNPS))
  for (s in seq_len(MAX_SNPS)) {
    rows <- which(n_snps >= s)
    ## the haplotype the new SNP arises on, chosen by frequency
    cum <- t(apply(freq[rows, seq_len(s), drop = FALSE], 1, cumsum))
    if (s == 1L) cum <- matrix(cum, ncol = 1)
    u <- stats::runif(length(rows))
    parent <- 1L + rowSums(u > cum[, seq_len(s), drop = FALSE])
    parent <- pmin(parent, s)
    ## the new haplotype takes a share of its parent: often small, so many
    ## haplotypes (and derived SNP alleles) are rare
    share <- stats::runif(length(rows))^share_power
    pf <- freq[cbind(rows, parent)]
    freq[cbind(rows, s + 1L)] <- pf * share
    freq[cbind(rows, parent)] <- pf * (1 - share)
    for (j in seq_len(MAX_SNPS)) derived[cbind(rows, s + 1L, j)] <- derived[cbind(rows, parent, j)]
    derived[cbind(rows, s + 1L, s)] <- TRUE
  }
  list(freq = freq, derived = derived, n_snps = n_snps)
}

## ---------------------------------------------------------------------------
## Drift and migration
## ---------------------------------------------------------------------------
## One generation for all loci at once: `copies` gene copies drawn from
## `freq` (multinomial, as successive binomials). Returns the new frequencies.
draw_copies <- function(freq, copies) {
  out <- matrix(0, nrow(freq), ncol(freq))
  left <- rep(copies, nrow(freq))
  rest <- rep(1, nrow(freq))
  for (k in seq_len(ncol(freq) - 1L)) {
    p <- ifelse(rest > 1e-12, pmin(1, freq[, k] / rest), 0)
    out[, k] <- stats::rbinom(nrow(freq), left, p)
    left <- left - out[, k]
    rest <- rest - freq[, k]
  }
  out[, ncol(freq)] <- left
  out / copies
}
drift <- function(freq, N, t) {
  for (i in seq_len(t)) freq <- draw_copies(freq, 2L * N)
  freq
}
## The frequencies of a population of size N over the T_GEN generations:
## element i is its state at the START of generation i.
path_of <- function(P0, N) {
  out <- vector("list", T_GEN + 1L)
  out[[1]] <- P0
  for (i in seq_len(T_GEN)) out[[i + 1L]] <- draw_copies(out[[i]], 2L * N)
  out
}
## A population of size N, started from `start`, that receives a share m of
## its genes each generation from a source whose states are `source_path`.
with_migrants <- function(start, N, m, source_path) {
  f <- start
  for (i in seq_len(T_GEN)) f <- draw_copies((1 - m) * f + m * source_path[[i]], 2L * N)
  f
}

## One history: the populations' final haplotype frequencies.
simulate_history <- function(cond) {
  pool <- ancestral_pool(L_GENOME, cond$share_power)
  P0 <- pool$freq
  A_path <- path_of(P0, 1000L)
  X_path <- path_of(P0, N_X)
  founded <- function(F, m = 0) with_migrants(draw_copies(P0, 2L * F), 200L, m, A_path)
  A <- A_path[[T_GEN + 1L]]
  pops <- list(A = A, A2 = A, B5 = founded(5L), B10 = founded(10L), B25 = founded(25L),
               B10m = founded(10L, M_FROM_A), C = drift(P0, 1000L, T_GEN),
               D = drift(P0, 100L, T_GEN), E = with_migrants(P0, 1000L, M_FROM_X, X_path))
  list(pool = pool, pops = pops)
}

## SNP frequencies (L x MAX_SNPS, derived allele) from haplotype frequencies.
snp_freq <- function(freq, derived) {
  sapply(seq_len(MAX_SNPS), function(s) rowSums(freq * derived[, , s]))
}

## ---------------------------------------------------------------------------
## Truth and samples
## ---------------------------------------------------------------------------
## The genome: loci with 2+ haplotypes present over all populations, and the
## SNPs variable over all populations. Returns the population-level allele
## frequencies per record for each view: a list of population -> records x
## alleles matrices, plus each record's locus, and which SNPs are variable.
genome_views <- function(h) {
  ## mean frequency over populations (a sum would run above 1 and wrongly drop
  ## SNPs whose derived allele is common)
  total <- Reduce(`+`, h$pops) / length(h$pops)
  keep_loci <- which(rowSums(total > 0) >= 2L)
  hap <- lapply(h$pops, function(f) f[keep_loci, , drop = FALSE])
  snp_total <- snp_freq(total, h$pool$derived)
  ## SNP s of locus l exists if l has >= s SNPs and it is still variable
  exists <- outer(h$pool$n_snps, seq_len(MAX_SNPS), ">=")
  variable <- exists & snp_total > 1e-12 & snp_total < 1 - 1e-12
  variable[-keep_loci, ] <- FALSE
  idx <- which(variable, arr.ind = TRUE)
  idx <- idx[order(idx[, 1], idx[, 2]), , drop = FALSE]
  snp <- lapply(h$pops, function(f) {
    q <- snp_freq(f, h$pool$derived)[idx]
    cbind(1 - q, q)
  })
  list(hap = list(freq = hap, locus = keep_loci),
       snp = list(freq = snp, locus = idx[, 1], snp_index = idx[, 2]),
       variable_snp = variable)
}

## True values of one statistic set for a pair, from population frequencies.
truth_pair <- function(f1, f2, g) {
  P1 <- 1 - (1 - f1)^g
  P2 <- 1 - (1 - f2)^g
  a <- sum(P1 * P2); b <- sum(P1 * (1 - P2)); c <- sum((1 - P1) * P2)
  RADdiversity:::.turnover_from_sums(nrow(f1), a, b, c)[1, ]
}

## Haplotype indices of `copies` gene copies per locus: rows = `loci`.
draw_haps <- function(freq, loci, copies) {
  cum <- t(apply(freq[loci, , drop = FALSE], 1, cumsum))
  u <- matrix(stats::runif(length(loci) * copies), length(loci))
  h_idx <- matrix(1L, length(loci), copies)
  for (k in seq_len(ncol(cum) - 1L)) h_idx <- h_idx + (u > cum[, k] - 1e-12)
  pmin(h_idx, ncol(cum))
}

## The sample of one population: loci x (2 n) haplotype indices, columns
## 1..n the first gene copy of each individual and n+1..2n the second.
## Unrelated random-mating individuals, inbred individuals (cond$sdF: each
## individual's two copies are identical by descent at a locus with
## probability F), or full-sib families (cond$families; loci unlinked).
draw_sample <- function(freq, loci, cond) {
  n <- cond$n_ind
  L <- length(loci)
  if (cond$families > 0) {
    per <- n %/% cond$families
    parents <- draw_haps(freq, loci, 4L * cond$families)
    first <- second <- NULL
    for (f in seq_len(cond$families)) {
      mother <- parents[, 4L * (f - 1L) + 1:2]
      father <- parents[, 4L * (f - 1L) + 3:4]
      for (s in seq_len(per)) {
        first <- cbind(first, mother[cbind(seq_len(L), 1L + (stats::runif(L) < 0.5))])
        second <- cbind(second, father[cbind(seq_len(L), 1L + (stats::runif(L) < 0.5))])
      }
    }
    return(cbind(first, second))
  }
  x <- draw_haps(freq, loci, 2L * n)
  if (!is.na(cond$sdF)) {
    F_ind <- pmin(pmax(stats::rnorm(n, 0.1, cond$sdF), 0), 0.9)
    ibd <- matrix(stats::runif(L * n) < rep(F_ind, each = L), L)
    second <- x[, n + seq_len(n), drop = FALSE]
    second[ibd] <- x[, seq_len(n), drop = FALSE][ibd]
    x[, n + seq_len(n)] <- second
  }
  x
}

## Haplotype names for the haplotype view: one per pattern of SNP alleles
## (2^MAX_SNPS of them), so a genotyping error can make a new haplotype.
HAP_NAMES <- vapply(0:(2^MAX_SNPS - 1), function(code)
  paste(c("A", "C")[1L + as.integer(intToBits(code))[seq_len(MAX_SNPS)]], collapse = ""),
  character(1))

## One repeat: sample loci and individuals, build both views as raddiv_vcf
## objects, run allele_turnover() on each. With cond$missing > 0, that
## share of individuals is missing at each locus (all its SNPs, as when a
## RAD tag fails in Stacks).
one_repeat <- function(h, views, cond) {
  N_IND <- cond$n_ind
  loci <- sort(sample(views$hap$locus, cond$l_sample))
  pop_names <- names(h$pops)
  ids <- unlist(lapply(pop_names, function(p) paste0(p, "_", seq_len(N_IND))))
  popmap <- stats::setNames(lapply(pop_names, function(p) paste0(p, "_", seq_len(N_IND))), pop_names)
  haps <- lapply(h$pops, draw_sample, loci = loci, cond = cond)
  ## The populations with errors and dropout.
  noisy <- if (identical(cond$error_pops, "all")) pop_names else cond$error_pops
  ## Allele dropout: a heterozygote called homozygous for one of its two
  ## haplotypes, chosen at random.
  if (cond$dropout > 0) for (p in noisy) {
    first <- haps[[p]][, seq_len(N_IND), drop = FALSE]
    second <- haps[[p]][, N_IND + seq_len(N_IND), drop = FALSE]
    lost <- first != second & stats::runif(length(first)) < cond$dropout
    keep_first <- stats::runif(length(first)) < 0.5
    second[lost & keep_first] <- first[lost & keep_first]
    first[lost & !keep_first] <- second[lost & !keep_first]
    haps[[p]] <- cbind(first, second)
  }
  ## Each gene copy as its pattern of SNP alleles: bit s-1 is the derived
  ## allele at SNP s. Genotyping errors switch bits at the genome's SNPs.
  der <- h$pool$derived
  real_snp <- views$variable_snp[loci, , drop = FALSE]
  to_code <- function(x, error) {
    code <- matrix(0L, nrow(x), ncol(x))
    li <- rep(loci, ncol(x))
    for (s in seq_len(MAX_SNPS)) {
      bit <- der[cbind(li, as.vector(x), s)]
      if (error > 0)
        bit <- xor(bit, stats::runif(length(bit)) < error & rep(real_snp[, s], ncol(x)))
      code <- code + bit * 2L^(s - 1L)
    }
    code
  }
  codes <- stats::setNames(lapply(pop_names, function(p)
    to_code(haps[[p]], if (p %in% noisy) cond$error else 0)), pop_names)
  copy1 <- seq_len(N_IND); copy2 <- N_IND + seq_len(N_IND)
  C1 <- do.call(cbind, lapply(codes, function(x) x[, copy1, drop = FALSE]))
  C2 <- do.call(cbind, lapply(codes, function(x) x[, copy2, drop = FALSE]))
  if (cond$missing > 0) {
    gone <- matrix(stats::runif(length(C1)) < cond$missing, nrow(C1))
    C1[gone] <- NA
    C2[gone] <- NA
  }
  A1 <- C1 + 1L; A2 <- C2 + 1L
  storage.mode(A1) <- storage.mode(A2) <- "integer"
  dimnames(A1) <- dimnames(A2) <- list(NULL, ids)
  H_hap <- structure(list(A1 = A1, A2 = A2, locus = paste0("l", loci), locus_raw = paste0("l", loci),
                          alleles = rep(list(HAP_NAMES), length(loci)),
                          n_alleles = rep(length(HAP_NAMES), length(loci)), samples = ids),
                     class = "raddiv_vcf")
  ## SNP view: every genome SNP of the sampled loci, read off the same codes
  rows <- which(views$snp$locus %in% loci)
  l_of <- match(views$snp$locus[rows], loci)
  s_of <- views$snp$snp_index[rows]
  to_snp <- function(C) {
    bits <- bitwAnd(as.vector(C[l_of, , drop = FALSE]), rep(2L^(s_of - 1L), ncol(C)))
    matrix(1L + as.integer(bits > 0L), length(rows))
  }
  S1 <- to_snp(C1); S2 <- to_snp(C2)
  dimnames(S1) <- dimnames(S2) <- list(NULL, ids)
  H_snp <- structure(list(A1 = S1, A2 = S2, locus = paste0("l", loci[l_of], "_", s_of),
                          locus_raw = paste0("l", loci[l_of]),
                          alleles = rep(list(c("A", "C")), length(rows)),
                          n_alleles = rep(2L, length(rows)), samples = ids),
                     class = "raddiv_vcf")
  ## Each view: the pairwise table.
  run <- function(H) allele_turnover(H, popmap, g = cond$g, verbose = FALSE)$pairwise
  list(hap = run(H_hap), snp = run(H_snp))
}

## ---------------------------------------------------------------------------
## Run
## ---------------------------------------------------------------------------
PAIRS <- list(c("A", "A2"), c("A", "C"), c("A", "B5"), c("A", "B10"), c("A", "B25"),
              c("A", "B10m"), c("A", "D"), c("E", "C"), c("B10", "C"), c("B10", "D"))
PAIR_NOTES <- c("A-A2" = "two samples of one population", "A-C" = "equal sisters",
                "A-B5" = "founded by 5, and source", "A-B10" = "founded by 10, and source",
                "A-B25" = "founded by 25, and source",
                "A-B10m" = "founded by 10 + 1% gene flow from A",
                "A-D" = "small since split (not founded)",
                "E-C" = "E gets 2% migrants from a small pop; C sister",
                "B10-C" = "founded by 10, and sister of source",
                "B10-D" = "both lost alleles separately")
NULL_PAIRS <- c("A-A2", "A-C")
STATS <- c("beta_sim", "beta_sne", "T")

one_history <- function(seed, cond) {
  set.seed(seed)
  h <- simulate_history(cond)
  views <- genome_views(h)
  truth <- lapply(c(hap = "hap", snp = "snp"), function(v) {
    lapply(PAIRS, function(p) truth_pair(views[[v]]$freq[[p[1]]], views[[v]]$freq[[p[2]]], cond$g))
  })
  reps <- lapply(seq_len(n_repeats), function(r) one_repeat(h, views, cond))
  rows <- list()
  for (v in c("hap", "snp")) for (k in seq_along(PAIRS)) {
    p <- PAIRS[[k]]
    for (r in seq_len(n_repeats)) {
      pw <- reps[[r]][[v]]
      i <- which((pw$pop_more == p[1] & pw$pop_fewer == p[2]) |
                 (pw$pop_more == p[2] & pw$pop_fewer == p[1]))
      for (s in STATS)
        rows[[length(rows) + 1L]] <- data.frame(
          history = seed, view = v, pair = paste(p, collapse = "-"), repeat_id = r, stat = s,
          estimate = pw[[s]][i], truth = truth[[v]][[k]][[s]],
          more = pw$pop_more[i], stringsAsFactors = FALSE)
      ## The difference in rarefied allelic richness per record, first
      ## population of the pair minus the second: b - c, which is also the
      ## difference in pairwise private alleles (part "errors"). Read off the
      ## same table, so no random number is drawn.
      sign_1 <- if (identical(pw$pop_more[i], p[1])) 1 else -1
      rows[[length(rows) + 1L]] <- data.frame(
        history = seed, view = v, pair = paste(p, collapse = "-"), repeat_id = r,
        stat = "richness_diff", estimate = sign_1 * (pw$only_more[i] - pw$only_fewer[i]),
        truth = truth[[v]][[k]][["only_1"]] - truth[[v]][[k]][["only_2"]],
        more = pw$pop_more[i], stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

run_condition <- function(name) {
  cond <- c(CONDITIONS, UNEVEN_CONDITIONS)[[name]]
  t0 <- Sys.time()
  out <- parallel::mclapply(seq_len(n_histories), one_history, cond = cond, mc.cores = cores)
  res <- do.call(rbind, out)
  cat(sprintf(paste0("\n=== %s: %d histories x %d repeats; %d of %d loci; %d individuals; g = %d; ",
                     "%.0f%% missing; share_power %g; error %g; dropout %g (in %s); sdF %s; ",
                     "families %d (%.1f min)\n\n"),
              name, n_histories, n_repeats, cond$l_sample, L_GENOME, cond$n_ind, cond$g,
              100 * cond$missing, cond$share_power, cond$error, cond$dropout,
              paste(cond$error_pops, collapse = "+"), format(cond$sdF), cond$families,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  res$condition <- name
  res
}

pair_levels <- vapply(PAIRS, paste, character(1), collapse = "-")

## 1. Behavior: mean estimate and mean truth per pair, view and statistic.
report_behavior <- function(res) {
  cat("1. BEHAVIOR -- mean estimate (mean true value) over all repeats\n")
  beh <- stats::aggregate(cbind(estimate, truth) ~ view + pair + stat, res, mean)
  beh$cell <- ifelse(beh$stat == "T", sprintf("%.1f (%.1f)", beh$estimate, beh$truth),
                     sprintf("%.3f (%.3f)", beh$estimate, beh$truth))
  wide <- stats::reshape(beh[, c("view", "pair", "stat", "cell")], idvar = c("view", "pair"),
                         timevar = "stat", direction = "wide")
  names(wide) <- sub("^cell\\.", "", names(wide))
  wide$what <- PAIR_NOTES[wide$pair]
  wide$pair <- factor(wide$pair, levels = pair_levels)
  print(wide[order(wide$view, wide$pair), c("view", "pair", STATS, "what")], row.names = FALSE)
  dir <- stats::aggregate(more ~ view + pair,
                          res[res$stat == "T" & res$pair %in% c("A-B5", "A-B10", "A-B25",
                                                                        "A-B10m", "A-D"), ],
                          function(m) mean(m == "A"))
  cat("\n  Share of repeats where A is 'more alleles':",
      paste(sprintf("%s %s %.2f", dir$view, dir$pair, dir$more), collapse = "; "), "\n")
  ec <- stats::aggregate(more ~ view, res[res$stat == "T" & res$pair == "E-C", ],
                         function(m) mean(m == "C"))
  cat("  Share of repeats where C is 'more alleles' in E-C (E gets migrants from a small pop):",
      paste(sprintf("%s %.2f", ec$view, ec$more), collapse = "; "), "\n")
  aa <- stats::aggregate(more ~ view, res[res$stat == "T" & res$pair == "A-A2", ],
                         function(m) mean(m == "A2"))
  cat("  Share of repeats where A2 is 'more alleles' in A-A2 (two samples of A):",
      paste(sprintf("%s %.2f", aa$view, aa$more), collapse = "; "), "\n")
}

## 3. Spread and bias of T: mean estimate minus true value, and the SD of
##    the estimates over repeats within a history (new loci and individuals
##    in every repeat), averaged over histories.
report_spread <- function(res, by_pair = TRUE) {
  cat("\n3. SPREAD of T (SD over repeats within a history) and BIAS (mean estimate - truth)\n")
  d <- res[res$stat == "T", ]
  sds <- stats::aggregate(estimate ~ view + pair + history, d, stats::sd)
  sds <- stats::aggregate(cbind(sd = estimate) ~ view + pair, sds, mean)
  m <- stats::aggregate(cbind(estimate, truth) ~ view + pair, d, mean)
  out <- merge(m, sds)
  out$bias <- out$estimate - out$truth
  out$pair <- factor(out$pair, levels = pair_levels)
  out <- out[order(out$view, out$pair), c("view", "pair", "estimate", "truth", "bias", "sd")]
  if (by_pair) print(out, row.names = FALSE, digits = 3)
  cat("  largest |bias|:", paste(sprintf("%s %.2f", c("hap", "snp"),
      vapply(c("hap", "snp"), function(v) max(abs(out$bias[out$view == v])), numeric(1))),
      collapse = "; "), "points;",
      "SD range:", paste(sprintf("%s %.1f-%.1f", c("hap", "snp"),
      vapply(c("hap", "snp"), function(v) min(out$sd[out$view == v]), numeric(1)),
      vapply(c("hap", "snp"), function(v) max(out$sd[out$view == v]), numeric(1))),
      collapse = "; "), "points\n")
}

## 4. True values only, under other histories and other g. Mean over
##    histories of the true values (haplotype view).
truth_history <- function(seed) {
  set.seed(seed)
  pool <- ancestral_pool(L_GENOME, 2)
  P0 <- pool$freq
  A_path <- path_of(P0, 1000L)
  X_path <- path_of(P0, N_X)
  founded <- function(F, m = 0) with_migrants(draw_copies(P0, 2L * F), 200L, m, A_path)
  pops <- list(A = A_path[[T_GEN + 1L]], C = drift(P0, 1000L, T_GEN), D = drift(P0, 100L, T_GEN),
               B5 = founded(5L), B10 = founded(10L), B25 = founded(25L),
               B10_m0.01 = founded(10L, 0.01), B10_m0.05 = founded(10L, 0.05),
               B10_m0.2 = founded(10L, 0.2),
               E_x0.02 = with_migrants(P0, 1000L, 0.02, X_path),
               E_x0.1 = with_migrants(P0, 1000L, 0.1, X_path),
               F1 = drift(P0, 100L, T_GEN), F2 = drift(P0, 100L, T_GEN), F3 = drift(P0, 100L, T_GEN))
  pops$F1_F2_pooled <- (pops$F1 + pops$F2) / 2
  total <- Reduce(`+`, pops)
  keep <- which(rowSums(total > 0) >= 2L)
  pops <- lapply(pops, function(f) f[keep, , drop = FALSE])
  rows <- list()
  add <- function(block, label, x, y, g) {
    v <- truth_pair(pops[[x]], pops[[y]], g)
    rows[[length(rows) + 1L]] <<- data.frame(history = seed, block = block, label = label, g = g,
                                             beta_sim = v[["beta_sim"]], beta_sne = v[["beta_sne"]],
                                             T = v[["T"]])
  }
  for (g in c(10L, 16L, 20L, 40L)) {
    add("1 g", "A-A (one population)", "A", "A", g)
    add("1 g", "A-C (equal sisters)", "A", "C", g)
    add("1 g", "A-B5 (founded by 5)", "A", "B5", g)
    add("1 g", "A-B10 (founded by 10)", "A", "B10", g)
    add("1 g", "A-B25 (founded by 25)", "A", "B25", g)
    add("1 g", "A-D (small since split)", "A", "D", g)
  }
  for (m in c("B10", "B10_m0.01", "B10_m0.05", "B10_m0.2"))
    add("2 gene flow from A into B10 (g = 20)", paste0("A-", m), "A", m, 20L)
  add("3 gene flow into E from X, N = 100 (g = 20)", "C-A (no gene flow)", "A", "C", 20L)
  for (e in c("E_x0.02", "E_x0.1"))
    add("3 gene flow into E from X, N = 100 (g = 20)", paste0(e, "-C"), e, "C", 20L)
  add("4 pooled demes (g = 20)", "F1-F3 (two demes, N = 100)", "F1", "F3", 20L)
  add("4 pooled demes (g = 20)", "F1+F2 pooled - F3", "F1_F2_pooled", "F3", 20L)
  do.call(rbind, rows)
}

## 4b. Gene flow from outside into one of two sisters (true values only).
## C and E are sisters of N = 1,000 started from the ancestral pool; E
## receives a share m of its genes each generation from X, which is
##   small  N = 100 since the split, so it has lost rare alleles
##   large  N = 1,000 since the split
##   new20  N = 1,000, and carrying alleles that C and E lack: X split from
##   new    their ancestor long ago, so at 1 in 5 RAD loci (new20) or at
##          every RAD locus (new) one haplotype of its own arose on an
##          ancestral haplotype (chosen by frequency) and took a share of it,
##          as in ancestral_pool()
## E0, a third sister with no gene flow, is the baseline.
GENEFLOW_M <- c(0.005, 0.02, 0.1)
GENEFLOW_SOURCES <- c(small = "X small (N = 100)", large = "X large (N = 1,000)",
                      new20 = "X large, own allele at 1 in 5 loci",
                      new = "X large, own allele at every locus")
geneflow_history <- function(seed) {
  set.seed(2000L + seed)
  P0 <- ancestral_pool(L_GENOME, 2)$freq
  K <- ncol(P0)
  L <- nrow(P0)
  P0x <- cbind(P0, 0)                       # room for X's own haplotype
  cum <- t(apply(P0, 1, cumsum))
  parent <- pmin(1L + rowSums(stats::runif(L) > cum), K)
  share <- stats::runif(L)^2
  pf <- P0[cbind(seq_len(L), parent)]
  with_own <- function(loci) {
    out <- P0x
    out[cbind(loci, parent[loci])] <- pf[loci] * (1 - share[loci])
    out[loci, K + 1L] <- pf[loci] * share[loci]
    out
  }
  paths <- list(small = path_of(P0x, 100L), large = path_of(P0x, 1000L),
                new20 = path_of(with_own(which(stats::runif(L) < 0.2)), 1000L),
                new = path_of(with_own(seq_len(L)), 1000L))
  pops <- list(C = drift(P0x, 1000L, T_GEN), E0 = drift(P0x, 1000L, T_GEN))
  for (src in names(paths)) for (m in GENEFLOW_M)
    pops[[paste(src, m)]] <- with_migrants(P0x, 1000L, m, paths[[src]])
  total <- Reduce(`+`, pops)
  keep <- which(rowSums(total > 0) >= 2L)
  pops <- lapply(pops, function(f) f[keep, , drop = FALSE])
  rows <- list()
  for (e in setdiff(names(pops), "C")) {
    v <- truth_pair(pops[[e]], pops$C, 20L)
    src <- if (e == "E0") "none" else sub(" .*", "", e)
    rows[[length(rows) + 1L]] <- data.frame(
      history = seed, source = src, m = if (e == "E0") 0 else as.numeric(sub(".* ", "", e)),
      beta_sim = v[["beta_sim"]], beta_sne = v[["beta_sne"]], T = v[["T"]],
      only_E = v[["only_1"]], only_C = v[["only_2"]], E_richer = v[["only_1"]] > v[["only_2"]])
  }
  do.call(rbind, rows)
}

report_truth <- function() {
  t0 <- Sys.time()
  res <- do.call(rbind, parallel::mclapply(seq_len(n_histories), truth_history, mc.cores = cores))
  cat(sprintf("\n=== truth: %d histories, haplotype view, true values only (%.1f min)\n\n",
              n_histories, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("4. TRUE VALUES -- mean over histories\n")
  m <- stats::aggregate(cbind(beta_sim, beta_sne, T) ~ block + label + g, res, mean)
  for (b in sort(unique(m$block))) {
    cat("\n ", b, "\n")
    d <- m[m$block == b, c("label", "g", "beta_sim", "beta_sne", "T")]
    print(d[order(d$label, d$g), ], row.names = FALSE, digits = 4)
  }
  t0 <- Sys.time()
  gf <- do.call(rbind, parallel::mclapply(seq_len(n_histories), geneflow_history,
                                          mc.cores = cores))
  cat(sprintf(paste0("\n=== truth, gene flow from outside: %d histories, haplotype view, g = 20 ",
                     "(%.1f min)\n\n"), n_histories,
              as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("4b. E (N = 1,000) receives a share m of its genes each generation from X; C is its\n")
  cat("    sister with no gene flow. only_E, only_C: alleles per record seen only in E, only\n")
  cat("    in C. E_richer: share of histories where E has more rarefied alleles than C\n")
  cat("    (E is then 'more alleles').\n")
  out <- stats::aggregate(cbind(beta_sim, beta_sne, T, only_E, only_C, E_richer) ~
                            source + m, gf, mean)
  out$source <- ifelse(out$source == "none", "no gene flow (E0)", GENEFLOW_SOURCES[out$source])
  out$order <- match(out$source, c("no gene flow (E0)", GENEFLOW_SOURCES))
  print(out[order(out$order, out$m), c("source", "m", "beta_sim", "beta_sne", "T",
                                       "only_E", "only_C", "E_richer")],
        row.names = FALSE, digits = 3)
  rng <- stats::aggregate(T ~ source + m, gf, range)
  cat("  T range over histories:",
      paste(sprintf("%s m=%g %.1f-%.1f", rng$source, rng$m, rng$T[, 1],
                    rng$T[, 2]), collapse = "; "), "\n")
}

## ---------------------------------------------------------------------------
## Part "groups": groups of sites
## ---------------------------------------------------------------------------
GROUP_N <- 200L             # individuals per site (population size)
GROUP_M <- c(isolated = 0, connected = 0.02)
GROUP_G <- 16L
GROUP_COND <- condition(n_ind = 10L, g = GROUP_G)   # l_sample and the rest
## The sampling conditions. even: 10 individuals per site, every site typed
## at every locus. uneven: 20, 12 and 8 individuals at the first, second
## and third site of each region, and sites A1 and B1 untyped (all their
## individuals) at GROUP_MISSING of the loci; run with require_all_sites
## TRUE and FALSE.
GROUP_SAMPLING <- list(
  even = list(sizes = c(10L, 10L, 10L), missing_sites = character(0), require = TRUE),
  uneven = list(sizes = c(20L, 12L, 8L), missing_sites = c("A1", "B1"), require = c(TRUE, FALSE)))
GROUP_MISSING <- 0.4
## The comparisons: group1, group2.
GROUP_TESTS <- list(
  "A1 vs B1 (single sites; B founded)" = list("A1", "B1"),
  "A vs A' (3 vs 3 sites; no difference)" = list(c("A1", "A2", "A3"), c("A4", "A5", "A6")),
  "A vs C (3 vs 1 site; no difference)" = list(c("A1", "A2", "A3"), "C1"),
  "A vs B (3 vs 2 sites; B founded)" = list(c("A1", "A2", "A3"), c("B1", "B2")),
  "A vs D (3 separate sites vs 3 samples of one population)" =
    list(c("A1", "A2", "A3"), c("D1", "D2", "D3")),
  "A1+A2+B1 vs A' (a founded site in a group of 3)" =
    list(c("A1", "A2", "B1"), c("A4", "A5", "A6")))
GROUP_NULL <- names(GROUP_TESTS)[2:3]
## Each site's place in its region (1st, 2nd or 3rd), for its sample size.
SITE_PLACE <- c(A1 = 1L, A2 = 2L, A3 = 3L, A4 = 1L, A5 = 2L, A6 = 3L, C1 = 1L, B1 = 1L, B2 = 2L,
                D1 = 1L, D2 = 2L, D3 = 3L)

## The 3 sites of a region, each of N individuals, all started from `start`,
## exchanging a share m of their genes each generation with the region's
## other sites (island model). Returns their final frequencies.
region_sites <- function(start, N, m, n_sites = 3L) {
  f <- rep(list(start), n_sites)
  for (i in seq_len(T_GEN)) {
    total <- Reduce(`+`, f)
    f <- lapply(f, function(x)
      draw_copies((1 - m) * x + m * (total - x) / (n_sites - 1L), 2L * N))
  }
  f
}

## True values for two groups from the sites' own frequencies: Kalinowski's
## (2004) formula with r sites per group, or (pooled) the frequencies
## averaged with the sample sizes as weights.
truth_groups <- function(freq, g1, g2, g, combine, r = NA, weights = NULL) {
  if (combine == "pool") {
    w <- if (is.null(weights)) stats::setNames(rep(1, length(freq)), names(freq)) else weights
    pooled <- function(s) Reduce(`+`, Map(`*`, freq[s], w[s])) / sum(w[s])
    return(truth_pair(pooled(g1), pooled(g2), g))
  }
  P <- lapply(freq[c(g1, g2)], function(f) 1 - (1 - f)^g)
  all_ok <- lapply(P, function(p) rep(TRUE, nrow(p)))
  G1 <- RADdiversity:::.p_group_mat(P[g1], all_ok[g1], r)$p
  G2 <- RADdiversity:::.p_group_mat(P[g2], all_ok[g2], r)$p
  RADdiversity:::.turnover_from_sums(nrow(G1), sum(G1 * G2), sum(G1 * (1 - G2)),
                                     sum((1 - G1) * G2))[1, ]
}

## One sample of the sites (haplotype view), as a raddiv_vcf object, with
## `sizes[place]` individuals per site and the `missing_sites` untyped at a
## share GROUP_MISSING of the loci.
group_sample <- function(h, views, sampling) {
  loci <- sort(sample(views$hap$locus, GROUP_COND$l_sample))
  sites <- names(h$pops)
  n_of <- stats::setNames(sampling$sizes[SITE_PLACE[sites]], sites)
  popmap <- stats::setNames(lapply(sites, function(p) paste0(p, "_", seq_len(n_of[[p]]))), sites)
  ids <- unlist(popmap, use.names = FALSE)
  der <- h$pool$derived
  to_code <- function(x) {
    code <- matrix(0L, nrow(x), ncol(x))
    li <- rep(loci, ncol(x))
    for (s in seq_len(MAX_SNPS)) code <- code + der[cbind(li, as.vector(x), s)] * 2L^(s - 1L)
    code
  }
  codes <- lapply(sites, function(p)
    to_code(draw_sample(h$pops[[p]], loci, utils::modifyList(GROUP_COND, list(n_ind = n_of[[p]])))))
  names(codes) <- sites
  A1 <- do.call(cbind, lapply(sites, function(p) codes[[p]][, seq_len(n_of[[p]]), drop = FALSE])) + 1L
  A2 <- do.call(cbind, lapply(sites, function(p)
    codes[[p]][, n_of[[p]] + seq_len(n_of[[p]]), drop = FALSE])) + 1L
  storage.mode(A1) <- storage.mode(A2) <- "integer"
  dimnames(A1) <- dimnames(A2) <- list(NULL, ids)
  for (p in sampling$missing_sites) {
    gone <- which(stats::runif(length(loci)) < GROUP_MISSING)
    A1[gone, popmap[[p]]] <- NA
    A2[gone, popmap[[p]]] <- NA
  }
  H <- structure(list(A1 = A1, A2 = A2, locus = paste0("l", loci), locus_raw = paste0("l", loci),
                      alleles = rep(list(HAP_NAMES), length(loci)),
                      n_alleles = rep(length(HAP_NAMES), length(loci)), samples = ids),
                 class = "raddiv_vcf")
  list(H = H, popmap = popmap, n_of = n_of)
}

group_history <- function(seed, m) {
  set.seed(seed)
  pool <- ancestral_pool(L_GENOME, GROUP_COND$share_power)
  P0 <- pool$freq
  A <- region_sites(P0, GROUP_N, m)
  Ap <- region_sites(P0, GROUP_N, m)
  C <- region_sites(P0, GROUP_N, m)
  B <- region_sites(draw_copies(P0, 2L * 10L), GROUP_N, m)
  D <- drift(P0, GROUP_N, T_GEN)            # one population, sampled at 3 sites
  pops <- list(A1 = A[[1]], A2 = A[[2]], A3 = A[[3]], A4 = Ap[[1]], A5 = Ap[[2]], A6 = Ap[[3]],
               C1 = C[[1]], B1 = B[[1]], B2 = B[[2]], D1 = D, D2 = D, D3 = D)
  h <- list(pool = pool, pops = pops)
  views <- genome_views(h)
  freq <- views$hap$freq
  ## True values, once per test, method, number of sites and sampling
  ## (pooled values depend on the sample sizes).
  truth_of <- list()
  truth_key <- function(sampling, label, combine, r) paste(sampling, label, combine, r)
  for (sampling in names(GROUP_SAMPLING)) for (label in names(GROUP_TESTS)) {
    test <- GROUP_TESTS[[label]]
    w <- stats::setNames(GROUP_SAMPLING[[sampling]]$sizes[SITE_PLACE[names(freq)]], names(freq))
    for (r in seq_len(min(lengths(test))))
      truth_of[[truth_key(sampling, label, "equal_sites", r)]] <-
        truth_groups(freq, test[[1]], test[[2]], GROUP_G, "equal_sites", r)
    truth_of[[truth_key(sampling, label, "pool", NA)]] <-
      truth_groups(freq, test[[1]], test[[2]], GROUP_G, "pool", weights = w)
  }
  rows <- list()
  for (rep_id in seq_len(n_repeats)) {
    for (sampling in names(GROUP_SAMPLING)) {
      smp <- group_sample(h, views, GROUP_SAMPLING[[sampling]])
      for (label in names(GROUP_TESTS)) {
        test <- GROUP_TESTS[[label]]
        ## Equal sites: one run per number of sites per group (1 to the
        ## smaller group's size); pooled: one run.
        runs <- c(lapply(seq_len(min(lengths(test))), function(r) list("equal_sites", r)),
                  if (max(lengths(test)) > 1L) list(list("pool", NA_integer_)))
        for (run in runs)
          for (require in GROUP_SAMPLING[[sampling]]$require) {
            combine <- run[[1]]
            args <- list(smp$H, smp$popmap, g = GROUP_G, group1 = test[[1]], group2 = test[[2]],
                         combine = combine, require_all_sites = require, verbose = FALSE)
            if (combine == "equal_sites") args$sites_per_group <- run[[2]]
            pw <- do.call(allele_turnover, args)$pairwise
            truth <- truth_of[[truth_key(sampling, label, combine, pw$sites_per_group)]]
            for (s in STATS)
              rows[[length(rows) + 1L]] <- data.frame(
                history = seed, repeat_id = rep_id, sampling = sampling, require = require,
                test = label, combine = combine, r = pw$sites_per_group, stat = s,
                estimate = pw[[s]], truth = truth[[s]],
                more_is_1 = pw$pop_more == "group1", records = pw$records,
                stringsAsFactors = FALSE)
          }
      }
    }
  }
  do.call(rbind, rows)
}

## True values only: two regions with the same mix of site sizes (N = 50,
## 100, 200 and 1,000; no migration, no founder event). A study samples 2
## sites per region: how much does the true T depend on which?
SITE_CHOICE_N <- c(50L, 100L, 200L, 1000L)
site_choice_history <- function(seed) {
  set.seed(1000L + seed)
  P0 <- ancestral_pool(L_GENOME, 2)$freq
  R1 <- lapply(SITE_CHOICE_N, function(N) drift(P0, N, T_GEN))
  R2 <- lapply(SITE_CHOICE_N, function(N) drift(P0, N, T_GEN))
  total <- Reduce(`+`, c(R1, R2))
  keep <- which(rowSums(total > 0) >= 2L)
  P1 <- lapply(R1, function(f) 1 - (1 - f[keep, , drop = FALSE])^GROUP_G)
  P2 <- lapply(R2, function(f) 1 - (1 - f[keep, , drop = FALSE])^GROUP_G)
  ok <- rep(list(rep(TRUE, length(keep))), 4L)
  value <- function(s1, s2, r) {
    G1 <- RADdiversity:::.p_group_mat(P1[s1], ok[s1], r)$p
    G2 <- RADdiversity:::.p_group_mat(P2[s2], ok[s2], r)$p
    RADdiversity:::.turnover_from_sums(nrow(G1), sum(G1 * G2), sum(G1 * (1 - G2)),
                                       sum((1 - G1) * G2))[1, "T"]
  }
  pairs <- utils::combn(4L, 2L, simplify = FALSE)
  out <- list()
  for (r in 1:2) {
    for (s1 in pairs) for (s2 in pairs)
      out[[length(out) + 1L]] <- data.frame(history = seed, r = r, sites = "2 of 4 per region",
                                            T = value(s1, s2, r))
    out[[length(out) + 1L]] <- data.frame(history = seed, r = r, sites = "all 4 per region",
                                          T = value(1:4, 1:4, r))
  }
  do.call(rbind, out)
}

report_groups <- function() {
  for (setting in names(GROUP_M)) {
    t0 <- Sys.time()
    res <- do.call(rbind, parallel::mclapply(seq_len(n_histories), group_history,
                                             m = GROUP_M[[setting]], mc.cores = cores))
    cat(sprintf(paste0("\n=== groups, %s sites (m = %g within regions): %d histories x %d repeats; ",
                       "%d loci; g = %d; sampling even (10 per site) and uneven (20/12/8 per ",
                       "site, A1 and B1 untyped at %.0f%% of loci) (%.1f min)\n\n"),
                setting, GROUP_M[[setting]], n_histories, n_repeats, GROUP_COND$l_sample, GROUP_G,
                100 * GROUP_MISSING, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
    res$test <- factor(res$test, levels = names(GROUP_TESTS))
    res$method <- ifelse(res$combine == "pool", "pool", paste0("equal r=", res$r))
    res$data <- paste0(res$sampling, ifelse(res$require, "", " (skip sites)"))

    cat("5a. mean estimate (mean true value)\n")
    beh <- stats::aggregate(cbind(estimate, truth) ~ data + test + method + stat, res, mean)
    beh$cell <- ifelse(beh$stat == "T", sprintf("%.1f (%.1f)", beh$estimate, beh$truth),
                       sprintf("%.3f (%.3f)", beh$estimate, beh$truth))
    wide <- stats::reshape(beh[, c("data", "test", "method", "stat", "cell")],
                           idvar = c("data", "test", "method"), timevar = "stat",
                           direction = "wide")
    names(wide) <- sub("^cell\\.", "", names(wide))
    print(wide[order(wide$test, wide$data, wide$method), c("test", "data", "method", STATS)],
          row.names = FALSE)

    cat("\n5b. direction: share of repeats where group 1 has more alleles\n")
    dir <- res[res$stat == "T" & res$test == GROUP_NULL[2] & res$data == "even", ]
    cat("  A vs C (even): share of repeats where A (3 sites) has more alleles:",
        paste(sprintf("%s %.2f", c("equal r=1", "pool"),
                      c(mean(dir$more_is_1[dir$combine == "equal_sites"]),
                        mean(dir$more_is_1[dir$combine == "pool"]))), collapse = "; "), "\n")

    cat("\n5c. spread of T: SD over repeats within a history, averaged over histories\n")
    tt <- res[res$stat == "T", ]
    sds <- stats::aggregate(estimate ~ data + test + method + history, tt, stats::sd)
    sds <- stats::aggregate(cbind(sd = estimate) ~ data + test + method, sds, mean)
    print(sds[order(sds$test, sds$data, sds$method), ], row.names = FALSE, digits = 3)

    cat(sprintf("\n5d. records used (mean share of the %d sampled loci)\n", GROUP_COND$l_sample))
    rec <- stats::aggregate(records ~ data + test + method,
                            res[res$stat == "T" & res$data != "even", ], mean)
    rec$records <- rec$records / GROUP_COND$l_sample
    print(rec[order(rec$test, rec$data, rec$method), ], row.names = FALSE, digits = 3)
  }
  t0 <- Sys.time()
  sc <- do.call(rbind, parallel::mclapply(seq_len(n_histories), site_choice_history,
                                          mc.cores = cores))
  cat(sprintf("\n=== groups, which sites (true values only; %d histories; %.1f min)\n",
              n_histories, as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  cat("5e. two regions with sites of N = 50, 100, 200 and 1,000, no difference between them:\n")
  cat("    true T with all 4 sites per region, and over the 36 ways to sample 2\n")
  cat("    sites per region (equal sites, r sites per group)\n")
  for (r in 1:2) {
    all4 <- sc$T[sc$r == r & sc$sites == "all 4 per region"]
    two <- sc$T[sc$r == r & sc$sites == "2 of 4 per region"]
    cat(sprintf("  r = %d: all 4 sites %.1f; 2 sites: median %.1f, 10%%-90%% %.1f-%.1f, min %.1f; share < 80: %.2f\n",
                r, mean(all4), stats::median(two), stats::quantile(two, 0.1),
                stats::quantile(two, 0.9), min(two), mean(two < 80)))
  }
}

if ("main" %in% parts) {
  res <- run_condition("main")
  report_behavior(res)
  report_spread(res)
}
if ("robust" %in% parts) {
  for (name in setdiff(names(CONDITIONS), "main")) {
    res <- run_condition(name)
    report_behavior(res)
    report_spread(res, by_pair = FALSE)
  }
}
if ("uneven" %in% parts) {
  for (name in names(UNEVEN_CONDITIONS)) {
    res <- run_condition(name)
    report_behavior(res)
    report_spread(res, by_pair = FALSE)
  }
}
## 2c. Errors: T against the difference in rarefied allelic richness
## (b - c, per record), for the founder pair A-B10 and the no-difference
## pair A-A2. Each change is given as a share of the error-free founder
## signal: 100 - T for T, and b - c for richness. "kept" is the share of the
## founder signal left with errors; "false" is the change in the
## no-difference pair, as a share of the founder signal.
report_errors <- function(all) {
  cat("\n2c. ERRORS: T against the difference in rarefied allelic richness (b - c)\n")
  m <- stats::aggregate(estimate ~ condition + view + pair + stat,
                        all[all$pair %in% c("A-B10", "A-A2") &
                              all$stat %in% c("T", "richness_diff"), ], mean)
  get <- function(cond, v, pr, s) m$estimate[m$condition == cond & m$view == v &
                                                m$pair == pr & m$stat == s]
  out <- NULL
  for (v in c("hap", "snp")) for (cond in setdiff(unique(m$condition), "main")) {
    T0 <- get("main", v, "A-B10", "T"); d0 <- get("main", v, "A-B10", "richness_diff")
    T_null0 <- get("main", v, "A-A2", "T"); d_null0 <- get("main", v, "A-A2", "richness_diff")
    out <- rbind(out, data.frame(
      view = v, condition = cond,
      T_founder = sprintf("%.1f -> %.1f", T0, get(cond, v, "A-B10", "T")),
      T_kept = (100 - get(cond, v, "A-B10", "T")) / (100 - T0),
      d_founder = sprintf("%.3f -> %.3f", d0, get(cond, v, "A-B10", "richness_diff")),
      d_kept = get(cond, v, "A-B10", "richness_diff") / d0,
      T_null = sprintf("%.1f -> %.1f", T_null0, get(cond, v, "A-A2", "T")),
      T_false = (T_null0 - get(cond, v, "A-A2", "T")) / (100 - T0),
      d_null = sprintf("%.3f -> %.3f", d_null0, get(cond, v, "A-A2", "richness_diff")),
      d_false = abs(get(cond, v, "A-A2", "richness_diff") - d_null0) / d0,
      stringsAsFactors = FALSE))
  }
  print(out, row.names = FALSE, digits = 2)
  cat("  kept: share of the error-free founder signal (A-B10) left with errors (1 = no change).\n")
  cat("  false: change in the no-difference pair (A-A2), as a share of that signal.\n")
}
if ("errors" %in% parts) {
  all <- NULL
  for (name in c("main", "errors_low", "errors", "uneven_errors_low", "uneven_errors")) {
    res <- run_condition(name)
    all <- rbind(all, res)
  }
  report_errors(all)
}
if ("truth" %in% parts) report_truth()
if ("groups" %in% parts) report_groups()
