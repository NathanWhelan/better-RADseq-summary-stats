## allele_turnover(): Baselga's (2010) split of rarefied alleles between
## pairs of populations (beta_sor, beta_sim, beta_sne) and Diniz-Filho et
## al.'s (2012) turnover percentage T. The math is checked three ways:
## against every possible subsample (exact), against rare_private() and
## rare_richness(), and against hand-counted presence/absence.

lg <- function(name) test_path("fixtures", "legacy", name)

## Printed lines as one string, with wrapping undone.
flat <- function(lines) gsub("\\s+", " ", paste(lines, collapse = " "))

## A raddiv_vcf object with multi-base (haplotype) alleles, from allele
## matrices (records x samples). Each record is its own RAD locus.
hap_H <- function(A1, A2, k = max(c(A1, A2), na.rm = TRUE)) {
  n_rec <- nrow(A1)
  structure(list(A1 = A1, A2 = A2, locus = paste0("r", seq_len(n_rec)),
                 locus_raw = paste0("L", seq_len(n_rec)),
                 alleles = rep(list(c("AAA", "AAC", "ACA", "CAA", "CCC")[seq_len(k)]), n_rec),
                 n_alleles = rep(k, n_rec), samples = colnames(A1)),
            class = "raddiv_vcf")
}

test_that("rarefied a, b and c equal the average over every possible subsample", {
  ## One record. Gene copies (alleles) of two populations; g copies are drawn
  ## from each without replacement. Average, over every pair of draws, the
  ## number of alleles seen in both, only in 1, and only in 2.
  copies1 <- c(1, 1, 1, 2, 3, 4)
  copies2 <- c(1, 1, 2, 2, 5)
  g <- 3
  d1 <- utils::combn(copies1, g, simplify = FALSE)
  d2 <- utils::combn(copies2, g, simplify = FALSE)
  tot <- c(a = 0, b = 0, c = 0)
  for (x in d1) for (y in d2) {
    ux <- unique(x); uy <- unique(y)
    tot <- tot + c(length(intersect(ux, uy)), length(setdiff(ux, uy)), length(setdiff(uy, ux)))
  }
  exact <- tot / (length(d1) * length(d2))

  counts1 <- matrix(tabulate(copies1, 5), 1)
  counts2 <- matrix(tabulate(copies2, 5), 1)
  pieces <- RADdiversity:::.turnover_record_pieces(
    RADdiversity:::.p_sampled_mat(counts1, g), RADdiversity:::.p_sampled_mat(counts2, g),
    ok = TRUE)
  expect_equal(unname(pieces[1, c("a", "b", "c")]), unname(exact), tolerance = 1e-12)
  expect_equal(unname(pieces[1, "ok"]), 1)

  ## b and c are Szpiech et al.'s private allelic richness of each population
  ## relative to the other, and b - c is the difference in rarefied richness.
  both <- rbind(counts1, counts2)
  expect_equal(unname(pieces[1, "b"]), rare_private(both, 1, g))
  expect_equal(unname(pieces[1, "c"]), rare_private(both, 2, g))
  expect_equal(unname(pieces[1, "b"] - pieces[1, "c"]),
               rare_richness(counts1, g) - rare_richness(counts2, g))
})

test_that("with g = every gene copy, the counts are presence/absence and match hand-worked Baselga values", {
  ## Record 1: A carries alleles 1, 2, 3, 4 and B carries 1, 2 (B is a subset).
  ## Record 2: A carries 1, 2 and B carries 1, 3 (one allele each way).
  ## 2 individuals per population, no missing data, g = 4 = every copy.
  A1 <- rbind(c(1L, 3L, 1L, 1L), c(1L, 1L, 1L, 1L))
  A2 <- rbind(c(2L, 4L, 2L, 2L), c(2L, 2L, 3L, 3L))
  colnames(A1) <- colnames(A2) <- c("a1", "a2", "b1", "b2")
  H <- hap_H(A1, A2, k = 4)
  pops <- list(A = c("a1", "a2"), B = c("b1", "b2"))
  res <- allele_turnover(H, pops, g = 4, verbose = FALSE)
  pw <- res$pairwise
  ## Sums: a = 2 + 1 = 3, b = 2 + 1 = 3, c = 0 + 1 = 1, over 2 records.
  expect_identical(c(pw$pop_more, pw$pop_fewer), c("A", "B"))
  expect_identical(pw$records, 2L)
  expect_equal(c(pw$shared, pw$only_more, pw$only_fewer), c(3, 3, 1) / 2)
  expect_equal(pw$beta_sor, 4 / 10)                 # (b + c) / (2a + b + c)
  expect_equal(pw$beta_sim, 1 / 4)                  # min(b, c) / (a + min(b, c))
  expect_equal(pw$beta_sne, 4 / 10 - 1 / 4)
  expect_equal(pw$T, 100 * (1 / 4) / (4 / 10))      # 100 beta_sim / beta_sor
  expect_identical(pw$record_type, "haplotype")
  ## The matrices hold the same numbers; private is asymmetric.
  expect_equal(res$beta_sim["A", "B"], res$beta_sim["B", "A"])
  expect_equal(res$beta_sim["A", "B"], 1 / 4)
  expect_equal(res$T["A", "B"], pw$T)
  expect_equal(res$private["A", "B"], 3 / 2)
  expect_equal(res$private["B", "A"], 1 / 2)
  expect_true(all(is.na(diag(res$T))))

  ## Record 1 alone: a perfect subset gives beta_sim 0 and T 0.
  sub1 <- allele_turnover(hap_H(A1[1, , drop = FALSE], A2[1, , drop = FALSE], k = 4),
                          pops, g = 4, verbose = FALSE)$pairwise
  expect_equal(sub1$beta_sim, 0)
  expect_equal(sub1$T, 0)
  expect_equal(sub1$beta_sne, sub1$beta_sor)
})

test_that("identical allele sets give no difference to split, and no records give NA", {
  f <- RADdiversity:::.turnover_from_sums
  same <- f(n = 5, a = 10, b = 0, c = 0)
  expect_equal(unname(same[1, c("beta_sor", "beta_sim", "beta_sne")]), c(0, 0, 0))
  expect_true(is.na(same[1, "T"]))
  none <- f(n = 0, a = 0, b = 0, c = 0)
  expect_true(all(is.na(none)))
  ## Vectorized over comparisons, and beta_sne is never negative.
  many <- f(n = c(4, 4, 4), a = c(6, 6, 6), b = c(3, 1, 0), c = c(1, 3, 2))
  expect_equal(many[, "beta_sim"], c(1 / 7, 1 / 7, 0))
  expect_true(all(many[, "beta_sne"] >= 0))
})

test_that("the order of populations in the popmap does not change the result", {
  set.seed(11)
  p <- stats::runif(300, 0.05, 0.95)
  g1 <- sim_genotypes(p, 12)
  g2 <- sim_genotypes(pmin(1, p * 1.3), 9)
  A1 <- cbind(g1$A1, g2$A1); A2 <- cbind(g1$A2, g2$A2)
  colnames(A1) <- colnames(A2) <- c(paste0("x", 1:12), paste0("y", 1:9))
  H <- sim_H(A1, A2, records_per_locus = 3L)
  pops <- list(X = paste0("x", 1:12), Y = paste0("y", 1:9))
  r1 <- suppressMessages(allele_turnover(H, pops, g = 14))
  r2 <- suppressMessages(allele_turnover(H, rev(pops), g = 14))
  expect_equal(r1$pairwise, r2$pairwise)
  expect_equal(r1$private["X", "Y"], r2$private["X", "Y"])
  ## 300 records on 100 RAD loci
  expect_identical(r1$pairwise$loci, 100L)
})

test_that("a record with fewer than g copies in one population drops from that population's pairs only", {
  A1 <- rbind(c(1L, 1L, 2L, 2L, 1L, 2L), c(1L, 1L, 1L, 2L, 1L, 1L), c(2L, 1L, 2L, 1L, 2L, 1L))
  A2 <- rbind(c(2L, 1L, 2L, 1L, 1L, 2L), c(2L, 1L, 2L, 2L, 2L, 1L), c(1L, 2L, 2L, 2L, 1L, 1L))
  colnames(A1) <- colnames(A2) <- c("a1", "a2", "b1", "b2", "c1", "c2")
  A1[1, "c2"] <- A2[1, "c2"] <- NA          # population C has 2 copies at record 1
  H <- sim_H(A1, A2)
  pops <- list(A = c("a1", "a2"), B = c("b1", "b2"), C = c("c1", "c2"))
  res <- allele_turnover(H, pops, g = 4, min_n = 1, verbose = FALSE)
  recs <- stats::setNames(res$pairwise$records,
                          paste(pmin(res$pairwise$pop_more, res$pairwise$pop_fewer),
                                pmax(res$pairwise$pop_more, res$pairwise$pop_fewer)))
  expect_equal(unname(recs[c("A B", "A C", "B C")]), c(3L, 2L, 2L))
})

test_that("a pair with no usable record warns and is flagged 'look' in the checks", {
  A1 <- rbind(c(1L, 1L, 2L, 2L, 1L, 2L), c(1L, 1L, 1L, 2L, 1L, 1L))
  A2 <- rbind(c(2L, 1L, 2L, 1L, 1L, 2L), c(2L, 1L, 2L, 2L, 2L, 1L))
  colnames(A1) <- colnames(A2) <- c("a1", "a2", "b1", "b2", "c1", "c2")
  A1[, "c2"] <- A2[, "c2"] <- NA            # population C has 2 copies everywhere
  pops <- list(A = c("a1", "a2"), B = c("b1", "b2"), C = c("c1", "c2"))
  expect_warning(res <- allele_turnover(sim_H(A1, A2), pops, g = 4, min_n = 1, verbose = FALSE),
                 "No record could be used for A and C; B and C")
  out <- capture.output(print(summary(res)))
  expect_true(any(grepl("^  look  no usable record for", out)))
})

test_that("population names containing '__' are shown as they are", {
  vcf <- test_path("fixtures", "small.haps.vcf")
  pm <- suppressMessages(read_popmap(test_path("fixtures", "small_popmap.tsv")))
  names(pm) <- c("north__1", "south__2")
  res <- allele_turnover(vcf, pm, g = 6, verbose = FALSE)
  out <- capture.output(print(summary(res)))
  expect_true(any(grepl("the pair uses", out)))
  expect_true(all(c(res$pairwise$pop_more, res$pairwise$pop_fewer) %in% names(pm)))
})

test_that("1 - T/100 = (b - c) / (b + c) x (1 - beta_sim), so T reflects a richness difference", {
  f <- RADdiversity:::.turnover_from_sums
  a <- c(10, 4, 7.5, 30); b <- c(3, 2, 0.4, 12); c <- c(1, 2, 0.1, 0.5)
  out <- f(n = 1, a = a, b = b, c = c)
  expect_equal(1 - out[, "T"] / 100, (b - c) / (b + c) * (1 - out[, "beta_sim"]))
  expect_equal(out[, "T"], 100 * out[, "beta_sim"] / out[, "beta_sor"])
  ## equal richness (b = c) gives beta_sne 0 and T 100, whatever beta_sim
  expect_equal(unname(out[2, c("beta_sne", "T")]), c(0, 100))
})

test_that("a SNP VCF is named as the recommended input, with no haplotype message", {
  vcf <- test_path("fixtures", "small.snps.vcf")
  pm <- test_path("fixtures", "small_popmap.tsv")
  msgs <- testthat::capture_messages(res <- allele_turnover(vcf, pm, g = 6))
  expect_true(any(grepl("record type: SNP (recommended", msgs, fixed = TRUE)))
  expect_false(any(grepl("This is a haplotype VCF", msgs, fixed = TRUE)))
  expect_identical(unique(res$pairwise$record_type), "SNP")
  out <- capture.output(print(summary(res)))
  expect_true(any(grepl("^ALLELE TURNOVER: .*SNP VCF, recommended", out)))
  expect_true(any(grepl("^  ok    SNP VCF: the recommended input", out)))
  expect_false(any(grepl("NOTE: haplotype VCF", capture.output(print(res)))))
  full <- capture.output(print(summary(res, details = TRUE)))
  expect_false(any(grepl("HAPLOTYPE VCF.", full, fixed = TRUE)))
})

test_that("a haplotype VCF runs, and the run, print() and summary() all recommend the SNP VCF", {
  vcf <- test_path("fixtures", "small.haps.vcf")
  pm <- test_path("fixtures", "small_popmap.tsv")
  msgs <- testthat::capture_messages(res <- allele_turnover(vcf, pm, g = 6))
  msg <- flat(msgs)
  expect_true(grepl("This is a haplotype VCF (or a SNP VCF with indels", msg, fixed = TRUE))
  expect_true(grepl("The SNP VCF is recommended for allele turnover", msg, fixed = TRUE))
  expect_true(grepl("populations.snps.vcf", msg, fixed = TRUE))
  expect_true(grepl("record type: HAPLOTYPE", msg, fixed = TRUE))
  expect_identical(unique(res$pairwise$record_type), "haplotype")
  expect_true(any(grepl("NOTE: haplotype VCF -- the SNP VCF is recommended",
                        capture.output(print(res)))))
  out <- capture.output(print(summary(res)))
  expect_true(any(grepl("^ALLELE TURNOVER: .*haplotype VCF; SNP VCF recommended", out)))
  ## info, not look: a haplotype VCF gives sound results when errors are few
  expect_true(any(grepl("^  info  haplotype VCF \\(alleles longer than one base", out)))
  expect_true(grepl("the SNP VCF is recommended", flat(out), fixed = TRUE))
  expect_true(grepl("wrong phase", flat(out), fixed = TRUE))
  full <- capture.output(print(summary(res, details = TRUE)))
  expect_true(any(grepl("HAPLOTYPE VCF. The SNP VCF is recommended", full, fixed = TRUE)))
  expect_lte(max(nchar(full)), 80L)
  ## verbose = FALSE silences the message; print() and summary() still say it
  expect_silent(allele_turnover(vcf, pm, g = 6, verbose = FALSE))
})

test_that("several SNPs on one RAD locus change no value, only the count of loci", {
  pm <- test_path("fixtures", "small_popmap.tsv")
  ## the fixture has one SNP per RAD locus (15 records, 15 loci)
  one <- allele_turnover(test_path("fixtures", "small.snps.vcf"), pm, g = 6, verbose = FALSE)
  expect_identical(one$pairwise$loci, one$pairwise$records)
  ## the same records with two SNPs on each RAD locus
  H <- read_stacks_vcf(test_path("fixtures", "small.snps.vcf"), verbose = FALSE)
  H$locus_raw <- rep(paste0("L", seq_len(ceiling(length(H$locus_raw) / 2))),
                     each = 2L)[seq_along(H$locus_raw)]
  two <- allele_turnover(H, pm, g = 6, verbose = FALSE)
  expect_lt(two$settings$n_loci, two$settings$n_records)
  expect_lt(two$pairwise$loci, one$pairwise$loci)
  cols <- c("records", "shared", "only_more", "only_fewer", "beta_sor", "beta_sim", "beta_sne", "T")
  expect_equal(two$pairwise[, cols], one$pairwise[, cols])
})

test_that("allele_turnover() stops on bad input with a message naming the problem", {
  vcf <- test_path("fixtures", "small.haps.vcf")
  pm <- test_path("fixtures", "small_popmap.tsv")
  expect_error(allele_turnover(vcf, pm), "`g` is missing")
  expect_error(allele_turnover(vcf, pm, g = 1), "at least 2 gene copies")
  expect_error(allele_turnover(vcf, pm, g = 8, verbose = FALSE), "exceeds the smallest")
  expect_error(allele_turnover(vcf, list(popA = c("popA_1", "popA_2")), g = 4, verbose = FALSE),
               "at least 2 populations")
  expect_error(allele_turnover(vcf, pm, g = 4, min_n = 0, verbose = FALSE), "min_n")
})

test_that("no SE and no bootstrap: no random numbers used, and the columns are the papers' terms", {
  vcf <- lg("sim.haps.vcf.gz")
  pm <- lg("popmap.tsv")
  set.seed(5)
  before <- .Random.seed
  res <- allele_turnover(vcf, pm, g = 20, verbose = FALSE)
  expect_identical(.Random.seed, before)
  expect_identical(names(res$pairwise),
                   c("record_type", "pop_more", "pop_fewer", "g", "records", "loci", "shared",
                     "only_more", "only_fewer", "beta_sor", "beta_sim", "beta_sne", "T"))
  expect_identical(names(res), c("pairwise", "beta_sim", "beta_sne", "T", "private", "sites",
                                 "settings"))
  expect_false(any(grepl("bootstrap|interval", capture.output(print(res)))))
})

test_that("a haplotype VCF with no rare-allele filter says a SNP filter may not show", {
  res <- allele_turnover(lg("sim.haps.vcf.gz"), lg("popmap.tsv"), g = 20, verbose = FALSE)
  skip_if(isTRUE(res$settings$prior_filters$looks_mac_filtered))
  out <- capture.output(print(summary(res)))
  expect_true(any(grepl("^  ok    no sign of a minor-allele-count filter", out)))
})

test_that("outdir writes the pairwise table, named by the VCF", {
  od <- tempfile("turnover-")
  on.exit(unlink(od, recursive = TRUE), add = TRUE)
  res <- allele_turnover(lg("sim.haps.vcf.gz"), lg("popmap.tsv"), g = 20,
                         outdir = od, verbose = FALSE)
  f <- file.path(od, "allele_turnover_pairwise.haps.tsv")
  expect_true(file.exists(f))
  expect_identical(res$settings$files, f)
  tab <- utils::read.delim(f, stringsAsFactors = FALSE)
  expect_identical(tab$record_type, "haplotype")
  expect_equal(tab$T, round(res$pairwise$T, 4))
})

test_that("summed per-record counts agree with rare_private() and rare_richness() on real-looking data", {
  ## Independent recount on the legacy haplotype fixture: every record where
  ## both populations have >= g copies, summed with the exported estimators.
  H <- read_stacks_vcf(lg("sim.haps.vcf.gz"), verbose = FALSE)
  pops <- suppressMessages(read_popmap(lg("popmap.tsv")))
  g <- 20
  res <- allele_turnover(H, pops, g = g, verbose = FALSE)
  counts <- RADdiversity:::.pop_counts(H, pops)
  typed <- RADdiversity:::.typed_by_pop(H, pops)
  b <- c <- n <- 0
  for (r in seq_len(nrow(H$A1))) {
    cm <- rbind(counts[[1]][r, ], counts[[2]][r, ])
    if (any(rowSums(cm) < g) || any(typed[r, ] < 2)) next
    b <- b + rare_private(cm, 1, g)
    c <- c + rare_private(cm, 2, g)
    n <- n + 1
  }
  pw <- res$pairwise
  first_is_more <- pw$pop_more == names(pops)[1]
  expect_equal(pw$records, as.integer(n))
  expect_equal(if (first_is_more) pw$only_more else pw$only_fewer, b / n, tolerance = 1e-10)
  expect_equal(if (first_is_more) pw$only_fewer else pw$only_more, c / n, tolerance = 1e-10)
})

test_that("allele_turnover() reproduces its golden values", {
  ## Values from the first validated version (2026-12-09), on the legacy
  ## fixtures, g = 20. They guard against unintended changes; the tests above
  ## check that the values are right.
  golden <- list(
    haps = c(records = 304, beta_sim = 0.0410914308, beta_sne = 0.0018172425,
             T = 95.76485965),
    allsnps = c(records = 645, beta_sim = 0.0141523744, beta_sne = 0.0019386280,
                T = 87.95209941))
  for (stem in names(golden)) {
    res <- allele_turnover(lg(paste0("sim.", stem, ".vcf.gz")), lg("popmap.tsv"), g = 20,
                           verbose = FALSE)
    got <- unlist(res$pairwise[, names(golden[[stem]])])
    expect_equal(got, golden[[stem]], tolerance = 1e-6, info = stem)
    expect_identical(c(res$pairwise$pop_more, res$pairwise$pop_fewer), c("popB", "popA"))
  }
})


## ---- Ties and the filter check ----------------------------------------------

## Toy haplotype data: sites with their own allele frequencies around a
## shared base (alleles 1..k), `sizes` individuals per site, no missing data.
toy_sites <- function(sizes, n_rec = 60, k = 4, records_per_locus = 2L, seed = 1) {
  set.seed(seed)
  base <- matrix(stats::rgamma(n_rec * k, 0.5), n_rec, k)
  pops <- list()
  A1 <- A2 <- NULL
  for (s in seq_along(sizes)) {
    fr <- base * matrix(stats::rgamma(n_rec * k, 2, 2), n_rec, k)
    fr <- fr / rowSums(fr)
    draw <- function() t(apply(fr, 1, function(p) sample.int(k, sizes[s], TRUE, prob = p)))
    a1 <- draw()
    a2 <- draw()
    ids <- paste0("S", s, "_", seq_len(sizes[s]))
    colnames(a1) <- colnames(a2) <- ids
    A1 <- cbind(A1, a1)
    A2 <- cbind(A2, a2)
    pops[[paste0("S", s)]] <- ids
  }
  storage.mode(A1) <- storage.mode(A2) <- "integer"
  H <- hap_H(A1, A2, k = k)
  H$locus_raw <- paste0("L", ceiling(seq_len(n_rec) / records_per_locus))
  list(H = H, pops = pops)
}

test_that("with equal rarefied richness the pair keeps popmap order", {
  d <- toy_sites(c(5, 5), n_rec = 10, seed = 2)
  ## the second population is a copy of the first: b = c
  d$H$A1[, d$pops$S2] <- d$H$A1[, d$pops$S1]
  d$H$A2[, d$pops$S2] <- d$H$A2[, d$pops$S1]
  pw <- allele_turnover(d$H, d$pops, g = 6, verbose = FALSE)$pairwise
  expect_identical(c(pw$pop_more, pw$pop_fewer), c("S1", "S2"))
  expect_equal(pw$only_more, pw$only_fewer)
  expect_equal(pw$T, 100)                         # equal richness: all replacement
  pw2 <- allele_turnover(d$H, rev(d$pops), g = 6, verbose = FALSE)$pairwise
  expect_identical(c(pw2$pop_more, pw2$pop_fewer), c("S2", "S1"))
})

test_that("min_n larger than a population or site stops before any counting", {
  d <- toy_sites(c(5, 3), n_rec = 6, seed = 1)
  expect_error(allele_turnover(d$H, d$pops, g = 4, min_n = 4, verbose = FALSE),
               "min_n = 4 genotyped individuals is more than S2 has \\(3\\)")
})

test_that("the filter check says 'look' when filter_mac() is in the filter log", {
  H <- read_stacks_vcf(lg("sim.haps.vcf.gz"), verbose = FALSE)
  pm <- suppressMessages(read_popmap(lg("popmap.tsv")))
  Hf <- suppressMessages(filter_mac(H, min_mac = 2))
  res <- allele_turnover(Hf, pm, g = 20, verbose = FALSE)
  out <- capture.output(print(summary(res)))
  expect_true(any(grepl("^  look  the filter log shows a minor-allele", out)))
  expect_true(any(grepl("filter_mac(min_mac=2)", out, fixed = TRUE)))
})

## ---- Groups of sites (group1, group2) ------------------------------------------

## The legacy fixture's popA (15 individuals) split into 3 sites of 5, and
## popB (10) into 2 sites of 5.
site_popmap <- function() {
  pops <- read_popmap(lg("popmap.tsv"), verbose = FALSE)
  list(A1 = pops$popA[1:5], A2 = pops$popA[6:10], A3 = pops$popA[11:15],
       B1 = pops$popB[1:5], B2 = pops$popB[6:10])
}

test_that(".p_group_mat() averages over every set of r usable sites (Kalinowski 2004, Eq. 5)", {
  set.seed(3)
  P <- lapply(1:4, function(j) matrix(stats::runif(3 * 5), 3, 5))
  ok <- list(c(TRUE, TRUE, TRUE), c(TRUE, FALSE, FALSE), c(TRUE, TRUE, FALSE), c(TRUE, TRUE, FALSE))
  r <- 2
  got <- RADdiversity:::.p_group_mat(P, ok, r)
  for (rec in 1:3) {
    usable <- which(vapply(ok, `[`, logical(1), rec))
    if (length(usable) < r) {
      expect_false(got$ok[rec])
      expect_true(all(is.na(got$p[rec, ])))
      next
    }
    subsets <- utils::combn(usable, r, simplify = FALSE)
    missing_all <- Reduce(`+`, lapply(subsets, function(s)
      Reduce(`*`, lapply(s, function(j) 1 - P[[j]][rec, ])))) / length(subsets)
    expect_equal(got$p[rec, ], 1 - missing_all, tolerance = 1e-12, info = rec)
    expect_true(got$ok[rec])
  }
  expect_identical(got$n_usable, c(4L, 3L, 1L))
  ## r = 1 is the mean over usable sites; one site with r = 1 is that site
  one <- RADdiversity:::.p_group_mat(P[1], ok[1], 1)
  expect_equal(one$p, P[[1]], tolerance = 1e-12)
  ## several r in one pass give the same as one r at a time
  many <- RADdiversity:::.p_group_mats(P, ok, 1:3)$by_r
  for (r in 1:3)
    expect_equal(many[[as.character(r)]], RADdiversity:::.p_group_mat(P, ok, r)[c("p", "ok")])
})

## The allele sets of every sample a group can give: each set of r sites, and
## each set of 2 gene copies of each chosen site. `copies`: site -> its 4 gene
## copies.
group_samples <- function(copies, sites, r) {
  draws <- lapply(copies[sites], function(x) utils::combn(x, 2, simplify = FALSE))
  unlist(lapply(utils::combn(sites, r, simplify = FALSE), function(s) {
    sets <- list(integer(0))
    for (site in s)
      sets <- unlist(lapply(sets, function(a) lapply(draws[[site]], function(y) union(a, y))),
                     recursive = FALSE)
    sets
  }), recursive = FALSE)
}
## Average shared / only-in-1 / only-in-2 alleles over every pair of samples.
exact_abc <- function(S1, S2) {
  tot <- c(a = 0, b = 0, c = 0)
  for (x in S1) for (y in S2)
    tot <- tot + c(length(intersect(x, y)), length(setdiff(x, y)), length(setdiff(y, x)))
  tot / (length(S1) * length(S2))
}
## Five sites of 2 individuals each at `n_rec` records (the same genotypes at
## every record unless changed), as a haplotype raddiv_vcf object.
five_sites <- function(n_rec = 2L) {
  geno <- list(s1 = list(c(1, 1), c(1, 2)), s2 = list(c(1, 3), c(3, 3)), s3 = list(c(2, 4), c(1, 1)),
               s4 = list(c(1, 1), c(2, 2)), s5 = list(c(1, 5), c(5, 5)))
  ids <- unlist(lapply(names(geno), function(s) paste0(s, "_", 1:2)))
  a1 <- unlist(lapply(geno, function(x) vapply(x, `[`, numeric(1), 1)))
  a2 <- unlist(lapply(geno, function(x) vapply(x, `[`, numeric(1), 2)))
  A1 <- matrix(a1, n_rec, length(a1), byrow = TRUE)
  A2 <- matrix(a2, n_rec, length(a2), byrow = TRUE)
  storage.mode(A1) <- storage.mode(A2) <- "integer"
  dimnames(A1) <- dimnames(A2) <- list(NULL, ids)
  list(H = hap_H(A1, A2, k = 5),
       pops = stats::setNames(lapply(names(geno), function(s) paste0(s, "_", 1:2)), names(geno)),
       copies = lapply(geno, function(x) as.integer(unlist(x))))
}

test_that("equal sites: a, b and c equal the average over every choice of sites and gene copies", {
  ## One RAD locus (two identical records).
  ## Group 1 = sites s1-s3, group 2 = s4-s5; g = 2 copies per site.
  d <- five_sites()
  g1 <- c("s1", "s2", "s3"); g2 <- c("s4", "s5")
  run <- function(...) allele_turnover(d$H, d$pops, g = 2, min_n = 1, group1 = g1,
                                       group2 = g2, verbose = FALSE, ...)$pairwise
  ## one row, with Kalinowski's one standardized number of sites per group:
  ## by default 1, as in his example
  default <- run()
  expect_identical(nrow(default), 1L)
  expect_identical(default$sites_per_group, 1L)
  expect_equal(run(sites_per_group = 1), default)
  for (r in 1:2) {
    exact <- exact_abc(group_samples(d$copies, g1, r), group_samples(d$copies, g2, r))
    row <- run(sites_per_group = r)
    expect_identical(nrow(row), 1L)
    expect_identical(row$sites_per_group, as.integer(r))
    ## the richer group is pop_more: group 1 with 1 site per group, group 2
    ## with 2 (so the direction can differ with the number of sites)
    richer_is_2 <- exact[["c"]] > exact[["b"]]
    expect_identical(richer_is_2, r == 2)
    expect_identical(c(row$pop_more, row$pop_fewer),
                     if (richer_is_2) c("group2", "group1") else c("group1", "group2"))
    expect_equal(c(row$shared, row$only_more, row$only_fewer),
                 unname(exact[if (richer_is_2) c("a", "c", "b") else c("a", "b", "c")]),
                 tolerance = 1e-12, info = paste("r =", r))
  }
  expect_identical(row$sites_more, "s4+s5")
  expect_identical(row$sites_fewer, "s1+s2+s3")
  expect_identical(row$combine, "equal_sites")
  expect_identical(row$g, 2L)
  ## b is Kalinowski's (2004, Eq. 7) count of regionally private alleles:
  ## P_region1 * (1 - P_region2)
  P <- lapply(d$pops, function(ids) RADdiversity:::.p_sampled_mat(
    RADdiversity:::.allele_counts(d$H$A1[1, ids, drop = FALSE], d$H$A2[1, ids, drop = FALSE], 5L), 2))
  all_ok <- rep(list(TRUE), 5)
  G1 <- RADdiversity:::.p_group_mat(P[g1], all_ok[1:3], 2)$p
  G2 <- RADdiversity:::.p_group_mat(P[g2], all_ok[4:5], 2)$p
  expect_equal(row$only_fewer, sum(G1 * (1 - G2)), tolerance = 1e-12)
  expect_equal(row$only_more, sum(G2 * (1 - G1)), tolerance = 1e-12)
  ## and the identity of T holds for groups too
  expect_equal(1 - row$T / 100, (row$only_more - row$only_fewer) /
                 (row$only_more + row$only_fewer) * (1 - row$beta_sim), tolerance = 1e-12)
})

test_that("require_all_sites = FALSE skips a site where it has no data; TRUE drops the record", {
  ## Two RAD loci; at the second, site s2 is untyped. Skipping it there, the
  ## group draws its 2 sites from s1 and s3 only.
  d <- five_sites()
  d$H$locus_raw <- c("L1", "L2")
  d$H$A1[2, d$pops$s2] <- NA
  d$H$A2[2, d$pops$s2] <- NA
  g1 <- c("s1", "s2", "s3"); g2 <- c("s4", "s5")
  skip <- allele_turnover(d$H, d$pops, g = 2, min_n = 1, group1 = g1, group2 = g2,
                          sites_per_group = 2, require_all_sites = FALSE, verbose = FALSE)
  full <- exact_abc(group_samples(d$copies, g1, 2), group_samples(d$copies, g2, 2))
  part <- exact_abc(group_samples(d$copies, c("s1", "s3"), 2), group_samples(d$copies, g2, 2))
  expected <- (full + part) / 2                      # mean over the 2 records
  pw <- skip$pairwise
  expect_identical(pw$records, 2L)
  expect_identical(pw$require_all_sites, FALSE)
  expect_equal(c(pw$shared, pw$only_more, pw$only_fewer), unname(expected[c("a", "c", "b")]),
               tolerance = 1e-12)
  ## the default uses only the record where every site has data
  all_sites <- allele_turnover(d$H, d$pops, g = 2, min_n = 1, group1 = g1, group2 = g2,
                               sites_per_group = 2, verbose = FALSE)$pairwise
  expect_identical(all_sites$records, 1L)
  expect_equal(c(all_sites$shared, all_sites$only_more, all_sites$only_fewer),
               unname(full[c("a", "c", "b")]), tolerance = 1e-12)
  expect_identical(skip$sites$records_with_data, c(2L, 1L, 2L, 2L, 2L))
  ## the summary says sites were skipped, and that s2 has data at half the records
  out <- capture.output(print(summary(skip)))
  expect_true(any(grepl("^  look  sites without data at a record were skipped", out)))
  expect_true(any(grepl("s2 (50%)", out, fixed = TRUE)))
})

test_that("one site per group gives the same result as that pair without groups", {
  pm <- site_popmap()
  all_pairs <- allele_turnover(lg("sim.haps.vcf.gz"), pm, g = 10, verbose = FALSE)$pairwise
  row <- all_pairs[all_pairs$pop_more %in% c("A2", "B1") & all_pairs$pop_fewer %in% c("A2", "B1"), ]
  one <- allele_turnover(lg("sim.haps.vcf.gz"), pm, g = 10, group1 = "A2", group2 = "B1",
                         group_names = c("A2", "B1"), verbose = FALSE)$pairwise
  expect_identical(one$sites_per_group, 1L)
  cols <- setdiff(names(row), c("record_type", "pop_more", "pop_fewer"))
  expect_equal(unlist(one[, cols]), unlist(row[, cols]), tolerance = 1e-12)
  expect_identical(c(one$pop_more, one$pop_fewer), c(row$pop_more, row$pop_fewer))
})

test_that("combine = \"pool\" gives the same result as a popmap with the sites relabeled", {
  pm <- site_popmap()
  pooled <- allele_turnover(lg("sim.haps.vcf.gz"), pm, g = 20,
                            group1 = c("A1", "A2", "A3"), group2 = c("B1", "B2"),
                            group_names = c("popA", "popB"), combine = "pool",
                            require_all_sites = FALSE, verbose = FALSE)
  plain <- allele_turnover(lg("sim.haps.vcf.gz"), lg("popmap.tsv"), g = 20, verbose = FALSE)
  pw <- pooled$pairwise
  expect_identical(pw$combine, "pool")
  expect_true(is.na(pw$sites_per_group))
  expect_identical(pw$sites_more, "B1+B2")
  cols <- names(plain$pairwise)
  expect_equal(pw[, cols], plain$pairwise, tolerance = 1e-12)
  expect_null(pooled$settings$sites_per_group)
  expect_null(pooled$T)                      # no square matrices with groups
  ## by default a record also needs min_n genotyped individuals at every site
  strict <- allele_turnover(lg("sim.haps.vcf.gz"), pm, g = 20,
                            group1 = c("A1", "A2", "A3"), group2 = c("B1", "B2"),
                            combine = "pool", verbose = FALSE)$pairwise
  expect_lte(strict$records, pw$records)
})

test_that("equal richness gives T = 100 and beta_sne = 0 exactly, not off by rounding", {
  set.seed(11)
  a <- stats::runif(2000, 0, 5); b <- stats::runif(2000, 0, 2)
  v <- RADdiversity:::.turnover_from_sums(rep(10, 2000), a, b, b)
  expect_true(all(v[, "beta_sne"] >= 0))
  expect_true(all(v[, "T"] <= 100))
  expect_equal(unname(v[, "T"]), rep(100, 2000), tolerance = 1e-12)
})

test_that("a site with no data is named, and the summary has no -Inf", {
  d <- toy_sites(c(6, 6, 6, 6), n_rec = 40, records_per_locus = 1L, seed = 3)
  d$H$A1[, d$pops$S4] <- NA
  d$H$A2[, d$pops$S4] <- NA
  expect_warning(res <- allele_turnover(d$H, d$pops, g = 8, group1 = c("S1", "S2"),
                                        group2 = c("S3", "S4"), verbose = FALSE),
                 "No genotype at any record: S4. Check that its samples are in the VCF")
  expect_silent(out <- capture.output(print(summary(res)), print(summary(res, details = TRUE))))
  expect_false(any(grepl("Inf", out)))
  expect_true(grepl("No genotype at any record: S4", gsub(" +", " ", paste(out, collapse = " "))))
})

test_that("groups: bad input stops with a message naming the problem", {
  vcf <- lg("sim.haps.vcf.gz")
  pm <- site_popmap()
  run <- function(..., g = 10) allele_turnover(vcf, pm, g = g, verbose = FALSE, ...)
  expect_error(run(group1 = c("A1", "A2")), "Give both `group1` and `group2`")
  expect_error(run(group2 = "B1"), "Give both")
  expect_error(run(group1 = c("A1", "A9"), group2 = "B1"), "Not a population in the popmap.*A9")
  expect_error(run(group1 = c("A1", "B1"), group2 = c("B1", "B2")), "in both groups: B1")
  expect_error(run(group1 = c("A1", "A1"), group2 = "B1"), "lists A1 more than once")
  expect_error(run(group1 = character(0), group2 = "B1"), "`group1` must be the names")
  expect_error(run(group1 = "A1", group2 = "B1", group_names = c("x", "x")),
               "two different names")
  ## a group name that is another site's name would mislabel the output
  expect_error(run(group1 = c("A1", "A2"), group2 = "B1", group_names = c("A3", "B")),
               "\"A3\" is also a population in the popmap")
  expect_error(run(group1 = c("A1", "A2"), group2 = "B1", group_names = c("B1", "x")),
               "\"B1\" is also a population")
  expect_silent(run(group1 = "A1", group2 = "B1", group_names = c("A1", "B1")))
  expect_error(run(group1 = c("A1", "A2"), group2 = "B1", sites_per_group = 2),
               "sites_per_group = 2 is more than the 1 site")
  expect_error(run(group1 = "A1", group2 = "B1", combine = "mean"), "`combine` must be one of")
  expect_error(run(group1 = "A1", group2 = "B1", sites_per_group = 0),
               "`sites_per_group` must be one whole number >= 1")
  expect_error(run(group1 = "A1", group2 = "B1", sites_per_group = 1.5), "one whole number")
  expect_error(run(group1 = c("A1", "A2"), group2 = c("B1", "B2"), sites_per_group = 1:2),
               "one whole number")
  ## the output joins a group's sites with "+", so a "+" in a site name stops
  pm_plus <- stats::setNames(pm, sub("^A1$", "A+1", names(pm)))
  expect_error(allele_turnover(vcf, pm_plus, g = 10, group1 = c("A+1", "A2"), group2 = "B1",
                               verbose = FALSE), "Site name\\(s\\) with \"\\+\": A\\+1")
  expect_error(run(group1 = "A1", group2 = "B1", require_all_sites = NA), "require_all_sites")
  ## g is per site with equal sites, per group when pooled
  expect_error(run(group1 = c("A1", "A2"), group2 = "B1", g = 12), "g is per site")
  expect_silent(allele_turnover(vcf, pm, g = 12, group1 = c("A1", "A2"), group2 = c("B1", "B2"),
                                combine = "pool", verbose = FALSE))
  ## a one-individual site: an error for equal sites; when pooled, an error
  ## only when every site needs min_n individuals (require_all_sites = TRUE)
  pm1 <- c(pm, list(Z = pm$B1[1]))
  pm1$B1 <- pm$B1[-1]
  expect_error(allele_turnover(vcf, pm1, g = 4, group1 = c("A1", "Z"), group2 = "B1",
                               verbose = FALSE), "Site\\(s\\) with fewer than 2 individuals: Z")
  expect_error(allele_turnover(vcf, pm1, g = 4, group1 = c("A1", "Z"), group2 = "B1",
                               combine = "pool", verbose = FALSE), "Z has \\(1\\)")
  expect_silent(allele_turnover(vcf, pm1, g = 4, group1 = c("A1", "Z"), group2 = "B1",
                                combine = "pool", require_all_sites = FALSE, verbose = FALSE))
})

test_that("group settings given without groups, or sites_per_group when pooling, warn", {
  vcf <- lg("sim.haps.vcf.gz")
  pm <- site_popmap()
  expect_warning(allele_turnover(vcf, pm, g = 10, combine = "pool", verbose = FALSE),
                 "`combine` ignored: it applies only when `group1` and `group2`")
  expect_warning(res <- allele_turnover(vcf, pm, g = 10, sites_per_group = 2,
                                        group_names = c("a", "b"), require_all_sites = FALSE,
                                        verbose = FALSE),
                 "`group_names`, `sites_per_group`, `require_all_sites` ignored: they apply")
  expect_null(res$settings$sites_per_group)
  expect_null(res$settings$combine)
  expect_null(res$settings$groups)
  expect_null(res$settings$require_all_sites)
  expect_equal(nrow(res$pairwise), 10L)
  expect_warning(res <- allele_turnover(vcf, pm, g = 10, group1 = c("A1", "A2"),
                                        group2 = c("B1", "B2"), combine = "pool",
                                        sites_per_group = 1, verbose = FALSE),
                 "`sites_per_group` ignored")
  expect_null(res$settings$sites_per_group)
})

test_that("groups: sites left out are reported, numeric site names work, and outdir names the file", {
  pm <- site_popmap()
  said <- capture_messages(res <- allele_turnover(lg("sim.haps.vcf.gz"), pm, g = 10,
                                                  group1 = c("A1", "A2"), group2 = "B1"))
  expect_true(any(grepl("left out (in neither group): A3, B2", said, fixed = TRUE)))
  expect_true(any(grepl("Comparing group1 (2 sites) vs group2 (1 site): g = 10 gene copies per site, 1 site per group",
                        said, fixed = TRUE)))
  expect_identical(res$settings$left_out, c("A3", "B2"))
  expect_identical(res$settings$groups, list(group1 = c("A1", "A2"), group2 = "B1"))
  expect_identical(res$settings$n_pops, 3L)
  expect_null(res$T)
  expect_identical(res$sites$site, c("A1", "A2", "B1"))
  expect_identical(res$sites$individuals, c(5L, 5L, 5L))

  numbered <- stats::setNames(pm, c("1", "2", "3", "4", "5"))
  a <- allele_turnover(lg("sim.haps.vcf.gz"), numbered, g = 10, group1 = 1:3, group2 = 4:5,
                       verbose = FALSE)
  b <- allele_turnover(lg("sim.haps.vcf.gz"), numbered, g = 10, group1 = c("1", "2", "3"),
                       group2 = c("4", "5"), verbose = FALSE)
  expect_identical(a$pairwise, b$pairwise)

  od <- tempfile("turnover-groups-")
  on.exit(unlink(od, recursive = TRUE), add = TRUE)
  res <- allele_turnover(lg("sim.haps.vcf.gz"), pm, g = 10, group1 = c("A1", "A2", "A3"),
                         group2 = c("B1", "B2"), group_names = c("north side", "south"),
                         outdir = od, verbose = FALSE)
  f <- file.path(od, "allele_turnover_groups.haps.north_side_vs_south.tsv")
  expect_identical(res$settings$files, f)
  tab <- utils::read.delim(f, stringsAsFactors = FALSE)
  expect_identical(tab$sites_more, res$pairwise$sites_more)
  expect_identical(tab$combine, "equal_sites")
  expect_identical(tab$g, 10L)
  expect_identical(tab$sites_per_group, 1L)
})

## ---- Checks added after the third review -----------------------------------

test_that("every run's checks and full report warn about genotyping errors", {
  pm <- test_path("fixtures", "small_popmap.tsv")
  haps <- allele_turnover(test_path("fixtures", "small.haps.vcf"), pm, g = 6, verbose = FALSE)
  snps <- allele_turnover(test_path("fixtures", "small.snps.vcf"), pm, g = 6, verbose = FALSE)
  out_h <- capture.output(print(summary(haps)))
  out_s <- capture.output(print(summary(snps)))
  expect_true(any(grepl("^  info  genotyping errors make false rare haplotypes", out_h)))
  expect_true(grepl("(94 with the SNP VCF)", flat(out_h), fixed = TRUE))
  expect_true(any(grepl("^  info  genotyping errors make false rare alleles", out_s)))
  for (res in list(haps, snps)) {
    full <- capture.output(print(summary(res, details = TRUE)))
    expect_true(any(grepl("GENOTYPING ERRORS.", full, fixed = TRUE)))
    expect_false(any(grepl("LINKED LOCI.|_se|jackknife", full)))
    expect_lte(max(nchar(full)), 80L)
  }
  ## the caveat list names errors among the other causes
  expect_true(grepl("more genotyping errors in one population", flat(out_h), fixed = TRUE))
})

test_that("a population with no genotypes is named, not told to try a smaller g", {
  d <- toy_sites(c(5, 5, 5), n_rec = 12, records_per_locus = 2L, seed = 2)
  d$H$A1[, d$pops$S3] <- NA
  d$H$A2[, d$pops$S3] <- NA
  expect_warning(res <- allele_turnover(d$H, d$pops, g = 6, verbose = FALSE),
                 "No genotype at any record: S3. Check that its samples are in the VCF")
  out <- flat(capture.output(print(summary(res))))
  expect_true(grepl("No genotype at any record: S3", out, fixed = TRUE))
  expect_false(grepl("Too few genotypes", out, fixed = TRUE))
  ## a population with genotypes, but never enough for g: try a smaller g
  d2 <- toy_sites(c(5, 5, 5), n_rec = 12, records_per_locus = 2L, seed = 2)
  d2$H$A1[, d2$pops$S3[-1]] <- NA
  d2$H$A2[, d2$pops$S3[-1]] <- NA
  expect_warning(allele_turnover(d2$H, d2$pops, g = 6, min_n = 1, verbose = FALSE),
                 "Too few genotypes at every record: S3. Try a smaller g or min_n.")
})

test_that("with sites skipped, an empty result names its number of sites and the empty sites", {
  d <- toy_sites(c(5, 5, 5, 5), n_rec = 20, records_per_locus = 2L, seed = 5)
  for (s in c("S2", "S4")) {
    d$H$A1[, d$pops[[s]]] <- NA
    d$H$A2[, d$pops[[s]]] <- NA
  }
  expect_warning(
    res <- allele_turnover(d$H, d$pops, g = 6, group1 = c("S1", "S2"),
                           group2 = c("S3", "S4"), sites_per_group = 2,
                           require_all_sites = FALSE, verbose = FALSE),
    paste("with 2 sites per group: none has 2 sites in each group with g = 6 gene copies",
          "and min_n = 2 genotyped individuals. No genotype at any record: S2, S4."),
    fixed = TRUE)
  expect_identical(res$pairwise$records, 0L)
  out <- flat(capture.output(print(summary(res))))
  expect_true(grepl("no usable record for the two groups with 2 sites per group: no record has 2 sites in each group",
                    out, fixed = TRUE))
  ## with 1 site per group (the default) the typed sites S1 and S3 are used
  one <- allele_turnover(d$H, d$pops, g = 6, group1 = c("S1", "S2"), group2 = c("S3", "S4"),
                         require_all_sites = FALSE, verbose = FALSE)
  expect_identical(one$pairwise$records, 20L)
})

test_that(".turnover_need_text() names the sites a record needs when sites are skipped", {
  st <- list(g = 6, min_n = 2, groups = list(a = c("x", "y", "z"), b = c("u", "v", "w")),
             combine = "equal_sites", sites_per_group = 3L, require_all_sites = FALSE)
  f <- RADdiversity:::.turnover_need_text
  expect_match(f(st), "^3 sites in each group with g = 6", perl = TRUE)
  st$require_all_sites <- TRUE
  expect_match(f(st), "at every site of both groups")
})

test_that("a T of NA is explained in the checks", {
  ## Two populations with the same single allele at every record: no
  ## difference to split.
  A1 <- A2 <- matrix(1L, 4, 6, dimnames = list(NULL, c(paste0("a", 1:3), paste0("b", 1:3))))
  pops <- list(A = paste0("a", 1:3), B = paste0("b", 1:3))
  res <- allele_turnover(hap_H(A1, A2, k = 2), pops, g = 4, verbose = FALSE)
  expect_true(is.na(res$pairwise$T))
  out <- flat(capture.output(print(summary(res))))
  expect_true(grepl("neither side shows an allele the other lacks", out, fixed = TRUE))
  expect_true(grepl("T is NA", out, fixed = TRUE))
})

test_that("pooled: records lost to another site's missing data are not blamed on g", {
  d <- toy_sites(c(6, 6, 6, 6), n_rec = 40, records_per_locus = 1L, seed = 5)
  ## S2 has no data at records 1-5 and S4 at records 6-12, so every site has
  ## data at 28 records. No record is lost to g.
  for (m in c("A1", "A2")) {
    d$H[[m]][1:5, d$pops$S2] <- NA
    d$H[[m]][6:12, d$pops$S4] <- NA
  }
  run <- function(H, g) allele_turnover(H, d$pops, g = g, group1 = c("S1", "S2"),
                                        group2 = c("S3", "S4"), combine = "pool",
                                        verbose = FALSE)
  res <- run(d$H, g = 10)
  expect_identical(res$pairwise$records, 28L)
  expect_identical(res$settings$records_all_sites, 28L)
  chk <- RADdiversity:::.turnover_site_data_check(res)
  expect_false(grepl("fewer than g", chk$text))
  expect_true(grepl("Fewest records with data: S4", chk$text, fixed = TRUE))
  ## At records 20 and 21, S1 and S2 keep 2 typed individuals each: every
  ## site has data (min_n = 2), but the pooled group has 8 gene copies < g = 10.
  for (m in c("A1", "A2")) d$H[[m]][20:21, c(d$pops$S1[3:6], d$pops$S2[3:6])] <- NA
  res <- run(d$H, g = 10)
  expect_identical(res$pairwise$records, 26L)
  chk <- RADdiversity:::.turnover_site_data_check(res)
  expect_true(grepl("Every site has data at 28 records; at 2 of them a pooled group has fewer than g = 10",
                    flat(chk$text), fixed = TRUE))
  ## With no missing site, only the records lost to g are named.
  d2 <- toy_sites(c(6, 6, 6, 6), n_rec = 40, records_per_locus = 1L, seed = 5)
  for (m in c("A1", "A2")) d2$H[[m]][20:21, c(d2$pops$S1[3:6], d2$pops$S2[3:6])] <- NA
  chk <- RADdiversity:::.turnover_site_data_check(run(d2$H, g = 10))
  expect_true(grepl("Every site has data at every record. At 2 of them a pooled group has fewer than g = 10",
                    flat(chk$text), fixed = TRUE))
})

test_that("the records of one RAD locus need not be next to each other", {
  d <- toy_sites(c(6, 5, 7), n_rec = 24, records_per_locus = 3L, seed = 8)
  run <- function(H) allele_turnover(H, d$pops, g = 8, verbose = FALSE)$pairwise
  set.seed(2)
  o <- sample(nrow(d$H$A1))
  H <- d$H
  H$A1 <- H$A1[o, , drop = FALSE]
  H$A2 <- H$A2[o, , drop = FALSE]
  for (f in c("locus", "locus_raw", "alleles", "n_alleles")) H[[f]] <- H[[f]][o]
  expect_equal(run(H), run(d$H), tolerance = 1e-12)
})

test_that("pairs are listed lowest T first, with T = NA last", {
  pw <- data.frame(pop_more = c("A", "B", "C", "D"), pop_fewer = "E", T = c(90, 20, NA, 50))
  expect_identical(RADdiversity:::.turnover_sorted(pw)$pop_more, c("B", "D", "A", "C"))
})

test_that("every pair using the same records is said plainly", {
  d <- toy_sites(c(6, 5, 7), n_rec = 24, records_per_locus = 3L, seed = 4)
  out <- flat(capture.output(print(summary(allele_turnover(d$H, d$pops, g = 8, verbose = FALSE)))))
  expect_true(grepl("every pair uses the same 24 records", out, fixed = TRUE))
  expect_false(grepl("fewest:", out, fixed = TRUE))
})

test_that("with no usable record, the advice names a genotype filter from the filter log", {
  st <- list(g = 8L, min_n = 2L, no_data = "S1", untyped = character(0),
             filter_log = data.frame(filter = "filter_genotype_depth"))
  txt <- RADdiversity:::.turnover_empty_advice(st, NULL)
  expect_true(grepl("Try a smaller g or min_n", txt, fixed = TRUE))
  expect_true(grepl("filter_genotype_depth(), which removes genotypes", txt, fixed = TRUE))
})
