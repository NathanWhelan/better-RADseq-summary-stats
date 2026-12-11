###############################################################################
#
#  R/allele_turnover.R -- how much of the difference between two
#  populations' sets of alleles is REPLACEMENT (each has alleles the other
#  lacks), and how much is a difference in RICHNESS (one has fewer alleles,
#  mostly ones the other also has)? A population that loses alleles (after
#  a founder event, or by staying small) keeps mostly alleles its relatives
#  also have and gains almost none of its own.
#
#  THE METHOD, for one pair of populations. Count
#    a  alleles found in both populations
#    b  alleles found only in population 1
#    c  alleles found only in population 2
#  and split the difference between the two allele sets the way Baselga
#  (2010) splits the difference between two species lists:
#    beta_sor = (b + c) / (2a + b + c)       total dissimilarity (Sorensen)
#    beta_sim = min(b, c) / (a + min(b, c))  turnover (Simpson dissimilarity)
#    beta_sne = beta_sor - beta_sim          nestedness-resultant
#                                            dissimilarity (beta_nes in
#                                            Baselga 2010; beta_sne in
#                                            Diniz-Filho et al. 2012)
#    T        = 100 beta_sim / beta_sor      the turnover percentage of
#                                            Diniz-Filho et al. (2012)
#  Diniz-Filho et al. (2012) used this split, with these symbols, on alleles
#  between populations (8 microsatellite loci, 32 individuals in every
#  population "to avoid sampling and rarefaction problems").
#
#  WHAT IT MEASURES. beta_sne is not a measure of nestedness itself
#  (Almeida-Neto et al. 2012; Baselga 2012): it is the part of the
#  difference that comes from a difference in richness rather than from
#  replacement. Diniz-Filho et al. (2012) call it "a proportion of allelic
#  richness difference". With b >= c, Baselga's (2010) formula
#  beta_nes = (b - c) / (2a + b + c) x a / (a + c), divided by beta_sor, gives
#    1 - T/100 = beta_sne / beta_sor = (b - c) / (b + c) x (1 - beta_sim)
#  (checked in the tests). So T is 100 when the two have the same richness,
#  whatever their alleles, and a low T mainly says that they differ in
#  richness (b - c) compared with all the alleles they do not share. Many
#  histories give one population fewer alleles; see the help page and
#  inst/sims/allele_turnover_founder.R.
#
#  RAREFACTION. How many alleles a sample shows depends on how many
#  individuals were sampled, so a, b and c are counted the way the package
#  counts rarefied private alleles (Kalinowski 2004; Szpiech et al. 2008): as
#  EXPECTED counts when each population is cut to g gene copies. With P1 and
#  P2 the chances that an allele appears in g copies from population 1 and 2
#  (.p_sampled_mat() in R/estimators.R):
#    a = sum P1 P2,   b = sum P1 (1 - P2),   c = sum (1 - P1) P2
#  over alleles and records, and Baselga's formulas are applied to the sums.
#  These are Szpiech et al.'s (2008) rarefied counts of alleles private to a
#  set of populations, with only the two populations considered: a for the
#  set {1, 2}, b for {1} and c for {2} (rare_private() on the two
#  populations gives b). b - c = Ar1 - Ar2, the difference in rarefied
#  allelic richness on these records. So the population with more rarefied
#  alleles always has b >= c, and that sets the direction of each pair.
#  Summing over records puts the alleles of every locus into one list, as
#  Diniz-Filho et al. (2012) counted alleles over their 8 loci. One
#  consequence of rarefying: g copies miss some rare alleles, so beta_sim is
#  above 0 and T is below 100 even for two samples of one population
#  (beta_sim about 0.07 at g = 20 in the simulations with the haplotype VCF,
#  about half that with SNPs), and every value changes with g.
#
#  THE PACKAGE'S OWN STEPS (not in the papers above; the help page lists
#  them too, and the summary's WHAT TO REPORT says to name them):
#    1. Rarefied counts in Baselga's formulas. Diniz-Filho et al. kept equal
#       samples instead, though they note that sampling problems are
#       "avoided or solved by rarefaction techniques".
#    2. SNP or RAD-haplotype alleles, where Diniz-Filho et al. used
#       microsatellites.
#    3. Kalinowski's (2004) rarefaction for groups of sites, put into
#       Baselga's formulas.
#    4. require_all_sites = FALSE (skip sites without data at a record).
#    5. Two thresholds in the CHECKS: fewer than half of the records used,
#       and sites' shares of records with data more than 0.1 apart.
#    6. The advice on which VCF to use, from the package's simulation
#       (inst/sims/allele_turnover_founder.R).
#
#  WHICH VCF. The SNP VCF, with every SNP of each RAD locus, is the
#  recommended input (the package's own advice, from its simulations). The
#  package recommends the haplotype VCF for allelic richness and private
#  alleles, which compare one count between populations, so false alleles from
#  errors at the same rate in every population mostly cancel. T is a ratio,
#  and false alleles in both populations look like turnover (part errors of
#  the simulation: at 1% errors in every population, the A-B10 founder pair
#  kept 57% of its difference in T with haplotypes, 88% of its difference in
#  rarefied richness; SNPs 79% and 82%). A RAD locus in the haplotype view
#  carries all its alleles, and a rare haplotype counts as an allele even when
#  each of its SNPs is common. But one miscalled base anywhere in a locus, or
#  a wrong phase, makes a false haplotype, and the SNP view needs no phasing.
#  Genotyping errors make false rare haplotypes: they raised the haplotype
#  view's T more than the SNP view's (A-B5, at 1% of SNP alleles miscalled, T
#  37 -> 62 against 35 -> 48). Errors in ONE population only (part uneven of the
#  simulation) are worse: that population looks richer, so two samples of one
#  population gave T of 90 (haplotypes) and 94 (SNPs) at 0.2% miscalled, 64
#  and 74 at 1%, and a founder pair with the errors in the founded population
#  rose from 46 to 57 (SNPs 44 to 50; at 1%, 87 and 71). Heterozygotes called
#  homozygous did little (T 97 for the no-difference pair with 10% of them
#  miscalled). Every run's CHECKS say so (.turnover_checks()).
#
#  NO STANDARD ERROR. Baselga (2010, 2012) and Diniz-Filho et al. (2012)
#  give none, and none is computed here. An SE over RAD loci alone, as for
#  FST, leaves out which individuals were sampled; one that also covers the
#  individuals would need its own testing. The values describe the samples:
#  compare pairs from one run, with the same g.
#
#  GROUPS OF SITES (group1, group2): Kalinowski's (2004) hierarchical
#  rarefaction, his equation 5: each site cut to g copies and each group to
#  r sites, averaged over every set of r sites (.p_group_mats()). As in
#  Kalinowski, r is one standardized number: by default 1, as in his
#  example (one population per region), and at most the number of sites in
#  the smaller group (sites_per_group). A record is used only where every
#  site of both groups has data, as Kalinowski assumes; require_all_sites =
#  FALSE skips missing sites instead, which gives sites with less data less
#  weight. Or the sites are pooled (combine = "pool").
#
#  Written from the publications below. No code was read or copied from
#  betapart, vegan or ADZE. Checked by tests/testthat/test-allele-turnover.R.
#
#  REFERENCES
#    Almeida-Neto, M., Frensel, D.M.B. & Ulrich, W. (2012) Rethinking the
#      relationship between nestedness and beta diversity: a comment on
#      Baselga (2010). Global Ecology and Biogeography 21: 772-777.
#      https://doi.org/10.1111/j.1466-8238.2011.00709.x
#    Baselga, A. (2010) Partitioning the turnover and nestedness components
#      of beta diversity. Global Ecology and Biogeography 19: 134-143.
#      https://doi.org/10.1111/j.1466-8238.2009.00490.x
#    Baselga, A. (2012) The relationship between species replacement,
#      dissimilarity derived from nestedness, and nestedness. Global Ecology
#      and Biogeography 21: 1223-1232.
#      https://doi.org/10.1111/j.1466-8238.2011.00756.x
#    Diniz-Filho, J.A.F., Collevatti, R.G., Soares, T.N. & Telles, M.P.C.
#      (2012) Geographical patterns of turnover and nestedness-resultant
#      components of allelic diversity among populations. Genetica 140:
#      189-195.
#      https://doi.org/10.1007/s10709-012-9670-9
#    Habel, J.C., Ulrich, W. & Assmann, T. (2013) Allele elimination
#      recalculated: nested subset analyses for molecular biogeographical
#      data. Journal of Biogeography 40: 769-777.
#      https://doi.org/10.1111/jbi.12054
#    Kalinowski, S.T. (2004) Counting alleles with rarefaction: private
#      alleles and hierarchical sampling designs. Conservation Genetics 5:
#      539-543. https://doi.org/10.1023/B:COGE.0000041021.91777.1a
#    Szpiech, Z.A., Jakobsson, M. & Rosenberg, N.A. (2008) ADZE: a
#      rarefaction approach for counting alleles private to combinations of
#      populations. Bioinformatics 24: 2498-2504.
#      https://doi.org/10.1093/bioinformatics/btn478
#
###############################################################################

## ---------------------------------------------------------------------------
## The formulas
## ---------------------------------------------------------------------------

## Not exported. Baselga's (2010) partition from SUMMED rarefied counts over
## `n` records. Vectorized: each argument may be a vector (one value per
## comparison). Returns a matrix with one column per statistic:
##   shared, only_1, only_2               a, b and c per record
##   beta_sor, beta_sim, beta_sne, T      (see the file header)
## A pair with no records (n = 0) is NA throughout. When the two allele sets
## are the same (b + c = 0) there is no difference to split, so T is NA
## while beta_sor, beta_sim and beta_sne are 0.
.turnover_from_sums <- function(n, a, b, c) {
  has_records <- n > 0.5
  per <- function(x) ifelse(has_records, x / n, NA_real_)
  m <- pmin(b, c)
  beta_sor <- ifelse(has_records & (2 * a + b + c) > 0, (b + c) / (2 * a + b + c), NA_real_)
  beta_sim <- ifelse(has_records & (a + m) > 0, m / (a + m), NA_real_)
  ## beta_sor >= beta_sim always; pmax() and pmin() only remove rounding
  ## error when b equals c (beta_sne -1e-16, T 100.0000000001).
  beta_sne <- pmax(beta_sor - beta_sim, 0)
  T_pct <- ifelse(is.finite(beta_sor) & beta_sor > 0, pmin(100 * beta_sim / beta_sor, 100),
                  NA_real_)
  cbind(shared = per(a), only_1 = per(b), only_2 = per(c), beta_sor = beta_sor,
        beta_sim = beta_sim, beta_sne = beta_sne, T = T_pct)
}

## Not exported. .turnover_from_sums() on one set of summed pieces: a
## vector with elements ok (records used), a, b and c. Returns a named
## vector.
.turnover_stats <- function(s) .turnover_from_sums(s[["ok"]], s[["a"]], s[["b"]], s[["c"]])[1L, ]

## Not exported. Per-record rarefied counts for one pair of populations (or
## groups): a records x 4 matrix (ok, a, b, c). `p1`, `p2` are records x
## alleles matrices of the chance each allele is seen (.p_sampled_mat() or
## .p_group_mat()), and `ok` says which records the pair can use; other
## records add 0.
.turnover_record_pieces <- function(p1, p2, ok) {
  p1[!ok, ] <- 0
  p2[!ok, ] <- 0
  cbind(ok = as.numeric(ok), a = rowSums(p1 * p2), b = rowSums(p1 * (1 - p2)),
        c = rowSums((1 - p1) * p2))
}

## Not exported. Which records a population can be used at: at least `min_n`
## genotyped individuals and at least g gene copies (.p_sampled_mat() gives
## an NA row when there are fewer than g).
.turnover_usable <- function(p, n_typed, min_n) n_typed >= min_n & !is.na(p[, 1L])

## Not exported. Kalinowski's (2004, Eq. 5) rarefaction for a GROUP of sites:
## each site cut to g gene copies, and the group cut to r sites. For each
## allele, the chance it is missing from the group is the chance it is
## missing from all r sites, averaged over every set of r sites:
##     P_group = 1 - (1 / C(S, r)) * sum over r-subsets of prod_j Q_j,
## with Q_j = 1 - P_j the chance it is missing from g copies of site j.
## The sum over subsets is the elementary symmetric polynomial e_r(Q), built
## one site at a time (E_t <- E_t + Q_j E_{t-1}), so no subset is listed,
## and one pass gives every r up to the largest asked for.
## Kalinowski assumes every site is typed at every locus. allele_turnover()
## does the same by default (require_all_sites = TRUE: ok_list is then the
## same for every site). With require_all_sites = FALSE, at each record only
## the sites usable there count, and S is their number; a record with fewer
## than r usable sites cannot be used.
##   p_list   one records x alleles matrix per site (.p_sampled_mat())
##   ok_list  one logical vector per site: may the site be used at the record?
##   r        the numbers of sites per group wanted
## Returns list(by_r, n_usable): by_r has one list(p, ok) per r, named by r;
## p is records x alleles, NA where the record cannot be used.
.p_group_mats <- function(p_list, ok_list, r) {
  n_rec <- nrow(p_list[[1L]])
  k <- ncol(p_list[[1L]])
  r_max <- max(r)
  E <- c(list(matrix(1, n_rec, k)), lapply(seq_len(r_max), function(t) matrix(0, n_rec, k)))
  n_usable <- integer(n_rec)
  for (j in seq_along(p_list)) {
    Q <- 1 - p_list[[j]]
    Q[!ok_list[[j]], ] <- 0          # an unusable site joins no subset
    for (t in min(j, r_max):1L) E[[t + 1L]] <- E[[t + 1L]] + Q * E[[t]]
    n_usable <- n_usable + ok_list[[j]]
  }
  by_r <- lapply(r, function(t) {
    ok <- n_usable >= t
    p <- 1 - E[[t + 1L]] / choose(n_usable, t)
    p[!ok, ] <- NA_real_
    list(p = p, ok = ok)
  })
  list(by_r = stats::setNames(by_r, r), n_usable = n_usable)
}

## Not exported. .p_group_mats() for one r: list(p, ok, n_usable).
.p_group_mat <- function(p_list, ok_list, r) {
  out <- .p_group_mats(p_list, ok_list, r)
  c(out$by_r[[1L]], list(n_usable = out$n_usable))
}

## Not exported. Checks `group1`, `group2` and `group_names` before any
## reading: both groups or neither, site names as text, no site listed twice,
## no site in both groups. Returns NULL (no groups) or the two site vectors
## as a list named by `group_names`.
.turnover_check_groups <- function(group1, group2, group_names) {
  if (is.null(group1) && is.null(group2)) return(NULL)
  if (is.null(group1) || is.null(group2))
    stop("Give both `group1` and `group2` (the popmap populations, or sites, in each ",
         "group), or neither to compare every pair of populations.", call. = FALSE)
  if (!(is.character(group_names) && length(group_names) == 2L && !anyNA(group_names) &&
        all(nzchar(group_names)) && group_names[1L] != group_names[2L]))
    stop("`group_names` must be two different names, e.g. c(\"upstream\", \"downstream\") ",
         "(got: ", .show_value(group_names), ").", call. = FALSE)
  one_group <- function(x, arg) {
    if (is.factor(x) || is.numeric(x)) x <- as.character(x)
    if (!is.character(x) || !length(x) || anyNA(x) || !all(nzchar(x)))
      stop("`", arg, "` must be the names of popmap populations (sites), e.g. ", arg,
           " = c(\"site1\", \"site2\") (got: ", .show_value(x), ").", call. = FALSE)
    if (anyDuplicated(x))
      stop("`", arg, "` lists ", paste(unique(x[duplicated(x)]), collapse = ", "),
           " more than once.", call. = FALSE)
    ## The output joins a group's sites with "+" (sites_more, sites_fewer).
    plus <- x[grepl("+", x, fixed = TRUE)]
    if (length(plus))
      stop("Site name(s) with \"+\": ", paste(plus, collapse = ", "), ". The output joins ",
           "a group's sites with \"+\", so rename these populations in the popmap.",
           call. = FALSE)
    x
  }
  groups <- list(one_group(group1, "group1"), one_group(group2, "group2"))
  both <- intersect(groups[[1L]], groups[[2L]])
  if (length(both))
    stop("Site(s) in both groups: ", paste(both, collapse = ", "),
         ". Each site can be in only one group.", call. = FALSE)
  stats::setNames(groups, group_names)
}

## Not exported. Stops when a grouped site is not a population of the popmap
## (with samples in the VCF), and lists the names that are.
.turnover_sites_exist <- function(groups, pop_names) {
  unknown <- setdiff(unlist(groups, use.names = FALSE), pop_names)
  if (length(unknown))
    stop("Not a population in the popmap (or none of its samples is in the VCF): ",
         paste(unknown, collapse = ", "), "\n  The populations are: ",
         paste(utils::head(pop_names, 30), collapse = ", "),
         if (length(pop_names) > 30) sprintf(" ... and %d more", length(pop_names) - 30) else "",
         call. = FALSE)
  invisible(NULL)
}

## Not exported. A group name that is also a popmap population would make the
## output ambiguous ("site3 has fewer alleles": the site or the group?). It is
## allowed only for a group of that one site.
.turnover_names_clash <- function(groups, pop_names) {
  for (k in seq_along(groups)) {
    nm <- names(groups)[k]
    if (nm %in% pop_names && !identical(groups[[k]], nm))
      stop("The group name \"", nm, "\" is also a population in the popmap. Give the ",
           "groups other names with `group_names`, so the output cannot mix them up.",
           call. = FALSE)
  }
  invisible(NULL)
}

## Not exported. "1 site", "2 sites".
.turnover_r_text <- function(r) sprintf("%d site%s", r, if (r == 1L) "" else "s")

## Not exported. Describes a grouped comparison in two parts: `who`, e.g.
## "upstream (3 sites) vs downstream (2 sites)", and `how`, e.g. "g = 16 gene
## copies per site, 1 site per group" (`short = TRUE`: "g = 16 per site, 1
## site per group").
.turnover_groups_text <- function(groups, combine, g, sites_per_group, short = FALSE) {
  n <- lengths(groups)
  plural <- function(k, word) sprintf("%d %s%s", k, word, if (k == 1L) "" else "s")
  who <- paste(sprintf("%s (%s)", names(groups), vapply(n, plural, character(1), "site")),
               collapse = " vs ")
  copies <- if (short) "" else " gene copies"
  how <- if (combine == "pool") sprintf("sites pooled, g = %d%s per group", g, copies)
         else sprintf("g = %d%s per site, %s per group", g, copies,
                      .turnover_r_text(sites_per_group))
  c(who = who, how = how)
}

## Not exported. The sites of each group, and those left out, as
## "name: site1, site2" lines (for print() and the full report).
.turnover_member_lines <- function(st) {
  labels <- c(names(st$groups), if (length(st$left_out)) "left out")
  sites <- c(lapply(st$groups, paste, collapse = ", "),
             if (length(st$left_out)) list(paste(st$left_out, collapse = ", ")))
  entries <- stats::setNames(unlist(sites, use.names = FALSE), paste0(labels, ":"))
  .legend_entries(entries, width = 76L)
}

## Not exported. What a record needs for a pair (or the two groups) to use
## it, for messages. `st` holds g, min_n and, with groups, combine,
## sites_per_group and require_all_sites (a result's settings, or the same
## values while the result is built). With equal sites and sites skipped, a
## record needs sites_per_group sites with data in each group.
.turnover_need_text <- function(st) {
  each <- sprintf("g = %d gene copies and min_n = %d genotyped individuals", st$g, st$min_n)
  if (is.null(st$groups)) return(paste(each, "in both"))
  site_data <- if (st$combine == "pool") sprintf("min_n = %d genotyped individuals", st$min_n)
               else each
  if (st$require_all_sites)
    sprintf("%s at every site of both groups%s", site_data,
            if (st$combine == "pool") sprintf(", and g = %d gene copies per group", st$g) else "")
  else if (st$combine == "pool")
    sprintf("g = %d gene copies and min_n = %d genotyped individuals in each group", st$g, st$min_n)
  else sprintf("%s in each group with %s", .turnover_r_text(st$sites_per_group), each)
}

## Not exported. What to try when a comparison has no usable record. A
## population (or grouped site) with no genotype at any record cannot be
## helped by a smaller g, so it is named with that advice; one that has
## genotypes but never enough for g and min_n gets "try a smaller g".
## `sites` is the result's `sites` table (NULL without groups). st$no_data
## names the populations with no usable record (without groups; with groups
## the sites table says), and st$untyped the populations or sites with no
## genotype at all.
.turnover_empty_advice <- function(st, sites) {
  no_data <- if (!is.null(sites)) sites$site[sites$records_with_data == 0L]
             else st$no_data
  untyped <- st$untyped
  untyped_text <- if (length(untyped))
    sprintf("No genotype at any record: %s. Check that %s samples are in the VCF and genotyped, or leave %s out%s.",
            paste(untyped, collapse = ", "), if (length(untyped) == 1L) "its" else "their",
            if (length(untyped) == 1L) "it" else "them",
            if (is.null(sites)) " of the popmap" else " of the groups")
  thin <- setdiff(no_data, untyped)
  thin_text <- if (length(thin))
    sprintf("Too few genotypes at every record: %s. Try a smaller g or min_n%s.",
            paste(thin, collapse = ", "),
            if (!is.null(sites)) sprintf(", or leave %s out of the groups",
                                         if (length(thin) == 1L) "it" else "them") else "")
  ## A filter that removed genotypes may be why too few are left.
  geno_filters <- intersect(c("filter_genotype_depth", "filter_low_conf_alt"),
                            st$filter_log$filter)
  filter_text <- if (length(geno_filters))
    sprintf("The filter log shows %s, which removes genotypes; a looser setting keeps more.",
            paste0(geno_filters, "()", collapse = " and "))
  if (length(untyped) || length(thin))
    return(paste(c(untyped_text, thin_text, filter_text), collapse = " "))
  paste(c(if (identical(st$combine, "equal_sites")) "Try a smaller g or sites_per_group."
          else "Try a smaller g.", filter_text), collapse = " ")
}

## Not exported. The rarefied samples of a grouped run, before any summing.
## A site "has data" at a record when it has min_n genotyped individuals
## and, with equal sites, g gene copies. With require_all_sites, a record is
## used only where every site of both groups has data.
## Returns
##   comparisons  a list of one list(p1, p2, ok, r): the two groups
##   sites        one row per grouped site: its group, individuals, and the
##                records where it has data
##   untyped      the sites with no genotype at any record
##   records_all_sites  how many records every site has data at
.turnover_group_parts <- function(H, pops, groups, g, min_n, combine, sites_per_group,
                                  require_all_sites) {
  site_names <- unlist(groups, use.names = FALSE)
  named <- stats::setNames(site_names, site_names)
  counts <- .pop_counts(H, pops[site_names])
  n_typed <- .typed_by_pop(H, pops[site_names])
  if (combine == "equal_sites") {
    p_site <- lapply(counts, .p_sampled_mat, g = g)
    rm(counts)
    has_data <- lapply(named, function(s) .turnover_usable(p_site[[s]], n_typed[, s], min_n))
  } else {
    has_data <- lapply(named, function(s) n_typed[, s] >= min_n)
  }
  all_data <- Reduce(`&`, has_data)
  sites <- data.frame(site = site_names, group = rep(names(groups), lengths(groups)),
                      individuals = unname(lengths(pops[site_names])),
                      records_with_data = unname(vapply(has_data, sum, integer(1))),
                      stringsAsFactors = FALSE)
  sites$share_with_data <- sites$records_with_data / nrow(H$A1)
  untyped <- site_names[colSums(n_typed) == 0L]

  if (combine == "equal_sites") {
    ok_site <- if (require_all_sites) lapply(has_data, function(x) all_data) else has_data
    G <- lapply(groups, function(s) .p_group_mat(p_site[s], ok_site[s], sites_per_group))
    comparisons <- list(list(p1 = G[[1L]]$p, p2 = G[[2L]]$p, ok = G[[1L]]$ok & G[[2L]]$ok,
                             r = sites_per_group))
    rm(G)
  } else {
    ## Pooled: each group's individuals as one sample cut to g copies.
    group_counts <- lapply(groups, function(s) Reduce(`+`, counts[s]))
    group_typed <- lapply(groups, function(s) rowSums(n_typed[, s, drop = FALSE]))
    p_grp <- lapply(1:2, function(k) .p_sampled_mat(group_counts[[k]], g))
    ok <- .turnover_usable(p_grp[[1L]], group_typed[[1L]], min_n) &
      .turnover_usable(p_grp[[2L]], group_typed[[2L]], min_n)
    if (require_all_sites) ok <- ok & all_data
    comparisons <- list(list(p1 = p_grp[[1L]], p2 = p_grp[[2L]], ok = ok, r = NA_integer_))
  }
  list(comparisons = comparisons, sites = sites, untyped = untyped,
       records_all_sites = sum(all_data))
}

## ---------------------------------------------------------------------------
## The exported function
## ---------------------------------------------------------------------------

#' Allele turnover: how much of the difference between populations' alleles is replacement?
#'
#' For every pair of populations, or for two groups of sites, splits the
#' difference between their sets of alleles the way Baselga (2010) splits the
#' difference between two species lists, as Diniz-Filho et al. (2012) did for
#' alleles: into **turnover** (`beta_sim`: each population has alleles the
#' other lacks) and **nestedness-resultant dissimilarity** (`beta_sne`: one
#' population has fewer alleles, mostly ones the other also has). `T`, the
#' turnover percentage of Diniz-Filho et al. (2012), is the share of the
#' difference that is turnover. Allele counts are rarefied to `g` gene
#' copies (Kalinowski 2004), so populations with more individuals sampled do
#' not look richer. Putting rarefied counts into Baselga's split is the
#' package's own step (see "The package's own steps").
#' A low `T` means one population has fewer alleles, mostly ones the other
#' also has. Losing alleles in a founder event does this, but so do other
#' histories (see "What T can and cannot tell you"). **Use the SNP VCF**,
#' with every SNP of each RAD locus (see "Which VCF to use").
#'
#' @details
#' **What the numbers mean, with a toy example.** Population A carries
#' alleles 1, 2, 3 and 4. Population B carries alleles 1 and 2. B's alleles
#' are a subset of A's: `beta_sim` is 0, all of the difference is
#' `beta_sne`, and `T` is 0. If B carried alleles 1 and 5 instead, B would
#' have an allele A lacks: that is turnover, and `T` rises. For each pair:
#' * `beta_sor` (Sorensen dissimilarity): the total difference,
#'   `beta_sim + beta_sne`.
#' * `beta_sim` (turnover, the Simpson dissimilarity): of the alleles seen in
#'   `g` gene copies of the poorer population, the share not seen in `g`
#'   copies of the richer one. Because `g` copies miss some rare alleles, it
#'   is above 0 even for two samples of the same population (in the
#'   package's simulations, about 0.04 at `g = 20` with the SNP VCF and 0.07
#'   with the haplotype VCF; more at smaller `g`). Compare it among pairs; do
#'   not read it against 0.
#' * `beta_sne` (nestedness-resultant dissimilarity; `beta_nes` in Baselga
#'   2010, `beta_sne` in Diniz-Filho et al. 2012): the part of the difference
#'   that comes from the poorer population having fewer alleles, not different
#'   ones. Diniz-Filho et al. (2012) call it "a proportion of allelic richness
#'   difference". It is not a measure of nestedness itself (Almeida-Neto et
#'   al. 2012; Baselga 2012; see "Not done here").
#' * `T` = `100 * beta_sim / beta_sor`: the share of the difference, in
#'   percent, that is turnover (Diniz-Filho et al. 2012). It is 100 when the
#'   two populations have the same rarefied allelic richness, whatever their
#'   alleles, and 0 when the poorer one's alleles are a subset of the richer
#'   one's. Baselga's (2010) formula for `beta_nes` gives `1 - T/100 =
#'   (only_more - only_fewer) / (only_more + only_fewer) * (1 - beta_sim)`, so
#'   a low `T` mainly shows a difference in rarefied richness that is not
#'   replacement.
#' * `pop_more` and `pop_fewer`: the pair member with more and fewer rarefied
#'   alleles on the records the pair uses. `only_more` and `only_fewer` are the
#'   alleles per record found only in that population, and `shared` those
#'   found in both (Szpiech et al.'s 2008 rarefied counts of alleles private
#'   to a set of populations, with only the two populations considered).
#'
#' **There is no cut-off.** The values depend on `g` and on the data. In the
#' package's simulations (`inst/sims/allele_turnover_founder.R`; 50
#' generations, no gene flow), the true `T` of a population founded by 5 to
#' 25 individuals and its source was 57-71 at `g = 10`, 37-53 at `g = 20`
#' and 21-36 at `g = 40`. Two samples of one population have a true `T` of
#' 100, but the estimate cannot go above 100, so it averaged 97-98 with 2,000
#' RAD loci and 95-96 with 500. Compare pairs analyzed together, with the
#' same `g`. `beta_sim` and `beta_sne` also change with which records are in
#' the VCF (records where both populations share one common allele lower
#' both), so compare them only within one run; `T` changes much less.
#'
#' **What T can and cannot tell you.** A low `T` says one population has
#' fewer alleles, mostly ones the other also has, with little replacement. It
#' does not say how that came about. In the package's simulations (true
#' values at `g = 20`) a low `T` came from:
#' * a founder event: a population founded by 5 to 25 individuals and its
#'   source gave 37-53;
#' * a long time at small size: a population kept at 100 individuals since it
#'   split from A, never founded from A, gave 35 with A;
#' * gene flow from a small population: a population receiving 10% of its
#'   genes each generation from a population of 100 gave 48 with a sister
#'   that received no migrants (89 at 2%). The small source had lost rare
#'   alleles to drift, so its migrants brought no new alleles and diluted the
#'   rare alleles of the population receiving them, which became the poorer
#'   one;
#' * gene flow that brings new alleles: when the migrants came from a large
#'   population with alleles the two sisters lacked, the population receiving
#'   them became the richer one, and the pair gave 76-84 (the source had an
#'   allele of its own at 1 RAD locus in 5) or 46-55 (at every locus), with
#'   0.5% to 10% migrants a generation. Here neither population lost alleles;
#'   one gained them. Migrants from a large population without alleles of its
#'   own gave 94-97;
#' * pooling: two groups sampled as one "population" gave 69 with a third
#'   group like them (99.6 for two single groups). To compare groups of
#'   sites, use `group1` and `group2` (see "Comparing groups of sites");
#' * more genotyping errors in one population: false rare alleles make it
#'   look richer. Two samples of one population, one of them with 0.2% of
#'   SNP alleles miscalled, gave 90 with the haplotype VCF and 94 with the SNP
#'   VCF (64 and 74 at 1%; see "Which VCF to use").
#'
#' Gene flow the other way, from the richer population into the poorer one,
#' hides a founder event: with 1% migrants per generation from the source, a
#' founded population's `T` rose from 46 to 67, and with 5% to 92. `T`
#' cannot date an event or name the source: a founded population gave as low
#' a `T` with a sister of its source (46) as with the source itself.
#'
#' *Founder events.* A founder event predicts two things: the founded
#' population has fewer alleles than its source, and `T` is low. Finding both
#' is consistent with a founder event, but does not show one, because the
#' other histories above give the same pattern. Use it as one line of
#' evidence, with heterozygosity in the poorer population
#' ([diversity_stats()]; the poorer population is by definition the one with
#' lower rarefied allelic richness, so that is not a separate line), its
#' differentiation ([differentiation_stats()]), geography and history. If
#' the population
#' thought to be founded is not poorer than the proposed source, or `T` is
#' about as high as for two samples of one population, that argues against
#' one narrow history: a recent founding from that source by a few
#' individuals, with no gene flow since. It cannot rule out founder events in
#' general: later gene flow from the source, more founders and genotyping
#' errors all raised `T` in the simulations above.
#'
#' **Which VCF to use: the SNP VCF.** Give this function
#' `populations.snps.vcf`, with every SNP of each RAD locus. The haplotype
#' VCF (`populations.haps.vcf`) also runs, but it is misled more easily:
#' * *Genotyping errors.* One miscalled base anywhere in a RAD locus makes a
#'   haplotype that exists in no population, and it counts as a new rare
#'   allele. At a SNP, a miscall mostly turns one real allele into the
#'   other. With 0.2% of SNP alleles miscalled in every population in the
#'   simulations, the pair founded by 5 and its source rose from `T` = 37 to
#'   44 with haplotypes and from 35 to 38 with SNPs; with 1% miscalled, to 62
#'   and 48.
#' * *Errors that differ between populations.* When some populations were
#'   sequenced in another batch, or at lower read depth, the population with
#'   more errors looks richer. In the simulations (part `uneven`), with
#'   errors in one sample only, two samples of one population (true `T` 100)
#'   gave 90 with haplotypes and 94 with SNPs when 0.2% of SNP alleles were
#'   miscalled, and 64 and 74 at 1%. A founder pair, with the errors in the
#'   founded population, rose from 46 to 57 with haplotypes and from 44 to 50
#'   with SNPs at 0.2%, and to 87 and 71 at 1%.
#' * *Phasing.* In the haplotype VCF, each individual's SNPs at a RAD locus
#'   must be put together into its two haplotypes ("phased"). Stacks'
#'   `gstacks` does this from which alleles occur together in the
#'   individual's own reads (Rochette et al. 2019), not by guessing from the
#'   population. But phasing fails where the reads show more than two
#'   haplotypes, for example from errors or from two copies of a duplicated
#'   locus merged into one, and a wrong phase makes false haplotypes, as
#'   errors do. The `gstacks` log gives the share of loci phased. The SNP VCF
#'   needs no phasing.
#'
#' **Why the SNP VCF here, but the haplotype VCF for allelic richness and
#' private alleles** ([diversity_stats()])? Those compare one count between
#' populations, so false alleles from errors that every population has at
#' the same rate mostly cancel. `T` is a ratio: false alleles in both
#' populations add to both `only_more` and `only_fewer`, and that looks like
#' turnover. In the package's simulations (part `errors`), with 1% of SNP
#' alleles miscalled in every population, the population founded by 10
#' individuals and its source kept 57% of their error-free difference in `T`
#' with the haplotype VCF (`T` rose from 46 to 69), but 88% of their
#' difference in rarefied allelic richness. With the SNP VCF they kept 79% and
#' 82%. Errors that differ between populations misled both, with either VCF.
#'
#' The two VCFs give different values. A RAD locus in the haplotype VCF
#' carries all its haplotypes, often three or more, and a rare haplotype
#' counts as an allele even when each of its SNPs is common. A SNP has two
#' alleles, and the common one is shared by almost every population, so
#' `beta_sim` and `beta_sne` are about half the haplotype values. `T` was
#' about the same in the simulations, but not always in real data: in one
#' real data set, pairs of sites from two different river drainages gave a
#' `T` up to 9 points lower with the SNP VCF than with the haplotype VCF.
#' Compare values only between runs on the same kind of VCF.
#'
#' **Several SNPs on one RAD locus are fine.** All the simulations above kept
#' every SNP of each RAD locus (1 to 5 per locus). Thinning to one SNP per
#' locus (Stacks' `--write-single-snp`, [filter_thin_one_snp()]) leaves fewer
#' alleles to count; it was not simulated. The `loci` column counts the RAD
#' loci a pair's records lie on;
#' [read_stacks_vcf()] reports how many records share each locus (see its
#' `locus_from`).
#'
#' **Whichever VCF you use**, filter genotypes by depth
#' ([filter_genotype_depth()]), and check that read depth and call rates are
#' alike among populations (`fis_by_call_rate` in [diversity_stats()] flags
#' heterozygotes lost where call rates are low). In RAD data, error rates are
#' highest for heterozygotes called homozygous (Bresadola et al. 2020), but
#' these did much less harm here: with 10% of heterozygotes miscalled in one
#' sample, two samples of one population gave a `T` of 97 with either VCF,
#' and the founder pair was unchanged. A lost copy rarely removes a whole
#' allele from a sample; a miscalled base can add a new one. If you also run
#' the haplotype VCF and the two disagree, errors are one possible reason, but
#' not the only one: the two can differ for very different populations (up
#' to 9 points in the real data set above, at high read depth). Agreement
#' does not rule errors out either: at 0.2%, both VCFs gave a lower `T` for
#' two samples of one population (90 and 94, against 98 and 97 without
#' errors).
#'
#' **Close relatives** make a sample look poorer, because relatives carry the
#' same alleles. When every population's sample was 5 full-sib families of 3,
#' the pair founded by 5 and its source rose from `T` = 37 to 47. Relatives in one population's
#' sample only would make that population look poorer than it is, and so
#' could lower `T` (not simulated). Check for relatives with
#' [kinship_check()].
#'
#' A haplotype VCF still runs, and the run, `print()` and `summary()` say
#' which kind was used. Stacks' `populations` writes `populations.snps.vcf`
#' with `--vcf`.
#'
#' **How counts are made.** At each record, both populations are cut to `g`
#' gene copies, as for rarefied private alleles (Kalinowski 2004; Szpiech et
#' al. 2008). The expected number of alleles seen in both samples (`shared`),
#' only in the first, and only in the second are summed over records, so the
#' alleles of every locus form one list, as Diniz-Filho et al. (2012) counted
#' alleles over their 8 loci. Baselga's formulas are applied to the sums. A
#' record counts for a pair only where both populations have at least `min_n`
#' genotyped individuals and `g` gene copies, so each pair uses the records it
#' can. Every pair is cut to the same `g`, so pairs can be compared, but each
#' is counted on its own records: when some populations have much more missing
#' data, compare pairs that use similar numbers of records (the summary gives
#' the range). Use the same `g` as in [diversity_stats()] (see
#' `vignette("workflow")`, "Choosing g").
#'
#' **No standard errors.** The values come without a standard error or
#' interval. Baselga (2010, 2012) and Diniz-Filho et al. (2012) give none:
#' Diniz-Filho et al. computed them for each pair and tested how they change
#' with geographic distance (Mantel tests). Values vary by chance with
#' which RAD loci and which individuals were sampled, and an SE over RAD loci
#' alone, as for FST, leaves out the second. So read small differences
#' between pairs with care.
#'
#' **Comparing groups of sites.** Popmap populations are often collection
#' sites. To ask whether one set of sites holds fewer alleles than another
#' set, mostly ones the other also has, give the two sets as `group1` and
#' `group2`, for example `group1 = c("site1", "site2", "site3")` and
#' `group2 = c("site4", "site5")`. Sites in neither group are left out.
#'
#' Do not simply pool the sites. A group pooled from more sites holds more
#' alleles than any one of its sites, so pooling alone lowers `T`. In the
#' package's simulations (part `groups` of
#' `inst/sims/allele_turnover_founder.R`), 3 pooled sites against 1 site
#' from a region just like theirs gave a `T` of 70 (89 when the sites
#' exchanged 2% migrants each generation), though the two regions did not
#' differ.
#'
#' So by default (`combine = "equal_sites"`) each site is cut to `g` gene
#' copies and each group to the same number of sites, averaged over every
#' choice of that many sites: Kalinowski's (2004, equation 5) rarefaction for
#' populations within regions. As in Kalinowski, that number is one
#' standardized number, `sites_per_group`. The default is 1, as in his
#' example (one population per region); it can be at most the number of
#' sites in the smaller group. Putting these counts into Baselga's formulas is
#' the package's own step.
#' * *1 site per group* (the default): is a typical site of one group poorer
#'   than a typical site of the other? A group with more sites does not look
#'   richer here. In the package's simulations, 3 sites against 1 like them
#'   gave 98-99, and a region founded by 10 individuals gave 86 against a
#'   region like its source. But each site's own history counts: sites that
#'   exchange migrants keep more alleles than an isolated site of the same
#'   size. With 2% migrants each generation among a region's sites, those
#'   sites against 3 samples of one isolated population of the same size gave
#'   81, as low as the founded region with the same migration (82).
#' * *2 or more sites per group*: is a sample of that many sites of one group
#'   poorer than one of the other? Now a group whose sites differ more from
#'   each other also holds more alleles. In the simulations without
#'   migration, 3 separate populations against 3 samples of one population,
#'   with no allele loss in either, gave 99 with 1 site per group, 68 with 2
#'   and 48 with 3 (70 pooled). The founded region gave 71 with 2 sites per
#'   group: no lower than that.
#'
#' **The result describes the sites sampled.** In the simulations, two
#' regions with the same mix of site sizes (50, 100, 200 and 1,000
#' individuals) had a true `T` of 99.9 with all 4 sites and 1 site per
#' group. With 2 sites sampled per region, it depended on which: the median
#' was 83, and 1 choice in 10 gave 56 or less.
#'
#' **Missing sites.** By default (`require_all_sites = TRUE`) a record is
#' used only where every site of both groups has data: `min_n` genotyped
#' individuals and, with equal sites, `g` gene copies. Kalinowski's formula
#' assumes this. `require_all_sites = FALSE`, the package's own option, keeps
#' more records by skipping, at each record, the sites without data (with
#' equal sites, a record then needs `sites_per_group` sites with data in each
#' group). But then sites with data at fewer records count less. In the
#' simulations, two sites of a group of 3, one of them founded, each had no
#' data at 40% of loci. Requiring every site kept 36% of the loci; with 1 site
#' per group `T` averaged 95.2 against a true 95.3 (pooled: 97.5 against
#' 98.4). Skipping sites kept every locus, but gave 96.6 with 1 site per group
#' and 89.3 pooled. In the simulations, sites lacked data at random loci. In
#' real RAD data, a locus drops out more often at a site whose cut site has
#' mutated, so missing data are not random. Requiring every site at least
#' keeps all sites on the same loci. `x$sites` gives each site's records with
#' data.
#'
#' `combine = "pool"` treats each group's individuals as one sample cut to `g`
#' gene copies, the same as relabeling the popmap (with
#' `require_all_sites = FALSE`). Sites with more individuals count more. The
#' summary says `look` whenever a pooled group has 2 or more sites (a rule
#' from the package's simulations): pooling
#' alone lowers `T` when the groups have different numbers of sites, and also
#' when one group's sites differ more from each other (3 separate populations
#' against 3 samples of one population gave 70 pooled, 99 with equal sites and
#' 1 site per group). Use it only when the sites are one population sampled
#' in several places, or to match an earlier analysis.
#'
#' **Filtering.** A minor-allele-count or frequency filter (Stacks'
#' `--min-mac` or `--min-maf`, [filter_mac()], [filter_maf()]) removes rare
#' alleles, which populations lose first. It weakens the signal, so run this
#' on data without such a filter when you can. The summary says `look` when
#' the filter log shows [filter_mac()] or [filter_maf()], or when the data
#' have at least 200 variable records and no allele is seen only once or
#' twice among all popmap individuals (a rule of thumb of the package). On a
#' haplotype
#' VCF, a filter that Stacks applied to SNPs before building the haplotypes
#' may not be detected.
#'
#' **The package's own steps.** These are not in the papers cited above:
#' 1. Rarefied counts in Baselga's formulas. Diniz-Filho et al. (2012) kept
#'    32 individuals in every population instead, though they note that
#'    sampling problems are "avoided or solved by rarefaction techniques".
#' 2. SNP or RAD-haplotype alleles, where Diniz-Filho et al. used 8
#'    microsatellite loci.
#' 3. For groups of sites, Kalinowski's (2004) rarefaction put into Baselga's
#'    formulas, and `require_all_sites = FALSE`.
#' 4. The `look` lines of the summary's CHECKS, whose rules (fewer than half
#'    of the records used; sites' shares of records with data more than 0.1
#'    apart; pooled groups; signs of a minor-allele filter) are rules of thumb
#'    or come from the package's simulations.
#' 5. The advice on which VCF to use, from the package's simulations.
#'
#' **Not done here.** Nestedness itself (is each poorer population's allele
#' set a subset of each richer one's, across all populations at once?) is
#' measured with indices such as NODF (Almeida-Neto et al. 2008), and
#' nested-subset analyses have been used on alleles (Habel et al. 2013). They
#' are other methods, not offered here. Peter & Slatkin's (2013)
#' directionality index psi is a test made for range expansions, and gives a
#' direction. It counts derived alleles, so it needs to know which allele at
#' each SNP is ancestral, usually from an outgroup.
#'
#' **References.** Almeida-Neto, M., Guimaraes, P., Guimaraes, P.R., Loyola,
#' R.D. & Ulrich, W. (2008) A consistent metric for nestedness analysis in
#' ecological systems: reconciling concept and measurement. *Oikos*
#' 117:1227-1239. \doi{10.1111/j.0030-1299.2008.16644.x} --
#' Almeida-Neto, M., Frensel, D.M.B. & Ulrich, W. (2012) Rethinking the
#' relationship between nestedness and beta diversity: a comment on Baselga
#' (2010). *Global Ecology and Biogeography* 21:772-777.
#' \doi{10.1111/j.1466-8238.2011.00709.x} --
#' Baselga, A. (2010) Partitioning the turnover and nestedness
#' components of beta diversity. *Global Ecology and Biogeography* 19:134-143.
#' \doi{10.1111/j.1466-8238.2009.00490.x} --
#' Baselga, A. (2012) The relationship between species replacement,
#' dissimilarity derived from nestedness, and nestedness. *Global Ecology and
#' Biogeography* 21:1223-1232. \doi{10.1111/j.1466-8238.2011.00756.x} --
#' Bresadola, L., Link, V., Buerkle, C.A., Lexer, C. & Wegmann, D. (2020)
#' Estimating and accounting for genotyping errors in RAD-seq experiments.
#' *Molecular Ecology Resources* 20:856-870. \doi{10.1111/1755-0998.13153} --
#' Diniz-Filho, J.A.F., Collevatti, R.G., Soares, T.N. & Telles, M.P.C. (2012)
#' Geographical patterns of turnover and nestedness-resultant components of
#' allelic diversity among populations. *Genetica* 140:189-195. \doi{10.1007/s10709-012-9670-9} --
#' Habel, J.C., Ulrich, W. & Assmann, T. (2013) Allele elimination
#' recalculated: nested subset analyses for molecular biogeographical data.
#' *Journal of Biogeography* 40:769-777. \doi{10.1111/jbi.12054} --
#' Kalinowski, S.T. (2004) Counting alleles with rarefaction: private alleles
#' and hierarchical sampling designs. *Conservation Genetics* 5:539-543.
#' \doi{10.1023/B:COGE.0000041021.91777.1a} --
#' Peter, B.M. & Slatkin, M. (2013) Detecting range expansions from genetic
#' data. *Evolution* 67:3274-3289. \doi{10.1111/evo.12202} --
#' Rochette, N.C., Rivera-Colon, A.G. & Catchen, J.M. (2019) Stacks 2:
#' analytical methods for paired-end sequencing improve RADseq-based
#' population genomics. *Molecular Ecology* 28:4737-4754.
#' \doi{10.1111/mec.15253} --
#' Szpiech, Z.A., Jakobsson, M. & Rosenberg, N.A. (2008) ADZE: a rarefaction
#' approach for counting alleles private to combinations of populations.
#' *Bioinformatics* 24:2498-2504. \doi{10.1093/bioinformatics/btn478}
#'
#' @inheritParams diversity_stats
#' @param vcf Path to the SNP VCF, `populations.snps.vcf` (optionally
#'   gzip-compressed), or the object returned by [read_stacks_vcf()],
#'   optionally passed through `filter_*()` functions. Keep every SNP of each
#'   RAD locus. A haplotype VCF also runs, but genotyping errors and phasing
#'   harm it more (see "Which VCF to use").
#' @param g Rarefaction size in GENE COPIES (10 diploid individuals = 20).
#'   Required; at most twice the size of the smallest population. Use the same
#'   `g` as in [diversity_stats()], and the same `g` for every result you
#'   compare: the values grow with `g`. With groups, `g` is per site
#'   (`combine = "equal_sites"`) or per group (`combine = "pool"`).
#' @param min_n Minimum genotyped individuals each population of a pair needs
#'   at a record for the pair to use that record. Default `2`. With groups,
#'   each site needs it (or, pooled with `require_all_sites = FALSE`, each
#'   group).
#' @param group1,group2 Optional: compare two groups of sites instead of
#'   every pair of populations. Each is a character vector of popmap
#'   population names (usually collection sites), e.g.
#'   `group1 = c("site1", "site2", "site3")`. Give both or neither. A site can
#'   be in only one group; sites in neither group are left out. See
#'   "Comparing groups of sites".
#' @param group_names The two groups' names in the output. Default
#'   `c("group1", "group2")`. A name cannot be another site's name.
#' @param combine How the sites of a group are combined: `"equal_sites"` (the
#'   default; Kalinowski 2004) cuts each site to `g` gene copies and each
#'   group to the same number of sites; `"pool"` pools each group's
#'   individuals. See "Comparing groups of sites".
#' @param sites_per_group For `combine = "equal_sites"`: how many sites each
#'   group is cut to, one whole number (Kalinowski's standardized number of
#'   populations per region). Default `1`, as in Kalinowski's (2004) example;
#'   at most the number of sites in the smaller group. See "Comparing groups
#'   of sites".
#' @param require_all_sites With groups: `TRUE` (the default) uses only
#'   records where every site of both groups has data. `FALSE` keeps more
#'   records by skipping, at each record, the sites without data; sites with
#'   less data then count less. See "Missing sites".
#' @param stem Text in the output file name (`allele_turnover_pairwise.<stem>.tsv`,
#'   or with groups `allele_turnover_groups.<stem>.<group1>_vs_<group2>.tsv`).
#'   By default it comes from the VCF's file name. Required when writing files
#'   from an already-read object, which has no file name. Give a different
#'   `stem` to keep runs with other settings (`g`, `combine`) in one folder.
#' @return An object of class `raddiv_allele_turnover`, a list of:
#'   \describe{
#'     \item{pairwise}{One row per pair of populations: `record_type`
#'       (`"haplotype"` or `"SNP"`), `pop_more`, `pop_fewer`, `g`, `records`
#'       and `loci` (how many records and RAD loci the pair uses), `shared`,
#'       `only_more` and `only_fewer` (alleles per record), `beta_sor`,
#'       `beta_sim`, `beta_sne` and `T` (a percentage). With groups, one row,
#'       with the groups named by `group_names` and also `sites_more` and
#'       `sites_fewer` (each group's sites, joined by "+"), `combine`,
#'       `sites_per_group` (`NA` when pooled) and `require_all_sites`. With no usable record, a pair
#'       keeps the popmap order and its values are `NA`.}
#'     \item{beta_sim, beta_sne, T}{The pairwise values as symmetric matrices
#'       (`NA` on the diagonal). `NULL` with groups.}
#'     \item{private}{An asymmetric matrix: the alleles per record of the row
#'       population that the column population lacks, on the records that pair
#'       uses. `NULL` with groups.}
#'     \item{sites}{With groups: one row per site, with its group, individuals,
#'       and the records where it has data (`records_with_data`,
#'       `share_with_data`). `NULL` otherwise.}
#'     \item{settings}{The settings of this run; with groups, also `groups`
#'       (each group's sites), `combine`, `sites_per_group`,
#'       `require_all_sites` and `left_out`.}
#'   }
#'   Values are stored at full precision. With `outdir`, `pairwise` is written
#'   to `allele_turnover_pairwise.<stem>.tsv` (with groups,
#'   `allele_turnover_groups.<stem>.<group1>_vs_<group2>.tsv`).
#' @section Tables for a paper:
#' `summary(x)$tables$results` is the table the short `summary()` prints: one
#' row per pair (with groups, one row), with
#' `beta_sim`, `beta_sne` and `T` as text. Report `g`, which VCF was used
#' (the SNP VCF) and the numbers of records and RAD loci with it. The other
#' columns are in `x$pairwise`, for a supplement.
#' @examples
#' # A tiny example SNP VCF, with one SNP per RAD locus. With your own data,
#' # keep every SNP of each locus.
#' vcf    <- system.file("extdata", "small.snps.vcf", package = "RADdiversity")
#' popmap <- system.file("extdata", "small_popmap.tsv", package = "RADdiversity")
#' res <- allele_turnover(vcf, popmap, g = 6, verbose = FALSE)
#' res
#' summary(res)
#' summary(res)$tables$results     # the table to put in a paper
#'
#' # Two groups of sites: three upstream sites against three downstream ones.
#' ibd_vcf  <- system.file("extdata", "ibd_example.snps.vcf.gz", package = "RADdiversity")
#' ibd_pops <- system.file("extdata", "ibd_example_popmap.tsv", package = "RADdiversity")
#' grp <- allele_turnover(ibd_vcf, ibd_pops, g = 12,
#'                        group1 = c("site1", "site2", "site3"),
#'                        group2 = c("site4", "site5", "site6"),
#'                        group_names = c("upstream", "downstream"), verbose = FALSE)
#' summary(grp)
#' @seealso [diversity_stats()] for rarefied allelic richness and private
#'   alleles;
#'   [differentiation_stats()] for FST and D; [kinship_check()] to find close
#'   relatives first.
#' @export
allele_turnover <- function(vcf, popmap, g, min_n = 2L, outdir = NULL, stem = NULL,
                            verbose = TRUE, group1 = NULL, group2 = NULL,
                            group_names = c("group1", "group2"),
                            combine = "equal_sites", sites_per_group = 1L,
                            require_all_sites = TRUE) {
  ## ---- 1. Check the arguments (before any slow reading) --------------------
  ## (missing() is FALSE once an argument is changed, so ask now.)
  sites_per_group_given <- !missing(sites_per_group)
  if (missing(g))
    stop("`g` is missing: give the rarefaction size in gene copies, e.g. g = 20 ",
         "for 10 diploid individuals. Use the same g as in diversity_stats().", call. = FALSE)
  g <- .check_count(g, "g", min = 1)
  if (g < 2) stop("g must be at least 2 gene copies.", call. = FALSE)
  min_n <- .check_count(min_n, "min_n", min = 1)
  .check_flag(verbose, "verbose")
  .check_flag(require_all_sites, "require_all_sites")
  .check_run_inputs(vcf, popmap, stem, outdir)
  groups <- .turnover_check_groups(group1, group2, group_names)
  .check_choice(combine, "combine", c("equal_sites", "pool"))
  ## One standardized number of sites per group, as in Kalinowski (2004).
  if (!(is.numeric(sites_per_group) && length(sites_per_group) == 1L &&
        is.finite(sites_per_group) && sites_per_group == round(sites_per_group) &&
        sites_per_group >= 1))
    stop("`sites_per_group` must be one whole number >= 1, e.g. 1 or 2 (got: ",
         .show_value(sites_per_group), ").", call. = FALSE)
  sites_per_group <- as.integer(sites_per_group)
  if (is.null(groups)) {
    unused <- c(if (!missing(group_names)) "group_names", if (!missing(combine)) "combine",
                if (sites_per_group_given) "sites_per_group",
                if (!missing(require_all_sites)) "require_all_sites")
    if (length(unused))
      warning("`", paste(unused, collapse = "`, `"), "` ignored: ",
              if (length(unused) == 1L) "it applies" else "they apply",
              " only when `group1` and `group2` are given.", call. = FALSE)
    combine <- NULL
    sites_per_group <- NULL
    require_all_sites <- NULL
  } else if (combine == "pool") {
    if (sites_per_group_given)
      warning("`sites_per_group` ignored: with combine = \"pool\" all sites of a group ",
              "are pooled.", call. = FALSE)
    sites_per_group <- NULL
  }

  ## ---- 2. Read the data -----------------------------------------------------
  H <- .resolve_H(vcf, verbose = verbose)
  pops <- .resolve_pops(popmap, H$samples, verbose = verbose)
  ## The samples rarefied to g copies ("units"): every population; or, with
  ## groups, each grouped site (equal sites) or each group's pooled
  ## individuals (pool). Sites in neither group are left out.
  left_out <- character(0)
  if (is.null(groups)) {
    drawn <- pops
    unit_word <- "population"
    if (length(pops) < 2) stop("Need at least 2 populations.", call. = FALSE)
  } else {
    .turnover_sites_exist(groups, names(pops))
    .turnover_names_clash(groups, names(pops))
    left_out <- setdiff(names(pops), unlist(groups, use.names = FALSE))
    n_min <- min(lengths(groups))
    if (combine == "pool") {
      drawn <- lapply(groups, function(s) unlist(pops[s], use.names = FALSE))
      unit_word <- "group"
    } else {
      drawn <- pops[unlist(groups, use.names = FALSE)]
      unit_word <- "site"
      if (sites_per_group > n_min)
        stop("sites_per_group = ", sites_per_group, " is more than the ", n_min,
             " site(s) in ", names(groups)[which.min(lengths(groups))],
             ". Each group must have at least that many sites.", call. = FALSE)
    }
  }
  sizes <- lengths(drawn)
  tiny <- names(drawn)[sizes < 2]
  if (length(tiny))
    stop(switch(unit_word, population = "Population", site = "Site", group = "Group"),
         "(s) with fewer than 2 individuals: ",
         paste(tiny, collapse = ", "), "\n  Rarefaction needs at least 2 individuals per ",
         unit_word, ". Drop ", if (is.null(groups)) "these populations or merge them."
         else "these sites from the groups.", call. = FALSE)
  if (g > 2L * min(sizes))
    stop("g = ", g, " gene copies exceeds the smallest ", unit_word, "'s ",
         2L * min(sizes), " (", names(drawn)[which.min(sizes)], "). g is in GENE COPIES: ",
         "10 diploids = 20.",
         if (identical(combine, "equal_sites")) " With groups, g is per site." else "",
         call. = FALSE)
  ## min_n genotyped individuals are needed per population, per site, or
  ## (pooled, without require_all_sites) per group: a smaller sample could
  ## never be used.
  needs_min_n <- if (is.null(groups)) pops
                 else if (combine == "pool" && !require_all_sites) drawn
                 else pops[unlist(groups, use.names = FALSE)]
  too_few <- names(needs_min_n)[lengths(needs_min_n) < min_n]
  if (length(too_few))
    stop("min_n = ", min_n, " genotyped individuals is more than ",
         paste(sprintf("%s has (%d)", too_few, lengths(needs_min_n[too_few])), collapse = ", "),
         ", so no record could be used. Use a smaller min_n.", call. = FALSE)

  n_rec <- nrow(H$A1)
  locus_index <- match(H$locus_raw, unique(H$locus_raw))
  n_loci <- max(locus_index)
  is_haplotype <- .is_haplotype_H(H)
  .inform(verbose, sprintf("  record type: %s", if (is_haplotype)
                             "HAPLOTYPE (some alleles are longer than one base)"
                           else "SNP (recommended for this analysis)"))
  if (is_haplotype)
    .inform(verbose, paste(strwrap(.report_text$turnover_haps_message, width = 78),
                           collapse = "\n"))
  .inform(verbose, sprintf("  %s records on %s RAD loci (%.2f per locus)",
                           .big(n_rec), .big(n_loci), n_rec / n_loci))
  ## Data may have been filtered before reaching this package. A minor-allele
  ## filter removes the rare alleles founders lose (see .prior_filter_signals()
  ## in R/filter_loci.R). Checked on every popmap population, grouped or not:
  ## a filter applied to all samples leaves alleles seen once or twice in a
  ## subset of them.
  prior_filters <- .prior_filter_signals(H, pops)

  ## The settings the messages and reports need (filled in below).
  st <- list(g = g, min_n = min_n, groups = groups, combine = combine,
             sites_per_group = sites_per_group, require_all_sites = require_all_sites)
  if (is.null(groups)) {
    .inform(verbose, sprintf("Rarefying to g = %d gene copies; %d population(s), %d pair(s) ...",
                             g, length(pops), choose(length(pops), 2)))
  } else {
    if (length(left_out))
      .inform(verbose, "  left out (in neither group): ", paste(left_out, collapse = ", "))
    .inform(verbose, "Comparing ", paste(.turnover_groups_text(groups, combine, g,
                                                               sites_per_group),
                                         collapse = ": "), " ...")
  }

  ## ---- 3. Rarefied counts, summed over records -------------------------------
  ## Each comparison (a pair of populations, or the two groups) is the chance
  ## each allele appears in g copies of each side (records x alleles), and
  ## the records it can use.
  sites <- NULL
  if (is.null(groups)) {
    counts <- .pop_counts(H, pops)
    p_pop <- lapply(counts, .p_sampled_mat, g = g)
    rm(counts)
    n_typed <- .typed_by_pop(H, pops)
    usable <- lapply(stats::setNames(names(pops), names(pops)), function(u)
      .turnover_usable(p_pop[[u]], n_typed[, u], min_n))
    ## For the advice when a pair has no usable record.
    st$no_data <- names(pops)[!vapply(usable, any, logical(1))]
    st$untyped <- names(pops)[colSums(n_typed) == 0L]
    sides <- utils::combn(names(pops), 2, simplify = FALSE)
    comparisons <- lapply(sides, function(pr)
      list(p1 = p_pop[[pr[1L]]], p2 = p_pop[[pr[2L]]], ok = usable[[pr[1L]]] & usable[[pr[2L]]],
           r = NA_integer_))
  } else {
    parts <- .turnover_group_parts(H, pops, groups, g, min_n, combine, sites_per_group,
                                   require_all_sites)
    comparisons <- parts$comparisons
    sides <- rep(list(names(groups)), length(comparisons))
    sites <- parts$sites
    st$untyped <- parts$untyped
    st$records_all_sites <- parts$records_all_sites
    rm(parts)
  }
  n_pairs <- length(comparisons)
  rows_r <- vapply(comparisons, `[[`, integer(1), "r")
  ## Each comparison gives 4 sums over its records: ok (records used), a, b
  ## and c (b = only in its first side, c = only in its second), and the
  ## number of RAD loci its records lie on. One comparison at a time, so
  ## memory does not grow with records x pairs (20 populations are 190
  ## pairs).
  totals <- matrix(0, n_pairs, 4L, dimnames = list(NULL, c("ok", "a", "b", "c")))
  loci <- integer(n_pairs)
  for (k in seq_len(n_pairs)) {
    cp <- comparisons[[k]]
    totals[k, ] <- colSums(.turnover_record_pieces(cp$p1, cp$p2, cp$ok))
    loci[k] <- length(unique(locus_index[cp$ok]))
    comparisons[k] <- list(NULL)
  }
  rm(cp, comparisons)

  ## ---- 4. Estimates ---------------------------------------------------------
  ## No standard error: the published method gives none (see the file
  ## header and the help, "No standard errors"). One row per comparison.
  point <- .turnover_from_sums(totals[, "ok"], totals[, "a"], totals[, "b"], totals[, "c"])
  records <- as.integer(round(totals[, "ok"]))
  if (any(records == 0L))
    warning("No record could be used for ",
            if (is.null(groups))
              paste(vapply(sides[records == 0L], paste, character(1), collapse = " and "),
                    collapse = "; ")
            else paste0(paste(names(groups), collapse = " and "),
                        if (identical(combine, "equal_sites"))
                          sprintf(" with %s per group", .turnover_r_text(sites_per_group))),
            ": none has ", .turnover_need_text(st), ". ",
            .turnover_empty_advice(c(st, list(filter_log = H$filter_log)), sites),
            call. = FALSE)

  ## ---- 5. Result tables ------------------------------------------------------
  ## Each row is turned so that pop_more is the side with more rarefied
  ## alleles (b >= c; b - c is the difference in rarefied allelic richness).
  ## A pair with no record keeps the popmap order (every value is NA).
  pairwise <- do.call(rbind, lapply(seq_len(n_pairs), function(k) {
    value <- function(stat) point[k, stat]
    swap <- isTRUE(value("only_2") > value("only_1"))
    more <- if (swap) "only_2" else "only_1"
    fewer <- if (swap) "only_1" else "only_2"
    pop_more <- sides[[k]][if (swap) 2L else 1L]
    pop_fewer <- sides[[k]][if (swap) 1L else 2L]
    ## With groups: which sites each group holds, and how they were combined.
    group_cols <- if (!is.null(groups))
      data.frame(sites_more = paste(groups[[pop_more]], collapse = "+"),
                 sites_fewer = paste(groups[[pop_fewer]], collapse = "+"),
                 combine = combine, sites_per_group = rows_r[k],
                 require_all_sites = require_all_sites, stringsAsFactors = FALSE)
    do.call(cbind, c(
      list(data.frame(record_type = if (is_haplotype) "haplotype" else "SNP",
                      pop_more = pop_more, pop_fewer = pop_fewer, stringsAsFactors = FALSE)),
      if (!is.null(group_cols)) list(group_cols),
      list(data.frame(g = g, records = records[k], loci = loci[k], shared = value("shared"),
                      only_more = value(more), only_fewer = value(fewer),
                      beta_sor = value("beta_sor"), beta_sim = value("beta_sim"),
                      beta_sne = value("beta_sne"), T = value("T")))))
  }))
  rownames(pairwise) <- NULL

  ## The square matrices: every pair of populations (not with groups, where
  ## there is one pair of groups).
  matrices <- list(beta_sim = NULL, beta_sne = NULL, T = NULL, private = NULL)
  if (is.null(groups)) {
    pop_names <- names(pops)
    at <- do.call(rbind, sides)                  # one row per pair: its two names
    ## `above` goes to [side1, side2] and `below` to [side2, side1].
    square <- function(above, below = above) {
      m <- matrix(NA_real_, length(pop_names), length(pop_names),
                  dimnames = list(pop_names, pop_names))
      m[at] <- above
      m[at[, 2:1, drop = FALSE]] <- below
      m
    }
    values <- function(stat) unname(point[, stat])
    for (stat in c("beta_sim", "beta_sne", "T")) matrices[[stat]] <- square(values(stat))
    ## private[i, j]: alleles of i that j lacks (b for side 1, c for side 2).
    matrices$private <- square(values("only_1"), values("only_2"))
  }

  written <- character(0)
  if (!is.null(outdir)) {
    stem <- .derive_stem(vcf, stem)
    ## A grouped run gets its own file name, with the group names, so it does
    ## not replace the table of every pair or of other groups in the folder.
    file <- if (is.null(groups)) sprintf("allele_turnover_pairwise.%s.tsv", stem)
            else sprintf("allele_turnover_groups.%s.%s.tsv", stem,
                         paste(gsub("[^A-Za-z0-9._-]+", "_", names(groups)), collapse = "_vs_"))
    written <- .write_tables(list(pairwise = .round_table(pairwise)), outdir,
                             c(pairwise = file))
  }
  ## n_pops: the popmap populations (sites) analyzed.
  settings <- c(list(n_pops = if (is.null(groups)) length(pops) else length(unlist(groups)),
                     n_records = n_rec, n_loci = n_loci),
                st, list(left_out = left_out, is_haplotype = is_haplotype,
                         prior_filters = prior_filters, filter_log = H$filter_log,
                         files = written))
  structure(c(list(pairwise = pairwise), matrices,
              list(sites = sites, settings = settings)),
            class = "raddiv_allele_turnover")
}

## ---------------------------------------------------------------------------
## print() and summary()
## ---------------------------------------------------------------------------

## Not exported. The line under the RESULTS table: how values were counted,
## and that there is no SE.
.turnover_values_text <- function(st) {
  if (is.null(st$groups)) .report_text$turnover_values_line
  else if (isTRUE(st$require_all_sites)) .report_text$turnover_values_line_groups
  else .report_text$turnover_values_line_groups_skip
}

## Not exported. Text cells for the short tables: beta values with 3
## decimals, T (a percentage) with 1; NA as "NA".
.turnover_fmt <- function(x, digits) ifelse(is.finite(x), sprintf("%.*f", digits, x), "NA")

## Not exported. The record type as the reports name it.
.turnover_vcf_label <- function(st) {
  if (st$is_haplotype) "haplotype VCF; SNP VCF recommended" else "SNP VCF, recommended"
}

## Not exported. How a grouped row is labeled: "1 site", "3 sites" or
## "pooled".
.turnover_row_label <- function(st, r) {
  if (st$combine == "pool") rep("pooled", length(r))
  else vapply(r, .turnover_r_text, character(1))
}

#' @rdname allele_turnover
#' @param x,object A `raddiv_allele_turnover` object, as returned by
#'   `allele_turnover()`.
#' @param ... Ignored.
#' @export
print.raddiv_allele_turnover <- function(x, ...) {
  st <- x$settings
  grouped <- !is.null(st$groups)
  if (!grouped) {
    cat(sprintf("Allele turnover: %d populations, %s records on %s RAD loci, g = %d\n",
                st$n_pops, .big(st$n_records), .big(st$n_loci), st$g))
  } else {
    text <- .turnover_groups_text(st$groups, st$combine, st$g, st$sites_per_group)
    cat(sprintf("Allele turnover between groups of sites: %s records on %s RAD loci\n",
                .big(st$n_records), .big(st$n_loci)))
    cat("  ", text[["who"]], "\n", sep = "")
    cat("  ", text[["how"]], if (st$combine == "equal_sites") " (Kalinowski 2004)", "\n", sep = "")
    cat(paste0("    ", .turnover_member_lines(st), "\n"), sep = "")
  }
  cat("  ", .turnover_vcf_label(st), "\n", sep = "")
  cat("  Baselga (2010) split; T = 100 beta_sim / beta_sor (Diniz-Filho et al. 2012).\n")
  cat("  Rarefied counts in Baselga's split: this package's step. No SE.\n")
  cat("  See ?allele_turnover.\n")
  if (grouped && st$combine == "pool" && length(unique(lengths(st$groups))) > 1L)
    cat("NOTE: pooled groups with different numbers of sites (see summary()).\n")
  else if (grouped && st$combine == "pool" && max(lengths(st$groups)) >= 2L)
    cat("NOTE: pooled groups -- pooling alone can lower T (see summary()).\n")
  pw <- x$pairwise
  if (!grouped) {
    cat("\n$pairwise (lowest T first)\n")
    pw <- .turnover_sorted(pw)
  } else {
    cat("\n$pairwise\n")
  }
  shown <- pw[, c(if (grouped && st$combine == "equal_sites") "sites_per_group", "pop_more",
                  "pop_fewer", "records", "beta_sim", "beta_sne", "T")]
  rounded <- function(df) .round_table(df, digits = 3, round_cols = c(T = 1))
  if (nrow(shown) <= 10) {
    .print_table(rounded(shown))
  } else {
    cat(sprintf("  (first 10 of %d pairs; the full table is x$pairwise)\n", nrow(shown)))
    .print_table(rounded(utils::head(shown, 10)))
  }
  cat("\n")
  if (st$is_haplotype)
    cat("NOTE: haplotype VCF -- the SNP VCF is recommended (see ?allele_turnover).\n")
  if (grouped) cat("x$sites: the data at each site.\n")
  cat("summary(x): what to report and what to check.\n")
  cat("summary(x, details = TRUE): every number explained.\n")
  invisible(x)
}

#' @rdname allele_turnover
#' @param details For `summary()`: `FALSE` (the default) prints a short view --
#'   beta_sim, beta_sne and T, what to report, and a list of checks. `TRUE`
#'   prints the full report, with every column and the notes on
#'   interpretation. Either way, the object returned holds the table the short
#'   view prints, in `$tables$results`.
#' @export
summary.raddiv_allele_turnover <- function(object, details = FALSE, ...) {
  .check_flag(details, "details")
  structure(list(result = object, details = details,
                 tables = list(results = .turnover_results(object, max_rows = Inf)$table)),
            class = "summary.raddiv_allele_turnover")
}

#' @export
print.summary.raddiv_allele_turnover <- function(x, ...) {
  if (isTRUE(x$details)) .turnover_report(x$result) else .turnover_brief(x$result)
  invisible(x)
}

## Not exported. The RESULTS table of the short summary, with beta_sim,
## beta_sne and T as text. Without groups: one row per pair, lowest T
## first, at most `max_rows` pairs. With groups: one row, labeled by the
## sites per group (or "pooled") and the group with fewer alleles.
.turnover_results <- function(res, max_rows = 10L) {
  pw <- res$pairwise
  st <- res$settings
  if (is.null(st$groups)) {
    pw <- .turnover_sorted(pw)
    shown <- utils::head(pw, max_rows)
    tab <- data.frame("more alleles" = shown$pop_more, "fewer alleles" = shown$pop_fewer,
                      stringsAsFactors = FALSE, check.names = FALSE)
  } else {
    shown <- pw
    tab <- data.frame(sites = if (st$combine == "pool") "pooled"
                              else as.character(shown$sites_per_group),
                      "fewer alleles" = shown$pop_fewer, stringsAsFactors = FALSE,
                      check.names = FALSE)
  }
  tab[["beta_sim"]] <- .turnover_fmt(shown$beta_sim, 3L)
  tab[["beta_sne"]] <- .turnover_fmt(shown$beta_sne, 3L)
  tab[["T (%)"]] <- .turnover_fmt(shown$T, 1L)
  rownames(tab) <- NULL
  list(table = tab, n_shown = nrow(shown), n_pairs = nrow(pw))
}

## Not exported. x$pairwise with the lowest T first (most of the difference
## a difference in richness); pairs with T = NA last.
.turnover_sorted <- function(pw) pw[order(pw$T, na.last = TRUE), , drop = FALSE]

## Not exported. Prints the RESULTS heading and table of the short and the
## full summary; returns .turnover_results() invisibly.
.turnover_results_block <- function(res, max_rows) {
  r <- .turnover_results(res, max_rows)
  .section("RESULTS   ", if (is.null(res$settings$groups)) "lowest T first" else "the two groups")
  .print_compact(r$table)
  invisible(r)
}

## Not exported. The minor-allele filter check: `look` when the filter log
## shows filter_mac() or filter_maf(), or when the allele counts look
## filtered; otherwise `ok`. NULL when nothing was checked.
.turnover_mac_check <- function(st) {
  in_log <- !is.null(st$filter_log) &&
    any(st$filter_log$filter %in% c("filter_mac", "filter_maf"))
  advice <- function() .mac_filter_advice(st$filter_log, .report_text$turnover_mac_advice)
  if (in_log) return(.check("look", paste(.report_text$turnover_mac_log_look, advice())))
  pf <- st$prior_filters
  if (is.null(pf)) return(NULL)
  if (isTRUE(pf$looks_mac_filtered))
    .check("look", paste(.report_text$turnover_mac_look, advice()))
  else if (st$is_haplotype) .check("ok", .report_text$turnover_mac_ok_haps)
  else .check("ok", "no minor-allele-count filter detected")
}

## Not exported. The checks of an allele_turnover() result, as .check() lists.
.turnover_checks <- function(res) {
  st <- res$settings
  pw <- res$pairwise
  grouped <- !is.null(st$groups)
  checks <- list(
    if (st$is_haplotype) .check("info", .report_text$turnover_haps_check)
    else .check("ok", "SNP VCF: the recommended input."),
    .check("info", if (st$is_haplotype) .report_text$turnover_errors_check_haps
                   else .report_text$turnover_errors_check_snps),
    .turnover_mac_check(st))
  if (grouped) checks <- c(checks, .turnover_group_checks(res))
  label <- function(i) {
    if (!grouped) paste(pw$pop_more[i], "and", pw$pop_fewer[i])
    else if (st$combine == "pool") "the pooled groups"
    else paste("the two groups with", .turnover_r_text(st$sites_per_group), "per group")
  }
  empty <- which(pw$records == 0L)
  if (length(empty))
    checks[[length(checks) + 1L]] <- .check("look", sprintf(
      "no usable record for %s: no record has %s. %s",
      paste(vapply(empty, label, character(1)), collapse = "; "),
      .turnover_need_text(st), .turnover_empty_advice(st, res$sites)))
  ## T of NA: no allele that one side has and the other lacks, even
  ## rarefied (b + c = 0), so there is no difference to split.
  no_split <- which(pw$records > 0L & is.na(pw$T))
  if (length(no_split))
    checks[[length(checks) + 1L]] <- .check("look", sprintf(
      paste("%s: neither side shows an allele the other lacks, even in g gene copies, so there",
            "is no difference to split and T is NA."),
      paste(vapply(no_split, label, character(1)), collapse = "; ")))
  if (!grouped)
    checks[[length(checks) + 1L]] <- .check("info",
      if (nrow(pw) == 1L) sprintf("the pair uses %s records", .big(pw$records))
      else if (min(pw$records) == max(pw$records))
        sprintf("every pair uses the same %s records", .big(pw$records[1L]))
      else sprintf("pairs use %s to %s records (fewest: %s)", .big(min(pw$records)),
                   .big(max(pw$records)), label(which.min(pw$records))))
  checks[[length(checks) + 1L]] <- .check("info", .report_text$turnover_caveat_check)
  checks
}

## Not exported. What the number of sites per group compares, e.g. "1 site
## per group compares typical single sites" or "3 sites per group compares
## the two whole groups".
.turnover_rows_meaning <- function(st) {
  n <- lengths(st$groups)
  nm <- names(st$groups)
  r <- st$sites_per_group
  sample_text <- if (r == 1L) "single sites" else sprintf("%d-site samples", r)
  what <- if (r == min(n) && n[1L] == n[2L]) {
    if (r == 1L) "the two sites" else "the two whole groups"
  } else if (r == min(n)) {
    sprintf("all of %s with typical %s of %s", nm[which.min(n)], sample_text, nm[which.max(n)])
  } else sprintf("typical %s", sample_text)
  sprintf("%s per group compares %s", .turnover_r_text(r), what)
}

## Not exported. The CHECKS lines of a grouped run: the sites of each group;
## how they were combined; that differences among a group's own sites
## count; that the result describes the sites sampled; and the data at each
## site.
.turnover_group_checks <- function(res) {
  st <- res$settings
  members <- paste(c(sprintf("%s: %s", names(st$groups),
                             vapply(st$groups, paste, character(1), collapse = ", ")),
                     if (length(st$left_out))
                       sprintf("left out: %s", paste(st$left_out, collapse = ", "))),
                   collapse = "; ")
  n <- lengths(st$groups)
  r <- st$sites_per_group
  how <- if (st$combine == "equal_sites" && all(n == 1L)) {
    .check("info", sprintf(.report_text$turnover_groups_single_info, st$g))
  } else if (st$combine == "equal_sites") {
    .check("info", paste0(sprintf(.report_text$turnover_groups_equal_info, st$g,
                                  .turnover_r_text(r)),
                          " ", .turnover_rows_meaning(st), "."))
  } else if (n[1L] != n[2L]) {
    .check("look", paste(.report_text$turnover_pool_look,
                         sprintf("Here the groups have %d and %d sites.", n[1L], n[2L])))
  } else if (max(n) >= 2L) {
    .check("look", .report_text$turnover_pool_look_equal)
  } else .check("info", .report_text$turnover_pool_info)
  several <- if (st$combine == "equal_sites") r >= 2L else max(n) >= 2L
  list(.check("info", members), how,
       if (several) .check("info", .report_text$turnover_groups_own_sites),
       .check("info", .report_text$turnover_site_choice),
       .turnover_site_data_check(res))
}

## Not exported. The check on the data at each site: how many records the
## comparison uses and, when sites without data are skipped
## (require_all_sites = FALSE), how unequal the sites' data are.
.turnover_site_data_check <- function(res) {
  st <- res$settings
  pw <- res$pairwise
  s <- res$sites
  pct <- function(x) sprintf("%.0f%%", 100 * x)
  low <- which.min(s$share_with_data)
  high <- which.max(s$share_with_data)
  if (st$require_all_sites) {
    used <- max(pw$records)
    fewest <- if (s$records_with_data[low] == st$n_records) "Every site has data at every record."
              else sprintf("Fewest records with data: %s (%s).", s$site[low],
                           pct(s$share_with_data[low]))
    ## Pooled, a record also needs g gene copies in each pooled group. Count
    ## only the records where every site has data, so that records lost to
    ## another site's missing data are not blamed on g.
    if (st$combine == "pool" && used < st$records_all_sites)
      fewest <- paste(fewest, if (st$records_all_sites == st$n_records)
        sprintf("At %s of them a pooled group has fewer than g = %d gene copies.",
                .big(st$records_all_sites - used), st$g)
      else sprintf("Every site has data at %s records; at %s of them a pooled group has fewer than g = %d gene copies.",
                   .big(st$records_all_sites), .big(st$records_all_sites - used), st$g))
    text <- sprintf("the comparison uses %s of %s records (%s): those with %s. %s",
                    .big(used), .big(st$n_records), pct(used / st$n_records),
                    .turnover_need_text(st), fewest)
    if (used < 0.5 * st$n_records) .check("look", paste(text, .report_text$turnover_few_records))
    else .check("info", text)
  } else {
    used <- if (nrow(pw) == 1L) sprintf("The comparison uses %s of %s records.",
                                         .big(pw$records), .big(st$n_records))
            else sprintf("Rows use %s to %s of %s records.", .big(min(pw$records)),
                         .big(max(pw$records)), .big(st$n_records))
    text <- sprintf(paste("sites without data at a record were skipped there (require_all_sites",
                          "= FALSE), so a site with data at fewer records counts less. Records",
                          "with data: %s (%s) to %s (%s). %s"),
                    s$site[low], pct(s$share_with_data[low]), s$site[high],
                    pct(s$share_with_data[high]), used)
    if (s$share_with_data[high] - s$share_with_data[low] > 0.1)
      .check("look", paste(text, "(The shares differ by more than 0.1, a rule of thumb of",
                           "this package.) require_all_sites = TRUE (the default) avoids this."))
    else .check("info", text)
  }
}

## Not exported. The short summary(): the RESULTS table, what to report and
## the checks. summary(x, details = TRUE) prints the full report.
.turnover_brief <- function(res) {
  st <- res$settings
  grouped <- !is.null(st$groups)
  if (!grouped) {
    cat(sprintf("ALLELE TURNOVER: %d populations, g = %d (%s)\n",
                st$n_pops, st$g, .turnover_vcf_label(st)))
  } else {
    text <- .turnover_groups_text(st$groups, st$combine, st$g, st$sites_per_group,
                                  short = TRUE)
    cat("ALLELE TURNOVER: ", text[["who"]], "\n", sep = "")
    cat(sprintf("  %s (%s)\n", text[["how"]], .turnover_vcf_label(st)))
  }
  r <- .turnover_results_block(res, max_rows = 10L)
  .legend(.legend_entries(if (!grouped) .report_text$turnover_legend
                          else .turnover_group_legend(st)),
          .turnover_values_text(st),
          if (r$n_shown < r$n_pairs)
            sprintf("Showing the first %d of %d pairs; the full table is x$pairwise.",
                    r$n_shown, r$n_pairs))
  .section("WHAT TO REPORT")
  .legend(.report_text$turnover_report_advice,
          if (grouped) .report_text$turnover_groups_report_advice)
  .section("CHECKS")
  .check_lines(.turnover_checks(res))
  .section(if (grouped) "Not shown here: shared and private alleles, and each site's data."
           else "Not shown here: the alleles shared and private per pair.")
  .legend("summary(x, details = TRUE)   explains every column and check",
          "x$pairwise                   holds every column",
          if (grouped) "x$sites                      the records with data at each site")
  invisible(NULL)
}

## Not exported. The legend of a grouped RESULTS table (.legend_entries()).
.turnover_group_legend <- function(st) {
  legend <- .report_text$turnover_legend_groups
  legend[["sites"]] <- if (st$combine == "pool") .report_text$turnover_legend_pooled
                       else legend[["sites"]]
  legend
}

## Not exported. The full report (summary(x, details = TRUE)). Numbers come
## from the result; the fixed paragraphs are in .report_text.
.turnover_report <- function(res) {
  st <- res$settings
  grouped <- !is.null(st$groups)
  note <- function(...) cat(paste0("  ", c(...), "\n"), sep = "")
  rule <- function(char) cat(strrep(char, 69), "\n", sep = "")
  cat("\n")
  rule("=")
  if (!grouped) {
    cat("  ALLELE TURNOVER --", st$n_pops, "populations,", .big(st$n_records),
        "records on", .big(st$n_loci), "RAD loci\n")
    cat(sprintf("  Rarefied to g = %d gene copies; %s\n", st$g, .turnover_vcf_label(st)))
  } else {
    text <- .turnover_groups_text(st$groups, st$combine, st$g, st$sites_per_group)
    cat("  ALLELE TURNOVER -- two groups of sites,", .big(st$n_records), "records on",
        .big(st$n_loci), "RAD loci\n")
    cat("  ", text[["who"]], "\n", sep = "")
    cat("  ", text[["how"]], if (st$combine == "equal_sites") " (Kalinowski 2004)", "\n",
        sep = "")
    cat("  ", .turnover_vcf_label(st), "\n", sep = "")
  }
  cat("  beta_sor, beta_sim, beta_sne: Baselga (2010); T and use on alleles:\n")
  cat("  Diniz-Filho et al. (2012). Rarefied counts in the split: this package's step.\n")
  rule("=")
  if (grouped) {
    .section("GROUPS")
    note(.turnover_member_lines(st))
    cat("\n")
    note(if (st$combine == "equal_sites") .report_text$turnover_groups_full_equal
         else .report_text$turnover_groups_full_pool)
  }

  .turnover_results_block(res, max_rows = Inf)
  note(.turnover_values_text(st))
  cat("\n")
  rule("-")
  note(.report_text$turnover_full_reading)
  rule("-")
  cat("\n")
  note(.report_text$turnover_full_errors)
  if (st$is_haplotype) {
    cat("\n")
    note(.report_text$turnover_full_haps)
  }

  if (grouped) .turnover_sites_report(res, note)

  cat("\nFULL TABLE -- every column (also in x$pairwise)\n\n")
  pw <- res$pairwise
  label <- paste(pw$pop_more, ">", pw$pop_fewer)
  if (grouped) label <- paste0(.turnover_row_label(st, pw$sites_per_group), ": ", label)
  ## No SE, so one table holds every value; .print_compact() splits it, with
  ## the label repeated, only if it is too wide.
  shown <- pw[, c("records", "loci", "shared", "only_more", "only_fewer", "beta_sor",
                  "beta_sim", "beta_sne", "T")]
  .print_compact(cbind(pair = label, .round_table(shown, round_cols = c(T = 2)),
                       stringsAsFactors = FALSE))
  .legend(.report_text$turnover_counts_note, .report_text$turnover_beta_sor_note)
  note(.report_text$turnover_columns_note)
  if (grouped) note(.report_text$turnover_groups_records_note)
  mac <- .turnover_mac_check(st)
  if (!is.null(mac) && mac$tag == "look") note("", strwrap(mac$text, width = 76))
  if (length(st$files)) cat("\nWrote ", paste(st$files, collapse = " and "), "\n", sep = "")
  cat("\n")
  invisible(NULL)
}

## Not exported. The SITES part of the full report of a grouped run: the
## data at each site.
.turnover_sites_report <- function(res, note) {
  .section("SITES   the data at each site")
  s <- res$sites
  .print_compact(data.frame(site = s$site, group = s$group, individuals = s$individuals,
                            "records with data" = s$records_with_data,
                            "share" = sprintf("%.0f%%", 100 * s$share_with_data),
                            check.names = FALSE, stringsAsFactors = FALSE))
  note(.report_text$turnover_sites_note)
  invisible(NULL)
}
