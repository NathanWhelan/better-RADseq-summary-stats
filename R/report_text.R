###############################################################################
#
#  R/report_text.R -- the fixed paragraphs of the full reports printed by
#  summary() on a result (and by the command-line scripts).
#
#  The report functions (.diversity_report() in R/diversity_stats.R,
#  .het_report() in R/het_between_pops.R, and so on) print the numbers and
#  decide which paragraphs apply; the wording lives here, so it can be read
#  and edited in one place, separately from the code. Each element is a
#  character vector with one element per printed line (the report indents
#  each line by two spaces).
#
###############################################################################

## How often 95% intervals built from the recommended SE held the true value in
## the package's own simulations (inst/sims/uncertainty_sources.R, parts `main`
## and `robust`; the coverage tables in vignette("rationale"), section 4). The
## short summaries quote these ranges. They are the wider ranges over all the
## simulated settings, so nothing is overstated; keep them in step with that
## vignette. The het test's number is its false-positive rate when populations
## do not differ (inst/sims/het_test_null.R; ?het_between_pops).
##   combined  Ho, He, Fis with _se_combined (SE over loci AND individuals)
##   loci      Ar and rarefied private alleles with _se (SE over RAD loci only)
##   het_test  the combined heterozygosity test, nominal 5%
.coverage <- list(combined = "90-99%", loci = "88-96%", het_test = "3-7.5%")

.report_text <- list(

  ## ---- summary() short views, diversity_stats() -------------------------------

  ## What each column of the short RESULTS table is. One entry per column,
  ## printed by .legend_entries() (key, then wrapped text). {g} is the
  ## rarefaction size and {loci} says which loci (or SNPs) the rarefied
  ## private alleles are added up over.
  diversity_legend_snp = c(
    "Ho, He" = "mean observed and expected heterozygosity over SNPs."),
  diversity_legend_hap = c(
    Fis = "inbreeding: 0 = random mating; above 0 = fewer heterozygotes than expected.",
    Ar = "allelic richness: alleles per locus, counted in g = {g} gene copies and averaged over loci."),
  ## The private-allele columns, chosen with summary(x, PA_count = ...). A SNP
  ## VCF gives private SNPs, a haplotype VCF private alleles.
  diversity_legend_private = c(
    "rarefied private alleles" = paste(
      "the expected number of alleles found only in this population, when every",
      "population is cut to g = {g} gene copies at each locus, added up over {loci}.",
      "It is an expected value, so it need not be a whole number."),
    "absolute private alleles" = paste(
      "alleles found only in this population, counting every individual (Stacks'",
      "rule). Bigger samples find more, so compare populations with the rarefied",
      "value."),
    "rarefied private SNPs" = paste(
      "the expected number of SNP alleles found only in this population, when every",
      "population is cut to g = {g} gene copies at each SNP, added up over {loci}.",
      "It is an expected value, so it need not be a whole number."),
    "absolute private SNPs" = paste(
      "SNP alleles found only in this population, counting every individual",
      "(Stacks' rule: its Private column). Bigger samples find more, so compare",
      "populations with the rarefied value.")),
  ## Under the table when both counts are shown.
  diversity_legend_private_both = c(
    "The rarefied value is often higher: an allele carried by a copy or two",
    "elsewhere is often missing from g copies there, so it counts as partly",
    "private."),

  diversity_take_snp_short = c(
    "Get Fis, Ar and private alleles from the haplotype VCF: on SNPs, Ar cannot",
    "pass 2. Never compare Ho or He between the SNP VCF and the haplotype VCF.",
    "Private SNPs and private alleles count different things: report each under",
    "its own name."),
  diversity_take_haplotype_short = c(
    "Get Ho, He and private SNPs from the SNP VCF; haplotype Ho and He are not",
    "comparable. Compare Ar and private alleles only among populations analyzed",
    "together (same run, filters and g)."),

  ## ---- diversity_stats() ----------------------------------------------------

  diversity_complete_case_dropped = c(
    "^ most records were dropped for missing data. complete_case keeps a",
    "record only if genotyped in EVERY individual (Schmidt et al. 2021), so a",
    "few poor libraries can cost most of the dataset. Check the per-individual",
    "table from het_between_pops() (loci_called column) before accepting",
    "this -- or drop complete_case."),

  diversity_available_data = c(
    "Each population's Ho, He and Fis use every locus where that population has at",
    "least min_n genotyped individuals. The number used for each population is",
    "shown while the analysis runs (unless verbose = FALSE)."),

  diversity_se_columns = c(
    "_se: leave one RAD locus out at a time, recompute, and see how much the",
    "answer moves (a jackknife; Weir 1996). It needs no bootstrap and holds the",
    "individuals fixed. _lo and _hi: the middle 95% of the answers when RAD loci",
    "are drawn again at random, many times (a bootstrap over loci). They also",
    "hold the individuals fixed."),

  diversity_se_ind_columns = c(
    "_se_ind columns: leave one INDIVIDUAL out at a time (a jackknife). It holds",
    "the loci fixed. _se_combined = sqrt(_se^2 + _se_ind^2): it counts both which",
    "loci and which individuals were sampled. Report _se_combined for Ho, He and",
    "Fis. For Ar and priv_total, report _se (see the note under those tables). The",
    "percentages under each table are how often a 95% interval held the true",
    "value in the package's simulations (2 populations of 15 individuals, 1,000",
    "loci). More in ?diversity_stats, \"How standard errors are calculated\", and",
    "vignette(\"rationale\"), section 4."),

  diversity_se_loci_only = c(
    "These SEs hold the individuals fixed, because se_individuals = FALSE was set.",
    "For Ho, He and Fis, re-run with se_individuals = TRUE (the default) and",
    "report _se_combined (?diversity_stats)."),

  ## %s is the number of loci in all.
  diversity_ar_n_columns = c(
    "Ar_n: the loci that went into that population's Ar (it has at least g gene",
    "copies typed there). privAr_n: the loci the rarefied private alleles are",
    "added up over (EVERY population has at least min_n individuals and g gene",
    "copies typed there), so privAr_n is the same for every population, never",
    "larger than Ar_n, and can be much smaller when there is missing data.",
    "There are %s loci in all."),

  ## Under each "one small table per statistic" block of the full report. What
  ## to report, and how often a 95% interval from each measure held the true
  ## value in the main simulation (2 populations of 15 individuals, 1,000 loci;
  ## vignette("rationale") section 4, inst/sims/uncertainty_sources.R).
  diversity_block_notes = list(
    Ho = c("Report Ho_se_combined (loci and individuals): its 95% intervals held the truth",
           "93-98% of the time. Ho_se (loci only): 41-96%. Ho_lo to Ho_hi (bootstrap over",
           "loci): 39-95%. Ho_se_ind (individuals only): 88-91%."),
    He = c("Report He_se_combined: 98-99%. He_se alone: 95-96% (He depends mostly on which",
           "loci were typed). He_lo to He_hi: 93-95%. He_se_ind: 72-77%."),
    Fis = c("Report Fis_se_combined: 93-98%. Fis_se alone: 31-94%. Fis_lo to Fis_hi:",
            "30-94%. Fis_se_ind: 92-93%."),
    Ar = c("Report Ar_se (loci only): 93-94%. Ar_lo to Ar_hi: 92-93%. No individual SE is",
           "computed for Ar: it was too wide (1.4 to 1.5 times the true SE)."),
    priv_total = c("priv_total is the rarefied count of the results table: private alleles",
                   "per locus (privAr, in x$richness) added up over the privAr_n loci.",
                   "Report priv_total_se (loci only): the per-locus SE times privAr_n. In",
                   "simulations the per-locus SE held the truth 92-93% of the time; an individual",
                   "SE was far too small (31-36%)."),
    Ho_autosomal = "Report Ho_autosomal_se_combined: the Ho SE times records / sites.",
    He_autosomal = "Report He_autosomal_se_combined: the He SE times records / sites."),

  ## The same, when se_individuals = FALSE (there is no _se_combined to report).
  diversity_block_notes_loci_only = list(
    Ho = "Ho_se counts RAD loci only. The SE to report needs se_individuals = TRUE.",
    He = "He_se counts RAD loci only. The SE to report needs se_individuals = TRUE.",
    Fis = "Fis_se counts RAD loci only. The SE to report needs se_individuals = TRUE.",
    Ar = c("Report Ar_se (loci only): 93-94%. Ar_lo to Ar_hi: 92-93%."),
    priv_total = c("Report priv_total_se (loci only): the per-locus SE times privAr_n. In",
                   "simulations the per-locus SE held the truth 92-93% of the time.")),

  ## Under the richness blocks of the full report.
  diversity_private_absolute = c(
    "priv_absolute is the absolute count: alleles that no individual of another",
    "population carries, counting every individual. This is Stacks' rule, so on a",
    "SNP VCF it should match the Private column of populations.sumstats_summary.tsv",
    "(same popmap, nothing filtered after Stacks). priv_total is often higher, most",
    "of all in small samples and after a MAF filter: an allele carried by a copy or",
    "two in another population is often missing from g copies there, so it counts",
    "as partly private. Compare populations with priv_total: priv_absolute grows",
    "with sample size."),

  diversity_ar_capped = c(
    "NOTE: Ar is capped at 2 because these are biallelic SNPs, so rarefaction",
    "has almost nothing to correct. Run the HAPLOTYPE VCF for Ar and private",
    "alleles worth reporting."),

  diversity_two_estimators = c(
    "He_NeiChesser  (n/(n-1))(1 - sum p^2 - Ho/2n): unbiased at any FIS.",
    "He_2n_corr     (2n/(2n-1))(1 - sum p^2): unbiased only if FIS = 0. This is the",
    "               estimator behind Stacks' `Pi` column."),

  diversity_fis_sensitivity = c(
    "He barely changes between the two. FIS changes about (1 - F)/F times as much,",
    "because FIS divides by the small number the two estimators disagree about.",
    "So Stacks' Pi is safe to quote, but its Fis is not. (Its Fis also has a",
    "second, larger error: it is a mean of per-locus ratios.)"),

  diversity_looks_mac_filtered = c(
    "No variable record has an allele seen only once or twice, so these data look",
    "filtered by minor allele count (a common RAD-seq step). State the threshold in",
    "your methods. Removing rare alleles lowers He per sequenced site, pct_poly, Ar",
    "and rarefied private alleles, and lowers them more in smaller samples. So",
    "compare values only between datasets filtered the same way. It removes most",
    "truly private alleles (in one population of many, a private allele is rare",
    "overall)."),

  ## The advice that follows diversity_looks_mac_filtered, in the full report
  ## and the short summary's check (.mac_filter_advice() picks one). `in_r`
  ## when H$filter_log shows filter_mac() or filter_maf(); %s is that step,
  ## e.g. "filter_mac(min_mac = 3)". `elsewhere` when the log shows neither,
  ## so the filter was applied before the VCF was read.
  diversity_mac_advice = list(
    in_r = paste("For private alleles and private SNPs, run diversity_stats() on the data",
                 "before %s. If Stacks also used --min-maf or --min-mac, re-run it without them."),
    elsewhere = paste("For private alleles and private SNPs, remove the filter where it was",
                      "applied (Stacks populations --min-maf or --min-mac, vcftools, or another",
                      "tool) and run again.")),

  diversity_prior_filters = c(
    "These describe the popmap's individuals as given; samples in the VCF but not",
    "in the popmap are left out (an HWE filter cannot be detected). See",
    "vignette(\"workflow\"), \"If your data were already filtered\"."),

  diversity_fis_by_call_rate = c(
    "Each population's records are grouped by that population's own call rate",
    "there. Inbreeding raises FIS at every record alike. Null alleles",
    "(restriction-site mutations) and allele dropout make heterozygotes look",
    "homozygous or go missing, so they show up as FIS RISING as call rate falls.",
    "If you see that, also report FIS from the well-typed records (complete_case",
    "= TRUE, or a higher min_n), and be careful comparing FIS between",
    "populations: dropout is more common in more diverse populations (Gautier et",
    "al. 2013)."),

  diversity_sites_on_haplotypes = c(
    "`sites` was supplied but this is a HAPLOTYPE VCF, so the autosomal",
    "conversion was SKIPPED: He here is per-tag gene diversity, not per-site,",
    "and dividing by sequenced sites would understate nucleotide diversity.",
    "Re-run on populations.snps.vcf with the same `sites` for He_autosomal."),

  diversity_autosomal_meaning = c(
    "He_autosomal is the same per-site quantity as He above, averaged over every",
    "sequenced site instead of over variant records. That denominator is what",
    "makes it nucleotide diversity (pi). There is no column named `pi`. Compare",
    "it with Stacks' `Pi` from the All-positions block, not the variant-positions",
    "block and not `Exp_Het` (Schmidt et al. 2021).",
    "The SE and interval of a per-site value are those of Ho or He times the same",
    "records / sites multiplier. They leave out uncertainty in how many SNPs",
    "there are per sequenced site, which the value itself also takes as fixed.",
    "`sites` must count the sequenced sites of the loci in these data. Stacks'",
    "Sites does so only if nothing was filtered after populations",
    "(?diversity_stats)."),

  diversity_complete_case_representative = c(
    "them being representative. If missingness is concentrated in a few poor",
    "libraries it is not -- drop complete_case (the default already uses",
    "available data per population) or drop those individuals and re-run."),

  diversity_sites_implausible = c(
    "this run called, which is not a plausible sequenced-site count -- it was",
    "IGNORED rather than used. Pass the `Sites` column of the All-positions",
    "block of populations.sumstats_summary.tsv, which should be orders of",
    "magnitude larger than the number of variant records."),

  diversity_per_ascertained_record = c(
    "Per ASCERTAINED record: the denominator is however many markers this run",
    "called. Valid for comparing these populations to each other and nothing",
    "else. Pass `sites` (the `Sites` column of the All-positions block of",
    "populations.sumstats_summary.tsv) to get the autosomal value."),

  diversity_take_haplotype = c(
    "TAKE FROM THIS RUN:  Fis, Ar, private alleles.",
    "NOT Ho or He. A haplotype locus's gene diversity has a ceiling that rises",
    "with the number of SNPs in the tag, so it changes with read length, enzyme",
    "and SNP calling and cannot be compared across studies. Run",
    "populations.snps.vcf for those. Fis is a ratio, so the scale cancels: that",
    "is why it belongs here.",
    "Ar and private alleles depend on the number of SNPs per locus too",
    "(more SNPs, more possible haplotypes). Compare them only among populations",
    "analyzed together (same run, filters and g), never with other studies. Which",
    "population is richer is reliable; how much richer also depends on SNPs per",
    "locus. The loci averaged over are the ones variable in this run, so adding or",
    "dropping populations from the Stacks run changes them."),

  diversity_take_snp = c(
    "TAKE FROM THIS RUN:  Ho, He, Ho_autosomal, He_autosomal, private SNPs.",
    "Run populations.haps.vcf for Fis, Ar and private alleles: on biallelic SNPs,",
    "rarefied richness cannot pass 2, and Fis is more precise from multi-allelic",
    "loci. Private SNPs and private alleles count different things: report each",
    "under its own name."),

  diversity_take_common = c(
    "Fis is comparable between the two files. Ho and He are NOT: haplotype Ho",
    "asks 'is this tag heterozygous?', per-site Ho asks 'is this site",
    "heterozygous?'. Label every table row with the file it came from.",
    "",
    "Ho and He above are averaged over ALL retained records, including records",
    "where the population does not vary (the 'pooled' denominator, as in Stacks'",
    "Variant-positions block). Do not switch to averaging only over records that",
    "vary within a population: that conditions on the outcome and can reverse a",
    "real difference. pct_poly (percent of records variable in the population)",
    "converts between the two if a reader asks:",
    "    He(pooled) = He(variable in that population) x pct_poly/100   (exactly)"),

  diversity_he_difference_loci = c(
    "CAUTION: this interval treats LOCI as the only replicate (boot=\"loci\") and",
    "holds the individuals fixed. It is a description, not a test. To test a",
    "difference in heterozygosity with both individuals and loci counted, use",
    "het_between_pops()."),

  diversity_he_difference_individuals = c(
    "locus bootstrap -- but it is still not a paired individual-level test. Use",
    "het_between_pops() for the p-value you report."),

  ## ---- het_between_pops() ---------------------------------------------------

  het_failed_individuals = c(
    "Each rests on few loci, yet counts as a full individual in the means and",
    "tests. Heavy missing data usually comes with allele dropout (heterozygosity",
    "biased low, F high). It also lowers its population's call rate, so fewer",
    "loci clear min_call. Remove them from the popmap (or with filter_samples())",
    "if they were not meant to be analyzed."),

  het_confound_positive = c(
    "POSITIVE and significant: individuals with more missing data look LESS",
    "heterozygous, which is the allele-dropout signature. Re-run on a",
    "complete-data locus set (min_call = 1.0) before quoting the test below; if",
    "the difference survives that, it is not a coverage artifact."),

  het_confound_negative = c(
    "NEGATIVE and significant: individuals with more missing data look MORE",
    "heterozygous. That is not allele dropout. Look at the per-individual table",
    "(x$individual_heterozygosity) for outliers, such as a contaminated or mixed",
    "sample, before quoting the test below."),

  het_call_rate_gap = c(
    "WARNING: mean call rate differs between populations by more than 2",
    "percentage points. That asymmetry is itself a candidate explanation."),

  het_sd_among_individuals = c(
    "'sd' is the spread AMONG INDIVIDUALS. That spread divided by sqrt(n) is one",
    "part of the uncertainty in a population mean. It does not shrink as you add",
    "loci, which is why tests over loci alone can be invalid here. The other part",
    "is which loci were typed. The combined test counts both."),

  het_van_dongen = c(
    "This is the point made by Van Dongen (1995, Heredity 74:445-447): the unit",
    "of resampling changes what the bootstrap means, and loci alone are the",
    "wrong unit because they are all measured on the same individuals."),

  het_g2 = c(
    "95% CI: bootstrap over individuals (see ?identity_disequilibrium). A CI above",
    "0 means individuals differ in inbreeding, so standard errors over loci alone",
    "are too small for Ho and Fis: report _se_combined from diversity_stats()",
    "(computed by default)."),

  het_omnibus = c(
    "Welch's one-way ANOVA (unequal variances allowed) and Kruskal-Wallis ask ONE",
    "question: do any of the populations differ? Report it first. If it is not",
    "significant, do not interpret single pairs. If it is, the pairwise tests",
    "below (BH-adjusted) say which populations differ. These overall tests use",
    "individuals only, so with differentiated populations they can reject too",
    "readily: confirm a difference with the pairwise p_combined_BH."),

  het_F_tests = c(
    "The same tests on individual inbreeding, F = 1 - observed/expected",
    "heterozygosity (expected from each individual's own population; see",
    "?individual_inbreeding). Heterozygosity (observed, He x (1 - F)) reflects",
    "DIVERSITY and INBREEDING together; F asks whether they differ in INBREEDING."),

  het_interpretation = c(
    "* Power is limited mainly by the NUMBER OF INDIVIDUALS, not the number of",
    "  loci. At n = 15 vs 10, Welch's test detected a difference in mean F of half",
    "  the among-individual SD 17% of the time, and of 0.8 SD 39% of the time",
    "  (inst/sims/vignette_sims.R). A non-significant result is weak evidence",
    "  of no difference, not evidence of no difference.",
    "* If some individuals are relatives, they are not independent units and",
    "  even this test is anti-conservative. Check relatedness first",
    "  (kinship_check()).",
    "* A single poor-quality library shows up as one individual with unusually",
    "  LOW heterozygosity. Inspect the per-individual table before trusting a",
    "  result, especially at small n where one outlier can drive it."),

  ## ---- differentiation_stats() ----------------------------------------------

  differentiation_se_columns = c(
    "_se: leave one RAD locus out at a time, recompute, and see how much the answer",
    "moves (a jackknife, as in diversity_stats()). _lo and _hi: the middle 95% of",
    "the answers when RAD loci are drawn again at random (a bootstrap over loci).",
    "Both hold the individuals fixed."),

  ## Under the FST and D tables. No simulation has checked how often these
  ## intervals hold the true value; the diversity_stats() SEs have been checked.
  differentiation_block_note = c(
    "Report the SE. It counts RAD loci only, and no simulation has checked how",
    "often its 95% interval holds the true value."),
  differentiation_fis_note = c(
    "FIS here is Weir & Cockerham's, pooled over populations. The FIS to report is",
    "the Fis from diversity_stats() (with Fis_se_combined)."),

  differentiation_one_pop_records = c(
    "they say nothing about differences between populations (or, with one",
    "individual per population, about variation among individuals), and keeping",
    "them would pull FST toward 0 (hierfstat::wc() keeps them; VCFtools and",
    "Stacks' own Fst skip records typed in one population). See ?differentiation_stats."),

  differentiation_d_global_records = c(
    "Why: Jost's D for k populations measures differentiation among those k",
    "populations. A record typed in only some of them measures it among a",
    "different set, and averaging such records in biased the global D low",
    "(0.875 instead of 1 for three completely differentiated populations, one",
    "of them untyped at half the records). Pairwise D is not affected: each",
    "pair uses every record typed in both of its populations."),

  differentiation_haplotype = c(
    "This is a HAPLOTYPE VCF: prefer D (or beta) over FST here -- FST's",
    "ceiling shrinks as marker diversity grows, and haplotype loci are",
    "exactly the highly-variable-marker case that distorts (see",
    "?differentiation_stats and Jost 2008)."),

  ## ---- pi_allsites() ---------------------------------------------------------

  pi_definition = c(
    "pi = sum of pairwise differences / sum of pairwise comparisons, site by",
    "site, among the gene copies typed there (pixy; Korunes & Samuk 2021)"),

  pi_columns = c(
    "_se: leave one RAD locus out at a time and see how much the answer moves (a",
    "jackknife). _lo and _hi: the middle 95% of the answers when RAD loci are drawn",
    "again at random (a bootstrap over loci). sites: sites with at least two typed",
    "gene copies in that population.",
    "pi_nc: the same, but comparing only gene copies from DIFFERENT individuals. At",
    "each site it is Nei & Chesser's He, unbiased when FIS != 0. `pi` (as in pixy and",
    "Stacks' Pi) also compares the two copies inside each individual, so it runs low",
    "when individuals are inbred; quote it only to compare with those tools."),

  ## Under each small table of the full report.
  pi_block_notes = list(
    pi_nc = c("Report pi_nc and pi_nc_se. The SE counts RAD loci only, and no simulation has",
              "checked how often its 95% interval holds the true value."),
    pi = c("pi is for comparing with pixy, VCFtools and Stacks. It runs low when",
           "individuals are inbred."),
    dxy = c("dxy compares only copies from different individuals, so inbreeding does not",
            "affect it. Report dxy_se (loci only; not checked by simulation)."),
    da_nc = "Report da_nc. It is dxy minus the mean pi_nc of the two populations.",
    da = c("da is dxy minus the mean pi, so it comes out a little high when individuals",
           "are inbred.")),

  ## ---- isolation_by_distance() -----------------------------------------------

  ibd_mantel = c(
    "How the test works: the populations are shuffled among the geographic",
    "positions and r is recomputed each time. p is the share of these orderings",
    "that give an r at least as large as the data's. Pairs share populations, so",
    "this replaces the ordinary test of a correlation (Mantel 1967). This simple",
    "Mantel test is valid for isolation by distance (Guillot & Rousset 2013)."),

  ibd_1d = c(
    "1-D habitat (a river, a coastline): genetic values are compared with the",
    "distance itself. Under isolation by distance, FST/(1-FST) then rises in a",
    "straight line with distance (Rousset 1997). If the populations are spread",
    "over an area, use habitat = \"2D\"."),

  ibd_2d = c(
    "2-D habitat (an area): genetic values are compared with the natural log of",
    "the distance. Under isolation by distance, FST/(1-FST) then rises in a",
    "straight line with ln(distance) (Rousset 1997). If the populations lie",
    "along a river or a coastline, use habitat = \"1D\"."),

  ibd_slope = c(
    "The slope is a least-squares line through all pairs. 1/slope estimates",
    "4 x density x sigma^2 (1-D) or 4 x pi x density x sigma^2 (2-D), where",
    "density is individuals per unit of length or area and sigma^2 is the mean",
    "squared parent-offspring distance along one axis (Rousset 1997). This holds",
    "best for pairs farther apart than sigma, near equilibrium. The slope has no",
    "SE here; Genepop (Rousset 2008) gives a bootstrap interval for it."),

  ibd_d = c(
    "D is used as it is. For two populations with similar diversity, D equals",
    "FST/(1-FST) x Hs/(1-Hs), so D already rises in a straight line under",
    "isolation by distance; D/(1-D) would bend the line. The slope of D",
    "describes the pattern; only the FST slope estimates dispersal (see",
    "vignette(\"rationale\"))."),

  ibd_partial = c(
    "Partial Mantel tests (which try to control for a third distance matrix)",
    "are not offered: they are not valid for spatially structured data",
    "(Guillot & Rousset 2013)."),

  ## ---- allele_turnover() ---------------------------------------------------

  ## Printed when the run starts on a haplotype VCF (wrapped to the screen).
  ## The SNP VCF is recommended: misled less by genotyping errors (part
  ## uneven of inst/sims/allele_turnover_founder.R), with no phasing.
  turnover_haps_message = paste(
    "This is a haplotype VCF (or a SNP VCF with indels, which ?read_stacks_vcf",
    "asks you to remove). The SNP VCF is recommended for allele turnover:",
    "one miscalled base anywhere in a RAD locus, or a wrong phase, makes a false",
    "haplotype, which counts as a new rare allele. Use populations.snps.vcf with",
    "every SNP of each RAD locus (see ?allele_turnover, \"Which VCF to use\")."),

  ## The CHECKS line of the short summary on a haplotype VCF (info: the
  ## result is sound if errors are few and phasing is right).
  turnover_haps_check = paste(
    "haplotype VCF (alleles longer than one base; indels in a SNP VCF also do",
    "this): the SNP VCF is recommended. One miscalled base anywhere in a",
    "RAD locus, or a wrong phase, makes a false haplotype, so the haplotype VCF",
    "is misled more easily. Run allele_turnover() on populations.snps.vcf, with",
    "every SNP of each RAD locus."),

  ## The CHECKS line on genotyping errors, on every run (haplotype or SNP
  ## VCF). Numbers: inst/sims/allele_turnover_founder.R, part uneven (errors
  ## in one population only; A-A2 has a true T of 100).
  turnover_errors_check_haps = paste(
    "genotyping errors make false rare haplotypes. A population with more errors",
    "(another sequencing batch, lower read depth) looks richer, which can lower",
    "T for a pair that does not differ or raise it after a founder event: in",
    "simulations, 0.2% of SNP alleles miscalled in one of two samples of one",
    "population gave T = 90 (94 with the SNP VCF). Filter genotypes by depth,",
    "and check that depth and call rates are alike among populations."),
  turnover_errors_check_snps = paste(
    "genotyping errors make false rare alleles. A population with more errors",
    "(another sequencing batch, lower read depth) looks richer, which can lower",
    "T for a pair that does not differ or raise it after a founder event: in",
    "simulations, 0.2% of SNP alleles miscalled in one of two samples of one",
    "population gave T = 94 (90 with the haplotype VCF). Filter genotypes by",
    "depth, and check that depth and call rates are alike among populations."),

  ## The full report on a haplotype VCF.
  turnover_full_haps = c(
    "HAPLOTYPE VCF. The SNP VCF is recommended. One miscalled base anywhere in a",
    "RAD locus makes a haplotype that exists in no population, and a wrong phase",
    "does the same; each counts as a new rare allele. In the package's",
    "simulations, errors in one population misled the haplotype VCF more than",
    "the SNP VCF. See ?allele_turnover, \"Which VCF to use\"."),

  ## The full report, on every run: genotyping errors.
  turnover_full_errors = c(
    "GENOTYPING ERRORS. A miscalled allele is a false rare allele (in the",
    "haplotype VCF, a false haplotype), so the population with more errors",
    "looks richer. Errors that differ between populations, for example from",
    "another sequencing batch or lower read depth, can lower T for a pair that",
    "does not differ, or raise it after a founder event. In the package's",
    "simulations, with errors in one sample only, two samples of one population",
    "(true T = 100) gave T = 90 with haplotypes and 94 with SNPs when 0.2% of",
    "SNP alleles were miscalled, and 64 and 74 at 1%. Heterozygotes called",
    "homozygous (too few reads) did much less: T = 97 with 10% of them",
    "miscalled. Filter genotypes by depth, and check that read depth and call",
    "rates are alike among populations. If you also run the haplotype VCF and",
    "the two disagree, errors are one possible reason, but very different",
    "populations can also give different values with the two VCFs."),

  ## One entry per value column of the short RESULTS table (.legend_entries()).
  turnover_legend = c(
    "beta_sim" = paste(
      "turnover (Baselga's Simpson dissimilarity): the share of the alleles seen",
      "in g copies of the poorer population that g copies of the richer one",
      "miss. Above 0 even for two samples of one population, because g copies",
      "miss rare alleles."),
    "beta_sne" = paste(
      "nestedness-resultant dissimilarity (Baselga): the part of the difference",
      "that comes from the poorer population having fewer alleles, not",
      "different ones."),
    "T (%)" = paste(
      "the turnover percentage (Diniz-Filho et al. 2012), 100 x beta_sim /",
      "beta_sor: the share of the difference that is replacement. 100 when both",
      "have the same rarefied richness; low when the poorer one's alleles are",
      "mostly ones the richer one also has. There is no cut-off; compare pairs",
      "within this run. When T is near 100, which population has fewer alleles",
      "can change by chance.")),

  ## The same for groups of sites. "sites" is replaced by
  ## turnover_legend_pooled when the sites were pooled.
  turnover_legend_groups = c(
    "sites" = paste(
      "how many sites of each group are counted together (sites_per_group),",
      "averaged over every choice of that many sites (Kalinowski 2004)."),
    "fewer alleles" = paste(
      "the group with fewer rarefied alleles; the other has more."),
    "beta_sim" = paste(
      "turnover (Simpson dissimilarity): the share of the alleles seen in the",
      "poorer group's sample that the richer group's sample misses."),
    "beta_sne" = paste(
      "nestedness-resultant dissimilarity: the part of the difference that comes",
      "from the poorer group having fewer alleles, not different ones."),
    "T (%)" = paste(
      "100 x beta_sim / beta_sor (Diniz-Filho et al. 2012): 100 when both have",
      "the same rarefied richness; low when the poorer group's alleles are",
      "mostly ones the richer group also has. There is no cut-off. When T is",
      "near 100, which group has fewer alleles can change by chance.")),
  turnover_legend_pooled = paste(
    "pooled: all of a group's individuals form one sample, cut to g gene copies."),

  ## The line under the RESULTS table (.turnover_values_text()).
  turnover_values_line = c(
    "Alleles are counted in g gene copies per population (rarefied). No SE:",
    "Baselga (2010) and Diniz-Filho et al. (2012) give none (see",
    "?allele_turnover, \"No standard errors\"). Values change with g; compare",
    "pairs within one run."),
  turnover_values_line_groups = c(
    "Each site is counted in g gene copies (rarefied). No SE: Baselga (2010) and",
    "Diniz-Filho et al. (2012) give none (see ?allele_turnover, \"No standard",
    "errors\"). The result describes the sites sampled."),
  turnover_values_line_groups_skip = c(
    "Each site is counted in g gene copies (rarefied). No SE: Baselga (2010) and",
    "Diniz-Filho et al. (2012) give none (see ?allele_turnover, \"No standard",
    "errors\"). Sites were skipped where they had no data, which can bias the",
    "result (see ?allele_turnover, \"Missing sites\"). The result describes the",
    "sites sampled."),

  turnover_report_advice = c(
    "Report beta_sim, beta_sne and T, g, the numbers of records and RAD loci, and",
    "which VCF was used (SNP VCF recommended). Say that a low T shows that most",
    "of the difference is one population having fewer alleles, mostly ones the",
    "other also has, not why. Cite Baselga (2010) for the split, Diniz-Filho et",
    "al. (2012) for T and its use on alleles, and Kalinowski (2004) and Szpiech",
    "et al. (2008) for the rarefied counts. Say that putting rarefied counts of",
    "SNP (or RAD-haplotype) alleles into Baselga's formulas is this package's",
    "step: Diniz-Filho et al. used microsatellites and equal samples."),

  turnover_caveat_check = paste(
    "a low T means most of the difference is one population having fewer",
    "alleles, mostly ones the other also has. Losing alleles in a founder event",
    "does this, but in the package's simulations so did a long time at small",
    "size, heavy gene flow from a",
    "small population that has lost rare alleles (the migrants bring none and",
    "dilute the receiving population's rare alleles, making it poorer), gene",
    "flow that brings new alleles (making the receiving population richer), a",
    "richer sample pooled from several sites, and more genotyping errors in one",
    "population. Gene flow from the richer population into the poorer one",
    "raises T (see ?allele_turnover)."),

  ## The CHECKS line when no filter is detected on a haplotype VCF.
  turnover_mac_ok_haps = paste(
    "no sign of a minor-allele-count filter in the allele counts (a filter Stacks",
    "applied to SNPs before it built the haplotypes may not show here; check the",
    "populations command)"),

  turnover_mac_look = paste(
    "the data look filtered by minor allele count (no allele is seen only once or",
    "twice). Populations lose rare alleles first, so this filter weakens the signal."),
  turnover_mac_log_look = paste(
    "the filter log shows a minor-allele count or frequency filter. Populations",
    "lose rare alleles first, so this filter weakens the signal."),
  turnover_mac_advice = list(
    in_r = "Run allele_turnover() on the data before %s.",
    elsewhere = paste("Remove the filter where it was applied (Stacks populations --min-maf",
                      "or --min-mac, vcftools, or another tool) and run again.")),

  ## Grouped runs (group1, group2). equal_info is a sprintf() template: g,
  ## then the numbers of sites per group ("1 to 3 sites").
  turnover_groups_equal_info = paste(
    "each site cut to g = %d gene copies, and each group to %s, averaged over",
    "every choice of sites (Kalinowski 2004)."),
  turnover_groups_single_info = paste(
    "each group is one site, cut to g = %d gene copies: the same as comparing the",
    "two sites without groups."),
  turnover_pool_look = paste(
    "sites pooled into one sample per group (combine = \"pool\"), and the groups",
    "have different numbers of sites. A group pooled from more sites holds more",
    "alleles, and that alone lowers T: in the package's simulations, 3 pooled",
    "sites against 1 site from a region just like theirs gave T = 70 (89 when",
    "the sites exchanged 2% migrants a generation), against 98-99 with combine",
    "= \"equal_sites\" and 1 site per group. Sites with more individuals also",
    "count more."),
  turnover_pool_look_equal = paste(
    "sites pooled into one sample per group (combine = \"pool\"). A group pooled",
    "from sites that differ more from each other holds more alleles, and that",
    "alone lowers T: in the package's simulations, 3 separate populations",
    "against 3 samples of one population, with no allele loss in either, gave",
    "T = 70 pooled, against 99 with combine = \"equal_sites\" and 1 site per",
    "group. Sites with more individuals also count more."),
  turnover_pool_info = paste(
    "sites pooled into one sample per group (combine = \"pool\"). Sites with more",
    "individuals count more."),
  turnover_groups_own_sites = paste(
    "how different a group's own sites are also counts: when 2 or more sites are",
    "counted together, or pooled, a group of more different sites holds more",
    "alleles. In the package's simulations, 3 separate populations against 3",
    "sites of one population (neither lost alleles) gave T = 99 with 1 site per",
    "group, 68 with 2, 48 with 3, and 70 pooled. Even with 1 site per group,",
    "sites that exchange migrants keep more alleles than isolated ones: with 2%",
    "migrants a generation among the 3 separate sites, T was 81 with 1 site per",
    "group."),
  turnover_site_choice = paste(
    "the result describes these sites: another choice of sites could give a",
    "different value (see ?allele_turnover, \"Comparing groups of sites\")."),
  turnover_few_records = paste(
    "Half or more of the records were left out (a rule of thumb of this",
    "package, not a published cut-off). Leaving out sites with little data (see",
    "x$sites) keeps more records; require_all_sites = FALSE keeps more too, but",
    "then sites with less data count less (see ?allele_turnover)."),
  turnover_groups_report_advice = c(
    "For groups, also give the sites in each group and how they were combined",
    "(sites per group, or pooled), and say that the result describes the sites",
    "sampled. Combining Kalinowski's (2004) rarefaction for groups of sites with",
    "Baselga's split is this package's step."),
  turnover_groups_records_note = c(
    "With groups of sites, a site has data at a record when it has min_n genotyped",
    "individuals (and, with equal sites, g gene copies). With require_all_sites =",
    "TRUE (the default), a record is used only where every site has data."),
  turnover_groups_full_equal = c(
    "HOW THE GROUPS WERE COMBINED. Each site was cut to g gene copies, and each",
    "group to the same number of sites (sites_per_group), averaging over every",
    "choice of sites (Kalinowski 2004, equation 5). With 1 site per group (the",
    "default, as in Kalinowski's example), the question is whether a typical",
    "site of one group is poorer than a typical site of the other, and a group",
    "does not look richer just because it has more sites. With 2 or more sites",
    "per group, a group whose sites differ more from each other also holds more",
    "alleles. Each site's own history counts too: sites that exchange migrants",
    "keep more alleles than isolated ones. The result describes the sites",
    "sampled."),
  turnover_groups_full_pool = c(
    "HOW THE GROUPS WERE COMBINED. The individuals of each group's sites were",
    "pooled into one sample and cut to g gene copies. A group pooled from more",
    "sites, or from more different sites, holds more alleles than any one of its",
    "sites, and that alone lowers T. In the package's simulations, 3 pooled",
    "sites against 1 site from a region just like theirs gave T = 70 (89 when",
    "sites exchanged 2% migrants a generation). Sites with more individuals also",
    "count more. The result describes the sites sampled."),
  turnover_sites_note = c(
    "records with data: records where the site has min_n genotyped individuals",
    "(and, with equal sites, g gene copies). share: of all records in the VCF."),

  ## How to read the numbers, in the full report.
  turnover_full_reading = c(
    "HOW TO READ IT. 'fewer alleles' names the population (or group) with fewer",
    "rarefied alleles. beta_sor = beta_sim + beta_sne is the total difference,",
    "and T = 100 x beta_sim / beta_sor is the share of it that is replacement",
    "(Diniz-Filho et al. 2012). T mainly reflects a difference in rarefied",
    "allelic richness: 1 - T/100 = (only_more - only_fewer) / (only_more +",
    "only_fewer) x (1 - beta_sim). It is 100 when the two have the same",
    "richness, and near 0 when the poorer population's alleles are a subset of",
    "the richer one's. beta_sne is not a measure of nestedness itself",
    "(Almeida-Neto et al. 2012; Baselga 2012). beta_sim is above 0, and T below",
    "100, even for two samples of one population, because g gene copies miss",
    "rare alleles. There is no cut-off: values change with g, so compare pairs",
    "within one run with the same g.",
    "",
    "A low T means most of the difference is one population having fewer alleles,",
    "mostly ones the other also has. Losing alleles in a founder event does this,",
    "but in the package's simulations so did a long time at small size, heavy",
    "gene flow from a small population that has lost rare alleles (the migrants",
    "bring none and dilute the receiving population's rare alleles, making it",
    "poorer), gene flow that brings new alleles (making the receiving population",
    "richer), a richer sample pooled from several sites, and more genotyping",
    "errors in one population (see GENOTYPING ERRORS below). Gene flow from the",
    "richer population into the poorer one raises T, so a high T does not rule",
    "out a founder event. T does not date an event or name the source. Read it",
    "with the diversity and differentiation results, geography and history. When",
    "T is near 100, which population has fewer alleles can change by chance. Cite",
    "Baselga (2010), Diniz-Filho et al. (2012), Kalinowski (2004) and Szpiech et",
    "al. (2008), and say that the rarefied counts of SNP (or RAD-haplotype)",
    "alleles are this package's step."),

  turnover_counts_note = c(
    "shared, only_more, only_fewer: expected alleles per record when each",
    "population is cut to g gene copies. only_more - only_fewer is the difference",
    "in rarefied allelic richness on the pair's records."),

  turnover_beta_sor_note = c(
    "beta_sor: the total difference (Sorensen) = beta_sim + beta_sne.",
    "T = 100 x beta_sim / beta_sor."),

  turnover_columns_note = c(
    "records, loci: how many records (and RAD loci) the pair uses: those where both",
    "populations have at least min_n genotyped individuals and g gene copies.",
    "beta_sim and beta_sne change with the records in the VCF, so compare them",
    "only among pairs analyzed together. There is no SE (see ?allele_turnover).")
)
