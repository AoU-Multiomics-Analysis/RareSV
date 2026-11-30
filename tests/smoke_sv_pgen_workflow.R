source("R/sv_set_tests.R")
source("R/sv_pgen_workflow.R")

run_smoke <- function() {
  fixtures <- tempfile("sv-skato-")
  dir.create(fixtures)
  on.exit(unlink(fixtures, recursive = TRUE), add = TRUE)
  sample_ids <- paste0("s", 1:25)
  gene_ids <- c("ENSG00000000001", "ENSG00000000002")
  gene_list <- file.path(fixtures, "shared genes.txt")
  writeLines(paste0(gene_ids[[1L]], ".2"), gene_list)
  restricted_paths <- file.path(fixtures, paste0("restricted_chr", seq_along(gene_ids), ".tsv"))
  scan_script <- normalizePath("R/sv_pgen_workflow.R")
  runner <- file.path(R.home("bin"), "Rscript")
  custom_masks <- .sv_pgen_parse_masks("INS,DEL+INS")
  gtf <- file.path(fixtures, "coding.gtf")
  writeLines(sprintf('chr%d\tsmoke\tCDS\t100\t140\t.\t+\t0\tgene_id "%s.1";',
                     1:2, gene_ids), gtf)
  lof <- file.path(fixtures, "lof.tsv.gz")
  write_tsv(tibble(sample_id = c("s6", "s13", "s25"), gene_id = paste0(gene_ids[c(1, 2, 2)], ".1"),
                   has_lof_variant = TRUE), lof)
  scores <- as_tibble(set_names(as.list(sin(1:24)), rev(sample_ids[1:24])))
  expression_path <- file.path(fixtures, "expression scores.tsv")
  writeLines("# Expression score export", expression_path)
  expression <- bind_cols(tibble(gene_id = gene_ids, phenotype_only = 0), scores[rep(1L, 2L), ])
  cat(paste(format_tsv(expression), collapse = ""), file = expression_path, append = TRUE)
  tss_path <- file.path(fixtures, "tss.tsv")
  write_tsv(tibble(gene_id = paste0(gene_ids, ".1"), chrom = paste0("chr", 1:2),
                   tss_1based = c(101L, 400L)), tss_path)
  splitter <- c("scripts/split_phenotype_bed.R", expression_path, tss_path, fixtures)
  stopifnot(system2(file.path(R.home("bin"), "Rscript"), shQuote(splitter)) == 0L)
  scans <- map(seq_along(gene_ids), function(chr) {
    pgen <- file.path(fixtures, paste0(chr, ".pgen"))
    pvar <- file.path(fixtures, paste0(chr, ".pvar"))
    psam <- file.path(fixtures, paste0(chr, ".psam"))
    phenotype_bed <- file.path(fixtures, paste0("expression_chr", chr, ".bed.gz"))
    bed <- read_tsv(phenotype_bed, show_col_types = FALSE)
    stopifnot(bed$start == c(100L, 399L)[chr], bed$end == bed$start + 1L)
    writer <- pgenlibr::NewPgenWriter(pgen, sample_ct = length(sample_ids), variant_ct = 6L)
    for (j in 1:6) {
      calls <- rep(if (j == 5L) -9L else 0L, length(sample_ids))
      calls[c(j, j + 7L)] <- 1L
      pgenlibr::AppendBiallelic(writer, calls)
    }
    pgenlibr::ClosePgenWriter(writer)
    insertion_alleles <- if (chr == 1L) str_c("T\tT", strrep("ACG", 19L)) else "N\t<INS:ME:ALU>"
    sv_types <- c("DEL", "DEL", "DUP", "DUP", "DEL")
    writeLines(c("##fileformat=VCFv4.2",
                 '##INFO=<ID=END,Number=1,Type=Integer,Description="End position">',
                 '##INFO=<ID=SVLEN,Number=A,Type=Integer,Description="SV length">',
                 '##INFO=<ID=SVTYPE,Number=1,Type=String,Description="SV type">',
                 "#CHROM\tPOS\tID\tREF\tALT\tINFO",
                 sprintf("%d\t%d\tsv%d\tN\t<%s>\tSVTYPE=%s;%sSVLEN=%d%s", chr, c(98:101, 147), 1:5,
                         sv_types, sv_types, c("END=115;", "END=116;", "", "END=118;", "END=160;"),
                         c(-17L, -17L, 17L, 17L, -13L),
                         c(rep("", 4), ";EXAMPLE=1,2")),
                 sprintf("%d\t101\tsv6\t%s\tSVLEN=57", chr, insertion_alleles)), pvar)
    write_tsv(tibble(`#IID` = sample_ids), psam)
    scan <- function(...) {
      .sv_pgen_scan(pgen_path = pgen, pvar_path = pvar, psam_path = psam,
                    phenotype_bed_path = phenotype_bed, lof_path = lof,
                    chromosome = as.character(chr), max_alt_af = 0.1, ...)
    }
    restricted <- withr::with_dir(fixtures, {
      args <- c(scan_script, "scan", "--chromosome", chr, "--pgen", pgen, "--pvar", pvar, "--psam", psam,
                "--phenotype-bed", phenotype_bed, "--lof", lof, "--gtf", gtf,
                "--gene-list", gene_list, "--max-alt-af", 0.1)
      stopifnot(system2(runner, shQuote(args)) == 0L,
                file.rename("mask_results.tsv", restricted_paths[[chr]]))
      read_tsv(restricted_paths[[chr]], show_col_types = FALSE)
    })
    results <- list(exact = scan(window_padding_bp = 0L), padded = scan(window_padding_bp = 1L),
         default = scan(), reference = scan(missing_pgen_as_reference = TRUE),
         cds = scan(gtf_path = gtf), restricted = restricted,
         custom = scan(window_padding_bp = 0L, masks = custom_masks),
         custom_follow_up = scan(
           window_padding_bp = 0L, masks = custom_masks,
           significant_genes = tibble(gene_id = gene_ids[[1L]], chromosome = "chr1",
                                      p_value = 0.01, q_value = 0.02)
         ),
         follow_up = scan(
           missing_pgen_as_reference = TRUE,
           gene_ids = .sv_pgen_read_gene_list(gene_list),
           significant_genes = tibble(gene_id = gene_ids[[1L]], chromosome = "chr1",
                                      p_value = 0.01, q_value = 0.02)
         ))
    if (chr == 1L) {
      masks <- .sv_pgen_parse_masks("DEL,DUP,INS,DEL+DUP+INS")
      significant <- tibble(gene_id = gene_ids[[1L]], chromosome = "chr1",
                            p_value = 0.01, q_value = 0.02)
      scan_all <- function(...) scan(missing_pgen_as_reference = TRUE, masks = masks, ...)
      baseline_masks <- scan_all()
      baseline_follow <- scan_all(significant_genes = significant)

      input_lines <- readLines(pvar)
      record_lines <- which(!str_starts(input_lines, "#"))
      rows <- str_split_fixed(input_lines[record_lines], "\t", 6L)
      rows[, 3L] <- c(".", "shared", "pvar:1:1", "sv4", "", "shared")
      input_lines[record_lines] <- apply(rows, 1L, paste, collapse = "\t")
      writeLines(input_lines, pvar)

      fallback_masks <- scan_all()
      fallback_follow <- scan_all(significant_genes = significant)
      ins_follow <- scan(significant_genes = significant, masks = .sv_pgen_parse_masks("INS"))
      expected_ids <- c("pvar:1:1:1", "pvar:1:2", "pvar:1:1", "sv4", "pvar:1:5", "pvar:1:6")
      follow_values <- function(rows) {
        rows %>% select(-variant_id) %>% mutate(across(c(alt_af, missing_rate), unname))
      }
      stopifnot(
        nrow(baseline_follow) == 6L, all(baseline_follow$status == "ok"),
        identical(baseline_follow$sv_length_bp[match(paste0("sv", 1:6), baseline_follow$variant_id)],
                  c(17, 17, 17, 17, 13, 57)),
        isTRUE(all.equal(fallback_masks, baseline_masks)),
        isTRUE(all.equal(follow_values(fallback_follow), follow_values(baseline_follow))),
        identical(fallback_follow$variant_id, expected_ids[match(baseline_follow$variant_id, paste0("sv", 1:6))]),
        identical(ins_follow$variant_id, "pvar:1:6"),
        identical(readLines(pvar), input_lines)
      )

      short_alt <- str_c("T", strrep("A", 22L))
      for (variant_id in c("chr1-101-INS-99", "short-insertion")) {
        input_lines[record_lines[6L]] <- paste(1L, 101L, variant_id, "T", short_alt, "SVLEN=22", sep = "\t")
        writeLines(input_lines, pvar)
        short_follow <- scan(significant_genes = significant, masks = .sv_pgen_parse_masks("INS"))
        stopifnot(
          identical(short_follow$variant_id, variant_id),
          identical(short_follow$sv_length_bp, 22),
          identical(short_follow$tested_masks, "INS"),
          identical(short_follow$status, "ok")
        )
      }
    }
    results
  })
  bed_masks <- map(scans, "exact") %>% list_rbind()
  bed_genes <- .sv_pgen_gene_results(bed_masks, "BH")
  stopifnot(
    identical(bed_masks$n_svs_in_mask, c(2L, 1L, 3L, 0L, 0L, 0L)),
    all(bed_masks$status[4:6] == "no_overlapping_sv"),
    identical(bed_genes$status, c("ok", "no_test"))
  )
  padded_masks <- map(scans, "padded") %>% list_rbind()
  stopifnot(identical(padded_masks$n_svs_in_mask, c(2L, 2L, 4L, 0L, 0L, 0L)))
  default_masks <- map(scans, "default") %>% list_rbind()
  reference_masks <- map(scans, "reference") %>% list_rbind()
  stopifnot(
    identical(default_masks$n_svs_in_mask, rep(c(3L, 2L, 5L), 2L)),
    identical(default_masks$n_svs_eligible, rep(c(2L, 2L, 4L), 2L)),
    identical(reference_masks$n_svs_eligible, reference_masks$n_svs_in_mask),
    all(reference_masks$status == "ok"), all(is.finite(reference_masks$p_value))
  )
  masks <- map(scans, "cds") %>% list_rbind()
  genes <- .sv_pgen_gene_results(masks, "BH")
  restricted_genes <- withr::with_dir(fixtures, {
    writeLines(restricted_paths, "restricted_shards.txt")
    args <- c(scan_script, "gather", "--mask-list", "restricted_shards.txt", "--fdr-method", "BH")
    stopifnot(system2(runner, shQuote(args)) == 0L)
    read_tsv("gene_results.tsv", show_col_types = FALSE)
  })
  stopifnot(nrow(scans[[2L]]$restricted) == 0L, identical(names(scans[[2L]]$restricted), names(masks)),
            nrow(scans[[1L]]$restricted) == 3L, identical(restricted_genes$gene_id, gene_ids[[1L]]),
            isTRUE(all.equal(restricted_genes$by_padj, restricted_genes$p_value)))
  stopifnot(
    nrow(masks) == 6L, all(masks$status == "ok"), all(masks$n_samples == 24L),
    all(masks$n_lof_carriers == 1L), all(masks$lof_covariate_used),
    identical(masks$n_svs_tested, rep(c(2L, 2L, 4L), 2)),
    nrow(genes) == 2L, all(is.finite(genes$p_value)), all(is.finite(genes$q_value))
  )
  follow_up <- map(scans, "follow_up") %>% list_rbind()
  stopifnot(
    nrow(follow_up) == 5L, all(follow_up$gene_id == gene_ids[[1L]]),
    setequal(follow_up$variant_id, paste0("sv", 1:5)),
    follow_up$tested_masks[follow_up$variant_id == "sv5"] == "DEL,DEL+DUP",
    all(follow_up$gene_q_value == 0.02), all(follow_up$n_samples == 24L),
    all(follow_up$lof_covariate_used), all(follow_up$status == "ok"),
    all(is.finite(follow_up$beta)), all(is.finite(follow_up$p_value)),
    nrow(scans[[2L]]$follow_up) == 0L
  )
  custom <- map(scans, "custom") %>% list_rbind()
  custom_genes <- .sv_pgen_gene_results(custom, "BH", masks = custom_masks)
  custom_follow_up <- map(scans, "custom_follow_up") %>% list_rbind()
  stopifnot(
    identical(custom$sv_mask, rep(c("INS", "DEL+INS"), 2L)),
    identical(custom$n_svs_in_mask, c(1L, 3L, 0L, 0L)),
    all(custom$n_svs_tested[1:2] == c(1L, 3L)),
    identical(custom_genes$status, c("ok", "no_test")),
    isTRUE(all.equal(custom_genes$p_value[[1L]], .sv_cauchy_p(custom$p_value[1:2]))),
    setequal(custom_follow_up$variant_id, c("sv1", "sv2", "sv6")),
    custom_follow_up$tested_masks[custom_follow_up$variant_id == "sv6"] == "INS,DEL+INS",
    all(custom_follow_up$status == "ok")
  )
  cat("PASS: split BEDs, BED and CDS overlaps, pgenlibr hard calls, and two-chromosome gathering.\n")
}
run_smoke()
