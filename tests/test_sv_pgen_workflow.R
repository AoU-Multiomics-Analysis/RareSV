source("R/sv_set_tests.R")
source("R/sv_pgen_workflow.R")

ids <- c(".", "shared", "pvar:1:1", "shared", "", NA_character_, "  ", "unchanged")
stopifnot(identical(
  .sv_pgen_variant_ids(ids, "1"),
  c("pvar:1:1:1", "pvar:1:2", "pvar:1:1", "pvar:1:4", "pvar:1:5", "pvar:1:6",
    "pvar:1:7", "unchanged")
))

pvar <- tibble(
  CHROM = c("1", "1", "1"), POS = c(99L, 105L, 110L),
  ID = c("del", "dup", "padding_only"), REF = "N",
  ALT = c("<DEL>", "<DUP>", "<DEL>"), INFO = c("END=104", "END=120", "END=140")
)
cds <- tibble(gene_id = "g1", chrom = "chr1", start = c(103L, 109L), end = c(104L, 110L))
links <- .sv_pgen_interval_links(pvar, cds)
stopifnot(identical(links$pgen_index, c(1L, 2L)))

insertion <- tibble(CHROM = "1", POS = 105L, ID = "ins", REF = "N", ALT = "NAC",
                    INFO = "SVTYPE=INS;SVLEN=50")
insertion_windows <- tibble(gene_id = c("anchor", "neighbor"), chrom = "chr1",
                            start = c(105L, 106L), end = c(105L, 106L))
ins_masks <- .sv_pgen_parse_masks("INS, DEL+INS")
stopifnot(
  identical(names(ins_masks), c("INS", "DEL+INS")),
  identical(.sv_pgen_interval_links(insertion, insertion_windows, ins_masks)$gene_id, "anchor"),
  nrow(.sv_pgen_interval_links(insertion, insertion_windows)) == 0L
)
literal_variants <- insertion[rep(1L, 6L), ] %>% mutate(
  POS = c(rep(105L, 5L), 104L),
  ID = c("prefix", "suffix", "short_ins", "replacement", "annotated_dup", "short_del"),
  REF = c(rep("T", 5L), str_c("T", strrep("A", 22L))),
  ALT = c(str_c("T", strrep("A", 50L)), str_c(strrep("A", 50L), "T"),
          str_c("T", strrep("A", 22L)), strrep("A", 51L), str_c("T", strrep("A", 50L)), "T"),
  INFO = c(".", ".", "SVLEN=22", ".", "SVTYPE=DUP", ".")
)
literal_hits <- .sv_pgen_interval_links(literal_variants, insertion_windows, ins_masks)
insertions <- filter(literal_hits, sv_type == "INS")
deletions <- filter(literal_hits, sv_type == "DEL")
stopifnot(identical(insertions$pgen_index, 1:3), all(insertions$gene_id == "anchor"),
          identical(deletions$pgen_index, c(6L, 6L)), identical(deletions$gene_id, c("anchor", "neighbor")))

reported_lengths <- tibble(
  REF = c(rep("T", 4L), str_c("T", strrep("A", 22L)), "T"),
  ALT = c(str_c("T", strrep("A", 60L)), str_c("T", strrep("A", 22L)),
          rep(str_c("T", strrep("A", 60L)), 2L), "T", "T"),
  INFO = c("SVLEN=22", "AF=0.01;SVLEN=60", "SVLEN=22,60", "SVLEN=.", "SVLEN=-60", "SVLEN=60")
)
stopifnot(identical(.sv_type_from_vcf(reported_lengths)$sv_type,
                    c(NA_character_, "INS", "INS", "INS", "DEL", NA_character_)))

id_records <- tibble(
  ID = c("chr13-113812823-INS-22", "chr13-113812824-INS-22", "chr13-113812825-INS-22",
         "chr13-113812826-DEL-22", "sample-INS-22"),
  REF = c(rep("T", 3L), str_c("T", strrep("A", 22L)), "T"),
  ALT = c(rep(str_c("T", strrep("A", 22L)), 2L), "<DUP>", "T", "TA"),
  INFO = c(".", "SVTYPE=INV", "SVTYPE=DEL", ".", ".")
)
id_types <- .sv_type_from_vcf(id_records)
stopifnot(
  identical(id_types$sv_type, c("INS", "INV", "DUP", "DEL", NA_character_)),
  identical(id_types$sv_type_source,
            c("variant ID", "INFO/SVTYPE", "symbolic ALT", "variant ID", NA_character_))
)

annotated_pvar <- tibble(
  CHROM = "1", POS = c(105L, 104L, 104L), ID = c("annotated_ins", "annotated_del", "symbolic_dup"),
  REF = "N", ALT = c("<DEL>", "<DEL>", "<DUP>"),
  INFO = c("SVTYPE=INS;SVLEN=22;END=106", "SVTYPE=DEL;END=105", "END=105")
)
annotated_hits <- .sv_pgen_interval_links(annotated_pvar, insertion_windows, .sv_pgen_parse_masks("INS,DEL,DUP"))
stopifnot(identical(annotated_hits$pgen_index, 1:3),
          identical(annotated_hits$sv_type, c("INS", "DEL", "DUP")),
          all(annotated_hits$gene_id == "anchor"))

span_pvar <- tibble(
  CHROM = "1", POS = 100L, ID = paste0("sv", 1:6), REF = "N",
  ALT = c("<DEL>", "<DUP>", "<DEL>", "<DUP>", "<DUP>", "<INS>"),
  INFO = c("SVLEN=-22;END=101", "SVLEN=22", "END=101", "SVLEN=0;END=101",
           "SVLEN=2147483647;END=101", "SVLEN=22;END=122")
)
span_windows <- tibble(gene_id = c("anchor", "first", "last", "outside"), chrom = "chr1",
                       start = c(100L, 101L, 122L, 123L), end = start)
span_hits <- .sv_pgen_interval_links(span_pvar, span_windows, .sv_pgen_parse_masks("DEL,DUP,INS"))
stopifnot(identical(split(span_hits$pgen_index, span_hits$gene_id),
                    list(anchor = 6L, first = 1:5, last = 1:2)))
for (bad in c("", "DEL,,INS", "DEL+DEL", "DEL+DUP,DUP+DEL", "BND")) {
  stopifnot(inherits(try(.sv_pgen_parse_masks(bad), silent = TRUE), "try-error"))
}

samples <- paste0("s", 1:7)
expression <- tibble(sample_id = samples, phenotype = c(1, 2, 0, 3, -1, 4, 5))
Z <- cbind(del = c(1L, 0L, 0L, 0L, 0L, 0L, 0L), dup = c(0L, 1L, NA, 0L, 0L, 0L, 0L))
rownames(Z) <- samples
lof <- tibble(sample_id = c("s1", "s7", "outside"), has_lof_variant = c(1L, NA_integer_, 1L))
test_env <- new.env()
sys.source("R/sv_pgen_workflow.R", envir = test_env)
null_calls <- 0L
mask_calls <- list()
test_env$.sv_fit_null_model <- function(model_data) {
  null_calls <<- null_calls + 1L
  stopifnot(identical(model_data$data$sample_id, samples[1:6]),
            identical(model_data$data$has_lof_variant, c(1L, rep(0L, 5))),
            identical(all.vars(model_data$formula), c("phenotype", "has_lof_variant")))
  "adjusted null"
}
test_env$.sv_run_skat <- function(Z, null_model, test, max_missing) {
  stopifnot(null_model == "adjusted null", test == "SKATO",
            identical(rownames(Z), samples[1:6]))
  mask_calls[[length(mask_calls) + 1L]] <<- colnames(Z)
  list(p.value = 0.02, param = list(n.marker.test = ncol(Z)),
       test.snp.mac = set_names(rep(1, ncol(Z)), colnames(Z)))
}
result <- test_env$.sv_pgen_test_gene(
  expression, Z, c("DEL", "DUP"), lof, TRUE, NULL, character(), 0.2, 0.2
)
stopifnot(
  null_calls == 1L, identical(mask_calls, list("del", "dup", c("del", "dup"))),
  identical(result$sv_mask, c("DEL", "DUP", "DEL+DUP")),
  identical(result$n_svs_tested, c(1L, 1L, 2L)),
  all(result$n_samples == 6L), all(result$n_lof_carriers == 1L)
)
follow <- test_env$.sv_pgen_test_gene(
  expression, Z, c("DEL", "DUP"), lof, TRUE, NULL, character(), 0.2, 0.2,
  variants = pvar[1:2, ]
)
stopifnot(
  identical(follow$variant_id, c("del", "dup")),
  identical(follow$tested_masks, c("DEL,DEL+DUP", "DUP,DEL+DUP")),
  identical(follow$status, c("error", "ok")),
  all(follow$n_samples == 6L), all(follow$lof_covariate_used),
  is.finite(follow$p_value[[2L]])
)
stopifnot(
  isTRUE(all.equal(.sv_cauchy_p(c(.01, .04)), .01600759, tolerance = 1e-6)),
  identical(.sv_cauchy_p(.03), .03),
  isTRUE(all.equal(.sv_cauchy_p(c(1e-100, .5)), 2e-100, tolerance = 1e-12, scale = 2e-100))
)

mask_rows <- tibble(
  gene_id = rep(paste0("g", 1:3), each = 3), gene_symbol = rep(LETTERS[1:3], each = 3),
  chromosome = rep(as.character(1:3), each = 3),
  sv_mask = rep(c("DEL", "DUP", "DEL+DUP"), 3),
  status = c("ok", "ok", "ok", "ok", "no_eligible_sv", "no_eligible_sv",
             "ok", "error", "ok"),
  p_value = c(.01, .01, .01, .04, NA, NA, .001, NA, .001)
)
gathered <- .sv_pgen_gene_results(mask_rows, "BH")
stopifnot(
  isTRUE(all.equal(gathered$p_value, c(.01, .04, NA))),
  isTRUE(all.equal(gathered$q_value, c(.03, .06, NA))),
  isTRUE(all.equal(gathered$by_padj, c(.055, .11, NA))),
  identical(gathered$status, c("ok", "ok", "incomplete")),
  identical(gathered$significant, c(FALSE, FALSE, FALSE))
)
stopifnot(inherits(try(.sv_pgen_gene_results(bind_rows(mask_rows, mask_rows), "BH"), silent = TRUE), "try-error"))

storey_unavailable <- suppressWarnings(.sv_pgen_gene_results(filter(mask_rows, gene_id == "g1")))
stopifnot(is.na(storey_unavailable$q_value), storey_unavailable$by_padj == 0.01,
          storey_unavailable$significant)

uniform_p <- seq(0.005, 0.995, length.out = 100)
storey_rows <- tibble(
  gene_id = rep(paste0("uniform_", seq_along(uniform_p)), each = 3),
  gene_symbol = NA_character_, chromosome = rep(c("1", "2"), each = 150),
  sv_mask = rep(names(.sv_pgen_masks), length(uniform_p)),
  status = "ok", p_value = rep(uniform_p, each = 3)
)
storey <- .sv_pgen_gene_results(storey_rows)
stopifnot(all(storey$fdr_method == "storey"), all(is.finite(storey$q_value)),
          isTRUE(all.equal(storey$q_value, qvalue::qvalue(uniform_p, lfdr.out = FALSE)$qvalues)))

tree_genes <- tibble(
  gene_id = paste0("g", 1:6),
  status = c(rep("ok", 4), "incomplete", "no_test"),
  by_padj = c(.003, .005, .006, .3, NA, NA)
)
tree_rows <- tibble(
  gene_id = c("g1", "g2", "g1", "g3", "g1"),
  variant_id = c("v1", "v1", "v2", NA, "v3"),
  p_value = c(.001, .01, .04, NA, NA),
  status = c("ok", "ok", "ok", "error", "error")
)
tree <- .sv_pgen_tree_fdr(tree_rows, tree_genes)
stopifnot(
  identical(select(tree, all_of(names(tree_rows))), tree_rows),
  isTRUE(all.equal(tree$tree_padj, c(.003 * 5/3 * sum(1 / (1:15)), .01 * 5/3 * sum(1 / (1:5)),
                                   .06 * 5/3 * sum(1 / (1:15)), NA, NA))),
  identical(tree$tree_significant, c(TRUE, TRUE, FALSE, FALSE, FALSE)),
  inherits(try(.sv_pgen_tree_fdr(bind_rows(tree_rows, tree_rows[1L, ]), tree_genes), silent = TRUE), "try-error"),
  inherits(try(.sv_pgen_tree_fdr(filter(tree_rows, gene_id != "g3"), tree_genes), silent = TRUE), "try-error")
)

test_pgen_cli <- function() {
  script <- normalizePath("R/sv_pgen_workflow.R")
  runner <- file.path(R.home("bin"), "Rscript")
  work <- tempfile("sv-skato-cli-")
  dir.create(work)
  previous <- setwd(work)
  on.exit({setwd(previous); unlink(work, recursive = TRUE)}, add = TRUE)
  rows <- bind_cols(
    dplyr::select(mask_rows[1:3, ], gene_id, gene_symbol, chromosome),
    .sv_pgen_mask_rows() %>% mutate(status = "ok", p_value = 0.005)
  )
  write_tsv(rows, "first shard's.tsv")
  write_tsv(mutate(rows, gene_id = "g2", chromosome = "2", p_value = 0.02), "second.tsv")
  write_tsv(mutate(rows, gene_id = "g3", chromosome = "3", status = c("ok", "error", "ok"),
                   p_value = c(0.001, NA, 0.001),
                   error_message = c(NA, "synthetic failure", NA)), "third.tsv")
  write_tsv(slice_head(rows, n = 0L), "empty.tsv")
  writeLines(file.path(work, c("empty.tsv", "first shard's.tsv", "second.tsv", "third.tsv")), "files.txt")
  run <- function(...) {
    suppressWarnings(system2(runner, shQuote(c(script, ...)), stdout = TRUE, stderr = TRUE))
  }
  first <- "chr1\tgs://test/1.pgen\tgs://test/1.pvar\tgs://test/1.psam\tgs://test/1.bed"
  second <- "chr2\tgs://test/2.pgen\tgs://test/2.pvar\tgs://test/2.psam\tgs://test/2.bed"
  third <- "chr3\tgs://test/3.pgen\tgs://test/3.pvar\tgs://test/3.psam\tgs://test/3.bed"
  writeLines(c(first, second, third), "manifest.tsv")
  result <- run("gather", "--mask-list", "files.txt", "--manifest", "manifest.tsv", "--fdr-method", "BH")
  stopifnot(is.null(attr(result, "status")))
  genes <- read_tsv("gene_results.tsv", show_col_types = FALSE)
  significant <- read_tsv("significant_genes.tsv", show_col_types = FALSE)
  stopifnot(isTRUE(all.equal(genes$q_value, c(0.015, 0.03, NA))),
            isTRUE(all.equal(genes$by_padj, c(0.0275, 0.055, NA))),
            identical(significant$gene_id, "g1"),
            identical(readLines("follow_up_manifest.tsv"), first))
  writeLines("empty.tsv", "empty-shard-list.txt")
  no_genes <- run("gather", "--mask-list", "empty-shard-list.txt", "--fdr-method", "BH")
  stopifnot(attr(no_genes, "status") != 0L,
            any(grepl("No eligible genes matched across the chromosome shards", no_genes, fixed = TRUE)))
  writeLines(character(), "empty-list.txt")
  result <- run("gather-follow-up", "--follow-up-list", "empty-list.txt")
  stopifnot(is.null(attr(result, "status")))
  empty <- read_tsv("single_variant_results.tsv", show_col_types = FALSE)
  stopifnot(nrow(empty) == 0L, identical(names(empty), names(.sv_pgen_empty_followup())))
  write_tsv(mutate(genes, by_padj = if_else(significant, .051, by_padj), significant = FALSE), "no-hits.tsv")
  result <- run("gather-follow-up", "--follow-up-list", "empty-list.txt", "--gene-results", "no-hits.tsv")
  stopifnot(is.null(attr(result, "status")))
  empty <- read_tsv("single_variant_results.tsv", show_col_types = FALSE)
  stopifnot(nrow(empty) == 0L,
            identical(names(empty), c(names(.sv_pgen_empty_followup()), "tree_padj", "tree_significant")))
  follow_rows <- follow %>%
    mutate(gene_id = "g1", gene_symbol = "A", chromosome = "1", .before = 1L)
  write_tsv(mutate(follow_rows[1L, ], sv_length_bp = 17), "new-follow-up.tsv")
  write_tsv(select(follow_rows[2L, ], -any_of("sv_length_bp")), "old-follow-up.tsv")
  writeLines(c("new-follow-up.tsv", "old-follow-up.tsv"), "follow-up-list.txt")
  result <- run("gather-follow-up", "--follow-up-list", "follow-up-list.txt", "--gene-results", "gene_results.tsv")
  stopifnot(is.null(attr(result, "status")))
  combined <- read_tsv("single_variant_results.tsv", show_col_types = FALSE)
  stopifnot(identical(combined$variant_id, c("del", "dup")),
            identical(combined$sv_length_bp, c(17, NA_real_)),
            isTRUE(all.equal(combined$p_value, follow_rows$p_value)),
            isTRUE(all.equal(combined$tree_padj, c(NA, min(1, follow_rows$p_value[2L] * 2 * 3 * sum(1 / (1:6)))))),
            identical(combined$tree_significant, coalesce(combined$tree_padj <= .05, FALSE)))
  write_tsv(select(genes, -by_padj), "legacy-genes.tsv")
  legacy <- run("gather-follow-up", "--follow-up-list", "follow-up-list.txt", "--gene-results", "legacy-genes.tsv")
  stopifnot(attr(legacy, "status") != 0L,
            any(grepl("Gene results must contain BY", legacy, fixed = TRUE)))
  unresolved <- run("scan", "--pgen", "gs://test/genotypes.pgen")
  stopifnot(attr(unresolved, "status") != 0L,
            any(grepl("Localization error for PGEN: unresolved URI", unresolved, fixed = TRUE)))
  writeLines("", "input")
  unresolved <- run("scan", "--pgen", "input", "--pvar", "input", "--psam", "input",
                    "--phenotype-bed", "gs://test/expression.bed.gz", "--lof", "input")
  stopifnot(attr(unresolved, "status") != 0L,
            any(grepl("Localization error for phenotype BED: unresolved URI", unresolved, fixed = TRUE)))
  unresolved <- run("scan", "--pgen", "input", "--pvar", "input", "--psam", "input",
                    "--phenotype-bed", "input", "--lof", "input", "--gtf", "gs://test/cds.gtf")
  stopifnot(attr(unresolved, "status") != 0L,
            any(grepl("Localization error for CDS GTF: unresolved URI", unresolved, fixed = TRUE)))
  unresolved <- run("scan", "--pgen", "input", "--pvar", "input", "--psam", "input",
                    "--phenotype-bed", "input", "--lof", "input", "--gene-list", "gs://test/genes.txt")
  stopifnot(attr(unresolved, "status") != 0L,
            any(grepl("Localization error for gene list: unresolved URI", unresolved, fixed = TRUE)))
  writeLines("gs://test/mask.tsv", "files.txt")
  unresolved <- run("gather", "--mask-list", "files.txt")
  stopifnot(attr(unresolved, "status") != 0L,
            any(grepl("Localization error for mask results: unresolved URI", unresolved, fixed = TRUE)))
  unresolved <- run("gather-follow-up", "--follow-up-list", "files.txt")
  stopifnot(attr(unresolved, "status") != 0L,
            any(grepl("Localization error for single-variant results: unresolved URI", unresolved, fixed = TRUE)))
  unresolved <- run("gather-follow-up", "--follow-up-list", "empty-list.txt",
                    "--gene-results", "gs://test/gene_results.tsv")
  stopifnot(attr(unresolved, "status") != 0L,
            any(grepl("Localization error for gene results: unresolved URI", unresolved, fixed = TRUE)))
}
test_pgen_cli()

test_gene_list <- function() {
  path <- tempfile(fileext = ".txt")
  on.exit(unlink(path))
  writeLines(c("gene_id", "ENSG00000000001.2", " ENSG00000000001 ", "", "ENSG00000000002.1_PAR_Y"), path)
  stopifnot(identical(.sv_pgen_read_gene_list(path), c("ENSG00000000001", "ENSG00000000002_PAR_Y")))
  for (lines in list(c("gene_id", " "), c("ENSG00000000001\tENSG00000000002"))) {
    writeLines(lines, path)
    stopifnot(inherits(try(.sv_pgen_read_gene_list(path), silent = TRUE), "try-error"))
  }
}
test_gene_list()

test_phenotype_bed <- function() {
  path <- tempfile(fileext = ".bed.gz")
  on.exit(unlink(path))
  bed <- tibble(`#chr` = "chr1", start = 0, end = 1, gene_id = "ENSG00000000001.2",
                `000100` = -1.5, `1000291` = NA_real_)
  write_tsv(bed, path)
  parsed <- .sv_pgen_read_phenotype_bed(path, "1")
  stopifnot(identical(names(parsed), names(bed)), parsed$gene_id == "ENSG00000000001.2",
            parsed$start == 0, parsed$end == 1, parsed[["000100"]] == -1.5,
            is.na(parsed[["1000291"]]))

  expect_bed_error <- function(input, message) {
    write_tsv(input, path)
    result <- tryCatch(.sv_pgen_read_phenotype_bed(path, "1"), error = conditionMessage)
    stopifnot(is.character(result), grepl(message, result, fixed = TRUE))
  }
  expect_bed_error(select(bed, gene_id, `000100`), "must begin with")
  expect_bed_error(mutate(bed, `#chr` = "chr2"), "only rows on chromosome")
  expect_bed_error(mutate(bed, start = -1), "0 <= start < end")
  expect_bed_error(bind_rows(bed, mutate(bed, gene_id = "ENSG00000000001.3")),
                   "one row per stable gene ID")
}
test_phenotype_bed()
cat("PASS: CDS overlap, LoF-adjusted mask tests, Cauchy combination, and global FDR.\n")
