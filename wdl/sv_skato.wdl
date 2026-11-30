version 1.0

struct SvSkatoRunSettings {
  String? chromosome_manifest
  String? cds_gtf
  String? lof_table
  String? covariates
  String? covariate_columns
  Boolean? lof_missing_as_noncarrier
  Boolean? missing_pgen_as_reference
  String? sv_masks
  Int? window_padding_bp
  Float? max_alt_af
  Float? max_missing
  String? fdr_method
  Boolean? follow_up
  String? docker_image
  String? scan_memory
  Int? scan_disk_gb
  String? gather_memory
  Int? gather_disk_gb
}

workflow sv_skato {
  input {
    File? run_manifest
    File? chromosome_manifest
    File? cds_gtf
    File? lof_table
    File? covariates
    String covariate_columns = ""
    Boolean lof_missing_as_noncarrier = true
    Boolean missing_pgen_as_reference = false
    String sv_masks = "DEL,DUP,DEL+DUP"
    Int window_padding_bp = 1000000
    Float max_alt_af = 0.01
    Float max_missing = 0.05
    String fdr_method = "storey"
    Boolean follow_up = true
    String docker_image = "epadhi/raresv:main"
    String scan_memory = "12 GB"
    Int scan_disk_gb = 100
    String gather_memory = "4 GB"
    Int gather_disk_gb = 20
  }

  if (defined(run_manifest)) {
    call parse_run_manifest {
      input:
        manifest = select_first([run_manifest]),
        docker_image = docker_image
    }
  }

  SvSkatoRunSettings no_overrides = object {}
  SvSkatoRunSettings overrides = select_first([parse_run_manifest.settings, no_overrides])
  # Keep the paths as metadata in the parser output. Make them File inputs before the consuming calls.
  File? manifest_chromosome_path = overrides.chromosome_manifest
  File? manifest_lof_path = overrides.lof_table
  File selected_chromosome_manifest = select_first([manifest_chromosome_path, chromosome_manifest])
  File selected_lof_table = select_first([manifest_lof_path, lof_table])
  File? selected_cds_gtf = if defined(overrides.cds_gtf) then overrides.cds_gtf else cds_gtf
  File? selected_covariates = if defined(overrides.covariates) then overrides.covariates else covariates
  String selected_covariate_columns = select_first([overrides.covariate_columns, covariate_columns])
  Boolean selected_lof_missing_as_noncarrier = select_first([overrides.lof_missing_as_noncarrier, lof_missing_as_noncarrier])
  Boolean selected_missing_pgen_as_reference = select_first([overrides.missing_pgen_as_reference, missing_pgen_as_reference])
  String selected_sv_masks = select_first([overrides.sv_masks, sv_masks])
  Int selected_window_padding_bp = select_first([overrides.window_padding_bp, window_padding_bp])
  Float selected_max_alt_af = select_first([overrides.max_alt_af, max_alt_af])
  Float selected_max_missing = select_first([overrides.max_missing, max_missing])
  String selected_fdr_method = select_first([overrides.fdr_method, fdr_method])
  Boolean selected_follow_up = select_first([overrides.follow_up, follow_up])
  String selected_docker_image = select_first([overrides.docker_image, docker_image])
  String selected_scan_memory = select_first([overrides.scan_memory, scan_memory])
  Int selected_scan_disk_gb = select_first([overrides.scan_disk_gb, scan_disk_gb])
  String selected_gather_memory = select_first([overrides.gather_memory, gather_memory])
  Int selected_gather_disk_gb = select_first([overrides.gather_disk_gb, gather_disk_gb])

  call parse_manifest {
    input:
      manifest = selected_chromosome_manifest,
      docker_image = selected_docker_image
  }

  scatter (row in parse_manifest.rows) {
    File pgen_file = row[1]
    File pvar_file = row[2]
    File psam_file = row[3]
    File phenotype_bed_file = row[4]
    call test_chromosome {
      input:
        chromosome = row[0],
        pgen = pgen_file,
        pvar = pvar_file,
        psam = psam_file,
        phenotype_bed = phenotype_bed_file,
        cds_gtf = selected_cds_gtf,
        lof_table = selected_lof_table,
        covariates = selected_covariates,
        covariate_columns = selected_covariate_columns,
        lof_missing_as_noncarrier = selected_lof_missing_as_noncarrier,
        missing_pgen_as_reference = selected_missing_pgen_as_reference,
        sv_masks = selected_sv_masks,
        window_padding_bp = selected_window_padding_bp,
        max_alt_af = selected_max_alt_af,
        max_missing = selected_max_missing,
        docker_image = selected_docker_image,
        task_memory = selected_scan_memory,
        disk_gb = selected_scan_disk_gb
    }
  }

  call gather_results {
    input:
      masks = test_chromosome.results,
      manifest = parse_manifest.parsed_manifest,
      sv_masks = selected_sv_masks,
      fdr_method = selected_fdr_method,
      docker_image = selected_docker_image,
      task_memory = selected_gather_memory,
      disk_gb = selected_gather_disk_gb
  }

  if (selected_follow_up) {
    scatter (follow_up_row in gather_results.follow_up_rows) {
      File follow_up_pgen = follow_up_row[1]
      File follow_up_pvar = follow_up_row[2]
      File follow_up_psam = follow_up_row[3]
      File follow_up_bed = follow_up_row[4]
      call test_chromosome as follow_up_chromosome {
        input:
          chromosome = follow_up_row[0],
          pgen = follow_up_pgen,
          pvar = follow_up_pvar,
          psam = follow_up_psam,
          phenotype_bed = follow_up_bed,
          cds_gtf = selected_cds_gtf,
          lof_table = selected_lof_table,
          covariates = selected_covariates,
          covariate_columns = selected_covariate_columns,
          lof_missing_as_noncarrier = selected_lof_missing_as_noncarrier,
          missing_pgen_as_reference = selected_missing_pgen_as_reference,
          sv_masks = selected_sv_masks,
          window_padding_bp = selected_window_padding_bp,
          max_alt_af = selected_max_alt_af,
          max_missing = selected_max_missing,
          significant_genes = gather_results.significant_genes,
          docker_image = selected_docker_image,
          task_memory = selected_scan_memory,
          disk_gb = selected_scan_disk_gb
      }
    }
    call gather_follow_up {
      input:
        files = follow_up_chromosome.results,
        gene_results = gather_results.gene_results,
        docker_image = selected_docker_image,
        task_memory = selected_gather_memory,
        disk_gb = selected_gather_disk_gb
    }
  }

  output {
    Array[File] chromosome_mask_results = test_chromosome.results
    File mask_results = gather_results.mask_results
    File gene_results = gather_results.gene_results
    File significant_genes = gather_results.significant_genes
    File? single_variant_results = gather_follow_up.results
  }
}

task parse_run_manifest {
  input {
    File manifest
    String docker_image
  }

  command <<<
    set -euo pipefail
    manifest_file='~{sub(manifest, "'", "'\"'\"'")}'
    printf 'Reading run manifest\n' >&2
    if [[ "$manifest_file" == *://* || ! -f "$manifest_file" || ! -r "$manifest_file" ]]; then
      printf 'Localization error for run manifest: file is not readable: %s\n' "$manifest_file" >&2
      exit 1
    fi

    LC_ALL=C awk '
      BEGIN {
        FS = "\t"
        register("chromosome_manifest cds_gtf lof_table covariates", "file")
        register("lof_missing_as_noncarrier missing_pgen_as_reference follow_up", "boolean")
        register("window_padding_bp scan_disk_gb gather_disk_gb", "integer")
        register("max_alt_af max_missing", "fraction")
        register("covariate_columns sv_masks fdr_method docker_image scan_memory gather_memory", "string")
        print "{"
      }
      function register(names, type, list, n, i) {
        n = split(names, list, " ")
        for (i = 1; i <= n; i++) types[list[i]] = type
      }
      function fail(detail) {
        print "Invalid run manifest: " detail > "/dev/stderr"
        failed = 1
        exit 1
      }
      function quote(value, quoted, i, ch) {
        quoted = "\""
        for (i = 1; i <= length(value); i++) {
          ch = substr(value, i, 1)
          if (ch == "\"" || ch == "\\") quoted = quoted "\\"
          quoted = quoted ch
        }
        return quoted "\""
      }
      { sub(/\r$/, "") }
      NR == 1 {
        sub(/^\357\273\277/, "", $1)
        if (NF != 2 || $1 != "parameter" || $2 != "value") fail("expected header parameter<TAB>value")
        next
      }
      /^[[:space:]]*$/ { next }
      {
        if (NF != 2) fail("expected two tab-delimited fields at line " NR)
        key = $1
        value = $2
        sub(/^ +/, "", value)
        sub(/ +$/, "", value)
        if (!(key in types)) fail("unknown parameter " key " at line " NR)
        if (seen[key]++) fail("duplicate parameter " key " at line " NR)
        if (value == "" || value ~ /[[:cntrl:]]/) fail("expected a value for " key " at line " NR)
        type = types[key]
        if (type == "file" && value !~ /^gs:\/\/[^\/[:space:]]+\/.+$/) fail("expected a gs:// path for " key)
        if (type == "boolean" && value !~ /^(true|false)$/) fail("expected true or false for " key)
        if (type == "integer") {
          if (value !~ /^[0-9]+$/ || value + 0 > 2147483647 || (value + 0 == 0 && key != "window_padding_bp")) {
            fail("integer out of range for " key)
          }
          value = sprintf("%d", value + 0)
        }
        if (type == "fraction") {
          if (value !~ /^([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?$/ ||
              value + 0 > 1 || (value + 0 == 0 && key == "max_alt_af")) {
            fail("fraction out of range for " key)
          }
          value = sprintf("%.17g", value + 0)
        }
        if (key == "fdr_method" && value != "BH" && value != "storey") fail("expected BH or storey for " key)
        if (type == "file" || type == "string") value = quote(value)
        printf "%s%s: %s", count++ ? ",\n" : "", quote(key), value
      }
      END {
        if (failed) exit 1
        if (!NR) fail("expected header parameter<TAB>value")
        if (!("chromosome_manifest" in seen)) fail("missing required parameter chromosome_manifest")
        if (!("lof_table" in seen)) fail("missing required parameter lof_table")
        if (("covariates" in seen) != ("covariate_columns" in seen)) {
          fail("supply covariates and covariate_columns together")
        }
        print "\n}"
      }
    ' < "$manifest_file" > run_settings.json
    printf 'Validated run manifest\n' >&2
  >>>

  output {
    SvSkatoRunSettings settings = read_json("run_settings.json")
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "2 GB"
    disks: "local-disk 10 SSD"
  }
}

task parse_manifest {
  input {
    File manifest
    String docker_image
  }

  command <<<
    set -euo pipefail
    manifest_file='~{sub(manifest, "'", "'\"'\"'")}'
    printf 'Reading chromosome manifest\n' >&2
    if [[ "$manifest_file" == *://* || ! -f "$manifest_file" || ! -r "$manifest_file" ]]; then
      printf 'Localization error for chromosome manifest: file is not readable: %s\n' "$manifest_file" >&2
      exit 1
    fi

    LC_ALL=C awk '
      BEGIN {
        FS = OFS = "\t"
        split("chromosome pgen pvar psam phenotype_bed", columns, " ")
      }
      function fail(detail) {
        print "Invalid chromosome manifest: " detail > "/dev/stderr"
        failed = 1
        exit 1
      }
      { sub(/\r$/, "") }
      NR == 1 {
        sub(/^\357\273\277/, "", $1)
        if (NF != 5) fail("expected chromosome, pgen, pvar, psam, and phenotype_bed columns")
        for (i = 1; i <= NF; i++) index_of[$i] = i
        for (i = 1; i <= 5; i++) {
          if (!(columns[i] in index_of)) fail("missing column " columns[i])
        }
        next
      }
      /^[[:space:]]*$/ { next }
      {
        if (NF != 5 || /\r/) fail("expected five tab-delimited fields at line " NR)
        for (i = 1; i <= 5; i++) {
          value[i] = $(index_of[columns[i]])
          sub(/^[[:space:]]+/, "", value[i])
          sub(/[[:space:]]+$/, "", value[i])
        }
        key = toupper(value[1])
        sub(/^CHR/, "", key)
        if (key == "23") key = "X"
        if (key == "24") key = "Y"
        if (key == "26" || key == "M") key = "MT"
        if (key == "" || seen[key]++) fail("blank or repeated chromosome at line " NR)
        for (i = 2; i <= 5; i++) {
          if (value[i] !~ /^gs:\/\/[^\/[:space:]]+\/.+$/) {
            fail("expected a gs:// path for " columns[i] " at line " NR)
          }
        }
        print value[1], value[2], value[3], value[4], value[5]
        rows++
      }
      END { if (!failed && !rows) fail("expected at least one chromosome row") }
    ' < "$manifest_file" > manifest_rows.tsv
    printf 'Validated %s chromosome rows\n' "$(wc -l < manifest_rows.tsv)" >&2
  >>>

  output {
    Array[Array[String]] rows = read_tsv("manifest_rows.tsv")
    File parsed_manifest = "manifest_rows.tsv"
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "2 GB"
    disks: "local-disk 10 SSD"
  }
}

task test_chromosome {
  input {
    String chromosome
    File pgen
    File pvar
    File psam
    File phenotype_bed
    File? cds_gtf
    File lof_table
    File? covariates
    File? significant_genes
    String covariate_columns
    Boolean lof_missing_as_noncarrier
    Boolean missing_pgen_as_reference
    String sv_masks
    Int window_padding_bp
    Float max_alt_af
    Float max_missing
    String docker_image
    String task_memory
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
    chromosome='~{sub(chromosome, "'", "'\"'\"'")}'
    cds_annotation='~{if defined(cds_gtf) then sub(select_first([cds_gtf]), "'", "'\"'\"'") else ""}'
    covariate_file='~{if defined(covariates) then sub(select_first([covariates]), "'", "'\"'\"'") else ""}'
    covariate_names='~{sub(covariate_columns, "'", "'\"'\"'")}'
    follow_up_file='~{if defined(significant_genes) then sub(select_first([significant_genes]), "'", "'\"'\"'") else ""}'
    extra_args=()
    if [[ -n "$cds_annotation" ]]; then
      extra_args+=(--gtf "$cds_annotation")
    fi
    if [[ -n "$covariate_file" ]]; then
      extra_args+=(--covariates "$covariate_file")
    fi
    if [[ -n "$covariate_names" ]]; then
      extra_args+=(--covariate-cols "$covariate_names")
    fi
    if [[ '~{lof_missing_as_noncarrier}' == false ]]; then
      extra_args+=(--unknown-unlisted-lof)
    fi
    if [[ '~{missing_pgen_as_reference}' == true ]]; then
      extra_args+=(--missing-pgen-as-reference)
    fi

    if [[ -n "$follow_up_file" ]]; then
      extra_args+=(--significant-genes "$follow_up_file")
      printf 'Starting single-variant follow-up for chromosome %s\n' "$chromosome" >&2
    else
      printf 'Starting LoF-adjusted SKAT-O for chromosome %s\n' "$chromosome" >&2
    fi
    Rscript /opt/sv-skato/sv_pgen_workflow.R scan \
      --chromosome "$chromosome" \
      --pgen '~{sub(pgen, "'", "'\"'\"'")}' \
      --pvar '~{sub(pvar, "'", "'\"'\"'")}' \
      --psam '~{sub(psam, "'", "'\"'\"'")}' \
      --phenotype-bed '~{sub(phenotype_bed, "'", "'\"'\"'")}' \
      --lof '~{sub(lof_table, "'", "'\"'\"'")}' \
      --sv-masks '~{sub(sv_masks, "'", "'\"'\"'")}' \
      --window-padding-bp '~{window_padding_bp}' \
      --max-alt-af '~{max_alt_af}' --max-missing '~{max_missing}' \
      "${extra_args[@]}"
    printf 'Finished chromosome %s\n' "$chromosome" >&2
  >>>

  output {
    File results = if defined(significant_genes) then "single_variant_results.tsv" else "mask_results.tsv"
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: task_memory
    disks: "local-disk ~{disk_gb} SSD"
  }
}

task gather_results {
  input {
    Array[File] masks
    File manifest
    String fdr_method
    String sv_masks
    String docker_image
    String task_memory
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    # Pass paths as literal stdin. Replace the outer shell so it cannot run anything after the delimiter.
    exec /bin/bash -euo pipefail -c '
      mask_list="mask_paths.txt"
      cat > "$mask_list"
      if [[ $(wc -l < "$mask_list") -ne "$2" ]]; then
        printf "Expected one localized mask path per input file\n" >&2
        exit 1
      fi
      printf "Combining chromosome mask results and applying 5%% FDR across genes\n" >&2
      Rscript /opt/sv-skato/sv_pgen_workflow.R gather --mask-list "$mask_list" --manifest "$3" --sv-masks "$4" --fdr-method "$1"
      printf "Finished writing combined gene results\n" >&2
    ' gather-results '~{sub(fdr_method, "'", "'\"'\"'")}' '~{length(masks)}' '~{sub(manifest, "'", "'\"'\"'")}' '~{sub(sv_masks, "'", "'\"'\"'")}' <<'RARESV_MASK_PATHS'
~{sep="\n" masks}
RARESV_MASK_PATHS
  >>>

  output {
    File mask_results = "mask_results.tsv"
    File gene_results = "gene_results.tsv"
    File significant_genes = "significant_genes.tsv"
    Array[Array[String]] follow_up_rows = if size("follow_up_manifest.tsv", "B") > 0.0 then read_tsv("follow_up_manifest.tsv") else []
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: task_memory
    disks: "local-disk ~{disk_gb} SSD"
  }
}

task gather_follow_up {
  input {
    Array[File] files
    File gene_results
    String docker_image
    String task_memory
    Int disk_gb
  }

  command <<<
    set -euo pipefail
    # Read the rendered paths as literal input and keep the list in the task directory.
    exec /bin/bash -euo pipefail -c '
      file_list="follow_up_paths.txt"
      if [[ "$1" -eq 0 ]]; then
        : > "$file_list"
      else
        cat > "$file_list"
        if [[ $(wc -l < "$file_list") -ne "$1" ]]; then
          printf "Expected one localized follow-up path per input file\n" >&2
          exit 1
        fi
      fi
      printf "Combining single-variant follow-up results and applying TreeBH\n" >&2
      Rscript /opt/sv-skato/sv_pgen_workflow.R gather-follow-up --follow-up-list "$file_list" --gene-results "$2"
      printf "Finished writing TreeBH follow-up results\n" >&2
    ' gather-follow-up '~{length(files)}' '~{sub(gene_results, "'", "'\"'\"'")}' <<'RARESV_FOLLOWUP_PATHS'
~{sep="\n" files}
RARESV_FOLLOWUP_PATHS
  >>>

  output {
    File results = "single_variant_results.tsv"
  }

  runtime {
    docker: docker_image
    cpu: 1
    memory: "~{task_memory}"
    disks: "local-disk ~{disk_gb} SSD"
  }
}
