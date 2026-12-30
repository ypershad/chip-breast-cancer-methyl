version 1.0

# EpiDISH cell-type deconvolution from per-chromosome BSseq tarballs.
# Reference panel is the Nature Comms 850k median matrix (chr:pos hg38),
# matched directly to BSseq sites by (chr, pos).
#
# Flow:
#   1. scatter over (tarball, chromosome):
#        epidish_extract_per_chr  -> tiny TSV of ref-CpG betas for that chr
#   2. epidish_gather             -> bind, impute, run epidish(), write proportions

workflow run_epidish {
    input {
        Array[File]   bsseq_tarballs
        Array[String] chromosomes

        File   ref_csv                # in-house reference matrix (CpG x cell type, chr:pos hg38)

        String method                = "RPC"
        Float  min_ref_coverage_frac = 0.5

        File   epidish_extract_R_script
        File   epidish_gather_R_script

        Float  extract_memory      = 16
        Int    extract_cpu         = 2
        Int    extract_disk        = 100
        Int    extract_preemptible = 2
        Int    extract_maxRetries  = 3

        Float  gather_memory       = 8
        Int    gather_cpu          = 2
        Int    gather_disk         = 30
    }

    scatter (idx in range(length(bsseq_tarballs))) {
        call epidish_extract_per_chr {
            input:
                bsseq_tarball             = bsseq_tarballs[idx],
                chromosome                = chromosomes[idx],
                ref_csv                   = ref_csv,
                epidish_extract_R_script  = epidish_extract_R_script,
                memory                    = extract_memory,
                cpu                       = extract_cpu,
                disk_size                 = extract_disk,
                preemptible               = extract_preemptible,
                maxRetries                = extract_maxRetries
        }
    }

    call epidish_gather {
        input:
            ref_beta_tsvs           = epidish_extract_per_chr.ref_beta_tsv,
            ref_csv                 = ref_csv,
            method                  = method,
            min_ref_coverage_frac   = min_ref_coverage_frac,
            epidish_gather_R_script = epidish_gather_R_script,
            memory                  = gather_memory,
            cpu                     = gather_cpu,
            disk_size               = gather_disk
    }

    output {
        File        cell_proportions  = epidish_gather.proportions_tsv
        Array[File] per_chr_ref_betas = epidish_extract_per_chr.ref_beta_tsv
    }

    meta {
        author: "Yash Pershad"
        description: "Blood cell-type deconvolution via EpiDISH on BSseq tarballs."
    }
}

task epidish_extract_per_chr {
    input {
        File   bsseq_tarball
        String chromosome
        File   ref_csv
        File   epidish_extract_R_script
        Float  memory
        Int    cpu
        Int    disk_size
        Int    preemptible
        Int    maxRetries
    }

    command <<<
        set -eu -o pipefail

        echo "=== EpiDISH extract: ~{chromosome} ==="

        tar -xzf ~{bsseq_tarball}
        BSSEQ_DIR="${PWD}/bsseq_~{chromosome}"
        if [ ! -d "${BSSEQ_DIR}" ]; then
            echo "ERROR: ${BSSEQ_DIR} not found after untar."
            ls -la
            exit 1
        fi

        OUT_TSV="${PWD}/~{chromosome}_ref_betas.tsv"

        Rscript ~{epidish_extract_R_script} \
            "${BSSEQ_DIR}" \
            "~{chromosome}" \
            "~{ref_csv}" \
            "${OUT_TSV}"
    >>>

    output {
        File ref_beta_tsv = "~{chromosome}_ref_betas.tsv"
    }

    runtime {
        docker:      "briansha/r_superset_general_tools:4.1.0"
        memory:      memory + " GB"
        disks:       "local-disk " + disk_size + " HDD"
        cpu:         cpu
        preemptible: preemptible
        maxRetries:  maxRetries
    }
}

task epidish_gather {
    input {
        Array[File] ref_beta_tsvs
        File        ref_csv
        String      method
        Float       min_ref_coverage_frac
        File        epidish_gather_R_script
        Float       memory
        Int         cpu
        Int         disk_size
    }

    command <<<
        set -eu -o pipefail

        echo "=== EpiDISH gather + run ==="

        files_list=ref_beta_files.txt
        : > "${files_list}"
        for f in ~{sep=' ' ref_beta_tsvs}; do
            echo "$f" >> "${files_list}"
        done
        echo "Per-chr files:"
        cat "${files_list}"

        # Install EpiDISH if not in image.
        Rscript -e '
            if (!"EpiDISH" %in% rownames(installed.packages())) {
                BiocManager::install("EpiDISH", update = FALSE, ask = FALSE)
            }
        '

        OUT_TSV="${PWD}/cell_proportions.tsv"

        Rscript ~{epidish_gather_R_script} \
            "${files_list}" \
            "~{ref_csv}" \
            "~{method}" \
            ~{min_ref_coverage_frac} \
            "${OUT_TSV}"

        echo ""
        echo "Output preview:"
        head -5 "${OUT_TSV}"
    >>>

    output {
        File proportions_tsv = "cell_proportions.tsv"
    }

    runtime {
        docker: "briansha/r_superset_general_tools:4.1.0"
        memory: memory + " GB"
        disks:  "local-disk " + disk_size + " HDD"
        cpu:    cpu
    }
}