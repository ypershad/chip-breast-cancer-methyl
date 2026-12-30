version 1.0

# Pipeline to build per-chromosome HDF5-backed BSseq objects from Bismark CX_report files.
#
# Flow:
#   1. find_cx_files                  -> every CX_report.txt.gz in the listed GCS folders,
#                                        plus an optional file of extra gs:// paths
#   2. scatter over samples:
#        extract_cg_split_by_chr      -> one pass: CG context, covered rows only,
#                                        written straight to 23 per-chr files
#   3. transpose samples x chrs -> chrs x samples
#   4. scatter over chromosomes:
#        build_bsseq_per_chr          -> bsseq::read.bismark on all samples for that chr,
#                                        restricted to Twist-captured CpGs, saved as HDF5-backed SE
#
# Changes from version 6 (2026-12-18):
#   - Samples come from one or more folders plus an optional list of individual paths,
#     so samples from other sequencing projects can be added.
#   - CG extraction is a single awk pass and drops rows with zero coverage
#     (read.bismark fills loci that are absent with zero, so the result is the same).
#   - A sample with data on some chromosomes but not others now fails its shard
#     instead of being skipped on those chromosomes only.
#   - Build step symlinks inputs instead of copying, and writes an uncompressed tar
#     (the HDF5 payload is already compressed).
#   - Use with bsseq_generation_v2.R, which keeps CpGs adjacent to another CpG.

workflow make_bsseq_objects {
    input {
        Array[String] cx_report_directories
        File?  extra_cx_paths
        File   bsseq_r_script
        File   twist_bed
        Array[String] chromosomes = [
            "chr1","chr2","chr3","chr4","chr5","chr6","chr7","chr8",
            "chr9","chr10","chr11","chr12","chr13","chr14","chr15","chr16",
            "chr17","chr18","chr19","chr20","chr21","chr22","chrX"
        ]
        # Indices into BSgenome.Hsapiens.UCSC.hg38 seqnames, parallel to `chromosomes`.
        Array[Int] chromosome_indices = [
            1,2,3,4,5,6,7,8,9,10,11,12,13,14,15,16,17,18,19,20,21,22,23
        ]
    }

    call find_cx_files {
        input:
            directories    = cx_report_directories,
            extra_cx_paths = extra_cx_paths
    }

    scatter (cx_file in find_cx_files.cx_files) {
        call extract_cg_split_by_chr {
            input:
                cx_file     = cx_file,
                chromosomes = chromosomes
        }
    }

    # (N_samples, N_chr) -> (N_chr, N_samples)
    Array[Array[File]] per_sample_by_chr = transpose(extract_cg_split_by_chr.per_chr_files)

    scatter (idx in range(length(chromosomes))) {
        call build_bsseq_per_chr {
            input:
                chromosome       = chromosomes[idx],
                chromosome_index = chromosome_indices[idx],
                cg_files         = per_sample_by_chr[idx],
                bsseq_r_script   = bsseq_r_script,
                twist_bed        = twist_bed
        }
    }

    output {
        Array[File]   bsseq_tarballs    = build_bsseq_per_chr.bsseq_tarball
        Array[File]   skipped_samples   = build_bsseq_per_chr.skipped_samples
        Array[String] bsseq_chromosomes = chromosomes
        File          cx_file_list      = find_cx_files.cx_file_list
    }

    meta {
        author: "Yash Pershad"
        description: "Build per-chromosome HDF5-backed BSseq objects from Bismark CX reports (Twist methylome panel)."
    }
}

task find_cx_files {
    input {
        Array[String] directories
        File?  extra_cx_paths
        Int    cpu    = 1
        Float  memory = 2
    }

    command <<<
        set -eu -o pipefail

        : > from_dirs.txt
        for d in ~{sep=' ' directories}; do
            d="${d%/}/"
            gsutil ls "${d}*.CX_report.txt.gz" > one_dir.txt
            echo "${d}: $(wc -l < one_dir.txt) CX_report files"
            cat one_dir.txt >> from_dirs.txt
        done

        # Optional extra paths: strip Windows line endings and blank lines, then
        # confirm each object exists (gsutil ls exits non-zero if any is missing).
        : > extra.txt
        EXTRA="~{extra_cx_paths}"
        if [ -n "${EXTRA}" ]; then
            tr -d '\r' < "${EXTRA}" | grep -v '^[[:space:]]*$' > extra.txt || true
        fi
        if [ -s extra.txt ]; then
            echo "Extra paths listed: $(wc -l < extra.txt)"
            if grep -v '\.CX_report\.txt\.gz$' extra.txt; then
                echo "ERROR: the extra paths above do not end in .CX_report.txt.gz"; exit 1
            fi
            xargs gsutil ls < extra.txt > extra_found.txt
            if [ "$(sort -u extra.txt | wc -l)" -ne "$(sort -u extra_found.txt | wc -l)" ]; then
                echo "ERROR: some extra paths were not found in GCS"; exit 1
            fi
        fi

        cat from_dirs.txt extra.txt | sort -u > cx_files.txt
        echo "Total CX_report files: $(wc -l < cx_files.txt)"

        # Sample name = file basename, and it becomes the BSseq column name, so it
        # must be unique across folders.
        dups=$(sed 's#.*/##' cx_files.txt | sort | uniq -d)
        if [ -n "${dups}" ]; then
            echo "ERROR: duplicate sample file names across inputs:"; echo "${dups}"; exit 1
        fi
    >>>

    output {
        Array[File] cx_files     = read_lines("cx_files.txt")
        File        cx_file_list = "cx_files.txt"
    }

    runtime {
        # Pinned so call caching is stable. Confirm the tag exists before the first run.
        docker: "google/cloud-sdk:455.0.0-slim"
        memory: memory + " GB"
        cpu:    cpu
    }
}

# Per-sample: one pass over the CX report, keeping CG-context rows with at least
# one read on the requested chromosomes, written to one file per chromosome.
# Output is an explicit Array[File] in the same order as the `chromosomes`
# workflow input, so the workflow-level transpose lines up.
#
# NOTE: this task hard-codes chr1..chr22,chrX in the output array. If you change
# the `chromosomes` workflow input, update the output array here to match.
task extract_cg_split_by_chr {
    input {
        File   cx_file
        Array[String] chromosomes
        Float  memory      = 4
        Int    cpu         = 2
        Int    preemptible = 2
        Int    maxRetries  = 3
    }

    Int    disk_size   = ceil(20 + 2 * size(cx_file, "GiB"))
    String sample_name = basename(cx_file, ".CX_report.txt.gz")

    command <<<
        set -eu -o pipefail

        echo "Sample: ~{sample_name}"

        # Start from empty files so every expected output exists.
        for chr in ~{sep=' ' chromosomes}; do
            : > ~{sample_name}_${chr}_CG_report.txt
        done

        # Real Twist CX reports are hundreds of MB to several GB gzipped. Anything
        # under 1 MB is a truncated or failed upload (51-byte "empty gzip" files
        # have turned up in the source bucket). Leave all 23 files empty so the
        # sample is dropped from every chromosome, and say so loudly.
        cx_size=$(stat -c%s ~{cx_file})
        echo "Input gz size: ${cx_size} bytes"

        if [ "${cx_size}" -lt 1048576 ]; then
            echo "!!! WARNING: ~{sample_name} input is suspiciously small (${cx_size} bytes)."
            echo "!!! Emitting 23 empty per-chr files; the sample will be skipped."
        else
            # Bismark CX columns: chr, pos, strand, count_meth, count_unmeth, context, trinucleotide.
            gzip -cd ~{cx_file} | awk -F'\t' -v s="~{sample_name}" -v chrs="~{sep=' ' chromosomes}" '
                BEGIN { n = split(chrs, a, " "); for (i = 1; i <= n; i++) ok[a[i]] = 1 }
                $6 == "CG" && ($4 + $5) > 0 && ($1 in ok) { print > (s "_" $1 "_CG_report.txt") }
            '
        fi

        echo "=== Output verification ==="
        n_empty=0
        n_total=0
        for chr in ~{sep=' ' chromosomes}; do
            f=~{sample_name}_${chr}_CG_report.txt
            rows=$(wc -l < "$f")
            echo "  ${f}  ${rows} rows"
            n_total=$((n_total + 1))
            if [ "${rows}" -eq 0 ]; then n_empty=$((n_empty + 1)); fi
        done

        # All empty = skipped sample (handled downstream). Some empty = something
        # is wrong with this file; fail rather than build objects whose sample
        # sets differ by chromosome.
        if [ "${n_empty}" -gt 0 ] && [ "${n_empty}" -lt "${n_total}" ]; then
            echo "ERROR: ~{sample_name} has no covered CpGs on ${n_empty} of ${n_total} chromosomes."
            exit 1
        fi
    >>>

    output {
        Array[File] per_chr_files = [
            "~{sample_name}_chr1_CG_report.txt",
            "~{sample_name}_chr2_CG_report.txt",
            "~{sample_name}_chr3_CG_report.txt",
            "~{sample_name}_chr4_CG_report.txt",
            "~{sample_name}_chr5_CG_report.txt",
            "~{sample_name}_chr6_CG_report.txt",
            "~{sample_name}_chr7_CG_report.txt",
            "~{sample_name}_chr8_CG_report.txt",
            "~{sample_name}_chr9_CG_report.txt",
            "~{sample_name}_chr10_CG_report.txt",
            "~{sample_name}_chr11_CG_report.txt",
            "~{sample_name}_chr12_CG_report.txt",
            "~{sample_name}_chr13_CG_report.txt",
            "~{sample_name}_chr14_CG_report.txt",
            "~{sample_name}_chr15_CG_report.txt",
            "~{sample_name}_chr16_CG_report.txt",
            "~{sample_name}_chr17_CG_report.txt",
            "~{sample_name}_chr18_CG_report.txt",
            "~{sample_name}_chr19_CG_report.txt",
            "~{sample_name}_chr20_CG_report.txt",
            "~{sample_name}_chr21_CG_report.txt",
            "~{sample_name}_chr22_CG_report.txt",
            "~{sample_name}_chrX_CG_report.txt"
        ]
        String sample_name_out = sample_name
    }

    runtime {
        docker:      "gcr.io/nygc-public/genome-utils:v8"
        memory:      memory + " GB"
        disks:       "local-disk " + disk_size + " HDD"
        cpu:         cpu
        preemptible: preemptible
        maxRetries:  maxRetries
    }
}

# Per-chromosome: build HDF5-backed BSseq across all samples.
# Per-sample CG files are symlinked into a single directory the R script globs.
task build_bsseq_per_chr {
    input {
        String chromosome
        Int    chromosome_index
        Array[File] cg_files
        File   bsseq_r_script
        File   twist_bed
        Float  memory      = 64
        Int    cpu         = 8
        Int    preemptible = 0
        Int    maxRetries  = 1
    }

    Int disk_size = ceil(100 + 3 * size(cg_files, "GiB"))

    command <<<
        set -eu -o pipefail

        echo "=== Building BSseq for ~{chromosome} (index ~{chromosome_index}) ==="
        echo "Input CG files: ~{length(cg_files)}"

        CG_DIR="${PWD}/cg_reports_~{chromosome}"
        TMP_DIR="${PWD}/tmp_~{chromosome}"
        OUT_DIR="${PWD}/bsseq_~{chromosome}"
        mkdir -p "${CG_DIR}" "${TMP_DIR}"

        # The R script globs `*.CG_report.txt`, so link
        # <sample>_<chr>_CG_report.txt as <sample>_<chr>.CG_report.txt.
        #
        # 0-byte files are samples whose source gz was truncated (every chromosome
        # is empty for those; see extract_cg_split_by_chr). read.bismark fails on
        # an empty file, so they are left out and listed in the skipped file.
        skipped_file=~{chromosome}_skipped_samples.txt
        : > "${skipped_file}"
        n_staged=0
        n_skipped=0
        for f in ~{sep=' ' cg_files}; do
            bn=$(basename "$f")
            new_name="${bn%_CG_report.txt}.CG_report.txt"
            if [ -s "$f" ]; then
                ln -s "$(readlink -f "$f")" "${CG_DIR}/${new_name}"
                n_staged=$((n_staged + 1))
            else
                sample=${bn%_~{chromosome}_CG_report.txt}
                echo "${sample}" >> "${skipped_file}"
                n_skipped=$((n_skipped + 1))
            fi
        done
        echo "Staged ${n_staged} CG files; skipped ${n_skipped} empty inputs"
        if [ "${n_skipped}" -gt 0 ]; then
            echo "Skipped samples (no data for ~{chromosome}):"
            sed 's/^/  /' "${skipped_file}"
        fi

        if [ "${n_staged}" -eq 0 ]; then
            echo "ERROR: no non-empty CG files for ~{chromosome}. Aborting."
            exit 1
        fi

        R < ~{bsseq_r_script} --vanilla --args \
            ~{chromosome_index} \
            ~{twist_bed} \
            "${CG_DIR}" \
            "${TMP_DIR}" \
            "${OUT_DIR}" \
            ~{cpu}

        # Plain tar: the HDF5 payload is already compressed.
        tar -cf ~{chromosome}_bsseq.tar -C "${PWD}" "bsseq_~{chromosome}"
        echo "Tarball: ~{chromosome}_bsseq.tar ($(du -h ~{chromosome}_bsseq.tar | cut -f1))"
    >>>

    output {
        File bsseq_tarball    = "~{chromosome}_bsseq.tar"
        File skipped_samples  = "~{chromosome}_skipped_samples.txt"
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
