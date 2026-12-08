#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: satay_download.sh
# desc: download the SATAY yeast transposon-sequencing reads (ENA) and the S288C reference (SGD),
#       laid out as a TraDIS2counts project folder (https://github.com/ph-u/TraDIS2counts)
# in: bash src_ind/satay_download.sh               (prepare, then submit one LSF job per run + a check job)
#     bash satay_download.sh prepare | run <i> | finish   (single steps; 'run' without <i> uses $LSB_JOBINDEX)
#     LSF: cd src_ind && bsub < satay_download.sh   (runs prepare on the node, then submits the array)
# out: ../satay/ (see "Layout" below); LSF logs in ../satay/logs/
# arg: 0-2
# date: 20261208
#
# ------------------------------------------------------------------------------
# Data
#   ENA PRJEB14804 / ERP016475 (ArrayExpress E-MTAB-4885): Michel et al. 2017 eLife,
#       doi:10.7554/eLife.23570. 7 samples, 7 MiSeq runs, ~8.8 GB.
#   ENA PRJEB35463 / ERP118510 ("SATAY2.0", Kornmann lab): Michel et al. 2019 bioRxiv,
#       doi:10.1101/866483. 14 samples, 28 runs, ~10.3 GB.
#   SGD published_datasets/Michel_2017_PMID_28481201: processed bigWig tracks of the 2017
#       paper (8 tracks, 25 MB). Kept for cross-checks only; TraDIS2counts does not read them.
#   SGD S288C reference genome, current release (FASTA + GFF).
#   doi:10.1007/978-1-0716-2257-5_20 (Methods Mol Biol 2022) is a protocol and has no data of its own.
#
# Layout (TraDIS2counts project folder)
#   satay/reads/<id>/<id>_L<n>_R1.fastq.gz   one folder per sample; each ENA run is one "lane"
#   satay/assemblies/S288C.fasta             S288C reference, contigs renamed chrI..chrXVI, chrmt
#   satay/data/metadata.tsv                  TraDIS2counts sample sheet
#   satay/src/                               TraDIS2counts pipeline (copied from GitHub)
#   satay/reference/                         SGD GFF (S288C.gff) and release.txt (e.g. R64-5-1)
#   satay/sgd/                               SGD bigWig tracks of Michel 2017
#   satay/manifest.tsv                       one row per ENA run: sample, lane, URL, md5, read count
#
# Transposon tag
#   SATAY reads start in yeast DNA right next to the MiniDs end; they carry no tag. TraDIS2counts
#   (Bio-Tradis) keeps only reads that start with its tag and then cuts the tag off. So this script
#   prepends TAG (default GATTCATCAG, the pipeline default) with quality 'I' to every read. The
#   mapped read and the insertion position are unchanged. TAG= (empty) keeps the reads as they are.
#
# Settings (environment variables)
#   STUDIES   ENA studies to fetch            "PRJEB14804 PRJEB35463"
#   RUNS      only these run accessions        (all)        e.g. RUNS="ERR3671422" for a test
#   SATAY_DIR output folder                    ../satay
#   TAG       tag prepended to every read      GATTCATCAG
#   STRAIN    strain name in the sample sheet  S288C
#   KEEP_RAW  1 keeps the ENA files in satay/raw/ as well   0
#   QUEUE     LSF queue for the download jobs  normal
#   LSF_GROUP LSF group                        ph17g
#   MAX_JOBS  download jobs running at once    8
#   PARALLEL  downloads at once without LSF    4
#   PROXY     web proxy; "none" for no proxy   http://wwwcache.sanger.ac.uk:3128 when bsub exists
# ------------------------------------------------------------------------------

# BSUB -G ph17g
# BSUB -o ../work/pj02-%J-%I.o
# BSUB -e ../work/pj02-%J-%I.e
# BSUB -q normal
# BSUB -M 8000
# BSUB -R "select[mem>8000] rusage[mem=8000] span[hosts=1]"
# BSUB -J "euk_download"

set -euo pipefail

STUDIES=${STUDIES:-"PRJEB14804 PRJEB35463"}
RUNS=${RUNS:-}
# "bsub < satay_download.sh" runs a spooled copy in ~/.lsbatch, so fall back to the submit folder
src="${BASH_SOURCE[0]}"
[[ "$(basename "${src}")" != satay_download.sh && -n "${LS_SUBCWD:-}" ]] && src="${LS_SUBCWD}/satay_download.sh"
SELF="$(cd "$(dirname "${src}")" && pwd)/satay_download.sh"
SATAY_DIR=${SATAY_DIR:-$(cd "$(dirname "${SELF}")/.." && pwd)/satay}
TAG=${TAG-GATTCATCAG}
STRAIN=${STRAIN:-S288C}
KEEP_RAW=${KEEP_RAW:-0}
QUEUE=${QUEUE:-normal}
LSF_GROUP=${LSF_GROUP:-ph17g}
MAX_JOBS=${MAX_JOBS:-8}
PARALLEL=${PARALLEL:-4}

ENA_API="https://www.ebi.ac.uk/ena/portal/api/filereport"
SGD="https://s3-us-west-2.amazonaws.com/sgd-archive.yeastgenome.org"
PIPELINE_GIT="https://github.com/ph-u/TraDIS2counts.git"

# Web proxy: farm22 compute nodes reach the internet only through the Sanger proxy
if [[ "${PROXY:-}" == "none" ]]; then
    unset HTTP_PROXY HTTPS_PROXY http_proxy https_proxy
elif [[ -n "${PROXY:-}" ]] || { command -v bsub > /dev/null 2>&1 && [[ -z "${HTTPS_PROXY:-}${https_proxy:-}" ]]; }; then
    PROXY=${PROXY:-http://wwwcache.sanger.ac.uk:3128}
    export HTTP_PROXY="${PROXY}" HTTPS_PROXY="${PROXY}" http_proxy="${PROXY}" https_proxy="${PROXY}"
fi

log(){ echo "[$(date '+%F %T')] $*"; }
md5of(){ if command -v md5sum > /dev/null 2>&1; then md5sum "$1" | cut -d ' ' -f 1; else md5 -q "$1"; fi; }
zip_c(){ if command -v pigz > /dev/null 2>&1; then pigz -p "${LSB_DJOB_NUMPROC:-2}" -c; else gzip -c; fi; }
fetch(){ curl -fsSL --retry 5 --retry-delay 20 --connect-timeout 60 "$@"; }

# ---- prepare: manifest, sample sheet, reference, pipeline -----------------------
prepare(){
    mkdir -p "${SATAY_DIR}"/{reads,assemblies,data/pipeline_info,reference,sgd,src,logs,tmp,ena}
    cd "${SATAY_DIR}"

    # 1) ENA run tables -> manifest.tsv
    #    sample id = <study label>-<sample title>, letters/digits/hyphens only (no '_' or '.',
    #    so satay_tnseq.sh can build file names that never contain one another)
    local m=manifest.tsv.part
    printf 'idx\trun\tstudy\tsample_id\tlane\tgroup\turl\tmd5\tbytes\tread_count\tinstrument\n' > "${m}"
    local study label n=0
    for study in ${STUDIES}; do
        case "${study}" in
            PRJEB14804|ERP016475) label=Michel2017 ;;
            PRJEB35463|ERP118510) label=Michel2019 ;;
            *) label=${study} ;;
        esac
        log "ENA run table for ${study} (${label})"
        fetch "${ENA_API}?accession=${study}&result=read_run&format=tsv&fields=run_accession,sample_accession,sample_title,sample_alias,instrument_model,read_count,fastq_bytes,fastq_ftp,fastq_md5" \
            > "ena/${study}.tsv"
        # Columns: 1 run, 2 sample, 3 title, 4 alias, 5 instrument, 6 reads, 7 bytes, 8 ftp, 9 md5
        awk -F '\t' -v OFS='\t' -v study="${study}" -v label="${label}" -v runs=" ${RUNS} " '
            NR == 1 { next }
            runs != "  " && index(runs, " " $1 " ") == 0 { next }
            {
                name = ($3 != "") ? $3 : $4; sub(/^E-MTAB-[0-9]+:/, "", name)
                gsub(/[^A-Za-z0-9]+/, "-", name); gsub(/^-|-$/, "", name)
                # R1 file: "<run>_1.fastq.gz" for paired runs, else the single file
                n = split($8, f, ";"); split($9, md, ";"); bytes = $7; split(bytes, b, ";"); k = 1
                for (i = 1; i <= n; i++) if (f[i] ~ /_1\.fastq\.gz$/) k = i
                print $1, study, label "-" name, $2, label, "https://" f[k], md[k], b[k], $6, $5
            }' "ena/${study}.tsv" | sort -t $'\t' -k3,3 -k1,1 > "tmp/${study}.runs"
        # Lanes: runs of one sample numbered L1, L2, ... in accession order
        awk -F '\t' -v OFS='\t' -v n="${n}" '
            { lane[$3]++; print ++n, $1, $2, $3, lane[$3], $5, $6, $7, $8, $9, $10 }' "tmp/${study}.runs" >> "${m}"; rm -f "tmp/${study}.runs"
        n=$(( $(wc -l < "${m}") - 1 ))
    done
    (( n > 0 )) || { echo "ERROR: no runs found for STUDIES='${STUDIES}' RUNS='${RUNS}'" >&2; exit 1; }
    # Two samples with the same cleaned title in one study would be merged; stop instead
    local dup
    dup=$(awk -F '\t' 'NR > 1 { s[$4] = s[$4] == "" ? $3 : s[$4]; if (s[$4] != $3) print $4 }' "${m}" | sort -u)
    [[ -z "${dup}" ]] || { echo "ERROR: sample ids used by two studies: ${dup}" >&2; exit 1; }
    mv "${m}" manifest.tsv
    log "manifest.tsv: ${n} runs, $(cut -f 4 manifest.tsv | sed 1d | sort -u | wc -l | tr -d ' ') samples, $(awk -F '\t' 'NR > 1 { s += $9 } END { printf "%.1f", s / 1e9 }' manifest.tsv) GB"

    # 2) TraDIS2counts sample sheet (tab-separated, exactly these column names)
    { printf 'Strain\tRaw sequencing sample ID\tExperimental group\n'
      awk -F '\t' -v OFS='\t' -v s="${STRAIN}" 'NR > 1 && !seen[$4]++ { print s, $4, $6 }' manifest.tsv
    } > data/metadata.tsv

    # 3) S288C reference from SGD: FASTA with contigs named as in the SGD GFF (chrI..chrXVI, chrmt)
    if [[ ! -s "assemblies/${STRAIN}.fasta" || ! -s "reference/${STRAIN}.gff" ]]; then
        log "SGD S288C reference"
        fetch -o tmp/sgd_ref.tgz "${SGD}/sequence/S288C_reference/S288C_reference_genome_Current_Release.tgz"
        rm -rf tmp/sgd_ref && mkdir -p tmp/sgd_ref && tar -xzf tmp/sgd_ref.tgz -C tmp/sgd_ref
        local fsa gff rel
        fsa=$(find tmp/sgd_ref -name 'S288C_reference_sequence_*.fsa.gz' | head -n 1)
        gff=$(find tmp/sgd_ref -name 'saccharomyces_cerevisiae_*.gff.gz' | head -n 1)
        rel=$(basename "${fsa}" | sed -E 's/^S288C_reference_sequence_(R[0-9-]+)_.*/\1/')
        gzip -dc "${fsa}" | awk '
            /^>/ {
                if (match($0, /\[chromosome=[^]]+\]/)) name = "chr" substr($0, RSTART + 12, RLENGTH - 13)
                else if ($0 ~ /location=mitochondrion/) name = "chrmt"
                else { name = substr($1, 2); gsub(/[^A-Za-z0-9._-]/, "_", name) }
                print ">" name; next }
            { print }' > "assemblies/${STRAIN}.fasta.part"
        mv "assemblies/${STRAIN}.fasta.part" "assemblies/${STRAIN}.fasta"
        gzip -dc "${gff}" | sed '/^##FASTA/,$d' > "reference/${STRAIN}.gff"
        echo "${rel}" > reference/release.txt
        cp tmp/sgd_ref/*/*.README reference/ 2> /dev/null || true
        rm -rf tmp/sgd_ref tmp/sgd_ref.tgz
        log "reference ${rel}: $(grep -c '^>' "assemblies/${STRAIN}.fasta") contigs"
    fi

    # 4) SGD processed tracks of Michel 2017 (bigWig), for cross-checks
    if [[ ! -s sgd/Michel_2017_PMID_28481201.README ]]; then
        log "SGD Michel 2017 bigWig tracks"
        local d="${SGD}/published_datasets/Michel_2017_PMID_28481201"
        fetch -o sgd/Michel_2017_PMID_28481201.zip "${d}/Michel_2017_PMID_28481201.zip"
        unzip -q -o -j sgd/Michel_2017_PMID_28481201.zip -x '__MACOSX/*' -d sgd
        rm sgd/Michel_2017_PMID_28481201.zip
    fi

    # 5) TraDIS2counts pipeline into satay/src (an existing, possibly edited copy is kept)
    if [[ ! -s src/TraDIS2counts.nf ]]; then
        log "TraDIS2counts pipeline"
        rm -rf tmp/pipeline
        git clone -q --depth 1 "${PIPELINE_GIT}" tmp/pipeline
        cp tmp/pipeline/src/* src/
        git -C tmp/pipeline log -1 --format='%H %cs' > src/PIPELINE_COMMIT
        rm -rf tmp/pipeline
    fi
}

# ---- run: download one ENA run, check it and write it as a tagged lane ------------
run_one(){
    local i=$1
    cd "${SATAY_DIR}"
    local row run sid lane url md5 nreads
    row=$(awk -F '\t' -v i="${i}" '$1 == i' manifest.tsv)
    [[ -n "${row}" ]] || { echo "ERROR: no manifest row ${i}" >&2; exit 1; }
    IFS=$'\t' read -r _ run _ sid lane _ url md5 _ nreads _ <<< "${row}"

    local out="reads/${sid}/${sid}_L${lane}_R1.fastq.gz"
    if [[ -s "${out}" && -s "${out}.done" ]]; then log "${run}: done before (${out})"; return 0; fi
    mkdir -p "reads/${sid}" tmp
    local raw="tmp/${run}.fastq.gz" try
    for try in 1 2 3; do
        log "${run}: download try ${try}: ${url}"
        fetch -C - -o "${raw}" "${url}" || true
        [[ -s "${raw}" && "$(md5of "${raw}")" == "${md5}" ]] && break
        log "${run}: md5 mismatch or failed download; starting again"
        rm -f "${raw}"
    done
    [[ -s "${raw}" ]] || { echo "ERROR: ${run}: no valid download after 3 tries" >&2; exit 1; }

    log "${run}: writing ${out} (tag '${TAG}')"
    local qual; qual=$(printf '%*s' "${#TAG}" '' | tr ' ' 'I')
    gzip -dc "${raw}" \
        | awk -v t="${TAG}" -v q="${qual}" -v cnt="tmp/${run}.count" '
            NR % 4 == 2 { $0 = t $0 } NR % 4 == 0 { $0 = q $0 } { print }
            END { printf "%d\n", NR / 4 > cnt }' \
        | zip_c > "${out}.part"
    local got; got=$(cat "tmp/${run}.count")
    if [[ -n "${nreads}" && "${got}" != "${nreads}" ]]; then
        echo "ERROR: ${run}: ${got} reads written, ENA lists ${nreads}" >&2; rm -f "${out}.part"; exit 1
    fi
    mv "${out}.part" "${out}"
    if [[ "${KEEP_RAW}" == 1 ]]; then mkdir -p raw && mv "${raw}" "raw/${run}.fastq.gz"; else rm -f "${raw}"; fi
    rm -f "tmp/${run}.count"
    printf '%s\t%s\t%s\t%s\n' "${run}" "${md5}" "${got}" "${TAG}" > "${out}.done"
    log "${run}: ${got} reads OK"
}

# ---- finish: check every run arrived, report what is missing ----------------------
finish(){
    cd "${SATAY_DIR}"
    local missing
    missing=$(awk -F '\t' 'NR > 1 { f = "reads/" $4 "/" $4 "_L" $5 "_R1.fastq.gz.done"; if ((getline x < f) <= 0) print $1 ":" $2; close(f) }' manifest.tsv)
    {
        printf 'run\tsample_id\tlane\treads\tbytes_on_disk\n'
        awk -F '\t' -v OFS='\t' 'NR > 1 { print $2, $4, $5 }' manifest.tsv | while IFS=$'\t' read -r r s l; do
            f="reads/${s}/${s}_L${l}_R1.fastq.gz"
            printf '%s\t%s\t%s\t%s\t%s\n' "${r}" "${s}" "${l}" "$(cut -f 3 "${f}.done" 2> /dev/null || echo NA)" "$(wc -c 2> /dev/null < "${f}" | tr -d ' ' || echo NA)"
        done
    } > download_summary.tsv
    rmdir tmp 2> /dev/null || true
    if [[ -n "${missing}" ]]; then
        log "MISSING runs (manifest row:run): ${missing//$'\n'/ }"
        log "Run 'bash src_ind/satay_download.sh' again: finished runs are skipped."
        exit 1
    fi
    log "All $(( $(wc -l < manifest.tsv) - 1 )) runs present; see ${SATAY_DIR}/download_summary.tsv"
    log "Next: cd ${SATAY_DIR}/src && NF_EXTRA_ARGS=\"--pool_by_strain false\" bsub < sangerHPC_TraDIS2counts.sh"
}

# ---- main ------------------------------------------------------------------------
case "${1:-all}" in
    prepare) ( prepare ) ;;
    run)     ( run_one "${2:-${LSB_JOBINDEX:?run needs an index or LSB_JOBINDEX}}" ) ;;
    finish)  ( finish ) ;;
    all)
        ( prepare )
        n=$(( $(wc -l < "${SATAY_DIR}/manifest.tsv") - 1 ))
        # Settings travel to the jobs explicitly (env), whatever LSF copies of this shell
        export SATAY_DIR TAG KEEP_RAW
        envs="SATAY_DIR=${SATAY_DIR} TAG=${TAG} KEEP_RAW=${KEEP_RAW}${PROXY:+ PROXY=${PROXY}}"
        if command -v bsub > /dev/null 2>&1; then
            # One job per run in the normal queue: each run is 0.1-1.8 GB and takes well under an hour.
            # MAX_JOBS caps how many download from ENA at once.
            bsub -G "${LSF_GROUP}" -q "${QUEUE}" -n 2 -M 1000 -R "select[mem>1000] rusage[mem=1000] span[hosts=1]" \
                -J "satayDL[1-${n}]%${MAX_JOBS}" -o "${SATAY_DIR}/logs/dl-%J-%I.o" -e "${SATAY_DIR}/logs/dl-%J-%I.e" \
                "env ${envs} bash ${SELF} run"
            bsub -G "${LSF_GROUP}" -q "${QUEUE}" -n 1 -M 500 -R "select[mem>500] rusage[mem=500]" \
                -J "satayDLcheck" -w "ended(satayDL)" -o "${SATAY_DIR}/logs/check-%J.o" -e "${SATAY_DIR}/logs/check-%J.e" \
                "env ${envs} bash ${SELF} finish"
            log "Submitted ${n} download jobs (satayDL) and a check job (satayDLcheck); follow with: bjobs -w"
        else
            log "No bsub: downloading ${n} runs here, ${PARALLEL} at a time"
            seq 1 "${n}" | xargs -P "${PARALLEL}" -I {} bash "${SELF}" run {} || true
            ( finish )
        fi
        ;;
    *) echo "usage: bash satay_download.sh [prepare|run <i>|finish]" >&2; exit 1 ;;
esac

exit 0
