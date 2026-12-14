#!/bin/env bash
# author: ph-u (drafted with Claude)
# script: satay_tnseq.sh
# desc: turn TraDIS2counts results for the SATAY samples into model inputs: one Tn-seq count table
#       (format of data/tnseq.csv) and one matching single-region GFF per sample
# in: bash src_ind/satay_tnseq.sh [key=value ...]
#     e.g. bash satay_tnseq.sh annot=bakta metric=reads
#     LSF: cd src_ind && bsub < satay_tnseq.sh   (defaults only; for key=value use: bsub ... bash satay_tnseq.sh k=v)
# out: <out>/SATAY_<sample>_<ref>.csv (locus_tag,count) and <out>/SATAY_<sample>_<ref>.gff;
#      <satay>/tnseq_index_<annot>.tsv lists every pair with its raw/input.csv line
# arg: 0-9 (key=value)
# date: 20261208
#
# ------------------------------------------------------------------------------
# Settings (key=value; defaults in brackets)
#   satay   TraDIS2counts project folder made by satay_download.sh   [../satay next to this script]
#   out     where the count tables and GFFs go                       [../data next to this script]
#   annot   sgd   : SGD genes (systematic names, e.g. YAL001C), counted here from the pipeline's
#                   insertion-site tables (data/06_insertion_sites/)
#           bakta : the pipeline's own Bakta genes and gene counts (data/07_gene_counts/). Bakta is
#                   a bacterial annotator, so its gene models for yeast are approximate  [sgd]
#   metric  ins   : unique insertion sites per gene (transposon count)
#           reads : reads at those sites                              [ins]
#   trim5, trim3  fraction of each gene ignored at its 5' / 3' end (annot=sgd only; the same
#                 defaults as TraDIS2counts --trim5 / --trim3)       [0, 0.1]
#   mito    yes keeps the mitochondrial genome (chrmt) in the GFF and counts  [no]
#   pooled  yes also converts the <strain>_pooled analysis            [no]
#   strain  strain name in the sample sheet                          [S288C]
#   nested  drop : genes wholly inside another gene are left out of the GFF and counts (see below)
#           keep : every gene keeps its own count (e.g. for the NCBI GFF of input.csv's
#                  'ref genome diploid', which has the nested genes; a gene missing from the
#                  fitness table would count as essential)          [drop]
#   types   regex of GFF feature types kept as genes (annot=sgd)
#           [gene|pseudogene|blocked_reading_frame|transposable_element_gene|(nc|sno|sn|r|t|telomerase_)RNA_gene]
#
# Naming
#   Each sample gets one stem, SATAY_<sample>_<ref>, e.g. SATAY_Michel2017-WildType1_R64-5-1
#   (<ref> = SGD release, or "bakta"). The stem goes straight into raw/input.csv:
#       ref genome diploid,SATAY_Michel2017-WildType1_R64-5-1,<note>
#   and the count table is <out>/<stem>.csv:
#       Rscript gFitness.r ../raw/input.csv ../data/SATAY_Michel2017-WildType1_R64-5-1.csv
#   which writes the diploid hosts' fitness table <out>/<stem>-gFitness.csv
#   Sample ids contain no '_' or '.', so no stem is part of another and func.r's gffClean()
#   (which takes the text before the first '.' and looks for it in GFF file names) finds one GFF.
#
# GFF layout
#   The model reads one circular genome (func.r gIn() joins the regions of a multi-chromosome GFF
#   end to end itself; here it is done explicitly). The nuclear chromosomes
#   are joined end to end in FASTA order (chrI, chrII, ..., chrXVI) into one region
#   named after the strain, and gene coordinates are shifted accordingly. Each gene row keeps
#   its own chromosome and position in the attributes chrom, chrom_start and chrom_end.
#   The intergenic stretch that spans two chromosome ends counts as one intergenic region.
#   Genes wholly inside another gene are left out (listed in <satay>/tnseq_nested_dropped_<annot>.tsv),
#   because func.r gIn() would cut the outer gene short at the nested gene's start (to length 0
#   when both start at the same base; gFitness.r then skips it).
# ------------------------------------------------------------------------------

# BSUB -G ph17g
# BSUB -o ../work/pj02-%J-%I.o
# BSUB -e ../work/pj02-%J-%I.e
# BSUB -q normal
# BSUB -M 1000
# BSUB -R "select[mem>1000] rusage[mem=1000] span[hosts=1]"
# BSUB -J "euk_tnseq"

set -euo pipefail

# "bsub < satay_tnseq.sh" runs a spooled copy in ~/.lsbatch, so fall back to the submit folder
src="${BASH_SOURCE[0]}"
[[ "$(basename "${src}")" != satay_tnseq.sh && -n "${LS_SUBCWD:-}" ]] && src="${LS_SUBCWD}/satay_tnseq.sh"
here="$(cd "$(dirname "${src}")" && pwd)"
satay="${here}/../satay"; out="${here}/../data"
annot=sgd; metric=ins; trim5=0; trim3=0.1; mito=no; pooled=no; strain=S288C; nested=drop
types='gene|pseudogene|blocked_reading_frame|transposable_element_gene|(nc|sno|sn|r|t|telomerase_)RNA_gene'
for kv in "$@"; do
    case "${kv}" in
        satay=*|out=*|annot=*|metric=*|trim5=*|trim3=*|mito=*|pooled=*|strain=*|types=*|nested=*) declare "${kv}" ;;
        *) echo "ERROR: unknown setting '${kv}' (see the header of $(basename "$0"))" >&2; exit 1 ;;
    esac
done
[[ "${annot}" == sgd || "${annot}" == bakta ]] || { echo "ERROR: annot must be sgd or bakta" >&2; exit 1; }
[[ "${metric}" == ins || "${metric}" == reads ]] || { echo "ERROR: metric must be ins or reads" >&2; exit 1; }
[[ "${nested}" == drop || "${nested}" == keep ]] || { echo "ERROR: nested must be drop or keep" >&2; exit 1; }
[[ -d "${satay}" ]] || { echo "ERROR: no SATAY folder ${satay}" >&2; exit 1; }
satay=$(cd "${satay}" && pwd); mkdir -p "${out}"; out=$(cd "${out}" && pwd)

fasta="${satay}/assemblies/${strain}.fasta"
sheet="${satay}/data/metadata.tsv"
for f in "${fasta}" "${sheet}"; do [[ -s "${f}" ]] || { echo "ERROR: ${f} not found" >&2; exit 1; }; done

if [[ "${annot}" == sgd ]]; then
    src_gff="${satay}/reference/${strain}.gff"; idkey=ID
    ref=$(tr -d ' \n.' < "${satay}/reference/release.txt")
else
    src_gff="${satay}/data/04_annotation/bakta/${strain}_bakta/${strain}.gff3"; idkey=locus_tag; types='.+'
    ref=bakta
fi
[[ -s "${src_gff}" ]] || { echo "ERROR: annotation ${src_gff} not found" >&2; exit 1; }

tmp=$(mktemp -d "${TMPDIR:-/tmp}/satay_tnseq.XXXXXX"); trap 'rm -rf "${tmp}"' EXIT

# ---- 1) model GFF and gene table, shared by all samples ---------------------------
# rows.tsv: concatenated start, end, the 9 GFF columns, then locus_tag, chrom, chrom_start, chrom_end, strand
awk -F '\t' -v OFS='\t' -v strain="${strain}" -v idkey="${idkey}" -v types="^(${types})\$" -v mito="${mito}" \
    -v rows="${tmp}/rows.tsv" -v region="${tmp}/region.gff" '
    function attr(s, k,   n, a, i) { n = split(s, a, ";"); for (i = 1; i <= n; i++) if (index(a[i], k "=") == 1) return substr(a[i], length(k) + 2); return "" }
    # first file: the assembly, for contig order and lengths
    FNR == NR {
        if (/^>/) { c = substr($1, 2); order[++nc] = c; next }
        len[c] += length($0); next
    }
    FNR == 1 {
        total = 0; chroms = ""
        for (i = 1; i <= nc; i++) {
            c = order[i]
            if (mito != "yes" && c ~ /^(chrmt|chrM|mt|MT|mito.*)$/) continue
            off[c] = total; total += len[c]
            chroms = chroms (chroms == "" ? "" : ",") c ":" off[c] + 1 "-" total
        }
        printf "%s\tSATAY\tregion\t1\t%d\t.\t+\t.\tID=%s;Name=%s;Is_circular=false;chromosomes=%s\n", strain, total, strain, strain, chroms > region
    }
    /^##FASTA/ { exit }
    /^#/ || NF < 9 { next }
    $3 !~ types || !($1 in off) { next }
    {
        id = attr($9, idkey); if (id == "" || seen[id]++) next
        g = attr($9, "gene"); gsub(/[;=]/, "", g)
        a = "ID=" id ";Name=" id ";locus_tag=" id (g != "" ? ";gene=" g : "") ";chrom=" $1 ";chrom_start=" $4 ";chrom_end=" $5
        s = $4 + off[$1]; e = $5 + off[$1]
        print s, e, strain, $2, $3, s, e, ".", $7, ".", a, id, $1, $4, $5, $7 > rows
    }' "${fasta}" "${src_gff}"
[[ -s "${tmp}/rows.tsv" ]] || { echo "ERROR: no genes of types /${types}/ with '${idkey}' found in ${src_gff}" >&2; exit 1; }
# Genes lying wholly inside another gene (e.g. Ty1 TYA inside TYA-TYB, dubious ORFs inside verified
# ones) are dropped: func.r gIn() shortens a gene to the start of the next one, which would give the
# outer gene a length of 0 or less. Insertions in them still count for the outer gene.
dropped="${satay}/tnseq_nested_dropped_${annot}.tsv"
sort -t $'\t' -k1,1n -k2,2nr "${tmp}/rows.tsv" | awk -F '\t' -v OFS='\t' -v drop="${dropped}" -v anno="${annot}" -v keep="${nested}" '
    BEGIN { print "locus_tag", "chrom", "chrom_start", "chrom_end", "inside", "annot" > drop }
    $2 > maxe { maxe = $2; outer = $12; print; next }
    keep == "keep" { print; next }
    { print $12, $13, $14, $15, outer, anno > drop }' > "${tmp}/kept.tsv"
ndrop=$(( $(wc -l < "${dropped}") - 1 ))
{ printf '##gff-version 3\n'
  awk -F '\t' '{ printf "##sequence-region %s %s %s\n", $1, $4, $5 }' "${tmp}/region.gff"
  printf '# SATAY model GFF made by satay_tnseq.sh on %s from %s (annot=%s, mito=%s)\n' "$(date +%F)" "${src_gff#"${satay}/"}" "${annot}" "${mito}"
  cat "${tmp}/region.gff"
  cut -f 3-11 "${tmp}/kept.tsv"
} > "${tmp}/model.gff"
cut -f 12- "${tmp}/kept.tsv" > "${tmp}/genes.tsv"
ngene=$(wc -l < "${tmp}/genes.tsv" | tr -d ' ')
echo "[$(date '+%F %T')] ${ngene} genes from ${src_gff#"${satay}/"} (${ndrop} nested genes dropped, listed in ${dropped}); genome $(awk -F '\t' '{ print $5 }' "${tmp}/region.gff") bp"

# ---- 2) one count table + GFF per sample ------------------------------------------
samples=$(awk -F '\t' 'NR > 1 { print $2 "\t" $3 }' "${sheet}")
[[ "${pooled}" == yes ]] && samples+=$'\n'"${strain}_pooled"$'\tpooled'
index="${satay}/tnseq_index_${annot}.tsv"
printf 'stem\tsample\tgroup\tannot\tmetric\tgenes\tgenes_hit\ttotal_count\tcount_table\tgff\tinput_csv_line\n' > "${index}.part"

while IFS=$'\t' read -r sample group; do
    [[ -n "${sample}" ]] || continue
    stem="SATAY_$(echo "${sample}" | sed 's/[^A-Za-z0-9-]/-/g')_${ref}"
    if [[ "${annot}" == sgd ]]; then
        sites="${satay}/data/06_insertion_sites/${strain}/${sample}.insertion_sites.tsv.gz"
        [[ -s "${sites}" ]] || { echo "WARNING: ${sample}: no ${sites#"${satay}/"}; skipped" >&2; continue; }
        # Genes are put in 1 kb bins so each site is checked only against nearby genes
        gzip -dc "${sites}" | awk -F '\t' -v OFS=',' -v t5="${trim5}" -v t3="${trim3}" -v metric="${metric}" '
            FNR == NR {
                n++; id[n] = $1; len = $4 - $3 + 1
                if ($5 == "-") { s = $3 + int(len * t3); e = $4 - int(len * t5) } else { s = $3 + int(len * t5); e = $4 - int(len * t3) }
                c[n] = $2; st[n] = s; en[n] = e
                for (b = int(s / 1000); b <= int(e / 1000); b++) bin[$2, b] = bin[$2, b] " " n
                next
            }
            FNR == 1 && $1 == "contig" { next }
            {
                k = split(bin[$1, int($2 / 1000)], g, " ")
                for (i = 1; i <= k; i++) { j = g[i]; if ($2 >= st[j] && $2 <= en[j]) { ins[j]++; rd[j] += $5 } }
            }
            END { print "locus_tag", "count"; for (j = 1; j <= n; j++) print id[j], (metric == "reads" ? rd[j] : ins[j]) + 0 }
        ' "${tmp}/genes.tsv" - > "${tmp}/${stem}.csv"
    else
        counts="${satay}/data/07_gene_counts/${strain}/${sample}/${sample}.gene_insert_sites.tsv"
        [[ -s "${counts}" ]] || { echo "WARNING: ${sample}: no ${counts#"${satay}/"}; skipped" >&2; continue; }
        awk -F '\t' -v OFS=',' -v col="$([[ "${metric}" == reads ]] && echo read_count || echo ins_count)" '
            FNR == NR {
                if (FNR == 1) { for (i = 1; i <= NF; i++) h[$i] = i; if (!("locus_tag" in h) || !(col in h)) { print "missing column " col > "/dev/stderr"; exit 1 }; next }
                v[$h["locus_tag"]] = $h[col]; next
            }
            FNR == 1 { print "locus_tag", "count" }
            { x = v[$1]; print $1, (x == "" || x == "NA") ? 0 : x + 0 }
        ' "${counts}" "${tmp}/genes.tsv" > "${tmp}/${stem}.csv"
    fi
    mv "${tmp}/${stem}.csv" "${out}/${stem}.csv"
    cp "${tmp}/model.gff" "${out}/${stem}.gff"
    awk -F ',' -v OFS='\t' -v stem="${stem}" -v s="${sample}" -v grp="${group}" -v a="${annot}" -v m="${metric}" \
        -v csv="${out}/${stem}.csv" -v gff="${out}/${stem}.gff" '
        NR > 1 { n++; if ($2 > 0) hit++; tot += $2 }
        END { print stem, s, grp, a, m, n, hit + 0, tot + 0, csv, gff, "ref genome diploid," stem ",SATAY " s " (" a "; " m ")" }' \
        "${out}/${stem}.csv" >> "${index}.part"
done <<< "${samples}"

mv "${index}.part" "${index}"
n=$(( $(wc -l < "${index}") - 1 ))
(( n > 0 )) || { echo "ERROR: no sample had TraDIS2counts output under ${satay}/data" >&2; exit 1; }
echo "[$(date '+%F %T')] ${n} samples written to ${out}; index: ${index}"
cut -f 1,6-8 "${index}" | column -t
echo
echo "To use one, set the 'ref genome diploid' line of raw/input.csv to its stem, e.g."
echo "  $(sed -n 2p "${index}" | cut -f 11)"
echo "and make its gene fitness table from src/:"
csv=$(sed -n 2p "${index}" | cut -f 9)
[[ -d "${here}/../data" && "${out}" == "$(cd "${here}/../data" && pwd)" ]] && csv="../data/$(basename "${csv}")"
echo "  Rscript gFitness.r ../raw/input.csv ${csv}"
exit 0
