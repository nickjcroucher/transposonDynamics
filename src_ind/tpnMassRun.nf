#!/usr/bin/env nextflow
// author: ph-u (drafted with Claude)
// script: tpnMassRun.nf
// desc: farm22 LSF driver for the simulation batch in data/rerun.csv: runs are submitted as LSF job arrays of
//       1111 runs (array directive), never more than 9999 runs in the queue (RUN + PEND) at once; a new array is
//       submitted as soon as 1111 queue slots are free. A retried run is resubmitted on its own (Nextflow).
//       Replaces sangerHPC.sh + sangerHPC_child.sh (one 'tdy[1-N]' job array) for batches larger than an LSF array.
// in:  from src_ind/ on farm22 (the settings in src_ind/nextflow.config are read automatically):
//        module load nextflow/25.10.4
//        bsub -q basement -G ph17g -M 8000 -R "select[mem>8000] rusage[mem=8000]" -o ../work/tpnMassRun-%J.o -e ../work/tpnMassRun-%J.e \
//             "NXF_OPTS='-Xms1g -Xmx6g' nextflow run tpnMassRun.nf -resume"
//      options (--name value): --rerun ../data/rerun.csv   runs, "replicate,scenario" per line, no header
//                              --pull true                 pull the container and remake data/<ref>-gFitness.csv first (as sangerHPC.sh)
//                              --queue week  --mem 8000  --group ph17g   LSF queue, memory (MB) and user group per run
//                              --retries 2                 extra attempts for a failed run before it is given up
//                              --exclude ''                hosts to avoid, space-separated (e.g. 'node-12-4-3 node-10-5-1')
// out: data/ana--*.rda and tPn--*.rda (as before); one log per run in work/pj02-nf-<replicate>_<scenario>.log,
//      which ana_contour.r reads for the "simulation completed" line;
//      data/rerun_failed.csv: the runs that failed every attempt, in rerun.csv format, ready to resubmit
// notes: - the queue cap (executor.queueSize, counted in runs, not arrays) and the array size (params.arraySize) are
//          set in src_ind/nextflow.config; this script stops if that file was not read. Keep queueCap a multiple of
//          arraySize (9 x 1111 = 9999): an array is submitted only when all its runs fit under the cap
//        - the last runs of the batch go out as one partial array once no runs are left to collect
//        - every path is absolute, so a node that starts a job in /tmp cannot lose it silently (the 10 Dec failure):
//          a job that cannot see the project folder fails and is retried
//        - Nextflow's own task folders go to <pj>/nf-work (set in nextflow.config) and are removed after a clean finish
//        - if the driver job ends early, rerun the same bsub line: -resume skips the runs that already finished
// date: 20261214

nextflow.enable.dsl = 2

params.pj       = "${projectDir}/.."          // project folder on farm22 (holds src/, data/, raw/, work/)
params.rerun    = null                        // default: <pj>/data/rerun.csv
params.pull     = true
params.queue    = 'week'
params.mem      = 8000
params.group    = 'ph17g'
params.retries  = 2
params.exclude  = ''
params.apptainer = '/software/isg/private/wrappers/apptainer/1.4.0'
params.nfConfig = false                       // set to true by src_ind/nextflow.config (checked)
params.arraySize = 1111                       // runs per LSF job array (nextflow.config)

// LSF options for every job: user group, memory, one host, and any hosts to avoid
def lsfOpts() {
    def sel = "mem>${params.mem}"
    params.exclude.toString().tokenize(' ,').each { sel += " && hname!='${it}'" }
    "-G ${params.group} -M ${params.mem} -R \"select[${sel}] rusage[mem=${params.mem}] span[hosts=1]\""
}

// Pull the container and remake data/<ref>-gFitness.csv (ref genome of tnseq.csv's organism), as sangerHPC.sh does before submitting the runs;
// then check that every cell type in data/input.csv has its GFF and fitness table in data/
process SETUP {
    tag 'pull container + gFitness'
    queue 'normal'
    clusterOptions { lsfOpts() }

    input:
    val pj

    output:
    val true

    script:
    """
    export PATH="${params.apptainer}:\$PATH"
    mkdir -p ${pj}/data ${pj}/work
    cd ${pj}/src
    ${params.pull ? "apptainer pull --force transposondynamics_latest.sif docker://ghcr.io/nickjcroucher/transposondynamics:latest" : "test -r transposondynamics_latest.sif"}
    apptainer run --bind ${pj}/data:/data --pwd /src transposondynamics_latest.sif Rscript gFitness.r ../data/input.csv ../data/tnseq.csv
    # every cell type in input.csv needs data/<accession>.gff and data/<accession>-gFitness.csv
    for a in \$(grep "^ref genome " ${pj}/data/input.csv | cut -d, -f2 | cut -d. -f1); do
      for f in ${pj}/data/\$a.gff ${pj}/data/\$a-gFitness.csv; do
        [[ -s \$f ]] || { echo "missing \$f (ref genome \$a in data/input.csv)" >&2; exit 1; }
      done
    done
    """

    stub:
    """
    test -r ${pj}/src/transposondynamics_latest.sif
    """
}

// One simulation run (as simMaster.sh + sangerHPC_child.sh did for one array index)
process SIM {
    tag "${rep}_${sce}"
    queue params.queue
    clusterOptions { lsfOpts() }              // same value for every run: job arrays need uniform queue and clusterOptions
    array params.arraySize                    // runs per LSF job array; retries go out as single jobs
    maxRetries params.retries
    errorStrategy { task.attempt <= params.retries ? 'retry' : 'ignore' } // given-up runs go to data/rerun_failed.csv

    input:
    tuple val(rep), val(sce), val(pj), val(ready)

    output:
    val "${rep},${sce}"

    script:
    """
    export PATH="${params.apptainer}:\$PATH"
    sif=${pj}/src/transposondynamics_latest.sif
    log=${pj}/work/pj02-nf-${rep}_${sce}.log
    if [[ ! -r \$sif || ! -w ${pj}/data || ! -w ${pj}/work ]]; then
      echo "\$(hostname) cannot reach ${pj}" >&2; exit 64
    fi
    echo "\$(date) : host \$(hostname); LSF job \${LSB_JOBID:-NA}" > \$log
    apptainer run --bind ${pj}/data:/data --pwd /src \$sif \\
      Rscript simulate.r ../data/input.csv ../raw/seed.csv ${rep} ../raw/scenario.csv.gz ${sce} >> \$log 2>&1
    grep -q "simulation completed ${rep} - ${sce} *\$" \$log # no completion line: count as failed
    """

    stub:
    """
    echo "\$(date) : stub; simulation completed ${rep} - ${sce} " > ${pj}/work/pj02-nf-${rep}_${sce}.log
    """
}

workflow {
    if( !params.nfConfig ) {
        error "src_ind/nextflow.config was not read (it sets the LSF executor and the 9999-job queue cap). Run from src_ind/: nextflow run tpnMassRun.nf"
    }
    def pj = file(params.pj).toAbsolutePath().normalize()
    def rerun = file(params.rerun ?: "${pj}/data/rerun.csv")
    if( !rerun.exists() ) { error "Run list not found: ${rerun}" }
    if( !params.pull && !file("${pj}/src/transposondynamics_latest.sif").exists() ) { error "No container at ${pj}/src/transposondynamics_latest.sif; use --pull true" }
    log.info "tpnMassRun: project ${pj}; runs ${rerun} (${rerun.countLines()} lines); queue ${params.queue}; LSF job arrays of ${params.arraySize} runs; at most ${params.queueCap} runs queued"

    ready = SETUP(pj)
    runs = Channel.fromPath(rerun)
        .splitCsv(header: false)
        .filter { it.size() >= 2 && it[0].toString().trim() ==~ /\d+/ }
        .map { [it[0].toString().trim() as int, it[1].toString().trim() as int] }
        .unique()
        .combine(ready)
        .map { rep, sce, ok -> [rep, sce, pj, ok] }
    done = SIM(runs)

    // Runs that never finished: rerun.csv minus the finished ones, written as a new run list
    done.collect().ifEmpty([])
        .subscribe { l ->
            def ok = l as Set
            def bad = rerun.readLines().collect { it.replaceAll(/\s/, '') }.findAll { it ==~ /\d+,\d+.*/ }
                .collect { it.tokenize(',')[0..1].collect { v -> v as int }.join(',') }.unique().findAll { !ok.contains(it) }
            def out = file("${pj}/data/rerun_failed.csv")
            out.text = bad ? bad.join('\n') + '\n' : ''
            log.info "tpnMassRun: ${ok.size()} runs finished; ${bad.size()} failed every attempt -> ${out}"
        }
}
