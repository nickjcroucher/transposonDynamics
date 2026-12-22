#!/usr/bin/env nextflow
// author: ph-u (drafted with Claude)
// script: tpnMassRun.nf
// desc: farm22 LSF driver for the simulation batch in data/rerun.csv: one LSF job per run (runs last from minutes to
//       ~4 days), at most executor.queueSize jobs queued at once (nextflow.config), inside the team377f lustre file
//       quota (5.3M files shared by the team):
//         - runs enter the pipeline through a gate: at most --inflight at once, so Nextflow never holds more task
//           folders than that (it otherwise makes one per line of the run list at start; see `gate` below)
//         - each run works on its node's local disk and leaves 1 file in <stage> when it ends (sim_run.sh)
//         - run_batch.sh calls pack_runs.sh every few minutes: staged runs -> bundles of 2000 (2 files), finished runs
//           -> <sum>/done.csv, ended Nextflow task folders removed
//         - on start, runs in <sum>/done.csv and runs still held by a live LSF job (<stage>/claims/) are left out, so a
//           restart never reruns a finished run nor doubles a running one, even without Nextflow's cache
//       Step 2 of 3 in run_batch.sh (1 quota check -> 2 this pipeline + pack_runs.sh -> 3 ana_contour.sh).
// in: from src_ind/ (src_ind/nextflow.config is read automatically):
//       bsub < run_batch.bsub                                        (usual: driver job, see run_batch.bsub)
//       bash run_batch.sh -- [--option value ...]                    (the same in the foreground, e.g. in tmux)
//       nextflow run tpnMassRun.nf -resume [--option value ...]      (this step alone; then nothing is packed: run
//                                                                     pack_runs.sh by hand, see its header)
//     options: --rerun ../data/rerun.csv   runs, "replicate,scenario" per line, no header
//              --batch <rerun file name without extension>   names the stage / summary / archive folders and the failed list
//              --stage <pj>/data/stage/<batch>   per-run files waiting to be packed, and claims of running jobs
//              --sum   <pj>/data/sum/<batch>     bundle summaries (ana_contour.r sums=) and done.csv
//              --arc   <pj>/data/arc/<batch>     bundle tars (any folder the farm nodes can write, e.g. on NFS)
//              --input <pj>/data/input.csv   simulation settings of this batch; its 'gene fitness' line names the
//                            fitness table every run reads, so a batch can run on its own table (christmasRun.sh)
//              --pull true   pull the container first (as sangerHPC.sh)
//              --fitness true   remake data/<ref>-gFitness.csv from data/tnseq.csv; false keeps the tables in data/
//                            as they are (the special tables of src/gFitness_special.r)
//              --queue week  --mem 8000  --group ph17g   LSF queue, memory (MB) and user group per run
//              --budget 0    minutes of wall clock per job. 0 gives each run one job, which must then be shorter
//                            than the queue's run limit. Above 0, a run too long for that limit saves and stops at
//                            its budget, and is submitted again to carry on from that save (simulate.r, sim_run.sh),
//                            so a short queue with many free slots can run it: set it below the queue's run limit.
//              --chunks 50   with --budget, the most jobs one run may be spread over
//              --retries 2   extra attempts for a run that ends without its completion line
//              --limitExit '140'   exit codes of a job LSF killed at the queue's run limit (seen on farm22: 140,
//                            SIGUSR2): no retry, the run goes straight to <batch>_failed.csv
//                            (the stragglers step of christmasRun.sh); '' retries them like any failure
//              --oomExit 130 exit code of a job LSF killed at its memory limit (farm22: SIGINT, 130; on 20261222 the
//                            xmas1 runs died so after ~3 h at 8 GB). Such a run is submitted again with the next
//                            amount of --memSteps; past the last one it is given up (<batch>_failed.csv)
//              --memSteps '32000,64000'   memory (MB) of a run's next jobs after its 1st, 2nd... memory kill.
//                            Kept across restarts in data/<batch>_oom.csv (one line per kill), so a later pass or
//                            driver starts such a run at the memory it got to
//              --inflight <queueCap + 500>   runs in the pipeline at once (each holds a task folder of ~9 files)
//              --exclude ''  hosts to avoid, space-separated (e.g. 'node-12-4-3 node-10-5-1')
//              --lsfExtra ''  more bsub options for every job (run_batch.sh --lane gives '-sp 10': below the default 50)
// out: <stage>/<rep>_<sce>-<LSF job>.tar per ended attempt (then packed by pack_runs.sh into <arc>/ and <sum>/)
//      data/<batch>_failed.csv  runs that ended without a completion line after every attempt, in rerun.csv format
//      <pj>/nf-work  Nextflow task folders (~9 files per job), removed by pack_runs.sh soon after each job ends
// arg: 0 (options above are optional)
// date: 20261214, 20261215 (--input / --fitness: a batch can run on its own settings and gene fitness table;
//       --budget / --chunks: a run longer than the queue's limit is spread over several jobs),
//       20261216 (run gate / --inflight: the main batch filled the file quota with task folders made ahead of time),
//       20261221 (--limitExit: runs killed at the run limit are not retried),
//       20261222 (--oomExit / --memSteps: a run killed at its memory limit gets more; 130 is that, not the run limit;
//       --lsfExtra: a batch run beside another one at a lower LSF priority)

nextflow.enable.dsl = 2

import java.util.concurrent.Semaphore
import java.util.concurrent.ConcurrentHashMap
import groovyx.gpars.dataflow.DataflowQueue

// COORD: the run gate. Nextflow makes a task folder for every run it has read from the run list at once, whatever
//        executor.queueSize says (on 20261216 the 1.32M-run main batch made ~673k empty folders in 18 min and filled
//        the team quota). So runs are let into the pipeline one by one: a run takes a slot when it enters and gives
//        it back only when it has ended for good (finished, or given up after its retries / chunks). At most
//        --inflight runs, and so about that many task folders, exist at any moment.
//        (binding variables, not def, made here and never reassigned in the workflow: the errorStrategy closure of
//         SIM and release() must see the same objects)
gate  = new Semaphore((params.inflight ?: ((params.queueCap ?: 9999) as int) + 500) as int) // slots = --inflight
freed = ConcurrentHashMap.newKeySet()          // runs that gave their slot back (once per run, however often asked)
def release(String k) { if( freed.add(k) ) { gate.release() } }

params.pj       = "${projectDir}/.."          // project folder (holds src/, data/, raw/, work/)
params.rerun    = null                        // default: <pj>/data/rerun.csv
params.batch    = null                        // default: rerun file name without extension
params.stage    = null                        // default: <pj>/data/stage/<batch>
params.sum      = null                        // default: <pj>/data/sum/<batch>
params.arc      = null                        // default: <pj>/data/arc/<batch>
params.input    = null                        // default: <pj>/data/input.csv
params.pull     = true
params.fitness  = true
params.queue    = 'week'
params.mem      = 8000
params.group    = 'ph17g'
params.retries  = 2
params.budget   = 0                           // minutes of wall clock per job; 0 = each run in one job (see --chunks)
params.chunks   = 50                          // with --budget, the most jobs one run may be spread over
params.exclude  = ''
params.lsfExtra = ''                          // more bsub options for every job, e.g. '-sp 10' (a low priority: run_batch.sh --lane)
params.limitExit = '140'                      // exit codes of a job LSF killed at the run limit: no retry
params.oomExit  = 130                         // exit code of a job LSF killed at its memory limit: more memory
params.memSteps = '32000,64000'               // memory (MB) after the 1st, 2nd... memory kill of a run
params.inflight = null                        // runs in the pipeline at once (run gate); default params.queueCap + 500
params.apptainer = '/software/isg/private/wrappers/apptainer/1.4.0'
params.nfConfig = false                       // set to true by src_ind/nextflow.config (checked)

// COORD: memory per run. A run LSF killed at its memory limit (--oomExit) is given the next of --memSteps on its next
//        job. The kills are counted per run in data/<batch>_oom.csv (appended at each kill, read here), so the count
//        holds across Nextflow sessions: a hand-over or a later pass of prioRun.sh does not start it at 8 GB again.
//        (binding variables, as gate / freed above)
oomFile = new File("${new File(params.pj.toString()).canonicalPath}/data/${params.batch ?: new File((params.rerun ?: 'rerun.csv').toString()).name.replaceFirst(/\.[^.]*$/, '')}_oom.csv")
oomN    = new ConcurrentHashMap<String, Integer>()   // run -> memory kills so far
oomSeen = ConcurrentHashMap.newKeySet()               // run:attempt already counted (the strategy may be asked twice)
if( oomFile.exists() ) { oomFile.eachLine { l -> def k = l.trim(); if( k ) { oomN.merge(k, 1, { a, b -> a + b }) } } }
def memSteps() { params.memSteps.toString().tokenize(' ,').collect { it as int } }
def memFor(String k) { def n = oomN.getOrDefault(k, 0); def s = memSteps(); n == 0 || !s ? params.mem as int : s[Math.min(n, s.size()) - 1] }
def oomKill(String k, int attempt) { // count one memory kill; true while a bigger step is left to try
    if( oomSeen.add("${k}:${attempt}".toString()) ) {
        oomN.merge(k, 1, { a, b -> a + b })
        synchronized( oomFile ) { oomFile.parentFile.mkdirs(); oomFile << "${k}\n" }
    }
    oomN.getOrDefault(k, 0) <= memSteps().size()
}

// LSF options for every job: user group, memory, one host, and any hosts to avoid
def lsfOpts(mem = params.mem) {
    def sel = "mem>${mem}"
    params.exclude.toString().tokenize(' ,').each { sel += " && hname!='${it}'" }
    "-G ${params.group} -M ${mem} -R \"select[${sel}] rusage[mem=${mem}] span[hosts=1]\"" + (params.lsfExtra ? " ${params.lsfExtra}" : '')
}

// LSF jobs of this user that have not ended (empty if LSF cannot be asked, e.g. in a local test)
def liveJobs() {
    try {
        def p = ['bjobs', '-noheader', '-o', 'jobid'].execute()
        p.waitForOrKill(120000)
        return p.text.readLines().collect { it.trim() }.findAll { it ==~ /\d+/ } as Set
    } catch( Exception e ) { return [] as Set }
}

// Pull the container and (--fitness) remake data/<ref>-gFitness.csv, then check every cell type of the batch's input
// file has its GFF and the fitness table that file names.
// COORD: these input files stay in data/ on lustre; sim_run.sh copies them to each node's local disk.
process SETUP {
    tag 'pull container + gFitness'
    queue 'normal'
    clusterOptions { lsfOpts() }

    input:
    tuple val(pj), val(input)

    output:
    val true

    script:
    """
    export PATH="${params.apptainer}:\$PATH"
    mkdir -p ${pj}/data ${pj}/work
    cd ${pj}/src
    ${params.pull ? "apptainer pull --force transposondynamics_latest.sif docker://ghcr.io/nickjcroucher/transposondynamics:latest" : "test -r transposondynamics_latest.sif"}
    ${params.fitness ? "apptainer run --bind ${pj}/data:/data --pwd /src transposondynamics_latest.sif Rscript gFitness.r ../data/\$(basename ${input}) ../data/tnseq.csv" : "echo 'gene fitness tables in data/ kept as they are (--fitness false)'"}
    fit=\$(grep "^gene fitness," ${input} | cut -d, -f2) # e.g. ../data/gFitness-flat.csv -> <ref>-gFitness-flat.csv
    for a in \$(grep "^ref genome " ${input} | cut -d, -f2 | cut -d. -f1); do
      for f in ${pj}/data/\$a.gff ${pj}/data/\$a-\$(basename \$fit); do
        [[ -s \$f ]] || { echo "missing \$f (ref genome \$a in \$(basename ${input}))" >&2; exit 1; }
      done
    done
    """

    stub:
    """
    test -r ${pj}/src/transposondynamics_latest.sif
    """
}

// One simulation run = one LSF job (sim_run.sh), or several when --budget chunks it
// COORD: exit 0 only with the run's completion line. Exit 67 means the run paused at its wall-clock budget with its
//        state kept in <pj>/data/: resubmitting is how it carries on, so those attempts are counted against --chunks,
//        not --retries. Any other failure is a real one and gets --retries attempts. Runs still unfinished after
//        either count go to <batch>_failed.csv, to be submitted again as a batch of their own on a longer queue.
process SIM {
    tag "${rep}_${sce}"
    queue params.queue
    clusterOptions { lsfOpts(memFor("${rep},${sce}".toString())) }
    maxRetries Math.max(params.retries as int, params.chunks as int)
    errorStrategy {
        // COORD: killed at the queue's run limit (--limitExit): another attempt on the same queue would be killed at
        //        the same point, so the run goes straight to <batch>_failed.csv for the stragglers step (long queue)
        // COORD: killed at its memory limit (--oomExit): again with the next of --memSteps (memFor, oomKill above)
        def lim = params.limitExit.toString().tokenize(' ,').collect { it as int }
        def s = task.exitStatus == 67 ? (task.attempt <= params.chunks ? 'retry' : 'ignore')
              : task.exitStatus == (params.oomExit as int) ? (oomKill("${rep},${sce}".toString(), task.attempt as int) ? 'retry' : 'ignore')
              : lim.contains(task.exitStatus) ? 'ignore'
                                      : (task.attempt <= params.retries ? 'retry' : 'ignore')
        if( s == 'ignore' ) { release("${rep},${sce}".toString()) } // COORD: given up: its gate slot goes to the next run
        s
    }

    input:
    tuple val(rep), val(sce), val(pj), val(stage), val(input), val(ready)

    output:
    val "${rep},${sce}"

    script:
    """
    TPN_BUDGET_MIN=${params.budget} bash ${projectDir}/sim_run.sh ${pj} ${stage} ${rep} ${sce} ${task.attempt} ${input}
    """

    stub:
    """
    echo "stub ${rep} ${sce}"
    """
}

workflow {
    if( !params.nfConfig ) {
        error "src_ind/nextflow.config was not read (LSF executor and queue cap). Run from src_ind/: nextflow run tpnMassRun.nf"
    }
    def pj = file(params.pj).toAbsolutePath().normalize()
    def rerun = file(params.rerun ?: "${pj}/data/rerun.csv")
    if( !rerun.exists() ) { error "Run list not found: ${rerun}" }
    if( !params.pull && !file("${pj}/src/transposondynamics_latest.sif").exists() ) { error "No container at ${pj}/src/transposondynamics_latest.sif; use --pull true" }
    // COORD: run_batch.sh works out the same batch name and folders and passes them to pack_runs.sh (keep the two in step)
    def batch = params.batch ?: rerun.baseName
    def stage = file(params.stage ?: "${pj}/data/stage/${batch}").toAbsolutePath().normalize()
    def sum = file(params.sum ?: "${pj}/data/sum/${batch}").toAbsolutePath().normalize()

    // Runs to leave out (COORD: this, not -resume, is what makes a restart safe once pack_runs.sh removed task folders)
    //   done: finished and packed (pack_runs.sh -> <sum>/done.csv)
    //   held: a claim in <stage>/claims/ whose LSF job has not ended (sim_run.sh still running from before the restart;
    //         its result is staged and packed as usual)
    def key = { String l -> def t = l.replaceAll(/\s/, '').tokenize(','); t.size() >= 2 && t[0] ==~ /\d+/ && t[1] ==~ /\d+/ ? "${t[0] as int},${t[1] as int}".toString() : null }
    def ledger = file("${sum}/done.csv")
    def done = ledger.exists() ? (ledger.readLines().collect { key(it) }.findAll { it } as Set) : ([] as Set)
    def live = liveJobs()
    def held = [] as Set
    def claims = file("${stage}/claims")
    if( claims.exists() ) {
        // COORD: a job can end and remove its claim between the listing and the read: such a run is no longer held
        claims.eachFile { c ->
            def j = null
            try { j = c.text.trim() } catch( java.nio.file.NoSuchFileException e ) { }
            if( j && live.contains(j) ) { held << c.name.replace('_', ',') }
        }
    }
    log.info "tpnMassRun: project ${pj}; runs ${rerun}; batch ${batch}; settings ${params.input ?: 'data/input.csv'}; queue ${params.queue}; at most ${params.queueCap} jobs queued"
    log.info "tpnMassRun: " + (params.budget as int > 0 ? "${params.budget} min per job, a run spread over at most ${params.chunks} jobs" : "one job per run (no --budget)")
    log.info "tpnMassRun: left out: ${done.size()} runs finished before (${ledger}), ${held.size()} runs still running in LSF from before"

    def input = file(params.input ?: "${pj}/data/input.csv").toAbsolutePath().normalize()
    if( !input.exists() ) { error "Simulation settings not found: ${input}" }
    ready = SETUP([pj, input])
    // COORD: the run list is read here (1.3M lines is ~100 MB of heap) and fed through the gate by a thread of its
    //        own, which waits for a free slot before each run; see `gate` at the top
    def todo = new LinkedHashSet<String>()
    rerun.eachLine { l -> def k = key(l); if( k && !done.contains(k) && !held.contains(k) ) { todo << k } }
    def cap = gate.availablePermits()
    log.info "tpnMassRun: ${todo.size()} runs to do; at most ${cap} in the pipeline at once (run gate, --inflight)"
    def feed = new DataflowQueue()
    Thread.startDaemon('tpnMassRun-gate') {
        todo.each { gate.acquire(); feed << it }
        feed << Channel.STOP
    }
    runs = feed
        .map { it.tokenize(',').collect { v -> v as int } }
        .combine(ready)
        .map { rep, sce, ok -> [rep, sce, pj.toString(), stage.toString(), input.toString(), ok] }
    ok = SIM(runs)

    // Runs that ended without a completion line after every attempt: rerun.csv minus finished, held and done
    // COORD: run_batch.sh reports this file at the end; resubmit it as a batch of its own:
    //        bash run_batch.sh -- --rerun ../data/<batch>_failed.csv
    //        written only when the pipeline ends cleanly (an aborted or stopped run would list every run not yet done)
    def now = [] as Set
    def wf = workflow                          // inside the handler below, `workflow` is not the run's metadata
    ok.subscribe { now << it; release(it.toString()) } // COORD: finished: its gate slot goes to the next run
    workflow.onComplete {
        if( !wf.success ) { return }
        def fin = now + done + held
        def bad = rerun.readLines().collect { key(it) }.findAll { it && !fin.contains(it) }.unique()
        def out = file("${pj}/data/${batch}_failed.csv")
        out.text = bad ? bad.join('\n') + '\n' : ''
        log.info "tpnMassRun: ${now.size()} runs finished now, ${done.size()} before, ${held.size()} left to LSF jobs from before; ${bad.size()} did not finish -> ${out}"
    }
}
