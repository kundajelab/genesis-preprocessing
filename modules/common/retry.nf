// Retries for processes whose memory and time needs are hard to predict. Such a process
// estimates both from its inputs and retries only when an attempt ran out of memory or of time,
// with twice that resource each time, or failed for a transient system/container-runtime reason,
// with the same resources; any other failure stops the run as before:
//
//     include { oomMemoryOf ; retryTimeOf ; retryErrorStrategy } from '../common/retry'
//
//     process EXAMPLE {
//         memory { oomMemoryOf(task, 2.GB + 4 * bam.size().B) }
//         time { retryTimeOf(task, 10.min + 1.h * bam.size() / 1e9) }
//         errorStrategy { retryErrorStrategy(task) }
//         maxRetries 2
//
// NOTE: these must be called inside a directive closure. A bare call in a process body is taken
// for a directive name and fails with "Unknown process directive".

// The end of the task log in workDir, its .command.log (up to 64 KB), where Slurm and
// podman-hpc/docker write their reports. Empty when workDir is null or the log cannot be read.
def taskLogEnd(workDir) {
    if (workDir == null) {
        return ''
    }
    def logFile = java.nio.file.Paths.get(workDir.toString(), '.command.log')
    try {
        if (!java.nio.file.Files.exists(logFile)) {
            return ''
        }
        // NOTE: a ByteBuffer rather than a byte array, which Nextflow's script syntax cannot create
        java.nio.channels.FileChannel.open(logFile).withCloseable { log ->
            def tailSize = Math.min(log.size(), 65536L)
            def tail = java.nio.ByteBuffer.allocate(tailSize as int)
            // A read of a regular file fills the buffer, up to the end of the file.
            log.read(tail, log.size() - tailSize)
            return new String(tail.array(), 0, tail.position(), 'UTF-8')
        }
    } catch (IOException _exception) {
        return ''
    }
}

// Whether the end of the Slurm log of the job in workDir, its .command.log, contains text. Only
// the end is read, which is where Slurm writes its reports.
def slurmLogEndContains(workDir, text) {
    taskLogEnd(workDir).contains(text)
}

// Whether Slurm recorded killing processes of the job in workDir for running out of memory:
// "error: Detected N oom_kill event(s) in StepId=...".
def slurmReportedOutOfMemory(workDir) {
    slurmLogEndContains(workDir, 'oom_kill')
}

// Whether Slurm recorded cancelling the job in workDir at its time limit:
// "*** JOB N ON NODE CANCELLED AT TIME DUE TO TIME LIMIT ***".
def slurmReportedTimeLimit(workDir) {
    slurmLogEndContains(workDir, 'DUE TO TIME LIMIT')
}

// Whether an attempt ran out of memory: killed with SIGKILL (137), or SIGBUS (135), which a job
// can get when it touches memory the kernel cannot provide. Or, when Slurm logged that it killed
// some of the job's processes for memory:
// - exit status 1: a script that handles a failed command (as QC does SPP's) or a killed trace
//   monitor then exits 1, hiding the 137;
// - exit status 140 or 143, the time limit's SIGUSR2 or SIGTERM (see wasOutOfTime): a program
//   whose worker processes were killed can wait for them until then, as bamCoverage does.
//   Without an OOM kill, either is only out of time, which more memory would not help.
def wasOutOfMemory(exitStatus, workDir) {
    exitStatus in [135, 137] ||
        (exitStatus in [1, 140, 143, Integer.MAX_VALUE] && slurmReportedOutOfMemory(workDir))
}

// Whether an attempt, by its trace record, ran for at least 95% of the time it requested.
def ranToTimeLimit(trace) {
    def realtime = trace?.get('realtime')
    def time = trace?.get('time')
    realtime != null && time && (realtime as long) >= 0.95 * (time as long)
}

// Whether an attempt ran out of time. Nextflow has Slurm send the job SIGUSR2 30 s before its
// time limit (--signal B:USR2@30), on which the job script exits 140, as the DAP-seq run's timed
// out tasks did. A job still running at the limit is cancelled before it records an exit status,
// with Slurm's report in its log. The local executor instead stops a task that exceeds its time
// with SIGTERM, on which the job script exits 143; so would Slurm's own SIGTERM at the limit. A
// task cancelled by hand (scancel, Ctrl-C) exits 143 too, so a 143 counts only when the attempt
// ran to its time limit (ranToTimeLimit, from trace: the attempt's trace record). So does an
// attempt with no exit status (Integer.MAX_VALUE) that ran to its limit: the local executor stops a
// containerized task (podman-hpc) before it records one, so its retry would otherwise get the
// same time, as for a system termination, and time out again. Not when it also
// ran out of memory (see wasOutOfMemory): a program can wait for workers killed for memory until
// the time limit, and more time would not help it.
def wasOutOfTime(exitStatus, workDir, trace = null) {
    def stoppedAtLimit = exitStatus in [143, Integer.MAX_VALUE] && ranToTimeLimit(trace)
    !wasOutOfMemory(exitStatus, workDir) &&
        (exitStatus == 140 || stoppedAtLimit || slurmReportedTimeLimit(workDir))
}

// Whether an attempt ended without an exit status for a reason Slurm did not log: cancelled by the
// system, or its node failed (Nextflow: "terminated for an unknown reason"; exit status
// Integer.MAX_VALUE). Retried with the same memory and time, since neither ran out.
def wasTerminatedExternally(exitStatus, workDir, trace = null) {
    exitStatus == Integer.MAX_VALUE &&
        !wasOutOfMemory(exitStatus, workDir) &&
        !wasOutOfTime(exitStatus, workDir, trace)
}

// Whether podman-hpc, podman, or docker exited 125 with a transient system, filesystem, or lock
// error in the task log (e.g. Lustre EINTR "statfs ...: interrupted system call"). Permanent
// exit-125 failures (bad image, unknown flag, missing mount) match none of these and still stop
// the run. Retried with the same memory and time, since neither ran out.
def wasTransientContainerError(exitStatus, workDir) {
    if (exitStatus != 125) {
        return false
    }
    def tail = taskLogEnd(workDir).toLowerCase(java.util.Locale.ROOT)
    return [
        'interrupted system call',
        'stale file handle',
        'resource temporarily unavailable',
        'input/output error',
        'transport endpoint is not connected',
        'database is locked',
        'timed out',
        'text file busy',
    ].any { message -> tail.contains(message) }
}

// Memory for this attempt: the estimate on the first, then twice the last attempt's when it ran
// out of memory, or the same when it failed otherwise.
def oomMemoryOf(task, baseMem) {
    if (!task.previousTrace) {
        return baseMem
    }
    def previous = task.previousTrace.memory as long
    def previousOom = wasOutOfMemory(task.exitStatus, task.previousTrace.get('workdir'))
    return (previousOom ? 2 * previous : previous).B
}

// Time for this attempt: the estimate on the first, then twice the last attempt's when it ran
// out of time, or the same when it failed otherwise.
def retryTimeOf(task, baseTime) {
    if (!task.previousTrace) {
        return baseTime
    }
    def previous = task.previousTrace.time as long
    def previousTimeout = wasOutOfTime(task.exitStatus, task.previousTrace.get('workdir'),
                                       task.previousTrace)
    return (previousTimeout ? 2 * previous : previous).ms
}

// Retry an attempt only when it ran out of memory or of time, and not when it already had the
// most of that the profile allows (resourceLimits): the next attempt would get the same again.
// Also retry, with the same resources, an attempt the system terminated or that hit a transient
// container-runtime error (exit 125 with a recognized runtime/filesystem message in the log).
def retryErrorStrategy(task) {
    def memoryCeiling = task.resourceLimits?.memory
    def timeCeiling = task.resourceLimits?.time
    def memoryAtCeiling = memoryCeiling && task.memory && task.memory >= memoryCeiling
    def timeAtCeiling = timeCeiling && task.time && task.time >= timeCeiling
    def retryMemory = wasOutOfMemory(task.exitStatus, task.workDir) && !memoryAtCeiling
    // In errorStrategy, previousTrace is the attempt that just failed.
    def retryTime = wasOutOfTime(task.exitStatus, task.workDir, task.previousTrace) && !timeAtCeiling
    def terminated = wasTerminatedExternally(task.exitStatus, task.workDir, task.previousTrace)
    def containerError = wasTransientContainerError(task.exitStatus, task.workDir)
    retryMemory || retryTime || terminated || containerError ? 'retry' : 'terminate'
}
