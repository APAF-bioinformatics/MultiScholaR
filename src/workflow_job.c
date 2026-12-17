/* KIT-431: a Windows Job Object that holds one managed worker (and what it starts) to a memory ceiling.
 *
 * The limit is job-wide commit (JOB_OBJECT_LIMIT_JOB_MEMORY). Windows does not kill a process that reaches it: the
 * allocation fails. The job is associated with a completion port, and the controller reads the port without blocking
 * (workflow_job_poll) and stops the job itself when the memory-limit message has arrived.
 *
 * Elsewhere every routine is a stub that returns NULL: the R side reads NULL as "not enforced". The routines are
 * registered on every platform (src/init.c). */
#ifdef _WIN32
#ifndef WIN32_LEAN_AND_MEAN
#define WIN32_LEAN_AND_MEAN
#endif
#include <windows.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#endif
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

#ifdef _WIN32

typedef struct {
    HANDLE job;
    HANDLE port;
    HANDLE process;
} WorkflowJob;

/* PROCESS_MEMORY_COUNTERS as documented for GetProcessMemoryInfo, declared here so that no psapi import is needed. */
typedef struct {
    DWORD cb;
    DWORD PageFaultCount;
    SIZE_T PeakWorkingSetSize;
    SIZE_T WorkingSetSize;
    SIZE_T QuotaPeakPagedPoolUsage;
    SIZE_T QuotaPagedPoolUsage;
    SIZE_T QuotaPeakNonPagedPoolUsage;
    SIZE_T QuotaNonPagedPoolUsage;
    SIZE_T PagefileUsage;
    SIZE_T PeakPagefileUsage;
} WorkflowProcessCounters;

typedef BOOL (WINAPI *WorkflowCounterFunction)(HANDLE, WorkflowProcessCounters *, DWORD);

static void workflow_job_release(WorkflowJob *state) {
    if (state == NULL) return;
    if (state->process != NULL) CloseHandle(state->process);
    if (state->port != NULL) CloseHandle(state->port);
    if (state->job != NULL) CloseHandle(state->job);
    free(state);
}

static void workflow_job_finalize(SEXP pointer) {
    WorkflowJob *state = (WorkflowJob *) R_ExternalPtrAddr(pointer);
    if (state == NULL) return;
    workflow_job_release(state);
    R_ClearExternalPtr(pointer);
}

static void workflow_job_fail(WorkflowJob *state, const char *step) {
    DWORD code = GetLastError();
    workflow_job_release(state);
    Rf_error("%s failed (Windows error %lu)", step, (unsigned long) code);
}

static WorkflowJob *workflow_job_state(SEXP pointer) {
    if (TYPEOF(pointer) != EXTPTRSXP) Rf_error("a job handle is required");
    WorkflowJob *state = (WorkflowJob *) R_ExternalPtrAddr(pointer);
    if (state == NULL) Rf_error("the job handle is closed");
    return state;
}
#endif

/* Create a job with the memory limit, associate a completion port, assign the already started process by id. Returns
 * an external pointer; raises an R error naming the failed step, so the caller can say why there is no ceiling. */
SEXP workflow_job_create(SEXP pid, SEXP cap) {
#ifdef _WIN32
    if (!Rf_isNumeric(pid) || XLENGTH(pid) != 1 || !Rf_isNumeric(cap) || XLENGTH(cap) != 1)
        Rf_error("invalid job arguments");
    double process_id = Rf_asReal(pid), bytes = Rf_asReal(cap);
    if (!R_FINITE(process_id) || process_id < 1 || process_id > 4294967295.0 || !R_FINITE(bytes) || bytes < 1 ||
        bytes > (double) (SIZE_MAX / 2))
        Rf_error("invalid job arguments");
    WorkflowJob *state = (WorkflowJob *) calloc(1, sizeof(WorkflowJob));
    if (state == NULL) Rf_error("cannot allocate the job state");
    state->job = CreateJobObjectW(NULL, NULL);
    if (state->job == NULL) workflow_job_fail(state, "CreateJobObject");
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits;
    memset(&limits, 0, sizeof(limits));
    /* No BREAKAWAY flag: what the worker starts stays in the job. The die-on-unhandled-exception flag keeps an
     * error dialog from holding a refused allocation's process until the deadline. KILL_ON_JOB_CLOSE is not set:
     * the controller's own outer job already ends the worker when the controller dies. */
    limits.BasicLimitInformation.LimitFlags = JOB_OBJECT_LIMIT_JOB_MEMORY | JOB_OBJECT_LIMIT_DIE_ON_UNHANDLED_EXCEPTION;
    limits.JobMemoryLimit = (SIZE_T) bytes;
    if (!SetInformationJobObject(state->job, JobObjectExtendedLimitInformation, &limits, sizeof(limits)))
        workflow_job_fail(state, "SetInformationJobObject (limits)");
    state->port = CreateIoCompletionPort(INVALID_HANDLE_VALUE, NULL, 0, 1);
    if (state->port == NULL) workflow_job_fail(state, "CreateIoCompletionPort");
    JOBOBJECT_ASSOCIATE_COMPLETION_PORT association;
    association.CompletionKey = (PVOID) state;
    association.CompletionPort = state->port;
    if (!SetInformationJobObject(state->job, JobObjectAssociateCompletionPortInformation, &association,
        sizeof(association)))
        workflow_job_fail(state, "SetInformationJobObject (completion port)");
    state->process = OpenProcess(PROCESS_SET_QUOTA | PROCESS_TERMINATE | PROCESS_QUERY_INFORMATION | PROCESS_VM_READ,
        FALSE, (DWORD) process_id);
    if (state->process == NULL) workflow_job_fail(state, "OpenProcess");
    if (!AssignProcessToJobObject(state->job, state->process)) workflow_job_fail(state, "AssignProcessToJobObject");
    SEXP pointer = PROTECT(R_MakeExternalPtr(state, R_NilValue, R_NilValue));
    R_RegisterCFinalizerEx(pointer, workflow_job_finalize, TRUE);
    UNPROTECT(1);
    return pointer;
#else
    return R_NilValue;
#endif
}

/* Drain the completion port without blocking. TRUE when the job-memory-limit message was among the messages. */
SEXP workflow_job_poll(SEXP pointer) {
#ifdef _WIN32
    WorkflowJob *state = workflow_job_state(pointer);
    int limit = 0;
    DWORD message;
    ULONG_PTR key;
    LPOVERLAPPED overlapped;
    while (GetQueuedCompletionStatus(state->port, &message, &key, &overlapped, 0)) {
        if (message == JOB_OBJECT_MSG_JOB_MEMORY_LIMIT) limit = 1;
    }
    return Rf_ScalarLogical(limit);
#else
    return R_NilValue;
#endif
}

/* Terminate every process of the job. */
SEXP workflow_job_terminate(SEXP pointer) {
#ifdef _WIN32
    WorkflowJob *state = workflow_job_state(pointer);
    if (!TerminateJobObject(state->job, 1)) Rf_error("TerminateJobObject failed (Windows error %lu)",
        (unsigned long) GetLastError());
    return Rf_ScalarLogical(TRUE);
#else
    return R_NilValue;
#endif
}

/* Peak commit of the job's processes, and the first process's peak working set and peak commit, in bytes. */
SEXP workflow_job_peak(SEXP pointer) {
#ifdef _WIN32
    WorkflowJob *state = workflow_job_state(pointer);
    JOBOBJECT_EXTENDED_LIMIT_INFORMATION limits;
    memset(&limits, 0, sizeof(limits));
    if (!QueryInformationJobObject(state->job, JobObjectExtendedLimitInformation, &limits, sizeof(limits), NULL))
        Rf_error("QueryInformationJobObject failed (Windows error %lu)", (unsigned long) GetLastError());
    SEXP values = PROTECT(Rf_allocVector(REALSXP, 3));
    SEXP names = PROTECT(Rf_allocVector(STRSXP, 3));
    const char *labels[] = {"job_peak_commit_bytes", "process_peak_working_set_bytes", "process_peak_commit_bytes"};
    REAL(values)[0] = (double) limits.PeakJobMemoryUsed;
    REAL(values)[1] = NA_REAL;
    REAL(values)[2] = NA_REAL;
    WorkflowCounterFunction counters = (WorkflowCounterFunction) GetProcAddress(GetModuleHandleW(L"kernel32.dll"),
        "K32GetProcessMemoryInfo");
    WorkflowProcessCounters process;
    memset(&process, 0, sizeof(process));
    process.cb = sizeof(process);
    if (counters != NULL && counters(state->process, &process, sizeof(process))) {
        REAL(values)[1] = (double) process.PeakWorkingSetSize;
        REAL(values)[2] = (double) process.PeakPagefileUsage;
    }
    for (int i = 0; i < 3; ++i) SET_STRING_ELT(names, i, Rf_mkChar(labels[i]));
    Rf_setAttrib(values, R_NamesSymbol, names);
    UNPROTECT(2);
    return values;
#else
    return R_NilValue;
#endif
}

/* Whether a process id belongs to the job (a test instrument for the assignment race). */
SEXP workflow_job_contains(SEXP pointer, SEXP pid) {
#ifdef _WIN32
    WorkflowJob *state = workflow_job_state(pointer);
    if (!Rf_isNumeric(pid) || XLENGTH(pid) != 1 || !R_FINITE(Rf_asReal(pid)) || Rf_asReal(pid) < 1)
        Rf_error("invalid process id");
    HANDLE process = OpenProcess(PROCESS_QUERY_LIMITED_INFORMATION, FALSE, (DWORD) Rf_asReal(pid));
    if (process == NULL) return Rf_ScalarLogical(FALSE);
    BOOL member = FALSE;
    BOOL ok = IsProcessInJob(process, state->job, &member);
    CloseHandle(process);
    return Rf_ScalarLogical(ok && member);
#else
    return R_NilValue;
#endif
}

/* Close the job's handles. A running process stays running: the job does not kill on close. */
SEXP workflow_job_close(SEXP pointer) {
#ifdef _WIN32
    if (TYPEOF(pointer) != EXTPTRSXP) Rf_error("a job handle is required");
    workflow_job_finalize(pointer);
    return Rf_ScalarLogical(TRUE);
#else
    return R_NilValue;
#endif
}
