/* KIT-285 step 1, TEST ONLY, Windows only: the x87 precision observed on DuckDB's worker threads, and the
 * C-API names the native DIA rollup resolves, tested in the bundle's own R process. LGPL-3.0-or-later.
 * Written for this repository; it contains no code of any other project. Removed after step 1.
 * Not compiled on other platforms: the whole file is under _WIN32, and Makevars lists the object only there. */
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOGDI
#define NOMINMAX
#include <windows.h>
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>
#include <float.h>
#include <stdint.h>
#include <stdarg.h>
#include <stdio.h>
#include <string.h>
#define DUCKDB_STATIC_BUILD
#include "duckdb.h"

/* ---- names tested against the engine's export table, by the call the provider makes (GetProcAddress) ---- */
static const char *const provider_names[] = {
    "duckdb_create_data_chunk", "duckdb_create_list_type", "duckdb_create_logical_type",
    "duckdb_create_scalar_function", "duckdb_create_selection_vector",
    "duckdb_create_struct_type", "duckdb_data_chunk_get_size", "duckdb_data_chunk_get_vector",
    "duckdb_data_chunk_set_size", "duckdb_destroy_data_chunk", "duckdb_destroy_logical_type",
    "duckdb_destroy_scalar_function", "duckdb_destroy_selection_vector",
    "duckdb_list_vector_get_child", "duckdb_register_scalar_function",
    "duckdb_scalar_function_add_parameter", "duckdb_scalar_function_set_error",
    "duckdb_scalar_function_set_function", "duckdb_scalar_function_set_name",
    "duckdb_scalar_function_set_return_type", "duckdb_scalar_function_set_special_handling",
    "duckdb_selection_vector_get_data_ptr", "duckdb_struct_vector_get_child",
    "duckdb_validity_row_is_valid", "duckdb_validity_set_row_invalid", "duckdb_vector_copy_sel",
    "duckdb_vector_ensure_validity_writable", "duckdb_vector_get_column_type",
    "duckdb_vector_get_data", "duckdb_vector_get_validity", "duckdb_vector_size",
};
static const char *const query_names[] = {
    "duckdb_append_data_chunk", "duckdb_appender_close", "duckdb_appender_create_ext",
    "duckdb_appender_destroy", "duckdb_appender_error", "duckdb_bind_boolean",
    "duckdb_bind_double", "duckdb_bind_int32", "duckdb_bind_null",
    "duckdb_bind_parameter_index", "duckdb_bind_varchar_length", "duckdb_close",
    "duckdb_column_count", "duckdb_column_logical_type", "duckdb_column_name",
    "duckdb_column_type", "duckdb_connect", "duckdb_connection_get_arrow_options",
    "duckdb_create_config", "duckdb_create_data_chunk", "duckdb_data_chunk_from_arrow",
    "duckdb_data_chunk_get_size", "duckdb_data_chunk_get_vector", "duckdb_data_chunk_to_arrow",
    "duckdb_destroy_arrow_converted_schema", "duckdb_destroy_arrow_options",
    "duckdb_destroy_config", "duckdb_destroy_data_chunk", "duckdb_destroy_error_data",
    "duckdb_destroy_logical_type", "duckdb_destroy_prepare", "duckdb_destroy_result",
    "duckdb_disconnect", "duckdb_error_data_has_error", "duckdb_error_data_message",
    "duckdb_execute_prepared", "duckdb_execute_prepared_streaming", "duckdb_fetch_chunk",
    "duckdb_free", "duckdb_interrupt", "duckdb_nparams", "duckdb_open_ext", "duckdb_prepare",
    "duckdb_prepared_statement_type", "duckdb_prepare_error", "duckdb_result_error",
    "duckdb_schema_from_arrow", "duckdb_set_config", "duckdb_string_t_data",
    "duckdb_string_t_length", "duckdb_to_arrow_schema", "duckdb_validity_row_is_valid",
    "duckdb_vector_get_data", "duckdb_vector_get_validity",
};
static const char *const planted_absent_name = "duckdb_kit285_planted_absent_name";

/* ---- the C-API entry points the probe itself calls, resolved at run time ---- */
#define API_LIST(X) X(open_ext) X(close) X(connect) X(disconnect) X(create_config) X(set_config) \
    X(destroy_config) X(query) X(destroy_result) X(result_error) X(fetch_chunk) X(destroy_data_chunk) \
    X(data_chunk_get_size) X(data_chunk_get_vector) X(vector_get_data) X(vector_get_validity) \
    X(validity_row_is_valid) X(list_vector_get_child) X(create_scalar_function) \
    X(destroy_scalar_function) X(scalar_function_set_name) X(scalar_function_add_parameter) \
    X(scalar_function_set_return_type) X(scalar_function_set_function) \
    X(scalar_function_set_special_handling) X(scalar_function_set_error) X(register_scalar_function) \
    X(create_logical_type) X(create_list_type) X(destroy_logical_type) X(free)
#define DECLARE(name) static __typeof__(&duckdb_##name) p_##name;
API_LIST(DECLARE)
#undef DECLARE

static void append_to(char *buffer, size_t size, const char *format, ...);
static HMODULE engine_module;

static void (*resolve(const char *name))(void) {
    return (void (*)(void))GetProcAddress(engine_module, name);
}

static int resolve_api(char *missing, size_t size) {
    int ok = 1;
    missing[0] = '\0';
#define RESOLVE(name) \
    p_##name = (__typeof__(p_##name))resolve("duckdb_" #name); \
    if (!p_##name) { ok = 0; append_to(missing, size, " duckdb_" #name); }
    API_LIST(RESOLVE)
#undef RESOLVE
    return ok;
}

/* ---- x87 control word: the instruction itself, not _controlfp_s (whose precision mask x64 does not honour) ---- */
#if defined(__x86_64__) || defined(__i386__)
static inline unsigned short fpu_get(void) {
    unsigned short word = 0;
    __asm__ __volatile__("fnstcw %0" : "=m"(word) : : "memory");
    return word;
}
static inline void fpu_set(unsigned short word) {
    __asm__ __volatile__("fldcw %0" : : "m"(word) : "memory");
}
#else
static inline unsigned short fpu_get(void) { return 0; }
static inline void fpu_set(unsigned short word) { (void)word; }
#endif
#define PC_OF(word) (((word) >> 8) & 3)

/* ---- per-thread record of what the callback saw ---- */
#define MAX_SLOTS 64
typedef struct {
    volatile DWORD tid;
    uint64_t calls, rows, elements;
    uint64_t pc_entry[4], pc_inside[4];
} Slot;
static Slot slots[MAX_SLOTS];
static uint64_t order_bad, restore_bad, invalid_input;
static const double FIRST = 9007199254740992.0; /* 2^53 */

static Slot *my_slot(void) {
    DWORD me = GetCurrentThreadId();
    for (int i = 0; i < MAX_SLOTS; i++) {
        DWORD seen = slots[i].tid;
        if (seen == me) return &slots[i];
        if (seen == 0) {
            DWORD expected = 0;
            if (__atomic_compare_exchange_n(&slots[i].tid, &expected, me, 0, __ATOMIC_SEQ_CST, __ATOMIC_SEQ_CST))
                return &slots[i];
            if (slots[i].tid == me) return &slots[i];
        }
    }
    return NULL;
}
#define ADD(field, n) __atomic_fetch_add(&(field), (uint64_t)(n), __ATOMIC_RELAXED)

/* mode 0: unmitigated; 1: precision set to 64 bit and restored; 2: planted fault, forced to 53 bit and restored */
static void run_callback(int mode, duckdb_function_info info, duckdb_data_chunk input, duckdb_vector output) {
    unsigned short entry = fpu_get();
    unsigned short wanted = entry;
    if (mode == 1) wanted = (unsigned short)(entry | 0x300);
    if (mode == 2) wanted = (unsigned short)((entry & ~0x300) | 0x200);
    if (mode != 0) fpu_set(wanted);
    unsigned short inside = fpu_get();

    idx_t rows = p_data_chunk_get_size(input);
    duckdb_vector lists = p_data_chunk_get_vector(input, 0);
    duckdb_list_entry *entries = (duckdb_list_entry *)p_vector_get_data(lists);
    uint64_t *validity = p_vector_get_validity(lists);
    double *values = (double *)p_vector_get_data(p_list_vector_get_child(lists));
    double *result = (double *)p_vector_get_data(output);
    uint64_t elements = 0, first_wrong = 0;
    int invalid = 0;
    for (idx_t row = 0; row < rows; row++) {
        if (validity && !p_validity_row_is_valid(validity, row)) { invalid = 1; break; }
        uint64_t offset = entries[row].offset, length = entries[row].length;
        if (length && values[offset] != FIRST) first_wrong++;
        long double total = 0;
        for (uint64_t i = 0; i < length; i++) total += (long double)values[offset + i];
        result[row] = (double)total;
        elements += length;
    }
    if (invalid) p_scalar_function_set_error(info, "kit285 probe: unexpected NULL list");

    if (mode != 0) fpu_set(entry);
    if (fpu_get() != entry) ADD(restore_bad, 1);
    Slot *slot = my_slot();
    if (slot) {
        ADD(slot->calls, 1);
        ADD(slot->rows, rows);
        ADD(slot->elements, elements);
        ADD(slot->pc_entry[PC_OF(entry)], 1);
        ADD(slot->pc_inside[PC_OF(inside)], 1);
    }
    if (first_wrong) ADD(order_bad, first_wrong);
    if (invalid) ADD(invalid_input, 1);
}
static void callback_unmitigated(duckdb_function_info i, duckdb_data_chunk c, duckdb_vector o) { run_callback(0, i, c, o); }
static void callback_mitigated(duckdb_function_info i, duckdb_data_chunk c, duckdb_vector o) { run_callback(1, i, c, o); }
static void callback_planted53(duckdb_function_info i, duckdb_data_chunk c, duckdb_vector o) { run_callback(2, i, c, o); }

/* ---- output lines ---- */
#define MAX_LINES 48
#define LINE_BYTES 1400
static char lines[MAX_LINES][LINE_BYTES];
static int n_lines;
static void say(const char *format, ...) {
    if (n_lines >= MAX_LINES) return;
    va_list args;
    va_start(args, format);
    vsnprintf(lines[n_lines++], LINE_BYTES, format, args);
    va_end(args);
}
static void append_to(char *buffer, size_t size, const char *format, ...) {
    size_t used = strlen(buffer);
    if (used + 1 >= size) return;
    va_list args;
    va_start(args, format);
    vsnprintf(buffer + used, size - used, format, args);
    va_end(args);
}

static int register_function(duckdb_connection connection, const char *name, duckdb_scalar_function_t callback) {
    duckdb_scalar_function function = p_create_scalar_function();
    duckdb_logical_type quantity = p_create_logical_type(DUCKDB_TYPE_DOUBLE);
    duckdb_logical_type list = p_create_list_type(quantity);
    p_scalar_function_set_name(function, name);
    p_scalar_function_add_parameter(function, list);
    p_scalar_function_set_return_type(function, quantity);
    p_scalar_function_set_special_handling(function);
    p_scalar_function_set_function(function, callback);
    duckdb_state status = p_register_scalar_function(connection, function);
    p_destroy_scalar_function(&function);
    p_destroy_logical_type(&list);
    p_destroy_logical_type(&quantity);
    return status == DuckDBSuccess;
}

static int run_sql(duckdb_connection connection, const char *sql, int64_t *out, int n_out, char *error, size_t size) {
    duckdb_result result;
    error[0] = '\0';
    if (p_query(connection, sql, &result) != DuckDBSuccess) {
        const char *message = p_result_error(&result);
        snprintf(error, size, "%s", message ? message : "query failed");
        p_destroy_result(&result);
        return 0;
    }
    int ok = 1;
    if (out) {
        duckdb_data_chunk chunk = p_fetch_chunk(result);
        if (!chunk || p_data_chunk_get_size(chunk) != 1) {
            snprintf(error, size, "unexpected result shape");
            ok = 0;
        } else {
            for (int c = 0; c < n_out; c++)
                out[c] = ((int64_t *)p_vector_get_data(p_data_chunk_get_vector(chunk, (idx_t)c)))[0];
        }
        if (chunk) p_destroy_data_chunk(&chunk);
    }
    p_destroy_result(&result);
    return ok;
}

#define GROUPS 200000
#define PER_GROUP 10

static void report_mode(const char *label, int mode, DWORD main_tid, const int64_t counts[3]) {
    char line[LINE_BYTES];
    int64_t n = counts[0], n_ok = counts[1], n_53 = counts[2];
    uint64_t calls = 0, rows = 0, elements = 0, distinct = 0, other = 0, main_calls = 0;
    for (int i = 0; i < MAX_SLOTS; i++) {
        if (!slots[i].tid) continue;
        distinct++;
        calls += slots[i].calls; rows += slots[i].rows; elements += slots[i].elements;
        if (slots[i].tid == main_tid) main_calls += slots[i].calls; else other++;
    }
    say("P1 %s: groups %lld, equal to the 64-bit value %lld, equal to the 53-bit value 2^53 %lld, other %lld; "
        "callback calls %llu, rows seen %llu (expected %d), elements seen %llu (expected %d), order violations %llu, "
        "restore failures %llu, invalid input %llu",
        label, (long long)n, (long long)n_ok, (long long)n_53, (long long)(n - n_ok - n_53),
        (unsigned long long)calls, (unsigned long long)rows, GROUPS, (unsigned long long)elements,
        GROUPS * PER_GROUP, (unsigned long long)order_bad, (unsigned long long)restore_bad,
        (unsigned long long)invalid_input);
    say("P1 %s threads: distinct %llu, other than R's main thread %llu, calls on R's main thread %llu "
        "(main thread id %lu)", label, (unsigned long long)distinct, (unsigned long long)other,
        (unsigned long long)main_calls, (unsigned long)main_tid);
    line[0] = '\0';
    append_to(line, sizeof(line), "P1 %s per thread (id: calls, rows; control word precision bits on entry 24/53/64 | inside 24/53/64): ", label);
    for (int i = 0; i < MAX_SLOTS; i++) {
        if (!slots[i].tid) continue;
        append_to(line, sizeof(line), "[%lu%s: %llu, %llu; %llu/%llu/%llu | %llu/%llu/%llu] ", (unsigned long)slots[i].tid,
            slots[i].tid == main_tid ? " main" : "", (unsigned long long)slots[i].calls,
            (unsigned long long)slots[i].rows, (unsigned long long)slots[i].pc_entry[0],
            (unsigned long long)slots[i].pc_entry[2], (unsigned long long)slots[i].pc_entry[3],
            (unsigned long long)slots[i].pc_inside[0], (unsigned long long)slots[i].pc_inside[2],
            (unsigned long long)slots[i].pc_inside[3]);
    }
    say("%s", line);
    uint64_t in24 = 0, in53 = 0, in64 = 0, en24 = 0, en53 = 0, en64 = 0;
    for (int i = 0; i < MAX_SLOTS; i++) {
        in24 += slots[i].pc_inside[0]; in53 += slots[i].pc_inside[2]; in64 += slots[i].pc_inside[3];
        en24 += slots[i].pc_entry[0]; en53 += slots[i].pc_entry[2]; en64 += slots[i].pc_entry[3];
    }
    say("P1 %s control word precision bits over all %llu calls: on entry 24-bit %llu, 53-bit %llu, 64-bit %llu; "
        "inside the callback 24-bit %llu, 53-bit %llu, 64-bit %llu", label, (unsigned long long)calls,
        (unsigned long long)en24, (unsigned long long)en53, (unsigned long long)en64,
        (unsigned long long)in24, (unsigned long long)in53, (unsigned long long)in64);
    int words = mode == 1 ? in64 == calls : mode == 2 ? in53 == calls : 1;
    int valid = words && rows == (uint64_t)GROUPS && elements == (uint64_t)GROUPS * PER_GROUP && n == GROUPS &&
        order_bad == 0 && restore_bad == 0 && invalid_input == 0 && other >= 2;
    const char *reading;
    if (!valid) reading = "INVALID (the instrument did not observe what it must; rerun, not a result)";
    else if (n_ok == n) reading = "all groups equal the 64-bit value";
    else if (n_53 == n) reading = "all groups equal the 53-bit value";
    else reading = "a mixture of 64-bit and 53-bit values across groups";
    say("P1 %s reading: %s", label, reading);
}

/* stage 0: build facts, main thread facts, export names; stage 1: the precision check (a crash there loses only stage 1). */
SEXP kit285_probe(SEXP engine_path, SEXP stage_arg) {
    int stage = Rf_asInteger(stage_arg);
    char missing[1024], error[1024];
    duckdb_config config = NULL;
    duckdb_database database = NULL;
    duckdb_connection connection = NULL;
    char *open_error = NULL;
    int64_t counts[3] = {0, 0, 0};
    int64_t one[1] = {0};
    n_lines = 0;
    if (TYPEOF(engine_path) != STRSXP || XLENGTH(engine_path) != 1) Rf_error("engine path required");
    const char *utf8 = Rf_translateCharUTF8(STRING_ELT(engine_path, 0));
    wchar_t wide[1024];
    if (!MultiByteToWideChar(CP_UTF8, 0, utf8, -1, wide, 1024)) Rf_error("cannot convert the engine path");
    engine_module = LoadLibraryW(wide);
    DWORD main_tid = GetCurrentThreadId();
    unsigned short main_cw = fpu_get();
    say("P1 build: compiler %s, long double %d bytes, LDBL_MANT_DIG %d, engine library loaded %s",
        __VERSION__, (int)sizeof(long double), LDBL_MANT_DIG, engine_module ? "yes" : "NO");
    say("P1 R main thread: id %lu, x87 control word 0x%04x, precision bits %d (0 = 24 bit, 2 = 53 bit, 3 = 64 bit)",
        (unsigned long)main_tid, (unsigned)main_cw, PC_OF(main_cw));
    {
        volatile double data[7] = {9007199254740992.0, 1.0, 1.0, 1.0, 1.0, 1.0, 1.0};
        long double total = 0;
        for (int i = 0; i < 7; i++) total += (long double)data[i];
        double got = (double)total;
        say("P1 R main thread long double loop over 2^53 then six ones: %.0f (64-bit value 9007199254740998, "
            "53-bit value 9007199254740992) -> %s", got,
            got == 9007199254740998.0 ? "64-bit" : got == 9007199254740992.0 ? "53-bit" : "other");
    }
    if (!engine_module) return Rf_mkString("P1 engine library could not be loaded");

    if (stage != 0) goto precision;
    /* exports */
    int found_provider = 0, found_query = 0;
    char miss_provider[1024] = "", miss_query[1024] = "";
    size_t n_provider = sizeof(provider_names) / sizeof(provider_names[0]);
    size_t n_query = sizeof(query_names) / sizeof(query_names[0]);
    for (size_t i = 0; i < n_provider; i++) {
        if (resolve(provider_names[i])) found_provider++;
        else append_to(miss_provider, sizeof(miss_provider), " %s", provider_names[i]);
    }
    for (size_t i = 0; i < n_query; i++) {
        if (resolve(query_names[i])) found_query++;
        else append_to(miss_query, sizeof(miss_query), " %s", query_names[i]);
    }
    say("P1 exports provider names: found %d of %d, missing:%s", found_provider, (int)n_provider,
        miss_provider[0] ? miss_provider : " none");
    say("P1 exports query library names: found %d of %d, missing:%s", found_query, (int)n_query,
        miss_query[0] ? miss_query : " none");
    say("P1 exports planted absent name: reported %s (must be missing)",
        resolve(planted_absent_name) ? "FOUND, the check is invalid" : "missing");

    goto done;

precision:
    if (!resolve_api(missing, sizeof(missing))) {
        say("P1 precision check not run, names the probe itself needs are missing:%s", missing);
        goto done;
    }
    if (p_create_config(&config) != DuckDBSuccess || p_set_config(config, "threads", "8") != DuckDBSuccess ||
        p_set_config(config, "memory_limit", "6GiB") != DuckDBSuccess ||
        p_open_ext(NULL, &database, config, &open_error) != DuckDBSuccess ||
        p_connect(database, &connection) != DuckDBSuccess) {
        say("P1 precision check not run, cannot open a database: %s", open_error ? open_error : "unknown");
        if (open_error) p_free(open_error);
        goto done;
    }
    p_destroy_config(&config);
    if (!run_sql(connection, "SET threads = 8", NULL, 0, error, sizeof(error)) ||
        !run_sql(connection,
            "CREATE TABLE t AS SELECT g::INTEGER AS g, o::INTEGER AS o, "
            "CASE WHEN o = 0 THEN CAST(9007199254740992 AS DOUBLE) "
            "WHEN o <= 2 * (1 + (g % 4)) THEN CAST(1 AS DOUBLE) ELSE CAST(0 AS DOUBLE) END AS v "
            "FROM range(200000) a(g), range(10) b(o) ORDER BY hash(g * 10 + o)", NULL, 0, error, sizeof(error)) ||
        !run_sql(connection, "SELECT CAST(count(*) AS BIGINT) FROM t", one, 1, error, sizeof(error)) ||
        one[0] != (int64_t)GROUPS * PER_GROUP) {
        say("P1 precision check not run, data construction failed: %s (rows %lld)", error[0] ? error : "wrong row count",
            (long long)one[0]);
        goto done;
    }
    {
        static const struct { const char *name; const char *label; duckdb_scalar_function_t callback; int mode; } modes[3] = {
            {"kit285_sum_u", "unmitigated callback", callback_unmitigated, 0},
            {"kit285_sum_m", "mitigated callback (64 bit set inside, restored on return)", callback_mitigated, 1},
            {"kit285_sum_p", "planted fault (53 bit forced inside; must be detected)", callback_planted53, 2},
        };
        for (int m = 0; m < 3; m++) {
            char sql[1024];
            if (!register_function(connection, modes[m].name, modes[m].callback)) {
                say("P1 %s: registration failed", modes[m].label);
                continue;
            }
            memset(slots, 0, sizeof(slots));
            order_bad = restore_bad = invalid_input = 0;
            snprintf(sql, sizeof(sql),
                "SELECT CAST(count(*) AS BIGINT), "
                "CAST(sum(CASE WHEN s = CAST(9007199254740992 AS DOUBLE) + CAST(2 * (1 + (g %% 4)) AS DOUBLE) THEN 1 ELSE 0 END) AS BIGINT), "
                "CAST(sum(CASE WHEN s = CAST(9007199254740992 AS DOUBLE) THEN 1 ELSE 0 END) AS BIGINT) "
                "FROM (SELECT g, %s(list(v ORDER BY o)) AS s FROM t GROUP BY g)", modes[m].name);
            if (!run_sql(connection, sql, counts, 3, error, sizeof(error))) {
                say("P1 %s: query failed: %s", modes[m].label, error);
                continue;
            }
            report_mode(modes[m].label, modes[m].mode, main_tid, counts);
        }
    }
    say("P1 note: precision bits are the x87 control word bits 8-9 read with fnstcw inside the callback; the planted "
        "run's 'inside' columns show the word it set and read back.");
done:
    if (connection) p_disconnect(&connection);
    if (database) p_close(&database);
    SEXP out = Rf_protect(Rf_allocVector(STRSXP, n_lines));
    for (int i = 0; i < n_lines; i++) SET_STRING_ELT(out, i, Rf_mkChar(lines[i]));
    Rf_unprotect(1);
    return out;
}
#endif
