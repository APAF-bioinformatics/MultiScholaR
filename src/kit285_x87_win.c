/* KIT-285 step 5, TEST ONLY, Windows only: read, and optionally set, the x87 control word of the CALLING thread (R's main
 * thread), so the lifecycle check can force that thread to 53 bits, run the provider's callbacks (DuckDB's calling thread
 * executes some of them), and read the word back afterwards. LGPL-3.0-or-later. Whole file under _WIN32; not compiled elsewhere. */
#ifdef _WIN32
#define R_NO_REMAP
#include <R.h>
#include <Rinternals.h>

/* kit285_x87(NA) returns the control word; kit285_x87(w) sets it and returns the previous word. */
SEXP kit285_x87(SEXP value) {
    unsigned short before = 0;
    __asm__ __volatile__("fnstcw %0" : "=m"(before) : : "memory");
    int wanted = Rf_asInteger(value);
    if (wanted != NA_INTEGER) {
        unsigned short word = (unsigned short)wanted;
        __asm__ __volatile__("fldcw %0" : : "m"(word) : "memory");
    }
    return Rf_ScalarInteger((int)before);
}
#endif
