/*
	Copyright (C) 2027 Bryan Little

	This file is part of RSSieve.

	RSSieve is free software: you can redistribute it and/or modify
	it under the terms of the GNU General Public License as published by
	the Free Software Foundation, either version 3 of the License, or
	(at your option) any later version.

	RSSieve is distributed in the hope that it will be useful,
	but WITHOUT ANY WARRANTY; without even the implied warranty of
	MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
	GNU General Public License for more details.

	You should have received a copy of the GNU General Public License
	along with RSSieve.  If not, see <https://www.gnu.org/licenses/>.
*/

//
// ABCD input file reader, building one large uint32_t bitmap array of the terms.
//
// Parsing rules:
//  - Ignore blank lines and comment lines (# as first non-whitespace char)
//  - If the first non-whitespace char is a digit => delta line (must be after a header):
//        running_n += delta; record running_n
//    The line must be one decimal number below 2^32 and optional whitespace: no sign, no other text.
//  - Else must be an ABCD header:
//        ABCD k*b^$a(+/-1) [n] // Sieved to p
//    (" // Sieved to p" optional: after "]" only whitespace, or a "//" comment to the end of the line)
//    k, b and n are decimal numbers below 2^32 with no sign (range checks follow the parse)
//  - C must be +1 or -1
//  - B must be the same for all sequences
//  - Limits: 1 <= k < 2^31, 2 <= b < 2^31 (b not a perfect power, checked in setupSearch),
//    1 <= n < 2^31, at most MAX_SEQUENCES sequences, each k with each c at most once.
//    The kernels need b < 2^31: from 2^31 they report false factors.
//  - Any other non-empty/non-comment line is a hard error
//
// Bitmap layout:
//  - sd.bitmap is one large uint32_t array.
//  - Every sequence has the same logical N range: st.nmin..st.nmax.
//  - st.nmin is the smallest N read from all sequences, reduced by 1 if odd.
//  - Sequence i starts at: i * sd.bitmap_words_per_sequence.
//  - Bit for N is: (N - st.nmin).
//  - Only N values read from the file are set. All other positions stay zero.
//

#include <cstdio>
#include <cstdlib>
#include <cstdint>
#include <cstring>
#include <cctype>
#include <inttypes.h>

#include "boinc_api.h"
#include "ocl.h"
#include "cl_sieve.h"

// -----------------------------------------------------------------------------
// One-large-array uint32_t bitmap helpers + factor usage helpers
// -----------------------------------------------------------------------------

static uint32_t* init_bitmap_words_zero(size_t nwords) {
    if (nwords == 0) return nullptr;

    if (nwords > ((size_t)-1) / sizeof(uint32_t)) {
        std::fprintf(stderr, "Error: input too large (bitmap size)\n");
        std::printf("Error: input too large (bitmap size)\n");
        std::exit(EXIT_FAILURE);
    }

    uint32_t *bm = (uint32_t*)std::calloc(nwords, sizeof(uint32_t));
    if (!bm) { std::fprintf(stderr, "Error: out of memory (bitmap)\n"); std::printf("Error: out of memory (bitmap)\n"); std::exit(EXIT_FAILURE); }
    return bm;
}

static inline size_t bitmap_seq_base_word(const searchData &sd, uint32_t seqno) {
    return (size_t)seqno * sd.bitmap_words_per_sequence;
}

static inline void set_can_use(searchData &sd, const workStatus &st, uint32_t seqno, uint32_t n) {
    if (!sd.bitmap) return;
    if (n < st.nmin || n > st.nmax) return;

    const size_t bit_offset = (size_t)((uint64_t)n - (uint64_t)st.nmin);
    const size_t word_index = bitmap_seq_base_word(sd, seqno) + (bit_offset >> 5);
    const uint32_t mask = UINT32_C(1) << (bit_offset & 31u);

    sd.bitmap[word_index] |= mask;
}

static inline void clear_can_use(searchData &sd, const workStatus &st, uint32_t seqno, uint32_t n) {
    if (!sd.bitmap) return;
    if (n < st.nmin || n > st.nmax) return;

    const size_t bit_offset = (size_t)((uint64_t)n - (uint64_t)st.nmin);
    const size_t word_index = bitmap_seq_base_word(sd, seqno) + (bit_offset >> 5);
    const uint32_t mask = UINT32_C(1) << (bit_offset & 31u);

    sd.bitmap[word_index] &= ~mask;
}

static inline int can_use_N(const searchData &sd, const workStatus &st, uint32_t seqno, uint32_t n) {
    if (!sd.bitmap) return 0;
    if (n < st.nmin || n > st.nmax) return 0;

    const size_t bit_offset = (size_t)((uint64_t)n - (uint64_t)st.nmin);
    const size_t word_index = bitmap_seq_base_word(sd, seqno) + (bit_offset >> 5);
    const uint32_t mask = UINT32_C(1) << (bit_offset & 31u);

    return (sd.bitmap[word_index] & mask) != 0;
}

static int find_sequence(const workStatus &st, uint32_t K, char sign) {
    if (K < 1 || K > (uint32_t)INT32_MAX) return -1;    // no sequence has it (and -(int)K would overflow)
    const int signed_k = (sign == '+') ? (int)K : -(int)K;

    for (int i = 0; i < st.kcount; i++) {
        if (st.klist[i] == signed_k) return i;
    }
    return -1;
}

int factor_can_be_used(const searchData &sd, const workStatus &st, uint32_t K, char sign, uint32_t n) {
    int idx = find_sequence(st, K, sign);
    if (idx < 0) return 0;
    return can_use_N(sd, st, (uint32_t)idx, n);
}

void mark_factor_used(searchData &sd, const workStatus &st, uint32_t K, char sign, uint32_t n) {
    int idx = find_sequence(st, K, sign);
    if (idx >= 0) clear_can_use(sd, st, (uint32_t)idx, n);
}

// Frees the candidate bitmap.
void free_sequences(searchData &sd, workStatus &st)
{
    if (sd.bitmap) {
        std::free(sd.bitmap);
        sd.bitmap = nullptr;
    }

    sd.bitmap_bits_per_sequence = 0;
    sd.bitmap_words_per_sequence = 0;
    sd.bitmap_total_words = 0;

    st.kcount = 0;
}

// -----------------------------------------------------------------------------
// error reporting
// -----------------------------------------------------------------------------

static void line_error(const char *file_name,
                       uint64_t line_no,
                       const char *msg,
                       const char *line,
                       int current_seq /* -1 if none */)
{
    if (current_seq >= 0) {
        std::fprintf(stderr, "Error: %s, line %" PRIu64 " (sequence %d): %s\n",
                     file_name ? file_name : "<input>", line_no, current_seq, msg);
        std::printf("Error: %s, line %" PRIu64 " (sequence %d): %s\n",
                    file_name ? file_name : "<input>", line_no, current_seq, msg);
    } else {
        std::fprintf(stderr, "Error: %s, line %" PRIu64 ": %s\n",
                     file_name ? file_name : "<input>", line_no, msg);
        std::printf("Error: %s, line %" PRIu64 ": %s\n",
                    file_name ? file_name : "<input>", line_no, msg);
    }

    if (line && *line) {
        size_t len = std::strlen(line);
        const char *nl = (len == 0 || (line[len - 1] != '\n' && line[len - 1] != '\r')) ? "\n" : "";
        std::fprintf(stderr, "  >> %s%s", line, nl);
        std::printf("  >> %s%s", line, nl);
    }
    std::exit(EXIT_FAILURE);
}

static void file_error_open(const char *file_name) {
    std::printf("Error: cannot open input file %s\n", file_name ? file_name : "<null>");
    std::fprintf(stderr, "Error: cannot open input file %s\n", file_name ? file_name : "<null>");
    std::exit(EXIT_FAILURE);
}

// -----------------------------------------------------------------------------
// Minimal dynamic list for per-sequence N values
// -----------------------------------------------------------------------------

typedef struct {
    uint32_t *v;
    size_t    n;
    size_t    cap;
} NVec;

static void nvec_push(NVec *a, uint32_t x) {
    if (a->n == a->cap) {
        size_t newcap = (a->cap ? a->cap * 2 : 256);

        if (newcap > ((size_t)-1) / sizeof(uint32_t)) {
            std::fprintf(stderr, "Error: input too large (n list)\n");
            std::printf("Error: input too large (n list)\n");
            std::exit(EXIT_FAILURE);
        }

        uint32_t *nv = (uint32_t*)std::realloc(a->v, newcap * sizeof(uint32_t));
        if (!nv) { std::fprintf(stderr, "Error: out of memory (n list)\n"); std::printf("Error: out of memory (n list)\n"); std::exit(EXIT_FAILURE); }
        a->v = nv;
        a->cap = newcap;
    }
    a->v[a->n++] = x;
}

// -----------------------------------------------------------------------------
// ABCD header parse
// -----------------------------------------------------------------------------

static const char *skip_ws(const char *s) {
    while (*s && std::isspace((unsigned char)*s)) s++;
    return s;
}

// Strict decimal number below 2^32: one or more digits, no sign, no leading whitespace (the caller
// skips it).  Advances *ps past the digits.  Returns 0 if there is no digit or the value is too large.
static int parse_u32(const char **ps, uint32_t *out) {
    const char *s = *ps;
    if (!std::isdigit((unsigned char)*s)) return 0;
    uint64_t v = 0;
    while (std::isdigit((unsigned char)*s)) {
        v = v * 10u + (uint64_t)(*s - '0');
        if (v > UINT32_MAX) return 0;
        s++;
    }
    *out = (uint32_t)v;
    *ps = s;
    return 1;
}

static int match(const char **ps, const char *lit) {
    const size_t len = std::strlen(lit);
    if (std::strncmp(*ps, lit, len) != 0) return 0;
    *ps += len;
    return 1;
}

// ABCD k*b^$a+c [n] with c = +d or -d (d digits, the caller checks |c| == 1), then only whitespace
// or a "//" comment (" // Sieved to p", "// Sieved to p with srsieve", ...).  Whitespace is allowed
// after ABCD and around [n], nowhere else.
static int parse_abcd_header_sr5(
    const char *line,
    uint32_t *k_out,
    uint32_t *b_out,
    int32_t  *c_out,
    uint32_t *n_out
) {
    const char *s = skip_ws(line);
    uint32_t k = 0, b = 0, n = 0, cabs = 0;
    if (!match(&s, "ABCD")) return 0;
    s = skip_ws(s);
    if (!parse_u32(&s, &k) || !match(&s, "*") || !parse_u32(&s, &b) || !match(&s, "^$a")) return 0;
    const char sign = *s;
    if (sign != '+' && sign != '-') return 0;
    s++;
    if (!parse_u32(&s, &cabs)) return 0;
    if (cabs > 2) cabs = 2;			// any |c| > 1 fails the caller's standard form check
    s = skip_ws(s);
    if (!match(&s, "[")) return 0;
    s = skip_ws(s);
    if (!parse_u32(&s, &n)) return 0;
    s = skip_ws(s);
    if (!match(&s, "]")) return 0;
    s = skip_ws(s);
    if (*s != '\0' && !match(&s, "//")) return 0;
    *k_out = k; *b_out = b; *c_out = (sign == '+') ? (int32_t)cabs : -(int32_t)cabs; *n_out = n;
    return 1;
}

// -----------------------------------------------------------------------------
// Safe add for uint32_t with overflow detection
// -----------------------------------------------------------------------------

static inline uint32_t add_u32_checked(uint32_t a, uint32_t b,
                                      const char *file_name, uint64_t line_no,
                                      const char *line, int current_seq,
                                      const char *what)
{
    uint32_t r = a + b;
    if (r < a) {
        char buf[256];
        std::snprintf(buf, sizeof(buf), "overflow while %s (uint32_t wrap)", what);
        line_error(file_name, line_no, buf, line, current_seq);
    }
    return r;
}

// -----------------------------------------------------------------------------
// Whole-file read
// -----------------------------------------------------------------------------

// Read the whole (text mode) file into memory, NUL-terminated.  Read in large chunks into a buffer
// that doubles as needed, so no fseek/ftell size query is needed (ftell is 32-bit on some Windows C
// libraries).  Text mode translates CRLF line ends.
static char *read_whole_file(FILE *fp, const char *file_name, size_t *out_size) {
    size_t cap = (size_t)1 << 24, size = 0;
    char *data = (char *)std::malloc(cap + 1);
    if (!data) { std::fprintf(stderr, "Error: out of memory (input file)\n"); std::printf("Error: out of memory (input file)\n"); std::exit(EXIT_FAILURE); }
    while (true) {
        if (size == cap) {
            if (cap > ((size_t)-1) / 4) { std::fprintf(stderr, "Error: %s: input file too large\n", file_name); std::printf("Error: %s: input file too large\n", file_name); std::exit(EXIT_FAILURE); }
            cap *= 2;
            char *nd = (char *)std::realloc(data, cap + 1);
            if (!nd) { std::fprintf(stderr, "Error: out of memory (input file)\n"); std::printf("Error: out of memory (input file)\n"); std::exit(EXIT_FAILURE); }
            data = nd;
        }
        const size_t got = std::fread(data + size, 1, cap - size, fp);
        size += got;
        if (got == 0) break;
    }
    if (std::ferror(fp)) {
        std::fclose(fp);
        std::fprintf(stderr, "Error: %s: read error\n", file_name);
        std::printf("Error: %s: read error\n", file_name);
        std::exit(EXIT_FAILURE);
    }
    std::fclose(fp);
    // The line parsers work on NUL-terminated strings, so text after a NUL byte would be ignored:
    // a file with one is invalid input.
    const char *nul = (const char *)std::memchr(data, '\0', size);
    if (nul) {
        uint64_t line_no = 1;
        for (const char *c = data; c < nul; ++c) if (*c == '\n') ++line_no;
        std::fprintf(stderr, "Error: %s, line %" PRIu64 ": NUL character in the input file\n", file_name, line_no);
        std::printf("Error: %s, line %" PRIu64 ": NUL character in the input file\n", file_name, line_no);
        std::exit(EXIT_FAILURE);
    }
    data[size] = '\0';
    *out_size = size;
    return data;
}

// -----------------------------------------------------------------------------
// Main reader
// -----------------------------------------------------------------------------

void read_input(workStatus &st, searchData &sd)
{
    if (!sd.input_file || !sd.input_file[0]) {
        std::fprintf(stderr, "Error: no input file (use -i, or -h for help)\n");
        std::printf("Error: no input file (use -i, or -h for help)\n");
        std::exit(EXIT_FAILURE);
    }

    // If the caller reuses searchData, release the previous bitmap first.
    // This assumes searchData is zero-initialized before first use.
    if (sd.bitmap) {
        std::free(sd.bitmap);
        sd.bitmap = nullptr;
    }
    sd.bitmap_bits_per_sequence = 0;
    sd.bitmap_words_per_sequence = 0;
    sd.bitmap_total_words = 0;
    st.kcount = 0;

    FILE *fp = my_fopen(sd.input_file, "r");

    if (!fp) file_error_open(sd.input_file);
    size_t data_size = 0;
    char *data = read_whole_file(fp, sd.input_file, &data_size);	// closes fp
    const char *data_end = data + data_size;

    NVec nlists[MAX_SEQUENCES];
    std::memset(nlists, 0, sizeof(nlists));

    uint32_t firstN[MAX_SEQUENCES];
    uint32_t lastN[MAX_SEQUENCES];
    std::memset(firstN, 0, sizeof(firstN));
    std::memset(lastN,  0, sizeof(lastN));

    uint64_t line_no = 0;
    char *next = data;		// start of the next line in data

    int current_seq = -1;      // no active sequence until first ABCD header
    uint32_t running_n = 0;    // current n for delta accumulation

    uint32_t global_B = 0;     // base of the first header, 0 = no header yet (a valid base is >= 2)
    uint32_t NMIN = UINT32_MAX;
    uint32_t NMAX = 0;

    // One line at a time from memory: the '\n' becomes the line's terminating NUL (a last line
    // without one ends at the buffer's NUL).  Any line length is fine.
    while (next < data_end) {
        char *line = next;
        char *nl = (char *)std::memchr(next, '\n', (size_t)(data_end - next));
        if (nl) { *nl = '\0'; next = nl + 1; }
        else next = (char *)data_end;
        line_no++;

        // Find first non-whitespace char (for blank/comment detection)
        const char *s = line;
        while (*s && std::isspace((unsigned char)*s)) s++;

        if (*s == '\0' || *s == '#')
            continue;

        // Delta line?  A line starting with a digit must be exactly one number.
        if (std::isdigit((unsigned char)*s)) {
            uint32_t delta = 0;
            const char *d = s;
            if (!parse_u32(&d, &delta)) {
                line_error(sd.input_file, line_no, "delta too large (must be below 2^32)", line, current_seq);
            }
            if (*skip_ws(d) != '\0') {
                line_error(sd.input_file, line_no, "invalid delta line (one number and nothing else)", line, current_seq);
            }
            if (current_seq < 0) {
                line_error(sd.input_file, line_no, "delta line before first ABCD header", line, current_seq);
            }

            running_n = add_u32_checked(running_n, delta,
                                        sd.input_file, line_no, line, current_seq,
                                        "accumulating n += delta");

            // A zero delta repeats the previous n (deltas are unsigned and each k, c has one header,
            // so a repeated n of a sequence can only come from it): it is not stored again.
            if (delta != 0) {
                lastN[current_seq] = running_n;
                nvec_push(&nlists[current_seq], running_n);
            }
            continue;
        }

        // Must be ABCD header
        uint32_t hk = 0, hb = 0, hn = 0;
        int32_t  hc = 0;

        if (!parse_abcd_header_sr5(line, &hk, &hb, &hc, &hn)) {
            line_error(sd.input_file, line_no, "invalid or unrecognised line", line, current_seq);
        }

        // Basic sanity: K>0, N0>0
        if (hk == 0) {
            line_error(sd.input_file, line_no, "invalid K (must be > 0)", line, current_seq);
        }
        // k is stored as a signed int (the sign gives c) in klist and in the factor records
        if (hk > (uint32_t)INT32_MAX) {
            line_error(sd.input_file, line_no, "K too large (must be < 2^31)", line, current_seq);
        }
        if (hn == 0) {
            line_error(sd.input_file, line_no, "invalid N0 (must be > 0)", line, current_seq);
        }

        // Enforce B constant and valid
        if (hb < 2) {
            line_error(sd.input_file, line_no, "invalid base in ABCD header (B must be >= 2)", line, current_seq);
        }
        // the kernels need b < 2^31, like k and n (from 2^31 they report false factors)
        if (hb > (uint32_t)INT32_MAX) {
            line_error(sd.input_file, line_no, "base too large (B must be < 2^31)", line, current_seq);
        }
        if (global_B == 0) global_B = hb;
        else if (global_B != hb) {
            line_error(sd.input_file, line_no, "mismatched base (B must match all sequences)", line, current_seq);
        }

        // Standard form: c == +/-1
        if (hc != 1 && hc != -1) {
            line_error(sd.input_file, line_no, "not standard form k*b^n+/-1 (c must be +1 or -1)", line, current_seq);
        }

        if (st.kcount >= MAX_SEQUENCES) {
            char buf[256];
            std::snprintf(buf, sizeof(buf), "too many sequences (MAX_SEQUENCES=%d)", MAX_SEQUENCES);
            line_error(sd.input_file, line_no, buf, line, current_seq);
        }

        // k is unique per sign: factor records, clearfactors and mark_factor_used identify a
        // sequence by its signed k alone, so a second copy's terms would never be cleared.
        const int signed_k = (hc > 0) ? (int)hk : -(int)hk;
        for (int i = 0; i < st.kcount; i++) {
            if (st.klist[i] == signed_k) {
                char buf[256];
                std::snprintf(buf, sizeof(buf), "duplicate sequence %u*%u^n%+d (already sequence %d)",
                              hk, hb, (int)hc, i);
                line_error(sd.input_file, line_no, buf, line, current_seq);
            }
        }

        // A new sequence starts here.
        current_seq = (int)st.kcount++;

        st.klist[current_seq] = signed_k;
        firstN[current_seq] = hn;
        lastN[current_seq] = hn;

        // Reset running_n and record N0
        running_n = hn;
        nvec_push(&nlists[current_seq], running_n);
    }

    std::free(data);

    if (st.kcount == 0 || global_B == 0) {
        std::fprintf(stderr, "Error: %s: no sequences found\n", sd.input_file);
        std::printf("Error: %s: no sequences found\n", sd.input_file);
        std::exit(EXIT_FAILURE);
    }

    // First pass: compute global NMIN/NMAX from all sequences.
    for (int i = 0; i < st.kcount; i++) {
        NVec *nv = &nlists[i];

        if (nv->n == 0) {
            std::fprintf(stderr, "Error: %s: internal error, sequence %d has no n values\n", sd.input_file, i);
            std::printf("Error: %s: internal error, sequence %d has no n values\n", sd.input_file, i);
            std::exit(EXIT_FAILURE);
        }

        if (lastN[i] < firstN[i]) {
            std::fprintf(stderr, "Error: %s: internal error, last n < first n in sequence %d\n", sd.input_file, i);
            std::printf("Error: %s: internal error, last n < first n in sequence %d\n", sd.input_file, i);
            std::exit(EXIT_FAILURE);
        }

        if (firstN[i] < NMIN) NMIN = firstN[i];
        if (lastN[i]  > NMAX) NMAX = lastN[i];
    }

    // n is a signed int in the factor records, and the kernels keep n offsets below 2^31
    if (NMAX > (uint32_t)INT32_MAX) {
        std::fprintf(stderr, "Error: %s: n too large (must be below 2^31)\n", sd.input_file);
        std::printf("Error: %s: n too large (must be below 2^31)\n", sd.input_file);
        std::exit(EXIT_FAILURE);
    }

    const uint32_t firstN_min = NMIN;	// smallest n in the file, before rounding

    // Bitmap NMIN must be even.  This may create one extra zero bit before the
    // smallest file N value, which is exactly what we want.
    if (NMIN & 1u) NMIN--;

    st.base = global_B;
    st.nmin = NMIN;
    st.nmax = NMAX;

    const uint64_t nbits64 = (uint64_t)st.nmax - (uint64_t)st.nmin + 1u;
    if (nbits64 == 0 || nbits64 > (uint64_t)((size_t)-1)) {
        std::fprintf(stderr, "Error: %s: n range too large\n", sd.input_file);
        std::printf("Error: %s: n range too large\n", sd.input_file);
        std::exit(EXIT_FAILURE);
    }

    sd.bitmap_bits_per_sequence = (size_t)nbits64;
    sd.bitmap_words_per_sequence = (sd.bitmap_bits_per_sequence + 31u) >> 5;

    if (sd.bitmap_words_per_sequence != 0 &&
        (size_t)st.kcount > ((size_t)-1) / sd.bitmap_words_per_sequence) {
        std::fprintf(stderr, "Error: %s: input too large (bitmap size)\n", sd.input_file);
        std::printf("Error: %s: input too large (bitmap size)\n", sd.input_file);
        std::exit(EXIT_FAILURE);
    }

    sd.bitmap_total_words = (size_t)st.kcount * sd.bitmap_words_per_sequence;
    sd.bitmap = init_bitmap_words_zero(sd.bitmap_total_words);

    // Second pass: set only actual N values read from the file.  Everything not
    // read, including positions below/above each sequence's own range, remains 0.
    // terms read: the n values stored (a repeated n is not stored, see the zero delta above)
    sd.terms = 0;
    for (int i = 0; i < st.kcount; i++) {
        NVec *nv = &nlists[i];

        for (size_t j = 0; j < nv->n; j++) {
            uint32_t nn = nv->v[j];
            if (nn < firstN[i] || nn > lastN[i]) {
                std::fprintf(stderr, "Error: %s: internal error, n out of range while building the bitmap (sequence %d)\n",
                             sd.input_file, i);
                std::printf("Error: %s: internal error, n out of range while building the bitmap (sequence %d)\n",
                            sd.input_file, i);
                std::exit(EXIT_FAILURE);
            }
            set_can_use(sd, st, (uint32_t)i, nn);
        }
        sd.terms += nv->n;

        std::free(nv->v);
        nv->v = nullptr;
        nv->n = nv->cap = 0;
    }

    sd.file_nmin = firstN_min;

    // the terms, sequences and base are printed with the search parameters (setupSearch)

//    std::printf("NMIN = %" PRIu32 "\n", st.nmin);
//    std::printf("NMAX = %" PRIu32 "\n", st.nmax);
//    std::printf("Bitmap bits/seq = %zu\n", sd.bitmap_bits_per_sequence);
//    std::printf("Bitmap words/seq = %zu\n", sd.bitmap_words_per_sequence);
//    std::printf("Bitmap total words = %zu\n", sd.bitmap_total_words);
//
//    std::printf("klist array: ");
//    for (int i = 0; i < st.kcount; i++) std::printf("%d ", st.klist[i]);
//    std::printf("\n");
}
