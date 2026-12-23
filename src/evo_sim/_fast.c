/* Wright-Fisher drift, one random number per gene copy.
 *
 * Each replicate owns eight xoshiro128++ random generators ("lanes"). One step
 * gives eight random numbers, one for each of eight copies. A copy inherits the
 * focal allele when its number is below the threshold p * 2^32.
 *
 * run_plain handles the lanes one by one. run_avx2 handles all eight at once
 * with AVX2 intrinsics. Both do the same integer steps, so they give the same counts.
 */
#define PY_SSIZE_T_CLEAN
#include <Python.h>
#include <stdint.h>

#define LANES 8

#if defined(__x86_64__) || defined(_M_X64)
#define HAVE_X86 1
#include <immintrin.h>
#ifdef _MSC_VER
#include <intrin.h>
#define TARGET_AVX2
#else
#define TARGET_AVX2 __attribute__((target("avx2")))
#endif
#endif

/* Stop GCC from turning the plain version into SIMD code, so the benchmark is fair. */
#if defined(__GNUC__) && !defined(__clang__)
#define PLAIN __attribute__((optimize("no-tree-vectorize")))
#else
#define PLAIN
#endif

static uint32_t rotl(uint32_t x, int k) { return (x << k) | (x >> (32 - k)); }

/* Count how many of the copies inherit the focal allele. */
PLAIN static int64_t draw_plain(uint32_t *s, int64_t copies, uint32_t threshold)
{
    int64_t total = 0;
    for (int64_t done = 0; done < copies; done += LANES) {
        for (int lane = 0; lane < LANES; lane++) {
            uint32_t *a = s + lane, *b = a + LANES, *c = b + LANES, *d = c + LANES;
            uint32_t value = rotl(*a + *d, 7) + *a;
            uint32_t t = *b << 9;
            *c ^= *a;
            *d ^= *b;
            *b ^= *c;
            *a ^= *d;
            *c ^= t;
            *d = rotl(*d, 11);
            if (done + lane < copies && value < threshold)
                total++;
        }
    }
    return total;
}

#ifdef HAVE_X86
#define ROTL8(x, k) _mm256_or_si256(_mm256_slli_epi32(x, k), _mm256_srli_epi32(x, 32 - (k)))

TARGET_AVX2 static int64_t draw_avx2(uint32_t *s, int64_t copies, uint32_t threshold)
{
    __m256i a = _mm256_loadu_si256((__m256i *)s);
    __m256i b = _mm256_loadu_si256((__m256i *)(s + 8));
    __m256i c = _mm256_loadu_si256((__m256i *)(s + 16));
    __m256i d = _mm256_loadu_si256((__m256i *)(s + 24));
    /* AVX2 only compares signed numbers, so flip the top bit of both sides. */
    const __m256i flip = _mm256_set1_epi32((int)0x80000000u);
    const __m256i limit = _mm256_xor_si256(_mm256_set1_epi32((int)threshold), flip);
    const __m256i lane = _mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7);
    __m256i hits = _mm256_setzero_si256();

    for (int64_t done = 0; done < copies; done += LANES) {
        __m256i value = _mm256_add_epi32(ROTL8(_mm256_add_epi32(a, d), 7), a);
        __m256i t = _mm256_slli_epi32(b, 9);
        c = _mm256_xor_si256(c, a);
        d = _mm256_xor_si256(d, b);
        b = _mm256_xor_si256(b, c);
        a = _mm256_xor_si256(a, d);
        c = _mm256_xor_si256(c, t);
        d = ROTL8(d, 11);
        /* A true comparison is -1 in that lane, so subtracting it adds one. */
        __m256i below = _mm256_cmpgt_epi32(limit, _mm256_xor_si256(value, flip));
        if (copies - done < LANES) /* The last group may use only some lanes. */
            below = _mm256_and_si256(below, _mm256_cmpgt_epi32(_mm256_set1_epi32((int)(copies - done)), lane));
        hits = _mm256_sub_epi32(hits, below);
    }

    _mm256_storeu_si256((__m256i *)s, a);
    _mm256_storeu_si256((__m256i *)(s + 8), b);
    _mm256_storeu_si256((__m256i *)(s + 16), c);
    _mm256_storeu_si256((__m256i *)(s + 24), d);
    uint32_t parts[LANES];
    int64_t total = 0;
    _mm256_storeu_si256((__m256i *)parts, hits);
    for (int i = 0; i < LANES; i++)
        total += parts[i];
    return total;
}
#endif

/* Ask the processor (and operating system) whether AVX2 can be used. */
static int avx2_available(void)
{
#if !defined(HAVE_X86)
    return 0;
#elif defined(_MSC_VER)
    int info[4];
    __cpuid(info, 0);
    if (info[0] < 7)
        return 0;
    __cpuid(info, 1);
    if (!(info[2] & (1 << 27)) || (_xgetbv(0) & 6) != 6)
        return 0;
    __cpuidex(info, 7, 0);
    return (info[1] >> 5) & 1;
#else
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") != 0;
#endif
}

static PyObject *has_avx2(PyObject *self, PyObject *unused)
{
    return PyBool_FromLong(avx2_available());
}

/* run(counts, state, replicates, generations, copies, use_avx2) fills counts in place. */
static PyObject *run(PyObject *self, PyObject *args)
{
    Py_buffer counts, state;
    Py_ssize_t replicates, generations;
    long long copies;
    int use_avx2;
    if (!PyArg_ParseTuple(args, "w*w*nnLp", &counts, &state, &replicates, &generations, &copies, &use_avx2))
        return NULL;
    if (replicates < 1 || generations < 0 || copies < 1 || copies > INT32_MAX
        || counts.len / (Py_ssize_t)sizeof(int64_t) / replicates != generations + 1
        || state.len / (Py_ssize_t)sizeof(uint32_t) / replicates != 4 * LANES
        || (use_avx2 && !avx2_available())) {
        PyBuffer_Release(&counts);
        PyBuffer_Release(&state);
        PyErr_SetString(PyExc_ValueError, "Invalid drift arrays or AVX2 is unavailable.");
        return NULL;
    }

    Py_BEGIN_ALLOW_THREADS
    for (Py_ssize_t r = 0; r < replicates; r++) {
        int64_t *track = (int64_t *)counts.buf + r * (generations + 1);
        uint32_t *s = (uint32_t *)state.buf + r * 4 * LANES;
        for (Py_ssize_t g = 1; g <= generations; g++) {
            int64_t now = track[g - 1];
            if (now == 0 || now == copies) { /* Lost or fixed: nothing can change. */
                track[g] = now;
                continue;
            }
            uint32_t threshold = (uint32_t)(((uint64_t)now << 32) / (uint64_t)copies);
#ifdef HAVE_X86
            if (use_avx2) {
                track[g] = draw_avx2(s, copies, threshold);
                continue;
            }
#endif
            track[g] = draw_plain(s, copies, threshold);
        }
    }
    Py_END_ALLOW_THREADS

    PyBuffer_Release(&counts);
    PyBuffer_Release(&state);
    Py_RETURN_NONE;
}

static PyMethodDef methods[] = {
    {"run", run, METH_VARARGS, "Fill an array of drift counts."},
    {"has_avx2", has_avx2, METH_NOARGS, "Whether this computer supports AVX2."},
    {NULL, NULL, 0, NULL},
};

static struct PyModuleDef module = {PyModuleDef_HEAD_INIT, "_fast", NULL, -1, methods};

PyMODINIT_FUNC PyInit__fast(void) { return PyModule_Create(&module); }
