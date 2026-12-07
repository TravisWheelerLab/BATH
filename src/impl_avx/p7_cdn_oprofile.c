/* p7_cdn_oprofile.c — runtime dispatch for P7_CDN_OPROFILE management.
 *
 * Contains:
 *   1. Self-patching dispatcher function pointer definitions (extern in impl_avx.h).
 *   2. ISA-independent functions (IsLocal).
 *
 * ISA-specific implementations live in:
 *   p7_cdn_oprofile_sse.c — SSE (128-bit) versions, suffix _sse
 *   p7_cdn_oprofile_avx.c — AVX-256 versions, suffix _avx
 *
 * Each pointer is initialized to a static dispatcher.  On the first call,
 * the dispatcher detects the ISA, patches the pointer, and calls the
 * implementation.  All subsequent calls skip dispatch entirely.
 */
#include "p7_config.h"

#include "easel.h"
#include "esl_cpu.h"

#include "bath.h"
#include "impl_avx.h"


/*****************************************************************
 * 1. Self-patching dispatcher function pointer definitions.
 *
 * Forward declarations, then global pointer = dispatcher,
 * then dispatcher body.  All are declared extern in impl_avx.h.
 *****************************************************************/

static P7_CDN_OPROFILE *p7_cdn_oprofile_Create_Dispatcher         (int M, const ESL_ALPHABET *abc, int codon_lengths);
static void            p7_cdn_oprofile_Destroy_Dispatcher        (P7_CDN_OPROFILE *om_cdn);
static P7_CDN_OPROFILE *p7_cdn_oprofile_Clone_Dispatcher          (const P7_CDN_OPROFILE *om_cdn);
static int             p7_cdn_oprofile_Convert_Dispatcher        (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn);
static int             p7_cdn_oprofile_Convert_Log_Dispatcher    (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn);
static int             p7_cdn_oprofile_SubConvert_Log_Dispatcher (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn, int k_start, int k_end);
static int             p7_cdn_oprofile_ReconfigLength_Dispatcher (P7_CDN_OPROFILE *om_cdn, int L);
static int             p7_cdn_oprofile_ReconfigLength_Log_Dispatcher(P7_CDN_OPROFILE *om_cdn, int L);
static int             p7_cdn_oprofile_ReconfigMultihit_Dispatcher(P7_CDN_OPROFILE *om_cdn, int L);
static int             p7_cdn_oprofile_ReconfigUnihit_Dispatcher  (P7_CDN_OPROFILE *om_cdn, int L);
static int             p7_cdn_oprofile_Logify_Dispatcher          (P7_CDN_OPROFILE *om_cdn);

P7_CDN_OPROFILE *(*p7_cdn_oprofile_Create)         (int M, const ESL_ALPHABET *abc, int codon_lengths)                             = p7_cdn_oprofile_Create_Dispatcher;
void            (*p7_cdn_oprofile_Destroy)        (P7_CDN_OPROFILE *om_cdn)                                                         = p7_cdn_oprofile_Destroy_Dispatcher;
P7_CDN_OPROFILE *(*p7_cdn_oprofile_Clone)          (const P7_CDN_OPROFILE *om_cdn)                                                   = p7_cdn_oprofile_Clone_Dispatcher;
int             (*p7_cdn_oprofile_Convert)        (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn)                             = p7_cdn_oprofile_Convert_Dispatcher;
int             (*p7_cdn_oprofile_Convert_Log)    (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn)                             = p7_cdn_oprofile_Convert_Log_Dispatcher;
int             (*p7_cdn_oprofile_SubConvert_Log) (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn, int k_start, int k_end)     = p7_cdn_oprofile_SubConvert_Log_Dispatcher;
int             (*p7_cdn_oprofile_ReconfigLength) (P7_CDN_OPROFILE *om_cdn, int L)                                                  = p7_cdn_oprofile_ReconfigLength_Dispatcher;
int             (*p7_cdn_oprofile_ReconfigLength_Log)(P7_CDN_OPROFILE *om_cdn, int L)                                               = p7_cdn_oprofile_ReconfigLength_Log_Dispatcher;
int             (*p7_cdn_oprofile_ReconfigMultihit)(P7_CDN_OPROFILE *om_cdn, int L)                                                 = p7_cdn_oprofile_ReconfigMultihit_Dispatcher;
int             (*p7_cdn_oprofile_ReconfigUnihit)  (P7_CDN_OPROFILE *om_cdn, int L)                                                 = p7_cdn_oprofile_ReconfigUnihit_Dispatcher;
int             (*p7_cdn_oprofile_Logify)          (P7_CDN_OPROFILE *om_cdn)                                                        = p7_cdn_oprofile_Logify_Dispatcher;

static P7_CDN_OPROFILE *
p7_cdn_oprofile_Create_Dispatcher(int M, const ESL_ALPHABET *abc, int codon_lengths)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_Create = p7_cdn_oprofile_Create_avx512; return p7_cdn_oprofile_Create_avx512(M, abc, codon_lengths); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_Create = p7_cdn_oprofile_Create_avx;    return p7_cdn_oprofile_Create_avx(M, abc, codon_lengths); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_Create = p7_cdn_oprofile_Create_sse;
  return p7_cdn_oprofile_Create_sse(M, abc, codon_lengths);
#else
  p7_Die("p7_cdn_oprofile_Create: no SIMD implementation available");
  return NULL;
#endif
}

static void
p7_cdn_oprofile_Destroy_Dispatcher(P7_CDN_OPROFILE *om_cdn)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_Destroy = p7_cdn_oprofile_Destroy_avx512; p7_cdn_oprofile_Destroy_avx512(om_cdn); return; }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_Destroy = p7_cdn_oprofile_Destroy_avx;    p7_cdn_oprofile_Destroy_avx(om_cdn); return; }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_Destroy = p7_cdn_oprofile_Destroy_sse;
  p7_cdn_oprofile_Destroy_sse(om_cdn);
#else
  p7_Die("p7_cdn_oprofile_Destroy: no SIMD implementation available");
#endif
}

static P7_CDN_OPROFILE *
p7_cdn_oprofile_Clone_Dispatcher(const P7_CDN_OPROFILE *om_cdn)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_Clone = p7_cdn_oprofile_Clone_avx512; return p7_cdn_oprofile_Clone_avx512(om_cdn); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_Clone = p7_cdn_oprofile_Clone_avx;    return p7_cdn_oprofile_Clone_avx(om_cdn); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_Clone = p7_cdn_oprofile_Clone_sse;
  return p7_cdn_oprofile_Clone_sse(om_cdn);
#else
  p7_Die("p7_cdn_oprofile_Clone: no SIMD implementation available");
  return NULL;
#endif
}

static int
p7_cdn_oprofile_Convert_Dispatcher(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_Convert = p7_cdn_oprofile_Convert_avx512; return p7_cdn_oprofile_Convert_avx512(gm_cdn, om_cdn); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_Convert = p7_cdn_oprofile_Convert_avx;    return p7_cdn_oprofile_Convert_avx(gm_cdn, om_cdn); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_Convert = p7_cdn_oprofile_Convert_sse;
  return p7_cdn_oprofile_Convert_sse(gm_cdn, om_cdn);
#else
  p7_Die("p7_cdn_oprofile_Convert: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_cdn_oprofile_Convert_Log_Dispatcher(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_Convert_Log = p7_cdn_oprofile_Convert_Log_avx512; return p7_cdn_oprofile_Convert_Log_avx512(gm_cdn, om_cdn); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_Convert_Log = p7_cdn_oprofile_Convert_Log_avx;    return p7_cdn_oprofile_Convert_Log_avx(gm_cdn, om_cdn); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_Convert_Log = p7_cdn_oprofile_Convert_Log_sse;
  return p7_cdn_oprofile_Convert_Log_sse(gm_cdn, om_cdn);
#else
  p7_Die("p7_cdn_oprofile_Convert_Log: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_cdn_oprofile_SubConvert_Log_Dispatcher(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn, int k_start, int k_end)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_SubConvert_Log = p7_cdn_oprofile_SubConvert_Log_avx512; return p7_cdn_oprofile_SubConvert_Log_avx512(gm_cdn, om_cdn, k_start, k_end); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_SubConvert_Log = p7_cdn_oprofile_SubConvert_Log_avx;    return p7_cdn_oprofile_SubConvert_Log_avx(gm_cdn, om_cdn, k_start, k_end); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_SubConvert_Log = p7_cdn_oprofile_SubConvert_Log_sse;
  return p7_cdn_oprofile_SubConvert_Log_sse(gm_cdn, om_cdn, k_start, k_end);
#else
  p7_Die("p7_cdn_oprofile_SubConvert_Log: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_cdn_oprofile_ReconfigLength_Dispatcher(P7_CDN_OPROFILE *om_cdn, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_ReconfigLength = p7_cdn_oprofile_ReconfigLength_avx512; return p7_cdn_oprofile_ReconfigLength_avx512(om_cdn, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_ReconfigLength = p7_cdn_oprofile_ReconfigLength_avx;    return p7_cdn_oprofile_ReconfigLength_avx(om_cdn, L); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_ReconfigLength = p7_cdn_oprofile_ReconfigLength_sse;
  return p7_cdn_oprofile_ReconfigLength_sse(om_cdn, L);
#else
  p7_Die("p7_cdn_oprofile_ReconfigLength: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_cdn_oprofile_ReconfigLength_Log_Dispatcher(P7_CDN_OPROFILE *om_cdn, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_ReconfigLength_Log = p7_cdn_oprofile_ReconfigLength_Log_avx512; return p7_cdn_oprofile_ReconfigLength_Log_avx512(om_cdn, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_ReconfigLength_Log = p7_cdn_oprofile_ReconfigLength_Log_avx;    return p7_cdn_oprofile_ReconfigLength_Log_avx(om_cdn, L); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_ReconfigLength_Log = p7_cdn_oprofile_ReconfigLength_Log_sse;
  return p7_cdn_oprofile_ReconfigLength_Log_sse(om_cdn, L);
#else
  p7_Die("p7_cdn_oprofile_ReconfigLength_Log: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_cdn_oprofile_ReconfigMultihit_Dispatcher(P7_CDN_OPROFILE *om_cdn, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_ReconfigMultihit = p7_cdn_oprofile_ReconfigMultihit_avx512; return p7_cdn_oprofile_ReconfigMultihit_avx512(om_cdn, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_ReconfigMultihit = p7_cdn_oprofile_ReconfigMultihit_avx;    return p7_cdn_oprofile_ReconfigMultihit_avx(om_cdn, L); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_ReconfigMultihit = p7_cdn_oprofile_ReconfigMultihit_sse;
  return p7_cdn_oprofile_ReconfigMultihit_sse(om_cdn, L);
#else
  p7_Die("p7_cdn_oprofile_ReconfigMultihit: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_cdn_oprofile_ReconfigUnihit_Dispatcher(P7_CDN_OPROFILE *om_cdn, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_ReconfigUnihit = p7_cdn_oprofile_ReconfigUnihit_avx512; return p7_cdn_oprofile_ReconfigUnihit_avx512(om_cdn, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_ReconfigUnihit = p7_cdn_oprofile_ReconfigUnihit_avx;    return p7_cdn_oprofile_ReconfigUnihit_avx(om_cdn, L); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_ReconfigUnihit = p7_cdn_oprofile_ReconfigUnihit_sse;
  return p7_cdn_oprofile_ReconfigUnihit_sse(om_cdn, L);
#else
  p7_Die("p7_cdn_oprofile_ReconfigUnihit: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_cdn_oprofile_Logify_Dispatcher(P7_CDN_OPROFILE *om_cdn)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_cdn_oprofile_Logify = p7_cdn_oprofile_Logify_avx512; return p7_cdn_oprofile_Logify_avx512(om_cdn); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_cdn_oprofile_Logify = p7_cdn_oprofile_Logify_avx;    return p7_cdn_oprofile_Logify_avx(om_cdn); }
#endif
#ifdef eslENABLE_SSE
  p7_cdn_oprofile_Logify = p7_cdn_oprofile_Logify_sse;
  return p7_cdn_oprofile_Logify_sse(om_cdn);
#else
  p7_Die("p7_cdn_oprofile_Logify: no SIMD implementation available");
  return eslENORESULT;
#endif
}

/* Function:  p7_cdn_oprofile_Resolve()
 * Synopsis:  Point this file's dispatched functions at their versions for this CPU.
 *
 * Purpose:   Make the choice the dispatchers above make, for all of
 *            them at once: the AVX-512 version where there is one and
 *            the CPU has AVX-512, else the AVX version if the CPU has
 *            AVX, else the SSE version. Called by p7_impl_Resolve().
 */
void
p7_cdn_oprofile_Resolve(void)
{
#ifdef eslENABLE_SSE
  {
    p7_cdn_oprofile_Create             = p7_cdn_oprofile_Create_sse;
    p7_cdn_oprofile_Destroy            = p7_cdn_oprofile_Destroy_sse;
    p7_cdn_oprofile_Clone              = p7_cdn_oprofile_Clone_sse;
    p7_cdn_oprofile_Convert            = p7_cdn_oprofile_Convert_sse;
    p7_cdn_oprofile_Convert_Log        = p7_cdn_oprofile_Convert_Log_sse;
    p7_cdn_oprofile_SubConvert_Log     = p7_cdn_oprofile_SubConvert_Log_sse;
    p7_cdn_oprofile_ReconfigLength     = p7_cdn_oprofile_ReconfigLength_sse;
    p7_cdn_oprofile_ReconfigLength_Log = p7_cdn_oprofile_ReconfigLength_Log_sse;
    p7_cdn_oprofile_ReconfigMultihit   = p7_cdn_oprofile_ReconfigMultihit_sse;
    p7_cdn_oprofile_ReconfigUnihit     = p7_cdn_oprofile_ReconfigUnihit_sse;
    p7_cdn_oprofile_Logify             = p7_cdn_oprofile_Logify_sse;
  }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) {
    p7_cdn_oprofile_Create             = p7_cdn_oprofile_Create_avx;
    p7_cdn_oprofile_Destroy            = p7_cdn_oprofile_Destroy_avx;
    p7_cdn_oprofile_Clone              = p7_cdn_oprofile_Clone_avx;
    p7_cdn_oprofile_Convert            = p7_cdn_oprofile_Convert_avx;
    p7_cdn_oprofile_Convert_Log        = p7_cdn_oprofile_Convert_Log_avx;
    p7_cdn_oprofile_SubConvert_Log     = p7_cdn_oprofile_SubConvert_Log_avx;
    p7_cdn_oprofile_ReconfigLength     = p7_cdn_oprofile_ReconfigLength_avx;
    p7_cdn_oprofile_ReconfigLength_Log = p7_cdn_oprofile_ReconfigLength_Log_avx;
    p7_cdn_oprofile_ReconfigMultihit   = p7_cdn_oprofile_ReconfigMultihit_avx;
    p7_cdn_oprofile_ReconfigUnihit     = p7_cdn_oprofile_ReconfigUnihit_avx;
    p7_cdn_oprofile_Logify             = p7_cdn_oprofile_Logify_avx;
  }
#endif
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) {
    p7_cdn_oprofile_Create             = p7_cdn_oprofile_Create_avx512;
    p7_cdn_oprofile_Destroy            = p7_cdn_oprofile_Destroy_avx512;
    p7_cdn_oprofile_Clone              = p7_cdn_oprofile_Clone_avx512;
    p7_cdn_oprofile_Convert            = p7_cdn_oprofile_Convert_avx512;
    p7_cdn_oprofile_Convert_Log        = p7_cdn_oprofile_Convert_Log_avx512;
    p7_cdn_oprofile_SubConvert_Log     = p7_cdn_oprofile_SubConvert_Log_avx512;
    p7_cdn_oprofile_ReconfigLength     = p7_cdn_oprofile_ReconfigLength_avx512;
    p7_cdn_oprofile_ReconfigLength_Log = p7_cdn_oprofile_ReconfigLength_Log_avx512;
    p7_cdn_oprofile_ReconfigMultihit   = p7_cdn_oprofile_ReconfigMultihit_avx512;
    p7_cdn_oprofile_ReconfigUnihit     = p7_cdn_oprofile_ReconfigUnihit_avx512;
    p7_cdn_oprofile_Logify             = p7_cdn_oprofile_Logify_avx512;
  }
#endif
}



/*****************************************************************
 * 2. ISA-independent functions.
 *****************************************************************/

/* Function:  p7_cdn_oprofile_IsLocal()
 * Synopsis:  Returns TRUE if FS profile is in local alignment mode.
 */
int
p7_cdn_oprofile_IsLocal(const P7_CDN_OPROFILE *om_cdn)
{
  if (om_cdn->mode == p7_LOCAL || om_cdn->mode == p7_UNILOCAL) return TRUE;
  return FALSE;
}
