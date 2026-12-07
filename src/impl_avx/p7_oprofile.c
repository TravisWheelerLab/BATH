/* p7_oprofile.c — runtime dispatch for P7_OPROFILE management.
 *
 */
#include "p7_config.h"

#include <stdio.h>
#include <string.h>
#include <math.h>

#ifdef eslENABLE_SSE
#include <xmmintrin.h>
#include <emmintrin.h>
#ifdef __SSE3__
#include <pmmintrin.h>
#endif
#endif

#include "easel.h"
#include "esl_cpu.h"
#include "esl_random.h"
#include "esl_vectorops.h"

#include "bath.h"
#include "impl_avx.h"


/*****************************************************************
 * 1. Function pointer variable definitions.
 *****************************************************************/

/* Forward declarations of all dispatchers */
static P7_OPROFILE *p7_oprofile_Create_Dispatcher            (int M, const ESL_ALPHABET *abc);
static void         p7_oprofile_Destroy_Dispatcher           (P7_OPROFILE *om);
static P7_OPROFILE *p7_oprofile_Clone_Dispatcher             (const P7_OPROFILE *om);
static int          p7_oprofile_Convert_Dispatcher           (const P7_PROFILE *gm, P7_OPROFILE *om);
static int          p7_oprofile_Convert_Log_Dispatcher       (const P7_PROFILE *gm, P7_OPROFILE *om);
static int          p7_oprofile_ReconfigLength_Dispatcher    (P7_OPROFILE *om, int L);
static int          p7_oprofile_ReconfigLength_Log_Dispatcher(P7_OPROFILE *om, int L);
static int          p7_oprofile_ReconfigMSVLength_Dispatcher (P7_OPROFILE *om, int L);
static int          p7_oprofile_ReconfigRestLength_Dispatcher(P7_OPROFILE *om, int L);
static int          p7_oprofile_ReconfigMultihit_Dispatcher  (P7_OPROFILE *om, int L);
static int          p7_oprofile_ReconfigMultihit_Log_Dispatcher(P7_OPROFILE *om, int L);
static int          p7_oprofile_ReconfigUnihit_Dispatcher    (P7_OPROFILE *om, int L);
static int          p7_oprofile_ReconfigUnihit_Log_Dispatcher(P7_OPROFILE *om, int L);
static int          p7_oprofile_UpdateFwdEmissionScores_Dispatcher(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr);
static int          p7_oprofile_UpdateVitEmissionScores_Dispatcher(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr);
static int          p7_oprofile_UpdateMSVEmissionScores_Dispatcher(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr);

/* P7_OPROFILE lifecycle — global function pointers, initialized to dispatchers */
P7_OPROFILE *(*p7_oprofile_Create)            (int M, const ESL_ALPHABET *abc)                                                    = p7_oprofile_Create_Dispatcher;
void         (*p7_oprofile_Destroy)           (P7_OPROFILE *om)                                                                   = p7_oprofile_Destroy_Dispatcher;
P7_OPROFILE *(*p7_oprofile_Clone)             (const P7_OPROFILE *om)                                                             = p7_oprofile_Clone_Dispatcher;
int          (*p7_oprofile_Convert)           (const P7_PROFILE *gm, P7_OPROFILE *om)                                            = p7_oprofile_Convert_Dispatcher;
int          (*p7_oprofile_Convert_Log)       (const P7_PROFILE *gm, P7_OPROFILE *om)                                            = p7_oprofile_Convert_Log_Dispatcher;
int          (*p7_oprofile_ReconfigLength)    (P7_OPROFILE *om, int L)                                                            = p7_oprofile_ReconfigLength_Dispatcher;
int          (*p7_oprofile_ReconfigLength_Log)(P7_OPROFILE *om, int L)                                                            = p7_oprofile_ReconfigLength_Log_Dispatcher;
int          (*p7_oprofile_ReconfigMSVLength) (P7_OPROFILE *om, int L)                                                            = p7_oprofile_ReconfigMSVLength_Dispatcher;
int          (*p7_oprofile_ReconfigRestLength)(P7_OPROFILE *om, int L)                                                            = p7_oprofile_ReconfigRestLength_Dispatcher;
int          (*p7_oprofile_ReconfigMultihit)  (P7_OPROFILE *om, int L)                                                            = p7_oprofile_ReconfigMultihit_Dispatcher;
int          (*p7_oprofile_ReconfigMultihit_Log)(P7_OPROFILE *om, int L)                                                          = p7_oprofile_ReconfigMultihit_Log_Dispatcher;
int          (*p7_oprofile_ReconfigUnihit)    (P7_OPROFILE *om, int L)                                                            = p7_oprofile_ReconfigUnihit_Dispatcher;
int          (*p7_oprofile_ReconfigUnihit_Log)(P7_OPROFILE *om, int L)                                                            = p7_oprofile_ReconfigUnihit_Log_Dispatcher;
int          (*p7_oprofile_UpdateFwdEmissionScores)(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr)              = p7_oprofile_UpdateFwdEmissionScores_Dispatcher;
int          (*p7_oprofile_UpdateVitEmissionScores)(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr)              = p7_oprofile_UpdateVitEmissionScores_Dispatcher;
int          (*p7_oprofile_UpdateMSVEmissionScores)(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr)              = p7_oprofile_UpdateMSVEmissionScores_Dispatcher;


/*****************************************************************
 * 3. Self-patching dispatcher bodies for p7_oprofile_* functions.
 *****************************************************************/

static P7_OPROFILE *
p7_oprofile_Create_Dispatcher(int M, const ESL_ALPHABET *abc)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_Create = p7_oprofile_Create_avx512; return p7_oprofile_Create_avx512(M, abc); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_Create = p7_oprofile_Create_avx;    return p7_oprofile_Create_avx(M, abc); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_Create = p7_oprofile_Create_sse;
  return p7_oprofile_Create_sse(M, abc);
#else
  p7_Die("p7_oprofile_Create: no SIMD implementation available");
  return NULL;
#endif
}

static void
p7_oprofile_Destroy_Dispatcher(P7_OPROFILE *om)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_Destroy = p7_oprofile_Destroy_avx512; p7_oprofile_Destroy_avx512(om); return; }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_Destroy = p7_oprofile_Destroy_avx;    p7_oprofile_Destroy_avx(om); return; }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_Destroy = p7_oprofile_Destroy_sse;
  p7_oprofile_Destroy_sse(om);
#else
  p7_Die("p7_oprofile_Destroy: no SIMD implementation available");
#endif
}

static P7_OPROFILE *
p7_oprofile_Clone_Dispatcher(const P7_OPROFILE *om)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_Clone = p7_oprofile_Clone_avx512; return p7_oprofile_Clone_avx512(om); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_Clone = p7_oprofile_Clone_avx;    return p7_oprofile_Clone_avx(om); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_Clone = p7_oprofile_Clone_sse;
  return p7_oprofile_Clone_sse(om);
#else
  p7_Die("p7_oprofile_Clone: no SIMD implementation available");
  return NULL;
#endif
}

static int
p7_oprofile_Convert_Dispatcher(const P7_PROFILE *gm, P7_OPROFILE *om)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_Convert = p7_oprofile_Convert_avx512; return p7_oprofile_Convert_avx512(gm, om); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_Convert = p7_oprofile_Convert_avx;    return p7_oprofile_Convert_avx(gm, om); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_Convert = p7_oprofile_Convert_sse;
  return p7_oprofile_Convert_sse(gm, om);
#else
  p7_Die("p7_oprofile_Convert: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_Convert_Log_Dispatcher(const P7_PROFILE *gm, P7_OPROFILE *om)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_Convert_Log = p7_oprofile_Convert_Log_avx512; return p7_oprofile_Convert_Log_avx512(gm, om); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_Convert_Log = p7_oprofile_Convert_Log_avx;    return p7_oprofile_Convert_Log_avx(gm, om); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_Convert_Log = p7_oprofile_Convert_Log_sse;
  return p7_oprofile_Convert_Log_sse(gm, om);
#else
  p7_Die("p7_oprofile_Convert_Log: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_ReconfigLength_Dispatcher(P7_OPROFILE *om, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_ReconfigLength = p7_oprofile_ReconfigLength_avx512; return p7_oprofile_ReconfigLength_avx512(om, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_ReconfigLength = p7_oprofile_ReconfigLength_avx;    return p7_oprofile_ReconfigLength_avx(om, L); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_ReconfigLength = p7_oprofile_ReconfigLength_sse;
  return p7_oprofile_ReconfigLength_sse(om, L);
#else
  p7_Die("p7_oprofile_ReconfigLength: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_ReconfigLength_Log_Dispatcher(P7_OPROFILE *om, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_ReconfigLength_Log = p7_oprofile_ReconfigLength_Log_avx512; return p7_oprofile_ReconfigLength_Log_avx512(om, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_ReconfigLength_Log = p7_oprofile_ReconfigLength_Log_avx;    return p7_oprofile_ReconfigLength_Log_avx(om, L); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_ReconfigLength_Log = p7_oprofile_ReconfigLength_Log_sse;
  return p7_oprofile_ReconfigLength_Log_sse(om, L);
#else
  p7_Die("p7_oprofile_ReconfigLength_Log: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_ReconfigMSVLength_Dispatcher(P7_OPROFILE *om, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_ReconfigMSVLength = p7_oprofile_ReconfigMSVLength_avx512; return p7_oprofile_ReconfigMSVLength_avx512(om, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_ReconfigMSVLength = p7_oprofile_ReconfigMSVLength_avx;    return p7_oprofile_ReconfigMSVLength_avx(om, L); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_ReconfigMSVLength = p7_oprofile_ReconfigMSVLength_sse;
  return p7_oprofile_ReconfigMSVLength_sse(om, L);
#else
  p7_Die("p7_oprofile_ReconfigMSVLength: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_ReconfigRestLength_Dispatcher(P7_OPROFILE *om, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_ReconfigRestLength = p7_oprofile_ReconfigRestLength_avx512; return p7_oprofile_ReconfigRestLength_avx512(om, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_ReconfigRestLength = p7_oprofile_ReconfigRestLength_avx;    return p7_oprofile_ReconfigRestLength_avx(om, L); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_ReconfigRestLength = p7_oprofile_ReconfigRestLength_sse;
  return p7_oprofile_ReconfigRestLength_sse(om, L);
#else
  p7_Die("p7_oprofile_ReconfigRestLength: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_ReconfigMultihit_Dispatcher(P7_OPROFILE *om, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_ReconfigMultihit = p7_oprofile_ReconfigMultihit_avx512; return p7_oprofile_ReconfigMultihit_avx512(om, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_ReconfigMultihit = p7_oprofile_ReconfigMultihit_avx;    return p7_oprofile_ReconfigMultihit_avx(om, L); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_ReconfigMultihit = p7_oprofile_ReconfigMultihit_sse;
  return p7_oprofile_ReconfigMultihit_sse(om, L);
#else
  p7_Die("p7_oprofile_ReconfigMultihit: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_ReconfigMultihit_Log_Dispatcher(P7_OPROFILE *om, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_ReconfigMultihit_Log = p7_oprofile_ReconfigMultihit_Log_avx512; return p7_oprofile_ReconfigMultihit_Log_avx512(om, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_ReconfigMultihit_Log = p7_oprofile_ReconfigMultihit_Log_avx;    return p7_oprofile_ReconfigMultihit_Log_avx(om, L); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_ReconfigMultihit_Log = p7_oprofile_ReconfigMultihit_Log_sse;
  return p7_oprofile_ReconfigMultihit_Log_sse(om, L);
#else
  p7_Die("p7_oprofile_ReconfigMultihit_Log: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_ReconfigUnihit_Dispatcher(P7_OPROFILE *om, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_ReconfigUnihit = p7_oprofile_ReconfigUnihit_avx512; return p7_oprofile_ReconfigUnihit_avx512(om, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_ReconfigUnihit = p7_oprofile_ReconfigUnihit_avx;    return p7_oprofile_ReconfigUnihit_avx(om, L); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_ReconfigUnihit = p7_oprofile_ReconfigUnihit_sse;
  return p7_oprofile_ReconfigUnihit_sse(om, L);
#else
  p7_Die("p7_oprofile_ReconfigUnihit: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_ReconfigUnihit_Log_Dispatcher(P7_OPROFILE *om, int L)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_ReconfigUnihit_Log = p7_oprofile_ReconfigUnihit_Log_avx512; return p7_oprofile_ReconfigUnihit_Log_avx512(om, L); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_ReconfigUnihit_Log = p7_oprofile_ReconfigUnihit_Log_avx;    return p7_oprofile_ReconfigUnihit_Log_avx(om, L); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_ReconfigUnihit_Log = p7_oprofile_ReconfigUnihit_Log_sse;
  return p7_oprofile_ReconfigUnihit_Log_sse(om, L);
#else
  p7_Die("p7_oprofile_ReconfigUnihit_Log: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_UpdateFwdEmissionScores_Dispatcher(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_UpdateFwdEmissionScores = p7_oprofile_UpdateFwdEmissionScores_avx512; return p7_oprofile_UpdateFwdEmissionScores_avx512(om, bg, fwd_emissions, sc_arr); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_UpdateFwdEmissionScores = p7_oprofile_UpdateFwdEmissionScores_avx;    return p7_oprofile_UpdateFwdEmissionScores_avx(om, bg, fwd_emissions, sc_arr); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_UpdateFwdEmissionScores = p7_oprofile_UpdateFwdEmissionScores_sse;
  return p7_oprofile_UpdateFwdEmissionScores_sse(om, bg, fwd_emissions, sc_arr);
#else
  p7_Die("p7_oprofile_UpdateFwdEmissionScores: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_UpdateVitEmissionScores_Dispatcher(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_UpdateVitEmissionScores = p7_oprofile_UpdateVitEmissionScores_avx512; return p7_oprofile_UpdateVitEmissionScores_avx512(om, bg, fwd_emissions, sc_arr); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_UpdateVitEmissionScores = p7_oprofile_UpdateVitEmissionScores_avx;    return p7_oprofile_UpdateVitEmissionScores_avx(om, bg, fwd_emissions, sc_arr); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_UpdateVitEmissionScores = p7_oprofile_UpdateVitEmissionScores_sse;
  return p7_oprofile_UpdateVitEmissionScores_sse(om, bg, fwd_emissions, sc_arr);
#else
  p7_Die("p7_oprofile_UpdateVitEmissionScores: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_oprofile_UpdateMSVEmissionScores_Dispatcher(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { p7_oprofile_UpdateMSVEmissionScores = p7_oprofile_UpdateMSVEmissionScores_avx512; return p7_oprofile_UpdateMSVEmissionScores_avx512(om, bg, fwd_emissions, sc_arr); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { p7_oprofile_UpdateMSVEmissionScores = p7_oprofile_UpdateMSVEmissionScores_avx;    return p7_oprofile_UpdateMSVEmissionScores_avx(om, bg, fwd_emissions, sc_arr); }
#endif
#ifdef eslENABLE_SSE
  p7_oprofile_UpdateMSVEmissionScores = p7_oprofile_UpdateMSVEmissionScores_sse;
  return p7_oprofile_UpdateMSVEmissionScores_sse(om, bg, fwd_emissions, sc_arr);
#else
  p7_Die("p7_oprofile_UpdateMSVEmissionScores: no SIMD implementation available");
  return eslENORESULT;
#endif
}


/*****************************************************************
 * 3. ISA-independent functions.
 *
 * These do not access any SIMD vector fields, so they work
 * regardless of which ISA is active.
 *****************************************************************/

/* Function:  p7_oprofile_IsLocal()
 * Synopsis:  Returns TRUE if profile is in local alignment mode.
 */
int
p7_oprofile_IsLocal(const P7_OPROFILE *om)
{
  if (om->mode == p7_LOCAL || om->mode == p7_UNILOCAL) return TRUE;
  return FALSE;
}

/* Function:  p7_oprofile_Dump()
 * Synopsis:  Dump a P7_OPROFILE to a stream for debugging.
 *
 * Note: Accesses scalar fields only; vector fields would need
 *       ISA-specific handling.  Add per-ISA vector dump later.
 */
int
p7_oprofile_Dump(FILE *fp, const P7_OPROFILE *om)
{
  fprintf(fp, "P7_OPROFILE: %s  M=%d  mode=%d\n", om->name ? om->name : "(unnamed)", om->M, om->mode);
  fprintf(fp, "  scale_b=%.4f  base_b=%u  bias_b=%u\n", om->scale_b, om->base_b, om->bias_b);
  fprintf(fp, "  scale_w=%.4f  base_w=%d  ddbound_w=%d\n", om->scale_w, om->base_w, om->ddbound_w);
  fprintf(fp, "  allocM=%d  allocQ4=%d  allocQ8=%d  allocQ16=%d\n",
          om->allocM, om->allocQ4, om->allocQ8, om->allocQ16);
#ifdef eslENABLE_AVX
  fprintf(fp, "  allocQ4_avx=%d  allocQ8_avx=%d  allocQ16_avx=%d\n",
          om->allocQ4_avx, om->allocQ8_avx, om->allocQ16_avx);
#endif
#ifdef eslENABLE_AVX512
  fprintf(fp, "  allocQ4_avx512=%d  allocQ8_avx512=%d  allocQ16_avx512=%d\n",
          om->allocQ4_avx512, om->allocQ8_avx512, om->allocQ16_avx512);
#endif
  return eslOK;
}

/* Function:  p7_oprofile_Sample()
 * Synopsis:  Sample a random optimized profile (for unit testing).
 */
int
p7_oprofile_Sample(ESL_RANDOMNESS *rng, const ESL_ALPHABET *abc, const P7_BG *bg,
                   int M, int L, P7_HMM **opt_hmm, P7_PROFILE **opt_gm, P7_OPROFILE **ret_om)
{
  P7_HMM     *hmm = NULL;
  P7_PROFILE *gm  = NULL;
  P7_OPROFILE *om = NULL;
  int          status;

  if ((status = p7_hmm_Sample(rng, M, abc, &hmm))        != eslOK) goto ERROR;
  if ((gm = p7_profile_Create(hmm->M, abc))              == NULL)  { status = eslEMEM; goto ERROR; }
  if ((status = p7_ProfileConfig(hmm, bg, gm, L, p7_LOCAL)) != eslOK) goto ERROR;
  if ((om = (*p7_oprofile_Create)(M, abc))               == NULL)  { status = eslEMEM; goto ERROR; }
  if ((status = (*p7_oprofile_Convert)(gm, om))          != eslOK) goto ERROR;

  if (opt_hmm != NULL) *opt_hmm = hmm; else p7_hmm_Destroy(hmm);
  if (opt_gm  != NULL) *opt_gm  = gm;  else p7_profile_Destroy(gm);
  *ret_om = om;
  return eslOK;

 ERROR:
  if (hmm != NULL) p7_hmm_Destroy(hmm);
  if (gm  != NULL) p7_profile_Destroy(gm);
  if (om  != NULL) (*p7_oprofile_Destroy)(om);
  *ret_om = NULL;
  return status;
}

/* Function:  p7_oprofile_Compare()
 * Synopsis:  Compare two profiles for equality (scalar fields only).
 *
 * Note: Vector field comparison requires ISA-specific code; add later.
 */
int
p7_oprofile_Compare(const P7_OPROFILE *om1, const P7_OPROFILE *om2, float tol, char *errmsg)
{
  if (om1->M    != om2->M)    ESL_FAIL(eslFAIL, errmsg, "M mismatch");
  if (om1->mode != om2->mode) ESL_FAIL(eslFAIL, errmsg, "mode mismatch");
  if (esl_FCompare(om1->scale_b, om2->scale_b, tol, 0.0) != eslOK) ESL_FAIL(eslFAIL, errmsg, "scale_b mismatch");
  if (esl_FCompare(om1->scale_w, om2->scale_w, tol, 0.0) != eslOK) ESL_FAIL(eslFAIL, errmsg, "scale_w mismatch");
  return eslOK;
}

/* p7_profile_SameAsMF(), p7_profile_SameAsVF() — defined in impl_sse/p7_oprofile.c
 * and called only from unit tests.  When building impl_avx, the _sse versions
 * of these are used via the existing SSE compilation unit (p7_oprofile_sse.c).
 * These stubs forward to the SSE implementations.
 */
int
p7_profile_SameAsMF(const P7_OPROFILE *om, P7_PROFILE *gm)
{
#ifdef eslENABLE_SSE
  /* Delegates to the SSE implementation since it accesses rbv/twv */
  extern int p7_profile_SameAsMF_sse(const P7_OPROFILE *om, P7_PROFILE *gm);
  return p7_profile_SameAsMF_sse(om, gm);
#else
  ESL_EXCEPTION(eslENORESULT, "p7_profile_SameAsMF requires SSE");
#endif
}

int
p7_profile_SameAsVF(const P7_OPROFILE *om, P7_PROFILE *gm)
{
#ifdef eslENABLE_SSE
  extern int p7_profile_SameAsVF_sse(const P7_OPROFILE *om, P7_PROFILE *gm);
  return p7_profile_SameAsVF_sse(om, gm);
#else
  ESL_EXCEPTION(eslENORESULT, "p7_profile_SameAsVF requires SSE");
#endif
}

/* Self-patching dispatcher for p7_oprofile_Logify */
static int p7_oprofile_Logify_Dispatcher(P7_OPROFILE *om);
int (*p7_oprofile_Logify_fn)(P7_OPROFILE *om) = p7_oprofile_Logify_Dispatcher;

static int
p7_oprofile_Logify_Dispatcher(P7_OPROFILE *om)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { extern int p7_oprofile_Logify_avx512(P7_OPROFILE *om); p7_oprofile_Logify_fn = p7_oprofile_Logify_avx512; return p7_oprofile_Logify_avx512(om); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { extern int p7_oprofile_Logify_avx(P7_OPROFILE *om);    p7_oprofile_Logify_fn = p7_oprofile_Logify_avx;    return p7_oprofile_Logify_avx(om); }
#endif
#ifdef eslENABLE_SSE
  { extern int p7_oprofile_Logify_sse(P7_OPROFILE *om); p7_oprofile_Logify_fn = p7_oprofile_Logify_sse; return p7_oprofile_Logify_sse(om); }
#else
  p7_Die("p7_oprofile_Logify: no SIMD implementation available");
  return eslENORESULT;
#endif
}

int
p7_oprofile_Logify(P7_OPROFILE *om)
{
  return (*p7_oprofile_Logify_fn)(om);
}

/* Self-patching dispatcher for p7_oprofile_GetFwdTransitionArray */
static int p7_oprofile_GetFwdTransitionArray_Dispatcher(const P7_OPROFILE *om, int type, float *arr);
int (*p7_oprofile_GetFwdTransitionArray_fn)(const P7_OPROFILE *om, int type, float *arr) = p7_oprofile_GetFwdTransitionArray_Dispatcher;

static int
p7_oprofile_GetFwdTransitionArray_Dispatcher(const P7_OPROFILE *om, int type, float *arr)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { extern int p7_oprofile_GetFwdTransitionArray_avx512(const P7_OPROFILE *om, int type, float *arr); p7_oprofile_GetFwdTransitionArray_fn = p7_oprofile_GetFwdTransitionArray_avx512; return p7_oprofile_GetFwdTransitionArray_avx512(om, type, arr); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { extern int p7_oprofile_GetFwdTransitionArray_avx(const P7_OPROFILE *om, int type, float *arr);    p7_oprofile_GetFwdTransitionArray_fn = p7_oprofile_GetFwdTransitionArray_avx;    return p7_oprofile_GetFwdTransitionArray_avx(om, type, arr); }
#endif
#ifdef eslENABLE_SSE
  { extern int p7_oprofile_GetFwdTransitionArray_sse(const P7_OPROFILE *om, int type, float *arr); p7_oprofile_GetFwdTransitionArray_fn = p7_oprofile_GetFwdTransitionArray_sse; return p7_oprofile_GetFwdTransitionArray_sse(om, type, arr); }
#else
  p7_Die("p7_oprofile_GetFwdTransitionArray: no SIMD implementation available");
  return eslENORESULT;
#endif
}

int
p7_oprofile_GetFwdTransitionArray(const P7_OPROFILE *om, int type, float *arr)
{
  return (*p7_oprofile_GetFwdTransitionArray_fn)(om, type, arr);
}

/* Self-patching dispatcher for p7_oprofile_GetSSVEmissionScoreArray */
static int p7_oprofile_GetSSVEmissionScoreArray_Dispatcher(const P7_OPROFILE *om, uint8_t *arr);
int (*p7_oprofile_GetSSVEmissionScoreArray_fn)(const P7_OPROFILE *om, uint8_t *arr) = p7_oprofile_GetSSVEmissionScoreArray_Dispatcher;

static int
p7_oprofile_GetSSVEmissionScoreArray_Dispatcher(const P7_OPROFILE *om, uint8_t *arr)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { extern int p7_oprofile_GetSSVEmissionScoreArray_avx512(const P7_OPROFILE *om, uint8_t *arr); p7_oprofile_GetSSVEmissionScoreArray_fn = p7_oprofile_GetSSVEmissionScoreArray_avx512; return p7_oprofile_GetSSVEmissionScoreArray_avx512(om, arr); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { extern int p7_oprofile_GetSSVEmissionScoreArray_avx(const P7_OPROFILE *om, uint8_t *arr);    p7_oprofile_GetSSVEmissionScoreArray_fn = p7_oprofile_GetSSVEmissionScoreArray_avx;    return p7_oprofile_GetSSVEmissionScoreArray_avx(om, arr); }
#endif
#ifdef eslENABLE_SSE
  { extern int p7_oprofile_GetSSVEmissionScoreArray_sse(const P7_OPROFILE *om, uint8_t *arr); p7_oprofile_GetSSVEmissionScoreArray_fn = p7_oprofile_GetSSVEmissionScoreArray_sse; return p7_oprofile_GetSSVEmissionScoreArray_sse(om, arr); }
#else
  p7_Die("p7_oprofile_GetSSVEmissionScoreArray: no SIMD implementation available");
  return eslENORESULT;
#endif
}

int
p7_oprofile_GetSSVEmissionScoreArray(const P7_OPROFILE *om, uint8_t *arr)
{
  return (*p7_oprofile_GetSSVEmissionScoreArray_fn)(om, arr);
}

/* Self-patching dispatcher for p7_oprofile_GetFwdEmissionScoreArray */
static int p7_oprofile_GetFwdEmissionScoreArray_Dispatcher(const P7_OPROFILE *om, float *arr);
int (*p7_oprofile_GetFwdEmissionScoreArray_fn)(const P7_OPROFILE *om, float *arr) = p7_oprofile_GetFwdEmissionScoreArray_Dispatcher;

static int
p7_oprofile_GetFwdEmissionScoreArray_Dispatcher(const P7_OPROFILE *om, float *arr)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { extern int p7_oprofile_GetFwdEmissionScoreArray_avx512(const P7_OPROFILE *om, float *arr); p7_oprofile_GetFwdEmissionScoreArray_fn = p7_oprofile_GetFwdEmissionScoreArray_avx512; return p7_oprofile_GetFwdEmissionScoreArray_avx512(om, arr); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { extern int p7_oprofile_GetFwdEmissionScoreArray_avx(const P7_OPROFILE *om, float *arr);    p7_oprofile_GetFwdEmissionScoreArray_fn = p7_oprofile_GetFwdEmissionScoreArray_avx;    return p7_oprofile_GetFwdEmissionScoreArray_avx(om, arr); }
#endif
#ifdef eslENABLE_SSE
  { extern int p7_oprofile_GetFwdEmissionScoreArray_sse(const P7_OPROFILE *om, float *arr); p7_oprofile_GetFwdEmissionScoreArray_fn = p7_oprofile_GetFwdEmissionScoreArray_sse; return p7_oprofile_GetFwdEmissionScoreArray_sse(om, arr); }
#else
  p7_Die("p7_oprofile_GetFwdEmissionScoreArray: no SIMD implementation available");
  return eslENORESULT;
#endif
}

int
p7_oprofile_GetFwdEmissionScoreArray(const P7_OPROFILE *om, float *arr)
{
  return (*p7_oprofile_GetFwdEmissionScoreArray_fn)(om, arr);
}

/* Self-patching dispatcher for p7_oprofile_GetFwdEmissionArray */
static int p7_oprofile_GetFwdEmissionArray_Dispatcher(const P7_OPROFILE *om, P7_BG *bg, float *arr);
int (*p7_oprofile_GetFwdEmissionArray_fn)(const P7_OPROFILE *om, P7_BG *bg, float *arr) = p7_oprofile_GetFwdEmissionArray_Dispatcher;

static int
p7_oprofile_GetFwdEmissionArray_Dispatcher(const P7_OPROFILE *om, P7_BG *bg, float *arr)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { extern int p7_oprofile_GetFwdEmissionArray_avx512(const P7_OPROFILE *om, P7_BG *bg, float *arr); p7_oprofile_GetFwdEmissionArray_fn = p7_oprofile_GetFwdEmissionArray_avx512; return p7_oprofile_GetFwdEmissionArray_avx512(om, bg, arr); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { extern int p7_oprofile_GetFwdEmissionArray_avx(const P7_OPROFILE *om, P7_BG *bg, float *arr);    p7_oprofile_GetFwdEmissionArray_fn = p7_oprofile_GetFwdEmissionArray_avx;    return p7_oprofile_GetFwdEmissionArray_avx(om, bg, arr); }
#endif
#ifdef eslENABLE_SSE
  { extern int p7_oprofile_GetFwdEmissionArray_sse(const P7_OPROFILE *om, P7_BG *bg, float *arr); p7_oprofile_GetFwdEmissionArray_fn = p7_oprofile_GetFwdEmissionArray_sse; return p7_oprofile_GetFwdEmissionArray_sse(om, bg, arr); }
#else
  p7_Die("p7_oprofile_GetFwdEmissionArray: no SIMD implementation available");
  return eslENORESULT;
#endif
}

int
p7_oprofile_GetFwdEmissionArray(const P7_OPROFILE *om, P7_BG *bg, float *arr)
{
  return (*p7_oprofile_GetFwdEmissionArray_fn)(om, bg, arr);
}

/* Function:  p7_oprofile_FGetEmission()
 *
 * Purpose:   Retrieve match odds ratio for model position <k>, residue <x>
 *            from optimized profile <om>.  Self-patching ISA dispatcher.
 *
 * Returns:   The float emission odds ratio.
 */
static float p7_oprofile_FGetEmission_Dispatcher(const P7_OPROFILE *om, int k, int x);
float (*p7_oprofile_FGetEmission_fn)(const P7_OPROFILE *om, int k, int x) = p7_oprofile_FGetEmission_Dispatcher;

static float
p7_oprofile_FGetEmission_Dispatcher(const P7_OPROFILE *om, int k, int x)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { extern float p7_oprofile_FGetEmission_avx512(const P7_OPROFILE *, int, int); p7_oprofile_FGetEmission_fn = p7_oprofile_FGetEmission_avx512; return p7_oprofile_FGetEmission_avx512(om, k, x); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { extern float p7_oprofile_FGetEmission_avx(const P7_OPROFILE *, int, int);    p7_oprofile_FGetEmission_fn = p7_oprofile_FGetEmission_avx;    return p7_oprofile_FGetEmission_avx(om, k, x); }
#endif
#ifdef eslENABLE_SSE
  { extern float p7_oprofile_FGetEmission_sse(const P7_OPROFILE *, int, int); p7_oprofile_FGetEmission_fn = p7_oprofile_FGetEmission_sse; return p7_oprofile_FGetEmission_sse(om, k, x); }
#else
  p7_Die("p7_oprofile_FGetEmission: no SIMD implementation available");
  return 0.0f;
#endif
}

float
p7_oprofile_FGetEmission(const P7_OPROFILE *om, int k, int x)
{
  return (*p7_oprofile_FGetEmission_fn)(om, k, x);
}


/* Function:  p7_cdn_oprofile_FGetEmission()
 *
 * Purpose:   Retrieve float match emission score for model position <k>, codon index <c>
 *            from optimized FS profile <om_cdn>.  Self-patching ISA dispatcher.
 *
 * Returns:   The float emission score.
 */
static float p7_cdn_oprofile_FGetEmission_Dispatcher(const P7_CDN_OPROFILE *om_cdn, int k, int c);
float (*p7_cdn_oprofile_FGetEmission_fn)(const P7_CDN_OPROFILE *om_cdn, int k, int c) = p7_cdn_oprofile_FGetEmission_Dispatcher;

static float
p7_cdn_oprofile_FGetEmission_Dispatcher(const P7_CDN_OPROFILE *om_cdn, int k, int c)
{
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) { extern float p7_cdn_oprofile_FGetEmission_avx512(const P7_CDN_OPROFILE *, int, int); p7_cdn_oprofile_FGetEmission_fn = p7_cdn_oprofile_FGetEmission_avx512; return p7_cdn_oprofile_FGetEmission_avx512(om_cdn, k, c); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())    { extern float p7_cdn_oprofile_FGetEmission_avx(const P7_CDN_OPROFILE *, int, int);    p7_cdn_oprofile_FGetEmission_fn = p7_cdn_oprofile_FGetEmission_avx;    return p7_cdn_oprofile_FGetEmission_avx(om_cdn, k, c); }
#endif
#ifdef eslENABLE_SSE
  { extern float p7_cdn_oprofile_FGetEmission_sse(const P7_CDN_OPROFILE *, int, int); p7_cdn_oprofile_FGetEmission_fn = p7_cdn_oprofile_FGetEmission_sse; return p7_cdn_oprofile_FGetEmission_sse(om_cdn, k, c); }
#else
  p7_Die("p7_cdn_oprofile_FGetEmission: no SIMD implementation available");
  return 0.0f;
#endif
}

/* Function:  p7_oprofile_Resolve()
 * Synopsis:  Point this file's dispatched functions at their versions for this CPU.
 *
 * Purpose:   Make the choice the dispatchers above make, for all of
 *            them at once: the AVX-512 version where there is one and
 *            the CPU has AVX-512, else the AVX version if the CPU has
 *            AVX, else the SSE version. Called by p7_impl_Resolve().
 */
void
p7_oprofile_Resolve(void)
{
#ifdef eslENABLE_SSE
  {
    extern int p7_oprofile_Logify_sse(P7_OPROFILE *om);
    extern int p7_oprofile_GetFwdTransitionArray_sse(const P7_OPROFILE *om, int type, float *arr);
    extern int p7_oprofile_GetSSVEmissionScoreArray_sse(const P7_OPROFILE *om, uint8_t *arr);
    extern int p7_oprofile_GetFwdEmissionScoreArray_sse(const P7_OPROFILE *om, float *arr);
    extern int p7_oprofile_GetFwdEmissionArray_sse(const P7_OPROFILE *om, P7_BG *bg, float *arr);
    extern float p7_oprofile_FGetEmission_sse(const P7_OPROFILE *, int, int);
    extern float p7_cdn_oprofile_FGetEmission_sse(const P7_CDN_OPROFILE *, int, int);
    p7_oprofile_Create                      = p7_oprofile_Create_sse;
    p7_oprofile_Destroy                     = p7_oprofile_Destroy_sse;
    p7_oprofile_Clone                       = p7_oprofile_Clone_sse;
    p7_oprofile_Convert                     = p7_oprofile_Convert_sse;
    p7_oprofile_Convert_Log                 = p7_oprofile_Convert_Log_sse;
    p7_oprofile_ReconfigLength              = p7_oprofile_ReconfigLength_sse;
    p7_oprofile_ReconfigLength_Log          = p7_oprofile_ReconfigLength_Log_sse;
    p7_oprofile_ReconfigMSVLength           = p7_oprofile_ReconfigMSVLength_sse;
    p7_oprofile_ReconfigRestLength          = p7_oprofile_ReconfigRestLength_sse;
    p7_oprofile_ReconfigMultihit            = p7_oprofile_ReconfigMultihit_sse;
    p7_oprofile_ReconfigMultihit_Log        = p7_oprofile_ReconfigMultihit_Log_sse;
    p7_oprofile_ReconfigUnihit              = p7_oprofile_ReconfigUnihit_sse;
    p7_oprofile_ReconfigUnihit_Log          = p7_oprofile_ReconfigUnihit_Log_sse;
    p7_oprofile_UpdateFwdEmissionScores     = p7_oprofile_UpdateFwdEmissionScores_sse;
    p7_oprofile_UpdateVitEmissionScores     = p7_oprofile_UpdateVitEmissionScores_sse;
    p7_oprofile_UpdateMSVEmissionScores     = p7_oprofile_UpdateMSVEmissionScores_sse;
    p7_oprofile_Logify_fn                   = p7_oprofile_Logify_sse;
    p7_oprofile_GetFwdTransitionArray_fn    = p7_oprofile_GetFwdTransitionArray_sse;
    p7_oprofile_GetSSVEmissionScoreArray_fn = p7_oprofile_GetSSVEmissionScoreArray_sse;
    p7_oprofile_GetFwdEmissionScoreArray_fn = p7_oprofile_GetFwdEmissionScoreArray_sse;
    p7_oprofile_GetFwdEmissionArray_fn      = p7_oprofile_GetFwdEmissionArray_sse;
    p7_oprofile_FGetEmission_fn             = p7_oprofile_FGetEmission_sse;
    p7_cdn_oprofile_FGetEmission_fn         = p7_cdn_oprofile_FGetEmission_sse;
  }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) {
    extern int p7_oprofile_Logify_avx(P7_OPROFILE *om);
    extern int p7_oprofile_GetFwdTransitionArray_avx(const P7_OPROFILE *om, int type, float *arr);
    extern int p7_oprofile_GetSSVEmissionScoreArray_avx(const P7_OPROFILE *om, uint8_t *arr);
    extern int p7_oprofile_GetFwdEmissionScoreArray_avx(const P7_OPROFILE *om, float *arr);
    extern int p7_oprofile_GetFwdEmissionArray_avx(const P7_OPROFILE *om, P7_BG *bg, float *arr);
    extern float p7_oprofile_FGetEmission_avx(const P7_OPROFILE *, int, int);
    extern float p7_cdn_oprofile_FGetEmission_avx(const P7_CDN_OPROFILE *, int, int);
    p7_oprofile_Create                      = p7_oprofile_Create_avx;
    p7_oprofile_Destroy                     = p7_oprofile_Destroy_avx;
    p7_oprofile_Clone                       = p7_oprofile_Clone_avx;
    p7_oprofile_Convert                     = p7_oprofile_Convert_avx;
    p7_oprofile_Convert_Log                 = p7_oprofile_Convert_Log_avx;
    p7_oprofile_ReconfigLength              = p7_oprofile_ReconfigLength_avx;
    p7_oprofile_ReconfigLength_Log          = p7_oprofile_ReconfigLength_Log_avx;
    p7_oprofile_ReconfigMSVLength           = p7_oprofile_ReconfigMSVLength_avx;
    p7_oprofile_ReconfigRestLength          = p7_oprofile_ReconfigRestLength_avx;
    p7_oprofile_ReconfigMultihit            = p7_oprofile_ReconfigMultihit_avx;
    p7_oprofile_ReconfigMultihit_Log        = p7_oprofile_ReconfigMultihit_Log_avx;
    p7_oprofile_ReconfigUnihit              = p7_oprofile_ReconfigUnihit_avx;
    p7_oprofile_ReconfigUnihit_Log          = p7_oprofile_ReconfigUnihit_Log_avx;
    p7_oprofile_UpdateFwdEmissionScores     = p7_oprofile_UpdateFwdEmissionScores_avx;
    p7_oprofile_UpdateVitEmissionScores     = p7_oprofile_UpdateVitEmissionScores_avx;
    p7_oprofile_UpdateMSVEmissionScores     = p7_oprofile_UpdateMSVEmissionScores_avx;
    p7_oprofile_Logify_fn                   = p7_oprofile_Logify_avx;
    p7_oprofile_GetFwdTransitionArray_fn    = p7_oprofile_GetFwdTransitionArray_avx;
    p7_oprofile_GetSSVEmissionScoreArray_fn = p7_oprofile_GetSSVEmissionScoreArray_avx;
    p7_oprofile_GetFwdEmissionScoreArray_fn = p7_oprofile_GetFwdEmissionScoreArray_avx;
    p7_oprofile_GetFwdEmissionArray_fn      = p7_oprofile_GetFwdEmissionArray_avx;
    p7_oprofile_FGetEmission_fn             = p7_oprofile_FGetEmission_avx;
    p7_cdn_oprofile_FGetEmission_fn         = p7_cdn_oprofile_FGetEmission_avx;
  }
#endif
#ifdef eslENABLE_AVX512
  if (esl_cpu_has_avx512()) {
    extern int p7_oprofile_Logify_avx512(P7_OPROFILE *om);
    extern int p7_oprofile_GetFwdTransitionArray_avx512(const P7_OPROFILE *om, int type, float *arr);
    extern int p7_oprofile_GetSSVEmissionScoreArray_avx512(const P7_OPROFILE *om, uint8_t *arr);
    extern int p7_oprofile_GetFwdEmissionScoreArray_avx512(const P7_OPROFILE *om, float *arr);
    extern int p7_oprofile_GetFwdEmissionArray_avx512(const P7_OPROFILE *om, P7_BG *bg, float *arr);
    extern float p7_oprofile_FGetEmission_avx512(const P7_OPROFILE *, int, int);
    extern float p7_cdn_oprofile_FGetEmission_avx512(const P7_CDN_OPROFILE *, int, int);
    p7_oprofile_Create                      = p7_oprofile_Create_avx512;
    p7_oprofile_Destroy                     = p7_oprofile_Destroy_avx512;
    p7_oprofile_Clone                       = p7_oprofile_Clone_avx512;
    p7_oprofile_Convert                     = p7_oprofile_Convert_avx512;
    p7_oprofile_Convert_Log                 = p7_oprofile_Convert_Log_avx512;
    p7_oprofile_ReconfigLength              = p7_oprofile_ReconfigLength_avx512;
    p7_oprofile_ReconfigLength_Log          = p7_oprofile_ReconfigLength_Log_avx512;
    p7_oprofile_ReconfigMSVLength           = p7_oprofile_ReconfigMSVLength_avx512;
    p7_oprofile_ReconfigRestLength          = p7_oprofile_ReconfigRestLength_avx512;
    p7_oprofile_ReconfigMultihit            = p7_oprofile_ReconfigMultihit_avx512;
    p7_oprofile_ReconfigMultihit_Log        = p7_oprofile_ReconfigMultihit_Log_avx512;
    p7_oprofile_ReconfigUnihit              = p7_oprofile_ReconfigUnihit_avx512;
    p7_oprofile_ReconfigUnihit_Log          = p7_oprofile_ReconfigUnihit_Log_avx512;
    p7_oprofile_UpdateFwdEmissionScores     = p7_oprofile_UpdateFwdEmissionScores_avx512;
    p7_oprofile_UpdateVitEmissionScores     = p7_oprofile_UpdateVitEmissionScores_avx512;
    p7_oprofile_UpdateMSVEmissionScores     = p7_oprofile_UpdateMSVEmissionScores_avx512;
    p7_oprofile_Logify_fn                   = p7_oprofile_Logify_avx512;
    p7_oprofile_GetFwdTransitionArray_fn    = p7_oprofile_GetFwdTransitionArray_avx512;
    p7_oprofile_GetSSVEmissionScoreArray_fn = p7_oprofile_GetSSVEmissionScoreArray_avx512;
    p7_oprofile_GetFwdEmissionScoreArray_fn = p7_oprofile_GetFwdEmissionScoreArray_avx512;
    p7_oprofile_GetFwdEmissionArray_fn      = p7_oprofile_GetFwdEmissionArray_avx512;
    p7_oprofile_FGetEmission_fn             = p7_oprofile_FGetEmission_avx512;
    p7_cdn_oprofile_FGetEmission_fn         = p7_cdn_oprofile_FGetEmission_avx512;
  }
#endif
}


float
p7_cdn_oprofile_FGetEmission(const P7_CDN_OPROFILE *om_cdn, int k, int c)
{
  return (*p7_cdn_oprofile_FGetEmission_fn)(om_cdn, k, c);
}


/* Block management — ISA-independent */
P7_OM_BLOCK *
p7_oprofile_CreateBlock(int size)
{
  int          status;
  P7_OM_BLOCK *block = NULL;
  ESL_ALLOC(block, sizeof(P7_OM_BLOCK));
  block->count    = 0;
  block->listSize = 0;
  block->list     = NULL;
  ESL_ALLOC(block->list, sizeof(P7_OPROFILE *) * size);
  block->listSize = size;
  return block;
 ERROR:
  if (block != NULL) free(block);
  return NULL;
}

void
p7_oprofile_DestroyBlock(P7_OM_BLOCK *block)
{
  int i;
  if (block == NULL) return;
  if (block->list != NULL) {
    for (i = 0; i < block->count; i++)
      if (block->list[i] != NULL)
        (*p7_oprofile_Destroy)(block->list[i]);
    free(block->list);
  }
  free(block);
}
