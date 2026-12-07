/* p7_cdn_oprofile_avx.c — AVX2 (256-bit) implementations of P7_CDN_OPROFILE management.
 *
 * Ported from p7_cdn_oprofile_sse.c with:
 *   - Public function names suffixed with _avx
 *   - __m128 / p7O_NQF / allocQ4 / rfv/tfv/rfv_mem/tfv_mem
 *       → __m256 / p7O_NQF_AVX / allocQ4_avx / rfv_avx/tfv_avx/rfv_mem_avx/tfv_mem_avx
 *   - 4-lane union → 8-lane union
 *   - esl_sse_expf/logf → local avx_expf/avx_logf helpers
 *   - Memory alignment padding +15/~0xf → +31/~0x1f (32-byte AVX alignment)
 *   - sizeof(__m128) → sizeof(__m256)
 */
#include "p7_config.h"

#ifdef eslENABLE_AVX

#include <stdio.h>
#include <string.h>
#include <math.h>

#include <immintrin.h>

#include "easel.h"
#include "esl_random.h"
#include "esl_sse.h"       /* esl_sse_expf / esl_sse_logf used by avx helpers */
#include "esl_avx.h"
#include "esl_vectorops.h"

#include "bath.h"
#include "impl_avx.h"

/* Forward declarations of internal static helpers */
static int fs_fb_conversion    (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn);
static int fs_fb_conversion_log(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn);

/* exp/log on __m256: apply esl_sse_expf/logf to the two 128-bit halves */
static inline __m256
avx_expf(__m256 v)
{
  __m128 lo = esl_sse_expf(_mm256_castps256_ps128(v));
  __m128 hi = esl_sse_expf(_mm256_extractf128_ps(v, 1));
  return _mm256_set_m128(hi, lo);
}

static inline __m256
avx_logf(__m256 v)
{
  __m128 lo = esl_sse_logf(_mm256_castps256_ps128(v));
  __m128 hi = esl_sse_logf(_mm256_extractf128_ps(v, 1));
  return _mm256_set_m128(hi, lo);
}


/*****************************************************************
 * 1. P7_CDN_OPROFILE: allocation, initialization, destruction.
 *****************************************************************/

/* Function:  p7_cdn_oprofile_Create_avx()
 * Synopsis:  Allocate an optimized frameshift profile structure (AVX2).
 */
P7_CDN_OPROFILE *
p7_cdn_oprofile_Create_avx(int allocM, const ESL_ALPHABET *abc, int codon_lengths)
{
  int             status;
  P7_CDN_OPROFILE *om_cdn = NULL;
  int             nqf;
  int             ncodon_rows;
  int             c;

  if      (codon_lengths == 1) ncodon_rows = p7P_MAXCODONS1 + abc->Kp;
  else if (codon_lengths == 3) ncodon_rows = p7P_MAXCODONS3 + abc->Kp;
  else if (codon_lengths == 5) ncodon_rows = p7P_MAXCODONS5 + abc->Kp;
  else    ESL_XEXCEPTION(eslEINVAL, "codon_lengths must be 1, 3 or 5");

  nqf = p7O_NQF_AVX(allocM);

  ESL_ALLOC(om_cdn, sizeof(P7_CDN_OPROFILE));

  /* SSE fields — not used on the AVX path */
  om_cdn->rfv_mem = NULL;
  om_cdn->tfv_mem = NULL;
  om_cdn->rfv     = NULL;
  om_cdn->tfv     = NULL;
  om_cdn->allocQ4 = 0;

  /* AVX fields */
  om_cdn->rfv_mem_avx = NULL;
  om_cdn->tfv_mem_avx = NULL;
  om_cdn->rfv_avx     = NULL;
  om_cdn->tfv_avx     = NULL;
  om_cdn->allocQ4_avx = 0;

#ifdef eslENABLE_AVX512
  om_cdn->rfv_mem_avx512 = NULL;
  om_cdn->tfv_mem_avx512 = NULL;
  om_cdn->rfv_avx512     = NULL;
  om_cdn->tfv_avx512     = NULL;
  om_cdn->allocQ4_avx512 = 0;
#endif

  om_cdn->clone = 0;

  /* Raw memory (+31 bytes for manual 32-byte alignment) */
  ESL_ALLOC(om_cdn->rfv_mem_avx, sizeof(__m256) * nqf * ncodon_rows + 31);
  ESL_ALLOC(om_cdn->tfv_mem_avx, sizeof(__m256) * nqf * p7O_NTRANS  + 31);

  /* Pointer array: one __m256 * per emission row */
  ESL_ALLOC(om_cdn->rfv_avx, sizeof(__m256 *) * ncodon_rows);

  /* Align to 32-byte boundaries */
  om_cdn->rfv_avx[0] = (__m256 *) (((unsigned long int) om_cdn->rfv_mem_avx + 31) & (~0x1f));
  om_cdn->tfv_avx    = (__m256 *) (((unsigned long int) om_cdn->tfv_mem_avx + 31) & (~0x1f));

  /* Set remaining row pointers */
  for (c = 1; c < ncodon_rows; c++)
    om_cdn->rfv_avx[c] = om_cdn->rfv_avx[0] + (c * nqf);

  om_cdn->allocQ4_avx = nqf;

  /* Frameshift-specific initializations */
  om_cdn->codon_lengths = codon_lengths;
  om_cdn->fsprob        = 0.0f;

  for (c = 0; c < p7_NOFFSETS; c++) om_cdn->offs[c]    = -1;
  for (c = 0; c < p7_NEVPARAM; c++) om_cdn->evparam[c] = p7_EVPARAM_UNSET;
  for (c = 0; c < p7_NCUTOFFS; c++) om_cdn->cutoff[c]  = p7_CUTOFF_UNSET;
  for (c = 0; c < p7_MAXABET;  c++) om_cdn->compo[c]   = p7_COMPO_UNSET;

  om_cdn->name = NULL;
  om_cdn->acc  = NULL;
  om_cdn->desc = NULL;

  ESL_ALLOC(om_cdn->rf,        sizeof(char) * (allocM + 2));
  ESL_ALLOC(om_cdn->mm,        sizeof(char) * (allocM + 2));
  ESL_ALLOC(om_cdn->cs,        sizeof(char) * (allocM + 2));
  ESL_ALLOC(om_cdn->consensus, sizeof(char) * (allocM + 2));
  memset(om_cdn->rf,        '\0', sizeof(char) * (allocM + 2));
  memset(om_cdn->mm,        '\0', sizeof(char) * (allocM + 2));
  memset(om_cdn->cs,        '\0', sizeof(char) * (allocM + 2));
  memset(om_cdn->consensus, '\0', sizeof(char) * (allocM + 2));

  om_cdn->abc        = abc;
  om_cdn->L          = 0;
  om_cdn->M          = 0;
  om_cdn->max_length = -1;
  om_cdn->allocM     = allocM;
  om_cdn->mode       = p7_NO_MODE;
  om_cdn->nj         = 0.0f;
  return om_cdn;

 ERROR:
  p7_cdn_oprofile_Destroy_avx(om_cdn);
  return NULL;
}


/* Function:  p7_cdn_oprofile_Destroy_avx()
 * Synopsis:  Free an optimized frameshift profile (AVX fields only).
 */
void
p7_cdn_oprofile_Destroy_avx(P7_CDN_OPROFILE *om_cdn)
{
  if (om_cdn == NULL) return;
  if (om_cdn->clone == 0)
    {
      if (om_cdn->rfv_mem_avx != NULL) free(om_cdn->rfv_mem_avx);
      if (om_cdn->tfv_mem_avx != NULL) free(om_cdn->tfv_mem_avx);
      if (om_cdn->rfv_avx     != NULL) free(om_cdn->rfv_avx);
      if (om_cdn->name        != NULL) free(om_cdn->name);
      if (om_cdn->acc         != NULL) free(om_cdn->acc);
      if (om_cdn->desc        != NULL) free(om_cdn->desc);
      if (om_cdn->rf          != NULL) free(om_cdn->rf);
      if (om_cdn->mm          != NULL) free(om_cdn->mm);
      if (om_cdn->cs          != NULL) free(om_cdn->cs);
      if (om_cdn->consensus   != NULL) free(om_cdn->consensus);
    }
  free(om_cdn);
}


/* Function:  p7_cdn_oprofile_Clone_avx()
 * Synopsis:  Shallow clone for multithreading (AVX2).
 */
P7_CDN_OPROFILE *
p7_cdn_oprofile_Clone_avx(const P7_CDN_OPROFILE *om_cdn)
{
  int             status;
  P7_CDN_OPROFILE *om2 = NULL;

  ESL_ALLOC(om2, sizeof(P7_CDN_OPROFILE));
  memcpy(om2, om_cdn, sizeof(P7_CDN_OPROFILE));
  om2->clone = 1;
  return om2;

 ERROR:
  p7_cdn_oprofile_Destroy_avx(om2);
  return NULL;
}


/*****************************************************************
 * 2. Conversion from P7_CDN_PROFILE to P7_CDN_OPROFILE (AVX2).
 *****************************************************************/

static int
fs_fb_conversion(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn)
{
  int   M  = gm_cdn->M;
  int   nq = p7O_NQF_AVX(M);
  int   ncodon_rows;
  int   c, q, k, kb, z, t, tg, j;
  union { __m256 v; float x[8]; } tmp;

  if (nq > om_cdn->allocQ4_avx) ESL_EXCEPTION(eslEINVAL, "optimized profile is too small to hold conversion");

  if      (om_cdn->codon_lengths == 1) ncodon_rows = p7P_MAXCODONS1 + gm_cdn->abc->Kp;
  else if (om_cdn->codon_lengths == 3) ncodon_rows = p7P_MAXCODONS3 + gm_cdn->abc->Kp;
  else if (om_cdn->codon_lengths == 5) ncodon_rows = p7P_MAXCODONS5 + gm_cdn->abc->Kp;
  else ESL_EXCEPTION(eslEINVAL, "codon_lengths must be 1, 3, or 5");

  /* Striped match emission scores: odds ratios */
  for (c = 0; c < ncodon_rows; c++)
    for (k = 1, q = 0; q < nq; q++, k++) {
      for (z = 0; z < 8; z++) tmp.x[z] = (k + z*nq <= M) ? gm_cdn->rsc[c][k + z*nq] : -eslINFINITY;
      om_cdn->rfv_avx[c][q] = avx_expf(tmp.v);
    }

  /* Transition scores (all but DD) */
  for (j = 0, k = 1, q = 0; q < nq; q++, k++) {
    for (t = p7O_BM; t <= p7O_II; t++) {
      switch (t) {
      case p7O_BM: tg = p7P_BM; kb = k-1; break;
      case p7O_MM: tg = p7P_MM; kb = k-1; break;
      case p7O_IM: tg = p7P_IM; kb = k-1; break;
      case p7O_DM: tg = p7P_DM; kb = k-1; break;
      case p7O_MD: tg = p7P_MD; kb = k;   break;
      case p7O_MI: tg = p7P_MI; kb = k;   break;
      case p7O_II: tg = p7P_II; kb = k;   break;
      default:     tg = 0;      kb = k;   break;
      }
      for (z = 0; z < 8; z++) tmp.x[z] = (kb + z*nq < M) ? p7P_TSC(gm_cdn, kb + z*nq, tg) : -eslINFINITY;
      om_cdn->tfv_avx[j++] = avx_expf(tmp.v);
    }
  }

  /* DD transitions */
  for (k = 1, q = 0; q < nq; q++, k++) {
    for (z = 0; z < 8; z++) tmp.x[z] = (k + z*nq < M) ? p7P_TSC(gm_cdn, k + z*nq, p7P_DD) : -eslINFINITY;
    om_cdn->tfv_avx[j++] = avx_expf(tmp.v);
  }

  /* Special state (ENJC) transition costs: pspace odds ratios */
  om_cdn->xf[p7O_E][p7O_LOOP] = expf(gm_cdn->xsc[p7P_E][p7P_LOOP]);
  om_cdn->xf[p7O_E][p7O_MOVE] = expf(gm_cdn->xsc[p7P_E][p7P_MOVE]);
  om_cdn->xf[p7O_N][p7O_LOOP] = expf(gm_cdn->xsc[p7P_N][p7P_LOOP]);
  om_cdn->xf[p7O_N][p7O_MOVE] = expf(gm_cdn->xsc[p7P_N][p7P_MOVE]);
  om_cdn->xf[p7O_C][p7O_LOOP] = expf(gm_cdn->xsc[p7P_C][p7P_LOOP]);
  om_cdn->xf[p7O_C][p7O_MOVE] = expf(gm_cdn->xsc[p7P_C][p7P_MOVE]);
  om_cdn->xf[p7O_J][p7O_LOOP] = expf(gm_cdn->xsc[p7P_J][p7P_LOOP]);
  om_cdn->xf[p7O_J][p7O_MOVE] = expf(gm_cdn->xsc[p7P_J][p7P_MOVE]);
  return eslOK;
}

static int
fs_fb_conversion_log(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn)
{
  int   M  = gm_cdn->M;
  int   nq = p7O_NQF_AVX(M);
  int   ncodon_rows;
  int   c, q, k, kb, z, t, tg, j;
  union { __m256 v; float x[8]; } tmp;

  if (nq > om_cdn->allocQ4_avx) ESL_EXCEPTION(eslEINVAL, "optimized profile is too small to hold conversion");

  if      (om_cdn->codon_lengths == 1) ncodon_rows = p7P_MAXCODONS1 + gm_cdn->abc->Kp;
  else if (om_cdn->codon_lengths == 3) ncodon_rows = p7P_MAXCODONS3 + gm_cdn->abc->Kp;
  else if (om_cdn->codon_lengths == 5) ncodon_rows = p7P_MAXCODONS5 + gm_cdn->abc->Kp;
  else ESL_EXCEPTION(eslEINVAL, "codon_lengths must be 1, 3, or 5");

  /* Striped match emission scores in log-space: copy directly */
  for (c = 0; c < ncodon_rows; c++)
    for (k = 1, q = 0; q < nq; q++, k++) {
      for (z = 0; z < 8; z++) tmp.x[z] = (k + z*nq <= M) ? gm_cdn->rsc[c][k + z*nq] : -eslINFINITY;
      om_cdn->rfv_avx[c][q] = tmp.v;
    }

  /* Transition scores in log-space */
  for (j = 0, k = 1, q = 0; q < nq; q++, k++) {
    for (t = p7O_BM; t <= p7O_II; t++) {
      switch (t) {
      case p7O_BM: tg = p7P_BM; kb = k-1; break;
      case p7O_MM: tg = p7P_MM; kb = k-1; break;
      case p7O_IM: tg = p7P_IM; kb = k-1; break;
      case p7O_DM: tg = p7P_DM; kb = k-1; break;
      case p7O_MD: tg = p7P_MD; kb = k;   break;
      case p7O_MI: tg = p7P_MI; kb = k;   break;
      case p7O_II: tg = p7P_II; kb = k;   break;
      default:     tg = 0;      kb = k;   break;
      }
      for (z = 0; z < 8; z++) tmp.x[z] = (kb + z*nq < M) ? p7P_TSC(gm_cdn, kb + z*nq, tg) : -eslINFINITY;
      om_cdn->tfv_avx[j++] = tmp.v;
    }
  }

  /* DD transitions in log-space */
  for (k = 1, q = 0; q < nq; q++, k++) {
    for (z = 0; z < 8; z++) tmp.x[z] = (k + z*nq < M) ? p7P_TSC(gm_cdn, k + z*nq, p7P_DD) : -eslINFINITY;
    om_cdn->tfv_avx[j++] = tmp.v;
  }

  /* Special state transitions in log-space */
  om_cdn->xf[p7O_E][p7O_LOOP] = gm_cdn->xsc[p7P_E][p7P_LOOP];
  om_cdn->xf[p7O_E][p7O_MOVE] = gm_cdn->xsc[p7P_E][p7P_MOVE];
  om_cdn->xf[p7O_N][p7O_LOOP] = gm_cdn->xsc[p7P_N][p7P_LOOP];
  om_cdn->xf[p7O_N][p7O_MOVE] = gm_cdn->xsc[p7P_N][p7P_MOVE];
  om_cdn->xf[p7O_C][p7O_LOOP] = gm_cdn->xsc[p7P_C][p7P_LOOP];
  om_cdn->xf[p7O_C][p7O_MOVE] = gm_cdn->xsc[p7P_C][p7P_MOVE];
  om_cdn->xf[p7O_J][p7O_LOOP] = gm_cdn->xsc[p7P_J][p7P_LOOP];
  om_cdn->xf[p7O_J][p7O_MOVE] = gm_cdn->xsc[p7P_J][p7P_MOVE];
  return eslOK;
}


/* Function:  p7_cdn_oprofile_Convert_avx()
 */
int
p7_cdn_oprofile_Convert_avx(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn)
{
  int status, z;

  if (gm_cdn->abc->type != om_cdn->abc->type) ESL_EXCEPTION(eslEINVAL, "alphabets don't match");
  if (gm_cdn->M         >  om_cdn->allocM)    ESL_EXCEPTION(eslEINVAL, "optimized profile is too small");

  om_cdn->mode          = gm_cdn->mode;
  om_cdn->L             = gm_cdn->L;
  om_cdn->M             = gm_cdn->M;
  om_cdn->nj            = gm_cdn->nj;
  om_cdn->max_length    = gm_cdn->max_length;
  om_cdn->codon_lengths = gm_cdn->codon_lengths;
  om_cdn->fsprob        = gm_cdn->fsprob;

  if ((status = fs_fb_conversion(gm_cdn, om_cdn)) != eslOK) return status;

  if (om_cdn->name != NULL) free(om_cdn->name);
  if (om_cdn->acc  != NULL) free(om_cdn->acc);
  if (om_cdn->desc != NULL) free(om_cdn->desc);
  if ((status = esl_strdup(gm_cdn->name, -1, &om_cdn->name)) != eslOK) goto ERROR;
  if ((status = esl_strdup(gm_cdn->acc,  -1, &om_cdn->acc))  != eslOK) goto ERROR;
  if ((status = esl_strdup(gm_cdn->desc, -1, &om_cdn->desc)) != eslOK) goto ERROR;
  strcpy(om_cdn->rf,        gm_cdn->rf);
  strcpy(om_cdn->mm,        gm_cdn->mm);
  strcpy(om_cdn->cs,        gm_cdn->cs);
  strcpy(om_cdn->consensus, gm_cdn->consensus);
  for (z = 0; z < p7_NEVPARAM; z++) om_cdn->evparam[z] = gm_cdn->evparam[z];
  for (z = 0; z < p7_NCUTOFFS; z++) om_cdn->cutoff[z]  = gm_cdn->cutoff[z];
  for (z = 0; z < p7_MAXABET;  z++) om_cdn->compo[z]   = gm_cdn->compo[z];
  return eslOK;

 ERROR:
  return status;
}


/* Function:  p7_cdn_oprofile_Convert_Log_avx()
 */
int
p7_cdn_oprofile_Convert_Log_avx(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn)
{
  int status, z;

  if (gm_cdn->abc->type != om_cdn->abc->type) ESL_EXCEPTION(eslEINVAL, "alphabets don't match");
  if (gm_cdn->M         >  om_cdn->allocM)    ESL_EXCEPTION(eslEINVAL, "optimized profile is too small");

  om_cdn->mode          = gm_cdn->mode;
  om_cdn->L             = gm_cdn->L;
  om_cdn->M             = gm_cdn->M;
  om_cdn->nj            = gm_cdn->nj;
  om_cdn->max_length    = gm_cdn->max_length;
  om_cdn->codon_lengths = gm_cdn->codon_lengths;
  om_cdn->fsprob        = gm_cdn->fsprob;

  if ((status = fs_fb_conversion_log(gm_cdn, om_cdn)) != eslOK) return status;

  if (om_cdn->name != NULL) free(om_cdn->name);
  if (om_cdn->acc  != NULL) free(om_cdn->acc);
  if (om_cdn->desc != NULL) free(om_cdn->desc);
  if ((status = esl_strdup(gm_cdn->name, -1, &om_cdn->name)) != eslOK) goto ERROR;
  if ((status = esl_strdup(gm_cdn->acc,  -1, &om_cdn->acc))  != eslOK) goto ERROR;
  if ((status = esl_strdup(gm_cdn->desc, -1, &om_cdn->desc)) != eslOK) goto ERROR;
  strcpy(om_cdn->rf,        gm_cdn->rf);
  strcpy(om_cdn->mm,        gm_cdn->mm);
  strcpy(om_cdn->cs,        gm_cdn->cs);
  strcpy(om_cdn->consensus, gm_cdn->consensus);
  for (z = 0; z < p7_NEVPARAM; z++) om_cdn->evparam[z] = gm_cdn->evparam[z];
  for (z = 0; z < p7_NCUTOFFS; z++) om_cdn->cutoff[z]  = gm_cdn->cutoff[z];
  for (z = 0; z < p7_MAXABET;  z++) om_cdn->compo[z]   = gm_cdn->compo[z];
  return eslOK;

 ERROR:
  return status;
}


/* Function:  p7_cdn_oprofile_SubConvert_Log_avx()
 */
int
p7_cdn_oprofile_SubConvert_Log_avx(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn, int k_start, int k_end)
{
  int   Mp = k_end - k_start + 1;
  int   nq = p7O_NQF_AVX(Mp);
  int   ncodon_rows;
  int   c, q, k, kb, z, t, tg, j;
  union { __m256 v; float x[8]; } tmp;

  if (nq > om_cdn->allocQ4_avx) ESL_EXCEPTION(eslEINVAL, "optimized profile is too small to hold sub-region");

  if      (om_cdn->codon_lengths == 1) ncodon_rows = p7P_MAXCODONS1 + gm_cdn->abc->Kp;
  else if (om_cdn->codon_lengths == 3) ncodon_rows = p7P_MAXCODONS3 + gm_cdn->abc->Kp;
  else if (om_cdn->codon_lengths == 5) ncodon_rows = p7P_MAXCODONS5 + gm_cdn->abc->Kp;
  else ESL_EXCEPTION(eslEINVAL, "codon_lengths must be 1, 3, or 5");

  /* Re-stripe emission scores for sub-region */
  for (c = 0; c < ncodon_rows; c++)
    for (k = 1, q = 0; q < nq; q++, k++) {
      for (z = 0; z < 8; z++)
        tmp.x[z] = (k + z*nq <= Mp) ? gm_cdn->rsc[c][k_start - 1 + k + z*nq] : -eslINFINITY;
      om_cdn->rfv_avx[c][q] = tmp.v;
    }

  /* Re-stripe transition scores */
  for (j = 0, k = 1, q = 0; q < nq; q++, k++) {
    for (t = p7O_BM; t <= p7O_II; t++) {
      switch (t) {
      case p7O_BM: tg = p7P_BM; kb = k-1; break;
      case p7O_MM: tg = p7P_MM; kb = k-1; break;
      case p7O_IM: tg = p7P_IM; kb = k-1; break;
      case p7O_DM: tg = p7P_DM; kb = k-1; break;
      case p7O_MD: tg = p7P_MD; kb = k;   break;
      case p7O_MI: tg = p7P_MI; kb = k;   break;
      case p7O_II: tg = p7P_II; kb = k;   break;
      default:     tg = 0;      kb = k;   break;
      }
      for (z = 0; z < 8; z++)
        tmp.x[z] = (kb + z*nq < Mp) ? p7P_TSC(gm_cdn, k_start - 1 + kb + z*nq, tg) : -eslINFINITY;
      om_cdn->tfv_avx[j++] = tmp.v;
    }
  }

  /* DD transitions */
  for (k = 1, q = 0; q < nq; q++, k++) {
    for (z = 0; z < 8; z++)
      tmp.x[z] = (k + z*nq < Mp) ? p7P_TSC(gm_cdn, k_start - 1 + k + z*nq, p7P_DD) : -eslINFINITY;
    om_cdn->tfv_avx[j++] = tmp.v;
  }

  om_cdn->M = Mp;

  om_cdn->xf[p7O_E][p7O_LOOP] = gm_cdn->xsc[p7P_E][p7P_LOOP];
  om_cdn->xf[p7O_E][p7O_MOVE] = gm_cdn->xsc[p7P_E][p7P_MOVE];

  return eslOK;
}


/*****************************************************************
 * 3. Reconfig functions (AVX2).
 *****************************************************************/

int
p7_cdn_oprofile_ReconfigLength_avx(P7_CDN_OPROFILE *om_cdn, int L)
{
  float pmove = (2.0f + om_cdn->nj) / ((float)L + 2.0f + om_cdn->nj);
  float ploop = 1.0f - pmove;

  om_cdn->xf[p7O_N][p7O_LOOP] = om_cdn->xf[p7O_C][p7O_LOOP] = om_cdn->xf[p7O_J][p7O_LOOP] = ploop;
  om_cdn->xf[p7O_N][p7O_MOVE] = om_cdn->xf[p7O_C][p7O_MOVE] = om_cdn->xf[p7O_J][p7O_MOVE] = pmove;

  om_cdn->L = L;
  return eslOK;
}

int
p7_cdn_oprofile_ReconfigLength_Log_avx(P7_CDN_OPROFILE *om_cdn, int L)
{
  float pmove = (2.0f + om_cdn->nj) / ((float)L + 2.0f + om_cdn->nj);
  float ploop = 1.0f - pmove;

  om_cdn->xf[p7O_N][p7O_LOOP] = om_cdn->xf[p7O_C][p7O_LOOP] = om_cdn->xf[p7O_J][p7O_LOOP] = logf(ploop);
  om_cdn->xf[p7O_N][p7O_MOVE] = om_cdn->xf[p7O_C][p7O_MOVE] = om_cdn->xf[p7O_J][p7O_MOVE] = logf(pmove);

  om_cdn->L = L;
  return eslOK;
}

int
p7_cdn_oprofile_ReconfigMultihit_avx(P7_CDN_OPROFILE *om_cdn, int L)
{
  om_cdn->xf[p7O_E][p7O_MOVE] = 0.5f;
  om_cdn->xf[p7O_E][p7O_LOOP] = 0.5f;
  om_cdn->nj = 1.0f;
  return p7_cdn_oprofile_ReconfigLength_avx(om_cdn, L);
}

int
p7_cdn_oprofile_ReconfigUnihit_avx(P7_CDN_OPROFILE *om_cdn, int L)
{
  om_cdn->xf[p7O_E][p7O_MOVE] = 1.0f;
  om_cdn->xf[p7O_E][p7O_LOOP] = 0.0f;
  om_cdn->nj = 0.0f;
  return p7_cdn_oprofile_ReconfigLength_avx(om_cdn, L);
}


/*****************************************************************
 * 4. Logify (AVX2).
 *****************************************************************/

int
p7_cdn_oprofile_Logify_avx(P7_CDN_OPROFILE *om_cdn)
{
  int Q = p7O_NQF_AVX(om_cdn->M);
  int ncodon_rows;
  int c, j, s, t;

  if      (om_cdn->codon_lengths == 1) ncodon_rows = p7P_MAXCODONS1 + om_cdn->abc->Kp;
  else if (om_cdn->codon_lengths == 3) ncodon_rows = p7P_MAXCODONS3 + om_cdn->abc->Kp;
  else if (om_cdn->codon_lengths == 5) ncodon_rows = p7P_MAXCODONS5 + om_cdn->abc->Kp;
  else ESL_EXCEPTION(eslEINVAL, "codon_lengths must be 1, 3, or 5");

  for (c = 0; c < ncodon_rows; c++)
    for (j = 0; j < Q; j++)
      om_cdn->rfv_avx[c][j] = avx_logf(om_cdn->rfv_avx[c][j]);

  for (j = 0; j < p7O_NTRANS * Q; j++)
    om_cdn->tfv_avx[j] = avx_logf(om_cdn->tfv_avx[j]);

  for (s = 0; s < p7O_NXSTATES; s++)
    for (t = 0; t < p7O_NXTRANS; t++)
      om_cdn->xf[s][t] = logf(om_cdn->xf[s][t]);

  /* om_cdn->fsprob is already log-odds; leave unchanged. */
  return eslOK;
}

#endif /* eslENABLE_AVX */
