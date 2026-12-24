/* p7_otprofile_avx.c — AVX2 (256-bit) P7_OTPROFILE lifecycle and conversion.
 *
 * Contents:
 *    1. P7_OTPROFILE AVX lifecycle.
 *    2. Conversion from a P7_PROFILE.
 */
#include "p7_config.h"

#ifdef eslENABLE_AVX

#include <stdint.h>

#include <immintrin.h>

#include "easel.h"
#include "esl_vectorops.h"

#include "bath.h"
#include "impl_avx.h"


/*****************************************************************
 * 1. P7_OTPROFILE AVX lifecycle.
 *****************************************************************/

/* Function:  p7_otprofile_Create_avx()
 * Synopsis:  Allocate a transposed SIMD profile, AVX2 layout.
 *
 * Purpose:   Allocate a <P7_OTPROFILE> for models of up to <allocM>
 *            positions in alphabet <abc>, with AVX2 emission tables.
 *            Its scores are set by p7_otprofile_Convert_avx(). The
 *            SSE tables are not allocated.
 *
 * Returns:   a pointer to the new profile.
 *
 * Throws:    <NULL> on allocation error, or if the alphabet has
 *            <p7OT_NX> or more residue codes.
 */
P7_OTPROFILE *
p7_otprofile_Create_avx(int allocM, const ESL_ALPHABET *abc)
{
  P7_OTPROFILE *otp = NULL;
  int           status;

  ESL_ALLOC(otp, sizeof(P7_OTPROFILE));
  otp->tsc         = NULL;
#ifdef eslENABLE_SSE
  otp->rfv         = NULL;
  otp->rfv_mem     = NULL;
#endif
  otp->rfv_avx     = NULL;
  otp->rfv_mem_avx = NULL;

  if (abc->Kp >= p7OT_NX) ESL_XEXCEPTION(eslEINVAL, "alphabet has %d residue codes; a transposed profile holds %d", abc->Kp, p7OT_NX - 1);

  ESL_ALLOC(otp->tsc,         sizeof(float)  * allocM * p7P_NTRANS);
  ESL_ALLOC(otp->rfv_mem_avx, sizeof(__m256) * (allocM+1) * p7P_NR * p7OT_NV_AVX + 31);
  otp->rfv_avx = (__m256 *) (((uintptr_t) otp->rfv_mem_avx + 31) & ~((uintptr_t) 31));

  otp->nj      = 0.;
  otp->islocal = FALSE;
  otp->allocM  = allocM;
  otp->M       = 0;
  otp->Kp      = abc->Kp;
  otp->abc     = abc;
  return otp;

 ERROR:
  p7_otprofile_Destroy_avx(otp);
  return NULL;
}


/* Function:  p7_otprofile_Destroy_avx()
 * Synopsis:  Free a transposed SIMD profile.
 *
 * Purpose:   Free a <P7_OTPROFILE> allocated by p7_otprofile_Create_avx().
 *            Safe to call on NULL.
 */
void
p7_otprofile_Destroy_avx(P7_OTPROFILE *otp)
{
  if (otp == NULL) return;
  if (otp->tsc         != NULL) free(otp->tsc);
  if (otp->rfv_mem_avx != NULL) free(otp->rfv_mem_avx);
  free(otp);
}


/*****************************************************************
 * 2. Conversion from a P7_PROFILE.
 *****************************************************************/

/* Function:  p7_otprofile_Convert_avx()
 * Synopsis:  Fill a transposed SIMD profile from a configured profile.
 *
 * Purpose:   Copy the transitions of the configured profile <gm> into
 *            <otp>, and its match and insert scores into row k's
 *            tables, with -infinity past the last residue code. Set the
 *            special states for hops (p7_otprofile_ReconfigHop()).
 *            Segments are local if <gm> is in a local mode. The special
 *            states of <gm> are not used.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEINVAL> if <otp> is too small for <gm> or uses another
 *            alphabet.
 */
int
p7_otprofile_Convert_avx(const P7_PROFILE *gm, P7_OTPROFILE *otp)
{
  float *mtab;
  float *itab;
  int    k;
  int    x;

  if (gm->M > otp->allocM)     ESL_EXCEPTION(eslEINVAL, "transposed profile too small: allocM %d < M %d", otp->allocM, gm->M);
  if (gm->abc->Kp != otp->Kp)  ESL_EXCEPTION(eslEINVAL, "profile and transposed profile alphabets differ");

  otp->M       = gm->M;
  otp->islocal = p7_profile_IsLocal(gm);

  esl_vec_FCopy(gm->tsc, gm->M * p7P_NTRANS, otp->tsc);

  for (k = 0; k <= gm->M; k++)
    {
      mtab = (float *) (otp->rfv_avx + (k * p7P_NR + p7P_MSC) * p7OT_NV_AVX);
      itab = (float *) (otp->rfv_avx + (k * p7P_NR + p7P_ISC) * p7OT_NV_AVX);

      for (x = 0; x < otp->Kp; x++)
        {
          mtab[x] = p7P_MSC(gm, k, x);
          itab[x] = p7P_ISC(gm, k, x);
        }
      for (x = otp->Kp; x < p7OT_NX; x++)
        mtab[x] = itab[x] = -eslINFINITY;
    }

  return p7_otprofile_ReconfigHop(otp);
}

#endif /* eslENABLE_AVX */
