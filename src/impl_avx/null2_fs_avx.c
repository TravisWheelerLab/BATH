/* Frameshift null2 model; AVX2 implementation.
 * Ported from null2_fs_sse.c with _avx suffix for runtime dispatch.
 *
 * Contents:
 *   1. p7_Null2_fs_ByExpectation_avx()
 */
#include "p7_config.h"

#ifdef eslENABLE_AVX

#include <stdlib.h>
#include <string.h>

#include <immintrin.h>  /* AVX2 */

#include "easel.h"
#include "esl_avx.h"
#include "esl_vectorops.h"

#include "bath.h"
#include "impl_avx.h"


/* Function:  p7_Null2_fs_ByExpectation_avx()
 *
 * Purpose:   AVX2 implementation of null2 estimation by expectation for
 *            the frameshift model. Uses the 8-cell FS layout posterior
 *            matrix <pp> (from p7_Decoding_Frameshift_avx()) and the
 *            frameshift profile <om_cdn> to fill <null2[0..Kp-1]>.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if <om_cdn->codon_lengths> is not 1, 3, or 5.
 */
int
p7_Null2_fs_ByExpectation_avx(const P7_CDN_OPROFILE *om_cdn, P7_OMX *pp, float *null2)
{
  int      Q    = p7O_NQF_AVX(om_cdn->M);
  int      Ld   = pp->L;
  float   *xmx  = pp->xmx;   /* enables use of XMXo(i,s) macro */
  int      i, q;

  /* Calculate expected # of times that each emitting state was used
   * in generating the Ld residues in this domain.
   * The 0 row in <pp> is used to hold these numbers.
   * We only need M_C0 (total match) and I; copy full row for simplicity.
   */
  memcpy(pp->dpf_avx[0], pp->dpf_avx[1], sizeof(__m256) * p7X_NSCELLS_FS * Q);
  XMXo(0, p7X_N) = XMXo(1, p7X_N);
  XMXo(0, p7X_C) = XMXo(1, p7X_C);  /* 0.0 */
  XMXo(0, p7X_J) = XMXo(1, p7X_J);  /* 0.0 */

  for (i = 2; i <= Ld; i++)
    {
      for (q = 0; q < Q; q++)
        {
          MMO_FS(pp->dpf_avx[0], q, p7X_FS_C0) = _mm256_add_ps(MMO_FS(pp->dpf_avx[i], q, p7X_FS_C0),
                                                                  MMO_FS(pp->dpf_avx[0], q, p7X_FS_C0));
          IMO_FS(pp->dpf_avx[0], q)             = _mm256_add_ps(IMO_FS(pp->dpf_avx[i], q),
                                                                  IMO_FS(pp->dpf_avx[0], q));
        }
      XMXo(0, p7X_N) += XMXo(i, p7X_N);
      XMXo(0, p7X_C) += XMXo(i, p7X_C);
      XMXo(0, p7X_J) += XMXo(i, p7X_J);
    }

  return p7_Null2_fs_FromCounts_avx(om_cdn, pp->dpf_avx[0], pp->xmx, null2);
}


/* Function:  p7_Null2_fs_FromCounts_avx()
 * Synopsis:  Frameshift null2 odds ratios from expected state usage.
 *
 * Purpose:   The second half of <p7_Null2_fs_ByExpectation_avx()>: from the
 *            posterior probabilities of M (C0) and I summed over the
 *            rows of an envelope (<cnt>, one row in the frameshift
 *            layout), and those of N, C and J (<cntx>, indexed by
 *            p7X_N etc.), calculate the null2 odds ratios into <null2>
 *            (<0..Kp-1>, caller allocated). <cnt> and <cntx> are
 *            overwritten.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if <om_cdn> has an unsupported number of codon lengths.
 */
int
p7_Null2_fs_FromCounts_avx(const P7_CDN_OPROFILE *om_cdn, __m256 *cnt, float *cntx, float *null2)
{
  int      M    = om_cdn->M;
  int      Q    = p7O_NQF_AVX(M);
  float    norm;
  float    nemit;   /* expected number of emissions in the envelope */
  __m256  *rp;
  __m256   sv;
  float    xfactor;
  int      amino_offset;
  int      q, x, k;
  union { __m256 v; float p[8]; } u;

  /* Determine the amino acid emission row offset in rfv_avx[] */
  if      (om_cdn->codon_lengths == 5) amino_offset = p7P_MAXCODONS5;
  else if (om_cdn->codon_lengths == 3) amino_offset = p7P_MAXCODONS3;
  else if (om_cdn->codon_lengths == 1) amino_offset = p7P_MAXCODONS1;
  else    ESL_EXCEPTION(eslEINVAL, "codon_lengths must be 1, 3, or 5");

  /* Convert those expected #'s to frequencies, to use as posterior weights.
   * Each emission ends at one nucleotide, so the expected #'s sum to the
   * expected number of emissions; it is summed over k = 1..M so that
   * stripe padding past M is not counted.
   */
  nemit = cntx[p7X_N] + cntx[p7X_C] + cntx[p7X_J];
  for (k = 1; k <= M; k++)
    {
      u.v = MMO_FS(cnt, (k-1) % Q, p7X_FS_C0); nemit += u.p[(k-1) / Q];
      u.v = IMO_FS(cnt, (k-1) % Q);            nemit += u.p[(k-1) / Q];
    }
  norm = 1.0f / nemit;
  sv   = _mm256_set1_ps(norm);
  for (q = 0; q < Q; q++)
    {
      MMO_FS(cnt, q, p7X_FS_C0) = _mm256_mul_ps(MMO_FS(cnt, q, p7X_FS_C0), sv);
      IMO_FS(cnt, q)             = _mm256_mul_ps(IMO_FS(cnt, q),             sv);
    }
  cntx[p7X_N] *= norm;
  cntx[p7X_C] *= norm;
  cntx[p7X_J] *= norm;

  /* Calculate null2's emission odds, by taking posterior weighted sum
   * over all emission vectors used in paths explaining the domain.
   * Amino acid emission odds are in rfv_avx[amino_offset + x].
   * Insert emission odds are implicitly 1.0.
   */
  xfactor = cntx[p7X_N] + cntx[p7X_C] + cntx[p7X_J];
  for (x = 0; x < om_cdn->abc->K; x++)
    {
      sv = _mm256_setzero_ps();
      rp = om_cdn->rfv_avx[amino_offset + x];
      for (q = 0; q < Q; q++)
        {
          sv = _mm256_add_ps(sv, _mm256_mul_ps(MMO_FS(cnt, q, p7X_FS_C0), *rp)); rp++;
          sv = _mm256_add_ps(sv, IMO_FS(cnt, q));  /* insert odds implicitly 1.0 */
        }
      null2[x] = 0.0f;
      esl_avx_hsum_ps(sv, &(null2[x]));
      null2[x] += xfactor;
    }

  /* make valid scores for all degeneracies, by averaging the odds ratios. */
  esl_abc_FAvgScVec(om_cdn->abc, null2);
  null2[om_cdn->abc->K]    = 1.0;        /* gap character    */
  null2[om_cdn->abc->Kp-2] = 1.0;        /* nonresidue "*"   */
  null2[om_cdn->abc->Kp-1] = 1.0;        /* missing data "~" */

  return eslOK;
}

#endif /* eslENABLE_AVX */
