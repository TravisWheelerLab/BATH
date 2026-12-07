/* "null2" frameshift model, biased composition correction; NEON implementations.
 *
 * Contents:
 *   1. Null2 estimation algorithms.
 *   2. Benchmark driver.
 *   3. Unit tests.
 *   4. Test driver.
 *
 */
#include "p7_config.h"

#include <stdlib.h>
#include <string.h>

#include <arm_neon.h>

#include "easel.h"
#include "esl_neon.h"
#include "esl_vectorops.h"

#include "bath.h"
#include "impl_neon.h"

/*****************************************************************
 * 1. Null2 estimation algorithms.
 *****************************************************************/

/* Function:  p7_Null2_fs_ByExpectation()
 * Synopsis:  Calculate null2 model from posterior probabilities; frameshift NEON version.
 *
 * Purpose:   Identical to <p7_GNull2_fs_ByExpectation()> except that
 *            <om_cdn>, <pp> are NEON optimized versions of the frameshift
 *            profile and the residue posterior probability matrix. See
 *            <p7_GNull2_fs_ByExpectation()> documentation.
 *
 *            The posterior matrix <pp> must have been computed by
 *            <p7_Decoding_Frameshift()> and uses the 8-cell FS
 *            layout (p7X_NSCELLS_FS=8: D, I, M_C0..M_C5 per stripe).
 *            Only the M_C0 (total match) and I cells are used here.
 *
 * Args:      om_cdn - frameshift optimized profile
 *            pp    - posterior prob matrix (FS full-matrix layout, 8-cell)
 *            null2 - RETURN: null2 odds ratios per residue; <0..Kp-1>; caller allocated space
 *
 * Returns:   <eslOK> on success. The 0 row of <pp> has been used as
 *            temp space, and contains expected per-state frequencies
 *            on return.
 *
 * Throws:    <eslEINVAL> if <om_cdn->codon_lengths> is not 1, 3, or 5.
 */
int
p7_Null2_fs_ByExpectation(const P7_CDN_OPROFILE *om_cdn, P7_OMX *pp, float *null2)
{
  int      Q    = p7O_NQF(om_cdn->M);
  int      Ld   = pp->L;
  float   *xmx  = pp->xmx;   /* enables use of XMXo(i,s) macro */
  int      i, q;

  /* Calculate expected # of times that each emitting state was used
   * in generating the Ld residues in this domain.
   * The 0 row in <pp> is used to hold these numbers.
   * We only need M_C0 (total match) and I; copy full row for simplicity.
   */
  memcpy(pp->dpf[0], pp->dpf[1], sizeof(float32x4_t) * p7X_NSCELLS_FS * Q);
  XMXo(0, p7X_N) = XMXo(1, p7X_N);
  XMXo(0, p7X_C) = XMXo(1, p7X_C);  /* 0.0 */
  XMXo(0, p7X_J) = XMXo(1, p7X_J);  /* 0.0 */

  for (i = 2; i <= Ld; i++)
    {
      for (q = 0; q < Q; q++)
        {
          MMO_FS(pp->dpf[0], q, p7X_FS_C0) = vaddq_f32(MMO_FS(pp->dpf[i], q, p7X_FS_C0),
                                                         MMO_FS(pp->dpf[0], q, p7X_FS_C0));
          IMO_FS(pp->dpf[0], q)             = vaddq_f32(IMO_FS(pp->dpf[i], q),
                                                         IMO_FS(pp->dpf[0], q));
        }
      XMXo(0, p7X_N) += XMXo(i, p7X_N);
      XMXo(0, p7X_C) += XMXo(i, p7X_C);
      XMXo(0, p7X_J) += XMXo(i, p7X_J);
    }

  return p7_Null2_fs_FromCounts(om_cdn, pp->dpf[0], pp->xmx, null2);
}


/* Function:  p7_Null2_fs_FromCounts()
 * Synopsis:  Frameshift null2 odds ratios from expected state usage.
 *
 * Purpose:   The second half of <p7_Null2_fs_ByExpectation()>: from the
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
p7_Null2_fs_FromCounts(const P7_CDN_OPROFILE *om_cdn, float32x4_t *cnt, float *cntx, float *null2)
{
  int           M    = om_cdn->M;
  int           Q    = p7O_NQF(M);
  float         norm;
  float         nemit;   /* expected number of emissions in the envelope */
  float32x4_t  *rp;
  float32x4_t   sv;
  float         xfactor;
  int           amino_offset;
  int           q, x, k;
  union { float32x4_t v; float p[4]; } u;

  /* Determine the amino acid emission row offset in rfv[] */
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
  sv   = vmovq_n_f32(norm);
  for (q = 0; q < Q; q++)
    {
      MMO_FS(cnt, q, p7X_FS_C0) = vmulq_f32(MMO_FS(cnt, q, p7X_FS_C0), sv);
      IMO_FS(cnt, q)             = vmulq_f32(IMO_FS(cnt, q),             sv);
    }
  cntx[p7X_N] *= norm;
  cntx[p7X_C] *= norm;
  cntx[p7X_J] *= norm;

  /* Calculate null2's emission odds, by taking posterior weighted sum
   * over all emission vectors used in paths explaining the domain.
   * Amino acid emission odds are in rfv[amino_offset + x].
   * Insert emission odds are implicitly 1.0.
   */
  xfactor = cntx[p7X_N] + cntx[p7X_C] + cntx[p7X_J];
  for (x = 0; x < om_cdn->abc->K; x++)
    {
      sv = vdupq_n_f32(0.0f);
      rp = om_cdn->rfv[amino_offset + x];
      for (q = 0; q < Q; q++)
        {
          sv = vaddq_f32(sv, vmulq_f32(MMO_FS(cnt, q, p7X_FS_C0), *rp)); rp++;
          sv = vaddq_f32(sv, IMO_FS(cnt, q));  /* insert odds implicitly 1.0 */
        }
      esl_neon_hsum_float((esl_neon_128f_t){ .f32x4 = sv }, &(null2[x]));
      null2[x] += xfactor;
    }
  /* now null2[x] = \frac{f_d(x)}{f_0(x)} for all x in alphabet,
   * 0..K-1, where f_d(x) are the ad hoc "null2" residue frequencies
   * for this envelope.
   */

  /* make valid scores for all degeneracies, by averaging the odds ratios. */
  esl_abc_FAvgScVec(om_cdn->abc, null2);
  null2[om_cdn->abc->K]    = 1.0;        /* gap character    */
  null2[om_cdn->abc->Kp-2] = 1.0;        /* nonresidue "*"   */
  null2[om_cdn->abc->Kp-1] = 1.0;        /* missing data "~" */

  return eslOK;
}


/*****************************************************************
 * 2. Benchmark driver
 *****************************************************************/

/*------------------ end, benchmark driver ----------------------*/




/*****************************************************************
 * 3. Unit tests
 *****************************************************************/
#ifdef p7NULL2_FS_TESTDRIVE
#include "esl_random.h"
#include "esl_randomseq.h"
#include "esl_vectorops.h"

/* utest_null2_fs_expectation()
 * Compare p7_Null2_fs_ByExpectation() against the generic
 * p7_GNull2_fs_ByExpectation(). For each sampled sequence, run the full
 * pipeline on both paths and compare the resulting null2 odds vectors.
 *
 * The generic path works in log space (using p7_FLogsum); the NEON path
 * works in linear space.  Tolerance is set wide (0.2) when FLogsum is
 * in its fast approximate mode, tight (0.001) when in exact mode.
 */
static void
utest_null2_fs_expectation(ESL_RANDOMNESS *r, ESL_ALPHABET *abcAA, ESL_ALPHABET *abcDNA,
                            ESL_GENCODE *gcode, P7_BG *bgAA, P7_BG *bgDNA,
                            P7_CODONTABLE *codon_table, int M, int N)
{
  char           *msg    = "null2_fs_expectation unit test failed";
  P7_HMM         *hmm    = NULL;
  P7_PROFILE     *gm     = p7_profile_Create(M, abcAA);
  P7_CDN_PROFILE  *gm_cdn5 = p7_cdn_profile_Create(M, abcAA, 5);
  P7_CDN_OPROFILE *om_cdn5 = p7_cdn_oprofile_Create(M, abcAA, 5);
  ESL_SQ         *sq     = esl_sq_CreateDigital(abcAA);
  ESL_DSQ        *dsq    = NULL;
  P7_TRACE       *tr     = p7_trace_Create();
  P7_IVX         *iv5    = p7_ivx_Create(M, p7P_5CODONS);
  P7_OIVX        *ov5    = p7_oivx_Create(M, p7P_5CODONS);
  P7_GMX         *gxf    = p7_gmx_Create(M, M, M, p7G_NSCELLS_FS);
  P7_GMX         *gxb    = p7_gmx_Create(M, M, M, p7G_NSCELLS);
  P7_OMX         *fwd    = p7_omx_Create_dpf(M, M, M, p7X_NSCELLS_FS);
  P7_OMX         *bck    = p7_omx_Create_dpf(M, M, M, p7X_NSCELLS);
  float          *gn2    = malloc(sizeof(float) * abcAA->Kp);
  float          *on2    = malloc(sizeof(float) * abcAA->Kp);
  float           fsc, bsc;
  float           tolerance;
  int             i, j, curr_L;

  tolerance = (p7_FLogsumError(-0.4, -0.5) > 0.0001) ? 0.2f : 0.001f;

  if (!gn2 || !on2) esl_fatal(msg);

  p7_hmm_Sample(r, M, abcAA, &hmm);
  p7_ProfileConfig(hmm, bgAA, gm, M, p7_LOCAL);
  p7_ProfileConfig_cdn(hmm, bgAA, gcode, gm_cdn5, NULL, M, p7_LOCAL);
  p7_cdn_oprofile_Convert(gm_cdn5, om_cdn5);

  while (N--)
    {
      p7_ProfileEmit(r, hmm, gm, bgAA, sq, tr);
      curr_L = sq->n * 3;

      if (dsq != NULL) free(dsq);
      if ((dsq = malloc(sizeof(ESL_DSQ) * (curr_L + 2))) == NULL) esl_fatal("malloc failed");

      j = 1;
      for (i = 1; i <= sq->n; i++) {
        p7_codontable_GetCodon(codon_table, r, sq->dsq[i], dsq + j);
        j += 3;
      }

      p7_cdn_oprofile_ReconfigLength(om_cdn5, sq->n);
      p7_cdn_ReconfigLength(gm_cdn5, sq->n);

      /* Generic reference: forward -> backward -> decoding -> null2_fs */
      p7_gmx_GrowTo(gxf, M, curr_L, curr_L);
      p7_gmx_GrowTo(gxb, M, curr_L, curr_L);
      p7_ivx_GrowTo(iv5, M, p7P_5CODONS);

      if (p7_GForward_Frameshift_5Codons (dsq, curr_L, gm_cdn5, gxf, iv5, &fsc) != eslOK) esl_fatal(msg);
      if (p7_GBackward_Frameshift_5Codons(dsq, curr_L, gm_cdn5, gxb, iv5, &bsc) != eslOK) esl_fatal(msg);
      if (p7_GDecoding_Frameshift(gm_cdn5, gxf, gxb)                    != eslOK) esl_fatal(msg);
      if (p7_GNull2_fs_ByExpectation(gm_cdn5, gxf, gn2)                  != eslOK) esl_fatal(msg);

      /* NEON path under test: forward -> backward -> decoding -> null2_fs */
      p7_omx_GrowTo_dpf(fwd, M, curr_L, curr_L);
      p7_omx_GrowTo_dpf(bck, M, curr_L, curr_L);

      if (p7_Forward_Frameshift_5Codons (dsq, curr_L, om_cdn5, fwd,           ov5, &fsc) == eslERANGE) continue;
      if (p7_Backward_Frameshift_5Codons(dsq, curr_L, om_cdn5, fwd, bck, ov5, &bsc) == eslERANGE) continue;
      if (p7_Decoding_Frameshift(om_cdn5, fwd, bck)                    != eslOK) esl_fatal(msg);
      if (p7_Null2_fs_ByExpectation(om_cdn5, fwd, on2)                 != eslOK) esl_fatal(msg);

      if (esl_vec_FCompare(gn2, on2, abcAA->Kp, tolerance) != eslOK) esl_fatal(msg);
    }

  free(dsq);
  free(gn2);
  free(on2);
  esl_sq_Destroy(sq);
  p7_hmm_Destroy(hmm);
  p7_gmx_Destroy(gxf);
  p7_gmx_Destroy(gxb);
  p7_ivx_Destroy(iv5);
  p7_oivx_Destroy(ov5);
  p7_omx_Destroy(fwd);
  p7_omx_Destroy(bck);
  p7_trace_Destroy(tr);
  p7_profile_Destroy(gm);
  p7_cdn_profile_Destroy(gm_cdn5);
  p7_cdn_oprofile_Destroy(om_cdn5);
}
#endif /*p7NULL2_FS_TESTDRIVE*/
/*--------------------- end, unit tests -------------------------*/




/*****************************************************************
 * 4. Test driver
 *****************************************************************/
#ifdef p7NULL2_FS_TESTDRIVE
/*
  gcc -g -Wall -march=armv8-a -std=gnu99 -o null2_fs_utest -I.. -L.. -I../../easel -L../../easel -Dp7NULL2_FS_TESTDRIVE null2_fs.c -lhmmer -leasel -lm
  ./null2_fs_utest
*/
#include "p7_config.h"

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_random.h"

#include "bath.h"
#include "impl_neon.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",           0 },
  { "-s",        eslARG_INT,     "42", NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",                  0 },
  { "-M",        eslARG_INT,     "72", NULL, NULL,  NULL,  NULL, NULL, "size of random models to sample",                0 },
  { "-N",        eslARG_INT,     "10", NULL, NULL,  NULL,  NULL, NULL, "number of random sequences to sample",           0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for NEON frameshift null2 implementation";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go     = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);
  ESL_RANDOMNESS *r      = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abcAA  = esl_alphabet_Create(eslAMINO);
  ESL_ALPHABET   *abcDNA = esl_alphabet_Create(eslDNA);
  ESL_GENCODE    *gcode  = esl_gencode_Create(abcDNA, abcAA);
  P7_CODONTABLE  *ct     = p7_codontable_Create(gcode);
  P7_BG          *bgAA   = p7_bg_Create(abcAA);
  P7_BG          *bgDNA  = p7_bg_Create(abcDNA);
  int             M      = esl_opt_GetInteger(go, "-M");
  int             N      = esl_opt_GetInteger(go, "-N");

  p7_FLogsumInit();

  utest_null2_fs_expectation(r, abcAA, abcDNA, gcode, bgAA, bgDNA, ct, M, N);

  p7_bg_Destroy(bgAA);
  p7_bg_Destroy(bgDNA);
  p7_codontable_Destroy(ct);
  esl_gencode_Destroy(gcode);
  esl_alphabet_Destroy(abcAA);
  esl_alphabet_Destroy(abcDNA);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return eslOK;
}
#endif /*p7NULL2_FS_TESTDRIVE*/
/*-------------------- end, test driver -------------------------*/
