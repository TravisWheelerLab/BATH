/* "null2" model: biased composition correction
 *
 * Contents:
 *   1. Null2 estimation algorithms.
 *   2. Benchmark driver.
 *
 */
#include "p7_config.h"

#include "easel.h"
#include "esl_vectorops.h"

#include "bath.h"

/*****************************************************************
 * 1. Null2 estimation algorithms.
 *****************************************************************/

/* Function:  p7_GNull2_fs_ByExpectation()
 * Synopsis:  Calculate null2 model from posterior probabilities.
 *
 * Purpose:   Calculate the "null2" model for the envelope encompassed
 *            by a posterior probability calculation <pp> for frameshift
 *            aware model <gm_cdn5>. Return the null2 odds amino acid
 *            emission probabilities $\frac{f'{x}}{f{x}}$ in <null2>,
 *            which caller provides as space for at least <alphabet->Kp>
 *            residues.
 *
 *            Make sure that the posterior probability matrix <pp> has
 *            been calculated by the caller for only the envelope; thus
 *            its rows are numbered <1..Ld>, for envelope <ienv..jenv>
 *            of length <Ld=jenv-ienv+1>.
 *
 *            The posteriors at row <i> are those of emissions ending
 *            at nucleotide <i> (<p7_GDecoding_Frameshift()>), so their
 *            total over the envelope is the expected number of
 *            emissions. The state weights are each state's share of
 *            that total.
 *
 * Args:      gm_cdn5 - profile, in any mode, target length model set to <L>
 *            pp    - posterior prob matrix, for <gm_cdn5> against domain envelope <dsq+i-1> (offset)
 *            null2 - RETURN: null2 odds ratios per residue; <0..Kp-1>; caller allocated space
 *
 * Returns:   <eslOK> on success; <null2> contains the null2 scores. The 0
 *            row of <pp> has been used as temp space, and happens to contain
 *            the expected frequency that each M,I,N,C,J state is used in this
 *            <pp> matrix to generate emissions.
 *
 * Throws:    (no abnormal error conditions)
 */
int
p7_GNull2_fs_ByExpectation(const P7_CDN_PROFILE *gm_cdn5, P7_GMX *pp, float *null2)
{
  int      M      = gm_cdn5->M;
  int      Ld     = pp->L;
  int      i;                   /* over offset envelope dsq positions 1..Ld  */

  /* Calculate expected # of times that each emitting state was used
   * in generating the Ld residues in this domain.
   * The 0 row in <wrk> is used to hold these numbers. */

  esl_vec_FCopy(pp->dp[1],            (M+1)*p7G_NSCELLS_FS, pp->dp[0]);
  esl_vec_FCopy(pp->xmx+p7G_NXCELLS,        p7G_NXCELLS,    pp->xmx);
  for (i = 2; i <= Ld; i++)
  {
      esl_vec_FAdd(pp->dp[0], pp->dp[i],             (M+1)*p7G_NSCELLS_FS);
      esl_vec_FAdd(pp->xmx,   pp->xmx+i*p7G_NXCELLS,       p7G_NXCELLS);
  }
  return p7_GNull2_fs_FromCounts(gm_cdn5, pp->dp[0], pp->xmx, null2);
}


/* Function:  p7_GNull2_fs_FromCounts()
 * Synopsis:  Calculate frameshift null2 model from expected state usage.
 *
 * Purpose:   The second half of <p7_GNull2_fs_ByExpectation()>: from the
 *            expected number of emissions of each state in an envelope,
 *            the posterior probabilities summed over its rows (<cnt>,
 *            one row of <(M+1)*p7G_NSCELLS_FS> cells, and <cntx>,
 *            <p7G_NXCELLS> special states), calculate the null2 odds
 *            ratios into <null2> (<0..Kp-1>, caller allocated). <cnt>
 *            and <cntx> are overwritten.
 *
 * Returns:   <eslOK> on success.
 */
int
p7_GNull2_fs_FromCounts(const P7_CDN_PROFILE *gm_cdn5, float *cnt, float *cntx, float *null2)
{
  int      M      = gm_cdn5->M;
  float    xfactor;
  float    nemit;               /* expected number of emissions in the envelope */
  int      k;                   /* over model M states 1..M, I states 1..M-1 */
  int      x;

  /* Convert those expected #'s to log frequencies; these we'll use as
   * the log posterior weights. Each emission ends at one nucleotide, so
   * the expected #'s sum to the expected number of emissions.
   */
  nemit = cntx[p7G_N] + cntx[p7G_C] + cntx[p7G_J];
  for (k = 1; k <= M; k++)
    nemit += cnt[k*p7G_NSCELLS_FS + p7G_M + p7G_C0] + cnt[k*p7G_NSCELLS_FS + p7G_I];

  esl_vec_FLog(cnt,  (M+1)*p7G_NSCELLS_FS);
  esl_vec_FLog(cntx, p7G_NXCELLS);

  esl_vec_FIncrement(cnt,  (M+1)*p7G_NSCELLS_FS, -logf(nemit));
  esl_vec_FIncrement(cntx, p7G_NXCELLS,          -logf(nemit));

  /* Calculate null2's log odds emission probabilities, by taking
   * posterior weighted sum over all emission vectors used in paths
   * explaining the domain.
   * This is dog-slow; a point for future optimization.
   */
  xfactor = cntx[p7G_N];
  xfactor = p7_FLogsum(xfactor, cntx[p7G_C]);
  xfactor = p7_FLogsum(xfactor, cntx[p7G_J]);

  esl_vec_FSet(null2, gm_cdn5->abc->K, -eslINFINITY);

  for (x = 0; x < gm_cdn5->abc->K; x++)
  {
      for (k = 1; k < M; k++)
        {
          null2[x] = p7_FLogsum(null2[x], cnt[k*p7G_NSCELLS_FS + p7G_M + p7G_C0] + p7P_MSC_AMINO5(gm_cdn5, k, x));
          null2[x] = p7_FLogsum(null2[x], cnt[k*p7G_NSCELLS_FS + p7G_I]);
        }
      null2[x] = p7_FLogsum(null2[x], cnt[M*p7G_NSCELLS_FS + p7G_M + p7G_C0] + p7P_MSC_AMINO5(gm_cdn5, M, x));
      null2[x] = p7_FLogsum(null2[x], xfactor);
    }

  esl_vec_FExp (null2, gm_cdn5->abc->K);
  /* now null2[x] = \frac{f_d(x)}{f_0(x)} for all x in alphabet,
   * 0..K-1, where f_d(x) are the ad hoc "null2" residue frequencies
   * for this envelope.
   */

  /* make valid scores for all degeneracies, by averaging the odds ratios. */
  esl_abc_FAvgScVec(gm_cdn5->abc, null2); /* does not set gap, nonres, missing  */
  null2[gm_cdn5->abc->K]    = 1.0;        /* gap character    */
  null2[gm_cdn5->abc->Kp-2] = 1.0;        /* nonresidue "*"   */
  null2[gm_cdn5->abc->Kp-1] = 1.0;        /* missing data "~" */

  return eslOK;
}

/*****************************************************************
 * 2. Benchmark driver
 *****************************************************************/
#ifdef p7GENERIC_NULL2_FRAMESHIFT_BENCHMARK
/*
    gcc -g -O2      -o generic_null2_frameshift_benchmark -I. -L. -I../easel -L../easel -Dp7GENERIC_NULL2_FRAMESHIFT_BENCHMARK generic_null2_frameshift.c -lhmmer -leasel -lm
   icc -O3 -static -o generic_null2_frameshift_benchmark -I. -L. -I../easel -L../easel -Dp7GENERIC_NULL2_FRAMESHIFT_BENCHMARK generic_null2_frameshift.c -lhmmer -leasel -lm
   ./generic_null2_frameshift_benchmark <hmmfile>
 */
#include "p7_config.h"

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_random.h"
#include "esl_randomseq.h"
#include "esl_stopwatch.h"

#include "bath.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",           0 },
  { "-s",        eslARG_INT,     "42", NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",                  0 },
  { "-L",        eslARG_INT,   "1200", NULL, "n>0", NULL,  NULL, NULL, "length of random target seqs",                   0 },
  { "-N",        eslARG_INT,  "50000", NULL, "n>0", NULL,  NULL, NULL, "number of random target seqs",                   0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <hmmfile>";
static char banner[] = "benchmark driver for posterior residue null2, generic version";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go      = p7_CreateDefaultApp(options, 1, argc, argv, banner, usage);
  char           *hmmfile = esl_opt_GetArg(go, 1);
  ESL_STOPWATCH  *w       = esl_stopwatch_Create();
  ESL_RANDOMNESS *r       = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abcAA   = NULL;
  ESL_ALPHABET   *abcDNA  = NULL;
  ESL_GENCODE    *gcode   = NULL;
  P7_HMMFILE     *hfp     = NULL;
  P7_HMM         *hmm     = NULL;
  P7_BG          *bgAA    = NULL;
  P7_BG          *bgDNA   = NULL;
  P7_CDN_PROFILE  *gm_cdn5   = NULL;
  P7_GMX         *gx1     = NULL;
  P7_GMX         *gx2     = NULL;
  P7_IVX         *iv      = NULL;
  int             L       = esl_opt_GetInteger(go, "-L");
  int             N       = esl_opt_GetInteger(go, "-N");
  ESL_DSQ        *dsq     = malloc(sizeof(ESL_DSQ) * (L+2));
  float           null2[p7_MAXCODE];
  int             i;
  float           fsc, bsc;
  double          Mcs;

  if (p7_hmmfile_OpenE(hmmfile, NULL, &hfp, NULL) != eslOK) p7_Fail("Failed to open HMM file %s", hmmfile);
  if (p7_hmmfile_Read(hfp, &abcAA, &hmm)          != eslOK) p7_Fail("Failed to read HMM");

  abcDNA = esl_alphabet_Create(eslDNA);
  gcode  = esl_gencode_Create(abcDNA, abcAA);
  bgDNA  = p7_bg_Create(abcDNA);                p7_bg_SetLength(bgDNA, L);
  bgAA   = p7_bg_Create(abcAA);                 p7_bg_SetLength(bgAA, L/3);
  gm_cdn5 = p7_cdn_profile_Create(hmm->M, abcAA, p7P_5CODONS); p7_ProfileConfig_cdn(hmm, bgAA, gcode, gm_cdn5, NULL, L/3, p7_LOCAL);
  gx1    = p7_gmx_Create(gm_cdn5->M, L, L, p7G_NSCELLS_FS);
  gx2    = p7_gmx_Create(gm_cdn5->M, L, L, p7G_NSCELLS);
  iv     = p7_ivx_Create(gm_cdn5->M, p7P_5CODONS);

  esl_rsq_xfIID(r, bgDNA->f, abcDNA->K, L, dsq);
  p7_GForward_Frameshift_5Codons (dsq, L, gm_cdn5, gx1, iv, &fsc);
  p7_GBackward_Frameshift_5Codons(dsq, L, gm_cdn5, gx2, iv, &bsc);
  p7_GDecoding_Frameshift(gm_cdn5, gx1, gx2);

  esl_stopwatch_Start(w);
  for (i = 0; i < N; i++)
    p7_GNull2_fs_ByExpectation(gm_cdn5, gx1, null2);
  esl_stopwatch_Stop(w);

  Mcs  = (double) N * (double) L * (double) gm_cdn5->M * 1e-6 / w->user;
  esl_stopwatch_Display(stdout, w, "# CPU time: ");
  printf("# M    = %d\n", gm_cdn5->M);
  printf("# %.1f Mc/s\n", Mcs);

  free(dsq);
  p7_gmx_Destroy(gx1);
  p7_gmx_Destroy(gx2);
  p7_ivx_Destroy(iv);
  p7_cdn_profile_Destroy(gm_cdn5);
  p7_bg_Destroy(bgAA);
  p7_bg_Destroy(bgDNA);
  p7_hmm_Destroy(hmm);
  p7_hmmfile_Close(hfp);
  esl_alphabet_Destroy(abcAA);
  esl_alphabet_Destroy(abcDNA);
  esl_gencode_Destroy(gcode);
  esl_stopwatch_Destroy(w);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*p7GENERIC_NULL2_FRAMESHIFT_BENCHMARK*/
/*------------------ end, benchmark driver ----------------------*/



