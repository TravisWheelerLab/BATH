/* Posterior decoding algorithms; frameshift versions.
 *
 * Contents:
 *   1. Posterior decoding algorithms.
 *   2. Benchmark driver.
 */
#include "p7_config.h"

#include <math.h>
#include <string.h>
#include "easel.h"
#include "bath.h"

/*****************************************************************
 * 1. Posterior decoding algorithms.
 *****************************************************************/

#define PPM_FS(k,c)   (pp[(k) * p7G_NSCELLS_FS + p7G_M + (c)])
#define PPI_FS(k)     (pp[(k) * p7G_NSCELLS_FS + p7G_I])
#define PPD_FS(k)     (pp[(k) * p7G_NSCELLS_FS + p7G_D])

/* Function:  p7_GDecodingRow_Frameshift()
 * Synopsis:  Posterior decoding of one row, frameshift model.
 *
 * Purpose:   Posterior probabilities of row <i> (1..L) of the 5-codon
 *            profile <gm_cdn5> into <pp> (one row, [k*p7G_NSCELLS_FS+s])
 *            and <ppx> (the special states of the row), from Forward
 *            row <i> in <fdp> (<p7G_NSCELLS_FS> cells per position), the
 *            Forward special states of row i-3 in <fx3> (read only for
 *            i > 2; may be NULL otherwise), Backward row <i> in <bdp>
 *            (<p7G_NSCELLS> cells per position) and its special states
 *            in <bxp>, with overall score <overall_sc>. Used by
 *            <p7_GDecoding_Frameshift()> for each row and by the OA
 *            sweep <p7_GOptimalAccuracySweep_Frameshift()>.
 *
 *            <pp> may be the Forward row <fdp>: each Forward value is
 *            read before the posterior overwrites it. <ppx> may not
 *            hold <fx3>.
 */
void
p7_GDecodingRow_Frameshift(const P7_CDN_PROFILE *gm_cdn5, const float *fdp, const float *fx3, const float *bdp, const float *bxp,
                           float overall_sc, float *pp, float *ppx, int i)
{
  int M = gm_cdn5->M;
  int k, c;

  for (c = p7G_C0; c <= p7G_C5; c++) PPM_FS(0,c) = 0.0;
  PPI_FS(0) = PPD_FS(0) = 0.0;

  for (k = 1; k < M; k++)
    {
      for (c = p7G_C0; c <= p7G_C5; c++)
        PPM_FS(k,c) = expf(fdp[k*p7G_NSCELLS_FS + p7G_M + c] + bdp[k*p7G_NSCELLS + p7G_M] - overall_sc);
      PPI_FS(k) = expf(fdp[k*p7G_NSCELLS_FS + p7G_I] + bdp[k*p7G_NSCELLS + p7G_I] - overall_sc);
      PPD_FS(k) = 0.0;
    }
  for (c = p7G_C0; c <= p7G_C5; c++)
    PPM_FS(M,c) = expf(fdp[M*p7G_NSCELLS_FS + p7G_M + c] + bdp[M*p7G_NSCELLS + p7G_M] - overall_sc);
  PPI_FS(M) = PPD_FS(M) = 0.0;

  /* no emission from E or B states */
  ppx[p7G_E] = 0.0;
  ppx[p7G_B] = 0.0;

  /* N, J and C emit a codon on each loop */
  if (i > 2)
    {
      ppx[p7G_N] = expf(fx3[p7G_N] + bxp[p7G_N] + gm_cdn5->xsc[p7P_N][p7P_LOOP] - overall_sc);
      ppx[p7G_C] = expf(fx3[p7G_C] + bxp[p7G_C] + gm_cdn5->xsc[p7P_C][p7P_LOOP] - overall_sc);
      ppx[p7G_J] = expf(fx3[p7G_J] + bxp[p7G_J] + gm_cdn5->xsc[p7P_J][p7P_LOOP] - overall_sc);
    }
  else
    {
      ppx[p7G_N] = expf(bxp[p7G_N] - overall_sc);
      ppx[p7G_C] = 0.0;
      ppx[p7G_J] = 0.0;
    }
}


/* Function:  p7_GDecoding_Frameshift() - BATH
 * Synopsis:  Posterior decoding of residue assignments.
 *
 * Purpose:   Calculates a posterior decoding of the residues and
 *            of the codons in a DNA target sequence, given frameshift
 *            aware codon profile  <gm_cdn5> and filled Forward and
 *            Backward matrices <fwd>, <bck> for the profile aligned
 *            to that target sequence. The codon posterior decoding
 *            is overwritten to the <fwd> matrix. Each row is computed
 *            by <p7_GDecodingRow_Frameshift()>.
 *
 *            Each value at row <i> is the posterior probability that
 *            the state's emission ends at nucleotide <i>: match <k>
 *            in total (<C0>) and for each codon length (<C1..C5>),
 *            insert <k>, and the N, J and C loops. Emissions span
 *            1-5 nucleotides, so the values at one row do not sum to
 *            one; over all rows they sum to the expected number of
 *            emissions.
 *
 * Args:      gm_cdn5 - frameshift codon profile
 *            fwd   - filled Forward matrix - gets overwritten
 *            bck   - filled Backward matrix
 *
 * Returns:   <eslOK> on success.
 */
int
p7_GDecoding_Frameshift(const P7_CDN_PROFILE *gm_cdn5, P7_GMX *fwd, P7_GMX *bck)
{
  float      **dp   = fwd->dp;
  float       *xmx  = fwd->xmx;
  float        fx[4 * p7G_NXCELLS];   /* Forward special states of rows i-3..i, ring by i%4 */
  int          L    = fwd->L;
  int          M    = gm_cdn5->M;
  int          i,k;
  float overall_sc = p7_FLogsum( bck->xmx[0*p7G_NXCELLS+p7G_N],
                     p7_FLogsum( bck->xmx[1*p7G_NXCELLS+p7G_N],
                                 bck->xmx[2*p7G_NXCELLS+p7G_N]));

  /* the Forward special states are overwritten by posteriors row by row; keep the last four */
  memcpy(fx, xmx, sizeof(float) * p7G_NXCELLS);

  XMX_FS(0, p7G_E) = 0.0;
  XMX_FS(0, p7G_N) = 0.0;
  XMX_FS(0, p7G_J) = 0.0;
  XMX_FS(0, p7G_B) = 0.0;
  XMX_FS(0, p7G_C) = 0.0;

  for (k = 0; k <= M; k++) {
    MMX_FS(0,k,p7G_C1) = MMX_FS(0,k,p7G_C2) = MMX_FS(0,k,p7G_C3) = MMX_FS(0,k,p7G_C4) = MMX_FS(0,k,p7G_C5) = 0.0;
    MMX_FS(0,k,p7G_C0) = IMX_FS(0,k) = DMX_FS(0,k) = 0.0;
  }

  for (i = 1; i <= L; i++)
    {
      memcpy(fx + (i%4)*p7G_NXCELLS, xmx + i*p7G_NXCELLS, sizeof(float) * p7G_NXCELLS);
      p7_GDecodingRow_Frameshift(gm_cdn5, dp[i], (i > 2) ? fx + ((i-3)%4)*p7G_NXCELLS : NULL,
                                 bck->dp[i], bck->xmx + i*p7G_NXCELLS, overall_sc, dp[i], xmx + i*p7G_NXCELLS, i);
    }

  return eslOK;
}




/* Function:  p7_GDomainDecoding_Frameshift
 * Synopsis:  Posterior decoding of domain location for frameshift aware alignments.
 *
 * Purpose:   The caller has calculated Forward and Backward matrices
 *            <fwd> and <bck> for frameshift codon model <gm_cdn5>
 *            aligned to a target sequence of length <L>.
 *
 *            We use this information to calculate the posterior
 *            probabilities that we're in a begin state B, end state
 *            E, or any core model state {M,D,I} at each target
 *            sequence position <i = 1..L>.
 *
 *            <ddef->btot[i]> stores the cumulative expectation
 *            $\sum_1^i$ of the number of i's that were emitted (by an
 *            Mk state) immediately after a B : i.e., the expected
 *            number of times domains have started at or before
 *            position i.
 *
 *            <ddef->etot[i]> stores the cumulative expectation
 *            $\sum_1^i$ of the number of i's that were emitted (by
 *            an Mk or Dk state) and immediately followed by an end
 *            transition to E : i.e., the expected number of times
 *            domains have ended at or before position i.
 *
 *            <ddef->mocc[i]> stores the probability that residue i is
 *            emitted by the core model, as opposed to the flanking
 *            N,C,J states : i.e., the probability that i is in a
 *            domain.
 *
 *            Upon return, each of these arrays has been made, and
 *            <ddef->L> has been set.
 *
 * Args:      gm_cdn5 - profile
 *            fwd   - filled Forward matrix
 *            bck   - filled Backward matrix
 *            ddef  - container for the results.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    (no abnormal error conditions)
 *
 */
int
p7_GDomainDecoding_Frameshift(const P7_CDN_PROFILE *gm_cdn5, const P7_GMX *fwd, const P7_GMX *bck, P7_DOMAINDEF *ddef)
{
  int   L            = fwd->L;
  float overall_logp = p7_FLogsum( bck->xmx[0*p7G_NXCELLS+p7G_N],
                       p7_FLogsum( bck->xmx[1*p7G_NXCELLS+p7G_N],
                                   bck->xmx[2*p7G_NXCELLS+p7G_N]));
  float njcp;
  int   i;

  /* First three positions are set to 0. They will be included in a domain that starts at i=3 */
  ddef->btot[0] = 0.;
  ddef->btot[1] = 0.;
  ddef->btot[2] = 0.;
  ddef->etot[0] = 0.;
  ddef->etot[1] = 0.;
  ddef->etot[2] = 0.;

  for (i = 3; i <= L; i++)
  {
    /* Accumulate probabilities at the B and E states - probabilities of transitioning in or out of the core matrix */
    ddef->btot[i] = ddef->btot[i-3] + expf(fwd->xmx[(i-3)*p7G_NXCELLS+p7G_B] + bck->xmx[(i-3)*p7G_NXCELLS+p7G_B] - overall_logp);

    ddef->etot[i] = ddef->etot[i-3] + expf(fwd->xmx[i*p7G_NXCELLS+p7G_E] + bck->xmx[i*p7G_NXCELLS+p7G_E] - overall_logp);;
  }

  ddef->mocc[0] = 0.;
  ddef->mocc[1] = 0.;
  ddef->mocc[2] = 0.;

  for (i = 3; i < L-1; i++)
  {

    /* Sum probabilities in the N, J and C states for all codons in which i is present */
    njcp = 0.0;

    /*N state */
    njcp += expf(fwd->xmx[(i-3)*p7G_NXCELLS+p7G_N] + bck->xmx[i*p7G_NXCELLS+p7G_N]     + gm_cdn5->xsc[p7P_N][p7P_LOOP] - overall_logp);
    njcp += expf(fwd->xmx[(i-2)*p7G_NXCELLS+p7G_N] + bck->xmx[(i+1)*p7G_NXCELLS+p7G_N] + gm_cdn5->xsc[p7P_N][p7P_LOOP] - overall_logp);
    njcp += expf(fwd->xmx[(i-1)*p7G_NXCELLS+p7G_N] + bck->xmx[(i+2)*p7G_NXCELLS+p7G_N] + gm_cdn5->xsc[p7P_N][p7P_LOOP] - overall_logp);

    /* C state */
    njcp += expf(fwd->xmx[(i-3)*p7G_NXCELLS+p7G_C] + bck->xmx[i*p7G_NXCELLS+p7G_C]     + gm_cdn5->xsc[p7P_C][p7P_LOOP] - overall_logp);
    njcp += expf(fwd->xmx[(i-2)*p7G_NXCELLS+p7G_C] + bck->xmx[(i+1)*p7G_NXCELLS+p7G_C] + gm_cdn5->xsc[p7P_C][p7P_LOOP] - overall_logp);
    njcp += expf(fwd->xmx[(i-1)*p7G_NXCELLS+p7G_C] + bck->xmx[(i+2)*p7G_NXCELLS+p7G_C] + gm_cdn5->xsc[p7P_C][p7P_LOOP] - overall_logp);

    /* J state */
    njcp += expf(fwd->xmx[(i-3)*p7G_NXCELLS+p7G_J] + bck->xmx[i*p7G_NXCELLS+p7G_J]     + gm_cdn5->xsc[p7P_J][p7P_LOOP] - overall_logp);
    njcp += expf(fwd->xmx[(i-2)*p7G_NXCELLS+p7G_J] + bck->xmx[(i+1)*p7G_NXCELLS+p7G_J] + gm_cdn5->xsc[p7P_J][p7P_LOOP] - overall_logp);
    njcp += expf(fwd->xmx[(i-1)*p7G_NXCELLS+p7G_J] + bck->xmx[(i+2)*p7G_NXCELLS+p7G_J] + gm_cdn5->xsc[p7P_J][p7P_LOOP] - overall_logp);

    /* Probability of i emitted by the core model is approximated as 1 - probability of i emitted by the specials */
    ddef->mocc[i] = 1. - njcp;
  }
  njcp = 0.0;

  /*N state */
  njcp += expf(fwd->xmx[(L-4)*p7G_NXCELLS+p7G_N] + bck->xmx[(L-1)*p7G_NXCELLS+p7G_N]     + gm_cdn5->xsc[p7P_N][p7P_LOOP] - overall_logp);
  njcp += expf(fwd->xmx[(L-3)*p7G_NXCELLS+p7G_N] + bck->xmx[L*p7G_NXCELLS+p7G_N] + gm_cdn5->xsc[p7P_N][p7P_LOOP] - overall_logp);

  /* C state */
  njcp += expf(fwd->xmx[(L-4)*p7G_NXCELLS+p7G_C] + bck->xmx[(L-1)*p7G_NXCELLS+p7G_C]     + gm_cdn5->xsc[p7P_C][p7P_LOOP] - overall_logp);
  njcp += expf(fwd->xmx[(L-3)*p7G_NXCELLS+p7G_C] + bck->xmx[L*p7G_NXCELLS+p7G_C] + gm_cdn5->xsc[p7P_C][p7P_LOOP] - overall_logp);

  /* J state */
  njcp += expf(fwd->xmx[(L-4)*p7G_NXCELLS+p7G_J] + bck->xmx[(L-1)*p7G_NXCELLS+p7G_J]     + gm_cdn5->xsc[p7P_J][p7P_LOOP] - overall_logp);
  njcp += expf(fwd->xmx[(L-3)*p7G_NXCELLS+p7G_J] + bck->xmx[L*p7G_NXCELLS+p7G_J] + gm_cdn5->xsc[p7P_J][p7P_LOOP] - overall_logp);

  ddef->mocc[L-1] = 1. - njcp;

  i++;
  njcp = 0.0;
  /*N state */
  njcp += expf(fwd->xmx[(L-3)*p7G_NXCELLS+p7G_N] + bck->xmx[L*p7G_NXCELLS+p7G_N] + gm_cdn5->xsc[p7P_N][p7P_LOOP] - overall_logp);

  /* C state */
  njcp += expf(fwd->xmx[(L-3)*p7G_NXCELLS+p7G_C] + bck->xmx[L*p7G_NXCELLS+p7G_C] + gm_cdn5->xsc[p7P_C][p7P_LOOP] - overall_logp);

  /* J state */
  njcp += expf(fwd->xmx[(L-3)*p7G_NXCELLS+p7G_J] + bck->xmx[L*p7G_NXCELLS+p7G_J] + gm_cdn5->xsc[p7P_J][p7P_LOOP] - overall_logp);

  ddef->mocc[L] = 1. - njcp;

  ddef->L = L;
  return eslOK;

}

/*------------------ end, decoding algorithms -------------------*/



/*****************************************************************
 * 2. Benchmark driver
 *****************************************************************/
#ifdef p7GENERIC_DECODING_FRAMESHIFT_BENCHMARK
/*
   gcc -g -O3      -o generic_decoding_frameshift_benchmark -I. -L. -I../easel -L../easel -Dp7GENERIC_DECODING_FRAMESHIFT_BENCHMARK generic_decoding_frameshift.c -lhmmer -leasel -lm

   icc -O3 -static -o generic_decoding_frameshift_benchmark -I. -L. -I../easel -L../easel -Dp7GENERIC_DECODING_FRAMESHIFT_BENCHMARK generic_decoding_frameshift.c -lhmmer -leasel -lm
   ./generic_decoding_frameshift_benchmark <hmmfile>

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
  { "-N",        eslARG_INT,   "5000", NULL, "n>0", NULL,  NULL, NULL, "number of random target seqs",                   0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <hmmfile>";
static char banner[] = "benchmark driver for posterior residue decoding, generic version";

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
  P7_GMX         *fwd     = NULL;
  P7_GMX         *bck     = NULL;
  P7_IVX         *iv      = NULL;
  int             L       = esl_opt_GetInteger(go, "-L");
  int             N       = esl_opt_GetInteger(go, "-N");
  ESL_DSQ        *dsq     = malloc(sizeof(ESL_DSQ) * (L+2));
  int             i;
  float           fsc, bsc;
  double          Mcs;

  p7_FLogsumInit();

  if (p7_hmmfile_OpenE(hmmfile, NULL, &hfp, NULL) != eslOK) p7_Fail("Failed to open HMM file %s", hmmfile);
  if (p7_hmmfile_Read(hfp, &abcAA, &hmm)            != eslOK) p7_Fail("Failed to read HMM");

  abcAA  = esl_alphabet_Create(eslAMINO);
  abcDNA = esl_alphabet_Create(eslDNA);
  bgAA   = p7_bg_Create(abcAA);                  p7_bg_SetLength(bgAA, L/3);
  gcode  = esl_gencode_Create(abcDNA,abcAA);
  gm_cdn5 = p7_cdn_profile_Create(hmm->M, abcAA, p7P_5CODONS);  p7_ProfileConfig_cdn(hmm, bgAA, gcode, gm_cdn5, NULL, L/3, p7_LOCAL);
  fwd    = p7_gmx_Create(gm_cdn5->M, L, L, p7G_NSCELLS_FS);
  bck    = p7_gmx_Create(gm_cdn5->M, L, L, p7G_NSCELLS);
  iv     = p7_ivx_Create(gm_cdn5->M, p7P_5CODONS);
  bgDNA  = p7_bg_Create(abcDNA);                p7_bg_SetLength(bgDNA, L);

  esl_rsq_xfIID(r, bgDNA->f, abcDNA->K, L, dsq);
  p7_GForward_Frameshift_5Codons(dsq, L, gm_cdn5, fwd, iv, &fsc);
  p7_GBackward_Frameshift_5Codons(dsq, L, gm_cdn5, bck, iv, &bsc);

  esl_stopwatch_Start(w);
  for (i = 0; i < N; i++)
    p7_GDecoding_Frameshift(gm_cdn5, fwd, bck);
  esl_stopwatch_Stop(w);

  Mcs  = (double) N * (double) L * (double) gm_cdn5->M * 1e-6 / w->user;
  esl_stopwatch_Display(stdout, w, "# CPU time: ");
  printf("# M    = %d\n", gm_cdn5->M);
  printf("# %.1f Mc/s\n", Mcs);

  free(dsq);
  p7_gmx_Destroy(fwd);
  p7_gmx_Destroy(bck);
  p7_ivx_Destroy(iv);
  p7_cdn_profile_Destroy(gm_cdn5);
  p7_bg_Destroy(bgDNA);
  p7_bg_Destroy(bgAA);
  p7_hmm_Destroy(hmm);
  p7_hmmfile_Close(hfp);
  esl_gencode_Destroy(gcode);
  esl_alphabet_Destroy(abcAA);
  esl_alphabet_Destroy(abcDNA);
  esl_stopwatch_Destroy(w);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*p7GENERIC_DECODING_FRAMESHIFT_BENCHMARK*/
/*------------------ end, benchmark driver ----------------------*/




