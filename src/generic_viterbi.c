/* Viterbi algorithm; generic (non-SIMD) version, in standard layout
 * and transposed.
 *
 * The standard-layout implementation is modified from an optimized
 * implementation contributed by Jeremy D. Buhler (Washington
 * University in St. Louis).
 *
 * Relative to the implementation in HMMER2, Jeremy rearranged data
 * structures to reduce the number of registers needed in the inner
 * loop; eliminated branches from the inner loop by unrolling the Mth
 * iteration in Viterbi and by replacing a bunch of "if" tests with
 * MAX; and exposed opportunities for hoisting and strength reduction
 * to the compiler. (The preceding sentence is nearly verbatim from
 * Jeremy's notes.) I then uplifted the JB code to H3, most notably
 * involving conversion from H2's scaled integers to H3's floating
 * point calculations.
 *
 * Contents:
 *    1. Viterbi implementation.
 *    2. Transposed Viterbi implementation.
 *    3. Benchmark driver.
 *    4. Unit tests.
 *    5. Test driver.
 *    6. Example.
 */
#include "p7_config.h"

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_gumbel.h"

#include "bath.h"

/*****************************************************************
 * 1. Viterbi implementation.
 *****************************************************************/

/* Function:  p7_GViterbi()
 * Synopsis:  The Viterbi algorithm.
 * Incept:    SRE, Tue Jan 30 10:50:53 2007 [Einstein's, St. Louis]
 *
 * Purpose:   The standard Viterbi dynamic programming algorithm.
 *
 *            Given a digital sequence <dsq> of length <L>, a profile
 *            <gm>, and DP matrix <gx> allocated for at least <L>
 *            by <gm->M> cells; calculate the maximum scoring path by
 *            Viterbi; return the Viterbi score in <ret_sc>, and the
 *            Viterbi matrix is in <gx>.
 *
 *            The caller may then retrieve the Viterbi path by calling
 *            <p7_GTrace()>.
 *
 *            The Viterbi lod score is returned in nats. The caller
 *            needs to subtract a null model lod score, then convert
 *            to bits.
 *
 * Args:      dsq    - sequence in digitized form, 1..L
 *            L      - length of dsq
 *            gm     - profile.
 *            gx     - DP matrix with room for an MxL alignment
 *            opt_sc - optRETURN: Viterbi lod score in nats
 *
 * Return:   <eslOK> on success.
 */
int
p7_GViterbi(const ESL_DSQ *dsq, int L, const P7_PROFILE *gm, P7_GMX *gx, float *opt_sc)
{
  float const *tsc  = gm->tsc;
  float      **dp   = gx->dp;
  float       *xmx  = gx->xmx;
  int          M    = gm->M;
  int          i,k;
  float        esc  = p7_profile_IsLocal(gm) ? 0 : -eslINFINITY;

  /* Initialization of the zero row.  */
  XMX(0,p7G_N) = 0;                                           /* S->N, p=1            */
  XMX(0,p7G_B) = gm->xsc[p7P_N][p7P_MOVE];                    /* S->N->B, no N-tail   */
  XMX(0,p7G_E) = XMX(0,p7G_C) = XMX(0,p7G_J) = -eslINFINITY;  /* need seq to get here */
  for (k = 0; k <= gm->M; k++)
    MMX(0,k) = IMX(0,k) = DMX(0,k) = -eslINFINITY;            /* need seq to get here */

  /* DP recursion */
  for (i = 1; i <= L; i++)
    {
      float const *rsc = gm->rsc[dsq[i]];
      float sc;

      MMX(i,0) = IMX(i,0) = DMX(i,0) = -eslINFINITY;
      XMX(i,p7G_E) = -eslINFINITY;

      for (k = 1; k < gm->M; k++)
        {
          /* match state */
          sc       = ESL_MAX(    MMX(i-1,k-1)   + TSC(p7P_MM,k-1),
                                 IMX(i-1,k-1)   + TSC(p7P_IM,k-1));
          sc       = ESL_MAX(sc, DMX(i-1,k-1)   + TSC(p7P_DM,k-1));
          sc       = ESL_MAX(sc, XMX(i-1,p7G_B) + TSC(p7P_BM,k-1));
          MMX(i,k) = sc + MSC(k);

          /* E state update */
          XMX(i,p7G_E) = ESL_MAX(XMX(i,p7G_E), MMX(i,k) + esc);
          /* in Viterbi alignments, Dk->E can't win in local mode (and
           * isn't possible in glocal mode), so don't bother
           * looking. */

          /* insert state */
          sc = ESL_MAX(MMX(i-1,k) + TSC(p7P_MI,k),
                       IMX(i-1,k) + TSC(p7P_II,k));
          IMX(i,k) = sc + ISC(k);

          /* delete state */
          DMX(i,k) =  ESL_MAX(MMX(i,k-1) + TSC(p7P_MD,k-1),
                              DMX(i,k-1) + TSC(p7P_DD,k-1));
        }

      /* Unrolled match state M. */
      sc       = ESL_MAX(    MMX(i-1,M-1)   + TSC(p7P_MM,M-1),
                             IMX(i-1,M-1)   + TSC(p7P_IM,M-1));
      sc       = ESL_MAX(sc, DMX(i-1,M-1 )  + TSC(p7P_DM,M-1));
      sc       = ESL_MAX(sc, XMX(i-1,p7G_B) + TSC(p7P_BM,M-1));
      MMX(i,M) = sc + MSC(M);

      /* Unrolled delete state D_M
       * (Unlike internal Dk->E transitions that can never appear in
       * Viterbi alignments, D_M->E is possible in glocal mode.)
       */
      DMX(i,M) = ESL_MAX(MMX(i,M-1) + TSC(p7P_MD,M-1),
                         DMX(i,M-1) + TSC(p7P_DD,M-1));

      /* E state update; transition from M_M scores 0 by def'n */
      sc  =          ESL_MAX(XMX(i,p7G_E), MMX(i,M));
      XMX(i,p7G_E) = ESL_MAX(sc,           DMX(i,M));

      /* Now the special states. E must already be done, and B must follow N,J.
       * remember, N, C and J emissions are zero score by definition.
       */
      /* J state */
      sc           =             XMX(i-1,p7G_J) + gm->xsc[p7P_J][p7P_LOOP];   /* J->J */
      XMX(i,p7G_J) = ESL_MAX(sc, XMX(i,  p7G_E) + gm->xsc[p7P_E][p7P_LOOP]);  /* E->J is E's "loop" */

      /* C state */
      sc           =             XMX(i-1,p7G_C) + gm->xsc[p7P_C][p7P_LOOP];
      XMX(i,p7G_C) = ESL_MAX(sc, XMX(i,  p7G_E) + gm->xsc[p7P_E][p7P_MOVE]);

      /* N state */
      XMX(i,p7G_N) = XMX(i-1,p7G_N) + gm->xsc[p7P_N][p7P_LOOP];

      /* B state */
      sc           =             XMX(i,p7G_N) + gm->xsc[p7P_N][p7P_MOVE];   /* N->B is N's move */
      XMX(i,p7G_B) = ESL_MAX(sc, XMX(i,p7G_J) + gm->xsc[p7P_J][p7P_MOVE]);  /* J->B is J's move */
    }

  /* T state (not stored) */
  if (opt_sc != NULL) *opt_sc = XMX(L,p7G_C) + gm->xsc[p7P_C][p7P_MOVE];
  gx->M = gm->M;
  gx->L = L;
  return eslOK;
}


/*****************************************************************
 * 2. Transposed Viterbi implementation.
 *****************************************************************/

/* Function:  p7_GViterbi_Transposed()
 * Synopsis:  Viterbi with each model position used once and target residues reusable.
 *
 * Purpose:   Viterbi with the roles of model and target swapped relative
 *            to p7_GViterbi(): the DP has one row per model position, and
 *            one column per sequence residue. The N state covers the
 *            model positions before the first entry into the sequence via
 *            N(k)->B(k)->M(k+1,i). The C state covers the model positions
 *            after the last exit from the sequence via E(k)->C(k). The H
 *            (hop) state, analogous to the J state, allows the sequence
 *            to be entered again at any residue while the model is read
 *            once.
 *
 *            The special transitions are <tp>'s, costs per model
 *            position, not a target length model.
 *
 *            The score is in nats, with no null model subtracted.
 *
 * Args:      dsq    - sequence in digitized form, 1..L
 *            L      - length of dsq
 *            tp     - transposed profile
 *            gx     - transposed DP matrix, rows 0..M by columns 0..L, from
 *                     p7_gmx_Create(L, M, M, p7G_NSCELLS)
 *            opt_sc - optRETURN: Viterbi lod score in nats
 *
 * Returns:   <eslOK> on success.
 */
int
p7_GViterbi_Transposed(const ESL_DSQ *dsq, int L, const P7_TPROFILE *tp, P7_GMX *gx, float *opt_sc)
{
  float const *tsc  = tp->tsc;
  float const *rsc;
  float      **dp   = gx->dp;
  float       *xmx  = gx->xmx;
  float        esc;
  float        sc;
  int          M    = tp->M;
  int          i;
  int          k;

  esc = tp->islocal ? 0. : -eslINFINITY;

  /* Row 0: no model position used yet */
  XMXT(0,p7G_N) = 0.;
  XMXT(0,p7G_B) = tp->xsc[p7P_N][p7P_MOVE];
  XMXT(0,p7G_E) = XMXT(0,p7G_H) = XMXT(0,p7G_C) = -eslINFINITY;
  for (i = 0; i <= L; i++)
    MMXT(0,i) = IMXT(0,i) = DMXT(0,i) = -eslINFINITY;

  /* DP recursion: one row per model position */
  for (k = 1; k <= M; k++)
    {
      MMXT(k,0) = IMXT(k,0) = DMXT(k,0) = -eslINFINITY;
      XMXT(k,p7G_E) = -eslINFINITY;
      rsc = tp->rsc + k * tp->Kp * p7P_NR;

      for (i = 1; i <= L; i++)
        {
          /* match state: from the previous model position and residue, or a segment begins here */
          sc        = ESL_MAX(    MMXT(k-1,i-1)   + TTSC(p7P_MM,k-1),
                                  IMXT(k-1,i-1)   + TTSC(p7P_IM,k-1));
          sc        = ESL_MAX(sc, DMXT(k-1,i-1)   + TTSC(p7P_DM,k-1));
          sc        = ESL_MAX(sc, XMXT(k-1,p7G_B) + TTSC(p7P_BM,k-1));
          MMXT(k,i) = sc + TMSC(dsq[i]);

          /* insert state: residue i between model positions k and k+1; there is no insert after M */
          if (k < M) {
            sc        = ESL_MAX(MMXT(k,i-1) + TTSC(p7P_MI,k),
                                IMXT(k,i-1) + TTSC(p7P_II,k));
            IMXT(k,i) = sc + TISC(dsq[i]);
          }
          else IMXT(k,i) = -eslINFINITY;

          /* delete state: model position k passed over after residue i */
          DMXT(k,i) = ESL_MAX(MMXT(k-1,i) + TTSC(p7P_MD,k-1),
                              DMXT(k-1,i) + TTSC(p7P_DD,k-1));

          /* E state: a segment ends at a match (M_M->E scores 0); D_M->E is possible in glocal mode */
          if (k < M) XMXT(k,p7G_E) = ESL_MAX(XMXT(k,p7G_E), MMXT(k,i) + esc);
          else       XMXT(k,p7G_E) = ESL_MAX(XMXT(k,p7G_E), ESL_MAX(MMXT(k,i), DMXT(k,i)));
        }

      /* The special states. E must be done; B follows N and H. */
      /* H state */
      sc            =             XMXT(k-1,p7G_H) + tp->xsc[p7P_H][p7P_LOOP];   /* H->H */
      XMXT(k,p7G_H) = ESL_MAX(sc, XMXT(k,  p7G_E) + tp->xsc[p7P_E][p7P_LOOP]);  /* E->H is E's "loop" */

      /* C state */
      sc            =             XMXT(k-1,p7G_C) + tp->xsc[p7P_C][p7P_LOOP];
      XMXT(k,p7G_C) = ESL_MAX(sc, XMXT(k,  p7G_E) + tp->xsc[p7P_E][p7P_MOVE]);

      /* N state */
      XMXT(k,p7G_N) = XMXT(k-1,p7G_N) + tp->xsc[p7P_N][p7P_LOOP];

      /* B state */
      sc            =             XMXT(k,p7G_N) + tp->xsc[p7P_N][p7P_MOVE];   /* N->B is N's move */
      XMXT(k,p7G_B) = ESL_MAX(sc, XMXT(k,p7G_H) + tp->xsc[p7P_H][p7P_MOVE]);  /* H->B is H's move */
    }

  /* T state (not stored) */
  if (opt_sc != NULL) *opt_sc = XMXT(M,p7G_C) + tp->xsc[p7P_C][p7P_MOVE];
  gx->M = M;
  gx->L = L;
  return eslOK;
}


/*-------------------- end, viterbi -----------------------------*/


/*****************************************************************
 * 3. Benchmark driver.
 *****************************************************************/
#ifdef p7GENERIC_VITERBI_BENCHMARK
/*
   gcc -g -O3      -o generic_viterbi_benchmark -I. -L. -I../easel -L../easel -Dp7GENERIC_VITERBI_BENCHMARK generic_viterbi.c -lhmmer -leasel -lm
   icc -O3 -static -o generic_viterbi_benchmark -I. -L. -I../easel -L../easel -Dp7GENERIC_VITERBI_BENCHMARK generic_viterbi.c -lhmmer -leasel -lm
   ./generic_viterbi_benchmark <hmmfile>
 */
/* As of Fri Dec 28 14:48:39 2007
 *    Viterbi  = 61.8 Mc/s
 *    Forward  =  8.6 Mc/s
 *   Backward  =  7.1 Mc/s
 *        MSV  = 55.9 Mc/s
 * (gcc -g -O2, 3.2GHz Xeon, N=50K, L=400, M=72 RRM_1 model)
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
  { "-L",        eslARG_INT,    "400", NULL, "n>0", NULL,  NULL, NULL, "length of random target seqs",                   0 },
  { "-N",        eslARG_INT,  "20000", NULL, "n>0", NULL,  NULL, NULL, "number of random target seqs",                   0 },
  { "--notrace", eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "Do not benchmark the trace",                     0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <hmmfile>";
static char banner[] = "benchmark driver for generic Viterbi";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go      = p7_CreateDefaultApp(options, 1, argc, argv, banner, usage);
  char           *hmmfile = esl_opt_GetArg(go, 1);
  ESL_STOPWATCH  *w       = esl_stopwatch_Create();
  ESL_RANDOMNESS *r       = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abc     = NULL;
  P7_HMMFILE     *hfp     = NULL;
  P7_HMM         *hmm     = NULL;
  P7_BG          *bg      = NULL;
  P7_PROFILE     *gm      = NULL;
  P7_GMX         *gx      = NULL;
  P7_TRACE       *tr      = NULL;
  int             L       = esl_opt_GetInteger(go, "-L");
  int             N       = esl_opt_GetInteger(go, "-N");
  ESL_DSQ        *dsq     = malloc(sizeof(ESL_DSQ) * (L+2));
  int             i;
  float           sc;
  double          base_time, bench_time, Mcs;

  if (p7_hmmfile_OpenE(hmmfile, NULL, &hfp, NULL) != eslOK) p7_Fail("Failed to open HMM file %s", hmmfile);
  if (p7_hmmfile_Read(hfp, &abc, &hmm)            != eslOK) p7_Fail("Failed to read HMM");

  bg = p7_bg_Create(abc);
  p7_bg_SetLength(bg, L);
  gm = p7_profile_Create(hmm->M, abc);
  p7_ProfileConfig(hmm, bg, gm, L, p7_UNILOCAL);
  gx = p7_gmx_Create(gm->M, L, L, p7G_NSCELLS);
  tr = p7_trace_fs_Create();

  /* Baseline time. */
  esl_stopwatch_Start(w);
  for (i = 0; i < N; i++) esl_rsq_xfIID(r, bg->f, abc->K, L, dsq);
  esl_stopwatch_Stop(w);
  base_time = w->user;

  /* Benchmark time. */
  esl_stopwatch_Start(w);
  for (i = 0; i < N; i++)
    {
      esl_rsq_xfIID(r, bg->f, abc->K, L, dsq);
      p7_GViterbi     (dsq, L, gm, gx, &sc);

          if (! esl_opt_GetBoolean(go, "--notrace"))
      {
        p7_GTrace(dsq, L, gm, gx, tr);
        p7_trace_Reuse(tr);
      }
    }
  esl_stopwatch_Stop(w);
  bench_time = w->user - base_time;
  Mcs        = (double) N * (double) L * (double) gm->M * 1e-6 / (double) bench_time;
  esl_stopwatch_Display(stdout, w, "# CPU time: ");
  printf("# M    = %d\n",   gm->M);
  printf("# %.1f Mc/s\n", Mcs);


  free(dsq);
  p7_trace_fs_Destroy(tr);
  p7_gmx_Destroy(gx);
  p7_profile_Destroy(gm);
  p7_bg_Destroy(bg);
  p7_hmm_Destroy(hmm);
  p7_hmmfile_Close(hfp);
  esl_alphabet_Destroy(abc);
  esl_stopwatch_Destroy(w);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*p7GENERIC_VITERBI_BENCHMARK*/
/*----------------- end, benchmark ------------------------------*/



/*****************************************************************
 * 4. Unit tests
 *****************************************************************/
#ifdef p7GENERIC_VITERBI_TESTDRIVE
#include <string.h>
#include "esl_getopts.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_random.h"
#include "esl_randomseq.h"
#include "esl_sq.h"
#include "esl_vectorops.h"

/* The "basic" utest is a minimal driver for making a small DNA profile and a small DNA sequence,
 * then running Viterbi and Forward. It's useful for dumping DP matrices and profiles for debugging.
 */
static void
utest_basic(ESL_GETOPTS *go)
{
  char           *query= "# STOCKHOLM 1.0\n\nseq1 GAATTC\nseq2 GAATTC\n//\n";
  int             fmt  = eslMSAFILE_STOCKHOLM;
  char           *targ = "GAATTC";
  ESL_ALPHABET   *abc  = NULL;
  ESL_MSA        *msa  = NULL;
  P7_HMM         *hmm  = NULL;
  P7_PROFILE     *gm   = NULL;
  P7_BG          *bg   = NULL;
  P7_PRIOR       *pri  = NULL;
  ESL_DSQ        *dsq  = NULL;
  P7_GMX         *gx   = NULL;
  P7_TRACE        *tr  = NULL;
  int             L    = strlen(targ);
  float           vsc, vsc2, fsc;

  if ((abc = esl_alphabet_Create(eslDNA))          == NULL)  esl_fatal("failed to create alphabet");
  if ((pri = p7_prior_CreateNucleic())             == NULL)  esl_fatal("failed to create prior");
  if ((msa = esl_msa_CreateFromString(query, fmt)) == NULL)  esl_fatal("failed to create MSA");
  if (esl_msa_Digitize(abc, msa, NULL)             != eslOK) esl_fatal("failed to digitize MSA");
  if (p7_Fastmodelmaker(msa, 0.5, NULL, &hmm, NULL) != eslOK) esl_fatal("failed to create GAATTC model");
  if (p7_ParameterEstimation(hmm, pri)             != eslOK) esl_fatal("failed to parameterize GAATTC model");
  if (p7_hmm_SetConsensus(hmm, NULL)               != eslOK) esl_fatal("failed to make consensus");
  if ((bg = p7_bg_Create(abc))                     == NULL)  esl_fatal("failed to create DNA null model");
  if ((gm = p7_profile_Create(hmm->M, abc))        == NULL)  esl_fatal("failed to create GAATTC profile");
  if (p7_ProfileConfig(hmm, bg, gm, L, p7_UNILOCAL)!= eslOK) esl_fatal("failed to config profile");
  if (p7_profile_Validate(gm, NULL, 0.0001)        != eslOK) esl_fatal("whoops, profile is bad!");
  if (esl_abc_CreateDsq(abc, targ, &dsq)           != eslOK) esl_fatal("failed to create GAATTC digital sequence");
  if ((gx = p7_gmx_Create(gm->M, L, L, p7G_NSCELLS)) == NULL)  esl_fatal("failed to create DP matrix");
  if ((tr = p7_trace_Create())                     == NULL)  esl_fatal("trace creation failed");

  p7_GViterbi   (dsq, L, gm, gx, &vsc);
  if (esl_opt_GetBoolean(go, "-v")) printf("Viterbi score: %.4f\n", vsc);
  if (esl_opt_GetBoolean(go, "-v")) p7_gmx_Dump(stdout, gx, p7_DEFAULT);

  p7_GTrace     (dsq, L, gm, gx, tr);
  p7_trace_Score(tr, dsq, gm, &vsc2);
  if (esl_opt_GetBoolean(go, "-v")) p7_trace_Dump(stdout, tr, gm, dsq);

  if (esl_FCompare_old(vsc, vsc2, 1e-5) != eslOK)  esl_fatal("trace score and Viterbi score don't agree.");

  p7_GForward   (dsq, L, gm, gx, &fsc);
  if (esl_opt_GetBoolean(go, "-v")) printf("Forward score: %.4f\n", fsc);
  if (esl_opt_GetBoolean(go, "-v")) p7_gmx_Dump(stdout, gx, p7_DEFAULT);

  p7_trace_Destroy(tr);
  p7_gmx_Destroy(gx);
  free(dsq);
  p7_profile_Destroy(gm);
  p7_bg_Destroy(bg);
  p7_hmm_Destroy(hmm);
  esl_msa_Destroy(msa);
  p7_prior_Destroy(pri);
  esl_alphabet_Destroy(abc);
  return;
}

/* Viterbi validation is done by comparing the returned score
 * to the score of the optimal trace. Not foolproof, but catches
 * many kinds of errors.
 *
 * Another check is that the average score should be <= 0,
 * since the random sequences are drawn from the null model.
 */
static void
utest_viterbi(ESL_GETOPTS *go, ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg, P7_PROFILE *gm, int nseq, int L)
{
  float     avg_sc = 0.;
  char      errbuf[eslERRBUFSIZE];
  ESL_DSQ  *dsq = NULL;
  P7_GMX   *gx  = NULL;
  P7_TRACE *tr  = NULL;
  int       idx;
  float     sc1, sc2;

  if ((dsq    = malloc(sizeof(ESL_DSQ) *(L+2))) == NULL)  esl_fatal("malloc failed");
  if ((tr     = p7_trace_Create())              == NULL)  esl_fatal("trace creation failed");
  if ((gx     = p7_gmx_Create(gm->M, L, L, p7G_NSCELLS)) == NULL)  esl_fatal("matrix creation failed");

  for (idx = 0; idx < nseq; idx++)
    {
      if (esl_rsq_xfIID(r, bg->f, abc->K, L, dsq) != eslOK) esl_fatal("seq generation failed");
      if (p7_GViterbi(dsq, L, gm, gx, &sc1)       != eslOK) esl_fatal("viterbi failed");
      if (p7_GTrace  (dsq, L, gm, gx, tr)         != eslOK) esl_fatal("trace failed");
      if (p7_trace_Validate(tr, abc, dsq, errbuf) != eslOK) esl_fatal("trace invalid:\n%s", errbuf);
      if (p7_trace_Score(tr, dsq, gm, &sc2)       != eslOK) esl_fatal("trace score failed");
      if (esl_FCompare(sc1, sc2, 1e-5, 1e-4)          != eslOK) esl_fatal("Trace score != Viterbi score");
      if (p7_bg_NullOne(bg, dsq, L, &sc2)         != eslOK) esl_fatal("null score failed");

      avg_sc += (sc1 - sc2);

      if (esl_opt_GetBoolean(go, "--vv"))
        printf("utest_viterbi: Viterbi score: %.4f (null %.4f) (total so far: %.4f)\n", sc1, sc2, avg_sc);

      p7_trace_Reuse(tr);
    }

  avg_sc /= (float) nseq;
  if (avg_sc > 0.) esl_fatal("Viterbi scores have positive expectation (%f nats)", avg_sc);

  p7_gmx_Destroy(gx);
  p7_trace_Destroy(tr);
  free(dsq);
  return;
}

/* utest_free_flanks():
 *
 * Make every N and C cost of a profile's target length model 0 and
 * turn J off, so p7_GViterbi() scores only a path's entry, the path
 * itself and its exit.
 */
static void
utest_free_flanks(P7_PROFILE *gm)
{
  gm->xsc[p7P_N][p7P_LOOP] = gm->xsc[p7P_N][p7P_MOVE] = 0.;
  gm->xsc[p7P_C][p7P_LOOP] = gm->xsc[p7P_C][p7P_MOVE] = 0.;
  gm->xsc[p7P_E][p7P_MOVE] = 0.;
  gm->xsc[p7P_E][p7P_LOOP] = -eslINFINITY;
  gm->xsc[p7P_J][p7P_LOOP] = gm->xsc[p7P_J][p7P_MOVE] = -eslINFINITY;
}

/* utest_set_tflanks():
 *
 * Special transitions of <tp> with every N and C cost and E->C at 0.
 * H is entered at cost <hop> (E->H) and passes over model positions
 * and leaves for B at no cost. A <hop> of -eslINFINITY turns H off.
 */
static void
utest_set_tflanks(P7_TPROFILE *tp, float hop)
{
  tp->xsc[p7P_N][p7P_LOOP] = tp->xsc[p7P_N][p7P_MOVE] = 0.;
  tp->xsc[p7P_C][p7P_LOOP] = tp->xsc[p7P_C][p7P_MOVE] = 0.;
  tp->xsc[p7P_E][p7P_MOVE] = 0.;
  tp->xsc[p7P_E][p7P_LOOP] = hop;
  tp->xsc[p7P_H][p7P_LOOP] = tp->xsc[p7P_H][p7P_MOVE] = (hop == -eslINFINITY ? -eslINFINITY : 0.);
}

/* utest_repeat_hmm():
 *
 * Make an HMM of 2M nodes holding two copies of <hmm>, one after the
 * other. Node M, the last node of the first copy, takes the transitions
 * of node M-1 so that the copies are joined like internal nodes.
 */
static P7_HMM *
utest_repeat_hmm(const P7_HMM *hmm)
{
  P7_HMM *hmm2 = NULL;
  int     M    = hmm->M;
  int     K    = hmm->abc->K;
  int     k;

  if ((hmm2 = p7_hmm_Create(2*M, hmm->abc)) == NULL) esl_fatal("failed to create repeat HMM");
  hmm2->fsprob = hmm->fsprob;

  esl_vec_FCopy(hmm->ins[0], K,                hmm2->ins[0]);
  esl_vec_FCopy(hmm->t[0],   p7H_NTRANSITIONS, hmm2->t[0]);
  for (k = 1; k <= M; k++)
    {
      esl_vec_FCopy(hmm->mat[k], K,                hmm2->mat[k]);
      esl_vec_FCopy(hmm->ins[k], K,                hmm2->ins[k]);
      esl_vec_FCopy(hmm->t[k],   p7H_NTRANSITIONS, hmm2->t[k]);

      esl_vec_FCopy(hmm->mat[k], K,                hmm2->mat[k+M]);
      esl_vec_FCopy(hmm->ins[k], K,                hmm2->ins[k+M]);
      esl_vec_FCopy(hmm->t[k],   p7H_NTRANSITIONS, hmm2->t[k+M]);
    }
  esl_vec_FCopy(hmm->t[M-1], p7H_NTRANSITIONS, hmm2->t[M]);

  p7_hmm_SetName(hmm2, "repeat-hmm");
  p7_hmm_SetCtime(hmm2);
  p7_hmm_SetConsensus(hmm2, NULL);
  return hmm2;
}

/* utest_transposed():
 *
 * With J off, H off, and all N and C costs 0 in both, p7_GViterbi()
 * and p7_GViterbi_Transposed() find the best single path through the
 * same M, I and D states with the same entry and exit scores, so their
 * scores must agree. The score of the p7_GTrace_Transposed() trace
 * must agree too. Half the targets are emitted by <hmm> and half are
 * sampled from the null model. <mode> is p7_UNILOCAL or p7_UNIGLOCAL.
 */
static void
utest_transposed(ESL_GETOPTS *go, ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg, P7_HMM *hmm, int mode, int nseq, int L)
{
  char        *msg     = "transposed Viterbi unit test failed";
  P7_PROFILE  *gm_emit = NULL;
  P7_PROFILE  *gm      = NULL;
  P7_TPROFILE *tp      = NULL;
  ESL_SQ      *sq      = NULL;
  P7_GMX      *gx      = NULL;
  P7_GMX      *gxt     = NULL;
  P7_TRACE    *tr      = NULL;
  float        sc1, sc2, sc3;
  int          idx;

  if ((gm_emit = p7_profile_Create(hmm->M, abc))                  == NULL)  esl_fatal("%s: profile creation failed", msg);
  if ((gm      = p7_profile_Create(hmm->M, abc))                  == NULL)  esl_fatal("%s: profile creation failed", msg);
  if (p7_ProfileConfig(hmm, bg, gm_emit, L, mode)                 != eslOK) esl_fatal("%s: profile config failed", msg);
  if (p7_ProfileConfig(hmm, bg, gm,      L, mode)                 != eslOK) esl_fatal("%s: profile config failed", msg);
  if ((tp      = p7_tprofile_Create(hmm->M, abc))                 == NULL)  esl_fatal("%s: transposed profile creation failed", msg);
  if ((sq      = esl_sq_CreateDigital(abc))                       == NULL)  esl_fatal("%s: sequence creation failed", msg);
  if ((gx      = p7_gmx_Create(hmm->M, L, L, p7G_NSCELLS))        == NULL)  esl_fatal("%s: matrix creation failed", msg);
  if ((gxt     = p7_gmx_Create(L, hmm->M, hmm->M, p7G_NSCELLS))   == NULL)  esl_fatal("%s: matrix creation failed", msg);
  if ((tr      = p7_trace_Create())                               == NULL)  esl_fatal("%s: trace creation failed", msg);

  utest_free_flanks(gm);
  if (p7_tprofile_Convert(gm, tp) != eslOK) esl_fatal("%s: transposed profile conversion failed", msg);
  utest_set_tflanks(tp, -eslINFINITY);

  for (idx = 0; idx < nseq; idx++)
    {
      if (idx % 2 == 0)
        {
          if (p7_ProfileEmit(r, hmm, gm_emit, bg, sq, NULL)    != eslOK) esl_fatal("%s: emission failed", msg);
        }
      else
        {
          if (esl_sq_GrowTo(sq, L)                             != eslOK) esl_fatal("%s: sequence allocation failed", msg);
          if (esl_rsq_xfIID(r, bg->f, abc->K, L, sq->dsq)      != eslOK) esl_fatal("%s: sequence sampling failed", msg);
          sq->n = L;
        }

      if (p7_gmx_GrowTo(gx,  hmm->M, sq->n, sq->n)                     != eslOK) esl_fatal("%s: matrix allocation failed", msg);
      if (p7_gmx_GrowTo(gxt, sq->n, hmm->M, hmm->M)                    != eslOK) esl_fatal("%s: matrix allocation failed", msg);
      if (p7_GViterbi(sq->dsq, sq->n, gm, gx, &sc1)                    != eslOK) esl_fatal("%s: viterbi failed", msg);
      if (p7_GViterbi_Transposed(sq->dsq, sq->n, tp, gxt, &sc2)        != eslOK) esl_fatal("%s: transposed viterbi failed", msg);

      if (esl_opt_GetBoolean(go, "--vv"))
        printf("utest_transposed: L %4d  Viterbi %10.4f  transposed %10.4f\n", (int) sq->n, sc1, sc2);
      if (esl_FCompare_old(sc1, sc2, 1e-5) != eslOK)
        esl_fatal("%s: Viterbi score %f != transposed Viterbi score %f (L %d)", msg, sc1, sc2, (int) sq->n);

      if (p7_GTrace_Transposed(sq->dsq, sq->n, tp, gxt, tr)       != eslOK) esl_fatal("%s: transposed trace failed", msg);
      if (p7_trace_Score(tr, sq->dsq, gm, &sc3)                   != eslOK) esl_fatal("%s: trace score failed", msg);
      /* Relative 1e-4, not 1e-5: at a near-tie the traceback can take a slightly worse predecessor */
      if (esl_FCompare(sc2, sc3, 1e-4, 1e-4) != eslOK)
        esl_fatal("%s: transposed Viterbi score %f != its trace score %f (L %d)", msg, sc2, sc3, (int) sq->n);

      p7_trace_Reuse(tr);
      esl_sq_Reuse(sq);
    }

  p7_trace_Destroy(tr);
  p7_gmx_Destroy(gxt);
  p7_gmx_Destroy(gx);
  esl_sq_Destroy(sq);
  p7_tprofile_Destroy(tp);
  p7_profile_Destroy(gm);
  p7_profile_Destroy(gm_emit);
  return;
}

/* utest_transposed_hop():
 *
 * H reuses target residues. A model holding two copies of <hmm> is
 * aligned to a target emitted by one copy. Entries into both profiles
 * are made free, so a path scores the same in either copy. Turning H
 * on can only raise the score; and with H on, the best single path of
 * <hmm> can be aligned in the first copy, hop, and be aligned again to
 * the same residues in the second copy, so the score is at least twice
 * the single-path score plus the hop cost. The trace of the H-on score
 * must have that score and more than one segment.
 */
static void
utest_transposed_hop(ESL_GETOPTS *go, ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg, P7_HMM *hmm, int nseq, int L)
{
  char        *msg     = "transposed Viterbi hop unit test failed";
  P7_HMM      *hmm2    = NULL;
  P7_PROFILE  *gm_emit = NULL;
  P7_PROFILE  *gm      = NULL;
  P7_PROFILE  *gm2     = NULL;
  P7_TPROFILE *tp      = NULL;
  P7_TPROFILE *tp2     = NULL;
  ESL_SQ      *sq      = NULL;
  P7_GMX      *gxt     = NULL;
  P7_TRACE    *tr      = NULL;
  float        hop     = -2.;
  float        sc1, sc_off, sc_on, sc_tr;
  float        bound;
  int          nseg;
  int          idx;
  int          k;
  int          z;

  hmm2 = utest_repeat_hmm(hmm);
  if ((gm_emit = p7_profile_Create(hmm->M,  abc))                   == NULL)  esl_fatal("%s: profile creation failed", msg);
  if ((gm      = p7_profile_Create(hmm->M,  abc))                   == NULL)  esl_fatal("%s: profile creation failed", msg);
  if ((gm2     = p7_profile_Create(hmm2->M, abc))                   == NULL)  esl_fatal("%s: profile creation failed", msg);
  if (p7_ProfileConfig(hmm,  bg, gm_emit, L, p7_UNIGLOCAL)          != eslOK) esl_fatal("%s: profile config failed", msg);
  if (p7_ProfileConfig(hmm,  bg, gm,      L, p7_UNILOCAL)           != eslOK) esl_fatal("%s: profile config failed", msg);
  if (p7_ProfileConfig(hmm2, bg, gm2,     L, p7_UNILOCAL)           != eslOK) esl_fatal("%s: profile config failed", msg);
  if ((tp      = p7_tprofile_Create(hmm->M,  abc))                  == NULL)  esl_fatal("%s: transposed profile creation failed", msg);
  if ((tp2     = p7_tprofile_Create(hmm2->M, abc))                  == NULL)  esl_fatal("%s: transposed profile creation failed", msg);
  if ((sq      = esl_sq_CreateDigital(abc))                         == NULL)  esl_fatal("%s: sequence creation failed", msg);
  if ((gxt     = p7_gmx_Create(L, hmm2->M, hmm2->M, p7G_NSCELLS))   == NULL)  esl_fatal("%s: matrix creation failed", msg);
  if ((tr      = p7_trace_Create())                                 == NULL)  esl_fatal("%s: trace creation failed", msg);

  for (k = 0; k < gm->M;  k++) p7P_TSC(gm,  k, p7P_BM) = 0.;
  for (k = 0; k < gm2->M; k++) p7P_TSC(gm2, k, p7P_BM) = 0.;

  if (p7_tprofile_Convert(gm,  tp)  != eslOK) esl_fatal("%s: transposed profile conversion failed", msg);
  if (p7_tprofile_Convert(gm2, tp2) != eslOK) esl_fatal("%s: transposed profile conversion failed", msg);
  utest_set_tflanks(tp, -eslINFINITY);

  for (idx = 0; idx < nseq; idx++)
    {
      if (p7_ProfileEmit(r, hmm, gm_emit, bg, sq, NULL)                      != eslOK) esl_fatal("%s: emission failed", msg);
      if (p7_gmx_GrowTo(gxt, sq->n, hmm2->M, hmm2->M)                        != eslOK) esl_fatal("%s: matrix allocation failed", msg);

      if (p7_GViterbi_Transposed(sq->dsq, sq->n, tp,  gxt, &sc1)    != eslOK) esl_fatal("%s: transposed viterbi failed", msg);

      utest_set_tflanks(tp2, -eslINFINITY);
      if (p7_GViterbi_Transposed(sq->dsq, sq->n, tp2, gxt, &sc_off) != eslOK) esl_fatal("%s: transposed viterbi failed", msg);

      utest_set_tflanks(tp2, hop);
      if (p7_GViterbi_Transposed(sq->dsq, sq->n, tp2, gxt, &sc_on)  != eslOK) esl_fatal("%s: transposed viterbi failed", msg);

      bound = 2. * sc1 + hop;
      if (esl_opt_GetBoolean(go, "--vv"))
        printf("utest_transposed_hop: L %4d  one copy %10.4f  two copies: H off %10.4f, H on %10.4f (bound %10.4f)\n", (int) sq->n, sc1, sc_off, sc_on, bound);
      if (sc_on < sc_off - 1e-4 * fabs(sc_off) - 1e-4)
        esl_fatal("%s: score with H on (%f) is below the score with H off (%f)", msg, sc_on, sc_off);
      if (sc_on < bound - 1e-4 * fabs(bound) - 1e-4)
        esl_fatal("%s: score with H on (%f) is below two copies of the single path (%f)", msg, sc_on, bound);

      /* p7_trace_Score() takes special transitions from the profile, so gm2 gets tp2's */
      esl_vec_FCopy(tp2->xsc[0], p7P_NXSTATES * p7P_NXTRANS, gm2->xsc[0]);
      if (p7_GTrace_Transposed(sq->dsq, sq->n, tp2, gxt, tr) != eslOK) esl_fatal("%s: transposed trace failed", msg);
      if (p7_trace_Score(tr, sq->dsq, gm2, &sc_tr)           != eslOK) esl_fatal("%s: trace score failed", msg);
      /* Relative 1e-4, not 1e-5: at a near-tie the traceback can take a slightly worse predecessor */
      if (esl_FCompare(sc_on, sc_tr, 1e-4, 1e-4) != eslOK)
        esl_fatal("%s: transposed Viterbi score %f != its trace score %f", msg, sc_on, sc_tr);

      for (nseg = 0, z = 0; z < tr->N; z++)
        if (tr->st[z] == p7T_B) nseg++;
      if (esl_opt_GetBoolean(go, "--vv"))
        printf("utest_transposed_hop: trace has %d segments\n", nseg);
      if (nseg < 2) esl_fatal("%s: trace with H on has %d segment(s)", msg, nseg);

      p7_trace_Reuse(tr);
      esl_sq_Reuse(sq);
    }

  p7_trace_Destroy(tr);
  p7_gmx_Destroy(gxt);
  esl_sq_Destroy(sq);
  p7_tprofile_Destroy(tp2);
  p7_tprofile_Destroy(tp);
  p7_profile_Destroy(gm2);
  p7_profile_Destroy(gm);
  p7_profile_Destroy(gm_emit);
  p7_hmm_Destroy(hmm2);
  return;
}

#endif /*p7GENERIC_VITERBI_TESTDRIVE*/
/*----------------- end, unit tests -----------------------------*/


/*****************************************************************
 * 5. Test driver.
 *****************************************************************/
/* gcc -g -Wall -Dp7GENERIC_VITERBI_TESTDRIVE -I. -I../easel -L. -L../easel -o generic_viterbi_utest generic_viterbi.c -lhmmer -leasel -lm
 */
#ifdef p7GENERIC_VITERBI_TESTDRIVE
#include "easel.h"
#include "esl_getopts.h"
#include "esl_msa.h"

#include "p7_config.h"
#include "bath.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",           0 },
  { "-s",        eslARG_INT,     "42", NULL, NULL,  NULL,  NULL, NULL, "set random number seed to <n>",                  0 },
  { "-v",        eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "be verbose",                                     0 },
  { "--vv",      eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "be very verbose",                                0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "unit test driver for the generic Viterbi implementation";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go    = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);
  ESL_RANDOMNESS *r    = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abc  = NULL;
  P7_HMM         *hmm  = NULL;
  P7_PROFILE     *gm   = NULL;
  P7_BG          *bg   = NULL;
  int             M    = 100;
  int             L    = 200;
  int             nseq = 20;
  char            errbuf[eslERRBUFSIZE];

  p7_FLogsumInit();
  if ((abc = esl_alphabet_Create(eslAMINO))         == NULL)  esl_fatal("failed to create alphabet");
  if (p7_hmm_Sample(r, M, abc, &hmm)                != eslOK) esl_fatal("failed to sample an HMM");
  if ((bg = p7_bg_Create(abc))                      == NULL)  esl_fatal("failed to create null model");
  if ((gm = p7_profile_Create(hmm->M, abc))         == NULL)  esl_fatal("failed to create profile");
  if (p7_ProfileConfig(hmm, bg, gm, L, p7_LOCAL)    != eslOK) esl_fatal("failed to config profile");
  if (p7_hmm_Validate    (hmm, errbuf, 0.0001)      != eslOK) esl_fatal("whoops, HMM is bad!: %s", errbuf);
  if (p7_profile_Validate(gm,  errbuf, 0.0001)      != eslOK) esl_fatal("whoops, profile is bad!: %s", errbuf);

  utest_basic         (go);
  utest_viterbi       (go, r, abc, bg, gm, nseq, L);
  utest_transposed    (go, r, abc, bg, hmm, p7_UNILOCAL,  nseq, L);
  utest_transposed    (go, r, abc, bg, hmm, p7_UNIGLOCAL, nseq, L);
  utest_transposed_hop(go, r, abc, bg, hmm, nseq, L);

  p7_profile_Destroy(gm);
  p7_bg_Destroy(bg);
  p7_hmm_Destroy(hmm);
  esl_alphabet_Destroy(abc);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*p7GENERIC_VITERBI_TESTDRIVE*/
/*-------------------- end, test driver -------------------------*/




/*****************************************************************
 * 6. Example
 *****************************************************************/
/* This is essentially identical to the vtrace example. */
#ifdef p7GENERIC_VITERBI_EXAMPLE
/*
   gcc -g -O3 -Dp7GENERIC_VITERBI_EXAMPLE -I. -I../easel -L. -L../easel -o generic_viterbi_example generic_viterbi.c -lhmmer -leasel -lm
 */
#include "p7_config.h"

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "bath.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",             0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <hmmfile> <seqfile>";
static char banner[] = "example of generic Viterbi";


int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go      = p7_CreateDefaultApp(options, 2, argc, argv, banner, usage);
  char           *hmmfile = esl_opt_GetArg(go, 1);
  char           *seqfile = esl_opt_GetArg(go, 2);
  ESL_ALPHABET   *abc     = NULL;
  P7_HMMFILE     *hfp     = NULL;
  P7_HMM         *hmm     = NULL;
  P7_BG          *bg      = NULL;
  P7_PROFILE     *gm      = NULL;
  P7_GMX         *fwd     = NULL;
  ESL_SQ         *sq      = NULL;
  ESL_SQFILE     *sqfp    = NULL;
  P7_TRACE       *tr      = NULL;
  int             format  = eslSQFILE_UNKNOWN;
  char            errbuf[eslERRBUFSIZE];
  float           sc;
  int             d;
  int             status;

  /* Read in one HMM */
  if (p7_hmmfile_OpenE(hmmfile, NULL, &hfp, NULL) != eslOK) p7_Fail("Failed to open HMM file %s", hmmfile);
  if (p7_hmmfile_Read(hfp, &abc, &hmm)            != eslOK) p7_Fail("Failed to read HMM");
  p7_hmmfile_Close(hfp);

  /* Read in one sequence */
  sq     = esl_sq_CreateDigital(abc);
  status = esl_sqfile_Open(seqfile, format, NULL, &sqfp);
  if      (status == eslENOTFOUND) p7_Fail("No such file.");
  else if (status == eslEFORMAT)   p7_Fail("Format unrecognized.");
  else if (status == eslEINVAL)    p7_Fail("Can't autodetect stdin or .gz.");
  else if (status != eslOK)        p7_Fail("Open failed, code %d.", status);
  if  (esl_sqio_Read(sqfp, sq) != eslOK) p7_Fail("Failed to read sequence");
  esl_sqfile_Close(sqfp);

  /* Configure a profile from the HMM */
  bg = p7_bg_Create(abc);
  p7_bg_SetLength(bg, sq->n);
  gm = p7_profile_Create(hmm->M, abc);
  p7_ProfileConfig(hmm, bg, gm, sq->n, p7_LOCAL);

  /* Allocate matrix and a trace */
  fwd = p7_gmx_Create(gm->M, sq->n, sq->n, p7G_NSCELLS);
  tr  = p7_trace_Create();

  /* Run Viterbi; do traceback */
  p7_GViterbi (sq->dsq, sq->n, gm, fwd, &sc);
  p7_GTrace   (sq->dsq, sq->n, gm, fwd, tr);

  /* Dump and validate the trace. */
  p7_trace_Dump(stdout, tr, gm, sq->dsq);
  if (p7_trace_Validate(tr, abc, sq->dsq, errbuf) != eslOK) p7_Die("trace fails validation:\n%s\n", errbuf);

  /* Domain info in the trace. */
  p7_trace_Index(tr);
  printf("# Viterbi: %d domains : ", tr->ndom);
  for (d = 0; d < tr->ndom; d++) printf("%6d %6d %6d %6d  ", tr->sqfrom[d], tr->sqto[d], tr->hmmfrom[d], tr->hmmto[d]);
  printf("\n");

  /* Cleanup */
  p7_trace_Destroy(tr);
  p7_gmx_Destroy(fwd);
  p7_profile_Destroy(gm);
  p7_bg_Destroy(bg);
  p7_hmm_Destroy(hmm);
  esl_sq_Destroy(sq);
  esl_alphabet_Destroy(abc);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*p7GENERIC_VITERBI_EXAMPLE*/
/*-------------------- end, example -----------------------------*/


