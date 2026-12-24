/* Checkpointed transposed Viterbi dispatcher.
 * Provides the non-suffixed p7_Viterbi_TransposedChk() and
 * p7_Viterbi_TransposedTraceChk() declared in impl_avx.h. Delegates to
 * the fastest available ISA implementation (viterbi_tp_chk_avx.c,
 * viterbi_tp_chk_sse.c).
 *
 * Contents:
 *    1. Dispatchers.
 *    2. Unit tests.
 *    3. Test driver.
 *    4. Benchmark driver.
 */

#include "p7_config.h"

#include <math.h>

#include "easel.h"
#include "esl_cpu.h"

#include "bath.h"
#include "impl_avx.h"


/*****************************************************************
 * 1. Dispatchers.
 *****************************************************************/

/* Forward declaration of dispatcher */
static int p7_Viterbi_TransposedChk_Dispatcher(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, float *opt_sc);

/* Global function pointer, initially pointing at the dispatcher */
int (*p7_Viterbi_TransposedChk)(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, float *opt_sc) = p7_Viterbi_TransposedChk_Dispatcher;

/* Function:  p7_Viterbi_TransposedChk_Dispatcher()
 *
 * Purpose:   Self-patching dispatcher for the checkpointed transposed
 *            Viterbi fill.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if the matrix doesn't fit the comparison.
 *            <eslEMEM> on allocation failure.
 */
static int
p7_Viterbi_TransposedChk_Dispatcher(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, float *opt_sc)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_Viterbi_TransposedChk = p7_Viterbi_TransposedChk_avx; return p7_Viterbi_TransposedChk_avx(dsq, L, otp, cx, opt_sc); }
#endif
#ifdef eslENABLE_SSE
  p7_Viterbi_TransposedChk = p7_Viterbi_TransposedChk_sse;
  return p7_Viterbi_TransposedChk_sse(dsq, L, otp, cx, opt_sc);
#else
  p7_Die("p7_Viterbi_TransposedChk: no SIMD implementation available");
  return eslENORESULT;
#endif
}


/* Forward declaration of dispatcher */
static int p7_Viterbi_TransposedTraceChk_Dispatcher(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, P7_TRACE *tr);

/* Global function pointer, initially pointing at the dispatcher */
int (*p7_Viterbi_TransposedTraceChk)(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, P7_TRACE *tr) = p7_Viterbi_TransposedTraceChk_Dispatcher;

/* Function:  p7_Viterbi_TransposedTraceChk_Dispatcher()
 *
 * Purpose:   Self-patching dispatcher for the checkpointed transposed
 *            Viterbi traceback.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if the matrix isn't filled for this comparison.
 *            <eslFAIL>   if traceback fails.
 *            <eslEMEM>   on allocation failure.
 */
static int
p7_Viterbi_TransposedTraceChk_Dispatcher(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, P7_TRACE *tr)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_Viterbi_TransposedTraceChk = p7_Viterbi_TransposedTraceChk_avx; return p7_Viterbi_TransposedTraceChk_avx(dsq, L, otp, cx, tr); }
#endif
#ifdef eslENABLE_SSE
  p7_Viterbi_TransposedTraceChk = p7_Viterbi_TransposedTraceChk_sse;
  return p7_Viterbi_TransposedTraceChk_sse(dsq, L, otp, cx, tr);
#else
  p7_Die("p7_Viterbi_TransposedTraceChk: no SIMD implementation available");
  return eslENORESULT;
#endif
}

/* Function:  p7_viterbi_tp_chk_Resolve()
 * Synopsis:  Point this file's dispatched functions at their versions for this CPU.
 *
 * Purpose:   Make the choice the dispatchers above make, for both of
 *            them at once: the AVX version if the CPU has AVX, else the
 *            SSE version. Called by p7_impl_Resolve().
 */
void
p7_viterbi_tp_chk_Resolve(void)
{
#ifdef eslENABLE_SSE
  p7_Viterbi_TransposedChk      = p7_Viterbi_TransposedChk_sse;
  p7_Viterbi_TransposedTraceChk = p7_Viterbi_TransposedTraceChk_sse;
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) {
    p7_Viterbi_TransposedChk      = p7_Viterbi_TransposedChk_avx;
    p7_Viterbi_TransposedTraceChk = p7_Viterbi_TransposedTraceChk_avx;
  }
#endif
}



/*****************************************************************
 * 2. Unit tests.
 *****************************************************************/
#ifdef p7VITERBI_TP_CHK_TESTDRIVE

#include "esl_getopts.h"
#include "esl_random.h"
#include "esl_randomseq.h"
#include "esl_vectorops.h"

/* utest_sample_target()
 *
 * Sample a target into <sq>: emitted by <gm_emit> from <hmm>, which has
 * no flanking residues; the same with its two halves swapped, so that the model's first half aligns
 * after its second half and an alignment of both needs a hop; or
 * sampled from the null model, <L> residues long. A model of one
 * position gets null model targets only, since p7_ProfileEmit() can't
 * emit from it. Then about 1 residue
 * in 20 becomes a degenerate residue code, so that lookups reach every
 * table of a transposed profile row.
 */
static void
utest_sample_target(ESL_RANDOMNESS *r, const ESL_ALPHABET *abc, P7_BG *bg, P7_HMM *hmm, P7_PROFILE *gm_emit,
                    int kind, int L, ESL_SQ *sq)
{
  char    *msg = "utest_sample_target failed";
  ESL_DSQ *tmp = NULL;
  int      half;
  int      i;

  esl_sq_Reuse(sq);
  if (kind < 2 && hmm->M > 1)
    {
      if (p7_ProfileEmit(r, hmm, gm_emit, bg, sq, NULL) != eslOK) esl_fatal("%s: emission failed", msg);
      if (kind == 1)
        {
          if (esl_abc_dsqdup(sq->dsq, sq->n, &tmp) != eslOK) esl_fatal("%s: sequence copy failed", msg);
          half = sq->n / 2;
          for (i = 1; i <= sq->n - half; i++) sq->dsq[i] = tmp[half + i];
          for (i = 1; i <= half; i++)         sq->dsq[sq->n - half + i] = tmp[i];
          free(tmp);
        }
    }
  else
    {
      if (esl_sq_GrowTo(sq, L)                        != eslOK) esl_fatal("%s: sequence allocation failed", msg);
      if (esl_rsq_xfIID(r, bg->f, abc->K, L, sq->dsq) != eslOK) esl_fatal("%s: sequence sampling failed", msg);
      sq->n = L;
    }

  for (i = 1; i <= sq->n; i++)
    if (esl_rnd_Roll(r, 20) == 0)
      sq->dsq[i] = abc->K + 1 + esl_rnd_Roll(r, abc->Kp - abc->K - 3);   /* degenerate codes, not gap, '*' or '~' */
}

/* Calls of the _sse or _avx versions, chosen by <use_sse>, so that an
 * AVX CPU tests both.
 */
static P7_OTPROFILE *
utest_otp_create(int use_sse, const P7_PROFILE *gm)
{
  P7_OTPROFILE *otp = NULL;

#ifdef eslENABLE_SSE
  if (use_sse && (otp = p7_otprofile_Create_sse(gm->M, gm->abc)) != NULL && p7_otprofile_Convert_sse(gm, otp) != eslOK) esl_fatal("SSE conversion failed");
#endif
#ifdef eslENABLE_AVX
  if (! use_sse && (otp = p7_otprofile_Create_avx(gm->M, gm->abc)) != NULL && p7_otprofile_Convert_avx(gm, otp) != eslOK) esl_fatal("AVX conversion failed");
#endif
  if (otp == NULL) esl_fatal("SIMD transposed profile creation failed");
  return otp;
}

static void
utest_otp_destroy(int use_sse, P7_OTPROFILE *otp)
{
#ifdef eslENABLE_SSE
  if (use_sse) p7_otprofile_Destroy_sse(otp);
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) p7_otprofile_Destroy_avx(otp);
#endif
}

static P7_CHKOMX *
utest_cx_create(int use_sse)
{
  P7_CHKOMX *cx = NULL;

#ifdef eslENABLE_SSE
  if (use_sse) cx = p7_chkomx_Create_sse(1, 1, 1, 1, p7X_NSCELLS, p7_CHK_FORWARD);
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) cx = p7_chkomx_Create_avx(1, 1, 1, 1, p7X_NSCELLS, p7_CHK_FORWARD);
#endif
  if (cx == NULL) esl_fatal("checkpointed matrix creation failed");
  return cx;
}

static void
utest_cx_destroy(int use_sse, P7_CHKOMX *cx)
{
#ifdef eslENABLE_SSE
  if (use_sse) p7_chkomx_Destroy_sse(cx);
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) p7_chkomx_Destroy_avx(cx);
#endif
}

static int
utest_cx_grow(int use_sse, P7_CHKOMX *cx, int L, int M, int blockR)
{
#ifdef eslENABLE_SSE
  if (use_sse) return p7_chkomx_GrowTo_sse(cx, L, M, blockR);
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) return p7_chkomx_GrowTo_avx(cx, L, M, blockR);
#endif
  return eslENORESULT;
}

static float
utest_cell(int use_sse, const P7_CHKOMX *cx, int s, int k, int i)
{
#ifdef eslENABLE_SSE
  if (use_sse) return p7_chkomx_FGetMDI_sse(cx, s, k, i);
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) return p7_chkomx_FGetMDI_avx(cx, s, k, i);
#endif
  return 0.;
}

static int
utest_fill(int use_sse, const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, float *opt_sc)
{
#ifdef eslENABLE_SSE
  if (use_sse) return p7_Viterbi_TransposedChk_sse(dsq, L, otp, cx, opt_sc);
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) return p7_Viterbi_TransposedChk_avx(dsq, L, otp, cx, opt_sc);
#endif
  return eslENORESULT;
}

static int
utest_trace(int use_sse, const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, P7_TRACE *tr)
{
#ifdef eslENABLE_SSE
  if (use_sse) return p7_Viterbi_TransposedTraceChk_sse(dsq, L, otp, cx, tr);
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) return p7_Viterbi_TransposedTraceChk_avx(dsq, L, otp, cx, tr);
#endif
  return eslENORESULT;
}

/* utest_chk()
 *
 * For a model of <M> positions configured in <mode>, with hops if
 * <hop>, and <nseq> targets from utest_sample_target():
 *
 * With the _sse versions if <use_sse>, else the _avx versions:
 *
 *   - p7_Viterbi_TransposedChk() with all rows in one block agrees
 *     with p7_GViterbi_Transposed(), using a P7_TPROFILE made from the
 *     same profile, up to rounding (relative 1e-5): the generic code
 *     and the SIMD code are compiled differently, so their scores need
 *     not be identical. The traces of both, from
 *     p7_Viterbi_TransposedTraceChk() and p7_GTrace_Transposed(),
 *     score their Viterbi scores by p7_trace_Score() within a looser
 *     relative 1e-4: the traceback takes the first predecessor that
 *     matches within its tolerance, which at a near-tie can be a
 *     slightly worse one, so a trace can score a little below the
 *     Viterbi score.
 *   - At several block sizes, the checkpointed fill and trace are
 *     identical to the one-block fill and trace: the same score, the
 *     same special states on every row, the same M, D and I values on
 *     the rows of the last block, which are the rows in memory after
 *     the fill, and the same trace.
 *
 * Without hops, no trace may have more than one segment. If
 * <need_hop>, the model is ungapped, so that its emitted targets align
 * well enough to pay for a hop, and at least one trace must have more
 * than one segment. Otherwise the model comes from p7_hmm_Sample(),
 * whose insert states the targets use.
 *
 * The P7_CHKOMXs are grown with the target length in place of the
 * model's and the other way around.
 */
static void
utest_chk(ESL_GETOPTS *go, ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg, int M, int L, int mode, int hop, int need_hop, int nseq, int use_sse)
{
  char          msg[]   = "utest_chk failed";
  P7_HMM       *hmm     = NULL;
  P7_PROFILE   *gm_emit = NULL;
  P7_PROFILE   *gm      = NULL;
  P7_TPROFILE  *tp      = NULL;
  P7_OTPROFILE *otp     = NULL;
  ESL_SQ       *sq      = esl_sq_CreateDigital(abc);
  P7_GMX       *gxt     = NULL;
  P7_CHKOMX    *cx1     = NULL;
  P7_CHKOMX    *cx      = NULL;
  P7_TRACE     *tr_g    = p7_trace_Create();
  P7_TRACE     *tr_1    = p7_trace_Create();
  P7_TRACE     *tr_c    = p7_trace_Create();
  float         r_tol   = 1e-5;
  float         a_tol   = 1e-4;
  float         tr_tol  = 1e-4;    /* relative tolerance of a trace's score: see above */
  float         sc_g, sc_1, sc_c;
  float         tsc;
  int           blocks[7];
  int           nblocks = 7;
  int           nhop    = 0;
  int           idx, bi, blockR;
  int           b, end;
  int           k, i, s;
  int           pos;
  int           nseg;
  int           status;

  blocks[0] = 1;
  blocks[1] = 2;
  blocks[2] = 3;
  blocks[3] = 7;
  blocks[4] = M / 4 + 1;
  blocks[5] = M;
  blocks[6] = M + 5;

  if (need_hop) status = p7_hmm_SampleUngapped(r, M, abc, &hmm);
  else          status = p7_hmm_Sample(r, M, abc, &hmm);
  if (status != eslOK) esl_fatal("%s: HMM sampling failed", msg);

  if ((gm_emit = p7_profile_Create(M, abc))                    == NULL)  esl_fatal("%s: profile creation failed", msg);
  if ((gm      = p7_profile_Create(M, abc))                    == NULL)  esl_fatal("%s: profile creation failed", msg);
  if (p7_ProfileConfig(hmm, bg, gm_emit, L, p7_UNIGLOCAL)      != eslOK) esl_fatal("%s: profile config failed", msg);
  if (p7_ReconfigLength(gm_emit, 0)                            != eslOK) esl_fatal("%s: length config failed", msg);
  if (p7_ProfileConfig(hmm, bg, gm,      L, mode)              != eslOK) esl_fatal("%s: profile config failed", msg);
  if ((tp = p7_tprofile_Create(M, abc))                        == NULL)  esl_fatal("%s: transposed profile creation failed", msg);
  if (p7_tprofile_Convert(gm, tp)                              != eslOK) esl_fatal("%s: transposed profile conversion failed", msg);
  otp = utest_otp_create(use_sse, gm);
  if (! hop) {
    p7_tprofile_ReconfigNoHop(tp);
    p7_otprofile_ReconfigNoHop(otp);
  }

  /* p7_trace_Score() takes special transitions from the profile, so gm gets the transposed ones */
  esl_vec_FCopy(otp->xsc[0], p7P_NXSTATES * p7P_NXTRANS, gm->xsc[0]);

  if ((gxt = p7_gmx_Create(L, M, M, p7G_NSCELLS))                     == NULL) esl_fatal("%s: matrix creation failed", msg);
  cx1 = utest_cx_create(use_sse);
  cx  = utest_cx_create(use_sse);

  for (idx = 0; idx < nseq; idx++)
    {
      utest_sample_target(r, abc, bg, hmm, gm_emit, idx % 3, L, sq);

      /* One block against the generic version, up to rounding */
      if (p7_gmx_GrowTo(gxt, sq->n, M, M)                             != eslOK) esl_fatal("%s: matrix allocation failed", msg);
      if (p7_GViterbi_Transposed(sq->dsq, sq->n, tp, gxt, &sc_g)      != eslOK) esl_fatal("%s: generic fill failed", msg);
      if (utest_cx_grow(use_sse, cx1, sq->n, M, M + 1)                != eslOK) esl_fatal("%s: checkpointed matrix allocation failed", msg);
      if (utest_fill(use_sse, sq->dsq, sq->n, otp, cx1, &sc_1)        != eslOK) esl_fatal("%s: one-block fill failed", msg);

      if (esl_opt_GetBoolean(go, "--vv"))
        printf("utest_chk (%s): M %4d  L %4d  generic %10.4f  SIMD %10.4f\n", use_sse ? "SSE" : "AVX", M, (int) sq->n, sc_g, sc_1);
      if (esl_FCompare(sc_g, sc_1, r_tol, a_tol) != eslOK) esl_fatal("%s: score %f != generic %f (M %d, L %d)", msg, sc_1, sc_g, M, (int) sq->n);
      for (k = 0; k <= M; k++)
        for (s = 0; s < p7G_NXCELLS; s++)
          if (esl_FCompare(gxt->xmx[k * p7G_NXCELLS + s], cx1->xmx[k * p7X_NXCELLS + s], r_tol, a_tol) != eslOK)
            esl_fatal("%s: special state %d at k=%d differs from generic", msg, s, k);

      if (sc_1 != -eslINFINITY)
        {
          if (p7_GTrace_Transposed(sq->dsq, sq->n, tp, gxt, tr_g)              != eslOK) esl_fatal("%s: generic trace failed", msg);
          if (utest_trace(use_sse, sq->dsq, sq->n, otp, cx1, tr_1)             != eslOK) esl_fatal("%s: one-block trace failed", msg);
          if (p7_trace_Score(tr_g, sq->dsq, gm, &tsc) != eslOK || esl_FCompare(sc_g, tsc, tr_tol, a_tol) != eslOK)
            esl_fatal("%s: generic trace scores %f, not %f", msg, tsc, sc_g);
          if (p7_trace_Score(tr_1, sq->dsq, gm, &tsc) != eslOK || esl_FCompare(sc_1, tsc, tr_tol, a_tol) != eslOK)
            esl_fatal("%s: SIMD trace scores %f, not %f", msg, tsc, sc_1);
        }

      /* Blocks against one block, exactly */
      for (bi = 0; bi < nblocks; bi++)
        {
          blockR = blocks[bi];
          if (utest_cx_grow(use_sse, cx, sq->n, M, blockR)                 != eslOK) esl_fatal("%s: checkpointed matrix allocation failed", msg);
          if (utest_fill(use_sse, sq->dsq, sq->n, otp, cx, &sc_c)          != eslOK) esl_fatal("%s: checkpointed fill failed", msg);

          if (sc_c != sc_1) esl_fatal("%s: score %f != one-block %f (M %d, L %d, block %d)", msg, sc_c, sc_1, M, (int) sq->n, blockR);
          for (k = 0; k <= M; k++)
            for (s = 0; s < p7X_NXCELLS; s++)
              if (cx->xmx[k * p7X_NXCELLS + s] != cx1->xmx[k * p7X_NXCELLS + s])
                esl_fatal("%s: special state %d differs at k=%d (block %d)", msg, s, k, blockR);

          b   = cx->b;
          end = ESL_MIN(M, b + blockR - 1);
          for (k = b; k <= end; k++)
            for (i = 1; i <= sq->n; i++)
              if (utest_cell(use_sse, cx, p7X_M, k, i) != utest_cell(use_sse, cx1, p7X_M, k, i) ||
                  utest_cell(use_sse, cx, p7X_D, k, i) != utest_cell(use_sse, cx1, p7X_D, k, i) ||
                  utest_cell(use_sse, cx, p7X_I, k, i) != utest_cell(use_sse, cx1, p7X_I, k, i))
                esl_fatal("%s: cell k=%d,i=%d differs (block %d)", msg, k, i, blockR);

          if (sc_1 == -eslINFINITY) continue;

          if (utest_trace(use_sse, sq->dsq, sq->n, otp, cx, tr_c) != eslOK)
            esl_fatal("%s: checkpointed trace failed (M %d, L %d, block %d)", msg, M, (int) sq->n, blockR);
          if (tr_c->N != tr_1->N) esl_fatal("%s: trace lengths %d != %d (block %d)", msg, tr_c->N, tr_1->N, blockR);
          for (pos = 0; pos < tr_1->N; pos++)
            if (tr_c->st[pos] != tr_1->st[pos] || tr_c->k[pos] != tr_1->k[pos] || tr_c->i[pos] != tr_1->i[pos])
              esl_fatal("%s: traces differ at position %d (block %d)", msg, pos, blockR);
          p7_trace_Reuse(tr_c);
        }

      for (nseg = 0, pos = 0; pos < tr_1->N; pos++)
        if (tr_1->st[pos] == p7T_B) nseg++;
      if (nseg > 1) nhop++;
      p7_trace_Reuse(tr_g);
      p7_trace_Reuse(tr_1);
    }

  if (esl_opt_GetBoolean(go, "--vv"))
    printf("utest_chk (%s): M %d, mode %d, hop %d: %d of %d traces with more than one segment\n", use_sse ? "SSE" : "AVX", M, mode, hop, nhop, nseq);
  if (need_hop && nhop == 0) esl_fatal("%s: no trace with more than one segment (M %d)", msg, M);
  if (! hop && nhop > 0)     esl_fatal("%s: trace with more than one segment without hops", msg);

  utest_cx_destroy(use_sse, cx);
  utest_cx_destroy(use_sse, cx1);
  utest_otp_destroy(use_sse, otp);
  if (gxt)     p7_gmx_Destroy(gxt);
  if (tp)      p7_tprofile_Destroy(tp);
  if (gm)      p7_profile_Destroy(gm);
  if (gm_emit) p7_profile_Destroy(gm_emit);
  if (hmm)     p7_hmm_Destroy(hmm);
  p7_trace_Destroy(tr_g);
  p7_trace_Destroy(tr_1);
  p7_trace_Destroy(tr_c);
  esl_sq_Destroy(sq);
  return;
}

/* utest_cases()
 *
 * utest_chk() for each model size, mode and alphabet tested, with the
 * _sse versions if <use_sse>, else the _avx versions.
 */
static void
utest_cases(ESL_GETOPTS *go, ESL_RANDOMNESS *r, ESL_ALPHABET *abcAA, P7_BG *bgAA, ESL_ALPHABET *abcDNA, P7_BG *bgDNA, int N, int use_sse)
{
  /*                                M    L  mode          hops   need a hop */
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_LOCAL,     TRUE,  TRUE,  N, use_sse);
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_LOCAL,     TRUE,  FALSE, N, use_sse);
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_UNILOCAL,  FALSE, FALSE, N, use_sse);
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_GLOCAL,    TRUE,  FALSE, N, use_sse);
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_UNIGLOCAL, FALSE, FALSE, N, use_sse);
  utest_chk(go, r, abcAA,  bgAA,    1,   1, p7_LOCAL,     TRUE,  FALSE, N, use_sse);
  utest_chk(go, r, abcAA,  bgAA,    3,   9, p7_LOCAL,     TRUE,  FALSE, N, use_sse);
  utest_chk(go, r, abcAA,  bgAA,  300,  17, p7_LOCAL,     TRUE,  FALSE, N, use_sse);
  utest_chk(go, r, abcDNA, bgDNA,  50, 120, p7_LOCAL,     TRUE,  FALSE, N, use_sse);
}

#endif /*p7VITERBI_TP_CHK_TESTDRIVE*/
/*----------------- end, unit tests -----------------------------*/


/*****************************************************************
 * 3. Test driver.
 *****************************************************************/
#ifdef p7VITERBI_TP_CHK_TESTDRIVE
/*
  make viterbi_tp_chk_utest
  ./viterbi_tp_chk_utest
*/
#include "esl_alphabet.h"

static ESL_OPTIONS options[] = {
  /* name    type           default env range toggles reqs incomp help                                       docgroup */
  { "-h",   eslARG_NONE,   FALSE, NULL, NULL, NULL, NULL, NULL, "show brief help on version and usage",           0 },
  { "-s",   eslARG_INT,     "42", NULL, NULL, NULL, NULL, NULL, "set random number seed to <n>",                  0 },
  { "-N",   eslARG_INT,     "12", NULL,"n>0", NULL, NULL, NULL, "number of random sequences per test",            0 },
  { "--vv", eslARG_NONE,   FALSE, NULL, NULL, NULL, NULL, NULL, "be very verbose",                                0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for the checkpointed transposed Viterbi";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go     = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);
  ESL_RANDOMNESS *r      = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abcAA  = esl_alphabet_Create(eslAMINO);
  ESL_ALPHABET   *abcDNA = esl_alphabet_Create(eslDNA);
  P7_BG          *bgAA   = p7_bg_Create(abcAA);
  P7_BG          *bgDNA  = p7_bg_Create(abcDNA);
  int             N      = esl_opt_GetInteger(go, "-N");

  p7_FLogsumInit();
  impl_Init();

#ifdef eslENABLE_SSE
  utest_cases(go, r, abcAA, bgAA, abcDNA, bgDNA, N, TRUE);
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) utest_cases(go, r, abcAA, bgAA, abcDNA, bgDNA, N, FALSE);
#endif

  p7_bg_Destroy(bgDNA);
  p7_bg_Destroy(bgAA);
  esl_alphabet_Destroy(abcDNA);
  esl_alphabet_Destroy(abcAA);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  printf("All tests passed.\n");
  return eslOK;
}
#endif /*p7VITERBI_TP_CHK_TESTDRIVE*/
/*----------------- end, test driver ----------------------------*/


/*****************************************************************
 * 4. Benchmark driver.
 *****************************************************************/
#ifdef p7VITERBI_TP_CHK_BENCHMARK
/*
  make viterbi_tp_chk_benchmark
  ./viterbi_tp_chk_benchmark -M 500 -L 300 -N 200

  Times the transposed Viterbi fill, and fill plus traceback, for a
  sampled model of <M> positions (local, with hops) and <N> targets of
  <L> residues, random or, with --emit, holding a sequence emitted by
  the model (cut to <L> if longer) in random flanking residues. With
  --ungapped the model is ungapped, so emitted targets align along most
  of it: generic p7_GViterbi_Transposed() with a full
  matrix, then p7_Viterbi_TransposedChk_sse() and _avx() (if the CPU
  has AVX) with all rows in one block and with blocks of <-b> rows
  (default the square root of M). Speeds
  are in millions of DP cells (M x L) per second of CPU time.
*/
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_random.h"
#include "esl_randomseq.h"
#include "esl_stopwatch.h"

static ESL_OPTIONS options[] = {
  /* name    type           default  env range toggles reqs incomp help                                          docgroup */
  { "-h",   eslARG_NONE,    FALSE,  NULL, NULL, NULL, NULL, NULL, "show brief help on version and usage",            0 },
  { "-s",   eslARG_INT,      "42",  NULL, NULL, NULL, NULL, NULL, "set random number seed to <n>",                   0 },
  { "-M",   eslARG_INT,     "500",  NULL,"n>0", NULL, NULL, NULL, "model length",                                    0 },
  { "-L",   eslARG_INT,     "300",  NULL,"n>0", NULL, NULL, NULL, "target length",                                   0 },
  { "-N",   eslARG_INT,     "100",  NULL,"n>0", NULL, NULL, NULL, "number of targets",                               0 },
  { "-b",   eslARG_INT,       "0",  NULL,"n>=0",NULL, NULL, NULL, "rows per block; 0 = square root of M",            0 },
  { "--emit", eslARG_NONE,  FALSE,  NULL, NULL, NULL, NULL, NULL, "targets hold a sequence emitted by the model",    0 },
  { "--ungapped", eslARG_NONE, FALSE, NULL, NULL, NULL, NULL, NULL, "sample an ungapped model",                      0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "benchmark driver for the checkpointed transposed Viterbi";

/* bench_report(): print one timing line: CPU seconds and Mc/s for <N> comparisons of <M> x <L> cells. */
static void
bench_report(const char *label, ESL_STOPWATCH *w, int M, int L, int N)
{
  double Mcs = (double) N * (double) M * (double) L * 1e-6 / w->user;

  printf("%-28s %8.3f s  %8.1f Mc/s\n", label, w->user, Mcs);
}

/* bench_isa(): time the _sse versions if <use_sse>, else the _avx
 * versions: fill, and fill plus trace, with all rows in one block and
 * with blocks of <blockR> rows.
 */
static void
bench_isa(int use_sse, const P7_PROFILE *gm, ESL_DSQ **dsq, int N, int L, int blockR, P7_TRACE *tr, ESL_STOPWATCH *w)
{
  P7_OTPROFILE *otp = NULL;
  P7_CHKOMX    *cx  = NULL;
  const char   *isa = (use_sse ? "SSE" : "AVX");
  char          label[64];
  int           blocks[2];
  float         sc;
  int           idx;
  int           bi;

  blocks[0] = gm->M + 1;
  blocks[1] = blockR;

#ifdef eslENABLE_SSE
  if (use_sse) {
    if ((otp = p7_otprofile_Create_sse(gm->M, gm->abc)) == NULL || p7_otprofile_Convert_sse(gm, otp) != eslOK) p7_Fail("SSE profile failed");
    if ((cx  = p7_chkomx_Create_sse(L, gm->M, gm->M + 1, 1, p7X_NSCELLS, p7_CHK_FORWARD)) == NULL)              p7_Fail("SSE matrix failed");
  }
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) {
    if ((otp = p7_otprofile_Create_avx(gm->M, gm->abc)) == NULL || p7_otprofile_Convert_avx(gm, otp) != eslOK) p7_Fail("AVX profile failed");
    if ((cx  = p7_chkomx_Create_avx(L, gm->M, gm->M + 1, 1, p7X_NSCELLS, p7_CHK_FORWARD)) == NULL)              p7_Fail("AVX matrix failed");
  }
#endif
  if (otp == NULL) return;

  for (bi = 0; bi < 2; bi++)
    {
#ifdef eslENABLE_SSE
      if (use_sse && p7_chkomx_GrowTo_sse(cx, L, gm->M, blocks[bi]) != eslOK) p7_Fail("matrix allocation failed");
#endif
#ifdef eslENABLE_AVX
      if (! use_sse && p7_chkomx_GrowTo_avx(cx, L, gm->M, blocks[bi]) != eslOK) p7_Fail("matrix allocation failed");
#endif

      esl_stopwatch_Start(w);
      for (idx = 0; idx < N; idx++)
        {
#ifdef eslENABLE_SSE
          if (use_sse) p7_Viterbi_TransposedChk_sse(dsq[idx], L, otp, cx, &sc);
#endif
#ifdef eslENABLE_AVX
          if (! use_sse) p7_Viterbi_TransposedChk_avx(dsq[idx], L, otp, cx, &sc);
#endif
        }
      esl_stopwatch_Stop(w);
      snprintf(label, sizeof(label), "%s fill, block %d", isa, blocks[bi]);
      bench_report(label, w, gm->M, L, N);

      esl_stopwatch_Start(w);
      for (idx = 0; idx < N; idx++)
        {
#ifdef eslENABLE_SSE
          if (use_sse) { p7_Viterbi_TransposedChk_sse(dsq[idx], L, otp, cx, &sc); p7_Viterbi_TransposedTraceChk_sse(dsq[idx], L, otp, cx, tr); }
#endif
#ifdef eslENABLE_AVX
          if (! use_sse) { p7_Viterbi_TransposedChk_avx(dsq[idx], L, otp, cx, &sc); p7_Viterbi_TransposedTraceChk_avx(dsq[idx], L, otp, cx, tr); }
#endif
          p7_trace_Reuse(tr);
        }
      esl_stopwatch_Stop(w);
      snprintf(label, sizeof(label), "%s fill+trace, block %d", isa, blocks[bi]);
      bench_report(label, w, gm->M, L, N);
    }

#ifdef eslENABLE_SSE
  if (use_sse) { p7_chkomx_Destroy_sse(cx); p7_otprofile_Destroy_sse(otp); }
#endif
#ifdef eslENABLE_AVX
  if (! use_sse) { p7_chkomx_Destroy_avx(cx); p7_otprofile_Destroy_avx(otp); }
#endif
}

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go     = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);
  ESL_RANDOMNESS *r      = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abc    = esl_alphabet_Create(eslAMINO);
  P7_BG          *bg     = p7_bg_Create(abc);
  ESL_STOPWATCH  *w      = esl_stopwatch_Create();
  P7_HMM         *hmm    = NULL;
  P7_PROFILE     *gm     = NULL;
  P7_PROFILE     *gm_emit = NULL;
  ESL_SQ         *sq     = NULL;
  P7_TPROFILE    *tp     = NULL;
  P7_GMX         *gxt    = NULL;
  P7_TRACE       *tr     = p7_trace_Create();
  ESL_DSQ       **dsq    = NULL;
  int             M      = esl_opt_GetInteger(go, "-M");
  int             L      = esl_opt_GetInteger(go, "-L");
  int             N      = esl_opt_GetInteger(go, "-N");
  int             blockR = esl_opt_GetInteger(go, "-b");
  float           sc;
  int             idx;
  int             n, start, i;
  int             z;
  int             kfirst, klast;
  double          span   = 0.;
  int             status;

  p7_FLogsumInit();
  impl_Init();
  if (blockR == 0) blockR = ESL_MAX(1, (int) sqrt((double) M));

  if (esl_opt_GetBoolean(go, "--ungapped")) status = p7_hmm_SampleUngapped(r, M, abc, &hmm);
  else                                      status = p7_hmm_Sample(r, M, abc, &hmm);
  if (status != eslOK) p7_Fail("HMM sampling failed");

  if ((gm  = p7_profile_Create(M, abc))            == NULL)  p7_Fail("profile creation failed");
  if (p7_ProfileConfig(hmm, bg, gm, L, p7_LOCAL)   != eslOK) p7_Fail("profile config failed");
  if ((tp  = p7_tprofile_Create(M, abc))           == NULL)  p7_Fail("transposed profile creation failed");
  if (p7_tprofile_Convert(gm, tp)                  != eslOK) p7_Fail("transposed profile conversion failed");
  if ((gxt = p7_gmx_Create(L, M, M, p7G_NSCELLS))  == NULL)  p7_Fail("matrix creation failed");

  if (esl_opt_GetBoolean(go, "--emit"))
    {
      if ((gm_emit = p7_profile_Create(M, abc))               == NULL)  p7_Fail("profile creation failed");
      if (p7_ProfileConfig(hmm, bg, gm_emit, L, p7_UNIGLOCAL) != eslOK) p7_Fail("profile config failed");
      if (p7_ReconfigLength(gm_emit, 0)                       != eslOK) p7_Fail("length config failed");
      if ((sq = esl_sq_CreateDigital(abc))                    == NULL)  p7_Fail("sequence creation failed");
    }

  ESL_ALLOC(dsq, sizeof(ESL_DSQ *) * N);
  for (idx = 0; idx < N; idx++)
    {
      ESL_ALLOC(dsq[idx], sizeof(ESL_DSQ) * (L + 2));
      if (esl_rsq_xfIID(r, bg->f, abc->K, L, dsq[idx]) != eslOK) p7_Fail("sequence sampling failed");
      if (sq != NULL)
        {
          esl_sq_Reuse(sq);
          if (p7_ProfileEmit(r, hmm, gm_emit, bg, sq, NULL) != eslOK) p7_Fail("emission failed");
          n     = ESL_MIN(L, sq->n);
          start = esl_rnd_Roll(r, L - n + 1);
          for (i = 1; i <= n; i++) dsq[idx][start + i] = sq->dsq[i];
        }
    }

  printf("# M %d  L %d  N %d  block %d rows  model %s  targets %s\n", M, L, N, blockR,
         (esl_opt_GetBoolean(go, "--ungapped") ? "ungapped" : "gapped"), (sq != NULL ? "emitted" : "random"));

  esl_stopwatch_Start(w);
  for (idx = 0; idx < N; idx++) p7_GViterbi_Transposed(dsq[idx], L, tp, gxt, &sc);
  esl_stopwatch_Stop(w);
  bench_report("generic fill", w, M, L, N);

  esl_stopwatch_Start(w);
  for (idx = 0; idx < N; idx++)
    {
      p7_GViterbi_Transposed(dsq[idx], L, tp, gxt, &sc);
      p7_GTrace_Transposed(dsq[idx], L, tp, gxt, tr);
      p7_trace_Reuse(tr);
    }
  esl_stopwatch_Stop(w);
  bench_report("generic fill+trace", w, M, L, N);

  /* How much of the model the traces span, first to last aligned position (not timed) */
  for (idx = 0; idx < N; idx++)
    {
      p7_GViterbi_Transposed(dsq[idx], L, tp, gxt, &sc);
      p7_GTrace_Transposed(dsq[idx], L, tp, gxt, tr);
      kfirst = M + 1;
      klast  = 0;
      for (z = 0; z < tr->N; z++)
        if (tr->k[z] > 0) { kfirst = ESL_MIN(kfirst, tr->k[z]); klast = ESL_MAX(klast, tr->k[z]); }
      if (klast > 0) span += (double) (klast - kfirst + 1) / (double) M;
      p7_trace_Reuse(tr);
    }
  printf("%-28s %8.1f %% of the model\n", "mean trace span", 100. * span / N);

#ifdef eslENABLE_SSE
  bench_isa(TRUE,  gm, dsq, N, L, blockR, tr, w);
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) bench_isa(FALSE, gm, dsq, N, L, blockR, tr, w);
#endif

  for (idx = 0; idx < N; idx++) free(dsq[idx]);
  free(dsq);
  p7_trace_Destroy(tr);
  p7_gmx_Destroy(gxt);
  p7_tprofile_Destroy(tp);
  if (gm_emit) p7_profile_Destroy(gm_emit);
  if (sq)      esl_sq_Destroy(sq);
  p7_profile_Destroy(gm);
  p7_hmm_Destroy(hmm);
  esl_stopwatch_Destroy(w);
  p7_bg_Destroy(bg);
  esl_alphabet_Destroy(abc);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return 0;

 ERROR:
  p7_Fail("allocation failed");
  return status;
}
#endif /*p7VITERBI_TP_CHK_BENCHMARK*/
/*----------------- end, benchmark driver -----------------------*/
