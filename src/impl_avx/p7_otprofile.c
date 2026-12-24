/* p7_otprofile.c — P7_OTPROFILE: a transposed profile for the SIMD transposed Viterbi.
 *
 * Runtime dispatch for the ISA-specific functions (p7_otprofile_avx.c,
 * the only version: the SIMD transposed Viterbi needs AVX2), and the
 * functions that set the special states, which don't depend on the ISA.
 *
 * Contents:
 *    1. Dispatchers.
 *    2. Configuring the special states.
 *    3. Unit tests.
 *    4. Test driver.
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

/* Forward declarations of dispatchers */
static P7_OTPROFILE *p7_otprofile_Create_Dispatcher (int allocM, const ESL_ALPHABET *abc);
static int           p7_otprofile_Convert_Dispatcher(const P7_PROFILE *gm, P7_OTPROFILE *otp);
static void          p7_otprofile_Destroy_Dispatcher(P7_OTPROFILE *otp);

/* Global function pointers, initially pointing at the dispatchers */
P7_OTPROFILE *(*p7_otprofile_Create) (int allocM, const ESL_ALPHABET *abc)       = p7_otprofile_Create_Dispatcher;
int           (*p7_otprofile_Convert)(const P7_PROFILE *gm, P7_OTPROFILE *otp)  = p7_otprofile_Convert_Dispatcher;
void          (*p7_otprofile_Destroy)(P7_OTPROFILE *otp)                        = p7_otprofile_Destroy_Dispatcher;

static P7_OTPROFILE *
p7_otprofile_Create_Dispatcher(int allocM, const ESL_ALPHABET *abc)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_otprofile_Create = p7_otprofile_Create_avx; return p7_otprofile_Create_avx(allocM, abc); }
#endif
  p7_Die("p7_otprofile_Create: needs AVX2");
  return NULL;
}

static int
p7_otprofile_Convert_Dispatcher(const P7_PROFILE *gm, P7_OTPROFILE *otp)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_otprofile_Convert = p7_otprofile_Convert_avx; return p7_otprofile_Convert_avx(gm, otp); }
#endif
  p7_Die("p7_otprofile_Convert: needs AVX2");
  return eslENORESULT;
}

static void
p7_otprofile_Destroy_Dispatcher(P7_OTPROFILE *otp)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_otprofile_Destroy = p7_otprofile_Destroy_avx; p7_otprofile_Destroy_avx(otp); return; }
#endif
  p7_Die("p7_otprofile_Destroy: needs AVX2");
}

/* Function:  p7_otprofile_Resolve()
 * Synopsis:  Point this file's dispatched functions at their versions for this CPU.
 *
 * Purpose:   Make the choice the dispatchers above make, for all of
 *            them at once: the AVX version if the CPU has AVX. Without
 *            AVX the pointers stay at the dispatchers, which stop with
 *            an error when called. Called by p7_impl_Resolve().
 */
void
p7_otprofile_Resolve(void)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) {
    p7_otprofile_Create  = p7_otprofile_Create_avx;
    p7_otprofile_Convert = p7_otprofile_Convert_avx;
    p7_otprofile_Destroy = p7_otprofile_Destroy_avx;
  }
#endif
}


/*****************************************************************
 * 2. Configuring the special states.
 *****************************************************************/

/* Function:  p7_otprofile_SetLength()
 * Synopsis:  Set the N, C and H costs for the model length.
 *
 * Purpose:   Set the N, C and H transitions of <otp> so that they pass
 *            over M/(2+nj) of the model's M positions on average, as
 *            p7_ReconfigLength() does for the residues of a target of
 *            length L: 3/(M+3) to leave the loop with hops (nj = 1),
 *            2/(M+2) without (nj = 0). The model length doesn't change,
 *            so this is set once, by p7_otprofile_ReconfigHop() or
 *            p7_otprofile_ReconfigNoHop().
 *
 * Returns:   <eslOK> on success.
 */
int
p7_otprofile_SetLength(P7_OTPROFILE *otp)
{
  float pmove = (2. + otp->nj) / ((float) otp->M + 2. + otp->nj);
  float ploop = 1. - pmove;

  otp->xsc[p7P_N][p7P_LOOP] = otp->xsc[p7P_C][p7P_LOOP] = otp->xsc[p7P_H][p7P_LOOP] = logf(ploop);
  otp->xsc[p7P_N][p7P_MOVE] = otp->xsc[p7P_C][p7P_MOVE] = otp->xsc[p7P_H][p7P_MOVE] = logf(pmove);
  return eslOK;
}


/* Function:  p7_otprofile_ReconfigHop()
 * Synopsis:  Allow hops between segments.
 *
 * Purpose:   Set the special states of <otp> so that a segment ends
 *            with a hop (E->H) or the alignment ends (E->C) with
 *            probability 1/2 each, as E->J and E->C in a multihit
 *            P7_PROFILE: one more segment is expected (nj = 1).
 *
 * Returns:   <eslOK> on success.
 */
int
p7_otprofile_ReconfigHop(P7_OTPROFILE *otp)
{
  otp->nj = 1.;
  p7_otprofile_SetLength(otp);
  otp->xsc[p7P_E][p7P_LOOP] = -eslCONST_LOG2;
  otp->xsc[p7P_E][p7P_MOVE] = -eslCONST_LOG2;
  return eslOK;
}


/* Function:  p7_otprofile_ReconfigNoHop()
 * Synopsis:  Allow one segment only.
 *
 * Purpose:   Set the special states of <otp> so that an alignment has
 *            one segment: E->C has probability 1 and H can't be used
 *            (nj = 0).
 *
 * Returns:   <eslOK> on success.
 */
int
p7_otprofile_ReconfigNoHop(P7_OTPROFILE *otp)
{
  otp->nj = 0.;
  p7_otprofile_SetLength(otp);
  otp->xsc[p7P_E][p7P_LOOP] = -eslINFINITY;
  otp->xsc[p7P_E][p7P_MOVE] = 0.;
  otp->xsc[p7P_H][p7P_LOOP] = otp->xsc[p7P_H][p7P_MOVE] = -eslINFINITY;
  return eslOK;
}


/*****************************************************************
 * 3. Unit tests.
 *****************************************************************/
#ifdef p7OTPROFILE_TESTDRIVE
#include "esl_alphabet.h"
#include "esl_random.h"

#ifdef eslENABLE_AVX
/* utest_convert_avx()
 *
 * Every score of a profile converted by p7_otprofile_Convert_avx()
 * equals the score of <gm> it comes from, the table entries past the
 * last residue code are -infinity, and segments are local exactly when
 * <gm> is local. With and without hops, the special states equal those
 * of a P7_TPROFILE, the generic transposed profile, made from <gm>.
 */
static void
utest_convert_avx(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg, int M, int mode)
{
  char         *msg = "p7_otprofile_Convert_avx() unit test failed";
  P7_HMM       *hmm = NULL;
  P7_PROFILE   *gm  = NULL;
  P7_TPROFILE  *tp  = NULL;
  P7_OTPROFILE *otp = NULL;
  int           k;
  int           s;
  int           x;

  if (! esl_cpu_has_avx()) return;

  if (p7_hmm_Sample(r, M, abc, &hmm)               != eslOK) esl_fatal("%s: HMM sampling failed", msg);
  if ((gm  = p7_profile_Create(hmm->M, abc))       == NULL)  esl_fatal("%s: profile creation failed", msg);
  if (p7_ProfileConfig(hmm, bg, gm, 400, mode)     != eslOK) esl_fatal("%s: profile config failed", msg);
  if ((tp  = p7_tprofile_Create(hmm->M, abc))      == NULL)  esl_fatal("%s: transposed profile creation failed", msg);
  if (p7_tprofile_Convert(gm, tp)                  != eslOK) esl_fatal("%s: transposed profile conversion failed", msg);
  if ((otp = p7_otprofile_Create_avx(hmm->M, abc)) == NULL)  esl_fatal("%s: creation failed", msg);
  if (p7_otprofile_Convert_avx(gm, otp)            != eslOK) esl_fatal("%s: conversion failed", msg);

  if (otp->M != gm->M)                         esl_fatal("%s: M %d != %d", msg, otp->M, gm->M);
  if (otp->islocal != p7_profile_IsLocal(gm))  esl_fatal("%s: local flag differs", msg);

  for (k = 0; k < gm->M; k++)
    for (s = 0; s < p7P_NTRANS; s++)
      if (p7OT_TSC(otp, k, s) != p7P_TSC(gm, k, s)) esl_fatal("%s: transition %d at k=%d differs", msg, s, k);

  for (k = 0; k <= gm->M; k++)
    {
      for (x = 0; x < abc->Kp; x++)
        {
          if (p7OT_MSC_AVX(otp, k, x) != p7P_MSC(gm, k, x)) esl_fatal("%s: match score of residue %d at k=%d differs", msg, x, k);
          if (p7OT_ISC_AVX(otp, k, x) != p7P_ISC(gm, k, x)) esl_fatal("%s: insert score of residue %d at k=%d differs", msg, x, k);
        }
      for (x = abc->Kp; x < p7OT_NX; x++)
        if (p7OT_MSC_AVX(otp, k, x) != -eslINFINITY || p7OT_ISC_AVX(otp, k, x) != -eslINFINITY)
          esl_fatal("%s: table entry %d at k=%d isn't -infinity", msg, x, k);
    }

  for (s = 0; s < p7P_NXSTATES; s++)
    if (otp->xsc[s][p7P_LOOP] != tp->xsc[s][p7P_LOOP] || otp->xsc[s][p7P_MOVE] != tp->xsc[s][p7P_MOVE])
      esl_fatal("%s: special state %d differs from P7_TPROFILE's with hops", msg, s);

  p7_otprofile_ReconfigNoHop(otp);
  p7_tprofile_ReconfigNoHop(tp);
  for (s = 0; s < p7P_NXSTATES; s++)
    if (otp->xsc[s][p7P_LOOP] != tp->xsc[s][p7P_LOOP] || otp->xsc[s][p7P_MOVE] != tp->xsc[s][p7P_MOVE])
      esl_fatal("%s: special state %d differs from P7_TPROFILE's without hops", msg, s);

  p7_otprofile_Destroy_avx(otp);
  p7_tprofile_Destroy(tp);
  p7_profile_Destroy(gm);
  p7_hmm_Destroy(hmm);
}
#endif /* eslENABLE_AVX */

#endif /*p7OTPROFILE_TESTDRIVE*/


/*****************************************************************
 * 4. Test driver.
 *****************************************************************/
#ifdef p7OTPROFILE_TESTDRIVE
/*
  make otprofile_utest
  ./otprofile_utest
*/
#include "esl_getopts.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL, NULL, NULL, NULL, "show brief help on version and usage",              0 },
  { "-s",        eslARG_INT,     "42", NULL, NULL, NULL, NULL, NULL, "set random number seed to <n>",                     0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for P7_OTPROFILE";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go     = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);
  ESL_RANDOMNESS *r      = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abcAA  = esl_alphabet_Create(eslAMINO);
  ESL_ALPHABET   *abcDNA = esl_alphabet_Create(eslDNA);
  P7_BG          *bgAA   = p7_bg_Create(abcAA);
  P7_BG          *bgDNA  = p7_bg_Create(abcDNA);

  impl_Init();

#ifdef eslENABLE_AVX
  utest_convert_avx(r, abcAA,  bgAA,  100, p7_LOCAL);
  utest_convert_avx(r, abcAA,  bgAA,  100, p7_UNIGLOCAL);
  utest_convert_avx(r, abcAA,  bgAA,    1, p7_UNILOCAL);
  utest_convert_avx(r, abcDNA, bgDNA,  50, p7_LOCAL);
#endif

  p7_bg_Destroy(bgDNA);
  p7_bg_Destroy(bgAA);
  esl_alphabet_Destroy(abcDNA);
  esl_alphabet_Destroy(abcAA);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  printf("All tests passed.\n");
  return 0;
}
#endif /*p7OTPROFILE_TESTDRIVE*/
