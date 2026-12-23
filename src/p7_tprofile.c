/* Routines for the P7_TPROFILE structure: a search profile transposed
 * for the transposed Viterbi, p7_GViterbi_Transposed().
 *
 * The transposed Viterbi fills one row per model position. A
 * P7_TPROFILE holds a P7_PROFILE's scores in that order: row k of its
 * emissions holds the match and insert scores of every residue at
 * model position k. Its special states are costs per model position,
 * with H (hop) in the J row.
 *
 *    1. The P7_TPROFILE object: allocation, conversion, destruction.
 *    2. Configuring the special states.
 *    3. Unit tests.
 *    4. Test driver.
 */

#include "p7_config.h"

#include <math.h>

#include "easel.h"
#include "esl_vectorops.h"

#include "bath.h"


/*****************************************************************
 * 1. The P7_TPROFILE object: allocation, conversion, destruction.
 *****************************************************************/

/* Function:  p7_tprofile_Create()
 * Synopsis:  Allocate a transposed profile.
 *
 * Purpose:   Allocate a transposed profile for models of up to <allocM>
 *            positions, in alphabet <abc>. Its scores are set by
 *            p7_tprofile_Convert().
 *
 * Returns:   a pointer to the new profile.
 *
 * Throws:    <NULL> on allocation error.
 */
P7_TPROFILE *
p7_tprofile_Create(int allocM, const ESL_ALPHABET *abc)
{
  P7_TPROFILE *tp = NULL;
  int          status;

  ESL_ALLOC(tp, sizeof(P7_TPROFILE));
  tp->tsc = NULL;
  tp->rsc = NULL;

  ESL_ALLOC(tp->tsc, sizeof(float) * allocM * p7P_NTRANS);
  ESL_ALLOC(tp->rsc, sizeof(float) * (allocM+1) * abc->Kp * p7P_NR);

  tp->nj      = 0.;
  tp->islocal = FALSE;
  tp->allocM  = allocM;
  tp->M       = 0;
  tp->Kp      = abc->Kp;
  tp->abc     = abc;
  return tp;

 ERROR:
  p7_tprofile_Destroy(tp);
  return NULL;
}


/* Function:  p7_tprofile_Convert()
 * Synopsis:  Fill a transposed profile from a configured profile.
 *
 * Purpose:   Copy the transitions and emissions of the configured
 *            profile <gm> into <tp>, emissions transposed so that row k
 *            holds every residue's scores at model position k, and set
 *            the special states for hops (p7_tprofile_ReconfigHop()).
 *            Segments are local if <gm> is in a local mode. The special
 *            states of <gm> are not used.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEINVAL> if <tp> is too small for <gm> or uses another
 *            alphabet.
 */
int
p7_tprofile_Convert(const P7_PROFILE *gm, P7_TPROFILE *tp)
{
  int k;
  int x;

  if (gm->M > tp->allocM)       ESL_EXCEPTION(eslEINVAL, "transposed profile too small: allocM %d < M %d", tp->allocM, gm->M);
  if (gm->abc->Kp != tp->Kp)    ESL_EXCEPTION(eslEINVAL, "profile and transposed profile alphabets differ");

  tp->M       = gm->M;
  tp->islocal = p7_profile_IsLocal(gm);

  esl_vec_FCopy(gm->tsc, gm->M * p7P_NTRANS, tp->tsc);

  for (k = 0; k <= gm->M; k++)
    for (x = 0; x < tp->Kp; x++)
      {
        p7TP_MSC(tp, k, x) = p7P_MSC(gm, k, x);
        p7TP_ISC(tp, k, x) = p7P_ISC(gm, k, x);
      }

  return p7_tprofile_ReconfigHop(tp);
}


/* Function:  p7_tprofile_Destroy()
 * Synopsis:  Free a transposed profile.
 */
void
p7_tprofile_Destroy(P7_TPROFILE *tp)
{
  if (tp == NULL) return;
  if (tp->tsc != NULL) free(tp->tsc);
  if (tp->rsc != NULL) free(tp->rsc);
  free(tp);
  return;
}


/*****************************************************************
 * 2. Configuring the special states.
 *****************************************************************/

/* Function:  p7_tprofile_SetLength()
 * Synopsis:  Set the N, C and H costs for the model length.
 *
 * Purpose:   Set the N, C and H transitions of <tp> so that they pass
 *            over M/(2+nj) of the model's M positions on average, as
 *            p7_ReconfigLength() does for the residues of a target of
 *            length L: 3/(M+3) to leave the loop with hops (nj = 1),
 *            2/(M+2) without (nj = 0). The model length doesn't change,
 *            so this is set once, by p7_tprofile_ReconfigHop() or
 *            p7_tprofile_ReconfigNoHop().
 *
 * Returns:   <eslOK> on success.
 */
int
p7_tprofile_SetLength(P7_TPROFILE *tp)
{
  float pmove = (2. + tp->nj) / ((float) tp->M + 2. + tp->nj);
  float ploop = 1. - pmove;

  tp->xsc[p7P_N][p7P_LOOP] = tp->xsc[p7P_C][p7P_LOOP] = tp->xsc[p7P_H][p7P_LOOP] = logf(ploop);
  tp->xsc[p7P_N][p7P_MOVE] = tp->xsc[p7P_C][p7P_MOVE] = tp->xsc[p7P_H][p7P_MOVE] = logf(pmove);
  return eslOK;
}


/* Function:  p7_tprofile_ReconfigHop()
 * Synopsis:  Allow hops between segments.
 *
 * Purpose:   Set the special states of <tp> so that a segment ends
 *            with a hop (E->H) or the alignment ends (E->C) with
 *            probability 1/2 each, as E->J and E->C in a multihit
 *            P7_PROFILE: one more segment is expected (nj = 1).
 *
 * Returns:   <eslOK> on success.
 */
int
p7_tprofile_ReconfigHop(P7_TPROFILE *tp)
{
  tp->nj = 1.;
  p7_tprofile_SetLength(tp);
  tp->xsc[p7P_E][p7P_LOOP] = -eslCONST_LOG2;
  tp->xsc[p7P_E][p7P_MOVE] = -eslCONST_LOG2;
  return eslOK;
}


/* Function:  p7_tprofile_ReconfigNoHop()
 * Synopsis:  Allow one segment only.
 *
 * Purpose:   Set the special states of <tp> so that an alignment has
 *            one segment: E->C has probability 1 and H can't be used
 *            (nj = 0).
 *
 * Returns:   <eslOK> on success.
 */
int
p7_tprofile_ReconfigNoHop(P7_TPROFILE *tp)
{
  tp->nj = 0.;
  p7_tprofile_SetLength(tp);
  tp->xsc[p7P_E][p7P_LOOP] = -eslINFINITY;
  tp->xsc[p7P_E][p7P_MOVE] = 0.;
  tp->xsc[p7P_H][p7P_LOOP] = tp->xsc[p7P_H][p7P_MOVE] = -eslINFINITY;
  return eslOK;
}


/*****************************************************************
 * 3. Unit tests
 *****************************************************************/
#ifdef p7TPROFILE_TESTDRIVE
#include "esl_alphabet.h"
#include "esl_random.h"

/* utest_Convert():
 *
 * Every score of a converted profile equals the score of <gm> it
 * comes from, and segments are local exactly when <gm> is local.
 */
static void
utest_Convert(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg, int M, int mode)
{
  char        *msg = "p7_tprofile_Convert() unit test failed";
  P7_HMM      *hmm = NULL;
  P7_PROFILE  *gm  = NULL;
  P7_TPROFILE *tp  = NULL;
  int          k;
  int          s;
  int          x;

  if (p7_hmm_Sample(r, M, abc, &hmm)                != eslOK) esl_fatal("%s: HMM sampling failed", msg);
  if ((gm = p7_profile_Create(hmm->M, abc))         == NULL)  esl_fatal("%s: profile creation failed", msg);
  if (p7_ProfileConfig(hmm, bg, gm, 400, mode)      != eslOK) esl_fatal("%s: profile config failed", msg);
  if ((tp = p7_tprofile_Create(hmm->M, abc))        == NULL)  esl_fatal("%s: transposed profile creation failed", msg);
  if (p7_tprofile_Convert(gm, tp)                   != eslOK) esl_fatal("%s: conversion failed", msg);

  if (tp->M != gm->M)                            esl_fatal("%s: M %d != %d", msg, tp->M, gm->M);
  if (tp->islocal != p7_profile_IsLocal(gm))     esl_fatal("%s: local flag differs", msg);

  for (k = 0; k < gm->M; k++)
    for (s = 0; s < p7P_NTRANS; s++)
      if (p7TP_TSC(tp, k, s) != p7P_TSC(gm, k, s)) esl_fatal("%s: transition %d at k=%d differs", msg, s, k);

  for (k = 0; k <= gm->M; k++)
    for (x = 0; x < abc->Kp; x++)
      {
        if (p7TP_MSC(tp, k, x) != p7P_MSC(gm, k, x)) esl_fatal("%s: match score of residue %d at k=%d differs", msg, x, k);
        if (p7TP_ISC(tp, k, x) != p7P_ISC(gm, k, x)) esl_fatal("%s: insert score of residue %d at k=%d differs", msg, x, k);
      }

  p7_tprofile_Destroy(tp);
  p7_profile_Destroy(gm);
  p7_hmm_Destroy(hmm);
  return;
}

/* utest_Specials():
 *
 * With hops, the LOOP and MOVE probabilities of N, C, H and E each
 * sum to 1, N, C and H move with probability 3/(M+3), and E->H and
 * E->C are 1/2. Without hops, N and C move with probability 2/(M+2),
 * E->C is 1, and H is off.
 */
static void
utest_Specials(ESL_ALPHABET *abc, int M)
{
  char        *msg = "p7_tprofile special state unit test failed";
  P7_TPROFILE *tp  = NULL;
  int          st[4] = { p7P_N, p7P_C, p7P_H, p7P_E };
  int          s;

  if ((tp = p7_tprofile_Create(M, abc)) == NULL) esl_fatal("%s: creation failed", msg);
  tp->M = M;

  p7_tprofile_ReconfigHop(tp);
  for (s = 0; s < 4; s++)
    if (esl_FCompare(expf(tp->xsc[st[s]][p7P_LOOP]) + expf(tp->xsc[st[s]][p7P_MOVE]), 1., 1e-5, 1e-6) != eslOK)
      esl_fatal("%s: transitions of special state %d don't sum to 1", msg, st[s]);
  for (s = 0; s < 3; s++)
    if (esl_FCompare(expf(tp->xsc[st[s]][p7P_MOVE]), 3. / (M + 3.), 1e-5, 1e-6) != eslOK)
      esl_fatal("%s: special state %d doesn't move with probability 3/(M+3) with hops", msg, st[s]);
  if (esl_FCompare(expf(tp->xsc[p7P_E][p7P_LOOP]), 0.5, 1e-5, 1e-6) != eslOK) esl_fatal("%s: E->H isn't 1/2", msg);

  p7_tprofile_ReconfigNoHop(tp);
  for (s = 0; s < 2; s++)
    {
      if (esl_FCompare(expf(tp->xsc[st[s]][p7P_LOOP]) + expf(tp->xsc[st[s]][p7P_MOVE]), 1., 1e-5, 1e-6) != eslOK)
        esl_fatal("%s: transitions of special state %d don't sum to 1 without hops", msg, st[s]);
      if (esl_FCompare(expf(tp->xsc[st[s]][p7P_MOVE]), 2. / (M + 2.), 1e-5, 1e-6) != eslOK)
        esl_fatal("%s: special state %d doesn't move with probability 2/(M+2) without hops", msg, st[s]);
    }
  if (tp->xsc[p7P_E][p7P_MOVE] != 0.)           esl_fatal("%s: E->C isn't 1 without hops", msg);
  if (tp->xsc[p7P_E][p7P_LOOP] != -eslINFINITY) esl_fatal("%s: E->H is possible without hops", msg);
  if (tp->xsc[p7P_H][p7P_LOOP] != -eslINFINITY || tp->xsc[p7P_H][p7P_MOVE] != -eslINFINITY)
    esl_fatal("%s: H is reachable without hops", msg);

  p7_tprofile_Destroy(tp);
  return;
}
#endif /*p7TPROFILE_TESTDRIVE*/


/*****************************************************************
 * 4. Test driver
 *****************************************************************/
#ifdef p7TPROFILE_TESTDRIVE

/* gcc -o p7_tprofile_utest -g -Wall -I../easel -L../easel -I. -L. -Dp7TPROFILE_TESTDRIVE p7_tprofile.c -lhmmer -leasel -lm
 * ./p7_tprofile_utest
 */
#include "esl_getopts.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL, NULL, NULL, NULL, "show brief help on version and usage",              0 },
  { "-s",        eslARG_INT,     "42", NULL, NULL, NULL, NULL, NULL, "set random number seed to <n>",                     0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for p7_tprofile.c";

int
main(int argc, char **argv)
{
  ESL_GETOPTS    *go  = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);
  ESL_RANDOMNESS *r   = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abc = esl_alphabet_Create(eslAMINO);
  P7_BG          *bg  = p7_bg_Create(abc);

  utest_Convert(r, abc, bg, 100, p7_LOCAL);
  utest_Convert(r, abc, bg, 100, p7_UNIGLOCAL);
  utest_Convert(r, abc, bg,   1, p7_UNILOCAL);
  utest_Specials(abc, 100);
  utest_Specials(abc,   1);

  p7_bg_Destroy(bg);
  esl_alphabet_Destroy(abc);
  esl_randomness_Destroy(r);
  esl_getopts_Destroy(go);
  return 0;
}
#endif /*p7TPROFILE_TESTDRIVE*/
