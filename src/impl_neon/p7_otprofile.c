/* P7_OTPROFILE: a transposed profile for the SIMD transposed Viterbi (NEON).
 *
 * Contents:
 *    1. P7_OTPROFILE lifecycle.
 *    2. Conversion from a P7_PROFILE.
 *    3. Configuring the special states.
 *    4. Unit tests.
 *    5. Test driver.
 */
#include "p7_config.h"

#include <math.h>
#include <stdint.h>

#include <arm_neon.h>

#include "easel.h"
#include "esl_vectorops.h"

#include "bath.h"
#include "impl_neon.h"


/*****************************************************************
 * 1. P7_OTPROFILE lifecycle.
 *****************************************************************/

/* Function:  p7_otprofile_Create()
 * Synopsis:  Allocate a transposed SIMD profile.
 *
 * Purpose:   Allocate a <P7_OTPROFILE> for models of up to <allocM>
 *            positions in alphabet <abc>, with NEON emission tables.
 *            Its scores are set by p7_otprofile_Convert().
 *
 * Returns:   a pointer to the new profile.
 *
 * Throws:    <NULL> on allocation error, or if the alphabet has
 *            <p7OT_NX> or more residue codes.
 */
P7_OTPROFILE *
p7_otprofile_Create(int allocM, const ESL_ALPHABET *abc)
{
  P7_OTPROFILE *otp = NULL;
  int           status;

  ESL_ALLOC(otp, sizeof(P7_OTPROFILE));
  otp->tsc         = NULL;
  otp->rfv         = NULL;
  otp->rfv_mem     = NULL;

  if (abc->Kp >= p7OT_NX) ESL_XEXCEPTION(eslEINVAL, "alphabet has %d residue codes; a transposed profile holds %d", abc->Kp, p7OT_NX - 1);

  ESL_ALLOC(otp->tsc,     sizeof(float)  * allocM * p7P_NTRANS);
  ESL_ALLOC(otp->rfv_mem, sizeof(float32x4_t) * (allocM+1) * p7P_NR * p7OT_NV_NEON + 15);
  otp->rfv = (float32x4_t *) (((uintptr_t) otp->rfv_mem + 15) & ~((uintptr_t) 15));

  otp->nj      = 0.;
  otp->islocal = FALSE;
  otp->allocM  = allocM;
  otp->M       = 0;
  otp->Kp      = abc->Kp;
  otp->abc     = abc;
  return otp;

 ERROR:
  p7_otprofile_Destroy(otp);
  return NULL;
}


/* Function:  p7_otprofile_Destroy()
 * Synopsis:  Free a transposed SIMD profile.
 *
 * Purpose:   Free a <P7_OTPROFILE> allocated by p7_otprofile_Create().
 *            Safe to call on NULL.
 */
void
p7_otprofile_Destroy(P7_OTPROFILE *otp)
{
  if (otp == NULL) return;
  if (otp->tsc     != NULL) free(otp->tsc);
  if (otp->rfv_mem != NULL) free(otp->rfv_mem);
  free(otp);
}


/*****************************************************************
 * 2. Conversion from a P7_PROFILE.
 *****************************************************************/

/* Function:  p7_otprofile_Convert()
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
p7_otprofile_Convert(const P7_PROFILE *gm, P7_OTPROFILE *otp)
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
      mtab = (float *) (otp->rfv + (k * p7P_NR + p7P_MSC) * p7OT_NV_NEON);
      itab = (float *) (otp->rfv + (k * p7P_NR + p7P_ISC) * p7OT_NV_NEON);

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


/*****************************************************************
 * 3. Configuring the special states.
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
 * 4. Unit tests.
 *****************************************************************/
#ifdef p7OTPROFILE_TESTDRIVE
#include "esl_alphabet.h"
#include "esl_random.h"

/* utest_convert()
 *
 * Every score of a profile converted by p7_otprofile_Convert() equals
 * the score of <gm> it comes from, the table entries past the last residue code are
 * -infinity, and segments are local exactly when <gm> is local. With
 * and without hops, the special states equal those of a P7_TPROFILE,
 * the generic transposed profile, made from <gm>.
 */
static void
utest_convert(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg, int M, int mode)
{
  char         *msg = "p7_otprofile_Convert() unit test failed";
  P7_HMM       *hmm = NULL;
  P7_PROFILE   *gm  = NULL;
  P7_TPROFILE  *tp  = NULL;
  P7_OTPROFILE *otp = NULL;
  int           k;
  int           s;
  int           x;

  if (p7_hmm_Sample(r, M, abc, &hmm)               != eslOK) esl_fatal("%s: HMM sampling failed", msg);
  if ((gm  = p7_profile_Create(hmm->M, abc))       == NULL)  esl_fatal("%s: profile creation failed", msg);
  if (p7_ProfileConfig(hmm, bg, gm, 400, mode)     != eslOK) esl_fatal("%s: profile config failed", msg);
  if ((tp  = p7_tprofile_Create(hmm->M, abc))      == NULL)  esl_fatal("%s: transposed profile creation failed", msg);
  if (p7_tprofile_Convert(gm, tp)                  != eslOK) esl_fatal("%s: transposed profile conversion failed", msg);

  if ((otp = p7_otprofile_Create(hmm->M, abc))     == NULL)  esl_fatal("%s: creation failed", msg);
  if (p7_otprofile_Convert(gm, otp)                != eslOK) esl_fatal("%s: conversion failed", msg);

  if (otp->M != gm->M)                         esl_fatal("%s: M %d != %d", msg, otp->M, gm->M);
  if (otp->islocal != p7_profile_IsLocal(gm))  esl_fatal("%s: local flag differs", msg);

  for (k = 0; k < gm->M; k++)
    for (s = 0; s < p7P_NTRANS; s++)
      if (p7OT_TSC(otp, k, s) != p7P_TSC(gm, k, s)) esl_fatal("%s: transition %d at k=%d differs", msg, s, k);

  for (k = 0; k <= gm->M; k++)
    {
      for (x = 0; x < abc->Kp; x++)
        {
          if (p7OT_MSC_NEON(otp, k, x) != p7P_MSC(gm, k, x)) esl_fatal("%s: match score of residue %d at k=%d differs", msg, x, k);
          if (p7OT_ISC_NEON(otp, k, x) != p7P_ISC(gm, k, x)) esl_fatal("%s: insert score of residue %d at k=%d differs", msg, x, k);
        }
      for (x = abc->Kp; x < p7OT_NX; x++)
        if (p7OT_MSC_NEON(otp, k, x) != -eslINFINITY || p7OT_ISC_NEON(otp, k, x) != -eslINFINITY)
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

  p7_otprofile_Destroy(otp);
  p7_tprofile_Destroy(tp);
  p7_profile_Destroy(gm);
  p7_hmm_Destroy(hmm);
}

#endif /*p7OTPROFILE_TESTDRIVE*/


/*****************************************************************
 * 5. Test driver.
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

  utest_convert(r, abcAA,  bgAA,  100, p7_LOCAL);
  utest_convert(r, abcAA,  bgAA,  100, p7_UNIGLOCAL);
  utest_convert(r, abcAA,  bgAA,    1, p7_UNILOCAL);
  utest_convert(r, abcDNA, bgDNA,  50, p7_LOCAL);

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
