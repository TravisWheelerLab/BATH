/* P7_DONORS implementation: the checkpointed spliced Viterbi's donor state.
 *
 * Contents:
 *   1. The <P7_DONORS> object
 *   2. Saving and loading checkpoints
 *   3. Unit tests
 *   4. Test driver
 */
#include "p7_config.h"

#include <string.h>

#include "easel.h"

#include "bath.h"

/*****************************************************************
 * 1. The <P7_DONORS> object.
 *****************************************************************/

/* Function:  p7_donors_Create()
 * Synopsis:  Allocate a new <P7_DONORS>.
 *
 * Purpose:   Allocate a reusable, resizeable <P7_DONORS> for models up
 *            to size <allocM>, with <ndonor> donor scores per model
 *            position and room for <K> checkpoints.
 *
 * Returns:   a pointer to the new <P7_DONORS>.
 *
 * Throws:    <NULL> on allocation error.
 */
P7_DONORS *
p7_donors_Create(int allocM, int ndonor, int K)
{
  P7_DONORS *dn = NULL;
  int        status;

  ESL_ALLOC(dn, sizeof(P7_DONORS));
  dn->score    = NULL;
  dn->pos      = NULL;
  dn->ck_score = NULL;
  dn->ck_pos   = NULL;

  ESL_ALLOC(dn->score,    sizeof(float) * ESL_MAX(1, (allocM+1) * ndonor));
  ESL_ALLOC(dn->pos,      sizeof(int)   * ESL_MAX(1, (allocM+1) * ndonor));
  ESL_ALLOC(dn->ck_score, sizeof(float) * ESL_MAX(1, (size_t) K * (allocM+1) * ndonor));
  ESL_ALLOC(dn->ck_pos,   sizeof(int)   * ESL_MAX(1, (size_t) K * (allocM+1) * ndonor));

  dn->allocM = allocM;
  dn->ndonor = ndonor;
  dn->allocK = K;

  return dn;

 ERROR:
  if (dn != NULL) p7_donors_Destroy(dn);
  return NULL;
}


/* Function:  p7_donors_GrowTo()
 * Synopsis:  Assure that a <P7_DONORS> is big enough.
 *
 * Purpose:   Assures that <dn> has room for models up to size <M>,
 *            <ndonor> donor scores per model position, and <K>
 *            checkpoints; reallocates if necessary.
 *
 * Returns:   <eslOK> on success, and <dn> may be reallocated upon
 *            return; any data that may have been in <dn> must be
 *            assumed to be invalidated.
 *
 * Throws:    <eslEMEM> on allocation failure, and any data that may
 *            have been in <dn> must be assumed to be invalidated.
 */
int
p7_donors_GrowTo(P7_DONORS *dn, int M, int ndonor, int K)
{
  void *p;
  int   status;

  if (M <= dn->allocM && ndonor <= dn->ndonor && K <= dn->allocK) return eslOK;

  M      = ESL_MAX(M,      dn->allocM);
  ndonor = ESL_MAX(ndonor, dn->ndonor);
  K      = ESL_MAX(K,      dn->allocK);

  ESL_RALLOC(dn->score,    p, sizeof(float) * ESL_MAX(1, (M+1) * ndonor));
  ESL_RALLOC(dn->pos,      p, sizeof(int)   * ESL_MAX(1, (M+1) * ndonor));
  ESL_RALLOC(dn->ck_score, p, sizeof(float) * ESL_MAX(1, (size_t) K * (M+1) * ndonor));
  ESL_RALLOC(dn->ck_pos,   p, sizeof(int)   * ESL_MAX(1, (size_t) K * (M+1) * ndonor));

  dn->allocM = M;
  dn->ndonor = ndonor;
  dn->allocK = K;

  return eslOK;

 ERROR:
  return status;
}


/* Function:  p7_donors_Destroy()
 * Synopsis:  Frees a <P7_DONORS>.
 *
 * Purpose:   Frees a <P7_DONORS>. Safe to call on NULL.
 *
 * Returns:   (void)
 */
void
p7_donors_Destroy(P7_DONORS *dn)
{
  if (dn == NULL) return;

  if (dn->score    != NULL) free(dn->score);
  if (dn->pos      != NULL) free(dn->pos);
  if (dn->ck_score != NULL) free(dn->ck_score);
  if (dn->ck_pos   != NULL) free(dn->ck_pos);
  free(dn);
  return;
}


/*****************************************************************
 * 2. Saving and loading checkpoints.
 *****************************************************************/

/* Function:  p7_donors_Save()
 * Synopsis:  Save the current donor scores and rows into a checkpoint.
 *
 * Purpose:   Copy the current donor scores and the rows they came from,
 *            for model positions 0..<M>, into checkpoint <k>.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEINVAL> if <k> or <M> doesn't fit <dn>.
 */
int
p7_donors_Save(P7_DONORS *dn, int M, int k)
{
  size_t n = (size_t) (M+1) * dn->ndonor;

  if (k < 0 || k >= dn->allocK || M > dn->allocM)
    ESL_EXCEPTION(eslEINVAL, "checkpoint %d for M=%d doesn't fit", k, M);

  memcpy(dn->ck_score + (size_t) k * (dn->allocM+1) * dn->ndonor, dn->score, sizeof(float) * n);
  memcpy(dn->ck_pos   + (size_t) k * (dn->allocM+1) * dn->ndonor, dn->pos,   sizeof(int)   * n);
  return eslOK;
}


/* Function:  p7_donors_Load()
 * Synopsis:  Restore the donor scores and rows from a checkpoint.
 *
 * Purpose:   Copy checkpoint <k> back into the current donor scores and
 *            the rows they came from, for model positions 0..<M>.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEINVAL> if <k> or <M> doesn't fit <dn>.
 */
int
p7_donors_Load(P7_DONORS *dn, int M, int k)
{
  size_t n = (size_t) (M+1) * dn->ndonor;

  if (k < 0 || k >= dn->allocK || M > dn->allocM)
    ESL_EXCEPTION(eslEINVAL, "checkpoint %d for M=%d doesn't fit", k, M);

  memcpy(dn->score, dn->ck_score + (size_t) k * (dn->allocM+1) * dn->ndonor, sizeof(float) * n);
  memcpy(dn->pos,   dn->ck_pos   + (size_t) k * (dn->allocM+1) * dn->ndonor, sizeof(int)   * n);
  return eslOK;
}


/*****************************************************************
 * 3. Unit tests
 *****************************************************************/
#ifdef p7DONORS_TESTDRIVE
#include "p7_splice.h"

/* Fill the current scores and rows with values tagged by <tag>:
 * scores tag*100000 + n, rows -(tag*100000 + n).
 */
static void
write_values(P7_DONORS *dn, int M, int tag)
{
  int n;
  for (n = 0; n < (M+1) * dn->ndonor; n++) dn->score[n] =  (float) (tag * 100000 + n);
  for (n = 0; n < (M+1) * dn->ndonor; n++) dn->pos[n]   = -(tag * 100000 + n);
}

static void
check_values(const P7_DONORS *dn, int M, int tag)
{
  int n;
  for (n = 0; n < (M+1) * dn->ndonor; n++) if (dn->score[n] !=  (float) (tag * 100000 + n)) esl_fatal("score %d wrong for checkpoint %d", n, tag);
  for (n = 0; n < (M+1) * dn->ndonor; n++) if (dn->pos[n]   != -(tag * 100000 + n))         esl_fatal("row %d wrong for checkpoint %d",   n, tag);
}

/* utest_saveload():
 * Save distinct values into each of <K> checkpoints, overwrite the
 * current values, then load every checkpoint back (last to first)
 * and check its values.
 */
static void
utest_saveload(P7_DONORS *dn, int M, int K)
{
  int k;

  for (k = 0; k < K; k++)
    {
      write_values(dn, M, k + 1);
      if (p7_donors_Save(dn, M, k) != eslOK) esl_fatal("Save(%d) failed", k);
    }
  write_values(dn, M, 99);
  for (k = K - 1; k >= 0; k--)
    {
      if (p7_donors_Load(dn, M, k) != eslOK) esl_fatal("Load(%d) failed", k);
      check_values(dn, M, k + 1);
    }

  if (p7_donors_Save(dn, M, K) != eslEINVAL) esl_fatal("Save past the last checkpoint accepted");
}

static void
utest_donors(void)
{
  P7_DONORS *dn = NULL;

  if ((dn = p7_donors_Create(13, SIGNAL_MEM_SIZE, 4)) == NULL) esl_fatal("Create failed");
  utest_saveload(dn, 13, 4);
  utest_saveload(dn,  5, 4);                                 /* smaller M, same allocation */

  if (p7_donors_GrowTo(dn, 70, SIGNAL_MEM_SIZE, 9) != eslOK) esl_fatal("GrowTo failed");
  utest_saveload(dn, 70, 9);

  p7_donors_Destroy(dn);
}

#endif /*p7DONORS_TESTDRIVE*/


/*****************************************************************
 * 4. Test driver
 *****************************************************************/
#ifdef p7DONORS_TESTDRIVE
/*
   gcc -g -Wall -std=gnu99 -o p7_donors_utest -I. -L. -I../easel -L../easel -Dp7DONORS_TESTDRIVE p7_donors.c -lhmmer -leasel -lm
   ./p7_donors_utest
 */
#include "esl_getopts.h"

static ESL_OPTIONS options[] = {
  /* name           type      default   env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",           0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for P7_DONORS, the checkpointed spliced Viterbi's donor state";

int
main(int argc, char **argv)
{
  ESL_GETOPTS *go = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);

  esl_exception_SetHandler(&esl_nonfatal_handler);   /* the tests check that bad arguments are refused */
  utest_donors();

  esl_getopts_Destroy(go);
  printf("All tests passed.\n");
  return eslOK;
}
#endif /*p7DONORS_TESTDRIVE*/
