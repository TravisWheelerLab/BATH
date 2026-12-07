/* p7_odonors.c — NEON (128-bit) implementation of P7_ODONORS, the striped
 * donor state of the checkpointed spliced Viterbi.
 *
 * Contents:
 *   1. The P7_ODONORS lifecycle functions
 *   2. Saving and loading checkpoints
 *   3. Unit tests
 *   4. Test driver
 */
#include "p7_config.h"

#include <string.h>

#include <arm_neon.h>

#include "easel.h"
#include "bath.h"
#include "impl_neon.h"


/* ck_base(): first vector of checkpoint <k>. A checkpoint holds the
 * striped vectors of each of the <ndonor> donor scores, then those of
 * the rows the scores came from.
 */
static inline float32x4_t *
ck_base(const P7_ODONORS *od, int k)
{
  float32x4_t *base = (float32x4_t *) (((unsigned long int) ((char *) od->ck_mem + 15)) & (~0xf));
  return base + (size_t) k * 2 * od->ndonor * od->allocQ4;
}

/* set_cur_ptrs(): point the current donor scores and the rows they
 * came from into cur_mem: <nq> striped vectors for each of the <ndonor>
 * scores, then <nq> for each of their rows.
 */
static void
set_cur_ptrs(P7_ODONORS *od, int ndonor, int nq)
{
  float32x4_t *base;
  int d;

  if (ndonor == 0) return;
  base = (float32x4_t *) (((unsigned long int) od->cur_mem + 15) & (~0xf));
  for (d = 0; d < ndonor; d++) {
    od->score[d] = base + (size_t) d * nq;
    od->pos[d]   = (int32x4_t *) (base + (size_t) (ndonor + d) * nq);
  }
}


/*****************************************************************
 * 1. The P7_ODONORS lifecycle functions.
 *****************************************************************/

/* Function:  p7_odonors_Create()
 *
 * Purpose:   Allocate a <P7_ODONORS> for a model of up to <M_hint>
 *            nodes using NEON (128-bit) vectors: <ndonor> donor scores and
 *            positions per model position, and <K> checkpoints that
 *            each hold a copy of both. Each donor score is
 *            p7O_NQF(M_hint) vectors.
 *
 * Returns:   Pointer to the new <P7_ODONORS> on success.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_ODONORS *
p7_odonors_Create(int M_hint, int ndonor, int K)
{
  P7_ODONORS *od;
  int         nq = p7O_NQF(M_hint);
  int         status;

  od = NULL;
  ESL_ALLOC(od, sizeof(P7_ODONORS));

  od->score       = NULL;
  od->pos         = NULL;
  od->cur_mem     = NULL;
  od->ck_mem      = NULL;
  od->allocQ4     = 0;

  od->allocM = M_hint;
  od->ndonor = ndonor;
  od->allocK = K;

  ESL_ALLOC(od->cur_mem, sizeof(float32x4_t) * 2 * ndonor * nq + 15);
  ESL_ALLOC(od->score,   sizeof(float32x4_t *) * ESL_MAX(ndonor, 1));
  ESL_ALLOC(od->pos,     sizeof(int32x4_t *) * ESL_MAX(ndonor, 1));
  ESL_ALLOC(od->ck_mem,  sizeof(float32x4_t) * (size_t) K * 2 * ndonor * nq + 15);

  set_cur_ptrs(od, ndonor, nq);
  od->allocQ4 = nq;

  return od;

 ERROR:
  p7_odonors_Destroy(od);
  return NULL;
}


/* Function:  p7_odonors_GrowTo()
 *
 * Purpose:   Ensure that <od>  has
 *            storage for at least <M> model nodes, <ndonor> donor
 *            scores per model position, and <K> checkpoints. Returns
 *            immediately if the existing allocation is sufficient.
 *            Otherwise frees and re-allocates the backing memory
 *            and re-establishes the pointer arrays.
 *
 *            Any data in <od> must be considered invalid after a
 *            successful reallocation.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation failure; <od> is destroyed.
 */
int
p7_odonors_GrowTo(P7_ODONORS *od, int M, int ndonor, int K)
{
  int   nq = p7O_NQF(M);
  void *p;
  int   status;

  if (nq <= od->allocQ4 && ndonor <= od->ndonor && K <= od->allocK) return eslOK;

  nq     = ESL_MAX(nq,     od->allocQ4);
  ndonor = ESL_MAX(ndonor, od->ndonor);
  K      = ESL_MAX(K,      od->allocK);

  if (od->cur_mem != NULL) { free(od->cur_mem); od->cur_mem = NULL; }
  if (od->ck_mem  != NULL) { free(od->ck_mem);  od->ck_mem  = NULL; }

  if (ndonor > od->ndonor) {
    ESL_RALLOC(od->score, p, sizeof(float32x4_t *) * ndonor);
    ESL_RALLOC(od->pos,   p, sizeof(int32x4_t *) * ndonor);
  }

  ESL_ALLOC(od->cur_mem, sizeof(float32x4_t) * 2 * ndonor * nq + 15);
  ESL_ALLOC(od->ck_mem,  sizeof(float32x4_t) * (size_t) K * 2 * ndonor * nq + 15);

  set_cur_ptrs(od, ndonor, nq);

  od->allocM     = ESL_MAX(M, od->allocM);
  od->ndonor     = ndonor;
  od->allocK     = K;
  od->allocQ4 = nq;

  return eslOK;

 ERROR:
  p7_odonors_Destroy(od);
  return status;
}


/* Function:  p7_odonors_Destroy()
 *
 * Purpose:   Free a <P7_ODONORS> that was allocated by
 *            p7_odonors_Create(). Safe to call on NULL.
 */
void
p7_odonors_Destroy(P7_ODONORS *od)
{
  if (od == NULL) return;

  if (od->cur_mem != NULL) free(od->cur_mem);
  if (od->score   != NULL) free(od->score);
  if (od->pos     != NULL) free(od->pos);
  if (od->ck_mem  != NULL) free(od->ck_mem);

  free(od);
}


/*****************************************************************
 * 2. Saving and loading checkpoints.
 *****************************************************************/

/* Function:  p7_odonors_Save()
 *
 * Purpose:   Copy the current donor scores of <od> and the rows they
 *            came from into checkpoint <k>, for a model of length <M>.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if <k> or <M> doesn't fit <od>.
 */
int
p7_odonors_Save(P7_ODONORS *od, int M, int k)
{
  size_t nbytes = sizeof(float32x4_t) * p7O_NQF(M);
  float32x4_t  *ck;
  int    d;

  if (k < 0 || k >= od->allocK || p7O_NQF(M) > od->allocQ4)
    ESL_EXCEPTION(eslEINVAL, "checkpoint %d for M=%d doesn't fit", k, M);

  ck = ck_base(od, k);
  for (d = 0; d < od->ndonor; d++) memcpy(ck + (size_t) d                * od->allocQ4, od->score[d], nbytes);
  for (d = 0; d < od->ndonor; d++) memcpy(ck + (size_t) (od->ndonor + d) * od->allocQ4, od->pos[d],   nbytes);
  return eslOK;
}


/* Function:  p7_odonors_Load()
 *
 * Purpose:   Copy checkpoint <k> back into the current donor scores of
 *            <od> and the rows they came from, for a model of length
 *            <M>.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if <k> or <M> doesn't fit <od>.
 */
int
p7_odonors_Load(P7_ODONORS *od, int M, int k)
{
  size_t nbytes = sizeof(float32x4_t) * p7O_NQF(M);
  float32x4_t  *ck;
  int    d;

  if (k < 0 || k >= od->allocK || p7O_NQF(M) > od->allocQ4)
    ESL_EXCEPTION(eslEINVAL, "checkpoint %d for M=%d doesn't fit", k, M);

  ck = ck_base(od, k);
  for (d = 0; d < od->ndonor; d++) memcpy(od->score[d], ck + (size_t) d                * od->allocQ4, nbytes);
  for (d = 0; d < od->ndonor; d++) memcpy(od->pos[d],   ck + (size_t) (od->ndonor + d) * od->allocQ4, nbytes);
  return eslOK;
}


/*****************************************************************
 * 3. Unit tests.
 *****************************************************************/
#ifdef p7ODONORS_TESTDRIVE
#include "p7_splice.h"

/* Fill the current donor scores and positions with values tagged by
 * <tag>: scores tag*100000 + d*1000 + n, positions -(tag*100000 + d*1000 + n).
 */
static void
write_values(P7_ODONORS *od, int n, int tag)
{
  int d, i;
  for (d = 0; d < od->ndonor; d++) { float   *p = (float *)   od->score[d]; for (i = 0; i < n; i++) p[i] =  (float) (tag * 100000 + d * 1000 + i); }
  for (d = 0; d < od->ndonor; d++) { int32_t *p = (int32_t *) od->pos[d];   for (i = 0; i < n; i++) p[i] = -(tag * 100000 + d * 1000 + i); }
}

static void
check_values(const P7_ODONORS *od, int n, int tag)
{
  int d, i;
  for (d = 0; d < od->ndonor; d++) { float   *p = (float *)   od->score[d]; for (i = 0; i < n; i++) if (p[i] !=  (float) (tag * 100000 + d * 1000 + i)) esl_fatal("donor score %d wrong for checkpoint %d", d, tag); }
  for (d = 0; d < od->ndonor; d++) { int32_t *p = (int32_t *) od->pos[d];   for (i = 0; i < n; i++) if (p[i] != -(tag * 100000 + d * 1000 + i)) esl_fatal("donor row %d wrong for checkpoint %d",   d, tag); }
}

/* utest_saveload():
 * Save distinct values into each of <K> checkpoints, overwrite the
 * current values, then load every checkpoint back (last to first)
 * and check its values.
 */
static void
utest_saveload(P7_ODONORS *od, int M, int K)
{
  int n = ESL_MAX(2, (M - 1) / 4 + 1) * 4;
  int k;

  for (k = 0; k < K; k++)
    {
      write_values(od, n, k + 1);
      if (p7_odonors_Save(od, M, k) != eslOK) esl_fatal("Save(%d) failed", k);
    }
  write_values(od, n, 99);
  for (k = K - 1; k >= 0; k--)
    {
      if (p7_odonors_Load(od, M, k) != eslOK) esl_fatal("Load(%d) failed", k);
      check_values(od, n, k + 1);
    }

  if (p7_odonors_Save(od, M, K) != eslEINVAL) esl_fatal("Save past the last checkpoint accepted");
}

static void
utest_odonors(void)
{
  P7_ODONORS *od = NULL;

  if ((od = p7_odonors_Create(13, SIGNAL_MEM_SIZE, 4))   == NULL) esl_fatal("Create failed");
  utest_saveload(od, 13, 4);
  utest_saveload(od,  5, 4);   /* smaller M, same allocation */

  if (p7_odonors_GrowTo(od, 70, SIGNAL_MEM_SIZE, 9)      != eslOK) esl_fatal("GrowTo failed");
  utest_saveload(od, 70, 9);
  p7_odonors_Destroy(od);
}

#endif /*p7ODONORS_TESTDRIVE*/


/*****************************************************************
 * 4. Test driver.
 *****************************************************************/
#ifdef p7ODONORS_TESTDRIVE
/*
   make odonors_utest
   ./odonors_utest
 */
#include "esl_getopts.h"

static ESL_OPTIONS options[] = {
  /* name           type      default   env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",           0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for P7_ODONORS, the striped checkpointed spliced Viterbi donor state";

int
main(int argc, char **argv)
{
  ESL_GETOPTS *go = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);

  esl_exception_SetHandler(&esl_nonfatal_handler);   /* the tests check that bad arguments are refused */
  utest_odonors();

  esl_getopts_Destroy(go);
  printf("All tests passed.\n");
  return eslOK;
}
#endif /*p7ODONORS_TESTDRIVE*/
