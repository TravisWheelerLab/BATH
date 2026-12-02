/* p7_odonors_sse.c — SSE (128-bit) implementations of P7_ODONORS management.
 */
#include "p7_config.h"

#ifdef eslENABLE_SSE

#include <string.h>

#include <xmmintrin.h>
#include <emmintrin.h>

#include "easel.h"
#include "bath.h"
#include "impl_avx.h"


/* ck_base(): first vector of checkpoint <k>. A checkpoint holds the
 * striped vectors of each of the <ndonor> donor scores, then those of
 * the rows the scores came from.
 */
static inline __m128 *
ck_base(const P7_ODONORS *od, int k)
{
  __m128 *base = (__m128 *) (((unsigned long int) ((char *) od->ck_mem + 15)) & (~0xf));
  return base + (size_t) k * 2 * od->ndonor * od->allocQ4;
}

/* set_cur_ptrs(): point the current donor scores and the rows they
 * came from into cur_mem: <nq> striped vectors for each of the <ndonor>
 * scores, then <nq> for each of their rows.
 */
static void
set_cur_ptrs(P7_ODONORS *od, int ndonor, int nq)
{
  __m128 *base;
  int d;

  if (ndonor == 0) return;
  base = (__m128 *) (((unsigned long int) od->cur_mem + 15) & (~0xf));
  for (d = 0; d < ndonor; d++) {
    od->score[d] = base + (size_t) d * nq;
    od->pos[d]   = (__m128i *) (base + (size_t) (ndonor + d) * nq);
  }
}


/*****************************************************************
 * 1. The P7_ODONORS SSE lifecycle functions.
 *****************************************************************/

/* Function:  p7_odonors_Create_sse()
 *
 * Purpose:   Allocate a <P7_ODONORS> for a model of up to <M_hint>
 *            nodes using SSE (128-bit) vectors: <ndonor> donor scores and
 *            positions per model position, and <K> checkpoints that
 *            each hold a copy of both. Each donor score is
 *            p7O_NQF(M_hint) vectors. AVX pointer fields are
 *            initialized to NULL so the object can be safely destroyed
 *            by any ISA path.
 *
 * Returns:   Pointer to the new <P7_ODONORS> on success.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_ODONORS *
p7_odonors_Create_sse(int M_hint, int ndonor, int K)
{
  P7_ODONORS *od;
  int         nq = p7O_NQF(M_hint);
  int         status;

  od = NULL;
  ESL_ALLOC(od, sizeof(P7_ODONORS));

  /* AVX fields — not used on the SSE path */
#ifdef eslENABLE_AVX
  od->score_avx   = NULL;
  od->pos_avx     = NULL;
  od->cur_mem_avx = NULL;
  od->ck_mem_avx  = NULL;
  od->allocQ4_avx = 0;
#endif

  /* SSE fields */
  od->score       = NULL;
  od->pos         = NULL;
  od->cur_mem     = NULL;
  od->ck_mem      = NULL;
  od->allocQ4     = 0;

  od->allocM = M_hint;
  od->ndonor = ndonor;
  od->allocK = K;

  ESL_ALLOC(od->cur_mem, sizeof(__m128) * 2 * ndonor * nq + 15);
  ESL_ALLOC(od->score,   sizeof(__m128 *) * ESL_MAX(ndonor, 1));
  ESL_ALLOC(od->pos,     sizeof(__m128i *) * ESL_MAX(ndonor, 1));
  ESL_ALLOC(od->ck_mem,  sizeof(__m128) * (size_t) K * 2 * ndonor * nq + 15);

  set_cur_ptrs(od, ndonor, nq);
  od->allocQ4 = nq;

  return od;

 ERROR:
  p7_odonors_Destroy_sse(od);
  return NULL;
}


/* Function:  p7_odonors_GrowTo_sse()
 *
 * Purpose:   Ensure that <od> (an SSE-allocated <P7_ODONORS>) has
 *            storage for at least <M> model nodes, <ndonor> donor
 *            scores per model position, and <K> checkpoints. Returns
 *            immediately if the existing allocation is sufficient.
 *            Otherwise frees and re-allocates the SSE backing memory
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
p7_odonors_GrowTo_sse(P7_ODONORS *od, int M, int ndonor, int K)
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
    ESL_RALLOC(od->score, p, sizeof(__m128 *) * ndonor);
    ESL_RALLOC(od->pos,   p, sizeof(__m128i *) * ndonor);
  }

  ESL_ALLOC(od->cur_mem, sizeof(__m128) * 2 * ndonor * nq + 15);
  ESL_ALLOC(od->ck_mem,  sizeof(__m128) * (size_t) K * 2 * ndonor * nq + 15);

  set_cur_ptrs(od, ndonor, nq);

  od->allocM     = ESL_MAX(M, od->allocM);
  od->ndonor     = ndonor;
  od->allocK     = K;
  od->allocQ4 = nq;

  return eslOK;

 ERROR:
  p7_odonors_Destroy_sse(od);
  return status;
}


/* Function:  p7_odonors_Destroy_sse()
 *
 * Purpose:   Free a <P7_ODONORS> that was allocated by
 *            p7_odonors_Create_sse(). Safe to call on NULL.
 */
void
p7_odonors_Destroy_sse(P7_ODONORS *od)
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

/* Function:  p7_odonors_Save_sse()
 *
 * Purpose:   Copy the current donor scores of <od> and the rows they
 *            came from into checkpoint <k>, for a model of length <M>.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if <k> or <M> doesn't fit <od>.
 */
int
p7_odonors_Save_sse(P7_ODONORS *od, int M, int k)
{
  size_t nbytes = sizeof(__m128) * p7O_NQF(M);
  __m128  *ck;
  int    d;

  if (k < 0 || k >= od->allocK || p7O_NQF(M) > od->allocQ4)
    ESL_EXCEPTION(eslEINVAL, "checkpoint %d for M=%d doesn't fit", k, M);

  ck = ck_base(od, k);
  for (d = 0; d < od->ndonor; d++) memcpy(ck + (size_t) d                * od->allocQ4, od->score[d], nbytes);
  for (d = 0; d < od->ndonor; d++) memcpy(ck + (size_t) (od->ndonor + d) * od->allocQ4, od->pos[d],   nbytes);
  return eslOK;
}


/* Function:  p7_odonors_Load_sse()
 *
 * Purpose:   Copy checkpoint <k> back into the current donor scores of
 *            <od> and the rows they came from, for a model of length
 *            <M>.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if <k> or <M> doesn't fit <od>.
 */
int
p7_odonors_Load_sse(P7_ODONORS *od, int M, int k)
{
  size_t nbytes = sizeof(__m128) * p7O_NQF(M);
  __m128  *ck;
  int    d;

  if (k < 0 || k >= od->allocK || p7O_NQF(M) > od->allocQ4)
    ESL_EXCEPTION(eslEINVAL, "checkpoint %d for M=%d doesn't fit", k, M);

  ck = ck_base(od, k);
  for (d = 0; d < od->ndonor; d++) memcpy(od->score[d], ck + (size_t) d                * od->allocQ4, nbytes);
  for (d = 0; d < od->ndonor; d++) memcpy(od->pos[d],   ck + (size_t) (od->ndonor + d) * od->allocQ4, nbytes);
  return eslOK;
}

#endif /* eslENABLE_SSE */
