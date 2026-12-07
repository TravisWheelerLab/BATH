/* p7_odonors_avx.c — AVX2 (256-bit) implementations of P7_ODONORS management.
 */
#include "p7_config.h"

#ifdef eslENABLE_AVX

#include <string.h>

#include <immintrin.h>

#include "easel.h"
#include "bath.h"
#include "impl_avx.h"


/* ck_base(): first vector of checkpoint <k>. A checkpoint holds the
 * striped vectors of each of the <ndonor> donor scores, then those of
 * the rows the scores came from.
 */
static inline __m256 *
ck_base(const P7_ODONORS *od, int k)
{
  __m256 *base = (__m256 *) (((unsigned long int) ((char *) od->ck_mem_avx + 31)) & (~0x1f));
  return base + (size_t) k * 2 * od->ndonor * od->allocQ4_avx;
}

/* set_cur_ptrs(): point the current donor scores and the rows they
 * came from into cur_mem_avx: <nq> striped vectors for each of the <ndonor>
 * scores, then <nq> for each of their rows.
 */
static void
set_cur_ptrs(P7_ODONORS *od, int ndonor, int nq)
{
  __m256 *base;
  int d;

  if (ndonor == 0) return;
  base = (__m256 *) (((unsigned long int) od->cur_mem_avx + 31) & (~0x1f));
  for (d = 0; d < ndonor; d++) {
    od->score_avx[d] = base + (size_t) d * nq;
    od->pos_avx[d]   = (__m256i *) (base + (size_t) (ndonor + d) * nq);
  }
}


/*****************************************************************
 * 1. The P7_ODONORS AVX2 lifecycle functions.
 *****************************************************************/

/* Function:  p7_odonors_Create_avx()
 *
 * Purpose:   Allocate a <P7_ODONORS> for a model of up to <M_hint>
 *            nodes using AVX2 (256-bit) vectors: <ndonor> donor scores and
 *            positions per model position, and <K> checkpoints that
 *            each hold a copy of both. Each donor score is
 *            p7O_NQF_AVX(M_hint) vectors. SSE pointer fields are
 *            initialized to NULL so the object can be safely destroyed
 *            by any ISA path.
 *
 * Returns:   Pointer to the new <P7_ODONORS> on success.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_ODONORS *
p7_odonors_Create_avx(int M_hint, int ndonor, int K)
{
  P7_ODONORS *od;
  int         nq = p7O_NQF_AVX(M_hint);
  int         status;

  od = NULL;
  ESL_ALLOC(od, sizeof(P7_ODONORS));

  /* SSE fields — not used on the AVX path */
#ifdef eslENABLE_SSE
  od->score   = NULL;
  od->pos     = NULL;
  od->cur_mem = NULL;
  od->ck_mem  = NULL;
  od->allocQ4 = 0;
#endif

  /* AVX fields */
  od->score_avx       = NULL;
  od->pos_avx         = NULL;
  od->cur_mem_avx     = NULL;
  od->ck_mem_avx      = NULL;
  od->allocQ4_avx     = 0;

  od->allocM = M_hint;
  od->ndonor = ndonor;
  od->allocK = K;

  ESL_ALLOC(od->cur_mem_avx, sizeof(__m256) * 2 * ndonor * nq + 31);
  ESL_ALLOC(od->score_avx,   sizeof(__m256 *) * ESL_MAX(ndonor, 1));
  ESL_ALLOC(od->pos_avx,     sizeof(__m256i *) * ESL_MAX(ndonor, 1));
  ESL_ALLOC(od->ck_mem_avx,  sizeof(__m256) * (size_t) K * 2 * ndonor * nq + 31);

  set_cur_ptrs(od, ndonor, nq);
  od->allocQ4_avx = nq;

  return od;

 ERROR:
  p7_odonors_Destroy_avx(od);
  return NULL;
}


/* Function:  p7_odonors_GrowTo_avx()
 *
 * Purpose:   Ensure that <od> (an AVX2-allocated <P7_ODONORS>) has
 *            storage for at least <M> model nodes, <ndonor> donor
 *            scores per model position, and <K> checkpoints. Returns
 *            immediately if the existing allocation is sufficient.
 *            Otherwise frees and re-allocates the AVX2 backing memory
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
p7_odonors_GrowTo_avx(P7_ODONORS *od, int M, int ndonor, int K)
{
  int   nq = p7O_NQF_AVX(M);
  void *p;
  int   status;

  if (nq <= od->allocQ4_avx && ndonor <= od->ndonor && K <= od->allocK) return eslOK;

  nq     = ESL_MAX(nq,     od->allocQ4_avx);
  ndonor = ESL_MAX(ndonor, od->ndonor);
  K      = ESL_MAX(K,      od->allocK);

  if (od->cur_mem_avx != NULL) { free(od->cur_mem_avx); od->cur_mem_avx = NULL; }
  if (od->ck_mem_avx  != NULL) { free(od->ck_mem_avx);  od->ck_mem_avx  = NULL; }

  if (ndonor > od->ndonor) {
    ESL_RALLOC(od->score_avx, p, sizeof(__m256 *) * ndonor);
    ESL_RALLOC(od->pos_avx,   p, sizeof(__m256i *) * ndonor);
  }

  ESL_ALLOC(od->cur_mem_avx, sizeof(__m256) * 2 * ndonor * nq + 31);
  ESL_ALLOC(od->ck_mem_avx,  sizeof(__m256) * (size_t) K * 2 * ndonor * nq + 31);

  set_cur_ptrs(od, ndonor, nq);

  od->allocM     = ESL_MAX(M, od->allocM);
  od->ndonor     = ndonor;
  od->allocK     = K;
  od->allocQ4_avx = nq;

  return eslOK;

 ERROR:
  p7_odonors_Destroy_avx(od);
  return status;
}


/* Function:  p7_odonors_Destroy_avx()
 *
 * Purpose:   Free a <P7_ODONORS> that was allocated by
 *            p7_odonors_Create_avx(). Safe to call on NULL.
 */
void
p7_odonors_Destroy_avx(P7_ODONORS *od)
{
  if (od == NULL) return;

  if (od->cur_mem_avx != NULL) free(od->cur_mem_avx);
  if (od->score_avx   != NULL) free(od->score_avx);
  if (od->pos_avx     != NULL) free(od->pos_avx);
  if (od->ck_mem_avx  != NULL) free(od->ck_mem_avx);

  free(od);
}


/*****************************************************************
 * 2. Saving and loading checkpoints.
 *****************************************************************/

/* Function:  p7_odonors_Save_avx()
 *
 * Purpose:   Copy the current donor scores of <od> and the rows they
 *            came from into checkpoint <k>, for a model of length <M>.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if <k> or <M> doesn't fit <od>.
 */
int
p7_odonors_Save_avx(P7_ODONORS *od, int M, int k)
{
  size_t nbytes = sizeof(__m256) * p7O_NQF_AVX(M);
  __m256  *ck;
  int    d;

  if (k < 0 || k >= od->allocK || p7O_NQF_AVX(M) > od->allocQ4_avx)
    ESL_EXCEPTION(eslEINVAL, "checkpoint %d for M=%d doesn't fit", k, M);

  ck = ck_base(od, k);
  for (d = 0; d < od->ndonor; d++) memcpy(ck + (size_t) d                * od->allocQ4_avx, od->score_avx[d], nbytes);
  for (d = 0; d < od->ndonor; d++) memcpy(ck + (size_t) (od->ndonor + d) * od->allocQ4_avx, od->pos_avx[d],   nbytes);
  return eslOK;
}


/* Function:  p7_odonors_Load_avx()
 *
 * Purpose:   Copy checkpoint <k> back into the current donor scores of
 *            <od> and the rows they came from, for a model of length
 *            <M>.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEINVAL> if <k> or <M> doesn't fit <od>.
 */
int
p7_odonors_Load_avx(P7_ODONORS *od, int M, int k)
{
  size_t nbytes = sizeof(__m256) * p7O_NQF_AVX(M);
  __m256  *ck;
  int    d;

  if (k < 0 || k >= od->allocK || p7O_NQF_AVX(M) > od->allocQ4_avx)
    ESL_EXCEPTION(eslEINVAL, "checkpoint %d for M=%d doesn't fit", k, M);

  ck = ck_base(od, k);
  for (d = 0; d < od->ndonor; d++) memcpy(od->score_avx[d], ck + (size_t) d                * od->allocQ4_avx, nbytes);
  for (d = 0; d < od->ndonor; d++) memcpy(od->pos_avx[d],   ck + (size_t) (od->ndonor + d) * od->allocQ4_avx, nbytes);
  return eslOK;
}

#endif /* eslENABLE_AVX */
