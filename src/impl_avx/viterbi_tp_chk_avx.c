/* Checkpointed transposed Viterbi; AVX2 implementations for impl_avx dispatch.
 * These are the _avx-suffixed versions called by the runtime dispatcher in viterbi_tp_chk.c.
 *
 * The transposed Viterbi (p7_GViterbi_Transposed()) has one row per
 * model position k and one column per target residue i. Here the
 * columns of a row are striped across AVX2 vectors, residue i in
 * stripe (i-1) % Q, lane (i-1) / Q. The rows go into a P7_CHKOMX, a
 * matrix named for rows that are residues and striped columns that are
 * model positions. Used here with the roles swapped, its fields named
 * for the model hold target values and the other way around: cx->M
 * holds the target length L and cx->L the model length M, and
 * p7_chkomx_FGetMDI_avx(cx, s, k, i) reads row k, residue i. Each row
 * needs only the row before it, so a checkpoint saves one row.
 *
 * The emission score of each lane comes from row k's tables in the
 * P7_OTPROFILE, looked up by the lane's residue code with
 * _mm256_permutevar8x32_ps().
 *
 * Contents:
 *    1. Rows of the DP.
 *    2. p7_Viterbi_TransposedChk_avx()
 *    3. p7_Viterbi_TransposedTraceChk_avx()
 */

#include "p7_config.h"

#ifdef eslENABLE_AVX

#include <stdint.h>

#include <immintrin.h>          /* AVX2 */

#include "easel.h"
#include "esl_avx.h"

#include "bath.h"
#include "impl_avx.h"

/* Cells of a loaded row k of a transposed P7_CHKOMX <cx>, for model
 * position k and residue i; column i = 0 is -infinity and isn't stored.
 */
#define MMXTo(k,i) tp_cell(cx, p7X_M, (k), (i))
#define IMXTo(k,i) tp_cell(cx, p7X_I, (k), (i))
#define DMXTo(k,i) tp_cell(cx, p7X_D, (k), (i))


/*****************************************************************
 * 1. Rows of the DP.
 *****************************************************************/

/* avx_rightshift_ps(): shift a __m256 right by one float lane, filling lane 0 with -infinity. */
static inline __m256
avx_rightshift_ps(__m256 v, __m256 infv)
{
  return _mm256_blend_ps(esl_avx_rightshiftz_float(v), infv, 0x01);
}

/* avx_hmax_ps(): the largest of the 8 lanes of <v>. */
static inline float
avx_hmax_ps(__m256 v)
{
  __m128 a = _mm256_extractf128_ps(v, 0);
  __m128 b = _mm256_extractf128_ps(v, 1);
  float  x;

  a = _mm_max_ps(a, b);
  a = _mm_max_ps(a, _mm_shuffle_ps(a, a, _MM_SHUFFLE(2,3,0,1)));
  a = _mm_max_ps(a, _mm_shuffle_ps(a, a, _MM_SHUFFLE(1,0,3,2)));
  _mm_store_ss(&x, a);
  return x;
}

/* tp_lookup(): the score of each lane's residue in the table <tab> of
 * p7OT_NX scores (p7OT_NV_AVX = 4 vectors): residue code x in lane z of <xv> gives
 * tab[x] in lane z. _mm256_permutevar8x32_ps() picks entry x % 8 of
 * each vector; bits 3 and 4 of x choose among the four.
 */
static inline __m256
tp_lookup(const __m256 *tab, __m256i xv)
{
  __m256 b3 = _mm256_castsi256_ps(_mm256_slli_epi32(xv, 28));   /* sign bit = bit 3 of x */
  __m256 b4 = _mm256_castsi256_ps(_mm256_slli_epi32(xv, 27));   /* sign bit = bit 4 of x */
  __m256 lo = _mm256_blendv_ps(_mm256_permutevar8x32_ps(tab[0], xv), _mm256_permutevar8x32_ps(tab[1], xv), b3);
  __m256 hi = _mm256_blendv_ps(_mm256_permutevar8x32_ps(tab[2], xv), _mm256_permutevar8x32_ps(tab[3], xv), b3);

  return _mm256_blendv_ps(lo, hi, b4);
}

/* tp_cell(): state <s> of residue <i> in row <k> of <cx>, which must be
 * loaded. With the roles swapped, FGetMDI's row argument takes the model
 * position and its column argument the residue. */
static inline float
tp_cell(const P7_CHKOMX *cx, int s, int k, int i)
{
  return (i < 1 ? -eslINFINITY : p7_chkomx_FGetMDI_avx(cx, s, k, i));
}

/* tp_stripe_residues(): set <xv> to the residue codes of <dsq> 1..L,
 * striped over <Q> vectors, with p7OT_PADX in the lanes past L.
 */
static void
tp_stripe_residues(const ESL_DSQ *dsq, int L, int Q, __m256i *xv)
{
  union { __m256i v; int32_t x[8]; } u;
  int q;
  int z;
  int i;

  for (q = 0; q < Q; q++)
    {
      for (z = 0; z < 8; z++)
        {
          i      = z * Q + q + 1;
          u.x[z] = (i <= L ? (int32_t) dsq[i] : p7OT_PADX);
        }
      xv[q] = u.v;
    }
}

/* tp_viterbi_init(): row 0 of <cx>: no model position used yet. */
static void
tp_viterbi_init(const P7_OTPROFILE *otp, P7_CHKOMX *cx, int Q)
{
  __m256 *dpc  = cx->dpf_avx[0];
  float  *xmx  = cx->xmx;
  __m256  infv = _mm256_set1_ps(-eslINFINITY);
  int     q;

  for (q = 0; q < Q; q++)
    MMO(dpc,q) = IMO(dpc,q) = DMO(dpc,q) = infv;

  XMXo(0,p7X_N)     = 0.;
  XMXo(0,p7X_B)     = otp->xsc[p7P_N][p7P_MOVE];
  XMXo(0,p7X_E)     = XMXo(0,p7X_J) = XMXo(0,p7X_C) = -eslINFINITY;
  XMXo(0,p7X_SCALE) = 0.;
}

/* tp_viterbi_row(): row <k> (1..M) of <cx> from row k-1, both loaded:
 * the M, D and I cells of every residue, then the special states. <xv>
 * holds the striped residue codes; <iev> is room for Q vectors, which
 * get row k's insert emission scores. The H state is in the J cell.
 */
static void
tp_viterbi_row(const P7_OTPROFILE *otp, const __m256i *xv, P7_CHKOMX *cx, __m256 *iev, int k, int Q)
{
  const __m256 *mtab  = otp->rfv_avx + (k * p7P_NR + p7P_MSC) * p7OT_NV_AVX;
  const __m256 *itab  = otp->rfv_avx + (k * p7P_NR + p7P_ISC) * p7OT_NV_AVX;
  __m256       *dpp   = cx->dpf_avx[k-1];
  __m256       *dpc   = cx->dpf_avx[k];
  float        *xmx   = cx->xmx;
  int           M     = otp->M;
  __m256        infv  = _mm256_set1_ps(-eslINFINITY);
  __m256        tMM   = _mm256_set1_ps(p7OT_TSC(otp, k-1, p7P_MM));
  __m256        tIM   = _mm256_set1_ps(p7OT_TSC(otp, k-1, p7P_IM));
  __m256        tDM   = _mm256_set1_ps(p7OT_TSC(otp, k-1, p7P_DM));
  __m256        tMD   = _mm256_set1_ps(p7OT_TSC(otp, k-1, p7P_MD));
  __m256        tDD   = _mm256_set1_ps(p7OT_TSC(otp, k-1, p7P_DD));
  __m256        xBv   = _mm256_set1_ps(XMXo(k-1,p7X_B) + p7OT_TSC(otp, k-1, p7P_BM));
  __m256        tMI;
  __m256        tII;
  __m256        mpv, ipv, dpv;
  __m256        sv;
  __m256        xEv;
  float         sc;
  int           q;
  int           pass;

  /* M and D cells, and E: M(k,i) comes from row k-1 at residue i-1
   * (the stripe before, or the last stripe shifted one lane), or from
   * B(k-1); D(k,i) comes from row k-1 at residue i.
   */
  mpv = avx_rightshift_ps(MMO(dpp,Q-1), infv);
  ipv = avx_rightshift_ps(IMO(dpp,Q-1), infv);
  dpv = avx_rightshift_ps(DMO(dpp,Q-1), infv);
  xEv = infv;
  for (q = 0; q < Q; q++)
    {
      sv = _mm256_max_ps(_mm256_add_ps(mpv, tMM), _mm256_add_ps(ipv, tIM));
      sv = _mm256_max_ps(sv, _mm256_add_ps(dpv, tDM));
      sv = _mm256_max_ps(sv, xBv);
      sv = _mm256_add_ps(sv, tp_lookup(mtab, xv[q]));

      mpv = MMO(dpp,q);
      ipv = IMO(dpp,q);
      dpv = DMO(dpp,q);

      MMO(dpc,q) = sv;
      DMO(dpc,q) = _mm256_max_ps(_mm256_add_ps(mpv, tMD), _mm256_add_ps(dpv, tDD));

      /* E: a segment ends at a match, anywhere if local (M_M->E scores 0); D_M->E too */
      if      (k == M)     xEv = _mm256_max_ps(xEv, _mm256_max_ps(sv, DMO(dpc,q)));
      else if (otp->islocal) xEv = _mm256_max_ps(xEv, sv);
    }

  /* I cells: I(k,i) comes from M or I of this row at residue i-1. The
   * first pass takes I of the residue before each stripe's first lane as
   * -infinity; each further pass carries I(k,i-1) into the next lane,
   * until no cell changes.
   */
  if (k < M)
    {
      tMI = _mm256_set1_ps(p7OT_TSC(otp, k, p7P_MI));
      tII = _mm256_set1_ps(p7OT_TSC(otp, k, p7P_II));

      mpv = avx_rightshift_ps(MMO(dpc,Q-1), infv);
      ipv = infv;
      for (q = 0; q < Q; q++)
        {
          iev[q] = tp_lookup(itab, xv[q]);
          sv     = _mm256_max_ps(_mm256_add_ps(mpv, tMI), _mm256_add_ps(ipv, tII));
          sv     = _mm256_add_ps(sv, iev[q]);
          mpv    = MMO(dpc,q);
          IMO(dpc,q) = ipv = sv;
        }

      for (pass = 1; pass < 8; pass++)
        {
          ipv = avx_rightshift_ps(IMO(dpc,Q-1), infv);
          for (q = 0; q < Q; q++)
            {
              sv = _mm256_add_ps(_mm256_add_ps(ipv, tII), iev[q]);
              if (_mm256_movemask_ps(_mm256_cmp_ps(sv, IMO(dpc,q), _CMP_GT_OQ)) == 0) break;
              IMO(dpc,q) = ipv = _mm256_max_ps(sv, IMO(dpc,q));
            }
          if (q < Q) break;
        }
    }
  else
    for (q = 0; q < Q; q++) IMO(dpc,q) = infv;

  /* The special states. E must be done; B follows N and H. */
  XMXo(k,p7X_E) = avx_hmax_ps(xEv);

  sc            = XMXo(k-1,p7X_J) + otp->xsc[p7P_H][p7P_LOOP];                    /* H->H */
  XMXo(k,p7X_J) = ESL_MAX(sc, XMXo(k,p7X_E) + otp->xsc[p7P_E][p7P_LOOP]);        /* E->H is E's "loop" */

  sc            = XMXo(k-1,p7X_C) + otp->xsc[p7P_C][p7P_LOOP];
  XMXo(k,p7X_C) = ESL_MAX(sc, XMXo(k,p7X_E) + otp->xsc[p7P_E][p7P_MOVE]);

  XMXo(k,p7X_N) = XMXo(k-1,p7X_N) + otp->xsc[p7P_N][p7P_LOOP];

  sc            = XMXo(k,p7X_N) + otp->xsc[p7P_N][p7P_MOVE];                      /* N->B is N's move */
  XMXo(k,p7X_B) = ESL_MAX(sc, XMXo(k,p7X_J) + otp->xsc[p7P_H][p7P_MOVE]);        /* H->B is H's move */

  XMXo(k,p7X_SCALE) = 0.;
}

/* tp_residue_mem(): allocate room for the striped residue codes <ret_xv>
 * and the insert emission scores <ret_iev> of a target of <Q> stripes,
 * 32-byte aligned in <ret_mem>, which the caller frees.
 */
static int
tp_residue_mem(int Q, void **ret_mem, __m256i **ret_xv, __m256 **ret_iev)
{
  void *mem = NULL;
  int   status;

  ESL_ALLOC(mem, sizeof(__m256) * 2 * Q + 31);
  *ret_xv  = (__m256i *) (((uintptr_t) mem + 31) & ~((uintptr_t) 31));
  *ret_iev = (__m256 *)  (*ret_xv + Q);
  *ret_mem = mem;
  return eslOK;

 ERROR:
  *ret_mem = NULL;
  return status;
}


/*****************************************************************
 * 2. p7_Viterbi_TransposedChk_avx()
 *****************************************************************/

/* Function:  p7_Viterbi_TransposedChk_avx()
 * Synopsis:  AVX2 checkpointed transposed Viterbi fill.
 *
 * Purpose:   The fill of p7_GViterbi_Transposed(), with the residues of
 *            each row striped over AVX2 vectors and the rows kept in the
 *            checkpointed matrix <cx>, so that
 *            p7_Viterbi_TransposedTraceChk_avx() can compute any block
 *            of rows again. Cell for cell, the scores are those of
 *            p7_GViterbi_Transposed().
 *
 *            <cx> is a forward P7_CHKOMX with p7X_NSCELLS cells, used
 *            with its roles swapped: its rows are model positions and
 *            its striped columns are residues. It is grown with
 *            p7_chkomx_GrowTo_avx(cx, L, otp->M, blockR), the target
 *            length in place of the model's and the model length in
 *            place of the target's, and saves at least one row per
 *            checkpoint. On return the last block is loaded, the
 *            special states of every row are in <cx->xmx> (H in the J
 *            cell), <cx->M> holds <L>, and <cx->L> holds the model
 *            length.
 *
 * Args:      dsq    - sequence in digitized form, 1..L
 *            L      - length of dsq
 *            otp    - transposed SIMD profile
 *            cx     - checkpointed matrix, rows and columns swapped
 *            opt_sc - optRETURN: Viterbi score in nats
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEINVAL> if <cx> doesn't fit this comparison.
 *            <eslEMEM> on allocation failure.
 */
int
p7_Viterbi_TransposedChk_avx(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, float *opt_sc)
{
  void    *mem    = NULL;
  __m256i *xv     = NULL;
  __m256  *iev    = NULL;
  int      M      = otp->M;
  int      Q      = p7O_NQF_AVX(L);
  int      blockR = cx->blockR;
  int      b;
  int      end;
  int      k;
  int      status;

  if (cx->nscells != p7X_NSCELLS)                                             ESL_EXCEPTION(eslEINVAL, "DP matrix must have p7X_NSCELLS cells per stripe position");
  if (cx->dir != p7_CHK_FORWARD || cx->saveR < 1)                             ESL_EXCEPTION(eslEINVAL, "DP matrix must run forward and save at least one row");
  if (cx->allocQ4_avx < Q || cx->allocP < M + 1 || cx->allocXR < M + 1)     ESL_EXCEPTION(eslEINVAL, "checkpointed matrix too small");
  if (cx->allocK < M / blockR)                                                ESL_EXCEPTION(eslEINVAL, "checkpointed matrix has too few checkpoints");

  if ((status = tp_residue_mem(Q, &mem, &xv, &iev)) != eslOK) goto ERROR;
  tp_stripe_residues(dsq, L, Q, xv);

  cx->M = L;   /* roles swapped: P7_CHKOMX's M is the striped width, its L the last row */
  cx->L = M;
  if ((status = p7_chkomx_StartBlock_avx(cx, 0)) != eslOK) goto ERROR;
  tp_viterbi_init(otp, cx, Q);

  for (b = 0; b <= M; b += blockR)
    {
      if (b > 0 && (status = p7_chkomx_StartBlock_avx(cx, b)) != eslOK) goto ERROR;
      end = ESL_MIN(M, b + blockR - 1);
      for (k = ESL_MAX(1, b); k <= end; k++)
        tp_viterbi_row(otp, xv, cx, iev, k, Q);
    }

  /* T state (not stored) */
  if (opt_sc != NULL) *opt_sc = cx->xmx[M * p7X_NXCELLS + p7X_C] + otp->xsc[p7P_C][p7P_MOVE];
  free(mem);
  return eslOK;

 ERROR:
  if (mem != NULL) free(mem);
  return status;
}


/*****************************************************************
 * 3. p7_Viterbi_TransposedTraceChk_avx()
 *****************************************************************/

/* tp_load_block(): load the block of rows starting at <b> and compute
 * its rows again: from row 0 for the first block, otherwise from the
 * checkpointed row b-1.
 */
static int
tp_load_block(const P7_OTPROFILE *otp, const __m256i *xv, P7_CHKOMX *cx, __m256 *iev, int b, int Q)
{
  int end = ESL_MIN(otp->M, b + cx->blockR - 1);
  int k;
  int status;

  if ((status = p7_chkomx_LoadBlock_avx(cx, b)) != eslOK) return status;

  if (b == 0) tp_viterbi_init(otp, cx, Q);
  for (k = ESL_MAX(1, b); k <= end; k++)
    tp_viterbi_row(otp, xv, cx, iev, k, Q);
  return eslOK;
}

/* Function:  p7_Viterbi_TransposedTraceChk_avx()
 * Synopsis:  Traceback of a checkpointed transposed Viterbi matrix.
 *
 * Purpose:   Traceback of <cx>, filled by p7_Viterbi_TransposedChk_avx()
 *            for <dsq> and <otp>, giving the trace that p7_GTrace_Transposed()
 *            gives for the full matrix: S N..N B (segment) E H..H B
 *            (segment) E ... C..C T, with H stored as p7T_J. The trace
 *            runs from the last block of rows back to the first,
 *            computing each block it enters again from its checkpoint.
 *
 * Args:      dsq    - digital sequence aligned to, 1..L
 *            L      - length of <dsq>
 *            otp    - transposed SIMD profile used by the fill
 *            cx     - checkpointed matrix filled by p7_Viterbi_TransposedChk_avx()
 *            tr     - storage for the recovered traceback
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEINVAL> if <cx> isn't filled for this comparison.
 *            <eslFAIL> if the matrix can't be traced, or if even the
 *            optimal path has zero probability.
 *            <eslEMEM> on allocation error.
 */
int
p7_Viterbi_TransposedTraceChk_avx(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, P7_TRACE *tr)
{
  void    *mem    = NULL;
  __m256i *xv     = NULL;
  __m256  *iev    = NULL;
  float   *xmx    = cx->xmx;
  float    r_tol  = 1e-5;    /* relative tolerance for floating point "equality" test */
  float    a_tol  = 1e-4;    /* absolute tolerance for floating point "equality" test */
  int      M      = otp->M;
  int      Q      = p7O_NQF_AVX(L);
  int      blockR = cx->blockR;
  int      k      = M;
  int      i      = 0;
  int      b;
  int      sprv;
  int      scur;
  int      status;

  /* roles swapped, as set by the fill: cx->M is L, cx->L is M */
  if (cx->M != L || cx->L != M || cx->b != (M / blockR) * blockR) ESL_XEXCEPTION(eslEINVAL, "matrix isn't filled for this comparison");
  if (tr->N != 0)                                                   ESL_XEXCEPTION(eslEINVAL, "trace isn't empty: forgot to Reuse()?");

  if ((status = tp_residue_mem(Q, &mem, &xv, &iev)) != eslOK) goto ERROR;
  tp_stripe_residues(dsq, L, Q, xv);

  if ((status = p7_trace_Append(tr, p7T_T, 0, 0)) != eslOK) goto ERROR;
  if ((status = p7_trace_Append(tr, p7T_C, 0, 0)) != eslOK) goto ERROR;
  sprv = p7T_C;

  while (sprv != p7T_S) {

    /* E, M, D and I read row k, and M and D row k-1 too. Row k-1 is in
     * row k's block, or is the row saved before it. */
    if (sprv == p7T_E || sprv == p7T_M || sprv == p7T_D || sprv == p7T_I)
      {
        b = (k / blockR) * blockR;
        if (b != cx->b && (status = tp_load_block(otp, xv, cx, iev, b, Q)) != eslOK) goto ERROR;
      }

    switch (sprv) {
    case p7T_C:         /* C(k) comes from C(k-1) or E(k) */
      if (XMXo(k,p7X_C) == -eslINFINITY) ESL_XEXCEPTION(eslFAIL, "impossible C reached at k=%d", k);

      if      (esl_FCompare(XMXo(k,p7X_C), XMXo(k-1,p7X_C) + otp->xsc[p7P_C][p7P_LOOP], r_tol, a_tol) == eslOK) scur = p7T_C;
      else if (esl_FCompare(XMXo(k,p7X_C), XMXo(k,  p7X_E) + otp->xsc[p7P_E][p7P_MOVE], r_tol, a_tol) == eslOK) scur = p7T_E;
      else ESL_XEXCEPTION(eslFAIL, "C at k=%d couldn't be traced", k);
      break;

    case p7T_E:         /* E(k) comes from M(k,i), or D(k,i) at k = M. i set here */
      if (XMXo(k,p7X_E) == -eslINFINITY) ESL_XEXCEPTION(eslFAIL, "impossible E reached at k=%d", k);

      scur = p7T_BOGUS;
      for (i = L; i >= 1; i--)
        {
          if      (esl_FCompare(XMXo(k,p7X_E), MMXTo(k,i), r_tol, a_tol) == eslOK)           { scur = p7T_M; break; }
          else if (k == M && esl_FCompare(XMXo(k,p7X_E), DMXTo(k,i), r_tol, a_tol) == eslOK) { scur = p7T_D; break; }
        }
      if (i == 0) ESL_XEXCEPTION(eslFAIL, "E at k=%d couldn't be traced", k);
      break;

    case p7T_M:         /* M(k,i) comes from k-1,i-1, or B(k-1) */
      if (MMXTo(k,i) == -eslINFINITY) ESL_XEXCEPTION(eslFAIL, "impossible M reached at k=%d,i=%d", k,i);

      if      (esl_FCompare(MMXTo(k,i), XMXo(k-1,p7X_B) + p7OT_TSC(otp, k-1, p7P_BM) + p7OT_MSC_AVX(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_B;
      else if (esl_FCompare(MMXTo(k,i), MMXTo(k-1,i-1)  + p7OT_TSC(otp, k-1, p7P_MM) + p7OT_MSC_AVX(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_M;
      else if (esl_FCompare(MMXTo(k,i), IMXTo(k-1,i-1)  + p7OT_TSC(otp, k-1, p7P_IM) + p7OT_MSC_AVX(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_I;
      else if (esl_FCompare(MMXTo(k,i), DMXTo(k-1,i-1)  + p7OT_TSC(otp, k-1, p7P_DM) + p7OT_MSC_AVX(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_D;
      else ESL_XEXCEPTION(eslFAIL, "M at k=%d,i=%d couldn't be traced", k,i);
      k--; i--;
      break;

    case p7T_D:         /* D(k,i) comes from M or D at k-1,i */
      if (DMXTo(k,i) == -eslINFINITY) ESL_XEXCEPTION(eslFAIL, "impossible D reached at k=%d,i=%d", k,i);

      if      (esl_FCompare(DMXTo(k,i), MMXTo(k-1,i) + p7OT_TSC(otp, k-1, p7P_MD), r_tol, a_tol) == eslOK) scur = p7T_M;
      else if (esl_FCompare(DMXTo(k,i), DMXTo(k-1,i) + p7OT_TSC(otp, k-1, p7P_DD), r_tol, a_tol) == eslOK) scur = p7T_D;
      else ESL_XEXCEPTION(eslFAIL, "D at k=%d,i=%d couldn't be traced", k,i);
      k--;
      break;

    case p7T_I:         /* I(k,i) comes from M or I at k,i-1 */
      if (IMXTo(k,i) == -eslINFINITY) ESL_XEXCEPTION(eslFAIL, "impossible I reached at k=%d,i=%d", k,i);

      if      (esl_FCompare(IMXTo(k,i), MMXTo(k,i-1) + p7OT_TSC(otp, k, p7P_MI) + p7OT_ISC_AVX(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_M;
      else if (esl_FCompare(IMXTo(k,i), IMXTo(k,i-1) + p7OT_TSC(otp, k, p7P_II) + p7OT_ISC_AVX(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_I;
      else ESL_XEXCEPTION(eslFAIL, "I at k=%d,i=%d couldn't be traced", k,i);
      i--;
      break;

    case p7T_N:         /* N(k) comes from N(k-1), or S at k = 0 */
      if (XMXo(k,p7X_N) == -eslINFINITY) ESL_XEXCEPTION(eslFAIL, "impossible N reached at k=%d", k);
      scur = (k == 0 ? p7T_S : p7T_N);
      break;

    case p7T_B:         /* B(k) comes from N(k) or H(k) */
      if (XMXo(k,p7X_B) == -eslINFINITY) ESL_XEXCEPTION(eslFAIL, "impossible B reached at k=%d", k);

      if      (esl_FCompare(XMXo(k,p7X_B), XMXo(k,p7X_N) + otp->xsc[p7P_N][p7P_MOVE], r_tol, a_tol) == eslOK) scur = p7T_N;
      else if (esl_FCompare(XMXo(k,p7X_B), XMXo(k,p7X_J) + otp->xsc[p7P_H][p7P_MOVE], r_tol, a_tol) == eslOK) scur = p7T_H;
      else ESL_XEXCEPTION(eslFAIL, "B at k=%d couldn't be traced", k);
      break;

    case p7T_H:         /* H(k) comes from H(k-1) or E(k) */
      if (XMXo(k,p7X_J) == -eslINFINITY) ESL_XEXCEPTION(eslFAIL, "impossible H reached at k=%d", k);

      if      (esl_FCompare(XMXo(k,p7X_J), XMXo(k-1,p7X_J) + otp->xsc[p7P_H][p7P_LOOP], r_tol, a_tol) == eslOK) scur = p7T_H;
      else if (esl_FCompare(XMXo(k,p7X_J), XMXo(k,  p7X_E) + otp->xsc[p7P_E][p7P_LOOP], r_tol, a_tol) == eslOK) scur = p7T_E;
      else ESL_XEXCEPTION(eslFAIL, "H at k=%d couldn't be traced", k);
      break;

    default: ESL_XEXCEPTION(eslFAIL, "bogus state in traceback");
    }

    /* Append this state; N, H and C carry no k or i */
    if (scur == p7T_N || scur == p7T_H || scur == p7T_C) status = p7_trace_Append(tr, scur, 0, 0);
    else                                                 status = p7_trace_Append(tr, scur, k, i);
    if (status != eslOK) goto ERROR;

    /* N, H and C pass over model position k on their loop: deferred k decrement */
    if ((scur == p7T_N || scur == p7T_H || scur == p7T_C) && scur == sprv) k--;

    sprv = scur;
  }

  free(mem);
  tr->M = M;
  tr->L = L;
  return p7_trace_Reverse(tr);

 ERROR:
  if (mem != NULL) free(mem);
  return status;
}

#endif /* eslENABLE_AVX */
