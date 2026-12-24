/* Checkpointed transposed Viterbi (NEON).
 *
 * The transposed Viterbi (p7_GViterbi_Transposed()) has one row per
 * model position k and one column per target residue i. Here the
 * columns of a row are striped across NEON vectors, residue i in
 * stripe (i-1) % Q, lane (i-1) / Q. The rows go into a P7_CHKOMX, a
 * matrix named for rows that are residues and striped columns that are
 * model positions. Used here with the roles swapped, its fields named
 * for the model hold target values and the other way around: cx->M
 * holds the target length L and cx->L the model length M, and
 * p7_chkomx_FGetMDI(cx, s, k, i) reads row k, residue i. Each row
 * needs only the row before it, so a checkpoint saves one row.
 *
 * NEON has no instruction that looks up a different table entry in each
 * lane, so before the DP of row k a scalar loop fills the row's match
 * and insert emission vectors from row k's tables in the P7_OTPROFILE,
 * one residue at a time.
 *
 * Contents:
 *    1. Rows of the DP.
 *    2. p7_Viterbi_TransposedChk()
 *    3. p7_Viterbi_TransposedTraceChk()
 *    4. Unit tests.
 *    5. Test driver.
 *    6. Benchmark driver.
 */

#include "p7_config.h"

#include <stdint.h>

#include <arm_neon.h>

#include "easel.h"
#include "esl_neon.h"

#include "bath.h"
#include "impl_neon.h"

/* Cells of a loaded row k of a transposed P7_CHKOMX <cx>, for model
 * position k and residue i; column i = 0 is -infinity and isn't stored.
 */
#define MMXTo(k,i) tp_cell(cx, p7X_M, (k), (i))
#define IMXTo(k,i) tp_cell(cx, p7X_I, (k), (i))
#define DMXTo(k,i) tp_cell(cx, p7X_D, (k), (i))


/*****************************************************************
 * 1. Rows of the DP.
 *****************************************************************/

/* neon_rightshift_ps(): shift <v> right by one lane, filling lane 0
 * from <infv>, a vector of -infinity.
 */
static inline float32x4_t
neon_rightshift_ps(float32x4_t v, float32x4_t infv)
{
  return vextq_f32(infv, v, 3);
}

/* neon_hmax_ps(): the largest of the 4 lanes of <v>. */
static inline float
neon_hmax_ps(float32x4_t v)
{
  esl_neon_128f_t u;

  u.f32x4 = v;
  return esl_neon_hmax_f32(u);
}

/* neon_any_gt_ps(): TRUE if any lane of <a> is greater than the same
 * lane of <b>.
 */
static inline int
neon_any_gt_ps(float32x4_t a, float32x4_t b)
{
  uint64x2_t mask = vreinterpretq_u64_u32(vcgtq_f32(a, b));

  return (vgetq_lane_u64(mask, 0) | vgetq_lane_u64(mask, 1)) != 0;
}

/* tp_cell(): state <s> of residue <i> in row <k> of <cx>, which must be
 * loaded. With the roles swapped, FGetMDI's row argument takes the model
 * position and its column argument the residue. */
static inline float
tp_cell(const P7_CHKOMX *cx, int s, int k, int i)
{
  return (i < 1 ? -eslINFINITY : p7_chkomx_FGetMDI(cx, s, k, i));
}

/* tp_stripe_residues(): set <xs> to the residue codes of <dsq> 1..L in
 * striped order, xs[4q + z] for lane z of stripe q, with p7OT_PADX in
 * the lanes past L.
 */
static void
tp_stripe_residues(const ESL_DSQ *dsq, int L, int Q, ESL_DSQ *xs)
{
  int q;
  int z;
  int i;

  for (q = 0; q < Q; q++)
    for (z = 0; z < 4; z++)
      {
        i             = z * Q + q + 1;
        xs[4 * q + z] = (i <= L ? dsq[i] : p7OT_PADX);
      }
}

/* tp_fill_emissions(): fill <mev> and <iev>, <Q> vectors each, with the
 * match and insert scores at model position <k> of the residues whose
 * striped codes are in <xs>.
 */
static void
tp_fill_emissions(const P7_OTPROFILE *otp, const ESL_DSQ *xs, int k, int Q, float32x4_t *mev, float32x4_t *iev)
{
  const float *mtab = (const float *) (otp->rfv + (k * p7P_NR + p7P_MSC) * p7OT_NV_NEON);
  const float *itab = (const float *) (otp->rfv + (k * p7P_NR + p7P_ISC) * p7OT_NV_NEON);
  float       *mf   = (float *) mev;
  float       *ifl  = (float *) iev;
  int          j;

  for (j = 0; j < 4 * Q; j++)
    {
      mf[j]  = mtab[xs[j]];
      ifl[j] = itab[xs[j]];
    }
}

/* tp_viterbi_init(): row 0 of <cx>: no model position used yet. */
static void
tp_viterbi_init(const P7_OTPROFILE *otp, P7_CHKOMX *cx, int Q)
{
  float32x4_t *dpc  = cx->dpf[0];
  float  *xmx  = cx->xmx;
  float32x4_t  infv = vdupq_n_f32(-eslINFINITY);
  int     q;

  for (q = 0; q < Q; q++)
    MMO(dpc,q) = IMO(dpc,q) = DMO(dpc,q) = infv;

  XMXo(0,p7X_N)     = 0.;
  XMXo(0,p7X_B)     = otp->xsc[p7P_N][p7P_MOVE];
  XMXo(0,p7X_E)     = XMXo(0,p7X_J) = XMXo(0,p7X_C) = -eslINFINITY;
  XMXo(0,p7X_SCALE) = 0.;
}

/* tp_viterbi_row(): row <k> (1..M) of <cx> from row k-1, both loaded:
 * the M, D and I cells of every residue, then the special states. <xs>
 * holds the striped residue codes; <mev> and <iev> are room for Q
 * vectors each, which get row k's match and insert emission scores.
 * The H state is in the J cell.
 */
static void
tp_viterbi_row(const P7_OTPROFILE *otp, const ESL_DSQ *xs, P7_CHKOMX *cx, float32x4_t *mev, float32x4_t *iev, int k, int Q)
{
  float32x4_t       *dpp   = cx->dpf[k-1];
  float32x4_t       *dpc   = cx->dpf[k];
  float        *xmx   = cx->xmx;
  int           M     = otp->M;
  float32x4_t        infv  = vdupq_n_f32(-eslINFINITY);
  float32x4_t        tMM   = vdupq_n_f32(p7OT_TSC(otp, k-1, p7P_MM));
  float32x4_t        tIM   = vdupq_n_f32(p7OT_TSC(otp, k-1, p7P_IM));
  float32x4_t        tDM   = vdupq_n_f32(p7OT_TSC(otp, k-1, p7P_DM));
  float32x4_t        tMD   = vdupq_n_f32(p7OT_TSC(otp, k-1, p7P_MD));
  float32x4_t        tDD   = vdupq_n_f32(p7OT_TSC(otp, k-1, p7P_DD));
  float32x4_t        xBv   = vdupq_n_f32(XMXo(k-1,p7X_B) + p7OT_TSC(otp, k-1, p7P_BM));
  float32x4_t        tMI;
  float32x4_t        tII;
  float32x4_t        mpv, ipv, dpv;
  float32x4_t        sv;
  float32x4_t        xEv;
  float         sc;
  int           q;
  int           pass;

  tp_fill_emissions(otp, xs, k, Q, mev, iev);

  /* M and D cells, and E: M(k,i) comes from row k-1 at residue i-1
   * (the stripe before, or the last stripe shifted one lane), or from
   * B(k-1); D(k,i) comes from row k-1 at residue i.
   */
  mpv = neon_rightshift_ps(MMO(dpp,Q-1), infv);
  ipv = neon_rightshift_ps(IMO(dpp,Q-1), infv);
  dpv = neon_rightshift_ps(DMO(dpp,Q-1), infv);
  xEv = infv;
  for (q = 0; q < Q; q++)
    {
      sv = vmaxq_f32(vaddq_f32(mpv, tMM), vaddq_f32(ipv, tIM));
      sv = vmaxq_f32(sv, vaddq_f32(dpv, tDM));
      sv = vmaxq_f32(sv, xBv);
      sv = vaddq_f32(sv, mev[q]);

      mpv = MMO(dpp,q);
      ipv = IMO(dpp,q);
      dpv = DMO(dpp,q);

      MMO(dpc,q) = sv;
      DMO(dpc,q) = vmaxq_f32(vaddq_f32(mpv, tMD), vaddq_f32(dpv, tDD));

      /* E: a segment ends at a match, anywhere if local (M_M->E scores 0); D_M->E too */
      if      (k == M)     xEv = vmaxq_f32(xEv, vmaxq_f32(sv, DMO(dpc,q)));
      else if (otp->islocal) xEv = vmaxq_f32(xEv, sv);
    }

  /* I cells: I(k,i) comes from M or I of this row at residue i-1. The
   * first pass takes I of the residue before each stripe's first lane as
   * -infinity; each further pass carries I(k,i-1) into the next lane,
   * until no cell changes.
   */
  if (k < M)
    {
      tMI = vdupq_n_f32(p7OT_TSC(otp, k, p7P_MI));
      tII = vdupq_n_f32(p7OT_TSC(otp, k, p7P_II));

      mpv = neon_rightshift_ps(MMO(dpc,Q-1), infv);
      ipv = infv;
      for (q = 0; q < Q; q++)
        {
          sv     = vmaxq_f32(vaddq_f32(mpv, tMI), vaddq_f32(ipv, tII));
          sv     = vaddq_f32(sv, iev[q]);
          mpv    = MMO(dpc,q);
          IMO(dpc,q) = ipv = sv;
        }

      for (pass = 1; pass < 4; pass++)
        {
          ipv = neon_rightshift_ps(IMO(dpc,Q-1), infv);
          for (q = 0; q < Q; q++)
            {
              sv = vaddq_f32(vaddq_f32(ipv, tII), iev[q]);
              if (! neon_any_gt_ps(sv, IMO(dpc,q))) break;
              IMO(dpc,q) = ipv = vmaxq_f32(sv, IMO(dpc,q));
            }
          if (q < Q) break;
        }
    }
  else
    for (q = 0; q < Q; q++) IMO(dpc,q) = infv;

  /* The special states. E must be done; B follows N and H. */
  XMXo(k,p7X_E) = neon_hmax_ps(xEv);

  sc            = XMXo(k-1,p7X_J) + otp->xsc[p7P_H][p7P_LOOP];                    /* H->H */
  XMXo(k,p7X_J) = ESL_MAX(sc, XMXo(k,p7X_E) + otp->xsc[p7P_E][p7P_LOOP]);        /* E->H is E's "loop" */

  sc            = XMXo(k-1,p7X_C) + otp->xsc[p7P_C][p7P_LOOP];
  XMXo(k,p7X_C) = ESL_MAX(sc, XMXo(k,p7X_E) + otp->xsc[p7P_E][p7P_MOVE]);

  XMXo(k,p7X_N) = XMXo(k-1,p7X_N) + otp->xsc[p7P_N][p7P_LOOP];

  sc            = XMXo(k,p7X_N) + otp->xsc[p7P_N][p7P_MOVE];                      /* N->B is N's move */
  XMXo(k,p7X_B) = ESL_MAX(sc, XMXo(k,p7X_J) + otp->xsc[p7P_H][p7P_MOVE]);        /* H->B is H's move */

  XMXo(k,p7X_SCALE) = 0.;
}

/* tp_residue_mem(): allocate room for the striped residue codes
 * <ret_xs> and the match and insert emission scores <ret_mev>,
 * <ret_iev> of a target of <Q> stripes, 16-byte aligned in <ret_mem>,
 * which the caller frees.
 */
static int
tp_residue_mem(int Q, void **ret_mem, ESL_DSQ **ret_xs, float32x4_t **ret_mev, float32x4_t **ret_iev)
{
  void *mem = NULL;
  int   status;

  ESL_ALLOC(mem, sizeof(float32x4_t) * 2 * Q + sizeof(ESL_DSQ) * 4 * Q + 15);
  *ret_mev = (float32x4_t *) (((uintptr_t) mem + 15) & ~((uintptr_t) 15));
  *ret_iev = *ret_mev + Q;
  *ret_xs  = (ESL_DSQ *) (*ret_iev + Q);
  *ret_mem = mem;
  return eslOK;

 ERROR:
  *ret_mem = NULL;
  return status;
}


/*****************************************************************
 * 2. p7_Viterbi_TransposedChk()
 *****************************************************************/

/* Function:  p7_Viterbi_TransposedChk()
 * Synopsis:  NEON checkpointed transposed Viterbi fill.
 *
 * Purpose:   The fill of p7_GViterbi_Transposed(), with the residues of
 *            each row striped over NEON vectors and the rows kept in the
 *            checkpointed matrix <cx>, so that
 *            p7_Viterbi_TransposedTraceChk() can compute any block
 *            of rows again. Cell for cell, the scores are those of
 *            p7_GViterbi_Transposed().
 *
 *            <cx> is a forward P7_CHKOMX with p7X_NSCELLS cells, used
 *            with its roles swapped: its rows are model positions and
 *            its striped columns are residues. It is grown with
 *            p7_chkomx_GrowTo(cx, L, otp->M, blockR), the target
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
p7_Viterbi_TransposedChk(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, float *opt_sc)
{
  void    *mem    = NULL;
  ESL_DSQ *xs     = NULL;
  float32x4_t  *mev    = NULL;
  float32x4_t  *iev    = NULL;
  int      M      = otp->M;
  int      Q      = p7O_NQF(L);
  int      blockR = cx->blockR;
  int      b;
  int      end;
  int      k;
  int      status;

  if (cx->nscells != p7X_NSCELLS)                                             ESL_EXCEPTION(eslEINVAL, "DP matrix must have p7X_NSCELLS cells per stripe position");
  if (cx->dir != p7_CHK_FORWARD || cx->saveR < 1)                             ESL_EXCEPTION(eslEINVAL, "DP matrix must run forward and save at least one row");
  if (cx->allocQ4 < Q || cx->allocP < M + 1 || cx->allocXR < M + 1)     ESL_EXCEPTION(eslEINVAL, "checkpointed matrix too small");
  if (cx->allocK < M / blockR)                                                ESL_EXCEPTION(eslEINVAL, "checkpointed matrix has too few checkpoints");

  if ((status = tp_residue_mem(Q, &mem, &xs, &mev, &iev)) != eslOK) goto ERROR;
  tp_stripe_residues(dsq, L, Q, xs);

  cx->M = L;   /* roles swapped: P7_CHKOMX's M is the striped width, its L the last row */
  cx->L = M;
  if ((status = p7_chkomx_StartBlock(cx, 0)) != eslOK) goto ERROR;
  tp_viterbi_init(otp, cx, Q);

  for (b = 0; b <= M; b += blockR)
    {
      if (b > 0 && (status = p7_chkomx_StartBlock(cx, b)) != eslOK) goto ERROR;
      end = ESL_MIN(M, b + blockR - 1);
      for (k = ESL_MAX(1, b); k <= end; k++)
        tp_viterbi_row(otp, xs, cx, mev, iev, k, Q);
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
 * 3. p7_Viterbi_TransposedTraceChk()
 *****************************************************************/

/* tp_load_block(): load the block of rows starting at <b> and compute
 * its rows again: from row 0 for the first block, otherwise from the
 * checkpointed row b-1.
 */
static int
tp_load_block(const P7_OTPROFILE *otp, const ESL_DSQ *xs, P7_CHKOMX *cx, float32x4_t *mev, float32x4_t *iev, int b, int Q)
{
  int end = ESL_MIN(otp->M, b + cx->blockR - 1);
  int k;
  int status;

  if ((status = p7_chkomx_LoadBlock(cx, b)) != eslOK) return status;

  if (b == 0) tp_viterbi_init(otp, cx, Q);
  for (k = ESL_MAX(1, b); k <= end; k++)
    tp_viterbi_row(otp, xs, cx, mev, iev, k, Q);
  return eslOK;
}

/* Function:  p7_Viterbi_TransposedTraceChk()
 * Synopsis:  Traceback of a checkpointed transposed Viterbi matrix.
 *
 * Purpose:   Traceback of <cx>, filled by p7_Viterbi_TransposedChk()
 *            for <dsq> and <otp>, giving the trace that p7_GTrace_Transposed()
 *            gives for the full matrix: S N..N B (segment) E H..H B
 *            (segment) E ... C..C T, with H stored as p7T_J. The trace
 *            runs from the last block of rows back to the first,
 *            computing each block it enters again from its checkpoint.
 *
 * Args:      dsq    - digital sequence aligned to, 1..L
 *            L      - length of <dsq>
 *            otp    - transposed SIMD profile used by the fill
 *            cx     - checkpointed matrix filled by p7_Viterbi_TransposedChk()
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
p7_Viterbi_TransposedTraceChk(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, P7_TRACE *tr)
{
  void    *mem    = NULL;
  ESL_DSQ *xs     = NULL;
  float32x4_t  *mev    = NULL;
  float32x4_t  *iev    = NULL;
  float   *xmx    = cx->xmx;
  float    r_tol  = 1e-5;    /* relative tolerance for floating point "equality" test */
  float    a_tol  = 1e-4;    /* absolute tolerance for floating point "equality" test */
  int      M      = otp->M;
  int      Q      = p7O_NQF(L);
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

  if ((status = tp_residue_mem(Q, &mem, &xs, &mev, &iev)) != eslOK) goto ERROR;
  tp_stripe_residues(dsq, L, Q, xs);

  if ((status = p7_trace_Append(tr, p7T_T, 0, 0)) != eslOK) goto ERROR;
  if ((status = p7_trace_Append(tr, p7T_C, 0, 0)) != eslOK) goto ERROR;
  sprv = p7T_C;

  while (sprv != p7T_S) {

    /* E, M, D and I read row k, and M and D row k-1 too. Row k-1 is in
     * row k's block, or is the row saved before it. */
    if (sprv == p7T_E || sprv == p7T_M || sprv == p7T_D || sprv == p7T_I)
      {
        b = (k / blockR) * blockR;
        if (b != cx->b && (status = tp_load_block(otp, xs, cx, mev, iev, b, Q)) != eslOK) goto ERROR;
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

      if      (esl_FCompare(MMXTo(k,i), XMXo(k-1,p7X_B) + p7OT_TSC(otp, k-1, p7P_BM) + p7OT_MSC_NEON(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_B;
      else if (esl_FCompare(MMXTo(k,i), MMXTo(k-1,i-1)  + p7OT_TSC(otp, k-1, p7P_MM) + p7OT_MSC_NEON(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_M;
      else if (esl_FCompare(MMXTo(k,i), IMXTo(k-1,i-1)  + p7OT_TSC(otp, k-1, p7P_IM) + p7OT_MSC_NEON(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_I;
      else if (esl_FCompare(MMXTo(k,i), DMXTo(k-1,i-1)  + p7OT_TSC(otp, k-1, p7P_DM) + p7OT_MSC_NEON(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_D;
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

      if      (esl_FCompare(IMXTo(k,i), MMXTo(k,i-1) + p7OT_TSC(otp, k, p7P_MI) + p7OT_ISC_NEON(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_M;
      else if (esl_FCompare(IMXTo(k,i), IMXTo(k,i-1) + p7OT_TSC(otp, k, p7P_II) + p7OT_ISC_NEON(otp, k, dsq[i]), r_tol, a_tol) == eslOK) scur = p7T_I;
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


/*****************************************************************
 * 4. Unit tests.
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

/* utest_chk()
 *
 * For a model of <M> positions configured in <mode>, with hops if
 * <hop>, and <nseq> targets from utest_sample_target():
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
utest_chk(ESL_GETOPTS *go, ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg, int M, int L, int mode, int hop, int need_hop, int nseq)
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
  if ((otp = p7_otprofile_Create(M, abc))                      == NULL)  esl_fatal("%s: NEON transposed profile creation failed", msg);
  if (p7_otprofile_Convert(gm, otp)                            != eslOK) esl_fatal("%s: NEON transposed profile conversion failed", msg);
  if (! hop) {
    p7_tprofile_ReconfigNoHop(tp);
    p7_otprofile_ReconfigNoHop(otp);
  }

  /* p7_trace_Score() takes special transitions from the profile, so gm gets the transposed ones */
  esl_vec_FCopy(otp->xsc[0], p7P_NXSTATES * p7P_NXTRANS, gm->xsc[0]);

  if ((gxt = p7_gmx_Create(L, M, M, p7G_NSCELLS))                     == NULL) esl_fatal("%s: matrix creation failed", msg);
  cx1 = p7_chkomx_Create(1, 1, 1, 1, p7X_NSCELLS, p7_CHK_FORWARD);
  cx  = p7_chkomx_Create(1, 1, 1, 1, p7X_NSCELLS, p7_CHK_FORWARD);

  for (idx = 0; idx < nseq; idx++)
    {
      utest_sample_target(r, abc, bg, hmm, gm_emit, idx % 3, L, sq);

      /* One block against the generic version, up to rounding */
      if (p7_gmx_GrowTo(gxt, sq->n, M, M)                             != eslOK) esl_fatal("%s: matrix allocation failed", msg);
      if (p7_GViterbi_Transposed(sq->dsq, sq->n, tp, gxt, &sc_g)      != eslOK) esl_fatal("%s: generic fill failed", msg);
      if (p7_chkomx_GrowTo(cx1, sq->n, M, M + 1)                != eslOK) esl_fatal("%s: checkpointed matrix allocation failed", msg);
      if (p7_Viterbi_TransposedChk(sq->dsq, sq->n, otp, cx1, &sc_1)        != eslOK) esl_fatal("%s: one-block fill failed", msg);

      if (esl_opt_GetBoolean(go, "--vv"))
        printf("utest_chk: M %4d  L %4d  generic %10.4f  NEON %10.4f\n", M, (int) sq->n, sc_g, sc_1);
      if (esl_FCompare(sc_g, sc_1, r_tol, a_tol) != eslOK) esl_fatal("%s: score %f != generic %f (M %d, L %d)", msg, sc_1, sc_g, M, (int) sq->n);
      for (k = 0; k <= M; k++)
        for (s = 0; s < p7G_NXCELLS; s++)
          if (esl_FCompare(gxt->xmx[k * p7G_NXCELLS + s], cx1->xmx[k * p7X_NXCELLS + s], r_tol, a_tol) != eslOK)
            esl_fatal("%s: special state %d at k=%d differs from generic", msg, s, k);

      if (sc_1 != -eslINFINITY)
        {
          if (p7_GTrace_Transposed(sq->dsq, sq->n, tp, gxt, tr_g)              != eslOK) esl_fatal("%s: generic trace failed", msg);
          if (p7_Viterbi_TransposedTraceChk(sq->dsq, sq->n, otp, cx1, tr_1)             != eslOK) esl_fatal("%s: one-block trace failed", msg);
          if (p7_trace_Score(tr_g, sq->dsq, gm, &tsc) != eslOK || esl_FCompare(sc_g, tsc, tr_tol, a_tol) != eslOK)
            esl_fatal("%s: generic trace scores %f, not %f", msg, tsc, sc_g);
          if (p7_trace_Score(tr_1, sq->dsq, gm, &tsc) != eslOK || esl_FCompare(sc_1, tsc, tr_tol, a_tol) != eslOK)
            esl_fatal("%s: NEON trace scores %f, not %f", msg, tsc, sc_1);
        }

      /* Blocks against one block, exactly */
      for (bi = 0; bi < nblocks; bi++)
        {
          blockR = blocks[bi];
          if (p7_chkomx_GrowTo(cx, sq->n, M, blockR)                 != eslOK) esl_fatal("%s: checkpointed matrix allocation failed", msg);
          if (p7_Viterbi_TransposedChk(sq->dsq, sq->n, otp, cx, &sc_c)          != eslOK) esl_fatal("%s: checkpointed fill failed", msg);

          if (sc_c != sc_1) esl_fatal("%s: score %f != one-block %f (M %d, L %d, block %d)", msg, sc_c, sc_1, M, (int) sq->n, blockR);
          for (k = 0; k <= M; k++)
            for (s = 0; s < p7X_NXCELLS; s++)
              if (cx->xmx[k * p7X_NXCELLS + s] != cx1->xmx[k * p7X_NXCELLS + s])
                esl_fatal("%s: special state %d differs at k=%d (block %d)", msg, s, k, blockR);

          b   = cx->b;
          end = ESL_MIN(M, b + blockR - 1);
          for (k = b; k <= end; k++)
            for (i = 1; i <= sq->n; i++)
              if (p7_chkomx_FGetMDI(cx, p7X_M, k, i) != p7_chkomx_FGetMDI(cx1, p7X_M, k, i) ||
                  p7_chkomx_FGetMDI(cx, p7X_D, k, i) != p7_chkomx_FGetMDI(cx1, p7X_D, k, i) ||
                  p7_chkomx_FGetMDI(cx, p7X_I, k, i) != p7_chkomx_FGetMDI(cx1, p7X_I, k, i))
                esl_fatal("%s: cell k=%d,i=%d differs (block %d)", msg, k, i, blockR);

          if (sc_1 == -eslINFINITY) continue;

          if (p7_Viterbi_TransposedTraceChk(sq->dsq, sq->n, otp, cx, tr_c) != eslOK)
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
    printf("utest_chk: M %d, mode %d, hop %d: %d of %d traces with more than one segment\n", M, mode, hop, nhop, nseq);
  if (need_hop && nhop == 0) esl_fatal("%s: no trace with more than one segment (M %d)", msg, M);
  if (! hop && nhop > 0)     esl_fatal("%s: trace with more than one segment without hops", msg);

  p7_chkomx_Destroy(cx);
  p7_chkomx_Destroy(cx1);
  p7_otprofile_Destroy(otp);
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

#endif /*p7VITERBI_TP_CHK_TESTDRIVE*/
/*----------------- end, unit tests -----------------------------*/


/*****************************************************************
 * 5. Test driver.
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

  /*                                M    L  mode          hops   need a hop */
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_LOCAL,     TRUE,  TRUE,  N);
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_LOCAL,     TRUE,  FALSE, N);
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_UNILOCAL,  FALSE, FALSE, N);
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_GLOCAL,    TRUE,  FALSE, N);
  utest_chk(go, r, abcAA,  bgAA,  100, 200, p7_UNIGLOCAL, FALSE, FALSE, N);
  utest_chk(go, r, abcAA,  bgAA,    1,   1, p7_LOCAL,     TRUE,  FALSE, N);
  utest_chk(go, r, abcAA,  bgAA,    3,   9, p7_LOCAL,     TRUE,  FALSE, N);
  utest_chk(go, r, abcAA,  bgAA,  300,  17, p7_LOCAL,     TRUE,  FALSE, N);
  utest_chk(go, r, abcDNA, bgDNA,  50, 120, p7_LOCAL,     TRUE,  FALSE, N);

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
 * 6. Benchmark driver.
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
  matrix, then p7_Viterbi_TransposedChk() with all rows in one block
  and with blocks of <-b> rows (default the square root of M). Speeds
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
  P7_OTPROFILE   *otp    = NULL;
  P7_CHKOMX      *cx     = NULL;
  P7_TRACE       *tr     = p7_trace_Create();
  ESL_DSQ       **dsq    = NULL;
  int             M      = esl_opt_GetInteger(go, "-M");
  int             L      = esl_opt_GetInteger(go, "-L");
  int             N      = esl_opt_GetInteger(go, "-N");
  int             blockR = esl_opt_GetInteger(go, "-b");
  char            label[64];
  int             blocks[2];
  float           sc;
  int             idx;
  int             bi;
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

  blocks[0] = M + 1;
  blocks[1] = blockR;
  if ((otp = p7_otprofile_Create(M, abc))                                == NULL)  p7_Fail("NEON transposed profile creation failed");
  if (p7_otprofile_Convert(gm, otp)                                      != eslOK) p7_Fail("NEON transposed profile conversion failed");
  if ((cx  = p7_chkomx_Create(L, M, M + 1, 1, p7X_NSCELLS, p7_CHK_FORWARD)) == NULL)  p7_Fail("checkpointed matrix creation failed");

  for (bi = 0; bi < 2; bi++)
    {
      if (p7_chkomx_GrowTo(cx, L, M, blocks[bi]) != eslOK) p7_Fail("checkpointed matrix allocation failed");

      esl_stopwatch_Start(w);
      for (idx = 0; idx < N; idx++) p7_Viterbi_TransposedChk(dsq[idx], L, otp, cx, &sc);
      esl_stopwatch_Stop(w);
      snprintf(label, sizeof(label), "NEON fill, block %d", blocks[bi]);
      bench_report(label, w, M, L, N);

      esl_stopwatch_Start(w);
      for (idx = 0; idx < N; idx++)
        {
          p7_Viterbi_TransposedChk(dsq[idx], L, otp, cx, &sc);
          p7_Viterbi_TransposedTraceChk(dsq[idx], L, otp, cx, tr);
          p7_trace_Reuse(tr);
        }
      esl_stopwatch_Stop(w);
      snprintf(label, sizeof(label), "NEON fill+trace, block %d", blocks[bi]);
      bench_report(label, w, M, L, N);
    }

  for (idx = 0; idx < N; idx++) free(dsq[idx]);
  free(dsq);
  p7_chkomx_Destroy(cx);
  p7_otprofile_Destroy(otp);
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
