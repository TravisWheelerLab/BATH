/* Optimal accuracy alignment; AVX2 implementations for impl_avx dispatch.
 * These are the _avx-suffixed versions called by the runtime dispatchers
 * in optacc.c.
 *
 * The OA sweep over a checkpointed Backward is in optacc_sweep_avx.c.
 */

#include "p7_config.h"

#ifdef eslENABLE_AVX

#include <float.h>
#include <string.h>

#include <immintrin.h>

#include "easel.h"
#include "esl_avx.h"
#include "esl_vectorops.h"

#include "bath.h"
#include "impl_avx.h"


/* avx_rightshift_ps()
 * Right-shift a 256-bit float vector by one position and insert infv at position 0.
 * Mirrors esl_sse_rightshift_ps() for AVX2.
 */
static inline __m256
avx_rightshift_ps(__m256 v, __m256 infv)
{
  return _mm256_blend_ps(esl_avx_rightshiftz_float(v), infv, 0x01);
}

/* avx_hmax_ps()
 * Compute horizontal max of all 8 floats in a 256-bit register.
 * Stores result in *ret. No equivalent in esl_avx.h.
 */
static inline void
avx_hmax_ps(__m256 v, float *ret)
{
  __m128 hi   = _mm256_extractf128_ps(v, 1);
  __m128 lo   = _mm256_castps256_ps128(v);
  __m128 max4 = _mm_max_ps(lo, hi);
  max4 = _mm_max_ps(max4, _mm_shuffle_ps(max4, max4, _MM_SHUFFLE(2,3,0,1)));
  max4 = _mm_max_ps(max4, _mm_shuffle_ps(max4, max4, _MM_SHUFFLE(1,0,3,2)));
  _mm_store_ss(ret, max4);
}


/*****************************************************************
 * 1. Standard optimal accuracy DP fill and traceback
 *****************************************************************/

/* Function:  p7_OptimalAccuracyRow_avx()
 * Synopsis:  One row of the optimal accuracy DP fill.
 *
 * Purpose:   OA row <i> into <dpc> and row i of the OA special states <xmx>, from
 *            OA row i-1 in <dpp> and the posterior row <ppp> with its special
 *            states <ppx> (E, N, J, B, C of row i). Row 0 is the initialization
 *            (<ppp>, <ppx>, <dpp> unused). <dpc> may be <ppp>: each posterior
 *            vector is read before the OA vector at its place is written. Same
 *            calculation as each row of p7_OptimalAccuracy_avx(), which calls
 *            it; also called by p7_OptimalAccuracySweep_avx().
 */
void
p7_OptimalAccuracyRow_avx(const P7_OPROFILE *om, const __m256 *ppp, const float *ppx, float *xmx, __m256 *dpc, const __m256 *dpp, int i)
{
  register __m256 mpv, dpv, ipv;
  register __m256 sv;
  register __m256 xEv;
  register __m256 xBv;
  register __m256 dcv;
  __m256 *tp;
  __m256 zerov = _mm256_setzero_ps();
  __m256 infv  = _mm256_set1_ps(-eslINFINITY);
  int M = om->M;
  int Q = p7O_NQF_AVX(M);
  const __m256 *tdd = om->tfv_avx + 7*Q;   /* D->D transitions */
  int q;
  int j;
  float t1, t2;

  if (i == 0)
    {
      for (q = 0; q < Q; q++) MMO(dpc, q) = IMO(dpc,q) = DMO(dpc,q) = infv;
      XMXo(0, p7X_E)    = -eslINFINITY;
      XMXo(0, p7X_N)    = 0.;
      XMXo(0, p7X_J)    = -eslINFINITY;
      XMXo(0, p7X_B)    = 0.;
      XMXo(0, p7X_C)    = -eslINFINITY;
      return;
    }

  tp  = om->tfv_avx;
  dcv = infv;
  xEv = infv;
  xBv = _mm256_set1_ps(XMXo(i-1, p7X_B));

  mpv = avx_rightshift_ps(MMO(dpp,Q-1), infv);
  dpv = avx_rightshift_ps(DMO(dpp,Q-1), infv);
  ipv = avx_rightshift_ps(IMO(dpp,Q-1), infv);
  for (q = 0; q < Q; q++)
    {
      sv  =                _mm256_and_ps(_mm256_cmp_ps(*tp, zerov, _CMP_GT_OQ), xBv);  tp++;
      sv  = _mm256_max_ps(sv, _mm256_and_ps(_mm256_cmp_ps(*tp, zerov, _CMP_GT_OQ), mpv)); tp++;
      sv  = _mm256_max_ps(sv, _mm256_and_ps(_mm256_cmp_ps(*tp, zerov, _CMP_GT_OQ), ipv)); tp++;
      sv  = _mm256_max_ps(sv, _mm256_and_ps(_mm256_cmp_ps(*tp, zerov, _CMP_GT_OQ), dpv)); tp++;
      sv  = _mm256_add_ps(sv, *ppp);                                                       ppp += 2;
      xEv = _mm256_max_ps(xEv, sv);

      mpv = MMO(dpp,q);
      dpv = DMO(dpp,q);
      ipv = IMO(dpp,q);

      MMO(dpc,q) = sv;
      DMO(dpc,q) = dcv;

      dcv = _mm256_max_ps(_mm256_and_ps(_mm256_cmp_ps(*tp,     zerov, _CMP_GT_OQ), sv),
                          _mm256_and_ps(_mm256_cmp_ps(tdd[q],  zerov, _CMP_GT_OQ), dcv)); tp++;

      sv         =                _mm256_and_ps(_mm256_cmp_ps(*tp, zerov, _CMP_GT_OQ), mpv);   tp++;
      sv         = _mm256_max_ps(sv, _mm256_and_ps(_mm256_cmp_ps(*tp, zerov, _CMP_GT_OQ), ipv));  tp++;
      IMO(dpc,q) = _mm256_add_ps(sv, *ppp);                                                       ppp++;
    }

  /* D->D into the next lane: 7 passes, one per boundary between the 8 lanes */
  for (j = 1; j < 8; j++)
    {
      dcv = avx_rightshift_ps(dcv, infv);
      tp  = om->tfv_avx + 7*Q;
      for (q = 0; q < Q; q++)
        {
          DMO(dpc, q) = _mm256_max_ps(dcv, DMO(dpc, q));
          dcv         = _mm256_and_ps(_mm256_cmp_ps(*tp, zerov, _CMP_GT_OQ), dcv);   tp++;
        }
    }

  for (q = 0; q < Q; q++) xEv = _mm256_max_ps(xEv, DMO(dpc,q));

  avx_hmax_ps(xEv, &(XMXo(i,p7X_E)));

  t1 = ( (om->xf[p7O_J][p7O_LOOP] == 0.0) ? 0.0 : xmx[(i-1)*p7X_NXCELLS+p7X_J] + ppx[p7X_J]);
  t2 = ( (om->xf[p7O_E][p7O_LOOP] == 0.0) ? 0.0 : xmx[   i *p7X_NXCELLS+p7X_E]);
  xmx[i*p7X_NXCELLS+p7X_J] = ESL_MAX(t1, t2);

  t1 = ( (om->xf[p7O_C][p7O_LOOP] == 0.0) ? 0.0 : xmx[(i-1)*p7X_NXCELLS+p7X_C] + ppx[p7X_C]);
  t2 = ( (om->xf[p7O_E][p7O_MOVE] == 0.0) ? 0.0 : xmx[   i *p7X_NXCELLS+p7X_E]);
  xmx[i*p7X_NXCELLS+p7X_C] = ESL_MAX(t1, t2);

  xmx[i*p7X_NXCELLS+p7X_N] = ((om->xf[p7O_N][p7O_LOOP] == 0.0) ? 0.0 : xmx[(i-1)*p7X_NXCELLS+p7X_N] + ppx[p7X_N]);

  t1 = ( (om->xf[p7O_N][p7O_MOVE] == 0.0) ? 0.0 : xmx[i*p7X_NXCELLS+p7X_N]);
  t2 = ( (om->xf[p7O_J][p7O_MOVE] == 0.0) ? 0.0 : xmx[i*p7X_NXCELLS+p7X_J]);
  xmx[i*p7X_NXCELLS+p7X_B] = ESL_MAX(t1, t2);
}


/* Function:  p7_OptimalAccuracy_avx()
 *
 * Purpose:   AVX2 implementation of optimal accuracy DP fill.
 *            See p7_OptimalAccuracy() documentation for details.
 *
 * Returns:   <eslOK> on success.
 */
int
p7_OptimalAccuracy_avx(const P7_OPROFILE *om, const P7_OMX *pp, P7_OMX *ox, float *ret_e)
{
  int i;

  ox->M = om->M;
  ox->L = pp->L;
  p7_OptimalAccuracyRow_avx(om, NULL, NULL, ox->xmx, ox->dpf_avx[0], NULL, 0);
  for (i = 1; i <= pp->L; i++)
    p7_OptimalAccuracyRow_avx(om, pp->dpf_avx[i], pp->xmx + i*p7X_NXCELLS, ox->xmx, ox->dpf_avx[i], ox->dpf_avx[i-1], i);

  *ret_e = ox->xmx[pp->L*p7X_NXCELLS+p7X_C];
  return eslOK;
}


/* OA traceback helpers (standard, non-FS) */

static inline float oa_get_postprob(const P7_OPROFILE *om, const P7_OMX *ox, int scur, int sprv, int k, int i);
static inline int oa_select_m(const P7_OPROFILE *om,                   const P7_OMX *ox, int i, int k);
static inline int oa_select_d(const P7_OPROFILE *om,                   const P7_OMX *ox, int i, int k);
static inline int oa_select_i(const P7_OPROFILE *om,                   const P7_OMX *ox, int i, int k);
static inline int oa_select_n(int i);
static inline int oa_select_c(const P7_OPROFILE *om,                   const P7_OMX *ox, int i);
static inline int oa_select_j(const P7_OPROFILE *om,                   const P7_OMX *ox, int i);
static inline int oa_select_e(const P7_OPROFILE *om,                   const P7_OMX *ox, int i, int *ret_k);
static inline int oa_select_b(const P7_OPROFILE *om,                   const P7_OMX *ox, int i);

/* oa_get_postprob()
 * Posterior probability of state <scur> at (<i>,<k>), recovered from
 * the OA matrix <ox>. The fill set an M or I cell to its best
 * predecessor score plus the cell's posterior, with each predecessor
 * term set to 0 when its transition is not allowed and the M, I, D
 * cells of column 0 taken as -inf; the posterior is the cell's score
 * minus that same predecessor score. The N, C and J loops add the
 * posterior to the previous row's score.
 */
static inline float
oa_get_postprob(const P7_OPROFILE *om, const P7_OMX *ox, int scur, int sprv, int k, int i)
{
  int     Q     = p7O_NQF_AVX(ox->M);
  int     q     = (k-1) % Q;            /* (q,r) is the position of cell (i,k)    */
  int     r     = (k-1) / Q;
  int     qp    = (k-2) % Q;            /* (qp,rp) is the position of cell (i,k-1) */
  int     rp    = (k-2) / Q;
  __m256  *tp    = om->tfv_avx + 7*q;
  union { __m256 v; float p[8]; } u, tv;
  float   mv, iv, dv, prv;

  switch (scur) {
  case p7T_M:
    if (k > 1) {
      u.v = ox->dpf_avx[i-1][qp*3 + p7X_M];  mv = u.p[rp];
      u.v = ox->dpf_avx[i-1][qp*3 + p7X_I];  iv = u.p[rp];
      u.v = ox->dpf_avx[i-1][qp*3 + p7X_D];  dv = u.p[rp];
    } else {
      mv = iv = dv = -eslINFINITY;
    }
    tv.v = tp[p7O_BM];  prv =              ((tv.p[r] > 0.0) ? ox->xmx[(i-1)*p7X_NXCELLS+p7X_B] : 0.0);
    tv.v = tp[p7O_MM];  prv = ESL_MAX(prv, ((tv.p[r] > 0.0) ? mv : 0.0));
    tv.v = tp[p7O_IM];  prv = ESL_MAX(prv, ((tv.p[r] > 0.0) ? iv : 0.0));
    tv.v = tp[p7O_DM];  prv = ESL_MAX(prv, ((tv.p[r] > 0.0) ? dv : 0.0));
    u.v  = ox->dpf_avx[i][q*3 + p7X_M];
    return u.p[r] - prv;
  case p7T_I:
    u.v = ox->dpf_avx[i-1][q*3 + p7X_M];  tv.v = tp[p7O_MI];  prv =              ((tv.p[r] > 0.0) ? u.p[r] : 0.0);
    u.v = ox->dpf_avx[i-1][q*3 + p7X_I];  tv.v = tp[p7O_II];  prv = ESL_MAX(prv, ((tv.p[r] > 0.0) ? u.p[r] : 0.0));
    u.v = ox->dpf_avx[i][q*3 + p7X_I];
    return u.p[r] - prv;
  case p7T_N: if (sprv == scur) return ox->xmx[i*p7X_NXCELLS+p7X_N] - ox->xmx[(i-1)*p7X_NXCELLS+p7X_N];
  case p7T_C: if (sprv == scur) return ox->xmx[i*p7X_NXCELLS+p7X_C] - ox->xmx[(i-1)*p7X_NXCELLS+p7X_C];
  case p7T_J: if (sprv == scur) return ox->xmx[i*p7X_NXCELLS+p7X_J] - ox->xmx[(i-1)*p7X_NXCELLS+p7X_J];
  default:    return 0.0;
  }
}

static inline int
oa_select_m(const P7_OPROFILE *om, const P7_OMX *ox, int i, int k)
{
  int     Q     = p7O_NQF_AVX(ox->M);
  int     q     = (k-1) % Q;
  int     r     = (k-1) / Q;
  __m256 *tp    = om->tfv_avx + 7*q;
  __m256  xBv   = _mm256_set1_ps(ox->xmx[(i-1)*p7X_NXCELLS+p7X_B]);
  __m256  mpv, dpv, ipv;
  union { __m256 v; float p[8]; } u, tv;
  float   path[4];
  int     state[4] = { p7T_M, p7T_I, p7T_D, p7T_B };

  if (q > 0) {
    mpv = ox->dpf_avx[i-1][(q-1)*3 + p7X_M];
    dpv = ox->dpf_avx[i-1][(q-1)*3 + p7X_D];
    ipv = ox->dpf_avx[i-1][(q-1)*3 + p7X_I];
  } else {
    mpv = esl_avx_rightshiftz_float(ox->dpf_avx[i-1][(Q-1)*3 + p7X_M]);
    dpv = esl_avx_rightshiftz_float(ox->dpf_avx[i-1][(Q-1)*3 + p7X_D]);
    ipv = esl_avx_rightshiftz_float(ox->dpf_avx[i-1][(Q-1)*3 + p7X_I]);
  }

  u.v = xBv;  tv.v = *tp;  path[3] = ((tv.p[r] == 0.0) ?  -eslINFINITY : u.p[r]);  tp++;
  u.v = mpv;  tv.v = *tp;  path[0] = ((tv.p[r] == 0.0) ?  -eslINFINITY : u.p[r]);  tp++;
  u.v = ipv;  tv.v = *tp;  path[1] = ((tv.p[r] == 0.0) ?  -eslINFINITY : u.p[r]);  tp++;
  u.v = dpv;  tv.v = *tp;  path[2] = ((tv.p[r] == 0.0) ?  -eslINFINITY : u.p[r]);
  return state[esl_vec_FArgMax(path, 4)];
}

static inline int
oa_select_d(const P7_OPROFILE *om, const P7_OMX *ox, int i, int k)
{
  int     Q     = p7O_NQF_AVX(ox->M);
  int     q     = (k-1) % Q;
  int     r     = (k-1) / Q;
  union { __m256 v; float p[8]; } mpv, dpv, tmdv, tddv;
  float   path[2];

  if (q > 0) {
    mpv.v  = ox->dpf_avx[i][(q-1)*3 + p7X_M];
    dpv.v  = ox->dpf_avx[i][(q-1)*3 + p7X_D];
    tmdv.v = om->tfv_avx[7*(q-1) + p7O_MD];
    tddv.v = om->tfv_avx[7*Q + (q-1)];
  } else {
    mpv.v  = esl_avx_rightshiftz_float(ox->dpf_avx[i][(Q-1)*3 + p7X_M]);
    dpv.v  = esl_avx_rightshiftz_float(ox->dpf_avx[i][(Q-1)*3 + p7X_D]);
    tmdv.v = esl_avx_rightshiftz_float(om->tfv_avx[7*(Q-1) + p7O_MD]);
    tddv.v = esl_avx_rightshiftz_float(om->tfv_avx[8*Q-1]);
  }

  path[0] = ((tmdv.p[r] == 0.0) ? -eslINFINITY : mpv.p[r]);
  path[1] = ((tddv.p[r] == 0.0) ? -eslINFINITY : dpv.p[r]);
  return  ((path[0] >= path[1]) ? p7T_M : p7T_D);
}

static inline int
oa_select_i(const P7_OPROFILE *om, const P7_OMX *ox, int i, int k)
{
  int     Q    = p7O_NQF_AVX(ox->M);
  int     q    = (k-1) % Q;
  int     r    = (k-1) / Q;
  __m256 *tp   = om->tfv_avx + 7*q + p7O_MI;
  union { __m256 v; float p[8]; } tv, mpv, ipv;
  float   path[2];

  mpv.v = ox->dpf_avx[i-1][q*3 + p7X_M]; tv.v = *tp;  path[0] = ((tv.p[r] == 0.0) ? -eslINFINITY : mpv.p[r]);  tp++;
  ipv.v = ox->dpf_avx[i-1][q*3 + p7X_I]; tv.v = *tp;  path[1] = ((tv.p[r] == 0.0) ? -eslINFINITY : ipv.p[r]);
  return  ((path[0] >= path[1]) ? p7T_M : p7T_I);
}

static inline int
oa_select_n(int i)
{
  return ((i==0) ? p7T_S : p7T_N);
}

static inline int
oa_select_c(const P7_OPROFILE *om, const P7_OMX *ox, int i)
{
  /* The fill set C(i) to the larger of C(i-1) + pp_C(i) and E(i), each
   * term 0 when its transition is not allowed. The C->C loop is
   * taken when it is allowed and either E->C is not allowed (and
   * C(i-1) is reachable) or the loop term is larger, which is
   * C(i) > E(i); on a tie E wins, as in the fill.
   */
  if (om->xf[p7O_C][p7O_LOOP]  == 0.0) return p7T_E;
  if (om->xf[p7O_E][p7O_MOVE] == 0.0) return ((ox->xmx[(i-1)*p7X_NXCELLS+p7X_C] > -eslINFINITY) ? p7T_C : p7T_E);
  return ((ox->xmx[i*p7X_NXCELLS+p7X_C] > ox->xmx[i*p7X_NXCELLS+p7X_E]) ? p7T_C : p7T_E);
}

static inline int
oa_select_j(const P7_OPROFILE *om, const P7_OMX *ox, int i)
{
  /* The fill set J(i) to the larger of J(i-1) + pp_J(i) and E(i), each
   * term 0 when its transition is not allowed. The J->J loop is
   * taken when it is allowed and either E->J is not allowed (and
   * J(i-1) is reachable) or the loop term is larger, which is
   * J(i) > E(i); on a tie E wins, as in the fill.
   */
  if (om->xf[p7O_J][p7O_LOOP]  == 0.0) return p7T_E;
  if (om->xf[p7O_E][p7O_LOOP] == 0.0) return ((ox->xmx[(i-1)*p7X_NXCELLS+p7X_J] > -eslINFINITY) ? p7T_J : p7T_E);
  return ((ox->xmx[i*p7X_NXCELLS+p7X_J] > ox->xmx[i*p7X_NXCELLS+p7X_E]) ? p7T_J : p7T_E);
}

static inline int
oa_select_e(const P7_OPROFILE *om, const P7_OMX *ox, int i, int *ret_k)
{
  int     Q     = p7O_NQF_AVX(ox->M);
  __m256 *dp    = ox->dpf_avx[i];
  union { __m256 v; float p[8]; } u;
  float  max   = -eslINFINITY;
  int    smax  = p7T_M;
  int    kmax  = 1;
  int    q,r;

  for (q = 0; q < Q; q++)
    {
      u.v   = *dp; dp++;  for (r = 0; r < 8; r++) if (u.p[r] >= max) { max = u.p[r]; smax = p7T_M; kmax = r*Q + q + 1; }
      u.v   = *dp; dp+=2; for (r = 0; r < 8; r++) if (u.p[r] > max)  { max = u.p[r]; smax = p7T_D; kmax = r*Q + q + 1; }
    }
  *ret_k = kmax;
  return smax;
}

static inline int
oa_select_b(const P7_OPROFILE *om, const P7_OMX *ox, int i)
{
  float path[2];
  path[0] = ( (om->xf[p7O_N][p7O_MOVE] == 0.0) ? -eslINFINITY : ox->xmx[i*p7X_NXCELLS+p7X_N]);
  path[1] = ( (om->xf[p7O_J][p7O_MOVE] == 0.0) ? -eslINFINITY : ox->xmx[i*p7X_NXCELLS+p7X_J]);
  return  ((path[0] > path[1]) ? p7T_N : p7T_J);
}


/* Function:  p7_OATrace_avx()
 *
 * Purpose:   AVX2 implementation of optimal accuracy traceback.
 *            See p7_OATrace() documentation for details.
 *            Reads only the OA matrix <ox>; posterior probabilities are
 *            recovered from it by subtraction, so <ox> may have been
 *            written over the posterior decoding matrix.
 *
 * Returns:   <eslOK> on success.
 * Throws:    <eslEMEM> on allocation error.
 *            <eslEINVAL> if trace is not empty.
 */
int
p7_OATrace_avx(const P7_OPROFILE *om, const P7_OMX *ox, P7_TRACE *tr)
{
  int   i   = ox->L;
  int   k   = 0;
  int   s0, s1;
  float postprob;
  int   status;

  if (tr->N != 0) ESL_EXCEPTION(eslEINVAL, "trace not empty; needs to be Reuse()'d?");

  if ((status = p7_trace_AppendWithPP(tr, p7T_T, k, i, 0.0)) != eslOK) return status;
  if ((status = p7_trace_AppendWithPP(tr, p7T_C, k, i, 0.0)) != eslOK) return status;

  s0 = tr->st[tr->N-1];
  while (s0 != p7T_S)
    {
      switch (s0) {
      case p7T_M: s1 = oa_select_m(om,     ox, i, k);  k--; i--; break;
      case p7T_D: s1 = oa_select_d(om,     ox, i, k);  k--;      break;
      case p7T_I: s1 = oa_select_i(om,     ox, i, k);       i--; break;
      case p7T_N: s1 = oa_select_n(i);                           break;
      case p7T_C: s1 = oa_select_c(om,     ox, i);               break;
      case p7T_J: s1 = oa_select_j(om,     ox, i);               break;
      case p7T_E: s1 = oa_select_e(om,     ox, i, &k);           break;
      case p7T_B: s1 = oa_select_b(om,     ox, i);               break;
      default: ESL_EXCEPTION(eslEINVAL, "bogus state in traceback");
      }
      if (s1 == -1) ESL_EXCEPTION(eslEINVAL, "OA traceback choice failed");

      postprob = oa_get_postprob(om, ox, s1, s0, k, i);
      if ((status = p7_trace_AppendWithPP(tr, s1, k, i, postprob)) != eslOK) return status;

      if ( (s1 == p7T_N || s1 == p7T_J || s1 == p7T_C) && s1 == s0) i--;
      s0 = s1;
    }
  tr->M = om->M;
  tr->L = ox->L;
  return p7_trace_Reverse(tr);
}

#endif /* eslENABLE_AVX */
