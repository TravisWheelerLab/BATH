/* AVX2 implementation of frameshift-aware Forward and Backward algorithms.
 * Ported from fwdback_fs_sse.c for the impl_avx runtime-dispatch model.
 * All public functions carry the _avx suffix; the non-suffixed dispatchers
 * live in fwdback_fs.c.
 */
#include "p7_config.h"

#ifdef eslENABLE_AVX

#include <stdio.h>
#include <math.h>

#include <immintrin.h>   /* AVX, AVX2 */

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_gencode.h"
#include "esl_avx.h"

#include "bath.h"
#include "impl_avx.h"

/* IVX intermediate matrix access: [slot 0..p7P_xCODONS-1][stripe 0..Q-1] */
#define IVX(slot, q) (ivx[(slot)][(q)])

/*****************************************************************
 * 1. Forward/Backward
 *****************************************************************/


/* frameshift3_codons_avx()
 * Emission row indices of the 2-, 3- and 4-nt codons ending at
 * nucleotide <i> of <dsq>. Positions before 1 and non-ACGT residues
 * map to the degenerate codon.
 */
static inline void
frameshift3_codons_avx(const ESL_DSQ *dsq, int i, int *c2, int *c3, int *c4)
{
  int u = (i >= 4 && dsq[i-3] < p7P_MAXNUC) ? dsq[i-3] : p7P_MAXCODONS3;
  int v = (i >= 3 && dsq[i-2] < p7P_MAXNUC) ? dsq[i-2] : p7P_MAXCODONS3;
  int w = (i >= 2 && dsq[i-1] < p7P_MAXNUC) ? dsq[i-1] : p7P_MAXCODONS3;
  int x = (          dsq[i]   < p7P_MAXNUC) ? dsq[i]   : p7P_MAXCODONS3;

  *c2 = p7P_CODON2_FS3(w, x);       *c2 = p7P_MINIDX(*c2, p7P_DEGEN3_QC1);
  *c3 = p7P_CODON3_FS3(v, w, x);    *c3 = p7P_MINIDX(*c3, p7P_DEGEN3_C);
  *c4 = p7P_CODON4_FS3(u, v, w, x); *c4 = p7P_MINIDX(*c4, p7P_DEGEN3_QC1);
}


/* frameshift3_finish_row_avx()
 * Special states of row <i> from its E sum <xE> and its N, J and C
 * states <xN>, <xJ>, <xC>, which already include E. If xE > 1e4,
 * every DP row, codon sum and ring entry is multiplied by 1/xE. Stores
 * the row's specials in the ring <rg> and in <ox->xmx>, and returns the factor
 * applied (1.0 if none).
 */
static inline float
frameshift3_finish_row_avx(const P7_CDN_OPROFILE *om_cdn, P7_OMX *ox, __m256 **ivx, P7_FS_FWDRING *rg, int Q, int i,
                           float xE, float xN, float xJ, float xC)
{
  __m256 sv;
  float  xB, s = 1.0f;
  int    b     = i % PARSER_ROWS_FWD;
  int    r, q;

  xB  = xN * om_cdn->xf[p7O_N][p7O_MOVE] + xJ * om_cdn->xf[p7O_J][p7O_MOVE];

  if (xE > 1.0e4f)
    {
      s  = 1.0f / xE;
      xN *= s; xJ *= s; xC *= s; xB *= s;
      sv = _mm256_set1_ps(s);
      for (r = 0; r < PARSER_ROWS_FWD; r++)
        for (q = 0; q < Q; q++)
          { MMO(ox->dpf_avx[r],q) = _mm256_mul_ps(MMO(ox->dpf_avx[r],q), sv);
            DMO(ox->dpf_avx[r],q) = _mm256_mul_ps(DMO(ox->dpf_avx[r],q), sv);
            IMO(ox->dpf_avx[r],q) = _mm256_mul_ps(IMO(ox->dpf_avx[r],q), sv); }
      for (r = 0; r < p7P_3CODONS; r++)
        for (q = 0; q < Q; q++)
          IVX(r, q) = _mm256_mul_ps(IVX(r, q), sv);
      for (r = 0; r < PARSER_ROWS_FWD; r++)
        { rg->xN[r] *= s; rg->xB[r] *= s; rg->xJ[r] *= s; rg->xC[r] *= s; }
      ox->xmx[i*p7X_NXCELLS+p7X_SCALE] = xE;
      ox->totscale += log(xE);
      xE = 1.0f;
    }
  else ox->xmx[i*p7X_NXCELLS+p7X_SCALE] = 1.0f;

  rg->xN[b] = xN; rg->xB[b] = xB; rg->xJ[b] = xJ; rg->xC[b] = xC;
  ox->xmx[i*p7X_NXCELLS+p7X_E] = xE;
  ox->xmx[i*p7X_NXCELLS+p7X_N] = xN;
  ox->xmx[i*p7X_NXCELLS+p7X_J] = xJ;
  ox->xmx[i*p7X_NXCELLS+p7X_B] = xB;
  ox->xmx[i*p7X_NXCELLS+p7X_C] = xC;
  return s;
}


/* frameshift3_finish_specials_avx()
 * frameshift3_finish_row_avx() for row <i> >= 3, whose N, J and C
 * states come from row i-3 in the ring. Each of N, J and C is one
 * expression, as before the rows were paired, so a compiler that fuses
 * multiply-adds rounds them the same way.
 */
static inline float
frameshift3_finish_specials_avx(const P7_CDN_OPROFILE *om_cdn, P7_OMX *ox, __m256 **ivx, P7_FS_FWDRING *rg, int Q, int i, float xE)
{
  int b3 = (i-3) % PARSER_ROWS_FWD;

  return frameshift3_finish_row_avx(om_cdn, ox, ivx, rg, Q, i, xE,
                                    rg->xN[b3] * om_cdn->xf[p7O_N][p7O_LOOP],
                                    rg->xJ[b3] * om_cdn->xf[p7O_J][p7O_LOOP] + xE * om_cdn->xf[p7O_E][p7O_LOOP],
                                    rg->xC[b3] * om_cdn->xf[p7O_C][p7O_LOOP] + xE * om_cdn->xf[p7O_E][p7O_MOVE]);
}


/* frameshift3_dpass_avx()
 * One D->D pass on row <dpc> with carry <*dcv>. Returns nonzero if any
 * D cell rose.
 */
static inline int
frameshift3_dpass_avx(const P7_CDN_OPROFILE *om_cdn, int Q, __m256 *dpc, __m256 *dcv)
{
  const __m256 *tp = om_cdn->tfv_avx + 7*Q;
  __m256        cv = _mm256_setzero_ps();
  __m256        dv = esl_avx_rightshiftz_float(*dcv);
  __m256        sv;
  int           q;

  for (q = 0; q < Q; q++)
    {
      sv          = _mm256_add_ps(dv, DMO(dpc, q));
      cv          = _mm256_or_ps(cv, _mm256_cmp_ps(sv, DMO(dpc, q), _CMP_GT_OQ));
      DMO(dpc, q) = sv;
      dv          = _mm256_mul_ps(dv, *tp); tp++;
    }
  *dcv = dv;
  return _mm256_movemask_ps(cv);
}


/* frameshift3_dd_avx()
 * D->D passes on row <dpc> after its stripe loop left the carry <dcv>,
 * and the row's E sum: <xEv> (the M part) plus every D cell.
 * Models with M < 45 take all 8 passes; larger ones stop when a pass
 * changes no cell.
 */
static inline float
frameshift3_dd_avx(const P7_CDN_OPROFILE *om_cdn, int Q, __m256 *dpc, __m256 dcv, __m256 xEv)
{
  const __m256 *tp;
  float         xE;
  int           j, q;

  dcv        = esl_avx_rightshiftz_float(dcv);
  DMO(dpc,0) = _mm256_setzero_ps();
  tp         = om_cdn->tfv_avx + 7*Q;
  for (q = 0; q < Q; q++)
    { DMO(dpc, q) = _mm256_add_ps(dcv, DMO(dpc, q)); dcv = _mm256_mul_ps(DMO(dpc, q), *tp); tp++; }

  if (om_cdn->M < 45)
    {
      for (j = 1; j < 8; j++)
        {
          dcv = esl_avx_rightshiftz_float(dcv);
          tp  = om_cdn->tfv_avx + 7*Q;
          for (q = 0; q < Q; q++)
            { DMO(dpc, q) = _mm256_add_ps(dcv, DMO(dpc, q)); dcv = _mm256_mul_ps(dcv, *tp); tp++; }
        }
    }
  else
    for (j = 1; j < 8; j++)
      if (! frameshift3_dpass_avx(om_cdn, Q, dpc, &dcv)) break;

  for (q = 0; q < Q; q++) xEv = _mm256_add_ps(DMO(dpc, q), xEv);
  xE = 0.0f; esl_avx_hsum_ps(xEv, &xE);
  return xE;
}


/* frameshift3_row_avx()
 * Row <i> (>= 3) of p7_ForwardParser_Frameshift_3Codons_avx() on its own.
 */
static void
frameshift3_row_avx(const ESL_DSQ *dsq, const P7_CDN_OPROFILE *om_cdn, P7_OMX *ox, __m256 **ivx, P7_FS_FWDRING *rg, int Q, int i)
{
  __m256       *dpc  = ox->dpf_avx[ i    % PARSER_ROWS_FWD];
  __m256       *dpp2 = ox->dpf_avx[(i-2) % PARSER_ROWS_FWD];
  __m256       *dpp3 = ox->dpf_avx[(i-3) % PARSER_ROWS_FWD];
  __m256       *iv2  = ivx[ i    % p7P_3CODONS];      /* codon sums of rows i, i-1 and i-2 */
  __m256       *iv3  = ivx[(i-1) % p7P_3CODONS];
  __m256       *iv4  = ivx[(i-2) % p7P_3CODONS];
  const __m256 *rc2, *rc3, *rc4;                     /* emission rows for the 2-, 3- and 4-nt codons ending at i */
  const __m256 *tp;
  __m256        zerov = _mm256_setzero_ps();
  __m256        mpv2, dpv2, ipv2, sv, msv, dcv, xEv, xBv2;
  float         xE;
  int           q, c2, c3, c4;

  frameshift3_codons_avx(dsq, i, &c2, &c3, &c4);
  rc2 = om_cdn->rfv_avx[c2];
  rc3 = om_cdn->rfv_avx[c3];
  rc4 = om_cdn->rfv_avx[c4];

  mpv2 = esl_avx_rightshiftz_float(MMO(dpp2, Q-1));
  dpv2 = esl_avx_rightshiftz_float(DMO(dpp2, Q-1));
  ipv2 = esl_avx_rightshiftz_float(IMO(dpp2, Q-1));
  xBv2 = _mm256_set1_ps(rg->xB[(i-2) % PARSER_ROWS_FWD]);
  tp   = om_cdn->tfv_avx;
  dcv  = zerov;
  xEv  = zerov;

  for (q = 0; q < Q; q++)
    {
      sv  =                 _mm256_mul_ps(xBv2, *tp); tp++;
      sv  = _mm256_add_ps(sv, _mm256_mul_ps(mpv2, *tp)); tp++;
      sv  = _mm256_add_ps(sv, _mm256_mul_ps(ipv2, *tp)); tp++;
      sv  = _mm256_add_ps(sv, _mm256_mul_ps(dpv2, *tp)); tp++;
      iv2[q] = sv;

      msv =                  _mm256_mul_ps(sv,     rc2[q]);
      msv = _mm256_add_ps(msv, _mm256_mul_ps(iv3[q], rc3[q]));
      msv = _mm256_add_ps(msv, _mm256_mul_ps(iv4[q], rc4[q]));
      xEv = _mm256_add_ps(xEv, msv);

      mpv2 = MMO(dpp2, q);
      dpv2 = DMO(dpp2, q);
      ipv2 = IMO(dpp2, q);

      MMO(dpc, q) = msv;
      DMO(dpc, q) = dcv;
      dcv = _mm256_mul_ps(msv, *tp); tp++;

      sv          =                  _mm256_mul_ps(MMO(dpp3, q), *tp); tp++;
      IMO(dpc, q) = _mm256_add_ps(sv, _mm256_mul_ps(IMO(dpp3, q), *tp)); tp++;
    }

  xE = frameshift3_dd_avx(om_cdn, Q, dpc, dcv, xEv);
  frameshift3_finish_specials_avx(om_cdn, ox, ivx, rg, Q, i, xE);
}


/* frameshift3_row_pair_avx()
 * Rows <i> (>= 3) and k = i+1 of p7_ForwardParser_Frameshift_3Codons_avx()
 * together. Row k reads rows i-2 and i-1, the codon sums of rows i and
 * i-1, and the specials of rows i-2 and i-1; none of these depend on
 * row i's M, D or I cells, so the two rows share one stripe loop and
 * run their D->D passes side by side, which keeps more independent
 * work in flight. Row k's codon sums go into the slot of row i-2,
 * written after row i has read it at the same stripe.
 *
 * Each cell is computed in the same order as in frameshift3_row_avx().
 * If row i is rescaled, row k is scaled with it after it is computed
 * rather than before, which can change the last bit of row k.
 */
static void
frameshift3_row_pair_avx(const ESL_DSQ *dsq, const P7_CDN_OPROFILE *om_cdn, P7_OMX *ox, __m256 **ivx, P7_FS_FWDRING *rg, int Q, int i)
{
  __m256       *dci  = ox->dpf_avx[ i    % PARSER_ROWS_FWD];
  __m256       *dck  = ox->dpf_avx[(i+1) % PARSER_ROWS_FWD];
  __m256       *dpp1 = ox->dpf_avx[(i-1) % PARSER_ROWS_FWD];
  __m256       *dpp2 = ox->dpf_avx[(i-2) % PARSER_ROWS_FWD];
  __m256       *dpp3 = ox->dpf_avx[(i-3) % PARSER_ROWS_FWD];
  __m256       *ivi  = ivx[ i    % p7P_3CODONS];     /* codon sums of rows i, i-1 and i-2; row k's go into ivm2 */
  __m256       *ivm1 = ivx[(i-1) % p7P_3CODONS];
  __m256       *ivm2 = ivx[(i-2) % p7P_3CODONS];
  const __m256 *ri2, *ri3, *ri4;                    /* emission rows for the codons ending at i */
  const __m256 *rk2, *rk3, *rk4;                    /* ... and at k */
  const __m256 *tp;
  __m256        zerov = _mm256_setzero_ps();
  __m256        mpi, dpi, ipi, mpk, dpk, ipk;       /* right-shifted prev row MDI: row i-2 for i, row i-1 for k */
  __m256        svi, svk, msvi, msvk, dcvi, dcvk, xEvi, xEvk, xBvi, xBvk;
  __m256        sv1, sv2, cvi, cvk, t4;
  float         xEi, xEk, s;
  int           ci2, ci3, ci4, ck2, ck3, ck4;
  int           ji, jk, more_i, more_k;
  int           q;

  frameshift3_codons_avx(dsq, i,   &ci2, &ci3, &ci4);
  frameshift3_codons_avx(dsq, i+1, &ck2, &ck3, &ck4);
  ri2 = om_cdn->rfv_avx[ci2]; ri3 = om_cdn->rfv_avx[ci3]; ri4 = om_cdn->rfv_avx[ci4];
  rk2 = om_cdn->rfv_avx[ck2]; rk3 = om_cdn->rfv_avx[ck3]; rk4 = om_cdn->rfv_avx[ck4];

  mpi  = esl_avx_rightshiftz_float(MMO(dpp2, Q-1));
  dpi  = esl_avx_rightshiftz_float(DMO(dpp2, Q-1));
  ipi  = esl_avx_rightshiftz_float(IMO(dpp2, Q-1));
  mpk  = esl_avx_rightshiftz_float(MMO(dpp1, Q-1));
  dpk  = esl_avx_rightshiftz_float(DMO(dpp1, Q-1));
  ipk  = esl_avx_rightshiftz_float(IMO(dpp1, Q-1));
  xBvi = _mm256_set1_ps(rg->xB[(i-2) % PARSER_ROWS_FWD]);
  xBvk = _mm256_set1_ps(rg->xB[(i-1) % PARSER_ROWS_FWD]);
  tp   = om_cdn->tfv_avx;
  dcvi = dcvk = zerov;
  xEvi = xEvk = zerov;

  for (q = 0; q < Q; q++)
    {
      svi = _mm256_mul_ps(xBvi, tp[0]);
      svk = _mm256_mul_ps(xBvk, tp[0]);
      svi = _mm256_add_ps(svi, _mm256_mul_ps(mpi, tp[1]));
      svk = _mm256_add_ps(svk, _mm256_mul_ps(mpk, tp[1]));
      svi = _mm256_add_ps(svi, _mm256_mul_ps(ipi, tp[2]));
      svk = _mm256_add_ps(svk, _mm256_mul_ps(ipk, tp[2]));
      svi = _mm256_add_ps(svi, _mm256_mul_ps(dpi, tp[3]));
      svk = _mm256_add_ps(svk, _mm256_mul_ps(dpk, tp[3]));

      sv1 = ivm1[q];                 /* codon sum of row i-1 */
      sv2 = ivm2[q];                 /* codon sum of row i-2 */
      ivi[q]  = svi;
      ivm2[q] = svk;

      msvi =                   _mm256_mul_ps(svi, ri2[q]);
      msvk =                   _mm256_mul_ps(svk, rk2[q]);
      msvi = _mm256_add_ps(msvi, _mm256_mul_ps(sv1, ri3[q]));
      msvk = _mm256_add_ps(msvk, _mm256_mul_ps(svi, rk3[q]));
      msvi = _mm256_add_ps(msvi, _mm256_mul_ps(sv2, ri4[q]));
      msvk = _mm256_add_ps(msvk, _mm256_mul_ps(sv1, rk4[q]));
      xEvi = _mm256_add_ps(xEvi, msvi);
      xEvk = _mm256_add_ps(xEvk, msvk);

      mpi = MMO(dpp2, q); dpi = DMO(dpp2, q); ipi = IMO(dpp2, q);
      mpk = MMO(dpp1, q); dpk = DMO(dpp1, q); ipk = IMO(dpp1, q);

      t4 = tp[4];
      MMO(dci, q) = msvi; DMO(dci, q) = dcvi; dcvi = _mm256_mul_ps(msvi, t4);
      MMO(dck, q) = msvk; DMO(dck, q) = dcvk; dcvk = _mm256_mul_ps(msvk, t4);

      /* I of row i from row i-3; I of row k from row i-2, now in mpi, ipi */
      IMO(dci, q) = _mm256_add_ps(_mm256_mul_ps(MMO(dpp3, q), tp[5]), _mm256_mul_ps(IMO(dpp3, q), tp[6]));
      IMO(dck, q) = _mm256_add_ps(_mm256_mul_ps(mpi,          tp[5]), _mm256_mul_ps(ipi,          tp[6]));
      tp += 7;
    }

  /* First D->D pass, both rows */
  dcvi = esl_avx_rightshiftz_float(dcvi); DMO(dci,0) = zerov;
  dcvk = esl_avx_rightshiftz_float(dcvk); DMO(dck,0) = zerov;
  tp   = om_cdn->tfv_avx + 7*Q;
  for (q = 0; q < Q; q++)
    {
      DMO(dci, q) = _mm256_add_ps(dcvi, DMO(dci, q)); dcvi = _mm256_mul_ps(DMO(dci, q), *tp);
      DMO(dck, q) = _mm256_add_ps(dcvk, DMO(dck, q)); dcvk = _mm256_mul_ps(DMO(dck, q), *tp);
      tp++;
    }

  /* Further D->D passes: the other 7 for M < 45; otherwise both rows pass
   * together until one of them stops changing, then the other goes on
   * alone. */
  if (om_cdn->M < 45)
    {
      for (ji = 1; ji < 8; ji++)
        {
          dcvi = esl_avx_rightshiftz_float(dcvi);
          dcvk = esl_avx_rightshiftz_float(dcvk);
          tp   = om_cdn->tfv_avx + 7*Q;
          for (q = 0; q < Q; q++)
            {
              DMO(dci, q) = _mm256_add_ps(dcvi, DMO(dci, q)); dcvi = _mm256_mul_ps(dcvi, *tp);
              DMO(dck, q) = _mm256_add_ps(dcvk, DMO(dck, q)); dcvk = _mm256_mul_ps(dcvk, *tp);
              tp++;
            }
        }
    }
  else
    {
      ji = jk = 1;
      more_i = more_k = TRUE;
      while (more_i && more_k)
        {
          dcvi = esl_avx_rightshiftz_float(dcvi);
          dcvk = esl_avx_rightshiftz_float(dcvk);
          cvi  = cvk = zerov;
          tp   = om_cdn->tfv_avx + 7*Q;
          for (q = 0; q < Q; q++)
            {
              sv1  = _mm256_add_ps(dcvi, DMO(dci, q));
              sv2  = _mm256_add_ps(dcvk, DMO(dck, q));
              cvi  = _mm256_or_ps(cvi, _mm256_cmp_ps(sv1, DMO(dci, q), _CMP_GT_OQ));
              cvk  = _mm256_or_ps(cvk, _mm256_cmp_ps(sv2, DMO(dck, q), _CMP_GT_OQ));
              DMO(dci, q) = sv1;
              DMO(dck, q) = sv2;
              dcvi = _mm256_mul_ps(dcvi, *tp);
              dcvk = _mm256_mul_ps(dcvk, *tp);
              tp++;
            }
          if (! _mm256_movemask_ps(cvi) || ++ji == 8) more_i = FALSE;
          if (! _mm256_movemask_ps(cvk) || ++jk == 8) more_k = FALSE;
        }
      for (; more_i && ji < 8; ji++) if (! frameshift3_dpass_avx(om_cdn, Q, dci, &dcvi)) break;
      for (; more_k && jk < 8; jk++) if (! frameshift3_dpass_avx(om_cdn, Q, dck, &dcvk)) break;
    }

  for (q = 0; q < Q; q++)
    {
      xEvi = _mm256_add_ps(DMO(dci, q), xEvi);
      xEvk = _mm256_add_ps(DMO(dck, q), xEvk);
    }
  xEi = 0.0f; esl_avx_hsum_ps(xEvi, &xEi);
  xEk = 0.0f; esl_avx_hsum_ps(xEvk, &xEk);

  /* A rescale of row i also scales row k, already in the matrix */
  s = frameshift3_finish_specials_avx(om_cdn, ox, ivx, rg, Q, i, xEi);
  frameshift3_finish_specials_avx(om_cdn, ox, ivx, rg, Q, i+1, xEk * s);
}


/* Function:  p7_ForwardParser_Frameshift_3Codons_avx()
 * Synopsis:  AVX2 frameshift-aware Forward, 3 codon lengths, linear memory.
 *
 * Purpose:   Row i reads rows i-2 and i-3 but not row i-1, so rows from
 *            3 on are computed in pairs (i, i+1), with a single last row
 *            if one is left. <ox> needs PARSER_ROWS_FWD rows.
 */
int
p7_ForwardParser_Frameshift_3Codons_avx(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, P7_OMX *ox, P7_OIVX *ov, float *opt_sc)
{
  P7_FS_FWDRING rg;                   /* specials of the last PARSER_ROWS_FWD rows */
  __m256      **ivx = ov->ivx_avx;
  __m256       *dpc;
  const __m256 *tp;
  __m256        zerov = _mm256_setzero_ps();
  __m256        mpv2, dpv2, ipv2, sv, msv, dcv, xEv, xBv2;
  float         xE;
  int           Q = p7O_NQF_AVX(om_cdn->M);
  int           i, q, r, c2, c3, c4;

  if (om_cdn->codon_lengths != 3) ESL_EXCEPTION(eslEINVAL, "profile not allocated for 3 codon lengths");

#if eslDEBUGLEVEL > 0
  if (om_cdn->M > ox->allocQ4_avx*8)     ESL_EXCEPTION(eslEINVAL, "DP matrix allocated too small (too few columns)");
  if (ox->validR < PARSER_ROWS_FWD)     ESL_EXCEPTION(eslEINVAL, "DP matrix needs at least PARSER_ROWS_FWD MDI rows");
  if (L >= ox->allocXR)                 ESL_EXCEPTION(eslEINVAL, "DP matrix allocated too small (too few X rows)");
  if (! p7_cdn_oprofile_IsLocal(om_cdn))  ESL_EXCEPTION(eslEINVAL, "Forward implementation assumes local alignment mode");
#endif

  ox->M  = om_cdn->M;
  ox->L  = L;
  ox->has_own_scales = TRUE;
  ox->totscale       = 0.0;

  for (r = 0; r < PARSER_ROWS_FWD; r++)
    for (q = 0; q < Q; q++)
      MMO(ox->dpf_avx[r],q) = IMO(ox->dpf_avx[r],q) = DMO(ox->dpf_avx[r],q) = zerov;

  for (r = 0; r < p7P_3CODONS; r++)
    for (q = 0; q < Q; q++)
      IVX(r, q) = zerov;

  for (r = 0; r < PARSER_ROWS_FWD; r++)
    rg.xN[r] = rg.xB[r] = rg.xJ[r] = rg.xC[r] = 0.0f;
  rg.xN[0] = rg.xN[1] = 1.0f;
  rg.xB[0] = rg.xB[1] = om_cdn->xf[p7O_N][p7O_MOVE];

  for (i = 0; i <= 1; i++)
    {
      ox->xmx[i*p7X_NXCELLS+p7X_SCALE] = 1.0;
      ox->xmx[i*p7X_NXCELLS+p7X_E]     = 0.0;
      ox->xmx[i*p7X_NXCELLS+p7X_N]     = 1.0;
      ox->xmx[i*p7X_NXCELLS+p7X_J]     = 0.0;
      ox->xmx[i*p7X_NXCELLS+p7X_B]     = om_cdn->xf[p7O_N][p7O_MOVE];
      ox->xmx[i*p7X_NXCELLS+p7X_C]     = 0.0;
    }

  /* Row 2: only the 2-nt codon, from row 0 */
  frameshift3_codons_avx(dsq, 2, &c2, &c3, &c4);
  dpc  = ox->dpf_avx[2];
  xBv2 = _mm256_set1_ps(rg.xB[0]);
  tp   = om_cdn->tfv_avx;
  dcv  = zerov;
  xEv  = zerov;
  mpv2 = dpv2 = ipv2 = zerov;

  for (q = 0; q < Q; q++)
    {
      sv  =                 _mm256_mul_ps(xBv2, *tp); tp++;
      sv  = _mm256_add_ps(sv, _mm256_mul_ps(mpv2, *tp)); tp++;
      sv  = _mm256_add_ps(sv, _mm256_mul_ps(ipv2, *tp)); tp++;
      sv  = _mm256_add_ps(sv, _mm256_mul_ps(dpv2, *tp)); tp++;
      IVX(2, q) = sv;

      msv = _mm256_mul_ps(sv, om_cdn->rfv_avx[c2][q]);
      xEv = _mm256_add_ps(xEv, msv);

      MMO(dpc, q) = msv;
      DMO(dpc, q) = dcv;
      dcv = _mm256_mul_ps(msv, *tp); tp++;

      IMO(dpc, q) = zerov;
      tp += 2;
    }

  xE = frameshift3_dd_avx(om_cdn, Q, dpc, dcv, xEv);
  frameshift3_finish_row_avx(om_cdn, ox, ivx, &rg, Q, 2, xE, 1.0f,
                           xE * om_cdn->xf[p7O_E][p7O_LOOP], xE * om_cdn->xf[p7O_E][p7O_MOVE]);

  /* Rows 3..L */
  for (i = 3; i + 1 <= L; i += 2)
    frameshift3_row_pair_avx(dsq, om_cdn, ox, ivx, &rg, Q, i);
  if (i <= L)
    frameshift3_row_avx(dsq, om_cdn, ox, ivx, &rg, Q, i);

  /* Final score */
  {
    float xCL   = rg.xC[   L    % PARSER_ROWS_FWD];
    float xCLm1 = rg.xC[((L-1) % PARSER_ROWS_FWD + PARSER_ROWS_FWD) % PARSER_ROWS_FWD];
    float xCLm2 = rg.xC[((L-2) % PARSER_ROWS_FWD + PARSER_ROWS_FWD) % PARSER_ROWS_FWD];
    float xCtot = xCL
                + xCLm1 * om_cdn->xf[p7O_C][p7O_LOOP]
                + xCLm2 * om_cdn->xf[p7O_C][p7O_LOOP];

    if      (isnan(xCtot))           ESL_EXCEPTION(eslERANGE, "forward score is NaN");
    else if (isinf(xCtot) == 1)      ESL_EXCEPTION(eslERANGE, "forward score overflow (is infinity)");
    else if (L > 2 && xCtot == 0.0f) {
      if (opt_sc != NULL) *opt_sc = -eslINFINITY;
      return eslERANGE;
    }
    if (opt_sc != NULL)
      *opt_sc = ox->totscale + logf(xCtot * om_cdn->xf[p7O_C][p7O_MOVE]);
  }

  return eslOK;
}
/* end p7_ForwardParser_Frameshift_3Codons_avx() */


/* Function:  p7_BackwardParser_Frameshift_3Codons_avx()
 * Synopsis:  AVX2 frameshift-aware Backward, 3 codon lengths, linear memory.
 */
int
p7_BackwardParser_Frameshift_3Codons_avx(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, const P7_OMX *fwd, P7_OMX *bck, P7_OIVX *ov, float *opt_sc)
{
  register __m256 sv;
  register __m256 dcv;
  register __m256 ivx_carry;
  __m256   tmmv, timv, tdmv;
  register __m256 xBv;
  register __m256 xEv;
  __m256   zerov;
  float    xN, xE, xB, xC, xJ;
  float    xN_buf[PARSER_ROWS_BWD];
  float    xB_buf[PARSER_ROWS_BWD];
  float    xJ_buf[PARSER_ROWS_BWD];
  float    xC_buf[PARSER_ROWS_BWD];
  int      b, b3;
  int      curr, prev2, prev3, prev4;
  __m256  *dpc, *dpp2, *dpp3, *dpp4;
  __m256  *tp7, *tp_dd, *tp_mm;
  __m256  *ivxf;
  const __m256 *rc2, *rc3, *rc4;  /* emission rows for the 2-, 3- and 4-nt codons starting at i+1 */
  int      Q = p7O_NQF_AVX(om_cdn->M);
  int      i, q, j, r;
  int      c2, c3, c4;
  int      u, v, w, x;
  float    scale;

  ivxf = ov->ivx_avx[0];

  if (om_cdn->codon_lengths != 3)
    ESL_EXCEPTION(eslEINVAL, "profile not allocated for 3 codon lengths");
#if eslDEBUGLEVEL > 0
  if (om_cdn->M > bck->allocQ4_avx*8)
    ESL_EXCEPTION(eslEINVAL, "DP matrix allocated too small (too few columns)");
  if (bck->validR < PARSER_ROWS_BWD)
    ESL_EXCEPTION(eslEINVAL, "DP matrix needs at least PARSER_ROWS_BWD MDI rows");
  if (L >= bck->allocXR)
    ESL_EXCEPTION(eslEINVAL, "DP matrix allocated too small (too few X rows)");
  if (! p7_cdn_oprofile_IsLocal(om_cdn))
    ESL_EXCEPTION(eslEINVAL, "Backward implementation assumes local alignment mode");
#endif

  bck->M              = om_cdn->M;
  bck->L              = L;
  bck->has_own_scales = FALSE;
  bck->totscale       = 0.0;
  zerov = _mm256_setzero_ps();

  for (r = 0; r < PARSER_ROWS_BWD; r++)
    for (q = 0; q < Q; q++)
      MMO(bck->dpf_avx[r],q) = IMO(bck->dpf_avx[r],q) = DMO(bck->dpf_avx[r],q) = zerov;

  for (r = 0; r < PARSER_ROWS_BWD; r++)
    xN_buf[r] = xB_buf[r] = xJ_buf[r] = xC_buf[r] = 0.0f;

  /* C of rows L+1 and L+2, past the end, read by rows L-1 and L-2 */
  xC_buf[(L+1) % PARSER_ROWS_BWD] = om_cdn->xf[p7O_C][p7O_MOVE];
  xC_buf[(L+2) % PARSER_ROWS_BWD] = om_cdn->xf[p7O_C][p7O_MOVE];

  /* Initialization: rows L and L-1 */
  for (i = L; i >= L-1; i--)
    {
      b    = i % PARSER_ROWS_BWD;
      curr = b;

      if      (i == L)   xC = om_cdn->xf[p7O_C][p7O_MOVE];
      else if (i == L-1) xC = xC_buf[(L+2) % PARSER_ROWS_BWD] * om_cdn->xf[p7O_C][p7O_LOOP];

      xN = xB = xJ = 0.0f;
      xE = xC * om_cdn->xf[p7O_E][p7O_MOVE];
      xEv = _mm256_set1_ps(xE);

      dpc = bck->dpf_avx[curr];
      for (q = 0; q < Q; q++)
        { MMO(dpc,q) = xEv; DMO(dpc,q) = xEv; IMO(dpc,q) = zerov; }

      dcv    = esl_avx_leftshiftz_float(DMO(dpc,0));
      tp_dd  = om_cdn->tfv_avx + 8*Q - 1;
      for (q = Q-1; q >= 0; q--)
        { sv = _mm256_mul_ps(dcv, *tp_dd); tp_dd--;
          DMO(dpc,q) = _mm256_add_ps(DMO(dpc,q), sv); dcv = DMO(dpc,q); }
      dcv = sv;
      for (j = 1; j < 8; j++)
        { dcv   = esl_avx_leftshiftz_float(dcv);
          tp_dd = om_cdn->tfv_avx + 8*Q - 1;
          for (q = Q-1; q >= 0; q--)
            { sv = _mm256_mul_ps(dcv, *tp_dd); tp_dd--;
              DMO(dpc,q) = _mm256_add_ps(DMO(dpc,q), sv);
              dcv = _mm256_mul_ps(dcv, *(tp_dd+1)); } }

      dcv  = esl_avx_leftshiftz_float(DMO(dpc,0));
      tp7  = om_cdn->tfv_avx + 7*Q - 3;
      for (q = Q-1; q >= 0; q--)
        { MMO(dpc,q) = _mm256_add_ps(MMO(dpc,q), _mm256_mul_ps(dcv, *tp7)); tp7 -= 7;
          dcv = DMO(dpc,q); }

      scale = fwd->xmx[i*p7X_NXCELLS+p7X_SCALE];
      bck->xmx[i*p7X_NXCELLS+p7X_SCALE] = scale;
      if (scale > 1.0f)
        { float sf = 1.0f / scale;
          xN *= sf; xJ *= sf; xC *= sf; xB *= sf; xE *= sf;
          xEv = _mm256_set1_ps(sf);
          for (r = 0; r < PARSER_ROWS_BWD; r++)
            for (q = 0; q < Q; q++)
              { MMO(bck->dpf_avx[r],q) = _mm256_mul_ps(MMO(bck->dpf_avx[r],q), xEv);
                DMO(bck->dpf_avx[r],q) = _mm256_mul_ps(DMO(bck->dpf_avx[r],q), xEv);
                IMO(bck->dpf_avx[r],q) = _mm256_mul_ps(IMO(bck->dpf_avx[r],q), xEv); }
          for (r = 0; r < PARSER_ROWS_BWD; r++) { xN_buf[r] *= sf; xB_buf[r] *= sf; xJ_buf[r] *= sf; xC_buf[r] *= sf; }
          bck->totscale += log(scale); }

      xN_buf[b] = xN; xB_buf[b] = xB; xJ_buf[b] = xJ; xC_buf[b] = xC;
      bck->xmx[i*p7X_NXCELLS+p7X_E] = xE;
      bck->xmx[i*p7X_NXCELLS+p7X_N] = xN;
      bck->xmx[i*p7X_NXCELLS+p7X_J] = xJ;
      bck->xmx[i*p7X_NXCELLS+p7X_B] = xB;
      bck->xmx[i*p7X_NXCELLS+p7X_C] = xC;
    }

  /* Initialization: row L-2 */
  u = v = p7P_MAXCODONS3;
  if (dsq[L]   < p7P_MAXNUC) w = dsq[L];   else w = p7P_MAXCODONS3;
  if (dsq[L-1] < p7P_MAXNUC) x = dsq[L-1]; else x = p7P_MAXCODONS3;

  i     = L-2;
  b     = i % PARSER_ROWS_BWD;
  curr  = i    % PARSER_ROWS_BWD;
  prev2 = (i+2) % PARSER_ROWS_BWD;

  c2 = p7P_CODON2_FS3(x, w); c2 = p7P_MINIDX(c2, p7P_DEGEN3_QC1);

  dpc  = bck->dpf_avx[curr];
  dpp2 = bck->dpf_avx[prev2];

  for (q = 0; q < Q; q++)
    ivxf[q] = _mm256_mul_ps(MMO(dpp2,q), om_cdn->rfv_avx[c2][q]);

  xBv = zerov;
  tp7 = om_cdn->tfv_avx;
  for (q = 0; q < Q; q++) { xBv = _mm256_add_ps(xBv, _mm256_mul_ps(ivxf[q], *tp7)); tp7 += 7; }
  xB = 0.0f;
  esl_avx_hsum_ps(xBv, &xB);

  xC = xC_buf[(L+1) % PARSER_ROWS_BWD] * om_cdn->xf[p7O_C][p7O_LOOP];
  xJ = xB * om_cdn->xf[p7O_J][p7O_MOVE];
  xN = xB * om_cdn->xf[p7O_N][p7O_MOVE];
  xE = xJ * om_cdn->xf[p7O_E][p7O_LOOP] + xC * om_cdn->xf[p7O_E][p7O_MOVE];
  xEv = _mm256_set1_ps(xE);

  for (q = 0; q < Q; q++) { MMO(dpc,q) = xEv; DMO(dpc,q) = xEv; IMO(dpc,q) = zerov; }

  ivx_carry = esl_avx_leftshiftz_float(ivxf[0]);
  tmmv = esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+1));
  timv = esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+2));
  tdmv = esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+3));
  tp_mm = om_cdn->tfv_avx;
  for (q = Q-1; q >= 0; q--)
    { MMO(dpc,q) = _mm256_add_ps(MMO(dpc,q), _mm256_mul_ps(ivx_carry, tmmv));
      IMO(dpc,q) = _mm256_add_ps(IMO(dpc,q), _mm256_mul_ps(ivx_carry, timv));
      DMO(dpc,q) = _mm256_add_ps(DMO(dpc,q), _mm256_mul_ps(ivx_carry, tdmv));
      ivx_carry  = ivxf[q];
      tp_mm = (tp_mm == om_cdn->tfv_avx) ? om_cdn->tfv_avx + 7*(Q-1) : tp_mm - 7;
      tmmv = *(tp_mm+1); timv = *(tp_mm+2); tdmv = *(tp_mm+3); }

  dcv   = esl_avx_leftshiftz_float(DMO(dpc,0));
  tp_dd = om_cdn->tfv_avx + 8*Q - 1;
  for (q = Q-1; q >= 0; q--)
    { sv = _mm256_mul_ps(dcv, *tp_dd); tp_dd--;
      DMO(dpc,q) = _mm256_add_ps(DMO(dpc,q), sv); dcv = DMO(dpc,q); }
  dcv = sv;
  for (j = 1; j < 8; j++)
    { dcv = esl_avx_leftshiftz_float(dcv); tp_dd = om_cdn->tfv_avx + 8*Q - 1;
      for (q = Q-1; q >= 0; q--)
        { sv = _mm256_mul_ps(dcv, *tp_dd); tp_dd--;
          DMO(dpc,q) = _mm256_add_ps(DMO(dpc,q), sv);
          dcv = _mm256_mul_ps(dcv, *(tp_dd+1)); } }
  dcv = esl_avx_leftshiftz_float(DMO(dpc,0));
  tp7 = om_cdn->tfv_avx + 7*Q - 3;
  for (q = Q-1; q >= 0; q--)
    { MMO(dpc,q) = _mm256_add_ps(MMO(dpc,q), _mm256_mul_ps(dcv, *tp7)); tp7 -= 7;
      dcv = DMO(dpc,q); }

  scale = fwd->xmx[i*p7X_NXCELLS+p7X_SCALE];
  bck->xmx[i*p7X_NXCELLS+p7X_SCALE] = scale;
  if (scale > 1.0f)
    { float sf = 1.0f / scale;
      xN *= sf; xJ *= sf; xC *= sf; xB *= sf; xE *= sf;
      xEv = _mm256_set1_ps(sf);
      for (r = 0; r < PARSER_ROWS_BWD; r++)
        for (q = 0; q < Q; q++)
          { MMO(bck->dpf_avx[r],q) = _mm256_mul_ps(MMO(bck->dpf_avx[r],q), xEv);
            DMO(bck->dpf_avx[r],q) = _mm256_mul_ps(DMO(bck->dpf_avx[r],q), xEv);
            IMO(bck->dpf_avx[r],q) = _mm256_mul_ps(IMO(bck->dpf_avx[r],q), xEv); }
      for (r = 0; r < PARSER_ROWS_BWD; r++)
        { xN_buf[r] *= sf; xB_buf[r] *= sf; xJ_buf[r] *= sf; xC_buf[r] *= sf; }
      bck->totscale += log(scale); }

  xN_buf[b] = xN; xB_buf[b] = xB; xJ_buf[b] = xJ; xC_buf[b] = xC;
  bck->xmx[i*p7X_NXCELLS+p7X_E] = xE;
  bck->xmx[i*p7X_NXCELLS+p7X_N] = xN;
  bck->xmx[i*p7X_NXCELLS+p7X_J] = xJ;
  bck->xmx[i*p7X_NXCELLS+p7X_B] = xB;
  bck->xmx[i*p7X_NXCELLS+p7X_C] = xC;

  /* Main recurrence: i = L-3 down to 1 */
  for (i = L-3; i >= 1; i--)
    {
      u = v; v = w; w = x;
      if (dsq[i+1] < p7P_MAXNUC) x = dsq[i+1]; else x = p7P_MAXCODONS3;

      c2 = p7P_CODON2_FS3(x, w); c2 = p7P_MINIDX(c2, p7P_DEGEN3_QC1);
      c3 = p7P_CODON3_FS3(x, w, v); c3 = p7P_MINIDX(c3, p7P_DEGEN3_C);
      c4 = p7P_CODON4_FS3(x, w, v, u); c4 = p7P_MINIDX(c4, p7P_DEGEN3_QC1);

      curr  =  i       % PARSER_ROWS_BWD;
      prev2 = (i+2)    % PARSER_ROWS_BWD;
      prev3 = (i+3)    % PARSER_ROWS_BWD;
      prev4 = (i+4)    % PARSER_ROWS_BWD;
      b     =  i       % PARSER_ROWS_BWD;
      b3    = (i+3)    % PARSER_ROWS_BWD;

      dpc  = bck->dpf_avx[curr];
      dpp2 = bck->dpf_avx[prev2];
      dpp3 = bck->dpf_avx[prev3];
      dpp4 = bck->dpf_avx[prev4];

      rc2 = om_cdn->rfv_avx[c2];
      rc3 = om_cdn->rfv_avx[c3];
      rc4 = om_cdn->rfv_avx[c4];

      for (q = 0; q < Q; q++)
        ivxf[q] = _mm256_add_ps(_mm256_add_ps(
                    _mm256_mul_ps(MMO(dpp2,q), rc2[q]),
                    _mm256_mul_ps(MMO(dpp3,q), rc3[q])),
                    _mm256_mul_ps(MMO(dpp4,q), rc4[q]));

      xBv = zerov;
      tp7 = om_cdn->tfv_avx;
      for (q = 0; q < Q; q++) { xBv = _mm256_add_ps(xBv, _mm256_mul_ps(ivxf[q], *tp7)); tp7 += 7; }
      xB = 0.0f;
      esl_avx_hsum_ps(xBv, &xB);

      xC = xC_buf[b3] * om_cdn->xf[p7O_C][p7O_LOOP];
      xJ = xJ_buf[b3] * om_cdn->xf[p7O_J][p7O_LOOP] + xB * om_cdn->xf[p7O_J][p7O_MOVE];
      xN = xN_buf[b3] * om_cdn->xf[p7O_N][p7O_LOOP] + xB * om_cdn->xf[p7O_N][p7O_MOVE];
      xE = xJ * om_cdn->xf[p7O_E][p7O_LOOP] + xC * om_cdn->xf[p7O_E][p7O_MOVE];
      xEv = _mm256_set1_ps(xE);

      for (q = 0; q < Q; q++)
        { MMO(dpc,q) = xEv; DMO(dpc,q) = xEv; IMO(dpc,q) = zerov; }

      tp7 = om_cdn->tfv_avx;
      for (q = 0; q < Q; q++)
        { MMO(dpc,q) = _mm256_add_ps(MMO(dpc,q), _mm256_mul_ps(IMO(dpp3,q), *(tp7+5)));
          IMO(dpc,q) = _mm256_add_ps(IMO(dpc,q), _mm256_mul_ps(IMO(dpp3,q), *(tp7+6)));
          tp7 += 7; }

      ivx_carry = esl_avx_leftshiftz_float(ivxf[0]);
      tmmv = esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+1));
      timv = esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+2));
      tdmv = esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+3));
      tp_mm = om_cdn->tfv_avx;
      for (q = Q-1; q >= 0; q--)
        { MMO(dpc,q) = _mm256_add_ps(MMO(dpc,q), _mm256_mul_ps(ivx_carry, tmmv));
          IMO(dpc,q) = _mm256_add_ps(IMO(dpc,q), _mm256_mul_ps(ivx_carry, timv));
          DMO(dpc,q) = _mm256_add_ps(DMO(dpc,q), _mm256_mul_ps(ivx_carry, tdmv));
          ivx_carry  = ivxf[q];
          tp_mm = (tp_mm == om_cdn->tfv_avx) ? om_cdn->tfv_avx + 7*(Q-1) : tp_mm - 7;
          tmmv = *(tp_mm+1); timv = *(tp_mm+2); tdmv = *(tp_mm+3); }

      dcv   = esl_avx_leftshiftz_float(DMO(dpc,0));
      tp_dd = om_cdn->tfv_avx + 8*Q - 1;
      for (q = Q-1; q >= 0; q--)
        { sv = _mm256_mul_ps(dcv, *tp_dd); tp_dd--;
          DMO(dpc,q) = _mm256_add_ps(DMO(dpc,q), sv); dcv = DMO(dpc,q); }
      dcv = sv;
      for (j = 1; j < 8; j++)
        { dcv = esl_avx_leftshiftz_float(dcv); tp_dd = om_cdn->tfv_avx + 8*Q - 1;
          for (q = Q-1; q >= 0; q--)
            { sv = _mm256_mul_ps(dcv, *tp_dd); tp_dd--;
              DMO(dpc,q) = _mm256_add_ps(DMO(dpc,q), sv);
              dcv = _mm256_mul_ps(dcv, *(tp_dd+1)); } }

      dcv = esl_avx_leftshiftz_float(DMO(dpc,0));
      tp7 = om_cdn->tfv_avx + 7*Q - 3;
      for (q = Q-1; q >= 0; q--)
        { MMO(dpc,q) = _mm256_add_ps(MMO(dpc,q), _mm256_mul_ps(dcv, *tp7)); tp7 -= 7;
          dcv = DMO(dpc,q); }

      if (xB > 1.0e16f) bck->has_own_scales = TRUE;

      if (bck->has_own_scales) scale = (xB > 1.0e4f) ? xB : 1.0f;
      else                     scale = fwd->xmx[i*p7X_NXCELLS+p7X_SCALE];

      bck->xmx[i*p7X_NXCELLS+p7X_SCALE] = scale;
      if (scale > 1.0f)
        { float sf = 1.0f / scale;
          xN *= sf; xJ *= sf; xC *= sf; xB *= sf; xE *= sf;
          xEv = _mm256_set1_ps(sf);
          for (r = 0; r < PARSER_ROWS_BWD; r++)
            for (q = 0; q < Q; q++)
              { MMO(bck->dpf_avx[r],q) = _mm256_mul_ps(MMO(bck->dpf_avx[r],q), xEv);
                DMO(bck->dpf_avx[r],q) = _mm256_mul_ps(DMO(bck->dpf_avx[r],q), xEv);
                IMO(bck->dpf_avx[r],q) = _mm256_mul_ps(IMO(bck->dpf_avx[r],q), xEv); }
          for (r = 0; r < PARSER_ROWS_BWD; r++)
            { xN_buf[r] *= sf; xB_buf[r] *= sf; xJ_buf[r] *= sf; xC_buf[r] *= sf; }
          bck->totscale += log(scale); }

      xN_buf[b] = xN; xB_buf[b] = xB; xJ_buf[b] = xJ; xC_buf[b] = xC;
      bck->xmx[i*p7X_NXCELLS+p7X_E] = xE;
      bck->xmx[i*p7X_NXCELLS+p7X_N] = xN;
      bck->xmx[i*p7X_NXCELLS+p7X_J] = xJ;
      bck->xmx[i*p7X_NXCELLS+p7X_B] = xB;
      bck->xmx[i*p7X_NXCELLS+p7X_C] = xC;
    }

  /* Termination: i=0 */
  u = v; v = w; w = x;
  if (dsq[1] < p7P_MAXNUC) x = dsq[1]; else x = p7P_MAXCODONS3;

  c2 = p7P_CODON2_FS3(x, w); c2 = p7P_MINIDX(c2, p7P_DEGEN3_QC1);
  c3 = p7P_CODON3_FS3(x, w, v); c3 = p7P_MINIDX(c3, p7P_DEGEN3_C);
  c4 = p7P_CODON4_FS3(x, w, v, u); c4 = p7P_MINIDX(c4, p7P_DEGEN3_QC1);

  prev2 = 2 % PARSER_ROWS_BWD;
  prev3 = 3 % PARSER_ROWS_BWD;
  prev4 = 4 % PARSER_ROWS_BWD;

  dpp2 = bck->dpf_avx[prev2];
  dpp3 = bck->dpf_avx[prev3];
  dpp4 = bck->dpf_avx[prev4];

  for (q = 0; q < Q; q++)
    ivxf[q] = _mm256_add_ps(_mm256_add_ps(
                _mm256_mul_ps(MMO(dpp2,q), om_cdn->rfv_avx[c2][q]),
                _mm256_mul_ps(MMO(dpp3,q), om_cdn->rfv_avx[c3][q])),
                _mm256_mul_ps(MMO(dpp4,q), om_cdn->rfv_avx[c4][q]));

  xBv = zerov;
  tp7 = om_cdn->tfv_avx;
  for (q = 0; q < Q; q++) { xBv = _mm256_add_ps(xBv, _mm256_mul_ps(ivxf[q], *tp7)); tp7 += 7; }
  xB = 0.0f;
  esl_avx_hsum_ps(xBv, &xB);

  xN = xN_buf[3 % PARSER_ROWS_BWD] * om_cdn->xf[p7O_N][p7O_LOOP]
     + xB                           * om_cdn->xf[p7O_N][p7O_MOVE];

  bck->xmx[p7X_B]     = xB;
  bck->xmx[p7X_N]     = xN;
  bck->xmx[p7X_J]     = 0.0f;
  bck->xmx[p7X_C]     = 0.0f;
  bck->xmx[p7X_E]     = 0.0f;
  bck->xmx[p7X_SCALE] = 1.0f;

  {
    float xNtot = xN
                + xN_buf[1 % PARSER_ROWS_BWD]
                + xN_buf[2 % PARSER_ROWS_BWD];

    if      (isnan(xNtot))           ESL_EXCEPTION(eslERANGE, "backward score is NaN");
    else if (isinf(xNtot) == 1)      ESL_EXCEPTION(eslERANGE, "backward score overflow (is infinity)");
    else if (L > 0 && xNtot == 0.0f) {
      if (opt_sc != NULL) *opt_sc = -eslINFINITY;
      return eslERANGE;
    }
    if (opt_sc != NULL)
      *opt_sc = bck->totscale + logf(xNtot);
  }

  return eslOK;
}
/* end p7_BackwardParser_Frameshift_3Codons_avx() */


/* Function:  p7_ForwardParser_Frameshift_5Codons_avx()
 * Synopsis:  AVX2 frameshift-aware Forward, 5 codon lengths, linear memory.
 *
 * Purpose:   The Forward score of <p7_Forward_Frameshift_5Codons_avx()>, in a ring
 *            of <PARSER_ROWS_FWD> 3-cell rows of <fwd> (plus special
 *            states and scale factors for all rows), with <ov> as
 *            workspace. Each row is computed by
 *            <p7_ForwardChkRow_Frameshift_5Codons_avx()>, so the score is identical to
 *            that of <p7_Forward_Frameshift_5Codons_avx()>.
 *
 * Returns:   <eslOK> on success.
 *            <eslERANGE> if the score underflows to 0 (L > 1); <*opt_sc>
 *            is then -infinity.
 *
 * Throws:    <eslEINVAL> if <om_cdn> isn't a 5-codon profile.
 *            <eslERANGE> if the score is NaN or overflows.
 */
int
p7_ForwardParser_Frameshift_5Codons_avx(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, P7_OMX *fwd, P7_OIVX *ov, float *opt_sc)
{
  P7_FS_FWDRING rg;
  float         xCL, xCLm1, xCLm2, xCtot;
  int           i;

  if (om_cdn->codon_lengths != 5) ESL_EXCEPTION(eslEINVAL, "profile not allocated for 5 codon lengths");

#if eslDEBUGLEVEL > 0
  if (om_cdn->M > fwd->allocQ4_avx*8)     ESL_EXCEPTION(eslEINVAL, "DP matrix allocated too small (too few columns)");
  if (fwd->validR < PARSER_ROWS_FWD)     ESL_EXCEPTION(eslEINVAL, "DP matrix needs at least PARSER_ROWS_FWD MDI rows");
  if (L >= fwd->allocXR)                 ESL_EXCEPTION(eslEINVAL, "DP matrix allocated too small (too few X rows)");
  if (! p7_cdn_oprofile_IsLocal(om_cdn))   ESL_EXCEPTION(eslEINVAL, "Forward implementation assumes local alignment mode");
#endif

  fwd->M              = om_cdn->M;
  fwd->L              = L;
  fwd->has_own_scales = TRUE;
  fwd->totscale       = 0.0;

  for (i = 0; i <= L; i++)
    p7_ForwardChkRow_Frameshift_5Codons_avx(dsq, om_cdn, fwd->xmx, &fwd->totscale, &rg, ov->ivx_avx, fwd->dpf_avx[i % PARSER_ROWS_FWD],
                             (i >= 1) ? fwd->dpf_avx[(i-1) % PARSER_ROWS_FWD] : NULL,
                             (i >= 3) ? fwd->dpf_avx[(i-3) % PARSER_ROWS_FWD] : NULL, i);

  xCL   = rg.xC[   L    %PARSER_ROWS_FWD];
  xCLm1 = rg.xC[((L-1)%PARSER_ROWS_FWD+PARSER_ROWS_FWD)%PARSER_ROWS_FWD];
  xCLm2 = rg.xC[((L-2)%PARSER_ROWS_FWD+PARSER_ROWS_FWD)%PARSER_ROWS_FWD];
  xCtot = xCL + xCLm1*om_cdn->xf[p7O_C][p7O_LOOP] + xCLm2*om_cdn->xf[p7O_C][p7O_LOOP];

  if      (isnan(xCtot))           ESL_EXCEPTION(eslERANGE, "forward score is NaN");
  else if (isinf(xCtot) == 1)      ESL_EXCEPTION(eslERANGE, "forward score overflow (is infinity)");
  else if (L > 1 && xCtot == 0.0f) { if (opt_sc) *opt_sc = -eslINFINITY; return eslERANGE; }
  if (opt_sc) *opt_sc = fwd->totscale + logf(xCtot * om_cdn->xf[p7O_C][p7O_MOVE]);
  return eslOK;
}
/* end p7_ForwardParser_Frameshift_5Codons_avx() */


/* Function:  p7_Forward_Frameshift_5Codons_avx()
 * Synopsis:  AVX2 frameshift-aware Forward, 5 codon lengths, full O(ML) matrix.
 */
/* Function:  p7_ForwardRow_Frameshift_5Codons_avx()
 * Synopsis:  One row of the frameshift Forward algorithm.
 *
 * Purpose:   Forward row <i> of the 5-codon profile <om_cdn> against the
 *            DNA sequence <dsq> into <dpc>, from rows i-1 (<dpp1>) and
 *            i-3 (<dpp3>, read for i >= 3), the codon partial sums of
 *            rows i-1..i-4 in <ivx> (<p7P_5CODONS> rows of a P7_OIVX)
 *            and the special states of earlier rows in the ring <rg>.
 *            Writes row <i>'s special states and scale factor into
 *            <xmx>; when the row is rescaled, the log of its scale factor
 *            is added to <*totscale>. Row 0 is the initialization, of
 *            <dpc>, <ivx>, <rg> and row 0 of <xmx>. Same calculation as
 *            each row of <p7_Forward_Frameshift_5Codons_avx()>, which calls it.
 */
void
p7_ForwardRow_Frameshift_5Codons_avx(const ESL_DSQ *dsq, const P7_CDN_OPROFILE *om_cdn, float *xmx, float *totscale, P7_FS_FWDRING *rg,
                       __m256 **ivx, __m256 *dpc, const __m256 *dpp1, const __m256 *dpp3, int i)
{
  register __m256 mpv1, dpv1, ipv1;
  register __m256 sv;
  register __m256 msv;
  register __m256 dcv;
  register __m256 xEv;
  register __m256 xBv1;
  __m256   zerov;
  float    xN, xE, xB, xC, xJ;
  int      b, b1, b3;
  int      ivx_1, ivx_2, ivx_3, ivx_4, ivx_5;
  __m256  *tp;
  int      Q = p7O_NQF_AVX(om_cdn->M);
  int      q, j, r;
  int      c1, c2, c3, c4, c5;
  int      t, u, v, w, x;
  float    insert_adj;


  zerov = _mm256_setzero_ps();

  if (i == 0)
    {
      { __m256 *drow = dpc;
        for (q = 0; q < Q; q++)
          MMO_FS(drow,q,p7X_FS_C0) = MMO_FS(drow,q,p7X_FS_C1) =
          MMO_FS(drow,q,p7X_FS_C2) = MMO_FS(drow,q,p7X_FS_C3) =
          MMO_FS(drow,q,p7X_FS_C4) = MMO_FS(drow,q,p7X_FS_C5) =
          DMO_FS(drow,q)            = IMO_FS(drow,q)            = zerov; }

      for (r = 0; r < p7P_5CODONS; r++)
        for (q = 0; q < Q; q++)
          IVX(r, q) = zerov;

      for (r = 0; r < PARSER_ROWS_FWD; r++)
        rg->xN[r] = rg->xB[r] = rg->xJ[r] = rg->xC[r] = 0.0f;
      rg->xN[0] = rg->xN[1] = rg->xN[2] = 1.0f;
      rg->xB[0] = rg->xB[1] = rg->xB[2] = om_cdn->xf[p7O_N][p7O_MOVE];

      xmx[p7X_SCALE] = 1.0f;
      xmx[p7X_E]     = 0.0f;
      xmx[p7X_N]     = 1.0f;
      xmx[p7X_J]     = 0.0f;
      xmx[p7X_B]     = om_cdn->xf[p7O_N][p7O_MOVE];
      xmx[p7X_C]     = 0.0f;
      return;
    }

  x = (            dsq[i]   < p7P_MAXNUC) ? dsq[i]   : p7P_MAXCODONS5;
  w = (i >= 2 && dsq[i-1] < p7P_MAXNUC) ? dsq[i-1] : p7P_MAXCODONS5;
  v = (i >= 3 && dsq[i-2] < p7P_MAXNUC) ? dsq[i-2] : p7P_MAXCODONS5;
  u = (i >= 4 && dsq[i-3] < p7P_MAXNUC) ? dsq[i-3] : p7P_MAXCODONS5;
  t = (i >= 5 && dsq[i-4] < p7P_MAXNUC) ? dsq[i-4] : p7P_MAXCODONS5;

  if (i == 1)
    {
    c1 = p7P_CODON1_FS5(x); c1 = p7P_MINIDX(c1, p7P_DEGEN5_QC2);
    ivx_1 = 1;
    xBv1 = _mm256_set1_ps(rg->xB[0]);
    tp = om_cdn->tfv_avx; dcv = zerov; xEv = zerov;
    mpv1 = dpv1 = ipv1 = zerov;

    for (q = 0; q < Q; q++)
      {
        sv  =                  _mm256_mul_ps(xBv1, *tp); tp++;
        sv  = _mm256_add_ps(sv, _mm256_mul_ps(mpv1, *tp)); tp++;
        sv  = _mm256_add_ps(sv, _mm256_mul_ps(ipv1, *tp)); tp++;
        sv  = _mm256_add_ps(sv, _mm256_mul_ps(dpv1, *tp)); tp++;
        IVX(ivx_1, q) = sv;
        msv = _mm256_mul_ps(sv, om_cdn->rfv_avx[c1][q]);
        MMO_FS(dpc,q,p7X_FS_C0) = msv; MMO_FS(dpc,q,p7X_FS_C1) = msv;
        MMO_FS(dpc,q,p7X_FS_C2) = zerov; MMO_FS(dpc,q,p7X_FS_C3) = zerov;
        MMO_FS(dpc,q,p7X_FS_C4) = zerov; MMO_FS(dpc,q,p7X_FS_C5) = zerov;
        xEv = _mm256_add_ps(xEv, msv);
        DMO_FS(dpc,q) = dcv;
        dcv = _mm256_mul_ps(msv, *tp); tp++;
        IMO_FS(dpc,q) = zerov;
        tp += 2;
      }

    dcv=esl_avx_rightshiftz_float(dcv); DMO_FS(dpc,0)=zerov; tp=om_cdn->tfv_avx+7*Q;
    for (q=0;q<Q;q++) { DMO_FS(dpc,q)=_mm256_add_ps(dcv,DMO_FS(dpc,q)); dcv=_mm256_mul_ps(DMO_FS(dpc,q),*tp); tp++; }
    if (om_cdn->M<45)
      { for (j=1;j<8;j++) { dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q;
          for (q=0;q<Q;q++) { DMO_FS(dpc,q)=_mm256_add_ps(dcv,DMO_FS(dpc,q)); dcv=_mm256_mul_ps(dcv,*tp); tp++; } } }
    else
      { for (j=1;j<8;j++) { register __m256 cv; dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q; cv=zerov;
          for (q=0;q<Q;q++) { sv=_mm256_add_ps(dcv,DMO_FS(dpc,q)); cv=_mm256_or_ps(cv,_mm256_cmp_ps(sv,DMO_FS(dpc,q),_CMP_GT_OQ)); DMO_FS(dpc,q)=sv; dcv=_mm256_mul_ps(dcv,*tp); tp++; }
          if (!_mm256_movemask_ps(cv)) break; } }

    for (q=0;q<Q;q++) xEv=_mm256_add_ps(DMO_FS(dpc,q),xEv);
    xE = 0.0f;
    esl_avx_hsum_ps(xEv, &xE);

    xN=1.0f; xJ=xE*om_cdn->xf[p7O_E][p7O_LOOP]; xC=xE*om_cdn->xf[p7O_E][p7O_MOVE];
    xB=xN*om_cdn->xf[p7O_N][p7O_MOVE]+xJ*om_cdn->xf[p7O_J][p7O_MOVE];

    if (xE > 1.0e4f)
      {
        float scale_factor = 1.0f / xE;
        xN*=scale_factor; xJ*=scale_factor; xC*=scale_factor; xB*=scale_factor;
        xEv=_mm256_set1_ps(scale_factor);
        for (q=0;q<Q;q++)
          { MMO_FS(dpc,q,p7X_FS_C0)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C0),xEv);
            MMO_FS(dpc,q,p7X_FS_C1)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C1),xEv);
            MMO_FS(dpc,q,p7X_FS_C2)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C2),xEv);
            MMO_FS(dpc,q,p7X_FS_C3)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C3),xEv);
            MMO_FS(dpc,q,p7X_FS_C4)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C4),xEv);
            MMO_FS(dpc,q,p7X_FS_C5)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C5),xEv);
            DMO_FS(dpc,q)=_mm256_mul_ps(DMO_FS(dpc,q),xEv);
            IMO_FS(dpc,q)=_mm256_mul_ps(IMO_FS(dpc,q),xEv); }
        for (r=0;r<p7P_5CODONS;r++) for (q=0;q<Q;q++) IVX(r,q)=_mm256_mul_ps(IVX(r,q),xEv);
        for (r=0;r<PARSER_ROWS_FWD;r++)
          { rg->xN[r]*=scale_factor; rg->xB[r]*=scale_factor; rg->xJ[r]*=scale_factor; rg->xC[r]*=scale_factor; }
        xmx[1*p7X_NXCELLS+p7X_SCALE]=xE; *totscale+=log(xE); xE=1.0f;
      }
    else xmx[1*p7X_NXCELLS+p7X_SCALE]=1.0f;

    rg->xN[1]=xN; rg->xB[1]=xB; rg->xJ[1]=xJ; rg->xC[1]=xC;
    xmx[1*p7X_NXCELLS+p7X_E]=xE; xmx[1*p7X_NXCELLS+p7X_N]=xN;
    xmx[1*p7X_NXCELLS+p7X_J]=xJ; xmx[1*p7X_NXCELLS+p7X_B]=xB;
    xmx[1*p7X_NXCELLS+p7X_C]=xC;
      return;
    }

  if (i == 2)
    {
    c1=p7P_CODON1_FS5(x);    c1=p7P_MINIDX(c1,p7P_DEGEN5_QC2);
    c2=p7P_CODON2_FS5(w,x);  c2=p7P_MINIDX(c2,p7P_DEGEN5_QC1);
    ivx_1=2; ivx_2=1;

    xBv1=_mm256_set1_ps(rg->xB[1]); tp=om_cdn->tfv_avx; dcv=zerov; xEv=zerov;
    mpv1=esl_avx_rightshiftz_float(MMO_FS(dpp1,Q-1,p7X_FS_C0));
    dpv1=esl_avx_rightshiftz_float(DMO_FS(dpp1,Q-1));
    ipv1=esl_avx_rightshiftz_float(IMO_FS(dpp1,Q-1));

    for (q=0;q<Q;q++)
      {
        sv =                   _mm256_mul_ps(xBv1,*tp); tp++;
        sv=_mm256_add_ps(sv,   _mm256_mul_ps(mpv1,*tp)); tp++;
        sv=_mm256_add_ps(sv,   _mm256_mul_ps(ipv1,*tp)); tp++;
        sv=_mm256_add_ps(sv,   _mm256_mul_ps(dpv1,*tp)); tp++;
        IVX(ivx_1,q)=sv;
        register __m256 mc1=_mm256_mul_ps(sv,              om_cdn->rfv_avx[c1][q]);
        register __m256 mc2=_mm256_mul_ps(IVX(ivx_2,q),   om_cdn->rfv_avx[c2][q]);
        msv=_mm256_add_ps(mc1,mc2); xEv=_mm256_add_ps(xEv,msv);
        mpv1=MMO_FS(dpp1,q,p7X_FS_C0); dpv1=DMO_FS(dpp1,q); ipv1=IMO_FS(dpp1,q);
        MMO_FS(dpc,q,p7X_FS_C0)=msv; MMO_FS(dpc,q,p7X_FS_C1)=mc1; MMO_FS(dpc,q,p7X_FS_C2)=mc2;
        MMO_FS(dpc,q,p7X_FS_C3)=zerov; MMO_FS(dpc,q,p7X_FS_C4)=zerov; MMO_FS(dpc,q,p7X_FS_C5)=zerov;
        DMO_FS(dpc,q)=dcv; dcv=_mm256_mul_ps(msv,*tp); tp++;
        IMO_FS(dpc,q)=zerov; tp+=2;
      }

    dcv=esl_avx_rightshiftz_float(dcv); DMO_FS(dpc,0)=zerov; tp=om_cdn->tfv_avx+7*Q;
    for (q=0;q<Q;q++) { DMO_FS(dpc,q)=_mm256_add_ps(dcv,DMO_FS(dpc,q)); dcv=_mm256_mul_ps(DMO_FS(dpc,q),*tp); tp++; }
    if (om_cdn->M<45)
      { for (j=1;j<8;j++) { dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q;
          for (q=0;q<Q;q++) { DMO_FS(dpc,q)=_mm256_add_ps(dcv,DMO_FS(dpc,q)); dcv=_mm256_mul_ps(dcv,*tp); tp++; } } }
    else
      { for (j=1;j<8;j++) { register __m256 cv; dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q; cv=zerov;
          for (q=0;q<Q;q++) { sv=_mm256_add_ps(dcv,DMO_FS(dpc,q)); cv=_mm256_or_ps(cv,_mm256_cmp_ps(sv,DMO_FS(dpc,q),_CMP_GT_OQ)); DMO_FS(dpc,q)=sv; dcv=_mm256_mul_ps(dcv,*tp); tp++; }
          if (!_mm256_movemask_ps(cv)) break; } }

    for (q=0;q<Q;q++) xEv=_mm256_add_ps(DMO_FS(dpc,q),xEv);
    xE = 0.0f;
    esl_avx_hsum_ps(xEv, &xE);

    xN=1.0f; xJ=xE*om_cdn->xf[p7O_E][p7O_LOOP]; xC=xE*om_cdn->xf[p7O_E][p7O_MOVE];
    xB=xN*om_cdn->xf[p7O_N][p7O_MOVE]+xJ*om_cdn->xf[p7O_J][p7O_MOVE];

    if (xE>1.0e4f)
      {
        float scale_factor=1.0f/xE;
        xN*=scale_factor; xJ*=scale_factor; xC*=scale_factor; xB*=scale_factor;
        xEv=_mm256_set1_ps(scale_factor);
        for (q=0;q<Q;q++)
          { MMO_FS(dpc,q,p7X_FS_C0)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C0),xEv);
            MMO_FS(dpc,q,p7X_FS_C1)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C1),xEv);
            MMO_FS(dpc,q,p7X_FS_C2)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C2),xEv);
            MMO_FS(dpc,q,p7X_FS_C3)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C3),xEv);
            MMO_FS(dpc,q,p7X_FS_C4)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C4),xEv);
            MMO_FS(dpc,q,p7X_FS_C5)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C5),xEv);
            DMO_FS(dpc,q)=_mm256_mul_ps(DMO_FS(dpc,q),xEv); IMO_FS(dpc,q)=_mm256_mul_ps(IMO_FS(dpc,q),xEv); }
        for (r=0;r<p7P_5CODONS;r++) for (q=0;q<Q;q++) IVX(r,q)=_mm256_mul_ps(IVX(r,q),xEv);
        for (r=0;r<PARSER_ROWS_FWD;r++)
          { rg->xN[r]*=scale_factor; rg->xB[r]*=scale_factor; rg->xJ[r]*=scale_factor; rg->xC[r]*=scale_factor; }
        xmx[2*p7X_NXCELLS+p7X_SCALE]=xE; *totscale+=log(xE); xE=1.0f;
      }
    else xmx[2*p7X_NXCELLS+p7X_SCALE]=1.0f;

    rg->xN[2]=xN; rg->xB[2]=xB; rg->xJ[2]=xJ; rg->xC[2]=xC;
    xmx[2*p7X_NXCELLS+p7X_E]=xE; xmx[2*p7X_NXCELLS+p7X_N]=xN;
    xmx[2*p7X_NXCELLS+p7X_J]=xJ; xmx[2*p7X_NXCELLS+p7X_B]=xB;
    xmx[2*p7X_NXCELLS+p7X_C]=xC;
      return;
    }

  c1=p7P_CODON1_FS5(x);          c1=p7P_MINIDX(c1,p7P_DEGEN5_QC2);
  c2=p7P_CODON2_FS5(w,x);        c2=p7P_MINIDX(c2,p7P_DEGEN5_QC1);
  c3=p7P_CODON3_FS5(v,w,x);      c3=p7P_MINIDX(c3,p7P_DEGEN5_C);
  c4=p7P_CODON4_FS5(u,v,w,x);    c4=p7P_MINIDX(c4,p7P_DEGEN5_QC1);
  c5=p7P_CODON5_FS5(t,u,v,w,x);  c5=p7P_MINIDX(c5,p7P_DEGEN5_QC2);

  ivx_1=    i              %p7P_5CODONS;
  ivx_2=((i-1)%p7P_5CODONS+p7P_5CODONS)%p7P_5CODONS;
  ivx_3=((i-2)%p7P_5CODONS+p7P_5CODONS)%p7P_5CODONS;
  ivx_4=((i-3)%p7P_5CODONS+p7P_5CODONS)%p7P_5CODONS;
  ivx_5=((i-4)%p7P_5CODONS+p7P_5CODONS)%p7P_5CODONS;

  b =    i              %PARSER_ROWS_FWD;
  b1=((i-1)%PARSER_ROWS_FWD+PARSER_ROWS_FWD)%PARSER_ROWS_FWD;
  b3=((i-3)%PARSER_ROWS_FWD+PARSER_ROWS_FWD)%PARSER_ROWS_FWD;

  insert_adj = 1.0f
             / (xmx[(i-2)*p7X_NXCELLS+p7X_SCALE]
             *  xmx[(i-1)*p7X_NXCELLS+p7X_SCALE]);

  mpv1=esl_avx_rightshiftz_float(MMO_FS(dpp1,Q-1,p7X_FS_C0));
  dpv1=esl_avx_rightshiftz_float(DMO_FS(dpp1,Q-1));
  ipv1=esl_avx_rightshiftz_float(IMO_FS(dpp1,Q-1));

  xBv1=_mm256_set1_ps(rg->xB[b1]);
  tp=om_cdn->tfv_avx; dcv=zerov; xEv=zerov;

  register __m256 adj_v=_mm256_set1_ps(insert_adj);

  const __m256 *rc1=om_cdn->rfv_avx[c1], *rc2=om_cdn->rfv_avx[c2], *rc3=om_cdn->rfv_avx[c3],
                   *rc4=om_cdn->rfv_avx[c4], *rc5=om_cdn->rfv_avx[c5];
  __m256 *iv1=ivx[ivx_1], *iv2=ivx[ivx_2], *iv3=ivx[ivx_3], *iv4=ivx[ivx_4], *iv5=ivx[ivx_5];

  for (q=0;q<Q;q++)
    {
      sv =                   _mm256_mul_ps(xBv1,*tp); tp++;
      sv=_mm256_add_ps(sv,   _mm256_mul_ps(mpv1,*tp)); tp++;
      sv=_mm256_add_ps(sv,   _mm256_mul_ps(ipv1,*tp)); tp++;
      sv=_mm256_add_ps(sv,   _mm256_mul_ps(dpv1,*tp)); tp++;
      iv1[q]=sv;
      register __m256 mc1=_mm256_mul_ps(sv,     rc1[q]);
      register __m256 mc2=_mm256_mul_ps(iv2[q], rc2[q]);
      register __m256 mc3=_mm256_mul_ps(iv3[q], rc3[q]);
      register __m256 mc4=_mm256_mul_ps(iv4[q], rc4[q]);
      register __m256 mc5=_mm256_mul_ps(iv5[q], rc5[q]);
      msv=_mm256_add_ps(_mm256_add_ps(_mm256_add_ps(mc1,mc2),_mm256_add_ps(mc3,mc4)),mc5);
      xEv=_mm256_add_ps(xEv,msv);
      mpv1=MMO_FS(dpp1,q,p7X_FS_C0); dpv1=DMO_FS(dpp1,q); ipv1=IMO_FS(dpp1,q);
      MMO_FS(dpc,q,p7X_FS_C0)=msv; MMO_FS(dpc,q,p7X_FS_C1)=mc1; MMO_FS(dpc,q,p7X_FS_C2)=mc2;
      MMO_FS(dpc,q,p7X_FS_C3)=mc3; MMO_FS(dpc,q,p7X_FS_C4)=mc4; MMO_FS(dpc,q,p7X_FS_C5)=mc5;
      DMO_FS(dpc,q)=dcv; dcv=_mm256_mul_ps(msv,*tp); tp++;
      sv=_mm256_mul_ps(_mm256_mul_ps(MMO_FS(dpp3,q,p7X_FS_C0),adj_v),*tp); tp++;
      IMO_FS(dpc,q)=_mm256_add_ps(sv,_mm256_mul_ps(_mm256_mul_ps(IMO_FS(dpp3,q),adj_v),*tp)); tp++;
    }

  dcv=esl_avx_rightshiftz_float(dcv); DMO_FS(dpc,0)=zerov; tp=om_cdn->tfv_avx+7*Q;
  for (q=0;q<Q;q++) { DMO_FS(dpc,q)=_mm256_add_ps(dcv,DMO_FS(dpc,q)); dcv=_mm256_mul_ps(DMO_FS(dpc,q),*tp); tp++; }
  if (om_cdn->M<45)
    { for (j=1;j<8;j++) { dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q;
        for (q=0;q<Q;q++) { DMO_FS(dpc,q)=_mm256_add_ps(dcv,DMO_FS(dpc,q)); dcv=_mm256_mul_ps(dcv,*tp); tp++; } } }
  else
    { for (j=1;j<8;j++) { register __m256 cv; dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q; cv=zerov;
        for (q=0;q<Q;q++) { sv=_mm256_add_ps(dcv,DMO_FS(dpc,q)); cv=_mm256_or_ps(cv,_mm256_cmp_ps(sv,DMO_FS(dpc,q),_CMP_GT_OQ)); DMO_FS(dpc,q)=sv; dcv=_mm256_mul_ps(dcv,*tp); tp++; }
        if (!_mm256_movemask_ps(cv)) break; } }

  for (q=0;q<Q;q++) xEv=_mm256_add_ps(DMO_FS(dpc,q),xEv);
  xE = 0.0f;
  esl_avx_hsum_ps(xEv, &xE);

  xN=rg->xN[b3]*om_cdn->xf[p7O_N][p7O_LOOP];
  xJ=rg->xJ[b3]*om_cdn->xf[p7O_J][p7O_LOOP]+xE*om_cdn->xf[p7O_E][p7O_LOOP];
  xC=rg->xC[b3]*om_cdn->xf[p7O_C][p7O_LOOP]+xE*om_cdn->xf[p7O_E][p7O_MOVE];
  xB=xN*om_cdn->xf[p7O_N][p7O_MOVE]+xJ*om_cdn->xf[p7O_J][p7O_MOVE];

  if (xE>1.0e4f)
    {
      float scale_factor=1.0f/xE;
      xN*=scale_factor; xJ*=scale_factor; xC*=scale_factor; xB*=scale_factor;
      xEv=_mm256_set1_ps(scale_factor);
      for (q=0;q<Q;q++)
        { MMO_FS(dpc,q,p7X_FS_C0)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C0),xEv);
          MMO_FS(dpc,q,p7X_FS_C1)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C1),xEv);
          MMO_FS(dpc,q,p7X_FS_C2)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C2),xEv);
          MMO_FS(dpc,q,p7X_FS_C3)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C3),xEv);
          MMO_FS(dpc,q,p7X_FS_C4)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C4),xEv);
          MMO_FS(dpc,q,p7X_FS_C5)=_mm256_mul_ps(MMO_FS(dpc,q,p7X_FS_C5),xEv);
          DMO_FS(dpc,q)=_mm256_mul_ps(DMO_FS(dpc,q),xEv); IMO_FS(dpc,q)=_mm256_mul_ps(IMO_FS(dpc,q),xEv); }
      for (r=0;r<p7P_5CODONS;r++) for (q=0;q<Q;q++) IVX(r,q)=_mm256_mul_ps(IVX(r,q),xEv);
      for (r=0;r<PARSER_ROWS_FWD;r++)
        { rg->xN[r]*=scale_factor; rg->xB[r]*=scale_factor; rg->xJ[r]*=scale_factor; rg->xC[r]*=scale_factor; }
      xmx[i*p7X_NXCELLS+p7X_SCALE]=xE; *totscale+=log(xE); xE=1.0f;
    }
  else xmx[i*p7X_NXCELLS+p7X_SCALE]=1.0f;

  rg->xN[b]=xN; rg->xB[b]=xB; rg->xJ[b]=xJ; rg->xC[b]=xC;
  xmx[i*p7X_NXCELLS+p7X_E]=xE; xmx[i*p7X_NXCELLS+p7X_N]=xN;
  xmx[i*p7X_NXCELLS+p7X_J]=xJ; xmx[i*p7X_NXCELLS+p7X_B]=xB;
  xmx[i*p7X_NXCELLS+p7X_C]=xC;
}


/* Function:  p7_ForwardChkRow_Frameshift_5Codons_avx()
 * Synopsis:  One row of the frameshift Forward algorithm, 3-cell rows.
 *
 * Purpose:   The row of <p7_ForwardRow_Frameshift_5Codons_avx()> in rows of
 *            <p7X_NSCELLS> vectors per stripe, holding only M (the C0
 *            sum), D and I: the same calculation and values, without
 *            the codon-length cells. Called by
 *            <p7_ForwardChk_Frameshift_5Codons_avx()> and
 *            <p7_ForwardParser_Frameshift_5Codons_avx()>.
 */
void
p7_ForwardChkRow_Frameshift_5Codons_avx(const ESL_DSQ *dsq, const P7_CDN_OPROFILE *om_cdn, float *xmx, float *totscale, P7_FS_FWDRING *rg,
                        __m256 **ivx, __m256 *dpc, const __m256 *dpp1, const __m256 *dpp3, int i)
{
  register __m256 mpv1, dpv1, ipv1;
  register __m256 sv;
  register __m256 msv;
  register __m256 dcv;
  register __m256 xEv;
  register __m256 xBv1;
  __m256   zerov;
  float    xN, xE, xB, xC, xJ;
  int      b, b1, b3;
  int      ivx_1, ivx_2, ivx_3, ivx_4, ivx_5;
  __m256  *tp;
  int      Q = p7O_NQF_AVX(om_cdn->M);
  int      q, j, r;
  int      c1, c2, c3, c4, c5;
  int      t, u, v, w, x;
  float    insert_adj;


  zerov = _mm256_setzero_ps();

  if (i == 0)
    {
      { __m256 *drow = dpc;
        for (q = 0; q < Q; q++)
          MMO(drow,q) = DMO(drow,q) = IMO(drow,q) = zerov; }

      for (r = 0; r < p7P_5CODONS; r++)
        for (q = 0; q < Q; q++)
          IVX(r, q) = zerov;

      for (r = 0; r < PARSER_ROWS_FWD; r++)
        rg->xN[r] = rg->xB[r] = rg->xJ[r] = rg->xC[r] = 0.0f;
      rg->xN[0] = rg->xN[1] = rg->xN[2] = 1.0f;
      rg->xB[0] = rg->xB[1] = rg->xB[2] = om_cdn->xf[p7O_N][p7O_MOVE];

      xmx[p7X_SCALE] = 1.0f;
      xmx[p7X_E]     = 0.0f;
      xmx[p7X_N]     = 1.0f;
      xmx[p7X_J]     = 0.0f;
      xmx[p7X_B]     = om_cdn->xf[p7O_N][p7O_MOVE];
      xmx[p7X_C]     = 0.0f;
      return;
    }

  x = (            dsq[i]   < p7P_MAXNUC) ? dsq[i]   : p7P_MAXCODONS5;
  w = (i >= 2 && dsq[i-1] < p7P_MAXNUC) ? dsq[i-1] : p7P_MAXCODONS5;
  v = (i >= 3 && dsq[i-2] < p7P_MAXNUC) ? dsq[i-2] : p7P_MAXCODONS5;
  u = (i >= 4 && dsq[i-3] < p7P_MAXNUC) ? dsq[i-3] : p7P_MAXCODONS5;
  t = (i >= 5 && dsq[i-4] < p7P_MAXNUC) ? dsq[i-4] : p7P_MAXCODONS5;

  if (i == 1)
    {
    c1 = p7P_CODON1_FS5(x); c1 = p7P_MINIDX(c1, p7P_DEGEN5_QC2);
    ivx_1 = 1;
    xBv1 = _mm256_set1_ps(rg->xB[0]);
    tp = om_cdn->tfv_avx; dcv = zerov; xEv = zerov;
    mpv1 = dpv1 = ipv1 = zerov;

    for (q = 0; q < Q; q++)
      {
        sv  =                  _mm256_mul_ps(xBv1, *tp); tp++;
        sv  = _mm256_add_ps(sv, _mm256_mul_ps(mpv1, *tp)); tp++;
        sv  = _mm256_add_ps(sv, _mm256_mul_ps(ipv1, *tp)); tp++;
        sv  = _mm256_add_ps(sv, _mm256_mul_ps(dpv1, *tp)); tp++;
        IVX(ivx_1, q) = sv;
        msv = _mm256_mul_ps(sv, om_cdn->rfv_avx[c1][q]);
        MMO(dpc,q) = msv;
        xEv = _mm256_add_ps(xEv, msv);
        DMO(dpc,q) = dcv;
        dcv = _mm256_mul_ps(msv, *tp); tp++;
        IMO(dpc,q) = zerov;
        tp += 2;
      }

    dcv=esl_avx_rightshiftz_float(dcv); DMO(dpc,0)=zerov; tp=om_cdn->tfv_avx+7*Q;
    for (q=0;q<Q;q++) { DMO(dpc,q)=_mm256_add_ps(dcv,DMO(dpc,q)); dcv=_mm256_mul_ps(DMO(dpc,q),*tp); tp++; }
    if (om_cdn->M<45)
      { for (j=1;j<8;j++) { dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q;
          for (q=0;q<Q;q++) { DMO(dpc,q)=_mm256_add_ps(dcv,DMO(dpc,q)); dcv=_mm256_mul_ps(dcv,*tp); tp++; } } }
    else
      { for (j=1;j<8;j++) { register __m256 cv; dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q; cv=zerov;
          for (q=0;q<Q;q++) { sv=_mm256_add_ps(dcv,DMO(dpc,q)); cv=_mm256_or_ps(cv,_mm256_cmp_ps(sv,DMO(dpc,q),_CMP_GT_OQ)); DMO(dpc,q)=sv; dcv=_mm256_mul_ps(dcv,*tp); tp++; }
          if (!_mm256_movemask_ps(cv)) break; } }

    for (q=0;q<Q;q++) xEv=_mm256_add_ps(DMO(dpc,q),xEv);
    xE = 0.0f;
    esl_avx_hsum_ps(xEv, &xE);

    xN=1.0f; xJ=xE*om_cdn->xf[p7O_E][p7O_LOOP]; xC=xE*om_cdn->xf[p7O_E][p7O_MOVE];
    xB=xN*om_cdn->xf[p7O_N][p7O_MOVE]+xJ*om_cdn->xf[p7O_J][p7O_MOVE];

    if (xE > 1.0e4f)
      {
        float scale_factor = 1.0f / xE;
        xN*=scale_factor; xJ*=scale_factor; xC*=scale_factor; xB*=scale_factor;
        xEv=_mm256_set1_ps(scale_factor);
        for (q=0;q<Q;q++)
          { MMO(dpc,q)=_mm256_mul_ps(MMO(dpc,q),xEv);
            DMO(dpc,q)=_mm256_mul_ps(DMO(dpc,q),xEv);
            IMO(dpc,q)=_mm256_mul_ps(IMO(dpc,q),xEv); }
        for (r=0;r<p7P_5CODONS;r++) for (q=0;q<Q;q++) IVX(r,q)=_mm256_mul_ps(IVX(r,q),xEv);
        for (r=0;r<PARSER_ROWS_FWD;r++)
          { rg->xN[r]*=scale_factor; rg->xB[r]*=scale_factor; rg->xJ[r]*=scale_factor; rg->xC[r]*=scale_factor; }
        xmx[1*p7X_NXCELLS+p7X_SCALE]=xE; *totscale+=log(xE); xE=1.0f;
      }
    else xmx[1*p7X_NXCELLS+p7X_SCALE]=1.0f;

    rg->xN[1]=xN; rg->xB[1]=xB; rg->xJ[1]=xJ; rg->xC[1]=xC;
    xmx[1*p7X_NXCELLS+p7X_E]=xE; xmx[1*p7X_NXCELLS+p7X_N]=xN;
    xmx[1*p7X_NXCELLS+p7X_J]=xJ; xmx[1*p7X_NXCELLS+p7X_B]=xB;
    xmx[1*p7X_NXCELLS+p7X_C]=xC;
      return;
    }

  if (i == 2)
    {
    c1=p7P_CODON1_FS5(x);    c1=p7P_MINIDX(c1,p7P_DEGEN5_QC2);
    c2=p7P_CODON2_FS5(w,x);  c2=p7P_MINIDX(c2,p7P_DEGEN5_QC1);
    ivx_1=2; ivx_2=1;

    xBv1=_mm256_set1_ps(rg->xB[1]); tp=om_cdn->tfv_avx; dcv=zerov; xEv=zerov;
    mpv1=esl_avx_rightshiftz_float(MMO(dpp1,Q-1));
    dpv1=esl_avx_rightshiftz_float(DMO(dpp1,Q-1));
    ipv1=esl_avx_rightshiftz_float(IMO(dpp1,Q-1));

    for (q=0;q<Q;q++)
      {
        sv =                   _mm256_mul_ps(xBv1,*tp); tp++;
        sv=_mm256_add_ps(sv,   _mm256_mul_ps(mpv1,*tp)); tp++;
        sv=_mm256_add_ps(sv,   _mm256_mul_ps(ipv1,*tp)); tp++;
        sv=_mm256_add_ps(sv,   _mm256_mul_ps(dpv1,*tp)); tp++;
        IVX(ivx_1,q)=sv;
        register __m256 mc1=_mm256_mul_ps(sv,              om_cdn->rfv_avx[c1][q]);
        register __m256 mc2=_mm256_mul_ps(IVX(ivx_2,q),   om_cdn->rfv_avx[c2][q]);
        msv=_mm256_add_ps(mc1,mc2); xEv=_mm256_add_ps(xEv,msv);
        mpv1=MMO(dpp1,q); dpv1=DMO(dpp1,q); ipv1=IMO(dpp1,q);
        MMO(dpc,q)=msv;
        DMO(dpc,q)=dcv; dcv=_mm256_mul_ps(msv,*tp); tp++;
        IMO(dpc,q)=zerov; tp+=2;
      }

    dcv=esl_avx_rightshiftz_float(dcv); DMO(dpc,0)=zerov; tp=om_cdn->tfv_avx+7*Q;
    for (q=0;q<Q;q++) { DMO(dpc,q)=_mm256_add_ps(dcv,DMO(dpc,q)); dcv=_mm256_mul_ps(DMO(dpc,q),*tp); tp++; }
    if (om_cdn->M<45)
      { for (j=1;j<8;j++) { dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q;
          for (q=0;q<Q;q++) { DMO(dpc,q)=_mm256_add_ps(dcv,DMO(dpc,q)); dcv=_mm256_mul_ps(dcv,*tp); tp++; } } }
    else
      { for (j=1;j<8;j++) { register __m256 cv; dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q; cv=zerov;
          for (q=0;q<Q;q++) { sv=_mm256_add_ps(dcv,DMO(dpc,q)); cv=_mm256_or_ps(cv,_mm256_cmp_ps(sv,DMO(dpc,q),_CMP_GT_OQ)); DMO(dpc,q)=sv; dcv=_mm256_mul_ps(dcv,*tp); tp++; }
          if (!_mm256_movemask_ps(cv)) break; } }

    for (q=0;q<Q;q++) xEv=_mm256_add_ps(DMO(dpc,q),xEv);
    xE = 0.0f;
    esl_avx_hsum_ps(xEv, &xE);

    xN=1.0f; xJ=xE*om_cdn->xf[p7O_E][p7O_LOOP]; xC=xE*om_cdn->xf[p7O_E][p7O_MOVE];
    xB=xN*om_cdn->xf[p7O_N][p7O_MOVE]+xJ*om_cdn->xf[p7O_J][p7O_MOVE];

    if (xE>1.0e4f)
      {
        float scale_factor=1.0f/xE;
        xN*=scale_factor; xJ*=scale_factor; xC*=scale_factor; xB*=scale_factor;
        xEv=_mm256_set1_ps(scale_factor);
        for (q=0;q<Q;q++)
          { MMO(dpc,q)=_mm256_mul_ps(MMO(dpc,q),xEv);
            DMO(dpc,q)=_mm256_mul_ps(DMO(dpc,q),xEv); IMO(dpc,q)=_mm256_mul_ps(IMO(dpc,q),xEv); }
        for (r=0;r<p7P_5CODONS;r++) for (q=0;q<Q;q++) IVX(r,q)=_mm256_mul_ps(IVX(r,q),xEv);
        for (r=0;r<PARSER_ROWS_FWD;r++)
          { rg->xN[r]*=scale_factor; rg->xB[r]*=scale_factor; rg->xJ[r]*=scale_factor; rg->xC[r]*=scale_factor; }
        xmx[2*p7X_NXCELLS+p7X_SCALE]=xE; *totscale+=log(xE); xE=1.0f;
      }
    else xmx[2*p7X_NXCELLS+p7X_SCALE]=1.0f;

    rg->xN[2]=xN; rg->xB[2]=xB; rg->xJ[2]=xJ; rg->xC[2]=xC;
    xmx[2*p7X_NXCELLS+p7X_E]=xE; xmx[2*p7X_NXCELLS+p7X_N]=xN;
    xmx[2*p7X_NXCELLS+p7X_J]=xJ; xmx[2*p7X_NXCELLS+p7X_B]=xB;
    xmx[2*p7X_NXCELLS+p7X_C]=xC;
      return;
    }

  c1=p7P_CODON1_FS5(x);          c1=p7P_MINIDX(c1,p7P_DEGEN5_QC2);
  c2=p7P_CODON2_FS5(w,x);        c2=p7P_MINIDX(c2,p7P_DEGEN5_QC1);
  c3=p7P_CODON3_FS5(v,w,x);      c3=p7P_MINIDX(c3,p7P_DEGEN5_C);
  c4=p7P_CODON4_FS5(u,v,w,x);    c4=p7P_MINIDX(c4,p7P_DEGEN5_QC1);
  c5=p7P_CODON5_FS5(t,u,v,w,x);  c5=p7P_MINIDX(c5,p7P_DEGEN5_QC2);

  ivx_1=    i              %p7P_5CODONS;
  ivx_2=((i-1)%p7P_5CODONS+p7P_5CODONS)%p7P_5CODONS;
  ivx_3=((i-2)%p7P_5CODONS+p7P_5CODONS)%p7P_5CODONS;
  ivx_4=((i-3)%p7P_5CODONS+p7P_5CODONS)%p7P_5CODONS;
  ivx_5=((i-4)%p7P_5CODONS+p7P_5CODONS)%p7P_5CODONS;

  b =    i              %PARSER_ROWS_FWD;
  b1=((i-1)%PARSER_ROWS_FWD+PARSER_ROWS_FWD)%PARSER_ROWS_FWD;
  b3=((i-3)%PARSER_ROWS_FWD+PARSER_ROWS_FWD)%PARSER_ROWS_FWD;

  insert_adj = 1.0f
             / (xmx[(i-2)*p7X_NXCELLS+p7X_SCALE]
             *  xmx[(i-1)*p7X_NXCELLS+p7X_SCALE]);

  mpv1=esl_avx_rightshiftz_float(MMO(dpp1,Q-1));
  dpv1=esl_avx_rightshiftz_float(DMO(dpp1,Q-1));
  ipv1=esl_avx_rightshiftz_float(IMO(dpp1,Q-1));

  xBv1=_mm256_set1_ps(rg->xB[b1]);
  tp=om_cdn->tfv_avx; dcv=zerov; xEv=zerov;

  register __m256 adj_v=_mm256_set1_ps(insert_adj);

  const __m256 *rc1=om_cdn->rfv_avx[c1], *rc2=om_cdn->rfv_avx[c2], *rc3=om_cdn->rfv_avx[c3],
                   *rc4=om_cdn->rfv_avx[c4], *rc5=om_cdn->rfv_avx[c5];
  __m256 *iv1=ivx[ivx_1], *iv2=ivx[ivx_2], *iv3=ivx[ivx_3], *iv4=ivx[ivx_4], *iv5=ivx[ivx_5];

  for (q=0;q<Q;q++)
    {
      sv =                   _mm256_mul_ps(xBv1,*tp); tp++;
      sv=_mm256_add_ps(sv,   _mm256_mul_ps(mpv1,*tp)); tp++;
      sv=_mm256_add_ps(sv,   _mm256_mul_ps(ipv1,*tp)); tp++;
      sv=_mm256_add_ps(sv,   _mm256_mul_ps(dpv1,*tp)); tp++;
      iv1[q]=sv;
      register __m256 mc1=_mm256_mul_ps(sv,     rc1[q]);
      register __m256 mc2=_mm256_mul_ps(iv2[q], rc2[q]);
      register __m256 mc3=_mm256_mul_ps(iv3[q], rc3[q]);
      register __m256 mc4=_mm256_mul_ps(iv4[q], rc4[q]);
      register __m256 mc5=_mm256_mul_ps(iv5[q], rc5[q]);
      msv=_mm256_add_ps(_mm256_add_ps(_mm256_add_ps(mc1,mc2),_mm256_add_ps(mc3,mc4)),mc5);
      xEv=_mm256_add_ps(xEv,msv);
      mpv1=MMO(dpp1,q); dpv1=DMO(dpp1,q); ipv1=IMO(dpp1,q);
      MMO(dpc,q)=msv;
      DMO(dpc,q)=dcv; dcv=_mm256_mul_ps(msv,*tp); tp++;
      sv=_mm256_mul_ps(_mm256_mul_ps(MMO(dpp3,q),adj_v),*tp); tp++;
      IMO(dpc,q)=_mm256_add_ps(sv,_mm256_mul_ps(_mm256_mul_ps(IMO(dpp3,q),adj_v),*tp)); tp++;
    }

  dcv=esl_avx_rightshiftz_float(dcv); DMO(dpc,0)=zerov; tp=om_cdn->tfv_avx+7*Q;
  for (q=0;q<Q;q++) { DMO(dpc,q)=_mm256_add_ps(dcv,DMO(dpc,q)); dcv=_mm256_mul_ps(DMO(dpc,q),*tp); tp++; }
  if (om_cdn->M<45)
    { for (j=1;j<8;j++) { dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q;
        for (q=0;q<Q;q++) { DMO(dpc,q)=_mm256_add_ps(dcv,DMO(dpc,q)); dcv=_mm256_mul_ps(dcv,*tp); tp++; } } }
  else
    { for (j=1;j<8;j++) { register __m256 cv; dcv=esl_avx_rightshiftz_float(dcv); tp=om_cdn->tfv_avx+7*Q; cv=zerov;
        for (q=0;q<Q;q++) { sv=_mm256_add_ps(dcv,DMO(dpc,q)); cv=_mm256_or_ps(cv,_mm256_cmp_ps(sv,DMO(dpc,q),_CMP_GT_OQ)); DMO(dpc,q)=sv; dcv=_mm256_mul_ps(dcv,*tp); tp++; }
        if (!_mm256_movemask_ps(cv)) break; } }

  for (q=0;q<Q;q++) xEv=_mm256_add_ps(DMO(dpc,q),xEv);
  xE = 0.0f;
  esl_avx_hsum_ps(xEv, &xE);

  xN=rg->xN[b3]*om_cdn->xf[p7O_N][p7O_LOOP];
  xJ=rg->xJ[b3]*om_cdn->xf[p7O_J][p7O_LOOP]+xE*om_cdn->xf[p7O_E][p7O_LOOP];
  xC=rg->xC[b3]*om_cdn->xf[p7O_C][p7O_LOOP]+xE*om_cdn->xf[p7O_E][p7O_MOVE];
  xB=xN*om_cdn->xf[p7O_N][p7O_MOVE]+xJ*om_cdn->xf[p7O_J][p7O_MOVE];

  if (xE>1.0e4f)
    {
      float scale_factor=1.0f/xE;
      xN*=scale_factor; xJ*=scale_factor; xC*=scale_factor; xB*=scale_factor;
      xEv=_mm256_set1_ps(scale_factor);
      for (q=0;q<Q;q++)
        { MMO(dpc,q)=_mm256_mul_ps(MMO(dpc,q),xEv);
          DMO(dpc,q)=_mm256_mul_ps(DMO(dpc,q),xEv); IMO(dpc,q)=_mm256_mul_ps(IMO(dpc,q),xEv); }
      for (r=0;r<p7P_5CODONS;r++) for (q=0;q<Q;q++) IVX(r,q)=_mm256_mul_ps(IVX(r,q),xEv);
      for (r=0;r<PARSER_ROWS_FWD;r++)
        { rg->xN[r]*=scale_factor; rg->xB[r]*=scale_factor; rg->xJ[r]*=scale_factor; rg->xC[r]*=scale_factor; }
      xmx[i*p7X_NXCELLS+p7X_SCALE]=xE; *totscale+=log(xE); xE=1.0f;
    }
  else xmx[i*p7X_NXCELLS+p7X_SCALE]=1.0f;

  rg->xN[b]=xN; rg->xB[b]=xB; rg->xJ[b]=xJ; rg->xC[b]=xC;
  xmx[i*p7X_NXCELLS+p7X_E]=xE; xmx[i*p7X_NXCELLS+p7X_N]=xN;
  xmx[i*p7X_NXCELLS+p7X_J]=xJ; xmx[i*p7X_NXCELLS+p7X_B]=xB;
  xmx[i*p7X_NXCELLS+p7X_C]=xC;
}


int
p7_Forward_Frameshift_5Codons_avx(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, P7_OMX *fwd, P7_OIVX *ov, float *opt_sc)
{
  P7_FS_FWDRING rg;
  int           i;

  if (om_cdn->codon_lengths != 5) ESL_EXCEPTION(eslEINVAL, "profile not allocated for 5 codon lengths");

  fwd->M              = om_cdn->M;
  fwd->L              = L;
  fwd->has_own_scales = TRUE;
  fwd->totscale       = 0.0;

  p7_ForwardRow_Frameshift_5Codons_avx(dsq, om_cdn, fwd->xmx, &fwd->totscale, &rg, ov->ivx_avx, fwd->dpf_avx[0], NULL, NULL, 0);
  for (i = 1; i <= L; i++)
    p7_ForwardRow_Frameshift_5Codons_avx(dsq, om_cdn, fwd->xmx, &fwd->totscale, &rg, ov->ivx_avx, fwd->dpf_avx[i], fwd->dpf_avx[i-1], (i >= 3) ? fwd->dpf_avx[i-3] : NULL, i);

  {
    float xCL   = rg.xC[   L    %PARSER_ROWS_FWD];
    float xCLm1 = rg.xC[((L-1)%PARSER_ROWS_FWD+PARSER_ROWS_FWD)%PARSER_ROWS_FWD];
    float xCLm2 = rg.xC[((L-2)%PARSER_ROWS_FWD+PARSER_ROWS_FWD)%PARSER_ROWS_FWD];
    float xCtot = xCL + xCLm1*om_cdn->xf[p7O_C][p7O_LOOP] + xCLm2*om_cdn->xf[p7O_C][p7O_LOOP];

    if      (isnan(xCtot))           ESL_EXCEPTION(eslERANGE, "forward score is NaN");
    else if (isinf(xCtot)==1)        ESL_EXCEPTION(eslERANGE, "forward score overflow (is infinity)");
    else if (L>1 && xCtot==0.0f)     { if (opt_sc) *opt_sc=-eslINFINITY; return eslERANGE; }
    if (opt_sc) *opt_sc=fwd->totscale+logf(xCtot*om_cdn->xf[p7O_C][p7O_MOVE]);
  }

  return eslOK;
}
/* end p7_Forward_Frameshift_5Codons_avx() */


/* bwd_fs_ring_init()
 * Ring entries before row L is computed: 0, except C for the rows L+1
 * and L+2 past the end of the sequence, which rows L-1 and L-2 read.
 */
static void
bwd_fs_ring_init(P7_FS_BWDRING *rg, const P7_CDN_OPROFILE *om_cdn, int L)
{
  int r;
  for (r=0;r<PARSER_ROWS_BWD;r++)
    rg->xN[r]=rg->xB[r]=rg->xJ[r]=rg->xC[r]=0.0f;

  rg->xC[(L+1)%PARSER_ROWS_BWD]=om_cdn->xf[p7O_C][p7O_MOVE];
  rg->xC[(L+2)%PARSER_ROWS_BWD]=om_cdn->xf[p7O_C][p7O_MOVE];
}


/* Function:  p7_BackwardRow_Frameshift_5Codons_avx()
 * Synopsis:  One row of the frameshift Backward algorithm, 5 codon lengths.
 *
 * Purpose:   Backward row <i> (0..L) of the 5-codon profile <om_cdn>
 *            against the DNA sequence <dsq> of length <L>. <dp>[0] is
 *            row <i>, written here; <dp>[d] is row <i>+d for d = 1..5,
 *            or a row of zeros past <L> (not read for <i> = L). The
 *            look-back rows are corrected by the scale factors stored
 *            in <xmx> for the rows between; row <i>+3's special states
 *            come from the ring <rg>, which bwd_fs_ring_init() sets up
 *            before row L. Writes row <i>'s special states and scale
 *            factor into <xmx> and <rg>, with <ivxf> as workspace. Row L
 *            is the initialization. Row 0 holds only the N and B states:
 *            its core cells are set to 0 and its N value is returned; 0
 *            is returned for the other rows.
 *
 *            <fwd_xmx> holds the Forward special states and scale
 *            factors (needed only for p7_BWD_SCALE_FORWARD). If
 *            <totscale> is non-NULL the log of a scale factor > 1 is
 *            added to it. <has_own_scales> is the flag that
 *            p7_BWD_SCALE_FORWARD turns on once xB exceeds 1e16.
 */
float
p7_BackwardRow_Frameshift_5Codons_avx(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, const float *fwd_xmx, float *xmx, float *totscale, int *has_own_scales,
                        P7_FS_BWDRING *rg, __m256 *const *dp, __m256 *ivxf, int i, int scale_mode)
{
  register __m256 sv;
  register __m256 dcv;
  register __m256 ivx_carry;
  __m256   tmmv, timv, tdmv;
  register __m256 xBv;
  register __m256 xEv;
  __m256   zerov;
  float    xN, xE, xB, xC, xJ;
  int      b, b3;
  __m256  *dpc, *dpp1, *dpp2, *dpp3, *dpp4, *dpp5;
  __m256  *tp7, *tp_dd, *tp_mm;
  int      Q = p7O_NQF_AVX(om_cdn->M);
  int      q, j, r;
  int      c1, c2, c3, c4, c5;
  int      t, u, v, w, x;
  float    scale;
  float    adj2, adj3, adj4, adj5;
  __m256   adj2v, adj3v, adj4v, adj5v;

  zerov=_mm256_setzero_ps();
  if (i < L)
    {
      x = (            dsq[i+1]<p7P_MAXNUC) ? dsq[i+1] : p7P_MAXCODONS5;
      w = (i+2<=L && dsq[i+2]<p7P_MAXNUC) ? dsq[i+2] : p7P_MAXCODONS5;
      v = (i+3<=L && dsq[i+3]<p7P_MAXNUC) ? dsq[i+3] : p7P_MAXCODONS5;
      u = (i+4<=L && dsq[i+4]<p7P_MAXNUC) ? dsq[i+4] : p7P_MAXCODONS5;
      t = (i+5<=L && dsq[i+5]<p7P_MAXNUC) ? dsq[i+5] : p7P_MAXCODONS5;

      c1=p7P_CODON1_FS5(x);              c1=p7P_MINIDX(c1,p7P_DEGEN5_QC2);
      c2=p7P_CODON2_FS5(x,w);            c2=p7P_MINIDX(c2,p7P_DEGEN5_QC1);
      c3=p7P_CODON3_FS5(x,w,v);          c3=p7P_MINIDX(c3,p7P_DEGEN5_C);
      c4=p7P_CODON4_FS5(x,w,v,u);        c4=p7P_MINIDX(c4,p7P_DEGEN5_QC1);
      c5=p7P_CODON5_FS5(x,w,v,u,t);      c5=p7P_MINIDX(c5,p7P_DEGEN5_QC2);

      b=i%PARSER_ROWS_BWD; b3=(i+3)%PARSER_ROWS_BWD;
      dpc=dp[0]; dpp1=dp[1]; dpp2=dp[2]; dpp3=dp[3]; dpp4=dp[4]; dpp5=dp[5];

      /* Row i+d (d=2..5) was finished before rows i+1..i+d-1 were scaled, so it must also be divided
       * by their scale factors. Use the factors Backward actually applied (xmx), which differ
       * from Forward's once has_own_scales is set; otherwise they are the same values. */
      adj2=(i+2<=L)?1.0f/xmx[(i+1)*p7X_NXCELLS+p7X_SCALE]:1.0f;
      adj3=(i+3<=L)?adj2/xmx[(i+2)*p7X_NXCELLS+p7X_SCALE]:1.0f;
      adj4=(i+4<=L)?adj3/xmx[(i+3)*p7X_NXCELLS+p7X_SCALE]:1.0f;
      adj5=(i+5<=L)?adj4/xmx[(i+4)*p7X_NXCELLS+p7X_SCALE]:1.0f;

      adj2v=_mm256_set1_ps(adj2);
      adj3v=_mm256_set1_ps(adj3);
      adj4v=_mm256_set1_ps(adj4);
      adj5v=_mm256_set1_ps(adj5);

      const __m256 *rc1=om_cdn->rfv_avx[c1], *rc2=om_cdn->rfv_avx[c2], *rc3=om_cdn->rfv_avx[c3],
                   *rc4=om_cdn->rfv_avx[c4], *rc5=om_cdn->rfv_avx[c5];

      for (q=0;q<Q;q++)
        ivxf[q]=_mm256_add_ps(
                  _mm256_add_ps(
                    _mm256_add_ps(_mm256_mul_ps(MMO(dpp1,q),rc1[q]),
                                  _mm256_mul_ps(_mm256_mul_ps(MMO(dpp2,q),adj2v),rc2[q])),
                    _mm256_add_ps(_mm256_mul_ps(_mm256_mul_ps(MMO(dpp3,q),adj3v),rc3[q]),
                                  _mm256_mul_ps(_mm256_mul_ps(MMO(dpp4,q),adj4v),rc4[q]))),
                  _mm256_mul_ps(_mm256_mul_ps(MMO(dpp5,q),adj5v),rc5[q]));

      xBv=zerov; tp7=om_cdn->tfv_avx;
      for (q=0;q<Q;q++) { xBv=_mm256_add_ps(xBv,_mm256_mul_ps(ivxf[q],*tp7)); tp7+=7; }
      xB = 0.0f;
      esl_avx_hsum_ps(xBv, &xB);

      if (i == 0)
        {
          xN = rg->xN[b3]*om_cdn->xf[p7O_N][p7O_LOOP]+xB*om_cdn->xf[p7O_N][p7O_MOVE];
          xmx[p7X_B]=xB; xmx[p7X_N]=xN; xmx[p7X_J]=0.0f;
          xmx[p7X_C]=0.0f; xmx[p7X_E]=0.0f; xmx[p7X_SCALE]=1.0f;
          for (q=0;q<Q*p7X_NSCELLS;q++) dpc[q]=zerov;
          return xN;
        }

      xC=rg->xC[b3]*om_cdn->xf[p7O_C][p7O_LOOP];
      xJ=rg->xJ[b3]*om_cdn->xf[p7O_J][p7O_LOOP]+xB*om_cdn->xf[p7O_J][p7O_MOVE];
      xN=rg->xN[b3]*om_cdn->xf[p7O_N][p7O_LOOP]+xB*om_cdn->xf[p7O_N][p7O_MOVE];
      xE=xJ*om_cdn->xf[p7O_E][p7O_LOOP]+xC*om_cdn->xf[p7O_E][p7O_MOVE];
    }
  else
    {
      b=L%PARSER_ROWS_BWD; dpc=dp[0];
      xC=om_cdn->xf[p7O_C][p7O_MOVE]; xN=xB=xJ=0.0f;
      xE=xC*om_cdn->xf[p7O_E][p7O_MOVE];
    }
  xEv=_mm256_set1_ps(xE);

  for (q=0;q<Q;q++) { MMO(dpc,q)=xEv; DMO(dpc,q)=xEv; IMO(dpc,q)=zerov; }

  if (i < L)
    {
      tp7=om_cdn->tfv_avx;
      for (q=0;q<Q;q++)
        { MMO(dpc,q)=_mm256_add_ps(MMO(dpc,q),_mm256_mul_ps(_mm256_mul_ps(IMO(dpp3,q),adj3v),*(tp7+5)));
          IMO(dpc,q)=_mm256_add_ps(IMO(dpc,q),_mm256_mul_ps(_mm256_mul_ps(IMO(dpp3,q),adj3v),*(tp7+6))); tp7+=7; }

      ivx_carry=esl_avx_leftshiftz_float(ivxf[0]);
      tmmv=esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+1));
      timv=esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+2));
      tdmv=esl_avx_leftshiftz_float(*(om_cdn->tfv_avx+3));
      tp_mm=om_cdn->tfv_avx;
      for (q=Q-1;q>=0;q--)
        { MMO(dpc,q)=_mm256_add_ps(MMO(dpc,q),_mm256_mul_ps(ivx_carry,tmmv));
          IMO(dpc,q)=_mm256_add_ps(IMO(dpc,q),_mm256_mul_ps(ivx_carry,timv));
          DMO(dpc,q)=_mm256_add_ps(DMO(dpc,q),_mm256_mul_ps(ivx_carry,tdmv));
          ivx_carry=ivxf[q];
          tp_mm=(tp_mm==om_cdn->tfv_avx)?om_cdn->tfv_avx+7*(Q-1):tp_mm-7;
          tmmv=*(tp_mm+1); timv=*(tp_mm+2); tdmv=*(tp_mm+3); }
    }

  dcv=esl_avx_leftshiftz_float(DMO(dpc,0)); tp_dd=om_cdn->tfv_avx+8*Q-1;
  for (q=Q-1;q>=0;q--)
    { sv=_mm256_mul_ps(dcv,*tp_dd); tp_dd--; DMO(dpc,q)=_mm256_add_ps(DMO(dpc,q),sv); dcv=DMO(dpc,q); }
  dcv=sv;
  for (j=1;j<8;j++)
    { dcv=esl_avx_leftshiftz_float(dcv); tp_dd=om_cdn->tfv_avx+8*Q-1;
      for (q=Q-1;q>=0;q--) { sv=_mm256_mul_ps(dcv,*tp_dd); tp_dd--; DMO(dpc,q)=_mm256_add_ps(DMO(dpc,q),sv); dcv=_mm256_mul_ps(dcv,*(tp_dd+1)); } }

  dcv=esl_avx_leftshiftz_float(DMO(dpc,0)); tp7=om_cdn->tfv_avx+7*Q-3;
  for (q=Q-1;q>=0;q--) { MMO(dpc,q)=_mm256_add_ps(MMO(dpc,q),_mm256_mul_ps(dcv,*tp7)); tp7-=7; dcv=DMO(dpc,q); }
  if (scale_mode == p7_BWD_SCALE_FORWARD)
    {
      if (*has_own_scales) scale=(xB>1.0e4f)?xB:1.0f;
      else                 scale=fwd_xmx[i*p7X_NXCELLS+p7X_SCALE];
      if (xB>1.0e16f) *has_own_scales=TRUE;
    }
  else if (scale_mode == p7_BWD_SCALE_OWN) scale=(xB>1.0e4f)?xB:1.0f;
  else                                  scale=xmx[i*p7X_NXCELLS+p7X_SCALE];
  xmx[i*p7X_NXCELLS+p7X_SCALE]=scale;
  if (scale>1.0f)
    { float sf=1.0f/scale; xN*=sf; xJ*=sf; xC*=sf; xB*=sf; xE*=sf; xEv=_mm256_set1_ps(sf);
      for (q=0;q<Q;q++) { MMO(dpc,q)=_mm256_mul_ps(MMO(dpc,q),xEv); DMO(dpc,q)=_mm256_mul_ps(DMO(dpc,q),xEv); IMO(dpc,q)=_mm256_mul_ps(IMO(dpc,q),xEv); }
      for (r=0;r<PARSER_ROWS_BWD;r++) { rg->xN[r]*=sf; rg->xB[r]*=sf; rg->xJ[r]*=sf; rg->xC[r]*=sf; }
      if (totscale != NULL) *totscale+=log(scale); }

  rg->xN[b]=xN; rg->xB[b]=xB; rg->xJ[b]=xJ; rg->xC[b]=xC;
  xmx[i*p7X_NXCELLS+p7X_E]=xE; xmx[i*p7X_NXCELLS+p7X_N]=xN;
  xmx[i*p7X_NXCELLS+p7X_J]=xJ; xmx[i*p7X_NXCELLS+p7X_B]=xB;
  xmx[i*p7X_NXCELLS+p7X_C]=xC;
  return 0.0f;
}


/* Function:  p7_Backward_Frameshift_5Codons_avx()
 * Synopsis:  AVX2 frameshift-aware Backward, 5 codon lengths, full O(ML) matrix.
 */
int
p7_Backward_Frameshift_5Codons_avx(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, const P7_OMX *fwd, P7_OMX *bck, P7_OIVX *ov, float *opt_sc)
{
  __m256   zerov;
  float    xN = 0.0f;
  __m256  *zero_row = NULL;
  __m256  *zero_mem = NULL;
  __m256  *ivxf;
  int      Q = p7O_NQF_AVX(om_cdn->M);
  int      i, q;
  int      status;
  P7_FS_BWDRING rg;
  __m256  *dp[6];
  int      d;

  if (om_cdn->codon_lengths != 5) ESL_EXCEPTION(eslEINVAL, "profile not allocated for 5 codon lengths");

  ivxf = ov->ivx_avx[0];

  bck->M=om_cdn->M; bck->L=L; bck->has_own_scales=FALSE; bck->totscale=0.0;
  zerov=_mm256_setzero_ps();

  ESL_ALLOC(zero_mem, sizeof(__m256)*Q*p7X_NSCELLS+31);
  zero_row=(__m256*)(((unsigned long int)zero_mem+31)&(~0x1f));
  for (q=0;q<Q*p7X_NSCELLS;q++) zero_row[q]=zerov;

  bwd_fs_ring_init(&rg, om_cdn, L);

  for (i=L;i>=0;i--)
    {
      for (d=0;d<6;d++) dp[d]=(i+d<=L)?bck->dpf_avx[i+d]:zero_row;
      xN=p7_BackwardRow_Frameshift_5Codons_avx(dsq, L, om_cdn, fwd->xmx, bck->xmx, &bck->totscale, &bck->has_own_scales, &rg, dp, ivxf, i, p7_BWD_SCALE_FORWARD);
    }

  {
    float xNtot=xN+rg.xN[1%PARSER_ROWS_BWD]+rg.xN[2%PARSER_ROWS_BWD];

    if      (isnan(xNtot))           ESL_EXCEPTION(eslERANGE, "backward score is NaN");
    else if (isinf(xNtot)==1)        ESL_EXCEPTION(eslERANGE, "backward score overflow (is infinity)");
    else if (L>0 && xNtot==0.0f)     { if (opt_sc) *opt_sc=-eslINFINITY; free(zero_mem); return eslERANGE; }
    if (opt_sc) *opt_sc=bck->totscale+logf(xNtot);
  }

  free(zero_mem);
  return eslOK;

 ERROR:
  if (zero_mem) free(zero_mem);
  return status;
}
/* end p7_Backward_Frameshift_5Codons_avx() */


#endif /* eslENABLE_AVX */
