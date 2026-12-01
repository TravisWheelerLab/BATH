/* Routines for codon profiles (P7_CDN_PROFILE): search profiles whose
 * match states emit codons and quasicodons, and the codon translation
 * and indel tables (P7_CDN_ALIDATA) that alignments against them need.
 *
 *    1. The P7_CDN_PROFILE object: allocation, initialization, destruction.
 *    2. The P7_CDN_ALIDATA object.
 *    3. Access methods.
 *    4. Debugging and development code.
 *
 * See also:
 *   modelconfig.c : p7_ProfileConfig_cdn(), which configures a codon profile from an HMM
 *   p7_profile.c  : the amino acid profile, P7_PROFILE
 */
#include "p7_config.h"

#include <string.h>

#include "easel.h"
#include "esl_vectorops.h"

#include "bath.h"

/*****************************************************************
 * 1. The P7_CDN_PROFILE object: allocation, initialization, destruction.
 *****************************************************************/

/* Function:  p7_cdn_profile_Create()
 * Synopsis:  Allocates a frameshift-aware profile.
 *
 * Purpose:   Allocates a frameshift-aware profile of up to <allocM> nodes,
 *            for digital alphabet <abc>, supporting <codon_lengths> codon
 *            lengths (must be 3 or 5).
 *
 *            We leave much of the model uninitialized, including
 *            scores and length model probabilities.
 *            The <p7_ProfileConfig_cdn()> call is what sets these.
 *
 *            The alignment mode is set to <p7_NO_MODE>.  The
 *            reference pointer <gm->abc> is set to <abc>.
 *
 * Returns:   a pointer to the new profile.
 *
 * Throws:    <NULL> on allocation error or invalid <codon_lengths>.
 */
P7_CDN_PROFILE *
p7_cdn_profile_Create(int allocM, const ESL_ALPHABET *abc, int codon_lengths)
{
  P7_CDN_PROFILE *gm_cdn = NULL;
  int            maxcodons;
  int            x;
  int            status;

  if      (codon_lengths == 5) maxcodons = p7P_MAXCODONS5;
  else if (codon_lengths == 3) maxcodons = p7P_MAXCODONS3;
  else if (codon_lengths == 1) maxcodons = p7P_MAXCODONS1;
  else    ESL_XEXCEPTION_SYS(eslEINVAL, "codon_lengths must be 1, 3 or 5");

  /* level 0 */
  ESL_ALLOC(gm_cdn, sizeof(P7_CDN_PROFILE));
  gm_cdn->tsc       = NULL;
  gm_cdn->rsc       = NULL;
  gm_cdn->rf        = NULL;
  gm_cdn->mm        = NULL;
  gm_cdn->cs        = NULL;
  gm_cdn->consensus = NULL;
  gm_cdn->clone     = FALSE;

  /* level 1 */
  ESL_ALLOC(gm_cdn->tsc,       sizeof(float)     * allocM * p7P_NTRANS);
  ESL_ALLOC(gm_cdn->rsc,       sizeof(float *)   * (maxcodons + abc->Kp));
  ESL_ALLOC(gm_cdn->rf,        sizeof(char)      * (allocM+2)); /* yes, +2: each is (0)1..M, +trailing \0  */
  ESL_ALLOC(gm_cdn->mm,        sizeof(char)      * (allocM+2));
  ESL_ALLOC(gm_cdn->cs,        sizeof(char)      * (allocM+2));
  ESL_ALLOC(gm_cdn->consensus, sizeof(char)      * (allocM+2));
  gm_cdn->rsc[0]       = NULL;

  /* level 2 */
  ESL_ALLOC(gm_cdn->rsc[0], sizeof(float) * (allocM+1) * (maxcodons + abc->Kp));

  for (x = 1; x < (maxcodons + abc->Kp); x++)
    gm_cdn->rsc[x] = gm_cdn->rsc[0] + x * (allocM+1);

  /* Initialize some edge pieces of memory that are never used,
   * and are only present for indexing convenience. */
  esl_vec_FSet(gm_cdn->tsc, p7P_NTRANS, -eslINFINITY);     /* node 0 nonexistent, has no transitions  */
  if (allocM > 1) {
    p7P_TSC(gm_cdn, 1, p7P_DM) = -eslINFINITY;             /* delete state D_1 is wing-retracted      */
    p7P_TSC(gm_cdn, 1, p7P_DD) = -eslINFINITY;
  }

  for (x = 0; x < (maxcodons + abc->Kp); x++)
    p7P_MSC_CODON(gm_cdn, 0, x) = -eslINFINITY;            /* no emissions from nonexistent M_0... */

  /* Set remaining info  */
  gm_cdn->mode             = p7_NO_MODE;
  gm_cdn->L                = 0;
  gm_cdn->allocM           = allocM;
  gm_cdn->M                = 0;
  gm_cdn->max_length       = -1;
  gm_cdn->nj               = 0.0f;

  gm_cdn->roff             = -1;
  gm_cdn->eoff             = -1;
  gm_cdn->offs[p7_MOFFSET] = -1;
  gm_cdn->offs[p7_FOFFSET] = -1;
  gm_cdn->offs[p7_POFFSET] = -1;

  gm_cdn->codon_lengths = codon_lengths;

  gm_cdn->name             = NULL;
  gm_cdn->acc              = NULL;
  gm_cdn->desc             = NULL;
  gm_cdn->rf[0]            = 0;     /* RF line is optional annotation; this flags that it's not set yet */
  gm_cdn->mm[0]            = 0;     /* likewise for MM annotation line */
  gm_cdn->cs[0]            = 0;     /* likewise for CS annotation line */
  gm_cdn->consensus[0]     = 0;

  for (x = 0; x < p7_NEVPARAM; x++) gm_cdn->evparam[x] = p7_EVPARAM_UNSET;
  for (x = 0; x < p7_NCUTOFFS; x++) gm_cdn->cutoff[x]  = p7_CUTOFF_UNSET;
  for (x = 0; x < p7_MAXABET;  x++) gm_cdn->compo[x]   = p7_COMPO_UNSET;

  gm_cdn->abc = abc;

  return gm_cdn;

 ERROR:
  p7_cdn_profile_Destroy(gm_cdn);
  return NULL;
}

/* Function:  p7_cdn_profile_Copy()
 * Synopsis:  Copy a frameshift-aware profile.
 *
 * Purpose:   Copies profile <src> to profile <dst>, where <dst>
 *            has already been allocated to be of sufficient size.
 *            Uses <src->codon_lengths> to determine the correct
 *            emission array dimensions.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation error; <eslEINVAL> if <dst> is too small
 *            to fit <src>, codon_lengths mismatch, or invalid codon_lengths.
 */
int
p7_cdn_profile_Copy(const P7_CDN_PROFILE *src, P7_CDN_PROFILE *dst)
{
  int maxcodons;
  int x,z;
  int status;

  if (dst->clone)                                ESL_EXCEPTION(eslEINVAL, "destination profile is a shallow clone; copying into it would change the original");
  if (src->M > dst->allocM)                      ESL_EXCEPTION(eslEINVAL, "destination profile is too small to hold a copy of source profile");
  if (dst->codon_lengths != src->codon_lengths)   ESL_EXCEPTION(eslEINVAL, "source and destination profiles have different codon_lengths");

  if      (src->codon_lengths == 5) maxcodons = p7P_MAXCODONS5;
  else if (src->codon_lengths == 3) maxcodons = p7P_MAXCODONS3;
  else if (src->codon_lengths == 1) maxcodons = p7P_MAXCODONS1;
  else    ESL_EXCEPTION(eslEINVAL, "invalid codon_lengths; must be 1, 3 or 5");

  esl_vec_FCopy(src->tsc, src->M*p7P_NTRANS, dst->tsc);
  for (x = 0; x < (maxcodons + src->abc->Kp); x++) { esl_vec_FCopy( src->rsc[x],      (src->M+1),  dst->rsc[x]);       }
  for (x = 0; x < p7P_NXSTATES;              x++) { esl_vec_FCopy( src->xsc[x],       p7P_NXTRANS, dst->xsc[x]);       }

  dst->mode        = src->mode;
  dst->L           = src->L;
  dst->allocM      = src->allocM;
  dst->M           = src->M;
  dst->max_length  = src->max_length;
  dst->nj          = src->nj;
  dst->fs          = src->fs;

  dst->roff        = src->roff;
  dst->eoff        = src->eoff;
  for (x = 0; x < p7_NOFFSETS; ++x) dst->offs[x] = src->offs[x];

  if (dst->name != NULL) free(dst->name);
  if (dst->acc  != NULL) free(dst->acc);
  if (dst->desc != NULL) free(dst->desc);

  if ((status = esl_strdup(src->name,      -1, &(dst->name)))      != eslOK) return status;
  if ((status = esl_strdup(src->acc,       -1, &(dst->acc)))       != eslOK) return status;
  if ((status = esl_strdup(src->desc,      -1, &(dst->desc)))      != eslOK) return status;

  strcpy(dst->rf,        src->rf);         /* RF is optional: if it's not set, *rf=0, and strcpy still works fine */
  strcpy(dst->mm,        src->mm);         /* MM is also optional annotation */
  strcpy(dst->cs,        src->cs);         /* CS is also optional annotation */
  strcpy(dst->consensus, src->consensus);  /* consensus though is always present on a valid profile */

  for (z = 0; z < p7_NEVPARAM; z++) dst->evparam[z] = src->evparam[z];
  for (z = 0; z < p7_NCUTOFFS; z++) dst->cutoff[z]  = src->cutoff[z];
  for (z = 0; z < p7_MAXABET;  z++) dst->compo[z]   = src->compo[z];
  return eslOK;
}

/* Function:  p7_cdn_profile_Clone()
 * Synopsis:  Make a shallow copy of a frameshift-aware profile.
 *
 * Purpose:   As <p7_profile_Clone()>, for a <P7_CDN_PROFILE>: the clone
 *            shares <gm_cdn>'s <tsc>, <rsc> and
 *            annotation, and has its own <xsc>, <L>, <nj> and the other
 *            values stored in the structure, so <p7_cdn_ReconfigLength()>
 *            and the other length/hit-mode reconfigurations can be
 *            applied to it alone. The same cautions apply: nothing may
 *            write the shared arrays through the clone, and <gm_cdn>
 *            must outlive it.
 *
 * Returns:   a pointer to the clone.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_CDN_PROFILE *
p7_cdn_profile_Clone(const P7_CDN_PROFILE *gm_cdn)
{
  P7_CDN_PROFILE *g2 = NULL;
  int         status;

  ESL_ALLOC(g2, sizeof(P7_CDN_PROFILE));
  memcpy(g2, gm_cdn, sizeof(P7_CDN_PROFILE));
  g2->clone = TRUE;
  return g2;

 ERROR:
  return NULL;
}

/* Function:  p7_cdn_profile_Destroy()
 * Synopsis:  Frees a profile.
 *
 * Purpose:   Frees a profile <gm>.
 *
 * Returns:   (void).
 *
 * Xref:      STL11/125.
 */
void
p7_cdn_profile_Destroy(P7_CDN_PROFILE *gm)
{
  if (gm != NULL && gm->clone) { free(gm); return; }   /* a shallow clone owns only its structure */
  if (gm != NULL) {
    if (gm->rsc       != NULL && gm->rsc[0] != NULL) free(gm->rsc[0]);
    if (gm->tsc       != NULL) free(gm->tsc);
    if (gm->rsc       != NULL) free(gm->rsc);
    if (gm->name      != NULL) free(gm->name);
    if (gm->acc       != NULL) free(gm->acc);
    if (gm->desc      != NULL) free(gm->desc);
    if (gm->rf        != NULL) free(gm->rf);
    if (gm->mm        != NULL) free(gm->mm);
    if (gm->cs        != NULL) free(gm->cs);
    if (gm->consensus != NULL) free(gm->consensus);
    free(gm);
  }
  return;
}


/*****************************************************************
 * 2. The P7_CDN_ALIDATA object.
 *****************************************************************/

/* Function:  p7_cdn_alidata_Create()
 * Synopsis:  Allocates the codon translation and indel tables of a frameshift profile.
 *
 * Purpose:   Allocates a <P7_CDN_ALIDATA> for up to <allocM> model
 *            positions and <codon_lengths> codon lengths (1, 3 or 5).
 *            <p7_ProfileConfig_cdn()> fills it. Every entry starts at 0.
 *
 * Returns:   a pointer to the new object.
 *
 * Throws:    <NULL> on allocation error or invalid <codon_lengths>.
 */
P7_CDN_ALIDATA *
p7_cdn_alidata_Create(int allocM, int codon_lengths)
{
  P7_CDN_ALIDATA *adata = NULL;
  int            maxcodons;
  int            k;
  int            status;

  if      (codon_lengths == 5) maxcodons = p7P_MAXCODONS5;
  else if (codon_lengths == 3) maxcodons = p7P_MAXCODONS3;
  else if (codon_lengths == 1) maxcodons = p7P_MAXCODONS1;
  else    ESL_XEXCEPTION_SYS(eslEINVAL, "codon_lengths must be 1, 3 or 5");

  ESL_ALLOC(adata, sizeof(P7_CDN_ALIDATA));
  adata->codons    = NULL;
  adata->indel_pos = NULL;

  ESL_ALLOC(adata->codons,    sizeof(ESL_DSQ *) * (allocM+1));
  ESL_ALLOC(adata->indel_pos, sizeof(ESL_DSQ *) * (allocM+1));
  adata->codons[0]    = NULL;
  adata->indel_pos[0] = NULL;
  ESL_ALLOC(adata->codons[0],    sizeof(ESL_DSQ) * (allocM+1) * maxcodons);
  ESL_ALLOC(adata->indel_pos[0], sizeof(ESL_DSQ) * (allocM+1) * maxcodons);
  memset(adata->codons[0],    0, sizeof(ESL_DSQ) * (allocM+1) * maxcodons);
  memset(adata->indel_pos[0], 0, sizeof(ESL_DSQ) * (allocM+1) * maxcodons);
  for (k = 1; k <= allocM; k++) {
    adata->codons[k]    = adata->codons[0]    + k * maxcodons;
    adata->indel_pos[k] = adata->indel_pos[0] + k * maxcodons;
  }

  adata->codon_lengths = codon_lengths;
  adata->M             = 0;
  adata->allocM        = allocM;
  return adata;

 ERROR:
  p7_cdn_alidata_Destroy(adata);
  return NULL;
}

/* Function:  p7_cdn_alidata_Destroy()
 * Synopsis:  Frees a <P7_CDN_ALIDATA>.
 *
 * Returns:   (void).
 */
void
p7_cdn_alidata_Destroy(P7_CDN_ALIDATA *adata)
{
  if (adata == NULL) return;
  if (adata->codons    != NULL) { free(adata->codons[0]);    free(adata->codons);    }
  if (adata->indel_pos != NULL) { free(adata->indel_pos[0]); free(adata->indel_pos); }
  free(adata);
}


/*****************************************************************
 * 3. Access methods.
 *****************************************************************/

/* Function:  p7_cdn_profile_IsLocal()
 * Synopsis:  Return TRUE if profile is in a local alignment mode.
 *
 * Purpose:   Return <TRUE> if profile is in a local alignment mode.
 */
int
p7_cdn_profile_IsLocal(const P7_CDN_PROFILE *gm)
{
  if (gm->mode == p7_UNILOCAL || gm->mode == p7_LOCAL) return TRUE;
  return FALSE;
}

/* Function:  p7_cdn_profile_IsMultihit()
 * Synopsis:  Return TRUE if profile is in a multihit alignment mode.
 *
 * Purpose:   Return <TRUE> if profile is in a multihit alignment mode.
 */
int
p7_cdn_profile_IsMultihit(const P7_CDN_PROFILE *gm)
{
  if (gm->mode == p7_LOCAL || gm->mode == p7_GLOCAL ) return TRUE;
   return FALSE;
}

int
p7_cdn_profile_GetT(const P7_CDN_PROFILE *gm_cdn, char st1, int k1, char st2, int k2, float *ret_tsc)
{
  float tsc = 0.0f;
  int   status;

  /* Detect transitions that can only come from core traces;
   * return 0.0 as a special case (this is only done for displaying
   * "scores" in trace dumps, during debugging.)
   */
  if (st1 == p7T_X || st2 == p7T_X) return eslOK;
  if (st1 == p7T_B && st2 == p7T_I) return eslOK;
  if (st1 == p7T_B && st2 == p7T_D) return eslOK;
  if (st1 == p7T_I && st2 == p7T_E) return eslOK;
  if (st1 == p7T_M && st2 == p7T_R) return eslOK;
  if (st1 == p7T_D && st2 == p7T_R) return eslOK;
  if (st1 == p7T_R && st2 == p7T_P) return eslOK;
  if (st1 == p7T_P && st2 == p7T_P) return eslOK;
  if (st1 == p7T_P && st2 == p7T_M) return eslOK;

  /* Now we're sure this is a profile trace, as it should usually be. */
  switch (st1) {
  case p7T_S:  break;
  case p7T_T:  break;
  case p7T_N:
    switch (st2) {
    case p7T_B: tsc =  gm_cdn->xsc[p7P_N][p7P_MOVE]; break;
    case p7T_N: tsc =  gm_cdn->xsc[p7P_N][p7P_LOOP]; break;
    default:    ESL_XEXCEPTION(eslEINVAL, "bad transition %s->%s", p7_hmm_DecodeStatetype(st1), p7_hmm_DecodeStatetype(st2));
    }
    break;

  case p7T_B:
    switch (st2) {
    case p7T_M: tsc = p7P_TSC(gm_cdn, k2-1, p7P_BM); break; /* remember, B->Mk is stored in [k-1][p7P_BM] */
    default:    ESL_XEXCEPTION(eslEINVAL, "bad transition %s->%s", p7_hmm_DecodeStatetype(st1), p7_hmm_DecodeStatetype(st2));
    }
    break;

  case p7T_M:
    switch (st2) {
    case p7T_M: tsc = p7P_TSC(gm_cdn, k1, p7P_MM); break;
    case p7T_I: tsc = p7P_TSC(gm_cdn, k1, p7P_MI); break;
    case p7T_D: tsc = p7P_TSC(gm_cdn, k1, p7P_MD); break;
    case p7T_E:
      if (k1 != gm_cdn->M && ! p7_cdn_profile_IsLocal(gm_cdn)) ESL_EXCEPTION(eslEINVAL, "local end transition (M%d of %d) in non-local model", k1, gm_cdn->M);
      tsc = 0.0f;    /* by def'n in H3 local alignment */
      break;
    default:    ESL_XEXCEPTION(eslEINVAL, "bad transition %s_%d->%s", p7_hmm_DecodeStatetype(st1), k1, p7_hmm_DecodeStatetype(st2));
    }
    break;

  case p7T_D:
    switch (st2) {
    case p7T_M: tsc = p7P_TSC(gm_cdn, k1, p7P_DM); break;
    case p7T_D: tsc = p7P_TSC(gm_cdn, k1, p7P_DD); break;
    case p7T_E:
      if (k1 != gm_cdn->M && ! p7_cdn_profile_IsLocal(gm_cdn)) ESL_EXCEPTION(eslEINVAL, "local end transition (D%d of %d) in non-local model", k1, gm_cdn->M);
      tsc = 0.0f;    /* by def'n in H3 local alignment */
      break;
    default:    ESL_XEXCEPTION(eslEINVAL, "bad transition %s_%d->%s", p7_hmm_DecodeStatetype(st1), k1, p7_hmm_DecodeStatetype(st2));
    }
    break;

  case p7T_I:
    switch (st2) {
    case p7T_M: tsc = p7P_TSC(gm_cdn, k1, p7P_IM); break;
    case p7T_I: tsc = p7P_TSC(gm_cdn, k1, p7P_II); break;
    default:    ESL_XEXCEPTION(eslEINVAL, "bad transition %s_%d->%s", p7_hmm_DecodeStatetype(st1), k1, p7_hmm_DecodeStatetype(st2));
    }
    break;

  case p7T_E:
    switch (st2) {
    case p7T_C: tsc = gm_cdn->xsc[p7P_E][p7P_MOVE]; break;
    case p7T_J: tsc = gm_cdn->xsc[p7P_E][p7P_LOOP]; break;
    default:     ESL_XEXCEPTION(eslEINVAL, "bad transition %s->%s", p7_hmm_DecodeStatetype(st1), p7_hmm_DecodeStatetype(st2));
    }
    break;

  case p7T_J:
    switch (st2) {
    case p7T_B: tsc = gm_cdn->xsc[p7P_J][p7P_MOVE]; break;
    case p7T_J: tsc = gm_cdn->xsc[p7P_J][p7P_LOOP]; break;
    default:     ESL_XEXCEPTION(eslEINVAL, "bad transition %s->%s", p7_hmm_DecodeStatetype(st1), p7_hmm_DecodeStatetype(st2));
    }
    break;

  case p7T_C:
    switch (st2) {
    case p7T_T:  tsc = gm_cdn->xsc[p7P_C][p7P_MOVE]; break;
    case p7T_C:  tsc = gm_cdn->xsc[p7P_C][p7P_LOOP]; break;
    default:     ESL_XEXCEPTION(eslEINVAL, "bad transition %s->%s", p7_hmm_DecodeStatetype(st1), p7_hmm_DecodeStatetype(st2));
    }
    break;

  default: ESL_XEXCEPTION(eslEINVAL, "bad state type %d in traceback", st1);
  }

  *ret_tsc = tsc;
  return eslOK;

 ERROR:
  *ret_tsc = -eslINFINITY;
  return status;
}


/*****************************************************************
 * 4. Debugging and development code.
 *****************************************************************/

int
p7_cdn_profile_Validate(const P7_CDN_PROFILE *gm_cdn, char *errbuf, float tol)
{
  int     status;
  int     k;
  double *pstart = NULL;

  ESL_ALLOC(pstart, sizeof(double) * (gm_cdn->M+1));
  pstart[0] = 0.0;

  /* Validate the entry distribution.
   * In a glocal model, this is an explicit probability distribution,
   * corresponding to left wing retraction.
   * In a local model, this is an implicit probability distribution,
   * corresponding to the implicit local alignment model, and we have
   * to calculate the M(M+1)/2 fragment probabilities accordingly.
   */
  if (p7_cdn_profile_IsLocal(gm_cdn))
    {        /* the code block below is also in emit.c:sample_endpoints */
      for (k = 1; k <= gm_cdn->M; k++)
  pstart[k] = exp(p7P_TSC(gm_cdn, k-1, p7P_BM)) * (gm_cdn->M - k + 1); /* multiply p_ij by the number of exits j */
    }
  else
    {
      for (k = 1; k <= gm_cdn->M; k++)
  pstart[k] = exp(p7P_TSC(gm_cdn, k-1, p7P_BM));
    }

  if (esl_vec_DValidate(pstart, gm_cdn->M+1, tol, NULL) != eslOK) ESL_XFAIL(eslFAIL, errbuf, "profile entry distribution is not normalized properly");
  free(pstart);
  return eslOK;

 ERROR:
  if (pstart != NULL) free(pstart);
  return eslFAIL;
}
