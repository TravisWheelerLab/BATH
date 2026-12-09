/* Definition of multidomain structure of a target sequence, and
 * rescoring as a sum of individual domains, with null2 correction.
 *
 * Contents:
 *    1. The P7_DOMAINDEF object: allocation, reuse, destruction
 *    2. Routines inferring domain structure of a target sequence
 *    3. Internal routines
 *
 */
#include "p7_config.h"

#include <math.h>
#include <string.h>

#include "easel.h"
#include "esl_random.h"
#include "esl_sq.h"
#include "esl_vectorops.h"
#include "esl_exponential.h"

#include "bath.h"

static int is_multidomain_region  (P7_DOMAINDEF *ddef, int i, int j);
static int is_multidomain_region_frameshift  (P7_DOMAINDEF *ddef, int i, int j);
static int region_trace_ensemble  (P7_DOMAINDEF *ddef, const P7_OPROFILE *om, const ESL_DSQ *dsq, int ireg, int jreg, P7_CHKOMX *cx, int *ret_nc);
static int region_trace_ensemble_frameshift  (P7_DOMAINDEF *ddef, const P7_CDN_OPROFILE *om_cdn, const ESL_DSQ *dsq, int ireg, int jreg, P7_CHKOMX *cx, P7_OIVX *ov, int *ret_nc);
static int rescore_isolated_domain_frameshift(P7_DOMAINDEF *ddef, P7_PIPELINE *pli, P7_CDN_OPROFILE *om_cdn5, const P7_PROFILE *gm, const P7_CDN_ALIDATA *adata, ESL_SQ *windowsq, int i, int j, P7_BG *bg,  const ESL_GENCODE *gcode);
static int rescore_isolated_domain_bath(P7_DOMAINDEF *ddef, P7_OPROFILE *om, P7_PROFILE *gm, const ESL_ORF *orfsq, const ESL_SQ *windowsq, const int64_t ntsqlen, P7_CHKOMX *cx, P7_OATMX *ox, int i, int j);

/*****************************************************************
 * 1. The P7_DOMAINDEF object: allocation, reuse, destruction
 *****************************************************************/

/* Function:  p7_domaindef_Create_BATH()
 * Synopsis:  Creates a new <P7_DOMAINDEF> object.
 *
 * Purpose:   Creates a new <P7_DOMAINDEF> object, with <r> registered
 *            as its random number generator, using default settings
 *            for all thresholds.
 *
 * Returns:   a pointer to the new <P7_DOMAINDEF> object.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_DOMAINDEF *
p7_domaindef_Create_BATH(ESL_RANDOMNESS *r, ESL_GETOPTS *go)
{
  P7_DOMAINDEF *ddef   = NULL;
  int           Lalloc = 512;  /* this initial alloc doesn't matter much; space is realloced as needed */
  int           nalloc = 32;
  int           t;
  int           status;

  /* level 1 alloc */
  ESL_ALLOC(ddef, sizeof(P7_DOMAINDEF));
  ddef->mocc = ddef->btot = ddef->etot = NULL;
  ddef->n2sc = NULL;
  ddef->sp   = NULL;
  ddef->tr   = NULL;
  ddef->dcl  = NULL;
  ddef->trng = NULL;
  ddef->strs = NULL;

  /* level 2 alloc: posterior prob arrays */
  ESL_ALLOC(ddef->mocc, sizeof(float) * (Lalloc+1));
  ESL_ALLOC(ddef->btot, sizeof(float) * (Lalloc+1));
  ESL_ALLOC(ddef->etot, sizeof(float) * (Lalloc+1));
  ESL_ALLOC(ddef->n2sc, sizeof(float) * (Lalloc+1));
  ddef->mocc[0] = ddef->etot[0] = ddef->btot[0] = 0.;
  ddef->n2sc[0] = 0.;
  ddef->Lalloc  = Lalloc;
  ddef->L       = 0;
  /* level 2 alloc: results storage */
  ESL_ALLOC(ddef->dcl, sizeof(P7_DOMAIN) * nalloc);
  ddef->nalloc = nalloc;
  ddef->ndom   = 0;

  ddef->nexpected  = 0.0;
  ddef->nregions   = 0;
  ddef->nclustered = 0;
  ddef->noverlaps  = 0;
  ddef->nenvelopes = 0;

  /* default thresholds */
  ddef->rt1           = 0.25;
  ddef->rt2           = 0.10;
  ddef->rt3           = 0.20;
  ddef->nsamples      = 200;
  ddef->min_overlap   = 0.8;
  ddef->of_smaller    = TRUE;
  ddef->max_diagdiff  = 4;
  ddef->min_posterior = 0.25;
  ddef->min_endpointp = 0.02;

  /* allocate reusable, growable objects that domain def reuses for each seq */
  ddef->sp  = p7_spensemble_Create(1024, 64, 32); /* init allocs = # sampled pairs; max endpoint range; # of domains */
  ddef->tr  = p7_trace_fs_CreateWithPP();
  ddef->gtr = p7_trace_fs_Create();
  ESL_ALLOC(ddef->trng, sizeof(ESL_RANDOMNESS *) * ddef->nsamples);
  ESL_ALLOC(ddef->strs, sizeof(P7_TRACE *)       * ddef->nsamples);
  for (t = 0; t < ddef->nsamples; t++) { ddef->trng[t] = NULL; ddef->strs[t] = NULL; }
  for (t = 0; t < ddef->nsamples; t++)
    {
      if ((ddef->trng[t] = esl_randomness_Create(1)) == NULL) { status = eslEMEM; goto ERROR; }
      if ((ddef->strs[t] = p7_trace_fs_Create())     == NULL) { status = eslEMEM; goto ERROR; }   /* frameshift traces serve both samplers */
    }

  /* keep a copy of ptr to the RNG */
  ddef->r            = r;
  ddef->do_reseeding = TRUE;

  ddef->fstbl  = esl_opt_IsUsed(go, "--fstblout"); /* TRUE to produce tabular frameshift location output */
  ddef->splice = esl_opt_IsUsed(go, "--splice");   /* TRUE to use spliced version of domain spliting */

  return ddef;

 ERROR:
  p7_domaindef_Destroy_BATH(ddef);
  return NULL;
}

/* p7_domaindef_GrowTo()
 * Synopsis:  Reallocates a <P7_DOMAINDEF> for new seq length <L>
 * Incept:    SRE, Fri Jan 25 13:27:24 2008 [Janelia]
 *
 * Purpose:   Reallocates a <P7_DOMAINDEF> object <ddef> so that
 *            it can hold a sequence of up to <L> residues.
 *
 *            (This might be a no-op, if <ddef> is already large
 *            enough.)
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation failure. In this case, the
 *            data in <ddef> are unaffected.
 */
int
p7_domaindef_GrowTo(P7_DOMAINDEF *ddef, int L)
{
  void *p;
  int   status;

  if (L <= ddef->Lalloc) return eslOK;

  ESL_RALLOC(ddef->mocc, p, sizeof(float) * (L+1));
  ESL_RALLOC(ddef->btot, p, sizeof(float) * (L+1));
  ESL_RALLOC(ddef->etot, p, sizeof(float) * (L+1));
  ESL_RALLOC(ddef->n2sc, p, sizeof(float) * (L+1));
  ddef->Lalloc = L;
  return eslOK;

 ERROR:
  return status;
}

/* Function:  p7_domaindef_Reuse()
 * Synopsis:  Prepare to reuse a <P7_DOMAINDEF> on a new sequence.
 * Incept:    SRE, Fri Jan 25 13:48:36 2008 [Janelia]
 *
 * Purpose:   Prepare a <P7_DOMAINDEF> object <ddef> to be reused on
 *            a new sequence, reusing as much memory as possible.
 *
 * Note:      Because of the way we handle alidisplays, handing them off to
 *            the caller, we don't reuse their memory; any unused
 *            alidisplays are destroyed. It's not really possible to
 *            reuse alidisplay memory. We need alidisplays to persist
 *            until all sequences have been processed and we're
 *            writing our final output to the user.
 *
 * Returns:   <eslOK> on success.
 */
int
p7_domaindef_Reuse(P7_DOMAINDEF *ddef)
{
  int status;
  int d;

  /* If ddef->dcl is NULL, we turned the domain list over to a P7_HIT
   * for permanent storage, and we need to allocate a new one;
   * else, reuse the one we've got.
   */
  if (ddef->dcl == NULL)
    ESL_ALLOC(ddef->dcl, sizeof(P7_DOMAIN) * ddef->nalloc);
  else {
    for (d = 0; d < ddef->ndom; d++) {
      p7_alidisplay_Destroy(ddef->dcl[d].ad);                                        ddef->dcl[d].ad             = NULL;
      if(ddef->dcl[d].scores_per_pos != NULL) { free(ddef->dcl[d].scores_per_pos); } ddef->dcl[d].scores_per_pos = NULL;
      if(ddef->dcl[d].k_per_pos      != NULL) { free(ddef->dcl[d].k_per_pos); }      ddef->dcl[d].k_per_pos      = NULL;
    }
  }
  ddef->ndom = 0;
  ddef->L    = 0;

  ddef->nexpected  = 0.0;
  ddef->nregions   = 0;
  ddef->nclustered = 0;
  ddef->noverlaps  = 0;
  ddef->nenvelopes = 0;

  p7_spensemble_Reuse(ddef->sp);
  p7_trace_Reuse(ddef->tr);  /* probable overkill; should already have been called */
  p7_trace_Reuse(ddef->gtr);  /* likewise */
  return eslOK;

 ERROR:
  return status;
}


/* Function:  p7_domaindef_DumpPosteriors()
 * Synopsis:  Output posteriors that define domain structure to a stream.
 * Incept:    SRE, Fri Feb 29 08:32:14 2008 [Janelia]
 *
 * Purpose:   Output the vectors from <ddef> that are used to
 *            define domain structure to a stream <ofp>, in xmgrace format.
 *
 *            There are four vectors. The first set is
 *            <mocc[1..i..L]>, the probability that residue <i> is
 *            emitted by the core model (is in a domain). The second
 *            set is <btot[1..i..L]>, the cumulative expected number
 *            of times that a domain uses a B state (starts) at or
 *            before position <i>. The third set is <etot[1..i..L]>,
 *            the cumulative expected number of times that a domain
 *            uses an E state (ends) at or before position <i>. The
 *            fourth set is <n2sc[1..i..L]>, the score of residue i
 *            under the ad hoc null2 model; this is a measure of local
 *            biased composition.
 *
 *            These four vectors will only be available after a call
 *            to domain definition by
 *            <p7_domaindef_ByPosteriorHeuristics_BATH()>.
 *
 * Returns:   <eslOK> on success
 *
 * Xref:      J2/126
 */
int
p7_domaindef_DumpPosteriors(FILE *ofp, P7_DOMAINDEF *ddef)
{
  int i;
  fprintf(ofp, "# mocc btot etot n2sc\n");
  for (i = 0; i <= ddef->L; i++) {
    fprintf(ofp, "%d %f ", i, ddef->mocc[i]);
    fprintf(ofp, "%f ", ddef->btot[i]);
    fprintf(ofp, "%f ", ddef->etot[i]);
    fprintf(ofp, "%f ", ddef->n2sc[i]);
    fprintf(ofp, "\n");
  }
  return eslOK;
}


/* Function:  p7_domaindef_Destroy_BATH()
 * Synopsis:  Destroys a <P7_DOMAINDEF>.
 * Incept:    SRE, Fri Jan 25 13:52:46 2008 [Janelia]
 *
 * Purpose:   Destroys a <P7_DOMAINDEF>.
 */
void
p7_domaindef_Destroy_BATH(P7_DOMAINDEF *ddef)
{
  int d;
  if (ddef == NULL) return;

  if (ddef->mocc != NULL) free(ddef->mocc);
  if (ddef->btot != NULL) free(ddef->btot);
  if (ddef->etot != NULL) free(ddef->etot);
  if (ddef->n2sc != NULL) free(ddef->n2sc);

  if (ddef->dcl  != NULL) {
    for (d = 0; d < ddef->ndom; d++) {
      if (ddef->dcl[d].scores_per_pos) free(ddef->dcl[d].scores_per_pos);
      if (ddef->dcl[d].k_per_pos)      free(ddef->dcl[d].k_per_pos);
      p7_alidisplay_Destroy(ddef->dcl[d].ad);
    }
    free(ddef->dcl);
  }

  p7_spensemble_Destroy(ddef->sp);
  p7_trace_fs_Destroy(ddef->tr);
  p7_trace_fs_Destroy(ddef->gtr);
  if (ddef->trng != NULL) {
    for (d = 0; d < ddef->nsamples; d++) if (ddef->trng[d] != NULL) esl_randomness_Destroy(ddef->trng[d]);
    free(ddef->trng);
  }
  if (ddef->strs != NULL) {
    for (d = 0; d < ddef->nsamples; d++) if (ddef->strs[d] != NULL) p7_trace_fs_Destroy(ddef->strs[d]);
    free(ddef->strs);
  }
  free(ddef);
  return;
}

/*****************************************************************
 * 2. Routines inferring domain structure of a target sequence
 *****************************************************************/

/* Function:  p7_domaindef_ByPosteriorHeuristics_Frameshift_BATH()
 * Synopsis:  Define "domains" in a DNA window using posterior probs
 *            with frameshift awareness.
 *
 * Purpose:   Given a DNA window <windowsq> and frameshift model (<om_cdn5>)
 *            for which we have already calculated a Forward and
 *            Backward parsing matrices <oxf> and <oxb>; use posterior
 *            probability heuristics to determine an annotated "domain".
 *            In this context domains are simply subsequences of the DNA
 *            that have demonstrated a high probability of homology to the
 *            core model. For each domain found, score it (with null2
 *            calculations) and obtain an optimal accuracy alignment,
 *            using <fwd> and <bck> matrices as workspace for the
 *            necessary full-matrix DP calculations. Caller provides a
 *            new or reused <ddef> object to hold these results.
 *            Upon return, <ddef> contains the definitions of all the
 *            domains: their bounds, their null-corrected Forward
 *            scores, and their optimal posterior accuracy alignments.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> on allocation failure.
 */
int
p7_domaindef_ByPosteriorHeuristics_Frameshift_BATH(P7_PIPELINE *pli, ESL_SQ *windowsq, P7_CDN_OPROFILE *om_cdn5, const P7_PROFILE *gm, const P7_CDN_ALIDATA *adata, P7_BG *bg, const ESL_GENCODE *gcode)
{

  int i, j;
  int triggered;
  int start;
  int end;
  int d;
  int i2,j2;
  int last_j2;
  int nc;
  int saveL     = om_cdn5->L;     /* Save the length config of <om_cdn5>; will restore upon return */
  int status;
  P7_OMX       *oxf  = pli->oxf_fs;
  P7_OMX       *oxb  = pli->oxb_fs;
  P7_DOMAINDEF *ddef    = pli->ddef;

  if ((status = p7_domaindef_GrowTo(ddef, windowsq->n))      != eslOK) return status;          /* ddef's btot,etot,mocc now ready for seq of length n            */
  if ((status = p7_DomainDecoding_Frameshift(om_cdn5, oxf, oxb, ddef)) != eslOK) return status;  /* ddef->{btot,etot,mocc} now made.                               */

  esl_vec_FSet(ddef->n2sc, windowsq->n+1, 0.0);                                                /* ddef->n2sc null2 scores are initialized                        */
  ddef->nexpected = ddef->btot[windowsq->n];                                                   /* posterior expectation for # of domains (same as etot[windowsq->n]) */
 p7_cdn_oprofile_ReconfigUnihit(om_cdn5, saveL);

  i         = -1;
  triggered = FALSE;
  start     = FALSE;
  end       = FALSE;

  for (j = 1; j < oxf->L; j++)
  {
    if (! triggered)  // no domain start found
    {

      if       (ddef->mocc[j]  >= ddef->rt1 ) triggered = TRUE; // possible domain start found
      d = j;
    }
    else
    {
      /* Frameshift aware domain starts must be evident in all three frames */
      while(d > 1 && !start )
      {
        d--;
        if(d > 3 && ddef->mocc[d] - (ddef->btot[d] - ddef->btot[d-3]) < ddef->rt2)
        {
          d--;
          if(d > 3 && ddef->mocc[d] - (ddef->btot[d] - ddef->btot[d-3]) < ddef->rt2)
          {
            d--;
            if(d > 3 && ddef->mocc[d] - (ddef->btot[d] - ddef->btot[d-3]) < ddef->rt2)
            {
              d--;
              start = TRUE;
            }
          }
        }
      }

      i = ESL_MAX(1, d-3); // one codon wiggle room
      d = j+1;

      /* Frameshift aware domain ends must be evident in all three frames */
      while(d < oxf->L && !end)
      {
        d++;
        if(d < oxf->L && ddef->mocc[d] - (ddef->etot[d] - ddef->etot[d-3]) < ddef->rt2)
        {
          d++;
          if(d < oxf->L && ddef->mocc[d] - (ddef->etot[d] - ddef->etot[d-3]) < ddef->rt2)
          {
            d++;
            if(d < oxf->L && ddef->mocc[d] - (ddef->etot[d] - ddef->etot[d-3]) < ddef->rt2)
            {
              d++;
              end = TRUE;
            }
          }
        }
      }

      j = ESL_MIN(oxf->L, d+3); // one codon wiggle room

      if(j - i + 1 < 12) {
        i     = -1;
        triggered = FALSE;
        start     = FALSE;
        end       = FALSE;
        continue;
      }

      /* We have a region i..j to evaluate. */
      ddef->nregions++;
      if (is_multidomain_region_frameshift(ddef, i, j))
      {

        /* This region appears to contain more than one domain, so we have to
        * resolve it by cluster analysis of posterior trace samples, to define
        * one or more domain envelopes.
        */
        ddef->nclustered++;

       /* Resolve the region into domains by stochastic trace
        * clustering. Each domain's null2 comes from its own
        * posteriors when it is rescored.
        */

        /* Forward, checkpointed in 3-cell rows; a row of the frameshift
         * Forward reads the 5 rows before it */
        p7_cdn_oprofile_ReconfigMultihit(om_cdn5, saveL);
        if ((status = p7_chkomx_SetDirection(pli->chk, p7_CHK_FORWARD, 5)) != eslOK) return status;
        if ((status = p7_chkomx_GrowTo(pli->chk, om_cdn5->M, j-i+1, p7_chk_BlockRows(om_cdn5->M, j-i+1, 5, p7X_NSCELLS))) != eslOK) return status;
        status = p7_ForwardChk_Frameshift_5Codons(windowsq->dsq+i-1, j-i+1, om_cdn5, pli->chk, pli->ov5, NULL);
        if      (status == eslERANGE) nc = 0; /* forward underflow; no valid traces for this region */
        else if (status != eslOK)     return status;
        else if ((status = region_trace_ensemble_frameshift(ddef, om_cdn5, windowsq->dsq, i, j, pli->chk, pli->ov5, &nc)) != eslOK) return status;

        p7_cdn_oprofile_ReconfigUnihit(om_cdn5, saveL);

        last_j2 = 0;

        for (d = 0; d < nc; d++) {

          p7_spensemble_GetClusterCoords(ddef->sp, d, &i2, &j2, NULL, NULL, NULL);
         if (i2 <= last_j2) ddef->noverlaps++;

         /* Note that k..m coords on model are available, but
          * we're currently ignoring them.  This leads to a
          * rare clustering bug that we eventually need to fix
          * properly [xref J3/32]: two different regions in one
          * profile HMM might have hit same seq domain, and
          * when we now go to calculate an OA trace, nothing
          * constrains us to find the two different alignments
          * to the HMM; in fact, because OA is optimal, we'll
          * find one and the *same* alignment, leading to an
          * apparent duplicate alignment in the output.
          *
          * Registered as #h74, Dec 2009, after EBI finds and
          * reports it.  #h74 is worked around in p7_tophits.c
          * by hiding all but one envelope with an identical
          * alignment, in the rare event that this
          * happens. [xref J5/130].
          */
          ddef->nenvelopes++;

         i2 = ESL_MAX(1,i2); // Hacky bug fix to prevent 0 index - real fix requires changes to region_trace_ensemble_frameshift()

          ddef->nenvelopes++;
         if (rescore_isolated_domain_frameshift(ddef, pli, om_cdn5, gm, adata, windowsq, i2, j2, bg, gcode) == eslOK) last_j2 = j2;
        }

        p7_spensemble_Reuse(ddef->sp);
        p7_trace_Reuse(ddef->tr);

     } else {

      ddef->nenvelopes++;
      rescore_isolated_domain_frameshift(ddef, pli, om_cdn5, gm, adata, windowsq, i, j, bg, gcode);
    }
    i     = -1;
    triggered = FALSE;
    start     = FALSE;
    end       = FALSE;

   }
  }
  /* Restore both models to multihit mode at the window length, for the next window's decoding */
  p7_cdn_oprofile_ReconfigMultihit(om_cdn5, saveL);

  return eslOK;
}


/* Function:  p7_domaindef_ByPosteriorHeuristics_BATH()
 * Synopsis:  Define domains in a sequence using posterior probs.
 * Incept:    SRE, Sat Feb 23 08:17:44 2008 [Janelia]
 *
 * Purpose:   Given an ORF <orfsq> and model <om> for which we have
 *            already calculated a Forward and Backward parsing
 *            matrices <oxf> and <oxb>; use posterior probability
 *            heuristics to determine an annotated domain structure;
 *            and for each domain found, score it (with null2
 *            calculations) and obtain an optimal accuracy alignment.
 *            Regions that look like more than one domain are split by
 *            clustering stochastic traces sampled from a checkpointed
 *            Forward in <chk>. Each domain is scored and aligned with a
 *            checkpointed Backward in the same <chk> and an OA sweep
 *            that stores what the OA trace reads in <oat>. Caller
 *            provides a
 *            new or reused <ddef> object to hold these results.
 *            Upon return, <ddef> contains the definitions of all the
 *            domains: their bounds, their null-corrected Forward
 *            scores, and their optimal posterior accuracy alignments.
 *
 * Returns:   <eslOK> on success.
 *
 *            <eslERANGE> on numeric overflow in posterior
 *            decoding. This should not be possible for multihit
 *            models.
 */
int
p7_domaindef_ByPosteriorHeuristics_BATH(const ESL_ORF *orfsq, const ESL_SQ *windowsq, const int64_t ntsqlen, P7_OPROFILE *om, P7_PROFILE *gm, P7_OMX *oxf, P7_OMX *oxb, P7_CHKOMX *chk, P7_OATMX *oat, P7_DOMAINDEF *ddef)
{
  int i, j;
  int triggered;
  int d;
  int i2,j2;
  int last_j2;
  int nc;
  int saveL     = om->L;  /* Save the length config of <om>; will restore upon return */
  int status;

  if ((status = p7_domaindef_GrowTo(ddef, orfsq->n))      != eslOK) return status;  /* ddef's btot,etot,mocc now ready for seq of length n */
  if ((status = p7_DomainDecoding(om, oxf, oxb, ddef)) != eslOK) return status;  /* ddef->{btot,etot,mocc} now made.                    */

  ddef->nexpected = ddef->btot[orfsq->n];             /* posterior expectation for # of domains (same as etot[orfsq->n])   */

  p7_oprofile_ReconfigUnihit(om, saveL);     /* process each domain in unihit mode, regardless of om->mode     */
  i     = -1;
  triggered = FALSE;

  for (j = 1; j <= orfsq->n; j++)
  {

    if (! triggered)
    {      /* xref J2/101 for what the logic below is: */

      if       (ddef->mocc[j] - (ddef->btot[j] - ddef->btot[j-1]) <  ddef->rt2) i = j;
      else if  (i == -1)                                                        i = j;
      if       (ddef->mocc[j]                                     >= ddef->rt1) triggered = TRUE;
    }
    else if (ddef->mocc[j] - (ddef->etot[j] - ddef->etot[j-1])  <  ddef->rt2)
    {
        /* We have a region i..j to evaluate. */
        ddef->nregions++;

        if (is_multidomain_region(ddef, i, j))
        {
        /* This region appears to contain more than one domain, so we have to
             * resolve it by cluster analysis of posterior trace samples, to define
             * one or more domain envelopes.
             */
            ddef->nclustered++;

            /* Resolve the region into domains by stochastic trace
             * clustering. Each domain's null2 comes from its own
             * posteriors when it is rescored.
             */
            /* the checkpointed matrix, turned around for the Forward the
             * traces are sampled from; it is turned back for rescoring */
            p7_oprofile_ReconfigMultihit(om, saveL);
            if ((status = p7_chkomx_SetDirection(chk, p7_CHK_FORWARD, 1)) != eslOK) return status;
            if ((status = p7_chkomx_GrowTo(chk, om->M, j-i+1, p7_chk_BlockRows(om->M, j-i+1, 1, p7X_NSCELLS))) != eslOK) return status;
            status = p7_ForwardChk(orfsq->dsq+i-1, j-i+1, om, chk, NULL);
            if      (status == eslERANGE) nc = 0;   /* Forward overflow; no valid traces for this region */
            else if (status != eslOK)     return status;
            else if ((status = region_trace_ensemble(ddef, om, orfsq->dsq, i, j, chk, &nc)) != eslOK) return status;
            p7_oprofile_ReconfigUnihit(om, saveL);
            if ((status = p7_chkomx_SetDirection(chk, p7_CHK_BACKWARD, 1)) != eslOK) return status;

            last_j2 = 0;
            if(nc == 0) ddef->nenvelopes++;
            for (d = 0; d < nc; d++) {
              p7_spensemble_GetClusterCoords(ddef->sp, d, &i2, &j2, NULL, NULL, NULL);
              if (i2 <= last_j2) ddef->noverlaps++;

              /* Note that k..m coords on model are available, but
                 * we're currently ignoring them.  This leads to a
                 * rare clustering bug that we eventually need to fix
                 * properly [xref J3/32]: two different regions in one
                 * profile HMM might have hit same seq domain, and
                 * when we now go to calculate an OA trace, nothing
                 * constrains us to find the two different alignments
                 * to the HMM; in fact, because OA is optimal, we'll
                 * find one and the *same* alignment, leading to an
                 * apparent duplicate alignment in the output.
                 *
                 * Registered as #h74, Dec 2009, after EBI finds and
                 * reports it.  #h74 is worked around in p7_tophits.c
                 * by hiding all but one envelope with an identical
                 * alignment, in the rare event that this
                 * happens. [xref J5/130].
              */
              ddef->nenvelopes++;
              if (rescore_isolated_domain_bath(ddef, om, gm, orfsq, windowsq, ntsqlen, chk, oat, i2, j2) == eslOK)
              last_j2 = j2;
          }
            p7_spensemble_Reuse(ddef->sp);
            p7_trace_Reuse(ddef->tr);
        }
        else
        {

            /* The region looks simple, single domain; convert the region to an envelope. */
            ddef->nenvelopes++;
            rescore_isolated_domain_bath(ddef, om, gm, orfsq, windowsq, ntsqlen, chk, oat, i, j);
        }
        i     = -1;
        triggered = FALSE;
    }

  }

  /* Restore model to multihit mode, and to its original length model */
  p7_oprofile_ReconfigMultihit(om, saveL);
  return eslOK;
}

/*****************************************************************
 * 3. Internal routines
 *****************************************************************/

/* is_multidomain_region()
 * SRE, Fri Feb  8 11:35:04 2008 [Janelia]
 *
 * This defines the trigger for when we need to hand a "region" off to
 * a deeper analysis (using stochastic tracebacks and clustering)
 * because there's reason to suspect it may encompass two or more
 * domains.
 *
 * The criterion is to find the split point z at which the expected
 * number of E occurrences preceding B occurrences is maximized, and
 * if that number is greater than the heuristic threshold <ddef->rt3>,
 * then return TRUE. In other words, we're checking to see if there's
 * any point in the region at which it looks like an E was followed by
 * a B, as expected for a multidomain interpretation of the region.
 *
 * More precisely: return TRUE if  \max_z [ \min (B(z), E(z)) ]  >= rt3
 * where
 *   E(z) = expected number of E states occurring in region before z is emitted
 *        = \sum_{y=i}^{z} eocc[y]  =  etot[z] - etot[i-1]
 *   B(z) = expected number of B states occurring in region after z is emitted
 *        = \sum_{y=z}^{j} bocc[y]  =  btot[j] - btot[z-1]
 *
 *
 * Because this relies on the <ddef->etot> and <ddef->btot> arrays,
 * <p7_DomainDecoding()> needs to have been called first.
 *
 * Xref:    J2/101.
 */
static int
is_multidomain_region(P7_DOMAINDEF *ddef, int i, int j)
{
  int   z;
  float max;
  float expected_n;
  max = -1.0;
  for (z = i; z <= j; z++)
    {
      expected_n = ESL_MIN( (ddef->etot[z] - ddef->etot[i-1]), (ddef->btot[j] - ddef->btot[z-1]) );
      max        = ESL_MAX(max, expected_n);
    }
  return ( (max >= ddef->rt3) ? TRUE : FALSE);
}

/* is_multidomain_region_frameshift()
 *
 * This function is supposed to define the trigger for when we need
 * to hand a "region" of a DNA window off to a deeper analysis (using
 * stochastic tracebacks and clustering) because there's reason to
 * suspect it may encompass two or more separate homologous regions.
 *
 * The criterion is to find the split point z at which the expected
 * number of E occurrences preceding B occurrences is maximized, and
 * if that number is greater than the heuristic threshold <ddef->rt3>,
 * then return TRUE. In other words, we're checking to see if there's
 * any point in the region at which it looks like an E was followed by
 * a B, as expected for a "multidomain" interpretation of the region.
 *
 * More precisely: return TRUE if  \max_z [ \min (B(z), E(z)) ]  >= rt3
 * where
 *   E(z) = expected number of E states occurring in region before z is emitted
 *        = \sum_{y=i}^{z} eocc[y]  =  etot[z] - etot[i-1]
 *   B(z) = expected number of B states occurring in region after z is emitted
 *        = \sum_{y=z}^{j} bocc[y]  =  btot[j] - btot[z-1]
 *
 *
 * Because this relies on the <ddef->etot> and <ddef->btot> arrays,
 * <p7_DomainDecoding_Frameshift()> needs to have been called first.
 *
 * Xref:    J2/101.
 */
static int
is_multidomain_region_frameshift(P7_DOMAINDEF *ddef, int i, int j)
{
  int   z,f;
  float max;
  float expected_n;
  max = -1.0;

  f = (j-i+1) % 3;

  for (z = i+2; z <= j-f; z+=3)
    {
      expected_n = ESL_MIN( (ddef->etot[z] - ddef->etot[i-1]), (ddef->btot[j-f] - ddef->btot[z-3]) );
      max        = ESL_MAX(max, expected_n);
  }

  f = (j-i) % 3;
  for (z = i+3; z <= j-f; z+=3)
    {
      expected_n = ESL_MIN( (ddef->etot[z] - ddef->etot[i]), (ddef->btot[j-f] - ddef->btot[z-3]) );
      max        = ESL_MAX(max, expected_n);
   }
  f = (j-i-1) % 3;

  for (z = i+4; z <= j-f; z+=3)
    {
      expected_n = ESL_MIN( (ddef->etot[z] - ddef->etot[i+1]), (ddef->btot[j-f] - ddef->btot[z-3]) );
      max        = ESL_MAX(max, expected_n);
  }

 return ( (max >= ddef->rt3) ? TRUE : FALSE);
}


/* region_trace_ensemble()
 * SRE, Fri Feb  8 11:49:44 2008 [Janelia]
 *
 * Here, we've decided that region <ireg>..<jreg> in sequence <dsq> might be
 * composed of more than one domain, and we're going to use clustering
 * of a posterior ensemble of stochastic tracebacks to sort it out.
 *
 * Caller provides a checkpointed Forward matrix in <cx>, filled by
 * p7_ForwardChk() for the sequence region <dsq+ireg-1>, length
 * <jreg-ireg+1>, for the model <om> configured in multihit mode with
 * its target length distribution set to the total length of <dsq>:
 * i.e., the same model configuration used to score the complete
 * sequence (if it weren't multihit, we wouldn't be worried about
 * multiple domains). The <ddef->nsamples> traces are sampled together
 * by p7_StochasticTraceChk(), each with its own random number
 * generator seeded from <ddef->r>; on return <cx> has block 0 loaded.
 *
 * Caller provides <ddef>, which defines heuristic parameters that
 * control the clustering, and provides working space for the
 * calculation and the answers. The <ddef->sp> object must have been
 * reused (i.e., it needs to be fresh; we're going to use it here);
 * the caller needs to Reuse() it specifically, because it can't just
 * Reuse() the whole <ddef>, when it's in the process of analyzing
 * regions.
 *
 * Upon return, <*ret_nc> contains the number of clusters that were
 * defined.
 *
 * The caller can retrieve info on each cluster by calling
 * <p7_spensemble_GetClusterCoords(ddef->sp...)> on the
 * <P7_SPENSEMBLE> object in <ddef>.
 *
 * Other information on what's happened in working memory:
 *
 * <ddef->sp> gets filled in, and upon return, it's holding the answers
 *    (the cluster definitions). When the caller is done retrieving those
 *    answers, it needs to <p7_spensemble_Reuse()> it before calling
 *    <region_trace_ensemble()> again.
 *
 * <ddef->trng> and <ddef->strs> are used as working memory for the
 *    random number generators and the sampled traces.
 */
static int
region_trace_ensemble(P7_DOMAINDEF *ddef, const P7_OPROFILE *om, const ESL_DSQ *dsq, int ireg, int jreg,
          P7_CHKOMX *cx, int *ret_nc)
{
  int    Lr  = jreg-ireg+1;
  int    t, d, d2;
  int    nov, n;
  int    nc;
  int    status;

  /* By default, we make results reproducible by forcing a reset of
   * the RNG to its originally seeded state.
   */
  if (ddef->do_reseeding)
    esl_randomness_Init(ddef->r, esl_randomness_GetSeed(ddef->r));

  /* Collect an ensemble of sampled traces, each with its own generator
   * seeded from <ddef->r>, all sampled together from the checkpointed
   * Forward matrix */
  for (t = 0; t < ddef->nsamples; t++)
    esl_randomness_Init(ddef->trng[t], 1 + esl_rnd_Roll(ddef->r, 2147483646));
  if ((status = p7_StochasticTraceChk(ddef->trng, ddef->nsamples, dsq+ireg-1, Lr, om, cx, ddef->strs)) != eslOK) return status;

  for (t = 0; t < ddef->nsamples; t++)
    {
      p7_trace_Index(ddef->strs[t]);
      for (d = 0; d < ddef->strs[t]->ndom; d++)
        p7_spensemble_Add(ddef->sp, t, ddef->strs[t]->sqfrom[d]+ireg-1, ddef->strs[t]->sqto[d]+ireg-1, ddef->strs[t]->hmmfrom[d], ddef->strs[t]->hmmto[d]);
      p7_trace_Reuse(ddef->strs[t]);
    }

/* Cluster the ensemble of traces to break region into envelopes. */
  p7_spensemble_Cluster(ddef->sp, ddef->min_overlap, ddef->of_smaller, ddef->max_diagdiff, ddef->min_posterior, ddef->min_endpointp, &nc);

  /* A little hacky now. Remove "dominated" domains relative to seq coords. */
  for (d = 0; d < nc; d++)
    ddef->sp->assignment[d] = 0; /* overload <assignment> to flag that a domain is dominated */

  /* who dominates who? (by post prob) */
  for (d = 0; d < nc; d++)
    {
      for (d2 = d+1; d2 < nc; d2++)
  {
    nov = ESL_MIN(ddef->sp->sigc[d].j, ddef->sp->sigc[d2].j) - ESL_MAX(ddef->sp->sigc[d].i, ddef->sp->sigc[d2].i) + 1;
    if (nov == 0) break;
    n   = ESL_MIN(ddef->sp->sigc[d].j - ddef->sp->sigc[d].i + 1,  ddef->sp->sigc[d2].j - ddef->sp->sigc[d2].i + 1);
    if ((float) nov / (float) n >= 0.8) /* overlap */
      {
        if (ddef->sp->sigc[d].prob > ddef->sp->sigc[d2].prob) ddef->sp->assignment[d2] = 1;
        else                                                  ddef->sp->assignment[d]  = 1;
      }
  }
    }

  /* shrink the sigc list, removing dominated domains */
  d = 0;
  for (d2 = 0; d2 < nc; d2++)
    {
      if (ddef->sp->assignment[d2]) continue; /* skip domain d2, it's dominated. */
      if (d != d2) memcpy(ddef->sp->sigc + d, ddef->sp->sigc + d2, sizeof(struct p7_spcoord_s));
      d++;
    }
  ddef->sp->nc = d;
  *ret_nc = d;
  return eslOK;
}

/* region_trace_ensemble_frameshift() - BATH
 *
 * Here, we've decided that region <ireg>..<jreg> in dna window <dsq>
 * might be composed of more than one homologous region or domain, and
 * we're going to use clustering of a posterior ensemble of stochastic
 * tracebacks to sort it out.
 *
 * Caller provides a checkpointed Forward matrix <cx> filled by
 * <p7_ForwardChk_Frameshift_5Codons()> for the sequence region <dsq+ireg-1>,
 * length <jreg-ireg+1>, with <ov> as workspace, for the model <om_cdn5>
 * configured in multihit mode with its target length distribution
 * set to the total length of <dsq>: i.e., the same model
 * configuration used to score the complete sequence (if it weren't
 * multihit, we wouldn't be worried about multiple domains).
 *
 * Caller provides <ddef>, which defines heuristic parameters that
 * control the clustering, and provides working space for the
 * calculation and the answers. The <ddef->sp> object must have been
 * reused (i.e., it needs to be fresh; we're going to use it here);
 * the caller needs to Reuse() it specifically, because it can't just
 * Reuse() the whole <ddef>, when it's in the process of analyzing
 * regions.
 *
 * Upon return, <*ret_nc> contains the number of clusters that were
 * defined.
 *
 * The caller can retrieve info on each cluster by calling
 * <p7_spensemble_GetClusterCoords(ddef->sp...)> on the
 * <P7_SPENSEMBLE> object in <ddef>.
 *
 * Other information on what's happened in working memory:
 *
 * <ddef->sp> gets filled in, and upon return, it's holding the answers
 *    (the cluster definitions). When the caller is done retrieving those
 *    answers, it needs to <p7_spensemble_Reuse()> it before calling
 *    <region_trace_ensemble_frameshift()> again.
 *
 * <ddef->trng> and <ddef->strs> are used as working memory for the
 *    random number generators and the sampled traces.
 */
static int
region_trace_ensemble_frameshift(P7_DOMAINDEF *ddef, const P7_CDN_OPROFILE *om_cdn5, const ESL_DSQ *dsq, int ireg, int jreg, P7_CHKOMX *cx, P7_OIVX *ov, int *ret_nc)
{
  int    Lr  = jreg-ireg+1;
  int    t, d, d2;
  int    nov, n;
  int    nc;
  int    status;

  /* By default, we make results reproducible by forcing a reset of
   * the RNG to its originally seeded state.
   */
  if (ddef->do_reseeding)
    esl_randomness_Init(ddef->r, esl_randomness_GetSeed(ddef->r));
  /* Collect an ensemble of sampled traces, each with its own generator
   * seeded from <ddef->r>, all sampled together from the checkpointed
   * Forward matrix */
  for (t = 0; t < ddef->nsamples; t++)
    esl_randomness_Init(ddef->trng[t], 1 + esl_rnd_Roll(ddef->r, 2147483646));
  if ((status = p7_StochasticTraceChk_Frameshift(ddef->trng, ddef->nsamples, dsq+ireg-1, Lr, om_cdn5, cx, ov, ddef->strs)) != eslOK) return status;

  for (t = 0; t < ddef->nsamples; t++)
    {
      p7_trace_fs_Index(ddef->strs[t]);
      for (d = 0; d < ddef->strs[t]->ndom; d++)
        p7_spensemble_Add(ddef->sp, t, ddef->strs[t]->sqfrom[d]+ireg-1, ddef->strs[t]->sqto[d]+ireg-1, ddef->strs[t]->hmmfrom[d], ddef->strs[t]->hmmto[d]);
      p7_trace_Reuse(ddef->strs[t]);
    }

  /* Cluster the ensemble of traces to break region into envelopes. */
  p7_spensemble_fs_Cluster(ddef->sp, ddef->min_overlap, ddef->of_smaller, ddef->max_diagdiff, ddef->min_posterior, ddef->min_endpointp, &nc);

  /* A little hacky now. Remove "dominated" domains relative to seq coords. */
  for (d = 0; d < nc; d++)
    ddef->sp->assignment[d] = 0; /* overload <assignment> to flag that a domain is dominated */

  /* who dominates who? (by post prob) */
  for (d = 0; d < nc; d++)
  {
    for (d2 = d+1; d2 < nc; d2++)
    {
    nov = ESL_MIN(ddef->sp->sigc[d].j, ddef->sp->sigc[d2].j) - ESL_MAX(ddef->sp->sigc[d].i, ddef->sp->sigc[d2].i) + 1;
    if (nov == 0) break;
    n   = ESL_MIN(ddef->sp->sigc[d].j - ddef->sp->sigc[d].i + 1,  ddef->sp->sigc[d2].j - ddef->sp->sigc[d2].i + 1);
    if ((float) nov / (float) n >= 0.8) /* overlap */
      {
        if (ddef->sp->sigc[d].prob > ddef->sp->sigc[d2].prob) ddef->sp->assignment[d2] = 1;
        else                                                  ddef->sp->assignment[d]  = 1;
      }
    }
  }

  /* shrink the sigc list, removing dominated domains */
  d = 0;

  for (d2 = 0; d2 < nc; d2++)
    {
      if (ddef->sp->assignment[d2]) continue; /* skip domain d2, it's dominated. */
      if (d != d2) memcpy(ddef->sp->sigc + d, ddef->sp->sigc + d2, sizeof(struct p7_spcoord_s));
      d++;
    }
  ddef->sp->nc = d;

  *ret_nc = d;
  return eslOK;
}



 /* rescore_isolated_domain_frameshift()
 *
 * We have isolated a single domain's envelope from <i>..<j> in DNA
 * window <windowsq>, and now we want to score it in isolation and
 * obtain an alignment display for it.
 *
 * The caller provides model <om_cdn5> configured in unilocal mode; by
 * using unilocal (as opposed to multilocal), we're going to force the
 * identification of a single domain in this envelope now.
 *
 * The alignment is an optimal accuracy alignment (sensu IH Holmes),
 * also obtained in unilocal mode.
 *
 * The Backward is filled into the pipeline's checkpointed matrix
 * <pli->chk>, with 5 saved rows; domains whose Backward score is
 * already above the reporting threshold are dropped there. Then one
 * sweep through the rows computes the Forward, posterior and OA rows
 * and null2, and stores what the OA trace reads in <pli->oat_fs>.
 *
 * The caller also provides a <P7_DOMAINDEF> object (ddef)
 * which is (efficiently, we trust) managing any necessary temporary
 * working space and heuristic thresholds.
 *
 * Returns <eslOK> if a domain was successfully identified, scored,
 * and aligned in the envelope; if so, the relevant information is
 * registered in <ddef>, in <ddef->dcl>.
 *
 * Throws:    <eslEMEM> on allocation failure.
 *
 */
static int
rescore_isolated_domain_frameshift(P7_DOMAINDEF *ddef, P7_PIPELINE *pli, P7_CDN_OPROFILE *om_cdn5, const P7_PROFILE *gm, const P7_CDN_ALIDATA *adata, ESL_SQ *windowsq, int i, int j, P7_BG *bg, const ESL_GENCODE *gcode)
{

  P7_DOMAIN *dom           = NULL;
  P7_CHKOMX *cx            = pli->chk;
  int            Ld            = j-i+1;
  int            z1, z2;
  float          domcorrection = 0.0;
  float          envsc, bcksc, oasc;
  float          nullsc, seqscore;
  double         P;
  int            codon_idx;
  int            z;
  int            pos;
  float          null2[p7_MAXCODE];
  int            status;
  int            t, u, v, w, x;

  if (om_cdn5->codon_lengths != 5) ESL_XEXCEPTION(eslEINVAL, "proflie not allocated for 5 codon lengths");

  if (Ld < 15) return eslOK;

  p7_bg_SetLength(bg, Ld/3);
  p7_bg_fs_NullOne(bg, windowsq->dsq+i-1, Ld/3, &nullsc);

  /* Backward, checkpointed; a row of the frameshift Backward reads the 5 rows after it */
  p7_cdn_oprofile_ReconfigLength(om_cdn5, Ld/3);
  if ((status = p7_chkomx_SetDirection(cx, p7_CHK_BACKWARD, 5)) != eslOK) goto ERROR;
  if ((status = p7_chkomx_GrowTo(cx, om_cdn5->M, Ld, p7_chk_BlockRows(om_cdn5->M, Ld, 5, p7X_NSCELLS))) != eslOK) goto ERROR;
  status = p7_BackwardChk_Frameshift_5Codons(windowsq->dsq+i-1, Ld, om_cdn5, cx, pli->ov5, &bcksc);
  if (status == eslERANGE) return eslOK;   /* Backward score underflow */
  if (status != eslOK) ESL_XEXCEPTION(status, "backward frameshift failed");

  seqscore = (bcksc-nullsc) / eslCONST_LOG2;
  P = esl_exp_surv(seqscore,  om_cdn5->evparam[p7_FTAUFS5],  om_cdn5->evparam[p7_FLAMBDA]);

  /* DNA windows often contain one true positive domain and one or more low
   * scoring false positive domain(s).  Use the current residue count to
   * throw away any domains already below the reporting threshold before
   * we do any further calculations */

  pli->Z = (float)pli->nres / (float)(gm->max_length*3);  /* nres counts nucleotides, as in p7_tophits_ComputeEvalues_BATH() */
  if (pli->inc_by_E  && P * pli->Z > pli->E) return eslOK;

  /* Forward score, null2 and the optimal accuracy alignment */
  status = p7_OptimalAccuracySweep_Frameshift(windowsq->dsq+i-1, Ld, om_cdn5, cx, pli->ov5, pli->oat_fs, null2, &envsc, &oasc);
  if (status == eslERANGE) return eslFAIL;   /* rare: Forward score or posterior out of range; domain treated as garbage */
  if (status != eslOK) goto ERROR;

  if ((status = p7_OATraceSweep_Frameshift(om_cdn5, pli->oat_fs, ddef->tr)) != eslOK) goto ERROR;

  /* hack the trace's sq coords to be correct w.r.t. original dsq */
  for (z = 0; z < ddef->tr->N; z++)
    if (ddef->tr->i[z] >= 0) ddef->tr->i[z] += i-1;

  p7_trace_fs_Index(ddef->tr);

  /* get ptr to next empty domain structure in domaindef's results */
  if (ddef->ndom == ddef->nalloc) {
    ESL_REALLOC(ddef->dcl, sizeof(P7_DOMAIN) * (ddef->nalloc*2));
    ddef->nalloc *= 2;
  }

  dom = &(ddef->dcl[ddef->ndom]);
  dom->ad             = NULL;
  dom->scores_per_pos = NULL;
  dom->k_per_pos      = NULL;
  dom->aliscore       = 0.0;
  dom->exonsc         = 0.0;

  p7_pli_computeAliScores_Frameshift_BATH(dom, ddef->tr, windowsq, gm, adata);

  if(dom->aliscore < 0.0) { /* rare: domain is assumed to be repetitive garbage */
    free(dom->scores_per_pos);
    free(dom->k_per_pos);
    dom->scores_per_pos = NULL;
    dom->k_per_pos = NULL;
    p7_trace_Reuse(ddef->tr);
    return eslFAIL;
  }

  t = u = v = w = x = -1;
  z = 0;
  pos = i;

  while(pos <= j)
  {
    if(windowsq->dsq[pos] < p7P_MAXNUC) x = windowsq->dsq[pos];
        else                                x = p7P_MAXCODONS5;

    switch (ddef->tr->st[z]) {
      case p7T_N:
      case p7T_C:
      case p7T_J:  ddef->n2sc[pos]  = 0.0;
                   if(ddef->tr->i[z] == pos && pos > i+1) pos++;
                   z++;   break;
      case p7T_X:
      case p7T_S:
      case p7T_B:
      case p7T_E:
      case p7T_T:
      case p7T_D:  z++;   break;
      case p7T_M:  if(ddef->tr->i[z] == pos)
                   {
                     if(ddef->tr->c[z] == 1)      { codon_idx = p7P_CODON1_FS5(x);             codon_idx = p7P_MINIDX(codon_idx, p7P_DEGEN5_QC2); }
                     else if(ddef->tr->c[z] == 2) { codon_idx = p7P_CODON2_FS5(w, x);          codon_idx = p7P_MINIDX(codon_idx, p7P_DEGEN5_QC1); }
                     else if(ddef->tr->c[z] == 3) { codon_idx = p7P_CODON3_FS5(v, w, x);       codon_idx = p7P_MINIDX(codon_idx, p7P_DEGEN5_C); }
                     else if(ddef->tr->c[z] == 4) { codon_idx = p7P_CODON4_FS5(u, v, w, x);    codon_idx = p7P_MINIDX(codon_idx, p7P_DEGEN5_QC1); }
                     else if(ddef->tr->c[z] == 5) { codon_idx = p7P_CODON5_FS5(t, u, v, w, x); codon_idx = p7P_MINIDX(codon_idx, p7P_DEGEN5_QC2); }
                     ddef->n2sc[pos]  = logf(null2[p7P_AMINO(adata, ddef->tr->k[z], codon_idx)]);

                     if(ddef->n2sc[pos] == -eslINFINITY) ddef->n2sc[pos] = 0.0; // work around for stop codons
                     z++;
                   }
                   else
                     ddef->n2sc[pos]  = 0.0;
                   pos++; break;
      case p7T_I:  if(ddef->tr->i[z] == pos)
                   {
                     codon_idx = p7P_CODON3_FS5(v, w, x);
                     codon_idx = p7P_MINIDX(codon_idx, p7P_DEGEN5_C);
                     ddef->n2sc[pos]  = logf(null2[p7P_AMINO(adata, ddef->tr->k[z], codon_idx)]);
                     if(ddef->n2sc[pos] == -eslINFINITY) ddef->n2sc[pos] = 0.0; // work around for stop codons
                     z++;
                   }
                   else
                      ddef->n2sc[pos]  = 0.0;
                   pos++;  break;
    }
    t = u;
    u = v;
    v = w;
    w = x;
  }


  for (pos = i; pos <= j; pos++)
    domcorrection   += ddef->n2sc[pos];         /* domcorrection is in units of NATS */

  dom->domcorrection = ESL_MAX(0., domcorrection); /* in units of NATS */

  for (z1 = 0;             z1 < ddef->tr->N; z1++) if (ddef->tr->st[z1] == p7T_M) break;
  for (z2 = ddef->tr->N-1; z2 >= 0 ;         z2--) if (ddef->tr->st[z2] == p7T_M) break;

  if(windowsq->start < windowsq->end)
  {
    dom->iali          = ddef->tr->i[z1] - (ddef->tr->c[z1] - 1);
    dom->jali          = ddef->tr->i[z2];
    dom->ienv          = i;
    dom->jenv          = j;
  }
  else
  {
    dom->iali          = ddef->tr->i[z2] - (ddef->tr->c[z1] - 1);
    dom->jali          = ddef->tr->i[z1];
    dom->ienv          = j;
    dom->jenv          = i;
  }
  dom->ihmm          = ddef->tr->k[z1];
  dom->jhmm          = ddef->tr->k[z2];

  dom->envsc         = envsc;         /* in units of NATS */
  dom->oasc          = oasc;        /* in units of expected # of correctly aligned residues */
  dom->dombias       = 0.0; /* gets set later, using bg->omega and dombias */
  dom->bitscore      = 0.0; /* gets set later by caller, using envsc, null score, and dombias */
  dom->lnP           = 0.0; /* gets set later by caller, using bitscore */
  dom->is_reported   = FALSE; /* gets set later by caller */
  dom->is_included   = FALSE; /* gets set later by caller */
  dom->tr            = p7_trace_fs_Clone(ddef->tr);

  free(dom->scores_per_pos);
  free(dom->k_per_pos);
  dom->scores_per_pos = NULL;
  dom->k_per_pos = NULL;

  ddef->ndom++;
  p7_trace_Reuse(ddef->tr);
  return eslOK;

 ERROR:
  p7_trace_Reuse(ddef->tr);
  return status;
}

/* rescore_isolated_domain_bath()
 *
 * We have isolated a single domain's envelope from <i>..<j> in
 * translated ORF sequence <orfsq>, and now we want to score it
 * in isolation and map it back to the DNA window to obtain an
 * alignment display for it.
 *
 * The caller provides model <om> configured in unilocal mode; by
 * using unilocal (as opposed to multilocal), we're going to force the
 * identification of a single domain in this envelope now. Model <gm>
 * is also provided for use in creating the alignment
 * display.
 *
 * The alignment is an optimal accuracy alignment (sensu IH Holmes),
 * also obtained in unilocal mode.
 *
 * The caller provides a checkpointed Backward matrix <cx> and the OA
 * trace storage <ox>. The Backward is filled into <cx>, then one sweep
 * through the rows computes the Forward, posterior and OA rows and
 * null2, and stores what the OA trace reads in <ox>. With --splice
 * (<ddef->splice>), the alignment is also scored as an exon is scored
 * in p7_splice_ScoreExons(): its path score <dom->aliscore> plus the
 * local entry and the N->B and C->T costs for the alignment length;
 * the caller turns <dom->exonsc> into a Viterbi P-value. The caller
 * also provides a <P7_DOMAINDEF> object (ddef) which is (efficiently,
 * we trust) managing any necessary temporary working space and
 * heuristic thresholds.
 *
 * Returns <eslOK> if a domain was successfully identified, scored,
 * and aligned in the envelope; if so, the per-domain information is
 * registered in <ddef>, in <ddef->dcl>.
 *
 * Returns <eslFAIL> if domain is not successfully identified.  This
 * is rare; one way it can happen is if posterior decoding calculation
 * overflows, which can occur on highly repetitive sequence
 * {J3/119-121}. Beware: as a result, it is possible to have
 * <ddef->ndom = 0>, for nonzero region(s)/envelope(s). See {iss131}.
 *
 */
static int
rescore_isolated_domain_bath(P7_DOMAINDEF *ddef, P7_OPROFILE *om, P7_PROFILE *gm, const ESL_ORF *orfsq, const ESL_SQ *windowsq, const int64_t ntsqlen, P7_CHKOMX *cx, P7_OATMX *ox, int i, int j)
{

  P7_DOMAIN *dom           = NULL;
  int        Ld            = j-i+1;
  float      domcorrection = 0.0;
  float      envsc, oasc;
  int        z;
  int        z1, z2;
  int        Le;
  int        pos;
  float      null2[p7_MAXCODE];
  int        status;

  p7_oprofile_ReconfigLength(om, Ld);
  if ((status = p7_chkomx_SetDirection(cx, p7_CHK_BACKWARD, 1)) != eslOK) return status;
  if ((status = p7_chkomx_GrowTo(cx, om->M, Ld, p7_chk_BlockRows(om->M, Ld, 1, p7X_NSCELLS))) != eslOK) return status;

  /* rare: numeric overflow in Backward or the posteriors; domain is assumed to be repetitive garbage [J3/119-121] */
  status = p7_BackwardChk(orfsq->dsq + i-1, Ld, om, cx, NULL);
  if (status == eslERANGE) return eslFAIL;
  if (status != eslOK)     return status;

  /* Forward score, null2 and the optimal accuracy alignment */
  status = p7_OptimalAccuracySweep(orfsq->dsq + i-1, Ld, om, cx, ox, null2, &envsc, &oasc);
  if (status == eslERANGE) return eslFAIL;
  if (status != eslOK)     return status;

  if ((status = p7_OATraceSweep(om, ox, ddef->tr)) != eslOK) return status;   /* <tr>'s seq coords are offset by i-1, rel to orig dsq */

  /* hack the trace's sq coords to be correct w.r.t. original dsq */
  for (z = 0; z < ddef->tr->N; z++)
    if (ddef->tr->i[z] > 0) ddef->tr->i[z] += i-1;

  /*Index before converting to get ORF coords used in alignment creation */
  p7_trace_Index(ddef->tr);

  /* get ptr to next empty domain structure in domaindef's results */
  if (ddef->ndom == ddef->nalloc) {
    ESL_REALLOC(ddef->dcl, sizeof(P7_DOMAIN) * (ddef->nalloc*2));
    ddef->nalloc *= 2;
  }

  /*Index before converting to get ORF start coords */
  p7_trace_Index(ddef->tr);

  dom = &(ddef->dcl[ddef->ndom]);
  dom->ad             = NULL;
  dom->scores_per_pos = NULL;
  dom->k_per_pos      = NULL;
  dom->aliscore       = 0.0;
  dom->exonsc         = 0.0;

  /* score while <tr> is still in amino-acid coordinates against <orfsq>,
   * as p7_OATrace() built it */
  p7_pli_computeAliScores_BATH(dom, ddef->tr, orfsq, gm);

  /* With --splice, score the alignment as p7_splice_ScoreExons() scores
   * an exon: its path score plus the local entry at its first model
   * position and the N->B and C->T costs for its own length */
  if (ddef->splice && dom->per_pos_len > 0) {
    for (z1 = 0;             z1 < ddef->tr->N; z1++) if (ddef->tr->st[z1] == p7T_M) break;
    for (z2 = ddef->tr->N-1; z2 >= 0 ;         z2--) if (ddef->tr->st[z2] == p7T_M) break;
    Le = ddef->tr->i[z2] - ddef->tr->i[z1] + 1;

    dom->exonsc  = dom->aliscore + p7P_TSC(gm, dom->k_per_pos[0]-1, p7P_BM);
    dom->exonsc += 2 * log(2.0 / ((float) Le + 2.0));
  }

  if(dom->aliscore < 0.0) { /* rare: domain is assumed to be repetitive garbage */
    free(dom->scores_per_pos);
    free(dom->k_per_pos);
    dom->scores_per_pos = NULL;
    dom->k_per_pos = NULL;
    p7_trace_Reuse(ddef->tr);
    return eslFAIL;
  }

  if(orfsq->start < orfsq->end)
    p7_trace_fs_Convert(ddef->tr, orfsq->start, windowsq->start);
  else
    p7_trace_fs_Convert(ddef->tr, ntsqlen - orfsq->start + 1, windowsq->start);

  /* null2 by expectation, from this envelope's posteriors */
  for (pos = i; pos <= j; pos++)
    domcorrection   += logf(null2[orfsq->dsq[pos]]);
  dom->domcorrection = ESL_MAX(0.0, domcorrection); /* in units of NATS */

  /* Use trace to find start and end positions */
  for (z1 = 0;             z1 < ddef->tr->N; z1++) if (ddef->tr->st[z1] == p7T_M) break;
  for (z2 = ddef->tr->N-1; z2 >= 0 ;         z2--) if (ddef->tr->st[z2] == p7T_M) break;

  dom->ihmm          = ddef->tr->k[z1];
  dom->jhmm          = ddef->tr->k[z2];
  if(windowsq->start < windowsq->end) {
    dom->iali        = ddef->tr->i[z1] - (ddef->tr->c[z1] - 1);
    dom->jali        = ddef->tr->i[z2];
  }
  else {
    dom->iali        = ddef->tr->i[z2] - (ddef->tr->c[z1] - 1);
    dom->jali        = ddef->tr->i[z1];
  }
  dom->ienv          = i;
  dom->jenv          = j;

  dom->envsc         = envsc;         /* in units of NATS */
  dom->oasc          = oasc;          /* in units of expected # of correctly aligned residues */
  dom->dombias       = 0.0;           /* gets set later, using bg->omega and dombias */
  dom->bitscore      = 0.0;           /* gets set later by caller, using envsc, null score, and dombias */
  dom->lnP           = 0.0;           /* gets set later by caller, using bitscore */
  dom->is_reported   = FALSE;         /* gets set later by caller */
  dom->is_included   = FALSE;         /* gets set later by caller */
  dom->tr            = p7_trace_fs_Clone(ddef->tr);

  if(!ddef->splice) {
    free(dom->scores_per_pos);
    free(dom->k_per_pos);
    dom->scores_per_pos = NULL;
    dom->k_per_pos = NULL;
  }

  ddef->ndom++;
  p7_trace_Reuse(ddef->tr);

  return eslOK;

 ERROR:
  p7_trace_Reuse(ddef->tr);
  return status;
}





