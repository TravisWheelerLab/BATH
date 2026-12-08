/* The batch search: many queries searched in one pass over the target.
 *
 * The queries are searched a batch at a time (--qbatch, default 250), and the
 * target is read and translated once per batch. With worker threads (--cpu),
 * the main thread reads the target and writes the results while the workers
 * build profiles, translate, search, merge and splice.
 *
 * Contents:
 *   1. The P7_BATCH Object
 *   2. Reading Queries
 *   3. Slots, Lanes and Workers
 *   4. Tasks
 *   5. Worker Threads
 *   6. The Pass Over the Target
 *   7. The Search
 *
 * Terms used in this file:
 *
 *   target        the DNA sequence database.
 *
 *   query         one profile HMM searched against the target.
 *
 *   batch         the queries searched together: up to --qbatch of them, or
 *                 all of them with --qbatch all. A target read from stdin
 *                 can't be rewound, so all its queries must fit in one batch.
 *
 *   pass          one read of the target from start to end, for one batch.
 *
 *   window        a target sequence, or the piece of a long one that fits in
 *                 a block; long sequences continue in the next block.
 *
 *   block         up to BLOCK_SIZE windows, at most --block_length residues
 *                 in all, read from the target at once.
 *
 *   slot          one place in a ring of slots. It holds a block, the ORFs of
 *                 its windows on both strands and the reverse-complemented
 *                 windows. A slot is translated once, searched by every query
 *                 of the batch, then given back to the reader.
 *
 *   ORF           an open reading frame of a window, translated to protein.
 *                 The pipelines' first filters run on ORFs.
 *
 *   lane          one query's search state: its pipeline, its hit list and
 *                 copies of the profiles the search changes. One worker uses
 *                 a lane at a time. A query starts with enough lanes that
 *                 every worker has one, and gets more (up to one per worker)
 *                 while workers would otherwise wait.
 *
 *   unit of work  one lane of a query searching one slot.
 *
 *   worker        a thread that takes the next task in priority order: build
 *                 a query's profiles, translate a slot, search, add a lane,
 *                 merge and prepare for splicing, splice a graph.
 *
 *   reader        the main thread, while it reads target blocks into slots.
 *
 *   merge         combining a query's lanes once its search is finished:
 *                 E-values, hits, pipeline counts and exon seeds, with
 *                 duplicates removed and the thresholds applied.
 *
 *   splice graph  --splice: one per target sequence and strand with hits of a
 *                 query. One worker splices a graph; a query's spliced hits
 *                 are merged when all its graphs are done.
 *
 *   fs margin     --fs: DNA a window keeps past the part it is translated in,
 *                 so a frameshift alignment can extend past that part.
 *
 *   globals       the run's settings (P7_BATCH_GLOBALS), fixed during the search.
 */
#include "p7_config.h"

#include <limits.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_gencode.h"
#include "esl_getopts.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_quicksort.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "bath.h"
#include "p7_splice.h"
#include "p7_batch.h"

#define BLOCK_SIZE 1000

enum { SLOT_FREE = 0, SLOT_READING, SLOT_READ, SLOT_TRANSLATING, SLOT_READY };


/*****************************************************************
 * 1. The P7_BATCH Object
 *****************************************************************/

/* Function:  p7_batch_Create()
 * Synopsis:  Create the batch search state for a run.
 *
 * Purpose:   Create the batch search state for the run <globals>: the
 *            lock and condition variables, and the ring of target
 *            slots, whose blocks are created on first use
 *            (<p7_batch_slot_Prepare()>). <p7_batch_Prepare()>
 *            prepares each batch.
 *
 * Returns:   a pointer to the new <P7_BATCH>.
 *
 *            Fails with <p7_Fail()> if an allocation fails.
 */
P7_BATCH *
p7_batch_Create(const P7_BATCH_GLOBALS *globals)
{
  P7_BATCH *bsearch = NULL;
  int       nslots;
  int       status;

  ESL_ALLOC(bsearch, sizeof(P7_BATCH));
  bsearch->globals = globals;

#ifdef HMMER_THREADS
  pthread_mutex_init(&bsearch->lock, NULL);
  pthread_cond_init(&bsearch->cv_wk, NULL);
  pthread_cond_init(&bsearch->cv_rd, NULL);
  pthread_cond_init(&bsearch->cv_out, NULL);
  bsearch->tid      = NULL;
  bsearch->wk       = NULL;
  bsearch->nworkers = 0;
#endif

  bsearch->nq             = 0;
  bsearch->bquery         = NULL;
  bsearch->order          = NULL;
  bsearch->lanes          = NULL;
  bsearch->id_length_list = NULL;

  nslots = (globals->ncpus > 0) ? ESL_MAX(4, 2*globals->ncpus) : 1;   /* two per worker: a slow query can have a lane on every worker, and the reader can read ahead */
  if ((bsearch->slots = p7_batch_slots_Create(nslots)) == NULL) goto ERROR;
  return bsearch;

 ERROR:
  p7_Fail("out of memory creating the batch search");
  return NULL;
}

/* esl_quicksort() comparison for bsearch->order, the order workers take
 * every task of a query in: longest query first, then file order. <data>
 * is the batch's array of queries. */
static int
query_order_cmp(const void *data, int o1, int o2)
{
  P7_BATCH_QUERY * const *bq = data;

  if (bq[o1]->length != bq[o2]->length) return (bq[o2]->length > bq[o1]->length) ? 1 : -1;
  return (o1 > o2) - (o1 < o2);
}

/* Function:  p7_batch_Prepare()
 * Synopsis:  Prepare the batch search state for a batch of queries.
 *
 * Purpose:   Prepare <bsearch> for the batch of queries <list>: the
 *            lanes each query starts with and may grow to, each slot's
 *            record of the queries run on it, the per-query state and
 *            progress counters, the list of target sequence lengths
 *            the reader fills, and the order the workers take the
 *            queries in.
 *            <p7_batch_Free()> frees this state.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if an allocation fails.
 */
void
p7_batch_Prepare(P7_BATCH *bsearch, const P7_BATCH_QUERY_LIST *list)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  int                     nq;
  int                     max_lanes;
  int                     j, k;
  int                     status;

  nq = bsearch->nq     = list->nq;
  bsearch->start_lanes = ESL_MAX(1, (globals->ncpus + nq - 1) / nq);                         /* rounded up, so every worker has a lane */
  max_lanes            = ESL_MAX(bsearch->start_lanes, ESL_MIN(globals->ncpus, bsearch->slots->nslots));  /* up to one lane per worker; a query can run on one slot per lane */

  for (j = 0; j < bsearch->slots->nslots; j++) {
    ESL_ALLOC(bsearch->slots->slot[j].query_started, sizeof(unsigned char) * nq);
    memset(bsearch->slots->slot[j].query_started, 0, nq);
  }

  ESL_ALLOC(bsearch->order, sizeof(int) * nq);
  if ((bsearch->lanes = p7_batch_lanes_Create(nq, max_lanes)) == NULL) goto ERROR;

  bsearch->nbuild        = 0;
  bsearch->nbuilt        = 0;
  bsearch->nblocks       = 0;
  bsearch->nsearch_done  = 0;
  bsearch->nmerge        = 0;
  bsearch->nfinished     = 0;
  bsearch->ngraphs_ready = 0;

  if ((bsearch->id_length_list = p7_id_length_Create(1000)) == NULL) goto ERROR;

  bsearch->bquery = list->bquery;
  for (k = 0; k < nq; k++) bsearch->bquery[k]->nlanes = bsearch->start_lanes;

  esl_quicksort(list->bquery, nq, query_order_cmp, bsearch->order);   /* longest query first */
  return;

 ERROR:
  p7_Fail("out of memory setting up a batch of %d queries", nq);
}

/* Function:  p7_batch_Free()
 * Synopsis:  Free the batch search state for a batch of queries.
 *
 * Purpose:   Free <bsearch>'s per-batch state, which
 *            <p7_batch_Prepare()> set up, once the batch's queries are
 *            written and the workers have returned: the queries, the
 *            per-query arrays, each slot's record of the queries run
 *            on it, and the target sequence lengths.
 *
 * Returns:   (void)
 */
void
p7_batch_Free(P7_BATCH *bsearch)
{
  int j, k;

  for (j = 0; j < bsearch->slots->nslots; j++) { free(bsearch->slots->slot[j].query_started); bsearch->slots->slot[j].query_started = NULL; }

  for (k = 0; k < bsearch->nq; k++) p7_batch_query_Destroy(bsearch->bquery[k]);
  bsearch->bquery = NULL;   /* the array is its query list's */
  free(bsearch->order);       bsearch->order       = NULL;
  p7_batch_lanes_Destroy(bsearch->lanes); bsearch->lanes = NULL;
  p7_id_length_Destroy(bsearch->id_length_list); bsearch->id_length_list = NULL;
  bsearch->nq = 0;
}

/* Function:  p7_batch_Destroy()
 * Synopsis:  Destroy the batch search state.
 *
 * Purpose:   Destroy <bsearch>, which <p7_batch_Create()> made: its
 *            slots and their buffers, and the lock and condition
 *            variables. Its last batch must have been freed
 *            (<p7_batch_Free()>).
 *
 * Returns:   (void)
 */
void
p7_batch_Destroy(P7_BATCH *bsearch)
{
  if (bsearch == NULL) return;

  p7_batch_slots_Destroy(bsearch->slots);

#ifdef HMMER_THREADS
  pthread_mutex_destroy(&bsearch->lock);
  pthread_cond_destroy(&bsearch->cv_wk);
  pthread_cond_destroy(&bsearch->cv_rd);
  pthread_cond_destroy(&bsearch->cv_out);
#endif
  free(bsearch);
}


/*****************************************************************
 * 2. Reading Queries
 *****************************************************************/

/* Function:  p7_batch_query_Create()
 * Synopsis:  Create an empty query.
 *
 * Purpose:   Create a query with every pointer <NULL> and every count
 *            and flag at its starting value. The stages of the search
 *            fill it in: <p7_batch_queries_Read()> sets its HMM,
 *            alignment or sequence, and the search its profiles, lanes
 *            and results. Freed with <p7_batch_query_Destroy()>.
 *
 * Returns:   a pointer to the new <P7_BATCH_QUERY>.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_BATCH_QUERY *
p7_batch_query_Create(void)
{
  P7_BATCH_QUERY *bquery = NULL;
  int             status;

  ESL_ALLOC(bquery, sizeof(P7_BATCH_QUERY));
  bquery->hmm           = NULL;
  bquery->msa           = NULL;
  bquery->sq            = NULL;
  bquery->length        = 0;
  bquery->hmmtext       = NULL;
  bquery->bg            = NULL;
  bquery->gm            = NULL;
  bquery->om            = NULL;
  bquery->adata         = NULL;
  bquery->om_cdn3       = NULL;
  bquery->om_cdn5       = NULL;
  bquery->scoredata     = NULL;
  bquery->gcode         = NULL;
  bquery->th            = NULL;
  bquery->pli           = NULL;
  bquery->hw            = NULL;
  bquery->searched      = 0;
  bquery->cpu           = 0.;
  bquery->resCnt        = 0;
  bquery->gm_cdn1       = NULL;
  bquery->seed_hits     = NULL;
  bquery->graphs        = NULL;
  bquery->ngraphs       = 0;
  bquery->new_hits      = NULL;
  bquery->nreported_dec = 0;
  bquery->nincluded_dec = 0;
  bquery->graphs_left   = 0;
  bquery->graphs_ready  = 0;
  bquery->built         = FALSE;
  bquery->nlanes        = 0;
  bquery->blocks_done   = 0;
  bquery->search_done   = FALSE;
  bquery->merging       = FALSE;
  bquery->finished      = FALSE;
  return bquery;

 ERROR:
  return NULL;
}

/* Function:  p7_batch_query_Destroy()
 * Synopsis:  Free a query.
 *
 * Purpose:   Free <bquery> and everything it holds, at whatever stage
 *            of the search it is. Its genetic code is the run's, and is
 *            not freed. <bquery> may be <NULL>.
 *
 * Returns:   (void)
 */
void
p7_batch_query_Destroy(P7_BATCH_QUERY *bquery)
{
  int g;

  if (bquery == NULL) return;

  p7_hmm_Destroy(bquery->hmm);
  esl_msa_Destroy(bquery->msa);
  esl_sq_Destroy(bquery->sq);
  free(bquery->hmmtext);
  p7_bg_Destroy(bquery->bg);
  p7_profile_Destroy(bquery->gm);
  p7_oprofile_Destroy(bquery->om);
  p7_cdn_alidata_Destroy(bquery->adata);
  p7_cdn_oprofile_Destroy(bquery->om_cdn3);
  p7_cdn_oprofile_Destroy(bquery->om_cdn5);
  p7_hmm_ScoreDataDestroy(bquery->scoredata);
  p7_tophits_Destroy(bquery->th);
  p7_pipeline_Destroy_BATH(bquery->pli);
  p7_hmmwindow_DestroyList(bquery->hw);
  p7_cdn_profile_Destroy(bquery->gm_cdn1);
  p7_hmmwindow_DestroySeedHits(bquery->seed_hits);

  if (bquery->graphs != NULL) {
    for (g = 0; g < bquery->ngraphs; g++) p7_splicegraph_Destroy(bquery->graphs[g]);
    free(bquery->graphs);
  }
  if (bquery->new_hits != NULL) {
    for (g = 0; g < ESL_MAX(1, bquery->ngraphs); g++) p7_tophits_Destroy(bquery->new_hits[g]);
    free(bquery->new_hits);
  }

  free(bquery);
}

/* Function:  p7_batch_query_CheckHMM()
 * Synopsis:  Check that a query's HMM can be searched as asked.
 *
 * Purpose:   Check that query HMM <hmm> can be searched with the
 *            settings in <globals>: it needs E-value statistics, and
 *            with --fs frameshift statistics from the codon table in
 *            use. Without --fs, its frameshift fields are cleared.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if the HMM lacks the statistics
 *            the search needs, or its codon table doesn't match.
 */
void
p7_batch_query_CheckHMM(const P7_BATCH_GLOBALS *globals, P7_HMM *hmm)
{
  if (globals->use_fs) {
    if( !(hmm->flags & p7H_STATS) )
      p7_Fail("HMM file %s has no E-value statistics, which bathsearch requires.\nRebuild with 'bathbuild --fs', or add them with 'bathconvert --fs new_file.bhmm %s'.\n", globals->queryfile, globals->queryfile);

    if( !(hmm->fsprob && hmm->ct)                      ||
        hmm->evparam[p7_FTAUFS3] == p7_EVPARAM_UNSET   ||
        hmm->evparam[p7_FTAUFS5] == p7_EVPARAM_UNSET )
      p7_Fail("HMM file %s has no frameshift statistics, which --fs requires.\nRebuild with 'bathbuild --fs', or add them with 'bathconvert --fs new_file.bhmm %s'.\n", globals->queryfile, globals->queryfile);

    /* frameshift E-values are computed from a specific codon table, so --fs/--fsonly
     * requires the HMM's table to match the one bathsearch is using */
    if( hmm->ct != globals->gcode->transl_table)  p7_Fail("Requested codon translation table ID %d does not match the codon translation table ID of the HMM file %s. Please either run bathsearch with option '--ct %d' or run bathconvert with option '--ct %d'.\n", globals->gcode->transl_table, globals->queryfile, hmm->ct, globals->gcode->transl_table);
  } else {
    if( !(hmm->flags & p7H_STATS) )
      p7_Fail("HMM file %s has no E-value statistics, which bathsearch requires.\nRebuild with 'bathbuild' (without --nostats), or add them with 'bathconvert --addstats new_file.bhmm %s'.\n", globals->queryfile, globals->queryfile);

    hmm->fs = FALSE;
    hmm->fsprob = 0.;
  }
}

/* Function:  p7_batch_queries_Read()
 * Synopsis:  Read the next batch of queries.
 *
 * Purpose:   Read up to <batch_size> queries from <qf> into <list> (its
 *            array grown as needed), setting <list->nq>: each query is
 *            created and given its HMM, which is given a maximum hit
 *            length if it has none, or its alignment (named by
 *            <p7_builder_NameMSA()>) or sequence. Reading stops at the
 *            end of the file or at a read error, which <qf->status>
 *            keeps for <p7_batch_qfile_Check()> to report.
 *
 *            Only the main thread calls this, so it can run while the
 *            workers search.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if an allocation fails.
 */
void
p7_batch_queries_Read(P7_BATCH_QFILE *qf, P7_BATCH_QUERY_LIST *list, int batch_size)
{
  P7_BATCH_QUERY *bquery;
  int             nq = 0;
  int             status;

  while (qf->status == eslOK && nq < batch_size) {
    if (nq == list->nalloc) {
      list->nalloc = list->nalloc ? 2 * list->nalloc : 64;
      ESL_REALLOC(list->bquery, sizeof(P7_BATCH_QUERY *) * list->nalloc);
    }
    if ((bquery = p7_batch_query_Create()) == NULL) goto ERROR;

    if (qf->hfp != NULL) {
      if (qf->hmm != NULL) {   /* the first HMM, read when the file was opened */
        bquery->hmm = qf->hmm;
        qf->hmm     = NULL;
      }
      else if ((qf->status = p7_hmmfile_Read(qf->hfp, qf->p_abc, &bquery->hmm)) != eslOK) { p7_batch_query_Destroy(bquery); break; }
      if (bquery->hmm->max_length == -1) p7_Builder_MaxLength(bquery->hmm, p7_DEFAULT_WINDOW_BETA);
      bquery->length = bquery->hmm->M;
    }
    else if (qf->afp != NULL) {
      if ((qf->status = esl_msafile_Read(qf->afp, &bquery->msa)) != eslOK) { p7_batch_query_Destroy(bquery); break; }
      qf->nali++;
      if ((qf->status = p7_builder_NameMSA(bquery->msa, qf->afp->bf->filename, NULL, qf->nali, &qf->nnamed, qf->errmsg)) != eslOK) { p7_batch_query_Destroy(bquery); break; }
      bquery->length = (int) bquery->msa->alen;
    }
    else {
      if ((bquery->sq = esl_sq_CreateDigital(*qf->p_abc)) == NULL) goto ERROR;
      if ((qf->status = esl_sqio_Read(qf->sfp, bquery->sq)) != eslOK) { p7_batch_query_Destroy(bquery); break; }
      bquery->length = (int) bquery->sq->n;
    }
    list->bquery[nq++] = bquery;
  }
  list->nq = nq;
  return;

 ERROR:
  p7_Fail("out of memory reading queries");
}

/* Function:  p7_batch_qfile_Check()
 * Synopsis:  Report a read error in the query file.
 *
 * Purpose:   If a read error ended reading <qf>, report it: the reason
 *            in <qf->errmsg> if an alignment couldn't be named,
 *            otherwise the HMM, alignment or sequence file's error.
 *            Does nothing if reading hasn't ended, or ended at the end
 *            of the file.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> or <esl_msafile_ReadFailure()> on
 *            a read error.
 */
void
p7_batch_qfile_Check(const P7_BATCH_QFILE *qf)
{
  if (qf->status == eslOK || qf->status == eslEOF) return;
  if (qf->errmsg[0] != '\0') p7_Fail("%s\n", qf->errmsg);

  if (qf->hfp != NULL) {
    if      (qf->status == eslEFORMAT)   p7_Fail("Bad format in HMM file %s:\n%s\n", qf->filename, qf->hfp->errbuf);
    else if (qf->status == eslEINCOMPAT) p7_Fail("HMM file %s contains HMMs with different alphabets\n", qf->filename);
    else                                 p7_Fail("Unexpected error %d reading HMMs from %s\n", qf->status, qf->filename);
  }
  if (qf->afp != NULL) esl_msafile_ReadFailure(qf->afp, qf->status);

  if (qf->status == eslEFORMAT) p7_Fail("Parse failed (sequence file %s):\n%s\n", qf->filename, esl_sqfile_GetErrorBuf(qf->sfp));
  else                          p7_Fail("Unexpected error %d reading sequences from %s\n", qf->status, qf->filename);
}


/*****************************************************************
 * 3. Slots, Lanes and Workers
 *****************************************************************/

/* Function:  p7_batch_slots_Create()
 * Synopsis:  Create the ring of target slots.
 *
 * Purpose:   Create a ring of <nslots> empty, free slots. A slot's
 *            block and translation buffers are created on first use
 *            (<p7_batch_slot_Prepare()>), and its record of the
 *            queries run on it for each batch (<p7_batch_Prepare()>).
 *
 * Returns:   a pointer to the new <P7_BATCH_SLOT_LIST>.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_BATCH_SLOT_LIST *
p7_batch_slots_Create(int nslots)
{
  P7_BATCH_SLOT_LIST *slots = NULL;
  P7_BATCH_SLOT      *sl;
  int                 j;
  int                 status;

  ESL_ALLOC(slots, sizeof(P7_BATCH_SLOT_LIST));
  slots->slot   = NULL;
  slots->nslots = nslots;

  ESL_ALLOC(slots->slot, sizeof(P7_BATCH_SLOT) * nslots);
  for (j = 0; j < nslots; j++) {
    sl = slots->slot + j;
    sl->block           = NULL;
    sl->revcomp         = NULL;
    sl->bounds          = NULL;
    sl->orf[0]          = NULL;
    sl->orf[1]          = NULL;
    sl->orf_start[0]    = NULL;
    sl->orf_start[1]    = NULL;
    sl->orf_start_alloc = 0;
    sl->state           = SLOT_FREE;
    sl->nquery_done     = 0;
    sl->query_started   = NULL;
    sl->block_idx       = 0;
  }
  return slots;

 ERROR:
  p7_batch_slots_Destroy(slots);
  return NULL;
}

/* Function:  p7_batch_slots_Destroy()
 * Synopsis:  Free the ring of target slots.
 *
 * Purpose:   Free <slots>: each slot's block and translation buffers,
 *            and the ring. Each slot's record of the queries run on it
 *            must already be freed (<p7_batch_Free()>). <slots> may be
 *            <NULL>.
 *
 * Returns:   (void)
 */
void
p7_batch_slots_Destroy(P7_BATCH_SLOT_LIST *slots)
{
  P7_BATCH_SLOT *sl;
  int            j;

  if (slots == NULL) return;

  if (slots->slot != NULL)
    for (j = 0; j < slots->nslots; j++) {
      sl = slots->slot + j;
      esl_sq_DestroyBlock(sl->block);
      esl_sq_DestroyBlock(sl->revcomp);
      free(sl->bounds);
      esl_gencode_OrfBlockDestroy(sl->orf[0]);
      esl_gencode_OrfBlockDestroy(sl->orf[1]);
      free(sl->orf_start[0]);
      free(sl->orf_start[1]);
    }
  free(slots->slot);
  free(slots);
}

/* Function:  p7_batch_slot_Prepare()
 * Synopsis:  Read the next block of the target into a slot.
 *
 * Purpose:   Prepare slot <sl> for the workers: read the next block of
 *            the target into it, with each window's bounds
 *            (<esl_gencode_ReadBlock()>: where the window is translated
 *            and which ORFs it owns, with <fs_margin> residues past its
 *            own part for --fs windows), and record each sequence's
 *            length. The slot gets its buffers the first time it is
 *            used, so a small target doesn't pay for the whole ring.
 *            <carry> carries the reader's state to the next call.
 *
 *            Called by the reader, outside the lock.
 *
 * Returns:   The status of <esl_gencode_ReadBlock()>: <eslOK>,
 *            <eslEOF> when no sequence is left, or <eslEFORMAT> on a
 *            parse error.
 *
 *            Fails with <p7_Fail()> if an allocation fails.
 */
int
p7_batch_slot_Prepare(P7_BATCH *bsearch, P7_BATCH_SLOT *sl, ESL_GENCODE_CARRY *carry)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  ESL_SQ_BLOCK           *b;
  int                     i;
  int                     status;

  /* The slot's buffers, the first time it is used. */
  if (sl->block == NULL) {
    if ((sl->block   = esl_sq_CreateDigitalBlock(BLOCK_SIZE, globals->abcDNA)) == NULL) goto ERROR;
    if ((sl->revcomp = esl_sq_CreateDigitalBlock(BLOCK_SIZE, globals->abcDNA)) == NULL) goto ERROR;
    ESL_ALLOC(sl->bounds, sizeof(ESL_GENCODE_BOUNDS) * BLOCK_SIZE);   /* each window's bounds are set when it is read */
    if ((sl->orf[0]  = esl_gencode_OrfBlockCreate(BLOCK_SIZE)) == NULL) goto ERROR;
    if ((sl->orf[1]  = esl_gencode_OrfBlockCreate(BLOCK_SIZE)) == NULL) goto ERROR;
  }
  b = sl->block;

  /* Read the block and each window's bounds. */
  status = esl_gencode_ReadBlock(globals->gcode, globals->dbfp, carry, b, sl->bounds, globals->block_length, bsearch->fs_margin);

  /* Record each window's length. A window that continues a sequence keeps
   * that sequence's number, and the last update records the sequence's full
   * length. */
  for (i = 0; i < b->count; i++)
    if (p7_id_length_Add(bsearch->id_length_list, b->list[i].idx, b->list[i].L) != eslOK) goto ERROR;
  return status;

 ERROR:
  p7_Fail("out of memory preparing a target slot");
  return eslEMEM;
}

/* Function:  p7_batch_lanes_Create()
 * Synopsis:  Create the lanes of a batch's queries.
 *
 * Purpose:   Create <max_lanes> lanes for each of <nq> queries, all
 *            empty and not busy. <p7_batch_lane_Prepare()> fills a
 *            lane when its query gets it.
 *
 * Returns:   a pointer to the new <P7_BATCH_LANE_LIST>.
 *
 * Throws:    <NULL> on allocation failure.
 */
P7_BATCH_LANE_LIST *
p7_batch_lanes_Create(int nq, int max_lanes)
{
  P7_BATCH_LANE_LIST *lanes = NULL;
  P7_BATCH_LANE      *lane;
  int                 l;
  int                 status;

  ESL_ALLOC(lanes, sizeof(P7_BATCH_LANE_LIST));
  lanes->lane      = NULL;
  lanes->busy      = NULL;
  lanes->nq        = nq;
  lanes->max_lanes = max_lanes;

  ESL_ALLOC(lanes->lane, sizeof(P7_BATCH_LANE) * nq * max_lanes);
  ESL_ALLOC(lanes->busy, sizeof(unsigned char) * nq * max_lanes);
  memset(lanes->busy, 0, nq * max_lanes);

  for (l = 0; l < nq * max_lanes; l++) {
    lane = lanes->lane + l;
    lane->bg            = NULL;
    lane->pli           = NULL;
    lane->th            = NULL;
    lane->om            = NULL;
    lane->gm            = NULL;
    lane->adata         = NULL;
    lane->om_cdn5       = NULL;
    lane->om_cdn3       = NULL;
    lane->scoredata     = NULL;
    lane->gcode         = NULL;
    lane->hw            = NULL;
    lane->nres_searched = 0;
  }
  return lanes;

 ERROR:
  p7_batch_lanes_Destroy(lanes);
  return NULL;
}

/* Function:  p7_batch_lanes_Destroy()
 * Synopsis:  Free the lanes of a batch's queries.
 *
 * Purpose:   Free <lanes>. What each lane owns must already be freed
 *            (<p7_batch_lane_Free()>). <lanes> may be <NULL>.
 *
 * Returns:   (void)
 */
void
p7_batch_lanes_Destroy(P7_BATCH_LANE_LIST *lanes)
{
  if (lanes == NULL) return;

  free(lanes->lane);
  free(lanes->busy);
  free(lanes);
}

/* Function:  p7_batch_lane_Prepare()
 * Synopsis:  Prepare one lane of a query for searching.
 *
 * Purpose:   Fill lane <l> of query <k> in <bsearch> with the state one
 *            run of the query on a slot needs. Every lane gets its own
 *            null model, seed list, hit list and pipeline, and its own
 *            copy of the optimized profile, which the search
 *            reconfigures for each ORF; the query's own profile stays
 *            as built. Lane 0 uses the query's generic profile, --fs
 *            profiles and score data; later lanes get clones of them (a
 *            shallow one of the generic profile). The lane's pipeline
 *            holds no DP workspace: it borrows its worker's for each
 *            run.
 *
 *            The caller holds the lane, or runs before the workers
 *            start.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if an allocation fails, or if the
 *            pipeline needs bit score thresholds that the query's HMM
 *            doesn't have.
 */
void
p7_batch_lane_Prepare(P7_BATCH *bsearch, int k, int l)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  P7_BATCH_QUERY         *bquery  = bsearch->bquery[k];
  P7_BATCH_LANE          *lane    = bsearch->lanes->lane + k * bsearch->lanes->max_lanes + l;
  P7_PIPELINE            *tmp;
  int                     status;

  /* What every lane has of its own. */
  lane->gcode = globals->gcode;
  if ((lane->bg = p7_bg_Create(globals->abcAA))  == NULL) goto ERROR;
  if ((lane->hw = p7_hmmwindow_CreateList())      == NULL) goto ERROR;
  if ((lane->th = p7_tophits_Create())            == NULL) goto ERROR;
  if ((lane->om = p7_oprofile_Clone(bquery->om))       == NULL) goto ERROR;

  /* The query's profiles and score data for lane 0, clones for later lanes. */
  lane->gm    = (l == 0) ? bquery->gm : p7_profile_Clone(bquery->gm);
  lane->adata = bquery->adata;
  if (globals->use_fs) {
    lane->om_cdn3 = (l == 0) ? bquery->om_cdn3 : p7_cdn_oprofile_Clone(bquery->om_cdn3);
    lane->om_cdn5 = (l == 0) ? bquery->om_cdn5 : p7_cdn_oprofile_Clone(bquery->om_cdn5);
    if (lane->om_cdn3 == NULL || lane->om_cdn5 == NULL) goto ERROR;
  }
  lane->scoredata = (l == 0) ? bquery->scoredata : p7_hmm_ScoreDataClone(bquery->scoredata, bquery->om->abc->Kp);
  if (lane->gm == NULL || lane->scoredata == NULL) goto ERROR;

  /* The lane's pipeline. It borrows its worker's DP workspace for each run, so
   * the workspace it is created with is freed once it has the model: swapped
   * into an empty pipeline, which is then destroyed. */
  if ((lane->pli = p7_pipeline_Create_BATH(globals->go, 100, 100, p7_SEARCH_SEQS)) == NULL) goto ERROR;
  if ((status = p7_pli_NewModel(lane->pli, lane->om, lane->bg)) == eslEINVAL) p7_Fail(lane->pli->errbuf);
  else if (status != eslOK) goto ERROR;
  ESL_ALLOC(tmp, sizeof(P7_PIPELINE));
  memset(tmp, 0, sizeof(P7_PIPELINE));   /* an empty pipeline: no workspace */
  p7_pipeline_SwapWorkspace(lane->pli, tmp);
  p7_pipeline_Destroy_BATH(tmp);
  lane->pli->strands = globals->strands;
  if (globals->fixed_nres) lane->pli->nres = globals->fixed_nres;   /* the pipeline's running E-value check uses the final count from the start */
  return;

 ERROR:
  p7_Fail("Failed to prepare lane %d of query %s (out of memory?)\n", l, bquery->hmm->name);
}

/* Function:  p7_batch_lane_Free()
 * Synopsis:  Free what one lane of a query owns.
 *
 * Purpose:   Free what lane <l> of query <k> in <bsearch> owns, once its
 *            results are merged: its pipeline, hit list, seed list,
 *            null model and copy of the optimized profile, and for
 *            lanes after the first the clones <p7_batch_lane_Prepare()>
 *            made of the query's generic profile, --fs profiles and
 *            score data. Lane 0's profiles are the query's own and stay.
 *            The lane's pointers are set to NULL; the lane itself stays
 *            in <bsearch->lanes>, which <p7_batch_Free()> frees.
 *
 * Returns:   (void)
 */
void
p7_batch_lane_Free(P7_BATCH *bsearch, int k, int l)
{
  P7_BATCH_LANE *lane = bsearch->lanes->lane + k * bsearch->lanes->max_lanes + l;

  p7_pipeline_Destroy_BATH(lane->pli); lane->pli = NULL;
  p7_tophits_Destroy(lane->th);        lane->th  = NULL;
  p7_hmmwindow_DestroyList(lane->hw);  lane->hw  = NULL;
  p7_bg_Destroy(lane->bg);             lane->bg  = NULL;
  p7_oprofile_Destroy(lane->om);       lane->om  = NULL;
  if (l > 0) {
    p7_profile_Destroy(lane->gm);
    p7_cdn_oprofile_Destroy(lane->om_cdn3);
    p7_cdn_oprofile_Destroy(lane->om_cdn5);
    p7_hmm_ScoreDataDestroy(lane->scoredata);
  }
  lane->gm = NULL; lane->om_cdn3 = NULL; lane->om_cdn5 = NULL; lane->scoredata = NULL; lane->adata = NULL;
}

/* Function:  p7_batch_worker_Prepare()
 * Synopsis:  Prepare a worker to work for a batch search.
 *
 * Purpose:   Prepare worker <wk> to work for <bsearch>: create its
 *            translation workstate and the pipeline that holds its DP
 *            workspace. Its splicing workspace and HMM builder are
 *            created on first use. Freed with <p7_batch_worker_Free()>.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    <eslEMEM> if an allocation fails.
 */
int
p7_batch_worker_Prepare(P7_BATCH_WORKER *wk, P7_BATCH *bsearch)
{
  wk->bsearch = bsearch;
  wk->wrk     = esl_gencode_WorkstateCreate(bsearch->globals->go, bsearch->globals->gcode);
  wk->ws      = p7_pipeline_Create_BATH(bsearch->globals->go, 100, 100, p7_SEARCH_SEQS);
  wk->sp      = NULL;
  wk->sp_k    = -1;
  wk->bld     = NULL;
  wk->bldbg   = NULL;
  return (wk->wrk == NULL || wk->ws == NULL) ? eslEMEM : eslOK;
}

/* Function:  p7_batch_worker_Free()
 * Synopsis:  Free what a worker created.
 *
 * Purpose:   Free what worker <wk> created: its translation workstate,
 *            the pipeline that holds its DP workspace, and its
 *            splicing workspace and HMM builder if it made them. The
 *            worker struct itself is the caller's.
 *
 * Returns:   (void)
 */
void
p7_batch_worker_Free(P7_BATCH_WORKER *wk)
{
  esl_gencode_WorkstateDestroy(wk->wrk);
  p7_pipeline_Destroy_BATH(wk->ws);
  p7_splice_DestroyWorker(wk->sp);
  p7_builder_Destroy(wk->bld);
  p7_bg_Destroy(wk->bldbg);
}


/*****************************************************************
 * 4. Tasks
 *****************************************************************/

/* Return the CPU time, in seconds, the calling thread has used. Each task
 * done for a query adds the difference to the query's CPU time; reading and
 * translating the target is shared by every query and charged to none. */
static double
thread_cpu(void)
{
  struct timespec t;

  if (clock_gettime(CLOCK_THREAD_CPUTIME_ID, &t) != 0) return 0.;
  return (double) t.tv_sec + 1e-9 * (double) t.tv_nsec;
}

/* Function:  p7_batch_query_Prepare()
 * Synopsis:  Prepare one query of the batch for searching.
 *
 * Purpose:   Prepare query <k> in <bsearch> for the search: its HMM
 *            first if it came as an alignment or sequence
 *            (<p7_batch_query_BuildHMM()>, with worker <wk>'s
 *            builder), then its null model, its profiles (with --fs,
 *            the codon profiles too), the score data that turns ORF
 *            hits into DNA windows, and its first lanes
 *            (<p7_batch_lane_Prepare()>).
 *
 *            Called by one worker per query, or before the pass when
 *            there are no worker threads.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if the HMM can't be built or an
 *            allocation fails.
 */
void
p7_batch_query_Prepare(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, int k)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  P7_BATCH_QUERY         *bquery  = bsearch->bquery[k];
  P7_HMM                 *hmm;
  P7_CDN_PROFILE         *gm_cdn3 = NULL;
  P7_CDN_PROFILE         *gm_cdn5 = NULL;
  int                     l;

  /* The HMM, if the query came as an alignment or sequence. */
  if (bquery->hmm == NULL) p7_batch_query_BuildHMM(bsearch, wk, k);
  hmm = bquery->hmm;

  /* Null model and standard profiles, configured for local alignment. */
  bquery->gcode = globals->gcode;
  if ((bquery->bg = p7_bg_Create(globals->abcAA))              == NULL)  goto ERROR;
  if ((bquery->gm = p7_profile_Create(hmm->M, globals->abcAA))  == NULL)  goto ERROR;
  if ((bquery->om = p7_oprofile_Create(hmm->M, globals->abcAA)) == NULL)  goto ERROR;
  if (p7_ProfileConfig(hmm, bquery->bg, bquery->gm, 100, p7_LOCAL)  != eslOK) goto ERROR;
  if (p7_oprofile_Convert(bquery->gm, bquery->om)                    != eslOK) goto ERROR;

  /* With --fs, the 3- and 5-codon profiles. Only the optimized ones are kept;
   * the generic ones are needed only to make them. */
  if (globals->use_fs) {
    if ((gm_cdn3    = p7_cdn_profile_Create (hmm->M, globals->abcAA, p7P_3CODONS)) == NULL) goto ERROR;
    if ((gm_cdn5    = p7_cdn_profile_Create (hmm->M, globals->abcAA, p7P_5CODONS)) == NULL) goto ERROR;
    if ((bquery->om_cdn3 = p7_cdn_oprofile_Create(hmm->M, globals->abcAA, p7P_3CODONS)) == NULL) goto ERROR;
    if ((bquery->om_cdn5 = p7_cdn_oprofile_Create(hmm->M, globals->abcAA, p7P_5CODONS)) == NULL) goto ERROR;
    if ((bquery->adata   = p7_cdn_alidata_Create (hmm->M, p7P_5CODONS))                 == NULL) goto ERROR;
    if (p7_ProfileConfig_cdn(hmm, bquery->bg, globals->gcode, gm_cdn3, NULL,     100, p7_LOCAL) != eslOK) goto ERROR;
    if (p7_ProfileConfig_cdn(hmm, bquery->bg, globals->gcode, gm_cdn5, bquery->adata, 100, p7_LOCAL) != eslOK) goto ERROR;
    if (p7_cdn_oprofile_Convert(gm_cdn3, bquery->om_cdn3) != eslOK) goto ERROR;
    if (p7_cdn_oprofile_Convert(gm_cdn5, bquery->om_cdn5) != eslOK) goto ERROR;
    p7_cdn_profile_Destroy(gm_cdn3);
    p7_cdn_profile_Destroy(gm_cdn5);
  }

  /* Score data, for turning ORF hits into DNA windows. */
  if ((bquery->scoredata = p7_hmm_ScoreDataCreate(bquery->om, NULL)) == NULL)  goto ERROR;
  if (p7_hmm_ScoreDataComputeRest(bquery->om, bquery->scoredata)    != eslOK) goto ERROR;

  /* The query's first lanes. */
  for (l = 0; l < bquery->nlanes; l++) p7_batch_lane_Prepare(bsearch, k, l);
  return;

 ERROR:
  p7_Fail("Failed to prepare the profiles of query %s (out of memory?)\n", hmm->name);
}

/* Function:  p7_batch_query_BuildHMM()
 * Synopsis:  Build a query's HMM from its alignment or sequence.
 *
 * Purpose:   Build query <k>'s HMM from its alignment or sequence with
 *            worker <wk>'s builder (<p7_builder_BuildOne()>), creating
 *            the builder on first use. The HMM is then written in the
 *            HMM file format to memory and read back, so that its
 *            values are rounded as in an HMM file, as if it had been
 *            built with bathbuild and read from the file; with
 *            --hmmout that text is kept for the main thread to write.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if the builder can't be set up, the
 *            HMM can't be built, or it can't be written to memory and
 *            read back.
 */
void
p7_batch_query_BuildHMM(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, int k)
{
  ESL_GETOPTS    *go     = bsearch->globals->go;
  P7_BATCH_QUERY *bquery = bsearch->bquery[k];
  const char     *name   = (bquery->msa != NULL) ? bquery->msa->name : bquery->sq->name;   /* for messages */
  P7_HMM         *hmm    = NULL;
  ESL_ALPHABET   *abc    = bsearch->globals->abcAA;
  P7_HMMFILE     *hfp    = NULL;
  char           *text   = NULL;
  size_t          n      = 0;
  FILE           *fp;

  /* The worker's builder and its null model, the first time it builds an
   * HMM: the options bathbuild shares (p7_builder_SetSharedOptions()), with
   * the score system for single sequences or --singlemx; frameshift
   * statistics with --fs or --hmmout. */
  if (wk->bld == NULL) {
    wk->bldbg = p7_bg_Create(bsearch->globals->abcAA);
    wk->bld   = p7_builder_Create(NULL, bsearch->globals->abcAA);
    if (wk->bldbg == NULL || wk->bld == NULL) p7_Fail("p7_builder_Create failed");
    if (p7_builder_SetSharedOptions(wk->bld, wk->bldbg, go, esl_opt_IsUsed(go, "--singlemx") || bsearch->globals->qseqs) != eslOK)
      p7_Fail("Failed to set up the HMM builder:\n%s\n", wk->bld->errbuf);
    wk->bld->fsprob = p7P_FSPROB;
    wk->bld->fs     = (esl_opt_IsUsed(go, "--fs") || esl_opt_IsOn(go, "--hmmout")) ? TRUE : FALSE;
    wk->bld->ct     = esl_opt_IsUsed(go, "--ct") ? esl_opt_GetInteger(go, "--ct") : 1;
  }

  /* Build it. */
  if (p7_builder_BuildOne(wk->bld, wk->bldbg, bquery->msa, bquery->sq, esl_opt_IsUsed(go, "--singlemx"), &hmm, NULL) != eslOK)
    p7_Fail("Failed to build an HMM for query %s:\n%s\n", name, wk->bld->errbuf);

  /* Round-trip it through the HMM file format. */
  if ((fp = open_memstream(&text, &n))           == NULL)  p7_Fail("Failed to open a memory stream for query %s's HMM\n", name);
  if (p7_hmmfile_WriteASCII(fp, p7_BATH_3f, hmm) != eslOK) p7_Fail("Failed to write query %s's built HMM to memory\n", name);
  fclose(fp);
  if (p7_hmmfile_OpenBuffer(text, (int) n, &hfp)  != eslOK) p7_Fail("Failed to read back query %s's built HMM\n", name);
  if (p7_hmmfile_Read(hfp, &abc, &bquery->hmm)         != eslOK) p7_Fail("Failed to read back query %s's built HMM\n", name);
  p7_hmmfile_Close(hfp);
  p7_hmm_Destroy(hmm);

  /* Keep the text for --hmmout, free the alignment or sequence, then set the
   * HMM's maximum hit length if it has none and check it against the options. */
  if (bsearch->globals->hmmoutfp != NULL) bquery->hmmtext = text; else free(text);
  esl_msa_Destroy(bquery->msa); bquery->msa = NULL;
  esl_sq_Destroy(bquery->sq);   bquery->sq  = NULL;

  if (bquery->hmm->max_length == -1) p7_Builder_MaxLength(bquery->hmm, p7_DEFAULT_WINDOW_BETA);
  p7_batch_query_CheckHMM(bsearch->globals, bquery->hmm);
}

/* Function:  p7_batch_slot_Translate()
 * Synopsis:  Translate a slot's windows into its ORF lists.
 *
 * Purpose:   Translate every window of slot <sl>'s block once, on the
 *            strands searched, into the slot's two ORF lists (<orf[0]>
 *            top, <orf[1]> bottom), keeping only the ORFs each window
 *            owns (<esl_gencode_ProcessWindow()>). For the bottom
 *            strand, each window is reverse-complemented into
 *            <sl->revcomp> first. Every query of the batch then searches
 *            these lists. Window <i>'s ORFs on strand <s> are
 *            <orf[s]->list[orf_start[s][i] .. orf_start[s][i+1]-1]>.
 *
 *            Worker <wk> lends its translation workstate. Called by one
 *            worker per slot, outside the lock, or by
 *            <p7_batch_PassSerial()> when there are no worker threads.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if an allocation fails.
 */
void
p7_batch_slot_Translate(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, P7_BATCH_SLOT *sl)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  ESL_SQ_BLOCK           *b       = sl->block;
  ESL_SQ                 *dna, *rc;
  int                     i;
  int                     status;

  /* Room for every window's ORF start plus the end marker, and empty ORF
   * lists. */
  if (b->count + 1 > sl->orf_start_alloc) {
    sl->orf_start_alloc = b->count + 1;
    ESL_REALLOC(sl->orf_start[0], sizeof(int) * sl->orf_start_alloc);
    ESL_REALLOC(sl->orf_start[1], sizeof(int) * sl->orf_start_alloc);
  }
  sl->revcomp->count = b->count;
  esl_gencode_OrfBlockReuse(sl->orf[0]);
  esl_gencode_OrfBlockReuse(sl->orf[1]);

  for (i = 0; i < b->count; i++) {
    dna = b->list + i;
    rc  = sl->revcomp->list + i;

    /* The pipeline records L in each hit's alignment display; the window's
     * length stands in until the merge sets the sequence's full length
     * (p7_id_length_AssignLengths()). */
    dna->L = dna->n;
    sl->orf_start[0][i] = sl->orf[0]->count;
    sl->orf_start[1][i] = sl->orf[1]->count;

    /* Top strand: translate the window's part and keep the ORFs it owns. */
    if (globals->strands != p7_STRAND_BOTTOMONLY) {
      wk->wrk->orf_block = sl->orf[0];
      if (esl_gencode_ProcessWindow(globals->gcode, wk->wrk, dna, sl->bounds + i) != eslOK) goto ERROR;
    }

    /* Bottom strand: the same on the reverse-complemented window. */
    if (globals->strands != p7_STRAND_TOPONLY) {
      esl_sq_Reuse(rc);
      esl_sq_Copy(dna, rc);
      esl_sq_ReverseComplement(rc);
      wk->wrk->orf_block = sl->orf[1];
      if (esl_gencode_ProcessWindow(globals->gcode, wk->wrk, rc, sl->bounds + i) != eslOK) goto ERROR;
    }
  }

  /* The end marker after the last window's ORFs. */
  sl->orf_start[0][b->count] = sl->orf[0]->count;
  sl->orf_start[1][b->count] = sl->orf[1]->count;
  wk->wrk->orf_block = NULL;
  return;

 ERROR:
  p7_Fail("out of memory translating a target block");
}

/* Function:  p7_batch_lane_Search()
 * Synopsis:  Search one slot with one lane of a query.
 *
 * Purpose:   Search slot <sl> with lane <li> of <bsearch->lanes>: one
 *            unit of work. The lane borrows worker <wk>'s DP workspace
 *            (DP matrices, domain definition, RNG) for the slot. For
 *            each window and strand searched, the pipeline gets a view
 *            of that window's ORFs in the slot's shared lists, not a
 *            copy. Afterwards the worker's DP matrices go back to their
 *            starting size (<p7_pipeline_ResetWorkspace()>).
 *
 *            The caller holds the lane, and calls this outside the
 *            lock, or from <p7_batch_PassSerial()> when there are no
 *            worker threads.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if the worker's DP matrices can't
 *            be reset.
 */
void
p7_batch_lane_Search(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, P7_BATCH_SLOT *sl, int li)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  P7_BATCH_LANE          *lane    = bsearch->lanes->lane + li;
  ESL_ORF_BLOCK           v       = { 0 };
  ESL_SQ                 *dna;
  int                     i, st, n, strand;

  p7_pipeline_SwapWorkspace(lane->pli, wk->ws);   /* borrow the worker's DP workspace */

  for (i = 0; i < sl->block->count; i++)
    for (strand = 0; strand < 2; strand++) {
      if (strand == 0 && globals->strands == p7_STRAND_BOTTOMONLY) continue;
      if (strand == 1 && globals->strands == p7_STRAND_TOPONLY)    continue;

      /* The window's DNA on this strand, and a view of its ORFs. */
      dna = (strand == 0) ? sl->block->list + i : sl->revcomp->list + i;
      st  = sl->orf_start[strand][i];
      n   = sl->orf_start[strand][i+1] - st;
      v.count = v.listSize = n;
      v.list  = sl->orf[strand]->list + st;   /* shared, read-only: the pipeline writes nothing into ORFs */

      /* Count the window's own residues, W: not the overlap it repeats from
       * the previous window. With --splice the pipeline's count is fixed in
       * advance. */
      lane->nres_searched += dna->W;
      if (! globals->fixed_nres) lane->pli->nres += dna->W;

      /* Search it. */
      p7_Pipeline_BATH(lane->pli, lane->om, lane->gm, lane->om_cdn3, lane->om_cdn5, lane->adata, lane->scoredata, lane->bg, lane->th,
                       sl->block->first_seqidx + i, dna, &v, globals->gcode, lane->hw, strand ? p7_COMPLEMENT : p7_NOCOMPLEMENT);
      p7_pipeline_Reuse_BATH(lane->pli);
    }

  p7_pipeline_SwapWorkspace(lane->pli, wk->ws);   /* give it back */
  if (p7_pipeline_ResetWorkspace(wk->ws) != eslOK) p7_Fail("out of memory resetting a worker's DP matrices");
}

/* Function:  p7_batch_query_Merge()
 * Synopsis:  Merge a query's lanes into its results.
 *
 * Purpose:   Merge query <k>'s lanes once its search is finished:
 *            compute E-values, merge hits, pipeline counts and exon
 *            seeds, remove duplicates and apply the thresholds. The
 *            lanes are freed (<p7_batch_lane_Free()>). The results go
 *            in <bsearch->bquery[k]> (<th>, <pli>, <hw>, <searched>,
 *            <resCnt>) for the splice step and the output.
 *
 *            Run by a worker, or by <p7_batch_PassSerial()> when there
 *            are no worker threads, after the reader is done, so
 *            <bsearch->nseqs> and <bsearch->id_length_list> are final.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if an allocation fails.
 */
void
p7_batch_query_Merge(P7_BATCH *bsearch, int k)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  P7_BATCH_QUERY         *bquery  = bsearch->bquery[k];
  P7_BATCH_LANE          *lanes   = bsearch->lanes->lane + k * bsearch->lanes->max_lanes;   /* this query's lanes */
  P7_TOPHITS             *th      = NULL;
  P7_PIPELINE            *pli     = NULL;
  int64_t                 searched = 0;
  int64_t                 resCnt;
  int                     l;

  /* The counts: target sequences once, on the first lane; the residues the
   * lanes searched; and the residue count the E-values use: --splice's fixed
   * count, else -Z, else what was searched. */
  lanes[0].pli->nseqs = bsearch->nseqs;
  for (l = 0; l < bquery->nlanes; l++) searched += lanes[l].nres_searched;
  if      (globals->fixed_nres)   resCnt = globals->fixed_nres;
  else if (globals->z_nres >= 0) resCnt = globals->z_nres;
  else                            resCnt = searched;

  /* Each lane's E-values. */
  for (l = 0; l < bquery->nlanes; l++)
    if (p7_tophits_ComputeEvalues_BATH(lanes[l].th, resCnt, lanes[l].om->max_length*3) != eslOK) goto ERROR;

  /* Merge the lanes into the query's hit list, pipeline and seed list, freeing
   * each lane. The merged pipeline only holds counts, so its size hints only
   * size DP matrices it never uses. A pipeline searching sequences doesn't
   * merge model counts, so the query's are set here, for the statistics. */
  if ((th = p7_tophits_Create())                                              == NULL) goto ERROR;
  if ((pli = p7_pipeline_Create_BATH(globals->go, 100, 300, p7_SEARCH_SEQS))  == NULL) goto ERROR;
  if (globals->splice && (bquery->hw = p7_hmmwindow_CreateList())            == NULL) goto ERROR;
  pli->nmodels = 1;
  pli->nnodes  = bquery->hmm->M;
  for (l = 0; l < bquery->nlanes; l++) {
    if (p7_tophits_Merge(th, lanes[l].th)   != eslOK) goto ERROR;
    if (p7_pipeline_Merge(pli, lanes[l].pli) != eslOK) goto ERROR;
    if (globals->splice && p7_hmmwindow_Merge(bquery->hw, lanes[l].hw) != eslOK) goto ERROR;
    p7_batch_lane_Free(bsearch, k, l);
  }
  pli->nres = searched;   /* the lanes' pli->nres may each hold the fixed count; report what was searched */

  /* Sort, give the hits their sequences' full lengths (--splice does that
   * after splicing), remove duplicates, and apply the thresholds. */
  p7_tophits_SortBySeqidxAndAlipos(th);
  if (! globals->splice) p7_id_length_AssignLengths(bsearch->id_length_list, th);
  p7_tophits_RemoveDuplicates(th, pli->use_bit_cutoffs);
  p7_tophits_SortBySortkey(th);
  p7_tophits_Threshold(th, pli);

  bquery->th       = th;
  bquery->pli      = pli;
  bquery->searched = searched;
  bquery->resCnt   = resCnt;
  return;

 ERROR:
  p7_Fail("Failed to merge the results of query %s (out of memory?)\n", bquery->hmm->name);
}

/* Function:  p7_batch_query_SplicePrepare()
 * Synopsis:  Prepare a query for splicing.
 *
 * Purpose:   Prepare query <k> for splicing (--splice), after
 *            <p7_batch_query_Merge()>: build the one-codon profile,
 *            fetch the hits of the exon seeds, and build all of the
 *            query's splice graphs. The results go in
 *            <bsearch->bquery[k]> (<gm_cdn1>, <seed_hits>, <graphs>,
 *            <ngraphs>, <new_hits>, <graphs_left>). Only for queries
 *            with hits.
 *
 *            Run by the worker that merged the query, outside the
 *            lock, or by <p7_batch_PassSerial()> when there are no worker
 *            threads.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if the splice graphs can't be built
 *            or an allocation fails.
 */
void
p7_batch_query_SplicePrepare(P7_BATCH *bsearch, int k)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  P7_BATCH_QUERY         *bquery  = bsearch->bquery[k];
  P7_TOPHITS             *th      = bquery->th;
  int                     g;
  int                     status;

  /* The one-codon profile: a translated profile that maps each
   * three-nucleotide codon to an amino acid emission, which splicing aligns
   * exons with. */
  if ((bquery->gm_cdn1 = p7_cdn_profile_Create(bquery->hmm->M, globals->abcAA, 1)) == NULL) goto ERROR;
  if (p7_ProfileConfig_cdn(bquery->hmm, bquery->bg, globals->gcode, bquery->gm_cdn1, NULL, 100, p7_UNILOCAL) != eslOK) goto ERROR;

  /* The exon seeds: drop duplicate seed windows, then fetch the seeds' hits
   * from the target, looking at most --max_intron away. */
  p7_tophits_SortBySeqidxAndAlipos(th);
  p7_hmmwindow_RemoveDuplicates(bquery->hw, th, bquery->pli->F3);
  bquery->seed_hits = p7_hmmwindow_GetSeedHits(bquery->hw, th, bquery->hmm, bquery->gm, globals->dbfp, globals->gcode,
                                               bquery->pli->F3, globals->max_intron);
  if (bquery->seed_hits == NULL) goto ERROR;

  /* The splice graphs, one per target sequence and strand with hits, and a
   * slot for each graph's new hits. */
  if (p7_splice_BuildGraphs(th, bquery->seed_hits, bquery->pli->F3, globals->max_intron, bsearch->id_length_list,
                            &bquery->graphs, &bquery->ngraphs) != eslOK)
    p7_Fail("Failed to build the splice graphs of query %s\n", bquery->hmm->name);
  ESL_ALLOC(bquery->new_hits, sizeof(P7_TOPHITS *) * ESL_MAX(1, bquery->ngraphs));
  for (g = 0; g < ESL_MAX(1, bquery->ngraphs); g++) bquery->new_hits[g] = NULL;
  bquery->graphs_left = bquery->ngraphs;
  return;

 ERROR:
  p7_Fail("Failed to prepare query %s for splicing (out of memory?)\n", bquery->hmm->name);
}

/* Function:  p7_batch_query_SpliceGraph()
 * Synopsis:  Splice one of a query's graphs.
 *
 * Purpose:   Splice graph <g> of query <k> with worker <wk>'s splicing
 *            workspace, which holds the profiles of query <wk->sp_k>.
 *            The workspace is created on first use and given query <k>
 *            if it holds another. The graph's new hits go in
 *            <bquery->new_hits[g]>; the counts of hits splicing made
 *            unreported or not included are left in
 *            <wk->sp->nreported_dec> and <nincluded_dec> for the caller
 *            to add to the query's. The graph is freed.
 *
 *            Run by one worker per graph, outside the lock, or by
 *            <p7_batch_PassSerial()> when there are no worker threads.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if the graph can't be spliced or an
 *            allocation fails.
 */
void
p7_batch_query_SpliceGraph(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, int k, int g)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  P7_BATCH_QUERY         *bquery  = bsearch->bquery[k];
  SPLICE_WORKER_INFO     *sp;

  /* The splicing workspace, the first time it is used. */
  if (wk->sp == NULL) {
    if ((wk->sp = p7_splice_CreateWorker(globals->go, globals->dbfp, globals->gcode)) == NULL) goto ERROR;
    wk->sp_k = -1;
  }
  sp = wk->sp;

  /* Give it this query's profiles and hits if it holds another query's. */
  if (wk->sp_k != k) {
    if (p7_splice_SetQuery(sp, bquery->th, bquery->seed_hits, bquery->gm, bquery->om, bquery->gm_cdn1, bquery->resCnt) != eslOK) goto ERROR;
    wk->sp_k = k;
  }

  /* Splice the graph into a new hit list, then free the graph. */
  if ((bquery->new_hits[g] = p7_tophits_Create()) == NULL) goto ERROR;
  sp->graph         = bquery->graphs[g];
  sp->new_hits      = bquery->new_hits[g];
  sp->nreported_dec = 0;
  sp->nincluded_dec = 0;
  if (p7_splice_SpliceGraph(sp) != eslOK) p7_Fail("Failed to splice graph %d of query %s\n", g, bquery->hmm->name);
  p7_splicegraph_Destroy(bquery->graphs[g]);
  bquery->graphs[g] = NULL;
  return;

 ERROR:
  p7_Fail("Failed to set up splicing for query %s (out of memory?)\n", bquery->hmm->name);
}

/* Function:  p7_batch_query_SpliceMerge()
 * Synopsis:  Merge a query's spliced hits into its results.
 *
 * Purpose:   Once all of query <k>'s graphs are spliced, add their new
 *            hits in graph order, take off the hits splicing made
 *            unreported or not included, free the seed hits, set target
 *            lengths, remove duplicates and sort the hits for output.
 *
 *            Run by the worker that spliced the query's last graph (or
 *            prepared a query with none), outside the lock, or by
 *            <p7_batch_PassSerial()> when there are no worker threads.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if an allocation fails.
 */
void
p7_batch_query_SpliceMerge(P7_BATCH *bsearch, int k)
{
  P7_BATCH_QUERY *bquery = bsearch->bquery[k];
  P7_TOPHITS     *th     = bquery->th;
  int             g;

  /* Add each graph's new hits, in graph order, and take off the hits
   * splicing made unreported or not included. */
  for (g = 0; g < bquery->ngraphs; g++) {
    if (p7_tophits_Merge(th, bquery->new_hits[g]) != eslOK) goto ERROR;
    p7_tophits_Destroy(bquery->new_hits[g]);
  }
  th->nreported -= bquery->nreported_dec;
  th->nincluded -= bquery->nincluded_dec;

  /* Free the graph array and the seed hits. */
  free(bquery->new_hits);
  free(bquery->graphs);
  p7_hmmwindow_DestroySeedHits(bquery->seed_hits);

  bquery->new_hits  = NULL;
  bquery->graphs    = NULL;
  bquery->seed_hits = NULL;

  /* Sort, give the hits their sequences' full lengths, remove duplicates,
   * and sort for output. */
  p7_tophits_SortBySeqidxAndAlipos(th);
  p7_id_length_AssignLengths(bsearch->id_length_list, th);
  p7_tophits_RemoveDuplicates(th, bquery->pli->use_bit_cutoffs);
  p7_tophits_SortBySortkey(th);
  return;

 ERROR:
  p7_Fail("Failed to merge the spliced hits of query %s (out of memory?)\n", bquery->hmm->name);
}


/*****************************************************************
 * 5. Worker Threads
 *****************************************************************/

#ifdef HMMER_THREADS
/* Function:  p7_batch_query_Finish()
 * Synopsis:  Mark a query finished and wake the threads waiting on it.
 *
 * Purpose:   Mark query <k> finished: the workers are done with it, so
 *            wake the main thread to write it. After the batch's last
 *            query, wake every worker so the idle ones see that the
 *            pass is over.
 *
 *            Called by a worker with the lock held. Only built with
 *            worker threads.
 *
 * Returns:   (void)
 */
void
p7_batch_query_Finish(P7_BATCH *bsearch, int k)
{
  bsearch->bquery[k]->finished = TRUE;
  bsearch->nfinished++;
  pthread_cond_signal(&bsearch->cv_out);

  if (bsearch->nfinished == bsearch->nq) pthread_cond_broadcast(&bsearch->cv_wk);
}

/* Function:  p7_batch_lane_Done()
 * Synopsis:  Finish one lane's run on a slot.
 *
 * Purpose:   Finish the run of lane <li> of <bsearch->lanes> on slot
 *            <sl>: give the lane back, free the slot once every query
 *            has run on it, and count the block for the lane's query.
 *            Once the reader is done and the query has run on every
 *            block, its search is finished: wake a worker to merge it.
 *            Queries whose last run finished before the reader was
 *            done are marked by the reader (<p7_batch_Pass()>).
 *
 *            Called by a worker with the lock held. Only built with
 *            worker threads.
 *
 * Returns:   (void)
 */
void
p7_batch_lane_Done(P7_BATCH *bsearch, P7_BATCH_SLOT *sl, int li)
{
  P7_BATCH_QUERY *bquery = bsearch->bquery[li / bsearch->lanes->max_lanes];

  bsearch->lanes->busy[li] = 0;

  if (++sl->nquery_done == bsearch->nq) {
    sl->state = SLOT_FREE;
    pthread_cond_signal(&bsearch->cv_rd);
  }

  bquery->blocks_done++;
  if (bquery->blocks_done == bsearch->nblocks && bsearch->reader_done) {
    bquery->search_done = TRUE;
    bsearch->nsearch_done++;
    pthread_cond_signal(&bsearch->cv_wk);
  }
}

/* Function:  p7_batch_worker_TryBuild()
 * Synopsis:  Build the next query's profiles.
 *
 * Purpose:   Worker task 0, build: build the next query's profiles,
 *            longest query first (and first its HMM, if it came as an
 *            alignment or sequence); its search waits on them.
 *
 *            Called with the lock held, and returns with it held.
 *
 * Returns:   TRUE if there was a query to build, FALSE if not.
 */
int
p7_batch_worker_TryBuild(P7_BATCH *bsearch, P7_BATCH_WORKER *wk)
{
  double t0;
  int    k;

  /* Take the next query in build order. */
  if (bsearch->nbuild == bsearch->nq) return FALSE;
  k = bsearch->order[bsearch->nbuild++];
  pthread_cond_signal(&bsearch->cv_wk);

  /* Prepare it, outside the lock. */
  t0 = thread_cpu();
  pthread_mutex_unlock(&bsearch->lock);
  p7_batch_query_Prepare(bsearch, wk, k);
  pthread_mutex_lock(&bsearch->lock);
  bsearch->bquery[k]->cpu += thread_cpu() - t0;

  /* Mark it built; once every query is built, wake a reader waiting for
   * every HMM (p7_batch_Pass()). */
  bsearch->bquery[k]->built = TRUE;
  if (++bsearch->nbuilt == bsearch->nq)
    pthread_cond_signal(&bsearch->cv_rd);
  pthread_cond_signal(&bsearch->cv_wk);
  return TRUE;
}

/* Function:  p7_batch_worker_TryTranslate()
 * Synopsis:  Translate the oldest filled slot.
 *
 * Purpose:   Worker task 1, translate: translate the oldest slot the
 *            reader has filled; the queries search its translation.
 *
 *            Called with the lock held, and returns with it held.
 *
 * Returns:   TRUE if there was a slot to translate, FALSE if not.
 */
int
p7_batch_worker_TryTranslate(P7_BATCH *bsearch, P7_BATCH_WORKER *wk)
{
  P7_BATCH_SLOT *sl;
  int            j;
  int            best = -1;

  /* Find the oldest slot the reader has filled. */
  for (j = 0; j < bsearch->slots->nslots; j++)
    if (bsearch->slots->slot[j].state == SLOT_READ && (best < 0 || bsearch->slots->slot[j].block_idx < bsearch->slots->slot[best].block_idx))
      best = j;
  if (best < 0) return FALSE;

  /* Claim it, and wake another worker. */
  sl = bsearch->slots->slot + best;
  sl->state = SLOT_TRANSLATING;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Translate it, outside the lock. */
  pthread_mutex_unlock(&bsearch->lock);
  p7_batch_slot_Translate(bsearch, wk, sl);
  pthread_mutex_lock(&bsearch->lock);

  /* The queries can now search it. */
  sl->state = SLOT_READY;
  return TRUE;
}

/* Function:  p7_batch_worker_TrySearch()
 * Synopsis:  Run a query on the oldest translated slot.
 *
 * Purpose:   Worker task 2, search: run the longest query that still
 *            has to run on the oldest translated slot and has a free
 *            lane. Results don't depend on the order a query sees
 *            slots in.
 *
 *            Called with the lock held, and returns with it held.
 *
 * Returns:   TRUE if there was a query to run, FALSE if not.
 */
int
p7_batch_worker_TrySearch(P7_BATCH *bsearch, P7_BATCH_WORKER *wk)
{
  P7_BATCH_SLOT *sl;
  double         t0;
  int            i, j, k, l;
  int            best   = -1;
  int            pick_k = -1;
  int            li     = -1;

  /* Find the oldest translated slot that some query still has to run on and
   * has a free lane for, taking the longest such query. */
  for (j = 0; j < bsearch->slots->nslots; j++) {
    sl = bsearch->slots->slot + j;
    if (sl->state != SLOT_READY || sl->nquery_done == bsearch->nq) continue;
    if (best >= 0 && sl->block_idx > bsearch->slots->slot[best].block_idx) continue;
    for (i = 0; i < bsearch->nq; i++) {
      k = bsearch->order[i];
      if (sl->query_started[k] || ! bsearch->bquery[k]->built) continue;
      for (l = 0; l < bsearch->bquery[k]->nlanes; l++)
        if (! bsearch->lanes->busy[k * bsearch->lanes->max_lanes + l]) break;
      if (l < bsearch->bquery[k]->nlanes) { best = j; pick_k = k; li = k * bsearch->lanes->max_lanes + l; break; }
    }
  }
  if (best < 0) return FALSE;

  /* Claim the lane and the slot for the query, and wake another worker. */
  sl = bsearch->slots->slot + best;
  bsearch->lanes->busy[li]    = 1;
  sl->query_started[pick_k] = 1;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Run the query on the slot, outside the lock. */
  t0 = thread_cpu();
  pthread_mutex_unlock(&bsearch->lock);
  p7_batch_lane_Search(bsearch, wk, sl, li);
  pthread_mutex_lock(&bsearch->lock);
  bsearch->bquery[pick_k]->cpu += thread_cpu() - t0;

  p7_batch_lane_Done(bsearch, sl, li);
  return TRUE;
}

/* Function:  p7_batch_worker_TryLane()
 * Synopsis:  Give a busy query another lane.
 *
 * Purpose:   Worker task 3, add a lane: the longest query that still
 *            has to run on the oldest translated slot but has all its
 *            lanes busy gets another lane, which runs it there.
 *
 *            Called with the lock held, and returns with it held.
 *
 * Returns:   TRUE if a query got a lane, FALSE if not.
 */
int
p7_batch_worker_TryLane(P7_BATCH *bsearch, P7_BATCH_WORKER *wk)
{
  P7_BATCH_SLOT *sl;
  double         t0;
  int            i, j, k, l, li;
  int            best   = -1;
  int            pick_k = -1;

  /* Find the oldest translated slot that some query still has to run on but
   * has no free lane for, and room for another lane, taking the longest such
   * query. */
  for (j = 0; j < bsearch->slots->nslots; j++) {
    sl = bsearch->slots->slot + j;
    if (sl->state != SLOT_READY || sl->nquery_done == bsearch->nq) continue;
    if (best >= 0 && sl->block_idx > bsearch->slots->slot[best].block_idx) continue;
    for (i = 0; i < bsearch->nq; i++) {
      k = bsearch->order[i];
      if (! sl->query_started[k] && bsearch->bquery[k]->built && bsearch->bquery[k]->nlanes < bsearch->lanes->max_lanes) { best = j; pick_k = k; break; }
    }
  }
  if (best < 0) return FALSE;

  /* Give the query a new lane, claim it and the slot, and wake another
   * worker. */
  sl = bsearch->slots->slot + best;
  l  = bsearch->bquery[pick_k]->nlanes++;
  li = pick_k * bsearch->lanes->max_lanes + l;
  bsearch->lanes->busy[li]    = 1;
  sl->query_started[pick_k] = 1;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Prepare the lane and run the query on the slot, outside the lock. */
  t0 = thread_cpu();
  pthread_mutex_unlock(&bsearch->lock);
  p7_batch_lane_Prepare(bsearch, pick_k, l);
  p7_batch_lane_Search(bsearch, wk, sl, li);
  pthread_mutex_lock(&bsearch->lock);
  bsearch->bquery[pick_k]->cpu += thread_cpu() - t0;

  p7_batch_lane_Done(bsearch, sl, li);
  return TRUE;
}

/* Function:  p7_batch_worker_TryMerge()
 * Synopsis:  Merge a query whose search is finished.
 *
 * Purpose:   Worker task 4, merge and prepare: merge the longest query
 *            whose search is finished, then with --splice prepare it
 *            for splicing, which makes its graphs ready to splice. The
 *            merge frees the query's lanes, and the main thread writes
 *            the queries in order as they are finished.
 *
 *            Called with the lock held, and returns with it held.
 *
 * Returns:   TRUE if there was a query to merge, FALSE if not.
 */
int
p7_batch_worker_TryMerge(P7_BATCH *bsearch, P7_BATCH_WORKER *wk)
{
  P7_BATCH_QUERY *bquery;
  double          t0;
  int             j;
  int             k = -1;

  /* Take the longest query whose search is finished and whose merge hasn't
   * started, and wake another worker. */
  if (bsearch->nmerge == bsearch->nsearch_done) return FALSE;
  for (j = 0; j < bsearch->nq; j++) {
    k = bsearch->order[j];
    bquery = bsearch->bquery[k];
    if (bquery->search_done && ! bquery->merging) break;
  }
  bquery->merging = TRUE;
  bsearch->nmerge++;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Merge it, and with --splice prepare it for splicing, outside the lock. A
   * query with no graphs to splice is merged at once. */
  t0 = thread_cpu();
  pthread_mutex_unlock(&bsearch->lock);
  p7_batch_query_Merge(bsearch, k);
  if (bsearch->globals->splice && bquery->th->N) {
    p7_batch_query_SplicePrepare(bsearch, k);
    if (bquery->ngraphs == 0) p7_batch_query_SpliceMerge(bsearch, k);
  }
  pthread_mutex_lock(&bsearch->lock);
  bquery->cpu += thread_cpu() - t0;

  /* Make its graphs ready to splice, or finish it. */
  if (bsearch->globals->splice && bquery->th->N && bquery->ngraphs > 0) {
    bquery->graphs_ready         = bquery->ngraphs;
    bsearch->ngraphs_ready += bquery->ngraphs;
    pthread_cond_signal(&bsearch->cv_wk);
  }
  else p7_batch_query_Finish(bsearch, k);
  return TRUE;
}

/* Function:  p7_batch_worker_TrySplice()
 * Synopsis:  Splice the next ready graph.
 *
 * Purpose:   Worker task 5, splice: splice the next graph of the longest
 *            query with graphs ready to splice; the worker that splices
 *            a query's last graph merges the query's spliced hits.
 *
 *            Called with the lock held, and returns with it held.
 *
 * Returns:   TRUE if there was a graph to splice, FALSE if not.
 */
int
p7_batch_worker_TrySplice(P7_BATCH *bsearch, P7_BATCH_WORKER *wk)
{
  P7_BATCH_QUERY *bquery = NULL;
  double          t0;
  int             j, g, last;
  int             k = -1;

  /* Take the next graph of the longest query with graphs ready to splice, and
   * wake another worker. */
  if (bsearch->ngraphs_ready == 0) return FALSE;
  for (j = 0; j < bsearch->nq; j++) {
    k = bsearch->order[j];
    bquery = bsearch->bquery[k];
    if (bquery->graphs_ready > 0) break;
  }
  g = bquery->ngraphs - bquery->graphs_ready;
  bquery->graphs_ready--;
  bsearch->ngraphs_ready--;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Splice it, outside the lock. */
  t0 = thread_cpu();
  pthread_mutex_unlock(&bsearch->lock);
  p7_batch_query_SpliceGraph(bsearch, wk, k, g);
  pthread_mutex_lock(&bsearch->lock);

  /* Add its counts to the query's. The worker that splices the query's last
   * graph merges the spliced hits, outside the lock, then finishes the query. */
  bquery->nreported_dec += wk->sp->nreported_dec;
  bquery->nincluded_dec += wk->sp->nincluded_dec;
  last = (--bquery->graphs_left == 0);
  if (last) {
    pthread_mutex_unlock(&bsearch->lock);
    p7_batch_query_SpliceMerge(bsearch, k);
    pthread_mutex_lock(&bsearch->lock);
  }
  bquery->cpu += thread_cpu() - t0;
  if (last) p7_batch_query_Finish(bsearch, k);
  return TRUE;
}

/* Function:  p7_batch_worker_Tasks()
 * Synopsis:  Run a worker thread.
 *
 * Purpose:   A worker thread, started with worker <arg>. In each round
 *            it takes the highest-priority task there is, in this
 *            order: 0 build the next query's profiles, 1 translate the
 *            oldest read slot, 2 search, 3 add a lane, 4 merge and
 *            prepare, 5 splice (<p7_batch_worker_Try*()>). It holds the
 *            lock while it chooses and lets go while it works, and
 *            waits on <cv_wk> when there is nothing to do.
 *
 * Returns:   NULL, when the reader is done, every query is finished and
 *            every slot is free.
 */
void *
p7_batch_worker_Tasks(void *arg)
{
  P7_BATCH_WORKER *wk      = (P7_BATCH_WORKER *) arg;
  P7_BATCH        *bsearch = wk->bsearch;
  int              j;

  impl_Init();
  pthread_mutex_lock(&bsearch->lock);
  /* A worker that takes work wakes one more worker, which looks for work in its
   * turn. So new work wakes as many workers as it has use for, one after
   * another, and the idle ones don't all queue for the lock at every change. */
  while (1)
    {
      if (p7_batch_worker_TryBuild(bsearch, wk))     continue;
      if (p7_batch_worker_TryTranslate(bsearch, wk)) continue;
      if (p7_batch_worker_TrySearch(bsearch, wk))    continue;
      if (p7_batch_worker_TryLane(bsearch, wk))      continue;
      if (p7_batch_worker_TryMerge(bsearch, wk))     continue;
      if (p7_batch_worker_TrySplice(bsearch, wk))    continue;

      /* Nothing to do. Stop when the reader is done, every query is finished
       * and every slot is free; otherwise wait for work. */
      if (bsearch->reader_done && bsearch->nfinished == bsearch->nq) {
        for (j = 0; j < bsearch->slots->nslots; j++) if (bsearch->slots->slot[j].state != SLOT_FREE) break;
        if (j == bsearch->slots->nslots) { pthread_cond_broadcast(&bsearch->cv_wk); break; }
      }
      pthread_cond_wait(&bsearch->cv_wk, &bsearch->lock);
    }
  pthread_mutex_unlock(&bsearch->lock);
  return NULL;
}
#endif /*HMMER_THREADS*/


/*****************************************************************
 * 6. The Pass Over the Target
 *****************************************************************/

/* Set bsearch->fs_margin: the DNA a window keeps past the end of the part it
 * is translated in, so a --fs alignment near that end can extend past it.
 * 0 without --fs. Needs every query's HMM.
 *
 * The --fs pipeline extends a DNA window past its hit by at most
 * 1.1 * max_length residues (p7_pli_BuildDNAWindows(): max_length times 0.1
 * plus a suffix fraction of at most 1). The margin is that reach for the
 * batch's longest query, in bases: 3 * ceil(1.1 * max_length), plus 6 bases
 * (two codons) of slack. */
static void
set_fs_margin(P7_BATCH *bsearch)
{
  int maxl;
  int k;

  bsearch->fs_margin = 0;
  if (! bsearch->globals->use_fs) return;

  for (k = 0; k < bsearch->nq; k++) {
    maxl = bsearch->bquery[k]->hmm->max_length;   /* MAXL, in residues */
    bsearch->fs_margin = ESL_MAX(bsearch->fs_margin, 3 * (int) ceil(1.1 * maxl) + 6);
  }
}

#ifdef HMMER_THREADS
/* Function:  p7_batch_Pass()
 * Synopsis:  Make one pass over the target with worker threads.
 *
 * Purpose:   One pass over the target for the batch's queries. The
 *            workers start here and the reader runs here. Returns when
 *            the reader is done; the workers go on searching, merging
 *            and splicing until <p7_batch_Search()> joins them.
 *
 * Returns:   <eslOK> if the whole target was read, or the read error
 *            from <p7_batch_slot_Prepare()> (<eslEFORMAT> on a parse
 *            error).
 *
 *            Fails with <p7_Fail()> if the workers can't be started.
 */
int
p7_batch_Pass(P7_BATCH *bsearch)
{
  int              ncpus     = bsearch->globals->ncpus;
  pthread_t       *tid       = NULL;
  P7_BATCH_WORKER *wk        = NULL;
  P7_BATCH_SLOT   *sl;
  ESL_GENCODE_CARRY *carry   = NULL;
  int64_t          block_idx = 0;   /* blocks read so far: the next block's number */
  int              j, k, t;
  int              status    = eslOK;

  ESL_ALLOC(tid, sizeof(pthread_t)   * ncpus);
  ESL_ALLOC(wk,  sizeof(P7_BATCH_WORKER) * ncpus);
  if ((carry = esl_gencode_CarryCreate(bsearch->globals->abcDNA)) == NULL) goto ERROR;

  /* Reset the slots and the reader for this pass. */
  for (j = 0; j < bsearch->slots->nslots; j++) {
    bsearch->slots->slot[j].state = SLOT_FREE;
    bsearch->slots->slot[j].nquery_done = 0;
  }
  bsearch->reader_done = FALSE;

  /* Start the workers. */
  bsearch->tid      = tid;
  bsearch->wk       = wk;
  bsearch->nworkers = ncpus;
  for (t = 0; t < ncpus; t++) {
    if (p7_batch_worker_Prepare(&wk[t], bsearch) != eslOK) goto ERROR;
    if (pthread_create(&tid[t], NULL, p7_batch_worker_Tasks, &wk[t]) != 0) p7_Fail("Failed to start worker thread %d of %d\n", t+1, ncpus);
  }

  /* Set the --fs DNA margin, which needs every query's HMM. With --fs, when
   * the workers build the HMMs, the reader waits for them all. */
  if (bsearch->globals->qbuild && bsearch->globals->use_fs) {
    pthread_mutex_lock(&bsearch->lock);
    while (bsearch->nbuilt < bsearch->nq) pthread_cond_wait(&bsearch->cv_rd, &bsearch->lock);
    pthread_mutex_unlock(&bsearch->lock);
  }
  set_fs_margin(bsearch);

  /* Read the target a block at a time: wait for a free slot, read the next
   * block into it outside the lock, then hand it to the workers. */
  while (1)
    {
      /* Wait until a slot is free, then claim it. The workers signal cv_rd
       * when they free a slot. */
      pthread_mutex_lock(&bsearch->lock);
      while (1) {
        for (j = 0; j < bsearch->slots->nslots; j++) if (bsearch->slots->slot[j].state == SLOT_FREE) break;
        if (j < bsearch->slots->nslots) break;
        pthread_cond_wait(&bsearch->cv_rd, &bsearch->lock);
      }
      sl = bsearch->slots->slot + j;
      sl->state = SLOT_READING;
      pthread_mutex_unlock(&bsearch->lock);

      status = p7_batch_slot_Prepare(bsearch, sl, carry);

      pthread_mutex_lock(&bsearch->lock);

      /* Nothing read: the end of the target, or a read error. Give the slot
       * back and stop reading. */
      if (status != eslOK || sl->block->count == 0) {
        sl->state = SLOT_FREE;
        pthread_mutex_unlock(&bsearch->lock);
        break;
      }

      /* A block was read: clear the slot's records from its last block,
       * number the block, and hand the slot to the workers to translate. */
      memset(sl->query_started, 0, bsearch->nq);
      sl->nquery_done = 0;
      sl->block_idx   = block_idx++;
      sl->state       = SLOT_READ;
      bsearch->nblocks++;
      pthread_cond_signal(&bsearch->cv_wk);
      pthread_mutex_unlock(&bsearch->lock);
    }

  /* The reader is done. Queries that have already run on every block are
   * ready to merge; the rest become ready as their last runs finish. */
  pthread_mutex_lock(&bsearch->lock);
  bsearch->nseqs       = carry->nseqs;
  bsearch->reader_done = TRUE;
  for (k = 0; k < bsearch->nq; k++)
    if (bsearch->bquery[k]->blocks_done == bsearch->nblocks) {
      bsearch->bquery[k]->search_done = TRUE;
      bsearch->nsearch_done++;
    }
  pthread_cond_broadcast(&bsearch->cv_wk);
  pthread_mutex_unlock(&bsearch->lock);

  esl_gencode_CarryDestroy(carry);
  return (status == eslEOF || status == eslOK) ? eslOK : status;

 ERROR:
  p7_Fail("out of memory starting the pass's %d workers", ncpus);
  return eslEMEM;
}

#endif /*HMMER_THREADS*/

/* Function:  p7_batch_PassSerial()
 * Synopsis:  Make one pass over the target without worker threads.
 *
 * Purpose:   One pass over the target with no worker threads, doing
 *            what the workers do in a threaded pass: build every
 *            query's profiles; read each block, translate it and search
 *            it with every query in turn; then merge each query's
 *            results and, with --splice, splice its hits. The main
 *            thread works as one worker.
 *
 * Returns:   <eslOK> if the whole target was read, or the read error
 *            from <p7_batch_slot_Prepare()> (<eslEFORMAT> on a parse
 *            error).
 *
 *            Fails with <p7_Fail()> if an allocation fails.
 */
int
p7_batch_PassSerial(P7_BATCH *bsearch)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  P7_BATCH_SLOT          *sl      = bsearch->slots->slot;
  P7_BATCH_QUERY         *bquery;
  P7_BATCH_WORKER         wk;
  ESL_GENCODE_CARRY      *carry   = NULL;
  double                  t0;
  int                     k, g;
  int                     status  = eslOK;

  if ((carry = esl_gencode_CarryCreate(globals->abcDNA)) == NULL || p7_batch_worker_Prepare(&wk, bsearch) != eslOK)
    p7_Fail("out of memory starting the pass");

  /* Build every query's profiles, longest first, then set the --fs DNA
   * margin, which needs every query's HMM. */
  for (k = 0; k < bsearch->nq; k++) {
    t0 = thread_cpu();
    p7_batch_query_Prepare(bsearch, &wk, bsearch->order[k]);
    bsearch->bquery[bsearch->order[k]]->cpu += thread_cpu() - t0;
  }
  set_fs_margin(bsearch);

  /* Read the target a block at a time into the one slot, translate it, and
   * search it with each query's one lane. */
  while (1)
    {
      status = p7_batch_slot_Prepare(bsearch, sl, carry);
      if (status != eslOK || sl->block->count == 0) break;   /* end of the target, or a read error */
      p7_batch_slot_Translate(bsearch, &wk, sl);
      for (k = 0; k < bsearch->nq; k++) {
        t0 = thread_cpu();
        p7_batch_lane_Search(bsearch, &wk, sl, k * bsearch->lanes->max_lanes);
        bsearch->bquery[k]->cpu += thread_cpu() - t0;
      }
    }

  bsearch->nseqs = carry->nseqs;   /* final: the merge counts the target's sequences */
  esl_gencode_CarryDestroy(carry);

  /* Merge each query's results and, with --splice, splice its hits. */
  if (status == eslEOF || status == eslOK) {
    for (k = 0; k < bsearch->nq; k++) {
      bquery = bsearch->bquery[k];
      t0     = thread_cpu();
      p7_batch_query_Merge(bsearch, k);
      if (globals->splice && bquery->th->N) {
        p7_batch_query_SplicePrepare(bsearch, k);
        for (g = 0; g < bquery->ngraphs; g++) {
          p7_batch_query_SpliceGraph(bsearch, &wk, k, g);
          bquery->nreported_dec += wk.sp->nreported_dec;
          bquery->nincluded_dec += wk.sp->nincluded_dec;
        }
        p7_batch_query_SpliceMerge(bsearch, k);
      }
      bquery->cpu += thread_cpu() - t0;
    }
  }

  p7_batch_worker_Free(&wk);
  return (status == eslEOF || status == eslOK) ? eslOK : status;
}


/*****************************************************************
 * 7. The Search
 *****************************************************************/

/* Function:  p7_batch_Search()
 * Synopsis:  Search the queries in <qf> against the target, a batch at a time.
 *
 * Purpose:   Read the queries from <qf> a batch at a time (--qbatch) and
 *            search each batch against the target <globals->dbfp> in one
 *            pass over it, with <globals->ncpus> worker threads, or in the
 *            main thread alone if that is 0. Write each query's results to
 *            the outputs in <globals>, in query order, and free its
 *            profiles and hits once they are written. Queries given as
 *            alignments or sequences have their HMMs built during the
 *            search.
 *
 * Returns:   <eslOK> on success.
 *
 * Throws:    Exits through p7_Fail() or esl_fatal() on a query or target
 *            read error, a write error, or an allocation failure, and
 *            through p7_Fail() before any search if the target can't be
 *            rewound (stdin) and the queries don't fit in one batch.
 */
int
p7_batch_Search(const P7_BATCH_GLOBALS *globals, P7_BATCH_QFILE *qf)
{
  int                 batch_size;        /* most queries in a batch                                   */
  int                 batches_done = 0;  /* batches finished so far                                   */
  int                 status;            /* status of the pass's target reads                         */
  int                 k;                 /* query                                                     */
#ifdef HMMER_THREADS
  int                 t;                 /* worker                                                    */
#endif
  P7_BATCH           *bsearch = NULL;
  P7_BATCH_QUERY_LIST query_list     = { NULL, 0, 0 };   /* the batch's queries                   */
  P7_BATCH_QUERY_LIST nxt_query_list = { NULL, 0, 0 };   /* the next batch's queries, read ahead  */

  batch_size = globals->qbatch;

  bsearch = p7_batch_Create(globals);

  /* The queries are searched a batch at a time, each batch in one pass over the
   * target. A batch's profiles and hits are all in memory during its pass, so
   * the batch size bounds both. With worker threads, the main thread reads the
   * next batch's queries while the workers finish the current one. Queries that
   * come as alignments or sequences have their HMMs built during the search. */
  p7_batch_queries_Read(qf, &query_list, batch_size);

  /* A target that can't be rewound (stdin) is read in one pass, so every query
   * has to be in the first batch. Stop before searching if one more query
   * follows it. */
  if (! esl_sqfile_IsRewindable(globals->dbfp) && batch_size < INT_MAX)
    {
      p7_batch_queries_Read(qf, &nxt_query_list, 1);
      if (nxt_query_list.nq > 0)
        p7_Fail("A target read from stdin can't be searched with multiple query batches and\n"
                "requires --qbatch >= the number of queries. Use --qbatch all (loads all queries\n"
                "into memory at once) or save the target to a file.\n");
    }

  while (query_list.nq > 0)
    {
      /* HMMs read from an HMM file are checked here (HMMs the workers build are
       * checked when built), then a read error that ended the batch is reported. */
      for (k = 0; k < query_list.nq; k++)
        if (query_list.bquery[k]->hmm != NULL) p7_batch_query_CheckHMM(globals, query_list.bquery[k]->hmm);
      p7_batch_qfile_Check(qf);

      p7_batch_Prepare(bsearch, &query_list);

      /* The pass over the target. With workers, p7_batch_Pass() returns when
       * the reader is done, and the workers go on searching, merging and
       * splicing. Without, p7_batch_PassSerial() builds the profiles, reads,
       * translates and searches the whole target, and merges and splices
       * every query before it returns. */
      if (batches_done > 0 && esl_sqfile_Position(globals->dbfp, 0) != eslOK)
        p7_Fail("Failed to rewind target file %s for the next batch of queries\n", globals->dbfile);
#ifdef HMMER_THREADS
      if (globals->ncpus > 0) status = p7_batch_Pass(bsearch);
      else
#endif
        status = p7_batch_PassSerial(bsearch);
      if (status == eslEFORMAT) esl_fatal("Parse failed (sequence file %s):\n%s\n", globals->dbfp->filename, esl_sqfile_GetErrorBuf(globals->dbfp));
      else if (status != eslOK) esl_fatal("Unexpected error %d reading sequence file %s", status, globals->dbfp->filename);

      /* The target is read. With workers, the main thread reads the next batch's
       * queries while they finish this batch; without, this batch is merged and
       * spliced already. */
      p7_batch_queries_Read(qf, &nxt_query_list, batch_size);

      /* Write the queries in order. With workers, wait for each one: the
       * workers merge it once its search is finished, and with --splice splice
       * its hits. */
      for (k = 0; k < bsearch->nq; k++)
        {
#ifdef HMMER_THREADS
          /* Wait until the workers are done with query <k>
           * (p7_batch_query_Finish()). */
          if (globals->ncpus > 0) {
            pthread_mutex_lock(&bsearch->lock);
            while (! bsearch->bquery[k]->finished)
              pthread_cond_wait(&bsearch->cv_out, &bsearch->lock);
            pthread_mutex_unlock(&bsearch->lock);
          }
#endif
          p7_batch_query_Write(bsearch, k, (batches_done == 0 && k == 0));
        }
#ifdef HMMER_THREADS
      /* Wait for the workers to return, and free them. They return once the
       * reader is done, every query is finished and every slot is free
       * (p7_batch_worker_Tasks()). */
      if (globals->ncpus > 0) {
        for (t = 0; t < bsearch->nworkers; t++)
          if (pthread_join(bsearch->tid[t], NULL) != 0) p7_Fail("Failed to join worker thread %d of %d\n", t+1, bsearch->nworkers);

        for (t = 0; t < bsearch->nworkers; t++) p7_batch_worker_Free(&bsearch->wk[t]);
        free(bsearch->tid);
        free(bsearch->wk);
        bsearch->tid      = NULL;
        bsearch->wk       = NULL;
        bsearch->nworkers = 0;
      }
#endif

      p7_batch_Free(bsearch);
      ESL_SWAP(query_list, nxt_query_list, P7_BATCH_QUERY_LIST);
      batches_done++;
    }
  p7_batch_qfile_Check(qf);
  free(query_list.bquery);
  free(nxt_query_list.bquery);
  p7_batch_Destroy(bsearch);
  return eslOK;
}

/* Function:  p7_batch_query_Write()
 * Synopsis:  Write a query's results.
 *
 * Purpose:   Write query <k>'s results once the workers are done with
 *            it: the HMM built for it (--hmmout), its header, the
 *            target and domain lists, the tables, and the pipeline
 *            statistics with the query's CPU time, writing included.
 *            <first> is TRUE for the run's first query, which writes
 *            the tables' column headers and checks the SSI residue
 *            count.
 *
 * Returns:   (void)
 *
 *            Fails with <p7_Fail()> if a write fails.
 */
void
p7_batch_query_Write(P7_BATCH *bsearch, int k, int first)
{
  const P7_BATCH_GLOBALS *globals = bsearch->globals;
  ESL_GETOPTS            *go      = globals->go;
  P7_BATCH_QUERY         *bquery  = bsearch->bquery[k];
  P7_HMM                 *qh      = bquery->hmm;
  P7_TOPHITS             *th      = bquery->th;
  P7_PIPELINE            *pli     = bquery->pli;
  P7_DOMAIN              *dom;
  double                  t0      = thread_cpu();
  int                     t, d;

  /* --hmmout: the HMM built for this query. */
  if (bquery->hmmtext != NULL) {
    if (fputs(bquery->hmmtext, globals->hmmoutfp) < 0) goto ERROR;
    free(bquery->hmmtext);
    bquery->hmmtext = NULL;
  }

  /* The query's header. */
  if (fprintf(globals->ofp, "Query:       %s  [M=%d]\n", qh->name, qh->M) < 0) goto ERROR;
  if (qh->acc  && fprintf(globals->ofp, "Accession:   %s\n", qh->acc)  < 0)    goto ERROR;
  if (qh->desc && fprintf(globals->ofp, "Description: %s\n", qh->desc) < 0)    goto ERROR;
  if (first && globals->fixed_nres && ! esl_opt_IsUsed(go, "-Z") && bquery->searched != globals->fixed_nres)
    fprintf(stderr, "Warning: the SSI index of %s gives %" PRId64 " residues to search, but %" PRId64 " were searched; E-values use the index's count. Rebuild the index if the file has changed.\n",
            globals->dbfp->filename, globals->fixed_nres, bquery->searched);

  /* The hits written and the residues they cover, for the statistics. */
  pli->n_output   = 0;
  pli->pos_output = 0;
  for (t = 0; t < th->N; t++)
    if (th->hit[t]->flags & (p7_IS_REPORTED | p7_IS_INCLUDED)) {
      pli->n_output++;
      for (d = 0; d < th->hit[t]->ndom; d++) {
        dom = th->hit[t]->dcl + d;
        pli->pos_output += 1 + ESL_MAX(dom->iali, dom->jali) - ESL_MIN(dom->iali, dom->jali);
      }
    }

  /* The target and domain lists, the tables, and the statistics. */
  if (p7_tophits_Targets(globals->ofp, th, pli, globals->textw) != eslOK) goto ERROR;
  if (fprintf(globals->ofp, "\n\n") < 0)                                  goto ERROR;
  if (p7_tophits_Domains(globals->ofp, th, pli, globals->textw) != eslOK) goto ERROR;
  if (fprintf(globals->ofp, "\n\n") < 0)                                  goto ERROR;
  if (globals->tblfp     && p7_tophits_TabularTargets    (globals->tblfp,     qh->name, qh->acc, th, pli, first)                                  != eslOK) goto ERROR;
  if (globals->exontblfp && p7_tophits_TabularExons      (globals->exontblfp, qh->name, qh->acc, th, pli, first, esl_opt_IsUsed(go, "--nodeinfo")) != eslOK) goto ERROR;
  if (globals->fstblfp   && p7_tophits_TabularFrameshifts(globals->fstblfp,   qh->name, qh->acc, th, pli, first)                                  != eslOK) goto ERROR;
  bquery->cpu += thread_cpu() - t0;
  if (p7_pli_Statistics(globals->ofp, pli, bquery->cpu) != eslOK) goto ERROR;
  if (fprintf(globals->ofp, "//\n") < 0)                    goto ERROR;
  return;

 ERROR:
  p7_Fail("Failed to write the results of query %s\n", qh->name);
}
