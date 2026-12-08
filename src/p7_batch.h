/* P7_BATCH and its parts: the state of a batch search, which searches
 * many queries in one pass over the target.
 */
#ifndef P7_BATCH_INCLUDED
#define P7_BATCH_INCLUDED

#include "p7_config.h"

#ifdef HMMER_THREADS
#include <pthread.h>
#endif

#include "easel.h"
#include "esl_gencode.h"
#include "esl_getopts.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "bath.h"
#include "p7_splice.h"

/* P7_BATCH_GLOBALS: the settings of one bathsearch run, set by search_main()
 * before the search starts.
 */
typedef struct {
  ESL_GETOPTS     *go;                /* command-line options                              */

  /* query */
  char            *queryfile;         /* query file (hmm, fasta, or some MSA)              */
  int              qfmt;              /* query file format                                 */
  ESL_ALPHABET    *abcAA;             /* query (amino acid) alphabet                       */
  int              qbuild;            /* TRUE if the queries are not HMMs                  */
  int              qseqs;             /* TRUE if they are single sequences                 */

  /* target */
  char            *dbfile;            /* target sequence database file                     */
  ESL_SQFILE      *dbfp;              /* open target file                                  */
  ESL_ALPHABET    *abcDNA;            /* target (DNA) alphabet                             */
  ESL_GENCODE     *gcode;             /* genetic code the target is translated with        */
  int              strands;           /* strands to translate (--strand)                   */
  int64_t          z_nres;            /* -Z in residues, doubled if both strands searched  */
  int64_t          fixed_nres;        /* --splice: residue count from -Z or the SSI index  */

  /* outputs */
  FILE            *ofp;               /* results output (-o, or stdout)                    */
  FILE            *tblfp;             /* --tblout: per-sequence hits table, or NULL        */
  FILE            *exontblfp;         /* --exontblout: per-exon hits table, or NULL        */
  FILE            *fstblfp;           /* --fstblout: frameshift table, or NULL             */
  FILE            *hmmoutfp;          /* --hmmout: file built HMMs are written to, or NULL */
  int              textw;             /* line width of the results output; 0 = unlimited   */

  /* the search */
  int              ncpus;             /* worker threads                                    */
  int              block_length;      /* residues in each block read from the target       */
  int              qbatch;            /* most queries in a batch (--qbatch); INT_MAX = all */
  int              use_fs;            /* --fs or --fsonly                                  */
  int              splice;            /* --splice                                          */
  int              max_intron;        /* --splice: (--max_intron)                          */
} P7_BATCH_GLOBALS;

/* Where the queries come from: an HMM file, or an alignment or sequence
 * file the workers build HMMs from. */
typedef struct {
  P7_HMMFILE    *hfp;                    /* HMM file                                          */
  P7_HMM        *hmm;                    /* the first HMM, read ahead when the file is opened */
  ESL_MSAFILE   *afp;                    /* alignment file                                    */
  ESL_SQFILE    *sfp;                    /* sequence file                                     */
  ESL_ALPHABET **p_abc;
  const char    *filename;
  int            status;                 /* eslOK, eslEOF at the end, or a read error         */
  int            nali;                   /* alignments read                                   */
  int            nnamed;                 /* alignments read that have their own name          */
  char           errmsg[eslERRBUFSIZE];  /* why an alignment couldn't be named                */
} P7_BATCH_QFILE;

/* P7_BATCH_QUERY: one query of the batch: the query, the profiles its lanes
 * search with, its merged results, its --splice state, and its progress
 * through the batch. The reader creates it (p7_batch_query_Create()), the
 * search fills it in stage by stage, and it is destroyed when its batch ends. */
typedef struct {
  /* the query */
  P7_HMM          *hmm;           /* the query's HMM; NULL until built from <msa> or <sq> */
  ESL_MSA         *msa;           /* alignment to build the HMM from, or NULL             */
  ESL_SQ          *sq;            /* sequence to build the HMM from, or NULL              */
  int              length;        /* the query length (positions, columns, residues)      */
  char            *hmmtext;       /* --hmmout: stored HMM for writing to file, or NULL    */

  /* the profiles its lanes search with */
  P7_BG           *bg;            /* null model                                           */
  P7_PROFILE      *gm;            /* generic profile; lane 0 uses it, others get copies   */
  P7_OPROFILE     *om;            /* optimized profile; every lane gets a copy            */
  P7_CDN_ALIDATA  *adata;         /* --fs: codon alignment data, shared by all lanes      */
  P7_CDN_OPROFILE *om_cdn3;       /* --fs: optimized 3-codon frameshift profile           */
  P7_CDN_OPROFILE *om_cdn5;       /* --fs: optimized 5-codon frameshift profile           */
  P7_SCOREDATA    *scoredata;     /* turns ORF hits into DNA windows                      */
  const ESL_GENCODE *gcode;       /* the run's genetic code; not owned                    */

  /* the merged results */
  P7_TOPHITS      *th;            /* merged hits                                          */
  P7_PIPELINE     *pli;           /* merged pipeline counts                               */
  P7_HMM_WINDOWLIST *hw;          /* --splice: merged exon seeds                          */
  int64_t          searched;      /* residues the lanes searched                          */
  double           cpu;           /* CPU seconds of the tasks run for the query           */
  int64_t          resCnt;        /* residue count the E-values use                       */

  /* --splice */
  P7_CDN_PROFILE  *gm_cdn1;       /* one-codon profile                                    */
  P7_TOPHITS      *seed_hits;     /* hits from the exon seeds                             */
  SPLICE_GRAPH   **graphs;        /* [ngraphs] graphs to splice                           */
  int              ngraphs;
  P7_TOPHITS     **new_hits;      /* [ngraphs] new hits from splicing each graph          */
  uint64_t         nreported_dec; /* hits splicing made unreported, summed over graphs    */
  uint64_t         nincluded_dec; /* hits splicing made not included, summed over graphs  */
  int              graphs_left;   /* graphs not yet spliced                               */
  int              graphs_ready;  /* graphs ready to splice whose splicing has not started */

  /* progress through the batch */
  int              built;         /* the query's profiles and first lanes are ready       */
  int              nlanes;        /* lanes the query has in bsearch->lanes                */
  int64_t          blocks_done;   /* blocks the query has been run on                     */
  int              search_done;   /* the query's search is finished                       */
  int              merging;       /* the query's merge has started                        */
  int              finished;      /* the workers are done with the query: merged, spliced */
} P7_BATCH_QUERY;

/* A batch's queries, as read. The list owns its array; p7_batch_Prepare()
 * points bsearch->bquery at it for one batch, and the queries are destroyed
 * when the batch ends. */
typedef struct {
  P7_BATCH_QUERY **bquery;   /* [nalloc] the queries                */
  int              nalloc;   /* entries allocated                   */
  int              nq;       /* queries read into bquery[0..nq-1]   */
} P7_BATCH_QUERY_LIST;

/* P7_BATCH_LANE: one of a query's search states: its pipeline, hit list and
 * exon seeds, and profiles. One worker uses a lane at a time. A query's
 * lanes are in bsearch->lanes, and are merged once its search is finished. */
typedef struct {
  P7_BG             *bg;            /* null model                                                 */
  P7_PIPELINE       *pli;           /* work pipeline                                              */
  P7_TOPHITS        *th;            /* top hit results                                            */
  P7_OPROFILE       *om;            /* optimized query profile                                    */
  P7_PROFILE        *gm;            /* non optimized query profile                                */
  P7_CDN_ALIDATA    *adata;         /* codon translations and indel positions for --fs alignments */
  P7_CDN_OPROFILE   *om_cdn5;       /* optimized 5 codon length frameshift query profile          */
  P7_CDN_OPROFILE   *om_cdn3;       /* optimized 3 codon length frameshift query profile          */
  P7_SCOREDATA      *scoredata;     /* used to create DNA windows from ORFs                       */
  ESL_GENCODE       *gcode;         /* used for translating ORFs                                  */
  P7_HMM_WINDOWLIST *hw;            /* exon seeds for splicing algorithms                         */
  int64_t            nres_searched; /* residues this lane searched                                */

} P7_BATCH_LANE;

/* P7_BATCH_LANE_LIST: the lanes of a batch's queries, max_lanes per query.
 * Query k's lane l is lane[k * max_lanes + l]. */
typedef struct {
  P7_BATCH_LANE *lane;       /* [nq*max_lanes] one state per query lane   */
  unsigned char *busy;       /* [nq*max_lanes] a worker is using the lane */
  int            nq;         /* queries                                   */
  int            max_lanes;  /* most lanes a query can have               */
} P7_BATCH_LANE_LIST;

/* P7_BATCH_SLOT: one place in the ring of slots: a block of the target and
 * its translations, read once, translated once, then searched by every
 * query of the batch. */
typedef struct {
  ESL_SQ_BLOCK       *block;            /* DNA windows from the reader                                         */
  ESL_SQ_BLOCK       *revcomp;          /* the same windows reverse-complemented                               */
  ESL_GENCODE_BOUNDS *bounds;           /* [BLOCK_SIZE] where each window is translated and which ORFs it owns */
  ESL_ORF_BLOCK      *orf[2];           /* ORFs of all windows: [0] top, [1] bottom                            */
  int                *orf_start[2];     /* [count+1] first ORF of each window in orf[]                         */
  int                 orf_start_alloc;
  int                 state;            /* SLOT_FREE, SLOT_READING, SLOT_READ, SLOT_TRANSLATING or SLOT_READY  */
  int                 nquery_done;      /* queries that have finished on this slot; at nq it is freed          */
  unsigned char      *query_started;    /* [nq] a worker has taken the query for this slot                     */
  int64_t             block_idx;        /* the block's number in the pass, in read order                       */
} P7_BATCH_SLOT;

/* P7_BATCH_SLOT_LIST: the ring of target slots. */
typedef struct {
  P7_BATCH_SLOT *slot;     /* [nslots] target blocks, each read and translated once */
  int            nslots;   /* slots in the ring                                     */
} P7_BATCH_SLOT_LIST;

/* P7_BATCH: the state of the search, shared by the main thread, the
 * reader and the workers. */
typedef struct {
  const P7_BATCH_GLOBALS    *globals;         /* the run's settings                                             */

  /* threads */
#ifdef HMMER_THREADS
  pthread_mutex_t            lock;
  pthread_cond_t             cv_wk;           /* workers wait here for something to run or translate            */
  pthread_cond_t             cv_rd;           /* the reader waits here for a free slot                          */
  pthread_cond_t             cv_out;          /* the main thread waits here for a query to be finished          */
  pthread_t                 *tid;             /* worker threads of the pass                                     */
  struct p7_batch_worker_s  *wk;              /* [nworkers]                                                     */
  int                        nworkers;        /* workers in the pass                                            */
#endif

  /* the batch's queries */
  int                        nq;              /* queries in the batch                                           */
  P7_BATCH_QUERY           **bquery;          /* [nq] the batch's queries: its query list's array               */
  int                       *order;           /* [nq] queries by length, longest first                          */
  int                        fs_margin;       /* DNA kept on each side of the translated part, for --fs windows */
  int                        nbuild;          /* queries whose profile building has started                     */
  int                        nbuilt;          /* queries whose profiles are built                               */
  int                        nsearch_done;    /* queries whose search is finished                               */
  int                        nmerge;          /* queries whose merge has started                                */
  int                        nfinished;       /* queries finished                                               */
  int                        ngraphs_ready;   /* --splice: graphs ready to splice                               */

  /* the queries' lanes */
  int                        start_lanes;     /* lanes a query starts with                                      */
  P7_BATCH_LANE_LIST        *lanes;           /* the queries' lanes                                             */

  /* the reader and its slots */
  P7_BATCH_SLOT_LIST        *slots;           /* the ring of target slots                                       */
  int64_t                    nblocks;         /* blocks the reader has handed to the workers                    */
  int                        reader_done;     /* the reader is done with the pass                               */
  int64_t                    nseqs;           /* target sequences in the pass, set when the reader is done      */
  P7_ID_LENGTH_LIST         *id_length_list;  /* target sequence lengths, complete when the reader is done      */
} P7_BATCH;

/* P7_BATCH_WORKER: a worker's own tools, which no query owns. The main thread
 * uses one too when there are no worker threads (p7_batch_PassSerial()). */
typedef struct p7_batch_worker_s {
  P7_BATCH              *bsearch;  /* the batch search it works for                        */
  ESL_GENCODE_WORKSTATE *wrk;      /* translation workstate, for translating slots         */
  P7_PIPELINE           *ws;       /* DP workspace lent to the lane being run              */
  SPLICE_WORKER_INFO    *sp;       /* --splice: splicing workspace, created on first use   */
  P7_BUILDER            *bld;      /* builder for queries given as alignments or sequences */
  P7_BG                 *bldbg;    /* its null model                                       */
  int                    sp_k;     /* query whose profiles <sp> holds, -1 for none         */
} P7_BATCH_WORKER;

/* p7_batch.c */
extern P7_BATCH           *p7_batch_Create(const P7_BATCH_GLOBALS *globals);
extern void                p7_batch_Prepare(P7_BATCH *bsearch, const P7_BATCH_QUERY_LIST *list);
extern void                p7_batch_Free(P7_BATCH *bsearch);
extern void                p7_batch_Destroy(P7_BATCH *bsearch);

extern P7_BATCH_QUERY     *p7_batch_query_Create(void);
extern void                p7_batch_query_Destroy(P7_BATCH_QUERY *bquery);
extern void                p7_batch_query_CheckHMM(const P7_BATCH_GLOBALS *globals, P7_HMM *hmm);
extern void                p7_batch_queries_Read(P7_BATCH_QFILE *qf, P7_BATCH_QUERY_LIST *list, int batch_size);
extern void                p7_batch_qfile_Check(const P7_BATCH_QFILE *qf);

extern P7_BATCH_SLOT_LIST *p7_batch_slots_Create(int nslots);
extern void                p7_batch_slots_Destroy(P7_BATCH_SLOT_LIST *slots);
extern int                 p7_batch_slot_Prepare(P7_BATCH *bsearch, P7_BATCH_SLOT *sl, ESL_GENCODE_CARRY *carry);
extern P7_BATCH_LANE_LIST *p7_batch_lanes_Create(int nq, int max_lanes);
extern void                p7_batch_lanes_Destroy(P7_BATCH_LANE_LIST *lanes);
extern void                p7_batch_lane_Prepare(P7_BATCH *bsearch, int k, int l);
extern void                p7_batch_lane_Free(P7_BATCH *bsearch, int k, int l);
extern int                 p7_batch_worker_Prepare(P7_BATCH_WORKER *wk, P7_BATCH *bsearch);
extern void                p7_batch_worker_Free(P7_BATCH_WORKER *wk);

extern void                p7_batch_query_Prepare(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, int k);
extern void                p7_batch_query_BuildHMM(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, int k);
extern void                p7_batch_slot_Translate(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, P7_BATCH_SLOT *sl);
extern void                p7_batch_lane_Search(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, P7_BATCH_SLOT *sl, int li);
extern void                p7_batch_query_Merge(P7_BATCH *bsearch, int k);
extern void                p7_batch_query_SplicePrepare(P7_BATCH *bsearch, int k);
extern void                p7_batch_query_SpliceGraph(P7_BATCH *bsearch, P7_BATCH_WORKER *wk, int k, int g);
extern void                p7_batch_query_SpliceMerge(P7_BATCH *bsearch, int k);

#ifdef HMMER_THREADS
extern void                p7_batch_query_Finish(P7_BATCH *bsearch, int k);
extern void                p7_batch_lane_Done(P7_BATCH *bsearch, P7_BATCH_SLOT *sl, int li);
extern int                 p7_batch_worker_TryBuild(P7_BATCH *bsearch, P7_BATCH_WORKER *wk);
extern int                 p7_batch_worker_TryTranslate(P7_BATCH *bsearch, P7_BATCH_WORKER *wk);
extern int                 p7_batch_worker_TrySearch(P7_BATCH *bsearch, P7_BATCH_WORKER *wk);
extern int                 p7_batch_worker_TryLane(P7_BATCH *bsearch, P7_BATCH_WORKER *wk);
extern int                 p7_batch_worker_TryMerge(P7_BATCH *bsearch, P7_BATCH_WORKER *wk);
extern int                 p7_batch_worker_TrySplice(P7_BATCH *bsearch, P7_BATCH_WORKER *wk);
extern void               *p7_batch_worker_Tasks(void *arg);

extern int                 p7_batch_Pass(P7_BATCH *bsearch);
#endif
extern int                 p7_batch_PassSerial(P7_BATCH *bsearch);

extern int                 p7_batch_Search(const P7_BATCH_GLOBALS *globals, P7_BATCH_QFILE *qf);
extern void                p7_batch_query_Write(P7_BATCH *bsearch, int k, int first);

#endif /*P7_BATCH_INCLUDED*/
