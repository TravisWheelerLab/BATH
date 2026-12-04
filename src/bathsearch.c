/* bathsearch: search protein profile HMMs against a DNA sequence database.
 *
 * Each query is an HMM, or an alignment or sequence that bathsearch builds an
 * HMM from. The target is translated in all six frames and searched with the
 * default pipeline, the frameshift-aware pipeline (--fs, --fsonly), or the
 * default pipeline followed by splicing (--splice).
 *
 * The queries are searched a batch at a time (--qbatch, default 250), and the
 * target is read and translated once per batch. With worker threads (--cpu),
 * the main thread reads the target and writes the results while the workers
 * build profiles, translate, search, merge and splice. "The search driver"
 * below describes how the work is divided.
 *
 * Terms used in this file:
 *   target        the DNA sequence database.
 *   query         one profile HMM searched against the target.
 *   batch         the queries searched together: up to --qbatch of them, or
 *                 all of them if the target can't be rewound (stdin, .gz).
 *   pass          one read of the target from start to end, for one batch.
 *   window        a target sequence, or the piece of a long one that fits in
 *                 a block; long sequences continue in the next block.
 *   block         up to BLOCK_SIZE windows, at most --block_length residues
 *                 in all, read from the target at once.
 *   slot          one place in a ring of slots. It holds a block, the ORFs of
 *                 its windows on both strands and the reverse-complemented
 *                 windows. A slot is translated once, searched by every query
 *                 of the batch, then given back to the reader.
 *   ORF           an open reading frame of a window, translated to protein.
 *                 The pipelines' first filters run on ORFs.
 *   lane          one query's search state: its pipeline, its hit list and
 *                 copies of the profiles the search changes. One worker uses
 *                 a lane at a time. A query starts with enough lanes that
 *                 every worker has one, and gets more (up to one per worker)
 *                 while workers would otherwise wait.
 *   unit of work  one lane of a query searching one slot.
 *   worker        a thread that takes the next task in priority order: build
 *                 a query's profiles, translate a slot, search, add a lane,
 *                 merge and prepare for splicing, splice a graph.
 *   reader        the main thread, while it reads target blocks into slots.
 *   merge         combining a query's lanes once its search is finished:
 *                 E-values, hits, pipeline counts and exon seeds, with
 *                 duplicates removed and the thresholds applied.
 *   splice graph  --splice: one per target sequence and strand with hits of a
 *                 query. One worker splices a graph; a query's spliced hits
 *                 are merged when all its graphs are done.
 *   fs margin     --fs: DNA a window keeps past the part it is translated in,
 *                 so a frameshift alignment can extend past that part.
 *   globals       the run's settings (SEARCH_GLOBALS), fixed during the search.
 */
#include "p7_config.h"

#include <stdio.h>
#include <time.h>
#include <limits.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include <unistd.h>
#include <sys/types.h>
#include <sys/wait.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_quicksort.h"
#include "esl_sq.h"
#include "esl_sqio.h"
#include "esl_ssi.h"
#include "esl_stopwatch.h"
#include "esl_vectorops.h"
#include "esl_gencode.h"

#ifdef HMMER_THREADS
#include "esl_threads.h"
#endif /*HMMER_THREADS*/

#include "bath.h"
#include "p7_splice.h"

/* set the max residue count to 1/4 meg when reading a block */
#define BATH_MAX_RESIDUE_COUNT (1024 * 256)  /* 1/4 Mb */

/* How far back from a window's end the reader looks for a stop codon in
 * each frame. An ORF longer than this that crosses a window end is
 * searched in two pieces. */
#define BATH_RESTART_CAP 120000


typedef struct {
  P7_BG            *bg;         /* null model                                                        */
  P7_PIPELINE      *pli;        /* work pipeline                                                     */
  P7_TOPHITS       *th;         /* top hit results                                                   */
  P7_OPROFILE      *om;         /* optimized query profile                                           */
  P7_PROFILE       *gm;         /* non optimized query profile                                       */
  P7_CDN_ALIDATA    *adata;      /* codon translations and indel positions for --fs alignments, shared by all lanes */
  P7_CDN_OPROFILE   *om_cdn5;     /* optimized 5 codon length frameshift query profile             */
  P7_CDN_OPROFILE   *om_cdn3;     /* optimized 3 codon length frameshift query profile             */
  P7_SCOREDATA     *scoredata;  /* used to create DNA windows from ORFs                              */
  ESL_GENCODE      *gcode;      /* used for translating ORFs                                         */
  P7_HMM_WINDOWLIST     *hw;    /* exon seeds for splicing algorithms                                */
  int64_t           nres_searched; /* residues this lane searched; pli->nres may hold a fixed count instead */

} QUERY_LANE;



static ID_LENGTH_LIST* init_id_length( int size );
static void            destroy_id_length( ID_LENGTH_LIST *list );
static int             add_id_length(ID_LENGTH_LIST *list, int id, int64_t L);
static int             assign_Lengths(P7_TOPHITS *th, ID_LENGTH_LIST *id_length_list);

#define REPOPTS     "-E,-T"
#define INCOPTS     "--incE,--incT"

#define CPUOPTS     NULL

static ESL_OPTIONS options[] = {
  /* name             type            default    env          range      toggles reqs  incomp          help                                                                        docgroup*/
  { "-h",             eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, NULL,           "show brief help on version and usage",                                     1 },
#ifdef HMMER_THREADS
  { "--cpu",          eslARG_INT,     p7_NCPU,  "HMMER_NCPU","n>=0",     NULL,   NULL, CPUOPTS,        "number of parallel CPU workers to use for multithreads",                   1 },
#endif

  /* Algorithm options */
  { "--fs",           eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, "--splice",     "use frameshift alignment algorithms",                                      2 },
  { "--splice",       eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, "--fs",         "use spliced alignment algorithms ",                                        2 },

  /* Control of output */
  { "-o",             eslARG_OUTFILE, NULL,      NULL,        NULL,      NULL,   NULL, NULL,           "direct output to file <f>, not stdout",                                    3 },
  { "--tblout",       eslARG_OUTFILE, NULL,      NULL,        NULL,      NULL,   NULL, NULL,           "save parseable table of hits to file <f>",                                 3 },
  { "--exontblout",   eslARG_OUTFILE, NULL,      NULL,        NULL,      NULL,"--splice",NULL,         "save parseable table of exons to file <f>",                                3 },
  { "--fstblout",     eslARG_OUTFILE, NULL,      NULL,        NULL,      NULL, "--fs", NULL,           "save table of frameshift locations to file <f>",                           3 },
  { "--hmmout",       eslARG_OUTFILE, NULL,      NULL,        NULL,      NULL,   NULL, NULL,           "if input is alignment(s) or sequence(s) write produced hmms to file <f>",  3 },
  { "--acc",          eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, NULL,           "prefer accessions over names in output",                                   3 },
  { "--noali",        eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, NULL,           "don't output alignments, so output is smaller",                            3 },
  { "--notrans",      eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, NULL,           "don't show the translated DNA sequence in  alignment",                     3 },
  { "--frameline",    eslARG_NONE,    FALSE,     NULL,        NULL,      NULL, "--fs", NULL,           "include frame of each codon in  alignment",                                3 },
  { "--cigar",        eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,"--tblout", NULL,        "include alignment CIGAR string in table output (with --tblout)",           3 },
  { "--notextw",      eslARG_NONE,    NULL,      NULL,        NULL,      NULL,   NULL,"--textw",       "unlimit ASCII text output line width",                                     3 },
  { "--textw",        eslARG_INT,    "150",      NULL,       "n>=120",   NULL,   NULL,"--notextw",     "set max width of ASCII text output lines",                                 3 },

   /* Translation options */
  { "--ct",           eslARG_INT,    "1",        NULL,        NULL,      NULL,   NULL, NULL,           "use alt genetic code of NCBI translation table (see end of help)",         4 },
  { "-l",             eslARG_INT,    "20",       NULL,        NULL,      NULL,   NULL, NULL,           "minimum ORF length",                                                       4 },
  { "-m",             eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL,"-M",            "ORFs must initiate with AUG only",                                         4 },
  { "-M",             eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL,"-m",            "ORFs must start with allowed initiation codon",                            4 },
  { "--strand",       eslARG_STRING, "both",     NULL,        NULL,      NULL,   NULL, NULL,           "translate only forward strand 'plus' or reverse complement strand 'minus'",4 },

  /* Splicing options */
  { "--min_intron",   eslARG_INT,    "13",       NULL,   "13<=n<=50",    NULL,"--splice", NULL,         "minimum intron length",                                                    5 },
  { "--max_intron",   eslARG_INT,    "200000",   NULL, "10000<=n<=125000000",  NULL,"--splice", NULL,   "maximum intron length",                                                    5 },

  /* Control of reporting and inclusion thresholds */
  { "-E",             eslARG_REAL,   "10.0",     NULL,       "x>0",      NULL,   NULL, REPOPTS,        "report sequences <= this E-value threshold in output",                     6 },
  { "-T",             eslARG_REAL,    FALSE,     NULL,        NULL,      NULL,   NULL, REPOPTS,        "report sequences >= this score threshold in output",                       6 },
  { "--incE",         eslARG_REAL,   "0.01",     NULL,       "x>0",      NULL,   NULL, INCOPTS,        "consider sequences <= this E-value threshold as significant",              6 },
  { "--incT",         eslARG_REAL,    FALSE,     NULL,        NULL,      NULL,   NULL, INCOPTS,        "consider sequences >= this score threshold as significant",                6 },

  /* Control of acceleration pipeline */
  { "--max",          eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL,"--F1,--F2,--F3,--F4","turn all heuristic filters off (less speed, more power)",             7 },
  { "--F1",           eslARG_REAL,   "0.02",     NULL,        NULL,      NULL,   NULL,"--max",         "stage 1 (MSV) threshold: promote hits w/ P <= F1",                         7 },
  { "--F2",           eslARG_REAL,   "1e-3",     NULL,        NULL,      NULL,   NULL,"--max",         "stage 2 (Vit) threshold: promote hits w/ P <= F2",                         7 },
  { "--F3",           eslARG_REAL,   "1e-5",     NULL,        NULL,      NULL,   NULL,"--max",         "stage 3 (Fwd) threshold: promote hits w/ P <= F3",                         7 },
  { "--F4",           eslARG_REAL,   "5e-4",     NULL,        NULL,      NULL,  "--fs","--max",         "stage 4 (FS-Fwd) threshold: promote hits w/ P <= F4",                     7 },
  { "--nobias",       eslARG_NONE,    NULL,      NULL,        NULL,      NULL,   NULL,"--max",         "turn off composition bias filter",                                         7 },
  { "--nolocalbias",  eslARG_NONE,    NULL,      NULL,        NULL,      NULL,   NULL,"--max,--nobias,--fs","turn off local composition bias filter only (default for --fs)",                              7 },
  { "--nonull2",      eslARG_NONE,    NULL,      NULL,        NULL,      NULL,   NULL, NULL,           "turn off biased composition score corrections",                            7 },

  /* input formats */
  { "--qformat",      eslARG_STRING,  NULL,      NULL,        NULL,      NULL,   NULL, NULL,           "assert query is in format <s> (can be seq or msa format)",                 8 },
  { "--tformat",      eslARG_STRING,  NULL,      NULL,        NULL,      NULL,   NULL, NULL,           "assert target <seqfile> is in format <s>: no autodetection",               8 },

  /* Control of scoring system */
  { "--singlemx",     eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, NULL,           "use substitution score matrix w/ single-sequence MSA-format inputs",       9 },
  { "--popen",        eslARG_REAL,   "0.02",     NULL,       "0<=x<0.5", NULL,   NULL, NULL,           "gap open probability",                                                     9 },
  { "--pextend",      eslARG_REAL,   "0.4",      NULL,       "0<=x<1",   NULL,   NULL, NULL,           "gap extend probability",                                                   9 },
  { "--mx",           eslARG_STRING, "BLOSUM62", NULL,        NULL,      NULL,   NULL,"--mxfile",      "substitution score matrix choice (of some built-in matrices)",             9 },
  { "--mxfile",       eslARG_INFILE,  NULL,      NULL,        NULL,      NULL,   NULL,"--mx",          "read substitution score matrix from file <f>",                             9 },

/* Other options */
  { "-Z",             eslARG_REAL,    FALSE,     NULL,       "x>0",      NULL,   NULL, NULL,           "set database size (Megabases) to <x> for E-value calculations",           10 },
  { "--seed",         eslARG_INT,    "42",       NULL,       "n>=0",     NULL,   NULL, NULL,           "set RNG seed to <n> (if 0: one-time arbitrary seed)",                     10 },
  { "--w_beta",       eslARG_REAL,    NULL,      NULL,       "0>=x<=1",  NULL,   NULL, NULL,           "tail mass at which window length is determined",                          10 },
  { "--w_length",     eslARG_INT,     NULL,      NULL,       "x>=4",      NULL,   NULL, NULL,           "window length - essentially max expected hit length" ,                   10 },
  { "--block_length", eslARG_INT,     NULL,      NULL,       "n>=50000", NULL,   NULL, NULL,           "length of blocks read from target database",                              10 },
  { "--qbatch",       eslARG_INT,     "250",     NULL,       "n>0",      NULL,   NULL, NULL,           "number of queries searched in each pass over the target",                 10 },

  /* Hidden frameshift options - for debugging/testing */
  { "--fsonly",       eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, "--splice",     "send all potential hits to the frameshift aware pipeline",                 99 },

  /* Hidden splicing options - for debugging/testing */
  { "--nodeinfo",     eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,"--exontblout", NULL,    "additional info on node types for --exontblout",                           99 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};

/* SEARCH_GLOBALS: the settings of one bathsearch run, set by search_main()
 * before the search starts.
 */
typedef struct {
  ESL_GETOPTS     *go;                /* command-line options                            */

  /* query */
  char            *queryfile;         /* query file (hmm, fasta, or some MSA)            */
  int              qfmt;              /* query file format                               */
  ESL_ALPHABET    *abcAA;             /* query (amino acid) alphabet                     */
  int              qbuild;            /* the queries come as alignments or sequences, and the workers build their HMMs */
  int              qseqs;             /* ... from single sequences                       */

  /* target */
  char            *dbfile;            /* target sequence database file                   */
  ESL_SQFILE      *dbfp;              /* open target file, read by the reader; --splice seeds fetch from their own handle on it */
  ESL_ALPHABET    *abcDNA;            /* target (DNA) alphabet                           */
  ESL_GENCODE     *gcode;             /* genetic code the target is translated with      */
  int              strands;           /* strands to translate (--strand)                 */
  int64_t          z_nres;            /* -Z: the residue count E-values use, both strands counted; -1 without -Z */
  int64_t          fixed_nres;        /* --splice: residue count E-values use, known before the search; 0 otherwise */

  /* outputs */
  FILE            *ofp;               /* results output (-o, or stdout)                  */
  FILE            *tblfp;             /* --tblout: per-sequence hits table, or NULL      */
  FILE            *exontblfp;         /* --exontblout: per-exon hits table, or NULL      */
  FILE            *fstblfp;           /* --fstblout: frameshift table, or NULL           */
  FILE            *hmmoutfp;          /* --hmmout: file the built HMMs are written to, or NULL */
  int              textw;             /* line width of the results output; 0 = unlimited */

  /* the search */
  int              ncpus;             /* worker threads; 0 = the main thread searches alone */
  int              block_length;      /* residues in each block read from the target     */
  int              use_fs;            /* --fs or --fsonly                                */
  int              splice;            /* --splice                                        */
  int              max_intron;        /* --splice: the longest intron splicing looks across (--max_intron) */
} SEARCH_GLOBALS;

/* One query as read: an HMM, or the alignment or sequence a worker builds
 * its HMM from. */
typedef struct {
  P7_HMM  *hmm;
  ESL_MSA *msa;
  ESL_SQ  *sq;
} QUERY_INPUT;

/* A batch's queries as read. */
typedef struct {
  QUERY_INPUT *query_in;   /* [nalloc] the queries                    */
  int          nalloc;     /* entries allocated                       */
  int          nquery;     /* queries read into query_in[0..nquery-1] */
} QUERY_INPUT_LIST;

/* Where the queries come from: an HMM file, or an alignment or sequence
 * file the workers build HMMs from. */
typedef struct {
  P7_HMMFILE    *hfp;      /* HMM file, with <hmm> the next query, already read     */
  P7_HMM        *hmm;
  ESL_MSAFILE   *afp;      /* alignment file                                       */
  ESL_SQFILE    *sfp;      /* sequence file                                        */
  ESL_ALPHABET **p_abc;
  const char    *filename;
  int            status;   /* eslOK, eslEOF at the end, or the read error that ended reading */
  int            nali;     /* alignments read                                      */
  int            nnamed;   /* alignments read that have their own name             */
  char           errmsg[eslERRBUFSIZE];  /* why an alignment couldn't be named; "" if it could */
} QUERY_FILE;

static char usage[]  = "[options] <hmm, msa, or seq file> <seqdb>";
static char banner[] = "search protein profile(s) against DNA sequence database";

static int  search_main(SEARCH_GLOBALS *globals);

#define BLOCK_SIZE 1000

static int64_t ssi_target_residues(ESL_SQFILE *dbfp, const char *dbfile, int strands);

static int  search_batches(const SEARCH_GLOBALS *globals, QUERY_FILE *qf);



static int
process_commandline(int argc, char **argv, ESL_GETOPTS **ret_go, char **ret_hmmfile, char **ret_seqfile)
{
  ESL_GETOPTS *go = esl_getopts_Create(options);
  int          status;

  if (esl_opt_ProcessEnvironment(go)         != eslOK)  { if (printf("Failed to process environment: %s\n", go->errbuf) < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if (esl_opt_ProcessCmdline(go, argc, argv) != eslOK)  { if (printf("Failed to parse command line: %s\n",  go->errbuf) < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if (esl_opt_VerifyConfig(go)               != eslOK)  { if (printf("Failed to parse command line: %s\n",  go->errbuf) < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }

  /* help format: */
  if (esl_opt_GetBoolean(go, "-h") == TRUE)
    {
      p7_banner(stdout, argv[0], banner);
      esl_usage(stdout, argv[0], usage);
      if (puts("\nBasic options:")                                          < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 1, 2, 100); /* 1= group; 2 = indentation; 100=textwidth*/

      if (puts("\nAlgorithm options:")                                      < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 2, 2, 100);

      if (puts("\nOptions directing output:")                               < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 3, 2, 100);

      if (puts("\nOptions controlling translation:")                        < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 4, 2, 100);

      if (puts("\nOptions controlling splicing:")                           < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 5, 2, 100);

      if (puts("\nOptions controlling reporting and inclusion thresholds:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 6, 2, 100);

      if (puts("\nOptions controlling acceleration heuristics:")            < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 7, 2, 100);

      if (puts("\nOptions setting input formats:")                          < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 8, 2, 100);

      if (puts("\nOptions handling single sequence inputs:")                < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 9, 2, 100);

      if (puts("\nOther expert options:")                                   < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 10, 2, 100);

      if (puts("\nAvailable NCBI genetic code tables (for --ct <id>):")     < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_gencode_DumpAltCodeTable(stdout);

          exit(0);
    }

  if (esl_opt_ArgNumber(go)                  != 2)     { if (puts("Incorrect number of command line arguments.")      < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if ((*ret_hmmfile = esl_opt_GetArg(go, 1)) == NULL)  { if (puts("Failed to get <hmmfile> argument on command line") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if ((*ret_seqfile = esl_opt_GetArg(go, 2)) == NULL)  { if (puts("Failed to get <seqdb> argument on command line")   < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }

  /* Validate any attempted use of stdin streams */
  if (strcmp(*ret_hmmfile, "-") == 0 && strcmp(*ret_seqfile, "-") == 0)
    { if (puts("Either <hmmfile> or <seqdb> may be '-' (to read from stdin), but not both.") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }

  *ret_go = go;
  return eslOK;

 FAILURE:  /* all errors handled here are user errors, so be polite.  */
  esl_usage(stdout, argv[0], usage);
  if (puts("\nwhere most common options are:")                                 < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
  esl_opt_DisplayHelp(stdout, go, 1, 2, 80); /* 1= group; 2 = indentation; 80=textwidth*/
  if (printf("\nTo see more help on available options, do %s -h\n\n", argv[0]) < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
  esl_getopts_Destroy(go);
  exit(1);

 ERROR:
  if (go) esl_getopts_Destroy(go);
  exit(status);
}

static int
output_header(FILE *ofp, const ESL_GETOPTS *go, char *hmmfile, char *seqfile)
{

  if (                                                         fprintf(ofp, "# query HMM file:                                %s\n", hmmfile)                                          < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (                                                         fprintf(ofp, "# target sequence database:                      %s\n", seqfile)                                          < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (                                                         fprintf(ofp, "# codon translation table:                       %d\n",      esl_opt_GetInteger(go, "--ct"))              < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "-o")                              && fprintf(ofp, "# output directed to file:                       %s\n",      esl_opt_GetString(go, "-o"))                 < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--tblout")                        && fprintf(ofp, "# per-seq hits tabular output:                   %s\n",      esl_opt_GetString(go, "--tblout"))           < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--exontblout")                    && fprintf(ofp, "# per-seq exon tabular output:                   %s\n",      esl_opt_GetString(go, "--exontblout"))       < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--fstblout")                      && fprintf(ofp, "# frameshift tabular output:                     %s\n",      esl_opt_GetString(go, "--fstblout"))         < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--hmmout")                        && fprintf(ofp, "# hmm output:                                    %s\n",      esl_opt_GetString(go, "--hmmout"))           < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--splice")                        && fprintf(ofp, "# enable spliced alignments:                     yes\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--acc")                           && fprintf(ofp, "# prefer accessions over names:                  yes\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--noali")                         && fprintf(ofp, "# show alignments in output:                     no\n")                                                   < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--notextw")                       && fprintf(ofp, "# max ASCII text line length:                    unlimited\n")                                            < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--textw")                         && fprintf(ofp, "# max ASCII text line length:                    %d\n",      esl_opt_GetInteger(go, "--textw"))           < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--notrans")                       && fprintf(ofp, "# show translated DNA sequence:                  no\n")                                                   < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--singlemx")                      && fprintf(ofp, "# Use score matrix for 1-seq MSAs:               on\n")                                                   < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--popen")                         && fprintf(ofp, "# gap open probability:                          %f\n",      esl_opt_GetReal  (go, "--popen"))            < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--pextend")                       && fprintf(ofp, "# gap extend probability:                        %f\n",      esl_opt_GetReal  (go, "--pextend"))          < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--mx")                            && fprintf(ofp, "# subst score matrix (built-in):                 %s\n",      esl_opt_GetString(go, "--mx"))               < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--mxfile")                        && fprintf(ofp, "# subst score matrix (file):                     %s\n",      esl_opt_GetString(go, "--mxfile"))           < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "-E")                              && fprintf(ofp, "# sequence reporting threshold:       E-value <= %g\n",      esl_opt_GetReal(go, "-E"))                   < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "-T")                              && fprintf(ofp, "# sequence reporting threshold:         score >= %g\n",      esl_opt_GetReal(go, "-T"))                   < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--incE")                          && fprintf(ofp, "# sequence inclusion threshold:       E-value <= %g\n",      esl_opt_GetReal(go, "--incE"))               < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--incT")                          && fprintf(ofp, "# sequence inclusion threshold:         score >= %g\n",      esl_opt_GetReal(go, "--incT"))               < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--max")                           && fprintf(ofp, "# Max sensitivity mode:                          on [all heuristic filters off]\n")                       < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--F1")                            && fprintf(ofp, "# MSV filter P threshold:                     <= %g\n",      esl_opt_GetReal(go, "--F1"))                 < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--F2")                            && fprintf(ofp, "# Vit filter P threshold:                     <= %g\n",      esl_opt_GetReal(go, "--F2"))                 < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--F3")                            && fprintf(ofp, "# Fwd filter P threshold:                     <= %g\n",      esl_opt_GetReal(go, "--F3"))                 < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--F4")                            && fprintf(ofp, "# ORF P threshold for FS FWD:                 <= %g\n",      esl_opt_GetReal(go, "--F4"))                 < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--nobias")                        && fprintf(ofp, "# biased composition HMM filter:                 off\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--nolocalbias")                   && fprintf(ofp, "# local composition bias filter:                 off\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--nonull2")                       && fprintf(ofp, "# null2 bias corrections:                        off\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--fs")                            && fprintf(ofp, "# Use the frameshift aware algorithms\n")                                                                < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--fsonly")                        && fprintf(ofp, "# Use only the frameshift aware pipeline\n")                                                              < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");

  if (esl_opt_IsUsed(go, "-Z")                              && fprintf(ofp, "# database size is set to:                       %.1f Mb\n", esl_opt_GetReal(go, "-Z"))                   < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--seed"))  {
    if (esl_opt_GetInteger(go, "--seed") == 0               && fprintf(ofp, "# random number seed:                            one-time arbitrary\n")                                   < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
    else if (                                                  fprintf(ofp, "# random number seed set to:                     %d\n",      esl_opt_GetInteger(go, "--seed"))            < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  }
  if (esl_opt_IsUsed(go, "--qformat")                       && fprintf(ofp, "# query format asserted:                         %s\n",      esl_opt_GetString(go, "--qformat"))          < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--tformat")                       && fprintf(ofp, "# targ <seqfile> format asserted:                %s\n",      esl_opt_GetString(go, "--tformat"))          < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--w_beta")                        && fprintf(ofp, "# window length beta value:                      %g\n",      esl_opt_GetReal(go, "--w_beta"))             < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--w_length")                      && fprintf(ofp, "# window length :                                %d\n",      esl_opt_GetInteger(go, "--w_length"))        < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
#ifdef HMMER_THREADS
  if (esl_opt_IsUsed(go, "--cpu")                           && fprintf(ofp, "# number of worker threads:                      %d\n",      esl_opt_GetInteger(go, "--cpu"))             < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
#endif
  if (esl_opt_IsUsed(go, "--qbatch")                        && fprintf(ofp, "# queries per pass over the target:              %d\n",      esl_opt_GetInteger(go, "--qbatch"))          < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--block_length")                  && fprintf(ofp, "# target block length:                           %d\n",      esl_opt_GetInteger(go, "--block_length"))    < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "-l")                              && fprintf(ofp, "# minimum ORF length:                            %d\n",      esl_opt_GetInteger(go, "-l"))                < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "-m")                              && fprintf(ofp, "# ORFs must initiate with AUG only:              yes\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "-M")                              && fprintf(ofp, "# ORFs must start with allowed initiation codon: yes\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--strand")) {
     if     (!strcmp(esl_opt_GetString(go, "--strand"), "plus")   && fprintf(ofp, "# only translate the forward strand:             yes\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
     else if(!strcmp(esl_opt_GetString(go, "--strand"), "minus")  && fprintf(ofp, "# only translate the reverse complement strand:  yes\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
     else if(!strcmp(esl_opt_GetString(go, "--strand"), "both")   && fprintf(ofp, "# translate both strands:                        yes\n")                                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  }
  if (fprintf(ofp, "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -\n\n")                                                                                    < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  return eslOK;
}

int
main(int argc, char **argv)
{
  ESL_GETOPTS     *go       = NULL;
  SEARCH_GLOBALS   globals;
  int              status   = eslOK;

  impl_Init();                  /* processor specific initialization */
  p7_FLogsumInit();             /* we're going to use table-driven Logsum() approximations at times */
  tzset();                      /* load the time zone now, before any worker stamps a built HMM with its date */

  /* Initialize what we can in the globals (search_main() sets the rest) */
  globals.go           = NULL;
  globals.queryfile    = NULL;
  globals.qfmt         = eslSQFILE_UNKNOWN;
  globals.abcAA        = NULL;
  globals.qbuild       = FALSE;
  globals.qseqs        = FALSE;
  globals.dbfile       = NULL;
  globals.dbfp         = NULL;
  globals.abcDNA       = NULL;
  globals.gcode        = NULL;
  globals.strands      = p7_STRAND_BOTH;
  globals.z_nres       = -1;
  globals.fixed_nres   = 0;
  globals.ofp          = stdout;
  globals.tblfp        = NULL;
  globals.exontblfp    = NULL;
  globals.fstblfp      = NULL;
  globals.hmmoutfp     = NULL;
  globals.textw        = 0;
  globals.ncpus        = 0;
  globals.block_length = BATH_MAX_RESIDUE_COUNT;
  globals.use_fs       = FALSE;
  globals.splice       = FALSE;
  globals.max_intron   = 0;
  process_commandline(argc, argv, &go, &globals.queryfile, &globals.dbfile);
  globals.go = go;

  status = search_main(&globals);

  esl_getopts_Destroy(go);

  return status;
}

/* query file open functions */
static int
bath_open_hmm_file(SEARCH_GLOBALS *globals,  P7_HMMFILE **hfp, char *errbuf, ESL_ALPHABET **abc, P7_HMM **hmm   ) {

  int status = p7_hmmfile_OpenE(globals->queryfile, NULL, hfp, errbuf);

  if (status == eslENOTFOUND) {
    p7_Fail("File existence/permissions problem in trying to open query file %s.\n%s\n", globals->queryfile, errbuf);
  } else if (status == eslOK) {
    //Successfully opened HMM file
    status = p7_hmmfile_Read(*hfp, abc, hmm);
    if (status != eslOK) p7_Fail("Error reading hmm from file %s (%d)\n", globals->queryfile, status);
  }
    return status;
}

static int
bath_open_msa_file(SEARCH_GLOBALS *globals,  ESL_MSAFILE **qfp_msa, ESL_ALPHABET **abc) {


  ESL_MSA *msa = NULL;

  int status = esl_msafile_Open(abc, globals->queryfile, NULL, globals->qfmt, NULL, qfp_msa);
  if (status == eslENOTFOUND) p7_Fail("File existence/permissions problem in trying to open query file %s.\n", globals->queryfile);

  if (status == eslOK) {
    status = esl_msafile_Read(*qfp_msa, &msa);
  }

  if (status == eslOK && (*qfp_msa)->format == eslMSAFILE_AFA && globals->qfmt != eslMSAFILE_AFA) {
    /* this could just be a sequence file with a single sequence (in which case, fall through
     * to the "sequence" case), or with several same-sized sequences (in which case ask for guidance) */
    if (msa != NULL && msa->nseq > 1)
      p7_Fail("Query file type could be either aligned or unaligned; please specify (--qformat [afa|fasta])");
  } else if (status == eslOK) {
    /* if ok, and not fasta, then it's an MSA ... proceed */
    globals->qfmt = (*qfp_msa)->format;
  }
  else {
    esl_msafile_Close(*qfp_msa);
    *qfp_msa = NULL;
  }

  esl_msa_Destroy(msa);
  return status;
}

static int
bath_open_seq_file (SEARCH_GLOBALS *globals, ESL_SQFILE **qfp_sq, ESL_ALPHABET **abc) {

  ESL_SQ *qsq = NULL;
  int status = esl_sqfile_Open(globals->queryfile, globals->qfmt, NULL, qfp_sq);

  if (status == eslENOTFOUND) p7_Fail("File existence/permissions problem in trying to open query file %s.\n", globals->queryfile);
    if (status == eslOK) {
      if (*abc == NULL) {
        int q_type = eslUNKNOWN;
        status = esl_sqfile_GuessAlphabet(*qfp_sq, &q_type);
        if (status == eslEFORMAT) p7_Fail("Parse failed (sequence file %s):\n%s\n", (*qfp_sq)->filename, esl_sqfile_GetErrorBuf(*qfp_sq));
         if (q_type == eslUNKNOWN) p7_Fail("Unable to guess alphabet for the %s%s query file %s\n", (globals->qfmt==eslUNKNOWN ? "" : esl_sqio_DecodeFormat(globals->qfmt)), (globals->qfmt==eslSQFILE_UNKNOWN ? "":"-formatted"), globals->queryfile);
           *abc = esl_alphabet_Create(q_type);
      }
      if ((*abc)->type != eslAMINO) p7_Fail("Invalid alphabet type in the %s%squery file %s. Expect Amino Acid\n", (globals->qfmt==eslUNKNOWN ? "" : esl_sqio_DecodeFormat(globals->qfmt)), (globals->qfmt==eslSQFILE_UNKNOWN ? "":"-formatted "), globals->queryfile);

        esl_sqfile_SetDigital(*qfp_sq, *abc);
        // read first sequence
        qsq = esl_sq_CreateDigital(*abc);
        status = esl_sqio_Read(*qfp_sq, qsq);
        if (status != eslOK) p7_Fail("reading sequence from file %s (%d): \n%s\n", globals->queryfile, status, esl_sqfile_GetErrorBuf(*qfp_sq));
    }
    if (qsq!=NULL) esl_sq_Destroy(qsq);
    return status;
}

/* search_main()
 * Open the query and target files and the output files, then search the
 * queries against the target, a batch at a time (search_batches()). Queries
 * given as alignments or sequences have their HMMs built during the search.
 *
 * Returns only on success. All errors are handled immediately and fatally
 * with p7_Fail().
 */
static int
search_main(SEARCH_GLOBALS *globals)
{
  ESL_GETOPTS     *go                       = globals->go;

 /* input files */
  QUERY_FILE       qf;                                            /* the query file the search reads                 */
  ESL_MSAFILE     *qfp_msa                  = NULL;              /* open query alifile                              */
  ESL_SQFILE      *qfp_sq                   = NULL;              /* open query seqfile                              */
  int              dbfmt                    = eslSQFILE_UNKNOWN; /* format code for sequence database file          */

  /* alphabets and translation */
  int              codon_table;


  /*error handling */
  char             errbuf[eslERRBUFSIZE];
  int              status                   = eslOK;
  int              ssistatus                = eslOK;

  /*****************************************************************
   * Query
   *
   * bathsearch accepts query files that are either hmm(s), msa(s), or sequence(s). The following
   * code will follow the mandate of --qformat, and otherwise figure what the file type is.
   */

  memset(&qf, 0, sizeof(qf));
  qf.p_abc    = &globals->abcAA;
  qf.filename = globals->queryfile;
  qf.status   = eslOK;

  if (esl_opt_IsOn(go, "--qformat")) { /* is this an msa or a single sequence file? */
    globals->qfmt = esl_sqio_EncodeFormat(esl_opt_GetString(go, "--qformat")); // try single sequence format
    if (globals->qfmt == eslSQFILE_UNKNOWN) {
      p7_Fail("%s is not a recognized input file format\n", esl_opt_GetString(go, "--qformat"));
    } else { /* disallow target-only formats */
      if (globals->qfmt == eslSQFILE_NCBI    || globals->qfmt == eslSQFILE_DAEMON ||
          globals->qfmt == eslSQFILE_HMMPGMD || globals->qfmt == eslSQFILE_FMINDEX )
        p7_Fail("%s is not a valid query format\n", esl_opt_GetString(go, "--qformat"));
    }
  }

  /* (1) If we were told a specific query file type, just do what we're told */

  if (esl_sqio_IsAlignment(globals->qfmt) /* msa file */) {


    status = bath_open_msa_file(globals, &qfp_msa, &globals->abcAA);
    if (status != eslOK) p7_Fail("Error reading msa from the %s-formatted file %s (%d)\n", esl_sqio_DecodeFormat(globals->qfmt), globals->queryfile, status);
  } else if (globals->qfmt != eslSQFILE_UNKNOWN /* sequence file */) {

      status = bath_open_seq_file(globals, &qfp_sq, &globals->abcAA);
      if (status != eslOK) p7_Fail("Error reading sequence from the %s-formatted file %s (%d)\n", esl_sqio_DecodeFormat(globals->qfmt), globals->queryfile, status);
  }

/* (2) Guessing query format.
 * First check if it's an HMM.  This fails easily if it's not,
 * and lets us either (a) give up right away if the input is piped (not rewindable),
 * or (b) continue guessing
 *
 * If it isn't an HMM, and it's a rewindable file, we'll check to see
 * if it's obviously an MSA file or obviously a sequence file
 * If not obvious, we'll force the user to tell us.
 * That looks like this:
 *      - Try to open it as an MSA file
 *         - if ok (i.e. it opens and passes the MSA check, including that
 *           all sequences are the same length)
 *            - if it's a FASTA format, it still might be a sequence file
 *              (note: a2m is FASTA-like, but explicitly a multiple sequence alignment)
 *                 - if the "MSA" is a single sequence, then rewind and call it
 *                   a sequence input.  Otherwise give "must specify" message
 *            - otherwise, it's an MSA;  proceed accordingly
 *         - if not ok (i.e. it's not an MSA file)
 *            - if it's anything, it must be a sequence file, proceed accordingly *
 */


 if ( globals->qfmt == eslSQFILE_UNKNOWN ) {
    status = bath_open_hmm_file(globals, &qf.hfp, errbuf, &globals->abcAA, &qf.hmm);
    if (status != eslOK) { /* if it is eslOK, then it's an HMM, so we're done guessing */
      if (qf.hfp!=NULL) { p7_hmmfile_Close(qf.hfp); qf.hfp=NULL;}
      if (strcmp(globals->queryfile, "-") == 0 ) {
          /* we can't rewind a piped file, so we can't perform any more autodetection on the query format*/
          p7_Fail("Must specify query file format (--qformat) to read <query file> from stdin ('-')");
      } else {


        status = bath_open_msa_file(globals, &qfp_msa, &globals->abcAA);

        if (globals->qfmt == eslSQFILE_UNKNOWN) { /* it's not an MSA, try seq */
          status = bath_open_seq_file(globals, &qfp_sq, &globals->abcAA);
          if (status != eslOK) p7_Fail("Error reading query file %s (%d)\n", globals->queryfile, status);
        }
      }
    }
  }

  if (globals->abcAA->type != eslAMINO)
     p7_Fail("Invalid alphabet type in query for bathsearch. Expect Amino Acid.\n");

  /* If the query is alignments or sequences, the workers build their HMMs:
   * open the file again, from the start, for the search to read them. */
  if ( qfp_msa != NULL || qfp_sq != NULL ) {

    if (qfp_msa) esl_msafile_Close(qfp_msa);
    if (qfp_sq)  esl_sqfile_Close(qfp_sq);

    if (globals->qfmt > 100) {   /* an alignment format */
      status = esl_msafile_Open(&globals->abcAA, globals->queryfile, NULL, globals->qfmt, NULL, &qf.afp);
      if (status != eslOK) esl_msafile_OpenFailure(qf.afp, status);
    } else {
      status = esl_sqfile_Open(globals->queryfile, globals->qfmt, NULL, &qf.sfp);
      if      (status == eslENOTFOUND) p7_Fail("Failed to open input sequence file %s for reading\n",   globals->queryfile);
      else if (status == eslEFORMAT)   p7_Fail("Input sequence file %s is empty or misformatted\n",     globals->queryfile);
      else if (status == eslEINVAL)    p7_Fail("Can't autodetect format of a stdin or .gz seqfile");
      else if (status != eslOK)        p7_Fail("Unexpected error %d opening input sequence file %s\n", status, globals->queryfile);
      esl_sqfile_SetDigital(qf.sfp, globals->abcAA);
    }
  }
  globals->qbuild = (qf.hfp == NULL);
  globals->qseqs  = (qf.sfp != NULL);

  /*****************************************************************
   * Target
   */

  if (esl_opt_IsOn(go, "--tformat")) {
    dbfmt = esl_sqio_EncodeFormat(esl_opt_GetString(go, "--tformat"));
    if (dbfmt == eslSQFILE_UNKNOWN) p7_Fail("%s is not a recognized sequence database file format\n", esl_opt_GetString(go, "--tformat"));
  }

  status = esl_sqfile_Open(globals->dbfile, dbfmt, p7_SEQDBENV, &globals->dbfp);
  if      (status == eslENOTFOUND) p7_Fail("Failed to open sequence file %s for reading\n",          globals->dbfile);
  else if (status == eslEFORMAT)   p7_Fail("Sequence file %s is empty or misformatted\n",            globals->dbfile);
  else if (status == eslEINVAL)    p7_Fail("Can't autodetect format of a stdin or .gz seqfile");
  else if (status != eslOK)        p7_Fail("Unexpected error %d opening sequence file %s\n", status, globals->dbfile);

  if      (strcmp(esl_opt_GetString(go, "--strand"), "both")  == 0) globals->strands = p7_STRAND_BOTH;
  else if (strcmp(esl_opt_GetString(go, "--strand"), "plus")  == 0) globals->strands = p7_STRAND_TOPONLY;
  else if (strcmp(esl_opt_GetString(go, "--strand"), "minus") == 0) globals->strands = p7_STRAND_BOTTOMONLY;
  else p7_Fail("Unrecognized argument for --strand ('%s'). Only 'both', 'plus', and 'minus' allowed.", esl_opt_GetString(go, "--strand"));

  /* -Z gives the residue count E-values use, in megabases, for each strand
   * searched. */
  if (esl_opt_IsUsed(go, "-Z")) {
    globals->z_nres = 1000000 * esl_opt_GetReal(go, "-Z");
    if (globals->strands == p7_STRAND_BOTH) globals->z_nres *= 2;
  }

  /* --splice needs the target's SSI index. The residue count E-values use is
   * known before the search, from -Z or the SSI index, so every lane's
   * pipeline holds it from the start and its running E-value check uses the
   * final count. Default and --fs searches sum the count while searching. */
  if (esl_opt_IsUsed(go, "--splice")) {
    ssistatus = esl_sqfile_OpenSSI(globals->dbfp, NULL);
    if (ssistatus != eslOK) p7_Fail("An SSI file is required for splicing. Create SSI using 'esl-sfetch --index %s' \n", globals->dbfile);

    if (globals->z_nres >= 0) globals->fixed_nres = globals->z_nres;
    else                      globals->fixed_nres = ssi_target_residues(globals->dbfp, globals->dbfile, globals->strands);
  }

  /* the target is DNA, translated to amino acids */
  globals->abcDNA = esl_alphabet_Create(eslDNA);
  esl_sqfile_SetDigital(globals->dbfp, globals->abcDNA); //ReadBlock requires knowledge of the alphabet to decide how best to read blocks

  /* Set up the genetic code. Default = NCBI 1, the standard code; allow ORFs to start at any aa   */
  codon_table = esl_opt_GetInteger(go, "--ct");
  globals->gcode = esl_gencode_Create(globals->abcDNA, globals->abcAA);
  esl_gencode_Set(globals->gcode, codon_table);  // default = 1, the standard genetic code

  if      (esl_opt_GetBoolean(go, "-m"))   esl_gencode_SetInitiatorOnlyAUG(globals->gcode);
  else if (! esl_opt_GetBoolean(go, "-M")) esl_gencode_SetInitiatorAny(globals->gcode);      // note this is the default, if neither -m nor -M are set

  /*****************************************************************
   * Outputs
   */

  if (esl_opt_IsOn(go, "-o"))           { if ((globals->ofp       = fopen(esl_opt_GetString(go, "-o"),           "w")) == NULL)  p7_Fail("Failed to open output file %s for writing\n",    esl_opt_GetString(go, "-o")); }
  if (esl_opt_IsOn(go, "--tblout"))     { if ((globals->tblfp     = fopen(esl_opt_GetString(go, "--tblout"),     "w")) == NULL)  esl_fatal("Failed to open tabular per-seq output file %s for writing\n", esl_opt_GetString(go, "--tblout")); }
  if (esl_opt_IsOn(go, "--exontblout")) { if ((globals->exontblfp = fopen(esl_opt_GetString(go, "--exontblout"), "w")) == NULL)  esl_fatal("Failed to open tabular per-seq exon output file %s for writing\n", esl_opt_GetString(go, "--exontblout")); }
  if (esl_opt_IsOn(go, "--fstblout"))   { if ((globals->fstblfp   = fopen(esl_opt_GetString(go, "--fstblout"),   "w")) == NULL)  esl_fatal("Failed to open tabular per-ali frameshift file %s for writing\n", esl_opt_GetString(go, "--fstblout")); }
  if ((qf.afp != NULL || qf.sfp != NULL) && esl_opt_IsOn(go, "--hmmout") && (globals->hmmoutfp = fopen(esl_opt_GetString(go, "--hmmout"), "w")) == NULL)
    p7_Fail("Failed to open HMM file %s for writing", esl_opt_GetString(go, "--hmmout"));

  if (esl_opt_GetBoolean(go, "--notextw")) globals->textw = 0;
  else                                     globals->textw = esl_opt_GetInteger(go, "--textw");

  p7_banner(globals->ofp, go->argv[0], banner);
  output_header(globals->ofp, go, globals->queryfile, globals->dbfile);

  /*****************************************************************
   * Setup
   */

#ifdef HMMER_THREADS
  globals->ncpus = ESL_MIN(esl_opt_GetInteger(go, "--cpu"), esl_threads_GetCPUCount());
#endif

  if (esl_opt_IsUsed(go, "--block_length")) globals->block_length = esl_opt_GetInteger(go, "--block_length");
  globals->use_fs = (esl_opt_IsUsed(go, "--fs") || esl_opt_IsUsed(go, "--fsonly"));
  globals->splice = esl_opt_IsUsed(go, "--splice");
  if (globals->splice) globals->max_intron = esl_opt_GetInteger(go, "--max_intron");


  /*****************************************************************
   * Search
   */

  /* search the queries a batch at a time, one pass over the target per batch */
  search_batches(globals, &qf);

  /*****************************************************************
   * Finish
   */

  if (globals->tblfp)      p7_tophits_TabularTail(globals->tblfp,      "bathsearch", p7_SEARCH_SEQS, globals->queryfile, globals->dbfile, go);
  if (globals->fstblfp)    p7_tophits_TabularTail(globals->fstblfp,    "bathsearch", p7_SEARCH_SEQS, globals->queryfile, globals->dbfile, go);
  if (globals->exontblfp)  p7_tophits_TabularTail(globals->exontblfp,  "bathsearch", p7_SEARCH_SEQS, globals->queryfile, globals->dbfile, go);
  if (globals->ofp)      { if (fprintf(globals->ofp, "[ok]\n") < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed"); }

  if (qf.hfp) p7_hmmfile_Close(qf.hfp);
  esl_sqfile_Close(globals->dbfp);
  esl_alphabet_Destroy(globals->abcAA);
  esl_alphabet_Destroy(globals->abcDNA);
  esl_gencode_Destroy(globals->gcode);

  if (globals->ofp != stdout) fclose(globals->ofp);
  if (globals->tblfp)         fclose(globals->tblfp);
  if (globals->exontblfp)     fclose(globals->exontblfp);
  if (globals->fstblfp)       fclose(globals->fstblfp);

  if (qf.afp)        esl_msafile_Close(qf.afp);
  if (qf.sfp)        esl_sqfile_Close(qf.sfp);
  if (globals->hmmoutfp)      fclose(globals->hmmoutfp);

  return eslOK;
}

/*****************************************************************
 * The search driver.
 * The workers first build each query's profiles, longest query first,
 * while the reader fills a small ring of block slots. A free worker
 * translates a whole slot once (both strands) into shared, read-only ORFs
 * and reverse-complemented DNA. A unit of work is one query over one
 * translated slot; a query's state (profiles, pipeline, hit list) is a
 * lane, used by one worker at a time, so nothing is copied per thread.
 * A query starts with enough lanes that every worker has one, and gets more
 * while workers would otherwise wait. A slot is freed when every query has
 * run on it. A query runs on slots
 * once its profiles are built.
 *
 * Without worker threads (--cpu 0) there is one slot and one lane per
 * query: the profiles are built first, then each block is read,
 * translated and searched with every query in turn.
 *****************************************************************/

typedef struct {
  P7_HMM          *hmm;         /* the query's HMM; NULL until built from <msa> or <sq>  */
  ESL_MSA         *msa;         /* alignment to build the HMM from, or NULL              */
  ESL_SQ          *sq;          /* sequence to build the HMM from, or NULL               */
  char            *hmmtext;     /* --hmmout: the built HMM as written to the file, or NULL */
  P7_BG           *bg;
  P7_PROFILE      *gm;
  P7_OPROFILE     *om;
  P7_CDN_ALIDATA   *adata;
  P7_CDN_OPROFILE  *om_cdn3;
  P7_CDN_OPROFILE  *om_cdn5;
  P7_SCOREDATA    *scoredata;
  const ESL_GENCODE *gcode;
  P7_TOPHITS      *th;          /* merged hits, after the threshold: query_merge_lanes() */
  P7_PIPELINE     *pli;         /* merged pipeline counts                               */
  P7_HMM_WINDOWLIST *hw;        /* --splice: merged exon seeds                          */
  int64_t          searched;    /* residues the lanes searched                          */
  int64_t          resCnt;      /* residue count the E-values use                       */
  P7_CDN_PROFILE  *gm_cdn1;     /* --splice: one-codon profile: query_splice_prepare() */
  P7_TOPHITS      *seed_hits;   /* --splice: hits from the exon seeds                   */
  SPLICE_GRAPH   **graphs;      /* --splice: [ngraphs] graphs to splice                 */
  int              ngraphs;
  P7_TOPHITS     **new_hits;    /* --splice: [ngraphs] new hits from splicing each graph */
  uint64_t         nreported_dec;  /* --splice: hits splicing made unreported, summed over graphs  */
  uint64_t         nincluded_dec;  /* --splice: hits splicing made not included, summed over graphs */
  int              graphs_left; /* --splice: graphs not yet spliced                     */
  int              graphs_ready; /* --splice: graphs ready to splice whose splicing has not started */
} BATCH_QUERY;

enum { SLOT_FREE = 0, SLOT_READING, SLOT_READ, SLOT_TRANSLATING, SLOT_READY };

/* WINDOW_BOUNDS: which part of a window is translated, and which of its
 * ORFs it owns, in positions on its sequence. A long sequence is read as
 * overlapping windows, so an ORF near a cut appears in two of them; each
 * ORF is searched in exactly one. A window owns a top-strand ORF if the last
 * base of the codon after it lies in (prev_trans_end, trans_end], or past
 * <trans_end> when the window reaches the sequence end or the ORF's frame is
 * in <top_nostop>. It owns a bottom-strand ORF if the ORF's start lies in
 * (bot_lo, bot_hi] for its frame. Frames are indexed by the position of a
 * codon's first base mod 3: a top ORF's start, a bottom ORF's start-2. */
typedef struct {
  int64_t trans_start;          /* first position translated                    */
  int64_t trans_end;            /* last position translated, and the end of the window's own part */
  int64_t prev_trans_end;       /* the previous window's trans_end, or 0        */
  int     at_seq_end;           /* the window reaches the end of its sequence   */
  int8_t  top_nostop[3];        /* top frames with no stop codon within BATH_RESTART_CAP of the end: their ORFs past trans_end are searched here, in two pieces */
  int64_t bot_lo[3], bot_hi[3]; /* per frame, the bottom-strand ORF starts the window owns */
} WINDOW_BOUNDS;

/* WINDOW_CARRY: what the reader carries from one block to the next: the
 * sequences read so far and, when a window continues into the next block,
 * that window, the residues of overlap, and the next window's translation
 * start and ownership bounds (see WINDOW_BOUNDS). */
typedef struct {
  int64_t nseqs;                /* target sequences read so far in the pass     */
  ESL_SQ *window;               /* the last window read, kept when it continues */
  int     complete;             /* FALSE if the last window continues           */
  int     C;                    /* residues of overlap                          */
  int64_t trans_start;
  int64_t prev_trans_end;
  int64_t bot_lo[3];
} WINDOW_CARRY;

/* TARGET_SLOT: one place in the ring of slots: a block of the target and
 * its translations, read once, translated once, then searched by every
 * query of the batch. */
typedef struct {
  ESL_SQ_BLOCK   *block;          /* DNA windows from the reader                  */
  ESL_SQ_BLOCK   *revcomp;        /* the same windows reverse-complemented, for the bottom strand */
  WINDOW_BOUNDS  *bounds;         /* [BLOCK_SIZE] where each window is translated and which ORFs it owns */
  ESL_ORF_BLOCK  *orf[2];         /* ORFs of all windows: [0] top, [1] bottom     */
  int            *orf_start[2];   /* [count+1] first ORF of each window in orf[]  */
  int             orf_start_alloc;
  int             state;          /* SLOT_FREE, SLOT_READING, SLOT_READ, SLOT_TRANSLATING or SLOT_READY */
  int             nquery_done;    /* queries that have finished on this slot; at nq it is freed */
  unsigned char  *query_started;  /* [nq] a worker has taken the query for this slot */
  int64_t         block_idx;      /* the block's number in the pass, in read order */
} TARGET_SLOT;

/* BATCH_SEARCH: the state of the search, shared by the main thread, the
 * reader and the workers. */
typedef struct {
  const SEARCH_GLOBALS *globals;  /* the run's settings */

  /* threads */
#ifdef HMMER_THREADS
  pthread_mutex_t  lock;
  pthread_cond_t   cv_wk;       /* workers wait here for something to run or translate */
  pthread_cond_t   cv_rd;       /* the reader waits here for a free slot               */
  pthread_cond_t   cv_out;      /* the main thread waits here for a query to be finished */
  pthread_t       *tid;         /* worker threads of the pass                           */
  struct batch_worker_s *wk;     /* [nworkers]                                           */
  int              nworkers;    /* workers in the pass                                  */
#endif

  /* the batch's queries */
  int              nq;          /* queries in the batch                                 */
  BATCH_QUERY     *bquery;      /* [nq]                                                 */
  int             *order;       /* [nq] queries by length, longest first: the order workers take every task of a query in */
  int              fs_margin;   /* DNA kept on each side of the translated part, for --fs windows */
  int              nbuild;      /* queries whose profile building has started           */
  int              nbuilt;      /* queries whose profiles are built                     */
  unsigned char   *built;       /* [nq] the query's profiles and first lanes are ready  */
  int64_t         *blocks_done; /* [nq] blocks the query has been run on                */
  unsigned char   *search_done; /* [nq] the query's search is finished                  */
  int              nsearch_done; /* queries whose search is finished                    */
  unsigned char   *merging;     /* [nq] the query's merge has started                   */
  int              nmerge;      /* queries whose merge has started                      */
  unsigned char   *finished;    /* [nq] the workers are done with the query: merged, and with --splice spliced */
  int              nfinished;   /* queries finished                                     */
  int              ngraphs_ready; /* --splice: graphs ready to splice whose splicing has not started, over all queries */

  /* the queries' lanes */
  int              start_lanes; /* lanes a query starts with: states that can run it at the same time */
  int              max_lanes;   /* most lanes a query can have; stride of lane[] and lane_busy[]      */
  int             *nlanes;      /* [nq] lanes each query has                            */
  QUERY_LANE      *lane;        /* [nq*max_lanes] one state per query lane              */
  unsigned char   *lane_busy;   /* [nq*max_lanes] a worker is using the lane            */

  /* the reader and its slots */
  int              nslots;      /* slots in the ring                                    */
  TARGET_SLOT       *slot;        /* [nslots] target blocks, each read and translated once */
  int64_t          nblocks;     /* blocks the reader has handed to the workers          */
  int              reader_done; /* the reader is done with the pass                     */
  int64_t          nseqs;       /* target sequences in the pass, set when the reader is done */
  ID_LENGTH_LIST  *id_length_list;  /* target sequence lengths, complete when the reader is done */
} BATCH_SEARCH;

/* BATCH_WORKER: a worker's own tools, which no query owns. The main thread
 * uses one too when there are no worker threads (batch_pass_serial()). */
typedef struct batch_worker_s {
  BATCH_SEARCH          *bsearch;   /* the batch search it works for         */
  ESL_GENCODE_WORKSTATE *wrk;       /* translation workstate, for translating slots */
  P7_PIPELINE           *ws;        /* DP workspace lent to the lane being run */
  SPLICE_WORKER_INFO   *sp;         /* --splice: splicing workspace, created on first use */
  P7_BUILDER           *bld;        /* builder for queries given as alignments or sequences, created on first use */
  P7_BG                *bldbg;      /* its null model */
  int                   sp_k;       /* query whose profiles <sp> holds, -1 for none */
} BATCH_WORKER;

/* A pipeline's DP workspace (its DP matrices, domain definition and RNG) is
 * only live during one p7_Pipeline_BATH() call (the RNG is reseeded per
 * region), so lanes hold none and borrow their worker's for each unit of
 * work. This swaps every workspace field of P7_PIPELINE: a workspace field
 * added there must be added here, or lanes would share it. */
static void
pipeline_swap_workspace(P7_PIPELINE *a, P7_PIPELINE *b)
{
  ESL_SWAP(a->oxf,    b->oxf,    P7_OMX *);
  ESL_SWAP(a->oxb,    b->oxb,    P7_OMX *);
  ESL_SWAP(a->chk,    b->chk,    P7_CHKOMX *);
  ESL_SWAP(a->oat,    b->oat,    P7_OATMX *);
  ESL_SWAP(a->oxf_fs, b->oxf_fs, P7_OMX *);
  ESL_SWAP(a->oxb_fs, b->oxb_fs, P7_OMX *);
  ESL_SWAP(a->oat_fs, b->oat_fs, P7_OATMX *);
  ESL_SWAP(a->ov3,    b->ov3,    P7_OIVX *);
  ESL_SWAP(a->ov5,    b->ov5,    P7_OIVX *);
  ESL_SWAP(a->r,      b->r,      ESL_RANDOMNESS *);
  ESL_SWAP(a->ddef,   b->ddef,   P7_DOMAINDEF *);
}

/* After a unit, a worker's three DP matrices that grow with the window (the
 * checkpointed matrix, the OA trace planes and, with --fs, the frameshift
 * OA trace planes) go back to their starting size. They grow to the largest
 * window a unit meets, and would otherwise stay that large in every worker
 * for the rest of the search. */
static void
pipeline_reset_workspace(P7_PIPELINE *ws)
{
  p7_chkomx_Destroy(ws->chk);
  ws->chk = p7_chkomx_Create(100, 100, p7_chk_BlockRows(100, 100, 1, p7X_NSCELLS), 1, p7X_NSCELLS, p7_CHK_BACKWARD);
  if (ws->chk == NULL) p7_Fail("out of memory resetting a worker's checkpointed DP matrix");

  p7_oatmx_Destroy(ws->oat);
  ws->oat = p7_oatmx_Create(100, 100, p7OAT_NPLANES, 1);
  if (ws->oat == NULL) p7_Fail("out of memory resetting a worker's OA trace planes");

  if (ws->oat_fs) {
    p7_oatmx_Destroy(ws->oat_fs);
    ws->oat_fs = p7_oatmx_Create(100, 100, p7OAT_NPLANES_FS, 1);
    if (ws->oat_fs == NULL) p7_Fail("out of memory resetting a worker's frameshift OA trace planes");
  }
}

/* Prepare lane <l> of query <k>: the state one run of the query on a slot
 * needs. Every lane gets its own null model, seed list, hit list and
 * pipeline, and its own copy of the optimized profile, which the search
 * reconfigures for each ORF; the query's own profile stays as built. Lane 0
 * uses the query's generic profile, --fs profiles and score data; later lanes
 * get clones of them (a shallow one of the generic profile). The caller holds
 * the lane, or runs before the workers start. */
static void
lane_prepare(BATCH_SEARCH *bsearch, int k, int l)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  BATCH_QUERY          *bquery  = bsearch->bquery + k;
  QUERY_LANE           *lane    = bsearch->lane + k * bsearch->max_lanes + l;
  P7_PIPELINE          *tmp;
  int                   status;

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
  pipeline_swap_workspace(lane->pli, tmp);
  p7_pipeline_Destroy_BATH(tmp);
  lane->pli->strands      = globals->strands;
  lane->pli->block_length = globals->block_length;
  if (globals->fixed_nres) lane->pli->nres = globals->fixed_nres;   /* the pipeline's running E-value check uses the final count from the start */
  return;

 ERROR:
  p7_Fail("Failed to prepare lane %d of query %s (out of memory?)\n", l, bquery->hmm->name);
}

/* Free what lane <l> of query <k> owns once its results are merged: its
 * pipeline, hit list, seed list, null model and copy of the optimized
 * profile, and for lanes after the first the clones lane_prepare() made of
 * the query's generic profile, --fs profiles and score data. Lane 0's
 * profiles are the query's own and stay. */
static void
lane_free(BATCH_SEARCH *bsearch, int k, int l)
{
  QUERY_LANE *lane = bsearch->lane + k * bsearch->max_lanes + l;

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

/* Check that query HMM <hmm> can be searched as asked: it needs E-value
 * statistics, and with --fs frameshift statistics from the codon table in
 * use. Without --fs, its frameshift fields are cleared. */
static void
check_query_hmm(const SEARCH_GLOBALS *globals, P7_HMM *hmm)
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
    if( hmm->ct != globals->gcode->transl_table)  p7_Fail("Requested codon translation tabel ID %d does not match the codon translation tabel ID of the HMM file %s. Please either run bathsearch with option '--ct %d' or run bathconvert with option '--ct %d'.\n", globals->gcode->transl_table, globals->queryfile, hmm->ct, globals->gcode->transl_table);
  } else {
    if( !(hmm->flags & p7H_STATS) )
      p7_Fail("HMM file %s has no E-value statistics, which bathsearch requires.\nRebuild with 'bathbuild' (without --nostats), or add them with 'bathconvert --addstats new_file.bhmm %s'.\n", globals->queryfile, globals->queryfile);

    hmm->fs = FALSE;
    hmm->fsprob = 0.;
  }
}

/* Build query <k>'s HMM from its alignment or sequence with worker <wk>'s
 * builder (p7_builder_BuildOne()). The HMM is then written in the HMM file
 * format to memory and read back, so that its values are rounded as in an
 * HMM file, as if it had been built with bathbuild and read from the file;
 * with --hmmout that text is kept for the main thread to write. */
static void
query_build_hmm(BATCH_SEARCH *bsearch, BATCH_WORKER *wk, int k)
{
  ESL_GETOPTS  *go     = bsearch->globals->go;
  BATCH_QUERY  *bquery = bsearch->bquery + k;
  const char   *name   = (bquery->msa != NULL) ? bquery->msa->name : bquery->sq->name;   /* for messages */
  P7_HMM       *hmm    = NULL;
  ESL_ALPHABET *abc    = bsearch->globals->abcAA;
  P7_HMMFILE   *hfp    = NULL;
  char         *text   = NULL;
  size_t        n      = 0;
  FILE         *fp;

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
  check_query_hmm(bsearch->globals, bquery->hmm);
}

/* Prepare query <k> for the search: its HMM first if it came as an alignment
 * or sequence (query_build_hmm(), with worker <wk>'s builder), then its null
 * model, its profiles (with --fs, the codon profiles too), the score data
 * that turns ORF hits into DNA windows, and its first lanes. Called by one
 * worker per query, or before the pass without workers. */
static void
query_prepare(BATCH_SEARCH *bsearch, BATCH_WORKER *wk, int k)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  BATCH_QUERY          *bquery  = bsearch->bquery + k;
  P7_HMM               *hmm;
  P7_CDN_PROFILE       *gm_cdn3 = NULL;
  P7_CDN_PROFILE       *gm_cdn5 = NULL;
  int                   l;

  /* The HMM, if the query came as an alignment or sequence. */
  if (bquery->hmm == NULL) query_build_hmm(bsearch, wk, k);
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
  for (l = 0; l < bsearch->nlanes[k]; l++) lane_prepare(bsearch, k, l);
  return;

 ERROR:
  p7_Fail("Failed to prepare the profiles of query %s (out of memory?)\n", hmm->name);
}

/* Keep only the ORFs <ob>->list[first..] that their window owns (see
 * WINDOW_BOUNDS, the window's bounds <wn>); <wstart> is the window's first
 * position on its sequence, and <bottom> says which strand the ORFs are on.
 * The kept ORFs move down over the dropped ones and the list shrinks; their
 * residues stay where they are. */
static void
window_keep_owned(ESL_ORF_BLOCK *ob, int first, const WINDOW_BOUNDS *wn, int64_t wstart, int bottom)
{
  const ESL_ORF *o;
  int64_t        start, anchor;
  int            i, ph, keep;
  int            n = first;

  for (i = first; i < ob->count; i++) {
    o     = ob->list + i;
    start = wstart + o->start - 1;

    /* Top strand: owned if the last base of the codon after the ORF lies in
     * (prev_trans_end, trans_end], or past trans_end when the window reaches
     * its sequence's end or the ORF's frame has no stop within the cap. */
    if (! bottom) {
      anchor = wstart + o->end - 1 + 3;
      keep   = (anchor > wn->prev_trans_end && (anchor <= wn->trans_end || wn->at_seq_end || wn->top_nostop[start % 3]));
    }

    /* Bottom strand: owned if the ORF's start lies in (bot_lo, bot_hi] for
     * its frame, (start - 2) mod 3. */
    else {
      ph   = (start + 1) % 3;
      keep = (start > wn->bot_lo[ph] && start <= wn->bot_hi[ph]);
    }

    if (keep) ob->list[n++] = *o;
  }
  ob->count = n;
}

/* Translate every window of slot <sl>'s block once, on the strands searched,
 * into the slot's two ORF lists (orf[0] top, orf[1] bottom), keeping only the
 * ORFs each window owns (WINDOW_BOUNDS). Every query of the batch then
 * searches these lists. Window i's ORFs on strand s are
 * orf[s]->list[orf_start[s][i] .. orf_start[s][i+1]-1]. Worker <wk> lends its
 * translation workstate. */
static void
slot_translate(BATCH_SEARCH *bsearch, BATCH_WORKER *wk, TARGET_SLOT *sl)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  ESL_SQ_BLOCK         *b       = sl->block;
  ESL_SQ               *dna, *rc;
  WINDOW_BOUNDS        *wn;
  int64_t               tbeg, tend;
  int                   i;
  int                   status;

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
    dna  = b->list + i;
    rc   = sl->revcomp->list + i;
    wn   = sl->bounds + i;
    tbeg = wn->trans_start - dna->start + 1;   /* translated part, in window positions */
    tend = wn->trans_end   - dna->start + 1;

    /* The pipeline records L in each hit's alignment display; the window's
     * length stands in until the merge sets the sequence's full length
     * (assign_Lengths()). */
    dna->L = dna->n;
    sl->orf_start[0][i] = sl->orf[0]->count;
    sl->orf_start[1][i] = sl->orf[1]->count;

    /* Top strand: translate the translated part, then drop the ORFs this
     * window doesn't own. A part shorter than a codon has no ORFs. */
    if (globals->strands != p7_STRAND_BOTTOMONLY) {
      wk->wrk->orf_block = sl->orf[0];
      if (tend - tbeg >= 2) esl_gencode_ProcessRange(globals->gcode, wk->wrk, dna, tbeg, tend);
      window_keep_owned(sl->orf[0], sl->orf_start[0][i], wn, dna->start, 0);
    }

    /* Bottom strand: the same on the reverse-complemented window, over the
     * mirrored part. */
    if (globals->strands != p7_STRAND_TOPONLY) {
      esl_sq_Reuse(rc);
      esl_sq_Copy(dna, rc);
      esl_sq_ReverseComplement(rc);
      wk->wrk->orf_block = sl->orf[1];
      if (tend - tbeg >= 2) esl_gencode_ProcessRange(globals->gcode, wk->wrk, rc, dna->n - tend + 1, dna->n - tbeg + 1);
      window_keep_owned(sl->orf[1], sl->orf_start[1][i], wn, dna->start, 1);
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

/* Search slot <sl> with query lane <li>: one unit of work. The lane borrows
 * worker <wk>'s DP workspace (DP matrices, domain definition, RNG) for the
 * slot. For each window and strand searched, the pipeline gets a view of
 * that window's ORFs in the slot's shared lists, not a copy. Afterwards the
 * worker's DP matrices go back to their starting size
 * (pipeline_reset_workspace()). */
static void
lane_search(BATCH_SEARCH *bsearch, BATCH_WORKER *wk, TARGET_SLOT *sl, int li)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  QUERY_LANE           *lane    = bsearch->lane + li;
  ESL_ORF_BLOCK         v       = { 0 };
  ESL_SQ               *dna;
  int                   i, st, n, strand;

  pipeline_swap_workspace(lane->pli, wk->ws);   /* borrow the worker's DP workspace */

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

  pipeline_swap_workspace(lane->pli, wk->ws);   /* give it back */
  pipeline_reset_workspace(wk->ws);
}

/* Merge query <k>'s lanes once its search is finished: compute E-values,
 * merge hits, pipeline counts and exon seeds, remove duplicates and apply
 * the thresholds. The lanes are freed. The results go in bsearch->bquery[k]
 * (th, pli, hw, searched, resCnt) for the splice step and the output. Run by
 * a worker, or by the main thread without workers, after the reader is
 * done, so bsearch->nseqs and bsearch->id_length_list are final. */
static void
query_merge_lanes(BATCH_SEARCH *bsearch, int k)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  BATCH_QUERY          *bquery  = bsearch->bquery + k;
  QUERY_LANE           *lanes   = bsearch->lane + k * bsearch->max_lanes;   /* this query's lanes */
  P7_TOPHITS           *th      = NULL;
  P7_PIPELINE          *pli     = NULL;
  int64_t               searched = 0;
  int64_t               resCnt;
  int                   l;

  /* The counts: target sequences once, on the first lane; the residues the
   * lanes searched; and the residue count the E-values use: --splice's fixed
   * count, else -Z, else what was searched. */
  lanes[0].pli->nseqs = bsearch->nseqs;
  for (l = 0; l < bsearch->nlanes[k]; l++) searched += lanes[l].nres_searched;
  if      (globals->fixed_nres)   resCnt = globals->fixed_nres;
  else if (globals->z_nres >= 0) resCnt = globals->z_nres;
  else                            resCnt = searched;

  /* Each lane's E-values. */
  for (l = 0; l < bsearch->nlanes[k]; l++)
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
  for (l = 0; l < bsearch->nlanes[k]; l++) {
    if (p7_tophits_Merge(th, lanes[l].th)   != eslOK) goto ERROR;
    if (p7_pipeline_Merge(pli, lanes[l].pli) != eslOK) goto ERROR;
    if (globals->splice && p7_hmmwindow_Merge(bquery->hw, lanes[l].hw) != eslOK) goto ERROR;
    lane_free(bsearch, k, l);
  }
  pli->nres = searched;   /* the lanes' pli->nres may each hold the fixed count; report what was searched */

  /* Sort, give the hits their sequences' full lengths (--splice does that
   * after splicing), remove duplicates, and apply the thresholds. */
  p7_tophits_SortBySeqidxAndAlipos(th);
  if (! globals->splice) assign_Lengths(th, bsearch->id_length_list);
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

/* Prepare query <k> for splicing (--splice), after query_merge_lanes():
 * build the one-codon profile, fetch the hits of the exon seeds, and build
 * all of the query's splice graphs. The results go in bsearch->bquery[k]
 * (gm_cdn1, seed_hits, graphs, ngraphs, new_hits, graphs_left). Run by the
 * worker that merged the query, or by the main thread without workers. Only
 * for queries with hits. */
static void
query_splice_prepare(BATCH_SEARCH *bsearch, int k)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  BATCH_QUERY          *bquery  = bsearch->bquery + k;
  P7_TOPHITS           *th      = bquery->th;
  int                   g;
  int                   status;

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

/* Splice graph <g> of query <k> with worker <wk>'s splicing workspace, which
 * holds the profiles of query <wk->sp_k>. The workspace is created on first
 * use and given query <k> if it holds another. The graph's new hits go in
 * bquery->new_hits[g]; the counts of hits splicing made unreported or not
 * included are left in wk->sp->nreported_dec and nincluded_dec for the
 * caller to add to the query's. The graph is freed. */
static void
query_splice_graph(BATCH_SEARCH *bsearch, BATCH_WORKER *wk, int k, int g)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  BATCH_QUERY          *bquery  = bsearch->bquery + k;
  SPLICE_WORKER_INFO   *sp;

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

/* Once all of query <k>'s graphs are spliced, add their new hits in graph
 * order, take off the hits splicing made unreported or not included, free
 * the seed hits, set target lengths, remove duplicates and sort the hits for
 * output. Run by the worker that spliced the query's last graph (or prepared
 * a query with none), or by the main thread without workers. */
static void
query_splice_merge(BATCH_SEARCH *bsearch, int k)
{
  BATCH_QUERY *bquery    = bsearch->bquery + k;
  P7_TOPHITS  *th        = bquery->th;
  P7_TOPHITS  *seed_hits = bquery->seed_hits;
  int          g, h;

  /* Add each graph's new hits, in graph order, and take off the hits
   * splicing made unreported or not included. */
  for (g = 0; g < bquery->ngraphs; g++) {
    if (p7_tophits_Merge(th, bquery->new_hits[g]) != eslOK) goto ERROR;
    p7_tophits_Destroy(bquery->new_hits[g]);
  }
  th->nreported -= bquery->nreported_dec;
  th->nincluded -= bquery->nincluded_dec;

  /* Free the graph array and the seed hits. Seed hits have ndom = 0, so
   * p7_tophits_Destroy() leaves their domain's trace and score arrays. */
  free(bquery->new_hits);
  free(bquery->graphs);

  for (h = 0; h < seed_hits->N; h++) {
    p7_trace_fs_Destroy(seed_hits->unsrt[h].dcl->tr);
    free(seed_hits->unsrt[h].dcl->scores_per_pos);
    free(seed_hits->unsrt[h].dcl->k_per_pos);
  }
  p7_tophits_Destroy(seed_hits);

  bquery->new_hits  = NULL;
  bquery->graphs    = NULL;
  bquery->seed_hits = NULL;

  /* Sort, give the hits their sequences' full lengths, remove duplicates,
   * and sort for output. */
  p7_tophits_SortBySeqidxAndAlipos(th);
  assign_Lengths(th, bsearch->id_length_list);
  p7_tophits_RemoveDuplicates(th, bquery->pli->use_bit_cutoffs);
  p7_tophits_SortBySortkey(th);
  return;

 ERROR:
  p7_Fail("Failed to merge the spliced hits of query %s (out of memory?)\n", bquery->hmm->name);
}

#ifdef HMMER_THREADS
/* The workers are done with query <k>: the main thread can write it. Called
 * with the lock held. */
static void
scan_finish(BATCH_SEARCH *bsearch, int k)
{
  bsearch->finished[k] = 1;
  pthread_cond_signal(&bsearch->cv_out);
  if (++bsearch->nfinished == bsearch->nq) pthread_cond_broadcast(&bsearch->cv_wk);
}

/* A run of query <k> on a block is done. Once the reader is done and the
 * query has run on every block, its search is finished and it is ready to
 * merge. Called with the lock held. */
static void
scan_block_done(BATCH_SEARCH *bsearch, int k)
{
  if (++bsearch->blocks_done[k] == bsearch->nblocks && bsearch->reader_done) {
    bsearch->search_done[k] = 1; bsearch->nsearch_done++;
    pthread_cond_signal(&bsearch->cv_wk);
  }
}

/* Worker task 0, build: build the next query's profiles, longest query
 * first (and first its HMM, if it came as an alignment or sequence); its
 * search waits on them. Called with the lock held, and returns with it held.
 * Returns TRUE if there was a query to build. */
static int
worker_try_build(BATCH_SEARCH *bsearch, BATCH_WORKER *wk)
{
  int k;

  /* Take the next query in build order. */
  if (bsearch->nbuild == bsearch->nq) return FALSE;
  k = bsearch->order[bsearch->nbuild++];
  pthread_cond_signal(&bsearch->cv_wk);

  /* Prepare it, outside the lock. */
  pthread_mutex_unlock(&bsearch->lock);
  query_prepare(bsearch, wk, k);
  pthread_mutex_lock(&bsearch->lock);

  /* Mark it built; once every query is built, wake a reader waiting for
   * every HMM (batch_pass()). */
  bsearch->built[k] = 1;
  if (++bsearch->nbuilt == bsearch->nq)
    pthread_cond_signal(&bsearch->cv_rd);
  pthread_cond_signal(&bsearch->cv_wk);
  return TRUE;
}

/* Worker task 1, translate: translate the oldest slot the reader has filled;
 * the queries search its translation. Called with the lock held, and returns
 * with it held. Returns TRUE if there was a slot to translate. */
static int
worker_try_translate(BATCH_SEARCH *bsearch, BATCH_WORKER *wk)
{
  TARGET_SLOT *sl;
  int          j;
  int          best = -1;

  /* Find the oldest slot the reader has filled. */
  for (j = 0; j < bsearch->nslots; j++)
    if (bsearch->slot[j].state == SLOT_READ && (best < 0 || bsearch->slot[j].block_idx < bsearch->slot[best].block_idx))
      best = j;
  if (best < 0) return FALSE;

  /* Claim it, and wake another worker. */
  sl = bsearch->slot + best;
  sl->state = SLOT_TRANSLATING;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Translate it, outside the lock. */
  pthread_mutex_unlock(&bsearch->lock);
  slot_translate(bsearch, wk, sl);
  pthread_mutex_lock(&bsearch->lock);

  /* The queries can now search it. */
  sl->state = SLOT_READY;
  return TRUE;
}

/* Worker task 2, search: run the longest query that still has to run on the
 * oldest translated slot and has a free lane. Results don't depend on the
 * order a query sees slots in. Called with the lock held, and returns with
 * it held. Returns TRUE if there was a query to run. */
static int
worker_try_search(BATCH_SEARCH *bsearch, BATCH_WORKER *wk)
{
  TARGET_SLOT *sl;
  int          i, j, k, l;
  int          best   = -1;
  int          pick_k = -1;
  int          li     = -1;

  /* Find the oldest translated slot that some query still has to run on and
   * has a free lane for, taking the longest such query. */
  for (j = 0; j < bsearch->nslots; j++) {
    sl = bsearch->slot + j;
    if (sl->state != SLOT_READY || sl->nquery_done == bsearch->nq) continue;
    if (best >= 0 && sl->block_idx > bsearch->slot[best].block_idx) continue;
    for (i = 0; i < bsearch->nq; i++) {
      k = bsearch->order[i];
      if (sl->query_started[k] || ! bsearch->built[k]) continue;
      for (l = 0; l < bsearch->nlanes[k]; l++)
        if (! bsearch->lane_busy[k * bsearch->max_lanes + l]) break;
      if (l < bsearch->nlanes[k]) { best = j; pick_k = k; li = k * bsearch->max_lanes + l; break; }
    }
  }
  if (best < 0) return FALSE;

  /* Claim the lane and the slot for the query, and wake another worker. */
  sl = bsearch->slot + best;
  bsearch->lane_busy[li]    = 1;
  sl->query_started[pick_k] = 1;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Run the query on the slot, outside the lock. */
  pthread_mutex_unlock(&bsearch->lock);
  lane_search(bsearch, wk, sl, li);
  pthread_mutex_lock(&bsearch->lock);

  /* Free the lane; free the slot once every query has run on it; count the
   * block for the query. */
  bsearch->lane_busy[li] = 0;
  if (++sl->nquery_done == bsearch->nq) {
    sl->state = SLOT_FREE;
    pthread_cond_signal(&bsearch->cv_rd);
  }
  scan_block_done(bsearch, pick_k);
  return TRUE;
}

/* Worker task 3, add a lane: the longest query that still has to run on the
 * oldest translated slot but has all its lanes busy gets another lane, which
 * runs it there. Called with the lock held, and returns with it held.
 * Returns TRUE if a query got a lane. */
static int
worker_try_lane(BATCH_SEARCH *bsearch, BATCH_WORKER *wk)
{
  TARGET_SLOT *sl;
  int          i, j, k, l, li;
  int          best   = -1;
  int          pick_k = -1;

  /* Find the oldest translated slot that some query still has to run on but
   * has no free lane for, and room for another lane, taking the longest such
   * query. */
  for (j = 0; j < bsearch->nslots; j++) {
    sl = bsearch->slot + j;
    if (sl->state != SLOT_READY || sl->nquery_done == bsearch->nq) continue;
    if (best >= 0 && sl->block_idx > bsearch->slot[best].block_idx) continue;
    for (i = 0; i < bsearch->nq; i++) {
      k = bsearch->order[i];
      if (! sl->query_started[k] && bsearch->built[k] && bsearch->nlanes[k] < bsearch->max_lanes) { best = j; pick_k = k; break; }
    }
  }
  if (best < 0) return FALSE;

  /* Give the query a new lane, claim it and the slot, and wake another
   * worker. */
  sl = bsearch->slot + best;
  l  = bsearch->nlanes[pick_k]++;
  li = pick_k * bsearch->max_lanes + l;
  bsearch->lane_busy[li]    = 1;
  sl->query_started[pick_k] = 1;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Prepare the lane and run the query on the slot, outside the lock. */
  pthread_mutex_unlock(&bsearch->lock);
  lane_prepare(bsearch, pick_k, l);
  lane_search(bsearch, wk, sl, li);
  pthread_mutex_lock(&bsearch->lock);

  /* Free the lane; free the slot once every query has run on it; count the
   * block for the query. */
  bsearch->lane_busy[li] = 0;
  if (++sl->nquery_done == bsearch->nq) {
    sl->state = SLOT_FREE;
    pthread_cond_signal(&bsearch->cv_rd);
  }
  scan_block_done(bsearch, pick_k);
  return TRUE;
}

/* Worker task 4, merge and prepare: merge the longest query whose search is
 * finished, then with --splice prepare it for splicing, which makes its
 * graphs ready to splice. The merge frees the query's lanes, and the main
 * thread writes the queries in order as they are finished. Called with the
 * lock held, and returns with it held. Returns TRUE if there was a query to
 * merge. */
static int
worker_try_merge(BATCH_SEARCH *bsearch, BATCH_WORKER *wk)
{
  BATCH_QUERY *bquery;
  int          j;
  int          k = -1;

  /* Take the longest query whose search is finished and whose merge hasn't
   * started, and wake another worker. */
  if (bsearch->nmerge == bsearch->nsearch_done) return FALSE;
  for (j = 0; j < bsearch->nq; j++) {
    k = bsearch->order[j];
    if (bsearch->search_done[k] && ! bsearch->merging[k]) break;
  }
  bsearch->merging[k] = 1;
  bsearch->nmerge++;
  bquery = bsearch->bquery + k;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Merge it, and with --splice prepare it for splicing, outside the lock. A
   * query with no graphs to splice is merged at once. */
  pthread_mutex_unlock(&bsearch->lock);
  query_merge_lanes(bsearch, k);
  if (bsearch->globals->splice && bquery->th->N) {
    query_splice_prepare(bsearch, k);
    if (bquery->ngraphs == 0) query_splice_merge(bsearch, k);
  }
  pthread_mutex_lock(&bsearch->lock);

  /* Make its graphs ready to splice, or finish it. */
  if (bsearch->globals->splice && bquery->th->N && bquery->ngraphs > 0) {
    bquery->graphs_ready         = bquery->ngraphs;
    bsearch->ngraphs_ready += bquery->ngraphs;
    pthread_cond_signal(&bsearch->cv_wk);
  }
  else scan_finish(bsearch, k);
  return TRUE;
}

/* Worker task 5, splice: splice the next graph of the longest query with
 * graphs ready to splice; the worker that splices a query's last graph
 * merges the query's spliced hits. Called with the lock held, and returns
 * with it held. Returns TRUE if there was a graph to splice. */
static int
worker_try_splice(BATCH_SEARCH *bsearch, BATCH_WORKER *wk)
{
  BATCH_QUERY *bquery = NULL;
  int          j, g, last;
  int          k = -1;

  /* Take the next graph of the longest query with graphs ready to splice, and
   * wake another worker. */
  if (bsearch->ngraphs_ready == 0) return FALSE;
  for (j = 0; j < bsearch->nq; j++) {
    k = bsearch->order[j];
    bquery = bsearch->bquery + k;
    if (bquery->graphs_ready > 0) break;
  }
  g = bquery->ngraphs - bquery->graphs_ready;
  bquery->graphs_ready--;
  bsearch->ngraphs_ready--;
  pthread_cond_signal(&bsearch->cv_wk);

  /* Splice it, outside the lock. */
  pthread_mutex_unlock(&bsearch->lock);
  query_splice_graph(bsearch, wk, k, g);
  pthread_mutex_lock(&bsearch->lock);

  /* Add its counts to the query's. The worker that splices the query's last
   * graph merges the spliced hits, outside the lock, then finishes the query. */
  bquery->nreported_dec += wk->sp->nreported_dec;
  bquery->nincluded_dec += wk->sp->nincluded_dec;
  last = (--bquery->graphs_left == 0);
  pthread_mutex_unlock(&bsearch->lock);
  if (last) query_splice_merge(bsearch, k);
  pthread_mutex_lock(&bsearch->lock);
  if (last) scan_finish(bsearch, k);
  return TRUE;
}

/* A worker thread. In each round it takes the highest-priority task there is,
 * in this order: 0 build the next query's profiles, 1 translate the oldest
 * read slot, 2 search, 3 add a lane, 4 merge and prepare, 5 splice
 * (worker_try_*()). It holds the lock while it chooses and lets go while it
 * works, and waits on cv_wk when there is nothing to do. It returns when the
 * reader is done, every query is finished and every slot is free. */
static void *
worker_tasks(void *arg)
{
  BATCH_WORKER *wk      = (BATCH_WORKER *) arg;
  BATCH_SEARCH *bsearch = wk->bsearch;
  int           j;

  impl_Init();
  pthread_mutex_lock(&bsearch->lock);
  /* A worker that takes work wakes one more worker, which looks for work in its
   * turn. So new work wakes as many workers as it has use for, one after
   * another, and the idle ones don't all queue for the lock at every change. */
  while (1)
    {
      if (worker_try_build(bsearch, wk))     continue;
      if (worker_try_translate(bsearch, wk)) continue;
      if (worker_try_search(bsearch, wk))    continue;
      if (worker_try_lane(bsearch, wk))      continue;
      if (worker_try_merge(bsearch, wk))     continue;
      if (worker_try_splice(bsearch, wk))    continue;

      /* Nothing to do. Stop when the reader is done, every query is finished
       * and every slot is free; otherwise wait for work. */
      if (bsearch->reader_done && bsearch->nfinished == bsearch->nq) {
        for (j = 0; j < bsearch->nslots; j++) if (bsearch->slot[j].state != SLOT_FREE) break;
        if (j == bsearch->nslots) { pthread_cond_broadcast(&bsearch->cv_wk); break; }
      }
      pthread_cond_wait(&bsearch->cv_wk, &bsearch->lock);
    }
  pthread_mutex_unlock(&bsearch->lock);
  return NULL;
}

#endif /*HMMER_THREADS*/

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
set_fs_margin(BATCH_SEARCH *bsearch)
{
  int maxl;
  int k;

  bsearch->fs_margin = 0;
  if (! bsearch->globals->use_fs) return;

  for (k = 0; k < bsearch->nq; k++) {
    maxl = bsearch->bquery[k].hmm->max_length;   /* MAXL, in residues */
    bsearch->fs_margin = ESL_MAX(bsearch->fs_margin, 3 * (int) ceil(1.1 * maxl) + 6);
  }
}

/* Prepare slot <sl> for the workers: read the next block of the target into
 * it, and fill in where each of its windows is translated and which ORFs it
 * searches (WINDOW_BOUNDS). The slot gets its buffers the first time it is
 * used, so a small target doesn't pay for the whole ring.
 *
 * A window that continues into the next one owns its sequence up to
 * trans_end, fs_margin residues before its last base; the fs_margin residues
 * past trans_end are there for --fs windows. The reader looks back from
 * trans_end for the closest stop codon (or long run of N) in each of the six
 * frames; the next window starts translating at the leftmost of them, so
 * every ORF that crosses trans_end is whole in it, and keeps fs_margin more
 * residues before that. <cr> carries this to the next call.
 *
 * Returns the read status. */
static int
slot_prepare(BATCH_SEARCH *bsearch, TARGET_SLOT *sl, WINDOW_CARRY *cr)
{
  ESL_SQ_BLOCK  *b;
  int64_t        seqid, reset[6], restart, own_end;
  int            i, f;
  int            status;

  /* The slot's buffers, the first time it is used. */
  if (sl->block == NULL) {
    if ((sl->block   = esl_sq_CreateDigitalBlock(BLOCK_SIZE, bsearch->globals->abcDNA)) == NULL) goto ERROR;
    if ((sl->revcomp = esl_sq_CreateDigitalBlock(BLOCK_SIZE, bsearch->globals->abcDNA)) == NULL) goto ERROR;
    ESL_ALLOC(sl->bounds, sizeof(WINDOW_BOUNDS) * BLOCK_SIZE);   /* each window's bounds are set when it is read */
    if ((sl->orf[0]  = esl_gencode_OrfBlockCreate(BLOCK_SIZE)) == NULL) goto ERROR;
    if ((sl->orf[1]  = esl_gencode_OrfBlockCreate(BLOCK_SIZE)) == NULL) goto ERROR;
  }
  b = sl->block;

  /* Read the block. A sequence the last block cut continues from the
   * carried window, keeping its overlap. */
  b->complete = cr->complete;
  if (! cr->complete) {
    esl_sq_Copy(cr->window, b->list);
    b->list->C = (b->list->n < cr->C) ? b->list->n : cr->C;
  }
  status = esl_sqio_ReadBlock(bsearch->globals->dbfp, b, bsearch->globals->block_length, -1, FALSE, TRUE, bsearch->fs_margin);

  /* Number the windows and record their lengths. A window that continues a
   * sequence keeps that sequence's number, and the last update records the
   * sequence's full length. */
  b->first_seqidx = cr->nseqs;
  seqid = cr->nseqs;
  for (i = 0; i < b->count; i++) {
    b->list[i].idx = seqid;
    if (add_id_length(bsearch->id_length_list, seqid, b->list[i].L) != eslOK) goto ERROR;
    seqid++;
  }
  cr->nseqs += b->count - (b->complete ? 0 : 1);

  /* Each window's bounds. */
  for (i = 0; i < b->count; i++) {
    ESL_SQ        *w  = b->list + i;
    WINDOW_BOUNDS *wn = sl->bounds + i;

    /* Where it starts: from the carry if it continues the last window of
     * the previous block, else from the start of its sequence. */
    if (i == 0 && w->C > 0) {
      wn->trans_start    = cr->trans_start;
      wn->prev_trans_end = cr->prev_trans_end;
      for (f = 0; f < 3; f++) wn->bot_lo[f] = cr->bot_lo[f];
    } else {
      wn->trans_start    = w->start;
      wn->prev_trans_end = 0;
      for (f = 0; f < 3; f++) wn->bot_lo[f] = 0;
    }

    /* Where it ends: at the end of its sequence, or, if it continues into
     * the next block, fs_margin residues before its last base, with the
     * carry set from the closest restart in each frame. */
    if (i < b->count-1 || b->complete) {
      wn->trans_end  = w->end;
      wn->at_seq_end = TRUE;
      for (f = 0; f < 3; f++) { wn->top_nostop[f] = FALSE; wn->bot_hi[f] = w->end; }
    } else {
      int64_t lookback = ESL_MAX(1, w->n - bsearch->fs_margin - BATH_RESTART_CAP + 1);
      int     seqstart = (w->start == 1 && lookback == 1);   /* looked back to the start of the sequence */

      own_end = w->n - bsearch->fs_margin;                    /* in window positions */
      esl_gencode_FindRestart(bsearch->globals->gcode, w->dsq, lookback, own_end, reset, &restart);
      wn->trans_end  = w->start + own_end - 1;
      wn->at_seq_end = FALSE;
      for (f = 0; f < 3; f++) {
        int ph = (w->start + f - 1) % 3;
        wn->top_nostop[ph] = (reset[f] < 0 && ! seqstart);
        if      (reset[3+f] >= 0) wn->bot_hi[ph] = w->start + reset[3+f] - 1;
        else if (seqstart)        wn->bot_hi[ph] = 0;
        else                      wn->bot_hi[ph] = wn->trans_end;
      }

      cr->C              = w->n - ESL_MAX(1, restart - bsearch->fs_margin) + 1;
      cr->trans_start    = w->start + restart - 1;
      cr->prev_trans_end = wn->trans_end;
      for (f = 0; f < 3; f++) cr->bot_lo[f] = wn->bot_hi[f];
    }
  }

  /* Keep the last window for the next block if it continues. */
  cr->complete = b->complete;
  if (!b->complete && b->count > 0) esl_sq_Copy(b->list + (b->count - 1), cr->window);
  return status;

 ERROR:
  p7_Fail("out of memory preparing a target slot");
  return eslEMEM;
}

/* Set up worker <wk> for <bsearch>: its translation workstate and the
 * pipeline that holds its DP workspace. Its splicing workspace and HMM builder are created on first use.
 * Returns eslOK, or eslEMEM if an allocation fails. */
static int
batch_worker_Init(BATCH_WORKER *wk, BATCH_SEARCH *bsearch)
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

/* Free what worker <wk> created. */
static void
batch_worker_Free(BATCH_WORKER *wk)
{
  esl_gencode_WorkstateDestroy(wk->wrk);
  p7_pipeline_Destroy_BATH(wk->ws);
  p7_splice_DestroyWorker(wk->sp);
  p7_builder_Destroy(wk->bld);
  p7_bg_Destroy(wk->bldbg);
}

#ifdef HMMER_THREADS
/* One pass over the target for the batch's queries. The workers start here
 * and the reader runs here. Returns when the reader is done; the workers
 * go on searching, merging and splicing until scan_pass_join(). */
static int
batch_pass(BATCH_SEARCH *bsearch)
{
  int           ncpus     = bsearch->globals->ncpus;
  pthread_t    *tid       = NULL;
  BATCH_WORKER *wk        = NULL;
  TARGET_SLOT  *sl;
  WINDOW_CARRY  cr        = { .nseqs = 0, .window = NULL, .complete = TRUE };
  int64_t       block_idx = 0;   /* blocks read so far: the next block's number */
  int           j, k, t;
  int           status    = eslOK;

  ESL_ALLOC(tid, sizeof(pthread_t)   * ncpus);
  ESL_ALLOC(wk,  sizeof(BATCH_WORKER) * ncpus);
  if ((cr.window = esl_sq_CreateDigital(bsearch->globals->abcDNA)) == NULL) goto ERROR;

  /* Reset the slots and the reader for this pass. */
  for (j = 0; j < bsearch->nslots; j++) {
    bsearch->slot[j].state = SLOT_FREE;
    bsearch->slot[j].nquery_done = 0;
  }
  bsearch->reader_done = FALSE;

  /* Start the workers. */
  bsearch->tid      = tid;
  bsearch->wk       = wk;
  bsearch->nworkers = ncpus;
  for (t = 0; t < ncpus; t++) {
    if (batch_worker_Init(&wk[t], bsearch) != eslOK) goto ERROR;
    if (pthread_create(&tid[t], NULL, worker_tasks, &wk[t]) != 0) p7_Fail("Failed to start worker thread %d of %d\n", t+1, ncpus);
  }

  /* With --fs, the windows' DNA margin depends on every query's HMM, so when
   * the workers build the HMMs, the reader waits for them all. */
  if (bsearch->globals->qbuild && bsearch->globals->use_fs) {
    pthread_mutex_lock(&bsearch->lock);
    while (bsearch->nbuilt < bsearch->nq) pthread_cond_wait(&bsearch->cv_rd, &bsearch->lock);
    pthread_mutex_unlock(&bsearch->lock);
    set_fs_margin(bsearch);
  }

  /* Read the target a block at a time: wait for a free slot, read the next
   * block into it outside the lock, then hand it to the workers. */
  while (1)
    {
      /* Wait until a slot is free, then claim it. The workers signal cv_rd
       * when they free a slot. */
      pthread_mutex_lock(&bsearch->lock);
      while (1) {
        for (j = 0; j < bsearch->nslots; j++) if (bsearch->slot[j].state == SLOT_FREE) break;
        if (j < bsearch->nslots) break;
        pthread_cond_wait(&bsearch->cv_rd, &bsearch->lock);
      }
      sl = bsearch->slot + j;
      sl->state = SLOT_READING;
      pthread_mutex_unlock(&bsearch->lock);

      status = slot_prepare(bsearch, sl, &cr);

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
  bsearch->nseqs       = cr.nseqs;
  bsearch->reader_done = TRUE;
  for (k = 0; k < bsearch->nq; k++)
    if (bsearch->blocks_done[k] == bsearch->nblocks) { bsearch->search_done[k] = 1; bsearch->nsearch_done++; }
  pthread_cond_broadcast(&bsearch->cv_wk);
  pthread_mutex_unlock(&bsearch->lock);

  esl_sq_Destroy(cr.window);
  return (status == eslEOF || status == eslOK) ? eslOK : status;

 ERROR:
  p7_Fail("out of memory starting the pass's %d workers", ncpus);
  return eslEMEM;
}

/* Wait until the workers are done with query <k>. */
static void
scan_wait_finished(BATCH_SEARCH *bsearch, int k)
{
  pthread_mutex_lock(&bsearch->lock);
  while (! bsearch->finished[k]) pthread_cond_wait(&bsearch->cv_out, &bsearch->lock);
  pthread_mutex_unlock(&bsearch->lock);
}

/* Wait for the pass's workers to finish, and free them. */
static void
scan_pass_join(BATCH_SEARCH *bsearch)
{
  BATCH_WORKER *wk = bsearch->wk;
  int          t;

  for (t = 0; t < bsearch->nworkers; t++) pthread_join(bsearch->tid[t], NULL);
  for (t = 0; t < bsearch->nworkers; t++) batch_worker_Free(&wk[t]);
  free(bsearch->tid); free(bsearch->wk);
  bsearch->tid = NULL; bsearch->wk = NULL; bsearch->nworkers = 0;
}
#endif /*HMMER_THREADS*/

/* One pass over the target with no worker threads, doing what the workers
 * do in a threaded pass: build every query's profiles; read each block,
 * translate it and search it with every query in turn; then merge each
 * query's results and, with --splice, splice its hits. The main thread works
 * as one worker. */
static int
batch_pass_serial(BATCH_SEARCH *bsearch)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  TARGET_SLOT          *sl      = bsearch->slot;
  BATCH_QUERY          *bquery;
  BATCH_WORKER          wk;
  WINDOW_CARRY          cr      = { .nseqs = 0, .window = NULL, .complete = TRUE };
  int                   k, g;
  int                   status  = eslOK;

  if ((cr.window = esl_sq_CreateDigital(globals->abcDNA)) == NULL || batch_worker_Init(&wk, bsearch) != eslOK)
    p7_Fail("out of memory starting the pass");

  /* Build every query's profiles, longest first. The --fs margin needs every
   * HMM, so it is set once they are built. */
  for (k = 0; k < bsearch->nq; k++) query_prepare(bsearch, &wk, bsearch->order[k]);
  if (globals->qbuild) set_fs_margin(bsearch);

  /* Read the target a block at a time into the one slot, translate it, and
   * search it with each query's one lane. */
  while (1)
    {
      status = slot_prepare(bsearch, sl, &cr);
      if (status != eslOK || sl->block->count == 0) break;   /* end of the target, or a read error */
      slot_translate(bsearch, &wk, sl);
      for (k = 0; k < bsearch->nq; k++) lane_search(bsearch, &wk, sl, k * bsearch->max_lanes);
    }

  esl_sq_Destroy(cr.window);
  bsearch->nseqs = cr.nseqs;   /* final: the merge counts the target's sequences */

  /* Merge each query's results and, with --splice, splice its hits. */
  if (status == eslEOF || status == eslOK) {
    for (k = 0; k < bsearch->nq; k++) {
      bquery = bsearch->bquery + k;
      query_merge_lanes(bsearch, k);
      if (globals->splice && bquery->th->N) {
        query_splice_prepare(bsearch, k);
        for (g = 0; g < bquery->ngraphs; g++) {
          query_splice_graph(bsearch, &wk, k, g);
          bquery->nreported_dec += wk.sp->nreported_dec;
          bquery->nincluded_dec += wk.sp->nincluded_dec;
        }
        query_splice_merge(bsearch, k);
      }
    }
  }

  batch_worker_Free(&wk);
  return (status == eslEOF || status == eslOK) ? eslOK : status;
}

/* --splice: the number of residues the search will cover, from the target's
 * SSI index (which --splice requires), before anything is read: the summed
 * lengths of all its sequences, times the strands searched. Fails if the
 * index can't give that count. */
static int64_t
ssi_target_residues(ESL_SQFILE *dbfp, const char *dbfile, int strands)
{
  ESL_SSI  *ssi = dbfp->data.ascii.ssi;
  int64_t   n, L, nres = 0;
  uint16_t  fh;
  off_t     roff, doff;

  if (ssi == NULL)      p7_Fail("An SSI file is required for splicing. Create SSI using 'esl-sfetch --index %s'\n", dbfile);
  if (ssi->nfiles != 1) p7_Fail("The SSI index of %s covers %d files; splicing needs an index of that file alone. Rebuild it with 'esl-sfetch --index %s'\n", dbfile, (int) ssi->nfiles, dbfile);
  for (n = 0; n < (int64_t) ssi->nprimary; n++) {
    if (esl_ssi_FindNumber(ssi, n, &fh, &roff, &doff, &L, NULL) != eslOK)
      p7_Fail("Failed to read entry %" PRId64 " of the SSI index of %s. Rebuild it with 'esl-sfetch --index %s'\n", n, dbfile, dbfile);
    if (L < 0)
      p7_Fail("The SSI index of %s has no sequence lengths. Rebuild it with 'esl-sfetch --index %s'\n", dbfile, dbfile);
    nres += L;
  }

  if (nres == 0)
    p7_Fail("The SSI index of %s gives no residues to search; it may lack sequence lengths. Rebuild it with 'esl-sfetch --index %s'\n", dbfile, dbfile);
  return (strands == p7_STRAND_BOTH) ? 2 * nres : nres;
}

/* The length query <in> is ordered by: its HMM's length, or, for an HMM
 * not built yet, its alignment's or sequence's length. */
static int
scan_input_length(const QUERY_INPUT *in)
{
  return in->hmm ? in->hmm->M : (in->msa ? (int) in->msa->alen : (int) in->sq->n);
}

/* esl_quicksort() comparison for the order the queries' profiles are built
 * in: longest first, then file order. <data> is the batch's QUERY_INPUT array. */
static int
scan_order_cmp(const void *data, int o1, int o2)
{
  const QUERY_INPUT *in = data;
  int M1 = scan_input_length(in + o1);
  int M2 = scan_input_length(in + o2);

  if (M1 != M2) return (M2 > M1) ? 1 : -1;
  return (o1 > o2) - (o1 < o2);
}

/* Name alignment <msa>, the <qf->nali>'th of its file, as bathbuild does:
 * the first alignment may take its name from the file name if it has none;
 * in a file of several, every alignment needs its own name. Returns
 * <eslEINVAL> with the reason in <qf->errmsg> if it can't be named. */
static int
scan_name_msa(QUERY_FILE *qf, ESL_MSA *msa)
{
  char *name = NULL;
  int   status;

  if (qf->nali == 1)
    {
      if (msa->name != NULL) qf->nnamed++;
      else if (qf->afp->bf->filename)
        {
          if ((status = esl_FileTail(qf->afp->bf->filename, TRUE, &name)) != eslOK) return status;   /* TRUE = no suffix */
          if ((status = esl_msa_SetName(msa, name, -1))                    != eslOK) return status;
          free(name);
        }
      else ESL_FAIL(eslEINVAL, qf->errmsg, "Failed to set model name: msa has no name and no msa filename");
    }
  else
    {
      if (msa->name != NULL) qf->nnamed++;
      else ESL_FAIL(eslEINVAL, qf->errmsg, "Oops. Wait. I need name annotation on each alignment in a multi MSA file; failed on #%d", qf->nali);

      /* the first alignment had no name and took the file's; with a second one, that was wrong */
      if (qf->nnamed != qf->nali) ESL_FAIL(eslEINVAL, qf->errmsg, "Oops. Wait. I need name annotation on each alignment in a multi MSA file; first MSA didn't have one");
    }
  return eslOK;
}

/* Read up to <batch_size> queries from <qf> into <list> (its array grown as
 * needed), setting <list->nquery>: HMMs, each without a maximum hit length
 * given one, or alignments (named by scan_name_msa()) or sequences. Reading
 * stops at the end of the file or at a read error, which <qf->status> keeps
 * for check_query_read() to report. Only the main thread calls this, so it can
 * run while the workers search. */
static void
batch_read_queries(QUERY_FILE *qf, QUERY_INPUT_LIST *list, int batch_size)
{
  QUERY_INPUT *in;
  ESL_MSA    *msa;
  ESL_SQ     *sq;
  int         nq = 0;
  int         status;

  while (qf->status == eslOK && nq < batch_size) {
    if (nq == list->nalloc) {
      list->nalloc = list->nalloc ? 2 * list->nalloc : 64;
      ESL_REALLOC(list->query_in, sizeof(QUERY_INPUT) * list->nalloc);
    }
    in = list->query_in + nq;
    in->hmm = NULL; in->msa = NULL; in->sq = NULL;

    if (qf->hfp != NULL) {
      if (qf->hmm->max_length == -1) p7_Builder_MaxLength(qf->hmm, p7_DEFAULT_WINDOW_BETA);
      in->hmm    = qf->hmm;
      qf->hmm    = NULL;
      nq++;
      qf->status = p7_hmmfile_Read(qf->hfp, qf->p_abc, &qf->hmm);
    }
    else if (qf->afp != NULL) {
      msa = NULL;
      if ((qf->status = esl_msafile_Read(qf->afp, &msa)) != eslOK) break;
      qf->nali++;
      if ((qf->status = scan_name_msa(qf, msa)) != eslOK) { esl_msa_Destroy(msa); break; }
      in->msa = msa;
      nq++;
    }
    else {
      sq = esl_sq_CreateDigital(*qf->p_abc);
      if ((qf->status = esl_sqio_Read(qf->sfp, sq)) != eslOK) { esl_sq_Destroy(sq); break; }
      in->sq = sq;
      nq++;
    }
  }
  list->nquery = nq;
  return;

 ERROR:
  p7_Fail("out of memory reading queries");
}

/* If a read error ended reading <qf>, report it. */
static void
check_query_read(const QUERY_FILE *qf)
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

/* Create the batch search state for the run <globals>: the lock and
 * condition variables, and the ring of target slots, whose blocks are
 * created on first use (slot_prepare()). batch_search_SetBatch() sets
 * up each batch. */
static BATCH_SEARCH *
batch_search_Create(const SEARCH_GLOBALS *globals)
{
  BATCH_SEARCH *bsearch = NULL;
  TARGET_SLOT  *sl;
  int           j;
  int           status;

  ESL_ALLOC(bsearch, sizeof(BATCH_SEARCH));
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
  bsearch->built          = NULL;
  bsearch->blocks_done    = NULL;
  bsearch->search_done    = NULL;
  bsearch->merging        = NULL;
  bsearch->finished       = NULL;
  bsearch->nlanes         = NULL;
  bsearch->lane           = NULL;
  bsearch->lane_busy      = NULL;
  bsearch->id_length_list = NULL;

  bsearch->nslots = (globals->ncpus > 0) ? ESL_MAX(4, 2*globals->ncpus) : 1;   /* two per worker: a slow query can have a lane on every worker, and the reader can read ahead */
  ESL_ALLOC(bsearch->slot, sizeof(TARGET_SLOT) * bsearch->nslots);
  for (j = 0; j < bsearch->nslots; j++) {
    sl = bsearch->slot + j;
    sl->block           = NULL;   /* created on first use: slot_prepare() */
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
  return bsearch;

 ERROR:
  p7_Fail("out of memory creating the batch search");
  return NULL;
}

/* Set up <bsearch> for the batch of queries <list>: the lanes each query
 * starts with and may grow to, each slot's record of the queries run on it,
 * the per-query state and progress counters, the list of target sequence
 * lengths the reader fills, the --fs DNA margin (once the HMMs are known),
 * and the order the queries' profiles are built in. */
static void
batch_search_SetBatch(BATCH_SEARCH *bsearch, const QUERY_INPUT_LIST *list)
{
  const SEARCH_GLOBALS *globals = bsearch->globals;
  BATCH_QUERY          *bquery;
  QUERY_LANE           *lane;
  int                   nq;
  int                   j, k, l;
  int                   status;

  nq = bsearch->nq     = list->nquery;
  bsearch->start_lanes = ESL_MAX(1, (globals->ncpus + nq - 1) / nq);                                 /* rounded up, so every worker has a lane */
  bsearch->max_lanes   = ESL_MAX(bsearch->start_lanes, ESL_MIN(globals->ncpus, bsearch->nslots));  /* up to one lane per worker; a query can run on one slot per lane */

  for (j = 0; j < bsearch->nslots; j++) {
    ESL_ALLOC(bsearch->slot[j].query_started, sizeof(unsigned char) * nq);
    memset(bsearch->slot[j].query_started, 0, nq);
  }

  ESL_ALLOC(bsearch->bquery,      sizeof(BATCH_QUERY)   * nq);
  ESL_ALLOC(bsearch->order,       sizeof(int)           * nq);
  ESL_ALLOC(bsearch->built,       sizeof(unsigned char) * nq);
  ESL_ALLOC(bsearch->blocks_done, sizeof(int64_t)       * nq);
  ESL_ALLOC(bsearch->search_done, sizeof(unsigned char) * nq);
  ESL_ALLOC(bsearch->merging,     sizeof(unsigned char) * nq);
  ESL_ALLOC(bsearch->finished,    sizeof(unsigned char) * nq);
  ESL_ALLOC(bsearch->nlanes,      sizeof(int)           * nq);
  ESL_ALLOC(bsearch->lane,        sizeof(QUERY_LANE)    * nq * bsearch->max_lanes);
  ESL_ALLOC(bsearch->lane_busy,   sizeof(unsigned char) * nq * bsearch->max_lanes);

  memset(bsearch->built,       0, nq);
  esl_vec_LSet(bsearch->blocks_done, nq, 0);
  memset(bsearch->search_done, 0, nq);
  memset(bsearch->merging,     0, nq);
  memset(bsearch->finished,    0, nq);
  esl_vec_ISet(bsearch->nlanes, nq, bsearch->start_lanes);
  memset(bsearch->lane_busy,   0, nq * bsearch->max_lanes);

  bsearch->nbuild        = 0;
  bsearch->nbuilt        = 0;
  bsearch->nblocks       = 0;
  bsearch->nsearch_done  = 0;
  bsearch->nmerge        = 0;
  bsearch->nfinished     = 0;
  bsearch->ngraphs_ready = 0;

  bsearch->id_length_list = init_id_length(1000);

  for (k = 0; k < nq; k++) {
    bquery = bsearch->bquery + k;
    bquery->hmm           = list->query_in[k].hmm;
    bquery->msa           = list->query_in[k].msa;
    bquery->sq            = list->query_in[k].sq;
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
  }

  for (l = 0; l < nq * bsearch->max_lanes; l++) {   /* lane_prepare() fills a lane when the query gets it */
    lane = bsearch->lane + l;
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

  bsearch->fs_margin = 0;
  if (! globals->qbuild) set_fs_margin(bsearch);   /* otherwise set once the HMMs are built: batch_pass(), batch_pass_serial() */

  esl_quicksort(list->query_in, nq, scan_order_cmp, bsearch->order);   /* the profiles are built longest query first */
  return;

 ERROR:
  p7_Fail("out of memory setting up a batch of %d queries", nq);
}

/* Free <bsearch>'s per-batch state once the batch's queries are written: the
 * per-query arrays, each slot's record of the queries run on it, and the
 * target sequence lengths. */
static void
batch_search_EndBatch(BATCH_SEARCH *bsearch)
{
  int j;

  for (j = 0; j < bsearch->nslots; j++) { free(bsearch->slot[j].query_started); bsearch->slot[j].query_started = NULL; }

  free(bsearch->bquery);      bsearch->bquery      = NULL;
  free(bsearch->order);       bsearch->order       = NULL;
  free(bsearch->built);       bsearch->built       = NULL;
  free(bsearch->blocks_done); bsearch->blocks_done = NULL;
  free(bsearch->search_done); bsearch->search_done = NULL;
  free(bsearch->merging);     bsearch->merging     = NULL;
  free(bsearch->finished);    bsearch->finished    = NULL;
  free(bsearch->nlanes);      bsearch->nlanes      = NULL;
  free(bsearch->lane);        bsearch->lane        = NULL;
  free(bsearch->lane_busy);   bsearch->lane_busy   = NULL;
  destroy_id_length(bsearch->id_length_list); bsearch->id_length_list = NULL;
  bsearch->nq = 0;
}

/* Free <bsearch>: its slots and their buffers, and the lock and condition
 * variables. Its last batch must have ended (batch_search_EndBatch()). */
static void
batch_search_Destroy(BATCH_SEARCH *bsearch)
{
  TARGET_SLOT *sl;
  int          j;

  if (bsearch == NULL) return;

  for (j = 0; j < bsearch->nslots; j++) {
    sl = bsearch->slot + j;
    esl_sq_DestroyBlock(sl->block);
    esl_sq_DestroyBlock(sl->revcomp);
    free(sl->bounds);
    esl_gencode_OrfBlockDestroy(sl->orf[0]);
    esl_gencode_OrfBlockDestroy(sl->orf[1]);
    free(sl->orf_start[0]);
    free(sl->orf_start[1]);
  }
  free(bsearch->slot);

#ifdef HMMER_THREADS
  pthread_mutex_destroy(&bsearch->lock);
  pthread_cond_destroy(&bsearch->cv_wk);
  pthread_cond_destroy(&bsearch->cv_rd);
  pthread_cond_destroy(&bsearch->cv_out);
#endif
  free(bsearch);
}

static int
search_batches(const SEARCH_GLOBALS *globals, QUERY_FILE *qf)
{
  ESL_GETOPTS       *go      = globals->go;
  ESL_STOPWATCH     *watch   = esl_stopwatch_Create();
  int                batch_size;        /* most queries in a batch                                   */
  int                batches_done = 0;  /* batches finished so far                                   */
  int                nout = 0;
  int                status;            /* status of the pass's target reads                         */
  int                k, t, d;           /* query, hit, domain                                        */
  BATCH_SEARCH      *bsearch = NULL;
  P7_HMM_WINDOWLIST *seed_accumulator;
  QUERY_INPUT_LIST   query_list     = { NULL, 0, 0 };   /* the batch's queries                   */
  QUERY_INPUT_LIST   nxt_query_list = { NULL, 0, 0 };   /* the next batch's queries, read ahead  */

  batch_size = esl_opt_GetInteger(go, "--qbatch");
  if (! esl_sqfile_IsRewindable(globals->dbfp)) batch_size = INT_MAX;   /* a target that can't be read again gets every query in its one pass */

  bsearch = batch_search_Create(globals);

  /* The queries are searched a batch at a time, each batch in one pass over the
   * target. A batch's profiles and hits are all in memory during its pass, so
   * the batch size bounds both. With worker threads, the main thread reads the
   * next batch's queries while the workers finish the current one. Queries that
   * come as alignments or sequences have their HMMs built during the search. */
  batch_read_queries(qf, &query_list, batch_size);

  while (query_list.nquery > 0)
    {
      /* HMMs read from an HMM file are checked here (HMMs the workers build are
       * checked when built), then a read error that ended the batch is reported. */
      for (k = 0; k < query_list.nquery; k++)
        if (query_list.query_in[k].hmm != NULL) check_query_hmm(globals, query_list.query_in[k].hmm);
      check_query_read(qf);

      batch_search_SetBatch(bsearch, &query_list);

      /* The pass over the target. With workers, batch_pass() returns when the
       * reader is done, and the workers go on searching, merging and splicing.
       * Without, batch_pass_serial() builds the profiles, reads, translates
       * and searches the whole target, and merges and splices every query
       * before it returns. */
      if (batches_done > 0 && esl_sqfile_Position(globals->dbfp, 0) != eslOK)
        p7_Fail("Failed to rewind target file %s for the next batch of queries\n", globals->dbfile);
      esl_stopwatch_Start(watch);
#ifdef HMMER_THREADS
      if (globals->ncpus > 0) status = batch_pass(bsearch);
      else
#endif
        status = batch_pass_serial(bsearch);
      if (status == eslEFORMAT) esl_fatal("Parse failed (sequence file %s):\n%s\n", globals->dbfp->filename, esl_sqfile_GetErrorBuf(globals->dbfp));
      else if (status != eslOK) esl_fatal("Unexpected error %d reading sequence file %s", status, globals->dbfp->filename);

      /* The target is read. With workers, the main thread reads the next batch's
       * queries while they finish this batch; without, this batch is merged and
       * spliced already. */
      batch_read_queries(qf, &nxt_query_list, batch_size);

      /* Write the queries in order. With workers, wait for each one: the
       * workers merge it once its search is finished, and with --splice splice
       * its hits. */
      for (k = 0; k < bsearch->nq; k++)
        {
          BATCH_QUERY  *bquery = bsearch->bquery + k;
          P7_HMM      *qh;
          P7_TOPHITS  *th;
          P7_PIPELINE *pli;

#ifdef HMMER_THREADS
          if (globals->ncpus > 0) scan_wait_finished(bsearch, k);
#endif
          qh = bquery->hmm; th = bquery->th; pli = bquery->pli; seed_accumulator = bquery->hw;
          if (bquery->hmmtext != NULL) {   /* --hmmout: the HMM built for this query */
            if (fputs(bquery->hmmtext, globals->hmmoutfp) < 0) p7_Fail("write failed");
            free(bquery->hmmtext); bquery->hmmtext = NULL;
          }
          if (fprintf(globals->ofp, "Query:       %s  [M=%d]\n", qh->name, qh->M) < 0) p7_Fail("write failed");
          if (qh->acc)  fprintf(globals->ofp, "Accession:   %s\n", qh->acc);
          if (qh->desc) fprintf(globals->ofp, "Description: %s\n", qh->desc);
          if (k == 0 && batches_done == 0 && globals->fixed_nres && ! esl_opt_IsUsed(go, "-Z") && bquery->searched != globals->fixed_nres)
            fprintf(stderr, "Warning: the SSI index of %s gives %" PRId64 " residues to search, but %" PRId64 " were searched; E-values use the index's count. Rebuild the index if the file has changed.\n",
                    globals->dbfp->filename, globals->fixed_nres, bquery->searched);

          pli->n_output = pli->pos_output = 0;
          for (t = 0; t < th->N; t++)
            if ((th->hit[t]->flags & p7_IS_REPORTED) || th->hit[t]->flags & p7_IS_INCLUDED) {
              pli->n_output++;
              for (d = 0; d < th->hit[t]->ndom; d++)
                pli->pos_output += 1 + (th->hit[t]->dcl[d].jali > th->hit[t]->dcl[d].iali ? th->hit[t]->dcl[d].jali - th->hit[t]->dcl[d].iali : th->hit[t]->dcl[d].iali - th->hit[t]->dcl[d].jali);
            }
          p7_tophits_Targets(globals->ofp, th, pli, globals->textw); fprintf(globals->ofp, "\n\n");
          p7_tophits_Domains(globals->ofp, th, pli, globals->textw); fprintf(globals->ofp, "\n\n");
          if (globals->tblfp)     p7_tophits_TabularTargets    (globals->tblfp,     qh->name, qh->acc, th, pli, (nout == 0));
          if (globals->exontblfp) p7_tophits_TabularExons      (globals->exontblfp, qh->name, qh->acc, th, pli, (nout == 0), esl_opt_IsUsed(go, "--nodeinfo"));
          if (globals->fstblfp)   p7_tophits_TabularFrameshifts(globals->fstblfp,   qh->name, qh->acc, th, pli, (nout == 0));
          nout++;
          esl_stopwatch_Stop(watch);
          p7_pli_Statistics(globals->ofp, pli, watch);
          fprintf(globals->ofp, "//\n");

          p7_pipeline_Destroy_BATH(pli);
          p7_tophits_Destroy(th);
          p7_hmmwindow_DestroyList(seed_accumulator);
          p7_cdn_profile_Destroy(bquery->gm_cdn1);
          p7_oprofile_Destroy(bquery->om);
          p7_profile_Destroy(bquery->gm);
          p7_cdn_oprofile_Destroy(bquery->om_cdn3);
          p7_cdn_oprofile_Destroy(bquery->om_cdn5);
          p7_cdn_alidata_Destroy(bquery->adata);
          p7_hmm_ScoreDataDestroy(bquery->scoredata);
          p7_bg_Destroy(bquery->bg);
          p7_hmm_Destroy(qh);
        }
#ifdef HMMER_THREADS
      if (globals->ncpus > 0) scan_pass_join(bsearch);
#endif

      batch_search_EndBatch(bsearch);
      ESL_SWAP(query_list, nxt_query_list, QUERY_INPUT_LIST);
      batches_done++;
    }
  check_query_read(qf);
  free(query_list.query_in); free(nxt_query_list.query_in);
  esl_stopwatch_Destroy(watch);
  batch_search_Destroy(bsearch);
  return eslOK;
}

static ID_LENGTH_LIST *
init_id_length( int size )
{
  int status;
  ID_LENGTH_LIST *list;

  ESL_ALLOC (list, sizeof(ID_LENGTH_LIST));
  list->count = 0;
  list->size  = size;
  list->id_lengths = NULL;

  ESL_ALLOC (list->id_lengths, size * sizeof(ID_LENGTH));

  return list;

ERROR:
  return NULL;
}

static void
destroy_id_length( ID_LENGTH_LIST *list )
{

  if (list != NULL) {
    if (list->id_lengths != NULL) free (list->id_lengths);
    free (list);
  }

}

static int
add_id_length(ID_LENGTH_LIST *list, int id, int64_t L)
{
  int status;

  if (list->count > 0 && list->id_lengths[list->count-1].id == id) {
    /* the last time this gets updated, it'll have the sequence's actual length */
    list->id_lengths[list->count-1].length = L;
  } else {
    if (list->count == list->size) {
      list->size *= 10;
      ESL_REALLOC(list->id_lengths, list->size * sizeof(ID_LENGTH));
    }

    list->id_lengths[list->count].id     = id;
    list->id_lengths[list->count].length = L;

    list->count++;
  }
  return eslOK;

ERROR:
  return status;
}


static int
assign_Lengths(P7_TOPHITS *th, ID_LENGTH_LIST *id_length_list)
{

  int i;
  int j = 0;

  for (i=0; i<th->N; i++) {
    while (th->hit[i]->seqidx != id_length_list->id_lengths[j].id) { j++; }
    if(th->hit[i]->dcl[0].ad != NULL) th->hit[i]->dcl[0].ad->L = id_length_list->id_lengths[j].length;
  }

  return eslOK;
}


