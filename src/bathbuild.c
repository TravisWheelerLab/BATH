/* Profile HMM construction from a multiple sequence alignment
 */
#include "p7_config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_msaweight.h"
#include "esl_msacluster.h"
#include "esl_stopwatch.h"
#include "esl_vectorops.h"

#ifdef HMMER_THREADS
#include <unistd.h>
#include "esl_threads.h"
#include "esl_workqueue.h"
#endif /*HMMER_THREADS*/

#include "bath.h"

typedef struct {
#ifdef HMMER_THREADS
  ESL_WORK_QUEUE   *queue;
#endif /*HMMER_THREADS*/
  P7_BG            *bg;
  P7_BUILDER       *bld;
} WORKER_INFO;

#ifdef HMMER_THREADS
typedef struct {
  int         nali;
  int         processed;
  ESL_MSA    *postmsa;
  ESL_MSA    *msa;
  ESL_SQ     *sq;
  P7_HMM     *hmm;
  double      entropy;
  int         force_single; /* FALSE by default,  TRUE if esl_opt_IsUsed(go, "--singlemx") ;  only matters for single sequences */
} WORK_ITEM;

typedef struct _pending_s {
  int         nali;
  ESL_MSA    *postmsa;
  ESL_MSA    *msa;
  ESL_SQ     *sq;
  P7_HMM     *hmm;
  double      entropy;
  struct _pending_s *next;
} PENDING_ITEM;
#endif /*HMMER_THREADS*/

#define ALPHOPTS "--amino,--dna,--rna"                         /* Exclusive options for alphabet choice */
#define CONOPTS "--fast,--hand"                                /* Exclusive options for model construction                    */
#define EFFOPTS "--eent,--eentexp,--eclust,--eset,--enone"               /* Exclusive options for effective sequence number calculation */
#define WGTOPTS "--wgsc,--wblosum,--wpb,--wnone,--wgiven"      /* Exclusive options for relative weighting                    */

static ESL_OPTIONS options[] = {
  /* name          type           default   env  range           toggles  reqs    incomp  help                                               docgroup*/
  { "-h",          eslARG_NONE,   FALSE,    NULL, NULL,             NULL, NULL,     NULL, "show brief help on version and usage",                  1 },
  { "-n",          eslARG_STRING, NULL,     NULL, NULL,             NULL, NULL,     NULL, "name the HMM <s>",                                      1 },
  { "-o",          eslARG_OUTFILE,FALSE,    NULL, NULL,             NULL, NULL,     NULL, "direct summary output to file <f>, not stdout",         1 },
  { "-O",          eslARG_OUTFILE,FALSE,    NULL, NULL,             NULL, NULL,     NULL, "resave annotated, possibly modified MSA to file <f>",   1 },
  { "--ct",        eslARG_INT,    "1",      NULL, NULL,             NULL, NULL,     NULL, "use alt genetic code of NCBI transl table <n>",         1 },
  { "--fs",        eslARG_NONE,   FALSE,    NULL, NULL,             NULL, NULL,     NULL, "calculate frameshift stats, for bathsearch --fs",       1 },

  /* Alternate model construction strategies */
  { "--fast",      eslARG_NONE,   "default",NULL, NULL,          CONOPTS, NULL,     NULL, "assign cols w/ >= symfrac residues as consensus",       3 },
  { "--hand",      eslARG_NONE,   FALSE,    NULL, NULL,          CONOPTS, NULL,     NULL, "manual construction (requires reference annotation)",   3 },
  { "--symfrac",   eslARG_REAL,   "0.5",    NULL, "0<=x<=1",        NULL, "--fast", NULL, "sets sym fraction controlling --fast construction",     3 },
  { "--fragthresh",eslARG_REAL,   "0.5",    NULL, "0<=x<=1",        NULL, NULL,     NULL, "if L <= x*alen, tag sequence as a fragment",            3 },

  /* Alternate relative sequence weighting strategies */
  /* --wme not implemented in HMMER3 yet */
  { "--wpb",       eslARG_NONE,   "default",NULL, NULL,    WGTOPTS,    NULL,      NULL, "Henikoff position-based weights",                      4 },
  { "--wgsc",      eslARG_NONE,   NULL,     NULL, NULL,    WGTOPTS,    NULL,      NULL, "Gerstein/Sonnhammer/Chothia tree weights",             4 },
  { "--wblosum",   eslARG_NONE,   NULL,     NULL, NULL,    WGTOPTS,    NULL,      NULL, "Henikoff simple filter weights",                       4 },
  { "--wnone",     eslARG_NONE,   NULL,     NULL, NULL,    WGTOPTS,    NULL,      NULL, "don't do any relative weighting; set all to 1",        4 },
  { "--wgiven",    eslARG_NONE,   NULL,     NULL, NULL,    WGTOPTS,    NULL,      NULL, "use weights as given in MSA file",                     4 },
  { "--wid",       eslARG_REAL,   "0.62",   NULL,"0<=x<=1",   NULL,"--wblosum",   NULL, "for --wblosum: set identity cutoff",                   4 },

  /* Alternative effective sequence weighting strategies */
  { "--eent",      eslARG_NONE,   "default",NULL, NULL,    EFFOPTS,    NULL,      NULL, "adjust eff seq # to achieve relative entropy target",  5 },
  { "--eclust",    eslARG_NONE,   FALSE,    NULL, NULL,    EFFOPTS,    NULL,      NULL, "eff seq # is # of single linkage clusters",            5 },
  { "--enone",     eslARG_NONE,   FALSE,    NULL, NULL,    EFFOPTS,    NULL,      NULL, "no effective seq # weighting: just use nseq",          5 },
  { "--eset",      eslARG_REAL,   NULL,     NULL, NULL,    EFFOPTS,    NULL,      NULL, "set eff seq # for all models to <x>",                  5 },
  { "--ere",       eslARG_REAL,   NULL,     NULL,"x>0",       NULL,    NULL,     NULL, "for --eent: set minimum rel entropy/position to <x>",  5 },
  { "--esigma",    eslARG_REAL,   "45.0",   NULL,"x>0",       NULL,    NULL,     NULL, "for --eent: set sigma param to <x>",                   5 },
  { "--eid",       eslARG_REAL,   "0.62",   NULL,"0<=x<=1",   NULL,"--eclust",    NULL, "for --eclust: set fractional identity cutoff to <x>",  5 },

  /* Alternative prior strategies */
  { "--pnone",     eslARG_NONE,   FALSE,    NULL, NULL,       NULL,  NULL,"--plaplace", "don't use any prior; parameters are frequencies",      9 },
  { "--plaplace",  eslARG_NONE,   FALSE,    NULL, NULL,       NULL,  NULL,   "--pnone", "use a Laplace +1 prior",                               9 },

  /* Single sequence methods */
  { "--singlemx",  eslARG_NONE,   FALSE,      NULL,   NULL,   NULL,  NULL,           "",   "use substitution score matrix for single-sequence inputs",     10 },
  { "--mx",        eslARG_STRING, "BLOSUM62", NULL, NULL,   NULL, NULL,   "--mxfile",   "substitution score matrix (built-in matrices, with --singlemx)", 10 },
  { "--mxfile",    eslARG_INFILE,     NULL, NULL,   NULL,   NULL, NULL,       "--mx",   "read substitution score matrix from file <f> (with --singlemx)", 10 },
  { "--popen",     eslARG_REAL,  NULL,  NULL,"0<=x<0.5",NULL, NULL,           "",   "force gap open prob. (w/ --singlemx, aa default 0.02, nt 0.031)",  10 },
  { "--pextend",   eslARG_REAL,  NULL,  NULL, "0<=x<1", NULL, NULL,           "",   "force gap extend prob. (w/ --singlemx, aa default 0.4, nt 0.75)",  10 },

  /* Control of E-value calibration */
  { "--nostats",   eslARG_NONE,  FALSE, NULL, NULL,        NULL,    NULL, "--fs,--ct", "build without E-value statistics (for bathalign only)", 6 },
  { "--EmL",       eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "length of sequences for MSV Gumbel mu fit",            6 },
  { "--EmN",       eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "number of sequences for MSV Gumbel mu fit",            6 },
  { "--EvL",       eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "length of sequences for Viterbi Gumbel mu fit",        6 },
  { "--EvN",       eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "number of sequences for Viterbi Gumbel mu fit",        6 },
  { "--EfL",       eslARG_INT,    "100", NULL,"n>0",       NULL,    NULL,      NULL, "length of sequences for Forward exp tail tau fit",     6 },
  { "--EfN",       eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "number of sequences for Forward exp tail tau fit",     6 },
  { "--Eft",       eslARG_REAL,  "0.04", NULL,"0<x<1",     NULL,    NULL,      NULL, "tail mass for Forward exponential tail tau fit",       6 },

  /* Other options */
#ifdef HMMER_THREADS
  { "--cpu",       eslARG_INT,    p7_NCPU,"HMMER_NCPU","n>=0",NULL,   NULL,    NULL, "number of parallel CPU workers for multithreads",       8 },
#endif
  { "--informat",  eslARG_STRING,     NULL, NULL, NULL,    NULL,     NULL,    NULL, "assert input infile is in format <s> (no autodetect)", 8 },
  { "--seed",      eslARG_INT,        "42", NULL, "n>=0",  NULL,     NULL,    NULL, "set RNG seed to <n> (if 0: one-time arbitrary seed)",   8 },
  { "--w_beta",    eslARG_REAL,       NULL, NULL, NULL,    NULL,     NULL,    NULL, "tail mass at which window length is determined",        8 },
  { "--w_length",  eslARG_INT,        NULL, NULL, NULL,    NULL,     NULL,    NULL, "window length ",                                        8 },
  { "--maxinsertlen",eslARG_INT,   NULL, NULL, "n>=5",  NULL,     NULL,    NULL, "pretend all inserts are length <= <n>",   8 },

  /*Expert-only option, hidden from view. Likely to be removed in the future.
    This is an experimental alternative method for weighting sequence counts.
    It produces non-uniform scaling across columns -- columns with higher
    counts are reduced to a greater extent than columns with low counts. It
    has proven useful in reducing alignment overextension with Dfam models -
    these are often based on MSAs reconstructed from heavily-fragmented
    sequences, and thus may have wildly different per-column coverage levels.
    Uniform scaling causes low-coverage regions to be scaled down to
    essentially no (weighted) observations, leading to low local relative
    entropy, which produces high overextension.
    However, we don't recommend using this method in general, as it
    may show odd behavior (or fail to even work) in the case of low
    overall observed counts (e.g. an alignment of 2 or 4 sequences)
    */
    { "--eentexp", eslARG_NONE,"default",NULL, NULL,    EFFOPTS,    NULL,      NULL, "adjust eff seq # to reach rel. ent. target using exp scaling",  99 },

  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};


/* struct cfg_s : "Global" application configuration shared by all threads/processes
 *
 * This structure is passed to routines within main.c, as a means of semi-encapsulation
 * of shared data amongst different parallel processes
 */
struct cfg_s {
  FILE         *ofp;            /* output file (default is stdout) */

  char         *infile;         /* name of the input file we're building HMMs from  */
  int           fmt;            /* format code for inputfile */
  ESL_MSAFILE  *afp;            /* open infile if MSA */
  ESL_SQFILE   *sfp;            /* open infile if sequence */
  ESL_ALPHABET *abc;            /* digital alphabet */

  char         *hmmName;        /* hmm file name supplied from -n          */
  char         *hmmfile;        /* file to write HMM to                    */
  FILE         *hmmfp;          /* HMM output file handle                  */

  char         *postmsafile;    /* optional file to resave annotated, modified MSAs to  */
  FILE         *postmsafp;      /* open <postmsafile>, or NULL */

  int           nali;           /* which # alignment this is in file (only valid in serial mode)   */
  int           nnamed;         /* number of alignments that had their own names */

};


static char usage[]  = "[-options] <hmmfile_out> <msafile>";
static char banner[] = "profile HMM construction from MSAs or unaligned sequences";

static int  usual_master(const ESL_GETOPTS *go, struct cfg_s *cfg);
static void serial_loop  (WORKER_INFO *info, struct cfg_s *cfg, const ESL_GETOPTS *go);
#ifdef HMMER_THREADS
static void thread_loop(ESL_THREADS *obj, ESL_WORK_QUEUE *queue, struct cfg_s *cfg, const ESL_GETOPTS *go);
static void pipeline_thread(void *arg);
#endif /*HMMER_THREADS*/

static int output_header(const ESL_GETOPTS *go, const struct cfg_s *cfg);
static int output_result(const struct cfg_s *cfg, char *errbuf, int idx, ESL_MSA *msa, ESL_SQ *sq, P7_HMM *hmm, ESL_MSA *postmsa, double entropy);
static int set_msa_name (      struct cfg_s *cfg, char *errbuf, ESL_MSA *msa);


static int
process_commandline(int argc, char **argv, ESL_GETOPTS **ret_go, char **ret_hmmfile, char **ret_infile)
{
  ESL_GETOPTS *go = esl_getopts_Create(options);
  int          status;

  if (esl_opt_ProcessEnvironment(go)         != eslOK) { if (printf("Failed to process environment:\n%s\n", go->errbuf) < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if (esl_opt_ProcessCmdline(go, argc, argv) != eslOK) { if (printf("Failed to parse command line:\n%s\n",  go->errbuf) < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if (esl_opt_VerifyConfig(go)               != eslOK) { if (printf("Failed to parse command line:\n%s\n",  go->errbuf) < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }

  /* help format: */
  if (esl_opt_GetBoolean(go, "-h") == TRUE)
    {
      p7_banner(stdout, argv[0], banner);
      esl_usage(stdout, argv[0], usage);

      if (puts("\nBasic options:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 1, 2, 80);

      if (puts("\nOptions for selecting alphabet rather than guessing it:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 2, 2, 80);

      if (puts("\nAlternative model construction strategies:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 3, 2, 80);

      if (puts("\nAlternative relative sequence weighting strategies:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 4, 2, 80);

      if (puts("\nAlternative effective sequence weighting strategies:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 5, 2, 80);

      if (puts("\nAlternative prior strategies:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 9, 2, 80);

      if (puts("\nHandling single sequence inputs:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 10, 2, 80);


      if (puts("\nControl of E-value calibration:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 6, 2, 80);

      if (puts("\nOther options:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_opt_DisplayHelp(stdout, go, 8, 2, 80);

      if (puts("\nAvailable NCBI genetic code tables (for --ct <id>):")        < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
      esl_gencode_DumpAltCodeTable(stdout);
      exit(0);
    }

  if (esl_opt_ArgNumber(go)                  != 2)    { if (puts("Incorrect number of command line arguments.")          < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if ((*ret_hmmfile = esl_opt_GetArg(go, 1)) == NULL) { if (puts("Failed to get <hmmfile_out> argument on command line") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if ((*ret_infile = esl_opt_GetArg(go, 2)) == NULL) { if (puts("Failed to get <msafile> argument on command line")     < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }

  if (strcmp(*ret_hmmfile, "-") == 0)
    { if (puts("Can't write <hmmfile_out> to stdout: don't use '-'")         < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }
  if (strcmp(*ret_infile, "-") == 0 && ! esl_opt_IsOn(go, "--informat"))
    { if (puts("Must specify --informat to read <infile> from stdin ('-')") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed"); goto FAILURE; }

  *ret_go = go;
  return eslOK;

 FAILURE:  /* all errors handled here are user errors, so be polite.  */
  esl_usage(stdout, argv[0], usage);
  puts("\nwhere basic options are:");
  esl_opt_DisplayHelp(stdout, go, 1, 2, 80);
  printf("\nTo see more help on other available options, do:\n  %s -h\n\n", argv[0]);
  esl_getopts_Destroy(go);
  exit(1);

 ERROR:
  if (go) esl_getopts_Destroy(go);
  exit(status);
}

static int
output_header(const ESL_GETOPTS *go, const struct cfg_s *cfg)
{

  if (fprintf(cfg->ofp, "# input file:                       %s\n", cfg->infile) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (fprintf(cfg->ofp, "# output HMM file:                  %s\n", cfg->hmmfile) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (fprintf(cfg->ofp, "# frameshift stats calculated:      %s\n", (esl_opt_GetBoolean(go, "--fs") ? "YES" : "NO")) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_GetBoolean(go, "--nostats") && fprintf(cfg->ofp, "# E-value statistics:               NONE (for bathalign only)\n") < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");

  if (esl_opt_IsUsed(go, "-n")           && fprintf(cfg->ofp, "# name (the single) HMM:            %s\n",        esl_opt_GetString(go, "-n"))         < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "-o")           && fprintf(cfg->ofp, "# output directed to file:          %s\n",        esl_opt_GetString(go, "-o"))         < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "-O")           && fprintf(cfg->ofp, "# processed alignment resaved to:   %s\n",        esl_opt_GetString(go, "-O"))         < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--fast")       && fprintf(cfg->ofp, "# model architecture construction:  fast/heuristic\n")                                 < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--hand")       && fprintf(cfg->ofp, "# model architecture construction:  hand-specified by RF annotation\n")                < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--symfrac")    && fprintf(cfg->ofp, "# sym fraction for model structure: %.3f\n",      esl_opt_GetReal(go, "--symfrac"))    < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--fragthresh") && fprintf(cfg->ofp, "# seq called frag if L <= x*alen:   %.3f\n",      esl_opt_GetReal(go, "--fragthresh")) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--wpb")        && fprintf(cfg->ofp, "# relative weighting scheme:        Henikoff PB\n")                                    < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--wgsc")       && fprintf(cfg->ofp, "# relative weighting scheme:        G/S/C\n")                                          < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--wblosum")    && fprintf(cfg->ofp, "# relative weighting scheme:        BLOSUM filter\n")                                  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--wnone")      && fprintf(cfg->ofp, "# relative weighting scheme:        none\n")                                           < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--wid")        && fprintf(cfg->ofp, "# frac id cutoff for BLOSUM wgts:   %f\n",        esl_opt_GetReal(go, "--wid"))        < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--eent")       && fprintf(cfg->ofp, "# effective seq number scheme:      entropy weighting\n")                              < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--eentexp")    && fprintf(cfg->ofp, "# effective seq number scheme:      entropy weighting using exponent-based scaling\n") < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--eclust")     && fprintf(cfg->ofp, "# effective seq number scheme:      single linkage clusters\n")                        < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--enone")      && fprintf(cfg->ofp, "# effective seq number scheme:      none\n")                                           < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--eset")       && fprintf(cfg->ofp, "# effective seq number:             set to %f\n", esl_opt_GetReal(go, "--eset"))       < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--ere")        && fprintf(cfg->ofp, "# minimum rel entropy target:       %f bits\n",   esl_opt_GetReal(go, "--ere"))        < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--esigma")     && fprintf(cfg->ofp, "# entropy target sigma parameter:   %f bits\n",   esl_opt_GetReal(go, "--esigma"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--eid")        && fprintf(cfg->ofp, "# frac id cutoff for --eclust:      %f\n",        esl_opt_GetReal(go, "--eid"))        < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--pnone")      && fprintf(cfg->ofp, "# prior scheme:                     none\n")                                           < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--plaplace")   && fprintf(cfg->ofp, "# prior scheme:                     Laplace +1\n")                                     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--EmL")        && fprintf(cfg->ofp, "# seq length for MSV Gumbel mu fit: %d\n",        esl_opt_GetInteger(go, "--EmL"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--EmN")        && fprintf(cfg->ofp, "# seq number for MSV Gumbel mu fit: %d\n",        esl_opt_GetInteger(go, "--EmN"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--EvL")        && fprintf(cfg->ofp, "# seq length for Vit Gumbel mu fit: %d\n",        esl_opt_GetInteger(go, "--EvL"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--EvN")        && fprintf(cfg->ofp, "# seq number for Vit Gumbel mu fit: %d\n",        esl_opt_GetInteger(go, "--EvN"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--EfL")        && fprintf(cfg->ofp, "# seq length for Fwd exp tau fit:   %d\n",        esl_opt_GetInteger(go, "--EfL"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--EfN")        && fprintf(cfg->ofp, "# seq number for Fwd exp tau fit:   %d\n",        esl_opt_GetInteger(go, "--EfN"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--Eft")        && fprintf(cfg->ofp, "# tail mass for Fwd exp tau fit:    %f\n",        esl_opt_GetReal(go, "--Eft"))        < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--singlemx")   && fprintf(cfg->ofp, "# use score matrix for 1-seq MSAs:  on\n")                                              < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--popen")      && fprintf(cfg->ofp, "# gap open probability:             %f\n",         esl_opt_GetReal   (go, "--popen"))   < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--pextend")    && fprintf(cfg->ofp, "# gap extend probability:           %f\n",         esl_opt_GetReal   (go, "--pextend")) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--mx")         && fprintf(cfg->ofp, "# subst score matrix (built-in):    %s\n",         esl_opt_GetString (go, "--mx"))      < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--mxfile")     && fprintf(cfg->ofp, "# subst score matrix (file):        %s\n",         esl_opt_GetString (go, "--mxfile"))  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--maxinsertlen")  && fprintf(cfg->ofp, "# max insert length:                %d\n",         esl_opt_GetInteger (go, "--maxinsertlen"))  < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");

#ifdef HMMER_THREADS
  if (esl_opt_IsUsed(go, "--cpu")        && fprintf(cfg->ofp, "# number of worker threads:         %d\n",        esl_opt_GetInteger(go, "--cpu"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
#endif
  if (esl_opt_IsUsed(go, "--seed"))  {
    if (esl_opt_GetInteger(go, "--seed") == 0  && fprintf(cfg->ofp,"# random number seed:               one-time arbitrary\n")                        < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
    else if                              (  fprintf(cfg->ofp,"# random number seed set to:        %d\n",         esl_opt_GetInteger(go, "--seed"))    < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  }
  if (esl_opt_IsUsed(go, "--w_beta")     && fprintf(cfg->ofp, "# window length tail mass:          %g bits\n",   esl_opt_GetReal(go, "--w_beta"))     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (esl_opt_IsUsed(go, "--w_length")   && fprintf(cfg->ofp, "# window length :                   %d\n",        esl_opt_GetInteger(go, "--w_length"))< 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");

  if (fprintf(cfg->ofp, "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -\n\n") < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  return eslOK;
}

void
apply_fixed_gap_params(P7_HMM *hmm, double popen, double pextend){
  int k;
  for (k = 0; k <= hmm->M; k++)
  {
     if (popen != -1) {
        hmm->t[k][p7H_MM] = 1.0 - 2 * popen;
        hmm->t[k][p7H_MI] = popen;
        hmm->t[k][p7H_MD] = popen;
     }
     if (pextend != -1) {
        hmm->t[k][p7H_IM] = 1.0 - pextend;
        hmm->t[k][p7H_II] = pextend;
        hmm->t[k][p7H_DM] = 1.0 - pextend;
        hmm->t[k][p7H_DD] = pextend;
     }
  }

  /* Deal w/ special stuff at node M, overwriting a little of what we
   * just did.
   */
  if (popen != -1) {
    hmm->t[hmm->M][p7H_MM] = 1.0 - popen;
  }
  hmm->t[hmm->M][p7H_MD] = 0.;
  hmm->t[hmm->M][p7H_DM] = 1.0;
  hmm->t[hmm->M][p7H_DD] = 0.;

}

int
main(int argc, char **argv)
{

  ESL_GETOPTS     *go = NULL;   /* command line processing                 */
  ESL_STOPWATCH   *w  = esl_stopwatch_Create();
  struct cfg_s     cfg;

  /* Set processor specific flags */
  impl_Init();

  cfg.infile     = NULL;
  cfg.hmmfile     = NULL;

  /* Parse the command line
   */
  process_commandline(argc, argv, &go, &cfg.hmmfile, &cfg.infile);

  /* Initialize what we can in the config structure (without knowing the alphabet yet).
   */
  cfg.ofp         = NULL;
  cfg.fmt         = eslMSAFILE_UNKNOWN;    /* autodetect alignment format by default. */
  cfg.afp         = NULL;
  cfg.sfp         = NULL;
  cfg.abc         = NULL;
  cfg.hmmfp       = NULL;
  cfg.postmsafile = esl_opt_GetString(go, "-O"); /* NULL by default */
  cfg.postmsafp         = NULL;

  cfg.nali       = 0;                      /* this counter is incremented in masters */
  cfg.nnamed     = 0;                      /* 0 or 1 if a single MSA; == nali if multiple MSAs */
  cfg.hmmName    = esl_opt_GetString(go, "-n"); /* NULL by default */

  if (esl_opt_IsOn(go, "--informat")) {
    cfg.fmt = esl_msafile_EncodeFormat(esl_opt_GetString(go, "--informat"));
    if (cfg.fmt == eslMSAFILE_UNKNOWN) {
      /* Not an MSA format name; try unaligned sequence format names (e.g. "fasta") */
      if (esl_sqio_EncodeFormat(esl_opt_GetString(go, "--informat")) != eslSQFILE_UNKNOWN)
        cfg.fmt = -1;  /* sentinel: force unaligned sequence file mode */
      else
        p7_Fail("%s is not a recognized input file format\n", esl_opt_GetString(go, "--informat"));
    }
  }

  /* This is from the MPI - maybe we don't need it */

  /* Start timing. */
  esl_stopwatch_Start(w);

  usual_master(go, &cfg);
  esl_stopwatch_Stop(w);

  fputc('\n', cfg.ofp);
  esl_stopwatch_Display(cfg.ofp, w, "# CPU time: ");

  /* Clean up the shared cfg.
   */
  if (esl_opt_IsOn(go, "-o")) { fclose(cfg.ofp); }
  if (cfg.afp)   esl_msafile_Close(cfg.afp);
  if (cfg.sfp)   esl_sqfile_Close(cfg.sfp);
  if (cfg.abc)   esl_alphabet_Destroy(cfg.abc);
  if (cfg.hmmfp) fclose(cfg.hmmfp);

  esl_getopts_Destroy(go);
  esl_stopwatch_Destroy(w);

  return 0;
}


/* usual_master()
 * The usual version of hmmbuild, serial or threaded
 * For each MSA, build an HMM and save it.
 *
 * A master can only return if it's successful.
 * All errors are handled immediately and fatally with p7_Fail() or equiv.
 */
static int
usual_master(const ESL_GETOPTS *go, struct cfg_s *cfg)
{

  int              ncpus    = 0;
  int              infocnt  = 0;
  WORKER_INFO     *info     = NULL;
#ifdef HMMER_THREADS
  WORK_ITEM       *item     = NULL;
  ESL_THREADS     *threadObj= NULL;
  ESL_WORK_QUEUE  *queue    = NULL;
#endif
  double           popen;
  double           pextend;
  int              a_type;
  int              i;
  int              status;


  /* Open files, set alphabet.
   *   cfg->afp       - open alignment file for input
   *   cfg->sfp       - open unaligned sequence file for input
   *   cfg->abc       - alphabet expected or guessed in ali file
   *   cfg->hmmfp     - open HMM file for output
   *   cfg->postmsafp - optional open MSA resave file, or NULL
   *   cfg->ofp      - optional open output file, or stdout
   */

  /* Auto-detect whether input is an MSA or unaligned sequence file.
   * When the format is unknown, open as MSA and probe-read one entry to
   * distinguish aligned from unaligned FASTA (which have the same extension).
   * For explicitly specified formats, open directly — probing is unnecessary
   * and impossible for non-seekable streams like stdin ('-').
   */
  if (cfg->fmt == -1) {
    /* User explicitly specified an unaligned sequence format (e.g. --informat fasta):
     * cfg->afp stays NULL so sequence mode is used below. */
    cfg->fmt = eslMSAFILE_UNKNOWN;
  } else if (cfg->fmt != eslMSAFILE_UNKNOWN) {
    /* Explicit MSA format: open directly without probe (works for stdin too). */
    status = esl_msafile_Open(&(cfg->abc), cfg->infile, NULL, cfg->fmt, NULL, &(cfg->afp));
    if (status != eslOK) esl_msafile_OpenFailure(cfg->afp, status);
    if (cfg->abc != NULL && cfg->abc->type != eslAMINO)
      p7_Fail("bathbuild requires an amino acid MSA or sequence file as input");
  } else {
    /* Auto-detect format: probe to resolve FASTA ambiguity.
     * stdin is blocked from auto-detect by process_commandline. */
    ESL_MSA *probe_msa    = NULL;
    int      probe_status;
    int      detected_fmt;

    status = esl_msafile_Open(&(cfg->abc), cfg->infile, NULL, cfg->fmt, NULL, &(cfg->afp));
    if (status != eslOK) esl_msafile_OpenFailure(cfg->afp, status);
    if (cfg->abc != NULL && cfg->abc->type != eslAMINO)
      p7_Fail("bathbuild requires an amino acid MSA or sequence file as input");

    detected_fmt = cfg->afp->format;
    probe_status = esl_msafile_Read(cfg->afp, &probe_msa);

    if (detected_fmt == eslMSAFILE_AFA) {
      /* Auto-detected FASTA. Three sub-cases: */
      if (probe_status == eslOK && probe_msa != NULL && probe_msa->nseq > 1) {
        /* Same-length multi-sequence FASTA: ambiguous. */
        esl_msa_Destroy(probe_msa);
        esl_msafile_Close(cfg->afp);
        cfg->afp = NULL;
        p7_Fail("Cannot determine whether sequences are aligned or unaligned; please specify: --informat [afa|fasta]\n", cfg->infile);
      } else {
        /* Mismatched lengths (eslEFORMAT), single sequence (eslOK, nseq==1),
         * or empty file (eslEOF): treat as unaligned sequence file. */
        esl_msa_Destroy(probe_msa);
        esl_msafile_Close(cfg->afp);
        cfg->afp = NULL;
      }
    } else if (probe_status == eslOK || probe_status == eslEOF) {
      /* Valid non-FASTA MSA (or empty file): close and reopen to rewind. */
      esl_msa_Destroy(probe_msa);
      esl_msafile_Close(cfg->afp);
      cfg->afp = NULL;
      status = esl_msafile_Open(&(cfg->abc), cfg->infile, NULL, detected_fmt, NULL, &(cfg->afp));
      if (status != eslOK) esl_msafile_OpenFailure(cfg->afp, status);
    } else {
      /* Genuine format error. */
      esl_msa_Destroy(probe_msa);
      esl_msafile_ReadFailure(cfg->afp, probe_status);
    }
  }

  if (cfg->afp == NULL) {
    /* Sequence file mode: file was auto-detected as unaligned FASTA. */
    if (cfg->postmsafile != NULL)
      p7_Fail("The -O option requires an MSA input file, but the input appears to be an unaligned sequence file.\n");

    status = esl_sqfile_Open(cfg->infile, eslSQFILE_UNKNOWN, NULL, &(cfg->sfp));
    if      (status == eslENOTFOUND) p7_Fail("Failed to open input sequence file %s for reading\n",          cfg->infile);
    else if (status == eslEFORMAT)   p7_Fail("Input sequence file %s is empty or misformatted\n",            cfg->infile);
    else if (status == eslEINVAL)    p7_Fail("Can't autodetect format of a stdin or .gz seqfile");
    else if (status != eslOK)        p7_Fail("Unexpected error %d opening input sequence file %s\n", status, cfg->infile);

    if (cfg->abc == NULL) {
      status = esl_sqfile_GuessAlphabet(cfg->sfp, &a_type);
      if (status == eslEFORMAT) p7_Fail("Parse failed (sequence file %s):\n%s\n", cfg->infile, esl_sqfile_GetErrorBuf(cfg->sfp));
      if (a_type == eslUNKNOWN) p7_Fail("Unable to guess alphabet for input file %s\n", cfg->infile);
      cfg->abc = esl_alphabet_Create(a_type);
    }
    if (cfg->abc->type != eslAMINO) p7_Fail("bathbuild requires an amino acid MSA or sequence file as input");
  }

  cfg->hmmfp = fopen(cfg->hmmfile, "w");
  if (cfg->hmmfp == NULL) p7_Fail("Failed to open HMM file %s for writing", cfg->hmmfile);

  if (esl_opt_IsUsed(go, "-o"))
    {
      cfg->ofp = fopen(esl_opt_GetString(go, "-o"), "w");
      if (cfg->ofp == NULL) p7_Fail("Failed to open -o output file %s\n", esl_opt_GetString(go, "-o"));
    }
  else cfg->ofp = stdout;

  if (cfg->postmsafile)
    {
      cfg->postmsafp = fopen(cfg->postmsafile, "w");
      if (cfg->postmsafp == NULL) p7_Fail("Failed to resave MSA file %s", cfg->postmsafile);
    }
  else cfg->postmsafp = NULL;

  /* Looks like the i/o is set up successfully...
   * Initial output to the user
   */
  p7_banner(cfg->ofp, go->argv[0], banner);
  output_header(go, cfg);                                          /* cheery output header                                */
  output_result(cfg, NULL, 0, NULL, NULL, NULL, NULL, 0.0);        /* tabular results header (with no args, special-case) */

#ifdef HMMER_THREADS
  /* initialize thread data */
  ncpus = ESL_MIN(esl_opt_GetInteger(go, "--cpu"), esl_threads_GetCPUCount());
  if (ncpus > 0)
    {
      threadObj = esl_threads_Create(&pipeline_thread);
      queue = esl_workqueue_Create(ncpus * 2);
    }
#endif

  infocnt = (ncpus == 0) ? 1 : ncpus;
  ESL_ALLOC(info, (ptrdiff_t) sizeof(*info) * infocnt);

  for (i = 0; i < infocnt; ++i)
  {

      info[i].bg = p7_bg_Create(cfg->abc);
      info[i].bld = p7_builder_Create(go, cfg->abc);

      if (info[i].bld == NULL)  p7_Fail("p7_builder_Create failed");

      if ( esl_opt_IsOn(go, "--maxinsertlen") )
        info[i].bld->max_insert_len    = esl_opt_GetInteger(go, "--maxinsertlen");

      if ( cfg->abc->type == eslDNA || cfg->abc->type == eslRNA ) {
        //If user hasn't overridden defaults, assign the nucleotide defaults
        popen   = esl_opt_IsUsed(go, "--popen")   ? esl_opt_GetReal(go, "--popen")   : 0.03125;
        pextend = esl_opt_IsUsed(go, "--pextend") ? esl_opt_GetReal(go, "--pextend") : 0.75;
      } else {
        //protein defaults
        popen   = esl_opt_IsUsed(go, "--popen")   ? esl_opt_GetReal(go, "--popen")   : 0.02;
        pextend = esl_opt_IsUsed(go, "--pextend") ? esl_opt_GetReal(go, "--pextend") : 0.4;
      }

      /* Default matrix is stored in the --mx option, so it's always IsOn().
       * Check --mxfile first; then go to the --mx option and the default.
       */
      if ( esl_opt_IsUsed(go, "--singlemx") || cfg->sfp != NULL) {
        char  *mx      = esl_opt_GetString(go, "--mx");

        if ( cfg->abc->type == eslDNA || cfg->abc->type == eslRNA ) {
          //If user hasn't overridden defaults, assign the nucleotide defaults
          if ( !esl_opt_IsUsed(go, "--mx") )       mx      = "DNA1";
        }
        if (esl_opt_IsOn(go, "--mxfile")) status = p7_builder_SetScoreSystem (info[i].bld, esl_opt_GetString(go, "--mxfile"), NULL, popen, pextend, info[i].bg);
        else                              status = p7_builder_LoadScoreSystem(info[i].bld, mx,                                      popen, pextend, info[i].bg);
        if (status != eslOK) p7_Fail("Failed to set single query seq score system:\n%s\n", info[i].bld->errbuf);
      } else {
        if (esl_opt_IsUsed(go, "--popen") )  info[i].bld->popen   = popen;
        if (esl_opt_IsUsed(go, "--pextend")) info[i].bld->pextend = pextend;
      }

      /* special arguments for hmmbuild */
          info[i].bld->fsprob = p7P_FSPROB;
      //frameshift stats are opt-in, as in bathsearch; bathconvert adds them later if needed
      info[i].bld->nostats    = esl_opt_GetBoolean(go, "--nostats");
      info[i].bld->fs         = esl_opt_GetBoolean(go, "--fs");
      info[i].bld->w_len      = (go != NULL && esl_opt_IsOn (go, "--w_length")) ?  esl_opt_GetInteger(go, "--w_length"): -1;
      info[i].bld->w_beta     = (go != NULL && esl_opt_IsOn (go, "--w_beta"))   ?  esl_opt_GetReal   (go, "--w_beta")    : p7_DEFAULT_WINDOW_BETA;
      if ( info[i].bld->w_beta < 0 || info[i].bld->w_beta > 1  ) esl_fatal("Invalid window-length beta value\n");

#ifdef HMMER_THREADS
      info[i].queue = queue;
      if (ncpus > 0) esl_threads_AddThread(threadObj, &info[i]);
#endif
  }

#ifdef HMMER_THREADS
  for (i = 0; i < ncpus * 2; ++i)
  {
      ESL_ALLOC(item, sizeof(*item));

      item->nali      = 0;
      item->processed = FALSE;
      item->postmsa   = NULL;
      item->msa       = NULL;
      item->hmm       = NULL;
      item->entropy   = 0.0;

      status = esl_workqueue_Init(queue, item);
      if (status != eslOK) esl_fatal("Failed to add block to work queue");
  }
#endif

#ifdef HMMER_THREADS
  if (ncpus > 0)  thread_loop(threadObj, queue, cfg, go);
  else            serial_loop(info, cfg, go);
#else
  serial_loop(info, cfg, go);
#endif

  for (i = 0; i < infocnt; ++i)
  {
      p7_bg_Destroy(info[i].bg);
      p7_builder_Destroy(info[i].bld);
  }

#ifdef HMMER_THREADS
  if (ncpus > 0)
  {
      esl_workqueue_Reset(queue);
      while (esl_workqueue_Remove(queue, (void **) &item) == eslOK)
      {
        free(item);
      }
      esl_workqueue_Destroy(queue);
      esl_threads_Destroy(threadObj);
  }
#endif

  free(info);
  return eslOK;

 ERROR:
  return eslFAIL;
}



static void
serial_loop(WORKER_INFO *info, struct cfg_s *cfg, const ESL_GETOPTS *go)
{
  P7_BUILDER *bld         = NULL;
  ESL_MSA    *msa         = NULL;
  ESL_SQ     *sq          = NULL;
  ESL_MSA    *postmsa     = NULL;
  ESL_MSA   **postmsa_ptr = (cfg->postmsafile != NULL) ? &postmsa : NULL;
  P7_HMM     *hmm         = NULL;
  char        errmsg[eslERRBUFSIZE];
  int         status;

  double      entropy;

  if (cfg->afp != NULL) {
    cfg->nali = 0;
    while ((status = esl_msafile_Read(cfg->afp, &msa)) != eslEOF)
      {
        if (status != eslOK) esl_msafile_ReadFailure(cfg->afp, status);
        cfg->nali++;

        if ((status = set_msa_name(cfg, errmsg, msa)) != eslOK) p7_Fail("%s\n", errmsg); /* cfg->nnamed gets incremented in this call */


        /*         bg   new-HMM trarr gm   om  */
        if ( msa->nseq == 1 && esl_opt_IsUsed(go, "--singlemx")) {
          if ((status = esl_sq_FetchFromMSA(msa, 0, &sq)) != eslOK) p7_Fail("build failed: %s", bld->errbuf);
          if ((status = p7_SingleBuilder(info->bld, sq, info->bg, &hmm, NULL, NULL, NULL)) != eslOK) p7_Fail("build failed: %s", bld->errbuf);
          esl_sq_Destroy(sq);
          sq = NULL;
          hmm->eff_nseq = 1;
        } else {
          if ((status = p7_Builder(info->bld, msa, info->bg, &hmm, NULL, NULL, NULL, NULL, NULL,  postmsa_ptr )) != eslOK) p7_Fail("build failed: %s", bld->errbuf);

          //if not --singlemx, but the user set the popen/pextend flags, override the computed gap params now:
          if (info->bld->popen != -1 || info->bld->pextend != -1) {
            apply_fixed_gap_params(hmm, info->bld->popen, info->bld->pextend);
          }
        }
        entropy = p7_MeanMatchRelativeEntropy(hmm, info->bg);
        if ((status = output_result(cfg, errmsg, cfg->nali, msa, NULL, hmm, postmsa, entropy))         != eslOK) p7_Fail(errmsg);

        p7_hmm_Destroy(hmm);
        esl_msa_Destroy(msa);
        esl_msa_Destroy(postmsa);
      }
  } else {
    esl_sqfile_SetDigital(cfg->sfp, cfg->abc);
    sq = esl_sq_CreateDigital(cfg->abc);
    while ((status = esl_sqio_Read(cfg->sfp, sq)) != eslEOF)
      {
         cfg->nali++;
         if (status != eslOK) p7_Fail("reading unaligned sequences from input file %s (%d)\n", cfg->infile, status);
         if ((status = p7_SingleBuilder(info->bld, sq, info->bg, &hmm, NULL, NULL, NULL)) != eslOK) p7_Fail("build failed: %s", bld->errbuf);

         hmm->eff_nseq = 1;
         entropy = p7_MeanMatchRelativeEntropy(hmm, info->bg);
         if ((status = output_result(cfg, errmsg, cfg->nali, NULL, sq, hmm, postmsa, entropy))         != eslOK) p7_Fail(errmsg);

         esl_sq_Reuse(sq);
         p7_hmm_Destroy(hmm);
      }
  }

  if(sq != NULL) esl_sq_Destroy(sq);

}

#ifdef HMMER_THREADS
static void
thread_loop(ESL_THREADS *obj, ESL_WORK_QUEUE *queue, struct cfg_s *cfg, const ESL_GETOPTS *go)
{
  int          status    = eslOK;
  int          sstatus   = eslOK;
  int          processed = 0;
  WORK_ITEM   *item;
  void        *newItem;

  int           next     = 1;
  PENDING_ITEM *top      = NULL;
  PENDING_ITEM *empty    = NULL;
  PENDING_ITEM *tmp      = NULL;

  char        errmsg[eslERRBUFSIZE];

  esl_workqueue_Reset(queue);
  esl_threads_WaitForStart(obj);

  status = esl_workqueue_ReaderUpdate(queue, NULL, &newItem);
  if (status != eslOK) esl_fatal("Work queue reader failed");

  /* Main loop: */
  item = (WORK_ITEM *) newItem;
  while (sstatus == eslOK) {
    if (cfg->afp != NULL) {
      item->sq = NULL;
      sstatus = esl_msafile_Read(cfg->afp, &item->msa);


      if (sstatus == eslOK) {
        item->nali = ++cfg->nali;
        if (set_msa_name(cfg, errmsg, item->msa) != eslOK) p7_Fail("%s\n", errmsg);
      }
      else if (sstatus == eslEOF && processed < cfg->nali) sstatus = eslOK;
      else if (sstatus != eslEOF)
        esl_msafile_ReadFailure(cfg->afp, sstatus);

      if (sstatus == eslOK) {
        item->force_single = esl_opt_IsUsed(go, "--singlemx");
        status = esl_workqueue_ReaderUpdate(queue, item, &newItem);
        if (status != eslOK) esl_fatal("Work queue reader failed");

        /* process any results */
        item = (WORK_ITEM *) newItem;

        if (item->processed == TRUE) {
          ++processed;

          /* try to keep the input output order the same */
          if (item->nali == next) {
            sstatus = output_result(cfg, errmsg, item->nali, item->msa, NULL, item->hmm, item->postmsa, item->entropy);
            if (sstatus != eslOK) p7_Fail(errmsg);

            p7_hmm_Destroy(item->hmm);
            esl_msa_Destroy(item->msa);
            esl_msa_Destroy(item->postmsa);

            ++next;

            /* output any pending msa as long as the order
             * remains the same as read in.
             */
            while (top != NULL && top->nali == next) {
              sstatus = output_result(cfg, errmsg, top->nali, top->msa, NULL, top->hmm, top->postmsa, top->entropy);
              if (sstatus != eslOK) p7_Fail(errmsg);

              p7_hmm_Destroy(top->hmm);
              esl_msa_Destroy(top->msa);
              esl_msa_Destroy(top->postmsa);

              tmp = top;
              top = tmp->next;

              tmp->next = empty;
              empty     = tmp;

              ++next;
            }
          } else {
            /* queue up the msa so the sequence order is the same in
             * the .sto and .hmm
             */
            if (empty != NULL) {
              tmp   = empty;
              empty = tmp->next;
            } else {
              ESL_ALLOC(tmp, sizeof(PENDING_ITEM));
            }

            tmp->nali     = item->nali;
            tmp->hmm      = item->hmm;
            tmp->msa      = item->msa;
            tmp->postmsa  = item->postmsa;
            tmp->entropy  = item->entropy;

            /* add the msa to the pending list */
            if (top == NULL || tmp->nali < top->nali) {
              tmp->next = top;
              top       = tmp;
            } else {
              PENDING_ITEM *ptr = top;
              while (ptr->next != NULL && tmp->nali > ptr->next->nali) {
                ptr = ptr->next;
              }
              tmp->next = ptr->next;
              ptr->next = tmp;
            }
          }

          item->nali      = 0;
          item->processed = FALSE;
          item->hmm       = NULL;
          item->msa       = NULL;
          item->postmsa   = NULL;
          item->entropy   = 0.0;
        }
      }
    } else {  // input is unaligned sequences
      item->msa = NULL;
      esl_sqfile_SetDigital(cfg->sfp, cfg->abc);
      item->sq = esl_sq_CreateDigital(cfg->abc);
      sstatus = esl_sqio_Read(cfg->sfp, item->sq);

      if (sstatus == eslOK) item->nali = ++cfg->nali;

      else if (sstatus == eslEOF) {
          if (processed < cfg->nali) sstatus = eslOK;
          if (item->sq != NULL) {
            esl_sq_Destroy(item->sq);
            item->sq = NULL;
          }
      }
      else if (sstatus != eslEOF)
        if (status != eslOK) p7_Fail("reading unaligned sequences from input file %s (%d)\n", cfg->infile, sstatus);

       if (sstatus == eslOK) {
        item->force_single = esl_opt_IsUsed(go, "--singlemx");
        status = esl_workqueue_ReaderUpdate(queue, item, &newItem);
        if (status != eslOK) esl_fatal("Work queue reader failed");

        /* process any results */
        item = (WORK_ITEM *) newItem;
        if (item->processed == TRUE) {
          ++processed;

          /* try to keep the input output order the same */
          if (item->nali == next) {
            sstatus = output_result(cfg, errmsg, item->nali, NULL, item->sq, item->hmm, NULL, item->entropy);
            if (sstatus != eslOK) p7_Fail(errmsg);

            if(item->hmm != NULL) p7_hmm_Destroy(item->hmm);
            if(item->sq  != NULL) esl_sq_Destroy(item->sq);

            ++next;

            /* output any pending msa as long as the order
             * remains the same as read in.
             */
            while (top != NULL && top->nali == next) {
              sstatus = output_result(cfg, errmsg, top->nali, NULL, top->sq, top->hmm, NULL, top->entropy);
              if (sstatus != eslOK) p7_Fail(errmsg);

              if(item->hmm != NULL) p7_hmm_Destroy(top->hmm);
              if(item->sq  != NULL) esl_sq_Destroy(top->sq);

              tmp = top;
              top = tmp->next;

              tmp->next = empty;
              empty     = tmp;

              ++next;
            }
          } else {
            /* queue up the msa so the sequence order is the same in
             * the .sto and .hmm
             */
            if (empty != NULL) {
              tmp   = empty;
              empty = tmp->next;
            } else {
              ESL_ALLOC(tmp, sizeof(PENDING_ITEM));
            }

            tmp->nali     = item->nali;
            tmp->hmm      = item->hmm;
            tmp->sq       = item->sq;
            tmp->entropy  = item->entropy;

            /* add the msa to the pending list */
            if (top == NULL || tmp->nali < top->nali) {
              tmp->next = top;
              top       = tmp;
            } else {
              PENDING_ITEM *ptr = top;
              while (ptr->next != NULL && tmp->nali > ptr->next->nali) {
                ptr = ptr->next;
              }
              tmp->next = ptr->next;
              ptr->next = tmp;
            }
          }

          item->nali      = 0;
          item->processed = FALSE;
          item->hmm       = NULL;
          item->sq       = NULL;
          item->postmsa   = NULL;
          item->entropy   = 0.0;
        }
      }
    }
  }
  if (top != NULL) esl_fatal("Top is not empty\n");

  while (empty != NULL) {
    tmp   = empty;
    empty = tmp->next;
    free(tmp);
  }

  status = esl_workqueue_ReaderUpdate(queue, item, NULL);
  if (status != eslOK) esl_fatal("Work queue reader failed");

  if (sstatus == eslEOF)
    {
      /* wait for all the threads to complete */
      esl_threads_WaitForFinish(obj);
      esl_workqueue_Complete(queue);
    }
  return;

 ERROR:
  p7_Fail("thread_loop failed: memory allocation problem");
}

static void
pipeline_thread(void *arg)
{
  int           workeridx;
  int           status;

  WORK_ITEM    *item;
  void         *newItem;

  WORKER_INFO  *info;
  ESL_THREADS  *obj;
  ESL_SQ     *sq          = NULL;

  obj = (ESL_THREADS *) arg;
  esl_threads_Started(obj, &workeridx);

  info = (WORKER_INFO *) esl_threads_GetData(obj, workeridx);

  status = esl_workqueue_WorkerUpdate(info->queue, NULL, &newItem);
  if (status != eslOK) esl_fatal("Work queue worker failed");

  /* loop until all blocks have been processed */
  item = (WORK_ITEM *) newItem;

  while (item->msa != NULL)
    {
      if ( item->msa->nseq == 1 && item->force_single) {

        status = esl_sq_FetchFromMSA(item->msa, 0, &sq);
        if (status != eslOK) p7_Fail("build failed: %s", info->bld->errbuf);

        status = p7_SingleBuilder(info->bld, sq, info->bg, &item->hmm, NULL, NULL, NULL);
        if (status != eslOK) p7_Fail("build failed: %s", info->bld->errbuf);

        esl_sq_Destroy(sq);
        sq = NULL;
        item->hmm->eff_nseq = 1;
      } else {

        status = p7_Builder(info->bld, item->msa, info->bg, &item->hmm, NULL, NULL, NULL, NULL, NULL, &item->postmsa);
        if (status != eslOK) p7_Fail("build failed: %s", info->bld->errbuf);
        //if not --singlemx, but the user set the popen/pextend flags, override the computed gap params now:
        if (info->bld->popen != -1 || info->bld->pextend != -1) {
          apply_fixed_gap_params(item->hmm, info->bld->popen, info->bld->pextend);
        }
      }
      item->entropy   = p7_MeanMatchRelativeEntropy(item->hmm, info->bg);
      item->processed = TRUE;

      status = esl_workqueue_WorkerUpdate(info->queue, item, &newItem);
      if (status != eslOK) esl_fatal("Work queue worker failed");

      item = (WORK_ITEM *) newItem;

    }
    while (item->sq != NULL)
    {
        status = p7_SingleBuilder(info->bld, item->sq, info->bg, &item->hmm, NULL, NULL, NULL);
        if (status != eslOK) p7_Fail("build failed: %s", info->bld->errbuf);

        item->hmm->eff_nseq = 1;
        item->entropy   = p7_MeanMatchRelativeEntropy(item->hmm, info->bg);
        item->processed = TRUE;

      status = esl_workqueue_WorkerUpdate(info->queue, item, &newItem);
      if (status != eslOK) esl_fatal("Work queue worker failed");

      item = (WORK_ITEM *) newItem;
    }

  status = esl_workqueue_WorkerUpdate(info->queue, item, NULL);
  if (status != eslOK) esl_fatal("Work queue worker failed");

  esl_threads_Finished(obj, workeridx);
  return;
}
#endif   /* HMMER_THREADS */




static int
output_result(const struct cfg_s *cfg, char *errbuf, int idx, ESL_MSA *msa, ESL_SQ *sq, P7_HMM *hmm, ESL_MSA *postmsa, double entropy)
{
  int status;

  /* Special case: output the tabular results header.
   * Arranged this way to keep the two fprintf()'s close together in the code,
   * so we can keep the data and labels properly sync'ed.
   */
  if (msa == NULL  && sq == NULL)
  {
    if (cfg->abc->type == eslAMINO) {
      if (fprintf(cfg->ofp, "# %-6s %-20s %5s %5s %5s %4s %8s %6s %s\n", "idx",    "name",                 "nseq",  "len",   "mlen",  "ctbl", "eff_nseq",  "re/pos",  "description")     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
      if (fprintf(cfg->ofp, "# %-6s %-20s %5s %5s %5s %4s %8s %6s %s\n", "------", "--------------------", "-----", "-----", "-----", "----", "--------",  "------",  "-----------") < 0) ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
    } else {
      if (fprintf(cfg->ofp, "# %-6s %-20s %5s %5s %5s %5s %8s %6s %s\n", "idx", "name",                 "nseq",  "len",  "mlen",  "W", "eff_nseq",  "re/pos",  "description")     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
      if (fprintf(cfg->ofp, "# %-6s %-20s %5s %5s %5s %5s %8s %6s %s\n", "------", "--------------------", "-----", "-----", "-----", "-----", "--------",  "------",  "-----------") < 0) ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
    }
    return eslOK;
  }
  if ((status = p7_hmmfile_WriteASCII(cfg->hmmfp, p7_BATH_3f, hmm)) != eslOK) ESL_FAIL(status, errbuf, "HMM save failed");
                     /* #   name nseq alen M max_length eff_nseq re/pos description */
  if (msa != NULL)
  {
    if (cfg->abc->type == eslAMINO) {
      if (fprintf(cfg->ofp, "  %-6d %-20s %5d %5" PRId64 " %5d %4d %8.2f %6.3f %s\n",
          idx,
          (msa->name != NULL) ? msa->name : "",
          msa->nseq,
          msa->alen,
          hmm->M,
          hmm->ct,
          hmm->eff_nseq,
          entropy,
          (msa->desc != NULL) ? msa->desc : "") < 0)
      ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");

    } else {
      if (fprintf(cfg->ofp, "%-5d %-20s %5d %5" PRId64 " %5d %5d %8.2f %6.3f %s\n",
          idx,
          (msa->name != NULL) ? msa->name : "",
          msa->nseq,
          msa->alen,
          hmm->M,
          hmm->max_length,
          hmm->eff_nseq,
          entropy,
          (msa->desc != NULL) ? msa->desc : "") < 0)
      ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
    }

    if (cfg->postmsafp != NULL && postmsa != NULL) {
      esl_msafile_Write(cfg->postmsafp, postmsa, eslMSAFILE_STOCKHOLM);
    }
  }
  else if (sq != NULL) {
    if (cfg->abc->type == eslAMINO) {
      if (fprintf(cfg->ofp, "  %-6d %-20s %5d %5" PRId64 " %5d %4d %8.2f %6.3f %s\n",
          idx,
          (sq->name != NULL) ? sq->name : "",
          1,
          sq->n,
          hmm->M,
          hmm->ct,
          hmm->eff_nseq,
          entropy,
          (sq->desc != NULL) ? sq->desc : "") < 0)
          ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
      } else {
                if (fprintf(cfg->ofp, "%-5d %-20s %5d %5" PRId64 " %5d %5d %8.2f %6.3f %s\n",
          idx,
          (sq->name != NULL) ? sq->name : "",
          1,
          sq->n,
          hmm->M,
          hmm->max_length,
          hmm->eff_nseq,
          entropy,
          (sq->desc != NULL) ? sq->desc : "") < 0)
          ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
      }
    }
  return eslOK;
}



/* set_msa_name()
 * Make sure the alignment has a name; this name will
 * then be transferred to the model.
 *
 * We can only do this for a single alignment in a file. For multi-MSA
 * files, each MSA is required to have a name already.
 *
 * Priority is:
 *      1. Use -n <name> if set, overriding any name the alignment might already have.
 *      2. Use alignment's existing name, if non-NULL.
 *      3. Make a name, from alignment file name without path and without filename extension
 *         (e.g. "/usr/foo/globins.slx" gets named "globins")
 * If none of these succeeds, return <eslEINVAL>.
 *
 * If a multiple MSA database (e.g. Stockholm/Pfam), and we encounter
 * an MSA that doesn't already have a name, return <eslEINVAL> if nali > 1.
 * (We don't know we're in a multiple MSA database until we're on the second
 * alignment.)
 *
 * Because we can't tell whether we've got more than one
 * alignment 'til we're on the second one, these fatal errors
 * only happen after the first HMM has already been built.
 * Oh well.
 */
static int
set_msa_name(struct cfg_s *cfg, char *errbuf, ESL_MSA *msa)
{
  char *name = NULL;
  int   status;

  if(cfg->nali == 1) {
    if  (cfg->hmmName != NULL) { // -n flag used to name hmm
      if ((status = esl_msa_SetName(msa, cfg->hmmName, -1)) != eslOK) return status;
      cfg->nnamed++;
    }
    else if (msa->name != NULL) { // MSA file has annotation
      cfg->nnamed++;
    }
    else if (cfg->afp->bf->filename) // Use filename
    {
      if ((status = esl_FileTail(cfg->afp->bf->filename, TRUE, &name)) != eslOK) return status; /* TRUE=nosuffix */
      if ((status = esl_msa_SetName(msa, name, -1))                    != eslOK) return status;
      free(name);
      cfg->nnamed++;
    }
    else ESL_FAIL(eslEINVAL, errbuf, "Failed to set model name: msa has no name, no msa filename, and no -n");
  }
  else {
    if      (cfg->hmmName   != NULL) ESL_FAIL(eslEINVAL, errbuf, "Oops. Wait. You can't use -n with multiple alignments");
    else if (msa->name != NULL)      cfg->nnamed++;
    else                             ESL_FAIL(eslEINVAL, errbuf, "Oops. Wait. I need name annotation on each alignment in a multi MSA file; failed on #%d", cfg->nali+1);
  }

  /* special kind of failure: the *first* alignment didn't have a name, and we used the filename to
  * construct one; now that we see a second alignment, we realize this was a boo-boo*/
  if (cfg->nnamed != cfg->nali)            ESL_FAIL(eslEINVAL, errbuf, "Oops. Wait. I need name annotation on each alignment in a multi MSA file; first MSA didn't have one");

  return eslOK;
}
