/* bathsearch: search protein profile HMMs against a DNA sequence database.
 *
 * Each query is an HMM, or an alignment or sequence that bathsearch builds an
 * HMM from. The target is translated in all six frames and searched with the
 * default pipeline, the frameshift-aware pipeline (--fs, --fsonly), or the
 * default pipeline followed by splicing (--splice).
 *
 * The batch search itself is in p7_batch.c.
 *
 * Contents:
 *   1. Options, Input and Output
 *   2. Query Open Functions
 *   3. Target Functions
 *   4. Start Search
 */

#include "p7_config.h"

#include <limits.h>
#include <stdio.h>
#include <time.h>
#include <stdlib.h>
#include <string.h>

#include <sys/types.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_sq.h"
#include "esl_sqio.h"
#include "esl_ssi.h"
#include "esl_gencode.h"

#ifdef HMMER_THREADS
#include "esl_threads.h"
#endif /*HMMER_THREADS*/

#include "bath.h"
#include "p7_batch.h"

/* default --block_length: residues in each block read from the target */
#define BATH_BLOCK_LENGTH (1024 * 256)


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
  { "--qbatch",       eslARG_STRING,  "250",     NULL,        NULL,      NULL,   NULL, NULL,           "number of queries searched in each pass over the target, or 'all'",       10 },

  /* Hidden frameshift options - for debugging/testing */
  { "--fsonly",       eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,   NULL, "--splice",     "send all potential hits to the frameshift aware pipeline",                 99 },

  /* Hidden splicing options - for debugging/testing */
  { "--nodeinfo",     eslARG_NONE,    FALSE,     NULL,        NULL,      NULL,"--exontblout", NULL,    "additional info on node types for --exontblout",                           99 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};

static char usage[]  = "[options] <hmm, msa, or seq file> <seqdb>";
static char banner[] = "search protein profile(s) against DNA sequence database";


/*****************************************************************
 * 1. Options, Input and Output
 *****************************************************************/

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
  if (esl_opt_IsUsed(go, "--qbatch")                        && fprintf(ofp, "# queries per pass over the target:              %s\n",      esl_opt_GetString(go, "--qbatch"))           < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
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


/*****************************************************************
 * 2. Query Open Functions
 *****************************************************************/

/* bath_open_hmm_file()
 * Open the query file as an HMM file and read its first HMM into <*hmm>,
 * creating <*abc> if it is NULL. Fails if the file is missing or the first
 * HMM can't be read.
 *
 * Returns the status of the open: eslOK for an HMM file, or the error from
 * p7_hmmfile_OpenE(), with <errbuf> saying why.
 */
static int
bath_open_hmm_file(P7_BATCH_GLOBALS *globals,  P7_HMMFILE **hfp, char *errbuf, ESL_ALPHABET **abc, P7_HMM **hmm   ) {

  int status = p7_hmmfile_OpenE(globals->queryfile, NULL, hfp, errbuf);

  if (status == eslENOTFOUND) {
    p7_Fail("File existence/permissions problem in trying to open query file %s.\n%s\n", globals->queryfile, errbuf);
  } else if (status == eslOK) {
    //Successfully opened HMM file
    status = p7_hmmfile_Read(*hfp, abc, hmm);
    if      (status == eslEFORMAT) p7_Fail("Bad format in HMM file %s:\n%s\n", globals->queryfile, (*hfp)->errbuf);
    else if (status != eslOK)      p7_Fail("Unexpected error %d reading HMMs from %s\n", status, globals->queryfile);
  }
    return status;
}

/* bath_open_msa_file()
 * Open the query file as an alignment file, in format <globals->qfmt> or
 * guessed, and read its first alignment to check it. On success
 * <globals->qfmt> is set to the alignment format, except for a guessed
 * aligned FASTA file with one sequence: <globals->qfmt> stays unknown so the
 * caller tries the file as a sequence file. A guessed aligned FASTA file with
 * more than one sequence fails, asking for --qformat. If the file can't be
 * read as an alignment, it is closed and <*qfp_msa> is NULL. Fails if the
 * file is missing.
 *
 * Returns the status of the open or the read.
 */
static int
bath_open_msa_file(P7_BATCH_GLOBALS *globals,  ESL_MSAFILE **qfp_msa, ESL_ALPHABET **abc) {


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

/* bath_seq_alphabet()
 * Set the alphabet of the open query sequence file <sqfp> and make it
 * digital. Guesses <*abc> if it is NULL; the guess reads ahead without
 * using up input, so it works on stdin. Fails if the alphabet can't be
 * guessed or isn't amino acid.
 */
static void
bath_seq_alphabet(P7_BATCH_GLOBALS *globals, ESL_SQFILE *sqfp, ESL_ALPHABET **abc)
{
  int q_type = eslUNKNOWN;
  int status;

  if (*abc == NULL) {
    status = esl_sqfile_GuessAlphabet(sqfp, &q_type);
    if (status == eslEFORMAT) p7_Fail("Parse failed (sequence file %s):\n%s\n", sqfp->filename, esl_sqfile_GetErrorBuf(sqfp));
    if (q_type == eslUNKNOWN) p7_Fail("Unable to guess alphabet for the %s%s query file %s\n", (globals->qfmt==eslUNKNOWN ? "" : esl_sqio_DecodeFormat(globals->qfmt)), (globals->qfmt==eslSQFILE_UNKNOWN ? "":"-formatted"), globals->queryfile);
    *abc = esl_alphabet_Create(q_type);
  }
  if ((*abc)->type != eslAMINO) p7_Fail("Invalid alphabet type in the %s%squery file %s. Expect Amino Acid\n", (globals->qfmt==eslUNKNOWN ? "" : esl_sqio_DecodeFormat(globals->qfmt)), (globals->qfmt==eslSQFILE_UNKNOWN ? "":"-formatted "), globals->queryfile);

  esl_sqfile_SetDigital(sqfp, *abc);
}

/* bath_open_seq_file()
 * Open the query file as a sequence file, in format <globals->qfmt> or
 * guessed, set its alphabet with bath_seq_alphabet(), and read its first
 * sequence to check it. Fails if the file is missing or the first
 * sequence can't be read.
 *
 * Returns the status of the open.
 */
static int
bath_open_seq_file (P7_BATCH_GLOBALS *globals, ESL_SQFILE **qfp_sq, ESL_ALPHABET **abc) {

  ESL_SQ *qsq = NULL;
  int status = esl_sqfile_Open(globals->queryfile, globals->qfmt, NULL, qfp_sq);

  if (status == eslENOTFOUND) p7_Fail("File existence/permissions problem in trying to open query file %s.\n", globals->queryfile);

  if (status == eslOK) {
    bath_seq_alphabet(globals, *qfp_sq, abc);

    qsq = esl_sq_CreateDigital(*abc);
    status = esl_sqio_Read(*qfp_sq, qsq);
    if (status != eslOK) p7_Fail("reading sequence from file %s (%d): \n%s\n", globals->queryfile, status, esl_sqfile_GetErrorBuf(*qfp_sq));
  }

  if (qsq!=NULL) esl_sq_Destroy(qsq);
  return status;
}


/*****************************************************************
 * 3. Target Functions
 *****************************************************************/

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


/*****************************************************************
 * 4. Start Search
 *****************************************************************/

/* search_main()
 * Open the query and target files and the output files, then search the
 * queries against the target, a batch at a time (p7_batch_Search()). Queries
 * given as alignments or sequences have their HMMs built during the search.
 *
 * Returns only on success. All errors are handled immediately and fatally
 * with p7_Fail().
 */
static int
search_main(P7_BATCH_GLOBALS *globals)
{
  ESL_GETOPTS     *go                       = globals->go;

 /* input files */
  P7_BATCH_QFILE   qf;                                            /* the query file the search reads                 */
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

  /* Stop on an empty stdin here: Easel's alignment readers abort on it.
   * The character read for the check is pushed back for the reader. */
  if (strcmp(globals->queryfile, "-") == 0) {
    int c = getc(stdin);
    if (c == EOF) p7_Fail("Query input from stdin is empty\n");
    ungetc(c, stdin);
  }

  /* (1) If we were told a specific query file type, open it once for the
   * search to read. Nothing is read here, so the file can be stdin. */

  if (esl_sqio_IsAlignment(globals->qfmt) /* msa file */) {
    status = esl_msafile_Open(&globals->abcAA, globals->queryfile, NULL, globals->qfmt, NULL, &qf.afp);
    if (status != eslOK) esl_msafile_OpenFailure(qf.afp, status);
  } else if (globals->qfmt != eslSQFILE_UNKNOWN /* sequence file */) {
    status = esl_sqfile_Open(globals->queryfile, globals->qfmt, NULL, &qf.sfp);
    if      (status == eslENOTFOUND) p7_Fail("File existence/permissions problem in trying to open query file %s.\n", globals->queryfile);
    else if (status == eslEFORMAT)   p7_Fail("Input sequence file %s is empty or misformatted\n", globals->queryfile);
    else if (status != eslOK)        p7_Fail("Unexpected error %d opening input sequence file %s\n", status, globals->queryfile);
    bath_seq_alphabet(globals, qf.sfp, &globals->abcAA);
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

  /* If the format was guessed from alignments or sequences, the workers
   * build their HMMs: open the file again, from the start, for the search
   * to read them. */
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

  /* --qbatch is a positive number of queries, or 'all' for one pass with every query. */
  if (strcmp(esl_opt_GetString(go, "--qbatch"), "all") == 0) globals->qbatch = INT_MAX;
  else {
    char *end;
    long  n = strtol(esl_opt_GetString(go, "--qbatch"), &end, 10);
    if (*end != '\0' || end == esl_opt_GetString(go, "--qbatch") || n < 1 || n >= INT_MAX)
      p7_Fail("Unrecognized argument for --qbatch ('%s'). Give a positive number of queries, or 'all'.", esl_opt_GetString(go, "--qbatch"));
    globals->qbatch = (int) n;
  }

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
    size_t n = strlen(globals->dbfile);

    if (strcmp(globals->dbfile, "-") == 0)
      p7_Fail("--splice requires an SSI index, which cannot be built from stdin. Please write the target to a file and run 'esl-sfetch --index <file name>'.\n");
    if (n > 3 && strcmp(globals->dbfile + n - 3, ".gz") == 0)
      p7_Fail("--splice requires an SSI index, which cannot be built from a compressed file. Please decompress the target and run 'esl-sfetch --index <file name>'.\n");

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
  p7_batch_Search(globals, &qf);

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

int
main(int argc, char **argv)
{
  ESL_GETOPTS     *go       = NULL;
  P7_BATCH_GLOBALS globals;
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
  globals.block_length = BATH_BLOCK_LENGTH;
  globals.qbatch       = 0;
  globals.use_fs       = FALSE;
  globals.splice       = FALSE;
  globals.max_intron   = 0;
  process_commandline(argc, argv, &go, &globals.queryfile, &globals.dbfile);
  globals.go = go;

  status = search_main(&globals);

  esl_getopts_Destroy(go);

  return status;
}
