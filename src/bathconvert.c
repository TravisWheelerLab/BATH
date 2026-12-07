/* bathconvert: converting HMMER or old BATH formatted profile HMM files to current BATH format. */
#include "p7_config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_stopwatch.h"

#include "bath.h"

static ESL_OPTIONS options[] = {
  /* name           type      default  env  range     toggles      reqs   incomp  help   docgroup*/
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL,      NULL,       NULL,  NULL,  "show brief help on version and usage",                             1 },
  { "--ct",      eslARG_INT,      "1", NULL, NULL,      NULL,       NULL,  NULL,  "use alt genetic code of NCBI transl table <n> ",        1 },
  { "--fs",      eslARG_NONE,   FALSE, NULL, NULL,      NULL,       NULL,  NULL,  "calculate frameshift stats, for bathsearch --fs",       1 },
  { "--addstats",eslARG_NONE,   FALSE, NULL, NULL,      NULL,       NULL,  NULL,  "calculate E-value stats, for HMMs built with --nostats",1 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options] <hmmfile_out> <hmmfile_in>";
static char banner[] = "convert HMMER or older BATH formatted HMM to current BATH format";

static int
output_header(char *hmmfile_in, char *hmmfile_out)
{

  if (fprintf(stdout, "# input HMM file:                   %s\n", hmmfile_in) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  if (fprintf(stdout, "# output HMM file:                  %s\n", hmmfile_out) < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");

  if (fprintf(stdout, "# - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -\n\n") < 0) ESL_EXCEPTION_SYS(eslEWRITE, "write failed");
  return eslOK;
}

static int
output_result(int hmmidx, P7_HMM *hmm, double entropy)
{

  if (hmm == NULL)
  {
      if (fprintf(stdout, "# %-6s %-20s %5s %5s %9s %8s %6s %s\n", "idx", "name",                 "nseq",  "mlen",  "codon_tbl", "eff_nseq",  "re/pos",  "description")     < 0) ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
      if (fprintf(stdout, "# %-6s %-20s %5s %5s %9s %8s %6s %s\n", "------", "--------------------", "-----", "-----", "---------", "--------",  "------",  "-----------") < 0) ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");

    return eslOK;
  }
  else {
    if (fprintf(stdout, "  %-6d %-20s %5d %5d %9d %8.2f %6.3f %s\n",
          hmmidx,
          (hmm->name != NULL) ? hmm->name : "",
          hmm->nseq,
          hmm->M,
          hmm->ct,
          hmm->eff_nseq,
          entropy,
          (hmm->desc != NULL) ? hmm->desc : "") < 0)
      ESL_EXCEPTION_SYS(eslEWRITE, "output_result: write failed");
  }

  return eslOK;
}

int
main(int argc, char **argv)
{
  ESL_GETOPTS   *go      = esl_getopts_Create(options);
  ESL_ALPHABET  *abc     = NULL;
  ESL_STOPWATCH   *w  = esl_stopwatch_Create();
  char          *hmmfile_out = NULL;
  char          *hmmfile_in  = NULL;
  P7_HMMFILE    *hfp     = NULL;
  P7_HMM        *hmm     = NULL;
  FILE          *ofp     = NULL;
  int            fmtcode = p7_BATH_3f;  /* BATH format */
  int            status;
  int            hmmidx;
  char           errbuf[eslERRBUFSIZE];
  int            ct;
  int            has_stats;
  int            has_fs;
  int            need_stats;
  int            need_fs;
  P7_BG          *bg     = NULL;
  ESL_RANDOMNESS *r      = NULL;
  P7_CDN_PROFILE  *gm_cdn5 = NULL;
  P7_CDN_PROFILE  *gm_cdn3 = NULL;
  P7_CDN_OPROFILE *om_cdn5 = NULL;
  P7_CDN_OPROFILE *om_cdn3 = NULL;
  ESL_GENCODE    *gcode  = NULL;
  ESL_ALPHABET   *abcDNA = NULL;
  P7_CODONTABLE  *codon_tbl = NULL;
  double          tau_fs;
  double          entropy;

  if (esl_opt_ProcessCmdline(go, argc, argv) != eslOK || esl_opt_VerifyConfig(go) != eslOK)
  {
     printf("Failed to parse command line: %s\n", go->errbuf);
     esl_usage(stdout, argv[0], usage);
     printf("\nTo see more help on available options, do %s -h\n\n", argv[0]);
     exit(1);
  }

  if (esl_opt_GetBoolean(go, "-h") == TRUE)
  {
     esl_usage(stdout, argv[0], usage);

     if (puts("\nBasic options:") < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
     esl_opt_DisplayHelp(stdout, go, 1, 2, 80);

     if (puts("\nAvailable NCBI genetic code tables (for --ct <id>):")        < 0) ESL_XEXCEPTION_SYS(eslEWRITE, "write failed");
     esl_gencode_DumpAltCodeTable(stdout);

     exit(0);
  }

  if (esl_opt_ArgNumber(go) != 2)
  {
     puts("Incorrect number of command line arguments.");
     esl_usage(stdout, argv[0], usage);
     printf("\nTo see more help on available options, do %s -h\n\n", argv[0]);
     exit(1);
  }

  hmmfile_out = esl_opt_GetArg(go, 1);
  hmmfile_in  = esl_opt_GetArg(go, 2);

  impl_Init();

  /* Start timing. */
  esl_stopwatch_Start(w);

  status = p7_hmmfile_OpenE(hmmfile_in, NULL, &hfp, errbuf);
  if      (status == eslENOTFOUND) p7_Fail("File existence/permissions problem in trying to open HMM file %s.\n%s\n", hmmfile_in, errbuf);
  else if (status == eslEFORMAT)   p7_Fail("File format problem in trying to open HMM file %s.\n%s\n",                hmmfile_in, errbuf);
  else if (status != eslOK)        p7_Fail("Unexpected error %d in opening HMM file %s.\n%s\n",                       status, hmmfile_in, errbuf);

  ofp = fopen(hmmfile_out, "w");
  if (ofp == NULL) p7_Fail("Failed to open HMM file %s for writing", hmmfile_out);

  hmmidx =  0;
  entropy = 0.0;

  p7_banner(stdout, argv[0], banner);
  output_header(hmmfile_in, hmmfile_out);
  output_result(hmmidx, hmm, entropy);

  while ((status = p7_hmmfile_Read(hfp, &abc, &hmm)) == eslOK)
    {
      if(hmm->abc->type != eslAMINO) p7_Fail("Invalid alphabet type in the pHMM input file %s. Expect Amino Acid\n", hmmfile_in);

      if(bg == NULL) bg = p7_bg_Create(hmm->abc);
      if(r == NULL)  r = esl_randomness_CreateFast(42);

      ct = esl_opt_GetInteger(go, "--ct");  /* user value, or default=1 */
      if (!esl_opt_IsUsed(go, "--ct") && hmm->ct > 0) ct = hmm->ct;

      has_stats = (hmm->flags & p7H_STATS) ? TRUE : FALSE;

      /* frameshift stats, once present, must always match the current codon table, so a
       * --ct change recomputes them regardless of --fs; --fs on its own only adds them
       * if missing, and does nothing if they're already valid for the current table */
      has_fs  = (hmm->evparam[p7_FTAUFS3] != p7_EVPARAM_UNSET && hmm->evparam[p7_FTAUFS5] != p7_EVPARAM_UNSET);
      need_fs = (has_fs && esl_opt_IsUsed(go, "--ct") && ct != hmm->ct) ||
                (esl_opt_IsUsed(go, "--fs") && (!has_fs || (esl_opt_IsUsed(go, "--ct") && ct != hmm->ct)));

      /* --fs can't compute frameshift tau without the base Forward lambda, so on a
       * --nostats model it also triggers base calibration; --addstats does the same
       * on its own, without requiring --fs */
      need_stats = !has_stats && (esl_opt_IsUsed(go, "--addstats") || esl_opt_IsUsed(go, "--fs"));

      if(need_stats) {
        hmm->ct = ct;

        if(need_fs) {
          P7_BUILDER bcfg;
          memset(&bcfg, 0, sizeof(bcfg));
          bcfg.fs  = TRUE;
          bcfg.EmL = 200; bcfg.EmN = 200;
          bcfg.EvL = 200; bcfg.EvN = 200;
          bcfg.EfL = 100; bcfg.EfN = 200;
          bcfg.Eft = 0.04;
          p7_Calibrate(hmm, &bcfg, &r, &bg, NULL, NULL, NULL, NULL);
          hmm->fsprob = p7P_FSPROB;
          hmm->fs = TRUE;
        }
        else {
          p7_Calibrate(hmm, NULL, &r, &bg, NULL, NULL, NULL, NULL);
        }
      }
      else if(need_fs) {

        hmm->fsprob = p7P_FSPROB;
        hmm->ct = ct;

        if(abcDNA    == NULL) abcDNA    = esl_alphabet_Create(eslDNA);
        if(gcode     == NULL) gcode     = esl_gencode_Create(abcDNA, hmm->abc);
        esl_gencode_Set(gcode, hmm->ct);

        if(codon_tbl == NULL) codon_tbl = p7_codontable_Create(gcode);

        om_cdn3 = p7_cdn_oprofile_Create(hmm->M, hmm->abc, p7P_3CODONS);
        gm_cdn3 = p7_cdn_profile_Create(hmm->M, hmm->abc, p7P_3CODONS);
        p7_ProfileConfig_cdn(hmm, bg, gcode, gm_cdn3, NULL, 100, p7_LOCAL);
        p7_cdn_oprofile_Convert(gm_cdn3, om_cdn3);

        om_cdn5 = p7_cdn_oprofile_Create(hmm->M, hmm->abc, p7P_5CODONS);
        gm_cdn5 = p7_cdn_profile_Create(hmm->M, hmm->abc, p7P_5CODONS);
        p7_ProfileConfig_cdn(hmm, bg, gcode, gm_cdn5, NULL, 100, p7_LOCAL);
        p7_cdn_oprofile_Convert(gm_cdn5, om_cdn5);

        p7_fs_Tau_3codons(r, om_cdn3, codon_tbl, bg, 100, 200, hmm->evparam[p7_FLAMBDA], 0.04, &tau_fs);
        hmm->evparam[p7_FTAUFS3] = tau_fs;

        p7_fs_Tau_5codons(r, om_cdn5, codon_tbl, bg, 100, 200, hmm->evparam[p7_FLAMBDA], 0.04, &tau_fs);
        hmm->evparam[p7_FTAUFS5] = tau_fs;

        hmm->fs = TRUE;
      }

      hmm->ct = ct;

      if(hmm->max_length == -1)
          {
                p7_Builder_MaxLength(hmm, p7_DEFAULT_WINDOW_BETA);
          }

      hmmidx++;
      entropy = p7_MeanMatchRelativeEntropy(hmm, bg);
      output_result(hmmidx, hmm, entropy);

      p7_hmmfile_WriteASCII (ofp, fmtcode, hmm);

      p7_hmm_Destroy(hmm);
      p7_cdn_profile_Destroy(gm_cdn5);
      p7_cdn_profile_Destroy(gm_cdn3);
      p7_cdn_oprofile_Destroy(om_cdn5);
      p7_cdn_oprofile_Destroy(om_cdn3);
    }
  if      (status == eslEFORMAT)   p7_Fail("bad file format in HMM file %s",             hmmfile_in);
  else if (status == eslEINCOMPAT) p7_Fail("HMM file %s contains different alphabets",   hmmfile_in);
  else if (status != eslEOF)       p7_Fail("Unexpected error in reading HMMs from %s",   hmmfile_in);

  esl_stopwatch_Stop(w);
  esl_stopwatch_Display(stdout, w, "# CPU time: ");

  esl_stopwatch_Destroy(w);
  if(bg != NULL)    p7_bg_Destroy(bg);
  if(r != NULL)     esl_randomness_Destroy(r);
  if(ofp) fclose(ofp);
  if(hfp) p7_hmmfile_Close(hfp);
  if(abc) esl_alphabet_Destroy(abc);
  if(abcDNA) esl_alphabet_Destroy(abcDNA);
  if(gcode) esl_gencode_Destroy(gcode);
  if(codon_tbl) p7_codontable_Destroy(codon_tbl);
  if(go) esl_getopts_Destroy(go);
  return 0;

 ERROR:
  esl_stopwatch_Destroy(w);
  if(bg != NULL)    p7_bg_Destroy(bg);
  if(gm_cdn5 != NULL) p7_cdn_profile_Destroy(gm_cdn5);
  if(gm_cdn3 != NULL) p7_cdn_profile_Destroy(gm_cdn3);
  if(om_cdn5 != NULL) p7_cdn_oprofile_Destroy(om_cdn5);
  if(om_cdn3 != NULL) p7_cdn_oprofile_Destroy(om_cdn3);
  if(r != NULL)     esl_randomness_Destroy(r);
  if(ofp) fclose(ofp);
  if(hfp) p7_hmmfile_Close(hfp);
  if(abc) esl_alphabet_Destroy(abc);
  if(abcDNA) esl_alphabet_Destroy(abcDNA);
  if(gcode) esl_gencode_Destroy(gcode);
  if(codon_tbl) p7_codontable_Destroy(codon_tbl);
  if(go) esl_getopts_Destroy(go);
  exit(status);
}


