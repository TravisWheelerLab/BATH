/* Runtime dispatch: choosing each dispatched function's version for this CPU.
 *
 * Each dispatched function is a global function pointer that starts out
 * at a dispatcher, which on the first call picks the version for this
 * CPU and points the global at it. p7_impl_Resolve() makes all of those
 * choices at once, so that threads started afterwards only read the
 * pointers. impl_Init() calls it.
 */

#include "p7_config.h"

#ifdef HMMER_THREADS
#include <pthread.h>
#endif

#include "easel.h"

#include "bath.h"
#include "impl_avx.h"

static void
resolve_all(void)
{
  p7_decoding_Resolve();
  p7_decoding_fs_Resolve();
  p7_fwdback_Resolve();
  p7_fwdback_fs_Resolve();
  p7_msvfilter_Resolve();
  p7_null2_Resolve();
  p7_null2_fs_Resolve();
  p7_optacc_Resolve();
  p7_optacc_fs_Resolve();
  p7_cdn_oprofile_Resolve();
  p7_odonors_Resolve();
  p7_chkomx_Resolve();
  p7_oivx_Resolve();
  p7_omx_Resolve();
  p7_oprofile_Resolve();
  p7_otprofile_Resolve();
  p7_ssvfilter_Resolve();
  p7_stotrace_Resolve();
  p7_stotrace_fs_Resolve();
  p7_viterbi_Resolve();
  p7_viterbi_fs_Resolve();
  p7_viterbi_sp_Resolve();
  p7_viterbi_sp_chk_Resolve();
  p7_viterbi_tp_chk_Resolve();
  p7_vitfilter_Resolve();
}

/* Function:  p7_impl_Resolve()
 * Synopsis:  Point every dispatched function at its version for this CPU.
 *
 * Purpose:   Make every dispatcher's choice once (see the p7_*_Resolve()
 *            functions). Safe to call from any number of threads: the
 *            first call makes the choices, and later calls return once
 *            they are made.
 */
void
p7_impl_Resolve(void)
{
#ifdef HMMER_THREADS
  static pthread_once_t once = PTHREAD_ONCE_INIT;
  pthread_once(&once, resolve_all);
#else
  static int done = FALSE;
  if (!done) { resolve_all(); done = TRUE; }
#endif
}
