/* p7_odonors.c — runtime dispatch for P7_ODONORS management.
 *
 * Contains:
 *   1. Self-patching dispatcher function pointer definitions (extern in impl_avx.h).
 *   2. Unit tests.
 *   3. Test driver.
 *
 * ISA-specific implementations live in:
 *   p7_odonors_sse.c — SSE (128-bit) versions, suffix _sse
 *   p7_odonors_avx.c — AVX-256 versions, suffix _avx
 *
 * Each pointer is initialized to a static dispatcher.  On the first call,
 * the dispatcher detects the ISA, patches the pointer, and calls the
 * implementation.  All subsequent calls skip dispatch entirely.
 */
#include "p7_config.h"

#include "easel.h"
#include "esl_cpu.h"

#include "bath.h"
#include "impl_avx.h"


/*****************************************************************
 * 1. Self-patching dispatcher function pointer definitions.
 *****************************************************************/

static P7_ODONORS *p7_odonors_Create_Dispatcher (int M_hint, int ndonor, int K);
static int         p7_odonors_GrowTo_Dispatcher (P7_ODONORS *od, int M, int ndonor, int K);
static int         p7_odonors_Save_Dispatcher   (P7_ODONORS *od, int M, int k);
static int         p7_odonors_Load_Dispatcher   (P7_ODONORS *od, int M, int k);
static void        p7_odonors_Destroy_Dispatcher(P7_ODONORS *od);

P7_ODONORS *(*p7_odonors_Create) (int M_hint, int ndonor, int K)            = p7_odonors_Create_Dispatcher;
int         (*p7_odonors_GrowTo) (P7_ODONORS *od, int M, int ndonor, int K) = p7_odonors_GrowTo_Dispatcher;
int         (*p7_odonors_Save)   (P7_ODONORS *od, int M, int k)             = p7_odonors_Save_Dispatcher;
int         (*p7_odonors_Load)   (P7_ODONORS *od, int M, int k)             = p7_odonors_Load_Dispatcher;
void        (*p7_odonors_Destroy)(P7_ODONORS *od)                           = p7_odonors_Destroy_Dispatcher;

static P7_ODONORS *
p7_odonors_Create_Dispatcher(int M_hint, int ndonor, int K)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_odonors_Create = p7_odonors_Create_avx; return p7_odonors_Create_avx(M_hint, ndonor, K); }
#endif
#ifdef eslENABLE_SSE
  p7_odonors_Create = p7_odonors_Create_sse;
  return p7_odonors_Create_sse(M_hint, ndonor, K);
#else
  p7_Die("p7_odonors_Create: no SIMD implementation available");
  return NULL;
#endif
}

static int
p7_odonors_GrowTo_Dispatcher(P7_ODONORS *od, int M, int ndonor, int K)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_odonors_GrowTo = p7_odonors_GrowTo_avx; return p7_odonors_GrowTo_avx(od, M, ndonor, K); }
#endif
#ifdef eslENABLE_SSE
  p7_odonors_GrowTo = p7_odonors_GrowTo_sse;
  return p7_odonors_GrowTo_sse(od, M, ndonor, K);
#else
  p7_Die("p7_odonors_GrowTo: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_odonors_Save_Dispatcher(P7_ODONORS *od, int M, int k)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_odonors_Save = p7_odonors_Save_avx; return p7_odonors_Save_avx(od, M, k); }
#endif
#ifdef eslENABLE_SSE
  p7_odonors_Save = p7_odonors_Save_sse;
  return p7_odonors_Save_sse(od, M, k);
#else
  p7_Die("p7_odonors_Save: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static int
p7_odonors_Load_Dispatcher(P7_ODONORS *od, int M, int k)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_odonors_Load = p7_odonors_Load_avx; return p7_odonors_Load_avx(od, M, k); }
#endif
#ifdef eslENABLE_SSE
  p7_odonors_Load = p7_odonors_Load_sse;
  return p7_odonors_Load_sse(od, M, k);
#else
  p7_Die("p7_odonors_Load: no SIMD implementation available");
  return eslENORESULT;
#endif
}

static void
p7_odonors_Destroy_Dispatcher(P7_ODONORS *od)
{
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) { p7_odonors_Destroy = p7_odonors_Destroy_avx; p7_odonors_Destroy_avx(od); return; }
#endif
#ifdef eslENABLE_SSE
  p7_odonors_Destroy = p7_odonors_Destroy_sse;
  p7_odonors_Destroy_sse(od);
#else
  p7_Die("p7_odonors_Destroy: no SIMD implementation available");
#endif
}

/* Function:  p7_odonors_Resolve()
 * Synopsis:  Point this file's dispatched functions at their versions for this CPU.
 *
 * Purpose:   Make the choice the dispatchers above make, for all of
 *            them at once: the AVX-512 version where there is one and
 *            the CPU has AVX-512, else the AVX version if the CPU has
 *            AVX, else the SSE version. Called by p7_impl_Resolve().
 */
void
p7_odonors_Resolve(void)
{
#ifdef eslENABLE_SSE
  {
    p7_odonors_Create  = p7_odonors_Create_sse;
    p7_odonors_GrowTo  = p7_odonors_GrowTo_sse;
    p7_odonors_Save    = p7_odonors_Save_sse;
    p7_odonors_Load    = p7_odonors_Load_sse;
    p7_odonors_Destroy = p7_odonors_Destroy_sse;
  }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx()) {
    p7_odonors_Create  = p7_odonors_Create_avx;
    p7_odonors_GrowTo  = p7_odonors_GrowTo_avx;
    p7_odonors_Save    = p7_odonors_Save_avx;
    p7_odonors_Load    = p7_odonors_Load_avx;
    p7_odonors_Destroy = p7_odonors_Destroy_avx;
  }
#endif
}



/*****************************************************************
 * 2. Unit tests.
 *****************************************************************/
#ifdef p7ODONORS_TESTDRIVE
#include "p7_splice.h"

typedef struct {
  P7_ODONORS *(*Create) (int, int, int);
  int         (*GrowTo) (P7_ODONORS *, int, int, int);
  int         (*Save)   (P7_ODONORS *, int, int);
  int         (*Load)   (P7_ODONORS *, int, int);
  void        (*Destroy)(P7_ODONORS *);
  int           V;     /* floats (or int32s) per vector */
  const char   *name;
} ODONORS_ISA;

static float *
score_row(const P7_ODONORS *od, const ODONORS_ISA *isa, int d)
{
#ifdef eslENABLE_AVX
  if (isa->V == 8) return (float *) od->score_avx[d];
#endif
  return (float *) od->score[d];
}

static int32_t *
pos_row(const P7_ODONORS *od, const ODONORS_ISA *isa, int d)
{
#ifdef eslENABLE_AVX
  if (isa->V == 8) return (int32_t *) od->pos_avx[d];
#endif
  return (int32_t *) od->pos[d];
}

/* Fill the current donor scores and positions with values tagged by
 * <tag>: scores tag*100000 + d*1000 + n, positions -(tag*100000 + d*1000 + n).
 */
static void
write_values(P7_ODONORS *od, const ODONORS_ISA *isa, int n, int tag)
{
  int d, i;
  for (d = 0; d < od->ndonor; d++) { float   *p = score_row(od, isa, d); for (i = 0; i < n; i++) p[i] =  (float) (tag * 100000 + d * 1000 + i); }
  for (d = 0; d < od->ndonor; d++) { int32_t *p = pos_row  (od, isa, d); for (i = 0; i < n; i++) p[i] = -(tag * 100000 + d * 1000 + i); }
}

static void
check_values(const P7_ODONORS *od, const ODONORS_ISA *isa, int n, int tag)
{
  int d, i;
  for (d = 0; d < od->ndonor; d++) { float   *p = score_row(od, isa, d); for (i = 0; i < n; i++) if (p[i] !=  (float) (tag * 100000 + d * 1000 + i)) esl_fatal("%s: donor score %d wrong for checkpoint %d", isa->name, d, tag); }
  for (d = 0; d < od->ndonor; d++) { int32_t *p = pos_row  (od, isa, d); for (i = 0; i < n; i++) if (p[i] != -(tag * 100000 + d * 1000 + i)) esl_fatal("%s: donor row %d wrong for checkpoint %d",   isa->name, d, tag); }
}

/* utest_saveload():
 * Save distinct values into each of <K> checkpoints, overwrite the
 * current values, then load every checkpoint back (last to first)
 * and check its values.
 */
static void
utest_saveload(P7_ODONORS *od, const ODONORS_ISA *isa, int M, int K)
{
  int n = ESL_MAX(2, (M - 1) / isa->V + 1) * isa->V;
  int k;

  for (k = 0; k < K; k++)
    {
      write_values(od, isa, n, k + 1);
      if (isa->Save(od, M, k) != eslOK) esl_fatal("%s: Save(%d) failed", isa->name, k);
    }
  write_values(od, isa, n, 99);
  for (k = K - 1; k >= 0; k--)
    {
      if (isa->Load(od, M, k) != eslOK) esl_fatal("%s: Load(%d) failed", isa->name, k);
      check_values(od, isa, n, k + 1);
    }

  if (isa->Save(od, M, K) != eslEINVAL) esl_fatal("%s: Save past the last checkpoint accepted", isa->name);
}

static void
utest_isa(const ODONORS_ISA *isa)
{
  P7_ODONORS *od = NULL;

  if ((od = isa->Create(13, SIGNAL_MEM_SIZE, 4))        == NULL) esl_fatal("%s: Create failed", isa->name);
  utest_saveload(od, isa, 13, 4);
  utest_saveload(od, isa,  5, 4);   /* smaller M, same allocation */

  if (isa->GrowTo(od, 70, SIGNAL_MEM_SIZE, 9)           != eslOK) esl_fatal("%s: GrowTo failed", isa->name);
  utest_saveload(od, isa, 70, 9);
  isa->Destroy(od);
}

#endif /*p7ODONORS_TESTDRIVE*/


/*****************************************************************
 * 3. Test driver.
 *****************************************************************/
#ifdef p7ODONORS_TESTDRIVE
/*
   make odonors_utest
   ./odonors_utest
 */
#include "esl_getopts.h"

static ESL_OPTIONS options[] = {
  /* name           type      default   env  range toggles reqs incomp  help                                       docgroup*/
  { "-h",        eslARG_NONE,   FALSE,  NULL, NULL,  NULL,  NULL, NULL, "show brief help on version and usage",           0 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for P7_ODONORS, the striped checkpointed spliced Viterbi donor state";

int
main(int argc, char **argv)
{
  ESL_GETOPTS *go = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);

  esl_exception_SetHandler(&esl_nonfatal_handler);   /* the tests check that bad arguments are refused */

#ifdef eslENABLE_SSE
  { ODONORS_ISA sse = { p7_odonors_Create_sse, p7_odonors_GrowTo_sse, p7_odonors_Save_sse, p7_odonors_Load_sse, p7_odonors_Destroy_sse, 4, "SSE" };
    utest_isa(&sse); }
#endif
#ifdef eslENABLE_AVX
  if (esl_cpu_has_avx())
    { ODONORS_ISA avx = { p7_odonors_Create_avx, p7_odonors_GrowTo_avx, p7_odonors_Save_avx, p7_odonors_Load_avx, p7_odonors_Destroy_avx, 8, "AVX" };
      utest_isa(&avx); }
#endif

  esl_getopts_Destroy(go);
  printf("All tests passed.\n");
  return eslOK;
}
#endif /*p7ODONORS_TESTDRIVE*/
