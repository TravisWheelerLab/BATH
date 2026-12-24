/* SSE optimized implementation of various MSV, Viterbi, and Forward
 * routines: structures, declarations, and macros.
 *
 * SRE, Sun Nov 25 11:23:02 2007
 */
#ifndef P7_IMPL_SSE_INCLUDED
#define P7_IMPL_SSE_INCLUDED

#include "p7_config.h"

#include "esl_alphabet.h"
#include "esl_random.h"

#include <xmmintrin.h>    /* SSE  */
#include <emmintrin.h>    /* SSE2 */
#ifdef __SSE3__
#include <pmmintrin.h>   /* DENORMAL_MODE */
#endif
#include "bath.h"

/* In calculating Q, the number of vectors we need in a row, we have
 * to make sure there's at least 2, or a striped implementation fails.
 */
#define p7O_NQB(M)   ( ESL_MAX(2, ((((M)-1) / 16) + 1)))   /* 16 uchars  */
#define p7O_NQW(M)   ( ESL_MAX(2, ((((M)-1) / 8)  + 1)))   /*  8 words   */
#define p7O_NQF(M)   ( ESL_MAX(2, ((((M)-1) / 4)  + 1)))   /*  4 floats  */

#define p7O_EXTRA_SB 17    /* see ssvfilter.c for explanation */


/*****************************************************************
 * 1. P7_OPROFILE: an optimized score profile
 *****************************************************************/
/* The OPROFILE is striped [Farrar07] and interleaved, as is the DP matrix.
 * For example, the layout of a profile for an M=14 model (xref J2/46):
 *
 * rsc[x] : striped blocks of M emissions, starting with q=0
 *                1     11     1      1
 *             1593   2604   371x   482x
 *
 * tsc:  grouped in order of accession in DP for 7 transition scores;
 *       starting at q=0 for all but the three transitions to M, which
 *       are rotated by -1 and rightshifted. DD's follow separately,
 *       starting at q=0.
 *
 *        {     1      1     1     1     1     1     1 }
 *        {  1593   x482  x482  x482  1593  1593  1593 }
 *        { [tBMk] [tMM] [tIM] [tDM] [tMD] [tMI] [tII] }
 *
 *        {    11      1     1     1    11    11    11 }
 *        {  2604   1593  1593  1593  2604  2604  2604 }
 *        { [tBMk] [tMM] [tIM] [tDM] [tMD] [tMI] [tII] }
 *
 *        {    1      11    11    11    1     1     1  }
 *        {  371x   2604  2604  2604  371x  371x  371x }
 *        { [tBMk] [tMM] [tIM] [tDM] [tMD] [tMI] [tII] }
 *
 *        {    1      1     1     1     1     1     1  }
 *        {  482x   371x  371x  371x  482x  482x  482x }
 *        { [tBMk] [tMM] [tIM] [tDM] [tMD] [tMI] [tII] }
 *
 *        {     1    11    1     1  }
 *        {  1593  2604  371x  482x }
 *        { [TDD] [TDD] [TDD] [TDD] }
 *
 */

#define p7O_NXSTATES  4    /* special states stored: ENJC                       */
#define p7O_NXTRANS   2         /* special states all have 2 transitions: move, loop */
#define p7O_NTRANS    8    /* 7 core transitions + BMk entry                    */
enum p7o_xstates_e      { p7O_E    = 0, p7O_N    = 1,  p7O_J  = 2,  p7O_C  = 3 };
enum p7o_xtransitions_e { p7O_MOVE = 0, p7O_LOOP = 1 };
enum p7o_tsc_e          { p7O_BM   = 0, p7O_MM   = 1,  p7O_IM = 2,  p7O_DM = 3, p7O_MD   = 4, p7O_MI   = 5,  p7O_II = 6,  p7O_DD = 7 };

typedef struct p7_oprofile_s {
  /* MSVFilter uses scaled, biased uchars: 16x unsigned byte vectors                 */
  __m128i **rbv;         /* match scores [x][q]: rm, rm[0] are allocated      */
  __m128i **sbv;         /* match scores for ssvfilter                        */
  uint8_t   tbm_b;    /* constant B->Mk cost:    scaled log 2/M(M+1)       */
  uint8_t   tec_b;    /* constant E->C  cost:    scaled log 0.5            */
  uint8_t   tjb_b;    /* constant NCJ move cost: scaled log 3/(L+3)        */
  float     scale_b;    /* typically 3 / log2: scores scale to 1/3 bits      */
  uint8_t   base_b;            /* typically +190: offset of uchar scores            */
  uint8_t   bias_b;    /* positive bias to emission scores, make them >=0   */

  /* ViterbiFilter uses scaled swords: 8x signed 16-bit integer vectors              */
  __m128i **rwv;    /* [x][q]: rw, rw[0] are allocated  [Kp][Q8]         */
  __m128i  *twv;    /* transition score blocks          [8*Q8]           */
  int16_t   xw[p7O_NXSTATES][p7O_NXTRANS]; /* NECJ state transition costs            */
  float     scale_w;            /* score units: typically 500 / log(2), 1/500 bits   */
  int16_t   base_w;             /* offset of sword scores: typically +12000          */
  int16_t   ddbound_w;    /* threshold precalculated for lazy DD evaluation    */
  float     ncj_roundoff;  /* missing precision on NN,CC,JJ after rounding      */

  /* Forward, Backward use IEEE754 single-precision floats: 4x vectors               */
  __m128 **rfv;         /* [x][q]:  rf, rf[0] are allocated [Kp][Q4]         */
  __m128  *tfv;          /* transition probability blocks    [8*Q4]           */
  float    xf[p7O_NXSTATES][p7O_NXTRANS]; /* NECJ transition costs                   */

  /* Our actual vector mallocs, before we align the memory                           */
  __m128i  *rbv_mem;
  __m128i  *sbv_mem;
  __m128i  *rwv_mem;
  __m128i  *twv_mem;
  __m128   *tfv_mem;
  __m128   *rfv_mem;

  /* Disk offset information for hmmpfam's fast model retrieval                      */
  off_t  offs[p7_NOFFSETS];     /* p7_{MFP}OFFSET, or -1                             */

  /* Disk offset bookkeeping for h3f:                                                */
  off_t  roff;                  /* record offset (start of record); -1 if none       */
  off_t  eoff;                  /* offset to last byte of record; -1 if unknown      */

  /* Information, annotation copied from parent profile:                             */
  char  *name;      /* unique name of model                              */
  char  *acc;      /* unique accession of model, or NULL                */
  char  *desc;                  /* brief (1-line) description of model, or NULL      */
  char  *rf;                    /* reference line           1..M; *ref=0: unused     */
  char  *mm;                    /* modelmask line           1..M; *mm=0: unused      */
  char  *cs;                    /* consensus structure line 1..M, *cs=0: unused      */
  char  *consensus;    /* consensus residues for ali display, 1..M          */
  float  evparam[p7_NEVPARAM];   /* parameters for determining E-values, or UNSET     */
  float  cutoff[p7_NCUTOFFS];   /* per-seq/per-dom bit cutoffs, or UNSET             */
  float  compo[p7_MAXABET];  /* per-model HMM filter composition, or UNSET        */
  const ESL_ALPHABET *abc;  /* copy of ptr to alphabet information               */

  /* Information about current configuration, size, allocation                       */
  int    L;      /* current configured target seq length              */
  int    M;      /* model length                                      */
  int    max_length;    /* upper bound on emitted sequence length            */
  int    allocM;    /* maximum model length currently allocated for      */
  int    allocQ4;    /* p7_NQF(allocM): alloc size for tf, rf             */
  int    allocQ8;    /* p7_NQW(allocM): alloc size for tw, rw             */
  int    allocQ16;    /* p7_NQB(allocM): alloc size for rb                 */
  int    mode;      /* currently must be p7_LOCAL                        */
  float  nj;      /* expected # of J's: 0 or 1, uni vs. multihit       */

  int    clone;                 /* this optimized profile structure is just a copy   */
                                /* of another profile structure.  all pointers of     */
                                /* this structure should not be freed.               */
} P7_OPROFILE;

typedef struct {
  int            count;       /* number of <P7_OPROFILE> objects in the block */
  int            listSize;    /* maximum number of elements in the list       */
  P7_OPROFILE  **list;        /* array of <P7_OPROFILE> objects               */
} P7_OM_BLOCK;

/* retrieve match odds ratio [k][x]
 * this gets used in p7_alidisplay.c, when we're deciding if a residue is conserved or not */
static inline float
p7_oprofile_FGetEmission(const P7_OPROFILE *om, int k, int x)
{
  union { __m128 v; float p[4]; } u;
  int   Q = p7O_NQF(om->M);
  int   q = ((k-1) % Q);
  int   r = (k-1)/Q;
  u.v = om->rfv[x][q];
  return u.p[r];
}

/*****************************************************************
 * 2. P7_CDN_OPROFILE: an optimized frameshift score profile
 *****************************************************************/

/* The P7_CDN_OPROFILE stores codon emission and transition scores in
 * SIMD-friendly striped format for use in SIMD-accelerated versions
 * of the frameshift-aware Forward/Backward algorithms.
 *
 * Unlike P7_OPROFILE, only IEEE754 single-precision float (4x) vectors
 * are stored. The frameshift algorithm has no MSV or Viterbi filter stage,
 * so no byte (uint8) or word (int16) variants are needed.
 *
 * Emission scores are striped [Farrar07] analogously to P7_OPROFILE:
 *   rfv[c][q] : for codon/quasicodon index c (0..p7P_MAXCODONS#+Kp-1)
 *               and stripe q (0..allocQ4-1), each __m128 float vector
 *               holds match emission scores for four model positions:
 *               k = q+1, q+1+Q4, q+1+2*Q4, q+1+3*Q4  (where Q4 = p7O_NQF(M))
 *
 *   For example, the emission layout for an M=14 model (Q4=4, SSE float):
 *
 *   rfv[c] : striped blocks of M match emissions, starting with q=0
 *                 1     11     1      1
 *              1593   2604   371x   482x
 *
 * Transition scores are striped identically to P7_OPROFILE:
 *   tfv[p7O_NTRANS * allocQ4] : transition scores in stripe-major order.
 *   Starting at q=0 for all but the four transitions into M (BM, MM, IM, DM),
 *   which are rotated by -1 and rightshifted. DD transitions follow separately.
 *
 * Special state (ENJC) transition costs are stored as scalars in xf[][],
 * identical to P7_OPROFILE.
 *
 * Codon index c ranges over:
 *   0 .. p7P_MAXCODONS#-1   : codon and quasicodon emission scores
 *   p7P_MAXCODONS# .. p7P_MAXCODONS#+Kp-1 : amino acid emission scores
 *                             (used for trace scoring and display)
 */
typedef struct p7_cdn_oprofile_s {
  /* Forward/Backward: IEEE754 single-precision floats, 4x __m128 vectors         */
  __m128  **rfv;          /* match emission scores [c][q]                         */
                          /* c = 0..p7P_MAXCODONS#+Kp-1 (codon/aa index)          */
                          /* q = 0..allocQ4-1 (stripe index)                      */
  __m128   *tfv;          /* transition score blocks [p7O_NTRANS * allocQ4]       */
  float     xf[p7O_NXSTATES][p7O_NXTRANS]; /* ENJC special state transition costs */

  /* Frameshift-specific parameters                                               */
  int       codon_lengths; /* number of codon lengths                             */
  float     fsprob;        /* frameshift penalty (log-odds score)                 */

  /* Raw malloc'd memory before 16-byte alignment                                 */
  __m128   *rfv_mem;
  __m128   *tfv_mem;

  /* Disk offset information for fast model retrieval                             */
  off_t  offs[p7_NOFFSETS]; /* p7_{MFP}OFFSET, or -1                              */
  off_t  roff;              /* record offset (start of record); -1 if none        */
  off_t  eoff;              /* offset to last byte of record; -1 if unknown       */

  /* Annotation copied from parent profile (P7_CDN_PROFILE / P7_HMM)               */
  char  *name;              /* unique name of model                               */
  char  *acc;               /* unique accession of model, or NULL                 */
  char  *desc;              /* brief (1-line) description of model, or NULL       */
  char  *rf;                /* reference line           1..M; *rf=0: unused       */
  char  *mm;                /* modelmask line           1..M; *mm=0: unused       */
  char  *cs;                /* consensus structure line 1..M; *cs=0: unused       */
  char  *consensus;         /* consensus residues for alignment display, 1..M     */
  float  evparam[p7_NEVPARAM]; /* parameters for determining E-values, or UNSET   */
  float  cutoff[p7_NCUTOFFS];  /* per-seq/per-dom bit score cutoffs, or UNSET     */
  float  compo[p7_MAXABET];    /* per-model HMM filter composition, or UNSET      */
  const ESL_ALPHABET *abc;     /* copy of pointer to alphabet information         */

  /* Current configuration, size, and allocation                                  */
  int    L;                 /* current configured target nucleotide seq length    */
  int    M;                 /* model length (number of match states)              */
  int    max_length;        /* upper bound on emitted nucleotide sequence length  */
  int    allocM;            /* maximum model length currently allocated for       */
  int    allocQ4;           /* p7O_NQF(allocM): number of float SIMD stripes      */
  int    mode;              /* alignment mode; currently must be p7_LOCAL         */
  float  nj;                /* expected # of J-state uses: 0 (unihit) or 1 (multihit) */
  int    clone;             /* if nonzero, pointers are borrowed; must not be freed   */

} P7_CDN_OPROFILE;

/* Retrieve the float match emission score for model position k, codon index c.
 * Used in display/debugging; performance-critical code uses the striped vectors directly.
 */
static inline float
p7_cdn_oprofile_FGetEmission(const P7_CDN_OPROFILE *om_cdn, int k, int c)
{
  union { __m128 v; float p[4]; } u;
  int Q = p7O_NQF(om_cdn->M);
  int q = (k-1) % Q;   /* stripe index */
  int r = (k-1) / Q;   /* lane within the vector */
  u.v = om_cdn->rfv[c][q];
  return u.p[r];
}

/* OSSX macros: analogues of SSX0/SSX1/SSX2 from p7_splice.h, indexing by
 * stripe q instead of model node k.  Slot offsets match SPLICE_OFFSET_1 = 3,
 * SPLICE_OFFSET_2 = 18, p7S_SPLICE_SIGNALS = 3 from p7_splice.h.
 */
#define OSSX0(q, signal)          (don_ovx[(signal)][q])
#define OSSX1(q, signal, nuc1)    (don_ovx[3  + (nuc1) * 3 + (signal)][q])
#define OSSX2(q, signal, nuc3)    (don_ovx[18 + (nuc3) * 3 + (signal)][q])


/*****************************************************************
 * 3. P7_OIVX: striped intermediate values for frameshift and spliced DP
 *****************************************************************/

/* P7_OIVX is the SSE analog of P7_IVX (p7_ivx.c).  It stores __m128
 * vectors in [value][stripe] layout, where stripe q covers model
 * positions k such that (k-1) % Q == q and lane r = (k-1) / Q.
 * This matches the striped layout used throughout impl_sse and lets
 * the inner k loop be fully vectorized. What the values are is up to
 * the code using it.
 *
 * ivx[c][q] is the __m128 vector for value c and stripe q.
 */
typedef struct p7_oivx_s {
  int      allocM;    /* max model length for which ivx is allocated  */
  int      allocC;    /* float values per model position              */
  int      allocQ4;   /* p7O_NQF(allocM): allocated stripe count      */
  __m128 **ivx;       /* [allocC][allocQ4] striped intermediate values */
  __m128  *ivx_mem;   /* flat backing memory (+15 bytes for alignment) */
} P7_OIVX;

/* OIVXo(c,q): value c, stripe q.
 * Requires a local pointer  __m128 **ivx = ov->ivx;  in the caller. */
#define OIVXo(c, q)  (ivx[(c)][(q)])


/* P7_ODONORS: the checkpointed spliced Viterbi's donor state, striped.
 *
 * The SIMD version of P7_DONORS (see bath.h): for each model position,
 * <ndonor> (SIGNAL_MEM_SIZE) donor scores and the row each came from,
 * and a copy of both at each of <allocK> checkpoints. Donor score d of
 * all model positions is one striped row of vectors, score[d][q], and
 * its rows are pos[d][q], so int32 lane j of pos lines up with float
 * lane j of score.
 */
typedef struct p7_odonors_s {
  int        allocM;      /* largest model length the vectors fit                         */
  int        ndonor;      /* donor scores per model position                              */
  int        allocK;      /* checkpoints the saved copies fit                             */
  int        allocQ4;     /* p7O_NQF(allocM)                                              */
  __m128   **score;       /* [ndonor][allocQ4] current donor scores                       */
  __m128i  **pos;         /* [ndonor][allocQ4] row each current donor score came from     */
  void      *cur_mem;     /* backing memory for score and pos (+15 bytes for alignment)   */
  void      *ck_mem;      /* [allocK][2*ndonor][allocQ4]: each checkpoint's scores, then their rows */
} P7_ODONORS;


/*****************************************************************
 * 3b. P7_OTPROFILE: a transposed profile for the SIMD transposed Viterbi
 *
 * The SIMD version of a profile for the transposed Viterbi, which fills
 * one row per model position k with the target residues striped
 * across vectors. Row k's transitions are scalars, the same for every
 * residue. Row k's emissions are two tables of p7OT_NX scores, the
 * match scores of residue codes 0..p7OT_NX-1 and then the insert
 * scores. SSE has no instruction that looks up a different table
 * entry in each lane, so the DP reads the tables as floats to fill
 * each row's emission vectors before the DP of the row. Entries Kp
 * and above are -infinity; residue code p7OT_PADX, which no alphabet
 * uses, marks the lanes past the end of the target.
 *
 * The special states are N, E, C and H (hop), H in the J row, with
 * costs per model position.
 *****************************************************************/
#define p7OT_NX       32
#define p7OT_PADX     (p7OT_NX - 1)
#define p7OT_NV_SSE   (p7OT_NX / 4)   /* SSE vectors per table */

typedef struct p7_otprofile_s {
  float   *tsc;                            /* transitions [0.1..M-1][0..p7P_NTRANS-1], hand-indexed       */
  float    xsc[p7P_NXSTATES][p7P_NXTRANS]; /* special transitions [N,E,C,H][LOOP,MOVE], per position      */
  __m128  *rfv;                            /* emissions [0.1..M][p7P_NR][0..p7OT_NV_SSE-1]: row k holds the
                                            * match, then the insert table; 16-byte aligned in rfv_mem     */
  void    *rfv_mem;                        /* allocated memory for rfv                                     */

  float    nj;                             /* expected # of hops: 1 with hops, 0 without                   */
  int      islocal;                        /* TRUE if segments may begin and end at any match state        */
  int      allocM;                         /* max # of model positions allocated                           */
  int      M;                              /* number of model positions                                    */
  int      Kp;                             /* alphabet size including degenerate codes                     */

  const ESL_ALPHABET *abc;                 /* copy of pointer to the alphabet                              */
} P7_OTPROFILE;

/* Transition <s> out of model position <k>; and the match and insert
 * scores of residue <x> at <k>, read as floats.
 */
#define p7OT_TSC(otp, k, s)      ((otp)->tsc[(k) * p7P_NTRANS + (s)])
#define p7OT_MSC_SSE(otp, k, x)  (((const float *) ((otp)->rfv     + ((k) * p7P_NR + p7P_MSC) * p7OT_NV_SSE))[x])
#define p7OT_ISC_SSE(otp, k, x)  (((const float *) ((otp)->rfv     + ((k) * p7P_NR + p7P_ISC) * p7OT_NV_SSE))[x])


/*****************************************************************
 * 4. P7_OMX: a one-row dynamic programming matrix
 *****************************************************************/

enum p7x_scells_e { p7X_M = 0, p7X_D = 1, p7X_I = 2 };
#define p7X_NSCELLS 3

/* Frameshift full-matrix cell layout: D, I, M_C0..M_C5 (8 cells per stripe position).
 * Mirrors p7G_NSCELLS_FS / p7g_codons_e in the generic (scalar) matrix.
 * p7X_FS_M is the base offset for match cells; codon c adds to it (c=0..5).
 */
enum p7x_fscells_e { p7X_FS_D = 0, p7X_FS_I = 1, p7X_FS_M = 2 };
enum p7x_fscodons_e {
  p7X_FS_C0 = 0,   /* total match (sum over all codon lengths)  */
  p7X_FS_C1 = 1,   /* 1-nt codon match                          */
  p7X_FS_C2 = 2,   /* 2-nt codon match                          */
  p7X_FS_C3 = 3,   /* 3-nt codon match                          */
  p7X_FS_C4 = 4,   /* 4-nt codon match                          */
  p7X_FS_C5 = 5,   /* 5-nt codon match                          */
};
#define p7X_NSCELLS_FS 8   /* D + I + M_C0..M_C5 */

/* Besides ENJBC states, we may also store a rescaling factor on each row  */
enum p7x_xcells_e { p7X_E = 0, p7X_N = 1, p7X_J = 2, p7X_B = 3, p7X_C = 4, p7X_SCALE = 5 };
#define p7X_NXCELLS 6

/*
 *
 * dpf[][]
 *    to access M(i,k) for i=0,1..L; k=1..M:  dpf[i][(k-1)/4 + p7X_M].element[(k-1)%4]
 *
 * xmx[] arrays for individual special states:
 *    xmx[ENJBC] = [0 1 2 3][4 5 6 7]..[L-2 L-1 L x]     XRQ >= (L/4)+1
 *    to access B[i] for example, for i=0..L:   xmx[B][i/4].x[i%4]  (quad i/4; element i%4).
 */
typedef struct p7_omx_s {
  int       M;      /* current actual model dimension                              */
  int       L;      /* current actual sequence dimension                           */
  int       nscells;   /* p7X_NSCELLS (3) for standard, p7X_NSCELLS_FS (8) for FS full matrix */

  /* The main dynamic programming matrix for M,D,I states                                      */
  __m128  **dpf;    /* striped DP matrix for [0,1..L][0..Q-1][MDI], float vectors  */
  __m128i **dpw;    /* striped DP matrix for [0,1..L][0..Q-1][MDI], sword vectors  */
  __m128i **dpb;    /* striped DP matrix for [0,1..L][0..Q-1] uchar vectors        */
  void     *dp_mem;    /* DP memory shared by <dpb>, <dpw>, <dpf>                     */
  int       allocR;    /* current allocated # rows in dp{uf}. allocR >= validR >= L+1 */
  int       validR;    /* current # of rows actually pointing at DP memory            */
  int       allocQ4;    /* current set row width in <dpf> quads:   allocQ4*4 >= M      */
  int       allocQ8;    /* current set row width in <dpw> octets:  allocQ8*8 >= M      */
  int       allocQ16;    /* current set row width in <dpb> 16-mers: allocQ16*16 >= M    */
  size_t    ncells;    /* current allocation size of <dp_mem>, in accessible cells    */

  /* The X states (for full,parser; or NULL, for scorer)                                       */
  float    *xmx;          /* logically [0.1..L][ENJBCS]; indexed [i*p7X_NXCELLS+s]       */
  void     *x_mem;    /* X memory before 16-byte alignment                           */
  int       allocXR;    /* # of rows allocated in each xmx[] array; allocXR >= L+1     */
  float     totscale;    /* log of the product of all scale factors (0.0 if unscaled)   */
  int       has_own_scales;  /* TRUE to use own scale factors; FALSE if scales provided     */

  /* Parsers,scorers only hold a row at a time, so to get them to dump full matrix, it
   * must be done during a DP calculation, after each row is calculated
   */
  int     debugging;    /* TRUE if we're in debugging mode                             */
  FILE   *dfp;      /* output stream for diagnostics                               */
} P7_OMX;

/* ?MXo(q) access macros work for either uchar or float, so long as you
 * init your "dp" to point to the appropriate array.
 */
#define MMXo(q)   (dp[(q) * p7X_NSCELLS + p7X_M])
#define DMXo(q)   (dp[(q) * p7X_NSCELLS + p7X_D])
#define IMXo(q)   (dp[(q) * p7X_NSCELLS + p7X_I])
#define XMXo(i,s) (xmx[(i) * p7X_NXCELLS + s])

/* and this version works with a ptr to the approp DP row. */
#define MMO(dp,q)      ((dp)[(q) * p7X_NSCELLS    + p7X_M])
#define DMO(dp,q)      ((dp)[(q) * p7X_NSCELLS    + p7X_D])
#define IMO(dp,q)      ((dp)[(q) * p7X_NSCELLS    + p7X_I])

/* Frameshift full-matrix row access (p7X_NSCELLS_FS = 8 cells per stripe position).
 * MMO_FS(dp,q,c): match for codon-length class c (p7X_FS_C0..p7X_FS_C5).
 */
#define MMO_FS(dp,q,c) ((dp)[(q) * p7X_NSCELLS_FS + p7X_FS_M + (c)])
#define DMO_FS(dp,q)   ((dp)[(q) * p7X_NSCELLS_FS + p7X_FS_D])
#define IMO_FS(dp,q)   ((dp)[(q) * p7X_NSCELLS_FS + p7X_FS_I])

/* The OA matrix uses the frameshift (p7X_NSCELLS_FS) cell layout, so the
 * fill can write it over the posterior matrix. Each filled cell holds
 * the OA scores of M, I and D in the C1, C2 and D slots, the codon length
 * the trace takes for an M there in C3, and the posteriors pp_C0 and
 * pp_I, which the trace reports, in C0 and I. C4 and C5 keep pp_C4 and
 * pp_C5, which nothing reads after the fill.
 */
#define MMO_OA(dp,q)    MMO_FS(dp,q,p7X_FS_C1)
#define IMO_OA(dp,q)    MMO_FS(dp,q,p7X_FS_C2)
#define DMO_OA(dp,q)    DMO_FS(dp,q)
#define CODONO_OA(dp,q) MMO_FS(dp,q,p7X_FS_C3)


static inline float
p7_omx_FGetMDI(const P7_OMX *ox, int s, int i, int k)
{
  union { __m128 v; float p[4]; } u;
  int   Q = p7O_NQF(ox->M);
  int   q = p7X_NSCELLS * ((k-1) % Q) + s;
  int   r = (k-1)/Q;
  u.v = ox->dpf[i][q];
  return u.p[r];
}

static inline void
p7_omx_FSetMDI(const P7_OMX *ox, int s, int i, int k, float val)
{
  union { __m128 v; float p[4]; } u;
  int   Q = p7O_NQF(ox->M);
  int   q = p7X_NSCELLS * ((k-1) % Q) + s;
  int   r = (k-1)/Q;

  u.v           = ox->dpf[i][q];
  u.p[r]        = val;
  ox->dpf[i][q] = u.v;
}

/* OATO_*: cells of a P7_OATMX (bath.h) in the striped layout, where
 * <ox->lanes> is the number of floats per vector. Cell k is bit
 * q*lanes + r of each plane row, q = (k-1) % Q and r = (k-1) / Q with
 * Q = p7OAT_NQ(M, lanes), the stripe count of the SIMD profile.
 */
#define OATO_BIT(ox,k)            ( (((k)-1) % p7OAT_NQ((ox)->M, (ox)->lanes)) * (ox)->lanes + ((k)-1) / p7OAT_NQ((ox)->M, (ox)->lanes) )
#define OATO_MPRED(ox,i,k)        p7_oatmx_GetField((ox), (i), OATO_BIT(ox,k), p7OAT_MP,  2)
#define OATO_IPRED(ox,i,k)        p7_oatmx_GetField((ox), (i), OATO_BIT(ox,k), p7OAT_IP,  1)
#define OATO_DPRED(ox,i,k)        p7_oatmx_GetField((ox), (i), OATO_BIT(ox,k), p7OAT_DP,  1)
#define OATO_PPM(ox,i,k)          p7_oatmx_GetField((ox), (i), OATO_BIT(ox,k), p7OAT_PPM, 4)
#define OATO_PPI(ox,i,k)          p7_oatmx_GetField((ox), (i), OATO_BIT(ox,k), p7OAT_PPI, 4)
#define OATO_CODON(ox,i,k)        p7_oatmx_GetField((ox), (i), OATO_BIT(ox,k), p7OAT_COD, 3)
#define OATO_SET_MPRED(ox,i,k,v)  p7_oatmx_SetField((ox), (i), OATO_BIT(ox,k), p7OAT_MP,  2, (v))
#define OATO_SET_IPRED(ox,i,k,v)  p7_oatmx_SetField((ox), (i), OATO_BIT(ox,k), p7OAT_IP,  1, (v))
#define OATO_SET_DPRED(ox,i,k,v)  p7_oatmx_SetField((ox), (i), OATO_BIT(ox,k), p7OAT_DP,  1, (v))
#define OATO_SET_PPM(ox,i,k,v)    p7_oatmx_SetField((ox), (i), OATO_BIT(ox,k), p7OAT_PPM, 4, (v))
#define OATO_SET_PPI(ox,i,k,v)    p7_oatmx_SetField((ox), (i), OATO_BIT(ox,k), p7OAT_PPI, 4, (v))
#define OATO_SET_CODON(ox,i,k,v)  p7_oatmx_SetField((ox), (i), OATO_BIT(ox,k), p7OAT_COD, 3, (v))

/* Writing one plane's bits for all lanes of stripe q at once, from a
 * lane mask <m> (bit r = lane r):
 */
/* 4 lanes (SSE): the stripe is half of byte q/2 of the plane row. */
#define OATO_SET_STRIPE4(ox,i,p,q,m) do {                                              \
    uint8_t *oato_c = p7OAT_ROW(ox,i,p) + ((q) >> 1);                                  \
    int      oato_s = ((q) & 1) * 4;                                                   \
    *oato_c = (uint8_t) ((*oato_c & ~(0xf << oato_s)) | (((m) & 0xf) << oato_s));      \
  } while (0)


/* P7_CHKOMX: checkpointed float dynamic programming matrix
 *
 * Rows are computed in blocks of <blockR> rows; the block starting at
 * row b covers rows b .. b+blockR-1, for b a multiple of blockR. Only
 * one block is stored at a time, together with <saveR> rows next to
 * it: the rows before it for a computation that runs forward through
 * the rows (dir = p7_CHK_FORWARD), the rows after it for one that runs
 * backward (dir = p7_CHK_BACKWARD). The row pointer array has an entry
 * for every row 0..L: loaded rows point into dp_mem, all other rows
 * are NULL. When the computation moves into the next block, the
 * <saveR> rows it needs from the block it leaves are copied into a
 * checkpoint in ck_mem, so that the block can be loaded again later.
 * X states are kept for every row.
 *
 * dp_mem holds <allocR> >= <saveR> + <blockR> rows: forward, slots
 * 0..saveR-1 for the rows before the loaded block, then the block;
 * backward, the block in slots 0..blockR-1, then the rows after it. Rows
 * are <allocQ4> stripes of <nscells> vectors.
 */
typedef struct p7_chkomx_s {
  int       M;
  int       L;
  int       nscells;   /* vectors per stripe position, e.g. p7X_NSCELLS        */
  int       dir;       /* p7_CHK_FORWARD or p7_CHK_BACKWARD                    */
  int       blockR;    /* rows per block                                       */
  int       saveR;     /* rows saved at each checkpoint, next to the block       */
  int       b;         /* first row of the loaded block; -1 if none            */

  __m128  **dpf;       /* row pointers [0..L]                                  */
  void     *dp_mem;    /* storage for allocR rows                              */
  int       allocR;    /* rows of the current width that fit in dp_mem: >= saveR + blockR */
  int       allocP;    /* entries in the row pointer array; allocP >= L+1      */
  int       allocQ4;   /* float stripes per row     (allocQ4*4 >= M)           */
  size_t    nvec;      /* current allocation size of dp_mem, in vectors        */
  size_t    nckvec;    /* current allocation size of ck_mem, in vectors        */

  /* Checkpoints: saveR rows each */
  void     *ck_mem;
  int       allocK;    /* checkpoints of the current width that fit in ck_mem  */
  int       nK;        /* checkpoints saved                                    */

  /* X states for every row */
  float    *xmx;       /* [0..L][ENJBCS]; indexed [i*p7X_NXCELLS+s]            */
  void     *x_mem;
  int       allocXR;
} P7_CHKOMX;

/* Scale factor a SIMD Backward row takes (p7_BackwardRow() and the
 * frameshift Backward rows):
 *   p7_BWD_SCALE_FORWARD: the Forward matrix's factor for the row, or
 *     the row's own factor once its xB has exceeded 1e16 (full Backward);
 *   p7_BWD_SCALE_OWN:     the row's own factor, xB when xB > 1e4, else 1
 *     (checkpointed Backward);
 *   p7_BWD_SCALE_STORED:  the factor already stored for the row, when a
 *     row is computed again (checkpointed Backward Load).
 */
enum p7_bwdscale_e { p7_BWD_SCALE_FORWARD = 0, p7_BWD_SCALE_OWN = 1, p7_BWD_SCALE_STORED = 2 };

/*****************************************************************
 * 5. Declarations of the external API.
 *****************************************************************/

/* p7_omx.c */
extern P7_OMX      *p7_omx_Create   (int allocM, int allocL, int allocXL);
extern int          p7_omx_GrowTo   (P7_OMX *ox, int allocM, int allocL, int allocXL);
extern P7_OMX      *p7_omx_Create_dpf(int allocM, int allocL, int allocXL, int nscells);
extern int          p7_omx_GrowTo_dpf (P7_OMX *ox, int allocM, int allocL, int allocXL);
extern int          p7_omx_FDeconvert(P7_OMX *ox, P7_GMX *gx);
extern int          p7_omx_Reuse  (P7_OMX *ox);
extern void         p7_omx_Destroy(P7_OMX *ox);

extern int          p7_omx_SetDumpMode(FILE *fp, P7_OMX *ox, int truefalse);
extern int          p7_omx_Dump       (FILE *fp, P7_OMX *ox);
extern int          p7_omx_DumpMFRow(P7_OMX *ox, int rowi, uint8_t xE, uint8_t xN, uint8_t xJ, uint8_t xB, uint8_t xC);
extern int          p7_omx_DumpVFRow(P7_OMX *ox, int rowi, int16_t xE, int16_t xN, int16_t xJ, int16_t xB, int16_t xC);

/* p7_chkomx.c */
extern P7_CHKOMX   *p7_chkomx_Create    (int allocM, int allocL, int blockR, int saveR, int nscells, int dir);
extern int          p7_chkomx_GrowTo    (P7_CHKOMX *cx, int allocM, int allocL, int blockR);
extern int          p7_chkomx_StartBlock(P7_CHKOMX *cx, int b);
extern int          p7_chkomx_LoadBlock (P7_CHKOMX *cx, int b);
extern float        p7_chkomx_FGetMDI   (const P7_CHKOMX *cx, int s, int i, int k);
extern void         p7_chkomx_Destroy   (P7_CHKOMX *cx);
extern int          p7_chkomx_SetDirection(P7_CHKOMX *cx, int dir, int saveR);
extern int          p7_omx_DumpFBRow(P7_OMX *ox, int logify, int rowi, int width, int precision, float xE, float xN, float xJ, float xB, float xC);
extern int           p7_omx_DumpFBRow_FS(P7_OMX *ox, int logify, int i, int rowi, int width, int precision, float xE, float xN, float xJ, float xB, float xC);

/* p7_oprofile.c */
extern P7_OPROFILE *p7_oprofile_Create(int M, const ESL_ALPHABET *abc);
extern int          p7_oprofile_IsLocal(const P7_OPROFILE *om);
extern void         p7_oprofile_Destroy(P7_OPROFILE *om);
extern size_t       p7_oprofile_Sizeof(P7_OPROFILE *om);
extern P7_OPROFILE *p7_oprofile_Copy(P7_OPROFILE *om);
extern P7_OPROFILE *p7_oprofile_Clone(const P7_OPROFILE *om);
extern int          p7_oprofile_UpdateFwdEmissionScores(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr);
extern int          p7_oprofile_UpdateVitEmissionScores(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr);
extern int          p7_oprofile_UpdateMSVEmissionScores(P7_OPROFILE *om, P7_BG *bg, float *fwd_emissions, float *sc_arr);


extern int          p7_oprofile_Convert    (const P7_PROFILE *gm, P7_OPROFILE *om);
extern int          p7_oprofile_Convert_Log(const P7_PROFILE *gm, P7_OPROFILE *om);
extern int          p7_oprofile_ReconfigLength      (P7_OPROFILE *om, int L);
extern int          p7_oprofile_ReconfigLength_Log  (P7_OPROFILE *om, int L);
extern int          p7_oprofile_ReconfigMSVLength   (P7_OPROFILE *om, int L);
extern int          p7_oprofile_ReconfigRestLength  (P7_OPROFILE *om, int L);
extern int          p7_oprofile_ReconfigMultihit    (P7_OPROFILE *om, int L);
extern int          p7_oprofile_ReconfigMultihit_Log(P7_OPROFILE *om, int L);
extern int          p7_oprofile_ReconfigUnihit      (P7_OPROFILE *om, int L);
extern int          p7_oprofile_ReconfigUnihit_Log  (P7_OPROFILE *om, int L);

extern int          p7_oprofile_Dump(FILE *fp, const P7_OPROFILE *om);
extern int          p7_oprofile_Sample(ESL_RANDOMNESS *r, const ESL_ALPHABET *abc, const P7_BG *bg, int M, int L,
                                       P7_HMM **opt_hmm, P7_PROFILE **opt_gm, P7_OPROFILE **ret_om);
extern int          p7_oprofile_Compare(const P7_OPROFILE *om1, const P7_OPROFILE *om2, float tol, char *errmsg);
extern int          p7_profile_SameAsMF(const P7_OPROFILE *om, P7_PROFILE *gm);
extern int          p7_profile_SameAsVF(const P7_OPROFILE *om, P7_PROFILE *gm);

extern int          p7_oprofile_GetFwdTransitionArray(const P7_OPROFILE *om, int type, float *arr );
extern int          p7_oprofile_GetSSVEmissionScoreArray(const P7_OPROFILE *om, uint8_t *arr );
extern int          p7_oprofile_GetFwdEmissionScoreArray(const P7_OPROFILE *om, float *arr );
extern int          p7_oprofile_GetFwdEmissionArray(const P7_OPROFILE *om, P7_BG *bg, float *arr );

/* p7_cdn_oprofile.c */
extern P7_CDN_OPROFILE *p7_cdn_oprofile_Create(int M, const ESL_ALPHABET *abc, int codon_lengths);
extern int             p7_cdn_oprofile_IsLocal(const P7_CDN_OPROFILE *om_cdn);
extern void            p7_cdn_oprofile_Destroy(P7_CDN_OPROFILE *om_cdn);
extern P7_CDN_OPROFILE *p7_cdn_oprofile_Clone(const P7_CDN_OPROFILE *om_cdn);

extern int             p7_cdn_oprofile_Convert    (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn);
extern int             p7_cdn_oprofile_Convert_Log   (const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn);
extern int             p7_cdn_oprofile_SubConvert_Log(const P7_CDN_PROFILE *gm_cdn, P7_CDN_OPROFILE *om_cdn, int k_start, int k_end);

extern P7_OIVX        *p7_oivx_Create (int M_hint, int C);
extern int             p7_oivx_GrowTo (P7_OIVX *ov, int M, int C);
extern void            p7_oivx_Destroy(P7_OIVX *ov);

/* p7_odonors.c */
extern P7_ODONORS   *p7_odonors_Create (int M_hint, int ndonor, int K);
extern int           p7_odonors_GrowTo (P7_ODONORS *od, int M, int ndonor, int K);
extern int           p7_odonors_Save   (P7_ODONORS *od, int M, int k);
extern int           p7_odonors_Load   (P7_ODONORS *od, int M, int k);
extern void          p7_odonors_Destroy(P7_ODONORS *od);
extern int             p7_cdn_oprofile_ReconfigLength    (P7_CDN_OPROFILE *om_cdn, int L);
extern int             p7_cdn_oprofile_ReconfigLength_Log(P7_CDN_OPROFILE *om_cdn, int L);
extern int             p7_cdn_oprofile_ReconfigMultihit  (P7_CDN_OPROFILE *om_cdn, int L);
extern int             p7_cdn_oprofile_ReconfigUnihit    (P7_CDN_OPROFILE *om_cdn, int L);
extern int             p7_cdn_oprofile_Logify            (P7_CDN_OPROFILE *om_cdn);

/* decoding.c */
extern int p7_Decoding      (const P7_OPROFILE *om, const P7_OMX *oxf,       P7_OMX *oxb, P7_OMX *pp);
extern void p7_DecodingRow (const P7_OPROFILE *om, const float *fxmx, const float *bxmx, const __m128 *fv, const __m128 *bv, __m128 *ppv, float *ppx, int i, float scaleproduct);
extern int p7_DomainDecoding(const P7_OPROFILE *om, const P7_OMX *oxf, const P7_OMX *oxb, P7_DOMAINDEF *ddef);

/* decoding_fs.c */
extern int p7_Decoding_Frameshift            (const P7_CDN_OPROFILE *om_cdn, P7_OMX *fwd, const P7_OMX *bck);
extern int p7_DecodingRow_Frameshift(const P7_CDN_OPROFILE *om_cdn, const float *bxmx, const float *fx3, const float *log_sfwd, const float *log_sbck, float log_inv_Z, const __m128 *fv, const __m128 *bv, __m128 *ppv, float *ppx, int i);
extern int p7_DomainDecoding_Frameshift     (const P7_CDN_OPROFILE *om_cdn, const P7_OMX *oxf,  const P7_OMX *oxb,  P7_DOMAINDEF *ddef);

/* fwdback.c */
extern int p7_Forward         (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om,                    P7_OMX *fwd, float *opt_sc);
extern void p7_ForwardRow   (const ESL_DSQ *dsq, const P7_OPROFILE *om, float *xmx, float *totscale, __m128 *dpc, const __m128 *dpp, int i);
extern float p7_BackwardRow (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, const float *fwd_xmx, float *xmx, float *totscale, int *has_own_scales, __m128 *dpc, const __m128 *dpp, int i, int scale_mode);
extern int p7_ForwardParser   (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om,                    P7_OMX *fwd, float *opt_sc);
extern int p7_Backward        (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, const P7_OMX *fwd, P7_OMX *bck, float *opt_sc);
extern int p7_BackwardParser  (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, const P7_OMX *fwd, P7_OMX *bck, float *opt_sc);
extern int p7_BackwardChk     (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_CHKOMX *cx, float *opt_sc);
extern int p7_BackwardChkLoad (const ESL_DSQ *dsq,        const P7_OPROFILE *om, P7_CHKOMX *cx, int b);
extern int p7_ForwardChk      (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_CHKOMX *cx, float *opt_sc);
extern int p7_ForwardChkLoad  (const ESL_DSQ *dsq,        const P7_OPROFILE *om, P7_CHKOMX *cx, int b);

/* fwdback_fs.c */
extern int p7_ForwardParser_Frameshift_3Codons (const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn,                    P7_OMX *ox,  P7_OIVX *ov, float *opt_sc);
extern int p7_BackwardParser_Frameshift_3Codons(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, const P7_OMX *fwd, P7_OMX *bck, P7_OIVX *ov, float *opt_sc);
extern int p7_ForwardParser_Frameshift_5Codons (const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn,                    P7_OMX *ox,  P7_OIVX *ov, float *opt_sc);
extern int p7_Forward_Frameshift_5Codons       (const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn,                    P7_OMX *ox,  P7_OIVX *ov, float *opt_sc);
extern void p7_ForwardRow_Frameshift_5Codons(const ESL_DSQ *dsq, const P7_CDN_OPROFILE *om_cdn, float *xmx, float *totscale, P7_FS_FWDRING *rg, __m128 **ivx, __m128 *dpc, const __m128 *dpp1, const __m128 *dpp3, int i);
extern void p7_ForwardChkRow_Frameshift_5Codons(const ESL_DSQ *dsq, const P7_CDN_OPROFILE *om_cdn, float *xmx, float *totscale, P7_FS_FWDRING *rg, __m128 **ivx, __m128 *dpc, const __m128 *dpp1, const __m128 *dpp3, int i);
extern float p7_BackwardRow_Frameshift_5Codons(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, const float *fwd_xmx, float *xmx, float *totscale, int *has_own_scales, P7_FS_BWDRING *rg, __m128 *const *dp, __m128 *ivxf, int i, int scale_mode);
extern int p7_Backward_Frameshift_5Codons      (const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, const P7_OMX *fwd, P7_OMX *bck, P7_OIVX *ov, float *opt_sc);

/* fwdback_chk_fs.c */
extern int p7_ForwardChk_Frameshift_5Codons    (const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, P7_CHKOMX *cx, P7_OIVX *ov, float *opt_sc);
extern int p7_ForwardChkLoad_Frameshift_5Codons(const ESL_DSQ *dsq,        const P7_CDN_OPROFILE *om_cdn, P7_CHKOMX *cx, P7_OIVX *ov, int b);
extern int p7_BackwardChk_Frameshift_5Codons   (const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, P7_CHKOMX *cx, P7_OIVX *ov, float *opt_sc);
extern int p7_BackwardChkLoad_Frameshift_5Codons(const ESL_DSQ *dsq,        const P7_CDN_OPROFILE *om_cdn, P7_CHKOMX *cx, P7_OIVX *ov, int b);

extern P7_OM_BLOCK *p7_oprofile_CreateBlock(int size);
extern void p7_oprofile_DestroyBlock(P7_OM_BLOCK *block);

/* ssvfilter.c */
extern int p7_SSVFilter    (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, float *ret_sc);
extern int p7_SSVFilter_OrfBlock(const P7_OPROFILE *om, const ESL_ORF *orf, int n, uint8_t *xE);
extern int p7_SSVFilter_FromXE(int xE, const P7_OPROFILE *om, float *ret_sc);

/* msvfilter.c */
extern int p7_MSVFilter           (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_OMX *ox, float *ret_sc);
extern int p7_MSVFilter_NoSSV     (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_OMX *ox, float *ret_sc);
extern int p7_SSVFilter_BATH(const ESL_DSQ *dsq, int L, P7_OPROFILE *om, P7_OMX *ox, const P7_SCOREDATA *msvdata, P7_BG *bg, double P, P7_HMM_WINDOWLIST *windowlist);


/* null2.c */
extern int p7_Null2_ByExpectation(const P7_OPROFILE *om, const P7_OMX *pp, float *null2);
extern int p7_Null2_FromCounts   (const P7_OPROFILE *om, __m128 *cnt, float *cntx, int Ld, float *null2);

/* null2_fs.c */
extern int p7_Null2_fs_ByExpectation(const P7_CDN_OPROFILE *om_cdn, P7_OMX *pp, float *null2);
extern int p7_Null2_fs_FromCounts(const P7_CDN_OPROFILE *om_cdn, __m128 *cnt, float *cntx, float *null2);

/* optacc.c */
extern void p7_OptimalAccuracyRow (const P7_OPROFILE *om, const __m128 *ppp, const float *ppx, float *xmx, __m128 *dpc, const __m128 *dpp, int i);
extern int p7_OptimalAccuracy(const P7_OPROFILE *om, const P7_OMX *pp,       P7_OMX *ox, float *ret_e);
extern int p7_OATrace        (const P7_OPROFILE *om,                   const P7_OMX *ox, P7_TRACE *tr);
extern int p7_OptimalAccuracySweep(const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_CHKOMX *cx, P7_OATMX *ox, float *opt_null2, float *opt_fsc, float *ret_oasc);
extern int p7_OATraceSweep        (const P7_OPROFILE *om, const P7_OATMX *ox, P7_TRACE *tr);

/* optacc_fs.c */
extern int p7_OptimalAccuracy_Frameshift(const P7_CDN_OPROFILE *om_cdn, const P7_OMX *pp, P7_OMX *ox, float *ret_e);
extern int p7_OATrace_Frameshift(const P7_CDN_OPROFILE *om_cdn, const float *ppx, const P7_OMX *ox, P7_TRACE *tr);
extern void p7_OptimalAccuracyRow_Frameshift(const P7_CDN_OPROFILE *om_cdn, const __m128 *ppc, const float *ppx, float *xmx, __m128 *dpc, const __m128 *dp1, const __m128 *dp2, const __m128 *dp3, const __m128 *dp4, const __m128 *dp5, int i);

/* optacc_sweep_fs.c */
extern int p7_OptimalAccuracySweep_Frameshift(const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, P7_CHKOMX *cx, P7_OIVX *ov, P7_OATMX *ox, float *opt_null2, float *opt_fsc, float *ret_oasc);
extern int p7_OATraceSweep_Frameshift        (const P7_CDN_OPROFILE *om_cdn, const P7_OATMX *ox, P7_TRACE *tr);

/* stotrace.c */
extern int p7_StochasticTrace(ESL_RANDOMNESS *rng, const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, const P7_OMX *ox, P7_TRACE *tr);
extern int p7_StochasticTraceChk(ESL_RANDOMNESS **rng, int ntr, const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_CHKOMX *cx, P7_TRACE **tr);

/* stotrace_fs.c */
extern int p7_StochasticTraceChk_Frameshift(ESL_RANDOMNESS **rng, int ntr, const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, P7_CHKOMX *cx, P7_OIVX *ov, P7_TRACE **tr);

/* vitfilter.c */
extern int p7_ViterbiFilter     (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_OMX *ox, float *ret_sc);
extern int p7_ViterbiFilter_BATH(const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_OMX *ox, const P7_SCOREDATA *ssvdata, float filtersc, double P, P7_HMM_WINDOWLIST *windowlist, float *ret_sc);

/* viterbi_fs.c */
extern int p7_Viterbi_Frameshift               (const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn,                    P7_OMX *ox,  P7_OIVX *ov, float *opt_sc);
extern int p7_Viterbi_Frameshift_Trace                    (const ESL_DSQ *dsq, int L, const P7_CDN_OPROFILE *om_cdn, const P7_OMX *ox,   P7_TRACE *tr);

/* p7_oprofile.c (logify) */
extern int p7_oprofile_Logify(P7_OPROFILE *om);

/* viterbi.c */
extern int p7_Viterbi      (const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, P7_OMX *ox, float *ret_sc);
extern int p7_Viterbi_Trace(const ESL_DSQ *dsq, int L, const P7_OPROFILE *om, const P7_OMX *ox, P7_TRACE *tr);

/* viterbi_sp.c */
extern int p7_Viterbi_Spliced(const ESL_DSQ *sub_dsq, const P7_CDN_OPROFILE *om_cdn1, P7_OMX *ox, const float *signal_scores, P7_OIVX *acc_ov, P7_OIVX *don_ov, int i_start, int i_end, int min_intron, int global_start, int global_end);
extern int p7_Viterbi_SplicedTrace(const ESL_DSQ *sub_dsq, const P7_OMX *ox, const P7_CDN_PROFILE *gm_cdn1, const float *signal_scores, P7_TRACE *tr, int i_start, int i_end, int k_start, int k_end, int min_intron, float *vitsc, float *max_drop);

/* p7_otprofile.c */
extern P7_OTPROFILE *p7_otprofile_Create       (int allocM, const ESL_ALPHABET *abc);
extern int           p7_otprofile_Convert      (const P7_PROFILE *gm, P7_OTPROFILE *otp);
extern void          p7_otprofile_Destroy      (P7_OTPROFILE *otp);
extern int           p7_otprofile_SetLength    (P7_OTPROFILE *otp);
extern int           p7_otprofile_ReconfigHop  (P7_OTPROFILE *otp);
extern int           p7_otprofile_ReconfigNoHop(P7_OTPROFILE *otp);

/* viterbi_tp_chk.c */
extern int p7_Viterbi_TransposedChk     (const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, float *opt_sc);
extern int p7_Viterbi_TransposedTraceChk(const ESL_DSQ *dsq, int L, const P7_OTPROFILE *otp, P7_CHKOMX *cx, P7_TRACE *tr);

/* viterbi_sp_chk.c */
extern int p7_Viterbi_SplicedChk     (const ESL_DSQ *sub_dsq, const P7_CDN_OPROFILE *om_cdn1, P7_CHKOMX *cx, P7_ODONORS *od, const float *signal_scores, P7_OIVX *acc_ov, int i_start, int i_end, int min_intron, int global_start, int global_end);
extern int p7_Viterbi_SplicedTraceChk(const ESL_DSQ *sub_dsq, const P7_CDN_OPROFILE *om_cdn1, P7_CHKOMX *cx, P7_ODONORS *od, const P7_CDN_PROFILE *gm_cdn1, const float *signal_scores, P7_OIVX *acc_ov, P7_TRACE *tr, int i_start, int i_end, int k_start, int k_end, int min_intron, int global_start, int global_end, float *vitsc, float *max_drop);



/*****************************************************************
 * 6. Implementation specific initialization
 *****************************************************************/
static inline void
impl_Init(void)
{
#ifdef HAVE_FLUSH_ZERO_MODE
  /* In order to avoid the performance penalty dealing with sub-normal
   * values in the floating point calculations, set the processor flag
   * so sub-normals are "flushed" immediately to zero.
   */
  _MM_SET_FLUSH_ZERO_MODE(_MM_FLUSH_ZERO_ON);
#endif

#ifdef _MM_DENORMALS_ZERO_ON
  /*
   * FLUSH_ZERO doesn't necessarily work in non-SIMD calculations
   * (yes on 64-bit, maybe not on 32-bit). This ensures that those
   * scalar calculations will agree across architectures.
   * (See TW notes  2012/0106_printf_underflow_bug/00NOTES for details)
   */
  _MM_SET_DENORMALS_ZERO_MODE(_MM_DENORMALS_ZERO_ON);
#endif
}
#endif /* P7_IMPL_SSE_INCLUDED */


/*
 * Currently (and this remains in flux as of 14 Dec 07) an optimized
 * implementation is required to provide an MSVFilter(),
 * ViterbiFilter() and a ForwardFilter() implementation. A call to
 * p7_oprofile_Convert() makes an optimized profile that works for
 * all filters.
 *
 * Any "Filter" returns a score that may be an approximation (with
 * characterized or at least characterizable error), and which may
 * have limited upper range, such that high scores are returned as
 * eslINFINITY. Additionally, Filters might only work on local
 * alignment modes, because they are allowed to make assumptions about
 * the range of scores.
 *
 * Here, MSVFilter() and ViterbiFilter() are 8-bit lspace
 * implementations with limited precision and limited range (max 20
 * bits); ForwardFilter() is a pspace float implementation with
 * correct precision and limited range (max ~127 bits). Both require
 * local mode models.
 *
 * An optimized implementation may also provide other optimized
 * routines. It provides specialized Convert*() functions for these,
 * which may no-op (if the OPROFILE already suffices), or may
 * overwrite parts of the OPROFILE that Filters or other routines
 * might need. Therefore, after using a "bonus" function, a fresh
 * Convert() will be needed before a Filter() is called again. This
 * API is tentative.
 *
 * A "Score" function might be an additional target for optimization,
 * for example. A "Score" function returns a correct score with full
 * floating-point precision and range, and works for any mode model.
 *
 * In the generic implementation, profile scores are 32-bit floating
 * point log-odds scores. In an optimized implementation, internally,
 * profile scores can be of any type, and may be in log space (lspace)
 * or probability space (pspace). (Calculations in probability space
 * are useful in the Forward algorithm, but always limit range.)  A
 * shorthand of "lspace uchar" means log-odds scores stored as
 * unsigned chars, for example; "pspace float" means odds ratios
 * stored as floats.
 *
 * A note on memory alignment: malloc() is required to return a
 * pointer "suitably aligned so that it may be assigned to a pointer of
 * any type of object" (C99 7.20.3). __m128 vectors are 128-bits wide,
 * so malloc() ought to return a pointer aligned on a 16-byte
 * boundary.  However, this is not the case for glibc, and apparently
 * other system libraries. Google turns up threads of arguments
 * between glibc and gcc developers over whose problem this is; this
 * argument has apparently not been resolved, and is of no help.
 * Here, we manually align the relevant pointers by overallocating in
 * *_mem with malloc, then arithmetically manipulating the address to
 * mask off (~0xf).
 */
