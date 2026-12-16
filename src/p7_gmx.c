/* P7_GMX implementation: a generic dynamic programming matrix
 *
 * Contents:
 *   1. The <P7_GMX> object
 *   2. Debugging aids
 *   3. Unit tests
 *   4. Test driver
 */
#include <p7_config.h>

#include "hmmer.h"

#ifdef p7GMX_TESTDRIVE
/* miint: in the test driver, this file's functions reallocate through the unit tests' utest_realloc(),
 * which can fail a chosen call. */
static void *utest_realloc(void *p, size_t size);
#define realloc(p, size) utest_realloc((p), (size))
#endif

/*****************************************************************
 *= 1. The <P7_GMX> object.
 *****************************************************************/

/* Function:  p7_gmx_Create()
 * Synopsis:  Allocate a new <P7_GMX>.
 *
 * Purpose:   Allocate a reusable, resizeable <P7_GMX> for models up to
 *            size <allocM> and sequences up to length <allocL>.
 *            
 *            We've set this up so it should be easy to allocate
 *            aligned memory, though we're not doing this yet.
 *
 * Returns:   a pointer to the new <P7_GMX>.
 *
 * Throws:    <NULL> on allocation error.
 */
P7_GMX *
p7_gmx_Create(int allocM, int allocL)
{
  int     status;
  P7_GMX *gx = NULL;
  int     i;

  /* don't try to make large allocs on 32-bit systems */
  if ( (uint64_t) (allocM+1) * (uint64_t) (allocL+1) * sizeof(float) * p7G_NSCELLS > SIZE_MAX / 2)
    return NULL;

  /* level 1: the structure itself */
  ESL_ALLOC(gx, sizeof(P7_GMX));
  gx->dp     = NULL;
  gx->xmx    = NULL;
  gx->dp_mem = NULL;

  /* level 2: row pointers, 0.1..L; and dp cell memory  */
  ESL_ALLOC(gx->dp,      sizeof(float *) * (allocL+1));
  ESL_ALLOC(gx->xmx,     sizeof(float)   * (allocL+1) * p7G_NXCELLS);
  ESL_ALLOC(gx->dp_mem,  sizeof(float)   * (allocL+1) * (allocM+1) * p7G_NSCELLS);

  /* Set the row pointers. */
  for (i = 0; i <= allocL; i++) 
    gx->dp[i] = gx->dp_mem + (ptrdiff_t) i * (ptrdiff_t) (allocM+1) * (ptrdiff_t) p7G_NSCELLS;

  /* Initialize memory that's allocated but unused, only to keep
   * valgrind and friends happy.
   */
  for (i = 0; i <= allocL; i++) 
    {
      gx->dp[i][0      * p7G_NSCELLS + p7G_M] = -eslINFINITY; /* M_0 */
      gx->dp[i][0      * p7G_NSCELLS + p7G_I] = -eslINFINITY; /* I_0 */      
      gx->dp[i][0      * p7G_NSCELLS + p7G_D] = -eslINFINITY; /* D_0 */
      gx->dp[i][1      * p7G_NSCELLS + p7G_D] = -eslINFINITY; /* D_1 */
      gx->dp[i][allocM * p7G_NSCELLS + p7G_I] = -eslINFINITY; /* I_M */
    }

  gx->M      = 0;
  gx->L      = 0;
  gx->allocW = allocM+1;
  gx->allocR = allocL+1;
  gx->validR = allocL+1;
  gx->ncells = (uint64_t) (allocM+1)* (uint64_t) (allocL+1);
  return gx;

 ERROR:
  if (gx != NULL) p7_gmx_Destroy(gx);
  return NULL;
}

/* Function:  p7_gmx_GrowTo()
 * Synopsis:  Assure that DP matrix is big enough.
 *
 * Purpose:   Assures that a DP matrix <gx> is allocated
 *            for a model of size up to <M> and a sequence of
 *            length up to <L>; reallocates if necessary.
 *            
 *            This function does not respect the configured
 *            <RAMLIMIT>; it will allocate what it's told to
 *            allocate. 
 *
 * Returns:   <eslOK> on success, and <gx> may be reallocated upon
 *            return; any data that may have been in <gx> must be 
 *            assumed to be invalidated.
 *
 * Throws:    <eslEMEM> on allocation failure, and any data that may
 *            have been in <gx> must be assumed to be invalidated.
 */
int
p7_gmx_GrowTo(P7_GMX *gx, int M, int L)
{
  int      status;
  void    *p;
  int      i;
  uint64_t ncells;
  int      do_reset = FALSE;

  if (M < gx->allocW && L < gx->validR) return eslOK;
  
  /* don't try to make large allocs on 32-bit systems */
  if ( (uint64_t) (M+1) * (uint64_t) (L+1) * sizeof(float) * p7G_NSCELLS > SIZE_MAX / 2) return eslEMEM;

  /* must we realloc the 2D matrices? (or can we get away with just
   * jiggering the row pointers, if we are growing in one dimension
   * while shrinking in another?)
   */
  ncells = (uint64_t) (M+1) * (uint64_t) (L+1);
  if (ncells > gx->ncells) 
    {
      ESL_RALLOC(gx->dp_mem, p, sizeof(float) * ncells * p7G_NSCELLS);
      gx->ncells = ncells;
      do_reset   = TRUE;
    }

  /* must we reallocate the row pointers? */
  if (L >= gx->allocR)
    {
      ESL_RALLOC(gx->xmx, p, sizeof(float)   * (L+1) * p7G_NXCELLS);
      ESL_RALLOC(gx->dp,  p, sizeof(float *) * (L+1));
      gx->allocR = L+1;		/* allocW will also get set, in the do_reset block */
      do_reset   = TRUE;
    }

  /* must we widen the rows? */
  if (M >= gx->allocW) do_reset = TRUE;

  /* must we set some more valid row pointers? */
  if (L >= gx->validR) do_reset = TRUE;

  /* resize the rows and reset all the valid row pointers.*/
  if (do_reset)
    {
      gx->allocW = M+1;
      gx->validR = ESL_MIN(gx->ncells / gx->allocW, gx->allocR);
      for (i = 0; i < gx->validR; i++) 
	gx->dp[i] = gx->dp_mem + (ptrdiff_t) i * (ptrdiff_t) (gx->allocW) * (ptrdiff_t) p7G_NSCELLS;
    }

  gx->M      = 0;
  gx->L      = 0;
  return eslOK;

 ERROR:
  gx->validR = 0;   /* <dp_mem> may have moved: make the next call reset the row pointers */
  return status;
}

/* Function:  p7_gmx_Sizeof()
 * Synopsis:  Returns the allocation size of DP matrix, in bytes.
 */
size_t 
p7_gmx_Sizeof(P7_GMX *gx)
{
  size_t n = 0;
  
  n += sizeof(P7_GMX);
  n += gx->ncells * p7G_NSCELLS * sizeof(float); /* main dp cells: gx->dp_mem */
  n += gx->allocR * sizeof(float *);		 /* row ptrs:      gx->dp[]   */
  n += gx->allocR * p7G_NXCELLS * sizeof(float); /* specials:      gx->xmx    */
  return n;
}



/* Function:  p7_gmx_Reuse()
 * Synopsis:  Recycle a generic DP matrix.
 *
 * Purpose:   Recycles <gx> for reuse.
 *
 * Returns:   <eslOK> on success.
 */
int
p7_gmx_Reuse(P7_GMX *gx)
{
  /* not much to do here. The memory rearrangement for a new seq is all in GrowTo(). */
  gx->M = 0;
  gx->L = 0;
  return eslOK;
}


/* Function:  p7_gmx_Destroy()
 * Synopsis:  Frees a DP matrix.
 *
 * Purpose:   Frees a <P7_GMX>.
 *
 * Returns:   (void)
 */
void
p7_gmx_Destroy(P7_GMX *gx)
{
  if (gx == NULL) return;

  if (gx->dp      != NULL)  free(gx->dp);
  if (gx->xmx     != NULL)  free(gx->xmx);
  if (gx->dp_mem  != NULL)  free(gx->dp_mem);
  free(gx);
  return;
}

/*****************************************************************
 * 2. Debugging aids
 *****************************************************************/

/* Function:  p7_gmx_Compare()
 * Synopsis:  Compare two DP matrices for equality within given tolerance.
 *
 * Purpose:   Compare all the values in DP matrices <gx1> and <gx2> using
 *            <esl_FCompare_old()> and relative epsilon <tolerance>. If any
 *            value pairs differ by more than the acceptable <tolerance>
 *            return <eslFAIL>.  If all value pairs are identical within
 *            tolerance, return <eslOK>. 
 */
int
p7_gmx_Compare(P7_GMX *gx1, P7_GMX *gx2, float tolerance)
{
  int i,k,x;
  if (gx1->M != gx2->M) return eslFAIL;
  if (gx1->L != gx2->L) return eslFAIL;
  
  for (i = 0; i <= gx1->L; i++)
  {
      for (k = 1; k <= gx1->M; k++) /* k=0 is a boundary; doesn't need to be checked */
      {
        if (esl_FCompare_old(gx1->dp[i][k * p7G_NSCELLS + p7G_M],  gx2->dp[i][k * p7G_NSCELLS + p7G_M], tolerance) != eslOK) return eslFAIL;
        if (esl_FCompare_old(gx1->dp[i][k * p7G_NSCELLS + p7G_I],  gx2->dp[i][k * p7G_NSCELLS + p7G_I], tolerance) != eslOK) return eslFAIL;
        if (esl_FCompare_old(gx1->dp[i][k * p7G_NSCELLS + p7G_D],  gx2->dp[i][k * p7G_NSCELLS + p7G_D], tolerance) != eslOK) return eslFAIL;
      }
      for (x = 0; x < p7G_NXCELLS; x++)
	if (esl_FCompare_old(gx1->xmx[i * p7G_NXCELLS + x], gx2->xmx[i * p7G_NXCELLS + x], tolerance) != eslOK) return eslFAIL;
  }
  return eslOK;	
}



/* Function:  p7_gmx_Dump()
 * Synopsis:  Dump a DP matrix to a stream, for diagnostics.
 *
 * Purpose:   Dump matrix <gx> to stream <fp> for diagnostics.
 *
 *            <flags> control some optional output behaviors, as follows:
 *              | <p7_HIDE_SPECIALS> | don't show scores for <ENJBC> states  |
 *              | <p7_SHOW_LOG>      | <gx> is in probs; show as log probs   |
 */
int
p7_gmx_Dump(FILE *ofp, P7_GMX *gx, int flags)
{
  return p7_gmx_DumpWindow(ofp, gx, 0, gx->L, 0, gx->M, flags);
}


/* Function:  p7_gmx_DumpWindow()
 * Synopsis:  Dump a window of a DP matrix to a stream for diagnostics.
 *
 * Purpose:   Dump a window of matrix <gx> to stream <fp> for diagnostics,
 *            from row <istart> to <iend>, from column <kstart> to <kend>.
 *            
 *            Asking for <0..L,0..M> with <flags=p7_SHOW_SPECIALS> is the
 *            same as <p7_gmx_Dump()>.
 *            
 *            <flags> control some optional output behaviors, as follows:
 *              | <p7_HIDE_SPECIALS> | don't show scores for <ENJBC> states  |
 *              | <p7_SHOW_LOG>      | <gx> is in probs; show as log probs   |
 *  
 * Returns:   <eslOK> on success.
 */
int
p7_gmx_DumpWindow(FILE *ofp, P7_GMX *gx, int istart, int iend, int kstart, int kend, int flags)
{
  int   width     = 9;
  int   precision = 4;
  int   i, k, x;
  float val;

  /* Header */
  fprintf(ofp, "     ");
  for (k = kstart; k <= kend;  k++) fprintf(ofp, "%*d ", width, k);
  if (! (flags & p7_HIDE_SPECIALS)) fprintf(ofp, "%*s %*s %*s %*s %*s\n", width, "E", width, "N", width, "J", width, "B", width, "C");
  fprintf(ofp, "      ");
  for (k = kstart; k <= kend; k++)  fprintf(ofp, "%*.*s ", width, width, "----------");
  if (! (flags & p7_HIDE_SPECIALS)) 
    for (x = 0; x < 5; x++) fprintf(ofp, "%*.*s ", width, width, "----------");
  fprintf(ofp, "\n");
  
  /* DP matrix data */
  for (i = istart; i <= iend; i++)
  {
      fprintf(ofp, "%3d M ", i);
      for (k = kstart; k <= kend;        k++)  
	{
	  val = gx->dp[i][k * p7G_NSCELLS + p7G_M];
	  if (flags & p7_SHOW_LOG) val = log(val);
	  fprintf(ofp, "%*.*f ", width, precision, val);
	}
      if (! (flags & p7_HIDE_SPECIALS))
	{
    	  for (x = 0;  x <  p7G_NXCELLS; x++) 
	    {
	      val = gx->xmx[  i * p7G_NXCELLS + x];
	      if (flags & p7_SHOW_LOG) val = log(val);
	      fprintf(ofp, "%*.*f ", width, precision, val);
	    }
	}
      fprintf(ofp, "\n");

      fprintf(ofp, "%3d I ", i);
      for (k = kstart; k <= kend;        k++) 
	{
	  val = gx->dp[i][k * p7G_NSCELLS + p7G_I];
	  if (flags & p7_SHOW_LOG) val = log(val);
	  fprintf(ofp, "%*.*f ", width, precision, val);
	}
      fprintf(ofp, "\n");

      fprintf(ofp, "%3d D ", i);
      for (k = kstart; k <= kend;        k++) 
	{
	  val =  gx->dp[i][k * p7G_NSCELLS + p7G_D];
	  if (flags & p7_SHOW_LOG) val = log(val);
	  fprintf(ofp, "%*.*f ", width, precision, val);
	}
      fprintf(ofp, "\n\n");
  }
  return eslOK;
}


/*****************************************************************
 * 3. Unit tests
 *****************************************************************/
#ifdef p7GMX_TESTDRIVE
#include "esl_random.h"
#include "esl_randomseq.h"

/* gmx_testpattern()
 *
 * Write a test pattern into the cells of <gx>, and read it back
 * in different ways, to test that the memory is laid out as expected.
 *
 * <gmx> stores floats, and the test pattern depends on numbering each
 * dp cell with an integer, so we must make sure our count doesn't
 * exceed the largest exactly representable integer in a float:
 * 2^24 = 16777216. Limiting the test pattern to 2^24 cells also helps
 * keep runtime down.
 */
static void
gmx_testpattern(P7_GMX *gx, int M, int L)
{
  int64_t i;      // among other things, i counts thru gx->ncells, which is int64_t
  int64_t n,n2;   // test pattern counts cells, so n and n2 also have to be int64_t
  int     k,s;
  int     maxL      = 16777216 / (3 * (M+1));        
  int64_t start_row = (L > maxL ? L-maxL+1 : 0);

  /* Write a test pattern, via the dp[i] pointers */
  n = 0;
  for (i = start_row; i <= L; i++)
    for (k = 0; k <= M; k++)
      for (s = 0; s < p7G_NSCELLS; s++)
	gx->dp[i][k*p7G_NSCELLS+s] = (float) n++;

  /* Read it back, via the dp[i] pointers */
  n = 0;
  for (i = start_row; i <= L; i++)
    for (k = 0; k <= M; k++)
      for (s = 0; s < p7G_NSCELLS; s++)
	{
	  if ((int) gx->dp[i][k*p7G_NSCELLS+s] != n) esl_fatal("gmx unit test failed: test pattern corrupted");
	  n++;
	}
  
  /* Reading it back via the dp_mem vector itself ought to be the same */
  if (gx->allocR == gx->validR && gx->ncells == (int64_t) gx->validR * (int64_t) gx->allocW)
    {
      n2 = 0;
      for (i = start_row * gx->allocW; i < gx->ncells; i++)
	for (s = 0; s < p7G_NSCELLS; s++)
	  {
	    if (gx->dp_mem[i*p7G_NSCELLS+s] != n2) esl_fatal("gmx unit test failed: test pattern corrupted (2nd test)");
	    n2++;
	  }
      /* and the number of cells ought to match too */
      if (n != n2) esl_fatal("gmx unit test failed: unexpected # of cells");
    }
}


static void
utest_GrowTo(void)
{
  P7_GMX *gx = NULL;
  int     M, L;
#if !defined(eslENABLE_ASAN) && !defined(eslENABLE_TSAN)
  int64_t nbytes;
#endif

  M = 20;    L = 20;    gx= p7_gmx_Create(M, L);  gmx_testpattern(gx, M, L);
  M = 40;    L = 20;    p7_gmx_GrowTo(gx, M, L);  gmx_testpattern(gx, M, L);  /* grow in M, not L */
  M = 40;    L = 40;    p7_gmx_GrowTo(gx, M, L);  gmx_testpattern(gx, M, L);  /* grow in L, not M */
  M = 80;    L = 10;    p7_gmx_GrowTo(gx, M, L);  gmx_testpattern(gx, M, L);  /* grow in M, but with enough ncells */
  M = 10;    L = 80;    p7_gmx_GrowTo(gx, M, L);  gmx_testpattern(gx, M, L);  /* grow in L, but with enough ncells */
  M = 100;   L = 100;   p7_gmx_GrowTo(gx, M, L);  gmx_testpattern(gx, M, L);  /* grow in both L and M */

 /* The next two calls are carefully constructed to exercise bug #h79. 
  * GrowTo() must shrink allocW, if M shrinks and L grows enough to force increase in allocR, with sufficient ncells.
  */
  M = 179;   L = 55;    p7_gmx_GrowTo(gx, M, L);  gmx_testpattern(gx, M, L);
  M = 87;    L = 57;    p7_gmx_GrowTo(gx, M, L);  gmx_testpattern(gx, M, L);

  /* and this exercises iss#176. Only do this if a large alloc is possible (we need 8.6G to exercise the bug!) */
#if !defined(eslENABLE_ASAN) && !defined(eslENABLE_TSAN)  // I've seen asan/tsan fail here in a Linux VM just because of the large alloc
  M = 71582; L = 10000;
  nbytes = (int64_t) (M+1) * (int64_t) (L+1) * (int64_t) p7G_NSCELLS * (int64_t) sizeof(float);
  if ( nbytes < SIZE_MAX / 2)
    {
      void *p = malloc(nbytes);  // check that the allocation succeeds at all                                              
      if (p != NULL)
	{
	  free(p);
	  p7_gmx_GrowTo(gx, M, L);  gmx_testpattern(gx, M, L);
	}
    }
#endif

  p7_gmx_Destroy(gx);
}

static void
utest_Compare(ESL_RANDOMNESS *r, P7_PROFILE *gm, P7_BG *bg, int L, float tolerance)
{
  char         *msg = "gmx_Compare unit test failure";
  ESL_DSQ      *dsq = malloc(sizeof(ESL_DSQ) *(L+2));
  P7_GMX       *gx1 = p7_gmx_Create(gm->M, L);
  P7_GMX       *gx2 = p7_gmx_Create(5, 4);
  float         fsc;

  if (!r || !gm || !dsq || !gx1 || !gx2 )                   esl_fatal(msg);
  if (esl_rsq_xfIID(r, bg->f, gm->abc->K, L, dsq) != eslOK) esl_fatal(msg);
  if (p7_gmx_GrowTo(gx2, gm->M, L)                != eslOK) esl_fatal(msg);
  if (p7_GForward(dsq, L, gm, gx1, &fsc)          != eslOK) esl_fatal(msg);
  if (p7_GForward(dsq, L, gm, gx2, &fsc)          != eslOK) esl_fatal(msg);
  if (p7_gmx_Compare(gx1, gx2, tolerance)         != eslOK) esl_fatal(msg);   
  
  p7_gmx_Destroy(gx1);
  p7_gmx_Destroy(gx2);
  free(dsq);
}

#undef realloc                  /* utest_realloc() calls the real one */
#include <string.h>

static int utest_nrealloc        = 0;      /* reallocations so far, since a test last set it to 0 */
static int utest_realloc_fail_at = 0;      /* which one fails, counting from 1; 0: none */
static int utest_realloc_moves   = FALSE;  /* does every other call move the block? */

/* miint: this file's realloc() in the test driver (see the top of the file). It fails the
 * <utest_realloc_fail_at>'th call. With <utest_realloc_moves>, every other call moves the block, as
 * realloc() is free to do, so a pointer still into the old block points at freed memory, which a test
 * can detect. Only utest_GrowTo_failure() sets it: moving utest_GrowTo()'s 8.6G matrix would need twice
 * that.
 */
static void *
utest_realloc(void *p, size_t size)
{
  void *q;

  if (++utest_nrealloc == utest_realloc_fail_at) return NULL;
  if ((p = realloc(p, size)) == NULL) return NULL;
  if (! utest_realloc_moves)          return p;
  if ((q = malloc(size))     == NULL) return p;
  memcpy(q, p, size);
  free(p);
  return q;
}

/* miint: do <gx>'s valid row pointers lie where p7_gmx_GrowTo() puts them, each row in its main
 * matrix at that row's offset?
 */
static int
gmx_is_consistent(const P7_GMX *gx)
{
  int i;

  if (gx->validR < 1 || gx->validR > gx->allocR)                      return FALSE;
  if ((uint64_t) gx->validR * (uint64_t) gx->allocW > gx->ncells)     return FALSE;
  for (i = 0; i < gx->validR; i++)
    if (gx->dp[i] != gx->dp_mem + (ptrdiff_t) i * (ptrdiff_t) gx->allocW * (ptrdiff_t) p7G_NSCELLS) return FALSE;
  return TRUE;
}

/* utest_GrowTo_failure()
 * miint: a p7_gmx_GrowTo() that fails must leave a matrix that can be grown again and used, as
 * p7_omx_utest's test of the same name asks of p7_omx_GrowTo().
 *
 * Each case starts from a matrix for a small model and sequence, used once, and asks for one big
 * enough for a bigger model and sequence: that reallocates the main matrix, the X rows and the row
 * pointers, in that order. Case k fails the k'th reallocation, and must return eslEMEM. Then the same
 * matrix is grown to the small size, and then the big one. Each time its row pointers must lie inside
 * it, and the generic Forward must give the score it gives on a new matrix.
 *
 * Prints each failure; returns how many there were.
 */
static int
utest_GrowTo_failure(ESL_RANDOMNESS *r, ESL_ALPHABET *abc, P7_BG *bg)
{
  char        *msg  = "p7_gmx GrowTo failure unit test: setup failed";
  int          M[2] = { 20, 145 };
  int          L[2] = { 30, 200 };
  P7_HMM      *hmm[2];
  P7_PROFILE  *gm[2];
  ESL_DSQ     *dsq[2];
  float        new_sc[2];
  float        sc;
  P7_GMX      *gx;
  int          nrealloc;
  int          k, s, status;
  int          nfail = 0;

  for (s = 0; s < 2; s++)
    {
      if (p7_hmm_Sample(r, M[s], abc, &hmm[s])                       != eslOK) esl_fatal(msg);
      if ((gm[s] = p7_profile_Create(M[s], abc))                     == NULL)  esl_fatal(msg);
      if (p7_ProfileConfig(hmm[s], bg, gm[s], L[s], p7_UNILOCAL)     != eslOK) esl_fatal(msg);
      if ((dsq[s] = malloc(sizeof(ESL_DSQ) * (L[s]+2)))              == NULL)  esl_fatal(msg);
      if (esl_rsq_xfIID(r, bg->f, abc->K, L[s], dsq[s])              != eslOK) esl_fatal(msg);
      if ((gx = p7_gmx_Create(M[s], L[s]))                           == NULL)  esl_fatal(msg);
      if (p7_GForward(dsq[s], L[s], gm[s], gx, &new_sc[s])           != eslOK) esl_fatal(msg);
      p7_gmx_Destroy(gx);
    }

  esl_exception_SetHandler(&esl_nonfatal_handler);   /* the cases make reallocations fail */
  utest_realloc_moves = TRUE;

  /* How many reallocations does growing the small matrix to the big size make? */
  if ((gx = p7_gmx_Create(M[0], L[0])) == NULL) esl_fatal(msg);
  utest_nrealloc = 0;
  if (p7_gmx_GrowTo(gx, M[1], L[1]) != eslOK) esl_fatal(msg);
  nrealloc = utest_nrealloc;
  p7_gmx_Destroy(gx);

  for (k = 1; k <= nrealloc; k++)
    {
      if ((gx = p7_gmx_Create(M[0], L[0]))           == NULL)  esl_fatal(msg);
      if (p7_GForward(dsq[0], L[0], gm[0], gx, &sc) != eslOK) esl_fatal(msg);

      utest_nrealloc        = 0;
      utest_realloc_fail_at = k;
      status = p7_gmx_GrowTo(gx, M[1], L[1]);
      utest_realloc_fail_at = 0;
      if (status != eslEMEM)
        { printf("FAIL gmx GrowTo case %d of %d: returned %d, not eslEMEM\n", k, nrealloc, status); nfail++; }

      for (s = 0; s < 2; s++)
        {
          if ((status = p7_gmx_GrowTo(gx, M[s], L[s])) != eslOK)
            { printf("FAIL gmx GrowTo case %d of %d: growing it then to M=%d L=%d returned %d\n", k, nrealloc, M[s], L[s], status); nfail++; break; }
          if (! gmx_is_consistent(gx))
            { printf("FAIL gmx GrowTo case %d of %d: grown then to M=%d L=%d, its row pointers aren't into its own memory\n", k, nrealloc, M[s], L[s]); nfail++; continue; }
          if ((status = p7_GForward(dsq[s], L[s], gm[s], gx, &sc)) != eslOK || sc != new_sc[s])
            { printf("FAIL gmx GrowTo case %d of %d: grown then to M=%d L=%d, Forward returned %d, score %g, not %g\n", k, nrealloc, M[s], L[s], status, sc, new_sc[s]); nfail++; }
        }
      p7_gmx_Destroy(gx);
    }

  utest_realloc_moves = FALSE;
  esl_exception_ResetDefaultHandler();
  for (s = 0; s < 2; s++) { p7_profile_Destroy(gm[s]); p7_hmm_Destroy(hmm[s]); free(dsq[s]); }
  return nfail;
}

#endif /*p7GMX_TESTDRIVE*/
/*------------------- end, unit tests ---------------------------*/


/*****************************************************************
 * 4. Test driver
 *****************************************************************/
#ifdef p7GMX_TESTDRIVE
/*
  gcc -o p7_gmx_utest -msse2 -g -Wall -I. -L. -I../easel -L../easel -Dp7GMX_TESTDRIVE p7_gmx.c -lhmmer -leasel -lm
  ./p7_gmx_utest
 */
#include <p7_config.h>

#include <stdio.h>
#include <math.h>

#include "easel.h"
#include "esl_getopts.h"
#include "esl_random.h"
#include "esl_randomseq.h"

#include "hmmer.h"

static ESL_OPTIONS options[] = {
  /* name  type         default  env   range togs  reqs  incomp  help                docgrp */
  { "-h",  eslARG_NONE,    FALSE, NULL, NULL, NULL, NULL, NULL, "show help and usage",                  0},
  { "-s",  eslARG_INT,     "42",  NULL, NULL, NULL, NULL, NULL, "set random number seed to <n>",        0 },
  { "-t",  eslARG_REAL,  "1e-5",  NULL, NULL, NULL, NULL, NULL, "floating point comparison tolerance",  0 },
  { "-L",  eslARG_INT,     "40",  NULL, NULL, NULL, NULL, NULL, "length of sampled sequences",          0 },
  { "-M",  eslARG_INT,     "40",  NULL, NULL, NULL, NULL, NULL, "length of sampled test profile",       0 },
  { 0,0,0,0,0,0,0,0,0,0},
};
static char usage[]  = "[-options]";
static char banner[] = "test driver for p7_gmx.c";

int 
main(int argc, char **argv)
{
  char           *msg  = "p7_gmx unit test driver failed";
  ESL_GETOPTS    *go   = p7_CreateDefaultApp(options, 0, argc, argv, banner, usage);
  ESL_RANDOMNESS *r    = esl_randomness_CreateFast(esl_opt_GetInteger(go, "-s"));
  ESL_ALPHABET   *abc  = esl_alphabet_Create(eslAMINO);
  P7_BG          *bg   = p7_bg_Create(abc);
  P7_HMM         *hmm  = NULL;
  P7_PROFILE     *gm   = NULL;
  int             M    = esl_opt_GetInteger(go, "-M");
  int             L    = esl_opt_GetInteger(go, "-L");
  float           tol  = esl_opt_GetReal   (go, "-t");
  int             nfail = 0;   /* miint: tests that report rather than exit */

  p7_FLogsumInit();

  if (p7_hmm_Sample(r, M, abc, &hmm)                != eslOK) esl_fatal(msg);
  if ((gm = p7_profile_Create(hmm->M, abc))         == NULL)  esl_fatal(msg);
  if (p7_bg_SetLength(bg, L)                        != eslOK) esl_fatal(msg);
  if (p7_ProfileConfig(hmm, bg, gm, L, p7_UNILOCAL) != eslOK) esl_fatal(msg);

  utest_GrowTo();
  utest_Compare(r, gm, bg, L, tol);
  nfail += utest_GrowTo_failure(r, abc, bg);   /* miint */

  esl_getopts_Destroy(go);
  esl_randomness_Destroy(r);
  esl_alphabet_Destroy(abc);
  p7_bg_Destroy(bg);
  p7_hmm_Destroy(hmm);
  p7_profile_Destroy(gm);
  if (nfail) esl_fatal("p7_gmx unit tests: %d failed", nfail);
  return eslOK;
}
#endif /*p7GMX_TESTDRIVE*/
/*------------------ end, test driver ---------------------------*/



