/* longtarget_scratch_check: driver for the longtarget-scratch check in miint/check.sh.
 *
 * Usage: longtarget_scratch_check <seqfile> <ncalls> <hmmfile> [<hmmfile> ...]
 *   e.g. longtarget_scratch_check tutorial/dna_target.fa 6 tutorial/MADE1.hmm testsuite/3box.hmm
 *          testsuite/2OG-FeII_Oxy_3-nt.hmm tutorial/MADE1.hmm
 * Build: linked with -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc,--wrap=memset, which routes
 * every allocation and memset() HMMER and Easel make through the wrappers below.
 *
 * The first model of the first <hmmfile> searches, with one pipeline, alternating the top strand
 * and its reverse complement, as nhmmer's serial_loop() searches a target's blocks:
 *   - <ncalls> times, a random sequence of 150 residues (seed 42), in which SSV finds no windows,
 *     as in most of a read's calls: no call, the first included, may allocate any of
 *     p7_Pipeline_LongTarget()'s scratch or zero its emission array;
 *   - then <ncalls> times, the first sequence of <seqfile>, in which it finds windows: no call may
 *     allocate an optimized profile, which the function never reads, and each call must find
 *     exactly the hits the first call on its strand found.
 * The scratch is what grows with the model:
 *   - the emission array, sizeof(float) * Kp * (M+1) bytes;
 *   - each block of p7_oprofile_Create(M) whose size changes with M: each of its allocations is
 *     compared with the same allocation of p7_oprofile_Create(M+64), whose stripes are all longer.
 * An allocation (malloc; calloc as n * size; realloc as the new size) of one of those sizes counts
 * as one, and a memset() to 0 of the emission array's size as a zeroing. A call finds no windows
 * if the pipeline's count of residues past SSV (pos_past_msv) doesn't change.
 *
 * Guard: then each <hmmfile>'s first model in turn, searched on both strands with the same
 * pipeline, finds exactly the hits a new pipeline finds.
 *
 * Prints one line per call and per model, then a summary. Exits 0 if all of it holds, 1 if not,
 * 3 if the check couldn't run.
 *
 * Why: each p7_Pipeline_LongTarget() call allocated a profile it never reads and an emission array
 * it zeroes, about 7% of nhmmer's time on reads, which take two calls each; and in nearly all of a
 * read's calls SSV finds no windows, so nothing reads the scratch. duckdb-miint keeps one pipeline
 * per thread across sequences and models, so a model searched after a larger or a smaller one must
 * still find what it finds alone.
 */
#include <p7_config.h>

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_random.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "hmmer.h"

/* --- recording allocations and zeroings --- */
void *__real_malloc(size_t size);
void *__real_calloc(size_t n, size_t size);
void *__real_realloc(void *p, size_t size);
void *__real_memset(void *p, int c, size_t n);

typedef struct { size_t *v; int n, nalloc; } SIZES;
static SIZES allocs, zeroings;
static int   armed = 0;

static void
add_size(SIZES *s, size_t size)
{
  if (s->n == s->nalloc)
    {
      s->nalloc = s->nalloc ? 2 * s->nalloc : 1024;
      if ((s->v = __real_realloc(s->v, sizeof(size_t) * s->nalloc)) == NULL) { armed = 0; fprintf(stderr, "out of memory\n"); exit(3); }
    }
  s->v[s->n++] = size;
}
void *__wrap_malloc(size_t size)              { if (armed) add_size(&allocs, size);     return __real_malloc(size); }
void *__wrap_calloc(size_t n, size_t size)    { if (armed) add_size(&allocs, n * size); return __real_calloc(n, size); }
void *__wrap_realloc(void *p, size_t size)    { if (armed) add_size(&allocs, size);     return __real_realloc(p, size); }
void *__wrap_memset(void *p, int c, size_t n) { if (armed && c == 0) add_size(&zeroings, n); return __real_memset(p, c, n); }

static void start(void) { allocs.n = 0; zeroings.n = 0; armed = 1; }
static void stop(void)  { armed = 0; }

/* The sizes of p7_oprofile_Create(M)'s allocations that change with M, appended to <scratch>. */
static void
profile_sizes(int M, const ESL_ALPHABET *abc, SIZES *scratch)
{
  SIZES        at_M = { NULL, 0, 0 };
  P7_OPROFILE *om;
  int          i;

  start(); om = p7_oprofile_Create(M, abc); stop();
  if (om == NULL) { fprintf(stderr, "p7_oprofile_Create() failed\n"); exit(3); }
  p7_oprofile_Destroy(om);
  for (i = 0; i < allocs.n; i++) add_size(&at_M, allocs.v[i]);

  start(); om = p7_oprofile_Create(M + 64, abc); stop();
  if (om == NULL) { fprintf(stderr, "p7_oprofile_Create() failed\n"); exit(3); }
  p7_oprofile_Destroy(om);
  if (allocs.n != at_M.n) { fprintf(stderr, "p7_oprofile_Create() allocates differently for M=%d and M=%d\n", M, M + 64); exit(3); }
  for (i = 0; i < at_M.n; i++)
    if (at_M.v[i] != allocs.v[i]) add_size(scratch, at_M.v[i]);
  free(at_M.v);
}

static int
count_in(const SIZES *s, const SIZES *set)
{
  int i, j, n = 0;
  for (i = 0; i < s->n; i++)
    for (j = 0; j < set->n; j++)
      if (s->v[i] == set->v[j]) { n++; break; }
  return n;
}

/* --- models and searches --- */
typedef struct {
  P7_HMM       *hmm;
  P7_OPROFILE  *om;
  P7_SCOREDATA *data;
} MODEL;

static ESL_ALPHABET *abc = NULL;
static P7_BG        *bg  = NULL;

static void
read_model(const char *file, MODEL *m)
{
  P7_HMMFILE *hfp = NULL;
  P7_PROFILE *gm;
  char        errbuf[eslERRBUFSIZE];

  if (p7_hmmfile_Open(file, NULL, &hfp, errbuf) != eslOK || p7_hmmfile_Read(hfp, &abc, &m->hmm) != eslOK) { fprintf(stderr, "can't read a model from %s\n", file); exit(3); }
  p7_hmmfile_Close(hfp);
  if (m->hmm->max_length <= 0) { fprintf(stderr, "%s has no MAXL\n", file); exit(3); }
  if (bg == NULL) bg = p7_bg_Create(abc);
  gm    = p7_profile_Create(m->hmm->M, abc);
  m->om = p7_oprofile_Create(m->hmm->M, abc);
  p7_ProfileConfig(m->hmm, bg, gm, 100, p7_LOCAL);   /* as nhmmer configures it */
  p7_oprofile_Convert(gm, m->om);
  m->data = p7_hmm_ScoreDataCreate(m->om, NULL);
  p7_profile_Destroy(gm);
}

static P7_PIPELINE *
new_pipeline(const MODEL *m)
{
  P7_PIPELINE *pli = p7_pipeline_Create(NULL, m->om->M, 100, TRUE, p7_SEARCH_SEQS);
  if (pli == NULL) { fprintf(stderr, "can't make a pipeline\n"); exit(3); }
  pli->strands = p7_STRAND_BOTH;
  return pli;
}

/* One p7_Pipeline_LongTarget() call, on the top strand (<sq>) or its reverse complement (<rc>),
 * as serial_loop() makes it: p7_pli_NewSeq() before the top strand, p7_pipeline_Reuse() after each.
 */
static int
search(P7_PIPELINE *pli, MODEL *m, P7_TOPHITS *th, const ESL_SQ *sq, const ESL_SQ *rc, int bottom)
{
  int status;

  if (! bottom) p7_pli_NewSeq(pli, sq);
  status = p7_Pipeline_LongTarget(pli, m->om, m->data, bg, th, 0, bottom ? rc : sq, bottom ? p7_COMPLEMENT : p7_NOCOMPLEMENT, NULL, NULL, NULL);
  p7_pipeline_Reuse(pli);
  return status;
}

/* Every field of hits <from>..N-1 that a result is made of, exactly (%a), in the order found. */
static char *
dump(const P7_TOPHITS *th, int from)
{
  char  *buf = NULL;
  size_t len = 0;
  FILE  *f   = open_memstream(&buf, &len);
  int    h, d;

  for (h = from; h < (int) th->N; h++)
    {
      const P7_HIT *x = &(th->unsrt[h]);
      fprintf(f, "%s %d %a %a %a %a %a %a %a %d %u %" PRId64 " %" PRId64 "\n", x->name, x->window_length, x->sortkey,
              x->score, x->pre_score, x->sum_score, x->lnP, x->pre_lnP, x->sum_lnP, x->ndom, x->flags, x->seqidx, x->subseq_start);
      for (d = 0; d < x->ndom; d++)
        {
          const P7_DOMAIN *y = &(x->dcl[d]);
          fprintf(f, "  %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %a %a %a %a %a %a %d %d\n", y->ienv, y->jenv, y->iali,
                  y->jali, y->envsc, y->domcorrection, y->dombias, y->oasc, y->bitscore, y->lnP, y->is_reported, y->is_included);
          if (y->ad)
            fprintf(f, "  %d %d %" PRId64 " %" PRId64 " %" PRId64 " %s %s %s\n", y->ad->hmmfrom, y->ad->hmmto, y->ad->sqfrom,
                    y->ad->sqto, y->ad->L, y->ad->model, y->ad->mline, y->ad->aseq);
        }
    }
  fclose(f);
  return buf;
}

/* Both strands of <sq> with <pli>; returns the hits' dump, or NULL if a search fails. */
static char *
search_both(P7_PIPELINE *pli, MODEL *m, const ESL_SQ *sq, const ESL_SQ *rc)
{
  P7_TOPHITS *th = p7_tophits_Create();
  char       *s  = NULL;

  if (search(pli, m, th, sq, rc, 0) == eslOK && search(pli, m, th, sq, rc, 1) == eslOK) s = dump(th, 0);
  p7_tophits_Destroy(th);
  return s;
}

int
main(int argc, char **argv)
{
  ESL_SQFILE  *sqfp = NULL;
  ESL_SQ      *sq, *rc;
  MODEL       *models;
  P7_PIPELINE *pli;
  P7_TOPHITS  *th;
  SIZES        scratch = { NULL, 0, 0 }, profile = { NULL, 0, 0 };
  ESL_SQ      *rd, *rdrc;
  size_t       emission_size;
  char        *first[2] = { NULL, NULL };
  int          nmodels, ncalls, i, k;
  int          nfail = 0;

  if (argc < 4 || (ncalls = atoi(argv[2])) < 2) { fprintf(stderr, "usage: longtarget_scratch_check <seqfile> <ncalls >= 2> <hmmfile> [<hmmfile> ...]\n"); return 3; }
  p7_FLogsumInit();

  nmodels = argc - 3;
  models  = calloc(nmodels, sizeof(MODEL));
  for (i = 0; i < nmodels; i++) read_model(argv[3 + i], &models[i]);
  if (abc->complement == NULL) { fprintf(stderr, "%s is not a DNA or RNA model\n", argv[3]); return 3; }

  sq = esl_sq_CreateDigital(abc);
  rc = esl_sq_CreateDigital(abc);
  if (esl_sqfile_OpenDigital(abc, argv[1], eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK || esl_sqio_Read(sqfp, sq) != eslOK) { fprintf(stderr, "can't read a sequence from %s\n", argv[1]); return 3; }
  esl_sqfile_Close(sqfp);
  esl_sq_Copy(sq, rc);
  esl_sq_ReverseComplement(rc);

  /* The scratch's sizes for the first model. */
  emission_size = sizeof(float) * abc->Kp * (models[0].om->M + 1);
  profile_sizes(models[0].om->M, abc, &profile);
  add_size(&scratch, emission_size);
  for (i = 0; i < profile.n; i++) add_size(&scratch, profile.v[i]);
  printf("# %s (M=%d) vs a random sequence (L=150), then %s (L=%" PRId64 "), %d calls each with one pipeline; scratch sizes:",
         models[0].hmm->name, models[0].om->M, sq->name, sq->n, ncalls);
  for (i = 0; i < scratch.n; i++) printf(" %zu", scratch.v[i]);
  printf(" (the first is the emission array)\n");

  /* A random target, as a read: uniform residues, seed 42. */
  {
    ESL_RANDOMNESS *rng = esl_randomness_Create(42);
    char            seq[151];
    for (i = 0; i < 150; i++) seq[i] = "ACGT"[esl_rnd_Roll(rng, 4)];
    seq[150] = '\0';
    esl_randomness_Destroy(rng);
    rd = esl_sq_CreateFrom("random150", seq, NULL, NULL, NULL);
    if (rd == NULL || esl_sq_Digitize(abc, rd) != eslOK) { fprintf(stderr, "can't make the random target\n"); return 3; }
    rdrc = esl_sq_CreateDigital(abc);
    esl_sq_Copy(rd, rdrc);
    esl_sq_ReverseComplement(rdrc);
  }

  /* The calls that find no windows, the first on a new pipeline. */
  pli = new_pipeline(&models[0]);
  if (p7_pli_NewModel(pli, models[0].om, bg) != eslOK) { fprintf(stderr, "p7_pli_NewModel() failed\n"); return 3; }
  th = p7_tophits_Create();
  for (k = 1; k <= ncalls; k++)
    {
      int      bottom = (k % 2 == 0);
      uint64_t past   = pli->pos_past_msv;
      int      status, nscratch, nzero;

      start();
      status = search(pli, &models[0], th, rd, rdrc, bottom);
      stop();
      if (status != eslOK) { fprintf(stderr, "no-window call %d failed: status %d\n", k, status); return 3; }
      if (pli->pos_past_msv != past) { fprintf(stderr, "SSV found windows in the random target, call %d\n", k); return 3; }
      nscratch = count_in(&allocs, &scratch);
      nzero    = 0;
      for (i = 0; i < zeroings.n; i++) if (zeroings.v[i] == emission_size) nzero++;
      printf("no-window call %d\t%s strand\t%d allocations, %d of the scratch; %d zeroings of the emission array",
             k, bottom ? "bottom" : "top", allocs.n, nscratch, nzero);
      if (nscratch > 0) { printf("\tFAIL: allocated the scratch"); nfail++; }
      if (nzero > 0)    { printf("\tFAIL: zeroed the emission array"); nfail++; }
      printf("\n");
    }
  if (th->N != 0) { fprintf(stderr, "the random target has hits\n"); return 3; }

  /* The calls that find windows, on the same pipeline. */
  for (k = 1; k <= ncalls; k++)
    {
      int   bottom = (k % 2 == 0);
      int      before = th->N, status, nprofile;
      uint64_t past   = pli->pos_past_msv;
      char    *hits;

      start();
      status = search(pli, &models[0], th, sq, rc, bottom);
      stop();
      if (status != eslOK) { fprintf(stderr, "call %d failed: status %d\n", k, status); return 3; }
      if (pli->pos_past_msv == past) { fprintf(stderr, "SSV found no windows in %s, call %d\n", sq->name, k); return 3; }
      nprofile = count_in(&allocs, &profile);
      hits     = dump(th, before);

      printf("call %d\t%s strand\t%d allocations, %d of a profile; %d hits",
             k, bottom ? "bottom" : "top", allocs.n, nprofile, (int) th->N - before);
      if (nprofile > 0) { printf("\tFAIL: allocated a profile"); nfail++; }
      if (first[bottom] == NULL) { first[bottom] = hits; printf("\n"); continue; }
      if (strcmp(hits, first[bottom]) != 0) { printf("\tFAIL: hits differ from call %d's", bottom ? 2 : 1); nfail++; }
      printf("\n");
      free(hits);
    }
  p7_tophits_Destroy(th);

  /* Each model in turn on the same pipeline, against a new pipeline with its own profile. */
  for (i = 0; i < nmodels; i++)
    {
      MODEL        fresh = models[i];
      P7_PIPELINE *pli2;
      char        *shared, *alone;

      fresh.om   = p7_oprofile_Copy(models[i].om);
      fresh.data = p7_hmm_ScoreDataClone(models[i].data, abc->Kp);
      pli2       = new_pipeline(&fresh);
      if (p7_pli_NewModel(pli, models[i].om, bg) != eslOK || p7_pli_NewModel(pli2, fresh.om, bg) != eslOK) { fprintf(stderr, "p7_pli_NewModel() failed\n"); return 3; }
      shared = search_both(pli, &models[i], sq, rc);
      alone  = search_both(pli2, &fresh, sq, rc);
      if (shared == NULL || alone == NULL) { fprintf(stderr, "a search of %s failed\n", models[i].hmm->name); return 3; }
      printf("model %s (M=%d) on the same pipeline", models[i].hmm->name, models[i].om->M);
      if (strcmp(shared, alone) == 0) printf("\tsame hits as a new pipeline\n");
      else                            { printf("\tFAIL: hits differ from a new pipeline's\n"); nfail++; }
      free(shared); free(alone);
      p7_pipeline_Destroy(pli2);
      p7_oprofile_Destroy(fresh.om);
      p7_hmm_ScoreDataDestroy(fresh.data);
    }

  printf("# %d failed\n", nfail);
  return nfail ? 1 : 0;
}
