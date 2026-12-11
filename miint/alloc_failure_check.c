/* alloc_failure_check: driver for the alloc-failure check in miint/check.sh.
 *
 * Usage: alloc_failure_check [--long] <hmmfile> <seqfile> <target name>
 *   e.g. alloc_failure_check tutorial/globins4.hmm tutorial/globins45.fa MYG_ESCGI
 * Build: linked with -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc, which
 * routes every allocation HMMER and Easel make through the wrappers below.
 *
 * Fails each allocation of one p7_Pipeline() call in turn. It counts the
 * allocations made while a new pipeline searches the target sequence; then,
 * for each k, a child process makes a new pipeline, searches the target with
 * the k'th of those allocations returning NULL, calls p7_pipeline_Reuse(),
 * and searches every sequence in <seqfile> with the same pipeline, as
 * hmmsearch's serial_loop() does. Each k passes when the failing call returns
 * eslEMEM and the searches after it give exactly the hits a new pipeline
 * gives. It fails when the child crashes, hangs or exits early (as it does
 * on an AddressSanitizer report), when the failing call returns any other
 * status, eslOK included, or when the later searches fail or differ.
 *
 * Then it fails each allocation of p7_pipeline_Create() in turn, the same way:
 * each must give NULL, and a new pipeline must then search as the first one did.
 * These lines are labelled "create k=".
 *
 * With --long, the search is nhmmer's: the failing call is p7_Pipeline_LongTarget()
 * on the target's top strand, with a new pipeline and new score data (which the
 * call fills in), and every later search covers both strands of each sequence,
 * the reverse complement after the top strand, as nhmmer's serial_loop() does.
 *
 * Easel's exception handler is replaced by one that records and returns, as
 * duckdb-miint's is. Prints one line per k, then a summary. Exits 0 if every
 * k passed, 1 if any failed, 3 if the check couldn't run (unreadable input,
 * no such target, or a search that fails with no injection).
 *
 * Why: duckdb-miint runs the search inside the DuckDB process, and under
 * WebAssembly malloc() returns NULL once the heap can't grow. A failed
 * allocation must come back as an error, leaving the process, its heap and
 * the pipeline usable.
 */
#include <p7_config.h>

#include <signal.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "hmmer.h"

/* --- counting allocations, and failing one --- */
void *__real_malloc(size_t size);
void *__real_calloc(size_t n, size_t size);
void *__real_realloc(void *p, size_t size);

static int  armed    = 0;  /* count (and perhaps fail) allocations */
static long nalloc   = 0;
static long fail_at  = 0;  /* which allocation fails, counting from 1; 0: none */
static int  injected = 0;  /* did it? */

static int
next_fails(void)
{
  if (! armed) return 0;
  nalloc++;
  if (fail_at && nalloc == fail_at) { injected = 1; return 1; }
  return 0;
}
void *__wrap_malloc(size_t size)           { return next_fails() ? NULL : __real_malloc(size); }
void *__wrap_calloc(size_t n, size_t size) { return next_fails() ? NULL : __real_calloc(n, size); }
void *__wrap_realloc(void *p, size_t size) { return next_fails() ? NULL : __real_realloc(p, size); }

/* --- an exception handler that records and returns --- */
static char exc_msg[512];
static void
record_exception(int code, int use_errno, char *file, int line, char *format, va_list argp)
{
  const char *base = strrchr(file, '/');
  int         n;

  (void) code; (void) use_errno;
  n = snprintf(exc_msg, sizeof(exc_msg), "%s:%d: ", base ? base + 1 : file, line);
  if (n > 0 && (size_t) n < sizeof(exc_msg)) vsnprintf(exc_msg + n, sizeof(exc_msg) - n, format, argp);
}

/* --- the search --- */
static P7_OPROFILE  *om;
static P7_BG        *bg;
static P7_HMM       *hmm;
static ESL_SQ      **sqs;
static ESL_SQ      **rcs;               /* --long: each sequence's reverse complement */
static int           nsq;
static int           long_target = 0;   /* --long */
static P7_SCOREDATA *data = NULL;       /* --long: the current pipeline's */

static P7_PIPELINE *
new_pipeline(void)
{
  P7_PIPELINE *pli = p7_pipeline_Create(NULL, hmm->M, 100, long_target, p7_SEARCH_SEQS);

  if (pli == NULL || p7_pli_NewModel(pli, om, bg) != eslOK) { fprintf(stderr, "can't make a pipeline\n"); exit(3); }
  if (long_target)
    {
      pli->strands = p7_STRAND_BOTH;
      p7_hmm_ScoreDataDestroy(data);
      if ((data = p7_hmm_ScoreDataCreate(om, NULL)) == NULL) { fprintf(stderr, "can't make score data\n"); exit(3); }
    }
  else { pli->Z = nsq; pli->Z_setby = p7_ZSETBY_OPTION; }
  return pli;
}

static int
search_one(P7_PIPELINE *pli, P7_TOPHITS *th, int i)
{
  p7_pli_NewSeq(pli, sqs[i]);
  if (long_target) return p7_Pipeline_LongTarget(pli, om, data, bg, th, i, sqs[i], p7_NOCOMPLEMENT, NULL, NULL, NULL);
  p7_bg_SetLength(bg, sqs[i]->n);
  p7_oprofile_ReconfigLength(om, sqs[i]->n);
  return p7_Pipeline(pli, om, bg, sqs[i], NULL, th);
}

/* Every hit field the output uses, exactly (%a), in the order the targets were searched. */
static char *
dump(const P7_TOPHITS *th)
{
  char  *buf = NULL;
  size_t len = 0;
  FILE  *f   = open_memstream(&buf, &len);
  int    h, d;

  for (h = 0; h < th->N; h++)
    {
      const P7_HIT *x = &(th->unsrt[h]);
      fprintf(f, "%s %a %a %a %a %d %u\n", x->name, x->score, x->pre_score, x->sum_score, x->lnP, x->ndom, x->flags);
      for (d = 0; d < x->ndom; d++)
        {
          const P7_DOMAIN *y = &(x->dcl[d]);
          fprintf(f, "  %" PRId64 " %" PRId64 " %" PRId64 " %" PRId64 " %a %a %a %a %a %a %d %d %d %d %d %d\n",
                  y->ienv, y->jenv, y->iali, y->jali, y->envsc, y->domcorrection, y->dombias, y->oasc, y->bitscore, y->lnP,
                  y->is_reported, y->is_included, y->ad->hmmfrom, y->ad->hmmto, (int) y->ad->sqfrom, (int) y->ad->sqto);
        }
    }
  fclose(f);
  return buf;
}

/* Searches every target with <pli>, reusing it after each, as serial_loop() does. Returns the hits'
 * dump, or NULL with *ret_status set if a search fails.
 */
static char *
search_all(P7_PIPELINE *pli, int *ret_status)
{
  P7_TOPHITS *th = p7_tophits_Create();
  char       *s;
  int         i;

  for (i = 0; i < nsq; i++)
    {
      if ((*ret_status = search_one(pli, th, i)) != eslOK) { p7_tophits_Destroy(th); return NULL; }
      p7_pipeline_Reuse(pli);
      if (long_target)
        {
          *ret_status = p7_Pipeline_LongTarget(pli, om, data, bg, th, i, rcs[i], p7_COMPLEMENT, NULL, NULL, NULL);
          if (*ret_status != eslOK) { p7_tophits_Destroy(th); return NULL; }
          p7_pipeline_Reuse(pli);
        }
    }
  s = dump(th);
  p7_tophits_Destroy(th);
  return s;
}

/* The child for injection <k>: writes "call <status> <injected> <message>" to <out> after the failing
 * call, then "after SAME", "after DIFFERENT" or "after FAILED <status>" after the searches that follow.
 * If <creating>, the failing call is p7_pipeline_Create(), its status eslEMEM for NULL and eslOK for a
 * pipeline, and the searches after it use a new pipeline.
 */
static void
child(long k, int target, int creating, const char *reference, FILE *out)
{
  P7_PIPELINE *pli = creating ? NULL : new_pipeline();
  P7_TOPHITS  *th  = p7_tophits_Create();
  char        *after;
  int          status;

  alarm(60);
  exc_msg[0] = '\0';
  armed = 1; nalloc = 0; fail_at = k; injected = 0;
  if (creating) {
    pli    = p7_pipeline_Create(NULL, hmm->M, 100, long_target, p7_SEARCH_SEQS);
    status = (pli == NULL ? eslEMEM : eslOK);
  } else status = search_one(pli, th, target);
  armed = 0;
  fprintf(out, "call %d %d %s\n", status, injected, exc_msg[0] ? exc_msg : "-");
  fflush(out);

  if (creating) { p7_pipeline_Destroy(pli); pli = new_pipeline(); }
  else          p7_pipeline_Reuse(pli);
  after = search_all(pli, &status);
  if      (after == NULL)                fprintf(out, "after FAILED %d\n", status);
  else if (strcmp(after, reference) == 0) fprintf(out, "after SAME\n");
  else                                    fprintf(out, "after DIFFERENT\n");
  fflush(out);
  _exit(0);
}

int
main(int argc, char **argv)
{
  ESL_ALPHABET *abc  = NULL;
  P7_HMMFILE   *hfp  = NULL;
  ESL_SQFILE   *sqfp = NULL;
  P7_PROFILE   *gm   = NULL;
  char          errbuf[eslERRBUFSIZE];
  char         *reference;
  int           target, i;
  long          n, ncreate, k;
  int           npass = 0, nfail = 0;
  int           status;

  if (argc == 5 && strcmp(argv[1], "--long") == 0) { long_target = 1; argc--; argv++; }
  if (argc != 4) { fprintf(stderr, "usage: alloc_failure_check [--long] <hmmfile> <seqfile> <target name>\n"); return 3; }
  esl_exception_SetHandler(record_exception);
  p7_FLogsumInit();

  if (p7_hmmfile_Open(argv[1], NULL, &hfp, errbuf) != eslOK || p7_hmmfile_Read(hfp, &abc, &hmm) != eslOK) { fprintf(stderr, "can't read a model from %s\n", argv[1]); return 3; }
  if (esl_sqfile_OpenDigital(abc, argv[2], eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK) { fprintf(stderr, "can't open %s\n", argv[2]); return 3; }
  for (nsq = 0, sqs = NULL; ; nsq++)
    {
      sqs      = realloc(sqs, sizeof(ESL_SQ *) * (nsq + 1));
      sqs[nsq] = esl_sq_CreateDigital(abc);
      if ((status = esl_sqio_Read(sqfp, sqs[nsq])) != eslOK) break;
    }
  if (status != eslEOF) { fprintf(stderr, "can't read %s\n", argv[2]); return 3; }
  for (target = 0; target < nsq; target++)
    if (strcmp(sqs[target]->name, argv[3]) == 0) break;
  if (target == nsq) { fprintf(stderr, "no sequence %s in %s\n", argv[3], argv[2]); return 3; }
  if (long_target)
    {
      if (abc->complement == NULL) { fprintf(stderr, "--long needs a DNA or RNA model\n"); return 3; }
      rcs = malloc(sizeof(ESL_SQ *) * nsq);
      for (i = 0; i < nsq; i++)
        {
          rcs[i] = esl_sq_CreateDigital(abc);
          esl_sq_Copy(sqs[i], rcs[i]);
          esl_sq_ReverseComplement(rcs[i]);
        }
    }

  bg = p7_bg_Create(abc);
  gm = p7_profile_Create(hmm->M, abc);
  om = p7_oprofile_Create(hmm->M, abc);
  p7_ProfileConfig(hmm, bg, gm, 100, p7_LOCAL);
  p7_oprofile_Convert(gm, om);

  { /* every target's hits, from a new pipeline */
    P7_PIPELINE *pli = new_pipeline();
    if ((reference = search_all(pli, &status)) == NULL) { fprintf(stderr, "a search failed with no injection: status %d\n", status); return 3; }
    p7_pipeline_Destroy(pli);
  }

  { /* how many allocations does the target's search make, on a new pipeline? */
    P7_PIPELINE *pli = new_pipeline();
    P7_TOPHITS  *th  = p7_tophits_Create();
    armed = 1; nalloc = 0; fail_at = 0;
    status = search_one(pli, th, target);
    armed = 0; n = nalloc;
    if (status != eslOK) { fprintf(stderr, "the target's search failed with no injection: status %d\n", status); return 3; }
    printf("# %s vs %s (%d sequences), failing each of the %ld allocations of the search of %s (L=%" PRId64 ")\n",
           hmm->name, argv[2], nsq, n, sqs[target]->name, sqs[target]->n);
    p7_tophits_Destroy(th); p7_pipeline_Destroy(pli);
  }

  { /* and p7_pipeline_Create()? */
    P7_PIPELINE *pli;
    armed = 1; nalloc = 0; fail_at = 0;
    pli = p7_pipeline_Create(NULL, hmm->M, 100, long_target, p7_SEARCH_SEQS);
    armed = 0; ncreate = nalloc;
    if (pli == NULL) { fprintf(stderr, "p7_pipeline_Create() failed with no injection\n"); return 3; }
    printf("# then each of the %ld allocations of p7_pipeline_Create()\n", ncreate);
    p7_pipeline_Destroy(pli);
  }

  for (k = 1; k <= n + ncreate; k++)
    {
      char  line[1024], msg[600] = "-", after[1024] = "";
      int   fd[2], cstatus = 0, cinjected = 0, have_call = 0, ws;
      FILE *in;
      pid_t pid;
      int         creating = (k > n);
      long        kk       = creating ? k - n : k;     /* the injection's number within its call */
      const char *label    = creating ? "create k" : "k";
      const char *okname   = creating ? "a pipeline" : "eslOK";

      if (pipe(fd) != 0) { perror("pipe"); return 3; }
      fflush(stdout); fflush(stderr);
      if ((pid = fork()) < 0) { perror("fork"); return 3; }
      if (pid == 0)
        {
          FILE *out;
          close(fd[0]);
          if ((out = fdopen(fd[1], "w")) == NULL) _exit(4);
          child(kk, target, creating, reference, out);
        }
      close(fd[1]);
      in = fdopen(fd[0], "r");
      while (fgets(line, sizeof(line), in))
        {
          line[strcspn(line, "\n")] = '\0';
          if (sscanf(line, "call %d %d %599[^\n]", &cstatus, &cinjected, msg) >= 2) have_call = 1;
          else if (strncmp(line, "after ", 6) == 0) snprintf(after, sizeof(after), "%s", line + 6);
        }
      fclose(in);
      waitpid(pid, &ws, 0);

      if (! have_call)
        {
          if (WIFSIGNALED(ws) && WTERMSIG(ws) == SIGALRM) printf("%s=%ld\tFAIL\thung in the failing call\n", label, kk);
          else if (WIFSIGNALED(ws))                       printf("%s=%ld\tFAIL\tcrashed in the failing call (%s)\n", label, kk, strsignal(WTERMSIG(ws)));
          else                                            printf("%s=%ld\tFAIL\tdied in the failing call (exit %d)\n", label, kk, WEXITSTATUS(ws));
          nfail++;
          continue;
        }
      if (! cinjected)                 { printf("%s=%ld\tFAIL\tthe failing call made fewer than %ld allocations; returned %d\t%s\n", label, kk, kk, cstatus, msg); nfail++; continue; }
      if (cstatus == eslOK)            { printf("%s=%ld\tFAIL\treturned %s after the failed allocation\t%s\n", label, kk, okname, msg); nfail++; continue; }
      if (cstatus != eslEMEM)          { printf("%s=%ld\tFAIL\treturned %d, not eslEMEM\t%s\n", label, kk, cstatus, msg); nfail++; continue; }
      if (after[0] == '\0')
        {
          if (WIFSIGNALED(ws) && WTERMSIG(ws) == SIGALRM) printf("%s=%ld\tFAIL\treturned eslEMEM, then hung searching again\t%s\n", label, kk, msg);
          else if (WIFSIGNALED(ws))                       printf("%s=%ld\tFAIL\treturned eslEMEM, then crashed searching again (%s)\t%s\n", label, kk, strsignal(WTERMSIG(ws)), msg);
          else                                            printf("%s=%ld\tFAIL\treturned eslEMEM, then died searching again (exit %d)\t%s\n", label, kk, WEXITSTATUS(ws), msg);
          nfail++;
          continue;
        }
      if (strcmp(after, "SAME") != 0) { printf("%s=%ld\tFAIL\treturned eslEMEM; the searches after it: %s\t%s\n", label, kk, after, msg); nfail++; continue; }
      printf("%s=%ld\tpass\treturned eslEMEM; the searches after it: SAME\t%s\n", label, kk, msg);
      npass++;
    }

  printf("# %ld injections: %d passed, %d failed\n", n + ncreate, npass, nfail);
  return nfail ? 1 : 0;
}
