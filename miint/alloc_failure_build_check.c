/* alloc_failure_build_check: driver for the alloc-failure check's model-builder cases in
 * miint/check.sh.
 *
 * Usage: alloc_failure_build_check [--single | --sample <n>] <amino|dna|rna> <pb|gsc> <msafile>
 *   e.g. alloc_failure_build_check amino gsc tutorial/fn3.sto
 * Build: linked with -Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc,--wrap=esl_msaweight_PB_adv,
 * which routes every allocation HMMER and Easel make through the wrappers below, and lets the
 * driver tell when the position-based weights are being computed.
 *
 * Fails each allocation of one model build in turn, as alloc_failure_check does for a search. A
 * builder (p7_builder_Create(NULL, abc), with the weighting asked for) first builds the model once,
 * as duckdb-miint's builder builds model after model; the driver counts the allocations of a second
 * build. Then, for each k, a child process makes such a builder, builds once, builds again with
 * the k'th allocation returning NULL, and builds once more with the same builder. Each k passes
 * when the failing build returns eslEMEM and the build after it gives exactly the model a new
 * builder gives: every field a model file holds, but the date, each real compared exactly (%a).
 * It fails when the child crashes, hangs or exits early (as it does on an AddressSanitizer
 * report), when the failing build returns any other status, eslOK included, or when the build
 * after it fails or differs.
 *
 * The build is p7_Builder() on the alignment, a fresh copy each time, made before the injection
 * (the builder weights it and marks its fragments; duckdb-miint makes its alignment itself). With --single it is p7_SingleBuilder() on the alignment's first sequence,
 * with the builder's single-sequence score system loaded (p7_builder_LoadScoreSystem(), BLOSUM62 for
 * protein and DNA1 for DNA or RNA, with their default gap probabilities), as hmmbuild --singlemx
 * builds a one-sequence alignment. With --sample <n>, the alignment is <n> sequences, the input's
 * rows repeated in turn: past 50000 sequences, the position-based weights find the consensus
 * columns from a sample of them (consensus_by_sample()), too many allocations to fail every one, so
 * only those made while esl_msaweight_PB_adv() runs are counted and failed.
 *
 * Then it fails each allocation of p7_builder_Create() in turn, the same way: each must give NULL,
 * and a new builder must then build as the first one did. With --single, then each allocation of
 * p7_builder_LoadScoreSystem() on a new builder: each must return eslEMEM, and a new builder must
 * then build as before. These lines are labelled "create k=" and "score k=".
 *
 * Easel's exception handler is replaced by one that records and returns, as duckdb-miint's is.
 * Prints one line per k, ending with the failed allocation's caller as main+<offset> (for
 * addr2line, at main's address plus the offset), then a summary. Exits 0 if every k passed, 1 if any failed, 3 if the
 * check couldn't run (unreadable input, or a build that fails with no injection).
 *
 * Why: duckdb-miint builds models inside the DuckDB process, and under WebAssembly malloc()
 * returns NULL once the heap can't grow. A failed allocation must come back as an error, leaving
 * the process, its heap and the builder usable.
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
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_msaweight.h"
#include "esl_sq.h"

#include "hmmer.h"

/* --- counting allocations, and failing one --- */
void *__real_malloc(size_t size);
void *__real_calloc(size_t n, size_t size);
void *__real_realloc(void *p, size_t size);
int   __real_esl_msaweight_PB_adv(const ESL_MSAWEIGHT_CFG *cfg, ESL_MSA *msa, ESL_MSAWEIGHT_DAT *dat);

static int  armed    = 0;  /* count (and perhaps fail) allocations */
static int  pb_only  = 0;  /* --sample: count only inside esl_msaweight_PB_adv() */
static int  in_pb    = 0;
static long nalloc   = 0;
static long fail_at  = 0;  /* which allocation fails, counting from 1; 0: none */
static int  injected = 0;  /* did it? */
static FILE *site_out = NULL; /* the child's report, to which the failed allocation's caller goes */

static int
next_fails(void)
{
  if (! armed || (pb_only && ! in_pb)) return 0;
  nalloc++;
  if (fail_at && nalloc == fail_at) { injected = 1; return 1; }
  return 0;
}
int main(int argc, char **argv);

/* The caller of the failed allocation, as an offset from main(), so that a crash after it can still
 * be traced: addr2line -f -i -e <driver> <address of main + offset>. */
static void
report_site(void *caller)
{
  if (site_out) { fprintf(site_out, "site %lx\n", (unsigned long) ((char *) caller - (char *) main)); fflush(site_out); }
}
void *__wrap_malloc(size_t size)           { if (next_fails()) { report_site(__builtin_return_address(0)); return NULL; } return __real_malloc(size); }
void *__wrap_calloc(size_t n, size_t size) { if (next_fails()) { report_site(__builtin_return_address(0)); return NULL; } return __real_calloc(n, size); }
void *__wrap_realloc(void *p, size_t size) { if (next_fails()) { report_site(__builtin_return_address(0)); return NULL; } return __real_realloc(p, size); }
int
__wrap_esl_msaweight_PB_adv(const ESL_MSAWEIGHT_CFG *cfg, ESL_MSA *msa, ESL_MSAWEIGHT_DAT *dat)
{
  int status;
  in_pb++;
  status = __real_esl_msaweight_PB_adv(cfg, msa, dat);
  in_pb--;
  return status;
}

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

/* --- the build --- */
static ESL_ALPHABET *abc;
static P7_BG        *bg;
static ESL_MSA      *msa;          /* named; copied for each build */
static ESL_SQ       *sq;           /* --single: the alignment's first sequence */
static int           single = 0;   /* --single */
static int           wgt;          /* p7_WGT_PB or p7_WGT_GSC */

/* A builder as duckdb-miint makes one: defaults, the weighting asked for, and with --single the
 * score system hmmbuild --singlemx loads. NULL if any step fails. */
static P7_BUILDER *
new_builder(void)
{
  P7_BUILDER *bld = p7_builder_Create(NULL, abc);
  if (bld == NULL) return NULL;
  bld->wgt_strategy = wgt;
  if (single && p7_builder_LoadScoreSystem(bld, abc->type == eslAMINO ? "BLOSUM62" : "DNA1",
                                           abc->type == eslAMINO ? 0.02 : 0.03125,
                                           abc->type == eslAMINO ? 0.4 : 0.75, bg) != eslOK)
    { p7_builder_Destroy(bld); return NULL; }
  return bld;
}

/* A copy of the alignment for one build, made before any injection: the builder weights it and
 * marks its fragments. NULL with --single. */
static ESL_MSA *
fresh_copy(void)
{
  ESL_MSA *copy;
  if (single) return NULL;
  if ((copy = esl_msa_Clone(msa)) == NULL) { fprintf(stderr, "out of memory\n"); _exit(3); }
  return copy;
}

/* One build: p7_Builder() on <copy>, which it destroys, or with --single p7_SingleBuilder(). */
static int
build(P7_BUILDER *bld, ESL_MSA *copy, P7_HMM **ret_hmm)
{
  int status;

  *ret_hmm = NULL;
  if (single) return p7_SingleBuilder(bld, sq, bg, ret_hmm, NULL, NULL, NULL);
  status = p7_Builder(bld, copy, bg, ret_hmm, NULL, NULL, NULL, NULL);
  esl_msa_Destroy(copy);
  return status;
}

static void
put_reals(FILE *f, const float *v, int n)
{
  int i;
  for (i = 0; i < n; i++) fprintf(f, " %a", v[i]);
  fputc('\n', f);
}

/* Every field a model file holds but the date, each real exactly. */
static char *
dump(const P7_HMM *hmm)
{
  char  *buf = NULL;
  size_t len = 0;
  FILE  *f   = open_memstream(&buf, &len);
  int    k, K = hmm->abc->K;

  fprintf(f, "%s|%s|%s|M=%d L=%d nseq=%d effn=%a cksum=%u flags=%u\n", hmm->name ? hmm->name : "(null)",
          hmm->acc ? hmm->acc : "-", hmm->desc ? hmm->desc : "-", hmm->M, hmm->max_length, hmm->nseq,
          hmm->eff_nseq, (unsigned) hmm->checksum, (unsigned) hmm->flags);
  put_reals(f, hmm->evparam, p7_NEVPARAM);
  put_reals(f, hmm->cutoff, p7_NCUTOFFS);
  put_reals(f, hmm->compo, K);
  fprintf(f, "%s\n", hmm->consensus ? hmm->consensus + 1 : "(null)");
  if (hmm->map) { for (k = 1; k <= hmm->M; k++) fprintf(f, " %d", hmm->map[k]); fputc('\n', f); }
  for (k = 0; k <= hmm->M; k++)
    {
      put_reals(f, hmm->t[k], p7H_NTRANSITIONS);
      put_reals(f, hmm->mat[k], K);
      put_reals(f, hmm->ins[k], K);
    }
  fclose(f);
  return buf;
}

enum stage { BUILD, CREATE, SCORE };

/* The child for injection <k> into <stage>: writes "call <status> <injected> <message>" to <out>
 * after the failing call, then "after SAME", "after DIFFERENT" or "after FAILED <status>" after
 * the build that follows. For CREATE the failing call is p7_builder_Create() and for SCORE
 * p7_builder_LoadScoreSystem() on a new builder, each status eslEMEM for a failure and eslOK
 * otherwise; the build after it uses a new builder.
 */
static void
child(long k, enum stage stage, const char *reference, FILE *out)
{
  P7_BUILDER *bld  = NULL;
  P7_HMM     *hmm  = NULL;
  ESL_MSA    *copy = NULL;
  char       *after;
  int         status;

  alarm(120);
  site_out = out;
  if (stage == BUILD)
    {
      if ((bld = new_builder()) == NULL || build(bld, fresh_copy(), &hmm) != eslOK) { fprintf(out, "setup failed\n"); fflush(out); _exit(3); }
      p7_hmm_Destroy(hmm);
      copy = fresh_copy();
    }
  if (stage == SCORE && (bld = p7_builder_Create(NULL, abc)) == NULL) { fprintf(out, "setup failed\n"); fflush(out); _exit(3); }

  exc_msg[0] = '\0';
  armed = 1; nalloc = 0; fail_at = k; injected = 0;
  if      (stage == BUILD)  status = build(bld, copy, &hmm);
  else if (stage == CREATE) status = ((bld = p7_builder_Create(NULL, abc)) == NULL ? eslEMEM : eslOK);
  else                      status = p7_builder_LoadScoreSystem(bld, abc->type == eslAMINO ? "BLOSUM62" : "DNA1",
                                                                abc->type == eslAMINO ? 0.02 : 0.03125,
                                                                abc->type == eslAMINO ? 0.4 : 0.75, bg);
  armed = 0;
  fprintf(out, "call %d %d %s\n", status, injected, exc_msg[0] ? exc_msg : "-");
  fflush(out);

  p7_hmm_Destroy(hmm); hmm = NULL;
  if (stage != BUILD) { p7_builder_Destroy(bld); bld = new_builder(); }
  if (bld == NULL)                          fprintf(out, "after FAILED %d\n", eslEMEM);
  else if ((status = build(bld, fresh_copy(), &hmm)) != eslOK) fprintf(out, "after FAILED %d\n", status);
  else
    {
      after = dump(hmm);
      fprintf(out, "after %s\n", strcmp(after, reference) == 0 ? "SAME" : "DIFFERENT");
    }
  fflush(out);
  _exit(0);
}

/* The allocations <stage> makes, as the child makes them, with none failed. */
static long
count(enum stage stage)
{
  P7_BUILDER *bld  = NULL;
  P7_HMM     *hmm  = NULL;
  ESL_MSA    *copy = NULL;
  int         status;

  if (stage == BUILD) { bld = new_builder(); build(bld, fresh_copy(), &hmm); p7_hmm_Destroy(hmm); hmm = NULL; copy = fresh_copy(); }
  if (stage == SCORE) bld = p7_builder_Create(NULL, abc);
  armed = 1; nalloc = 0; fail_at = 0;
  if      (stage == BUILD)  status = build(bld, copy, &hmm);
  else if (stage == CREATE) status = ((bld = p7_builder_Create(NULL, abc)) == NULL ? eslEMEM : eslOK);
  else                      status = p7_builder_LoadScoreSystem(bld, abc->type == eslAMINO ? "BLOSUM62" : "DNA1",
                                                                abc->type == eslAMINO ? 0.02 : 0.03125,
                                                                abc->type == eslAMINO ? 0.4 : 0.75, bg);
  armed = 0;
  if (status != eslOK) { fprintf(stderr, "stage %d failed with no injection: status %d\n", (int) stage, status); exit(3); }
  p7_hmm_Destroy(hmm);
  p7_builder_Destroy(bld);
  return nalloc;
}

int
main(int argc, char **argv)
{
  ESL_MSAFILE *afp    = NULL;
  ESL_MSA     *input  = NULL;
  P7_BUILDER  *bld;
  P7_HMM      *hmm    = NULL;
  char        *reference;
  long         nsample = 0, n[3], k, total = 0;
  int          npass = 0, nfail = 0, type, s, i;
  const char  *labels[3] = { "k", "create k", "score k" };

  if (argc >= 2 && strcmp(argv[1], "--single") == 0) { single = 1; argc--; argv++; }
  else if (argc >= 3 && strcmp(argv[1], "--sample") == 0) { nsample = atol(argv[2]); argc -= 2; argv += 2; }
  if (argc != 4 || (nsample < 0)) { fprintf(stderr, "usage: alloc_failure_build_check [--single | --sample <n>] <amino|dna|rna> <pb|gsc> <msafile>\n"); return 3; }
  if      (strcmp(argv[1], "amino") == 0) type = eslAMINO;
  else if (strcmp(argv[1], "dna")   == 0) type = eslDNA;
  else if (strcmp(argv[1], "rna")   == 0) type = eslRNA;
  else { fprintf(stderr, "no alphabet %s\n", argv[1]); return 3; }
  if      (strcmp(argv[2], "pb")  == 0) wgt = p7_WGT_PB;
  else if (strcmp(argv[2], "gsc") == 0) wgt = p7_WGT_GSC;
  else { fprintf(stderr, "no weighting %s\n", argv[2]); return 3; }
  esl_exception_SetHandler(record_exception);

  abc = esl_alphabet_Create(type);
  bg  = p7_bg_Create(abc);
  if (esl_msafile_Open(&abc, argv[3], NULL, eslMSAFILE_UNKNOWN, NULL, &afp) != eslOK ||
      esl_msafile_Read(afp, &input) != eslOK) { fprintf(stderr, "can't read an alignment from %s\n", argv[3]); return 3; }
  if (nsample > 0)
    {
      if ((msa = esl_msa_CreateDigital(abc, nsample, input->alen)) == NULL) { fprintf(stderr, "out of memory\n"); return 3; }
      for (i = 0; i < nsample; i++)
        {
          char name[32];
          snprintf(name, sizeof(name), "s%d", i);
          memcpy(msa->ax[i], input->ax[i % input->nseq], input->alen + 2);
          esl_msa_SetSeqName(msa, i, name, -1);
        }
      msa->nseq = nsample;
      esl_msa_Destroy(input);
      pb_only = 1;
    }
  else msa = input;
  esl_msa_SetName(msa, "model", -1);
  if (single && esl_sq_FetchFromMSA(msa, 0, &sq) != eslOK) { fprintf(stderr, "can't take the first sequence\n"); return 3; }

  if ((bld = new_builder()) == NULL || build(bld, fresh_copy(), &hmm) != eslOK) { fprintf(stderr, "a build failed with no injection: %s\n", bld ? bld->errbuf : "no builder"); return 3; }
  reference = dump(hmm);
  p7_hmm_Destroy(hmm);
  p7_builder_Destroy(bld);

  n[BUILD]  = count(BUILD);
  pb_only   = 0;                         /* the builder's own allocations are few: fail them all */
  n[CREATE] = count(CREATE);
  n[SCORE]  = single ? count(SCORE) : 0;
  pb_only   = (nsample > 0);
  printf("# %s, %d sequences of %" PRId64 " columns, %s weights%s: failing each of the %ld allocations of the build%s,\n"
         "# then of the %ld of p7_builder_Create()%s\n",
         argv[3], msa->nseq, msa->alen, argv[2], single ? ", --single" : "", n[BUILD],
         pb_only ? " made in esl_msaweight_PB_adv()" : "", n[CREATE], single ? " and of p7_builder_LoadScoreSystem()" : "");

  for (s = BUILD; s <= SCORE; s++)
    for (k = 1; k <= n[s]; k++)
      {
        char  line[1024], msg[600] = "-", after[1024] = "", where[40] = "";
        unsigned long off;
        int   fd[2], cstatus = 0, cinjected = 0, have_call = 0, ws;
        FILE *in;
        pid_t pid;
        const char *okname = (s == CREATE) ? "a builder" : "eslOK";

        total++;
        pb_only = (s == BUILD && nsample > 0);
        if (pipe(fd) != 0) { perror("pipe"); return 3; }
        fflush(stdout); fflush(stderr);
        if ((pid = fork()) < 0) { perror("fork"); return 3; }
        if (pid == 0)
          {
            FILE *out;
            close(fd[0]);
            if ((out = fdopen(fd[1], "w")) == NULL) _exit(4);
            child(k, (enum stage) s, reference, out);
          }
        close(fd[1]);
        in = fdopen(fd[0], "r");
        while (fgets(line, sizeof(line), in))
          {
            line[strcspn(line, "\n")] = '\0';
            if (sscanf(line, "site %lx", &off) == 1) snprintf(where, sizeof(where), "\tmain+0x%lx", off);
            else if (sscanf(line, "call %d %d %599[^\n]", &cstatus, &cinjected, msg) >= 2) have_call = 1;
            else if (strncmp(line, "after ", 6) == 0) snprintf(after, sizeof(after), "%s", line + 6);
            else if (strcmp(line, "setup failed") == 0) { fprintf(stderr, "%s=%ld: the setup failed with no injection\n", labels[s], k); return 3; }
          }
        fclose(in);
        waitpid(pid, &ws, 0);

        if (! have_call)
          {
            if (WIFSIGNALED(ws) && WTERMSIG(ws) == SIGALRM) printf("%s=%ld\tFAIL\thung in the failing call%s\n", labels[s], k, where);
            else if (WIFSIGNALED(ws))                       printf("%s=%ld\tFAIL\tcrashed in the failing call (%s)%s\n", labels[s], k, strsignal(WTERMSIG(ws)), where);
            else                                            printf("%s=%ld\tFAIL\tdied in the failing call (exit %d)%s\n", labels[s], k, WEXITSTATUS(ws), where);
            nfail++;
            continue;
          }
        if (! cinjected)        { printf("%s=%ld\tFAIL\tthe failing call made fewer than %ld allocations; returned %d\t%s%s\n", labels[s], k, k, cstatus, msg, where); nfail++; continue; }
        if (cstatus == eslOK)   { printf("%s=%ld\tFAIL\treturned %s after the failed allocation\t%s%s\n", labels[s], k, okname, msg, where); nfail++; continue; }
        if (cstatus != eslEMEM) { printf("%s=%ld\tFAIL\treturned %d, not eslEMEM\t%s%s\n", labels[s], k, cstatus, msg, where); nfail++; continue; }
        if (after[0] == '\0')
          {
            if (WIFSIGNALED(ws) && WTERMSIG(ws) == SIGALRM) printf("%s=%ld\tFAIL\treturned eslEMEM, then hung building again\t%s%s\n", labels[s], k, msg, where);
            else if (WIFSIGNALED(ws))                       printf("%s=%ld\tFAIL\treturned eslEMEM, then crashed building again (%s)\t%s%s\n", labels[s], k, strsignal(WTERMSIG(ws)), msg, where);
            else                                            printf("%s=%ld\tFAIL\treturned eslEMEM, then died building again (exit %d)\t%s%s\n", labels[s], k, WEXITSTATUS(ws), msg, where);
            nfail++;
            continue;
          }
        if (strcmp(after, "SAME") != 0) { printf("%s=%ld\tFAIL\treturned eslEMEM; the build after it: %s\t%s%s\n", labels[s], k, after, msg, where); nfail++; continue; }
        printf("%s=%ld\tpass\treturned eslEMEM; the build after it: SAME\t%s%s\n", labels[s], k, msg, where);
        npass++;
      }

  printf("# %ld injections: %d passed, %d failed\n", total, npass, nfail);
  return nfail ? 1 : 0;
}
