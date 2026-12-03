/* oracle_hmmsearch: HMMER's search pipeline, as hmmsearch runs it, printing every column of
 * duckdb-miint's search_sequences_hmmsearch at full precision. Its tests' expected values come
 * from here.
 *
 * Usage: oracle_hmmsearch [hmmsearch's pipeline options] <hmmfile> <seqfile>
 *   e.g. oracle_hmmsearch --cut_ga fn3.hmm 7LESS_DROME.fa > fn3.cut_ga.tsv
 * Build: see miint/README.md, "Building the parity oracle".
 *
 * The options are hmmsearch's own rows (src/hmmsearch.c:69-70 and :74-97 at 48d51620: the ones
 * p7_pipeline_Create() reads, which include the output options --acc and --noali), so
 * parsing, ranges, exclusions and defaults are the CLI's, and they reach the pipeline as they do in
 * the CLI, through p7_pipeline_Create(go, ...). The loop is hmmsearch's serial_loop(); after it,
 * p7_tophits_SortBySortkey() and p7_tophits_Threshold(), as in the CLI.
 *
 * One difference from the CLI, the one search_sequences_hmmsearch makes: unless -Z is
 * given, Z is set before the search to the number of sequences in <seqfile>, with Z_setby
 * p7_ZSETBY_OPTION, instead of growing as targets are read. The reported rows and their values are
 * the CLI's either way; only unreported hits differ, and none is printed.
 *
 * Output, to stdout: a header line, then one TSV row per domain of each reported sequence, every
 * domain HMMER defined, bug-h74 duplicates included and flagged. Columns, in order:
 *   hmm_name hmm_accession read_id sequence_bit_score sequence_bias sequence_log_pvalue
 *   sequence_pvalue sequence_evalue sequence_included domain_count domain_index domain_bit_score
 *   domain_bias domain_log_pvalue domain_pvalue domain_i_evalue domain_mean_posterior hmm_start
 *   hmm_stop position stop_position envelope_position envelope_stop_position
 * then, for checking against the CLI and deriving HMMER's own flags:
 *   hmmer_domain_reported hmmer_domain_included domain_c_evalue duplicate_domain sequence_length
 *   hmm_length z domain_z
 * Intervals are 1-based and half-open (stops are HMMER's + 1). hmm_accession is empty when the
 * model has none. Booleans are 0/1. Reals print with %.17g, so each double (and each float, promoted)
 * reads back exactly. Errors go to stderr, with exit 1.
 */
#include "p7_config.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_sq.h"
#include "esl_sqio.h"

#include "hmmer.h"

/* src/hmmsearch.c:46-50 */
#define REPOPTS     "-E,-T,--cut_ga,--cut_nc,--cut_tc"
#define DOMREPOPTS  "--domE,--domT,--cut_ga,--cut_nc,--cut_tc"
#define INCOPTS     "--incE,--incT,--cut_ga,--cut_nc,--cut_tc"
#define INCDOMOPTS  "--incdomE,--incdomT,--cut_ga,--cut_nc,--cut_tc"
#define THRESHOPTS  "-E,-T,--domE,--domT,--incE,--incT,--incdomE,--incdomT,--cut_ga,--cut_nc,--cut_tc"

/* src/hmmsearch.c:62, :69-70 and :74-97, verbatim. p7_pipeline_Create() reads every option but -h;
 * Easel exits the process (esl_fatal) if it asks for one the table lacks. */
static ESL_OPTIONS options[] = {
  { "-h",           eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL,  NULL,            "show brief help on version and usage",                         1 },
  { "--acc",        eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL,  NULL,            "prefer accessions over names in output",                       2 },
  { "--noali",      eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL,  NULL,            "don't output alignments, so output is smaller",                2 },
  { "-E",           eslARG_REAL,  "10.0", NULL, "x>0",   NULL,  NULL,  REPOPTS,         "report sequences <= this E-value threshold in output",         4 },
  { "-T",           eslARG_REAL,   FALSE, NULL, NULL,    NULL,  NULL,  REPOPTS,         "report sequences >= this score threshold in output",           4 },
  { "--domE",       eslARG_REAL,  "10.0", NULL, "x>0",   NULL,  NULL,  DOMREPOPTS,      "report domains <= this E-value threshold in output",           4 },
  { "--domT",       eslARG_REAL,   FALSE, NULL, NULL,    NULL,  NULL,  DOMREPOPTS,      "report domains >= this score cutoff in output",                4 },
  { "--incE",       eslARG_REAL,  "0.01", NULL, "x>0",   NULL,  NULL,  INCOPTS,         "consider sequences <= this E-value threshold as significant",  5 },
  { "--incT",       eslARG_REAL,   FALSE, NULL, NULL,    NULL,  NULL,  INCOPTS,         "consider sequences >= this score threshold as significant",    5 },
  { "--incdomE",    eslARG_REAL,  "0.01", NULL, "x>0",   NULL,  NULL,  INCDOMOPTS,      "consider domains <= this E-value threshold as significant",    5 },
  { "--incdomT",    eslARG_REAL,   FALSE, NULL, NULL,    NULL,  NULL,  INCDOMOPTS,      "consider domains >= this score threshold as significant",      5 },
  { "--cut_ga",     eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL,  THRESHOPTS,      "use profile's GA gathering cutoffs to set all thresholding",   6 },
  { "--cut_nc",     eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL,  THRESHOPTS,      "use profile's NC noise cutoffs to set all thresholding",       6 },
  { "--cut_tc",     eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL,  THRESHOPTS,      "use profile's TC trusted cutoffs to set all thresholding",     6 },
  { "--max",        eslARG_NONE,   FALSE, NULL, NULL,    NULL,  NULL, "--F1,--F2,--F3", "Turn all heuristic filters off (less speed, more power)",      7 },
  { "--F1",         eslARG_REAL,  "0.02", NULL, NULL,    NULL,  NULL, "--max",          "Stage 1 (MSV) threshold: promote hits w/ P <= F1",             7 },
  { "--F2",         eslARG_REAL,  "1e-3", NULL, NULL,    NULL,  NULL, "--max",          "Stage 2 (Vit) threshold: promote hits w/ P <= F2",             7 },
  { "--F3",         eslARG_REAL,  "1e-5", NULL, NULL,    NULL,  NULL, "--max",          "Stage 3 (Fwd) threshold: promote hits w/ P <= F3",             7 },
  { "--nobias",     eslARG_NONE,   NULL,  NULL, NULL,    NULL,  NULL, "--max",          "turn off composition bias filter",                             7 },
  { "--nonull2",    eslARG_NONE,   NULL,  NULL, NULL,    NULL,  NULL,  NULL,            "turn off biased composition score corrections",               12 },
  { "-Z",           eslARG_REAL,   FALSE, NULL, "x>0",   NULL,  NULL,  NULL,            "set # of comparisons done, for E-value calculation",          12 },
  { "--domZ",       eslARG_REAL,   FALSE, NULL, "x>0",   NULL,  NULL,  NULL,            "set # of significant seqs, for domain E-value calculation",   12 },
  { "--seed",       eslARG_INT,    "42",  NULL, "n>=0",  NULL,  NULL,  NULL,            "set RNG seed to <n> (if 0: one-time arbitrary seed)",         12 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};

static void
die(const char *msg, const char *detail)
{
  fprintf(stderr, "oracle_hmmsearch: %s%s%s\n", msg, detail ? ": " : "", detail ? detail : "");
  exit(1);
}

/* The number of sequences in <seqfile>: Z, as hmmsearch counts targets. */
static int64_t
count_sequences(const char *seqfile)
{
  ESL_SQFILE *sqfp = NULL;
  ESL_SQ     *sq   = esl_sq_Create();
  int64_t     n    = 0;
  int         status;

  if (esl_sqfile_Open(seqfile, eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK) die("can't open sequence file", seqfile);
  while ((status = esl_sqio_ReadInfo(sqfp, sq)) == eslOK) { n++; esl_sq_Reuse(sq); }
  if (status != eslEOF) die("sequence file parse failed", esl_sqfile_GetErrorBuf(sqfp));
  esl_sq_Destroy(sq);
  esl_sqfile_Close(sqfp);
  return n;
}

static void
print_header(void)
{
  printf("hmm_name\thmm_accession\tread_id\tsequence_bit_score\tsequence_bias\tsequence_log_pvalue\t"
         "sequence_pvalue\tsequence_evalue\tsequence_included\tdomain_count\tdomain_index\tdomain_bit_score\t"
         "domain_bias\tdomain_log_pvalue\tdomain_pvalue\tdomain_i_evalue\tdomain_mean_posterior\thmm_start\t"
         "hmm_stop\tposition\tstop_position\tenvelope_position\tenvelope_stop_position\t"
         "hmmer_domain_reported\thmmer_domain_included\tdomain_c_evalue\tduplicate_domain\tsequence_length\t"
         "hmm_length\tz\tdomain_z\n");
}

static void
print_hits(const P7_HMM *hmm, const P7_TOPHITS *th, const P7_PIPELINE *pli)
{
  int h, d;

  for (h = 0; h < th->N; h++)
    {
      const P7_HIT *hit = th->hit[h];
      if (! (hit->flags & p7_IS_REPORTED)) continue;
      for (d = 0; d < hit->ndom; d++)
        {
          const P7_DOMAIN *dom = &(hit->dcl[d]);
          printf("%s\t%s\t%s\t", hmm->name, hmm->acc ? hmm->acc : "", hit->name);
          printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%d\t",
                 (double) hit->score,
                 (double) (hit->pre_score - hit->score),             /* as p7_tophits_TabularDomains() */
                 hit->lnP, exp(hit->lnP), exp(hit->lnP) * pli->Z,
                 (hit->flags & p7_IS_INCLUDED) ? 1 : 0);
          printf("%d\t%d\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t",
                 hit->ndom, d + 1,
                 (double) dom->bitscore,
                 (double) (dom->dombias * eslCONST_LOG2R),           /* nats to bits, as the CLI */
                 dom->lnP, exp(dom->lnP), exp(dom->lnP) * pli->Z,
                 (dom->oasc / (1.0 + fabs((float) (dom->jenv - dom->ienv)))));
          printf("%d\t%d\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t",
                 dom->ad->hmmfrom, dom->ad->hmmto + 1,
                 dom->ad->sqfrom, dom->ad->sqto + 1,
                 dom->ienv, dom->jenv + 1);
          printf("%d\t%d\t%.17g\t%d\t%" PRId64 "\t%d\t%.17g\t%.17g\n",
                 dom->is_reported ? 1 : 0, dom->is_included ? 1 : 0,
                 exp(dom->lnP) * pli->domZ,
                 p7_hit_IsDuplicateDomain(hit, d) ? 1 : 0,
                 dom->ad->L, dom->ad->M, pli->Z, pli->domZ);
        }
    }
}

int
main(int argc, char **argv)
{
  ESL_GETOPTS  *go      = esl_getopts_Create(options);
  ESL_ALPHABET *abc     = NULL;
  P7_HMMFILE   *hfp     = NULL;
  ESL_SQFILE   *sqfp    = NULL;
  P7_HMM       *hmm     = NULL;
  P7_BG        *bg      = NULL;
  char          errbuf[eslERRBUFSIZE];
  const char   *hmmfile, *seqfile;
  int64_t       nseq;
  int           status, pstatus;

  p7_FLogsumInit();   /* as hmmsearch's main() (and duckdb-miint at load); impl_Init() is left out, as in
                       * duckdb-miint: in the fork it sets nothing (FTZ/DAZ stay off) */
  if (esl_opt_ProcessCmdline(go, argc, argv) != eslOK || esl_opt_VerifyConfig(go) != eslOK)
    die("failed to parse command line", go->errbuf);
  if (esl_opt_GetBoolean(go, "-h") || esl_opt_ArgNumber(go) != 2)
    die("usage: oracle_hmmsearch [hmmsearch's pipeline options] <hmmfile> <seqfile>", NULL);
  hmmfile = esl_opt_GetArg(go, 1);
  seqfile = esl_opt_GetArg(go, 2);

  nseq = count_sequences(seqfile);
  if (p7_hmmfile_Open(hmmfile, NULL, &hfp, errbuf) != eslOK) die("can't open HMM file", errbuf);
  if (esl_sqfile_Open(seqfile, eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK) die("can't open sequence file", seqfile);
  print_header();

  while ((status = p7_hmmfile_Read(hfp, &abc, &hmm)) == eslOK)
    {
      P7_PROFILE  *gm   = NULL;
      P7_OPROFILE *om   = NULL;
      P7_TOPHITS  *th   = NULL;
      P7_PIPELINE *pli  = NULL;
      ESL_SQ      *dbsq = NULL;

      if (bg == NULL)
        {
          if ((bg = p7_bg_Create(abc)) == NULL) die("p7_bg_Create failed", NULL);
          if (esl_sqfile_SetDigital(sqfp, abc) != eslOK) die("can't set the sequence file digital", NULL);
        }
      gm = p7_profile_Create(hmm->M, abc);
      om = p7_oprofile_Create(hmm->M, abc);
      p7_ProfileConfig(hmm, bg, gm, 100, p7_LOCAL);        /* as hmmsearch.c:930-933 */
      p7_oprofile_Convert(gm, om);

      th  = p7_tophits_Create();
      pli = p7_pipeline_Create(go, hmm->M, 100, FALSE, p7_SEARCH_SEQS);
      if (! esl_opt_IsOn(go, "-Z")) { pli->Z = (double) nseq; pli->Z_setby = p7_ZSETBY_OPTION; }
      if ((status = p7_pli_NewModel(pli, om, bg)) != eslOK) die("p7_pli_NewModel failed", pli->errbuf);

      if (esl_sqfile_Position(sqfp, 0) != eslOK) die("can't rewind the sequence file", NULL);
      dbsq = esl_sq_CreateDigital(abc);
      while ((status = esl_sqio_Read(sqfp, dbsq)) == eslOK)   /* serial_loop(), hmmsearch.c */
        {
          p7_pli_NewSeq(pli, dbsq);
          p7_bg_SetLength(bg, dbsq->n);
          p7_oprofile_ReconfigLength(om, dbsq->n);
          if ((pstatus = p7_Pipeline(pli, om, bg, dbsq, NULL, th)) != eslOK) die("p7_Pipeline failed", pli->errbuf);
          esl_sq_Reuse(dbsq);
          p7_pipeline_Reuse(pli);
        }
      if (status != eslEOF) die("sequence file parse failed", esl_sqfile_GetErrorBuf(sqfp));

      p7_tophits_SortBySortkey(th);
      p7_tophits_Threshold(th, pli);
      print_hits(hmm, th, pli);

      esl_sq_Destroy(dbsq);
      p7_pipeline_Destroy(pli);
      p7_tophits_Destroy(th);
      p7_oprofile_Destroy(om);
      p7_profile_Destroy(gm);
      p7_hmm_Destroy(hmm);
      hmm = NULL;
    }
  if (status != eslEOF) die("HMM file read failed", hfp->errbuf);

  p7_bg_Destroy(bg);
  esl_sqfile_Close(sqfp);
  p7_hmmfile_Close(hfp);
  esl_alphabet_Destroy(abc);
  esl_getopts_Destroy(go);
  return 0;
}
