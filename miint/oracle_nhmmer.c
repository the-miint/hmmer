/* oracle_nhmmer: nhmmer's search of a sequence file, as `nhmmer --cpu 0` runs it, printing every
 * column of duckdb-miint's search_sequences_nhmmer at full precision. Its tests' expected values
 * come from here.
 *
 * Usage: oracle_nhmmer [nhmmer's search options] <hmmfile> <seqfile>
 *   e.g. oracle_nhmmer --block_length 50000 MADE1.hmm dna_target.fa > MADE1.tsv
 * Build: see miint/README.md, "Building the parity oracle".
 *
 * The options are nhmmer's own rows (src/nhmmer.c:82-173 at daed0cb2): the search options, the
 * ones p7_pipeline_Create() reads (with the output options --acc and --noali, and the hidden
 * --B1 to --B3 and the unused --dom* rows nhmmer keeps for it), and --block_length, --watson and
 * --crick. So parsing, ranges, exclusions and defaults are the CLI's, and they reach the pipeline
 * as they do in the CLI, through p7_pipeline_Create(go, ...). The rest follows nhmmer's
 * serial_master() and serial_loop() for an HMM file against a sequence file:
 *   - each model's MAXL, computed with p7_Builder_MaxLength() when the file gives none;
 *   - the pipeline's F1 0.02 unless --F1 is given, the strands, the block length (262144 unless
 *     --block_length is given);
 *   - each target read in windows of the block length, each after the first with MAXL residues of
 *     the previous one as context, the top strand searched, then the reverse complement;
 *   - N: 1000000 * -Z, doubled when both strands are searched, or else the residues searched;
 *   - p7_tophits_ComputeNhmmerEvalues(N, MAXL), SortBySeqidxAndAlipos(), the targets' lengths,
 *     RemoveDuplicates(), SortBySortkey(), Threshold().
 * impl_Init() is left out, as in oracle_hmmsearch: in the fork it sets nothing.
 *
 * One difference from nhmmer: each profile is settled before its search (settle(), below), as
 * duckdb-miint's search settles it, unless --nonull2 is given. nhmmer's profile carries state from
 * one window to the next: to define a domain, the pipeline rescales the profile's Forward emissions
 * to the domain's composition and then reverts them, recomputing them from the emission
 * probabilities it took at the start of its call (p7_domaindef.c, reparameterize_model()). The
 * round trip moves a few emissions by an ULP or two, once, and then leaves them. So nhmmer searches
 * a model's windows up to its first domain definition with the profile as built, and the rest with
 * the other, and a hit's last bits depend on which windows came before it. duckdb-miint searches
 * blocks in any order, so it searches every window with the settled profile, and so does this
 * oracle. Its rows differ from nhmmer --cpu 0's at full precision only in the call in which nhmmer
 * first defines a domain, and agree at the precision nhmmer prints.
 *
 * Output, to stdout: a header line, then one TSV row per reported hit. Columns, in order:
 *   hmm_name hmm_accession read_id bit_score bias log_pvalue pvalue evalue included
 *   mean_posterior hmm_start hmm_stop position stop_position envelope_position
 *   envelope_stop_position strand
 * then, for checking against the CLI:
 *   sequence_length hmm_length n_residues window_length
 * log_pvalue is the hit's natural-log P-value before ComputeNhmmerEvalues() adds log(N/W) to it;
 * evalue is exp() of the sum, as --tblout prints it. bias is in bits, as --tblout prints it.
 * Intervals are 1-based and half-open on the top strand (stops are HMMER's + 1), whatever the
 * hit's strand; strand is '+' when the alignment runs forward (iali < jali), as --tblout decides.
 * hmm_accession is empty when the model has none. included is 0/1. Reals print with %.17g, so each
 * double (and each float, promoted) reads back exactly. Errors go to stderr, with exit 1.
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

/* src/nhmmer.c:31 */
#define NHMMER_MAX_RESIDUE_COUNT (1024 * 256)

/* src/nhmmer.c:69-73 */
#define REPOPTS     "-E,-T,--cut_ga,--cut_nc,--cut_tc"
#define DOMREPOPTS  "--domE,--domT,--cut_ga,--cut_nc,--cut_tc"
#define INCOPTS     "--incE,--incT,--cut_ga,--cut_nc,--cut_tc"
#define INCDOMOPTS  "--incdomE,--incdomT,--cut_ga,--cut_nc,--cut_tc"
#define THRESHOPTS  "-E,-T,--domE,--domT,--incE,--incT,--incdomE,--incdomT,--cut_ga,--cut_nc,--cut_tc"

/* src/nhmmer.c:82, :90-91, :101-115, :137-139, :142-144, :160-162 and :169-173, verbatim.
 * p7_pipeline_Create() reads every option but -h, --block_length, --watson and --crick; Easel
 * exits the process (esl_fatal) if it asks for one the table lacks. */
static ESL_OPTIONS options[] = {
  { "-h",           eslARG_NONE,        FALSE, NULL, NULL,    NULL,  NULL,  NULL,             "show brief help on version and usage",                         1 },
  { "--acc",        eslARG_NONE,        FALSE, NULL, NULL,    NULL,  NULL,  NULL,            "prefer accessions over names in output",                       2 },
  { "--noali",      eslARG_NONE,        FALSE, NULL, NULL,    NULL,  NULL,  NULL,            "don't output alignments, so output is smaller",                2 },
  { "-E",           eslARG_REAL,       "10.0", NULL, "x>0",   NULL,  NULL,  REPOPTS,         "report sequences <= this E-value threshold in output",         4 },
  { "-T",           eslARG_REAL,        FALSE, NULL, NULL,    NULL,  NULL,  REPOPTS,         "report sequences >= this score threshold in output",           4 },
  { "--incE",       eslARG_REAL,       "0.01", NULL, "x>0",   NULL,  NULL,  INCOPTS,         "consider sequences <= this E-value threshold as significant",  5 },
  { "--incT",       eslARG_REAL,        FALSE, NULL, NULL,    NULL,  NULL,  INCOPTS,         "consider sequences >= this score threshold as significant",    5 },
  { "--cut_ga",     eslARG_NONE,        FALSE, NULL, NULL,    NULL,  NULL,  THRESHOPTS,      "use profile's GA gathering cutoffs to set all thresholding",   6 },
  { "--cut_nc",     eslARG_NONE,        FALSE, NULL, NULL,    NULL,  NULL,  THRESHOPTS,      "use profile's NC noise cutoffs to set all thresholding",       6 },
  { "--cut_tc",     eslARG_NONE,        FALSE, NULL, NULL,    NULL,  NULL,  THRESHOPTS,      "use profile's TC trusted cutoffs to set all thresholding",     6 },
  { "--max",        eslARG_NONE,        FALSE,      NULL, NULL,    NULL,  NULL, "--F1,--F2,--F3", "Turn all heuristic filters off (less speed, more power)",      7 },
  { "--F1",         eslARG_REAL, /*set below*/NULL, NULL, NULL,    NULL,  NULL, "--max",          "Stage 1 (SSV) threshold: promote hits w/ P <= F1",             7 },
  { "--F2",         eslARG_REAL,       "3e-3",      NULL, NULL,    NULL,  NULL, "--max",          "Stage 2 (Vit) threshold: promote hits w/ P <= F2",             7 },
  { "--F3",         eslARG_REAL,       "3e-5",      NULL, NULL,    NULL,  NULL, "--max",          "Stage 3 (Fwd) threshold: promote hits w/ P <= F3",             7 },
  { "--nobias",     eslARG_NONE,         NULL,      NULL, NULL,    NULL,  NULL, "--max",          "turn off composition bias filter",                             7 },
  { "--nonull2",    eslARG_NONE,         NULL, NULL, NULL,    NULL,  NULL,           NULL,     "turn off biased composition score corrections",                 12 },
  { "-Z",           eslARG_REAL,        FALSE, NULL, "x>0",   NULL,  NULL,           NULL,     "set database size (Megabases) to <x> for E-value calculations", 12 },
  { "--seed",       eslARG_INT,          "42", NULL, "n>=0",  NULL,  NULL,           NULL,     "set RNG seed to <n> (if 0: one-time arbitrary seed)",           12 },
  { "--block_length", eslARG_INT,        NULL, NULL, "n>=50000", NULL, NULL,         NULL,     "length of blocks read from target database (threaded) ",        12 },
  { "--watson",     eslARG_NONE,         NULL, NULL, NULL,    NULL,  NULL,       "--crick",    "only search the top strand",                                    12 },
  { "--crick",      eslARG_NONE,         NULL, NULL, NULL,    NULL,  NULL,       "--watson",   "only search the bottom strand",                                 12 },
  { "--B1",         eslARG_INT,         "110", NULL, NULL,    NULL,  NULL, "--max,--nobias", "window length for biased-composition modifier (SSV)",          99 },
  { "--B2",         eslARG_INT,         "240", NULL, NULL,    NULL,  NULL, "--max,--nobias", "window length for biased-composition modifier (Vit)",          99 },
  { "--B3",         eslARG_INT,        "1000", NULL, NULL,    NULL,  NULL, "--max,--nobias", "window length for biased-composition modifier (Fwd)",          99 },
  { "--domZ",       eslARG_REAL,        FALSE, NULL, "x>0",   NULL,  NULL,  NULL,            "Not used",   99 },
  { "--domE",       eslARG_REAL,       "10.0", NULL, "x>0",   NULL,  NULL,  DOMREPOPTS,      "Not used",   99 },
  { "--domT",       eslARG_REAL,        FALSE, NULL, NULL,    NULL,  NULL,  DOMREPOPTS,      "Not used",   99 },
  { "--incdomE",    eslARG_REAL,       "0.01", NULL, "x>0",   NULL,  NULL,  INCDOMOPTS,      "Not used",   99 },
  { "--incdomT",    eslARG_REAL,        FALSE, NULL, NULL,    NULL,  NULL,  INCDOMOPTS,      "Not used",   99 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};

static void
die(const char *msg, const char *detail)
{
  fprintf(stderr, "oracle_nhmmer: %s%s%s\n", msg, detail ? ": " : "", detail ? detail : "");
  exit(1);
}

/* Each target's length, by its index (nhmmer's id_length list, src/nhmmer.c:1750-1815). */
typedef struct {
  int64_t *L;
  int      n, nalloc;
} LENGTHS;

static void
set_length(LENGTHS *lens, int idx, int64_t L)
{
  if (idx >= lens->nalloc)
    {
      lens->nalloc = ESL_MAX(2 * lens->nalloc, idx + 1);
      if ((lens->L = realloc(lens->L, sizeof(int64_t) * lens->nalloc)) == NULL) die("out of memory", NULL);
    }
  lens->L[idx] = L;
  if (idx >= lens->n) lens->n = idx + 1;
}

/* src/nhmmer.c:1330-1388, serial_loop(), for one model: the windows of each target, searched on
 * the strands asked for. */
static int
search_targets(P7_PIPELINE *pli, P7_OPROFILE *om, P7_SCOREDATA *scoredata, P7_BG *bg, P7_TOPHITS *th,
               ESL_SQFILE *dbfp, LENGTHS *lens)
{
  ESL_SQ *dbsq        = esl_sq_CreateDigital(om->abc);
  ESL_SQ *dbsq_revcmp = NULL;
  int     wstatus;
  int     seq_id      = 0;

  if (dbsq->abc->complement) dbsq_revcmp = esl_sq_CreateDigital(om->abc);

  wstatus = esl_sqio_ReadWindow(dbfp, 0, pli->block_length, dbsq);
  while (wstatus == eslOK)
    {
      dbsq->idx = seq_id;
      p7_pli_NewSeq(pli, dbsq);

      if (pli->strands != p7_STRAND_BOTTOMONLY)
        {
          pli->nres -= dbsq->C;   /* the overlap with the previous window */
          if (p7_Pipeline_LongTarget(pli, om, scoredata, bg, th, pli->nseqs, dbsq, p7_NOCOMPLEMENT, NULL, NULL, NULL) != eslOK)
            die("p7_Pipeline_LongTarget failed", pli->errbuf);
          p7_pipeline_Reuse(pli);
        }
      else pli->nres -= dbsq->n;

      if (pli->strands != p7_STRAND_TOPONLY && dbsq->abc->complement != NULL)
        {
          esl_sq_Copy(dbsq, dbsq_revcmp);
          esl_sq_ReverseComplement(dbsq_revcmp);
          if (p7_Pipeline_LongTarget(pli, om, scoredata, bg, th, pli->nseqs, dbsq_revcmp, p7_COMPLEMENT, NULL, NULL, NULL) != eslOK)
            die("p7_Pipeline_LongTarget failed", pli->errbuf);
          p7_pipeline_Reuse(pli);
          pli->nres += dbsq_revcmp->W;
        }

      wstatus = esl_sqio_ReadWindow(dbfp, om->max_length, pli->block_length, dbsq);
      if (wstatus == eslEOD)   /* the target is done: on to the next */
        {
          set_length(lens, dbsq->idx, dbsq->L);
          pli->nseqs++;
          esl_sq_Reuse(dbsq);
          wstatus = esl_sqio_ReadWindow(dbfp, 0, pli->block_length, dbsq);
          seq_id++;
        }
    }

  esl_sq_Destroy(dbsq);
  if (dbsq_revcmp) esl_sq_Destroy(dbsq_revcmp);
  return wstatus;
}

/* The reverts settle() tries before it gives up; every Rfam 15.1 model settles within two. */
#define MAX_SETTLE_ROUNDS 10

/* Puts <om>'s Forward emissions into the state the long-target pipeline's reverts leave them in:
 * reverts as reparameterize_model() reverts (A = p7_oprofile_GetFwdEmissionArray() into a zeroed
 * array, as the pipeline zeroes its own, then p7_oprofile_UpdateFwdEmissionScores()), with <bg>
 * holding the background the search's holds, until a revert changes nothing. */
static void
settle(P7_OPROFILE *om, P7_BG *bg)
{
  size_t  cells     = (size_t) om->abc->Kp * (om->M + 1);
  float  *emissions = calloc(cells, sizeof(float));
  float  *next      = malloc(cells * sizeof(float));
  float  *scores    = malloc(sizeof(float) * om->abc->Kp * 4);
  float  *swap;
  int     round;

  if (emissions == NULL || next == NULL || scores == NULL) die("out of memory", NULL);
  p7_oprofile_GetFwdEmissionArray(om, bg, emissions);
  for (round = 1; ; round++)
    {
      p7_oprofile_UpdateFwdEmissionScores(om, bg, emissions, scores);
      memset(next, 0, cells * sizeof(float));
      p7_oprofile_GetFwdEmissionArray(om, bg, next);
      if (memcmp(next, emissions, cells * sizeof(float)) == 0) break;
      if (round == MAX_SETTLE_ROUNDS) die("the profile doesn't settle", om->name);
      swap = emissions; emissions = next; next = swap;
    }
  free(emissions);
  free(next);
  free(scores);
}

static void
print_header(void)
{
  printf("hmm_name\thmm_accession\tread_id\tbit_score\tbias\tlog_pvalue\tpvalue\tevalue\tincluded\t"
         "mean_posterior\thmm_start\thmm_stop\tposition\tstop_position\tenvelope_position\t"
         "envelope_stop_position\tstrand\tsequence_length\thmm_length\tn_residues\twindow_length\n");
}

/* <log_pvalue>: each hit's lnP before ComputeNhmmerEvalues(), by its index in th->unsrt. */
static void
print_hits(const P7_HMM *hmm, const P7_TOPHITS *th, const double *log_pvalue, int64_t N, int W)
{
  int h;

  for (h = 0; h < th->N; h++)
    {
      const P7_HIT    *hit = th->hit[h];
      const P7_DOMAIN *dom;
      double           lnP;
      int              fwd;

      if (! (hit->flags & p7_IS_REPORTED)) continue;
      dom = &(hit->dcl[hit->best_domain]);   /* as --tblout */
      lnP = log_pvalue[hit - th->unsrt];
      fwd = (dom->iali < dom->jali);
      printf("%s\t%s\t%s\t", hmm->name, hmm->acc ? hmm->acc : "", hit->name);
      printf("%.17g\t%.17g\t%.17g\t%.17g\t%.17g\t%d\t",
             (double) hit->score,
             (double) (dom->dombias * eslCONST_LOG2R),     /* nats to bits, as --tblout */
             lnP, exp(lnP), exp(hit->lnP),
             (hit->flags & p7_IS_INCLUDED) ? 1 : 0);
      printf("%.17g\t", (dom->oasc / (1.0 + fabs((float) (dom->jenv - dom->ienv)))));   /* as nhmmer's acc */
      printf("%d\t%d\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t%" PRId64 "\t%c\t",
             dom->ad->hmmfrom, dom->ad->hmmto + 1,
             ESL_MIN(dom->iali, dom->jali), ESL_MAX(dom->iali, dom->jali) + 1,
             ESL_MIN(dom->ienv, dom->jenv), ESL_MAX(dom->ienv, dom->jenv) + 1,
             fwd ? '+' : '-');
      printf("%" PRId64 "\t%d\t%" PRId64 "\t%d\n", hit->dcl[0].ad->L, dom->ad->M, N, W);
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
  int           status, i;

  p7_FLogsumInit();   /* as nhmmer's main() */
  if (esl_opt_ProcessCmdline(go, argc, argv) != eslOK || esl_opt_VerifyConfig(go) != eslOK)
    die("failed to parse command line", go->errbuf);
  if (esl_opt_GetBoolean(go, "-h") || esl_opt_ArgNumber(go) != 2)
    die("usage: oracle_nhmmer [nhmmer's search options] <hmmfile> <seqfile>", NULL);
  hmmfile = esl_opt_GetArg(go, 1);
  seqfile = esl_opt_GetArg(go, 2);

  if (p7_hmmfile_Open(hmmfile, NULL, &hfp, errbuf) != eslOK) die("can't open HMM file", errbuf);
  if (esl_sqfile_Open(seqfile, eslSQFILE_UNKNOWN, NULL, &sqfp) != eslOK) die("can't open sequence file", seqfile);
  print_header();

  while ((status = p7_hmmfile_Read(hfp, &abc, &hmm)) == eslOK)
    {
      P7_PROFILE   *gm        = NULL;
      P7_OPROFILE  *om        = NULL;
      P7_OPROFILE  *om_search = NULL;
      P7_SCOREDATA *scoredata = NULL;
      P7_SCOREDATA *sd_search = NULL;
      P7_TOPHITS   *th        = NULL;
      P7_PIPELINE  *pli       = NULL;
      LENGTHS       lens      = { NULL, 0, 0 };
      double       *log_pvalue;
      int64_t       N;

      if (! (abc->type == eslRNA || abc->type == eslDNA)) die("not a DNA or RNA model", hmm->name);   /* nhmmer.c:659 */
      if (bg == NULL)
        {
          if ((bg = p7_bg_Create(abc)) == NULL) die("p7_bg_Create failed", NULL);
          if (esl_sqfile_SetDigital(sqfp, abc) != eslOK) die("can't set the sequence file digital", NULL);
        }
      if (hmm->max_length == -1) p7_Builder_MaxLength(hmm, p7_DEFAULT_WINDOW_BETA);   /* nhmmer.c:941 */

      gm = p7_profile_Create(hmm->M, abc);                 /* nhmmer.c:983-986 */
      om = p7_oprofile_Create(hmm->M, abc);
      p7_ProfileConfig(hmm, bg, gm, 100, p7_LOCAL);
      p7_oprofile_Convert(gm, om);
      scoredata = p7_hmm_ScoreDataCreate(om, NULL);        /* nhmmer.c:1012 */

      th        = p7_tophits_Create();                     /* nhmmer.c:1016-1049, one worker */
      om_search = p7_oprofile_Copy(om);
      pli       = p7_pipeline_Create(go, om->M, 100, TRUE, p7_SEARCH_SEQS);
      if (! esl_opt_IsOn(go, "--F1")) pli->F1 = 0.02;
      if (p7_pli_NewModel(pli, om_search, bg) != eslOK) die("p7_pli_NewModel failed", pli->errbuf);
      if      (esl_opt_IsUsed(go, "--watson")) pli->strands = p7_STRAND_TOPONLY;
      else if (esl_opt_IsUsed(go, "--crick"))  pli->strands = p7_STRAND_BOTTOMONLY;
      else                                     pli->strands = p7_STRAND_BOTH;
      pli->block_length = esl_opt_IsUsed(go, "--block_length") ? esl_opt_GetInteger(go, "--block_length")
                                                                : NHMMER_MAX_RESIDUE_COUNT;
      sd_search = p7_hmm_ScoreDataClone(scoredata, om->abc->Kp);
      /* The rest of the score data from the profile as built, as the pipeline completes it in its
       * first call with windows, before any domain definition; then the profile settled. */
      if (p7_hmm_ScoreDataComputeRest(om_search, sd_search) != eslOK) die("p7_hmm_ScoreDataComputeRest failed", NULL);
      if (! esl_opt_GetBoolean(go, "--nonull2")) settle(om_search, bg);

      if (esl_sqfile_Position(sqfp, 0) != eslOK) die("can't rewind the sequence file", NULL);
      status = search_targets(pli, om_search, sd_search, bg, th, sqfp, &lens);
      if (status != eslEOF) die("sequence file parse failed", esl_sqfile_GetErrorBuf(sqfp));

      if (esl_opt_IsUsed(go, "-Z"))                        /* nhmmer.c:1100-1117 */
        {
          N = 1000000 * esl_opt_GetReal(go, "-Z");
          if (pli->strands == p7_STRAND_BOTH) N *= 2;
        }
      else N = pli->nres;

      if ((log_pvalue = malloc(sizeof(double) * ESL_MAX(1, th->N))) == NULL) die("out of memory", NULL);
      for (i = 0; i < th->N; i++) log_pvalue[i] = th->unsrt[i].lnP;
      p7_tophits_ComputeNhmmerEvalues(th, N, om_search->max_length);   /* nhmmer.c:1119-1120 */

      p7_tophits_SortBySeqidxAndAlipos(th);                /* nhmmer.c:1140-1146 */
      for (i = 0; i < th->N; i++)                          /* assign_Lengths() */
        {
          if (th->hit[i]->seqidx < 0 || th->hit[i]->seqidx >= lens.n) die("a hit's target has no length", th->hit[i]->name);
          th->hit[i]->dcl[0].ad->L = lens.L[th->hit[i]->seqidx];
        }
      p7_tophits_RemoveDuplicates(th, pli->use_bit_cutoffs);
      p7_tophits_SortBySortkey(th);
      p7_tophits_Threshold(th, pli);
      print_hits(hmm, th, log_pvalue, N, om_search->max_length);

      free(log_pvalue);
      free(lens.L);
      p7_hmm_ScoreDataDestroy(sd_search);
      p7_hmm_ScoreDataDestroy(scoredata);
      p7_pipeline_Destroy(pli);
      p7_tophits_Destroy(th);
      p7_oprofile_Destroy(om_search);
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
