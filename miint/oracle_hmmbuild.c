/* oracle_hmmbuild: hmmbuild's model building, as `hmmbuild --cpu 0` runs it, printing every column
 * of duckdb-miint's build_hmm for each model at full precision, and writing each model as hmmbuild
 * writes it. build_hmm's tests take their expected values from here.
 *
 * Usage: oracle_hmmbuild [hmmbuild's options] <hmmfile_out> <msafile>
 *   e.g. oracle_hmmbuild --informat afa --amino -n globins4 globins4.hmm globins4.afa > globins4.tsv
 * Build: see miint/README.md, "Building the parity oracle".
 *
 * The options are hmmbuild's own rows (src/hmmbuild.c:66-151 at c0c7650f) without -o, -O, --cpu,
 * --mpi and --stall, which choose outputs and processes. So parsing, ranges, exclusions and defaults
 * are the CLI's, and the options reach the builder as they do in the CLI, through
 * p7_builder_Create(go, abc). The rest follows hmmbuild's main(), usual_master() and serial_loop()
 * (src/hmmbuild.c:391-1061) with no threads:
 *   - the alphabet from --amino, --dna or --rna, or guessed from the file as Easel guesses it;
 *   - each builder's --maxinsertlen, gap probabilities, score system (--singlemx), --w_length and
 *     --w_beta, set as usual_master() sets them. Under --singlemx, p7_builder_LoadScoreSystem()
 *     stores the gap probabilities in the builder, the alphabet's defaults when --popen and
 *     --pextend are not given, so serial_loop() then overwrites every many-sequence model's
 *     transitions with them too, as the CLI does;
 *   - each alignment named as set_msa_name() names it: -n, the alignment's own name, or for the
 *     file's only alignment the file's name without its suffix;
 *   - a one-sequence alignment under --singlemx built by p7_SingleBuilder() with its effective
 *     sequence number set to 1, every other by p7_Builder(), then apply_fixed_gap_params() (copied
 *     below; it is static in hmmbuild.c) when the builder holds a gap probability;
 *   - each model written by p7_hmmfile_WriteASCII(fp, -1, hmm), as output_result() writes it.
 * impl_Init() is left out, as in oracle_hmmsearch: in the fork it sets nothing. hmmbuild's summary
 * table (output_header(), output_result()'s line per model) is not printed.
 *
 * Output, to stdout: a header line, then one TSV row per model. The columns are read_hmm's, in its
 * order, without filepath:
 *   hmm_name hmm_accession hmm_description hmm_length alphabet format max_instance_length
 *   sequence_count effective_sequence_count checksum gathering_threshold_sequence
 *   gathering_threshold_domain trusted_cutoff_sequence trusted_cutoff_domain noise_cutoff_sequence
 *   noise_cutoff_domain consensus msv_mu msv_lambda viterbi_mu viterbi_lambda forward_tau
 *   forward_lambda match_emissions insert_emissions transitions node0_insert_emissions
 *   node0_transitions composition alignment_map reference_annotation model_mask consensus_structure
 * Each is taken from the P7_HMM as duckdb-miint's read_hmm takes it from a model it reads
 * (ParseProfile(), src/HmmerProfile.cpp), and an empty field is a NULL there: MAXL when
 * max_length <= 0, NSEQ when nseq <= 0, EFFN when eff_nseq < 0, the others when their flag is unset.
 * A list is written as a DuckDB list literal, which casts to read_hmm's type: [v,v,...] per node
 * list, [[...],[...]] for match_emissions and insert_emissions (nodes 1..M), and each node's
 * transitions as [mm,mi,md,im,ii,dm,dd], HMMER's order (transitions: nodes 1..M, a list of those).
 * Every real is a float in HMMER, printed with %.9g, which reads back as the same float.
 * Errors go to stderr, with exit 1.
 */
#include "p7_config.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "easel.h"
#include "esl_alphabet.h"
#include "esl_getopts.h"
#include "esl_msa.h"
#include "esl_msafile.h"
#include "esl_sq.h"

#include "hmmer.h"

/* src/hmmbuild.c:60-63 */
#define ALPHOPTS "--amino,--dna,--rna"                         /* Exclusive options for alphabet choice */
#define CONOPTS "--fast,--hand"                                /* Exclusive options for model construction                    */
#define EFFOPTS "--eent,--eentexp,--eclust,--eset,--enone"               /* Exclusive options for effective sequence number calculation */
#define WGTOPTS "--wgsc,--wblosum,--wpb,--wnone,--wgiven"      /* Exclusive options for relative weighting                    */

/* src/hmmbuild.c:66-152, verbatim but -o, -O, --cpu, --mpi and --stall (and the comments).
 * p7_builder_Create() reads options from this table; Easel exits the process (esl_fatal) if it asks
 * for one the table lacks. */
static ESL_OPTIONS options[] = {
  { "-h",        eslARG_NONE,   FALSE, NULL, NULL,      NULL,      NULL,    NULL, "show brief help on version and usage",                  1 },
  { "-n",        eslARG_STRING,  NULL, NULL, NULL,      NULL,      NULL,    NULL, "name the HMM <s>",                                      1 },
  { "--amino",   eslARG_NONE,   FALSE, NULL, NULL,   ALPHOPTS,    NULL,     NULL, "input alignment is protein sequence data",              2 },
  { "--dna",     eslARG_NONE,   FALSE, NULL, NULL,   ALPHOPTS,    NULL,     NULL, "input alignment is DNA sequence data",                  2 },
  { "--rna",     eslARG_NONE,   FALSE, NULL, NULL,   ALPHOPTS,    NULL,     NULL, "input alignment is RNA sequence data",                  2 },
  { "--fast",    eslARG_NONE,"default",NULL, NULL,    CONOPTS,    NULL,     NULL, "assign cols w/ >= symfrac residues as consensus",       3 },
  { "--hand",    eslARG_NONE,   FALSE, NULL, NULL,    CONOPTS,    NULL,     NULL, "manual construction (requires reference annotation)",   3 },
  { "--symfrac", eslARG_REAL,   "0.5", NULL, "0<=x<=1", NULL,   "--fast",   NULL, "sets sym fraction controlling --fast construction",     3 },
  { "--fragthresh",eslARG_REAL, "0.5", NULL, "0<=x<=1", NULL,     NULL,     NULL, "if L <= x*alen, tag sequence as a fragment",            3 },
  { "--wpb",     eslARG_NONE,"default",NULL, NULL,    WGTOPTS,    NULL,      NULL, "Henikoff position-based weights",                      4 },
  { "--wgsc",    eslARG_NONE,   NULL,  NULL, NULL,    WGTOPTS,    NULL,      NULL, "Gerstein/Sonnhammer/Chothia tree weights",             4 },
  { "--wblosum", eslARG_NONE,   NULL,  NULL, NULL,    WGTOPTS,    NULL,      NULL, "Henikoff simple filter weights",                       4 },
  { "--wnone",   eslARG_NONE,   NULL,  NULL, NULL,    WGTOPTS,    NULL,      NULL, "don't do any relative weighting; set all to 1",        4 },
  { "--wgiven",  eslARG_NONE,   NULL,  NULL, NULL,    WGTOPTS,    NULL,      NULL, "use weights as given in MSA file",                     4 },
  { "--wid",     eslARG_REAL, "0.62",  NULL,"0<=x<=1",   NULL,"--wblosum",   NULL, "for --wblosum: set identity cutoff",                   4 },
  { "--eent",    eslARG_NONE,"default",NULL, NULL,    EFFOPTS,    NULL,      NULL, "adjust eff seq # to achieve relative entropy target",  5 },
  { "--eclust",  eslARG_NONE,  FALSE,  NULL, NULL,    EFFOPTS,    NULL,      NULL, "eff seq # is # of single linkage clusters",            5 },
  { "--enone",   eslARG_NONE,  FALSE,  NULL, NULL,    EFFOPTS,    NULL,      NULL, "no effective seq # weighting: just use nseq",          5 },
  { "--eset",    eslARG_REAL,   NULL,  NULL, NULL,    EFFOPTS,    NULL,      NULL, "set eff seq # for all models to <x>",                  5 },
  { "--ere",     eslARG_REAL,   NULL,  NULL,"x>0",       NULL,    NULL,     NULL, "for --eent: set minimum rel entropy/position to <x>",  5 },
  { "--esigma",  eslARG_REAL, "45.0",  NULL,"x>0",       NULL,    NULL,     NULL, "for --eent: set sigma param to <x>",                   5 },
  { "--eid",     eslARG_REAL, "0.62",  NULL,"0<=x<=1",   NULL,"--eclust",    NULL, "for --eclust: set fractional identity cutoff to <x>",  5 },
  { "--pnone",   eslARG_NONE,  FALSE,  NULL, NULL,       NULL,  NULL,"--plaplace", "don't use any prior; parameters are frequencies",      9 },
  { "--plaplace",eslARG_NONE,  FALSE,  NULL, NULL,       NULL,  NULL,   "--pnone", "use a Laplace +1 prior",                               9 },
  { "--singlemx", eslARG_NONE,   FALSE, NULL,   NULL,   NULL,  NULL,           "",   "use substitution score matrix for single-sequence inputs",     10 },
  { "--mx",     eslARG_STRING, "BLOSUM62", NULL, NULL,   NULL, NULL,   "--mxfile",   "substitution score matrix (built-in matrices, with --singlemx)", 10 },
  { "--mxfile", eslARG_INFILE,     NULL, NULL,   NULL,   NULL, NULL,       "--mx",   "read substitution score matrix from file <f> (with --singlemx)", 10 },
  { "--popen",    eslARG_REAL,  NULL,  NULL,"0<=x<0.5",NULL, NULL,           "",   "force gap open prob. (w/ --singlemx, aa default 0.02, nt 0.031)",  10 },
  { "--pextend",  eslARG_REAL,  NULL,  NULL, "0<=x<1", NULL, NULL,           "",   "force gap extend prob. (w/ --singlemx, aa default 0.4, nt 0.75)",  10 },
  { "--EmL",     eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "length of sequences for MSV Gumbel mu fit",            6 },
  { "--EmN",     eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "number of sequences for MSV Gumbel mu fit",            6 },
  { "--EvL",     eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "length of sequences for Viterbi Gumbel mu fit",        6 },
  { "--EvN",     eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "number of sequences for Viterbi Gumbel mu fit",        6 },
  { "--EfL",     eslARG_INT,    "100", NULL,"n>0",       NULL,    NULL,      NULL, "length of sequences for Forward exp tail tau fit",     6 },
  { "--EfN",     eslARG_INT,    "200", NULL,"n>0",       NULL,    NULL,      NULL, "number of sequences for Forward exp tail tau fit",     6 },
  { "--Eft",     eslARG_REAL,  "0.04", NULL,"0<x<1",     NULL,    NULL,      NULL, "tail mass for Forward exponential tail tau fit",       6 },
  { "--informat", eslARG_STRING,     NULL, NULL, NULL,    NULL,     NULL,    NULL, "assert input alifile is in format <s> (no autodetect)", 8 },
  { "--seed",     eslARG_INT,        "42", NULL, "n>=0",  NULL,     NULL,    NULL, "set RNG seed to <n> (if 0: one-time arbitrary seed)",   8 },
  { "--w_beta",   eslARG_REAL,       NULL, NULL, NULL,    NULL,     NULL,    NULL, "tail mass at which window length is determined",        8 },
  { "--w_length", eslARG_INT,        NULL, NULL, NULL,    NULL,     NULL,    NULL, "window length ",                                        8 },
  { "--maxinsertlen",  eslARG_INT,   NULL, NULL, "n>=5",  NULL,     NULL,    NULL, "pretend all inserts are length <= <n>",   8 },
    { "--eentexp", eslARG_NONE,"default",NULL, NULL,    EFFOPTS,    NULL,      NULL, "adjust eff seq # to reach rel. ent. target using exp scaling",  99 },
  {  0, 0, 0, 0, 0, 0, 0, 0, 0, 0 },
};

static void
die(const char *msg, const char *detail)
{
  fprintf(stderr, "oracle_hmmbuild: %s%s%s\n", msg, detail ? ": " : "", detail ? detail : "");
  exit(1);
}

/* apply_fixed_gap_params(), src/hmmbuild.c:360-388, verbatim but its layout. */
static void
apply_fixed_gap_params(P7_HMM *hmm, double popen, double pextend)
{
  int k;
  for (k = 0; k <= hmm->M; k++)
    {
      if (popen != -1) {
        hmm->t[k][p7H_MM] = 1.0 - 2 * popen;
        hmm->t[k][p7H_MI] = popen;
        hmm->t[k][p7H_MD] = popen;
      }
      if (pextend != -1) {
        hmm->t[k][p7H_IM] = 1.0 - pextend;
        hmm->t[k][p7H_II] = pextend;
        hmm->t[k][p7H_DM] = 1.0 - pextend;
        hmm->t[k][p7H_DD] = pextend;
      }
    }

  /* Deal w/ special stuff at node M, overwriting a little of what we
   * just did.
   */
  if (popen != -1) {
    hmm->t[hmm->M][p7H_MM] = 1.0 - popen;
  }
  hmm->t[hmm->M][p7H_MD] = 0.;
  hmm->t[hmm->M][p7H_DM] = 1.0;
  hmm->t[hmm->M][p7H_DD] = 0.;
}

/* set_msa_name(), src/hmmbuild.c:1353-1388, for one process: -n, or the alignment's name, or for the
 * file's first alignment the file's name without its suffix. A file of several alignments needs
 * each one's own name, and no -n. *nnamed counts the alignments that had a name of their own. */
static void
set_msa_name(ESL_MSAFILE *afp, int nali, int *nnamed, const char *hmmName, ESL_MSA *msa)
{
  char *name = NULL;

  if (nali == 1)
    {
      if (hmmName != NULL)
        {
          if (esl_msa_SetName(msa, hmmName, -1) != eslOK) die("failed to set the model's name", NULL);
        }
      else if (msa->name != NULL)
        (*nnamed)++;
      else if (afp->bf->filename)
        {
          if (esl_FileTail(afp->bf->filename, TRUE, &name) != eslOK) die("failed to take the file's name", NULL);
          if (esl_msa_SetName(msa, name, -1) != eslOK) die("failed to set the model's name", NULL);
          free(name);
        }
      else die("Failed to set model name: msa has no name, no msa filename, and no -n", NULL);
    }
  else
    {
      if (hmmName != NULL)        die("Oops. Wait. You can't use -n with an alignment database.", NULL);
      else if (msa->name != NULL) (*nnamed)++;
      else                        die("Oops. Wait. I need name annotation on each alignment in a multi MSA file", NULL);
      if (*nnamed != nali)        die("Oops. Wait. I need name annotation on each alignment in a multi MSA file; first MSA didn't have one", NULL);
    }
}

static const char *COLUMNS[] = {
  "hmm_name", "hmm_accession", "hmm_description", "hmm_length", "alphabet", "format",
  "max_instance_length", "sequence_count", "effective_sequence_count", "checksum",
  "gathering_threshold_sequence", "gathering_threshold_domain", "trusted_cutoff_sequence",
  "trusted_cutoff_domain", "noise_cutoff_sequence", "noise_cutoff_domain", "consensus", "msv_mu",
  "msv_lambda", "viterbi_mu", "viterbi_lambda", "forward_tau", "forward_lambda", "match_emissions",
  "insert_emissions", "transitions", "node0_insert_emissions", "node0_transitions", "composition",
  "alignment_map", "reference_annotation", "model_mask", "consensus_structure", NULL
};

/* Each field is followed by a tab, but the last; an absent one is empty. */
static void put_string(int present, const char *s) { if (present && s) fputs(s, stdout); putchar('\t'); }
static void put_int(int present, int x)            { if (present) printf("%d", x);      putchar('\t'); }
static void put_float(int present, float x)        { if (present) printf("%.9g", x);    putchar('\t'); }

static void
put_floats(const float *v, int n)
{
  int i;
  putchar('[');
  for (i = 0; i < n; i++) printf("%s%.9g", i ? "," : "", v[i]);
  putchar(']');
}

/* A node's transitions, in HMMER's order (p7H_MM .. p7H_DD), as read_hmm's struct fields are. */
static void
put_transitions(const float *t)
{
  const int order[7] = { p7H_MM, p7H_MI, p7H_MD, p7H_IM, p7H_II, p7H_DM, p7H_DD };
  int i;
  putchar('[');
  for (i = 0; i < 7; i++) printf("%s%.9g", i ? "," : "", t[order[i]]);
  putchar(']');
}

static void
put_nodes(float **rows, int M, int n)
{
  int k;
  putchar('[');
  for (k = 1; k <= M; k++) { if (k > 1) putchar(','); put_floats(rows[k], n); }
  putchar(']');
}

static void
print_row(P7_HMM *hmm)
{
  int M = hmm->M, K = hmm->abc->K, k;

  /* As ParseProfile(): HMMER computes the consensus when a model has none. The builder always sets it. */
  if (!(hmm->flags & p7H_CONS) && p7_hmm_SetConsensus(hmm, NULL) != eslOK) die("failed to set the consensus", NULL);

  put_string(1, hmm->name);
  put_string(hmm->flags & p7H_ACC, hmm->acc);
  put_string(hmm->flags & p7H_DESC, hmm->desc);
  put_int(1, M);
  put_string(1, esl_abc_DecodeType(hmm->abc->type));
  put_string(1, "HMMER3/f"); /* p7_hmmfile_WriteASCII(fp, -1, ...) writes the newest format */
  put_int(hmm->max_length > 0, hmm->max_length);
  put_int(hmm->nseq > 0, hmm->nseq);
  put_float(hmm->eff_nseq >= 0, hmm->eff_nseq);
  if (hmm->flags & p7H_CHKSUM) printf("%u", (unsigned) hmm->checksum);
  putchar('\t');
  put_float(hmm->flags & p7H_GA, hmm->cutoff[p7_GA1]);
  put_float(hmm->flags & p7H_GA, hmm->cutoff[p7_GA2]);
  put_float(hmm->flags & p7H_TC, hmm->cutoff[p7_TC1]);
  put_float(hmm->flags & p7H_TC, hmm->cutoff[p7_TC2]);
  put_float(hmm->flags & p7H_NC, hmm->cutoff[p7_NC1]);
  put_float(hmm->flags & p7H_NC, hmm->cutoff[p7_NC2]);
  put_string(1, hmm->consensus + 1);
  put_float(hmm->flags & p7H_STATS, hmm->evparam[p7_MMU]);
  put_float(hmm->flags & p7H_STATS, hmm->evparam[p7_MLAMBDA]);
  put_float(hmm->flags & p7H_STATS, hmm->evparam[p7_VMU]);
  put_float(hmm->flags & p7H_STATS, hmm->evparam[p7_VLAMBDA]);
  put_float(hmm->flags & p7H_STATS, hmm->evparam[p7_FTAU]);
  put_float(hmm->flags & p7H_STATS, hmm->evparam[p7_FLAMBDA]);
  put_nodes(hmm->mat, M, K);
  putchar('\t');
  put_nodes(hmm->ins, M, K);
  putchar('\t');
  putchar('[');
  for (k = 1; k <= M; k++) { if (k > 1) putchar(','); put_transitions(hmm->t[k]); }
  putchar(']');
  putchar('\t');
  put_floats(hmm->ins[0], K);
  putchar('\t');
  put_transitions(hmm->t[0]);
  putchar('\t');
  if (hmm->flags & p7H_COMPO) put_floats(hmm->compo, K);
  putchar('\t');
  if (hmm->flags & p7H_MAP)
    {
      putchar('[');
      for (k = 1; k <= M; k++) printf("%s%d", k > 1 ? "," : "", hmm->map[k]);
      putchar(']');
    }
  putchar('\t');
  put_string(hmm->flags & p7H_RF, hmm->rf + 1);
  put_string(hmm->flags & p7H_MMASK, hmm->mm + 1);
  if (hmm->flags & p7H_CS) fputs(hmm->cs + 1, stdout);
  putchar('\n');
}

int
main(int argc, char **argv)
{
  ESL_GETOPTS  *go      = esl_getopts_Create(options);
  ESL_ALPHABET *abc     = NULL;
  ESL_MSAFILE  *afp     = NULL;
  ESL_MSA      *msa     = NULL;
  ESL_SQ       *sq      = NULL;
  P7_BG        *bg      = NULL;
  P7_BUILDER   *bld     = NULL;
  P7_HMM       *hmm     = NULL;
  FILE         *hmmfp   = NULL;
  const char   *hmmfile, *alifile, *hmmName;
  int           fmt     = eslMSAFILE_UNKNOWN;
  int           nali    = 0;
  int           nnamed  = 0;
  double        popen, pextend;
  int           status, i;

  /* process_commandline(), src/hmmbuild.c:208-290 */
  if (esl_opt_ProcessEnvironment(go) != eslOK || esl_opt_ProcessCmdline(go, argc, argv) != eslOK ||
      esl_opt_VerifyConfig(go) != eslOK)
    die("failed to parse command line", go->errbuf);
  if (esl_opt_GetBoolean(go, "-h") || esl_opt_ArgNumber(go) != 2)
    die("usage: oracle_hmmbuild [hmmbuild's options] <hmmfile_out> <msafile>", NULL);
  hmmfile = esl_opt_GetArg(go, 1);
  alifile = esl_opt_GetArg(go, 2);
  hmmName = esl_opt_GetString(go, "-n");

  /* main(), src/hmmbuild.c:427-430 */
  if (esl_opt_IsOn(go, "--informat")) {
    fmt = esl_msafile_EncodeFormat(esl_opt_GetString(go, "--informat"));
    if (fmt == eslMSAFILE_UNKNOWN) die("not a recognized input alignment format", esl_opt_GetString(go, "--informat"));
  }

  /* usual_master(), src/hmmbuild.c:516-606, with no threads */
  if      (esl_opt_GetBoolean(go, "--amino")) abc = esl_alphabet_Create(eslAMINO);
  else if (esl_opt_GetBoolean(go, "--dna"))   abc = esl_alphabet_Create(eslDNA);
  else if (esl_opt_GetBoolean(go, "--rna"))   abc = esl_alphabet_Create(eslRNA);
  status = esl_msafile_Open(&abc, alifile, NULL, fmt, NULL, &afp);
  if (status != eslOK) esl_msafile_OpenFailure(afp, status);
  if ((hmmfp = fopen(hmmfile, "w")) == NULL) die("failed to open HMM file for writing", hmmfile);

  bg  = p7_bg_Create(abc);
  bld = p7_builder_Create(go, abc);
  if (bg == NULL || bld == NULL) die("p7_builder_Create failed", NULL);
  if (esl_opt_IsOn(go, "--maxinsertlen")) bld->max_insert_len = esl_opt_GetInteger(go, "--maxinsertlen");
  if (abc->type == eslDNA || abc->type == eslRNA) {
    popen   = esl_opt_IsUsed(go, "--popen")   ? esl_opt_GetReal(go, "--popen")   : 0.03125;
    pextend = esl_opt_IsUsed(go, "--pextend") ? esl_opt_GetReal(go, "--pextend") : 0.75;
  } else {
    popen   = esl_opt_IsUsed(go, "--popen")   ? esl_opt_GetReal(go, "--popen")   : 0.02;
    pextend = esl_opt_IsUsed(go, "--pextend") ? esl_opt_GetReal(go, "--pextend") : 0.4;
  }
  if (esl_opt_IsUsed(go, "--singlemx")) {
    char *mx = esl_opt_GetString(go, "--mx");
    if ((abc->type == eslDNA || abc->type == eslRNA) && !esl_opt_IsUsed(go, "--mx")) mx = "DNA1";
    if (esl_opt_IsOn(go, "--mxfile")) status = p7_builder_SetScoreSystem (bld, esl_opt_GetString(go, "--mxfile"), NULL, popen, pextend, bg);
    else                              status = p7_builder_LoadScoreSystem(bld, mx, popen, pextend, bg);
    if (status != eslOK) die("Failed to set single query seq score system", bld->errbuf);
  } else {
    if (esl_opt_IsUsed(go, "--popen"))   bld->popen   = popen;
    if (esl_opt_IsUsed(go, "--pextend")) bld->pextend = pextend;
  }
  bld->w_len  = esl_opt_IsOn(go, "--w_length") ? esl_opt_GetInteger(go, "--w_length") : -1;
  bld->w_beta = esl_opt_IsOn(go, "--w_beta")   ? esl_opt_GetReal   (go, "--w_beta")   : p7_DEFAULT_WINDOW_BETA;
  if (bld->w_beta < 0 || bld->w_beta > 1) die("Invalid window-length beta value", NULL);

  for (i = 0; COLUMNS[i]; i++) printf("%s%s", i ? "\t" : "", COLUMNS[i]);
  putchar('\n');

  /* serial_loop(), src/hmmbuild.c:1014-1061 */
  while ((status = esl_msafile_Read(afp, &msa)) != eslEOF)
    {
      if (status != eslOK) esl_msafile_ReadFailure(afp, status);
      nali++;
      set_msa_name(afp, nali, &nnamed, hmmName, msa);

      if (msa->nseq == 1 && esl_opt_IsUsed(go, "--singlemx")) {
        if (esl_sq_FetchFromMSA(msa, 0, &sq) != eslOK) die("build failed", bld->errbuf);
        if (p7_SingleBuilder(bld, sq, bg, &hmm, NULL, NULL, NULL) != eslOK) die("build failed", bld->errbuf);
        esl_sq_Destroy(sq);
        sq = NULL;
        hmm->eff_nseq = 1;
      } else {
        if (p7_Builder(bld, msa, bg, &hmm, NULL, NULL, NULL, NULL) != eslOK) die("build failed", bld->errbuf);
        if (bld->popen != -1 || bld->pextend != -1) apply_fixed_gap_params(hmm, bld->popen, bld->pextend);
      }
      if (p7_hmmfile_WriteASCII(hmmfp, -1, hmm) != eslOK) die("HMM save failed", NULL);
      print_row(hmm);

      p7_hmm_Destroy(hmm);
      esl_msa_Destroy(msa);
      hmm = NULL;
    }

  if (fclose(hmmfp) != 0) die("failed to close HMM file", hmmfile);
  p7_builder_Destroy(bld);
  p7_bg_Destroy(bg);
  esl_msafile_Close(afp);
  esl_alphabet_Destroy(abc);
  esl_getopts_Destroy(go);
  return 0;
}
