/* maxlength_check: driver for the maxlength-link check in miint/check.sh.
 *
 * Usage: maxlength_check <hmmfile> <expected MAXL>
 *   e.g. maxlength_check tutorial/MADE1.hmm 426
 * Build: linked against an archive of only the objects duckdb-miint compiles (the check's
 * MIINT_SOURCES), not libhmmer.a.
 *
 * Reads the first model of <hmmfile>, computes its maximum instance length with
 * p7_Builder_MaxLength() at nhmmer's default tail mass (p7_DEFAULT_WINDOW_BETA), and compares it
 * with <expected>. Prints the MAXL the file gave (-1 for none) and the computed one. Exits 0 if
 * they agree, 1 if not, 3 if the check couldn't run.
 *
 * Why: duckdb-miint computes a model's MAXL when its max_instance_length is NULL, as nhmmer does
 * for a model without a MAXL line, and it compiles HMMER's search files, not the builder.
 * p7_Builder_MaxLength() must link without p7_builder.c, which needs the rest of the model builder
 * (p7_Fastmodelmaker(), p7_ParameterEstimation(), the priors and entropy weighting) and Easel's
 * esl_msaweight, esl_msacluster, esl_scorematrix and esl_dmatrix. That the link succeeds is the
 * check; the value shows the function linked is the one hmmbuild used.
 */
#include <p7_config.h>

#include <stdio.h>
#include <stdlib.h>

#include "easel.h"
#include "esl_alphabet.h"

#include "hmmer.h"

int
main(int argc, char **argv)
{
  ESL_ALPHABET *abc = NULL;
  P7_HMMFILE   *hfp = NULL;
  P7_HMM       *hmm = NULL;
  char          errbuf[eslERRBUFSIZE];
  int           expected, read_maxl, status;

  if (argc != 3) { fprintf(stderr, "usage: maxlength_check <hmmfile> <expected MAXL>\n"); return 3; }
  expected = atoi(argv[2]);
  if (p7_hmmfile_Open(argv[1], NULL, &hfp, errbuf) != eslOK || p7_hmmfile_Read(hfp, &abc, &hmm) != eslOK) { fprintf(stderr, "can't read a model from %s\n", argv[1]); return 3; }
  p7_hmmfile_Close(hfp);

  read_maxl = hmm->max_length;
  status    = p7_Builder_MaxLength(hmm, p7_DEFAULT_WINDOW_BETA);
  printf("%s: %s, MAXL in the file %d, computed %d (status %d), expected %d\n", argv[1], hmm->name, read_maxl, hmm->max_length, status, expected);
  return (status == eslOK && hmm->max_length == expected) ? 0 : 1;
}
