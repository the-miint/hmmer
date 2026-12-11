/* tophits_reuse_decl: compiled, never run, by the tophits-reuse-decl check in miint/check.sh,
 * with -Werror=implicit-function-declaration.
 *
 * hmmer.h must declare p7_tophits_Reuse(). duckdb-miint empties a hit list with it between
 * searches instead of making a new one; without the prototype a C++ caller must declare the
 * function itself, and a C caller gets an implicit declaration returning int whatever the
 * definition says.
 */
#include <p7_config.h>

#include "easel.h"

#include "hmmer.h"

int
empty_hits(P7_TOPHITS *th)
{
  return p7_tophits_Reuse(th);
}
