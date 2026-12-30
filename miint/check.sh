#!/usr/bin/env bash
# miint/check.sh: environment checks for the miint HMMER patches.
#
# Unit tests live in HMMER's (and Easel's) own test drivers and run with
# `make check`. These checks need something a test driver can't arrange
# for itself, such as a sanitizer build. Easel's own environment checks
# are in easel/miint/check.sh.
#
# Usage:  miint/check.sh [check ...]   (from any directory; no names = all)
# Builds in <repo>/build-miint-* (gitignored by build-*).
# Prints PASS / FAIL / SKIP per check; exits 1 if any check failed.
# A SKIP means a tool this host lacks; it is listed again at the end.

set -u

ROOT=$(cd "$(dirname "$0")/.." && pwd)
WANT=" $* "

npass=0; nfail=0; skipped=()
pass() { echo "PASS  $1"; npass=$((npass+1)); }
fail() { echo "FAIL  $1: $2"; nfail=$((nfail+1)); }
skip() { echo "SKIP  $1: $2"; skipped+=("$1 ($2)"); }
want() { [ "$WANT" = "  " ] || [[ "$WANT" == *" $1 "* ]]; }

# Run a build step, logging to $log; on failure show the log's tail.
step() { # log cmd...
  local log=$1; shift
  if "$@" > "$log" 2>&1; then return 0; fi
  echo "      command failed: $*  (log: $log)"; tail -n 15 "$log" | sed 's/^/      | /'
  return 1
}

# Configure (running autoconf first) and build HMMER in <dir> with extra
# configure arguments.
build() { # dir configure-args...
  local dir=$1; shift
  mkdir -p "$dir"
  step "$dir/autoconf.log" bash -c "cd '$ROOT' && autoconf" &&
  step "$dir/configure.log" bash -c 'cd "$1" && shift && "$@"' sh "$dir" "$ROOT/configure" "$@" &&
  step "$dir/make.log" make -C "$dir" -j8
}

# --- fatal-audit: no process exits on paths miint runs in-process --------
# miint runs HMMER inside the DuckDB process, so a failure must come back
# as a status (and, for an exception, through Easel's handler), never
# exit() or abort() the host. p7_Fail()/p7_Die()/esl_fatal() exit; and a
# call whose failing status is dropped carries on with a NULL or stale
# result. This lists both in the functions listed below: the search
# paths patched in M0, and the profile parser miint reads models with,
# from p7_hmmfile_OpenBuffer() through p7_Calibrate() (which a HMMER2
# profile runs on read). Each later milestone adds the functions it
# reaches: nhmmer's long-target search (both SIMD copies of its
# filters, as miint builds either), the score data it needs, and
# p7_Builder_MaxLength(), which miint calls for a model without MAXL.
# Then the model builder: its entry points, the steps in p7_builder.c,
# and the functions on its path that dropped a status (Easel's among
# them: easel/ is in this tree). A third field names calls whose status
# must be checked in that function only: the reader drops
# p7_hmm_SetName()'s on purpose, and duckdb-miint sees the exception it
# raises (ThrowIfReadFailed()).
#   <file>:<function>[:<call>,<call>...]
AUDIT_FUNCS="
src/p7_domaindef.c:reparameterize_model
src/p7_domaindef.c:rescore_isolated_domain
src/p7_pipeline.c:p7_Pipeline
src/p7_pipeline.c:p7_pli_postViterbi_LongTarget
src/p7_hmmfile.c:p7_hmmfile_OpenBuffer
src/p7_hmmfile.c:p7_hmmfile_Read
src/p7_hmmfile.c:read_asc30hmm
src/p7_hmmfile.c:read_asc20hmm
src/p7_hmm.c:p7_hmm_CreateShell
src/p7_hmm.c:p7_hmm_CreateBody
src/p7_hmm.c:p7_hmm_SetConsensus
src/evalues.c:p7_Calibrate
src/p7_pipeline.c:p7_Pipeline_LongTarget
src/p7_pipeline.c:p7_pli_postSSV_LongTarget
src/p7_pipeline.c:p7_pli_ExtendAndMergeWindows
src/p7_hmmwindow.c:p7_hmmwindow_init
src/p7_hmmwindow.c:p7_hmmwindow_new
src/impl_sse/msvfilter.c:p7_SSVFilter_longtarget
src/impl_sse/vitfilter.c:p7_ViterbiFilter_longtarget
src/impl_neon/msvfilter.c:p7_SSVFilter_longtarget
src/impl_neon/vitfilter.c:p7_ViterbiFilter_longtarget
src/p7_scoredata.c:p7_hmm_ScoreDataCreate
src/p7_scoredata.c:scoredata_GetSSVScoreArrays
src/p7_scoredata.c:p7_hmm_ScoreDataComputeRest
src/p7_maxlength.c:p7_Builder_MaxLength
src/p7_builder.c:p7_builder_Create
src/p7_builder.c:p7_builder_LoadScoreSystem
src/p7_builder.c:p7_Builder
src/p7_builder.c:p7_SingleBuilder
src/p7_builder.c:validate_msa
src/p7_builder.c:relative_weights
src/p7_builder.c:build_model
src/p7_builder.c:effective_seqnumber
src/p7_builder.c:parameterize
src/p7_builder.c:annotate:p7_hmm_SetName
src/p7_builder.c:calibrate
src/p7_hmm.c:p7_hmm_Create:p7_hmm_CreateBody
src/seqmodel.c:p7_Seqmodel:p7_hmm_SetName,p7_hmm_AppendComlog,p7_hmm_SetCtime
easel/esl_msaweight.c:esl_msaweight_GSC:esl_tree_SetCladesizes
easel/esl_msaweight.c:esl_msaweight_PB_adv:consensus_by_sample
"
# Calls whose status must be checked; a bare statement (indented, unlike
# the function's own definition) drops it, alone or as the whole body of
# an if or else ("if (x) f(y);"). reparameterize_model() can only fail
# when given a sequence (sq). p7_hmmwindow_new() returns NULL when it
# can't grow the list.
AUDIT_MUST_CHECK='^[[:space:]]+(p7_tophits_CreateNextHit[[:space:]]*\(|reparameterize_model[[:space:]]*\([^)]*[(,][[:space:]]*sq[[:space:]]*,'
AUDIT_MUST_CHECK+='|p7_omx_GrowTo[[:space:]]*\(|p7_bg_FilterScore[[:space:]]*\(|p7_hmmwindow_init[[:space:]]*\(|p7_hmmwindow_new[[:space:]]*\('
AUDIT_MUST_CHECK+='|p7_SSVFilter_longtarget[[:space:]]*\(|p7_ViterbiFilter_longtarget[[:space:]]*\(|scoredata_GetSSVScoreArrays[[:space:]]*\('
AUDIT_MUST_CHECK+='|p7_hmm_ScoreDataComputeRest[[:space:]]*\()'
AUDIT_GUARD='((else[[:space:]]+)?if[[:space:]]*\(.*\)[[:space:]]*|else[[:space:]]+)?'
AUDIT_EXITS='(^|[^_a-zA-Z0-9])(p7_Fail|p7_Die|esl_fatal|exit|abort)[[:space:]]*\('
check_fatal_audit() {
  local entry file func rest extra must body found=""
  for entry in $AUDIT_FUNCS; do
    file=${entry%%:*}; rest=${entry#*:}; func=${rest%%:*}; extra=""
    [ "$rest" != "$func" ] && extra=$(echo "${rest#*:}" | sed 's/,/[[:space:]]*\\(|/g; s/$/[[:space:]]*\\(/')
    must="^[^:]*:[0-9]*: [[:space:]]+$AUDIT_GUARD(${AUDIT_MUST_CHECK#'^[[:space:]]+('}"   # body lines are <file>:<n>: <text>
    [ -n "$extra" ] && must="${must%)}|$extra)"
    # A function body runs from "<func>(" at column 0 to the next "}" at column 0.
    body=$(awk -v f="$func" '$0 ~ "^"f"[ \t]*\\(" {on=1} on {print FILENAME":"FNR": "$0} on && /^}/ {exit}' "$ROOT/$file" 2> /dev/null |
           sed -e 's|//.*||' -e 's|/\*.*\*/||g')   # ignore one-line comments
    if [ -z "$body" ]; then found+="      not found: $func in $file"$'\n'; continue; fi
    found+=$(echo "$body" | grep -E -- "$AUDIT_EXITS" | sed "s|^|      exit call in $func: |")$'\n'
    found+=$(echo "$body" | grep -E -- "$must" | sed "s|^|      unchecked in $func: |")$'\n'
  done
  found=$(echo "$found" | sed '/^$/d' | sed "s|$ROOT/||")
  if [ -z "$found" ]; then pass "fatal-audit"
  else echo "$found"; fail "fatal-audit" "$(echo "$found" | wc -l) site(s) above"
  fi
}
want fatal-audit      && check_fatal_audit

# --- ubsan-float-cast: no out-of-range float -> integer casts ------------
# A cast of a float outside the target type's range is undefined
# behaviour, and targets differ: x86 happens to wrap a negative float
# cast to uint8_t mod 256, while WebAssembly saturates it to 0. HMMER
# 3.4's biased_byteify() did exactly that (#339), so on wasm no target
# ever passed the MSV filter. gcc's -fsanitize=float-cast-overflow
# reports such casts; -fno-sanitize-recover makes the first one fatal.
UBSAN="$ROOT/build-miint-ubsan"
check_ubsan() {
  local flags="-fsanitize=float-cast-overflow -fno-sanitize-recover=float-cast-overflow"
  if ! echo 'int main(void){return 0;}' | ${CC:-cc} $flags -x c -o /dev/null - > /dev/null 2>&1; then
    skip "ubsan-float-cast" "${CC:-cc} lacks -fsanitize=float-cast-overflow"; return
  fi
  if ! build "$UBSAN" CFLAGS="-O2 -g $flags" LDFLAGS="$flags"; then
    fail "ubsan-float-cast" "sanitizer build failed"; return
  fi
  if step "$UBSAN/hmmsearch.log" "$UBSAN/src/hmmsearch" "$ROOT/tutorial/globins4.hmm" "$ROOT/tutorial/globins45.fa"; then
    pass "ubsan-float-cast"
  else
    fail "ubsan-float-cast" "$(grep -m1 'runtime error' "$UBSAN/hmmsearch.log" | sed 's|.*/src/||')"
  fi
}
want ubsan-float-cast && check_ubsan

# --- emcc-build: HMMER's libraries compile for WebAssembly, SSE included -
# duckdb-wasm builds HMMER with Emscripten, through its emulation of SSE
# on wasm SIMD128 (-msimd128 -msse -msse2; minimap2 does the same).
# --enable-sse makes configure fail rather than quietly drop the SSE
# code, and the eslENABLE_SSE test confirms it. Builds the libraries a
# program links (Easel, libdivsufsort, libhmmer with impl_sse), not the
# programs.
EMCC_BUILD="$ROOT/build-miint-emcc"
check_emcc() {
  local errs name t ok=1
  if ! command -v emconfigure > /dev/null 2>&1; then
    skip "emcc-build" "emconfigure not on PATH (source emsdk_env.sh)"; return
  fi
  name="emcc-build (emcc $(emcc --version 2>/dev/null | head -n 1 | grep -oE '[0-9]+\.[0-9]+\.[0-9]+' | head -n 1))"
  mkdir -p "$EMCC_BUILD"
  if ! step "$EMCC_BUILD/autoconf.log" bash -c "cd '$ROOT' && autoconf" ||
     ! step "$EMCC_BUILD/configure.log" bash -c "cd '$EMCC_BUILD' && emconfigure '$ROOT/configure' \
         --enable-sse --disable-threads --disable-mpi CC=emcc CFLAGS='-O2 -msimd128 -msse -msse2'"; then
    fail "$name" "configure failed"; return
  fi
  if ! grep -q '^#define eslENABLE_SSE 1' "$EMCC_BUILD/src/p7_config.h"; then
    fail "$name" "configure did not enable the SSE code"; return
  fi
  : > "$EMCC_BUILD/make.log"
  for t in "easel libeasel.a" "libdivsufsort libdivsufsort.a" "src libhmmer.a"; do
    set -- $t
    emmake make -C "$EMCC_BUILD/$1" -j8 -k "$2" >> "$EMCC_BUILD/make.log" 2>&1 || ok=0
  done
  if [ $ok = 0 ]; then
    # Name the objects that failed, and where an error came in through an #include.
    errs=$(grep -oE '\*\*\* \[[^]]*: [^] ]+\.o\]' "$EMCC_BUILD/make.log" | grep -oE '[^ ]+\.o' | sort -u | tr '\n' ' ')
    errs+=$(grep -oE "^In file included from $ROOT/[^ ]+:[0-9]+" "$EMCC_BUILD/make.log" | sed "s|In file included from $ROOT/|; included from |" | sort -u | tr '\n' ' ')
    fail "$name" "${errs:-make failed} (log: $EMCC_BUILD/make.log)"; return
  fi
  pass "$name"
}
want emcc-build && check_emcc

# --- ftz-daz-off: impl_Init() leaves FTZ and DAZ off ---------------------
# FTZ (flush-to-zero) and DAZ (denormals-are-zero) are per-thread x86
# modes that change floating point results. miint never sets them, so
# the CLI it uses as its parity oracle must not either: miint/
# ftzdaz_check.c calls impl_Init() and reads MXCSR back. It is built
# with -msse3, the case where stock HMMER set DAZ regardless of
# configure. Needs only configure's headers, not a build.
NATIVE="$ROOT/build-miint-native"
check_ftz_daz() {
  local bin="$NATIVE/ftzdaz_check" out rc
  case $(uname -m) in
    x86_64|i?86) ;;
    *) skip "ftz-daz-off" "not an x86 host"; return ;;
  esac
  mkdir -p "$NATIVE"
  if ! step "$NATIVE/autoconf.log" bash -c "cd '$ROOT' && autoconf" ||
     ! step "$NATIVE/configure.log" bash -c "cd '$NATIVE' && '$ROOT/configure'"; then
    fail "ftz-daz-off" "configure failed"; return
  fi
  if ! step "$NATIVE/ftzdaz_check.log" ${CC:-cc} -O2 -msse3 -I"$NATIVE/src" -I"$NATIVE/easel" \
         -I"$ROOT/src" -I"$ROOT/src/impl_sse" -I"$ROOT/easel" -o "$bin" "$ROOT/miint/ftzdaz_check.c" -lm; then
    fail "ftz-daz-off" "could not build miint/ftzdaz_check.c"; return
  fi
  out=$("$bin"); rc=$?
  case $rc in
    0) pass "ftz-daz-off" ;;
    1) fail "ftz-daz-off" "$out" ;;
    *) fail "ftz-daz-off" "premise not met: $out" ;;
  esac
}
want ftz-daz-off && check_ftz_daz

# --- alloc-failure, alloc-failure-asan: a failed allocation in a search --
# miint runs the search inside the host process, and under WebAssembly
# malloc() returns NULL once the heap can't grow. miint/
# alloc_failure_check.c fails each allocation of one p7_Pipeline() call
# in turn; each must come back as eslEMEM, without a crash, and leave a
# pipeline whose later searches match a new pipeline's. It wraps malloc,
# calloc and realloc with the linker's --wrap (GNU ld, lld). Two pairs:
# globins4 vs globins45, failing on its first sequence; fn3 vs globins45
# plus 7LESS_DROME (the tutorial's UniProt file, written as FASTA by the
# build's esl-reformat), failing on 7LESS_DROME, which fn3 hits. And,
# with --long, nhmmer's long-target search: MADE1 vs residues
# 300001..306000 of dna_target.fa, which it hits on both strands,
# failing on the top strand's p7_Pipeline_LongTarget() call. For each
# pair it then fails each allocation of p7_pipeline_Create() in turn:
# each must give NULL, and a new pipeline must then search as before.
# miint/alloc_failure_build_check.c does the same for the model builder,
# which miint also runs in process: each allocation of one build, by a
# builder that has built the model once, must come back as eslEMEM and
# leave a builder whose next build equals a new builder's; then each of
# p7_builder_Create()'s (and, for one sequence, of
# p7_builder_LoadScoreSystem()'s). The builds: globins4 under
# position-based weights; fn3 under Gerstein/Sonnhammer/Chothia weights;
# one protein and one DNA sequence (globins4's and MADE1's first) by
# p7_SingleBuilder(), as hmmbuild --singlemx builds them; and 50001
# sequences (globins4's, repeated) under position-based weights, which
# then sample the consensus columns (only the allocations made in
# esl_msaweight_PB_adv() are failed: there are too many others).
# alloc-failure-asan runs the same under AddressSanitizer, which reports
# a heap overflow or use after free that doesn't crash; a report ends
# the child with exit 86.
ALLOC="$ROOT/build-miint-alloc"
ALLOC_ASAN="$ROOT/build-miint-alloc-asan"
WRAP="-Wl,--wrap=malloc,--wrap=calloc,--wrap=realloc"
ASAN="-fsanitize=address -fno-omit-frame-pointer"

# Build HMMER and the driver in <dir> with extra compiler flags, then
# fail each allocation for every pair. <name> is the check's name.
run_alloc_failure() { # name dir cflags
  local name=$1 dir=$2 cflags=$3 bin="$2/alloc_failure_check" seqs="$2/globins45_7LESS_DROME.fa"
  local slice="$2/dna_target_300001-306000.fa"
  local log rc rest
  local nbad ncall nok nafter why=""
  if [ -z "$cflags" ]; then build "$dir"; else build "$dir" CFLAGS="-O1 -g $cflags" LDFLAGS="$cflags"; fi ||
    { fail "$name" "build failed"; return; }
  if ! step "$dir/alloc_failure_check.log" ${CC:-cc} -O2 -g -Wall $cflags -I"$dir/src" -I"$dir/easel" -I"$ROOT/src" \
         -I"$ROOT/easel" -o "$bin" "$ROOT/miint/alloc_failure_check.c" "$dir/src/libhmmer.a" "$dir/easel/libeasel.a" \
         "$dir/libdivsufsort/libdivsufsort.a" -lpthread -lm $WRAP; then
    fail "$name" "could not build miint/alloc_failure_check.c"; return
  fi
  if ! step "$dir/alloc_failure_build_check.log" ${CC:-cc} -O2 -g -Wall $cflags -I"$dir/src" -I"$dir/easel" -I"$ROOT/src" \
         -I"$ROOT/easel" -o "$dir/alloc_failure_build_check" "$ROOT/miint/alloc_failure_build_check.c" "$dir/src/libhmmer.a" \
         "$dir/easel/libeasel.a" "$dir/libdivsufsort/libdivsufsort.a" -lpthread -lm $WRAP,--wrap=esl_msaweight_PB_adv; then
    fail "$name" "could not build miint/alloc_failure_build_check.c"; return
  fi
  if ! cp "$ROOT/tutorial/globins45.fa" "$seqs" ||
     ! "$dir/easel/miniapps/esl-reformat" fasta "$ROOT/tutorial/7LESS_DROME" >> "$seqs"; then
    fail "$name" "could not write $seqs"; return
  fi
  if ! awk 'NR > 1 { s = s $0 } END { print ">humanchr1_frag_300001_306000"; print substr(s, 300001, 6000) }' \
         "$ROOT/tutorial/dna_target.fa" > "$slice"; then
    fail "$name" "could not write $slice"; return
  fi
  # One run per line: a label, the driver, then its arguments.
  local runs="globins4-MYG_ESCGI $bin $ROOT/tutorial/globins4.hmm $ROOT/tutorial/globins45.fa MYG_ESCGI
fn3-7LESS_DROME $bin $ROOT/tutorial/fn3.hmm $seqs 7LESS_DROME
MADE1-humanchr1_frag_300001_306000 $bin --long $ROOT/tutorial/MADE1.hmm $slice humanchr1_frag_300001_306000
build-globins4-pb $dir/alloc_failure_build_check amino pb $ROOT/tutorial/globins4.sto
build-fn3-gsc $dir/alloc_failure_build_check amino gsc $ROOT/tutorial/fn3.sto
build-single-amino $dir/alloc_failure_build_check --single amino pb $ROOT/tutorial/globins4.sto
build-single-dna $dir/alloc_failure_build_check --single dna pb $ROOT/tutorial/MADE1.sto
build-sample-50001 $dir/alloc_failure_build_check --sample 50001 amino pb $ROOT/tutorial/globins4.sto"
  local label driver
  while read -r label driver rest; do
    log="$dir/$label.log"
    # shellcheck disable=SC2086 # the arguments are words
    ASAN_OPTIONS=exitcode=86:detect_leaks=0 $driver $rest > "$log" 2>&1; rc=$?
    case $rc in
      0) ;;
      1) nbad=$(grep -c $'\tFAIL\t' "$log")
         ncall=$(grep -c -E $'\tFAIL\t(crashed|hung|died) in the failing call' "$log")
         nok=$(grep -c -E $'\tFAIL\treturned (eslOK|a pipeline|a builder) after' "$log")
         nafter=$(grep -c -E $'\tFAIL\treturned eslEMEM, then (crashed|hung|died)' "$log")
         why+="$label, $nbad of $(sed -n 's/^# \([0-9]*\) injections.*/\1/p' "$log") injections failed:"
         why+=" $ncall crashed in the call, $nok returned eslOK (or a pipeline or builder), $nafter crashed after it,"
         why+=" $((nbad - ncall - nok - nafter)) other (log: $log); " ;;
      *) fail "$name" "premise not met for $label: $(tail -n 1 "$log")"; return ;;
    esac
  done <<< "$runs"
  if [ -z "$why" ]; then pass "$name"; else fail "$name" "${why%; }"; fi
}
check_alloc_failure() {
  if ! echo 'int main(void){return 0;}' | ${CC:-cc} -x c -o /dev/null - $WRAP > /dev/null 2>&1; then
    skip "alloc-failure" "the linker lacks --wrap"; return
  fi
  run_alloc_failure "alloc-failure" "$ALLOC" ""
}
check_alloc_failure_asan() {
  if ! echo 'int main(void){return 0;}' | ${CC:-cc} -x c -o /dev/null - $WRAP > /dev/null 2>&1; then
    skip "alloc-failure-asan" "the linker lacks --wrap"; return
  fi
  if ! echo 'int main(void){return 0;}' | ${CC:-cc} $ASAN -x c -o /dev/null - > /dev/null 2>&1; then
    skip "alloc-failure-asan" "${CC:-cc} lacks -fsanitize=address"; return
  fi
  run_alloc_failure "alloc-failure-asan" "$ALLOC_ASAN" "$ASAN"
}
want alloc-failure      && check_alloc_failure
want alloc-failure-asan && check_alloc_failure_asan

# The checks below share one build with configure's defaults, made once
# per run.
PLAIN="$ROOT/build-miint-plain"
PLAIN_STATUS=""
plain_build() {
  if [ -z "$PLAIN_STATUS" ]; then
    if build "$PLAIN"; then PLAIN_STATUS=0; else PLAIN_STATUS=1; fi
  fi
  return "$PLAIN_STATUS"
}

# --- longtarget-scratch: p7_Pipeline_LongTarget()'s scratch, when used ---
# Each p7_Pipeline_LongTarget() call allocated an optimized profile it
# never reads, and an emission array of Kp * (M+1) floats that it zeroes:
# about 7% of nhmmer's time on reads, which take two calls each, and in
# nearly all of them SSV finds no windows, so nothing reads the scratch.
# miint/longtarget_scratch_check.c searches with MADE1 and one pipeline,
# alternating strands: six times a random 150-residue sequence, in which
# SSV finds no windows, where no call may allocate a block whose size
# grows with the model or zero the emission array; then six times
# dna_target.fa, where no call may allocate an optimized profile and each
# must find the first call's hits on its strand. Then 3box,
# 2OG-FeII_Oxy_3-nt and MADE1 again (M = 20, 315, 80), on the same
# pipeline, must each find what a new pipeline finds. It wraps malloc,
# calloc, realloc and memset with the linker's --wrap.
check_longtarget_scratch() {
  local name="longtarget-scratch" bin="$PLAIN/longtarget_scratch_check" log="$PLAIN/longtarget_scratch_check.out"
  local rc nalloc nzero nprofile ncall nmodel
  if ! echo 'int main(void){return 0;}' | ${CC:-cc} -x c -o /dev/null - $WRAP,--wrap=memset > /dev/null 2>&1; then
    skip "$name" "the linker lacks --wrap"; return
  fi
  plain_build || { fail "$name" "build failed"; return; }
  if ! step "$PLAIN/longtarget_scratch_check.log" ${CC:-cc} -O2 -g -Wall -I"$PLAIN/src" -I"$PLAIN/easel" -I"$ROOT/src" \
         -I"$ROOT/easel" -o "$bin" "$ROOT/miint/longtarget_scratch_check.c" "$PLAIN/src/libhmmer.a" "$PLAIN/easel/libeasel.a" \
         "$PLAIN/libdivsufsort/libdivsufsort.a" -lpthread -lm $WRAP,--wrap=memset; then
    fail "$name" "could not build miint/longtarget_scratch_check.c"; return
  fi
  "$bin" "$ROOT/tutorial/dna_target.fa" 6 "$ROOT/tutorial/MADE1.hmm" "$ROOT/testsuite/3box.hmm" \
    "$ROOT/testsuite/2OG-FeII_Oxy_3-nt.hmm" "$ROOT/tutorial/MADE1.hmm" > "$log" 2>&1; rc=$?
  case $rc in
    0) pass "$name" ;;
    1) nalloc=$(grep -c 'allocated the scratch' "$log"); nzero=$(grep -c 'zeroed the emission array' "$log")
       nprofile=$(grep -c 'allocated a profile' "$log"); ncall=$(grep -c 'hits differ from call' "$log")
       nmodel=$(grep -c 'hits differ from a new pipeline' "$log")
       fail "$name" "of $(grep -c '^no-window call ' "$log") calls without windows, $nalloc allocated the scratch and $nzero zeroed the emission array; of $(grep -c '^call ' "$log") calls with windows, $nprofile allocated a profile and $ncall found other hits than the first on their strand; $nmodel of $(grep -c '^model ' "$log") models found other hits than a new pipeline (log: $log)" ;;
    *) fail "$name" "premise not met: $(tail -n 1 "$log")" ;;
  esac
}
want longtarget-scratch && check_longtarget_scratch

# --- tophits-reuse-decl: hmmer.h declares p7_tophits_Reuse() ------------
# miint empties a hit list with p7_tophits_Reuse() between searches, and
# hmmer.h didn't declare it, so miint declared it itself.
# miint/tophits_reuse_decl.c calls it with only hmmer.h included,
# compiled with -Werror=implicit-function-declaration.
check_tophits_reuse_decl() {
  local name="tophits-reuse-decl" log="$PLAIN/tophits_reuse_decl.log"
  plain_build || { fail "$name" "build failed"; return; }
  if ${CC:-cc} -c -Wall -Werror=implicit-function-declaration -I"$PLAIN/src" -I"$PLAIN/easel" -I"$ROOT/src" \
       -I"$ROOT/easel" -o "$PLAIN/tophits_reuse_decl.o" "$ROOT/miint/tophits_reuse_decl.c" > "$log" 2>&1; then
    pass "$name"
  else
    fail "$name" "$(grep -m1 'error' "$log" | sed "s|$ROOT/||") (log: $log)"
  fi
}
want tophits-reuse-decl && check_tophits_reuse_decl

# --- maxlength-link: p7_Builder_MaxLength() in the files miint compiles --
# miint computes a model's MAXL when it has none, as nhmmer does.
# MIINT_SOURCES is the list in duckdb-miint's cmake/deps/hmmer.cmake (keep
# them in step; IMPL and SIMD stand for configure's impl_sse or impl_neon).
# It has the model builder since miint builds models, so the check no
# longer shows that MAXL links without p7_builder.c, only that it links.
# miint/maxlength_check.c is linked against an archive of only those
# objects, then run on MADE1.hmm and on a copy without its MAXL line:
# both must give MADE1's MAXL, 426.
MIINT_SOURCES="
src/build.c src/emit.c src/errors.c src/evalues.c src/eweight.c src/fm_alphabet.c src/fm_general.c
src/fm_sse.c src/fm_ssv.c src/generic_decoding.c src/generic_fwdback.c src/generic_optacc.c src/hmmer.c
src/logsum.c src/modelconfig.c src/modelstats.c src/p7_alidisplay.c src/p7_bg.c src/p7_builder.c
src/p7_domain.c src/p7_domaindef.c src/p7_gmx.c src/p7_hit.c src/p7_hmm.c src/p7_hmmfile.c src/p7_hmmwindow.c
src/p7_maxlength.c src/p7_pipeline.c src/p7_prior.c src/p7_profile.c src/p7_scoredata.c src/p7_spensemble.c
src/p7_tophits.c src/p7_trace.c src/seqmodel.c src/tracealign.c
src/IMPL/decoding.c src/IMPL/fwdback.c src/IMPL/io.c src/IMPL/msvfilter.c src/IMPL/null2.c src/IMPL/optacc.c
src/IMPL/p7_omx.c src/IMPL/p7_oprofile.c src/IMPL/ssvfilter.c src/IMPL/stotrace.c src/IMPL/vitfilter.c
easel/easel.c easel/esl_alphabet.c easel/esl_arr2.c easel/esl_arr3.c easel/esl_bitfield.c easel/esl_cluster.c
easel/esl_composition.c easel/esl_dirichlet.c easel/esl_distance.c easel/esl_dmatrix.c easel/esl_exponential.c
easel/esl_fileparser.c easel/esl_getopts.c easel/esl_graph.c easel/esl_gumbel.c easel/esl_hmm.c
easel/esl_keyhash.c easel/esl_matrixops.c easel/esl_mem.c easel/esl_minimizer.c easel/esl_mixdchlet.c
easel/esl_msa.c easel/esl_msacluster.c easel/esl_msaweight.c easel/esl_quicksort.c easel/esl_rand64.c
easel/esl_random.c easel/esl_randomseq.c easel/esl_ratematrix.c easel/esl_rootfinder.c easel/esl_scorematrix.c
easel/esl_sq.c easel/esl_SIMD.c easel/esl_ssi.c easel/esl_stack.c easel/esl_stats.c easel/esl_stopwatch.c
easel/esl_tree.c easel/esl_vectorops.c easel/esl_wuss.c
"
check_maxlength_link() {
  local name="maxlength-link" lib="$PLAIN/libmiint_hmmer.a" bin="$PLAIN/maxlength_check" noml="$PLAIN/MADE1_noMAXL.hmm"
  local impl src o objs="" missing="" f out rc why=""
  plain_build || { fail "$name" "build failed"; return; }
  impl=$(sed -n 's/^IMPLDIR *= *//p' "$PLAIN/src/Makefile")
  for src in $MIINT_SOURCES; do
    src=${src/IMPL/$impl}; src=${src/SIMD/${impl#impl_}}
    o="$PLAIN/${src%.c}.o"
    if [ -f "$o" ]; then objs+=" $o"; else missing+=" $src"; fi
  done
  # An archive that holds only its magic string is empty: rewrite it each run.
  if ! printf '!<arch>\n' > "$lib" || ! step "$PLAIN/libmiint_hmmer.log" ar rcs "$lib" $objs; then
    fail "$name" "could not write $lib"; return
  fi
  if ! ${CC:-cc} -O2 -g -Wall -I"$PLAIN/src" -I"$PLAIN/easel" -I"$ROOT/src" -I"$ROOT/easel" -o "$bin" \
       "$ROOT/miint/maxlength_check.c" "$lib" -lpthread -lm > "$PLAIN/maxlength_check.log" 2>&1; then
    why="the link failed: $(grep -o 'undefined reference to [^ ]*' "$PLAIN/maxlength_check.log" | sort -u | paste -sd ' ')"
    [ -n "$missing" ] && why+="; no object for:$missing"
    fail "$name" "$why (log: $PLAIN/maxlength_check.log)"; return
  fi
  if [ -n "$missing" ]; then fail "$name" "no object for:$missing"; return; fi
  grep -v '^MAXL ' "$ROOT/tutorial/MADE1.hmm" > "$noml"
  for f in "$ROOT/tutorial/MADE1.hmm" "$noml"; do
    out=$("$bin" "$f" 426 2>&1); rc=$?
    case $rc in
      0) ;;
      1) why+="$out; " ;;
      *) fail "$name" "premise not met: $out"; return ;;
    esac
  done
  if [ -z "$why" ]; then pass "$name"; else fail "$name" "${why%; }"; fi
}
want maxlength-link && check_maxlength_link

# --- summary ------------------------------------------------------------
echo "----"
echo "$npass passed, $nfail failed, ${#skipped[@]} skipped"
for s in "${skipped[@]+"${skipped[@]}"}"; do echo "  skipped: $s"; done
[ $nfail = 0 ]
