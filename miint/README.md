# miint patches to HMMER

Branch `v3.4-miint` is HMMER tag `hmmer-3.4` (`9acd8b6`) plus the commits listed below.
[duckdb-miint](https://github.com/the-miint/duckdb-miint) links this HMMER and its Easel into DuckDB, natively and
as WebAssembly (duckdb-wasm). The same branch also builds the command-line programs that duckdb-miint's parity tests
use as their oracle.

That use sets four requirements stock HMMER 3.4 does not meet:

- **In-process.** HMMER runs inside the host's process. Reachable errors must return a status to the caller, never
  `exit()` or `abort()` the host.
- **Untrusted input.** Profile files come from users. A malformed one must fail with `eslEFORMAT` and a message,
  never crash or return a half-built model.
- **WebAssembly.** The libraries must compile with Emscripten, SSE code included (emulated on wasm SIMD128).
- **Parity.** In-process scores must match the CLI oracle. Neither duckdb-miint nor the oracle may turn on the x86
  flush-to-zero (FTZ) or denormals-are-zero (DAZ) modes, which change floating point results.

Each commit is either an upstream commit cherry-picked with `-x` (its message ends "cherry picked from commit …")
or a miint patch. Every miint code change carries a test that failed before it and passes after, or an audit
where no failing test is possible (noted).

## Easel submodule

Easel is the submodule at `./easel`. It tracks [the-miint/easel](https://github.com/the-miint/easel), branch
`v0.49-miint` (Easel `easel-0.49` plus miint patches; see `easel/miint/README.md`). Stock HMMER expects a separate
Easel clone at `./easel` and lists it in `.gitignore`; this fork tracks it as a submodule instead. Clone with:

```sh
git clone --recurse-submodules -b v3.4-miint https://github.com/the-miint/hmmer.git
```

In an existing clone, run `git submodule update --init`.

## Patch series (oldest first)

| Commit | Source | Change and why | Test |
|---|---|---|---|
| `46228708` | miint | Adds the Easel submodule and drops `easel` from `.gitignore`. | — |
| `6d40a08f` | miint | Points the submodule at the miint Easel patches. | HMMER's and Easel's `make check`. |
| `edf8f18e` | upstream `c2827afa` | `read_asc{20,30}hmm()` set `eslEFORMAT` where they returned an unset status. | `utest_bad_header` (`bf752edc`). |
| `c4e55d33` | upstream `d06a8037` | More error handling in the same parsers. It also removes the catch-all that mapped any leftover status to `eslEFORMAT`. | `utest_bad_header`. |
| `64f872ba` | upstream `7eda1785` | The 3.x text parser requires an alphabet before it allocates the model. With no `ALPH` line, stock 3.4 called `p7_hmm_CreateBody()` with a NULL alphabet and segfaulted. | `utest_bad_header`: segfault before, `eslEFORMAT` after. |
| `bf752edc` | miint (test only) | `utest_bad_header` reads damaged headers through `p7_hmmfile_OpenBuffer()`, the path duckdb-miint uses: no `ALPH` line, an unknown `ALPH`, `LENG 0`, `LENG` with no value. Each must give `eslEFORMAT`, a message in `hfp->errbuf`, and no model. | Itself. Only the no-`ALPH` case fails on stock 3.4. The other cases guard against a status left unset now that `d06a8037` removed the catch-all. |
| `ef727447` | upstream `bb7c3e10` (#339) | `biased_byteify()` cast a negative float to `uint8_t`, which is undefined behaviour. x86 wraps the value, but WebAssembly saturates it to 0, so on wasm no target passed the MSV filter. | `miint/check.sh` `ubsan-float-cast` (`b6bf68d6`): before, "p7_oprofile.c:672: -4 is outside the range of representable values of type 'unsigned char'". On x86, output is unchanged. |
| `b6bf68d6` | miint (check only) | Adds `miint/check.sh` and its first check, `ubsan-float-cast`. | Itself. |
| `ffc4d187` | upstream `d92891e0` (#341) | `p7_hmm_SetConsensus()` read out of bounds for a single-sequence model with degenerate residues. | `utest_single_consensus` (`f98a0a5c`): before, the consensus came back lower case and valgrind reported an invalid read. |
| `f98a0a5c` | miint (test only) | `utest_single_consensus`. | Itself. |
| `538f3db7` | upstream `a37e75bb` (#348) | Off-by-one in `is_multidomain_region()`: a domain starting at residue z was counted as starting after z. | `utest_multidomain_region` (`94805558`): before, "one domain, 5..5, seen as multidomain". |
| `94805558` | miint (test only) | `p7_domaindef.c` gets a test driver, registered in `src/Makefile.in` and `testsuite/testsuite.sqc` (a level-1 exercise and a level-3 valgrind run), with `utest_multidomain_region`. | Itself. |
| `47de2062` | upstream `37f71489` (#350) | The parsers reject a model length M above `p7_MAXM` (100000, now in `p7_config.h.in`; `a2d6b3ab` raises it to 1M). Upstream's concern: an adversarial file could otherwise cause a buffer overflow. | Upstream's `utest_bad_M`. |
| `07772e14` | upstream `64949bfc` (#320) | Zeroes `fwd_emissions_arr` in nhmmer's pipeline, an uninitialized read reported by MSan. | None possible here. There is no clang/MSan on the build host, and before the fix valgrind finds nothing on the tutorial nhmmer run. nhmmer's output is identical before and after. |
| `d396f20e` | miint | Process exits become error returns on in-process paths. `reparameterize_model()`'s `p7_Fail()` becomes `ESL_EXCEPTION()`, and its two callers that pass a sequence check the status. Six scan-branch `esl_fatal("allocation failure")` calls in `p7_Pipeline()` and `p7_pli_postViterbi_LongTarget()` become `ESL_EXCEPTION(eslEMEM, …)`. Both `p7_tophits_CreateNextHit()` calls check their status. | `miint/check.sh` `fatal-audit`: 11 sites before, 0 after. These are out-of-memory and can't-happen paths, so an audit stands in for a test. |
| `3581125d` | miint | Adds `p7_hit_IsDuplicateDomain(const P7_HIT *hit, int d)` (declared in `hmmer.h`). It gives bug #h74's verdict for one hit, the domain that `p7_tophits_Threshold()`'s static `workaround_bug_h74()` would hide, without side effects. duckdb-miint streams domains and never calls `Threshold()`. | `utest_duplicate_domains`: fixed cases, `noverlaps == 0`, NaN scores, then 500 random hits compared against what `workaround_bug_h74()` actually hides. |
| `ad7e3429` | miint | `read_asc20hmm()` (HMMER2.0 profiles) rejects a missing or unknown `ALPH` with `eslEFORMAT`. Before, it segfaulted on a NULL alphabet. After `d06a8037` it also returned `eslOK` with no model for an unknown `ALPH`, because `ESL_XFAIL(status, …)` ran while `status` was still `eslOK`. Upstream develop has the same line. | `utest_bad_h2_header`: before, a segfault in `read_asc20hmm()`; with only the `eslOK` line reverted, "status 0, not eslEFORMAT". |
| `11ab5805` | miint | `impl_sse/decoding.c` includes `<emmintrin.h>`, not `<x86intrin.h>`, which exists only on x86. | `miint/check.sh` `emcc-build`: before, the build failed at `decoding.o`. |
| `66d3a8fb` | miint | FTZ/DAZ are never set. `configure.ac` loses its FTZ probe, so `HAVE_FLUSH_ZERO_MODE` is never defined. `impl_Init()` set DAZ in any SSE3 build (`-msse3`, or any `-march` that implies it), whatever configure decided; it now also requires `HAVE_DENORMALS_ZERO_MODE`, which nothing defines. | `miint/check.sh` `ftz-daz-off`: "FTZ on, DAZ on" before; "FTZ off, DAZ on" after the configure change alone; pass after both. |
| `0f4f0974` | miint (test only) | `p7_hmmd_search_stats_utest` aborted in about 0.6% of runs: its clock-seeded generator sometimes asked `ESL_ALLOC` for a zero-length `hit_offsets` array, which Easel treats as an exception. It now makes an array only when `nhits > 0`, the only case the serialized form can represent. The code under test (hmmpgmd's) is unchanged. Stock 3.4 and upstream develop have the same test. | With the clock seed replaced by fixed seeds 1–3000: 17 aborts before, 0 after. |
| `109f4e48` | miint | Points the submodule at Easel with upstream `3fd1f3f`: `esl_sq_Copy()` copies a NULL markup tag or annotation as NULL. | Easel's `utest_CopyNullMarkup`. |
| `5d376721` | miint (tests only) | The tests for the five parser patches below, which each fail before their patch. `fatal-audit` gains the read path (below). | Each test fails before its patch, with the output given in that patch's row. |
| `dbabbcf7` | miint | `read_asc30hmm()` rejects a GA, TC or NC line ahead of the ALPH line with `eslEFORMAT`. A cutoff line holds one value for a DNA or RNA model and two otherwise, so the parser reads the alphabet type there; before ALPH that alphabet was NULL. | `utest_cutoff_before_alph`: before, a segfault. |
| `03533844` | miint | `read_asc30hmm()` rejects `ALPH custom` with `eslEFORMAT`. `esl_abc_EncodeType()` maps "custom" to `eslNONSTANDARD`, not `eslUNKNOWN`, and `esl_alphabet_Create()` then called `esl_fatal()`, exiting the process. | `utest_bad_header`: before, an exit with "bad alphabet type: unrecognized". |
| `783504b5` | miint | Both text parsers check for a LENG line before `p7_hmm_CreateBody()`, which throws on M=0. The check used to run only after the body was parsed. | `utest_bad_header` and `utest_bad_h2_header`: before, an abort with "model length M=0 out of range 1..100000". |
| `a97dc15c` | miint | `read_asc20hmm()` requires a NULE line. Without one, the null emissions that convert a HMMER2 profile's match scores were used uninitialized. | `utest_bad_h2_header`: before, calibration aborted on "forward score is NaN"; valgrind traces the uninitialised values to `read_asc20hmm()`'s stack. |
| `cfa5ea0e` | miint | `read_asc30hmm()` rejects an MM line in a file older than HMMER3/f. Only 3/f files carry the per-node MM column, so in an older file `MM yes` left `mm[1..M]` uninitialized, and the read returned `eslOK`. | `utest_mm_before_3f`: before, "status 0, not eslEFORMAT". |
| `8bf63add` | miint | Points the submodule at Easel without `register` in `esl_neon.h` and `esl_sse.h`. C++17 removed the storage class, and Clang rejected it when duckdb-miint's C++ code included `hmmer.h`. | Easel's `miint/check.sh` `cxx17-simd-header`; HMMER's and Easel's `make check` on arm64 (NEON). |
| `ab908656` | miint (test only) | Tests for unchecked numbers, and for dice profiles. `utest_bad_number` (HMMER3/f amino and DNA, 3/a amino) and `utest_bad_h2_number` (HMMER2 amino and DNA) put `xx`, `nan`, `inf`, `-inf` or `1.5x` into one field at a time: each cutoff, each STATS form, COMPO, and the node lines (HMMER2 scores also take `12.5` and `5x`; cutoffs and STATS also `*`). Each must give `eslEFORMAT`, no model, and a message naming the field and, on a node line, the node. A cutoff ending in `;` (Pfam's form), and `*` and `1e1` on a match line, must still read. `utest_dice_alphabet` reads two dice profiles from one file. | Each fails before its patch: 426 bad values read as a model, and a dice profile read as coins. |
| `4ec86f72` | miint | Both text parsers check the numbers they read: cutoffs, STATS values, COMPO, every probability on a node line, and HMMER2's NULE, begin-line, match and transition scores. They used `atof()` and `atoi()`, unchecked: `xx` read as 0 (on a HMMER3 node line, a probability of 1), `1.5x` as 1.5, `nan` and `inf` as themselves, and HMMER2's `12.5` as 12. A value must now be the whole token, finite and within a float (an `int` for a HMMER2 score), or `*` where HMMER writes it; a cutoff may end in `;`. A failure is `eslEFORMAT` naming the field. A valid number reads to the same float as before. Upstream develop is the same. | `utest_bad_number`, `utest_bad_h2_number`. |
| `13401950` | miint | Points the submodule at Easel whose `create_dice()` sets `eslDICE`. It set `eslCOINS`, so a dice profile read as coins, and a second dice profile in the same file failed the alphabet-match check. | `utest_dice_alphabet`; Easel's `utest_toy_types`. |
| `9a91cb26` | miint; upstream `81b51263` (#359) | `p7_omx_GrowTo()` leaves the matrix usable when a reallocation fails. It can move `dp_mem` before a later reallocation fails; the row pointers then point into the freed block while `validR` still counts them, so the next call for a size within `validR` returned early and the DP routines used freed memory. On error it now sets `validR` to 0, so the next call resets them (SSE, NEON, VMX). `p7_Pipeline()` and `p7_domaindef_ByPosteriorHeuristics()` check its status; the latter restores the model's mode and length first. Upstream merged it as #359 (`364fd0df`); `3ceaa90b` does the same for `p7_gmx_GrowTo()`. | `p7_omx_utest` (`2dffd10b`): 4 of 6 cases failed before. `alloc-failure`: 18 of 19 and 36 of 42 injections failed before, 6 and 24 after. |
| `2dffd10b` | miint (tests only) | `p7_omx_utest`, whose `utest_GrowTo_failure` fails each reallocation in `p7_omx_GrowTo()` in turn, then checks that the matrix can be grown again and used. Its `realloc()` goes through a shim in the test driver that fails a chosen call and moves every other block. The `alloc-failure` and `alloc-failure-asan` checks (below). | Each fails before the patches around it. |
| `a8caf38f` | miint | `p7_bg_FilterScore()` returns `eslEMEM` when `esl_hmx_Create()` fails; it ran the Forward on the NULL. Its four callers check it, and `p7_pli_postSSV_LongTarget()` returns `p7_pli_postViterbi_LongTarget()`'s status instead of dropping it. | `alloc-failure`: 6 and 24 injections failed before, 2 and 20 after. |
| `5529c973` | miint; upstream `5fbaad0f` (#359) | `p7_alidisplay_Create()`'s error path frees `ad->mem` and `ad`. It called `p7_alidisplay_Destroy()`, which takes a NULL `ad->mem` for a deserialized display and frees each field, none set yet. `3ceaa90b` replaces this with upstream's own fix. | `alloc-failure`, with `d0d1ee95`: the crash moved to the caller. |
| `d0d1ee95` | miint | `rescore_isolated_domain()` checks `p7_Forward()`, `p7_Backward()`, `p7_OptimalAccuracy()`, `p7_OATrace()` and `p7_alidisplay_Create()`; it crashed on a NULL display. Its error path frees a display already made, and its callers return its errors (`eslFAIL`, no domain identified, is still normal). | `alloc-failure`: 2 and 20 injections failed before, 0 and 2 after. |
| `1820dfff` | miint | `region_trace_ensemble()` checks the stochastic traces, the trace index, `p7_spensemble_Add()` and `p7_spensemble_Cluster()`, and its caller the Forward before it. A failed clustering left no clusters, and the search returned `eslOK` without the region's domains. | `alloc-failure` and `alloc-failure-asan` pass; 0 and 2 injections failed before. |
| `328d0f34` | miint (tool only) | `miint/oracle_hmmsearch.c`, duckdb-miint's parity oracle for the search (see "Building the parity oracle"). | — |
| `acbbc9d3` | miint (tests only) | Tests for nhmmer's long-target search, which duckdb-miint runs in process: the `longtarget-scratch`, `tophits-reuse-decl` and `maxlength-link` checks; `fatal-audit` gains the long-target functions and the calls whose status they drop, and lists a function it can't find instead of stopping; `alloc-failure` and `alloc-failure-asan` gain a long-target pair (`alloc_failure_check --long`). | Each fails before the patches that follow, with the output in their rows. |
| `62ee5966` | miint | `hmmer.h` declares `p7_tophits_Reuse()`, which `p7_tophits.c` defines and duckdb-miint uses to empty a hit list between searches. duckdb-miint declared it itself. | `tophits-reuse-decl`: before, "implicit declaration of function 'p7_tophits_Reuse'". |
| `fbc76f80` | miint | `p7_Builder_MaxLength()` moves, unchanged, from `p7_builder.c` to `src/p7_maxlength.c`, so that a program can compute a model's MAXL without linking the model builder, whose file needs the rest of the builder and Easel's MSA weighting, clustering and score matrices. duckdb-miint computes MAXL, as nhmmer does, for a model without one. | `maxlength-link`: before, "undefined reference to `p7_Builder_MaxLength'". |
| `553aab47` | miint (replaced by `272618e0`) | `p7_Pipeline_LongTarget()` keeps its scratch in the pipeline (`pli->lt_objs`, freed by `p7_pipeline_Destroy()`): the first call makes it, a larger model grows the emission array, which is zeroed only then. Each call allocated it, zeroed the emission array and allocated an optimized profile it never used, about 7% of nhmmer's time on reads. Nothing carries from one call to the next (the function's comment says why). The sequence container keeps its own residue buffer, where the error path freed a dangling one. | `longtarget-scratch`: before, each of 4 later calls with one pipeline allocated the scratch again. nhmmer's output unchanged (below). |
| `147d67a4` | miint | The long-target search returns each failed allocation as `eslEMEM`, leaving the pipeline, the model and the background as a new search needs them. The long-target functions check `p7_hmmwindow_init()`, `p7_hmmwindow_new()`, `p7_omx_GrowTo()`, both long-target filters (which now return `eslEMEM` when their window list can't grow, SSE and NEON) and `p7_hmm_ScoreDataComputeRest()`; `p7_hmmwindow_new()` updates the list's size only once it has grown; `p7_pli_postViterbi_LongTarget()` hands each domain's display to its hit, so `p7_domaindef_Reuse()` doesn't free it again after an error; `rescore_isolated_domain()` undoes its reparameterization of the background and the model on an error; `p7_hmm_ScoreDataComputeRest()` no longer destroys the caller's score data on an error, and `p7_hmm_ScoreDataCreate()` checks `scoredata_GetSSVScoreArrays()`. | `fatal-audit`: 15 sites before, 0 after. `alloc-failure`'s long-target pair: 33 of 116 injections failed before (128 of 131 before `553aab47`), 0 after; the same under `alloc-failure-asan`. |
| `bfa66d75` | miint (tests only) | `alloc-failure` and `alloc-failure-asan` also fail each allocation of `p7_pipeline_Create()` in turn, for every pair: each must give NULL, and a new pipeline must then search as before. duckdb-miint makes a pipeline per thread. | Fails before `73b976c5`: 58 of 59 injections per pair (30 crashed, 28 returned a pipeline missing a part). |
| `73b976c5` | miint | `p7_pipeline_Create()` and `p7_domaindef_Create()` set every field their `Destroy()` frees before their first error exit, where an early failure freed garbage. `p7_pipeline_Create()` checks `esl_randomness_CreateFast()` and `p7_domaindef_Create()`, which checks its trace ensemble and its two traces: each returned a pipeline without the part. Upstream develop is the same. | `alloc-failure`: 0 of the 59 fail. |
| `2d1eee90` | miint (tool only) | `miint/oracle_nhmmer.c`, duckdb-miint's parity oracle for the long-target search (see "Building the parity oracle"). | Agrees with `nhmmer --cpu 0` on 28 cases, below. |
| `ec9743ee` | miint (tests only) | `longtarget-scratch` asserts the change proposed upstream instead of `553aab47`'s. A call in which SSV finds no windows (a random 150-residue sequence, as in nearly all of a read's calls) allocates and zeroes none of the scratch, the first call included; a call that finds windows allocates no optimized profile, and finds the first call's hits on its strand. | Fails before `272618e0`: the first call without windows allocated the scratch and zeroed the emission array. Stock 3.4 fails all 12 calls. |
| `272618e0` | miint; upstream `08d08a0c` (#363) | `p7_Pipeline_LongTarget()` allocates its scratch only when SSV finds windows, and no longer allocates the optimized profile it never read. It replaces `553aab47`, so that the fork carries the change proposed upstream rather than a different one. On upstream `develop`, nhmmer `--cpu 0` with Rfam's eight rRNA models took 8.6% less time on 500000 reads and 1.0% less on eight genomes, with the same hits. | `longtarget-scratch` passes. `alloc-failure` fails until `1c51fcee`. |
| `1c51fcee` | miint | The allocations `272618e0` moved are checked: `p7_bg_Clone()` and `esl_sq_CreateDigital()`; the score and emission arrays are NULL before they are allocated; and the sequence container's residue pointer is NULL once the function frees the buffer, so that the error path doesn't free it again. Upstream's follow-up `abb1a37e` makes the same fix; `4345bf7d` takes its lines. | `alloc-failure` and `alloc-failure-asan`: 98 and 99 of the long-target pair's 175 injections crashed before, none after. |
| `1f729046` | miint (tests only) | `p7_gmx_utest`'s `utest_GrowTo_failure`, `p7_omx_utest`'s test of that name for the generic matrix; its `realloc()` goes through the same kind of shim, which moves blocks only for this test (`utest_GrowTo()` grows a matrix to 8.6G). `p7_hmmfile_utest`'s `utest_bad_maxl`: a MAXL must be a whole number from 1 to 20000000, or in a binary profile -1 ("no MAXL"); anything else is `eslEFORMAT` naming MAXL, in text and in binary. | Each fails before the commit named in its row below. |
| `a2d6b3ab` | upstream `53e54b1e` | `p7_MAXM` rises from 100000 to 1M. `p7_MAXL_LIMIT` (20 × `p7_MAXM`) bounds MAXL: the text parser reads it as a whole number from 1 to that, where `atoi()` read `5x` as 5 and a negative MAXL, or one past the limit, as itself; the binary and MSV-file readers take -1 or that range. `p7_Builder_MaxLength()`'s length bound becomes `MIN(20M, MAX(2M, 100000))`, as before for M up to 50000. Its `p7_builder.c` hunks are applied to `src/p7_maxlength.c`, where `fbc76f80` moved the function. | `utest_bad_maxl`: 8 of its 10 refusals read before (text -1, -3, 5x, 20000001 and 2147483648; binary 0, -3 and 20000001). Upstream's `utest_bad_M` follows `p7_MAXM`. |
| `3ceaa90b` | upstream `55df28b6` (#359's follow-up) | `p7_gmx_GrowTo()` sets `validR` to 0 on an error, as `9a91cb26` does in `p7_omx_GrowTo()`. duckdb-miint's searches don't use the generic matrix. `p7_alidisplay_Create()` sets every pointer to NULL before its first error exit and frees through `p7_alidisplay_Destroy()`, upstream's way of fixing what `5529c973` fixed. | `utest_GrowTo_failure` (generic): 2 of its 3 cases failed before. `alloc-failure` and `alloc-failure-asan` for the display. |
| `4345bf7d` | upstream `abb1a37e` (#363's follow-up) | The fix `1c51fcee` made, in upstream's lines: the conflict is resolved to them, keeping `147d67a4`'s check of `p7_hmmwindow_init()`, so only comments change. | `alloc-failure` and `alloc-failure-asan`, the long-target pair. |
| `ac5c8f4e` | miint (tool only) | `oracle_nhmmer` settles each profile before its search, as duckdb-miint's search does, unless `--nonull2` is given (see "`oracle_nhmmer`" below): nhmmer's profile otherwise carries state from one window to the next. | On 600 MADE1 copies, 115 of 1220 rows move in their last float bits; `oracle_check.sh` still agrees with `nhmmer --cpu 0` on all 28 cases. |
| `fd58106c` | miint (tool only) | `miint/oracle_hmmbuild.c`, duckdb-miint's parity oracle for building models (see "`oracle_hmmbuild`" below). | Its model files equal `hmmbuild`'s on 52 runs, below. |
| `3995a067` | miint (tests only) | Tests for the model builder, which duckdb-miint runs in process: `fatal-audit` gains the builder's path (and per-function must-check calls, and a bare call as an `if`'s body); `alloc-failure` and `alloc-failure-asan` gain `miint/alloc_failure_build_check.c` (see Testing). | Fail before the fixes that follow: `fatal-audit`, 7 sites; `alloc-failure`, 77 of 148 injections (globins4, PB weights), 1016 of 1109 (fn3, GSC weights), 34 of 102 (each single sequence), 5 of 34 (PB's sampling branch), most of them crashes. |
| `95d9e68d` | miint | `p7_hmm_Create()` returns NULL when `p7_hmm_CreateBody()` fails. It returned a model with no body, which `p7_hmm_Zero()`, `p7_hmm_CopyParameters()` (through `p7_hmm_Clone()`) and `p7_Seqmodel()` then wrote into. `p7_hmm_CreateBody()` sets each level-1 array's first pointer as soon as the array exists: a failure of the second or third array left the first's unset, for `p7_hmm_Destroy()` to free. Upstream develop is the same. | `fatal-audit`; `alloc-failure`: 12 injections crashed before on each build from an alignment, 6 on each single sequence. With only the `p7_hmm_Create()` change, 4 and 2 still crashed, in `p7_hmm_Destroy()`. |
| `4ac232cf` | miint | `p7_profile_Create()` sets `name`, `acc`, `desc` and `rsc[0]` to NULL before its first error exit; its error path freed them unset. duckdb-miint's searches make profiles too. Upstream develop is the same. | `alloc-failure`: 7 injections crashed before on each build. |
| `c2f78f3d` | miint | `p7_oprofile_Create()` does the same for `name`, `acc`, `desc`, `rf`, `mm`, `cs` and `consensus` (SSE, NEON, VMX). One injection corrupted the heap, and the next build crashed. Upstream develop is the same. | `alloc-failure`: 12 or 13 injections failed before on each build. |
| `224d1c22` | miint | `p7_trace_FauxFromMSA()` returns `eslEMEM` when `p7_trace_Create()` fails. It went to its error path with `status` still `eslOK`, freed every trace and returned `eslOK`, and `matassign2hmm()` passed the NULL traces to `p7_trace_Doctor()`. Upstream develop is the same. | `alloc-failure`: 40 injections crashed before on globins4, 980 on fn3 (a trace per sequence). |
| `64431f64` | miint | `annotate()`, in `p7_Builder()`, fails when `p7_hmm_SetName()` does, as it does for the accession and the description; it gave a model with no name, and `eslOK`. Upstream develop is the same. | `fatal-audit`; `alloc-failure`: 1 injection returned `eslOK` before on each build from an alignment. |
| `e8ee9a62` | miint | `p7_Seqmodel()` returns the status of `p7_hmm_SetName()`, `p7_hmm_AppendComlog()` and `p7_hmm_SetCtime()`, which it dropped. Upstream develop is the same. | `fatal-audit`; `alloc-failure`: 3 injections returned `eslOK` before on each single sequence. |
| `54d43c3f` | miint | `p7_builder_Create()` checks `esl_randomness_CreateFast()`; it returned a builder with no generator. Upstream develop is the same. | `alloc-failure`: 1 injection per run returned a builder before. |
| `b2ea6c06` | miint | `relative_weights()`, in `p7_Builder()`, checks `esl_msaweight_cfg_Create()`, whose result it wrote into. Upstream develop is the same. | `alloc-failure`: 1 injection crashed before on each build from an alignment. |
| `290b1580` | miint | `p7_builder_LoadScoreSystem()` returns an unexpected status from `esl_scorematrix_ProbifyGivenBG()` as it came, not as `eslEINVAL`, so a failed allocation no longer looks like a bad score matrix. Upstream develop is the same. | `alloc-failure`: 4 injections returned 11 (`eslEINVAL`) before on each single sequence. |
| `62224ba3` | miint | Points the submodule at the miint Easel with `4a54827`, `9a24c91` and `bc5033b`: `esl_msaweight_PB_adv()` and `esl_msaweight_GSC()` return their allocation failures (Easel's `miint/README.md`). | `fatal-audit`: 0 sites. `alloc-failure`: every builder injection passes. `alloc-failure-asan`: all but 2 of the single DNA sequence's 333, in `p7_Builder_MaxLength()`, which only that build reaches, and only because `p7_builder_Create()` leaves `w_len` and `w_beta` unset (upstream `5aaeb0b0` sets them). |
| `a773dabb` | upstream `5aaeb0b0` (iss #362), the `p7_builder.c` hunk only | `p7_builder_Create()` sets `w_len` to -1 and `w_beta` to `p7_DEFAULT_WINDOW_BETA`. It left both unset, so a caller that doesn't set them itself, as `hmmbuild` and nhmmer do, read uninitialized memory: on a fresh heap `w_beta` is 0 and MAXL is 4M, otherwise `p7_Builder_MaxLength()` runs with a garbage beta. duckdb-miint sets both. The commit's `nhmmer.c` hunk fixes a bug 3.4 never had (its `--w_beta` default is still NULL) and doesn't apply; its nhmmscan and man-page hunks aren't needed in process. | `alloc-failure`: the single DNA sequence's build makes 294 allocations natively, as under AddressSanitizer, where it made 63 (under AddressSanitizer with `malloc_fill_byte=0`, 63 too). 2 of them crash until `c89e81c8`. `make_hmmbuild_expected.sh` and `fixture_check.sh` in duckdb-miint: the 52 fixture runs are unchanged. |
| `c89e81c8` | miint | `p7_Builder_MaxLength()` sets each of `I`, `M` and `D`'s row pointers to NULL as soon as that array exists. It set them only after all three existed, so when the second or third allocation failed, its error path freed the first arrays' unset entries. Upstream develop is the same, in `p7_builder.c`, where the same change applies. | `alloc-failure` and `alloc-failure-asan`: the single DNA sequence's 333 injections pass; 2 crashed before. |

Housekeeping commits sit among them: `.gitignore` entries, a refactor of the parser tests' shared must-fail check
into `expect_eformat()`, this README, and a submodule bump for the Easel README.

On the tutorial examples, the fork's output is identical to stock 3.4's: `hmmsearch` on `globins4`, `fn3` and
`Pkinase`, and `nhmmer` on `MADE1`. The long-target commits (`acbbc9d3` to `73b976c5`, and `ec9743ee` to `1c51fcee`), and `1f729046` to `4345bf7d`, leave the output of `nhmmer`,
`hmmsearch` and `hmmbuild` as `36a8fb05`'s: byte for byte with `--cpu 0`, and line for line with `--cpu 4`, whose
`nhmmer` orders hits of equal score as its threads finish them, so that one build's runs can differ in order. The
inputs: the tutorial's pairs and alignments, `MADE1` without its MAXL line, 600 MADE1 copies in 650 kb (at two block
lengths), and eight Rfam rRNA models against 50000 reads and three bacterial genomes.

## Testing

```sh
autoconf && ./configure && make && make check    # Easel's 87 exercises, then HMMER's 308 (default level)
miint/check.sh                                   # the environment checks below; or name checks to run a subset
```

`make check` runs the unit tests above, because they live in HMMER's own test drivers, except `p7_omx_utest`: the
NEON and VMX implementations have no such test, so `testsuite.sqc` can't list it. After `make check`, run
`src/impl_sse/p7_omx_utest`. `miint/check.sh` (run from
any directory) covers the cases a test driver cannot set up for itself. It builds in `build-miint-*/`, which
`build-*` keeps out of git:

| Check | What it proves | Needs |
|---|---|---|
| `fatal-audit` | The functions listed below contain no process exit (`p7_Fail`, `p7_Die`, `esl_fatal`, `exit`, `abort`) and no bare call that drops a status that must be checked, alone or as the whole body of an `if` or `else`. | — |
| `ubsan-float-cast` | `hmmsearch` on the tutorial globins makes no out-of-range float-to-integer cast. | gcc or clang with `-fsanitize=float-cast-overflow` |
| `emcc-build` | Easel, libdivsufsort and `libhmmer.a` (with `impl_sse`) compile for WebAssembly with `--enable-sse` and `-msimd128 -msse -msse2`, and configure enabled the SSE code. | `emconfigure`/`emcc` on `PATH` (tested with emsdk 6.0.9 and 3.1.71) |
| `ftz-daz-off` | `impl_Init()` leaves FTZ and DAZ off. `miint/ftzdaz_check.c`, built with `-msse3` (the case where stock 3.4 set DAZ), calls it and reads MXCSR back. | an x86 host |
| `alloc-failure` | Each allocation of one `p7_Pipeline()` call, failed in turn by `miint/alloc_failure_check.c`, returns `eslEMEM` without a crash, and the pipeline, reused, then searches as a new one does. globins4 vs globins45 (19 allocations), and fn3 vs globins45 plus 7LESS_DROME (42). With `--long`, the same for one `p7_Pipeline_LongTarget()` call, with later searches on both strands: MADE1 vs residues 300001..306000 of `dna_target.fa` (116). For each pair, each of `p7_pipeline_Create()`'s 59 allocations then gives NULL, and a new pipeline searches as before. The model builder, by `miint/alloc_failure_build_check.c`: each allocation of one build, by a builder that has built the model once, failed in turn, returns `eslEMEM` without a crash, and the builder's next build equals a new builder's; then each of `p7_builder_Create()`'s 28, which must give NULL. The builds: globins4 under position-based weights (120 allocations), fn3 under Gerstein/Sonnhammer/Chothia weights (1081), one protein and one DNA sequence by `p7_SingleBuilder()` (63 for the protein, 294 for the DNA, whose build computes MAXL with `p7_Builder_MaxLength()`; then each of `p7_builder_LoadScoreSystem()`'s 11), and 50001 sequences under position-based weights, which then sample the consensus columns (the 6 allocations made in `esl_msaweight_PB_adv()`). | a linker with `--wrap` (GNU ld, lld) |
| `alloc-failure-asan` | The same under AddressSanitizer, which also catches a heap overflow or use after free that doesn't crash. | as above, and `-fsanitize=address` |
| `longtarget-scratch` | With one pipeline and MADE1 (`miint/longtarget_scratch_check.c`), six calls on alternating strands of a random 150-residue sequence, in which SSV finds no windows, allocate no block whose size grows with the model (the emission array, an optimized profile's blocks) and zero no emission array, the first call included. Then six calls on `dna_target.fa`, which has windows, allocate no optimized profile, and each finds the first call's hits on its strand. 3box, 2OG-FeII_Oxy_3-nt and MADE1, searched one after another on the same pipeline, each find what a new pipeline finds. | a linker with `--wrap` |
| `tophits-reuse-decl` | `hmmer.h` declares `p7_tophits_Reuse()`: `miint/tophits_reuse_decl.c` calls it with only `hmmer.h`, compiled with `-Werror=implicit-function-declaration`. | — |
| `maxlength-link` | `p7_Builder_MaxLength()` links against an archive of only the objects duckdb-miint compiles (`MIINT_SOURCES` in `miint/check.sh`, kept in step with duckdb-miint's `cmake/deps/hmmer.cmake`), and `miint/maxlength_check.c` gets MADE1's MAXL, 426, with and without the file's MAXL line. | — |

A missing tool prints `SKIP` with the reason, and the summary lists it again. The script exits 1 if any check
fails. Easel's environment checks are in `easel/miint/check.sh`. The two scripts' helpers (`pass`, `fail`, `skip`,
`step`) are duplicated on purpose: each fork stands alone.

### The fatal-audit function list

`fatal-audit` checks only the functions listed in `AUDIT_FUNCS` in `miint/check.sh`:

- `src/p7_domaindef.c`: `reparameterize_model`, `rescore_isolated_domain`
- `src/p7_pipeline.c`: `p7_Pipeline`, `p7_pli_postViterbi_LongTarget`
- `src/p7_hmmfile.c`: `p7_hmmfile_OpenBuffer`, `p7_hmmfile_Read`, `read_asc30hmm`, `read_asc20hmm`
- `src/p7_hmm.c`: `p7_hmm_CreateShell`, `p7_hmm_CreateBody`, `p7_hmm_SetConsensus`
- `src/evalues.c`: `p7_Calibrate` (a HMMER2 profile is calibrated on read)
- `src/p7_pipeline.c`: `p7_Pipeline_LongTarget`, `p7_pli_postSSV_LongTarget`, `p7_pli_ExtendAndMergeWindows`
- `src/p7_hmmwindow.c`: `p7_hmmwindow_init`, `p7_hmmwindow_new`
- `src/impl_sse/` and `src/impl_neon/`: `p7_SSVFilter_longtarget` (`msvfilter.c`), `p7_ViterbiFilter_longtarget`
  (`vitfilter.c`)
- `src/p7_scoredata.c`: `p7_hmm_ScoreDataCreate`, `scoredata_GetSSVScoreArrays`, `p7_hmm_ScoreDataComputeRest`
- `src/p7_maxlength.c`: `p7_Builder_MaxLength`
- `src/p7_builder.c`: `p7_builder_Create`, `p7_builder_LoadScoreSystem`, `p7_Builder`, `p7_SingleBuilder`, and the
  steps `validate_msa`, `relative_weights`, `build_model`, `effective_seqnumber`, `parameterize`, `annotate`,
  `calibrate`
- `src/p7_hmm.c`: `p7_hmm_Create`; `src/seqmodel.c`: `p7_Seqmodel`
- `easel/esl_msaweight.c`: `esl_msaweight_GSC`, `esl_msaweight_PB_adv`

The first four are the search paths patched first. The next eight are the profile parser that duckdb-miint reads
models with. Then come nhmmer's long-target search, and the model builder: its entry points, its steps, and the
functions on its path that dropped a status, Easel's among them (`easel/` is in this tree, and Easel's own
`miint/check.sh` has no such audit). As duckdb-miint reaches more of HMMER, each function it adds to its in-process
path joins this list, along with any must-check calls in `AUDIT_MUST_CHECK`. A call whose status must be checked in
one function only goes in that function's entry, as a third field (`<file>:<function>:<call>,...`): the builder's
`p7_hmm_SetName()`, `p7_hmm_AppendComlog()`, `p7_hmm_SetCtime()`, `p7_hmm_CreateBody()`,
`esl_tree_SetCladesizes()` and `consensus_by_sample()`. The profile parser drops `p7_hmm_SetName()`'s status (and
`p7_hmm_SetAccession()`'s and `p7_hmm_SetDescription()`'s) and is left so: duckdb-miint reports the exception the
failed call raises (`ThrowIfReadFailed()` in its `src/HmmerProfile.cpp`).

The builder's path was found by following its calls in the disassembly of an `-O0 -fno-inline` build (in
duckdb-miint's plan for building models): 320 functions from its entry points, none reaching a process exit on the
path duckdb-miint takes. `alloc-failure` covers the callees this list leaves out.

The check reads only the bodies of the functions listed, not their callees. It would not have caught the `ALPH
custom` exit (`03533844`), which happened one call down, inside Easel's `esl_alphabet_Create()`. That
`esl_fatal()` stays: the parser no longer passes it a type it rejects. The unit tests cover such cases.

### Why no `p7_Fail` handler

`p7_Fail()` and `p7_Die()` print and call `exit(1)`. Unlike Easel's exceptions, they have no handler a host can
replace. This fork does not add one. Neither function is declared no-return, and their callers carry on after
them as if they cannot return, so a handler that returned would let the callers run on with bad state. Instead,
each site duckdb-miint can reach becomes an error return (`d396f20e`). The other `p7_Fail()`/`esl_fatal()` sites
stay, because they are in programs' `main()`s, test drivers, or paths duckdb-miint does not run. `fatal-audit` keeps the reachable set clean.

Easel's `ESL_EXCEPTION()` still aborts when no handler is installed, as the command-line programs expect. An
in-process host must install one with `esl_exception_SetHandler()` before calling into HMMER.

## Known upstream bugs left alone

duckdb-miint reaches none of these, or guards against it itself, so none gets a patch here. Easel's are listed in
`easel/miint/README.md`.

- `p7_hmmfile.c:1272` (`read_asc30hmm()`) and `:1740` (`read_asc20hmm()`): reading a second model from a
  `p7_hmmfile_OpenBuffer()` handle calls `ftello(hfp->f)` with `hfp->f == NULL`, a segfault. Buffer mode sets
  neither `do_stdin` nor `do_gzip`, so the guard on that call doesn't apply. The only in-tree caller of
  `OpenBuffer()` (hmmpgmd) reads one model. duckdb-miint splits a file at its `//` lines and parses one model per
  buffer. Upstream develop is the same.
- `p7_hmmfile.c:1888` (`read_asc20hmm()`): if `p7_bg_Create()` fails (out of memory), the parser returns
  `eslOK` with no model. duckdb-miint treats an `eslOK` read that returns no model as an error.
- `p7_hmmfile.c:315`, in `open_engine()`'s search for a pressed `.h3m` beside the named file:
  `(status = esl_sprintf(...) != eslOK)` assigns the comparison, so on an allocation failure `status` is 1
  (`eslFAIL`), not `eslEMEM`. `p7_hmmfile_OpenBuffer()` never runs it. Upstream develop is the same.
- `impl_neon/impl_neon.h`'s `impl_Init()` has the same DAZ gate as stock `impl_sse.h` (`#ifdef
  _PMMINTRIN_H_INCLUDED`). `<pmmintrin.h>` is an x86 header, so on ARM the gate never fires.

## Building the parity oracle

duckdb-miint's parity tests compare its results with this fork's command-line programs, built with default
configure settings:

```sh
git clone --recurse-submodules -b v3.4-miint https://github.com/the-miint/hmmer.git
cd hmmer
git checkout <commit duckdb-miint pins> && git submodule update
autoconf && ./configure && make -j
```

The programs are `src/hmmsearch`, `src/nhmmer` and `src/hmmbuild`. On x86 the defaults build the SSE
implementation with POSIX threads on.

- **HMMER never turns FTZ/DAZ on, whatever the architecture flags** (`-msse3`, `-march=native`, …).
  `miint/check.sh ftz-daz-off` proves it for `-msse3`, the case stock 3.4 got wrong. Only defining
  `HAVE_FLUSH_ZERO_MODE` or `HAVE_DENORMALS_ZERO_MODE` by hand turns them back on. Don't build the oracle with
  `-ffast-math` or `-Ofast`: with those, gcc (and some clang versions) link `crtfastmath.o`, which turns FTZ/DAZ
  on before `main()`.
- **In `hmmsearch`, a target's scores and domains do not depend on threads or target order.** `--seed` defaults
  to 42. With a nonzero seed, the pipeline resets its RNG to that seed before each stochastic trace ensemble
  (`region_trace_ensemble()`, `src/p7_domaindef.c`). So a target's domains depend neither on `--cpu` nor on the
  targets searched before it. `--seed 0` turns the reset off, and results are then not reproducible. `nhmmer`'s
  values do depend on the windows searched before, in their last bits (see "`oracle_nhmmer`").
- **The expected values are x86-64 values.** x86-64's baseline instruction set has no fused multiply-add, so
  there HMMER computes without one. On arm64 the compiler fuses multiply-adds, and HMMER's results move: up to
  0.0064 bits in a score on `oracle_hmmsearch`'s fixtures. Built with `-ffp-contract=off`, the arm64 oracle
  matches x86-64's bit for bit. An oracle built on arm64, or on x86-64 with `-mfma` or `-march=native`, gives
  that build's values, not the ones duckdb-miint's fixtures hold.

### `oracle_hmmsearch`

`hmmsearch` rounds what it prints, and prints only the domains it reports. `miint/oracle_hmmsearch.c` runs the
same pipeline: `hmmsearch`'s options, its `serial_loop()`, then the sort and the thresholds. For each reported
sequence, it prints every domain HMMER defined, each value at full precision (`%.17g`), as tab-separated
columns. The tests of duckdb-miint's `search_sequences_hmmsearch` take their expected values from it.

It differs from the CLI in one way, which `search_sequences_hmmsearch` shares: unless `-Z` is given, Z is the
number of target sequences from the start. The reported rows are the same either way. Build it in the tree above,
after `make`:

```sh
cc -O2 -Wall -Isrc -Ieasel -o oracle_hmmsearch miint/oracle_hmmsearch.c \
  src/libhmmer.a easel/libeasel.a libdivsufsort/libdivsufsort.a -lpthread -lm
./oracle_hmmsearch tutorial/fn3.hmm tutorial/7LESS_DROME
```

### `oracle_nhmmer`

`nhmmer` rounds what it prints. `miint/oracle_nhmmer.c` runs its serial search of an HMM file against a sequence
file (`serial_master()` and `serial_loop()`, as `--cpu 0` runs them), with `nhmmer`'s own option rows, and prints
each reported hit's columns at full precision: the hit's natural-log P-value before `log(N/W)` is added, its
P-value and E-value, score and bias in bits, inclusion, the mean posterior, and the model, alignment and envelope
intervals, half-open on the top strand, with the strand. Then, for checking, the target's length, the model's, N
and W. The tests of duckdb-miint's `search_sequences_nhmmer` take their expected values from it. Build it as
`oracle_hmmsearch`:

```sh
cc -O2 -Wall -Isrc -Ieasel -o oracle_nhmmer miint/oracle_nhmmer.c \
  src/libhmmer.a easel/libeasel.a libdivsufsort/libdivsufsort.a -lpthread -lm
./oracle_nhmmer tutorial/MADE1.hmm tutorial/dna_target.fa
```

At `2d1eee90`, `1c51fcee`, `4345bf7d` and `ac5c8f4e` it agrees with `nhmmer --cpu 0` from the same build at the precision `nhmmer` prints, on every
`--tblout` field but the description and on every field of the main output's hit annotation lines (inclusion and
the mean posterior among them), on 28 cases:
- `MADE1` against `dna_target.fa`, with and without the model's MAXL line;
- 600 MADE1 copies in 647 kb, at the default block length and at 50000, 50211 and 61001, and after a 100 kb
  sequence;
- Rfam's 5S model against three bacterial genomes;
- every search option duckdb-miint offers, as its `nhmmer` flag.

**It settles each profile first, which `nhmmer` doesn't.** `nhmmer`'s profile carries state from one window to the
next. To define a domain, the long-target pipeline rescales the profile's Forward emissions to the domain's
composition and then reverts them, recomputing them from the emission probabilities it took at the start of its call
(`reparameterize_model()`, `src/p7_domaindef.c`). The round trip moves a few emissions by an ULP or two, once (12 of
MADE1's 1440), and then leaves them: every one of Rfam 15.1's 4227 models reaches that fixed point within two
reverts. So `nhmmer` searches a model's windows up to its first domain definition with the profile as built and the
rest with the settled one, and a hit's last bits depend on the windows searched before it (in a threaded run, by the
same mechanism, on which blocks each worker took first). duckdb-miint searches blocks in any order, so it settles
each profile before the search, reverting as the pipeline does until a revert changes nothing, and since `ac5c8f4e`
the oracle does too, except under `--nonull2`, where `nhmmer` never rescales. Its rows then differ from `nhmmer --cpu
0`'s at full precision only in the call in which `nhmmer` first defines a domain: on the 600 copies, 115 of 1220
rows, by up to 23 float ULPs in the bias, 18 in the mean posterior and 2 in the score, with the same positions,
envelopes and inclusion.

A hit's values at full precision depend on where the windows fall. On the 600 copies after the 100 kb sequence,
95 of the 1220 hits differ in their last float bits between `--block_length 50000` and the default, and their
printed values agree. So duckdb-miint compares against the oracle run with the block length the search used. N
does not depend on it: it is the residues searched, once per strand.

### `oracle_hmmbuild`

`hmmbuild` writes each model as text, which rounds every probability. `miint/oracle_hmmbuild.c` runs `hmmbuild`'s
serial path (`main()`, `usual_master()` and `serial_loop()`, as `--cpu 0` runs them) with `hmmbuild`'s own option
rows but `-o`, `-O`, `--cpu`, `--mpi` and `--stall`. It writes each model as `hmmbuild` does, and prints the
model's columns as duckdb-miint's `read_hmm` would read them, each real at `%.9g`: every one is a float, which nine
significant digits read back exactly. The tests of duckdb-miint's `build_hmm` take their expected values from it.
Build it as `oracle_hmmsearch`:

```sh
cc -O2 -Wall -Isrc -Ieasel -o oracle_hmmbuild miint/oracle_hmmbuild.c \
  src/libhmmer.a easel/libeasel.a libdivsufsort/libdivsufsort.a -lpthread -lm
./oracle_hmmbuild --amino -n globins4 globins4.hmm tutorial/globins4.sto
```

At `fd58106c` its model files equal `hmmbuild`'s from the same build, byte for byte but the `DATE` line, on the 52
runs of duckdb-miint's `data/hmmer/make_hmmbuild_expected.sh`: the tutorial's four alignments as aligned FASTA, fn3
reversed, one-sequence alignments (protein, protein with degenerate residues, DNA), fragments, missing data at
sequence ends, lower case and every gap character, an all-gap column, DNA with `U` and RNA, and each `hmmbuild`
option duckdb-miint offers. Its rows equal `read_hmm` of `hmmbuild`'s files at the precision `hmmbuild` prints.
duckdb-miint refuses `--eset 0`, which it would otherwise offer: `hmmbuild` writes that model's `EFFN 0.000000`,
and HMMER's own parser refuses it (it takes only EFFN > 0), so `hmmsearch` can't read the file.

**Under `--singlemx`, `hmmbuild` changes many-sequence models too.** `p7_builder_LoadScoreSystem()` stores the gap
probabilities in the builder, the alphabet's defaults (0.02 and 0.4 for protein, 0.03125 and 0.75 for DNA and
RNA) when `--popen` and `--pextend` are not given. `serial_loop()` then overwrites the transitions of every model
built from more than one sequence with them (`apply_fixed_gap_params()`), as `--popen 0.02 --pextend 0.4` would:
on globins4 the two files are identical. The oracle does as `hmmbuild` does.
