# AGENTS.md — downstream maintenance guide for this PractRand fork

This file is for whoever (human or agent) updates this fork when a new
upstream PractRand release appears. Upstream releases are rare, so the
details below capture what was done for 0.96 and why, so the work does not
have to be rediscovered from scratch. Read this together with the git
history; the commits are referenced by subject, and the hashes below were
current as of 2026-12-23.

## Purpose and upstream relationship

- Upstream is https://sourceforge.net/projects/pracrand/ (author "orz").
  It has no version control repository; releases are zip files. Latest is
  PractRand 0.96 (2025-12-26):
  https://sourceforge.net/projects/pracrand/files/PractRand_0.96.zip/download
- This fork exists to maintain the Fedora `practrand` package
  (https://src.fedoraproject.org/rpms/practrand) and to carry the
  downstream fixes that Fedora needs but upstream has not released.
- The Fedora package builds from tag `0.96` in this repository:
  https://github.com/jirka-h/PractRand/archive/refs/tags/0.96.tar.gz
  The `refs/tags/` form is required because the branch and the tag are
  both named `0.96`; the shorter `archive/0.96/` URL returns an error page.
- **Do not move the `0.96` tag.** The Fedora `sources` file pins its
  SHA512. Move it only together with a Fedora `new-sources` upload and a
  new package release.
- Maintainer docs for Fedora packaging live in
  https://github.com/jirka-h/perfqe-agentic-sdlc (skill
  `fedora-package-maintenance`): dist-git uses your FAS username over SSH
  (not `git@`), lookaside uploads use kerberos, and EPEL/ELN target
  semantics are documented there.

## Layout of the fork

Upstream has no build system (its `installation.txt` says to compile all
`src/*.cpp`, `src/RNGs/*.cpp`, `src/RNGs/other/*.cpp` manually). The fork
adds, or keeps from the packaging work:

- `scripts/practrand-extended-tests.sh` — downstream validation suite.
- `doc/practrand-RNG_test.examples` — extra man page examples
  (0.96 RNGs, expression syntax, OpenSSL keystream generators, XOR
  combinator, whitening). Keep when re-importing.
- `unix/Makefile` — rewritten to use wildcards
  (`$(wildcard src/*.cpp src/RNGs/*.cpp src/RNGs/other/*.cpp)`) so
  upstream file churn cannot break it. 0.951-era explicit object lists
  broke on the 0.95 -> 0.96 split of `tests.cpp`, the `rng_internals.h`
  removal, and the RNGs directory reshuffle.
- `.gitignore` — ignores `bin`, `*.o`, and other build artifacts.
- The old prebuilt `bin/`, `lib/`, `*.o`, and `*.a` files that the 0.951
  tag shipped are deliberately gone; the tree now matches the upstream
  zip plus the files above.

## Downstream change inventory

Each item says what to check when a newer upstream release appears. If
upstream has integrated the fix, drop it. Otherwise re-apply and re-test.

### 1. Non-x86 build fixes (aarch64, ppc64le, s390x)

Upstream 0.96 added unconditional `#include <x86intrin.h>` under
`__GNUC__` and an unguarded `__rdtsc()` branch in
`src/platform_specifics.cpp`, plus unguarded x86 includes in
`tools/dummy_rng.h` and `tools/RNG_benchmark.cpp`. Non-x86 builds died on
`x86intrin.h: No such file or directory`. Fixed by guarding the includes
with `defined __i386__ || defined __x86_64__` and making
`high_resolution_time()` fall back to
`std::chrono::high_resolution_clock` off-x86. `src/RNGs/chacha.cpp` and
`src/RNGs/mrsf.cpp` were already MSVC-guarded correctly.

Commit: `f36dff2` (Guard x86-only intrinsics headers and rdtsc to x86
targets). On a new release, grep for `x86intrin.h`, `intrin.h`,
`__rdtsc`, `_mm_`, `__asm__` outside x86 guards, and check whether
upstream added its own guards before keeping this.

### 2. Test_calibration build fixes

- `1 << CHUNKY_L2` where `CHUNKY_L2` is 40 (an upstream mis-parenthesized
  ternary) overflows int in an enum initializer and g++ rejects it.
  Fixed by computing the same value in 64 bits. Only affects the
  `Test_calibration` tool; the Fedora spec does not build it, but
  `unix/Makefile` does. Commit: `de6d711`.
- `std::frexpl`/`std::ldexpl` are not declared under strict
  `-std=c++11` with some GCC versions (observed on GCC 11.5/RHEL 9).
  Use the C++11 overloads `std::frexp`/`std::ldexp`. Commit: `83f13b4`.

### 3. Stale recommended_rngs list

0.96 removed the xsm and rarns generators (their `REGISTER_RNG_0` lines
are commented out in `tools/RNG_from_name.h`) but left all six names in
`recommended_rngs[]`, so `--list_recommended_rngs` and
`RNG_output num_rngs_in_set recommended_rngs` advertised 27 names while
only 21 resolve. Removed the six names and documented why. Commit:
`9648784`. On every release, cross-check every name in
`recommended_rngs[]` against `RNG_from_name.h` registrations, because
upstream adds and removes RNGs in this list without cleaning the names.

### 4. NS3 subnormal-CDF guard (original, not from upstream)

`get_hamming_weight_chances()` stores probabilities as subnormal doubles
down to about 2^-1070 for tables above 128 bits (the 64- and 128-bit
tables use the exact long-double branch and never flush). On input whose
blocks carry a constant low Hamming weight, NearSeq3's threshold
cascade can rest in the subnormal band; the reciprocal
`1.0/(cdf[threshold] - filter_rate)` then overflows, every core-range
p-value becomes NaN, and `RNG_test` aborts with
`error: garbage p-value in test results` (test=NS3[5:hw:core]). The
guard in `NearSeq3::PerSizeData::do_scoring()` requires the denominator
to be at least 2^-1000 and `biased_mean_sqr > 0`, and treats the core
score as absent otherwise. Related hardening: `core_present` requires
`core_variance >= 2^-500` so decayed scores cannot NaN the skew; the
`hw:all-` row is skipped rather than aliased to `hw:both` when no core
score exists; `hw:core` is flagged `TYPE_UNKNOWN`.

Commits: `2716142`, `7ea1dec`, `3ab4432`, `9616785`, plus review
hardening in `3173f74`, `3f3571f`, `1a99e0c`.

The regression control is in
`scripts/practrand-extended-tests.sh` (negative:constant-low-weight): a
periodic 256-byte pattern with 216 one-bits per window drives the si=5
threshold cascade to rest at 215 with a subnormal cdf, run with
`-tlmaxonly` so the first catastrophic checkpoint does not cut it short.
Validated both ways: with the guard stack reverted this control aborts
with garbage p-value; with the guard it runs 256M with clean FAIL
verdicts; a delta revert of only the 2^-1000 bound does not abort
because the `biased_mean_sqr` belt independently rejects the NaN. Keep
this A/B validation when touching the guard or the test data.

### 5. Test-suite backports from planet36/PractRand

Steven Ward's fork (https://github.com/planet36/PractRand) found and
fixed several 0.96 test-suite bugs. Each was backported in its own
commit, translated to C++11. If a future upstream release includes any
of them, drop the corresponding commit:

| upstream commit | subject |
|-----------------|---------|
| 3159d864c8 | LBGP infinite recursion on batches >= 65536 blocks |
| 5325f34d81 | DC7 :indep NaN for extreme failures |
| 56a09239d5 | NS3 threshold dropped below 0 on degenerate input |
| 819a0dd074 | NS3 NaN core score for a single-Hamming-weight range |
| 9c3685e708 | NS3 infinite scores where cdf underflows |
| 128f551f1b | NearSeq2 WB& normalization, dof, p-value direction |
| 582c78eac6 | NS3 blocks at threshold weight at sizes 5 and 6 |
| 0ecfa795fd | NS3 hw:all- p-value mismatch with R |
| cf75afd908 | NS3 core score double normalization |
| d2dc9c0606 | NS3 gamma-fit p-values for skewed score sums |
| 43e09d494e | NS3 adjacent-sample covariance in hw:both variance |
| ac904fb53d | `-seed` also seeds the internal known_good RNG (piped runs) |
| 6446efb9f9 | FPF/64 sample misalignment (upstream ticket #25) |
| 06d5adc0cc | FPF duplicated condition |
| 31ff294b90 | FPF undefined shift in constructor |

The backports that add GCC attributes and `lgamma_r` (9c3685e708,
d2dc9c0606) also carry MSVC/MinGW guards added here:
`NS3_ATTR_COLD_NOINLINE`, `NS3_ATTR_ALWAYS_INLINE`, and the
`ns3_ln_gamma_positive()` fallback. Keep the guards in sync if
re-porting. The MSVC build claims in `doc/portability.txt` depend on
them.

### 6. Tool help text and man pages

- `tools/RNG_output.cpp` and `tools/RNG_benchmark.cpp` had extremely
  short `--help` output, and the Fedora man pages are generated from
  it with help2man. The help now documents the modes, seed format,
  benchmark columns (light-weight vs polymorphic wrappers), and
  examples. Commits: `7aecb98`, `e450c6b`, `52060e6`.
- `tools/RNG_test.cpp` documents single- vs multithreaded behavior:
  identical results at a given length, no thread-count option, one
  thread per test object, the main thread generating data serially,
  and the wall-clock-checkpoint display difference. Commits:
  `2c9600b`, `6954474`, `f98d0dd`, `52060e6`.
- The Fedora spec runs help2man with `--no-info`, because there is no
  Texinfo manual. The examples file uses `.nf`/`.fi` (groff otherwise
  fills and hyphenates commands, breaking copy-paste) and `\\time` (roff
  would eat the backslash). This is distro-side; upstream's docs have
  no man pages.

### 7. Validation tooling

- `scripts/practrand-extended-tests.sh` is downstream-only. It checks
  good RNGs, the 0.96 expression syntax, the pipe path, the expanded
  battery (`-te 1`, `-te 20 -multithreaded`), negative controls
  (xorshift64, piped xorshift64, all-zero input, constant low-weight
  input), piped `-seed` repeatability, and an optional valgrind smoke.
  It enforces exit code 0, no garbage p-value, a final checkpoint at
  `-tlmax` for passing runs, and FAIL/VERY SUSPICIOUS verdicts for
  negative controls. Keep it in sync with any new RNG names or tests.
- Soak results used for 0.96: about 112 GiB across jsf64 32G single and
  multithreaded, jsf64 16G `-te 1`, mrsf64/mrc64 16G, all clean; a
  16G `-te 1` multithreaded soak on aarch64 (1019 results, no
  anomalies).
- Cross-architecture determinism: all 30 registered generators
  (21 recommended plus 9 extra) produce byte-identical streams on
  ppc64le and x86_64; the same 21 recommended generators on aarch64.
  Re-run this for a new release with a fixed seed and SHA-256
  manifests; it catches type-width and shift bugs that a compile does
  not.
- `unix/Makefile` builds `Test_calibration`, which the Fedora spec does
  not. Keep it compiling under strict `-std=c++11`; GCC 11.5 exposed
  the `std::frexpl` problem there.

## Known upstream issues not fixed here (re-check on new releases)

- `DistC7:indep` consumes DistC6 sub-results even before DC6 calibration
  data applies; those sub-results are `TYPE_RAW` with a hard-coded
  p-value of 0.5, so `:indep` reports a quasi-constant value early in a
  run. The backported `log_pvalue` only fixes the underflow case.
- The rewritten `NearSeq2 WB&` chi-squared assumes independent buckets
  although cores overlap between adjacent word positions. NearSeq2 is
  currently commented out of every battery, so this path is dormant.
  Re-verify calibration before re-enabling it.
- `RNG_test`'s stdin reader exits 0 on EOF (`error reading from file`),
  so a truncated stream can look like success. The extended suite
  guards against it by requiring the final checkpoint; production use
  should too.
- `-tlmax_only` in the usage text is a typo for the parser's
  `-tlmaxonly`.
- `RNG_output` prints short-write diagnostics with fixed-size output
  counts; `inf` mode exits silently on SIGPIPE.

## How to import a new upstream release

1. Download the new zip into a fresh empty directory, list it, and
   compare the file list with the fork's `src/`, `include/`, `tools/`,
   `doc/`, `VisualC_net/`. Expect splits/renames/removals; upstream
   reorganizes freely.
2. In a branch, remove the old upstream-owned trees and copy the new
   ones in, preserving the fork-only files listed above. Keep
   `.gitignore` and `scripts/`.
3. Re-run the downstream change inventory item by item. Drop anything
   upstream fixed; re-apply the rest as separate commits with the same
   messages where possible.
4. Rebuild with the spec flags (`-std=c++11 -O3`), run the extended
   suite, then a multi-arch scratch build
   (`fedpkg scratch-build --srpm`) for all targets. For native
   non-x86 validation use the team's reserved POWER9/aarch64 boxes;
   the cross-arch manifest check is cheap and catches endianness and
   type-width bugs that a compile does not.
5. Update Fedora dist-git: `Version`/`Release`, `Source0` via the
   `refs/tags/<tag>` URL, changelog entry, `fedpkg new-sources`,
   commit, push all branches, `fedpkg build`, then Bodhi updates.
   Branch and target map: rawhide, f45, f44, epel9, epel10 (skip the
   epel10.x minor branches unless a build specific to a minor is
   needed). ELN is a separate target built from rawhide via buildsync;
   there are no eln9/eln10 branches.
6. Only move the `0.96` tag (or create the next release tag) after the
   package builds are validated; the Fedora `sources` file pins the
   tarball hash, so a moved tag requires another `new-sources` and
   rebuild.

## Fedora packaging notes

- dist-git: https://src.fedoraproject.org/rpms/practrand ; pushes go
  over ssh to `ssh://<fas-user>@pkgs.fedoraproject.org/rpms/practrand`
  (the username is your FAS username, **not** `git`).
- Kerberos (FEDORAPROJECT.ORG realm) is needed for koji and the
  lookaside cache; `fedpkg new-sources` uses it. SSH is needed for the
  git push. The two are independent: one can work while the other is
  broken.
- `fedpkg commit` is optional (plain `git commit` is equivalent), but
  `fedpkg build` builds what was pushed, and it checks remote-tracking
  refs; after pushing to a non-`origin` URL run `git fetch origin` to
  avoid a spurious "unpushed changes" error.
- `Epoch: 1` in the spec is required and must never be removed:
  upstream 0.951 means 0.95.1, and RPM version comparison sorts 0.951
  above 0.96 (GNU `sort -V` agrees). Without the epoch, dnf/rpm treat
  0.96 as a downgrade, and rpmdeplint `check/upgrade` fails (observed
  on the EPEL 10.3 update). Koji's NVR uniqueness check ignores the
  epoch, so rebuilding the same version-release requires a Release
  bump; the first epoch builds are `1:0.96-6.*`.
- s390x needs the endianness `sed` in `%prep`; docs are CRLF and use
  `dos2unix`; man pages are generated with
  `help2man --no-info --no-discard-stderr` (there is no Texinfo manual
  to reference).
