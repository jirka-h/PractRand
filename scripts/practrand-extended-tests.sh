#!/usr/bin/env bash
# practrand-extended-tests.sh - extended validation suite for PractRand 0.96
#
# Runs the core-battery sanity checks plus the expanded-battery,
# multithreaded and negative-control paths that the Fedora %check does not
# cover.  Exits non-zero if any check fails.
#
# Usage: [BIN_DIR=...] [LEN=...] [EXT_LEN=...] [TE=...] [VALGRIND=...] ./scripts/practrand-extended-tests.sh
#   BIN_DIR   directory with the practrand tools; default: <repo>/build then <repo>/bin
#   LEN       core battery test length   (default 512M; digits plus one of K, M, G;
#             the count must be a power of two, validated before anything runs)
#   EXT_LEN   expanded battery length    (default 1G, same format)
#   TE        expanded battery level     (default 1)
#   VALGRIND  run the valgrind smoke test when valgrind is available (default 1)
#
# The negative:constant-low-weight control also needs python3 (skipped when
# absent).  A check passes only if the run exits 0, never aborted with
# "garbage p-value", printed its final checkpoint at the requested -tlmax
# (expected-fail checks may stop at their first catastrophically failed
# checkpoint instead), shows no FAIL or VERY SUSPICIOUS verdicts when
# passing, and shows FAIL or VERY SUSPICIOUS verdicts when expected to fail.

set -u

BIN_DIR=${BIN_DIR:-}
if [ -z "$BIN_DIR" ]; then
	_r=$(cd "$(dirname "$0")/.." && pwd)
	for _d in "$_r/build" "$_r/bin"; do
		[ -x "$_d/RNG_test" ] && BIN_DIR=$_d && break
	done
fi
T=$BIN_DIR/RNG_test
O=$BIN_DIR/RNG_output
for b in "$T" "$O"; do
	[ -n "$BIN_DIR" ] && [ -x "$b" ] || { echo "FATAL: $b not found or not executable (build via unix/Makefile or set BIN_DIR)"; exit 2; }
done

command -v awk >/dev/null 2>&1 || { echo "FATAL: awk is required (length validation)"; exit 2; }

LEN=${LEN:-512M}
EXT_LEN=${EXT_LEN:-1G}
TE=${TE:-1}
VALGRIND=${VALGRIND:-1}

# exponent N of a byte length like 512M -> 29; the numeric part must be a
# plain digit string and a power of two (round-and-verify, not floating-point
# equality; non-finite or huge values are rejected before any loop runs)
len_exp() {
	local n=$1
	local num=${n%[KMG]}
	local unit=${n: -1}
	local u
	case $unit in
		K) u=10 ;; M) u=20 ;; G) u=30 ;;
		*) return 1 ;;
	esac
	case $num in
		''|*[!0-9]*) return 1 ;;
	esac
	awk -v n="$num" -v u="$u" 'BEGIN{
		if (n <= 0 || n != n || n + n == n || n > 2^53) exit 1
		e = int(u + log(n) / log(2) + 0.5)
		if (e > 63) exit 1
		v = 1
		for (i = 0; i < e - u; i++) v *= 2
		if (v == n && e >= u) { printf "%d", e; exit 0 }
		exit 1
	}' || return 1
	return 0
}

for v in LEN EXT_LEN; do
	if ! len_exp "${!v}" >/dev/null; then
		echo "FATAL: $v=${!v} is not a valid length (digits plus one of K/M/G, power-of-two count)"
		exit 2
	fi
done

WORK=$(mktemp -d /tmp/practrand-extended.XXXXXX)
trap 'rm -rf "$WORK"' EXIT
FAILED=0

# name expect(pass|fail) lenstr command...
run_check() {
	local name=$1 expect=$2 lenstr=$3
	shift 3
	local log="$WORK/$name.log" rc tok got exp
	echo "== $name"
	"$@" >"$log" 2>&1
	rc=$?
	if grep -q "garbage p-value" "$log"; then
		echo "   FAIL (garbage p-value abort)"; FAILED=1
		sed 's/^/     /' "$log" | tail -5; return
	fi
	if [ "$rc" -ne 0 ]; then
		echo "   FAIL (exit code $rc)"; FAILED=1
		sed 's/^/     /' "$log" | tail -5; return
	fi
	if grep -q "error reading from file" "$log"; then
		echo "   FAIL (stream ended early; producer died?)"; FAILED=1
		sed 's/^/     /' "$log" | tail -5; return
	fi
	tok=$(grep -aoE '2\^[0-9]+ bytes' "$log" | tail -1)
	got=${tok%% bytes*}; got=${got#2^}
	if [ "$expect" = pass ]; then
		# a passing run must have reached its full -tlmax (early EOF or a
		# crash would otherwise look like success)
		exp=$(len_exp "$lenstr")
		if [ -z "$exp" ]; then
			echo "   FAIL (bad length spec $lenstr)"; FAILED=1; return
		fi
		if [ -z "$got" ] || [ "$got" != "$exp" ]; then
			echo "   FAIL (stopped at 2^${got:-none} bytes, expected 2^$exp)"; FAILED=1
			sed 's/^/     /' "$log" | tail -5; return
		fi
		if grep -qE "FAIL|VERY SUSPICIOUS" "$log"; then
			echo "   FAIL (unexpected FAIL/VERY SUSPICIOUS verdicts)"; FAILED=1
			sed 's/^/     /' "$log" | grep -aE "anomalies|SUSPICIOUS|FAIL" | tail -3; return
		fi
		echo "   PASS"
	else
		# a negative control may stop early at its first catastrophically
		# failed checkpoint; it just has to FAIL cleanly with no garbage
		if [ -z "$got" ]; then
			echo "   FAIL (no checkpoint reached)"; FAILED=1
			sed 's/^/     /' "$log" | tail -5; return
		fi
		if grep -qE "FAIL|VERY SUSPICIOUS" "$log"; then
			echo "   PASS (fails as expected)"
		else
			echo "   FAIL (expected FAIL/VERY SUSPICIOUS verdicts)"; FAILED=1
			sed 's/^/     /' "$log" | tail -5; return
		fi
	fi
	sed 's/^/     /' "$log" | grep -aE "anomalies|SUSPICIOUS|FAIL" | tail -2
}

echo "PractRand extended test suite"
echo "  binaries: $BIN_DIR"
echo "  core battery: $LEN, expanded battery: -te $TE at $EXT_LEN"
$T --version | head -1

# 1. good RNGs, core battery
for rng in jsf64 sfc64 mrsf64 mrc64; do
	run_check "core:$rng" pass "$LEN" "$T" "$rng" -tlmax "$LEN" -seed 1
done
run_check "core:hc256" pass 256M "$T" hc256 -tlmax 256M -seed 1

# 2. new 0.96 expression syntax
run_check "core:expression" pass 64M "$T" "xor(jsf32,AddToSeed(jsf32,1))" -tlmax 64M -seed 1

# 3. pipe path; the inf producer never runs short of data no matter LEN, and
#    with inf it prints no short-write notice on exit, so its stderr is left
#    unsilenced (startup errors stay visible in the log).  The producer is
#    seeded (RNG_output autoseeds a fresh entropy stream when the seed is
#    omitted, which made any verdict blip nondeterministic) with a seed
#    distinct from the other jsf64 checks so a seed-1-specific flaw cannot
#    hide behind three identical streams.
run_check "pipe:stdin32" pass "$LEN" bash -c '"$0" jsf64 inf 7 | "$1" stdin32 -tlmax "$2"' "$O" "$T" "$LEN"

# 4. expanded battery on a good RNG (NS3/DC7/LBGP backport validation)
run_check "expanded:jsf64:-te $TE" pass "$EXT_LEN" "$T" jsf64 -te "$TE" -tlmax "$EXT_LEN" -seed 1

# 5. expanded battery, heavily multithreaded (LBGP large-batch validation)
run_check "expanded:jsf64:-te 20 -multithreaded" pass 256M "$T" jsf64 -te 20 -multithreaded -tlmax 256M -seed 2

# 6. core battery, multithreaded
run_check "core:jsf64:-multithreaded" pass "$LEN" "$T" jsf64 -tlmax "$LEN" -multithreaded -seed 3

# 7. negative controls: must FAIL cleanly, no garbage p-value; every RNG_test
#    gets a -seed and piped producers are seeded so the printed verdict lines
#    are reproducible run to run (without -seed the internal known_good RNG
#    autoseeds and the expanded battery's classify128to8 output changes)
run_check "negative:xorshift64" fail 256M "$T" xorshift64 -tlmax 256M -seed 6
run_check "negative:piped-xorshift64-expanded" fail 256M \
	bash -c '"$0" xorshift64 inf 6 | "$1" stdin32 -te 1 -tlmax 256M -seed 6' "$O" "$T"
run_check "negative:all-zero-input" fail 256M \
	bash -c 'head -c 268435456 /dev/zero | "$0" stdin64 -tlmax 256M -seed 9' "$T"
# 7d. constant low-weight input drives the NS3 threshold cascade into the
# subnormal-CDF region (the guard added for the "garbage p-value" abort).
# Every 256-byte window weighs 216 bits (216 one-bit bytes then 40 zero
# bytes, periodic): the aligned windows weigh exactly 216, inside the
# guard-difference band for 2048-bit blocks (about t=212..236), and the
# threshold ratchet rests at 215 with the in-flight sample still held, so
# the final do_scoring sees a subnormal cdf with width >= 2 and count >= 1.
# -tlmaxonly (the parser's spelling; the usage text's -tlmax_only is an
# upstream doc bug) keeps end_on_failure from stopping the run after the
# first catastrophic checkpoint, so the guard-rejected sizes are exercised
# at full length.  Validated both ways: with the guard stack reverted this
# control aborts with garbage p-value, with the guard it runs the full
# 256M with clean FAIL verdicts.  The 216/40 periodicity gives the small
# sizes (si 0-2) only two or three distinct aligned window weights, so their
# core ranges end TYPE_UNKNOWN on this input; accept-path coverage at those
# sizes comes from the good-RNG expanded checks.
if command -v python3 >/dev/null 2>&1; then
	run_check "negative:constant-low-weight" fail 256M \
		bash -c 'python3 -c "
import sys
w = bytearray(256)
for i in range(216): w[i] = 1
sys.stdout.buffer.write(w * 1048576)
" | "$0" stdin64 -te 1 -tlmaxonly -tlmax 256M -seed 8' "$T"
else
	echo "== negative:constant-low-weight SKIP (python3 not available)"
fi

# 8. repeatability of piped runs with -seed: identical seeded data through a
#    real pipe must give byte-identical final checkpoints (time lines
#    stripped; earlier checkpoints may differ in count with machine speed).
#    Both runs must individually reach a clean 64M checkpoint first.
rep_ok=1
for i in 1 2; do
	"$O" sfc64 67108864 1 2>/dev/null | "$T" stdin32 -tlmax 64M -te 1 -seed 42 > "$WORK/rep$i.full" 2>&1
	rc=${PIPESTATUS[1]}
	if [ "$rc" -ne 0 ] || ! grep -aq '2\^26 bytes' "$WORK/rep$i.full" \
		|| grep -aq "garbage p-value" "$WORK/rep$i.full"; then
		echo "== repeatability:piped+seed    FAIL (run $i: exit $rc, no clean 64M checkpoint)"
		sed 's/^/     /' "$WORK/rep$i.full" | tail -5
		FAILED=1; rep_ok=0; break
	fi
	grep -av "time=" "$WORK/rep$i.full" \
		| awk '/^rng=/{block=""} {block = block $0 ORS} END{printf "%s", block}' > "$WORK/rep$i"
	# the verdict gate runs on the extracted final-checkpoint block only:
	# it is always displayed, while which EARLY checkpoints print depends on
	# machine speed (the default 2-second display gate), so grepping the
	# whole log would make this check machine-dependent
	if grep -aqE "FAIL|VERY SUSPICIOUS" "$WORK/rep$i"; then
		echo "== repeatability:piped+seed    FAIL (run $i: unclean 64M checkpoint: FAIL/VERY SUSPICIOUS verdicts)"
		sed 's/^/     /' "$WORK/rep$i" | tail -5
		FAILED=1; rep_ok=0; break
	fi
done
if [ "$rep_ok" = 1 ]; then
	if cmp -s "$WORK/rep1" "$WORK/rep2"; then
		echo "== repeatability:piped+seed    PASS (identical final checkpoint)"
	else
		echo "== repeatability:piped+seed    FAIL"; FAILED=1
	fi
fi

# 9. valgrind smoke (optional)
if [ "$VALGRIND" = 1 ] && command -v valgrind >/dev/null 2>&1; then
	run_check "valgrind:jsf64" pass 16M valgrind -q --error-exitcode=97 "$T" jsf64 -tlmax 16M -seed 5
else
	echo "== valgrind:jsf64              SKIP (valgrind not available)"
fi

echo
if [ "$FAILED" -eq 0 ]; then
	echo "ALL CHECKS PASSED"
else
	echo "SOME CHECKS FAILED"
fi
exit "$FAILED"
