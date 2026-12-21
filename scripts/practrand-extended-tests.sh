#!/usr/bin/env bash
# practrand-extended-tests.sh - extended validation suite for PractRand 0.96
#
# Runs the core-battery sanity checks plus the expanded-battery,
# multithreaded and negative-control paths that the Fedora %check does not
# cover.  Exits non-zero if any check fails.
#
# Usage: [BIN_DIR=...] [LEN=...] [EXT_LEN=...] [TE=...] [VALGRIND=...] ./scripts/practrand-extended-tests.sh
#   BIN_DIR   directory with the practrand tools; default: <repo>/build then <repo>/bin
#   LEN       core battery test length   (default 512M, must be a power of two)
#   EXT_LEN   expanded battery length    (default 1G, must be a power of two)
#   TE        expanded battery level     (default 1)
#   VALGRIND  run the valgrind smoke test when valgrind is available (default 1)
#
# A check passes only if the run exits 0, never aborted with "garbage
# p-value", printed its final checkpoint at the requested -tlmax, and shows
# FAIL verdicts exactly when they are expected.  Good RNGs must show none,
# negative controls must show them.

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

LEN=${LEN:-512M}
EXT_LEN=${EXT_LEN:-1G}
TE=${TE:-1}
VALGRIND=${VALGRIND:-1}

# exponent N of a byte length like 512M -> 29 (power-of-two count required)
len_exp() {
	local n=$1
	local num=${n%[KMG]}
	local unit=${n: -1}
	local u
	case $unit in
		K) u=10 ;; M) u=20 ;; G) u=30 ;;
		*) return 1 ;;
	esac
	awk -v n="$num" -v u="$u" 'BEGIN{e=u+log(n)/log(2); if (e == int(e) && e > 0) printf "%d", e; else exit 1}'
}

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
		echo "   FAIL (garbage p-value abort)"; FAILED=1; return
	fi
	if [ "$rc" -ne 0 ]; then
		echo "   FAIL (exit code $rc)"; FAILED=1; return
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
			echo "   FAIL (stopped at 2^${got:-none} bytes, expected 2^$exp)"; FAILED=1; return
		fi
		if grep -q "FAIL" "$log"; then
			echo "   FAIL (unexpected FAIL verdicts)"; FAILED=1
		else
			echo "   PASS"
		fi
	else
		# a negative control may stop early at its first catastrophically
		# failed checkpoint; it just has to FAIL cleanly with no garbage
		if [ -z "$got" ]; then
			echo "   FAIL (no checkpoint reached)"; FAILED=1; return
		fi
		if grep -q "FAIL" "$log"; then
			echo "   PASS (fails as expected)"
		else
			echo "   FAIL (expected FAIL verdicts)"; FAILED=1
		fi
	fi
	sed 's/^/     /' "$log" | grep -aE "anomalies|FAIL" | tail -2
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

# 3. pipe path (RNG_output stderr silenced: it reports the expected EPIPE
#    when RNG_test exits at -tlmax first; inf lets LEN grow past any fixed size)
run_check "pipe:stdin32" pass "$LEN" bash -c '"$0" jsf64 inf 2>/dev/null | "$1" stdin32 -tlmax "$2"' "$O" "$T" "$LEN"

# 4. expanded battery on a good RNG (NS3/DC7/LBGP backport validation)
run_check "expanded:jsf64:-te $TE" pass "$EXT_LEN" "$T" jsf64 -te "$TE" -tlmax "$EXT_LEN" -seed 1

# 5. expanded battery, heavily multithreaded (LBGP large-batch validation)
run_check "expanded:jsf64:-te 20 -multithreaded" pass 256M "$T" jsf64 -te 20 -multithreaded -tlmax 256M -seed 2

# 6. core battery, multithreaded
run_check "core:jsf64:-multithreaded" pass "$LEN" "$T" jsf64 -tlmax "$LEN" -multithreaded -seed 3

# 7. negative controls: must FAIL cleanly, no garbage p-value
run_check "negative:xorshift64" fail 256M "$T" xorshift64 -tlmax 256M
run_check "negative:piped-xorshift64-expanded" fail 256M \
	bash -c '"$0" xorshift64 inf 2>/dev/null | "$1" stdin32 -te 1 -tlmax 256M' "$O" "$T"
run_check "negative:all-zero-input" fail 256M \
	bash -c 'head -c 268435456 /dev/zero | "$0" stdin64 -tlmax 256M' "$T"
run_check "negative:constant-low-weight" fail 256M \
	bash -c 'python3 -c "
import sys
w = bytearray(512)
for i in range(100): w[(i * 41 + 7) % 4096 // 8] |= 1 << ((i * 41 + 7) % 8)
sys.stdout.buffer.write(w * 524288)
" | "$0" stdin64 -te 1 -tlmax 256M' "$T"

# 8. repeatability of piped runs with -seed: identical seeded data through a
#    real pipe must give byte-identical final checkpoints (time lines stripped;
#    earlier checkpoints may differ in count with machine speed)
for i in 1 2; do
	"$O" sfc64 67108864 1 2>/dev/null | "$T" stdin32 -tlmax 64M -te 1 -seed 42 2>&1 \
		| grep -av "time=" | awk '/^rng=/{block=""} {block = block $0 ORS} END{printf "%s", block}' > "$WORK/rep$i"
done
if cmp -s "$WORK/rep1" "$WORK/rep2"; then
	echo "== repeatability:piped+seed    PASS (identical final checkpoint)"
else
	echo "== repeatability:piped+seed    FAIL"; FAILED=1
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
