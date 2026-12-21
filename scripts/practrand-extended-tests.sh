#!/usr/bin/env bash
# practrand-extended-tests.sh - extended validation suite for PractRand 0.96
#
# Runs the core-battery sanity checks plus the expanded-battery,
# multithreaded and negative-control paths that the Fedora %check does not
# cover. Exits non-zero if any check fails.
#
# Usage: [BIN_DIR=...] [LEN=...] [EXT_LEN=...] [SOAK=...] ./scripts/practrand-extended-tests.sh
#   BIN_DIR   directory with the three practrand tools (default: build dir next to this script's repo root)
#   LEN       core battery test length   (default 512M)
#   EXT_LEN   expanded battery length    (default 1G)
#   TE        expanded battery level     (default 1)
#   VALGRIND  run the valgrind smoke test when valgrind is available (default 1)
#
# Good RNGs must end "no anomalies", negative controls must FAIL cleanly,
# and no run may abort with "garbage p-value" (the failure mode fixed by
# the backported NS3/DC7/LBGP patches).

set -u

BIN_DIR=${BIN_DIR:-$(cd "$(dirname "$0")" && pwd)/../build}
LEN=${LEN:-512M}
EXT_LEN=${EXT_LEN:-1G}
TE=${TE:-1}
VALGRIND=${VALGRIND:-1}

T=$BIN_DIR/RNG_test
O=$BIN_DIR/RNG_output
for b in "$T" "$O"; do
	[ -x "$b" ] || { echo "FATAL: $b not found or not executable (set BIN_DIR)"; exit 2; }
done

WORK=$(mktemp -d /tmp/practrand-extended.XXXXXX)
trap 'rm -rf "$WORK"' EXIT
FAILED=0

run_check() {  # name, expect (pass|fail), command...
	local name=$1 expect=$2
	shift 2
	local log="$WORK/$name.log"
	echo "== $name"
	"$@" >"$log" 2>&1
	local rc=$?
	if grep -q "garbage p-value" "$log"; then
		echo "   FAIL (garbage p-value abort)"; FAILED=1; return
	fi
	if [ "$expect" = pass ]; then
		if tail -3 "$log" | grep -q "no anomalies"; then
			echo "   PASS"
		else
			echo "   FAIL (expected no anomalies)"; FAILED=1
		fi
	else
		if grep -q "FAIL" "$log"; then
			echo "   PASS (fails as expected)"
		else
			echo "   FAIL (expected FAIL verdicts)"; FAILED=1
		fi
	fi
	sed 's/^/     /' "$log" | tail -2
}

echo "PractRand extended test suite"
echo "  binaries: $BIN_DIR"
echo "  core battery: $LEN, expanded battery: -te $TE at $EXT_LEN"
$T --version | head -1

# 1. good RNGs, core battery
for rng in jsf64 sfc64 mrsf64 mrc64; do
	run_check "core:$rng" pass "$T" "$rng" -tlmax "$LEN" -seed 1
done
run_check "core:hc256" pass "$T" hc256 -tlmax 256M -seed 1

# 2. new 0.96 expression syntax
run_check "core:expression" pass "$T" "xor(jsf32,AddToSeed(jsf32,1))" -tlmax 64M

# 3. pipe path (RNG_output stderr silenced: it reports the expected EPIPE
#    when RNG_test exits at -tlmax first)
run_check "pipe:stdin32" pass bash -c "$O jsf64 536870912 2>/dev/null | $T stdin32 -tlmax $LEN"

# 4. expanded battery on a good RNG (NS3/DC7/LBGP backport validation)
run_check "expanded:jsf64:-te $TE" pass "$T" jsf64 -te "$TE" -tlmax "$EXT_LEN" -seed 1

# 5. expanded battery, heavily multithreaded (LBGP large-batch validation)
run_check "expanded:jsf64:-te 20 -multithreaded" pass "$T" jsf64 -te 20 -multithreaded -tlmax 256M -seed 2

# 6. core battery, multithreaded
run_check "core:jsf64:-multithreaded" pass "$T" jsf64 -tlmax "$LEN" -multithreaded -seed 3

# 7. negative controls: must FAIL cleanly, no garbage p-value
run_check "negative:xorshift64" fail "$T" xorshift64 -tlmax 256M
run_check "negative:piped-xorshift64-expanded" fail \
	bash -c "$O xorshift64 268435456 2>/dev/null | $T stdin32 -te 1 -tlmax 256M"
run_check "negative:all-zero-input" fail bash -c "head -c 268435456 /dev/zero | $T stdin64 -tlmax 256M"

# 8. repeatability of piped runs with -seed
$O sfc64 67108864 > "$WORK/fixed.bin" 2>/dev/null
$T stdin32 -tlmax 64M -te 1 -seed 42 < "$WORK/fixed.bin" 2>&1 | grep -v "time=" > "$WORK/rep1"
$T stdin32 -tlmax 64M -te 1 -seed 42 < "$WORK/fixed.bin" 2>&1 | grep -v "time=" > "$WORK/rep2"
if cmp -s "$WORK/rep1" "$WORK/rep2"; then
	echo "== repeatability:piped+seed    PASS (identical output)"
else
	echo "== repeatability:piped+seed    FAIL"; FAILED=1
fi

# 9. valgrind smoke (optional)
if [ "$VALGRIND" = 1 ] && command -v valgrind >/dev/null 2>&1; then
	echo "== valgrind:jsf64 16M"
	valgrind -q --error-exitcode=97 "$T" jsf64 -tlmax 16M -seed 5 > "$WORK/vg.log" 2>&1
	if [ $? -eq 0 ]; then echo "   PASS"; else echo "   FAIL"; FAILED=1; fi
else
	echo "== valgrind:jsf64 16M          SKIP (valgrind not available)"
fi

echo
if [ "$FAILED" -eq 0 ]; then
	echo "ALL CHECKS PASSED"
else
	echo "SOME CHECKS FAILED"
fi
exit "$FAILED"
