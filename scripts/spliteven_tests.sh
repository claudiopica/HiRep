#!/bin/bash
# Build and run the split-even tests for one flag set; print a PASS/FAIL table; always restore Make/MkFlags.ini.
#   scripts/spliteven_tests.sh su2-wilson | su2-clover | su4-2as-clover
# su4-2as-clover: builds all tests and the drivers, runs only the cheap production-path test (T5).
# On macOS set SE_MAC_SHIM=1 to put scripts/mac_shim (g++ wrapper) on PATH.  Serial (no MPI) builds only.
set -u
ROOT=$(cd "$(dirname "$0")/.." && pwd)
cd "$ROOT" || exit 2
CASE=${1:-}
case $CASE in
  su2-wilson)     FLAGS="-n 2 -r FUND"; ;;
  su2-clover)     FLAGS="-n 2 -r FUND --clover"; ;;
  su4-2as-clover) FLAGS="-n 4 -r 2A --clover"; ;;
  *) echo "usage: $0 su2-wilson|su2-clover|su4-2as-clover"; exit 2;;
esac
BK=$(mktemp /tmp/MkFlags.XXXXXX); cp Make/MkFlags.ini "$BK"
restore() { if cp "$BK" "$ROOT/Make/MkFlags.ini"; then rm -f "$BK" "$ROOT/Make/MkFlags.ini.bak"; echo "MkFlags.ini restored"; else echo "ERROR: could not restore MkFlags.ini, backup kept in $BK"; fi; }
trap restore EXIT
[ "${SE_MAC_SHIM:-0}" = 1 ] && export PATH="$ROOT/scripts/mac_shim:$PATH"
LOG=docs/spliteven/logs/suite_$CASE; mkdir -p "$LOG"
CC=${SE_CC:-cc}
perl Make/write_mkflags.pl -f Make/MkFlags.ini $FLAGS -t A --no-mpi --cc "$CC" > "$LOG/mkflags.log" 2>&1 || { echo "write_mkflags failed"; exit 2; }
rm -rf build
# test name : input file : runs-in-su4 (1/0)
TESTS="check_spliteven_exact:check_spliteven_exact_A.in:0 check_spliteven_exact:check_spliteven_exact_B.in:0 check_spliteven_production:check_spliteven_production.in:1"
[ -f TestProgram/Disconnected/check_spliteven_convention.c ] && TESTS="$TESTS check_spliteven_convention:check_spliteven_convention_A.in:0 check_spliteven_convention:check_spliteven_convention_B.in:0"
[ -f TestProgram/Disconnected/check_spliteven_stat.c ] && TESTS="$TESTS check_spliteven_stat:check_spliteven_stat.in:0"
[ -f TestProgram/Disconnected/check_spliteven_free.c ] && TESTS="$TESTS check_spliteven_free:check_spliteven_free.in:0"
EXES=$(for t in $TESTS; do echo ${t%%:*}; done | sort -u)
(cd TestProgram/Disconnected && ../../Make/nj $EXES) > "$LOG/build_tests.log" 2>&1; BT=$?
(cd Disconnected && ../Make/nj compute_loops_spliteven compute_loops_smeared) > "$LOG/build_drivers.log" 2>&1; BD=$?
printf "%-34s %s\n" "build tests" $([ $BT = 0 ] && echo PASS || echo FAIL)
printf "%-34s %s\n" "build drivers" $([ $BD = 0 ] && echo PASS || echo FAIL)
RC=$((BT+BD))
if [ $BT = 0 ]; then
  cd TestProgram/Disconnected
  for t in $TESTS; do
    exe=${t%%:*}; rest=${t#*:}; inp=${rest%%:*}; su4=${rest##*:}
    if [ "$CASE" = su4-2as-clover ] && [ "$su4" = 0 ]; then printf "%-34s %s\n" "$exe ($inp)" "SKIPPED (not run in SU(4))"; continue; fi
    rm -f out_0 err_0
    S=$(date +%s); ./$exe -i $inp > /dev/null 2>&1; r=$?; E=$(date +%s)
    cp out_0 "../../$LOG/${exe}_${inp%.in}_out.txt" 2>/dev/null
    printf "%-34s %s (%ds)  %s\n" "$exe ($inp)" $([ $r = 0 ] && echo PASS || echo FAIL) $((E-S)) "$(grep -h 'RES\]\[0\]T[0-9]' out_0 2>/dev/null | head -2 | cut -c1-150 | tr '\n' ' ')"
    RC=$((RC+r))
  done
  rm -f out_0 err_0
fi
echo "overall: $([ $RC = 0 ] && echo PASS || echo FAIL)"
exit $RC
