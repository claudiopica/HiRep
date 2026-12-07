#!/bin/bash
# Build and run ONLY the split-even tests (TestProgram/Disconnected/check_spliteven_*), not the HiRep suite.
#
#   dev/spliteven/se_test.sh [-v] [list|build|run|test|clean] [name-filter ...]
#     list    show the check_spliteven_* tests that exist and which are enabled by the current MkFlags.ini
#     build   build library + the selected test executables
#     run     run the selected, already-built tests through the repo's test wrapper (mpirun -np NP from the .in)
#     test    build + run (default)
#     clean   delete only the selected tests' objects/executables/outputs
#   name-filter: substring(s) of the test name, e.g. `0_harness` or `spliteven_2`; none = all
#   -v   also print each test's output file
#
# Does NOT write Make/MkFlags.ini (unlike TestProgram/run_tests.sh): it builds with whatever flags are there and prints them.
set -u
ROOT=$(cd "$(dirname "$0")/../.." && pwd)
cd "$ROOT" || exit 2
DIR=TestProgram/Disconnected
NINJA_FILE=build/build.spliteven.ninja
VERBOSE=0
while getopts ':v' c; do case $c in v) VERBOSE=1;; *) echo "unknown option -$OPTARG"; exit 2;; esac; done
shift $((OPTIND-1))
CMD=${1:-test}; [ $# -gt 0 ] && shift
case $CMD in list|build|run|test|clean) ;; *) echo "unknown command '$CMD' (list|build|run|test|clean)"; exit 2;; esac

# --- 1. flags: whatever Make/MkFlags.ini holds is used as is; print it so a stale config is obvious ------------------
flag() { grep -qE "^\s*MACRO \+= $1\s*$" Make/MkFlags.ini && echo yes || echo no; }
echo "flags: $(grep -E '^(NG|REPR) ' Make/MkFlags.ini | tr -d ' ' | tr '\n' ' ') MPI=$(flag WITH_MPI) CLOVER=$(flag WITH_CLOVER) EXPCLOVER=$(flag WITH_EXPCLOVER) GPU=$(flag WITH_GPU)"
[ "$(flag WITH_MPI)" = no ] && echo "note: no WITH_MPI -> tests run on 1 rank (NP_* in the .in files are ignored); MPI halo exchange is NOT exercised"

# --- 2. manifest (standard Make/build.pl output, + macOS hr_sendrecv shim) -----------------------------------------
mkdir -p build
perl dev/spliteven/gen_ninja.pl > $NINJA_FILE.tmp || { rm -f $NINJA_FILE.tmp; echo "manifest generation failed"; exit 2; }
if cmp -s $NINJA_FILE.tmp $NINJA_FILE; then rm -f $NINJA_FILE.tmp; else mv $NINJA_FILE.tmp $NINJA_FILE; fi
NJ="ninja -C $ROOT -f $NINJA_FILE"

# --- 3. select tests: .c files present vs. targets ninja actually knows (NOCOMPILE-aware) --------------------------
ALL=$(ls $DIR/check_spliteven_*.c 2>/dev/null | sed 's#.*/##; s#\.c$##')
[ -z "$ALL" ] && { echo "no $DIR/check_spliteven_*.c found"; exit 2; }
KNOWN=$($NJ -t targets all 2>/dev/null | sed -n "s#^$DIR/\(check_spliteven_[A-Za-z0-9_]*\)_test:.*#\1#p")
SEL=""; DISABLED=""
for t in $ALL; do
  if [ $# -gt 0 ]; then m=0; for f in "$@"; do case $t in *"$f"*) m=1;; esac; done; [ $m = 0 ] && continue; fi
  if echo "$KNOWN" | grep -qx "$t"; then SEL="$SEL $t"; else DISABLED="$DISABLED $t"; fi
done
[ -n "$DISABLED" ] && echo "Skipped by NOCOMPILE for the current flags:$DISABLED"
if [ $CMD = list ]; then echo "Enabled:${SEL:- (none)}"; exit 0; fi
[ -z "$SEL" ] && { echo "no enabled test matches"; exit 2; }

EXES=""; TESTS=""
for t in $SEL; do EXES="$EXES $DIR/$t"; TESTS="$TESTS $DIR/${t}_test"; done

if [ $CMD = clean ]; then
  for t in $SEL; do rm -fv $DIR/$t build/$DIR/$t.o $DIR/$t.out_* $DIR/.test_failed_$t; done; exit 0
fi

# --- 4. build ------------------------------------------------------------------------------------------------------
if [ $CMD = build ] || [ $CMD = test ]; then
  echo "== build:$SEL"
  $NJ $EXES || { echo "BUILD FAILED"; exit 1; }
fi
[ $CMD = build ] && exit 0

# --- 5. run (same wrapper/target as run_tests.sh; it always exits 0, failures are marked by .test_failed_<name>) -----
echo "== run:$SEL"
for t in $SEL; do rm -f $DIR/.test_failed_$t; done
$NJ $TESTS
rc=0
for t in $SEL; do
  if [ -f $DIR/.test_failed_$t ]; then echo "FAIL  $t"; rc=1; else echo "ok    $t"; fi
  [ $VERBOSE = 1 ] && for o in $DIR/$t.out_*; do echo "--- $o"; cat "$o"; done
done
exit $rc
