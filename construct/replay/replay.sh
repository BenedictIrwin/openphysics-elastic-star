#!/usr/bin/env bash
# Full replay of the elastic-star search from the first seed scan to the submitted law.
# Uses only the task statement's equations; no Exact Learning output and no earlier submission.
# Usage: ELASTIC_TASK=/path/to/elastic-star-compactness bash replay.sh   (about 4 CPU minutes)
set -eu
cd "$(dirname "$0")"
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1
P="python"
t(){ echo "$1 $(date -u +%FT%TZ)" >> timeline.txt; }
mkdir -p candidates
t start
(cd solver && g++ -O3 -std=c++17 -fPIC -shared fast.cpp -o fast.so)
(cd refine-independent && g++ -std=c++17 -O3 -march=native -fPIC -shared physics.cpp -o physics.so)
# 1. Seed scan over symmetric multi-affine energies, then degree extension and polishing.
$P solver/search.py > search.log 2>&1; t search
$P solver/optim.py > optim.log 2>&1; t optim
$P solver/extend.py all > extend.log 2>&1; t extend
$P solver/polish.py all-d5 p2 70 51 .0002 640 12 > p2.log 2>&1; t polish
# 2. Chebyshev collocation in squared radius, contact tracking and feasibility repair (first branch).
$P solver/collocate.py p2 coll2 22 .00005 500 > coll2.log 2>&1; t collocate
$P solver/contacts.py coll2 rk2 90 291 .000003 10 > rk2.log 2>&1; t contacts
$P solver/repair.py rk2 fixed2 .000001 > fixed2.log 2>&1; t repair
(cd refine-independent && $P gentle.py ../candidates/fixed2.npy ad-c .025 180 > c.log 2>&1); t gentle
(cd refine-independent && $P reduced.py ad-c512.npy face 160 .07 75 4 5 > face.log 2>&1); t reduced
$P sweep/finish_face.py faceB .00010015 3e-8 > sweep/faceB.log 2>&1; t finish_face
# 3. Geometry continuations from faceB-960; the highest-compactness continuation seeds the second branch.
i=0
for spec in "vlow surfacev 1.17" "vhigh surfacev 1.25" "slow centershear .21" "shigh centershear .30" "m2 surfacemod .085" "hm midmod .011" "sp surfacep .36" "m1b surfacemod .002"; do
  set -- $spec
  $P inverse/geometry.py sweep/faceB-960.npy $1 $2 $3 $i > inverse/$1.log 2>&1 &
  i=$((i+1))
done
wait; t geometry
# Each log's last line is "<tag>-3 <status> <iterations> <raw compactness> ..."; keep the largest.
best=inverse/$(for f in inverse/{vlow,vhigh,slow,shigh,m2,hm,sp,m1b}.log; do tail -n 1 $f; done | sort -g -k4 | tail -n 1 | cut -d' ' -f1)
echo "selected $best" >> timeline.txt
cp $best.npy inverse/m1-3.npy
# 4. Direct-integration refinement of the selected continuation; ref-m1640 is construct/starting-law.json.
(cd refine-independent && $P gentle.py ../inverse/m1-3.npy ../inverse/ref-m1 .055 220 > ../inverse/ref-m1.log 2>&1); t gentle2
# 5. Ten acoustic-minimum windows and two zero coefficients, then full-resolution polish.
$P inverse/new_face.py nfA .00010014 3e-8 > inverse/nfA.log 2>&1; t new_face
$P inverse/fullres.py hr3 .00010011 1.25e-8 > inverse/hr3.log 2>&1; t fullres
python3 -I "$ELASTIC_TASK/tests/check.py" inverse/hr3-5500.json | tee inverse/check-hr3.json; t check
