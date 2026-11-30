#!/bin/bash
# Build gengp = nauty geng with the dyprune hook (rejects C8/C16 during generation; -f rejects C4).
set -euo pipefail
curl -sfLO https://users.cecs.anu.edu.au/~bdm/nauty/nauty2_8_9.tar.gz || curl -sfLO https://pallini.di.uniroma1.it/nauty2_8_9.tar.gz
tar xzf nauty2_8_9.tar.gz; cd nauty2_8_9; ./configure >/dev/null; make geng >/dev/null
cp ../poles/dyprune.c .
gcc -o ../gengp -O3 -march=native -DMAXN=WORDSIZE -DWORDSIZE=32 -DPRUNE=dyprune geng.c dyprune.c gtoolsW.o nautyW1.o nautilW1.o naugraphW1.o schreier.o naurng.o
cd ..
# controls: dyadic-free 3-poles at 7 (2 classes), 15 (1); none of 2-poles at 16
e(){ echo $(( (3*$1 - ($1%2==1?3:2)) / 2 )); }
[ "$(./gengp -cfq -d2 -D3 7 $(e 7):$(e 7) | wc -l)" -eq 2 ]
[ "$(./gengp -cfq -d2 -D3 15 $(e 15):$(e 15) | wc -l)" -eq 1 ]
[ "$(./gengp -cfq -d2 -D3 16 $(e 16):$(e 16) | wc -l)" -eq 0 ]
echo "controls OK"
