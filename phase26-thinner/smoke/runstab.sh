#!/bin/bash
cd "$(dirname "$0")"
L="lmp -sf omp -pk omp 1"
for h in 4 4.5; do for s in 1 2 3; do t=h${h}_s$s
echo "python build_film.py --h $h --seed $s -o data/film_$t.data >/dev/null && $L -in in.film_equil -var tag $t -var seed $((4928+s)) -var nsteps 500000 -log logs/eq_$t.log -screen none && $L -in in.plain_cool -var tag $t -var eps 0.78 -var rate 1e-3 -var seed $((11111*s)) -log logs/p_$t.log -screen none"
done; done | xargs -P 6 -I{} sh -c '{}'
echo Done
