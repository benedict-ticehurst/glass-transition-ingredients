LAMMPS (22 Jul 2025 - Update 6)
OMP_NUM_THREADS environment is not set. Defaulting to 1 thread.
  using 1 OpenMP thread(s) per MPI task
package omp 1
using multi-threaded neighbor list subroutines
# Speed-up copy of ../phase41-confirm/in.rough_cool (Phase 28 energy cooling), with three knobs:
#   skin (neighbour skin, default 0.3), nev (sampling interval in steps, default 10), dt (timestep, default 0.005).
#   Defaults reproduce the original exactly. Relax time (500 tau) and cooling rate are held fixed in tau when dt changes.
#   Output columns unchanged: step T h A V E_ad/area pe Epp Eps (time averaged over 0.01 in T).
# Usage: lmp -in in.rough_cool -var tag X -var src F -var eps 1.3 -var rate 1e-3 -var seed 11111 [-var skin 0.4 -var nev 50 -var dt 0.01]
variable        tag   index h6_s10
variable        eps   index 0.78
variable        rate  index 1e-3
variable        seed  index 11111
variable        skin  index 0.3
variable        nev   index 10
variable        dt    index 0.005
variable        src   index data/equil_${tag}.data
variable        src   index data/equil_eq.data
variable        Thi   index 1.0
variable        Tlo   index 0.2
variable        trel  index 500
variable        lay   index 1
variable        out   string ${tag}_e${eps}_r${rate}
variable        out   string eq_e${eps}_r${rate}
variable        out   string eq_e1.3_r${rate}
variable        out   string eq_e1.3_r1e-2
include         in.rough_setup
# Speed-up copy of ../phase41-confirm/in.rough_setup: neighbour skin ${skin} and timestep ${dt} are variables (defaults 0.3, 0.005 = unchanged).
#
# Substrate: 3 frozen FCC (100) layers of LJ atoms (type 2), lattice constant a = 1.875
#   -> square surface net, nearest neighbour a/sqrt2 = 1.33 sigma, 16 x 16 cells = 30 x 30 box.
#   Beads sit in the 4-fold hollows, so the surface resists sliding (unlike the smooth 9-3 wall).
#   Layers at z = 0, -0.94, -1.88 (top layer where the Phase 3 WCA wall was).
#   Polymer-substrate: LJ(eps, sigma = 1, rc = 2.5). eps is set by calibrate.sh so the adsorption
#   energy per area matches the smooth walls of Phase 6.
# Groups: poly (type 1, integrated), sub (type 2, frozen, no forces between substrate atoms).

units           lj
atom_style      bond
boundary        p p f
pair_style      lj/cut 2.5
pair_modify     shift yes
bond_style      fene
special_bonds   fene
read_data       ${src} extra/atom/types 1
read_data       ../../../phase21-thin-stats/data/equil_h6_s10.data extra/atom/types 1
Reading data file ...
  orthogonal box = (0 0 0) to (30 30 8)
  1 by 1 by 1 MPI processor grid
  reading atoms ...
  4600 atoms
  reading velocities ...
  4600 velocities
  scanning bonds ...
  1 = max bonds/atom
  orthogonal box = (0 0 0) to (30 30 8)
  1 by 1 by 1 MPI processor grid
  reading bonds ...
  4508 bonds
Finding 1-2 1-3 1-4 neighbors ...
  special bond factors lj:    0        1        1       
  special bond factors coul:  0        1        1       
     2 = max # of 1-2 neighbors
     2 = max # of special neighbors
  special bonds CPU = 0.000 seconds
  read_data CPU = 0.022 seconds
mass            2 1.0
pair_coeff      1 1 1.0 1.0 2.5
pair_coeff      1 2 ${eps} 1.0 2.5
pair_coeff      1 2 1.3 1.0 2.5
pair_coeff      2 2 0.0 1.0 2.5
bond_coeff      1 30.0 1.5 1.0 1.0

variable        zh equal zhi
change_box      all z final -2.5 ${zh}
change_box      all z final -2.5 8
Changing box ...
  orthogonal box = (0 0 -2.5) to (30 30 8)
lattice         fcc 0.606815 origin 0 0 0        # reduced density 4/a^3 with a = 1.875
Lattice spacing in x,y,z = 1.8749998 1.8749998 1.8749998
region          slab block INF INF INF INF -2.0 0.1 units box
create_atoms    2 region slab
Created 1536 atoms
  using lattice units in orthogonal box = (0 0 -2.5) to (30 30 8)
  create_atoms CPU = 0.000 seconds
change_box      all boundary p p fs              # top shrink-wraps with the free surface
Changing box ...

group           poly type 1
4600 atoms in group poly
group           sub  type 2
1536 atoms in group sub
neighbor        ${skin} bin
neighbor        0.3 bin
neigh_modify    every 1 delay 0 check yes exclude type 2 2
comm_modify     cutoff 3.0
timestep        ${dt}
timestep        0.005
velocity        sub set 0 0 0
compute         tp poly temp
compute         eps poly group/group sub pair yes   # polymer-substrate energy (total)

# film thickness from polymer beads only (same estimator as Phases 3/6)
variable        z2   atom z*z
compute         z2   poly reduce ave v_z2
variable        zc   atom z
compute         zm   poly reduce ave v_zc
variable        h    equal sqrt(12*(c_z2-c_zm*c_zm))
variable        A    equal lx*ly
variable        V    equal v_A*v_h
variable        Tc   equal c_tp
variable        Ead  equal c_eps/v_A                # adsorption energy per area
thermo_style    custom step temp pzz v_h v_Ead pe
thermo_modify   temp tp flush yes
WARNING: Temperature for thermo pressure is not for group all (src/thermo.cpp:569)
thermo          10000

velocity        poly create ${Thi} ${seed} dist gaussian
velocity        poly create 1.0 ${seed} dist gaussian
velocity        poly create 1.0 11111 dist gaussian
fix             1 poly nvt temp ${Thi} ${Thi} 0.5
fix             1 poly nvt temp 1.0 ${Thi} 0.5
fix             1 poly nvt temp 1.0 1.0 0.5
run             $(round(v_trel/v_dt))
run             100000
Generated 0 of 1 mixed pair_coeff terms from geometric mixing rule
Last active /omp style is bond_style fene/omp
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 2.8
  ghost atom cutoff = 3
  binsize = 1.4, bins = 22 22 7
  2 neighbor lists, perpetual/occasional/extra = 1 1 0
  (1) pair lj/cut/omp, perpetual
      attributes: half, newton on, omp
      pair build: half/bin/newton/omp
      stencil: half/bin/3d
      bin: standard
  (2) compute group/group, occasional, copy from (1)
      attributes: half, newton on, omp
      pair build: copy
      stencil: none
      bin: none
Per MPI rank memory allocation (min/avg/max) = 4.814 | 4.814 | 4.814 Mbytes
   Step          Temp           Pzz            v_h           v_Ead          PotEng    
         0   1             -0.59627169     6.5320803     -1.3436861      12.570517    
     10000   1.0222302      0.0012171945   5.9649869     -2.8139097      11.959873    
     20000   1.0046439     -0.038232912    5.9498273     -2.8441105      11.946799    
     30000   1.0014287      0.14112175     6.0129996     -2.8901496      11.940792    
     40000   1.0292748     -0.031980877    6.0328388     -2.8034006      11.951996    
     50000   1.0025743     -0.12488851     6.0481853     -2.8194873      11.928818    
     60000   1.0120699     -0.044442542    6.0989385     -2.8332016      11.961309    
     70000   1.0095977     -0.057201489    5.9725967     -2.7971125      11.945096    
     80000   0.99176465    -0.058841217    6.0325729     -2.8526723      11.927356    
     90000   0.9801189      0.16733245     6.0434954     -2.8098112      11.98074     
    100000   1.0052673     -0.11272908     5.9659035     -2.8030002      11.947051    
Loop time of 227.731 on 1 procs for 100000 steps with 6136 atoms

Performance: 189697.770 tau/day, 439.115 timesteps/s, 2.694 Matom-step/s
99.9% CPU use with 1 MPI tasks x 1 OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 114.49     | 114.49     | 114.49     |   0.0 | 50.27
Bond    | 3.3924     | 3.3924     | 3.3924     |   0.0 |  1.49
Neigh   | 100.88     | 100.88     | 100.88     |   0.0 | 44.30
Comm    | 2.3187     | 2.3187     | 2.3187     |   0.0 |  1.02
Output  | 0.0067371  | 0.0067371  | 0.0067371  |   0.0 |  0.00
Modify  | 5.0537     | 5.0537     | 5.0537     |   0.0 |  2.22
Other   |            | 1.596      |            |       |  0.70

Nlocal:           6136 ave        6136 max        6136 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           2830 ave        2830 max        2830 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         167564 ave      167564 max      167564 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 167564
Ave neighs/atom = 27.308344
Ave special neighs/atom = 1.4693611
Neighbor list builds = 13595
Dangerous builds = 0

variable        nrep  equal round(0.01/(v_rate*v_dt*v_nev))
variable        nfreq equal v_nev*v_nrep
variable        nwin  equal round((v_Thi-v_Tlo)/0.01)
variable        nramp equal v_nwin*v_nfreq
compute         pea   poly pe/atom
compute         pem   poly reduce ave c_pea
variable        pe    equal c_pem
compute         pp    poly group/group poly pair yes
variable        Epp   equal c_pp/count(poly)
variable        Eps   equal c_eps/count(poly)
fix             avg all ave/time ${nev} ${nrep} ${nfreq} v_Tc v_h v_A v_V v_Ead v_pe v_Epp v_Eps file data/cool_${out}.dat
fix             avg all ave/time 10 ${nrep} ${nfreq} v_Tc v_h v_A v_V v_Ead v_pe v_Epp v_Eps file data/cool_${out}.dat
fix             avg all ave/time 10 20 ${nfreq} v_Tc v_h v_A v_V v_Ead v_pe v_Epp v_Eps file data/cool_${out}.dat
fix             avg all ave/time 10 20 200 v_Tc v_h v_A v_V v_Ead v_pe v_Epp v_Eps file data/cool_${out}.dat
fix             avg all ave/time 10 20 200 v_Tc v_h v_A v_V v_Ead v_pe v_Epp v_Eps file data/cool_eq_e1.3_r1e-2.dat
if "${lay} == 1" then   "variable        cidr  atom floor(z-(0.0))+1"   "variable        cid   atom (v_cidr<1)+60*(v_cidr>60)+v_cidr*(v_cidr>=1)*(v_cidr<=60)"   "compute         cc    poly chunk/atom v_cid nchunk once limit 60 max"   "fix             lay   poly ave/chunk ${nev} ${nrep} ${nfreq} cc density/number c_pea ave one file data/lay_${out}.dat"
variable        cidr  atom floor(z-(0.0))+1
variable        cid   atom (v_cidr<1)+60*(v_cidr>60)+v_cidr*(v_cidr>=1)*(v_cidr<=60)
compute         cc    poly chunk/atom v_cid nchunk once limit 60 max
fix             lay   poly ave/chunk ${nev} ${nrep} ${nfreq} cc density/number c_pea ave one file data/lay_${out}.dat
fix             lay   poly ave/chunk 10 ${nrep} ${nfreq} cc density/number c_pea ave one file data/lay_${out}.dat
fix             lay   poly ave/chunk 10 20 ${nfreq} cc density/number c_pea ave one file data/lay_${out}.dat
fix             lay   poly ave/chunk 10 20 200 cc density/number c_pea ave one file data/lay_${out}.dat
fix             lay   poly ave/chunk 10 20 200 cc density/number c_pea ave one file data/lay_eq_e1.3_r1e-2.dat
fix             1 poly nvt temp ${Thi} ${Tlo} 0.5
fix             1 poly nvt temp 1.0 ${Tlo} 0.5
fix             1 poly nvt temp 1.0 0.2 0.5
run             ${nramp}
run             16000
Generated 0 of 1 mixed pair_coeff terms from geometric mixing rule
Last active /omp style is bond_style fene/omp
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 2.8
  ghost atom cutoff = 3
  binsize = 1.4, bins = 22 22 8
  3 neighbor lists, perpetual/occasional/extra = 1 2 0
  (1) pair lj/cut/omp, perpetual
      attributes: half, newton on, omp
      pair build: half/bin/newton/omp
      stencil: half/bin/3d
      bin: standard
  (2) compute group/group, occasional, copy from (1)
      attributes: half, newton on, omp
      pair build: copy
      stencil: none
      bin: none
  (3) compute group/group, occasional, copy from (1)
      attributes: half, newton on, omp
      pair build: copy
      stencil: none
      bin: none
Per MPI rank memory allocation (min/avg/max) = 5.574 | 5.574 | 5.574 Mbytes
   Step          Temp           Pzz            v_h           v_Ead          PotEng    
    100000   1.0052673     -0.11272908     5.9659035     -2.8030002      11.947051    
    110000   0.50503927    -0.22551883     5.1965711     -3.7323961      10.986061    
    116000   0.20434766    -0.11101208     4.9067737     -4.0091175      10.507885    
Loop time of 41.3483 on 1 procs for 16000 steps with 6136 atoms

Performance: 167165.098 tau/day, 386.956 timesteps/s, 2.374 Matom-step/s
99.9% CPU use with 1 MPI tasks x 1 OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 21.766     | 21.766     | 21.766     |   0.0 | 52.64
Bond    | 0.65534    | 0.65534    | 0.65534    |   0.0 |  1.58
Neigh   | 12.602     | 12.602     | 12.602     |   0.0 | 30.48
Comm    | 0.35735    | 0.35735    | 0.35735    |   0.0 |  0.86
Output  | 0.0011171  | 0.0011171  | 0.0011171  |   0.0 |  0.00
Modify  | 5.6833     | 5.6833     | 5.6833     |   0.0 | 13.74
Other   |            | 0.2828     |            |       |  0.68

Nlocal:           6136 ave        6136 max        6136 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           2814 ave        2814 max        2814 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         195937 ave      195937 max      195937 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 195937
Ave neighs/atom = 31.932366
Ave special neighs/atom = 1.4693611
Neighbor list builds = 1636
Dangerous builds = 0
write_data      data/glass_${out}.data
write_data      data/glass_eq_e1.3_r1e-2.data
System init for write_data ...
Generated 0 of 1 mixed pair_coeff terms from geometric mixing rule
Last active /omp style is bond_style fene/omp
WARNING: Not all mixed pair coeffs generated from mixing. Use write_data with 'pair ij' option to store all pair coeffs. (src/write_data.cpp:375)
Total wall time: 0:04:29
