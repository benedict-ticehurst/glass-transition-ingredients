LAMMPS (22 Jul 2025 - Update 6)
OMP_NUM_THREADS environment is not set. Defaulting to 1 thread.
  using 1 OpenMP thread(s) per MPI task
# Phase 47: energy cooling of a film over a tethered brush on the rough FCC(100) crystal (Phase 44 in.rough_setup +
# in.rough_cool protocol, speed-up settings). Brush mobile (frz 0) or frozen in its T = 1 WCA-equilibrated structure (frz 1).
# Control: a plain h6 film (one atom type; -var xt 3 adds the unused types 2-4).
# Types: 1 film, 2 substrate (created here), 3 anchor (frozen), 4 brush (= type 1 interactions; eps with the crystal).
# Output columns (per FILM bead unless stated, ave over 0.01 in T): step T pe_f E_ff E_fb E_fs pe_b(per brush bead) pe_m(per mobile bead) h_f
# Usage: lmp -in in.brush_cool -var src data/equil_g20_s1.data -var out g20_s1_m -var frz 0 -var seed 11111 -var dt 0.01 -var skin 0.5 -var nev 50
variable        src   index data/equil_g20_s1.data
variable        out   index test
variable        xt    index 0
variable        frz   index 0
variable        eps   index 0.78
variable        rate  index 1e-3
variable        seed  index 11111
variable        skin  index 0.5
variable        nev   index 50
variable        dt    index 0.01
variable        Thi   index 1.0
variable        Tlo   index 0.2
variable        trel  index 500
units           lj
atom_style      bond
boundary        p p f
pair_style      lj/cut 2.5
pair_modify     shift yes
bond_style      fene
special_bonds   fene
read_data       ${src} extra/atom/types ${xt}
read_data       ../../phase3-films/data/equil_h6_s1.data extra/atom/types ${xt}
read_data       ../../phase3-films/data/equil_h6_s1.data extra/atom/types 3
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
  special bonds CPU = 0.001 seconds
  read_data CPU = 0.042 seconds
mass            * 1.0
pair_coeff      * * 1.0 1.0 2.5
pair_coeff      2 2 0.0 1.0 2.5
pair_coeff      2 3 0.0 1.0 2.5
pair_coeff      1 2 ${eps} 1.0 2.5
pair_coeff      1 2 0.78 1.0 2.5
pair_coeff      2 4 ${eps} 1.0 2.5
pair_coeff      2 4 0.78 1.0 2.5
bond_coeff      1 30.0 1.5 1.0 1.0
variable        zh equal zhi
change_box      all z final -2.5 ${zh}
change_box      all z final -2.5 8
Changing box ...
  orthogonal box = (0 0 -2.5) to (30 30 8)
lattice         fcc 0.606815 origin 0 0 0
Lattice spacing in x,y,z = 1.8749998 1.8749998 1.8749998
region          slab block INF INF INF INF -2.0 0.1 units box
create_atoms    2 region slab
Created 1536 atoms
  using lattice units in orthogonal box = (0 0 -2.5) to (30 30 8)
  create_atoms CPU = 0.001 seconds
change_box      all boundary p p fs
Changing box ...
group           film  type 1
4600 atoms in group film
group           sub   type 2
1536 atoms in group sub
group           anc   type 3
0 atoms in group anc
group           brush type 4
0 atoms in group brush
group           bra   type 3 4
0 atoms in group bra
if "${frz} == 0" then "group mob type 1 4" else "group mob type 1"
group mob type 1 4
4600 atoms in group mob
group           fix0  subtract all mob
1536 atoms in group fix0
neighbor        ${skin} bin
neighbor        0.5 bin
if "${frz} == 0" then "neigh_modify every 1 delay 0 check yes exclude type 2 2 exclude type 2 3 exclude type 3 3"   else "neigh_modify every 1 delay 0 check yes exclude type 2 2 exclude type 2 3 exclude type 3 3 exclude type 2 4 exclude type 3 4 exclude type 4 4"
neigh_modify every 1 delay 0 check yes exclude type 2 2 exclude type 2 3 exclude type 3 3
comm_modify     cutoff 3.0
timestep        ${dt}
timestep        0.01
velocity        fix0 set 0 0 0
compute         tp mob temp
compute         pea all pe/atom
compute         pef film reduce ave c_pea
compute         peb brush reduce ave c_pea
compute         pem mob reduce ave c_pea
compute         ff film group/group film pair yes
compute         fb film group/group bra pair yes
compute         fs film group/group sub pair yes
variable        nf  equal count(film)
variable        Tc  equal c_tp
variable        pef equal c_pef
variable        peb equal c_peb
variable        pem equal c_pem
variable        Eff equal c_ff/v_nf
variable        Efb equal c_fb/v_nf
variable        Efs equal c_fs/v_nf
variable        z2  atom z*z
compute         z2  film reduce ave v_z2
variable        zc  atom z
compute         zm  film reduce ave v_zc
variable        h   equal sqrt(12*(c_z2-c_zm*c_zm))
thermo_style    custom step temp pe v_pef v_Efb v_Efs v_h
thermo_modify   temp tp flush yes
WARNING: Temperature for thermo pressure is not for group all (src/thermo.cpp:569)
thermo          10000

velocity        mob create ${Thi} ${seed} dist gaussian
velocity        mob create 1.0 ${seed} dist gaussian
velocity        mob create 1.0 11111 dist gaussian
fix             1 mob nvt temp ${Thi} ${Thi} 0.5
fix             1 mob nvt temp 1.0 ${Thi} 0.5
fix             1 mob nvt temp 1.0 1.0 0.5
run             $(round(v_trel/v_dt))
run             1000
Generated 0 of 6 mixed pair_coeff terms from geometric mixing rule
Neighbor list info ...
  update: every = 1 steps, delay = 0 steps, check = yes
  max neighbors/atom: 2000, page size: 100000
  master list distance cutoff = 3
  ghost atom cutoff = 3
  binsize = 1.5, bins = 20 20 7
  4 neighbor lists, perpetual/occasional/extra = 1 3 0
  (1) pair lj/cut, perpetual
      attributes: half, newton on
      pair build: half/bin/newton
      stencil: half/bin/3d
      bin: standard
  (2) compute group/group, occasional, copy from (1)
      attributes: half, newton on
      pair build: copy
      stencil: none
      bin: none
  (3) compute group/group, occasional, copy from (1)
      attributes: half, newton on
      pair build: copy
      stencil: none
      bin: none
  (4) compute group/group, occasional, copy from (1)
      attributes: half, newton on
      pair build: copy
      stencil: none
      bin: none
Per MPI rank memory allocation (min/avg/max) = 5.057 | 5.057 | 5.057 Mbytes
   Step          Temp          PotEng         v_pef          v_Efb          v_Efs           v_h      
         0   1              12.631211      16.926405      0             -0.15493533     6.5245922    
      1000   0.99264894     12.228367      16.430669      0             -0.23818283     5.9766917    
Loop time of 5.28465 on 1 procs for 1000 steps with 6136 atoms

Performance: 163492.347 tau/day, 189.227 timesteps/s, 1.161 Matom-step/s
87.3% CPU use with 1 MPI tasks x 1 OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 2.65       | 2.65       | 2.65       |   0.0 | 50.15
Bond    | 0.090383   | 0.090383   | 0.090383   |   0.0 |  1.71
Neigh   | 2.3588     | 2.3588     | 2.3588     |   0.0 | 44.64
Comm    | 0.041601   | 0.041601   | 0.041601   |   0.0 |  0.79
Output  | 0.0056432  | 0.0056432  | 0.0056432  |   0.0 |  0.11
Modify  | 0.096744   | 0.096744   | 0.096744   |   0.0 |  1.83
Other   |            | 0.04148    |            |       |  0.78

Nlocal:           6136 ave        6136 max        6136 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           2774 ave        2774 max        2774 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         201898 ave      201898 max      201898 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 201898
Ave neighs/atom = 32.903846
Ave special neighs/atom = 1.4693611
Neighbor list builds = 156
Dangerous builds = 0
write_data      data/melt_${out}.data
write_data      data/melt_ctl.data
System init for write_data ...
Generated 0 of 6 mixed pair_coeff terms from geometric mixing rule
WARNING: Not all mixed pair coeffs generated from mixing. Use write_data with 'pair ij' option to store all pair coeffs. (src/write_data.cpp:375)
variable        nrep  equal round(0.01/(v_rate*v_dt*v_nev))
variable        nfreq equal v_nev*v_nrep
variable        nwin  equal round((v_Thi-v_Tlo)/0.01)
variable        nramp equal v_nwin*v_nfreq
fix             avg all ave/time ${nev} ${nrep} ${nfreq} v_Tc v_pef v_Eff v_Efb v_Efs v_peb v_pem v_h file data/cool_${out}.dat
fix             avg all ave/time 50 ${nrep} ${nfreq} v_Tc v_pef v_Eff v_Efb v_Efs v_peb v_pem v_h file data/cool_${out}.dat
fix             avg all ave/time 50 2 ${nfreq} v_Tc v_pef v_Eff v_Efb v_Efs v_peb v_pem v_h file data/cool_${out}.dat
fix             avg all ave/time 50 2 100 v_Tc v_pef v_Eff v_Efb v_Efs v_peb v_pem v_h file data/cool_${out}.dat
fix             avg all ave/time 50 2 100 v_Tc v_pef v_Eff v_Efb v_Efs v_peb v_pem v_h file data/cool_ctl.dat
fix             1 mob nvt temp ${Thi} ${Tlo} 0.5
fix             1 mob nvt temp 1.0 ${Tlo} 0.5
fix             1 mob nvt temp 1.0 0.2 0.5
run             ${nramp}
run             8000
Generated 0 of 6 mixed pair_coeff terms from geometric mixing rule
Per MPI rank memory allocation (min/avg/max) = 8.106 | 8.106 | 8.106 Mbytes
   Step          Temp          PotEng         v_pef          v_Efb          v_Efs           v_h      
      1000   0.99264894     12.228367      16.430669      0             -0.23818283     5.9766917    
      9000   0.20731472     10.758398      14.553798      0             -0.40606081     4.8546912    
Loop time of 42.2601 on 1 procs for 8000 steps with 6136 atoms

Performance: 163558.432 tau/day, 189.304 timesteps/s, 1.162 Matom-step/s
84.3% CPU use with 1 MPI tasks x 1 OpenMP threads

MPI task timing breakdown:
Section |  min time  |  avg time  |  max time  |%varavg| %total
---------------------------------------------------------------
Pair    | 24.25      | 24.25      | 24.25      |   0.0 | 57.38
Bond    | 0.78287    | 0.78287    | 0.78287    |   0.0 |  1.85
Neigh   | 14.799     | 14.799     | 14.799     |   0.0 | 35.02
Comm    | 0.31043    | 0.31043    | 0.31043    |   0.0 |  0.73
Output  | 0.0018528  | 0.0018528  | 0.0018528  |   0.0 |  0.00
Modify  | 1.7881     | 1.7881     | 1.7881     |   0.0 |  4.23
Other   |            | 0.3288     |            |       |  0.78

Nlocal:           6136 ave        6136 max        6136 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Nghost:           2811 ave        2811 max        2811 min
Histogram: 1 0 0 0 0 0 0 0 0 0
Neighs:         245014 ave      245014 max      245014 min
Histogram: 1 0 0 0 0 0 0 0 0 0

Total # of neighbors = 245014
Ave neighs/atom = 39.930574
Ave special neighs/atom = 1.4693611
Neighbor list builds = 909
Dangerous builds = 0
write_data      data/glass_${out}.data
write_data      data/glass_ctl.data
System init for write_data ...
Generated 0 of 6 mixed pair_coeff terms from geometric mixing rule
WARNING: Not all mixed pair coeffs generated from mixing. Use write_data with 'pair ij' option to store all pair coeffs. (src/write_data.cpp:375)
Total wall time: 0:00:47
